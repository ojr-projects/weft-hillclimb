#!/usr/bin/env python3
"""
Locked v0.6 Confirmatory Runner (`DEV+VAL_DEV -> VAULT_FINAL` & `DEV -> VAL_DEV` Parity).

Implements AUDIT 2 steers (`T16-S14` #1, #2, #5, #6, #7 & `T16-S15`):
  - Modes:
      * `dev_to_valdev_parity`: trains H1/H3 on DEV, evaluates on VAL_DEV + runs H2-Primary on VAL_DEV.
        (Never touches VAULT_FINAL rows!)
      * `unseal_vault_final`: trains H1/H3 on DEV + VAL_DEV, evaluates once out-of-split on VAULT_FINAL
        + runs H2-Primary & 11 controls on VAULT_FINAL.
  - Fail-closed guards on `unseal_vault_final`:
      * Refuses without `--confirm-audit3-preunseal-go` (exit 2).
      * Refuses `--force` (exit 2).
      * Refuses overwrite if default output exists (exit 2).
      * Verifies all input SHA256 digests + zero cluster overlap between train and eval splits.
  - Scope (`T16-S14` #1, #6): Carries forward ONLY H1, H2-Primary (differential pairwise structure in
    the paired contrast; zero "rewiring" or pair-localization gating), and H3.
"""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import scipy.linalg

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc
from run_v05_confirmatory import (
    POS3,
    POS6,
    POS8,
    SPLIT_HASH_FILE,
    _T_monotone,
    _encode_flank10,
    _encode_win,
    _rank_map,
    _summarize_scan,
    _verify_all_input_hashes,
    build_qpisa_covariates,
    load_ptyrvar_split_guarded,
    load_qpisa_split_with_replicates,
)

ROOT = Path(__file__).resolve().parents[4]
BASE = ROOT / "workspaces/tier2_lab/16_weft_pepbind"
RESULTS_DIR = BASE / "results"
PREREG_PATH = BASE / "splits/VAULT_FINAL_PREREGISTRATION.md"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_qpisa_concat(splits: List[str], manifest: Dict) -> pd.DataFrame:
    frames = [load_qpisa_split_with_replicates(sp, manifest) for sp in splits]
    return pd.concat(frames, ignore_index=True) if len(frames) > 1 else frames[0]


def _load_ptyrvar_concat(tsv_name: str, splits: List[str], manifest: Dict) -> pd.DataFrame:
    frames = [load_ptyrvar_split_guarded(tsv_name, sp, manifest) for sp in splits]
    return pd.concat(frames, ignore_index=True) if len(frames) > 1 else frames[0]


def _pair_labels(scan_dict: Dict, pos_labels: List[str]) -> List[str]:
    return [f"{pos_labels[i]}:{pos_labels[j]}" for i, j in scan_dict.get("sig_pairs", [])]


def _build_qpisa_covariates_fit_transform(
    seqs: List[str],
    log2_noenz: Optional[np.ndarray] = None,
    ref: Optional[Dict] = None,
):
    """Build qPISA nuisance covariates; when `ref` is given, reuse train knots/centers/scales."""
    lens = np.array([len(s) for s in seqs], dtype=np.float64)
    cterm_k = np.array([1.0 if s[-1] == "K" else 0.0 for s in seqs], dtype=np.float64)
    has_cys = np.array([1.0 if "C" in s else 0.0 for s in seqs], dtype=np.float64)
    q_net = np.array([sum(pc.AA_CHARGE[pc.AA_TO_IDX[ch]] for ch in s) for s in seqs], dtype=np.float64)
    gravy = np.array([sum(pc.AA_HYDRO[pc.AA_TO_IDX[ch]] for ch in s) for s in seqs], dtype=np.float64)
    if ref is None:
        q_mean, g_mean = float(q_net.mean()), float(gravy.mean())
    else:
        q_mean, g_mean = ref["q_mean"], ref["g_mean"]
    qc = q_net - q_mean
    gc = gravy - g_mean
    q2, g2 = qc * qc, gc * gc
    if ref is None:
        k_lens = pc.make_quantile_knots(lens, 7)
        k_q2 = pc.make_quantile_knots(q2, 6)
        k_g2 = pc.make_quantile_knots(g2, 6)
    else:
        k_lens, k_q2, k_g2 = ref["k_lens"], ref["k_q2"], ref["k_g2"]
    blocks = [
        lens[:, None],
        (lens == 7).astype(np.float64)[:, None],
        (lens == 8).astype(np.float64)[:, None],
        pc.eval_hinge_basis(lens, k_lens),
        cterm_k[:, None],
        has_cys[:, None],
        qc[:, None],
        gc[:, None],
        q2[:, None],
        g2[:, None],
        (q2 * g2)[:, None],
        pc.eval_hinge_basis(q2, k_q2),
        pc.eval_hinge_basis(g2, k_g2),
    ]
    k_noenz = None
    if log2_noenz is not None:
        k_noenz = pc.make_quantile_knots(log2_noenz, 7) if ref is None else ref["k_noenz"]
        blocks.extend([
            log2_noenz[:, None],
            pc.eval_hinge_basis(log2_noenz, k_noenz),
        ])
    Z = np.hstack(blocks)
    if ref is None:
        z_mean = Z.mean(axis=0, keepdims=True)
        sd = Z.std(axis=0, keepdims=True)
        z_sd = np.where(sd > 1e-8, sd, 1.0)
        ref_out = {
            "q_mean": q_mean, "g_mean": g_mean,
            "k_lens": k_lens, "k_q2": k_q2, "k_g2": k_g2, "k_noenz": k_noenz,
            "z_mean": z_mean, "z_sd": z_sd,
        }
    else:
        z_mean, z_sd = ref["z_mean"], ref["z_sd"]
        ref_out = ref
    return (Z - z_mean) / z_sd, ref_out


def _encode_1d_train_test(
    X_tr: np.ndarray,
    X_te: np.ndarray,
    min_count: int = 15,
) -> Tuple[np.ndarray, np.ndarray]:
    """Train-only 1D additive AA encoding (reference AA and column filtering from X_tr only)."""
    N_tr, L = X_tr.shape
    N_te = X_te.shape[0]
    z_tr_l, z_te_l = [], []
    for l in range(L):
        cnt = np.bincount(X_tr[:, l], minlength=20)
        ref = int(np.argmax(cnt))
        for a in range(20):
            if a == ref or cnt[a] < min_count:
                continue
            ct = (X_tr[:, l] == a).astype(np.float64)
            mu_t = float(ct.mean())
            z_tr_l.append((ct - mu_t)[:, None])
            z_te_l.append(((X_te[:, l] == a).astype(np.float64) - mu_t)[:, None])
    Z1_tr = np.hstack(z_tr_l) if z_tr_l else np.zeros((N_tr, 0), dtype=np.float64)
    Z1_te = np.hstack(z_te_l) if z_te_l else np.zeros((N_te, 0), dtype=np.float64)
    return Z1_tr, Z1_te


def eval_out_of_split_paired_dd(
    X_tr: np.ndarray,
    ya_tr: np.ndarray,
    yb_tr: np.ndarray,
    cl_tr: np.ndarray,
    X_te: np.ndarray,
    ya_te: np.ndarray,
    yb_te: np.ndarray,
    cl_te: np.ndarray,
    scale_mode: str = "sym_qmap",
    Z_extra_tr: Optional[np.ndarray] = None,
    Z_extra_te: Optional[np.ndarray] = None,
    sim_n_knots: int = 30,
    sim_max_iter: int = 20,
    n_boot: int = 500,
    seed: int = 0,
) -> Dict:
    """Train paired-dd (1D SIM link + VHSE/sparse-cell residual ridge) strictly on TRAIN and eval ONCE on TEST."""
    if scale_mode not in {"sym_qmap", "raw", "zscore", "signal_sd"}:
        raise ValueError(f"Unsupported scale_mode={scale_mode!r}")
    ya_tr = np.asarray(ya_tr, dtype=np.float64)
    yb_tr = np.asarray(yb_tr, dtype=np.float64)
    ya_te = np.asarray(ya_te, dtype=np.float64)
    yb_te = np.asarray(yb_te, dtype=np.float64)
    N_tr = len(X_tr)
    N_te = len(X_te)
    cid_tr, C_tr = pc._cluster_indices(cl_tr, N_tr)
    cid_te, C_te = pc._cluster_indices(cl_te, N_te)

    Z1_tr, Z1_te = _encode_1d_train_test(X_tr, X_te, min_count=15)
    has_ext = Z_extra_tr is not None and Z_extra_tr.shape[1] > 0
    Z_ext_tr = np.asarray(Z_extra_tr, dtype=np.float64) if has_ext else np.zeros((N_tr, 0), dtype=np.float64)
    Z_ext_te = np.asarray(Z_extra_te, dtype=np.float64) if has_ext else np.zeros((N_te, 0), dtype=np.float64)

    # 1. Compute 3-fold cluster-OOF paired residual difference r_tr strictly inside TRAIN
    if C_tr >= 2:
        n_in = min(3, C_tr)
        inner_fold = pc._make_cluster_folds(cid_tr, C_tr, n_in, seed + 1200)
    else:
        if N_tr < 2:
            raise ValueError(f"Need at least 2 training samples for inner CV, got N_tr={N_tr}")
        n_in = min(3, N_tr)
        inner_fold = np.arange(N_tr, dtype=np.int32) % n_in
    r_tr = np.empty(N_tr, dtype=np.float64)
    for kf in range(n_in):
        itr, iva = inner_fold != kf, inner_fold == kf
        if not np.any(itr) or not np.any(iva):
            continue
        mu_in = Z1_tr[itr].mean(axis=0, keepdims=True)
        Z_in_tr = Z1_tr[itr] - mu_in
        Z_in_va = Z1_tr[iva] - mu_in
        if has_ext:
            mu_ei = Z_ext_tr[itr].mean(axis=0, keepdims=True)
            sd_ei = np.where(Z_ext_tr[itr].std(axis=0, keepdims=True) > 1e-8, Z_ext_tr[itr].std(axis=0, keepdims=True), 1.0)
            Z_in_tr = np.hstack([Z_in_tr, (Z_ext_tr[itr] - mu_ei) / sd_ei])
            Z_in_va = np.hstack([Z_in_va, (Z_ext_tr[iva] - mu_ei) / sd_ei])
        if scale_mode == "sym_qmap":
            yat_i, ybt_i, yav_i, ybv_i = pc._fit_apply_sym_qmap(ya_tr[itr], yb_tr[itr], ya_tr[iva], yb_tr[iva])
            _, yha_in, _, _, _, yhb_in, _, _ = pc._fit_shared_pair_sim(
                Z_in_tr, yat_i, ybt_i, Z_in_va, cid_tr[itr], sim_n_knots, sim_max_iter, 8.0
            )
            r_tr[iva] = (yav_i - yha_in) - (ybv_i - yhb_in)
        elif scale_mode == "signal_sd":
            _, yha_in, _, yha_itr, _, yhb_in, _, yhb_itr = pc._fit_shared_pair_sim(
                Z_in_tr, ya_tr[itr], yb_tr[itr], Z_in_va, cid_tr[itr], sim_n_knots, sim_max_iter, 8.0
            )
            sa_in = max(float(np.std(yha_itr)), 0.1 * float(np.std(ya_tr[itr])), 1e-6)
            sb_in = max(float(np.std(yhb_itr)), 0.1 * float(np.std(yb_tr[itr])), 1e-6)
            r_tr[iva] = (ya_tr[iva] - yha_in) / sa_in - (yb_tr[iva] - yhb_in) / sb_in
        else:
            sa_in = 1.0 if scale_mode == "raw" else max(float(np.std(ya_tr[itr])), 1e-6)
            sb_in = 1.0 if scale_mode == "raw" else max(float(np.std(yb_tr[itr])), 1e-6)
            _, yha_in, _, _, _, yhb_in, _, _ = pc._fit_shared_pair_sim(
                Z_in_tr, ya_tr[itr] / sa_in, yb_tr[itr] / sb_in, Z_in_va, cid_tr[itr], sim_n_knots, sim_max_iter, 8.0
            )
            r_tr[iva] = (ya_tr[iva] / sa_in - yha_in) - (yb_tr[iva] / sb_in - yhb_in)

    # 2. Fit full-TRAIN 1D paired-SIM model and evaluate ONCE on TEST
    mu_tr = Z1_tr.mean(axis=0, keepdims=True)
    Z1_c_tr = Z1_tr - mu_tr
    Z1_c_te = Z1_te - mu_tr
    if has_ext:
        mu_e = Z_ext_tr.mean(axis=0, keepdims=True)
        sd_e = np.where(Z_ext_tr.std(axis=0, keepdims=True) > 1e-8, Z_ext_tr.std(axis=0, keepdims=True), 1.0)
        Ze_tr = (Z_ext_tr - mu_e) / sd_e
        Ze_te = (Z_ext_te - mu_e) / sd_e
        Ztr = np.hstack([Z1_c_tr, Ze_tr])
        Zte = np.hstack([Z1_c_te, Ze_te])
    else:
        Ze_tr = np.zeros((N_tr, 0), dtype=np.float64)
        Ze_te = np.zeros((N_te, 0), dtype=np.float64)
        Ztr = Z1_c_tr
        Zte = Z1_c_te

    if scale_mode == "sym_qmap":
        yat, ybt, yav, ybv = pc._fit_apply_sym_qmap(ya_tr, yb_tr, ya_te, yb_te)
        _, yha_te, _, _, _, yhb_te, _, _ = pc._fit_shared_pair_sim(
            Ztr, yat, ybt, Zte, cid_tr, sim_n_knots, sim_max_iter, 8.0
        )
        d_te = (yav - yha_te) - (ybv - yhb_te)
    elif scale_mode == "signal_sd":
        _, yha_te, _, yha_tr, _, yhb_te, _, yhb_tr = pc._fit_shared_pair_sim(
            Ztr, ya_tr, yb_tr, Zte, cid_tr, sim_n_knots, sim_max_iter, 8.0
        )
        sa = max(float(np.std(yha_tr)), 0.1 * float(np.std(ya_tr)), 1e-6)
        sb = max(float(np.std(yhb_tr)), 0.1 * float(np.std(yb_tr)), 1e-6)
        d_te = (ya_te - yha_te) / sa - (yb_te - yhb_te) / sb
    else:
        sa = 1.0 if scale_mode == "raw" else max(float(np.std(ya_tr)), 1e-6)
        sb = 1.0 if scale_mode == "raw" else max(float(np.std(yb_tr)), 1e-6)
        _, yha_te, _, _, _, yhb_te, _, _ = pc._fit_shared_pair_sim(
            Ztr, ya_tr / sa, yb_tr / sb, Zte, cid_tr, sim_n_knots, sim_max_iter, 8.0
        )
        d_te = (ya_te / sa - yha_te) - (yb_te / sb - yhb_te)

    # 3. Train-only block-separated additive nuisance removal (`Z1` mandatory finite grid, `Z_ext` separate)
    if Z1_c_tr.shape[1] > 0:
        l2_z1_grid = (1.0, 5.0, 20.0, 80.0)
        p_z1_te, best_l2_z1, _ = pc._fit_ridge_dense_inner_cv(Z1_c_tr, r_tr, Z1_c_te, inner_fold, l2_z1_grid)
        r_tr_z1 = np.empty_like(r_tr)
        eye1 = np.eye(Z1_c_tr.shape[1], dtype=np.float64)
        for kf in range(n_in):
            itr, iva = inner_fold != kf, inner_fold == kf
            if not np.any(itr) or not np.any(iva):
                continue
            mk = Z1_c_tr[itr].mean(axis=0, keepdims=True)
            Ut, Uv = Z1_c_tr[itr] - mk, Z1_c_tr[iva] - mk
            ym = float(r_tr[itr].mean())
            wk = scipy.linalg.solve(Ut.T @ Ut + float(best_l2_z1) * eye1, Ut.T @ (r_tr[itr] - ym), assume_a="pos")
            r_tr_z1[iva] = r_tr[iva] - (ym + Uv @ wk)
        d_te_z1 = d_te - p_z1_te
    else:
        best_l2_z1 = 1e9
        p_z1_te = np.full(N_te, float(r_tr.mean()), dtype=np.float64)
        r_tr_z1 = np.empty_like(r_tr)
        for kf in range(n_in):
            itr, iva = inner_fold != kf, inner_fold == kf
            if not np.any(itr) or not np.any(iva):
                continue
            r_tr_z1[iva] = r_tr[iva] - float(r_tr[itr].mean())
        d_te_z1 = d_te - p_z1_te

    if has_ext:
        l2_ext_grid = (50.0, 250.0, 1000.0, 5000.0, 25000.0, 1e9)
        p_ext_te, best_l2_ext, _ = pc._fit_ridge_dense_inner_cv(Ze_tr, r_tr_z1, Ze_te, inner_fold, l2_ext_grid)
        if float(best_l2_ext) >= 1e8:
            p_ext_te = np.full(N_te, float(r_tr_z1.mean()), dtype=np.float64)
            r_tr_orth = np.empty_like(r_tr_z1)
            for kf in range(n_in):
                itr, iva = inner_fold != kf, inner_fold == kf
                if not np.any(itr) or not np.any(iva):
                    continue
                r_tr_orth[iva] = r_tr_z1[iva] - float(r_tr_z1[itr].mean())
        else:
            r_tr_orth = np.empty_like(r_tr_z1)
            eye_e = np.eye(Ze_tr.shape[1], dtype=np.float64)
            for kf in range(n_in):
                itr, iva = inner_fold != kf, inner_fold == kf
                if not np.any(itr) or not np.any(iva):
                    continue
                mk = Ze_tr[itr].mean(axis=0, keepdims=True)
                Ut, Uv = Ze_tr[itr] - mk, Ze_tr[iva] - mk
                ym = float(r_tr_z1[itr].mean())
                wk = scipy.linalg.solve(Ut.T @ Ut + float(best_l2_ext) * eye_e, Ut.T @ (r_tr_z1[itr] - ym), assume_a="pos")
                r_tr_orth[iva] = r_tr_z1[iva] - (ym + Uv @ wk)
        d_te_orth = d_te_z1 - p_ext_te
        pred_add_te = p_z1_te + p_ext_te
    else:
        best_l2_ext = 1e9
        r_tr_orth = r_tr_z1
        d_te_orth = d_te_z1
        pred_add_te = p_z1_te

    # 4. Fit strictly TRAIN-tuned 2D pairwise residual ridge predictors on r_tr_orth and score d_te_orth once
    l2_grid = (30.0, 150.0, 600.0, 2500.0, 10000.0, 50000.0, 250000.0, 1e9)
    p0_orth = np.full(N_te, float(r_tr_orth.mean()), dtype=np.float64)

    tables_tr = pc.fit_site_harmonic_tables(X_tr)
    Fv_tr = pc._build_pairwise_vhse_matrix(X_tr, tables_tr)
    Fv_te = pc._build_pairwise_vhse_matrix(X_te, tables_tr)
    if Fv_tr.shape[1] > 0:
        mu_fv = Fv_tr.mean(axis=0, keepdims=True)
        Fv_tr -= mu_fv
        Fv_te -= mu_fv
    p_vh_te, best_l2_v, neg_mse_v = pc._fit_ridge_dense_inner_cv(Fv_tr, r_tr_orth, Fv_te, inner_fold, l2_grid)

    S_tr, S_te = pc._build_pairwise_cell_train_val(X_tr, X_te, min_count=10)
    p_un_te = pc._eval_unif_continuous_cv(
        Fv_tr, r_tr_orth, Fv_te, S_tr, S_te, cid_tr, C_tr, inner_fold, l2_grid, best_l2_v, neg_mse_v, p_vh_te
    )
    if S_tr.shape[1] > 0:
        p_c3_te, _, _ = pc._fit_ridge_sparse_inner_cv(S_tr, r_tr_orth, S_te, inner_fold, l2_grid)
    else:
        p_c3_te = p0_orth.copy()

    var_d = float(np.var(d_te_orth)) + 1e-12
    sd_tol = 1e-5 * np.sqrt(var_d)
    if float(np.std(p_vh_te - p0_orth)) < sd_tol:
        p_vh_te = p0_orth.copy()
    if float(np.std(p_un_te - p0_orth)) < sd_tol:
        p_un_te = p0_orth.copy()
    if float(np.std(p_c3_te - p0_orth)) < sd_tol:
        p_c3_te = p0_orth.copy()

    e0 = (d_te_orth - p0_orth) ** 2
    ev = (d_te_orth - p_vh_te) ** 2
    eu = (d_te_orth - p_un_te) ** 2
    ec = (d_te_orth - p_c3_te) ** 2

    var_d_raw = float(np.var(d_te)) + 1e-12
    e0_raw = (d_te - float(r_tr.mean())) ** 2
    e_add = (d_te - pred_add_te) ** 2
    e_tot = (d_te - (pred_add_te + p_un_te)) ** 2
    return {
        "N_tr": int(N_tr),
        "C_tr": int(C_tr),
        "N_te": int(N_te),
        "C_te": int(C_te),
        "scale_mode": scale_mode,
        "best_l2_z1": float(best_l2_z1),
        "best_l2_ext": float(best_l2_ext),
        "var_d_raw": float(var_d_raw),
        "var_d_orth": float(var_d),
        "explained_var_add_only": float(np.mean(e0_raw - e_add)),
        "explained_var_unif": float(np.mean(e0 - eu)),
        "explained_var_unif_above_add": float(np.mean(e_add - e_tot)),
        "r2_vhse": float(1.0 - np.mean(ev) / var_d),
        "r2_unif": float(1.0 - np.mean(eu) / var_d),
        "r2_cell361": float(1.0 - np.mean(ec) / var_d),
        "dR2_vhse_vs_null": pc.cluster_paired_boot_ci((e0 - ev) / var_d, cid_te, n_boot=n_boot, seed=seed + 31),
        "dR2_unif_vs_null": pc.cluster_paired_boot_ci((e0 - eu) / var_d, cid_te, n_boot=n_boot, seed=seed + 32),
        "dR2_cell361_vs_null": pc.cluster_paired_boot_ci((e0 - ec) / var_d, cid_te, n_boot=n_boot, seed=seed + 33),
        "dR2_unif_minus_cell361": pc.cluster_paired_boot_ci((ec - eu) / var_d, cid_te, n_boot=n_boot, seed=seed + 34),
        "dR2_add_only_vs_null": pc.cluster_paired_boot_ci((e0_raw - e_add) / var_d_raw, cid_te, n_boot=n_boot, seed=seed + 35),
        "dR2_unif_minus_add_only": pc.cluster_paired_boot_ci((e_add - e_tot) / var_d_raw, cid_te, n_boot=n_boot, seed=seed + 36),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["dev_to_valdev_parity", "unseal_vault_final"], default="dev_to_valdev_parity")
    parser.add_argument("--confirm-audit3-preunseal-go", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    if args.mode == "unseal_vault_final":
        if not args.confirm_audit3_preunseal_go:
            print("REFUSED: --mode unseal_vault_final requires explicit --confirm-audit3-preunseal-go after AUDIT 3 pre-unseal GO.", file=sys.stderr)
            sys.exit(2)
        if args.force:
            print("REFUSED: --force is forbidden on unseal_vault_final to enforce single-shot confirmatory run.", file=sys.stderr)
            sys.exit(2)
        if not PREREG_PATH.exists():
            print(f"REFUSED: Missing frozen pre-registration file before unseal: {PREREG_PATH}", file=sys.stderr)
            sys.exit(2)
        out_path = RESULTS_DIR / "v06_vault_final_confirmatory.json"
        if out_path.exists():
            print(f"REFUSED: Output already exists (no-overwrite guard): {out_path}", file=sys.stderr)
            sys.exit(2)
        train_splits = ["DEV", "VAL_DEV"]
        eval_split = "VAULT_FINAL"
    else:
        out_path = RESULTS_DIR / "v06_dev_to_valdev_parity.json"
        if out_path.exists() and not args.force:
            print(f"REFUSED: Output already exists (no-overwrite guard): {out_path}", file=sys.stderr)
            sys.exit(2)
        train_splits = ["DEV"]
        eval_split = "VAL_DEV"

    t0 = time.time()
    with open(SPLIT_HASH_FILE, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    input_hashes = _verify_all_input_hashes(manifest)
    prereg_sha = _sha256(PREREG_PATH) if PREREG_PATH.exists() else None

    df_q_tr = _load_qpisa_concat(train_splits, manifest)
    df_q_ev = load_qpisa_split_with_replicates(eval_split, manifest)
    df_k_tr = _load_ptyrvar_concat("ptyrvar_kinases.tsv", train_splits, manifest)
    df_k_ev = load_ptyrvar_split_guarded("ptyrvar_kinases.tsv", eval_split, manifest)
    df_s_tr = _load_ptyrvar_concat("ptyrvar_sh2.tsv", train_splits, manifest)
    df_s_ev = load_ptyrvar_split_guarded("ptyrvar_sh2.tsv", eval_split, manifest)
    df_0_ev = load_ptyrvar_split_guarded("ptyrvar_tyrfree.tsv", eval_split, manifest)

    # Disjointness assertions between training and evaluation cohorts
    if set(df_q_tr["cluster_id"].unique()) & set(df_q_ev["cluster_id"].unique()):
        raise RuntimeError("qPISA cluster overlap between train and eval splits!")
    if set(df_k_tr["cluster_id"].unique()) & set(df_k_ev["cluster_id"].unique()):
        raise RuntimeError("pTyr-Var cluster overlap between train and eval splits!")
    if set(df_s_tr["cluster_id"].unique()) & set(df_s_ev["cluster_id"].unique()):
        raise RuntimeError("pTyr-Var SH2 cluster overlap between train and eval splits!")

    seqs6_tr = df_q_tr["Sequence"].tolist()
    seqs6_ev = df_q_ev["Sequence"].tolist()
    X6_tr, X6_ev = _encode_win(seqs6_tr, 6), _encode_win(seqs6_ev, 6)
    X3_tr, X3_ev = X6_tr[:, :3], X6_ev[:, :3]
    cl6_tr = df_q_tr["cluster_id"].values.astype(np.int64)
    cl6_ev = df_q_ev["cluster_id"].values.astype(np.int64)
    Z6_cov_tr, cov_ref_tr = _build_qpisa_covariates_fit_transform(seqs6_tr, df_q_tr["log2_noenz"].values, ref=None)
    Z6_cov_ev_oos, _ = _build_qpisa_covariates_fit_transform(seqs6_ev, df_q_ev["log2_noenz"].values, ref=cov_ref_tr)
    Z6_cov_ev = build_qpisa_covariates(seqs6_ev, df_q_ev["log2_noenz"].values)

    mask10_tr = df_q_tr["Sequence"].str.len().values >= 10
    seqs10_tr = df_q_tr.loc[mask10_tr, "Sequence"].tolist()
    X8_tr = _encode_win(seqs10_tr, 8)
    cl8_tr = df_q_tr.loc[mask10_tr, "cluster_id"].values.astype(np.int64)
    Z8_cov_tr, cov8_ref_tr = _build_qpisa_covariates_fit_transform(
        seqs10_tr, df_q_tr.loc[mask10_tr, "log2_noenz"].values, ref=None
    )
    Z8_nonoenz_tr, noenz8_ref_tr = _build_qpisa_covariates_fit_transform(seqs10_tr, None, ref=None)

    mask10_ev = df_q_ev["Sequence"].str.len().values >= 10
    seqs10_ev = df_q_ev.loc[mask10_ev, "Sequence"].tolist()
    X8_ev = _encode_win(seqs10_ev, 8)
    cl8_ev = df_q_ev.loc[mask10_ev, "cluster_id"].values.astype(np.int64)
    Z8_cov_ev_oos, _ = _build_qpisa_covariates_fit_transform(
        seqs10_ev, df_q_ev.loc[mask10_ev, "log2_noenz"].values, ref=cov8_ref_tr
    )
    Z8_nonoenz_ev_oos, _ = _build_qpisa_covariates_fit_transform(seqs10_ev, None, ref=noenz8_ref_tr)
    Z8_cov_ev = build_qpisa_covariates(seqs10_ev, df_q_ev.loc[mask10_ev, "log2_noenz"].values)

    out: Dict = {
        "metadata": {
            **pc.get_run_metadata("run_v06_vault_final.py", {
                "mode": args.mode,
                "train_splits": train_splits,
                "eval_split": eval_split,
                "n_boot": 500,
                "sim_n_knots_qpisa": 30,
                "sim_max_iter_qpisa": 20,
                "sim_n_knots_ptyr": 18,
                "sim_max_iter_ptyr": 15,
                "primary_dd_baseline": "common_no1_6",
                "primary_dd_scale_mode": "sym_qmap",
                "h2_design": "pooled_oos",
                "hypotheses": ["H1", "H2_Primary", "H3"],
            }),
            "input_sha256": input_hashes,
            "prereg_sha256": prereg_sha,
            "split_hashes_sha256": _sha256(SPLIT_HASH_FILE),
        },
        "sizes": {
            "train_qpisa_6mer": {"N": int(len(X6_tr)), "C": int(len(np.unique(cl6_tr)))},
            "eval_qpisa_6mer": {"N": int(len(X6_ev)), "C": int(len(np.unique(cl6_ev)))},
            "train_qpisa_8mer_ge10": {"N": int(len(X8_tr)), "C": int(len(np.unique(cl8_tr)))},
            "eval_qpisa_8mer_ge10": {"N": int(len(X8_ev)), "C": int(len(np.unique(cl8_ev)))},
            "train_ptyrvar_singleY": {"N": int(len(df_k_tr)), "C": int(df_k_tr["cluster_id"].nunique())},
            "eval_ptyrvar_singleY": {"N": int(len(df_k_ev)), "C": int(df_k_ev["cluster_id"].nunique())},
            "eval_ptyrvar_tyrfree": {"N": int(len(df_0_ev)), "C": int(df_0_ev["cluster_id"].nunique())},
        },
        "H1_qpisa_monotone_floor": {},
        "H2_qpisa_dd_contrast": {"controls": {}},
        "H3_ptyrvar_monotone_link": {"kinases": {}, "sh2_and_antibody": {}, "tyrfree_data_check": {}, "diagnostic_standalone_cv": {}},
    }

    # --- H1: qPISA Monotone-Floor Mirage (Pooled Train -> Eval + Standalone Eval Residuals) ---
    print(f"=== [{args.mode} | train={'+'.join(train_splits)} -> eval={eval_split}] H1: qPISA Monotone-Floor ===", flush=True)
    y_dpp_tr = np.minimum(df_q_tr["y_dpp4_common"].values, 0.0)
    y_dpf_tr = np.minimum(df_q_tr["y_dpf3_common"].values, 0.0)
    y_dpp_ev = np.minimum(df_q_ev["y_dpp4_common"].values, 0.0)
    y_dpf_ev = np.minimum(df_q_ev["y_dpf3_common"].values, 0.0)

    h1_specs = [
        ("Ce_DPF3_3site_clamped_nocov", X3_tr, X3_ev, y_dpf_tr, y_dpf_ev, None, None, None, POS3, 101),
        ("Ce_DPF3_3site_clamped_cov", X3_tr, X3_ev, y_dpf_tr, y_dpf_ev, Z6_cov_tr, Z6_cov_ev_oos, Z6_cov_ev, POS3, 102),
        ("Ce_DPF3_6site_clamped_nocov", X6_tr, X6_ev, y_dpf_tr, y_dpf_ev, None, None, None, POS6, 103),
        ("Ce_DPF3_6site_clamped_cov", X6_tr, X6_ev, y_dpf_tr, y_dpf_ev, Z6_cov_tr, Z6_cov_ev_oos, Z6_cov_ev, POS6, 104),
        ("Hs_DPP4_3site_clamped_nocov", X3_tr, X3_ev, y_dpp_tr, y_dpp_ev, None, None, None, POS3, 105),
        ("Hs_DPP4_3site_clamped_cov", X3_tr, X3_ev, y_dpp_tr, y_dpp_ev, Z6_cov_tr, Z6_cov_ev_oos, Z6_cov_ev, POS3, 106),
        ("Hs_DPP4_6site_clamped_nocov", X6_tr, X6_ev, y_dpp_tr, y_dpp_ev, None, None, None, POS6, 107),
        ("Hs_DPP4_6site_clamped_cov", X6_tr, X6_ev, y_dpp_tr, y_dpp_ev, Z6_cov_tr, Z6_cov_ev_oos, Z6_cov_ev, POS6, 108),
    ]
    for lbl, Xtr_h, Xev_h, ytr_h, yev_h, Ztr_h, Zev_oos_h, Zev_sa_h, pos_h, sd in h1_specs:
        oos = pc.eval_out_of_split_sim(
            Xtr_h, ytr_h, cl6_tr, Xev_h, yev_h, cl6_ev,
            Z_extra_tr=Ztr_h, Z_extra_te=Zev_oos_h, sim_n_knots=30, sim_max_iter=20, n_boot_ci=500, seed=sd,
        )
        ev_cv = pc.eval_continuous_sim_cv(
            Xev_h, yev_h, cluster_ids=cl6_ev, Z_extra=Zev_sa_h, sim_n_knots=30, sim_max_iter=20, seed=sd + 20,
        )
        ev_sc = pc.scan_continuous_sim(
            Xev_h, yev_h, cluster_ids=cl6_ev, Z_extra=Zev_sa_h, sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=sd + 40,
        )
        out["H1_qpisa_monotone_floor"][lbl] = {
            "pooled_oos": oos,
            "eval_standalone_cv": ev_cv,
            "eval_standalone_scan": _summarize_scan(ev_sc, pos_h),
        }
        bd = oos["boot_diff_sim_vs_olspair"]
        print(
            f"  [{lbl:28s} {oos['sim_model_kind']:6s}] OOS: OLSP={oos['r2_ols_pair']:.4f} SIM={oos['r2_sim_1d']:.4f} "
            f"(d={bd['est']:+.4f} {bd['ci95']}) | eval_dR2_u={ev_cv['dR2_unif_vs_sim1d']['est']:+.5f}",
            flush=True,
        )

    # --- H2-Primary: qPISA 8mer_ge10 Differential Pairwise Structure in Paired Contrast (Pooled OOS, sym_qmap) ---
    print(f"=== [{args.mode} | train={'+'.join(train_splits)} -> eval={eval_split}] H2-Primary: Paired dd OOS (8mer_ge10, sym_qmap, 30/20/500) ===", flush=True)
    y8_dpp_tr = df_q_tr.loc[mask10_tr, "y_dpp4_common"].values
    y8_dpf_tr = df_q_tr.loc[mask10_tr, "y_dpf3_common"].values
    y8_dpp_ev = df_q_ev.loc[mask10_ev, "y_dpp4_common"].values
    y8_dpf_ev = df_q_ev.loc[mask10_ev, "y_dpf3_common"].values

    oos_dd8 = eval_out_of_split_paired_dd(
        X8_tr, y8_dpp_tr, y8_dpf_tr, cl8_tr,
        X8_ev, y8_dpp_ev, y8_dpf_ev, cl8_ev,
        scale_mode="sym_qmap", Z_extra_tr=Z8_cov_tr, Z_extra_te=Z8_cov_ev_oos,
        sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=201,
    )
    # Non-gating standalone eval scan for exploratory pair-level attribution only
    dd8_ev_scan = pc.scan_continuous_paired_dd(
        X8_ev, y8_dpp_ev, y8_dpf_ev, cluster_ids=cl8_ev, scale_mode="sym_qmap", n_boot=500, seed=201,
        Z_extra=Z8_cov_ev, sim_n_knots=30, sim_max_iter=20,
    )
    dd8_sc = _summarize_scan(dd8_ev_scan, POS8)
    out["H2_qpisa_dd_contrast"]["primary_8mer_ge10"] = {
        "oos_dd_r2": oos_dd8,
        "exploratory_eval_scan": dd8_sc,
        "exploratory_eval_cv_dR2_unif": dd8_ev_scan["cv_dd_r2"]["dR2_unif_vs_null"],
        "exploratory_sig_pair_labels": _pair_labels(dd8_sc, POS8),
    }
    print(
        f"  [PRIMARY 8mer_ge10 OOS] l2=({oos_dd8['best_l2_z1']:.0f},{oos_dd8['best_l2_ext']:.0f}) "
        f"add={oos_dd8['dR2_add_only_vs_null']['est']:+.5f} dR2_u={oos_dd8['dR2_unif_vs_null']['est']:+.5f} {oos_dd8['dR2_unif_vs_null']['ci95']} "
        f"expvar={oos_dd8['explained_var_unif']:+.5f} | exploratory scan={_pair_labels(dd8_sc, POS8)}",
        flush=True,
    )

    oos_dd6 = eval_out_of_split_paired_dd(
        X6_tr, df_q_tr["y_dpp4_common"].values, df_q_tr["y_dpf3_common"].values, cl6_tr,
        X6_ev, df_q_ev["y_dpp4_common"].values, df_q_ev["y_dpf3_common"].values, cl6_ev,
        scale_mode="sym_qmap", Z_extra_tr=Z6_cov_tr, Z_extra_te=Z6_cov_ev_oos,
        sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=202,
    )
    out["H2_qpisa_dd_contrast"]["sensitivity_6mer"] = {
        "oos_dd_r2": oos_dd6,
    }

    no_tr8 = df_q_tr.loc[mask10_tr, "log2_noenz"].values
    no_ev8 = df_q_ev.loc[mask10_ev, "log2_noenz"].values
    dpp_tr8 = [df_q_tr.loc[mask10_tr, c].values - no_tr8 for c in ("dpp4_1", "dpp4_2", "dpp4_3")]
    dpf_tr8 = [df_q_tr.loc[mask10_tr, c].values - no_tr8 for c in ("dpf3_1", "dpf3_2", "dpf3_3")]
    dpp_ev8 = [df_q_ev.loc[mask10_ev, c].values - no_ev8 for c in ("dpp4_1", "dpp4_2", "dpp4_3")]
    dpf_ev8 = [df_q_ev.loc[mask10_ev, c].values - no_ev8 for c in ("dpf3_1", "dpf3_2", "dpf3_3")]
    # Rank maps are computed strictly separately inside train and inside eval (zero split leakage).
    ctrl_specs = [
        ("DPP4_r1_vs_r2", dpp_tr8[0], dpp_tr8[1], dpp_ev8[0], dpp_ev8[1], Z8_cov_tr, Z8_cov_ev_oos, 211),
        ("DPP4_r2_vs_r3", dpp_tr8[1], dpp_tr8[2], dpp_ev8[1], dpp_ev8[2], Z8_cov_tr, Z8_cov_ev_oos, 212),
        ("DPP4_r1_vs_r3", dpp_tr8[0], dpp_tr8[2], dpp_ev8[0], dpp_ev8[2], Z8_cov_tr, Z8_cov_ev_oos, 213),
        ("DPF3_r1_vs_r2", dpf_tr8[0], dpf_tr8[1], dpf_ev8[0], dpf_ev8[1], Z8_cov_tr, Z8_cov_ev_oos, 214),
        ("DPF3_r2_vs_r3", dpf_tr8[1], dpf_tr8[2], dpf_ev8[1], dpf_ev8[2], Z8_cov_tr, Z8_cov_ev_oos, 215),
        ("DPF3_r1_vs_r3", dpf_tr8[0], dpf_tr8[2], dpf_ev8[0], dpf_ev8[2], Z8_cov_tr, Z8_cov_ev_oos, 216),
        ("DPP4_r1_vs_T_g15_c010_r2", dpp_tr8[0], _T_monotone(dpp_tr8[1], 1.5, 0.10), dpp_ev8[0], _T_monotone(dpp_ev8[1], 1.5, 0.10), Z8_cov_tr, Z8_cov_ev_oos, 217),
        ("DPF3_r1_vs_T_g15_c010_r2", dpf_tr8[0], _T_monotone(dpf_tr8[1], 1.5, 0.10), dpf_ev8[0], _T_monotone(dpf_ev8[1], 1.5, 0.10), Z8_cov_tr, Z8_cov_ev_oos, 218),
        ("DPP4_r1_vs_r2_to_DPF3_marg", dpp_tr8[0], _rank_map(dpp_tr8[1], y8_dpf_tr), dpp_ev8[0], _rank_map(dpp_ev8[1], y8_dpf_ev), Z8_cov_tr, Z8_cov_ev_oos, 219),
        ("DPF3_r1_vs_r2_to_DPP4_marg", dpf_tr8[0], _rank_map(dpf_tr8[1], y8_dpp_tr), dpf_ev8[0], _rank_map(dpf_ev8[1], y8_dpp_ev), Z8_cov_tr, Z8_cov_ev_oos, 220),
        ("noenz_135_vs_246",
         df_q_tr.loc[mask10_tr, ["no1", "no3", "no5"]].mean(axis=1).values,
         df_q_tr.loc[mask10_tr, ["no2", "no4", "no6"]].mean(axis=1).values,
         df_q_ev.loc[mask10_ev, ["no1", "no3", "no5"]].mean(axis=1).values,
         df_q_ev.loc[mask10_ev, ["no2", "no4", "no6"]].mean(axis=1).values,
         Z8_nonoenz_tr, Z8_nonoenz_ev_oos, 221),
    ]
    for lbl, ya_tr, yb_tr, ya_ev, yb_ev, Zw_tr, Zw_ev, sd in ctrl_specs:
        rc = eval_out_of_split_paired_dd(
            X8_tr, ya_tr, yb_tr, cl8_tr,
            X8_ev, ya_ev, yb_ev, cl8_ev,
            scale_mode="sym_qmap", Z_extra_tr=Zw_tr, Z_extra_te=Zw_ev,
            sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=sd,
        )
        out["H2_qpisa_dd_contrast"]["controls"][lbl] = {
            "oos_dd_r2": rc,
        }
        print(
            f"  [CTRL OOS {lbl:27s}] l2=({rc['best_l2_z1']:.0f},{rc['best_l2_ext']:.0f}) "
            f"add={rc['dR2_add_only_vs_null']['est']:+.5f} dR2_u={rc['dR2_unif_vs_null']['est']:+.5f} {rc['dR2_unif_vs_null']['ci95']} "
            f"expvar={rc['explained_var_unif']:+.6f} p={rc['dR2_unif_vs_null']['p_boot_le0']:.4f}",
            flush=True,
        )

    # --- H3: pTyr-Var Monotone-Link 1D Gain (Pooled Train -> Eval + Standalone Eval Diagnostic) ---
    print(f"=== [{args.mode} | train={'+'.join(train_splits)} -> eval={eval_split}] H3: pTyr-Var 1D Gain ===", flush=True)
    kinases = ["c-Src", "Fyn", "Hck", "c-Abl", "AncSZ", "FGFR1", "EPHB1"]
    active4 = {"c-Src", "Fyn", "Hck", "FGFR1"}
    for idx, kname in enumerate(kinases):
        col = f"log2_{kname}"
        v1 = df_k_ev[col].dropna().values
        v0 = df_0_ev[col].dropna().values
        out["H3_ptyrvar_monotone_link"]["tyrfree_data_check"][kname] = {
            "n_1Y": int(len(v1)), "mean_1Y": round(float(np.mean(v1)), 4), "sd_1Y": round(float(np.std(v1)), 4),
            "n_0Y": int(len(v0)), "mean_0Y": round(float(np.mean(v0)), 4), "sd_0Y": round(float(np.std(v0)), 4),
        }
        sub_tr = df_k_tr.loc[np.isfinite(df_k_tr[col].values)]
        sub_ev = df_k_ev.loc[np.isfinite(df_k_ev[col].values)]
        oos = pc.eval_out_of_split_sim(
            _encode_flank10(sub_tr["Flank10"].tolist()), sub_tr[col].values.astype(np.float64), sub_tr["cluster_id"].values.astype(np.int64),
            _encode_flank10(sub_ev["Flank10"].tolist()), sub_ev[col].values.astype(np.float64), sub_ev["cluster_id"].values.astype(np.int64),
            sim_n_knots=18, sim_max_iter=15, n_boot_ci=500, seed=300 + idx,
        )
        out["H3_ptyrvar_monotone_link"]["kinases"][kname] = {"pooled_oos": oos}
        bd = oos["boot_diff_sim_vs_ols1d"]
        print(
            f"  [Kin {kname:6s} {oos['sim_model_kind']:6s}] OLS1D={oos['r2_ols_1d']:.4f} OLSP={oos['r2_ols_pair']:.4f} "
            f"SIM={oos['r2_sim_1d']:.4f} (SIM-OLS1D={bd['est']:+.4f} {bd['ci95']})",
            flush=True,
        )
        if kname in active4:
            cv_diag = pc.eval_continuous_sim_cv(
                _encode_flank10(sub_ev["Flank10"].tolist()), sub_ev[col].values.astype(np.float64),
                cluster_ids=sub_ev["cluster_id"].values.astype(np.int64), sim_n_knots=18, sim_max_iter=15, seed=350 + idx,
            )
            out["H3_ptyrvar_monotone_link"]["diagnostic_standalone_cv"][kname] = cv_diag

    for idx, sname in enumerate(["c-Src", "SHP2-C", "Grb2", "4G10"]):
        col = f"log2_{sname}"
        sub_tr = df_s_tr.loc[np.isfinite(df_s_tr[col].values)]
        sub_ev = df_s_ev.loc[np.isfinite(df_s_ev[col].values)]
        oos = pc.eval_out_of_split_sim(
            _encode_flank10(sub_tr["Flank10"].tolist()), sub_tr[col].values.astype(np.float64), sub_tr["cluster_id"].values.astype(np.int64),
            _encode_flank10(sub_ev["Flank10"].tolist()), sub_ev[col].values.astype(np.float64), sub_ev["cluster_id"].values.astype(np.int64),
            sim_n_knots=18, sim_max_iter=15, n_boot_ci=500, seed=400 + idx,
        )
        out["H3_ptyrvar_monotone_link"]["sh2_and_antibody"][sname] = {"pooled_oos": oos}
        bd = oos["boot_diff_sim_vs_ols1d"]
        print(
            f"  [SH2 {sname:6s} {oos['sim_model_kind']:6s}] OLS1D={oos['r2_ols_1d']:.4f} SIM={oos['r2_sim_1d']:.4f} "
            f"(SIM-OLS1D={bd['est']:+.4f} {bd['ci95']})",
            flush=True,
        )

    out["elapsed_s"] = round(time.time() - t0, 2)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nDONE {args.mode} ({eval_split}) in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()

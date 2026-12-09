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
from typing import Dict, List

import numpy as np
import pandas as pd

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

    mask10_ev = df_q_ev["Sequence"].str.len().values >= 10
    seqs10_ev = df_q_ev.loc[mask10_ev, "Sequence"].tolist()
    X8_ev = _encode_win(seqs10_ev, 8)
    cl8_ev = df_q_ev.loc[mask10_ev, "cluster_id"].values.astype(np.int64)
    Z8_cov_ev = build_qpisa_covariates(seqs10_ev, df_q_ev.loc[mask10_ev, "log2_noenz"].values)
    Z8_nonoenz_ev = build_qpisa_covariates(seqs10_ev, None)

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
                "hypotheses": ["H1", "H2_Primary", "H3"],
            }),
            "input_sha256": input_hashes,
            "prereg_sha256": prereg_sha,
            "split_hashes_sha256": _sha256(SPLIT_HASH_FILE),
        },
        "sizes": {
            "train_qpisa_6mer": {"N": int(len(X6_tr)), "C": int(len(np.unique(cl6_tr)))},
            "eval_qpisa_6mer": {"N": int(len(X6_ev)), "C": int(len(np.unique(cl6_ev)))},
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

    # --- H2-Primary: qPISA 8mer_ge10 Differential Pairwise Structure in Paired Contrast (sym_qmap) ---
    print(f"=== [{eval_split}] H2-Primary: Differential Pairwise Structure (8mer_ge10, sym_qmap, 30/20/500) ===", flush=True)
    y8_dpp = df_q_ev.loc[mask10_ev, "y_dpp4_common"].values
    y8_dpf = df_q_ev.loc[mask10_ev, "y_dpf3_common"].values
    dd8 = pc.scan_continuous_paired_dd(
        X8_ev, y8_dpp, y8_dpf, cluster_ids=cl8_ev, scale_mode="sym_qmap", n_boot=500, seed=201,
        Z_extra=Z8_cov_ev, sim_n_knots=30, sim_max_iter=20,
    )
    dd8_sc = _summarize_scan(dd8, POS8)
    out["H2_qpisa_dd_contrast"]["primary_8mer_ge10"] = {
        "cv_dd_r2": dd8["cv_dd_r2"],
        "exploratory_scan": dd8_sc,
        "exploratory_sig_pair_labels": _pair_labels(dd8_sc, POS8),
    }
    print(
        f"  [PRIMARY 8mer_ge10] dR2_u={dd8['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} {dd8['cv_dd_r2']['dR2_unif_vs_null']['ci95']} "
        f"| exploratory scan={_pair_labels(dd8_sc, POS8)}",
        flush=True,
    )

    dd6 = pc.scan_continuous_paired_dd(
        X6_ev, df_q_ev["y_dpp4_common"].values, df_q_ev["y_dpf3_common"].values,
        cluster_ids=cl6_ev, scale_mode="sym_qmap", n_boot=500, seed=202,
        Z_extra=Z6_cov_ev, sim_n_knots=30, sim_max_iter=20,
    )
    dd6_sc = _summarize_scan(dd6, POS6)
    out["H2_qpisa_dd_contrast"]["sensitivity_6mer"] = {
        "cv_dd_r2": dd6["cv_dd_r2"],
        "exploratory_scan": dd6_sc,
        "exploratory_sig_pair_labels": _pair_labels(dd6_sc, POS6),
    }

    no_all8 = df_q_ev.loc[mask10_ev, "log2_noenz"].values
    dpp_r = [df_q_ev.loc[mask10_ev, c].values - no_all8 for c in ("dpp4_1", "dpp4_2", "dpp4_3")]
    dpf_r = [df_q_ev.loc[mask10_ev, c].values - no_all8 for c in ("dpf3_1", "dpf3_2", "dpf3_3")]
    ctrl_specs = [
        ("DPP4_r1_vs_r2", dpp_r[0], dpp_r[1], Z8_cov_ev, 211),
        ("DPP4_r2_vs_r3", dpp_r[1], dpp_r[2], Z8_cov_ev, 212),
        ("DPP4_r1_vs_r3", dpp_r[0], dpp_r[2], Z8_cov_ev, 213),
        ("DPF3_r1_vs_r2", dpf_r[0], dpf_r[1], Z8_cov_ev, 214),
        ("DPF3_r2_vs_r3", dpf_r[1], dpf_r[2], Z8_cov_ev, 215),
        ("DPF3_r1_vs_r3", dpf_r[0], dpf_r[2], Z8_cov_ev, 216),
        ("DPP4_r1_vs_T_g15_c010_r2", dpp_r[0], _T_monotone(dpp_r[1], 1.5, 0.10), Z8_cov_ev, 217),
        ("DPF3_r1_vs_T_g15_c010_r2", dpf_r[0], _T_monotone(dpf_r[1], 1.5, 0.10), Z8_cov_ev, 218),
        ("DPP4_r1_vs_r2_to_DPF3_marg", dpp_r[0], _rank_map(dpp_r[1], y8_dpf), Z8_cov_ev, 219),
        ("DPF3_r1_vs_r2_to_DPP4_marg", dpf_r[0], _rank_map(dpf_r[1], y8_dpp), Z8_cov_ev, 220),
        ("noenz_135_vs_246", df_q_ev.loc[mask10_ev, ["no1", "no3", "no5"]].mean(axis=1).values,
         df_q_ev.loc[mask10_ev, ["no2", "no4", "no6"]].mean(axis=1).values, Z8_nonoenz_ev, 221),
    ]
    for lbl, ya, yb, Zw, sd in ctrl_specs:
        rc = pc.scan_continuous_paired_dd(
            X8_ev, ya, yb, cluster_ids=cl8_ev, scale_mode="sym_qmap", n_boot=500, seed=sd,
            Z_extra=Zw, sim_n_knots=30, sim_max_iter=20,
        )
        rsc = _summarize_scan(rc, POS8)
        out["H2_qpisa_dd_contrast"]["controls"][lbl] = {
            "cv_dd_r2": rc["cv_dd_r2"],
            "scan": rsc,
            "sig_pair_labels": _pair_labels(rsc, POS8),
        }
        print(
            f"  [CTRL {lbl:27s}] u={rsc['n_sig_unif']} pairs={_pair_labels(rsc, POS8)} "
            f"dR2_u={rc['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} {rc['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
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

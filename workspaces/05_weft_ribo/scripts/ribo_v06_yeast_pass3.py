#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) Pass 3 — Yeast RNase I (GSE89704) v0.6 Remediation (T05-S14, S15, S16, S19, S20).

STRICT VAULT GOVERNANCE:
  - Uses locked `load_dev_single_exon_orfs` (`sealed_skipped == 2,983`; MANDATORY FIRST-LINE PARSER GUARD).
  - VAL_DEV and VAULT_FINAL footprint counts remain 100% SEALED.
  - Reuses the exact sequence/annotation-only `splits/yeast_paralog_clusters.json` (zero DEV fold changes).
  - Locked engine `ribo_v02_harmonic_skat_gate.py` is UNCHANGED (`engine_sha256 == 0987c5dc...`).
  - Imports ZERO TensorFlow in the parent driver so host RAM stays < 2.0 GB; MLP runs via
    isolated CUDA subprocess `ribo_v06_mlp_gpu_worker.py` (`spliceai` env).

Addresses:
  - T05-S14: Evaluates interior-tuned single-triad `Dense21_Plus_DenseTriEPA` (`cnt>=15`), double-triad
    `Dense21_Plus_Tri2_min1` (`(-2,-1,0) + (-3,-2,-1)`, `min_cell_n=1`), and harmonic double-triad
    `Dense21_Plus_Harm128_Tri2_min1` (`r_h3` in `{500, 2000, 8000, 32000}` + auto-ext) side-by-side
    against `O1`, `Dense21`, `Dense21_Plus_AdjSyn`, old `v0.5_Full`, and interior-tuned `LogLoss_GBDT` /
    `LogLoss_MLP` on Part A, Part D.1, and Part B.
  - T05-S15: GBDT coordinate interior search (`lr=0.10, max_leaf_nodes=127, trees_per_round=80`,
    auto-extending depth/l2/rounds boundaries) + full 20+-config GPU MLP grid search via
    `ribo_v06_mlp_gpu_worker.py` (held-out paralog-family early stopping, 3 pinned seeds `[101, 202, 303]`),
    reporting both `mlp_1seed` and `mlp_3seed` + all inner-val scores & env info in JSON.
  - T05-S20: Converged L-BFGS (`max_iter=2500`) with `(nit, success)` logged for every fit; `mean_rho_hat`
    and explicit `cand - Dense21` increments logged on all 3 replicate-null contrasts.

Writes:
  workspaces/05_weft_ribo/results/v06_ribo_yeast_pass3.json
"""

from __future__ import annotations

from collections import Counter
import gc
import json
import os
import subprocess
import sys
import tarfile
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
import scipy
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit
import sklearn
from sklearn.ensemble import HistGradientBoostingRegressor

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import CODON_TO_AA, estimate_qb_weights  # noqa: E402
from ribo_v01_gateB_yeast_dev import (  # noqa: E402
    RESULTS_DIR,
    TAR_PATH,
    calibrate_asite_offset,
    extract_codon_window_dataset,
    load_dev_single_exon_orfs,
    load_saccer3_genome,
    load_wig_integer_counts,
)
from ribo_v02_harmonic_skat_gate import (  # noqa: E402
    AA_TUNNEL_RAW,
    build_sparse_indicator_matrix,
    build_sparse_o1_csr,
    engine_sha256,
    eval_harmonic_pair_design,
    eval_harmonic_triad_design,
    fit_site_harmonic_tables,
)

PINNED_SEEDS = (101, 202, 303)
SPLICEAI_PY = "/home/oliver/micromamba/envs/spliceai/bin/python3"
MLP_WORKER_PATH = SCRIPT_DIR / "ribo_v06_mlp_gpu_worker.py"
PARALOG_PATH = SCRIPT_DIR.parent / "splits" / "yeast_paralog_clusters.json"
SCRATCH_DIR = REPO_ROOT / "scratch" / "05_weft_ribo"
CKPT_PATH = SCRATCH_DIR / "pass3_dev_ckpt.json"


def current_rss_mb() -> float:
    try:
        parts = Path("/proc/self/statm").read_text().split()
        return round(int(parts[1]) * os.sysconf("SC_PAGE_SIZE") / (1024 * 1024), 1)
    except Exception:
        return -1.0


def remap_ids(vals: np.ndarray) -> Tuple[np.ndarray, int]:
    u = np.unique(vals)
    mp = {int(v): i for i, v in enumerate(u)}
    return np.array([mp[int(v)] for v in vals], dtype=np.int32), len(u)


def make_paralog_5fold_split(orf_names: List[str], gid: np.ndarray, seed: int = 202605) -> Dict:
    """Assign DEV genes to 5 CV folds grouped by `family_id` so NO paralog family splits across train/test."""
    p_data = json.loads(PARALOG_PATH.read_text(encoding="utf-8"))
    orf_map = p_data["orfs"]
    fam_per_gene = [orf_map[name]["family_id"] if name in orf_map else name for name in orf_names]
    u_fams = sorted(set(fam_per_gene))
    fam_to_idx = {f: i for i, f in enumerate(u_fams)}
    gene_fam_idx = np.array([fam_to_idx[f] for f in fam_per_gene], dtype=np.int32)

    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(u_fams))
    fam_fold = np.zeros(len(u_fams), dtype=np.int32)
    for rank, fidx in enumerate(perm):
        fam_fold[fidx] = rank % 5

    gene_fold = fam_fold[gene_fam_idx]
    site_fold = gene_fold[gid]
    for f in range(5):
        fams_tr = set(gene_fam_idx[gene_fold != f].tolist())
        fams_te = set(gene_fam_idx[gene_fold == f].tolist())
        assert len(fams_tr & fams_te) == 0, f"Paralog leakage in fold {f}!"

    return {
        "n_dev_genes": len(orf_names),
        "n_dev_families": len(u_fams),
        "gene_fam_idx": gene_fam_idx,
        "gene_fold": gene_fold,
        "site_fold": site_fold,
    }


def make_inner_family_val_mask(gid_tr: np.ndarray, gene_fam_idx_tr: np.ndarray) -> np.ndarray:
    """Deterministic ~15% inner validation mask grouped by paralog family STRICTLY inside training set."""
    u_fams = np.unique(gene_fam_idx_tr)
    val_fams = set(u_fams[::7].tolist())
    if not val_fams:
        val_fams = {int(u_fams[-1])}
    in_val_gene = np.array([int(fid) in val_fams for fid in gene_fam_idx_tr], dtype=bool)
    return in_val_gene[gid_tr]


def build_all21_aa_csr(
    Xa: np.ndarray, tr_mask: np.ndarray, pairs: Optional[List[Tuple[int, int]]] = None, min_cell_n: int = 15
) -> Tuple[sparse.csr_matrix, List[Tuple[int, int, int]]]:
    """Build sparse CSR active AA-pair indicator blocks (dropping 1 most-frequent ref cell/pair)."""
    if pairs is None:
        pairs = list(combinations(range(7), 2))
    blocks = []
    pair_meta = []
    for i, j in pairs:
        codes = Xa[:, i] * 20 + Xa[:, j]
        cnt = np.bincount(codes[tr_mask], minlength=400)
        act = np.flatnonzero(cnt >= min_cell_n)
        if len(act) > 1:
            ref_c = act[int(np.argmax(cnt[act]))]
            act = act[act != ref_c]
            blocks.append(build_sparse_indicator_matrix(codes, act))
            pair_meta.append((i - 6, j - 6, int(len(act))))
    if not blocks:
        return sparse.csr_matrix((len(Xa), 0), dtype=np.float64), []
    return sparse.hstack(blocks, format="csr"), pair_meta


def screen_sparse_eb(
    specs: List[Tuple],
    tr_mask: np.ndarray,
    te_mask: np.ndarray,
    gid_tr: np.ndarray,
    ng_tr: int,
    r_vec: np.ndarray,
    z_thr: float,
    eb_lam: float,
    max_cols: Optional[int] = 80,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Screen discrete cells with gene-clustered Z >= z_thr and return EB-scaled dense columns & effective ridges."""
    r_sq = r_vec * r_vec
    r_sum = float(np.sum(r_vec))
    n_tr = int(np.sum(tr_mask))
    n_te = int(np.sum(te_mask))
    cands = []
    for code_arr, K, min_cnt in specs:
        c_tr = code_arr[tr_mask]
        cnt = np.bincount(c_tr, minlength=K)
        s1 = np.bincount(c_tr, weights=r_vec, minlength=K)
        s2 = np.bincount(c_tr, weights=r_sq, minlength=K)
        mu = cnt / float(n_tr)
        num = s1 - mu * r_sum
        z_pre = np.abs(num) / np.sqrt(np.maximum(s2, 1e-12))
        for cid in np.flatnonzero((cnt >= min_cnt) & (z_pre >= 2.2)):
            ind_tr = (c_tr == cid).astype(np.float64) - mu[cid]
            gs = np.bincount(gid_tr, weights=ind_tr * r_vec, minlength=ng_tr)
            z_g = float(np.sum(gs) / np.sqrt(max(float(np.sum(gs * gs)), 1e-12)))
            if abs(z_g) >= z_thr:
                cands.append((abs(z_g), code_arr, int(cid), float(mu[cid])))
    cands.sort(key=lambda x: -x[0])
    kept = cands if max_cols is None else cands[:max_cols]
    if not kept:
        return np.empty((n_tr, 0)), np.empty((n_te, 0)), np.empty(0)
    tr_c, te_c, ridges = [], [], []
    for az, carr, cid, mu_c in kept:
        eff_lam = max(eb_lam / max(az * az - z_thr * z_thr + 1.0, 1.0), 3.0)
        sc = 1.0 / np.sqrt(eff_lam)
        tr_c.append(((carr[tr_mask] == cid).astype(np.float64) - mu_c) * sc)
        te_c.append(((carr[te_mask] == cid).astype(np.float64) - mu_c) * sc)
        ridges.append(eff_lam)
    return np.column_stack(tr_c), np.column_stack(te_c), np.array(ridges, dtype=np.float64)


def build_gbdt_features(X: np.ndarray, Xa: np.ndarray) -> np.ndarray:
    N = X.shape[0]
    bio = AA_TUNNEL_RAW[Xa].reshape(N, 28)
    return np.hstack([Xa.astype(np.float64), X.astype(np.float64), bio])


def build_mlp_features(Xa: np.ndarray) -> np.ndarray:
    N = Xa.shape[0]
    oh = np.zeros((N, 140), dtype=np.float32)
    rows = np.arange(N, dtype=np.int32)
    for j in range(7):
        oh[rows, j * 20 + Xa[:, j]] = 1.0
    bio = AA_TUNNEL_RAW[Xa].reshape(N, 28).astype(np.float32)
    return np.hstack([oh, bio])


def eval_qll_given_offset(
    off_te: np.ndarray,
    y_te: np.ndarray,
    w_te: np.ndarray,
    gid_te: np.ndarray,
    ng_te: int,
) -> float:
    a_te = np.zeros(ng_te, dtype=np.float64)
    for _ in range(10):
        p = expit(np.clip(a_te[gid_te] + off_te, -12.0, 12.0))
        v = w_te * np.maximum(p * (1.0 - p), 1e-5)
        r = w_te * (y_te - p)
        a_te += np.clip(
            np.bincount(gid_te, weights=r, minlength=ng_te)
            / np.maximum(np.bincount(gid_te, weights=v, minlength=ng_te) + 1e-4, 1e-12),
            -2.0, 2.0,
        )
    p = np.clip(expit(np.clip(a_te[gid_te] + off_te, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
    return float(np.sum(w_te * (y_te * np.log(p) + (1.0 - y_te) * np.log(1.0 - p))))


def calibrate_additive_offset_on_train(
    base_off_tr: np.ndarray,
    pred_tr: np.ndarray,
    pred_te: np.ndarray,
    kt_tr: np.ndarray,
    nt_tr: np.ndarray,
    gid_tr: np.ndarray,
    ng_tr: int,
    w_tr: np.ndarray,
) -> Tuple[float, np.ndarray]:
    y_tr = kt_tr / np.maximum(nt_tr, 1.0)
    mu_tr = float(np.mean(pred_tr))
    pc = pred_tr - mu_tr
    pc_te = pred_te - mu_tr
    gamma = 1.0
    a = np.zeros(ng_tr, dtype=np.float64)
    for _ in range(6):
        p = expit(np.clip(a[gid_tr] + base_off_tr + gamma * pc, -12.0, 12.0))
        v = w_tr * np.maximum(p * (1.0 - p), 1e-5)
        r = w_tr * (y_tr - p)
        vg = np.bincount(gid_tr, weights=v, minlength=ng_tr)
        rg = np.bincount(gid_tr, weights=r, minlength=ng_tr)
        a += np.clip(rg / np.maximum(vg + 1e-4, 1e-12), -2.0, 2.0)

        p = expit(np.clip(a[gid_tr] + base_off_tr + gamma * pc, -12.0, 12.0))
        v = w_tr * np.maximum(p * (1.0 - p), 1e-5)
        r = w_tr * (y_tr - p)
        vg = np.maximum(np.bincount(gid_tr, weights=v, minlength=ng_tr), 1e-12)
        pc_c = pc - (np.bincount(gid_tr, weights=v * pc, minlength=ng_tr) / vg)[gid_tr]
        h_g = float(np.sum(v * pc_c * pc_c)) + 1.0
        g_g = float(np.sum(pc_c * r))
        gamma += float(np.clip(g_g / h_g, -1.0, 1.0))
    gamma = float(np.clip(gamma, 0.0, 2.0))
    return gamma, gamma * pc_te


def summarize_cv_rows(rows: List[Dict], cmp_keys: List[str]) -> Dict:
    out = {}
    for k in cmp_keys:
        if all(k in r for r in rows):
            vals = [r[k] for r in rows]
            out[f"total_{k}"] = round(sum(vals), 2)
            out[f"pos_folds_{k}"] = sum(1 for v in vals if v > 0)
    return out


def fit_hybrid_lbfgs_logged(
    Z_csr: sparse.csr_matrix,
    D_dense: np.ndarray,
    k_treat: np.ndarray,
    n_tot: np.ndarray,
    fe_id: np.ndarray,
    n_fe: int,
    w_site: np.ndarray,
    ridge_sparse: Union[float, np.ndarray],
    ridge_dense: Union[float, np.ndarray],
    max_iter: int = 2500,
    alpha_ridge: float = 1e-6,
    init_alpha: Optional[np.ndarray] = None,
    init_beta_sparse: Optional[np.ndarray] = None,
    init_beta_dense: Optional[np.ndarray] = None,
) -> Dict:
    """Converged weighted-QB conditional-binomial L-BFGS-B fit returning `(nit, success, status)`."""
    _, Ps = Z_csr.shape
    Pd = D_dense.shape[1]
    y_rate = k_treat / np.maximum(n_tot, 1.0)
    rs = (
        np.full(Ps, float(ridge_sparse), dtype=np.float64)
        if np.ndim(ridge_sparse) == 0
        else np.asarray(ridge_sparse, dtype=np.float64)
    )
    rd = (
        np.full(Pd, float(ridge_dense), dtype=np.float64)
        if np.ndim(ridge_dense) == 0
        else np.asarray(ridge_dense, dtype=np.float64)
    )

    if init_alpha is not None:
        alpha0 = np.asarray(init_alpha, dtype=np.float64).copy()
    else:
        w_g = np.bincount(fe_id, weights=w_site, minlength=n_fe)
        wy_g = np.bincount(fe_id, weights=w_site * y_rate, minlength=n_fe)
        p0 = np.clip((wy_g + 0.5) / (w_g + 1.0), 0.02, 0.98)
        alpha0 = np.log(p0 / (1.0 - p0))

    b0_s = np.zeros(Ps, dtype=np.float64)
    if init_beta_sparse is not None and len(init_beta_sparse) > 0:
        ks = min(len(init_beta_sparse), Ps)
        b0_s[:ks] = init_beta_sparse[:ks]
    b0_d = np.zeros(Pd, dtype=np.float64)
    if init_beta_dense is not None and len(init_beta_dense) > 0:
        kd = min(len(init_beta_dense), Pd)
        b0_d[:kd] = init_beta_dense[:kd]

    theta0 = np.concatenate([alpha0, b0_s, b0_d])
    Zt = Z_csr.T.tocsr()

    def loss_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        a = theta[:n_fe]
        bs = theta[n_fe: n_fe + Ps]
        bd = theta[n_fe + Ps:]
        eta = np.clip(a[fe_id] + Z_csr.dot(bs) + (D_dense @ bd if Pd > 0 else 0.0), -25.0, 25.0)
        p = expit(eta)
        loss = (
            float(np.sum(w_site * (np.logaddexp(0.0, eta) - y_rate * eta)))
            + 0.5 * float(np.sum(rs * (bs * bs)))
            + 0.5 * float(np.sum(rd * (bd * bd)))
            + 0.5 * alpha_ridge * float(np.sum(a * a))
        )
        rw = w_site * (p - y_rate)
        g_a = np.bincount(fe_id, weights=rw, minlength=n_fe) + alpha_ridge * a
        g_bs = Zt.dot(rw) + rs * bs
        g_bd = (D_dense.T @ rw + rd * bd) if Pd > 0 else np.empty(0, dtype=np.float64)
        return loss, np.concatenate([g_a, g_bs, g_bd])

    res = minimize(
        loss_and_grad,
        theta0,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": max_iter, "ftol": 1e-10, "gtol": 1e-5},
    )
    a_hat = res.x[:n_fe]
    bs_hat = res.x[n_fe: n_fe + Ps]
    bd_hat = res.x[n_fe + Ps:]
    eta_hat = np.clip(a_hat[fe_id] + Z_csr.dot(bs_hat) + (D_dense @ bd_hat if Pd > 0 else 0.0), -12.0, 12.0)
    return {
        "beta_sparse": bs_hat,
        "beta_dense": bd_hat,
        "alpha_g": a_hat,
        "p": expit(eta_hat),
        "nit": int(res.nit),
        "success": bool(res.success),
        "status": int(res.status),
    }


def build_triads_csr(
    Xa: np.ndarray,
    tr_mask: np.ndarray,
    triads: List[Tuple[int, int, int]],
    min_cell_n: int,
) -> Tuple[sparse.csr_matrix, int]:
    """Build sparse CSR active AA-tripeptide indicator blocks (dropping 1 most-frequent ref cell/triad)."""
    blocks = []
    for i, j, k in triads:
        codes = Xa[:, i] * 400 + Xa[:, j] * 20 + Xa[:, k]
        cnt = np.bincount(codes[tr_mask], minlength=8000)
        act = np.flatnonzero(cnt >= min_cell_n)
        if len(act) > 1:
            ref_c = act[int(np.argmax(cnt[act]))]
            act = act[act != ref_c]
            blocks.append(build_sparse_indicator_matrix(codes, act))
    if not blocks:
        return sparse.csr_matrix((len(Xa), 0), dtype=np.float64), 0
    out = sparse.hstack(blocks, format="csr")
    return out, int(out.shape[1])


def tune_sparse_block_ridge(
    Z_base_itr: sparse.csr_matrix,
    Z_extra_itr: sparse.csr_matrix,
    Z_base_ival: sparse.csr_matrix,
    Z_extra_ival: sparse.csr_matrix,
    D_itr: np.ndarray,
    D_ival: np.ndarray,
    rd: np.ndarray,
    kt_itr: np.ndarray,
    nt_itr: np.ndarray,
    gid_itr: np.ndarray,
    ng_itr: int,
    w_itr: np.ndarray,
    y_ival: np.ndarray,
    w_ival: np.ndarray,
    gid_ival: np.ndarray,
    ng_ival: int,
    r_base_vec: np.ndarray,
    r_grid: List[float],
    max_iter: int = 450,
    warm_start_base: Optional[Dict] = None,
) -> Tuple[float, Dict[str, float], Dict]:
    """Warm-started inner paralog-family validation sweep returning `(best_r, scores, best_fit)`."""
    Z_all_itr = sparse.hstack([Z_base_itr, Z_extra_itr], format="csr")
    Z_all_ival = sparse.hstack([Z_base_ival, Z_extra_ival], format="csr")
    pe = Z_extra_itr.shape[1]
    scores: Dict[str, float] = {}
    grid = sorted(set(float(x) for x in r_grid), reverse=True)
    cache_fit: Dict[float, Dict] = {}

    def eval_r(rv: float, warm_from: Optional[Dict] = None) -> float:
        key = str(rv)
        if key in scores:
            return scores[key]
        rvec = np.concatenate([r_base_vec, np.full(pe, rv)])
        m_in = fit_hybrid_lbfgs_logged(
            Z_all_itr, D_itr, kt_itr, nt_itr, gid_itr, ng_itr, w_itr,
            rvec, rd, max_iter=max_iter, alpha_ridge=1e-6,
            init_alpha=(warm_from["alpha_g"] if warm_from is not None else None),
            init_beta_sparse=(warm_from["beta_sparse"] if warm_from is not None else None),
            init_beta_dense=(warm_from["beta_dense"] if warm_from is not None else None),
        )
        cache_fit[rv] = m_in
        off_v = Z_all_ival.dot(m_in["beta_sparse"]) + (D_ival @ m_in["beta_dense"] if D_ival.shape[1] > 0 else 0.0)
        q_v = round(eval_qll_given_offset(off_v, y_ival, w_ival, gid_ival, ng_ival), 2)
        scores[key] = q_v
        return q_v

    prev = warm_start_base
    best_r, best_q = grid[0], -1e18
    for r_val in grid:
        q_val = eval_r(r_val, prev)
        prev = cache_fit[r_val]
        if q_val > best_q:
            best_q, best_r = q_val, r_val

    for ext_list in ([0.5 * min(grid), 0.25 * min(grid)], [2.0 * max(grid), 4.0 * max(grid)]):
        is_lo = ext_list[0] < min(grid)
        for nxt in ext_list:
            edge = min(float(k) for k in scores) if is_lo else max(float(k) for k in scores)
            if best_r != edge:
                break
            rv_ext = round(nxt, 4)
            q_val = eval_r(rv_ext, cache_fit[best_r])
            if q_val > best_q:
                best_q, best_r = q_val, rv_ext
            else:
                break

    return float(best_r), scores, cache_fit[best_r]


def fit_eval_gbdt_multi_round(
    X_gb_tr: np.ndarray,
    X_gb_te: np.ndarray,
    off_tr_o1: np.ndarray,
    off_te_o1: np.ndarray,
    kt_tr: np.ndarray,
    nt_tr: np.ndarray,
    gid_tr: np.ndarray,
    ng_tr: int,
    w_tr: np.ndarray,
    max_depth: int,
    l2_reg: float,
    max_rounds: int,
    seed: int,
    y_te: Optional[np.ndarray] = None,
    w_te: Optional[np.ndarray] = None,
    gid_te: Optional[np.ndarray] = None,
    ng_te: int = 0,
    trees_per_round: int = 80,
    max_leaf_nodes: Optional[int] = 127,
    learning_rate: float = 0.10,
    early_stop_patience: Optional[int] = None,
) -> Tuple[np.ndarray, np.ndarray, List[float]]:
    """Exact Newton boosting with bounded leaves & `lr=0.10` returning `delta_tr`, `delta_te`, and round QLLs."""
    cat_cols = list(range(14))
    y_tr = kt_tr / np.maximum(nt_tr, 1.0)
    a_tr = np.zeros(ng_tr, dtype=np.float64)
    delta_tr = np.zeros(len(X_gb_tr), dtype=np.float64)
    delta_te = np.zeros(len(X_gb_te), dtype=np.float64)
    round_qlls: List[float] = []
    best_q = -1e18
    no_imp = 0

    for rnd in range(max_rounds):
        for _ in range(4):
            p = expit(np.clip(a_tr[gid_tr] + off_tr_o1 + delta_tr, -12.0, 12.0))
            v = w_tr * np.maximum(p * (1.0 - p), 1e-5)
            r = w_tr * (y_tr - p)
            a_tr += np.clip(
                np.bincount(gid_tr, weights=r, minlength=ng_tr)
                / np.maximum(np.bincount(gid_tr, weights=v, minlength=ng_tr) + 1e-4, 1e-12),
                -2.0, 2.0,
            )
        p = expit(np.clip(a_tr[gid_tr] + off_tr_o1 + delta_tr, -12.0, 12.0))
        pq = np.maximum(p * (1.0 - p), 0.015)
        v = w_tr * pq
        z_newton = np.clip((y_tr - p) / pq, -4.0, 4.0)

        gbdt = HistGradientBoostingRegressor(
            max_depth=max_depth,
            max_leaf_nodes=max_leaf_nodes,
            max_iter=trees_per_round,
            learning_rate=learning_rate,
            min_samples_leaf=40,
            l2_regularization=l2_reg,
            categorical_features=cat_cols,
            random_state=seed + 17 * rnd,
        )
        gbdt.fit(X_gb_tr, z_newton, sample_weight=v)
        pred_tr = gbdt.predict(X_gb_tr)
        pred_te = gbdt.predict(X_gb_te)
        gamma, step_te = calibrate_additive_offset_on_train(
            off_tr_o1 + delta_tr, pred_tr, pred_te, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        )
        delta_tr += gamma * (pred_tr - float(np.mean(pred_tr)))
        delta_te += step_te
        if y_te is not None and w_te is not None and gid_te is not None:
            q_r = eval_qll_given_offset(off_te_o1 + delta_te, y_te, w_te, gid_te, ng_te)
            round_qlls.append(round(q_r, 4))
            if early_stop_patience is not None:
                if q_r > best_q + 0.05:
                    best_q = q_r
                    no_imp = 0
                else:
                    no_imp += 1
                    if no_imp >= early_stop_patience:
                        break

    return delta_tr, delta_te, round_qlls


def run_mlp_gpu_subprocess(
    mode: str,
    X_mlp_tr: np.ndarray,
    X_mlp_te: np.ndarray,
    off_o1_tr: np.ndarray,
    alpha_o1_tr: np.ndarray,
    kt_tr: np.ndarray,
    nt_tr: np.ndarray,
    gid_tr: np.ndarray,
    w_tr: np.ndarray,
    seed_offset: int,
    itr_sub: Optional[np.ndarray] = None,
    val_sub: Optional[np.ndarray] = None,
    gid_itr: Optional[np.ndarray] = None,
    off_itr_o1: Optional[np.ndarray] = None,
    alpha_o1_itr: Optional[np.ndarray] = None,
    off_ival_o1: Optional[np.ndarray] = None,
    y_ival: Optional[np.ndarray] = None,
    w_ival: Optional[np.ndarray] = None,
    gid_ival: Optional[np.ndarray] = None,
    ng_ival: int = 0,
    frozen_hidden: Optional[Tuple[int, int]] = None,
    frozen_wd: Optional[float] = None,
    frozen_epochs: Optional[int] = None,
    batch_size: int = 2048,
) -> Tuple[np.ndarray, np.ndarray, Dict]:
    """Invoke `ribo_v06_mlp_gpu_worker.py` in isolated CUDA subprocess and clean up temp files."""
    SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
    tag = f"{os.getpid()}_{seed_offset}"
    in_p = SCRATCH_DIR / f"_mlp_in_{tag}.npz"
    out_p = SCRATCH_DIR / f"_mlp_out_{tag}.npz"
    js_p = SCRATCH_DIR / f"_mlp_meta_{tag}.json"
    try:
        payload = {
            "mode": np.array(mode),
            "X_tr": X_mlp_tr,
            "X_te": X_mlp_te,
            "off_tr_o1": off_o1_tr,
            "alpha_init_tr": alpha_o1_tr,
            "kt_tr": kt_tr,
            "nt_tr": nt_tr,
            "gid_tr": gid_tr,
            "w_tr": w_tr,
            "seeds": np.array(PINNED_SEEDS, dtype=np.int64),
            "seed_offset": np.array(seed_offset, dtype=np.int64),
            "batch_size": np.array(batch_size, dtype=np.int64),
        }
        if mode == "tune_and_fit":
            payload.update({
                "itr_idx": np.flatnonzero(itr_sub).astype(np.int64),
                "val_idx": np.flatnonzero(val_sub).astype(np.int64),
                "gid_itr": gid_itr,
                "off_itr_o1": off_itr_o1,
                "alpha_init_itr": alpha_o1_itr,
                "off_val_o1": off_ival_o1,
                "y_val": y_ival,
                "w_val": w_ival,
                "gid_val": gid_ival,
                "ng_val": np.array(ng_ival, dtype=np.int64),
            })
        else:
            payload.update({
                "hidden": np.array(frozen_hidden, dtype=np.int64),
                "wd": np.array(float(frozen_wd), dtype=np.float64),
                "epochs": np.array(int(frozen_epochs), dtype=np.int64),
            })
        np.savez(in_p, **payload)
        subprocess.run(
            [SPLICEAI_PY, str(MLP_WORKER_PATH), "--input", str(in_p), "--output", str(out_p), "--json", str(js_p)],
            check=True,
        )
        res_npz = np.load(out_p)
        pred_tr_seeds = res_npz["pred_tr_seeds"].copy()
        pred_te_seeds = res_npz["pred_te_seeds"].copy()
        res_npz.close()
        meta = json.loads(js_p.read_text(encoding="utf-8"))
        return pred_tr_seeds, pred_te_seeds, meta
    finally:
        for p in (in_p, out_p, js_p):
            if p.exists():
                p.unlink()


def run_pass3_fold(
    fold_idx: int,
    X_tr: np.ndarray, kt_tr: np.ndarray, nt_tr: np.ndarray, gid_tr: np.ndarray, ng_tr: int, fam_tr: np.ndarray,
    X_te: np.ndarray, kt_te: np.ndarray, nt_te: np.ndarray, gid_te: np.ndarray, ng_te: int,
    tune_comparators: bool = True,
    frozen_cfg: Optional[Dict] = None,
    seed_base: int = 1000,
    n_seeds: int = 3,
    run_v05_full: bool = True,
) -> Tuple[Dict, Dict]:
    """Run complete Pass-3 model ladder with converged L-BFGS, GBDT coordinate search, and GPU MLP worker."""
    t_f = time.time()
    n_tr, n_te = len(X_tr), len(X_te)
    X_all = np.vstack([X_tr, X_te])
    tr_mask = np.zeros(n_tr + n_te, dtype=bool)
    tr_mask[:n_tr] = True
    te_mask = ~tr_mask
    Xa_all = CODON_TO_AA[X_all]
    y_tr = kt_tr / np.maximum(nt_tr, 1.0)
    y_te = kt_te / np.maximum(nt_te, 1.0)

    Z1_csr = build_sparse_o1_csr(X_all, tr_mask=tr_mask)
    p1 = Z1_csr.shape[1]
    Z1_tr_csr, Z1_te_csr = Z1_csr[tr_mask], Z1_csr[te_mask]
    D_empty_tr = np.empty((n_tr, 0), dtype=np.float64)
    D_empty_rd = np.empty(0, dtype=np.float64)
    lbfgs_log: Dict[str, Dict] = {}

    m_init = fit_hybrid_lbfgs_logged(
        Z1_tr_csr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, np.minimum(nt_tr, 25.0),
        20.0, D_empty_rd, max_iter=500, alpha_ridge=1e-6,
    )
    w_tr, rho_hat = estimate_qb_weights(kt_tr, nt_tr, m_init["p"])
    w_te = nt_te / (1.0 + rho_hat * np.maximum(nt_te - 1.0, 0.0))
    tbl_tr = fit_site_harmonic_tables(Xa_all[tr_mask], weights=w_tr)

    # 1. O1
    m_o1 = fit_hybrid_lbfgs_logged(
        Z1_tr_csr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, 40.0, D_empty_rd,
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_init["alpha_g"], init_beta_sparse=m_init["beta_sparse"],
    )
    lbfgs_log["O1"] = {"nit": m_o1["nit"], "success": m_o1["success"]}
    off_o1_tr = Z1_tr_csr.dot(m_o1["beta_sparse"])
    off_o1_te = Z1_te_csr.dot(m_o1["beta_sparse"])
    ll_o1 = eval_qll_given_offset(off_o1_te, y_te, w_te, gid_te, ng_te)

    # Inner paralog-family validation split STRICTLY inside TRAIN
    val_sub = make_inner_family_val_mask(gid_tr, fam_tr)
    itr_sub = ~val_sub
    gid_itr, ng_itr = remap_ids(gid_tr[itr_sub])
    gid_ival, ng_ival = remap_ids(gid_tr[val_sub])
    y_ival, w_ival = y_tr[val_sub], w_tr[val_sub]
    D_empty_itr = np.empty((int(itr_sub.sum()), 0), dtype=np.float64)
    D_empty_ival = np.empty((int(val_sub.sum()), 0), dtype=np.float64)

    # 2. Dense21
    D21_csr, _ = build_all21_aa_csr(Xa_all, tr_mask, pairs=None, min_cell_n=15)
    p21 = D21_csr.shape[1]
    Z_d21_csr = sparse.hstack([Z1_csr, D21_csr], format="csr")
    Z_d21_tr, Z_d21_te = Z_d21_csr[tr_mask], Z_d21_csr[te_mask]
    Z_d21_itr, Z_d21_ival = Z_d21_tr[itr_sub], Z_d21_tr[val_sub]

    if tune_comparators:
        best_r21, inner_val_d21, _ = tune_sparse_block_ridge(
            Z1_tr_csr[itr_sub], D21_csr[tr_mask][itr_sub],
            Z1_tr_csr[val_sub], D21_csr[tr_mask][val_sub],
            D_empty_itr, D_empty_ival, D_empty_rd,
            kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
            y_ival, w_ival, gid_ival, ng_ival, np.full(p1, 40.0), [400.0, 200.0, 100.0], max_iter=500,
        )
    else:
        best_r21 = float(frozen_cfg["ridge_o2"])
        inner_val_d21 = {}

    rvec_d21 = np.concatenate([np.full(p1, 40.0), np.full(p21, best_r21)])
    m_d21 = fit_hybrid_lbfgs_logged(
        Z_d21_tr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, D_empty_rd,
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_o1["alpha_g"],
        init_beta_sparse=np.concatenate([m_o1["beta_sparse"], np.zeros(p21)]),
    )
    lbfgs_log["Dense21"] = {"nit": m_d21["nit"], "success": m_d21["success"]}
    ll_d21 = eval_qll_given_offset(Z_d21_te.dot(m_d21["beta_sparse"]), y_te, w_te, gid_te, ng_te)

    # 3. Dense21_Plus_AdjSyn
    adj_syn_specs = [(X_all[:, 5] * 61 + X_all[:, 6], 3721, 20), (X_all[:, 4] * 61 + X_all[:, 5], 3721, 20)]
    syn_tr, syn_te, _ = screen_sparse_eb(adj_syn_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_d21["p"]), 3.3, 30.0)
    syn_rd = np.ones(syn_tr.shape[1], dtype=np.float64)
    m_d21_syn = fit_hybrid_lbfgs_logged(
        Z_d21_tr, syn_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, syn_rd,
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_d21["alpha_g"], init_beta_sparse=m_d21["beta_sparse"],
    )
    lbfgs_log["Dense21_Plus_AdjSyn"] = {"nit": m_d21_syn["nit"], "success": m_d21_syn["success"]}
    ll_d21_syn = eval_qll_given_offset(
        Z_d21_te.dot(m_d21_syn["beta_sparse"]) + (syn_te @ m_d21_syn["beta_dense"] if syn_te.shape[1] > 0 else 0.0),
        y_te, w_te, gid_te, ng_te,
    )

    # 4. Dense21_Plus_DenseTriEPA ((-2,-1,0) cnt>=15 — Fable S14 baseline)
    Z_epa15_csr, p_epa15 = build_triads_csr(Xa_all, tr_mask, [(4, 5, 6)], min_cell_n=15)
    Z_epa15_tr = sparse.hstack([Z_d21_tr, Z_epa15_csr[tr_mask]], format="csr")
    Z_epa15_te = sparse.hstack([Z_d21_te, Z_epa15_csr[te_mask]], format="csr")
    if tune_comparators:
        best_r_epa15, inner_val_epa15, _ = tune_sparse_block_ridge(
            Z_d21_itr, Z_epa15_csr[tr_mask][itr_sub],
            Z_d21_ival, Z_epa15_csr[tr_mask][val_sub],
            D_empty_itr, D_empty_ival, D_empty_rd,
            kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
            y_ival, w_ival, gid_ival, ng_ival, rvec_d21, [100.0, 50.0, 25.0, 12.0], max_iter=450,
        )
    else:
        best_r_epa15 = float(frozen_cfg["ridge_o3_epa15"])
        inner_val_epa15 = {}
    m_epa15 = fit_hybrid_lbfgs_logged(
        Z_epa15_tr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        np.concatenate([rvec_d21, np.full(p_epa15, best_r_epa15)]), D_empty_rd,
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_d21["alpha_g"], init_beta_sparse=m_d21["beta_sparse"],
    )
    lbfgs_log["Dense21_Plus_DenseTriEPA"] = {"nit": m_epa15["nit"], "success": m_epa15["success"]}
    ll_epa15 = eval_qll_given_offset(Z_epa15_te.dot(m_epa15["beta_sparse"]), y_te, w_te, gid_te, ng_te)

    # 5. Dense21_Plus_Tri2_min1 ((-2,-1,0) + (-3,-2,-1), min_cell_n=1)
    Z_tri2_csr, p_tri2 = build_triads_csr(Xa_all, tr_mask, [(4, 5, 6), (3, 4, 5)], min_cell_n=1)
    Z_tri2_tr = sparse.hstack([Z_d21_tr, Z_tri2_csr[tr_mask]], format="csr")
    Z_tri2_te = sparse.hstack([Z_d21_te, Z_tri2_csr[te_mask]], format="csr")
    Z_tri2_itr, Z_tri2_ival = Z_tri2_csr[tr_mask][itr_sub], Z_tri2_csr[tr_mask][val_sub]

    if tune_comparators:
        best_r_tri2, inner_val_tri2, m_tri2_in = tune_sparse_block_ridge(
            Z_d21_itr, Z_tri2_itr, Z_d21_ival, Z_tri2_ival,
            D_empty_itr, D_empty_ival, D_empty_rd,
            kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
            y_ival, w_ival, gid_ival, ng_ival, rvec_d21, [200.0, 100.0, 50.0, 25.0], max_iter=450,
        )
    else:
        best_r_tri2 = float(frozen_cfg["ridge_o3_tri2"])
        inner_val_tri2 = {}
        m_tri2_in = None
    m_tri2 = fit_hybrid_lbfgs_logged(
        Z_tri2_tr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        np.concatenate([rvec_d21, np.full(p_tri2, best_r_tri2)]), D_empty_rd,
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_d21["alpha_g"], init_beta_sparse=m_d21["beta_sparse"],
    )
    lbfgs_log["Dense21_Plus_Tri2_min1"] = {"nit": m_tri2["nit"], "success": m_tri2["success"]}
    ll_tri2 = eval_qll_given_offset(Z_tri2_te.dot(m_tri2["beta_sparse"]), y_te, w_te, gid_te, ng_te)

    # 6. Dense21_Plus_Harm128_Tri2_min1 (r_h3 in {500, 2000, 8000, 32000} + auto-extension)
    H3_epa_tr = eval_harmonic_triad_design(Xa_all[tr_mask], tbl_tr, 4, 5, 6)
    H3_epa_te = eval_harmonic_triad_design(Xa_all[te_mask], tbl_tr, 4, 5, 6)
    H3_m3_tr = eval_harmonic_triad_design(Xa_all[tr_mask], tbl_tr, 3, 4, 5)
    H3_m3_te = eval_harmonic_triad_design(Xa_all[te_mask], tbl_tr, 3, 4, 5)
    H128_tr = np.hstack([H3_epa_tr, H3_m3_tr])
    H128_te = np.hstack([H3_epa_te, H3_m3_te])
    H128_itr, H128_ival = H128_tr[itr_sub], H128_tr[val_sub]

    inner_val_h128_tri2: Dict[str, float] = {}
    if tune_comparators:
        best_r_h_tri2, sc_init, warm_h = tune_sparse_block_ridge(
            Z_d21_itr, Z_tri2_itr, Z_d21_ival, Z_tri2_ival,
            H128_itr, H128_ival, np.full(128, 2000.0, dtype=np.float64),
            kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
            y_ival, w_ival, gid_ival, ng_ival, rvec_d21, [100.0, 50.0, 25.0],
            max_iter=400, warm_start_base=m_tri2_in,
        )
        for rk, qv in sc_init.items():
            inner_val_h128_tri2[f"h2000.0_t{rk}"] = qv
        best_r_h3 = 2000.0
        best_qh = sc_init[str(best_r_h_tri2)]

        Z_h_itr = sparse.hstack([Z_d21_itr, Z_tri2_itr], format="csr")
        Z_h_ival = sparse.hstack([Z_d21_ival, Z_tri2_ival], format="csr")
        rvec_ht = np.concatenate([rvec_d21, np.full(p_tri2, best_r_h_tri2)])

        def eval_rh(rh_val: float, warm_obj: Dict) -> Tuple[float, Dict]:
            k_ht = f"h{rh_val}_t{best_r_h_tri2}"
            m_ht = fit_hybrid_lbfgs_logged(
                Z_h_itr, H128_itr, kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
                rvec_ht, np.full(128, rh_val, dtype=np.float64), max_iter=400, alpha_ridge=1e-6,
                init_alpha=warm_obj["alpha_g"], init_beta_sparse=warm_obj["beta_sparse"], init_beta_dense=warm_obj["beta_dense"],
            )
            qh = round(eval_qll_given_offset(Z_h_ival.dot(m_ht["beta_sparse"]) + H128_ival @ m_ht["beta_dense"], y_ival, w_ival, gid_ival, ng_ival), 2)
            inner_val_h128_tri2[k_ht] = qh
            return qh, m_ht

        best_warm = warm_h
        for rh in (500.0, 8000.0, 32000.0):
            qh, m_ht = eval_rh(rh, best_warm)
            if qh > best_qh:
                best_qh, best_r_h3, best_warm = qh, rh, m_ht
        for edge_rh, exts in [(500.0, [125.0, 30.0]), (32000.0, [128000.0, 512000.0, 2000000.0, 8000000.0])]:
            for rh in exts:
                if best_r_h3 != edge_rh:
                    break
                qh, m_ht = eval_rh(rh, best_warm)
                if qh > best_qh:
                    best_qh, best_r_h3, best_warm = qh, rh, m_ht
                    edge_rh = rh
    else:
        best_r_h3 = float(frozen_cfg["ridge_h3"])
        best_r_h_tri2 = float(frozen_cfg["ridge_o3_h128_tri2"])

    m_h128_tri2 = fit_hybrid_lbfgs_logged(
        Z_tri2_tr, H128_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        np.concatenate([rvec_d21, np.full(p_tri2, best_r_h_tri2)]), np.full(128, best_r_h3, dtype=np.float64),
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_tri2["alpha_g"], init_beta_sparse=m_tri2["beta_sparse"],
    )
    lbfgs_log["Dense21_Plus_Harm128_Tri2_min1"] = {"nit": m_h128_tri2["nit"], "success": m_h128_tri2["success"]}
    ll_h128_tri2 = eval_qll_given_offset(
        Z_tri2_te.dot(m_h128_tri2["beta_sparse"]) + H128_te @ m_h128_tri2["beta_dense"],
        y_te, w_te, gid_te, ng_te,
    )

    # 7. Old v0.5_Full reference
    ll_v5 = None
    if run_v05_full:
        nonadj_pairs = [(i, j) for i, j in combinations(range(7), 2) if (i, j) not in ((5, 6), (4, 5))]
        h_adj_tr = np.hstack([eval_harmonic_pair_design(Xa_all[tr_mask], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        h_adj_te = np.hstack([eval_harmonic_pair_design(Xa_all[te_mask], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        h_na_tr = np.hstack([eval_harmonic_pair_design(Xa_all[tr_mask], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        h_na_te = np.hstack([eval_harmonic_pair_design(Xa_all[te_mask], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        D_v5_h3_tr = np.hstack([syn_tr, h_adj_tr, h_na_tr, H3_epa_tr / np.sqrt(140.0)])
        D_v5_h3_te = np.hstack([syn_te, h_adj_te, h_na_te, H3_epa_te / np.sqrt(140.0)])
        m_v5_h3 = fit_hybrid_lbfgs_logged(
            Z_d21_tr, D_v5_h3_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, np.ones(D_v5_h3_tr.shape[1]),
            max_iter=2500, alpha_ridge=1e-6, init_alpha=m_d21_syn["alpha_g"], init_beta_sparse=m_d21_syn["beta_sparse"],
        )
        tri_specs = [(Xa_all[:, 4] * 400 + Xa_all[:, 5] * 20 + Xa_all[:, 6], 8000, 20)]
        sp3_v5_tr, sp3_v5_te, _ = screen_sparse_eb(tri_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_v5_h3["p"]), 3.3, 30.0, max_cols=80)
        D_v5_tr = np.hstack([D_v5_h3_tr, sp3_v5_tr])
        D_v5_te = np.hstack([D_v5_h3_te, sp3_v5_te])
        m_v5 = fit_hybrid_lbfgs_logged(
            Z_d21_tr, D_v5_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, np.ones(D_v5_tr.shape[1]),
            max_iter=2500, alpha_ridge=1e-6, init_alpha=m_v5_h3["alpha_g"], init_beta_sparse=m_v5_h3["beta_sparse"], init_beta_dense=m_v5_h3["beta_dense"],
        )
        lbfgs_log["v05_Full"] = {"nit": m_v5["nit"], "success": m_v5["success"]}
        ll_v5 = eval_qll_given_offset(Z_d21_te.dot(m_v5["beta_sparse"]) + D_v5_te @ m_v5["beta_dense"], y_te, w_te, gid_te, ng_te)

    t_ridge = round(time.time() - t_f, 1)
    del D21_csr, Z_d21_csr, Z_d21_tr, Z_d21_te, Z_d21_itr, Z_d21_ival, Z_epa15_csr, Z_epa15_tr, Z_epa15_te
    del Z_tri2_csr, Z_tri2_tr, Z_tri2_te, Z_tri2_itr, Z_tri2_ival, H128_tr, H128_te, H128_itr, H128_ival
    gc.collect()

    # 8. Coordinate interior-tuned LogLoss_GBDT (lr=0.10, max_leaf_nodes=127, trees_per_round=80)
    t_g0 = time.time()
    X_gb = build_gbdt_features(X_all, Xa_all)
    X_gb_tr, X_gb_te = X_gb[tr_mask], X_gb[te_mask]
    m_o1_itr = fit_hybrid_lbfgs_logged(
        Z1_tr_csr[itr_sub], D_empty_itr, kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
        40.0, D_empty_rd, max_iter=600, alpha_ridge=1e-6,
    )
    off_itr_o1 = Z1_tr_csr[itr_sub].dot(m_o1_itr["beta_sparse"])
    off_ival_o1 = Z1_tr_csr[val_sub].dot(m_o1_itr["beta_sparse"])

    inner_val_gbdt: Dict[str, float] = {}
    if tune_comparators:
        best_gb = (10, 1600.0, 4)
        best_q_gb = -1e18

        def eval_gb_cfg(md: int, l2v: float, n_rnd: int = 25) -> None:
            nonlocal best_q_gb, best_gb
            _, _, rq = fit_eval_gbdt_multi_round(
                X_gb_tr[itr_sub], X_gb_tr[val_sub], off_itr_o1, off_ival_o1,
                kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
                md, l2v, max_rounds=n_rnd,
                seed=seed_base + 100 * fold_idx + 13 * md + int(round(l2v)),
                y_te=y_ival, w_te=w_ival, gid_te=gid_ival, ng_te=ng_ival,
                trees_per_round=80, max_leaf_nodes=127, learning_rate=0.10, early_stop_patience=2,
            )
            for idx_r, qv in enumerate(rq, start=1):
                inner_val_gbdt[f"d{md}_l2{l2v}_r{idx_r}"] = round(qv, 2)
                if qv > best_q_gb:
                    best_q_gb, best_gb = qv, (md, l2v, idx_r)

        # Pass 1: depth at l2=1600.0
        for md in (6, 8, 10, 12):
            eval_gb_cfg(md, 1600.0, 25)
        if best_gb[0] == 6:
            eval_gb_cfg(4, 1600.0, 25)
        elif best_gb[0] == 12:
            eval_gb_cfg(14, 1600.0, 25)
        # Pass 2: l2 at best_md
        md_star = best_gb[0]
        for l2v in (200.0, 800.0, 3200.0, 12800.0):
            eval_gb_cfg(md_star, l2v, 25)
        if best_gb[1] == 200.0:
            eval_gb_cfg(md_star, 50.0, 25)
        elif best_gb[1] == 12800.0:
            eval_gb_cfg(md_star, 51200.0, 25)
        # Pass 3: extend rounds if hitting cap 25
        if best_gb[2] >= 24:
            eval_gb_cfg(best_gb[0], best_gb[1], 35)
    else:
        best_gb = tuple(frozen_cfg["gbdt_cfg"])

    delta_gb_list = []
    for s_idx in range(n_seeds):
        _, d_gb_te, _ = fit_eval_gbdt_multi_round(
            X_gb_tr, X_gb_te, off_o1_tr, off_o1_te,
            kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
            best_gb[0], best_gb[1], max_rounds=best_gb[2],
            seed=PINNED_SEEDS[s_idx] + 50 * fold_idx + seed_base,
            trees_per_round=80, max_leaf_nodes=127, learning_rate=0.10,
        )
        delta_gb_list.append(d_gb_te)
    ll_gb_1s = eval_qll_given_offset(off_o1_te + delta_gb_list[0], y_te, w_te, gid_te, ng_te)
    ll_gb = eval_qll_given_offset(off_o1_te + np.mean(delta_gb_list, axis=0), y_te, w_te, gid_te, ng_te)
    t_gbdt = round(time.time() - t_g0, 1)
    del X_gb, X_gb_tr, X_gb_te
    gc.collect()

    # 9. Full 20+-config GPU LogLoss_MLP via isolated subprocess
    t_m0 = time.time()
    X_mlp = build_mlp_features(Xa_all)
    X_mlp_tr, X_mlp_te = X_mlp[tr_mask], X_mlp[te_mask]
    if tune_comparators:
        pred_tr_seeds, pred_te_seeds, mlp_meta = run_mlp_gpu_subprocess(
            "tune_and_fit", X_mlp_tr, X_mlp_te, off_o1_tr, m_o1["alpha_g"],
            kt_tr, nt_tr, gid_tr, w_tr, seed_offset=seed_base + 1000 * fold_idx,
            itr_sub=itr_sub, val_sub=val_sub, gid_itr=gid_itr,
            off_itr_o1=off_itr_o1, alpha_o1_itr=m_o1_itr["alpha_g"],
            off_ival_o1=off_ival_o1, y_ival=y_ival, w_ival=w_ival, gid_ival=gid_ival, ng_ival=ng_ival,
        )
    else:
        pred_tr_seeds, pred_te_seeds, mlp_meta = run_mlp_gpu_subprocess(
            "fit_only", X_mlp_tr, X_mlp_te, off_o1_tr, m_o1["alpha_g"],
            kt_tr, nt_tr, gid_tr, w_tr, seed_offset=seed_base + 1000 * fold_idx,
            frozen_hidden=tuple(frozen_cfg["mlp_hidden"]),
            frozen_wd=float(frozen_cfg["mlp_wd"]),
            frozen_epochs=int(frozen_cfg["mlp_epochs"]),
        )
    _, d_mlp_1s = calibrate_additive_offset_on_train(off_o1_tr, pred_tr_seeds[0], pred_te_seeds[0], kt_tr, nt_tr, gid_tr, ng_tr, w_tr)
    _, d_mlp_3s = calibrate_additive_offset_on_train(off_o1_tr, np.mean(pred_tr_seeds, axis=0), np.mean(pred_te_seeds, axis=0), kt_tr, nt_tr, gid_tr, ng_tr, w_tr)
    ll_mlp_1s = eval_qll_given_offset(off_o1_te + d_mlp_1s, y_te, w_te, gid_te, ng_te)
    ll_mlp = eval_qll_given_offset(off_o1_te + d_mlp_3s, y_te, w_te, gid_te, ng_te)
    t_mlp = round(time.time() - t_m0, 1)

    del X_mlp, X_mlp_tr, X_mlp_te, pred_tr_seeds, pred_te_seeds
    gc.collect()

    row: Dict = {
        "fold": fold_idx,
        "rho_hat": round(rho_hat, 4),
        "n_tr_sites": int(n_tr),
        "n_te_sites": int(n_te),
        "dense21_cols": int(p21),
        "dense_tri_epa15_cols": int(p_epa15),
        "tri2_min1_cols": int(p_tri2),
        "tuned_ridge_o2": best_r21,
        "tuned_ridge_o3_epa15": best_r_epa15,
        "tuned_ridge_o3_tri2": best_r_tri2,
        "tuned_harm128_tri2": {"ridge_h3": best_r_h3, "ridge_o3_tri2": best_r_h_tri2},
        "tuned_gbdt_cfg": {"max_depth": best_gb[0], "l2": best_gb[1], "n_rounds": best_gb[2]},
        "tuned_mlp_cfg": mlp_meta["tuned_mlp_cfg"],
        "lbfgs_status": lbfgs_log,
        "dLL_dense21_vs_o1": round(ll_d21 - ll_o1, 2),
        "dLL_dense21_syn_vs_o1": round(ll_d21_syn - ll_o1, 2),
        "dLL_dense21_epa15_vs_o1": round(ll_epa15 - ll_o1, 2),
        "dLL_dense21_tri2_vs_o1": round(ll_tri2 - ll_o1, 2),
        "dLL_dense21_harm128_tri2_vs_o1": round(ll_h128_tri2 - ll_o1, 2),
        "dLL_logloss_gbdt_1seed_vs_o1": round(ll_gb_1s - ll_o1, 2),
        "dLL_logloss_gbdt_vs_o1": round(ll_gb - ll_o1, 2),
        "dLL_logloss_mlp_1seed_vs_o1": round(ll_mlp_1s - ll_o1, 2),
        "dLL_logloss_mlp_vs_o1": round(ll_mlp - ll_o1, 2),
        "dLL_epa15_vs_dense21": round(ll_epa15 - ll_d21, 2),
        "dLL_tri2_vs_dense21": round(ll_tri2 - ll_d21, 2),
        "dLL_tri2_vs_dense21_syn": round(ll_tri2 - ll_d21_syn, 2),
        "dLL_tri2_vs_epa15": round(ll_tri2 - ll_epa15, 2),
        "dLL_harm128_tri2_vs_dense21": round(ll_h128_tri2 - ll_d21, 2),
        "dLL_harm128_tri2_vs_dense21_syn": round(ll_h128_tri2 - ll_d21_syn, 2),
        "dLL_harm128_tri2_vs_epa15": round(ll_h128_tri2 - ll_epa15, 2),
        "dLL_harm128_tri2_vs_tri2": round(ll_h128_tri2 - ll_tri2, 2),
        "dLL_tri2_vs_gbdt": round(ll_tri2 - ll_gb, 2),
        "dLL_tri2_vs_mlp_1seed": round(ll_tri2 - ll_mlp_1s, 2),
        "dLL_tri2_vs_mlp": round(ll_tri2 - ll_mlp, 2),
        "dLL_harm128_tri2_vs_gbdt": round(ll_h128_tri2 - ll_gb, 2),
        "dLL_harm128_tri2_vs_mlp_1seed": round(ll_h128_tri2 - ll_mlp_1s, 2),
        "dLL_harm128_tri2_vs_mlp": round(ll_h128_tri2 - ll_mlp, 2),
        "inner_val_dense21": inner_val_d21,
        "inner_val_dense_tri_epa15": inner_val_epa15,
        "inner_val_tri2_min1": inner_val_tri2,
        "inner_val_harm128_tri2_min1": inner_val_h128_tri2,
        "inner_val_gbdt": inner_val_gbdt,
        "inner_val_mlp": mlp_meta["inner_val_mlp"],
        "timings_sec": {"ridge": t_ridge, "gbdt": t_gbdt, "mlp": t_mlp, "tot": round(time.time() - t_f, 1)},
        "rss_mb": current_rss_mb(),
        "sec": round(time.time() - t_f, 1),
    }
    if ll_v5 is not None:
        row["dLL_v05_full_vs_o1"] = round(ll_v5 - ll_o1, 2)
        row["dLL_tri2_vs_v05_full"] = round(ll_tri2 - ll_v5, 2)
        row["dLL_harm128_tri2_vs_v05_full"] = round(ll_h128_tri2 - ll_v5, 2)
    return row, mlp_meta


def mode_cfg(rows: List[Dict]) -> Dict:
    mlp_m = Counter((tuple(r["tuned_mlp_cfg"]["hidden"]), r["tuned_mlp_cfg"]["wd"], r["tuned_mlp_cfg"]["epochs"]) for r in rows).most_common(1)[0][0]
    return {
        "ridge_o2": float(Counter(r["tuned_ridge_o2"] for r in rows).most_common(1)[0][0]),
        "ridge_o3_epa15": float(Counter(r["tuned_ridge_o3_epa15"] for r in rows).most_common(1)[0][0]),
        "ridge_o3_tri2": float(Counter(r["tuned_ridge_o3_tri2"] for r in rows).most_common(1)[0][0]),
        "ridge_h3": float(Counter(r["tuned_harm128_tri2"]["ridge_h3"] for r in rows).most_common(1)[0][0]),
        "ridge_o3_h128_tri2": float(Counter(r["tuned_harm128_tri2"]["ridge_o3_tri2"] for r in rows).most_common(1)[0][0]),
        "gbdt_cfg": list(Counter((r["tuned_gbdt_cfg"]["max_depth"], r["tuned_gbdt_cfg"]["l2"], r["tuned_gbdt_cfg"]["n_rounds"]) for r in rows).most_common(1)[0][0]),
        "mlp_hidden": list(mlp_m[0]),
        "mlp_wd": float(mlp_m[1]),
        "mlp_epochs": int(mlp_m[2]),
    }


def load_ckpt() -> Dict:
    if CKPT_PATH.exists():
        return json.loads(CKPT_PATH.read_text(encoding="utf-8"))
    return {}


def save_ckpt(payload: Dict) -> None:
    CKPT_PATH.parent.mkdir(parents=True, exist_ok=True)
    CKPT_PATH.write_text(json.dumps(payload, indent=2))


def main() -> None:
    t0 = time.time()
    ckpt = load_ckpt()
    print("=== Loading Yeast DEV ORFs & GSE89704 Counts (FIRST-LINE VAULT GUARD!) ===", flush=True)
    genome, acc_to_chr = load_saccer3_genome()
    dev_orfs, orf_counts = load_dev_single_exon_orfs(genome, acc_to_chr)
    assert orf_counts["sealed_skipped"] == 2983, f"Unexpected sealed count: {orf_counts}"
    chrom_lens = {k: len(v) for k, v in genome.items()}
    lib_files = {
        "WT1": ("GSM2387084_WT1HS_plus.wig.gz", "GSM2387084_WT1HS_minus.wig.gz"),
        "WT2": ("GSM2532891_WT2HS_plus.wig.gz", "GSM2532891_WT2HS_minus.wig.gz"),
        "d1": ("GSM2387085_eIF5Ad1HS_plus.wig.gz", "GSM2387085_eIF5Ad1HS_minus.wig.gz"),
        "d2": ("GSM2532892_eIF5Ad2HS_plus.wig.gz", "GSM2532892_eIF5Ad2HS_minus.wig.gz"),
    }
    lib_counts = {}
    with tarfile.open(TAR_PATH, "r") as t_arc:
        for key, (fp, fm) in lib_files.items():
            lib_counts[key] = (
                load_wig_integer_counts(t_arc, fp, chrom_lens)[0],
                load_wig_integer_counts(t_arc, fm, chrom_lens)[0],
            )
    cal = calibrate_asite_offset(dev_orfs, lib_counts["WT1"][0], lib_counts["WT1"][1])
    ds = extract_codon_window_dataset(dev_orfs, lib_counts, cal["calibrated_asite_delta_nt"], min_tot_reads=20)
    split_info = make_paralog_5fold_split(ds["orf_names"], ds["gene_id"], seed=202605)
    print(f"  N={len(ds['X']):,} DEV sites | {ds['n_genes']:,} genes / {split_info['n_dev_families']:,} paralog families | sealed_skipped={orf_counts['sealed_skipped']} | rss={current_rss_mb()}MB", flush=True)

    X, gid = ds["X"], ds["gene_id"]
    kt, nt = ds["k_eif5ad"], ds["n_tot"]
    site_fold, gene_fam = split_info["site_fold"], split_info["gene_fam_idx"]

    cmp_keys = [
        "dLL_dense21_vs_o1", "dLL_dense21_syn_vs_o1", "dLL_dense21_epa15_vs_o1",
        "dLL_dense21_tri2_vs_o1", "dLL_dense21_harm128_tri2_vs_o1", "dLL_v05_full_vs_o1",
        "dLL_logloss_gbdt_1seed_vs_o1", "dLL_logloss_gbdt_vs_o1",
        "dLL_logloss_mlp_1seed_vs_o1", "dLL_logloss_mlp_vs_o1",
        "dLL_epa15_vs_dense21", "dLL_tri2_vs_dense21", "dLL_tri2_vs_dense21_syn", "dLL_tri2_vs_epa15",
        "dLL_harm128_tri2_vs_dense21", "dLL_harm128_tri2_vs_dense21_syn", "dLL_harm128_tri2_vs_epa15",
        "dLL_harm128_tri2_vs_tri2",
        "dLL_tri2_vs_gbdt", "dLL_tri2_vs_mlp_1seed", "dLL_tri2_vs_mlp", "dLL_tri2_vs_v05_full",
        "dLL_harm128_tri2_vs_gbdt", "dLL_harm128_tri2_vs_mlp_1seed", "dLL_harm128_tri2_vs_mlp", "dLL_harm128_tri2_vs_v05_full",
    ]

    gpu_env_info: Dict = ckpt.get("gpu_env_info", {})

    # Part A
    print("\n=== Part A: Yeast DEV 5-Fold Paralog-Grouped CV ===", flush=True)
    part_a_folds: List[Dict] = ckpt.get("part_a_folds", [])
    for f in range(len(part_a_folds), 5):
        tr, te = site_fold != f, site_fold == f
        gid_tr, ng_tr = remap_ids(gid[tr])
        gid_te, ng_te = remap_ids(gid[te])
        fam_tr = gene_fam[np.unique(gid[tr])]
        row, mlp_meta = run_pass3_fold(
            f, X[tr], kt[tr], nt[tr], gid_tr, ng_tr, fam_tr,
            X[te], kt[te], nt[te], gid_te, ng_te,
            tune_comparators=True, seed_base=50000, n_seeds=3, run_v05_full=True,
        )
        if not gpu_env_info:
            gpu_env_info = {"torch": mlp_meta["torch"], "device": mlp_meta["device"], "python_exe": SPLICEAI_PY}
        part_a_folds.append(row)
        print(
            f"  [PartA F{f}] D21={row['dLL_dense21_vs_o1']:+.1f} | EPA15={row['dLL_dense21_epa15_vs_o1']:+.1f} | "
            f"Tri2={row['dLL_dense21_tri2_vs_o1']:+.1f}(r={row['tuned_ridge_o3_tri2']}) | "
            f"H128+Tri2={row['dLL_dense21_harm128_tri2_vs_o1']:+.1f}({row['tuned_harm128_tri2']}) | "
            f"GBDT={row['dLL_logloss_gbdt_vs_o1']:+.1f}({row['tuned_gbdt_cfg']}) | "
            f"MLP1={row['dLL_logloss_mlp_1seed_vs_o1']:+.1f} MLP3={row['dLL_logloss_mlp_vs_o1']:+.1f}({row['tuned_mlp_cfg']}) "
            f"[{row['timings_sec']}, rss={row['rss_mb']}MB]",
            flush=True,
        )
        ckpt["part_a_folds"] = part_a_folds
        ckpt["gpu_env_info"] = gpu_env_info
        save_ckpt(ckpt)

    part_a_sum = summarize_cv_rows(part_a_folds, cmp_keys)
    frozen_a = mode_cfg(part_a_folds)
    print(f"  [Part A Summary] {part_a_sum}\n  [Frozen Part A Mode Cfg] {frozen_a}", flush=True)

    # Part D.1
    print("\n=== Part D.1: B1 <-> B2 Cross-Batch 5-Fold Paralog-Grouped CV ===", flush=True)
    m_b1 = (ds["d1"] + ds["wt1"]) >= 8
    m_b2 = (ds["d2"] + ds["wt2"]) >= 8
    n_b1_all = ds["d1"] + ds["wt1"]
    n_b2_all = ds["d2"] + ds["wt2"]
    cb_results: Dict = ckpt.get("cb_results", {})
    for dir_name, tr_b, k_tr, n_tr, te_b, k_te, n_te, sd in [
        ("B1_to_B2", m_b1, ds["d1"], n_b1_all, m_b2, ds["d2"], n_b2_all, 80000),
        ("B2_to_B1", m_b2, ds["d2"], n_b2_all, m_b1, ds["d1"], n_b1_all, 90000),
    ]:
        cb_rows: List[Dict] = cb_results.get(dir_name, {}).get("folds", [])
        for f in range(len(cb_rows), 5):
            tr = tr_b & (site_fold != f)
            te = te_b & (site_fold == f)
            gid_tr, ng_tr = remap_ids(gid[tr])
            gid_te, ng_te = remap_ids(gid[te])
            fam_tr = gene_fam[np.unique(gid[tr])]
            row, _ = run_pass3_fold(
                f, X[tr], k_tr[tr], n_tr[tr], gid_tr, ng_tr, fam_tr,
                X[te], k_te[te], n_te[te], gid_te, ng_te,
                tune_comparators=True, seed_base=sd, n_seeds=3, run_v05_full=True,
            )
            cb_rows.append(row)
            print(
                f"  [{dir_name} F{f}] D21={row['dLL_dense21_vs_o1']:+.1f} | EPA15={row['dLL_dense21_epa15_vs_o1']:+.1f} | "
                f"Tri2={row['dLL_dense21_tri2_vs_o1']:+.1f} | H128+Tri2={row['dLL_dense21_harm128_tri2_vs_o1']:+.1f} | "
                f"MLP1={row['dLL_logloss_mlp_1seed_vs_o1']:+.1f} MLP3={row['dLL_logloss_mlp_vs_o1']:+.1f} "
                f"[{row['timings_sec']}, rss={row['rss_mb']}MB]",
                flush=True,
            )
            cb_results[dir_name] = {"folds": cb_rows}
            ckpt["cb_results"] = cb_results
            save_ckpt(ckpt)
        cb_sum = summarize_cv_rows(cb_rows, cmp_keys)
        cb_results[dir_name] = {"folds": cb_rows, "summary": cb_sum, "mode_cfg": mode_cfg(cb_rows)}
        ckpt["cb_results"] = cb_results
        save_ckpt(ckpt)
        print(f"  [{dir_name} Summary] {cb_sum}", flush=True)

    # Part B
    print("\n=== Part B: Replicate-Null & Swapped-Label 5-Fold CV Ladder ===", flush=True)
    part_b: Dict = ckpt.get("part_b", {})
    null_contrasts = [
        ("WT1_vs_WT2", ds["wt1"], ds["wt1"] + ds["wt2"], 10),
        ("d1_vs_d2", ds["d1"], ds["d1"] + ds["d2"], 10),
        ("Swapped_d1WT2_vs_WT1d2", ds["d1"] + ds["wt2"], ds["n_tot"], 20),
    ]
    null_keys = [
        "dLL_dense21_vs_o1", "dLL_dense21_syn_vs_o1", "dLL_dense21_epa15_vs_o1",
        "dLL_dense21_tri2_vs_o1", "dLL_dense21_harm128_tri2_vs_o1",
        "dLL_logloss_gbdt_vs_o1", "dLL_logloss_mlp_vs_o1",
        "dLL_epa15_vs_dense21", "dLL_tri2_vs_dense21", "dLL_harm128_tri2_vs_dense21",
    ]
    for cname, k_src, n_src, min_n in null_contrasts:
        if cname in part_b and len(part_b[cname].get("folds", [])) == 5 and "summary" in part_b[cname]:
            continue
        m_c = n_src >= min_n
        Xc, ktc, ntc, fc_site, gid_c = X[m_c], k_src[m_c], n_src[m_c], site_fold[m_c], gid[m_c]
        n_rows: List[Dict] = part_b.get(cname, {}).get("folds", [])
        for f in range(len(n_rows), 5):
            tr, te = fc_site != f, fc_site == f
            gid_tr, ng_tr = remap_ids(gid_c[tr])
            gid_te, ng_te = remap_ids(gid_c[te])
            fam_tr = gene_fam[np.unique(gid_c[tr])]
            row, _ = run_pass3_fold(
                f, Xc[tr], ktc[tr], ntc[tr], gid_tr, ng_tr, fam_tr,
                Xc[te], ktc[te], ntc[te], gid_te, ng_te,
                tune_comparators=False, frozen_cfg=frozen_a, seed_base=60000, n_seeds=3, run_v05_full=False,
            )
            n_rows.append(row)
            part_b[cname] = {"n_sites": int(m_c.sum()), "folds": n_rows}
            ckpt["part_b"] = part_b
            save_ckpt(ckpt)
        n_sum = summarize_cv_rows(n_rows, null_keys)
        n_sum["mean_rho_hat"] = round(float(np.mean([r["rho_hat"] for r in n_rows])), 4)
        part_b[cname] = {"n_sites": int(m_c.sum()), "folds": n_rows, "summary": n_sum}
        ckpt["part_b"] = part_b
        save_ckpt(ckpt)
        print(f"  [{cname}] N={int(m_c.sum()):,} | rho={n_sum['mean_rho_hat']} | {n_sum}", flush=True)

    # Select DEV winner: Harm128+Tri2 vs plain Tri2
    h_wins_a = part_a_sum["total_dLL_harm128_tri2_vs_tri2"] > 0 and part_a_sum["pos_folds_dLL_harm128_tri2_vs_tri2"] >= 4
    h_wins_b12 = cb_results["B1_to_B2"]["summary"]["total_dLL_harm128_tri2_vs_tri2"] > 0 and cb_results["B1_to_B2"]["summary"]["pos_folds_dLL_harm128_tri2_vs_tri2"] >= 4
    h_wins_b21 = cb_results["B2_to_B1"]["summary"]["total_dLL_harm128_tri2_vs_tri2"] > 0 and cb_results["B2_to_B1"]["summary"]["pos_folds_dLL_harm128_tri2_vs_tri2"] >= 4
    winner_name = "Dense21_Plus_Harm128_Tri2_min1" if (h_wins_a and h_wins_b12 and h_wins_b21) else "Dense21_Plus_Tri2_min1"

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "env": {
            "python_exe": sys.executable,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "sklearn": sklearn.__version__,
            "mlp_gpu_worker": gpu_env_info,
        },
        "orf_counts": orf_counts,
        "paralog_split": {
            "n_dev_sites": int(len(X)),
            "n_dev_genes": split_info["n_dev_genes"],
            "n_dev_families": split_info["n_dev_families"],
        },
        "dev_winner_selection": {
            "selected_candidate": winner_name,
            "harm128_beats_tri2_partA": h_wins_a,
            "harm128_beats_tri2_B1_to_B2": h_wins_b12,
            "harm128_beats_tri2_B2_to_B1": h_wins_b21,
            "frozen_partA_mode_cfg": frozen_a,
        },
        "partA_yeast_5fold_paralog_cv": {"folds": part_a_folds, "summary": part_a_sum},
        "partD1_cross_batch_cv": cb_results,
        "partB_replicate_null_cv": part_b,
    }
    out_path = RESULTS_DIR / "v06_ribo_yeast_pass3.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s | Winner: {winner_name}", flush=True)


if __name__ == "__main__":
    main()

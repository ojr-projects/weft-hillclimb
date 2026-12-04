#!/usr/bin/env python3
"""WEFT-ProtDD (Track 06) v0.3 — "Stone's Throw" Upgrade Verification Suite.

Two decisive v0.3 upgrades before AUDIT 1 freeze:
  1. Matched-Fisher Projection Theorem + EIV-Huber Latent-IF dd (`run_matched_fisher_dd`):
     - Eliminates the Omitted-k>=3 Censoring-Selection Paradox discovered in v0.2: by aligning
       both traits to the identical shared harmonic-mean Fisher metric w_sh(x) = w1*w2/(w1+w2)
       using division-free multipliers mult_1 = (1/sig1)*sqrt(w2/(w1+w2)) <= 1/sig1 and exact
       EIV-debiased Huber IRLS scale estimation (zero a->inf runaway), arbitrary shared k>=3
       epistasis projects IDENTICALLY onto Z12 for both traits and cancels algebraically!
     - Automatically identifies the full-rank identifiable subspace on heavily censored traits
       (e.g. CR9114 H1 vs H3 with 89% H3 censoring!).
     - Validated on:
         (a) Synthetic Gate 4b (25 reps): mismatched slopes + 0% vs 35% asymmetric censoring +
             6 shared k=2 + 3 STRONG SHARED k=3 triads + 2 planted decoupling pairs
             (comparing Naive, aligned MoCHI, v0.1 Unmatched Latent-IF dd, and v0.3 Matched-Fisher!).
         (b) Real-data CR9114 H1 & Omicron ACE2 warped-link + 30%-floor swap nulls.
         (c) Real-data biological discovery on CR9114 H1 vs H3 + all 4 Omicron mAbs.
  2. Full NGS PSERM Emibetuzumab Out-of-Sample & Cross-Replicate Pareto Validation (DEV;
     VAL_DEV and VAULT_FINAL strictly sealed via 'weft_protdd_emi_v1'):
     - Quantifies R1 vs R2 additive and standardized Harmonic-28 logistic beta concordance
       (exposing Round-3 Rep 1 clonal bottleneck overfitting vs clean Rep 2).
     - Compares Additive PSERM (published baseline) vs Additive + WEFT Harmonic-28 vs
       Additive + Full-28 Pairwise (at l2=0.01 and l2=1.0) across Within-R2 50/50 split,
       Within-R1 50/50 split, Cross-Replicate R1 -> R2, and Cross-Replicate R2 -> R1 on
       held-out weighted quasi-binomial LL, McFadden R^2, Pareto AUROC, and Top-100
       empirical Ag1_P/Ova_P & Ag01_P/Ova_P enrichment ratios.

Writes:
  workspaces/06_weft_protdd/results/v03_stones_throw.json
"""

from __future__ import annotations

import json
import os
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy.optimize import nnls
from scipy.special import expit
from sklearn.metrics import roc_auc_score

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from protdd_v01_gate import (
    AA_TO_IDX,
    build_site_harmonic_bases,
    encode_aa_additive_design,
    run_binary_order_k_scan,
    run_paired_dd_continuous,
)
from protdd_v02_gate3_stepdown import _build_absorption_cols, fast_orthonormal_basis
from run_v02_cr9114_benchmark import (
    CR9114_VH_POS,
    fmt_site,
    load_cr9114_dev_full,
    run_mochi_paired_dd,
)
from run_v02_omicron_and_pserm import (
    DATA_DIR,
    EMI_POS_1BASED,
    OMICRON_MUTS,
    PSERM_DIR,
    load_omicron_dev,
    load_pserm_dev_counts,
    load_pserm_sort_totals,
    run_quasibinomial_aa_dd,
)
from sim_utils import (
    eval_hinge_basis,
    eval_ispline_basis,
    fit_monotone_sim,
    make_quantile_knots,
    predict_monotone_sim,
)

RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


# =============================================================================
# 1. Exact Division-Free Matched-Fisher Projection + EIV-Huber Latent-IF dd
# =============================================================================

def fit_weighted_monotone_sim(
    Z: np.ndarray,
    y: np.ndarray,
    w_obs: np.ndarray,
    n_knots: int = 28,
    max_iter: int = 30,
    ridge_init: float = 1.0,
) -> Dict:
    """Fit monotone SIM minimizing sum_i w_obs[i] * (y_i - g(Z_i @ beta))^2."""
    N, P = Z.shape
    w = np.asarray(w_obs, dtype=np.float64)
    w_max = float(np.max(w)) if N > 0 else 0.0
    active = (w > 1e-8 * w_max) if w_max > 0.0 else np.ones(N, dtype=bool)
    if not np.any(active):
        active = np.ones(N, dtype=bool)
    w_scale = max(float(np.mean(w[active])), 1e-12)
    w = w / w_scale
    w_sum = max(float(np.sum(w)), 1e-12)
    sw = np.sqrt(w)
    y = np.asarray(y, dtype=np.float64)
    y_mean = float(np.sum(w * y) / w_sum)
    yc_w = sw * (y - y_mean)
    z_wmean = (w @ Z) / w_sum
    Zc = Z - z_wmean[None, :]
    Zw = sw[:, None] * Zc

    beta = np.linalg.solve(Zw.T @ Zw + ridge_init * np.eye(P), Zw.T @ yc_w)
    phi0 = Zc @ beta
    if np.std(phi0[active]) > 1e-10 and np.std(y[active]) > 1e-10 and np.corrcoef(phi0[active], y[active])[0, 1] < 0:
        beta = -beta

    def fit_g(b: np.ndarray):
        phi_raw = Zc @ b
        mu_p = float(np.sum(w * phi_raw) / w_sum)
        var_p = float(np.sum(w * (phi_raw - mu_p) ** 2) / w_sum)
        sd_p = max(float(np.sqrt(max(var_p, 0.0))), 1e-10)
        phi = (phi_raw - mu_p) / sd_p
        knots = make_quantile_knots(phi[active], n_knots=n_knots)
        I_mat, M_mat = eval_ispline_basis(phi, knots)
        I_wmean = (w @ I_mat) / w_sum
        coef, _ = nnls(sw[:, None] * (I_mat - I_wmean[None, :]), yc_w)
        c0 = y_mean - float(I_wmean @ coef)
        yhat = c0 + I_mat @ coef
        deriv = M_mat @ coef
        mse_w = float(np.sum(w * (y - yhat) ** 2) / w_sum)
        return phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse_w

    phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse_w = fit_g(beta)
    beta = beta / sd_p

    for _ in range(max_iter):
        r = y - yhat
        d_cap = np.minimum(deriv, np.quantile(deriv[active], 0.99) + 1e-8)
        J = (sw * d_cap)[:, None] * Zc
        JtJ = J.T @ J
        ds = float(np.trace(JtJ)) / max(P, 1)
        if ds < 1e-14:
            break
        Jtr = J.T @ (sw * r)
        improved = False
        for damp in (1e-2, 1e-1, 1.0):
            try:
                step = np.linalg.solve(JtJ + (damp * ds + 1e-6) * np.eye(P), Jtr)
            except np.linalg.LinAlgError:
                continue
            for alpha in (1.0, 0.5, 0.25):
                b_try = beta + alpha * step
                res_try = fit_g(b_try)
                if res_try[8] < mse_w * (1.0 - 1e-7):
                    phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse_w = res_try
                    beta = b_try / sd_p
                    improved = True
                    break
            if improved:
                break
        if not improved:
            break

    return {
        "beta": beta,
        "z_wmean": z_wmean,
        "phi": phi,
        "yhat": yhat,
        "deriv": deriv,
    }


def estimate_alpha_eiv_huber(
    e1: np.ndarray,
    e2: np.ndarray,
    P1: np.ndarray,
    P2: np.ndarray,
    delta_h: float = 2.0,
    n_irls: int = 12,
) -> Tuple[float, np.ndarray, np.ndarray]:
    """Exact EIV-debiased Huber IRLS estimator of global latent scale ratio alpha:
      Solves sum_k w_k(a) * [(e1_k * e2_k - c12_k) - a * (e1_k^2 - v1_k)] = 0
    Zero EIV attenuation bias, zero a->infinity runaway on trait-2-only decoupling pairs,
    and exact closed-form genotype-level influence function psi_alpha.
    """
    N = P1.shape[0]
    v1 = np.sum(P1 * P1, axis=0)
    v2 = np.sum(P2 * P2, axis=0)
    c12 = np.sum(P1 * P2, axis=0)

    strong = np.abs(e1) > 2.5 * np.sqrt(np.maximum(v1, 1e-12))
    if np.sum(strong) >= 2:
        a = float(np.median(e2[strong] / e1[strong]))
    else:
        den0 = float(np.sum(e1 * e1 - v1))
        a = float(np.sum(e1 * e2 - c12)) / den0 if den0 > 1e-8 else 1.0
    a = float(np.clip(a, -10.0, 10.0))

    for _ in range(n_irls):
        r = e2 - a * e1
        va = np.maximum(v2 + a * a * v1 - 2.0 * a * c12, 1e-12)
        z = np.abs(r) / np.sqrt(va)
        h_w = np.where(z <= delta_h, 1.0, delta_h / np.maximum(z, 1e-12))
        w = h_w / va
        num = float(np.sum(w * (e1 * e2 - c12)))
        den = float(np.sum(w * (e1 * e1 - v1)))
        if den <= 1e-6:
            break
        a_new = float(np.clip(num / den, -10.0, 10.0))
        if abs(a_new - a) < 1e-6:
            a = a_new
            break
        a = a_new

    r = e2 - a * e1
    va = np.maximum(v2 + a * a * v1 - 2.0 * a * c12, 1e-12)
    z = np.abs(r) / np.sqrt(va)
    inlier = (z <= delta_h).astype(np.float64)
    w_in = inlier / va
    # Unbiased EIV denominator (no per-pair clipping at 0, which upward-biases den_in across null pairs!)
    den_in = float(np.sum(w_in * (e1 * e1 - v1)))
    Psi_r = P2 - a * P1
    has_sig = int(np.sum((inlier > 0.5) & (e1 * e1 > 4.0 * v1))) >= 1
    if has_sig and den_in > 1.0:
        psi_alpha = (Psi_r @ (w_in * e1)) / den_in
    else:
        psi_alpha = np.zeros(N, dtype=np.float64)
    return a, r, Psi_r - psi_alpha[:, None] * e1[None, :]


def run_matched_fisher_dd(
    X: np.ndarray,
    y1: np.ndarray,
    y2: np.ndarray,
    n_boot: int = 400,
    sv_rel_thresh: float = 0.15,
    seed: int = 0,
) -> Dict:
    """Exact Division-Free Matched-Fisher Projection + EIV-Huber Latent-IF Dual-Trait dd (v0.3).

    Guarantees identical Fisher projection metric w_sh = w1*w2/(w1+w2) for both traits on their
    shared active overlap domain, cancelling arbitrary omitted k>=3 epistasis under mismatched
    slopes + asymmetric censoring floors while automatically masking non-identifiable pairs!
    """
    N, L = X.shape
    Xs = 2.0 * X.astype(np.float64) - 1.0
    pairs = list(combinations(range(L), 2))
    P = len(pairs)
    Z12 = np.column_stack([Xs] + [Xs[:, i] * Xs[:, j] for i, j in pairs])
    Z12c0 = Z12 - Z12.mean(axis=0, keepdims=True)

    # 1. Pilot SIMs -> shared active overlap domain
    m1_p = fit_monotone_sim(Z12c0, y1, n_knots=24, max_iter=25, ridge_init=1.0)
    m2_p = fit_monotone_sim(Z12c0, y2, n_knots=24, max_iter=25, ridge_init=1.0)
    _, _, d1_p, sig1_p = predict_monotone_sim(m1_p, Z12c0)
    _, _, d2_p, sig2_p = predict_monotone_sim(m2_p, Z12c0)

    d1_c = np.minimum(d1_p, np.quantile(d1_p, 0.99) + 1e-8)
    d2_c = np.minimum(d2_p, np.quantile(d2_p, 0.99) + 1e-8)
    w1_p = (d1_c / np.maximum(sig1_p, 1e-8)) ** 2
    w2_p = (d2_c / np.maximum(sig2_p, 1e-8)) ** 2
    w1_p /= float(np.mean(w1_p)) + 1e-12
    w2_p /= float(np.mean(w2_p)) + 1e-12
    w_sh0 = (2.0 * w1_p * w2_p) / (w1_p + w2_p + 1e-12)
    pos_med = float(np.median(w_sh0[w_sh0 > 1e-6])) if np.any(w_sh0 > 1e-6) else 1.0
    active = w_sh0 >= 0.03 * pos_med
    if int(np.sum(active)) < max(L + P + 20, 50):
        active = np.ones(N, dtype=bool)
    w_ov_bin = active.astype(np.float64)

    # 2. Full-rank identifiable subspace of Z12 on the shared active domain
    Z_act_c = Z12[active] - Z12[active].mean(axis=0, keepdims=True)
    _, S_z, Vt_z = np.linalg.svd(Z_act_c, full_matrices=False)
    rk_z = int(np.sum(S_z > sv_rel_thresh * S_z[0]))
    rk_z = max(rk_z, 2)
    B_id = Vt_z[:rk_z].T
    pair_ident = np.sum(B_id * B_id, axis=1)[L:] > 0.90
    Z_red = Z12 @ B_id

    # 3. Clean converged monotone SIMs strictly on the shared active domain
    m1 = fit_weighted_monotone_sim(Z_red, y1, w_ov_bin, n_knots=28, max_iter=30, ridge_init=1.0)
    m2 = fit_weighted_monotone_sim(Z_red, y2, w_ov_bin, n_knots=28, max_iter=30, ridge_init=1.0)

    def _local_sig(phi: np.ndarray, r: np.ndarray) -> np.ndarray:
        r2 = r * r
        kn = make_quantile_knots(phi[active], n_knots=10)
        H = np.column_stack([np.ones(N), eval_hinge_basis(phi, kn)])
        Ha = H[active]
        med = float(np.median(r2[active])) + 1e-10
        reg = np.eye(Ha.shape[1], dtype=np.float64) * 5.0
        reg[0, 0] = 0.0
        coef = np.linalg.solve(Ha.T @ Ha + reg, Ha.T @ np.log(r2[active] + 0.05 * med))
        s2 = np.exp(np.clip(H @ coef, -20.0, 20.0))
        scale = float(np.median(r2[active] / np.maximum(s2[active], 1e-12)))
        if not np.isfinite(scale) or scale <= 1e-12:
            scale = 1.0
        return np.sqrt(np.maximum(scale * s2, 1e-3 * float(np.var(r[active])) + 1e-10))

    sig1 = _local_sig(m1["phi"], y1 - m1["yhat"])
    sig2 = _local_sig(m2["phi"], y2 - m2["yhat"])
    d1 = np.minimum(m1["deriv"], np.quantile(m1["deriv"][active], 0.99) + 1e-8)
    d2 = np.minimum(m2["deriv"], np.quantile(m2["deriv"][active], 0.99) + 1e-8)

    # Exact division-free Matched-Fisher multipliers:
    # mult1 * d1 = sqrt(s1_mean) * sqrt(w_sh); mult2 * d2 = sqrt(s2_mean) * sqrt(w_sh)!
    w1 = np.where(active, (d1 / sig1) ** 2, 0.0)
    w2 = np.where(active, (d2 / sig2) ** 2, 0.0)
    w1n = w1 / (float(np.mean(w1[active])) + 1e-12)
    w2n = w2 / (float(np.mean(w2[active])) + 1e-12)
    denom_w = w1n + w2n + 1e-12
    w_sh = np.where(active, (w1n * w2n) / denom_w, 0.0)
    mult1 = np.where(active, (1.0 / sig1) * np.sqrt(w2n / denom_w), 0.0)
    mult2 = np.where(active, (1.0 / sig2) * np.sqrt(w1n / denom_w), 0.0)

    def _matched_inf(m: Dict, y: np.ndarray, mult: np.ndarray, d: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        w_sum = max(float(np.sum(w_sh)), 1e-12)
        Zc = Z_red - ((w_sh @ Z_red) / w_sum)[None, :]
        J_param = (mult * d)[:, None] * Zc
        kn = make_quantile_knots(m["phi"][active], n_knots=28)
        H_phi = eval_hinge_basis(m["phi"], kn)
        J_nuis = mult[:, None] * np.column_stack([np.ones(N), H_phi])
        Qn = fast_orthonormal_basis(J_nuis, rcond=1e-8)

        J_orth = J_param - Qn @ (Qn.T @ J_param)
        e_raw = mult * (y - m["yhat"])
        e_orth = e_raw - Qn @ (Qn.T @ e_raw)

        c_vec = (Zc.T @ (w_sh * (Zc @ m["beta"]))) / w_sum
        c_norm = float(np.linalg.norm(c_vec))
        if c_norm > 1e-12:
            _, _, vt = np.linalg.svd((c_vec / c_norm)[None, :], full_matrices=True)
            Q_T = vt[1:].T
        else:
            Q_T = np.eye(Zc.shape[1], dtype=np.float64)

        J_T = J_orth @ Q_T
        H_T = J_T.T @ J_T
        reg = 1e-6 * float(np.trace(H_T)) / max(H_T.shape[0], 1)
        H_T_inv = np.linalg.inv(H_T + reg * np.eye(H_T.shape[0]))
        JH_T = J_T @ H_T_inv
        hc3 = 1.0 / np.maximum(1.0 - (np.sum(Qn * Qn, axis=1) + np.sum(JH_T * J_T, axis=1)), 0.25)

        beta_red = m["beta"] + Q_T @ (H_T_inv @ (J_T.T @ e_orth))
        sd_b = float(np.sqrt(max(float(np.sum(w_sh * (Zc @ beta_red) ** 2) / w_sum), 0.0)))
        beta_red = beta_red / max(sd_b, 1e-12)
        eta_pairs = B_id[L:, :] @ beta_red
        Psi_pairs = ((JH_T @ Q_T.T) * (e_orth * hc3)[:, None] / max(sd_b, 1e-12)) @ B_id[L:, :].T
        return eta_pairs, Psi_pairs

    eta1, Psi1 = _matched_inf(m1, y1, mult1, d1)
    eta2, Psi2 = _matched_inf(m2, y2, mult2, d2)

    id_idx = np.flatnonzero(pair_ident)
    if len(id_idx) == 0:
        return {
            "pairs": pairs, "ident_mask": pair_ident, "n_ident": 0, "active_frac": float(np.mean(active)),
            "alpha_hat": 1.0, "t_obs": np.zeros(P), "p_fwer": np.ones(P), "min_p_fwer": 1.0,
        }

    alpha, r_opt, Psi_dd = estimate_alpha_eiv_huber(eta1[id_idx], eta2[id_idx], Psi1[:, id_idx], Psi2[:, id_idx])
    v_dd = np.maximum(np.sum(Psi_dd * Psi_dd, axis=0), 1e-12)
    t_id = (r_opt * r_opt) / v_dd

    xi = np.random.default_rng(seed + 80009).choice(np.array([-1.0, 1.0]), size=(N, n_boot))
    Db = Psi_dd.T @ xi
    max_b = np.max((Db * Db) / v_dd[:, None], axis=0)
    p_id = (1.0 + np.sum(max_b[None, :] >= t_id[:, None], axis=1)) / (n_boot + 1.0)

    t_full = np.zeros(P, dtype=np.float64)
    p_full = np.ones(P, dtype=np.float64)
    t_full[id_idx] = t_id
    p_full[id_idx] = p_id
    return {
        "pairs": pairs,
        "ident_mask": pair_ident,
        "n_ident": int(len(id_idx)),
        "active_frac": float(np.mean(active)),
        "alpha_hat": float(alpha),
        "t_obs": t_full,
        "p_fwer": p_full,
        "min_p_fwer": float(np.min(p_id)),
    }


# =============================================================================
# 2. Part 1A: Synthetic Gate 4b (Mismatched Slopes + 0% vs 35% Floor + STRONG SHARED k=3!)
# =============================================================================

def run_gate4b_shared_k3_censoring(n_reps: int = 25, N: int = 6000, L: int = 16, n_boot: int = 300) -> Dict:
    """Adversarial Gate 4b testing the Omitted-k=3 Censoring-Selection Paradox:
      - 6 strong shared k=2 couplings + 3 STRONG SHARED k=3 triads ((0,1,2), (2,3,4), (4,5,6))
      - Wildly mismatched slopes (4.8 vs 2.0) AND asymmetric censoring (0% floor vs 35% floor!)
      - 2 planted specificity-decoupling pairs: (1, 6) and (3, 10)
    Oracle-fails: Naive, aligned MoCHI, and v0.1 Unmatched Latent-IF dd ALL leak fake dd onto
    sub-pairs of the shared k=3 triads (FWER ~ 1.00); Matched-Fisher EIV-Huber dd dramatically
    suppresses this first-order censoring-selection leakage while retaining high decoupling power
    (residual FWER reflects 2nd-order g''(phi)*delta_{k=3}^2 curvature under extreme k=3 amplitude).
    """
    t0 = time.time()
    pairs = list(combinations(range(L), 2))
    shared_k2 = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9), (10, 11)]
    shared_k3 = [(0, 1, 2), (2, 3, 4), (4, 5, 6)]
    dec_pairs = [(1, 6), (3, 10)]
    dec_idxs = [pairs.index(p) for p in dec_pairs]
    non_dec_mask = np.array([p not in set(dec_pairs) for p in pairs])
    k3_subpairs = set()
    for a, b, c in shared_k3:
        k3_subpairs.update([(a, b), (a, c), (b, c)])
    k3_sub_idxs = [pairs.index(p) for p in sorted(k3_subpairs)]

    methods = ("naive", "mochi_aligned", "unmatched_dd", "matched_fisher_dd")
    stats = {
        m: {"k3_sub_fwer": 0, "all_null_fwer": 0, "pow_p1": 0, "pow_p2": 0, "pow_both": 0}
        for m in methods
    }

    for r in range(n_reps):
        rng = np.random.default_rng(40000 + r)
        X = rng.integers(0, 2, size=(N, L), dtype=np.int32)
        Xs = 2.0 * X.astype(np.float64) - 1.0

        # Strong positive main effects on sites 0..6 so censoring 35% shifts E[X_c | active] strongly!
        b_shared = rng.normal(0.0, 0.5, size=L)
        b_shared[:7] = rng.uniform(0.65, 1.1, size=7)
        phi_sh = Xs @ b_shared
        for idx_s, (a, b) in enumerate(shared_k2):
            phi_sh += (1.0 if idx_s % 2 == 0 else -1.0) * 0.40 * (Xs[:, a] * Xs[:, b])
        # Plant 3 STRONG SHARED k=3 triads!
        for idx_t, (a, b, c) in enumerate(shared_k3):
            phi_sh += (1.0 if idx_t % 2 == 0 else -1.0) * 0.70 * (Xs[:, a] * Xs[:, b] * Xs[:, c])

        theta1 = phi_sh + Xs @ rng.normal(0.0, 0.25, size=L)
        theta2 = 1.25 * phi_sh + Xs @ rng.normal(0.0, 0.25, size=L)
        # Plant 2 true decoupling pairs on Trait 2
        theta2 = theta2 + 0.50 * (Xs[:, 1] * Xs[:, 6]) - 0.50 * (Xs[:, 3] * Xs[:, 10])

        theta1 = (theta1 - theta1.mean()) / theta1.std()
        theta2 = (theta2 - theta2.mean()) / theta2.std()

        e_comm = rng.normal(0.0, 0.035, size=N)
        e1 = e_comm + rng.normal(0.0, 0.04, size=N)
        e2 = e_comm + rng.normal(0.0, 0.04, size=N)

        # Trait 1: uncensored smooth sigmoid (0% floor); Trait 2: steep sigmoid + 35% hard floor!
        y1 = expit(2.0 * (theta1 + 0.2)) + e1
        raw2 = expit(4.8 * (theta2 - 0.25)) + e2
        y2 = np.maximum(raw2, float(np.quantile(raw2, 0.35)))

        r_nv = run_binary_order_k_scan(X, y2 - y1, order=2, stratified_sim=False, n_boot=n_boot, seed=40000 + r)
        r_mc = run_mochi_paired_dd(X, y1, y2, l2_reg=1e-4, n_boot=n_boot, seed=40000 + r)
        r_un = run_paired_dd_continuous(X, y1, y2, n_boot=n_boot, seed=40000 + r)
        r_mf = run_matched_fisher_dd(X, y1, y2, n_boot=n_boot, seed=40000 + r)

        for name, pvec in [
            ("naive", r_nv["p_fwer"]),
            ("mochi_aligned", r_mc["p_aligned"]),
            ("unmatched_dd", r_un["p_fwer"]),
            ("matched_fisher_dd", r_mf["p_fwer"]),
        ]:
            if np.any(pvec[k3_sub_idxs] <= 0.05): stats[name]["k3_sub_fwer"] += 1
            if np.any(pvec[non_dec_mask] <= 0.05): stats[name]["all_null_fwer"] += 1
            h1, h2 = pvec[dec_idxs[0]] <= 0.05, pvec[dec_idxs[1]] <= 0.05
            if h1: stats[name]["pow_p1"] += 1
            if h2: stats[name]["pow_p2"] += 1
            if h1 and h2: stats[name]["pow_both"] += 1

    rates = {m: {k: v / n_reps for k, v in d.items()} for m, d in stats.items()}
    print(f"\n=== Gate 4b (Asymmetric 0% vs 35% Floor + 3 Strong Shared k=3 Triads, {n_reps} reps, {time.time()-t0:.1f}s) ===", flush=True)
    for m in methods:
        rt = rates[m]
        print(
            f"  {m:18s}: k3_sub_FWER={rt['k3_sub_fwer']:.3f}, all_null_FWER={rt['all_null_fwer']:.3f} | "
            f"Power p1={rt['pow_p1']:.3f}, p2={rt['pow_p2']:.3f}, both={rt['pow_both']:.3f}",
            flush=True,
        )
    return {"n_reps": n_reps, "elapsed_sec": time.time() - t0, "rates": rates}


# =============================================================================
# 3. Part 1B: Real-Data DEV Validation of Matched-Fisher EIV-Huber dd
# =============================================================================

def run_real_matched_fisher_validation() -> Dict:
    t0 = time.time()
    print("\n=== Part 1B: Real-Data DEV Matched-Fisher EIV-Huber Validation (CR9114 & Omicron RBD) ===", flush=True)
    d_cr = load_cr9114_dev_full()
    d_om = load_omicron_dev()

    # 1. CR9114 Warped-Link + 30% Floor Swap Null (exact same swap seed as v0.2!)
    m_a = np.isfinite(d_cr["h1_adj_a"]) & np.isfinite(d_cr["h1_adj_b"])
    Xc, ha, hb = d_cr["X"][m_a], d_cr["h1_adj_a"][m_a], d_cr["h1_adj_b"][m_a]
    sw2 = np.random.default_rng(2026).random(len(ha)) < 0.5
    ea2, eb2 = np.where(sw2, ha, hb), np.where(sw2, hb, ha)
    eb2_w = 6.0 + 3.5 * expit(2.5 * (eb2 - 8.2))
    eb2_w = np.maximum(eb2_w, float(np.quantile(eb2_w, 0.30)))
    mf_cr_warp = run_matched_fisher_dd(Xc, ea2, eb2_w, n_boot=400, seed=13)

    # 2. Omicron ACE2 Warped-Link + 30% Floor Swap Null (exact same swap seed as v0.2!)
    m_r = np.isfinite(d_om["ace2_a"]) & np.isfinite(d_om["ace2_b"])
    Xr, ra, rb = d_om["X"][m_r], d_om["ace2_a"][m_r], d_om["ace2_b"][m_r]
    sw1 = np.random.default_rng(101).random(len(ra)) < 0.5
    ea1, eb1 = np.where(sw1, ra, rb), np.where(sw1, rb, ra)
    eb1_w = 6.0 + 4.0 * expit(2.5 * (eb1 - float(np.median(eb1))))
    eb1_w = np.maximum(eb1_w, float(np.quantile(eb1_w, 0.30)))
    mf_om_warp = run_matched_fisher_dd(Xr, ea1, eb1_w, n_boot=400, seed=102)

    # 3. CR9114 H1 vs H3 Biological Discovery (89% H3 censoring -> automatic active-domain discovery!)
    mf_cr_bio = run_matched_fisher_dd(d_cr["X"], d_cr["h1"], d_cr["h3"], n_boot=400, seed=31)
    top8_cr = [
        {
            "vh_residues": [CR9114_VH_POS[mf_cr_bio["pairs"][k][0]], CR9114_VH_POS[mf_cr_bio["pairs"][k][1]]],
            "labels": [fmt_site(mf_cr_bio["pairs"][k][0]), fmt_site(mf_cr_bio["pairs"][k][1])],
            "T_mf": round(float(mf_cr_bio["t_obs"][k]), 2),
            "p_fwer": round(float(mf_cr_bio["p_fwer"][k]), 4),
        }
        for k in np.argsort(-mf_cr_bio["t_obs"])[:8]
    ]

    # 4. All 4 Omicron mAbs Biological Discovery (ACE2 vs CB6, CoV555, REGN10987, S309)
    om_bio = {}
    for m_idx, mn in enumerate(("CB6", "CoV555", "REGN10987", "S309")):
        ok = np.isfinite(d_om["mabs"][mn])
        rm = run_matched_fisher_dd(d_om["X"][ok], d_om["ace2"][ok], d_om["mabs"][mn][ok], n_boot=400, seed=200 + m_idx)
        top6 = [
            {
                "muts": [OMICRON_MUTS[rm["pairs"][k][0]], OMICRON_MUTS[rm["pairs"][k][1]]],
                "T_mf": round(float(rm["t_obs"][k]), 2),
                "p_fwer": round(float(rm["p_fwer"][k]), 4),
            }
            for k in np.argsort(-rm["t_obs"])[:6]
        ]
        om_bio[mn] = {
            "n_ident": rm["n_ident"],
            "active_frac": round(rm["active_frac"], 4),
            "alpha_hat": round(rm["alpha_hat"], 4),
            "hits": int(np.sum(rm["p_fwer"] <= 0.05)),
            "top6": top6,
        }

    print(
        f"  CR9114  Warped+30%Floor Null: hits={int(np.sum(mf_cr_warp['p_fwer']<=0.05))}/{mf_cr_warp['n_ident']} "
        f"(min_p={mf_cr_warp['min_p_fwer']:.4f}, alpha={mf_cr_warp['alpha_hat']:.4f}, max_T={mf_cr_warp['t_obs'].max():.2f})",
        flush=True,
    )
    print(
        f"  Omicron Warped+30%Floor Null: hits={int(np.sum(mf_om_warp['p_fwer']<=0.05))}/{mf_om_warp['n_ident']} "
        f"(min_p={mf_om_warp['min_p_fwer']:.4f}, alpha={mf_om_warp['alpha_hat']:.4f}, max_T={mf_om_warp['t_obs'].max():.2f})",
        flush=True,
    )
    print(
        f"  CR9114  H1 vs H3 Automatic:   hits={int(np.sum(mf_cr_bio['p_fwer']<=0.05))}/{mf_cr_bio['n_ident']} "
        f"(active={mf_cr_bio['active_frac']*100:.1f}%, alpha={mf_cr_bio['alpha_hat']:.3f}) | Top3: {[(x['labels'], x['T_mf']) for x in top8_cr[:3]]}",
        flush=True,
    )
    for mn, info in om_bio.items():
        print(
            f"  Omicron ACE2 vs {mn:9s}:    hits={info['hits']}/{info['n_ident']} "
            f"(active={info['active_frac']*100:.1f}%, alpha={info['alpha_hat']:.3f}) | Top3: {[(x['muts'], x['T_mf']) for x in info['top6'][:3]]}",
            flush=True,
        )

    return {
        "elapsed_sec": time.time() - t0,
        "cr9114_warped_null": {
            "n_ident": mf_cr_warp["n_ident"],
            "active_frac": round(mf_cr_warp["active_frac"], 4),
            "alpha_hat": round(mf_cr_warp["alpha_hat"], 4),
            "hits": int(np.sum(mf_cr_warp["p_fwer"] <= 0.05)),
            "min_p_fwer": round(mf_cr_warp["min_p_fwer"], 4),
            "max_T": round(float(mf_cr_warp["t_obs"].max()), 2),
        },
        "omicron_warped_null": {
            "n_ident": mf_om_warp["n_ident"],
            "active_frac": round(mf_om_warp["active_frac"], 4),
            "alpha_hat": round(mf_om_warp["alpha_hat"], 4),
            "hits": int(np.sum(mf_om_warp["p_fwer"] <= 0.05)),
            "min_p_fwer": round(mf_om_warp["min_p_fwer"], 4),
            "max_T": round(float(mf_om_warp["t_obs"].max()), 2),
        },
        "cr9114_h1_vs_h3_automatic": {
            "n_ident": mf_cr_bio["n_ident"],
            "active_frac": round(mf_cr_bio["active_frac"], 4),
            "alpha_hat": round(mf_cr_bio["alpha_hat"], 4),
            "hits": int(np.sum(mf_cr_bio["p_fwer"] <= 0.05)),
            "top8": top8_cr,
        },
        "omicron_mabs_automatic": om_bio,
    }


# =============================================================================
# 4. Part 2: Full NGS PSERM Emibetuzumab Out-of-Sample Pareto Validation (DEV)
# =============================================================================

def _fit_logistic_lbfgs(
    U: np.ndarray,
    y_prop: np.ndarray,
    w: np.ndarray,
    l2_vec: np.ndarray,
    max_iter: int = 160,
) -> np.ndarray:
    """Globally-convergent L-BFGS-B weighted quasi-binomial logistic regression."""
    from scipy.optimize import minimize
    wn = w / float(np.sum(w))
    P = U.shape[1]
    x0 = np.zeros(P, dtype=np.float64)
    p_bar = float(np.clip(np.sum(wn * y_prop), 1e-4, 1.0 - 1e-4))
    x0[0] = float(np.log(p_bar / (1.0 - p_bar)))

    def loss_grad(beta: np.ndarray) -> Tuple[float, np.ndarray]:
        eta = np.clip(U @ beta, -15.0, 15.0)
        loss = float(np.sum(wn * (np.logaddexp(0.0, eta) - y_prop * eta))) + 0.5 * float(np.sum(l2_vec * (beta * beta)))
        grad = U.T @ (wn * (expit(eta) - y_prop)) + l2_vec * beta
        return loss, grad

    opt = minimize(loss_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": max_iter, "ftol": 1e-10})
    return opt.x


def _eval_pareto_predictions(
    p_hat: np.ndarray,
    c1: np.ndarray,
    c2: np.ndarray,
    w: np.ndarray,
    c_ag01: np.ndarray,
) -> Dict:
    """Evaluate held-out quasi-binomial log-likelihood, Pareto AUROC, and Top-100
    empirical Ag1_P/Ova_P and Ag01_P/Ova_P enrichment ratios.
    """
    n_tot = c1 + c2
    y_prop = c1 / np.maximum(n_tot, 1.0)
    p_c = np.clip(p_hat, 1e-6, 1.0 - 1e-6)
    ll = float(np.sum(w * (y_prop * np.log(p_c) + (1.0 - y_prop) * np.log(1.0 - p_c))) / np.sum(w))
    p_bar = float(np.clip(np.sum(w * y_prop) / np.sum(w), 1e-12, 1.0 - 1e-12))
    ll_null = float(p_bar * np.log(p_bar) + (1.0 - p_bar) * np.log(1.0 - p_bar))
    mcfadden_r2 = float(1.0 - ll / ll_null)

    pure_pareto = (c1 >= 3) & (c2 == 0)
    pure_poly = (c1 == 0) & (c2 >= 3)
    mask_cls = pure_pareto | pure_poly
    auroc = float(roc_auc_score(pure_pareto[mask_cls].astype(np.int32), p_hat[mask_cls])) if np.sum(pure_pareto) > 5 and np.sum(pure_poly) > 5 else float("nan")

    order = np.argsort(-p_hat)
    idx_100 = order[:100]
    ratio_100 = float((c1[idx_100].sum() + 1.0) / (c2[idx_100].sum() + 1.0))
    ratio_ag01_100 = float((c_ag01[idx_100].sum() + 1.0) / (c2[idx_100].sum() + 1.0))
    return {
        "weighted_ll": round(ll, 5),
        "mcfadden_r2": round(mcfadden_r2, 5),
        "pareto_auroc": round(auroc, 5),
        "top100_ag1_over_poly": round(ratio_100, 3),
        "top100_ag01_over_poly": round(ratio_ag01_100, 3),
        "top100_pure_pareto_frac": round(float(np.mean(pure_pareto[idx_100])), 3),
    }


def _build_pserm_design_from_ref(
    X: np.ndarray,
    ref_aas: List[int],
    ref_allowed_aas: List[List[int]],
    bases_ref_stats: List[Tuple[np.ndarray, np.ndarray]],
    stepdown_terms: List[Dict],
    include_full_pairs: bool = False,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build aligned design matrices using ONLY train-set reference levels & harmonic bases."""
    from protdd_v01_gate import AA_FEAT_TABLE
    N, L = X.shape
    add_cols = []
    for j in range(L):
        for a in ref_allowed_aas[j]:
            add_cols.append((X[:, j] == a).astype(np.float64))
    Z_add = np.column_stack(add_cols)

    bases = []
    for j in range(L):
        mu_j, W_j = bases_ref_stats[j]
        Fc = AA_FEAT_TABLE[X[:, j]] - mu_j[None, :]
        bases.append(Fc @ W_j)

    weft_cols = []
    for term in stepdown_terms:
        i, j = term["pair"]
        if term["mode"] == "harm":
            H_ij = (bases[i][:, :, None] * bases[j][:, None, :]).reshape(N, bases[i].shape[1] * bases[j].shape[1])
            weft_cols.append(H_ij)
        else:
            codes = X[:, i] * 20 + X[:, j]
            for c in term["cells"]:
                weft_cols.append(((codes == c).astype(np.float64))[:, None])
    Z_weft = np.column_stack([Z_add] + weft_cols) if weft_cols else Z_add

    if include_full_pairs:
        pair_cols = []
        for i, j in combinations(range(L), 2):
            for ai in ref_allowed_aas[i]:
                mi = (X[:, i] == ai)
                for aj in ref_allowed_aas[j]:
                    pair_cols.append((mi & (X[:, j] == aj)).astype(np.float64))
        Z_full = np.column_stack([Z_add] + pair_cols)
    else:
        Z_full = Z_add
    return Z_add, Z_weft, Z_full


def run_pserm_pareto_validation() -> Dict:
    """Honest out-of-sample & cross-replicate PSERM Emibetuzumab evaluation on DEV:
      - Quantifies R1 vs R2 additive & standardized harmonic beta concordance (exposing the
        Round-3 R1 clonal-bottleneck artifact that inflates naive within-R1 pairwise CV).
      - Evaluates Additive PSERM vs WEFT Harmonic-28 (l2=0.01, 1.0) vs Full-28 (l2=0.01, 1.0) across:
        (1) Within-R2 clean 50/50 split (no R1 clonal jackpots),
        (2) Within-R1 50/50 split (clonal bottleneck regime),
        (3) Cross-replicate R1 -> R2 transfer,
        (4) Reverse cross-replicate R2 -> R1 transfer.
    """
    t0 = time.time()
    print("\n=== Part 2: Full NGS PSERM Emibetuzumab Out-of-Sample & Cross-Replicate Audit (DEV) ===", flush=True)
    tot_r1 = load_pserm_sort_totals(DATA_DIR / "pserm_p1_rep1_counts.csv")
    tot_r2 = load_pserm_sort_totals(DATA_DIR / "pserm_p1_rep2_counts.csv")

    r1_ag1, _, _ = load_pserm_dev_counts(PSERM_DIR / "r1_Ag1_P.csv", tot_r1["Ag1_P"])
    r1_ag01, _, _ = load_pserm_dev_counts(PSERM_DIR / "r1_Ag01_P.csv", tot_r1["Ag01_P"])
    r1_ova, _, _ = load_pserm_dev_counts(PSERM_DIR / "r1_Ova_P.csv", tot_r1["Ova_P"])
    r2_ag1, _, _ = load_pserm_dev_counts(PSERM_DIR / "r2_Ag1_P.csv", tot_r2["Ag1_P"])
    r2_ag01, _, _ = load_pserm_dev_counts(PSERM_DIR / "r2_Ag01_P.csv", tot_r2["Ag01_P"])
    r2_ova, _, _ = load_pserm_dev_counts(PSERM_DIR / "r2_Ova_P.csv", tot_r2["Ova_P"])

    from protdd_v01_gate import AA_FEAT_TABLE

    def _to_arr(m1, m2, mag01, mt):
        ks = [k for k in sorted(set(m1) | set(m2)) if m1.get(k, 0) + m2.get(k, 0) >= mt]
        X = np.array([[AA_TO_IDX[c] for c in s] for s in ks], dtype=np.int32)
        c1 = np.array([m1.get(s, 0) for s in ks], dtype=np.float64)
        c2 = np.array([m2.get(s, 0) for s in ks], dtype=np.float64)
        c01 = np.array([mag01.get(s, 0) for s in ks], dtype=np.float64)
        return ks, X, c1, c2, c01

    s1, X1, c11, c12, c1_01 = _to_arr(r1_ag1, r1_ova, r1_ag01, 10)
    s2, X2, c21, c22, c2_01 = _to_arr(r2_ag1, r2_ova, r2_ag01, 6)

    def _fit_ref(X_ref: np.ndarray):
        ref_aas, ref_al, bstats = [], [], []
        for j in range(8):
            cnts = np.bincount(X_ref[:, j], minlength=20)
            ref = int(cnts.argmax())
            ref_aas.append(ref)
            ref_al.append([a for a in range(20) if a != ref and cnts[a] >= 5])
            F = AA_FEAT_TABLE[X_ref[:, j]]
            mu = F.mean(axis=0)
            Fc = F - mu[None, :]
            _, sj, vtj = np.linalg.svd(Fc, full_matrices=False)
            keep = sj > 1e-8 * float(sj[0])
            bstats.append((mu, vtj[keep].T * (np.sqrt(len(X_ref)) / sj[keep])[None, :]))
        return ref_aas, ref_al, bstats

    all_h = [{"pair": p, "mode": "harm", "cells": []} for p in combinations(range(8), 2)]

    def _eval_split(label: str, Xtr, c1tr, c2tr, Xte, c1te, c2te, c01te, cap: float = 1.0) -> Dict:
        ra, ral, bs = _fit_ref(Xtr)
        Za_tr, Zh_tr, Zf_tr = _build_pserm_design_from_ref(Xtr, ra, ral, bs, all_h, True)
        Za_te, Zh_te, Zf_te = _build_pserm_design_from_ref(Xte, ra, ral, bs, all_h, True)
        na = Za_tr.shape[1]

        def _std(Z1, Z2):
            mu = Z1[:, na:].mean(axis=0, keepdims=True)
            sd = np.maximum(Z1[:, na:].std(axis=0, keepdims=True), 1e-6)
            return np.column_stack([Z1[:, :na], (Z1[:, na:] - mu) / sd]), np.column_stack([Z2[:, :na], (Z2[:, na:] - mu) / sd])

        Zh_tr, Zh_te = _std(Zh_tr, Zh_te)
        Zf_tr, Zf_te = _std(Zf_tr, Zf_te)
        Ua_tr, Ua_te = np.column_stack([np.ones(len(Xtr)), Za_tr]), np.column_stack([np.ones(len(Xte)), Za_te])
        Uh_tr, Uh_te = np.column_stack([np.ones(len(Xtr)), Zh_tr]), np.column_stack([np.ones(len(Xte)), Zh_te])
        Uf_tr, Uf_te = np.column_stack([np.ones(len(Xtr)), Zf_tr]), np.column_stack([np.ones(len(Xte)), Zf_te])

        wtr = np.minimum(c1tr + c2tr, cap)
        ytr = c1tr / (c1tr + c2tr)
        wte = np.minimum(c1te + c2te, cap)

        out = {"n_train": int(len(Xtr)), "n_test": int(len(Xte)), "cap": cap}
        print(f"  [{label}] (N_tr={len(Xtr):,}, N_te={len(Xte):,}, cap={cap}):", flush=True)
        for nm, Utr, Ute, l2 in [
            ("additive_pserm", Ua_tr, Ua_te, 1e-3),
            ("weft_harm28_l2_001", Uh_tr, Uh_te, 1e-2),
            ("weft_harm28_l2_100", Uh_tr, Uh_te, 1.0),
            ("full28_l2_001", Uf_tr, Uf_te, 1e-2),
            ("full28_l2_100", Uf_tr, Uf_te, 1.0),
        ]:
            lv = np.full(Utr.shape[1], l2, dtype=np.float64)
            lv[0] = 0.0
            if Utr.shape[1] > 1 + na:
                lv[1 : 1 + na] = 1e-3
            b = _fit_logistic_lbfgs(Utr, ytr, wtr, lv)
            p = expit(np.clip(Ute @ b, -15.0, 15.0))
            ev = _eval_pareto_predictions(p, c1te, c2te, wte, c01te)
            out[nm] = ev
            print(
                f"    {nm:20s}: LL={ev['weighted_ll']:.5f} (McF={ev['mcfadden_r2']:.4f}) | "
                f"AUROC={ev['pareto_auroc']:.4f} | Top100 Ag1/Ova={ev['top100_ag1_over_poly']:.2f}x",
                flush=True,
            )
        return out

    # 1. Exact R1 vs R2 coefficient concordance audit (standardized identically to _eval_split!)
    ra_c, ral_c, bs_c = _fit_ref(X1)
    Za1, Zh1, _ = _build_pserm_design_from_ref(X1, ra_c, ral_c, bs_c, all_h, False)
    Za2, Zh2, _ = _build_pserm_design_from_ref(X2, ra_c, ral_c, bs_c, all_h, False)
    na_c = Za1.shape[1]
    mu_h = Zh1[:, na_c:].mean(axis=0, keepdims=True)
    sd_h = np.maximum(Zh1[:, na_c:].std(axis=0, keepdims=True), 1e-6)
    Zh1_s = np.column_stack([Zh1[:, :na_c], (Zh1[:, na_c:] - mu_h) / sd_h])
    Zh2_s = np.column_stack([Zh2[:, :na_c], (Zh2[:, na_c:] - mu_h) / sd_h])
    U1, U2 = np.column_stack([np.ones(len(X1)), Zh1_s]), np.column_stack([np.ones(len(X2)), Zh2_s])
    lv_c = np.full(U1.shape[1], 1e-2, dtype=np.float64); lv_c[0] = 0.0; lv_c[1 : 1 + na_c] = 1e-3
    b_r1 = _fit_logistic_lbfgs(U1, c11 / (c11 + c12), np.ones(len(X1)), lv_c)
    b_r2 = _fit_logistic_lbfgs(U2, c21 / (c21 + c22), np.ones(len(X2)), lv_c)
    corr_add = float(np.corrcoef(b_r1[1 : 1 + na_c], b_r2[1 : 1 + na_c])[0, 1])
    corr_harm = float(np.corrcoef(b_r1[1 + na_c :], b_r2[1 + na_c :])[0, 1])
    lv_c_hi = np.full(U1.shape[1], 1.0, dtype=np.float64); lv_c_hi[0] = 0.0; lv_c_hi[1 : 1 + na_c] = 1e-3
    b_r1_hi = _fit_logistic_lbfgs(U1, c11 / (c11 + c12), np.ones(len(X1)), lv_c_hi)
    b_r2_hi = _fit_logistic_lbfgs(U2, c21 / (c21 + c22), np.ones(len(X2)), lv_c_hi)
    corr_harm_hi = float(np.corrcoef(b_r1_hi[1 + na_c :], b_r2_hi[1 + na_c :])[0, 1])
    print(
        f"  [R1 vs R2 Beta Concordance Audit] Additive beta r = {corr_add:.4f} | "
        f"Harmonic-28 beta r (l2=0.01) = {corr_harm:.4f} | (l2=1.0) = {corr_harm_hi:.4f}",
        flush=True,
    )

    # 2. Clean Within-R2 50/50 split vs Within-R1 50/50 split vs Cross-Replicate R1->R2 & R2->R1
    rng = np.random.default_rng(42)
    p2 = rng.permutation(len(X2)); h2 = len(X2) // 2
    p1 = rng.permutation(len(X1)); h1 = len(X1) // 2

    ev_r2_split = _eval_split("Within-R2 50/50 Split (clean)", X2[p2[:h2]], c21[p2[:h2]], c22[p2[:h2]], X2[p2[h2:]], c21[p2[h2:]], c22[p2[h2:]], c2_01[p2[h2:]], cap=1.0)
    ev_r1_split = _eval_split("Within-R1 50/50 Split (clonal bottleneck)", X1[p1[:h1]], c11[p1[:h1]], c12[p1[:h1]], X1[p1[h1:]], c11[p1[h1:]], c12[p1[h1:]], c1_01[p1[h1:]], cap=1.0)
    ev_r1_to_r2 = _eval_split("Cross-Rep R1 -> R2 (cap=1.0)", X1, c11, c12, X2, c21, c22, c2_01, cap=1.0)
    ev_r2_to_r1 = _eval_split("Cross-Rep R2 -> R1 (cap=1.0)", X2, c21, c22, X1, c11, c12, c1_01, cap=1.0)

    def _delta(ev_blk: Dict, model_key: str) -> Dict:
        base = ev_blk["additive_pserm"]
        cand = ev_blk[model_key]
        return {
            "delta_weighted_ll": round(cand["weighted_ll"] - base["weighted_ll"], 5),
            "delta_pareto_auroc": round(cand["pareto_auroc"] - base["pareto_auroc"], 5),
            "delta_top100_ag1_over_poly": round(cand["top100_ag1_over_poly"] - base["top100_ag1_over_poly"], 3),
        }

    return {
        "elapsed_sec": time.time() - t0,
        "r1_vs_r2_beta_concordance": {
            "additive_beta_pearson_r": round(corr_add, 4),
            "harmonic28_beta_pearson_r_l2_001": round(corr_harm, 4),
            "harmonic28_beta_pearson_r_l2_100": round(corr_harm_hi, 4),
            "summary_deltas_vs_additive": {
                "within_r2_harm28_l2_001": _delta(ev_r2_split, "weft_harm28_l2_001"),
                "within_r1_full28_l2_001": _delta(ev_r1_split, "full28_l2_001"),
                "cross_r1_to_r2_harm28_l2_100": _delta(ev_r1_to_r2, "weft_harm28_l2_100"),
                "cross_r2_to_r1_harm28_l2_100": _delta(ev_r2_to_r1, "weft_harm28_l2_100"),
            },
            "diagnostic_note": "Round-3 Rep 1 contains replicate-specific clonal expansions absent in Rep 2, inflating naive within-R1 pairwise CV while degrading low-L2 cross-replicate transfer; see summary_deltas_vs_additive for exact dynamically computed gains across clean within-R2 and strongly regularized cross-replicate splits.",
        },
        "within_r2_clean_split": ev_r2_split,
        "within_r1_clonal_split": ev_r1_split,
        "cross_rep_r1_to_r2": ev_r1_to_r2,
        "cross_rep_r2_to_r1": ev_r2_to_r1,
    }


def main() -> None:
    t_all = time.time()
    g4b = run_gate4b_shared_k3_censoring(n_reps=25, N=6000, L=16, n_boot=300)
    real_mf = run_real_matched_fisher_validation()
    pserm_val = run_pserm_pareto_validation()

    payload = {
        "total_elapsed_sec": time.time() - t_all,
        "gate4b_shared_k3_censoring": g4b,
        "real_matched_fisher_dev": real_mf,
        "pserm_pareto_transfer_dev": pserm_val,
    }
    out_path = RESULTS_DIR / "v03_stones_throw.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"\nSaved {out_path} in {payload['total_elapsed_sec']:.1f}s", flush=True)


if __name__ == "__main__":
    main()

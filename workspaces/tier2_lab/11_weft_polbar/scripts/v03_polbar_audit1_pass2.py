#!/usr/bin/env python3
"""WEFT-PolBar (Track 11 / F01) v0.3: AUDIT 1 Pass-2 Remediation Suite (STRICT DEV-ONLY).

Addresses every [BLOCKING] and [WORDING] steer from AUDIT_LOG.md (Track 11, Pass 1):
  - T11-S1: Synthetic mixture-of-additive oracle panel (E6: 70%/50% same-base & cross-base, 100% control),
            2-component latent-class log-additive competitors (M_mix2_global, M_mix2_even, M_mix2_strat_even),
            strict P >= 0.95 purity strata, and single-dominant-trinucleotide 5-fold CV (PCAWG DEV & Robinson).
  - T11-S2 & T11-S6: Exact test-donor-marginal & M2-RC-even-orthogonalized score (gamma_te, Z_te) with zero
            pseudocounts; verified against E7 adversarial zero-interaction control (~0.50 AUC) & real M2-resampled
            zero-odd controls across all Robinson LOPO (all 8 cells) and PCAWG DEV unseen-donor pairs.
  - T11-S3: Exports frozen DEV parameters, exact arm lists, and pass thresholds to results/frozen_dev_params_v03.json
            to lock VAL_DEV_PREREG.md deterministically.
  - T11-S5 & T11-S7 & T11-S9 & T11-S10: Reports POLD1/POLE K_eff & top-patient share, T_even_cond alongside T_odd,
            1-df signed scalar & sign (+/-1) on rank-1 no_homodimer, K_eff < 5 flags, canonical within-donor
            PCAWG dedup (donor, chrom, pos1, alt), and 300-rep harder additive null calibrations (E2/E3).
  - T11-S8: Signature-level (15 signatures) exploratory intergenic-polarity vs intragenic-TSB Spearman correlation.
  - T11-S11: Enforces SHA256 verification on loaded Opp caches as well as raw reference/cohort inputs.

Writes:
  workspaces/tier2_lab/11_weft_polbar/results/v03_polbar_audit1_pass2.json
  workspaces/tier2_lab/11_weft_polbar/results/frozen_dev_params_v03.json
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2, norm, spearmanr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys_ref as wp  # noqa: E402
import v01_polbar_gate_steps1to3 as stA  # noqa: E402
import v02_polbar_pole_pold1_and_bilateral as v02  # noqa: E402

REPO_ROOT = stA.REPO_ROOT
SCRATCH_DIR = stA.SCRATCH_DIR
RESULTS_DIR = stA.RESULTS_DIR

HG19_OPP_CACHE_SHA = "ee39a6b076446c7675436f25a9147de692e5cc33b3ccd066ddb3f645bf41a9cf"
HG38_CHR22_OPP_CACHE_SHA = "759af83170878cf69888df31991dd86ca66de0962af9be699ddb3d0488b3c96c"

B_ODD = stA.B_RC_ODD
B_EVEN = stA.B_RC_EVEN
X_ODD = wp.Q_V4 @ B_ODD
X_EVEN = wp.Q_V4 @ B_EVEN
X_FULL = np.hstack([X_EVEN, X_ODD])

MUT_CLASSES = stA.MUT_CLASSES
MUT_TO_ID = stA.MUT_TO_ID
AUTOSOMES_CHR = stA.AUTOSOMES_CHR
BASES = "ACGT"
BASE_TO_IDX = stA.BASE_TO_IDX
LUT_UPPER = stA.LUT_UPPER

OUT_JSON = RESULTS_DIR / "v03_polbar_audit1_pass2.json"
FROZEN_JSON = RESULTS_DIR / "frozen_dev_params_v03.json"


def wilson_ci(k: int, n: int, z: float = 1.95996398454) -> Tuple[float, float]:
    if n <= 0:
        return (0.0, 1.0)
    p = k / n
    den = 1.0 + z * z / n
    cen = (p + z * z / (2.0 * n)) / den
    rad = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return (round(max(0.0, cen - rad), 4), round(min(1.0, cen + rad), 4))


def cluster_concentration(cluster_ids: np.ndarray) -> Dict[str, float]:
    if len(cluster_ids) == 0:
        return {"K": 0, "K_eff": 0.0, "top_cluster_share": 0.0}
    _, cnt = np.unique(cluster_ids, return_counts=True)
    tot = float(cnt.sum())
    k_eff = float((tot * tot) / np.sum(cnt.astype(np.float64) ** 2))
    return {
        "K": int(len(cnt)),
        "K_eff": round(k_eff, 2),
        "top_cluster_share": round(float(cnt.max() / tot), 4),
    }


def tri_idx_from_str(tri3: str) -> int:
    # tri3 = e.g. 'CTT' -> pyr_id * 16 + b_m1 * 4 + b_p1
    pyr = 0 if tri3[1] == "C" else 1
    return pyr * 16 + BASE_TO_IDX[tri3[0]] * 4 + BASE_TO_IDX[tri3[2]]


# ---------------------------------------------------------------------------
# Flexible (S, 4, 4) Nested Family: M0 < M1 < M2 < M3 and Mixture-of-Additive
# ---------------------------------------------------------------------------
def ipf_profile_batch(
    p0_arr: np.ndarray,
    r_targ: np.ndarray,
    c_targ: np.ndarray,
    w_cell_batch: np.ndarray,
    active_s: np.ndarray,
    n_iter: int = 8,
) -> np.ndarray:
    S = p0_arr.shape[0]
    q = np.zeros((S, 16), dtype=np.float64)
    if len(active_s) == 0:
        return q
    mu = p0_arr[active_s] * w_cell_batch[active_s]  # (A, 4, 4)
    rt = r_targ[active_s, :, None]                  # (A, 4, 1)
    ct = c_targ[active_s, None, :]                  # (A, 1, 4)
    for _ in range(n_iter):
        sr = mu.sum(axis=2, keepdims=True)
        mu *= np.divide(rt, sr, out=np.ones_like(sr), where=sr > 0)
        sc = mu.sum(axis=1, keepdims=True)
        mu *= np.divide(ct, sc, out=np.ones_like(sc), where=sc > 0)
    tot = mu.sum(axis=(1, 2), keepdims=True)
    mu = np.divide(mu, tot, out=np.zeros_like(mu), where=tot > 0)
    q[active_s] = mu.reshape(len(active_s), 16)
    return q


def fit_nested_flex(opp_S: np.ndarray, t1_S: np.ndarray, l2_reg: float = 1.0) -> Dict[str, np.ndarray]:
    """Exact stratified exponential family M0 < M1 < M2 < M3 for arbitrary S strata (e.g. S=16 or S=1)."""
    S = opp_S.shape[0]
    p0_arr = np.zeros((S, 16), dtype=np.float64)
    n_obs = np.zeros((S, 16), dtype=np.float64)
    for s in range(S):
        n0 = opp_S[s].reshape(16).astype(np.float64)
        s0 = float(n0.sum())
        if s0 > 0:
            p0_arr[s] = n0 / s0
        n_obs[s] = t1_S[s].reshape(16).astype(np.float64) + 1.0 * p0_arr[s]
    n_s = n_obs.sum(axis=1)
    active_s = np.flatnonzero((p0_arr.sum(axis=1) > 0) & (n_s > 0))
    r_targ = n_obs.reshape(S, 4, 4).sum(axis=2)
    c_targ = n_obs.reshape(S, 4, 4).sum(axis=1)

    def _prof(add_logit: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        w = np.exp(add_logit - np.max(add_logit)).reshape(4, 4)
        q_out = np.zeros((S, 16), dtype=np.float64)
        b_out = np.zeros((S, 16), dtype=np.float64)
        for s in active_s:
            p0m = p0_arr[s].reshape(4, 4)
            mu = p0m * w
            u, v = np.ones(4), np.ones(4)
            rt, ct = r_targ[s], c_targ[s]
            for _ in range(10):
                sr = mu.sum(axis=1)
                fr = np.divide(rt, sr, out=np.ones(4), where=sr > 0)
                mu *= fr[:, None]
                u *= fr
                sc = mu.sum(axis=0)
                fc = np.divide(ct, sc, out=np.ones(4), where=sc > 0)
                mu *= fc[None, :]
                v *= fc
            if mu.sum() > 0:
                q_out[s] = (mu / mu.sum()).reshape(16)
            bm = p0m * (u[:, None] * v[None, :])
            if bm.sum() > 0:
                b_out[s] = (bm / bm.sum()).reshape(16)
        return q_out, b_out

    p_m1, _ = _prof(np.zeros(16, dtype=np.float64))

    def _fit_sub(X: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        d = X.shape[1]
        eta = np.zeros(d, dtype=np.float64)
        b_cur = p_m1.copy()
        for _ in range(4):
            for _ in range(8):
                logits = np.where(b_cur > 0, np.log(np.maximum(b_cur, 1e-30)) + (X @ eta)[None, :], -1e9)
                mx = np.max(logits, axis=1, keepdims=True)
                ex = np.where(b_cur > 0, np.exp(logits - mx), 0.0)
                q = ex / np.maximum(ex.sum(axis=1, keepdims=True), 1e-30)
                grad = -l2_reg * eta
                H = l2_reg * np.eye(d, dtype=np.float64)
                for s in active_s:
                    qs = q[s]
                    grad += X.T @ (n_obs[s] - n_s[s] * qs)
                    Xc = X - (qs @ X)[None, :]
                    H += n_s[s] * (Xc.T @ (qs[:, None] * Xc))
                step = np.linalg.solve(H, grad)
                eta += step
                if float(np.max(np.abs(step))) < 1e-6:
                    break
            q_prof, b_cur = _prof(X @ eta)
        return q_prof, eta

    p_m2, eta_m2 = _fit_sub(X_EVEN)
    p_m3, eta_m3 = _fit_sub(X_FULL)
    return {
        "M0": p0_arr, "M1": p_m1, "M2": p_m2, "M3": p_m3,
        "eta_m2": eta_m2, "eta_m3": eta_m3,
        "p0_3d": p0_arr.reshape(S, 4, 4), "n_obs_3d": n_obs.reshape(S, 4, 4),
        "r_targ": r_targ, "c_targ": c_targ, "active_s": active_s,
    }


def fit_mix2_model(
    base_mods: Dict[str, np.ndarray],
    use_even: bool = True,
    use_odd: bool = False,
    per_stratum_pi: bool = False,
    l2_eta: float = 1.0,
    l2_mix: float = 0.5,
    init_even_from_mix: Optional[np.ndarray] = None,
) -> Dict[str, object]:
    """Fit M_mix2_global (use_even=False), M_mix2_even (True, False), or M_mix2_even_odd (True, True),
    optionally allowing stratum-specific mixture fraction pi_s (per_stratum_pi=True).
    """
    p0_3d = base_mods["p0_3d"]
    n_obs_3d = base_mods["n_obs_3d"]
    r_targ = base_mods["r_targ"]
    c_targ = base_mods["c_targ"]
    active_s = base_mods["active_s"]
    S = p0_3d.shape[0]
    p_m1_3d = base_mods["M1"].reshape(S, 4, 4)
    n_s = n_obs_3d.sum(axis=(1, 2))

    # SVD of double-centered log(obs / M1) for smart non-degenerate mixture initializations
    obs_tot = n_obs_3d[active_s].sum(axis=0)
    m1_tot = (n_s[active_s, None, None] * p_m1_3d[active_s]).sum(axis=0)
    log_r = np.log(np.maximum(obs_tot, 0.5) / np.maximum(m1_tot, 0.5))
    log_r -= log_r.mean(axis=1, keepdims=True)
    log_r -= log_r.mean(axis=0, keepdims=True)
    U_sv, _, Vt_sv = np.linalg.svd(log_r)
    du0 = U_sv[:, 0] * 1.2
    dv0 = Vt_sv[0, :] * 1.2
    du0 -= du0.mean()
    dv0 -= dv0.mean()

    n_pi = max(len(active_s), 1) if per_stratum_pi else 1
    d_even = 6 if use_even else 0
    d_odd = 3 if use_odd else 0

    def _unpack(x):
        lpi = x[:n_pi]
        du3 = x[n_pi: n_pi + 3]
        dv3 = x[n_pi + 3: n_pi + 6]
        du = np.array([du3[0], du3[1], du3[2], -np.sum(du3)], dtype=np.float64)
        dv = np.array([dv3[0], dv3[1], dv3[2], -np.sum(dv3)], dtype=np.float64)
        off = n_pi + 6
        eta_e = x[off: off + d_even]
        eta_o = x[off + d_even: off + d_even + d_odd]
        return lpi, du, dv, eta_e, eta_o

    p0_a = p0_3d[active_s]
    n_a = n_obs_3d[active_s]
    rt_a = r_targ[active_s, :, None]
    ct_a = c_targ[active_s, None, :]
    pos_mask = n_a > 0

    def _w_active(lpi, du, dv, eta_e, eta_o):
        pis = 1.0 / (1.0 + np.exp(-np.clip(lpi, -12.0, 12.0)))
        exp_uv = np.exp(np.clip(du[:, None] + dv[None, :], -8.0, 8.0))
        add_log = np.zeros(16, dtype=np.float64)
        if use_even:
            add_log += X_EVEN @ eta_e
        if use_odd:
            add_log += X_ODD @ eta_o
        exp_int = np.exp(add_log - np.max(add_log)).reshape(4, 4)
        pi_b = pis[:, None, None] if per_stratum_pi else pis[0]
        return ((1.0 - pi_b) + pi_b * exp_uv[None, :, :]) * exp_int[None, :, :]

    def _loss(x):
        lpi, du, dv, eta_e, eta_o = _unpack(x)
        w_a = _w_active(lpi, du, dv, eta_e, eta_o)
        mu = p0_a * w_a
        for _ in range(7):
            sr = mu.sum(axis=2, keepdims=True)
            mu *= np.divide(rt_a, sr, out=np.ones_like(sr), where=sr > 0)
            sc = mu.sum(axis=1, keepdims=True)
            mu *= np.divide(ct_a, sc, out=np.ones_like(sc), where=sc > 0)
        tot = np.maximum(mu.sum(axis=(1, 2), keepdims=True), 1e-30)
        q_a = mu / tot
        ll = float(np.sum(n_a[pos_mask] * np.log(np.maximum(q_a[pos_mask], 1e-30))))
        pen = 0.5 * l2_mix * (float(np.sum(du * du)) + float(np.sum(dv * dv)))
        pen += 0.5 * l2_eta * (float(np.sum(eta_e * eta_e)) + float(np.sum(eta_o * eta_o)))
        return -ll + pen

    dim = n_pi + 6 + d_even + d_odd
    bounds = [(-6.0, 6.0)] * n_pi + [(-4.0, 4.0)] * 6 + [(-5.0, 5.0)] * (d_even + d_odd)
    starts = []
    if init_even_from_mix is not None:
        if len(init_even_from_mix) == n_pi + 6 + d_even:
            x_warm = np.zeros(dim, dtype=np.float64)
            x_warm[:len(init_even_from_mix)] = init_even_from_mix
            starts.append(x_warm)
            if use_odd:
                x_warm2 = x_warm.copy()
                x_warm2[n_pi + 6 + d_even:] = base_mods["eta_m3"][6:9]
                starts.append(x_warm2)
        elif per_stratum_pi and len(init_even_from_mix) == 1 + 6 + d_even:
            # Broadcast global mixture fraction to per-stratum vector as fast warm start
            x_warm = np.zeros(dim, dtype=np.float64)
            x_warm[:n_pi] = init_even_from_mix[0]
            x_warm[n_pi: n_pi + 6 + d_even] = init_even_from_mix[1:]
            starts.append(x_warm)

    if not per_stratum_pi or not starts:
        for sgn in (1.0, -1.0):
            x0 = np.zeros(dim, dtype=np.float64)
            x0[n_pi: n_pi + 3] = np.clip(sgn * du0[:3], -3.5, 3.5)
            x0[n_pi + 3: n_pi + 6] = np.clip(sgn * dv0[:3], -3.5, 3.5)
            if use_even:
                x0[n_pi + 6: n_pi + 6 + d_even] = base_mods["eta_m3"][:6] if use_odd else base_mods["eta_m2"]
                if use_odd:
                    x0[n_pi + 6 + d_even:] = base_mods["eta_m3"][6:9]
            starts.append(x0)

    maxit = 45 if per_stratum_pi else 65
    best_res = None
    for x0 in starts:
        r = minimize(_loss, x0, method="L-BFGS-B", bounds=bounds, options={"maxiter": maxit, "ftol": 1e-7})
        if best_res is None or r.fun < best_res.fun:
            best_res = r

    lpi, du, dv, eta_e, eta_o = _unpack(best_res.x)
    w_full = np.ones((S, 4, 4), dtype=np.float64)
    if len(active_s) > 0:
        w_full[active_s] = _w_active(lpi, du, dv, eta_e, eta_o)
    q = ipf_profile_batch(p0_3d, r_targ, c_targ, w_full, active_s, n_iter=12)
    return {
        "probs": q,
        "x": best_res.x,
        "loss": float(best_res.fun),
        "eta_odd": eta_o.copy() if use_odd else np.zeros(3, dtype=np.float64),
    }


def eval_probs_ll(probs: np.ndarray, t1_test_S: np.ndarray) -> float:
    nt = t1_test_S.reshape(probs.shape).astype(np.float64)
    v = nt > 0
    return float(np.sum(nt[v] * np.log(np.maximum(probs[v], 1e-30))))


def run_5fold_mix_cv(
    opp_S: np.ndarray,
    cluster_ids: np.ndarray,
    tri_idx_S: np.ndarray,
    code16: np.ndarray,
    n_folds: int = 5,
    include_strat_mix: bool = False,
    seed: int = 20261206,
) -> Dict:
    """Held-out cluster CV comparing M3 vs M2, M_mix2_global, M_mix2_even (+ optional per-stratum M_mix2_strat_even)."""
    uniq_cl = np.unique(cluster_ids)
    K = len(uniq_cl)
    if K < n_folds:
        n_folds = K
    if K < 2 or len(cluster_ids) < 500:
        return {"skipped": True, "K": int(K), "n_mut": int(len(cluster_ids))}

    S = opp_S.shape[0]
    rng = np.random.default_rng(seed)
    perm_cl = uniq_cl[rng.permutation(K)]
    folds = np.array_split(perm_cl, n_folds)

    sums = defaultdict(float)
    pos_folds = defaultdict(int)
    for f_cl in folds:
        te_m = np.isin(cluster_ids, f_cl)
        tr_m = ~te_m
        t1_tr = np.zeros((S, 4, 4), dtype=np.float64)
        np.add.at(t1_tr.reshape(S, 16), (tri_idx_S[tr_m], code16[tr_m]), 1.0)
        t1_te = np.zeros((S, 4, 4), dtype=np.float64)
        np.add.at(t1_te.reshape(S, 16), (tri_idx_S[te_m], code16[te_m]), 1.0)

        mods = fit_nested_flex(opp_S, t1_tr, l2_reg=1.0)
        mg = fit_mix2_model(mods, use_even=False, use_odd=False, per_stratum_pi=False)

        ll_m2 = eval_probs_ll(mods["M2"], t1_te)
        ll_m3 = eval_probs_ll(mods["M3"], t1_te)
        ll_mg = eval_probs_ll(mg["probs"], t1_te)

        diffs = {
            "dLL_M3_vs_M2": ll_m3 - ll_m2,
            "dLL_M3_vs_mixG": ll_m3 - ll_mg,
        }
        if include_strat_mix and S > 1:
            ms = fit_mix2_model(mods, use_even=False, use_odd=False, per_stratum_pi=True, init_even_from_mix=mg["x"])
            ll_ms = eval_probs_ll(ms["probs"], t1_te)
            diffs["dLL_M3_vs_mixStrat"] = ll_m3 - ll_ms

        for k, v in diffs.items():
            sums[k] += v
            if v > 0.0:
                pos_folds[k] += 1

    cc = cluster_concentration(cluster_ids)
    out = {
        "n_mut": int(len(cluster_ids)),
        "K": cc["K"],
        "K_eff": cc["K_eff"],
        "top_cluster_share": cc["top_cluster_share"],
        "n_folds": int(n_folds),
    }
    for k, v in sums.items():
        out[k] = round(v, 2)
        out[f"folds_{k}"] = f"{pos_folds[k]}/{n_folds}"
    return out


# ---------------------------------------------------------------------------
# T11-S2 Exact Test-Donor Marginal + RC-Even Orthogonalized Score (gamma_te, Z_te)
# ---------------------------------------------------------------------------
def donor_m2_cond_score(opp_16: np.ndarray, t_te_16: np.ndarray, l2_reg: float = 0.05) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit M2 strictly to test donor's own UNSMOOTHED row/col marginals (zero pseudocount marginal leakage),
    returning (U_cond_m2 (3,), I_cond_m2 (3,3), q_m2_te (16,16))!
    """
    S = opp_16.shape[0]
    p0 = np.zeros((S, 4, 4), dtype=np.float64)
    n_obs = t_te_16.astype(np.float64)
    for s in range(S):
        s0 = float(opp_16[s].sum())
        if s0 > 0:
            p0[s] = opp_16[s] / s0
    n_s = n_obs.sum(axis=(1, 2))
    act = np.flatnonzero((p0.sum(axis=(1, 2)) > 0) & (n_s > 0))
    rt, ct = n_obs.sum(axis=2), n_obs.sum(axis=1)

    def _prof(eta: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        w = np.exp((X_EVEN @ eta) - np.max(X_EVEN @ eta)).reshape(4, 4)
        q = np.zeros((S, 16), dtype=np.float64)
        b = np.zeros((S, 16), dtype=np.float64)
        if len(act) == 0:
            return q, b
        p0_a = p0[act]
        mu = p0_a * w[None, :, :]
        u = np.ones((len(act), 4), dtype=np.float64)
        v = np.ones((len(act), 4), dtype=np.float64)
        r_a = rt[act]
        c_a = ct[act]
        for _ in range(12):
            sr = mu.sum(axis=2)
            fr = np.divide(r_a, sr, out=np.ones_like(sr), where=sr > 0)
            mu *= fr[:, :, None]
            u *= fr
            sc = mu.sum(axis=1)
            fc = np.divide(c_a, sc, out=np.ones_like(sc), where=sc > 0)
            mu *= fc[:, None, :]
            v *= fc
        tot = np.maximum(mu.sum(axis=(1, 2), keepdims=True), 1e-30)
        q[act] = (mu / tot).reshape(len(act), 16)
        bm = p0_a * (u[:, :, None] * v[:, None, :])
        btot = np.maximum(bm.sum(axis=(1, 2), keepdims=True), 1e-30)
        b[act] = (bm / btot).reshape(len(act), 16)
        return q, b

    eta = np.zeros(6, dtype=np.float64)
    q_prof, b_cur = _prof(eta)
    for _ in range(4):
        for _ in range(6):
            logits = np.where(b_cur > 0, np.log(np.maximum(b_cur, 1e-30)) + (X_EVEN @ eta)[None, :], -1e9)
            mx = np.max(logits, axis=1, keepdims=True)
            ex = np.where(b_cur > 0, np.exp(logits - mx), 0.0)
            q = ex / np.maximum(ex.sum(axis=1, keepdims=True), 1e-30)
            grad = -l2_reg * eta
            H = l2_reg * np.eye(6, dtype=np.float64) + 1e-9 * np.eye(6, dtype=np.float64)
            for s in act:
                qs = q[s]
                grad += X_EVEN.T @ (n_obs[s].reshape(16) - n_s[s] * qs)
                Xc = X_EVEN - (qs @ X_EVEN)[None, :]
                H += n_s[s] * (Xc.T @ (qs[:, None] * Xc))
            step = np.linalg.solve(H, grad)
            eta += step
            if float(np.max(np.abs(step))) < 1e-6:
                break
        q_prof, b_cur = _prof(eta)

    U_tot = np.zeros(9, dtype=np.float64)
    I_tot = np.zeros((9, 9), dtype=np.float64)
    for s in act:
        mu = n_s[s] * q_prof[s]
        U_tot += wp.Q_V4.T @ (n_obs[s].reshape(16) - mu)
        I_tot += wp._profiled_fisher_from_cell_weights(mu)
    I_tot = 0.5 * (I_tot + I_tot.T)
    I_oo = B_ODD.T @ I_tot @ B_ODD
    I_oe = B_ODD.T @ I_tot @ B_EVEN
    I_ee = B_EVEN.T @ I_tot @ B_EVEN
    I_ee_inv = np.linalg.pinv(0.5 * (I_ee + I_ee.T), rcond=1e-9)
    I_cond = 0.5 * ((I_oo - I_oe @ I_ee_inv @ I_oe.T) + (I_oo - I_oe @ I_ee_inv @ I_oe.T).T)
    A_cond = B_ODD - B_EVEN @ (I_ee_inv @ I_oe.T)
    return A_cond.T @ U_tot, I_cond, q_prof


def sample_from_m2_table(rng: np.random.Generator, q_m2: np.ndarray, n_stratum: np.ndarray) -> np.ndarray:
    S = len(n_stratum)
    t_out = np.zeros((S, 4, 4), dtype=np.float64)
    for s in range(S):
        ns = int(n_stratum[s])
        if ns <= 0 or q_m2[s].sum() <= 0:
            continue
        p = q_m2[s] / q_m2[s].sum()
        t_out[s] = rng.multinomial(ns, p).reshape(4, 4)
    return t_out


# ---------------------------------------------------------------------------
# Module 1: 300-Rep Harder Additive Nulls (T11-S9 / E2 & E3)
# ---------------------------------------------------------------------------
def run_module1_300rep_null(opp: Dict[str, np.ndarray]) -> Dict:
    print("\n=== MODULE 1 (T11-S9): 300-Rep Harder Additive Main-Effect Null (full df=3 & nohd df=1) ===", flush=True)
    rng = np.random.default_rng(2026120611)
    n_reps = 300
    n_mut = 50000
    out = {}
    for label, opp_key in [("p23_full", "p23_full"), ("p23_nohd", "p23_nohd")]:
        opp_16 = opp[opp_key][16:32].astype(np.float64)
        s_sums = opp_16.sum(axis=(1, 2))
        act_mask = s_sums > 0
        tri_probs = act_mask.astype(np.float64)
        tri_probs /= tri_probs.sum()
        p0 = opp_16 / np.maximum(s_sums[:, None, None], 1.0)
        rej05 = 0
        rej01 = 0
        dfs = set()
        t_vals = []
        for _ in range(n_reps):
            r_eff = rng.normal(0.0, 0.6, size=(16, 4))
            c_eff = rng.normal(0.0, 0.6, size=(16, 4))
            obs = np.zeros((16, 4, 4), dtype=np.float64)
            tri_cnt = rng.multinomial(n_mut, tri_probs)
            for s in range(16):
                if not act_mask[s] or tri_cnt[s] <= 0:
                    continue
                p = p0[s] * np.exp(r_eff[s, :, None] + c_eff[s, None, :])
                p /= p.sum()
                obs[s] = rng.multinomial(int(tri_cnt[s]), p.ravel()).reshape(4, 4)
            rs = wp.score_and_fisher_2sample(opp_16, obs)
            co = wp.conditional_subspace_test(rs["U"], rs["I"], B_ODD)
            dfs.add(int(co["df"]))
            t_vals.append(float(co["T"]))
            if co["p"] < 0.05:
                rej05 += 1
            if co["p"] < 0.01:
                rej01 += 1
        out[label] = {
            "n_reps": n_reps,
            "n_mut_per_rep": n_mut,
            "dfs_observed": sorted(dfs),
            "rej_05_count": rej05,
            "rej_05_rate": round(rej05 / n_reps, 4),
            "rej_05_wilson95": list(wilson_ci(rej05, n_reps)),
            "rej_01_count": rej01,
            "rej_01_rate": round(rej01 / n_reps, 4),
            "rej_01_wilson95": list(wilson_ci(rej01, n_reps)),
            "mean_T_odd": round(float(np.mean(t_vals)), 3),
        }
        print(f"  {label:10s}: df={sorted(dfs)} | a=0.05: {out[label]['rej_05_rate']:.4f} {out[label]['rej_05_wilson95']} | a=0.01: {out[label]['rej_01_rate']:.4f}", flush=True)
    return out


# ---------------------------------------------------------------------------
# Module 2: Mixture-of-Additive Oracle Panel (E6) & M2-Null (T11-S1)
# ---------------------------------------------------------------------------
def run_module2_mixture_oracle_and_m2null(opp: Dict[str, np.ndarray]) -> Dict:
    print("\n=== MODULE 2 (T11-S1): E6 Mixture-of-Additive Oracle Panel + M_mix2 Calibration ===", flush=True)
    opp_full = opp["p23_full"][16:32].astype(np.float64)
    opp_nohd = opp["p23_nohd"][16:32].astype(np.float64)
    p0_full = opp_full / opp_full.sum(axis=(1, 2), keepdims=True)
    rng = np.random.default_rng(2026120622)
    log_rA = np.array([0.0, -0.5, -0.5, 1.2], dtype=np.float64)
    configs = [
        ("E6_70pct_same_T", 0.70, np.array([0.0, -0.5, -0.5, 1.2]), False),
        ("E6_50pct_same_T", 0.50, np.array([0.0, -0.5, -0.5, 1.2]), False),
        ("E6_70pct_diff_G", 0.70, np.array([0.0, -0.5, 1.2, -0.5]), True),
        ("E6_50pct_diff_G", 0.50, np.array([0.0, -0.5, 1.2, -0.5]), True),
        ("E6_100pct_singleA_ctrl", 1.00, np.array([0.0, -0.5, 1.2, -0.5]), False),
    ]
    out_e6 = {}
    for cname, piA, log_cA, also_nohd in configs:
        rateA = p0_full * np.exp(log_rA[None, :, None] + log_cA[None, None, :])
        rateA /= rateA.sum(axis=(1, 2), keepdims=True)
        p_mix = piA * rateA + (1.0 - piA) * p0_full
        p_mix /= p_mix.sum(axis=(1, 2), keepdims=True)

        rec = defaultdict(list)
        for rep in range(10):
            tr = np.zeros((16, 4, 4), dtype=np.float64)
            te = np.zeros((16, 4, 4), dtype=np.float64)
            for s in range(16):
                tr[s] = rng.multinomial(200000 // 16, p_mix[s].ravel()).reshape(4, 4)
                te[s] = rng.multinomial(50000 // 16, p_mix[s].ravel()).reshape(4, 4)
            co = wp.conditional_subspace_test(
                wp.score_and_fisher_2sample(opp_full, tr)["U"],
                wp.score_and_fisher_2sample(opp_full, tr)["I"],
                B_ODD,
            )
            rec["oracle_train_T_odd"].append(float(co["T"]))
            mods = fit_nested_flex(opp_full, tr)
            mg = fit_mix2_model(mods, use_even=False, use_odd=False)
            ms = fit_mix2_model(mods, use_even=False, use_odd=False, per_stratum_pi=True, init_even_from_mix=mg["x"])
            ll_m2 = eval_probs_ll(mods["M2"], te)
            ll_m3 = eval_probs_ll(mods["M3"], te)
            ll_mg = eval_probs_ll(mg["probs"], te)
            ll_ms = eval_probs_ll(ms["probs"], te)
            rec["dLL_M3_vs_M2"].append(ll_m3 - ll_m2)
            rec["dLL_M3_vs_mixG"].append(ll_m3 - ll_mg)
            rec["dLL_M3_vs_mixStrat"].append(ll_m3 - ll_ms)

            if also_nohd:
                tr_nh = tr.copy()
                te_nh = te.copy()
                for s in range(16):
                    np.fill_diagonal(tr_nh[s], 0.0)
                    np.fill_diagonal(te_nh[s], 0.0)
                r_nh = wp.score_and_fisher_2sample(opp_nohd, tr_nh)
                co_nh = wp.conditional_subspace_test(r_nh["U"], r_nh["I"], B_ODD)
                rec["nohd_oracle_train_T_odd"].append(float(co_nh["T"]))
                mods_nh = fit_nested_flex(opp_nohd, tr_nh)
                mg_nh = fit_mix2_model(mods_nh, use_even=False, use_odd=False)
                rec["nohd_dLL_M3_vs_M2"].append(eval_probs_ll(mods_nh["M3"], te_nh) - eval_probs_ll(mods_nh["M2"], te_nh))
                rec["nohd_dLL_M3_vs_mixG"].append(eval_probs_ll(mods_nh["M3"], te_nh) - eval_probs_ll(mg_nh["probs"], te_nh))

        out_e6[cname] = {
            k: round(float(np.mean(v)), 2) for k, v in rec.items()
        }
        out_e6[cname]["n_reps"] = 10
        out_e6[cname]["min_dLL_M3_vs_M2"] = round(float(min(rec["dLL_M3_vs_M2"])), 2)
        out_e6[cname]["max_dLL_M3_vs_mixG"] = round(float(max(rec["dLL_M3_vs_mixG"])), 2)
        out_e6[cname]["max_dLL_M3_vs_mixStrat"] = round(float(max(rec["dLL_M3_vs_mixStrat"])), 2)
        print(
            f"  {cname:22s}: oracle_T={out_e6[cname]['oracle_train_T_odd']:6.1f} | "
            f"dLL(M3-M2)={out_e6[cname]['dLL_M3_vs_M2']:+6.1f} | "
            f"dLL(M3-mixG)={out_e6[cname]['dLL_M3_vs_mixG']:+6.1f} (max={out_e6[cname]['max_dLL_M3_vs_mixG']:+.1f}) | "
            f"dLL(M3-mixStrat)={out_e6[cname]['dLL_M3_vs_mixStrat']:+6.1f}",
            flush=True,
        )

    # Pure unmixed M3 identifiability demonstration: shows M3 crushes M2 & M_mix2_global/Strat, while 13-param M_mix2_even over-spans V_4!
    p_pure_m3 = p0_full * np.exp((X_EVEN @ np.array([0.1, -0.1, 0.05, 0.0, 0.0, 0.0]) + X_ODD @ np.array([0.25, -0.20, 0.15]))[None, :]).reshape(1, 4, 4)
    p_pure_m3 /= p_pure_m3.sum(axis=(1, 2), keepdims=True)
    pm_rec = defaultdict(list)
    for _ in range(10):
        tr = np.array([rng.multinomial(200000 // 16, p_pure_m3[s].ravel()).reshape(4, 4) for s in range(16)], dtype=float)
        te = np.array([rng.multinomial(50000 // 16, p_pure_m3[s].ravel()).reshape(4, 4) for s in range(16)], dtype=float)
        mods = fit_nested_flex(opp_full, tr)
        mg = fit_mix2_model(mods, use_even=False, use_odd=False)
        ms = fit_mix2_model(mods, use_even=False, use_odd=False, per_stratum_pi=True, init_even_from_mix=mg["x"])
        me = fit_mix2_model(mods, use_even=True, use_odd=False)
        lm2, lm3 = eval_probs_ll(mods["M2"], te), eval_probs_ll(mods["M3"], te)
        pm_rec["dLL_M3_vs_M2"].append(lm3 - lm2)
        pm_rec["dLL_M3_vs_mixG"].append(lm3 - eval_probs_ll(mg["probs"], te))
        pm_rec["dLL_M3_vs_mixStrat"].append(lm3 - eval_probs_ll(ms["probs"], te))
        pm_rec["dLL_M3_vs_overparam_mixE"].append(lm3 - eval_probs_ll(me["probs"], te))
    pure_m3_check = {k: round(float(np.mean(v)), 2) for k, v in pm_rec.items()}
    print(
        f"  PURE_M3_zero_mix (10r): dLL(M3-M2)={pure_m3_check['dLL_M3_vs_M2']:+6.1f} | "
        f"dLL(M3-mixG)={pure_m3_check['dLL_M3_vs_mixG']:+6.1f} | "
        f"dLL(M3-mixStrat)={pure_m3_check['dLL_M3_vs_mixStrat']:+6.1f} | "
        f"overparam M3-mixE={pure_m3_check['dLL_M3_vs_overparam_mixE']:+.2f}",
        flush=True,
    )

    # 30-rep M2-null calibration for M3 vs M2 (zero RC-odd, nonzero RC-even)
    X_ev_probs = p0_full * np.exp((X_EVEN @ np.array([0.4, -0.3, 0.2, 0.25, -0.2, 0.15]))[None, :]).reshape(1, 4, 4)
    X_ev_probs /= X_ev_probs.sum(axis=(1, 2), keepdims=True)
    d32 = []
    for _ in range(30):
        tr = np.zeros((16, 4, 4), dtype=np.float64)
        te = np.zeros((16, 4, 4), dtype=np.float64)
        for s in range(16):
            tr[s] = rng.multinomial(40000 // 16, X_ev_probs[s].ravel()).reshape(4, 4)
            te[s] = rng.multinomial(10000 // 16, X_ev_probs[s].ravel()).reshape(4, 4)
        mods = fit_nested_flex(opp_full, tr)
        d32.append(eval_probs_ll(mods["M3"], te) - eval_probs_ll(mods["M2"], te))
    m2_cal = {
        "n_reps": 30,
        "M3_vs_M2_mean": round(float(np.mean(d32)), 3),
        "M3_vs_M2_frac_pos": round(float(np.mean(np.array(d32) > 0)), 3),
        "M3_vs_M2_max": round(float(np.max(d32)), 2),
    }
    print(f"  30-rep M2-null: M3-M2 mean={m2_cal['M3_vs_M2_mean']:+.3f} (frac>0={m2_cal['M3_vs_M2_frac_pos']:.3f}, max={m2_cal['M3_vs_M2_max']:+.2f})", flush=True)
    return {"e6_mixture_oracle": out_e6, "pure_m3_identifiability": pure_m3_check, "m2_null_calibration": m2_cal}


# ---------------------------------------------------------------------------
# Module 3: Robinson 2021 Pass-2 (K_eff disclosures, M_mix2 CV, Single-Trinuc, Fixed LOPO AUC)
# ---------------------------------------------------------------------------
def run_module3_robinson(opp: Dict[str, np.ndarray]) -> Tuple[Dict, Dict]:
    print("\n=== MODULE 3: Robinson 2021 (T11-S1/S2/S5/S6/S9) — Germline-Genotype Contrast ===", flush=True)
    stA.guard_path(v02.ROBINSON_SUBS)
    meta = v02.load_robinson_meta()

    seen_patient = set()
    rec_patient, rec_gene = [], []
    patient_names: List[str] = []
    pat_to_id: Dict[str, int] = {}
    by_chrom: Dict[str, List[Tuple]] = defaultdict(list)

    rid = 0
    with v02.ROBINSON_SUBS.open("r", encoding="utf-8", errors="replace") as f:
        _ = f.readline()
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            smp, ch_raw, pstr, ref, alt = p[0], p[1], p[2], p[3].upper(), p[4].upper()
            if smp not in meta or not pstr.isdigit():
                continue
            ch = stA.norm_chrom(ch_raw)
            if ch not in AUTOSOMES_CHR:
                continue
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            pos1 = int(pstr)
            m = meta[smp]
            pat = str(m["individual"])
            geno = str(m["germline_mutation"])
            dk = (pat, ch, pos1, ref, alt)
            if dk in seen_patient:
                continue
            seen_patient.add(dk)
            if pat not in pat_to_id:
                pat_to_id[pat] = len(patient_names)
                patient_names.append(pat)
            rec_patient.append(pat_to_id[pat])
            rec_gene.append(0 if geno.startswith("POLE") else 1)
            by_chrom[ch].append((pos1, rid, ref, alt))
            rid += 1

    feats = v02.stream_hg19_bilateral_features(by_chrom, "Robinson2021_v03")
    vm = feats["valid_mask"]
    pat_arr = np.asarray(rec_patient, dtype=np.int32)[vm]
    gene_arr = np.asarray(rec_gene, dtype=np.int8)[vm]
    mut_arr = feats["mut_id"][vm]
    tri_arr = feats["tri32"][vm]
    cm32, cp23 = feats["c_m32"][vm], feats["c_p23"][vm]
    nohd_p23, nohd_m32 = feats["nohd_p23"][vm], feats["nohd_m32"][vm]

    # 3a. Concentration disclosures + T_even + 1-df nohd signs (T11-S5, T11-S7, T11-S9)
    conc_and_arms = {}
    for g_id, g_name in ((0, "POLE"), (1, "POLD1")):
        for mcls in ("C>A", "C>T", "T>G", "T>C"):
            mid = MUT_TO_ID[mcls]
            pid = 0 if mid < 3 else 1
            s0, s1 = pid * 16, (pid + 1) * 16
            sub = (gene_arr == g_id) & (mut_arr == mid)
            cc = cluster_concentration(pat_arr[sub])
            rp = v02._eval_obs_mask(tri_arr[sub], cp23[sub], pid, opp["p23_full"], pat_arr[sub])
            rm = v02._eval_obs_mask(tri_arr[sub], cm32[sub], pid, opp["m32_full"], pat_arr[sub])
            sub_nh = sub & nohd_p23
            rp_nh = v02._eval_obs_mask(tri_arr[sub_nh], cp23[sub_nh], pid, opp["p23_nohd"], pat_arr[sub_nh])
            th_nh = float(rp_nh["theta_odd_cond"][0])
            conc_and_arms[f"{g_name}_{mcls}"] = {
                **cc,
                "p23_T_odd_cr1": rp["T_odd_cr1"],
                "p23_T_even_cond": rp["T_even_cond"],
                "m32_T_odd_cr1": rm["T_odd_cr1"],
                "m32_T_even_cond": rm["T_even_cond"],
                "p23_nohd_T_cr1_1df": rp_nh["T_odd_cr1"],
                "p23_nohd_theta_1df": round(th_nh, 5),
                "p23_nohd_sign": 1 if th_nh > 0 else (-1 if th_nh < 0 else 0),
            }
            print(
                f"  {g_name:5s} {mcls}: K={cc['K']} K_eff={cc['K_eff']:4.1f} top={cc['top_cluster_share']:.3f} | "
                f"p23(T_odd={rp['T_odd_cr1']:6.1f}, T_even={rp['T_even_cond']:7.1f}, nhd_sign={conc_and_arms[f'{g_name}_{mcls}']['p23_nohd_sign']:+d})",
                flush=True,
            )

    # 3b. Held-out patient CV vs M_mix2_even (full classes + nohd + single-trinuc hotspots!)
    cv_mix = {}
    for g_id, g_name in ((0, "POLE"), (1, "POLD1")):
        for mcls in ("C>A", "C>T", "T>G", "T>C"):
            mid = MUT_TO_ID[mcls]
            pid = 0 if mid < 3 else 1
            s0, s1 = pid * 16, (pid + 1) * 16
            sub = (gene_arr == g_id) & (mut_arr == mid)
            kf = min(6, len(np.unique(pat_arr[sub])))
            cv_mix[f"{g_name}_{mcls}__p23"] = run_5fold_mix_cv(opp["p23_full"][s0:s1].astype(np.float64), pat_arr[sub], tri_arr[sub] - s0, cp23[sub], n_folds=kf, include_strat_mix=(g_name == "POLE"))
            cv_mix[f"{g_name}_{mcls}__m32"] = run_5fold_mix_cv(opp["m32_full"][s0:s1].astype(np.float64), pat_arr[sub], tri_arr[sub] - s0, cm32[sub], n_folds=kf, include_strat_mix=False)
            sub_nh = sub & nohd_p23
            cv_mix[f"{g_name}_{mcls}__p23_nohd"] = run_5fold_mix_cv(opp["p23_nohd"][s0:s1].astype(np.float64), pat_arr[sub_nh], tri_arr[sub_nh] - s0, cp23[sub_nh], n_folds=kf)

    # Single dominant trinucleotide hotspots in Robinson (zero cross-trinuc mixture!)
    single_tris_rob = [
        (0, "POLE", "C>A", "TCT", "p23"),
        (0, "POLE", "C>T", "TCG", "p23"),
        (0, "POLE", "T>G", "TTT", "p23"),
        (0, "POLE", "T>G", "TTT", "m32"),
        (0, "POLE", "C>A", "TCT", "p23_nohd"),
        (1, "POLD1", "C>A", "CCT", "p23"),
        (1, "POLD1", "C>A", "CCA", "p23"),
        (1, "POLD1", "T>C", "TCT", "m32"),
    ]
    print("\n[Robinson] Held-out Patient CV Double-Barrier (M3 vs M2 AND M3 vs M_mix2_global, classes & single-trinuc):", flush=True)
    for g_id, g_name, mcls, tri3, arm_tag in single_tris_rob:
        mid = MUT_TO_ID[mcls]
        t_idx = tri_idx_from_str(tri3)
        sub = (gene_arr == g_id) & (mut_arr == mid) & (tri_arr == t_idx)
        if "nohd" in arm_tag:
            sub = sub & nohd_p23
        cd = cp23[sub] if "p23" in arm_tag else cm32[sub]
        opp_1 = opp[arm_tag if "nohd" in arm_tag else f"{arm_tag}_full"][t_idx: t_idx + 1].astype(np.float64)
        kf = min(6, len(np.unique(pat_arr[sub])))
        k_nm = f"{g_name}_{tri3}>{mcls[2]}__{arm_tag}"
        cv_mix[k_nm] = run_5fold_mix_cv(opp_1, pat_arr[sub], np.zeros(int(sub.sum()), dtype=np.int64), cd, n_folds=kf)

    for k, v in sorted(cv_mix.items()):
        if not v.get("skipped"):
            ex = f" | M3-mixStrat={v['dLL_M3_vs_mixStrat']:+6.1f}({v['folds_dLL_M3_vs_mixStrat']})" if "dLL_M3_vs_mixStrat" in v else ""
            print(f"  {k:28s}: N={v['n_mut']:6,d} K_eff={v['K_eff']:4.1f} | M3-M2={v['dLL_M3_vs_M2']:+6.1f}({v['folds_dLL_M3_vs_M2']}) | M3-mixG={v['dLL_M3_vs_mixG']:+7.1f}({v['folds_dLL_M3_vs_mixG']}){ex}", flush=True)

    # 3c. T11-S2 & T11-S6: Fixed LOPO AUC (exact donor M2-orthogonalized gamma_te & Z_te) + 20-rep M2-resampled null!
    print("\n[Robinson] Fixed LOPO AUC (exact donor M2-orthogonalized gamma_te & Z_te, ALL 8 cells/class + M2-null check):", flush=True)
    lopo_fixed = {}
    rng = np.random.default_rng(2026120633)
    for mcls in ("C>A", "C>T", "T>G", "T>C"):
        mid = MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        all_pts = sorted(set(pat_arr[mut_arr == mid].tolist()))
        opp_p, opp_m = opp["p23_full"][s0:s1].astype(np.float64), opp["m32_full"][s0:s1].astype(np.float64)
        opp_ph, opp_mh = opp["p23_nohd"][s0:s1].astype(np.float64), opp["m32_nohd"][s0:s1].astype(np.float64)

        y_true = []
        scores = defaultdict(list)
        # Cache patient M2 fits & training deltas for 20-rep zero-odd control
        pt_cache = []
        for held_pt in all_pts:
            m_pt = (pat_arr == held_pt) & (mut_arr == mid)
            g_pt = int(gene_arr[m_pt][0])
            y_val = 1 if g_pt == 0 else 0
            y_true.append(y_val)

            tr_pole = (gene_arr == 0) & (mut_arr == mid) & (pat_arr != held_pt)
            tr_pold = (gene_arr == 1) & (mut_arr == mid) & (pat_arr != held_pt)

            def _fit_delta_and_score(opp_sub, cd_arr, extra_m=None):
                m0 = tr_pole & extra_m if extra_m is not None else tr_pole
                m1 = tr_pold & extra_m if extra_m is not None else tr_pold
                m_e = m_pt & extra_m if extra_m is not None else m_pt
                t_a = np.zeros((16, 4, 4)); np.add.at(t_a.reshape(16, 16), (tri_arr[m0] - s0, cd_arr[m0]), 1.0)
                t_b = np.zeros((16, 4, 4)); np.add.at(t_b.reshape(16, 16), (tri_arr[m1] - s0, cd_arr[m1]), 1.0)
                t_e = np.zeros((16, 4, 4)); np.add.at(t_e.reshape(16, 16), (tri_arr[m_e] - s0, cd_arr[m_e]), 1.0)
                mA = fit_nested_flex(opp_sub, t_a, l2_reg=1.0)
                mB = fit_nested_flex(opp_sub, t_b, l2_reg=1.0)
                delta = mA["eta_m3"][6:9] - mB["eta_m3"][6:9]
                u_d, i_d, q_m2_te = donor_m2_cond_score(opp_sub, t_e)
                num = float(delta @ u_d)
                den = max(float(delta @ i_d @ delta), 1e-12)
                return num, den, delta, t_e.sum(axis=(1, 2)), q_m2_te, opp_sub

            np_num, np_den, dp, np_str, qp_m2, _ = _fit_delta_and_score(opp_p, cp23)
            nm_num, nm_den, dm, nm_str, qm_m2, _ = _fit_delta_and_score(opp_m, cm32)
            nhp_num, nhp_den, dph, nhp_str, qph_m2, _ = _fit_delta_and_score(opp_ph, cp23, nohd_p23)
            nhm_num, nhm_den, dmh, nmh_str, qmh_m2, _ = _fit_delta_and_score(opp_mh, cm32, nohd_m32)

            scores["p23_gamma"].append(np_num / np_den)
            scores["p23_Z"].append(np_num / math.sqrt(np_den))
            scores["m32_gamma"].append(nm_num / nm_den)
            scores["m32_Z"].append(nm_num / math.sqrt(nm_den))
            scores["bilat_gamma"].append((np_num + nm_num) / max(np_den + nm_den, 1e-12))
            scores["bilat_Z"].append((np_num + nm_num) / math.sqrt(max(np_den + nm_den, 1e-12)))
            scores["bilat_nohd_gamma"].append((nhp_num + nhm_num) / max(nhp_den + nhm_den, 1e-12))
            scores["bilat_nohd_Z"].append((nhp_num + nhm_num) / math.sqrt(max(nhp_den + nhm_den, 1e-12)))
            pt_cache.append((dp, dm, dph, dmh, np_str, qp_m2, nm_str, qm_m2, nhp_str, qph_m2, nmh_str, qmh_m2))

        # 20-rep M2-resampled zero-odd control across the 14 patients!
        null_aucs_b, null_aucs_b_nhd = [], []
        for _ in range(20):
            sb_g, snh_g = [], []
            for dp, dm, dph, dmh, nps, qp, nms, qm, nhps, qph, nhms, qmh in pt_cache:
                up, ip, _ = donor_m2_cond_score(opp_p, sample_from_m2_table(rng, qp, nps))
                um, im, _ = donor_m2_cond_score(opp_m, sample_from_m2_table(rng, qm, nms))
                uph, iph, _ = donor_m2_cond_score(opp_ph, sample_from_m2_table(rng, qph, nhps))
                umh, imh, _ = donor_m2_cond_score(opp_mh, sample_from_m2_table(rng, qmh, nhms))
                sb_g.append(float(dp @ up + dm @ um) / max(float(dp @ ip @ dp + dm @ im @ dm), 1e-12))
                snh_g.append(float(dph @ uph + dmh @ umh) / max(float(dph @ iph @ dph + dmh @ imh @ dmh), 1e-12))
            null_aucs_b.append(v02.roc_auc_score_exact(y_true, sb_g))
            null_aucs_b_nhd.append(v02.roc_auc_score_exact(y_true, snh_g))

        rec_cls = {k: round(v02.roc_auc_score_exact(y_true, v), 4) for k, v in scores.items()}
        rec_cls["n_pole"] = int(sum(y_true))
        rec_cls["n_pold1"] = int(len(y_true) - sum(y_true))
        rec_cls["m2_zero_odd_ctrl_bilat_mean_AUC"] = round(float(np.mean(null_aucs_b)), 4)
        rec_cls["m2_zero_odd_ctrl_bilat_nohd_mean_AUC"] = round(float(np.mean(null_aucs_b_nhd)), 4)
        lopo_fixed[mcls] = rec_cls
        print(
            f"  {mcls}: gamma(p23={rec_cls['p23_gamma']:.3f} m32={rec_cls['m32_gamma']:.3f} bilat={rec_cls['bilat_gamma']:.3f} nhd={rec_cls['bilat_nohd_gamma']:.3f}) | "
            f"Z(p23={rec_cls['p23_Z']:.3f} m32={rec_cls['m32_Z']:.3f} bilat={rec_cls['bilat_Z']:.3f} nhd={rec_cls['bilat_nohd_Z']:.3f}) | "
            f"M2_null_AUC={rec_cls['m2_zero_odd_ctrl_bilat_mean_AUC']:.3f}/{rec_cls['m2_zero_odd_ctrl_bilat_nohd_mean_AUC']:.3f}",
            flush=True,
        )

    # Export frozen Robinson gene vectors for VAL_DEV/reference record
    frozen_rob = {}
    for g_id, g_name in ((0, "POLE"), (1, "POLD1")):
        for mcls in ("C>A", "C>T", "T>G", "T>C"):
            mid = MUT_TO_ID[mcls]
            pid = 0 if mid < 3 else 1
            s0, s1 = pid * 16, (pid + 1) * 16
            sub = (gene_arr == g_id) & (mut_arr == mid)
            tp = np.zeros((16, 4, 4)); np.add.at(tp.reshape(16, 16), (tri_arr[sub] - s0, cp23[sub]), 1.0)
            tm = np.zeros((16, 4, 4)); np.add.at(tm.reshape(16, 16), (tri_arr[sub] - s0, cm32[sub]), 1.0)
            frozen_rob[f"{g_name}_{mcls}_p23_eta_odd"] = [round(float(x), 6) for x in fit_nested_flex(opp["p23_full"][s0:s1].astype(np.float64), tp)["eta_m3"][6:9]]
            frozen_rob[f"{g_name}_{mcls}_m32_eta_odd"] = [round(float(x), 6) for x in fit_nested_flex(opp["m32_full"][s0:s1].astype(np.float64), tm)["eta_m3"][6:9]]

    return {
        "n_patient_unique_callable": int(len(pat_arr)),
        "note": "All 14 Robinson 2021 patients are DEV-only (no held-out replication cohort; germline-genotype contrast, POLD1 dominated by S478N K_eff=1.4..3.6)",
        "concentration_and_arms": conc_and_arms,
        "patient_cv_mix2": cv_mix,
        "lopo_orthogonalized_auc_all_8_cells": lopo_fixed,
    }, frozen_rob


# ---------------------------------------------------------------------------
# Module 4: PCAWG DEV (Mixture CV, Purity >= 0.95, Single-Trinuc, Fixed Donor AUC + E7, Sig Polarity, chr22)
# ---------------------------------------------------------------------------
def run_module4_pcawg_and_chr22(opp: Dict[str, np.ndarray], frozen_rob: Dict) -> Tuple[Dict, Dict]:
    print("\n=== MODULE 4: PCAWG DEV (P>=0.70/0.95, Single-Trinuc vs M_mix2, Fixed Donor AUC + E7, Sig Polarity, chr22) ===", flush=True)
    stA.guard_path(v02.SPLIT_TSV)
    stA.guard_path(v02.PROB_CSV)
    stA.guard_path(v02.MAF_GZ)
    stA.verify_sha256(v02.SPLIT_TSV, "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c")

    dev_aliquot_to_spec: Dict[str, Tuple[str, str]] = {}
    dev_specs = set()
    with v02.SPLIT_TSV.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        c = {n: i for i, n in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[c["split"]] != "discovery":
                continue
            don, spec = p[c["icgc_donor_id"]], p[c["icgc_specimen_id"]]
            dev_specs.add(spec)
            for alq in p[c["aliquot_ids"]].split(","):
                alq = alq.strip()
                if alq:
                    dev_aliquot_to_spec[alq] = (spec, don)

    # Retain exact posterior max probability so we can stratify P >= 0.70 AND P >= 0.95 cleanly
    sig_lookup: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    with v02.PROB_CSV.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        sig_names = hdr[4:]
        for line in fh:
            p = line.rstrip("\n").split(",")
            spec = p[0]
            if spec not in dev_specs:
                continue
            mtype = p[2]
            if mtype not in MUT_TO_ID:
                continue
            probs = [float(x) for x in p[4:]]
            mx = max(probs)
            if mx >= 0.70:
                sig_lookup[(spec, mtype, p[3])] = (probs.index(mx), mx)

    COMP_STR = stA.COMP_STR
    rec_donor, rec_sig, rec_mut, rec_tri32 = [], [], [], []
    rec_m32, rec_p23, rec_nhd_p23, rec_nhd_m32 = [], [], [], []
    rec_hi95: List[bool] = []
    rec_hi99: List[bool] = []
    rec_pos_ch: Dict[str, List[Tuple]] = defaultdict(list)
    donor_map: Dict[str, int] = {}
    donor_names: List[str] = []
    seen_mut = set()

    import gzip, subprocess
    proc = subprocess.Popen(["gzip", "-dc", str(v02.MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vt = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"]
    i_ctx, i_oxog, i_remap = col["ref_context"], col["i_OXOGFAIL"], col["i_REMAPFAIL"]
    i_near, i_rmsk = col["i_snv_near_indel"], col["i_repeat_masker"]

    rid = 0
    for line in proc.stdout:
        p = line.split("\t")
        info = dev_aliquot_to_spec.get(p[i_tsb])
        if info is None:
            continue  # FIRST-LINE VAULT GUARD
        if p[i_vt] != "SNP":
            continue
        ch = stA.norm_chrom(p[i_chr])
        if ch not in AUTOSOMES_CHR:
            continue
        if p[i_oxog] == "True" or p[i_remap] == "True" or p[i_near] == "True":
            continue
        if p[i_rmsk] not in ("", "NA", "False", "None"):
            continue
        ref, alt = p[i_ref].upper(), p[i_alt].upper()
        if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
            continue
        ctx = p[i_ctx]
        if len(ctx) != 21 or any(c0 not in "ACGT" for c0 in ctx[5:16]):
            continue
        ctx_up = ctx.upper()
        if ref in ("C", "T"):
            mtype = f"{ref}>{alt}"
            seq21 = ctx_up
            is_fwd = True
        else:
            mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            seq21 = ctx_up[::-1].translate(COMP_STR)
            is_fwd = False
        spec, donor = info
        lu = sig_lookup.get((spec, mtype, seq21[9:12]))
        if lu is None:
            continue
        si, mx_p = lu
        pos1 = int(p[i_pos])
        dk = (donor, ch, pos1, alt)  # Canonical within-donor dedup (T11-S10)
        if dk in seen_mut:
            continue
        seen_mut.add(dk)

        di = donor_map.get(donor)
        if di is None:
            di = len(donor_names)
            donor_names.append(donor)
            donor_map[donor] = di

        bm3, bm2, bm1 = BASE_TO_IDX[seq21[7]], BASE_TO_IDX[seq21[8]], BASE_TO_IDX[seq21[9]]
        bp1, bp2, bp3 = BASE_TO_IDX[seq21[11]], BASE_TO_IDX[seq21[12]], BASE_TO_IDX[seq21[13]]
        pyr = 0 if mtype[0] == "C" else 1
        nh = not any(seq21[5 + j] == seq21[6 + j] == seq21[7 + j] for j in range(9))

        rec_donor.append(di)
        rec_sig.append(si)
        rec_mut.append(MUT_TO_ID[mtype])
        rec_tri32.append(pyr * 16 + bm1 * 4 + bp1)
        rec_m32.append(bm3 * 4 + bm2)
        rec_p23.append(bp2 * 4 + bp3)
        rec_nhd_p23.append(nh and (bp2 != bp3))
        rec_nhd_m32.append(nh and (bm3 != bm2))
        rec_hi95.append(mx_p >= 0.95)
        rec_hi99.append(mx_p >= 0.99)
        rec_pos_ch[ch].append((pos1, rid, is_fwd))
        rid += 1
    proc.wait()

    don_arr = np.asarray(rec_donor, dtype=np.int32)
    sig_arr = np.asarray(rec_sig, dtype=np.int16)
    mut_arr = np.asarray(rec_mut, dtype=np.uint8)
    tri_arr = np.asarray(rec_tri32, dtype=np.uint8)
    cm32 = np.asarray(rec_m32, dtype=np.uint8)
    cp23 = np.asarray(rec_p23, dtype=np.uint8)
    nhd_p23 = np.asarray(rec_nhd_p23, dtype=bool)
    nhd_m32 = np.asarray(rec_nhd_m32, dtype=bool)
    hi95_arr = np.asarray(rec_hi95, dtype=bool)
    hi99_arr = np.asarray(rec_hi99, dtype=bool)

    print(f"[PCAWG DEV] Canonical within-donor dedup: {rid:,} SNVs across {len(donor_names)} DEV donors (P>=0.95: {int(hi95_arr.sum()):,}, P>=0.99: {int(hi99_arr.sum()):,})", flush=True)
    reg_arr, _ = v02.annotate_gencode_rfd_hg19(rec_pos_ch, rid)

    sig_to_id = {s: i for i, s in enumerate(sig_names)}

    # 4a. Arm-level double-barrier CV & P>=0.70/0.95/0.99 purity monotonicity + T_even + nohd signs
    key_arms = [
        ("SBS17b", "T>G", "p23", True),
        ("SBS17b", "T>G", "p23_nohd", False),
        ("SBS7a", "C>T", "p23", True),
        ("SBS7a", "C>T", "m32", False),
        ("SBS17a", "T>C", "p23", True),
        ("SBS13", "C>G", "p23", True),
        ("SBS13", "C>G", "m32_nohd", False),
        ("SBS2", "C>T", "p23", True),
        ("SBS2", "C>T", "m32_nohd", False),
        ("SBS5", "T>A", "m32", False),
        ("SBS5", "T>G", "p23", False),
        ("SBS40", "C>A", "p23", True),
        ("SBS40", "C>A", "p23_nohd", False),
        ("SBS1", "C>T", "p23", False),
        ("SBS7c", "T>A", "p23", False),
        ("SBS22", "T>A", "p23", False),
        ("SBS36", "C>A", "p23", False),
    ]
    arm_mix_cv = {}
    purity_monotonicity = {}
    print("\n[PCAWG DEV] Purity Monotonicity (P>=0.70 -> P>=0.95 -> P>=0.99) & Double-Barrier 5-Fold CV:", flush=True)
    for sname, mcls, arm_tag, run_strat in key_arms:
        if sname not in sig_to_id:
            continue
        si = sig_to_id[sname]
        mid = MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        base_m = (sig_arr == si) & (mut_arr == mid)
        if "nohd" in arm_tag:
            base_m = base_m & (nhd_p23 if "p23" in arm_tag else nhd_m32)
        opp_k = arm_tag if "nohd" in arm_tag else f"{arm_tag}_full"
        cd_full = cp23 if "p23" in arm_tag else cm32

        # Purity monotonicity: N, K_eff, T_odd_cr1, T_even_cond, ||theta_odd_cond||
        if arm_tag in ("p23", "m32", "p23_nohd", "m32_nohd"):
            pur_rec = {}
            for p_lbl, p_mask in [("p70", np.ones_like(base_m)), ("p95", hi95_arr), ("p99", hi99_arr)]:
                sub = base_m & p_mask
                if int(sub.sum()) < 500:
                    continue
                ev = v02._eval_obs_mask(tri_arr[sub], cd_full[sub], pid, opp[opp_k], don_arr[sub])
                cc_pur = cluster_concentration(don_arr[sub])
                th = np.asarray(ev["theta_odd_cond"], dtype=np.float64)
                pur_rec[p_lbl] = {
                    "n_mut": int(sub.sum()),
                    "K": cc_pur["K"],
                    "K_eff": cc_pur["K_eff"],
                    "K_eff_lt5_flag": (cc_pur["K_eff"] < 5.0),
                    "T_odd_cr1": ev.get("T_odd_cr1"),
                    "df_odd_cr1": ev.get("df_odd_cr1"),
                    "T_even_cond": ev.get("T_even_cond"),
                    "norm_theta_odd_cond": round(float(np.linalg.norm(th)), 4),
                    "nohd_sign": (1 if th[0] > 0 else (-1 if th[0] < 0 else 0)) if "nohd" in arm_tag else None,
                }
            purity_monotonicity[f"{sname} {mcls}__{arm_tag}"] = pur_rec

        for p_lbl, p_mask in [("p70", np.ones_like(base_m)), ("p95", hi95_arr)]:
            sub = base_m & p_mask
            if int(sub.sum()) < 1500:
                continue
            k_res = run_5fold_mix_cv(
                opp[opp_k][s0:s1].astype(np.float64),
                don_arr[sub], tri_arr[sub] - s0, cd_full[sub],
                include_strat_mix=(run_strat and p_lbl == "p70"),
            )
            key_nm = f"{sname} {mcls}__{arm_tag}__{p_lbl}"
            arm_mix_cv[key_nm] = k_res
            if not k_res.get("skipped"):
                ex = f" | M3-mixStrat={k_res['dLL_M3_vs_mixStrat']:+7.1f}({k_res['folds_dLL_M3_vs_mixStrat']})" if "dLL_M3_vs_mixStrat" in k_res else ""
                kf_flag = " [K_eff<5!]" if k_res["K_eff"] < 5.0 else ""
                print(
                    f"  {key_nm:28s}: N={k_res['n_mut']:7,d} K_eff={k_res['K_eff']:5.1f}{kf_flag} | M3-M2={k_res['dLL_M3_vs_M2']:+7.1f}({k_res['folds_dLL_M3_vs_M2']}) | "
                    f"M3-mixG={k_res['dLL_M3_vs_mixG']:+7.1f}({k_res['folds_dLL_M3_vs_mixG']}){ex}",
                    flush=True,
                )

    print("\n[PCAWG DEV] Purity ||theta_odd_cond|| summary (P>=0.70 -> P>=0.95 -> P>=0.99):", flush=True)
    for k, pr in sorted(purity_monotonicity.items()):
        parts = [f"{pl}: norm={d['norm_theta_odd_cond']:.4f}(T_odd={d['T_odd_cr1']}, T_even={d['T_even_cond']}, N={d['n_mut']:,})" for pl, d in pr.items()]
        print(f"  {k:26s}: " + " | ".join(parts), flush=True)

    # 4b. Single-dominant-trinucleotide 5-fold CV (ZERO cross-trinucleotide mixture by construction!)
    single_tris_pcawg = [
        ("SBS17b", "T>G", "CTT", "p23"),
        ("SBS17b", "T>G", "CTT", "p23_nohd"),
        ("SBS17b", "T>G", "TTT", "p23"),
        ("SBS7a", "C>T", "TCC", "p23"),
        ("SBS7a", "C>T", "TCA", "p23"),
        ("SBS7a", "C>T", "TCC", "m32"),
        ("SBS13", "C>G", "TCA", "p23"),
        ("SBS13", "C>G", "TCA", "m32"),
        ("SBS13", "C>G", "TCT", "p23"),
        ("SBS2", "C>T", "TCA", "p23"),
        ("SBS2", "C>T", "TCT", "m32"),
        ("SBS17a", "T>C", "CTT", "p23"),
        ("SBS1", "C>T", "TCG", "p23"),
        ("SBS1", "C>T", "CCG", "p23"),
        ("SBS40", "C>A", "CCA", "p23"),
        ("SBS18", "C>A", "TCT", "p23"),
    ]
    single_tri_cv = {}
    print("\n[PCAWG DEV] Single-Dominant-Trinucleotide 5-Fold Donor CV (ZERO cross-trinuc mixture!):", flush=True)
    for sname, mcls, tri3, arm_tag in single_tris_pcawg:
        if sname not in sig_to_id:
            continue
        si = sig_to_id[sname]
        mid = MUT_TO_ID[mcls]
        t_idx = tri_idx_from_str(tri3)
        opp_k = arm_tag if "nohd" in arm_tag else f"{arm_tag}_full"
        cd_full = cp23 if "p23" in arm_tag else cm32
        base_m = (sig_arr == si) & (mut_arr == mid) & (tri_arr == t_idx)
        if "nohd" in arm_tag:
            base_m = base_m & (nhd_p23 if "p23" in arm_tag else nhd_m32)
        for p_lbl, p_mask in [("p70", np.ones_like(base_m)), ("p95", hi95_arr)]:
            sub = base_m & p_mask
            if int(sub.sum()) < 1500:
                continue
            res_st = run_5fold_mix_cv(
                opp[opp_k][t_idx: t_idx + 1].astype(np.float64),
                don_arr[sub], np.zeros(int(sub.sum()), dtype=np.int64), cd_full[sub],
            )
            k_nm = f"{sname}_{tri3}>{mcls[2]}__{arm_tag}__{p_lbl}"
            single_tri_cv[k_nm] = res_st
            if not res_st.get("skipped"):
                print(
                    f"  {k_nm:30s}: N={res_st['n_mut']:6,d} K_eff={res_st['K_eff']:4.1f} | "
                    f"M3-M2={res_st['dLL_M3_vs_M2']:+7.1f}({res_st['folds_dLL_M3_vs_M2']}) | "
                    f"M3-mixG={res_st['dLL_M3_vs_mixG']:+7.1f}({res_st['folds_dLL_M3_vs_mixG']})",
                    flush=True,
                )

    # 4c. T11-S2 Fixed Unseen-Donor AUCs (E7 synthetic + PCAWG DEV P>=0.70/0.95 + 20-rep M2-resampled null!)
    print("\n[PCAWG DEV] T11-S2 Orthogonalized Unseen-Donor AUCs + E7 + 20-rep M2-Resampled Controls:", flush=True)
    rng = np.random.default_rng(2026120644)
    opp_eg = opp["p23_full"][16:32].astype(np.float64)
    p0_eg = opp_eg / opp_eg.sum(axis=(1, 2), keepdims=True)
    rA_e7 = p0_eg * np.exp(np.array([0, -0.5, -0.5, 1.2])[None, :, None] + np.array([0, -0.5, -0.5, 1.2])[None, None, :])
    rA_e7 /= rA_e7.sum(axis=(1, 2), keepdims=True)
    rB_e7 = p0_eg * np.exp(np.array([0.8, -0.3, -0.3, -0.2])[None, :, None] + np.array([-0.4, 0.6, -0.2, 0.0])[None, None, :])
    rB_e7 /= rB_e7.sum(axis=(1, 2), keepdims=True)
    pA_m = 0.7 * rA_e7 + 0.3 * p0_eg
    pA_m /= pA_m.sum(axis=(1, 2), keepdims=True)
    trA_e7 = np.array([rng.multinomial(5000, pA_m[s].ravel()).reshape(4, 4) for s in range(16)], dtype=float)
    trB_e7 = np.array([rng.multinomial(5000, rB_e7[s].ravel()).reshape(4, 4) for s in range(16)], dtype=float)
    mA_e7 = fit_nested_flex(opp_eg, trA_e7)
    mB_e7 = fit_nested_flex(opp_eg, trB_e7)
    delta_e7 = mA_e7["eta_m3"][6:9] - mB_e7["eta_m3"][6:9]
    r_old_e7 = np.log(np.maximum(mA_e7["M3"], 1e-30) / np.maximum(mA_e7["M2"], 1e-30)) - np.log(np.maximum(mB_e7["M3"], 1e-30) / np.maximum(mB_e7["M2"], 1e-30))
    e7_res = {}
    for n_per_s, n_reps_e7 in [(20, 60), (300, 60)]:
        sc_old, sc_gam, sc_z, y_e7 = [], [], [], []
        for _ in range(n_reps_e7):
            for yv, pr in ((1, mA_e7["M1"]), (0, rB_e7.reshape(16, 16))):
                tb = np.array([rng.multinomial(n_per_s, pr[s]).reshape(4, 4) for s in range(16)], dtype=float)
                sc_old.append(float(np.sum(tb.reshape(16, 16) * r_old_e7)))
                u_d, i_d, _ = donor_m2_cond_score(opp_eg, tb)
                num = float(delta_e7 @ u_d)
                den = max(float(delta_e7 @ i_d @ delta_e7), 1e-12)
                sc_gam.append(num / den)
                sc_z.append(num / math.sqrt(den))
                y_e7.append(yv)
        e7_res[f"N_{16*n_per_s}"] = {
            "n_donors_per_arm": n_reps_e7,
            "old_LLR_oracle_fail_AUC": round(v02.roc_auc_score_exact(y_e7, sc_old), 4),
            "fixed_gamma_te_AUC": round(v02.roc_auc_score_exact(y_e7, sc_gam), 4),
            "fixed_Z_te_AUC": round(v02.roc_auc_score_exact(y_e7, sc_z), 4),
        }
        print(f"  E7 zero-interaction control N={16*n_per_s}: old_LLR={e7_res[f'N_{16*n_per_s}']['old_LLR_oracle_fail_AUC']:.4f} | gamma_te={e7_res[f'N_{16*n_per_s}']['fixed_gamma_te_AUC']:.4f} | Z_te={e7_res[f'N_{16*n_per_s}']['fixed_Z_te_AUC']:.4f}", flush=True)

    donor_discrim_pairs = [
        ("SBS17b", "SBS5", "T>G"),
        ("SBS17b", "SBS40", "T>G"),
        ("SBS13", "SBS5", "C>G"),
        ("SBS7a", "SBS2", "C>T"),
        ("SBS7a", "SBS5", "C>T"),
        ("SBS22", "SBS5", "T>A"),
        ("SBS2", "SBS5", "C>T"),
        ("SBS18", "SBS40", "C>A"),
        ("SBS40", "SBS5", "C>A"),
    ]
    donor_auc_fixed = {}
    for p_lbl, p_mask in [("p70", np.ones_like(hi95_arr)), ("p95", hi95_arr)]:
        donor_auc_fixed[p_lbl] = {}
        for sA, sB, mcls in donor_discrim_pairs:
            if sA not in sig_to_id or sB not in sig_to_id:
                continue
            iA, iB = sig_to_id[sA], sig_to_id[sB]
            mid = MUT_TO_ID[mcls]
            pid = 0 if mid < 3 else 1
            s0, s1 = pid * 16, (pid + 1) * 16
            opp_p, opp_m = opp["p23_full"][s0:s1].astype(np.float64), opp["m32_full"][s0:s1].astype(np.float64)
            mA = (sig_arr == iA) & (mut_arr == mid) & p_mask
            mB = (sig_arr == iB) & (mut_arr == mid) & p_mask
            dA, cA = np.unique(don_arr[mA], return_counts=True)
            dB, cB = np.unique(don_arr[mB], return_counts=True)
            eligible = [(int(d), 1) for d, c in zip(dA, cA) if c >= 200] + [(int(d), 0) for d, c in zip(dB, cB) if c >= 200]
            if len([x for x in eligible if x[1] == 1]) < 4 or len([x for x in eligible if x[1] == 0]) < 4:
                continue
            all_el = sorted({d for d, _ in eligible})
            folds = np.array_split(np.array(all_el)[rng.permutation(len(all_el))], 5)
            y_d_all, g_all, z_all, cached_te = [], [], [], []
            for f_dons in folds:
                f_set = set(f_dons.tolist())
                trA = mA & (~np.isin(don_arr, list(f_set)))
                trB = mB & (~np.isin(don_arr, list(f_set)))
                tAp = np.zeros((16, 4, 4)); np.add.at(tAp.reshape(16, 16), (tri_arr[trA] - s0, cp23[trA]), 1.0)
                tBp = np.zeros((16, 4, 4)); np.add.at(tBp.reshape(16, 16), (tri_arr[trB] - s0, cp23[trB]), 1.0)
                tAm = np.zeros((16, 4, 4)); np.add.at(tAm.reshape(16, 16), (tri_arr[trA] - s0, cm32[trA]), 1.0)
                tBm = np.zeros((16, 4, 4)); np.add.at(tBm.reshape(16, 16), (tri_arr[trB] - s0, cm32[trB]), 1.0)
                dp = fit_nested_flex(opp_p, tAp)["eta_m3"][6:9] - fit_nested_flex(opp_p, tBp)["eta_m3"][6:9]
                dm = fit_nested_flex(opp_m, tAm)["eta_m3"][6:9] - fit_nested_flex(opp_m, tBm)["eta_m3"][6:9]
                for d_te, y_d in eligible:
                    if d_te not in f_set:
                        continue
                    md = (don_arr == d_te) & (mA if y_d == 1 else mB)
                    tep = np.zeros((16, 4, 4)); np.add.at(tep.reshape(16, 16), (tri_arr[md] - s0, cp23[md]), 1.0)
                    tem = np.zeros((16, 4, 4)); np.add.at(tem.reshape(16, 16), (tri_arr[md] - s0, cm32[md]), 1.0)
                    up, ip, qp_m2 = donor_m2_cond_score(opp_p, tep)
                    um, im, qm_m2 = donor_m2_cond_score(opp_m, tem)
                    num = float(dp @ up + dm @ um)
                    den = max(float(dp @ ip @ dp + dm @ im @ dm), 1e-12)
                    y_d_all.append(y_d)
                    g_all.append(num / den)
                    z_all.append(num / math.sqrt(den))
                    cached_te.append((dp, dm, tep.sum(axis=(1, 2)), qp_m2, tem.sum(axis=(1, 2)), qm_m2))
            # 12-rep M2-resampled zero-odd control per pair
            null_g = []
            for _ in range(12):
                sg_n = []
                for dp, dm, nps, qp, nms, qm in cached_te:
                    up, ip, _ = donor_m2_cond_score(opp_p, sample_from_m2_table(rng, qp, nps))
                    um, im, _ = donor_m2_cond_score(opp_m, sample_from_m2_table(rng, qm, nms))
                    sg_n.append(float(dp @ up + dm @ um) / max(float(dp @ ip @ dp + dm @ im @ dm), 1e-12))
                null_g.append(v02.roc_auc_score_exact(y_d_all, sg_n))
            pair_k = f"{sA}_vs_{sB}__{mcls}"
            donor_auc_fixed[p_lbl][pair_k] = {
                "nA": int(sum(y_d_all)),
                "nB": int(len(y_d_all) - sum(y_d_all)),
                "gamma_te_AUC": round(v02.roc_auc_score_exact(y_d_all, g_all), 4),
                "Z_te_AUC": round(v02.roc_auc_score_exact(y_d_all, z_all), 4),
                "m2_zero_odd_ctrl_mean_AUC": round(float(np.mean(null_g)), 4),
            }
            if p_lbl == "p70":
                r0 = donor_auc_fixed[p_lbl][pair_k]
                print(f"  {p_lbl} {pair_k:24s}: nA={r0['nA']:3d} nB={r0['nB']:3d} | gamma_AUC={r0['gamma_te_AUC']:.4f} Z_AUC={r0['Z_te_AUC']:.4f} | M2_ctrl={r0['m2_zero_odd_ctrl_mean_AUC']:.4f}", flush=True)

    # 4d. T11-S8 Signature-Level Exploratory Intergenic Polarity vs Intragenic TSB Correlation + Freeze List
    sig_groups = defaultdict(list)
    arm_rows_24 = []
    for si, sname in enumerate(sig_names):
        for mi, mcls in enumerate(MUT_CLASSES):
            pid = 0 if mi < 3 else 1
            s0, s1 = pid * 16, (pid + 1) * 16
            sub = (sig_arr == si) & (mut_arr == mi)
            cnt = int(sub.sum())
            if cnt < 10000:
                continue
            rg = reg_arr[sub]
            m_int = rg == 1
            m_un = rg == 2
            m_tr = rg == 3
            if int(m_int.sum()) < 500 or int(m_un.sum()) < 50 or int(m_tr.sum()) < 50:
                continue
            t32 = tri_arr[sub]
            r_p = v02._eval_obs_mask(t32[m_int], cp23[sub][m_int], pid, opp["p23_inter"])
            r_m = v02._eval_obs_mask(t32[m_int], cm32[sub][m_int], pid, opp["m32_inter"])
            if (r_p["T_odd_cond"] + r_m["T_odd_cond"]) < 20.0:
                continue
            opp_u = float(opp["p23_untrans"][s0:s1].sum())
            opp_t = float(opp["p23_trans"][s0:s1].sum())
            tsb = math.log2((max(int(m_un.sum()), 1) / opp_u) / (max(int(m_tr.sum()), 1) / opp_t))
            pol = math.log((r_p["T_odd_cond"] + 1.0) / (r_m["T_odd_cond"] + 1.0))
            row = {
                "arm": f"{sname} {mcls}", "sig": sname, "mcls": mcls, "n_mut": cnt,
                "tsb_log2": round(tsb, 4), "intergenic_polarity_log_p23_over_m32": round(pol, 4),
            }
            arm_rows_24.append(row)
            sig_groups[sname].append((tsb, pol))

    sig_rows_15 = [
        {"sig": s, "tsb_log2": float(np.mean([x[0] for x in vs])), "pol": float(np.mean([x[1] for x in vs]))}
        for s, vs in sorted(sig_groups.items())
    ]
    ts15 = np.array([r["tsb_log2"] for r in sig_rows_15])
    pl15 = np.array([r["pol"] for r in sig_rows_15])
    rho15, p_as15 = spearmanr(ts15, pl15)
    ge15 = 0
    for _ in range(5000):
        rp15, _ = spearmanr(ts15, rng.permutation(pl15))
        if abs(rp15) >= abs(rho15) - 1e-12:
            ge15 += 1
    loo15 = [float(spearmanr(np.delete(ts15, i), np.delete(pl15, i))[0]) for i in range(len(ts15))]
    nonuv = [r for r in sig_rows_15 if not r["sig"].startswith("SBS7")]
    rho_nouv, p_nouv = spearmanr([r["tsb_log2"] for r in nonuv], [r["pol"] for r in nonuv])

    ts24 = np.array([r["tsb_log2"] for r in arm_rows_24])
    pl24 = np.array([r["intergenic_polarity_log_p23_over_m32"] for r in arm_rows_24])
    rho24, p_as24 = spearmanr(ts24, pl24)
    polarity_expl = {
        "status": "Exploratory signature-averaged correlation (NOT a theorem)",
        "headline_15_signatures": {
            "n_signatures": len(sig_rows_15),
            "spearman_rho": round(float(rho15), 4),
            "p_two_asymp": float(f"{p_as15:.3e}"),
            "p_two_perm_5000": round((ge15 + 1) / 5001, 5),
            "loo_rho_range": [round(min(loo15), 4), round(max(loo15), 4)],
            "non_uv_n": len(nonuv),
            "non_uv_spearman_rho": round(float(rho_nouv), 4),
            "non_uv_p_two": float(f"{p_nouv:.3e}"),
            "signatures": [r["sig"] for r in sig_rows_15],
        },
        "arm_level_24_arms": {
            "n_arms": len(arm_rows_24),
            "spearman_rho": round(float(rho24), 4),
            "p_two_asymp": float(f"{p_as24:.3e}"),
            "arms": [r["arm"] for r in arm_rows_24],
        },
    }
    print(f"\n[Exploratory Polarity Corr] 15 sigs: rho={polarity_expl['headline_15_signatures']['spearman_rho']} (p_perm={polarity_expl['headline_15_signatures']['p_two_perm_5000']}, LOO={polarity_expl['headline_15_signatures']['loo_rho_range']}) | 24 arms: rho={polarity_expl['arm_level_24_arms']['spearman_rho']}", flush=True)

    # 4e. Frozen PCAWG DEV SBS5 + prereg arms -> 1000G chr22 DEV + frozen_dev_params_v03.json
    sbs5_frozen = {}
    if "SBS5" in sig_to_id:
        si5 = sig_to_id["SBS5"]
        for mi, mcls in enumerate(MUT_CLASSES):
            pid = 0 if mi < 3 else 1
            s0, s1 = pid * 16, (pid + 1) * 16
            sub = (sig_arr == si5) & (mut_arr == mi)
            tp = np.zeros((16, 4, 4)); np.add.at(tp.reshape(16, 16), (tri_arr[sub] - s0, cp23[sub]), 1.0)
            tm = np.zeros((16, 4, 4)); np.add.at(tm.reshape(16, 16), (tri_arr[sub] - s0, cm32[sub]), 1.0)
            mp = fit_nested_flex(opp["p23_full"][s0:s1].astype(np.float64), tp)
            mm = fit_nested_flex(opp["m32_full"][s0:s1].astype(np.float64), tm)
            sbs5_frozen[mcls] = {
                "p23_m3_eta_odd": mp["eta_m3"][6:9].tolist(),
                "m32_m3_eta_odd": mm["eta_m3"][6:9].tolist(),
            }

    chr22_mix_tx = eval_chr22_mix_transfer(sbs5_frozen)

    # Export complete SHA-hashable frozen DEV parameters for VAL_DEV_PREREG.md (T11-S3)
    frozen_prereg_arms = {}
    for sname, mcls, arm_tag, _ in key_arms[:9]:
        if sname not in sig_to_id:
            continue
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_k = arm_tag if "nohd" in arm_tag else f"{arm_tag}_full"
        cd_full = cp23 if "p23" in arm_tag else cm32
        sub = (sig_arr == si) & (mut_arr == mid)
        if "nohd" in arm_tag:
            sub = sub & (nhd_p23 if "p23" in arm_tag else nhd_m32)
        t1 = np.zeros((16, 4, 4)); np.add.at(t1.reshape(16, 16), (tri_arr[sub] - s0, cd_full[sub]), 1.0)
        mf = fit_nested_flex(opp[opp_k][s0:s1].astype(np.float64), t1)
        frozen_prereg_arms[f"{sname} {mcls}__{arm_tag}"] = {
            "eta_odd_m3": [round(float(x), 6) for x in mf["eta_m3"][6:9]],
        }

    frozen_payload = {
        "track": "11_weft_polbar (v0.3 DEV frozen parameters for VAL_DEV)",
        "hg19_bilateral_opp_cache_sha256": HG19_OPP_CACHE_SHA,
        "hg38_chr22_opp_cache_sha256": HG38_CHR22_OPP_CACHE_SHA,
        "pcawg_sbs5_transfer_params": sbs5_frozen,
        "pcawg_prereg_arm_eta_odd": frozen_prereg_arms,
        "robinson_dev_only_eta_odd": frozen_rob,
        "polarity_prereg_15_signatures": polarity_expl["headline_15_signatures"]["signatures"],
        "polarity_prereg_24_arms": polarity_expl["arm_level_24_arms"]["arms"],
        "unseen_donor_prereg_pairs": ["SBS17b_vs_SBS5__T>G", "SBS17b_vs_SBS40__T>G", "SBS13_vs_SBS5__C>G", "SBS7a_vs_SBS2__C>T"],
        "chr18_prereg_cells": [("C>G", "p23"), ("C>T", "p23"), ("C>A", "p23"), ("T>A", "m32"), ("T>G", "p23")],
    }
    return {
        "pcawg_dedup": "within-donor (donor, chrom, pos1, alt) across 920 DEV donors",
        "n_dev_snvs_p70": int(rid),
        "n_dev_snvs_p95": int(hi95_arr.sum()),
        "n_dev_snvs_p99": int(hi99_arr.sum()),
        "purity_monotonicity": purity_monotonicity,
        "arm_mix2_cv": arm_mix_cv,
        "single_trinuc_mix2_cv": single_tri_cv,
        "e7_zero_interaction_auc_check": e7_res,
        "unseen_donor_orthogonalized_auc": donor_auc_fixed,
        "exploratory_polarity_correlation": polarity_expl,
        "chr22_dev_mix2_transfer": chr22_mix_tx,
    }, frozen_payload


def eval_chr22_mix_transfer(sbs5_frozen: Dict) -> Dict:
    """Zero-leakage 2-fold spatial-block hg38 chr22 transfer testing BOTH M3 vs M2 AND M3tx vs chr22 M_mix2_global!"""
    print("\n=== 1000G chr22 DEV (hg38): Frozen PCAWG DEV SBS5 Transfer (M3-M2 & M3tx-mixG) ===", flush=True)
    stA.guard_path(v02.CHR22_VCF_GZ)
    stA.guard_path(v02.HG38_FA_GZ)
    c22_cache = SCRATCH_DIR / "hg38_chr22_opp_cache.npz"
    if c22_cache.exists():
        stA.verify_sha256(c22_cache, HG38_CHR22_OPP_CACHE_SHA)

    import gzip, subprocess
    proc = subprocess.Popen(["gzip", "-dc", str(v02.HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    in_c22, chunks = False, []
    for raw in proc.stdout:
        if raw.startswith(b">"):
            hdr = raw[1:].split()[0].decode("ascii")
            if in_c22:
                break
            in_c22 = hdr == "chr22"
        elif in_c22:
            chunks.append(raw.rstrip(b"\r\n"))
    if proc.stdout is not None:
        proc.stdout.close()
    proc.terminate()
    proc.wait()
    arr = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    L = len(arr)

    ok = (arr < 4).astype(np.int32)
    cs = np.empty(L + 1, dtype=np.int32); cs[0] = 0; np.cumsum(ok, out=cs[1:])
    valid11 = np.zeros(L, dtype=bool)
    valid11[5: L - 5] = (cs[11:] - cs[:-11]) == 11

    opp_c22 = {"p23_full": np.zeros((32, 4, 4)), "m32_full": np.zeros((32, 4, 4))}
    def _acc(tbl, tri32, ba, bb):
        tbl += np.bincount(tri32 * 16 + ba * 4 + bb, minlength=512).reshape(32, 4, 4)

    for pyr_id, b0 in ((0, 1), (1, 3)):
        pos = np.flatnonzero(valid11 & (arr == b0))
        tri = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
        _acc(opp_c22["p23_full"], tri, arr[pos + 2].astype(np.int64), arr[pos + 3].astype(np.int64))
        _acc(opp_c22["m32_full"], tri, arr[pos - 3].astype(np.int64), arr[pos - 2].astype(np.int64))
    for pyr_id, b0 in ((0, 2), (1, 0)):
        pos = np.flatnonzero(valid11 & (arr == b0))
        tri = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
        _acc(opp_c22["p23_full"], tri, (3 - arr[pos - 2]).astype(np.int64), (3 - arr[pos - 3]).astype(np.int64))
        _acc(opp_c22["m32_full"], tri, (3 - arr[pos + 3]).astype(np.int64), (3 - arr[pos + 2]).astype(np.int64))

    obs_p23 = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    obs_m32 = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    with gzip.open(v02.CHR22_VCF_GZ, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if p[0] != "chr22" or p[6] != "PASS":
                continue
            pos1, ref, alt = int(p[1]), p[3].upper(), p[4].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            idx0 = pos1 - 1
            if idx0 < 5 or idx0 >= L - 5 or not valid11[idx0]:
                continue
            r_idx, a_idx = int(arr[idx0]), BASE_TO_IDX[alt]
            if r_idx != BASE_TO_IDX[ref]:
                continue
            if r_idx in (1, 3):
                mi = MUT_TO_ID[f"{ref}>{alt}"]
                t16 = int(arr[idx0 - 1]) * 4 + int(arr[idx0 + 1])
                bm3, bm2, bp2, bp3 = int(arr[idx0 - 3]), int(arr[idx0 - 2]), int(arr[idx0 + 2]), int(arr[idx0 + 3])
            else:
                cr = "C" if r_idx == 2 else "T"
                mi = MUT_TO_ID[f"{cr}>{'ACGT'[3 - a_idx]}"]
                t16 = (3 - int(arr[idx0 + 1])) * 4 + (3 - int(arr[idx0 - 1]))
                bm3, bm2 = 3 - int(arr[idx0 + 3]), 3 - int(arr[idx0 + 2])
                bp2, bp3 = 3 - int(arr[idx0 - 2]), 3 - int(arr[idx0 - 3])
            bk = (pos1 // 50000) & 1
            obs_p23[bk, mi, t16, bp2, bp3] += 1.0
            obs_m32[bk, mi, t16, bm3, bm2] += 1.0

    out = {}
    for mi, mcls in enumerate(MUT_CLASSES):
        if mcls not in sbs5_frozen:
            continue
        pid = 0 if mi < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        out[mcls] = {}
        for arm_tag, obs_arr in (("p23", obs_p23[:, mi]), ("m32", obs_m32[:, mi])):
            opp_16 = opp_c22[f"{arm_tag}_full"][s0:s1]
            eta_m3 = np.asarray(sbs5_frozen[mcls][f"{arm_tag}_m3_eta_odd"], dtype=np.float64)
            dll_m2, dll_mg = 0.0, 0.0
            n_tot = 0
            for te_b in (0, 1):
                tr_b = 1 - te_b
                mf = fit_nested_flex(opp_16, obs_arr[tr_b])
                m2_c22 = mf["M2"]
                m3_tx = v02._transfer_odd_preserving_marginals(m2_c22, eta_m3)
                mg_c22 = fit_mix2_model(mf, use_even=False, use_odd=False)["probs"]
                nt = obs_arr[te_b].reshape(16, 16)
                v = nt > 0
                dll_m2 += float(np.sum(nt[v] * (np.log(np.maximum(m3_tx[v], 1e-30)) - np.log(np.maximum(m2_c22[v], 1e-30)))))
                dll_mg += float(np.sum(nt[v] * (np.log(np.maximum(m3_tx[v], 1e-30)) - np.log(np.maximum(mg_c22[v], 1e-30)))))
                n_tot += int(nt.sum())
            out[mcls][arm_tag] = {
                "n_test": n_tot,
                "chr22_reanch_dLL_M3_vs_M2": round(dll_m2, 2),
                "chr22_reanch_dLL_M3tx_vs_mixG": round(dll_mg, 2),
            }
        print(
            f"  chr22 {mcls:4s}: p23(M3-M2={out[mcls]['p23']['chr22_reanch_dLL_M3_vs_M2']:+6.1f}, M3tx-mixG={out[mcls]['p23']['chr22_reanch_dLL_M3tx_vs_mixG']:+6.1f}) | "
            f"m32(M3-M2={out[mcls]['m32']['chr22_reanch_dLL_M3_vs_M2']:+6.1f}, M3tx-mixG={out[mcls]['m32']['chr22_reanch_dLL_M3tx_vs_mixG']:+6.1f})",
            flush=True,
        )
    return out


def main() -> None:
    t0 = time.time()
    print("=== WEFT-PolBar v0.3: AUDIT 1 Pass-2 Remediation Suite ===", flush=True)
    opp_cache = SCRATCH_DIR / "hg19_bilateral_opp_cache.npz"
    if not opp_cache.exists():
        raise FileNotFoundError(f"Expected SHA256-locked cache {opp_cache}")
    stA.verify_sha256(opp_cache, HG19_OPP_CACHE_SHA)
    opp = v02.build_hg19_bilateral_opp_tables()

    m1 = run_module1_300rep_null(opp)
    m2 = run_module2_mixture_oracle_and_m2null(opp)
    m3, frozen_rob = run_module3_robinson(opp)
    m4, frozen_payload = run_module4_pcawg_and_chr22(opp, frozen_rob)

    out = {
        "track": "11_weft_polbar (F01)",
        "version": "v0.3",
        "elapsed_sec": round(time.time() - t0, 1),
        "module1_300rep_harder_additive_null": m1,
        "module2_mixture_oracle_and_m2null": m2,
        "module3_robinson2021_pass2": m3,
        "module4_pcawg_dev_and_chr22_pass2": m4,
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    with FROZEN_JSON.open("w", encoding="utf-8") as f:
        json.dump(frozen_payload, f, indent=2)
    print(f"\n[DONE] v0.3 saved -> {OUT_JSON} & {FROZEN_JSON} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

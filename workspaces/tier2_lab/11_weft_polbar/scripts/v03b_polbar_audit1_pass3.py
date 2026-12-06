#!/usr/bin/env python3
"""WEFT-PolBar (Track 11 / F01) v0.3b: AUDIT 1 Pass-3 Remediation Suite (STRICT DEV-ONLY).

Addresses every remaining [BLOCKING] and [WORDING] steer from AUDIT_LOG.md (Track 11, Pass 2):
  - T11-S12 (Blocking):
      1. Exact converged L-BFGS-B profiled optimization (tol=1e-12 IPF + analytical envelope gradient)
         for M2/M3 (fit_nested_flex) and donor_m2_cond_score, asserting train LL_nobs(M3) >= LL_nobs(mixG) - 1e-3
         on EVERY single fit across the entire pipeline.
      2. Complete 14-scenario E6 + E11 + fixed-E12 + PURE_M3 donor-clustered 5-fold CV oracle panel
         (40 donors x 5,000 SNVs, 6 reps/scenario) plus E15 purity-scaling oracle showing H1b purity
         retention separates genuine RC-odd from both additive AND (additive+RC-even) mixture mirages.
      3. Withdraws malformed E12 nohd counts and repairs via direct sampling from opp["p23_nohd"].
      4. Stops framing M3 - mixG as a mixture discriminator; frames it honestly as deviation from
         a global two-component rank-one-mixture form, elevating H1b purity stratification instead.
  - T11-S13 & T11-S14 (Blocking PREREG + Purity Calibration):
      - Paired matched-donor (D_95) purity retention using frozen DEV unit direction u_ref (unbiased at small N)
        with paired donor-level bootstrap 95% CIs (B=1,000).
      - Zero-parameter frozen-DEV eta_odd transfer CV helper & exports ALL bilateral directions
        needed for VAL_DEV (including missing SBS40 T>G for H2).
      - Reports ALL 14+ purity arms, ALL 9 PCAWG unseen-donor pairs, ALL mixStrat arms, & NO P>=0.99 monotonicity.
  - T11-S15 (Wording):
      - Headlines gamma_te ONLY (Z_te marked descriptive_burden_confounded_Z_te_AUC and removed from pass rules).
      - Expanded 240-donor/arm E13 adversarial zero-odd null (N=200..20,000) & E14 burden-contrast (20k vs 300) check.
  - T11-S17 (Wording/Fixes):
      - Fixes impossible POLD1 T>C TCT m32 trinucleotide to CTT & TTT.
      - Loads & asserts opp_p23_full from SHA256-locked hg38_chr22_opp_cache.npz in eval_chr22_mix_transfer.
      - Computes & records exact-expectation ||u_ex|| at theta_even = [1.2, -0.7, 0.4, 0.3, -0.3, 0.2].

Writes:
  workspaces/tier2_lab/11_weft_polbar/results/v03b_polbar_audit1_pass3.json
  workspaces/tier2_lab/11_weft_polbar/results/frozen_dev_params_v03b.json
"""
from __future__ import annotations

import gzip
import json
import math
import os
import subprocess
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
from scipy.stats import spearmanr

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
BASE_TO_IDX = stA.BASE_TO_IDX
LUT_UPPER = stA.LUT_UPPER

OUT_JSON = RESULTS_DIR / "v03b_polbar_audit1_pass3.json"
FROZEN_JSON = RESULTS_DIR / "frozen_dev_params_v03b.json"

# Global nestedness tracker across every (M3, mixG) fit in the pipeline (T11-S12)
NESTEDNESS_AUDIT = {
    "n_checks": 0,
    "min_train_nobs_dLL_M3_vs_mixG": float("inf"),
    "min_train_raw_dLL_M3_vs_mixG": float("inf"),
    "failures": 0,
}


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
    pyr = 0 if tri3[1] == "C" else 1
    return pyr * 16 + BASE_TO_IDX[tri3[0]] * 4 + BASE_TO_IDX[tri3[2]]


def vec_cos(u: np.ndarray, v: np.ndarray) -> float:
    nu = float(np.linalg.norm(u))
    nv = float(np.linalg.norm(v))
    if nu < 1e-12 or nv < 1e-12:
        return 0.0
    return float(np.dot(u, v) / (nu * nv))


# ---------------------------------------------------------------------------
# Converged Exact Profiled IPF + L-BFGS-B for M0 < M1 < M2 < M3 & Mix2 (T11-S12 E10)
# ---------------------------------------------------------------------------
def ipf_profile_exact(
    p0_a: np.ndarray,
    rt_a: np.ndarray,
    ct_a: np.ndarray,
    n_s_a: np.ndarray,
    w_a: np.ndarray,
    tol: float = 1e-12,
    max_iter: int = 160,
) -> np.ndarray:
    """Vectorized IPF over active strata (A, 4, 4) converging relative row/col error below tol.
    Returns normalized q_a of shape (A, 16).
    """
    A = p0_a.shape[0]
    if A == 0:
        return np.zeros((0, 16), dtype=np.float64)
    mu = p0_a * w_a  # (A, 4, 4)
    rt3 = rt_a[:, :, None]
    ct3 = ct_a[:, None, :]
    denom = np.maximum(n_s_a[:, None], 1.0)
    for it in range(max_iter):
        sr = mu.sum(axis=2, keepdims=True)
        mu *= np.divide(rt3, sr, out=np.zeros_like(mu), where=sr > 0)
        sc = mu.sum(axis=1, keepdims=True)
        mu *= np.divide(ct3, sc, out=np.zeros_like(mu), where=sc > 0)
        if (it & 3) == 3 or it == max_iter - 1:
            err_r = float(np.max(np.abs(mu.sum(axis=2) - rt_a) / denom))
            if err_r < tol:
                err_c = float(np.max(np.abs(mu.sum(axis=1) - ct_a) / denom))
                if err_c < tol:
                    break
    tot = np.maximum(mu.sum(axis=(1, 2), keepdims=True), 1e-30)
    return (mu / tot).reshape(A, 16)


def eval_probs_ll(probs: np.ndarray, t1_test_S: np.ndarray) -> float:
    nt = t1_test_S.reshape(probs.shape).astype(np.float64)
    v = nt > 0
    return float(np.sum(nt[v] * np.log(np.maximum(probs[v], 1e-30))))


def fit_nested_flex(opp_S: np.ndarray, t1_S: np.ndarray, l2_reg: float = 0.02) -> Dict[str, np.ndarray]:
    """Exact stratified exponential family M0 < M1 < M2 < M3 solved to tol=1e-12 via L-BFGS-B + envelope theorem."""
    S = opp_S.shape[0]
    p0_arr = np.zeros((S, 16), dtype=np.float64)
    raw_S = t1_S.reshape(S, 16).astype(np.float64)
    n_obs = np.zeros((S, 16), dtype=np.float64)
    for s in range(S):
        n0 = opp_S[s].reshape(16).astype(np.float64)
        s0 = float(n0.sum())
        if s0 > 0:
            p0_arr[s] = n0 / s0
        n_obs[s] = raw_S[s] + 1.0 * p0_arr[s]
    n_s = n_obs.sum(axis=1)
    active_s = np.flatnonzero((p0_arr.sum(axis=1) > 0) & (n_s > 0))
    r_targ = n_obs.reshape(S, 4, 4).sum(axis=2)
    c_targ = n_obs.reshape(S, 4, 4).sum(axis=1)

    p0_3d = p0_arr.reshape(S, 4, 4)
    p0_a = p0_3d[active_s]
    rt_a = r_targ[active_s]
    ct_a = c_targ[active_s]
    ns_a = n_s[active_s]
    na_16 = n_obs[active_s]
    pos_a = na_16 > 0

    def _q_from_logit(add_logit: np.ndarray) -> np.ndarray:
        q_out = np.zeros((S, 16), dtype=np.float64)
        if len(active_s) == 0:
            return q_out
        w_s = np.exp(add_logit - np.max(add_logit)).reshape(1, 4, 4)
        w_a = np.broadcast_to(w_s, p0_a.shape).copy()
        q_out[active_s] = ipf_profile_exact(p0_a, rt_a, ct_a, ns_a, w_a, tol=1e-12, max_iter=160)
        return q_out

    p_m1 = _q_from_logit(np.zeros(16, dtype=np.float64))

    def _fit_sub(X: np.ndarray, init_eta: Optional[np.ndarray] = None) -> Tuple[np.ndarray, np.ndarray]:
        d = X.shape[1]
        if len(active_s) == 0:
            return p_m1.copy(), np.zeros(d, dtype=np.float64)
        x0 = np.zeros(d, dtype=np.float64) if init_eta is None else init_eta.copy()

        def _nll_and_grad(eta: np.ndarray) -> Tuple[float, np.ndarray]:
            add_log = X @ eta
            w_s = np.exp(add_log - np.max(add_log)).reshape(1, 4, 4)
            w_a = np.broadcast_to(w_s, p0_a.shape).copy()
            q_a = ipf_profile_exact(p0_a, rt_a, ct_a, ns_a, w_a, tol=1e-12, max_iter=160)
            ll = float(np.sum(na_16[pos_a] * np.log(np.maximum(q_a[pos_a], 1e-30))))
            nll = -ll + 0.5 * l2_reg * float(np.dot(eta, eta))
            diff_sum = (na_16 - ns_a[:, None] * q_a).sum(axis=0)
            grad = -(X.T @ diff_sum) + l2_reg * eta
            return nll, grad

        res = minimize(
            _nll_and_grad,
            x0,
            method="L-BFGS-B",
            jac=True,
            bounds=[(-8.0, 8.0)] * d,
            options={"ftol": 1e-13, "gtol": 1e-8, "maxiter": 90},
        )
        eta_hat = res.x.astype(np.float64)
        q_hat = _q_from_logit(X @ eta_hat)
        return q_hat, eta_hat

    p_m2, eta_m2 = _fit_sub(X_EVEN)
    p_m3, eta_m3 = _fit_sub(X_FULL, init_eta=np.concatenate([eta_m2, np.zeros(3, dtype=np.float64)]))

    ll_m2_tr = eval_probs_ll(p_m2, n_obs)
    ll_m3_tr = eval_probs_ll(p_m3, n_obs)
    if ll_m3_tr < ll_m2_tr - 1e-4:
        raise AssertionError(f"M3 under-converged below M2: {ll_m3_tr:.6f} < {ll_m2_tr:.6f}")

    return {
        "M0": p0_arr, "M1": p_m1, "M2": p_m2, "M3": p_m3,
        "eta_m2": eta_m2, "eta_m3": eta_m3,
        "p0_3d": p0_3d, "raw_3d": t1_S.reshape(S, 4, 4).astype(np.float64),
        "n_obs_3d": n_obs.reshape(S, 4, 4),
        "r_targ": r_targ, "c_targ": c_targ, "n_s": n_s, "active_s": active_s,
    }


def fit_mix2_model(
    base_mods: Dict[str, np.ndarray],
    use_even: bool = False,
    use_odd: bool = False,
    per_stratum_pi: bool = False,
    l2_eta: float = 0.02,
    l2_mix: float = 0.5,
    init_even_from_mix: Optional[np.ndarray] = None,
) -> Dict[str, object]:
    """Fit M_mix2_global (use_even=False) or per-stratum M_mix2_strat (per_stratum_pi=True)."""
    p0_3d = base_mods["p0_3d"]
    n_obs_3d = base_mods["n_obs_3d"]
    r_targ = base_mods["r_targ"]
    c_targ = base_mods["c_targ"]
    n_s = base_mods["n_s"]
    active_s = base_mods["active_s"]
    S = p0_3d.shape[0]
    p_m1_3d = base_mods["M1"].reshape(S, 4, 4)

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
    na_16 = n_obs_3d[active_s].reshape(len(active_s), 16)
    rt_a = r_targ[active_s]
    ct_a = c_targ[active_s]
    ns_a = n_s[active_s]
    pos_mask = na_16 > 0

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
        q_a = ipf_profile_exact(p0_a, rt_a, ct_a, ns_a, w_a, tol=1e-9, max_iter=36)
        ll = float(np.sum(na_16[pos_mask] * np.log(np.maximum(q_a[pos_mask], 1e-30))))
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
        elif per_stratum_pi and len(init_even_from_mix) == 1 + 6 + d_even:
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

    maxit = 55 if per_stratum_pi else 75
    best_res = None
    for x0 in starts:
        r = minimize(_loss, x0, method="L-BFGS-B", bounds=bounds, options={"maxiter": maxit, "ftol": 1e-8})
        if best_res is None or r.fun < best_res.fun:
            best_res = r

    lpi, du, dv, eta_e, eta_o = _unpack(best_res.x)
    q = np.zeros((S, 16), dtype=np.float64)
    if len(active_s) > 0:
        w_a = _w_active(lpi, du, dv, eta_e, eta_o)
        q[active_s] = ipf_profile_exact(p0_a, rt_a, ct_a, ns_a, w_a, tol=1e-12, max_iter=160)
    return {
        "probs": q,
        "x": best_res.x,
        "loss": float(best_res.fun),
        "eta_odd": eta_o.copy() if use_odd else np.zeros(3, dtype=np.float64),
    }


def assert_m3_mixg_nested(mods: Dict[str, np.ndarray], mg_probs: np.ndarray, label: str = "") -> float:
    """Hard algebraic nestedness invariant (T11-S12): M_mix2_global subset of M3 => train LL_nobs(M3) >= LL_nobs(mixG)."""
    dll_nobs = eval_probs_ll(mods["M3"], mods["n_obs_3d"]) - eval_probs_ll(mg_probs, mods["n_obs_3d"])
    dll_raw = eval_probs_ll(mods["M3"], mods["raw_3d"]) - eval_probs_ll(mg_probs, mods["raw_3d"])
    NESTEDNESS_AUDIT["n_checks"] += 1
    NESTEDNESS_AUDIT["min_train_nobs_dLL_M3_vs_mixG"] = min(NESTEDNESS_AUDIT["min_train_nobs_dLL_M3_vs_mixG"], dll_nobs)
    NESTEDNESS_AUDIT["min_train_raw_dLL_M3_vs_mixG"] = min(NESTEDNESS_AUDIT["min_train_raw_dLL_M3_vs_mixG"], dll_raw)
    if dll_nobs < -1e-3:
        NESTEDNESS_AUDIT["failures"] += 1
        raise AssertionError(f"Nestedness violation ({label}): train LL_nobs(M3)-LL_nobs(mixG) = {dll_nobs:.6f} < -1e-3")
    return dll_nobs


def _fold_pass_req(n_folds_eff: int) -> int:
    return int(math.ceil(0.8 * n_folds_eff)) if n_folds_eff >= 3 else 999


def run_5fold_mix_cv(
    opp_S: np.ndarray,
    cluster_ids: np.ndarray,
    tri_idx_S: np.ndarray,
    code16: np.ndarray,
    n_folds: int = 5,
    include_strat_mix: bool = False,
    frozen_eta_odd: Optional[np.ndarray] = None,
    seed: int = 20261206,
    label: str = "",
) -> Dict:
    """Held-out cluster CV comparing M3 vs M2, descriptive M3 vs M_mix2_global (+ optional frozen_DEV eta_odd transfer)."""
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
    min_tr_dll = float("inf")
    for f_i, f_cl in enumerate(folds):
        te_m = np.isin(cluster_ids, f_cl)
        tr_m = ~te_m
        t1_tr = np.zeros((S, 4, 4), dtype=np.float64)
        np.add.at(t1_tr.reshape(S, 16), (tri_idx_S[tr_m], code16[tr_m]), 1.0)
        t1_te = np.zeros((S, 4, 4), dtype=np.float64)
        np.add.at(t1_te.reshape(S, 16), (tri_idx_S[te_m], code16[te_m]), 1.0)

        mods = fit_nested_flex(opp_S, t1_tr, l2_reg=0.02)
        mg = fit_mix2_model(mods, use_even=False, use_odd=False, per_stratum_pi=False)
        d_tr = assert_m3_mixg_nested(mods, mg["probs"], label=f"{label}_fold{f_i}")
        min_tr_dll = min(min_tr_dll, d_tr)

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
        if frozen_eta_odd is not None:
            m3_tx = v02._transfer_odd_preserving_marginals(mods["M2"], frozen_eta_odd)
            diffs["dLL_frozen_tx_M3_vs_M2"] = eval_probs_ll(m3_tx, t1_te) - ll_m2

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
        "req_pos_folds": _fold_pass_req(int(n_folds)),
        "min_fold_train_nobs_dLL_M3_vs_mixG": round(float(min_tr_dll), 5),
    }
    for k, v in sums.items():
        out[k] = round(v, 2)
        out[f"pos_{k}"] = int(pos_folds[k])
        out[f"folds_{k}"] = f"{pos_folds[k]}/{n_folds}"
    return out


# ---------------------------------------------------------------------------
# Exact Test-Donor Marginal + RC-Even Orthogonalized Score (gamma_te ONLY headline)
# ---------------------------------------------------------------------------
def donor_m2_cond_score(opp_16: np.ndarray, t_te_16: np.ndarray, l2_reg: float = 0.05) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit M2 strictly to test donor's UNSMOOTHED row/col marginals via exact L-BFGS-B + tol=1e-12 IPF,
    returning (U_cond_m2 (3,), I_cond_m2 (3,3), q_m2_te (16,16)). ZERO pseudocount leakage.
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

    p0_a = p0[act]
    rt_a = rt[act]
    ct_a = ct[act]
    ns_a = n_s[act]
    na_16 = n_obs[act].reshape(len(act), 16)
    pos_a = na_16 > 0

    def _q_even(eta: np.ndarray) -> np.ndarray:
        q = np.zeros((S, 16), dtype=np.float64)
        if len(act) == 0:
            return q
        add_log = X_EVEN @ eta
        w_s = np.exp(add_log - np.max(add_log)).reshape(1, 4, 4)
        w_a = np.broadcast_to(w_s, p0_a.shape).copy()
        q[act] = ipf_profile_exact(p0_a, rt_a, ct_a, ns_a, w_a, tol=1e-12, max_iter=160)
        return q

    if len(act) > 0:
        def _nll_and_grad(eta: np.ndarray) -> Tuple[float, np.ndarray]:
            add_log = X_EVEN @ eta
            w_s = np.exp(add_log - np.max(add_log)).reshape(1, 4, 4)
            w_a = np.broadcast_to(w_s, p0_a.shape).copy()
            q_a = ipf_profile_exact(p0_a, rt_a, ct_a, ns_a, w_a, tol=1e-12, max_iter=160)
            ll = float(np.sum(na_16[pos_a] * np.log(np.maximum(q_a[pos_a], 1e-30))))
            nll = -ll + 0.5 * l2_reg * float(np.dot(eta, eta))
            diff_sum = (na_16 - ns_a[:, None] * q_a).sum(axis=0)
            grad = -(X_EVEN.T @ diff_sum) + l2_reg * eta
            return nll, grad

        res = minimize(
            _nll_and_grad,
            np.zeros(6, dtype=np.float64),
            method="L-BFGS-B",
            jac=True,
            bounds=[(-8.0, 8.0)] * 6,
            options={"ftol": 1e-13, "gtol": 1e-8, "maxiter": 80},
        )
        eta_hat = res.x.astype(np.float64)
    else:
        eta_hat = np.zeros(6, dtype=np.float64)

    q_prof = _q_even(eta_hat)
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


def stratified_donor_bootstrap_auc(
    y_true: List[int],
    scores: List[float],
    n_boot: int = 2000,
    seed: int = 2026120699,
) -> Tuple[float, float, float]:
    """Stratified donor-level percentile bootstrap 95% CI (resampling positives & negatives separately)."""
    pos = np.asarray([s for y, s in zip(y_true, scores) if y == 1], dtype=np.float64)
    neg = np.asarray([s for y, s in zip(y_true, scores) if y == 0], dtype=np.float64)
    auc_pt = v02.roc_auc_score_exact(y_true, scores)
    if len(pos) < 2 or len(neg) < 2:
        return round(auc_pt, 4), 0.0, 1.0
    rng = np.random.default_rng(seed)
    np_p, np_n = len(pos), len(neg)
    aucs = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        sp = pos[rng.integers(0, np_p, size=np_p)]
        sn = neg[rng.integers(0, np_n, size=np_n)]
        diff = sp[:, None] - sn[None, :]
        aucs[b] = (np.sum(diff > 0.0) + 0.5 * np.sum(diff == 0.0)) / float(np_p * np_n)
    lo, hi = np.quantile(aucs, [0.025, 0.975])
    return round(auc_pt, 4), round(float(lo), 4), round(float(hi), 4)


def paired_donor_bootstrap_purity(
    opp_16: np.ndarray,
    c70_d: np.ndarray,
    c95_d: np.ndarray,
    u_ref: np.ndarray,
    n_boot: int = 1000,
    seed: int = 2026120688,
) -> Dict:
    """Matched-donor purity retention & unbiased frozen-direction projection with paired donor bootstrap CI."""
    t70 = c70_d.sum(axis=0)
    t95 = c95_d.sum(axis=0)
    th70, _ = v02._fast_theta_odd_cond(opp_16, t70)
    th95, _ = v02._fast_theta_odd_cond(opp_16, t95)
    a70 = float(u_ref @ th70)
    a95 = float(u_ref @ th95)
    nrm70 = float(np.linalg.norm(th70))
    nrm95 = float(np.linalg.norm(th95))
    r_proj = a95 / a70 if abs(a70) > 1e-12 else 0.0
    r_nrm = nrm95 / nrm70 if nrm70 > 1e-12 else 0.0

    M = c70_d.shape[0]
    a95_b, r_b = [], []
    if M >= 2:
        rng = np.random.default_rng(seed)
        for _ in range(n_boot):
            idx = rng.integers(0, M, size=M)
            b70 = c70_d[idx].sum(axis=0)
            b95 = c95_d[idx].sum(axis=0)
            th70_b, _ = v02._fast_theta_odd_cond(opp_16, b70)
            th95_b, _ = v02._fast_theta_odd_cond(opp_16, b95)
            p70_b = float(u_ref @ th70_b)
            p95_b = float(u_ref @ th95_b)
            a95_b.append(p95_b)
            if abs(p70_b) > 1e-9:
                r_b.append(p95_b / p70_b)
    a95_ci = [round(float(x), 4) for x in np.quantile(a95_b, [0.025, 0.975])] if a95_b else [round(a95, 4), round(a95, 4)]
    r_ci = [round(float(x), 4) for x in np.quantile(r_b, [0.025, 0.975])] if r_b else [round(r_proj, 4), round(r_proj, 4)]
    return {
        "n_matched_donors": int(M),
        "n_mut_p70_matched": int(t70.sum()),
        "n_mut_p95_matched": int(t95.sum()),
        "alpha_proj_p70_matched": round(a70, 5),
        "alpha_proj_p95_matched": round(a95, 5),
        "alpha_proj_p95_ci95": a95_ci,
        "R_proj_matched": round(r_proj, 4),
        "R_proj_matched_ci95": r_ci,
        "norm_theta_p70_matched": round(nrm70, 4),
        "norm_theta_p95_matched": round(nrm95, 4),
        "norm_ratio_matched": round(r_nrm, 4),
    }


# ---------------------------------------------------------------------------
# Module 1: 300-Rep Harder Additive Nulls (T11-S9 / E2 & E3)
# ---------------------------------------------------------------------------
def run_module1_300rep_null(opp: Dict[str, np.ndarray]) -> Dict:
    print("\n=== MODULE 1 (T11-S9): 300-Rep Harder Additive Main-Effect Null ===", flush=True)
    rng = np.random.default_rng(2026120611)
    n_reps, n_mut = 300, 50000
    out = {}
    for label, opp_key in [("p23_full", "p23_full"), ("p23_nohd", "p23_nohd")]:
        opp_16 = opp[opp_key][16:32].astype(np.float64)
        s_sums = opp_16.sum(axis=(1, 2))
        act_mask = s_sums > 0
        tri_probs = act_mask.astype(np.float64)
        tri_probs /= tri_probs.sum()
        p0 = opp_16 / np.maximum(s_sums[:, None, None], 1.0)
        rej05 = rej01 = 0
        dfs, t_vals = set(), []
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
            "n_reps": n_reps, "n_mut_per_rep": n_mut, "dfs_observed": sorted(dfs),
            "rej_05_count": rej05, "rej_05_rate": round(rej05 / n_reps, 4), "rej_05_wilson95": list(wilson_ci(rej05, n_reps)),
            "rej_01_count": rej01, "rej_01_rate": round(rej01 / n_reps, 4), "rej_01_wilson95": list(wilson_ci(rej01, n_reps)),
            "mean_T_odd": round(float(np.mean(t_vals)), 3),
        }
        print(f"  {label:10s}: df={sorted(dfs)} | a=0.05: {out[label]['rej_05_rate']:.4f} {out[label]['rej_05_wilson95']} | a=0.01: {out[label]['rej_01_rate']:.4f}", flush=True)
    return out


# ---------------------------------------------------------------------------
# Module 2: Converged E6 + E11 + Fixed E12 + PURE_M3 + E15 Purity Scaling (T11-S12)
# ---------------------------------------------------------------------------
def _simulate_donor_counts(rng: np.random.Generator, p_S: np.ndarray, n_donors: int = 40, mut_per_donor: int = 5000):
    S = p_S.shape[0]
    tri_w = np.ones(S, dtype=np.float64) / S
    cl_l, tr_l, cd_l = [], [], []
    obs_tot = np.zeros((S, 4, 4), dtype=np.float64)
    for d in range(n_donors):
        tc = rng.multinomial(mut_per_donor, tri_w)
        for s in range(S):
            if tc[s] <= 0:
                continue
            cnt = rng.multinomial(int(tc[s]), p_S[s].ravel())
            obs_tot[s] += cnt.reshape(4, 4)
            nz = np.flatnonzero(cnt)
            for c16 in nz:
                k = int(cnt[c16])
                cl_l.extend([d] * k)
                tr_l.extend([s] * k)
                cd_l.extend([int(c16)] * k)
    return obs_tot, np.asarray(cl_l, dtype=np.int32), np.asarray(tr_l, dtype=np.int64), np.asarray(cd_l, dtype=np.int64)


def run_module2_oracle_panel(opp: Dict[str, np.ndarray]) -> Dict:
    print("\n=== MODULE 2 (T11-S12): Complete E6 + E11 + Fixed E12 + PURE_M3 Donor-CV Oracle Panel + E15 Purity ===", flush=True)
    opp_full = opp["p23_full"][16:32].astype(np.float64)
    opp_nohd = opp["p23_nohd"][16:32].astype(np.float64)
    p0_full = opp_full / opp_full.sum(axis=(1, 2), keepdims=True)
    p0_nohd = np.divide(opp_nohd, opp_nohd.sum(axis=(1, 2), keepdims=True), out=np.zeros_like(opp_nohd), where=opp_nohd.sum(axis=(1, 2), keepdims=True) > 0)

    ev_w = np.exp((X_EVEN @ np.array([0.35, -0.25, 0.20, 0.25, -0.20, 0.15]))[None, :]).reshape(1, 4, 4)
    od_w = np.exp((X_ODD @ np.array([0.25, -0.20, 0.15]))[None, :]).reshape(1, 4, 4)
    log_rA = np.array([0.0, -0.5, -0.5, 1.2], dtype=np.float64)
    log_cSame = np.array([0.0, -0.5, -0.5, 1.2], dtype=np.float64)
    log_cDiff = np.array([0.0, -0.5, 1.2, -0.5], dtype=np.float64)
    log_r2 = np.array([-0.6, 0.7, 0.1, -0.2], dtype=np.float64)
    log_c2 = np.array([0.5, -0.4, -0.3, 0.2], dtype=np.float64)
    log_r3 = np.array([0.4, -0.2, -0.7, 0.5], dtype=np.float64)
    log_c3 = np.array([-0.3, 0.6, 0.2, -0.5], dtype=np.float64)

    def _norm(arr):
        s = arr.sum(axis=(1, 2), keepdims=True)
        return np.divide(arr, s, out=np.zeros_like(arr), where=s > 0)

    comp_same = _norm(p0_full * np.exp(log_rA[None, :, None] + log_cSame[None, None, :]))
    comp_diff = _norm(p0_full * np.exp(log_rA[None, :, None] + log_cDiff[None, None, :]))
    comp_add_ev = _norm(p0_full * np.exp(log_rA[None, :, None] + log_cDiff[None, None, :]) * ev_w)
    comp_2 = _norm(p0_full * np.exp(log_r2[None, :, None] + log_c2[None, None, :]))
    comp_3 = _norm(p0_full * np.exp(log_r3[None, :, None] + log_c3[None, None, :]))
    comp_diff_nohd = _norm(opp_nohd * np.exp(log_rA[None, :, None] + log_cDiff[None, None, :]))

    rng_s = np.random.default_rng(2026120677)
    r_strat = rng_s.normal(0.0, 0.45, size=(16, 4))
    c_strat = rng_s.normal(0.0, 0.45, size=(16, 4))
    comp_stratA = _norm(p0_full * np.exp(r_strat[:, :, None] + c_strat[:, None, :]))

    ctt_idx = tri_idx_from_str("CTT") - 16
    opp_ctt = opp_full[ctt_idx: ctt_idx + 1]
    p0_ctt = p0_full[ctt_idx: ctt_idx + 1]
    comp_ctt_ev = _norm(p0_ctt * np.exp(log_rA[None, :, None] + log_cDiff[None, None, :]) * ev_w)
    comp_ctt_2 = _norm(p0_ctt * np.exp(log_r2[None, :, None] + log_c2[None, None, :]))
    comp_ctt_3 = _norm(p0_ctt * np.exp(log_r3[None, :, None] + log_c3[None, None, :]))

    scenarios = [
        ("ctrl_single_additive", opp_full, comp_diff, True),
        ("ctrl_single_add_plus_rceven", opp_full, comp_add_ev, True),
        ("E6_70pct_same_T", opp_full, _norm(0.70 * comp_same + 0.30 * p0_full), True),
        ("E6_50pct_same_T", opp_full, _norm(0.50 * comp_same + 0.50 * p0_full), True),
        ("E6_70pct_diff_G", opp_full, _norm(0.70 * comp_diff + 0.30 * p0_full), True),
        ("E6_70pct_diff_G_nohd_fixed", opp_nohd, _norm(0.70 * comp_diff_nohd + 0.30 * p0_nohd), False),
        ("E11_70pct_add_rceven_plus_flat", opp_full, _norm(0.70 * comp_add_ev + 0.30 * p0_full), True),
        ("E11_90pct_add_rceven_plus_flat", opp_full, _norm(0.90 * comp_add_ev + 0.10 * p0_full), True),
        ("E11_95pct_add_rceven_plus_flat", opp_full, _norm(0.95 * comp_add_ev + 0.05 * p0_full), True),
        ("E11_three_additive_60_25_15", opp_full, _norm(0.60 * comp_diff + 0.25 * comp_2 + 0.15 * comp_3), True),
        ("E11_two_add_stratum_margins_70_30", opp_full, _norm(0.70 * comp_stratA + 0.30 * p0_full), True),
        ("E11_single_tri_CTT_70pct_rceven", opp_ctt, _norm(0.70 * comp_ctt_ev + 0.30 * p0_ctt), False),
        ("E11_single_tri_CTT_three_add", opp_ctt, _norm(0.60 * comp_ctt_ev + 0.25 * comp_ctt_2 + 0.15 * comp_ctt_3), False),
        ("PURE_M3_genuine_rcodd", opp_full, _norm(p0_full * ev_w * od_w), True),
    ]

    rng = np.random.default_rng(2026120622)
    cv_oracle_panel = {}
    for s_name, opp_s, p_S, do_strat in scenarios:
        rec = defaultdict(list)
        n_pass_rule = 0
        min_tr_nobs = float("inf")
        for rep in range(6):
            obs_tot, cl_a, tr_a, cd_a = _simulate_donor_counts(rng, p_S, n_donors=40, mut_per_donor=5000)
            r_sc = wp.score_and_fisher_2sample(opp_s, obs_tot)
            co = wp.conditional_subspace_test(r_sc["U"], r_sc["I"], B_ODD)
            rec["T_odd"].append(float(co["T"]))
            cv = run_5fold_mix_cv(opp_s, cl_a, tr_a, cd_a, n_folds=5, include_strat_mix=do_strat, seed=5000 + rep, label=s_name)
            rec["dLL_M3_vs_M2"].append(cv["dLL_M3_vs_M2"])
            rec["dLL_M3_vs_mixG"].append(cv["dLL_M3_vs_mixG"])
            if "dLL_M3_vs_mixStrat" in cv:
                rec["dLL_M3_vs_mixStrat"].append(cv["dLL_M3_vs_mixStrat"])
            min_tr_nobs = min(min_tr_nobs, cv["min_fold_train_nobs_dLL_M3_vs_mixG"])
            if cv["dLL_M3_vs_M2"] > 0 and cv["pos_dLL_M3_vs_M2"] >= 4 and cv["dLL_M3_vs_mixG"] > 0 and cv["pos_dLL_M3_vs_mixG"] >= 4:
                n_pass_rule += 1
        row = {
            "n_reps": 6,
            "n_donors_per_rep": 40,
            "n_mut_per_rep": 200000,
            "mean_T_odd": round(float(np.mean(rec["T_odd"])), 2),
            "mean_dLL_M3_vs_M2": round(float(np.mean(rec["dLL_M3_vs_M2"])), 2),
            "mean_dLL_M3_vs_mixG": round(float(np.mean(rec["dLL_M3_vs_mixG"])), 2),
            "mean_dLL_M3_vs_mixStrat": round(float(np.mean(rec["dLL_M3_vs_mixStrat"])), 2) if "dLL_M3_vs_mixStrat" in rec else None,
            "min_train_nobs_dLL_M3_vs_mixG": round(float(min_tr_nobs), 5),
            "rule_pass_count": n_pass_rule,
            "rule_pass_rate": f"{n_pass_rule}/6",
        }
        cv_oracle_panel[s_name] = row
        ms_str = f" | mixStrat={row['mean_dLL_M3_vs_mixStrat']:+6.1f}" if row["mean_dLL_M3_vs_mixStrat"] is not None else ""
        print(
            f"  {s_name:34s}: T={row['mean_T_odd']:6.1f} | M3-M2={row['mean_dLL_M3_vs_M2']:+6.1f} | "
            f"M3-mixG={row['mean_dLL_M3_vs_mixG']:+6.1f}{ms_str} | tr_min={row['min_train_nobs_dLL_M3_vs_mixG']:+.4f} | rule={row['rule_pass_rate']}",
            flush=True,
        )

    # E15 Purity-Stratification Oracle (100,000 SNVs/purity, genuine RC-odd vs additive & additive+RC-even mirages)
    purities = [0.70, 0.85, 0.93, 0.975, 0.995]
    p_pure_rcodd = _norm(p0_full * ev_w * od_w)
    e15_out = {}
    for g_name, comp_targ, gen_bool in [
        ("mirage_additive_plus_flat", comp_diff, False),
        ("mirage_add_rceven_plus_flat", comp_add_ev, False),
        ("genuine_rcodd_plus_flat", p_pure_rcodd, True),
    ]:
        rows_g = {}
        u_ref_g = None
        alpha_70 = None
        for pur in purities:
            pm = _norm(pur * comp_targ + (1.0 - pur) * p0_full)
            obs_p = np.array([rng.multinomial(100000 // 16, pm[s].ravel()).reshape(4, 4) for s in range(16)], dtype=np.float64)
            co = wp.conditional_subspace_test(wp.score_and_fisher_2sample(opp_full, obs_p)["U"], wp.score_and_fisher_2sample(opp_full, obs_p)["I"], B_ODD)
            th, _ = v02._fast_theta_odd_cond(opp_full, obs_p)
            if u_ref_g is None:
                nrm = float(np.linalg.norm(th))
                u_ref_g = th / max(nrm, 1e-12)
                alpha_70 = float(u_ref_g @ th)
            alp = float(u_ref_g @ th)
            rows_g[str(pur)] = {
                "T_odd": round(float(co["T"]), 2),
                "norm_theta_odd": round(float(np.linalg.norm(th)), 4),
                "alpha_proj_vs_p70_dir": round(alp, 4),
                "R_proj_vs_p70": round(alp / alpha_70, 4) if abs(alpha_70) > 1e-9 else 0.0,
            }
        e15_out[g_name] = rows_g
        print(f"  E15 {g_name:28s}: p0.70->{e15_out[g_name]['0.7']['R_proj_vs_p70']:.2f} | p0.93->{e15_out[g_name]['0.93']['R_proj_vs_p70']:.2f} | p0.975->{e15_out[g_name]['0.975']['R_proj_vs_p70']:.2f} | p0.995->{e15_out[g_name]['0.995']['R_proj_vs_p70']:.2f}", flush=True)

    # 30-rep M2-null calibration (converged fit_nested_flex)
    m2_only_p = _norm(p0_full * ev_w)
    d32 = []
    for _ in range(30):
        tr = np.array([rng.multinomial(40000 // 16, m2_only_p[s].ravel()).reshape(4, 4) for s in range(16)], dtype=np.float64)
        te = np.array([rng.multinomial(10000 // 16, m2_only_p[s].ravel()).reshape(4, 4) for s in range(16)], dtype=np.float64)
        mods = fit_nested_flex(opp_full, tr)
        d32.append(eval_probs_ll(mods["M3"], te) - eval_probs_ll(mods["M2"], te))
    m2_cal = {
        "n_reps": 30,
        "M3_vs_M2_mean": round(float(np.mean(d32)), 3),
        "M3_vs_M2_frac_pos": round(float(np.mean(np.array(d32) > 0)), 3),
        "M3_vs_M2_max": round(float(np.max(d32)), 2),
    }
    print(f"  30-rep M2-null: M3-M2 mean={m2_cal['M3_vs_M2_mean']:+.3f} (frac>0={m2_cal['M3_vs_M2_frac_pos']:.3f}, max={m2_cal['M3_vs_M2_max']:+.2f})", flush=True)
    return {"e6_e11_e12_cv_oracle_panel": cv_oracle_panel, "e15_purity_scaling_oracle": e15_out, "m2_null_calibration": m2_cal}


# ---------------------------------------------------------------------------
# Module 3: Robinson 2021 (Converged fit + Fixed POLD1 T>C CTT/TTT + gamma_te Headline)
# ---------------------------------------------------------------------------
def run_module3_robinson(opp: Dict[str, np.ndarray]) -> Tuple[Dict, Dict]:
    print("\n=== MODULE 3: Robinson 2021 (Converged M3, Fixed POLD1 T>C trinucs, gamma_te ONLY Headline) ===", flush=True)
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

    feats = v02.stream_hg19_bilateral_features(by_chrom, "Robinson2021_v03b")
    vm = feats["valid_mask"]
    pat_arr = np.asarray(rec_patient, dtype=np.int32)[vm]
    gene_arr = np.asarray(rec_gene, dtype=np.int8)[vm]
    mut_arr = feats["mut_id"][vm]
    tri_arr = feats["tri32"][vm]
    cm32, cp23 = feats["c_m32"][vm], feats["c_p23"][vm]
    nohd_p23, nohd_m32 = feats["nohd_p23"][vm], feats["nohd_m32"][vm]

    conc_and_arms = {}
    for g_id, g_name in ((0, "POLE"), (1, "POLD1")):
        for mcls in ("C>A", "C>T", "T>G", "T>C"):
            mid = MUT_TO_ID[mcls]
            pid = 0 if mid < 3 else 1
            sub = (gene_arr == g_id) & (mut_arr == mid)
            cc = cluster_concentration(pat_arr[sub])
            rp = v02._eval_obs_mask(tri_arr[sub], cp23[sub], pid, opp["p23_full"], pat_arr[sub])
            rm = v02._eval_obs_mask(tri_arr[sub], cm32[sub], pid, opp["m32_full"], pat_arr[sub])
            sub_nh = sub & nohd_p23
            rp_nh = v02._eval_obs_mask(tri_arr[sub_nh], cp23[sub_nh], pid, opp["p23_nohd"], pat_arr[sub_nh])
            th_nh = float(rp_nh["theta_odd_cond"][0])
            conc_and_arms[f"{g_name}_{mcls}"] = {
                **cc,
                "p23_T_odd_cr1": rp["T_odd_cr1"], "p23_T_even_cond": rp["T_even_cond"],
                "m32_T_odd_cr1": rm["T_odd_cr1"], "m32_T_even_cond": rm["T_even_cond"],
                "p23_nohd_T_cr1_1df": rp_nh["T_odd_cr1"],
                "p23_nohd_theta_1df": round(th_nh, 5),
                "p23_nohd_sign": 1 if th_nh > 0 else (-1 if th_nh < 0 else 0),
            }

    cv_mix = {}
    for g_id, g_name in ((0, "POLE"), (1, "POLD1")):
        for mcls in ("C>A", "C>T", "T>G", "T>C"):
            mid = MUT_TO_ID[mcls]
            pid = 0 if mid < 3 else 1
            s0, s1 = pid * 16, (pid + 1) * 16
            sub = (gene_arr == g_id) & (mut_arr == mid)
            kf = min(6, len(np.unique(pat_arr[sub])))
            cv_mix[f"{g_name}_{mcls}__p23"] = run_5fold_mix_cv(opp["p23_full"][s0:s1].astype(np.float64), pat_arr[sub], tri_arr[sub] - s0, cp23[sub], n_folds=kf, include_strat_mix=(g_name == "POLE"), label=f"{g_name}_{mcls}_p23")
            cv_mix[f"{g_name}_{mcls}__m32"] = run_5fold_mix_cv(opp["m32_full"][s0:s1].astype(np.float64), pat_arr[sub], tri_arr[sub] - s0, cm32[sub], n_folds=kf, include_strat_mix=False, label=f"{g_name}_{mcls}_m32")
            sub_nh = sub & nohd_p23
            cv_mix[f"{g_name}_{mcls}__p23_nohd"] = run_5fold_mix_cv(opp["p23_nohd"][s0:s1].astype(np.float64), pat_arr[sub_nh], tri_arr[sub_nh] - s0, cp23[sub_nh], n_folds=kf, label=f"{g_name}_{mcls}_p23nhd")

    # T11-S17 fix: valid T-center trinucs (CTT, TTT, ATT) for POLD1 T>C instead of impossible TCT!
    single_tris_rob = [
        (0, "POLE", "C>A", "TCT", "p23"),
        (0, "POLE", "C>T", "TCG", "p23"),
        (0, "POLE", "T>G", "TTT", "p23"),
        (0, "POLE", "T>G", "TTT", "m32"),
        (0, "POLE", "C>A", "TCT", "p23_nohd"),
        (1, "POLD1", "C>A", "CCT", "p23"),
        (1, "POLD1", "C>A", "CCA", "p23"),
        (1, "POLD1", "T>C", "CTT", "m32"),
        (1, "POLD1", "T>C", "TTT", "m32"),
    ]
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
        cv_mix[k_nm] = run_5fold_mix_cv(opp_1, pat_arr[sub], np.zeros(int(sub.sum()), dtype=np.int64), cd, n_folds=kf, label=k_nm)
        if cv_mix[k_nm].get("skipped"):
            raise AssertionError(f"Single-trinuc {k_nm} unexpectedly skipped (0 mutations)!")

    # LOPO gamma_te (primary headline) + descriptive Z_te + M2-resampled controls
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
        pt_cache = []
        for held_pt in all_pts:
            m_pt = (pat_arr == held_pt) & (mut_arr == mid)
            y_val = 1 if int(gene_arr[m_pt][0]) == 0 else 0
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
                delta = fit_nested_flex(opp_sub, t_a)["eta_m3"][6:9] - fit_nested_flex(opp_sub, t_b)["eta_m3"][6:9]
                u_d, i_d, q_m2_te = donor_m2_cond_score(opp_sub, t_e)
                num = float(delta @ u_d)
                den = max(float(delta @ i_d @ delta), 1e-12)
                return num, den, delta, t_e.sum(axis=(1, 2)), q_m2_te

            np_num, np_den, dp, np_str, qp_m2 = _fit_delta_and_score(opp_p, cp23)
            nm_num, nm_den, dm, nm_str, qm_m2 = _fit_delta_and_score(opp_m, cm32)
            nhp_num, nhp_den, dph, nhp_str, qph_m2 = _fit_delta_and_score(opp_ph, cp23, nohd_p23)
            nhm_num, nhm_den, dmh, nmh_str, qmh_m2 = _fit_delta_and_score(opp_mh, cm32, nohd_m32)

            scores["p23_gamma"].append(np_num / np_den)
            scores["m32_gamma"].append(nm_num / nm_den)
            scores["bilat_gamma"].append((np_num + nm_num) / max(np_den + nm_den, 1e-12))
            scores["bilat_nohd_gamma"].append((nhp_num + nhm_num) / max(nhp_den + nhm_den, 1e-12))
            scores["descriptive_Z_p23"].append(np_num / math.sqrt(np_den))
            scores["descriptive_Z_m32"].append(nm_num / math.sqrt(nm_den))
            scores["descriptive_Z_bilat"].append((np_num + nm_num) / math.sqrt(max(np_den + nm_den, 1e-12)))
            scores["descriptive_Z_bilat_nohd"].append((nhp_num + nhm_num) / math.sqrt(max(nhp_den + nhm_den, 1e-12)))
            pt_cache.append((dp, dm, dph, dmh, np_str, qp_m2, nm_str, qm_m2, nhp_str, qph_m2, nmh_str, qmh_m2))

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
            f"  {mcls}: gamma_AUC(p23={rec_cls['p23_gamma']:.3f}, m32={rec_cls['m32_gamma']:.3f}, "
            f"bilat={rec_cls['bilat_gamma']:.3f}, nhd={rec_cls['bilat_nohd_gamma']:.3f}) | "
            f"M2_null={rec_cls['m2_zero_odd_ctrl_bilat_mean_AUC']:.3f}/{rec_cls['m2_zero_odd_ctrl_bilat_nohd_mean_AUC']:.3f}",
            flush=True,
        )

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
        "note": "All 14 Robinson 2021 patients are DEV-only (germline-genotype contrast, POLD1 dominated by S478N K_eff=1.4..3.6). Headline gamma_te ONLY.",
        "concentration_and_arms": conc_and_arms,
        "patient_cv_mix2": cv_mix,
        "lopo_orthogonalized_auc_all_8_cells": lopo_fixed,
    }, frozen_rob


# ---------------------------------------------------------------------------
# Module 4: PCAWG DEV + Expanded E13/E14 Null + Matched Purity + 1000G chr22
# ---------------------------------------------------------------------------
def run_module4_pcawg_and_chr22(opp: Dict[str, np.ndarray], frozen_rob: Dict) -> Tuple[Dict, Dict]:
    print("\n=== MODULE 4: PCAWG DEV (Matched Purity, Frozen Transfers, Expanded E13/E14, 9 AUC Pairs, Polarity, chr22) ===", flush=True)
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
            mtype, seq21, is_fwd = f"{ref}>{alt}", ctx_up, True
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
        dk = (donor, ch, pos1, alt)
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

    print(f"[PCAWG DEV] {rid:,} SNVs across {len(donor_names)} DEV donors (P>=0.95: {int(hi95_arr.sum()):,}, P>=0.99: {int(hi99_arr.sum()):,})", flush=True)
    reg_arr, _ = v02.annotate_gencode_rfd_hg19(rec_pos_ch, rid)
    sig_to_id = {s: i for i, s in enumerate(sig_names)}

    # 4a. ALL key arms: CV (converged M2/M3/mixG + mixStrat), matched-donor purity (D_95) + unbiased projection CI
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
    purity_all_arms = {}
    frozen_h1b_uref = {}
    print("\n[PCAWG DEV] Purity Stratification (Full + Matched-Donor D_95 Unbiased Projection + Bootstrap CI):", flush=True)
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
        opp_16 = opp[opp_k][s0:s1].astype(np.float64)

        arm_key = f"{sname} {mcls}__{arm_tag}"
        pur_rec = {}
        u_ref = None
        for p_lbl, p_mask in [("p70", np.ones_like(base_m)), ("p95", hi95_arr), ("p99", hi99_arr)]:
            sub = base_m & p_mask
            if int(sub.sum()) < 500:
                continue
            ev = v02._eval_obs_mask(tri_arr[sub], cd_full[sub], pid, opp[opp_k], don_arr[sub])
            cc_pur = cluster_concentration(don_arr[sub])
            th = np.asarray(ev["theta_odd_cond"], dtype=np.float64)
            nrm = float(np.linalg.norm(th))
            if p_lbl == "p70":
                u_ref = th / max(nrm, 1e-12)
            pur_rec[p_lbl] = {
                "n_mut": int(sub.sum()),
                "K": cc_pur["K"],
                "K_eff": cc_pur["K_eff"],
                "K_eff_lt5_flag": (cc_pur["K_eff"] < 5.0),
                "unusable_low_K_flag": (p_lbl == "p99" and cc_pur["K"] <= 3),
                "T_odd_cr1": ev.get("T_odd_cr1"),
                "df_odd_cr1": ev.get("df_odd_cr1"),
                "T_even_cond": ev.get("T_even_cond"),
                "norm_theta_odd_cond": round(nrm, 4),
                "alpha_proj_on_p70_u_ref": round(float(u_ref @ th), 5) if u_ref is not None else 0.0,
                "nohd_sign": (1 if th[0] > 0 else (-1 if th[0] < 0 else 0)) if "nohd" in arm_tag else None,
            }

        # Matched-donor (D_95) unbiased projection & paired donor bootstrap CI (T11-S13 / S14)
        sub95 = base_m & hi95_arr
        if int(sub95.sum()) >= 500 and u_ref is not None and float(np.linalg.norm(u_ref)) > 0.5:
            d95_ids = np.unique(don_arr[sub95])
            if len(d95_ids) >= 2:
                d_to_row = {int(d): i for i, d in enumerate(d95_ids)}
                M = len(d95_ids)
                c70_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
                c95_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
                m70_in = base_m & np.isin(don_arr, d95_ids)
                rows70 = np.array([d_to_row[int(d)] for d in don_arr[m70_in]], dtype=np.int32)
                np.add.at(c70_d.reshape(M, 16, 16), (rows70, tri_arr[m70_in] - s0, cd_full[m70_in]), 1.0)
                rows95 = np.array([d_to_row[int(d)] for d in don_arr[sub95]], dtype=np.int32)
                np.add.at(c95_d.reshape(M, 16, 16), (rows95, tri_arr[sub95] - s0, cd_full[sub95]), 1.0)
                pur_rec["matched_D95_purity"] = paired_donor_bootstrap_purity(opp_16, c70_d, c95_d, u_ref, n_boot=1000)
                pur_rec["unmatched_norm_ratio"] = round(
                    pur_rec["p95"]["norm_theta_odd_cond"] / max(pur_rec["p70"]["norm_theta_odd_cond"], 1e-12), 4
                )
        purity_all_arms[arm_key] = pur_rec

        if "matched_D95_purity" in pur_rec:
            md = pur_rec["matched_D95_purity"]
            print(
                f"  {arm_key:26s}: unmatched_r={pur_rec['unmatched_norm_ratio']:.2f} | "
                f"matched(M={md['n_matched_donors']:3d}, R_proj={md['R_proj_matched']:.3f} {md['R_proj_matched_ci95']}, "
                f"a95={md['alpha_proj_p95_matched']:.4f} {md['alpha_proj_p95_ci95']})",
                flush=True,
            )

        for p_lbl, p_mask in [("p70", np.ones_like(base_m)), ("p95", hi95_arr)]:
            sub = base_m & p_mask
            if int(sub.sum()) < 1500:
                continue
            k_res = run_5fold_mix_cv(
                opp_16, don_arr[sub], tri_arr[sub] - s0, cd_full[sub],
                include_strat_mix=(run_strat and p_lbl == "p70"),
                label=f"{arm_key}_{p_lbl}",
            )
            arm_mix_cv[f"{arm_key}__{p_lbl}"] = k_res

        if arm_key in ("SBS17b T>G__p23", "SBS7a C>T__m32", "SBS13 C>G__p23", "SBS2 C>T__p23") and u_ref is not None:
            t95 = np.zeros((16, 4, 4), dtype=np.float64)
            np.add.at(t95.reshape(16, 16), (tri_arr[sub95] - s0, cd_full[sub95]), 1.0)
            mf95 = fit_nested_flex(opp_16, t95)
            frozen_h1b_uref[arm_key] = {
                "u_ref_theta_p70_unit": [round(float(x), 8) for x in u_ref],
                "eta_odd_m3_p95": [round(float(x), 8) for x in mf95["eta_m3"][6:9]],
            }

    print("\n[PCAWG DEV] Converged 5-Fold Donor CV (ALL mixStrat & key arms):", flush=True)
    for k, v in sorted(arm_mix_cv.items()):
        if not v.get("skipped") and ("mixStrat" in v or k.endswith("__p95") or "SBS17b" in k or "SBS7a" in k or "SBS13" in k or "SBS2 " in k or "SBS40 C>A__p23" in k or "SBS1 " in k):
            ms = f" | M3-mixStrat={v['dLL_M3_vs_mixStrat']:+7.1f}({v['folds_dLL_M3_vs_mixStrat']})" if "dLL_M3_vs_mixStrat" in v else ""
            print(f"  {k:28s}: N={v['n_mut']:7,d} K_eff={v['K_eff']:5.1f} | M3-M2={v['dLL_M3_vs_M2']:+7.1f}({v['folds_dLL_M3_vs_M2']}) | M3-mixG={v['dLL_M3_vs_mixG']:+7.1f}({v['folds_dLL_M3_vs_mixG']}){ms}", flush=True)

    # 4b. Single-dominant-trinucleotide 5-fold CV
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
            k_nm = f"{sname}_{tri3}>{mcls[2]}__{arm_tag}__{p_lbl}"
            single_tri_cv[k_nm] = run_5fold_mix_cv(
                opp[opp_k][t_idx: t_idx + 1].astype(np.float64),
                don_arr[sub], np.zeros(int(sub.sum()), dtype=np.int64), cd_full[sub], label=k_nm,
            )

    # 4c. T11-S15: Expanded E7 + E13 (240 donors/arm, N=200..20,000) + E14 Burden Test + All 9 AUC Pairs + Boot CIs
    print("\n[PCAWG DEV] T11-S15: Expanded E13 (240 donors/arm) + E14 Burden + 9 PCAWG AUC Pairs (gamma_te ONLY):", flush=True)
    rng = np.random.default_rng(2026120644)
    opp_eg = opp["p23_full"][16:32].astype(np.float64)
    p0_eg = opp_eg / opp_eg.sum(axis=(1, 2), keepdims=True)
    rA_e7 = p0_eg * np.exp(np.array([0, -0.5, -0.5, 1.2])[None, :, None] + np.array([0, -0.5, -0.5, 1.2])[None, None, :])
    rA_e7 /= rA_e7.sum(axis=(1, 2), keepdims=True)
    rB_e7 = p0_eg * np.exp(np.array([0.8, -0.3, -0.3, -0.2])[None, :, None] + np.array([-0.4, 0.6, -0.2, 0.0])[None, None, :])
    rB_e7 /= rB_e7.sum(axis=(1, 2), keepdims=True)
    pA_m = _norm_arr = (0.7 * rA_e7 + 0.3 * p0_eg)
    pA_m /= pA_m.sum(axis=(1, 2), keepdims=True)
    trA_e7 = np.array([rng.multinomial(5000, pA_m[s].ravel()).reshape(4, 4) for s in range(16)], dtype=float)
    trB_e7 = np.array([rng.multinomial(5000, rB_e7[s].ravel()).reshape(4, 4) for s in range(16)], dtype=float)
    delta_e7 = fit_nested_flex(opp_eg, trA_e7)["eta_m3"][6:9] - fit_nested_flex(opp_eg, trB_e7)["eta_m3"][6:9]
    mA_e7 = fit_nested_flex(opp_eg, trA_e7)
    mB_e7 = fit_nested_flex(opp_eg, trB_e7)
    r_old_e7 = np.log(np.maximum(mA_e7["M3"], 1e-30) / np.maximum(mA_e7["M2"], 1e-30)) - np.log(np.maximum(mB_e7["M3"], 1e-30) / np.maximum(mB_e7["M2"], 1e-30))
    e7_res = {}
    for n_per_s, n_reps_e7 in [(20, 60), (300, 60)]:
        sc_old, sc_gam, y_e7 = [], [], []
        for _ in range(n_reps_e7):
            for yv, pr in ((1, mA_e7["M1"]), (0, rB_e7.reshape(16, 16))):
                tb = np.array([rng.multinomial(n_per_s, pr[s]).reshape(4, 4) for s in range(16)], dtype=float)
                sc_old.append(float(np.sum(tb.reshape(16, 16) * r_old_e7)))
                u_d, i_d, _ = donor_m2_cond_score(opp_eg, tb)
                sc_gam.append(float(delta_e7 @ u_d) / max(float(delta_e7 @ i_d @ delta_e7), 1e-12))
                y_e7.append(yv)
        pt, lo, hi = stratified_donor_bootstrap_auc(y_e7, sc_gam, n_boot=1500, seed=7100 + n_per_s)
        e7_res[f"N_{16*n_per_s}"] = {"n_donors_per_arm": n_reps_e7, "old_LLR_oracle_fail_AUC": round(v02.roc_auc_score_exact(y_e7, sc_old), 4), "gamma_te_AUC": pt, "gamma_te_ci95": [lo, hi]}

    # E13: 240 donors/arm, differing margins + opposite RC-even, ZERO RC-odd, N in {200, 1000, 4800, 20000}
    w_ev_pos = np.exp((X_EVEN @ np.array([0.45, -0.35, 0.25, 0.25, -0.20, 0.15]))[None, :]).reshape(1, 4, 4)
    w_ev_neg = np.exp((X_EVEN @ (-np.array([0.45, -0.35, 0.25, 0.25, -0.20, 0.15])))[None, :]).reshape(1, 4, 4)
    pA_e13 = rA_e7 * w_ev_pos; pA_e13 /= pA_e13.sum(axis=(1, 2), keepdims=True)
    pB_e13 = rB_e7 * w_ev_neg; pB_e13 /= pB_e13.sum(axis=(1, 2), keepdims=True)
    delta_e13 = np.array([0.30, -0.25, 0.20], dtype=np.float64)
    tri_u = np.ones(16, dtype=np.float64) / 16.0
    e13_res = {}
    for n_burd in (200, 1000, 4800, 20000):
        sg_13, y_13 = [], []
        for yv, pr in ((1, pA_e13), (0, pB_e13)):
            for _ in range(240):
                tc = rng.multinomial(n_burd, tri_u)
                tb = np.zeros((16, 4, 4), dtype=np.float64)
                for s in range(16):
                    if tc[s] > 0:
                        tb[s] = rng.multinomial(int(tc[s]), pr[s].ravel()).reshape(4, 4)
                u_d, i_d, _ = donor_m2_cond_score(opp_eg, tb)
                sg_13.append(float(delta_e13 @ u_d) / max(float(delta_e13 @ i_d @ delta_e13), 1e-12))
                y_13.append(yv)
        pt, lo, hi = stratified_donor_bootstrap_auc(y_13, sg_13, n_boot=2000, seed=7200 + n_burd)
        e13_res[f"N_{n_burd}"] = {"n_donors_per_arm": 240, "gamma_te_AUC": pt, "gamma_te_ci95": [lo, hi]}
        print(f"  E13 zero-odd adv (240/arm) N={n_burd:5d}: gamma_te_AUC={pt:.4f} CI95={e13_res[f'N_{n_burd}']['gamma_te_ci95']}", flush=True)

    # E14: 240 donors/arm, IDENTICAL non-zero RC-odd barcode, burdens 20,000 vs 300 (Z_te fails at ~1.00, gamma_te ~0.50!)
    p_e14 = p0_eg * w_ev_pos * np.exp((X_ODD @ delta_e13)[None, :]).reshape(1, 4, 4)
    p_e14 /= p_e14.sum(axis=(1, 2), keepdims=True)
    sg_14, sz_14, y_14 = [], [], []
    for yv, n_burd in ((1, 20000), (0, 300)):
        for _ in range(240):
            tc = rng.multinomial(n_burd, tri_u)
            tb = np.zeros((16, 4, 4), dtype=np.float64)
            for s in range(16):
                if tc[s] > 0:
                    tb[s] = rng.multinomial(int(tc[s]), p_e14[s].ravel()).reshape(4, 4)
            u_d, i_d, _ = donor_m2_cond_score(opp_eg, tb)
            num = float(delta_e13 @ u_d)
            den = max(float(delta_e13 @ i_d @ delta_e13), 1e-12)
            sg_14.append(num / den)
            sz_14.append(num / math.sqrt(den))
            y_14.append(yv)
    g14_pt, g14_lo, g14_hi = stratified_donor_bootstrap_auc(y_14, sg_14, n_boot=2000, seed=7300)
    z14_pt, z14_lo, z14_hi = stratified_donor_bootstrap_auc(y_14, sz_14, n_boot=2000, seed=7301)
    e14_res = {
        "n_donors_per_arm": 240, "burdens": [20000, 300],
        "gamma_te_AUC": g14_pt, "gamma_te_ci95": [g14_lo, g14_hi],
        "Z_te_oracle_fail_AUC": z14_pt, "Z_te_ci95": [z14_lo, z14_hi],
    }
    print(f"  E14 burden ctrl (20k vs 300, 240/arm): gamma_te_AUC={g14_pt:.4f} {e14_res['gamma_te_ci95']} | Z_te_oracle_fail={z14_pt:.4f}", flush=True)

    # Exact-expectation ||u_ex|| verification check (T11-S17)
    opp_const = np.full((16, 4, 4), 2000.0)
    p0_c = opp_const / opp_const.sum(axis=(1, 2), keepdims=True)
    r_ex = p0_c * np.exp(X_EVEN @ np.array([1.2, -0.7, 0.4, 0.3, -0.3, 0.2]))[None, :].reshape(1, 4, 4)
    r_ex *= np.exp(np.array([0.7, -0.4, -0.3, 0.0]))[None, :, None]
    r_ex /= r_ex.sum(axis=(1, 2), keepdims=True)
    u_ex_vec, _, _ = donor_m2_cond_score(opp_const, 500.0 * r_ex)
    exact_u_ex_norm = float(np.linalg.norm(u_ex_vec))
    print(f"  Exact-expectation ||u_ex|| (theta_even=1.2): {exact_u_ex_norm:.3e}", flush=True)

    # All 9 PCAWG DEV unseen-donor pairs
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
            null_g = []
            for _ in range(12):
                sg_n = []
                for dp, dm, nps, qp, nms, qm in cached_te:
                    up, ip, _ = donor_m2_cond_score(opp_p, sample_from_m2_table(rng, qp, nps))
                    um, im, _ = donor_m2_cond_score(opp_m, sample_from_m2_table(rng, qm, nms))
                    sg_n.append(float(dp @ up + dm @ um) / max(float(dp @ ip @ dp + dm @ im @ dm), 1e-12))
                null_g.append(v02.roc_auc_score_exact(y_d_all, sg_n))
            g_pt, g_lo, g_hi = stratified_donor_bootstrap_auc(y_d_all, g_all, n_boot=2000, seed=2026120699)
            pair_k = f"{sA}_vs_{sB}__{mcls}"
            donor_auc_fixed[p_lbl][pair_k] = {
                "nA": int(sum(y_d_all)), "nB": int(len(y_d_all) - sum(y_d_all)),
                "gamma_te_AUC": g_pt, "gamma_te_ci95": [g_lo, g_hi],
                "m2_zero_odd_ctrl_mean_AUC": round(float(np.mean(null_g)), 4),
                "descriptive_burden_confounded_Z_te_AUC": round(v02.roc_auc_score_exact(y_d_all, z_all), 4),
            }
            if p_lbl == "p70":
                r0 = donor_auc_fixed[p_lbl][pair_k]
                print(f"  {p_lbl} {pair_k:24s}: n=({r0['nA']},{r0['nB']}) | gamma_AUC={r0['gamma_te_AUC']:.4f} {r0['gamma_te_ci95']} | M2_ctrl={r0['m2_zero_odd_ctrl_mean_AUC']:.4f}", flush=True)

    # 4d. Signature-Level Exploratory Polarity Correlation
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
            m_int, m_un, m_tr = rg == 1, rg == 2, rg == 3
            if int(m_int.sum()) < 500 or int(m_un.sum()) < 50 or int(m_tr.sum()) < 50:
                continue
            t32 = tri_arr[sub]
            r_p = v02._eval_obs_mask(t32[m_int], cp23[sub][m_int], pid, opp["p23_inter"])
            r_m = v02._eval_obs_mask(t32[m_int], cm32[sub][m_int], pid, opp["m32_inter"])
            if (r_p["T_odd_cond"] + r_m["T_odd_cond"]) < 20.0:
                continue
            opp_u, opp_t = float(opp["p23_untrans"][s0:s1].sum()), float(opp["p23_trans"][s0:s1].sum())
            tsb = math.log2((max(int(m_un.sum()), 1) / opp_u) / (max(int(m_tr.sum()), 1) / opp_t))
            pol = math.log((r_p["T_odd_cond"] + 1.0) / (r_m["T_odd_cond"] + 1.0))
            arm_rows_24.append({"arm": f"{sname} {mcls}", "sig": sname, "mcls": mcls, "n_mut": cnt, "tsb_log2": round(tsb, 4), "intergenic_polarity_log_p23_over_m32": round(pol, 4)})
            sig_groups[sname].append((tsb, pol))

    sig_rows_15 = [{"sig": s, "tsb_log2": float(np.mean([x[0] for x in vs])), "pol": float(np.mean([x[1] for x in vs]))} for s, vs in sorted(sig_groups.items())]
    ts15 = np.array([r["tsb_log2"] for r in sig_rows_15])
    pl15 = np.array([r["pol"] for r in sig_rows_15])
    rho15, p_as15 = spearmanr(ts15, pl15)
    ge15_two = ge15_one = 0
    for _ in range(5000):
        rp15, _ = spearmanr(ts15, rng.permutation(pl15))
        if abs(rp15) >= abs(rho15) - 1e-12:
            ge15_two += 1
        if rp15 >= rho15 - 1e-12:
            ge15_one += 1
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
            "p_two_perm_5000": round((ge15_two + 1) / 5001, 5),
            "p_one_perm_5000": round((ge15_one + 1) / 5001, 5),
            "loo_rho_range": [round(min(loo15), 4), round(max(loo15), 4)],
            "non_uv_n": len(nonuv),
            "non_uv_spearman_rho": round(float(rho_nouv), 4),
            "non_uv_p_two": float(f"{p_nouv:.3e}"),
            "signatures": [r["sig"] for r in sig_rows_15],
        },
        "arm_level_24_arms": {
            "n_arms": len(arm_rows_24), "spearman_rho": round(float(rho24), 4),
            "p_two_asymp": float(f"{p_as24:.3e}"), "arms": [r["arm"] for r in arm_rows_24],
        },
    }

    # 4e. Export Complete Frozen DEV Parameters (H1a, H1b, H1c, H2 including SBS40 T>G, H3, H4)
    def _fit_sig_mcls_eta(sname: str, mcls: str, arm_tag: str, p_mask: Optional[np.ndarray] = None) -> List[float]:
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_k = arm_tag if "nohd" in arm_tag else f"{arm_tag}_full"
        cd_full = cp23 if "p23" in arm_tag else cm32
        sub = (sig_arr == si) & (mut_arr == mid)
        if p_mask is not None:
            sub = sub & p_mask
        if "nohd" in arm_tag:
            sub = sub & (nhd_p23 if "p23" in arm_tag else nhd_m32)
        t1 = np.zeros((16, 4, 4), dtype=np.float64)
        np.add.at(t1.reshape(16, 16), (tri_arr[sub] - s0, cd_full[sub]), 1.0)
        return [round(float(x), 8) for x in fit_nested_flex(opp[opp_k][s0:s1].astype(np.float64), t1)["eta_m3"][6:9]]

    sbs5_frozen = {}
    for mcls in MUT_CLASSES:
        sbs5_frozen[mcls] = {
            "p23_m3_eta_odd": _fit_sig_mcls_eta("SBS5", mcls, "p23"),
            "m32_m3_eta_odd": _fit_sig_mcls_eta("SBS5", mcls, "m32"),
        }

    chr22_mix_tx = eval_chr22_mix_transfer(sbs5_frozen)

    h1a_arms = [
        ("SBS17b", "T>G", "p23"),
        ("SBS7a", "C>T", "p23"),
        ("SBS7a", "C>T", "m32"),
        ("SBS13", "C>G", "p23"),
        ("SBS2", "C>T", "p23"),
        ("SBS40", "C>A", "p23"),
        ("SBS1", "C>T", "p23"),
    ]
    frozen_h1a = {f"{s} {m}__{a}": {"eta_odd_m3": _fit_sig_mcls_eta(s, m, a)} for s, m, a in h1a_arms}

    # 5 clean non-SBS17a single-trinuc arms for H1c
    h1c_specs = [
        ("SBS17b", "T>G", "CTT", "p23", "p70", np.ones_like(hi95_arr)),
        ("SBS17b", "T>G", "CTT", "p23", "p95", hi95_arr),
        ("SBS7a", "C>T", "TCC", "p23", "p70", np.ones_like(hi95_arr)),
        ("SBS7a", "C>T", "TCC", "m32", "p70", np.ones_like(hi95_arr)),
        ("SBS13", "C>G", "TCA", "p23", "p70", np.ones_like(hi95_arr)),
    ]
    frozen_h1c = {}
    for sname, mcls, tri3, arm_tag, p_lbl, p_mask in h1c_specs:
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        t_idx = tri_idx_from_str(tri3)
        cd_full = cp23 if arm_tag == "p23" else cm32
        sub = (sig_arr == si) & (mut_arr == mid) & (tri_arr == t_idx) & p_mask
        t1 = np.zeros((1, 4, 4), dtype=np.float64)
        np.add.at(t1.reshape(1, 16), (np.zeros(int(sub.sum()), dtype=np.int64), cd_full[sub]), 1.0)
        mf = fit_nested_flex(opp[f"{arm_tag}_full"][t_idx: t_idx + 1].astype(np.float64), t1)
        frozen_h1c[f"{sname}_{tri3}>{mcls[2]}__{arm_tag}__{p_lbl}"] = {
            "eta_odd_m3": [round(float(x), 8) for x in mf["eta_m3"][6:9]],
        }

    # Bilateral delta_dev for all 4 H2 pairs (including missing SBS40 T>G!)
    h2_pair_specs = [
        ("SBS17b", "SBS5", "T>G"),
        ("SBS17b", "SBS40", "T>G"),
        ("SBS13", "SBS5", "C>G"),
        ("SBS7a", "SBS2", "C>T"),
    ]
    frozen_h2_delta = {}
    for sA, sB, mcls in h2_pair_specs:
        eAp = np.asarray(_fit_sig_mcls_eta(sA, mcls, "p23"), dtype=np.float64)
        eBp = np.asarray(_fit_sig_mcls_eta(sB, mcls, "p23"), dtype=np.float64)
        eAm = np.asarray(_fit_sig_mcls_eta(sA, mcls, "m32"), dtype=np.float64)
        eBm = np.asarray(_fit_sig_mcls_eta(sB, mcls, "m32"), dtype=np.float64)
        frozen_h2_delta[f"{sA}_vs_{sB}__{mcls}"] = {
            "delta_p23_dev": [round(float(x), 8) for x in (eAp - eBp)],
            "delta_m32_dev": [round(float(x), 8) for x in (eAm - eBm)],
        }

    # Self-check frozen_eta transfer CV on PCAWG DEV for H1a arms
    h1a_tx_dev_check = {}
    for s, m, a in h1a_arms:
        ak = f"{s} {m}__{a}"
        si, mid = sig_to_id[s], MUT_TO_ID[m]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        sub = (sig_arr == si) & (mut_arr == mid)
        cd = cp23 if a == "p23" else cm32
        eta_fr = np.asarray(frozen_h1a[ak]["eta_odd_m3"], dtype=np.float64)
        h1a_tx_dev_check[ak] = run_5fold_mix_cv(
            opp[f"{a}_full"][s0:s1].astype(np.float64), don_arr[sub], tri_arr[sub] - s0, cd[sub],
            frozen_eta_odd=eta_fr, label=f"H1a_tx_{ak}",
        )

    frozen_payload = {
        "track": "11_weft_polbar (v0.3b DEV frozen parameters for VAL_DEV)",
        "hg19_bilateral_opp_cache_sha256": HG19_OPP_CACHE_SHA,
        "hg38_chr22_opp_cache_sha256": HG38_CHR22_OPP_CACHE_SHA,
        "pcawg_sbs5_transfer_params": sbs5_frozen,
        "pcawg_prereg_h1a_eta_odd": frozen_h1a,
        "pcawg_prereg_h1b_u_ref": frozen_h1b_uref,
        "pcawg_prereg_h1c_eta_odd": frozen_h1c,
        "pcawg_prereg_h2_delta": frozen_h2_delta,
        "robinson_dev_only_eta_odd": frozen_rob,
        "polarity_prereg_15_signatures": polarity_expl["headline_15_signatures"]["signatures"],
        "polarity_prereg_24_arms": polarity_expl["arm_level_24_arms"]["arms"],
        "unseen_donor_prereg_pairs": [f"{a}_vs_{b}__{m}" for a, b, m in h2_pair_specs],
        "chr18_prereg_cells": [("C>G", "p23"), ("C>T", "p23"), ("C>A", "p23"), ("T>A", "m32"), ("T>G", "p23")],
    }
    return {
        "pcawg_dedup": "within-donor (donor, chrom, pos1, alt) across 920 DEV donors",
        "n_dev_snvs_p70": int(rid),
        "n_dev_snvs_p95": int(hi95_arr.sum()),
        "n_dev_snvs_p99": int(hi99_arr.sum()),
        "exact_expectation_rceven_u_ex_norm_theta12": float(f"{exact_u_ex_norm:.4e}"),
        "purity_all_arms": purity_all_arms,
        "arm_mix2_cv": arm_mix_cv,
        "h1a_frozen_tx_dev_check": h1a_tx_dev_check,
        "single_trinuc_mix2_cv": single_tri_cv,
        "e7_zero_interaction_auc_check": e7_res,
        "e13_expanded_zero_odd_adv_null": e13_res,
        "e14_burden_confounding_proof": e14_res,
        "unseen_donor_orthogonalized_auc": donor_auc_fixed,
        "exploratory_polarity_correlation": polarity_expl,
        "chr22_dev_mix2_transfer": chr22_mix_tx,
    }, frozen_payload


def eval_chr22_mix_transfer(sbs5_frozen: Dict) -> Dict:
    """Zero-leakage 2-fold spatial-block hg38 chr22 transfer testing frozen PCAWG DEV SBS5.

    Loads opp_p23_full from SHA256-verified hg38_chr22_opp_cache.npz (which in v01 stored p23_full
    and p23_nohp only), verifies exact parity with chr22 FASTA-derived p23_full, and builds m32_full
    during the required chr22 SNV context scan.
    """
    print("\n=== 1000G chr22 DEV (hg38): Frozen PCAWG DEV SBS5 Transfer (M3-M2 & descriptive M3tx-mixG) ===", flush=True)
    stA.guard_path(v02.CHR22_VCF_GZ)
    stA.guard_path(v02.HG38_FA_GZ)
    c22_cache = SCRATCH_DIR / "hg38_chr22_opp_cache.npz"
    stA.verify_sha256(c22_cache, HG38_CHR22_OPP_CACHE_SHA)
    cached_p23 = np.load(c22_cache)["opp_p23_full"].astype(np.float64)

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

    p23_chk = np.zeros((32, 4, 4), dtype=np.float64)
    m32_full = np.zeros((32, 4, 4), dtype=np.float64)
    def _acc(tbl, tri32, ba, bb):
        tbl += np.bincount(tri32 * 16 + ba * 4 + bb, minlength=512).reshape(32, 4, 4)

    for pyr_id, b0 in ((0, 1), (1, 3)):
        pos = np.flatnonzero(valid11 & (arr == b0))
        tri = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
        _acc(p23_chk, tri, arr[pos + 2].astype(np.int64), arr[pos + 3].astype(np.int64))
        _acc(m32_full, tri, arr[pos - 3].astype(np.int64), arr[pos - 2].astype(np.int64))
    for pyr_id, b0 in ((0, 2), (1, 0)):
        pos = np.flatnonzero(valid11 & (arr == b0))
        tri = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
        _acc(p23_chk, tri, (3 - arr[pos - 2]).astype(np.int64), (3 - arr[pos - 3]).astype(np.int64))
        _acc(m32_full, tri, (3 - arr[pos + 3]).astype(np.int64), (3 - arr[pos + 2]).astype(np.int64))
    assert np.array_equal(cached_p23, p23_chk), "chr22 cached opp_p23_full differs from hg38 chr22 FASTA scan!"
    opp_c22 = {"p23_full": cached_p23, "m32_full": m32_full}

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
            dll_m2, dll_mg, n_tot = 0.0, 0.0, 0
            for te_b in (0, 1):
                tr_b = 1 - te_b
                mf = fit_nested_flex(opp_16, obs_arr[tr_b])
                m2_c22 = mf["M2"]
                m3_tx = v02._transfer_odd_preserving_marginals(m2_c22, eta_m3)
                mg = fit_mix2_model(mf, use_even=False, use_odd=False)
                assert_m3_mixg_nested(mf, mg["probs"], label=f"chr22_{mcls}_{arm_tag}_b{te_b}")
                nt = obs_arr[te_b].reshape(16, 16)
                v = nt > 0
                dll_m2 += float(np.sum(nt[v] * (np.log(np.maximum(m3_tx[v], 1e-30)) - np.log(np.maximum(m2_c22[v], 1e-30)))))
                dll_mg += float(np.sum(nt[v] * (np.log(np.maximum(m3_tx[v], 1e-30)) - np.log(np.maximum(mg["probs"][v], 1e-30)))))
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
    print("=== WEFT-PolBar v0.3b: AUDIT 1 Pass-3 Remediation Suite ===", flush=True)
    opp_cache = SCRATCH_DIR / "hg19_bilateral_opp_cache.npz"
    if not opp_cache.exists():
        raise FileNotFoundError(f"Expected SHA256-locked cache {opp_cache}")
    stA.verify_sha256(opp_cache, HG19_OPP_CACHE_SHA)
    opp = v02.build_hg19_bilateral_opp_tables()

    m1 = run_module1_300rep_null(opp)
    m2 = run_module2_oracle_panel(opp)
    m3, frozen_rob = run_module3_robinson(opp)
    m4, frozen_payload = run_module4_pcawg_and_chr22(opp, frozen_rob)

    nested_summary = {
        "n_checks": int(NESTEDNESS_AUDIT["n_checks"]),
        "min_train_nobs_dLL_M3_vs_mixG": round(float(NESTEDNESS_AUDIT["min_train_nobs_dLL_M3_vs_mixG"]), 6),
        "min_train_raw_dLL_M3_vs_mixG": round(float(NESTEDNESS_AUDIT["min_train_raw_dLL_M3_vs_mixG"]), 6),
        "failures": int(NESTEDNESS_AUDIT["failures"]),
    }
    print(f"\n[Nestedness Audit] {nested_summary['n_checks']} (M3, mixG) checks | min_train_nobs_dLL={nested_summary['min_train_nobs_dLL_M3_vs_mixG']:+.6f} | failures={nested_summary['failures']}", flush=True)

    out = {
        "track": "11_weft_polbar (F01)",
        "version": "v0.3b",
        "elapsed_sec": round(time.time() - t0, 1),
        "nestedness_audit": nested_summary,
        "module1_300rep_harder_additive_null": m1,
        "module2_oracle_panel_and_m2null": m2,
        "module3_robinson2021_pass3": m3,
        "module4_pcawg_dev_and_chr22_pass3": m4,
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    with FROZEN_JSON.open("w", encoding="utf-8") as f:
        json.dump(frozen_payload, f, indent=2)
    print(f"\n[DONE] v0.3b saved -> {OUT_JSON} & {FROZEN_JSON} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

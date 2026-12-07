#!/usr/bin/env python3
"""
Verification Suite for Theorem G7b (`gradient_wedge_guard.py`)
==============================================================
Tests 5 distinct regimes:
  1. d2_correlated_wind_helicity: d=2, Cov(Z_i, Z_j) = 0.6*I_2, plateau-sigmoid binary link.
     Proves W_ij projection kills mirage while preserving 2D helicity (u_i*v_j - v_i*u_j) power!
  2. d3_rotating_dipole_nonlinear_1d: d=3, rho=0.5, quadratic 1D potentials, plateau-sigmoid.
     Proves calibration AND power on both aligned (u_i x u_j) and orthogonal chirality.
  3. d3_continuous_exp_link: d=3, continuous outcome Y = exp(0.65*eta) + eps.
     Proves naive linear/spline OLS fail while continuous SIM + W_ij holds & detects signal.
  4. d3_clustered_repeated_blocks: d=3, G=80 clusters of 50 repeated obs each.
     Proves unclustered HC3 inflates while cluster_ids CR3 jackknife holds nominal calibration.
  5. stein_lemma_exact_identities: analytical vs empirical wedge moments for d=2 and d=3.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict

import numpy as np
from scipy import special, stats

from gradient_wedge_guard import (
    fit_additive_sim_1d,
    gradient_wedge_antisym_test,
)

RESULTS_PATH = (
    Path(__file__).resolve().parent.parent
    / "results"
    / "g7b_formal_verification.json"
)


def cp_summary(k: int, n: int) -> Dict[str, float]:
    lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k))
    u95 = 1.0 if k == n else float(stats.beta.ppf(0.95, k + 1, n - k))
    bp = float(stats.binomtest(k, n, 0.05, alternative="greater").pvalue)
    return {
        "k": int(k),
        "n": int(n),
        "rate": float(k / n),
        "ci_low": lo,
        "ci_high": hi,
        "upper_95": u95,
        "binom_p_gt_005": bp,
    }


def _sample_corr_pairs(rng: np.random.Generator, n: int, d: int, rho: float) -> tuple[np.ndarray, np.ndarray]:
    """Sample (zi, zj) in R^d with Cov(zi_a, zj_a) = rho and independent coordinates a != b."""
    zi = rng.normal(size=(n, d))
    eps = rng.normal(size=(n, d))
    zj = rho * zi + math.sqrt(max(0.0, 1.0 - rho * rho)) * eps
    return zi, zj


def _fit_unprojected_naive_logit(zi: np.ndarray, zj: np.ndarray, y: np.ndarray) -> float:
    """Broken comparator: linear-index logistic regression WITHOUT spline link or W_ij guard."""
    from scipy import optimize
    from gradient_wedge_guard import antisymmetric_basis, _poly_1d_features, sandwich_wald_pval

    X1, _, _ = _poly_1d_features(zi, zj, poly_deg=1)
    n_f = X1.shape[1]

    def obj(b: np.ndarray):
        sc = np.clip(X1 @ b, -30.0, 30.0)
        pr = special.expit(sc)
        nll = -float(np.sum(y * np.log(np.clip(pr, 1e-12, 1.0)) + (1.0 - y) * np.log(np.clip(1.0 - pr, 1e-12, 1.0))))
        return nll, X1.T @ (pr - y)

    b_hat = optimize.minimize(obj, np.zeros(n_f), jac=True, method="BFGS").x
    r_logit = y - special.expit(np.clip(X1 @ b_hat, -30.0, 30.0))
    X1_q, _, _ = _poly_1d_features(zi, zj, poly_deg=2)
    A, _ = antisymmetric_basis(zi, zj)
    X_full = np.hstack([X1_q, A])
    test_cols = np.arange(X1_q.shape[1], X1_q.shape[1] + A.shape[1])
    pval, _, _, _, _, _ = sandwich_wald_pval(X_full, r_logit, test_cols)
    return pval


def run_d2_correlated_wind_helicity(rng: np.random.Generator, n_reps: int = 100) -> Dict:
    """d=2 correlated vector fields (rho=0.6) under plateau-sigmoid link."""
    n = 7000
    naive_lin_rej = 0
    spline_nolink_rej = 0
    logit_nowedge_rej = 0
    rem_null_rej = 0
    rem_power_rej = 0

    for _ in range(n_reps):
        zi, zj = _sample_corr_pairs(rng, n, d=2, rho=0.6)
        eta = 2.2 * (zi[:, 0] + zj[:, 1])
        p_plat = 0.02 + 0.55 * special.expit(3.5 * (eta - 1.2))
        y = (rng.random(n) < p_plat).astype(np.float64)

        if gradient_wedge_antisym_test(zi, zj, y, poly_deg=1, use_sim_link=False, project_wedge=False)["pval"] < 0.05:
            naive_lin_rej += 1
        if gradient_wedge_antisym_test(zi, zj, y, poly_deg=3, use_sim_link=False, project_wedge=False)["pval"] < 0.05:
            spline_nolink_rej += 1
        if _fit_unprojected_naive_logit(zi, zj, y) < 0.05:
            logit_nowedge_rej += 1
        if gradient_wedge_antisym_test(zi, zj, y, family="binary", poly_deg=2, use_sim_link=True, project_wedge=True)["pval"] < 0.05:
            rem_null_rej += 1

        # Plant genuine 2D helicity 0.45*(zi_0*zj_1 - zi_1*zj_0)
        eta_a = eta + 0.45 * (zi[:, 0] * zj[:, 1] - zi[:, 1] * zj[:, 0])
        p_plat_a = 0.02 + 0.55 * special.expit(3.5 * (eta_a - 1.2))
        y_a = (rng.random(n) < p_plat_a).astype(np.float64)
        if gradient_wedge_antisym_test(zi, zj, y_a, family="binary", poly_deg=2, use_sim_link=True, project_wedge=True)["pval"] < 0.05:
            rem_power_rej += 1

    return {
        "naive_linear1d_null": cp_summary(naive_lin_rej, n_reps),
        "broken_1d_poly3_nolink_null": cp_summary(spline_nolink_rej, n_reps),
        "broken_logit_nowedge_null": cp_summary(logit_nowedge_rej, n_reps),
        "remedy_sim_wedge_null": cp_summary(rem_null_rej, n_reps),
        "remedy_sim_wedge_power_helicity": cp_summary(rem_power_rej, n_reps),
    }


def run_d3_rotating_dipole_nonlinear_1d(rng: np.random.Generator, n_reps: int = 100) -> Dict:
    """d=3 correlated (rho=0.5) with nonlinear quadratic 1D potentials + plateau-sigmoid."""
    n = 7000
    naive_lin_rej = 0
    spline_nolink_rej = 0
    logit_nowedge_rej = 0
    rem_null_rej = 0
    rem_power_aligned_rej = 0
    rem_power_orth_rej = 0

    for _ in range(n_reps):
        zi, zj = _sample_corr_pairs(rng, n, d=3, rho=0.5)
        f_i = 1.8 * zi[:, 0] + 0.35 * (zi[:, 0] ** 2)
        f_j = 1.8 * zj[:, 1] + 0.35 * (zj[:, 1] ** 2)
        eta = f_i + f_j
        p_plat = 0.02 + 0.55 * special.expit(3.5 * (eta - 2.2))
        y = (rng.random(n) < p_plat).astype(np.float64)

        if gradient_wedge_antisym_test(zi, zj, y, poly_deg=1, use_sim_link=False, project_wedge=False)["pval"] < 0.05:
            naive_lin_rej += 1
        if gradient_wedge_antisym_test(zi, zj, y, poly_deg=3, use_sim_link=False, project_wedge=False)["pval"] < 0.05:
            spline_nolink_rej += 1
        if _fit_unprojected_naive_logit(zi, zj, y) < 0.05:
            logit_nowedge_rej += 1
        if gradient_wedge_antisym_test(zi, zj, y, family="binary", poly_deg=2, use_sim_link=True, project_wedge=True)["pval"] < 0.05:
            rem_null_rej += 1

        # Power (a): genuine torque ALONG u_i x u_j (0,1)
        eta_al = eta + 0.50 * (zi[:, 0] * zj[:, 1] - zi[:, 1] * zj[:, 0])
        y_al = (rng.random(n) < (0.02 + 0.55 * special.expit(3.5 * (eta_al - 2.2)))).astype(np.float64)
        if gradient_wedge_antisym_test(zi, zj, y_al, family="binary", poly_deg=2, use_sim_link=True, project_wedge=True)["pval"] < 0.05:
            rem_power_aligned_rej += 1

        # Power (b): genuine torque ORTHOGONAL to u_i x u_j (1,2)
        eta_or = eta + 0.45 * (zi[:, 1] * zj[:, 2] - zi[:, 2] * zj[:, 1])
        y_or = (rng.random(n) < (0.02 + 0.55 * special.expit(3.5 * (eta_or - 2.2)))).astype(np.float64)
        if gradient_wedge_antisym_test(zi, zj, y_or, family="binary", poly_deg=2, use_sim_link=True, project_wedge=True)["pval"] < 0.05:
            rem_power_orth_rej += 1

    return {
        "naive_linear1d_null": cp_summary(naive_lin_rej, n_reps),
        "broken_1d_poly3_nolink_null": cp_summary(spline_nolink_rej, n_reps),
        "broken_logit_nowedge_null": cp_summary(logit_nowedge_rej, n_reps),
        "remedy_sim_wedge_null": cp_summary(rem_null_rej, n_reps),
        "remedy_sim_wedge_power_aligned": cp_summary(rem_power_aligned_rej, n_reps),
        "remedy_sim_wedge_power_orth": cp_summary(rem_power_orth_rej, n_reps),
    }


def run_d3_continuous_exp_link(rng: np.random.Generator, n_reps: int = 100) -> Dict:
    """d=3 continuous outcome under convex exponential link Y = exp(0.65*eta) + eps."""
    n = 4000
    naive_lin_rej = 0
    spline_nolink_rej = 0
    rem_null_rej = 0
    rem_power_rej = 0

    for _ in range(n_reps):
        zi, zj = _sample_corr_pairs(rng, n, d=3, rho=0.4)
        eta = 0.65 * (zi[:, 0] + zj[:, 1])
        y = np.exp(eta) + rng.normal(0.0, 1.0, size=n)

        if gradient_wedge_antisym_test(zi, zj, y, family="continuous", poly_deg=1, use_sim_link=False, project_wedge=False)["pval"] < 0.05:
            naive_lin_rej += 1
        if gradient_wedge_antisym_test(zi, zj, y, family="continuous", poly_deg=3, use_sim_link=False, project_wedge=False)["pval"] < 0.05:
            spline_nolink_rej += 1
        if gradient_wedge_antisym_test(zi, zj, y, family="continuous", poly_deg=2, use_sim_link=True, project_wedge=True)["pval"] < 0.05:
            rem_null_rej += 1

        eta_a = eta + 0.25 * (zi[:, 1] * zj[:, 2] - zi[:, 2] * zj[:, 1])
        y_a = np.exp(eta_a) + rng.normal(0.0, 1.0, size=n)
        if gradient_wedge_antisym_test(zi, zj, y_a, family="continuous", poly_deg=2, use_sim_link=True, project_wedge=True)["pval"] < 0.05:
            rem_power_rej += 1

    return {
        "naive_linear1d_null": cp_summary(naive_lin_rej, n_reps),
        "broken_1d_poly3_nolink_null": cp_summary(spline_nolink_rej, n_reps),
        "remedy_continuous_sim_wedge_null": cp_summary(rem_null_rej, n_reps),
        "remedy_continuous_sim_wedge_power": cp_summary(rem_power_rej, n_reps),
    }


def run_d3_clustered_repeated_blocks(rng: np.random.Generator, n_reps: int = 100) -> Dict:
    """d=3 clustered repeated observations (G=80 clusters x 50 obs/cluster) with within-cluster correlation."""
    n_clusters = 80
    m_per = 50
    n = n_clusters * m_per
    cluster_ids = np.repeat(np.arange(n_clusters), m_per)

    unclustered_hc3_rej = 0
    clustered_cr3_rej = 0

    for _ in range(n_reps):
        # Cluster-level shared random effects on both predictors and outcome threshold
        c_zi = rng.normal(0.0, 0.75, size=(n_clusters, 3))[cluster_ids]
        c_zj = rng.normal(0.0, 0.75, size=(n_clusters, 3))[cluster_ids]
        zi = c_zi + rng.normal(0.0, 0.66, size=(n, 3))
        zj = c_zj + rng.normal(0.0, 0.66, size=(n, 3))
        # Cluster-level random intercept + correlated binary outcome
        u_clust = rng.normal(0.0, 0.8, size=n_clusters)[cluster_ids]
        eta = 1.6 * (zi[:, 0] + zj[:, 1]) + u_clust
        p_true = special.expit(eta - 0.8)
        # Induce intra-cluster residual correlation via shared cluster latent uniform
        u_out = rng.normal(size=n_clusters)[cluster_ids] * 0.7 + rng.normal(size=n) * 0.7
        y = (stats.norm.cdf(u_out) < p_true).astype(np.float64)

        if gradient_wedge_antisym_test(zi, zj, y, family="binary", poly_deg=2, use_sim_link=True, project_wedge=True, cluster_ids=None)["pval"] < 0.05:
            unclustered_hc3_rej += 1
        if gradient_wedge_antisym_test(zi, zj, y, family="binary", poly_deg=2, use_sim_link=True, project_wedge=True, cluster_ids=cluster_ids)["pval"] < 0.05:
            clustered_cr3_rej += 1

    return {
        "broken_unclustered_hc3_null": cp_summary(unclustered_hc3_rej, n_reps),
        "remedy_clustered_cr3_null": cp_summary(clustered_cr3_rej, n_reps),
    }


def run_stein_identities(rng: np.random.Generator) -> Dict:
    """Exact analytical Stein-lemma wedge moment vs MC on N=250,000 for d=2 and d=3."""
    b0 = -1.3
    alpha = 2.0
    sig2 = 2.0 * alpha * alpha
    e_g2 = -b0 / (math.sqrt(2.0 * math.pi) * ((1.0 + sig2) ** 1.5)) * math.exp(-(b0 * b0) / (2.0 * (1.0 + sig2)))
    analytic = (alpha * alpha) * e_g2

    out = {}
    for d in [2, 3]:
        zi = rng.normal(size=(250000, d))
        zj = rng.normal(size=(250000, d))
        p = stats.norm.cdf(b0 + alpha * (zi[:, 0] + zj[:, 1]))
        emp = float(np.mean(p * (zi[:, 0] * zj[:, 1] - zi[:, 1] * zj[:, 0])))
        out[f"d{d}"] = {"analytic": analytic, "empirical_mc": emp, "abs_diff": abs(analytic - emp)}
    return out


def run_scale_and_edge_checks(rng: np.random.Generator) -> Dict[str, bool]:
    """Verify scale invariance for continuous y, exact-fit safety, and input validation."""
    from gradient_wedge_guard import antisymmetric_basis

    zi = rng.normal(size=(1500, 3))
    zj = rng.normal(size=(1500, 3))
    y = 0.5 * (zi[:, 0] * zj[:, 1] - zi[:, 1] * zj[:, 0]) + rng.normal(scale=0.5, size=1500)
    r_unit = gradient_wedge_antisym_test(zi, zj, y, family="continuous")
    r_tiny = gradient_wedge_antisym_test(zi, zj, y * 1e-6, family="continuous")
    scale_inv_ok = (
        r_unit["df"] == 3
        and r_tiny["df"] == 3
        and abs(r_unit["chi2"] - r_tiny["chi2"]) < 1e-4 * max(1.0, r_unit["chi2"])
    )

    # Exact zero / exact additive outcome should safely return df=0, pval=1.0
    r_zero = gradient_wedge_antisym_test(zi, zj, np.zeros(1500), family="continuous")
    zero_safe = r_zero["df"] == 0 and r_zero["pval"] == 1.0

    # Validation checks on d < 2 and poly_deg < 1
    d1_raises = False
    try:
        antisymmetric_basis(zi[:, :1], zj[:, :1])
    except ValueError:
        d1_raises = True

    deg0_raises = False
    try:
        gradient_wedge_antisym_test(zi, zj, y, family="continuous", poly_deg=0)
    except ValueError:
        deg0_raises = True

    return {
        "continuous_y_scale_invariance": bool(scale_inv_ok),
        "zero_outcome_safe": bool(zero_safe),
        "d_lt_2_raises": bool(d1_raises),
        "poly_deg_lt_1_raises": bool(deg0_raises),
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261207)

    res = {
        "meta": {"script": "test_gradient_wedge_guard.py", "seed": 20261207},
        "stein_identities": run_stein_identities(rng),
        "d2_correlated_wind_helicity": run_d2_correlated_wind_helicity(rng, n_reps=100),
        "d3_rotating_dipole_nonlinear_1d": run_d3_rotating_dipole_nonlinear_1d(rng, n_reps=100),
        "d3_continuous_exp_link": run_d3_continuous_exp_link(rng, n_reps=100),
        "d3_clustered_repeated_blocks": run_d3_clustered_repeated_blocks(rng, n_reps=100),
    }

    def _cal(s: Dict[str, float]) -> bool:
        return s["binom_p_gt_005"] >= 0.05 and s["rate"] <= 0.075

    checks = {
        "stein_d2": res["stein_identities"]["d2"]["abs_diff"] < 0.01,
        "stein_d3": res["stein_identities"]["d3"]["abs_diff"] < 0.01,
        "d2_broken_fire": (
            res["d2_correlated_wind_helicity"]["naive_linear1d_null"]["rate"] > 0.90
            and res["d2_correlated_wind_helicity"]["broken_1d_poly3_nolink_null"]["rate"] > 0.90
            and res["d2_correlated_wind_helicity"]["broken_logit_nowedge_null"]["rate"] > 0.65
        ),
        "d2_remedy_cal": _cal(res["d2_correlated_wind_helicity"]["remedy_sim_wedge_null"]),
        "d2_remedy_power": res["d2_correlated_wind_helicity"]["remedy_sim_wedge_power_helicity"]["rate"] > 0.85,
        "d3_broken_fire": (
            res["d3_rotating_dipole_nonlinear_1d"]["naive_linear1d_null"]["rate"] > 0.90
            and res["d3_rotating_dipole_nonlinear_1d"]["broken_1d_poly3_nolink_null"]["rate"] > 0.90
            and res["d3_rotating_dipole_nonlinear_1d"]["broken_logit_nowedge_null"]["rate"] > 0.65
        ),
        "d3_remedy_cal": _cal(res["d3_rotating_dipole_nonlinear_1d"]["remedy_sim_wedge_null"]),
        "d3_remedy_power_aligned": res["d3_rotating_dipole_nonlinear_1d"]["remedy_sim_wedge_power_aligned"]["rate"] > 0.85,
        "d3_remedy_power_orth": res["d3_rotating_dipole_nonlinear_1d"]["remedy_sim_wedge_power_orth"]["rate"] > 0.85,
        "cont_broken_fire": (
            res["d3_continuous_exp_link"]["naive_linear1d_null"]["rate"] > 0.90
            and res["d3_continuous_exp_link"]["broken_1d_poly3_nolink_null"]["rate"] > 0.90
        ),
        "cont_remedy_cal": _cal(res["d3_continuous_exp_link"]["remedy_continuous_sim_wedge_null"]),
        "cont_remedy_power": res["d3_continuous_exp_link"]["remedy_continuous_sim_wedge_power"]["rate"] > 0.85,
        "clust_broken_inflates": res["d3_clustered_repeated_blocks"]["broken_unclustered_hc3_null"]["rate"] > 0.25,
        "clust_remedy_cal": _cal(res["d3_clustered_repeated_blocks"]["remedy_clustered_cr3_null"]),
    }
    checks.update(run_scale_and_edge_checks(rng))

    res["checks"] = checks
    res["all_passed"] = bool(all(checks.values()))
    res["elapsed_sec"] = float(time.perf_counter() - t0)

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(res, indent=2) + "\n")

    print(f"Elapsed: {res['elapsed_sec']:.2f}s | all_passed={res['all_passed']}")
    for k, v in checks.items():
        if not v:
            print(f"  FAIL CHECK: {k}")
    for sec in ["d2_correlated_wind_helicity", "d3_rotating_dipole_nonlinear_1d", "d3_continuous_exp_link", "d3_clustered_repeated_blocks"]:
        print(f"=== {sec} ===")
        for k, v in res[sec].items():
            print(f"  {k}: {v['k']}/{v['n']} = {v['rate']:.3f} (CP [{v['ci_low']:.3f}, {v['ci_high']:.3f}], u95={v['upper_95']:.3f}, bp={v['binom_p_gt_005']:.3f})")


if __name__ == "__main__":
    main()

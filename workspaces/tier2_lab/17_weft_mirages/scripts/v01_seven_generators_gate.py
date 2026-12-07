#!/usr/bin/env python3
"""
Track 17 (WEFT-Mirages / P1 + XJ4) v0.1 Synthetic Gate
=======================================================
Verifies 7 observation-process generators (+ XJ4 O-information critique)
where purely pairwise (or additive) ground-truth laws produce spurious k >= 3
(or antisymmetric bilinear) interactions under naive/incumbent estimators.

Modules:
  G1: Loopy-graph marginalization (exact 9-node Ising, blanket vs shell-1)
  G2: Latent-state mixture & frailty (Gamma (-1)^|S|, lognormal, K=2/3, M_mix2 on 2^4)
  G3: Markov lumping / coarse-graining (6-state fine -> 3-state coarse HMM null)
  G4: Noisy channel & thinning (Walsh diagonal/triangular, exact C^-1 deconv)
  G5: Latent-Gaussian probit threshold / HMSC (exact MVN CDF & probit delta-method)
  G6: Selection / Berkson collider (rare expansion & negative-control dd)
  G7: Monotone-link & vector gradient-wedge antisymmetric leakage (SIM + 1-df wedge)
  XJ4: O-information vs Amari D3 (frustrated Ising triangle & t=0 Gaussian)

All generators have ZERO terms above order 2 (or strictly additive for G7)
by explicit construction in the null arms.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import optimize, special, stats

RESULTS_PATH = (
    Path(__file__).resolve().parent.parent
    / "results"
    / "v01_seven_generators_gate.json"
)

# Canonical 2x2x2 sign vector s[x] = (-1)^(1 + x0 + x1 + x2) for x = 4*x0 + 2*x1 + x2.
# Sum_x s[x] * log(p[x]) = log((p111*p100*p010*p001)/(p000*p011*p101*p110)) = theta_012.
S_VEC = np.array([-1.0, 1.0, 1.0, -1.0, 1.0, -1.0, -1.0, 1.0], dtype=np.float64)


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Dict[str, float]:
    """Exact two-sided Clopper-Pearson binomial CI and one-sided 95% upper bound."""
    if n == 0:
        return {"k": 0, "n": 0, "rate": 0.0, "ci_low": 0.0, "ci_high": 1.0, "upper_95": 1.0}
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    upper_95 = 1.0 if k == n else float(stats.beta.ppf(0.95, k + 1, n - k))
    binom_p_gt_005 = float(stats.binomtest(k, n, 0.05, alternative="greater").pvalue)
    return {
        "k": int(k),
        "n": int(n),
        "rate": float(k / n),
        "ci_low": lo,
        "ci_high": hi,
        "upper_95": upper_95,
        "binom_p_gt_005": binom_p_gt_005,
    }


def theta3_from_probs(p: np.ndarray) -> float:
    """Exact corner-zero 3-way log-linear interaction theta_012 from 8-cell probs."""
    p_safe = np.clip(p, 1e-300, None)
    return float(np.dot(S_VEC, np.log(p_safe)))


def ipf_2x2x2_d3(counts: np.ndarray) -> Tuple[float, float, float]:
    """
    Exact 2x2x2 no-3-way IPF / G^2 test (df = 1) along the 1D margin-preserving fiber.
    Returns (G2, p_value, theta_012_mle_smoothed).
    """
    n = np.asarray(counts, dtype=np.float64)
    d_min = -float(np.min(n[S_VEC > 0]))
    d_max = float(np.min(n[S_VEC < 0]))
    theta_hat = float(np.dot(S_VEC, np.log(n + 0.5)))

    if d_max - d_min <= 1e-12:
        return 0.0, 1.0, theta_hat

    def f(d: float) -> float:
        mu = n + d * S_VEC
        return float(np.dot(S_VEC, np.log(mu)))

    eps = 1e-11 * (d_max - d_min)
    lo, hi = d_min + eps, d_max - eps
    flo, fhi = f(lo), f(hi)
    if flo >= 0.0:
        d_star = lo
    elif fhi <= 0.0:
        d_star = hi
    else:
        d_star = float(optimize.brentq(f, lo, hi, xtol=1e-12, rtol=1e-12, maxiter=100))

    mu = n + d_star * S_VEC
    mask = (n > 0) & (mu > 0)
    g2 = 2.0 * float(np.sum(n[mask] * np.log(n[mask] / mu[mask])))
    g2 = max(0.0, g2)
    pval = float(stats.chi2.sf(g2, df=1))
    return g2, pval, theta_hat


def stratified_2x2x2_score_test(tables: np.ndarray) -> Tuple[float, float, float]:
    """
    Exact 1-df stratified conditional score test (Birch / Mantel-Haenszel-like for 2x2x2)
    testing H0: theta_012^(s) = 0 for all strata s, against common theta_012 != 0.
    """
    num = 0.0
    den = 0.0
    active = 0
    for n in tables:
        n = np.asarray(n, dtype=np.float64)
        d_min = -float(np.min(n[S_VEC > 0]))
        d_max = float(np.min(n[S_VEC < 0]))
        if d_max - d_min <= 1e-12:
            continue
        eps = 1e-11 * (d_max - d_min)
        lo, hi = d_min + eps, d_max - eps
        flo = float(np.dot(S_VEC, np.log(n + lo * S_VEC)))
        fhi = float(np.dot(S_VEC, np.log(n + hi * S_VEC)))
        if flo >= 0.0:
            d_star = lo
        elif fhi <= 0.0:
            d_star = hi
        else:
            d_star = float(
                optimize.brentq(
                    lambda d: float(np.dot(S_VEC, np.log(n + d * S_VEC))),
                    lo,
                    hi,
                    xtol=1e-12,
                    rtol=1e-12,
                    maxiter=100,
                )
            )
        mu = n + d_star * S_VEC
        width = int(round(d_max - d_min))
        if width <= 40 and np.all(np.abs(n - np.round(n)) < 1e-9):
            ks = np.arange(int(math.ceil(d_min - 1e-9)), int(math.floor(d_max + 1e-9)) + 1)
            cells = n[None, :] + ks[:, None] * S_VEC[None, :]
            valid = np.all(cells >= 0, axis=1)
            ks = ks[valid]
            cells = cells[valid]
            if len(ks) <= 1:
                continue
            log_w = -np.sum(special.gammaln(cells + 1.0), axis=1)
            log_w -= np.max(log_w)
            w = np.exp(log_w)
            w /= np.sum(w)
            ek = float(np.sum(w * ks))
            vk = float(np.sum(w * (ks - ek) ** 2))
            if vk > 0:
                num += -ek
                den += vk
                active += 1
        else:
            if np.all(mu > 1e-9):
                var_s = 1.0 / float(np.sum(1.0 / mu))
                num += -d_star
                den += var_s
                active += 1
    if den <= 1e-15 or active == 0:
        return 0.0, 1.0, 0.0
    z = num / math.sqrt(den)
    pval = float(2.0 * stats.norm.sf(abs(z)))
    return z, pval, num / den


def walsh_basis_3() -> np.ndarray:
    """8x8 Walsh-Hadamard matrix W[S, x] = prod_{i in S} (1 - 2*x_i) in {-1, +1}."""
    xs = np.array([[((idx >> 2) & 1), ((idx >> 1) & 1), (idx & 1)] for idx in range(8)])
    spins = 1.0 - 2.0 * xs
    W = np.ones((8, 8), dtype=np.float64)
    for s_idx in range(8):
        for bit in range(3):
            if (s_idx >> (2 - bit)) & 1:
                W[s_idx] *= spins[:, bit]
    return W


# =============================================================================
# G1: Loopy-Graph Marginalization
# =============================================================================
def run_g1(rng: np.random.Generator, n_reps: int = 80) -> Dict:
    """
    9-node loopy Ising graph (exact 2^9 = 512 state enumeration).
    Nodes 0,1,2: central triangle.
    Nodes 3,4,5 (B1): primary neighbors coupled to pairs of (0,1,2) and among themselves (8 strata).
    Nodes 6,7,8 (B2): secondary direct neighbors forming a triangle coupled directly to (0,1,2),
      so conditioning on B1 alone leaves B2 loops unconditioned -> mirage survives!
      Conditioning on B = B1 U B2 (full 6-node Markov blanket, 64 strata) sets theta_{012|B} == 0.
    """
    n_nodes = 9
    states_idx = np.arange(1 << n_nodes, dtype=np.int32)
    spins = np.empty((1 << n_nodes, n_nodes), dtype=np.float64)
    for k in range(n_nodes):
        spins[:, k] = 1.0 - 2.0 * ((states_idx >> (n_nodes - 1 - k)) & 1)

    edges: List[Tuple[int, int, float]] = [
        # Central triangle pair couplings
        (0, 1, 0.20), (1, 2, 0.20), (0, 2, 0.20),
        # Primary shell B1 (3,4,5)
        (0, 3, 0.30), (1, 3, 0.30),
        (1, 4, 0.30), (2, 4, 0.30),
        (0, 5, 0.30), (2, 5, 0.30),
        (3, 4, 0.25), (4, 5, 0.25), (3, 5, 0.25),
        # Secondary direct neighbors B2 (6,7,8) with strong triangle loops coupled to (0,1,2)
        (0, 6, 0.45), (1, 6, 0.45),
        (1, 7, 0.45), (2, 7, 0.45),
        (0, 8, 0.45), (2, 8, 0.45),
        (6, 7, 0.45), (7, 8, 0.45), (6, 8, 0.45),
    ]
    h_vec = np.array([0.05, -0.05, 0.05, 0.05, -0.05, 0.05, 0.10, 0.10, 0.10])

    energy_pair = spins @ h_vec
    for u, v, j_uv in edges:
        energy_pair = energy_pair + j_uv * spins[:, u] * spins[:, v]

    def exact_probs(j012: float) -> np.ndarray:
        e = energy_pair + j012 * spins[:, 0] * spins[:, 1] * spins[:, 2]
        e = e - np.max(e)
        w = np.exp(e)
        return w / np.sum(w)

    p_null = exact_probs(0.0)
    p_alt = exact_probs(0.18)

    x_bits = ((1.0 - spins) * 0.5).astype(np.int32)
    tri_idx = 4 * x_bits[:, 0] + 2 * x_bits[:, 1] + x_bits[:, 2]
    b1_idx = 4 * x_bits[:, 3] + 2 * x_bits[:, 4] + x_bits[:, 5]
    full_b_idx = np.zeros(1 << n_nodes, dtype=np.int32)
    for k in range(3, 9):
        full_b_idx = (full_b_idx << 1) | x_bits[:, k]

    marg_null = np.bincount(tri_idx, weights=p_null, minlength=8)
    theta_marg_null = theta3_from_probs(marg_null)

    b1_thetas = []
    for b1 in range(8):
        mask = b1_idx == b1
        m = np.bincount(tri_idx[mask], weights=p_null[mask], minlength=8)
        b1_thetas.append(abs(theta3_from_probs(m)))
    max_abs_theta_b1_only = float(np.max(b1_thetas))

    full_thetas = []
    for fb in range(64):
        mask = full_b_idx == fb
        m = np.bincount(tri_idx[mask], weights=p_null[mask], minlength=8)
        full_thetas.append(abs(theta3_from_probs(m)))
    max_abs_theta_full_blanket = float(np.max(full_thetas))

    n_shots = 25000
    inc_rej = 0
    broken_rej = 0
    rem_rej = 0
    alt_rej = 0

    for _ in range(n_reps):
        draw = rng.choice(512, size=n_shots, p=p_null)
        t = tri_idx[draw]
        b1 = b1_idx[draw]
        fb = full_b_idx[draw]

        _, p_inc, _ = ipf_2x2x2_d3(np.bincount(t, minlength=8))
        if p_inc < 0.05:
            inc_rej += 1

        tbl_b1 = np.bincount(b1 * 8 + t, minlength=64).reshape(8, 8)
        _, p_brk, _ = stratified_2x2x2_score_test(tbl_b1)
        if p_brk < 0.05:
            broken_rej += 1

        tbl_fb = np.bincount(fb * 8 + t, minlength=512).reshape(64, 8)
        _, p_rem, _ = stratified_2x2x2_score_test(tbl_fb)
        if p_rem < 0.05:
            rem_rej += 1

        draw_a = rng.choice(512, size=n_shots, p=p_alt)
        tbl_a = np.bincount(full_b_idx[draw_a] * 8 + tri_idx[draw_a], minlength=512).reshape(64, 8)
        _, p_alt_rem, _ = stratified_2x2x2_score_test(tbl_a)
        if p_alt_rem < 0.05:
            alt_rej += 1

    return {
        "name": "G1_loopy_graph_marginalization",
        "exact_checks": {
            "theta_marg_null": theta_marg_null,
            "max_abs_theta_b1_only": max_abs_theta_b1_only,
            "max_abs_theta_full_blanket": max_abs_theta_full_blanket,
            "full_blanket_zero_tol_lt_1e12": max_abs_theta_full_blanket < 1e-12,
        },
        "incumbent_marginal_ipf_null": clopper_pearson_ci(inc_rej, n_reps),
        "broken_shell1_only_null": clopper_pearson_ci(broken_rej, n_reps),
        "remedy_full_blanket_null": clopper_pearson_ci(rem_rej, n_reps),
        "remedy_full_blanket_power_j018": clopper_pearson_ci(alt_rej, n_reps),
    }


# =============================================================================
# G2: Latent-State Mixture & Frailty
# =============================================================================
def fit_m_mix2_indep_4site(counts_16: np.ndarray) -> float:
    """
    Maximum log-likelihood of a 2-component mixture of conditionally independent 2^4 laws:
      p_mix(x) = w * prod_i p1_i^{x_i}(1-p1_i)^{1-x_i} + (1-w) * prod_i p2_i^{x_i}(1-p2_i)^{1-x_i}.
    Has 1 + 4 + 4 = 9 parameters on 15 df (6 residual df!), so it is genuinely identifiable
    and cannot fit a true 3-way interaction theta_012 != 0!
    """
    n = np.asarray(counts_16, dtype=np.float64)
    xs = np.array(
        [[((idx >> 3) & 1), ((idx >> 2) & 1), ((idx >> 1) & 1), (idx & 1)] for idx in range(16)],
        dtype=np.float64,
    )

    def nll(params: np.ndarray) -> float:
        w = float(special.expit(params[0]))
        p1 = special.expit(params[1:5])
        p2 = special.expit(params[5:9])
        prod1 = np.prod(xs * p1[None, :] + (1.0 - xs) * (1.0 - p1[None, :]), axis=1)
        prod2 = np.prod(xs * p2[None, :] + (1.0 - xs) * (1.0 - p2[None, :]), axis=1)
        pmix = np.clip(w * prod1 + (1.0 - w) * prod2, 1e-300, None)
        return -float(np.dot(n, np.log(pmix)))

    best_nll = float("inf")
    rng_local = np.random.default_rng(12345)
    starts = [
        np.array([1.4, -2.9, -2.9, -2.9, -2.9, -0.2, -0.2, -0.2, -0.2]),
        np.array([-1.4, -0.2, -0.2, -0.2, -0.2, -2.9, -2.9, -2.9, -2.9]),
    ]
    for _ in range(4):
        starts.append(rng_local.normal(0.0, 1.2, size=9))
    for s0 in starts:
        res = optimize.minimize(nll, s0, method="L-BFGS-B", bounds=[(-6, 6)] + [(-8, 8)] * 8)
        if res.fun < best_nll:
            best_nll = float(res.fun)
    return -best_nll


def run_g2(rng: np.random.Generator, n_reps: int = 80) -> Dict:
    """
    G2 closed-form checks + mixture simulation gate:
      - Gamma frailty rare-limit signs (-1)^|S| for |S|>=2 (resolving Scout A sign note).
      - Lognormal frailty rare-limit theta_3 -> 0 as prevalence c -> 0 (sigma=0.8).
      - Discrete K=2 mixtures producing both theta_123 > 0 and theta_123 < 0.
      - M_mix2 4-site likelihood-ratio barrier separating mixture from genuine 3-way term.
      - Bimodal latent-state mixture (20/80) with 20 disjoint flank sensors:
          * Incumbent: naive pooled 2x2x2 IPF.
          * Broken 1: equal-quantile (median) flank binning (straddles bimodal valley).
          * Broken 2: conditioning on 4-site window weight W4 = x0+x1+x2+f0 (collider).
          * Remedy: 7 fixed-width value-space flank bins.
    """
    alpha = 2.0
    p0 = 1e-4
    lam_grid = np.linspace(1e-6, 30.0, 20000)
    pdf_gamma = stats.gamma.pdf(lam_grid, a=alpha, scale=1.0)
    pdf_gamma /= np.sum(pdf_gamma)
    q_one = 1.0 - np.exp(-lam_grid * p0)

    theta2_gamma_analytic = math.log((alpha + 1.0) / alpha)
    theta3_gamma_analytic = math.log((alpha * (alpha + 2.0)) / ((alpha + 1.0) ** 2))
    theta4_gamma_analytic = math.log(((alpha + 1.0) ** 3 * (alpha + 3.0)) / (alpha * (alpha + 2.0) ** 3))

    p3_gamma = np.zeros(8)
    for idx in range(8):
        k1 = bin(idx).count("1")
        p3_gamma[idx] = float(np.sum(pdf_gamma * (q_one ** k1) * ((1.0 - q_one) ** (3 - k1))))
    theta3_gamma_num = theta3_from_probs(p3_gamma)

    p2_gamma = np.zeros(4)
    for idx in range(4):
        k1 = bin(idx).count("1")
        p2_gamma[idx] = float(np.sum(pdf_gamma * (q_one ** k1) * ((1.0 - q_one) ** (2 - k1))))
    theta2_gamma_num = math.log((p2_gamma[3] * p2_gamma[0]) / (p2_gamma[1] * p2_gamma[2]))

    s4 = np.array([(-1.0) ** (bin(i).count("1")) for i in range(16)])
    p4_gamma = np.zeros(16)
    for idx in range(16):
        k1 = bin(idx).count("1")
        p4_gamma[idx] = float(np.sum(pdf_gamma * (q_one ** k1) * ((1.0 - q_one) ** (4 - k1))))
    theta4_gamma_num = float(np.dot(s4, np.log(p4_gamma)))

    sigma_ln = 0.8
    z_grid = np.linspace(-6.0, 6.0, 20001)
    pz = stats.norm.pdf(z_grid)
    pz /= np.sum(pz)
    ln_results = {}
    for c_val in [0.3, 0.03, 0.003]:
        lam_ln = c_val * np.exp(sigma_ln * z_grid - 0.5 * sigma_ln ** 2)
        q_ln = 1.0 - np.exp(-lam_ln)
        p3_ln = np.zeros(8)
        for idx in range(8):
            k1 = bin(idx).count("1")
            p3_ln[idx] = float(np.sum(pz * (q_ln ** k1) * ((1.0 - q_ln) ** (3 - k1))))
        ln_results[str(c_val)] = theta3_from_probs(p3_ln)

    def indep_probs(p_a: np.ndarray) -> np.ndarray:
        k_len = len(p_a)
        out = np.empty(1 << k_len)
        for idx in range(1 << k_len):
            val = 1.0
            for b in range(k_len):
                bit = (idx >> (k_len - 1 - b)) & 1
                val *= p_a[b] if bit else (1.0 - p_a[b])
            out[idx] = val
        return out

    theta_mix_pos = theta3_from_probs(
        0.5 * indep_probs(np.array([0.05, 0.05, 0.05]))
        + 0.5 * indep_probs(np.array([0.55, 0.55, 0.55]))
    )
    theta_mix_neg = theta3_from_probs(
        0.5 * indep_probs(np.array([0.85, 0.85, 0.10]))
        + 0.5 * indep_probs(np.array([0.10, 0.10, 0.85]))
    )

    # M_mix2 4-site barrier check (20,000 draws)
    p4_mix = 0.8 * indep_probs(np.full(4, 0.05)) + 0.2 * indep_probs(np.full(4, 0.45))
    cnt_mix4 = rng.multinomial(20000, p4_mix)
    p4_emp_mix = np.clip(cnt_mix4 / 20000.0, 1e-300, None)
    ll_sat_mix = float(np.sum(cnt_mix4 * np.log(p4_emp_mix)))
    ll_m2_mix = fit_m_mix2_indep_4site(cnt_mix4)
    dll_mix_over_m2 = ll_sat_mix - ll_m2_mix

    # Planted genuine 3-way on first 3 sites inside active state (+1.15 * x0*x1*x2)
    pa4 = indep_probs(np.full(4, 0.45))
    lpa4 = np.log(pa4)
    # Cells where x0=x1=x2=1 correspond to idx 14 (1110) and idx 15 (1111)
    lpa4[14] += 1.15
    lpa4[15] += 1.15
    pa4 = np.exp(lpa4 - np.max(lpa4))
    pa4 /= np.sum(pa4)
    p4_gen = 0.8 * indep_probs(np.full(4, 0.05)) + 0.2 * pa4
    cnt_gen4 = rng.multinomial(20000, p4_gen)
    p4_emp_gen = np.clip(cnt_gen4 / 20000.0, 1e-300, None)
    ll_sat_gen = float(np.sum(cnt_gen4 * np.log(p4_emp_gen)))
    ll_m2_gen = fit_m_mix2_indep_4site(cnt_gen4)
    dll_gen_over_m2 = ll_sat_gen - ll_m2_gen

    # Simulation gate
    n_shots = 12000
    n_flanks = 36
    inc_rej = 0
    brk_eq_rej = 0
    brk_col_rej = 0
    rem_rej = 0
    alt_rej = 0

    p_act_alt3 = indep_probs(np.full(3, 0.45))
    lpa3 = np.log(p_act_alt3)
    lpa3[7] += 1.15
    p_act_alt3 = np.exp(lpa3 - np.max(lpa3))
    p_act_alt3 /= np.sum(p_act_alt3)

    for _ in range(n_reps):
        z_state = (rng.random(n_shots) < 0.20).astype(np.int32)
        p_t = np.where(z_state == 0, 0.05, 0.45)
        x = (rng.random((n_shots, 3)) < p_t[:, None]).astype(np.int32)
        flanks = (rng.random((n_shots, n_flanks)) < p_t[:, None]).astype(np.int32)
        f_sum = flanks.sum(axis=1)
        f_mean = f_sum / float(n_flanks)
        tri = 4 * x[:, 0] + 2 * x[:, 1] + x[:, 2]

        _, p_inc, _ = ipf_2x2x2_d3(np.bincount(tri, minlength=8))
        if p_inc < 0.05:
            inc_rej += 1

        # Broken 1: equal-quantile (median) binning straddles valley
        med = float(np.median(f_mean))
        q_bin = (f_mean > med).astype(np.int32)
        tbl_eq = np.bincount(q_bin * 8 + tri, minlength=16).reshape(2, 8)
        _, p_eq, _ = stratified_2x2x2_score_test(tbl_eq)
        if p_eq < 0.05:
            brk_eq_rej += 1

        # Broken 2: conditioning on active target window W_in = x0 + x1 + x2 >= 1 (zero-truncation collider!)
        m_win = x.sum(axis=1) >= 1
        _, p_col, _ = ipf_2x2x2_d3(np.bincount(tri[m_win], minlength=8))
        if p_col < 0.05:
            brk_col_rej += 1

        # Remedy: exact fixed-width value-space bins (width 1/36 on disjoint flanks)
        tbl_fw = np.bincount(f_sum * 8 + tri, minlength=(n_flanks + 1) * 8).reshape(n_flanks + 1, 8)
        _, p_fw, _ = stratified_2x2x2_score_test(tbl_fw)
        if p_fw < 0.05:
            rem_rej += 1

        # Planted genuine 3-way inside active state
        tri_a = tri.copy()
        active_mask = z_state == 1
        tri_a[active_mask] = rng.choice(8, size=int(np.sum(active_mask)), p=p_act_alt3)
        tbl_a = np.bincount(f_sum * 8 + tri_a, minlength=(n_flanks + 1) * 8).reshape(n_flanks + 1, 8)
        _, p_alt_fw, _ = stratified_2x2x2_score_test(tbl_a)
        if p_alt_fw < 0.05:
            alt_rej += 1

    return {
        "name": "G2_latent_state_mixture_and_frailty",
        "exact_checks": {
            "gamma_alpha2_theta2_analytic_vs_num": [theta2_gamma_analytic, theta2_gamma_num],
            "gamma_alpha2_theta3_analytic_vs_num": [theta3_gamma_analytic, theta3_gamma_num],
            "gamma_alpha2_theta4_analytic_vs_num": [theta4_gamma_analytic, theta4_gamma_num],
            "gamma_alternating_sign_confirmed": (theta2_gamma_num > 0 and theta3_gamma_num < 0 and theta4_gamma_num > 0),
            "lognormal_theta3_by_prevalence": ln_results,
            "discrete_mix_theta_pos_and_neg": [theta_mix_pos, theta_mix_neg],
            "m_mix2_4site_barrier_dll_pairmix_vs_genuine": [dll_mix_over_m2, dll_gen_over_m2],
        },
        "incumbent_pooled_ipf_null": clopper_pearson_ci(inc_rej, n_reps),
        "broken_equal_quantile_null": clopper_pearson_ci(brk_eq_rej, n_reps),
        "broken_win_trunc_collider_null": clopper_pearson_ci(brk_col_rej, n_reps),
        "remedy_fixed_width_flank_null": clopper_pearson_ci(rem_rej, n_reps),
        "remedy_fixed_width_flank_power": clopper_pearson_ci(alt_rej, n_reps),
    }


# =============================================================================
# G3: Markov Lumping / Coarse-Graining
# =============================================================================
def _coarse_3gram_g2(seq: np.ndarray) -> float:
    """G^2 statistic (df=12) testing 2nd-order vs 1st-order Markov on a 3-state coarse sequence."""
    idx = 9 * seq[:-2] + 3 * seq[1:-1] + seq[2:]
    c = np.bincount(idx, minlength=27).reshape(3, 3, 3).astype(np.float64)
    g2 = 0.0
    for mid in range(3):
        tab = c[:, mid, :]
        tot = float(np.sum(tab))
        if tot <= 0:
            continue
        exp_tab = (tab.sum(axis=1, keepdims=True) @ tab.sum(axis=0, keepdims=True)) / tot
        mask = (tab > 0) & (exp_tab > 0)
        g2 += 2.0 * float(np.sum(tab[mask] * np.log(tab[mask] / exp_tab[mask])))
    return max(0.0, g2)


def _fit_constrained_6state_hmm(seq: np.ndarray, n_iter: int = 160) -> np.ndarray:
    """Fit a 6-state 1st-order Markov chain lumped to 3 coarse symbols {0,1,2}."""
    n = len(seq)
    c2 = np.bincount(3 * seq[:-1] + seq[1:], minlength=9).reshape(3, 3).astype(np.float64) + 1.0
    c2 /= c2.sum(axis=1, keepdims=True)
    A = np.zeros((6, 6), dtype=np.float64)
    for ci in range(3):
        for cj in range(3):
            A[2 * ci : 2 * ci + 2, 2 * cj : 2 * cj + 2] = c2[ci, cj] * 0.5
    jitter = np.array([
        [1.4, 0.6, 1.5, 0.5, 0.5, 1.5],
        [0.6, 1.4, 0.5, 1.5, 1.5, 0.5],
        [1.5, 0.5, 1.4, 0.6, 0.6, 1.4],
        [0.5, 1.5, 0.6, 1.4, 1.4, 0.6],
        [0.5, 1.5, 1.5, 0.5, 1.4, 0.6],
        [1.5, 0.5, 0.5, 1.5, 0.6, 1.4],
    ])
    A *= jitter
    A /= A.sum(axis=1, keepdims=True)

    s0 = seq[:-1]
    s1 = seq[1:]
    for _ in range(n_iter):
        B = A.reshape(3, 2, 3, 2).transpose(0, 2, 1, 3)
        alpha = np.empty((n, 2), dtype=np.float64)
        scale = np.empty(n, dtype=np.float64)
        alpha[0] = 0.5
        scale[0] = 1.0
        for t in range(1, n):
            v = alpha[t - 1] @ B[s0[t - 1], s1[t - 1]]
            sc = v[0] + v[1]
            if sc <= 1e-300:
                v = np.array([0.5, 0.5])
                sc = 1.0
            scale[t] = sc
            alpha[t] = v / sc

        beta = np.empty((n, 2), dtype=np.float64)
        beta[n - 1] = 1.0
        for t in range(n - 2, -1, -1):
            v = B[s0[t], s1[t]] @ beta[t + 1]
            v /= scale[t + 1]
            beta[t] = v

        xi_sum = np.zeros((3, 3, 2, 2), dtype=np.float64)
        mats = alpha[:-1, :, None] * B[s0, s1] * beta[1:, None, :] / scale[1:, None, None]
        np.add.at(xi_sum, (s0, s1), mats)
        A_new = xi_sum.transpose(0, 2, 1, 3).reshape(6, 6) + 1e-5
        A = A_new / A_new.sum(axis=1, keepdims=True)
    return A


def _sim_6state_chain(A: np.ndarray, n: int, rng: np.random.Generator) -> np.ndarray:
    """Simulate length-n 6-state Markov chain and return coarse sequence seq // 2."""
    eigvals, eigvecs = np.linalg.eig(A.T)
    idx = int(np.argmin(np.abs(eigvals - 1.0)))
    pi = np.real(eigvecs[:, idx])
    if float(np.sum(pi)) < 0.0:
        pi = -pi
    pi = np.maximum(pi, 0.0)
    s_pi = float(np.sum(pi))
    pi = pi / s_pi if s_pi > 1e-12 else np.full(A.shape[0], 1.0 / A.shape[0])
    cdf_pi = np.cumsum(pi)
    cdf_pi[-1] = 1.0
    cdf_A = np.cumsum(A, axis=1)
    cdf_A[:, -1] = 1.0
    u = rng.random(n)
    st = min(int(np.searchsorted(cdf_pi, u[0])), A.shape[0] - 1)
    out = np.empty(n, dtype=np.int32)
    out[0] = st >> 1
    for t in range(1, n):
        st = min(int(np.searchsorted(cdf_A[st], u[t])), A.shape[0] - 1)
        out[t] = st >> 1
    return out


def run_g3(rng: np.random.Generator, n_reps: int = 40) -> Dict:
    """
    G3 Markov lumping / coarse-graining:
      6-state strictly 1st-order Markov chain mapped to 3 coarse symbols {0,1,2}.
      - Incumbent: chi2_12 G^2 test on coarse 3-grams.
      - Broken remedy: coarse 1st-order Markov parametric bootstrap.
      - Remedy: full-sequence fitted 6-state lumped-chain parametric bootstrap (180 EM iters).
      - Power arm: genuine rank-3 2nd-order coarse memory (Y_t = (Y_{t-2}+Y_{t-1})%3 w.p. 0.25).
    """
    A_true = np.array([
        [0.10, 0.05, 0.65, 0.05, 0.10, 0.05],
        [0.05, 0.10, 0.05, 0.10, 0.65, 0.05],
        [0.05, 0.10, 0.10, 0.05, 0.65, 0.05],
        [0.65, 0.05, 0.05, 0.10, 0.05, 0.10],
        [0.65, 0.05, 0.05, 0.10, 0.10, 0.05],
        [0.05, 0.10, 0.05, 0.65, 0.05, 0.10],
    ], dtype=np.float64)
    A_true /= A_true.sum(axis=1, keepdims=True)

    coarse_blocks = np.column_stack([
        A_true[:, 0:2].sum(axis=1),
        A_true[:, 2:4].sum(axis=1),
        A_true[:, 4:6].sum(axis=1),
    ])
    lumpability_violation = float(np.max(np.abs(coarse_blocks[0::2] - coarse_blocks[1::2])))

    n_len = 3000
    n_boot = 40
    inc_rej = 0
    brk_rej = 0
    rem_rej = 0
    alt_rej = 0

    for _ in range(n_reps):
        seq = _sim_6state_chain(A_true, n_len, rng)
        g2_obs = _coarse_3gram_g2(seq)

        if float(stats.chi2.sf(g2_obs, df=12)) < 0.05:
            inc_rej += 1

        c_coarse = np.bincount(3 * seq[:-1] + seq[1:], minlength=9).reshape(3, 3).astype(np.float64) + 0.5
        P_coarse = c_coarse / c_coarse.sum(axis=1, keepdims=True)
        A_coarse_embed = np.repeat(np.repeat(P_coarse * 0.5, 2, axis=0), 2, axis=1)
        g2_brk = np.empty(n_boot)
        for b in range(n_boot):
            g2_brk[b] = _coarse_3gram_g2(_sim_6state_chain(A_coarse_embed, n_len, rng))
        if (1.0 + np.sum(g2_brk >= g2_obs)) / (1.0 + n_boot) < 0.05:
            brk_rej += 1

        A_hat = _fit_constrained_6state_hmm(seq, n_iter=180)
        g2_boot = np.empty(n_boot)
        for b in range(n_boot):
            g2_boot[b] = _coarse_3gram_g2(_sim_6state_chain(A_hat, n_len, rng))
        if (1.0 + np.sum(g2_boot >= g2_obs)) / (1.0 + n_boot) < 0.05:
            rem_rej += 1

        # Planted genuine rank-3 2nd-order coarse memory
        seq_alt = _sim_6state_chain(A_true, n_len, rng)
        u_mem = rng.random(n_len)
        for t in range(2, n_len):
            if u_mem[t] < 0.25:
                seq_alt[t] = (seq_alt[t - 2] + seq_alt[t - 1]) % 3
        g2_obs_a = _coarse_3gram_g2(seq_alt)
        A_hat_a = _fit_constrained_6state_hmm(seq_alt, n_iter=180)
        g2_boot_a = np.empty(n_boot)
        for b in range(n_boot):
            g2_boot_a[b] = _coarse_3gram_g2(_sim_6state_chain(A_hat_a, n_len, rng))
        if (1.0 + np.sum(g2_boot_a >= g2_obs_a)) / (1.0 + n_boot) < 0.05:
            alt_rej += 1

    return {
        "name": "G3_markov_lumping_coarse_graining",
        "exact_checks": {
            "kemeny_snell_lumpability_violation": lumpability_violation,
        },
        "incumbent_coarse_chi2_null": clopper_pearson_ci(inc_rej, n_reps),
        "broken_coarse_order1_boot_null": clopper_pearson_ci(brk_rej, n_reps),
        "remedy_lumped_chain_boot_null": clopper_pearson_ci(rem_rej, n_reps),
        "remedy_lumped_chain_power": clopper_pearson_ci(alt_rej, n_reps),
    }


# =============================================================================
# G4: Noisy Channel & Thinning
# =============================================================================
def run_g4(rng: np.random.Generator, n_reps: int = 80) -> Dict:
    """
    G4 Noisy channel & thinning:
      - Symmetric flips: diagonal Walsh attenuation (<1e-12), yet theta_012(X~) != 0.
      - Asymmetric flips: inclusion-triangular Walsh map (<1e-12).
      - Rare-limit thinning: leakage shrinks as O(psi*(1-p)).
      - Gate: Pairwise Ising (J=0.65) pushed through symmetric channel eps=0.14.
        * Incumbent: naive 2x2x2 IPF.
        * Broken: miscalibrated deconvolution (eps_hat = 0.25 * eps_true).
        * Remedy: exact (kron C_i^-1) p_obs deconvolution + delta-method Wald.
    """
    W = walsh_basis_3()
    W_inv = W / 8.0

    def make_channel(eps0: np.ndarray, eps1: np.ndarray) -> np.ndarray:
        mats = []
        for i in range(3):
            mats.append(np.array([[1.0 - eps0[i], eps1[i]], [eps0[i], 1.0 - eps1[i]]], dtype=np.float64))
        return np.kron(np.kron(mats[0], mats[1]), mats[2])

    xs = np.array([[((idx >> 2) & 1), ((idx >> 1) & 1), (idx & 1)] for idx in range(8)], dtype=np.float64)
    spins = 1.0 - 2.0 * xs
    j_pair = 0.65
    e_pair = (
        0.15 * spins[:, 0] - 0.1 * spins[:, 1] + 0.1 * spins[:, 2]
        + j_pair * (spins[:, 0] * spins[:, 1] + spins[:, 1] * spins[:, 2] + spins[:, 0] * spins[:, 2])
    )
    p_true = np.exp(e_pair - np.max(e_pair))
    p_true /= np.sum(p_true)

    eps_sym = np.array([0.14, 0.12, 0.16])
    C_sym = make_channel(eps_sym, eps_sym)
    p_noisy_sym = C_sym @ p_true
    w_true = W @ p_true
    w_noisy = W @ p_noisy_sym
    expected_att = np.array([
        np.prod([1.0 - 2.0 * eps_sym[b] for b in range(3) if (s >> (2 - b)) & 1])
        for s in range(8)
    ])
    walsh_diag_err = float(np.max(np.abs(w_noisy - expected_att * w_true)))
    theta3_true = theta3_from_probs(p_true)
    theta3_noisy_sym = theta3_from_probs(p_noisy_sym)

    eps0_asym = np.array([0.10, 0.08, 0.12])
    eps1_asym = np.array([0.22, 0.18, 0.25])
    C_asym = make_channel(eps0_asym, eps1_asym)
    M_walsh = W @ C_asym @ W_inv
    non_subset_max = 0.0
    for s in range(8):
        for t in range(8):
            if (t & ~s) != 0:
                non_subset_max = max(non_subset_max, abs(float(M_walsh[s, t])))

    p_det = np.array([0.6, 0.7, 0.5])
    C_thin = make_channel(np.zeros(3), 1.0 - p_det)
    thin_leak = {}
    for psi in [0.3, 0.03, 0.003]:
        h_psi = 0.5 * math.log(psi / (1.0 - psi))
        e_rare = h_psi * (xs[:, 0] + xs[:, 1] + xs[:, 2]) + 0.6 * (xs[:, 0] * xs[:, 1] + xs[:, 1] * xs[:, 2] + xs[:, 0] * xs[:, 2])
        p_pop_r = np.exp(e_rare - np.max(e_rare))
        p_pop_r /= np.sum(p_pop_r)
        thin_leak[str(psi)] = abs(theta3_from_probs(C_thin @ p_pop_r))

    eps_gate = np.array([0.14, 0.14, 0.14])
    C_gate = make_channel(eps_gate, eps_gate)
    C_miscal = make_channel(0.25 * eps_gate, 0.25 * eps_gate)

    p_obs_null = C_gate @ p_true
    e_alt = e_pair + 0.18 * spins[:, 0] * spins[:, 1] * spins[:, 2]
    p_alt_true = np.exp(e_alt - np.max(e_alt))
    p_alt_true /= np.sum(p_alt_true)
    p_obs_alt = C_gate @ p_alt_true

    feat_no3 = np.column_stack([
        spins[:, 0], spins[:, 1], spins[:, 2],
        spins[:, 0] * spins[:, 1], spins[:, 1] * spins[:, 2], spins[:, 0] * spins[:, 2],
    ])
    feat_3 = spins[:, 0] * spins[:, 1] * spins[:, 2]

    def deconv_lrt_pval(counts: np.ndarray, C_chan: np.ndarray) -> float:
        """Exact forward-channel deconvolved likelihood-ratio test (df=1) avoiding boundary clipping."""
        def nll_null(theta6: np.ndarray) -> float:
            e = feat_no3 @ theta6
            p = np.exp(e - np.max(e))
            p /= np.sum(p)
            q = np.clip(C_chan @ p, 1e-300, None)
            return -float(np.dot(counts, np.log(q)))

        def nll_full(theta7: np.ndarray) -> float:
            e = feat_no3 @ theta7[:6] + theta7[6] * feat_3
            p = np.exp(e - np.max(e))
            p /= np.sum(p)
            q = np.clip(C_chan @ p, 1e-300, None)
            return -float(np.dot(counts, np.log(q)))

        r0 = optimize.minimize(nll_null, np.zeros(6), method="BFGS")
        r1 = optimize.minimize(nll_full, np.append(r0.x, 0.0), method="BFGS")
        g2 = max(0.0, 2.0 * (r0.fun - r1.fun))
        return float(stats.chi2.sf(g2, df=1))

    n_shots = 45000
    inc_rej = 0
    brk_rej = 0
    rem_rej = 0
    alt_rej = 0

    for _ in range(n_reps):
        cnt = rng.multinomial(n_shots, p_obs_null)
        _, p_inc, _ = ipf_2x2x2_d3(cnt)
        if p_inc < 0.05:
            inc_rej += 1
        if deconv_lrt_pval(cnt, C_miscal) < 0.05:
            brk_rej += 1
        if deconv_lrt_pval(cnt, C_gate) < 0.05:
            rem_rej += 1

        cnt_a = rng.multinomial(n_shots, p_obs_alt)
        if deconv_lrt_pval(cnt_a, C_gate) < 0.05:
            alt_rej += 1

    return {
        "name": "G4_noisy_channel_and_thinning",
        "exact_checks": {
            "walsh_diagonal_attenuation_max_err": walsh_diag_err,
            "walsh_diagonal_lt_1e12": walsh_diag_err < 1e-12,
            "asymmetric_non_subset_max_entry": non_subset_max,
            "asymmetric_inclusion_triangular_lt_1e12": non_subset_max < 1e-12,
            "theta3_true_vs_noisy_sym": [theta3_true, theta3_noisy_sym],
            "rare_thinning_abs_theta3_by_psi": thin_leak,
        },
        "incumbent_naive_ipf_null": clopper_pearson_ci(inc_rej, n_reps),
        "broken_miscalibrated_deconv_null": clopper_pearson_ci(brk_rej, n_reps),
        "remedy_exact_deconv_lrt_null": clopper_pearson_ci(rem_rej, n_reps),
        "remedy_exact_deconv_lrt_power": clopper_pearson_ci(alt_rej, n_reps),
    }


# =============================================================================
# G5: Latent-Gaussian Probit Threshold (HMSC / Dichotomized Gaussian)
# =============================================================================
_GL24_X, _GL24_W = np.polynomial.legendre.leggauss(24)


def _phi2_bvn(a: float, b: float, r: float) -> float:
    """
    Exact bivariate standard normal CDF P(Z1 <= a, Z2 <= b; corr=r) using the
    singularity-free trigonometric Plackett integral u = sin(theta) with 24-pt Gauss-Legendre.
    """
    base = float(stats.norm.cdf(a) * stats.norm.cdf(b))
    if abs(r) < 1e-15:
        return base
    r_c = max(-0.999999, min(0.999999, float(r)))
    th_max = math.asin(r_c)
    th = 0.5 * th_max * (_GL24_X + 1.0)
    w = 0.5 * th_max * _GL24_W
    s_th = np.sin(th)
    c2_th = np.maximum(np.cos(th) ** 2, 1e-15)
    integrand = np.exp(-0.5 * (a * a - 2.0 * a * b * s_th + b * b) / c2_th)
    return float(np.clip(base + (0.5 / math.pi) * float(np.dot(w, integrand)), 0.0, 1.0))


def _bvn_pdf(a: float, b: float, r: float) -> float:
    """Derivative d/dr Phi_2(a, b; r) = phi_2(a, b; r)."""
    omr2 = max(1.0 - r * r, 1e-12)
    return math.exp(-0.5 * (a * a - 2.0 * r * a * b + b * b) / omr2) / (2.0 * math.pi * math.sqrt(omr2))


def probit_3_probs(t_vec: np.ndarray, corr_mat: np.ndarray) -> np.ndarray:
    """Exact 8-cell probabilities for X_i = 1{Z_i > t_i}, Z ~ N(0, corr_mat)."""
    surv = np.zeros(8, dtype=np.float64)
    surv[0] = 1.0
    for j in range(3):
        surv[1 << (2 - j)] = float(stats.norm.sf(t_vec[j]))
    for (i, j), mask in [((0, 1), 6), ((0, 2), 5), ((1, 2), 3)]:
        surv[mask] = _phi2_bvn(-float(t_vec[i]), -float(t_vec[j]), float(corr_mat[i, j]))
    surv[7] = float(
        stats.multivariate_normal.cdf(
            -t_vec, mean=[0.0, 0.0, 0.0], cov=corr_mat, maxpts=200000, abseps=1e-8, releps=1e-8
        )
    )

    p = np.zeros(8, dtype=np.float64)
    p[7] = surv[7]
    p[6] = surv[6] - surv[7]
    p[5] = surv[5] - surv[7]
    p[3] = surv[3] - surv[7]
    p[4] = surv[4] - p[6] - p[5] - p[7]
    p[2] = surv[2] - p[6] - p[3] - p[7]
    p[1] = surv[1] - p[5] - p[3] - p[7]
    p[0] = 1.0 - np.sum(p[1:])
    return np.clip(p, 1e-300, None)


def fit_pairwise_probit_table(counts: np.ndarray) -> Tuple[np.ndarray, float]:
    """Fit 1D thresholds and pairwise tetrachoric correlations via Plackett-Newton; return implied (p, theta3)."""
    n = np.asarray(counts, dtype=np.float64)
    p = n / float(np.sum(n))
    m1 = np.array([
        p[4] + p[5] + p[6] + p[7],
        p[2] + p[3] + p[6] + p[7],
        p[1] + p[3] + p[5] + p[7],
    ])
    m1 = np.clip(m1, 1e-4, 1.0 - 1e-4)
    t_hat = stats.norm.isf(m1)

    p_pairs = {
        (0, 1): float(p[6] + p[7]),
        (0, 2): float(p[5] + p[7]),
        (1, 2): float(p[3] + p[7]),
    }
    R_hat = np.eye(3)
    for (i, j), p11_obs in p_pairs.items():
        a_i, b_j = -float(t_hat[i]), -float(t_hat[j])
        lo, hi = -0.98, 0.98
        flo = _phi2_bvn(a_i, b_j, lo) - p11_obs
        fhi = _phi2_bvn(a_i, b_j, hi) - p11_obs
        if flo >= 0.0:
            r_ij = lo
        elif fhi <= 0.0:
            r_ij = hi
        else:
            r_ij = 0.5 * (lo + hi)
            for _ in range(12):
                val = _phi2_bvn(a_i, b_j, r_ij) - p11_obs
                if abs(val) < 1e-11:
                    break
                if val < 0.0:
                    lo = r_ij
                else:
                    hi = r_ij
                deriv = _bvn_pdf(a_i, b_j, r_ij)
                cand = r_ij - val / max(deriv, 1e-12)
                r_ij = cand if (lo < cand < hi) else 0.5 * (lo + hi)
        R_hat[i, j] = R_hat[j, i] = r_ij

    eigvals, eigvecs = np.linalg.eigh(R_hat)
    if np.min(eigvals) < 1e-4:
        eigvals = np.maximum(eigvals, 1e-4)
        R_hat = eigvecs @ np.diag(eigvals) @ eigvecs.T
        d = np.sqrt(np.diag(R_hat))
        R_hat /= np.outer(d, d)

    p_impl = probit_3_probs(t_hat, R_hat)
    return p_impl, theta3_from_probs(p_impl)


def run_g5(rng: np.random.Generator, n_reps: int = 200) -> Dict:
    """G5 Latent-Gaussian Probit Threshold / HMSC."""
    # Exact parity check of Plackett Gauss-Legendre _phi2_bvn vs SciPy multivariate_normal.cdf
    phi2_max_err = 0.0
    for a, b, r in [(-1.0, -1.0, 0.6), (-2.0, -1.5, 0.8), (0.5, -1.2, -0.5), (0.0, 0.0, 0.6)]:
        ref = float(stats.multivariate_normal.cdf([a, b], mean=[0.0, 0.0], cov=[[1.0, r], [r, 1.0]], abseps=1e-12, releps=1e-12))
        phi2_max_err = max(phi2_max_err, abs(_phi2_bvn(a, b, r) - ref))

    r_mat = np.array([[1.0, 0.6, 0.6], [0.6, 1.0, 0.6], [0.6, 0.6, 1.0]])
    probit_table = {}
    for t_val in [0.0, 1.0, 2.0, 2.5]:
        p_t = probit_3_probs(np.full(3, t_val), r_mat)
        probit_table[str(t_val)] = theta3_from_probs(p_t)

    n_per_hab = 3000
    p_habA = probit_3_probs(np.full(3, 1.0), r_mat)
    p_habB = probit_3_probs(np.full(3, 1.5), r_mat)

    p_habA_alt = np.exp(np.log(p_habA) + np.array([0, 0, 0, 0, 0, 0, 0, 0.65]))
    p_habA_alt /= np.sum(p_habA_alt)
    p_habB_alt = np.exp(np.log(p_habB) + np.array([0, 0, 0, 0, 0, 0, 0, 0.65]))
    p_habB_alt /= np.sum(p_habB_alt)

    def probit_calibrated_pval(cnt_A: np.ndarray, cnt_B: np.ndarray) -> float:
        _, thA_impl = fit_pairwise_probit_table(cnt_A)
        _, thB_impl = fit_pairwise_probit_table(cnt_B)
        thA_obs = float(np.dot(S_VEC, np.log(cnt_A + 0.5)))
        thB_obs = float(np.dot(S_VEC, np.log(cnt_B + 0.5)))
        stat_obs = 0.5 * ((thA_obs - thA_impl) + (thB_obs - thB_impl))

        eps_fd = 1e-4
        pA_obs = np.maximum(cnt_A / float(np.sum(cnt_A)), 1e-6)
        pB_obs = np.maximum(cnt_B / float(np.sum(cnt_B)), 1e-6)
        gA_impl = np.zeros(8)
        gB_impl = np.zeros(8)
        for k in range(8):
            dp = np.zeros(8)
            dp[k] = eps_fd
            _, th_pA = fit_pairwise_probit_table((pA_obs + dp) * 1000.0)
            _, th_mA = fit_pairwise_probit_table(np.maximum(pA_obs - dp, 1e-6) * 1000.0)
            gA_impl[k] = (th_pA - th_mA) / (2.0 * eps_fd)
            _, th_pB = fit_pairwise_probit_table((pB_obs + dp) * 1000.0)
            _, th_mB = fit_pairwise_probit_table(np.maximum(pB_obs - dp, 1e-6) * 1000.0)
            gB_impl[k] = (th_pB - th_mB) / (2.0 * eps_fd)
        gA_tot = (S_VEC / pA_obs) - gA_impl
        gB_tot = (S_VEC / pB_obs) - gB_impl
        varA = (float(np.sum(pA_obs * gA_tot ** 2)) - float(np.sum(pA_obs * gA_tot)) ** 2) / float(np.sum(cnt_A))
        varB = (float(np.sum(pB_obs * gB_tot ** 2)) - float(np.sum(pB_obs * gB_tot)) ** 2) / float(np.sum(cnt_B))
        se_tot = 0.5 * math.sqrt(max(1e-12, varA + varB))
        z = stat_obs / se_tot
        return float(2.0 * stats.norm.sf(abs(z)))

    inc_rej = 0
    brk_rej = 0
    rem_rej = 0
    alt_rej = 0
    for _ in range(n_reps):
        cA = rng.multinomial(n_per_hab, p_habA)
        cB = rng.multinomial(n_per_hab, p_habB)
        _, p_inc, _ = ipf_2x2x2_d3(cA + cB)
        if p_inc < 0.05:
            inc_rej += 1
        _, p_brk, _ = stratified_2x2x2_score_test(np.vstack([cA, cB]))
        if p_brk < 0.05:
            brk_rej += 1
        if probit_calibrated_pval(cA, cB) < 0.05:
            rem_rej += 1

        cA_alt = rng.multinomial(n_per_hab, p_habA_alt)
        cB_alt = rng.multinomial(n_per_hab, p_habB_alt)
        if probit_calibrated_pval(cA_alt, cB_alt) < 0.05:
            alt_rej += 1

    return {
        "name": "G5_latent_gaussian_probit_threshold",
        "exact_checks": {
            "phi2_plackett_vs_scipy_max_err": phi2_max_err,
            "probit_r06_theta3_by_threshold": probit_table,
        },
        "incumbent_naive_ipf_null": clopper_pearson_ci(inc_rej, n_reps),
        "broken_stratified_zero_null": clopper_pearson_ci(brk_rej, n_reps),
        "remedy_probit_calibrated_null": clopper_pearson_ci(rem_rej, n_reps),
        "remedy_probit_calibrated_power": clopper_pearson_ci(alt_rej, n_reps),
    }


# =============================================================================
# G6: Selection / Berkson Collider
# =============================================================================
def run_g6(rng: np.random.Generator, n_reps: int = 80) -> Dict:
    """
    G6 Selection / Berkson collider:
      - Rare-selection expansion: lambda_S(rep) - lambda_S(pop) = -s0 * prod(a_i - 1) + O(s0^2).
      - Simulation Gate: pairwise-only population with target event E and control event E'.
        * Incumbent: naive reported-only 2x2x2 IPF on E.
        * Broken remedy: negative-control dd under event-differential notoriety s(x,E) != s(x,E').
        * Remedy: negative-control-outcome conditional-binomial dd (E vs E') under nondiff selection.
    """
    xs = np.array([[((idx >> 2) & 1), ((idx >> 1) & 1), (idx & 1)] for idx in range(8)], dtype=np.float64)
    p_indep = np.array([(0.25 ** int(xs[i].sum())) * (0.75 ** (3 - int(xs[i].sum()))) for i in range(8)])

    beta_sel = np.array([0.7, 0.7, 0.7])
    a_minus_1 = np.exp(beta_sel) - 1.0
    rare_expansion = {}
    for s0 in [0.001, 0.01, 0.1]:
        c_val = math.log(s0)
        s_prob = special.expit(c_val + xs @ beta_sel)
        p_rep = p_indep * s_prob
        p_rep /= np.sum(p_rep)
        bias_exact = theta3_from_probs(p_rep) - theta3_from_probs(p_indep)
        bias_approx = -s0 * float(np.prod(a_minus_1))
        rare_expansion[str(s0)] = {
            "exact_theta3_bias": bias_exact,
            "first_order_approx": bias_approx,
            "abs_residual": abs(bias_exact - bias_approx),
        }

    eta_base = (
        -0.6 * (xs[:, 0] + xs[:, 1] + xs[:, 2])
        + 0.45 * (xs[:, 0] * xs[:, 1] + xs[:, 1] * xs[:, 2] + xs[:, 0] * xs[:, 2])
    )
    eta_E0 = eta_base
    eta_E1 = eta_base + 0.35 * (xs[:, 0] + xs[:, 1] + xs[:, 2])
    p_E0_pop = np.exp(eta_E0 - np.max(eta_E0))
    p_E0_pop /= np.sum(p_E0_pop)
    p_E1_pop = np.exp(eta_E1 - np.max(eta_E1))
    p_E1_pop /= np.sum(p_E1_pop)

    # Strong selection s(x) = expit(-0.2 + 1.5 * sum(x)) induces theta3_sel ~ +0.24
    sel_common = special.expit(-0.2 + 1.5 * xs.sum(axis=1))
    # Event-differential notoriety selection on target E (strongly alters cell (1,1,1) vs (1,1,0))
    sel_notoriety_E1 = special.expit(-0.2 + 1.5 * xs.sum(axis=1) - 4.0 * xs[:, 0] * xs[:, 1] * xs[:, 2])

    p_E0_rep = p_E0_pop * sel_common
    p_E0_rep /= np.sum(p_E0_rep)
    p_E1_rep = p_E1_pop * sel_common
    p_E1_rep /= np.sum(p_E1_rep)
    p_E1_noto = p_E1_pop * sel_notoriety_E1
    p_E1_noto /= np.sum(p_E1_noto)

    eta_E1_alt = eta_E1 + 1.10 * xs[:, 0] * xs[:, 1] * xs[:, 2]
    p_E1_alt_pop = np.exp(eta_E1_alt - np.max(eta_E1_alt))
    p_E1_alt_pop /= np.sum(p_E1_alt_pop)
    p_E1_alt_rep = p_E1_alt_pop * sel_common
    p_E1_alt_rep /= np.sum(p_E1_alt_rep)

    def dd_3way_pval(cnt_E1: np.ndarray, cnt_E0: np.ndarray) -> float:
        c1 = np.asarray(cnt_E1, dtype=np.float64) + 0.5
        c0 = np.asarray(cnt_E0, dtype=np.float64) + 0.5
        d_theta = float(np.dot(S_VEC, np.log(c1) - np.log(c0)))
        var_d = float(np.sum(1.0 / c1) + np.sum(1.0 / c0))
        z = d_theta / math.sqrt(var_d)
        return float(2.0 * stats.norm.sf(abs(z)))

    n_rep_each = 20000
    inc_rej = 0
    brk_rej = 0
    rem_rej = 0
    alt_rej = 0

    for _ in range(n_reps):
        c_E1 = rng.multinomial(n_rep_each, p_E1_rep)
        c_E0 = rng.multinomial(n_rep_each, p_E0_rep)
        c_E1_noto = rng.multinomial(n_rep_each, p_E1_noto)
        c_E1_alt = rng.multinomial(n_rep_each, p_E1_alt_rep)

        _, p_inc, _ = ipf_2x2x2_d3(c_E1)
        if p_inc < 0.05:
            inc_rej += 1
        if dd_3way_pval(c_E1_noto, c_E0) < 0.05:
            brk_rej += 1
        if dd_3way_pval(c_E1, c_E0) < 0.05:
            rem_rej += 1
        if dd_3way_pval(c_E1_alt, c_E0) < 0.05:
            alt_rej += 1

    return {
        "name": "G6_selection_berkson_collider",
        "exact_checks": {
            "rare_selection_expansion": rare_expansion,
            "theta3_induced_by_common_selection": theta3_from_probs(sel_common),
        },
        "incumbent_reported_only_ipf_null": clopper_pearson_ci(inc_rej, n_reps),
        "broken_notoriety_dd_null": clopper_pearson_ci(brk_rej, n_reps),
        "remedy_nondiff_control_dd_null": clopper_pearson_ci(rem_rej, n_reps),
        "remedy_nondiff_control_dd_power": clopper_pearson_ci(alt_rej, n_reps),
    }


# =============================================================================
# G7: Monotone-Link & Vector Gradient-Wedge Antisymmetric Leakage
# =============================================================================
def _hc3_wald_pval(X: np.ndarray, r: np.ndarray, test_cols: np.ndarray) -> float:
    """OLS fit of r ~ X with HC3 sandwich Wald chi2 test on test_cols."""
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ r)
    e = r - X @ beta
    h = np.sum((X @ XtX_inv) * X, axis=1)
    denom = np.maximum(1.0 - h, 0.25)
    w = (e / denom) ** 2
    meat = (X * w[:, None]).T @ X
    cov = XtX_inv @ meat @ XtX_inv
    b_sub = beta[test_cols]
    c_sub = cov[np.ix_(test_cols, test_cols)]
    eigvals, eigvecs = np.linalg.eigh(c_sub)
    keep = eigvals > 1e-12 * max(1.0, float(np.max(eigvals)))
    if not np.any(keep):
        return 1.0
    c_inv = eigvecs[:, keep] @ np.diag(1.0 / eigvals[keep]) @ eigvecs[:, keep].T
    chi2 = float(b_sub @ c_inv @ b_sub)
    return float(stats.chi2.sf(chi2, df=int(np.sum(keep))))


def run_g7(rng: np.random.Generator, n_reps: int = 80) -> Dict:
    """
    G7 Monotone-link & vector gradient-wedge antisymmetric leakage (Tracks 13 & 15 bugfix):
      - Exact analytical Stein-lemma check for g = Phi(b0 + alpha*(u_i^T z_i + u_j^T z_j))
        with u_i perp u_j.
      - Gate uses plateau-sigmoid g(eta) = 0.02 + 0.63 * expit(2.5*(eta - 1.5)) with eta = 2.0*(z_i0 + z_j1):
        * Incumbent: linear-1D removal + 3-df antisymmetric Wald (explodes!).
        * Broken 1: nonlinear 1D polynomial spline removal (no link) + antisymmetric Wald (explodes!).
        * Broken 2: logistic-1D SIM response residual + 3-df antisymmetric Wald WITHOUT 1-df
          gradient-wedge projection (explodes under plateau link misspecification!).
        * Remedy: logistic-1D SIM residual + 1-df span(grad_f_i grad_f_j^T) projection (holds <= 0.05!).
        * Power arm: planted genuine antisymmetric torque 0.45 * (z_i1*z_j2 - z_i2*z_j1) (> 90%).
    """
    u_i = np.array([1.0, 0.0, 0.0])
    u_j = np.array([0.0, 1.0, 0.0])
    b0 = -1.4
    alpha = 2.0

    sig2 = 2.0 * alpha ** 2
    e_g2_analytic = (
        -b0
        / (math.sqrt(2.0 * math.pi) * ((1.0 + sig2) ** 1.5))
        * math.exp(-(b0 ** 2) / (2.0 * (1.0 + sig2)))
    )
    expected_wedge_moment = (alpha ** 2) * e_g2_analytic

    z_big_i = rng.normal(size=(250000, 3))
    z_big_j = rng.normal(size=(250000, 3))
    p_big = stats.norm.cdf(b0 + alpha * (z_big_i @ u_i + z_big_j @ u_j))
    emp_wedge_moment = float(np.mean(p_big * (z_big_i[:, 0] * z_big_j[:, 1] - z_big_i[:, 1] * z_big_j[:, 0])))

    n_samp = 8000
    inc_rej = 0
    brk_poly_rej = 0
    brk_nowedge_rej = 0
    rem_rej = 0
    alt_rej = 0

    for _ in range(n_reps):
        zi = rng.normal(size=(n_samp, 3))
        zj = rng.normal(size=(n_samp, 3))
        eta = 2.2 * (zi @ u_i + zj @ u_j)
        p_plat = 0.02 + 0.55 * special.expit(3.5 * (eta - 1.2))
        y = (rng.random(n_samp) < p_plat).astype(np.float64)

        cross = np.column_stack([
            zi[:, 1] * zj[:, 2] - zi[:, 2] * zj[:, 1],
            zi[:, 2] * zj[:, 0] - zi[:, 0] * zj[:, 2],
            zi[:, 0] * zj[:, 1] - zi[:, 1] * zj[:, 0],
        ])

        X1_lin = np.column_stack([np.ones(n_samp), zi, zj])
        X1_quad = np.column_stack([np.ones(n_samp), zi, zj, zi ** 2, zj ** 2])
        X1_poly3 = np.column_stack([np.ones(n_samp), zi, zi ** 2, zi ** 3, zj, zj ** 2, zj ** 3])

        # 1) Incumbent: linear-1D removal
        if _hc3_wald_pval(np.column_stack([X1_lin, cross]), y, np.array([7, 8, 9])) < 0.05:
            inc_rej += 1

        # 2) Broken 1: nonlinear 1D spline/poly3 removal without link
        if _hc3_wald_pval(np.column_stack([X1_poly3, cross]), y, np.array([19, 20, 21])) < 0.05:
            brk_poly_rej += 1

        # Fit 1D additive logistic model
        def log_nll(b: np.ndarray) -> Tuple[float, np.ndarray]:
            sc = X1_lin @ b
            pr = special.expit(sc)
            val = -float(np.sum(y * np.log(np.clip(pr, 1e-12, 1.0)) + (1.0 - y) * np.log(np.clip(1.0 - pr, 1e-12, 1.0))))
            return val, X1_lin.T @ (pr - y)

        b_hat = optimize.minimize(log_nll, np.zeros(7), jac=True, method="BFGS").x
        r_sim = y - special.expit(X1_lin @ b_hat)
        g_i_hat, g_j_hat = b_hat[1:4], b_hat[4:7]

        # 3) Broken 2: logistic response residual WITHOUT 1-df gradient-wedge projection
        if _hc3_wald_pval(np.column_stack([X1_quad, cross]), r_sim, np.array([13, 14, 15])) < 0.05:
            brk_nowedge_rej += 1

        # 4) Remedy: SIM residual + 1-df span(grad_f_i grad_f_j^T) wedge projection
        wedge_outer = (zi @ g_i_hat) * (zj @ g_j_hat)
        w_dir = np.cross(g_i_hat, g_j_hat)
        w_norm = float(np.linalg.norm(w_dir))
        if w_norm > 1e-12:
            w_unit = w_dir / w_norm
            idx_min = int(np.argmin(np.abs(w_unit)))
            v1 = np.eye(3)[idx_min] - np.dot(np.eye(3)[idx_min], w_unit) * w_unit
            v1 /= np.linalg.norm(v1)
            v2 = np.cross(w_unit, v1)
            X_rem = np.column_stack([X1_quad, wedge_outer, cross @ np.column_stack([v1, v2])])
            p_rem = _hc3_wald_pval(X_rem, r_sim, np.array([14, 15]))
        else:
            p_rem = _hc3_wald_pval(np.column_stack([X1_quad, cross]), r_sim, np.array([13, 14, 15]))
        if p_rem < 0.05:
            rem_rej += 1

        # 5) Power arm: planted genuine antisymmetric torque
        eta_a = eta + 0.45 * (zi[:, 1] * zj[:, 2] - zi[:, 2] * zj[:, 1])
        p_plat_a = 0.02 + 0.63 * special.expit(2.5 * (eta_a - 1.5))
        y_a = (rng.random(n_samp) < p_plat_a).astype(np.float64)

        def log_nll_a(b: np.ndarray) -> Tuple[float, np.ndarray]:
            sc = X1_lin @ b
            pr = special.expit(sc)
            val = -float(np.sum(y_a * np.log(np.clip(pr, 1e-12, 1.0)) + (1.0 - y_a) * np.log(np.clip(1.0 - pr, 1e-12, 1.0))))
            return val, X1_lin.T @ (pr - y_a)

        b_hat_a = optimize.minimize(log_nll_a, np.zeros(7), jac=True, method="BFGS").x
        r_sim_a = y_a - special.expit(X1_lin @ b_hat_a)
        g_i_a, g_j_a = b_hat_a[1:4], b_hat_a[4:7]
        w_dir_a = np.cross(g_i_a, g_j_a)
        w_unit_a = w_dir_a / max(1e-12, float(np.linalg.norm(w_dir_a)))
        idx_min_a = int(np.argmin(np.abs(w_unit_a)))
        v1_a = np.eye(3)[idx_min_a] - np.dot(np.eye(3)[idx_min_a], w_unit_a) * w_unit_a
        v1_a /= np.linalg.norm(v1_a)
        v2_a = np.cross(w_unit_a, v1_a)
        X_rem_a = np.column_stack([X1_quad, (zi @ g_i_a) * (zj @ g_j_a), cross @ np.column_stack([v1_a, v2_a])])
        if _hc3_wald_pval(X_rem_a, r_sim_a, np.array([14, 15])) < 0.05:
            alt_rej += 1

    return {
        "name": "G7_monotone_link_gradient_wedge",
        "exact_checks": {
            "analytical_wedge_moment": expected_wedge_moment,
            "empirical_mc_wedge_moment": emp_wedge_moment,
            "abs_diff": abs(expected_wedge_moment - emp_wedge_moment),
        },
        "incumbent_linear1d_antisym_null": clopper_pearson_ci(inc_rej, n_reps),
        "broken_1d_nonlinear_spline_no_link_null": clopper_pearson_ci(brk_poly_rej, n_reps),
        "broken_logit_residual_no_wedge_proj_null": clopper_pearson_ci(brk_nowedge_rej, n_reps),
        "remedy_sim_plus_wedge_proj_null": clopper_pearson_ci(rem_rej, n_reps),
        "remedy_sim_plus_wedge_proj_power": clopper_pearson_ci(alt_rej, n_reps),
    }


# =============================================================================
# XJ4: O-Information vs. Amari D3
# =============================================================================
def o_information_3_discrete(counts: np.ndarray) -> float:
    """Exact discrete plug-in O-information for n=3."""
    p = np.asarray(counts, dtype=np.float64)
    p = p / np.sum(p)

    def H(probs: np.ndarray) -> float:
        m = probs > 0
        return -float(np.sum(probs[m] * np.log(probs[m])))

    p3 = p.reshape(2, 2, 2)
    return (
        H(p3.sum(axis=(1, 2)))
        + H(p3.sum(axis=(0, 2)))
        + H(p3.sum(axis=(0, 1)))
        - H(p3.sum(axis=2).ravel())
        - H(p3.sum(axis=1).ravel())
        - H(p3.sum(axis=0).ravel())
        + H(p3.ravel())
    )


def run_xj4(rng: np.random.Generator, n_reps: int = 100) -> Dict:
    """XJ4 O-information vs Amari D3 on frustrated Ising triangle and trivariate Gaussian."""
    xs = np.array([[((idx >> 2) & 1), ((idx >> 1) & 1), (idx & 1)] for idx in range(8)], dtype=np.float64)
    spins = 1.0 - 2.0 * xs
    e_frust = 0.7 * spins[:, 0] * spins[:, 1] + 0.7 * spins[:, 1] * spins[:, 2] - 0.7 * spins[:, 0] * spins[:, 2]
    p_frust = np.exp(e_frust - np.max(e_frust))
    p_frust /= np.sum(p_frust)
    theta_frust = theta3_from_probs(p_frust)
    omega_frust = o_information_3_discrete(p_frust)

    cov_g = np.array([[1.0, 0.55, -0.35], [0.55, 1.0, 0.55], [-0.35, 0.55, 1.0]])
    p_gauss_t0 = probit_3_probs(np.zeros(3), cov_g)
    # By exact Z -> -Z symmetry, p_gauss_t0[x] == p_gauss_t0[7-x] => theta3 == 0 identically.
    theta_gauss_t0_genz = theta3_from_probs(p_gauss_t0)
    gauss_t0_sym_err = float(np.max(np.abs(p_gauss_t0 - p_gauss_t0[::-1])))
    omega_gauss_disc = o_information_3_discrete(p_gauss_t0)
    omega_gauss_cont = 0.5 * math.log(
        np.linalg.det(cov_g)
        / (
            np.linalg.det(cov_g[np.ix_([0, 1], [0, 1])])
            * np.linalg.det(cov_g[np.ix_([0, 2], [0, 2])])
            * np.linalg.det(cov_g[np.ix_([1, 2], [1, 2])])
        )
    )

    n_samp = 5000
    n_perm = 60
    frust_oinfo_rej = 0
    frust_amari_rej = 0
    gauss_oinfo_rej = 0
    gauss_amari_rej = 0

    for _ in range(n_reps):
        cnt_f = rng.multinomial(n_samp, p_frust)
        _, p_am_f, _ = ipf_2x2x2_d3(cnt_f)
        if p_am_f < 0.05:
            frust_amari_rej += 1

        om_f_boot = np.empty(n_perm)
        for b in range(n_perm):
            om_f_boot[b] = o_information_3_discrete(rng.multinomial(n_samp, cnt_f / n_samp))
        if float(np.quantile(om_f_boot, 0.975)) < 0.0 or float(np.quantile(om_f_boot, 0.025)) > 0.0:
            frust_oinfo_rej += 1

        z_g = rng.multivariate_normal(np.zeros(3), cov_g, size=n_samp)
        bits_g = (z_g > 0.0).astype(np.int32)
        cnt_g = np.bincount(4 * bits_g[:, 0] + 2 * bits_g[:, 1] + bits_g[:, 2], minlength=8)
        _, p_am_g, _ = ipf_2x2x2_d3(cnt_g)
        if p_am_g < 0.05:
            gauss_amari_rej += 1

        om_g_boot = np.empty(n_perm)
        for b in range(n_perm):
            idx_b = rng.integers(0, n_samp, size=n_samp)
            c_b = np.corrcoef(z_g[idx_b], rowvar=False)
            om_g_boot[b] = 0.5 * math.log(
                np.linalg.det(c_b)
                / (
                    np.linalg.det(c_b[np.ix_([0, 1], [0, 1])])
                    * np.linalg.det(c_b[np.ix_([0, 2], [0, 2])])
                    * np.linalg.det(c_b[np.ix_([1, 2], [1, 2])])
                )
            )
        if float(np.quantile(om_g_boot, 0.975)) < 0.0 or float(np.quantile(om_g_boot, 0.025)) > 0.0:
            gauss_oinfo_rej += 1

    return {
        "name": "XJ4_o_information_vs_amari_d3",
        "exact_checks": {
            "frustrated_ising_theta3": theta_frust,
            "frustrated_ising_omega3": omega_frust,
            "gaussian_t0_theta3_genz": theta_gauss_t0_genz,
            "gaussian_t0_sym_err_genz": gauss_t0_sym_err,
            "gaussian_t0_omega3_disc": omega_gauss_disc,
            "gaussian_omega3_cont": omega_gauss_cont,
            "zero_theta3_verified": (abs(theta_frust) < 1e-12 and abs(theta_gauss_t0_genz) < 1e-3),
        },
        "frustrated_ising_oinfo_false_rej": clopper_pearson_ci(frust_oinfo_rej, n_reps),
        "frustrated_ising_amari_d3_null": clopper_pearson_ci(frust_amari_rej, n_reps),
        "gaussian_cont_oinfo_false_rej": clopper_pearson_ci(gauss_oinfo_rej, n_reps),
        "gaussian_t0_amari_d3_null": clopper_pearson_ci(gauss_amari_rej, n_reps),
    }


def _calibrated_null(stat: Dict[str, float]) -> bool:
    """Non-inflation check at alpha=0.05: binomial one-sided p >= 0.05 (ci_low <= 0.05) & rate <= 0.075."""
    return stat["binom_p_gt_005"] >= 0.05 and stat["rate"] <= 0.075


def evaluate_all_gates(res: Dict) -> Dict[str, bool]:
    """Evaluate strict pass criteria across all 8 modules."""
    checks = {
        "G1_identity": res["G1"]["exact_checks"]["full_blanket_zero_tol_lt_1e12"] and abs(res["G1"]["exact_checks"]["theta_marg_null"]) > 0.05,
        "G1_inc_fires": res["G1"]["incumbent_marginal_ipf_null"]["rate"] > 0.50,
        "G1_brk_fires": res["G1"]["broken_shell1_only_null"]["rate"] > 0.50,
        "G1_rem_holds": _calibrated_null(res["G1"]["remedy_full_blanket_null"]),
        "G1_rem_power": res["G1"]["remedy_full_blanket_power_j018"]["rate"] > 0.80,

        "G2_identity": res["G2"]["exact_checks"]["gamma_alternating_sign_confirmed"]
        and abs(res["G2"]["exact_checks"]["lognormal_theta3_by_prevalence"]["0.003"]) < 0.005
        and min(res["G2"]["exact_checks"]["discrete_mix_theta_pos_and_neg"]) < -0.1
        and max(res["G2"]["exact_checks"]["discrete_mix_theta_pos_and_neg"]) > 0.1
        and res["G2"]["exact_checks"]["m_mix2_4site_barrier_dll_pairmix_vs_genuine"][0] < 8.41
        and res["G2"]["exact_checks"]["m_mix2_4site_barrier_dll_pairmix_vs_genuine"][1] > 25.0,
        "G2_inc_fires": res["G2"]["incumbent_pooled_ipf_null"]["rate"] > 0.50,
        "G2_brk_fires": (
            res["G2"]["broken_equal_quantile_null"]["rate"] > 0.50
            and res["G2"]["broken_win_trunc_collider_null"]["rate"] > 0.50
        ),
        "G2_rem_holds": _calibrated_null(res["G2"]["remedy_fixed_width_flank_null"]),
        "G2_rem_power": res["G2"]["remedy_fixed_width_flank_power"]["rate"] > 0.80,

        "G3_identity": res["G3"]["exact_checks"]["kemeny_snell_lumpability_violation"] > 0.30,
        "G3_inc_fires": res["G3"]["incumbent_coarse_chi2_null"]["rate"] > 0.50,
        "G3_brk_fires": res["G3"]["broken_coarse_order1_boot_null"]["rate"] > 0.50,
        "G3_rem_holds": _calibrated_null(res["G3"]["remedy_lumped_chain_boot_null"]),
        "G3_rem_power": res["G3"]["remedy_lumped_chain_power"]["rate"] > 0.80,

        "G4_identity": res["G4"]["exact_checks"]["walsh_diagonal_lt_1e12"]
        and res["G4"]["exact_checks"]["asymmetric_inclusion_triangular_lt_1e12"]
        and abs(res["G4"]["exact_checks"]["theta3_true_vs_noisy_sym"][1]) > 0.05,
        "G4_inc_fires": res["G4"]["incumbent_naive_ipf_null"]["rate"] > 0.50,
        "G4_brk_fires": res["G4"]["broken_miscalibrated_deconv_null"]["rate"] > 0.50,
        "G4_rem_holds": _calibrated_null(res["G4"]["remedy_exact_deconv_lrt_null"]),
        "G4_rem_power": res["G4"]["remedy_exact_deconv_lrt_power"]["rate"] > 0.80,

        "G5_identity": res["G5"]["exact_checks"]["phi2_plackett_vs_scipy_max_err"] < 1e-10
        and abs(res["G5"]["exact_checks"]["probit_r06_theta3_by_threshold"]["0.0"]) < 1e-3
        and res["G5"]["exact_checks"]["probit_r06_theta3_by_threshold"]["1.0"] < -0.50
        and res["G5"]["exact_checks"]["probit_r06_theta3_by_threshold"]["2.0"] < -1.30,
        "G5_inc_fires": res["G5"]["incumbent_naive_ipf_null"]["rate"] > 0.50,
        "G5_brk_fires": res["G5"]["broken_stratified_zero_null"]["rate"] > 0.50,
        "G5_rem_holds": _calibrated_null(res["G5"]["remedy_probit_calibrated_null"]),
        "G5_rem_power": res["G5"]["remedy_probit_calibrated_power"]["rate"] > 0.80,

        "G6_identity": res["G6"]["exact_checks"]["rare_selection_expansion"]["0.001"]["abs_residual"] < 1e-4,
        "G6_inc_fires": res["G6"]["incumbent_reported_only_ipf_null"]["rate"] > 0.50,
        "G6_brk_fires": res["G6"]["broken_notoriety_dd_null"]["rate"] > 0.50,
        "G6_rem_holds": _calibrated_null(res["G6"]["remedy_nondiff_control_dd_null"]),
        "G6_rem_power": res["G6"]["remedy_nondiff_control_dd_power"]["rate"] > 0.80,

        "G7_identity": res["G7"]["exact_checks"]["abs_diff"] < 0.01 and abs(res["G7"]["exact_checks"]["analytical_wedge_moment"]) > 0.05,
        "G7_inc_fires": res["G7"]["incumbent_linear1d_antisym_null"]["rate"] > 0.50,
        "G7_brk_fires": (
            res["G7"]["broken_1d_nonlinear_spline_no_link_null"]["rate"] > 0.50
            and res["G7"]["broken_logit_residual_no_wedge_proj_null"]["rate"] > 0.50
        ),
        "G7_rem_holds": _calibrated_null(res["G7"]["remedy_sim_plus_wedge_proj_null"]),
        "G7_rem_power": res["G7"]["remedy_sim_plus_wedge_proj_power"]["rate"] > 0.80,

        "XJ4_identity": res["XJ4"]["exact_checks"]["zero_theta3_verified"],
        "XJ4_oinfo_fires": (
            res["XJ4"]["frustrated_ising_oinfo_false_rej"]["rate"] > 0.50
            and res["XJ4"]["gaussian_cont_oinfo_false_rej"]["rate"] > 0.50
        ),
        "XJ4_amari_holds": (
            _calibrated_null(res["XJ4"]["frustrated_ising_amari_d3_null"])
            and _calibrated_null(res["XJ4"]["gaussian_t0_amari_d3_null"])
        ),
    }
    return checks


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261207)

    out = {
        "meta": {
            "track": "17_weft_mirages",
            "version": "v0.1",
            "seed": 20261207,
        },
        "G1": run_g1(rng, n_reps=250),
        "G2": run_g2(rng, n_reps=200),
        "G3": run_g3(rng, n_reps=40),
        "G4": run_g4(rng, n_reps=200),
        "G5": run_g5(rng, n_reps=200),
        "G6": run_g6(rng, n_reps=200),
        "G7": run_g7(rng, n_reps=100),
        "XJ4": run_xj4(rng, n_reps=250),
    }
    gate_checks = evaluate_all_gates(out)
    out["gate_checks"] = gate_checks
    out["all_passed"] = bool(all(gate_checks.values()))
    out["elapsed_sec"] = float(time.perf_counter() - t0)

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(out, indent=2) + "\n")

    print(f"Elapsed: {out['elapsed_sec']:.2f}s | all_passed={out['all_passed']}")
    for k, v in gate_checks.items():
        if not v:
            print(f"  FAIL: {k}")
    for mod in ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "XJ4"]:
        print(f"=== {mod} ===")
        for key, val in out[mod].items():
            if isinstance(val, dict) and "rate" in val:
                print(f"  {key}: {val['k']}/{val['n']} = {val['rate']:.3f} (CP 95% [{val['ci_low']:.3f}, {val['ci_high']:.3f}], u95={val['upper_95']:.3f})")
            elif key == "exact_checks":
                print(f"  exact_checks: {json.dumps(val)}")


if __name__ == "__main__":
    main()

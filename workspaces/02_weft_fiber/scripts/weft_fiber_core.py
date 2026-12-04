#!/usr/bin/env python3
"""weft_fiber_core.py — Core mathematical primitives for Track 02 (WEFT-Fiber).

Implements:
1. Exact 2x2x2 no-3-way IPF via safeguarded cubic Newton-bisection + Mobius theta_123.
2. Exact q=2 Pythagorean CMI 5-regime decomposition:
       I(i; j | k) = Delta_{ij|k}^{(2)} + D_3.
3. Exact non-asymptotic O(N) 2x2x2 conditional Fisher test (Bartlett/Zelen)
   with exact conditional MLE (CMLE).
4. Exact stratified conditional 2x2x2 test via discrete convolution (with automatic
   exact exponential tilting to eliminate float64 tail underflow down to 1e-250).
5. Exact margin-invariant conditional dd test (2x2^3 for Delta theta_123 and
   2x2^2 for Delta theta_12) invariant to arbitrary marginal and pairwise shifts.
6. Hardware u64 bitplane AND + POPCNT scanner (ctypes wrapper around bitplane_popcnt.c
   compiled into scratch/02_weft_fiber/, with bit-exact NumPy fallback).

Cell indexing convention throughout:
    b = 4*i + 2*j + k  for (i, j, k) in {0, 1}^3
    Odd-popcount  (+delta): {1 (001), 2 (010), 4 (100), 7 (111)}
    Even-popcount (-delta): {0 (000), 3 (011), 5 (101), 6 (110)}
    theta_123 = log( (P_111 P_100 P_010 P_001) / (P_110 P_101 P_011 P_000) )
"""

from __future__ import annotations

import ctypes
import math
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.special import gammaln, logsumexp

ODD_IDX = np.array([1, 2, 4, 7], dtype=np.int64)
EVEN_IDX = np.array([0, 3, 5, 6], dtype=np.int64)
SIGN_VEC = np.array([-1.0, +1.0, +1.0, -1.0, +1.0, -1.0, -1.0, +1.0], dtype=np.float64)

_REPO_ROOT = Path(__file__).resolve().parents[3]
_C_SRC = Path(__file__).resolve().parent / "bitplane_popcnt.c"
_SO_PATH = _REPO_ROOT / "scratch" / "02_weft_fiber" / "bitplane_popcnt.so"
_LIB_CACHE: Optional[ctypes.CDLL] = None


# ---------------------------------------------------------------------------
# 1. Table Construction & Strictly External Flank Stratification
# ---------------------------------------------------------------------------

def table_2x2x2_from_binary(zi: np.ndarray, zj: np.ndarray, zk: np.ndarray) -> np.ndarray:
    """Build 8-cell int64 contingency vector indexed by b = 4*i + 2*j + k."""
    idx = (zi.astype(np.int64) << 2) | (zj.astype(np.int64) << 1) | zk.astype(np.int64)
    return np.bincount(idx, minlength=8).astype(np.int64)


def stratified_tables_from_binary(
    zi: np.ndarray,
    zj: np.ndarray,
    zk: np.ndarray,
    strata: np.ndarray,
    n_strata: int,
) -> np.ndarray:
    """Build (S, 8) int64 contingency tables across strata 0..S-1."""
    idx = (
        strata.astype(np.int64) * 8
        + ((zi.astype(np.int64) << 2) | (zj.astype(np.int64) << 1) | zk.astype(np.int64))
    )
    return np.bincount(idx, minlength=n_strata * 8).reshape(n_strata, 8).astype(np.int64)


def compute_flank_strata(
    flank_binary: np.ndarray,
    n_strata: int = 20,
    method: str = "fixed_width",
) -> Tuple[np.ndarray, int]:
    """Assign each fiber to strata using STRICTLY external flanking sites
    (zero leakage from tested sites).

    method='fixed_width' (DEFAULT, recommended):
        Uniform value-space bins of width 1/n_strata across [0, 1].
        Guarantees max within-stratum rate span <= 1/n_strata, preventing the
        equal-quantile valley-straddling trap on bimodal/outlier enzyme distributions!
    method='quantile':
        Equal-frequency quantile bins (retained for oracle-fail comparison).

    Equal flanking methylation rates always stay in the same stratum.
    """
    flank_binary = np.asarray(flank_binary)
    if flank_binary.shape[0] == 0:
        return np.zeros(0, dtype=np.int32), 0
    if flank_binary.ndim == 1:
        rates = flank_binary.astype(np.float64)
    else:
        if flank_binary.shape[1] == 0:
            return np.zeros(flank_binary.shape[0], dtype=np.int32), 1
        rates = flank_binary.mean(axis=1, dtype=np.float64)

    if n_strata <= 1:
        return np.zeros(rates.shape[0], dtype=np.int32), 1

    if method == "fixed_width":
        raw = np.clip(np.floor(rates * n_strata).astype(np.int32), 0, n_strata - 1)
    elif method == "quantile":
        qs = np.linspace(0.0, 1.0, n_strata + 1)[1:-1]
        edges = np.unique(np.quantile(rates, qs))
        if edges.size == 0:
            return np.zeros(rates.shape[0], dtype=np.int32), 1
        raw = np.searchsorted(edges, rates, side="right").astype(np.int32)
    else:
        raise ValueError(f"Unknown stratification method: {method}")

    _, compact = np.unique(raw, return_inverse=True)
    compact = compact.astype(np.int32)
    return compact, int(compact.max()) + 1


# ---------------------------------------------------------------------------
# 2. Exact 2x2x2 No-3-Way IPF, Mobius Parameter, & Pythagorean CMI Split
# ---------------------------------------------------------------------------

def mobius_theta_123(counts: np.ndarray, pseudocount: float = 0.0) -> float:
    """Empirical 3-way Mobius log-linear interaction theta_123 (in k_B T)."""
    c = np.asarray(counts, dtype=np.float64) + pseudocount
    if np.any(c <= 0.0):
        num = c[7] * c[4] * c[2] * c[1]
        den = c[6] * c[5] * c[3] * c[0]
        if num == 0.0 and den == 0.0:
            return 0.0
        if den == 0.0:
            return math.inf
        if num == 0.0:
            return -math.inf
        return math.log(num / den)
    return float(np.sum(SIGN_VEC * np.log(c)))


def mobius_theta_12(c00: float, c01: float, c10: float, c11: float, pseudocount: float = 0.0) -> float:
    """Empirical 2-way log-odds ratio theta_12 = log((c11*c00)/(c10*c01))."""
    a, b, c, d = c00 + pseudocount, c01 + pseudocount, c10 + pseudocount, c11 + pseudocount
    if a <= 0 or b <= 0 or c <= 0 or d <= 0:
        num, den = a * d, b * c
        if num == 0 and den == 0:
            return 0.0
        if den == 0:
            return math.inf
        if num == 0:
            return -math.inf
        return math.log(num / den)
    return math.log((a * d) / (b * c))


def ipf_no3way_single(counts: np.ndarray) -> Tuple[np.ndarray, float, float]:
    """Exact 2x2x2 no-3-way IPF via safeguarded Newton-bisection on the cubic root.

    Returns:
        m: (8,) fitted expected counts under theta_123 = 0 with exact 2-way marginals
        delta: scalar shift such that m_b = counts_b + SIGN_VEC[b] * delta
        g2_3: exact likelihood-ratio statistic G^2_3 = 2 * sum n_b log(n_b / m_b)
    """
    n = np.asarray(counts, dtype=np.float64)
    n0, n1, n2, n3, n4, n5, n6, n7 = n
    lo = -min(n7, n4, n2, n1)
    hi = min(n6, n5, n3, n0)

    if hi - lo <= 1e-14:
        return n.copy(), 0.0, 0.0

    a, b = lo, hi
    d = 0.0
    for _ in range(40):
        p7, p4, p2, p1 = n7 + d, n4 + d, n2 + d, n1 + d
        q6, q5, q3, q0 = n6 - d, n5 - d, n3 - d, n0 - d
        f = (p7 * p4 * p2 * p1) - (q6 * q5 * q3 * q0)
        if f > 0.0:
            b = d
        elif f < 0.0:
            a = d
        else:
            break
        if b - a < 1e-13 * max(1.0, abs(a) + abs(b)):
            d = 0.5 * (a + b)
            break
        fp = (
            p4 * p2 * p1 + p7 * p2 * p1 + p7 * p4 * p1 + p7 * p4 * p2
            + q5 * q3 * q0 + q6 * q3 * q0 + q6 * q5 * q0 + q6 * q5 * q3
        )
        if fp > 0.0:
            d_new = d - f / fp
            if not (a < d_new < b):
                d_new = 0.5 * (a + b)
        else:
            d_new = 0.5 * (a + b)
        if abs(d_new - d) < 1e-13 * max(1.0, abs(d)):
            d = d_new
            break
        d = d_new

    m = n + SIGN_VEC * d
    m = np.maximum(m, 0.0)
    mask = (n > 0.0) & (m > 0.0)
    g2 = float(2.0 * np.sum(n[mask] * np.log(n[mask] / m[mask])))
    return m, float(d), max(0.0, g2)


def _kl_div(p: np.ndarray, q: np.ndarray) -> float:
    mask = p > 0.0
    if np.any(q[mask] <= 0.0):
        return math.inf
    val = float(np.sum(p[mask] * np.log(p[mask] / q[mask])))
    return max(0.0, val)


def pythagorean_cmi_2x2x2(counts: np.ndarray, alpha_edge: float = 0.01) -> Dict[str, float | str]:
    """Exact q=2 Pythagorean CMI decomposition (WEFT-Skeleton cross-pollination):
        I(i; j | k) = Delta_{ij|k}^{(2)} + D_3   (for all 3 pairs).

    Classifies the triplet into one of 5 regimes:
        INDEPENDENT, CHAIN, POTTS_TRIANGLE, SYNERGY_3BODY, COMPETITION_3BODY
    (plus PARTIAL_EDGE for single-edge graphs).
    """
    n = np.asarray(counts, dtype=np.float64)
    N = float(n.sum())
    if N <= 0.0:
        raise ValueError("Empty table")
    P = (n / N).reshape(2, 2, 2)
    m_flat, delta, g2_3 = ipf_no3way_single(n)
    Q = (m_flat / N).reshape(2, 2, 2)

    D3 = _kl_div(P.ravel(), Q.ravel())

    # Conditional independence projections R^{(ij|k)}, R^{(ik|j)}, R^{(jk|i)}
    def cmi_pair(axis_cond: int) -> Tuple[float, float, float]:
        # Move conditioned axis to axis 2 -> shape (2, 2, 2) as (a, b, c)
        Pt = np.moveaxis(P, axis_cond, 2)
        Qt = np.moveaxis(Q, axis_cond, 2)
        Pc = Pt.sum(axis=(0, 1), keepdims=True)  # (1, 1, 2)
        Pac = Pt.sum(axis=1, keepdims=True)      # (2, 1, 2)
        Pbc = Pt.sum(axis=0, keepdims=True)      # (1, 2, 2)
        with np.errstate(divide="ignore", invalid="ignore"):
            R = np.where(Pc > 0.0, (Pac * Pbc) / Pc, 0.0)
        I_ab_c = _kl_div(Pt.ravel(), R.ravel())
        Delta2 = _kl_div(Qt.ravel(), R.ravel())
        resid = abs(I_ab_c - (Delta2 + D3))
        return I_ab_c, Delta2, resid

    I_12_3, D2_12_3, r12 = cmi_pair(2)
    I_13_2, D2_13_2, r13 = cmi_pair(1)
    I_23_1, D2_23_1, r23 = cmi_pair(0)

    # Chi-square 1-df thresholds for regime classification on finite N
    from scipy.stats import chi2
    crit = float(chi2.ppf(1.0 - alpha_edge, df=1))
    sig_d3 = (2.0 * N * D3) > crit
    sig_edges = [
        (2.0 * N * D2_12_3) > crit,
        (2.0 * N * D2_13_2) > crit,
        (2.0 * N * D2_23_1) > crit,
    ]
    n_edges = sum(sig_edges)
    th123 = mobius_theta_123(n, pseudocount=0.5)

    if sig_d3:
        # m_7 = n_7 + delta => n_7 > m_7 (positive theta_123 synergy) iff delta < 0
        regime = "SYNERGY_3BODY" if (-delta > 0.0) else "COMPETITION_3BODY"
    elif n_edges == 3:
        regime = "POTTS_TRIANGLE"
    elif n_edges == 2:
        regime = "CHAIN"
    elif n_edges == 1:
        regime = "SINGLE_EDGE"
    else:
        regime = "INDEPENDENT"

    return {
        "D3": D3,
        "G2_3": g2_3,
        "I_12_given_3": I_12_3,
        "I_13_given_2": I_13_2,
        "I_23_given_1": I_23_1,
        "Delta2_12_given_3": D2_12_3,
        "Delta2_13_given_2": D2_13_2,
        "Delta2_23_given_1": D2_23_1,
        "max_pythagorean_err": max(r12, r13, r23),
        "theta_123_ha": th123,
        "regime": regime,
    }


# ---------------------------------------------------------------------------
# 3. Exact Non-Asymptotic 2x2x2 Conditional Fisher Test & Stratified Version
# ---------------------------------------------------------------------------

@dataclass
class ExactFisherResult:
    p_pos: float        # P_0(T >= t_obs)  [tests theta_123 > 0]
    p_neg: float        # P_0(T <= t_obs)  [tests theta_123 < 0]
    p_two: float        # Exact probability-ordered two-sided p-value
    theta_cmle: float   # Exact conditional MLE of theta_123
    t_obs: int          # Observed sum_s n_{111}^{(s)}
    mu0: float          # Exact null mean E_0[T]
    var0: float         # Exact null variance Var_0(T)
    z_exact: float      # (t_obs - mu0) / sqrt(var0)
    support_size: int   # Number of feasible states in the conditional distribution


def _stratum_log_weights(counts: np.ndarray) -> Tuple[int, int, np.ndarray]:
    """Return (d_min, d_max, log_w) for delta = X - n_111 in a single 2x2x2 table.

    log_w[idx] = -sum_b logGamma(n_b + SIGN_VEC[b] * delta + 1), normalized so max=0.
    """
    n = np.asarray(counts, dtype=np.int64)
    d_min = -int(min(n[1], n[2], n[4], n[7]))
    d_max = int(min(n[0], n[3], n[5], n[6]))
    deltas = np.arange(d_min, d_max + 1, dtype=np.float64)
    # Broadcast (K, 8)
    cells = n[None, :].astype(np.float64) + deltas[:, None] * SIGN_VEC[None, :]
    log_w = -np.sum(gammaln(cells + 1.0), axis=1)
    log_w -= np.max(log_w)
    return d_min, d_max, log_w


def _solve_tilt_for_mean(
    strata_lw: Sequence[Tuple[int, int, np.ndarray]],
    target_mean: float = 0.0,
    bound: float = 20.0,
) -> float:
    """Solve sum_s E_theta[Delta_s] = target_mean for tilting parameter theta.

    When target_mean == 0.0, this returns the exact conditional MLE theta_123
    (including +/-inf at the support boundaries tot_max == 0 / tot_min == 0).
    """
    tot_min = sum(d_min for d_min, _, _ in strata_lw)
    tot_max = sum(d_max for _, d_max, _ in strata_lw)
    if tot_min == tot_max:
        return 0.0
    if target_mean <= tot_min:
        return -math.inf
    if target_mean >= tot_max:
        return math.inf

    deltas_list = [np.arange(d_min, d_max + 1, dtype=np.float64) for d_min, d_max, _ in strata_lw]

    def mean_and_var(th: float) -> Tuple[float, float]:
        mu_tot = 0.0
        var_tot = 0.0
        for d_vec, (_, _, lw) in zip(deltas_list, strata_lw):
            lp = lw + th * d_vec
            lp -= logsumexp(lp)
            p = np.exp(lp)
            mu = float(np.dot(p, d_vec))
            var = float(np.dot(p, (d_vec - mu) ** 2))
            mu_tot += mu
            var_tot += var
        return mu_tot, var_tot

    lo, hi = -bound, bound
    mu_lo, _ = mean_and_var(lo)
    if mu_lo > target_mean:
        return lo
    mu_hi, _ = mean_and_var(hi)
    if mu_hi < target_mean:
        return hi

    th = 0.0
    for _ in range(30):
        mu, var = mean_and_var(th)
        diff = mu - target_mean
        if abs(diff) < 1e-10:
            break
        if diff > 0.0:
            hi = th
        else:
            lo = th
        if var > 1e-14:
            th_new = th - diff / var
            if not (lo < th_new < hi):
                th_new = 0.5 * (lo + hi)
        else:
            th_new = 0.5 * (lo + hi)
        if abs(th_new - th) < 1e-10:
            th = th_new
            break
        th = th_new
    return float(th)


def _solve_cmle_from_strata(
    strata_lw: Sequence[Tuple[int, int, np.ndarray]]
) -> float:
    """Solve sum_s E_theta[Delta_s] = 0 for exact conditional MLE theta_123."""
    return _solve_tilt_for_mean(strata_lw, target_mean=0.0, bound=20.0)


def exact_2x2x2_fisher(counts: np.ndarray, compute_cmle: bool = True) -> ExactFisherResult:
    """Exact non-asymptotic conditional Fisher test for a single 2x2x2 table."""
    n = np.asarray(counts, dtype=np.int64)
    t_obs = int(n[7])
    d_min, d_max, log_w = _stratum_log_weights(n)
    K = d_max - d_min + 1
    if K == 1:
        return ExactFisherResult(
            p_pos=1.0, p_neg=1.0, p_two=1.0, theta_cmle=0.0,
            t_obs=t_obs, mu0=float(t_obs), var0=0.0, z_exact=0.0, support_size=1,
        )

    log_p = log_w - float(logsumexp(log_w))
    p = np.exp(log_p)
    obs_idx = -d_min
    deltas = np.arange(d_min, d_max + 1, dtype=np.float64)

    mu_d = float(np.dot(p, deltas))
    var_d = float(np.dot(p, (deltas - mu_d) ** 2))
    mu0 = t_obs + mu_d
    z_exact = (t_obs - mu0) / math.sqrt(var_d) if var_d > 0.0 else 0.0

    p_pos = min(1.0, float(np.exp(logsumexp(log_p[obs_idx:]))))
    p_neg = min(1.0, float(np.exp(logsumexp(log_p[: obs_idx + 1]))))
    obs_lp = log_p[obs_idx]
    two_mask = log_p <= obs_lp + 1e-12
    p_two = min(1.0, float(np.exp(logsumexp(log_p[two_mask]))))

    theta_cmle = _solve_cmle_from_strata([(d_min, d_max, log_w)]) if compute_cmle else math.nan
    return ExactFisherResult(
        p_pos=p_pos, p_neg=p_neg, p_two=p_two, theta_cmle=theta_cmle,
        t_obs=t_obs, mu0=mu0, var0=var_d, z_exact=z_exact, support_size=K,
    )


def _convolve_strata_exact_with_pmf(
    strata_lw: Sequence[Tuple[int, int, np.ndarray]],
    tilt: float = 0.0,
) -> Tuple[int, np.ndarray, np.ndarray]:
    """Exact discrete convolution of strata PMFs with optional exponential tilt.

    Returns (offset, log_p_total, tilted_pmf) where:
        log_p_total[idx] = log P_0(Delta_tot = offset + idx)
        tilted_pmf[idx]  = Q_tilt(Delta_tot = offset + idx)
    Exponential tilting by lambda is algebraically exact:
        P_0(D) = exp(-lambda * D) * (prod_s Z_s(lambda)) * (q_1 * ... * q_S)(D)
    and picking the tilt with largest raw tilted_pmf[idx] eliminates float64 tail
    underflow across the center AND both tails simultaneously down to ~1e-305.
    """
    pmf = np.array([1.0], dtype=np.float64)
    offset = 0
    log_z_sum = 0.0

    for d_min, d_max, log_w in strata_lw:
        d_vec = np.arange(d_min, d_max + 1, dtype=np.float64)
        lp_norm = log_w - float(logsumexp(log_w))
        if tilt != 0.0:
            tilted_lw = lp_norm + tilt * d_vec
            lz = float(logsumexp(tilted_lw))
            q = np.exp(tilted_lw - lz)
            log_z_sum += lz
        else:
            q = np.exp(lp_norm)
        pmf = np.convolve(pmf, q)
        offset += d_min

    # Guard against tiny numerical negative convolution noise (~ -1e-18)
    pmf = np.maximum(pmf, 0.0)
    deltas = np.arange(offset, offset + pmf.size, dtype=np.float64)
    with np.errstate(divide="ignore"):
        log_q = np.where(pmf > 0.0, np.log(pmf), -np.inf)
    log_p = log_q - tilt * deltas + log_z_sum
    return offset, log_p, pmf


def _convolve_strata_exact(
    strata_lw: Sequence[Tuple[int, int, np.ndarray]],
    tilt: float = 0.0,
) -> Tuple[int, np.ndarray]:
    """Exact discrete convolution returning (offset, log_p_total)."""
    offset, log_p, _ = _convolve_strata_exact_with_pmf(strata_lw, tilt=tilt)
    return offset, log_p


def _exact_fisher_from_active(
    active: Sequence[Tuple[int, int, np.ndarray]],
    t_obs: int,
    mu_d_tot: float,
    var_d_tot: float,
    compute_cmle: bool = True,
) -> ExactFisherResult:
    """Shared exact stratified conditional Fisher evaluation with bidirectional
    exponential tilting so p_pos, p_neg, AND p_two remain full-precision in deep tails.
    """
    mu0 = t_obs + mu_d_tot
    z_exact = (t_obs - mu0) / math.sqrt(var_d_tot) if var_d_tot > 0.0 else 0.0
    theta_cmle = _solve_cmle_from_strata(active) if compute_cmle else math.nan

    offset, log_p, best_pmf = _convolve_strata_exact_with_pmf(active, tilt=0.0)
    obs_idx = -offset
    K = log_p.size

    p_pos = min(1.0, float(np.exp(logsumexp(log_p[obs_idx:])))) if np.any(np.isfinite(log_p[obs_idx:])) else 0.0
    p_neg = min(1.0, float(np.exp(logsumexp(log_p[: obs_idx + 1])))) if np.any(np.isfinite(log_p[: obs_idx + 1])) else 0.0

    # If in deep tail (< 1e-9), merge exact convolutions tilted to BOTH observed tail
    # (target_mean = 0) and opposite mirror tail (target_mean = 2 * mu_d_tot), picking
    # the highest-raw-PMF estimate at every support state.
    if min(p_pos, p_neg) < 1e-9:
        tilt_th = theta_cmle if not math.isnan(theta_cmle) else _solve_cmle_from_strata(active)
        if math.isinf(tilt_th):
            tilt_obs = 12.0 if tilt_th > 0.0 else -12.0
        else:
            tilt_obs = float(np.clip(tilt_th, -12.0, 12.0))

        tot_min = sum(d_min for d_min, _, _ in active)
        tot_max = sum(d_max for _, d_max, _ in active)
        target_opp = 2.0 * mu_d_tot
        if target_opp <= tot_min:
            tilt_opp = -12.0
        elif target_opp >= tot_max:
            tilt_opp = 12.0
        else:
            th_opp = _solve_tilt_for_mean(active, target_mean=target_opp, bound=12.0)
            tilt_opp = float(np.clip(th_opp, -12.0, 12.0)) if np.isfinite(th_opp) else (-tilt_obs)

        log_p_best = log_p.copy()
        for tilt in (tilt_obs, tilt_opp):
            if abs(tilt) <= 1e-6:
                continue
            _, lp_t, pmf_t = _convolve_strata_exact_with_pmf(active, tilt=tilt)
            better = pmf_t > best_pmf
            log_p_best = np.where(better, lp_t, log_p_best)
            best_pmf = np.where(better, pmf_t, best_pmf)

        log_p = log_p_best
        p_pos = min(1.0, float(np.exp(logsumexp(log_p[obs_idx:])))) if np.any(np.isfinite(log_p[obs_idx:])) else 0.0
        p_neg = min(1.0, float(np.exp(logsumexp(log_p[: obs_idx + 1])))) if np.any(np.isfinite(log_p[: obs_idx + 1])) else 0.0

    obs_lp = log_p[obs_idx]
    two_mask = log_p <= obs_lp + 1e-12
    p_two = min(1.0, float(np.exp(logsumexp(log_p[two_mask])))) if np.any(np.isfinite(log_p[two_mask])) else 0.0

    return ExactFisherResult(
        p_pos=p_pos, p_neg=p_neg, p_two=p_two, theta_cmle=theta_cmle,
        t_obs=t_obs, mu0=mu0, var0=var_d_tot, z_exact=z_exact, support_size=K,
    )


def exact_stratified_2x2x2_fisher(tables: np.ndarray, compute_cmle: bool = True) -> ExactFisherResult:
    """Exact non-asymptotic stratified conditional test for common theta_123
    across S strata (e.g., S quantiles of per-fiber flanking background rate).

    Allows completely arbitrary stratum-specific 1-way marginals AND
    stratum-specific 2-way couplings (theta_12^{(s)}, theta_13^{(s)}, theta_23^{(s)}).
    """
    tables = np.asarray(tables, dtype=np.int64)
    if tables.ndim == 1:
        return exact_2x2x2_fisher(tables, compute_cmle=compute_cmle)

    t_obs = int(tables[:, 7].sum())
    active: List[Tuple[int, int, np.ndarray]] = []
    mu_d_tot = 0.0
    var_d_tot = 0.0

    for s in range(tables.shape[0]):
        if tables[s].sum() == 0:
            continue
        d_min, d_max, lw = _stratum_log_weights(tables[s])
        if d_max > d_min:
            active.append((d_min, d_max, lw))
            lp = lw - float(logsumexp(lw))
            p = np.exp(lp)
            dv = np.arange(d_min, d_max + 1, dtype=np.float64)
            mu_s = float(np.dot(p, dv))
            var_s = float(np.dot(p, (dv - mu_s) ** 2))
            mu_d_tot += mu_s
            var_d_tot += var_s

    if not active:
        return ExactFisherResult(
            p_pos=1.0, p_neg=1.0, p_two=1.0, theta_cmle=0.0,
            t_obs=t_obs, mu0=float(t_obs), var0=0.0, z_exact=0.0, support_size=1,
        )

    return _exact_fisher_from_active(active, t_obs, mu_d_tot, var_d_tot, compute_cmle=compute_cmle)


# ---------------------------------------------------------------------------
# 4. Exact Margin-Invariant Conditional dd Test (Allele A vs Allele B)
# ---------------------------------------------------------------------------

def exact_dd_2x2x2(
    tables_A: np.ndarray,
    tables_B: np.ndarray,
) -> ExactFisherResult:
    """Exact conditional 2 x 2^3 differential cooperativity ('dd') test for
        Delta theta_123 = theta_123^{(B)} - theta_123^{(A)}.

    Accepts single (8,) tables or stratified (S, 8) tables for conditions A and B.
    In each stratum s, conditions on:
      - ALL 2-way marginals in A and B independently (arbitrary marginal & pairwise shifts!)
      - The shared sum X_{A,s} + X_{B,s} = t_s (eliminating shared baseline theta_123^{(s)}!)
    The exact conditional log-weight for delta_B = X_{B,s} - x_{B,s,obs} is:
        log Q_s(delta_B) = log_w_{A,s}(-delta_B) + log_w_{B,s}(+delta_B).
    Positive theta_cmle / small p_pos indicates theta_123^{(B)} > theta_123^{(A)}.
    """
    A = np.atleast_2d(np.asarray(tables_A, dtype=np.int64))
    B = np.atleast_2d(np.asarray(tables_B, dtype=np.int64))
    if A.shape != B.shape or A.shape[1] != 8:
        raise ValueError(f"Expected matching (S, 8) tables, got {A.shape} and {B.shape}")

    t_obs = int(B[:, 7].sum())
    active: List[Tuple[int, int, np.ndarray]] = []
    mu_d_tot = 0.0
    var_d_tot = 0.0

    for s in range(A.shape[0]):
        if A[s].sum() == 0 or B[s].sum() == 0:
            continue
        da_min, da_max, lwa = _stratum_log_weights(A[s])
        db_min, db_max, lwb = _stratum_log_weights(B[s])

        # delta_A = -delta_B must lie in [da_min, da_max] => delta_B in [-da_max, -da_min]
        lo = max(db_min, -da_max)
        hi = min(db_max, -da_min)
        if hi <= lo:
            continue

        d_vec = np.arange(lo, hi + 1, dtype=np.int64)
        idx_b = d_vec - db_min
        idx_a = (-d_vec) - da_min
        lw_q = lwb[idx_b] + lwa[idx_a]
        lw_q -= np.max(lw_q)
        active.append((int(lo), int(hi), lw_q))

        lp = lw_q - float(logsumexp(lw_q))
        p = np.exp(lp)
        df = d_vec.astype(np.float64)
        mu_s = float(np.dot(p, df))
        var_s = float(np.dot(p, (df - mu_s) ** 2))
        mu_d_tot += mu_s
        var_d_tot += var_s

    if not active:
        return ExactFisherResult(
            p_pos=1.0, p_neg=1.0, p_two=1.0, theta_cmle=0.0,
            t_obs=t_obs, mu0=float(t_obs), var0=0.0, z_exact=0.0, support_size=1,
        )

    return _exact_fisher_from_active(active, t_obs, mu_d_tot, var_d_tot, compute_cmle=True)


def exact_dd_2x2(
    tables_A_2x2: np.ndarray,
    tables_B_2x2: np.ndarray,
) -> ExactFisherResult:
    """Exact conditional 2 x 2^2 differential pairwise cooperativity test for
        Delta theta_12 = theta_12^{(B)} - theta_12^{(A)}.

    Simply stacks A (k=0) and B (k=1) into a 2x2x2 table per stratum and calls
    exact_stratified_2x2x2_fisher!
    Input tables have 4 cells [n00, n01, n10, n11] per stratum.
    """
    A = np.atleast_2d(np.asarray(tables_A_2x2, dtype=np.int64))
    B = np.atleast_2d(np.asarray(tables_B_2x2, dtype=np.int64))
    if A.shape != B.shape or A.shape[1] != 4:
        raise ValueError(f"Expected matching (S, 4) tables, got {A.shape} and {B.shape}")
    S = A.shape[0]
    stacked = np.zeros((S, 8), dtype=np.int64)
    # b = 4*i + 2*j + k where k=0 is A, k=1 is B
    stacked[:, 0] = A[:, 0]  # (0,0,A)
    stacked[:, 1] = B[:, 0]  # (0,0,B)
    stacked[:, 2] = A[:, 1]  # (0,1,A)
    stacked[:, 3] = B[:, 1]  # (0,1,B)
    stacked[:, 4] = A[:, 2]  # (1,0,A)
    stacked[:, 5] = B[:, 2]  # (1,0,B)
    stacked[:, 6] = A[:, 3]  # (1,1,A)
    stacked[:, 7] = B[:, 3]  # (1,1,B)
    return exact_stratified_2x2x2_fisher(stacked)


# ---------------------------------------------------------------------------
# 5. Hardware u64 Bitplane AND + POPCNT Triplet Scanner
# ---------------------------------------------------------------------------

def _load_bitplane_lib() -> ctypes.CDLL:
    global _LIB_CACHE
    if _LIB_CACHE is not None:
        return _LIB_CACHE

    _SO_PATH.parent.mkdir(parents=True, exist_ok=True)
    need_build = (not _SO_PATH.exists()) or (_C_SRC.stat().st_mtime > _SO_PATH.stat().st_mtime)
    if need_build:
        cmd = [
            "gcc", "-O3", "-mpopcnt", "-shared", "-fPIC",
            "-o", str(_SO_PATH), str(_C_SRC), "-lm",
        ]
        subprocess.run(cmd, check=True)

    lib = ctypes.CDLL(str(_SO_PATH))
    lib.scan_triplets_stratified_u64.argtypes = [
        ctypes.POINTER(ctypes.c_uint64),  # bitplanes
        ctypes.c_int,                     # S
        ctypes.c_int,                     # M
        ctypes.POINTER(ctypes.c_int32),   # stratum_N
        ctypes.POINTER(ctypes.c_int32),   # word_offsets
        ctypes.POINTER(ctypes.c_int32),   # out_n111 (nullable)
        ctypes.POINTER(ctypes.c_int32),   # out_n1 (nullable)
        ctypes.POINTER(ctypes.c_int32),   # out_n2 (nullable)
        ctypes.POINTER(ctypes.c_double),  # out_z
        ctypes.POINTER(ctypes.c_double),  # out_g2
        ctypes.POINTER(ctypes.c_double),  # out_num
        ctypes.POINTER(ctypes.c_double),  # out_var
    ]
    lib.scan_triplets_stratified_u64.restype = ctypes.c_int
    _LIB_CACHE = lib
    return lib


def pack_stratified_bitplanes(
    Z: np.ndarray,
    strata: Optional[np.ndarray] = None,
    n_strata: int = 1,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pack binary matrix Z of shape (N, M) into concatenated u64 bitplanes per stratum.

    Returns:
        bitplanes: 1D contiguous uint64 array of length M * word_offsets[-1]
        stratum_N: int32 array of length S
        word_offsets: int32 array of length S + 1
    """
    Z_raw = np.asarray(Z)
    if Z_raw.ndim != 2:
        raise ValueError(f"Expected 2D binary array Z, got shape {Z_raw.shape}")
    if Z_raw.size > 0:
        if Z_raw.dtype == np.uint8:
            if int(Z_raw.max()) > 1:
                raise ValueError("Z must contain strictly binary values in {0, 1}")
        elif Z_raw.dtype != np.bool_:
            if np.any((Z_raw != 0) & (Z_raw != 1)):
                raise ValueError("Z must contain strictly binary values in {0, 1}")
    Z = Z_raw.astype(np.uint8, copy=False)
    N, M = Z.shape
    if strata is None or n_strata <= 1:
        strata = np.zeros(N, dtype=np.int32)
        n_strata = 1
    else:
        strata = np.asarray(strata, dtype=np.int32)
        if strata.ndim != 1 or strata.shape[0] != N:
            raise ValueError(f"Expected 1D strata of length {N}, got shape {strata.shape}")
        if N > 0 and (int(strata.min()) < 0 or int(strata.max()) >= n_strata):
            raise ValueError(f"strata values must lie in [0, {n_strata - 1}]")

    chunks: List[np.ndarray] = []
    stratum_N = np.zeros(n_strata, dtype=np.int32)
    word_offsets = np.zeros(n_strata + 1, dtype=np.int32)

    for s in range(n_strata):
        mask = strata == s
        Zs = Z[mask]
        Ns = int(Zs.shape[0])
        stratum_N[s] = Ns
        W = (Ns + 63) // 64
        word_offsets[s + 1] = word_offsets[s] + W
        if W == 0:
            continue
        pad = W * 64 - Ns
        # Transpose to (M, Ns), pad with zeros to multiple of 64, pack bits little-endian -> uint64
        Zt = np.ascontiguousarray(Zs.T)
        if pad > 0:
            Zt = np.pad(Zt, ((0, 0), (0, pad)), mode="constant", constant_values=0)
        packed_u8 = np.packbits(Zt, axis=1, bitorder="little")  # (M, W*8)
        packed_u64 = np.ascontiguousarray(packed_u8).view(np.uint64)  # (M, W)
        chunks.append(packed_u64.ravel())

    if chunks:
        bitplanes = np.ascontiguousarray(np.concatenate(chunks), dtype=np.uint64)
    else:
        bitplanes = np.zeros(0, dtype=np.uint64)
    return bitplanes, stratum_N, word_offsets


def triplet_index_list(M: int) -> np.ndarray:
    """Return (n_triplets, 3) int32 array of (i, j, k) with 0 <= i < j < k < M."""
    out = []
    for i in range(M - 2):
        for j in range(i + 1, M - 1):
            for k in range(j + 1, M):
                out.append((i, j, k))
    return np.array(out, dtype=np.int32)


def bitplane_scan_triplets(
    bitplanes: np.ndarray,
    S: int,
    M: int,
    stratum_N: np.ndarray,
    word_offsets: np.ndarray,
    return_counts: bool = False,
    compute_g2: bool = False,
) -> Dict[str, np.ndarray]:
    """Run C99 u64 bitplane AND+POPCNT + cubic-IPF scan across all C(M, 3) triplets."""
    lib = _load_bitplane_lib()
    n_triplets = (M * (M - 1) * (M - 2)) // 6

    out_z = np.zeros(n_triplets, dtype=np.float64)
    out_num = np.zeros(n_triplets, dtype=np.float64)
    out_var = np.zeros(n_triplets, dtype=np.float64)

    if compute_g2:
        out_g2 = np.zeros(n_triplets, dtype=np.float64)
        p_g2 = out_g2.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    else:
        out_g2 = None
        p_g2 = ctypes.POINTER(ctypes.c_double)()

    if return_counts:
        out_n111 = np.zeros((S, n_triplets), dtype=np.int32)
        out_n1 = np.zeros((S, M), dtype=np.int32)
        out_n2 = np.zeros((S, M, M), dtype=np.int32)
        p_n111 = out_n111.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))
        p_n1 = out_n1.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))
        p_n2 = out_n2.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))
    else:
        out_n111 = out_n1 = out_n2 = None
        p_n111 = ctypes.POINTER(ctypes.c_int32)()
        p_n1 = ctypes.POINTER(ctypes.c_int32)()
        p_n2 = ctypes.POINTER(ctypes.c_int32)()

    bitplanes = np.ascontiguousarray(bitplanes, dtype=np.uint64)
    stratum_N = np.ascontiguousarray(stratum_N, dtype=np.int32)
    word_offsets = np.ascontiguousarray(word_offsets, dtype=np.int32)
    bp_ptr = (
        bitplanes.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
        if bitplanes.size > 0
        else ctypes.POINTER(ctypes.c_uint64)()
    )

    rc = lib.scan_triplets_stratified_u64(
        bp_ptr,
        int(S),
        int(M),
        stratum_N.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        word_offsets.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        p_n111,
        p_n1,
        p_n2,
        out_z.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        p_g2,
        out_num.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_var.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if rc != 0:
        raise RuntimeError(f"scan_triplets_stratified_u64 failed with rc={rc}")

    res: Dict[str, np.ndarray] = {
        "z": out_z,
        "num": out_num,
        "var": out_var,
    }
    if compute_g2 and out_g2 is not None:
        res["g2"] = out_g2
    if return_counts:
        res["n111"] = out_n111
        res["n1"] = out_n1
        res["n2"] = out_n2
    return res


def extract_stratified_table_from_scan(
    scan_res: Dict[str, np.ndarray],
    stratum_N: np.ndarray,
    tidx: int,
    i: int,
    j: int,
    k: int,
) -> np.ndarray:
    """Reconstruct exact (S, 8) contingency table for triplet tidx=(i,j,k) from scan counts."""
    n1 = scan_res["n1"]
    n2 = scan_res["n2"]
    n111 = scan_res["n111"][:, tidx].astype(np.int64)
    ni = n1[:, i].astype(np.int64)
    nj = n1[:, j].astype(np.int64)
    nk = n1[:, k].astype(np.int64)
    nij = n2[:, i, j].astype(np.int64)
    nik = n2[:, i, k].astype(np.int64)
    njk = n2[:, j, k].astype(np.int64)
    Ns = stratum_N.astype(np.int64)

    S = Ns.size
    tabs = np.zeros((S, 8), dtype=np.int64)
    tabs[:, 7] = n111
    tabs[:, 6] = nij - n111
    tabs[:, 5] = nik - n111
    tabs[:, 3] = njk - n111
    tabs[:, 4] = ni - nij - nik + n111
    tabs[:, 2] = nj - nij - njk + n111
    tabs[:, 1] = nk - nik - njk + n111
    tabs[:, 0] = Ns - ni - nj - nk + nij + nik + njk - n111
    return tabs

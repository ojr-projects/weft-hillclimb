#!/usr/bin/env python3
"""v01_fiber_boltzmann.py — Track 02 (WEFT-Fiber) v0.1 Boltzmann Chromatin Physics
Simulator, Adversarial Null Stress-Test, Oracle-Fail Proofs, & u64 Bitplane Benchmark.

All metrics are computed from scratch (zero hard-coded results) and written to:
    workspaces/02_weft_fiber/results/v01_boltzmann_results.json

Tests implemented:
  Test 0: Exact algebraic verification
          - Alternating-Sign Nucleosome Theorem (k=2,3,4)
          - Sliding-Nucleosome Leakage Theorem (sign flip to theta_123 > 0 when span > 147 bp)
          - q=2 Pythagorean CMI identity (WEFT-Skeleton 5-regime split)
          - Bit-exact C u64 bitplane AND+POPCNT vs NumPy parity
  Test 1: Adversarial Null 1 — Per-fiber enzyme saturation heterogeneity epsilon_r
          (Skewed Beta(4,1) AND Bimodal 85%/15% over-methylated subpopulation)
          Oracle-fail: unstratified FWER ~ 1.00 -> Flank-stratified FWER <= 0.05
          Also sweeps M_flank in {15, 40, 100} to map minimum flanking-site calibration.
  Test 2: Adversarial Null 2 — Static competing nucleosome (w_N = 10)
          Verifies exact Alternating-Sign Theorem, Oracle-Fail 2A (pairwise/unsigned),
          Oracle-Fail 2B (raw protection binarization sign-flip trap!), and exact Nuc=0 cancellation.
  Test 3: Adversarial Null 3 — Sliding / delocalized 147 bp nucleosomes (1D Tonks gas)
          - 3A Compact enhancer (-25, 0, +25 bp): genuinely negative theta_123
          - 3B Intermediate enhancer (-45, 0, +45 bp): crossover regime (Tonks flips weak positive)
          - 3C Wide enhancer (-80, 0, +80 bp): POSITIVE theta_123 sign-flip leakage!
               Oracle-Fail 3: outer-flank Nuc=0 leaks!
               Defenses: inter-motif linker conditioning & run-length filter crush FWER <= 0.05
          - 3D Multi-CRE long-range (-2000, 0, +2000 bp): zero physical leakage
  Test 4: Signal recovery + Haplotype dd rewiring + <5 ms u64 bitplane benchmark
          - 4A M=50 (19,600 triplets) under bimodal enzyme heterogeneity with planted
               3-way hub (+1.5 k_B T) + Potts pairwise triangle (+1.2 k_B T, theta_123=0)
          - 4B Margin-invariant haplotype dd (Null massive marginal+pairwise shift vs Alt rewiring)
          - 4C Hardware u64 bitplane AND+POPCNT timing (< 5 ms for 19,600 triplets at N=10k)
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.stats import norm

from weft_fiber_core import (
    bitplane_scan_triplets,
    compute_flank_strata,
    exact_2x2x2_fisher,
    exact_dd_2x2,
    exact_dd_2x2x2,
    exact_stratified_2x2x2_fisher,
    extract_stratified_table_from_scan,
    mobius_theta_12,
    mobius_theta_123,
    pack_stratified_bitplanes,
    pythagorean_cmi_2x2x2,
    stratified_tables_from_binary,
    table_2x2x2_from_binary,
    triplet_index_list,
)

RESULTS_PATH = Path(__file__).resolve().parent.parent / "results" / "v01_boltzmann_results.json"


# ---------------------------------------------------------------------------
# Boltzmann Samplers
# ---------------------------------------------------------------------------

def sample_3site_boltzmann(
    rng: np.random.Generator,
    N: int,
    mu: Tuple[float, float, float],
    th2: Tuple[float, float, float],
    th3: float,
    eta_fiber: np.ndarray | None = None,
) -> np.ndarray:
    """Exact Boltzmann sampler for 3 binary sites with optional per-fiber log-odds
    shift eta_fiber (preserving exact theta_123 = th3 within every fiber!).

    Energy: sum_a (mu_a + eta_r) z_a + th12 z0 z1 + th13 z0 z2 + th23 z1 z2 + th3 z0 z1 z2.
    Returns (N, 3) uint8 array.
    """
    states = np.array(
        [[(b >> 2) & 1, (b >> 1) & 1, b & 1] for b in range(8)], dtype=np.float64
    )  # (8, 3)
    z0, z1, z2 = states[:, 0], states[:, 1], states[:, 2]
    base_e = (
        mu[0] * z0 + mu[1] * z1 + mu[2] * z2
        + th2[0] * z0 * z1 + th2[1] * z0 * z2 + th2[2] * z1 * z2
        + th3 * z0 * z1 * z2
    )  # (8,)
    k_sum = states.sum(axis=1)  # (8,)

    if eta_fiber is None:
        logits = base_e - base_e.max()
        probs = np.exp(logits)
        probs /= probs.sum()
        idx = rng.choice(8, size=N, p=probs)
    else:
        logits = base_e[None, :] + eta_fiber[:, None] * k_sum[None, :]  # (N, 8)
        logits -= logits.max(axis=1, keepdims=True)
        probs = np.exp(logits)
        probs /= probs.sum(axis=1, keepdims=True)
        cdf = np.cumsum(probs, axis=1)
        cdf[:, -1] = 1.0
        u = rng.random(N)[:, None]
        idx = (u > cdf).sum(axis=1)

    return np.column_stack([(idx >> 2) & 1, (idx >> 1) & 1, idx & 1]).astype(np.uint8)


def exact_3site_probs(
    mu: Tuple[float, float, float],
    th2: Tuple[float, float, float],
    th3: float,
) -> np.ndarray:
    """Exact 8-state Boltzmann probability vector for 3 binary sites."""
    states = np.array([[(b >> 2) & 1, (b >> 1) & 1, b & 1] for b in range(8)], dtype=np.float64)
    z0, z1, z2 = states[:, 0], states[:, 1], states[:, 2]
    e = (
        mu[0] * z0 + mu[1] * z1 + mu[2] * z2
        + th2[0] * z0 * z1 + th2[1] * z0 * z2 + th2[2] * z1 * z2
        + th3 * z0 * z1 * z2
    )
    e -= e.max()
    p = np.exp(e)
    return p / p.sum()


def sample_static_nucleosome(
    rng: np.random.Generator,
    N: int,
    w_tf: Tuple[float, float, float] = (0.7, 0.8, 0.6),
    w_nuc: float = 10.0,
) -> Dict[str, np.ndarray]:
    """Exact Boltzmann sampler of 3 independent TFs competing with 1 static nucleosome.

    Returns:
      z_tf: (N, 3) binary TF-bound indicators (0 when nucleosome present!)
      y_prot: (N, 3) raw protection indicators (1 when TF bound OR nucleosome present!)
      nuc: (N,) binary nucleosome indicator (measurable via flanking linker bins)
    """
    p_tf = np.array([w / (1.0 + w) for w in w_tf], dtype=np.float64)
    Z_free = (1.0 + w_tf[0]) * (1.0 + w_tf[1]) * (1.0 + w_tf[2])
    p_nuc = w_nuc / (w_nuc + Z_free)

    nuc = (rng.random(N) < p_nuc).astype(np.uint8)
    z_tf = (rng.random((N, 3)) < p_tf[None, :]).astype(np.uint8)
    z_tf[nuc == 1] = 0
    y_prot = np.where(nuc[:, None] == 1, 1, z_tf).astype(np.uint8)
    return {"z_tf": z_tf, "y_prot": y_prot, "nuc": nuc}


def build_1d_tonks_nucleosome_configs(
    motif_pos: Tuple[int, int, int],
    flank_pos: Tuple[int, int],
    linker_pos: Tuple[int, int],
    locus_half_width: int = 220,
    nuc_half_width: int = 73,
    dyad_step: int = 10,
    w_nuc_per_pos: float = 0.6,
    allow_two_nucs: bool = True,
    w_tf: Tuple[float, float, float] = (0.8, 0.8, 0.8),
) -> Tuple[np.ndarray, List[Tuple[int, ...]], np.ndarray]:
    """Build exact Boltzmann partition function over 0-, 1-, and (optional) 2-nucleosome
    non-overlapping 1D hard-core configurations (Tonks gas) + 3 independent TFs.

    Each nucleosome at dyad d protects [d - nuc_half_width, d + nuc_half_width].
    Two nucleosomes are non-overlapping iff |d1 - d2| >= 2 * nuc_half_width + 1 (147 bp).

    Returns:
      probs: (n_cfg,) exact Boltzmann marginal probability of each nucleosome configuration
             (integrating out the 3 independent TFs analytically!)
      configs: list of dyad tuples () or (d1,) or (d1, d2)
      motif_covered: (n_cfg, 3) bool mask of which motifs are blocked by nucleosome(s)
    """
    dyads = list(range(-locus_half_width + nuc_half_width, locus_half_width - nuc_half_width + 1, dyad_step))
    min_sep = 2 * nuc_half_width + 1  # 147 bp hard-core exclusion

    configs: List[Tuple[int, ...]] = [()]
    raw_w: List[float] = [1.0]

    # 1-nucleosome configurations
    for d in dyads:
        configs.append((d,))
        raw_w.append(w_nuc_per_pos)

    # 2-nucleosome non-overlapping configurations
    if allow_two_nucs:
        n_d = len(dyads)
        for a in range(n_d):
            da = dyads[a]
            for b in range(a + 1, n_d):
                db = dyads[b]
                if db - da >= min_sep:
                    configs.append((da, db))
                    raw_w.append(w_nuc_per_pos * w_nuc_per_pos)

    n_cfg = len(configs)
    motif_covered = np.zeros((n_cfg, 3), dtype=bool)
    weights = np.zeros(n_cfg, dtype=np.float64)

    for idx, cfg in enumerate(configs):
        tf_part = 1.0
        for m_idx, mp in enumerate(motif_pos):
            cov = any(abs(mp - d) <= nuc_half_width for d in cfg)
            motif_covered[idx, m_idx] = cov
            if not cov:
                tf_part *= (1.0 + w_tf[m_idx])
        weights[idx] = raw_w[idx] * tf_part

    probs = weights / weights.sum()
    return probs, configs, motif_covered


def sample_sliding_nucleosome_locus(
    rng: np.random.Generator,
    N: int,
    motif_pos: Tuple[int, int, int],
    flank_pos: Tuple[int, int] = (-150, 150),
    linker_pos: Tuple[int, int] = (-40, 40),
    locus_half_width: int = 220,
    nuc_half_width: int = 73,
    dyad_step: int = 10,
    w_nuc_per_pos: float = 0.6,
    allow_two_nucs: bool = True,
    w_tf: Tuple[float, float, float] = (0.8, 0.8, 0.8),
) -> Dict[str, np.ndarray]:
    """Sample N fibers from the exact 1D Tonks-gas sliding-nucleosome Boltzmann ensemble."""
    probs, configs, motif_covered = build_1d_tonks_nucleosome_configs(
        motif_pos=motif_pos,
        flank_pos=flank_pos,
        linker_pos=linker_pos,
        locus_half_width=locus_half_width,
        nuc_half_width=nuc_half_width,
        dyad_step=dyad_step,
        w_nuc_per_pos=w_nuc_per_pos,
        allow_two_nucs=allow_two_nucs,
        w_tf=w_tf,
    )
    n_cfg = len(configs)
    flank_cov = np.zeros((n_cfg, 2), dtype=bool)
    linker_cov = np.zeros((n_cfg, 2), dtype=bool)
    has_nuc_in_enh = np.zeros(n_cfg, dtype=bool)
    enh_lo, enh_hi = min(motif_pos) - 20, max(motif_pos) + 20

    for idx, cfg in enumerate(configs):
        for f_i, fp in enumerate(flank_pos):
            flank_cov[idx, f_i] = any(abs(fp - d) <= nuc_half_width for d in cfg)
        for l_i, lp in enumerate(linker_pos):
            linker_cov[idx, l_i] = any(abs(lp - d) <= nuc_half_width for d in cfg)
        # Contiguous 147 bp protected run intersecting the enhancer span [enh_lo, enh_hi]
        has_nuc_in_enh[idx] = any(
            (d + nuc_half_width >= enh_lo) and (d - nuc_half_width <= enh_hi) for d in cfg
        )

    cfg_idx = rng.choice(n_cfg, size=N, p=probs)
    cov_m = motif_covered[cfg_idx]  # (N, 3)

    p_tf = np.array([w / (1.0 + w) for w in w_tf], dtype=np.float64)
    z_tf = (rng.random((N, 3)) < p_tf[None, :]).astype(np.uint8)
    z_tf[cov_m] = 0

    outer_flank_open = ~(flank_cov[cfg_idx, 0] | flank_cov[cfg_idx, 1])
    linker_open = ~(linker_cov[cfg_idx, 0] | linker_cov[cfg_idx, 1])
    runlen_pass = ~has_nuc_in_enh[cfg_idx]

    return {
        "z_tf": z_tf,
        "outer_flank_open": outer_flank_open,
        "linker_open": linker_open,
        "runlen_pass": runlen_pass,
    }


def exact_sliding_theta123(
    motif_pos: Tuple[int, int, int],
    locus_half_width: int = 220,
    nuc_half_width: int = 73,
    dyad_step: int = 10,
    w_nuc_per_pos: float = 0.6,
    allow_two_nucs: bool = False,
    w_tf: Tuple[float, float, float] = (0.8, 0.8, 0.8),
) -> float:
    """Compute exact analytical theta_123 of the 1D sliding-nucleosome ensemble."""
    probs, configs, motif_covered = build_1d_tonks_nucleosome_configs(
        motif_pos=motif_pos,
        flank_pos=(-150, 150),
        linker_pos=(-40, 40),
        locus_half_width=locus_half_width,
        nuc_half_width=nuc_half_width,
        dyad_step=dyad_step,
        w_nuc_per_pos=w_nuc_per_pos,
        allow_two_nucs=allow_two_nucs,
        w_tf=w_tf,
    )
    p_tf = np.array([w / (1.0 + w) for w in w_tf], dtype=np.float64)
    P = np.zeros(8, dtype=np.float64)
    for idx in range(len(configs)):
        cov = motif_covered[idx]
        p_cfg = probs[idx]
        for b in range(8):
            bits = np.array([(b >> 2) & 1, (b >> 1) & 1, b & 1], dtype=np.int64)
            if np.any(cov & (bits == 1)):
                continue
            prob_z = 1.0
            for m in range(3):
                if not cov[m]:
                    prob_z *= p_tf[m] if bits[m] == 1 else (1.0 - p_tf[m])
            P[b] += p_cfg * prob_z
    return mobius_theta_123(P)


# ---------------------------------------------------------------------------
# Fast FWER Evaluation Helper (C u64 scan + exact Fisher on all candidates)
# ---------------------------------------------------------------------------

def scan_fwer_exact(
    Z: np.ndarray,
    strata: np.ndarray | None,
    n_strata: int,
    alpha_fwer: float = 0.05,
    z_screen: float = 2.5,
    top_k_min: int = 8,
    early_stop_fwer: bool = False,
) -> Dict[str, object]:
    """Scan all C(M, 3) triplets via u64 bitplane AND+POPCNT, then compute exact
    (unstratified or stratified) conditional Fisher p-values on every triplet with
    |Z| >= z_screen plus the top_k_min largest |Z| triplets.

    Candidates are visited in descending order of |Z| (with max positive Z first);
    if early_stop_fwer=True, returns immediately once BOTH any_sig_pos and any_sig_two
    are certified True (100% exact for FWER booleans, avoiding 455x redundant checks
    when an unstratified oracle-fail has every single triplet at Z > 15).
    """
    N, M = Z.shape
    n_triplets = (M * (M - 1) * (M - 2)) // 6
    alpha_bonf = alpha_fwer / n_triplets

    bp, sN, woff = pack_stratified_bitplanes(Z, strata=strata, n_strata=n_strata)
    scan = bitplane_scan_triplets(bp, S=n_strata, M=M, stratum_N=sN, word_offsets=woff, return_counts=True)
    z_arr = scan["z"]
    triplets = triplet_index_list(M)

    cand_mask = np.abs(z_arr) >= z_screen
    cand_idx = set(np.flatnonzero(cand_mask).tolist())
    # Always include top_k_min positive and top_k_min |Z| triplets
    if n_triplets <= top_k_min:
        cand_idx.update(range(n_triplets))
    else:
        cand_idx.update(np.argpartition(z_arr, -top_k_min)[-top_k_min:].tolist())
        cand_idx.update(np.argpartition(np.abs(z_arr), -top_k_min)[-top_k_min:].tolist())

    # Visit largest positive Z first, then largest |Z|
    cand_sorted = sorted(cand_idx, key=lambda idx: (z_arr[idx] > 0.0, abs(z_arr[idx])), reverse=True)

    min_p_pos = 1.0
    min_p_two = 1.0
    sig_pos: List[Tuple[int, int, int]] = []
    sig_two: List[Tuple[int, int, int]] = []
    p_pos_by_triplet: Dict[Tuple[int, int, int], float] = {}

    for tidx in cand_sorted:
        i, j, k = int(triplets[tidx, 0]), int(triplets[tidx, 1]), int(triplets[tidx, 2])
        tabs = extract_stratified_table_from_scan(scan, sN, tidx, i, j, k)
        if n_strata == 1:
            res = exact_2x2x2_fisher(tabs[0], compute_cmle=False)
        else:
            res = exact_stratified_2x2x2_fisher(tabs, compute_cmle=False)
        key = (i, j, k)
        p_pos_by_triplet[key] = res.p_pos
        if res.p_pos < min_p_pos:
            min_p_pos = res.p_pos
        if res.p_two < min_p_two:
            min_p_two = res.p_two
        if res.p_pos <= alpha_bonf:
            sig_pos.append(key)
        if res.p_two <= alpha_bonf:
            sig_two.append(key)
        if early_stop_fwer and sig_pos and sig_two:
            break

    return {
        "n_triplets": n_triplets,
        "alpha_bonf": alpha_bonf,
        "n_candidates_checked": len(p_pos_by_triplet),
        "min_p_pos": min_p_pos,
        "min_p_two": min_p_two,
        "any_sig_pos": len(sig_pos) > 0,
        "any_sig_two": len(sig_two) > 0,
        "sig_pos": sig_pos,
        "sig_two": sig_two,
        "p_pos_by_triplet": p_pos_by_triplet,
        "max_z_pos": float(np.max(z_arr)),
    }


# ---------------------------------------------------------------------------
# TEST 0: Exact Algebraic Verification & Parity
# ---------------------------------------------------------------------------

def run_test0_algebra_and_parity(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== TEST 0: Exact Algebraic Theorems, Pythagorean CMI, & u64 Parity ===")
    # 0A: Alternating-Sign Nucleosome Theorem for k=2, 3, 4 (w_N = 10)
    w_N = 10.0
    w_tf = [0.6, 0.9, 1.3, 0.7]
    target = math.log(1.0 + w_N)
    alt_errors = {}
    for k in (2, 3, 4):
        n_states = 1 << k
        P = np.zeros(n_states, dtype=np.float64)
        for s in range(n_states):
            if s == 0:
                P[s] = 1.0 + w_N
            else:
                prod = 1.0
                for bit in range(k):
                    if (s >> bit) & 1:
                        prod *= w_tf[bit]
                P[s] = prod
        P /= P.sum()
        # Exact k-way Mobius inversion: sum_{S} (-1)^{k - |S|} log P(S)
        th_k = 0.0
        for s in range(n_states):
            pop = bin(s).count("1")
            sign = 1.0 if ((k - pop) % 2 == 0) else -1.0
            th_k += sign * math.log(P[s])
        expected = ((-1) ** k) * target
        alt_errors[f"k={k}"] = {
            "computed": th_k,
            "expected": expected,
            "abs_err": abs(th_k - expected),
        }

    # 0B: Sliding-Nucleosome Leakage Theorem (exact general 1-nuc formula including w0!)
    w_single = 0.6
    sliding_theorem_checks = {}
    for label, pos in [
        ("compact_50bp", (-25, 0, 25)),
        ("mid_90bp", (-45, 0, 45)),
        ("wide_160bp", (-80, 0, 80)),
    ]:
        # Restrict dyads strictly to [-140, 140] with 1-nuc only and exact formula check
        dyads = list(range(-140, 141, 10))
        w0 = w1 = w2 = w3 = w12 = w23 = w123 = 0.0
        for d in dyads:
            c0 = abs(pos[0] - d) <= 73
            c1 = abs(pos[1] - d) <= 73
            c2 = abs(pos[2] - d) <= 73
            if c0 and c1 and c2:
                w123 += w_single
            elif c0 and c1:
                w12 += w_single
            elif c1 and c2:
                w23 += w_single
            elif c0:
                w1 += w_single
            elif c1:
                w2 += w_single
            elif c2:
                w3 += w_single
            else:
                w0 += w_single
        # Exact general 1-nuc formula (incorporating non-overlapping weight W0 = 1 + w0!):
        # P(111) ~ t1 t2 t3 * W0
        # P(110) ~ t1 t2 * (W0 + w3), P(101) ~ t1 t3 * (W0 + w2), P(011) ~ t2 t3 * (W0 + w1)
        # P(100) ~ t1 * (W0 + w2 + w3 + w23), P(010) ~ t2 * (W0 + w1 + w3), P(001) ~ t3 * (W0 + w1 + w2 + w12)
        # P(000) ~ W0 + w1 + w2 + w3 + w12 + w23 + w123
        W0 = 1.0 + w0
        formula_th = math.log(
            (W0 * (W0 + w2 + w3 + w23) * (W0 + w1 + w3) * (W0 + w1 + w2 + w12))
            / ((W0 + w3) * (W0 + w2) * (W0 + w1) * (W0 + w1 + w2 + w3 + w12 + w23 + w123))
        )
        # Compare against direct marginalization from exact_sliding_theta123
        # (locus_half_width = 213 -> dyads from -140 to +140 in steps of 10!)
        direct_th = exact_sliding_theta123(
            motif_pos=pos, locus_half_width=213, nuc_half_width=73,
            dyad_step=10, w_nuc_per_pos=w_single, allow_two_nucs=False,
        )
        sliding_theorem_checks[label] = {
            "w0": round(w0, 4),
            "w12": round(w12, 4),
            "w23": round(w23, 4),
            "w123": round(w123, 4),
            "formula_theta_123": formula_th,
            "direct_theta_123": direct_th,
            "abs_err": abs(formula_th - direct_th),
        }

    # 0C: Exact Pythagorean CMI 5-Regime Check (N = 10,000 per regime)
    regimes_spec = {
        "INDEPENDENT": ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0.0),
        "CHAIN": ((-0.5, -0.5, -0.5), (1.2, 0.0, 1.2), 0.0),
        "POTTS_TRIANGLE": ((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0), 0.0),
        "SYNERGY_3BODY": ((-0.3, -0.3, -0.3), (0.0, 0.0, 0.0), +1.5),
        "COMPETITION_3BODY": ((0.3, 0.3, 0.3), (1.2, 1.2, 1.2), -1.5),
    }
    pyth_results = {}
    max_pyth_err = 0.0
    for name, (mu, th2, th3) in regimes_spec.items():
        # Exact population table (scaled by 10000) AND sampled finite N=10000 table
        P_pop = exact_3site_probs(mu, th2, th3) * 10000.0
        dec_pop = pythagorean_cmi_2x2x2(P_pop, alpha_edge=0.005)
        Z_samp = sample_3site_boltzmann(rng, 10000, mu, th2, th3)
        tab_samp = table_2x2x2_from_binary(Z_samp[:, 0], Z_samp[:, 1], Z_samp[:, 2])
        dec_samp = pythagorean_cmi_2x2x2(tab_samp, alpha_edge=0.005)
        max_pyth_err = max(max_pyth_err, dec_pop["max_pythagorean_err"], dec_samp["max_pythagorean_err"])
        pyth_results[name] = {
            "pop_regime": dec_pop["regime"],
            "samp_regime": dec_samp["regime"],
            "pop_D3": dec_pop["D3"],
            "samp_G2_3": dec_samp["G2_3"],
            "max_pyth_err": max(dec_pop["max_pythagorean_err"], dec_samp["max_pythagorean_err"]),
        }

    # 0D: Bit-exact C u64 bitplane AND+POPCNT vs NumPy parity (M=20, N=3173 non-multiple of 64, S=8)
    M_p, N_p, S_p = 20, 3173, 8
    Z_p = (rng.random((N_p, M_p)) < 0.35).astype(np.uint8)
    strata_p = rng.integers(0, S_p, size=N_p, dtype=np.int32)
    bp, sN, woff = pack_stratified_bitplanes(Z_p, strata=strata_p, n_strata=S_p)
    scan = bitplane_scan_triplets(bp, S=S_p, M=M_p, stratum_N=sN, word_offsets=woff, return_counts=True)
    triplets = triplet_index_list(M_p)
    max_count_diff = 0
    max_z_diff = 0.0
    for tidx in range(0, triplets.shape[0], 11):  # check ~104 triplets across all strata
        i, j, k = int(triplets[tidx, 0]), int(triplets[tidx, 1]), int(triplets[tidx, 2])
        tabs_c = extract_stratified_table_from_scan(scan, sN, tidx, i, j, k)
        tabs_py = stratified_tables_from_binary(Z_p[:, i], Z_p[:, j], Z_p[:, k], strata_p, S_p)
        max_count_diff = max(max_count_diff, int(np.max(np.abs(tabs_c - tabs_py))))
        # Recompute Python IPF Z
        num_py, var_py = 0.0, 0.0
        for s in range(S_p):
            m_s, d_s, _ = ipf_no3way_single_wrapper(tabs_py[s])
            num_py += -d_s
            if np.all(m_s > 1e-12):
                var_py += 1.0 / float(np.sum(1.0 / m_s))
        z_py = num_py / math.sqrt(var_py) if var_py > 1e-12 else 0.0
        max_z_diff = max(max_z_diff, abs(float(scan["z"][tidx]) - z_py))

    # 0E: Exact deep-tail bidirectional tilting verification (~1e-158 symmetric table)
    tabs_deep = np.tile(np.array([30, 50, 50, 30, 50, 30, 30, 50], dtype=np.int64), (36, 1))
    res_deep = exact_stratified_2x2x2_fisher(tabs_deep)
    deep_ratio = res_deep.p_two / res_deep.p_pos if res_deep.p_pos > 0.0 else 0.0

    # 0F: Exact pairwise differential cooperativity (exact_dd_2x2) sign & margin-invariance unit check
    def _sample_2x2(n_samp: int, m1: float, m2: float, th12: float) -> np.ndarray:
        e = np.array([0.0, m2, m1, m1 + m2 + th12], dtype=np.float64)
        p = np.exp(e - e.max())
        p /= p.sum()
        return rng.multinomial(n_samp, p).astype(np.int64)

    tA_2 = _sample_2x2(10000, -0.5, -0.5, +0.5)
    tB_2_null = _sample_2x2(10000, +1.2, -1.0, +0.5)
    tB_2_pos = _sample_2x2(10000, +1.2, -1.0, +2.0)  # Delta theta_12 = +1.5
    tB_2_neg = _sample_2x2(10000, +1.2, -1.0, -1.0)  # Delta theta_12 = -1.5
    r2_null = exact_dd_2x2(tA_2, tB_2_null)
    r2_pos = exact_dd_2x2(tA_2, tB_2_pos)
    r2_neg = exact_dd_2x2(tA_2, tB_2_neg)
    dd2x2_check = {
        "null_theta_cmle": round(r2_null.theta_cmle, 4),
        "null_p_two": round(r2_null.p_two, 4),
        "pos_dtheta_1_5_cmle": round(r2_pos.theta_cmle, 4),
        "pos_dtheta_1_5_p_pos": r2_pos.p_pos,
        "neg_dtheta_neg1_5_cmle": round(r2_neg.theta_cmle, 4),
        "neg_dtheta_neg1_5_p_neg": r2_neg.p_neg,
    }

    out = {
        "alternating_sign_theorem": alt_errors,
        "sliding_nucleosome_theorem": sliding_theorem_checks,
        "pythagorean_cmi_5regime": pyth_results,
        "max_pythagorean_err": max_pyth_err,
        "bitplane_parity_max_count_diff": max_count_diff,
        "bitplane_parity_max_z_diff": max_z_diff,
        "deep_tail_symmetry_check": {
            "p_pos": res_deep.p_pos,
            "p_two": res_deep.p_two,
            "p_two_over_p_pos": round(deep_ratio, 6),
            "theta_cmle": round(res_deep.theta_cmle, 6),
        },
        "exact_dd_2x2_unit_check": dd2x2_check,
    }
    print(f"  Alt-Sign max err (k=2..4): {max(v['abs_err'] for v in alt_errors.values()):.2e}")
    print(
        f"  Sliding-Nuc max formula err: {max(v['abs_err'] for v in sliding_theorem_checks.values()):.2e} | "
        f"compact_50bp={sliding_theorem_checks['compact_50bp']['direct_theta_123']:+.4f} -> "
        f"mid_90bp={sliding_theorem_checks['mid_90bp']['direct_theta_123']:+.4f} -> "
        f"wide_160bp={sliding_theorem_checks['wide_160bp']['direct_theta_123']:+.4f} (NEGATIVE -> POSITIVE SIGN FLIP!)"
    )
    print(f"  Pythagorean max identity err: {max_pyth_err:.2e} | 5/5 regimes exact: "
          f"{all(v['samp_regime'] == k for k, v in pyth_results.items())}")
    print(f"  C u64 bitplane parity: max_count_diff={max_count_diff}, max_z_diff={max_z_diff:.2e}")
    print(f"  Deep-tail (~1e-158) bidirectional tilt: p_two/p_pos={deep_ratio:.6f} (exact=2.000000)")
    print(f"  exact_dd_2x2 unit check: null={dd2x2_check['null_theta_cmle']:+.3f} (p={dd2x2_check['null_p_two']:.3f}), "
          f"+1.5={dd2x2_check['pos_dtheta_1_5_cmle']:+.3f}, -1.5={dd2x2_check['neg_dtheta_neg1_5_cmle']:+.3f}")
    return out


def ipf_no3way_single_wrapper(tab: np.ndarray):
    from weft_fiber_core import ipf_no3way_single
    return ipf_no3way_single(tab)


# ---------------------------------------------------------------------------
# TEST 1: Adversarial Null 1 — Per-Fiber Enzyme Heterogeneity epsilon_r
# ---------------------------------------------------------------------------

def run_test1_enzyme_heterogeneity(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== TEST 1: Adversarial Null 1 — Per-Fiber Enzyme Heterogeneity ===")
    M = 15  # C(15, 3) = 455 triplets per replicate
    R = 50  # 50 replicates per cell
    n_bins_fw = 20  # fixed-width Delta m = 0.05

    regimes = [
        ("skewed_beta_4_1", "Beta(4,1) skewed high-rate"),
        ("bimodal_85_15", "85% Beta(3,17) + 15% Beta(17,3) hyper-methylated subpop"),
    ]

    results: Dict[str, object] = {
        "M": M,
        "n_triplets": (M * (M - 1) * (M - 2)) // 6,
        "replicates": R,
        "n_bins_fixed_width": n_bins_fw,
    }

    for reg_key, reg_desc in regimes:
        reg_out = {"description": reg_desc, "by_N": {}}
        for N in (1000, 5000, 10000):
            unstrat_fwer_pos = 0
            unstrat_fwer_two = 0
            quant_s8_mf40_fwer_pos = 0
            unstrat_theta_mean = []
            fw_by_mflank = {mf: {"fwer_pos": 0, "fwer_two": 0} for mf in (15, 40, 100)}

            for _ in range(R):
                if reg_key == "skewed_beta_4_1":
                    eps = rng.beta(4.0, 1.0, size=N)
                else:
                    is_hi = rng.random(N) < 0.15
                    eps = np.where(is_hi, rng.beta(17.0, 3.0, size=N), rng.beta(3.0, 17.0, size=N))

                Z = (rng.random((N, M)) < eps[:, None]).astype(np.uint8)
                F_all = (rng.random((N, 100)) < eps[:, None]).astype(np.uint8)

                tab0 = table_2x2x2_from_binary(Z[:, 0], Z[:, 1], Z[:, 2])
                unstrat_theta_mean.append(mobius_theta_123(tab0, pseudocount=0.5))

                # Oracle-Fail 1A: unstratified scan
                r_un = scan_fwer_exact(Z, strata=None, n_strata=1, alpha_fwer=0.05, early_stop_fwer=True)
                if r_un["any_sig_pos"]:
                    unstrat_fwer_pos += 1
                if r_un["any_sig_two"]:
                    unstrat_fwer_two += 1

                # Oracle-Fail 1B: equal-quantile S=8 (valley-straddling trap on bimodal!)
                st_q, k_q = compute_flank_strata(F_all[:, :40], n_strata=8, method="quantile")
                r_q = scan_fwer_exact(Z, strata=st_q, n_strata=k_q, alpha_fwer=0.05, early_stop_fwer=True)
                if r_q["any_sig_pos"]:
                    quant_s8_mf40_fwer_pos += 1

                # Defended: fixed-width value-space stratification (Delta m <= 0.05) across M_flank in {15, 40, 100}
                for mf in (15, 40, 100):
                    st, k_eff = compute_flank_strata(F_all[:, :mf], n_strata=n_bins_fw, method="fixed_width")
                    r_st = scan_fwer_exact(Z, strata=st, n_strata=k_eff, alpha_fwer=0.05, early_stop_fwer=True)
                    if r_st["any_sig_pos"]:
                        fw_by_mflank[mf]["fwer_pos"] += 1
                    if r_st["any_sig_two"]:
                        fw_by_mflank[mf]["fwer_two"] += 1

            entry = {
                "unstrat_mean_theta_123": round(float(np.mean(unstrat_theta_mean)), 4),
                "oracle_fail_1A_unstrat_FWER_pos": round(unstrat_fwer_pos / R, 4),
                "oracle_fail_1A_unstrat_FWER_two": round(unstrat_fwer_two / R, 4),
                "oracle_fail_1B_quantile_S8_Mf40_FWER_pos": round(quant_s8_mf40_fwer_pos / R, 4),
                "fixed_width_B20_by_M_flank": {
                    str(mf): {
                        "FWER_pos": round(fw_by_mflank[mf]["fwer_pos"] / R, 4),
                        "FWER_two": round(fw_by_mflank[mf]["fwer_two"] / R, 4),
                    }
                    for mf in (15, 40, 100)
                },
            }
            reg_out["by_N"][str(N)] = entry
            print(
                f"  [{reg_key} N={N:5d}] theta_un={entry['unstrat_mean_theta_123']:+.3f} | "
                f"Unstrat={entry['oracle_fail_1A_unstrat_FWER_pos']:.2f} | "
                f"QuantS8(Mf40)={entry['oracle_fail_1B_quantile_S8_Mf40_FWER_pos']:.2f} | "
                f"FixedW-B20 (Mf=15/40/100)="
                f"{entry['fixed_width_B20_by_M_flank']['15']['FWER_pos']:.2f}/"
                f"{entry['fixed_width_B20_by_M_flank']['40']['FWER_pos']:.2f}/"
                f"{entry['fixed_width_B20_by_M_flank']['100']['FWER_pos']:.2f}"
            )
        results[reg_key] = reg_out
    return results


# ---------------------------------------------------------------------------
# TEST 2: Adversarial Null 2 — Static Competing Nucleosome (w_N = 10)
# ---------------------------------------------------------------------------

def run_test2_static_nucleosome(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== TEST 2: Adversarial Null 2 — Static Competing Nucleosome (w_N = 10) ===")
    w_nuc = 10.0
    w_tf = (0.7, 0.8, 0.6)
    expected_mag = math.log(1.0 + w_nuc)
    R = 100
    out: Dict[str, object] = {
        "w_nuc": w_nuc,
        "w_tf": list(w_tf),
        "theoretical_log_1_plus_wN": round(expected_mag, 6),
        "replicates": R,
        "by_N": {},
    }

    for N in (1000, 5000, 10000):
        th12_canon_tf, th12_marg_tf, th123_tf = [], [], []
        th123_prot = []
        th12_nuc0, th123_nuc0 = [], []
        fp_tf_pos = fp_tf_two = fp_prot_pos = fp_nuc0_pos = fp_nuc0_two = 0

        for _ in range(R):
            sim = sample_static_nucleosome(rng, N, w_tf=w_tf, w_nuc=w_nuc)
            z = sim["z_tf"]
            y = sim["y_prot"]
            nuc0 = sim["nuc"] == 0

            # 1) TF-bound encoding (proper SMF TF call)
            tab_z = table_2x2x2_from_binary(z[:, 0], z[:, 1], z[:, 2])
            res_z = exact_2x2x2_fisher(tab_z, compute_cmle=False)
            # Canonical Mobius theta_12 (at z_3 = 0): log((n110*n000)/(n100*n010)) = +log(1+w_N)
            th12_canon_tf.append(mobius_theta_12(tab_z[0], tab_z[2], tab_z[4], tab_z[6], pseudocount=0.5))
            # Marginalized pairwise theta_12 (summing over z_3): +log(1 + w_N/(1+w_3))
            c00 = int(tab_z[0] + tab_z[1])
            c01 = int(tab_z[2] + tab_z[3])
            c10 = int(tab_z[4] + tab_z[5])
            c11 = int(tab_z[6] + tab_z[7])
            th12_marg_tf.append(mobius_theta_12(c00, c01, c10, c11, pseudocount=0.5))
            th123_tf.append(mobius_theta_123(tab_z, pseudocount=0.5))
            if res_z.p_pos <= 0.05:
                fp_tf_pos += 1
            if res_z.p_two <= 0.05:
                fp_tf_two += 1

            # 2) Oracle-Fail 2B: raw protection binarization (conflates TF & nucleosome!)
            tab_y = table_2x2x2_from_binary(y[:, 0], y[:, 1], y[:, 2])
            res_y = exact_2x2x2_fisher(tab_y, compute_cmle=False)
            th123_prot.append(mobius_theta_123(tab_y, pseudocount=0.5))
            if res_y.p_pos <= 0.05:
                fp_prot_pos += 1

            # 3) Conditioned on Nuc = 0
            zn = z[nuc0]
            tab_n = table_2x2x2_from_binary(zn[:, 0], zn[:, 1], zn[:, 2])
            res_n = exact_2x2x2_fisher(tab_n, compute_cmle=False)
            th12_nuc0.append(mobius_theta_12(tab_n[0], tab_n[2], tab_n[4], tab_n[6], pseudocount=0.5))
            th123_nuc0.append(mobius_theta_123(tab_n, pseudocount=0.5))
            if res_n.p_pos <= 0.05:
                fp_nuc0_pos += 1
            if res_n.p_two <= 0.05:
                fp_nuc0_two += 1

        entry = {
            "tf_mean_theta_12_canonical_z3eq0": round(float(np.mean(th12_canon_tf)), 4),
            "tf_mean_theta_12_marginal": round(float(np.mean(th12_marg_tf)), 4),
            "tf_mean_theta_123": round(float(np.mean(th123_tf)), 4),
            "tf_one_sided_pos_FPR": round(fp_tf_pos / R, 4),
            "oracle_fail_2A_tf_unsigned_two_sided_FPR": round(fp_tf_two / R, 4),
            "oracle_fail_2B_raw_prot_mean_theta_123": round(float(np.mean(th123_prot)), 4),
            "oracle_fail_2B_raw_prot_pos_FPR": round(fp_prot_pos / R, 4),
            "nuc0_cond_mean_theta_12": round(float(np.mean(th12_nuc0)), 4),
            "nuc0_cond_mean_theta_123": round(float(np.mean(th123_nuc0)), 4),
            "nuc0_cond_pos_FPR": round(fp_nuc0_pos / R, 4),
            "nuc0_cond_two_sided_FPR": round(fp_nuc0_two / R, 4),
        }
        out["by_N"][str(N)] = entry
        print(
            f"  [N={N:5d}] TF theta12_canon={entry['tf_mean_theta_12_canonical_z3eq0']:+.3f} "
            f"(marg={entry['tf_mean_theta_12_marginal']:+.3f}), theta123={entry['tf_mean_theta_123']:+.3f} "
            f"(pos FPR={entry['tf_one_sided_pos_FPR']:.2f}) | "
            f"Oracle-2B raw_prot theta123={entry['oracle_fail_2B_raw_prot_mean_theta_123']:+.3f} (FPR={entry['oracle_fail_2B_raw_prot_pos_FPR']:.2f}) | "
            f"Nuc=0 theta123={entry['nuc0_cond_mean_theta_123']:+.3f} (2-sided FPR={entry['nuc0_cond_two_sided_FPR']:.2f})"
        )
    return out


# ---------------------------------------------------------------------------
# TEST 3: Adversarial Null 3 — Sliding / Delocalized Nucleosomes (Tonks Gas)
# ---------------------------------------------------------------------------

def run_test3_sliding_nucleosomes(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== TEST 3: Adversarial Null 3 — Sliding / Delocalized Nucleosomes ===")
    N = 10000
    R = 100
    geometries = [
        ("3A_compact_50bp_neg", (-25, 0, 25), (-150, 150), (-12, 12), 220, 0.8),
        ("3B_mid_90bp_crossover", (-45, 0, 45), (-150, 150), (-22, 22), 220, 0.8),
        ("3C_wide_160bp_signflip", (-80, 0, 80), (-170, 170), (-40, 40), 230, 0.8),
    ]
    out: Dict[str, object] = {"N": N, "replicates": R, "geometries": {}}

    for gname, mpos, fpos, lpos, hw, wn in geometries:
        exact_th_1nuc = exact_sliding_theta123(
            motif_pos=mpos, locus_half_width=hw, nuc_half_width=73,
            dyad_step=10, w_nuc_per_pos=wn, allow_two_nucs=False,
        )
        exact_th_tonks = exact_sliding_theta123(
            motif_pos=mpos, locus_half_width=hw, nuc_half_width=73,
            dyad_step=10, w_nuc_per_pos=wn, allow_two_nucs=True,
        )

        modes = ["unconditioned", "outer_flank_Nuc0", "inter_motif_linker_Nuc0", "runlen_filter_70bp"]
        stats = {m: {"thetas": [], "fp_pos": 0, "fp_two": 0, "n_kept": []} for m in modes}

        for _ in range(R):
            sim = sample_sliding_nucleosome_locus(
                rng, N, motif_pos=mpos, flank_pos=fpos, linker_pos=lpos,
                locus_half_width=hw, nuc_half_width=73, dyad_step=10,
                w_nuc_per_pos=wn, allow_two_nucs=True,
            )
            z = sim["z_tf"]
            masks = {
                "unconditioned": np.ones(N, dtype=bool),
                "outer_flank_Nuc0": sim["outer_flank_open"],
                "inter_motif_linker_Nuc0": sim["linker_open"] & sim["outer_flank_open"],
                "runlen_filter_70bp": sim["runlen_pass"],
            }
            for m in modes:
                zm = z[masks[m]]
                stats[m]["n_kept"].append(int(zm.shape[0]))
                tab = table_2x2x2_from_binary(zm[:, 0], zm[:, 1], zm[:, 2])
                res = exact_2x2x2_fisher(tab)
                stats[m]["thetas"].append(mobius_theta_123(tab, pseudocount=0.5))
                if res.p_pos <= 0.05:
                    stats[m]["fp_pos"] += 1
                if res.p_two <= 0.05:
                    stats[m]["fp_two"] += 1

        g_entry = {
            "motif_positions_bp": list(mpos),
            "exact_theta_123_1nuc": round(exact_th_1nuc, 4),
            "exact_theta_123_tonks": round(exact_th_tonks, 4),
            "modes": {
                m: {
                    "mean_N_kept": round(float(np.mean(stats[m]["n_kept"])), 1),
                    "mean_theta_123": round(float(np.mean(stats[m]["thetas"])), 4),
                    "FPR_pos_005": round(stats[m]["fp_pos"] / R, 4),
                    "FPR_two_005": round(stats[m]["fp_two"] / R, 4),
                }
                for m in modes
            },
        }
        out["geometries"][gname] = g_entry
        print(f"  [{gname}] exact Tonks theta_123 = {exact_th_tonks:+.4f}")
        for m in modes:
            me = g_entry["modes"][m]
            print(
                f"    {m:24s}: N_kept={me['mean_N_kept']:6.0f} | "
                f"theta_123={me['mean_theta_123']:+.4f} | FPR_pos={me['FPR_pos_005']:.2f} | FPR_two={me['FPR_two_005']:.2f}"
            )

    # 3C: Multi-CRE Long-Range (DAF-seq / ONT-SMF: > 1 kb separation -> independent local nucleosomes!)
    # Each CRE has its own independent local nucleosome competition (w_N = 10) -> zero shared nucleosome!
    fp_3c_pos = fp_3c_two = 0
    th_3c = []
    for _ in range(R):
        # Independent local nucleosomes at 3 distant CREs (-2000, 0, +2000 bp)
        z_cre = np.zeros((N, 3), dtype=np.uint8)
        for c_i in range(3):
            # Local nucleosome weight 5 vs open CRE with TF weight 0.8
            p_open = (1.0 + 0.8) / (5.0 + 1.0 + 0.8)
            is_open = rng.random(N) < p_open
            z_cre[:, c_i] = (is_open & (rng.random(N) < (0.8 / 1.8))).astype(np.uint8)
        tab = table_2x2x2_from_binary(z_cre[:, 0], z_cre[:, 1], z_cre[:, 2])
        res = exact_2x2x2_fisher(tab)
        th_3c.append(mobius_theta_123(tab, pseudocount=0.5))
        if res.p_pos <= 0.05:
            fp_3c_pos += 1
        if res.p_two <= 0.05:
            fp_3c_two += 1
    out["geometries"]["3D_multi_CRE_2kb"] = {
        "motif_positions_bp": [-2000, 0, 2000],
        "mean_theta_123": round(float(np.mean(th_3c)), 4),
        "FPR_pos_005": round(fp_3c_pos / R, 4),
        "FPR_two_005": round(fp_3c_two / R, 4),
    }
    print(
        f"  [3D_multi_CRE_2kb] theta_123={out['geometries']['3D_multi_CRE_2kb']['mean_theta_123']:+.4f} | "
        f"FPR_pos={out['geometries']['3D_multi_CRE_2kb']['FPR_pos_005']:.2f} | "
        f"FPR_two={out['geometries']['3D_multi_CRE_2kb']['FPR_two_005']:.2f}"
    )
    return out


# ---------------------------------------------------------------------------
# TEST 4: Planted 3-Way Synergy + Potts Contrast + Haplotype dd + u64 Benchmark
# ---------------------------------------------------------------------------

def run_test4_signal_dd_and_speed(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== TEST 4A: Full M=50 Locus (19,600 Triplets) — Planted Hub + Potts + Enzyme Het ===")
    M = 50
    n_triplets = (M * (M - 1) * (M - 2)) // 6  # 19,600
    n_bins_fw = 20
    M_flank = 60
    R = 30

    planted_hub = (0, 1, 2)
    potts_tri = (3, 4, 5)
    alpha_bonf = 0.05 / n_triplets

    res_4a: Dict[str, object] = {
        "M": M, "n_triplets": n_triplets, "strat_method": "fixed_width",
        "n_bins_fixed_width": n_bins_fw, "M_flank": M_flank, "replicates": R,
        "alpha_bonf": alpha_bonf, "by_N": {},
    }

    for N in (1000, 2000, 5000, 10000):
        hub_power_bonf = 0
        hub_power_005 = 0
        potts_fp_005 = 0
        potts_fp_bonf = 0
        bg_fwer_pos = 0
        hub_thetas = []
        potts_thetas = []
        hub_regime_ok = 0
        potts_regime_ok = 0

        for _ in range(R):
            # Per-fiber bimodal enzyme log-odds shift eta_r: 85% normal (-0.6), 15% hyper (+1.4)
            is_hi = rng.random(N) < 0.15
            eta = np.where(is_hi, rng.normal(1.4, 0.3, size=N), rng.normal(-0.6, 0.3, size=N))
            p_bg = 1.0 / (1.0 + np.exp(-eta))

            Z = np.zeros((N, M), dtype=np.uint8)
            # Planted true 3-way hub on (0, 1, 2): theta_123 = +1.5 k_B T
            Z[:, 0:3] = sample_3site_boltzmann(
                rng, N, mu=(-0.1, -0.1, -0.1), th2=(0.0, 0.0, 0.0), th3=+1.5, eta_fiber=eta
            )
            # Planted Potts pairwise triangle on (3, 4, 5): theta_ij = +1.2, theta_345 = 0.0!
            Z[:, 3:6] = sample_3site_boltzmann(
                rng, N, mu=(-0.8, -0.8, -0.8), th2=(+1.2, +1.2, +1.2), th3=0.0, eta_fiber=eta
            )
            # Remaining 44 independent sites
            Z[:, 6:] = (rng.random((N, M - 6)) < p_bg[:, None]).astype(np.uint8)
            # 60 strictly external flanking background bins
            F = (rng.random((N, M_flank)) < p_bg[:, None]).astype(np.uint8)

            strata, k_eff = compute_flank_strata(F, n_strata=n_bins_fw, method="fixed_width")
            scan_out = scan_fwer_exact(Z, strata=strata, n_strata=k_eff, alpha_fwer=0.05, z_screen=2.8, top_k_min=10)

            # Direct exact stratified check on planted_hub and potts_tri
            tab_hub = stratified_tables_from_binary(Z[:, 0], Z[:, 1], Z[:, 2], strata, k_eff)
            r_hub = exact_stratified_2x2x2_fisher(tab_hub)
            hub_thetas.append(r_hub.theta_cmle)
            if r_hub.p_pos <= alpha_bonf:
                hub_power_bonf += 1
            if r_hub.p_pos <= 0.05:
                hub_power_005 += 1

            tab_potts = stratified_tables_from_binary(Z[:, 3], Z[:, 4], Z[:, 5], strata, k_eff)
            r_potts = exact_stratified_2x2x2_fisher(tab_potts)
            potts_thetas.append(r_potts.theta_cmle)
            if r_potts.p_pos <= 0.05:
                potts_fp_005 += 1
            if r_potts.p_pos <= alpha_bonf:
                potts_fp_bonf += 1

            # Background FWER excluding the single planted hub (0, 1, 2)
            bg_hits = [t for t in scan_out["sig_pos"] if t != planted_hub]
            if len(bg_hits) > 0:
                bg_fwer_pos += 1

            # Pythagorean 5-regime check on dominant stratum (largest N stratum)
            dom_s = int(np.argmax(np.bincount(strata)))
            if pythagorean_cmi_2x2x2(tab_hub[dom_s], alpha_edge=0.01)["regime"] == "SYNERGY_3BODY":
                hub_regime_ok += 1
            if pythagorean_cmi_2x2x2(tab_potts[dom_s], alpha_edge=0.01)["regime"] == "POTTS_TRIANGLE":
                potts_regime_ok += 1

        entry = {
            "hub_power_single_005": round(hub_power_005 / R, 4),
            "hub_power_bonf_19600": round(hub_power_bonf / R, 4),
            "hub_mean_theta_cmle": round(float(np.mean(hub_thetas)), 4),
            "potts_triangle_FPR_005": round(potts_fp_005 / R, 4),
            "potts_triangle_FPR_bonf": round(potts_fp_bonf / R, 4),
            "potts_mean_theta_cmle": round(float(np.mean(potts_thetas)), 4),
            "bg_19599_FWER_pos": round(bg_fwer_pos / R, 4),
            "pythagorean_hub_acc": round(hub_regime_ok / R, 4),
            "pythagorean_potts_acc": round(potts_regime_ok / R, 4),
        }
        res_4a["by_N"][str(N)] = entry
        print(
            f"  [N={N:5d}] Hub Power(Bonf 19.6k)={entry['hub_power_bonf_19600']:.2f} "
            f"(single={entry['hub_power_single_005']:.2f}, cmle={entry['hub_mean_theta_cmle']:+.3f}) | "
            f"Potts FPR(0.05/Bonf)={entry['potts_triangle_FPR_005']:.2f}/{entry['potts_triangle_FPR_bonf']:.2f} | "
            f"BG 19,599 FWER={entry['bg_19599_FWER_pos']:.2f}"
        )

    # ------------------------------------------------------------------
    # TEST 4B: Haplotype Margin-Invariant dd (Allele A vs Allele B)
    # ------------------------------------------------------------------
    print("\n=== TEST 4B: Haplotype Margin-Invariant dd Rewiring ===")
    R_dd = 100
    res_4b: Dict[str, object] = {"replicates": R_dd, "by_N": {}}
    for N in (1000, 5000, 10000):
        null_dd_fp = 0
        null_naive_fp = 0
        alt_dd_power = 0
        alt_dtheta_est = []
        null_dtheta_est = []

        for _ in range(R_dd):
            # Allele A: baseline hub theta_123 = +1.0
            ZA = sample_3site_boltzmann(rng, N, mu=(-0.4, -0.4, -0.4), th2=(0.2, 0.2, 0.2), th3=+1.0)
            # Null Allele B: MASSIVE marginal shift + pairwise shift, SAME theta_123 = +1.0!
            ZB_null = sample_3site_boltzmann(rng, N, mu=(+0.8, -1.2, +0.4), th2=(+1.0, 0.2, 0.2), th3=+1.0)
            # Alt Allele B: same marginal shift + TRUE 3-way rewiring (theta_123: +1.0 -> -0.5, Delta = -1.5!)
            ZB_alt = sample_3site_boltzmann(rng, N, mu=(+0.8, -1.2, +0.4), th2=(+1.0, 0.2, 0.2), th3=-0.5)

            tA = table_2x2x2_from_binary(ZA[:, 0], ZA[:, 1], ZA[:, 2])
            tBn = table_2x2x2_from_binary(ZB_null[:, 0], ZB_null[:, 1], ZB_null[:, 2])
            tBa = table_2x2x2_from_binary(ZB_alt[:, 0], ZB_alt[:, 1], ZB_alt[:, 2])

            # Oracle-fail: naive two-proportion z-test on triple co-occupancy P(1,1,1)
            pA = tA[7] / N
            pBn = tBn[7] / N
            p_pool = (tA[7] + tBn[7]) / (2.0 * N)
            se = math.sqrt(2.0 * p_pool * (1.0 - p_pool) / N) if 0 < p_pool < 1 else 1.0
            z_naive = abs(pBn - pA) / se
            if 2.0 * (1.0 - norm.cdf(z_naive)) <= 0.05:
                null_naive_fp += 1

            # Exact margin-invariant dd
            r_null = exact_dd_2x2x2(tA, tBn)
            r_alt = exact_dd_2x2x2(tA, tBa)
            null_dtheta_est.append(r_null.theta_cmle)
            alt_dtheta_est.append(r_alt.theta_cmle)
            if r_null.p_two <= 0.05:
                null_dd_fp += 1
            if r_alt.p_two <= 0.05:
                alt_dd_power += 1

        entry = {
            "oracle_fail_naive_P111_null_FPR": round(null_naive_fp / R_dd, 4),
            "exact_dd_null_FPR": round(null_dd_fp / R_dd, 4),
            "exact_dd_null_mean_dtheta": round(float(np.mean(null_dtheta_est)), 4),
            "exact_dd_alt_power_dtheta_neg1_5": round(alt_dd_power / R_dd, 4),
            "exact_dd_alt_mean_dtheta": round(float(np.mean(alt_dtheta_est)), 4),
        }
        res_4b["by_N"][str(N)] = entry
        print(
            f"  [dd N={N:5d}/allele] Oracle-Fail naive P(111) FPR={entry['oracle_fail_naive_P111_null_FPR']:.2f} | "
            f"Exact dd Null FPR={entry['exact_dd_null_FPR']:.2f} (dth={entry['exact_dd_null_mean_dtheta']:+.3f}) | "
            f"Alt Power={entry['exact_dd_alt_power_dtheta_neg1_5']:.2f} (dth={entry['exact_dd_alt_mean_dtheta']:+.3f})"
        )

    # ------------------------------------------------------------------
    # TEST 4C: Hardware u64 Bitplane AND + POPCNT Timing Benchmark
    # ------------------------------------------------------------------
    print("\n=== TEST 4C: u64 Bitplane AND+POPCNT Speed Benchmark (M=50, 19,600 Triplets, N=10k) ===")
    N_b, M_b = 10000, 50
    Z_b = (rng.random((N_b, M_b)) < 0.35).astype(np.uint8)
    strata_b = rng.integers(0, 8, size=N_b, dtype=np.int32)

    # Pack once (measure packing time separately too)
    t0 = time.perf_counter()
    bp1, sN1, woff1 = pack_stratified_bitplanes(Z_b, strata=None, n_strata=1)
    pack1_ms = (time.perf_counter() - t0) * 1e3

    t0 = time.perf_counter()
    bp8, sN8, woff8 = pack_stratified_bitplanes(Z_b, strata=strata_b, n_strata=8)
    pack8_ms = (time.perf_counter() - t0) * 1e3

    # Warmup C library
    bitplane_scan_triplets(bp1, S=1, M=M_b, stratum_N=sN1, word_offsets=woff1, return_counts=False)

    times_s1, times_s8 = [], []
    for _ in range(25):
        t0 = time.perf_counter()
        bitplane_scan_triplets(bp1, S=1, M=M_b, stratum_N=sN1, word_offsets=woff1, return_counts=False)
        times_s1.append((time.perf_counter() - t0) * 1e3)

        t0 = time.perf_counter()
        bitplane_scan_triplets(bp8, S=8, M=M_b, stratum_N=sN8, word_offsets=woff8, return_counts=False)
        times_s8.append((time.perf_counter() - t0) * 1e3)

    # Single exact 2x2x2 Fisher call timing (microseconds)
    tab_bench = table_2x2x2_from_binary(Z_b[:, 0], Z_b[:, 1], Z_b[:, 2])
    tabs_bench8 = stratified_tables_from_binary(Z_b[:, 0], Z_b[:, 1], Z_b[:, 2], strata_b, 8)
    t_f1, t_f8 = [], []
    for _ in range(100):
        t0 = time.perf_counter()
        exact_2x2x2_fisher(tab_bench, compute_cmle=False)
        t_f1.append((time.perf_counter() - t0) * 1e6)
        t0 = time.perf_counter()
        exact_stratified_2x2x2_fisher(tabs_bench8, compute_cmle=False)
        t_f8.append((time.perf_counter() - t0) * 1e6)

    res_4c = {
        "N": N_b,
        "M": M_b,
        "n_triplets": (M_b * (M_b - 1) * (M_b - 2)) // 6,
        "pack_S1_ms": round(pack1_ms, 3),
        "pack_S8_ms": round(pack8_ms, 3),
        "scan_S1_median_ms": round(float(np.median(times_s1)), 3),
        "scan_S1_min_ms": round(float(np.min(times_s1)), 3),
        "scan_S8_median_ms": round(float(np.median(times_s8)), 3),
        "scan_S8_min_ms": round(float(np.min(times_s8)), 3),
        "exact_fisher_S1_median_us": round(float(np.median(t_f1)), 1),
        "exact_fisher_S8_median_us": round(float(np.median(t_f8)), 1),
    }
    print(
        f"  Scan 19,600 triplets (N=10k): S=1 median={res_4c['scan_S1_median_ms']:.2f} ms "
        f"(pack={res_4c['pack_S1_ms']:.2f} ms) | "
        f"S=8 median={res_4c['scan_S8_median_ms']:.2f} ms (pack={res_4c['pack_S8_ms']:.2f} ms)"
    )
    print(
        f"  Exact conditional Fisher: S=1 median={res_4c['exact_fisher_S1_median_us']:.1f} us | "
        f"S=8 exact convolution median={res_4c['exact_fisher_S8_median_us']:.1f} us"
    )

    return {"test4a_planted_hub_and_potts": res_4a, "test4b_haplotype_dd": res_4b, "test4c_bitplane_timing": res_4c}


def main() -> None:
    t_start = time.perf_counter()
    rng = np.random.default_rng(20261204)

    results = {
        "version": "v0.1",
        "seed": 20261204,
        "test0_algebra_and_parity": run_test0_algebra_and_parity(rng),
        "test1_enzyme_heterogeneity": run_test1_enzyme_heterogeneity(rng),
        "test2_static_nucleosome": run_test2_static_nucleosome(rng),
        "test3_sliding_nucleosomes": run_test3_sliding_nucleosomes(rng),
        "test4_signal_dd_and_speed": run_test4_signal_dd_and_speed(rng),
        "total_wall_seconds": round(time.perf_counter() - t_start, 2),
    }

    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\nDone in {results['total_wall_seconds']} s -> wrote {RESULTS_PATH}")


if __name__ == "__main__":
    main()

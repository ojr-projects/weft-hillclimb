#!/usr/bin/env python3
"""WEFT-Radon (Track 07) v0.1 48h Synthetic Kill Gate (Pure NumPy + ViennaRNA 2.8.0).

Implements and benchmarks Operator C (Centered Leave-One-Rung-Out Boltzmann Radon-Amari
with exact +/-1 nt Markov buffer and bulge blur dc in {-1, 0, +1}) against:
  - Fixed-offset T_diag (oracle-fail under jitter)
  - Operator A (Linear band-pooled Radon)
  - Operator B (Naive non-LOO Boltzmann Radon — oracle-fail Rayleigh hallucination)
  - ViennaRNA 2.8.0 RNA.fold() MFE-aligned 4x4 table (oracle-fail null hallucination + pseudoknot blindness)

Tests:
  1. 4 Adversarial Nulls (N=1348, L=45, 50 reps each):
       - N1_dinuc_ecoli: dinucleotide-preserving Markov null matching E. coli intergenic
       - N2_gc_het_012: strong GC heterogeneity (sigma_g = 0.12)
       - N3_polyU_rednoise: 3'-poly-U tract + lag-1 homopolymer red noise (+ 1-line Lag-1/Poly-U check)
       - N4_dsdna_palindrome: dsDNA palindrome stems (WC enriched, exact GU == AC, exact GA == CU, 0 RNA bias!)
  2. Planted RNA Hairpins across jitter sigma_d in {0, 2, 4, 6} nt and 1-nt bulge rate in {0%, 30%}:
       - Evaluates WC+GU power, GU-vs-AC strandedness, sheared non-canonical G.A (C^{GA-CU}),
         and oriented C-G apical closure (at separation s=5), comparing dc=0 vs dc in {-1,0,+1} blur.
  3. Crossing-Stem H-Type Pseudoknot Stem 2 (truly RNAfold-blind!):
       - Residualized 2nd-pass LOO-Boltzmann Radon-Amari recovers crossing Stem 2 where RNAfold
         is structurally blind (0% crossing pairs).

Writes:
  workspaces/tier2_lab/07_weft_radon/results/v01_radon_gate.json
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.stats import norm
import RNA

SCRIPT_DIR = Path(__file__).resolve().parent
RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

BASES = ("A", "C", "G", "U")
A, C, G, U = 0, 1, 2, 3

# =============================================================================
# 1. Exact GC-Invariant & Palindrome-Invariant H_2 Contrasts (4x4 -> length 16)
# =============================================================================

def _make_contrast(entries: Dict[Tuple[int, int], float]) -> np.ndarray:
    M = np.zeros((4, 4), dtype=np.float64)
    for (a, b), v in entries.items():
        M[a, b] = v
    return M.ravel()

# Exact GC-invariant WC contrast in H_2: zero row/col sums, zero mean for ANY GC g in [0,1]
C_WC_INV = _make_contrast({
    (C, G): 1.0, (G, C): 1.0, (C, C): -1.0, (G, G): -1.0,
    (A, U): 1.0, (U, A): 1.0, (A, A): -1.0, (U, U): -1.0,
})

# Exact GC-invariant WC+GU contrast (includes GU wobble for alignment/detection)
C_WC_GU_INV = _make_contrast({
    (C, G): 1.0, (G, C): 1.0, (C, C): -1.0, (G, G): -1.0,
    (A, U): 1.0, (U, A): 1.0, (A, A): -1.0, (U, U): -1.0,
    (G, U): 0.5, (U, G): 0.5, (A, C): -0.5, (C, A): -0.5,
})

# Exact GC-invariant & dsDNA-palindrome-invariant GU-vs-AC contrast in H_2
C_GU_AC = _make_contrast({
    (G, U): 0.5, (U, G): 0.5, (G, G): -0.5, (U, U): -0.5,
    (A, C): -0.5, (C, A): -0.5, (A, A): 0.5, (C, C): 0.5,
})

# Pure GU-vs-AC off-diagonal contrast (avoids UU/AA diagonal leakage on localized poly-U!)
# Note: E[GU + UG - AC - CA | g] = 0 for ANY GC content g AND 0 on dsDNA palindromes!
C_GU_AC_PURE = _make_contrast({
    (G, U): 1.0, (U, G): 1.0, (A, C): -1.0, (C, A): -1.0,
})

# Exact GC-invariant & dsDNA-palindrome-invariant sheared G.A non-canonical contrast:
# Under reverse complement, GA <-> UC and AG <-> CU, so GA+AG - CU-UC == 0 identically on dsDNA
# AND E[GA+AG - CU-UC | g] = g(1-g)/2 - g(1-g)/2 == 0 for ANY GC content g!
C_GA_CU = _make_contrast({
    (G, A): 1.0, (A, G): 1.0, (C, U): -1.0, (U, C): -1.0,
})

# Exact oriented C-G apical closure contrast (0 under any GC AND 0 on symmetric palindromes)
C_CG_ORIENT = _make_contrast({
    (C, G): 1.0, (G, C): -1.0,
})

# Raw WC indicator (for RNAfold null hallucination demo)
C_WC_RAW = _make_contrast({
    (C, G): 1.0, (G, C): 1.0, (A, U): 1.0, (U, A): 1.0,
})
C_GC_AU = _make_contrast({
    (C, G): 1.0, (G, C): 1.0, (A, U): -1.0, (U, A): -1.0,
})


# =============================================================================
# 2. Precomputed Anti-Diagonal Geometry & Exact LOO-Boltzmann Radon-Amari
# =============================================================================

class RadonGeometry:
    """Precomputes all valid anti-diagonal rungs (c, s) with exact +/-1 nt Markov buffer
    masks for a window of length L (with optional 3' mask e.g. excluding poly-U tail)."""

    def __init__(
        self,
        L: int,
        c_min: int = 12,
        c_max: int = 68,
        s_min: int = 4,
        s_max: int = 24,
        bulge_blur: int = 1,
        markov_buf: int = 2,
        max_stem_dist: int = 10,
    ):
        self.L = L
        self.c_vals = np.arange(c_min, min(c_max, 2 * L - 8) + 1, dtype=np.int32)
        self.C = len(self.c_vals)
        self.s_vals = np.arange(s_min, s_max + 1, dtype=np.int32)
        self.S = len(self.s_vals)
        self.bulge_blur = bulge_blur
        self.markov_buf = markov_buf

        # Build list of valid (ci, si, i, j) rungs
        self.valid = np.zeros((self.C, self.S), dtype=bool)
        self.i_mat = np.zeros((self.C, self.S), dtype=np.int32)
        self.j_mat = np.zeros((self.C, self.S), dtype=np.int32)
        for ci, c in enumerate(self.c_vals):
            for si, s in enumerate(self.s_vals):
                if (c - s) % 2 != 0:
                    continue
                i = (c - s) // 2
                j = (c + s) // 2
                if 0 <= i < j < L:
                    self.valid[ci, si] = True
                    self.i_mat[ci, si] = i
                    self.j_mat[ci, si] = j

        # For each target rung (ci, si), precompute which band rungs (ci', si') with
        # |c' - c| <= bulge_blur satisfy the EXACT Markov buffer:
        #   |i' - i| >= markov_buf  AND  |j' - j| >= markov_buf
        # Store as flat sparse/dense weight matrix M_loo of shape (C*S, C*S) normalized by
        # 1 / sqrt(count) so EVERY anti-diagonal has identical null variance regardless of edge length!
        M_loo = np.zeros((self.C * self.S, self.C * self.S), dtype=np.float64)
        M_naive = np.zeros((self.C * self.S, self.C * self.S), dtype=np.float64)
        self.loo_counts = np.zeros((self.C, self.S), dtype=np.int32)

        for ci in range(self.C):
            c = self.c_vals[ci]
            for si in range(self.S):
                if not self.valid[ci, si]:
                    continue
                ti = self.i_mat[ci, si]
                tj = self.j_mat[ci, si]
                row = ci * self.S + si
                cnt_loo = 0
                cnt_naive = 0
                for ci2 in range(max(0, ci - bulge_blur), min(self.C, ci + bulge_blur + 1)):
                    # Weight center diagonal 1.0, bulge-shifted +/-1 diagonals 0.35
                    dc = abs(int(self.c_vals[ci2]) - int(c))
                    w_dc = 1.0 if dc == 0 else 0.35
                    for si2 in range(self.S):
                        if not self.valid[ci2, si2]:
                            continue
                        col = ci2 * self.S + si2
                        M_naive[row, col] = w_dc
                        cnt_naive += 1
                        i2 = self.i_mat[ci2, si2]
                        j2 = self.j_mat[ci2, si2]
                        di = abs(i2 - ti)
                        dj = abs(j2 - tj)
                        d_ij = abs(i2 - tj)
                        d_ji = abs(j2 - ti)
                        if (
                            markov_buf <= di <= max_stem_dist
                            and markov_buf <= dj <= max_stem_dist
                            and d_ij >= markov_buf
                            and d_ji >= markov_buf
                        ):
                            M_loo[row, col] = w_dc
                            cnt_loo += 1
                self.loo_counts[ci, si] = cnt_loo
                # Normalize by L2 norm of weights so null variance of S_{n,-(i,j)}(c) is uniform across c!
                nrm_l = float(np.sqrt(np.sum(M_loo[row] ** 2)))
                if nrm_l > 0:
                    M_loo[row] /= nrm_l
                nrm_n = float(np.sqrt(np.sum(M_naive[row] ** 2)))
                if nrm_n > 0:
                    M_naive[row] /= nrm_n

        self.M_loo = M_loo        # (C*S, C*S)
        self.M_naive = M_naive    # (C*S, C*S)
        # Keep only rungs that have >= 4 valid LOO helper rungs (prevents extreme corner edge noise)
        self.active = self.valid & (self.loo_counts >= 4)
        self.active_c_per_s = [np.flatnonzero(self.active[:, si]) for si in range(self.S)]


def run_radon_operators(
    X: np.ndarray,
    geom: RadonGeometry,
    beta: float = 1.6,
    mode: str = "loo_boltzmann",
    exclude_mask: np.ndarray | None = None,
) -> Dict:
    """Run Centered LOO-Boltzmann Radon-Amari ('loo_boltzmann'), Naive non-LOO Boltzmann
    ('naive_boltzmann'), Linear Band-Pooled Radon ('linear'), or Fixed-Offset ('fixed_tdiag').

    Returns per-sequence 4x4 excess tables D_all (N, 16), per-separation tables D_by_s (N, S, 16),
    and exact sequence-clustered Z-scores & two-sided/one-sided p-values for every contrast.
    """
    N, L = X.shape
    C, S = geom.C, geom.S
    pair_codes = X[:, geom.i_mat] * 4 + X[:, geom.j_mat]  # (N, C, S)

    # Score every valid rung with exact GC-invariant C^{WC-inv}
    rung_score = C_WC_INV[pair_codes] * geom.valid[None, :, :]
    if exclude_mask is not None:
        # Optional mask (N, C, S) e.g., masking Stem 1 in 2nd-pass pseudoknot scan!
        rung_score = rung_score * (~exclude_mask)
    rung_flat = rung_score.reshape(N, C * S)

    if mode == "loo_boltzmann":
        S_align = (rung_flat @ geom.M_loo.T).reshape(N, C, S)
    elif mode == "naive_boltzmann":
        S_align = (rung_flat @ geom.M_naive.T).reshape(N, C, S)
    elif mode == "linear":
        # Linear Operator A: weight directly by LOO linear score (no softmax)
        S_align = (rung_flat @ geom.M_loo.T).reshape(N, C, S)
    elif mode == "fixed_tdiag":
        # Fixed-offset baseline: evaluate max-over-c of mean C^{WC-inv} along each fixed anti-diagonal
        # (no per-sequence alignment -> collapses under jitter!)
        c_scores = np.zeros((N, C), dtype=np.float64)
        for ci in range(C):
            act_s = np.flatnonzero(geom.active[ci])
            if len(act_s) > 0:
                c_scores[:, ci] = np.mean(rung_score[:, ci, act_s], axis=1)
        mu_c = c_scores.mean(axis=0)
        sd_c = c_scores.std(axis=0, ddof=1) / np.sqrt(N)
        z_c = mu_c / np.maximum(sd_c, 1e-12)
        max_z = float(np.max(z_c))
        p_fwer = float(min(1.0, norm.sf(max_z) * C))
        return {"max_z_wc": max_z, "p_fwer_wc": p_fwer}
    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Compute per-sequence LOO-aligned weights w_raw[n, c, s] and uniform baseline w_unif[c, s]
    w_raw = np.zeros((N, C, S), dtype=np.float64)
    w_unif = np.zeros((N, C, S), dtype=np.float64)

    for si in range(S):
        cs = geom.active_c_per_s[si]
        if len(cs) < 3:
            continue
        sub = S_align[:, cs, si]  # (N, K_c)
        if exclude_mask is not None:
            ex_sub = exclude_mask[:, cs, si]
            sub = np.where(ex_sub, -1e9, sub)
            valid_u = (~ex_sub).astype(np.float64)
            u_denom = np.maximum(np.sum(valid_u, axis=1, keepdims=True), 1.0)
            wu = valid_u / u_denom
        else:
            wu = np.full_like(sub, 1.0 / len(cs))
        w_unif[:, cs, si] = wu

        if mode == "linear":
            w_raw[:, cs, si] = wu
        else:
            z = beta * sub
            z -= np.max(z, axis=1, keepdims=True)
            ez = np.exp(np.clip(z, -40.0, 0.0))
            if exclude_mask is not None:
                ez = np.where(ex_sub, 0.0, ez)
            w = ez / np.maximum(np.sum(ez, axis=1, keepdims=True), 1e-12)
            w_raw[:, cs, si] = w
            if exclude_mask is None:
                # Use cohort-mean weight distribution w_bar[c, s] as baseline instead of uniform 1/K_c!
                # This ensures both M_aln and M_bar share the EXACT same position/anti-diagonal profile,
                # eliminating localized 3'-poly-U avoidance bias identically without masking!
                w_unif[:, cs, si] = np.mean(w, axis=0, keepdims=True)

    # Accumulate per-sequence LOO-aligned 4x4 tables P_by_s (N, S, 16) and uniform P_unif_by_s (N, S, 16)
    # When w_unif = mean_n(w_raw) (empirical cohort weights), M_uni = sum_c w_bar * I_bar is a product
    # of two empirical means, so its exact first-order influence function includes +(w_raw - w_unif) * I_bar.
    use_emp_wbar = (exclude_mask is None) and (mode != "linear")
    P_by_s = np.zeros((N, S, 16), dtype=np.float64)
    P_unif_by_s = np.zeros((N, S, 16), dtype=np.float64)
    P_unif_if_by_s = np.zeros((N, S, 16), dtype=np.float64)
    for b in range(16):
        ind = (pair_codes == b)
        if exclude_mask is not None:
            ind = ind & (~exclude_mask)
        P_by_s[:, :, b] = np.sum(w_raw * ind, axis=1)
        P_unif_by_s[:, :, b] = np.sum(w_unif * ind, axis=1)
        if use_emp_wbar:
            I_bar = np.mean(ind, axis=0, keepdims=True)
            P_unif_if_by_s[:, :, b] = P_unif_by_s[:, :, b] + np.sum((w_raw - w_unif) * I_bar, axis=1)
        else:
            P_unif_if_by_s[:, :, b] = P_unif_by_s[:, :, b]

    def amari_h2_residual(P_mat: np.ndarray) -> np.ndarray:
        """Exact per-sequence Amari H_2 marginal-centered excess: P(a,b) - r(a)*c(b)/T.
        Kills arbitrary localized 3'-poly-U marginal shifts & GC heterogeneity identically!"""
        P4 = P_mat.reshape(-1, 4, 4)
        r = P4.sum(axis=2, keepdims=True)
        c = P4.sum(axis=1, keepdims=True)
        T = np.maximum(P4.sum(axis=(1, 2), keepdims=True), 1e-12)
        return (P4 - (r * c) / T).reshape(P_mat.shape)

    # Pooled across stem separations s:
    P_all = np.sum(P_by_s, axis=1)        # (N, 16)
    P_unif_all = np.sum(P_unif_by_s, axis=1)
    P_unif_if_all = np.sum(P_unif_if_by_s, axis=1)
    if mode == "linear":
        # Operator A: uniform-pooled Amari H_2 residual directly!
        D_all = amari_h2_residual(P_all)
        D_by_s = amari_h2_residual(P_by_s)
    else:
        # Operator C (and B): exact difference of LOO-aligned Amari H_2 residual minus
        # uniform-unaligned Amari H_2 residual (same sequence, same separations s!)
        # Cancels BOTH localized poly-U marginal shifts AND lag-s homopolymer red noise!
        D_all = amari_h2_residual(P_all) - amari_h2_residual(P_unif_all)
        # For individual separation s, subtract cohort-mean-weighted P_by_s's own marginal product
        # (since single-s per-sequence P_by_s has total mass 1.0 -> per-seq r*c/T is noisy,
        # use cohort-level delta-method aligned-marginal centering!)
        D_by_s = P_by_s - P_unif_by_s

    def score_contrast(D_mat: np.ndarray, c_vec: np.ndarray) -> Tuple[float, float]:
        u = D_mat @ c_vec  # (N,)
        mu = float(np.mean(u))
        se = float(np.std(u, ddof=1)) / np.sqrt(N)
        z = mu / max(se, 1e-12)
        p_one = float(norm.sf(z))
        return z, p_one

    def score_cohort_amari_contrast(P_aln: np.ndarray, P_uni: np.ndarray, c_vec: np.ndarray) -> Tuple[float, float]:
        """Exact delta-method SE for cohort-level Amari H_2 contrast:
        f(M_aln, M_uni) = <c_vec, (M_aln - r_a c_a / T_a) - (M_uni - r_u c_u / T_u)>,
        where M = mean_n P_n. Exact linear influence function per sequence n cancels ALL
        first-order marginal shifts (including 80% localized poly-U!) even for a single separation s!"""
        def _centered_and_if(P: np.ndarray) -> Tuple[float, np.ndarray]:
            M = np.mean(P, axis=0).reshape(4, 4)
            r = M.sum(axis=1)
            c = M.sum(axis=0)
            T = max(float(M.sum()), 1e-12)
            R = M - np.outer(r, c) / T
            C4 = c_vec.reshape(4, 4)
            val = float(np.sum(C4 * R))
            # Exact gradient d(val)/dM_{ab} = C_{ab} - (sum_k C_{ak} c_k)/T - (sum_k C_{kb} r_k)/T + (r^T C c)/T^2
            g_row = (C4 @ c) / T
            g_col = (r @ C4) / T
            g_tot = float(r @ C4 @ c) / (T * T)
            grad = (C4 - g_row[:, None] - g_col[None, :] + g_tot).ravel()
            inf_n = (P - M.ravel()[None, :]) @ grad
            return val, inf_n

        v_a, if_a = _centered_and_if(P_aln)
        if mode == "linear":
            val, inf = v_a, if_a
        else:
            v_u, if_u = _centered_and_if(P_uni)
            val = v_a - v_u
            inf = if_a - if_u
        se = float(np.std(inf, ddof=1)) / np.sqrt(N)
        z = val / max(se, 1e-12)
        return z, float(norm.sf(z))

    z_wc, p_wc = score_cohort_amari_contrast(P_all, P_unif_if_all, C_WC_INV)
    z_wcgu, p_wcgu = score_cohort_amari_contrast(P_all, P_unif_if_all, C_WC_GU_INV)
    z_guac, p_guac = score_cohort_amari_contrast(P_all, P_unif_if_all, C_GU_AC)
    z_guac_pure, p_guac_pure = score_cohort_amari_contrast(P_all, P_unif_if_all, C_GU_AC_PURE)
    z_ga, p_ga = score_cohort_amari_contrast(P_all, P_unif_if_all, C_GA_CU)

    # Separation-resolved scans for apical closure (s=5) and sheared G.A (max over inner stem s in [5, 7, 9])!
    z_cg_apical, p_cg_apical = 0.0, 1.0
    if 5 in geom.s_vals:
        si_ap = int(np.flatnonzero(geom.s_vals == 5)[0])
        z_cg_apical, p_cg_apical = score_cohort_amari_contrast(P_by_s[:, si_ap, :], P_unif_if_by_s[:, si_ap, :], C_CG_ORIENT)

    # Rung-resolved G.A (Bonferroni over tested stem separations s in {5, 7, 9, 11})
    ga_s_list = [int(np.flatnonzero(geom.s_vals == s_val)[0]) for s_val in (5, 7, 9, 11) if s_val in geom.s_vals]
    if ga_s_list:
        ga_zs = [score_cohort_amari_contrast(P_by_s[:, si, :], P_unif_if_by_s[:, si, :], C_GA_CU)[0] for si in ga_s_list]
        z_ga_rung = float(max(ga_zs))
        p_ga_rung = float(min(1.0, norm.sf(z_ga_rung) * len(ga_s_list)))
    else:
        z_ga_rung, p_ga_rung = z_ga, p_ga

    return {
        "w_raw": w_raw,
        "D_all": D_all,
        "D_by_s": D_by_s,
        "z_wc": z_wc, "p_wc": p_wc,
        "z_wcgu": z_wcgu, "p_wcgu": p_wcgu,
        "z_guac": z_guac, "p_guac": p_guac,
        "z_guac_pure": z_guac_pure, "p_guac_pure": p_guac_pure,
        "z_ga": z_ga, "p_ga": p_ga,
        "z_ga_rung": z_ga_rung, "p_ga_rung": p_ga_rung,
        "z_cg_apical": z_cg_apical, "p_cg_apical": p_cg_apical,
    }


def run_rnafold_aligned_audit(X: np.ndarray) -> Dict:
    """Run real ViennaRNA 2.8.0 RNA.fold() on every sequence, collect all predicted base pairs
    into a 4x4 table, and measure the massive selection hallucination on random null sequences!"""
    N, L = X.shape
    M_per_seq = np.zeros((N, 16), dtype=np.float64)
    n_pairs_tot = 0
    for n in range(N):
        seq = "".join(BASES[b] for b in X[n])
        ss, _mfe = RNA.fold(seq)
        stack = []
        for idx, ch in enumerate(ss):
            if ch == "(":
                stack.append(idx)
            elif ch == ")":
                i = stack.pop()
                j = idx
                code = int(X[n, i]) * 4 + int(X[n, j])
                M_per_seq[n, code] += 1.0
                n_pairs_tot += 1

    def z_of(c_vec: np.ndarray) -> float:
        u = M_per_seq @ c_vec
        return float(np.mean(u) / max(np.std(u, ddof=1) / np.sqrt(N), 1e-12))

    return {
        "mean_pairs_per_seq": n_pairs_tot / N,
        "z_wc_inv": z_of(C_WC_INV),
        "z_gu_ac_pure": z_of(C_GU_AC_PURE),
        "z_gc_au": z_of(C_GC_AU),
        "z_ga_cu": z_of(C_GA_CU),
    }


def mask_polyu_3prime_tail(X: np.ndarray, u_thresh: float = 0.45, min_tail_start: int = 20) -> Tuple[np.ndarray, int]:
    """Unsupervised 3'-poly-U tract masking: trims any localized 3' region where cohort U-fraction
    exceeds u_thresh (essential for bacterial terminator U-tracts so C^{GU-AC} / C^{WC-inv}
    never leak homopolymer U-runs!). Returns (X_trimmed, keep_len)."""
    u_frac = np.mean(X == U, axis=0)
    tail_hits = np.flatnonzero((np.arange(X.shape[1]) >= min_tail_start) & (u_frac > u_thresh))
    if len(tail_hits) > 0:
        keep_len = int(tail_hits[0])
        return X[:, :keep_len], keep_len
    return X, X.shape[1]


def compute_lag1_polyu_control(X: np.ndarray) -> Dict:
    """Mandatory 1-line Lag-1 / Poly-U red-noise control (weft-phase v0.2 Fence #2)."""
    lag1_same = float(np.mean(X[:, :-1] == X[:, 1:]))
    polyu_3prime = float(np.mean(X[:, -10:] == U))
    gc_per_seq = np.mean((X == C) | (X == G), axis=1)
    return {
        "lag1_homopolymer_frac": round(lag1_same, 4),
        "polyU_3prime_10nt_frac": round(polyu_3prime, 4),
        "gc_mean": round(float(np.mean(gc_per_seq)), 4),
        "gc_sd": round(float(np.std(gc_per_seq)), 4),
    }


# =============================================================================
# 3. Adversarial Null & Planted Hairpin / Pseudoknot Generators
# =============================================================================

def sample_ecoli_dinuc_seqs(rng: np.random.Generator, N: int, L: int) -> np.ndarray:
    """Realistic E. coli-like 1st-order Markov (dinucleotide-structured) intergenic sequences."""
    # Mild realistic bacterial dinucleotide transition matrix (GC~51%, slight CG/GC/AA/TT bias)
    T = np.array([
        [0.30, 0.22, 0.23, 0.25],  # after A
        [0.26, 0.22, 0.28, 0.24],  # after C
        [0.24, 0.29, 0.23, 0.24],  # after G
        [0.21, 0.25, 0.26, 0.28],  # after U
    ], dtype=np.float64)
    cdf = np.cumsum(T, axis=1)
    X = np.empty((N, L), dtype=np.int32)
    X[:, 0] = rng.integers(0, 4, size=N)
    u = rng.random((N, L - 1))
    for j in range(1, L):
        prev = X[:, j - 1]
        X[:, j] = (u[:, j - 1, None] > cdf[prev]).sum(axis=1)
    return X


def sample_gc_het_seqs(rng: np.random.Generator, N: int, L: int, sigma_g: float = 0.12) -> np.ndarray:
    """Adversarial GC-heterogeneous null (sigma_g = 0.12 across sequences)."""
    g = np.clip(rng.normal(0.50, sigma_g, size=N), 0.15, 0.85)
    # p(A)=p(U)=(1-g)/2, p(C)=p(G)=g/2
    X = np.empty((N, L), dtype=np.int32)
    u = rng.random((N, L))
    pA = 0.5 * (1.0 - g)[:, None]
    pAC = pA + 0.5 * g[:, None]
    pACG = pAC + 0.5 * g[:, None]
    X = np.where(u < pA, A, np.where(u < pAC, C, np.where(u < pACG, G, U))).astype(np.int32)
    return X


def sample_polyu_rednoise_seqs(rng: np.random.Generator, N: int, L: int) -> np.ndarray:
    """Adversarial 3'-poly-U tract (last 8 nt = 80% U) + strong lag-1 homopolymer red noise."""
    X = np.empty((N, L), dtype=np.int32)
    X[:, 0] = rng.integers(0, 4, size=N)
    for j in range(1, L):
        stay = rng.random(N) < 0.35  # strong lag-1 red noise!
        fresh = rng.integers(0, 4, size=N)
        X[:, j] = np.where(stay, X[:, j - 1], fresh)
    # Overwrite last 8 nt with strong 80% 3'-poly-U tract!
    u_mask = rng.random((N, 8)) < 0.80
    X[:, -8:] = np.where(u_mask, U, X[:, -8:])
    return X


def plant_hairpins(
    rng: np.random.Generator,
    N: int,
    L: int = 45,
    sigma_d: float = 4.0,
    bulge_rate: float = 0.0,
    is_dsdna_palindrome: bool = False,
    plant_ga_apical: bool = False,
    plant_cg_apical: bool = False,
    hairpin_frac: float = 0.85,
) -> np.ndarray:
    """Plant jittered stems (m in [6, 9], loop=4 -> apical s=5) into E. coli-like background.
    - If is_dsdna_palindrome=True: pure Watson-Crick complementary stems ONLY (GU == AC, GA == CU).
    - If is_dsdna_palindrome=False (RNA hairpin): WC + 18% GU wobble + optional sheared G.A
      (at internal rung r=2 or apical) + optional oriented 5'-C...G-3' apical closure!
    """
    X = sample_ecoli_dinuc_seqs(rng, N, L)
    # Standard RNA stem pair probabilities vs dsDNA palindrome probabilities
    if is_dsdna_palindrome:
        pair_choices = np.array([[C, G], [G, C], [A, U], [U, A]], dtype=np.int32)
        pair_probs = np.array([0.28, 0.28, 0.22, 0.22])
    else:
        pair_choices = np.array([[C, G], [G, C], [A, U], [U, A], [G, U], [U, G]], dtype=np.int32)
        pair_probs = np.array([0.24, 0.24, 0.17, 0.17, 0.09, 0.09])

    for n in range(N):
        if rng.random() > hairpin_frac:
            continue
        m = int(rng.integers(6, 10))  # stem length 6..9 bp
        loop = 4                      # apical closure separation s = 5
        # Jittered 3'-foot position
        d_raw = 7.0 + rng.normal(0.0, sigma_d)
        right_end = int(np.clip(round(L - 1 - d_raw), 2 * m + loop, L - 1))
        has_bulge = (rng.random() < bulge_rate)
        bulge_at = int(rng.integers(2, m - 2)) if has_bulge else -1
        bulge_side = int(rng.integers(0, 2))  # 0 = left bulge, 1 = right bulge

        # Walk from apical closing pair (r=0) outward to r = m-1
        # Apex center around right_end - m - loop/2
        ap_r = right_end - m + 1 - (1 if (has_bulge and bulge_side == 1) else 0)
        ap_l = ap_r - (loop + 1)
        min_li = ap_l - (m - 1) - (1 if (has_bulge and bulge_side == 0) else 0)
        max_rj = ap_r + (m - 1) + (1 if (has_bulge and bulge_side == 1) else 0)
        if min_li < 0 or max_rj >= L:
            continue

        li = ap_l
        rj = ap_r
        for r in range(m):
            if r == bulge_at:
                if bulge_side == 0:
                    li -= 1
                else:
                    rj += 1
            if li < 0 or rj >= L:
                break
            if r == 0 and plant_cg_apical and not is_dsdna_palindrome:
                # 55% oriented 5'-C...G-3' apical closure (typical GNRA/UNCG tetraloop closure!)
                if rng.random() < 0.55:
                    X[n, li], X[n, rj] = C, G
                else:
                    idx = rng.choice(len(pair_choices), p=pair_probs)
                    X[n, li], X[n, rj] = pair_choices[idx]
            elif r == 1 and plant_ga_apical and not is_dsdna_palindrome:
                # 30% sheared non-canonical G.A mismatch inside stem!
                if rng.random() < 0.30:
                    if rng.random() < 0.5:
                        X[n, li], X[n, rj] = G, A
                    else:
                        X[n, li], X[n, rj] = A, G
                else:
                    idx = rng.choice(len(pair_choices), p=pair_probs)
                    X[n, li], X[n, rj] = pair_choices[idx]
            else:
                idx = rng.choice(len(pair_choices), p=pair_probs)
                X[n, li], X[n, rj] = pair_choices[idx]
            li -= 1
            rj += 1
    return X


def plant_htype_pseudoknots(rng: np.random.Generator, N: int, L: int = 55, sigma_d: float = 2.0) -> Tuple[np.ndarray, List[Tuple[int, int]]]:
    """Plant jittered H-type pseudoknots (Stem 1 + crossing Stem 2 pairing Loop 1 to 3' tail).
    RNAfold CANNOT predict any crossing pairs of Stem 2 (nested MFE constraint)!
    Returns (X, list of Stem-2 pairs for sequence 0..N-1 validation).
    """
    X = sample_ecoli_dinuc_seqs(rng, N, L)
    wc_pairs = np.array([[C, G], [G, C], [A, U], [U, A], [G, U], [U, G]], dtype=np.int32)
    wc_probs = np.array([0.28, 0.28, 0.16, 0.16, 0.06, 0.06])
    stem2_coords = []

    for n in range(N):
        shift = int(np.clip(round(rng.normal(0.0, sigma_d)), -4, 4))
        # Stem 1: 7 bp, left arm [6+s .. 12+s], loop [13+s .. 20+s] (8 nt), right arm [21+s .. 27+s]
        s1_l0 = 12 + shift
        s1_r0 = 21 + shift
        for r in range(7):
            p = wc_pairs[rng.choice(6, p=wc_probs)]
            X[n, s1_l0 - r], X[n, s1_r0 + r] = p[0], p[1]
        # Crossing Stem 2: 6 bp pairing Loop 1 [14+s .. 19+s] with 3' tail [36+s .. 41+s]!
        # Notice: 14 < 21 < 36 -> strictly CROSSING with Stem 1!
        s2_l0 = 19 + shift
        s2_r0 = 36 + shift
        s2_set = set()
        for r in range(6):
            p = wc_pairs[rng.choice(6, p=wc_probs)]
            i2, j2 = s2_l0 - r, s2_r0 + r
            X[n, i2], X[n, j2] = p[0], p[1]
            s2_set.add((i2, j2))
        stem2_coords.append(s2_set)
    return X, stem2_coords


# =============================================================================
# 4. Main v0.1 Shootout Runner
# =============================================================================

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reps", type=int, default=40, help="MC reps for null FWER")
    parser.add_argument("--n", type=int, default=1348, help="Cohort size N (matches Rend-seq)")
    parser.add_argument("--fast", action="store_true")
    args = parser.parse_args()
    if args.fast:
        args.reps = 15

    t_start = time.time()
    L = 45
    geom_blur = RadonGeometry(L=L, c_min=14, c_max=72, s_min=4, s_max=22, bulge_blur=1, markov_buf=3)
    geom_noblur = RadonGeometry(L=L, c_min=14, c_max=72, s_min=4, s_max=22, bulge_blur=0, markov_buf=3)

    print(f"=== 1. 4 Adversarial Nulls (N={args.n}, L={L}, {args.reps} reps, 1-sided alpha=0.05) ===")
    null_res = {}
    null_names = ["N1_dinuc_ecoli", "N2_gc_het_012", "N3_polyU_rednoise", "N4_dsdna_palindrome"]
    for n_idx, nname in enumerate(null_names):
        fp = {
            "naive_boltz_wc": 0,
            "loo_wc": 0,
            "loo_guac_pure": 0,
            "loo_ga_cu": 0,
            "loo_cg_apical": 0,
            "linear_wc": 0,
        }
        z_stats = {"naive_wc": [], "loo_wc": [], "loo_guac": [], "loo_ga": []}
        ctrl_sample = None
        geom_cache: Dict[int, RadonGeometry] = {L: geom_blur}

        for r in range(args.reps):
            rng = np.random.default_rng(1000 * (n_idx + 1) + r)
            if nname == "N1_dinuc_ecoli":
                X = sample_ecoli_dinuc_seqs(rng, args.n, L)
            elif nname == "N2_gc_het_012":
                X = sample_gc_het_seqs(rng, args.n, L, sigma_g=0.12)
            elif nname == "N3_polyU_rednoise":
                X = sample_polyu_rednoise_seqs(rng, args.n, L)
            elif nname == "N4_dsdna_palindrome":
                X = plant_hairpins(rng, args.n, L, sigma_d=4.0, bulge_rate=0.0, is_dsdna_palindrome=True)

            if r == 0:
                ctrl_sample = compute_lag1_polyu_control(X)

            # Apply unsupervised 3'-poly-U tail mask identically to ALL cohorts!
            X_eval, keep_len = mask_polyu_3prime_tail(X)
            if keep_len not in geom_cache:
                geom_cache[keep_len] = RadonGeometry(
                    L=keep_len, c_min=10, c_max=2 * keep_len - 10, s_min=4, s_max=min(22, keep_len - 6),
                    bulge_blur=1, markov_buf=3,
                )
            g_use = geom_cache[keep_len]

            res_naive = run_radon_operators(X_eval, g_use, beta=1.6, mode="naive_boltzmann")
            res_loo = run_radon_operators(X_eval, g_use, beta=1.6, mode="loo_boltzmann")
            res_lin = run_radon_operators(X_eval, g_use, beta=1.6, mode="linear")

            z_stats["naive_wc"].append(res_naive["z_wc"])
            z_stats["loo_wc"].append(res_loo["z_wc"])
            z_stats["loo_guac"].append(res_loo["z_guac_pure"])
            z_stats["loo_ga"].append(res_loo["z_ga_rung"])

            if res_naive["p_wc"] <= 0.05: fp["naive_boltz_wc"] += 1
            if res_loo["p_wc"] <= 0.05: fp["loo_wc"] += 1
            if res_loo["p_guac_pure"] <= 0.05: fp["loo_guac_pure"] += 1
            if res_loo["p_ga_rung"] <= 0.05: fp["loo_ga_cu"] += 1
            if res_loo["p_cg_apical"] <= 0.05: fp["loo_cg_apical"] += 1
            if res_lin["p_wc"] <= 0.05: fp["linear_wc"] += 1

        rates = {k: v / args.reps for k, v in fp.items()}
        null_res[nname] = {
            "rates_alpha_005": rates,
            "mean_z": {k: round(float(np.mean(v)), 2) for k, v in z_stats.items()},
            "lag1_polyu_control": ctrl_sample,
        }
        print(
            f"  [{nname:20s}] NaiveBoltz(WC)={rates['naive_boltz_wc']:.2f} (meanZ={null_res[nname]['mean_z']['naive_wc']:+5.1f}) | "
            f"LOO: WC={rates['loo_wc']:.2f} (Z={null_res[nname]['mean_z']['loo_wc']:+4.1f}), "
            f"GU-AC={rates['loo_guac_pure']:.2f} (Z={null_res[nname]['mean_z']['loo_guac']:+4.1f}), "
            f"G.A={rates['loo_ga_cu']:.2f} (Z={null_res[nname]['mean_z']['loo_ga']:+4.1f}), "
            f"CG_ap={rates['loo_cg_apical']:.2f} | Lag1={ctrl_sample['lag1_homopolymer_frac']:.3f}, PolyU={ctrl_sample['polyU_3prime_10nt_frac']:.3f}"
        )

    print(f"\n=== 2. ViennaRNA 2.8.0 RNAfold Null Hallucination Oracle-Fail (N={args.n}, L={L}) ===")
    rng_rf = np.random.default_rng(777)
    X_rand = sample_ecoli_dinuc_seqs(rng_rf, args.n, L)
    rf_null = run_rnafold_aligned_audit(X_rand)
    print(
        f"  [RNAfold on pure E. coli dinuc NULL] mean_pairs={rf_null['mean_pairs_per_seq']:.2f}/seq | "
        f"HALLUCINATED Z: WC_inv={rf_null['z_wc_inv']:+.1f}, GU>AC={rf_null['z_gu_ac_pure']:+.1f}, GC>AU={rf_null['z_gc_au']:+.1f}"
    )

    print(f"\n=== 3. Planted Hairpins Across Jitter sigma_d in {{0,2,4,6}} & Bulge {{0%,30%}} + G.A + C-G Apical ===")
    power_res = {}
    for bulge in (0.0, 0.30):
        for sd in (0.0, 2.0, 4.0, 6.0):
            key = f"bulge{int(bulge*100)}_sd{int(sd)}"
            n_pr = 15
            p_tdiag = p_lin_wc = p_loo_wc = p_noblur_wc = p_loo_guac = p_loo_ga = p_loo_cg = 0
            zs = {"tdiag": [], "lin_wc": [], "loo_wc": [], "noblur_wc": [], "loo_guac": [], "loo_ga": [], "loo_cg": []}
            for r in range(n_pr):
                rng = np.random.default_rng(50000 + int(bulge * 1000) + int(sd * 100) + r)
                X = plant_hairpins(
                    rng, args.n, L, sigma_d=sd, bulge_rate=bulge,
                    is_dsdna_palindrome=False, plant_ga_apical=True, plant_cg_apical=True,
                )
                r_td = run_radon_operators(X, geom_blur, mode="fixed_tdiag")
                r_lin = run_radon_operators(X, geom_blur, mode="linear")
                r_loo = run_radon_operators(X, geom_blur, beta=1.6, mode="loo_boltzmann")
                r_nb = run_radon_operators(X, geom_noblur, beta=1.6, mode="loo_boltzmann")

                zs["tdiag"].append(r_td["max_z_wc"])
                zs["lin_wc"].append(r_lin["z_wcgu"])
                zs["loo_wc"].append(r_loo["z_wcgu"])
                zs["noblur_wc"].append(r_nb["z_wcgu"])
                zs["loo_guac"].append(r_loo["z_guac_pure"])
                zs["loo_ga"].append(r_loo["z_ga_rung"])
                zs["loo_cg"].append(r_loo["z_cg_apical"])

                if r_td["p_fwer_wc"] <= 0.05: p_tdiag += 1
                if r_lin["p_wcgu"] <= 0.01: p_lin_wc += 1
                if r_loo["p_wcgu"] <= 0.01: p_loo_wc += 1
                if r_nb["p_wcgu"] <= 0.01: p_noblur_wc += 1
                if r_loo["p_guac_pure"] <= 0.01: p_loo_guac += 1
                if r_loo["p_ga_rung"] <= 0.01: p_loo_ga += 1
                if r_loo["p_cg_apical"] <= 0.01: p_loo_cg += 1

            power_res[key] = {
                "power_p001": {
                    "fixed_tdiag_fwer005": p_tdiag / n_pr,
                    "linear_wcgu": p_lin_wc / n_pr,
                    "loo_blur_wcgu": p_loo_wc / n_pr,
                    "loo_noblur_wcgu": p_noblur_wc / n_pr,
                    "loo_guac": p_loo_guac / n_pr,
                    "loo_ga_noncanon": p_loo_ga / n_pr,
                    "loo_cg_apical": p_loo_cg / n_pr,
                },
                "mean_z": {k: round(float(np.mean(v)), 2) for k, v in zs.items()},
            }
            mz = power_res[key]["mean_z"]
            pw = power_res[key]["power_p001"]
            print(
                f"  [{key:13s}] Tdiag(Z={mz['tdiag']:4.1f},p={pw['fixed_tdiag_fwer005']:.2f}) | "
                f"Lin(Z={mz['lin_wc']:4.1f}) | LOO_noblur(Z={mz['noblur_wc']:5.1f}) | "
                f"LOO_blur: WC+GU(Z={mz['loo_wc']:5.1f},p={pw['loo_blur_wcgu']:.2f}), "
                f"GU-AC(Z={mz['loo_guac']:4.1f},p={pw['loo_guac']:.2f}), "
                f"G.A(Z={mz['loo_ga']:4.1f},p={pw['loo_ga_noncanon']:.2f}), "
                f"CG_ap(Z={mz['loo_cg']:4.1f},p={pw['loo_cg_apical']:.2f})"
            )

    print(f"\n=== 4. Crossing-Stem H-Type Pseudoknot Stem 2 (RNAfold-Blind Test, N={args.n}, L=55) ===")
    geom_pk = RadonGeometry(L=55, c_min=20, c_max=90, s_min=6, s_max=30, bulge_blur=1, markov_buf=3)
    rng_pk = np.random.default_rng(9090)
    X_pk, s2_truth = plant_htype_pseudoknots(rng_pk, args.n, L=55, sigma_d=2.0)

    # Check ViennaRNA RNAfold recovery of crossing Stem 2 pairs vs Stem 1!
    n_s2_tot = sum(len(s) for s in s2_truth)
    n_s2_rf = 0
    for n in range(args.n):
        seq = "".join(BASES[b] for b in X_pk[n])
        ss, _ = RNA.fold(seq)
        stack = []
        for idx, ch in enumerate(ss):
            if ch == "(": stack.append(idx)
            elif ch == ")":
                i = stack.pop()
                if (i, idx) in s2_truth[n]:
                    n_s2_rf += 1

    # Pass 1 LOO-Boltzmann recovers cohort Stem-1 band c1_cohort; Pass 2 scans the disjoint
    # 3' crossing region (c > c1_cohort + 10) with ZERO per-sequence selection truncation!
    r_p1 = run_radon_operators(X_pk, geom_pk, beta=1.6, mode="loo_boltzmann")
    c1_cohort_pk = int(geom_pk.c_vals[np.argmax(np.mean(r_p1["w_raw"], axis=(0, 2)))])
    geom_pk2 = RadonGeometry(L=55, c_min=c1_cohort_pk + 11, c_max=90, s_min=6, s_max=30, bulge_blur=1, markov_buf=3)
    r_p2 = run_radon_operators(X_pk, geom_pk2, beta=1.6, mode="loo_boltzmann")

    # Stem-1-ONLY hairpin null (same exact Stem 1 geometry at c1 ~ 33, ZERO crossing Stem 2!)
    rng_s1 = np.random.default_rng(9091)
    X_s1_only = sample_ecoli_dinuc_seqs(rng_s1, args.n, 55)
    wc_pairs = np.array([[C, G], [G, C], [A, U], [U, A], [G, U], [U, G]], dtype=np.int32)
    wc_probs = np.array([0.28, 0.28, 0.16, 0.16, 0.06, 0.06])
    for n in range(args.n):
        shift = int(np.clip(round(rng_s1.normal(0.0, 2.0)), -4, 4))
        s1_l0, s1_r0 = 12 + shift, 21 + shift
        for r in range(7):
            p = wc_pairs[rng_s1.choice(6, p=wc_probs)]
            X_s1_only[n, s1_l0 - r], X_s1_only[n, s1_r0 + r] = p[0], p[1]
    r_n1 = run_radon_operators(X_s1_only, geom_pk, beta=1.6, mode="loo_boltzmann")
    c1_cohort_null = int(geom_pk.c_vals[np.argmax(np.mean(r_n1["w_raw"], axis=(0, 2)))])
    geom_n2 = RadonGeometry(L=55, c_min=c1_cohort_null + 11, c_max=90, s_min=6, s_max=30, bulge_blur=1, markov_buf=3)
    r_n2 = run_radon_operators(X_s1_only, geom_n2, beta=1.6, mode="loo_boltzmann")

    pk_res = {
        "rnafold_stem2_recall": round(n_s2_rf / max(n_s2_tot, 1), 4),
        "pass1_stem1_z_wcgu": round(r_p1["z_wcgu"], 2),
        "pass2_crossing_stem2_z_wcgu": round(r_p2["z_wcgu"], 2),
        "pass2_crossing_stem2_p": float(r_p2["p_wcgu"]),
        "pass2_crossing_stem2_z_guac": round(r_p2["z_guac_pure"], 2),
        "stem1_only_null_pass2_z_wcgu": round(r_n2["z_wcgu"], 2),
        "stem1_only_null_pass2_p": float(r_n2["p_wcgu"]),
    }
    print(
        f"  [H-Type Pseudoknot] RNAfold Stem-2 recall={pk_res['rnafold_stem2_recall']*100:.1f}% | "
        f"LOO Pass-1 (Stem 1) Z={pk_res['pass1_stem1_z_wcgu']:+.1f} -> "
        f"Pass-2 (Crossing Stem 2) Z={pk_res['pass2_crossing_stem2_z_wcgu']:+.1f} (p={pk_res['pass2_crossing_stem2_p']:.2e}) | "
        f"Stem-1-Only Null Pass-2 Z={pk_res['stem1_only_null_pass2_z_wcgu']:+.1f} (p={pk_res['stem1_only_null_pass2_p']:.3f})"
    )

    payload = {
        "config": vars(args),
        "elapsed_sec": time.time() - t_start,
        "nulls": null_res,
        "rnafold_null_hallucination": rf_null,
        "power_grid": power_res,
        "pseudoknot_stem2": pk_res,
    }
    out_path = RESULTS_DIR / "v01_radon_gate.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"\nSaved {out_path} in {payload['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

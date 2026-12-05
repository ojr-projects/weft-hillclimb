#!/usr/bin/env python3
"""WEFT-Radon (Track 07) v0.3 Core Engine:
  1. Contiguous 3'-suffix poly-U tail mask (fixes P2 first-hit truncation from review 7e3b8822).
  2. Full separation-resolved s = 3..11 selection-free non-canonical + oriented-closure atlas
     (exact 4-way markov_buf = 3, bulge blur dc in {-1, 0, +1}, exact cohort delta-method IF).
  3. LOO-Radon x WEFT-Skeleton MSA-free, selection-free 3-body RNA triad engine:
     Uses ONLY outer stem rungs strictly >= markov_buf away from ALL 3 triad bases {i, j, k}
     to align anti-diagonal c_hat_n, then runs Chat 1's exact 4^3 Pythagorean CMI decomposition
     and pairwise-baselined WEFT-Secant Intersection-Union Test (calibrate_weft_secant_excess)
     read-only from workspaces/01_weft_skeleton/scripts/.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.stats import norm

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
SKELETON_SCRIPTS = REPO_ROOT / "workspaces" / "01_weft_skeleton" / "scripts"

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
if str(SKELETON_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKELETON_SCRIPTS))

from radon_v01_gate import (  # noqa: E402
    A, C, G, U, BASES,
    C_WC_INV, C_WC_GU_INV, C_GU_AC_PURE, C_GA_CU, C_CG_ORIENT, C_GC_AU,
    RadonGeometry,
    run_radon_operators,
    compute_lag1_polyu_control,
    _make_contrast,
)
from weft_skeleton import (  # noqa: E402
    count_triplet_table,
    permute_within_k_tables,
    pythagorean_decompose,
)
from weft_skeleton_v2 import (  # noqa: E402
    calibrate_weft_secant_excess,
    stratum_diagnostics,
)

# Directional / non-canonical single-cell & antisense-flipping contrasts (length 16)
C_GA_DIR = _make_contrast({(G, A): 1.0, (U, C): -1.0})     # 5'-G . A-3' vs RC 5'-U . C-3'
C_AG_DIR = _make_contrast({(A, G): 1.0, (C, U): -1.0})     # 5'-A . G-3' vs RC 5'-C . U-3'
C_UG_DIR = _make_contrast({(U, G): 1.0, (C, A): -1.0})     # 5'-U . G-3' vs RC 5'-C . A-3' (UNCG tetraloop!)
C_GU_DIR = _make_contrast({(G, U): 1.0, (A, C): -1.0})     # 5'-G . U-3' vs RC 5'-A . C-3'
C_AU_ORIENT = _make_contrast({(A, U): 1.0, (U, A): -1.0})  # 5'-A - U-3' vs 5'-U - A-3'
C_AA_UU = _make_contrast({(A, A): 1.0, (U, U): -1.0})      # 5'-A . A-3' vs RC 5'-U . U-3'
C_CC_GG = _make_contrast({(C, C): 1.0, (G, G): -1.0})      # 5'-C . C-3' vs RC 5'-G . G-3'
C_GA_CELL = _make_contrast({(G, A): 1.0})
C_UG_CELL = _make_contrast({(U, G): 1.0})
C_GU_CELL = _make_contrast({(G, U): 1.0})
C_AA_CELL = _make_contrast({(A, A): 1.0})
C_UU_CELL = _make_contrast({(U, U): 1.0})
C_CG_CELL = _make_contrast({(C, G): 1.0})
C_GC_CELL = _make_contrast({(G, C): 1.0})


def mask_polyu_3prime_suffix(
    X: np.ndarray,
    u_thresh: float = 0.45,
    min_keep_len: int = 20,
    max_gap: int = 1,
) -> Tuple[np.ndarray, int]:
    """Contiguous 3'-suffix poly-U tail mask (P2 upgrade from review 7e3b8822).

    Walks inward from the 3' end of the window while cohort U-fraction exceeds `u_thresh`
    (allowing at most `max_gap` single-base dip inside a U-tract if followed immediately by
    another U-tract base), so an isolated interior U-rich position NEVER clips the stem!
    Returns (X_trimmed, keep_len).
    """
    L = X.shape[1]
    u_frac = np.mean(X == U, axis=0)
    keep_len = L
    pos = L - 1
    in_tail = False
    gap_run = 0
    while pos >= min_keep_len:
        if u_frac[pos] > u_thresh:
            in_tail = True
            keep_len = pos
            gap_run = 0
            pos -= 1
        elif in_tail and gap_run < max_gap and (pos - 1) >= min_keep_len and u_frac[pos - 1] > u_thresh:
            gap_run += 1
            pos -= 1
        else:
            break
    return X[:, :keep_len], keep_len


def score_cohort_amari_contrast_pair(
    P_aln: np.ndarray,
    P_uni_if: np.ndarray,
    c_vec: np.ndarray,
) -> Tuple[float, float, float]:
    """Exact delta-method Z-score, 1-sided p-value, and point estimate for cohort Amari H_2 contrast."""
    N = P_aln.shape[0]

    def _centered_and_if(P: np.ndarray) -> Tuple[float, np.ndarray]:
        M = np.mean(P, axis=0).reshape(4, 4)
        r = M.sum(axis=1)
        c = M.sum(axis=0)
        T = max(float(M.sum()), 1e-12)
        R = M - np.outer(r, c) / T
        C4 = c_vec.reshape(4, 4)
        val = float(np.sum(C4 * R))
        g_row = (C4 @ c) / T
        g_col = (r @ C4) / T
        g_tot = float(r @ C4 @ c) / (T * T)
        grad = (C4 - g_row[:, None] - g_col[None, :] + g_tot).ravel()
        inf_n = (P - M.ravel()[None, :]) @ grad
        return val, inf_n

    v_a, if_a = _centered_and_if(P_aln)
    v_u, if_u = _centered_and_if(P_uni_if)
    val = v_a - v_u
    inf = if_a - if_u
    se = float(np.std(inf, ddof=1)) / np.sqrt(N)
    z = val / max(se, 1e-12)
    return float(z), float(norm.sf(z)), float(val)


def run_separation_atlas(
    X: np.ndarray,
    s_min: int = 3,
    s_max: int = 19,
    report_s: Tuple[int, ...] = (3, 4, 5, 6, 7, 8, 9, 10, 11),
    markov_buf: int = 3,
    bulge_blur: int = 1,
    max_stem_dist: int = 10,
    beta: float = 1.6,
    c_min: Optional[int] = None,
    c_max: Optional[int] = None,
) -> Dict:
    """Run full separation-resolved s = 3..11 selection-free LOO-Boltzmann Radon-Amari atlas."""
    N, L = X.shape
    c_lo = 10 if c_min is None else c_min
    c_hi = (2 * L - 10) if c_max is None else min(c_max, 2 * L - 6)
    geom = RadonGeometry(
        L=L,
        c_min=c_lo,
        c_max=c_hi,
        s_min=s_min,
        s_max=min(s_max, L - 4),
        bulge_blur=bulge_blur,
        markov_buf=markov_buf,
        max_stem_dist=max_stem_dist,
    )
    res = run_radon_operators(X, geom, beta=beta, mode="loo_boltzmann")
    w_raw = res["w_raw"]
    w_bar = np.mean(w_raw, axis=0, keepdims=True)
    pair_codes = X[:, geom.i_mat] * 4 + X[:, geom.j_mat]

    contrasts = {
        "wc_inv": C_WC_INV,
        "gu_vs_ac": C_GU_AC_PURE,
        "ga_vs_cu": C_GA_CU,
        "ga_dir_5to3": C_GA_DIR,
        "ug_dir_5to3": C_UG_DIR,
        "gu_dir_5to3": C_GU_DIR,
        "cg_orient": C_CG_ORIENT,
        "au_orient": C_AU_ORIENT,
        "aa_vs_uu": C_AA_UU,
        "ga_cell": C_GA_CELL,
        "ug_cell": C_UG_CELL,
        "gu_cell": C_GU_CELL,
        "aa_cell": C_AA_CELL,
        "uu_cell": C_UU_CELL,
    }

    by_s: Dict[str, Dict] = {}
    for s_val in report_s:
        if s_val not in geom.s_vals:
            continue
        si = int(np.flatnonzero(geom.s_vals == s_val)[0])
        if len(geom.active_c_per_s[si]) < 3:
            continue
        w_s = w_raw[:, :, si]
        wb_s = w_bar[:, :, si]
        pc_s = pair_codes[:, :, si]
        P_aln = np.zeros((N, 16), dtype=np.float64)
        P_uni_if = np.zeros((N, 16), dtype=np.float64)
        for b in range(16):
            ind = (pc_s == b)
            P_aln[:, b] = np.sum(w_s * ind, axis=1)
            I_bar = np.mean(ind, axis=0, keepdims=True)
            P_uni_if[:, b] = np.sum(wb_s * ind, axis=1) + np.sum((w_s - wb_s) * I_bar, axis=1)
        s_entry = {}
        for cname, cvec in contrasts.items():
            z, p, _ = score_cohort_amari_contrast_pair(P_aln, P_uni_if, cvec)
            s_entry[cname] = {"z": round(z, 2), "p": float(f"{p:.3e}")}
        by_s[f"s={s_val}"] = s_entry

    return {
        "N": int(N),
        "L": int(L),
        "markov_buf": int(markov_buf),
        "pooled": {
            "z_wc": round(res["z_wc"], 2),
            "p_wc": float(f"{res['p_wc']:.3e}"),
            "z_wcgu": round(res["z_wcgu"], 2),
            "z_guac_pure": round(res["z_guac_pure"], 2),
            "p_guac_pure": float(f"{res['p_guac_pure']:.3e}"),
            "z_ga_rung": round(res["z_ga_rung"], 2),
            "z_cg_apical": round(res["z_cg_apical"], 2),
        },
        "by_s": by_s,
        "lag1_polyu": compute_lag1_polyu_control(X),
    }


# =============================================================================
# 3. LOO-Radon x WEFT-Skeleton: Strictly Disjoint Outer-Stem Alignment -> 4^3 Triads
# =============================================================================

def align_center_loo_disjoint(
    X: np.ndarray,
    triad_offsets: Tuple[int, int, int],
    c_parity: int = 1,
    markov_buf: int = 3,
    bulge_blur: int = 1,
    max_stem_dist: int = 12,
    c_min: int = 14,
    c_max: Optional[int] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Align each sequence's hairpin center `c` strictly using ONLY outer stem rungs (i', j')
    that satisfy |i' - x| >= markov_buf AND |j' - x| >= markov_buf for ALL three triad
    positions x in {i(c), j(c), k(c)}!

    Coordinate convention for center `c` with parity `c_parity`:
      - If c_parity == 1 (odd c, even loop: tetraloop c = 2*m + 1):
          m = (c - 1) // 2 is the 5'-inner loop center:
          offset -2 -> m-2 (C5, closing pair 5', s=5 with +3)
          offset -1 -> m-1 (L1, tetraloop pos 1, s=3 with +2)
          offset  0 -> m   (L2, tetraloop pos 2, s=1 with +1)
          offset +1 -> m+1 (L3, tetraloop pos 3)
          offset +2 -> m+2 (L4, tetraloop pos 4)
          offset +3 -> m+3 (C3, closing pair 3')
          offset -3 -> m-3 (S5, 2nd stem rung 5', s=7 with +4)
          offset +4 -> m+4 (S3, 2nd stem rung 3')
      - If c_parity == 0 (even c, odd loop: triloop/pentaloop c = 2*m):
          m = c // 2 is the exact central loop base (offset 0):
          offset -2 -> m-2 (s=4 closing pair 5' with +2)
          offset -1 -> m-1 (L1, s=2 with +1)
          offset  0 -> m   (L2, center base)
          offset +1 -> m+1 (L3)
          offset +2 -> m+2 (s=4 closing pair 3')

    Returns:
      - X_triad: int32 array (N, 3) of base codes at (i(c_hat), j(c_hat), k(c_hat))
      - c_hat: int32 array (N,) of LOO-argmax centers
      - s_max_score: float64 array (N,) of LOO outer-stem alignment scores (strictly disjoint from triad!)
      - valid_mask: bool array (N,) indicating sequences where >= 1 candidate center had >= 4 helper rungs
    """
    N, L = X.shape
    c_hi = (2 * L - 14) if c_max is None else min(c_max, 2 * L - 8)
    c_cands = [c for c in range(c_min, c_hi + 1) if (c % 2) == c_parity]

    # Filter candidate centers where all 3 triad coordinates lie in [0, L-1]
    valid_cs = []
    triad_coords = []
    for c in c_cands:
        m = (c - c_parity) // 2
        coords = (m + triad_offsets[0], m + triad_offsets[1], m + triad_offsets[2])
        if all(0 <= x < L for x in coords):
            valid_cs.append(c)
            triad_coords.append(coords)

    K = len(valid_cs)
    if K == 0:
        raise ValueError("No valid candidate centers for given L and triad_offsets.")

    # Precompute outer-stem rung list & weights for each candidate center c
    scores = np.full((N, K), -1e9, dtype=np.float64)
    has_helpers = np.zeros(K, dtype=bool)

    for ki, (c, coords) in enumerate(zip(valid_cs, triad_coords)):
        x_min, x_max = min(coords), max(coords)
        # Collect all helper rungs (i', j') on anti-diagonals c' with |c' - c| <= bulge_blur
        # that are strictly >= markov_buf from ALL 3 triad coordinates AND within max_stem_dist
        # of the triad bounding box.
        helper_i = []
        helper_j = []
        helper_w = []
        for dc in range(-bulge_blur, bulge_blur + 1):
            c2 = c + dc
            w_dc = 1.0 if dc == 0 else 0.35
            for s2 in range(4, min(28, L - 2)):
                if (c2 - s2) % 2 != 0:
                    continue
                i2 = (c2 - s2) // 2
                j2 = (c2 + s2) // 2
                if not (0 <= i2 < j2 < L):
                    continue
                # Strictly >= markov_buf from EVERY triad coordinate!
                if any(abs(i2 - x) < markov_buf or abs(j2 - x) < markov_buf for x in coords):
                    continue
                # Local stem window (must flank the triad within max_stem_dist)
                if (x_min - i2) > max_stem_dist or (j2 - x_max) > max_stem_dist:
                    continue
                # Must be an actual stem rung bracketing the loop (i2 < x_min and j2 > x_max)
                if not (i2 < x_min and j2 > x_max):
                    continue
                helper_i.append(i2)
                helper_j.append(j2)
                helper_w.append(w_dc)

        if len(helper_i) < 4:
            continue
        has_helpers[ki] = True
        hi = np.array(helper_i, dtype=np.int32)
        hj = np.array(helper_j, dtype=np.int32)
        hw = np.array(helper_w, dtype=np.float64)
        hw /= np.sqrt(np.sum(hw * hw))  # uniform null variance across all candidate centers c!

        pc = X[:, hi] * 4 + X[:, hj]  # (N, H)
        scores[:, ki] = C_WC_INV[pc] @ hw

    if not np.any(has_helpers):
        raise ValueError("No candidate centers had >= 4 disjoint outer-stem helper rungs.")

    # Pick LOO-argmax center per sequence (strictly disjoint from the 3 triad bases!)
    best_k = np.argmax(scores, axis=1)
    s_max_score = scores[np.arange(N), best_k]
    c_hat = np.array([valid_cs[k] for k in best_k], dtype=np.int32)
    valid_mask = s_max_score > -1e8

    coords_arr = np.array(triad_coords, dtype=np.int32)  # (K, 3)
    chosen_coords = coords_arr[best_k]  # (N, 3)
    row_idx = np.arange(N)[:, None]
    X_triad = X[row_idx, chosen_coords]  # (N, 3)
    return X_triad, c_hat, s_max_score, valid_mask


def analyze_loo_triad(
    X: np.ndarray,
    triad_name: str,
    triad_offsets: Tuple[int, int, int],
    c_parity: int = 1,
    markov_buf: int = 3,
    bulge_blur: int = 1,
    max_stem_dist: int = 12,
    c_min: int = 14,
    c_max: Optional[int] = None,
    min_outer_score: Optional[float] = None,
    n_perm: int = 400,
    n_boot_secant: int = 200,
    seed: int = 202607,
) -> Dict:
    """Run selection-free LOO-Radon alignment + Chat 1's exact 4^3 Pythagorean CMI +
    WEFT-Secant Excess IUT on a single stem+loop triad."""
    rng = np.random.default_rng(seed)
    X_triad, c_hat, s_max, valid_mask = align_center_loo_disjoint(
        X=X,
        triad_offsets=triad_offsets,
        c_parity=c_parity,
        markov_buf=markov_buf,
        bulge_blur=bulge_blur,
        max_stem_dist=max_stem_dist,
        c_min=c_min,
        c_max=c_max,
    )
    keep = valid_mask.copy()
    if min_outer_score is not None:
        # Filtering on outer-stem score is 100% selection-free because s_max is strictly disjoint!
        keep &= (s_max >= min_outer_score)

    Xt = X_triad[keep]
    n_used = int(Xt.shape[0])
    if n_used < 50:
        return {"name": triad_name, "n_used": n_used, "status": "too_few_seqs"}

    tab = count_triplet_table(Xt[:, 0], Xt[:, 1], Xt[:, 2])
    dec = pythagorean_decompose(tab, tol=1e-15, max_iter=2000, exact_facial_lp=True)
    diag = stratum_diagnostics(tab)

    # Exact within-k permutation for I(i;j|k)
    perm_tabs = permute_within_k_tables(tab, n_perm=n_perm, rng=rng)
    perm_dec = pythagorean_decompose(perm_tabs, tol=1e-11, max_iter=400, exact_facial_lp=False)
    p_cmi = float((1 + np.sum(perm_dec["cmi"] >= float(dec["cmi"]) - 1e-15)) / (n_perm + 1))

    # Exact WEFT-Secant Excess IUT (p_d3_pair, p_secant_mix2, p_iut, Delta_secant)
    sec = calibrate_weft_secant_excess(
        tab,
        rank=2,
        n_boot=n_boot_secant,
        n_restarts_obs=24,
        n_restarts_boot=8,
        rng=rng,
    )

    # Top enriched 3-base motifs relative to Q_pair (true 3-body excess!)
    p_obs = tab / tab.sum()
    q_pair = np.asarray(dec["q_pair"], dtype=np.float64)
    excess_counts = tab - q_pair * tab.sum()
    flat_order = np.argsort(excess_counts.ravel())[::-1]
    top_motifs = []
    for idx in flat_order[:6]:
        a, b, c = idx // 16, (idx % 16) // 4, idx % 4
        obs_c = int(tab[a, b, c])
        exp_c = float(q_pair[a, b, c] * tab.sum())
        if obs_c > 0:
            top_motifs.append({
                "motif": f"{BASES[a]}{BASES[b]}{BASES[c]}",
                "obs": obs_c,
                "exp_qpair": round(exp_c, 2),
                "excess": round(obs_c - exp_c, 2),
            })

    g2_cmi = float(2.0 * n_used * dec["cmi"])
    g2_delta2 = float(2.0 * n_used * dec["delta2"])
    g2_d3 = float(2.0 * n_used * dec["d3"])

    return {
        "name": triad_name,
        "offsets": list(triad_offsets),
        "c_parity": int(c_parity),
        "markov_buf": int(markov_buf),
        "n_used": n_used,
        "c_hat_iqr": [int(np.percentile(c_hat[keep], 25)), int(np.percentile(c_hat[keep], 75))],
        "cmi_nats": round(float(dec["cmi"]), 5),
        "delta2_nats": round(float(dec["delta2"]), 5),
        "d3_nats": round(float(dec["d3"]), 5),
        "g2_cmi": round(g2_cmi, 2),
        "g2_delta2": round(g2_delta2, 2),
        "g2_d3": round(g2_d3, 2),
        "p_cmi_perm": round(p_cmi, 4),
        "p_d3_pair": round(float(sec["p_d3_pair"]), 4),
        "p_secant_mix2": round(float(sec["p_secant_mix2"]), 4),
        "p_iut": round(float(sec["p_iut"]), 4),
        "delta_secant": round(float(sec["delta_secant"]), 5),
        "ntf_kl_p": round(float(sec["ntf_kl_p"]), 5),
        "ntf_kl_qpair": round(float(sec["ntf_kl_qpair"]), 5),
        "secant_verdict": sec["verdict"],
        "eff_stratum_n": diag["eff_stratum_n"],
        "top_d3_motifs": top_motifs,
    }

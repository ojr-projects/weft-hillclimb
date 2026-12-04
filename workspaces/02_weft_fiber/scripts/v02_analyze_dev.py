#!/usr/bin/env python3
"""v02_analyze_dev.py — Track 02 (WEFT-Fiber) v0.2 Real-Data DEV Analysis on PRJNA1203351
Targeted DAF-seq (NAPA, WASF1, C1, C2).

Enforces vault_guard.assert_dev_only() as the first line on every run and locus loaded.

Experiments:
  Exp 1: Real Untreated Negative Control (SRR33130903, GM12878 NAPA Untreated)
  Exp 2: Real 16x Experimental Enzyme-Titration Stress-Test (0.25 uM vs 4 uM SsDddA
         on identical GM12878 NAPA & WASF1 chromatin):
         - 2A: Real 50/50 pooled mixture Oracle-Fail (unstratified vs quantile S=8 vs
               WEFT-Fiber leave-triplet-out fixed-width strand x B=20 stratification)
         - 2B: Real 0.25 uM vs 4 uM dd null control (naive Delta P(111) vs margin-invariant dd)
  Exp 3: Real Multi-kb 3-Way Co-Accessibility Scan across all 4 DEV loci (NAPA, WASF1, C1, C2)
         separating Local (<300 bp), Medium (300-999 bp), and Long-Range (>=1000 bp),
         with strict leave-triplet-out stratification, independent CT vs GA strand replication,
         5-fold CV held-out Delta LL_3 above pairwise Potts, WEFT-Skeleton 5-regime split,
         and local ENCODE TF ChIP-seq annotation.
  Exp 4: Real Cell-Type Margin-Invariant dd (GM12878 vs K562) across all 4 DEV loci
         (2-way Delta theta_ij and 3-way Delta theta_ijk, with CT vs GA strand consistency).

Writes all metrics verbatim to workspaces/02_weft_fiber/results/v02_dev_results.json.
"""

from __future__ import annotations

import gzip
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.stats import norm

from vault_guard import assert_dev_only
from weft_fiber_core import (
    bitplane_scan_triplets,
    compute_flank_strata,
    exact_2x2x2_fisher,
    exact_dd_2x2,
    exact_dd_2x2x2,
    exact_stratified_2x2x2_fisher,
    extract_stratified_table_from_scan,
    ipf_no3way_single,
    pack_stratified_bitplanes,
    pythagorean_cmi_2x2x2,
    stratified_tables_from_binary,
    table_2x2x2_from_binary,
    triplet_index_list,
)

REPO_ROOT = Path(__file__).resolve().parents[3]
EXT_DIR = REPO_ROOT / "scratch" / "02_weft_fiber" / "extracted"
LOCI_META_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dev_loci_coords.json"
OUT_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dev_results.json"
CHIP_DIR = Path("/home/oliver/data/chip/_downloads")


# ---------------------------------------------------------------------------
# Data Loading, Complete-Span Core Filtering & 100 bp Binning
# ---------------------------------------------------------------------------

def load_dev_fiber_matrix(
    run_acc: str,
    locus: str,
    bin_bp: int = 100,
    min_k: int = 2,
    min_frac: float = 0.10,
    min_mutable_med: int = 8,
    require_strand_purity: bool = True,
    core_bounds: Optional[Tuple[int, int]] = None,
) -> Dict[str, object]:
    """Load extracted 25 bp .npz for a DEV (run, locus), select full-span fibers,
    aggregate to bin_bp windows, and return binary accessibility matrix Z + raw counts.
    """
    # FIRST-LINE VAULT GUARD!
    assert_dev_only(run_accession=run_acc, locus=locus)

    npz_path = EXT_DIR / f"{run_acc}__{locus}.npz"
    if not npz_path.exists():
        raise FileNotFoundError(f"Missing extracted DEV npz: {npz_path}")

    d = np.load(npz_path)
    bin25_k = d["bin25_k"]
    bin25_n = d["bin25_n"]
    strand = d["strand"]
    r_start = d["read_start"]
    r_end = d["read_end"]
    ct_rate = d["ct_rate"]
    ga_rate = d["ga_rate"]
    src_bin_bp = int(d["bin_bp"])
    ref_len = int(d["ref_len"])
    assert bin_bp % src_bin_bp == 0
    group = bin_bp // src_bin_bp

    N_raw = int(strand.size)
    if N_raw == 0:
        raise RuntimeError(f"Zero reads in {npz_path}")

    # Strand purity filter (on treated runs, dominant deam rate > opposite rate)
    if require_strand_purity:
        pure = np.where(strand == 0, ct_rate > ga_rate, ga_rate > ct_rate)
    else:
        pure = np.ones(N_raw, dtype=bool)

    rs_p = r_start[pure]
    re_p = r_end[pure]
    if rs_p.size < 50:
        raise RuntimeError(f"Too few strand-pure reads ({rs_p.size}) in {run_acc}__{locus}")

    # Determine core full-span interval (aligned to bin_bp boundaries) if not supplied
    if core_bounds is None:
        p15 = int(np.quantile(rs_p, 0.15))
        p85 = int(np.quantile(re_p, 0.85))
        core_lo = ((p15 + bin_bp - 1) // bin_bp) * bin_bp
        core_hi = (p85 // bin_bp) * bin_bp
        if core_hi - core_lo < 500:
            # Fallback to 25th..75th percentile
            p25 = int(np.quantile(rs_p, 0.25))
            p75 = int(np.quantile(re_p, 0.75))
            core_lo = ((p25 + bin_bp - 1) // bin_bp) * bin_bp
            core_hi = (p75 // bin_bp) * bin_bp
    else:
        core_lo, core_hi = core_bounds

    keep = pure & (r_start <= core_lo) & (r_end >= core_hi)
    idx_keep = np.flatnonzero(keep)
    N_keep = int(idx_keep.size)

    # Aggregate 25 bp bins into bin_bp bins strictly inside [core_lo, core_hi)
    b25_lo = core_lo // src_bin_bp
    b25_hi = core_hi // src_bin_bp
    n_bins = (b25_hi - b25_lo) // group
    b25_hi = b25_lo + n_bins * group

    k_sub = bin25_k[idx_keep, b25_lo:b25_hi].reshape(N_keep, n_bins, group).sum(axis=2, dtype=np.int32)
    n_sub = bin25_n[idx_keep, b25_lo:b25_hi].reshape(N_keep, n_bins, group).sum(axis=2, dtype=np.int32)

    # Bin genomic offsets (center in locus ref coords)
    bin_starts = np.arange(n_bins, dtype=np.int32) * bin_bp + core_lo
    bin_centers = bin_starts + (bin_bp // 2)

    # Filter bins with sufficient mutable bases on BOTH strands (when both present)
    st_keep = strand[idx_keep]
    ct_m = st_keep == 0
    ga_m = st_keep == 1
    good_bin = np.ones(n_bins, dtype=bool)
    if np.any(ct_m):
        good_bin &= np.median(n_sub[ct_m], axis=0) >= min_mutable_med
    if np.any(ga_m):
        good_bin &= np.median(n_sub[ga_m], axis=0) >= min_mutable_med

    # Binary accessibility call
    frac = np.divide(k_sub, np.maximum(n_sub, 1))
    Z_all = ((k_sub >= min_k) & (frac >= min_frac)).astype(np.uint8)

    return {
        "run": run_acc,
        "locus": locus,
        "N_raw": N_raw,
        "N_keep": N_keep,
        "n_CT": int(ct_m.sum()),
        "n_GA": int(ga_m.sum()),
        "core_lo": int(core_lo),
        "core_hi": int(core_hi),
        "bin_bp": int(bin_bp),
        "Z_full": Z_all,
        "k_full": k_sub,
        "n_full": n_sub,
        "good_bin": good_bin,
        "bin_starts_full": bin_starts,
        "bin_centers_full": bin_centers,
        "strand": st_keep,
        "ref_len": ref_len,
    }


def make_joint_strata(
    flank_rates: np.ndarray,
    strand: np.ndarray,
    n_bins: int = 20,
    method: str = "fixed_width",
) -> Tuple[np.ndarray, int]:
    """Build joint (strand x flank_rate_bin) compacted strata."""
    st_rate, k_rate = compute_flank_strata(flank_rates, n_strata=n_bins, method=method)
    raw = strand.astype(np.int32) * k_rate + st_rate
    _, compact = np.unique(raw, return_inverse=True)
    compact = compact.astype(np.int32)
    return compact, int(compact.max()) + 1


def compute_lpo_flank_rates(
    k_full: np.ndarray,
    n_full: np.ndarray,
    bin_centers: np.ndarray,
    pos_i: int,
    pos_j: int,
    excl_bp: int = 300,
) -> np.ndarray:
    """Strictly external leave-pair-out per-fiber deamination rate, excluding
    all bins within +/- excl_bp of either of the 2 tested bin centers.
    """
    keep_b = (np.abs(bin_centers - pos_i) > excl_bp) & (np.abs(bin_centers - pos_j) > excl_bp)
    if not np.any(keep_b):
        keep_b = (bin_centers != pos_i) & (bin_centers != pos_j)
    tot_k = k_full[:, keep_b].sum(axis=1, dtype=np.float64)
    tot_n = np.maximum(n_full[:, keep_b].sum(axis=1, dtype=np.float64), 1.0)
    return tot_k / tot_n


def compute_lto_flank_rates(
    k_full: np.ndarray,
    n_full: np.ndarray,
    bin_centers: np.ndarray,
    pos_i: int,
    pos_j: int,
    pos_k: int,
    excl_bp: int = 300,
) -> np.ndarray:
    """Strictly external leave-triplet-out per-fiber deamination rate, excluding
    all bins within +/- excl_bp of any of the 3 tested bin centers.
    """
    keep_b = (
        (np.abs(bin_centers - pos_i) > excl_bp)
        & (np.abs(bin_centers - pos_j) > excl_bp)
        & (np.abs(bin_centers - pos_k) > excl_bp)
    )
    if not np.any(keep_b):
        # Fallback: exclude only exact 3 bins
        keep_b = (bin_centers != pos_i) & (bin_centers != pos_j) & (bin_centers != pos_k)
    tot_k = k_full[:, keep_b].sum(axis=1, dtype=np.float64)
    tot_n = np.maximum(n_full[:, keep_b].sum(axis=1, dtype=np.float64), 1.0)
    return tot_k / tot_n


# ---------------------------------------------------------------------------
# 5-Fold Cross-Validated Held-Out Log-Likelihood Gain Delta LL_3 (Rule 9)
# ---------------------------------------------------------------------------

def cv_delta_ll3_stratified(
    zi: np.ndarray,
    zj: np.ndarray,
    zk: np.ndarray,
    strata: np.ndarray,
    n_strata: int,
    n_folds: int = 5,
    seed: int = 20261204,
) -> Dict[str, float]:
    """Compute exact 5-fold out-of-fold log-likelihood gain Delta LL_3 (nats total
    and bits/fiber) of the full stratified 2^3 model over the stratified no-3-way
    pairwise Potts model (with tiny Laplace smoothing 0.5 on training counts only
    so OOF log-prob is always finite).
    """
    N = zi.size
    rng = np.random.default_rng(seed)
    perm = rng.permutation(N)
    folds = np.array_split(perm, n_folds)

    ll_full_tot = 0.0
    ll_no3_tot = 0.0
    n_eval = 0

    for f_idx in range(n_folds):
        te = folds[f_idx]
        tr_mask = np.ones(N, dtype=bool)
        tr_mask[te] = False
        tr = np.flatnonzero(tr_mask)

        tabs_tr = stratified_tables_from_binary(zi[tr], zj[tr], zk[tr], strata[tr], n_strata)
        tabs_te = stratified_tables_from_binary(zi[te], zj[te], zk[te], strata[te], n_strata)

        for s in range(n_strata):
            if tabs_te[s].sum() == 0:
                continue
            # Regularize training table slightly (+0.5 per cell) for both models identically
            c_tr = tabs_tr[s].astype(np.float64) + 0.5
            p_full = c_tr / c_tr.sum()
            m_no3, _, _ = ipf_no3way_single(c_tr)
            p_no3 = m_no3 / m_no3.sum()

            c_te = tabs_te[s].astype(np.float64)
            ll_full_tot += float(np.sum(c_te * np.log(np.maximum(p_full, 1e-15))))
            ll_no3_tot += float(np.sum(c_te * np.log(np.maximum(p_no3, 1e-15))))
            n_eval += int(tabs_te[s].sum())

    dll_nats = ll_full_tot - ll_no3_tot
    dll_bits_per_fiber = (dll_nats / math.log(2.0)) / max(1, n_eval)
    return {
        "oof_delta_ll_nats": round(dll_nats, 3),
        "oof_delta_ll_bits_per_fiber": round(dll_bits_per_fiber, 6),
        "n_eval": n_eval,
    }


# ---------------------------------------------------------------------------
# ENCODE TF ChIP-seq Overlap Annotator (Local /home/oliver/data/chip/_downloads/)
# ---------------------------------------------------------------------------

def load_chip_overlaps_for_loci(loci_meta: Dict[str, dict]) -> Dict[str, List[Tuple[int, int, str]]]:
    """Load all local ENCODE TF ChIP-seq peaks overlapping the 4 DEV locus windows."""
    overlaps: Dict[str, List[Tuple[int, int, str]]] = {loc: [] for loc in loci_meta}
    if not CHIP_DIR.exists():
        return overlaps

    # Map chrom -> list of (locus, ref_start, ref_end)
    by_chrom: Dict[str, List[Tuple[str, int, int]]] = {}
    for loc, info in loci_meta.items():
        by_chrom.setdefault(info["chrom"], []).append((loc, info["ref_start"], info["ref_end"]))

    for bed_gz in sorted(CHIP_DIR.glob("*.bed.gz")):
        tf_name = bed_gz.name.split("_", 1)[0]
        try:
            with gzip.open(bed_gz, "rt") as fin:
                for line in fin:
                    parts = line.split("\t")
                    if len(parts) < 3:
                        continue
                    ch = parts[0]
                    if ch not in by_chrom:
                        continue
                    s, e = int(parts[1]), int(parts[2])
                    for loc, r0, r1 in by_chrom[ch]:
                        if e >= r0 and s <= r1:
                            overlaps[loc].append((s - r0, e - r0, tf_name))
        except Exception:
            continue
    return overlaps


def annotate_bin_tfs(
    locus_peaks: List[Tuple[int, int, str]], bin_center: int, half_w: int = 100
) -> List[str]:
    lo, hi = bin_center - half_w, bin_center + half_w
    tfs = sorted({tf for s, e, tf in locus_peaks if e >= lo and s <= hi})
    return tfs


# ---------------------------------------------------------------------------
# Core Locus Triplet Scan (with Distance Regimes + LTO Exact Verification)
# ---------------------------------------------------------------------------

def scan_locus_triplets(
    data: Dict[str, object],
    strat_mode: str = "fixed_width_lto",  # "unstrat", "quantile_S8", "fixed_width_lto"
    n_bins_fw: int = 20,
    min_occ: float = 0.02,
    max_occ: float = 0.98,
    alpha_fwer: float = 0.05,
    z_screen: float = 2.6,
    max_exact_checks: int = 250,
    loci_peaks: Optional[List[Tuple[int, int, str]]] = None,
    do_cv_and_strand: bool = True,
) -> Dict[str, object]:
    """Scan all informative bins on a locus across 3 physical spacing regimes:
       - local (<300 bp)
       - medium (300..999 bp)
       - long_range (>=1000 bp)
    """
    Z_full: np.ndarray = data["Z_full"]  # type: ignore
    k_full: np.ndarray = data["k_full"]  # type: ignore
    n_full: np.ndarray = data["n_full"]  # type: ignore
    good_bin: np.ndarray = data["good_bin"]  # type: ignore
    centers_full: np.ndarray = data["bin_centers_full"]  # type: ignore
    strand: np.ndarray = data["strand"]  # type: ignore
    N = int(Z_full.shape[0])

    occ = Z_full.mean(axis=0)
    keep_b = good_bin & (occ >= min_occ) & (occ <= max_occ)
    idx_b = np.flatnonzero(keep_b)
    M = int(idx_b.size)
    if M < 3:
        return {"M_informative": M, "N": N, "note": "Fewer than 3 informative bins"}

    Z = Z_full[:, idx_b]
    centers = centers_full[idx_b]
    triplets = triplet_index_list(M)
    n_triplets = int(triplets.shape[0])

    # Distance regime of each triplet: min adjacent spacing min(x_j - x_i, x_k - x_j)
    xi = centers[triplets[:, 0]]
    xj = centers[triplets[:, 1]]
    xk = centers[triplets[:, 2]]
    min_sep = np.minimum(xj - xi, xk - xj)
    regime_masks = {
        "local_lt300": min_sep < 300,
        "medium_300_999": (min_sep >= 300) & (min_sep < 1000),
        "long_ge1000": min_sep >= 1000,
    }

    # Pre-screen stratification (global whole-core rate)
    global_rate = k_full.sum(axis=1, dtype=np.float64) / np.maximum(n_full.sum(axis=1, dtype=np.float64), 1.0)
    if strat_mode == "unstrat":
        st_pre = np.zeros(N, dtype=np.int32)
        k_pre = 1
    elif strat_mode == "quantile_S8":
        st_pre, k_pre = make_joint_strata(global_rate, strand, n_bins=8, method="quantile")
    else:
        st_pre, k_pre = make_joint_strata(global_rate, strand, n_bins=n_bins_fw, method="fixed_width")

    t0 = time.perf_counter()
    bp, sN, woff = pack_stratified_bitplanes(Z, strata=st_pre, n_strata=k_pre)
    scan = bitplane_scan_triplets(bp, S=k_pre, M=M, stratum_N=sN, word_offsets=woff, return_counts=True)
    scan_ms = (time.perf_counter() - t0) * 1e3
    z_arr = scan["z"]

    regime_summaries: Dict[str, object] = {}
    for rname, rmask in regime_masks.items():
        r_idx = np.flatnonzero(rmask)
        n_r = int(r_idx.size)
        if n_r == 0:
            regime_summaries[rname] = {"n_triplets": 0, "n_sig_pos": 0, "n_sig_neg": 0, "top_hits": []}
            continue

        alpha_bonf = alpha_fwer / n_r
        z_r = z_arr[r_idx]
        # Candidate indices in this regime: |Z| >= z_screen, capped at top max_exact_checks by |Z|
        over = np.flatnonzero(np.abs(z_r) >= z_screen)
        if over.size == 0:
            # Always check top 5 by |Z| so min_p is grounded
            top_local = np.argsort(np.abs(z_r))[::-1][: min(5, n_r)]
        else:
            order = over[np.argsort(np.abs(z_r[over]))[::-1]]
            top_local = order[:max_exact_checks]

        sig_pos_hits = []
        sig_neg_hits = []
        checked_rows = []

        for loc_i in top_local:
            tidx = int(r_idx[loc_i])
            i, j, k = int(triplets[tidx, 0]), int(triplets[tidx, 1]), int(triplets[tidx, 2])
            ci, cj, ck = int(centers[i]), int(centers[j]), int(centers[k])

            if strat_mode == "unstrat":
                tab = table_2x2x2_from_binary(Z[:, i], Z[:, j], Z[:, k])
                res = exact_2x2x2_fisher(tab, compute_cmle=True)
                st_use, k_use, tabs_use = np.zeros(N, dtype=np.int32), 1, tab[None, :]
            elif strat_mode == "quantile_S8":
                fl_rate = compute_lto_flank_rates(k_full, n_full, centers_full, ci, cj, ck, excl_bp=300)
                st_use, k_use = make_joint_strata(fl_rate, strand, n_bins=8, method="quantile")
                tabs_use = stratified_tables_from_binary(Z[:, i], Z[:, j], Z[:, k], st_use, k_use)
                res = exact_stratified_2x2x2_fisher(tabs_use, compute_cmle=True)
            else:
                fl_rate = compute_lto_flank_rates(k_full, n_full, centers_full, ci, cj, ck, excl_bp=300)
                st_use, k_use = make_joint_strata(fl_rate, strand, n_bins=n_bins_fw, method="fixed_width")
                tabs_use = stratified_tables_from_binary(Z[:, i], Z[:, j], Z[:, k], st_use, k_use)
                res = exact_stratified_2x2x2_fisher(tabs_use, compute_cmle=True)

            # Strict two-sided FWER <= alpha_fwer control (splitting sign by theta_cmle)
            is_sig_pos = (res.p_two <= alpha_bonf) and (res.theta_cmle > 0.0)
            is_sig_neg = (res.p_two <= alpha_bonf) and (res.theta_cmle < 0.0)

            row: Dict[str, object] = {
                "bins": [i, j, k],
                "centers_bp": [ci, cj, ck],
                "min_sep_bp": int(min(cj - ci, ck - cj)),
                "span_bp": int(ck - ci),
                "marginals": [round(float(Z[:, i].mean()), 3), round(float(Z[:, j].mean()), 3), round(float(Z[:, k].mean()), 3)],
                "z_prescreen": round(float(z_arr[tidx]), 3),
                "z_exact_lto": round(float(res.z_exact), 3),
                "theta_cmle": round(float(res.theta_cmle), 4) if math.isfinite(res.theta_cmle) else str(res.theta_cmle),
                "p_pos": float(res.p_pos),
                "p_neg": float(res.p_neg),
                "p_two": float(res.p_two),
                "t_obs_n111": int(res.t_obs),
                "mu0_n111": round(float(res.mu0), 2),
                "sig_pos": bool(is_sig_pos),
                "sig_neg": bool(is_sig_neg),
            }

            if do_cv_and_strand and (is_sig_pos or is_sig_neg or len(checked_rows) < 5):
                # Independent CT vs GA strand replication
                ct_m = strand == 0
                ga_m = strand == 1
                fl_rate = compute_lto_flank_rates(k_full, n_full, centers_full, ci, cj, ck, excl_bp=300)
                if np.any(ct_m):
                    st_ct, k_ct = compute_flank_strata(fl_rate[ct_m], n_strata=n_bins_fw, method="fixed_width")
                    r_ct = exact_stratified_2x2x2_fisher(
                        stratified_tables_from_binary(Z[ct_m, i], Z[ct_m, j], Z[ct_m, k], st_ct, k_ct)
                    )
                    row["CT_only"] = {
                        "theta": round(float(r_ct.theta_cmle), 4) if math.isfinite(r_ct.theta_cmle) else str(r_ct.theta_cmle),
                        "z": round(float(r_ct.z_exact), 2),
                        "p_two": float(r_ct.p_two),
                    }
                if np.any(ga_m):
                    st_ga, k_ga = compute_flank_strata(fl_rate[ga_m], n_strata=n_bins_fw, method="fixed_width")
                    r_ga = exact_stratified_2x2x2_fisher(
                        stratified_tables_from_binary(Z[ga_m, i], Z[ga_m, j], Z[ga_m, k], st_ga, k_ga)
                    )
                    row["GA_only"] = {
                        "theta": round(float(r_ga.theta_cmle), 4) if math.isfinite(r_ga.theta_cmle) else str(r_ga.theta_cmle),
                        "z": round(float(r_ga.z_exact), 2),
                        "p_two": float(r_ga.p_two),
                    }
                if "CT_only" in row and "GA_only" in row:
                    zc = row["CT_only"]["z"]  # type: ignore
                    zg = row["GA_only"]["z"]  # type: ignore
                    pc = row["CT_only"]["p_two"]  # type: ignore
                    pg = row["GA_only"]["p_two"]  # type: ignore
                    row["strand_replicated"] = bool((zc * zg > 0) and (pc < 0.05) and (pg < 0.05))

                # 5-fold CV held-out Delta LL_3 (Rule 9)
                row["cv_delta_ll3"] = cv_delta_ll3_stratified(Z[:, i], Z[:, j], Z[:, k], st_use, k_use)

                # WEFT-Skeleton Pythagorean 5-regime on largest stratum
                dom_s = int(np.argmax(tabs_use.sum(axis=1)))
                pyth = pythagorean_cmi_2x2x2(tabs_use[dom_s], alpha_edge=0.01)
                row["skeleton_regime_dom_stratum"] = pyth["regime"]

                # ENCODE TF ChIP-seq annotation
                if loci_peaks is not None:
                    row["tfs_at_bins"] = [
                        annotate_bin_tfs(loci_peaks, ci),
                        annotate_bin_tfs(loci_peaks, cj),
                        annotate_bin_tfs(loci_peaks, ck),
                    ]

            checked_rows.append(row)
            if is_sig_pos:
                sig_pos_hits.append(row)
            if is_sig_neg:
                sig_neg_hits.append(row)

        sig_pos_hits.sort(key=lambda r: r["p_pos"])  # type: ignore
        sig_neg_hits.sort(key=lambda r: r["p_neg"])  # type: ignore
        checked_rows.sort(key=lambda r: r["p_two"])  # type: ignore

        n_strand_rep_pos = sum(1 for h in sig_pos_hits if h.get("strand_replicated"))
        n_strand_rep_neg = sum(1 for h in sig_neg_hits if h.get("strand_replicated"))
        n_cv_pos_hits = sum(
            1 for h in sig_pos_hits if h.get("cv_delta_ll3", {}).get("oof_delta_ll_nats", -1.0) > 0.0
        )

        regime_summaries[rname] = {
            "n_triplets": n_r,
            "alpha_bonf": alpha_bonf,
            "n_prescreen_checked": int(top_local.size),
            "n_prescreen_z_ge_thresh": int(over.size),
            "n_sig_pos": len(sig_pos_hits),
            "n_sig_neg": len(sig_neg_hits),
            "n_sig_pos_strand_replicated": n_strand_rep_pos,
            "n_sig_neg_strand_replicated": n_strand_rep_neg,
            "n_sig_pos_oof_dll_positive": n_cv_pos_hits,
            "min_p_two": float(checked_rows[0]["p_two"]) if checked_rows else 1.0,
            "top_pos_hits": sig_pos_hits[:8],
            "top_neg_hits": sig_neg_hits[:5],
            "top_overall": checked_rows[:5],
        }

    return {
        "N": N,
        "n_CT": data["n_CT"],
        "n_GA": data["n_GA"],
        "core_lo": data["core_lo"],
        "core_hi": data["core_hi"],
        "M_informative": M,
        "n_triplets_total": n_triplets,
        "strat_mode": strat_mode,
        "prescreen_scan_ms": round(scan_ms, 2),
        "regimes": regime_summaries,
    }


# ---------------------------------------------------------------------------
# Exp 2: Real-Fiber Enzyme-Heterogeneity Stress-Test & Natural Split dd Null
# ---------------------------------------------------------------------------

def run_exp2_real_enzyme_stress_test(seed: int = 20261204) -> Dict[str, object]:
    """Stress-test real enzyme-rate heterogeneity directly on real DEV fibers:
      2A: Real Bimodal Enzyme-Failure Mixture (50% real NAPA Untreated SRR33130903 +
          50% real NAPA Treated SRR34300034) -> Oracle-Fail Unstratified & Equal-Quantile S=8
          vs WEFT-Fiber Fixed-Width (strand x B=20) LTO stratification!
      2B: Real Natural Within-Run Enzyme Heterogeneity (Unstratified vs Fixed-Width LTO
          across GM12878 NAPA, WASF1, C1, C2).
      2C: Real Enzyme-Rate Split dd Null Control (same GM12878 chromatin split by
          lower vs upper half of external fiber deamination rate -> Oracle-Fail naive
          Delta P(111) vs WEFT-Fiber margin-invariant exact 2x2^3 dd!).
    """
    assert_dev_only(run_accession="SRR33130903", locus="NAPA")
    assert_dev_only(run_accession="SRR34300034", locus="NAPA")

    d_unt0 = load_dev_fiber_matrix("SRR33130903", "NAPA", require_strand_purity=False)
    d_trt0 = load_dev_fiber_matrix("SRR34300034", "NAPA", require_strand_purity=True)
    c_lo = max(int(d_unt0["core_lo"]), int(d_trt0["core_lo"]))
    c_hi = min(int(d_unt0["core_hi"]), int(d_trt0["core_hi"]))
    d_unt = load_dev_fiber_matrix("SRR33130903", "NAPA", require_strand_purity=False, core_bounds=(c_lo, c_hi))
    d_trt = load_dev_fiber_matrix("SRR34300034", "NAPA", require_strand_purity=True, core_bounds=(c_lo, c_hi))

    rng = np.random.default_rng(seed)
    n_each = min(int(d_unt["N_keep"]), int(d_trt["N_keep"]))
    idx_u = rng.choice(int(d_unt["N_keep"]), size=n_each, replace=False)
    idx_t = rng.choice(int(d_trt["N_keep"]), size=n_each, replace=False)

    # 2A: Real 50/50 bimodal mixture (untreated + treated NAPA fibers)
    mix_data = {
        "run": "REAL_MIX_NAPA_UNTREATED_PLUS_TREATED",
        "locus": "NAPA",
        "N_keep": 2 * n_each,
        "n_CT": int((d_unt["strand"][idx_u] == 0).sum() + (d_trt["strand"][idx_t] == 0).sum()),
        "n_GA": int((d_unt["strand"][idx_u] == 1).sum() + (d_trt["strand"][idx_t] == 1).sum()),
        "core_lo": c_lo,
        "core_hi": c_hi,
        "bin_bp": d_trt["bin_bp"],
        "Z_full": np.vstack([d_unt["Z_full"][idx_u], d_trt["Z_full"][idx_t]]),
        "k_full": np.vstack([d_unt["k_full"][idx_u], d_trt["k_full"][idx_t]]),
        "n_full": np.vstack([d_unt["n_full"][idx_u], d_trt["n_full"][idx_t]]),
        "good_bin": d_unt["good_bin"] & d_trt["good_bin"],
        "bin_centers_full": d_trt["bin_centers_full"],
        "strand": np.concatenate([d_unt["strand"][idx_u], d_trt["strand"][idx_t]]),
    }
    exp2a = {
        "n_untreated": n_each,
        "n_treated": n_each,
        "core_bounds": [c_lo, c_hi],
        "unstrat": scan_locus_triplets(mix_data, strat_mode="unstrat", do_cv_and_strand=False),
        "quantile_S8": scan_locus_triplets(mix_data, strat_mode="quantile_S8", do_cv_and_strand=False),
        "fixed_width_lto": scan_locus_triplets(mix_data, strat_mode="fixed_width_lto", do_cv_and_strand=True),
        "treated_alone_fixed_width_lto": scan_locus_triplets(d_trt, strat_mode="fixed_width_lto", do_cv_and_strand=False),
    }

    # 2B & 2C: Across all 4 GM12878 DEV runs, compare Unstrat vs Fixed-Width LTO
    # AND test Low-Rate Half vs High-Rate Half dd null on identical chromatin!
    gm_runs = [
        ("SRR34300034", "NAPA"),
        ("SRR34300035", "WASF1"),
        ("SRR34300040", "C1"),
        ("SRR34300039", "C2"),
    ]
    exp2b_natural = {}
    exp2c_split_dd = {}
    for run_acc, loc in gm_runs:
        assert_dev_only(run_accession=run_acc, locus=loc)
        d = load_dev_fiber_matrix(run_acc, loc)
        sc_un = scan_locus_triplets(d, strat_mode="unstrat", do_cv_and_strand=False)
        sc_fw = scan_locus_triplets(d, strat_mode="fixed_width_lto", do_cv_and_strand=False)
        exp2b_natural[loc] = {
            "N": d["N_keep"],
            "unstrat_med_pos": sc_un.get("regimes", {}).get("medium_300_999", {}).get("n_sig_pos", 0),
            "unstrat_long_pos": sc_un.get("regimes", {}).get("long_ge1000", {}).get("n_sig_pos", 0),
            "fixed_width_lto_med_pos": sc_fw.get("regimes", {}).get("medium_300_999", {}).get("n_sig_pos", 0),
            "fixed_width_lto_long_pos": sc_fw.get("regimes", {}).get("long_ge1000", {}).get("n_sig_pos", 0),
        }

        # 2C: Split fibers by median of external global deamination rate (within each strand)
        Z = d["Z_full"]
        k_f, n_f = d["k_full"], d["n_full"]
        st = d["strand"]
        centers_full = d["bin_centers_full"]
        occ = Z.mean(axis=0)
        idx_b = np.flatnonzero(d["good_bin"] & (occ >= 0.05) & (occ <= 0.95))
        dd_res = {"M_inf": int(idx_b.size)}
        if idx_b.size >= 3:
            trips = triplet_index_list(int(idx_b.size))
            c_sub = centers_full[idx_b]
            min_sep = np.minimum(c_sub[trips[:, 1]] - c_sub[trips[:, 0]], c_sub[trips[:, 2]] - c_sub[trips[:, 1]])
            lr = np.flatnonzero(min_sep >= 1000)
            if lr.size == 0:
                lr = np.flatnonzero(min_sep >= 300)
            sel = lr if lr.size <= 250 else rng.choice(lr, size=250, replace=False)
            alpha_b = 0.05 / max(1, sel.size)
            naive_005 = naive_bonf = dd_005 = dd_bonf = 0
            abs_dth = []
            for tidx in sel:
                i, j, k = int(idx_b[trips[tidx, 0]]), int(idx_b[trips[tidx, 1]]), int(idx_b[trips[tidx, 2]])
                # Strictly external leave-triplet-out rate to define low vs high enzyme halves!
                ext_r = compute_lto_flank_rates(k_f, n_f, centers_full, int(centers_full[i]), int(centers_full[j]), int(centers_full[k]), excl_bp=300)
                is_hi = np.zeros(Z.shape[0], dtype=bool)
                for s_id in (0, 1):
                    sm = st == s_id
                    if np.any(sm):
                        med = float(np.median(ext_r[sm]))
                        is_hi[sm] = ext_r[sm] > med
                lo_m = ~is_hi
                nA, nB = int(lo_m.sum()), int(is_hi.sum())
                if nA < 50 or nB < 50:
                    continue
                tA = table_2x2x2_from_binary(Z[lo_m, i], Z[lo_m, j], Z[lo_m, k])
                tB = table_2x2x2_from_binary(Z[is_hi, i], Z[is_hi, j], Z[is_hi, k])
                pA, pB = tA[7] / nA, tB[7] / nB
                pp = (tA[7] + tB[7]) / (nA + nB)
                se = math.sqrt(pp * (1.0 - pp) * (1.0 / nA + 1.0 / nB)) if 0 < pp < 1 else 1.0
                p_nv = 2.0 * (1.0 - norm.cdf(abs(pB - pA) / se))
                if p_nv <= 0.05:
                    naive_005 += 1
                if p_nv <= alpha_b:
                    naive_bonf += 1

                # Strand-stratified exact margin-invariant dd
                tA_s = stratified_tables_from_binary(Z[lo_m, i], Z[lo_m, j], Z[lo_m, k], st[lo_m], 2)
                tB_s = stratified_tables_from_binary(Z[is_hi, i], Z[is_hi, j], Z[is_hi, k], st[is_hi], 2)
                r_dd = exact_dd_2x2x2(tA_s, tB_s)
                if math.isfinite(r_dd.theta_cmle):
                    abs_dth.append(abs(r_dd.theta_cmle))
                if r_dd.p_two <= 0.05:
                    dd_005 += 1
                if r_dd.p_two <= alpha_b:
                    dd_bonf += 1

            dd_res.update({
                "n_tested": int(sel.size),
                "oracle_naive_P111_frac_005": round(naive_005 / sel.size, 4),
                "oracle_naive_P111_frac_bonf": round(naive_bonf / sel.size, 4),
                "exact_dd_frac_005": round(dd_005 / sel.size, 4),
                "exact_dd_frac_bonf": round(dd_bonf / sel.size, 4),
                "median_abs_dtheta": round(float(np.median(abs_dth)), 4) if abs_dth else 0.0,
            })
        exp2c_split_dd[loc] = dd_res

    return {
        "exp2a_real_bimodal_mixture_NAPA": exp2a,
        "exp2b_natural_enzyme_het": exp2b_natural,
        "exp2c_low_vs_high_rate_dd_null": exp2c_split_dd,
    }


# ---------------------------------------------------------------------------
# Exp 4: Real Cell-Type Margin-Invariant dd (GM12878 vs K562)
# ---------------------------------------------------------------------------

def run_exp4_celltype_dd(
    locus: str,
    run_gm: str,
    run_k5: str,
    loci_peaks: Optional[List[Tuple[int, int, str]]] = None,
) -> Dict[str, object]:
    """Compare GM12878 vs K562 on the same DEV locus via margin-invariant exact dd
    (both 2-way Delta theta_ij and 3-way Delta theta_ijk) at spacing >= 300 bp and >= 1000 bp.
    """
    assert_dev_only(run_accession=run_gm, locus=locus)
    assert_dev_only(run_accession=run_k5, locus=locus)

    dg0 = load_dev_fiber_matrix(run_gm, locus)
    dk0 = load_dev_fiber_matrix(run_k5, locus)
    c_lo = max(int(dg0["core_lo"]), int(dk0["core_lo"]))
    c_hi = min(int(dg0["core_hi"]), int(dk0["core_hi"]))
    dg = load_dev_fiber_matrix(run_gm, locus, core_bounds=(c_lo, c_hi))
    dk = load_dev_fiber_matrix(run_k5, locus, core_bounds=(c_lo, c_hi))

    Zg, Zk = dg["Z_full"], dk["Z_full"]
    Ng, Nk = int(Zg.shape[0]), int(Zk.shape[0])
    centers_full = dg["bin_centers_full"]
    occ_g = Zg.mean(axis=0)
    occ_k = Zk.mean(axis=0)

    keep_b = dg["good_bin"] & dk["good_bin"] & (occ_g >= 0.03) & (occ_k >= 0.03) & (occ_g <= 0.97) & (occ_k <= 0.97)
    idx_b = np.flatnonzero(keep_b)
    M = int(idx_b.size)
    out: Dict[str, object] = {
        "locus": locus,
        "N_GM12878": Ng,
        "N_K562": Nk,
        "core_bounds": [c_lo, c_hi],
        "M_shared_informative": M,
    }
    if M < 3:
        return out

    # Joint (strand x fixed-width B=10 global rate) strata for dd (shared bin edges across both cell types!)
    gr_g = dg["k_full"].sum(axis=1, dtype=np.float64) / np.maximum(dg["n_full"].sum(axis=1, dtype=np.float64), 1.0)
    gr_k = dk["k_full"].sum(axis=1, dtype=np.float64) / np.maximum(dk["n_full"].sum(axis=1, dtype=np.float64), 1.0)
    B_dd = 10
    bg = np.clip(np.floor(gr_g * B_dd).astype(np.int32), 0, B_dd - 1) + dg["strand"].astype(np.int32) * B_dd
    bk = np.clip(np.floor(gr_k * B_dd).astype(np.int32), 0, B_dd - 1) + dk["strand"].astype(np.int32) * B_dd
    n_st_dd = 2 * B_dd

    # --- 4A: 2-way pairwise dd (Delta theta_ij = theta_ij^{K562} - theta_ij^{GM12878}) for sep >= 300 bp ---
    pairs_tested = 0
    dd2_hits = []
    naive2_sig = 0
    pair_list = [(a, b) for a in range(M) for b in range(a + 1, M) if (centers_full[idx_b[b]] - centers_full[idx_b[a]]) >= 300]
    alpha2 = 0.05 / max(1, len(pair_list))

    for a, b in pair_list:
        i, j = int(idx_b[a]), int(idx_b[b])
        pairs_tested += 1
        # Naive Delta P(11)
        pA = float(((Zg[:, i] == 1) & (Zg[:, j] == 1)).mean())
        pB = float(((Zk[:, i] == 1) & (Zk[:, j] == 1)).mean())
        pp = (pA * Ng + pB * Nk) / (Ng + Nk)
        se = math.sqrt(pp * (1.0 - pp) * (1.0 / Ng + 1.0 / Nk)) if 0 < pp < 1 else 1.0
        if 2.0 * (1.0 - norm.cdf(abs(pB - pA) / se)) <= alpha2:
            naive2_sig += 1

        # Build (n_st_dd, 4) 2x2 tables using strictly external leave-pair-out (LPO, +/-300 bp) flank strata
        lpo_g = compute_lpo_flank_rates(
            dg["k_full"], dg["n_full"], centers_full, int(centers_full[i]), int(centers_full[j]), excl_bp=300
        )
        lpo_k = compute_lpo_flank_rates(
            dk["k_full"], dk["n_full"], centers_full, int(centers_full[i]), int(centers_full[j]), excl_bp=300
        )
        bg_lpo = np.clip(np.floor(lpo_g * B_dd).astype(np.int32), 0, B_dd - 1) + dg["strand"].astype(np.int32) * B_dd
        bk_lpo = np.clip(np.floor(lpo_k * B_dd).astype(np.int32), 0, B_dd - 1) + dk["strand"].astype(np.int32) * B_dd
        code_g = bg_lpo * 4 + (Zg[:, i].astype(np.int32) << 1) + Zg[:, j].astype(np.int32)
        code_k = bk_lpo * 4 + (Zk[:, i].astype(np.int32) << 1) + Zk[:, j].astype(np.int32)
        tA = np.bincount(code_g, minlength=n_st_dd * 4).reshape(n_st_dd, 4)
        tB = np.bincount(code_k, minlength=n_st_dd * 4).reshape(n_st_dd, 4)
        r = exact_dd_2x2(tA, tB)
        if r.p_two <= alpha2:
            # Strand consistency check
            r_ct = exact_dd_2x2(tA[:B_dd], tB[:B_dd])
            r_ga = exact_dd_2x2(tA[B_dd:], tB[B_dd:])
            s_rep = bool((r_ct.z_exact * r_ga.z_exact > 0) and (r_ct.p_two < 0.05) and (r_ga.p_two < 0.05))
            dd2_hits.append({
                "centers_bp": [int(centers_full[i]), int(centers_full[j])],
                "sep_bp": int(centers_full[j] - centers_full[i]),
                "occ_GM": [round(float(occ_g[i]), 3), round(float(occ_g[j]), 3)],
                "occ_K562": [round(float(occ_k[i]), 3), round(float(occ_k[j]), 3)],
                "dtheta_12_cmle": round(float(r.theta_cmle), 4) if math.isfinite(r.theta_cmle) else str(r.theta_cmle),
                "z_exact": round(float(r.z_exact), 2),
                "p_two": float(r.p_two),
                "strand_replicated": s_rep,
                "tfs": [annotate_bin_tfs(loci_peaks, int(centers_full[i])), annotate_bin_tfs(loci_peaks, int(centers_full[j]))]
                if loci_peaks is not None else [],
            })

    dd2_hits.sort(key=lambda h: h["p_two"])

    # --- 4B: 3-way dd (Delta theta_123 = theta_123^{K562} - theta_123^{GM12878}) for min_sep >= 500 bp ---
    # Fast pre-screen using difference of stratified bitplane Z/num/var!
    bp_g, sNg, wg = pack_stratified_bitplanes(Zg[:, idx_b], strata=bg, n_strata=n_st_dd)
    bp_k, sNk, wk = pack_stratified_bitplanes(Zk[:, idx_b], strata=bk, n_strata=n_st_dd)
    sc_g = bitplane_scan_triplets(bp_g, S=n_st_dd, M=M, stratum_N=sNg, word_offsets=wg, return_counts=False)
    sc_k = bitplane_scan_triplets(bp_k, S=n_st_dd, M=M, stratum_N=sNk, word_offsets=wk, return_counts=False)
    # Approximate Wald Z for difference of theta_123 ~ num/var:
    th_g = np.divide(sc_g["num"], np.maximum(sc_g["var"], 1e-9))
    th_k = np.divide(sc_k["num"], np.maximum(sc_k["var"], 1e-9))
    se_diff = np.sqrt(np.divide(1.0, np.maximum(sc_g["var"], 1e-9)) + np.divide(1.0, np.maximum(sc_k["var"], 1e-9)))
    z_diff = np.where((sc_g["var"] > 0.5) & (sc_k["var"] > 0.5), (th_k - th_g) / se_diff, 0.0)

    trips = triplet_index_list(M)
    c_sub = centers_full[idx_b]
    min_sep = np.minimum(c_sub[trips[:, 1]] - c_sub[trips[:, 0]], c_sub[trips[:, 2]] - c_sub[trips[:, 1]])
    valid_3 = np.flatnonzero(min_sep >= 500)
    alpha3 = 0.05 / max(1, valid_3.size)

    dd3_hits = []
    if valid_3.size > 0:
        z_v = z_diff[valid_3]
        top_loc = np.argsort(np.abs(z_v))[::-1][: min(80, valid_3.size)]
        for loc_i in top_loc:
            tidx = int(valid_3[loc_i])
            a, b, c = int(trips[tidx, 0]), int(trips[tidx, 1]), int(trips[tidx, 2])
            i, j, k = int(idx_b[a]), int(idx_b[b]), int(idx_b[c])
            # Strictly external leave-triplet-out (LTO, +/-300 bp) strata for exact 3-way dd verification
            lto_g = compute_lto_flank_rates(
                dg["k_full"], dg["n_full"], centers_full,
                int(centers_full[i]), int(centers_full[j]), int(centers_full[k]), excl_bp=300,
            )
            lto_k = compute_lto_flank_rates(
                dk["k_full"], dk["n_full"], centers_full,
                int(centers_full[i]), int(centers_full[j]), int(centers_full[k]), excl_bp=300,
            )
            bg_lto = np.clip(np.floor(lto_g * B_dd).astype(np.int32), 0, B_dd - 1) + dg["strand"].astype(np.int32) * B_dd
            bk_lto = np.clip(np.floor(lto_k * B_dd).astype(np.int32), 0, B_dd - 1) + dk["strand"].astype(np.int32) * B_dd
            tA = stratified_tables_from_binary(Zg[:, i], Zg[:, j], Zg[:, k], bg_lto, n_st_dd)
            tB = stratified_tables_from_binary(Zk[:, i], Zk[:, j], Zk[:, k], bk_lto, n_st_dd)
            r3 = exact_dd_2x2x2(tA, tB)
            if r3.p_two <= alpha3:
                r3_ct = exact_dd_2x2x2(tA[:B_dd], tB[:B_dd])
                r3_ga = exact_dd_2x2x2(tA[B_dd:], tB[B_dd:])
                s_rep = bool((r3_ct.z_exact * r3_ga.z_exact > 0) and (r3_ct.p_two < 0.05) and (r3_ga.p_two < 0.05))
                dd3_hits.append({
                    "centers_bp": [int(centers_full[i]), int(centers_full[j]), int(centers_full[k])],
                    "min_sep_bp": int(min(centers_full[j] - centers_full[i], centers_full[k] - centers_full[j])),
                    "dtheta_123_cmle": round(float(r3.theta_cmle), 4) if math.isfinite(r3.theta_cmle) else str(r3.theta_cmle),
                    "z_exact": round(float(r3.z_exact), 2),
                    "p_two": float(r3.p_two),
                    "strand_replicated": s_rep,
                })
        dd3_hits.sort(key=lambda h: h["p_two"])

    out["dd_2way_ge300bp"] = {
        "n_pairs": pairs_tested,
        "alpha_bonf": alpha2,
        "oracle_naive_P11_sig": naive2_sig,
        "n_exact_dd_sig": len(dd2_hits),
        "n_strand_replicated": sum(1 for h in dd2_hits if h["strand_replicated"]),
        "top_hits": dd2_hits[:8],
    }
    out["dd_3way_ge500bp"] = {
        "n_triplets": int(valid_3.size),
        "alpha_bonf": alpha3,
        "n_exact_dd_sig": len(dd3_hits),
        "n_strand_replicated": sum(1 for h in dd3_hits if h["strand_replicated"]),
        "top_hits": dd3_hits[:8],
    }
    return out


# ---------------------------------------------------------------------------
# Main Orchestrator
# ---------------------------------------------------------------------------

def main() -> None:
    t_start = time.perf_counter()
    loci_meta = json.loads(LOCI_META_PATH.read_text())
    for loc in loci_meta:
        assert_dev_only(locus=loc)

    print("Loading local ENCODE TF ChIP-seq peaks overlapping 4 DEV loci...", flush=True)
    chip_overlaps = load_chip_overlaps_for_loci(loci_meta)
    for loc, pks in chip_overlaps.items():
        print(f"  {loc:5s}: {len(pks)} ENCODE TF peak overlaps ({len({p[2] for p in pks})} distinct TFs)", flush=True)

    # --- EXP 1: Untreated Negative Control ---
    print("\n=== EXP 1: Real Untreated Negative Control (SRR33130903, GM12878 NAPA) ===", flush=True)
    d_unt = load_dev_fiber_matrix("SRR33130903", "NAPA", require_strand_purity=False)
    unt_open_rate = float(d_unt["Z_full"].mean())
    unt_scan = scan_locus_triplets(d_unt, strat_mode="fixed_width_lto", min_occ=0.005, do_cv_and_strand=False)
    exp1 = {
        "run": "SRR33130903",
        "locus": "NAPA",
        "N_keep": d_unt["N_keep"],
        "mean_open_bin_rate": round(unt_open_rate, 6),
        "scan": unt_scan,
    }
    print(f"  N={d_unt['N_keep']}, mean_open_bin_rate={unt_open_rate:.5f}, M_inf={unt_scan.get('M_informative')}", flush=True)

    # --- EXP 2: Real-Fiber Enzyme-Heterogeneity Stress-Test ---
    print("\n=== EXP 2: Real-Fiber Enzyme-Heterogeneity & Split-Rate dd Null Stress-Test ===", flush=True)
    exp2 = run_exp2_real_enzyme_stress_test()
    m2a = exp2["exp2a_real_bimodal_mixture_NAPA"]
    for reg in ("medium_300_999", "long_ge1000"):
        u = m2a["unstrat"].get("regimes", {}).get(reg, {})
        q = m2a["quantile_S8"].get("regimes", {}).get(reg, {})
        f = m2a["fixed_width_lto"].get("regimes", {}).get(reg, {})
        print(
            f"  [Real Bimodal Mix NAPA {reg:14s}] n_trip={u.get('n_triplets',0):5d} | "
            f"Unstrat pos={u.get('n_sig_pos',0):4d} neg={u.get('n_sig_neg',0):4d} | "
            f"QuantS8 pos={q.get('n_sig_pos',0):4d} | "
            f"FixedW-LTO pos={f.get('n_sig_pos',0):4d} neg={f.get('n_sig_neg',0):4d}",
            flush=True,
        )
    for loc, v in exp2["exp2b_natural_enzyme_het"].items():
        print(
            f"  [Natural Het GM12878 {loc:5s}] N={v['N']:4d} | "
            f"Unstrat med/long pos={v['unstrat_med_pos']}/{v['unstrat_long_pos']} -> "
            f"FixedW-LTO med/long pos={v['fixed_width_lto_med_pos']}/{v['fixed_width_lto_long_pos']}",
            flush=True,
        )
    for loc, v in exp2["exp2c_low_vs_high_rate_dd_null"].items():
        print(
            f"  [Split-Rate dd Null {loc:5s}] n={v.get('n_tested',0)} | "
            f"Oracle naive P(111) bonf={v.get('oracle_naive_P111_frac_bonf')} (0.05={v.get('oracle_naive_P111_frac_005')}) | "
            f"Exact dd bonf={v.get('exact_dd_frac_bonf')} (0.05={v.get('exact_dd_frac_005')}, med|dth|={v.get('median_abs_dtheta')})",
            flush=True,
        )

    # --- EXP 3: Full DEV Multi-kb 3-Way Co-Accessibility Scan ---
    print("\n=== EXP 3: Real Multi-kb 3-Way Scan Across ALL 4 DEV Loci (GM12878 & K562) ===", flush=True)
    exp3_datasets = [
        ("SRR34300034", "NAPA", "ONT_GM12878_NAPA"),
        ("SRR34300548", "NAPA", "ONT_K562_NAPA"),
        ("SRR34300035", "WASF1", "ONT_GM12878_WASF1"),
        ("SRR34300549", "WASF1", "ONT_K562_WASF1"),
        ("SRR34300040", "C1", "ONT_GM12878_C1"),
        ("SRR34300554", "C1", "ONT_K562_C1"),
        ("SRR34300039", "C2", "ONT_GM12878_C2"),
        ("SRR34300553", "C2", "ONT_K562_C2"),
    ]
    exp3: Dict[str, object] = {}
    for run_acc, loc, label in exp3_datasets:
        assert_dev_only(run_accession=run_acc, locus=loc)
        if not (EXT_DIR / f"{run_acc}__{loc}.npz").exists():
            continue
        d = load_dev_fiber_matrix(run_acc, loc)
        sc = scan_locus_triplets(d, strat_mode="fixed_width_lto", loci_peaks=chip_overlaps.get(loc), do_cv_and_strand=True)
        exp3[label] = sc
        regs = sc.get("regimes", {})
        loc_r = regs.get("local_lt300", {})
        med_r = regs.get("medium_300_999", {})
        lng_r = regs.get("long_ge1000", {})
        print(
            f"  [{label:18s}] N={sc.get('N',0):5d} M={sc.get('M_informative',0):2d} | "
            f"local(<300) +/{loc_r.get('n_sig_pos',0)} -/{loc_r.get('n_sig_neg',0)} | "
            f"med(300-999) +/{med_r.get('n_sig_pos',0)}(srep={med_r.get('n_sig_pos_strand_replicated',0)}) -/{med_r.get('n_sig_neg',0)} | "
            f"long(>=1k) +/{lng_r.get('n_sig_pos',0)}(srep={lng_r.get('n_sig_pos_strand_replicated',0)},cv+={lng_r.get('n_sig_pos_oof_dll_positive',0)}) -/{lng_r.get('n_sig_neg',0)}",
            flush=True,
        )

    # --- EXP 4: Real Cell-Type Margin-Invariant dd (GM12878 vs K562) ---
    print("\n=== EXP 4: Real Cell-Type Margin-Invariant dd (GM12878 vs K562) ===", flush=True)
    exp4_pairs = [
        ("NAPA", "SRR34300034", "SRR34300548"),
        ("WASF1", "SRR34300035", "SRR34300549"),
        ("C1", "SRR34300040", "SRR34300554"),
        ("C2", "SRR34300039", "SRR34300553"),
    ]
    exp4: Dict[str, object] = {}
    for loc, rgm, rk5 in exp4_pairs:
        r4 = run_exp4_celltype_dd(loc, rgm, rk5, loci_peaks=chip_overlaps.get(loc))
        exp4[loc] = r4
        d2 = r4.get("dd_2way_ge300bp", {})
        d3 = r4.get("dd_3way_ge500bp", {})
        print(
            f"  [dd GM vs K562 {loc:5s}] N={r4.get('N_GM12878')}/{r4.get('N_K562')} M={r4.get('M_shared_informative')} | "
            f"2-way: naive={d2.get('oracle_naive_P11_sig')}/{d2.get('n_pairs')} -> exact_dd={d2.get('n_exact_dd_sig')} (srep={d2.get('n_strand_replicated')}) | "
            f"3-way: exact_dd={d3.get('n_exact_dd_sig')}/{d3.get('n_triplets')} (srep={d3.get('n_strand_replicated')})",
            flush=True,
        )

    out = {
        "version": "v0.2_DEV",
        "vault_status": "DEV_ONLY (VAL_DEV and VAULT_FINAL sealed per splits/SPLIT_PROTOCOL.md)",
        "exp1_untreated_control": exp1,
        "exp2_titration_stress_test": exp2,
        "exp3_dev_3way_scans": exp3,
        "exp4_celltype_dd": exp4,
        "total_wall_seconds": round(time.perf_counter() - t_start, 2),
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDone v0.2 DEV analysis in {out['total_wall_seconds']} s -> wrote {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()

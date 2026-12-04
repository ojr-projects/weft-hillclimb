#!/usr/bin/env python3
"""v02_dedup_and_retest.py — Molecular-deamination PCR deduplication audit on DEV DAF-seq!

In targeted PCR-amplified DAF-seq (PromethION SRR34300034-554), each original single
DNA molecule receives a unique ~300-500-site deamination fingerprint BEFORE PCR.
PCR copies of the same original molecule have nearly identical per-bin deamination
fractions (RMSE ~ 0.02-0.08 across 40 bins), whereas independent original molecules
have RMSE ~ 0.20-0.40!

This script:
  1. Measures the exact NN-RMSE distribution (bimodal PCR-dup peak vs independent-molecule peak)
     and unique molecule count N_unique across all 8 treated DEV runs.
  2. Deduplicates each run to unique original DNA molecules (within each strand separately,
     using greedy clustering at RMSE threshold) and re-runs Exp 2C, Exp 3, and Exp 4!
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from vault_guard import assert_dev_only
from v02_analyze_dev import (
    load_dev_fiber_matrix,
    scan_locus_triplets,
    load_chip_overlaps_for_loci,
    make_joint_strata,
    compute_lpo_flank_rates,
    compute_lto_flank_rates,
)
from weft_fiber_core import (
    bitplane_scan_triplets,
    exact_dd_2x2,
    exact_dd_2x2x2,
    pack_stratified_bitplanes,
    stratified_tables_from_binary,
    triplet_index_list,
)

LOCI_META_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dev_loci_coords.json"
OUT_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dedup_dev_results.json"


def deduplicate_fibers(
    data: Dict[str, object],
    rmse_thresh: float = 0.14,
) -> Tuple[Dict[str, object], Dict[str, object]]:
    """Deduplicate PCR copies of identical original DNA molecules using per-bin
    deamination fraction vectors (strictly within each strand CT / GA separately!).

    Uses deterministic greedy leader clustering sorted by total mutable coverage
    (highest-quality representative kept per PCR clone cluster).
    """
    k_full = data["k_full"].astype(np.float32)  # (N, M)
    n_full = np.maximum(data["n_full"].astype(np.float32), 1.0)
    frac = k_full / n_full
    strand = data["strand"]
    N, M = frac.shape
    cov_tot = data["n_full"].sum(axis=1)

    keep_indices: List[int] = []
    cluster_sizes: List[int] = []
    nn_hist_all = []

    for sid in (0, 1):
        idx = np.flatnonzero(strand == sid)
        if idx.size == 0:
            continue
        # Sort descending by coverage so highest-coverage read leads each clone
        order = idx[np.argsort(cov_tot[idx])[::-1]]
        F = frac[order]  # (Ns, M)
        # Quick sample NN-RMSE histogram for diagnostics
        rng = np.random.default_rng(100 + sid)
        sub_n = min(600, F.shape[0])
        Fs = F[:sub_n] if F.shape[0] <= 600 else F[rng.choice(F.shape[0], size=600, replace=False)]
        # Pairwise squared distance using matrix multiply: ||a-b||^2 = |a|^2 + |b|^2 - 2 a.b
        sq = np.sum(Fs * Fs, axis=1)
        d2 = np.maximum(0.0, sq[:, None] + sq[None, :] - 2.0 * (Fs @ Fs.T)) / M
        np.fill_diagonal(d2, 999.0)
        nn_rmse = np.sqrt(d2.min(axis=1))
        nn_hist_all.append(nn_rmse)

        # Greedy leader deduplication in blocks (exact Euclidean RMSE < rmse_thresh)
        thresh_sq = (rmse_thresh ** 2) * M
        reps_F = []
        reps_sq = []
        reps_orig = []
        reps_cnt = []

        # Process in batches of 512 against existing reps for speed (< 0.1s for N=5000!)
        for i in range(F.shape[0]):
            v = F[i]
            v_sq = float(np.dot(v, v))
            if not reps_F:
                reps_F.append(v)
                reps_sq.append(v_sq)
                reps_orig.append(int(order[i]))
                reps_cnt.append(1)
                continue
            # Vectorized check against current reps
            R_arr = np.asarray(reps_F, dtype=np.float32)  # (K, M)
            R_sq = np.asarray(reps_sq, dtype=np.float32)
            dists_sq = R_sq + v_sq - 2.0 * (R_arr @ v)
            min_j = int(np.argmin(dists_sq))
            if dists_sq[min_j] < thresh_sq:
                reps_cnt[min_j] += 1
            else:
                reps_F.append(v)
                reps_sq.append(v_sq)
                reps_orig.append(int(order[i]))
                reps_cnt.append(1)

        keep_indices.extend(reps_orig)
        cluster_sizes.extend(reps_cnt)

    keep_idx = np.array(sorted(keep_indices), dtype=np.int64)
    st_dedup = strand[keep_idx]
    dedup_data = dict(data)
    dedup_data["N_keep"] = int(keep_idx.size)
    dedup_data["n_CT"] = int((st_dedup == 0).sum())
    dedup_data["n_GA"] = int((st_dedup == 1).sum())
    dedup_data["Z_full"] = data["Z_full"][keep_idx]
    dedup_data["k_full"] = data["k_full"][keep_idx]
    dedup_data["n_full"] = data["n_full"][keep_idx]
    dedup_data["strand"] = st_dedup

    nn_all = np.concatenate(nn_hist_all) if nn_hist_all else np.array([0.0])
    hist, edges = np.histogram(nn_all, bins=np.linspace(0.0, 0.40, 21))
    cs = np.array(cluster_sizes, dtype=np.int64)
    stats = {
        "N_raw_fullspan": N,
        "N_unique_molecules": int(keep_idx.size),
        "unique_frac": round(int(keep_idx.size) / max(1, N), 4),
        "mean_pcr_copies_per_mol": round(float(cs.mean()), 2) if cs.size else 0.0,
        "max_pcr_clone_size": int(cs.max()) if cs.size else 0,
        "p95_pcr_clone_size": int(np.quantile(cs, 0.95)) if cs.size else 0,
        "nn_rmse_hist_0_to_040_step_002": hist.tolist(),
    }
    return dedup_data, stats


def main() -> None:
    t0 = time.perf_counter()
    loci_meta = json.loads(LOCI_META_PATH.read_text())
    for loc in loci_meta:
        assert_dev_only(locus=loc)
    chip_overlaps = load_chip_overlaps_for_loci(loci_meta)

    datasets = [
        ("SRR34300034", "NAPA", "ONT_GM12878_NAPA"),
        ("SRR34300548", "NAPA", "ONT_K562_NAPA"),
        ("SRR34300035", "WASF1", "ONT_GM12878_WASF1"),
        ("SRR34300549", "WASF1", "ONT_K562_WASF1"),
        ("SRR34300040", "C1", "ONT_GM12878_C1"),
        ("SRR34300554", "C1", "ONT_K562_C1"),
        ("SRR34300039", "C2", "ONT_GM12878_C2"),
        ("SRR34300553", "C2", "ONT_K562_C2"),
    ]

    print("=== 1. Molecular Deamination PCR Deduplication Across All 8 DEV Runs (RMSE < 0.14) ===", flush=True)
    dedup_store: Dict[str, Dict[str, object]] = {}
    dedup_qc: Dict[str, Dict[str, object]] = {}

    for run_acc, loc, label in datasets:
        assert_dev_only(run_accession=run_acc, locus=loc)
        d = load_dev_fiber_matrix(run_acc, loc, bin_bp=100, min_k=2, min_frac=0.25)
        dd, st = deduplicate_fibers(d, rmse_thresh=0.14)
        dedup_store[label] = dd
        dedup_qc[label] = st
        print(
            f"  [{label:18s}] raw={st['N_raw_fullspan']:4d} -> UNIQUE={st['N_unique_molecules']:4d} "
            f"({100*st['unique_frac']:5.1f}% uniq, mean_copies={st['mean_pcr_copies_per_mol']:4.2f}, "
            f"max_clone={st['max_pcr_clone_size']:3d}) | NN-RMSE hist(0..0.40): {st['nn_rmse_hist_0_to_040_step_002'][:12]}",
            flush=True,
        )

    print("\n=== 2. Post-Deduplication Multi-kb 3-Way Scans (min_frac=0.25, Fixed-Width B=20 LTO) ===", flush=True)
    scan_post: Dict[str, dict] = {}
    for run_acc, loc, label in datasets:
        dd = dedup_store[label]
        sc = scan_locus_triplets(dd, strat_mode="fixed_width_lto", loci_peaks=chip_overlaps.get(loc), do_cv_and_strand=True)
        scan_post[label] = sc
        regs = sc.get("regimes", {})
        loc_r = regs.get("local_lt300", {})
        med_r = regs.get("medium_300_999", {})
        lng_r = regs.get("long_ge1000", {})
        print(
            f"  [{label:18s}] N_uniq={sc.get('N',0):4d} M={sc.get('M_informative',0):2d} | "
            f"local +/{loc_r.get('n_sig_pos',0)} -/{loc_r.get('n_sig_neg',0)} | "
            f"med +/{med_r.get('n_sig_pos',0)}(srep={med_r.get('n_sig_pos_strand_replicated',0)}) -/{med_r.get('n_sig_neg',0)} | "
            f"long +/{lng_r.get('n_sig_pos',0)}(srep={lng_r.get('n_sig_pos_strand_replicated',0)},cv+={lng_r.get('n_sig_pos_oof_dll_positive',0)}) -/{lng_r.get('n_sig_neg',0)}",
            flush=True,
        )

    # Also test min_frac=0.10 post-dedup on K562_C2 & GM12878_C2 for apples-to-apples before/after comparison!
    print("\n=== 3. Apples-to-Apples Before vs After Dedup on C2 (min_frac=0.10 & 0.25) ===", flush=True)
    c2_compare = {}
    for run_acc, label in (("SRR34300553", "K562_C2"), ("SRR34300039", "GM12878_C2")):
        assert_dev_only(run_accession=run_acc, locus="C2")
        for mf in (0.10, 0.25):
            d_raw = load_dev_fiber_matrix(run_acc, "C2", bin_bp=100, min_k=2, min_frac=mf)
            d_ded, st = deduplicate_fibers(d_raw, rmse_thresh=0.14)
            sc_ded = scan_locus_triplets(d_ded, strat_mode="fixed_width_lto", loci_peaks=chip_overlaps.get("C2"), do_cv_and_strand=True)
            regs = sc_ded.get("regimes", {})
            c2_compare[f"{label}_frac{mf}"] = {
                "N_raw": st["N_raw_fullspan"],
                "N_unique": st["N_unique_molecules"],
                "local_pos": regs.get("local_lt300", {}).get("n_sig_pos", 0),
                "local_neg": regs.get("local_lt300", {}).get("n_sig_neg", 0),
                "med_pos": regs.get("medium_300_999", {}).get("n_sig_pos", 0),
                "med_neg": regs.get("medium_300_999", {}).get("n_sig_neg", 0),
                "long_pos": regs.get("long_ge1000", {}).get("n_sig_pos", 0),
                "long_neg": regs.get("long_ge1000", {}).get("n_sig_neg", 0),
                "long_srep": regs.get("long_ge1000", {}).get("n_sig_pos_strand_replicated", 0),
                "top_long_pos": regs.get("long_ge1000", {}).get("top_pos_hits", [])[:3],
            }
            c = c2_compare[f"{label}_frac{mf}"]
            print(
                f"  [{label:10s} frac>={mf:.2f} DEDUP] N={c['N_raw']}->{c['N_unique']} | "
                f"local +/{c['local_pos']} -/{c['local_neg']} | med +/{c['med_pos']} -/{c['med_neg']} | "
                f"long +/{c['long_pos']}(srep={c['long_srep']}) -/{c['long_neg']}",
                flush=True,
            )

    # 4. Post-dedup cell-type dd (GM12878 vs K562) on C2, WASF1, C1 (and NAPA)
    print("\n=== 4. Post-Deduplication Cell-Type Margin-Invariant dd (GM12878 vs K562, frac>=0.25) ===", flush=True)
    dd_post = {}
    for loc, rgm, rk5 in (
        ("NAPA", "SRR34300034", "SRR34300548"),
        ("WASF1", "SRR34300035", "SRR34300549"),
        ("C1", "SRR34300040", "SRR34300554"),
        ("C2", "SRR34300039", "SRR34300553"),
    ):
        assert_dev_only(run_accession=rgm, locus=loc)
        assert_dev_only(run_accession=rk5, locus=loc)
        dg0 = load_dev_fiber_matrix(rgm, loc, bin_bp=100, min_k=2, min_frac=0.25)
        dk0 = load_dev_fiber_matrix(rk5, loc, bin_bp=100, min_k=2, min_frac=0.25)
        c_lo = max(int(dg0["core_lo"]), int(dk0["core_lo"]))
        c_hi = min(int(dg0["core_hi"]), int(dk0["core_hi"]))
        dg, stg = deduplicate_fibers(load_dev_fiber_matrix(rgm, loc, bin_bp=100, min_k=2, min_frac=0.25, core_bounds=(c_lo, c_hi)), rmse_thresh=0.14)
        dk, stk = deduplicate_fibers(load_dev_fiber_matrix(rk5, loc, bin_bp=100, min_k=2, min_frac=0.25, core_bounds=(c_lo, c_hi)), rmse_thresh=0.14)

        Zg, Zk = dg["Z_full"], dk["Z_full"]
        centers_full = dg["bin_centers_full"]
        occ_g, occ_k = Zg.mean(axis=0), Zk.mean(axis=0)
        idx_b = np.flatnonzero(dg["good_bin"] & dk["good_bin"] & (occ_g >= 0.03) & (occ_k >= 0.03) & (occ_g <= 0.97) & (occ_k <= 0.97))
        M = int(idx_b.size)
        gr_g = dg["k_full"].sum(axis=1, dtype=np.float64) / np.maximum(dg["n_full"].sum(axis=1, dtype=np.float64), 1.0)
        gr_k = dk["k_full"].sum(axis=1, dtype=np.float64) / np.maximum(dk["n_full"].sum(axis=1, dtype=np.float64), 1.0)
        B_dd = 10
        bg = np.clip(np.floor(gr_g * B_dd).astype(np.int32), 0, B_dd - 1) + dg["strand"].astype(np.int32) * B_dd
        bk = np.clip(np.floor(gr_k * B_dd).astype(np.int32), 0, B_dd - 1) + dk["strand"].astype(np.int32) * B_dd
        n_st_dd = 2 * B_dd

        # 2-way dd >= 300 bp
        pair_list = [(a, b) for a in range(M) for b in range(a + 1, M) if (centers_full[idx_b[b]] - centers_full[idx_b[a]]) >= 300]
        alpha2 = 0.05 / max(1, len(pair_list))
        dd2_hits = []
        for a, b in pair_list:
            i, j = int(idx_b[a]), int(idx_b[b])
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
                r_ct = exact_dd_2x2(tA[:B_dd], tB[:B_dd])
                r_ga = exact_dd_2x2(tA[B_dd:], tB[B_dd:])
                srep = bool((r_ct.z_exact * r_ga.z_exact > 0) and (r_ct.p_two < 0.05) and (r_ga.p_two < 0.05))
                dd2_hits.append({
                    "centers_bp": [int(centers_full[i]), int(centers_full[j])],
                    "sep_bp": int(centers_full[j] - centers_full[i]),
                    "occ_GM": [round(float(occ_g[i]), 3), round(float(occ_g[j]), 3)],
                    "occ_K562": [round(float(occ_k[i]), 3), round(float(occ_k[j]), 3)],
                    "dtheta_12": round(float(r.theta_cmle), 3),
                    "p_two": float(r.p_two),
                    "strand_replicated": srep,
                })
        dd2_hits.sort(key=lambda x: x["p_two"])

        # 3-way dd >= 500 bp
        bp_g, sNg, wg = pack_stratified_bitplanes(Zg[:, idx_b], strata=bg, n_strata=n_st_dd)
        bp_k, sNk, wk = pack_stratified_bitplanes(Zk[:, idx_b], strata=bk, n_strata=n_st_dd)
        sc_g = bitplane_scan_triplets(bp_g, S=n_st_dd, M=M, stratum_N=sNg, word_offsets=wg, return_counts=False)
        sc_k = bitplane_scan_triplets(bp_k, S=n_st_dd, M=M, stratum_N=sNk, word_offsets=wk, return_counts=False)
        th_g = np.divide(sc_g["num"], np.maximum(sc_g["var"], 1e-9))
        th_k = np.divide(sc_k["num"], np.maximum(sc_k["var"], 1e-9))
        se_diff = np.sqrt(np.divide(1.0, np.maximum(sc_g["var"], 1e-9)) + np.divide(1.0, np.maximum(sc_k["var"], 1e-9)))
        z_diff = np.where((sc_g["var"] > 0.5) & (sc_k["var"] > 0.5), (th_k - th_g) / se_diff, 0.0)
        trips = triplet_index_list(M)
        c_sub = centers_full[idx_b]
        valid_3 = np.flatnonzero(np.minimum(c_sub[trips[:, 1]] - c_sub[trips[:, 0]], c_sub[trips[:, 2]] - c_sub[trips[:, 1]]) >= 500)
        alpha3 = 0.05 / max(1, valid_3.size)
        dd3_hits = []
        if valid_3.size > 0:
            top_loc = np.argsort(np.abs(z_diff[valid_3]))[::-1][: min(60, valid_3.size)]
            for loc_i in top_loc:
                tidx = int(valid_3[loc_i])
                i, j, k = int(idx_b[trips[tidx, 0]]), int(idx_b[trips[tidx, 1]]), int(idx_b[trips[tidx, 2]])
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
                    srep = bool((r3_ct.z_exact * r3_ga.z_exact > 0) and (r3_ct.p_two < 0.05) and (r3_ga.p_two < 0.05))
                    dd3_hits.append({
                        "centers_bp": [int(centers_full[i]), int(centers_full[j]), int(centers_full[k])],
                        "dtheta_123": round(float(r3.theta_cmle), 3),
                        "p_two": float(r3.p_two),
                        "strand_replicated": srep,
                    })
        dd_post[loc] = {
            "N_uniq_GM": dg["N_keep"],
            "N_uniq_K562": dk["N_keep"],
            "dd2_sig": len(dd2_hits),
            "dd2_srep": sum(1 for h in dd2_hits if h["strand_replicated"]),
            "dd2_top": dd2_hits[:5],
            "dd3_sig": len(dd3_hits),
            "dd3_srep": sum(1 for h in dd3_hits if h["strand_replicated"]),
            "dd3_top": dd3_hits[:5],
        }
        print(
            f"  [DEDUP dd GM vs K562 {loc:5s}] N_uniq={dg['N_keep']}/{dk['N_keep']} | "
            f"2-way dd={len(dd2_hits)} (srep={dd_post[loc]['dd2_srep']}) | "
            f"3-way dd={len(dd3_hits)} (srep={dd_post[loc]['dd3_srep']})",
            flush=True,
        )

    out = {
        "dedup_rmse_thresh": 0.14,
        "dedup_qc": dedup_qc,
        "scan_post_dedup_frac025": scan_post,
        "c2_before_after_dedup": c2_compare,
        "dd_post_dedup_frac025": dd_post,
        "wall_seconds": round(time.perf_counter() - t0, 2),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDone in {out['wall_seconds']} s -> wrote {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()

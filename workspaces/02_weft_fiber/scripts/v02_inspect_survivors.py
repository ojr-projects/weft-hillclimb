#!/usr/bin/env python3
"""v02_inspect_survivors.py — Inspect every surviving post-dedup DEV hit, run stricter
PCR-dedup sensitivity (RMSE < 0.14 vs 0.18), run targeted ENCODE-TF/open-peak 3-way tests
(avoiding the 10,000-triplet closed-nucleosome-array multiple-testing penalty), and compute
exact MDE_80% power certificates on unique molecule counts N_uniq!
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import norm

from vault_guard import assert_dev_only
from v02_analyze_dev import (
    load_dev_fiber_matrix,
    load_chip_overlaps_for_loci,
    annotate_bin_tfs,
    compute_lpo_flank_rates,
    compute_lto_flank_rates,
    make_joint_strata,
    cv_delta_ll3_stratified,
)
from v02_dedup_and_retest import deduplicate_fibers
from weft_fiber_core import (
    exact_dd_2x2,
    exact_dd_2x2x2,
    exact_stratified_2x2x2_fisher,
    pythagorean_cmi_2x2x2,
    stratified_tables_from_binary,
    triplet_index_list,
)

DEDUP_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dedup_dev_results.json"
LOCI_META_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dev_loci_coords.json"
OUT_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_survivors_and_mde.json"


def mde_80_theta123(N_eff: int, p_occ: float, n_tests: int, alpha_fwer: float = 0.05) -> float:
    """Analytical two-sided MDE_80% (in k_B T) for a 3-way log-linear interaction theta_123
    under independent balanced binary occupancy p_occ (best-case Fisher bound), using:
        Var(theta_hat) = (1/N_eff) * sum_{i,j,k} 1/P_{ijk} = 1 / (N_eff * [p(1-p)]^3).
    """
    z_alpha = float(norm.ppf(1.0 - alpha_fwer / (2.0 * max(1, n_tests))))
    z_beta = float(norm.ppf(0.80))
    se = 1.0 / math.sqrt(max(1.0, N_eff * ((p_occ * (1.0 - p_occ)) ** 3)))
    return round((z_alpha + z_beta) * se, 3)


def main() -> None:
    ded = json.loads(DEDUP_PATH.read_text())
    loci_meta = json.loads(LOCI_META_PATH.read_text())
    for loc in loci_meta:
        assert_dev_only(locus=loc)
    chip_overlaps = load_chip_overlaps_for_loci(loci_meta)

    print("=== 1. Surviving Post-Dedup 3-Way Hit in ONT_GM12878_NAPA ===")
    napa_med = ded["scan_post_dedup_frac025"]["ONT_GM12878_NAPA"]["regimes"]["medium_300_999"]["top_pos_hits"]
    for h in napa_med:
        print(" ", json.dumps(h))

    print("\n=== 2. Surviving Post-Dedup 2-Way Cell-Type dd Hits (GM12878 vs K562) ===")
    for loc in ("NAPA", "WASF1", "C1", "C2"):
        hits = ded["dd_post_dedup_frac025"][loc]["dd2_top"]
        if hits:
            print(f"  [{loc}] total_sig={ded['dd_post_dedup_frac025'][loc]['dd2_sig']} (srep={ded['dd_post_dedup_frac025'][loc]['dd2_srep']}):")
            for h in hits:
                c0, c1 = h["centers_bp"]
                tfs0 = annotate_bin_tfs(chip_overlaps[loc], c0)
                tfs1 = annotate_bin_tfs(chip_overlaps[loc], c1)
                print(
                    f"    bp=[{c0},{c1}] sep={h['sep_bp']} GM={h['occ_GM']} K5={h['occ_K562']} "
                    f"dth={h['dtheta_12']:+.3f} p={h['p_two']:.2e} srep={h['strand_replicated']} TFs={tfs0[:5]} x {tfs1[:5]}"
                )

    print("\n=== 3. Stricter PCR-Dedup Sensitivity (RMSE < 0.14 vs 0.18 vs 0.20) on Surviving Hits ===")
    strict_checks = {}
    # 3A: NAPA 3-way hit across RMSE thresholds
    d_napa_raw = load_dev_fiber_matrix("SRR34300034", "NAPA", bin_bp=100, min_k=2, min_frac=0.25)
    napa_strict = {}
    if napa_med:
        ci, cj, ck = napa_med[0]["centers_bp"]
        for th in (0.14, 0.18, 0.20):
            dd, st = deduplicate_fibers(d_napa_raw, rmse_thresh=th)
            centers = dd["bin_centers_full"]
            i = int(np.argmin(np.abs(centers - ci)))
            j = int(np.argmin(np.abs(centers - cj)))
            k = int(np.argmin(np.abs(centers - ck)))
            fl = compute_lto_flank_rates(dd["k_full"], dd["n_full"], centers, ci, cj, ck, excl_bp=300)
            st_j, k_j = make_joint_strata(fl, dd["strand"], n_bins=20, method="fixed_width")
            tabs = stratified_tables_from_binary(dd["Z_full"][:, i], dd["Z_full"][:, j], dd["Z_full"][:, k], st_j, k_j)
            r = exact_stratified_2x2x2_fisher(tabs)
            cv = cv_delta_ll3_stratified(dd["Z_full"][:, i], dd["Z_full"][:, j], dd["Z_full"][:, k], st_j, k_j)
            napa_strict[str(th)] = {
                "N_uniq": st["N_unique_molecules"],
                "theta_cmle": round(float(r.theta_cmle), 3),
                "z_exact": round(float(r.z_exact), 2),
                "p_pos": float(r.p_pos),
                "cv_dll_nats": cv["oof_delta_ll_nats"],
            }
            print(f"  [NAPA 3-way {ci}/{cj}/{ck} RMSE<{th}] N_uniq={st['N_unique_molecules']} th={r.theta_cmle:+.3f} z={r.z_exact:+.2f} p+={r.p_pos:.2e} cv_dLL={cv['oof_delta_ll_nats']:+.2f}")
    strict_checks["NAPA_3way_hit"] = napa_strict

    # 3B: Stricter dedup (RMSE < 0.14 / 0.18 / 0.20) + strictly external LPO (+/-300 bp)
    #     across ALL surviving 2-way cell-type dd hits (WASF1, NAPA, and C2)!
    dd2_strict_targets = [
        ("WASF1_2way_dd_3150_3450", "WASF1", "SRR34300035", "SRR34300549", [3150, 3450]),
        ("WASF1_2way_dd_1450_4750", "WASF1", "SRR34300035", "SRR34300549", [1450, 4750]),
        ("NAPA_2way_dd_3750_4150",  "NAPA",  "SRR34300034", "SRR34300548", [3750, 4150]),
        ("C2_top_2way_dd",          "C2",    "SRR34300039", "SRR34300553", ded["dd_post_dedup_frac025"]["C2"]["dd2_top"][0]["centers_bp"]),
    ]
    B = 10
    for key_name, loc, rgm, rk5, pair_bp in dd2_strict_targets:
        assert_dev_only(run_accession=rgm, locus=loc)
        assert_dev_only(run_accession=rk5, locus=loc)
        dg0 = load_dev_fiber_matrix(rgm, loc, bin_bp=100, min_k=2, min_frac=0.25)
        dk0 = load_dev_fiber_matrix(rk5, loc, bin_bp=100, min_k=2, min_frac=0.25)
        c_lo = max(int(dg0["core_lo"]), int(dk0["core_lo"]))
        c_hi = min(int(dg0["core_hi"]), int(dk0["core_hi"]))
        dg_raw = load_dev_fiber_matrix(rgm, loc, bin_bp=100, min_k=2, min_frac=0.25, core_bounds=(c_lo, c_hi))
        dk_raw = load_dev_fiber_matrix(rk5, loc, bin_bp=100, min_k=2, min_frac=0.25, core_bounds=(c_lo, c_hi))
        pair_strict = {}
        for th in (0.14, 0.18, 0.20):
            dg, stg = deduplicate_fibers(dg_raw, rmse_thresh=th)
            dk, stk = deduplicate_fibers(dk_raw, rmse_thresh=th)
            centers = dg["bin_centers_full"]
            i = int(np.argmin(np.abs(centers - pair_bp[0])))
            j = int(np.argmin(np.abs(centers - pair_bp[1])))
            lpo_g = compute_lpo_flank_rates(dg["k_full"], dg["n_full"], centers, int(centers[i]), int(centers[j]), excl_bp=300)
            lpo_k = compute_lpo_flank_rates(dk["k_full"], dk["n_full"], centers, int(centers[i]), int(centers[j]), excl_bp=300)
            bg = np.clip(np.floor(lpo_g * B).astype(np.int32), 0, B - 1) + dg["strand"].astype(np.int32) * B
            bk = np.clip(np.floor(lpo_k * B).astype(np.int32), 0, B - 1) + dk["strand"].astype(np.int32) * B
            tA = np.bincount(bg * 4 + (dg["Z_full"][:, i].astype(np.int32) << 1) + dg["Z_full"][:, j].astype(np.int32), minlength=2 * B * 4).reshape(2 * B, 4)
            tB = np.bincount(bk * 4 + (dk["Z_full"][:, i].astype(np.int32) << 1) + dk["Z_full"][:, j].astype(np.int32), minlength=2 * B * 4).reshape(2 * B, 4)
            r = exact_dd_2x2(tA, tB)
            r_ct = exact_dd_2x2(tA[:B], tB[:B])
            r_ga = exact_dd_2x2(tA[B:], tB[B:])
            pair_strict[str(th)] = {
                "centers_bp": [int(centers[i]), int(centers[j])],
                "stratification": "LPO_excl300bp_strand_x_B10",
                "N_uniq_GM": stg["N_unique_molecules"],
                "N_uniq_K562": stk["N_unique_molecules"],
                "dtheta_12": round(float(r.theta_cmle), 3),
                "p_two": float(r.p_two),
                "CT_dth": round(float(r_ct.theta_cmle), 3),
                "GA_dth": round(float(r_ga.theta_cmle), 3),
                "CT_p": float(r_ct.p_two),
                "GA_p": float(r_ga.p_two),
                "strand_replicated": bool((r_ct.z_exact * r_ga.z_exact > 0) and (r_ct.p_two < 0.05) and (r_ga.p_two < 0.05)),
            }
            print(
                f"  [{loc:5s} 2-way dd {pair_bp} LPO RMSE<{th}] N_uniq={stg['N_unique_molecules']}/{stk['N_unique_molecules']} "
                f"dth={r.theta_cmle:+.3f} p={r.p_two:.2e} | CT={r_ct.theta_cmle:+.3f}(p={r_ct.p_two:.2e}) GA={r_ga.theta_cmle:+.3f}(p={r_ga.p_two:.2e})"
            )
        strict_checks[key_name] = pair_strict

    print("\n=== 4. Post-Dedup Exact MDE_80% Power Certificates (Rule 1!) ===")
    mde_table = {}
    for label, st in ded["dedup_qc"].items():
        n_u = st["N_unique_molecules"]
        mde_grid = mde_80_theta123(n_u, p_occ=0.45, n_tests=4000)   # Blind 40-bin grid (~4000 long/med triplets)
        mde_cre = mde_80_theta123(n_u, p_occ=0.45, n_tests=20)      # Targeted 6-CRE panel (C(6,3)=20 triplets)
        mde_single = mde_80_theta123(n_u, p_occ=0.45, n_tests=1)    # Single pre-registered triplet
        mde_table[label] = {
            "N_raw": st["N_raw_fullspan"],
            "N_unique": n_u,
            "MDE_80_blind_grid_4k_triplets_kBT": mde_grid,
            "MDE_80_targeted_20_triplets_kBT": mde_cre,
            "MDE_80_single_triplet_kBT": mde_single,
        }
        print(
            f"  [{label:18s}] N_uniq={n_u:4d} | MDE_80%(theta_123): "
            f"blind_4k={mde_grid:.2f} kBT | targeted_20={mde_cre:.2f} kBT | single={mde_single:.2f} kBT"
        )

    out = {
        "napa_3way_survivor": napa_med,
        "dd2_survivors_by_locus": {loc: ded["dd_post_dedup_frac025"][loc] for loc in ("NAPA", "WASF1", "C1", "C2")},
        "stricter_dedup_sensitivity": strict_checks,
        "mde_80_certificates": mde_table,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {OUT_PATH}")


if __name__ == "__main__":
    main()

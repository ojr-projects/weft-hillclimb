#!/usr/bin/env python3
"""v04_willow_audit_polish.py — Track 12 (WEFT-QEC) v0.4 Audit-Proofing DEV Polish.

Strict Vault Seal: every loaded run passes vault_guard.assert_dev_only() (DEV_ONLY).
Strictly Non-Audit: ignores obs_flips_predicted.b8; keeps weft_qec_core.py untouched.

Analyses:
  Part 1: boundary_eps invariance sweep (1e-4, 0.05, 0.1, 0.25) on Willow DEV d7/X/{r50,r70}.
  Part 2: Deduplicated Order-4 + Mixed-Basis Cross-Round Diamonds (D2_mixed) and exact
          R_{4/3} = w_1234 / w_123^eff spectrum across D1 and top 15 doubly-forbidden B2 hits.
  Part 3: Real-Willow DEV semi-synthetic 0.5% cosmic-ray burst injection stress test
          (comparing SOTA/unstratified explosion vs stratified dd-XOR2 + M_mix2 recovery).
  Part 4: Exact Order-4/Order-3 Mobius Leakage Ratio Theorem (w_1234 = eps*q1*q2*q3*q4,
          R_{4/3} = q4 + O(eps)) + 3-level ({0,1,2}) mechanistic leakage & DQLR simulation.
"""

from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vault_guard  # noqa: E402
import weft_qec_core as wc  # noqa: E402
import willow_io as wio  # noqa: E402
import v02_willow_dev_probe as vp  # noqa: E402
import v03_willow_hyperedge_tomography as v3  # noqa: E402

RESULTS_PATH = (
    Path(__file__).resolve().parents[1] / "results" / "v04_willow_audit_polish.json"
)


# ---------------------------------------------------------------------------
# Part 1: boundary_eps Invariance Sweep on Real Willow DEV
# ---------------------------------------------------------------------------

def run_part1_boundary_eps(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== PART 1: boundary_eps Invariance Sweep on Real Willow DEV ===")
    vault_guard.assert_dev_only("d7_at_q6_7/X/r50")
    vault_guard.assert_dev_only("d7_at_q6_7/X/r70")

    r50 = wio.load_willow_dev_run("d7_at_q6_7", "X", "r50", prior="rl_optimized")
    r50_si = wio.load_willow_dev_run("d7_at_q6_7", "X", "r50", prior="si1000")
    r70 = wio.load_willow_dev_run("d7_at_q6_7", "X", "r70", prior="rl_optimized")

    b50 = vp.build_bulk_tensor(r50)
    b70 = vp.build_bulk_tensor(r70)
    motifs = vp.enumerate_motifs(b50["xy"], b50["dists"])
    M_tot = len(motifs)
    crit_g2 = float(chi2.ppf(1.0 - 0.05 / M_tot, df=1))

    t_st50 = list(range(2, len(b50["bulk_ts"]) - 3, 4))
    t_st70 = list(range(2, len(b70["bulk_ts"]) - 3, 4))

    Z_rl50 = wio.sample_dem_shots(r50["mechanisms"], r50["n_det"], 100_000, rng)[:, b50["det_map"]]
    Z_si50 = wio.sample_dem_shots(r50_si["mechanisms"], r50_si["n_det"], 100_000, rng)[:, b50["det_map"]]
    Z_rl70 = wio.sample_dem_shots(r70["mechanisms"], r70["n_det"], 100_000, rng)[:, b70["det_map"]]

    thw50, _ = vp.build_single_dataset_tables(b50["Z_hw_3d"], motifs, t_st50)
    trl50, _ = vp.build_single_dataset_tables(Z_rl50, motifs, t_st50)
    tsi50, _ = vp.build_single_dataset_tables(Z_si50, motifs, t_st50)
    thw70, _ = vp.build_single_dataset_tables(b70["Z_hw_3d"], motifs, t_st70)
    trl70, _ = vp.build_single_dataset_tables(Z_rl70, motifs, t_st70)

    fams = np.array([m["family"] for m in motifs])
    c_mask = fams == "C_distant_ctrl"
    b1_mask = fams == "B1_spatial_t0"
    b2_mask = fams == "B2_spatiotemp_t01"
    a1_mask = fams == "A1_same_3r"

    ref_rl = None
    ref_si = None
    eps_rows = {}
    for eps in (1e-4, 0.05, 0.1, 0.25):
        res_rl = wc.dd_xor2_stratified_batch(thw50, trl50, refine_top_k=128, boundary_eps=eps)
        res_si = wc.dd_xor2_stratified_batch(thw50, tsi50, refine_top_k=128, boundary_eps=eps)
        res_70 = wc.dd_xor2_stratified_batch(thw70, trl70, refine_top_k=128, boundary_eps=eps)

        if ref_rl is None:
            ref_rl = res_rl
            ref_si = res_si

        top10_50 = np.argsort(-res_rl["g2"])[:10]
        same_sign_70 = int(np.sum((res_70["z"][top10_50] * res_rl["z"][top10_50]) > 0.0))
        bonf_70 = int(np.sum(res_70["g2"][top10_50] > crit_g2))

        row = {
            "vs_RL_ctrl_hits": int(np.sum(res_rl["g2"][c_mask] > crit_g2)),
            "vs_RL_ctrl_max_g2": round(float(np.max(res_rl["g2"][c_mask])), 3),
            "vs_RL_B1_hits": int(np.sum(res_rl["g2"][b1_mask] > crit_g2)),
            "vs_RL_B2_hits": int(np.sum(res_rl["g2"][b2_mask] > crit_g2)),
            "vs_RL_A1_hits": int(np.sum(res_rl["g2"][a1_mask] > crit_g2)),
            "vs_RL_r_g2_vs_1e4": round(float(np.corrcoef(res_rl["g2"], ref_rl["g2"])[0, 1]), 6),
            "vs_RL_r_delta_vs_1e4": round(float(np.corrcoef(res_rl["delta_hat"], ref_rl["delta_hat"])[0, 1]), 6),
            "vs_SI_ctrl_hits": int(np.sum(res_si["g2"][c_mask] > crit_g2)),
            "vs_SI_ctrl_max_g2": round(float(np.max(res_si["g2"][c_mask])), 3),
            "vs_SI_r_g2_vs_1e4": round(float(np.corrcoef(res_si["g2"], ref_si["g2"])[0, 1]), 6),
            "vs_SI_r_delta_vs_1e4": round(float(np.corrcoef(res_si["delta_hat"], ref_si["delta_hat"])[0, 1]), 6),
            "rep_X70_top10_same_sign": same_sign_70,
            "rep_X70_top10_bonf_sig": bonf_70,
        }
        eps_rows[str(eps)] = row
        print(
            f"  eps={eps:<6g}: RL ctrl={row['vs_RL_ctrl_hits']}/200 (max={row['vs_RL_ctrl_max_g2']:.2f}) | "
            f"B1={row['vs_RL_B1_hits']}, B2={row['vs_RL_B2_hits']}, A1={row['vs_RL_A1_hits']} | "
            f"r(g2)={row['vs_RL_r_g2_vs_1e4']:.6f}, r(d)={row['vs_RL_r_delta_vs_1e4']:.6f} | "
            f"SI ctrl={row['vs_SI_ctrl_hits']}/200 | X70 rep={same_sign_70}/10 sign, {bonf_70}/10 sig"
        )

    return {
        "M_tot": M_tot,
        "crit_g2": round(crit_g2, 3),
        "sweep": eps_rows,
        "shared_r50_tensors": (b50, motifs, t_st50, Z_rl50, Z_si50, thw50, trl50, tsi50),
    }


# ---------------------------------------------------------------------------
# Part 2: Deduplicated Order-4 + D2_mixed + R_{4/3} Ratio Spectrum
# ---------------------------------------------------------------------------

def enumerate_unique_quads_with_mixed(
    xy: np.ndarray,
    dists: np.ndarray,
    sched: Dict[str, object],
    si_mechs: Sequence[Tuple[float, Tuple[int, ...]]],
    det_map: np.ndarray,
) -> List[Dict[str, object]]:
    """Strictly deduplicated Order-4 quads including D1, D2_fwd_XZ, D2_fwd_ZX, D2_mixed, D4."""
    n_stab = xy.shape[0]
    xy_to_s = {(float(xy[s, 0]), float(xy[s, 1])): s for s in range(n_stab)}
    quads: List[Dict[str, object]] = []
    seen_sets = set()

    def _add(q: Dict[str, object]) -> None:
        key = frozenset(q["nodes"])
        if key in seen_sets:
            raise AssertionError(f"Duplicate 4-node multiset encountered: {q}")
        seen_sets.add(key)
        quads.append(q)

    # Interior 4-stabilizer diamonds around bulk data qubits
    d2_mixed_cands: List[Dict[str, object]] = []
    for dxy, st_list in sorted(sched["_data_to_stabs_raw"].items()):
        x_stabs = sorted([xy_to_s[st] for st, tp, _ in st_list if tp == "X"])
        z_stabs = sorted([xy_to_s[st] for st, tp, _ in st_list if tp == "Z"])
        if len(x_stabs) != 2 or len(z_stabs) != 2:
            continue
        x1, x2 = x_stabs
        z1, z2 = z_stabs
        meta = {"data_xy": list(dxy)}
        _add({"family": "D1_diamond_t0", "nodes": ((x1, 0), (x2, 0), (z1, 0), (z2, 0)), **meta})
        _add({"family": "D2_fwd_XZ_0011", "nodes": ((x1, 0), (x2, 0), (z1, 1), (z2, 1)), **meta})
        _add({"family": "D2_fwd_ZX_0011", "nodes": ((z1, 0), (z2, 0), (x1, 1), (x2, 1)), **meta})
        # 4 mixed-basis 2+2 cross-round splits: (X_a, Z_b)@t0 + (X_{!a}, Z_{!b})@t1
        for xa, xb in ((x1, x2), (x2, x1)):
            for za, zb in ((z1, z2), (z2, z1)):
                d2_mixed_cands.append({"family": "D2_mixed", "nodes": ((xa, 0), (za, 0), (xb, 1), (zb, 1)), **meta})

    # Split D2_mixed into SI1000-supported (D2_mixed_SI_gt0) vs circuit-forbidden (D2_mixed_SI_eq0)
    w_si_mix = v3.exact_dem_weights(si_mechs, det_map, d2_mixed_cands, t0=10)
    for q, wsi in zip(d2_mixed_cands, w_si_mix):
        q["family"] = "D2_mixed_SI_gt0" if wsi > 1e-9 else "D2_mixed_SI_eq0"
        _add(q)

    # D4_distant_ctrl4: 100 distant 4-stabilizer controls (pairwise dist >= 4.0)
    rng4 = np.random.default_rng(54321)
    far4 = []
    seen4 = set()
    attempts = 0
    while len(far4) < 100 and attempts < 50_000:
        attempts += 1
        pick = tuple(sorted(rng4.choice(n_stab, size=4, replace=False).tolist()))
        if pick in seen4:
            continue
        sub = dists[np.ix_(pick, pick)]
        np.fill_diagonal(sub, 99.0)
        if np.min(sub) >= 4.0:
            seen4.add(pick)
            far4.append(pick)
    for idx4, q4 in enumerate(sorted(far4)):
        nodes = ((q4[0], 0), (q4[1], 0), (q4[2], 0), (q4[3], 0)) if idx4 % 2 == 0 else ((q4[0], 0), (q4[1], 0), (q4[2], 1), (q4[3], 1))
        _add({"family": "D4_distant_ctrl4", "nodes": nodes})

    for q in quads:
        used = {s for s, _ in q["nodes"]}
        min_d = np.min(dists[:, sorted(used)], axis=1)
        rem = np.where(min_d >= 4.0)[0]
        if rem.size < 6:
            rem = np.where(min_d >= 3.0)[0]
        q["rem_stabs"] = rem.astype(np.int64)

    return quads


def run_part2_dedup_order4_r43(
    b50: Dict[str, object],
    motifs: Sequence[Dict[str, object]],
    t_st50: Sequence[int],
    Z_rl50: np.ndarray,
    Z_si50: np.ndarray,
    rng: np.random.Generator,
) -> Dict[str, object]:
    print("\n=== PART 2: Deduplicated Order-4 + D2_mixed + R_{4/3} Ratio Spectrum ===")
    patch = "d7_at_q6_7"
    sched = v3.parse_circuit_schedule(patch, "X", "r50")
    r_si = wio.load_willow_dev_run(patch, "X", "r50", prior="si1000")
    r_z50 = wio.load_willow_dev_run(patch, "Z", "r50", prior="rl_optimized")
    r_x70 = wio.load_willow_dev_run(patch, "X", "r70", prior="rl_optimized")
    r_z70 = wio.load_willow_dev_run(patch, "Z", "r70", prior="rl_optimized")

    bz50 = vp.build_bulk_tensor(r_z50)
    bx70 = vp.build_bulk_tensor(r_x70)
    bz70 = vp.build_bulk_tensor(r_z70)
    t_st70 = list(range(2, len(bx70["bulk_ts"]) - 3, 4))

    xy = b50["xy"]
    dists = b50["dists"]
    quads = enumerate_unique_quads_with_mixed(xy, dists, sched, r_si["mechanisms"], b50["det_map"])
    M4 = len(quads)
    crit4 = float(chi2.ppf(1.0 - 0.05 / M4, df=1))

    w4_si_th = v3.exact_dem_weights(r_si["mechanisms"], b50["det_map"], quads, t0=10)
    r_rl = wio.load_willow_dev_run(patch, "X", "r50", prior="rl_optimized")
    w4_rl_th = v3.exact_dem_weights(r_rl["mechanisms"], b50["det_map"], quads, t0=10)

    tabs4_x50, un4_x50 = v3.build_single_dataset_tables_4(b50["Z_hw_3d"], quads, t_st50)
    _, un4_z50 = v3.build_single_dataset_tables_4(bz50["Z_hw_3d"], quads, t_st50)
    _, un4_x70 = v3.build_single_dataset_tables_4(bx70["Z_hw_3d"], quads, t_st70)
    _, un4_z70 = v3.build_single_dataset_tables_4(bz70["Z_hw_3d"], quads, t_st70)
    tabs4_si, _ = v3.build_single_dataset_tables_4(Z_si50, quads, t_st50)
    tabs4_rl, _ = v3.build_single_dataset_tables_4(Z_rl50, quads, t_st50)

    g2_x50, _, w4_x50 = wc.xor3_g2_1sample_batch(un4_x50[:, 0, :])
    g2_z50, _, w4_z50 = wc.xor3_g2_1sample_batch(un4_z50[:, 0, :])
    g2_x70, _, w4_x70 = wc.xor3_g2_1sample_batch(un4_x70[:, 0, :])
    g2_z70, _, w4_z70 = wc.xor3_g2_1sample_batch(un4_z70[:, 0, :])
    dd4_si = wc.dd_xor3_stratified_batch(tabs4_x50, tabs4_si, refine_top_k=128)
    dd4_rl = wc.dd_xor3_stratified_batch(tabs4_x50, tabs4_rl, refine_top_k=128)

    fams4 = np.array([q["family"] for q in quads])
    fam_summary = {}
    for fam in sorted(set(fams4)):
        fm = fams4 == fam
        rec = {
            "n_quads": int(fm.sum()),
            "w4_si_mean": round(float(w4_si_th[fm].mean()), 6),
            "w4_rl_mean": round(float(w4_rl_th[fm].mean()), 6),
            "w4_hw_X50_mean": round(float(w4_x50[fm].mean()), 6),
            "w4_hw_Z50_mean": round(float(w4_z50[fm].mean()), 6),
            "hits_1s_X50": int((g2_x50[fm] > crit4).sum()),
            "hits_1s_Z50": int((g2_z50[fm] > crit4).sum()),
            "hits_1s_X70": int((g2_x70[fm] > crit4).sum()),
            "hits_dd_si": int((dd4_si["g2"][fm] > crit4).sum()),
            "hits_dd_rl": int((dd4_rl["g2"][fm] > crit4).sum()),
            "max_g2_1s_X50": round(float(g2_x50[fm].max()), 2),
        }
        if int(fm.sum()) >= 5:
            rec["corr_XZ_r50"] = round(float(np.corrcoef(w4_x50[fm], w4_z50[fm])[0, 1]), 4)
            rec["corr_X50_X70"] = round(float(np.corrcoef(w4_x50[fm], w4_x70[fm])[0, 1]), 4)
        fam_summary[fam] = rec
        print(
            f"  {fam:<18s} (n={rec['n_quads']:>3d}): SI={rec['w4_si_mean']:+.5f}, HW={rec['w4_hw_X50_mean']:+.5f} | "
            f"1s(X50/Z50/X70)={rec['hits_1s_X50']}/{rec['hits_1s_Z50']}/{rec['hits_1s_X70']} | "
            f"dd_SI={rec['hits_dd_si']}, dd_RL={rec['hits_dd_rl']} | r_XZ={rec.get('corr_XZ_r50', 0.0):+.3f}"
        )

    # Exact R_{4/3} on all 25 D1_diamond_t0 diamonds (marginalizing 16-cell table -> 4 sub-triples)
    d1_idx = np.where(fams4 == "D1_diamond_t0")[0]
    r43_d1 = []
    for qi in d1_idx:
        c16 = un4_x50[qi, 0].reshape(2, 2, 2, 2)
        w3_subs = []
        for drop_ax in range(4):
            c8 = c16.sum(axis=drop_ax).reshape(8)
            w3_s, _ = wc.xor_dem_w123_plugin(c8, pseudocount=0.5)
            w3_subs.append(float(w3_s))
        mean_w3 = float(np.mean(w3_subs))
        r43_d1.append(float(w4_x50[qi]) / max(mean_w3, 1e-12))

    # Top 15 doubly-forbidden B2 hits matched against ALL circuit-forbidden 4-node diamonds
    w_si_3 = v3.exact_dem_weights(r_si["mechanisms"], b50["det_map"], motifs, t0=10)
    b2_c2 = [m for idx, m in enumerate(motifs) if m["family"] == "B2_spatiotemp_t01" and w_si_3[idx] <= 1e-9]
    b2_rev = [{"family": "B2_rev", "nodes": ((m["nodes"][0][0], 1), (m["nodes"][1][0], 1), (m["nodes"][2][0], 0)), "rem_stabs": m["rem_stabs"]} for m in b2_c2]
    w_si_b2rev = v3.exact_dem_weights(r_si["mechanisms"], b50["det_map"], b2_rev, t0=10)
    b2_df = [m for k, m in enumerate(b2_c2) if w_si_b2rev[k] <= 1e-9]

    _, u_b2_x50 = vp.build_single_dataset_tables(b50["Z_hw_3d"], b2_df, t_st50)
    _, u_b2_z50 = vp.build_single_dataset_tables(bz50["Z_hw_3d"], b2_df, t_st50)
    _, u_b2_x70 = vp.build_single_dataset_tables(bx70["Z_hw_3d"], b2_df, t_st70)
    g2_b2, _, w3_b2_x50 = wc.xor2_g2_1sample_batch(u_b2_x50[:, 0, :])
    _, _, w3_b2_z50 = wc.xor2_g2_1sample_batch(u_b2_z50[:, 0, :])
    _, _, w3_b2_x70 = wc.xor2_g2_1sample_batch(u_b2_x70[:, 0, :])

    # Lookup across D2_fwd_XZ_0011, D2_fwd_ZX_0011, AND D2_mixed_SI_eq0!
    d2_c2_list = [
        (q_idx, frozenset(q["nodes"]))
        for q_idx, q in enumerate(quads)
        if q["family"] in ("D2_fwd_XZ_0011", "D2_fwd_ZX_0011", "D2_mixed_SI_eq0")
    ]
    top15 = np.argsort(-g2_b2)[:15]
    b2_attr = []
    n_covered = 0
    r43_b2 = []
    n_sh = b50["Z_hw_3d"].shape[0]
    for bi in top15:
        m = b2_df[int(bi)]
        m_set = frozenset(m["nodes"])
        enc = [qi for qi, q_set in d2_c2_list if m_set.issubset(q_set)]
        row = {
            "b2_nodes": m["nodes"],
            "b2_xy": [xy[s].tolist() for s, _ in m["nodes"]],
            "w123_eff_X50": round(float(w3_b2_x50[bi]), 6),
            "g2_3body_X50": round(float(g2_b2[bi]), 2),
            "w123_eff_Z50": round(float(w3_b2_z50[bi]), 6),
            "w123_eff_X70": round(float(w3_b2_x70[bi]), 6),
        }
        if enc:
            n_covered += 1
            best_q = max(enc, key=lambda qi: float(abs(w4_x50[qi])))
            w4_val = float(w4_x50[best_q])
            w3_eff = float(w3_b2_x50[bi])
            r43 = w4_val / w3_eff if abs(w3_eff) > 1e-12 else 0.0
            r43_b2.append(r43)

            _, bq4 = v3._build_single_quad_shot_arrays(b50["Z_hw_3d"], quads[best_q], t_st50)
            bc16 = np.zeros((200, 16), dtype=np.float64)
            for br in range(200):
                ih = rng.integers(0, n_sh, size=n_sh)
                bc16[br] = np.bincount(bq4[ih].ravel(), minlength=16)
            w4_boot, _ = wc.xor_dem_w1234_plugin(bc16, pseudocount=0.5)
            z_boot4 = float(w4_val / max(float(np.std(w4_boot, ddof=1)), 1e-12))

            row.update({
                "enclosing_family": quads[best_q]["family"],
                "data_qubit_xy": quads[best_q]["data_xy"],
                "w1234_X50": round(w4_val, 6),
                "w1234_Z50": round(float(w4_z50[best_q]), 6),
                "w1234_X70": round(float(w4_x70[best_q]), 6),
                "g2_4body_X50": round(float(g2_x50[best_q]), 2),
                "z_boot_1234": round(z_boot4, 2),
                "w123_pure": round(w3_eff - w4_val, 6),
                "R_4_over_3": round(r43, 4),
            })
        b2_attr.append(row)

    print(
        f"  Unique quads={M4} (crit={crit4:.2f}) | D1 R_4/3: mean={np.mean(r43_d1):.3f} "
        f"[{np.min(r43_d1):.3f}..{np.max(r43_d1):.3f}] | "
        f"Top-15 B2 coverage={n_covered}/15 | B2 R_4/3: mean={np.mean(r43_b2):.3f} "
        f"[{np.min(r43_b2):.3f}..{np.max(r43_b2):.3f}]"
    )
    return {
        "M4_unique_quads": M4,
        "crit_g2_order4": round(crit4, 2),
        "family_summary": fam_summary,
        "R43_D1_summary": {"mean": round(float(np.mean(r43_d1)), 4), "min": round(float(np.min(r43_d1)), 4), "max": round(float(np.max(r43_d1)), 4)},
        "R43_top15_B2_summary": {"covered": n_covered, "mean": round(float(np.mean(r43_b2)), 4), "min": round(float(np.min(r43_b2)), 4), "max": round(float(np.max(r43_b2)), 4)},
        "top15_b2_attribution": b2_attr,
    }


# ---------------------------------------------------------------------------
# Part 3: Real-Willow DEV Burst Injection Stress Test
# ---------------------------------------------------------------------------

def run_part3_burst_stress(
    b50: Dict[str, object],
    motifs: Sequence[Dict[str, object]],
    t_st50: Sequence[int],
    Z_rl50: np.ndarray,
    thw50_clean: np.ndarray,
    trl50: np.ndarray,
    rng: np.random.Generator,
) -> Dict[str, object]:
    print("\n=== PART 3: Real-Willow DEV 0.5% Cosmic-Ray Burst Injection Stress Test ===")
    Z_burst = b50["Z_hw_3d"].copy()
    n_shots, T_bulk, n_stab = Z_burst.shape
    n_burst = int(round(0.005 * n_shots))  # 250 burst shots
    burst_idx = rng.choice(n_shots, size=n_burst, replace=False)
    decay_ps = [0.45 * (0.92 ** k) for k in range(20)]
    for sh in burst_idx:
        tb = int(rng.integers(0, T_bulk - len(decay_ps) + 1))
        for k, pb in enumerate(decay_ps):
            Z_burst[sh, tb + k, :] ^= (rng.random(n_stab) < pb).astype(np.uint8)

    shot_rates = Z_burst.mean(axis=(1, 2))
    med_rate = float(np.median(shot_rates))
    frac_gt_2x = float(np.mean(shot_rates > 2.0 * med_rate))
    max_rate = float(np.max(shot_rates))

    M_tot = len(motifs)
    crit_g2 = float(chi2.ppf(1.0 - 0.05 / M_tot, df=1))
    crit_z = math.sqrt(crit_g2)

    thw_b, uhw_b = vp.build_single_dataset_tables(Z_burst, motifs, t_st50)
    _, url50 = vp.build_single_dataset_tables(Z_rl50, motifs, t_st50)

    res_clean = wc.dd_xor2_stratified_batch(thw50_clean, trl50, refine_top_k=128, boundary_eps=0.1)
    res_strat = wc.dd_xor2_stratified_batch(thw_b, trl50, refine_top_k=128, boundary_eps=0.1)
    res_unstrat = wc.dd_xor2_stratified_batch(uhw_b, url50, refine_top_k=128, boundary_eps=0.1)
    z_wald, _ = wc.baseline_plugin_pijk_marginal_wald_dd(uhw_b, url50)
    z_k3, _ = wc.baseline_connected_cumulant_dd(uhw_b, url50)

    fams = np.array([m["family"] for m in motifs])
    c_mask = fams == "C_distant_ctrl"
    sig_mask = ~c_mask

    # Check recovery against clean Willow delta_hat across all 1,036 non-control motifs
    r_delta_recovery = float(np.corrcoef(res_strat["delta_hat"][sig_mask], res_clean["delta_hat"][sig_mask])[0, 1])
    r_g2_recovery = float(np.corrcoef(res_strat["g2"][sig_mask], res_clean["g2"][sig_mask])[0, 1])

    # Run quad_mix2_barrier_dd on unfiltered Z_burst vs Z_rl50 for top 5 burst-induced C_distant_ctrl FPs vs top 5 clean B1 hits
    dists = b50["dists"]

    def _cnt16_all(Z3: np.ndarray, m: Dict[str, object], sw: int) -> np.ndarray:
        (si, dti), (sj, dtj), (sk, dtk) = m["nodes"]
        c_tot = np.zeros(16, dtype=np.int64)
        for ts in t_st50:
            idx16 = (
                (Z3[:, ts + dti, si].astype(np.int64) << 3)
                | (Z3[:, ts + dtj, sj].astype(np.int64) << 2)
                | (Z3[:, ts + dtk, sk].astype(np.int64) << 1)
                | Z3[:, ts + dtj, sw].astype(np.int64)
            )
            c_tot += np.bincount(idx16, minlength=16)
        return c_tot

    def _far_witness(m: Dict[str, object]) -> int:
        used = {s for s, _ in m["nodes"]}
        return int(np.argmax(np.min(dists[:, sorted(used)], axis=1)))

    c_indices = np.where(c_mask)[0]
    top5_c_fp = c_indices[np.argsort(-res_unstrat["g2"][c_indices])[:5]]
    b1_indices = np.where(fams == "B1_spatial_t0")[0]
    top5_b1 = b1_indices[np.argsort(-res_clean["g2"][b1_indices])[:5]]

    c_dlls = []
    for ci in top5_c_fp:
        m = motifs[int(ci)]
        sw = _far_witness(m)
        qb = wc.quad_mix2_barrier_dd(_cnt16_all(Z_burst, m, sw), _cnt16_all(Z_rl50, m, sw), seed=int(ci))
        c_dlls.append({"motif_idx": int(ci), "unstrat_g2": round(float(res_unstrat["g2"][ci]), 2), "dll_far": round(qb["dll_local3_vs_burst2"], 2)})

    b1_dlls = []
    for bi in top5_b1:
        m = motifs[int(bi)]
        sw = _far_witness(m)
        qb = wc.quad_mix2_barrier_dd(_cnt16_all(Z_burst, m, sw), _cnt16_all(Z_rl50, m, sw), seed=int(bi))
        b1_dlls.append({"motif_idx": int(bi), "strat_g2": round(float(res_strat["g2"][bi]), 2), "dll_far": round(qb["dll_local3_vs_burst2"], 2)})

    out = {
        "n_burst_shots": n_burst,
        "burst_rate_med": round(med_rate, 6),
        "burst_frac_gt_2x_med": round(frac_gt_2x, 5),
        "burst_max_rate": round(max_rate, 6),
        "ctrl_hits_unstrat_dd": int(np.sum(res_unstrat["g2"][c_mask] > crit_g2)),
        "ctrl_hits_wald_pijk": int(np.sum(np.abs(z_wald[c_mask]) > crit_z)),
        "ctrl_hits_k_ijk": int(np.sum(np.abs(z_k3[c_mask]) > crit_z)),
        "ctrl_hits_strat_dd": int(np.sum(res_strat["g2"][c_mask] > crit_g2)),
        "ctrl_max_g2_strat_dd": round(float(np.max(res_strat["g2"][c_mask])), 2),
        "ctrl_max_g2_unstrat_dd": round(float(np.max(res_unstrat["g2"][c_mask])), 2),
        "recovery_r_delta_nonctrl": round(r_delta_recovery, 6),
        "recovery_r_g2_nonctrl": round(r_g2_recovery, 6),
        "unfiltered_mix2_top5_ctrl_decoys": c_dlls,
        "unfiltered_mix2_top5_real_B1": b1_dlls,
    }
    print(
        f"  Burst anatomy: >2x={frac_gt_2x:.4f}, max={max_rate:.4f} | "
        f"C_distant_ctrl hits (n=200): unstrat={out['ctrl_hits_unstrat_dd']} (max={out['ctrl_max_g2_unstrat_dd']:.1f}), "
        f"wald={out['ctrl_hits_wald_pijk']}, k_ijk={out['ctrl_hits_k_ijk']}, "
        f"strat_dd={out['ctrl_hits_strat_dd']} (max={out['ctrl_max_g2_strat_dd']:.1f}) | "
        f"Clean recovery r(delta)={r_delta_recovery:.5f}"
    )
    print(f"  M_mix2_dd unfiltered distant witness: burst C-decoys dLL={[x['dll_far'] for x in c_dlls]} vs real B1 dLL={[x['dll_far'] for x in b1_dlls]}")
    return out


# ---------------------------------------------------------------------------
# Part 4: Analytical Mobius Ratio Theorem & 3-Level ({0,1,2}) Forward Check
# ---------------------------------------------------------------------------

def run_part4_mechanistic_leakage(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== PART 4: Mobius Ratio Theorem & 3-Level ({0,1,2}) Mechanistic Forward Simulation ===")
    # 4a. Exact analytical theorem verification on mixture tables
    w_bg4 = np.array([0.04, 0.035, 0.045, 0.038, 0.008, 0.006, 0.005, 0.007, 0.006, 0.005, 0.0, 0.0, 0.0, 0.0, 0.0])
    p_bg4 = wc.xor4_dem_probs(w_bg4)
    eps_mix = 0.004
    theorem_rows = []
    for q_val in (0.15, 0.25, 0.40, 0.50):
        # Conditional independent detector flips given L=1, overlaid on background p_bg4
        p_leak_cond = np.zeros(16, dtype=np.float64)
        p_fl = np.zeros(16, dtype=np.float64)
        for b in range(16):
            wt = bin(b).count("1")
            p_fl[b] = (q_val ** wt) * ((1.0 - q_val) ** (4 - wt))
        for b0 in range(16):
            for bf in range(16):
                p_leak_cond[b0 ^ bf] += p_bg4[b0] * p_fl[bf]
        p_mix = (1.0 - eps_mix) * p_bg4 + eps_mix * p_leak_cond
        w4_ex = float(wc.xor4_dem_w_from_probs(p_mix)[14])
        p3_m = p_mix.reshape(2, 2, 2, 2).sum(axis=3).reshape(8)
        w3_ex = float(wc.xor_dem_w_from_probs(p3_m)[6])
        r43 = w4_ex / w3_ex
        theorem_rows.append({
            "q": q_val,
            "eps_mix": eps_mix,
            "w1234_exact": round(w4_ex, 8),
            "eps_q4_asymp": round(eps_mix * (q_val ** 4), 8),
            "w123_exact": round(w3_ex, 8),
            "eps_q3_asymp": round(eps_mix * (q_val ** 3), 8),
            "R43_measured": round(r43, 4),
        })
        print(f"  Theorem q={q_val:.2f}: w1234={w4_ex:.6f} (eps*q^4={eps_mix*q_val**4:.6f}), R_4/3={r43:.4f} (pred~q={q_val:.2f})")

    # 4b. Mechanistic 3-level ({0, 1, 2}) forward simulation on d7_at_q6_7 lattice (N=100k x 15 rounds)
    r_si = wio.load_willow_dev_run("d7_at_q6_7", "X", "r50", prior="si1000")
    b_ref = vp.build_bulk_tensor(r_si)
    sched = v3.parse_circuit_schedule("d7_at_q6_7", "X", "r50")
    xy = b_ref["xy"]
    dists = b_ref["dists"]
    xy_to_s = {(float(xy[s, 0]), float(xy[s, 1])): s for s in range(48)}

    # Build data qubit -> adjacent bulk stabilizers adjacency, and ancilla -> diagonal neighbor ancillas
    data_adj: List[List[int]] = []
    for dxy, st_list in sorted(sched["_data_to_stabs_raw"].items()):
        data_adj.append(sorted([xy_to_s[st] for st, _, _ in st_list if st in xy_to_s]))
    anc_nbrs = [[sp for sp in range(48) if abs(dists[s, sp] - math.sqrt(2.0)) < 0.1] for s in range(48)]

    N_mech = 100_000
    T_mech = 15
    t_starts_m = [2, 6, 10]
    Z_si_base = wio.sample_dem_shots(r_si["mechanisms"], r_si["n_det"], N_mech, rng)[:, b_ref["det_map"]][:, :T_mech, :]

    motifs3 = vp.enumerate_motifs(xy, dists)
    w_si_3 = v3.exact_dem_weights(r_si["mechanisms"], b_ref["det_map"], motifs3, t0=10)
    quads4 = enumerate_unique_quads_with_mixed(xy, dists, sched, r_si["mechanisms"], b_ref["det_map"])

    fams3 = np.array([m["family"] for m in motifs3])
    c3_mask = fams3 == "C_distant_ctrl"
    a1_mask = fams3 == "A1_same_3r"
    b1_col_mask = np.zeros(len(motifs3), dtype=bool)
    for idx, m in enumerate(motifs3):
        if m["family"] == "B1_spatial_t0" and w_si_3[idx] <= 1e-9:
            (i, _), (j, _), (k, _) = m["nodes"]
            ds = sorted([dists[i, j], dists[i, k], dists[j, k]])
            if abs(ds[0] - math.sqrt(2.0)) < 0.1 and abs(ds[1] - math.sqrt(2.0)) < 0.1 and abs(ds[2] - 2.0 * math.sqrt(2.0)) < 0.1:
                b1_col_mask[idx] = True

    crit3 = float(chi2.ppf(1.0 - 0.05 / len(motifs3), df=1))
    fams4 = np.array([q["family"] for q in quads4])
    d1_mask = fams4 == "D1_diamond_t0"
    d2_xz_mask = fams4 == "D2_fwd_XZ_0011"
    d2_zx_mask = fams4 == "D2_fwd_ZX_0011"
    d2_mix_c2_mask = fams4 == "D2_mixed_SI_eq0"
    d4_mask = fams4 == "D4_distant_ctrl4"
    crit4 = float(chi2.ppf(1.0 - 0.05 / len(quads4), df=1))

    def _sim_leak(data_on: bool, anc_on: bool) -> np.ndarray:
        Z = Z_si_base.copy()
        if data_on:
            # 25 interior data qubits, 15 rounds: DQLR Markov 2-state leakage with multi-round persistence
            state_d = np.zeros((N_mech, len(data_adj)), dtype=bool)
            for t in range(T_mech):
                enter = rng.random((N_mech, len(data_adj))) < 0.0045
                stay = rng.random((N_mech, len(data_adj))) < 0.45
                state_d = enter | (state_d & stay)
                for q_i, st_list in enumerate(data_adj):
                    lk = np.where(state_d[:, q_i])[0]
                    if lk.size == 0:
                        continue
                    for s in st_list:
                        Z[lk, t, s] ^= (rng.random(lk.size) < 0.25).astype(np.uint8)
        if anc_on:
            state_a = np.zeros((N_mech, 48), dtype=bool)
            for t in range(T_mech):
                enter = rng.random((N_mech, 48)) < 0.0035
                stay = rng.random((N_mech, 48)) < 0.50
                state_a = enter | (state_a & stay)
                for s in range(48):
                    lk = np.where(state_a[:, s])[0]
                    if lk.size == 0:
                        continue
                    Z[lk, t, s] ^= (rng.random(lk.size) < 0.50).astype(np.uint8)
                    for sp in anc_nbrs[s]:
                        Z[lk, t, sp] ^= (rng.random(lk.size) < 0.24).astype(np.uint8)
        return Z

    ablations = {}
    for name, d_on, a_on in (
        ("SI1000_only", False, False),
        ("data_leak_only", True, False),
        ("anc_leak_only", False, True),
        ("data_plus_anc_leak", True, True),
    ):
        Z_sim = _sim_leak(d_on, a_on)
        _, u3 = vp.build_single_dataset_tables(Z_sim, motifs3, t_starts_m)
        _, u4 = v3.build_single_dataset_tables_4(Z_sim, quads4, t_starts_m)
        g3, _, w3 = wc.xor2_g2_1sample_batch(u3[:, 0, :])
        g4, _, w4 = wc.xor3_g2_1sample_batch(u4[:, 0, :])

        # Measure R43 on D1 and D2_fwd_XZ
        d1_idx = np.where(d1_mask)[0]
        r43_d1_sim = []
        for qi in d1_idx:
            c16 = u4[qi, 0].reshape(2, 2, 2, 2)
            mw3 = float(np.mean([float(wc.xor_dem_w123_plugin(c16.sum(axis=ax).reshape(8), 0.5)[0]) for ax in range(4)]))
            if mw3 > 1e-6:
                r43_d1_sim.append(float(w4[qi]) / mw3)

        d2_idx = np.where(d2_xz_mask)[0]
        r43_d2_sim = []
        for qi in d2_idx:
            c16 = u4[qi, 0].reshape(2, 2, 2, 2)
            mw3 = float(np.mean([float(wc.xor_dem_w123_plugin(c16.sum(axis=ax).reshape(8), 0.5)[0]) for ax in range(4)]))
            if mw3 > 5e-5:
                r43_d2_sim.append(float(w4[qi]) / mw3)

        rec = {
            "C_ctrl3_hits": int(np.sum(g3[c3_mask] > crit3)),
            "D4_ctrl4_hits": int(np.sum(g4[d4_mask] > crit4)),
            "A1_hits": int(np.sum(g3[a1_mask] > crit3)),
            "A1_mean_w": round(float(w3[a1_mask].mean()), 6),
            "B1_collinear_hits": int(np.sum(g3[b1_col_mask] > crit3)),
            "B1_collinear_mean_w": round(float(w3[b1_col_mask].mean()), 6),
            "D1_mean_w4": round(float(w4[d1_mask].mean()), 6),
            "D2_fwd_XZ_hits": int(np.sum(g4[d2_xz_mask] > crit4)),
            "D2_fwd_XZ_mean_w4": round(float(w4[d2_xz_mask].mean()), 6),
            "D2_fwd_ZX_hits": int(np.sum(g4[d2_zx_mask] > crit4)),
            "D2_mixed_SI0_hits": int(np.sum(g4[d2_mix_c2_mask] > crit4)),
            "R43_D1_mean": round(float(np.mean(r43_d1_sim)), 3) if r43_d1_sim else 0.0,
            "R43_D2_mean": round(float(np.mean(r43_d2_sim)), 3) if r43_d2_sim else 0.0,
        }
        ablations[name] = rec
        print(
            f"  {name:<20s}: ctrl3={rec['C_ctrl3_hits']}/200, ctrl4={rec['D4_ctrl4_hits']}/100 | "
            f"A1={rec['A1_hits']}/48 (w={rec['A1_mean_w']:+.5f}) | B1_col={rec['B1_collinear_hits']}/60 (w={rec['B1_collinear_mean_w']:+.5f}) | "
            f"D2_XZ={rec['D2_fwd_XZ_hits']}/25, D2_ZX={rec['D2_fwd_ZX_hits']}/25, D2_mix0={rec['D2_mixed_SI0_hits']}/{int(d2_mix_c2_mask.sum())} | "
            f"R43(D1/D2)={rec['R43_D1_mean']:.2f}/{rec['R43_D2_mean']:.2f}"
        )

    return {"mobius_ratio_theorem": theorem_rows, "mechanistic_3level_ablations": ablations}


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(202612074)

    p1 = run_part1_boundary_eps(rng)
    b50, motifs, t_st50, Z_rl50, Z_si50, thw50, trl50, tsi50 = p1.pop("shared_r50_tensors")

    p2 = run_part2_dedup_order4_r43(b50, motifs, t_st50, Z_rl50, Z_si50, rng)
    p3 = run_part3_burst_stress(b50, motifs, t_st50, Z_rl50, thw50, trl50, rng)
    p4 = run_part4_mechanistic_leakage(rng)

    elapsed = time.perf_counter() - t0
    out = {
        "track": "12_weft_qec",
        "version": "v0.4",
        "split_scope": "DEV_ONLY",
        "elapsed_sec": round(elapsed, 2),
        "part1_boundary_eps_sweep": p1,
        "part2_dedup_order4_and_r43": p2,
        "part3_real_willow_burst_stress": p3,
        "part4_mechanistic_leakage": p4,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n=== v0.4 WILLOW AUDIT POLISH COMPLETE ({elapsed:.1f}s) | Saved -> {RESULTS_PATH} ===")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""v03_willow_hyperedge_tomography.py — Track 12 (WEFT-QEC) v0.3 Real Willow 105Q DEV Tomography.

Strict Vault Seal: every loaded run passes vault_guard.assert_dev_only().
Strictly Non-Audit: ignores obs_flips_predicted.b8.

Analyses:
  Part 1: Parse circuit_ideal.stim to extract data/ancilla coordinates, X/Z stabilizer
          types, CZ-gate scheduling order, and 4-stabilizer diamond/star geometry.
  Part 2: Basis-invariant Order-3 tomography benchmark (Class I vs Class II) across
          d7_at_q6_7 & d5_at_q4_7 (X/Z x r50/r70) + SOTA p_ijk comparison + C_distant_ctrl.
  Part 3: Exact Order-4 (w_1234 & G^2_XOR3 / dd-XOR3) decomposition of data-qubit diamonds
          (D1 same-round, D2_fwd/D2_rev cross-round X->Z vs Z->X), ancilla stars (D3),
          and D4 distant 4-node negative controls, with 3-vs-4-body attribution & bootstrap.
  Part 4: Persistent single-stabilizer multi-round leakage hotspots (A1, A2, A4 4-round).
"""

from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.stats import chi2, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vault_guard  # noqa: E402
import weft_qec_core as wc  # noqa: E402
import willow_io as wio  # noqa: E402
import v02_willow_dev_probe as vp  # noqa: E402

RESULTS_PATH = (
    Path(__file__).resolve().parents[1] / "results" / "v03_willow_hyperedge_tomography.json"
)


# ---------------------------------------------------------------------------
# Fast 4-Node Stratified Table Builder & Single-Quad Shot Arrays
# ---------------------------------------------------------------------------

def build_single_dataset_tables_4(
    Z_3d: np.ndarray,
    quads: Sequence[Dict[str, object]],
    t_starts: Sequence[int],
    n_time_blocks: int = 4,
    act_edges: np.ndarray = vp.ACT_EDGES,
    chunk_rows: int = 100_000,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build stratified (M_quads, S_max, 16) and unstratified (M_quads, 1, 16) tables."""
    n_shots, _, n_stab = Z_3d.shape
    W = len(t_starts)
    n_rows = n_shots * W
    t_arr = np.array(t_starts, dtype=np.int64)
    n_act_bins = int(act_edges.size) + 1

    Z_dt = [
        np.ascontiguousarray(Z_3d[:, t_arr + dt, :].transpose(2, 0, 1).reshape(n_stab, n_rows))
        for dt in range(4)
    ]
    win_flat = np.ascontiguousarray(
        (
            Z_dt[0].astype(np.float32)
            + Z_dt[1].astype(np.float32)
            + Z_dt[2].astype(np.float32)
            + Z_dt[3].astype(np.float32)
        ).T
    )
    tb_flat = np.repeat((np.arange(n_shots) * n_time_blocks) // n_shots, W).astype(np.int32)

    uniq_rems: List[np.ndarray] = []
    rem_groups: List[List[int]] = []
    rem_to_uid: Dict[Tuple[int, ...], int] = {}
    for idx_q, q in enumerate(quads):
        rem_arr = np.asarray(q["rem_stabs"], dtype=np.int64)
        key = tuple(rem_arr.tolist())
        uid = rem_to_uid.get(key)
        if uid is None:
            uid = len(uniq_rems)
            rem_to_uid[key] = uid
            uniq_rems.append(rem_arr)
            rem_groups.append([])
        rem_groups[uid].append(idx_q)

    luts: List[np.ndarray] = []
    for rem_arr in uniq_rems:
        denom = float(4 * rem_arr.size)
        ks = np.arange(4 * rem_arr.size + 1, dtype=np.float64)
        luts.append(np.searchsorted(act_edges, ks / denom, side="right").astype(np.int32))

    n_uniq = len(uniq_rems)
    R_full = np.zeros((n_stab, n_uniq), dtype=np.float32)
    for u, rem_arr in enumerate(uniq_rems):
        R_full[rem_arr, u] = 1.0

    M_tot = len(quads)
    S_max = n_time_blocks * n_act_bins
    tabs = np.zeros((M_tot, S_max, 16), dtype=np.int64)

    for r0 in range(0, n_rows, chunk_rows):
        r1 = min(n_rows, r0 + chunk_rows)
        win_c = win_flat[r0:r1]
        tb_offset = tb_flat[r0:r1] * n_act_bins
        for u0 in range(0, n_uniq, 64):
            u1 = min(n_uniq, u0 + 64)
            sums = np.rint(win_c @ R_full[:, u0:u1]).astype(np.int32)
            for u in range(u0, u1):
                st_u16 = (tb_offset + luts[u][sums[:, u - u0]]) * 16
                for idx_q in rem_groups[u]:
                    (si, dti), (sj, dtj), (sk, dtk), (sl, dtl) = quads[idx_q]["nodes"]
                    b_q = (
                        (Z_dt[dti][si, r0:r1].astype(np.int32) << 3)
                        | (Z_dt[dtj][sj, r0:r1].astype(np.int32) << 2)
                        | (Z_dt[dtk][sk, r0:r1].astype(np.int32) << 1)
                        | Z_dt[dtl][sl, r0:r1].astype(np.int32)
                    )
                    tabs[idx_q] += np.bincount(st_u16 + b_q, minlength=S_max * 16).reshape(S_max, 16)

    un = tabs.sum(axis=1, keepdims=True)
    return tabs, un


def exact_dem_weights(
    mechanisms: Sequence[Tuple[float, Tuple[int, ...]]],
    det_map: np.ndarray,
    motifs: Sequence[Dict[str, object]],
    t0: int = 10,
) -> np.ndarray:
    """Compute exact theoretical w_S = sum_{m: S subset supp(m)} -0.5 * ln(1 - 2 p_m)."""
    inv: Dict[int, List[Tuple[float, frozenset]]] = {}
    for p, tgts in mechanisms:
        s = frozenset(tgts)
        for d in s:
            inv.setdefault(d, []).append((p, s))

    out = np.zeros(len(motifs), dtype=np.float64)
    for idx, m in enumerate(motifs):
        ds = [int(det_map[t0 + dt, s]) for s, dt in m["nodes"]]
        d0 = ds[0]
        rest = ds[1:]
        tot = 0.0
        for p, supp in inv.get(d0, ()):
            if all(d in supp for d in rest):
                tot += -0.5 * math.log(max(1.0 - 2.0 * p, 1e-12))
        out[idx] = tot
    return out


# ---------------------------------------------------------------------------
# Part 1: circuit_ideal.stim Schedule & Plaquettes
# ---------------------------------------------------------------------------

def parse_circuit_schedule(patch: str, basis: str, rnd: str) -> Dict[str, object]:
    """Parse QUBIT_COORDS, X/Z stabilizer types, and CZ gate layers from circuit_ideal.stim."""
    run_dir = wio.WILLOW_DEV_DIR / patch / basis / rnd
    vault_guard.assert_dev_only(run_dir)
    text = (run_dir / "circuit_ideal.stim").read_text(encoding="utf-8")

    # Also inspect opposite basis at r50 if available so we distinguish X vs Z plaquettes directly
    other_basis = "Z" if basis == "X" else "X"
    other_path = wio.WILLOW_DEV_DIR / patch / other_basis / rnd / "circuit_ideal.stim"
    other_text = other_path.read_text(encoding="utf-8") if other_path.exists() else ""

    qcoords: Dict[int, Tuple[float, float]] = {}
    for ln in text.splitlines():
        s = ln.strip()
        if s.startswith("QUBIT_COORDS("):
            inner, rest = s[len("QUBIT_COORDS(") :].split(")", 1)
            x, y = [float(v.strip()) for v in inner.split(",")]
            qcoords[int(rest.strip())] = (x, y)

    def _t0_det_xys(stim_txt: str) -> List[Tuple[float, float]]:
        out = []
        for ln in stim_txt.splitlines():
            s = ln.strip()
            if s.startswith("DETECTOR("):
                inner = s[len("DETECTOR(") :].split(")", 1)[0]
                parts = [float(v.strip()) for v in inner.split(",")]
                if len(parts) >= 3 and int(round(parts[2])) == 0:
                    out.append((parts[0], parts[1]))
        return out

    x_init_xys = set(_t0_det_xys(text if basis == "X" else other_text))
    z_init_xys = set(_t0_det_xys(text if basis == "Z" else other_text))

    # Extract gates in round 0 up to first REPEAT or M
    cz_layers: List[List[Tuple[int, int]]] = []
    h_between_cz: List[int] = []
    seen_cz = 0
    for ln in text.splitlines():
        s = ln.strip()
        if s.startswith("REPEAT "):
            break
        if s.startswith("CZ "):
            toks = [int(v) for v in s.split()[1:]]
            pairs = [(toks[i], toks[i + 1]) for i in range(0, len(toks), 2)]
            cz_layers.append(pairs)
            seen_cz += 1
        elif s.startswith("H ") and seen_cz >= 1 and seen_cz < 4:
            h_between_cz.append(len(s.split()) - 1)
        elif s.startswith("M "):
            break

    # Identify ancilla qubits vs data qubits from coordinate parity and CZ neighbors
    xy_to_q = {xy: q for q, xy in qcoords.items()}
    data_q = {q for q, (x, y) in qcoords.items() if (int(round(x + y)) % 2) == 1}
    anc_q = {q for q in qcoords if q not in data_q}

    # Check exact plaquette rule for bulk detectors
    bulk_run = vp.build_bulk_tensor(wio.load_willow_dev_run(patch, basis, rnd, prior="rl_optimized"))
    bulk_xys = [(float(c[0]), float(c[1])) for c in bulk_run["xy"]]
    stab_types: Dict[Tuple[float, float], str] = {}
    rule_matches = 0
    for xy in bulk_xys:
        if xy in x_init_xys and xy not in z_init_xys:
            tp = "X"
        elif xy in z_init_xys and xy not in x_init_xys:
            tp = "Z"
        else:
            tp = "X" if (int(round(xy[0])) % 2 == 1 and int(round(xy[1])) % 2 == 1) else "Z"
        stab_types[xy] = tp
        par_tp = "X" if (int(round(xy[0])) % 2 == 1 and int(round(xy[1])) % 2 == 1) else "Z"
        if tp == par_tp:
            rule_matches += 1

    # Verify CZ simultaneity & map data_xy -> (stab_xy, layer_idx)
    data_to_stabs: Dict[Tuple[float, float], List[Tuple[Tuple[float, float], str, int]]] = defaultdict(list)
    layer_stats = []
    for li, pairs in enumerate(cz_layers):
        n_x, n_z = 0, 0
        for q1, q2 in pairs:
            if q1 in anc_q and q2 in data_q:
                aq, dq = q1, q2
            elif q2 in anc_q and q1 in data_q:
                aq, dq = q2, q1
            else:
                continue
            axy = qcoords[aq]
            dxy = qcoords[dq]
            if axy in stab_types:
                tp = stab_types[axy]
                if tp == "X":
                    n_x += 1
                else:
                    n_z += 1
                data_to_stabs[dxy].append((axy, tp, li))
        layer_stats.append({"layer": li, "n_cz_pairs": len(pairs), "n_X_stab": n_x, "n_Z_stab": n_z})

    return {
        "patch": patch,
        "n_qubits": len(qcoords),
        "n_data_qubits": len(data_q),
        "n_ancilla_qubits": len(anc_q),
        "n_bulk_detectors": len(bulk_xys),
        "n_x_init_detectors": len(x_init_xys),
        "n_z_init_detectors": len(z_init_xys),
        "odd_odd_is_X_matches": f"{rule_matches}/{len(bulk_xys)}",
        "h_data_between_cz_layers": h_between_cz,
        "cz_layers": layer_stats,
        "stab_types": stab_types,
        "data_to_stabs": {str(k): [{"stab": list(st), "type": tp, "cz_layer": li} for st, tp, li in v] for k, v in data_to_stabs.items() if len(v) == 4},
        "_data_to_stabs_raw": {k: v for k, v in data_to_stabs.items() if len(v) == 4},
    }


# ---------------------------------------------------------------------------
# Part 2: Order-3 Tomography Benchmark (Class I vs Class II, SOTA vs Dual-WEFT)
# ---------------------------------------------------------------------------

def _naive_pijk_est(counts_8: np.ndarray) -> np.ndarray:
    """Naive SOTA plug-in excess correlation Delta_3 / (p_i p_j p_k) / marginal moment."""
    n = counts_8.astype(np.float64)
    N = np.maximum(n.sum(axis=-1, keepdims=True), 1.0)
    p = n / N
    pi = p[:, [4, 5, 6, 7]].sum(axis=1)
    pj = p[:, [2, 3, 6, 7]].sum(axis=1)
    pk = p[:, [1, 3, 5, 7]].sum(axis=1)
    pij = p[:, [6, 7]].sum(axis=1)
    pik = p[:, [5, 7]].sum(axis=1)
    pjk = p[:, [3, 7]].sum(axis=1)
    pijk = p[:, 7]
    # Standard connected 3-point cumulant kappa_ijk = E[(Xi-pi)(Xj-pj)(Xk-pk)]
    kappa = pijk - pi * pjk - pj * pik - pk * pij + 2.0 * pi * pj * pk
    return kappa


def analyze_part2(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== PART 2: Basis-Invariant Order-3 Tomography (d7 & d5, Class I vs Class II) ===")
    out: Dict[str, object] = {}

    for patch in ("d7_at_q6_7", "d5_at_q4_7"):
        runs = [(patch, "X", "r50"), (patch, "Z", "r50"), (patch, "X", "r70"), (patch, "Z", "r70")]
        # Verify DEV only
        for r in runs:
            vault_guard.assert_dev_only(f"{r[0]}/{r[1]}/{r[2]}")

        ref = wio.load_willow_dev_run(patch, "X", "r50", prior="rl_optimized")
        ref_si = wio.load_willow_dev_run(patch, "X", "r50", prior="si1000")
        b_ref = vp.build_bulk_tensor(ref)
        xy = b_ref["xy"]
        dists = b_ref["dists"]

        motifs = vp.enumerate_motifs(xy, dists)
        # Add B2_rev_t10 for every B2_spatiotemp_t01
        b2_list = [m for m in motifs if m["family"] == "B2_spatiotemp_t01"]
        for m in b2_list:
            (i, _), (j, _), (k, _) = m["nodes"]
            motifs.append({"family": "B2_rev_t10", "nodes": ((i, 1), (j, 1), (k, 0)), "rem_stabs": m["rem_stabs"]})

        M_tot = len(motifs)
        crit_g2 = float(chi2.ppf(1.0 - 0.05 / M_tot, df=1))
        w_si_th = exact_dem_weights(ref_si["mechanisms"], b_ref["det_map"], motifs, t0=10)
        w_rlx_th = exact_dem_weights(ref["mechanisms"], b_ref["det_map"], motifs, t0=10)

        run_stats = {}
        for _, basis, rnd in runs:
            rk = f"{basis}/{rnd}"
            r_rl = wio.load_willow_dev_run(patch, basis, rnd, prior="rl_optimized")
            r_si = wio.load_willow_dev_run(patch, basis, rnd, prior="si1000")
            bulk = vp.build_bulk_tensor(r_rl)
            assert np.allclose(bulk["xy"], xy), f"xy mismatch on {patch}/{rk}"
            t_st = list(range(2, len(bulk["bulk_ts"]) - 3, 4))

            tabs_hw, un_hw = vp.build_single_dataset_tables(bulk["Z_hw_3d"], motifs, t_st)
            # Pooled 1-sample XOR2
            g2_1s, z_1s, w_1s = wc.xor2_g2_1sample_batch(un_hw[:, 0, :])
            # Naive SOTA kappa_ijk
            kappa_hw = _naive_pijk_est(un_hw[:, 0, :])

            rec = {
                "w_hw": w_1s,
                "g2_1s": g2_1s,
                "z_1s": z_1s,
                "kappa_hw": kappa_hw,
                "w_rl_th": exact_dem_weights(r_rl["mechanisms"], bulk["det_map"], motifs, t0=10),
            }

            # For r50 runs, also compute 2-sample dd-XOR2 vs SI1000 & RL_DEM
            if rnd == "r50":
                Z_si_3d = wio.sample_dem_shots(r_si["mechanisms"], r_si["n_det"], 100_000, rng)[:, bulk["det_map"]]
                Z_rl_3d = wio.sample_dem_shots(r_rl["mechanisms"], r_rl["n_det"], 100_000, rng)[:, bulk["det_map"]]
                tabs_si, un_si = vp.build_single_dataset_tables(Z_si_3d, motifs, t_st)
                tabs_rl, un_rl = vp.build_single_dataset_tables(Z_rl_3d, motifs, t_st)
                res_dd_si = wc.dd_xor2_stratified_batch(tabs_hw, tabs_si, refine_top_k=192)
                res_dd_rl = wc.dd_xor2_stratified_batch(tabs_hw, tabs_rl, refine_top_k=192)
                z_wald_si, _ = wc.baseline_plugin_pijk_marginal_wald_dd(un_hw, un_si)
                rec["dd_si_g2"] = res_dd_si["g2"]
                rec["dd_rl_g2"] = res_dd_rl["g2"]
                rec["wald_si_z"] = z_wald_si
            run_stats[rk] = rec

        # Cross-basis & cross-run correlations separately for Class I (w_SI > 0) and Class II (w_SI == 0)
        fams = np.array([m["family"] for m in motifs])
        pairs_cmp = [
            ("X_vs_Z_r50", "X/r50", "Z/r50"),
            ("X_vs_Z_r70", "X/r70", "Z/r70"),
            ("X_r50_vs_r70", "X/r50", "X/r70"),
            ("Z_r50_vs_r70", "Z/r50", "Z/r70"),
        ]
        corrs = {}
        for fam in ("B1_spatial_t0", "B2_spatiotemp_t01", "B2_rev_t10"):
            for cls_name, cmask in (("ClassI_SI_gt0", (fams == fam) & (w_si_th > 1e-9)), ("ClassII_SI_eq0", (fams == fam) & (w_si_th <= 1e-9))):
                if int(cmask.sum()) < 5:
                    continue
                k_name = f"{fam}__{cls_name}"
                corrs[k_name] = {
                    "n_motifs": int(cmask.sum()),
                    "mean_w_si": round(float(w_si_th[cmask].mean()), 6),
                    "mean_w_hw_X50": round(float(run_stats["X/r50"]["w_hw"][cmask].mean()), 6),
                    "mean_w_hw_Z50": round(float(run_stats["Z/r50"]["w_hw"][cmask].mean()), 6),
                    "hits_1s_X50": int((run_stats["X/r50"]["g2_1s"][cmask] > crit_g2).sum()),
                    "hits_1s_Z50": int((run_stats["Z/r50"]["g2_1s"][cmask] > crit_g2).sum()),
                    "hits_1s_X70": int((run_stats["X/r70"]["g2_1s"][cmask] > crit_g2).sum()),
                    "hits_dd_si_X50": int((run_stats["X/r50"]["dd_si_g2"][cmask] > crit_g2).sum()),
                    "hits_dd_rl_X50": int((run_stats["X/r50"]["dd_rl_g2"][cmask] > crit_g2).sum()),
                }
                for pname, r1, r2 in pairs_cmp:
                    a = run_stats[r1]["w_hw"][cmask]
                    b = run_stats[r2]["w_hw"][cmask]
                    ka = run_stats[r1]["kappa_hw"][cmask]
                    kb = run_stats[r2]["kappa_hw"][cmask]
                    corrs[k_name][pname] = {
                        "weft_pearson_r": round(float(np.corrcoef(a, b)[0, 1]), 4),
                        "weft_spearman_rho": round(float(spearmanr(a, b).statistic), 4),
                        "sota_kappa_pearson_r": round(float(np.corrcoef(ka, kb)[0, 1]), 4),
                        "rl_dem_pearson_r": round(float(np.corrcoef(run_stats[r1]["w_rl_th"][cmask], run_stats[r2]["w_rl_th"][cmask])[0, 1]), 4),
                    }

        c_mask = (fams == "C_distant_ctrl")
        ctrl_summary = {
            "n_ctrl": int(c_mask.sum()),
            "crit_g2": round(crit_g2, 2),
            "hits_1s_X50": int((run_stats["X/r50"]["g2_1s"][c_mask] > crit_g2).sum()),
            "hits_1s_Z50": int((run_stats["Z/r50"]["g2_1s"][c_mask] > crit_g2).sum()),
            "hits_dd_si_X50": int((run_stats["X/r50"]["dd_si_g2"][c_mask] > crit_g2).sum()),
            "hits_dd_rl_X50": int((run_stats["X/r50"]["dd_rl_g2"][c_mask] > crit_g2).sum()),
            "hits_wald_si_X50": int((np.abs(run_stats["X/r50"]["wald_si_z"][c_mask]) > math.sqrt(crit_g2)).sum()),
        }
        out[patch] = {"crit_g2": round(crit_g2, 2), "controls": ctrl_summary, "class_correlations": corrs}

        print(f"  [{patch}] Controls (n={ctrl_summary['n_ctrl']}, crit={crit_g2:.2f}): 1s_X50={ctrl_summary['hits_1s_X50']}, dd_SI_X50={ctrl_summary['hits_dd_si_X50']}, dd_RL_X50={ctrl_summary['hits_dd_rl_X50']}, wald_SI_X50={ctrl_summary['hits_wald_si_X50']}")
        for k_name, d in corrs.items():
            xz = d["X_vs_Z_r50"]
            xx = d["X_r50_vs_r70"]
            print(
                f"    {k_name:<34s} (n={d['n_motifs']:>3d}): mean_SI={d['mean_w_si']:.5f}, HW_X50={d['mean_w_hw_X50']:.5f} | "
                f"X<->Z r: WEFT={xz['weft_pearson_r']:+.4f} vs SOTA_k={xz['sota_kappa_pearson_r']:+.4f} vs RL={xz['rl_dem_pearson_r']:+.4f} | "
                f"X50<->X70 WEFT r={xx['weft_pearson_r']:+.4f}"
            )
    return out


# ---------------------------------------------------------------------------
# Part 3: Exact Order-4 Diamond / Star / Collinear Decomposition
# ---------------------------------------------------------------------------

def enumerate_quads(
    xy: np.ndarray,
    dists: np.ndarray,
    sched: Dict[str, object],
    b1_collinear_triples: Sequence[Tuple[int, int, int]],
) -> List[Dict[str, object]]:
    """Enumerate D1, D2_fwd/rev (XZ & ZX), D3_anc_star, D3_collinear, and D4_distant_ctrl4."""
    n_stab = xy.shape[0]
    xy_to_s = {(float(xy[s, 0]), float(xy[s, 1])): s for s in range(n_stab)}
    stab_types = sched["stab_types"]
    quads: List[Dict[str, object]] = []

    # D1 & D2: 4-stabilizer diamonds around bulk data qubits
    for dxy, st_list in sorted(sched["_data_to_stabs_raw"].items()):
        x_stabs = sorted([xy_to_s[st] for st, tp, _ in st_list if tp == "X"])
        z_stabs = sorted([xy_to_s[st] for st, tp, _ in st_list if tp == "Z"])
        if len(x_stabs) != 2 or len(z_stabs) != 2:
            continue
        x1, x2 = x_stabs
        z1, z2 = z_stabs
        layers_x = [li for st, tp, li in st_list if tp == "X"]
        layers_z = [li for st, tp, li in st_list if tp == "Z"]
        meta_base = {"data_xy": list(dxy), "layers_x": layers_x, "layers_z": layers_z}
        # D1: same-round diamond
        quads.append({"family": "D1_diamond_t0", "nodes": ((x1, 0), (x2, 0), (z1, 0), (z2, 0)), **meta_base})
        # D2 forward: X@t0 -> Z@t1 and Z@t0 -> X@t1
        quads.append({"family": "D2_fwd_XZ_0011", "nodes": ((x1, 0), (x2, 0), (z1, 1), (z2, 1)), **meta_base})
        quads.append({"family": "D2_fwd_ZX_0011", "nodes": ((z1, 0), (z2, 0), (x1, 1), (x2, 1)), **meta_base})
        # D2 reverse: X@t1 -> Z@t0 and Z@t1 -> X@t0
        quads.append({"family": "D2_rev_XZ_1100", "nodes": ((x1, 1), (x2, 1), (z1, 0), (z2, 0)), **meta_base})
        quads.append({"family": "D2_rev_ZX_1100", "nodes": ((z1, 1), (z2, 1), (x1, 0), (x2, 0)), **meta_base})

    # D3_anc_star: center ancilla + 3 orthogonal/diagonal neighbors around bulk ancilla
    for s in range(n_stab):
        diag_nbrs = [sp for sp in range(n_stab) if abs(dists[s, sp] - math.sqrt(2.0)) < 0.1]
        if len(diag_nbrs) == 4:
            # Pick center + 3 neighbors (first 3) and also test all 4 neighbors
            quads.append({"family": "D3_anc_4nbr_ring", "nodes": tuple((sp, 0) for sp in diag_nbrs), "center": s})

    # D3_collinear_quad: each collinear B1 triple (i, j, k) + closest 4th neighbor l around middle node
    for i, j, k in b1_collinear_triples:
        used = {i, j, k}
        # Find middle node (distance sqrt(2) to both others)
        mid = j if abs(dists[i, k] - 2.0 * math.sqrt(2.0)) < 0.1 else (i if abs(dists[j, k] - 2.0 * math.sqrt(2.0)) < 0.1 else k)
        cands = [sp for sp in range(n_stab) if sp not in used and abs(dists[mid, sp] - math.sqrt(2.0)) < 0.1]
        if not cands:
            cands = [sp for sp in range(n_stab) if sp not in used and dists[mid, sp] <= 2.1]
        if cands:
            quads.append({"family": "D3_collinear_quad", "nodes": ((i, 0), (j, 0), (k, 0), (cands[0], 0)), "b1_nodes": (i, j, k)})

    # D4_distant_ctrl4: 100 distant 4-stabilizer controls (all pairwise d >= 4.0)
    rng4 = np.random.default_rng(54321)
    far4 = []
    # Sample systematically via random rejection so it is fast and deterministic
    attempts = 0
    seen4 = set()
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
        if idx4 % 2 == 0:
            nodes = ((q4[0], 0), (q4[1], 0), (q4[2], 0), (q4[3], 0))
        else:
            nodes = ((q4[0], 0), (q4[1], 0), (q4[2], 1), (q4[3], 1))
        quads.append({"family": "D4_distant_ctrl4", "nodes": nodes})

    # Attach strictly disjoint remote stabilizer mask (min_d >= 4.0, fallback >= 3.0)
    for q in quads:
        used = {s for s, _ in q["nodes"]}
        min_d = np.min(dists[:, sorted(used)], axis=1)
        rem = np.where(min_d >= 4.0)[0]
        if rem.size < 6:
            rem = np.where(min_d >= 3.0)[0]
        if rem.size < 2:
            rem = np.array([s for s in range(n_stab) if s not in used], dtype=np.int64)
        q["rem_stabs"] = rem.astype(np.int64)

    return quads


def _build_single_quad_shot_arrays(
    Z_3d: np.ndarray,
    quad: Dict[str, object],
    t_starts: Sequence[int],
    n_time_blocks: int = 4,
    act_edges: np.ndarray = vp.ACT_EDGES,
) -> Tuple[np.ndarray, np.ndarray]:
    """Per-shot (n_shots, W) stratum and 16-cell arrays for shot-cluster bootstrap."""
    n_shots = Z_3d.shape[0]
    W = len(t_starts)
    t_arr = np.array(t_starts, dtype=np.int64)
    n_act_bins = int(act_edges.size) + 1
    (si, dti), (sj, dtj), (sk, dtk), (sl, dtl) = quad["nodes"]
    rem = quad["rem_stabs"]
    denom = float(4 * rem.size)
    w_sum = np.zeros((n_shots, W), dtype=np.int32)
    for dt in range(4):
        w_sum += Z_3d[:, t_arr + dt, :][:, :, rem].sum(axis=2, dtype=np.int32)
    tb = ((np.arange(n_shots) * n_time_blocks) // n_shots)[:, None]
    st = tb * n_act_bins + np.searchsorted(act_edges, w_sum / denom, side="right").astype(np.int32)
    bq = (
        (Z_3d[:, t_arr + dti, si].astype(np.int64) << 3)
        | (Z_3d[:, t_arr + dtj, sj].astype(np.int64) << 2)
        | (Z_3d[:, t_arr + dtk, sk].astype(np.int64) << 1)
        | Z_3d[:, t_arr + dtl, sl].astype(np.int64)
    )
    return st, bq


def analyze_part3(sched_d7: Dict[str, object], rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== PART 3: Exact Order-4 (w1234 & G2_XOR3 / dd-XOR3) Decomposition (d7_at_q6_7) ===")
    patch = "d7_at_q6_7"
    run_x50 = wio.load_willow_dev_run(patch, "X", "r50", prior="rl_optimized")
    run_z50 = wio.load_willow_dev_run(patch, "Z", "r50", prior="rl_optimized")
    run_x70 = wio.load_willow_dev_run(patch, "X", "r70", prior="rl_optimized")
    run_z70 = wio.load_willow_dev_run(patch, "Z", "r70", prior="rl_optimized")
    run_si = wio.load_willow_dev_run(patch, "X", "r50", prior="si1000")

    bx50 = vp.build_bulk_tensor(run_x50)
    bz50 = vp.build_bulk_tensor(run_z50)
    bx70 = vp.build_bulk_tensor(run_x70)
    bz70 = vp.build_bulk_tensor(run_z70)
    xy = bx50["xy"]
    dists = bx50["dists"]

    # Enumerate Order-3 motifs and identify doubly-forbidden B2 + collinear B1 Class II
    motifs3 = vp.enumerate_motifs(xy, dists)
    w_si_3 = exact_dem_weights(run_si["mechanisms"], bx50["det_map"], motifs3, t0=10)
    b1_collinear = []
    b2_c2 = []
    for idx, m in enumerate(motifs3):
        if m["family"] == "B1_spatial_t0" and w_si_3[idx] <= 1e-9:
            (i, _), (j, _), (k, _) = m["nodes"]
            ds = sorted([dists[i, j], dists[i, k], dists[j, k]])
            if abs(ds[0] - math.sqrt(2.0)) < 0.1 and abs(ds[1] - math.sqrt(2.0)) < 0.1 and abs(ds[2] - 2.0 * math.sqrt(2.0)) < 0.1:
                b1_collinear.append((i, j, k))
        elif m["family"] == "B2_spatiotemp_t01" and w_si_3[idx] <= 1e-9:
            b2_c2.append(m)

    b2_rev = [{"family": "B2_rev", "nodes": ((m["nodes"][0][0], 1), (m["nodes"][1][0], 1), (m["nodes"][2][0], 0)), "rem_stabs": m["rem_stabs"]} for m in b2_c2]
    w_si_b2rev = exact_dem_weights(run_si["mechanisms"], bx50["det_map"], b2_rev, t0=10)
    b2_doubly_forbidden = [m for k, m in enumerate(b2_c2) if w_si_b2rev[k] <= 1e-9]

    # Enumerate Order-4 quads
    quads = enumerate_quads(xy, dists, sched_d7, b1_collinear)
    M4 = len(quads)
    crit4 = float(chi2.ppf(1.0 - 0.05 / M4, df=1))
    w4_si_th = exact_dem_weights(run_si["mechanisms"], bx50["det_map"], quads, t0=10)
    w4_rlx_th = exact_dem_weights(run_x50["mechanisms"], bx50["det_map"], quads, t0=10)

    t_st50 = list(range(2, len(bx50["bulk_ts"]) - 3, 4))
    t_st70 = list(range(2, len(bx70["bulk_ts"]) - 3, 4))

    tabs4_x50, un4_x50 = build_single_dataset_tables_4(bx50["Z_hw_3d"], quads, t_st50)
    tabs4_z50, un4_z50 = build_single_dataset_tables_4(bz50["Z_hw_3d"], quads, t_st50)
    tabs4_x70, un4_x70 = build_single_dataset_tables_4(bx70["Z_hw_3d"], quads, t_st70)
    tabs4_z70, un4_z70 = build_single_dataset_tables_4(bz70["Z_hw_3d"], quads, t_st70)

    Z_si_3d = wio.sample_dem_shots(run_si["mechanisms"], run_si["n_det"], 100_000, rng)[:, bx50["det_map"]]
    Z_rl_3d = wio.sample_dem_shots(run_x50["mechanisms"], run_x50["n_det"], 100_000, rng)[:, bx50["det_map"]]
    tabs4_si, _ = build_single_dataset_tables_4(Z_si_3d, quads, t_st50)
    tabs4_rl, _ = build_single_dataset_tables_4(Z_rl_3d, quads, t_st50)

    g2_4_x50, z_4_x50, w4_x50 = wc.xor3_g2_1sample_batch(un4_x50[:, 0, :])
    g2_4_z50, z_4_z50, w4_z50 = wc.xor3_g2_1sample_batch(un4_z50[:, 0, :])
    g2_4_x70, z_4_x70, w4_x70 = wc.xor3_g2_1sample_batch(un4_x70[:, 0, :])
    g2_4_z70, z_4_z70, w4_z70 = wc.xor3_g2_1sample_batch(un4_z70[:, 0, :])

    dd4_si = wc.dd_xor3_stratified_batch(tabs4_x50, tabs4_si, refine_top_k=128)
    dd4_rl = wc.dd_xor3_stratified_batch(tabs4_x50, tabs4_rl, refine_top_k=128)

    fams4 = np.array([q["family"] for q in quads])
    fam_summary = {}
    for fam in sorted(set(fams4)):
        fm = (fams4 == fam)
        rec = {
            "n_quads": int(fm.sum()),
            "w4_si_mean": round(float(w4_si_th[fm].mean()), 6),
            "w4_rl_mean": round(float(w4_rlx_th[fm].mean()), 6),
            "w4_hw_X50_mean": round(float(w4_x50[fm].mean()), 6),
            "w4_hw_Z50_mean": round(float(w4_z50[fm].mean()), 6),
            "w4_hw_X70_mean": round(float(w4_x70[fm].mean()), 6),
            "w4_hw_Z70_mean": round(float(w4_z70[fm].mean()), 6),
            "hits_1s_X50": int((g2_4_x50[fm] > crit4).sum()),
            "hits_1s_Z50": int((g2_4_z50[fm] > crit4).sum()),
            "hits_1s_X70": int((g2_4_x70[fm] > crit4).sum()),
            "hits_1s_Z70": int((g2_4_z70[fm] > crit4).sum()),
            "max_g2_1s_X50": round(float(g2_4_x50[fm].max()), 2),
            "hits_dd_si_X50": int((dd4_si["g2"][fm] > crit4).sum()),
            "hits_dd_rl_X50": int((dd4_rl["g2"][fm] > crit4).sum()),
            "max_dd_rl_g2": round(float(dd4_rl["g2"][fm].max()), 2),
        }
        if int(fm.sum()) >= 5:
            rec["corr_XZ_r50"] = round(float(np.corrcoef(w4_x50[fm], w4_z50[fm])[0, 1]), 4)
            rec["corr_X50_X70"] = round(float(np.corrcoef(w4_x50[fm], w4_x70[fm])[0, 1]), 4)
        fam_summary[fam] = rec
        print(
            f"  {fam:<20s} (n={rec['n_quads']:>3d}): SI={rec['w4_si_mean']:+.5f}, HW_X50={rec['w4_hw_X50_mean']:+.5f}, HW_Z50={rec['w4_hw_Z50_mean']:+.5f} | "
            f"1s_hits(X50/Z50/X70)={rec['hits_1s_X50']}/{rec['hits_1s_Z50']}/{rec['hits_1s_X70']} | "
            f"dd_SI={rec['hits_dd_si_X50']}, dd_RL={rec['hits_dd_rl_X50']} (max={rec['max_g2_1s_X50']:.1f})"
        )

    # Exact 3-vs-4-Body Attribution on top 15 doubly-forbidden B2 hits & top 10 collinear B1 hits
    _, u_b2_x50 = vp.build_single_dataset_tables(bx50["Z_hw_3d"], b2_doubly_forbidden, t_st50)
    _, u_b2_z50 = vp.build_single_dataset_tables(bz50["Z_hw_3d"], b2_doubly_forbidden, t_st50)
    _, u_b2_x70 = vp.build_single_dataset_tables(bx70["Z_hw_3d"], b2_doubly_forbidden, t_st70)
    g2_b2_x50, z_b2_x50, w3_b2_x50 = wc.xor2_g2_1sample_batch(u_b2_x50[:, 0, :])
    _, _, w3_b2_z50 = wc.xor2_g2_1sample_batch(u_b2_z50[:, 0, :])
    _, _, w3_b2_x70 = wc.xor2_g2_1sample_batch(u_b2_x70[:, 0, :])

    # Map set of unordered nodes -> list of D2_fwd quad indices
    d2_lookup: Dict[frozenset, int] = {}
    for q_idx, q in enumerate(quads):
        if q["family"] in ("D2_fwd_XZ_0011", "D2_fwd_ZX_0011"):
            d2_lookup[frozenset(q["nodes"])] = q_idx

    top15_b2_idx = np.argsort(-g2_b2_x50)[:15]
    b2_attribution = []
    S_max4 = 4 * vp.N_ACT_BINS
    print("\n  --- Top 15 Doubly-Forbidden B2 3-vs-4-Body Attribution ---")
    for b_idx in top15_b2_idx:
        m = b2_doubly_forbidden[int(b_idx)]
        m_set = frozenset(m["nodes"])
        # Find enclosing D2_fwd diamond(s) containing all 3 nodes of m
        enc = [q_idx for q_set, q_idx in d2_lookup.items() if m_set.issubset(q_set)]
        best_q = max(enc, key=lambda qi: float(abs(w4_x50[qi]))) if enc else None
        row = {
            "b2_nodes": m["nodes"],
            "b2_xy": [xy[s].tolist() for s, _ in m["nodes"]],
            "w123_eff_X50": round(float(w3_b2_x50[b_idx]), 6),
            "g2_3body_X50": round(float(g2_b2_x50[b_idx]), 2),
            "w123_eff_Z50": round(float(w3_b2_z50[b_idx]), 6),
            "w123_eff_X70": round(float(w3_b2_x70[b_idx]), 6),
        }
        if best_q is not None:
            w4_val = float(w4_x50[best_q])
            w3_eff = float(w3_b2_x50[b_idx])
            w3_pure = w3_eff - w4_val
            frac4 = w4_val / w3_eff if abs(w3_eff) > 1e-9 else 0.0

            # B=200 shot-cluster bootstrap on enclosing quad
            st4, bq4 = _build_single_quad_shot_arrays(bx50["Z_hw_3d"], quads[best_q], t_st50)
            boot_c16 = np.zeros((200, 16), dtype=np.float64)
            n_sh = bx50["Z_hw_3d"].shape[0]
            for br in range(200):
                ih = rng.integers(0, n_sh, size=n_sh)
                boot_c16[br] = np.bincount(bq4[ih].ravel(), minlength=16)
            _, w4_boot_reps = wc.xor_dem_w1234_plugin(boot_c16, pseudocount=0.5)
            _, _, w4_boot_vals = wc.xor3_g2_1sample_batch(boot_c16)
            se_boot4 = float(np.std(w4_boot_vals, ddof=1))
            z_boot4 = float(w4_val / max(se_boot4, 1e-12))

            row.update({
                "enclosing_family": quads[best_q]["family"],
                "data_qubit_xy": quads[best_q]["data_xy"],
                "w1234_X50": round(w4_val, 6),
                "w1234_Z50": round(float(w4_z50[best_q]), 6),
                "w1234_X70": round(float(w4_x70[best_q]), 6),
                "w1234_Z70": round(float(w4_z70[best_q]), 6),
                "g2_4body_X50": round(float(g2_4_x50[best_q]), 2),
                "z_boot_1234": round(z_boot4, 2),
                "w123_pure": round(w3_pure, 6),
                "frac_explained_by_4body": round(frac4, 3),
            })
            print(
                f"    {row['b2_nodes']} dq={row['data_qubit_xy']} ({quads[best_q]['family'][:9]}): "
                f"w123_eff={w3_eff:+.5f} (G2={row['g2_3body_X50']:.1f}) -> w1234={w4_val:+.5f} "
                f"(G2_4={row['g2_4body_X50']:.1f}, Z_boot4={z_boot4:+.1f}), w123_pure={w3_pure:+.5f} ({frac4*100:.1f}% 4-body)"
            )
        b2_attribution.append(row)

    # Top 10 collinear B1 Class II decomposition against D3_collinear_quad
    col_motifs = [{"family": "B1_col", "nodes": ((i, 0), (j, 0), (k, 0)), "rem_stabs": np.where(np.min(dists[:, [i, j, k]], axis=1) >= 4.0)[0]} for i, j, k in b1_collinear]
    _, u_col_x50 = vp.build_single_dataset_tables(bx50["Z_hw_3d"], col_motifs, t_st50)
    _, u_col_z50 = vp.build_single_dataset_tables(bz50["Z_hw_3d"], col_motifs, t_st50)
    g2_col_x50, _, w3_col_x50 = wc.xor2_g2_1sample_batch(u_col_x50[:, 0, :])
    _, _, w3_col_z50 = wc.xor2_g2_1sample_batch(u_col_z50[:, 0, :])

    d3_col_map = {q["b1_nodes"]: q_idx for q_idx, q in enumerate(quads) if q["family"] == "D3_collinear_quad"}
    top10_col_idx = np.argsort(-g2_col_x50)[:10]
    col_attribution = []
    print("\n  --- Top 10 Collinear B1 Class II vs D3_collinear_quad ---")
    for c_idx in top10_col_idx:
        triple = b1_collinear[int(c_idx)]
        q_idx = d3_col_map.get(triple)
        w3_c = float(w3_col_x50[c_idx])
        w4_c = float(w4_x50[q_idx]) if q_idx is not None else 0.0
        g4_c = float(g2_4_x50[q_idx]) if q_idx is not None else 0.0
        row = {
            "b1_nodes": list(triple),
            "b1_xy": [xy[s].tolist() for s in triple],
            "w123_X50": round(w3_c, 6),
            "w123_Z50": round(float(w3_col_z50[c_idx]), 6),
            "g2_3body_X50": round(float(g2_col_x50[c_idx]), 2),
            "w1234_col_quad_X50": round(w4_c, 6),
            "g2_4body_col_quad_X50": round(g4_c, 2),
            "w123_pure_col": round(w3_c - w4_c, 6),
        }
        col_attribution.append(row)
        print(
            f"    {triple} | w123={w3_c:+.5f} (Z50={row['w123_Z50']:+.5f}, G2_3={row['g2_3body_X50']:.1f}) | "
            f"w1234_quad={w4_c:+.5f} (G2_4={g4_c:.1f}) | w123_pure={row['w123_pure_col']:+.5f}"
        )

    return {
        "M4_quads": M4,
        "crit_g2_order4": round(crit4, 2),
        "n_b1_collinear_c2": len(b1_collinear),
        "n_b2_doubly_forbidden": len(b2_doubly_forbidden),
        "family_summary": fam_summary,
        "top15_b2_attribution": b2_attribution,
        "top10_b1_collinear_attribution": col_attribution,
    }


# ---------------------------------------------------------------------------
# Part 4: Persistent Single-Stabilizer Multi-Round Leakage Hotspots
# ---------------------------------------------------------------------------

def analyze_part4_leakage(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== PART 4: Persistent Single-Stabilizer Multi-Round Leakage Hotspots (A1/A2/A4) ===")
    patch = "d7_at_q6_7"
    runs = {
        "X/r50": vp.build_bulk_tensor(wio.load_willow_dev_run(patch, "X", "r50", prior="rl_optimized")),
        "Z/r50": vp.build_bulk_tensor(wio.load_willow_dev_run(patch, "Z", "r50", prior="rl_optimized")),
        "X/r70": vp.build_bulk_tensor(wio.load_willow_dev_run(patch, "X", "r70", prior="rl_optimized")),
        "Z/r70": vp.build_bulk_tensor(wio.load_willow_dev_run(patch, "Z", "r70", prior="rl_optimized")),
    }
    xy = runs["X/r50"]["xy"]
    dists = runs["X/r50"]["dists"]
    n_stab = runs["X/r50"]["n_stab"]

    a1_m = [{"family": "A1", "nodes": ((s, 0), (s, 1), (s, 2)), "rem_stabs": np.where(dists[s] >= 4.0)[0]} for s in range(n_stab)]
    a2_m = [{"family": "A2", "nodes": ((s, 0), (s, 1), (s, 3)), "rem_stabs": np.where(dists[s] >= 4.0)[0]} for s in range(n_stab)]
    a4_q = [{"family": "A4", "nodes": ((s, 0), (s, 1), (s, 2), (s, 3)), "rem_stabs": np.where(dists[s] >= 4.0)[0]} for s in range(n_stab)]

    crit_48 = float(chi2.ppf(1.0 - 0.05 / n_stab, df=1))
    res_runs = {}
    for rk, blk in runs.items():
        t_st = list(range(2, len(blk["bulk_ts"]) - 3, 4))
        _, u1 = vp.build_single_dataset_tables(blk["Z_hw_3d"], a1_m, t_st)
        _, u2 = vp.build_single_dataset_tables(blk["Z_hw_3d"], a2_m, t_st)
        _, u4 = build_single_dataset_tables_4(blk["Z_hw_3d"], a4_q, t_st)
        g1, z1, w1 = wc.xor2_g2_1sample_batch(u1[:, 0, :])
        g2_a, z2_a, w2_a = wc.xor2_g2_1sample_batch(u2[:, 0, :])
        g4, z4, w4 = wc.xor3_g2_1sample_batch(u4[:, 0, :])

        Z3 = blk["Z_hw_3d"].astype(np.float64)
        p_s = Z3.mean(axis=(0, 1))
        lag2_s = np.array([np.mean(Z3[:, 10, s] * Z3[:, 12, s]) - np.mean(Z3[:, 10, s]) * np.mean(Z3[:, 12, s]) for s in range(n_stab)])
        res_runs[rk] = {
            "g1": g1, "z1": z1, "w1": w1,
            "g2": g2_a, "z2": z2_a, "w2": w2_a,
            "g4": g4, "z4": z4, "w4": w4,
            "p_s": p_s, "lag2_s": lag2_s,
        }

    # Summarize hotspots exceeding crit_48 in at least 2 runs (or top 10 by mean G2_A1)
    mean_g1 = sum(res_runs[rk]["g1"] for rk in runs) / 4.0
    order = np.argsort(-mean_g1)
    hotspot_rows = []
    t_st50 = list(range(2, len(runs["X/r50"]["bulk_ts"]) - 3, 4))
    for s in order[:12]:
        s = int(s)
        # Boot on A1 X/r50
        _, bh, _, _ = vp.build_single_motif_shot_arrays(runs["X/r50"]["Z_hw_3d"], runs["X/r50"]["Z_hw_3d"], a1_m[s], t_st50)
        n_sh = runs["X/r50"]["Z_hw_3d"].shape[0]
        bc = np.zeros((200, 8), dtype=np.float64)
        for br in range(200):
            ih = rng.integers(0, n_sh, size=n_sh)
            bc[br] = np.bincount(bh[ih].ravel(), minlength=8)
        _, _, wb = wc.xor2_g2_1sample_batch(bc)
        z_boot_a1 = float(res_runs["X/r50"]["w1"][s] / max(float(np.std(wb, ddof=1)), 1e-12))

        n_sig_a1 = sum(1 for rk in runs if res_runs[rk]["g1"][s] > crit_48)
        n_sig_a4 = sum(1 for rk in runs if res_runs[rk]["g4"][s] > crit_48)
        row = {
            "stab": s,
            "xy": xy[s].tolist(),
            "p_s_X50": round(float(res_runs["X/r50"]["p_s"][s]), 5),
            "lag2_X50": round(float(res_runs["X/r50"]["lag2_s"][s]), 5),
            "z_boot_A1_X50": round(z_boot_a1, 2),
            "n_runs_sig_A1": n_sig_a1,
            "n_runs_sig_A4": n_sig_a4,
            "A1_Z_by_run": {rk: round(float(res_runs[rk]["z1"][s]), 2) for rk in runs},
            "A2_Z_by_run": {rk: round(float(res_runs[rk]["z2"][s]), 2) for rk in runs},
            "A4_Z_by_run": {rk: round(float(res_runs[rk]["z4"][s]), 2) for rk in runs},
        }
        hotspot_rows.append(row)
        if n_sig_a1 >= 1 or n_sig_a4 >= 1:
            print(
                f"  stab={s:>2d} {row['xy']} p={row['p_s_X50']:.4f} lag2={row['lag2_X50']:+.5f} Z_bootA1={z_boot_a1:+.1f} | "
                f"A1_Z(X50/Z50/X70/Z70)=({row['A1_Z_by_run']['X/r50']:+.1f}, {row['A1_Z_by_run']['Z/r50']:+.1f}, {row['A1_Z_by_run']['X/r70']:+.1f}, {row['A1_Z_by_run']['Z/r70']:+.1f}) | "
                f"A4_Z=({row['A4_Z_by_run']['X/r50']:+.1f}, {row['A4_Z_by_run']['Z/r50']:+.1f}, {row['A4_Z_by_run']['X/r70']:+.1f}, {row['A4_Z_by_run']['Z/r70']:+.1f})"
            )

    corrs_a1 = {
        "w1_X50_vs_Z50": round(float(np.corrcoef(res_runs["X/r50"]["w1"], res_runs["Z/r50"]["w1"])[0, 1]), 4),
        "w1_X50_vs_X70": round(float(np.corrcoef(res_runs["X/r50"]["w1"], res_runs["X/r70"]["w1"])[0, 1]), 4),
        "w1_vs_p_stab_X50": round(float(np.corrcoef(res_runs["X/r50"]["w1"], res_runs["X/r50"]["p_s"])[0, 1]), 4),
        "w1_vs_lag2_X50": round(float(np.corrcoef(res_runs["X/r50"]["w1"], res_runs["X/r50"]["lag2_s"])[0, 1]), 4),
    }
    print(f"  Global stab correlations (n=48): {corrs_a1}")
    return {"crit_g2_48": round(crit_48, 2), "correlations": corrs_a1, "top12_hotspots": hotspot_rows}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    t_start = time.perf_counter()
    rng = np.random.default_rng(202612073)

    print("=== PART 1: circuit_ideal.stim Stabilizer & CZ-Layer Schedule ===")
    sched_d7 = parse_circuit_schedule("d7_at_q6_7", "X", "r50")
    sched_d5 = parse_circuit_schedule("d5_at_q4_7", "X", "r50")
    print(
        f"  d7_at_q6_7: data={sched_d7['n_data_qubits']}, anc={sched_d7['n_ancilla_qubits']}, "
        f"bulk={sched_d7['n_bulk_detectors']}, odd_odd_X_match={sched_d7['odd_odd_is_X_matches']}, "
        f"H_data_between_CZ={sched_d7['h_data_between_cz_layers']}"
    )
    print(f"  d7 CZ layers: {sched_d7['cz_layers']}")

    part2 = analyze_part2(rng)
    part3 = analyze_part3(sched_d7, rng)
    part4 = analyze_part4_leakage(rng)

    elapsed = time.perf_counter() - t_start
    # Strip private helper key from JSON output
    sched_d7_clean = {k: v for k, v in sched_d7.items() if not k.startswith("_") and k != "stab_types"}
    sched_d5_clean = {k: v for k, v in sched_d5.items() if not k.startswith("_") and k != "stab_types"}

    out = {
        "track": "12_weft_qec",
        "version": "v0.3",
        "split_scope": "DEV_ONLY",
        "elapsed_sec": round(elapsed, 2),
        "part1_circuit_schedule": {"d7_at_q6_7": sched_d7_clean, "d5_at_q4_7": sched_d5_clean},
        "part2_order3_tomography": part2,
        "part3_order4_decomposition": part3,
        "part4_leakage_hotspots": part4,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n=== v0.3 WILLOW HYPEREDGE TOMOGRAPHY COMPLETE ({elapsed:.1f}s) | Saved -> {RESULTS_PATH} ===")


if __name__ == "__main__":
    main()

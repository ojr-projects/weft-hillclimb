#!/usr/bin/env python3
"""v02_willow_dev_probe.py — Track 12 (WEFT-QEC) v0.2 Real Google Willow 105Q DEV Probe.

Strict Vault Seal: every loaded run passes vault_guard.assert_dev_only().
Strictly Non-Audit: ignores obs_flips_predicted.b8; tests physical hardware
syndrome detection_events.b8 against matched Stim DEMs (SI1000 & RL-Optimized).

Analyses:
  Part 1: Confounder & burst anatomy (shot rate tails, time-block drift, temporal lag-k cov).
  Part 2: Real-data oracle-fail comparison across Temporal Persistence (A1/A2/A3),
          Local Spatial Crosstalk (B1/B2), and Long-Range Controls (C).
  Part 3: Anti-Mirage Gauntlet on surviving hits (shot-cluster bootstrap B=200,
          single-window i.i.d. check, 2-sample quad_mix2_barrier_dd with adjacent
          and distant witnesses, Pythagorean CMI regime check).
  Part 4: DEV cross-run (r50 -> r70) and cross-basis (X -> Z) replication + d5 check.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vault_guard  # noqa: E402
import weft_qec_core as wc  # noqa: E402
import willow_io as wio  # noqa: E402

RESULTS_PATH = (
    Path(__file__).resolve().parents[1] / "results" / "v02_willow_dev_probe.json"
)

# Finer fixed value-space activity edges (0.02 step over [0, 0.20]) -> 15 bins
ACT_EDGES = np.array(
    [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.24, 0.28, 0.35, 0.50],
    dtype=np.float64,
)
N_ACT_BINS = int(ACT_EDGES.size) + 1


# ---------------------------------------------------------------------------
# Grid & Motif Helpers
# ---------------------------------------------------------------------------

def build_bulk_tensor(run: Dict[str, object]) -> Dict[str, object]:
    """Extract aligned bulk stabilizer grid Z_3d (n_shots, T_bulk, n_stab) for t=1..T_max-1."""
    coords = run["coords"]
    n_det = int(run["n_det"])
    ts = sorted({int(round(float(c[2]))) for c in coords})
    # Bulk rounds have identical 48 (or 24 for d5) stabilizers (exclude boundary t=0 and t=max)
    bulk_ts = [t for t in ts if 1 <= t <= ts[-1] - 1]
    xy_list = sorted({(float(coords[d, 0]), float(coords[d, 1])) for d in range(n_det) if int(round(float(coords[d, 2]))) == bulk_ts[0]})
    xy_arr = np.array(xy_list, dtype=np.float64)
    n_stab = len(xy_list)
    xy_to_s = {xy: s for s, xy in enumerate(xy_list)}

    det_map = np.full((len(bulk_ts), n_stab), -1, dtype=np.int64)
    t_to_idx = {t: i for i, t in enumerate(bulk_ts)}
    for d in range(n_det):
        t = int(round(float(coords[d, 2])))
        if t in t_to_idx:
            xy = (float(coords[d, 0]), float(coords[d, 1]))
            if xy in xy_to_s:
                det_map[t_to_idx[t], xy_to_s[xy]] = d

    if np.any(det_map < 0):
        raise ValueError("Incomplete bulk spacetime grid")

    Z_hw = run["Z_hw"][:, det_map]  # (n_shots, T_bulk, n_stab)
    return {
        "Z_hw_3d": Z_hw,
        "det_map": det_map,
        "bulk_ts": bulk_ts,
        "xy": xy_arr,
        "n_stab": n_stab,
        "dists": np.hypot(xy_arr[:, 0:1] - xy_arr[:, 0:1].T, xy_arr[:, 1:2] - xy_arr[:, 1:2].T),
    }


def enumerate_motifs(xy: np.ndarray, dists: np.ndarray) -> List[Dict[str, object]]:
    """Enumerate Families A1, A2, A3, B1, B2, and C (200 distant controls)."""
    n_stab = xy.shape[0]
    motifs: List[Dict[str, object]] = []

    # Family A1: same-stabilizer 3 consecutive rounds (s,0), (s,1), (s,2)
    for s in range(n_stab):
        motifs.append({"family": "A1_same_3r", "nodes": ((s, 0), (s, 1), (s, 2))})

    # Family A2: same-stabilizer gap (s,0), (s,1), (s,3)
    for s in range(n_stab):
        motifs.append({"family": "A2_same_gap", "nodes": ((s, 0), (s, 1), (s, 3))})

    # Family A3: 1-hop neighbor persistence (s,0), (s',1), (s,2) with d <= 2.1
    for s in range(n_stab):
        nbrs = [sp for sp in range(n_stab) if 0.0 < dists[s, sp] <= 2.1]
        for sp in nbrs:
            motifs.append({"family": "A3_nbr_3r", "nodes": ((s, 0), (sp, 1), (s, 2))})

    # Family B1: same-round local spatial triples (max pairwise d <= 2.9)
    for i in range(n_stab - 2):
        for j in range(i + 1, n_stab - 1):
            if dists[i, j] > 2.9:
                continue
            for k in range(j + 1, n_stab):
                if dists[i, k] <= 2.9 and dists[j, k] <= 2.9:
                    motifs.append({"family": "B1_spatial_t0", "nodes": ((i, 0), (j, 0), (k, 0))})

    # Family B2: adjacent-round local triples ((i,0), (j,0), (k,1)) with max d <= 2.1
    for i in range(n_stab - 1):
        for j in range(i + 1, n_stab):
            if dists[i, j] > 2.1:
                continue
            for k in range(n_stab):
                if (k == i) or (k == j):
                    continue
                if dists[i, k] <= 2.1 and dists[j, k] <= 2.1:
                    motifs.append({"family": "B2_spatiotemp_t01", "nodes": ((i, 0), (j, 0), (k, 1))})

    # Family C: 200 distant long-range negative control triples (all pairwise d >= 6.0; d >= 4.0 fallback for d5)
    far_triples = []
    for d_thresh in (6.0, 4.0):
        far_triples = []
        for i in range(n_stab - 2):
            for j in range(i + 1, n_stab - 1):
                if dists[i, j] < d_thresh:
                    continue
                for k in range(j + 1, n_stab):
                    if dists[i, k] >= d_thresh and dists[j, k] >= d_thresh:
                        far_triples.append((i, j, k))
        if len(far_triples) >= 20:
            break
    rng_c = np.random.default_rng(12345)
    pick_idx = rng_c.choice(len(far_triples), size=min(200, len(far_triples)), replace=False)
    for idx_pos, tid in enumerate(sorted(pick_idx)):
        i, j, k = far_triples[int(tid)]
        if idx_pos % 2 == 0:
            motifs.append({"family": "C_distant_ctrl", "nodes": ((i, 0), (j, 0), (k, 0))})
        else:
            motifs.append({"family": "C_distant_ctrl", "nodes": ((i, 0), (j, 1), (k, 2))})

    # Attach strictly disjoint remote stabilizer mask (min dist >= 4.0) for each motif
    for m in motifs:
        used = {s for s, _ in m["nodes"]}
        min_d = np.min(dists[:, sorted(used)], axis=1)
        rem = np.where(min_d >= 4.0)[0]
        if rem.size < 8:
            rem = np.where(min_d >= 3.0)[0]
        m["rem_stabs"] = rem.astype(np.int64)

    return motifs


# ---------------------------------------------------------------------------
# Part 1: Confounder & Burst Anatomy
# ---------------------------------------------------------------------------

def analyze_confounders(
    runs_meta: Sequence[Tuple[str, str, str]],
    rng: np.random.Generator,
) -> Dict[str, object]:
    print("\n=== PART 1: Willow DEV Confounder & Burst Anatomy ===")
    out: Dict[str, object] = {}
    for patch, basis, rnd in runs_meta:
        key = f"{patch}/{basis}/{rnd}"
        run_rl = wio.load_willow_dev_run(patch, basis, rnd, prior="rl_optimized")
        bulk = build_bulk_tensor(run_rl)
        Z3 = bulk["Z_hw_3d"]  # (50000, T_bulk, n_stab)
        n_shots, T_bulk, n_stab = Z3.shape
        shot_rates = Z3.mean(axis=(1, 2))
        med = float(np.median(shot_rates))

        # 4 sequential shot-index quartiles (drift)
        qs = np.array_split(shot_rates, 4)
        blk_means = [float(np.mean(q)) for q in qs]
        drift_ratio = max(blk_means) / max(min(blk_means), 1e-12)

        # Same-stabilizer temporal lag-k covariance (t=10 vs 10+k): HW vs RL-DEM
        Z_dem = wio.sample_dem_shots(run_rl["mechanisms"], run_rl["n_det"], 100_000, rng)[:, bulk["det_map"]]
        quiet_hw = shot_rates < (2.0 * med)
        quiet_dem = Z_dem.mean(axis=(1, 2)) < (2.0 * float(np.median(Z_dem.mean(axis=(1, 2)))))
        lag_covs = []
        t0 = min(10, T_bulk // 3)
        for lag in range(1, 7):
            if t0 + lag >= T_bulk:
                break
            a_h = Z3[:, t0, :].astype(np.float64)
            b_h = Z3[:, t0 + lag, :].astype(np.float64)
            cov_hw = float(np.mean(a_h * b_h) - np.mean(a_h) * np.mean(b_h))
            aq_h = a_h[quiet_hw]
            bq_h = b_h[quiet_hw]
            cov_hw_q = float(np.mean(aq_h * bq_h) - np.mean(aq_h) * np.mean(bq_h))

            a_d = Z_dem[:, t0, :].astype(np.float64)
            b_d = Z_dem[:, t0 + lag, :].astype(np.float64)
            cov_dem = float(np.mean(a_d * b_d) - np.mean(a_d) * np.mean(b_d))
            aq_d = a_d[quiet_dem]
            bq_d = b_d[quiet_dem]
            cov_dem_q = float(np.mean(aq_d * bq_d) - np.mean(aq_d) * np.mean(bq_d))
            lag_covs.append({
                "lag": lag,
                "cov_hw_all": round(cov_hw, 6),
                "cov_hw_quiet": round(cov_hw_q, 6),
                "cov_rldem_all": round(cov_dem, 6),
                "cov_rldem_quiet": round(cov_dem_q, 6),
                "excess_quiet": round(cov_hw_q - cov_dem_q, 6),
            })

        rec = {
            "n_shots": n_shots,
            "T_bulk": T_bulk,
            "n_stab": n_stab,
            "mean_rate": round(float(shot_rates.mean()), 6),
            "p50": round(med, 6),
            "p95": round(float(np.quantile(shot_rates, 0.95)), 6),
            "p99": round(float(np.quantile(shot_rates, 0.99)), 6),
            "p995": round(float(np.quantile(shot_rates, 0.995)), 6),
            "p999": round(float(np.quantile(shot_rates, 0.999)), 6),
            "max_rate": round(float(shot_rates.max()), 6),
            "frac_gt_2x_med": round(float(np.mean(shot_rates > 2.0 * med)), 5),
            "frac_gt_4x_med": round(float(np.mean(shot_rates > 4.0 * med)), 5),
            "quartile_means": [round(x, 6) for x in blk_means],
            "drift_max_over_min": round(drift_ratio, 4),
            "lag_covs": lag_covs,
        }
        out[key] = rec
        print(
            f"  {key}: mean={rec['mean_rate']:.4f}, p50={med:.4f}, p99={rec['p99']:.4f}, "
            f"p999={rec['p999']:.4f}, max={rec['max_rate']:.4f}, >2x={rec['frac_gt_2x_med']:.4f}, "
            f"drift={drift_ratio:.3f} | lag1_ex_q={lag_covs[0]['excess_quiet']:+.5f}, "
            f"lag2_ex_q={lag_covs[1]['excess_quiet']:+.5f}, lag3_ex_q={lag_covs[2]['excess_quiet']:+.5f}"
        )
    return out


# ---------------------------------------------------------------------------
# Fast Vectorized Window-Pooled Table Builder + Strata Caching
# ---------------------------------------------------------------------------

def build_single_dataset_tables(
    Z_3d: np.ndarray,
    motifs: Sequence[Dict[str, object]],
    t_starts: Sequence[int],
    n_time_blocks: int = 4,
    act_edges: np.ndarray = ACT_EDGES,
    chunk_rows: int = 100_000,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build stratified (M_motifs, S_max, 8) and unstratified (M_motifs, 1, 8) tables
    for one dataset Z_3d (n_shots, T_bulk, n_stab) using chunked float32 matmul + integer LUT.
    """
    n_shots, _, n_stab = Z_3d.shape
    W = len(t_starts)
    n_rows = n_shots * W
    t_arr = np.array(t_starts, dtype=np.int64)
    n_act_bins = int(act_edges.size) + 1

    # (4, n_stab, n_rows) uint8 slices so every motif node (s, dt) is a contiguous 1D view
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
    )  # (n_rows, n_stab) exact integer counts 0..4 in float32
    tb_flat = np.repeat((np.arange(n_shots) * n_time_blocks) // n_shots, W).astype(np.int32)

    # Deduplicate motifs by disjoint remote stabilizer mask
    uniq_rems: List[np.ndarray] = []
    rem_groups: List[List[int]] = []
    rem_to_uid: Dict[Tuple[int, ...], int] = {}
    for idx_m, m in enumerate(motifs):
        rem_arr = np.asarray(m["rem_stabs"], dtype=np.int64)
        key = tuple(rem_arr.tolist())
        uid = rem_to_uid.get(key)
        if uid is None:
            uid = len(uniq_rems)
            rem_to_uid[key] = uid
            uniq_rems.append(rem_arr)
            rem_groups.append([])
        rem_groups[uid].append(idx_m)

    # Integer lookup table per unique rem mask (exact float64 k / (4 * |rem|) parity)
    luts: List[np.ndarray] = []
    for rem_arr in uniq_rems:
        denom = float(4 * rem_arr.size)
        ks = np.arange(4 * rem_arr.size + 1, dtype=np.float64)
        luts.append(np.searchsorted(act_edges, ks / denom, side="right").astype(np.int32))

    # Full remote-mask matrix (n_stab, n_uniq)
    n_uniq = len(uniq_rems)
    R_full = np.zeros((n_stab, n_uniq), dtype=np.float32)
    for u, rem_arr in enumerate(uniq_rems):
        R_full[rem_arr, u] = 1.0

    M_tot = len(motifs)
    S_max = n_time_blocks * n_act_bins
    tabs = np.zeros((M_tot, S_max, 8), dtype=np.int64)

    for r0 in range(0, n_rows, chunk_rows):
        r1 = min(n_rows, r0 + chunk_rows)
        win_c = win_flat[r0:r1]
        tb_offset = tb_flat[r0:r1] * n_act_bins

        # Pre-cast chunk node bits to int32 once per chunk (4 * n_stab, len_c) -> tiny
        for u0 in range(0, n_uniq, 64):
            u1 = min(n_uniq, u0 + 64)
            sums = np.rint(win_c @ R_full[:, u0:u1]).astype(np.int32)
            for u in range(u0, u1):
                st_u8 = (tb_offset + luts[u][sums[:, u - u0]]) * 8
                for idx_m in rem_groups[u]:
                    (si, dti), (sj, dtj), (sk, dtk) = motifs[idx_m]["nodes"]
                    b_m = (
                        (Z_dt[dti][si, r0:r1].astype(np.int32) << 2)
                        | (Z_dt[dtj][sj, r0:r1].astype(np.int32) << 1)
                        | Z_dt[dtk][sk, r0:r1].astype(np.int32)
                    )
                    tabs[idx_m] += np.bincount(st_u8 + b_m, minlength=S_max * 8).reshape(S_max, 8)

    un = tabs.sum(axis=1, keepdims=True)
    return tabs, un


def build_motif_tables(
    Z_hw_3d: np.ndarray,
    Z_dem_3d: np.ndarray,
    motifs: Sequence[Dict[str, object]],
    t_starts: Sequence[int],
    n_time_blocks: int = 4,
    act_edges: np.ndarray = ACT_EDGES,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build stratified (M_motifs, S_max, 8) and unstratified (M_motifs, 1, 8) tables
    pooled over non-overlapping windows t_starts using fixed value-space bins act_edges.
    """
    tabs_hw, un_hw = build_single_dataset_tables(Z_hw_3d, motifs, t_starts, n_time_blocks=n_time_blocks, act_edges=act_edges)
    tabs_dem, un_dem = build_single_dataset_tables(Z_dem_3d, motifs, t_starts, n_time_blocks=n_time_blocks, act_edges=act_edges)
    return tabs_hw, tabs_dem, un_hw, un_dem


def build_single_motif_shot_arrays(
    Z_hw_3d: np.ndarray,
    Z_dem_3d: np.ndarray,
    motif: Dict[str, object],
    t_starts: Sequence[int],
    n_time_blocks: int = 4,
    act_edges: np.ndarray = ACT_EDGES,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return per-shot (n_shots, W) stratum and cell arrays for exact shot-cluster bootstrap."""
    n_hw = Z_hw_3d.shape[0]
    n_dem = Z_dem_3d.shape[0]
    W = len(t_starts)
    t_arr = np.array(t_starts, dtype=np.int64)
    n_act_bins = int(act_edges.size) + 1
    (si, dti), (sj, dtj), (sk, dtk) = motif["nodes"]
    rem = motif["rem_stabs"]
    denom = float(4 * rem.size)

    wh = np.zeros((n_hw, W), dtype=np.int32)
    wd = np.zeros((n_dem, W), dtype=np.int32)
    for dt in range(4):
        wh += Z_hw_3d[:, t_arr + dt, :][:, :, rem].sum(axis=2, dtype=np.int32)
        wd += Z_dem_3d[:, t_arr + dt, :][:, :, rem].sum(axis=2, dtype=np.int32)

    tb_hw = ((np.arange(n_hw) * n_time_blocks) // n_hw)[:, None]
    tb_dem = ((np.arange(n_dem) * n_time_blocks) // n_dem)[:, None]
    st_hw = tb_hw * n_act_bins + np.searchsorted(act_edges, wh / denom, side="right").astype(np.int32)
    st_dem = tb_dem * n_act_bins + np.searchsorted(act_edges, wd / denom, side="right").astype(np.int32)

    b_hw = (
        (Z_hw_3d[:, t_arr + dti, si].astype(np.int64) << 2)
        | (Z_hw_3d[:, t_arr + dtj, sj].astype(np.int64) << 1)
        | Z_hw_3d[:, t_arr + dtk, sk].astype(np.int64)
    )
    b_dem = (
        (Z_dem_3d[:, t_arr + dti, si].astype(np.int64) << 2)
        | (Z_dem_3d[:, t_arr + dtj, sj].astype(np.int64) << 1)
        | Z_dem_3d[:, t_arr + dtk, sk].astype(np.int64)
    )
    return st_hw, b_hw, st_dem, b_dem


def pythagorean_cmi_diff(p_hw: np.ndarray, p_dem: np.ndarray) -> Dict[str, float]:
    """01_weft_skeleton Pythagorean CMI D_3 check on 8-cell distributions."""
    def _d3(p: np.ndarray) -> Tuple[float, float]:
        p = np.maximum(p.astype(np.float64), 1e-12)
        p /= p.sum()
        m, _, _ = wc._ipf_no3way_single(p * 1e6)
        q = np.maximum(m / m.sum(), 1e-12)
        d3 = float(np.sum(p * np.log(p / q)))
        # Max CMI across 3 axes
        p3 = p.reshape(2, 2, 2)
        max_cmi = 0.0
        for ax in range(3):
            pt = np.moveaxis(p3, ax, 2)
            pc = pt.sum(axis=(0, 1), keepdims=True)
            pac = pt.sum(axis=1, keepdims=True)
            pbc = pt.sum(axis=0, keepdims=True)
            r = (pac * pbc) / np.maximum(pc, 1e-12)
            cmi = float(np.sum(pt * np.log(np.maximum(pt, 1e-12) / np.maximum(r, 1e-12))))
            if cmi > max_cmi:
                max_cmi = cmi
        return d3, max_cmi

    d3_hw, cmi_hw = _d3(p_hw)
    d3_dem, cmi_dem = _d3(p_dem)
    return {"d3_hw": d3_hw, "d3_dem": d3_dem, "max_cmi_hw": cmi_hw, "max_cmi_dem": cmi_dem}


# ---------------------------------------------------------------------------
# Main v0.2 Real Willow DEV Probe
# ---------------------------------------------------------------------------

def main() -> None:
    t_start = time.perf_counter()
    rng = np.random.default_rng(202612072)

    # Check which runs are cached in DEV scratch
    available_runs = []
    for patch, basis, rnd in wio.TARGET_DEV_RUNS:
        vault_guard.assert_dev_only(f"{patch}/{basis}/{rnd}")
        p = wio.WILLOW_DEV_DIR / patch / basis / rnd / "detection_events.b8"
        if p.exists():
            available_runs.append((patch, basis, rnd))
    print(f"Available cached DEV runs ({len(available_runs)}): {available_runs}")

    # Part 1: Confounder & burst anatomy
    part1 = analyze_confounders(available_runs, rng)

    # Part 2: Primary discovery scan on d7_at_q6_7/X/r50 vs SI1000 & RL-Optimized DEM
    print("\n=== PART 2: Real-Data Oracle-Fail & Confounder Quarantine (d7_at_q6_7/X/r50) ===")
    run_rl = wio.load_willow_dev_run("d7_at_q6_7", "X", "r50", prior="rl_optimized")
    run_si = wio.load_willow_dev_run("d7_at_q6_7", "X", "r50", prior="si1000")
    bulk = build_bulk_tensor(run_rl)
    Z_hw_3d = bulk["Z_hw_3d"]
    xy = bulk["xy"]
    dists = bulk["dists"]
    motifs = enumerate_motifs(xy, dists)
    M_tot = len(motifs)
    crit_g2 = float(chi2.ppf(1.0 - 0.05 / M_tot, df=1))
    crit_z = math.sqrt(crit_g2)
    print(f"  Total motifs={M_tot}, Bonferroni crit G2={crit_g2:.2f} (|Z|={crit_z:.2f})")

    # Non-overlapping 4-round bulk windows across t = 2..45
    t_starts = list(range(2, len(bulk["bulk_ts"]) - 3, 4))  # 11 windows
    N_sim = 100_000
    Z_rl_3d = wio.sample_dem_shots(run_rl["mechanisms"], run_rl["n_det"], N_sim, rng)[:, bulk["det_map"]]
    Z_si_3d = wio.sample_dem_shots(run_si["mechanisms"], run_si["n_det"], N_sim, rng)[:, bulk["det_map"]]

    t0 = time.perf_counter()
    thw_rl, uhw_rl = build_single_dataset_tables(Z_hw_3d, motifs, t_starts)
    tdem_rl, udem_rl = build_single_dataset_tables(Z_rl_3d, motifs, t_starts)
    tdem_si, udem_si = build_single_dataset_tables(Z_si_3d, motifs, t_starts)
    thw_si, uhw_si = thw_rl, uhw_rl
    print(f"  Built stratified tables across {len(t_starts)} bulk windows in {time.perf_counter()-t0:.2f}s")

    part2: Dict[str, object] = {"M_tot": M_tot, "crit_g2": crit_g2, "t_starts": t_starts}
    strat_res_rl = None
    for label, thw, tdem, uhw, udem in (
        ("vs_RL_DEM", thw_rl, tdem_rl, uhw_rl, udem_rl),
        ("vs_SI1000_DEM", thw_si, tdem_si, uhw_si, udem_si),
    ):
        res_strat = wc.dd_xor2_stratified_batch(thw, tdem, refine_top_k=128)
        res_unstrat = wc.dd_xor2_stratified_batch(uhw, udem, refine_top_k=128)
        z_wald, _ = wc.baseline_plugin_pijk_marginal_wald_dd(uhw, udem)
        z_prim = wc.primal_ipf_dd_batch(uhw, udem)

        if label == "vs_RL_DEM":
            strat_res_rl = res_strat

        fam_names = sorted({m["family"] for m in motifs})
        fam_summary = {}
        print(f"\n  --- Contrast: {label} ---")
        for fam in fam_names:
            fmask = np.array([m["family"] == fam for m in motifs])
            n_f = int(np.sum(fmask))
            hits_s = int(np.sum(res_strat["g2"][fmask] > crit_g2))
            hits_u = int(np.sum(res_unstrat["g2"][fmask] > crit_g2))
            hits_w = int(np.sum(np.abs(z_wald[fmask]) > crit_z))
            hits_p = int(np.sum(np.abs(z_prim[fmask]) > crit_z))
            fam_summary[fam] = {
                "n_motifs": n_f,
                "strat_dd_xor2_hits": hits_s,
                "strat_max_g2": round(float(np.max(res_strat["g2"][fmask])), 2),
                "strat_med_g2": round(float(np.median(res_strat["g2"][fmask])), 2),
                "unstrat_dd_xor2_hits": hits_u,
                "unstrat_max_g2": round(float(np.max(res_unstrat["g2"][fmask])), 2),
                "sota_wald_hits": hits_w,
                "primal_2x2x2_hits": hits_p,
            }
            print(
                f"    {fam:<18s} (n={n_f:>3d}): strat_dd={hits_s:>3d} (maxG2={fam_summary[fam]['strat_max_g2']:>7.1f}), "
                f"unstrat={hits_u:>3d}, wald_pijk={hits_w:>3d}, primal_2x2x2={hits_p:>3d}"
            )
        part2[label] = fam_summary

    # Part 3: Anti-Mirage Gauntlet on top hits vs RL-DEM
    print("\n=== PART 3: Anti-Mirage Gauntlet on Top Hits (vs RL-DEM) ===")
    assert strat_res_rl is not None
    sig_idx = np.where(strat_res_rl["g2"] > crit_g2)[0]
    order_all = np.argsort(-strat_res_rl["g2"])
    # Audit all Bonferroni hits (up to top 15) OR top 8 overall if fewer than 8 pass Bonferroni
    top_indices = order_all[: min(15, max(8, sig_idx.size))]

    # Quiet mask for M_mix2_dd (per-shot bulk rate < 0.15)
    q_hw = Z_hw_3d.mean(axis=(1, 2)) < 0.15
    q_dem = Z_rl_3d.mean(axis=(1, 2)) < 0.15
    t_arr = np.array(t_starts, dtype=np.int64)

    gauntlet_rows = []
    for idx_m in top_indices:
        m = motifs[int(idx_m)]
        (si, dti), (sj, dtj), (sk, dtk) = m["nodes"]
        g2_pooled = float(strat_res_rl["g2"][idx_m])
        z_pooled = float(strat_res_rl["z"][idx_m])
        delta_pooled = float(strat_res_rl["delta_hat"][idx_m])

        # 3a. Vectorized shot-cluster block bootstrap (B = 200 whole-shot resamples)
        st_hw, b_hw, st_dem, b_dem = build_single_motif_shot_arrays(
            Z_hw_3d, Z_rl_3d, m, t_starts
        )
        S_max = 4 * N_ACT_BINS
        n_hw_sh = Z_hw_3d.shape[0]
        n_dem_sh = Z_rl_3d.shape[0]
        B_boot = 200
        th_boot = np.zeros((B_boot, S_max, 8), dtype=np.int64)
        td_boot = np.zeros((B_boot, S_max, 8), dtype=np.int64)
        for b_rep in range(B_boot):
            ih = rng.integers(0, n_hw_sh, size=n_hw_sh)
            idm = rng.integers(0, n_dem_sh, size=n_dem_sh)
            th_boot[b_rep] = np.bincount((st_hw[ih] * 8 + b_hw[ih]).ravel(), minlength=S_max * 8).reshape(S_max, 8)
            td_boot[b_rep] = np.bincount((st_dem[idm] * 8 + b_dem[idm]).ravel(), minlength=S_max * 8).reshape(S_max, 8)
        rb = wc.dd_xor2_stratified_batch(th_boot, td_boot, refine_top_k=None)
        boot_deltas = rb["delta_hat"]
        se_boot = float(np.std(boot_deltas, ddof=1))
        z_boot = float(delta_pooled / max(se_boot, 1e-12))
        g2_boot = z_boot ** 2

        # 3b. Single-window i.i.d. check (t0 = t_starts[len(t_starts)//2])
        t_mid = t_starts[len(t_starts) // 2]
        th_1w, td_1w, _, _ = build_motif_tables(Z_hw_3d, Z_rl_3d, [m], [t_mid])
        r_1w = wc.dd_xor2_stratified_batch(th_1w, td_1w)
        g2_1w = float(r_1w["g2"][0])
        z_1w = float(r_1w["z"][0])

        # 3c. 2-sample quad_mix2_barrier_dd with adjacent & distant witnesses (on quiet bulk windows)
        used = {si, sj, sk}
        d_to_motif = np.min(dists[:, sorted(used)], axis=1)
        adj_cands = [s for s in np.argsort(d_to_motif) if s not in used and d_to_motif[s] > 0.0]
        s_adj = int(adj_cands[0])
        s_far = int(np.argmax(d_to_motif))

        def _cnt16_quiet(Z3: np.ndarray, mask_q: np.ndarray, sw: int) -> np.ndarray:
            Zq = Z3[mask_q]
            c_tot = np.zeros(16, dtype=np.int64)
            for t0 in t_starts:
                idx16 = (
                    (Zq[:, t0 + dti, si].astype(np.int64) << 3)
                    | (Zq[:, t0 + dtj, sj].astype(np.int64) << 2)
                    | (Zq[:, t0 + dtk, sk].astype(np.int64) << 1)
                    | Zq[:, t0 + dtj, sw].astype(np.int64)
                )
                c_tot += np.bincount(idx16, minlength=16)
            return c_tot

        m_adj = wc.quad_mix2_barrier_dd(_cnt16_quiet(Z_hw_3d, q_hw, s_adj), _cnt16_quiet(Z_rl_3d, q_dem, s_adj), seed=10 + int(idx_m))
        m_far = wc.quad_mix2_barrier_dd(_cnt16_quiet(Z_hw_3d, q_hw, s_far), _cnt16_quiet(Z_rl_3d, q_dem, s_far), seed=20 + int(idx_m))

        # 3d. Pythagorean CMI check
        cmi = pythagorean_cmi_diff(uhw_rl[idx_m, 0], udem_rl[idx_m, 0])

        row = {
            "motif_idx": int(idx_m),
            "family": m["family"],
            "nodes": m["nodes"],
            "coords_xy": [xy[si].tolist(), xy[sj].tolist(), xy[sk].tolist()],
            "g2_pooled": round(g2_pooled, 2),
            "z_pooled": round(z_pooled, 3),
            "delta_hat": round(delta_pooled, 6),
            "z_shot_boot": round(z_boot, 3),
            "g2_shot_boot": round(g2_boot, 2),
            "g2_single_win": round(g2_1w, 2),
            "z_single_win": round(z_1w, 3),
            "dll_mix2_adj": round(m_adj["dll_local3_vs_burst2"], 2),
            "dll_mix2_far": round(m_far["dll_local3_vs_burst2"], 2),
            "g2_given_adj0": round(m_adj["g2_given_l0"], 2),
            "g2_given_far0": round(m_far["g2_given_l0"], 2),
            "d3_hw": round(cmi["d3_hw"], 6),
            "d3_dem": round(cmi["d3_dem"], 6),
        }
        gauntlet_rows.append(row)
        print(
            f"  [{m['family']}] {m['nodes']} | G2_pool={row['g2_pooled']:>6.1f} (Z={row['z_pooled']:>+6.2f}) | "
            f"Z_boot={row['z_shot_boot']:>+6.2f} (G2_boot={row['g2_shot_boot']:>5.1f}) | "
            f"1win_Z={row['z_single_win']:>+5.2f} | dLL_adj={row['dll_mix2_adj']:>+6.1f}, "
            f"dLL_far={row['dll_mix2_far']:>+6.1f}"
        )

    # Part 4: Strict DEV Cross-Run & Cross-Basis Replication
    print("\n=== PART 4: Strict DEV Cross-Run & Cross-Basis Replication ===")
    rep_targets = [
        ("d7_at_q6_7", "X", "r70"),
        ("d7_at_q6_7", "Z", "r50"),
        ("d7_at_q6_7", "Z", "r70"),
    ]
    part4: Dict[str, object] = {}
    top_motifs_for_rep = [motifs[r["motif_idx"]] for r in gauntlet_rows[:10]]
    for patch, basis, rnd in rep_targets:
        key = f"{patch}/{basis}/{rnd}"
        if (patch, basis, rnd) not in available_runs:
            continue
        r_rep = wio.load_willow_dev_run(patch, basis, rnd, prior="rl_optimized")
        b_rep = build_bulk_tensor(r_rep)
        Z_hw_r = b_rep["Z_hw_3d"]
        Z_dem_r = wio.sample_dem_shots(r_rep["mechanisms"], r_rep["n_det"], N_sim, rng)[:, b_rep["det_map"]]
        t_st_r = list(range(2, len(b_rep["bulk_ts"]) - 3, 4))

        # Match same (x, y) coords on target run
        xy_r = b_rep["xy"]
        xy_to_sr = {(float(c[0]), float(c[1])): idx for idx, c in enumerate(xy_r)}
        mapped_motifs = []
        valid_orig_rows = []
        for row in gauntlet_rows[:10]:
            m_orig = motifs[row["motif_idx"]]
            nodes_r = []
            ok = True
            for s_o, dt_o in m_orig["nodes"]:
                coord_o = (float(xy[s_o, 0]), float(xy[s_o, 1]))
                if coord_o not in xy_to_sr:
                    ok = False
                    break
                nodes_r.append((xy_to_sr[coord_o], dt_o))
            if ok:
                used_r = {s for s, _ in nodes_r}
                min_dr = np.min(b_rep["dists"][:, sorted(used_r)], axis=1)
                rem_r = np.where(min_dr >= 4.0)[0]
                if rem_r.size < 8:
                    rem_r = np.where(min_dr >= 3.0)[0]
                mapped_motifs.append({"family": m_orig["family"], "nodes": tuple(nodes_r), "rem_stabs": rem_r})
                valid_orig_rows.append(row)

        if mapped_motifs:
            thw_r, tdem_r, _, _ = build_motif_tables(Z_hw_r, Z_dem_r, mapped_motifs, t_st_r)
            res_r = wc.dd_xor2_stratified_batch(thw_r, tdem_r, refine_top_k=None)
            rep_list = []
            for j, orig in enumerate(valid_orig_rows):
                same_sign = (float(res_r["z"][j]) * float(orig["z_pooled"])) > 0.0
                rep_list.append({
                    "orig_nodes": orig["nodes"],
                    "orig_z": orig["z_pooled"],
                    "rep_z": round(float(res_r["z"][j]), 3),
                    "rep_g2": round(float(res_r["g2"][j]), 2),
                    "same_sign": same_sign,
                })
            n_same = sum(1 for x in rep_list if x["same_sign"])
            n_sig_rep = sum(1 for x in rep_list if x["rep_g2"] > crit_g2)
            part4[key] = {"n_tested": len(rep_list), "n_same_sign": n_same, "n_bonf_sig": n_sig_rep, "motifs": rep_list}
            print(f"  {key}: tested={len(rep_list)}, same_sign={n_same}, bonf_sig(G2>{crit_g2:.1f})={n_sig_rep}, Zs={[x['rep_z'] for x in rep_list]}")

        # Also run full same-stabilizer A1 scan on this run directly
        motifs_r_all = enumerate_motifs(b_rep["xy"], b_rep["dists"])
        crit_r = float(chi2.ppf(1.0 - 0.05 / len(motifs_r_all), df=1))
        thw_ra, tdem_ra, _, _ = build_motif_tables(Z_hw_r, Z_dem_r, motifs_r_all, t_st_r)
        res_ra = wc.dd_xor2_stratified_batch(thw_ra, tdem_ra, refine_top_k=128)
        n_hits_ra = int(np.sum(res_ra["g2"] > crit_r))
        part4[f"{key}_full_scan"] = {
            "n_motifs": len(motifs_r_all),
            "crit_g2": round(crit_r, 2),
            "total_bonf_hits": n_hits_ra,
            "max_g2": round(float(np.max(res_ra["g2"])), 2),
        }
        print(f"    full scan {key}: total_bonf_hits={n_hits_ra}/{len(motifs_r_all)}, max_g2={np.max(res_ra['g2']):.2f}")

    # Also check d5_at_q4_7 if cached
    d5_summary = {}
    for patch, basis, rnd in [r for r in available_runs if r[0] == "d5_at_q4_7"]:
        key = f"{patch}/{basis}/{rnd}"
        r5 = wio.load_willow_dev_run(patch, basis, rnd, prior="rl_optimized")
        b5 = build_bulk_tensor(r5)
        Z_hw_5 = b5["Z_hw_3d"]
        Z_dem_5 = wio.sample_dem_shots(r5["mechanisms"], r5["n_det"], N_sim, rng)[:, b5["det_map"]]
        t_st_5 = list(range(2, len(b5["bulk_ts"]) - 3, 4))
        m5 = enumerate_motifs(b5["xy"], b5["dists"])
        crit5 = float(chi2.ppf(1.0 - 0.05 / len(m5), df=1))
        thw5, tdem5, _, _ = build_motif_tables(Z_hw_5, Z_dem_5, m5, t_st_5)
        res5 = wc.dd_xor2_stratified_batch(thw5, tdem5, refine_top_k=64)
        n_hits5 = int(np.sum(res5["g2"] > crit5))
        d5_summary[key] = {
            "n_motifs": len(m5),
            "crit_g2": round(crit5, 2),
            "total_bonf_hits": n_hits5,
            "max_g2": round(float(np.max(res5["g2"])), 2),
        }
        print(f"  d5 scan {key}: total_bonf_hits={n_hits5}/{len(m5)}, max_g2={np.max(res5['g2']):.2f}")

    elapsed = time.perf_counter() - t_start
    out = {
        "track": "12_weft_qec",
        "version": "v0.2",
        "split_scope": "DEV_ONLY",
        "elapsed_sec": round(elapsed, 2),
        "part1_confounders": part1,
        "part2_oracle_fail_and_scan": part2,
        "part3_anti_mirage_gauntlet": gauntlet_rows,
        "part4_cross_run_replication": part4,
        "part4_d5_scans": d5_summary,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n=== v0.2 WILLOW DEV PROBE COMPLETE ({elapsed:.1f}s) | Saved -> {RESULTS_PATH} ===")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""v05_willow_dev_unified.py — Track 12 (WEFT-QEC) v0.5 Unified Willow DEV Pipeline & Manifest Export.

Resolves AUDIT 1 Pass 1 Steers T12-S1..T12-S10 on synthetic + Willow 105Q DEV ONLY:
  - Uses ONE frozen CANONICAL_CONFIG across all stratified 1-sample & 2-sample tests
    (xor2_g2_1sample_stratified_batch, xor3_g2_1sample_stratified_batch,
     baseline_delta_method_wald_1sample/dd, naive kappa_ijk).
  - Eliminates N_sim jitter on DEM comparisons by using exact analytical DEM weights (w_SI, w_RL).
  - Injects 2% and 5% 20-round cosmic-ray bursts onto real d7/X/r50 where naive unstratified
    tests fail on controls while stratified 1s/2s hold, and checks quad_mix2_barrier_dd
    on actual 2% burst FPs, 50 clean null triples, and top-5 real B1 hits.
  - Reports raw r(X,Z), within-geometry-class partial r(X,Z), SI-residual r(X,Z),
    DMW r(X,Z), and naive kappa_ijk r(X,Z) side-by-side.
  - Computes unified non-cherry-picked quad-level R_{4/3} with B=200 shot-cluster bootstrap 95% CIs.
  - Re-anchors H4 on Class II (w_SI=w_RL=0) top-10 + persistent A1/A4 hotspots,
    frames vs_RL_DEM strictly as decoder-prior characterization, and keeps Mobius R_{4/3}=q
    purely as exact first-order algebra.
  - Exports frozen_dev_manifest_v05.json for VAL_DEV pre-registration and runner parity.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from scipy.stats import chi2, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vault_guard  # noqa: E402
import weft_qec_core as wc  # noqa: E402
import willow_io as wio  # noqa: E402
import v02_willow_dev_probe as vp  # noqa: E402
import v03_willow_hyperedge_tomography as v3  # noqa: E402
import v04_willow_audit_polish as v4  # noqa: E402

RESULTS_DIR = Path(__file__).resolve().parents[1] / "results"
RESULTS_PATH = RESULTS_DIR / "v05_willow_dev_unified.json"
MANIFEST_PATH = RESULTS_DIR / "frozen_dev_manifest_v05.json"

CFG = wc.CANONICAL_CONFIG
ACT_EDGES = np.array(CFG["act_edges"], dtype=np.float64)


# ---------------------------------------------------------------------------
# Pure Statistical & Geometry Helpers (Reusable Across DEV & VAL_DEV Runner)
# ---------------------------------------------------------------------------

def compute_burst_anatomy(Z_3d: np.ndarray) -> Dict[str, object]:
    """Compute shot-level rate distribution & temporal drift strictly before statistical tests."""
    shot_rates = Z_3d.mean(axis=(1, 2))
    med = float(np.median(shot_rates))
    n_sh = shot_rates.size
    q_size = n_sh // 4
    q_means = [float(shot_rates[q * q_size : (q + 1) * q_size].mean()) for q in range(4)]
    return {
        "n_shots": int(n_sh),
        "T_bulk": int(Z_3d.shape[1]),
        "n_stab": int(Z_3d.shape[2]),
        "mean_rate": round(float(shot_rates.mean()), 6),
        "med_rate": round(med, 6),
        "frac_gt_2x_med": round(float(np.mean(shot_rates > 2.0 * med)), 6),
        "frac_gt_4x_med": round(float(np.mean(shot_rates > 4.0 * med)), 6),
        "max_rate": round(float(shot_rates.max()), 6),
        "quartile_drift_ratio": round(float(max(q_means) / max(min(q_means), 1e-12)), 4),
    }


def _ctrl_dist_stats(g2: np.ndarray, crit_g2: float) -> Dict[str, object]:
    arr = np.asarray(g2, dtype=np.float64)
    return {
        "n": int(arr.size),
        "mean_g2": round(float(arr.mean()), 4),
        "n_gt_384": int(np.sum(arr > 3.841458820694124)),
        "max_g2": round(float(arr.max()), 3),
        "emp_q999": round(float(np.quantile(arr, 0.999)), 3),
        "hits_bonf": int(np.sum(arr > crit_g2)),
    }


def _write_checkpoint(checkpoint_dir: Optional[Path], name: str, payload: Dict[str, object]) -> None:
    if checkpoint_dir is None:
        return
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    tmp = checkpoint_dir / f".{name}.tmp"
    dest = checkpoint_dir / f"{name}.json"
    tmp.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    tmp.replace(dest)


def _naive_k_ijk(un_counts: np.ndarray) -> np.ndarray:
    A = np.asarray(un_counts, dtype=np.float64)
    N = np.maximum(A.sum(axis=-1), 1.0)
    p = A / N[..., None]
    mi = p[..., 4] + p[..., 5] + p[..., 6] + p[..., 7]
    mj = p[..., 2] + p[..., 3] + p[..., 6] + p[..., 7]
    mk = p[..., 1] + p[..., 3] + p[..., 5] + p[..., 7]
    bits = np.array([[b >> 2 & 1, b >> 1 & 1, b & 1] for b in range(8)], dtype=np.float64)
    return np.sum(
        p * (bits[:, 0] - mi[..., None]) * (bits[:, 1] - mj[..., None]) * (bits[:, 2] - mk[..., None]),
        axis=-1,
    )


def _residualize_by_group(x: np.ndarray, groups: Sequence[str]) -> np.ndarray:
    out = np.asarray(x, dtype=np.float64).copy()
    by_g: Dict[str, List[int]] = defaultdict(list)
    for i, g in enumerate(groups):
        by_g[g].append(i)
    for idxs in by_g.values():
        arr_i = np.array(idxs, dtype=np.int64)
        out[arr_i] -= out[arr_i].mean()
    return out


def _residualize_linear(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    yv = np.asarray(y, dtype=np.float64)
    xv = np.asarray(x, dtype=np.float64)
    if float(np.std(xv)) < 1e-12:
        return yv - yv.mean()
    slope = float(np.cov(yv, xv, ddof=0)[0, 1] / np.var(xv))
    intercept = float(yv.mean() - slope * xv.mean())
    return yv - (intercept + slope * xv)


def _cross_basis_metrics(
    w_x: np.ndarray,
    w_z: np.ndarray,
    w_si: np.ndarray,
    geom_keys: Sequence[str],
    dmw_x: Optional[np.ndarray] = None,
    dmw_z: Optional[np.ndarray] = None,
    pdmw_x: Optional[np.ndarray] = None,
    pdmw_z: Optional[np.ndarray] = None,
    k3_x: Optional[np.ndarray] = None,
    k3_z: Optional[np.ndarray] = None,
) -> Dict[str, object]:
    raw_r = float(np.corrcoef(w_x, w_z)[0, 1])
    rho = float(spearmanr(w_x, w_z).statistic)
    wx_g = _residualize_by_group(w_x, geom_keys)
    wz_g = _residualize_by_group(w_z, geom_keys)
    within_geom_r = float(np.corrcoef(wx_g, wz_g)[0, 1]) if np.std(wx_g) > 1e-12 and np.std(wz_g) > 1e-12 else 0.0
    out: Dict[str, object] = {
        "weft_raw_pearson_r": round(raw_r, 4),
        "weft_spearman_rho": round(rho, 4),
        "weft_within_geom_r": round(within_geom_r, 4),
    }
    if float(np.std(w_si)) > 1e-12:
        out["corr_HW_X_with_SI"] = round(float(np.corrcoef(w_x, w_si)[0, 1]), 4)
        out["corr_HW_Z_with_SI"] = round(float(np.corrcoef(w_z, w_si)[0, 1]), 4)
        rx = _residualize_linear(w_x, w_si)
        rz = _residualize_linear(w_z, w_si)
        out["weft_si_residual_r"] = round(float(np.corrcoef(rx, rz)[0, 1]), 4)
    if dmw_x is not None and dmw_z is not None:
        out["dmw_pearson_r"] = round(float(np.corrcoef(dmw_x, dmw_z)[0, 1]), 4)
    if pdmw_x is not None and pdmw_z is not None:
        out["pooled_dmw_pearson_r"] = round(float(np.corrcoef(pdmw_x, pdmw_z)[0, 1]), 4)
    if k3_x is not None and k3_z is not None:
        out["naive_k3_pearson_r"] = round(float(np.corrcoef(k3_x, k3_z)[0, 1]), 4)
    return out


def _geometry_key_order3(
    m: Dict[str, object], dists: np.ndarray, stab_types: Sequence[str]
) -> str:
    nodes = m["nodes"]
    stabs = [s for s, _ in nodes]
    ds = sorted([round(float(dists[stabs[a], stabs[b]]), 2) for a in range(3) for b in range(a + 1, 3)])
    t0_tp = "".join(sorted(stab_types[s] for s, dt in nodes if dt == 0))
    t1_tp = "".join(sorted(stab_types[s] for s, dt in nodes if dt == 1))
    return f"{m['family']}|{ds}|{t0_tp}|{t1_tp}"


# ---------------------------------------------------------------------------
# Unified Order-3 & Order-4 Manifest Builder (From d7 & d5 Geometry)
# ---------------------------------------------------------------------------

def build_patch_order3_spec(patch: str, basis_ref: str = "X", rnd_ref: str = "r50") -> Dict[str, object]:
    """Deterministic motif list, exact SI/RL DEM weights, Class I/II & geom keys."""
    r_rl = wio.load_willow_dev_run(patch, basis_ref, rnd_ref, prior="rl_optimized")
    r_si = wio.load_willow_dev_run(patch, basis_ref, rnd_ref, prior="si1000")
    blk = vp.build_bulk_tensor(r_rl)
    xy, dists, det_map = blk["xy"], blk["dists"], blk["det_map"]
    sched = v3.parse_circuit_schedule(patch, basis_ref, rnd_ref)
    stab_types = [sched["stab_types"][(float(xy[s, 0]), float(xy[s, 1]))] for s in range(xy.shape[0])]
    motifs = vp.enumerate_motifs(xy, dists)

    w_si = v3.exact_dem_weights(r_si["mechanisms"], det_map, motifs, t0=10)
    w_rl_x = v3.exact_dem_weights(r_rl["mechanisms"], det_map, motifs, t0=10)
    r_rl_z = wio.load_willow_dev_run(patch, "Z", rnd_ref, prior="rl_optimized")
    w_rl_z = v3.exact_dem_weights(r_rl_z["mechanisms"], det_map, motifs, t0=10)

    # Identify doubly-forbidden B2 (w_SI == 0 both fwd and rev)
    b2_idx = [i for i, m in enumerate(motifs) if m["family"] == "B2_spatiotemp_t01"]
    b2_rev = [{"family": "B2_rev", "nodes": ((motifs[i]["nodes"][0][0], 1), (motifs[i]["nodes"][1][0], 1), (motifs[i]["nodes"][2][0], 0)), "rem_stabs": motifs[i]["rem_stabs"]} for i in b2_idx]
    w_si_b2rev = v3.exact_dem_weights(r_si["mechanisms"], det_map, b2_rev, t0=10)
    b2_rev_map = {idx_m: float(wsr) for idx_m, wsr in zip(b2_idx, w_si_b2rev)}

    out_motifs = []
    for i, m in enumerate(motifs):
        ws = float(w_si[i])
        wrx = float(w_rl_x[i])
        wrz = float(w_rl_z[i])
        is_c1 = ws > 1e-9
        is_c2 = (ws <= 1e-9) and (wrx <= 1e-9) and (wrz <= 1e-9)
        is_b2_df = bool(is_c2 and (m["family"] == "B2_spatiotemp_t01") and (b2_rev_map.get(i, 1.0) <= 1e-9))
        out_motifs.append({
            "idx": i,
            "family": m["family"],
            "nodes": [[int(s), int(dt)] for s, dt in m["nodes"]],
            "rem_stabs": [int(x) for x in m["rem_stabs"].tolist()],
            "geom_key": _geometry_key_order3(m, dists, stab_types),
            "w_si_ref": ws,
            "w_rl_x_ref": wrx,
            "w_rl_z_ref": wrz,
            "class_label": "ClassI" if is_c1 else ("ClassII" if is_c2 else "PriorOnly"),
            "is_b2_doubly_forbidden": is_b2_df,
        })

    return {
        "patch": patch,
        "xy": xy.tolist(),
        "stab_types": list(stab_types),
        "M3": len(out_motifs),
        "motifs": out_motifs,
        "sched": sched,
        "det_map_ref": det_map,
        "xy_arr": xy,
        "dists": dists,
    }


def _compute_quad_r43_vector(
    tabs4: np.ndarray, quad_indices: Sequence[int]
) -> np.ndarray:
    """Unified quad-level R_{4/3}(Q) = w_1234(Q) / mean_{m=1..4} w_123^eff(T_m) using stratified 1s."""
    if len(quad_indices) == 0:
        return np.zeros(0, dtype=np.float64)
    q_tabs = tabs4[np.asarray(quad_indices, dtype=np.int64)]  # (Q, S, 16)
    Q, S, _ = q_tabs.shape
    res4 = wc.xor3_g2_1sample_stratified_batch(
        q_tabs, w_null=0.0, refine_top_k=None,
        min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
    )
    w4 = res4["w_hat"]  # (Q,)
    reshaped = q_tabs.reshape(Q, S, 2, 2, 2, 2)
    sub3_tabs = np.stack([reshaped.sum(axis=2 + ax).reshape(Q, S, 8) for ax in range(4)], axis=1)  # (Q, 4, S, 8)
    sub3_flat = sub3_tabs.reshape(Q * 4, S, 8)
    res3 = wc.xor2_g2_1sample_stratified_batch(
        sub3_flat, w_null=0.0, refine_top_k=None,
        min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
    )
    w3_mean = res3["w_hat"].reshape(Q, 4).mean(axis=1)
    denom = np.where(np.abs(w3_mean) > 1e-12, w3_mean, 1.0)
    return np.where(np.abs(w3_mean) > 1e-12, w4 / denom, 0.0)


def _boot_r43_d1_vs_b2(
    Z_3d: np.ndarray,
    quads_all: Sequence[Dict[str, object]],
    d1_indices: Sequence[int],
    b2_q_indices: Sequence[int],
    t_starts: Sequence[int],
    B_boot: int,
    seed: int,
    return_replicates: bool = False,
) -> object:
    """Simultaneous B=200 shot-cluster bootstrap CIs for D1 R43, B2_df R43, and D1 - B2_df diff."""
    rng_b = np.random.default_rng(seed)
    n_shots, _, n_stab = Z_3d.shape
    W = len(t_starts)
    t_arr = np.array(t_starts, dtype=np.int64)
    tb = ((np.arange(n_shots) * CFG["n_time_blocks"]) // n_shots)[:, None]

    target_idx = list(d1_indices) + list(b2_q_indices)
    n_d1 = len(d1_indices)
    n_q = len(target_idx)
    if n_d1 == 0 or len(b2_q_indices) == 0:
        return {}

    # Pre-extract per-shot stratum IDs & 4-bit outcomes (n_q, n_shots, W)
    st_arr = np.zeros((n_q, n_shots, W), dtype=np.int32)
    bq_arr = np.zeros((n_q, n_shots, W), dtype=np.int32)
    for k, qi in enumerate(target_idx):
        q = quads_all[qi]
        rem = np.asarray(q["rem_stabs"], dtype=np.int64)
        denom = float(4 * rem.size)
        w_sum = np.zeros((n_shots, W), dtype=np.int32)
        for dt in range(4):
            w_sum += Z_3d[:, t_arr + dt, :][:, :, rem].sum(axis=2, dtype=np.int32)
        st_arr[k] = tb * CFG["n_act_bins"] + np.searchsorted(ACT_EDGES, w_sum / denom, side="right").astype(np.int32)
        (si, dti), (sj, dtj), (sk, dtk), (sl, dtl) = q["nodes"]
        bq_arr[k] = (
            (Z_3d[:, t_arr + dti, si].astype(np.int32) << 3)
            | (Z_3d[:, t_arr + dtj, sj].astype(np.int32) << 2)
            | (Z_3d[:, t_arr + dtk, sk].astype(np.int32) << 1)
            | Z_3d[:, t_arr + dtl, sl].astype(np.int32)
        )

    S_max = CFG["s_max"]
    # Point estimate on full sample
    tabs_full = np.zeros((n_q, S_max, 16), dtype=np.float64)
    for k in range(n_q):
        tabs_full[k] = np.bincount((st_arr[k] * 16 + bq_arr[k]).ravel(), minlength=S_max * 16).reshape(S_max, 16)
    r_full = _compute_quad_r43_vector(tabs_full, list(range(n_q)))
    m_d1_full = float(np.mean(r_full[:n_d1]))
    m_b2_full = float(np.mean(r_full[n_d1:]))

    d1_boots = np.zeros(B_boot, dtype=np.float64)
    b2_boots = np.zeros(B_boot, dtype=np.float64)
    diff_boots = np.zeros(B_boot, dtype=np.float64)
    for b in range(B_boot):
        ih = rng_b.integers(0, n_shots, size=n_shots)
        tb_b = np.zeros((n_q, S_max, 16), dtype=np.float64)
        for k in range(n_q):
            tb_b[k] = np.bincount((st_arr[k, ih] * 16 + bq_arr[k, ih]).ravel(), minlength=S_max * 16).reshape(S_max, 16)
        r_b = _compute_quad_r43_vector(tb_b, list(range(n_q)))
        d1_m = float(np.mean(r_b[:n_d1]))
        b2_m = float(np.mean(r_b[n_d1:]))
        d1_boots[b] = d1_m
        b2_boots[b] = b2_m
        diff_boots[b] = d1_m - b2_m

    summary: Dict[str, object] = {
        "n_d1_quads": n_d1,
        "n_b2_enclosing_quads": len(b2_q_indices),
        "B_boot": B_boot,
        "D1_mean": round(m_d1_full, 4),
        "D1_boot_mean": round(float(np.mean(d1_boots)), 4),
        "D1_boot_ci95": [round(float(np.quantile(d1_boots, 0.025)), 4), round(float(np.quantile(d1_boots, 0.975)), 4)],
        "B2_quads_mean": round(m_b2_full, 4),
        "B2_quads_boot_mean": round(float(np.mean(b2_boots)), 4),
        "B2_quads_boot_ci95": [round(float(np.quantile(b2_boots, 0.025)), 4), round(float(np.quantile(b2_boots, 0.975)), 4)],
        "diff_D1_minus_B2": round(m_d1_full - m_b2_full, 4),
        "diff_boot_mean": round(float(np.mean(diff_boots)), 4),
        "diff_boot_ci95": [round(float(np.quantile(diff_boots, 0.025)), 4), round(float(np.quantile(diff_boots, 0.975)), 4)],
    }
    if return_replicates:
        reps = {
            "r_full": [round(float(x), 6) for x in r_full],
            "d1_boots": [round(float(x), 6) for x in d1_boots],
            "b2_boots": [round(float(x), 6) for x in b2_boots],
            "diff_boots": [round(float(x), 6) for x in diff_boots],
        }
        return summary, reps
    return summary


# ---------------------------------------------------------------------------
# Part 1: Real-Willow DEV 2% & 5% Burst Stress Test & Null Barrier Check (T12-S2)
# ---------------------------------------------------------------------------

def run_part1_burst_stress_real(
    r50_rl: Dict[str, object],
    b50: Dict[str, object],
    d7_spec: Dict[str, object],
    quads_d7: Sequence[Dict[str, object]],
    rng: np.random.Generator,
) -> Dict[str, object]:
    print("\n=== PART 1 (T12-S2): Real-Willow 2% & 5% Burst Stress + M_mix2 Barrier (FP / Null / Real) ===", flush=True)
    motifs = d7_spec["motifs"]
    M3 = len(motifs)
    M4 = len(quads_d7)
    crit3 = float(chi2.ppf(1.0 - 0.05 / M3, df=1))
    crit4 = float(chi2.ppf(1.0 - 0.05 / M4, df=1))
    t_st50 = list(range(2, len(b50["bulk_ts"]) - 3, 4))

    w_rl3 = np.array([m["w_rl_x_ref"] for m in motifs], dtype=np.float64)
    fams3 = np.array([m["family"] for m in motifs])
    c_mask = fams3 == "C_distant_ctrl"
    sig_mask = ~c_mask
    d4_mask = np.array([q["family"] == "D4_distant_ctrl4" for q in quads_d7])

    Z_clean = b50["Z_hw_3d"]
    thw_cl, uhw_cl = vp.build_single_dataset_tables(Z_clean, motifs, t_st50)
    res_cl_1s = wc.xor2_g2_1sample_stratified_batch(
        thw_cl, w_null=0.0, refine_top_k=CFG["refine_top_k_o3"],
        min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
    )

    Z_rl_sim = wio.sample_dem_shots(r50_rl["mechanisms"], r50_rl["n_det"], 100_000, rng)[:, b50["det_map"]]
    trl_st, trl_un = vp.build_single_dataset_tables(Z_rl_sim, motifs, t_st50)

    def _inject(Z_in: np.ndarray, frac: float) -> np.ndarray:
        Z_b = Z_in.copy()
        n_sh, Tb, ns = Z_b.shape
        n_burst = int(round(frac * n_sh))
        decay = [0.45 * (0.92 ** k) for k in range(20)]
        for sh in rng.choice(n_sh, size=n_burst, replace=False):
            tb0 = int(rng.integers(0, Tb - len(decay) + 1))
            for k, pb in enumerate(decay):
                Z_b[sh, tb0 + k, :] ^= (rng.random(ns) < pb).astype(np.uint8)
        return Z_b

    burst_arms = {}
    barrier_result = {}
    for label, frac in (("burst_2pct", 0.02), ("burst_5pct", 0.05)):
        Z_b = _inject(Z_clean, frac)
        anat = compute_burst_anatomy(Z_b)
        thw_b, uhw_b = vp.build_single_dataset_tables(Z_b, motifs, t_st50)
        t4_b, u4_b = v3.build_single_dataset_tables_4(Z_b, quads_d7, t_st50)

        # 1-sample w_null=0: pooled vs stratified
        g1_pool, _, _ = wc.xor2_g2_1sample_batch(uhw_b[:, 0, :])
        r1_strat = wc.xor2_g2_1sample_stratified_batch(
            thw_b, w_null=0.0, refine_top_k=CFG["refine_top_k_o3"],
            min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
        )
        # 1-sample w_null=w_RL: stratified
        r1_rl_strat = wc.xor2_g2_1sample_stratified_batch(
            thw_b, w_null=w_rl3, refine_top_k=CFG["refine_top_k_o3"],
            min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
        )
        # 2-sample dd vs RL_DEM: unstratified vs stratified
        r_dd_un = wc.dd_xor2_stratified_batch(
            uhw_b, trl_un, refine_top_k=CFG["refine_top_k_o3"],
            min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
        )
        r_dd_st = wc.dd_xor2_stratified_batch(
            thw_b, trl_st, refine_top_k=CFG["refine_top_k_o3"],
            min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
        )
        # DMW 1s (pc=0.5): unstratified vs stratified
        r_dmw_un = wc.baseline_delta_method_wald_1sample(uhw_b, w_null=0.0, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
        r_dmw_st = wc.baseline_delta_method_wald_1sample(thw_b, w_null=0.0, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
        # Order-4 1s (w_null=0): pooled vs stratified
        g4_pool, _, _ = wc.xor3_g2_1sample_batch(u4_b[:, 0, :], boundary_eps=CFG["boundary_eps"])
        r4_st = wc.xor3_g2_1sample_stratified_batch(
            t4_b, w_null=0.0, refine_top_k=CFG["refine_top_k_o4"],
            min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
        )

        rec_w = float(np.corrcoef(r1_strat["w_hat"][sig_mask], res_cl_1s["w_hat"][sig_mask])[0, 1])
        rec_g2 = float(np.corrcoef(r1_strat["g2"][sig_mask], res_cl_1s["g2"][sig_mask])[0, 1])

        burst_arms[label] = {
            "anatomy": anat,
            "ctrl_o3_pooled_1s_w0": _ctrl_dist_stats(g1_pool[c_mask], crit3),
            "ctrl_o3_strat_1s_w0": _ctrl_dist_stats(r1_strat["g2"][c_mask], crit3),
            "ctrl_o3_strat_1s_wRL": _ctrl_dist_stats(r1_rl_strat["g2"][c_mask], crit3),
            "ctrl_o3_unstrat_dd_RL": _ctrl_dist_stats(r_dd_un["g2"][c_mask], crit3),
            "ctrl_o3_strat_dd_RL": _ctrl_dist_stats(r_dd_st["g2"][c_mask], crit3),
            "ctrl_o3_unstrat_dmw_1s": _ctrl_dist_stats(r_dmw_un["g2"][c_mask], crit3),
            "ctrl_o3_strat_dmw_1s": _ctrl_dist_stats(r_dmw_st["g2"][c_mask], crit3),
            "ctrl_o4_pooled_1s_w0": _ctrl_dist_stats(g4_pool[d4_mask], crit4),
            "ctrl_o4_strat_1s_w0": _ctrl_dist_stats(r4_st["g2"][d4_mask], crit4),
            "nonctrl_recovery_r_w_hat": round(rec_w, 6),
            "nonctrl_recovery_r_g2": round(rec_g2, 6),
        }
        print(
            f"  {label}: >2x={anat['frac_gt_2x_med']:.4f}, max={anat['max_rate']:.4f} | "
            f"O3 ctrl hits (pool_1s/strat_1s/unstrat_dd/strat_dd/pool_O4/strat_O4) = "
            f"{burst_arms[label]['ctrl_o3_pooled_1s_w0']['hits_bonf']}/"
            f"{burst_arms[label]['ctrl_o3_strat_1s_w0']['hits_bonf']}/"
            f"{burst_arms[label]['ctrl_o3_unstrat_dd_RL']['hits_bonf']}/"
            f"{burst_arms[label]['ctrl_o3_strat_dd_RL']['hits_bonf']}/"
            f"{burst_arms[label]['ctrl_o4_pooled_1s_w0']['hits_bonf']}/"
            f"{burst_arms[label]['ctrl_o4_strat_1s_w0']['hits_bonf']} | r(w)={rec_w:.5f}",
            flush=True,
        )

        # At 2% bursts, evaluate quad_mix2_barrier_dd on actual burst FPs vs 50 clean null vs top5 real B1
        if label == "burst_2pct":
            dists = d7_spec["dists"]
            def _cnt16(Z3: np.ndarray, m: Dict[str, object], sw: int) -> np.ndarray:
                (si, dti), (sj, dtj), (sk, dtk) = m["nodes"]
                ct = np.zeros(16, dtype=np.int64)
                for ts in t_st50:
                    idx16 = (
                        (Z3[:, ts + dti, si].astype(np.int64) << 3)
                        | (Z3[:, ts + dtj, sj].astype(np.int64) << 2)
                        | (Z3[:, ts + dtk, sk].astype(np.int64) << 1)
                        | Z3[:, ts + dtj, sw].astype(np.int64)
                    )
                    ct += np.bincount(idx16, minlength=16)
                return ct

            def _far_w(m: Dict[str, object]) -> int:
                used = {s for s, _ in m["nodes"]}
                return int(np.argmax(np.min(dists[:, sorted(used)], axis=1)))

            c_idx = np.where(c_mask)[0]
            fp_idx = c_idx[r_dd_un["g2"][c_idx] > crit3]
            if fp_idx.size > 20:
                fp_idx = fp_idx[np.argsort(-r_dd_un["g2"][fp_idx])[:20]]
            fp_dlls = []
            for ci in fp_idx:
                m = motifs[int(ci)]; sw = _far_w(m)
                qb = wc.quad_mix2_barrier_dd(_cnt16(Z_b, m, sw), _cnt16(Z_rl_sim, m, sw), seed=1000 + int(ci))
                fp_dlls.append(round(float(qb["dll_local3_vs_burst2"]), 2))

            null50_dlls = []
            for ci in c_idx[:50]:
                m = motifs[int(ci)]; sw = _far_w(m)
                qb = wc.quad_mix2_barrier_dd(_cnt16(Z_clean, m, sw), _cnt16(Z_rl_sim, m, sw), seed=2000 + int(ci))
                null50_dlls.append(round(float(qb["dll_local3_vs_burst2"]), 2))

            b1_idx = np.where(fams3 == "B1_spatial_t0")[0]
            top5_b1 = b1_idx[np.argsort(-res_cl_1s["g2"][b1_idx])[:5]]
            real_b1_dlls = []
            for bi in top5_b1:
                m = motifs[int(bi)]; sw = _far_w(m)
                qb = wc.quad_mix2_barrier_dd(_cnt16(Z_b, m, sw), _cnt16(Z_rl_sim, m, sw), seed=3000 + int(bi))
                real_b1_dlls.append(round(float(qb["dll_local3_vs_burst2"]), 2))

            barrier_result = {
                "n_burst_2pct_unstrat_dd_ctrl_fps": int(np.sum(r_dd_un["g2"][c_idx] > crit3)),
                "n_tested_burst_fps": int(len(fp_dlls)),
                "burst_fp_reject_frac_lt0": round(float(np.mean(np.array(fp_dlls) < 0.0)), 4) if fp_dlls else None,
                "burst_fp_dll_median": round(float(np.median(fp_dlls)), 2) if fp_dlls else None,
                "burst_fp_dll_sample": fp_dlls[:10],
                "clean_null50_gt0_frac": round(float(np.mean(np.array(null50_dlls) > 0.0)), 4),
                "clean_null50_dll_median": round(float(np.median(null50_dlls)), 2),
                "top5_real_B1_pass_frac": round(float(np.mean(np.array(real_b1_dlls) > 0.0)), 4),
                "top5_real_B1_dlls": real_b1_dlls,
            }
            print(
                f"  M_mix2 (unfiltered, distant witness): burst_FPs reject={barrier_result['burst_fp_reject_frac_lt0']} "
                f"(med={barrier_result['burst_fp_dll_median']}), clean_null50 pass>0={barrier_result['clean_null50_gt0_frac']} "
                f"(med={barrier_result['clean_null50_dll_median']}), real_B1={real_b1_dlls}",
                flush=True,
            )

    return {"burst_arms": burst_arms, "quad_mix2_barrier_check": barrier_result}


# ---------------------------------------------------------------------------
# Part 2: Core Split Evaluator (Runs Identically on DEV and VAL_DEV Runner!)
# ---------------------------------------------------------------------------

def evaluate_split_cohort(
    rounds: Sequence[str],  # e.g. ("r50", "r70") for DEV or ("r90", "r110", "r130", "r150") for VAL_DEV
    rounds_d7_order4: Sequence[str],
    manifest: Dict[str, object],
    loader_fn: Callable[..., Dict[str, object]],
    loader_kwargs: Optional[Dict[str, object]] = None,
    checkpoint_dir: Optional[Path] = None,
    return_sidecar: bool = False,
) -> object:
    """Deterministic unified evaluator for Order-3, Order-4, R43, and A1/A4 across DEV or VAL_DEV."""
    lkw = dict(loader_kwargs or {})
    rounds = tuple(rounds)
    rA = rounds[0]
    d7_spec = manifest["d7_spec"]
    d5_spec = manifest["d5_spec"]
    motifs_d7 = d7_spec["motifs"]
    motifs_d5 = d5_spec["motifs"]
    quads_d7 = manifest["d7_quads"]
    crit3_d7 = float(chi2.ppf(1.0 - 0.05 / len(motifs_d7), df=1))
    crit3_d5 = float(chi2.ppf(1.0 - 0.05 / len(motifs_d5), df=1))
    crit4_d7 = float(chi2.ppf(1.0 - 0.05 / len(quads_d7), df=1))
    crit48 = float(chi2.ppf(1.0 - 0.05 / 48, df=1))

    file_digests: Dict[str, Dict[str, str]] = {}
    burst_anatomies: Dict[str, Dict[str, object]] = {}
    sidecar_o3: Dict[str, Dict[str, object]] = {"d7_at_q6_7": {}, "d5_at_q4_7": {}}
    sidecar_o4: Dict[str, Dict[str, object]] = {}

    def _run_o3_patch(patch: str, spec: Dict[str, object], r_list: Sequence[str], crit: float) -> Dict[str, object]:
        motifs = spec["motifs"]
        exp_xy = np.asarray(spec["xy"], dtype=np.float64)
        fams = np.array([m["family"] for m in motifs])
        c_lbl = np.array([m["class_label"] for m in motifs])
        geom_keys = [m["geom_key"] for m in motifs]

        per_run = {}
        raw_vectors = {}
        for rnd in r_list:
            exp_rnd = int(rnd[1:])
            for basis in ("X", "Z"):
                key = f"{patch}/{basis}/{rnd}"
                run_obj = loader_fn(patch, basis, rnd, prior="rl_optimized", **lkw)
                run_si = loader_fn(patch, basis, rnd, prior="si1000", **lkw)
                file_digests[key] = {**run_obj.get("file_sha256", {}), "si1000_dem": run_si.get("file_sha256", {}).get("si1000_error_model.dem", "")}
                blk = vp.build_bulk_tensor(run_obj)
                if blk["xy"].shape != exp_xy.shape or not np.allclose(blk["xy"], exp_xy, atol=1e-9):
                    raise ValueError(f"Geometry xy mismatch on {key}: {blk['xy'].shape} vs {exp_xy.shape}")
                if blk["Z_hw_3d"].shape[2] != exp_xy.shape[0]:
                    raise ValueError(f"Stabilizer count mismatch on {key}: {blk['Z_hw_3d'].shape[2]} vs {exp_xy.shape[0]}")
                if blk["bulk_ts"] != list(range(1, exp_rnd)):
                    raise ValueError(f"Bulk round layout mismatch on {key}: len={len(blk['bulk_ts'])} for {rnd}")
                anat = compute_burst_anatomy(blk["Z_hw_3d"])
                burst_anatomies[key] = anat
                print(
                    f"  [ANATOMY] {key}: shots={anat['n_shots']} W={len(range(2, anat['T_bulk']-3, 4))} "
                    f"mean={anat['mean_rate']:.4f} med={anat['med_rate']:.4f} "
                    f">2x={anat['frac_gt_2x_med']:.5f} max={anat['max_rate']:.4f} drift={anat['quartile_drift_ratio']:.3f}",
                    flush=True,
                )
                t_st = list(range(2, len(blk["bulk_ts"]) - 3, 4))
                if len(t_st) != len(range(2, exp_rnd - 4, 4)):
                    raise ValueError(f"Window count mismatch on {key}: {len(t_st)} != {len(range(2, exp_rnd - 4, 4))}")
                m_objs = [{"family": m["family"], "nodes": [tuple(x) for x in m["nodes"]], "rem_stabs": np.asarray(m["rem_stabs"], dtype=np.int64)} for m in motifs]
                tabs, un = vp.build_single_dataset_tables(blk["Z_hw_3d"], m_objs, t_st)

                # Analytical run-matched exact DEM weights
                w_si_run = v3.exact_dem_weights(run_si["mechanisms"], blk["det_map"], m_objs, t0=10)
                w_rl_run = v3.exact_dem_weights(run_obj["mechanisms"], blk["det_map"], m_objs, t0=10)

                r_w0 = wc.xor2_g2_1sample_stratified_batch(tabs, w_null=0.0, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"])
                r_wsi = wc.xor2_g2_1sample_stratified_batch(tabs, w_null=w_si_run, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"])
                r_wrl = wc.xor2_g2_1sample_stratified_batch(tabs, w_null=w_rl_run, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"])
                r_dmw0 = wc.baseline_delta_method_wald_1sample(tabs, w_null=0.0, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
                r_dmw_si = wc.baseline_delta_method_wald_1sample(tabs, w_null=w_si_run, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
                r_dmw_rl = wc.baseline_delta_method_wald_1sample(tabs, w_null=w_rl_run, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
                r_pool_dmw0 = wc.baseline_delta_method_wald_1sample(un, w_null=0.0, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
                k3_vec = _naive_k_ijk(un[:, 0, :])

                cm = fams == "C_distant_ctrl"
                run_entry = {
                    "n_windows": len(t_st),
                    "n_stab": int(blk["xy"].shape[0]),
                    "geometry_verified": True,
                    "controls_200": {
                        "strat_1s_w0": _ctrl_dist_stats(r_w0["g2"][cm], crit),
                        "strat_1s_wSI": _ctrl_dist_stats(r_wsi["g2"][cm], crit),
                        "strat_1s_wRL": _ctrl_dist_stats(r_wrl["g2"][cm], crit),
                        "strat_dmw_w0": _ctrl_dist_stats(r_dmw0["g2"][cm], crit),
                        "pooled_dmw_w0": _ctrl_dist_stats(r_pool_dmw0["g2"][cm], crit),
                    },
                    "class_summary": {
                        "B1_ClassI": {
                            "n": int(np.sum((fams == "B1_spatial_t0") & (c_lbl == "ClassI"))),
                            "mean_w_hw": round(float(r_w0["w_hat"][(fams == "B1_spatial_t0") & (c_lbl == "ClassI")].mean()), 6),
                            "mean_w_si": round(float(w_si_run[(fams == "B1_spatial_t0") & (c_lbl == "ClassI")].mean()), 6),
                            "hits_vs_SI_lrt": int(np.sum(r_wsi["g2"][(fams == "B1_spatial_t0") & (c_lbl == "ClassI")] > crit)),
                            "hits_vs_SI_dmw": int(np.sum(r_dmw_si["g2"][(fams == "B1_spatial_t0") & (c_lbl == "ClassI")] > crit)),
                            "hits_vs_RL_lrt": int(np.sum(r_wrl["g2"][(fams == "B1_spatial_t0") & (c_lbl == "ClassI")] > crit)),
                        },
                        "B1_ClassII": {
                            "n": int(np.sum((fams == "B1_spatial_t0") & (c_lbl == "ClassII"))),
                            "mean_w_hw": round(float(r_w0["w_hat"][(fams == "B1_spatial_t0") & (c_lbl == "ClassII")].mean()), 6),
                            "hits_w0_lrt": int(np.sum(r_w0["g2"][(fams == "B1_spatial_t0") & (c_lbl == "ClassII")] > crit)),
                            "hits_w0_dmw": int(np.sum(r_dmw0["g2"][(fams == "B1_spatial_t0") & (c_lbl == "ClassII")] > crit)),
                            "hits_w0_pool_dmw": int(np.sum(r_pool_dmw0["g2"][(fams == "B1_spatial_t0") & (c_lbl == "ClassII")] > crit)),
                            "max_g2_lrt": round(float(r_w0["g2"][(fams == "B1_spatial_t0") & (c_lbl == "ClassII")].max()), 2),
                        },
                        "B2_ClassI": {
                            "n": int(np.sum((fams == "B2_spatiotemp_t01") & (c_lbl == "ClassI"))),
                            "mean_w_hw": round(float(r_w0["w_hat"][(fams == "B2_spatiotemp_t01") & (c_lbl == "ClassI")].mean()), 6),
                            "hits_vs_SI_lrt": int(np.sum(r_wsi["g2"][(fams == "B2_spatiotemp_t01") & (c_lbl == "ClassI")] > crit)),
                        },
                        "B2_ClassII": {
                            "n": int(np.sum((fams == "B2_spatiotemp_t01") & (c_lbl == "ClassII"))),
                            "mean_w_hw": round(float(r_w0["w_hat"][(fams == "B2_spatiotemp_t01") & (c_lbl == "ClassII")].mean()), 6),
                            "hits_w0_lrt": int(np.sum(r_w0["g2"][(fams == "B2_spatiotemp_t01") & (c_lbl == "ClassII")] > crit)),
                            "hits_w0_dmw": int(np.sum(r_dmw0["g2"][(fams == "B2_spatiotemp_t01") & (c_lbl == "ClassII")] > crit)),
                            "hits_w0_pool_dmw": int(np.sum(r_pool_dmw0["g2"][(fams == "B2_spatiotemp_t01") & (c_lbl == "ClassII")] > crit)),
                            "max_g2_lrt": round(float(r_w0["g2"][(fams == "B2_spatiotemp_t01") & (c_lbl == "ClassII")].max()), 2),
                        },
                        "A1_same_3r_w0": {
                            "n": int(np.sum(fams == "A1_same_3r")),
                            "hits_lrt": int(np.sum(r_w0["g2"][fams == "A1_same_3r"] > crit)),
                            "max_g2_lrt": round(float(r_w0["g2"][fams == "A1_same_3r"].max()), 2),
                        },
                    },
                }
                per_run[f"{basis}/{rnd}"] = run_entry
                _write_checkpoint(checkpoint_dir, f"o3_{patch}_{basis}_{rnd}", {"anatomy": anat, "summary": run_entry})
                if return_sidecar:
                    def _pack(res_obj: Dict[str, np.ndarray]) -> Dict[str, List[float]]:
                        return {
                            "g2": [round(float(x), 5) for x in res_obj["g2"]],
                            "z": [round(float(x), 5) for x in res_obj["z"]],
                            "w_hat": [round(float(x), 8) for x in res_obj["w_hat"]],
                        }
                    sidecar_o3[patch][f"{basis}/{rnd}"] = {
                        "strat_1s_w0": _pack(r_w0),
                        "strat_1s_wSI": _pack(r_wsi),
                        "strat_1s_wRL": _pack(r_wrl),
                        "strat_dmw_w0": _pack(r_dmw0),
                        "pooled_dmw_w0": _pack(r_pool_dmw0),
                        "naive_k3": [round(float(x), 8) for x in k3_vec],
                        "w_si_run": [round(float(x), 8) for x in w_si_run],
                    }
                raw_vectors[f"{basis}/{rnd}"] = {
                    "r_w0": r_w0, "r_wrl": r_wrl, "r_dmw0": r_dmw0, "r_pool_dmw0": r_pool_dmw0, "k3": k3_vec, "w_si": w_si_run, "blk": blk, "t_st": t_st,
                }

        # Cross-basis X vs Z correlations on each round
        cross_basis = {}
        for rnd in r_list:
            vx = raw_vectors[f"X/{rnd}"]
            vz = raw_vectors[f"Z/{rnd}"]
            cb_rec = {}
            for name, mask in (
                ("B1_ClassI", (fams == "B1_spatial_t0") & (c_lbl == "ClassI")),
                ("B1_ClassII", (fams == "B1_spatial_t0") & (c_lbl == "ClassII")),
                ("B2_ClassI", (fams == "B2_spatiotemp_t01") & (c_lbl == "ClassI")),
                ("B2_ClassII", (fams == "B2_spatiotemp_t01") & (c_lbl == "ClassII")),
            ):
                gk_sub = [geom_keys[i] for i in np.where(mask)[0]]
                cb_rec[name] = _cross_basis_metrics(
                    vx["r_w0"]["w_hat"][mask], vz["r_w0"]["w_hat"][mask],
                    vx["w_si"][mask], gk_sub,
                    dmw_x=vx["r_dmw0"]["w_hat"][mask], dmw_z=vz["r_dmw0"]["w_hat"][mask],
                    pdmw_x=vx["r_pool_dmw0"]["w_hat"][mask], pdmw_z=vz["r_pool_dmw0"]["w_hat"][mask],
                    k3_x=vx["k3"][mask], k3_z=vz["k3"][mask],
                )
            cross_basis[rnd] = cb_rec

        return {"per_run": per_run, "cross_basis": cross_basis, "raw_vectors": raw_vectors}

    d7_o3 = _run_o3_patch("d7_at_q6_7", d7_spec, rounds, crit3_d7)
    d5_o3 = _run_o3_patch("d5_at_q4_7", d5_spec, rounds, crit3_d5)

    # Order-4 & Unified R_{4/3} & A1/A4 Hotspots on d7_at_q6_7
    fams4 = np.array([q["family"] for q in quads_d7])
    q_objs = [{"family": q["family"], "nodes": [tuple(x) for x in q["nodes"]], "rem_stabs": np.asarray(q["rem_stabs"], dtype=np.int64)} for q in quads_d7]
    o4_by_run = {}
    raw_o4 = {}
    for rnd in rounds_d7_order4:
        for basis in ("X", "Z"):
            rk = f"{basis}/{rnd}"
            rv = d7_o3["raw_vectors"][rk]
            blk = rv["blk"]; t_st = rv["t_st"]
            run_rl = loader_fn("d7_at_q6_7", basis, rnd, prior="rl_optimized", **lkw)
            run_si = loader_fn("d7_at_q6_7", basis, rnd, prior="si1000", **lkw)
            w4_si_run = v3.exact_dem_weights(run_si["mechanisms"], blk["det_map"], q_objs, t0=10)
            w4_rl_run = v3.exact_dem_weights(run_rl["mechanisms"], blk["det_map"], q_objs, t0=10)

            tabs4, _ = v3.build_single_dataset_tables_4(blk["Z_hw_3d"], q_objs, t_st)
            r4_w0 = wc.xor3_g2_1sample_stratified_batch(tabs4, w_null=0.0, refine_top_k=CFG["refine_top_k_o4"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"])
            r4_wsi = wc.xor3_g2_1sample_stratified_batch(tabs4, w_null=w4_si_run, refine_top_k=CFG["refine_top_k_o4"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"])
            r4_wrl = wc.xor3_g2_1sample_stratified_batch(tabs4, w_null=w4_rl_run, refine_top_k=CFG["refine_top_k_o4"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"])
            r4_dmw0 = wc.baseline_delta_method_wald_1sample(tabs4, w_null=0.0, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])

            fam_rec = {}
            for fam in sorted(set(fams4)):
                fm = fams4 == fam
                fam_rec[fam] = {
                    "n": int(fm.sum()),
                    "mean_w4_hw": round(float(r4_w0["w_hat"][fm].mean()), 6),
                    "mean_w4_si": round(float(w4_si_run[fm].mean()), 6),
                    "hits_w0_lrt": int(np.sum(r4_w0["g2"][fm] > crit4_d7)),
                    "hits_w0_dmw": int(np.sum(r4_dmw0["g2"][fm] > crit4_d7)),
                    "hits_vs_SI_lrt": int(np.sum(r4_wsi["g2"][fm] > crit4_d7)),
                    "hits_vs_RL_lrt": int(np.sum(r4_wrl["g2"][fm] > crit4_d7)),
                    "max_g2_w0": round(float(r4_w0["g2"][fm].max()), 2),
                }
            d4m = fams4 == "D4_distant_ctrl4"
            ctrl4_w0 = _ctrl_dist_stats(r4_w0["g2"][d4m], crit4_d7)
            ctrl4_w0["mean_w4_hat"] = round(float(r4_w0["w_hat"][d4m].mean()), 8)
            o4_entry = {
                "n_windows": len(t_st),
                "controls_100": {
                    "strat_1s_w0": ctrl4_w0,
                    "strat_1s_wRL": _ctrl_dist_stats(r4_wrl["g2"][d4m], crit4_d7),
                    "strat_dmw_w0": _ctrl_dist_stats(r4_dmw0["g2"][d4m], crit4_d7),
                },
                "by_family": fam_rec,
            }
            o4_by_run[rk] = o4_entry
            _write_checkpoint(checkpoint_dir, f"o4_d7_{basis}_{rnd}", o4_entry)
            if return_sidecar:
                def _pack4(res_obj: Dict[str, np.ndarray]) -> Dict[str, List[float]]:
                    return {
                        "g2": [round(float(x), 5) for x in res_obj["g2"]],
                        "z": [round(float(x), 5) for x in res_obj["z"]],
                        "w_hat": [round(float(x), 8) for x in res_obj["w_hat"]],
                    }
                sidecar_o4[rk] = {
                    "strat_1s_w0": _pack4(r4_w0),
                    "strat_1s_wSI": _pack4(r4_wsi),
                    "strat_1s_wRL": _pack4(r4_wrl),
                    "strat_dmw_w0": _pack4(r4_dmw0),
                    "w4_si_run": [round(float(x), 8) for x in w4_si_run],
                }
            raw_o4[rk] = {"r4_w0": r4_w0, "r4_dmw0": r4_dmw0, "tabs4": tabs4, "blk": blk, "t_st": t_st}

    # Cross-basis Order-4 correlation
    o4_cb = {}
    for rnd in rounds_d7_order4:
        vx4, vz4 = raw_o4[f"X/{rnd}"], raw_o4[f"Z/{rnd}"]
        cb4 = {}
        for fam in ("D1_diamond_t0", "D2_fwd_XZ_0011", "D2_fwd_ZX_0011", "D2_mixed_SI_gt0", "D2_mixed_SI_eq0"):
            fm = fams4 == fam
            cb4[fam] = {
                "weft_r_XZ": round(float(np.corrcoef(vx4["r4_w0"]["w_hat"][fm], vz4["r4_w0"]["w_hat"][fm])[0, 1]), 4),
                "dmw_r_XZ": round(float(np.corrcoef(vx4["r4_dmw0"]["w_hat"][fm], vz4["r4_dmw0"]["w_hat"][fm])[0, 1]), 4),
            }
        o4_cb[rnd] = cb4

    # Unified R_{4/3} with B=200 shot-cluster bootstrap CIs on primary X/rA run
    d1_indices = manifest["h3_frozen"]["d1_quad_indices"]
    b2_q_indices = manifest["h3_frozen"]["b2_unique_quad_indices"]
    rv_primary = raw_o4[f"X/{rA}"]
    r43_x_res = _boot_r43_d1_vs_b2(
        rv_primary["blk"]["Z_hw_3d"], q_objs, d1_indices, b2_q_indices, rv_primary["t_st"],
        B_boot=200, seed=2026120801, return_replicates=return_sidecar,
    )
    rv_secondary = raw_o4[f"Z/{rA}"]
    r43_z_res = _boot_r43_d1_vs_b2(
        rv_secondary["blk"]["Z_hw_3d"], q_objs, d1_indices, b2_q_indices, rv_secondary["t_st"],
        B_boot=200, seed=2026120802, return_replicates=return_sidecar,
    )
    if return_sidecar:
        r43_primary, r43_x_reps = r43_x_res
        r43_z_primary, r43_z_reps = r43_z_res
    else:
        r43_primary = r43_x_res
        r43_z_primary = r43_z_res
        r43_x_reps = None
        r43_z_reps = None
    _write_checkpoint(checkpoint_dir, "r43_unified", {"X_primary": r43_primary, "Z_primary": r43_z_primary})

    # H4: Frozen Class II Top-10 cross-run replication + Persistent A1/A4 Hotspots + Decoder-Prior RL_DEM note
    all_run_keys = [f"{basis}/{rnd}" for rnd in rounds for basis in ("X", "Z")]
    h4f = manifest["h4_frozen"]
    top10_c2_idx = np.asarray(h4f["class2_top10_indices"], dtype=np.int64)
    top10_c2_signs = np.asarray(h4f["class2_top10_signs_dev"], dtype=np.float64)
    h4_c2_rep = {}
    for rk in all_run_keys:
        v = d7_o3["raw_vectors"][rk]["r_w0"]
        same_s = int(np.sum((v["z"][top10_c2_idx] * top10_c2_signs) > 0.0))
        bonf_s = int(np.sum(v["g2"][top10_c2_idx] > crit3_d7))
        h4_c2_rep[rk] = {"n_tested": int(top10_c2_idx.size), "n_same_sign": same_s, "n_bonf_sig": bonf_s}

    # Decoder-prior vs_RL_DEM characterization (including Z/rA and Z/rB sign checks, T12-S7)
    top10_rl_idx = np.asarray(h4f["decoder_prior_top10_rl_indices"], dtype=np.int64)
    top10_rl_signs = np.asarray(h4f["decoder_prior_top10_rl_signs_dev"], dtype=np.float64)
    rl_prior_rep = {}
    for rk in all_run_keys:
        v = d7_o3["raw_vectors"][rk]["r_wrl"]
        rl_prior_rep[rk] = {
            "n_tested": int(top10_rl_idx.size),
            "n_same_sign": int(np.sum((v["z"][top10_rl_idx] * top10_rl_signs) > 0.0)),
            "n_bonf_sig": int(np.sum(v["g2"][top10_rl_idx] > crit3_d7)),
        }

    # Persistent A1 / A4 Single-Stabilizer Hotspots (Stratified 1-sample)
    dists_d7 = np.hypot(
        np.array(d7_spec["xy"])[:, 0:1] - np.array(d7_spec["xy"])[:, 0:1].T,
        np.array(d7_spec["xy"])[:, 1:2] - np.array(d7_spec["xy"])[:, 1:2].T,
    )
    a4_q_objs = [
        {"family": "A4", "nodes": ((s, 0), (s, 1), (s, 2), (s, 3)), "rem_stabs": np.where(dists_d7[s] >= 4.0)[0]}
        for s in range(48)
    ]
    a1_indices = np.array([i for i, m in enumerate(d7_spec["motifs"]) if m["family"] == "A1_same_3r"], dtype=np.int64)
    hotspot_stabs = list(h4f["persistent_hotspot_stabs"])
    hotspot_summary = {}
    for s in hotspot_stabs:
        hotspot_summary[str(s)] = {"xy": d7_spec["xy"][s], "runs": {}}
    for rk in all_run_keys:
        rv = d7_o3["raw_vectors"][rk]
        tabs4_a4, _ = v3.build_single_dataset_tables_4(rv["blk"]["Z_hw_3d"], a4_q_objs, rv["t_st"])
        r_a4 = wc.xor3_g2_1sample_stratified_batch(tabs4_a4, w_null=0.0, refine_top_k=48, min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"])
        for s in hotspot_stabs:
            a1_i = int(a1_indices[s])
            hotspot_summary[str(s)]["runs"][rk] = {
                "A1_z": round(float(rv["r_w0"]["z"][a1_i]), 2),
                "A1_sig": bool(rv["r_w0"]["g2"][a1_i] > crit3_d7),
                "A1_sig_48": bool(rv["r_w0"]["g2"][a1_i] > crit48),
                "A4_z": round(float(r_a4["z"][s]), 2),
                "A4_sig_48": bool(r_a4["g2"][s] > crit48),
            }

    _write_checkpoint(checkpoint_dir, "h4_class2_and_hotspots", {"class2_top10_rep": h4_c2_rep, "persistent_hotspots": hotspot_summary})
    summary_out = {
        "canonical_config": CFG,
        "rounds_evaluated": list(rounds),
        "file_sha256": file_digests,
        "burst_anatomies": burst_anatomies,
        "d7_order3": {"crit_g2": round(crit3_d7, 3), "per_run": d7_o3["per_run"], "cross_basis": d7_o3["cross_basis"]},
        "d5_order3": {"crit_g2": round(crit3_d5, 3), "per_run": d5_o3["per_run"], "cross_basis": d5_o3["cross_basis"]},
        "d7_order4": {"M4": len(quads_d7), "crit_g2": round(crit4_d7, 3), "by_run": o4_by_run, "cross_basis": o4_cb},
        "r43_unified": {"X_primary": r43_primary, "Z_primary": r43_z_primary, "distinct_data_qubits": h4f["distinct_data_qubits_b2"]},
        "h4_class2_and_hotspots": {"class2_top10_rep": h4_c2_rep, "persistent_hotspots": hotspot_summary},
        "decoder_prior_characterization_vs_RL_DEM": {"top10_rl_rep": rl_prior_rep},
    }
    if return_sidecar:
        sidecar_out = {
            "rounds_evaluated": list(rounds),
            "order3_per_motif": sidecar_o3,
            "order4_per_quad": sidecar_o4,
            "r43_bootstrap_replicates": {"X_primary": r43_x_reps, "Z_primary": r43_z_reps},
        }
        return summary_out, sidecar_out
    return summary_out


def build_frozen_dev_manifest() -> Dict[str, object]:
    """Construct frozen_dev_manifest_v05 strictly from DEV r50 geometry & r50 Class II / B2_df."""
    d7_spec = build_patch_order3_spec("d7_at_q6_7")
    d5_spec = build_patch_order3_spec("d5_at_q4_7")

    r_x50 = wio.load_willow_dev_run("d7_at_q6_7", "X", "r50", prior="rl_optimized")
    r_si = wio.load_willow_dev_run("d7_at_q6_7", "X", "r50", prior="si1000")
    bx50 = vp.build_bulk_tensor(r_x50)
    t_st50 = list(range(2, len(bx50["bulk_ts"]) - 3, 4))

    quads_raw = v4.enumerate_unique_quads_with_mixed(
        d7_spec["xy_arr"], d7_spec["dists"], d7_spec["sched"], r_si["mechanisms"], d7_spec["det_map_ref"]
    )
    w4_si_d7 = v3.exact_dem_weights(r_si["mechanisms"], bx50["det_map"], quads_raw, t0=10)
    w4_rl_d7 = v3.exact_dem_weights(r_x50["mechanisms"], bx50["det_map"], quads_raw, t0=10)
    d7_quads = []
    for qi, q in enumerate(quads_raw):
        d7_quads.append({
            "idx": qi,
            "family": q["family"],
            "nodes": [[int(s), int(dt)] for s, dt in q["nodes"]],
            "rem_stabs": [int(x) for x in q["rem_stabs"].tolist()],
            "data_xy": q.get("data_xy"),
            "w4_si_ref": float(w4_si_d7[qi]),
            "w4_rl_x_ref": float(w4_rl_d7[qi]),
        })

    # Compute d7/X/r50 stratified 1s scores to freeze H3 B2_df quads & H4 top-10 lists
    m_objs = [{"family": m["family"], "nodes": [tuple(x) for x in m["nodes"]], "rem_stabs": np.asarray(m["rem_stabs"], dtype=np.int64)} for m in d7_spec["motifs"]]
    tabs50, _ = vp.build_single_dataset_tables(bx50["Z_hw_3d"], m_objs, t_st50)
    w_rl50 = np.array([m["w_rl_x_ref"] for m in d7_spec["motifs"]], dtype=np.float64)
    r_w0 = wc.xor2_g2_1sample_stratified_batch(tabs50, w_null=0.0, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"])
    r_wrl = wc.xor2_g2_1sample_stratified_batch(tabs50, w_null=w_rl50, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"], max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"])

    # Freeze H3: all 25 D1 quads + unique geometric enclosing quads for top-15 interior B2_df triples
    d1_indices = [q["idx"] for q in d7_quads if q["family"] == "D1_diamond_t0"]
    b2_df_indices = [m["idx"] for m in d7_spec["motifs"] if m["is_b2_doubly_forbidden"]]
    b2_sorted = sorted(b2_df_indices, key=lambda idx: -float(r_w0["g2"][idx]))[:15]

    d2_c2_quads = [
        (q["idx"], frozenset(tuple(x) for x in q["nodes"]), q["data_xy"])
        for q in d7_quads
        if q["family"] in ("D2_fwd_XZ_0011", "D2_fwd_ZX_0011", "D2_mixed_SI_eq0")
    ]
    b2_unique_quads = []
    seen_q = set()
    b2_dq_set = set()
    covered_triples = []
    for bi in b2_sorted:
        m_set = frozenset(tuple(x) for x in d7_spec["motifs"][bi]["nodes"])
        enc = [(qi, dxy) for qi, qs, dxy in d2_c2_quads if m_set.issubset(qs)]
        assert len(enc) <= 1, f"Ambiguous enclosing quads for B2_df triple {bi}: {enc}"
        if len(enc) == 1:
            qi, dxy = enc[0]
            covered_triples.append(int(bi))
            b2_dq_set.add(tuple(dxy))
            if qi not in seen_q:
                seen_q.add(qi)
                b2_unique_quads.append(int(qi))

    # Freeze H4 Class II top-10 (B1 + B2) + decoder-prior RL top-10 (for T12-S7 descriptive check)
    c2_b1b2 = [
        m["idx"] for m in d7_spec["motifs"]
        if m["class_label"] == "ClassII" and m["family"] in ("B1_spatial_t0", "B2_spatiotemp_t01")
    ]
    top10_c2 = sorted(c2_b1b2, key=lambda i: -float(r_w0["g2"][i]))[:10]
    top10_c2_signs = [1 if r_w0["z"][i] >= 0 else -1 for i in top10_c2]

    sig_b1b2 = [m["idx"] for m in d7_spec["motifs"] if m["family"] in ("B1_spatial_t0", "B2_spatiotemp_t01")]
    top10_rl = sorted(sig_b1b2, key=lambda i: -float(r_wrl["g2"][i]))[:10]
    top10_rl_signs = [1 if r_wrl["z"][i] >= 0 else -1 for i in top10_rl]

    # Strip unserializable numpy arrays from specs for JSON manifest
    def _clean_spec(sp: Dict[str, object]) -> Dict[str, object]:
        return {k: sp[k] for k in ("patch", "xy", "stab_types", "M3", "motifs")}

    return {
        "track": "12_weft_qec",
        "version": "v0.5",
        "canonical_config": CFG,
        "d7_spec": _clean_spec(d7_spec),
        "d5_spec": _clean_spec(d5_spec),
        "d7_quads": d7_quads,
        "h3_frozen": {
            "d1_quad_indices": d1_indices,
            "top15_b2_df_indices": [int(x) for x in b2_sorted],
            "covered_b2_df_indices": covered_triples,
            "b2_unique_quad_indices": b2_unique_quads,
            "b2_distinct_data_qubits": sorted([list(x) for x in b2_dq_set]),
        },
        "h4_frozen": {
            "class2_top10_indices": [int(x) for x in top10_c2],
            "class2_top10_signs_dev": top10_c2_signs,
            "decoder_prior_top10_rl_indices": [int(x) for x in top10_rl],
            "decoder_prior_top10_rl_signs_dev": top10_rl_signs,
            "persistent_hotspot_stabs": [0, 26, 13, 14],
            "distinct_data_qubits_b2": len(b2_dq_set),
        },
        # Keep in-memory helpers for Part 1
        "_d7_spec_mem": d7_spec,
        "_r_x50": r_x50,
        "_bx50": bx50,
        "_quads_raw": quads_raw,
    }


def run_part3_ratio_algebra() -> Dict[str, object]:
    """Pure first-order algebraic identity check: w_1234 = eps*q^4, R_{4/3} = q (T12-S6)."""
    w_bg4 = np.array([0.04, 0.035, 0.045, 0.038, 0.008, 0.006, 0.005, 0.007, 0.006, 0.005, 0.0, 0.0, 0.0, 0.0, 0.0])
    p_bg4 = wc.xor4_dem_probs(w_bg4)
    eps_mix = 0.004
    rows = []
    for q_val in (0.15, 0.25, 0.40, 0.50):
        p_leak_cond = np.zeros(16, dtype=np.float64)
        p_fl = np.array([(q_val ** bin(b).count("1")) * ((1.0 - q_val) ** (4 - bin(b).count("1"))) for b in range(16)], dtype=np.float64)
        for b0 in range(16):
            for bf in range(16):
                p_leak_cond[b0 ^ bf] += p_bg4[b0] * p_fl[bf]
        p_mix = (1.0 - eps_mix) * p_bg4 + eps_mix * p_leak_cond
        w4_ex = float(wc.xor4_dem_w_from_probs(p_mix)[14])
        p3_m = p_mix.reshape(2, 2, 2, 2).sum(axis=3).reshape(8)
        w3_ex = float(wc.xor_dem_w_from_probs(p3_m)[6])
        rows.append({
            "q": q_val, "eps_mix": eps_mix,
            "w1234_exact": round(w4_ex, 8), "eps_q4_asymp": round(eps_mix * (q_val ** 4), 8),
            "w123_exact": round(w3_ex, 8), "eps_q3_asymp": round(eps_mix * (q_val ** 3), 8),
            "R43_exact": round(w4_ex / w3_ex, 4),
        })
    return {"note": "Pure exact first-order algebra under conditionally independent flips; no hardware mechanism claim.", "rows": rows}


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20261208)

    manifest_full = build_frozen_dev_manifest()
    d7_spec_mem = manifest_full.pop("_d7_spec_mem")
    r_x50 = manifest_full.pop("_r_x50")
    bx50 = manifest_full.pop("_bx50")
    quads_raw = manifest_full.pop("_quads_raw")

    part1 = run_part1_burst_stress_real(r_x50, bx50, d7_spec_mem, quads_raw, rng)
    print("\n=== PART 2: Unified Canonical DEV Evaluation (d7 & d5, X/Z x r50/r70) ===", flush=True)
    part2 = evaluate_split_cohort(
        rounds=("r50", "r70"),
        rounds_d7_order4=("r50", "r70"),
        manifest=manifest_full,
        loader_fn=wio.load_willow_dev_run,
    )
    part3_alg = run_part3_ratio_algebra()

    # Save frozen manifest cleanly (without private keys)
    manifest_full["dev_r43_reference"] = part2["r43_unified"]
    manifest_full["dev_h4_reference"] = part2["h4_class2_and_hotspots"]
    MANIFEST_PATH.write_text(json.dumps(manifest_full, indent=2), encoding="utf-8")

    elapsed = round(time.time() - t0, 2)
    out = {
        "track": "12_weft_qec",
        "version": "v0.5",
        "split_scope": "DEV_ONLY",
        "elapsed_sec": elapsed,
        "part1_burst_stress_2pct_5pct": part1,
        "part2_dev_tomography": part2,
        "part3_ratio_algebra_only": part3_alg,
    }
    RESULTS_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nDONE v05_willow_dev_unified in {elapsed:.1f}s -> {RESULTS_PATH} & {MANIFEST_PATH}", flush=True)


if __name__ == "__main__":
    main()

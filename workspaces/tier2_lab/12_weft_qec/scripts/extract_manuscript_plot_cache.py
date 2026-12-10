#!/usr/bin/env python3
"""
Read-only manuscript plot cache extractor for Track 12 (WEFT-QEC).

Reads ONLY already-unsealed local Willow caches (`DEV` r50..r70, `VAL_DEV` r90..r150,
`VAULT_FINAL` r170..r250) plus committed manifests/results, and runs one seeded
synthetic oracle-fail sample (Gate 2) for visualization.
NEVER touches sealed external archives (`72Q`, `6804040`, `repetition`, `obs_flips_*`)
and NEVER modifies any locked file in `LOCK_SHA256.txt` or `LOCK_VAULT_FINAL_SHA256.txt`.
"""

from __future__ import annotations

import gc
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.stats import chi2

SCRIPTS_DIR = Path(__file__).resolve().parent
TRACK_DIR = SCRIPTS_DIR.parent
RESULTS_DIR = TRACK_DIR / "results"
MANIFEST_PATH = RESULTS_DIR / "frozen_dev_manifest_v05.json"
OUT_PATH = RESULTS_DIR / "manuscript_plot_cache_raw_diagnostics.json"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import vault_guard
import willow_io as wio
import weft_qec_core as wc
import v01_qec_oracle_gate as v01
import v02_willow_dev_probe as vp
import v03_willow_hyperedge_tomography as v3

FORBIDDEN_TOKENS = ("72q", "6804040", "repetition", "obs_flips")


def _atomic_write_json(path: Path, payload: Dict[str, Any]) -> None:
    raw = json.dumps(payload, indent=2, allow_nan=False)
    for tok in FORBIDDEN_TOKENS:
        if tok in raw.lower():
            raise ValueError(f"Refusing write: forbidden token {tok!r} in output JSON")
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(raw + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _load_run_by_split(split: str, patch: str, basis: str, rnd: str, prior: str = "rl_optimized") -> Dict[str, Any]:
    if split == "dev":
        return wio.load_willow_dev_run(patch, basis, rnd, prior=prior)
    if split == "val_dev":
        return wio.load_willow_val_dev_run(patch, basis, rnd, prior=prior, confirm_audit1_go=True)
    if split == "vault_final":
        return wio.load_willow_vault_final_run(patch, basis, rnd, prior=prior, confirm_audit3_preunseal_go=True)
    raise ValueError(f"Unsupported split: {split}")


def _extract_shot_hist_and_strata(
    Z_hw_3d: np.ndarray,
    motif_rem_stabs: np.ndarray,
    t_starts: Sequence[int],
    act_edges: np.ndarray,
    n_time_blocks: int = 4,
) -> Dict[str, Any]:
    """Compute 60-bin per-shot bulk rate histogram + 4x4 distant-activity strata occupancy."""
    n_shots, _, _ = Z_hw_3d.shape
    shot_rates = Z_hw_3d.mean(axis=(1, 2))
    bin_edges = np.round(np.linspace(0.0, 0.30, 61), 4)
    in_range = shot_rates[shot_rates <= 0.30]
    counts, _ = np.histogram(in_range, bins=bin_edges)
    overflow = int(np.sum(shot_rates > 0.30))

    quantiles = {
        k: round(float(np.quantile(shot_rates, q)), 6)
        for k, q in (("p01", 0.01), ("p05", 0.05), ("p25", 0.25), ("p50", 0.50), ("p75", 0.75), ("p95", 0.95), ("p99", 0.99))
    }
    quantiles["max"] = round(float(np.max(shot_rates)), 6)

    # 16 strata: 4 time blocks x 4 fixed-width distant-activity bins on `motif_rem_stabs`
    W = len(t_starts)
    t_arr = np.asarray(t_starts, dtype=np.int64)
    win_rem = np.zeros((n_shots, W), dtype=np.float64)
    denom = float(4 * motif_rem_stabs.size)
    for dt in range(4):
        win_rem += Z_hw_3d[:, t_arr + dt, :][:, :, motif_rem_stabs].sum(axis=2)
    rem_rates = (win_rem / denom).reshape(-1)

    tb_idx = np.repeat((np.arange(n_shots) * n_time_blocks) // n_shots, W)
    act_bin = np.searchsorted(act_edges, rem_rates, side="right")
    n_act_bins = int(act_edges.size) + 1

    occ = np.zeros((n_time_blocks, n_act_bins), dtype=np.int64)
    mean_rem: List[List[Any]] = []
    for tb in range(n_time_blocks):
        row_means: List[Any] = []
        for ab in range(n_act_bins):
            mask = (tb_idx == tb) & (act_bin == ab)
            cnt = int(np.sum(mask))
            occ[tb, ab] = cnt
            row_means.append(round(float(rem_rates[mask].mean()), 6) if cnt > 0 else None)
        mean_rem.append(row_means)

    return {
        "n_shots": int(n_shots),
        "n_windows": int(W),
        "n_total_window_rows": int(n_shots * W),
        "hist_bin_edges": [float(x) for x in bin_edges],
        "hist_counts": [int(x) for x in counts],
        "hist_overflow_gt_030": overflow,
        "shot_rate_quantiles": quantiles,
        "act_edges": [float(x) for x in act_edges],
        "n_time_blocks": int(n_time_blocks),
        "strata_occupancy_4x4": occ.tolist(),
        "strata_mean_remote_rate_4x4": mean_rem,
    }


def _profile_curve_grid(w_hat: float, se_prof: float) -> np.ndarray:
    """Build 41-point sorted grid covering both [w_hat - 4*se, w_hat + 4*se] and w0=0."""
    lo_peak = w_hat - 4.0 * se_prof
    hi_peak = w_hat + 4.0 * se_prof
    if 0.0 >= lo_peak and 0.0 <= hi_peak:
        pts = np.linspace(lo_peak, hi_peak, 39)
        grid = np.unique(np.concatenate([pts, [0.0, w_hat]]))
    else:
        pts_peak = np.linspace(lo_peak, hi_peak, 25)
        if 0.0 < lo_peak:
            pts_bridge = np.linspace(0.0, lo_peak, 15, endpoint=False)
        else:
            pts_bridge = np.linspace(hi_peak, 0.0, 15)[1:]
        grid = np.unique(np.concatenate([pts_peak, pts_bridge, [0.0, w_hat]]))
    return grid


def _compute_profile_lrt_exemplar(
    tabs_1: np.ndarray,
    order: int,
    cfg: Dict[str, Any],
    ref_g2: float,
    ref_w_hat: float,
) -> Dict[str, Any]:
    """Compute exact point estimate, parity check, and profile-LRT vs Wald deviance curve."""
    fn = wc.xor2_g2_1sample_stratified_batch if order == 3 else wc.xor3_g2_1sample_stratified_batch
    res0 = fn(
        tabs_1,
        w_null=0.0,
        refine_top_k=None,
        min_stratum_n=int(cfg["min_stratum_n"]),
        boundary_eps=float(cfg["boundary_eps"]),
        max_iter_h0=int(cfg["max_iter_h0"]),
        max_iter_h1=int(cfg["max_iter_h1"]),
    )
    g2_0 = float(res0["g2"][0])
    z_rao_0 = float(res0["z_rao"][0])
    g2_rao_0 = z_rao_0 ** 2
    w_hat = float(res0["w_hat"][0])
    se_prof = float(res0["se_prof"][0])
    # Full-batch runner only runs H1 Newton on top-k / |z_rao|>=rao_pre_thresh; unrefined low-|z| motifs report z_rao^2.
    matches_exact = (abs(g2_0 - ref_g2) <= 5e-4) and (abs(w_hat - ref_w_hat) <= 1e-6)
    matches_rao = (ref_g2 < 4.0) and (abs(g2_rao_0 - ref_g2) <= 5e-4)
    if not (matches_exact or matches_rao):
        raise AssertionError(
            f"Profile LRT exemplar parity mismatch: got (g2={g2_0}, g2_rao={g2_rao_0}, w_hat={w_hat}) "
            f"vs sidecar ({ref_g2}, {ref_w_hat})"
        )

    w0_grid = _profile_curve_grid(w_hat, se_prof)
    tabs_rep = np.repeat(tabs_1, w0_grid.size, axis=0)
    prof_res = fn(
        tabs_rep,
        w_null=w0_grid,
        refine_top_k=None,
        min_stratum_n=int(cfg["min_stratum_n"]),
        boundary_eps=float(cfg["boundary_eps"]),
        max_iter_h0=int(cfg["max_iter_h0"]),
        max_iter_h1=int(cfg["max_iter_h1"]),
    )
    wald_g2 = ((w_hat - w0_grid) / max(se_prof, 1e-12)) ** 2

    pooled = tabs_1[0].sum(axis=0).astype(int).tolist()
    return {
        "order": int(order),
        "g2_at_w0_eq_0": round(g2_0, 5),
        "g2_sidecar_batch": round(ref_g2, 5),
        "w_hat": round(w_hat, 8),
        "se_prof": round(se_prof, 8),
        "n_active_strata": int(res0["n_active_strata"][0]),
        "pooled_table": pooled,
        "strata_tables_16xC": tabs_1[0].astype(int).tolist(),
        "w0_grid": [round(float(x), 8) for x in w0_grid],
        "g2_profile_lrt": [round(float(x), 5) for x in prof_res["g2"]],
        "g2_wald_quadratic": [round(float(x), 5) for x in wald_g2],
    }


def _extract_synthetic_oracle_fail_sample(cfg: Dict[str, Any], seed: int = 20261210) -> Dict[str, Any]:
    """One deterministic seeded realization of v05 Gate 2 burst+drift+collider oracle traps."""
    rng = np.random.default_rng(seed)
    stencil = v01.build_surface_code_stencil()
    M = int(stencil["M"])
    T = (M * (M - 1) * (M - 2)) // 6
    crit_g2 = float(chi2.ppf(1.0 - 0.05 / T, df=1))
    crit_z = math.sqrt(crit_g2)
    N = 150_000
    drift = np.array([0.65, 0.85, 1.15, 1.45])

    ZA, ZremA, tA = v01.simulate_qec_xor_dem(
        rng, N, stencil, p1=0.009, p2_space=0.007, p2_time=0.008, p2_hook=0.005,
        n_blocks=4, drift_scales=drift, burst_prob=0.003, burst_flip=0.40,
    )
    ZB, ZremB, tB = v01.simulate_qec_xor_dem(
        rng, N, stencil, p1=0.009, p2_space=0.007, p2_time=0.008, p2_hook=0.005,
        n_blocks=4, drift_scales=None, burst_prob=0.0,
    )

    tA0 = wc.extract_all_stratified_tables(ZA)["tables"]
    tB0 = wc.extract_all_stratified_tables(ZB)["tables"]
    r_un_dd = wc.dd_xor2_stratified_batch(
        tA0, tB0, refine_top_k=int(cfg["refine_top_k_o3"]),
        min_stratum_n=int(cfg["min_stratum_n"]), boundary_eps=float(cfg["boundary_eps"]),
    )

    m_w3 = ZA.sum(axis=1) == 3
    t_w3 = wc.extract_all_stratified_tables(ZA[m_w3])["tables"][:, 0].astype(np.float64) + 0.5
    z_in = np.sum(wc.SIGN_VEC_PRIMAL * np.log(t_w3), axis=-1) / np.sqrt(np.sum(1.0 / t_w3, axis=-1))
    g2_in = z_in ** 2
    sig_in = np.abs(z_in) > crit_z

    stAq, stBq, Sq = wc.compute_joint_strata_pair(ZremA, tA, ZremB, tB, n_act_bins=6, method="quantile")
    rq = wc.dd_xor2_stratified_batch(
        wc.extract_all_stratified_tables(ZA, strata=stAq, n_strata=Sq)["tables"],
        wc.extract_all_stratified_tables(ZB, strata=stBq, n_strata=Sq)["tables"],
        refine_top_k=int(cfg["refine_top_k_o3"]), min_stratum_n=int(cfg["min_stratum_n"]), boundary_eps=float(cfg["boundary_eps"]),
    )

    stA, S_fw = wc.compute_fixed_activity_strata(ZremA, tA)
    sA = wc.extract_all_stratified_tables(ZA, strata=stA, n_strata=S_fw)["tables"]
    r_1s = wc.xor2_g2_1sample_stratified_batch(
        sA, w_null=0.0, refine_top_k=int(cfg["refine_top_k_o3"]),
        min_stratum_n=int(cfg["min_stratum_n"]), boundary_eps=float(cfg["boundary_eps"]),
    )

    def _pack(arr: np.ndarray, extra: Dict[str, Any] | None = None) -> Dict[str, Any]:
        s = np.sort(np.asarray(arr, dtype=np.float64))
        out = {
            "n_tests": int(s.size),
            "mean_g2": round(float(np.mean(s)), 4),
            "emp_q999": round(float(np.quantile(s, 0.999)), 3),
            "max_g2": round(float(s[-1]), 3),
            "n_bonf_hits": int(np.sum(s > crit_g2)),
            "g2_sorted": [round(float(x), 3) for x in s],
        }
        if extra:
            out.update(extra)
        return out

    return {
        "seed": int(seed),
        "N": int(N),
        "M_stencil": int(M),
        "n_triples": int(T),
        "crit_g2": round(crit_g2, 3),
        "drift_scales": drift.tolist(),
        "burst_prob": 0.003,
        "burst_flip": 0.40,
        "arms": {
            "unstratified_dd": _pack(r_un_dd["g2"]),
            "inwindow_collider": _pack(
                g2_in,
                {
                    "n_w3_shots": int(np.sum(m_w3)),
                    "negative_sign_frac_among_sig": round(float(np.mean(z_in[sig_in] < 0.0)), 4) if np.any(sig_in) else None,
                },
            ),
            "quantile_disjoint": _pack(rq["g2"]),
            "canonical_fixed_width_distant_lrt": _pack(r_1s["g2"]),
        },
    }


def main() -> None:
    man = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    cfg = man["canonical_config"]
    act_edges = np.asarray(cfg["act_edges"], dtype=np.float64)

    dev_res = json.loads((RESULTS_DIR / "v05_willow_dev_unified.json").read_text(encoding="utf-8"))
    val_res = json.loads((RESULTS_DIR / "val_dev_audit2_results.json").read_text(encoding="utf-8"))
    vf_res = json.loads((RESULTS_DIR / "vault_final_audit3_results.json").read_text(encoding="utf-8"))
    vf_sidecar = json.loads((RESULTS_DIR / "vault_final_audit3_sidecar.json").read_text(encoding="utf-8"))

    ref_burst_anatomies = {
        **dev_res["part2_dev_tomography"]["burst_anatomies"],
        **val_res["results"]["burst_anatomies"],
        **vf_res["results"]["burst_anatomies"],
    }

    split_rounds = [
        ("dev", ("r50", "r70")),
        ("val_dev", ("r90", "r110", "r130", "r150")),
        ("vault_final", ("r170", "r190", "r210", "r230", "r250")),
    ]
    round_banner_runs = {"X/r50", "X/r90", "X/r170", "Z/r170"}
    hist_target_runs = {"X/r50", "Z/r50", "X/r90", "Z/r90", "X/r170", "Z/r170"}

    top_class2_idx = int(man["h4_frozen"]["class2_top10_indices"][0])
    top_class2_motif = man["d7_spec"]["motifs"][top_class2_idx]
    top_class2_rem = np.asarray(top_class2_motif["rem_stabs"], dtype=np.int64)

    per_stab_rates: Dict[str, Any] = {}
    mean_rate_by_round: Dict[str, List[float]] = {}
    hist_and_strata: Dict[str, Any] = {}
    exemplars: Dict[str, Any] = {}

    for split, rnds in split_rounds:
        for patch in ("d7_at_q6_7", "d5_at_q4_7"):
            exp_xy = np.asarray(man["d7_spec" if patch == "d7_at_q6_7" else "d5_spec"]["xy"], dtype=np.float64)
            for rnd in rnds:
                for basis in ("X", "Z"):
                    run_key = f"{patch}/{basis}/{rnd}"
                    rk_short = f"{basis}/{rnd}"
                    run_obj = _load_run_by_split(split, patch, basis, rnd, prior="rl_optimized")
                    blk = vp.build_bulk_tensor(run_obj)
                    if not np.allclose(blk["xy"], exp_xy, atol=1e-9):
                        raise AssertionError(f"Geometry xy mismatch on {run_key}")
                    Z3 = blk["Z_hw_3d"]
                    mean_per_stab = Z3.mean(axis=(0, 1))
                    overall_mean = float(mean_per_stab.mean())
                    ref_mean = float(ref_burst_anatomies[run_key]["mean_rate"])
                    if abs(overall_mean - ref_mean) > 1e-5:
                        raise AssertionError(f"Mean rate mismatch on {run_key}: {overall_mean} vs {ref_mean}")

                    qs = np.array_split(Z3, 4, axis=0)
                    q1_stab = np.maximum(qs[0].mean(axis=(0, 1)), 1e-9)
                    q4_stab = qs[3].mean(axis=(0, 1))
                    q4_q1 = q4_stab / q1_stab

                    per_stab_rates[run_key] = {
                        "split": split,
                        "patch": patch,
                        "basis": basis,
                        "round": rnd,
                        "n_shots": int(Z3.shape[0]),
                        "T_bulk": int(Z3.shape[1]),
                        "n_stab": int(Z3.shape[2]),
                        "mean_rate": round(overall_mean, 6),
                        "mean_rate_per_stab": [round(float(x), 6) for x in mean_per_stab],
                        "q4_over_q1_per_stab": [round(float(x), 4) for x in q4_q1],
                    }

                    if patch == "d7_at_q6_7":
                        t_st = list(range(2, Z3.shape[1] - 3, 4))
                        if rk_short in round_banner_runs:
                            mean_rate_by_round[rk_short] = [round(float(x), 6) for x in Z3.mean(axis=(0, 2))]

                        if rk_short in hist_target_runs:
                            hist_and_strata[rk_short] = _extract_shot_hist_and_strata(
                                Z3, top_class2_rem, t_st, act_edges, n_time_blocks=int(cfg["n_time_blocks"])
                            )

                        # Seeded synthetic 2%-burst stress injection matching v05_willow_dev_unified.py
                        if rk_short == "X/r50":
                            rng_inj = np.random.default_rng(20261208)
                            Z_b = Z3.copy()
                            n_sh, Tb, ns = Z_b.shape
                            n_burst = int(round(0.02 * n_sh))
                            decay = [0.45 * (0.92 ** k) for k in range(20)]
                            for sh in rng_inj.choice(n_sh, size=n_burst, replace=False):
                                tb0 = int(rng_inj.integers(0, Tb - len(decay) + 1))
                                for k, pb in enumerate(decay):
                                    Z_b[sh, tb0 + k, :] ^= (rng_inj.random(ns) < pb).astype(np.uint8)
                            hist_and_strata["synthetic_2pct_burst_stress"] = _extract_shot_hist_and_strata(
                                Z_b, top_class2_rem, t_st, act_edges, n_time_blocks=int(cfg["n_time_blocks"])
                            )
                            del Z_b

                        # Exemplar 2^k contingency tables & profile-LRT curves on VAULT_FINAL X/r170
                        if rk_short == "X/r170":
                            sc_o3 = vf_sidecar["order3_per_motif"]["d7_at_q6_7"]["X/r170"]["strat_1s_w0"]
                            sc_o4 = vf_sidecar["order4_per_quad"]["X/r170"]["strat_1s_w0"]

                            a1_0_idx = [m["idx"] for m in man["d7_spec"]["motifs"] if m["family"] == "A1_same_3r" and m["nodes"][0][0] == 0][0]
                            ctrl_cands = [
                                m["idx"] for m in man["d7_spec"]["motifs"]
                                if m["family"] == "C_distant_ctrl" and 0.5 <= float(sc_o3["g2"][m["idx"]]) <= 1.5
                            ]
                            ctrl_idx = int(ctrl_cands[0])

                            o3_specs = [
                                ("top10_class2_0", top_class2_idx),
                                ("hotspot_stab0_A1", a1_0_idx),
                                ("distant_ctrl_null", ctrl_idx),
                            ]
                            for label, midx in o3_specs:
                                m = man["d7_spec"]["motifs"][midx]
                                m_obj = [{"family": m["family"], "nodes": [tuple(x) for x in m["nodes"]], "rem_stabs": np.asarray(m["rem_stabs"], dtype=np.int64)}]
                                tabs1, _ = vp.build_single_dataset_tables(Z3, m_obj, t_st)
                                rec = _compute_profile_lrt_exemplar(tabs1, 3, cfg, float(sc_o3["g2"][midx]), float(sc_o3["w_hat"][midx]))
                                rec.update({
                                    "idx": int(midx),
                                    "family": m["family"],
                                    "class_label": m["class_label"],
                                    "nodes": m["nodes"],
                                    "node_xy": [man["d7_spec"]["xy"][s] for s, _ in m["nodes"]],
                                })
                                exemplars[label] = rec

                            d1_idx = int(man["h3_frozen"]["d1_quad_indices"][0])
                            b2_idx = int(man["h3_frozen"]["b2_unique_quad_indices"][0])
                            for label, qidx in (("d1_diamond_quad_0", d1_idx), ("b2_enclosing_quad_0", b2_idx)):
                                q = man["d7_quads"][qidx]
                                q_obj = [{"family": q["family"], "nodes": [tuple(x) for x in q["nodes"]], "rem_stabs": np.asarray(q["rem_stabs"], dtype=np.int64)}]
                                tabs4_1, _ = v3.build_single_dataset_tables_4(Z3, q_obj, t_st)
                                rec = _compute_profile_lrt_exemplar(tabs4_1, 4, cfg, float(sc_o4["g2"][qidx]), float(sc_o4["w_hat"][qidx]))
                                rec.update({
                                    "idx": int(qidx),
                                    "family": q["family"],
                                    "nodes": q["nodes"],
                                    "node_xy": [man["d7_spec"]["xy"][s] for s, _ in q["nodes"]],
                                    "data_xy": q.get("data_xy"),
                                })
                                exemplars[label] = rec

                    del run_obj, blk, Z3
                    gc.collect()

    oracle_sample = _extract_synthetic_oracle_fail_sample(cfg, seed=20261210)

    payload = {
        "track": "12_weft_qec",
        "version": "v0.5",
        "purpose": "Lightweight read-only raw diagnostic & inner-mechanism cache for Mode C figures (no locked files altered; external vaults untouched).",
        "per_stabilizer_marginal_rates": {
            "n_runs": len(per_stab_rates),
            "runs": per_stab_rates,
            "mean_rate_by_round": mean_rate_by_round,
        },
        "shot_activity_and_strata_occupancy": {
            "reference_motif_idx": top_class2_idx,
            "reference_motif_family": top_class2_motif["family"],
            "n_rem_stabs": int(top_class2_rem.size),
            "runs": hist_and_strata,
        },
        "exemplar_tables_and_profile_lrt_curves": {
            "source_run": "d7_at_q6_7/X/r170",
            "exemplars": exemplars,
        },
        "synthetic_oracle_fail_g2_samples": oracle_sample,
    }
    _atomic_write_json(OUT_PATH, payload)
    size_bytes = OUT_PATH.stat().st_size
    print(f"WROTE {OUT_PATH} ({size_bytes} bytes = {size_bytes / 1024.0:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()

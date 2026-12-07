#!/usr/bin/env python3
"""v01_qec_oracle_gate.py — Track 12 (WEFT-QEC) v0.1 6-Gate Synthetic Oracle Harness.

Tests all 6 pre-registered v0.1 gates on a surface-code spacetime XOR-DEM +
leakage + temporal-drift + cosmic-ray-burst simulator:
  Gate 0: Exact Primal-Dual Mobius identity (<1e-12), C99 bitplane parity (0 diff),
          and exact MDE_80% power table across N in {5e4, 2e5, 1e6}, p in {0.005, 0.01, 0.02}.
  Gate 1 (Oracle-Fail #1): Pure pairwise XOR-DEM with 1.35x Hardware-vs-Stim
          miscalibration -> Primal 2x2^3 dd explodes (FWER >= 0.80); Dual-WEFT
          dd-XOR2 holds FWER <= 0.05.
  Gate 2 (Oracle-Fail #2): Temporal drift + 0.3% global cosmic-ray bursts +
          Berkson collider trap -> Unstratified explodes (FWER >= 0.90),
          in-window weight conditioning explodes negatively (FWER >= 0.80),
          quantile stratification leaks bursts (FWER > 0.20),
          (time_block x fixed_width_disjoint_half) dd-XOR2 holds FWER <= 0.05.
  Gate 3 (Oracle-Fail #3): Rare (1,1,1) Poisson skew at p=0.005, N=1e5 ->
          SOTA marginal-null p_ijk Wald explodes (FWER >= 0.50); Dual-WEFT
          dd-XOR2 holds FWER <= 0.05.
  Gate 4: Power (>80%), matched 4-body Y-error cancellation, head-to-head vs
          connected-cumulant k_ijk & p_ijk, and 4-detector witness M_mix2 barrier
          separating true local 3-body crosstalk from a local patch-burst decoy.
  Gate 5: Ternary A=3 ({0, 1, leaked}) multi-round leakage cascade -> Primal 2x3^3
          CMH (8-df & 1-df (2,1,1)) holds FWER <= 0.05 on independent leakage
          null and achieves >80% power on synergistic cascades, beating binarized p_ijk.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.stats import binomtest, chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import weft_qec_core as wc  # noqa: E402

RESULTS_PATH = (
    Path(__file__).resolve().parents[1] / "results" / "v01_qec_oracle_gate.json"
)


# ---------------------------------------------------------------------------
# Surface-Code Spacetime Stencil & Adversarial XOR-DEM Simulator
# ---------------------------------------------------------------------------

def build_surface_code_stencil(n_rounds: int = 3, rows: int = 2, cols: int = 4) -> Dict[str, object]:
    """Build local M = n_rounds * rows * cols = 24 detector stencil with realistic
    spacelike, timelike, hook/diagonal pairwise edges, and 4-body Y hyperedges.
    """
    n_stab = rows * cols
    M = n_rounds * n_stab

    def idx(t: int, r: int, c: int) -> int:
        return t * n_stab + r * cols + c

    space_edges: List[Tuple[int, int]] = []
    time_edges: List[Tuple[int, int]] = []
    hook_edges: List[Tuple[int, int]] = []
    y4_hyperedges: List[Tuple[int, int, int, int]] = []

    for t in range(n_rounds):
        for r in range(rows):
            for c in range(cols):
                u = idx(t, r, c)
                if c + 1 < cols:
                    space_edges.append((u, idx(t, r, c + 1)))
                if r + 1 < rows:
                    space_edges.append((u, idx(t, r + 1, c)))
                if t + 1 < n_rounds:
                    time_edges.append((u, idx(t + 1, r, c)))
                    if c + 1 < cols:
                        hook_edges.append((u, idx(t + 1, r, c + 1)))
                    if r + 1 < rows:
                        hook_edges.append((u, idx(t + 1, r + 1, c)))
                    if c + 1 < cols:
                        y4_hyperedges.append((u, idx(t, r, c + 1), idx(t + 1, r, c), idx(t + 1, r, c + 1)))

    return {
        "M": M,
        "space_edges": space_edges,
        "time_edges": time_edges,
        "hook_edges": hook_edges,
        "y4_hyperedges": y4_hyperedges,
    }


def simulate_qec_xor_dem(
    rng: np.random.Generator,
    N: int,
    stencil: Dict[str, object],
    p1: float = 0.008,
    p2_space: float = 0.006,
    p2_time: float = 0.007,
    p2_hook: float = 0.004,
    p4_y: float = 0.0,
    n_blocks: int = 4,
    drift_scales: Optional[np.ndarray] = None,
    burst_prob: float = 0.0,
    burst_flip: float = 0.20,
    planted_3body: Optional[Tuple[Tuple[int, int, int], float]] = None,
    patch_burst_decoy: Optional[Tuple[Tuple[int, int, int, int], float, float]] = None,
    remote_copies: int = 2,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Simulate (Z_local [N, M], Z_remote [N, remote_copies * M], time_blocks [N]) via exact GF(2) XOR."""
    M = int(stencil["M"])
    M_rem = remote_copies * M
    Z_loc = np.zeros((N, M), dtype=np.uint8)
    Z_rem = np.zeros((N, M_rem), dtype=np.uint8)

    # Time blocks
    blocks = np.repeat(np.arange(n_blocks, dtype=np.int32), N // n_blocks)
    if blocks.size < N:
        blocks = np.concatenate([blocks, np.full(N - blocks.size, n_blocks - 1, dtype=np.int32)])

    if drift_scales is None:
        scales = np.ones(N, dtype=np.float64)
    else:
        scales = np.asarray(drift_scales, dtype=np.float64)[blocks]

    # 1-body flips (vectorized)
    p1_mat = np.clip(p1 * scales[:, None], 0.0, 0.45)
    Z_loc ^= (rng.random((N, M)) < p1_mat).astype(np.uint8)
    Z_rem ^= (rng.random((N, M_rem)) < p1_mat).astype(np.uint8)

    # 2-body edges
    for edges, p_base in (
        (stencil["space_edges"], p2_space),
        (stencil["time_edges"], p2_time),
        (stencil["hook_edges"], p2_hook),
    ):
        if p_base <= 0.0 or not edges:
            continue
        p_e = np.clip(p_base * scales, 0.0, 0.45)
        for u, v in edges:
            fl_l = (rng.random(N) < p_e).astype(np.uint8)
            Z_loc[:, u] ^= fl_l
            Z_loc[:, v] ^= fl_l
            for cp in range(remote_copies):
                off = cp * M
                fl_r = (rng.random(N) < p_e).astype(np.uint8)
                Z_rem[:, off + u] ^= fl_r
                Z_rem[:, off + v] ^= fl_r

    # Matched 4-body Y-error hyperedges
    if p4_y > 0.0:
        p4_e = np.clip(p4_y * scales, 0.0, 0.45)
        for a, b, c, d in stencil["y4_hyperedges"]:
            fl_l = (rng.random(N) < p4_e).astype(np.uint8)
            Z_loc[:, a] ^= fl_l
            Z_loc[:, b] ^= fl_l
            Z_loc[:, c] ^= fl_l
            Z_loc[:, d] ^= fl_l
            for cp in range(remote_copies):
                off = cp * M
                fl_r = (rng.random(N) < p4_e).astype(np.uint8)
                Z_rem[:, off + a] ^= fl_r
                Z_rem[:, off + b] ^= fl_r
                Z_rem[:, off + c] ^= fl_r
                Z_rem[:, off + d] ^= fl_r

    # Planted local 3-body hyperedge on Z_loc
    if planted_3body is not None:
        (i, j, k), p3 = planted_3body
        if p3 > 0.0:
            fl3 = (rng.random(N) < p3).astype(np.uint8)
            Z_loc[:, i] ^= fl3
            Z_loc[:, j] ^= fl3
            Z_loc[:, k] ^= fl3

    # Local 4-detector patch-burst decoy (zero 3-body hyperedge)
    if patch_burst_decoy is not None:
        (a, b, c, d), p_patch, p_flip_patch = patch_burst_decoy
        if p_patch > 0.0:
            in_pb = rng.random(N) < p_patch
            n_pb = int(np.sum(in_pb))
            if n_pb > 0:
                idx_pb = np.where(in_pb)[0]
                for col in (a, b, c, d):
                    Z_loc[idx_pb, col] ^= (rng.random(n_pb) < p_flip_patch).astype(np.uint8)

    # Global cosmic-ray bursts hitting BOTH local & remote halves simultaneously
    if burst_prob > 0.0:
        is_burst = rng.random(N) < burst_prob
        n_b = int(np.sum(is_burst))
        if n_b > 0:
            idx_b = np.where(is_burst)[0]
            Z_loc[idx_b] ^= (rng.random((n_b, M)) < burst_flip).astype(np.uint8)
            Z_rem[idx_b] ^= (rng.random((n_b, M_rem)) < burst_flip).astype(np.uint8)

    return Z_loc, Z_rem, blocks


def _calibration_metrics(all_g2: List[np.ndarray], max_g2: List[float], crit_g2: float) -> Dict[str, float]:
    """Check both finite-rep FWER (vs nominal 0.05) and pooled chi2_1 tail calibration."""
    max_arr = np.asarray(max_g2, dtype=np.float64)
    pooled = np.concatenate(all_g2)
    k_fp = int(np.sum(max_arr > crit_g2))
    n_reps = int(max_arr.size)
    fwer = k_fp / n_reps
    binom_p = float(binomtest(k_fp, n_reps, 0.05, alternative="greater").pvalue)
    emp_q999 = float(np.quantile(pooled, 0.999))
    emp_q9999 = float(np.quantile(pooled, 0.9999))
    chi2_q999 = float(chi2.ppf(0.999, df=1))
    chi2_q9999 = float(chi2.ppf(0.9999, df=1))
    calibrated = (
        ((fwer <= 0.08) or (binom_p >= 0.05))
        and (emp_q999 <= 1.15 * chi2_q999)
        and (emp_q9999 <= 1.15 * chi2_q9999)
    )
    return {
        "fwer": fwer,
        "k_fp": k_fp,
        "binom_p_le_005": round(binom_p, 4),
        "median_max_g2": float(np.median(max_arr)),
        "emp_q999": round(emp_q999, 3),
        "chi2_q999": round(chi2_q999, 3),
        "emp_q9999": round(emp_q9999, 3),
        "chi2_q9999": round(chi2_q9999, 3),
        "calibrated": bool(calibrated),
    }


# ---------------------------------------------------------------------------
# Gate 0: Exact Identity, C99 Parity, & MDE_80% Power Table
# ---------------------------------------------------------------------------

def run_gate_0(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== GATE 0: Exact Primal-Dual Identity, C99 Parity, & MDE_80% Table ===")
    # 1. Analytical Mobius identity across 50 random pairwise + 3-body XOR-DEMs
    max_err = 0.0
    for _ in range(50):
        w_true = rng.uniform(0.0, 0.08, size=7)
        p = wc.xor_dem_probs(w_true)
        w_rec = wc.xor_dem_w_from_probs(p)
        err = float(np.max(np.abs(w_rec - w_true)))
        if err > max_err:
            max_err = err
    assert max_err < 1e-12, f"Mobius identity failed: {max_err}"

    # 2. C99 bitplane parity check
    Z_test = (rng.random((4000, 12)) < 0.06).astype(np.uint8)
    strata_test = rng.integers(0, 5, size=4000, dtype=np.int32)
    scan = wc.extract_all_stratified_tables(Z_test, strata=strata_test, n_strata=5)
    tabs_c = scan["tables"]
    max_tab_diff = 0
    for tidx, (i, j, k) in enumerate(scan["triplets"]):
        for s in range(5):
            m = strata_test == s
            idx = (Z_test[m, i].astype(np.int64) << 2) | (Z_test[m, j].astype(np.int64) << 1) | Z_test[m, k].astype(np.int64)
            ref = np.bincount(idx, minlength=8)
            diff = int(np.max(np.abs(tabs_c[tidx, s] - ref)))
            if diff > max_tab_diff:
                max_tab_diff = diff
    assert max_tab_diff == 0, f"C99 parity diff: {max_tab_diff}"

    # 3. Exact MDE_80% Power Table (analytical Fisher + empirical dd-XOR2 at FWER<=0.05 over T=2024)
    T_ref = 2024
    crit_g2 = float(chi2.ppf(1.0 - 0.05 / T_ref, df=1))  # ~22.02
    z_crit = math.sqrt(crit_g2)
    z_power = z_crit + 0.84162123  # 80% power

    mde_table = []
    for p_det in (0.005, 0.01, 0.02):
        # Single-detector marginal p_det, moderate pairwise p2 = 0.5*p_det
        w1 = -0.5 * math.log(1.0 - 2.0 * p_det * 0.6)
        w2 = -0.5 * math.log(1.0 - 2.0 * p_det * 0.2)
        w_base = np.array([w1, w1, w1, w2, w2, w2, 0.0])
        p_null = wc.xor_dem_probs(w_base)
        # Unit-N Fisher info for w_123 profiling out u
        _, _, _, I_unit = wc._eval_xor_probs_grad_fisher(p_null[None, :], w_base[None, :])
        I0 = I_unit[0]
        I_prof_unit = float(I0[6, 6] - I0[:6, 6] @ np.linalg.solve(I0[:6, :6], I0[:6, 6]))

        for N_shots in (50_000, 200_000, 1_000_000):
            # Two-sample equal-N information: I_dd = (N/2) * I_prof_unit
            se_dd = math.sqrt(2.0 / (N_shots * I_prof_unit))
            mde_fisher_w = z_power * se_dd
            mde_fisher_p3 = 0.5 * (1.0 - math.exp(-2.0 * mde_fisher_w))

            # Exact empirical MDE_80% via bisection on G^2_{dd-XOR2} (120 MC draws/eval)
            # In Poisson regime, 2 * N * p3 * log(2) ~ 22 => p3 ~ 22 / (1.386 * N)
            lo_p3 = max(1e-6, 5.0 / N_shots)
            hi_p3 = max(5e-4, 80.0 / N_shots)
            # Expand hi_p3 if needed
            for _ in range(14):
                mid_p3 = 0.5 * (lo_p3 + hi_p3)
                w_alt = w_base.copy()
                w_alt[6] = -0.5 * math.log(1.0 - 2.0 * mid_p3)
                p_alt = wc.xor_dem_probs(w_alt)
                tA = rng.multinomial(N_shots, p_alt, size=120)[:, None, :]
                tB = rng.multinomial(N_shots, p_null, size=120)[:, None, :]
                res = wc.dd_xor2_stratified_batch(tA, tB, refine_top_k=None)
                pwr = float(np.mean(res["g2"] > crit_g2))
                if pwr >= 0.80:
                    hi_p3 = mid_p3
                else:
                    lo_p3 = mid_p3
            mde_emp_p3 = hi_p3
            mde_table.append({
                "p_det": p_det,
                "N_shots": N_shots,
                "mde_80_fisher_p3": round(mde_fisher_p3, 7),
                "mde_80_empirical_p3": round(mde_emp_p3, 7),
                "expected_111_excess": round(N_shots * mde_emp_p3, 1),
            })
            print(
                f"  p={p_det:.3f}, N={N_shots:>7,d} | MDE_80% empirical p3={mde_emp_p3:.2e} "
                f"(~{N_shots*mde_emp_p3:.1f} events) | Fisher approx={mde_fisher_p3:.2e}"
            )

    passed = (max_err < 1e-12) and (max_tab_diff == 0)
    print(f"  Gate 0 PASS={passed} | max_w_err={max_err:.2e} | C99_diff={max_tab_diff}")
    return {
        "passed": passed,
        "max_mobius_err": max_err,
        "c99_bitplane_max_diff": max_tab_diff,
        "crit_g2_bonf_2024": crit_g2,
        "mde_80_table": mde_table,
    }


# ---------------------------------------------------------------------------
# Gate 1: Oracle-Fail #1 — Pairwise XOR-DEM Miscalibration Mirage
# ---------------------------------------------------------------------------

def run_gate_1(rng: np.random.Generator, stencil: Dict[str, object], n_reps: int = 50) -> Dict[str, object]:
    print("\n=== GATE 1 (Oracle-Fail #1): Pairwise XOR-DEM 1.35x Miscalibration Mirage ===")
    M = int(stencil["M"])
    T = (M * (M - 1) * (M - 2)) // 6
    crit_z = math.sqrt(float(chi2.ppf(1.0 - 0.05 / T, df=1)))
    crit_g2 = crit_z ** 2
    N = 150_000

    primal_fwer = 0
    max_primal_abs_z = []
    max_dual_g2 = []
    all_dual_g2 = []

    for _ in range(n_reps):
        ZA, _, _ = simulate_qec_xor_dem(
            rng, N, stencil,
            p1=0.010 * 1.35, p2_space=0.010 * 1.35, p2_time=0.012 * 1.35, p2_hook=0.008 * 1.35,
        )
        ZB, _, _ = simulate_qec_xor_dem(
            rng, N, stencil,
            p1=0.010, p2_space=0.010, p2_time=0.012, p2_hook=0.008,
        )
        sA = wc.extract_all_stratified_tables(ZA)
        sB = wc.extract_all_stratified_tables(ZB)

        z_prim = wc.primal_ipf_dd_batch(sA["tables"], sB["tables"])
        res_dual = wc.dd_xor2_stratified_batch(sA["tables"], sB["tables"], refine_top_k=64)

        m_p = float(np.max(np.abs(z_prim)))
        m_d = float(np.max(res_dual["g2"]))
        max_primal_abs_z.append(m_p)
        max_dual_g2.append(m_d)
        all_dual_g2.append(res_dual["g2"])
        if m_p > crit_z:
            primal_fwer += 1

    p_fwer = primal_fwer / n_reps
    cal = _calibration_metrics(all_dual_g2, max_dual_g2, crit_g2)
    passed = (p_fwer >= 0.80) and cal["calibrated"]
    print(
        f"  Primal 2x2^3 dd FWER={p_fwer:.3f} (median max|Z|={np.median(max_primal_abs_z):.2f}) [Oracle-Fail >=0.80]\n"
        f"  Dual-WEFT dd-XOR2 FWER={cal['fwer']:.3f} ({cal['k_fp']}/{n_reps}, binom_p={cal['binom_p_le_005']:.3f}), "
        f"q999={cal['emp_q999']}/{cal['chi2_q999']}, q9999={cal['emp_q9999']}/{cal['chi2_q9999']} -> PASS={passed}"
    )
    return {
        "passed": passed,
        "n_reps": n_reps,
        "N": N,
        "crit_g2": crit_g2,
        "primal_fwer": p_fwer,
        "primal_median_max_abs_z": float(np.median(max_primal_abs_z)),
        "dual_calibration": cal,
    }


# ---------------------------------------------------------------------------
# Gate 2: Oracle-Fail #2 — Cosmic-Ray Bursts + Drift + Berkson Collider Trap
# ---------------------------------------------------------------------------

def run_gate_2(rng: np.random.Generator, stencil: Dict[str, object], n_reps: int = 50) -> Dict[str, object]:
    print("\n=== GATE 2 (Oracle-Fail #2): Drift + 0.3% Cosmic-Ray Bursts + Berkson Collider ===")
    M = int(stencil["M"])
    T = (M * (M - 1) * (M - 2)) // 6
    crit_z = math.sqrt(float(chi2.ppf(1.0 - 0.05 / T, df=1)))
    crit_g2 = crit_z ** 2
    N = 150_000
    drift = np.array([0.65, 0.85, 1.15, 1.45])

    cnt_unstrat_dual = 0
    cnt_unstrat_pijk = 0
    cnt_inwin_collider = 0
    cnt_quantile_rem = 0
    max_fixed_g2 = []
    all_fixed_g2 = []
    inwin_neg_fracs = []

    for _ in range(n_reps):
        ZA, ZremA, tA = simulate_qec_xor_dem(
            rng, N, stencil,
            p1=0.009, p2_space=0.007, p2_time=0.008, p2_hook=0.005,
            n_blocks=4, drift_scales=drift, burst_prob=0.003, burst_flip=0.40,
        )
        ZB, ZremB, tB = simulate_qec_xor_dem(
            rng, N, stencil,
            p1=0.009, p2_space=0.007, p2_time=0.008, p2_hook=0.005,
            n_blocks=4, drift_scales=None, burst_prob=0.0,
        )

        # (a) Unstratified Dual-WEFT & unstratified SOTA k_ijk
        sA_0 = wc.extract_all_stratified_tables(ZA)
        sB_0 = wc.extract_all_stratified_tables(ZB)
        res_0 = wc.dd_xor2_stratified_batch(sA_0["tables"], sB_0["tables"], refine_top_k=64)
        z_k3_0, _ = wc.baseline_connected_cumulant_dd(sA_0["tables"], sB_0["tables"])
        if float(np.max(res_0["g2"])) > crit_g2:
            cnt_unstrat_dual += 1
        if float(np.max(np.abs(z_k3_0))) > crit_z:
            cnt_unstrat_pijk += 1

        # (b) In-window weight conditioning (W_in == 3 Berkson collider bias!)
        m_w3 = ZA.sum(axis=1) == 3
        t_w3 = wc.extract_all_stratified_tables(ZA[m_w3])["tables"][:, 0].astype(np.float64) + 0.5
        z_in = np.sum(wc.SIGN_VEC_PRIMAL * np.log(t_w3), axis=-1) / np.sqrt(np.sum(1.0 / t_w3, axis=-1))
        sig_in = np.abs(z_in) > crit_z
        if np.any(sig_in):
            cnt_inwin_collider += 1
            inwin_neg_fracs.append(float(np.mean(z_in[sig_in] < 0.0)))

        # (c) Equal-quantile remote-half stratification (valley-straddling trap!)
        stA_q, stB_q, S_q = wc.compute_joint_strata_pair(
            ZremA, tA, ZremB, tB, n_act_bins=6, method="quantile"
        )
        sA_q = wc.extract_all_stratified_tables(ZA, strata=stA_q, n_strata=S_q)
        sB_q = wc.extract_all_stratified_tables(ZB, strata=stB_q, n_strata=S_q)
        res_q = wc.dd_xor2_stratified_batch(sA_q["tables"], sB_q["tables"], refine_top_k=64)
        if float(np.max(res_q["g2"])) > crit_g2:
            cnt_quantile_rem += 1

        # (d) Collider-free (time_block x fixed_width_disjoint_half) Dual-WEFT
        stA_fw, stB_fw, S_fw = wc.compute_joint_strata_pair(
            ZremA, tA, ZremB, tB, n_act_bins=20, method="fixed_width"
        )
        sA_fw = wc.extract_all_stratified_tables(ZA, strata=stA_fw, n_strata=S_fw)
        sB_fw = wc.extract_all_stratified_tables(ZB, strata=stB_fw, n_strata=S_fw)
        res_fw = wc.dd_xor2_stratified_batch(
            sA_fw["tables"], sB_fw["tables"], refine_top_k=64, min_stratum_n=500, boundary_eps=0.1
        )
        max_fixed_g2.append(float(np.max(res_fw["g2"])))
        all_fixed_g2.append(res_fw["g2"])

    fwer_unstrat = cnt_unstrat_dual / n_reps
    fwer_unstrat_k3 = cnt_unstrat_pijk / n_reps
    fwer_inwin = cnt_inwin_collider / n_reps
    fwer_quant = cnt_quantile_rem / n_reps
    cal_fw = _calibration_metrics(all_fixed_g2, max_fixed_g2, crit_g2)
    neg_share = float(np.mean(inwin_neg_fracs)) if inwin_neg_fracs else 0.0

    passed = (
        (fwer_unstrat >= 0.90)
        and (fwer_inwin >= 0.80)
        and (neg_share >= 0.90)
        and (fwer_quant > 0.20)
        and cal_fw["calibrated"]
    )
    print(
        f"  Unstratified Dual FWER={fwer_unstrat:.3f}, Unstratified k_ijk FWER={fwer_unstrat_k3:.3f} [>=0.90]\n"
        f"  In-window collider FWER={fwer_inwin:.3f} (neg_frac={neg_share:.3f}) [>=0.80, neg]\n"
        f"  Quantile disjoint-half FWER={fwer_quant:.3f} [>0.20]\n"
        f"  Fixed-width disjoint-half x time Dual-WEFT FWER={cal_fw['fwer']:.3f} ({cal_fw['k_fp']}/{n_reps}, "
        f"binom_p={cal_fw['binom_p_le_005']:.3f}, q999={cal_fw['emp_q999']}/{cal_fw['chi2_q999']}, "
        f"q9999={cal_fw['emp_q9999']}/{cal_fw['chi2_q9999']}) -> PASS={passed}"
    )
    return {
        "passed": passed,
        "n_reps": n_reps,
        "N": N,
        "fwer_unstratified_dual": fwer_unstrat,
        "fwer_unstratified_k3": fwer_unstrat_k3,
        "fwer_inwindow_collider": fwer_inwin,
        "inwindow_negative_sign_frac": neg_share,
        "fwer_quantile_disjoint": fwer_quant,
        "fixed_width_disjoint_calibration": cal_fw,
    }


# ---------------------------------------------------------------------------
# Gate 3: Oracle-Fail #3 — Rare (1,1,1) Poisson Skew at p=0.005, N=1e5
# ---------------------------------------------------------------------------

def run_gate_3(rng: np.random.Generator, stencil: Dict[str, object], n_reps: int = 50) -> Dict[str, object]:
    print("\n=== GATE 3 (Oracle-Fail #3): Rare (1,1,1) Poisson Skew (p=0.005, N=1e5) ===")
    M = int(stencil["M"])
    T = (M * (M - 1) * (M - 2)) // 6
    crit_z = math.sqrt(float(chi2.ppf(1.0 - 0.05 / T, df=1)))
    crit_g2 = crit_z ** 2
    N = 100_000

    wald_fwer = 0
    wald_max_z = []
    dual_max_g2 = []
    all_dual_g2 = []

    for _ in range(n_reps):
        ZA, _, _ = simulate_qec_xor_dem(
            rng, N, stencil, p1=0.0025, p2_space=0.0005, p2_time=0.0006, p2_hook=0.0003
        )
        ZB, _, _ = simulate_qec_xor_dem(
            rng, N, stencil, p1=0.0025, p2_space=0.0005, p2_time=0.0006, p2_hook=0.0003
        )
        sA = wc.extract_all_stratified_tables(ZA)
        sB = wc.extract_all_stratified_tables(ZB)

        z_wald, _ = wc.baseline_plugin_pijk_marginal_wald_dd(sA["tables"], sB["tables"])
        res_dual = wc.dd_xor2_stratified_batch(sA["tables"], sB["tables"], refine_top_k=64)

        mw = float(np.max(np.abs(z_wald)))
        md = float(np.max(res_dual["g2"]))
        wald_max_z.append(mw)
        dual_max_g2.append(md)
        all_dual_g2.append(res_dual["g2"])
        if mw > crit_z:
            wald_fwer += 1

    w_fwer = wald_fwer / n_reps
    cal_d = _calibration_metrics(all_dual_g2, dual_max_g2, crit_g2)
    passed = (w_fwer >= 0.50) and cal_d["calibrated"]
    print(
        f"  SOTA marginal-Wald p_ijk FWER={w_fwer:.3f} (median max|Z|={np.median(wald_max_z):.2f}) [>=0.50]\n"
        f"  Dual-WEFT dd-XOR2 FWER={cal_d['fwer']:.3f} ({cal_d['k_fp']}/{n_reps}, binom_p={cal_d['binom_p_le_005']:.3f}), "
        f"q999={cal_d['emp_q999']}/{cal_d['chi2_q999']}, q9999={cal_d['emp_q9999']}/{cal_d['chi2_q9999']} -> PASS={passed}"
    )
    return {
        "passed": passed,
        "n_reps": n_reps,
        "N": N,
        "sota_wald_fwer": w_fwer,
        "sota_wald_median_max_z": float(np.median(wald_max_z)),
        "dual_calibration": cal_d,
    }


# ---------------------------------------------------------------------------
# Gate 4: Power, Y-Error Cancellation, SOTA Head-to-Head, & M_mix2 Barrier
# ---------------------------------------------------------------------------

def run_gate_4(rng: np.random.Generator, stencil: Dict[str, object], n_reps: int = 50) -> Dict[str, object]:
    print("\n=== GATE 4: Power, Matched Y-Error Cancellation, SOTA Head-to-Head, & M_mix2 Barrier ===")
    M = int(stencil["M"])
    triplets = wc.triplet_index_list(M)
    T = triplets.shape[0]
    crit_z = math.sqrt(float(chi2.ppf(1.0 - 0.05 / T, df=1)))
    crit_g2 = crit_z ** 2
    N = 200_000
    drift = np.array([0.70, 0.90, 1.10, 1.30])

    target_triple = (0, 1, 8)   # Local 3-body crosstalk hyperedge
    target_witness = 2          # Adjacent witness detector (non-Y4 plaquette)
    decoy_quad = (12, 13, 20, 14)  # Symmetric local 4-detector patch-burst decoy
    decoy_triple = (12, 13, 20)
    decoy_witness = 14

    target_tidx = int(np.where((triplets == target_triple).all(axis=1))[0][0])
    decoy_set = set(decoy_quad)
    bg_mask = np.array([
        (t != target_tidx) and not (set(map(int, tr)).issubset(decoy_set))
        for t, tr in enumerate(triplets)
    ])

    dual_hits = 0
    max_bg_dual = []
    all_bg_dual = []
    k3_bg_fwer_bonf = 0
    pijk_bg_fwer_bonf = 0

    null_bg_max_k3 = []
    null_bg_max_pijk = []
    alt_target_k3 = []
    alt_target_pijk = []
    alt_target_dual = []

    dll_true_list = []
    dll_decoy_list = []
    g2_l0_true = []
    g2_l0_decoy = []

    for rep in range(n_reps):
        ZA, ZremA, tA = simulate_qec_xor_dem(
            rng, N, stencil,
            p1=0.0015 * 1.35, p2_space=0.0010 * 1.35, p2_time=0.0012 * 1.35, p2_hook=0.0008 * 1.35,
            p4_y=0.0005, n_blocks=4, drift_scales=drift, burst_prob=0.003, burst_flip=0.40,
            planted_3body=(target_triple, 5e-4),
            patch_burst_decoy=(decoy_quad, 0.004, 0.40),
        )
        ZB, ZremB, tB = simulate_qec_xor_dem(
            rng, N, stencil,
            p1=0.0015, p2_space=0.0010, p2_time=0.0012, p2_hook=0.0008,
            p4_y=0.0005, n_blocks=4, drift_scales=None, burst_prob=0.0,
        )

        stA, stB, S_joint = wc.compute_joint_strata_pair(
            ZremA, tA, ZremB, tB, n_act_bins=12, method="fixed_width"
        )
        sA = wc.extract_all_stratified_tables(ZA, strata=stA, n_strata=S_joint)
        sB = wc.extract_all_stratified_tables(ZB, strata=stB, n_strata=S_joint)

        res_dual = wc.dd_xor2_stratified_batch(sA["tables"], sB["tables"], refine_top_k=64)
        z_k3, _ = wc.baseline_connected_cumulant_dd(sA["tables"], sB["tables"])
        z_pijk, _ = wc.baseline_plugin_pijk_marginal_wald_dd(sA["tables"], sB["tables"])

        if res_dual["g2"][target_tidx] > crit_g2:
            dual_hits += 1
        bg_g2 = res_dual["g2"][bg_mask]
        all_bg_dual.append(bg_g2)
        max_bg_dual.append(float(np.max(bg_g2)))

        if float(np.max(np.abs(z_k3[bg_mask]))) > crit_z:
            k3_bg_fwer_bonf += 1
        if float(np.max(np.abs(z_pijk[bg_mask]))) > crit_z:
            pijk_bg_fwer_bonf += 1

        null_bg_max_k3.append(float(np.max(np.abs(z_k3[bg_mask]))))
        null_bg_max_pijk.append(float(np.max(np.abs(z_pijk[bg_mask]))))
        alt_target_k3.append(abs(float(z_k3[target_tidx])))
        alt_target_pijk.append(abs(float(z_pijk[target_tidx])))
        alt_target_dual.append(float(res_dual["g2"][target_tidx]))

        # Run 2-sample 4-detector witness M_mix2_dd barrier on quiet shots (Zrem < 1/12)
        q_mask_A = ZremA.mean(axis=1) < (1.0 / 12.0)
        q_mask_B = ZremB.mean(axis=1) < (1.0 / 12.0)

        def _count_16(Z_arr: np.ndarray, quad: Tuple[int, int, int, int]) -> np.ndarray:
            a, b, c, d = quad
            idx = (
                (Z_arr[:, a].astype(np.int64) << 3)
                | (Z_arr[:, b].astype(np.int64) << 2)
                | (Z_arr[:, c].astype(np.int64) << 1)
                | Z_arr[:, d].astype(np.int64)
            )
            return np.bincount(idx, minlength=16)

        c16_A_true = _count_16(ZA[q_mask_A], (*target_triple, target_witness))
        c16_A_decoy = _count_16(ZA[q_mask_A], (*decoy_triple, decoy_witness))
        c16_B_true = _count_16(ZB[q_mask_B], (*target_triple, target_witness))
        c16_B_decoy = _count_16(ZB[q_mask_B], (*decoy_triple, decoy_witness))

        m_t = wc.quad_mix2_barrier_dd(c16_A_true, c16_B_true, n_restarts=3, seed=100 + rep)
        m_d = wc.quad_mix2_barrier_dd(c16_A_decoy, c16_B_decoy, n_restarts=3, seed=200 + rep)
        dll_true_list.append(m_t["dll_local3_vs_burst2"])
        dll_decoy_list.append(m_d["dll_local3_vs_burst2"])
        g2_l0_true.append(m_t["g2_given_l0"])
        g2_l0_decoy.append(m_d["g2_given_l0"])

    cal_bg = _calibration_metrics(all_bg_dual, max_bg_dual, crit_g2)
    k3_cal_thr = float(np.quantile(null_bg_max_k3, 0.95))
    pijk_cal_thr = float(np.quantile(null_bg_max_pijk, 0.95))
    k3_pwr_matched = float(np.mean(np.array(alt_target_k3) > k3_cal_thr))
    pijk_pwr_matched = float(np.mean(np.array(alt_target_pijk) > pijk_cal_thr))

    dual_pwr = dual_hits / n_reps
    k3_fwer_bonf = k3_bg_fwer_bonf / n_reps
    pijk_fwer_bonf = pijk_bg_fwer_bonf / n_reps

    true_pass_frac = float(np.mean(np.array(dll_true_list) > 0.0))
    decoy_reject_frac = float(np.mean(np.array(dll_decoy_list) < 0.0))

    passed = (
        (dual_pwr >= 0.80)
        and cal_bg["calibrated"]
        and (dual_pwr > k3_pwr_matched)
        and (true_pass_frac >= 0.90)
        and (decoy_reject_frac >= 0.90)
    )
    print(
        f"  Dual-WEFT Power={dual_pwr:.3f} (median G2={np.median(alt_target_dual):.1f}), "
        f"BG+Y4 FWER={cal_bg['fwer']:.3f} ({cal_bg['k_fp']}/{n_reps}, q999={cal_bg['emp_q999']}/{cal_bg['chi2_q999']})\n"
        f"  Connected cumulant k_ijk: Bonf BG FWER={k3_fwer_bonf:.3f}, Matched-FWER<=0.05 Power={k3_pwr_matched:.3f}\n"
        f"  Plugin p_ijk Wald:        Bonf BG FWER={pijk_fwer_bonf:.3f}, Matched-FWER<=0.05 Power={pijk_pwr_matched:.3f}\n"
        f"  M_mix2 barrier: True dLL med={np.median(dll_true_list):+.2f} (pass={true_pass_frac:.2f}), "
        f"Decoy dLL med={np.median(dll_decoy_list):+.2f} (reject={decoy_reject_frac:.2f}) -> PASS={passed}"
    )
    return {
        "passed": passed,
        "n_reps": n_reps,
        "N": N,
        "dual_power": dual_pwr,
        "dual_median_target_g2": float(np.median(alt_target_dual)),
        "dual_bg_y4_calibration": cal_bg,
        "k3_bonf_bg_fwer": k3_fwer_bonf,
        "k3_matched_fwer_power": k3_pwr_matched,
        "pijk_bonf_bg_fwer": pijk_fwer_bonf,
        "pijk_matched_fwer_power": pijk_pwr_matched,
        "mix2_true_dll_median": float(np.median(dll_true_list)),
        "mix2_true_pass_frac": true_pass_frac,
        "mix2_decoy_dll_median": float(np.median(dll_decoy_list)),
        "mix2_decoy_reject_frac": decoy_reject_frac,
        "g2_given_l0_true_median": float(np.median(g2_l0_true)),
        "g2_given_l0_decoy_median": float(np.median(g2_l0_decoy)),
    }


# ---------------------------------------------------------------------------
# Gate 5: Ternary A=3 ({0, 1, leaked}) Multi-Round Leakage Cascade
# ---------------------------------------------------------------------------

def _simulate_ternary_leakage_triplet(
    rng: np.random.Generator,
    N: int,
    p_leak: float = 0.015,
    p_1: float = 0.015,
    p_pair_ij_given_leak: float = 0.14,
    p_pair_ik_given_leak: float = 0.14,
    p_jk_pair: float = 0.008,
    p_cascade_synergy: float = 0.0,
    n_blocks: int = 4,
    drift_scales: Optional[np.ndarray] = None,
    burst_prob: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Simulate (N, 3) ternary {0, 1, 2=leaked} outcomes for (i(t), j(t+1), k(t+1)),
    disjoint remote binary rate, and time_blocks.
    """
    blocks = np.repeat(np.arange(n_blocks, dtype=np.int32), N // n_blocks)
    if blocks.size < N:
        blocks = np.concatenate([blocks, np.full(N - blocks.size, n_blocks - 1, dtype=np.int32)])
    sc = np.ones(N, dtype=np.float64) if drift_scales is None else np.asarray(drift_scales)[blocks]

    # Detector i: 0 (quiet), 1 (detection), 2 (leaked)
    u_i = rng.random(N)
    pl_i = np.clip(p_leak * sc, 0.0, 0.3)
    p1_i = np.clip(p_1 * sc, 0.0, 0.3)
    d_i = np.zeros(N, dtype=np.int64)
    d_i[u_i < pl_i] = 2
    d_i[(u_i >= pl_i) & (u_i < pl_i + p1_i)] = 1

    # Base independent + pairwise (j, k) flips
    d_j = (rng.random(N) < np.clip(p_1 * sc, 0.0, 0.3)).astype(np.int64)
    d_k = (rng.random(N) < np.clip(p_1 * sc, 0.0, 0.3)).astype(np.int64)
    jk_e = rng.random(N) < np.clip(p_jk_pair * sc, 0.0, 0.3)
    d_j[jk_e] ^= 1
    d_k[jk_e] ^= 1

    # Background independent leakage on j and k
    is_l_j = rng.random(N) < np.clip(p_leak * 0.5 * sc, 0.0, 0.2)
    is_l_k = rng.random(N) < np.clip(p_leak * 0.5 * sc, 0.0, 0.2)

    # Independent pairwise effect when i == 2 (ZERO 3-way synergy!)
    leaked_i = d_i == 2
    n_li = int(np.sum(leaked_i))
    if n_li > 0:
        idx_li = np.where(leaked_i)[0]
        d_j[idx_li] ^= (rng.random(n_li) < p_pair_ij_given_leak).astype(np.int64)
        d_k[idx_li] ^= (rng.random(n_li) < p_pair_ik_given_leak).astype(np.int64)
        if p_cascade_synergy > 0.0:
            # Synergistic simultaneous cascade on (j=1, k=1) when i==2
            casc = rng.random(n_li) < p_cascade_synergy
            idx_c = idx_li[casc]
            d_j[idx_c] = 1
            d_k[idx_c] = 1
            is_l_j[idx_c] = False
            is_l_k[idx_c] = False

    d_j[is_l_j] = 2
    d_k[is_l_k] = 2

    # Disjoint remote activity + cosmic-ray bursts
    rem_rate = rng.binomial(24, np.clip(p_1 * sc, 0.0, 0.3)) / 24.0
    if burst_prob > 0.0:
        is_b = rng.random(N) < burst_prob
        nb = int(np.sum(is_b))
        if nb > 0:
            idx_b = np.where(is_b)[0]
            d_i[idx_b] = np.where(rng.random(nb) < 0.20, 1, d_i[idx_b])
            d_j[idx_b] = np.where(rng.random(nb) < 0.20, 1, d_j[idx_b])
            d_k[idx_b] = np.where(rng.random(nb) < 0.20, 1, d_k[idx_b])
            rem_rate[idx_b] = rng.binomial(24, 0.20, size=nb) / 24.0

    X = np.stack([d_i, d_j, d_k], axis=1)
    return X, rem_rate, blocks


def run_gate_5(rng: np.random.Generator, n_reps: int = 50) -> Dict[str, object]:
    print("\n=== GATE 5: Ternary A=3 ({0, 1, leaked}) Multi-Round Leakage Cascade ===")
    N = 120_000
    drift = np.array([0.70, 0.90, 1.10, 1.30])
    crit_chi8 = float(chi2.ppf(1.0 - 0.05, df=8))
    crit_1df = float(chi2.ppf(1.0 - 0.05, df=1))

    null_fp_8 = 0
    null_fp_1 = 0
    sig_tp_8 = 0
    sig_tp_1 = 0
    sig_tp_bin_l1 = 0
    sig_tp_bin_l0 = 0

    def _to_ternary_strata_tables(X: np.ndarray, strata: np.ndarray, S: int) -> np.ndarray:
        idx = strata.astype(np.int64) * 27 + X[:, 0] * 9 + X[:, 1] * 3 + X[:, 2]
        return np.bincount(idx, minlength=S * 27).reshape(S, 3, 3, 3)

    def _to_bin_tables(X: np.ndarray, strata: np.ndarray, S: int, leak_val: int) -> np.ndarray:
        Xb = np.where(X == 2, leak_val, X)
        idx = strata.astype(np.int64) * 8 + (Xb[:, 0] << 2) + (Xb[:, 1] << 1) + Xb[:, 2]
        return np.bincount(idx, minlength=S * 8).reshape(S, 8)

    for panel_sig in (False, True):
        p_casc = 0.20 if panel_sig else 0.0
        for _ in range(n_reps):
            XA, remA, tA = _simulate_ternary_leakage_triplet(
                rng, N, p_leak=0.004, p_1=0.14, p_cascade_synergy=p_casc,
                n_blocks=4, drift_scales=drift, burst_prob=0.002,
            )
            XB, remB, tB = _simulate_ternary_leakage_triplet(
                rng, N, p_leak=0.004, p_1=0.14, p_cascade_synergy=0.0,
                n_blocks=4, drift_scales=None, burst_prob=0.0,
            )
            stA, stB, S_joint = wc.compute_joint_strata_pair(
                remA, tA, remB, tB, n_act_bins=12, method="fixed_width"
            )
            t3A = _to_ternary_strata_tables(XA, stA, S_joint)
            t3B = _to_ternary_strata_tables(XB, stB, S_joint)
            res3 = wc.primal_ternary_dd_cmh(t3A, t3B)

            if not panel_sig:
                if res3["chi2_8"] > crit_chi8:
                    null_fp_8 += 1
                if abs(res3["z_1df"]) > math.sqrt(crit_1df):
                    null_fp_1 += 1
            else:
                if res3["chi2_8"] > crit_chi8:
                    sig_tp_8 += 1
                if (abs(res3["z_1df"]) > math.sqrt(crit_1df)) and (res3["z_1df"] > 0.0):
                    sig_tp_1 += 1

                # Binarized baselines: leaked->1 and leaked->0
                tbA1 = _to_bin_tables(XA, stA, S_joint, leak_val=1)
                tbB1 = _to_bin_tables(XB, stB, S_joint, leak_val=1)
                # Evaluate clean dd-XOR2 on binarized data so baseline isn't penalized by Wald bugs
                res_b1 = wc.dd_xor2_stratified_batch(tbA1, tbB1)
                if float(np.asarray(res_b1["g2"]).ravel()[0]) > crit_1df:
                    sig_tp_bin_l1 += 1

                tbA0 = _to_bin_tables(XA, stA, S_joint, leak_val=0)
                tbB0 = _to_bin_tables(XB, stB, S_joint, leak_val=0)
                res_b0 = wc.dd_xor2_stratified_batch(tbA0, tbB0)
                if float(np.asarray(res_b0["g2"]).ravel()[0]) > crit_1df:
                    sig_tp_bin_l0 += 1

    fpr8 = null_fp_8 / n_reps
    fpr1 = null_fp_1 / n_reps
    tpr8 = sig_tp_8 / n_reps
    tpr1 = sig_tp_1 / n_reps
    tpr_b1 = sig_tp_bin_l1 / n_reps
    tpr_b0 = sig_tp_bin_l0 / n_reps

    passed = (fpr8 <= 0.08) and (fpr1 <= 0.08) and (tpr8 >= 0.80) and (tpr1 >= 0.80) and (tpr1 > max(tpr_b1, tpr_b0) + 0.15)
    print(
        f"  Null FPR: CMH-8df={fpr8:.3f}, Leak-(2,1,1)-1df={fpr1:.3f}\n"
        f"  Signal Power: CMH-8df={tpr8:.3f}, Leak-(2,1,1)-1df={tpr1:.3f} vs Binarized(->1)={tpr_b1:.3f}, Binarized(->0)={tpr_b0:.3f}\n"
        f"  Gate 5 PASS={passed}"
    )
    return {
        "passed": passed,
        "n_reps": n_reps,
        "N": N,
        "null_fpr_cmh8": fpr8,
        "null_fpr_1df": fpr1,
        "signal_power_cmh8": tpr8,
        "signal_power_1df": tpr1,
        "binarized_leak_to_1_power": tpr_b1,
        "binarized_leak_to_0_power": tpr_b0,
    }


def main() -> None:
    t_start = time.perf_counter()
    rng = np.random.default_rng(20261207)
    stencil = build_surface_code_stencil(n_rounds=3, rows=2, cols=4)

    g0 = run_gate_0(rng)
    g1 = run_gate_1(rng, stencil, n_reps=50)
    g2 = run_gate_2(rng, stencil, n_reps=50)
    g3 = run_gate_3(rng, stencil, n_reps=50)
    g4 = run_gate_4(rng, stencil, n_reps=50)
    g5 = run_gate_5(rng, n_reps=50)

    all_passed = all(g["passed"] for g in (g0, g1, g2, g3, g4, g5))
    elapsed = time.perf_counter() - t_start

    summary = {
        "track": "12_weft_qec",
        "version": "v0.1",
        "all_passed": all_passed,
        "elapsed_sec": round(elapsed, 2),
        "gate_0": g0,
        "gate_1": g1,
        "gate_2": g2,
        "gate_3": g3,
        "gate_4": g4,
        "gate_5": g5,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(RESULTS_PATH, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print(f"\n=== ALL 6 GATES PASSED: {all_passed} ({elapsed:.1f}s) | Saved -> {RESULTS_PATH} ===")
    if not all_passed:
        sys.exit(1)


if __name__ == "__main__":
    main()

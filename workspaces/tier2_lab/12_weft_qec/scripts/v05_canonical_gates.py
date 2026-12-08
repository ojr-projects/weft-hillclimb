#!/usr/bin/env python3
"""v05_canonical_gates.py — Track 12 (WEFT-QEC) v0.5 Canonical Unified Gates.

Resolves AUDIT 1 Pass 1 Steers T12-S1(b), T12-S2 (null barrier), T12-S3, T12-S4, T12-S5
at ONE frozen canonical configuration (weft_qec_core.CANONICAL_CONFIG):
  - act_edges = CANONICAL_ACT_EDGES (15 fixed bins x 4 time blocks = 60 strata)
  - min_stratum_n = 500, boundary_eps = 1e-4
  - refine_top_k_o3 = 256, refine_top_k_o4 = 275

Gates (Binary Order-3 & Order-4 Only; Ternary Gate 5 in v01_qec_oracle_gate.py):
  Gate 0: Exact Mobius identities, C99 bitplane parity, & stratified 1s vs SciPy L-BFGS-B.
  Gate 1 (Oracle-Fail #1): 1.35x pairwise miscal -> Primal 2x2^3 fails; dd-XOR2, DMW-2s, 1s-XOR2 hold.
  Gate 2 (Oracle-Fail #2): Drift + 0.3% bursts + Berkson collider at CANONICAL_CONFIG.
  Gate 3 (Oracle-Fail #3): Rare (1,1,1) Poisson skew (p~0.005, N=100k) null & power:
          Naive marginal-SE fails, unregularized DMW-1s (pc=0) explodes, Profile LRT beats DMW-2s/1s (pc=0.5).
  Gate 4: Power + matched Y4 cancellation + DMW-2s + k_ijk + quad_mix2_barrier_dd on (true, decoy, null).
  Gate 5 (Willow Geometry 1-Sample & 2%/5% Burst Gate): Real d7/X/r50 RL_DEM topology (M=1236, M4=275),
          proving pooled 1s XOR2/XOR3 & unstratified dd fail under bursts while stratified 1s XOR2/XOR3 hold.
  Gate 6 (Formal Order-4 Gate): All-14-lower-order-nonzero null (M4=275, tail check),
          planted w_1234 power & w_123_eff - w_1234 subtraction, and 2 Order-4 oracle-fails.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from scipy.optimize import minimize
from scipy.stats import binomtest, chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vault_guard  # noqa: E402
import weft_qec_core as wc  # noqa: E402
import willow_io as wio  # noqa: E402
import v01_qec_oracle_gate as v01  # noqa: E402
import v02_willow_dev_probe as vp  # noqa: E402
import v03_willow_hyperedge_tomography as v3  # noqa: E402
import v04_willow_audit_polish as v4  # noqa: E402

RESULTS_PATH = Path(__file__).resolve().parents[1] / "results" / "v05_canonical_gates.json"
CFG = wc.CANONICAL_CONFIG


def _cal_summary(all_g2: List[np.ndarray], max_g2: List[float], crit_g2: float) -> Dict[str, object]:
    pooled = np.concatenate(all_g2)
    m_arr = np.asarray(max_g2, dtype=np.float64)
    n_reps = int(m_arr.size)
    k_fp = int(np.sum(m_arr > crit_g2))
    fwer = float(k_fp / max(n_reps, 1))
    binom_p = float(binomtest(k_fp, max(n_reps, 1), 0.05, alternative="greater").pvalue) if n_reps > 0 else 1.0
    q999 = float(np.quantile(pooled, 0.999))
    q9999 = float(np.quantile(pooled, 0.9999))
    n_tests = int(pooled.size)
    frac_gt_384 = float(np.mean(pooled > 3.841458820694124))
    mean_g2 = float(np.mean(pooled))
    q999_ok = True if n_tests < 2_500 else (q999 <= 12.8)
    q9999_ok = True if n_tests < 10_000 else (q9999 <= 18.0)
    calibrated = q999_ok and q9999_ok and ((fwer <= 0.12) or (binom_p >= 0.05))
    return {
        "n_reps": n_reps,
        "n_tests": n_tests,
        "fwer": round(fwer, 4),
        "k_fp": k_fp,
        "binom_p_le_005": round(binom_p, 4),
        "mean_g2": round(mean_g2, 4),
        "frac_gt_384": round(frac_gt_384, 4),
        "median_max_g2": round(float(np.median(m_arr)), 3),
        "emp_q999": round(q999, 3),
        "chi2_q999": 10.828,
        "emp_q9999": round(q9999, 3),
        "chi2_q9999": 15.137,
        "calibrated": bool(calibrated),
    }


def gate_0_parity(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== GATE 0: Exact Identities, C99 Parity, & Stratified 1s vs SciPy L-BFGS-B ===", flush=True)
    # 1. Mobius Order-3 & Order-4 roundtrip
    max_err3 = 0.0
    for _ in range(30):
        w = np.array([rng.uniform(0.01, 0.09), rng.uniform(0.01, 0.09), rng.uniform(0.01, 0.09),
                      rng.uniform(-0.01, 0.03), rng.uniform(-0.01, 0.03), rng.uniform(-0.01, 0.03),
                      rng.uniform(-0.008, 0.008)])
        max_err3 = max(max_err3, float(np.max(np.abs(wc.xor_dem_w_from_probs(wc.xor_dem_probs(w)) - w))))

    max_err4 = 0.0
    for _ in range(30):
        w4 = np.zeros(15)
        w4[:4] = rng.uniform(0.02, 0.08, 4)
        w4[4:10] = rng.uniform(-0.005, 0.02, 6)
        w4[10:14] = rng.uniform(-0.003, 0.006, 4)
        w4[14] = rng.uniform(-0.003, 0.003)
        max_err4 = max(max_err4, float(np.max(np.abs(wc.xor4_dem_w_from_probs(wc.xor4_dem_probs(w4)) - w4))))

    # 2. C99 bitplane parity check vs np.bincount
    Z_chk = (rng.random((4000, 12)) < 0.08).astype(np.uint8)
    strata_chk = rng.integers(0, 5, size=4000, dtype=np.int32)
    scan_chk = wc.extract_all_stratified_tables(Z_chk, strata=strata_chk, n_strata=5)
    t_c99 = scan_chk["tables"]
    c99_diff = 0
    for tidx, (i, j, k) in enumerate(scan_chk["triplets"]):
        for s in range(5):
            m = strata_chk == s
            idx = (Z_chk[m, i].astype(np.int64) << 2) | (Z_chk[m, j].astype(np.int64) << 1) | Z_chk[m, k].astype(np.int64)
            ref = np.bincount(idx, minlength=8)
            c99_diff = max(c99_diff, int(np.max(np.abs(t_c99[tidx, s] - ref))))

    # 3. Stratified 1-sample O3 & O4 vs SciPy L-BFGS-B
    tabs3 = np.zeros((3, 4, 8), dtype=np.float64)
    for s in range(4):
        ws = np.array([0.05 + 0.01 * s, 0.06, 0.07, 0.01, 0.015, 0.005, 0.003])
        tabs3[:, s, :] = rng.multinomial(5000 + 2000 * s, wc.xor_dem_probs(ws), size=3)
    w_null3 = np.array([0.0, 0.001, -0.001])
    res3 = wc.xor2_g2_1sample_stratified_batch(tabs3, w_null=w_null3, refine_top_k=None, min_stratum_n=500, boundary_eps=1e-4)
    o3_scipy_diff = 0.0
    for t in range(3):
        n_s = tabs3[t] + 1e-4
        def _e3_h0(x):
            ll = 0.0; g = np.zeros_like(x)
            for s in range(4):
                p, ls, gr, _ = wc._eval_xor_probs_grad_fisher(n_s[s:s+1], np.append(x[6*s:6*(s+1)], w_null3[t])[None, :])
                if np.min(p) <= 1e-12: return 1e12, np.zeros_like(x)
                ll += ls[0]; g[6*s:6*(s+1)] = gr[0, :6]
            return -ll, -g
        def _e3_h1(x):
            ll = 0.0; g = np.zeros_like(x)
            for s in range(4):
                p, ls, gr, _ = wc._eval_xor_probs_grad_fisher(n_s[s:s+1], np.append(x[1+6*s:1+6*(s+1)], w_null3[t] + x[0])[None, :])
                if np.min(p) <= 1e-12: return 1e12, np.zeros_like(x)
                ll += ls[0]; g[0] += gr[0, 6]; g[1+6*s:1+6*(s+1)] = gr[0, :6]
            return -ll, -g
        x0 = np.zeros(25)
        for s in range(4): x0[1+6*s:1+6*s+3] = 0.15
        o0 = minimize(_e3_h0, x0[1:], jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-10})
        o1 = minimize(_e3_h1, x0, jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-10})
        o3_scipy_diff = max(o3_scipy_diff, abs(2.0 * (o0.fun - o1.fun) - float(res3["g2"][t])))

    tabs4 = np.zeros((2, 3, 16), dtype=np.float64)
    for s in range(3):
        ws = np.zeros(15); ws[:4] = 0.05 + 0.01 * s; ws[4:10] = 0.012; ws[10:14] = 0.003; ws[14] = 0.0018
        tabs4[:, s, :] = rng.multinomial(15_000 + 3000 * s, wc.xor4_dem_probs(ws), size=2)
    w_null4 = np.array([0.0, 0.0005])
    res4 = wc.xor3_g2_1sample_stratified_batch(tabs4, w_null=w_null4, refine_top_k=None, min_stratum_n=500, boundary_eps=1e-4)
    o4_scipy_diff = 0.0
    for t in range(2):
        n_s = tabs4[t] + 1e-4
        def _e4_h0(x):
            ll = 0.0; g = np.zeros_like(x)
            for s in range(3):
                p, ls, gr, _ = wc._eval_xor4_probs_grad_fisher(n_s[s:s+1], np.append(x[14*s:14*(s+1)], w_null4[t])[None, :])
                if np.min(p) <= 1e-12: return 1e12, np.zeros_like(x)
                ll += ls[0]; g[14*s:14*(s+1)] = gr[0, :14]
            return -ll, -g
        def _e4_h1(x):
            ll = 0.0; g = np.zeros_like(x)
            for s in range(3):
                p, ls, gr, _ = wc._eval_xor4_probs_grad_fisher(n_s[s:s+1], np.append(x[1+14*s:1+14*(s+1)], w_null4[t] + x[0])[None, :])
                if np.min(p) <= 1e-12: return 1e12, np.zeros_like(x)
                ll += ls[0]; g[0] += gr[0, 14]; g[1+14*s:1+14*(s+1)] = gr[0, :14]
            return -ll, -g
        x0 = np.zeros(1 + 3 * 14)
        for s in range(3): x0[1+14*s:1+14*s+4] = 0.15
        o0 = minimize(_e4_h0, x0[1:], jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-10})
        o1 = minimize(_e4_h1, x0, jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-10})
        o4_scipy_diff = max(o4_scipy_diff, abs(2.0 * (o0.fun - o1.fun) - float(res4["g2"][t])))

    passed = (max_err3 < 1e-12) and (max_err4 < 1e-12) and (c99_diff == 0) and (o3_scipy_diff < 1e-6) and (o4_scipy_diff < 1e-6)
    print(f"  O3_err={max_err3:.2e}, O4_err={max_err4:.2e}, C99_diff={c99_diff}, O3_LBFGSB={o3_scipy_diff:.2e}, O4_LBFGSB={o4_scipy_diff:.2e} -> PASS={passed}", flush=True)
    return {
        "passed": bool(passed),
        "max_mobius_err_o3": max_err3,
        "max_mobius_err_o4": max_err4,
        "c99_bitplane_max_diff": c99_diff,
        "strat_1s_o3_vs_scipy_max_diff": o3_scipy_diff,
        "strat_1s_o4_vs_scipy_max_diff": o4_scipy_diff,
    }


def gate_1_miscal_and_dmw(rng: np.random.Generator, stencil: Dict[str, object], n_reps: int = 50) -> Dict[str, object]:
    print("\n=== GATE 1 (Canonical): 1.35x Pairwise Miscalibration + Delta-Method Wald ===", flush=True)
    M = int(stencil["M"])
    T = (M * (M - 1) * (M - 2)) // 6
    crit_g2 = float(chi2.ppf(1.0 - 0.05 / T, df=1))
    crit_z = math.sqrt(crit_g2)
    N = 150_000

    primal_fwer = 0
    primal_max_z = []
    all_dd, max_dd, all_dmw, max_dmw, all_1s, max_1s = [], [], [], [], [], []
    for _ in range(n_reps):
        ZA, _, _ = v01.simulate_qec_xor_dem(rng, N, stencil, p1=0.010 * 1.35, p2_space=0.010 * 1.35, p2_time=0.012 * 1.35, p2_hook=0.008 * 1.35)
        ZB, _, _ = v01.simulate_qec_xor_dem(rng, N, stencil, p1=0.010, p2_space=0.010, p2_time=0.012, p2_hook=0.008)
        sA = wc.extract_all_stratified_tables(ZA)["tables"]
        sB = wc.extract_all_stratified_tables(ZB)["tables"]

        z_prim = wc.primal_ipf_dd_batch(sA, sB)
        mp = float(np.max(np.abs(z_prim)))
        primal_max_z.append(mp)
        primal_fwer += int(mp > crit_z)

        r_dd = wc.dd_xor2_stratified_batch(sA, sB, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        r_dmw = wc.baseline_delta_method_wald_dd(sA, sB, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
        r_1s = wc.xor2_g2_1sample_stratified_batch(sA, w_null=0.0, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        all_dd.append(r_dd["g2"]); max_dd.append(float(np.max(r_dd["g2"])))
        all_dmw.append(r_dmw["g2"]); max_dmw.append(float(np.max(r_dmw["g2"])))
        all_1s.append(r_1s["g2"]); max_1s.append(float(np.max(r_1s["g2"])))

    p_fwer = float(primal_fwer / n_reps)
    c_dd = _cal_summary(all_dd, max_dd, crit_g2)
    c_dmw = _cal_summary(all_dmw, max_dmw, crit_g2)
    c_1s = _cal_summary(all_1s, max_1s, crit_g2)
    passed = (p_fwer >= 0.80) and c_dd["calibrated"] and c_dmw["calibrated"] and c_1s["calibrated"]
    print(f"  Primal={p_fwer:.3f} | dd-XOR2={c_dd['fwer']:.3f}(q999={c_dd['emp_q999']}) | DMW-2s={c_dmw['fwer']:.3f}(q999={c_dmw['emp_q999']}) | 1s-XOR2={c_1s['fwer']:.3f}(q999={c_1s['emp_q999']}) -> PASS={passed}", flush=True)
    return {
        "passed": bool(passed), "n_reps": n_reps, "N": N, "crit_g2": round(crit_g2, 3),
        "primal_fwer": p_fwer, "primal_median_max_abs_z": round(float(np.median(primal_max_z)), 2),
        "dd_xor2_cal": c_dd, "dmw_2s_cal": c_dmw, "strat_1s_xor2_cal": c_1s,
    }


def gate_2_burst_collider_canonical(rng: np.random.Generator, stencil: Dict[str, object], n_reps: int = 50) -> Dict[str, object]:
    print("\n=== GATE 2 (Canonical Config): Drift + 0.3% Bursts + Berkson Collider ===", flush=True)
    M = int(stencil["M"])
    T = (M * (M - 1) * (M - 2)) // 6
    crit_g2 = float(chi2.ppf(1.0 - 0.05 / T, df=1))
    crit_z = math.sqrt(crit_g2)
    N = 150_000
    drift = np.array([0.65, 0.85, 1.15, 1.45])

    cnt_unstrat_dd = cnt_pooled_1s = cnt_inwin = cnt_quant = 0
    inwin_neg = []
    all_dd, max_dd, all_1s, max_1s, all_dmw, max_dmw = [], [], [], [], [], []
    for _ in range(n_reps):
        ZA, ZremA, tA = v01.simulate_qec_xor_dem(rng, N, stencil, p1=0.009, p2_space=0.007, p2_time=0.008, p2_hook=0.005, n_blocks=4, drift_scales=drift, burst_prob=0.003, burst_flip=0.40)
        ZB, ZremB, tB = v01.simulate_qec_xor_dem(rng, N, stencil, p1=0.009, p2_space=0.007, p2_time=0.008, p2_hook=0.005, n_blocks=4, drift_scales=None, burst_prob=0.0)

        tA0 = wc.extract_all_stratified_tables(ZA)["tables"]
        tB0 = wc.extract_all_stratified_tables(ZB)["tables"]
        r_un_dd = wc.dd_xor2_stratified_batch(tA0, tB0, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        g1_pool, _, _ = wc.xor2_g2_1sample_batch(tA0[:, 0, :])
        cnt_unstrat_dd += int(np.max(r_un_dd["g2"]) > crit_g2)
        cnt_pooled_1s += int(np.max(g1_pool) > crit_g2)

        m_w3 = ZA.sum(axis=1) == 3
        t_w3 = wc.extract_all_stratified_tables(ZA[m_w3])["tables"][:, 0].astype(np.float64) + 0.5
        z_in = np.sum(wc.SIGN_VEC_PRIMAL * np.log(t_w3), axis=-1) / np.sqrt(np.sum(1.0 / t_w3, axis=-1))
        sig_in = np.abs(z_in) > crit_z
        if np.any(sig_in):
            cnt_inwin += 1
            inwin_neg.append(float(np.mean(z_in[sig_in] < 0.0)))

        stAq, stBq, Sq = wc.compute_joint_strata_pair(ZremA, tA, ZremB, tB, n_act_bins=6, method="quantile")
        rq = wc.dd_xor2_stratified_batch(
            wc.extract_all_stratified_tables(ZA, strata=stAq, n_strata=Sq)["tables"],
            wc.extract_all_stratified_tables(ZB, strata=stBq, n_strata=Sq)["tables"],
            refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"],
        )
        cnt_quant += int(np.max(rq["g2"]) > crit_g2)

        stA, S_fw = wc.compute_fixed_activity_strata(ZremA, tA)
        stB, _ = wc.compute_fixed_activity_strata(ZremB, tB)
        sA = wc.extract_all_stratified_tables(ZA, strata=stA, n_strata=S_fw)["tables"]
        sB = wc.extract_all_stratified_tables(ZB, strata=stB, n_strata=S_fw)["tables"]
        r_dd = wc.dd_xor2_stratified_batch(sA, sB, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        r_1s = wc.xor2_g2_1sample_stratified_batch(sA, w_null=0.0, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        r_dmw = wc.baseline_delta_method_wald_dd(sA, sB, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
        all_dd.append(r_dd["g2"]); max_dd.append(float(np.max(r_dd["g2"])))
        all_1s.append(r_1s["g2"]); max_1s.append(float(np.max(r_1s["g2"])))
        all_dmw.append(r_dmw["g2"]); max_dmw.append(float(np.max(r_dmw["g2"])))

    f_un_dd = cnt_unstrat_dd / n_reps
    f_pool_1s = cnt_pooled_1s / n_reps
    f_inw = cnt_inwin / n_reps
    f_qnt = cnt_quant / n_reps
    neg_sh = float(np.mean(inwin_neg)) if inwin_neg else 0.0
    c_dd = _cal_summary(all_dd, max_dd, crit_g2)
    c_1s = _cal_summary(all_1s, max_1s, crit_g2)
    c_dmw = _cal_summary(all_dmw, max_dmw, crit_g2)
    passed = (f_un_dd >= 0.90) and (f_pool_1s >= 0.90) and (f_inw >= 0.80) and (neg_sh >= 0.90) and (f_qnt > 0.20) and c_dd["calibrated"] and c_1s["calibrated"] and c_dmw["calibrated"]
    print(f"  Failures: unstrat_dd={f_un_dd:.2f}, pooled_1s={f_pool_1s:.2f}, inwin={f_inw:.2f}(neg={neg_sh:.3f}), quant={f_qnt:.2f}", flush=True)
    print(f"  Calibrated: dd={c_dd['fwer']:.3f}(q999={c_dd['emp_q999']}), 1s={c_1s['fwer']:.3f}(q999={c_1s['emp_q999']}), DMW-2s={c_dmw['fwer']:.3f}(q999={c_dmw['emp_q999']}) -> PASS={passed}", flush=True)
    return {
        "passed": bool(passed), "n_reps": n_reps, "N": N,
        "fwer_unstratified_dd": f_un_dd, "fwer_pooled_1s": f_pool_1s,
        "fwer_inwindow_collider": f_inw, "inwindow_negative_sign_frac": round(neg_sh, 4),
        "fwer_quantile_disjoint": f_qnt,
        "canonical_dd_xor2_cal": c_dd, "canonical_1s_xor2_cal": c_1s, "canonical_dmw_2s_cal": c_dmw,
    }


def gate_3_rare_event_lrt_vs_dmw(rng: np.random.Generator, stencil: Dict[str, object], n_null: int = 50, n_pwr: int = 100) -> Dict[str, object]:
    print("\n=== GATE 3: Rare (1,1,1) Poisson Skew (p~0.005, N=100k) Null & Power: Profile LRT vs Delta-Method Wald ===", flush=True)
    M = int(stencil["M"])
    T = (M * (M - 1) * (M - 2)) // 6
    crit_g2 = float(chi2.ppf(1.0 - 0.05 / T, df=1))
    crit_z = math.sqrt(crit_g2)
    N = 100_000

    naive_fwer = dmw0_1s_fwer = dmw0_2s_fwer = 0
    naive_max = []; dmw0_1s_max = []
    all_dd, max_dd, all_1s, max_1s, all_dmw2, max_dmw2, all_dmw1, max_dmw1 = [], [], [], [], [], [], [], []
    for _ in range(n_null):
        ZA, _, _ = v01.simulate_qec_xor_dem(rng, N, stencil, p1=0.0025, p2_space=0.0005, p2_time=0.0006, p2_hook=0.0003)
        ZB, _, _ = v01.simulate_qec_xor_dem(rng, N, stencil, p1=0.0025, p2_space=0.0005, p2_time=0.0006, p2_hook=0.0003)
        sA = wc.extract_all_stratified_tables(ZA)["tables"]
        sB = wc.extract_all_stratified_tables(ZB)["tables"]

        zn, _ = wc.baseline_plugin_pijk_marginal_wald_dd(sA, sB)
        mn = float(np.max(np.abs(zn))); naive_max.append(mn); naive_fwer += int(mn > crit_z)

        r_dmw0_1s = wc.baseline_delta_method_wald_1sample(sA, w_null=0.0, pseudocount=0.0, min_stratum_n=CFG["min_stratum_n"])
        r_dmw0_2s = wc.baseline_delta_method_wald_dd(sA, sB, pseudocount=0.0, min_stratum_n=CFG["min_stratum_n"])
        dmw0_1s_max.append(float(np.max(r_dmw0_1s["g2"])))
        dmw0_1s_fwer += int(float(np.max(r_dmw0_1s["g2"])) > crit_g2)
        dmw0_2s_fwer += int(float(np.max(r_dmw0_2s["g2"])) > crit_g2)

        r_dd = wc.dd_xor2_stratified_batch(sA, sB, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        r_1s = wc.xor2_g2_1sample_stratified_batch(sA, w_null=0.0, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        r_dmw5_2s = wc.baseline_delta_method_wald_dd(sA, sB, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
        r_dmw5_1s = wc.baseline_delta_method_wald_1sample(sA, w_null=0.0, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])

        all_dd.append(r_dd["g2"]); max_dd.append(float(np.max(r_dd["g2"])))
        all_1s.append(r_1s["g2"]); max_1s.append(float(np.max(r_1s["g2"])))
        all_dmw2.append(r_dmw5_2s["g2"]); max_dmw2.append(float(np.max(r_dmw5_2s["g2"])))
        all_dmw1.append(r_dmw5_1s["g2"]); max_dmw1.append(float(np.max(r_dmw5_1s["g2"])))

    # Rare-event signal power (p~0.005, N=100k, p3=2.5e-4)
    p_lrt2 = p_lrt1 = p_dmw2 = p_dmw1 = 0
    for _ in range(n_pwr):
        ZA, _, _ = v01.simulate_qec_xor_dem(rng, N, stencil, p1=0.002, p2_space=0.001, p2_time=0.001, p2_hook=0.0005, planted_3body=((0, 1, 2), 2.5e-4))
        ZB, _, _ = v01.simulate_qec_xor_dem(rng, N, stencil, p1=0.002, p2_space=0.001, p2_time=0.001, p2_hook=0.0005)
        bA = (ZA[:, 0].astype(np.int32) << 2) | (ZA[:, 1].astype(np.int32) << 1) | ZA[:, 2].astype(np.int32)
        bB = (ZB[:, 0].astype(np.int32) << 2) | (ZB[:, 1].astype(np.int32) << 1) | ZB[:, 2].astype(np.int32)
        tA = np.bincount(bA, minlength=8)[None, None, :]
        tB = np.bincount(bB, minlength=8)[None, None, :]
        p_lrt2 += int(wc.dd_xor2_stratified_batch(tA, tB, refine_top_k=None, min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])["g2"][0] > crit_g2)
        p_lrt1 += int(wc.xor2_g2_1sample_stratified_batch(tA, w_null=0.0, refine_top_k=None, min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])["g2"][0] > crit_g2)
        p_dmw2 += int(wc.baseline_delta_method_wald_dd(tA, tB, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])["g2"][0] > crit_g2)
        p_dmw1 += int(wc.baseline_delta_method_wald_1sample(tA, w_null=0.0, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])["g2"][0] > crit_g2)

    c_dd = _cal_summary(all_dd, max_dd, crit_g2)
    c_1s = _cal_summary(all_1s, max_1s, crit_g2)
    c_dmw2 = _cal_summary(all_dmw2, max_dmw2, crit_g2)
    c_dmw1 = _cal_summary(all_dmw1, max_dmw1, crit_g2)
    pwr_dd, pwr_1s = p_lrt2 / n_pwr, p_lrt1 / n_pwr
    pwr_dmw2, pwr_dmw1 = p_dmw2 / n_pwr, p_dmw1 / n_pwr
    passed = (naive_fwer / n_null >= 0.50) and (dmw0_1s_fwer / n_null >= 0.50) and c_dd["calibrated"] and c_dmw2["calibrated"] and (pwr_dd > pwr_dmw2) and (pwr_1s > pwr_dmw1)
    print(f"  Null FWER: naive_pijk={naive_fwer/n_null:.2f}, DMW_1s(pc=0)={dmw0_1s_fwer/n_null:.2f}, DMW_2s(pc=0)={dmw0_2s_fwer/n_null:.2f} | dd={c_dd['fwer']:.2f}, 1s={c_1s['fwer']:.2f}, DMW(pc=0.5)={c_dmw2['fwer']:.2f}/{c_dmw1['fwer']:.2f}", flush=True)
    print(f"  Rare Power (p3=2.5e-4, N=100k): LRT-2s={pwr_dd:.2f} vs DMW-2s(pc=0.5)={pwr_dmw2:.2f} | LRT-1s={pwr_1s:.2f} vs DMW-1s(pc=0.5)={pwr_dmw1:.2f} -> PASS={passed}", flush=True)
    return {
        "passed": bool(passed), "n_null": n_null, "n_pwr": n_pwr, "N": N,
        "naive_marginal_wald_fwer": round(naive_fwer / n_null, 4), "naive_median_max_z": round(float(np.median(naive_max)), 2),
        "dmw_1s_pc0_fwer": round(dmw0_1s_fwer / n_null, 4), "dmw_1s_pc0_median_max_g2": round(float(np.median(dmw0_1s_max)), 2),
        "dmw_2s_pc0_fwer": round(dmw0_2s_fwer / n_null, 4),
        "dd_xor2_cal": c_dd, "strat_1s_xor2_cal": c_1s, "dmw_2s_pc05_cal": c_dmw2, "dmw_1s_pc05_cal": c_dmw1,
        "rare_power_lrt_2s": pwr_dd, "rare_power_dmw_2s_pc05": pwr_dmw2,
        "rare_power_lrt_1s": pwr_1s, "rare_power_dmw_1s_pc05": pwr_dmw1,
    }


def gate_4_power_dmw_and_barrier(rng: np.random.Generator, stencil: Dict[str, object], n_reps: int = 50) -> Dict[str, object]:
    print("\n=== GATE 4: Power, Matched Y4, DMW-2s, k_ijk, & Barrier (True / Decoy / Null) ===", flush=True)
    M = int(stencil["M"])
    triplets = wc.triplet_index_list(M)
    T = triplets.shape[0]
    crit_g2 = float(chi2.ppf(1.0 - 0.05 / T, df=1))
    crit_z = math.sqrt(crit_g2)
    N = 200_000
    drift = np.array([0.70, 0.90, 1.10, 1.30])
    target_triple = (0, 1, 8); target_witness = 2
    decoy_quad = (12, 13, 20, 14); decoy_triple = (12, 13, 20); decoy_witness = 14
    null_quad = (4, 5, 16, 11)  # true zero-3-body control triple + distant witness

    target_tidx = int(np.where((triplets == target_triple).all(axis=1))[0][0])
    decoy_set = set(decoy_quad)
    bg_mask = np.array([(t != target_tidx) and not (set(map(int, tr)).issubset(decoy_set)) for t, tr in enumerate(triplets)])

    dd_hits = dmw_hits = k3_fwer = naive_fwer = 0
    all_bg_dd, max_bg_dd, all_bg_dmw, max_bg_dmw = [], [], [], []
    null_bg_k3, alt_k3, alt_dd = [], [], []
    dll_true, dll_decoy, dll_null = [], [], []

    def _c16(Z_arr, quad):
        a, b, c, d = quad
        idx = (Z_arr[:, a].astype(np.int64) << 3) | (Z_arr[:, b].astype(np.int64) << 2) | (Z_arr[:, c].astype(np.int64) << 1) | Z_arr[:, d].astype(np.int64)
        return np.bincount(idx, minlength=16)

    for rep in range(n_reps):
        ZA, ZremA, tA = v01.simulate_qec_xor_dem(
            rng, N, stencil, p1=0.0015 * 1.35, p2_space=0.0010 * 1.35, p2_time=0.0012 * 1.35, p2_hook=0.0008 * 1.35,
            p4_y=0.0005, n_blocks=4, drift_scales=drift, burst_prob=0.003, burst_flip=0.40,
            planted_3body=(target_triple, 5e-4), patch_burst_decoy=(decoy_quad, 0.004, 0.40),
        )
        ZB, ZremB, tB = v01.simulate_qec_xor_dem(
            rng, N, stencil, p1=0.0015, p2_space=0.0010, p2_time=0.0012, p2_hook=0.0008,
            p4_y=0.0005, n_blocks=4, drift_scales=None, burst_prob=0.0,
        )
        stA, S_fw = wc.compute_fixed_activity_strata(ZremA, tA)
        stB, _ = wc.compute_fixed_activity_strata(ZremB, tB)
        sA = wc.extract_all_stratified_tables(ZA, strata=stA, n_strata=S_fw)["tables"]
        sB = wc.extract_all_stratified_tables(ZB, strata=stB, n_strata=S_fw)["tables"]

        r_dd = wc.dd_xor2_stratified_batch(sA, sB, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        r_dmw = wc.baseline_delta_method_wald_dd(sA, sB, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
        z_k3, _ = wc.baseline_connected_cumulant_dd(sA, sB)
        z_nv, _ = wc.baseline_plugin_pijk_marginal_wald_dd(sA, sB)

        dd_hits += int(r_dd["g2"][target_tidx] > crit_g2)
        dmw_hits += int(r_dmw["g2"][target_tidx] > crit_g2)
        all_bg_dd.append(r_dd["g2"][bg_mask]); max_bg_dd.append(float(np.max(r_dd["g2"][bg_mask])))
        all_bg_dmw.append(r_dmw["g2"][bg_mask]); max_bg_dmw.append(float(np.max(r_dmw["g2"][bg_mask])))
        k3_fwer += int(float(np.max(np.abs(z_k3[bg_mask]))) > crit_z)
        naive_fwer += int(float(np.max(np.abs(z_nv[bg_mask]))) > crit_z)
        null_bg_k3.append(float(np.max(np.abs(z_k3[bg_mask]))))
        alt_k3.append(abs(float(z_k3[target_tidx])))
        alt_dd.append(float(r_dd["g2"][target_tidx]))

        qA = ZremA.mean(axis=1) < (1.0 / 12.0)
        qB = ZremB.mean(axis=1) < (1.0 / 12.0)
        mt = wc.quad_mix2_barrier_dd(_c16(ZA[qA], (*target_triple, target_witness)), _c16(ZB[qB], (*target_triple, target_witness)), n_restarts=3, seed=100 + rep)
        md = wc.quad_mix2_barrier_dd(_c16(ZA[qA], (*decoy_triple, decoy_witness)), _c16(ZB[qB], (*decoy_triple, decoy_witness)), n_restarts=3, seed=200 + rep)
        mn = wc.quad_mix2_barrier_dd(_c16(ZA[qA], null_quad), _c16(ZB[qB], null_quad), n_restarts=3, seed=300 + rep)
        dll_true.append(mt["dll_local3_vs_burst2"])
        dll_decoy.append(md["dll_local3_vs_burst2"])
        dll_null.append(mn["dll_local3_vs_burst2"])

    c_dd = _cal_summary(all_bg_dd, max_bg_dd, crit_g2)
    c_dmw = _cal_summary(all_bg_dmw, max_bg_dmw, crit_g2)
    k3_thr = float(np.quantile(null_bg_k3, 0.95))
    k3_pwr = float(np.mean(np.array(alt_k3) > k3_thr))
    true_pass = float(np.mean(np.array(dll_true) > 0.0))
    decoy_rej = float(np.mean(np.array(dll_decoy) < 0.0))
    null_pass_gt0 = float(np.mean(np.array(dll_null) > 0.0))
    passed = (dd_hits / n_reps >= 0.80) and c_dd["calibrated"] and c_dmw["calibrated"] and (dd_hits / n_reps > k3_pwr) and (true_pass >= 0.90) and (decoy_rej >= 0.90)
    print(f"  dd-XOR2 Power={dd_hits/n_reps:.3f} (BG+Y4 FWER={c_dd['fwer']:.3f}) | DMW-2s Power={dmw_hits/n_reps:.3f} (FWER={c_dmw['fwer']:.3f}) | k_ijk matched={k3_pwr:.3f}", flush=True)
    print(f"  M_mix2 barrier: True dLL={np.median(dll_true):+.1f} ({true_pass:.2f}), Decoy dLL={np.median(dll_decoy):+.1f} ({decoy_rej:.2f}), Null dLL={np.median(dll_null):+.2f} (frac>0={null_pass_gt0:.2f}) -> PASS={passed}", flush=True)
    return {
        "passed": bool(passed), "n_reps": n_reps, "N": N,
        "dd_power": dd_hits / n_reps, "dd_median_target_g2": round(float(np.median(alt_dd)), 2), "dd_bg_y4_cal": c_dd,
        "dmw_2s_power": dmw_hits / n_reps, "dmw_2s_bg_y4_cal": c_dmw,
        "k3_bonf_bg_fwer": k3_fwer / n_reps, "k3_matched_fwer_power": k3_pwr, "naive_marginal_bg_fwer": naive_fwer / n_reps,
        "mix2_true_pass_frac": true_pass, "mix2_true_dll_median": round(float(np.median(dll_true)), 2),
        "mix2_decoy_reject_frac": decoy_rej, "mix2_decoy_dll_median": round(float(np.median(dll_decoy)), 2),
        "mix2_null_gt0_frac": null_pass_gt0, "mix2_null_dll_median": round(float(np.median(dll_null)), 3),
    }


def _inject_bursts(Z_3d: np.ndarray, burst_frac: float, rng: np.random.Generator) -> np.ndarray:
    Z_out = Z_3d.copy()
    n_shots, T_bulk, n_stab = Z_out.shape
    n_burst = int(round(burst_frac * n_shots))
    b_idx = rng.choice(n_shots, size=n_burst, replace=False)
    decay_ps = [0.45 * (0.92 ** k) for k in range(20)]
    for b_shot in b_idx:
        t0 = int(rng.integers(0, max(1, T_bulk - 10)))
        for k, p_flip in enumerate(decay_ps):
            if t0 + k >= T_bulk:
                break
            flips = (rng.random(n_stab) < p_flip).astype(np.uint8)
            Z_out[b_shot, t0 + k, :] ^= flips
    return Z_out


def gate_5_willow_geom_1sample_burst(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== GATE 5 (T12-S1b): Willow d7/X/r50 RL_DEM Geometry — Clean & 2%/5% Burst Nulls ===", flush=True)
    vault_guard.assert_dev_only("d7_at_q6_7/X/r50")
    run_rl = wio.load_willow_dev_run("d7_at_q6_7", "X", "r50", prior="rl_optimized")
    run_si = wio.load_willow_dev_run("d7_at_q6_7", "X", "r50", prior="si1000")
    b50 = vp.build_bulk_tensor(run_rl)
    motifs = vp.enumerate_motifs(b50["xy"], b50["dists"])
    t_st = list(range(2, len(b50["bulk_ts"]) - 3, 4))
    sched = v3.parse_circuit_schedule("d7_at_q6_7", "X", "r50")
    quads = v4.enumerate_unique_quads_with_mixed(b50["xy"], b50["dists"], sched, run_si["mechanisms"], b50["det_map"])

    M3 = len(motifs)
    M4 = len(quads)
    crit3 = float(chi2.ppf(1.0 - 0.05 / M3, df=1))
    crit4 = float(chi2.ppf(1.0 - 0.05 / M4, df=1))

    w_rl3 = v3.exact_dem_weights(run_rl["mechanisms"], b50["det_map"], motifs, t0=10)
    w_rl4 = v3.exact_dem_weights(run_rl["mechanisms"], b50["det_map"], quads, t0=10)
    exact_null3 = np.abs(w_rl3) < 1e-12
    ctrl3 = np.array([m["family"] == "C_distant_ctrl" for m in motifs])
    exact_null4 = np.abs(w_rl4) < 1e-12
    ctrl4 = np.array([q["family"] == "D4_distant_ctrl4" for q in quads])

    # Fixed 100k RL_DEM reference sample for dd comparison (same size across arms)
    Z_ref_rl = wio.sample_dem_shots(run_rl["mechanisms"], run_rl["n_det"], 100_000, rng)[:, b50["det_map"]]
    t3_ref, _ = vp.build_single_dataset_tables(Z_ref_rl, motifs, t_st)
    t4_ref, _ = v3.build_single_dataset_tables_4(Z_ref_rl, quads, t_st)

    def _run_arm(n_seeds: int, burst_frac: float) -> Dict[str, object]:
        o3_strat_all_g2, o3_strat_all_max = [], []
        o3_strat_en_g2, o3_strat_en_max = [], []
        o3_strat_ct_g2, o3_strat_ct_max = [], []
        o3_pool_en_g2, o3_pool_en_max = [], []
        o3_pool_ct_g2, o3_pool_ct_max = [], []
        o3_dmw_en_g2, o3_dmw_en_max = [], []
        o3_pool_dmw_en_g2, o3_pool_dmw_en_max = [], []
        dd_un_all_g2, dd_un_all_max = [], []
        dd_st_all_g2, dd_st_all_max = [], []

        o4_strat_all_g2, o4_strat_all_max = [], []
        o4_strat_en_g2, o4_strat_en_max = [], []
        o4_pool_en_g2, o4_pool_en_max = [], []
        o4_pool_ct_g2, o4_pool_ct_max = [], []

        for _ in range(n_seeds):
            Z_sim = wio.sample_dem_shots(run_rl["mechanisms"], run_rl["n_det"], 50_000, rng)[:, b50["det_map"]]
            if burst_frac > 0.0:
                Z_sim = _inject_bursts(Z_sim, burst_frac, rng)
            t3_st, t3_un = vp.build_single_dataset_tables(Z_sim, motifs, t_st)
            t4_st, t4_un = v3.build_single_dataset_tables_4(Z_sim, quads, t_st)

            r_1s_st = wc.xor2_g2_1sample_stratified_batch(
                t3_st, w_null=w_rl3, refine_top_k=CFG["refine_top_k_o3"],
                min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"],
        max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
            )
            g1_pool, _, _ = wc.xor2_g2_1sample_batch(t3_un[:, 0, :])
            r_dmw_1s = wc.baseline_delta_method_wald_1sample(t3_st, w_null=w_rl3, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
            r_pool_dmw = wc.baseline_delta_method_wald_1sample(t3_un, w_null=w_rl3, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
            r_dd_un = wc.dd_xor2_stratified_batch(t3_un, t3_ref.sum(axis=1, keepdims=True), refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
            r_dd_st = wc.dd_xor2_stratified_batch(t3_st, t3_ref, refine_top_k=CFG["refine_top_k_o3"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])

            o3_strat_all_g2.append(r_1s_st["g2"]); o3_strat_all_max.append(float(np.max(r_1s_st["g2"])))
            o3_strat_en_g2.append(r_1s_st["g2"][exact_null3]); o3_strat_en_max.append(float(np.max(r_1s_st["g2"][exact_null3])))
            o3_strat_ct_g2.append(r_1s_st["g2"][ctrl3]); o3_strat_ct_max.append(float(np.max(r_1s_st["g2"][ctrl3])))
            o3_pool_en_g2.append(g1_pool[exact_null3]); o3_pool_en_max.append(float(np.max(g1_pool[exact_null3])))
            o3_pool_ct_g2.append(g1_pool[ctrl3]); o3_pool_ct_max.append(float(np.max(g1_pool[ctrl3])))
            o3_dmw_en_g2.append(r_dmw_1s["g2"][exact_null3]); o3_dmw_en_max.append(float(np.max(r_dmw_1s["g2"][exact_null3])))
            o3_pool_dmw_en_g2.append(r_pool_dmw["g2"][exact_null3]); o3_pool_dmw_en_max.append(float(np.max(r_pool_dmw["g2"][exact_null3])))
            dd_un_all_g2.append(r_dd_un["g2"]); dd_un_all_max.append(float(np.max(r_dd_un["g2"])))
            dd_st_all_g2.append(r_dd_st["g2"]); dd_st_all_max.append(float(np.max(r_dd_st["g2"])))

            r4_1s_st = wc.xor3_g2_1sample_stratified_batch(
                t4_st, w_null=w_rl4, refine_top_k=CFG["refine_top_k_o4"],
                min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"],
        max_iter_h0=CFG["max_iter_h0"], max_iter_h1=CFG["max_iter_h1"],
            )
            g4_pool, _, _ = wc.xor3_g2_1sample_batch(t4_un[:, 0, :], boundary_eps=CFG["boundary_eps"])
            o4_strat_all_g2.append(r4_1s_st["g2"]); o4_strat_all_max.append(float(np.max(r4_1s_st["g2"])))
            o4_strat_en_g2.append(r4_1s_st["g2"][exact_null4]); o4_strat_en_max.append(float(np.max(r4_1s_st["g2"][exact_null4])))
            o4_pool_en_g2.append(g4_pool[exact_null4]); o4_pool_en_max.append(float(np.max(g4_pool[exact_null4])))
            o4_pool_ct_g2.append(g4_pool[ctrl4]); o4_pool_ct_max.append(float(np.max(g4_pool[ctrl4])))

        return {
            "n_seeds": n_seeds, "burst_frac": burst_frac,
            "o3_strat_1s_all_wRL": _cal_summary(o3_strat_all_g2, o3_strat_all_max, crit3),
            "o3_strat_1s_exact_null996": _cal_summary(o3_strat_en_g2, o3_strat_en_max, crit3),
            "o3_strat_1s_ctrl200": _cal_summary(o3_strat_ct_g2, o3_strat_ct_max, crit3),
            "o3_pooled_1s_exact_null996": _cal_summary(o3_pool_en_g2, o3_pool_en_max, crit3),
            "o3_pooled_1s_ctrl200": _cal_summary(o3_pool_ct_g2, o3_pool_ct_max, crit3),
            "o3_dmw_1s_exact_null996": _cal_summary(o3_dmw_en_g2, o3_dmw_en_max, crit3),
            "o3_pooled_dmw_1s_exact_null996": _cal_summary(o3_pool_dmw_en_g2, o3_pool_dmw_en_max, crit3),
            "o3_unstrat_dd_all1236": _cal_summary(dd_un_all_g2, dd_un_all_max, crit3),
            "o3_strat_dd_all1236": _cal_summary(dd_st_all_g2, dd_st_all_max, crit3),
            "o4_strat_1s_all_wRL": _cal_summary(o4_strat_all_g2, o4_strat_all_max, crit4),
            "o4_strat_1s_exact_null": _cal_summary(o4_strat_en_g2, o4_strat_en_max, crit4),
            "o4_pooled_1s_exact_null": _cal_summary(o4_pool_en_g2, o4_pool_en_max, crit4),
            "o4_pooled_1s_ctrl100": _cal_summary(o4_pool_ct_g2, o4_pool_ct_max, crit4),
        }

    arm_clean = _run_arm(10, 0.0)
    print(f"  Clean 10 seeds: O3 strat_1s_all mean={arm_clean['o3_strat_1s_all_wRL']['mean_g2']}, q999={arm_clean['o3_strat_1s_all_wRL']['emp_q999']}, FWER={arm_clean['o3_strat_1s_all_wRL']['fwer']} | O4 strat_1s_all mean={arm_clean['o4_strat_1s_all_wRL']['mean_g2']}, FWER={arm_clean['o4_strat_1s_all_wRL']['fwer']}", flush=True)
    arm_b2 = _run_arm(10, 0.02)
    print(f"  2% burst 10 seeds: pool_1s_ctrl FWER={arm_b2['o3_pooled_1s_ctrl200']['fwer']} | pool_o4 FWER={arm_b2['o4_pooled_1s_exact_null']['fwer']} | unstrat_dd FWER={arm_b2['o3_unstrat_dd_all1236']['fwer']} | strat_1s_O3 FWER={arm_b2['o3_strat_1s_all_wRL']['fwer']} (q999={arm_b2['o3_strat_1s_all_wRL']['emp_q999']}) | strat_1s_O4 FWER={arm_b2['o4_strat_1s_all_wRL']['fwer']}", flush=True)
    arm_b5 = _run_arm(5, 0.05)
    print(f"  5% burst 5 seeds:  pool_1s_ctrl FWER={arm_b5['o3_pooled_1s_ctrl200']['fwer']} | unstrat_dd FWER={arm_b5['o3_unstrat_dd_all1236']['fwer']} | strat_1s_O3 FWER={arm_b5['o3_strat_1s_all_wRL']['fwer']} (q999={arm_b5['o3_strat_1s_all_wRL']['emp_q999']}) | strat_1s_O4 FWER={arm_b5['o4_strat_1s_all_wRL']['fwer']}", flush=True)

    passed = (
        arm_clean["o3_strat_1s_all_wRL"]["calibrated"]
        and arm_clean["o4_strat_1s_all_wRL"]["calibrated"]
        and (arm_b2["o3_pooled_1s_exact_null996"]["fwer"] >= 0.80)
        and (arm_b2["o4_pooled_1s_exact_null"]["fwer"] >= 0.80)
        and (arm_b2["o3_unstrat_dd_all1236"]["fwer"] >= 0.80)
        and arm_b2["o3_strat_1s_all_wRL"]["calibrated"]
        and arm_b2["o4_strat_1s_all_wRL"]["calibrated"]
        and arm_b2["o3_strat_dd_all1236"]["calibrated"]
        and (arm_b5["o3_strat_1s_all_wRL"]["fwer"] <= 0.25)
        and (arm_b5["o3_strat_1s_all_wRL"]["mean_g2"] <= 1.25)
        and (arm_b5["o4_strat_1s_all_wRL"]["fwer"] <= 0.25)
        and (arm_b5["o4_strat_1s_all_wRL"]["mean_g2"] <= 1.25)
    )
    print(f"  Gate 5 PASS={passed}", flush=True)
    return {
        "passed": bool(passed),
        "M3": M3, "M4": M4, "n_exact_null3": int(exact_null3.sum()), "n_exact_null4": int(exact_null4.sum()),
        "crit3": round(crit3, 3), "crit4": round(crit4, 3),
        "clean_10seeds": arm_clean, "burst_2pct_10seeds": arm_b2, "burst_5pct_5seeds": arm_b5,
    }


def _primal_16cell_dd_z(tabA: np.ndarray, tabB: np.ndarray) -> np.ndarray:
    """Naive 16-cell alternating log-odds contrast (Order-4 Oracle-Fail)."""
    A = tabA.sum(axis=-2).astype(np.float64) + 0.5
    B = tabB.sum(axis=-2).astype(np.float64) + 0.5
    s16 = np.array([(-1) ** bin(a).count("1") for a in range(16)], dtype=np.float64)
    lorA = np.sum(s16[None, :] * np.log(A), axis=-1)
    lorB = np.sum(s16[None, :] * np.log(B), axis=-1)
    vA = np.sum(1.0 / A, axis=-1)
    vB = np.sum(1.0 / B, axis=-1)
    return (lorA - lorB) / np.sqrt(np.maximum(vA + vB, 1e-18))


def gate_6_order4_formal(rng: np.random.Generator) -> Dict[str, object]:
    print("\n=== GATE 6 (T12-S5): Formal Order-4 Gate (M4=275, All-14-Nonzero Null, Power, & Oracle-Fail) ===", flush=True)
    M4 = 275
    crit4 = float(chi2.ppf(1.0 - 0.05 / M4, df=1))
    crit4_z = math.sqrt(crit4)
    N = 550_000
    n_tb = 4; n_ab = 4; S = n_tb * n_ab  # 16 strata per quad (~34k each >> min_stratum_n=500)

    # (a) All-14-lower-order-nonzero Null (20 reps x 275 quads = 5,500 tests)
    n_null_reps = 20
    all_dd4, max_dd4, all_1s4, max_1s4, all_dmw4, max_dmw4 = [], [], [], [], [], []
    # Also check unstratified (pooled across S strata) exact null on same tables
    all_pool4, max_pool4 = [], []
    # Baseline weights with all 14 lower-order terms strictly nonzero, w_1234 = 0
    for _ in range(n_null_reps):
        tA = np.zeros((M4, S, 16), dtype=np.float64)
        tB = np.zeros((M4, S, 16), dtype=np.float64)
        for s in range(S):
            ws = np.zeros(15)
            ws[:4] = 0.055 + 0.006 * (s % 4) + 0.004 * (s // 4)
            ws[4:10] = 0.015
            ws[10:14] = 0.004
            ws[14] = 0.0
            ps = wc.xor4_dem_probs(ws)
            tA[:, s, :] = rng.multinomial(N // S, ps, size=M4)
            tB[:, s, :] = rng.multinomial(N // S, ps, size=M4)

        r_dd4 = wc.dd_xor3_stratified_batch(tA, tB, refine_top_k=CFG["refine_top_k_o4"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        r_1s4 = wc.xor3_g2_1sample_stratified_batch(tA, w_null=0.0, refine_top_k=CFG["refine_top_k_o4"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        r_dmw4 = wc.baseline_delta_method_wald_1sample(tA, w_null=0.0, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
        g4_pool, _, _ = wc.xor3_g2_1sample_batch(tA.sum(axis=1), boundary_eps=CFG["boundary_eps"])

        all_dd4.append(r_dd4["g2"]); max_dd4.append(float(np.max(r_dd4["g2"])))
        all_1s4.append(r_1s4["g2"]); max_1s4.append(float(np.max(r_1s4["g2"])))
        all_dmw4.append(r_dmw4["g2"]); max_dmw4.append(float(np.max(r_dmw4["g2"])))
        all_pool4.append(g4_pool); max_pool4.append(float(np.max(g4_pool)))

    c_dd4 = _cal_summary(all_dd4, max_dd4, crit4)
    c_1s4 = _cal_summary(all_1s4, max_1s4, crit4)
    c_dmw4 = _cal_summary(all_dmw4, max_dmw4, crit4)
    c_pool4 = _cal_summary(all_pool4, max_pool4, crit4)

    # (b) Planted w_1234 = 3e-4 Power (100 reps, N=550k) + w123_eff - w1234 recovery
    n_pwr4 = 100
    tA_p = np.zeros((n_pwr4, S, 16), dtype=np.float64)
    tB_p = np.zeros((n_pwr4, S, 16), dtype=np.float64)
    w4_true = 6.5e-4
    w3_sub_true = 0.005
    for s in range(S):
        wA_s = np.zeros(15)
        wA_s[:4] = 0.055 + 0.005 * (s % 4)
        wA_s[4:10] = 0.015
        wA_s[10:14] = w3_sub_true
        wA_s[14] = w4_true
        wB_s = wA_s.copy(); wB_s[14] = 0.0
        tA_p[:, s, :] = rng.multinomial(N // S, wc.xor4_dem_probs(wA_s), size=n_pwr4)
        tB_p[:, s, :] = rng.multinomial(N // S, wc.xor4_dem_probs(wB_s), size=n_pwr4)

    r_pwr_dd4 = wc.dd_xor3_stratified_batch(tA_p, tB_p, refine_top_k=None, min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
    r_pwr_1s4 = wc.xor3_g2_1sample_stratified_batch(tA_p, w_null=0.0, refine_top_k=None, min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
    r_pwr_dmw4 = wc.baseline_delta_method_wald_1sample(tA_p, w_null=0.0, pseudocount=0.5, min_stratum_n=CFG["min_stratum_n"])
    # Exact sub-triple marginalization on A: marginalize axis 3 -> 8-cell tables
    tA_sub = tA_p.reshape(n_pwr4, S, 2, 2, 2, 2).sum(axis=-1).reshape(n_pwr4, S, 8)
    r_sub3 = wc.xor2_g2_1sample_stratified_batch(tA_sub, w_null=0.0, refine_top_k=None, min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
    w3_pure_est = r_sub3["w_hat"] - r_pwr_1s4["w_hat"]

    # (c) Order-4 Oracle-Fails: (i) 1.35x miscalibration breaks primal 16-cell; (ii) 2% global burst breaks pooled 1s-XOR3
    n_of = 20
    primal4_fwer = pool4_burst_fwer = 0
    all_of_dd4, max_of_dd4, all_of_1s4, max_of_1s4 = [], [], [], []
    for _ in range(n_of):
        # Miscalibration
        tA_m = np.zeros((M4, 1, 16), dtype=np.float64)
        tB_m = np.zeros((M4, 1, 16), dtype=np.float64)
        wB_m = np.zeros(15); wB_m[:4] = 0.05; wB_m[4:10] = 0.015; wB_m[10:14] = 0.004
        wA_m = wB_m.copy(); wA_m[:10] *= 1.35; wA_m[10:14] *= 1.35
        tA_m[:, 0, :] = rng.multinomial(N, wc.xor4_dem_probs(wA_m), size=M4)
        tB_m[:, 0, :] = rng.multinomial(N, wc.xor4_dem_probs(wB_m), size=M4)
        zp4 = _primal_16cell_dd_z(tA_m, tB_m)
        primal4_fwer += int(float(np.max(np.abs(zp4))) > crit4_z)
        r_m_dd4 = wc.dd_xor3_stratified_batch(tA_m, tB_m, refine_top_k=CFG["refine_top_k_o4"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        all_of_dd4.append(r_m_dd4["g2"]); max_of_dd4.append(float(np.max(r_m_dd4["g2"])))

        # 2% global burst across strata: stratum S-1 has elevated rate (0.30) for 2% of shots
        tA_b = np.zeros((M4, S, 16), dtype=np.float64)
        for s in range(S):
            ws = np.zeros(15)
            if s == S - 1:
                ws[:4] = 0.40; ws[4:10] = 0.02; ws[10:14] = 0.004
                n_s = int(round(0.02 * N))
            else:
                ws[:4] = 0.055; ws[4:10] = 0.012; ws[10:14] = 0.003
                n_s = int(round(0.98 * N / (S - 1)))
            tA_b[:, s, :] = rng.multinomial(n_s, wc.xor4_dem_probs(ws), size=M4)
        g4_bp, _, _ = wc.xor3_g2_1sample_batch(tA_b.sum(axis=1), boundary_eps=CFG["boundary_eps"])
        pool4_burst_fwer += int(float(np.max(g4_bp)) > crit4)
        r_b_1s4 = wc.xor3_g2_1sample_stratified_batch(tA_b, w_null=0.0, refine_top_k=CFG["refine_top_k_o4"], min_stratum_n=CFG["min_stratum_n"], boundary_eps=CFG["boundary_eps"])
        all_of_1s4.append(r_b_1s4["g2"]); max_of_1s4.append(float(np.max(r_b_1s4["g2"])))

    c_of_dd4 = _cal_summary(all_of_dd4, max_of_dd4, crit4)
    c_of_1s4 = _cal_summary(all_of_1s4, max_of_1s4, crit4)

    pwr_dd4 = float(np.mean(r_pwr_dd4["g2"] > crit4))
    pwr_1s4 = float(np.mean(r_pwr_1s4["g2"] > crit4))
    pwr_dmw4 = float(np.mean(r_pwr_dmw4["g2"] > crit4))
    mean_w4_est = float(np.mean(r_pwr_1s4["w_hat"]))
    mean_w3_pure_est = float(np.mean(w3_pure_est))

    passed = (
        c_dd4["calibrated"]
        and c_1s4["calibrated"]
        and (pwr_dd4 >= 0.85)
        and (pwr_1s4 >= 0.90)
        and (primal4_fwer / n_of >= 0.80)
        and (pool4_burst_fwer / n_of >= 0.80)
        and c_of_dd4["calibrated"]
        and c_of_1s4["calibrated"]
    )
    print(f"  Null (all 14!=0): dd-XOR3 mean={c_dd4['mean_g2']}, q999={c_dd4['emp_q999']}, FWER={c_dd4['fwer']} | 1s-XOR3 mean={c_1s4['mean_g2']}, q999={c_1s4['emp_q999']}, FWER={c_1s4['fwer']}", flush=True)
    print(f"  Power (w4={w4_true:.1e}): dd-XOR3={pwr_dd4:.2f}, 1s-XOR3={pwr_1s4:.2f}, DMW-O4={pwr_dmw4:.2f} | w4_hat={mean_w4_est:.6f} (true {w4_true:.1e}), w123_eff-w4_hat={mean_w3_pure_est:.6f} (true 0.005)", flush=True)
    print(f"  Oracle-Fails: primal16_miscal={primal4_fwer/n_of:.2f} (Dual={c_of_dd4['fwer']:.2f}) | pooled_burst={pool4_burst_fwer/n_of:.2f} (Strat={c_of_1s4['fwer']:.2f}) -> PASS={passed}", flush=True)
    return {
        "passed": bool(passed), "M4": M4, "crit4": round(crit4, 3), "N": N,
        "all14_nonzero_null": {
            "dd_xor3_cal": c_dd4, "strat_1s_xor3_cal": c_1s4,
            "dmw_1s_order4_cal": c_dmw4, "pooled_1s_xor3_cal": c_pool4,
        },
        "planted_power": {
            "n_reps": n_pwr4, "w4_true": w4_true, "w3_sub_true": w3_sub_true,
            "power_dd_xor3": pwr_dd4, "power_strat_1s_xor3": pwr_1s4, "power_dmw_1s_o4": pwr_dmw4,
            "mean_w4_hat": round(mean_w4_est, 6), "mean_w123_eff_minus_w4_hat": round(mean_w3_pure_est, 6),
        },
        "order4_oracle_fails": {
            "n_reps": n_of,
            "primal16_miscal_fwer": round(primal4_fwer / n_of, 4),
            "dual_miscal_cal": c_of_dd4,
            "pooled_1s_burst_fwer": round(pool4_burst_fwer / n_of, 4),
            "strat_1s_burst_cal": c_of_1s4,
        },
    }


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20261208)
    stencil = v01.build_surface_code_stencil()

    g0 = gate_0_parity(rng)
    g1 = gate_1_miscal_and_dmw(rng, stencil, n_reps=50)
    g2 = gate_2_burst_collider_canonical(rng, stencil, n_reps=50)
    g3 = gate_3_rare_event_lrt_vs_dmw(rng, stencil, n_null=50, n_pwr=100)
    g4 = gate_4_power_dmw_and_barrier(rng, stencil, n_reps=50)
    g5 = gate_5_willow_geom_1sample_burst(rng)
    g6 = gate_6_order4_formal(rng)

    gates = {
        "gate_0_parity": g0,
        "gate_1_miscal_and_dmw": g1,
        "gate_2_burst_collider_canonical": g2,
        "gate_3_rare_event_lrt_vs_dmw": g3,
        "gate_4_power_dmw_and_barrier": g4,
        "gate_5_willow_geom_1sample_burst": g5,
        "gate_6_order4_formal": g6,
    }
    all_passed = all(g["passed"] for g in gates.values())
    elapsed = round(time.time() - t0, 2)
    out = {
        "track": "12_weft_qec",
        "version": "v0.5",
        "canonical_config": CFG,
        "all_passed": bool(all_passed),
        "elapsed_sec": elapsed,
        **gates,
    }
    RESULTS_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nALL 7 CANONICAL GATES PASSED: {all_passed} ({elapsed:.1f}s) -> {RESULTS_PATH}", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""v01_synth_weft_phys.py — Algebraic Verification, Adversarial Null Calibration,
Oracle-Fail Checks, and Small-N Power Rescue Benchmark for weft_phys.py (Track 03).

Outputs: workspaces/03_weft_repair/results/v01_synth_weft_phys.json
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from scipy.stats import chi2

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys as wp

OUT_JSON = SCRIPT_DIR.parent / "results" / "v01_synth_weft_phys.json"


def verify_algebraic_identities() -> dict:
    """Verify exact orthogonality, RC-parity, V4_diag geometry, and 64x64 Schur complement."""
    Q = wp.Q_V4
    M = wp.M_MARG
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()

    err_q_orth = float(np.max(np.abs(Q.T @ Q - np.eye(9))))
    err_qm_orth = float(np.max(np.abs(Q.T @ M)))

    # Completeness of decompositions
    P_diag = subs["V4_diag_3df"] @ subs["V4_diag_3df"].T
    P_off = subs["V4_off_6df"] @ subs["V4_off_6df"].T
    P_off_sym = subs["V4_off_sym_3df"] @ subs["V4_off_sym_3df"].T
    P_off_anti = subs["V4_off_anti_3df"] @ subs["V4_off_anti_3df"].T
    P_rc_even = subs["V4_rc_even_6df"] @ subs["V4_rc_even_6df"].T
    P_rc_odd = subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T

    err_diag_off = float(np.max(np.abs((P_diag + P_off) - np.eye(9))))
    err_off_split = float(np.max(np.abs((P_off_sym + P_off_anti) - P_off)))
    err_rc_split = float(np.max(np.abs((P_rc_even + P_rc_odd) - np.eye(9))))

    # Check exact cosine(v_id, v_wc) == -1/3 (algebraic correction to Track 03 brief line 17)
    v_id = subs["V4_id_1df"][:, 0]
    v_wc = subs["V4_wc_1df"][:, 0]
    cos_id_wc = float(v_id @ v_wc)

    # Check RC action on every biophysical table and RC-even / RC-odd basis
    rc_odd_norms = {}
    for name, mat in wp.BIOPHYS_TABLES.items():
        v = wp.project_table_to_v4(mat, normalize=True)
        odd_norm = float(np.linalg.norm(subs["V4_rc_odd_3df"].T @ v))
        rc_odd_norms[name] = odd_norm

    # Verify exact RC operator eigenvalues on B_rc_even (+1) and B_rc_odd (-1)
    # RC maps cell (a,b) -> (3-b, 3-a)
    perm_rc = np.array([(3 - b) * 4 + (3 - a) for a in range(4) for b in range(4)], dtype=np.int64)
    R_op = Q.T @ Q[perm_rc, :]  # (9, 9) representation of RC on V_2
    B_even = subs["V4_rc_even_6df"]
    B_odd = subs["V4_rc_odd_3df"]
    err_rc_even_eig = float(np.max(np.abs(R_op @ B_even - B_even)))
    err_rc_odd_eig = float(np.max(np.abs(R_op @ B_odd + B_odd)))

    # Verify exact 64x64 Schur complement for 2x2x4x4 factorial dd matches fast harmonic-weight I_dd
    rng = np.random.default_rng(20261204)
    # Generate strictly positive null 2x2x4x4 table mu_{cgab} = exp(alpha_{ab} + beta_{cab} + gamma_{gab} + delta_{cga} + eps_{cgb})
    alpha = rng.normal(0, 0.4, (4, 4))
    beta = rng.normal(0, 0.3, (2, 4, 4))
    gamma = rng.normal(0, 0.3, (2, 4, 4))
    delta = rng.normal(0, 0.3, (2, 2, 4))
    eps = rng.normal(0, 0.3, (2, 2, 4))
    mu = np.zeros((2, 2, 4, 4), dtype=np.float64)
    for c in range(2):
        for g in range(2):
            for a in range(4):
                for b in range(4):
                    mu[c, g, a, b] = 50.0 * math.exp(alpha[a, b] + beta[c, a, b] + gamma[g, a, b] + delta[c, g, a] + eps[c, g, b])

    # Build full 64 x (55 nuisance + 9 target) design matrix in log-linear coordinates
    # Target columns: indicator(c==1 & g==1) * Q_V4[ab]
    Z_target = np.zeros((64, 9), dtype=np.float64)
    Z_target[48:64, :] = Q  # c=1, g=1 is block 3 (indices 48..63)

    # Nuisance columns: span of all 3-way faces (c,a,b), (g,a,b), (c,g,a), (c,g,b)
    nuis_cols = []
    # (c, a, b): 32 cols
    for c in range(2):
        for ab in range(16):
            col = np.zeros((2, 2, 16))
            col[c, :, ab] = 1.0
            nuis_cols.append(col.reshape(64))
    # (g, a, b): 32 cols
    for g in range(2):
        for ab in range(16):
            col = np.zeros((2, 2, 16))
            col[:, g, ab] = 1.0
            nuis_cols.append(col.reshape(64))
    # (c, g, a) and (c, g, b)
    for c in range(2):
        for g in range(2):
            for k in range(7):
                col = np.zeros((2, 2, 16))
                col[c, g, :] = M[:, k]
                nuis_cols.append(col.reshape(64))
    X_raw = np.column_stack(nuis_cols)
    U_svd, s_svd, _ = np.linalg.svd(X_raw, full_matrices=False)
    rank_nuis = int(np.sum(s_svd > 1e-10))
    X_nuis = U_svd[:, :rank_nuis]  # (64, 55) orthonormal basis of nuisance space

    w64 = mu.reshape(64)
    I_tt = (Z_target.T * w64) @ Z_target
    I_tn = (Z_target.T * w64) @ X_nuis
    I_nn = (X_nuis.T * w64) @ X_nuis
    I_schur_64 = I_tt - I_tn @ np.linalg.solve(I_nn, I_tn.T)

    # Fast harmonic-weight formula used in weft_phys.py
    inv_sum = (1.0 / mu[0, 0]) + (1.0 / mu[0, 1]) + (1.0 / mu[1, 0]) + (1.0 / mu[1, 1])
    w16 = 1.0 / inv_sum
    I_fast = wp._profiled_fisher_from_cell_weights(w16)
    err_schur_dd = float(np.max(np.abs(I_schur_64 - I_fast)))

    # Verify exact conditional subspace identity: T_{B1 | B2} + T_{B2} == T_9 for non-diagonal I!
    u_rand = rng.normal(0, 1.0, 9)
    T9_rand = float(u_rand @ np.linalg.solve(I_fast, u_rand))
    T_rce_marg = wp.project_subspace_test(u_rand, I_fast, B_even)["T"]
    T_rco_cond = wp.conditional_subspace_test(u_rand, I_fast, B_odd)["T"]
    T_diag_marg = wp.project_subspace_test(u_rand, I_fast, subs["V4_diag_3df"])["T"]
    T_off_cond = wp.conditional_subspace_test(u_rand, I_fast, subs["V4_off_6df"])["T"]
    err_cond_identity = max(abs((T_rce_marg + T_rco_cond) - T9_rand), abs((T_diag_marg + T_off_cond) - T9_rand))

    out = {
        "err_Q_orthonorm": err_q_orth,
        "err_QM_orth": err_qm_orth,
        "err_diag_plus_off": err_diag_off,
        "err_off_sym_plus_anti": err_off_split,
        "err_rc_even_plus_odd": err_rc_split,
        "err_rc_even_eig": err_rc_even_eig,
        "err_rc_odd_eig": err_rc_odd_eig,
        "cos_v_id_v_wc": cos_id_wc,
        "biophys_rc_odd_max_norm": float(max(rc_odd_norms.values())),
        "biophys_rc_odd_norms": rc_odd_norms,
        "dd_nuisance_rank": rank_nuis,
        "err_dd_schur64_vs_fast": err_schur_dd,
        "err_cond_subspace_identity": err_cond_identity,
        "all_exact_lt_1e11": bool(
            max(err_q_orth, err_qm_orth, err_diag_off, err_off_split, err_rc_split,
                err_rc_even_eig, err_rc_odd_eig, max(rc_odd_norms.values()), err_schur_dd, err_cond_identity) < 1e-11
            and abs(cos_id_wc + 1.0 / 3.0) < 1e-12
            and rank_nuis == 55
        ),
    }
    return out


def _sample_tables_from_probs(rng: np.random.Generator, probs: np.ndarray, n: int) -> np.ndarray:
    p = probs.reshape(16)
    p = p / p.sum()
    return rng.multinomial(n, p).reshape(4, 4)


def run_adversarial_null_calibration(n_rep: int = 2000) -> dict:
    """Adversarial null panel with 4 heterogeneous strata, strong shared background pairwise
    coupling (CpG depletion + WC stem), and strong group-specific Order-1 main effects!
    Includes Oracle-Fail check (naive unstratified Pearson/uncentered test fails catastrophically).
    """
    rng = np.random.default_rng(2026120401)
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()

    # Build 4 strongly heterogeneous strata with strong shared pairwise coupling AND strong Order-1 shift
    # (Zero differential Order-2 interaction: theta_diff == 0!)
    S = 4
    base_bg = np.zeros((S, 4, 4))
    base_fg = np.zeros((S, 4, 4))
    n0_s = [400, 600, 300, 500]
    n1_s = [200, 500, 600, 150]  # Deliberately unbalanced stratum prevalences -> Simpson's paradox trap!

    # Shared background interaction: strong CpG depletion + WC + GC bias varying by stratum!
    for s in range(S):
        # Stratum-varying GC bias and shared pairwise coupling (so pooling strata creates fake epistasis!)
        gc_bias = [-0.7, -0.2, +0.3, +0.8][s]
        row_bg = np.array([-gc_bias, +gc_bias, +gc_bias, -gc_bias]) * 0.6
        col_bg = np.array([-gc_bias, +gc_bias, +gc_bias, -gc_bias]) * 0.6
        # Strong group-1 differential Order-1 main effect (allowed under H_0!)
        row_shift = np.array([0.4, -0.5, 0.2, -0.1]) * (0.7 + 0.2 * s)
        col_shift = np.array([-0.3, 0.4, -0.2, 0.1]) * (0.6 + 0.2 * s)
        # Strong shared pairwise coupling (e.g. CpG depletion + WC stem, IDENTICAL in group 0 & 1!)
        shared_pair = np.zeros((4, 4))
        shared_pair[1, 2] = -1.5  # strong CpG depletion
        shared_pair += (0.4 + 0.15 * s) * wp.v4_to_table(subs["V4_wc_1df"][:, 0])

        log_p0 = row_bg[:, None] + col_bg[None, :] + shared_pair
        log_p1 = (row_bg + row_shift)[:, None] + (col_bg + col_shift)[None, :] + shared_pair
        p0 = np.exp(log_p0 - log_p0.max()); p0 /= p0.sum()
        p1 = np.exp(log_p1 - log_p1.max()); p1 /= p1.sum()
        base_bg[s] = p0
        base_fg[s] = p1

    test_keys = [
        ("T9_full", subs["V4_full_9df"], 9),
        ("V4_diag_3df", subs["V4_diag_3df"], 3),
        ("V4_off_6df", subs["V4_off_6df"], 6),
        ("V4_rc_even_6df", subs["V4_rc_even_6df"], 6),
        ("V4_rc_odd_3df", subs["V4_rc_odd_3df"], 3),
        ("phys_SantaLucia_1df", phys["phys_SantaLucia_dG_1df"], 1),
        ("phys_dG_Roll_Twist_3df", phys["phys_dG_Roll_Twist_3df"], 3),
    ]
    stats_2s = {k: np.empty(n_rep) for k, _, _ in test_keys}
    stats_oracle_unstrat = np.empty(n_rep)

    for r in range(n_rep):
        t0 = [_sample_tables_from_probs(rng, base_bg[s], n0_s[s]) for s in range(S)]
        t1 = [_sample_tables_from_probs(rng, base_fg[s], n1_s[s]) for s in range(S)]
        res = wp.score_and_fisher_2sample(t0, t1)
        U, I = res["U"], res["I"]
        for k, B, _ in test_keys:
            stats_2s[k][r] = wp.project_subspace_test(U, I, B)["T"]
        # Oracle-Fail: naive unstratified pooled 2x4x4 (ignoring stratum Simpson confounding!)
        res_bad = wp.score_and_fisher_2sample([sum(t0)], [sum(t1)])
        stats_oracle_unstrat[r] = res_bad["T9_score"]

    cal_2s = {}
    for k, _, df in test_keys:
        arr = stats_2s[k]
        lam = float(np.median(arr) / chi2.ppf(0.5, df=df))
        fpr05 = float(np.mean(arr >= chi2.ppf(0.95, df=df)))
        fpr01 = float(np.mean(arr >= chi2.ppf(0.99, df=df)))
        cal_2s[k] = {"df": df, "lambda": round(lam, 4), "fpr_005": round(fpr05, 4), "fpr_001": round(fpr01, 4)}

    oracle_lam = float(np.median(stats_oracle_unstrat) / chi2.ppf(0.5, df=9))
    oracle_fpr05 = float(np.mean(stats_oracle_unstrat >= chi2.ppf(0.95, df=9)))

    # 2x2x4x4 factorial dd null calibration (strong shared foreground interaction in BOTH cond=0 and cond=1!)
    n_rep_dd = 1000
    stats_dd = {k: np.empty(n_rep_dd) for k, _, _ in test_keys}
    # Add identical foreground enrichment (+0.7 WC stem) in BOTH cond=0 and cond=1!
    shared_fg_enrich = 0.7 * wp.v4_to_table(subs["V4_wc_1df"][:, 0])
    p00 = base_bg[0].copy()
    p01 = np.exp(np.log(base_fg[0]) + shared_fg_enrich); p01 /= p01.sum()
    p10 = base_bg[2].copy()
    p11 = np.exp(np.log(base_fg[2]) + shared_fg_enrich); p11 /= p11.sum()
    for r in range(n_rep_dd):
        t00 = [_sample_tables_from_probs(rng, p00, 1500)]
        t01 = [_sample_tables_from_probs(rng, p01, 600)]
        t10 = [_sample_tables_from_probs(rng, p10, 1500)]
        t11 = [_sample_tables_from_probs(rng, p11, 600)]
        res = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
        U, I = res["U"], res["I"]
        for k, B, _ in test_keys:
            stats_dd[k][r] = wp.project_subspace_test(U, I, B)["T"]

    cal_dd = {}
    for k, _, df in test_keys:
        arr = stats_dd[k]
        lam = float(np.median(arr) / chi2.ppf(0.5, df=df))
        fpr05 = float(np.mean(arr >= chi2.ppf(0.95, df=df)))
        cal_dd[k] = {"df": df, "lambda": round(lam, 4), "fpr_005": round(fpr05, 4)}

    # Kirchhoff multi-step adjacent-window null calibration (7 overlapping steps +1..+8, strong Markov chain!)
    n_rep_k = 2000
    T_k_joint = np.empty(n_rep_k)
    T_k_pool = np.empty(n_rep_k)
    T_k_oracle_naive_sum = np.empty(n_rep_k)
    # Strong first-order Markov transition matrix (dinucleotide correlation across adjacent steps!)
    T_mat = np.array([
        [0.35, 0.15, 0.25, 0.25],
        [0.30, 0.30, 0.05, 0.35],  # CpG depleted!
        [0.25, 0.25, 0.30, 0.20],
        [0.20, 0.25, 0.30, 0.25],
    ], dtype=np.float64)
    cdf_T = np.cumsum(T_mat, axis=1)
    # Strong Order-1 group-1 bias across the 8 positions
    beta1 = np.array([
        [0.3, -0.3, 0.1, -0.1],
        [-0.2, 0.4, -0.1, -0.1],
        [0.1, -0.1, 0.3, -0.3],
        [-0.3, 0.2, 0.2, -0.1],
        [0.2, -0.2, -0.2, 0.2],
        [-0.1, 0.3, -0.3, 0.1],
        [0.2, 0.1, -0.2, -0.1],
        [-0.2, -0.1, 0.1, 0.2],
    ], dtype=np.float64)
    steps = [(i, i + 1) for i in range(7)]
    b_dg = wp.project_table_to_v4(wp.SANTALUCIA_DG37, normalize=True)

    N_k = 2000
    for r in range(n_rep_k):
        seqs = np.empty((N_k, 8), dtype=np.uint8)
        seqs[:, 0] = rng.integers(0, 4, size=N_k, dtype=np.uint8)
        for p in range(1, 8):
            u = rng.random(N_k)
            c = cdf_T[seqs[:, p - 1]]
            seqs[:, p] = (u[:, None] > c).sum(axis=1).astype(np.uint8)
        # Generate group strictly from Order-1 logistic model (ZERO Order-2 epistasis!)
        eta = np.zeros(N_k)
        for p in range(8):
            eta += beta1[p, seqs[:, p]]
        prob_g = 1.0 / (1.0 + np.exp(-eta))
        grp = (rng.random(N_k) < prob_g).astype(np.int8)
        strata = np.zeros(N_k, dtype=np.int8)

        kres = wp.kirchhoff_multistep_test(seqs, grp, strata, steps, template_4x4=wp.SANTALUCIA_DG37)
        T_k_joint[r] = kres["T_joint"]
        T_k_pool[r] = kres["T_pooled_1df"]

        # Oracle-fail: naive pooled SantaLucia sum WITHOUT removing Order-1 effects!
        cell_scores = wp.Q_V4 @ b_dg
        raw_sum = np.zeros(N_k)
        for i, j in steps:
            raw_sum += cell_scores[seqs[:, i].astype(np.int64) * 4 + seqs[:, j].astype(np.int64)]
        # Two-sample Z^2 ignoring Order-1 confounding
        x1 = raw_sum[grp == 1]
        x0 = raw_sum[grp == 0]
        se2 = np.var(x1, ddof=1) / len(x1) + np.var(x0, ddof=1) / len(x0)
        T_k_oracle_naive_sum[r] = (np.mean(x1) - np.mean(x0)) ** 2 / se2

    cal_kirchhoff = {
        "n_rep": n_rep_k,
        "joint_7df": {
            "lambda": round(float(np.median(T_k_joint) / chi2.ppf(0.5, df=7)), 4),
            "fpr_005": round(float(np.mean(T_k_joint >= chi2.ppf(0.95, df=7))), 4),
        },
        "pooled_1df": {
            "lambda": round(float(np.median(T_k_pool) / chi2.ppf(0.5, df=1)), 4),
            "fpr_005": round(float(np.mean(T_k_pool >= chi2.ppf(0.95, df=1))), 4),
        },
        "oracle_fail_naive_no_order1_orth_1df": {
            "lambda": round(float(np.median(T_k_oracle_naive_sum) / chi2.ppf(0.5, df=1)), 4),
            "fpr_005": round(float(np.mean(T_k_oracle_naive_sum >= chi2.ppf(0.95, df=1))), 4),
        },
    }

    return {
        "n_rep_2sample": n_rep,
        "two_sample_stratified": cal_2s,
        "oracle_fail_unstratified_2sample": {
            "lambda": round(oracle_lam, 4),
            "fpr_005": round(oracle_fpr05, 4),
        },
        "factorial_dd": cal_dd,
        "kirchhoff_multistep_7steps": cal_kirchhoff,
    }


def run_small_n_power_rescue(n_rep: int = 800) -> dict:
    """Measure exact small-N power rescue of 1-df / 3-df low-df subspace projection vs 9-df WEFT.
    Planted effect: ||theta||_2 = 0.55 (comparable to SBS2 vs SBS13 (+2,+3) where TT ~ -0.35, GT ~ +0.27).
    Compare:
      - 9-df full scan FWER (378 pairs, alpha = 0.05/378)
      - 9-df targeted +2..+8 FWER (21 pairs, alpha = 0.05/21)
      - 3-df biophysical / V4 subspace full scan (alpha = 0.05/378)
      - 1-df biophysical full scan (alpha = 0.05/378)
      - 1-df frozen PCAWG transfer vector on targeted +2..+8 (21 pairs, alpha = 0.05/21)
      - 1-df frozen PCAWG transfer vector on single pre-registered (+2,+3) (alpha = 0.05, 1-sided)
    """
    rng = np.random.default_rng(2026120402)
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()

    # Plant a realistic signal: 85% aligned with SantaLucia_dG + 15% orthogonal noise (so template isn't 100% oracle!)
    b_phys = phys["phys_SantaLucia_dG_1df"][:, 0]
    b_orth = subs["V4_rc_odd_3df"][:, 0]
    amp = 0.55  # max cell ~ +/- 0.25..0.32 log-OR
    theta_true = amp * (math.sqrt(0.85) * b_phys + math.sqrt(0.15) * b_orth)
    theta_mat = wp.v4_to_table(theta_true)

    # Background non-uniform table (realistic human DNA composition)
    log_p0 = np.zeros((4, 4))
    log_p0[1, 2] = -1.2  # CpG depletion
    p0 = np.exp(log_p0); p0 /= p0.sum()
    p1 = np.exp(log_p0 + theta_mat); p1 /= p1.sum()

    # Thresholds
    thr_9_378 = float(chi2.ppf(1.0 - 0.05 / 378.0, df=9))
    thr_9_21 = float(chi2.ppf(1.0 - 0.05 / 21.0, df=9))
    thr_3_378 = float(chi2.ppf(1.0 - 0.05 / 378.0, df=3))
    thr_1_378 = float(chi2.ppf(1.0 - 0.05 / 378.0, df=1))
    thr_1_21 = float(chi2.ppf(1.0 - 0.05 / 21.0, df=1))
    thr_1_single_1sided = 1.6448536269514722  # norm.ppf(0.95)

    # Frozen template with realistic estimation noise (exact cosine = 0.92 with true theta)
    u_true = theta_true / np.linalg.norm(theta_true)
    # Deterministic orthogonal noise direction in V_2
    raw_noise = subs["V4_rc_odd_3df"][:, 1].copy()
    raw_noise -= float(np.dot(raw_noise, u_true)) * u_true
    u_noise = raw_noise / np.linalg.norm(raw_noise)
    cos_target = 0.92
    b_frozen = cos_target * u_true + math.sqrt(1.0 - cos_target ** 2) * u_noise
    b_frozen /= np.linalg.norm(b_frozen)

    n_grid = [400, 800, 1200, 1600, 2400, 3600, 5000, 8000]
    curve = []
    for n_tot in n_grid:
        n0 = n_tot // 2
        n1 = n_tot - n0
        c_9_378 = c_9_21 = c_3_378 = c_1_378 = c_1_21 = c_1_single = 0
        for _ in range(n_rep):
            t0 = _sample_tables_from_probs(rng, p0, n0)
            t1 = _sample_tables_from_probs(rng, p1, n1)
            res = wp.score_and_fisher_2sample([t0], [t1])
            U, I = res["U"], res["I"]
            T9 = res["T9_score"]
            T3 = wp.project_subspace_test(U, I, phys["phys_dG_Roll_Twist_3df"])["T"]
            T1_phys = wp.project_subspace_test(U, I, phys["phys_SantaLucia_dG_1df"])["T"]
            r_frozen = wp.project_subspace_test(U, I, b_frozen[:, None])
            c_9_378 += int(T9 >= thr_9_378)
            c_9_21 += int(T9 >= thr_9_21)
            c_3_378 += int(T3 >= thr_3_378)
            c_1_378 += int(T1_phys >= thr_1_378)
            c_1_21 += int(r_frozen["T"] >= thr_1_21)
            c_1_single += int(r_frozen["Z"] >= thr_1_single_1sided)
        curve.append({
            "N_total": n_tot,
            "pow_9df_378pairs": round(c_9_378 / n_rep, 4),
            "pow_9df_21pairs": round(c_9_21 / n_rep, 4),
            "pow_3df_phys_378pairs": round(c_3_378 / n_rep, 4),
            "pow_1df_phys_378pairs": round(c_1_378 / n_rep, 4),
            "pow_1df_frozen_21pairs": round(c_1_21 / n_rep, 4),
            "pow_1df_frozen_single_1sided": round(c_1_single / n_rep, 4),
        })

    # Analytical N_80% rescue ratios using non-central chi^2 NCP = N * (theta^T I_unit theta)
    # Under equal-size groups with unit N=1:
    I_unit = wp._profiled_fisher_from_cell_weights(0.5 * (p0 * p1) / (p0 + p1))  # per total sample!
    # Wait: if n0 = N/2, n1 = N/2, mu0 = N/2 p0, mu1 = N/2 p1 => w = (N/2) p0 p1 / (p0+p1)
    ncp_9_per_N = float(theta_true @ I_unit @ theta_true)
    # 1-df frozen projection NCP per N:
    ncp_1_frozen_per_N = float((b_frozen @ I_unit @ theta_true) ** 2 / (b_frozen @ I_unit @ b_frozen))
    ncp_1_phys_per_N = float((b_phys @ I_unit @ theta_true) ** 2 / (b_phys @ I_unit @ b_phys))

    from scipy.stats import ncx2
    def solve_ncp80(df: int, thr: float) -> float:
        lo, hi = 0.0, 200.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if ncx2.sf(thr, df=df, nc=mid) >= 0.80:
                hi = mid
            else:
                lo = mid
        return hi

    ncp80_9_378 = solve_ncp80(9, thr_9_378)
    ncp80_1_378 = solve_ncp80(1, thr_1_378)
    ncp80_1_21 = solve_ncp80(1, thr_1_21)
    ncp80_1_single_2s = solve_ncp80(1, float(chi2.ppf(0.95, df=1)))
    ncp80_1_single = (1.6448536269514722 + 0.8416212335729143) ** 2  # (z_0.95 + z_0.80)^2

    N80_9_378 = ncp80_9_378 / ncp_9_per_N
    N80_1_phys_378 = ncp80_1_378 / ncp_1_phys_per_N
    N80_1_frozen_378 = ncp80_1_378 / ncp_1_frozen_per_N
    N80_1_frozen_21 = ncp80_1_21 / ncp_1_frozen_per_N
    N80_1_single_2s = ncp80_1_single_2s / ncp_1_frozen_per_N
    N80_1_single = ncp80_1_single / ncp_1_frozen_per_N

    f_df_9_to_1 = N80_9_378 / N80_1_frozen_378
    f_mult_378_to_1 = N80_1_frozen_378 / N80_1_single_2s
    f_onesided = N80_1_single_2s / N80_1_single

    return {
        "planted_theta_norm": amp,
        "max_abs_cell_logOR": round(float(np.max(np.abs(theta_mat))), 4),
        "thresholds": {
            "chi2_9_378": round(thr_9_378, 3),
            "chi2_9_21": round(thr_9_21, 3),
            "chi2_3_378": round(thr_3_378, 3),
            "chi2_1_378": round(thr_1_378, 3),
            "chi2_1_21": round(thr_1_21, 3),
        },
        "analytical_N80": {
            "N80_9df_378pairs": round(N80_9_378, 1),
            "N80_1df_phys_378pairs": round(N80_1_phys_378, 1),
            "N80_1df_frozen_378pairs": round(N80_1_frozen_378, 1),
            "N80_1df_frozen_21pairs": round(N80_1_frozen_21, 1),
            "N80_1df_frozen_single_2sided": round(N80_1_single_2s, 1),
            "N80_1df_frozen_single_1sided": round(N80_1_single, 1),
            "rescue_ratio_1df_phys_378_vs_9df_378": round(N80_9_378 / N80_1_phys_378, 2),
            "rescue_ratio_1df_frozen_378_vs_9df_378": round(f_df_9_to_1, 2),
            "rescue_ratio_1df_frozen_21_vs_9df_378": round(N80_9_378 / N80_1_frozen_21, 2),
            "rescue_ratio_1df_single_vs_9df_378": round(N80_9_378 / N80_1_single, 2),
            "exact_factorization_single_vs_378": {
                "pure_df_9_to_1_at_378_cos092": round(f_df_9_to_1, 4),
                "multiplicity_378_to_1_at_1df_2sided": round(f_mult_378_to_1, 4),
                "onesided_2tail_to_1tail": round(f_onesided, 4),
                "product": round(f_df_9_to_1 * f_mult_378_to_1 * f_onesided, 4),
            },
        },
        "empirical_power_curve": curve,
    }


def main() -> None:
    t0 = time.time()
    print("=== [1/3] Verifying exact algebraic identities & 64x64 dd Schur complement ===", flush=True)
    alg = verify_algebraic_identities()
    print(json.dumps(alg, indent=2), flush=True)
    assert alg["all_exact_lt_1e11"], "Algebraic identity verification failed!"

    print("\n=== [2/3] Running adversarial stratified null calibration + Oracle-Fail ===", flush=True)
    nulls = run_adversarial_null_calibration(n_rep=2000)
    print(json.dumps(nulls, indent=2), flush=True)

    print("\n=== [3/3] Running small-N power rescue benchmark ===", flush=True)
    pwr = run_small_n_power_rescue(n_rep=800)
    print("Analytical N_80% & rescue ratios:", json.dumps(pwr["analytical_N80"], indent=2), flush=True)
    print("Empirical power curve:", flush=True)
    for row in pwr["empirical_power_curve"]:
        print(f"  N={row['N_total']:5d} | 9df@378={row['pow_9df_378pairs']:.3f} | 3df_phys@378={row['pow_3df_phys_378pairs']:.3f} | 1df_phys@378={row['pow_1df_phys_378pairs']:.3f} | 1df_froz@21={row['pow_1df_frozen_21pairs']:.3f} | 1df_1s={row['pow_1df_frozen_single_1sided']:.3f}", flush=True)

    out = {
        "runtime_sec": round(time.time() - t0, 2),
        "algebraic_verification": alg,
        "adversarial_null_calibration": nulls,
        "small_n_power_rescue": pwr,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

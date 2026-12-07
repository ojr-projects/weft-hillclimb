#!/usr/bin/env python3
"""WEFT-PepBind (Track 16) v0.1 — 7-Panel Adversarial Synthetic Oracle Gate.

Tests all pre-registered and Pre-Exec Evaluation nulls & power targets on L=9 peptides
(36 pairs) with realistic paralog/homology clusters:

  Panel 1: Single-Arm `M_mix2` Sub-Motif Mixture + Paralog Clusters Null
    - Oracle-fail 1a: Naive additive K=1 (`M_add`) explodes (FWER >= 0.90)
    - Oracle-fail 1b: `M_mix2` with unclustered peptide bootstrap explodes (FWER >= 0.35)
    - Method: `M_mix2` exact M-estimation efficient-score + cluster wild bootstrap holds
      FWER <= 0.05 and cluster-CV dLL(M_mix2 - M_add) >> 0.

  Panel 2: Two-Arm Variable-Weight Sub-Motif Mixture `dd` Null (`M_mix2_varPi`, Delta-pi mirage)
    - Identical 2 additive sub-motifs in both arms, mixing weight shifts pi1=0.25 -> pi0=0.70.
    - Oracle-fail 2a: 1D-only logistic `dd` (K=1) explodes (FWER >= 0.90).
    - Oracle-fail 2b: `M_mix2_varPi` with unclustered bootstrap explodes.
    - Method: `M_mix2_varPi` joint EM efficient-score `dd` + cluster boot holds FWER <= 0.05.

  Panel 3: `BA` Berkson Pre-Selection Collider Null (Diagnostic Proof for EL-vs-BA Demotion)
    - Canonical HLA-A*02-like 1D additive DeltaG(X) (P2 in {L,M,I}, P9 in {V,L,I}).
    - `EL` sampled log-linearly proportional to exp(DeltaG); `BA` pre-selected from top 3%
      additive PWM score (q97), mimicking historical IEDB peptide screening.
    - Oracle-fail: Raw `EL vs BA` `dd` explodes on anchor pair (P2, P9).
    - Contrast: Unbiased continuous `BA` Monotone-SIM holds FWER <= 0.05.

  Panel 4: MS Global-Charge / GRAVY / Cysteine Flyability Dropout Null
    - Arm 1 (`EL`) drops peptides via Cys presence, Q_net^2, and GRAVY^2 flyability bias.
    - Oracle-fail: Unadjusted `M_mix2_varPi` `dd` explodes (FWER >= 0.85).
    - Method: Cys-masked + smooth global (Q_net, GRAVY) polynomial inside
      `scan_two_arm_dd_mixk(..., control_ms_comp=True)` restores FWER <= 0.05.

  Panel 5: Continuous Sigmoid Saturation + 30% Hard Floor + Paralog Clusters Null
    - Oracle-fail 5a: Linear 1D OLS explodes (FWER >= 0.95).
    - Oracle-fail 5b: Monotone-SIM + unclustered bootstrap inflates FWER.
    - Method: Cluster-CV Monotone-SIM + Neyman-orthogonal + cluster boot holds FWER <= 0.05.

  Panel 6: Planted Smooth Biophysical + Lock-and-Key Power & Gate-4 Head-to-Head
    - Panel 6a: Single-Arm `M_mix2` + paralogs with planted smooth `(P3, P5)` charge/steric
      compensation AND sparse `(P4=N, P6=T)` lock-and-key contact.
    - Panel 6b: Continuous Sigmoid + 30% floor + paralogs with planted smooth `(P3, P5)`
      and lock-and-key `(P4=N, P6=T)`.
    - Compares `VHSE-only`, `B^perp SKAT-only`, `Unified (VHSE + SKAT)`, and `361-df cell score`.

  Panel 7: Planted Causal `dd` Power (`M_mix2_varPi` + Paralog Clusters, Delta-pi = 0.25 -> 0.70)
    - Shifted sub-motif mixture + planted Arm-1 smooth `(P3, P8)` electrostatic/steric `dd`
      AND planted Arm-1 `(P4=N, P6=T)` lock-and-key `dd`.

Writes:
  workspaces/tier2_lab/16_weft_pepbind/results/v01_pepbind_gate.json
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import Dict, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from scipy.special import expit

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from pepbind_core import (  # noqa: E402
    AA_CHARGE,
    AA_HYDRO,
    AA_TO_IDX,
    AA_VOL,
    IDX_C,
    eval_mixk_cluster_cv,
    fit_joint_mixk_varpi_em,
    fit_mix_k_em,
    fit_oof_continuous_sim,
    get_run_metadata,
    rate_with_ci,
    scan_continuous_sim,
    scan_separate_arm_diff_oracle,
    scan_single_arm_mixk,
    scan_two_arm_dd_mixk,
)

RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

IDX_N = AA_TO_IDX["N"]
IDX_T = AA_TO_IDX["T"]
IDX_D = AA_TO_IDX["D"]
IDX_E = AA_TO_IDX["E"]
IDX_K = AA_TO_IDX["K"]
IDX_R = AA_TO_IDX["R"]
IDX_L = AA_TO_IDX["L"]
IDX_M = AA_TO_IDX["M"]
IDX_V = AA_TO_IDX["V"]
IDX_I = AA_TO_IDX["I"]
IDX_Y = AA_TO_IDX["Y"]
IDX_F = AA_TO_IDX["F"]
IDX_P = AA_TO_IDX["P"]
IDX_S = AA_TO_IDX["S"]
IDX_Q = AA_TO_IDX["Q"]


# =============================================================================
# 1. Realistic 2-Component pMHC-I Sub-Motif Generator + Paralog Clustering
# =============================================================================

def build_two_submotif_pwms(rng: np.random.Generator) -> np.ndarray:
    """Build two realistic 9-mer additive HLA sub-motif PWMs (2 x 9 x 20)."""
    pwms = np.ones((2, 9, 20), dtype=np.float64) * 0.04
    for l in range(9):
        pwms[0, l] *= rng.uniform(0.7, 1.4, size=20)
        pwms[1, l] *= rng.uniform(0.7, 1.4, size=20)

    pwms[0, 1] = 0.008
    for a, w in ((IDX_L, 0.42), (IDX_M, 0.25), (IDX_I, 0.18), (IDX_V, 0.06)):
        pwms[0, 1, a] = w
    pwms[0, 8] = 0.008
    for a, w in ((IDX_V, 0.42), (IDX_L, 0.30), (IDX_I, 0.14)):
        pwms[0, 8, a] = w
    pwms[0, 3, IDX_D] += 0.16
    pwms[0, 3, IDX_E] += 0.16
    pwms[0, 5, IDX_K] += 0.12

    pwms[1, 1] = 0.008
    for a, w in ((IDX_R, 0.40), (IDX_K, 0.26), (IDX_P, 0.18)):
        pwms[1, 1, a] = w
    pwms[1, 8] = 0.008
    for a, w in ((IDX_Y, 0.46), (IDX_F, 0.32), (IDX_L, 0.06)):
        pwms[1, 8, a] = w
    pwms[1, 3, IDX_S] += 0.14
    pwms[1, 3, IDX_Q] += 0.14
    pwms[1, 5, IDX_L] += 0.16

    # Ensure sufficient N at P4 (idx 3) and T at P6 (idx 5) for lock-and-key power tests
    pwms[0, 3, IDX_N] += 0.15
    pwms[1, 3, IDX_N] += 0.15
    pwms[0, 5, IDX_T] += 0.15
    pwms[1, 5, IDX_T] += 0.15

    for l_ch in (2, 4, 7):
        for m in (0, 1):
            for a in (IDX_D, IDX_E, IDX_K, IDX_R):
                pwms[m, l_ch, a] += 0.05

    pwms /= pwms.sum(axis=2, keepdims=True)
    return pwms


def _sample_from_pwms_and_tilt(
    rng: np.random.Generator,
    n_target: int,
    pwms: np.ndarray,
    pi: np.ndarray,
    tilt_fn=None,
    tilt_max: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """Sample n_target peptides from M_mix2 (optionally tilted via rejection sampling)."""
    L = pwms.shape[1]
    out_X = []
    out_comp = []
    batch = max(n_target * 2, 4000)
    collected = 0
    while collected < n_target:
        comp = rng.choice(len(pi), size=batch, p=pi)
        Xb = np.empty((batch, L), dtype=np.int32)
        for m in range(len(pi)):
            idx_m = np.flatnonzero(comp == m)
            if len(idx_m) == 0:
                continue
            for l in range(L):
                Xb[idx_m, l] = rng.choice(20, size=len(idx_m), p=pwms[m, l])
        if tilt_fn is not None:
            log_w = tilt_fn(Xb)
            p_acc = np.exp(np.minimum(log_w - tilt_max, 0.0))
            keep = rng.random(batch) < p_acc
            Xb = Xb[keep]
            comp = comp[keep]
        out_X.append(Xb)
        out_comp.append(comp)
        collected += len(Xb)
    return np.vstack(out_X)[:n_target], np.concatenate(out_comp)[:n_target]


def expand_paralog_clusters(
    rng: np.random.Generator,
    X_founders: np.ndarray,
    pwms: np.ndarray,
    comp_founders: np.ndarray,
    mean_cluster_size: float = 4.5,
) -> Tuple[np.ndarray, np.ndarray]:
    """Expand founder peptides into paralog/gene-family clusters (sizes 1..10, 1-2 muts/daughter)."""
    C = len(X_founders)
    L = X_founders.shape[1]
    sizes = np.where(
        rng.random(C) < 0.25,
        1,
        rng.integers(2, int(round(2 * mean_cluster_size)), size=C),
    )
    X_list = []
    cid_list = []
    for c in range(C):
        sz = int(sizes[c])
        block = np.tile(X_founders[c][None, :], (sz, 1))
        m_c = int(comp_founders[c])
        for r in range(1, sz):
            n_mut = 1 if rng.random() < 0.65 else 2
            pos_mut = rng.choice(L, size=n_mut, replace=False)
            for p in pos_mut:
                block[r, p] = rng.choice(20, p=pwms[m_c, p])
        X_list.append(block)
        cid_list.append(np.full(sz, c, dtype=np.int32))
    return np.vstack(X_list), np.concatenate(cid_list)


def sample_clustered_mix2(
    rng: np.random.Generator,
    n_clusters: int,
    pwms: np.ndarray,
    pi: np.ndarray,
    mean_cluster_size: float = 4.5,
    tilt_fn=None,
    tilt_max: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """Generate paralog-clustered peptides from M_mix2 (+ optional interaction tilt)."""
    X_f, comp_f = _sample_from_pwms_and_tilt(
        rng, n_clusters, pwms, pi, tilt_fn=tilt_fn, tilt_max=tilt_max
    )
    return expand_paralog_clusters(rng, X_f, pwms, comp_f, mean_cluster_size=mean_cluster_size)


# =============================================================================
# 2. Panel Runners
# =============================================================================

def run_panel1_single_arm_mix2_null(n_reps: int, n_boot: int) -> Dict:
    """Panel 1: Single-arm M_mix2 sub-motif mixture + paralog clusters Null."""
    t0 = time.time()
    cnts = {"oracle_K1_add": 0, "oracle_unclustered": 0, "mix2_harm": 0, "mix2_skat": 0, "mix2_unif": 0}
    dll_mix2_vs_add = []
    n_peps = []

    for r in range(n_reps):
        rng = np.random.default_rng(10000 + r)
        pwms = build_two_submotif_pwms(rng)
        pi = np.array([0.45, 0.55], dtype=np.float64)
        X, cid = sample_clustered_mix2(rng, n_clusters=1100, pwms=pwms, pi=pi, mean_cluster_size=4.5)
        n_peps.append(len(X))

        if r < 3:
            cv = eval_mixk_cluster_cv(X, cluster_ids=cid, n_folds=5, seed=10000 + r)
            dll_mix2_vs_add.append(cv["dLL_mix2_vs_add"])

        mod_k2 = fit_mix_k_em(X, K=2, n_starts=3, seed=10000 + r)
        r_k1 = scan_single_arm_mixk(X, K=1, cluster_ids=cid, cluster_boot=True, n_boot=n_boot, seed=10000 + r)
        r_unc = scan_single_arm_mixk(X, K=2, cluster_ids=cid, cluster_boot=False, n_boot=n_boot, seed=10000 + r, model_precomputed=mod_k2)
        r_good = scan_single_arm_mixk(X, K=2, cluster_ids=cid, cluster_boot=True, n_boot=n_boot, seed=10000 + r, model_precomputed=mod_k2)

        if r_k1["min_p_unif"] <= 0.05: cnts["oracle_K1_add"] += 1
        if r_unc["min_p_unif"] <= 0.05: cnts["oracle_unclustered"] += 1
        if r_good["min_p_harm"] <= 0.05: cnts["mix2_harm"] += 1
        if r_good["min_p_skat"] <= 0.05: cnts["mix2_skat"] += 1
        if r_good["min_p_unif"] <= 0.05: cnts["mix2_unif"] += 1

    res = {
        "panel": "Panel 1: Single-Arm M_mix2 + Paralog Clusters Null",
        "n_reps": n_reps,
        "mean_N_peptides": round(float(np.mean(n_peps)), 1),
        "mean_cv_dLL_mix2_vs_add_first3": round(float(np.mean(dll_mix2_vs_add)), 1),
        "elapsed_sec": round(time.time() - t0, 2),
        "rates": {k: v / n_reps for k, v in cnts.items()},
        "rates_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnts.items()},
    }
    rt = res["rates"]
    print(f"=== Panel 1 (M_mix2 + Paralogs Null, N~{res['mean_N_peptides']:.0f}, {n_reps} reps, {res['elapsed_sec']:.1f}s) ===", flush=True)
    print(f"  Oracle K=1 (M_add): {rt['oracle_K1_add']:.3f} | Oracle Unclustered: {rt['oracle_unclustered']:.3f}", flush=True)
    print(f"  WEFT M_mix2+Clust:  harm={rt['mix2_harm']:.3f}, skat={rt['mix2_skat']:.3f}, unif={rt['mix2_unif']:.3f} {res['rates_ci95']['mix2_unif']['ci95']} | CV dLL={res['mean_cv_dLL_mix2_vs_add_first3']:.1f}", flush=True)
    return res


def run_panel2_varpi_dd_null(n_reps: int, n_boot: int) -> Dict:
    """Panel 2: Two-Arm Variable-Weight Mixture `dd` Null (Delta-pi: 0.10 -> 0.50)."""
    t0 = time.time()
    cnts = {"oracle_sep_arm_diff": 0, "oracle_unclustered": 0, "varpi_harm": 0, "varpi_skat": 0, "varpi_unif": 0}

    for r in range(n_reps):
        rng = np.random.default_rng(20000 + r)
        pwms = build_two_submotif_pwms(rng)
        X1, cid1 = sample_clustered_mix2(rng, n_clusters=650, pwms=pwms, pi=np.array([0.10, 0.90]), mean_cluster_size=4.0)
        X0, cid0 = sample_clustered_mix2(rng, n_clusters=650, pwms=pwms, pi=np.array([0.50, 0.50]), mean_cluster_size=4.0)
        X = np.vstack([X1, X0])
        y = np.concatenate([np.ones(len(X1), dtype=np.int32), np.zeros(len(X0), dtype=np.int32)])
        cid = np.concatenate([cid1, cid0 + int(cid1.max()) + 1])

        mod_k2 = fit_joint_mixk_varpi_em(X, y, K=2, n_starts=3, seed=20000 + r)
        r_sep = scan_separate_arm_diff_oracle(X, y, cluster_ids=cid, n_boot=n_boot, seed=20000 + r)
        r_unc = scan_two_arm_dd_mixk(X, y, K=2, cluster_ids=cid, cluster_boot=False, n_boot=n_boot, seed=20000 + r, model_precomputed=mod_k2)
        r_good = scan_two_arm_dd_mixk(X, y, K=2, cluster_ids=cid, cluster_boot=True, n_boot=n_boot, seed=20000 + r, model_precomputed=mod_k2)

        if r_sep["min_p_fwer"] <= 0.05: cnts["oracle_sep_arm_diff"] += 1
        if r_unc["min_p_unif"] <= 0.05: cnts["oracle_unclustered"] += 1
        if r_good["min_p_harm"] <= 0.05: cnts["varpi_harm"] += 1
        if r_good["min_p_skat"] <= 0.05: cnts["varpi_skat"] += 1
        if r_good["min_p_unif"] <= 0.05: cnts["varpi_unif"] += 1

    res = {
        "panel": "Panel 2: Two-Arm M_mix2_varPi (Delta-pi 0.10->0.50) dd Null",
        "n_reps": n_reps,
        "elapsed_sec": round(time.time() - t0, 2),
        "rates": {k: v / n_reps for k, v in cnts.items()},
        "rates_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnts.items()},
    }
    rt = res["rates"]
    print(f"=== Panel 2 (M_mix2_varPi Delta-pi dd Null, {n_reps} reps, {res['elapsed_sec']:.1f}s) ===", flush=True)
    print(f"  Oracle Sep-Arm Diff: {rt['oracle_sep_arm_diff']:.3f} | Oracle Unclustered: {rt['oracle_unclustered']:.3f}", flush=True)
    print(f"  WEFT M_mix2_varPi:   harm={rt['varpi_harm']:.3f}, skat={rt['varpi_skat']:.3f}, unif={rt['varpi_unif']:.3f} {res['rates_ci95']['varpi_unif']['ci95']}", flush=True)
    return res


def run_panel3_berkson_ba_collider(n_reps: int, n_boot: int) -> Dict:
    """Panel 3: BA Berkson Pre-Selection Collider Null (HLA-A*02 q97 top-3% pre-selection)."""
    t0 = time.time()
    cnts = {"raw_el_vs_ba_dd": 0, "raw_el_vs_ba_p2p9_hit": 0, "ba_sim_harm": 0, "ba_sim_skat": 0, "ba_sim_unif": 0}

    for r in range(n_reps):
        rng = np.random.default_rng(30000 + r)
        eff = rng.normal(0.0, 0.35, size=(9, 20))
        eff[1] = rng.normal(-0.5, 0.3, size=20)
        eff[1, IDX_L] = 3.2
        eff[1, IDX_M] = 2.6
        eff[1, IDX_I] = 1.6
        eff[8] = rng.normal(-0.5, 0.3, size=20)
        eff[8, IDX_V] = 3.2
        eff[8, IDX_L] = 2.6
        eff[8, IDX_I] = 1.6
        eff -= eff.mean(axis=1, keepdims=True)

        pool = rng.integers(0, 20, size=(140000, 9), dtype=np.int32)
        dg = np.zeros(len(pool), dtype=np.float64)
        for l in range(9):
            dg += eff[l, pool[:, l]]

        w_el = np.exp(np.clip(0.9 * (dg - dg.mean()), -10.0, 8.0))
        w_el /= w_el.sum()
        X_el = pool[rng.choice(len(pool), size=2500, replace=False, p=w_el)]

        q97 = float(np.quantile(dg, 0.97))
        idx_ba = rng.choice(np.flatnonzero(dg >= q97), size=2500, replace=False)
        X_ba = pool[idx_ba]
        dg_ba = dg[idx_ba]
        y_ba = expit(3.5 * ((dg_ba - dg_ba.mean()) / (dg_ba.std() + 1e-8))) + rng.normal(0.0, 0.06, size=2500)
        y_ba = np.maximum(y_ba, float(np.quantile(y_ba, 0.25)))

        X_comb = np.vstack([X_el, X_ba])
        y_comb = np.concatenate([np.ones(2500, dtype=np.int32), np.zeros(2500, dtype=np.int32)])
        r_dd = scan_two_arm_dd_mixk(X_comb, y_comb, K=1, cluster_boot=False, n_boot=n_boot, min_cell_clusters=15, seed=30000 + r)
        if r_dd["min_p_unif"] <= 0.05:
            cnts["raw_el_vs_ba_dd"] += 1
        if r_dd["p_unif"][r_dd["pairs"].index((1, 8))] <= 0.05:
            cnts["raw_el_vs_ba_p2p9_hit"] += 1

        r_sim = scan_continuous_sim(X_ba, y_ba, stratified_sim=True, cluster_boot=False, n_boot=n_boot, min_cell_clusters=15, seed=30000 + r)
        if r_sim["min_p_harm"] <= 0.05: cnts["ba_sim_harm"] += 1
        if r_sim["min_p_skat"] <= 0.05: cnts["ba_sim_skat"] += 1
        if r_sim["min_p_unif"] <= 0.05: cnts["ba_sim_unif"] += 1

    res = {
        "panel": "Panel 3: BA Berkson Pre-Selection Collider Null",
        "n_reps": n_reps,
        "elapsed_sec": round(time.time() - t0, 2),
        "rates": {k: v / n_reps for k, v in cnts.items()},
        "rates_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnts.items()},
    }
    rt = res["rates"]
    print(f"=== Panel 3 (BA Berkson Collider Null, {n_reps} reps, {res['elapsed_sec']:.1f}s) ===", flush=True)
    print(f"  Oracle Raw EL-vs-BA dd: {rt['raw_el_vs_ba_dd']:.3f} (P2-P9 anchor collider={rt['raw_el_vs_ba_p2p9_hit']:.3f})", flush=True)
    print(f"  Continuous BA SIM:      harm={rt['ba_sim_harm']:.3f}, skat={rt['ba_sim_skat']:.3f}, unif={rt['ba_sim_unif']:.3f} {res['rates_ci95']['ba_sim_unif']['ci95']}", flush=True)
    return res


def run_panel4_ms_flyability_null(n_reps: int, n_boot: int) -> Dict:
    """Panel 4: LC-MS/MS Global Charge / GRAVY / Cysteine Flyability Dropout Null."""
    t0 = time.time()
    cnts = {"oracle_unadjusted_dd": 0, "ms_ctrl_harm": 0, "ms_ctrl_skat": 0, "ms_ctrl_unif": 0}

    for r in range(n_reps):
        rng = np.random.default_rng(40000 + r)
        pwms = build_two_submotif_pwms(rng)
        pwms[:, :, IDX_C] += 0.03
        pwms /= pwms.sum(axis=2, keepdims=True)
        pi = np.array([0.45, 0.55], dtype=np.float64)

        X0, cid0 = sample_clustered_mix2(rng, n_clusters=700, pwms=pwms, pi=pi, mean_cluster_size=4.0)
        X1_raw, cid1_raw = sample_clustered_mix2(rng, n_clusters=4000, pwms=pwms, pi=pi, mean_cluster_size=4.0)
        has_cys = np.any(X1_raw == IDX_C, axis=1).astype(np.float64)
        q_net = AA_CHARGE[X1_raw].sum(axis=1)
        gravy = AA_HYDRO[X1_raw].sum(axis=1)
        p_det = np.exp(-2.8 * has_cys - 0.50 * (q_net ** 2) - 0.35 * ((gravy - gravy.mean()) ** 2))
        keep = rng.random(len(X1_raw)) < p_det
        X1 = X1_raw[keep][:2800]
        cid1 = cid1_raw[keep][:2800]

        X = np.vstack([X1, X0])
        y = np.concatenate([np.ones(len(X1), dtype=np.int32), np.zeros(len(X0), dtype=np.int32)])
        cid = np.concatenate([cid1, cid0 + int(cid1.max()) + 1])

        r_bad = scan_two_arm_dd_mixk(X, y, K=2, cluster_ids=cid, cluster_boot=True, control_ms_comp=False, n_boot=n_boot, seed=40000 + r)
        r_good = scan_two_arm_dd_mixk(X, y, K=2, cluster_ids=cid, cluster_boot=True, control_ms_comp=True, n_boot=n_boot, seed=40000 + r)

        if r_bad["min_p_unif"] <= 0.05: cnts["oracle_unadjusted_dd"] += 1
        if r_good["min_p_harm"] <= 0.05: cnts["ms_ctrl_harm"] += 1
        if r_good["min_p_skat"] <= 0.05: cnts["ms_ctrl_skat"] += 1
        if r_good["min_p_unif"] <= 0.05: cnts["ms_ctrl_unif"] += 1

    res = {
        "panel": "Panel 4: MS Cys/Q_net^2/GRAVY^2 Flyability Dropout Null",
        "n_reps": n_reps,
        "elapsed_sec": round(time.time() - t0, 2),
        "rates": {k: v / n_reps for k, v in cnts.items()},
        "rates_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnts.items()},
    }
    rt = res["rates"]
    print(f"=== Panel 4 (MS Cys/Charge/GRAVY Dropout Null, {n_reps} reps, {res['elapsed_sec']:.1f}s) ===", flush=True)
    print(f"  Oracle Unadjusted dd: {rt['oracle_unadjusted_dd']:.3f} | WEFT MS-Controlled dd: harm={rt['ms_ctrl_harm']:.3f}, skat={rt['ms_ctrl_skat']:.3f}, unif={rt['ms_ctrl_unif']:.3f} {res['rates_ci95']['ms_ctrl_unif']['ci95']}", flush=True)
    return res


def run_panel5_continuous_sigmoid_null(n_reps: int, n_boot: int) -> Dict:
    """Panel 5: Continuous Steep Sigmoid + 30% Hard Floor + Paralog Clusters Null."""
    t0 = time.time()
    cnts = {"oracle_linear_ols": 0, "oracle_sim_unclustered": 0, "sim_harm": 0, "sim_skat": 0, "sim_unif": 0}

    for r in range(n_reps):
        rng = np.random.default_rng(50000 + r)
        pwms = build_two_submotif_pwms(rng)
        X, cid = sample_clustered_mix2(rng, n_clusters=1400, pwms=pwms, pi=np.array([0.45, 0.55]), mean_cluster_size=4.0)
        eff = rng.normal(0.0, 0.30, size=(9, 20))
        eff[1] = rng.normal(0.0, 1.1, size=20)
        eff[8] = rng.normal(0.0, 1.1, size=20)
        eff[3] = rng.normal(0.0, 0.9, size=20)
        phi = np.zeros(len(X), dtype=np.float64)
        for l in range(9):
            phi += eff[l, X[:, l]]
        phi = (phi - phi.mean()) / (phi.std() + 1e-8)

        c_noise = rng.normal(0.0, 0.035, size=int(cid.max()) + 1)[cid]
        raw = expit(4.5 * (phi - 0.15)) + c_noise + rng.normal(0.0, 0.04, size=len(X))
        y = np.maximum(raw, float(np.quantile(raw, 0.30)))

        oof = fit_oof_continuous_sim(X, y, cluster_ids=cid, n_folds=5, seed=50000 + r)
        r_ols = scan_continuous_sim(X, y, cluster_ids=cid, stratified_sim=False, cluster_boot=True, n_boot=n_boot, seed=50000 + r)
        r_unc = scan_continuous_sim(X, y, cluster_ids=cid, stratified_sim=True, cluster_boot=False, n_boot=n_boot, seed=50000 + r, oof_precomputed=oof)
        r_good = scan_continuous_sim(X, y, cluster_ids=cid, stratified_sim=True, cluster_boot=True, n_boot=n_boot, seed=50000 + r, oof_precomputed=oof)

        if r_ols["min_p_unif"] <= 0.05: cnts["oracle_linear_ols"] += 1
        if r_unc["min_p_unif"] <= 0.05: cnts["oracle_sim_unclustered"] += 1
        if r_good["min_p_harm"] <= 0.05: cnts["sim_harm"] += 1
        if r_good["min_p_skat"] <= 0.05: cnts["sim_skat"] += 1
        if r_good["min_p_unif"] <= 0.05: cnts["sim_unif"] += 1

    res = {
        "panel": "Panel 5: Continuous Steep Sigmoid + 30% Floor + Paralogs Null",
        "n_reps": n_reps,
        "elapsed_sec": round(time.time() - t0, 2),
        "rates": {k: v / n_reps for k, v in cnts.items()},
        "rates_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnts.items()},
    }
    rt = res["rates"]
    print(f"=== Panel 5 (Continuous Sigmoid+Floor+Paralogs Null, {n_reps} reps, {res['elapsed_sec']:.1f}s) ===", flush=True)
    print(f"  Oracle Linear OLS: {rt['oracle_linear_ols']:.3f} | Oracle SIM Unclustered: {rt['oracle_sim_unclustered']:.3f}", flush=True)
    print(f"  WEFT SIM+Cluster:  harm={rt['sim_harm']:.3f}, skat={rt['sim_skat']:.3f}, unif={rt['sim_unif']:.3f} {res['rates_ci95']['sim_unif']['ci95']}", flush=True)
    return res


def run_panel6_power_and_gate4(n_reps: int, n_boot: int) -> Dict:
    """Panel 6: Planted Smooth Biophysical (P3, P5) + Lock-and-Key (P4=N, P6=T) Power & Gate-4."""
    t0 = time.time()
    p_smooth = (2, 4)  # 0-based (P3, P5)
    p_lock = (3, 5)    # 0-based (P4, P6)
    planted_set = {p_smooth, p_lock}

    modes = ("harm", "skat", "unif", "cell361")
    cnt_6a_sm = {f"{m}_{t}": 0 for m in modes for t in ("target", "offtarget")}
    cnt_6a_lk = {f"{m}_{t}": 0 for m in modes for t in ("target", "offtarget")}
    cnt_6b = {f"{m}_{t}": 0 for m in modes for t in ("smooth", "lock", "offtarget")}

    for r in range(n_reps):
        rng = np.random.default_rng(60000 + r)
        pwms = build_two_submotif_pwms(rng)
        pi = np.array([0.45, 0.55], dtype=np.float64)

        # 6a-smooth: single-arm M_mix2 + paralogs with smooth biophysical (P3, P5)
        def _tilt_sm(Xb: np.ndarray) -> np.ndarray:
            q2 = AA_CHARGE[Xb[:, 2]]
            q4 = AA_CHARGE[Xb[:, 4]]
            v2 = AA_VOL[Xb[:, 2]]
            v4 = AA_VOL[Xb[:, 4]]
            return -0.80 * (q2 * q4) - 0.45 * (v2 * v4)

        X_sm, cid_sm = sample_clustered_mix2(
            rng, n_clusters=1400, pwms=pwms, pi=pi, mean_cluster_size=4.0,
            tilt_fn=_tilt_sm, tilt_max=4.0,
        )
        res_sm = scan_single_arm_mixk(X_sm, K=2, cluster_ids=cid_sm, cluster_boot=True, n_boot=n_boot, seed=60000 + r)
        idx_sm = res_sm["pairs"].index(p_smooth)
        off_sm = np.array([p != p_smooth for p in res_sm["pairs"]], dtype=bool)
        for m in modes:
            pv = res_sm[f"p_{m}"]
            if pv[idx_sm] <= 0.05: cnt_6a_sm[f"{m}_target"] += 1
            if np.any(pv[off_sm] <= 0.05): cnt_6a_sm[f"{m}_offtarget"] += 1

        # 6a-lock: single-arm M_mix2 + paralogs with lock-and-key (P4=N, P6=T)
        def _tilt_lk(Xb: np.ndarray) -> np.ndarray:
            return 3.0 * ((Xb[:, 3] == IDX_N) & (Xb[:, 5] == IDX_T)).astype(np.float64)

        X_lk, cid_lk = sample_clustered_mix2(
            rng, n_clusters=1400, pwms=pwms, pi=pi, mean_cluster_size=4.0,
            tilt_fn=_tilt_lk, tilt_max=3.2,
        )
        res_lk = scan_single_arm_mixk(X_lk, K=2, cluster_ids=cid_lk, cluster_boot=True, n_boot=n_boot, seed=65000 + r)
        idx_lk = res_lk["pairs"].index(p_lock)
        off_lk = np.array([p != p_lock for p in res_lk["pairs"]], dtype=bool)
        for m in modes:
            pv = res_lk[f"p_{m}"]
            if pv[idx_lk] <= 0.05: cnt_6a_lk[f"{m}_target"] += 1
            if np.any(pv[off_lk] <= 0.05): cnt_6a_lk[f"{m}_offtarget"] += 1

        # 6b: continuous sigmoid + 30% floor + paralogs with BOTH planted simultaneously
        X_b, cid_b = sample_clustered_mix2(rng, n_clusters=1400, pwms=pwms, pi=pi, mean_cluster_size=4.0)
        eff = rng.normal(0.0, 0.35, size=(9, 20))
        phi = np.zeros(len(X_b), dtype=np.float64)
        for l in range(9):
            phi += eff[l, X_b[:, l]]
        phi = (phi - phi.mean()) / (phi.std() + 1e-8)
        sm_b = -AA_CHARGE[X_b[:, 2]] * AA_CHARGE[X_b[:, 4]] - 0.5 * AA_VOL[X_b[:, 2]] * AA_VOL[X_b[:, 4]]
        sm_b = (sm_b - sm_b.mean()) / (sm_b.std() + 1e-8)
        lk_b = ((X_b[:, 3] == IDX_N) & (X_b[:, 5] == IDX_T)).astype(np.float64)
        phi_tot = phi + 0.26 * sm_b + 2.4 * lk_b
        c_noise = rng.normal(0.0, 0.03, size=int(cid_b.max()) + 1)[cid_b]
        raw_b = expit(3.2 * (phi_tot - 0.35)) + c_noise + rng.normal(0.0, 0.045, size=len(X_b))
        y_b = np.maximum(raw_b, float(np.quantile(raw_b, 0.30)))

        res_b = scan_continuous_sim(X_b, y_b, cluster_ids=cid_b, stratified_sim=True, cluster_boot=True, n_boot=n_boot, seed=60000 + r)
        off_mask = np.array([p not in planted_set for p in res_b["pairs"]], dtype=bool)
        for m in modes:
            pv = res_b[f"p_{m}"]
            if pv[idx_sm] <= 0.05: cnt_6b[f"{m}_smooth"] += 1
            if pv[idx_lk] <= 0.05: cnt_6b[f"{m}_lock"] += 1
            if np.any(pv[off_mask] <= 0.05): cnt_6b[f"{m}_offtarget"] += 1

    res = {
        "panel": "Panel 6: Smooth Biophysical + Lock-and-Key Power & Gate-4",
        "n_reps": n_reps,
        "elapsed_sec": round(time.time() - t0, 2),
        "single_arm_mix2_smooth_rates": {k: v / n_reps for k, v in cnt_6a_sm.items()},
        "single_arm_mix2_smooth_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnt_6a_sm.items()},
        "single_arm_mix2_lock_rates": {k: v / n_reps for k, v in cnt_6a_lk.items()},
        "single_arm_mix2_lock_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnt_6a_lk.items()},
        "continuous_sim_rates": {k: v / n_reps for k, v in cnt_6b.items()},
        "continuous_sim_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnt_6b.items()},
    }
    print(f"=== Panel 6 (Power & Gate-4 Head-to-Head, {n_reps} reps, {res['elapsed_sec']:.1f}s) ===", flush=True)
    rsm, rlk = res["single_arm_mix2_smooth_rates"], res["single_arm_mix2_lock_rates"]
    print(f"  [6a_smooth M_mix2]   VHSE={rsm['harm_target']:.2f}(off={rsm['harm_offtarget']:.2f}), SKAT={rsm['skat_target']:.2f}(off={rsm['skat_offtarget']:.2f}), Unif={rsm['unif_target']:.2f}(off={rsm['unif_offtarget']:.2f}), 361-Cell={rsm['cell361_target']:.2f}(off={rsm['cell361_offtarget']:.2f})", flush=True)
    print(f"  [6a_lock   M_mix2]   VHSE={rlk['harm_target']:.2f}(off={rlk['harm_offtarget']:.2f}), SKAT={rlk['skat_target']:.2f}(off={rlk['skat_offtarget']:.2f}), Unif={rlk['unif_target']:.2f}(off={rlk['unif_offtarget']:.2f}), 361-Cell={rlk['cell361_target']:.2f}(off={rlk['cell361_offtarget']:.2f})", flush=True)
    rt = res["continuous_sim_rates"]
    print(f"  [6b Continuous SIM]  VHSE: sm={rt['harm_smooth']:.2f}, lk={rt['harm_lock']:.2f}, off={rt['harm_offtarget']:.2f} | SKAT: sm={rt['skat_smooth']:.2f}, lk={rt['skat_lock']:.2f}, off={rt['skat_offtarget']:.2f}", flush=True)
    print(f"                       Unif: sm={rt['unif_smooth']:.2f}, lk={rt['unif_lock']:.2f}, off={rt['unif_offtarget']:.2f} | 361-Cell: sm={rt['cell361_smooth']:.2f}, lk={rt['cell361_lock']:.2f}, off={rt['cell361_offtarget']:.2f}", flush=True)
    return res


def run_panel7_causal_dd_power(n_reps: int, n_boot: int) -> Dict:
    """Panel 7: Planted Causal `dd` Power under `M_mix2_varPi` (Delta-pi 0.25 -> 0.70) + Paralogs."""
    t0 = time.time()
    p_smooth = (2, 7)  # (P3, P8)
    p_lock = (3, 5)    # (P4=N, P6=T)
    planted_set = {p_smooth, p_lock}
    modes = ("harm", "skat", "unif", "cell361")
    cnts = {f"{m}_{t}": 0 for m in modes for t in ("smooth", "lock", "offtarget")}

    for r in range(n_reps):
        rng = np.random.default_rng(70000 + r)
        pwms = build_two_submotif_pwms(rng)

        def _tilt_dd(Xb: np.ndarray) -> np.ndarray:
            q2 = AA_CHARGE[Xb[:, 2]]
            q7 = AA_CHARGE[Xb[:, 7]]
            v2 = AA_VOL[Xb[:, 2]]
            v7 = AA_VOL[Xb[:, 7]]
            smooth_term = -0.90 * (q2 * q7) - 0.50 * (v2 * v7)
            lock_term = 3.2 * ((Xb[:, 3] == IDX_N) & (Xb[:, 5] == IDX_T)).astype(np.float64)
            return smooth_term + lock_term

        X1, cid1 = sample_clustered_mix2(
            rng, n_clusters=900, pwms=pwms, pi=np.array([0.25, 0.75]), mean_cluster_size=4.0,
            tilt_fn=_tilt_dd, tilt_max=6.5,
        )
        X0, cid0 = sample_clustered_mix2(
            rng, n_clusters=900, pwms=pwms, pi=np.array([0.70, 0.30]), mean_cluster_size=4.0,
        )
        X = np.vstack([X1, X0])
        y = np.concatenate([np.ones(len(X1), dtype=np.int32), np.zeros(len(X0), dtype=np.int32)])
        cid = np.concatenate([cid1, cid0 + int(cid1.max()) + 1])

        r_dd = scan_two_arm_dd_mixk(X, y, K=2, cluster_ids=cid, cluster_boot=True, n_boot=n_boot, seed=70000 + r)
        idx_sm = r_dd["pairs"].index(p_smooth)
        idx_lk = r_dd["pairs"].index(p_lock)
        off_mask = np.array([p not in planted_set for p in r_dd["pairs"]], dtype=bool)
        for m in modes:
            pv = r_dd[f"p_{m}"]
            if pv[idx_sm] <= 0.05: cnts[f"{m}_smooth"] += 1
            if pv[idx_lk] <= 0.05: cnts[f"{m}_lock"] += 1
            if np.any(pv[off_mask] <= 0.05): cnts[f"{m}_offtarget"] += 1

    res = {
        "panel": "Panel 7: Causal dd Power under M_mix2_varPi + Paralogs",
        "n_reps": n_reps,
        "elapsed_sec": round(time.time() - t0, 2),
        "rates": {k: v / n_reps for k, v in cnts.items()},
        "rates_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnts.items()},
    }
    rt = res["rates"]
    print(f"=== Panel 7 (Causal dd Power M_mix2_varPi + Paralogs, {n_reps} reps, {res['elapsed_sec']:.1f}s) ===", flush=True)
    print(f"  VHSE: sm={rt['harm_smooth']:.2f}, lk={rt['harm_lock']:.2f}, off={rt['harm_offtarget']:.2f} | SKAT: sm={rt['skat_smooth']:.2f}, lk={rt['skat_lock']:.2f}, off={rt['skat_offtarget']:.2f}", flush=True)
    print(f"  Unif: sm={rt['unif_smooth']:.2f}, lk={rt['unif_lock']:.2f}, off={rt['unif_offtarget']:.2f} | 361-Cell: sm={rt['cell361_smooth']:.2f}, lk={rt['cell361_lock']:.2f}, off={rt['cell361_offtarget']:.2f}", flush=True)
    return res


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reps", type=int, default=25)
    parser.add_argument("--n-boot", type=int, default=300)
    parser.add_argument("--fast", action="store_true")
    args = parser.parse_args()
    if args.fast:
        args.reps = 10
        args.n_boot = 250

    t_all = time.time()
    p1 = run_panel1_single_arm_mix2_null(args.reps, args.n_boot)
    p2 = run_panel2_varpi_dd_null(args.reps, args.n_boot)
    p3 = run_panel3_berkson_ba_collider(args.reps, args.n_boot)
    p4 = run_panel4_ms_flyability_null(args.reps, args.n_boot)
    p5 = run_panel5_continuous_sigmoid_null(args.reps, args.n_boot)
    p6 = run_panel6_power_and_gate4(args.reps, args.n_boot)
    p7 = run_panel7_causal_dd_power(args.reps, args.n_boot)

    cfg = {"reps": args.reps, "n_boot": args.n_boot, "fast": args.fast, "alpha": 0.05}
    payload = {
        "metadata": get_run_metadata("pepbind_v01_gate.py", cfg),
        "config": cfg,
        "elapsed_sec": round(time.time() - t_all, 2),
        "panel1_mix2_null": p1,
        "panel2_varpi_dd_null": p2,
        "panel3_berkson_collider": p3,
        "panel4_ms_flyability_null": p4,
        "panel5_continuous_sim_null": p5,
        "panel6_power_gate4": p6,
        "panel7_dd_power": p7,
    }
    out_path = RESULTS_DIR / "v01_pepbind_gate.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\n[DONE] Saved -> {out_path} in {payload['elapsed_sec']:.1f}s", flush=True)


if __name__ == "__main__":
    main()

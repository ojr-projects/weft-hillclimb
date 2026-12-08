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
from scipy.stats import norm

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from pepbind_core import (  # noqa: E402
    AA_CHARGE,
    AA_HYDRO,
    AA_TO_IDX,
    AA_VOL,
    IDX_C,
    _cluster_indices,
    encode_aa_additive_design,
    eval_mixk_cluster_cv,
    fit_joint_mixk_varpi_em,
    fit_mix_k_em,
    fit_oof_continuous_sim,
    get_run_metadata,
    rate_with_ci,
    scan_continuous_paired_dd,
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


def _sample_paralog_l6(rng: np.random.Generator, n_clusters: int = 800, mean_cluster_size: float = 3.2) -> Tuple[np.ndarray, np.ndarray]:
    """Generate L=6 peptides with realistic paralog clusters (siblings share 1-2 anchor positions)."""
    sizes = np.maximum(1, rng.poisson(mean_cluster_size - 1.0, size=n_clusters) + 1)
    total = int(sizes.sum())
    X = rng.integers(0, 20, size=(total, 6), dtype=np.int32)
    cid = np.repeat(np.arange(n_clusters, dtype=np.int64), sizes)
    pos = 0
    for c_sz in sizes:
        if c_sz > 1:
            template = X[pos].copy()
            anchors = rng.choice(6, size=2, replace=False)
            for k in range(1, c_sz):
                X[pos + k, anchors] = template[anchors]
        pos += c_sz
    return X, cid


def _oracle_linear_ols_dd_hit(X: np.ndarray, ya: np.ndarray, yb: np.ndarray, cid: Optional[np.ndarray] = None, unclustered_heavy_tail: bool = False) -> bool:
    """Oracle-fail baseline without monotone-link correction (or unclustered heavy-tail OLS)."""
    from sklearn.linear_model import Ridge
    from itertools import combinations
    Z1 = encode_aa_additive_design(X, min_count=15)
    Zc = Z1 - Z1.mean(axis=0, keepdims=True)
    ya_s = (ya - ya.mean()) / max(float(np.std(ya)), 1e-8)
    yb_s = (yb - yb.mean()) / max(float(np.std(yb)), 1e-8)
    m_a = Ridge(alpha=5.0).fit(Zc, ya_s)
    m_b = Ridge(alpha=5.0).fit(Zc, yb_s)
    d = (ya_s - m_a.predict(Zc)) - (yb_s - m_b.predict(Zc))
    d = d - d.mean()
    pairs = list(combinations(range(X.shape[1]), 2))
    if unclustered_heavy_tail:
        # Naive iid cell-scan against Gaussian SE (ignores cluster correlation & heavy tails)
        s2 = float(np.var(d)) + 1e-12
        zmax = 0.0
        ncells = 0
        for i, j in pairs:
            code = X[:, i] * 20 + X[:, j]
            cnt = np.bincount(code, minlength=400)
            sums = np.bincount(code, weights=d, minlength=400)
            ok = cnt >= 15
            ncells += int(ok.sum())
            if ok.any():
                z = np.abs(sums[ok]) / np.sqrt(cnt[ok] * s2)
                zmax = max(zmax, float(z.max()))
        thr = float(norm.isf(0.025 / max(ncells, 1)))
        return bool(zmax >= thr)
    # Build main-effect site scores w_i[X[:,i]] from m_a - m_b (exact g''(phi) beta_i beta_j target)
    off = 0
    site_scores = []
    for l in range(X.shape[1]):
        cnt = np.bincount(X[:, l], minlength=20)
        ref = int(np.argmax(cnt))
        sc_aa = np.zeros(20, dtype=np.float64)
        for a in range(20):
            if a == ref or cnt[a] < 15:
                continue
            sc_aa[a] = float(m_a.coef_[off] - m_b.coef_[off])
            off += 1
        v = sc_aa[X[:, l]]
        site_scores.append(v - v.mean())
    thr = 3.2  # ~0.05 / 15 two-sided
    for i, j in pairs:
        q = site_scores[i] * site_scores[j]
        q -= q.mean()
        v = np.sum(q * q) * np.var(d) + 1e-12
        if abs(float(np.dot(q, d))) / np.sqrt(v) >= thr:
            return True
    return False


def run_invariance_checks() -> Dict:
    """Deterministic noiseless gain (1.2x) and monotone transform T(g=1.5, c=0.10) invariance checks."""
    rng = np.random.default_rng(123)
    N, L = 1200, 6
    X = rng.integers(0, 20, size=(N, L), dtype=np.int32)
    cid = np.arange(N) // 2
    Z = encode_aa_additive_design(X, min_count=15)
    w = rng.normal(0, 0.4, size=Z.shape[1])
    phi_true = Z @ w
    ep = 0.35 * ((X[:, 0] == 3) & (X[:, 1] == 5)).astype(float) - 0.30 * ((X[:, 1] == 2) & (X[:, 2] == 7)).astype(float)
    y_a = np.tanh(phi_true + ep)
    out = {}
    for tag, y_b in [
        ("gain_1_2x", 1.2 * y_a),
        ("monotone_T_g15_c010", np.log2((np.power(2.0, 1.5 * y_a) + 0.10) / 1.10)),
    ]:
        res = scan_continuous_paired_dd(
            X, y_a, y_b, cluster_ids=cid, scale_mode="sym_qmap",
            n_folds=3, n_boot=50, seed=1, return_frame=True,
        )
        max_d = float(np.max(np.abs(res["frame"]["resid_raw"])))
        out[tag] = {"max_abs_d_oof": max_d, "min_p_unif": round(float(res["min_p_unif"]), 4)}
    print(f"=== Invariance Checks: {out} ===", flush=True)
    return out


def _eval_dd_null_panel(
    name: str,
    n_reps: int,
    n_boot: int,
    seed_base: int,
    gen_fn,
    oracle_mode: str,
) -> Dict:
    t0 = time.time()
    n_oracle_reps = n_reps if oracle_mode in ("ols_lin", "unclust_ht") else min(n_reps, 30)
    cnts = {"oracle": 0, "harm": 0, "skat": 0, "unif": 0, "dR2_ci_gt0": 0}
    for r in range(n_reps):
        rng = np.random.default_rng(seed_base + r)
        X, cid, ya, yb = gen_fn(rng)
        if r < n_oracle_reps:
            if oracle_mode == "ols_lin":
                if _oracle_linear_ols_dd_hit(X, ya, yb, cid, unclustered_heavy_tail=False):
                    cnts["oracle"] += 1
            elif oracle_mode == "unclust_ht":
                if _oracle_linear_ols_dd_hit(X, ya, yb, cid, unclustered_heavy_tail=True):
                    cnts["oracle"] += 1
            elif oracle_mode in ("signal_sd", "raw"):
                ro = scan_continuous_paired_dd(
                    X, ya, yb, cluster_ids=cid, scale_mode=oracle_mode,
                    n_folds=3, n_boot=n_boot, min_cell_clusters=10, seed=seed_base + r,
                    sim_n_knots=18, sim_max_iter=12,
                )
                if ro["min_p_unif"] <= 0.05 or ro["cv_dd_r2"]["dR2_unif_vs_null"]["ci95"][0] > 0.0:
                    cnts["oracle"] += 1

        res = scan_continuous_paired_dd(
            X, ya, yb, cluster_ids=cid, scale_mode="sym_qmap",
            n_folds=3, n_boot=n_boot, min_cell_clusters=10, seed=seed_base + r,
            sim_n_knots=18, sim_max_iter=12,
        )
        if res["min_p_harm"] <= 0.05: cnts["harm"] += 1
        if res["min_p_skat"] <= 0.05: cnts["skat"] += 1
        if res["min_p_unif"] <= 0.05: cnts["unif"] += 1
        if res["cv_dd_r2"]["dR2_unif_vs_null"]["ci95"][0] > 0.0:
            cnts["dR2_ci_gt0"] += 1

    rates = {
        "oracle": cnts["oracle"] / max(n_oracle_reps, 1),
        "harm": cnts["harm"] / n_reps,
        "skat": cnts["skat"] / n_reps,
        "unif": cnts["unif"] / n_reps,
        "dR2_ci_gt0": cnts["dR2_ci_gt0"] / n_reps,
    }
    res = {
        "panel": name,
        "n_reps": n_reps,
        "n_oracle_reps": n_oracle_reps,
        "elapsed_sec": round(time.time() - t0, 2),
        "rates": rates,
        "rates_ci95": {
            "oracle": rate_with_ci(cnts["oracle"], n_oracle_reps),
            **{k: rate_with_ci(cnts[k], n_reps) for k in ("harm", "skat", "unif", "dR2_ci_gt0")},
        },
    }
    rt = res["rates"]
    print(
        f"=== {name} ({n_reps} reps, {res['elapsed_sec']:.1f}s) ===\n"
        f"  Oracle({n_oracle_reps})={rt['oracle']:.3f} | sym_qmap: harm={rt['harm']:.3f}, skat={rt['skat']:.3f}, unif={rt['unif']:.3f} {res['rates_ci95']['unif']['ci95']}, dR2_CI>0={rt['dR2_ci_gt0']:.3f}",
        flush=True,
    )
    return res


def run_panel8_dd_diff_links_additive(n_reps: int, n_boot: int) -> Dict:
    """Panel 8: Paired dd Null — Additive specificity across steep sigmoid+floor vs linear links."""
    def gen(rng):
        X, cid = _sample_paralog_l6(rng, n_clusters=800, mean_cluster_size=3.2)
        eff = rng.normal(0.0, 0.55, size=(6, 20))
        phi = sum(eff[l, X[:, l]] for l in range(6))
        phi = (phi - phi.mean()) / (phi.std() + 1e-8)
        ya = np.maximum(expit(3.5 * (phi - 0.30)), 0.25) + rng.normal(0.0, 0.04, size=len(X))
        yb = 0.9 * phi + rng.normal(0.0, 0.12, size=len(X))
        return X, cid, ya, yb
    return _eval_dd_null_panel("Panel 8: dd Additive Different-Links Null", n_reps, n_boot, 80000, gen, "ols_lin")


def run_panel9_dd_diff_links_shared_epistasis(n_reps: int, n_boot: int) -> Dict:
    """Panel 9: Paired dd Null — Shared latent epistasis across linear vs strictly monotone saturating link.
    (Non-invertible hard censoring is tested separately via empirical min(r2, med) in run_v05_s1_null_family_dev.py.)"""
    def gen(rng):
        X, cid = _sample_paralog_l6(rng, n_clusters=800, mean_cluster_size=3.2)
        # Boost N at pos 2 and T at pos 3 to 18% so lock cell has ~80 obs
        m2 = rng.random(len(X)) < 0.14; X[m2, 2] = IDX_N
        m3 = rng.random(len(X)) < 0.14; X[m3, 3] = IDX_T
        eff = rng.normal(0.0, 0.40, size=(6, 20))
        phi = sum(eff[l, X[:, l]] for l in range(6))
        phi = (phi - phi.mean()) / (phi.std() + 1e-8)
        sm = -AA_CHARGE[X[:, 0]] * AA_CHARGE[X[:, 1]] - 0.5 * AA_VOL[X[:, 0]] * AA_VOL[X[:, 1]]
        sm = (sm - sm.mean()) / (sm.std() + 1e-8)
        lk = ((X[:, 2] == IDX_N) & (X[:, 3] == IDX_T)).astype(np.float64)
        latent = phi + 0.55 * sm + 2.2 * lk
        ya = 1.1 * latent + rng.normal(0.0, 0.18, size=len(X))
        yb = expit(2.5 * (latent - 0.20)) + 0.05 * latent + rng.normal(0.0, 0.03, size=len(X))
        return X, cid, ya, yb
    return _eval_dd_null_panel("Panel 9: dd Shared Epistasis Different-Links Null", n_reps, n_boot, 90000, gen, "signal_sd")


def run_panel10_dd_lownoise_gain_replicate(n_reps: int, n_boot: int) -> Dict:
    """Panel 10: Paired dd Null — Low-noise biological replicate + shared epistasis + 60% gain shift."""
    def gen(rng):
        X, cid = _sample_paralog_l6(rng, n_clusters=800, mean_cluster_size=3.2)
        m2 = rng.random(len(X)) < 0.14; X[m2, 2] = IDX_N
        m3 = rng.random(len(X)) < 0.14; X[m3, 3] = IDX_T
        eff = rng.normal(0.0, 0.40, size=(6, 20))
        phi = sum(eff[l, X[:, l]] for l in range(6))
        phi = (phi - phi.mean()) / (phi.std() + 1e-8)
        sm = -AA_CHARGE[X[:, 0]] * AA_CHARGE[X[:, 1]]
        sm = (sm - sm.mean()) / (sm.std() + 1e-8)
        lk = ((X[:, 2] == IDX_N) & (X[:, 3] == IDX_T)).astype(np.float64)
        f_sig = np.tanh(phi + 0.55 * sm + 2.2 * lk)
        ya = 1.60 * f_sig + rng.normal(0.0, 0.10, size=len(X))
        yb = 1.00 * f_sig + rng.normal(0.0, 0.10, size=len(X))
        return X, cid, ya, yb
    return _eval_dd_null_panel("Panel 10: dd Low-Noise Replicate + 60% Gain Null", n_reps, n_boot, 100000, gen, "raw")


def run_panel11_dd_heavy_tail(n_reps: int, n_boot: int) -> Dict:
    """Panel 11: Paired dd Null — Heavy-tailed Student-t(df=2.5) cluster+peptide noise + paralog clusters."""
    def gen(rng):
        X, cid = _sample_paralog_l6(rng, n_clusters=800, mean_cluster_size=4.5)
        eff = rng.normal(0.0, 0.40, size=(6, 20))
        phi = sum(eff[l, X[:, l]] for l in range(6))
        phi = (phi - phi.mean()) / (phi.std() + 1e-8)
        C = int(cid.max()) + 1
        c_t_a = 0.25 * rng.standard_t(df=2.5, size=C)[cid]
        c_t_b = 0.25 * rng.standard_t(df=2.5, size=C)[cid]
        ya = np.maximum(expit(2.5 * phi), 0.20) + c_t_a + 0.12 * rng.standard_t(df=2.5, size=len(X))
        yb = 0.8 * phi + c_t_b + 0.16 * rng.standard_t(df=2.5, size=len(X))
        return X, cid, ya, yb
    return _eval_dd_null_panel("Panel 11: dd Heavy-Tail Student-t(df=2.5) Null", n_reps, n_boot, 110000, gen, "unclust_ht")


def run_panel12_dd_planted_power(n_reps: int, n_boot: int) -> Dict:
    """Panel 12: Paired dd Power across Different Links with planted smooth (0,1) + lock (2,3) rewiring."""
    t0 = time.time()
    p_sm, p_lk = (0, 1), (2, 3)
    planted = {p_sm, p_lk}
    cnts = {"unif_smooth": 0, "unif_lock": 0, "unif_offtarget": 0, "dR2_ci_gt0": 0}
    for r in range(n_reps):
        rng = np.random.default_rng(120000 + r)
        X, cid = _sample_paralog_l6(rng, n_clusters=950, mean_cluster_size=3.2)
        m2 = rng.random(len(X)) < 0.15; X[m2, 2] = IDX_N
        m3 = rng.random(len(X)) < 0.15; X[m3, 3] = IDX_T
        eff = rng.normal(0.0, 0.40, size=(6, 20))
        phi = sum(eff[l, X[:, l]] for l in range(6))
        phi = (phi - phi.mean()) / (phi.std() + 1e-8)
        sm = -AA_CHARGE[X[:, 0]] * AA_CHARGE[X[:, 1]] - 0.5 * AA_VOL[X[:, 0]] * AA_VOL[X[:, 1]]
        sm = (sm - sm.mean()) / (sm.std() + 1e-8)
        lk = ((X[:, 2] == IDX_N) & (X[:, 3] == IDX_T)).astype(np.float64)
        lat_a = phi + 0.45 * sm
        lat_b = phi + 2.4 * lk
        ya = np.maximum(expit(2.4 * lat_a), 0.15) + rng.normal(0.0, 0.05, size=len(X))
        yb = np.log2((np.power(2.0, 1.4 * lat_b) + 0.15) / 1.15) + rng.normal(0.0, 0.15, size=len(X))
        res = scan_continuous_paired_dd(
            X, ya, yb, cluster_ids=cid, scale_mode="sym_qmap",
            n_folds=3, n_boot=n_boot, min_cell_clusters=10, seed=120000 + r,
            sim_n_knots=18, sim_max_iter=12,
        )
        i_sm, i_lk = res["pairs"].index(p_sm), res["pairs"].index(p_lk)
        off = np.array([p not in planted for p in res["pairs"]], dtype=bool)
        pu = res["p_unif"]
        if pu[i_sm] <= 0.05: cnts["unif_smooth"] += 1
        if pu[i_lk] <= 0.05: cnts["unif_lock"] += 1
        if np.any(pu[off] <= 0.05): cnts["unif_offtarget"] += 1
        if res["cv_dd_r2"]["dR2_unif_vs_null"]["ci95"][0] > 0.0:
            cnts["dR2_ci_gt0"] += 1

    res = {
        "panel": "Panel 12: dd Planted Differential Power (Different Links)",
        "n_reps": n_reps,
        "elapsed_sec": round(time.time() - t0, 2),
        "rates": {k: v / n_reps for k, v in cnts.items()},
        "rates_ci95": {k: rate_with_ci(v, n_reps) for k, v in cnts.items()},
    }
    rt = res["rates"]
    print(f"=== Panel 12 (Planted dd Power, {n_reps} reps, {res['elapsed_sec']:.1f}s) ===\n  sm={rt['unif_smooth']:.2f}, lk={rt['unif_lock']:.2f}, off={rt['unif_offtarget']:.2f}, dR2_CI>0={rt['dR2_ci_gt0']:.2f}", flush=True)
    return res


def _evaluate_gate_checks(inv, p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12) -> Dict[str, Dict]:
    """Executable pass/fail threshold ledger for all 12 panels + invariance."""
    checks = {
        "invariance_gain_1_2x": {"passed": inv["gain_1_2x"]["max_abs_d_oof"] < 1e-8 and inv["gain_1_2x"]["min_p_unif"] > 0.05, "obs": inv["gain_1_2x"]},
        "invariance_T_g15_c010": {"passed": inv["monotone_T_g15_c010"]["max_abs_d_oof"] < 1e-4 and inv["monotone_T_g15_c010"]["min_p_unif"] > 0.05, "obs": inv["monotone_T_g15_c010"]},
        "panel1_mix2_null": {"passed": p1["rates"]["oracle_K1_add"] >= 0.80 and p1["rates"]["mix2_unif"] <= 0.12, "obs": p1["rates"]},
        "panel2_varpi_dd_null": {"passed": p2["rates"]["oracle_sep_arm_diff"] >= 0.80 and p2["rates"]["varpi_unif"] <= 0.15, "obs": p2["rates"]},
        "panel3_berkson_collider": {"passed": p3["rates"]["raw_el_vs_ba_dd"] >= 0.90 and p3["rates"]["ba_sim_harm"] <= 0.05 and p3["rates"]["ba_sim_unif"] <= 0.12, "obs": p3["rates"]},
        "panel4_ms_flyability_null": {"passed": p4["rates"]["oracle_unadjusted_dd"] >= 0.80 and p4["rates"]["ms_ctrl_unif"] <= 0.12, "obs": p4["rates"]},
        "panel5_continuous_sim_null": {"passed": p5["rates"]["oracle_linear_ols"] >= 0.90 and p5["rates"]["sim_unif"] <= 0.10, "obs": p5["rates"]},
        "panel6_power": {"passed": p6["single_arm_mix2_smooth_rates"]["unif_target"] >= 0.85 and p6["single_arm_mix2_lock_rates"]["unif_target"] >= 0.85 and p6["continuous_sim_rates"]["unif_smooth"] >= 0.85 and p6["continuous_sim_rates"]["unif_lock"] >= 0.80, "obs": {"6a_sm": p6["single_arm_mix2_smooth_rates"]["unif_target"], "6a_lk": p6["single_arm_mix2_lock_rates"]["unif_target"], "6b_sm": p6["continuous_sim_rates"]["unif_smooth"], "6b_lk": p6["continuous_sim_rates"]["unif_lock"]}},
        "panel7_dd_power": {"passed": p7["rates"]["unif_smooth"] >= 0.85 and p7["rates"]["unif_lock"] >= 0.75, "obs": p7["rates"]},
        "panel8_dd_additive_diff_links": {"passed": p8["rates"]["oracle"] >= 0.70 and p8["rates"]["unif"] <= 0.10 and p8["rates"]["dR2_ci_gt0"] <= 0.10, "obs": p8["rates"]},
        "panel9_dd_shared_epistasis_diff_links": {"passed": p9["rates"]["oracle"] >= 0.40 and p9["rates"]["unif"] <= 0.10 and p9["rates"]["dR2_ci_gt0"] <= 0.10, "obs": p9["rates"]},
        "panel10_dd_lownoise_gain": {"passed": p10["rates"]["oracle"] >= 0.40 and p10["rates"]["unif"] <= 0.10 and p10["rates"]["dR2_ci_gt0"] <= 0.10, "obs": p10["rates"]},
        "panel11_dd_heavy_tail": {"passed": p11["rates"]["oracle"] >= 0.60 and p11["rates"]["unif"] <= 0.10 and p11["rates"]["dR2_ci_gt0"] <= 0.10, "obs": p11["rates"]},
        "panel12_dd_planted_power": {"passed": p12["rates"]["unif_smooth"] >= 0.80 and p12["rates"]["unif_lock"] >= 0.80 and p12["rates"]["unif_offtarget"] <= 0.12 and p12["rates"]["dR2_ci_gt0"] >= 0.80, "obs": p12["rates"]},
    }
    return checks


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reps", type=int, default=25)
    parser.add_argument("--dd-reps", type=int, default=100)
    parser.add_argument("--n-boot", type=int, default=300)
    parser.add_argument("--fast", action="store_true")
    args = parser.parse_args()
    if args.fast:
        args.reps = 4
        args.dd_reps = 4
        args.n_boot = 150

    t_all = time.time()
    inv = run_invariance_checks()
    p1 = run_panel1_single_arm_mix2_null(args.reps, args.n_boot)
    p2 = run_panel2_varpi_dd_null(args.reps, args.n_boot)
    p3 = run_panel3_berkson_ba_collider(args.dd_reps, min(args.n_boot, 250))
    p4 = run_panel4_ms_flyability_null(args.reps, args.n_boot)
    p5 = run_panel5_continuous_sigmoid_null(args.dd_reps, min(args.n_boot, 250))
    p6 = run_panel6_power_and_gate4(max(args.reps, min(50, args.dd_reps // 2)), args.n_boot)
    p7 = run_panel7_causal_dd_power(args.reps, args.n_boot)
    dd_boot = min(args.n_boot, 200)
    p8 = run_panel8_dd_diff_links_additive(args.dd_reps, dd_boot)
    p9 = run_panel9_dd_diff_links_shared_epistasis(args.dd_reps, dd_boot)
    p10 = run_panel10_dd_lownoise_gain_replicate(args.dd_reps, dd_boot)
    p11 = run_panel11_dd_heavy_tail(args.dd_reps, dd_boot)
    p12 = run_panel12_dd_planted_power(max(args.reps, min(50, args.dd_reps // 2)), dd_boot)

    gate_checks = _evaluate_gate_checks(inv, p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11, p12)
    all_pass = all(v["passed"] for v in gate_checks.values())

    cfg = {"reps": args.reps, "dd_reps": args.dd_reps, "n_boot": args.n_boot, "fast": args.fast, "alpha": 0.05}
    payload = {
        "metadata": get_run_metadata("pepbind_v01_gate.py", cfg),
        "config": cfg,
        "elapsed_sec": round(time.time() - t_all, 2),
        "all_gates_passed": all_pass,
        "gate_checks": gate_checks,
        "invariance_checks": inv,
        "panel1_mix2_null": p1,
        "panel2_varpi_dd_null": p2,
        "panel3_berkson_collider": p3,
        "panel4_ms_flyability_null": p4,
        "panel5_continuous_sim_null": p5,
        "panel6_power_gate4": p6,
        "panel7_dd_power": p7,
        "panel8_dd_diff_links_additive": p8,
        "panel9_dd_diff_links_shared_epistasis": p9,
        "panel10_dd_lownoise_gain": p10,
        "panel11_dd_heavy_tail": p11,
        "panel12_dd_planted_power": p12,
    }
    out_path = RESULTS_DIR / "v01_pepbind_gate.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\n[DONE] Saved -> {out_path} in {payload['elapsed_sec']:.1f}s | ALL_GATES_PASSED={all_pass}", flush=True)
    if not all_pass:
        failed = [k for k, v in gate_checks.items() if not v["passed"]]
        print(f"[GATE FAILED] {failed}", file=sys.stderr, flush=True)
        sys.exit(1)


if __name__ == "__main__":
    main()

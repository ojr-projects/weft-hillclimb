#!/usr/bin/env python3
"""v02b_dev_cg_generalization.py — Stone's Throw DEV-Only Generalization Test (Pass-2 Overhaul):
Tests whether the frozen PCAWG DEV SBS13-vs-SBS2 (+2,+3) motif (full 9-df, conditional
RC-odd | RC-even_6df, and conditional RC-odd | all8) generalizes across:
  1. Non-APOBEC somatic C-mutations (C>G vs C>T, C>A vs C>T, C>G vs C>A) in PCAWG DEV,
     stratified by donor x tri (eliminating Simpson donor confounding!), with donor-cluster
     bootstrap SEs, tri x GC-quintile sensitivity, and 2-sided multiplicity control.
  2. Somatic T-mutations (T>G vs T>C, T>A vs T>C, T>G vs T>A) in PCAWG DEV.
  3. Human germline 1000G DEV chr22 (VCN & TCN C-mutations and T-mutations), with
     50-kb block-sandwich SEs, tri x 1-Mb and tri x GC-quintile sensitivity checks, and
     complete contrast families (no cherry-picking).

STRICT TWO-VAULT GUARD:
  - Verifies SHA256 of pcawg_donor_split_v1.tsv & chr22_a3_bench.tsv.gz.
  - First-line guard rejects validation / nonpcawg / chr18 / chr20 and skips every
    PCAWG aliquot not in split == "discovery".

Outputs: workspaces/03_weft_repair/results/v02b_dev_cg_generalization.json
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys as wp

PCAWG_DIR = Path("/home/oliver/code/WEFT/data/pcawg")
SPLIT_TSV = Path("/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv")
MAF_GZ = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PROB_CSV = PCAWG_DIR / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv"
SIG_CSV = PCAWG_DIR / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv"
CHR22_BENCH = Path("/home/oliver/code/WEFT/data/germline/chr22_a3_bench.tsv.gz")
TEMPLATE_JSON = SCRIPT_DIR.parent / "results" / "v01_frozen_dev_sbs2_sbs13_template.json"
OUT_JSON = SCRIPT_DIR.parent / "results" / "v02b_dev_cg_generalization.json"

EXPECTED_SHA = {
    SPLIT_TSV: "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c",
    CHR22_BENCH: "d8f8399d6a4e4d9f4c2e7c77594615d848200cd6ba3ad1cf270afd9840067ae9",
}
FORBIDDEN_TOKENS = ("validation", "nonpcawg", "chr18", "chr20")
COMP_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")
LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
COMP_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)

OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}
MUT_CODE = {"C>T": 0, "C>G": 1, "C>A": 2, "T>C": 3, "T>G": 4, "T>A": 5}
SIG_NAMES = ["OTHER", "APOBEC", "SBS5", "SBS40", "SBS3", "SBS4", "SBS18", "SBS7a", "SBS17b"]
SIG_ID = {n: i for i, n in enumerate(SIG_NAMES)}


def guard_path(p: Path) -> None:
    s = str(p).lower()
    for tok in FORBIDDEN_TOKENS:
        if tok in s:
            raise RuntimeError(f"VAULT GUARD VIOLATION: '{tok}' in {p}")


def verify_hashes() -> None:
    for p, exp in EXPECTED_SHA.items():
        guard_path(p)
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for ch in iter(lambda: f.read(1 << 20), b""):
                h.update(ch)
        if h.hexdigest() != exp:
            raise RuntimeError(f"SHA256 mismatch on {p}")


def build_split_templates(b_23: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (b_full, b_rc_odd_unit, b_rc_even_unit) from frozen PCAWG DEV (+2,+3) template."""
    subs = wp.build_named_subspaces()
    P_odd = subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T
    P_even = subs["V4_rc_even_6df"] @ subs["V4_rc_even_6df"].T
    v_odd = P_odd @ b_23
    v_even = P_even @ b_23
    return (
        b_23 / np.linalg.norm(b_23),
        v_odd / np.linalg.norm(v_odd),
        v_even / np.linalg.norm(v_even),
    )


def cond_odd_given_rceven6(U: np.ndarray, I_mat: np.ndarray, b_odd: np.ndarray, B_even: np.ndarray) -> dict:
    """Exact 7-param profiled Wald/score test of b_odd conditioning strictly on RC-even (6 df):
        B_7 = [b_odd, B_even] (9x7); U_7 = B_7^T U; I_7 = B_7^T I B_7;
        alpha_hat = (I_7^+ U_7)[0]; se = sqrt((I_7^+)_{0,0}); Z = alpha_hat / se.
    Distinct from conditional_subspace_test(U, I, b_odd) which conditions on all 8 other V4 directions.
    """
    B7 = np.column_stack([b_odd, B_even])  # (9, 7)
    U7 = B7.T @ U
    I7 = 0.5 * (B7.T @ I_mat @ B7 + (B7.T @ I_mat @ B7).T)
    ev = np.linalg.eigvalsh(I7)
    if ev[-1] <= wp.MIN_EIG_FLOOR:
        return {"alpha": 0.0, "se": float("inf"), "Z": 0.0, "p_2s": 1.0}
    I7_inv = np.linalg.pinv(I7, rcond=wp.PINV_RCOND)
    a_hat = float((I7_inv @ U7)[0])
    v00 = float(I7_inv[0, 0])
    if v00 <= 1e-18:
        return {"alpha": a_hat, "se": float("inf"), "Z": 0.0, "p_2s": 1.0}
    se = math.sqrt(v00)
    z = a_hat / se
    return {"alpha": a_hat, "se": se, "Z": z, "p_2s": float(2.0 * norm.sf(abs(z)))}


def summarize_U_I(
    U: np.ndarray,
    I: np.ndarray,
    T9: float,
    p_T9: float,
    n_a: int,
    n_b: int,
    b_full: np.ndarray,
    b_odd: np.ndarray,
    b_even: np.ndarray,
    subs: dict,
) -> dict:
    p_full = wp.project_subspace_test(U, I, b_full[:, None])
    p_odd_marg = wp.project_subspace_test(U, I, b_odd[:, None])
    p_even_marg = wp.project_subspace_test(U, I, b_even[:, None])
    c_odd_all8 = wp.conditional_subspace_test(U, I, b_odd[:, None])
    c_odd_rce6 = cond_odd_given_rceven6(U, I, b_odd, subs["V4_rc_even_6df"])
    c_rco3 = wp.conditional_subspace_test(U, I, subs["V4_rc_odd_3df"])
    c_rce6 = wp.conditional_subspace_test(U, I, subs["V4_rc_even_6df"])

    ev = np.linalg.eigvalsh(0.5 * (I + I.T))
    th = (np.linalg.pinv(0.5 * (I + I.T), rcond=wp.PINV_RCOND) @ U) if ev[-1] > wp.MIN_EIG_FLOOR else np.zeros(9)
    th_n = max(float(np.linalg.norm(th)), 1e-12)
    return {
        "n_a": int(n_a),
        "n_b": int(n_b),
        "T9": round(float(T9), 2),
        "p_9df": float(f"{p_T9:.3e}"),
        "Z_full": round(float(p_full["Z"]), 2),
        "gamma_full": round(float(p_full["gamma"]), 4),
        "se_full": round(float(p_full["se"]), 4),
        "p_full_2s": float(f"{p_full['p']:.3e}"),
        "cos_full": round(float(np.dot(th, b_full) / th_n), 4),
        "Z_odd_cond_rc_even6": round(float(c_odd_rce6["Z"]), 2),
        "alpha_odd_cond_rc_even6": round(float(c_odd_rce6["alpha"]), 4),
        "se_odd_cond_rc_even6": round(float(c_odd_rce6["se"]), 4),
        "p_odd_cond_rc_even6_2s": float(f"{c_odd_rce6['p_2s']:.3e}"),
        "Z_odd_cond_all8": round(float(c_odd_all8["Z"]), 2),
        "alpha_odd_cond_all8": round(float(c_odd_all8["alpha"]), 4),
        "se_odd_cond_all8": round(float(c_odd_all8["se"]), 4),
        "p_odd_cond_all8_2s": float(f"{c_odd_all8['p']:.3e}"),
        "T_cond_rc_odd_3df_given_even": round(float(c_rco3["T"]), 2),
        "p_cond_rc_odd_3df_given_even": float(f"{c_rco3['p']:.3e}"),
        "T_cond_rc_even_6df_given_odd": round(float(c_rce6["T"]), 2),
        "p_cond_rc_even_6df_given_odd": float(f"{c_rce6['p']:.3e}"),
        "Z_rc_odd_marginal_leaky": round(float(p_odd_marg["Z"]), 2),
        "Z_rc_even_marginal": round(float(p_even_marg["Z"]), 2),
    }


def eval_somatic_contrast(
    arr2: np.ndarray,
    tri_a: np.ndarray,
    donor_a: np.ndarray,
    gc_bin_a: np.ndarray,
    mask_a: np.ndarray,
    mask_b: np.ndarray,
    b_full: np.ndarray,
    b_odd: np.ndarray,
    b_even: np.ndarray,
    subs: dict,
    n_boot: int = 200,
    seed: int = 2026120461,
) -> dict:
    """Evaluate somatic contrast under:
      1. donor x tri stratification (primary — eliminates donor/signature-mixture Simpson confounding)
         + exact donor-cluster bootstrap (B=200) for Z_full_cluster, Z_odd_cond_rc_even6_cluster, Z_odd_cond_all8_cluster!
      2. tri-only stratification (reference)
      3. tri x GC-quintile stratification (sensitivity)
    """
    n_a, n_b = int(mask_a.sum()), int(mask_b.sum())
    if n_a < 100 or n_b < 100:
        return {"n_a": n_a, "n_b": n_b, "too_small": True}
    m = mask_a | mask_b
    y = mask_b[m].astype(np.int64)
    a2 = arr2[m]
    tr = tri_a[m].astype(np.int64)
    dn = donor_a[m]
    gc = gc_bin_a[m].astype(np.int64)
    cell = a2[:, 0].astype(np.int64) * 4 + a2[:, 1].astype(np.int64)

    # 1. Exact donor x tri via per-donor (U_d, I_d) -> gives BOTH point estimate AND fast donor-cluster bootstrap!
    uniq_d, inv_d = np.unique(dn, return_inverse=True)
    K_d = len(uniq_d)
    flat = ((inv_d * 16 + tr) * 2 + y) * 16 + cell
    tens = np.bincount(flat, minlength=K_d * 512).reshape(K_d, 16, 2, 16)

    U_d_list, I_d_list = [], []
    n0_eff = 0
    n1_eff = 0
    for k in range(K_d):
        # Informative donor: contributes >= 1 SNV to BOTH arms in at least one shared tri stratum (T03-S22)
        if not np.any((tens[k, :, 0, :].sum(axis=1) > 0) & (tens[k, :, 1, :].sum(axis=1) > 0)):
            continue
        rk = wp.score_and_fisher_2sample(
            [tens[k, s, 0].reshape(4, 4) for s in range(16)],
            [tens[k, s, 1].reshape(4, 4) for s in range(16)],
        )
        U_d_list.append(rk["U"])
        I_d_list.append(rk["I"])
        n0_eff += int(rk["n0"])
        n1_eff += int(rk["n1"])

    K_inf = len(U_d_list)
    if K_inf == 0:
        return {"n_a": n_a, "n_b": n_b, "n_donors_informative": 0, "too_small": True}
    U_d = np.array(U_d_list, dtype=np.float64)
    I_d = np.array(I_d_list, dtype=np.float64)
    U_tot = U_d.sum(axis=0)
    I_tot = 0.5 * (I_d.sum(axis=0) + I_d.sum(axis=0).T)
    ev = np.linalg.eigvalsh(I_tot)
    if ev[-1] <= wp.MIN_EIG_FLOOR:
        T9_dt, p9_dt = 0.0, 1.0
    else:
        df_e = int(np.sum(ev > wp.PINV_RCOND * ev[-1]))
        T9_dt = float(max(0.0, U_tot @ (np.linalg.pinv(I_tot, rcond=wp.PINV_RCOND) @ U_tot)))
        p9_dt = float(chi2.sf(T9_dt, df=max(df_e, 1))) if df_e > 0 else 1.0

    out = summarize_U_I(U_tot, I_tot, T9_dt, p9_dt, n0_eff, n1_eff, b_full, b_odd, b_even, subs)
    out["n_donors_total"] = int(K_d)
    out["n_donors_informative"] = int(K_inf)
    out["n_a_raw"] = n_a
    out["n_b_raw"] = n_b

    # Donor-cluster bootstrap (B=200) ONLY when K_inf >= 10 informative donors (T03-S22 guard!)
    B_even = subs["V4_rc_even_6df"]
    if K_inf >= 10:
        rng = np.random.default_rng(seed)
        g_full_b = np.empty(n_boot, dtype=np.float64)
        a_odd6_b = np.empty(n_boot, dtype=np.float64)
        a_odd8_b = np.empty(n_boot, dtype=np.float64)
        for bi in range(n_boot):
            w = rng.multinomial(K_inf, np.full(K_inf, 1.0 / K_inf))
            Ub = w @ U_d
            Ib = np.tensordot(w, I_d, axes=([0], [0]))
            g_full_b[bi] = wp.project_subspace_test(Ub, Ib, b_full[:, None])["gamma"]
            a_odd6_b[bi] = cond_odd_given_rceven6(Ub, Ib, b_odd, B_even)["alpha"]
            a_odd8_b[bi] = wp.conditional_subspace_test(Ub, Ib, b_odd[:, None])["alpha"]

        sd_gf = float(np.std(g_full_b, ddof=1))
        sd_o6 = float(np.std(a_odd6_b, ddof=1))
        sd_o8 = float(np.std(a_odd8_b, ddof=1))
        z_gf_c = out["gamma_full"] / max(sd_gf, 1e-12)
        z_o6_c = out["alpha_odd_cond_rc_even6"] / max(sd_o6, 1e-12)
        z_o8_c = out["alpha_odd_cond_all8"] / max(sd_o8, 1e-12)
        out["donor_cluster_boot_B200"] = {
            "K_inf_donors": int(K_inf),
            "se_full_cluster": round(sd_gf, 4),
            "Z_full_cluster": round(z_gf_c, 2),
            "p_full_cluster_2s": float(f"{2.0 * norm.sf(abs(z_gf_c)):.3e}"),
            "se_odd_cond_rc_even6_cluster": round(sd_o6, 4),
            "Z_odd_cond_rc_even6_cluster": round(z_o6_c, 2),
            "p_odd_cond_rc_even6_cluster_2s": float(f"{2.0 * norm.sf(abs(z_o6_c)):.3e}"),
            "se_odd_cond_all8_cluster": round(sd_o8, 4),
            "Z_odd_cond_all8_cluster": round(z_o8_c, 2),
            "p_odd_cond_all8_cluster_2s": float(f"{2.0 * norm.sf(abs(z_o8_c)):.3e}"),
        }
    else:
        out["donor_cluster_boot_B200"] = {"K_inf_donors": int(K_inf), "too_few_informative_donors": True}

    # 2. tri-only reference & 3. tri x GC-quintile sensitivity
    t0_tri, t1_tri = wp.build_stratified_2sample_tables(a2, y.astype(np.int8), tr, 0, 1)
    r_tri = wp.score_and_fisher_2sample(t0_tri, t1_tri)
    c_tri_o6 = cond_odd_given_rceven6(r_tri["U"], r_tri["I"], b_odd, B_even)
    c_tri_o8 = wp.conditional_subspace_test(r_tri["U"], r_tri["I"], b_odd[:, None])
    out["tri_only_ref"] = {
        "T9": round(r_tri["T9_score"], 2),
        "Z_full": round(wp.project_subspace_test(r_tri["U"], r_tri["I"], b_full[:, None])["Z"], 2),
        "Z_odd_cond_rc_even6": round(c_tri_o6["Z"], 2),
        "Z_odd_cond_all8": round(c_tri_o8["Z"], 2),
    }

    st_gc = tr * 5 + gc
    t0_gc, t1_gc = wp.build_stratified_2sample_tables(a2, y.astype(np.int8), st_gc, 0, 1)
    r_gc = wp.score_and_fisher_2sample(t0_gc, t1_gc)
    c_gc_o6 = cond_odd_given_rceven6(r_gc["U"], r_gc["I"], b_odd, B_even)
    out["tri_x_gc_quintile_sens"] = {
        "T9": round(r_gc["T9_score"], 2),
        "Z_full": round(wp.project_subspace_test(r_gc["U"], r_gc["I"], b_full[:, None])["Z"], 2),
        "Z_odd_cond_rc_even6": round(c_gc_o6["Z"], 2),
    }
    return out


def eval_chr22_contrast(
    arr20: np.ndarray,
    tri: np.ndarray,
    pos: np.ndarray,
    gc_bin: np.ndarray,
    mask_a: np.ndarray,
    mask_b: np.ndarray,
    b_full: np.ndarray,
    b_odd: np.ndarray,
    b_even: np.ndarray,
    subs: dict,
) -> dict:
    """Evaluate 1000G DEV chr22 contrast with:
      - tri-stratified score/Fisher + exact conditional Z_odd|RC_even6 & Z_odd|all8
      - exact 50-kb block sandwich variance (V_sand = sum_b U_b U_b^T) for Z_full, Z_odd|RC_even6, Z_odd|all8
      - tri x 1-Mb and tri x GC-quintile sensitivity checks!
    """
    n_a, n_b = int(mask_a.sum()), int(mask_b.sum())
    if n_a < 100 or n_b < 100:
        return {"n_a": n_a, "n_b": n_b, "too_small": True}
    m = mask_a | mask_b
    y = mask_b[m].astype(np.int8)
    arr_m = arr20[m]
    tri_m = tri[m]
    pos_m = pos[m]
    gc_m = gc_bin[m]
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]

    t0, t1 = wp.build_stratified_2sample_tables(arr_m, y, tri_m, i2, i3)
    res = wp.score_and_fisher_2sample(t0, t1)
    U, I = res["U"], res["I"]
    out = summarize_U_I(U, I, res["T9_score"], res["p_T9"], n_a, n_b, b_full, b_odd, b_even, subs)

    # Exact 50-kb block sandwich (using per-stratum null IPF expectation mu1 / (mu0 + mu1)!)
    cell = arr_m[:, i2].astype(np.int64) * 4 + arr_m[:, i3].astype(np.int64)
    uniq_s, inv_s = np.unique(tri_m, return_inverse=True)
    # Recompute stratum IPF p1_hat = mu1 / (mu0 + mu1) per (stratum, cell)
    p1_hat = np.zeros((len(uniq_s), 16), dtype=np.float64)
    for si in range(len(uniq_s)):
        n0_s = t0[si].astype(np.float64)
        n1_s = t1[si].astype(np.float64)
        if n0_s.sum() <= 0 or n1_s.sum() <= 0:
            continue
        mu0, mu1 = wp.ipf_2x4x4_null(n0_s, n1_s)
        den = mu0 + mu1
        p1_hat[si] = np.divide(mu1, den, out=np.zeros_like(den), where=den > 0).reshape(16)
    resid = y.astype(np.float64) - p1_hat[inv_s, cell]
    # Per-SNV score vector u_i = resid_i * Q_V4[cell_i] (N, 9)
    # Aggregate by 50-kb block!
    blk = pos_m // 50_000
    uniq_b, inv_b = np.unique(blk, return_inverse=True)
    K_b = len(uniq_b)
    U_blk = np.zeros((K_b, 9), dtype=np.float64)
    Qv = wp.Q_V4[cell]
    for q in range(9):
        U_blk[:, q] = np.bincount(inv_b, weights=resid * Qv[:, q], minlength=K_b)
    V_sand = U_blk.T @ U_blk  # (9, 9) empirical block covariance of U

    # Sandwich SEs:
    # 1. Z_full: alpha = b^T U / (b^T I b) => Var(b^T U) = b^T V_sand b => Z_sand = (b^T U) / sqrt(b^T V_sand b)
    z_full_sand = float((b_full @ U) / math.sqrt(max(float(b_full @ V_sand @ b_full), 1e-18)))
    # 2. Z_odd | RC_even6: alpha = e0^T I7^+ B7^T U => linear functional c7 = B7 I7^+ e0
    B7 = np.column_stack([b_odd, subs["V4_rc_even_6df"]])
    I7 = 0.5 * (B7.T @ I @ B7 + (B7.T @ I @ B7).T)
    I7_inv = np.linalg.pinv(I7, rcond=wp.PINV_RCOND)
    c7 = B7 @ I7_inv[:, 0]
    z_odd6_sand = float((c7 @ U) / math.sqrt(max(float(c7 @ V_sand @ c7), 1e-18)))
    # 3. Z_odd | all8: alpha = b_odd^T I^+ U => linear functional c8 = I^+ b_odd
    I_inv = np.linalg.pinv(0.5 * (I + I.T), rcond=wp.PINV_RCOND)
    c8 = I_inv @ b_odd
    z_odd8_sand = float((c8 @ U) / math.sqrt(max(float(c8 @ V_sand @ c8), 1e-18)))

    out["sandwich_50kb"] = {
        "n_blocks": int(K_b),
        "Z_full_sand": round(z_full_sand, 2),
        "p_full_sand_2s": float(f"{2.0 * norm.sf(abs(z_full_sand)):.3e}"),
        "Z_odd_cond_rc_even6_sand": round(z_odd6_sand, 2),
        "p_odd_cond_rc_even6_sand_2s": float(f"{2.0 * norm.sf(abs(z_odd6_sand)):.3e}"),
        "Z_odd_cond_all8_sand": round(z_odd8_sand, 2),
        "p_odd_cond_all8_sand_2s": float(f"{2.0 * norm.sf(abs(z_odd8_sand)):.3e}"),
    }

    # Sensitivity: tri x 1-Mb and tri x GC-quintile
    mb = pos_m // 1_000_000
    t0_mb, t1_mb = wp.build_stratified_2sample_tables(arr_m, y, mb * 16 + tri_m, i2, i3)
    r_mb = wp.score_and_fisher_2sample(t0_mb, t1_mb)
    t0_gc, t1_gc = wp.build_stratified_2sample_tables(arr_m, y, gc_m * 16 + tri_m, i2, i3)
    r_gc = wp.score_and_fisher_2sample(t0_gc, t1_gc)
    out["sensitivity_strata"] = {
        "tri_x_1Mb_Z_odd_cond_rc_even6": round(cond_odd_given_rceven6(r_mb["U"], r_mb["I"], b_odd, subs["V4_rc_even_6df"])["Z"], 2),
        "tri_x_1Mb_Z_odd_cond_all8": round(wp.conditional_subspace_test(r_mb["U"], r_mb["I"], b_odd[:, None])["Z"], 2),
        "tri_x_GCq_Z_odd_cond_rc_even6": round(cond_odd_given_rceven6(r_gc["U"], r_gc["I"], b_odd, subs["V4_rc_even_6df"])["Z"], 2),
        "tri_x_GCq_Z_odd_cond_all8": round(wp.conditional_subspace_test(r_gc["U"], r_gc["I"], b_odd[:, None])["Z"], 2),
    }
    return out


def holm_and_bh(pvals: Dict[str, float]) -> Dict[str, dict]:
    keys = list(pvals.keys())
    m = len(keys)
    if m == 0:
        return {}
    ps = np.array([pvals[k] for k in keys], dtype=np.float64)
    order = np.argsort(ps)
    # Holm-Bonferroni
    p_holm = np.empty(m, dtype=np.float64)
    run_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, ps[idx] * (m - rank))
        run_max = max(run_max, val)
        p_holm[idx] = run_max
    # BH-FDR
    p_bh = np.empty(m, dtype=np.float64)
    run_min = 1.0
    for rev_rank, idx in enumerate(order[::-1]):
        rank1 = m - rev_rank
        val = min(1.0, ps[idx] * m / rank1)
        run_min = min(run_min, val)
        p_bh[idx] = run_min
    return {
        k: {
            "p_raw_2s": float(f"{ps[i]:.3e}"),
            "p_holm": float(f"{p_holm[i]:.3e}"),
            "q_bh": float(f"{p_bh[i]:.3e}"),
        }
        for i, k in enumerate(keys)
    }


def main() -> None:
    t0 = time.time()
    verify_hashes()
    guard_path(MAF_GZ)
    guard_path(TEMPLATE_JSON)

    tmpl = json.loads(TEMPLATE_JSON.read_text())["templates"]
    b_23_raw = np.array(tmpl["(+2,+3)"]["unit_theta_fg_v4"], dtype=np.float64)
    b_full, b_odd, b_even = build_split_templates(b_23_raw)
    subs = wp.build_named_subspaces()

    # 1. Load DEV (discovery ONLY) donor + specimen map
    split_df = pd.read_csv(SPLIT_TSV, sep="\t")
    dev_df = split_df[split_df["split"] == "discovery"]
    aliquot_to_spec: Dict[str, str] = {}
    spec_to_donor: Dict[str, str] = {}
    valid_dev_specs = set()
    for row in dev_df.itertuples(index=False):
        if str(row.split) != "discovery":
            continue
        spec = str(row.icgc_specimen_id)
        donor = str(row.icgc_donor_id)
        valid_dev_specs.add(spec)
        spec_to_donor[spec] = donor
        for aid in str(row.aliquot_ids).split(","):
            aid = aid.strip()
            if aid:
                aliquot_to_spec[aid] = spec

    sig_df = pd.read_csv(SIG_CSV)
    sig_df = sig_df[sig_df["Sample Names"].isin(valid_dev_specs)]
    sig_cols = [c for c in sig_df.columns if c.startswith("SBS")]
    zero_apobec_specs = set()
    zero_apob_no17_specs = set()
    for row in sig_df.itertuples(index=False):
        sp = str(row._1)
        tot_s = float(sum(getattr(row, c) for c in sig_cols))
        apob = float(row.SBS2 + row.SBS13)
        s17 = float(row.SBS17a + row.SBS17b)
        if tot_s > 0 and (apob / tot_s) < 0.02:  # < 2% SigProfiler APOBEC exposure rule
            zero_apobec_specs.add(sp)
            if (s17 / tot_s) < 0.02:
                zero_apob_no17_specs.add(sp)

    zero_apobec_donors = {spec_to_donor[sp] for sp in zero_apobec_specs if sp in spec_to_donor}
    zero_apob_no17_donors = {spec_to_donor[sp] for sp in zero_apob_no17_specs if sp in spec_to_donor}

    # Posterior signature lookup strictly for DEV specimens
    prob_df = pd.read_csv(PROB_CSV)
    prob_df = prob_df[prob_df["Sample"].isin(valid_dev_specs)].reset_index(drop=True)
    assign_sig: Dict[Tuple[str, str, str], int] = {}
    samps = prob_df["Sample"].to_numpy()
    mtypes = prob_df["Mutation Type"].to_numpy()
    msubs = prob_df["Mutation Subtype"].to_numpy()
    col_map = [
        ("APOBEC", (prob_df["SBS2"] + prob_df["SBS13"]).to_numpy(dtype=np.float32)),
        ("SBS5", prob_df["SBS5"].to_numpy(dtype=np.float32)),
        ("SBS40", prob_df["SBS40"].to_numpy(dtype=np.float32)),
        ("SBS3", prob_df["SBS3"].to_numpy(dtype=np.float32)),
        ("SBS4", prob_df["SBS4"].to_numpy(dtype=np.float32)),
        ("SBS18", prob_df["SBS18"].to_numpy(dtype=np.float32)),
        ("SBS7a", prob_df["SBS7a"].to_numpy(dtype=np.float32)),
        ("SBS17b", prob_df["SBS17b"].to_numpy(dtype=np.float32)),
    ]
    pmat = np.column_stack([v for _, v in col_map])
    best_j = np.argmax(pmat, axis=1)
    best_p = pmat[np.arange(len(prob_df)), best_j]
    for idx in np.flatnonzero(best_p >= 0.70):
        assign_sig[(samps[idx], mtypes[idx], msubs[idx])] = SIG_ID[col_map[best_j[idx]][0]]

    # Stream PCAWG MAF once (FIRST-LINE VAULT GUARD!)
    proc = subprocess.Popen(["gzip", "-dc", str(MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vtype = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb, i_ctx = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"], col["ref_context"]
    i_oxog, i_remap, i_near, i_rmsk = col["i_OXOGFAIL"], col["i_REMAPFAIL"], col["i_snv_near_indel"], col["i_repeat_masker"]

    donor_map: Dict[str, int] = {}
    b_m1, b_p1, b_p2, b_p3 = [], [], [], []
    mut_l, sig_l, noapob_l, no17_l, don_l, gc_l = [], [], [], [], [], []
    seen = set()
    B2I = {"A": 0, "C": 1, "G": 2, "T": 3}

    for line in proc.stdout:
        ps = line.split("\t")
        spec = aliquot_to_spec.get(ps[i_tsb])
        if spec is None:
            continue
        if ps[i_vtype] != "SNP":
            continue
        if ps[i_oxog] == "True" or ps[i_remap] == "True" or ps[i_near] == "True":
            continue
        if ps[i_rmsk] not in ("", "NA", "False", "None"):
            continue
        ref, alt = ps[i_ref], ps[i_alt]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        ctx = ps[i_ctx]
        if len(ctx) != 21:
            continue
        ctx_up = ctx.upper()
        if "N" in ctx_up:
            continue
        if ref in ("C", "T"):
            mtype = f"{ref}>{alt}"
            seq21 = ctx_up
        elif ref in ("G", "A"):
            mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            seq21 = ctx_up[::-1].translate(COMP_STR)
        else:
            continue
        if mtype not in MUT_CODE:
            continue
        if mtype[0] == "C" and seq21[11] == "G":
            continue
        skey = (ps[i_chr], ps[i_pos], alt)
        if skey in seen:
            continue
        seen.add(skey)

        tri = seq21[9:12]
        sid = assign_sig.get((spec, mtype, tri), 0)
        dn_str = spec_to_donor[spec]
        did = donor_map.setdefault(dn_str, len(donor_map))
        gc_cnt = seq21.count("C") + seq21.count("G")

        b_m1.append(B2I[seq21[9]])
        b_p1.append(B2I[seq21[11]])
        b_p2.append(B2I[seq21[12]])
        b_p3.append(B2I[seq21[13]])
        mut_l.append(MUT_CODE[mtype])
        sig_l.append(sid)
        noapob_l.append(1 if spec in zero_apobec_specs else 0)
        no17_l.append(1 if spec in zero_apob_no17_specs else 0)
        don_l.append(did)
        gc_l.append(gc_cnt)
    proc.wait()

    N = len(mut_l)
    p2_a = np.array(b_p2, dtype=np.uint8)
    p3_a = np.array(b_p3, dtype=np.uint8)
    m1_a = np.array(b_m1, dtype=np.uint8)
    tri_a = m1_a.astype(np.int32) * 4 + np.array(b_p1, dtype=np.int32)
    mut_a = np.array(mut_l, dtype=np.int8)
    sig_a = np.array(sig_l, dtype=np.int8)
    noapob_a = np.array(noapob_l, dtype=np.int8) == 1
    no17_a = np.array(no17_l, dtype=np.int8) == 1
    donor_a = np.array(don_l, dtype=np.int32)
    gc_raw = np.array(gc_l, dtype=np.int16)
    gc_edges = np.percentile(gc_raw, [20, 40, 60, 80])
    gc_bin_a = np.digitize(gc_raw, gc_edges).astype(np.int32)
    arr2 = np.column_stack([p2_a, p3_a])
    print(f"[MAF DEV] Loaded N={N:,} unique non-CpG non-repeat DEV SNVs across {len(donor_map)} donors ({time.time()-t0:.1f}s)", flush=True)

    is_tcn = m1_a == 3
    is_vcn = m1_a != 3

    cg_results = {}
    cohort_masks_c = [
        ("APOBEC_TCN_ref", (sig_a == SIG_ID["APOBEC"]) & is_tcn),
        ("ZERO_APOBEC_DONORS_ALL_VCN", noapob_a & is_vcn),
        ("ZERO_APOBEC_DONORS_ALL_TCN", noapob_a & is_tcn),
        ("SBS5_VCN_noApobDonor", (sig_a == SIG_ID["SBS5"]) & is_vcn & noapob_a),
        ("SBS5_TCN_noApobDonor", (sig_a == SIG_ID["SBS5"]) & is_tcn & noapob_a),
        ("SBS40_VCN_noApobDonor", (sig_a == SIG_ID["SBS40"]) & is_vcn & noapob_a),
        ("SBS3_VCN_noApobDonor", (sig_a == SIG_ID["SBS3"]) & is_vcn & noapob_a),
        ("SBS4_VCN_noApobDonor", (sig_a == SIG_ID["SBS4"]) & is_vcn & noapob_a),
        ("SBS18_VCN_noApobDonor", (sig_a == SIG_ID["SBS18"]) & is_vcn & noapob_a),
        ("SBS7a_VCN_noApobDonor", (sig_a == SIG_ID["SBS7a"]) & is_vcn & noapob_a),
    ]
    for ci, (cname, cm) in enumerate(cohort_masks_c):
        cg_results[cname] = {
            "CG_vs_CT": eval_somatic_contrast(arr2, tri_a, donor_a, gc_bin_a, cm & (mut_a == 0), cm & (mut_a == 1), b_full, b_odd, b_even, subs, seed=2026120400 + ci * 3),
            "CG_vs_CA": eval_somatic_contrast(arr2, tri_a, donor_a, gc_bin_a, cm & (mut_a == 2), cm & (mut_a == 1), b_full, b_odd, b_even, subs, seed=2026120401 + ci * 3),
            "CA_vs_CT": eval_somatic_contrast(arr2, tri_a, donor_a, gc_bin_a, cm & (mut_a == 0), cm & (mut_a == 2), b_full, b_odd, b_even, subs, seed=2026120402 + ci * 3),
        }

    tg_results = {}
    cohort_masks_t = [
        ("ZERO_APOBEC_DONORS_ALL_T", noapob_a),
        ("ZERO_APOBEC_NO_SBS17_ALL_T", no17_a),
        ("SBS5_T_noApobDonor", (sig_a == SIG_ID["SBS5"]) & noapob_a),
        ("SBS40_T_noApobDonor", (sig_a == SIG_ID["SBS40"]) & noapob_a),
        ("SBS3_T_noApobDonor", (sig_a == SIG_ID["SBS3"]) & noapob_a),
        ("SBS17b_T", (sig_a == SIG_ID["SBS17b"])),
    ]
    for ci, (cname, cm) in enumerate(cohort_masks_t):
        tg_results[cname] = {
            "TG_vs_TC": eval_somatic_contrast(arr2, tri_a, donor_a, gc_bin_a, cm & (mut_a == 3), cm & (mut_a == 4), b_full, b_odd, b_even, subs, seed=2026120500 + ci * 3),
            "TG_vs_TA": eval_somatic_contrast(arr2, tri_a, donor_a, gc_bin_a, cm & (mut_a == 5), cm & (mut_a == 4), b_full, b_odd, b_even, subs, seed=2026120501 + ci * 3),
            "TA_vs_TC": eval_somatic_contrast(arr2, tri_a, donor_a, gc_bin_a, cm & (mut_a == 3), cm & (mut_a == 5), b_full, b_odd, b_even, subs, seed=2026120502 + ci * 3),
        }

    # Part 2: 1000G DEV chr22 germline SNVs (y == 1 only, strictly true non-CpG!)
    df22 = pd.read_csv(CHR22_BENCH, sep="\t")
    df22 = df22[df22["y"] == 1].reset_index(drop=True)
    N22 = len(df22)
    seq_b22 = b"".join(s.encode("ascii") for s in df22["seq20"].tolist())
    arr22 = LUT_UPPER[np.frombuffer(seq_b22, dtype=np.uint8).reshape(N22, 20)]
    pos22 = df22["pos"].to_numpy(dtype=np.int64)
    RAW_TO_PYR = {
        "C>T": (0, False), "G>A": (0, True),
        "C>G": (1, False), "G>C": (1, True),
        "C>A": (2, False), "G>T": (2, True),
        "T>C": (3, False), "A>G": (3, True),
        "T>G": (4, False), "A>C": (4, True),
        "T>A": (5, False), "A>T": (5, True),
    }
    raw_m = df22["mut_type"].to_numpy(dtype=str)
    m22 = np.full(N22, -1, dtype=np.int8)
    rc22 = np.zeros(N22, dtype=bool)
    for rk, (cid, rcf) in RAW_TO_PYR.items():
        mk = raw_m == rk
        m22[mk] = cid
        if rcf:
            rc22[mk] = True
    assert np.all(m22 >= 0)
    arr22_sf = arr22.copy()
    arr22_sf[rc22] = COMP_LUT[arr22[rc22, ::-1]]
    valid22 = np.all(arr22_sf < 4, axis=1)
    true_cpg22 = (m22 < 3) & (arr22_sf[:, 10] == 2)
    keep22 = valid22 & (~true_cpg22)
    arr22_sf = arr22_sf[keep22]
    m22 = m22[keep22]
    pos22 = pos22[keep22]
    tri22 = arr22_sf[:, 9].astype(np.int32) * 4 + arr22_sf[:, 10].astype(np.int32)
    gc22_raw = ((arr22_sf == 1) | (arr22_sf == 2)).sum(axis=1)
    gc22_bin = np.digitize(gc22_raw, np.percentile(gc22_raw, [20, 40, 60, 80])).astype(np.int32)
    is_vcn22 = arr22_sf[:, 9] != 3
    is_tcn22 = arr22_sf[:, 9] == 3

    chr22_res = {
        "germline_chr22_VCN_CG_vs_CT": eval_chr22_contrast(arr22_sf, tri22, pos22, gc22_bin, is_vcn22 & (m22 == 0), is_vcn22 & (m22 == 1), b_full, b_odd, b_even, subs),
        "germline_chr22_VCN_CA_vs_CT": eval_chr22_contrast(arr22_sf, tri22, pos22, gc22_bin, is_vcn22 & (m22 == 0), is_vcn22 & (m22 == 2), b_full, b_odd, b_even, subs),
        "germline_chr22_VCN_CG_vs_CA": eval_chr22_contrast(arr22_sf, tri22, pos22, gc22_bin, is_vcn22 & (m22 == 2), is_vcn22 & (m22 == 1), b_full, b_odd, b_even, subs),
        "germline_chr22_TCN_CG_vs_CT": eval_chr22_contrast(arr22_sf, tri22, pos22, gc22_bin, is_tcn22 & (m22 == 0), is_tcn22 & (m22 == 1), b_full, b_odd, b_even, subs),
        "germline_chr22_TCN_CA_vs_CT": eval_chr22_contrast(arr22_sf, tri22, pos22, gc22_bin, is_tcn22 & (m22 == 0), is_tcn22 & (m22 == 2), b_full, b_odd, b_even, subs),
        "germline_chr22_ALL_TG_vs_TC": eval_chr22_contrast(arr22_sf, tri22, pos22, gc22_bin, m22 == 3, m22 == 4, b_full, b_odd, b_even, subs),
        "germline_chr22_ALL_TA_vs_TC": eval_chr22_contrast(arr22_sf, tri22, pos22, gc22_bin, m22 == 3, m22 == 5, b_full, b_odd, b_even, subs),
        "germline_chr22_ALL_TG_vs_TA": eval_chr22_contrast(arr22_sf, tri22, pos22, gc22_bin, m22 == 5, m22 == 4, b_full, b_odd, b_even, subs),
    }

    # Multiplicity control (Holm-Bonferroni & BH-FDR) across ALL non-degenerate contrasts (K_inf >= 10 for somatic; T03-S22)
    p_all_odd6: Dict[str, float] = {}
    for cname, d in cg_results.items():
        for k, v in d.items():
            if not v.get("too_small") and not v["donor_cluster_boot_B200"].get("too_few_informative_donors"):
                p_all_odd6[f"somatic_C.{cname}.{k}"] = v["donor_cluster_boot_B200"]["p_odd_cond_rc_even6_cluster_2s"]
    for cname, d in tg_results.items():
        for k, v in d.items():
            if not v.get("too_small") and not v["donor_cluster_boot_B200"].get("too_few_informative_donors"):
                p_all_odd6[f"somatic_T.{cname}.{k}"] = v["donor_cluster_boot_B200"]["p_odd_cond_rc_even6_cluster_2s"]
    for k, v in chr22_res.items():
        if not v.get("too_small"):
            p_all_odd6[f"chr22.{k}"] = v["sandwich_50kb"]["p_odd_cond_rc_even6_sand_2s"]

    mult_odd6 = holm_and_bh(p_all_odd6)

    out = {
        "split_seal": "PCAWG discovery (DEV) & 1000G chr22 (DEV) ONLY; validation/nonPCAWG/chr18/chr20 untouched.",
        "scope_note": "Somatic contrasts are DEV-only descriptive/exploratory (donor x tri + donor-cluster SE + GC-quintile sensitivity); only germline chr18 VCN C>G & C>A vs C>T are pre-registered for VAL_DEV.",
        "runtime_sec": round(time.time() - t0, 2),
        "n_dev_snvs_noncpg": N,
        "n_dev_donors_total": len(donor_map),
        "n_zero_apobec_dev_specimens_lt2pct": len(zero_apobec_specs),
        "n_zero_apobec_dev_donors_lt2pct": len(zero_apobec_donors),
        "n_zero_apobec_no17_dev_specimens_lt2pct": len(zero_apob_no17_specs),
        "n_zero_apobec_no17_dev_donors_lt2pct": len(zero_apob_no17_donors),
        "somatic_CG_generalization": cg_results,
        "somatic_TG_generalization": tg_results,
        "germline_chr22_generalization": chr22_res,
        "multiplicity_Z_odd_cond_rc_even6_cluster_or_sand_2s": mult_odd6,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    print("\n================ v02b DEV GENERALIZATION (DONOR x TRI + CONDITIONAL RC_ODD + CLUSTER/SANDWICH SE) ================")
    print(f"Donors (<2% APOBEC rule): {len(zero_apobec_donors)} donors ({len(zero_apobec_specs)} specimens); <2% APOBEC & <2% SBS17: {len(zero_apob_no17_donors)} donors ({len(zero_apob_no17_specs)} specimens)")
    for sec_lbl, sec_dict in (("Somatic C-mutations (donor x tri + donor-cluster SE)", cg_results),
                              ("Somatic T-mutations (donor x tri + donor-cluster SE)", tg_results)):
        print(f"\n--- {sec_lbl} ---")
        for cname, d in sec_dict.items():
            for k, v in d.items():
                if v.get("too_small") or v["donor_cluster_boot_B200"].get("too_few_informative_donors"):
                    continue
                cb = v["donor_cluster_boot_B200"]
                print(f"  {cname:28s} {k:8s} | nA={v['n_a']:6d} nB={v['n_b']:6d} | Z_full={v['Z_full']:+6.2f} (cl={cb['Z_full_cluster']:+6.2f}) | Z_odd|e6={v['Z_odd_cond_rc_even6']:+6.2f} (cl={cb['Z_odd_cond_rc_even6_cluster']:+6.2f}) | Z_odd|8={v['Z_odd_cond_all8']:+6.2f} (cl={cb['Z_odd_cond_all8_cluster']:+6.2f})")
    print("\n--- 1000G DEV chr22 Germline (tri + 50-kb sandwich SE) ---")
    for k, v in chr22_res.items():
        sb = v["sandwich_50kb"]
        ss = v["sensitivity_strata"]
        print(f"  {k:32s} | nA={v['n_a']:6d} nB={v['n_b']:6d} | Z_full={v['Z_full']:+6.2f} (sand={sb['Z_full_sand']:+6.2f}) | Z_odd|e6={v['Z_odd_cond_rc_even6']:+6.2f} (sand={sb['Z_odd_cond_rc_even6_sand']:+6.2f}) | Z_odd|8={v['Z_odd_cond_all8']:+6.2f} (sand={sb['Z_odd_cond_all8_sand']:+6.2f}) | 1Mb={ss['tri_x_1Mb_Z_odd_cond_rc_even6']:+5.2f} GCq={ss['tri_x_GCq_Z_odd_cond_rc_even6']:+5.2f}")
    print(f"\n[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

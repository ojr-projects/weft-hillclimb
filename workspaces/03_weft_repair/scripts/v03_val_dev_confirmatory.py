#!/usr/bin/env python3
"""v03_val_dev_confirmatory.py — Frozen Pre-Registered VAL_DEV Confirmatory Script
(T03-S20 & T03-S21).

STRICT TWO-VAULT GUARD:
  - Default mode (`--split dev`) is a DEV-only dry-run (PCAWG `discovery` + `1000G chr22`).
    It enforces FORBIDDEN_TOKENS = ("validation", "nonpcawg", "chr18", "chr20") on all paths.
  - Confirmatory mode (`--split val_dev --confirm-audit1-go`) runs the IDENTICAL frozen code
    on PCAWG `validation` (911 donors) + `1000G chr18` ONLY, while still hard-blocking
    VAULT_FINAL (`nonpcawg`, `chr20`).

PRE-REGISTERED CONFIRMATORY FAMILIES (Holm-Bonferroni at family-wise alpha = 0.05):
  Family 1 — PCAWG Somatic (5 primary tests, Holm across 5):
    - H1a: Within-donor (donor x tri) SBS13(C>G) vs SBS13(C>A) on (+2,+3) projected onto
           frozen DEV template `b_23_fg`. Few-cluster-valid conservative SE =
           max(se_model, se_wild_cluster_B2000) with t_{K_inf - 1} reference (1-sided > 0),
           plus exact donor-level Rademacher sign-flip permutation p-value. Requires K_inf >= 10.
    - H1b: Within-donor (donor x tri) SBS13(C>A) vs SBS2(C>T) on (+2,+3) non-inferiority /
           upper-bound test H0: gamma >= +0.25 vs H1: gamma < +0.25 using conservative SE
           and t_{K_inf - 1} (1-sided < +0.25). Requires K_inf >= 10.
    - H2a: Within-donor (donor x tri) SBS13(C>G+C>A) vs SBS2(C>T) on (+2,+3) conditional
           T_cond(RC_odd_3df | RC_even_6df) (chi2_3, 1-sided upper).
    - H2b: Within-donor (donor x tri) SBS13(C>G+C>A) vs SBS2(C>T) on (+2,+3) conditional
           T_cond(off_6df | diag_3df) (chi2_6, 1-sided upper).
    - H3:  OK-Seq HeLa_S3 (|RFD| >= 0.25, a-priori FIXED lag_sign = +1) lagging vs leading
           dd on SBS13(C>G) vs SBS2(C>T) (+2,+3) projected onto `b_23_fg`: TOST equivalence
           for |Delta_gamma| < 0.30 (p_TOST = max(p(> -0.30), p(< +0.30))).

  Family 2 — 1000G 30x Germline (4 primary tests, Holm across 4):
    - H4a: Class-stratified non-CpG PASS germline SNVs vs 2:1 local +-500bp repeat-masked
           tri+50bp-GC-matched hg38 controls on (-5,-4): 50-kb block-sandwich
           T_sand(dG+Roll+Twist, 3 df) (chi2_3, 1-sided upper) AND T_cond(RC_even|odd) > T_cond(RC_odd|even).
    - H4b: Same cohort on (-5,-3): 50-kb block-sandwich T9_sand (chi2_9, 1-sided upper)
           AND T_cond(RC_even|odd) > T_cond(RC_odd|even).
    - H5a: Non-CpG PASS germline VCN C>G vs C>T on (+2,+3): 50-kb block-sandwich conditional
           Z_odd | RC_even6 (frozen DEV `b_odd`, 2-sided, directional sign > 0).
    - H5b: Non-CpG PASS germline VCN C>A vs C>T on (+2,+3): 50-kb block-sandwich conditional
           Z_odd | RC_even6 (frozen DEV `b_odd`, 2-sided, directional sign > 0).

Outputs:
  - `--split dev`     -> workspaces/03_weft_repair/results/v03_dev_dryrun_confirmatory.json
  - `--split val_dev` -> workspaces/03_weft_repair/results/v03_val_dev_confirmatory.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import chi2, norm, t as t_dist

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys as wp

PCAWG_DIR = Path("/home/oliver/code/WEFT/data/pcawg")
SPLIT_TSV = Path("/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv")
MAF_GZ = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PROB_CSV = PCAWG_DIR / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv"
HELA_BW = Path("/home/oliver/code/weft-hillclimb/scratch/03_weft_repair/okseq_rfd/HeLa_S3_RFD.bw")
TEMPLATE_JSON = SCRIPT_DIR.parent / "results" / "v01_frozen_dev_sbs2_sbs13_template.json"
GERMLINE_DIR = Path("/home/oliver/code/WEFT/data/germline")
HG38_FA_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")

EXPECTED_SHA = {
    SPLIT_TSV: "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c",
    HELA_BW: "573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c",
    TEMPLATE_JSON: "9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe",
}

COMP_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")
LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
COMP_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}
MUT_CODE = {"C>T": 0, "C>G": 1, "C>A": 2, "T>C": 3, "T>G": 4, "T>A": 5}
RAW_TO_PYR = {
    ("C", "T"): (0, False), ("G", "A"): (0, True),
    ("C", "G"): (1, False), ("G", "C"): (1, True),
    ("C", "A"): (2, False), ("G", "T"): (2, True),
    ("T", "C"): (3, False), ("A", "G"): (3, True),
    ("T", "G"): (4, False), ("A", "C"): (4, True),
    ("T", "A"): (5, False), ("A", "T"): (5, True),
}

LAG_SIGN_APRIORI = +1  # Fixed a priori from OK-Seq convention (Petryk/CL-CHEN RFD > 0 = rightward fork, + strand lagging template)


def guard_path(p: Path, split: str) -> None:
    s = str(p).lower()
    forbidden = ("validation", "nonpcawg", "chr18", "chr20") if split == "dev" else ("nonpcawg", "chr20")
    for tok in forbidden:
        if tok in s:
            raise RuntimeError(f"VAULT GUARD VIOLATION ({split}): '{tok}' in {p}")


def verify_sha256(p: Path, expected: str) -> None:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    got = h.hexdigest()
    if got != expected:
        raise RuntimeError(f"SHA256 mismatch for {p}: got {got}, expected {expected}")


def holm_adjust(pvals: Dict[str, float]) -> Dict[str, float]:
    keys = list(pvals.keys())
    m = len(keys)
    ps = np.array([pvals[k] for k in keys], dtype=np.float64)
    order = np.argsort(ps)
    out = np.empty(m, dtype=np.float64)
    rmax = 0.0
    for r, idx in enumerate(order):
        val = min(1.0, ps[idx] * (m - r))
        rmax = max(rmax, val)
        out[idx] = rmax
    return {keys[i]: float(f"{out[i]:.3e}") for i in range(m)}


def cond_odd_given_rceven6_linear_vec(I_mat: np.ndarray, b_odd: np.ndarray, B_even: np.ndarray) -> np.ndarray:
    """Return linear functional c7 (9,) such that alpha_hat = c7^T U for 7-param profiled b_odd | RC_even6."""
    B7 = np.column_stack([b_odd, B_even])
    I7 = 0.5 * (B7.T @ I_mat @ B7 + (B7.T @ I_mat @ B7).T)
    I7_inv = np.linalg.pinv(I7, rcond=wp.PINV_RCOND)
    return B7 @ I7_inv[:, 0]


def few_cluster_donor_inference(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    b_vec: np.ndarray,
    n_perm_mc: int = 2000,
    seed: int = 2026120401,
) -> dict:
    """Exact donor x tri stratified 1-df projection with few-cluster-valid inference (T03-S21, T03-S26):
      - Counts K_inf = donors contributing >= 1 SNV to BOTH arms in at least one shared tri stratum.
      - Computes per-donor score u_k = b^T U_k and info h_k = b^T I_k b (exact additive over donors).
      - Point estimate: gamma_hat = sum(u_k) / sum(h_k), model SE = 1 / sqrt(sum(h_k)).
      - Analytic CR1 cluster-robust SE: centered residuals e_k = u_k - gamma_hat * h_k,
        se_cr1 = sqrt( (K/(K-1)) * sum(e_k^2) ) / sum(h_k).
      - Conservative SE = max(se_model, se_cr1) with df = K_inf - 1 (t_{K_inf - 1} reference).
      - Co-reports effective cluster count K_eff = (sum h_k)^2 / sum(h_k^2), per-donor gamma_k > 0 count,
        and exact 2^K donor sign-flip p-value when K_inf <= 20 (else Monte Carlo B=n_perm_mc).
    """
    m = m_a | m_b
    y = m_b[m].astype(np.int64)
    dn = donor_arr[m]
    tr = tri_arr[m].astype(np.int64)
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
    cell = arr20[m, i2].astype(np.int64) * 4 + arr20[m, i3].astype(np.int64)

    uniq_d, inv_d = np.unique(dn, return_inverse=True)
    K_all = len(uniq_d)
    flat = ((inv_d * 16 + tr) * 2 + y) * 16 + cell
    tens = np.bincount(flat, minlength=K_all * 512).reshape(K_all, 16, 2, 16)

    u_list, h_list = [], []
    U_tot = np.zeros(9, dtype=np.float64)
    I_tot = np.zeros((9, 9), dtype=np.float64)
    n_a_inf = 0
    n_b_inf = 0
    for k in range(K_all):
        has_both = np.any((tens[k, :, 0, :].sum(axis=1) > 0) & (tens[k, :, 1, :].sum(axis=1) > 0))
        if not has_both:
            continue
        rk = wp.score_and_fisher_2sample(
            [tens[k, s, 0].reshape(4, 4) for s in range(16)],
            [tens[k, s, 1].reshape(4, 4) for s in range(16)],
        )
        U_tot += rk["U"]
        I_tot += rk["I"]
        n_a_inf += int(rk["n0"])
        n_b_inf += int(rk["n1"])
        u_list.append(float(b_vec @ rk["U"]))
        h_list.append(float(b_vec @ rk["I"] @ b_vec))

    K_inf = len(u_list)
    if K_inf < 2:
        # Safe non-crashing pre-registered FAIL dict (T03-S26.5)
        return {
            "K_inf_donors": int(K_inf),
            "K_eff_donors": 0.0,
            "n_pos_donors": 0,
            "too_few_donors": True,
            "gamma_hat": 0.0,
            "se_conservative": float("inf"),
            "p_1s_pos_t": 1.0,
            "p_2s_t": 1.0,
            "p_signflip_1s_pos": 1.0,
            "p_upper_lt_025_t": 1.0,
        }

    u_k = np.array(u_list, dtype=np.float64)
    h_k = np.array(h_list, dtype=np.float64)
    H_tot = float(h_k.sum())
    K_eff = float((H_tot ** 2) / max(float(np.sum(h_k ** 2)), 1e-18))
    gamma_k = np.divide(u_k, h_k, out=np.zeros_like(u_k), where=h_k > 1e-18)
    n_pos_donors = int(np.sum(gamma_k > 0))
    gamma_hat = float(u_k.sum() / max(H_tot, 1e-18))
    se_model = 1.0 / math.sqrt(max(H_tot, 1e-18))

    # Analytic CR1 cluster-robust SE with small-K (K/(K-1)) correction
    e_k = u_k - gamma_hat * h_k
    se_cr1 = math.sqrt((K_inf / max(K_inf - 1, 1)) * float(np.sum(e_k ** 2))) / max(H_tot, 1e-18)
    se_cons = max(se_model, se_cr1)
    t_stat = gamma_hat / max(se_cons, 1e-18)
    df_t = K_inf - 1
    p_1s_pos_t = float(t_dist.sf(t_stat, df=df_t))
    p_2s_t = float(2.0 * t_dist.sf(abs(t_stat), df=df_t))

    # One-sided upper-bound test H0: gamma >= +0.25 vs H1: gamma < +0.25 (T03-S26.4)
    t_lt_025 = (gamma_hat - 0.25) / max(se_cons, 1e-18)
    p_lt_025_t = float(t_dist.cdf(t_lt_025, df=df_t))

    # Exact 2^K donor sign-flip enumeration when K_inf <= 20; Monte Carlo otherwise (T03-S26.1)
    if K_inf <= 20:
        n_enum = 1 << K_inf
        idx_bits = np.arange(n_enum, dtype=np.uint32)[:, None]
        shifts = np.arange(K_inf, dtype=np.uint32)[None, :]
        signs = np.where(((idx_bits >> shifts) & 1) == 1, 1.0, -1.0)
        u_perm = signs @ u_k
        p_signflip_1s_pos = float(np.mean(u_perm >= u_k.sum() - 1e-12))
        sf_mode = f"exact_2^{K_inf}"
    else:
        rng = np.random.default_rng(seed)
        signs = rng.choice([-1.0, 1.0], size=(n_perm_mc, K_inf))
        u_perm = signs @ u_k
        p_signflip_1s_pos = float((1 + np.sum(u_perm >= u_k.sum())) / (n_perm_mc + 1))
        sf_mode = f"mc_B{n_perm_mc}"

    # Also compute template-free T9 and T_cond(RC_odd | RC_even)
    I_sym = 0.5 * (I_tot + I_tot.T)
    ev = np.linalg.eigvalsh(I_sym)
    T9 = float(max(0.0, U_tot @ (np.linalg.pinv(I_sym, rcond=wp.PINV_RCOND) @ U_tot))) if ev[-1] > wp.MIN_EIG_FLOOR else 0.0
    subs = wp.build_named_subspaces()
    rco = wp.conditional_subspace_test(U_tot, I_sym, subs["V4_rc_odd_3df"])

    return {
        "K_inf_donors": int(K_inf),
        "K_eff_donors": round(K_eff, 2),
        "n_pos_donors": int(n_pos_donors),
        "n_a_informative": int(n_a_inf),
        "n_b_informative": int(n_b_inf),
        "T9_donor_strat": round(T9, 2),
        "T_cond_RC_odd_given_even": round(float(rco["T"]), 2),
        "p_cond_RC_odd_given_even": float(f"{rco['p']:.3e}"),
        "gamma_hat": round(gamma_hat, 4),
        "se_model": round(se_model, 4),
        "se_cr1": round(se_cr1, 4),
        "se_conservative": round(se_cons, 4),
        "df_t": int(df_t),
        "t_stat_cons": round(t_stat, 3),
        "p_1s_pos_t": float(f"{p_1s_pos_t:.3e}"),
        "p_2s_t": float(f"{p_2s_t:.3e}"),
        "signflip_mode": sf_mode,
        "p_signflip_1s_pos": float(f"{p_signflip_1s_pos:.3e}"),
        "p_upper_lt_025_t": float(f"{p_lt_025_t:.3e}"),
        "ci95_t_cons": [
            round(gamma_hat - float(t_dist.ppf(0.975, df=df_t)) * se_cons, 4),
            round(gamma_hat + float(t_dist.ppf(0.975, df=df_t)) * se_cons, 4),
        ],
    }


def run_pcawg_family(split: str, b_23: np.ndarray, b_odd: np.ndarray) -> dict:
    """Run Family 1 (H1a, H1b, H2a, H2b, H3) strictly on `split` ('discovery' or 'validation')."""
    t0 = time.time()
    pcawg_split = "discovery" if split == "dev" else "validation"
    split_df = pd.read_csv(SPLIT_TSV, sep="\t")
    sub_df = split_df[split_df["split"] == pcawg_split]

    aliquot_to_spec: Dict[str, str] = {}
    spec_to_donor: Dict[str, str] = {}
    valid_specs = set()
    for row in sub_df.itertuples(index=False):
        if str(row.split) != pcawg_split:
            continue
        sp = str(row.icgc_specimen_id)
        dn = str(row.icgc_donor_id)
        valid_specs.add(sp)
        spec_to_donor[sp] = dn
        for aid in str(row.aliquot_ids).split(","):
            aid = aid.strip()
            if aid:
                aliquot_to_spec[aid] = sp

    prob_df = pd.read_csv(PROB_CSV)
    prob_df = prob_df[prob_df["Sample"].isin(valid_specs)].reset_index(drop=True)
    prob_lookup: Dict[Tuple[str, str, str], int] = {}
    for row in prob_df.itertuples(index=False):
        p2, p13 = float(row.SBS2), float(row.SBS13)
        if p2 >= 0.70:
            prob_lookup[(row.Sample, row._2, row._3)] = 0
        elif p13 >= 0.70:
            prob_lookup[(row.Sample, row._2, row._3)] = 1

    proc = subprocess.Popen(["gzip", "-dc", str(MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vtype = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb, i_ctx = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"], col["ref_context"]
    i_oxog, i_remap, i_near, i_rmsk = col["i_OXOGFAIL"], col["i_REMAPFAIL"], col["i_snv_near_indel"], col["i_repeat_masker"]

    seqs_l, chr_l, pos_l, refc_l, sig_l, mut_l, don_l = [], [], [], [], [], [], []
    donor_map: Dict[str, int] = {}
    seen = set()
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
        if ref == "C":
            mtype = f"C>{alt}"
            seq21 = ctx_up
            is_c_plus = True
        elif ref == "G":
            mtype = f"C>{alt.translate(COMP_STR)}"
            seq21 = ctx_up[::-1].translate(COMP_STR)
            is_c_plus = False
        else:
            continue
        tri = seq21[9:12]
        sig_id = prob_lookup.get((spec, mtype, tri))
        if sig_id is None:
            continue
        mc = MUT_CODE[mtype]
        if (sig_id == 0 and mc != 0) or (sig_id == 1 and mc not in (1, 2)):
            continue
        ch_raw = ps[i_chr]
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        pos0 = int(ps[i_pos]) - 1
        skey = (ch, pos0, alt)
        if skey in seen:
            continue
        seen.add(skey)
        seqs_l.append((seq21[:10] + seq21[11:]).encode("ascii"))
        chr_l.append(ch)
        pos_l.append(pos0)
        refc_l.append(is_c_plus)
        sig_l.append(sig_id)
        mut_l.append(mc)
        don_l.append(donor_map.setdefault(spec_to_donor[spec], len(donor_map)))
    proc.wait()

    N = len(seqs_l)
    arr20 = LUT_UPPER[np.frombuffer(b"".join(seqs_l), dtype=np.uint8).reshape(N, 20)]
    pos_arr = np.array(pos_l, dtype=np.int64)
    ref_is_C = np.array(refc_l, dtype=bool)
    sig_arr = np.array(sig_l, dtype=np.int8)
    mut_arr = np.array(mut_l, dtype=np.int8)
    donor_arr = np.array(don_l, dtype=np.int32)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    print(f"[PCAWG {pcawg_split}] Loaded N={N:,} canonical APOBEC SNVs across {len(donor_map)} donors ({time.time()-t0:.1f}s)", flush=True)

    m_ct = (sig_arr == 0) & (mut_arr == 0)
    m_cg = (sig_arr == 1) & (mut_arr == 1)
    m_ca = (sig_arr == 1) & (mut_arr == 2)
    m_13 = m_cg | m_ca

    # H1a & H1b: Few-cluster-valid causal triangle
    h1a = few_cluster_donor_inference(arr20, tri_arr, donor_arr, m_ca, m_cg, b_23, n_perm_mc=2000, seed=2026120411)
    h1b = few_cluster_donor_inference(arr20, tri_arr, donor_arr, m_ct, m_ca, b_23, n_perm_mc=2000, seed=2026120412)

    # H2a & H2b: Conditional RC_odd|RC_even and off|diag on donor x tri SBS13 vs SBS2 (+2,+3)
    # Note (T03-S26.7): model-based (unclustered) chi^2 conditional tests.
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
    st_dt = donor_arr * 16 + tri_arr
    t0_h2, t1_h2 = wp.build_stratified_2sample_tables(arr20, m_13.astype(np.int8), st_dt, i2, i3)
    r_h2 = wp.score_and_fisher_2sample(t0_h2, t1_h2)
    subs = wp.build_named_subspaces()
    c_rco = wp.conditional_subspace_test(r_h2["U"], r_h2["I"], subs["V4_rc_odd_3df"])
    c_off = wp.conditional_subspace_test(r_h2["U"], r_h2["I"], subs["V4_off_6df"])
    h2a = {
        "inference_type": "unclustered_model_chi2",
        "n_sbs2": int(r_h2["n0"]),
        "n_sbs13": int(r_h2["n1"]),
        "T9_nonconfirmatory": round(float(r_h2["T9_score"]), 2),
        "T_cond_RC_odd_3df_given_even": round(float(c_rco["T"]), 2),
        "df": int(c_rco["df"]),
        "p_cond_RC_odd": float(f"{c_rco['p']:.3e}"),
    }
    h2b = {
        "inference_type": "unclustered_model_chi2",
        "T_cond_off_6df_given_diag": round(float(c_off["T"]), 2),
        "df": int(c_off["df"]),
        "p_cond_off": float(f"{c_off['p']:.3e}"),
    }

    # H3: OK-Seq HeLa_S3 RFD with a-priori fixed lag_sign = +1 -> TOST |Delta_gamma| < 0.30
    bw = pyBigWig.open(str(HELA_BW))
    bw_chroms = bw.chroms()
    rfd_vals = np.full(N, np.nan, dtype=np.float64)
    by_ch: Dict[str, List[int]] = {}
    for idx_i, ch in enumerate(chr_l):
        by_ch.setdefault(ch, []).append(idx_i)
    for ch, idxs in by_ch.items():
        if ch not in bw_chroms:
            continue
        clen = bw_chroms[ch]
        ivs = bw.intervals(ch)
        if not ivs:
            continue
        starts = np.fromiter((iv[0] for iv in ivs), dtype=np.int64, count=len(ivs))
        ends = np.fromiter((iv[1] for iv in ivs), dtype=np.int64, count=len(ivs))
        scores = np.fromiter((iv[2] for iv in ivs), dtype=np.float64, count=len(ivs))
        scores = np.where(np.abs(scores) <= 1.0 + 1e-6, scores, np.nan)
        idx_a = np.array(idxs, dtype=np.int64)
        p_a = pos_arr[idx_a]
        k_pos = np.searchsorted(starts, p_a, side="right") - 1
        valid = (k_pos >= 0) & (p_a < clen)
        kv, pv = k_pos[valid], p_a[valid]
        in_iv = pv < ends[kv]
        rfd_vals[idx_a[valid][in_iv]] = scores[kv[in_iv]]
    bw.close()

    rfd_lag = LAG_SIGN_APRIORI * np.where(ref_is_C, rfd_vals, -rfd_vals)
    m_lag = rfd_lag >= 0.25
    m_lead = rfd_lag <= -0.25
    idx00 = np.flatnonzero(m_lead & m_ct)
    idx01 = np.flatnonzero(m_lead & m_cg)
    idx10 = np.flatnonzero(m_lag & m_ct)
    idx11 = np.flatnonzero(m_lag & m_cg)
    all_idx = np.concatenate([idx00, idx01, idx10, idx11])
    cond_r = np.concatenate([np.zeros(len(idx00) + len(idx01), dtype=np.int8), np.ones(len(idx10) + len(idx11), dtype=np.int8)])
    grp_r = np.concatenate([np.zeros(len(idx00), dtype=np.int8), np.ones(len(idx01), dtype=np.int8),
                            np.zeros(len(idx10), dtype=np.int8), np.ones(len(idx11), dtype=np.int8)])
    t00, t01, t10, t11 = wp.build_stratified_factorial_tables(arr20[all_idx], cond_r, grp_r, tri_arr[all_idx], i2, i3)
    r_dd = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
    p_dd = wp.project_subspace_test(r_dd["U"], r_dd["I"], b_23[:, None])
    dg = float(p_dd["gamma"])
    se_model_dg = float(p_dd["se"])

    # T03-S25: Exact donor-cluster delete-1 jackknife (finite-sample CR1) SE over all donors in the dd!
    dn_r = donor_arr[all_idx]
    uniq_dr, inv_dr = np.unique(dn_r, return_inverse=True)
    K_dr = len(uniq_dr)
    arm_r = cond_r.astype(np.int64) * 2 + grp_r.astype(np.int64)
    cell_r = arr20[all_idx, i2].astype(np.int64) * 4 + arr20[all_idx, i3].astype(np.int64)
    flat_r = ((inv_dr * 16 + tri_arr[all_idx].astype(np.int64)) * 4 + arm_r) * 16 + cell_r
    tens_r = np.bincount(flat_r, minlength=K_dr * 1024).reshape(K_dr, 16, 4, 16)
    tot_r = tens_r.sum(axis=0)  # (16, 4, 16)
    jack_g = np.empty(K_dr, dtype=np.float64)
    for k_d in range(K_dr):
        loo = tot_r - tens_r[k_d]
        rl = wp.score_and_fisher_factorial_dd(
            [loo[s, 0].reshape(4, 4) for s in range(16)],
            [loo[s, 1].reshape(4, 4) for s in range(16)],
            [loo[s, 2].reshape(4, 4) for s in range(16)],
            [loo[s, 3].reshape(4, 4) for s in range(16)],
        )
        jack_g[k_d] = wp.project_subspace_test(rl["U"], rl["I"], b_23[:, None])["gamma"]
    se_jack_dg = math.sqrt(((K_dr - 1.0) / max(K_dr, 1)) * float(np.sum((jack_g - float(np.mean(jack_g))) ** 2)))
    se_cons_dg = max(se_model_dg, se_jack_dg)

    margin = 0.30
    p_gt_neg = float(norm.sf((dg - (-margin)) / max(se_cons_dg, 1e-18)))
    p_lt_pos = float(norm.cdf((dg - (+margin)) / max(se_cons_dg, 1e-18)))
    p_tost = max(p_gt_neg, p_lt_pos)
    h3 = {
        "lag_sign_apriori": LAG_SIGN_APRIORI,
        "K_donors_in_dd": int(K_dr),
        "n_lagging_total": int(m_lag.sum()),
        "n_leading_total": int(m_lead.sum()),
        "lag_to_lead_ratio": round(float(m_lag.sum() / max(m_lead.sum(), 1)), 3),
        "gamma_lag_minus_lead": round(dg, 4),
        "se_model": round(se_model_dg, 4),
        "se_donor_jackknife_cr1": round(se_jack_dg, 4),
        "se_conservative": round(se_cons_dg, 4),
        "ci95_gamma_dd_cons": [round(dg - 1.96 * se_cons_dg, 4), round(dg + 1.96 * se_cons_dg, 4)],
        "tost_margin": margin,
        "p_tost": float(f"{p_tost:.3e}"),
    }

    p_raw = {
        "H1a_CG_vs_CA_1s_t": h1a["p_1s_pos_t"],
        "H1b_CA_vs_CT_lt025_t": h1b["p_upper_lt_025_t"],
        "H2a_cond_RC_odd_3df": h2a["p_cond_RC_odd"],
        "H2b_cond_off_6df": h2b["p_cond_off"],
        "H3_RFD_TOST_030": h3["p_tost"],
    }
    p_holm = holm_adjust(p_raw)
    decisions = {
        "H1a": bool(h1a["K_inf_donors"] >= 10 and p_holm["H1a_CG_vs_CA_1s_t"] < 0.05 and h1a["gamma_hat"] > 0),
        "H1b": bool(h1b["K_inf_donors"] >= 10 and p_holm["H1b_CA_vs_CT_lt025_t"] < 0.05),
        "H2a": bool(p_holm["H2a_cond_RC_odd_3df"] < 0.05),
        "H2b": bool(p_holm["H2b_cond_off_6df"] < 0.05),
        "H3": bool(p_holm["H3_RFD_TOST_030"] < 0.05),
    }
    return {
        "pcawg_split": pcawg_split,
        "n_snvs": N,
        "n_donors": len(donor_map),
        "H1a_causal_triangle_CG_vs_CA": h1a,
        "H1b_causal_triangle_CA_vs_CT_upper025": h1b,
        "H2a_cond_RC_odd_given_even": h2a,
        "H2b_cond_off_given_diag": h2b,
        "H3_RFD_TOST_equivalence": h3,
        "family1_holm_p": p_holm,
        "family1_pass_at_005": decisions,
    }


def run_germline_family(split: str, b_odd: np.ndarray) -> dict:
    """Run Family 2 (H4a, H4b, H5a, H5b) strictly on `chr22` (dev) or `chr18` (val_dev)."""
    t0 = time.time()
    chrom = "chr22" if split == "dev" else "chr18"
    vcf_gz = GERMLINE_DIR / f"1000g_30x_{chrom}.annotated.vcf.gz"
    guard_path(vcf_gz, split)
    guard_path(HG38_FA_GZ, split)

    # 1. Load target chromosome from hg38.fa.gz (repeat-masked: uppercase ACGT only!)
    proc_fa = subprocess.Popen(["gzip", "-dc", str(HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc_fa.stdout is not None
    in_target = False
    chunks: List[bytes] = []
    for line in proc_fa.stdout:
        if line.startswith(b">"):
            if in_target:
                break
            hdr_ch = line[1:].split()[0].decode("ascii")
            in_target = (hdr_ch == chrom)
            continue
        if in_target:
            chunks.append(line.rstrip(b"\r\n"))
    proc_fa.terminate()
    proc_fa.wait()
    seq_bytes = b"".join(chunks)
    arr_ch = LUT_UPPER[np.frombuffer(seq_bytes, dtype=np.uint8)]
    L = len(arr_ch)
    assert L > 30_000_000, f"Failed to load {chrom} from {HG38_FA_GZ}: L={L}"

    # Precompute 51-bp uppercase validity & GC count
    GC_HALF = 25
    HALF_WIN = 500
    MIN_SEP = 32
    ok = (arr_ch < 4).astype(np.int32)
    cs_ok = np.empty(L + 1, dtype=np.int32); cs_ok[0] = 0; np.cumsum(ok, out=cs_ok[1:])
    valid51 = np.zeros(L, dtype=bool)
    valid51[GC_HALF : L - GC_HALF] = (cs_ok[2 * GC_HALF + 1 :] - cs_ok[: -(2 * GC_HALF + 1)]) == (2 * GC_HALF + 1)
    is_gc = ((arr_ch == 1) | (arr_ch == 2)).astype(np.int32)
    cs_gc = np.empty(L + 1, dtype=np.int32); cs_gc[0] = 0; np.cumsum(is_gc, out=cs_gc[1:])
    gc51 = np.zeros(L, dtype=np.int16)
    gc51[GC_HALF : L - GC_HALF] = (cs_gc[2 * GC_HALF + 1 :] - cs_gc[: -(2 * GC_HALF + 1)]).astype(np.int16)

    # 2. Stream PASS biallelic SNVs from 1000G VCF
    proc_v = subprocess.Popen(["gzip", "-dc", str(vcf_gz)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc_v.stdout is not None
    snv_pos, snv_cls, snv_rc = [], [], []
    seen_pos = set()
    for line in proc_v.stdout:
        if line.startswith("#"):
            continue
        ps = line.split("\t", 8)
        if ps[6] != "PASS":
            continue
        ref, alt = ps[3], ps[4]
        if len(ref) != 1 or len(alt) != 1:
            continue
        rec = RAW_TO_PYR.get((ref, alt))
        if rec is None:
            continue
        pos0 = int(ps[1]) - 1
        if pos0 < HALF_WIN + GC_HALF or pos0 >= L - HALF_WIN - GC_HALF:
            continue
        if not valid51[pos0]:
            continue
        cid, rcf = rec
        # Verify ref matches hg38
        b0 = int(arr_ch[pos0])
        if "ACGT"[b0] != ref:
            continue
        # Exclude true CpG for C-mutations
        if cid < 3:
            p1_b = int(3 - arr_ch[pos0 - 1]) if rcf else int(arr_ch[pos0 + 1])
            if p1_b == 2:
                continue
        skey = (pos0, cid)
        if skey in seen_pos:
            continue
        seen_pos.add(skey)
        snv_pos.append(pos0)
        snv_cls.append(cid)
        snv_rc.append(rcf)
    proc_v.wait()

    pos_a = np.array(snv_pos, dtype=np.int64)
    cls_a = np.array(snv_cls, dtype=np.int8)
    rc_a = np.array(snv_rc, dtype=bool)
    offs_rel = np.array(OFFSETS_20, dtype=np.int64)
    N_snv = len(pos_a)
    fg_arr = arr_ch[pos_a[:, None] + offs_rel[None, :]]
    fg_arr[rc_a] = COMP_LUT[fg_arr[rc_a, ::-1]]
    tri_fg = fg_arr[:, 9].astype(np.int32) * 4 + fg_arr[:, 10].astype(np.int32)
    print(f"[1000G {chrom}] Loaded N={N_snv:,} PASS repeat-masked non-CpG SNVs ({time.time()-t0:.1f}s)", flush=True)

    # 3. H5a & H5b: VCN C>G vs C>T and VCN C>A vs C>T on (+2,+3), 50-kb block sandwich conditional Z_odd | RC_even6
    subs = wp.build_named_subspaces()
    B_even = subs["V4_rc_even_6df"]
    is_vcn = fg_arr[:, 9] != 3

    def eval_h5(m_a: np.ndarray, m_b: np.ndarray) -> dict:
        m = m_a | m_b
        y = m_b[m].astype(np.int8)
        a_m = fg_arr[m]
        tr_m = tri_fg[m]
        p_m = pos_a[m]
        i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
        t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, tr_m, i2, i3)
        res = wp.score_and_fisher_2sample(t0_t, t1_t)
        U, I = res["U"], res["I"]
        c7 = cond_odd_given_rceven6_linear_vec(I, b_odd, B_even)
        alpha = float(c7 @ U)
        # 50-kb block sandwich
        cell = a_m[:, i2].astype(np.int64) * 4 + a_m[:, i3].astype(np.int64)
        uniq_s, inv_s = np.unique(tr_m, return_inverse=True)
        p1_hat = np.zeros((len(uniq_s), 16), dtype=np.float64)
        for si in range(len(uniq_s)):
            n0s, n1s = t0_t[si].astype(np.float64), t1_t[si].astype(np.float64)
            if n0s.sum() <= 0 or n1s.sum() <= 0:
                continue
            mu0, mu1 = wp.ipf_2x4x4_null(n0s, n1s)
            den = mu0 + mu1
            p1_hat[si] = np.divide(mu1, den, out=np.zeros_like(den), where=den > 0).reshape(16)
        resid = y.astype(np.float64) - p1_hat[inv_s, cell]
        blk = p_m // 50_000
        _, inv_b = np.unique(blk, return_inverse=True)
        K_b = int(inv_b.max()) + 1
        U_blk = np.zeros((K_b, 9), dtype=np.float64)
        Qv = wp.Q_V4[cell]
        for q in range(9):
            U_blk[:, q] = np.bincount(inv_b, weights=resid * Qv[:, q], minlength=K_b)
        V_sand = U_blk.T @ U_blk
        se_sand = math.sqrt(max(float(c7 @ V_sand @ c7), 1e-18))
        z_sand = alpha / se_sand
        return {
            "n_a": int(m_a.sum()),
            "n_b": int(m_b.sum()),
            "n_blocks_50kb": K_b,
            "alpha_odd_cond_rc_even6": round(alpha, 4),
            "se_sand": round(se_sand, 4),
            "Z_odd_cond_rc_even6_sand": round(z_sand, 2),
            "p_2s_sand": float(f"{2.0 * norm.sf(abs(z_sand)):.3e}"),
        }

    h5a = eval_h5(is_vcn & (cls_a == 0), is_vcn & (cls_a == 1))
    h5b = eval_h5(is_vcn & (cls_a == 0), is_vcn & (cls_a == 2))
    h5_sec_cg_ca = eval_h5(is_vcn & (cls_a == 2), is_vcn & (cls_a == 1))

    # 4. H4a & H4b: 2:1 local +-500bp repeat-masked tri+50bp-GC matched controls (deterministically subsampled to <= 40k/class if huge)
    rng = np.random.default_rng(2026120491)
    cand_offsets = np.concatenate([np.arange(-HALF_WIN, -MIN_SEP + 1), np.arange(MIN_SEP, HALF_WIN + 1)])
    N_CTRL = 2
    phys = wp.build_biophys_subspaces()
    B_phys3 = phys["phys_dG_Roll_Twist_3df"]
    B_rce = subs["V4_rc_even_6df"]
    B_rco = subs["V4_rc_odd_3df"]

    # Accumulate class-stratified (U, I, U_blk) across all 6 classes for (-5,-4) and (-5,-3)
    target_pairs = [(-5, -4), (-5, -3)]
    max_blk = int(L // 50_000) + 1
    U_tot = {pr: np.zeros(9, dtype=np.float64) for pr in target_pairs}
    I_tot = {pr: np.zeros((9, 9), dtype=np.float64) for pr in target_pairs}
    Ublk_tot = {pr: np.zeros((max_blk, 9), dtype=np.float64) for pr in target_pairs}
    n_h4_fg = 0

    for cid in range(6):
        idxs = np.flatnonzero(cls_a == cid)
        if len(idxs) > 40_000:
            idxs = np.sort(rng.choice(idxs, size=40_000, replace=False))
        pyr_b = 1 if cid < 3 else 3
        rc_b = 3 - pyr_b
        ch_fg, ch_bg, ch_pos_f, ch_pos_b = [], [], [], []
        for idx_i in idxs:
            pos0 = int(pos_a[idx_i])
            rcf = bool(rc_a[idx_i])
            l_b = int(fg_arr[idx_i, 9])
            r_b = int(fg_arr[idx_i, 10])
            gc_t = int(gc51[pos0])
            cpos = pos0 + cand_offsets
            cmask = valid51[cpos] & (np.abs(gc51[cpos] - gc_t) <= 1)
            cpos = cpos[cmask]
            if len(cpos) < N_CTRL:
                continue
            cb0 = arr_ch[cpos]
            m_fwd = (cb0 == pyr_b) & (arr_ch[cpos - 1] == l_b) & (arr_ch[cpos + 1] == r_b)
            m_rc = (cb0 == rc_b) & (arr_ch[cpos + 1] == (3 - l_b)) & (arr_ch[cpos - 1] == (3 - r_b))
            gf, gr = cpos[m_fwd], cpos[m_rc]
            ng = len(gf) + len(gr)
            if ng < N_CTRL:
                continue
            pick = rng.choice(ng, size=N_CTRL, replace=False)
            ch_fg.append(fg_arr[idx_i])
            ch_pos_f.append(pos0)
            for pi in pick:
                if pi < len(gf):
                    cp = gf[pi]
                    ch_bg.append(arr_ch[cp + offs_rel])
                else:
                    cp = gr[pi - len(gf)]
                    ch_bg.append(COMP_LUT[arr_ch[cp + offs_rel][::-1]])
                ch_pos_b.append(int(cp))
        if not ch_fg:
            continue
        f_a = np.vstack(ch_fg)
        b_a = np.vstack(ch_bg)
        n_h4_fg += len(f_a)
        arr_c = np.vstack([f_a, b_a])
        grp_c = np.concatenate([np.ones(len(f_a), dtype=np.int8), np.zeros(len(b_a), dtype=np.int8)])
        pos_c = np.concatenate([np.array(ch_pos_f, dtype=np.int64), np.array(ch_pos_b, dtype=np.int64)])
        tri_c = arr_c[:, 9].astype(np.int32) * 4 + arr_c[:, 10].astype(np.int32)
        blk_c = pos_c // 50_000
        for pr in target_pairs:
            i1, i2 = OFF_IDX_20[pr[0]], OFF_IDX_20[pr[1]]
            t0_c, t1_c = wp.build_stratified_2sample_tables(arr_c, grp_c, tri_c, i1, i2)
            rc = wp.score_and_fisher_2sample(t0_c, t1_c)
            U_tot[pr] += rc["U"]
            I_tot[pr] += rc["I"]
            cell_c = arr_c[:, i1].astype(np.int64) * 4 + arr_c[:, i2].astype(np.int64)
            uniq_s, inv_s = np.unique(tri_c, return_inverse=True)
            p1_h = np.zeros((len(uniq_s), 16), dtype=np.float64)
            for si in range(len(uniq_s)):
                n0s, n1s = t0_c[si].astype(np.float64), t1_c[si].astype(np.float64)
                if n0s.sum() <= 0 or n1s.sum() <= 0:
                    continue
                mu0, mu1 = wp.ipf_2x4x4_null(n0s, n1s)
                den = mu0 + mu1
                p1_h[si] = np.divide(mu1, den, out=np.zeros_like(den), where=den > 0).reshape(16)
            res_c = grp_c.astype(np.float64) - p1_h[inv_s, cell_c]
            Qv = wp.Q_V4[cell_c]
            for q in range(9):
                Ublk_tot[pr][:, q] += np.bincount(blk_c, weights=res_c * Qv[:, q], minlength=max_blk)

    def summarize_h4(pr: Tuple[int, int]) -> dict:
        U, I = U_tot[pr], 0.5 * (I_tot[pr] + I_tot[pr].T)
        V_s = Ublk_tot[pr].T @ Ublk_tot[pr]
        V_s = 0.5 * (V_s + V_s.T)
        T9_sand = float(max(0.0, U @ (np.linalg.pinv(V_s, rcond=wp.PINV_RCOND) @ U)))
        u_p3 = B_phys3.T @ U
        V_p3 = B_phys3.T @ V_s @ B_phys3
        T_p3_sand = float(max(0.0, u_p3 @ (np.linalg.pinv(V_p3, rcond=wp.PINV_RCOND) @ u_p3)))
        c_rce = wp.conditional_subspace_test(U, I, B_rce)
        c_rco = wp.conditional_subspace_test(U, I, B_rco)
        return {
            "pair": list(pr),
            "n_fg_matched": int(n_h4_fg),
            "T9_sand": round(T9_sand, 2),
            "p_T9_sand": float(f"{chi2.sf(T9_sand, df=9):.3e}"),
            "T_dG_Roll_Twist_3df_sand": round(T_p3_sand, 2),
            "p_dG_Roll_Twist_3df_sand": float(f"{chi2.sf(T_p3_sand, df=3):.3e}"),
            "T_cond_RC_even_given_odd": round(float(c_rce["T"]), 2),
            "T_cond_RC_odd_given_even": round(float(c_rco["T"]), 2),
            "rc_even_dominates": bool(c_rce["T"] > c_rco["T"]),
        }

    h4a = summarize_h4((-5, -4))
    h4b = summarize_h4((-5, -3))

    p_raw2 = {
        "H4a_m5m4_dG_Roll_Twist_3df_sand": h4a["p_dG_Roll_Twist_3df_sand"],
        "H4b_m5m3_T9_sand": h4b["p_T9_sand"],
        "H5a_VCN_CG_vs_CT_Zodd_sand_2s": h5a["p_2s_sand"],
        "H5b_VCN_CA_vs_CT_Zodd_sand_2s": h5b["p_2s_sand"],
    }
    p_holm2 = holm_adjust(p_raw2)
    decisions2 = {
        "H4a": bool(p_holm2["H4a_m5m4_dG_Roll_Twist_3df_sand"] < 0.05 and h4a["rc_even_dominates"]),
        "H4b": bool(p_holm2["H4b_m5m3_T9_sand"] < 0.05 and h4b["rc_even_dominates"]),
        "H5a": bool(p_holm2["H5a_VCN_CG_vs_CT_Zodd_sand_2s"] < 0.05 and h5a["Z_odd_cond_rc_even6_sand"] > 0),
        "H5b": bool(p_holm2["H5b_VCN_CA_vs_CT_Zodd_sand_2s"] < 0.05 and h5b["Z_odd_cond_rc_even6_sand"] > 0),
    }
    return {
        "chrom": chrom,
        "n_pass_noncpg_snvs": N_snv,
        "H4a_m5m4_biophys": h4a,
        "H4b_m5m3_palindromic": h4b,
        "H5a_VCN_CG_vs_CT": h5a,
        "H5b_VCN_CA_vs_CT": h5b,
        "H5_secondary_VCN_CG_vs_CA": h5_sec_cg_ca,
        "family2_holm_p": p_holm2,
        "family2_pass_at_005": decisions2,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", choices=["dev", "val_dev"], default="dev")
    ap.add_argument("--confirm-audit1-go", action="store_true", help="Required unlock flag for --split val_dev after AUDIT 1 GO.")
    args = ap.parse_args()

    if args.split == "val_dev" and not args.confirm_audit1_go:
        raise RuntimeError("SEALED: --split val_dev requires --confirm-audit1-go after Claude Fable renders AUDIT 1 GO.")

    out_name = "v03_dev_dryrun_confirmatory.json" if args.split == "dev" else "v03_val_dev_confirmatory.json"
    out_path = SCRIPT_DIR.parent / "results" / out_name
    # T03-S26.6: Refuse to overwrite an existing VAL_DEV confirmatory result!
    if args.split == "val_dev" and out_path.exists():
        raise RuntimeError(f"ONE-SHOT GUARD: {out_path} already exists; refusing to overwrite confirmatory VAL_DEV output.")

    t0 = time.time()
    for p, sha in EXPECTED_SHA.items():
        guard_path(p, args.split)
        verify_sha256(p, sha)
    guard_path(MAF_GZ, args.split)

    # Record runtime SHA256 of un-locked large inputs at execution time (T03-S26.6)
    def _sha256(p: Path) -> str:
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for ch in iter(lambda: f.read(1 << 20), b""):
                h.update(ch)
        return h.hexdigest()

    vcf_target = GERMLINE_DIR / f"1000g_30x_{'chr22' if args.split == 'dev' else 'chr18'}.annotated.vcf.gz"
    guard_path(vcf_target, args.split)
    runtime_shas = {
        MAF_GZ.name: _sha256(MAF_GZ),
        PROB_CSV.name: _sha256(PROB_CSV),
        vcf_target.name: _sha256(vcf_target),
    }

    tmpl = json.loads(TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64)
    b_23 /= np.linalg.norm(b_23)
    subs = wp.build_named_subspaces()
    P_odd = subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T
    b_odd = P_odd @ b_23
    b_odd /= np.linalg.norm(b_odd)

    fam1 = run_pcawg_family(args.split, b_23, b_odd)
    fam2 = run_germline_family(args.split, b_odd)

    out = {
        "split": args.split,
        "runtime_sec": round(time.time() - t0, 2),
        "runtime_input_sha256": runtime_shas,
        "family1_pcawg_somatic": fam1,
        "family2_1000g_germline": fam2,
    }
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n=== CONFIRMATORY SUMMARY ({args.split.upper()}) ===")
    print("Family 1 (PCAWG):", json.dumps(fam1["family1_pass_at_005"]), "| Holm p:", fam1["family1_holm_p"])
    print("Family 2 (1000G):", json.dumps(fam2["family2_pass_at_005"]), "| Holm p:", fam2["family2_holm_p"])
    print(f"[SAVED] {out_path} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

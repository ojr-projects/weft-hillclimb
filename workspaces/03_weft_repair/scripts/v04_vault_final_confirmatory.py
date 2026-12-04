#!/usr/bin/env python3
"""v04_vault_final_confirmatory.py — Frozen Pre-Registered VAULT_FINAL Confirmatory Script
(Minimal diff of v03_val_dev_confirmatory.py, adding `--split vault_final` per AUDIT 2 guidance).

STRICT TWO-VAULT GUARD:
  - `--split dev`: identical to v03 (forbids validation/nonpcawg/chr18/chr20).
  - `--split val_dev --confirm-audit1-go`: identical to v03 (forbids nonpcawg/chr20).
  - `--split vault_final --confirm-audit2-preunseal-go`: runs the IDENTICAL 9 pre-registered
    tests (H1a, H1b, H2a, H2b, H3; H4a, H4b, H5a, H5b), margins (+0.25, +-0.30), and Holm
    families on:
      * Family 1: nonPCAWG WGS (`WGS_Other.20180413.simple.gz`, strictly GRCh37/hg19/hs37d5,
        zero PCAWG donor/prefix overlap, exact Bayesian posterior P>=0.70 from
        `nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv` x
        `sigProfiler_SBS_signatures_2019_05_22.csv`, Accuracy>=0.70, artifact_sig<=0.05,
        hg19.fa.gz 21-bp uppercase soft-mask, same-sample min_dist>=10bp).
      * Family 2: 1000G 30x `chr20` (`1000g_30x_chr20.annotated.vcf.gz`, third same-individual
        independent chromosome).
    One-shot no-overwrite guard refuses to overwrite an existing `v04_vault_final_confirmatory.json`.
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
from collections import defaultdict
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
import v03_val_dev_confirmatory as v03

NONPCAWG_DIR = Path("/home/oliver/code/WEFT/data/nonpcawg")
PCAWG_DIR = Path("/home/oliver/code/WEFT/data/pcawg")
PCAWG_SHEET = PCAWG_DIR / "pcawg_sample_sheet.tsv"
HG19_FA_GZ = PCAWG_DIR / "hg19.fa.gz"
NONPCAWG_WGS_SIMPLE = NONPCAWG_DIR / "WGS_Other.20180413.simple.gz"
NONPCAWG_WGS_EXP = NONPCAWG_DIR / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv"
NONPCAWG_REF_SIG = NONPCAWG_DIR / "sigProfiler_SBS_signatures_2019_05_22.csv"

VALID_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
ALLOWED_HG19_BUILDS = {"GRCh37", "hg19", "hs37d5"}
ARTIFACT_SIGS = {f"SBS{i}" for i in range(43, 61)}
BASE_CHAR = "ACGT"
COMP_CHAR = {"A": "T", "C": "G", "G": "C", "T": "A"}
BASE_TO_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def _load_pcawg_exclusions() -> Tuple[set, List[str]]:
    pc_split = pd.read_csv(v03.SPLIT_TSV, sep="\t")
    pc_sheet = pd.read_csv(PCAWG_SHEET, sep="\t")
    exact = set(pc_split["icgc_specimen_id"].astype(str)) | set(pc_split["icgc_donor_id"].astype(str))
    for col in pc_sheet.columns:
        exact |= set(pc_sheet[col].dropna().astype(str))
    prefixes = [
        tok for tok in pc_sheet["submitter_donor_id"].dropna().astype(str).unique()
        if len(tok) >= 7 and not tok.isdigit()
    ]
    return exact, prefixes


def _is_pcawg_overlap(sample: str, exact: set, prefixes: List[str]) -> bool:
    if sample in exact:
        return True
    if len(sample) >= 7:
        for p in prefixes:
            if sample.startswith(p):
                return True
    return False


def _load_hg19_chroms_and_v21() -> Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray]]:
    t0 = time.time()
    chroms: Dict[str, np.ndarray] = {}
    cur = None
    chunks: List[bytes] = []
    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur is not None and cur in VALID_CHROMS:
                chroms[cur] = v03.LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
            cur = raw_line[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur in VALID_CHROMS:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur is not None and cur in VALID_CHROMS and cur not in chroms:
        chroms[cur] = v03.LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    proc.wait()

    v21: Dict[str, np.ndarray] = {}
    for ch, arr in chroms.items():
        ok = (arr < 4).astype(np.int32)
        cs = np.empty(len(arr) + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(ok, out=cs[1:])
        m = np.zeros(len(arr), dtype=bool)
        m[10 : len(arr) - 10] = (cs[21:] - cs[:-21]) == 21
        v21[ch] = m
    print(f"[hg19] Loaded {len(chroms)} chroms & 21-bp uppercase soft-mask ({time.time()-t0:.1f}s)", flush=True)
    return chroms, v21


def run_nonpcawg_family1(b_23: np.ndarray, b_odd: np.ndarray) -> dict:
    """Run Family 1 (H1a, H1b, H2a, H2b, H3) on independent external nonPCAWG WGS (hg19)."""
    t0 = time.time()
    excl_exact, excl_pref = _load_pcawg_exclusions()
    exp_df = pd.read_csv(NONPCAWG_WGS_EXP)
    ref_df = pd.read_csv(NONPCAWG_REF_SIG)
    sig_cols = [c for c in exp_df.columns if c.startswith("SBS") and c in ref_df.columns]
    W_mat = ref_df[sig_cols].to_numpy(dtype=np.float64)
    ch_keys = list(zip(ref_df["Type"].astype(str), ref_df["SubType"].astype(str)))
    idx_s2 = sig_cols.index("SBS2")
    idx_s13 = sig_cols.index("SBS13")
    art_idxs = [i for i, c in enumerate(sig_cols) if c in ARTIFACT_SIGS]

    bayes_lookup: Dict[Tuple[str, str, str], int] = {}
    clean_samples = set()
    n_excl_ov = 0
    n_excl_acc = 0
    n_excl_art = 0
    exp_mat = exp_df[sig_cols].to_numpy(dtype=np.float64)
    samps = exp_df["Sample Names"].astype(str).to_numpy()
    accs = exp_df["Accuracy"].to_numpy(dtype=np.float64)

    for i in range(len(exp_df)):
        s = samps[i]
        if _is_pcawg_overlap(s, excl_exact, excl_pref):
            n_excl_ov += 1
            continue
        if accs[i] < 0.70:
            n_excl_acc += 1
            continue
        e = exp_mat[i]
        tot = float(e.sum())
        if tot <= 0:
            continue
        art_frac = float(e[art_idxs].sum()) / tot if art_idxs else 0.0
        if art_frac > 0.05:
            n_excl_art += 1
            continue
        num = W_mat * e[None, :]
        den = num.sum(axis=1)
        ok = den > 0
        if not np.any(ok):
            continue
        post = np.zeros_like(num)
        post[ok] = num[ok] / den[ok, None]
        has_apob = False
        for ci, (mt, tri) in enumerate(ch_keys):
            if post[ci, idx_s2] >= 0.70:
                bayes_lookup[(s, mt, tri)] = 0
                has_apob = True
            elif post[ci, idx_s13] >= 0.70:
                bayes_lookup[(s, mt, tri)] = 1
                has_apob = True
        if has_apob:
            clean_samples.add(s)

    chroms19, v21_19 = _load_hg19_chroms_and_v21()
    offs_rel = np.array(v03.OFFSETS_20, dtype=np.int64)
    proc = subprocess.Popen(["gzip", "-dc", str(NONPCAWG_WGS_SIMPLE)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None

    recs = []
    seen = set()
    n_ref_ok = 0
    n_ref_mis = 0
    for line in proc.stdout:
        ps = line.split("\t")
        if len(ps) < 10:
            continue
        if ps[3] not in ALLOWED_HG19_BUILDS:
            continue
        if ps[4] not in ("SNP", "SNV"):
            continue
        samp = ps[1]
        if samp not in clean_samples:
            continue
        ref, alt = ps[8], ps[9]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        rc_code = BASE_TO_CODE.get(ref)
        if rc_code is None or alt not in BASE_TO_CODE:
            continue
        ch_raw = ps[5]
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        arr = chroms19.get(ch)
        if arr is None:
            continue
        pos0 = int(ps[6]) - 1
        if pos0 < 10 or pos0 >= len(arr) - 10 or not v21_19[ch][pos0]:
            continue
        if int(arr[pos0]) != rc_code:
            n_ref_mis += 1
            continue
        n_ref_ok += 1
        b_l, b_r = int(arr[pos0 - 1]), int(arr[pos0 + 1])
        if ref == "C":
            mtype = f"C>{alt}"
            tri = BASE_CHAR[b_l] + "C" + BASE_CHAR[b_r]
            is_c_plus = True
            w20 = arr[pos0 + offs_rel]
        elif ref == "G":
            mtype = f"C>{COMP_CHAR[alt]}"
            tri = BASE_CHAR[3 - b_r] + "C" + BASE_CHAR[3 - b_l]
            is_c_plus = False
            w20 = v03.COMP_LUT[arr[pos0 + offs_rel][::-1]]
        else:
            continue
        sig_id = bayes_lookup.get((samp, mtype, tri))
        if sig_id is None:
            continue
        mc = v03.MUT_CODE[mtype]
        if (sig_id == 0 and mc != 0) or (sig_id == 1 and mc not in (1, 2)):
            continue
        skey = (ch, pos0, alt)
        if skey in seen:
            continue
        seen.add(skey)
        recs.append((samp, ch, pos0, is_c_plus, sig_id, mc, w20))
    proc.wait()

    # Same-sample min_dist >= 10 bp filter (pseudo-near-indel / MNV guard)
    by_dc: Dict[Tuple[str, str], List[int]] = defaultdict(list)
    for i, r in enumerate(recs):
        by_dc[(r[0], r[1])].append(i)
    keep = np.ones(len(recs), dtype=bool)
    for idxs in by_dc.values():
        if len(idxs) < 2:
            continue
        idxs.sort(key=lambda i: recs[i][2])
        for j in range(len(idxs) - 1):
            if recs[idxs[j + 1]][2] - recs[idxs[j]][2] < 10:
                keep[idxs[j]] = False
                keep[idxs[j + 1]] = False
    recs = [r for r, k in zip(recs, keep) if k]

    N = len(recs)
    donor_map: Dict[str, int] = {}
    arr20 = np.vstack([r[6] for r in recs]) if N > 0 else np.zeros((0, 20), dtype=np.uint8)
    chr_l = [r[1] for r in recs]
    pos_arr = np.array([r[2] for r in recs], dtype=np.int64)
    ref_is_C = np.array([r[3] for r in recs], dtype=bool)
    sig_arr = np.array([r[4] for r in recs], dtype=np.int8)
    mut_arr = np.array([r[5] for r in recs], dtype=np.int8)
    donor_arr = np.array([donor_map.setdefault(r[0], len(donor_map)) for r in recs], dtype=np.int32)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    print(f"[nonPCAWG WGS] Loaded N={N:,} canonical APOBEC SNVs across {len(donor_map)} samples ({time.time()-t0:.1f}s)", flush=True)

    m_ct = (sig_arr == 0) & (mut_arr == 0)
    m_cg = (sig_arr == 1) & (mut_arr == 1)
    m_ca = (sig_arr == 1) & (mut_arr == 2)
    m_13 = m_cg | m_ca

    # Identical H1a, H1b, H2a, H2b, H3 evaluation as v03!
    h1a = v03.few_cluster_donor_inference(arr20, tri_arr, donor_arr, m_ca, m_cg, b_23, n_perm_mc=2000, seed=2026120411)
    h1b = v03.few_cluster_donor_inference(arr20, tri_arr, donor_arr, m_ct, m_ca, b_23, n_perm_mc=2000, seed=2026120412)

    i2, i3 = v03.OFF_IDX_20[2], v03.OFF_IDX_20[3]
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

    # H3: OK-Seq HeLa_S3 RFD (fixed lag_sign = +1, native hg19 match) + delete-1 donor jackknife CR1 SE
    bw = pyBigWig.open(str(v03.HELA_BW))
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

    rfd_lag = v03.LAG_SIGN_APRIORI * np.where(ref_is_C, rfd_vals, -rfd_vals)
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

    dn_r = donor_arr[all_idx]
    uniq_dr, inv_dr = np.unique(dn_r, return_inverse=True)
    K_dr = len(uniq_dr)
    arm_r = cond_r.astype(np.int64) * 2 + grp_r.astype(np.int64)
    cell_r = arr20[all_idx, i2].astype(np.int64) * 4 + arr20[all_idx, i3].astype(np.int64)
    flat_r = ((inv_dr * 16 + tri_arr[all_idx].astype(np.int64)) * 4 + arm_r) * 16 + cell_r
    tens_r = np.bincount(flat_r, minlength=K_dr * 1024).reshape(K_dr, 16, 4, 16)
    tot_r = tens_r.sum(axis=0)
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
        "lag_sign_apriori": v03.LAG_SIGN_APRIORI,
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
        "secondary_2s_p_zero": float(f"{2.0 * norm.sf(abs(dg) / max(se_cons_dg, 1e-18)):.3e}"),
    }

    p_raw = {
        "H1a_CG_vs_CA_1s_t": h1a["p_1s_pos_t"],
        "H1b_CA_vs_CT_lt025_t": h1b["p_upper_lt_025_t"],
        "H2a_cond_RC_odd_3df": h2a["p_cond_RC_odd"],
        "H2b_cond_off_6df": h2b["p_cond_off"],
        "H3_RFD_TOST_030": h3["p_tost"],
    }
    p_holm = v03.holm_adjust(p_raw)
    decisions = {
        "H1a": bool(h1a["K_inf_donors"] >= 10 and p_holm["H1a_CG_vs_CA_1s_t"] < 0.05 and h1a["gamma_hat"] > 0),
        "H1b": bool(h1b["K_inf_donors"] >= 10 and p_holm["H1b_CA_vs_CT_lt025_t"] < 0.05),
        "H2a": bool(p_holm["H2a_cond_RC_odd_3df"] < 0.05),
        "H2b": bool(p_holm["H2b_cond_off_6df"] < 0.05),
        "H3": bool(p_holm["H3_RFD_TOST_030"] < 0.05),
    }
    return {
        "cohort": "nonPCAWG_WGS_hg19",
        "qc_counts": {
            "n_excluded_pcawg_overlap": n_excl_ov,
            "n_excluded_low_accuracy_lt070": n_excl_acc,
            "n_excluded_artifact_sig_gt5pct": n_excl_art,
            "n_ref_ok": n_ref_ok,
            "n_ref_mismatch": n_ref_mis,
        },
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


def run_germline_chr20(b_odd: np.ndarray) -> dict:
    """Direct port of v03.run_germline_family to 1000G 30x chr20 (third same-individual chromosome)."""
    # Reuse v03's exact germline logic by monkey-patching chrom/guard strictly for chr20!
    orig_guard = v03.guard_path
    try:
        def _guard_chr20(p: Path, split: str) -> None:
            s = str(p).lower()
            for tok in ("chr18", "chr22"):
                if tok in s:
                    raise RuntimeError(f"VAULT_FINAL GUARD: unexpected chrom '{tok}' in {p}")
        v03.guard_path = _guard_chr20
        # Inline identical call to chr20 by temporarily swapping target chrom
        t0 = time.time()
        chrom = "chr20"
        vcf_gz = v03.GERMLINE_DIR / f"1000g_30x_{chrom}.annotated.vcf.gz"
        _guard_chr20(vcf_gz, "vault_final")
        # Call exact same implementation as v03.run_germline_family via direct copy-free helper:
        # Since v03.run_germline_family hard-codes chrom = 'chr22' if split == 'dev' else 'chr18',
        # we replicate the exact same body for chr20 below with identical seed 2026120491!
        proc_fa = subprocess.Popen(["gzip", "-dc", str(v03.HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
        assert proc_fa.stdout is not None
        in_target = False
        chunks: List[bytes] = []
        for line in proc_fa.stdout:
            if line.startswith(b">"):
                if in_target:
                    break
                in_target = (line[1:].split()[0].decode("ascii") == chrom)
                continue
            if in_target:
                chunks.append(line.rstrip(b"\r\n"))
        proc_fa.terminate()
        proc_fa.wait()
        arr_ch = v03.LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
        L = len(arr_ch)
        assert L > 30_000_000

        GC_HALF, HALF_WIN, MIN_SEP = 25, 500, 32
        ok = (arr_ch < 4).astype(np.int32)
        cs_ok = np.empty(L + 1, dtype=np.int32); cs_ok[0] = 0; np.cumsum(ok, out=cs_ok[1:])
        valid51 = np.zeros(L, dtype=bool)
        valid51[GC_HALF : L - GC_HALF] = (cs_ok[2 * GC_HALF + 1 :] - cs_ok[: -(2 * GC_HALF + 1)]) == (2 * GC_HALF + 1)
        is_gc = ((arr_ch == 1) | (arr_ch == 2)).astype(np.int32)
        cs_gc = np.empty(L + 1, dtype=np.int32); cs_gc[0] = 0; np.cumsum(is_gc, out=cs_gc[1:])
        gc51 = np.zeros(L, dtype=np.int16)
        gc51[GC_HALF : L - GC_HALF] = (cs_gc[2 * GC_HALF + 1 :] - cs_gc[: -(2 * GC_HALF + 1)]).astype(np.int16)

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
            rec = v03.RAW_TO_PYR.get((ref, alt))
            if rec is None:
                continue
            pos0 = int(ps[1]) - 1
            if pos0 < HALF_WIN + GC_HALF or pos0 >= L - HALF_WIN - GC_HALF or not valid51[pos0]:
                continue
            cid, rcf = rec
            if "ACGT"[int(arr_ch[pos0])] != ref:
                continue
            if cid < 3:
                p1_b = int(3 - arr_ch[pos0 - 1]) if rcf else int(arr_ch[pos0 + 1])
                if p1_b == 2:
                    continue
            skey = (pos0, cid)
            if skey in seen_pos:
                continue
            seen_pos.add(skey)
            snv_pos.append(pos0); snv_cls.append(cid); snv_rc.append(rcf)
        proc_v.wait()

        pos_a = np.array(snv_pos, dtype=np.int64)
        cls_a = np.array(snv_cls, dtype=np.int8)
        rc_a = np.array(snv_rc, dtype=bool)
        offs_rel = np.array(v03.OFFSETS_20, dtype=np.int64)
        N_snv = len(pos_a)
        fg_arr = arr_ch[pos_a[:, None] + offs_rel[None, :]]
        fg_arr[rc_a] = v03.COMP_LUT[fg_arr[rc_a, ::-1]]
        tri_fg = fg_arr[:, 9].astype(np.int32) * 4 + fg_arr[:, 10].astype(np.int32)
        print(f"[1000G {chrom}] Loaded N={N_snv:,} PASS repeat-masked non-CpG SNVs ({time.time()-t0:.1f}s)", flush=True)

        subs = wp.build_named_subspaces()
        B_even = subs["V4_rc_even_6df"]
        is_vcn = fg_arr[:, 9] != 3

        def eval_h5(m_a: np.ndarray, m_b: np.ndarray) -> dict:
            m = m_a | m_b
            y = m_b[m].astype(np.int8)
            a_m, tr_m, p_m = fg_arr[m], tri_fg[m], pos_a[m]
            i2, i3 = v03.OFF_IDX_20[2], v03.OFF_IDX_20[3]
            t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, tr_m, i2, i3)
            res = wp.score_and_fisher_2sample(t0_t, t1_t)
            U, I = res["U"], res["I"]
            c7 = v03.cond_odd_given_rceven6_linear_vec(I, b_odd, B_even)
            alpha = float(c7 @ U)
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
            _, inv_b = np.unique(p_m // 50_000, return_inverse=True)
            K_b = int(inv_b.max()) + 1
            U_blk = np.zeros((K_b, 9), dtype=np.float64)
            Qv = wp.Q_V4[cell]
            for q in range(9):
                U_blk[:, q] = np.bincount(inv_b, weights=resid * Qv[:, q], minlength=K_b)
            V_sand = U_blk.T @ U_blk
            se_sand = math.sqrt(max(float(c7 @ V_sand @ c7), 1e-18))
            z_sand = alpha / se_sand
            return {
                "n_a": int(m_a.sum()), "n_b": int(m_b.sum()), "n_blocks_50kb": K_b,
                "alpha_odd_cond_rc_even6": round(alpha, 4), "se_sand": round(se_sand, 4),
                "Z_odd_cond_rc_even6_sand": round(z_sand, 2),
                "p_2s_sand": float(f"{2.0 * norm.sf(abs(z_sand)):.3e}"),
            }

        h5a = eval_h5(is_vcn & (cls_a == 0), is_vcn & (cls_a == 1))
        h5b = eval_h5(is_vcn & (cls_a == 0), is_vcn & (cls_a == 2))
        h5_sec = eval_h5(is_vcn & (cls_a == 2), is_vcn & (cls_a == 1))

        rng = np.random.default_rng(2026120491)
        cand_offsets = np.concatenate([np.arange(-HALF_WIN, -MIN_SEP + 1), np.arange(MIN_SEP, HALF_WIN + 1)])
        N_CTRL = 2
        phys = wp.build_biophys_subspaces()
        B_phys3, B_rce, B_rco = phys["phys_dG_Roll_Twist_3df"], subs["V4_rc_even_6df"], subs["V4_rc_odd_3df"]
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
            ch_fg, ch_bg, ch_pf, ch_pb = [], [], [], []
            for idx_i in idxs:
                pos0 = int(pos_a[idx_i])
                l_b, r_b = int(fg_arr[idx_i, 9]), int(fg_arr[idx_i, 10])
                gc_t = int(gc51[pos0])
                cpos = pos0 + cand_offsets
                cpos = cpos[valid51[cpos] & (np.abs(gc51[cpos] - gc_t) <= 1)]
                if len(cpos) < N_CTRL:
                    continue
                cb0 = arr_ch[cpos]
                gf = cpos[(cb0 == pyr_b) & (arr_ch[cpos - 1] == l_b) & (arr_ch[cpos + 1] == r_b)]
                gr = cpos[(cb0 == rc_b) & (arr_ch[cpos + 1] == (3 - l_b)) & (arr_ch[cpos - 1] == (3 - r_b))]
                ng = len(gf) + len(gr)
                if ng < N_CTRL:
                    continue
                pick = rng.choice(ng, size=N_CTRL, replace=False)
                ch_fg.append(fg_arr[idx_i]); ch_pf.append(pos0)
                for pi in pick:
                    if pi < len(gf):
                        cp = gf[pi]; ch_bg.append(arr_ch[cp + offs_rel])
                    else:
                        cp = gr[pi - len(gf)]; ch_bg.append(v03.COMP_LUT[arr_ch[cp + offs_rel][::-1]])
                    ch_pb.append(int(cp))
            if not ch_fg:
                continue
            f_a, b_a = np.vstack(ch_fg), np.vstack(ch_bg)
            n_h4_fg += len(f_a)
            arr_c = np.vstack([f_a, b_a])
            grp_c = np.concatenate([np.ones(len(f_a), dtype=np.int8), np.zeros(len(b_a), dtype=np.int8)])
            pos_c = np.concatenate([np.array(ch_pf, dtype=np.int64), np.array(ch_pb, dtype=np.int64)])
            tri_c = arr_c[:, 9].astype(np.int32) * 4 + arr_c[:, 10].astype(np.int32)
            blk_c = pos_c // 50_000
            for pr in target_pairs:
                i1, i2 = v03.OFF_IDX_20[pr[0]], v03.OFF_IDX_20[pr[1]]
                t0_c, t1_c = wp.build_stratified_2sample_tables(arr_c, grp_c, tri_c, i1, i2)
                rc = wp.score_and_fisher_2sample(t0_c, t1_c)
                U_tot[pr] += rc["U"]; I_tot[pr] += rc["I"]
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
            V_s = 0.5 * (Ublk_tot[pr].T @ Ublk_tot[pr] + (Ublk_tot[pr].T @ Ublk_tot[pr]).T)
            T9_sand = float(max(0.0, U @ (np.linalg.pinv(V_s, rcond=wp.PINV_RCOND) @ U)))
            u_p3 = B_phys3.T @ U
            V_p3 = B_phys3.T @ V_s @ B_phys3
            T_p3_sand = float(max(0.0, u_p3 @ (np.linalg.pinv(V_p3, rcond=wp.PINV_RCOND) @ u_p3)))
            c_rce = wp.conditional_subspace_test(U, I, B_rce)
            c_rco = wp.conditional_subspace_test(U, I, B_rco)
            return {
                "pair": list(pr), "n_fg_matched": int(n_h4_fg),
                "T9_sand": round(T9_sand, 2), "p_T9_sand": float(f"{chi2.sf(T9_sand, df=9):.3e}"),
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
        p_holm2 = v03.holm_adjust(p_raw2)
        decisions2 = {
            "H4a": bool(p_holm2["H4a_m5m4_dG_Roll_Twist_3df_sand"] < 0.05 and h4a["rc_even_dominates"]),
            "H4b": bool(p_holm2["H4b_m5m3_T9_sand"] < 0.05 and h4b["rc_even_dominates"]),
            "H5a": bool(p_holm2["H5a_VCN_CG_vs_CT_Zodd_sand_2s"] < 0.05 and h5a["Z_odd_cond_rc_even6_sand"] > 0),
            "H5b": bool(p_holm2["H5b_VCN_CA_vs_CT_Zodd_sand_2s"] < 0.05 and h5b["Z_odd_cond_rc_even6_sand"] > 0),
        }
        return {
            "chrom": chrom,
            "provenance_note": "third_same_individual_independent_chromosome_1000G_chr20",
            "n_pass_noncpg_snvs": N_snv,
            "H4a_m5m4_biophys": h4a, "H4b_m5m3_palindromic": h4b,
            "H5a_VCN_CG_vs_CT": h5a, "H5b_VCN_CA_vs_CT": h5b,
            "H5_secondary_VCN_CG_vs_CA": h5_sec,
            "family2_holm_p": p_holm2, "family2_pass_at_005": decisions2,
        }
    finally:
        v03.guard_path = orig_guard


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--split", choices=["dev", "val_dev", "vault_final"], default="dev")
    ap.add_argument("--confirm-audit1-go", action="store_true")
    ap.add_argument("--confirm-audit2-preunseal-go", action="store_true")
    ap.add_argument("--out-path", type=str, default=None, help="Optional output path (e.g. /tmp/ for regression checks).")
    args = ap.parse_args()

    if args.split in ("dev", "val_dev"):
        if args.split == "val_dev" and not args.confirm_audit1_go:
            raise RuntimeError("SEALED: --split val_dev requires --confirm-audit1-go.")
        out_path = Path(args.out_path) if args.out_path else (SCRIPT_DIR.parent / "results" / (
            "v03_dev_dryrun_confirmatory.json" if args.split == "dev" else "v03_val_dev_confirmatory.json"
        ))
        if args.split == "val_dev" and args.out_path is None and out_path.exists():
            raise RuntimeError(f"ONE-SHOT GUARD: {out_path} already exists.")
        t0 = time.time()
        for p, sha in v03.EXPECTED_SHA.items():
            v03.guard_path(p, args.split)
            v03.verify_sha256(p, sha)
        v03.guard_path(v03.MAF_GZ, args.split)
        vcf_target = v03.GERMLINE_DIR / f"1000g_30x_{'chr22' if args.split == 'dev' else 'chr18'}.annotated.vcf.gz"
        v03.guard_path(vcf_target, args.split)
        runtime_shas = {
            v03.MAF_GZ.name: _sha256(v03.MAF_GZ),
            v03.PROB_CSV.name: _sha256(v03.PROB_CSV),
            vcf_target.name: _sha256(vcf_target),
        }
        tmpl = json.loads(v03.TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
        b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64); b_23 /= np.linalg.norm(b_23)
        subs = wp.build_named_subspaces()
        b_odd = (subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T) @ b_23; b_odd /= np.linalg.norm(b_odd)
        fam1 = v03.run_pcawg_family(args.split, b_23, b_odd)
        fam2 = v03.run_germline_family(args.split, b_odd)
        out = {
            "split": args.split,
            "runtime_sec": round(time.time() - t0, 2),
            "runtime_input_sha256": runtime_shas,
            "family1_pcawg_somatic": fam1,
            "family2_1000g_germline": fam2,
        }
        out_path.write_text(json.dumps(out, indent=2) + "\n")
        print(f"[REPRO {args.split.upper()}] Saved {out_path} ({out['runtime_sec']}s)", flush=True)
        return

    # VAULT_FINAL one-shot confirmatory path
    if not args.confirm_audit2_preunseal_go:
        raise RuntimeError("SEALED: --split vault_final requires --confirm-audit2-preunseal-go after Claude Fable pre-unseal GO.")
    out_path = Path(args.out_path) if args.out_path else (SCRIPT_DIR.parent / "results" / "v04_vault_final_confirmatory.json")
    if out_path.exists():
        raise RuntimeError(f"ONE-SHOT GUARD: {out_path} already exists; refusing to overwrite VAULT_FINAL output.")

    t0 = time.time()
    for p, sha in v03.EXPECTED_SHA.items():
        v03.verify_sha256(p, sha)
    chr20_vcf = v03.GERMLINE_DIR / "1000g_30x_chr20.annotated.vcf.gz"
    runtime_shas = {
        NONPCAWG_WGS_SIMPLE.name: _sha256(NONPCAWG_WGS_SIMPLE),
        NONPCAWG_WGS_EXP.name: _sha256(NONPCAWG_WGS_EXP),
        NONPCAWG_REF_SIG.name: _sha256(NONPCAWG_REF_SIG),
        chr20_vcf.name: _sha256(chr20_vcf),
    }

    tmpl = json.loads(v03.TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64); b_23 /= np.linalg.norm(b_23)
    subs = wp.build_named_subspaces()
    b_odd = (subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T) @ b_23; b_odd /= np.linalg.norm(b_odd)

    fam1 = run_nonpcawg_family1(b_23, b_odd)
    fam2 = run_germline_chr20(b_odd)

    out = {
        "split": "vault_final",
        "runtime_sec": round(time.time() - t0, 2),
        "runtime_input_sha256": runtime_shas,
        "family1_nonpcawg_wgs": fam1,
        "family2_1000g_chr20": fam2,
    }
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print("\n=== CONFIRMATORY SUMMARY (VAULT_FINAL) ===")
    print("Family 1 (nonPCAWG WGS):", json.dumps(fam1["family1_pass_at_005"]), "| Holm p:", fam1["family1_holm_p"])
    print("Family 2 (1000G chr20):", json.dumps(fam2["family2_pass_at_005"]), "| Holm p:", fam2["family2_holm_p"])
    print(f"[SAVED] {out_path} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

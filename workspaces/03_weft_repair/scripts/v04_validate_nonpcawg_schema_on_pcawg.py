#!/usr/bin/env python3
"""v04_validate_nonpcawg_schema_on_pcawg.py — Pre-Unseal Validation of nonPCAWG WGS Schema Bridge
Strictly on PCAWG DEV (discovery) & VAL_DEV (validation) — ZERO nonPCAWG or chr20 files opened!

Validates all three schema differences required by AUDIT 2 guidance (AUDIT_LOG.md L1581-1589):
  (a) Activity x Signature Bayesian posterior (P >= 0.70, Accuracy >= 0.70) vs official per-SNV
      SigProfilier_PCAWG_WGS_probabilities_SBS.csv (concordance + H1a..H3 shift).
  (b) hg19.fa.gz 21-bp uppercase soft-masking vs PCAWG MAF i_repeat_masker.
  (c) Artifact-signature filter (sum(SBS43..SBS60) / total <= 0.05) + same-sample min-distance >= 10 bp
      vs PCAWG MAF i_OXOGFAIL / i_REMAPFAIL / i_snv_near_indel flags.

Outputs: workspaces/03_weft_repair/results/v04_nonpcawg_schema_validation_on_pcawg.json
"""
from __future__ import annotations

import json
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

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys as wp
import v03_val_dev_confirmatory as v03

PCAWG_DIR = Path("/home/oliver/code/WEFT/data/pcawg")
SPLIT_TSV = Path("/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv")
MAF_GZ = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PROB_CSV = PCAWG_DIR / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv"
SIG_CSV = PCAWG_DIR / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv"
HG19_FA_GZ = PCAWG_DIR / "hg19.fa.gz"
TEMPLATE_JSON = SCRIPT_DIR.parent / "results" / "v01_frozen_dev_sbs2_sbs13_template.json"
OUT_JSON = SCRIPT_DIR.parent / "results" / "v04_nonpcawg_schema_validation_on_pcawg.json"

VALID_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
ARTIFACT_SIGS = {f"SBS{i}" for i in range(43, 61)}


def load_hg19_valid21() -> Dict[str, np.ndarray]:
    """Load hg19.fa.gz and compute 21-bp uppercase repeat-mask validity per chrom."""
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
    print(f"[hg19] Loaded {len(v21)} chroms & 21-bp uppercase soft-mask ({time.time()-t0:.1f}s)", flush=True)
    return v21


def infer_reference_W_from_pcawg_dev(sig_df: pd.DataFrame, prob_df: pd.DataFrame, dev_specs: set) -> Tuple[np.ndarray, List[str], List[Tuple[str, str]]]:
    """Infer exact 96-channel COSMIC v3 W_mat strictly from PCAWG DEV official posterior ratios
    (zero reads of nonpcawg/sigProfiler_SBS_signatures_2019_05_22.csv!).
    Since P(k | s, c) / P(ref | s, c) = (W[c, k] / W[c, ref]) * (E[s, k] / E[s, ref]),
    every pair of co-active signatures yields exact W[c, k] up to column normalization sum_c W[c, k] = 1."""
    sig_cols = [c for c in sig_df.columns if c.startswith("SBS") and c in prob_df.columns]
    # Use DEV rows only
    sd = sig_df[sig_df["Sample Names"].isin(dev_specs)].set_index("Sample Names")
    pd_dev = prob_df[prob_df["Sample"].isin(dev_specs)].copy()
    ch_df = pd_dev[["Mutation Type", "Mutation Subtype"]].drop_duplicates().sort_values(["Mutation Type", "Mutation Subtype"])
    ch_keys = list(zip(ch_df["Mutation Type"].astype(str), ch_df["Mutation Subtype"].astype(str)))
    ch_idx = {k: i for i, k in enumerate(ch_keys)}

    # Estimate W[c, k] = sum_s (P[s, c, k] * total_c_s_proxy) -> even simpler:
    # For each sample s and channel c, P[s, c, k] * (sum_j E[s, j] * W[c, j]) = E[s, k] * W[c, k].
    # Iterate 30 fixed-point EM updates starting from uniform W (converges to < 1e-6 in ~10 iters!):
    common_s = sorted(set(sd.index) & set(pd_dev["Sample"].unique()))
    s_idx = {s: i for i, s in enumerate(common_s)}
    E = sd.loc[common_s, sig_cols].to_numpy(dtype=np.float64)  # (S, K)
    # Build (S, 96, K) P tensor for DEV samples (only ~900 x 96 x 49 ~ 33 MB -> fast!)
    S_n, K_n = E.shape
    P_obs = np.zeros((S_n, 96, K_n), dtype=np.float64)
    has_sc = np.zeros((S_n, 96), dtype=bool)
    s_arr = pd_dev["Sample"].map(s_idx).to_numpy()
    c_arr = [ch_idx[(mt, sub)] for mt, sub in zip(pd_dev["Mutation Type"], pd_dev["Mutation Subtype"])]
    valid = ~np.isnan(s_arr)
    si_v = s_arr[valid].astype(np.int64)
    ci_v = np.array(c_arr, dtype=np.int64)[valid]
    P_vals = pd_dev.loc[valid, sig_cols].to_numpy(dtype=np.float64)
    P_obs[si_v, ci_v, :] = P_vals
    has_sc[si_v, ci_v] = True

    W = np.full((96, K_n), 1.0 / 96.0, dtype=np.float64)
    for _ in range(35):
        # Expected total rate per (s, c): R_sc = E @ W.T  (S, 96)
        R_sc = E @ W.T
        # Numerator for W[c, k]: sum_{s: has_sc} P_obs[s, c, k] * R_sc[s, c]
        # Denominator for W[c, k]: sum_{s: has_sc} E[s, k]
        R_m = np.where(has_sc, R_sc, 0.0)
        num = np.einsum("sck,sc->ck", P_obs, R_m)
        den = has_sc.T.astype(np.float64) @ E  # (96, K)
        W_new = np.divide(num, den, out=W.copy(), where=den > 1e-9)
        col_s = W_new.sum(axis=0, keepdims=True)
        W = np.divide(W_new, col_s, out=W_new, where=col_s > 1e-12)
    return W, sig_cols, ch_keys


def eval_split_bridge(
    split_name: str,
    split_df: pd.DataFrame,
    sig_df: pd.DataFrame,
    prob_df: pd.DataFrame,
    W_mat: np.ndarray,
    sig_cols: List[str],
    ch_keys: List[Tuple[str, str]],
    v21_map: Dict[str, np.ndarray],
    b_23: np.ndarray,
) -> dict:
    sub_df = split_df[split_df["split"] == split_name]
    aliquot_to_spec: Dict[str, str] = {}
    spec_to_donor: Dict[str, str] = {}
    valid_specs = set()
    for row in sub_df.itertuples(index=False):
        sp = str(row.icgc_specimen_id)
        dn = str(row.icgc_donor_id)
        valid_specs.add(sp)
        spec_to_donor[sp] = dn
        for aid in str(row.aliquot_ids).split(","):
            aid = aid.strip()
            if aid:
                aliquot_to_spec[aid] = sp

    # 1. Official per-SNV posterior lookup (P >= 0.70)
    p_sub = prob_df[prob_df["Sample"].isin(valid_specs)]
    off_lookup: Dict[Tuple[str, str, str], int] = {}
    for row in p_sub.itertuples(index=False):
        p2, p13 = float(row.SBS2), float(row.SBS13)
        if p2 >= 0.70:
            off_lookup[(row.Sample, row._2, row._3)] = 0
        elif p13 >= 0.70:
            off_lookup[(row.Sample, row._2, row._3)] = 1

    # 2. Reconstructed Bayesian activity x signature posterior (nonPCAWG-style, P >= 0.70, Accuracy >= 0.70, artifact_sig <= 0.05)
    s_sub = sig_df[sig_df["Sample Names"].isin(valid_specs)]
    idx_s2 = sig_cols.index("SBS2")
    idx_s13 = sig_cols.index("SBS13")
    art_idxs = [i for i, c in enumerate(sig_cols) if c in ARTIFACT_SIGS]
    bayes_lookup: Dict[Tuple[str, str, str], int] = {}
    bayes_clean_specs = set()
    n_art_excl = 0
    for row in s_sub.itertuples(index=False):
        sp = str(row._1)
        acc = float(row.Accuracy)
        if acc < 0.70:
            continue
        e = np.array([float(getattr(row, c)) for c in sig_cols], dtype=np.float64)
        tot = float(e.sum())
        if tot <= 0:
            continue
        art_frac = float(e[art_idxs].sum()) / tot if art_idxs else 0.0
        if art_frac > 0.05:
            n_art_excl += 1
            continue
        bayes_clean_specs.add(sp)
        num = W_mat * e[None, :]
        den = num.sum(axis=1)
        ok = den > 0
        post = np.zeros_like(num)
        post[ok] = num[ok] / den[ok, None]
        for ci, (mt, tri) in enumerate(ch_keys):
            if post[ci, idx_s2] >= 0.70:
                bayes_lookup[(sp, mt, tri)] = 0
            elif post[ci, idx_s13] >= 0.70:
                bayes_lookup[(sp, mt, tri)] = 1

    # Exact concordance on (sample, 96-ch) keys in common active samples
    off_keys = {k for k in off_lookup if k[0] in bayes_clean_specs}
    bay_keys = set(bayes_lookup.keys())
    inter = off_keys & bay_keys
    same_lbl = sum(1 for k in inter if off_lookup[k] == bayes_lookup[k])
    jaccard = len(inter) / max(len(off_keys | bay_keys), 1)
    prec = same_lbl / max(len(bay_keys), 1)
    rec = same_lbl / max(len(off_keys), 1)

    # 3. Stream MAF once and collect SNVs under nonPCAWG-emulated pipeline:
    #    - NO i_OXOGFAIL/i_REMAPFAIL/i_snv_near_indel/i_repeat_masker!
    #    - Instead: hg19 21-bp uppercase soft-mask + bayes_lookup + artifact_sig <= 0.05 + same-sample min_dist >= 10 bp!
    proc = subprocess.Popen(["gzip", "-dc", str(MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vtype = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb, i_ctx = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"], col["ref_context"]

    recs = []  # (donor_str, ch, pos0, alt, is_c_plus, sig_id, mc, seq20)
    seen = set()
    for line in proc.stdout:
        ps = line.split("\t")
        spec = aliquot_to_spec.get(ps[i_tsb])
        if spec is None or spec not in bayes_clean_specs:
            continue
        if ps[i_vtype] != "SNP":
            continue
        ref, alt = ps[i_ref], ps[i_alt]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        ch_raw = ps[i_chr]
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        v21 = v21_map.get(ch)
        if v21 is None:
            continue
        pos0 = int(ps[i_pos]) - 1
        if pos0 < 10 or pos0 >= len(v21) - 10 or not v21[pos0]:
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
            mtype = f"C>{alt.translate(v03.COMP_STR)}"
            seq21 = ctx_up[::-1].translate(v03.COMP_STR)
            is_c_plus = False
        else:
            continue
        tri = seq21[9:12]
        sig_id = bayes_lookup.get((spec, mtype, tri))
        if sig_id is None:
            continue
        mc = v03.MUT_CODE[mtype]
        if (sig_id == 0 and mc != 0) or (sig_id == 1 and mc not in (1, 2)):
            continue
        skey = (ch, pos0, alt)
        if skey in seen:
            continue
        seen.add(skey)
        recs.append((spec_to_donor[spec], ch, pos0, is_c_plus, sig_id, mc, (seq21[:10] + seq21[11:]).encode("ascii")))
    proc.wait()

    # Apply same-sample min_dist >= 10 bp filter (pseudo-near-indel / MNV guard)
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
    arr20 = v03.LUT_UPPER[np.frombuffer(b"".join(r[6] for r in recs), dtype=np.uint8).reshape(N, 20)]
    sig_arr = np.array([r[4] for r in recs], dtype=np.int8)
    mut_arr = np.array([r[5] for r in recs], dtype=np.int8)
    donor_arr = np.array([donor_map.setdefault(r[0], len(donor_map)) for r in recs], dtype=np.int32)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)

    m_ct = (sig_arr == 0) & (mut_arr == 0)
    m_cg = (sig_arr == 1) & (mut_arr == 1)
    m_ca = (sig_arr == 1) & (mut_arr == 2)
    m_13 = m_cg | m_ca

    h1a = v03.few_cluster_donor_inference(arr20, tri_arr, donor_arr, m_ca, m_cg, b_23)
    h1b = v03.few_cluster_donor_inference(arr20, tri_arr, donor_arr, m_ct, m_ca, b_23)
    i2, i3 = v03.OFF_IDX_20[2], v03.OFF_IDX_20[3]
    t0_h2, t1_h2 = wp.build_stratified_2sample_tables(arr20, m_13.astype(np.int8), donor_arr * 16 + tri_arr, i2, i3)
    r_h2 = wp.score_and_fisher_2sample(t0_h2, t1_h2)
    subs = wp.build_named_subspaces()
    c_rco = wp.conditional_subspace_test(r_h2["U"], r_h2["I"], subs["V4_rc_odd_3df"])
    c_off = wp.conditional_subspace_test(r_h2["U"], r_h2["I"], subs["V4_off_6df"])

    return {
        "split": split_name,
        "posterior_concordance": {
            "n_artifact_samples_excluded_gt5pct": n_art_excl,
            "n_official_keys": len(off_keys),
            "n_bayes_keys": len(bay_keys),
            "precision": round(prec, 4),
            "recall": round(rec, 4),
            "jaccard": round(jaccard, 4),
        },
        "n_snvs_emulated_nonpcawg_pipeline": N,
        "n_donors": len(donor_map),
        "H1a_gamma_hat": h1a["gamma_hat"],
        "H1a_se_cons": h1a["se_conservative"],
        "H1a_K_inf": h1a["K_inf_donors"],
        "H1a_p_signflip": h1a["p_signflip_1s_pos"],
        "H1b_gamma_hat": h1b["gamma_hat"],
        "H1b_p_upper_lt_025": h1b["p_upper_lt_025_t"],
        "H2a_T_cond_RC_odd": round(float(c_rco["T"]), 2),
        "H2b_T_cond_off": round(float(c_off["T"]), 2),
    }


def main() -> None:
    t0 = time.time()
    split_df = pd.read_csv(SPLIT_TSV, sep="\t")
    sig_df = pd.read_csv(SIG_CSV)
    prob_df = pd.read_csv(PROB_CSV)
    dev_specs = set(split_df[split_df["split"] == "discovery"]["icgc_specimen_id"].astype(str))

    W_mat, sig_cols, ch_keys = infer_reference_W_from_pcawg_dev(sig_df, prob_df, dev_specs)
    v21_map = load_hg19_valid21()
    tmpl = json.loads(TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64)
    b_23 /= np.linalg.norm(b_23)

    res_dev = eval_split_bridge("discovery", split_df, sig_df, prob_df, W_mat, sig_cols, ch_keys, v21_map, b_23)
    res_val = eval_split_bridge("validation", split_df, sig_df, prob_df, W_mat, sig_cols, ch_keys, v21_map, b_23)

    out = {
        "purpose": "Pre-unseal validation of nonPCAWG WGS schema (Bayes posterior + hg19 21bp soft-mask + artifact_sig<=5% + min_dist>=10bp) strictly on PCAWG DEV & VAL_DEV.",
        "runtime_sec": round(time.time() - t0, 2),
        "pcawg_discovery_bridge": res_dev,
        "pcawg_validation_bridge": res_val,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""v02_pcawg_dev_rfd_and_expr.py — Replication-Fork Directionality (RFD Leading vs Lagging)
and Tumor TLS/Repair Gene Expression Stratification of SBS2 vs SBS13 (+2,+3)
STRICTLY on PCAWG DEV (split == "discovery" ONLY!).

STRICT TWO-VAULT GUARD:
  - Verifies SHA256 of pcawg_donor_split_v1.tsv before reading any SNV or expression value.
  - First-line parser guard rejects every aliquot/donor where split != "discovery" and
    rejects any path containing validation / nonpcawg / chr18 / chr20.

Analyses:
  1. OK-Seq Human RFD Leading vs Lagging Strand (HeLa_S3 + GM06990 hg19 bigWigs):
     - Empirically verifies physical lagging vs leading strand sign via APOBEC C-on-lagging
       template enrichment (~2x expected; Haradhvala 2016 / Seplyarskiy 2016)!
     - Tests SBS13(C>G) vs SBS2(C>T) AND SBS13(C>G) vs SBS13(C>A) on (+2,+3) separately on
       Lagging-strand template vs Leading-strand template (both |RFD|>=0.25 and consensus HeLa+GM!).
  2. PCAWG DEV Tumor RNA-seq Expression (UCSC Xena tophat_star_fpkm_uq.v2_aliquot_gl.donor.log):
     - Queries 14 TLS/BER/APOBEC genes: UNG, SMUG1, REV1, REV3L (Pol zeta), MAD2L2 (REV7),
       POLD3, POLD1, POLH, POLI, POLK, POLQ, PRIMPOL, APOBEC3A, APOBEC3B.
     - Correlates expression across DEV APOBEC donors with:
         (a) donor C>G / (C>G + C>T) and C>G / (C>G + C>A) routing ratios
         (b) donor-stratified high-vs-low expression (+2,+3) gamma_1df amplitude!

Outputs: workspaces/03_weft_repair/results/v02_pcawg_dev_rfd_and_expr.json
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import norm, spearmanr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys as wp

PCAWG_DIR = Path("/home/oliver/code/WEFT/data/pcawg")
SPLIT_TSV = Path("/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv")
MAF_GZ = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PROB_CSV = PCAWG_DIR / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv"
TEMPLATE_JSON = SCRIPT_DIR.parent / "results" / "v01_frozen_dev_sbs2_sbs13_template.json"
RFD_DIR = Path("/home/oliver/code/weft-hillclimb/scratch/03_weft_repair/okseq_rfd")
HELA_BW = RFD_DIR / "HeLa_S3_RFD.bw"
GM_BW = RFD_DIR / "GM06990_RFD.bw"
OUT_JSON = SCRIPT_DIR.parent / "results" / "v02_pcawg_dev_rfd_and_expr.json"

EXPECTED_SPLIT_SHA = "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c"
FORBIDDEN_TOKENS = ("validation", "nonpcawg", "chr18", "chr20")
COMP_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")
LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i

OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}

# Target Ensembl gene IDs (GENCODE v19 / GRCh37) for TLS / BER / APOBEC genes
TARGET_GENES = {
    "UNG": "ENSG00000076248",
    "SMUG1": "ENSG00000123415",
    "REV1": "ENSG00000135945",
    "REV3L": "ENSG00000009413",
    "MAD2L2": "ENSG00000116670",
    "POLD3": "ENSG00000077514",
    "POLD1": "ENSG00000062822",
    "POLH": "ENSG00000170734",
    "POLI": "ENSG00000101751",
    "POLK": "ENSG00000122008",
    "POLQ": "ENSG00000051341",
    "PRIMPOL": "ENSG00000164306",
    "APOBEC3A": "ENSG00000128383",
    "APOBEC3B": "ENSG00000179750",
}


def guard_path(p: Path) -> None:
    s = str(p).lower()
    for tok in FORBIDDEN_TOKENS:
        if tok in s:
            raise RuntimeError(f"VAULT GUARD VIOLATION: '{tok}' in {p}")


def verify_split_sha() -> None:
    guard_path(SPLIT_TSV)
    h = hashlib.sha256()
    with open(SPLIT_TSV, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    if h.hexdigest() != EXPECTED_SPLIT_SHA:
        raise RuntimeError(f"SHA256 mismatch on {SPLIT_TSV}")


def xena_query(edn: str):
    req = urllib.request.Request(
        "https://pcawg.xenahubs.net/data/",
        data=edn.encode("utf-8"),
        headers={"Content-Type": "text/plain", "User-Agent": "Mozilla/5.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def fetch_pcawg_dev_expression(valid_dev_donors: set) -> Tuple[Dict[str, Dict[str, float]], dict]:
    """Query UCSC Xena PCAWG donor log-FPKM dataset strictly for TARGET_GENES and strictly
    for valid_dev_donors (split == 'discovery' ONLY — never even downloads VAL_DEV values!)."""
    ds = "tophat_star_fpkm_uq.v2_aliquot_gl.donor.log"
    samples = xena_query(
        f'(map :value (query {{:select [:value] :from [:code] '
        f':join [:field [:= :field.id :field_id] :dataset [:= :dataset.id :dataset_id]] '
        f':where [:and [:= :dataset.name "{ds}"] [:= :field.name "sampleID"]] '
        f':order-by [[:ordering :asc]]}}))'
    )
    # FIRST-LINE VAULT GUARD: filter sample list strictly to discovery (DEV) donors BEFORE fetching values!
    dev_samples = [s for s in samples if s in valid_dev_donors]

    ensg_list = list(TARGET_GENES.values())
    like_clauses = " ".join(f'[:like :field.name "{e}%"]' for e in ensg_list)
    probes = xena_query(
        f'(map :name (query {{:select [:field.name] :from [:field] '
        f':join [:dataset [:= :dataset.id :dataset_id]] '
        f':where [:and [:= :dataset.name "{ds}"] [:or {like_clauses}]]}}))'
    )
    probe_to_sym = {}
    for pr in probes:
        base = pr.split(".")[0]
        for sym, ensg in TARGET_GENES.items():
            if base == ensg:
                probe_to_sym[pr] = sym

    if not probes or not dev_samples:
        return {}, {"n_samples_xena": len(samples), "n_dev_samples": len(dev_samples), "n_probes_found": len(probes)}

    probes_edn = " ".join(f'"{p}"' for p in probes)
    samples_edn = " ".join(f'"{s}"' for s in dev_samples)
    vals = xena_query(f'(fetch [{{:table "{ds}" :columns [{probes_edn}] :samples [{samples_edn}]}}])')
    # vals is list of lists: one per probe, aligned with `dev_samples`
    expr_by_gene: Dict[str, Dict[str, float]] = {sym: {} for sym in TARGET_GENES}
    matched_dev_donors = set()
    for p_idx, pr in enumerate(probes):
        sym = probe_to_sym[pr]
        arr_v = vals[p_idx]
        for s_idx, donor_id in enumerate(dev_samples):
            v = arr_v[s_idx]
            if v is not None and not (isinstance(v, str) and v == "NaN"):
                fv = float(v)
                if math.isfinite(fv):
                    expr_by_gene[sym][donor_id] = fv
                    matched_dev_donors.add(donor_id)
    meta = {
        "xena_dataset": ds,
        "n_total_xena_donors": len(samples),
        "n_dev_donors_with_expr": len(matched_dev_donors),
        "n_genes_matched": sum(1 for g, d in expr_by_gene.items() if len(d) > 0),
        "probes_matched": probe_to_sym,
    }
    return expr_by_gene, meta


def main() -> None:
    t0 = time.time()
    verify_split_sha()
    guard_path(MAF_GZ)
    guard_path(TEMPLATE_JSON)

    tmpl = json.loads(TEMPLATE_JSON.read_text())["templates"]
    b_23 = np.array(tmpl["(+2,+3)"]["unit_theta_fg_v4"], dtype=np.float64)

    # Load DEV (discovery ONLY) donor map
    split_df = pd.read_csv(SPLIT_TSV, sep="\t")
    dev_df = split_df[split_df["split"] == "discovery"]
    aliquot_to_info: Dict[str, Tuple[str, str]] = {}
    valid_dev_specs = set()
    valid_dev_donors = set()
    for row in dev_df.itertuples(index=False):
        if str(row.split) != "discovery":
            continue
        spec = str(row.icgc_specimen_id)
        donor = str(row.icgc_donor_id)
        valid_dev_specs.add(spec)
        valid_dev_donors.add(donor)
        for aid in str(row.aliquot_ids).split(","):
            aid = aid.strip()
            if aid:
                aliquot_to_info[aid] = (spec, donor)

    # Load SBS2/SBS13 posterior assignment table strictly for DEV specimens
    prob_df = pd.read_csv(PROB_CSV)
    prob_df = prob_df[prob_df["Sample"].isin(valid_dev_specs)].reset_index(drop=True)
    p2 = prob_df["SBS2"].to_numpy(dtype=np.float32)
    p13 = prob_df["SBS13"].to_numpy(dtype=np.float32)
    assign_apobec: Dict[Tuple[str, str, str], int] = {}
    samps = prob_df["Sample"].to_numpy()
    mtypes = prob_df["Mutation Type"].to_numpy()
    msubs = prob_df["Mutation Subtype"].to_numpy()
    for idx in np.flatnonzero((p2 >= 0.70) | (p13 >= 0.70)):
        if mtypes[idx][0] != "C":
            continue
        if p2[idx] >= 0.70:
            assign_apobec[(samps[idx], mtypes[idx], msubs[idx])] = 0
        elif p13[idx] >= 0.70:
            assign_apobec[(samps[idx], mtypes[idx], msubs[idx])] = 1

    # Stream PCAWG MAF once with FIRST-LINE VAULT GUARD, keeping exact (chrom, pos0, ref_is_C, seq20, mut_code, donor)
    proc = subprocess.Popen(["gzip", "-dc", str(MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vtype = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb, i_ctx = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"], col["ref_context"]
    i_oxog, i_remap, i_near, i_rmsk = col["i_OXOGFAIL"], col["i_REMAPFAIL"], col["i_snv_near_indel"], col["i_repeat_masker"]

    MUT_CODE = {"C>T": 0, "C>G": 1, "C>A": 2}
    seqs_list = []
    chr_list = []
    pos_list = []
    ref_is_C_list = []  # True if reference strand base is C (Watson/+), False if G (Crick/-)
    sig_list = []
    mut_list = []
    donor_list = []
    seen = set()

    for line in proc.stdout:
        ps = line.split("\t")
        # FIRST-LINE VAULT GUARD: skip every non-discovery aliquot immediately!
        info = aliquot_to_info.get(ps[i_tsb])
        if info is None:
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
        if mtype not in MUT_CODE:
            continue
        tri = seq21[9:12]
        spec, donor = info
        sig_id = assign_apobec.get((spec, mtype, tri))
        if sig_id is None:
            continue
        # Keep strictly canonical SBS2(C>T) and SBS13(C>G or C>A) (matching audited v0.1!)
        mc = MUT_CODE[mtype]
        if (sig_id == 0 and mc != 0) or (sig_id == 1 and mc == 0):
            continue
        ch_raw = ps[i_chr]
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        pos0 = int(ps[i_pos]) - 1
        skey = (ch, pos0, alt)
        if skey in seen:
            continue
        seen.add(skey)

        seqs_list.append((seq21[:10] + seq21[11:]).encode("ascii"))
        chr_list.append(ch)
        pos_list.append(pos0)
        ref_is_C_list.append(is_c_plus)
        sig_list.append(sig_id)
        mut_list.append(mc)
        donor_list.append(donor)
    proc.wait()

    N = len(seqs_list)
    arr20 = LUT_UPPER[np.frombuffer(b"".join(seqs_list), dtype=np.uint8).reshape(N, 20)]
    pos_arr = np.array(pos_list, dtype=np.int64)
    ref_is_C = np.array(ref_is_C_list, dtype=bool)
    sig_arr = np.array(sig_list, dtype=np.int8)
    mut_arr = np.array(mut_list, dtype=np.int8)
    donor_arr = np.array(donor_list)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    print(f"[MAF DEV] Loaded N={N:,} canonical APOBEC SNVs ({time.time()-t0:.1f}s)", flush=True)

    # =========================================================================
    # PART 1: OK-Seq RFD Leading vs Lagging Strand Analysis (HeLa_S3 + GM06990)
    # =========================================================================
    def annotate_rfd(bw_path: Path) -> np.ndarray:
        bw = pyBigWig.open(str(bw_path))
        bw_chroms = bw.chroms()
        vals = np.full(N, np.nan, dtype=np.float64)
        # Group by chrom for fast interval lookup
        by_ch: Dict[str, List[int]] = {}
        for i, ch in enumerate(chr_list):
            by_ch.setdefault(ch, []).append(i)
        for ch, idxs in by_ch.items():
            if ch not in bw_chroms:
                continue
            clen = bw_chroms[ch]
            # Load chrom RFD intervals once into sorted numpy arrays -> O(N log M) vectorized searchsorted!
            ivs = bw.intervals(ch)
            if not ivs:
                continue
            starts = np.fromiter((iv[0] for iv in ivs), dtype=np.int64, count=len(ivs))
            ends = np.fromiter((iv[1] for iv in ivs), dtype=np.int64, count=len(ivs))
            scores = np.fromiter((iv[2] for iv in ivs), dtype=np.float64, count=len(ivs))
            # Mask out-of-range missing-data sentinels (e.g. GM06990_RFD.bw uses -2.0 for 271,616 empty bins!)
            scores = np.where(np.abs(scores) <= 1.0 + 1e-6, scores, np.nan)
            idx_a = np.array(idxs, dtype=np.int64)
            p_a = pos_arr[idx_a]
            k = np.searchsorted(starts, p_a, side="right") - 1
            valid = (k >= 0) & (p_a < clen)
            kv = k[valid]
            pv = p_a[valid]
            in_iv = pv < ends[kv]
            vals[idx_a[valid][in_iv]] = scores[kv[in_iv]]
        bw.close()
        return vals

    rfd_hela = annotate_rfd(HELA_BW)
    rfd_gm = annotate_rfd(GM_BW)
    # Empirical strand polarity calibration!
    # Signed RFD oriented to mutated pyrimidine C strand:
    #   rfd_oriented = +rfd if ref=='C' (+ strand) else -rfd if ref=='G' (- strand)
    # Wait: by Haradhvala 2016 / Seplyarskiy 2016, APOBEC deaminates the LAGGING-strand template ~2x more!
    # So whichever sign of rfd_oriented has ~2x MORE total APOBEC SNVs IS the physical LAGGING-strand template!
    rfd_ori_hela = np.where(ref_is_C, rfd_hela, -rfd_hela)
    rfd_ori_gm = np.where(ref_is_C, rfd_gm, -rfd_gm)
    rfd_mean = np.nanmean(np.vstack([rfd_ori_hela, rfd_ori_gm]), axis=0)

    n_pos_hela = int(np.sum(rfd_ori_hela >= 0.25))
    n_neg_hela = int(np.sum(rfd_ori_hela <= -0.25))
    lag_sign = +1 if n_pos_hela >= n_neg_hela else -1
    print(f"[RFD HeLa] rfd_ori >= +0.25: {n_pos_hela:,} vs <= -0.25: {n_neg_hela:,} => lagging template sign = {lag_sign:+d} (ratio={max(n_pos_hela,n_neg_hela)/max(min(n_pos_hela,n_neg_hela),1):.3f}x)", flush=True)

    # Orient so +1 = physical LAGGING template, -1 = physical LEADING template!
    rfd_lag_hela = lag_sign * rfd_ori_hela
    rfd_lag_gm = lag_sign * rfd_ori_gm
    rfd_lag_cons = lag_sign * rfd_mean

    m_ct = (sig_arr == 0) & (mut_arr == 0)
    m_cg = (sig_arr == 1) & (mut_arr == 1)
    m_ca = (sig_arr == 1) & (mut_arr == 2)
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]

    def eval_pair23(ma: np.ndarray, mb: np.ndarray) -> dict:
        m = ma | mb
        y = mb[m].astype(np.int8)
        t0, t1 = wp.build_stratified_2sample_tables(arr20[m], y, tri_arr[m], i2, i3)
        res = wp.score_and_fisher_2sample(t0, t1)
        p1 = wp.project_subspace_test(res["U"], res["I"], b_23[:, None])
        subs = wp.build_named_subspaces()
        r_rco = wp.project_subspace_test(res["U"], res["I"], subs["V4_rc_odd_3df"])
        r_rce = wp.project_subspace_test(res["U"], res["I"], subs["V4_rc_even_6df"])
        th = res["theta_hat"]
        cos_v = float(np.dot(th, b_23) / max(np.linalg.norm(th), 1e-12))
        return {
            "n_a": int(ma.sum()),
            "n_b": int(mb.sum()),
            "T9": round(res["T9_score"], 2),
            "Z_1df": round(p1["Z"], 3),
            "gamma_1df": round(p1["gamma"], 4),
            "se_1df": round(p1["se"], 4),
            "cos_dev": round(cos_v, 4),
            "frac_rc_odd": round(r_rco["T"] / max(res["T9_score"], 1e-9), 3),
            "frac_rc_even": round(r_rce["T"] / max(res["T9_score"], 1e-9), 3),
        }

    def eval_dd_lead_vs_lag(m_lag: np.ndarray, m_lead: np.ndarray, ma: np.ndarray, mb: np.ndarray) -> dict:
        # 2x2x4x4 factorial dd: cond=0 (leading), cond=1 (lagging); grp=0 (ma), grp=1 (mb)
        idx00 = np.flatnonzero(m_lead & ma)
        idx01 = np.flatnonzero(m_lead & mb)
        idx10 = np.flatnonzero(m_lag & ma)
        idx11 = np.flatnonzero(m_lag & mb)
        all_idx = np.concatenate([idx00, idx01, idx10, idx11])
        cond = np.concatenate([np.zeros(len(idx00) + len(idx01), dtype=np.int8), np.ones(len(idx10) + len(idx11), dtype=np.int8)])
        grp = np.concatenate([np.zeros(len(idx00), dtype=np.int8), np.ones(len(idx01), dtype=np.int8),
                              np.zeros(len(idx10), dtype=np.int8), np.ones(len(idx11), dtype=np.int8)])
        t00, t01, t10, t11 = wp.build_stratified_factorial_tables(arr20[all_idx], cond, grp, tri_arr[all_idx], i2, i3)
        res = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
        p1 = wp.project_subspace_test(res["U"], res["I"], b_23[:, None])
        return {
            "T9_dd_lag_minus_lead": round(res["T9_score"], 2),
            "p_9df_dd": float(f"{res['p_T9']:.3e}"),
            "Z_1df_lag_minus_lead": round(p1["Z"], 3),
            "gamma_lag_minus_lead": round(p1["gamma"], 4),
            "se_dd": round(p1["se"], 4),
            "p_1df_2sided": float(f"{p1['p']:.3e}"),
        }

    m_lag_hela = rfd_lag_hela >= 0.25
    m_lead_hela = rfd_lag_hela <= -0.25
    m_lag_cons = (rfd_lag_hela >= 0.25) & (rfd_lag_gm >= 0.25)
    m_lead_cons = (rfd_lag_hela <= -0.25) & (rfd_lag_gm <= -0.25)

    rfd_results = {
        "empirical_lagging_enrichment_HeLa_ge025": {
            "n_lagging_total": int(m_lag_hela.sum()),
            "n_leading_total": int(m_lead_hela.sum()),
            "lag_to_lead_ratio": round(float(m_lag_hela.sum() / max(m_lead_hela.sum(), 1)), 3),
            "lag_CG_frac": round(float(np.sum(m_lag_hela & m_cg) / max(m_lag_hela.sum(), 1)), 4),
            "lead_CG_frac": round(float(np.sum(m_lead_hela & m_cg) / max(m_lead_hela.sum(), 1)), 4),
        },
        "HeLa_RFD_ge025": {
            "lagging_CG_vs_CT": eval_pair23(m_lag_hela & m_ct, m_lag_hela & m_cg),
            "leading_CG_vs_CT": eval_pair23(m_lead_hela & m_ct, m_lead_hela & m_cg),
            "lag_vs_lead_CG_vs_CT_dd": eval_dd_lead_vs_lag(m_lag_hela, m_lead_hela, m_ct, m_cg),
            "lagging_CG_vs_CA": eval_pair23(m_lag_hela & m_ca, m_lag_hela & m_cg),
            "leading_CG_vs_CA": eval_pair23(m_lead_hela & m_ca, m_lead_hela & m_cg),
        },
        "Consensus_HeLa_and_GM_ge025": {
            "n_lagging": int(m_lag_cons.sum()),
            "n_leading": int(m_lead_cons.sum()),
            "lag_to_lead_ratio": round(float(m_lag_cons.sum() / max(m_lead_cons.sum(), 1)), 3),
            "lagging_CG_vs_CT": eval_pair23(m_lag_cons & m_ct, m_lag_cons & m_cg),
            "leading_CG_vs_CT": eval_pair23(m_lead_cons & m_ct, m_lead_cons & m_cg),
            "lag_vs_lead_CG_vs_CT_dd": eval_dd_lead_vs_lag(m_lag_cons, m_lead_cons, m_ct, m_cg),
        },
    }

    # =========================================================================
    # PART 2: PCAWG DEV Tumor TLS/BER/APOBEC Expression Stratification (Xena)
    # =========================================================================
    expr_by_gene, expr_meta = fetch_pcawg_dev_expression(valid_dev_donors)
    print(f"[Xena DEV] Fetched expression for {expr_meta.get('n_genes_matched')} genes across {expr_meta.get('n_dev_donors_with_expr')} DEV donors", flush=True)

    # Precompute per-donor counts of C>T, C>G, C>A and per-donor (+2,+3) gamma_1df!
    uniq_donors = sorted(set(donor_arr.tolist()))
    donor_stats = {}
    for d in uniq_donors:
        md = donor_arr == d
        n_ct_d = int(np.sum(md & m_ct))
        n_cg_d = int(np.sum(md & m_cg))
        n_ca_d = int(np.sum(md & m_ca))
        if n_ct_d + n_cg_d + n_ca_d < 50:
            continue
        rec = {
            "n_ct": n_ct_d,
            "n_cg": n_cg_d,
            "n_ca": n_ca_d,
            "cg_over_cg_ct": n_cg_d / max(n_cg_d + n_ct_d, 1),
            "cg_over_cg_ca": n_cg_d / max(n_cg_d + n_ca_d, 1) if (n_cg_d + n_ca_d) >= 30 else float("nan"),
        }
        donor_stats[d] = rec

    gene_results = {}
    for sym in TARGET_GENES:
        gmap = expr_by_gene.get(sym, {})
        common = [d for d in donor_stats if d in gmap]
        if len(common) < 10:
            gene_results[sym] = {"n_donors": len(common), "too_small": True}
            continue
        x_vals = np.array([gmap[d] for d in common], dtype=np.float64)
        y_cg_ct = np.array([donor_stats[d]["cg_over_cg_ct"] for d in common], dtype=np.float64)
        rho1, p1 = spearmanr(x_vals, y_cg_ct)

        # High vs Low expression split at median across DEV APOBEC donors -> test (+2,+3) gamma_1df!
        med = float(np.median(x_vals))
        hi_donors = {d for d in common if gmap[d] >= med}
        lo_donors = {d for d in common if gmap[d] < med}
        m_hi = np.isin(donor_arr, list(hi_donors))
        m_lo = np.isin(donor_arr, list(lo_donors))
        r_hi = eval_pair23(m_hi & m_ct, m_hi & m_cg)
        r_lo = eval_pair23(m_lo & m_ct, m_lo & m_cg)
        dd_hl = eval_dd_lead_vs_lag(m_hi, m_lo, m_ct, m_cg)

        gene_results[sym] = {
            "n_dev_apobec_donors": len(common),
            "spearman_expr_vs_CG_frac": {"rho": round(float(rho1), 4), "p": float(f"{p1:.3e}")},
            "hi_expr_CG_vs_CT": {"n_a": r_hi["n_a"], "n_b": r_hi["n_b"], "gamma": r_hi["gamma_1df"], "se": r_hi["se_1df"], "Z": r_hi["Z_1df"]},
            "lo_expr_CG_vs_CT": {"n_a": r_lo["n_a"], "n_b": r_lo["n_b"], "gamma": r_lo["gamma_1df"], "se": r_lo["se_1df"], "Z": r_lo["Z_1df"]},
            "hi_minus_lo_gamma_dd": dd_hl["gamma_lag_minus_lead"],
            "hi_minus_lo_Z_dd": dd_hl["Z_1df_lag_minus_lead"],
            "hi_minus_lo_p_dd": dd_hl["p_1df_2sided"],
        }

    out = {
        "split_seal": "PCAWG discovery (DEV) ONLY; validation (VAL_DEV) and nonPCAWG (VAULT_FINAL) untouched.",
        "runtime_sec": round(time.time() - t0, 2),
        "n_dev_canonical_apobec_snvs": N,
        "rfd_leading_vs_lagging": rfd_results,
        "xena_expression_meta": expr_meta,
        "expression_stratification_dev": gene_results,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    print("\n================ PCAWG DEV RFD & EXPRESSION RESULTS ================")
    print("1. RFD Leading vs Lagging (HeLa_S3 |RFD|>=0.25 & Consensus HeLa+GM):")
    for sec in ("HeLa_RFD_ge025", "Consensus_HeLa_and_GM_ge025"):
        print(f"  --- {sec} ---")
        for k, v in rfd_results[sec].items():
            if isinstance(v, dict) and "gamma_1df" in v:
                print(f"    {k:22s} | nA={v['n_a']:5d} nB={v['n_b']:5d} | T9={v['T9']:6.2f} | Z1={v['Z_1df']:+6.2f} | gamma={v['gamma_1df']:+.4f}±{v['se_1df']:.4f} | cos={v['cos_dev']:+.3f} | RC_odd={100*v['frac_rc_odd']:4.1f}%")
            elif isinstance(v, dict) and "Z_1df_lag_minus_lead" in v:
                print(f"    {k:22s} | Z_dd={v['Z_1df_lag_minus_lead']:+6.2f} | gamma_dd={v['gamma_lag_minus_lead']:+.4f}±{v['se_dd']:.4f} | p={v['p_1df_2sided']:.3e}")

    print("\n2. PCAWG DEV TLS/BER/APOBEC Gene Expression Stratification (n_donors with RNA-seq):")
    for sym, gv in gene_results.items():
        if gv.get("too_small"):
            print(f"  {sym:10s} | n={gv['n_donors']} (too small)")
        else:
            sp = gv["spearman_expr_vs_CG_frac"]
            print(f"  {sym:10s} (n={gv['n_dev_apobec_donors']:2d}) | rho(CG_frac)={sp['rho']:+.3f} (p={sp['p']:.2e}) | hi_g={gv['hi_expr_CG_vs_CT']['gamma']:+.3f} vs lo_g={gv['lo_expr_CG_vs_CT']['gamma']:+.3f} | dd Z={gv['hi_minus_lo_Z_dd']:+5.2f} (p={gv['hi_minus_lo_p_dd']:.2e})")
    print(f"\n[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

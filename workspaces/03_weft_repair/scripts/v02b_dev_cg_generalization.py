#!/usr/bin/env python3
"""v02b_dev_cg_generalization.py — Stone's Throw DEV-Only Generalization Test:
Does the frozen PCAWG DEV SBS13-vs-SBS2 (+2,+3) strand-polar motif (split into its
orthogonal RC_odd [pure strand-polar enzyme contact] and RC_even [dsDNA] halves)
generalize across:
  1. Non-APOBEC somatic C>G (vs C>T and vs C>A) in PCAWG DEV (SBS5, SBS40, SBS3, SBS4,
     SBS18, SBS7a, and ALL zero-APOBEC-donor VCN C>G!)?
  2. Somatic T>G (vs T>C and vs T>A) in PCAWG DEV (SBS5, SBS40, SBS3, SBS17b, ALL
     zero-APOBEC-donor T>G) — testing the shared nascent-dCMP-insertion (Pyr>G) hypothesis!
  3. Human germline 1000G DEV chr22 C>G (vs C>T, C>A) and T>G (vs T>C, T>A)!

STRICT TWO-VAULT GUARD:
  - Verifies SHA256 of pcawg_donor_split_v1.tsv & chr22_a3_bench.tsv.gz.
  - First-line guard rejects validation / nonpcawg / chr18 / chr20 and skips every
    PCAWG aliquot not in split == "discovery".

Outputs: workspaces/03_weft_repair/results/v02b_dev_cg_generalization.json
"""
from __future__ import annotations

import hashlib
import json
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


def eval_contrast_23(
    arr20: np.ndarray,
    tri: np.ndarray,
    mask_a: np.ndarray,
    mask_b: np.ndarray,
    b_full: np.ndarray,
    b_odd: np.ndarray,
    b_even: np.ndarray,
) -> dict:
    n_a, n_b = int(mask_a.sum()), int(mask_b.sum())
    if n_a < 100 or n_b < 100:
        return {"n_a": n_a, "n_b": n_b, "too_small": True}
    m = mask_a | mask_b
    y = mask_b[m].astype(np.int8)
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
    t0, t1 = wp.build_stratified_2sample_tables(arr20[m], y, tri[m], i2, i3)
    res = wp.score_and_fisher_2sample(t0, t1)
    U, I = res["U"], res["I"]
    p_full = wp.project_subspace_test(U, I, b_full[:, None])
    p_odd = wp.project_subspace_test(U, I, b_odd[:, None])
    p_even = wp.project_subspace_test(U, I, b_even[:, None])
    subs = wp.build_named_subspaces()
    r_rco = wp.project_subspace_test(U, I, subs["V4_rc_odd_3df"])
    r_rce = wp.project_subspace_test(U, I, subs["V4_rc_even_6df"])
    th = res["theta_hat"]
    th_n = max(float(np.linalg.norm(th)), 1e-12)
    return {
        "n_a": n_a,
        "n_b": n_b,
        "T9": round(res["T9_score"], 2),
        "p_9df": float(f"{res['p_T9']:.3e}"),
        "Z_full": round(p_full["Z"], 2),
        "gamma_full": round(p_full["gamma"], 4),
        "se_full": round(p_full["se"], 4),
        "p_full_1s": float(f"{p_full['p_one_sided_pos']:.3e}"),
        "cos_full": round(float(np.dot(th, b_full) / th_n), 4),
        "Z_rc_odd_proj": round(p_odd["Z"], 2),
        "gamma_rc_odd": round(p_odd["gamma"], 4),
        "p_rc_odd_1s": float(f"{p_odd['p_one_sided_pos']:.3e}"),
        "Z_rc_even_proj": round(p_even["Z"], 2),
        "gamma_rc_even": round(p_even["gamma"], 4),
        "T_rc_odd_3df": round(r_rco["T"], 2),
        "T_rc_even_6df": round(r_rce["T"], 2),
    }


def main() -> None:
    t0 = time.time()
    verify_hashes()
    guard_path(MAF_GZ)
    guard_path(TEMPLATE_JSON)

    tmpl = json.loads(TEMPLATE_JSON.read_text())["templates"]
    b_23_raw = np.array(tmpl["(+2,+3)"]["unit_theta_fg_v4"], dtype=np.float64)
    b_full, b_odd, b_even = build_split_templates(b_23_raw)

    # 1. Load DEV (discovery ONLY) donor map and zero-APOBEC donor flag (< 5% SBS2+SBS13!)
    split_df = pd.read_csv(SPLIT_TSV, sep="\t")
    dev_df = split_df[split_df["split"] == "discovery"]
    aliquot_to_spec: Dict[str, str] = {}
    valid_dev_specs = set()
    for row in dev_df.itertuples(index=False):
        if str(row.split) != "discovery":
            continue
        spec = str(row.icgc_specimen_id)
        valid_dev_specs.add(spec)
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
        if tot_s > 0 and (apob / tot_s) < 0.02:  # strictly < 2% APOBEC tumors!
            zero_apobec_specs.add(sp)
            if (s17 / tot_s) < 0.02:  # strictly < 2% APOBEC AND < 2% SBS17a/b tumors!
                zero_apob_no17_specs.add(sp)

    # Posterior signature lookup strictly for DEV specimens
    prob_df = pd.read_csv(PROB_CSV)
    prob_df = prob_df[prob_df["Sample"].isin(valid_dev_specs)].reset_index(drop=True)
    # Build (spec, mtype, tri) -> dominant sig_id (at P >= 0.70)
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

    # Stream PCAWG MAF once (FIRST-LINE VAULT GUARD!) — non-CpG, non-RepeatMasker, unique (chr, pos, alt)
    proc = subprocess.Popen(["gzip", "-dc", str(MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vtype = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb, i_ctx = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"], col["ref_context"]
    i_oxog, i_remap, i_near, i_rmsk = col["i_OXOGFAIL"], col["i_REMAPFAIL"], col["i_snv_near_indel"], col["i_repeat_masker"]

    # Subsample cap per (sig, mut) only if huge? No — keep all up to ~2M? Let's cap at 150k per (sig, mut) uniformly?
    # Actually keeping only positions (-1, +1, +2, +3) = 4 uint8 bytes/SNV takes only ~20 MB for 5M SNVs!!
    # So we store compact 4-base array (b(-1), b(+1), b(+2), b(+3)) -> ZERO memory pressure & exact ALL DEV SNVs!
    b_m1, b_p1, b_p2, b_p3 = [], [], [], []
    mut_l, sig_l, noapob_l, no17_l = [], [], [], []
    seen = set()
    B2I = {"A": 0, "C": 1, "G": 2, "T": 3}

    for line in proc.stdout:
        ps = line.split("\t")
        # FIRST-LINE VAULT GUARD: reject any non-discovery aliquot immediately!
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
        # Strictly non-CpG for C-mutations!
        if mtype[0] == "C" and seq21[11] == "G":
            continue
        skey = (ps[i_chr], ps[i_pos], alt)
        if skey in seen:
            continue
        seen.add(skey)

        tri = seq21[9:12]
        sid = assign_sig.get((spec, mtype, tri), 0)
        b_m1.append(B2I[seq21[9]])
        b_p1.append(B2I[seq21[11]])
        b_p2.append(B2I[seq21[12]])
        b_p3.append(B2I[seq21[13]])
        mut_l.append(MUT_CODE[mtype])
        sig_l.append(sid)
        noapob_l.append(1 if spec in zero_apobec_specs else 0)
        no17_l.append(1 if spec in zero_apob_no17_specs else 0)
    proc.wait()

    N = len(mut_l)
    # Build tiny (N, 20) dummy or pass a 4-col array? Just use a 2-col helper or 20-col view!
    # Even cleaner: small direct evaluator on (p2, p3, tri) -> exact same weft_phys calls!
    p2_a = np.array(b_p2, dtype=np.uint8)
    p3_a = np.array(b_p3, dtype=np.uint8)
    m1_a = np.array(b_m1, dtype=np.uint8)
    tri_a = m1_a.astype(np.int32) * 4 + np.array(b_p1, dtype=np.int32)
    mut_a = np.array(mut_l, dtype=np.int8)
    sig_a = np.array(sig_l, dtype=np.int8)
    noapob_a = np.array(noapob_l, dtype=np.int8) == 1
    no17_a = np.array(no17_l, dtype=np.int8) == 1
    arr2 = np.column_stack([p2_a, p3_a])
    print(f"[MAF DEV] Loaded N={N:,} unique non-CpG non-repeat DEV SNVs ({time.time()-t0:.1f}s)", flush=True)

    def eval_2col(mask_a: np.ndarray, mask_b: np.ndarray) -> dict:
        n_a, n_b = int(mask_a.sum()), int(mask_b.sum())
        if n_a < 100 or n_b < 100:
            return {"n_a": n_a, "n_b": n_b, "too_small": True}
        m = mask_a | mask_b
        y = mask_b[m].astype(np.int8)
        t0_t, t1_t = wp.build_stratified_2sample_tables(arr2[m], y, tri_a[m], 0, 1)
        res = wp.score_and_fisher_2sample(t0_t, t1_t)
        U, I = res["U"], res["I"]
        p_full = wp.project_subspace_test(U, I, b_full[:, None])
        p_odd = wp.project_subspace_test(U, I, b_odd[:, None])
        p_even = wp.project_subspace_test(U, I, b_even[:, None])
        subs = wp.build_named_subspaces()
        r_rco = wp.project_subspace_test(U, I, subs["V4_rc_odd_3df"])
        r_rce = wp.project_subspace_test(U, I, subs["V4_rc_even_6df"])
        th = res["theta_hat"]
        th_n = max(float(np.linalg.norm(th)), 1e-12)
        return {
            "n_a": n_a,
            "n_b": n_b,
            "T9": round(res["T9_score"], 2),
            "p_9df": float(f"{res['p_T9']:.3e}"),
            "Z_full": round(p_full["Z"], 2),
            "gamma_full": round(p_full["gamma"], 4),
            "se_full": round(p_full["se"], 4),
            "p_full_1s": float(f"{p_full['p_one_sided_pos']:.3e}"),
            "cos_full": round(float(np.dot(th, b_full) / th_n), 4),
            "Z_rc_odd_proj": round(p_odd["Z"], 2),
            "gamma_rc_odd": round(p_odd["gamma"], 4),
            "p_rc_odd_1s": float(f"{p_odd['p_one_sided_pos']:.3e}"),
            "Z_rc_even_proj": round(p_even["Z"], 2),
            "gamma_rc_even": round(p_even["gamma"], 4),
            "T_rc_odd_3df": round(r_rco["T"], 2),
            "T_rc_even_6df": round(r_rce["T"], 2),
        }

    is_tcn = m1_a == 3
    is_vcn = m1_a != 3

    # Test C>G vs C>T, C>G vs C>A, and C>A vs C>T across every signature (and strictly zero-APOBEC-donor VCN!)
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
    for cname, cm in cohort_masks_c:
        cg_results[cname] = {
            "CG_vs_CT": eval_2col(cm & (mut_a == 0), cm & (mut_a == 1)),
            "CG_vs_CA": eval_2col(cm & (mut_a == 2), cm & (mut_a == 1)),
            "CA_vs_CT": eval_2col(cm & (mut_a == 0), cm & (mut_a == 2)),
        }

    # Test T>G vs T>C and T>G vs T>A (shared nascent dCMP insertion = Pyr>G!)
    tg_results = {}
    cohort_masks_t = [
        ("ZERO_APOBEC_DONORS_ALL_T", noapob_a),
        ("ZERO_APOBEC_NO_SBS17_ALL_T", no17_a),
        ("SBS5_T_noApobDonor", (sig_a == SIG_ID["SBS5"]) & noapob_a),
        ("SBS40_T_noApobDonor", (sig_a == SIG_ID["SBS40"]) & noapob_a),
        ("SBS3_T_noApobDonor", (sig_a == SIG_ID["SBS3"]) & noapob_a),
        ("SBS17b_T", (sig_a == SIG_ID["SBS17b"])),
    ]
    for cname, cm in cohort_masks_t:
        tg_results[cname] = {
            "TG_vs_TC": eval_2col(cm & (mut_a == 3), cm & (mut_a == 4)),
            "TG_vs_TA": eval_2col(cm & (mut_a == 5), cm & (mut_a == 4)),
            "TA_vs_TC": eval_2col(cm & (mut_a == 3), cm & (mut_a == 5)),
        }

    # Part 2: 1000G DEV chr22 germline SNVs (y == 1 only, strictly true non-CpG!)
    df22 = pd.read_csv(CHR22_BENCH, sep="\t")
    df22 = df22[df22["y"] == 1].reset_index(drop=True)
    N22 = len(df22)
    seq_b22 = b"".join(s.encode("ascii") for s in df22["seq20"].tolist())
    arr22 = LUT_UPPER[np.frombuffer(seq_b22, dtype=np.uint8).reshape(N22, 20)]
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
    # Exclude true CpG for C-classes
    true_cpg22 = (m22 < 3) & (arr22_sf[:, 10] == 2)
    keep22 = valid22 & (~true_cpg22)
    arr22_sf = arr22_sf[keep22]
    m22 = m22[keep22]
    tri22 = arr22_sf[:, 9].astype(np.int32) * 4 + arr22_sf[:, 10].astype(np.int32)
    is_vcn22 = arr22_sf[:, 9] != 3
    is_tcn22 = arr22_sf[:, 9] == 3

    chr22_res = {
        "germline_chr22_VCN_CG_vs_CT": eval_contrast_23(arr22_sf, tri22, is_vcn22 & (m22 == 0), is_vcn22 & (m22 == 1), b_full, b_odd, b_even),
        "germline_chr22_VCN_CG_vs_CA": eval_contrast_23(arr22_sf, tri22, is_vcn22 & (m22 == 2), is_vcn22 & (m22 == 1), b_full, b_odd, b_even),
        "germline_chr22_TCN_CG_vs_CT": eval_contrast_23(arr22_sf, tri22, is_tcn22 & (m22 == 0), is_tcn22 & (m22 == 1), b_full, b_odd, b_even),
        "germline_chr22_ALL_TG_vs_TC": eval_contrast_23(arr22_sf, tri22, m22 == 3, m22 == 4, b_full, b_odd, b_even),
        "germline_chr22_ALL_TG_vs_TA": eval_contrast_23(arr22_sf, tri22, m22 == 5, m22 == 4, b_full, b_odd, b_even),
    }

    out = {
        "split_seal": "PCAWG discovery (DEV) & 1000G chr22 (DEV) ONLY; validation/nonPCAWG/chr18/chr20 untouched.",
        "runtime_sec": round(time.time() - t0, 2),
        "n_dev_snvs_noncpg": N,
        "n_zero_apobec_dev_specimens": len(zero_apobec_specs),
        "somatic_CG_generalization": cg_results,
        "somatic_TG_dCMP_insertion_test": tg_results,
        "germline_chr22_generalization": chr22_res,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    def pr(lbl, d):
        if d.get("too_small"):
            print(f"  {lbl:36s} | TOO SMALL ({d['n_a']}, {d['n_b']})")
            return
        print(f"  {lbl:36s} | n={d['n_a']:7d}/{d['n_b']:6d} | T9={d['T9']:6.1f} | Z_full={d['Z_full']:+6.2f} (g={d['gamma_full']:+.3f}, cos={d['cos_full']:+.2f}) | Z_odd={d['Z_rc_odd_proj']:+6.2f} (g={d['gamma_rc_odd']:+.3f}) | Z_even={d['Z_rc_even_proj']:+6.2f}")

    print("\n================ STONE'S THROW GENERALIZATION (PCAWG DEV + CHR22 DEV) ================")
    print("\n1. Somatic C>G vs C>T & C>G vs C>A (strictly zero-APOBEC-donor VCN vs APOBEC TCN ref):")
    for cname, cd in cg_results.items():
        pr(f"{cname} CG vs CT", cd["CG_vs_CT"])
        pr(f"{cname} CG vs CA", cd["CG_vs_CA"])

    print("\n2. Somatic T>G vs T>C & T>G vs T>A (shared nascent dCMP insertion Pyr>G!):")
    for cname, cd in tg_results.items():
        pr(f"{cname} TG vs TC", cd["TG_vs_TC"])
        pr(f"{cname} TG vs TA", cd["TG_vs_TA"])

    print("\n3. Human Germline 1000G DEV chr22:")
    for k, d in chr22_res.items():
        pr(k, d)
    print(f"\n[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

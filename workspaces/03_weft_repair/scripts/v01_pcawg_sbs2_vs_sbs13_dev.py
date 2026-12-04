#!/usr/bin/env python3
"""v01_pcawg_sbs2_vs_sbs13_dev.py — Day-1 Zero-Download Mechanistic Dissection of
PCAWG DEV (discovery split ONLY) SBS2 vs SBS13 +2..+8 Downstream Epistasis.

STRICT TWO-VAULT GUARD:
  - Verifies SHA256 of pcawg_donor_split_v1.tsv and discovery SBS2/SBS13 cohort files.
  - First-line guard rejects any path containing validation/nonpcawg/chr18/chr20 and skips
    every MAF record whose aliquot does not belong to split == "discovery".

Analyses performed strictly on PCAWG DEV:
  Part A: Pre-extracted discovery SBS2 (52.5k fg) vs SBS13 (39.6k fg) + matched controls:
    - Exact 2x2x4x4 factorial dd AND direct stratified fg-vs-fg across all 21 pairs in +2..+8
      plus upstream hairpin anchors (-4,+2), (-5,+2), (-3,+1).
    - Exact V4_diag(3df) vs V4_off(6df) [off_sym(3) + off_anti(3)]
    - Exact V4_RC_even(6df, dsDNA duplex) vs V4_RC_odd(3df, ssDNA/strand-polar enzyme)
    - Exact 1-df & 3-df B-DNA biophysical projections (SantaLucia dG, Olson Roll/Twist/Slide/Flex)
    - Kirchhoff multi-step joint test across +2..+8 adjacent steps
  Part B: Confounder Elimination & Structural Dissection:
    - B1: YTCA (A3A-dominant) vs RTCA (A3B-dominant) + all 4 NTCA + YTCT/RTCT stratification
    - B2: Non-hairpin linear DNA (stem3==0 & stem4==0) x YTCA/RTCA
    - B3: Chain vs Direct-Contact conditional test on (+2,+3,+4), (+1,+2,+3), (-2,+2,+3)
    - B4: 5-fold CV held-out DEV Delta-LL strictly above Order-1 + window composition cubic + hairpins
    - B5: Frozen 1-df PCAWG DEV transfer vector & exact MDE_80% power curve for v0.2 Petljak KO clones
  Part C: Raw PCAWG DEV MAF (split == "discovery" ONLY) Causal Pathway & Robustness Dissection:
    - C1: THE 3-WAY CAUSAL TRIANGLE: SBS2(C>T) [no UNG] vs SBS13(C>A) [UNG + A-rule] vs SBS13(C>G) [UNG + REV1]!
          Directly separates UNG2 excision from REV1 AP-site bypass in vivo!
    - C2: Donor-level cluster bootstrap & leave-top-donors-out robustness (META_PLAN Rule 8)
    - C3: Per-cancer-type replication across DEV tumor types
    - C4: Endogenous tumor SBS13/(SBS2+SBS13) routing-ratio quartile stratification + clonal vs subclonal VAF

Outputs:
  workspaces/03_weft_repair/results/v01_pcawg_sbs2_vs_sbs13_dev.json
  workspaces/03_weft_repair/results/v01_frozen_dev_sbs2_sbs13_template.json
"""
from __future__ import annotations

import gzip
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
from scipy.special import expit
from scipy.stats import chi2, ncx2

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys as wp

PCAWG_DIR = Path("/home/oliver/code/WEFT/data/pcawg")
SPLIT_TSV = Path("/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv")
SBS2_DEV = PCAWG_DIR / "cohorts" / "discovery" / "SBS2.tsv.gz"
SBS13_DEV = PCAWG_DIR / "cohorts" / "discovery" / "SBS13.tsv.gz"
MAF_GZ = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PROB_CSV = PCAWG_DIR / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv"

EXPECTED_SHA = {
    SPLIT_TSV: "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c",
    SBS2_DEV: "765ba9ed3151288ed8a6777ef07b274f5802553e0650970dc7d39be431439975",
    SBS13_DEV: "cd05cd39e86c89f587c33a61ddb7ecaae7e59c4e1422265dff61d3a74c8f267e",
}

FORBIDDEN_TOKENS = ("validation", "nonpcawg", "chr18", "chr20")

OUT_JSON = SCRIPT_DIR.parent / "results" / "v01_pcawg_sbs2_vs_sbs13_dev.json"
OUT_TEMPLATE = SCRIPT_DIR.parent / "results" / "v01_frozen_dev_sbs2_sbs13_template.json"

OFFSETS_30 = list(range(-15, 0)) + list(range(1, 16))
OFF_IDX_30 = {o: i for i, o in enumerate(OFFSETS_30)}
OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}
COMP_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def guard_path(p: Path) -> None:
    s = str(p).lower()
    for tok in FORBIDDEN_TOKENS:
        if tok in s:
            raise RuntimeError(f"VAULT GUARD VIOLATION: forbidden path token '{tok}' in {p}")


def verify_hashes() -> None:
    for p, expected in EXPECTED_SHA.items():
        guard_path(p)
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        actual = h.hexdigest()
        if actual != expected:
            raise RuntimeError(f"SHA256 mismatch for {p}: expected {expected}, got {actual}")
    print("[OK] Verified locked DEV SHA256 checksums & vault guard.", flush=True)


CANONICAL_CHROM_ID: Dict[str, int] = {
    **{f"chr{i}": i - 1 for i in range(1, 23)},
    **{str(i): i - 1 for i in range(1, 23)},
    "chrX": 22, "X": 22, "chrY": 23, "Y": 23, "chrM": 24, "MT": 24,
}


def load_cohort_dev(gz_path: Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (seqs_u8 [N,30], group [N], tri [N], chrom_id [N]) strictly from DEV cohort.
    Uses canonical deterministic chromosome IDs (never per-file first-appearance numbering!)
    so chrom-grouped CV folds stay identical across cohort files.
    """
    guard_path(gz_path)
    lut = np.full(256, 4, dtype=np.uint8)
    for i, ch in enumerate(b"ACGT"):
        lut[ch] = i
    seqs, grps, chroms = [], [], []
    with gzip.open(gz_path, "rt") as f:
        for line in f:
            seq, grp, strat = line.rstrip("\n").split("\t")
            seqs.append(seq.encode("ascii"))
            grps.append(1 if grp == "1" else 0)
            ch = strat.split("_")[0]
            if ch not in CANONICAL_CHROM_ID:
                raise ValueError(f"Unrecognized chromosome '{ch}' in {gz_path}")
            chroms.append(CANONICAL_CHROM_ID[ch])
    raw = np.frombuffer(b"".join(seqs), dtype=np.uint8).reshape(len(seqs), 30)
    arr = lut[raw]
    tri = arr[:, 14].astype(np.int32) * 4 + arr[:, 15].astype(np.int32)  # b(-1)*4 + b(+1)
    return arr, np.array(grps, dtype=np.int8), tri, np.array(chroms, dtype=np.int32)


def stem_lengths(arr: np.ndarray, left0: int, right0: int, max_len: int = 5) -> np.ndarray:
    slen = np.zeros(len(arr), dtype=np.int8)
    alive = np.ones(len(arr), dtype=bool)
    for k in range(max_len):
        il = OFF_IDX_30[left0 - k]
        ir = OFF_IDX_30[right0 + k]
        alive &= (arr[:, il] + arr[:, ir]) == 3
        slen += alive.astype(np.int8)
    return slen


def full_subspace_report(U: np.ndarray, I_mat: np.ndarray, theta_hat: np.ndarray, T9: float) -> dict:
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()
    all_subs = {**subs, **phys}
    theta_norm2 = float(np.dot(theta_hat, theta_hat))
    rep = {
        "T9_score": round(T9, 3),
        "p_T9": float(f"{chi2.sf(T9, df=9):.3e}"),
        "theta_norm": round(math.sqrt(theta_norm2), 4),
        "subspaces": {},
    }
    for name, B in all_subs.items():
        if name == "V4_full_9df":
            continue
        r = wp.project_subspace_test(U, I_mat, B)
        rc = wp.conditional_subspace_test(U, I_mat, B)
        # Euclidean variance fraction of theta_hat in subspace B
        proj = B @ (B.T @ theta_hat)
        euclid_share = float(np.dot(proj, proj) / theta_norm2) if theta_norm2 > 1e-14 else 0.0
        fisher_share = float(r["T"] / T9) if T9 > 1e-12 else 0.0
        entry = {
            "df": r["df"],
            "T": round(r["T"], 3),
            "p": float(f"{r['p']:.3e}"),
            "T_cond": round(rc["T"], 3),
            "p_cond": float(f"{rc['p']:.3e}"),
            "fisher_share": round(fisher_share, 4),
            "euclid_share": round(euclid_share, 4),
        }
        if r["df"] == 1:
            entry["Z"] = round(r["Z"], 3)
            entry["Z_cond"] = round(rc["Z"], 3)
        rep["subspaces"][name] = entry
    return rep


def part_a_and_b_cohorts() -> Tuple[dict, dict]:
    """Run Parts A & B on pre-extracted PCAWG DEV SBS2 vs SBS13 cohorts."""
    t0 = time.time()
    arr2, grp2, tri2, chr2 = load_cohort_dev(SBS2_DEV)
    arr13, grp13, tri13, chr13 = load_cohort_dev(SBS13_DEV)
    print(f"[Part A] Loaded DEV cohorts: SBS2 fg={int(grp2.sum()):,}/bg={int((grp2==0).sum()):,}, "
          f"SBS13 fg={int(grp13.sum()):,}/bg={int((grp13==0).sum()):,} ({time.time()-t0:.1f}s)", flush=True)

    # Combined arrays for factorial dd (cond=0: SBS2, cond=1: SBS13; grp=0: bg, grp=1: fg)
    arr_all = np.vstack([arr2, arr13])
    cond_all = np.concatenate([np.zeros(len(arr2), dtype=np.int8), np.ones(len(arr13), dtype=np.int8)])
    grp_all = np.concatenate([grp2, grp13])
    tri_all = np.concatenate([tri2, tri13])

    # Direct foreground-only arrays (group=0: SBS2 fg, group=1: SBS13 fg)
    fg_mask = grp_all == 1
    arr_fg = arr_all[fg_mask]
    y_fg = cond_all[fg_mask]  # 0=SBS2, 1=SBS13
    tri_fg = tri_all[fg_mask]
    chr_fg = np.concatenate([chr2, chr13])[fg_mask]

    # 1. Scan all 21 pairs in +2..+8 + key upstream/flanking pairs
    pairs_down = [(i, j) for i in range(2, 9) for j in range(i + 1, 9)]
    extra_pairs = [(-4, 2), (-5, 2), (-3, 1), (-2, 2), (-2, 3), (1, 2), (1, 3)]
    scan_pairs = pairs_down + extra_pairs

    dd_scan = []
    fg_scan = []
    headline_details = {}
    frozen_templates = {}

    for o1, o2 in scan_pairs:
        i1, i2 = OFF_IDX_30[o1], OFF_IDX_30[o2]
        t00, t01, t10, t11 = wp.build_stratified_factorial_tables(arr_all, cond_all, grp_all, tri_all, i1, i2)
        res_dd = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)

        f0, f1 = wp.build_stratified_2sample_tables(arr_fg, y_fg, tri_fg, i1, i2)
        res_fg = wp.score_and_fisher_2sample(f0, f1)

        subs = wp.build_named_subspaces()
        r_dd_diag = wp.project_subspace_test(res_dd["U"], res_dd["I"], subs["V4_diag_3df"])
        r_dd_off = wp.project_subspace_test(res_dd["U"], res_dd["I"], subs["V4_off_6df"])
        r_dd_rce = wp.project_subspace_test(res_dd["U"], res_dd["I"], subs["V4_rc_even_6df"])
        r_dd_rco = wp.project_subspace_test(res_dd["U"], res_dd["I"], subs["V4_rc_odd_3df"])
        c_dd_diag = wp.conditional_subspace_test(res_dd["U"], res_dd["I"], subs["V4_diag_3df"])
        c_dd_off = wp.conditional_subspace_test(res_dd["U"], res_dd["I"], subs["V4_off_6df"])
        c_dd_rce = wp.conditional_subspace_test(res_dd["U"], res_dd["I"], subs["V4_rc_even_6df"])
        c_dd_rco = wp.conditional_subspace_test(res_dd["U"], res_dd["I"], subs["V4_rc_odd_3df"])

        dd_scan.append({
            "pair": [o1, o2],
            "in_plus2_8": bool(2 <= o1 < o2 <= 8),
            "T9_dd": round(res_dd["T9_score"], 2),
            "p_dd": float(f"{res_dd['p_T9']:.3e}"),
            "T_diag_3df": round(r_dd_diag["T"], 2),
            "T_off_6df": round(r_dd_off["T"], 2),
            "T_diag_cond_3df": round(c_dd_diag["T"], 2),
            "T_off_cond_6df": round(c_dd_off["T"], 2),
            "T_rc_even_6df": round(r_dd_rce["T"], 2),
            "T_rc_odd_3df": round(r_dd_rco["T"], 2),
            "T_rc_even_cond_6df": round(c_dd_rce["T"], 2),
            "T_rc_odd_cond_3df": round(c_dd_rco["T"], 2),
            "frac_off": round(r_dd_off["T"] / max(res_dd["T9_score"], 1e-9), 3),
            "frac_rc_odd": round(r_dd_rco["T"] / max(res_dd["T9_score"], 1e-9), 3),
            "frac_rc_odd_cond": round(c_dd_rco["T"] / max(res_dd["T9_score"], 1e-9), 3),
        })
        fg_scan.append({
            "pair": [o1, o2],
            "T9_fg": round(res_fg["T9_score"], 2),
            "p_fg": float(f"{res_fg['p_T9']:.3e}"),
            "cos_theta_dd_vs_fg": round(
                float(np.dot(res_dd["theta_hat"], res_fg["theta_hat"]) /
                      max(np.linalg.norm(res_dd["theta_hat"]) * np.linalg.norm(res_fg["theta_hat"]), 1e-12)),
                4,
            ),
        })

        if (o1, o2) in {(2, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8), (-4, 2), (1, 2)}:
            key = f"({o1:+d},{o2:+d})"
            headline_details[key] = {
                "dd_report": full_subspace_report(res_dd["U"], res_dd["I"], res_dd["theta_hat"], res_dd["T9_score"]),
                "fg_report": full_subspace_report(res_fg["U"], res_fg["I"], res_fg["theta_hat"], res_fg["T9_score"]),
                "theta_dd_4x4_SBS13_minus_SBS2": np.round(res_dd["theta_4x4"], 4).tolist(),
                "theta_fg_4x4_SBS13_minus_SBS2": np.round(res_fg["theta_4x4"], 4).tolist(),
                "theta_dd_v4_coords": {k: round(float(v), 4) for k, v in zip(wp.V4_NAMES, res_dd["theta_hat"])},
            }
            if (o1, o2) in {(2, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7)}:
                v_dd = res_dd["theta_hat"]
                v_fg = res_fg["theta_hat"]
                frozen_templates[key] = {
                    "pair": [o1, o2],
                    "unit_theta_dd_v4": (v_dd / max(np.linalg.norm(v_dd), 1e-12)).tolist(),
                    "raw_theta_dd_v4": v_dd.tolist(),
                    "unit_theta_fg_v4": (v_fg / max(np.linalg.norm(v_fg), 1e-12)).tolist(),
                    "raw_theta_fg_v4": v_fg.tolist(),
                    "T9_dd_dev": float(res_dd["T9_score"]),
                    "T9_fg_dev": float(res_fg["T9_score"]),
                }

    dd_scan.sort(key=lambda x: x["T9_dd"], reverse=True)
    fg_scan.sort(key=lambda x: x["T9_fg"], reverse=True)

    # 2. Kirchhoff multi-step joint window test across +2..+8 adjacent steps (SBS13 fg vs SBS2 fg)
    adj_steps_2_8 = [(OFF_IDX_30[p], OFF_IDX_30[p + 1]) for p in range(2, 8)]  # 6 adjacent steps
    kirchhoff_res = {}
    k_full = wp.kirchhoff_multistep_test(arr_fg, y_fg, tri_fg, adj_steps_2_8, template_4x4=None)
    kirchhoff_res["full_order2_6steps"] = {
        "T_joint": round(k_full["T_joint"], 2),
        "df_joint": k_full["df_joint"],
        "p_joint": float(f"{k_full['p_joint']:.3e}"),
    }
    for bname, bmat in wp.BIOPHYS_TABLES.items():
        kr = wp.kirchhoff_multistep_test(arr_fg, y_fg, tri_fg, adj_steps_2_8, template_4x4=bmat)
        kirchhoff_res[f"phys_{bname}"] = {
            "T_joint_6df": round(kr["T_joint"], 2),
            "p_joint_6df": float(f"{kr['p_joint']:.3e}"),
            "Z_pooled_1df": round(kr["Z_pooled_1df"], 3),
            "T_pooled_1df": round(kr["T_pooled_1df"], 2),
            "p_pooled_1df": float(f"{kr['p_pooled_1df']:.3e}"),
        }

    # 3. Part B1 & B2: YTCA (A3A) vs RTCA (A3B) + Non-Hairpin Stratification!
    # TCA => b(-1)=T(3), b(+1)=A(0) => tri == 12; TCT => b(-1)=T(3), b(+1)=T(3) => tri == 15
    s3_all = stem_lengths(arr_all, -4, 2, max_len=5)
    s4_all = stem_lengths(arr_all, -5, 2, max_len=5)
    nonhp_all = (s3_all == 0) & (s4_all == 0)
    b_m2_all = arr_all[:, OFF_IDX_30[-2]]
    is_Y_m2 = (b_m2_all == 1) | (b_m2_all == 3)  # C or T
    is_R_m2 = (b_m2_all == 0) | (b_m2_all == 2)  # A or G

    ref_vec_23 = np.array(frozen_templates["(+2,+3)"]["unit_theta_dd_v4"])
    ref_vec_34 = np.array(frozen_templates["(+3,+4)"]["unit_theta_dd_v4"])

    strat_defs = {
        "ALL_TCN_all": np.ones(len(arr_all), dtype=bool),
        "ALL_nonhairpin": nonhp_all,
        "TCA_all": (tri_all == 12),
        "YTCA_A3A": (tri_all == 12) & is_Y_m2,
        "RTCA_A3B": (tri_all == 12) & is_R_m2,
        "YTCA_nonhairpin": (tri_all == 12) & is_Y_m2 & nonhp_all,
        "RTCA_nonhairpin": (tri_all == 12) & is_R_m2 & nonhp_all,
        "ATCA": (tri_all == 12) & (b_m2_all == 0),
        "CTCA": (tri_all == 12) & (b_m2_all == 1),
        "GTCA": (tri_all == 12) & (b_m2_all == 2),
        "TTCA": (tri_all == 12) & (b_m2_all == 3),
        "TCT_all": (tri_all == 15),
        "YTCT_A3A": (tri_all == 15) & is_Y_m2,
        "RTCT_A3B": (tri_all == 15) & is_R_m2,
        "YTCT_nonhairpin": (tri_all == 15) & is_Y_m2 & nonhp_all,
        "RTCT_nonhairpin": (tri_all == 15) & is_R_m2 & nonhp_all,
    }

    a3a_a3b_results = {}
    saved_thetas_23 = {}
    i2, i3, i4 = OFF_IDX_30[2], OFF_IDX_30[3], OFF_IDX_30[4]
    for sname, m in strat_defs.items():
        # dd on (+2,+3) and (+3,+4)
        t00, t01, t10, t11 = wp.build_stratified_factorial_tables(arr_all[m], cond_all[m], grp_all[m], tri_all[m], i2, i3)
        r23_dd = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
        p23_dd = wp.project_subspace_test(r23_dd["U"], r23_dd["I"], ref_vec_23[:, None])

        # fg-only on (+2,+3) and (+3,+4)
        mf = m & (grp_all == 1)
        f0, f1 = wp.build_stratified_2sample_tables(arr_all[mf], cond_all[mf], tri_all[mf], i2, i3)
        r23_fg = wp.score_and_fisher_2sample(f0, f1)
        p23_fg = wp.project_subspace_test(r23_fg["U"], r23_fg["I"], ref_vec_23[:, None])

        f0_34, f1_34 = wp.build_stratified_2sample_tables(arr_all[mf], cond_all[mf], tri_all[mf], i3, i4)
        r34_fg = wp.score_and_fisher_2sample(f0_34, f1_34)
        p34_fg = wp.project_subspace_test(r34_fg["U"], r34_fg["I"], ref_vec_34[:, None])

        th = r23_fg["theta_hat"]
        saved_thetas_23[sname] = th
        cos_ref = float(np.dot(th, ref_vec_23) / max(np.linalg.norm(th), 1e-12))

        a3a_a3b_results[sname] = {
            "n_sbs2_fg": int(r23_fg["n0"]),
            "n_sbs13_fg": int(r23_fg["n1"]),
            "dd_23_T9": round(r23_dd["T9_score"], 2),
            "dd_23_p": float(f"{r23_dd['p_T9']:.3e}"),
            "dd_23_Z_1df": round(p23_dd["Z"], 2),
            "fg_23_T9": round(r23_fg["T9_score"], 2),
            "fg_23_p": float(f"{r23_fg['p_T9']:.3e}"),
            "fg_23_Z_1df": round(p23_fg["Z"], 2),
            "fg_23_cos_with_global_dd": round(cos_ref, 4),
            "fg_34_T9": round(r34_fg["T9_score"], 2),
            "fg_34_Z_1df": round(p34_fg["Z"], 2),
        }

    def cos_sim(u, v):
        return round(float(np.dot(u, v) / max(np.linalg.norm(u) * np.linalg.norm(v), 1e-12)), 4)

    a3a_vs_a3b_cosines = {
        "cos_YTCA_vs_RTCA_23": cos_sim(saved_thetas_23["YTCA_A3A"], saved_thetas_23["RTCA_A3B"]),
        "cos_YTCA_nonhp_vs_RTCA_nonhp_23": cos_sim(saved_thetas_23["YTCA_nonhairpin"], saved_thetas_23["RTCA_nonhairpin"]),
        "cos_YTCA_vs_YTCT_23": cos_sim(saved_thetas_23["YTCA_A3A"], saved_thetas_23["YTCT_A3A"]),
        "cos_TCA_vs_TCT_23": cos_sim(saved_thetas_23["TCA_all"], saved_thetas_23["TCT_all"]),
    }

    # 4. Part B3: WEFT-Skeleton Chain vs Direct-Contact Conditional Test
    # Condition pair (o1, o2) on mediator base b(om) jointly with tri_fg!
    chain_tests = {}
    for (o1, o2, om) in [(2, 4, 3), (3, 5, 4), (2, 5, 3), (2, 3, 4), (2, 3, -2), (1, 3, 2)]:
        i1, i2, im = OFF_IDX_30[o1], OFF_IDX_30[o2], OFF_IDX_30[om]
        # Unconditional (stratified only by tri)
        f0_u, f1_u = wp.build_stratified_2sample_tables(arr_fg, y_fg, tri_fg, i1, i2)
        ru = wp.score_and_fisher_2sample(f0_u, f1_u)
        # Conditional on tri x b(om)
        strat_cond = tri_fg * 4 + arr_fg[:, im].astype(np.int32)
        f0_c, f1_c = wp.build_stratified_2sample_tables(arr_fg, y_fg, strat_cond, i1, i2)
        rc = wp.score_and_fisher_2sample(f0_c, f1_c)
        chain_tests[f"({o1:+d},{o2:+d})|({om:+d})"] = {
            "T9_uncond": round(ru["T9_score"], 2),
            "p_uncond": float(f"{ru['p_T9']:.3e}"),
            "T9_cond_on_mediator": round(rc["T9_score"], 2),
            "p_cond": float(f"{rc['p_T9']:.3e}"),
            "retention_ratio": round(rc["T9_score"] / max(ru["T9_score"], 1e-9), 4),
            "cos_theta_uncond_vs_cond": cos_sim(ru["theta_hat"], rc["theta_hat"]),
        }

    # 5. Part B4: 5-Fold Chrom-Blocked CV Held-Out Delta-LL on DEV (META_PLAN §3.7 Rule 7)
    # Predict y_fg (SBS13 vs SBS2) from nested logistic models using chrom-grouped 5 folds
    from sklearn.linear_model import LogisticRegression
    N_fg = len(arr_fg)
    # Build feature blocks
    # M0: 16 trinucleotide one-hot
    X_m0 = np.zeros((N_fg, 16), dtype=np.float32)
    X_m0[np.arange(N_fg), tri_fg] = 1.0

    # M1: 28 non-trinuc positions Order-1 (3 binary cols/pos = 84 cols)
    other_idx = [i for i, o in enumerate(OFFSETS_30) if o not in (-1, 1)]
    X_m1_cols = []
    for idx in other_idx:
        col = arr_fg[:, idx]
        for b in range(3):
            X_m1_cols.append((col == b).astype(np.float32))
    X_m1 = np.column_stack(X_m1_cols)  # (N, 84)

    # M2: Window composition cubic (GC%, G-count, T-count, distinct 3-mers) + hairpin stem3/stem4
    gc_frac = ((arr_fg == 1) | (arr_fg == 2)).mean(axis=1).astype(np.float64)
    g_frac = (arr_fg == 2).mean(axis=1).astype(np.float64)
    t_frac = (arr_fg == 3).mean(axis=1).astype(np.float64)
    # Fast distinct 3-mer count across the 30-nt window (28 3-mers)
    k3 = (arr_fg[:, :-2].astype(np.int32) * 16 + arr_fg[:, 1:-1].astype(np.int32) * 4 + arr_fg[:, 2:].astype(np.int32))
    # Count unique 3-mers per row via bitmask (64 possible 3-mers -> uint64 bitmask!)
    bits = np.zeros(N_fg, dtype=np.uint64)
    one64 = np.uint64(1)
    for c_i in range(k3.shape[1]):
        bits |= (one64 << k3[:, c_i].astype(np.uint64))
    # Popcount uint64 vectorized via byte LUT
    pop_lut = np.array([bin(i).count("1") for i in range(256)], dtype=np.int32)
    d3mer = pop_lut[bits.view(np.uint8).reshape(N_fg, 8)].sum(axis=1).astype(np.float64) / 28.0

    s3_fg = stem_lengths(arr_fg, -4, 2, max_len=5).astype(np.float64)
    s4_fg = stem_lengths(arr_fg, -5, 2, max_len=5).astype(np.float64)
    # Build raw composition + hairpin features; standardize strictly INSIDE each CV fold!
    raw_comp_4 = np.column_stack([gc_frac, g_frac, t_frac, d3mer]).astype(np.float64)
    raw_hp_4 = np.column_stack([s3_fg, (s3_fg >= 1).astype(np.float64), s4_fg, (s4_fg >= 1).astype(np.float64)]).astype(np.float64)

    def _fit_transform_m2(tr_mask: np.ndarray, va_mask: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        mu_c = raw_comp_4[tr_mask].mean(axis=0)
        sd_c = np.maximum(raw_comp_4[tr_mask].std(axis=0), 1e-6)
        zc_tr = (raw_comp_4[tr_mask] - mu_c) / sd_c
        zc_va = (raw_comp_4[va_mask] - mu_c) / sd_c
        tr_blk = np.hstack([zc_tr, zc_tr ** 2, zc_tr ** 3, raw_hp_4[tr_mask]])
        va_blk = np.hstack([zc_va, zc_va ** 2, zc_va ** 3, raw_hp_4[va_mask]])
        mu_b = tr_blk.mean(axis=0)
        sd_b = np.maximum(tr_blk.std(axis=0), 1e-6)
        return ((tr_blk - mu_b) / sd_b).astype(np.float32), ((va_blk - mu_b) / sd_b).astype(np.float32)

    # M3a: (+2,+3) pairwise (9 V4 cols); M3b: 6 adjacent pairs in +2..+8 (54 V4 cols); M3c: all 21 pairs in +2..+8 (189 cols)
    def pair_v4_features(pairs_list):
        blocks = []
        for o1, o2 in pairs_list:
            c = arr_fg[:, OFF_IDX_30[o1]].astype(np.int64) * 4 + arr_fg[:, OFF_IDX_30[o2]].astype(np.int64)
            blocks.append(wp.Q_V4[c].astype(np.float32))
        return np.hstack(blocks)

    X_p23 = pair_v4_features([(2, 3)])
    X_adj28 = pair_v4_features([(p, p + 1) for p in range(2, 8)])
    X_all28 = pair_v4_features(pairs_down)

    # Chrom-grouped 5 folds (canonical deterministic chrom_id % 5)
    fold_id = chr_fg % 5
    models_spec = [
        ("M0_trinuc", X_m0, False, None),
        ("M1_plus_Order1_28pos", np.hstack([X_m0, X_m1]), False, None),
        ("M2_plus_CompCubic_Hairpins", np.hstack([X_m0, X_m1]), True, None),
        ("M3a_M2_plus_pair_2_3", np.hstack([X_m0, X_m1]), True, X_p23),
        ("M3b_M2_plus_adj_plus2_8", np.hstack([X_m0, X_m1]), True, X_adj28),
        ("M3c_M2_plus_all21_plus2_8", np.hstack([X_m0, X_m1]), True, X_all28),
    ]
    cv_ll = {}
    for mname, X_base, use_m2, X_pair in models_spec:
        oof_p = np.zeros(N_fg, dtype=np.float64)
        n_feat_m = int(X_base.shape[1]) + (16 if use_m2 else 0) + (int(X_pair.shape[1]) if X_pair is not None else 0)
        for fk in range(5):
            tr = fold_id != fk
            va = fold_id == fk
            tr_parts = [X_base[tr]]
            va_parts = [X_base[va]]
            if use_m2:
                m2_tr, m2_va = _fit_transform_m2(tr, va)
                tr_parts.append(m2_tr)
                va_parts.append(m2_va)
            if X_pair is not None:
                tr_parts.append(X_pair[tr])
                va_parts.append(X_pair[va])
            clf = LogisticRegression(C=10.0, max_iter=1000, solver="lbfgs")
            clf.fit(np.hstack(tr_parts) if len(tr_parts) > 1 else tr_parts[0], y_fg[tr])
            oof_p[va] = clf.predict_proba(np.hstack(va_parts) if len(va_parts) > 1 else va_parts[0])[:, 1]
        pc = np.clip(oof_p, 1e-12, 1.0 - 1e-12)
        ll_nats = float(np.sum(y_fg * np.log(pc) + (1.0 - y_fg) * np.log(1.0 - pc)))
        cv_ll[mname] = {
            "n_features": n_feat_m,
            "oof_ll_nats": round(ll_nats, 2),
            "oof_ll_bits": round(ll_nats / math.log(2.0), 2),
            "oof_ll_bits_per_snv": round((ll_nats / math.log(2.0)) / N_fg, 6),
        }
    base_m2_nats = cv_ll["M2_plus_CompCubic_Hairpins"]["oof_ll_nats"]
    for mname in ("M3a_M2_plus_pair_2_3", "M3b_M2_plus_adj_plus2_8", "M3c_M2_plus_all21_plus2_8"):
        dnats = cv_ll[mname]["oof_ll_nats"] - base_m2_nats
        cv_ll[mname]["delta_ll_above_M2_nats"] = round(dnats, 2)
        cv_ll[mname]["delta_ll_above_M2_bits"] = round(dnats / math.log(2.0), 2)
        cv_ll[mname]["delta_2LL_above_M2"] = round(2.0 * dnats, 2)

    # 6. Part B5: Power & MDE_80% prediction for v0.2 Petljak KO clones using frozen (+2,+3) template!
    # Using observed DEV (+2,+3) foreground Fisher info scaled by N_fg:
    f0_23, f1_23 = wp.build_stratified_2sample_tables(arr_fg, y_fg, tri_fg, OFF_IDX_30[2], OFF_IDX_30[3])
    res23_fg = wp.score_and_fisher_2sample(f0_23, f1_23)
    # Unit-N Fisher info per total SNV (assuming 50/50 split; adjust for actual 52.5k / 39.6k harmonic factor)
    n0_obs, n1_obs = res23_fg["n0"], res23_fg["n1"]
    eff_n_obs = 4.0 * n0_obs * n1_obs / (n0_obs + n1_obs)  # equals N_tot if 50/50!
    I_per_N = res23_fg["I"] / eff_n_obs
    th_23 = res23_fg["theta_hat"]
    b_23 = th_23 / np.linalg.norm(th_23)
    ncp_per_N_9df = float(th_23 @ I_per_N @ th_23)
    ncp_per_N_1df = float((b_23 @ I_per_N @ th_23) ** 2 / (b_23 @ I_per_N @ b_23))

    ko_power = {}
    thr_9_378 = float(chi2.ppf(1.0 - 0.05 / 378.0, df=9))
    thr_1_21 = float(chi2.ppf(1.0 - 0.05 / 21.0, df=1))
    for N_ko in [300, 500, 800, 1000, 1500, 2000, 3000, 5000]:
        # Note: in WT SBS2 vs Delta-UNG total, if WT SBS13 fraction is f_13 ~ 0.43,
        # the expected contrast WT_SBS2 vs DeltaUNG_total has amplitude f_13 * theta_23!
        # Report BOTH direct SBS2-vs-SBS13 power (amplitude 1.0) AND WT_SBS2-vs-DeltaUNG_total (amplitude 0.43)!
        p_direct_9 = float(ncx2.sf(thr_9_378, df=9, nc=N_ko * ncp_per_N_9df))
        p_direct_1_21 = float(ncx2.sf(thr_1_21, df=1, nc=N_ko * ncp_per_N_1df))
        z_direct_1 = math.sqrt(N_ko * ncp_per_N_1df)
        p_direct_1s = float(1.0 - 0.5 * math.erfc((z_direct_1 - 1.6448536) / math.sqrt(2.0)))

        # Diluted routing contrast (f_13 = 0.43 -> amplitude 0.43 -> NCP scales by 0.43^2 = 0.1849)
        z_route_1 = 0.43 * z_direct_1
        p_route_1s = float(1.0 - 0.5 * math.erfc((z_route_1 - 1.6448536) / math.sqrt(2.0)))
        ko_power[f"N_{N_ko}"] = {
            "direct_SBS2_vs_SBS13_pow_9df_378": round(p_direct_9, 4),
            "direct_SBS2_vs_SBS13_pow_1df_21": round(p_direct_1_21, 4),
            "direct_SBS2_vs_SBS13_pow_1df_single_1s": round(p_direct_1s, 4),
            "routing_WT_SBS2_vs_dUNG_pow_1df_single_1s": round(p_route_1s, 4),
        }

    part_ab = {
        "n_sbs2_fg": int(grp2.sum()),
        "n_sbs13_fg": int(grp13.sum()),
        "top15_dd_scan": dd_scan[:15],
        "top15_fg_scan": fg_scan[:15],
        "headline_pair_details": headline_details,
        "kirchhoff_multistep_plus2_8": kirchhoff_res,
        "a3a_vs_a3b_and_hairpin_strat": a3a_a3b_results,
        "a3a_vs_a3b_cosines": a3a_vs_a3b_cosines,
        "chain_vs_direct_contact": chain_tests,
        "dev_5fold_chrom_cv_ll": cv_ll,
        "ko_power_forecast_from_dev_23": ko_power,
    }
    return part_ab, frozen_templates


def part_c_raw_maf_dev(frozen_templates: dict) -> dict:
    """Stream raw PCAWG MAF strictly filtered on line 1 to split == 'discovery' (DEV ONLY!).
    Runs:
      C1: THE 3-WAY CAUSAL TRIANGLE: SBS2(C>T) vs SBS13(C>A) vs SBS13(C>G)!
      C2: Donor-level cluster bootstrap & leave-top-donors-out check
      C3: Per-cancer-type replication across DEV tumor types
      C4: Tumor SBS13/(SBS2+SBS13) routing-ratio quartile & VAF stratification
    """
    t0 = time.time()
    guard_path(SPLIT_TSV)
    guard_path(MAF_GZ)
    split_df = pd.read_csv(SPLIT_TSV, sep="\t")
    # FIRST-LINE VAULT GUARD: keep strictly split == "discovery" ONLY!
    dev_df = split_df[split_df["split"] == "discovery"].copy()
    aliquot_to_spec: Dict[str, Tuple[str, str]] = {}
    valid_dev_specs = set()
    for row in dev_df.itertuples(index=False):
        if str(row.split) != "discovery":
            continue
        spec = str(row.icgc_specimen_id)
        donor = str(row.icgc_donor_id)
        valid_dev_specs.add(spec)
        for aid in str(row.aliquot_ids).split(","):
            aid = aid.strip()
            if aid:
                aliquot_to_spec[aid] = (spec, donor)

    # Load posterior probabilities strictly for valid_dev_specs
    prob_df = pd.read_csv(PROB_CSV)
    prob_df = prob_df[prob_df["Sample"].isin(valid_dev_specs)].reset_index(drop=True)
    # Build lookup: (spec, mtype, tri) -> (p_sbs2, p_sbs13)
    p2_arr = prob_df["SBS2"].to_numpy(dtype=np.float32)
    p13_arr = prob_df["SBS13"].to_numpy(dtype=np.float32)
    keep = (p2_arr >= 0.70) | (p13_arr >= 0.70)
    assign_apobec: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    samples = prob_df["Sample"].to_numpy()
    mtypes = prob_df["Mutation Type"].to_numpy()
    msubs = prob_df["Mutation Subtype"].to_numpy()
    for idx in np.flatnonzero(keep):
        if mtypes[idx][0] != "C":
            continue
        if p2_arr[idx] >= 0.70:
            assign_apobec[(samples[idx], mtypes[idx], msubs[idx])] = (0, float(p2_arr[idx]))
        elif p13_arr[idx] >= 0.70:
            assign_apobec[(samples[idx], mtypes[idx], msubs[idx])] = (1, float(p13_arr[idx]))

    # Load donor-level SBS2 and SBS13 total counts from sample signatures table (for routing-ratio quartiles)
    sig_df = pd.read_csv(PCAWG_DIR / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv")
    sig_df = sig_df[sig_df["Sample Names"].isin(valid_dev_specs)]
    spec_sbs13_frac: Dict[str, float] = {}
    spec_ctype: Dict[str, str] = {}
    for row in sig_df.itertuples(index=False):
        s2 = float(row.SBS2)
        s13 = float(row.SBS13)
        if s2 + s13 > 0:
            spec_sbs13_frac[str(row._1)] = s13 / (s2 + s13)
        spec_ctype[str(row._1)] = str(row._0)

    # Stream raw MAF once with FIRST-LINE VAULT GUARD!
    lut = np.full(256, 4, dtype=np.uint8)
    for i, ch in enumerate(b"ACGT"):
        lut[ch] = i

    proc = subprocess.Popen(["gzip", "-dc", str(MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_vtype = col["Variant_Type"]
    i_ref = col["Reference_Allele"]
    i_alt = col["Tumor_Seq_Allele2"]
    i_tsb = col["Tumor_Sample_Barcode"]
    i_ctx = col["ref_context"]
    i_oxog = col["i_OXOGFAIL"]
    i_remap = col["i_REMAPFAIL"]
    i_near = col["i_snv_near_indel"]
    i_rmsk = col["i_repeat_masker"]
    i_vaf = col["i_VAF"]
    i_vclass = col["Variant_Classification"]
    i_proj = col["Project_Code"]

    # Collect compact arrays for DEV APOBEC SNVs
    seqs_list = []
    sig_list = []     # 0=SBS2, 1=SBS13
    mut_list = []     # 0=C>T, 1=C>G, 2=C>A
    prob_list = []
    donor_list = []
    ctype_list = []
    frac13_list = []
    vaf_list = []
    genic_list = []
    seen_site = set()  # deduplicate (donor, chr, pos) not needed if unique per donor; deduplicate (chr, pos, alt) globally like WEFT!
    i_chr = col["Chromosome"]
    i_pos = col["Start_position"]

    donor_map: Dict[str, int] = {}
    ctype_map: Dict[str, int] = {}
    MUT_CODE = {"C>T": 0, "C>G": 1, "C>A": 2}

    for line in proc.stdout:
        parts = line.split("\t")
        # FIRST-LINE VAULT GUARD: immediately reject any non-DEV aliquot!
        info = aliquot_to_spec.get(parts[i_tsb])
        if info is None:
            continue
        if parts[i_vtype] != "SNP":
            continue
        if parts[i_oxog] == "True" or parts[i_remap] == "True" or parts[i_near] == "True":
            continue
        # Exclude RepeatMasker calls to match repeat-masked PCAWG protocol
        if parts[i_rmsk] not in ("", "NA", "False", "None"):
            continue
        ref = parts[i_ref]
        alt = parts[i_alt]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        ctx = parts[i_ctx]
        if len(ctx) != 21:
            continue
        ctx_up = ctx.upper()
        if "N" in ctx_up:
            continue
        if ref == "C":
            mtype = f"C>{alt}"
            seq21 = ctx_up
        elif ref == "G":
            mtype = f"C>{alt.translate(COMP_STR)}"
            seq21 = ctx_up[::-1].translate(COMP_STR)
        else:
            continue
        if mtype not in MUT_CODE:
            continue
        tri = seq21[9:12]
        spec, donor = info
        hit = assign_apobec.get((spec, mtype, tri))
        if hit is None:
            continue
        site_key = (parts[i_chr], parts[i_pos], alt)
        if site_key in seen_site:
            continue
        seen_site.add(site_key)

        sig_id, post_p = hit
        seq20 = seq21[:10] + seq21[11:]  # offsets -10..-1, +1..+10
        seqs_list.append(seq20.encode("ascii"))
        sig_list.append(sig_id)
        mut_list.append(MUT_CODE[mtype])
        prob_list.append(post_p)

        if donor not in donor_map:
            donor_map[donor] = len(donor_map)
        donor_list.append(donor_map[donor])

        ct = spec_ctype.get(spec, parts[i_proj])
        if ct not in ctype_map:
            ctype_map[ct] = len(ctype_map)
        ctype_list.append(ctype_map[ct])

        frac13_list.append(spec_sbs13_frac.get(spec, -1.0))
        try:
            vaf_list.append(float(parts[i_vaf]))
        except ValueError:
            vaf_list.append(-1.0)
        genic_list.append(0 if parts[i_vclass] in ("IGR", "Flank", "5'Flank", "3'Flank") else 1)

    proc.wait()
    N = len(seqs_list)
    arr20 = lut[np.frombuffer(b"".join(seqs_list), dtype=np.uint8).reshape(N, 20)]
    sig_arr = np.array(sig_list, dtype=np.int8)
    mut_arr = np.array(mut_list, dtype=np.int8)
    prob_arr = np.array(prob_list, dtype=np.float32)
    donor_arr = np.array(donor_list, dtype=np.int32)
    ctype_arr = np.array(ctype_list, dtype=np.int32)
    frac13_arr = np.array(frac13_list, dtype=np.float32)
    vaf_arr = np.array(vaf_list, dtype=np.float32)
    genic_arr = np.array(genic_list, dtype=np.int8)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)

    print(f"[Part C] Streamed DEV MAF in {time.time()-t0:.1f}s -> N={N:,} unique APOBEC SNVs across {len(donor_map)} DEV donors", flush=True)
    print(f"  Breakdown: SBS2(C>T)={int(np.sum((sig_arr==0)&(mut_arr==0))):,}, "
          f"SBS13(C>G)={int(np.sum((sig_arr==1)&(mut_arr==1))):,}, "
          f"SBS13(C>A)={int(np.sum((sig_arr==1)&(mut_arr==2))):,}", flush=True)

    ref_vec_23 = np.array(frozen_templates["(+2,+3)"]["unit_theta_fg_v4"])
    ref_vec_34 = np.array(frozen_templates["(+3,+4)"]["unit_theta_fg_v4"])
    i2, i3, i4 = OFF_IDX_20[2], OFF_IDX_20[3], OFF_IDX_20[4]

    def compare_masks(name_a: str, mask_a: np.ndarray, name_b: str, mask_b: np.ndarray, pair=(2, 3), stratify_by_donor: bool = False) -> dict:
        m = mask_a | mask_b
        y = mask_b[m].astype(np.int8)  # 0=A, 1=B
        ia, ib = OFF_IDX_20[pair[0]], OFF_IDX_20[pair[1]]
        strat = (donor_arr[m].astype(np.int64) * 16 + tri_arr[m].astype(np.int64)) if stratify_by_donor else tri_arr[m]
        t0, t1 = wp.build_stratified_2sample_tables(arr20[m], y, strat, ia, ib)
        res = wp.score_and_fisher_2sample(t0, t1)
        ref_v = ref_vec_23 if pair == (2, 3) else ref_vec_34
        p1 = wp.project_subspace_test(res["U"], res["I"], ref_v[:, None])
        subs = wp.build_named_subspaces()
        r_rce = wp.project_subspace_test(res["U"], res["I"], subs["V4_rc_even_6df"])
        r_rco = wp.project_subspace_test(res["U"], res["I"], subs["V4_rc_odd_3df"])
        c_rco = wp.conditional_subspace_test(res["U"], res["I"], subs["V4_rc_odd_3df"])
        th = res["theta_hat"]
        cos_v = float(np.dot(th, ref_v) / max(np.linalg.norm(th), 1e-12))
        return {
            "contrast": f"{name_b} vs {name_a}",
            "pair": list(pair),
            "stratified_by_donor": stratify_by_donor,
            "n_a": int(mask_a.sum()),
            "n_b": int(mask_b.sum()),
            "T9": round(res["T9_score"], 2),
            "p_9df": float(f"{res['p_T9']:.3e}"),
            "Z_1df_on_dev_template": round(p1["Z"], 3),
            "gamma_1df": round(p1["gamma"], 4),
            "se_1df": round(p1["se"], 4),
            "p_1df": float(f"{p1['p']:.3e}"),
            "cos_with_dev_template": round(cos_v, 4),
            "T_rc_even_6df": round(r_rce["T"], 2),
            "T_rc_odd_3df": round(r_rco["T"], 2),
            "T_rc_odd_cond_3df": round(c_rco["T"], 2),
            "theta_4x4": np.round(res["theta_4x4"], 4).tolist(),
        }

    # C1: THE 3-WAY CAUSAL TRIANGLE (SBS2 C>T vs SBS13 C>A vs SBS13 C>G) — ALL + P>=0.95 + YTCA + donor x tri!
    m_sbs2_ct = (sig_arr == 0) & (mut_arr == 0)
    m_sbs13_cg = (sig_arr == 1) & (mut_arr == 1)
    m_sbs13_ca = (sig_arr == 1) & (mut_arr == 2)
    # Clean SBS13 transversions (C>G + C>A): excludes 432 non-TCN (GCA/ACA) C>T rows with P(SBS13)>=0.70!
    m_sbs13_transv = m_sbs13_cg | m_sbs13_ca
    n_excl_sbs13_ct = int(np.sum((sig_arr == 1) & (mut_arr == 0)))
    n_excl_sbs2_non_ct = int(np.sum((sig_arr == 0) & (mut_arr != 0)))
    m_hi = prob_arr >= 0.95
    m_tca = tri_arr == 12  # TCA
    m_ytca = m_tca & ((arr20[:, OFF_IDX_20[-2]] == 1) | (arr20[:, OFF_IDX_20[-2]] == 3))
    m_rtca = m_tca & ((arr20[:, OFF_IDX_20[-2]] == 0) | (arr20[:, OFF_IDX_20[-2]] == 2))

    # Within-same-CA-donors masks (eliminates donor-composition mismatch for SBS13 C>A!)
    ca_donor_counts = np.bincount(donor_arr[m_sbs13_ca], minlength=len(donor_map))
    ca_donor_ids = np.flatnonzero(ca_donor_counts > 0)
    top2_ca_donors = np.argsort(ca_donor_counts)[::-1][:2]
    m_ca_donors = np.isin(donor_arr, ca_donor_ids)
    m_ca_donors_notop2 = m_ca_donors & (~np.isin(donor_arr, top2_ca_donors))

    causal_triangle = {
        "excluded_non_canonical_counts": {
            "sbs13_ct_excluded_non_tcn": n_excl_sbs13_ct,
            "sbs2_non_ct_excluded": n_excl_sbs2_non_ct,
            "n_sbs13_ca_donors": int(len(ca_donor_ids)),
            "top2_sbs13_ca_donors_share_pct": round(100.0 * float(ca_donor_counts[top2_ca_donors].sum()) / max(int(m_sbs13_ca.sum()), 1), 2),
        },
        "pair_2_3": {
            "SBS13_transv_vs_SBS2_CT": compare_masks("SBS2_CT", m_sbs2_ct, "SBS13_CG_CA", m_sbs13_transv, (2, 3)),
            "SBS13_CG_vs_SBS2_CT": compare_masks("SBS2_CT", m_sbs2_ct, "SBS13_CG_REV1", m_sbs13_cg, (2, 3)),
            "SBS13_CA_vs_SBS2_CT": compare_masks("SBS2_CT", m_sbs2_ct, "SBS13_CA_Arule", m_sbs13_ca, (2, 3)),
            "SBS13_CG_vs_SBS13_CA": compare_masks("SBS13_CA_Arule", m_sbs13_ca, "SBS13_CG_REV1", m_sbs13_cg, (2, 3)),
            "DONOR_STRAT_SBS13_CG_vs_SBS2_CT": compare_masks("SBS2_CT", m_sbs2_ct, "SBS13_CG_REV1", m_sbs13_cg, (2, 3), stratify_by_donor=True),
            "DONOR_STRAT_SBS13_CA_vs_SBS2_CT": compare_masks("SBS2_CT", m_sbs2_ct, "SBS13_CA_Arule", m_sbs13_ca, (2, 3), stratify_by_donor=True),
            "DONOR_STRAT_SBS13_CG_vs_SBS13_CA": compare_masks("SBS13_CA_Arule", m_sbs13_ca, "SBS13_CG_REV1", m_sbs13_cg, (2, 3), stratify_by_donor=True),
            "DONOR_STRAT_NOTOP2_SBS13_CG_vs_SBS13_CA": compare_masks("SBS13_CA_noTop2", m_sbs13_ca & m_ca_donors_notop2, "SBS13_CG_noTop2", m_sbs13_cg & m_ca_donors_notop2, (2, 3), stratify_by_donor=True),
            "DONOR_STRAT_NOTOP2_SBS13_CA_vs_SBS2_CT": compare_masks("SBS2_CT_noTop2", m_sbs2_ct & m_ca_donors_notop2, "SBS13_CA_noTop2", m_sbs13_ca & m_ca_donors_notop2, (2, 3), stratify_by_donor=True),
            "P95_SBS13_CG_vs_SBS2_CT": compare_masks("SBS2_CT_P95", m_sbs2_ct & m_hi, "SBS13_CG_P95", m_sbs13_cg & m_hi, (2, 3)),
            "P95_SBS13_CA_vs_SBS2_CT": compare_masks("SBS2_CT_P95", m_sbs2_ct & m_hi, "SBS13_CA_P95", m_sbs13_ca & m_hi, (2, 3)),
            "P95_SBS13_CG_vs_SBS13_CA": compare_masks("SBS13_CA_P95", m_sbs13_ca & m_hi, "SBS13_CG_P95", m_sbs13_cg & m_hi, (2, 3)),
            "YTCA_SBS13_CG_vs_SBS2_CT": compare_masks("YTCA_SBS2_CT", m_sbs2_ct & m_ytca, "YTCA_SBS13_CG", m_sbs13_cg & m_ytca, (2, 3)),
            "YTCA_SBS13_CA_vs_SBS2_CT": compare_masks("YTCA_SBS2_CT", m_sbs2_ct & m_ytca, "YTCA_SBS13_CA", m_sbs13_ca & m_ytca, (2, 3)),
            "YTCA_SBS13_CG_vs_SBS13_CA": compare_masks("YTCA_SBS13_CA", m_sbs13_ca & m_ytca, "YTCA_SBS13_CG", m_sbs13_cg & m_ytca, (2, 3)),
        },
        "pair_3_4": {
            "SBS13_CG_vs_SBS2_CT": compare_masks("SBS2_CT", m_sbs2_ct, "SBS13_CG_REV1", m_sbs13_cg, (3, 4)),
            "SBS13_CA_vs_SBS2_CT": compare_masks("SBS2_CT", m_sbs2_ct, "SBS13_CA_Arule", m_sbs13_ca, (3, 4)),
            "SBS13_CG_vs_SBS13_CA": compare_masks("SBS13_CA_Arule", m_sbs13_ca, "SBS13_CG_REV1", m_sbs13_cg, (3, 4)),
            "DONOR_STRAT_SBS13_CG_vs_SBS13_CA": compare_masks("SBS13_CA_Arule", m_sbs13_ca, "SBS13_CG_REV1", m_sbs13_cg, (3, 4), stratify_by_donor=True),
        },
    }

    # C2: Donor-level cluster bootstrap (resample DEV donors with replacement, B=300) + Leave-top-5-donors-out!
    # Restrict cleanly to canonical SBS2(C>T) vs SBS13(C>G+C>A), excluding non-TCN SBS13(C>T) & SBS2(non-C>T)!
    m_canon = m_sbs2_ct | m_sbs13_transv
    n_donors = len(donor_map)
    cell23 = arr20[:, i2].astype(np.int64) * 4 + arr20[:, i3].astype(np.int64)
    donor_counts = np.bincount(donor_arr[m_canon], minlength=n_donors)
    top5_donors = np.argsort(donor_counts)[::-1][:5]
    top5_set = set(int(d) for d in top5_donors)
    m_notop5 = ~np.isin(donor_arr, list(top5_set))
    notop5_res = compare_masks("SBS2_noTop5", m_sbs2_ct & m_notop5, "SBS13_noTop5", m_sbs13_transv & m_notop5, (2, 3))

    # Build (n_donors, 16_tri, 2_sig, 16_cell) count tensor strictly on m_canon for exact donor cluster bootstrap
    d_flat = ((donor_arr[m_canon].astype(np.int64) * 16 + tri_arr[m_canon].astype(np.int64)) * 2 + sig_arr[m_canon].astype(np.int64)) * 16 + cell23[m_canon]
    d_tensor = np.bincount(d_flat, minlength=n_donors * 512).reshape(n_donors, 16, 2, 16)
    rng_b = np.random.default_rng(2026120499)
    B_boot = 300
    boot_gammas = np.empty(B_boot, dtype=np.float64)
    for b in range(B_boot):
        w_d = rng_b.multinomial(n_donors, np.full(n_donors, 1.0 / n_donors))
        agg = np.tensordot(w_d, d_tensor, axes=([0], [0]))  # (16, 2, 16)
        t0 = [agg[s, 0].reshape(4, 4) for s in range(16)]
        t1 = [agg[s, 1].reshape(4, 4) for s in range(16)]
        rb = wp.score_and_fisher_2sample(t0, t1)
        pb = wp.project_subspace_test(rb["U"], rb["I"], ref_vec_23[:, None])
        boot_gammas[b] = pb["gamma"]

    # Also compute donor-level Z distribution across individual high-count DEV donors (>=200 SBS2 AND >=200 SBS13)
    inv_donor = {v: k for k, v in donor_map.items()}
    per_donor_z = []
    for d_id in range(n_donors):
        n2_d = int(d_tensor[d_id, :, 0, :].sum())
        n13_d = int(d_tensor[d_id, :, 1, :].sum())
        if n2_d >= 200 and n13_d >= 200:
            t0 = [d_tensor[d_id, s, 0].reshape(4, 4) for s in range(16)]
            t1 = [d_tensor[d_id, s, 1].reshape(4, 4) for s in range(16)]
            rd = wp.score_and_fisher_2sample(t0, t1)
            pd1 = wp.project_subspace_test(rd["U"], rd["I"], ref_vec_23[:, None])
            per_donor_z.append({
                "donor": inv_donor[d_id],
                "n_sbs2": n2_d,
                "n_sbs13": n13_d,
                "Z_1df": round(pd1["Z"], 2),
                "gamma_1df": round(pd1["gamma"], 4),
            })
    per_donor_z.sort(key=lambda x: x["n_sbs2"] + x["n_sbs13"], reverse=True)
    n_pos_donors = sum(1 for x in per_donor_z if x["Z_1df"] > 0)

    # C2b: Donor-cluster bootstrap (B=300) for the causal triangle arms (T03-S7)
    def donor_cluster_boot_contrast(m_a: np.ndarray, m_b: np.ndarray, seed: int = 2026120477) -> dict:
        m_u = m_a | m_b
        d_sub = donor_arr[m_u]
        uniq_d, inv_d = np.unique(d_sub, return_inverse=True)
        K_d = len(uniq_d)
        if K_d < 3:
            return {"n_donors": K_d, "Z_cluster": float("nan")}
        y_sub = m_b[m_u].astype(np.int64)
        flat = ((inv_d.astype(np.int64) * 16 + tri_arr[m_u].astype(np.int64)) * 2 + y_sub) * 16 + cell23[m_u]
        tens = np.bincount(flat, minlength=K_d * 512).reshape(K_d, 16, 2, 16)
        # Precompute per-donor within-donor (donor x tri) U_d and I_d for fast exact donor-stratified cluster SE!
        U_d = np.zeros((K_d, 9), dtype=np.float64)
        I_d = np.zeros((K_d, 9, 9), dtype=np.float64)
        for k in range(K_d):
            rk = wp.score_and_fisher_2sample([tens[k, s, 0].reshape(4, 4) for s in range(16)],
                                             [tens[k, s, 1].reshape(4, 4) for s in range(16)])
            U_d[k] = rk["U"]
            I_d[k] = rk["I"]
        # Point estimate (donor x tri stratified)
        U_tot = U_d.sum(axis=0)
        I_tot = I_d.sum(axis=0)
        p_pt = wp.project_subspace_test(U_tot, I_tot, ref_vec_23[:, None])
        rc_odd_pt = wp.conditional_subspace_test(U_tot, I_tot, wp.build_named_subspaces()["V4_rc_odd_3df"])
        rng_c = np.random.default_rng(seed)
        bg = np.empty(300, dtype=np.float64)
        for bi in range(300):
            w = rng_c.multinomial(K_d, np.full(K_d, 1.0 / K_d))
            Ub = np.tensordot(w, U_d, axes=([0], [0]))
            Ib = np.tensordot(w, I_d, axes=([0], [0]))
            bg[bi] = wp.project_subspace_test(Ub, Ib, ref_vec_23[:, None])["gamma"]
        sd_c = float(np.std(bg, ddof=1))
        return {
            "n_donors": int(K_d),
            "gamma_donor_strat": round(float(p_pt["gamma"]), 4),
            "sd_gamma_cluster": round(sd_c, 4),
            "Z_cluster_insample_dev_template": round(float(p_pt["gamma"]) / max(sd_c, 1e-12), 2),
            "ci95_gamma_cluster": [round(float(np.percentile(bg, 2.5)), 4), round(float(np.percentile(bg, 97.5)), 4)],
            "T_cond_RC_odd_given_even": round(float(rc_odd_pt["T"]), 2),
            "p_cond_RC_odd_given_even": float(f"{rc_odd_pt['p']:.3e}"),
        }

    causal_triangle["donor_cluster_bootstrap_2_3"] = {
        "DONOR_STRAT_SBS13_CG_vs_SBS13_CA": donor_cluster_boot_contrast(m_sbs13_ca, m_sbs13_cg, 2026120471),
        "DONOR_STRAT_NOTOP2_SBS13_CG_vs_SBS13_CA": donor_cluster_boot_contrast(m_sbs13_ca & m_ca_donors_notop2, m_sbs13_cg & m_ca_donors_notop2, 2026120472),
        "DONOR_STRAT_SBS13_CG_vs_SBS2_CT": donor_cluster_boot_contrast(m_sbs2_ct, m_sbs13_cg, 2026120473),
        "DONOR_STRAT_SBS13_CA_vs_SBS2_CT": donor_cluster_boot_contrast(m_sbs2_ct, m_sbs13_ca, 2026120474),
    }

    donor_robustness = {
        "n_dev_donors_total": n_donors,
        "top5_donors_share_pct": round(100.0 * float(donor_counts[top5_donors].sum()) / max(int(m_canon.sum()), 1), 2),
        "leave_top5_donors_out": notop5_res,
        "donor_cluster_bootstrap_B300": {
            "mean_gamma": round(float(np.mean(boot_gammas)), 4),
            "sd_gamma_cluster": round(float(np.std(boot_gammas, ddof=1)), 4),
            "Z_cluster": round(float(np.mean(boot_gammas) / max(np.std(boot_gammas, ddof=1), 1e-12)), 2),
            "ci95_gamma": [round(float(np.percentile(boot_gammas, 2.5)), 4), round(float(np.percentile(boot_gammas, 97.5)), 4)],
        },
        "high_count_donors_n200_each": {
            "n_donors": len(per_donor_z),
            "n_same_sign_pos": n_pos_donors,
            "frac_same_sign": round(n_pos_donors / max(len(per_donor_z), 1), 4),
            "median_Z": round(float(np.median([x["Z_1df"] for x in per_donor_z])), 2) if per_donor_z else 0.0,
            "top15_donors": per_donor_z[:15],
        },
    }

    # C3: Per-cancer-type replication
    inv_ctype = {v: k for k, v in ctype_map.items()}
    ctype_rows = []
    for ct_id, ct_name in inv_ctype.items():
        mc = ctype_arr == ct_id
        n2_c = int(np.sum(mc & m_sbs2_ct))
        n13_c = int(np.sum(mc & m_sbs13_transv))
        if n2_c >= 500 and n13_c >= 500:
            res_ct = compare_masks(f"{ct_name}_SBS2", mc & m_sbs2_ct, f"{ct_name}_SBS13", mc & m_sbs13_transv, (2, 3))
            ctype_rows.append({"cancer_type": ct_name, **{k: res_ct[k] for k in ("n_a", "n_b", "T9", "Z_1df_on_dev_template", "gamma_1df", "se_1df", "cos_with_dev_template")}})
    ctype_rows.sort(key=lambda x: x["n_a"] + x["n_b"], reverse=True)

    # C4: Tumor SBS13/(SBS2+SBS13) routing-ratio strata + Genic vs Intergenic + Clonal vs Subclonal VAF
    valid_f = (frac13_arr >= 0) & m_canon
    q_edges = np.percentile(frac13_arr[valid_f], [0, 33.3, 66.7, 100])
    routing_strata = {}
    for lbl, lo, hi in [
        ("low_SBS13_tertile", q_edges[0] - 1e-6, q_edges[1]),
        ("mid_SBS13_tertile", q_edges[1], q_edges[2]),
        ("high_SBS13_tertile", q_edges[2], q_edges[3] + 1e-6),
    ]:
        ms = valid_f & (frac13_arr > lo) & (frac13_arr <= hi)
        rc = compare_masks("SBS2", ms & m_sbs2_ct, "SBS13", ms & m_sbs13_transv, (2, 3))
        routing_strata[lbl] = {
            "sbs13_frac_range": [round(float(max(lo, 0.0)), 3), round(float(min(hi, 1.0)), 3)],
            "n_sbs2": rc["n_a"],
            "n_sbs13": rc["n_b"],
            "T9": rc["T9"],
            "Z_1df": rc["Z_1df_on_dev_template"],
            "gamma_1df": rc["gamma_1df"],
            "se_1df": rc["se_1df"],
        }

    misc_strata = {
        "genic": compare_masks("SBS2_genic", m_sbs2_ct & (genic_arr == 1), "SBS13_genic", m_sbs13_transv & (genic_arr == 1), (2, 3)),
        "intergenic": compare_masks("SBS2_igr", m_sbs2_ct & (genic_arr == 0), "SBS13_igr", m_sbs13_transv & (genic_arr == 0), (2, 3)),
        "high_VAF_ge035": compare_masks("SBS2_hiVAF", m_sbs2_ct & (vaf_arr >= 0.35), "SBS13_hiVAF", m_sbs13_transv & (vaf_arr >= 0.35), (2, 3)),
        "low_VAF_lt020": compare_masks("SBS2_loVAF", m_sbs2_ct & (vaf_arr >= 0) & (vaf_arr < 0.20), "SBS13_loVAF", m_sbs13_transv & (vaf_arr >= 0) & (vaf_arr < 0.20), (2, 3)),
    }

    return {
        "n_dev_unique_apobec_snvs": N,
        "causal_triangle_SBS2_CT_vs_SBS13_CA_vs_SBS13_CG": causal_triangle,
        "donor_robustness": donor_robustness,
        "per_cancer_type_dev": ctype_rows,
        "routing_ratio_tertiles": routing_strata,
        "genic_and_vaf_strata": {
            k: {f: v[f] for f in ("n_a", "n_b", "T9", "Z_1df_on_dev_template", "gamma_1df", "se_1df")}
            for k, v in misc_strata.items()
        },
    }


def main() -> None:
    t0 = time.time()
    verify_hashes()
    part_ab, frozen_templates = part_a_and_b_cohorts()
    part_c = part_c_raw_maf_dev(frozen_templates)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    out = {
        "split_seal": "PCAWG discovery (DEV) ONLY; validation (VAL_DEV) and nonPCAWG (VAULT_FINAL) untouched.",
        "runtime_sec": round(time.time() - t0, 2),
        "part_ab_cohorts": part_ab,
        "part_c_raw_maf_dev": part_c,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    OUT_TEMPLATE.write_text(json.dumps({
        "frozen_from": "PCAWG discovery (DEV) only",
        "sha256_pcawg_split": EXPECTED_SHA[SPLIT_TSV],
        "templates": frozen_templates,
    }, indent=2) + "\n")

    # Crisp terminal readout of the scientific discoveries!
    print("\n================ KEY FINDINGS (PCAWG DEV ONLY) ================", flush=True)
    print("\n1. Top 8 dd pairs (+2..+8 & flanks) with V4_diag/off & RC_even/odd split:")
    for r in part_ab["top15_dd_scan"][:8]:
        print(f"  {str(tuple(r['pair'])):>8s} | T9_dd={r['T9_dd']:7.2f} | diag3={r['T_diag_3df']:6.2f} | off6={r['T_off_6df']:6.2f} ({100*r['frac_off']:4.1f}%) | RC_even6={r['T_rc_even_6df']:6.2f} | RC_odd3={r['T_rc_odd_3df']:6.2f} ({100*r['frac_rc_odd']:4.1f}%)")

    print("\n2. (+2,+3) Subspace & Biophysical Breakdown (dd):")
    d23 = part_ab["headline_pair_details"]["(+2,+3)"]["dd_report"]["subspaces"]
    for k in ("V4_diag_3df", "V4_off_6df", "V4_off_sym_3df", "V4_off_anti_3df", "V4_rc_even_6df", "V4_rc_odd_3df",
              "phys_SantaLucia_dG_1df", "phys_Olson_Roll_1df", "phys_Olson_Twist_1df", "phys_Olson_Slide_1df",
              "phys_Olson_Flex_1df", "phys_dG_Roll_Twist_3df"):
        s = d23[k]
        print(f"  {k:24s} (df={s['df']}) | T={s['T']:7.2f} | fisher_sh={100*s['fisher_share']:5.1f}% | euclid_sh={100*s['euclid_share']:5.1f}% | p={s['p']:.2e}")

    print("\n3. A3A (YTCA) vs A3B (RTCA) & Non-Hairpin Stratification on (+2,+3):")
    for k in ("YTCA_A3A", "RTCA_A3B", "YTCA_nonhairpin", "RTCA_nonhairpin", "YTCT_A3A", "RTCT_A3B"):
        s = part_ab["a3a_vs_a3b_and_hairpin_strat"][k]
        print(f"  {k:16s} | n2={s['n_sbs2_fg']:5d} n13={s['n_sbs13_fg']:5d} | dd_T9={s['dd_23_T9']:6.2f} | fg_T9={s['fg_23_T9']:6.2f} | Z1={s['fg_23_Z_1df']:6.2f} | cos={s['fg_23_cos_with_global_dd']:+.3f}")
    print("  Cosines:", part_ab["a3a_vs_a3b_cosines"])

    print("\n4. THE 3-WAY CAUSAL TRIANGLE (SBS2 C>T vs SBS13 C>A [UNG+A-rule] vs SBS13 C>G [UNG+REV1]):")
    for k, v in part_c["causal_triangle_SBS2_CT_vs_SBS13_CA_vs_SBS13_CG"]["pair_2_3"].items():
        print(f"  {k:28s} | nA={v['n_a']:6d} nB={v['n_b']:6d} | T9={v['T9']:7.2f} | Z1={v['Z_1df_on_dev_template']:+6.2f} | gamma={v['gamma_1df']:+.4f}±{v['se_1df']:.4f} | cos={v['cos_with_dev_template']:+.3f}")

    print("\n5. Donor Cluster Robustness:", json.dumps({
        "Z_cluster_B300": part_c["donor_robustness"]["donor_cluster_bootstrap_B300"]["Z_cluster"],
        "leave_top5_T9": part_c["donor_robustness"]["leave_top5_donors_out"]["T9"],
        "high_count_donors_same_sign": f"{part_c['donor_robustness']['high_count_donors_n200_each']['n_same_sign_pos']}/{part_c['donor_robustness']['high_count_donors_n200_each']['n_donors']}",
    }))
    print(f"\n[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

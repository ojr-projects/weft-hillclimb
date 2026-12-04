#!/usr/bin/env python3
"""v02_petljak_causal_ko.py — Zero-Peeking Causal Knockout Validation of
SBS2 vs SBS13 +2..+8 Downstream Epistasis in Petljak et al. (Nature 2022)
Isogenic Human Cancer Cell Line Clones (WT, A3B_KO, A3A_KO, A3A_A3B_KO,
UNG2_KO, REV1_KO, UNG-GFP, SMUG_KO).

ZERO-PEEKING DESIGN:
  - Uses ONLY frozen PCAWG DEV (+2,+3) and (+3,+4) templates from
    results/v01_frozen_dev_sbs2_sbs13_template.json (locked prior to downloading Petljak 2022).
  - Never touches PCAWG validation (VAL_DEV) or nonPCAWG (VAULT_FINAL).

Tests performed:
  1. Per-genotype & per-cell-line TCN mutation spectrum (C>T, C>G, C>A counts & fractions)
     strictly on non-red unique daughter clones with unrelated_filter == 0 (de novo SNVs).
  2. Test B1 (WT Positive Control & 3-Way Causal Triangle Replication):
     - WT TCN C>G vs C>T, C>G vs C>A, and C>A vs C>T (stratified by cell_line x tri AND clone x tri!)
     - Pooled WT + A3B_KO + SMUG_KO (all REV1-intact, UNG2-intact APOBEC-active arms!)
     - Side-by-side 9-df whole-window vs 1-df frozen PCAWG DEV template (real-data small-N rescue!)
  3. Test B2 (A3B_KO Pure Endogenous A3A Proof & A3A_KO / A3A_A3B_KO Controls):
     - A3B_KO (pure A3A!) C>G vs C>T and C>G vs C>A
     - YTCA vs RTCA inside Petljak WT + A3B_KO
     - Non-TCN (VCN) negative control inside WT + A3B_KO
  4. Test B3 (DECISIVE CAUSAL KNOCKOUT TESTS — UNG2_KO, REV1_KO, SMUG_KO, UNG-GFP):
     - B3a (REV1_KO): Direct test of REV1 deletion on (i) residual C>G vs C>T (vs isogenic WT dd!),
       (ii) REV1_KO C>A vs isogenic WT C>A, (iii) REV1_KO total TCN vs isogenic WT C>T & WT pooled.
     - B3b (UNG2_KO Zero-SBS13 Routing Dilution Proof):
       Compare UNG2_KO total TCN (all forced to C>T) vs isogenic WT C>T-only (predicted Z > 0!)
       AND vs isogenic WT pooled TCN (C>T + C>G + C>A, predicted NULL Z ~ 0!) in BT-474 & MDA-MB-453!
       Also compare UNG2_KO C>T vs A3B_KO C>T / pooled and vs SMUG_KO (specificity control!).
     - B3c (SMUG_KO Specificity Control): SMUG1 KO should retain intact WT C>G vs C>T (+2,+3)!
     - B3d (UNG-GFP Gain-of-Function in BC-1): C>G vs C>T and C>G vs C>A under UNG2 overexpression!
  5. Multi-pair +2..+8 frozen transfer replication & clone-level cluster bootstrap!

Outputs: workspaces/03_weft_repair/results/v02_petljak_causal_ko.json
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from scipy.stats import chi2, norm

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys as wp

SCRATCH_PET = Path("/home/oliver/code/weft-hillclimb/scratch/03_weft_repair/petljak2022")
TABLE_S1_XLSX = SCRATCH_PET / "41586_2022_4972_MOESM3_ESM.xlsx"
TABLE_S8_TXT = SCRATCH_PET / "41586_2022_4972_MOESM10_ESM" / "Table_S8_SBS.txt"
HG19_FA_GZ = Path("/home/oliver/code/WEFT/data/pcawg/hg19.fa.gz")
TEMPLATE_JSON = SCRIPT_DIR.parent / "results" / "v01_frozen_dev_sbs2_sbs13_template.json"
OUT_JSON = SCRIPT_DIR.parent / "results" / "v02_petljak_causal_ko.json"

EXPECTED_S1_SHA = "f9e50e8987478ccff83557ab4815b20bb0108cdc159f98eeb6cb8daa2f674f01"
EXPECTED_S8_SHA = "2fb5d95894edb9eb5fc3fdc56d36107fbf88929076e7b7dbf7ad5ee9e0744bca"
FORBIDDEN_TOKENS = ("validation", "nonpcawg", "chr18", "chr20")


def verify_sha256(path: Path, expected: str) -> None:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    got = h.hexdigest()
    if got != expected:
        raise RuntimeError(f"SHA256 mismatch for {path}: got {got}, expected {expected}")
VALID_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
OFFSETS_30 = list(range(-15, 0)) + list(range(1, 16))
OFF_IDX_30 = {o: i for i, o in enumerate(OFFSETS_30)}
OFFS_REL = np.array(OFFSETS_30, dtype=np.int64)

LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
COMP_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
COMP_BASE = {"A": "T", "C": "G", "G": "C", "T": "A"}


def guard_path(p: Path) -> None:
    s = str(p).lower()
    for tok in FORBIDDEN_TOKENS:
        if tok in s:
            raise RuntimeError(f"VAULT GUARD VIOLATION: '{tok}' in {p}")


def parse_table_s1(xlsx_path: Path) -> Dict[str, dict]:
    """Parse Petljak 2022 Supplementary Table 1: return map from Sample name -> metadata
    for strictly non-red unique daughter clones (excluding parents & red-filled non-unique clones).
    """
    with zipfile.ZipFile(xlsx_path) as zf:
        ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
        sst = [
            "".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"))
            for si in ET.fromstring(zf.read("xl/sharedStrings.xml")).findall("s:si", ns)
        ]
        st_root = ET.fromstring(zf.read("xl/styles.xml"))
        fills = [
            fl.find("s:patternFill/s:fgColor", ns).attrib.get("rgb", "")
            if fl.find("s:patternFill/s:fgColor", ns) is not None
            else ""
            for fl in st_root.findall(".//s:fills/s:fill", ns)
        ]
        xfs = st_root.findall(".//s:cellXfs/s:xf", ns)
        sh = ET.fromstring(zf.read("xl/worksheets/sheet1.xml"))

        meta: Dict[str, dict] = {}
        n_red = 0
        n_parent = 0
        for row in sh.findall(".//s:sheetData/s:row", ns):
            vals = []
            row_fills = set()
            for c in row.findall("s:c", ns):
                fi = int(xfs[int(c.attrib.get("s", 0))].attrib.get("fillId", 0))
                row_fills.add(fills[fi])
                t = c.attrib.get("t")
                v = c.find("s:v", ns)
                vals.append("" if v is None else (sst[int(v.text)] if t == "s" else (v.text or "")))
            if len(vals) < 4 or vals[0] in ("", "Experiment") or vals[0].startswith("In a few"):
                continue
            exp, time_d, seq_fn, cname = vals[0].strip(), vals[1].strip(), vals[2].strip(), vals[3].strip()
            is_red = "FFFF7E79" in row_fills
            is_parent = ("parent" in time_d.lower()) or (time_d in ("", "NA"))
            if is_parent:
                n_parent += 1
                continue
            if is_red:
                n_red += 1
                continue
            cell_line = cname.split("_")[0]
            rec = {"exp": exp, "cell_line": cell_line, "clone": cname, "seq_file": seq_fn, "days": time_d}
            # Table_S8_SBS.txt uses Clone_name exclusively; NEVER index by seq_file because
            # sample-swapped clones (e.g. JSC-1_B.22 WT vs JSC-1_D.22 A3A_KO) collide on seq_file!
            assert cname not in meta, f"Duplicate Clone_name in Table S1: {cname}"
            meta[cname] = rec
        print(f"[S1] Parsed {len(meta)} unique non-red daughter clones (excluded {n_parent} parents, {n_red} red non-unique)", flush=True)
        return meta


def load_petljak_snvs_with_hg19(clone_meta: Dict[str, dict]) -> dict:
    """Stream Table_S8_SBS.txt and extract +-15 bp uppercase hg19 context around every
    de novo (unrelated_filter == 0) pyrimidine-oriented C-mutation (and T-mutation) SNV.
    Verifies 100% hg19 Ref match!
    """
    t0 = time.time()
    by_chrom: Dict[str, List[Tuple[int, str, str, str, str, str]]] = defaultdict(list)
    n_tot = 0
    n_denovo = 0
    n_non_red = 0
    n_dup_dropped = 0
    seen_cl_locus = set()
    with open(TABLE_S8_TXT, "r", encoding="ascii") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        col = {n: i for i, n in enumerate(hdr)}
        i_samp, i_chr, i_pos = col["Sample"], col["Chrom"], col["Pos"]
        i_ref, i_alt, i_unrel = col["Ref"], col["Alt"], col["unrelated_filter"]
        for line in f:
            n_tot += 1
            ps = line.rstrip("\n").split("\t")
            if ps[i_unrel] != "0":
                continue
            n_denovo += 1
            rec = clone_meta.get(ps[i_samp])
            if rec is None:
                continue
            n_non_red += 1
            ch_raw = ps[i_chr]
            ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
            if ch not in VALID_CHROMS:
                continue
            ref, alt = ps[i_ref].upper(), ps[i_alt].upper()
            if len(ref) != 1 or len(alt) != 1 or ref == alt or ref not in "ACGT" or alt not in "ACGT":
                continue
            pos0 = int(ps[i_pos]) - 1
            lkey = (rec["cell_line"], ch, pos0, alt)
            if lkey in seen_cl_locus:
                n_dup_dropped += 1
                continue
            seen_cl_locus.add(lkey)
            by_chrom[ch].append((pos0, ref, alt, rec["exp"], rec["cell_line"], rec["clone"]))

    print(f"[S8] Filtered {n_tot:,} rows -> {n_denovo:,} de novo -> {n_non_red:,} non-red -> {n_non_red - n_dup_dropped:,} unique loci (dropped {n_dup_dropped:,} sibling-clone dups) ({time.time()-t0:.1f}s)", flush=True)

    # Stream hg19.fa.gz once to extract exact +-15 bp windows (both repeat-masked uppercase AND full upper!)
    # Note: let's keep a flag `is_upper_win` so we can verify both all-accessible AND repeat-masked uppercase!
    seqs_list = []
    upper_flags = []
    mut_list = []      # 0:C>T, 1:C>G, 2:C>A, 3:T>C, 4:T>A, 5:T>G
    exp_list = []
    cline_list = []
    clone_list = []

    MUT_CODE = {"C>T": 0, "C>G": 1, "C>A": 2, "T>C": 3, "T>A": 4, "T>G": 5}
    LUT_ANY = np.full(256, 4, dtype=np.uint8)
    for _i, (_u, _l) in enumerate(zip(b"ACGT", b"acgt")):
        LUT_ANY[_u] = _i
        LUT_ANY[_l] = _i

    n_ref_match = 0
    n_ref_total = 0

    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur_ch = None
    chunks: List[bytes] = []

    def process_ch(ch_name: str, seq_bytes: bytes) -> None:
        nonlocal n_ref_match, n_ref_total
        pts = by_chrom.get(ch_name)
        if not pts:
            return
        raw = np.frombuffer(seq_bytes, dtype=np.uint8)
        arr_any = LUT_ANY[raw]
        arr_up = LUT_UPPER[raw]
        L = len(arr_any)
        for pos0, ref, alt, exp, cl, clone in pts:
            if pos0 < 15 or pos0 >= L - 15:
                continue
            b0 = int(arr_any[pos0])
            if b0 >= 4:
                continue
            n_ref_total += 1
            if "ACGT"[b0] == ref:
                n_ref_match += 1
            else:
                continue
            win = arr_any[pos0 + OFFS_REL]
            if np.any(win >= 4):
                continue
            is_up = bool(np.all(arr_up[pos0 - 15 : pos0 + 16] < 4))
            if ref in ("C", "T"):
                mtype = f"{ref}>{alt}"
                w_ori = win.copy()
            else:
                mtype = f"{COMP_BASE[ref]}>{COMP_BASE[alt]}"
                w_ori = COMP_LUT[win[::-1]]
            seqs_list.append(w_ori)
            upper_flags.append(is_up)
            mut_list.append(MUT_CODE[mtype])
            exp_list.append(exp)
            cline_list.append(cl)
            clone_list.append(clone)

    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur_ch is not None:
                process_ch(cur_ch, b"".join(chunks))
            cur_ch = raw_line[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur_ch in by_chrom:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur_ch is not None:
        process_ch(cur_ch, b"".join(chunks))
    proc.wait()

    assert n_ref_match == n_ref_total and n_ref_total > 50_000, f"hg19 ref mismatch: {n_ref_match}/{n_ref_total}"
    print(f"[hg19] Extracted {len(seqs_list):,} SNVs with {n_ref_match:,}/{n_ref_total:,} (100.0%) exact hg19 Ref match ({time.time()-t0:.1f}s)", flush=True)

    arr30 = np.vstack(seqs_list)
    exp_arr = np.array(exp_list)
    cline_arr = np.array(cline_list)
    clone_arr = np.array(clone_list)
    mut_arr = np.array(mut_list, dtype=np.int8)
    upper_arr = np.array(upper_flags, dtype=bool)
    tri_arr = arr30[:, 14].astype(np.int32) * 4 + arr30[:, 15].astype(np.int32)  # b(-1)*4 + b(+1)
    # Integer IDs for fast stratification
    _, cline_id = np.unique(cline_arr, return_inverse=True)
    _, clone_id = np.unique(clone_arr, return_inverse=True)

    return {
        "arr30": arr30,
        "mut": mut_arr,
        "exp": exp_arr,
        "cline": cline_arr,
        "cline_id": cline_id.astype(np.int32),
        "clone": clone_arr,
        "clone_id": clone_id.astype(np.int32),
        "upper": upper_arr,
        "tri": tri_arr,
    }


def eval_contrast(
    data: dict,
    mask_a: np.ndarray,
    mask_b: np.ndarray,
    strat_mode: str,
    b_template: np.ndarray,
    pair: Tuple[int, int] = (2, 3),
) -> dict:
    """Evaluate exact 9-df T9 AND zero-peeking 1-df frozen PCAWG DEV projection (B - A)
    on pair (o1, o2), stratified by `tri`, `cline_x_tri`, or `clone_x_tri`."""
    m = mask_a | mask_b
    n_a = int(mask_a.sum())
    n_b = int(mask_b.sum())
    if n_a < 20 or n_b < 20:
        return {"n_a": n_a, "n_b": n_b, "too_small": True}
    arr = data["arr30"][m]
    y = mask_b[m].astype(np.int8)  # 0=A, 1=B
    tri = data["tri"][m]
    if strat_mode == "tri":
        st = tri
    elif strat_mode == "cline_x_tri":
        st = data["cline_id"][m] * 16 + tri
    elif strat_mode == "clone_x_tri":
        st = data["clone_id"][m] * 16 + tri
    else:
        raise ValueError(strat_mode)

    i1, i2 = OFF_IDX_30[pair[0]], OFF_IDX_30[pair[1]]
    t0, t1 = wp.build_stratified_2sample_tables(arr, y, st, i1, i2)
    res = wp.score_and_fisher_2sample(t0, t1)
    p1 = wp.project_subspace_test(res["U"], res["I"], b_template[:, None])
    subs = wp.build_named_subspaces()
    r_rco = wp.project_subspace_test(res["U"], res["I"], subs["V4_rc_odd_3df"])
    r_rce = wp.project_subspace_test(res["U"], res["I"], subs["V4_rc_even_6df"])
    r_rco_cond = wp.conditional_subspace_test(res["U"], res["I"], subs["V4_rc_odd_3df"])
    r_rce_cond = wp.conditional_subspace_test(res["U"], res["I"], subs["V4_rc_even_6df"])
    th = res["theta_hat"]
    cos_v = float(np.dot(th, b_template) / max(np.linalg.norm(th), 1e-12))

    # Compare 9-df whole-window FWER (alpha=0.05/378) vs 1-df frozen single-pair (alpha=0.05 1-sided) & 21-pair FWER!
    thr_9_378 = float(chi2.ppf(1.0 - 0.05 / 378.0, df=9))
    thr_1_21 = float(chi2.ppf(1.0 - 0.05 / 21.0, df=1))
    return {
        "n_a": n_a,
        "n_b": n_b,
        "strat": strat_mode,
        "pair": list(pair),
        "T9": round(res["T9_score"], 2),
        "p_9df": float(f"{res['p_T9']:.3e}"),
        "passes_9df_378fwer": bool(res["T9_score"] >= thr_9_378),
        "Z_1df_frozen": round(p1["Z"], 3),
        "T_1df_frozen": round(p1["T"], 2),
        "p_1df_1sided_pos": float(f"{p1['p_one_sided_pos']:.3e}"),
        "p_1df_2sided": float(f"{p1['p']:.3e}"),
        "passes_1df_21fwer": bool(p1["T"] >= thr_1_21 and p1["Z"] > 0),
        "gamma_1df": round(p1["gamma"], 4),
        "se_1df": round(p1["se"], 4),
        "cos_with_pcawg_dev": round(cos_v, 4),
        "T_rc_even_6df": round(r_rce["T"], 2),
        "T_rc_odd_3df": round(r_rco["T"], 2),
        "T_cond_rc_odd_given_even": round(r_rco_cond["T"], 2),
        "p_cond_rc_odd_given_even": float(f"{r_rco_cond['p']:.3e}"),
        "T_cond_rc_even_given_odd": round(r_rce_cond["T"], 2),
        "p_cond_rc_even_given_odd": float(f"{r_rce_cond['p']:.3e}"),
        "theta_4x4": np.round(res["theta_4x4"], 4).tolist(),
    }


def eval_ko_vs_wt_interaction(
    data: dict,
    m_wt_a: np.ndarray,
    m_wt_b: np.ndarray,
    m_ko_a: np.ndarray,
    m_ko_b: np.ndarray,
    b_template: np.ndarray,
    pair: Tuple[int, int] = (2, 3),
) -> dict:
    """Exact 2x2x4x4 factorial dd test comparing (KO: B vs A) minus (WT: B vs A)
    on the frozen 1-df PCAWG DEV template! Tests directly whether KO abolishes the (+2,+3) effect!
    """
    # Build combined arrays: cond=0 (WT), cond=1 (KO); grp=0 (A), grp=1 (B)
    idx_list = [np.flatnonzero(x) for x in (m_wt_a, m_wt_b, m_ko_a, m_ko_b)]
    if any(len(x) < 10 for x in idx_list):
        return {"counts": [len(x) for x in idx_list], "too_small": True}
    all_idx = np.concatenate(idx_list)
    cond = np.concatenate([
        np.zeros(len(idx_list[0]) + len(idx_list[1]), dtype=np.int8),
        np.ones(len(idx_list[2]) + len(idx_list[3]), dtype=np.int8),
    ])
    grp = np.concatenate([
        np.zeros(len(idx_list[0]), dtype=np.int8),
        np.ones(len(idx_list[1]), dtype=np.int8),
        np.zeros(len(idx_list[2]), dtype=np.int8),
        np.ones(len(idx_list[3]), dtype=np.int8),
    ])
    st = data["cline_id"][all_idx] * 16 + data["tri"][all_idx]
    i1, i2 = OFF_IDX_30[pair[0]], OFF_IDX_30[pair[1]]
    t00, t01, t10, t11 = wp.build_stratified_factorial_tables(data["arr30"][all_idx], cond, grp, st, i1, i2)
    res = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
    p1 = wp.project_subspace_test(res["U"], res["I"], b_template[:, None])
    return {
        "counts_wtA_wtB_koA_koB": [len(x) for x in idx_list],
        "T9_dd": round(res["T9_score"], 2),
        "p_9df_dd": float(f"{res['p_T9']:.3e}"),
        "Z_1df_ko_minus_wt": round(p1["Z"], 3),
        "gamma_1df_ko_minus_wt": round(p1["gamma"], 4),
        "se_1df_dd": round(p1["se"], 4),
        "ci95_gamma_dd": [round(float(p1["gamma"] - 1.96 * p1["se"]), 4), round(float(p1["gamma"] + 1.96 * p1["se"]), 4)],
        "p_1df_2sided_dd": float(f"{p1['p']:.3e}"),
        "p_1df_1sided_drop": float(f"{norm.cdf(p1['Z']):.3e}"),
    }


def clone_cluster_bootstrap(
    data: dict,
    mask_a: np.ndarray,
    mask_b: np.ndarray,
    b_template: np.ndarray,
    pair: Tuple[int, int] = (2, 3),
    n_boot: int = 1000,
    mode: str = "within_clone",
) -> dict:
    """Resample independent daughter clones with replacement to compute clone-cluster robust SE & Z.
    - mode == 'within_clone': exact clone_x_tri stratification via precomputed per-clone (U_k, I_k),
      eliminating cross-cell-line Simpson's-paradox dilution (e.g. BC-1 vs MDA-MB-453).
    - mode == 'cross_arm': for cross-genotype contrasts (disjoint clones per arm), resamples clones
      independently within each (cell_line, arm) cell and stratifies by cline_x_tri.
    """
    m = mask_a | mask_b
    clones = data["clone_id"][m]
    clines_m = data["cline_id"][m]
    uniq_c, inv_c = np.unique(clones, return_inverse=True)
    n_clones = len(uniq_c)
    arr = data["arr30"][m]
    y = mask_b[m].astype(np.int64)
    tri = data["tri"][m].astype(np.int64)
    cell = arr[:, OFF_IDX_30[pair[0]]].astype(np.int64) * 4 + arr[:, OFF_IDX_30[pair[1]]].astype(np.int64)

    flat = ((inv_c * 16 + tri) * 2 + y) * 16 + cell
    c_tensor = np.bincount(flat, minlength=n_clones * 512).reshape(n_clones, 16, 2, 16)
    rng = np.random.default_rng(2026120477)
    gammas = np.empty(n_boot, dtype=np.float64)

    if mode == "within_clone":
        U_k = np.zeros((n_clones, 9), dtype=np.float64)
        I_k = np.zeros((n_clones, 9, 9), dtype=np.float64)
        for k in range(n_clones):
            rb = wp.score_and_fisher_2sample(
                [c_tensor[k, s, 0].reshape(4, 4) for s in range(16)],
                [c_tensor[k, s, 1].reshape(4, 4) for s in range(16)],
            )
            U_k[k] = rb["U"]
            I_k[k] = rb["I"]
        for b in range(n_boot):
            w = rng.multinomial(n_clones, np.full(n_clones, 1.0 / n_clones))
            Ub = w @ U_k
            Ib = np.tensordot(w, I_k, axes=([0], [0]))
            gammas[b] = wp.project_subspace_test(Ub, Ib, b_template[:, None])["gamma"]
    elif mode == "cross_arm":
        uniq_cl = np.unique(clines_m)
        cl_map = {c: i for i, c in enumerate(uniq_cl)}
        C = len(uniq_cl)
        cl_idx = np.array([cl_map[c] for c in clines_m], dtype=np.int64)
        clone_cl = np.zeros(n_clones, dtype=np.int64)
        clone_arm = np.zeros(n_clones, dtype=np.int64)
        for k in range(n_clones):
            mk = inv_c == k
            clone_cl[k] = cl_idx[mk][0]
            clone_arm[k] = 1 if np.any(y[mk] == 1) else 0
        groups = {}
        for ci in range(C):
            groups[(ci, 0)] = np.flatnonzero((clone_cl == ci) & (clone_arm == 0))
            groups[(ci, 1)] = np.flatnonzero((clone_cl == ci) & (clone_arm == 1))
        for b in range(n_boot):
            t0, t1 = [], []
            for ci in range(C):
                g0, g1 = groups[(ci, 0)], groups[(ci, 1)]
                if len(g0) == 0 or len(g1) == 0:
                    continue
                w0 = rng.multinomial(len(g0), np.full(len(g0), 1.0 / len(g0)))
                w1 = rng.multinomial(len(g1), np.full(len(g1), 1.0 / len(g1)))
                agg0 = np.tensordot(w0, c_tensor[g0], axes=([0], [0]))
                agg1 = np.tensordot(w1, c_tensor[g1], axes=([0], [0]))
                for s in range(16):
                    t0.append(agg0[s, 0].reshape(4, 4))
                    t1.append(agg1[s, 1].reshape(4, 4))
            rb = wp.score_and_fisher_2sample(t0, t1)
            gammas[b] = wp.project_subspace_test(rb["U"], rb["I"], b_template[:, None])["gamma"]
    else:
        raise ValueError(mode)

    sd = float(np.std(gammas, ddof=1))
    mn = float(np.mean(gammas))
    return {
        "mode": mode,
        "n_clones": n_clones,
        "mean_gamma": round(mn, 4),
        "sd_clone_cluster": round(sd, 4),
        "Z_clone_cluster": round(mn / max(sd, 1e-12), 2),
        "ci95": [round(float(np.percentile(gammas, 2.5)), 4), round(float(np.percentile(gammas, 97.5)), 4)],
    }


def main() -> None:
    t0 = time.time()
    guard_path(TEMPLATE_JSON)
    verify_sha256(TABLE_S1_XLSX, EXPECTED_S1_SHA)
    verify_sha256(TABLE_S8_TXT, EXPECTED_S8_SHA)
    tmpl = json.loads(TEMPLATE_JSON.read_text())["templates"]
    b_23 = np.array(tmpl["(+2,+3)"]["unit_theta_fg_v4"], dtype=np.float64)
    b_23_dd = np.array(tmpl["(+2,+3)"]["unit_theta_dd_v4"], dtype=np.float64)
    b_34 = np.array(tmpl["(+3,+4)"]["unit_theta_fg_v4"], dtype=np.float64)
    print(f"[Template] Loaded frozen PCAWG DEV (+2,+3) template (cos fg vs dd = {float(b_23 @ b_23_dd):.4f})", flush=True)

    clone_meta = parse_table_s1(TABLE_S1_XLSX)
    data = load_petljak_snvs_with_hg19(clone_meta)

    # Convenience masks: TCN (C-mut with b(-1) == T(3)); VCN (C-mut with b(-1) != T(3))
    is_c_mut = data["mut"] < 3
    is_tcn = is_c_mut & (data["arr30"][:, 14] == 3)
    is_vcn = is_c_mut & (data["arr30"][:, 14] != 3)
    is_ct = data["mut"] == 0
    is_cg = data["mut"] == 1
    is_ca = data["mut"] == 2
    is_tca = is_tcn & (data["arr30"][:, 15] == 0)
    is_ytca = is_tca & ((data["arr30"][:, OFF_IDX_30[-2]] == 1) | (data["arr30"][:, OFF_IDX_30[-2]] == 3))
    is_rtca = is_tca & ((data["arr30"][:, OFF_IDX_30[-2]] == 0) | (data["arr30"][:, OFF_IDX_30[-2]] == 2))

    # 1. Complete TCN mutation spectrum by genotype (and cell line)
    exps_order = ["WT", "A3B_KO", "SMUG_KO", "UNG-GFP", "UNG2_KO", "REV1_KO", "A3A_KO", "A3A_A3B_KO"]
    spectrum_by_exp = {}
    for ex in exps_order:
        me = (data["exp"] == ex) & is_tcn
        n_ct = int(np.sum(me & is_ct))
        n_cg = int(np.sum(me & is_cg))
        n_ca = int(np.sum(me & is_ca))
        tot = n_ct + n_cg + n_ca
        clines = sorted(set(data["cline"][me].tolist()))
        spectrum_by_exp[ex] = {
            "cell_lines": clines,
            "n_tcn_total": tot,
            "n_CT": n_ct,
            "n_CG": n_cg,
            "n_CA": n_ca,
            "frac_CG": round(n_cg / max(tot, 1), 4),
            "frac_CA": round(n_ca / max(tot, 1), 4),
            "frac_CT": round(n_ct / max(tot, 1), 4),
        }

    # 2. Test B1 — WT Positive Control & 3-Way Causal Triangle Replication
    m_wt = (data["exp"] == "WT") & is_tcn
    m_a3b = (data["exp"] == "A3B_KO") & is_tcn
    m_smug = (data["exp"] == "SMUG_KO") & is_tcn
    m_rev1_intact = np.isin(data["exp"], ["WT", "A3B_KO", "SMUG_KO"]) & is_tcn

    test_b1 = {
        "WT_CG_vs_CT_cline_tri": eval_contrast(data, m_wt & is_ct, m_wt & is_cg, "cline_x_tri", b_23),
        "WT_CG_vs_CT_clone_tri": eval_contrast(data, m_wt & is_ct, m_wt & is_cg, "clone_x_tri", b_23),
        "WT_CG_vs_CT_repeat_masked_only": eval_contrast(data, m_wt & is_ct & data["upper"], m_wt & is_cg & data["upper"], "cline_x_tri", b_23),
        "WT_CG_vs_CA_cline_tri": eval_contrast(data, m_wt & is_ca, m_wt & is_cg, "cline_x_tri", b_23),
        "WT_CA_vs_CT_cline_tri": eval_contrast(data, m_wt & is_ct, m_wt & is_ca, "cline_x_tri", b_23),
        "WT_clone_bootstrap_CG_vs_CT": clone_cluster_bootstrap(data, m_wt & is_ct, m_wt & is_cg, b_23),
        "REV1_intact_pooled_CG_vs_CT": eval_contrast(data, m_rev1_intact & is_ct, m_rev1_intact & is_cg, "clone_x_tri", b_23),
        "REV1_intact_pooled_CG_vs_CA": eval_contrast(data, m_rev1_intact & is_ca, m_rev1_intact & is_cg, "clone_x_tri", b_23),
        "REV1_intact_pooled_CA_vs_CT": eval_contrast(data, m_rev1_intact & is_ct, m_rev1_intact & is_ca, "clone_x_tri", b_23),
        "REV1_intact_repeat_masked_CG_vs_CT": eval_contrast(data, m_rev1_intact & is_ct & data["upper"], m_rev1_intact & is_cg & data["upper"], "clone_x_tri", b_23),
        "REV1_intact_clone_bootstrap_CG_vs_CT": clone_cluster_bootstrap(data, m_rev1_intact & is_ct, m_rev1_intact & is_cg, b_23),
        "REV1_intact_clone_bootstrap_CG_vs_CA": clone_cluster_bootstrap(data, m_rev1_intact & is_ca, m_rev1_intact & is_cg, b_23),
        "REV1_intact_clone_bootstrap_CA_vs_CT": clone_cluster_bootstrap(data, m_rev1_intact & is_ct, m_rev1_intact & is_ca, b_23),
        "REV1_intact_repeat_masked_clone_bootstrap": clone_cluster_bootstrap(data, m_rev1_intact & is_ct & data["upper"], m_rev1_intact & is_cg & data["upper"], b_23),
    }

    # Per-cell-line replication inside REV1-intact (WT + A3B_KO + SMUG_KO)
    per_cell_line = {}
    for cl in ["BC-1", "BT-474", "HT-1376", "JSC-1", "MDA-MB-453"]:
        m_cl = m_rev1_intact & (data["cline"] == cl)
        per_cell_line[cl] = eval_contrast(data, m_cl & is_ct, m_cl & is_cg, "clone_x_tri", b_23)

    # 3. Test B2 — Pure Endogenous A3A (A3B_KO) Proof + Negative Controls (A3A_KO, A3A_A3B_KO, non-TCN VCN)
    m_a3a = (data["exp"] == "A3A_KO") & is_tcn
    m_dko = (data["exp"] == "A3A_A3B_KO") & is_tcn
    m_vcn_intact = np.isin(data["exp"], ["WT", "A3B_KO"]) & is_vcn
    test_b2 = {
        "A3B_KO_pure_A3A_CG_vs_CT": eval_contrast(data, m_a3b & is_ct, m_a3b & is_cg, "clone_x_tri", b_23),
        "A3B_KO_pure_A3A_CG_vs_CA": eval_contrast(data, m_a3b & is_ca, m_a3b & is_cg, "clone_x_tri", b_23),
        "A3B_KO_pure_A3A_CA_vs_CT": eval_contrast(data, m_a3b & is_ct, m_a3b & is_ca, "clone_x_tri", b_23),
        "REV1_intact_YTCA_CG_vs_CT": eval_contrast(data, m_rev1_intact & is_ytca & is_ct, m_rev1_intact & is_ytca & is_cg, "clone_x_tri", b_23),
        "REV1_intact_RTCA_CG_vs_CT": eval_contrast(data, m_rev1_intact & is_rtca & is_ct, m_rev1_intact & is_rtca & is_cg, "clone_x_tri", b_23),
        "A3A_KO_CG_vs_CT": eval_contrast(data, m_a3a & is_ct, m_a3a & is_cg, "clone_x_tri", b_23),
        "A3A_A3B_DKO_CG_vs_CT": eval_contrast(data, m_dko & is_ct, m_dko & is_cg, "clone_x_tri", b_23),
        "NEG_CTRL_nonTCN_VCN_CG_vs_CT": eval_contrast(data, m_vcn_intact & is_ct, m_vcn_intact & is_cg, "clone_x_tri", b_23),
    }

    # 4. Test B3 — DECISIVE CAUSAL KNOCKOUTS: REV1_KO, UNG2_KO, SMUG_KO, UNG-GFP
    # Strictly matched to exact isogenic parental cell lines!
    # REV1_KO and UNG2_KO are in BT-474 & MDA-MB-453; SMUG_KO is in BT-474; UNG-GFP is in BC-1!
    iso_bm = np.isin(data["cline"], ["BT-474", "MDA-MB-453"]) & is_tcn
    iso_bt = (data["cline"] == "BT-474") & is_tcn
    iso_bc = (data["cline"] == "BC-1") & is_tcn

    m_wt_bm = iso_bm & (data["exp"] == "WT")
    m_wt_a3b_bm = iso_bm & np.isin(data["exp"], ["WT", "A3B_KO"])
    m_rev1 = iso_bm & (data["exp"] == "REV1_KO")
    m_ung2 = iso_bm & (data["exp"] == "UNG2_KO")
    m_wt_bt = iso_bt & (data["exp"] == "WT")
    m_ung2_bt = iso_bt & (data["exp"] == "UNG2_KO")
    m_smug_bt = iso_bt & (data["exp"] == "SMUG_KO")
    m_wt_bc = iso_bc & (data["exp"] == "WT")
    m_unggfp_bc = iso_bc & (data["exp"] == "UNG-GFP")

    test_b3 = {
        # B3a: REV1_KO (BT-474 + MDA-MB-453, plus per-cell-line breakdown & clone-cluster bootstrap!)
        "REV1_KO_CG_vs_CT": eval_contrast(data, m_rev1 & is_ct, m_rev1 & is_cg, "cline_x_tri", b_23),
        "REV1_KO_CG_vs_CT_clone_tri": eval_contrast(data, m_rev1 & is_ct, m_rev1 & is_cg, "clone_x_tri", b_23),
        "REV1_KO_CG_vs_CT_clone_bootstrap": clone_cluster_bootstrap(data, m_rev1 & is_ct, m_rev1 & is_cg, b_23, mode="within_clone"),
        "REV1_KO_BT474_CG_vs_CT": eval_contrast(data, iso_bt & (data["exp"] == "REV1_KO") & is_ct, iso_bt & (data["exp"] == "REV1_KO") & is_cg, "clone_x_tri", b_23),
        "REV1_KO_MDAMB453_CG_vs_CT": eval_contrast(data, (data["cline"] == "MDA-MB-453") & is_tcn & (data["exp"] == "REV1_KO") & is_ct, (data["cline"] == "MDA-MB-453") & is_tcn & (data["exp"] == "REV1_KO") & is_cg, "clone_x_tri", b_23),
        "isogenic_WT_bm_CG_vs_CT": eval_contrast(data, m_wt_bm & is_ct, m_wt_bm & is_cg, "cline_x_tri", b_23),
        "REV1_KO_vs_isogenic_WT_CG_vs_CT_dd": eval_ko_vs_wt_interaction(data, m_wt_bm & is_ct, m_wt_bm & is_cg, m_rev1 & is_ct, m_rev1 & is_cg, b_23),
        "REV1_KO_vs_isogenic_WTplusA3B_CG_vs_CT_dd": eval_ko_vs_wt_interaction(data, m_wt_a3b_bm & is_ct, m_wt_a3b_bm & is_cg, m_rev1 & is_ct, m_rev1 & is_cg, b_23),
        "REV1_KO_totalTCN_vs_WT_CT_only": eval_contrast(data, m_wt_bm & is_ct, m_rev1, "cline_x_tri", b_23),
        "REV1_KO_totalTCN_vs_WT_pooled": eval_contrast(data, m_wt_bm, m_rev1, "cline_x_tri", b_23),
        "REV1_KO_CA_vs_WT_CA": eval_contrast(data, m_wt_bm & is_ca, m_rev1 & is_ca, "cline_x_tri", b_23),

        # B3b: UNG2_KO Zero-SBS13 Routing Dilution Proof (BT-474 + MDA-MB-453, per cell line, + cross-arm clone bootstrap!)
        "UNG2_KO_totalTCN_vs_isogenic_WT_CT_only": eval_contrast(data, m_wt_bm & is_ct, m_ung2, "cline_x_tri", b_23),
        "UNG2_KO_totalTCN_vs_isogenic_WT_pooled": eval_contrast(data, m_wt_bm, m_ung2, "cline_x_tri", b_23),
        "UNG2_KO_totalTCN_vs_isogenic_WTplusA3B_CT_only": eval_contrast(data, m_wt_a3b_bm & is_ct, m_ung2, "cline_x_tri", b_23),
        "UNG2_KO_totalTCN_vs_isogenic_WTplusA3B_pooled": eval_contrast(data, m_wt_a3b_bm, m_ung2, "cline_x_tri", b_23),
        "BT474_UNG2_KO_totalTCN_vs_WT_CT_only": eval_contrast(data, m_wt_bt & is_ct, m_ung2_bt, "tri", b_23),
        "BT474_UNG2_KO_totalTCN_vs_WT_pooled": eval_contrast(data, m_wt_bt, m_ung2_bt, "tri", b_23),
        "BT474_UNG2_KO_totalTCN_vs_WTplusA3B_CT_only": eval_contrast(data, iso_bt & np.isin(data["exp"], ["WT", "A3B_KO"]) & is_ct, m_ung2_bt, "tri", b_23),
        "MDAMB453_UNG2_KO_totalTCN_vs_WT_CT_only": eval_contrast(data, (data["cline"] == "MDA-MB-453") & is_tcn & (data["exp"] == "WT") & is_ct, (data["cline"] == "MDA-MB-453") & is_tcn & (data["exp"] == "UNG2_KO"), "tri", b_23),
        "MDAMB453_UNG2_KO_totalTCN_vs_WTplusA3B_CT_only": eval_contrast(data, (data["cline"] == "MDA-MB-453") & is_tcn & np.isin(data["exp"], ["WT", "A3B_KO"]) & is_ct, (data["cline"] == "MDA-MB-453") & is_tcn & (data["exp"] == "UNG2_KO"), "tri", b_23),
        "BT474_UNG2_KO_totalTCN_vs_SMUG_KO_CT_only": eval_contrast(data, m_smug_bt & is_ct, m_ung2_bt, "tri", b_23),
        "BT474_UNG2_KO_totalTCN_vs_SMUG_KO_pooled": eval_contrast(data, m_smug_bt, m_ung2_bt, "tri", b_23),
        "UNG2_KO_vs_WTplusA3B_CT_clone_bootstrap": clone_cluster_bootstrap(data, m_wt_a3b_bm & is_ct, m_ung2, b_23, mode="cross_arm"),
        "UNG2_KO_vs_WTplusA3B_pooled_clone_bootstrap": clone_cluster_bootstrap(data, m_wt_a3b_bm, m_ung2, b_23, mode="cross_arm"),
        "UNG2_KO_vs_WT_CT_clone_bootstrap": clone_cluster_bootstrap(data, m_wt_bm & is_ct, m_ung2, b_23, mode="cross_arm"),
        "BT474_UNG2_KO_vs_SMUG_KO_CT_clone_bootstrap": clone_cluster_bootstrap(data, m_smug_bt & is_ct, m_ung2_bt, b_23, mode="cross_arm"),

        # B3c: SMUG_KO Specificity Control (BT-474 — SMUG1 deletion should NOT abolish (+2,+3)!)
        "SMUG_KO_BT474_CG_vs_CT": eval_contrast(data, m_smug_bt & is_ct, m_smug_bt & is_cg, "clone_x_tri", b_23),
        "SMUG_KO_BT474_CG_vs_CA": eval_contrast(data, m_smug_bt & is_ca, m_smug_bt & is_cg, "clone_x_tri", b_23),

        # B3d: UNG-GFP Overexpression (BC-1) + clone bootstraps & pooled control
        "UNG_GFP_BC1_CG_vs_CT": eval_contrast(data, m_unggfp_bc & is_ct, m_unggfp_bc & is_cg, "clone_x_tri", b_23),
        "UNG_GFP_BC1_CG_vs_CA": eval_contrast(data, m_unggfp_bc & is_ca, m_unggfp_bc & is_cg, "clone_x_tri", b_23),
        "BC1_WT_CG_vs_CT": eval_contrast(data, m_wt_bc & is_ct, m_wt_bc & is_cg, "clone_x_tri", b_23),
        "UNG_GFP_vs_WT_BC1_CT_only": eval_contrast(data, m_wt_bc & is_ct, m_unggfp_bc & is_ct, "tri", b_23),
        "UNG_GFP_vs_WT_BC1_pooled": eval_contrast(data, m_wt_bc, m_unggfp_bc, "tri", b_23),
        "UNG_GFP_BC1_CG_vs_CT_clone_bootstrap": clone_cluster_bootstrap(data, m_unggfp_bc & is_ct, m_unggfp_bc & is_cg, b_23, mode="within_clone"),
        "UNG_GFP_BC1_CG_vs_CA_clone_bootstrap": clone_cluster_bootstrap(data, m_unggfp_bc & is_ca, m_unggfp_bc & is_cg, b_23, mode="within_clone"),
        "UNG_GFP_vs_WT_BC1_CT_clone_bootstrap": clone_cluster_bootstrap(data, m_wt_bc & is_ct, m_unggfp_bc & is_ct, b_23, mode="cross_arm"),
        "UNG_GFP_vs_WT_BC1_pooled_clone_bootstrap": clone_cluster_bootstrap(data, m_wt_bc, m_unggfp_bc, b_23, mode="cross_arm"),
    }

    # 5. Multi-pair +2..+8 frozen PCAWG DEV transfer replication across all 6 frozen templates!
    multipair_petljak = {}
    for pkey, pobj in tmpl.items():
        pair = tuple(pobj["pair"])
        bv = np.array(pobj["unit_theta_fg_v4"], dtype=np.float64)
        multipair_petljak[pkey] = {
            "WT_CG_vs_CT": eval_contrast(data, m_wt & is_ct, m_wt & is_cg, "cline_x_tri", bv, pair=pair),
            "REV1_intact_CG_vs_CT": eval_contrast(data, m_rev1_intact & is_ct, m_rev1_intact & is_cg, "clone_x_tri", bv, pair=pair),
            "REV1_intact_clone_bootstrap": clone_cluster_bootstrap(data, m_rev1_intact & is_ct, m_rev1_intact & is_cg, bv, pair=pair, mode="within_clone"),
        }

    out = {
        "zero_peeking_source": str(TEMPLATE_JSON),
        "cohort_totals": {
            "n_unique_clones_loaded": int(len(np.unique(data["clone_id"]))),
            "n_snvs_hg19_matched": int(len(data["mut"])),
        },
        "runtime_sec": round(time.time() - t0, 2),
        "spectrum_by_genotype_TCN": spectrum_by_exp,
        "test_b1_wt_and_rev1_intact": test_b1,
        "per_cell_line_rev1_intact": per_cell_line,
        "test_b2_a3a_a3b_and_neg_controls": test_b2,
        "test_b3_causal_knockouts_REV1_UNG2_SMUG_UNGGFP": test_b3,
        "multipair_frozen_transfer_plus2_7": multipair_petljak,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    print("\n================ PETLJAK 2022 CAUSAL KO RESULTS (ZERO-PEEKING FROZEN PCAWG DEV TEMPLATE) ================")
    print("\n1. TCN Spectrum by Genotype (de novo, non-red daughter clones):")
    for ex, sp in spectrum_by_exp.items():
        print(f"  {ex:12s} | tot={sp['n_tcn_total']:6d} | C>T={sp['n_CT']:6d} ({100*sp['frac_CT']:4.1f}%) | C>G={sp['n_CG']:5d} ({100*sp['frac_CG']:4.1f}%) | C>A={sp['n_CA']:4d} ({100*sp['frac_CA']:4.1f}%) | lines={sp['cell_lines']}")

    def pr(lbl, d):
        if d.get("too_small"):
            print(f"  {lbl:44s} | TOO SMALL (nA={d['n_a']}, nB={d['n_b']})")
            return
        print(f"  {lbl:44s} | nA={d['n_a']:5d} nB={d['n_b']:5d} | T9={d['T9']:6.2f} (9df@378={str(d['passes_9df_378fwer']):5s}) | Z1={d['Z_1df_frozen']:+6.2f} (p1s={d['p_1df_1sided_pos']:.2e}) | gamma={d['gamma_1df']:+.3f}±{d['se_1df']:.3f} | cos={d['cos_with_pcawg_dev']:+.3f}")

    print("\n2. Test B1 — WT & REV1-Intact 3-Way Causal Triangle Replication (+2,+3):")
    for k in ("WT_CG_vs_CT_cline_tri", "WT_CG_vs_CT_clone_tri", "WT_CG_vs_CA_cline_tri", "WT_CA_vs_CT_cline_tri",
              "REV1_intact_pooled_CG_vs_CT", "REV1_intact_pooled_CG_vs_CA", "REV1_intact_pooled_CA_vs_CT"):
        pr(k, test_b1[k])
    print("  Clone-cluster bootstrap:", test_b1["WT_clone_bootstrap_CG_vs_CT"], "| REV1-intact CG vs CT:", test_b1["REV1_intact_clone_bootstrap_CG_vs_CT"], "| CG vs CA:", test_b1["REV1_intact_clone_bootstrap_CG_vs_CA"])

    print("\n3. Per-Cell-Line Replication (REV1-intact C>G vs C>T):")
    for cl, d in per_cell_line.items():
        pr(cl, d)

    print("\n4. Test B2 — Pure Endogenous A3A (A3B_KO) & Negative Controls:")
    for k, d in test_b2.items():
        pr(k, d)

    print("\n5. Test B3 — DECISIVE CAUSAL KNOCKOUTS (REV1_KO, UNG2_KO, SMUG_KO, UNG-GFP):")
    for k, d in test_b3.items():
        if "counts_wtA_wtB_koA_koB" in d or "counts" in d:
            print(f"  {k:44s} | dd_counts={d.get('counts_wtA_wtB_koA_koB', d.get('counts'))} | Z_ko-wt={d.get('Z_1df_ko_minus_wt')} | gamma_dd={d.get('gamma_1df_ko_minus_wt')}±{d.get('se_1df_dd')} | p_drop={d.get('p_1df_1sided_drop')}")
        elif "Z_clone_cluster" in d:
            print(f"  {k:44s} | BOOT({d['mode']}, K={d['n_clones']}) | mean_g={d['mean_gamma']:+.4f}±{d['sd_clone_cluster']:.4f} | Z_clone={d['Z_clone_cluster']:+5.2f} | CI95={d['ci95']}")
        else:
            pr(k, d)

    print("\n6. Multi-Pair +2..+7 Frozen PCAWG DEV Transfer in Petljak REV1-intact:")
    for pk, pv in multipair_petljak.items():
        pr(f"REV1_intact {pk}", pv["REV1_intact_CG_vs_CT"])
    print(f"\n[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""v01_killgate_a0_sbs5_and_chr22.py — 2-Hour Kill Gate A-0 on Mystery A:
  Part 1: Cached PCAWG DEV SBS5 (strictly split == "discovery" ONLY!)
    - Re-extracts SBS5 SNVs from PCAWG DEV MAF strictly split into the 6 pyrimidine
      mutation classes (C>T, C>A, C>G, T>C, T>A, T>G), non-CpG only, 16-trinucleotide
      stratified, and locally matched (+-500 bp, repeat-masked uppercase hg19, exact
      same trinucleotide + 50-bp GC% bin +-2% + non-CpG).
    - Compares against legacy pooled discovery/SBS5_C.tsv.gz (which pooled C>A/C>G/C>T + CpG).
    - Runs control-vs-control real-genome null calibration check.
    - Kill Gate A-0 verdict: Does 6-class + 16-tri-stratified non-CpG GC-matched SBS5
      survive FWER < 0.01 & retain >= 50% of pooled KL_2, or does it collapse as a pooling artifact?

  Part 2: Local 1000G 30x Germline DEV chr22 (chr22_a3_bench.tsv.gz ONLY; chr18/chr20 SEALED!)
    - Strand-folds all 6 pyrimidine mutation classes (C>T, C>A, C>G, T>C, T>A, T>G),
      strictly beyond Baymer 9-mer + CpG + local 50-bp/20-bp GC + full Order-1 (20 pos).
    - Projects the +-5..+-8 palindromic pairs ([-5,-3], [+3,+5], [-5,-4], [+4,+5],
      [-6,-5], [+5,+6], [-7,-6], [+6,+7], [-8,-7], [+7,+8], [-4,-3], [+3,+4])
      onto exact V_4 (diag 3df vs off 6df; RC_even 6df vs RC_odd 3df) and B-DNA
      biophysical tables (SantaLucia dG, Olson Roll/Twist/Slide/Flex).
    - Tests exact palindromic reverse-complementarity: theta_{(-j,-i)} vs RC(theta_{(+i,+j)})!

STRICT TWO-VAULT GUARD:
  - Rejects any path containing validation / nonpcawg / chr18 / chr20.
  - First-line MAF parser guard rejects every non-discovery aliquot.

Outputs: workspaces/03_weft_repair/results/v01_killgate_a0_sbs5_and_chr22.json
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
from scipy.special import expit, logit
from scipy.stats import chi2

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys as wp

PCAWG_DIR = Path("/home/oliver/code/WEFT/data/pcawg")
SPLIT_TSV = Path("/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv")
SBS5_LEGACY_DEV = PCAWG_DIR / "cohorts" / "discovery" / "SBS5_C.tsv.gz"
MAF_GZ = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PROB_CSV = PCAWG_DIR / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv"
HG19_FA_GZ = PCAWG_DIR / "hg19.fa.gz"
CHR22_BENCH = Path("/home/oliver/code/WEFT/data/germline/chr22_a3_bench.tsv.gz")

EXPECTED_SHA = {
    SPLIT_TSV: "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c",
    SBS5_LEGACY_DEV: "5b53d950523ace8ff5ce078ab38bd6895f8a00cfd9caa435fc94c6acb775dfde",
    CHR22_BENCH: "d8f8399d6a4e4d9f4c2e7c77594615d848200cd6ba3ad1cf270afd9840067ae9",
}
FORBIDDEN_TOKENS = ("validation", "nonpcawg", "chr18", "chr20")
OUT_JSON = SCRIPT_DIR.parent / "results" / "v01_killgate_a0_sbs5_and_chr22.json"

VALID_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
COMP_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")
LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
COMP_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)

OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}
OFFSETS_30 = list(range(-15, 0)) + list(range(1, 16))
OFF_IDX_30 = {o: i for i, o in enumerate(OFFSETS_30)}
CLASS_NAMES = ["C>T", "C>A", "C>G", "T>C", "T>A", "T>G"]

# Pre-registered scan window: all pairs in +-10 excluding (-1,+1) -> 189 pairs
PAIRS_PM10 = [(a, b) for idx_a, a in enumerate(OFFSETS_20) for b in OFFSETS_20[idx_a + 1 :] if not (a == -1 and b == 1)]


def guard_path(p: Path) -> None:
    s = str(p).lower()
    for tok in FORBIDDEN_TOKENS:
        if tok in s:
            raise RuntimeError(f"VAULT GUARD VIOLATION: '{tok}' in {p}")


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
    print("[OK] Verified locked DEV SHA256 hashes & vault guard.", flush=True)


def scan_pairs_kl2(arr: np.ndarray, grp: np.ndarray, tri: np.ndarray, off_idx: Dict[int, int], pairs: List[Tuple[int, int]]) -> dict:
    """Scan all pairs in `pairs` using exact 16-tri-stratified 2-sample IPF score + G^2_9.
    Computes exact KL_2 (nats/SNV = G^2 / (2 * n_eff)) and Bonferroni FWER @ 0.01 / 0.05.
    """
    n_pairs = len(pairs)
    thr_005 = float(chi2.ppf(1.0 - 0.05 / n_pairs, df=9))
    thr_001 = float(chi2.ppf(1.0 - 0.01 / n_pairs, df=9))
    g2_list = []
    rows = []
    n_fg = int(np.sum(grp == 1))
    n_bg = int(np.sum(grp == 0))
    # Exact harmonic effective sample size n_eff = n_fg * n_bg / (n_fg + n_bg) so KL_2 = T9 / (2 * n_eff)
    # is invariant to the bg:fg control ratio (e.g. 3:1 legacy vs 2:1 fresh)!
    n_eff = (float(n_fg) * float(n_bg)) / max(float(n_fg + n_bg), 1.0)
    for o1, o2 in pairs:
        t0, t1 = wp.build_stratified_2sample_tables(arr, grp, tri, off_idx[o1], off_idx[o2])
        res = wp.score_and_fisher_2sample(t0, t1)
        t9 = res["T9_score"]
        g2_list.append(t9)
        rows.append({
            "pair": [o1, o2],
            "T9_score": round(t9, 2),
            "p_bonf": float(f"{min(1.0, res['p_T9'] * n_pairs):.3e}"),
            "kl2_mnats": round(1000.0 * t9 / max(2.0 * n_fg, 1.0), 4),
            "kl2_mnats_per_neff": round(1000.0 * t9 / max(2.0 * n_eff, 1.0), 4),
        })
    g2_arr = np.array(g2_list, dtype=np.float64)
    lam = float(np.median(g2_arr) / chi2.ppf(0.5, df=9))
    n_fwer_005 = int(np.sum(g2_arr >= thr_005))
    n_fwer_001 = int(np.sum(g2_arr >= thr_001))
    mean_kl2_mnats = float(np.mean(g2_arr) * 1000.0 / max(2.0 * n_fg, 1.0))
    max_kl2_mnats = float(np.max(g2_arr) * 1000.0 / max(2.0 * n_fg, 1.0))
    mean_kl2_neff = float(np.mean(g2_arr) * 1000.0 / max(2.0 * n_eff, 1.0))
    max_kl2_neff = float(np.max(g2_arr) * 1000.0 / max(2.0 * n_eff, 1.0))
    rows.sort(key=lambda x: x["T9_score"], reverse=True)
    return {
        "n_fg": n_fg,
        "n_bg": n_bg,
        "n_eff_harmonic": round(n_eff, 1),
        "n_pairs": n_pairs,
        "lambda_9df": round(lam, 4),
        "max_T9": round(float(np.max(g2_arr)), 2),
        "n_fwer_005": n_fwer_005,
        "n_fwer_001": n_fwer_001,
        "mean_kl2_mnats_per_fg": round(mean_kl2_mnats, 4),
        "max_kl2_mnats_per_fg": round(max_kl2_mnats, 4),
        "mean_kl2_mnats_per_neff": round(mean_kl2_neff, 4),
        "max_kl2_mnats_per_neff": round(max_kl2_neff, 4),
        "top8": rows[:8],
    }


def part1_sbs5_killgate() -> dict:
    """Run Kill Gate A-0 on PCAWG DEV SBS5:
    (a) Legacy discovery/SBS5_C.tsv.gz (pooled C>T/C>A/C>G + CpG, and non-CpG subset)
    (b) Fresh 6-class-split non-CpG 50-bp GC-matched repeat-masked PCAWG DEV SBS5
    (c) Real-genome control-vs-control null calibration on matched controls
    """
    t0 = time.time()
    # (a) Legacy discovery/SBS5_C.tsv.gz
    guard_path(SBS5_LEGACY_DEV)
    seqs, grps = [], []
    with gzip.open(SBS5_LEGACY_DEV, "rt") as f:
        for line in f:
            seq, grp, _ = line.rstrip("\n").split("\t")
            seqs.append(seq.encode("ascii"))
            grps.append(1 if grp == "1" else 0)
    arr_leg = LUT_UPPER[np.frombuffer(b"".join(seqs), dtype=np.uint8).reshape(len(seqs), 30)]
    grp_leg = np.array(grps, dtype=np.int8)
    tri_leg = arr_leg[:, 14].astype(np.int32) * 4 + arr_leg[:, 15].astype(np.int32)

    print(f"[SBS5] Loaded legacy DEV SBS5_C: N_fg={int(grp_leg.sum()):,}, N_bg={int((grp_leg==0).sum()):,}", flush=True)
    legacy_pooled_all = scan_pairs_kl2(arr_leg, grp_leg, tri_leg, OFF_IDX_30, PAIRS_PM10)
    # Remove CpG (C followed by G -> b(+1) == 2)
    noncpg_leg = arr_leg[:, 15] != 2
    legacy_pooled_noncpg = scan_pairs_kl2(arr_leg[noncpg_leg], grp_leg[noncpg_leg], tri_leg[noncpg_leg], OFF_IDX_30, PAIRS_PM10)
    print(f"  Legacy pooled ALL:    max_T9={legacy_pooled_all['max_T9']}, n_fwer001={legacy_pooled_all['n_fwer_001']}, lam={legacy_pooled_all['lambda_9df']}, max_KL2={legacy_pooled_all['max_kl2_mnats_per_fg']} mnats", flush=True)
    print(f"  Legacy pooled nonCpG: max_T9={legacy_pooled_noncpg['max_T9']}, n_fwer001={legacy_pooled_noncpg['n_fwer_001']}, lam={legacy_pooled_noncpg['lambda_9df']}, max_KL2={legacy_pooled_noncpg['max_kl2_mnats_per_fg']} mnats", flush=True)

    # (b) Re-extract SBS5 from PCAWG DEV MAF strictly split into 6 classes (non-CpG for C-classes)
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

    prob_df = pd.read_csv(PROB_CSV)
    prob_df = prob_df[prob_df["Sample"].isin(valid_dev_specs)].reset_index(drop=True)
    p5 = prob_df["SBS5"].to_numpy(dtype=np.float32)
    keep = p5 >= 0.70
    sbs5_lookup = set()
    samps = prob_df["Sample"].to_numpy()
    mtypes = prob_df["Mutation Type"].to_numpy()
    msubs = prob_df["Mutation Subtype"].to_numpy()
    for idx in np.flatnonzero(keep):
        sbs5_lookup.add((samps[idx], mtypes[idx], msubs[idx]))

    # Stream MAF once with FIRST-LINE VAULT GUARD -> collect unique (chrom, pos0) per mutation class
    loci_by_class: Dict[str, Dict[str, set]] = {cn: defaultdict(set) for cn in CLASS_NAMES}
    proc = subprocess.Popen(["gzip", "-dc", str(MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vtype = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb, i_ctx = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"], col["ref_context"]
    i_oxog, i_remap, i_near, i_rmsk = col["i_OXOGFAIL"], col["i_REMAPFAIL"], col["i_snv_near_indel"], col["i_repeat_masker"]

    for line in proc.stdout:
        parts = line.split("\t")
        # FIRST-LINE VAULT GUARD: skip every non-discovery aliquot immediately!
        spec = aliquot_to_spec.get(parts[i_tsb])
        if spec is None:
            continue
        if parts[i_vtype] != "SNP":
            continue
        if parts[i_oxog] == "True" or parts[i_remap] == "True" or parts[i_near] == "True":
            continue
        if parts[i_rmsk] not in ("", "NA", "False", "None"):
            continue
        ch_raw = parts[i_chr]
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        if ch not in VALID_CHROMS:
            continue
        ref, alt = parts[i_ref], parts[i_alt]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        ctx = parts[i_ctx]
        if len(ctx) < 12:
            continue
        tri_raw = ctx[9:12].upper()
        if "N" in tri_raw:
            continue
        if ref in ("C", "T"):
            mtype = f"{ref}>{alt}"
            tri = tri_raw
        elif ref in ("G", "A"):
            mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            tri = tri_raw[::-1].translate(COMP_STR)
        else:
            continue
        if mtype not in loci_by_class:
            continue
        # Strictly non-CpG for C-classes!
        if mtype[0] == "C" and tri[2] == "G":
            continue
        if (spec, mtype, tri) not in sbs5_lookup:
            continue
        loci_by_class[mtype][ch].add(int(parts[i_pos]) - 1)
    proc.wait()

    raw_counts = {cn: sum(len(s) for s in loci_by_class[cn].values()) for cn in CLASS_NAMES}
    print(f"[SBS5] Streamed DEV MAF ({time.time()-t0:.1f}s) -> non-CpG unique loci by class: {raw_counts}", flush=True)

    # Stream hg19.fa.gz chromosome by chromosome (keeps RAM < 0.5 GB!) to extract fg & 2:1 local +-500bp
    # matched controls (same trinucleotide + same 50-bp GC bin +-2% + repeat-masked uppercase + non-CpG)!
    MAX_FG_PER_CLASS = 40_000
    N_CTRL = 2
    HALF_WIN = 500
    MIN_SEP = 32
    W = 10  # +-10 bp -> 20 flanking bases
    GC_HALF = 25  # 51-bp local GC window

    # Pre-subsample each class uniformly across chromosomes if > MAX_FG_PER_CLASS
    rng = np.random.default_rng(2026120455)
    selected_loci: Dict[str, Dict[str, np.ndarray]] = {cn: {} for cn in CLASS_NAMES}
    for cn in CLASS_NAMES:
        all_pts = [(ch, p) for ch in sorted(loci_by_class[cn].keys()) for p in sorted(loci_by_class[cn][ch])]
        if len(all_pts) > MAX_FG_PER_CLASS:
            idx = rng.choice(len(all_pts), size=MAX_FG_PER_CLASS, replace=False)
            idx.sort()
            all_pts = [all_pts[i] for i in idx]
        by_ch = defaultdict(list)
        for ch, p in all_pts:
            by_ch[ch].append(p)
        for ch, plist in by_ch.items():
            selected_loci[cn][ch] = np.array(plist, dtype=np.int64)

    fg_seqs: Dict[str, List[np.ndarray]] = {cn: [] for cn in CLASS_NAMES}
    bg_seqs: Dict[str, List[np.ndarray]] = {cn: [] for cn in CLASS_NAMES}

    # Stream hg19.fa.gz one chrom at a time
    proc_fa = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc_fa.stdout is not None
    cur_ch = None
    chunks: List[bytes] = []

    def process_chrom(ch_name: str, seq_bytes: bytes) -> None:
        if ch_name not in VALID_CHROMS:
            return
        arr = LUT_UPPER[np.frombuffer(seq_bytes, dtype=np.uint8)]
        L = len(arr)
        # Valid 51-bp uppercase window mask (guarantees both +-10 bp and 51-bp GC are repeat-masked uppercase!)
        ok = (arr < 4).astype(np.int32)
        cs_ok = np.empty(L + 1, dtype=np.int32); cs_ok[0] = 0; np.cumsum(ok, out=cs_ok[1:])
        valid51 = np.zeros(L, dtype=bool)
        valid51[GC_HALF : L - GC_HALF] = (cs_ok[2 * GC_HALF + 1 :] - cs_ok[: -(2 * GC_HALF + 1)]) == (2 * GC_HALF + 1)

        # Fast 51-bp GC count via prefix sum (integer 0..51; bin width 2 => +-2% GC matching!)
        is_gc = ((arr == 1) | (arr == 2)).astype(np.int32)
        cs_gc = np.empty(L + 1, dtype=np.int32); cs_gc[0] = 0; np.cumsum(is_gc, out=cs_gc[1:])
        gc51 = np.zeros(L, dtype=np.int16)
        gc51[GC_HALF : L - GC_HALF] = (cs_gc[2 * GC_HALF + 1 :] - cs_gc[: -(2 * GC_HALF + 1)]).astype(np.int16)

        offs_rel = np.array(OFFSETS_20, dtype=np.int64)
        cand_offsets = np.concatenate([np.arange(-HALF_WIN, -MIN_SEP + 1), np.arange(MIN_SEP, HALF_WIN + 1)])

        for cn in CLASS_NAMES:
            pts = selected_loci[cn].get(ch_name)
            if pts is None or len(pts) == 0:
                continue
            pyr_b = 1 if cn[0] == "C" else 3
            rc_b = 3 - pyr_b
            ch_fg = []
            ch_bg = []
            for p in pts:
                if p < HALF_WIN + GC_HALF or p >= L - HALF_WIN - GC_HALF:
                    continue
                if not valid51[p]:
                    continue
                b0 = int(arr[p])
                if b0 == pyr_b:
                    need_rc = False
                    l_b, r_b = int(arr[p - 1]), int(arr[p + 1])
                elif b0 == rc_b:
                    need_rc = True
                    l_b, r_b = int(3 - arr[p + 1]), int(3 - arr[p - 1])
                else:
                    continue
                # Enforce non-CpG strictly on reference sequence too!
                if pyr_b == 1 and r_b == 2:
                    continue
                gc_target = int(gc51[p])

                # Find local +-500bp candidates matching exact oriented trinucleotide AND |gc51 - gc_target| <= 1 (~+-2% GC!)
                cpos = p + cand_offsets
                cmask = valid51[cpos] & (np.abs(gc51[cpos] - gc_target) <= 1)
                cpos = cpos[cmask]
                if len(cpos) < N_CTRL:
                    continue
                cb0 = arr[cpos]
                # Forward match: arr[c]==pyr_b, arr[c-1]==l_b, arr[c+1]==r_b
                m_fwd = (cb0 == pyr_b) & (arr[cpos - 1] == l_b) & (arr[cpos + 1] == r_b)
                # RC match: arr[c]==rc_b, arr[c+1]==3-l_b, arr[c-1]==3-r_b
                m_rc = (cb0 == rc_b) & (arr[cpos + 1] == (3 - l_b)) & (arr[cpos - 1] == (3 - r_b))
                good_fwd = cpos[m_fwd]
                good_rc = cpos[m_rc]
                n_good = len(good_fwd) + len(good_rc)
                if n_good < N_CTRL:
                    continue
                pick = rng.choice(n_good, size=N_CTRL, replace=False)

                # Extract fg window
                w_fg = arr[p + offs_rel]
                if need_rc:
                    w_fg = COMP_LUT[w_fg[::-1]]
                ch_fg.append(w_fg)

                # Extract matched bg windows
                for idx_p in pick:
                    if idx_p < len(good_fwd):
                        cp = good_fwd[idx_p]
                        w_bg = arr[cp + offs_rel]
                    else:
                        cp = good_rc[idx_p - len(good_fwd)]
                        w_bg = COMP_LUT[arr[cp + offs_rel][::-1]]
                    ch_bg.append(w_bg)

            if ch_fg:
                fg_seqs[cn].append(np.vstack(ch_fg))
                bg_seqs[cn].append(np.vstack(ch_bg))

    for raw_line in proc_fa.stdout:
        if raw_line.startswith(b">"):
            if cur_ch is not None:
                process_chrom(cur_ch, b"".join(chunks))
            cur_ch = raw_line[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur_ch in VALID_CHROMS:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur_ch is not None:
        process_chrom(cur_ch, b"".join(chunks))
    proc_fa.wait()
    print(f"[SBS5] Finished hg19 streaming & 50-bp GC+tri matching ({time.time()-t0:.1f}s)", flush=True)

    class_scans = {}
    null_ctrl_scans = {}
    null_ctrl_unpaired_scans = {}
    for cn in CLASS_NAMES:
        fg_a = np.vstack(fg_seqs[cn])
        bg_a = np.vstack(bg_seqs[cn])
        arr_c = np.vstack([fg_a, bg_a])
        grp_c = np.concatenate([np.ones(len(fg_a), dtype=np.int8), np.zeros(len(bg_a), dtype=np.int8)])
        tri_c = arr_c[:, 9].astype(np.int32) * 4 + arr_c[:, 10].astype(np.int32)
        sc = scan_pairs_kl2(arr_c, grp_c, tri_c, OFF_IDX_20, PAIRS_PM10)
        class_scans[cn] = sc

        # Control-vs-control real-genome null check:
        # (1) Paired within +-500bp window (ctrl1 vs ctrl2 around same fg -> conservative lam ~ 0.8-0.9 from positive local correlation)
        bg_half1 = bg_a[0::2]
        bg_half2 = bg_a[1::2]
        arr_n = np.vstack([bg_half1, bg_half2])
        grp_n = np.concatenate([np.ones(len(bg_half1), dtype=np.int8), np.zeros(len(bg_half2), dtype=np.int8)])
        tri_n = arr_n[:, 9].astype(np.int32) * 4 + arr_n[:, 10].astype(np.int32)
        null_ctrl_scans[cn] = scan_pairs_kl2(arr_n, grp_n, tri_n, OFF_IDX_20, PAIRS_PM10)

        # (2) Unpaired disjoint loci (odd-indexed loci ctrl1 vs even-indexed loci ctrl2 -> independent loci, lam ~ 1.00!)
        u1 = bg_half1[0::2]
        u2 = bg_half2[1::2]
        arr_u = np.vstack([u1, u2])
        grp_u = np.concatenate([np.ones(len(u1), dtype=np.int8), np.zeros(len(u2), dtype=np.int8)])
        tri_u = arr_u[:, 9].astype(np.int32) * 4 + arr_u[:, 10].astype(np.int32)
        null_ctrl_unpaired_scans[cn] = scan_pairs_kl2(arr_u, grp_u, tri_u, OFF_IDX_20, PAIRS_PM10)
        print(f"  SBS5 {cn}: fg={sc['n_fg']:5d} | max_T9={sc['max_T9']:6.2f} | fwer001={sc['n_fwer_001']:2d} | lam={sc['lambda_9df']:.3f} | max_KL2_neff={sc['max_kl2_mnats_per_neff']:.3f} | NULL_pair_lam={null_ctrl_scans[cn]['lambda_9df']:.3f}, NULL_unpair_lam={null_ctrl_unpaired_scans[cn]['lambda_9df']:.3f}, fp005={null_ctrl_unpaired_scans[cn]['n_fwer_005']}", flush=True)

    # Also evaluate pooled C-classes (strictly non-CpG, 50-bp GC-matched) to isolate pooling vs GC/CpG!
    fg_c_pool = np.vstack([np.vstack(fg_seqs[cn]) for cn in ("C>T", "C>A", "C>G")])
    bg_c_pool = np.vstack([np.vstack(bg_seqs[cn]) for cn in ("C>T", "C>A", "C>G")])
    arr_cp = np.vstack([fg_c_pool, bg_c_pool])
    grp_cp = np.concatenate([np.ones(len(fg_c_pool), dtype=np.int8), np.zeros(len(bg_c_pool), dtype=np.int8)])
    tri_cp = arr_cp[:, 9].astype(np.int32) * 4 + arr_cp[:, 10].astype(np.int32)
    pooled_c_gc_noncpg = scan_pairs_kl2(arr_cp, grp_cp, tri_cp, OFF_IDX_20, PAIRS_PM10)
    print(f"  SBS5 C_pooled (nonCpG+50bpGC): fg={pooled_c_gc_noncpg['n_fg']:6d} | max_T9={pooled_c_gc_noncpg['max_T9']:6.2f} | fwer001={pooled_c_gc_noncpg['n_fwer_001']:2d} | lam={pooled_c_gc_noncpg['lambda_9df']:.3f} | max_KL2={pooled_c_gc_noncpg['max_kl2_mnats_per_fg']:.3f}", flush=True)

    # Also compute exact V_4 / RC-parity / biophysical breakdown of SBS5 (+2,+3) and (-3,-2) per class,
    # plus cosine with frozen PCAWG DEV SBS13-vs-SBS2 (+2,+3) template!
    tmpl_path = SCRIPT_DIR.parent / "results" / "v01_frozen_dev_sbs2_sbs13_template.json"
    sbs13_vec_23 = None
    if tmpl_path.exists():
        sbs13_vec_23 = np.array(json.loads(tmpl_path.read_text())["templates"]["(+2,+3)"]["unit_theta_fg_v4"])
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()
    perm_rc = np.array([(3 - b) * 4 + (3 - a) for a in range(4) for b in range(4)], dtype=np.int64)
    R_op = wp.Q_V4.T @ wp.Q_V4[perm_rc, :]

    sbs5_mech = {}
    for cn in CLASS_NAMES:
        fg_a = np.vstack(fg_seqs[cn])
        bg_a = np.vstack(bg_seqs[cn])
        arr_c = np.vstack([fg_a, bg_a])
        grp_c = np.concatenate([np.ones(len(fg_a), dtype=np.int8), np.zeros(len(bg_a), dtype=np.int8)])
        tri_c = arr_c[:, 9].astype(np.int32) * 4 + arr_c[:, 10].astype(np.int32)

        t0_p, t1_p = wp.build_stratified_2sample_tables(arr_c, grp_c, tri_c, OFF_IDX_20[2], OFF_IDX_20[3])
        r_p = wp.score_and_fisher_2sample(t0_p, t1_p)
        t0_m, t1_m = wp.build_stratified_2sample_tables(arr_c, grp_c, tri_c, OFF_IDX_20[-3], OFF_IDX_20[-2])
        r_m = wp.score_and_fisher_2sample(t0_m, t1_m)

        def sub_brief(r):
            U, I, T9 = r["U"], r["I"], max(r["T9_score"], 1e-12)
            return {
                "T9": round(r["T9_score"], 2),
                "diag3_frac": round(wp.project_subspace_test(U, I, subs["V4_diag_3df"])["T"] / T9, 3),
                "diag3_cond_T": round(wp.conditional_subspace_test(U, I, subs["V4_diag_3df"])["T"], 2),
                "v_id_1df_T": round(wp.project_subspace_test(U, I, subs["V4_id_1df"])["T"], 2),
                "v_id_1df_Z": round(wp.project_subspace_test(U, I, subs["V4_id_1df"])["Z"], 2),
                "rc_even6_frac": round(wp.project_subspace_test(U, I, subs["V4_rc_even_6df"])["T"] / T9, 3),
                "rc_odd3_frac": round(wp.project_subspace_test(U, I, subs["V4_rc_odd_3df"])["T"] / T9, 3),
                "rc_odd3_cond_T": round(wp.conditional_subspace_test(U, I, subs["V4_rc_odd_3df"])["T"], 2),
                "dG_Roll_Twist_3df_frac": round(wp.project_subspace_test(U, I, phys["phys_dG_Roll_Twist_3df"])["T"] / T9, 3),
                "theta_4x4": np.round(r["theta_4x4"], 4).tolist(),
            }

        th_p, th_m = r_p["theta_hat"], r_m["theta_hat"]
        th_p_rc = R_op @ th_p
        cos_pal = float(np.dot(th_m, th_p_rc) / max(np.linalg.norm(th_m) * np.linalg.norm(th_p_rc), 1e-12))
        cos_sbs13 = float(np.dot(th_p, sbs13_vec_23) / max(np.linalg.norm(th_p), 1e-12)) if sbs13_vec_23 is not None else float("nan")
        sbs5_mech[cn] = {
            "plus_2_3": sub_brief(r_p),
            "minus_3_2": sub_brief(r_m),
            "cos_RC_palindrome_m3m2_vs_p2p3": round(cos_pal, 4),
            "cos_p2p3_vs_SBS13_minus_SBS2": round(cos_sbs13, 4),
        }

    leg_kl = legacy_pooled_all["max_kl2_mnats_per_neff"]
    sharpening_ratios = {
        cn: round(class_scans[cn]["max_kl2_mnats_per_neff"] / max(leg_kl, 1e-12), 3)
        for cn in CLASS_NAMES
    }

    return {
        "legacy_discovery_SBS5_C_all": legacy_pooled_all,
        "legacy_discovery_SBS5_C_noncpg": legacy_pooled_noncpg,
        "fresh_dev_SBS5_C_pooled_noncpg_50bpGC": pooled_c_gc_noncpg,
        "fresh_dev_SBS5_6class_noncpg_50bpGC": class_scans,
        "sharpening_ratios_vs_legacy_all_max_kl2_neff": sharpening_ratios,
        "sbs5_6class_mechanistic_p2p3_m3m2": sbs5_mech,
        "real_genome_ctrl_vs_ctrl_null": {
            "note": "calibration_check_paired_within_500bp_not_oracle_fail",
            **{cn: {k: v[k] for k in ("n_fg", "lambda_9df", "max_T9", "n_fwer_005", "n_fwer_001")}
               for cn, v in null_ctrl_scans.items()},
        },
        "real_genome_ctrl_vs_ctrl_null_unpaired": {
            "note": "calibration_check_unpaired_disjoint_loci_not_oracle_fail",
            **{cn: {k: v[k] for k in ("n_fg", "lambda_9df", "max_T9", "n_fwer_005", "n_fwer_001")}
               for cn, v in null_ctrl_unpaired_scans.items()},
        },
    }


def part2_chr22_biophys_dissection() -> dict:
    """Dissect local 1000G DEV chr22 (chr22_a3_bench.tsv.gz ONLY; chr18/chr20 SEALED!)
    +-5..+-8 palindromic pairs across the 6 pyrimidine mutation classes using exact
    Baymer-9mer + Order-1 residualized score/Fisher projection onto V_4 & B-DNA biophysics!
    """
    t0 = time.time()
    guard_path(CHR22_BENCH)
    df = pd.read_csv(CHR22_BENCH, sep="\t")
    N = len(df)
    print(f"\n[chr22] Loaded DEV chr22_a3_bench: N={N:,} rows ({time.time()-t0:.1f}s)", flush=True)

    # Strand-fold to pyrimidine (C or T) exactly as in weft-audit Habitat #2 v2!
    mtype_raw = df["mut_type"].to_numpy(dtype=str)
    seq_bytes = b"".join(s.encode("ascii") for s in df["seq20"].tolist())
    arr20 = LUT_UPPER[np.frombuffer(seq_bytes, dtype=np.uint8).reshape(N, 20)]
    y = df["y"].to_numpy(dtype=np.float64)
    bay9 = np.clip(df["baymer9"].to_numpy(dtype=np.float64), 1e-7, 1.0 - 1e-7)
    is_cpg = df["is_cpg"].to_numpy(dtype=np.int8)
    pos = df["pos"].to_numpy(dtype=np.int64)

    # Map raw 12 mut_types to 6 pyrimidine classes + RC flag
    RAW_TO_PYR = {
        "C>T": (0, False), "G>A": (0, True),
        "C>A": (1, False), "G>T": (1, True),
        "C>G": (2, False), "G>C": (2, True),
        "T>C": (3, False), "A>G": (3, True),
        "T>A": (4, False), "A>T": (4, True),
        "T>G": (5, False), "A>C": (5, True),
    }
    cls_id = np.full(N, -1, dtype=np.int8)
    need_rc = np.zeros(N, dtype=bool)
    for raw_k, (cid, rc_flag) in RAW_TO_PYR.items():
        m = mtype_raw == raw_k
        cls_id[m] = cid
        if rc_flag:
            need_rc[m] = True
    assert bool(np.all(cls_id >= 0)), "Unmapped mut_type found in chr22_a3_bench!"

    arr_sf = arr20.copy()
    arr_sf[need_rc] = COMP_LUT[arr20[need_rc, ::-1]]
    # Verify all bases valid ACGT
    valid = np.all(arr_sf < 4, axis=1)
    arr_sf = arr_sf[valid]
    y = y[valid]
    bay9 = bay9[valid]
    is_cpg = is_cpg[valid]
    cls_id = cls_id[valid]
    pos = pos[valid]
    N = len(y)

    # True CpG mask: ANY C-centered class (C>T, C>A, C>G) where b(+1) == G (arr_sf[:, 10] == 2)!
    # (Fixes TSV quirk where is_cpg==1 only flagged C>T transitions, leaving 26,373 C>A/C>G CpGs with is_cpg==0!)
    true_cpg = (cls_id < 3) & (arr_sf[:, 10] == 2)

    # Shared 50-kb genomic block index across chr22 for cluster-robust sandwich variance
    blk_global = pos // 50_000
    _, blk_inv_global = np.unique(blk_global, return_inverse=True)
    n_blk_global = int(blk_inv_global.max()) + 1

    # Target +-3..+-8 palindromic pairs + key flanks from weft-audit Habitat #2 v2
    PAL_PAIRS = [
        ((-5, -3), (3, 5)),
        ((-5, -4), (4, 5)),
        ((-6, -5), (5, 6)),
        ((-7, -6), (6, 7)),
        ((-8, -7), (7, 8)),
        ((-4, -3), (3, 4)),
        ((-3, -2), (2, 3)),
        ((-2, -1), (1, 2)),
    ]
    ALL_PAIRS = [p for pair_lr in PAL_PAIRS for p in pair_lr]

    # RC permutation of 4x4 cell (a,b) -> (comp(b), comp(a)) in V_4 coordinates
    perm_rc = np.array([(3 - b) * 4 + (3 - a) for a in range(4) for b in range(4)], dtype=np.int64)
    R_op = wp.Q_V4.T @ wp.Q_V4[perm_rc, :]  # (9, 9)

    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()
    all_subs = {
        "V4_diag_3df": subs["V4_diag_3df"],
        "V4_off_6df": subs["V4_off_6df"],
        "V4_rc_even_6df": subs["V4_rc_even_6df"],
        "V4_rc_odd_3df": subs["V4_rc_odd_3df"],
        "phys_SantaLucia_dG_1df": phys["phys_SantaLucia_dG_1df"],
        "phys_Olson_Roll_1df": phys["phys_Olson_Roll_1df"],
        "phys_Olson_Twist_1df": phys["phys_Olson_Twist_1df"],
        "phys_Olson_Slide_1df": phys["phys_Olson_Slide_1df"],
        "phys_Olson_Flex_1df": phys["phys_Olson_Flex_1df"],
        "phys_dG_Roll_Twist_3df": phys["phys_dG_Roll_Twist_3df"],
    }

    # For each class (plus pooled non-CpG), fit exact recalibrated Baymer-9mer + full 20-pos Order-1
    # Bernoulli GLM (offset = logit(bay9)), then compute exact Rao score U_ij (9,) & Fisher info I_ij (9,9)
    # strictly orthogonalized against the Order-1 + intercept + CpG design matrix!
    char_mat = np.column_stack([wp.CHI_R, wp.CHI_S, wp.CHI_K])

    def _summarize_from_stats(
        label: str,
        n_sub: int,
        n_mut: int,
        U_map: Dict[Tuple[int, int], np.ndarray],
        I_map: Dict[Tuple[int, int], np.ndarray],
        Ublk_map: Dict[Tuple[int, int], np.ndarray],
    ) -> dict:
        pair_res = {}
        thetas = {}
        for o1, o2 in ALL_PAIRS:
            U_raw = U_map[(o1, o2)]
            I_orth = 0.5 * (I_map[(o1, o2)] + I_map[(o1, o2)].T)
            I_pinv = np.linalg.pinv(I_orth, rcond=1e-10)
            theta_hat = I_pinv @ U_raw
            T9 = float(max(0.0, U_raw @ theta_hat))
            thetas[(o1, o2)] = theta_hat

            U_blk = Ublk_map[(o1, o2)]
            V_sand = 0.5 * (U_blk.T @ U_blk + (U_blk.T @ U_blk).T)
            T9_sand = float(max(0.0, U_raw @ np.linalg.pinv(V_sand, rcond=1e-10) @ U_raw))
            vif_50kb = float(np.trace(I_pinv @ V_sand) / 9.0)

            sub_out = {}
            th_n2 = float(np.dot(theta_hat, theta_hat))
            for sname, B in all_subs.items():
                r = wp.project_subspace_test(U_raw, I_orth, B)
                rc = wp.conditional_subspace_test(U_raw, I_orth, B)
                proj = B @ (B.T @ theta_hat)
                e_sh = float(np.dot(proj, proj) / max(th_n2, 1e-14))
                f_sh = float(r["T"] / max(T9, 1e-12))
                sub_out[sname] = {
                    "T": round(r["T"], 2),
                    "p": float(f"{r['p']:.3e}"),
                    "T_cond": round(rc["T"], 2),
                    "p_cond": float(f"{rc['p']:.3e}"),
                    "fisher_share": round(f_sh, 3),
                    "euclid_share": round(e_sh, 3),
                    **({"Z": round(r["Z"], 2)} if r["df"] == 1 else {}),
                }
            pair_res[f"({o1:+d},{o2:+d})"] = {
                "T9": round(T9, 2),
                "p_9df": float(f"{chi2.sf(T9, df=9):.3e}"),
                "T9_block_50kb": round(T9_sand, 2),
                "p_9df_block_50kb": float(f"{chi2.sf(T9_sand, df=9):.3e}"),
                "vif_50kb": round(vif_50kb, 3),
                "theta_norm": round(math.sqrt(th_n2), 4),
                "subspaces": sub_out,
            }

        # Test exact palindromic RC symmetry: theta_{(-j,-i)} vs RC(theta_{(+i,+j)})
        pal_sym = {}
        for pl, pr in PAL_PAIRS:
            th_l = thetas[pl]
            th_r = thetas[pr]
            th_r_rc = R_op @ th_r
            cos_raw = float(np.dot(th_l, th_r) / max(np.linalg.norm(th_l) * np.linalg.norm(th_r), 1e-12))
            cos_rc = float(np.dot(th_l, th_r_rc) / max(np.linalg.norm(th_l) * np.linalg.norm(th_r_rc), 1e-12))
            pal_sym[f"{pl}_vs_{pr}"] = {
                "T9_left": pair_res[f"({pl[0]:+d},{pl[1]:+d})"]["T9"],
                "T9_right": pair_res[f"({pr[0]:+d},{pr[1]:+d})"]["T9"],
                "cos_raw": round(cos_raw, 4),
                "cos_RC_palindrome": round(cos_rc, 4),
            }

        return {
            "label": label,
            "n_sites": n_sub,
            "n_muts": n_mut,
            "pairs": pair_res,
            "palindromic_RC_symmetry": pal_sym,
        }

    def analyze_subset(label: str, mask: np.ndarray) -> Tuple[dict, Dict[Tuple[int, int], np.ndarray], Dict[Tuple[int, int], np.ndarray], Dict[Tuple[int, int], np.ndarray]]:
        asub = arr_sf[mask]
        ysub = y[mask]
        bsub = bay9[mask]
        cpg_sub = true_cpg[mask].astype(np.float64)
        blk_sub = blk_inv_global[mask]
        n_sub = len(ysub)
        n_mut = int(ysub.sum())

        # Build nuisance matrix X: [1, logit(bay9), (true_cpg if non-constant), 60 Order-1 V4 chars]
        has_cpg_var = (cpg_sub.min() < cpg_sub.max())
        base_cols = [np.ones(n_sub, dtype=np.float64), logit(bsub)]
        if has_cpg_var:
            base_cols.append(cpg_sub)
        n_base = len(base_cols)
        X = np.empty((n_sub, n_base + 60), dtype=np.float64)
        for ci, col_v in enumerate(base_cols):
            X[:, ci] = col_v
        for p in range(20):
            X[:, n_base + 3 * p : n_base + 3 * (p + 1)] = char_mat[asub[:, p]]

        # Fit Bernoulli IRLS with proper intercept initialization and backtracking line search
        p_mean = float(np.clip(ysub.mean(), 1e-6, 1.0 - 1e-6))
        beta = np.zeros(X.shape[1], dtype=np.float64)
        beta[1] = 1.0
        beta[0] = float(logit(p_mean) - np.mean(X[:, 1]))

        def neg_loglik(b_vec: np.ndarray) -> float:
            et = np.clip(X @ b_vec, -30.0, 30.0)
            return float(np.sum(np.logaddexp(0.0, et) - ysub * et) + 0.5 * 1e-4 * np.sum(b_vec[1:] ** 2))

        cur_nll = neg_loglik(beta)
        reg = 1e-4 * np.eye(X.shape[1]); reg[0, 0] = 0.0
        for _ in range(25):
            eta = np.clip(X @ beta, -25.0, 25.0)
            p_hat = expit(eta)
            w = np.clip(p_hat * (1.0 - p_hat), 1e-9, None)
            grad = X.T @ (ysub - p_hat) - reg @ beta
            H = (X.T * w) @ X + reg
            step = np.linalg.solve(H, grad)
            alpha = 1.0
            while alpha > 1e-4:
                cand = beta + alpha * step
                cand_nll = neg_loglik(cand)
                if cand_nll <= cur_nll + 1e-9:
                    beta = cand
                    cur_nll = cand_nll
                    break
                alpha *= 0.5
            if float(np.max(np.abs(alpha * step))) < 1e-8:
                break
        eta = np.clip(X @ beta, -25.0, 25.0)
        p_hat = expit(eta)
        w = np.clip(p_hat * (1.0 - p_hat), 1e-9, None)
        resid = ysub - p_hat
        max_grad = float(np.max(np.abs(X.T @ resid)))
        assert max_grad < 1e-2, f"IRLS did not converge for {label}: max|X^T resid|={max_grad}"

        XtWX = (X.T * w) @ X + 1e-8 * np.eye(X.shape[1])
        L_chol = np.linalg.cholesky(XtWX)
        xtr = X.T @ resid
        inv_xtr = np.linalg.solve(L_chol.T, np.linalg.solve(L_chol, xtr))

        U_map: Dict[Tuple[int, int], np.ndarray] = {}
        I_map: Dict[Tuple[int, int], np.ndarray] = {}
        Ublk_map: Dict[Tuple[int, int], np.ndarray] = {}
        wX = X * w[:, None]
        for o1, o2 in ALL_PAIRS:
            c = asub[:, OFF_IDX_20[o1]].astype(np.int64) * 4 + asub[:, OFF_IDX_20[o2]].astype(np.int64)
            u_cell = np.bincount(c, weights=resid, minlength=16)
            w_cell = np.bincount(c, weights=w, minlength=16)
            M_cx = np.empty((16, X.shape[1]), dtype=np.float64)
            for k_c in range(16):
                M_cx[k_c] = wX[c == k_c].sum(axis=0)
            FtWX = wp.Q_V4.T @ M_cx  # (9, P)
            U_raw = (wp.Q_V4.T @ u_cell) - (FtWX @ inv_xtr)
            FtWF = (wp.Q_V4.T * w_cell) @ wp.Q_V4  # (9, 9)
            Y = np.linalg.solve(L_chol, FtWX.T)
            I_orth = FtWF - Y.T @ Y
            I_orth = 0.5 * (I_orth + I_orth.T)

            # Per-site orthogonalized score contributions aggregated into 50-kb genomic blocks
            Gamma = np.linalg.solve(L_chol.T, Y).T  # (9, P)
            U_i = (wp.Q_V4[c] - X @ Gamma.T) * resid[:, None]
            U_blk = np.zeros((n_blk_global, 9), dtype=np.float64)
            np.add.at(U_blk, blk_sub, U_i)

            U_map[(o1, o2)] = U_raw
            I_map[(o1, o2)] = I_orth
            Ublk_map[(o1, o2)] = U_blk

        summary = _summarize_from_stats(label, n_sub, n_mut, U_map, I_map, Ublk_map)
        return summary, U_map, I_map, Ublk_map

    # Run all 6 true non-CpG classes individually, then form exact CLASS-STRATIFIED pooled_nonCpG
    # (summing U_c, I_c, and 50-kb block scores across classes -> zero class x Order-1 or sampling-ratio confounding!)
    chr22_out: Dict[str, object] = {}
    U_pool = {pair: np.zeros(9, dtype=np.float64) for pair in ALL_PAIRS}
    I_pool = {pair: np.zeros((9, 9), dtype=np.float64) for pair in ALL_PAIRS}
    Ublk_pool = {pair: np.zeros((n_blk_global, 9), dtype=np.float64) for pair in ALL_PAIRS}
    n_sites_pool = 0
    n_muts_pool = 0
    for cid, cname in enumerate(CLASS_NAMES):
        m = (cls_id == cid) & (~true_cpg)
        sub_res, u_c, i_c, ublk_c = analyze_subset(cname, m)
        chr22_out[cname] = sub_res
        n_sites_pool += sub_res["n_sites"]
        n_muts_pool += sub_res["n_muts"]
        for pair in ALL_PAIRS:
            U_pool[pair] += u_c[pair]
            I_pool[pair] += i_c[pair]
            Ublk_pool[pair] += ublk_c[pair]

    chr22_out["pooled_nonCpG"] = _summarize_from_stats(
        "pooled_nonCpG_class_stratified", n_sites_pool, n_muts_pool, U_pool, I_pool, Ublk_pool
    )
    chr22_out["true_cpg_excluded_total"] = int(true_cpg.sum())
    chr22_out["file_is_cpg_flag_total"] = int((is_cpg == 1).sum())

    print(f"[chr22] Completed biophysical & palindromic dissection ({time.time()-t0:.1f}s)", flush=True)
    return chr22_out


def main() -> None:
    t0 = time.time()
    verify_hashes()
    p1 = part1_sbs5_killgate()
    p2 = part2_chr22_biophys_dissection()

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    out = {
        "split_seal": "PCAWG discovery (DEV) & 1000G chr22 (DEV) ONLY; validation/nonPCAWG/chr18/chr20 untouched.",
        "runtime_sec": round(time.time() - t0, 2),
        "part1_sbs5_killgate_a0": p1,
        "part2_chr22_biophys_dissection": p2,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    print("\n================ KILL GATE A-0 SUMMARY ================", flush=True)
    print("1. PCAWG DEV SBS5 (legacy pooled vs fresh 6-class non-CpG + 50-bp GC-matched, harmonic n_eff KL2):")
    leg_kl = p1["legacy_discovery_SBS5_C_all"]["max_kl2_mnats_per_neff"]
    print(f"  Legacy SBS5_C (all):       max_T9={p1['legacy_discovery_SBS5_C_all']['max_T9']:7.2f}, fwer001={p1['legacy_discovery_SBS5_C_all']['n_fwer_001']:2d}, max_KL2_neff={leg_kl:.3f} mnats")
    print(f"  Legacy SBS5_C (non-CpG):   max_T9={p1['legacy_discovery_SBS5_C_noncpg']['max_T9']:7.2f}, fwer001={p1['legacy_discovery_SBS5_C_noncpg']['n_fwer_001']:2d}, max_KL2_neff={p1['legacy_discovery_SBS5_C_noncpg']['max_kl2_mnats_per_neff']:.3f} mnats")
    for cn in CLASS_NAMES:
        sc = p1["fresh_dev_SBS5_6class_noncpg_50bpGC"][cn]
        print(f"  Fresh 6-class {cn:3s} (nonCpG+GC): fg={sc['n_fg']:5d}, max_T9={sc['max_T9']:6.2f}, fwer001={sc['n_fwer_001']:2d}, lam={sc['lambda_9df']:.3f}, max_KL2_neff={sc['max_kl2_mnats_per_neff']:.3f} mnats ({100*sc['max_kl2_mnats_per_neff']/max(leg_kl,1e-9):.1f}% of leg)")

    print("\n2. 1000G DEV chr22 +-3..+-8 Biophysical & Palindromic RC Symmetry (pooled non-CpG & C>A/C>G/T>A):")
    for grp_k in ("pooled_nonCpG", "C>A", "C>G", "T>A"):
        print(f"  --- {grp_k} (n_muts={p2[grp_k]['n_muts']:,}) ---")
        for pk, pv in p2[grp_k]["palindromic_RC_symmetry"].items():
            if max(pv["T9_left"], pv["T9_right"]) >= 18.0:
                print(f"    {pk:22s} | T9_L={pv['T9_left']:6.1f}, T9_R={pv['T9_right']:6.1f} | cos_raw={pv['cos_raw']:+.3f} | cos_RC_pal={pv['cos_RC_palindrome']:+.3f}")
        for pair_s in ("(-5,-3)", "(+3,+5)", "(-5,-4)", "(+4,+5)", "(-6,-5)", "(+5,+6)", "(-7,-6)", "(+6,+7)"):
            pr = p2[grp_k]["pairs"][pair_s]
            if pr["T9"] >= 20.0:
                ss = pr["subspaces"]
                print(f"      {pair_s}: T9={pr['T9']:6.1f} | RC_even={100*ss['V4_rc_even_6df']['fisher_share']:4.1f}% | RC_odd={100*ss['V4_rc_odd_3df']['fisher_share']:4.1f}% | diag={100*ss['V4_diag_3df']['fisher_share']:4.1f}% | dG+R+T(3df)={100*ss['phys_dG_Roll_Twist_3df']['fisher_share']:4.1f}% (T={ss['phys_dG_Roll_Twist_3df']['T']:.1f})")
    print(f"\n[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

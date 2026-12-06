#!/usr/bin/env python3
"""WEFT-PolBar (Track 11 / F01) Stage B: Causal Isogenic KOs (Hwang 2025, Zou 2021) & Mutagens (Kucab 2019).

STRICT DEV-ONLY VAULT GOVERNANCE (workspaces/tier2_lab/11_weft_polbar/splits/SPLIT_PROTOCOL.md):
  - Consumes ONLY frozen PCAWG DEV targets (results/v01_polbar_gate_steps1to3.json),
    public experimental Hwang 2025 TK6/HAP1 isogenic KO VCFs (hg38),
    public Kucab 2019 human iPSC mutagen subclones (hg19),
    and public Zou 2021 human hiPSC CRISPR KO subclones (hg19).
  - PCAWG validation, nonPCAWG, 1000G chr18, and 1000G chr20 remain strictly untouched.

Stage B Checks:
  1. Build exact hg38 chr1..22 callable-mask Opp[32,4,4] (full + homopolymer-free), cached in scratch.
  2. Assert >= 99.5% reference-base match on >= 500 autosomal SNVs for Hwang (hg38), Kucab (hg19), Zou (hg19).
  3. Hwang 2025 (hg38):
     - Group strictly by (Tissue, Drug_Arm, Gene) excluding 'D6_270k' per Hwang et al. and keeping
       p10 passage clones separate from acute nodrug and TMZ doses.
     - Per-arm Opp-normalized (+2,+3) RC-odd (full & homopolymer-free), clone-clustered CR1 SE,
       and cosines against frozen PCAWG DEV barcodes.
     - Causal KO vs Matched-Control difference-in-differences (KO - WT; MSH2_<X> - MSH2):
       CR1 sandwich Wald + EXACT small-K clone-label permutation test (3-df norm, 3-df Wald, and
       1-df projection onto frozen PCAWG DEV barcodes) + direct KO-vs-CTRL conditional RC-odd +
       within-WT split-clone negative control.
     - Separability across distinct TLS KOs (REV7, REV1, POLHKI, RAD18, POLH, POLK, POLI).
  4. Kucab 2019 (hg19):
     - Opp-normalized (+2,+3) RC-odd per mutagen Sample.Name & pooled chemical agent (>=1,000 SNVs),
       cosine match to frozen PCAWG DEV barcodes (BPDE/BaP, SSR/UV, AAI/AAII, KBrO3, TMZ/MNU/ENU, etc.),
       and pairwise cosine diversity across potent mutagens.
  5. Auxiliary Zou 2021 (hg19):
     - OGG1 (C>A) vs PCAWG DEV SBS18/SBS36; MMR KOs (MSH6, MLH1, MSH2, PMS2, EXO1) vs Hwang MSH2.

Writes:
  workspaces/tier2_lab/11_weft_polbar/results/v01_polbar_gate_step4_tk6_kucab.json
"""
from __future__ import annotations

import itertools
import json
import math
import os
import re
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy.stats import chi2, norm

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys_ref as wp  # noqa: E402
import v01_polbar_gate_steps1to3 as stA  # noqa: E402

REPO_ROOT = stA.REPO_ROOT
SCRATCH_DIR = stA.SCRATCH_DIR
RESULTS_DIR = stA.RESULTS_DIR

HG19_FA_GZ = stA.HG19_FA_GZ
HG38_FA_GZ = stA.HG38_FA_GZ
AUTOSOMES_CHR = stA.AUTOSOMES_CHR
LUT_UPPER = stA.LUT_UPPER
BASE_TO_IDX = stA.BASE_TO_IDX
COMP_IDX = stA.COMP_IDX
MUT_CLASSES = stA.MUT_CLASSES
MUT_TO_ID = stA.MUT_TO_ID
B_RC_ODD = stA.B_RC_ODD
B_RC_EVEN = stA.B_RC_EVEN

STAGE_A_JSON = RESULTS_DIR / "v01_polbar_gate_steps1to3.json"
OUT_JSON = RESULTS_DIR / "v01_polbar_gate_step4_tk6_kucab.json"

HWANG_ZIP = SCRATCH_DIR / "hwang2025_tk6/hwang2025_tk6.zip"
HWANG_T2_XLSX = SCRATCH_DIR / "hwang2025_tk6/supp/gkae1122_supplemental_files/Supplementary Table 2.xlsx"
HWANG_EXCLUDED_SAMPLES = {"D6_270k"}  # Excluded in Hwang et al. R analysis scripts

KUCAB_README = SCRATCH_DIR / "kucab2019/README.txt"
KUCAB_SUBS = SCRATCH_DIR / "kucab2019/MutationData/denovo_subclone_subs_final.txt"

ZOU_SUBS = REPO_ROOT / "scratch/03_weft_repair/zou2021/ymn3ykkmyx-3/MutationData/denovo_subs_43genes.txt"


def _acc_chrom_opp(
    seq_bytes: bytes,
    opp_p23_full: np.ndarray,
    opp_p23_nohp: np.ndarray,
    opp_m32_full: np.ndarray,
    opp_m32_nohp: np.ndarray,
) -> None:
    arr = LUT_UPPER[np.frombuffer(seq_bytes, dtype=np.uint8)]
    L = len(arr)
    if L < 100:
        return
    ok = (arr < 4).astype(np.int32)
    cs = np.empty(L + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(ok, out=cs[1:])
    valid11 = np.zeros(L, dtype=bool)
    valid11[5: L - 5] = (cs[11:] - cs[:-11]) == 11

    run3 = np.zeros(L, dtype=np.int32)
    run3[: L - 2] = ((arr[: L - 2] == arr[1: L - 1]) & (arr[1: L - 1] == arr[2:])).astype(np.int32)
    cs_r = np.empty(L + 1, dtype=np.int32)
    cs_r[0] = 0
    np.cumsum(run3, out=cs_r[1:])
    nohp11 = np.zeros(L, dtype=bool)
    nohp11[5: L - 5] = valid11[5: L - 5] & ((cs_r[9: L - 1] - cs_r[: L - 10]) == 0)

    for mask, out_p23, out_m32 in ((valid11, opp_p23_full, opp_m32_full), (nohp11, opp_p23_nohp, opp_m32_nohp)):
        for pyr_id, b0_val in ((0, 1), (1, 3)):
            pos = np.flatnonzero(mask & (arr == b0_val))
            tri32 = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
            c_p23 = tri32 * 16 + arr[pos + 2].astype(np.int64) * 4 + arr[pos + 3].astype(np.int64)
            c_m32 = tri32 * 16 + arr[pos - 3].astype(np.int64) * 4 + arr[pos - 2].astype(np.int64)
            out_p23 += np.bincount(c_p23, minlength=512).reshape(32, 4, 4)
            out_m32 += np.bincount(c_m32, minlength=512).reshape(32, 4, 4)

        for pyr_id, b0_val in ((0, 2), (1, 0)):
            pos = np.flatnonzero(mask & (arr == b0_val))
            tri32 = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
            c_p23 = tri32 * 16 + (3 - arr[pos - 2]).astype(np.int64) * 4 + (3 - arr[pos - 3]).astype(np.int64)
            c_m32 = tri32 * 16 + (3 - arr[pos + 3]).astype(np.int64) * 4 + (3 - arr[pos + 2]).astype(np.int64)
            out_p23 += np.bincount(c_p23, minlength=512).reshape(32, 4, 4)
            out_m32 += np.bincount(c_m32, minlength=512).reshape(32, 4, 4)


def build_hg38_opp_tables() -> Dict[str, np.ndarray]:
    """Compute exact callable-mask (uppercase non-N [-5..+5]) opportunity tables Opp[32,4,4]
    on hg38 chr1..22 for (+2,+3) and (-3,-2), both full and homopolymer-free. Single-chrom streaming."""
    stA.guard_path(HG38_FA_GZ)
    cache_path = SCRATCH_DIR / "hg38_opp_cache.npz"
    if cache_path.exists():
        d = np.load(cache_path)
        return {k: d[k] for k in d.files}

    t0 = time.time()
    print("[Opp] Computing exact hg38 chr1..22 callable-mask opportunity tables...", flush=True)
    opp_p23_full = np.zeros((32, 4, 4), dtype=np.int64)
    opp_p23_nohp = np.zeros((32, 4, 4), dtype=np.int64)
    opp_m32_full = np.zeros((32, 4, 4), dtype=np.int64)
    opp_m32_nohp = np.zeros((32, 4, 4), dtype=np.int64)

    proc = subprocess.Popen(["gzip", "-dc", str(HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur_ch = None
    chunks: List[bytes] = []
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur_ch in AUTOSOMES_CHR and chunks:
                _acc_chrom_opp(b"".join(chunks), opp_p23_full, opp_p23_nohp, opp_m32_full, opp_m32_nohp)
            cur_ch = raw_line[1:].split()[0].decode("ascii")
            chunks = []
        elif cur_ch in AUTOSOMES_CHR:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur_ch in AUTOSOMES_CHR and chunks:
        _acc_chrom_opp(b"".join(chunks), opp_p23_full, opp_p23_nohp, opp_m32_full, opp_m32_nohp)
    proc.wait()

    res = {
        "opp_p23_full": opp_p23_full,
        "opp_p23_nohp": opp_p23_nohp,
        "opp_m32_full": opp_m32_full,
        "opp_m32_nohp": opp_m32_nohp,
    }
    np.savez(cache_path, **res)
    print(
        f"[Opp] hg38 done in {time.time()-t0:.1f}s | callable C+T={int(opp_p23_full.sum()):,} | "
        f"no-homopolymer={int(opp_p23_nohp.sum()):,}",
        flush=True,
    )
    return res


def extract_contexts_streaming_fasta(
    fa_gz: Path,
    by_chrom_records: Dict[str, List[Tuple[int, int, str, str, int]]],
    label: str,
) -> Dict:
    """Stream autosomes chr1..22 one chromosome at a time (<400MB RAM), verify >=99.5% ref match,
    and extract exact callable-mask (+2,+3) and (-3,-2) tri32/code16 contexts + nohp flag.

    by_chrom_records[ch] = list of (pos_1based, arm_idx, ref_char, alt_char, clone_idx).
    Returns arrays indexed across all valid kept SNVs + ref_check summary.
    """
    stA.guard_path(fa_gz)
    t0 = time.time()
    n_ref_checked = 0
    n_ref_matched = 0
    n_noncallable = 0

    out_arm: List[np.ndarray] = []
    out_clone: List[np.ndarray] = []
    out_mut: List[np.ndarray] = []
    out_tri32: List[np.ndarray] = []
    out_p23: List[np.ndarray] = []
    out_m32: List[np.ndarray] = []
    out_nohp: List[np.ndarray] = []

    proc = subprocess.Popen(["gzip", "-dc", str(fa_gz)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur_ch = None
    chunks: List[bytes] = []

    def _process_ch(ch_name: str, seq_bytes: bytes) -> None:
        nonlocal n_ref_checked, n_ref_matched, n_noncallable
        recs = by_chrom_records.get(ch_name)
        if not recs:
            return
        L = len(seq_bytes)
        arr_raw = np.frombuffer(seq_bytes, dtype=np.uint8)
        arr_upper = LUT_UPPER[arr_raw]
        # Note: ref match check against uppercase genome (so lowercase masked bases still verify ref allele)
        arr_casefold = np.frombuffer(seq_bytes.upper(), dtype=np.uint8)
        arr_cf_idx = LUT_UPPER[arr_casefold]

        # Build valid11 and nohp11 quickly for this chromosome
        ok = (arr_upper < 4).astype(np.int32)
        cs = np.empty(L + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(ok, out=cs[1:])
        valid11 = np.zeros(L, dtype=bool)
        valid11[5: L - 5] = (cs[11:] - cs[:-11]) == 11

        run3 = np.zeros(L, dtype=np.int32)
        run3[: L - 2] = ((arr_upper[: L - 2] == arr_upper[1: L - 1]) & (arr_upper[1: L - 1] == arr_upper[2:])).astype(np.int32)
        cs_r = np.empty(L + 1, dtype=np.int32)
        cs_r[0] = 0
        np.cumsum(run3, out=cs_r[1:])
        nohp11 = np.zeros(L, dtype=bool)
        nohp11[5: L - 5] = valid11[5: L - 5] & ((cs_r[9: L - 1] - cs_r[: L - 10]) == 0)

        n_rec = len(recs)
        keep_arm = np.empty(n_rec, dtype=np.int32)
        keep_clone = np.empty(n_rec, dtype=np.int32)
        keep_mut = np.empty(n_rec, dtype=np.uint8)
        keep_tri = np.empty(n_rec, dtype=np.uint8)
        keep_p23 = np.empty(n_rec, dtype=np.uint8)
        keep_m32 = np.empty(n_rec, dtype=np.uint8)
        keep_nohp = np.empty(n_rec, dtype=bool)
        k = 0

        for pos1, arm_i, ref_ch, alt_ch, clone_i in recs:
            idx0 = pos1 - 1
            if idx0 < 5 or idx0 >= L - 5:
                continue
            r_idx = BASE_TO_IDX.get(ref_ch, 4)
            a_idx = BASE_TO_IDX.get(alt_ch, 4)
            if r_idx >= 4 or a_idx >= 4 or r_idx == a_idx:
                continue
            g_cf = int(arr_cf_idx[idx0])
            n_ref_checked += 1
            if g_cf == r_idx:
                n_ref_matched += 1
            if not valid11[idx0]:
                n_noncallable += 1
                continue
            if int(arr_upper[idx0]) != r_idx:
                continue

            if r_idx in (1, 3):  # C or T
                pyr_id = 0 if r_idx == 1 else 1
                mchar = f"{ref_ch}>{alt_ch}"
                bm3 = int(arr_upper[idx0 - 3])
                bm2 = int(arr_upper[idx0 - 2])
                bm1 = int(arr_upper[idx0 - 1])
                bp1 = int(arr_upper[idx0 + 1])
                bp2 = int(arr_upper[idx0 + 2])
                bp3 = int(arr_upper[idx0 + 3])
            else:  # G or A -> RC
                pyr_id = 0 if r_idx == 2 else 1
                cr = "C" if pyr_id == 0 else "T"
                ca = "ACGT"[3 - a_idx]
                mchar = f"{cr}>{ca}"
                bm1 = 3 - int(arr_upper[idx0 + 1])
                bp1 = 3 - int(arr_upper[idx0 - 1])
                bp2 = 3 - int(arr_upper[idx0 - 2])
                bp3 = 3 - int(arr_upper[idx0 - 3])
                bm3 = 3 - int(arr_upper[idx0 + 3])
                bm2 = 3 - int(arr_upper[idx0 + 2])

            keep_arm[k] = arm_i
            keep_clone[k] = clone_i
            keep_mut[k] = MUT_TO_ID[mchar]
            keep_tri[k] = pyr_id * 16 + bm1 * 4 + bp1
            keep_p23[k] = bp2 * 4 + bp3
            keep_m32[k] = bm3 * 4 + bm2
            keep_nohp[k] = bool(nohp11[idx0])
            k += 1

        if k > 0:
            out_arm.append(keep_arm[:k])
            out_clone.append(keep_clone[:k])
            out_mut.append(keep_mut[:k])
            out_tri32.append(keep_tri[:k])
            out_p23.append(keep_p23[:k])
            out_m32.append(keep_m32[:k])
            out_nohp.append(keep_nohp[:k])

    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur_ch in AUTOSOMES_CHR and chunks:
                _process_ch(cur_ch, b"".join(chunks))
            cur_ch = raw_line[1:].split()[0].decode("ascii")
            chunks = []
        elif cur_ch in AUTOSOMES_CHR:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur_ch in AUTOSOMES_CHR and chunks:
        _process_ch(cur_ch, b"".join(chunks))
    proc.wait()

    match_frac = (n_ref_matched / n_ref_checked) if n_ref_checked > 0 else 0.0
    print(
        f"[FASTA] {label}: checked={n_ref_checked:,}, ref_match={n_ref_matched:,} ({match_frac:.4%}), "
        f"noncallable_masked={n_noncallable:,}, kept_callable={sum(len(x) for x in out_arm):,} in {time.time()-t0:.1f}s",
        flush=True,
    )
    if n_ref_checked < 500 or match_frac < 0.995:
        raise RuntimeError(f"Genome build/ref-base verification FAILED for {label}: {n_ref_matched}/{n_ref_checked} ({match_frac:.4%})")

    return {
        "arm_idx": np.concatenate(out_arm) if out_arm else np.zeros(0, dtype=np.int32),
        "clone_idx": np.concatenate(out_clone) if out_clone else np.zeros(0, dtype=np.int32),
        "mut_id": np.concatenate(out_mut) if out_mut else np.zeros(0, dtype=np.uint8),
        "tri32": np.concatenate(out_tri32) if out_tri32 else np.zeros(0, dtype=np.uint8),
        "code_p23": np.concatenate(out_p23) if out_p23 else np.zeros(0, dtype=np.uint8),
        "code_m32": np.concatenate(out_m32) if out_m32 else np.zeros(0, dtype=np.uint8),
        "nohp": np.concatenate(out_nohp) if out_nohp else np.zeros(0, dtype=bool),
        "ref_check": {
            "checked": n_ref_checked,
            "matched": n_ref_matched,
            "match_rate": round(match_frac, 6),
            "noncallable_masked": n_noncallable,
        },
    }


def compute_arm_fit_matrices(
    obs_32: np.ndarray,
    opp_32: np.ndarray,
    pyr_id: int,
    clone_ids: Optional[np.ndarray] = None,
    tri16_arr: Optional[np.ndarray] = None,
    code16_arr: Optional[np.ndarray] = None,
) -> Dict:
    """Compute conditional 3-df RC-odd estimate theta_odd_cond (3,) AND exact parameter covariance
    Sigma_theta = inv(I_cond) @ V_cons @ inv(I_cond) from clone-clustered CR1 score sandwich."""
    s0, s1 = pyr_id * 16, (pyr_id + 1) * 16
    t0 = opp_32[s0:s1].astype(np.float64)
    t1 = obs_32[s0:s1].astype(np.float64)
    res = wp.score_and_fisher_2sample(t0, t1)
    U, I_mat = res["U"], res["I"]

    I_oo = B_RC_ODD.T @ I_mat @ B_RC_ODD
    I_oe = B_RC_ODD.T @ I_mat @ B_RC_EVEN
    I_ee = B_RC_EVEN.T @ I_mat @ B_RC_EVEN
    I_ee_inv = np.linalg.pinv(0.5 * (I_ee + I_ee.T), rcond=1e-9)
    I_cond = 0.5 * ((I_oo - I_oe @ I_ee_inv @ I_oe.T) + (I_oo - I_oe @ I_ee_inv @ I_oe.T).T)
    A_cond = B_RC_ODD - B_RC_EVEN @ (I_ee_inv @ I_oe.T)
    U_cond = A_cond.T @ U
    I_cond_inv = wp.pinv_schur(I_cond, I_oo, rcond=1e-6)
    theta_odd_cond = I_cond_inv @ U_cond

    Sigma_theta = I_cond_inv.copy()
    K = 0
    if clone_ids is not None and tri16_arr is not None and code16_arr is not None and len(clone_ids) > 10:
        uniq_c, inv_c = np.unique(clone_ids, return_inverse=True)
        K = len(uniq_c)
        if K >= 3:
            c_cnt = np.bincount(inv_c, minlength=K).astype(np.float64)
            cell_score_proj = np.zeros((16, 16, 9), dtype=np.float64)
            M_t, Q_t = wp.M_MARG, wp.Q_V4
            for s in range(16):
                n0_s, n1_s_mat = t0[s], t1[s]
                if n0_s.sum() <= 0 or n1_s_mat.sum() <= 0:
                    continue
                mu0_s, mu1_s = wp.ipf_2x4x4_null(n0_s, n1_s_mat)
                n1_s = float(n1_s_mat.sum())
                p1_s = (mu1_s / max(n1_s, 1.0)).reshape(16)
                denom_s = (mu0_s + mu1_s).reshape(16)
                w_s = np.divide((mu0_s * mu1_s).reshape(16), denom_s, out=np.zeros(16), where=denom_s > 0)
                WM = M_t * w_s[:, None]
                P_9m = (Q_t.T @ WM) @ np.linalg.pinv(M_t.T @ WM, rcond=1e-12)
                for b in range(16):
                    e_b = np.zeros(16)
                    e_b[b] = 1.0
                    diff = e_b - p1_s
                    cell_score_proj[s, b] = Q_t.T @ diff - P_9m @ (M_t.T @ diff)
            cell_u3 = cell_score_proj @ A_cond
            u_per_mut = cell_u3[tri16_arr, code16_arr]
            u_clone = np.zeros((K, 3), dtype=np.float64)
            np.add.at(u_clone, inv_c, u_per_mut)
            U_sum = u_clone.sum(axis=0)
            frac_c = (c_cnt / max(c_cnt.sum(), 1.0))[:, None]
            u_c = u_clone - frac_c * U_sum[None, :]
            V_cr1 = (K / (K - 1.0)) * (u_c.T @ u_c)
            ev_diff, evec_diff = np.linalg.eigh(V_cr1 - I_cond)
            V_cons = I_cond + evec_diff @ np.diag(np.maximum(ev_diff, 0.0)) @ evec_diff.T
            Sigma_theta = I_cond_inv @ V_cons @ I_cond_inv

    return {
        "n_mut": int(t1.sum()),
        "K_clones": K,
        "theta": theta_odd_cond,
        "I_cond": I_cond,
        "Sigma_theta": Sigma_theta,
    }


def _fast_theta_odd_cond(t0_16: np.ndarray, t1_16: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    res = wp.score_and_fisher_2sample(t0_16, t1_16)
    U, I_mat = res["U"], res["I"]
    I_oo = B_RC_ODD.T @ I_mat @ B_RC_ODD
    I_oe = B_RC_ODD.T @ I_mat @ B_RC_EVEN
    I_ee = B_RC_EVEN.T @ I_mat @ B_RC_EVEN
    I_ee_inv = np.linalg.pinv(0.5 * (I_ee + I_ee.T), rcond=1e-9)
    I_cond = 0.5 * ((I_oo - I_oe @ I_ee_inv @ I_oe.T) + (I_oo - I_oe @ I_ee_inv @ I_oe.T).T)
    A_cond = B_RC_ODD - B_RC_EVEN @ (I_ee_inv @ I_oe.T)
    th = wp.pinv_schur(I_cond, I_oo, rcond=1e-6) @ (A_cond.T @ U)
    return th, I_cond


def compare_two_arms_causal(
    name_a: str,
    name_b: str,
    muts_a: Tuple[np.ndarray, np.ndarray, np.ndarray],  # (clone_ids, tri16, code16)
    muts_b: Tuple[np.ndarray, np.ndarray, np.ndarray],
    opp_32: np.ndarray,
    pyr_id: int,
    frozen_targets: Dict[str, np.ndarray],
    seed: int = 20261206,
    max_perm: int = 1000,
    strata_clones: Optional[List[Tuple[np.ndarray, np.ndarray]]] = None,
) -> Dict:
    """Compare Arm A (e.g. KO) vs Arm B (e.g. matched WT or MSH2) on (+2,+3) RC-odd:
      1. Difference-in-differences delta_theta = theta(A) - theta(B) with CR1 sandwich covariance.
      2. Exact/Monte Carlo small-K clone-label permutation test (3-df norm, 3-df Fisher Wald,
         and 1-df projections onto frozen PCAWG DEV targets).
         If strata_clones is provided as [(ua_stratum, ub_stratum), ...] (disjoint clone-ID arrays
         per matched dose stratum), permutations are strictly stratified within each stratum!
      3. Direct Case-vs-Control (A vs B without external Opp) when both arms have >= 300 SNVs.
    """
    ca, ta, pa = muts_a
    cb, tb, pb = muts_b
    na, nb = len(ca), len(cb)
    if na < 100 or nb < 100:
        return {"skipped": True, "n_a": na, "n_b": nb}

    obs_a = np.zeros((32, 4, 4), dtype=np.float64)
    np.add.at(obs_a[pyr_id * 16: (pyr_id + 1) * 16].reshape(16, 16), (ta, pa), 1.0)
    obs_b = np.zeros((32, 4, 4), dtype=np.float64)
    np.add.at(obs_b[pyr_id * 16: (pyr_id + 1) * 16].reshape(16, 16), (tb, pb), 1.0)

    fa = compute_arm_fit_matrices(obs_a, opp_32, pyr_id, ca, ta, pa)
    fb = compute_arm_fit_matrices(obs_b, opp_32, pyr_id, cb, tb, pb)

    delta = fa["theta"] - fb["theta"]
    Sigma_diff = 0.5 * ((fa["Sigma_theta"] + fb["Sigma_theta"]) + (fa["Sigma_theta"] + fb["Sigma_theta"]).T)
    ev_sd = np.linalg.eigvalsh(Sigma_diff)
    df_cr1 = int(np.sum(ev_sd > 1e-6 * max(float(ev_sd[-1]), 0.0))) if ev_sd[-1] > 1e-12 else 0
    T_cr1_3df = float(delta @ np.linalg.pinv(Sigma_diff, rcond=1e-6) @ delta) if df_cr1 > 0 else 0.0
    p_cr1_3df = float(chi2.sf(T_cr1_3df, df=df_cr1)) if df_cr1 > 0 else 1.0

    I_pair = np.linalg.pinv(
        np.linalg.pinv(fa["I_cond"], rcond=1e-6) + np.linalg.pinv(fb["I_cond"], rcond=1e-6),
        rcond=1e-6,
    )
    T_model_obs = float(delta @ I_pair @ delta)
    norm_obs = float(np.linalg.norm(delta))

    # Build per-clone (16, 16) matrices for exact/MC clone-label permutation test
    ua = np.unique(ca)
    ub = np.unique(cb)
    Ka, Kb = len(ua), len(ub)
    clone_mats: List[np.ndarray] = []
    for cl_arr, tr_arr, cd_arr, uniq_cl in ((ca, ta, pa, ua), (cb, tb, pb, ub)):
        for cid in uniq_cl:
            m = cl_arr == cid
            mat = np.zeros((16, 4, 4), dtype=np.float64)
            np.add.at(mat.reshape(16, 16), (tr_arr[m], cd_arr[m]), 1.0)
            clone_mats.append(mat)
    clone_stack = np.stack(clone_mats, axis=0)  # (Ka + Kb, 16, 4, 4)
    K_tot = Ka + Kb

    s0, s1 = pyr_id * 16, (pyr_id + 1) * 16
    t0_16 = opp_32[s0:s1].astype(np.float64)

    # Frozen target projections
    proj_obs = {k: float(np.dot(v, delta)) for k, v in frozen_targets.items()}

    # Small-K clone-label permutation test (evaluate observed split with IDENTICAL helper so perm #0 matches exact obs)
    if strata_clones is not None:
        # Map global clone IDs to indices inside clone_stack (0..Ka-1 are ua, Ka..Ka+Kb-1 are ub)
        ua_pos = {int(cid): i for i, cid in enumerate(ua)}
        ub_pos = {int(cid): Ka + i for i, cid in enumerate(ub)}
        stratum_pools: List[Tuple[List[int], int]] = []
        n_comb = 1
        obs_list: List[int] = []
        for s_ua, s_ub in strata_clones:
            pa_idx = [ua_pos[int(c)] for c in s_ua]
            pb_idx = [ub_pos[int(c)] for c in s_ub]
            pool = pa_idx + pb_idx
            stratum_pools.append((pool, len(pa_idx)))
            obs_list.extend(pa_idx)
            n_comb *= math.comb(len(pool), len(pa_idx))
        obs_comb = tuple(obs_list)
        if n_comb <= max_perm:
            perm_mode = "exact_dose_stratified"
            per_stratum_choices = [list(itertools.combinations(pool, ka_s)) for pool, ka_s in stratum_pools]
            all_combos = [tuple(sum(prod, ())) for prod in itertools.product(*per_stratum_choices)]
            idx_combos = [obs_comb] + [c for c in all_combos if c != obs_comb]
        else:
            perm_mode = f"mc_dose_stratified_{max_perm}"
            rng = np.random.default_rng(seed)
            idx_combos = [obs_comb]
            for _ in range(max_perm - 1):
                c_parts = []
                for pool, ka_s in stratum_pools:
                    c_parts.extend(rng.choice(pool, size=ka_s, replace=False).tolist())
                idx_combos.append(tuple(c_parts))
    else:
        n_comb = math.comb(K_tot, Ka)
        obs_comb = tuple(range(Ka))
        if n_comb <= max_perm:
            perm_mode = "exact"
            idx_combos = [obs_comb] + [c for c in itertools.combinations(range(K_tot), Ka) if c != obs_comb]
        else:
            perm_mode = f"mc_{max_perm}"
            rng = np.random.default_rng(seed)
            idx_combos = [obs_comb] + [tuple(rng.choice(K_tot, size=Ka, replace=False).tolist()) for _ in range(max_perm - 1)]

    ge_norm = 0
    ge_wald = 0
    ge_1df_two = {k: 0 for k in frozen_targets}
    ge_1df_signed = {k: 0 for k in frozen_targets}
    tot_p = len(idx_combos)
    all_idx = set(range(K_tot))

    norm_obs_p = None
    T_wald_obs_p = None
    proj_obs_p = None

    for idx_i, comb in enumerate(idx_combos):
        comb_set = set(comb)
        rest = sorted(all_idx - comb_set)
        mat_a = clone_stack[list(comb)].sum(axis=0)
        mat_b = clone_stack[rest].sum(axis=0)
        th_a_p, Ia_p = _fast_theta_odd_cond(t0_16, mat_a)
        th_b_p, Ib_p = _fast_theta_odd_cond(t0_16, mat_b)
        del_p = th_a_p - th_b_p
        nrm_p = float(np.linalg.norm(del_p))
        Ip_p = np.linalg.pinv(
            np.linalg.pinv(Ia_p, rcond=1e-6) + np.linalg.pinv(Ib_p, rcond=1e-6),
            rcond=1e-6,
        )
        Tp = float(del_p @ Ip_p @ del_p)
        pdict = {k: float(np.dot(v, del_p)) for k, v in frozen_targets.items()}
        if idx_i == 0:
            norm_obs_p = nrm_p
            T_wald_obs_p = Tp
            proj_obs_p = pdict
        if nrm_p >= norm_obs_p - 1e-12:
            ge_norm += 1
        if Tp >= T_wald_obs_p - 1e-12:
            ge_wald += 1
        for k in frozen_targets:
            pv = pdict[k]
            ov = proj_obs_p[k]
            if abs(pv) >= abs(ov) - 1e-12:
                ge_1df_two[k] += 1
            if (ov >= 0 and pv >= ov - 1e-12) or (ov < 0 and pv <= ov + 1e-12):
                ge_1df_signed[k] += 1

    proj_out = {}
    for k, v in frozen_targets.items():
        se_v = math.sqrt(max(float(v @ Sigma_diff @ v), 1e-18))
        z_cr1 = proj_obs[k] / se_v
        proj_out[k] = {
            "delta_proj": round(proj_obs[k], 5),
            "Z_cr1": round(z_cr1, 3),
            "p_cr1_1df": float(f"{2.0 * norm.sf(abs(z_cr1)):.3e}"),
            "p_perm_two": round(ge_1df_two[k] / tot_p, 5),
            "p_perm_signed": round(ge_1df_signed[k] / tot_p, 5),
        }

    # Direct Case vs Control 2x4x4 IPF (no genome Opp needed, cancels common WT/cell-line context)
    direct_out = None
    if na >= 300 and nb >= 300:
        d_res = wp.score_and_fisher_2sample(obs_b[s0:s1], obs_a[s0:s1])
        d_odd = wp.conditional_subspace_test(d_res["U"], d_res["I"], B_RC_ODD)
        th_dir, _ = _fast_theta_odd_cond(obs_b[s0:s1], obs_a[s0:s1])
        direct_out = {
            "T_odd_cond": round(d_odd["T"], 2),
            "p_odd_cond": float(f"{d_odd['p']:.3e}"),
            "theta_direct": [round(float(x), 5) for x in th_dir],
            "cos_with_delta": round(stA.vec_cos(th_dir.tolist(), delta.tolist()), 4),
        }

    return {
        "arm_a": name_a,
        "arm_b": name_b,
        "n_a": na,
        "n_b": nb,
        "K_a": Ka,
        "K_b": Kb,
        "theta_a": [round(float(x), 5) for x in fa["theta"]],
        "theta_b": [round(float(x), 5) for x in fb["theta"]],
        "delta_theta": [round(float(x), 5) for x in delta],
        "delta_norm": round(norm_obs, 5),
        "cos_a_b": round(stA.vec_cos(fa["theta"].tolist(), fb["theta"].tolist()), 4),
        "T_diff_cr1_3df": round(T_cr1_3df, 2),
        "df_diff_cr1": df_cr1,
        "p_diff_cr1_3df": float(f"{p_cr1_3df:.3e}"),
        "T_diff_model_3df": round(T_model_obs, 2),
        "perm_mode": perm_mode,
        "n_perms": tot_p,
        "p_perm_3df_norm": round(ge_norm / tot_p, 5),
        "p_perm_3df_wald": round(ge_wald / tot_p, 5),
        "frozen_1df_projections": proj_out,
        "direct_case_vs_ctrl": direct_out,
    }


def load_hwang_meta() -> Dict[str, Dict]:
    stA.guard_path(HWANG_T2_XLSX)
    ns = {
        "s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
        "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
    }
    with zipfile.ZipFile(HWANG_T2_XLSX) as zf:
        sst = [
            "".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"))
            for si in ET.fromstring(zf.read("xl/sharedStrings.xml")).findall("s:si", ns)
        ]
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rmap = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
        for sh in wb.findall(".//s:sheet", ns):
            if sh.attrib["name"] == "meta data":
                target = rmap[sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]]
                if not target.startswith("xl/"):
                    target = "xl/" + target.lstrip("/")
                sroot = ET.fromstring(zf.read(target))
                rows = []
                for r_el in sroot.findall(".//s:sheetData/s:row", ns):
                    rv = {}
                    for c in r_el.findall("s:c", ns):
                        col_idx = 0
                        for ch in re.match(r"[A-Z]+", c.attrib["r"]).group(0):
                            col_idx = col_idx * 26 + (ord(ch) - 64)
                        t = c.attrib.get("t")
                        v = c.find("s:v", ns)
                        val = sst[int(v.text)] if (v is not None and t == "s") else (v.text if v is not None else None)
                        rv[col_idx - 1] = val
                    if rv:
                        rows.append([rv.get(i) for i in range(max(rv.keys()) + 1)])
                hdr = rows[0]
                return {str(r[0]): dict(zip(hdr, r)) for r in rows[1:]}
    raise RuntimeError("Could not find 'meta data' sheet in Supplementary Table 2.xlsx")


def canonical_hwang_arm(row: Dict) -> str:
    """Group clones into exact experimental arms (collapsing -p10-c1/c2/c3 and -p1-c1/c2/c3 into clone replicates
    within their exact Tissue x Gene x Passage/Drug/Dose arm)."""
    grp = str(row["Group"])
    grp = re.sub(r"-c[0-9]+$", "", grp)
    return grp


def evaluate_arm_catalog(
    extracted: Dict,
    arm_names: List[str],
    clone_names: List[str],
    opp: Dict[str, np.ndarray],
    frozen_targets: Dict[str, np.ndarray],
    min_snv: int = 500,
) -> Dict:
    """Run analyze_obs_vs_opp (full + nohp) for every (arm, mut_class) >= min_snv."""
    opp_full = opp["opp_p23_full"]
    opp_nohp = opp["opp_p23_nohp"]

    arm_idx = extracted["arm_idx"]
    clone_idx = extracted["clone_idx"]
    mut_id = extracted["mut_id"]
    tri32 = extracted["tri32"]
    code_p23 = extracted["code_p23"]
    nohp = extracted["nohp"]

    # Sort/group by (arm_idx, mut_id)
    order = np.lexsort((mut_id, arm_idx))
    sa = arm_idx[order]
    sm = mut_id[order]
    sc = clone_idx[order]
    st = tri32[order]
    sp = code_p23[order]
    sn = nohp[order]

    # Find boundaries
    key = sa.astype(np.int64) * 10 + sm.astype(np.int64)
    uniq_k, starts, counts = np.unique(key, return_index=True, return_counts=True)

    results = {}
    muts_index = {}  # (arm_name, mut_class) -> (clone_idx, tri16, code_p23) for causal diffs
    for uk, st_i, cnt in zip(uniq_k, starts, counts):
        ai = int(uk // 10)
        mi = int(uk % 10)
        aname = arm_names[ai]
        mcls = MUT_CLASSES[mi]
        sl = slice(st_i, st_i + cnt)
        c_sub = sc[sl]
        t_sub = st[sl]
        p_sub = sp[sl]
        n_sub = sn[sl]
        pyr_id = 0 if mi < 3 else 1
        t16 = t_sub - pyr_id * 16
        muts_index[(aname, mcls)] = (c_sub, t16, p_sub)

        if int(cnt) < min_snv:
            continue

        obs_f = np.zeros((32, 4, 4), dtype=np.float64)
        np.add.at(obs_f[pyr_id * 16: (pyr_id + 1) * 16].reshape(16, 16), (t16, p_sub), 1.0)
        r_full = stA.analyze_obs_vs_opp(obs_f, opp_full, pyr_id, c_sub, t16, p_sub)

        obs_nh = np.zeros((32, 4, 4), dtype=np.float64)
        if np.any(n_sub):
            np.add.at(obs_nh[pyr_id * 16: (pyr_id + 1) * 16].reshape(16, 16), (t16[n_sub], p_sub[n_sub]), 1.0)
        r_nohp = stA.analyze_obs_vs_opp(obs_nh, opp_nohp, pyr_id) if int(np.sum(n_sub)) >= 100 else {"n_mut": int(np.sum(n_sub))}

        th = r_full["theta_odd_cond"]
        cos_targets = {k: round(stA.vec_cos(th, v.tolist()), 4) for k, v in frozen_targets.items()}

        entry = {
            "arm": aname,
            "mut_class": mcls,
            "n_mut": int(cnt),
            "K_clones": int(len(np.unique(c_sub))),
            "T_odd_cond": r_full["T_odd_cond"],
            "p_odd_cond": r_full["p_odd_cond"],
            "T_odd_cr1": r_full.get("T_odd_cr1"),
            "p_odd_cr1": r_full.get("p_odd_cr1"),
            "K_eff_clones": r_full.get("K_eff_donors"),
            "theta_odd_cond": th,
            "T_odd_nohp": r_nohp.get("T_odd_cond"),
            "n_mut_nohp": r_nohp.get("n_mut"),
            "cos_full_nohp": round(stA.vec_cos(th, r_nohp["theta_odd_cond"]), 4) if "theta_odd_cond" in r_nohp else None,
            "cos_pcawg_dev": cos_targets,
        }
        results[f"{aname}__{mcls}"] = entry

    return {"arms": results, "muts_index": muts_index}


def run_hwang_part(opp_hg38: Dict[str, np.ndarray], frozen_targets: Dict[str, np.ndarray]) -> Dict:
    print("\n=== PART A: Hwang 2025 TK6 & HAP1 Isogenic Knockouts (hg38) ===", flush=True)
    stA.guard_path(HWANG_ZIP)
    meta = load_hwang_meta()

    arm_names: List[str] = []
    arm_to_id: Dict[str, int] = {}
    clone_names: List[str] = []
    by_chrom: Dict[str, List[Tuple[int, int, str, str, int]]] = defaultdict(list)

    n_matched_clones = 0
    n_excluded = 0
    with zipfile.ZipFile(HWANG_ZIP) as zf:
        for n in sorted(zf.namelist()):
            if not n.endswith(".vcf"):
                continue
            stem = os.path.basename(n).replace(".all.pairfilter.pass.2filtered.vcf", "")
            if stem in HWANG_EXCLUDED_SAMPLES:
                n_excluded += 1
                continue
            if stem not in meta:
                continue
            row = meta[stem]
            aname = canonical_hwang_arm(row)
            if aname not in arm_to_id:
                arm_to_id[aname] = len(arm_names)
                arm_names.append(aname)
            ai = arm_to_id[aname]
            ci = len(clone_names)
            clone_names.append(stem)
            n_matched_clones += 1

            seen = set()
            with zf.open(n) as f:
                for raw in f:
                    l = raw.decode("utf-8", "replace")
                    if l.startswith("#"):
                        continue
                    p = l.split("\t", 8)
                    if len(p) < 7 or p[6] != "PASS":
                        continue
                    ch = stA.norm_chrom(p[0])
                    if ch not in AUTOSOMES_CHR:
                        continue
                    ref, alt = p[3].upper(), p[4].upper()
                    if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                        continue
                    pos1 = int(p[1])
                    key = (ch, pos1, ref, alt)
                    if key in seen:
                        continue
                    seen.add(key)
                    by_chrom[ch].append((pos1, ai, ref, alt, ci))

    print(f"[Hwang] Parsed {n_matched_clones} metadata-verified clones (excluded={n_excluded}), autosomal SNVs={sum(len(v) for v in by_chrom.values()):,}", flush=True)
    ext = extract_contexts_streaming_fasta(HG38_FA_GZ, by_chrom, "Hwang2025_hg38")
    cat = evaluate_arm_catalog(ext, arm_names, clone_names, opp_hg38, frozen_targets, min_snv=500)
    muts_idx = cat["muts_index"]

    # Causal KO vs Matched Control comparisons
    # 1) MSH2_<X> + TMZ (160uM, 500uM, 80uM) vs MSH2-TK6 + TMZ (same dose where exact, or 160uM for REV7 80uM)
    causal_contrasts = {}

    def _run_contrast(tag: str, arm_a: str, arm_b: str, mcls: str, pyr_id: int, dose_matched: bool = True) -> None:
        ma = muts_idx.get((arm_a, mcls))
        mb = muts_idx.get((arm_b, mcls))
        if ma is None or mb is None:
            return
        res = compare_two_arms_causal(
            arm_a, arm_b, ma, mb, opp_hg38["opp_p23_full"], pyr_id, frozen_targets, seed=20261206 + len(causal_contrasts)
        )
        res["mut_class"] = mcls
        res["dose_matched"] = dose_matched
        causal_contrasts[tag] = res

    # A) High-power TMZ MSH2 double KOs vs MSH2-TK6-TMZ
    double_kos = [
        "MSH2_REV7", "MSH2_REV1", "MSH2_RAD18",
        "FANCD2_MSH2", "ATAD5_MSH2", "MSH2_MPG",
        "MSH2_ALKBH2", "MSH2_ALKBH3", "MSH2_p53",
    ]
    for ko in double_kos:
        for dose in ("160microM-TMZ", "500microM-TMZ"):
            arm_a = f"{ko}-TK6-{dose}"
            arm_b = f"MSH2-TK6-{dose}"
            dm = True
            if ko == "MSH2_REV7" and dose == "500microM-TMZ":
                # REV7 has 80microM and 160microM; flag 80microM vs MSH2-160microM as non-dose-matched
                arm_a = "MSH2_REV7-TK6-80microM-TMZ"
                arm_b = "MSH2-TK6-160microM-TMZ"
                dm = False
            if ko == "ATAD5_MSH2" and dose == "160microM-TMZ":
                arm_a = "ATAD5_MSH2-TK6-80microM-TMZ"
                dm = False
            if ko == "ATAD5_MSH2" and dose == "500microM-TMZ":
                arm_a = "ATAD5_MSH2-TK6-250microM-TMZ"
                dm = False
            for mcls, pid in (("C>T", 0), ("T>C", 1), ("C>A", 0), ("T>A", 1)):
                _run_contrast(f"{arm_a}__vs__{arm_b}__{mcls}", arm_a, arm_b, mcls, pid, dose_matched=dm)

    # B) MSH2_<X> nodrug vs MSH2-TK6-nodrug (T>C, C>T, C>A)
    for ko in double_kos + ["MSH2_XRCC1"]:
        for mcls, pid in (("T>C", 1), ("C>T", 0), ("C>A", 0)):
            _run_contrast(f"{ko}-TK6-nodrug__vs__MSH2-TK6-nodrug__{mcls}", f"{ko}-TK6-nodrug", "MSH2-TK6-nodrug", mcls, pid)

    # C) MSH2-TK6-nodrug & MSH2-HAP1-nodrug & WT-HAP1 vs WT-TK6
    for arm_a, arm_b, dm in [
        ("MSH2-TK6-nodrug", "WT-TK6-p10", True),
        ("MSH2-HAP1-nodrug", "WT-HAP1-nodrug", True),
        ("MSH2-HAP1-300microM-TMZ", "WT-HAP1-300microM-TMZ", True),
        ("EXO1-TK6-3microM-TMZ", "WT-TK6-5microM-TMZ", False),
        ("XPA-TK6-5microM-TMZ", "WT-TK6-5microM-TMZ", True),
    ]:
        for mcls, pid in (("C>T", 0), ("C>A", 0), ("T>C", 1)):
            _run_contrast(f"{arm_a}__vs__{arm_b}__{mcls}", arm_a, arm_b, mcls, pid, dose_matched=dm)

    # D) TK6 p10 spontaneous TLS KOs (POLHKI, REV1, REV7, XRCC1) vs WT-TK6-p10!
    for ko in ("POLHKI", "REV1", "REV7", "XRCC1"):
        for mcls, pid in (("C>T", 0), ("C>A", 0), ("T>C", 1), ("T>A", 1), ("C>G", 0)):
            _run_contrast(f"{ko}-TK6-p10__vs__WT-TK6-p10__{mcls}", f"{ko}-TK6-p10", "WT-TK6-p10", mcls, pid)

    # E) Negative control: split MSH2-TK6-160microM-TMZ vs MSH2-TK6-500microM-TMZ (same genotype, different TMZ dose)
    #    and WT-TK6-nodrug vs WT-TK6-p10 (low power check) + POLHKI-TK6-p10 vs REV1-TK6-p10 (between-TLS separability!)
    for arm_a, arm_b, mcls, pid in [
        ("MSH2-TK6-160microM-TMZ", "MSH2-TK6-500microM-TMZ", "C>T", 0),
        ("MSH2-TK6-160microM-TMZ", "MSH2-TK6-500microM-TMZ", "T>C", 1),
        ("POLHKI-TK6-p10", "REV1-TK6-p10", "C>A", 0),
        ("POLHKI-TK6-p10", "REV1-TK6-p10", "C>T", 0),
        ("POLHKI-TK6-p10", "REV7-TK6-p10", "C>A", 0),
        ("MSH2_REV7-TK6-160microM-TMZ", "MSH2_REV1-TK6-160microM-TMZ", "C>T", 0),
        ("MSH2_REV7-TK6-160microM-TMZ", "MSH2_RAD18-TK6-160microM-TMZ", "C>T", 0),
        ("MSH2_REV1-TK6-500microM-TMZ", "MSH2_RAD18-TK6-500microM-TMZ", "C>T", 0),
    ]:
        _run_contrast(f"{arm_a}__vs__{arm_b}__{mcls}", arm_a, arm_b, mcls, pid)

    # F) Dose-stratified pooled-dose (160uM + 500uM, K=3+3 vs 3+3 -> 20*20=400 exact dose-stratified perms)
    #    NOTE: MSH2_REV7 only has 80uM and 160uM (no 500uM), so it is EXCLUDED from 160+500uM pooling
    #    to prevent non-exchangeable cross-dose confounding; REV7 is evaluated strictly at matched 160uM.
    def _concat_arms_stratified(
        arm_list_a: List[str], arm_list_b: List[str], mcls: str
    ) -> Optional[Tuple[Tuple[np.ndarray, np.ndarray, np.ndarray], Tuple[np.ndarray, np.ndarray, np.ndarray], List[Tuple[np.ndarray, np.ndarray]]]]:
        parts_a, parts_b, strata_cl = [], [], []
        for aa, ab in zip(arm_list_a, arm_list_b):
            if (aa, mcls) not in muts_idx or (ab, mcls) not in muts_idx:
                return None
            pa = muts_idx[(aa, mcls)]
            pb = muts_idx[(ab, mcls)]
            parts_a.append(pa)
            parts_b.append(pb)
            strata_cl.append((np.unique(pa[0]), np.unique(pb[0])))
        ma = (np.concatenate([p[0] for p in parts_a]), np.concatenate([p[1] for p in parts_a]), np.concatenate([p[2] for p in parts_a]))
        mb = (np.concatenate([p[0] for p in parts_b]), np.concatenate([p[1] for p in parts_b]), np.concatenate([p[2] for p in parts_b]))
        return ma, mb, strata_cl

    msh2_doses = ["MSH2-TK6-160microM-TMZ", "MSH2-TK6-500microM-TMZ"]
    for ko in ("MSH2_REV1", "MSH2_RAD18", "FANCD2_MSH2", "MSH2_MPG", "MSH2_p53"):
        ko_doses = [f"{ko}-TK6-160microM-TMZ", f"{ko}-TK6-500microM-TMZ"]
        pooled = _concat_arms_stratified(ko_doses, msh2_doses, "C>T")
        if pooled is not None:
            ma, mb, strata_cl = pooled
            res = compare_two_arms_causal(
                f"{ko}-TK6-TMZ_pooled", "MSH2-TK6-TMZ_pooled", ma, mb,
                opp_hg38["opp_p23_full"], 0, frozen_targets,
                seed=20261206 + len(causal_contrasts), strata_clones=strata_cl
            )
            res["mut_class"] = "C>T"
            res["dose_matched"] = True
            causal_contrasts[f"{ko}-TK6-TMZ_pooled__vs__MSH2-TK6-TMZ_pooled__C>T"] = res

    # Print highlights
    print("\n[Hwang] Top single-arm RC-odd signals (N >= 1,000 & T_odd_cond >= 16.27):", flush=True)
    for k, v in sorted(cat["arms"].items(), key=lambda kv: -kv[1]["T_odd_cond"]):
        if v["n_mut"] >= 1000 and v["T_odd_cond"] >= 16.27:
            best_sig = max(v["cos_pcawg_dev"].items(), key=lambda kv: abs(kv[1]))
            print(
                f"  {k:44s} N={v['n_mut']:7d} K={v['K_clones']} T_cond={v['T_odd_cond']:7.1f} "
                f"T_cr1={str(v['T_odd_cr1']):>6s} T_nohp={str(v['T_odd_nohp']):>6s} cos_nh={str(v['cos_full_nohp']):>7s} | "
                f"best_PCAWG={best_sig[0]} ({best_sig[1]:+.3f})",
                flush=True,
            )

    print("\n[Hwang] Causal KO vs CTRL contrasts (T_cr1_3df >= 12 or p_perm_3df_wald <= 0.10):", flush=True)
    for tag, v in sorted(causal_contrasts.items(), key=lambda kv: (kv[1].get("p_perm_3df_wald", 1.0), -kv[1].get("T_diff_cr1_3df", 0.0))):
        if v.get("skipped"):
            continue
        if v["T_diff_cr1_3df"] >= 12.0 or v["p_perm_3df_wald"] <= 0.10:
            dir_t = v["direct_case_vs_ctrl"]["T_odd_cond"] if v["direct_case_vs_ctrl"] else None
            print(
                f"  {tag:62s} Na={v['n_a']:6d} Nb={v['n_b']:6d} | "
                f"||d||={v['delta_norm']:.4f} T_cr1={v['T_diff_cr1_3df']:6.1f} p_cr1={v['p_diff_cr1_3df']:.2e} "
                f"p_perm_wald={v['p_perm_3df_wald']:.4f} ({v['perm_mode']}) dir_T={dir_t}",
                flush=True,
            )

    return {
        "ref_check": ext["ref_check"],
        "n_clones_parsed": n_matched_clones,
        "excluded_samples": sorted(HWANG_EXCLUDED_SAMPLES),
        "arms": cat["arms"],
        "causal_contrasts": causal_contrasts,
    }


def parse_kucab_decode() -> Dict[str, str]:
    stA.guard_path(KUCAB_README)
    decode = {}
    in_tbl = False
    with KUCAB_README.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("Sample.Name\tTreatment"):
                in_tbl = True
                continue
            if in_tbl and s:
                parts = s.split("\t")
                if len(parts) >= 2:
                    decode[parts[0].strip()] = parts[1].strip()
    return decode


def kucab_agent_name(treatment: str) -> str:
    if "Control" in treatment:
        return "Control_All"
    # Strip dose in parentheses, preserve + S9 / HS9 or collapse to base chemical
    base = re.sub(r"\s*\([^)]*\)", "", treatment).replace(" + S9", "").replace(" + HS9", "").strip()
    return base


def run_kucab_part(opp_hg19: Dict[str, np.ndarray], frozen_targets: Dict[str, np.ndarray]) -> Dict:
    print("\n=== PART B: Kucab 2019 Human iPSC Mutagen Subclones (hg19) ===", flush=True)
    stA.guard_path(KUCAB_SUBS)
    decode = parse_kucab_decode()

    # Build TWO arm sets simultaneously: per exact treatment (Sample.Name -> Treatment) AND pooled by chemical agent
    arm_names: List[str] = []
    arm_to_id: Dict[str, int] = {}
    clone_names: List[str] = []
    clone_to_id: Dict[str, int] = {}
    by_chrom: Dict[str, List[Tuple[int, int, str, str, int]]] = defaultdict(list)

    def _get_arm(nm: str) -> int:
        if nm not in arm_to_id:
            arm_to_id[nm] = len(arm_names)
            arm_names.append(nm)
        return arm_to_id[nm]

    def _get_clone(nm: str) -> int:
        if nm not in clone_to_id:
            clone_to_id[nm] = len(clone_names)
            clone_names.append(nm)
        return clone_to_id[nm]

    seen_per_sample = set()
    n_rows = 0
    ctx_match = 0
    ctx_tot = 0
    with KUCAB_SUBS.open("r", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        idx_subclone = hdr.index("Sample")
        idx_sname = hdr.index("Sample.Name")
        idx_chr = hdr.index("Chrom")
        idx_pos = hdr.index("Pos")
        idx_ref = hdr.index("Ref")
        idx_alt = hdr.index("Alt")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= idx_sname:
                continue
            ch = stA.norm_chrom(p[idx_chr])
            if ch not in AUTOSOMES_CHR:
                continue
            ref, alt = p[idx_ref].upper(), p[idx_alt].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            pos1 = int(p[idx_pos])
            subclone = p[idx_subclone].strip()
            sname = p[idx_sname].strip()
            dedup_k = (subclone, ch, pos1, ref, alt)
            if dedup_k in seen_per_sample:
                continue
            seen_per_sample.add(dedup_k)
            n_rows += 1

            treat = decode.get(sname, sname)
            agent = kucab_agent_name(treat)
            ci = _get_clone(subclone)

            # Register in individual Sample.Name arm AND pooled agent arm
            ai_indiv = _get_arm(f"SN:{sname}:{treat}")
            ai_agent = _get_arm(f"AGENT:{agent}")
            by_chrom[ch].append((pos1, ai_indiv, ref, alt, ci))
            if f"AGENT:{agent}" != f"SN:{sname}:{treat}":
                by_chrom[ch].append((pos1, ai_agent, ref, alt, ci))

    print(f"[Kucab] Unique autosomal subclone SNVs={n_rows:,} across {len(clone_names)} subclones", flush=True)
    ext = extract_contexts_streaming_fasta(HG19_FA_GZ, by_chrom, "Kucab2019_hg19")
    cat = evaluate_arm_catalog(ext, arm_names, clone_names, opp_hg19, frozen_targets, min_snv=800)

    # Filter significant / well-powered Kucab arms for pairwise cosine diversity check
    sig_vecs = {}
    print("\n[Kucab] Arms with N >= 800 SNVs in a substitution class:", flush=True)
    for k, v in sorted(cat["arms"].items(), key=lambda kv: -kv[1]["T_odd_cond"]):
        best_sig = max(v["cos_pcawg_dev"].items(), key=lambda kv: abs(kv[1]))
        print(
            f"  {k:52s} N={v['n_mut']:5d} K={v['K_clones']:2d} T_cond={v['T_odd_cond']:7.1f} (p={v['p_odd_cond']:.1e}) "
            f"T_cr1={str(v['T_odd_cr1']):>6s} T_nohp={str(v['T_odd_nohp']):>6s} cos_nh={str(v['cos_full_nohp']):>7s} | "
            f"best_PCAWG={best_sig[0]} ({best_sig[1]:+.3f})",
            flush=True,
        )
        if k.startswith("AGENT:") and v["n_mut"] >= 1500 and v["T_odd_cond"] >= 16.27:
            sig_vecs[k] = v["theta_odd_cond"]

    pairwise_abs_cos = []
    keys = sorted(sig_vecs.keys())
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            pairwise_abs_cos.append(abs(stA.vec_cos(sig_vecs[keys[i]], sig_vecs[keys[j]])))

    diversity = None
    if pairwise_abs_cos:
        diversity = {
            "n_agent_arms": len(keys),
            "arms": keys,
            "median_abs_cos": round(float(np.median(pairwise_abs_cos)), 4),
            "min_abs_cos": round(float(np.min(pairwise_abs_cos)), 4),
            "max_abs_cos": round(float(np.max(pairwise_abs_cos)), 4),
        }
        print(f"[Kucab] Agent pairwise diversity (N={len(keys)} arms): {diversity}", flush=True)

    return {
        "ref_check": ext["ref_check"],
        "n_unique_snvs": n_rows,
        "arms": cat["arms"],
        "agent_diversity": diversity,
    }


def run_zou_part(opp_hg19: Dict[str, np.ndarray], frozen_targets: Dict[str, np.ndarray]) -> Dict:
    print("\n=== PART C: Auxiliary Zou 2021 hiPSC Knockouts (hg19) ===", flush=True)
    stA.guard_path(ZOU_SUBS)
    arm_names: List[str] = []
    arm_to_id: Dict[str, int] = {}
    clone_names: List[str] = []
    clone_to_id: Dict[str, int] = {}
    by_chrom: Dict[str, List[Tuple[int, int, str, str, int]]] = defaultdict(list)

    seen = set()
    n_rows = 0
    with ZOU_SUBS.open("r", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        i_smp = hdr.index("Sample")
        i_gene = hdr.index("Ko_gene")
        i_chr = hdr.index("Chrom")
        i_pos = hdr.index("Pos")
        i_ref = hdr.index("Ref")
        i_alt = hdr.index("Alt")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(i_smp, i_gene, i_chr, i_pos, i_ref, i_alt):
                continue
            ch = stA.norm_chrom(p[i_chr])
            if ch not in AUTOSOMES_CHR:
                continue
            ref, alt = p[i_ref].upper(), p[i_alt].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            pos1 = int(p[i_pos])
            smp = p[i_smp].strip()
            gene = p[i_gene].strip()
            dk = (smp, ch, pos1, ref, alt)
            if dk in seen:
                continue
            seen.add(dk)
            n_rows += 1
            if gene not in arm_to_id:
                arm_to_id[gene] = len(arm_names)
                arm_names.append(gene)
            if smp not in clone_to_id:
                clone_to_id[smp] = len(clone_names)
                clone_names.append(smp)
            by_chrom[ch].append((pos1, arm_to_id[gene], ref, alt, clone_to_id[smp]))

    ext = extract_contexts_streaming_fasta(HG19_FA_GZ, by_chrom, "Zou2021_hg19")
    cat = evaluate_arm_catalog(ext, arm_names, clone_names, opp_hg19, frozen_targets, min_snv=600)
    muts_idx = cat["muts_index"]

    # Causal MMR / OGG1 vs ATP2B4 (neutral background control gene in Zou 2021)
    contrasts = {}
    for gene, mcls, pid in [
        ("OGG1", "C>A", 0),
        ("MSH6", "C>T", 0),
        ("MSH6", "T>C", 1),
        ("MSH6", "C>A", 0),
        ("MLH1", "C>T", 0),
        ("MLH1", "T>C", 1),
        ("MSH2", "C>T", 0),
        ("MSH2", "T>C", 1),
        ("PMS2", "C>T", 0),
        ("PMS2", "T>C", 1),
        ("EXO1", "C>T", 0),
    ]:
        ma = muts_idx.get((gene, mcls))
        mb = muts_idx.get(("ATP2B4", mcls))
        if ma is not None and mb is not None:
            contrasts[f"{gene}_vs_ATP2B4__{mcls}"] = compare_two_arms_causal(
                gene, "ATP2B4", ma, mb, opp_hg19["opp_p23_full"], pid, frozen_targets
            )

    print("[Zou 2021] Arms with N >= 600 SNVs:", flush=True)
    for k, v in sorted(cat["arms"].items(), key=lambda kv: -kv[1]["T_odd_cond"]):
        best_sig = max(v["cos_pcawg_dev"].items(), key=lambda kv: abs(kv[1]))
        print(
            f"  {k:24s} N={v['n_mut']:5d} K={v['K_clones']} T_cond={v['T_odd_cond']:7.1f} (p={v['p_odd_cond']:.1e}) "
            f"T_cr1={str(v['T_odd_cr1']):>6s} T_nohp={str(v['T_odd_nohp']):>6s} | best_PCAWG={best_sig[0]} ({best_sig[1]:+.3f})",
            flush=True,
        )

    return {
        "ref_check": ext["ref_check"],
        "arms": cat["arms"],
        "contrasts_vs_ATP2B4": contrasts,
    }


def main() -> None:
    t0 = time.time()
    print("=== WEFT-PolBar (Track 11 / F01) Stage B: Causal Isogenic KOs & Mutagens ===", flush=True)

    # 1. Load frozen PCAWG DEV targets from Stage A JSON
    with STAGE_A_JSON.open("r", encoding="utf-8") as f:
        stA_res = json.load(f)
    atlas = stA_res["pcawg_dev_atlas"]["atlas"]
    target_names = [
        "SBS17b T>G", "SBS7a C>T", "SBS17a T>C", "SBS13 C>G",
        "SBS40 C>A", "SBS2 C>T", "SBS5 T>G", "SBS40 T>G",
        "SBS18 C>A", "SBS5 C>A", "SBS5 C>G", "SBS5 C>T",
        "SBS22 T>A", "SBS36 C>A", "SBS4 C>A", "SBS6 C>T", "SBS15 C>T", "SBS26 T>C",
    ]
    frozen_targets: Dict[str, np.ndarray] = {}
    for k in target_names:
        if k in atlas:
            vec = np.asarray(atlas[k]["opp_norm_full"]["theta_odd_cond"], dtype=np.float64)
            nrm = np.linalg.norm(vec)
            if nrm > 1e-12:
                frozen_targets[k] = vec / nrm
    print(f"[Frozen] Loaded {len(frozen_targets)} PCAWG DEV unit RC-odd targets.", flush=True)

    # 2. Exact genome opportunity tables
    opp_hg19 = stA.build_hg19_opp_tables()
    opp_hg38 = build_hg38_opp_tables()

    # 3. Run Parts A, B, C
    hwang_res = run_hwang_part(opp_hg38, frozen_targets)
    kucab_res = run_kucab_part(opp_hg19, frozen_targets)
    zou_res = run_zou_part(opp_hg19, frozen_targets)

    out = {
        "track": "11_weft_polbar (F01)",
        "stage": "Stage B — Hwang 2025 KOs, Kucab 2019 Mutagens, Zou 2021 Auxiliary KOs",
        "elapsed_sec": round(time.time() - t0, 1),
        "frozen_targets": {k: [round(float(x), 5) for x in v] for k, v in frozen_targets.items()},
        "hwang2025_hg38": hwang_res,
        "kucab2019_hg19": kucab_res,
        "zou2021_hg19": zou_res,
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n[DONE] Stage B saved -> {OUT_JSON} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

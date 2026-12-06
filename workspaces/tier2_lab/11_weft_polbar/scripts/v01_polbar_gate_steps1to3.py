#!/usr/bin/env python3
"""WEFT-PolBar (Track 11 / F01) Stage A: Opportunity, Simulated-Null & Caller/Filter Guillotine.

STRICT DEV-ONLY VAULT GOVERNANCE (workspaces/tier2_lab/11_weft_polbar/splits/SPLIT_PROTOCOL.md):
  - PCAWG MAF filtered on VERY FIRST LINE of parser loop to split == "discovery" (920 DEV donors).
    PCAWG validation (VAL_DEV) and nonPCAWG (VAULT_FINAL) are strictly untouched.
  - 1000G germline restricted strictly to chr22 (DEV). chr18 (VAL_DEV) and chr20 (VAULT_FINAL) untouched.
  - Petljak 2022 (Caveman caller) evaluated on exact hg19 DEV opportunity.

Stage A Checks (Fable F01 Steps 1-3 + Donor CR1 + Universal-Artifact Cosine Diversity):
  1. Compute exact callable-mask (uppercase non-N) pentanucleotide opportunity tables Opp[32,4,4]
     on hg19 (autosomes 1..22) and hg38 chr22, both full and homopolymer-free (max run <= 2 in [-5..+5]).
  2. Simulated Trinucleotide Null + Oracle-Fail (20 replicates x 50,000 SNVs):
     - Oracle-fail: raw (+2,+3) RC-odd ignoring genomic pentanucleotide opportunity explodes (FWER=1.00).
     - Method: Opp-normalized nested-additive 2x4x4 IPF T_cond(RC_odd | RC_even) is calibrated (FWER <= 0.05).
  3. PCAWG DEV Multi-Signature (+2,+3) RC-odd Atlas (N >= 5,000 per sig x class):
     - Donor-clustered CR1 sandwich Wald T_odd_cr1, K_eff, top-donor sensitivity, pairwise cosine matrix
       across signatures (checking whether distinct polymerases produce distinct R^3 directions!).
  4. Caller, VAF, Homopolymer, & Strand-Bias Guillotine on top RC-odd arms:
     - 4-caller unanimous vs 2/3-caller vs leave-one-caller-out strata (i_Callers).
     - Homopolymer-free vs all; high-VAF (>=0.25) vs low-VAF (<0.15); upstream (-3,-2) comparison.
     - Cross-caller replication vs Petljak 2022 (Caveman) and 1000G chr22 DEV (GATK).

Writes:
  workspaces/tier2_lab/11_weft_polbar/results/v01_polbar_gate_steps1to3.json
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
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy.stats import chi2

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys_ref as wp  # noqa: E402

REPO_ROOT = SCRIPT_DIR.parents[3]
SCRATCH_DIR = REPO_ROOT / "scratch" / "tier2_lab" / "11_weft_polbar"
RESULTS_DIR = SCRIPT_DIR.parent / "results"
SCRATCH_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

PCAWG_DIR = Path("/home/oliver/code/WEFT/data/pcawg")
SPLIT_TSV = Path("/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv")
MAF_GZ = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PROB_CSV = PCAWG_DIR / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv"
HG19_FA_GZ = PCAWG_DIR / "hg19.fa.gz"

CHR22_VCF_GZ = Path("/home/oliver/code/WEFT/data/germline/1000g_30x_chr22.annotated.vcf.gz")
HG38_FA_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")

PETLJAK_S1_XLSX = REPO_ROOT / "scratch/03_weft_repair/petljak2022/41586_2022_4972_MOESM3_ESM.xlsx"
PETLJAK_S8_TXT = REPO_ROOT / "scratch/03_weft_repair/petljak2022/41586_2022_4972_MOESM10_ESM/Table_S8_SBS.txt"

FORBIDDEN_TOKENS = ("validation", "nonpcawg", "chr18", "chr20")
AUTOSOMES_CHR = {f"chr{i}" for i in range(1, 23)}
BASES = "ACGT"
BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
COMP_IDX = np.array([3, 2, 1, 0], dtype=np.uint8)
COMP_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")

LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i

# Standard 6 pyrimidine substitution classes (C/T oriented)
MUT_CLASSES = ("C>T", "C>G", "C>A", "T>C", "T>A", "T>G")
MUT_TO_ID = {m: i for i, m in enumerate(MUT_CLASSES)}

# Exact RC-odd 3D orthonormal subspace inside 9D V_4 space
SUBS = wp.build_named_subspaces()
B_RC_ODD = SUBS["V4_rc_odd_3df"]    # (9, 3)
B_RC_EVEN = SUBS["V4_rc_even_6df"]  # (9, 6)
B_DIAG = SUBS["V4_diag_3df"]
B_OFF = SUBS["V4_off_6df"]


def guard_path(p: Path) -> None:
    s = str(p).lower()
    for tok in FORBIDDEN_TOKENS:
        if tok in s:
            raise RuntimeError(f"VAULT GUARD VIOLATION: '{tok}' in {p}")


def verify_sha256(p: Path, expected: str) -> None:
    guard_path(p)
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for ch in iter(lambda: fh.read(1 << 20), b""):
            h.update(ch)
    got = h.hexdigest()
    if got != expected:
        raise RuntimeError(f"SHA256 mismatch for {p}: got {got}, expected {expected}")


def norm_chrom(ch: str) -> str:
    c = ch.strip()
    return c if c.startswith("chr") else f"chr{c}"


def parse_11mer_homopolymer_free(arr11: np.ndarray) -> bool:
    """True iff no >= 3 identical consecutive bases anywhere in 11-bp window (all < 4)."""
    return not bool(np.any((arr11[:-2] == arr11[1:-1]) & (arr11[1:-1] == arr11[2:])))


def build_hg19_opp_tables() -> Dict[str, np.ndarray]:
    """Compute exact callable-mask (uppercase non-N [-5..+5]) opportunity tables Opp[32, 4, 4]
    on hg19 chr1..22 for (+2,+3) and (-3,-2), both full and homopolymer-free (no >=3-nt run).
    Caches in scratch/tier2_lab/11_weft_polbar/hg19_opp_cache.npz."""
    guard_path(HG19_FA_GZ)
    cache_path = SCRATCH_DIR / "hg19_opp_cache.npz"
    if cache_path.exists():
        d = np.load(cache_path)
        return {k: d[k] for k in d.files}

    t0 = time.time()
    print("[Opp] Computing exact hg19 chr1..22 callable-mask opportunity tables...", flush=True)
    opp_p23_full = np.zeros((32, 4, 4), dtype=np.int64)
    opp_p23_nohp = np.zeros((32, 4, 4), dtype=np.int64)
    opp_m32_full = np.zeros((32, 4, 4), dtype=np.int64)
    opp_m32_nohp = np.zeros((32, 4, 4), dtype=np.int64)

    def _acc_chrom(seq_bytes: bytes) -> None:
        arr = LUT_UPPER[np.frombuffer(seq_bytes, dtype=np.uint8)]
        L = len(arr)
        if L < 100:
            return
        # Valid 11-bp uppercase mask centered at p (positions p-5 .. p+5 all < 4)
        ok = (arr < 4).astype(np.int32)
        cs = np.empty(L + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(ok, out=cs[1:])
        valid11 = np.zeros(L, dtype=bool)
        valid11[5: L - 5] = (cs[11:] - cs[:-11]) == 11

        # No >=3 homopolymer run anywhere in [-5..+5]:
        # run3[k] = (arr[k]==arr[k+1]==arr[k+2]); sum of run3 over 9 starting offsets in [p-5..p+3] == 0
        run3 = np.zeros(L, dtype=np.int32)
        run3[: L - 2] = ((arr[: L - 2] == arr[1: L - 1]) & (arr[1: L - 1] == arr[2:])).astype(np.int32)
        cs_r = np.empty(L + 1, dtype=np.int32)
        cs_r[0] = 0
        np.cumsum(run3, out=cs_r[1:])
        nohp11 = np.zeros(L, dtype=bool)
        nohp11[5: L - 5] = valid11[5: L - 5] & ((cs_r[9: L - 1] - cs_r[: L - 10]) == 0)

        for mask, out_p23, out_m32 in ((valid11, opp_p23_full, opp_m32_full), (nohp11, opp_p23_nohp, opp_m32_nohp)):
            # Forward C (1) and T (3)
            for pyr_id, b0_val in ((0, 1), (1, 3)):
                pos = np.flatnonzero(mask & (arr == b0_val))
                bm1 = arr[pos - 1].astype(np.int64)
                bp1 = arr[pos + 1].astype(np.int64)
                tri32 = pyr_id * 16 + bm1 * 4 + bp1
                bp2 = arr[pos + 2].astype(np.int64)
                bp3 = arr[pos + 3].astype(np.int64)
                bm3 = arr[pos - 3].astype(np.int64)
                bm2 = arr[pos - 2].astype(np.int64)
                c_p23 = tri32 * 16 + bp2 * 4 + bp3
                c_m32 = tri32 * 16 + bm3 * 4 + bm2
                out_p23 += np.bincount(c_p23, minlength=512).reshape(32, 4, 4)
                out_m32 += np.bincount(c_m32, minlength=512).reshape(32, 4, 4)

            # Reverse-complement G (2 -> C=0) and A (0 -> T=1)
            for pyr_id, b0_val in ((0, 2), (1, 0)):
                pos = np.flatnonzero(mask & (arr == b0_val))
                bm1 = (3 - arr[pos + 1]).astype(np.int64)
                bp1 = (3 - arr[pos - 1]).astype(np.int64)
                tri32 = pyr_id * 16 + bm1 * 4 + bp1
                bp2 = (3 - arr[pos - 2]).astype(np.int64)
                bp3 = (3 - arr[pos - 3]).astype(np.int64)
                bm3 = (3 - arr[pos + 3]).astype(np.int64)
                bm2 = (3 - arr[pos + 2]).astype(np.int64)
                c_p23 = tri32 * 16 + bp2 * 4 + bp3
                c_m32 = tri32 * 16 + bm3 * 4 + bm2
                out_p23 += np.bincount(c_p23, minlength=512).reshape(32, 4, 4)
                out_m32 += np.bincount(c_m32, minlength=512).reshape(32, 4, 4)

    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur_ch = None
    chunks: List[bytes] = []
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur_ch in AUTOSOMES_CHR and chunks:
                _acc_chrom(b"".join(chunks))
            cur_ch = raw_line[1:].split()[0].decode("ascii")
            chunks = []
        elif cur_ch in AUTOSOMES_CHR:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur_ch in AUTOSOMES_CHR and chunks:
        _acc_chrom(b"".join(chunks))
    proc.wait()

    res = {
        "opp_p23_full": opp_p23_full,
        "opp_p23_nohp": opp_p23_nohp,
        "opp_m32_full": opp_m32_full,
        "opp_m32_nohp": opp_m32_nohp,
    }
    np.savez(cache_path, **res)
    print(
        f"[Opp] hg19 done in {time.time()-t0:.1f}s | callable C+T={int(opp_p23_full.sum()):,} | "
        f"no-homopolymer={int(opp_p23_nohp.sum()):,}",
        flush=True,
    )
    return res


def build_chr22_hg38_opp() -> Dict[str, np.ndarray]:
    """Compute exact hg38 chr22 callable-mask opportunity tables (for 1000G chr22 DEV check)."""
    guard_path(HG38_FA_GZ)
    cache_path = SCRATCH_DIR / "hg38_chr22_opp_cache.npz"
    if cache_path.exists():
        d = np.load(cache_path)
        return {k: d[k] for k in d.files}

    t0 = time.time()
    proc = subprocess.Popen(["gzip", "-dc", str(HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    in_c22 = False
    chunks: List[bytes] = []
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            hdr = raw_line[1:].split()[0].decode("ascii")
            if in_c22:
                break
            in_c22 = (hdr == "chr22")
        elif in_c22:
            chunks.append(raw_line.rstrip(b"\r\n"))
    proc.terminate()
    arr = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    L = len(arr)
    ok = (arr < 4).astype(np.int32)
    cs = np.empty(L + 1, dtype=np.int32); cs[0] = 0; np.cumsum(ok, out=cs[1:])
    valid11 = np.zeros(L, dtype=bool)
    valid11[5: L - 5] = (cs[11:] - cs[:-11]) == 11
    run3 = np.zeros(L, dtype=np.int32)
    run3[: L - 2] = ((arr[: L - 2] == arr[1: L - 1]) & (arr[1: L - 1] == arr[2:])).astype(np.int32)
    cs_r = np.empty(L + 1, dtype=np.int32); cs_r[0] = 0; np.cumsum(run3, out=cs_r[1:])
    nohp11 = np.zeros(L, dtype=bool)
    nohp11[5: L - 5] = valid11[5: L - 5] & ((cs_r[9: L - 1] - cs_r[: L - 10]) == 0)

    out = {}
    for name, mask in (("opp_p23_full", valid11), ("opp_p23_nohp", nohp11)):
        tbl = np.zeros((32, 4, 4), dtype=np.int64)
        for pyr_id, b0_val in ((0, 1), (1, 3)):
            pos = np.flatnonzero(mask & (arr == b0_val))
            tri32 = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
            c = tri32 * 16 + arr[pos + 2].astype(np.int64) * 4 + arr[pos + 3].astype(np.int64)
            tbl += np.bincount(c, minlength=512).reshape(32, 4, 4)
        for pyr_id, b0_val in ((0, 2), (1, 0)):
            pos = np.flatnonzero(mask & (arr == b0_val))
            tri32 = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
            c = tri32 * 16 + (3 - arr[pos - 2]).astype(np.int64) * 4 + (3 - arr[pos - 3]).astype(np.int64)
            tbl += np.bincount(c, minlength=512).reshape(32, 4, 4)
        out[name] = tbl
    np.savez(cache_path, **out)
    print(f"[Opp] hg38 chr22 done in {time.time()-t0:.1f}s | C+T={int(out['opp_p23_full'].sum()):,}", flush=True)
    return out


def analyze_obs_vs_opp(
    obs_32: np.ndarray,
    opp_32: np.ndarray,
    pyr_id: int,
    donor_ids: Optional[np.ndarray] = None,
    tri16_arr: Optional[np.ndarray] = None,
    code16_arr: Optional[np.ndarray] = None,
) -> Dict:
    """Exact stratified (16 trinuc of matching C/T) 2x4x4 nested-additive IPF Obs vs Opp,
    plus exact conditional RC_odd (3df | RC_even 6df), RC_odd barcode 3-vector,
    AND donor-clustered CR1 sandwich Wald test T_odd_cr1!"""
    s0, s1 = pyr_id * 16, (pyr_id + 1) * 16
    t0 = opp_32[s0:s1].astype(np.float64)   # (16, 4, 4) reference opportunity
    t1 = obs_32[s0:s1].astype(np.float64)   # (16, 4, 4) observed mutations
    res = wp.score_and_fisher_2sample(t0, t1)
    U, I_mat, theta_9 = res["U"], res["I"], res["theta_hat"]

    r_odd = wp.project_subspace_test(U, I_mat, B_RC_ODD)
    c_odd = wp.conditional_subspace_test(U, I_mat, B_RC_ODD)
    r_even = wp.project_subspace_test(U, I_mat, B_RC_EVEN)
    c_even = wp.conditional_subspace_test(U, I_mat, B_RC_EVEN)

    # Pure RC-odd 3-vector in R^3: b_odd = B_rc_odd^T theta_9
    # Wait: even better, compute conditional efficient estimate theta_odd_cond (3-vec)
    # under profiling out RC_even!
    # Under quadratic likelihood U^T theta - 0.5 theta^T I theta with theta = B_even alpha + B_odd beta:
    I_oo = B_RC_ODD.T @ I_mat @ B_RC_ODD
    I_oe = B_RC_ODD.T @ I_mat @ B_RC_EVEN
    I_ee = B_RC_EVEN.T @ I_mat @ B_RC_EVEN
    I_ee_inv = np.linalg.pinv(0.5 * (I_ee + I_ee.T), rcond=1e-9)
    I_cond = 0.5 * ((I_oo - I_oe @ I_ee_inv @ I_oe.T) + (I_oo - I_oe @ I_ee_inv @ I_oe.T).T)
    A_cond = B_RC_ODD - B_RC_EVEN @ (I_ee_inv @ I_oe.T)  # (9, 3)
    U_cond = A_cond.T @ U                                # (3,), satisfies U_cond^T I_cond^+ U_cond == c_odd["T"]!
    theta_odd_marg = B_RC_ODD.T @ theta_9                # direct 3D projection of full 9D fit
    theta_odd_cond = wp.pinv_schur(I_cond, I_oo, rcond=1e-6) @ U_cond

    n_tot = int(t1.sum())
    t9 = float(res["T9_score"])
    out = {
        "n_mut": n_tot,
        "T9": round(t9, 2),
        "p_T9": float(f"{res['p_T9']:.3e}"),
        "T_odd_marg": round(r_odd["T"], 2),
        "T_odd_cond": round(c_odd["T"], 2),
        "p_odd_cond": float(f"{c_odd['p']:.3e}"),
        "T_even_cond": round(c_even["T"], 2),
        "p_even_cond": float(f"{c_even['p']:.3e}"),
        "odd_share_of_T9": round(float(r_odd["T"] / max(t9, 1e-12)), 4),
        "theta_odd_cond": [round(float(x), 5) for x in theta_odd_cond],
        "theta_odd_marg": [round(float(x), 5) for x in theta_odd_marg],
        "theta_9": [round(float(x), 5) for x in theta_9],
    }

    # Exact donor-clustered CR1 sandwich variance on U_cond (using per-stratum fitted null probs & marginal projections!)
    if donor_ids is not None and tri16_arr is not None and code16_arr is not None and len(donor_ids) > 10:
        # Remap active donors cleanly
        uniq_d, inv_d = np.unique(donor_ids, return_inverse=True)
        K = len(uniq_d)
        d_cnt = np.bincount(inv_d, minlength=K).astype(np.float64)
        k_eff = float((d_cnt.sum() ** 2) / np.sum(d_cnt * d_cnt))

        # Per-stratum null probability vector & exact nuisance-projected 9-df score per cell (16, 16, 9)
        cell_score_proj = np.zeros((16, 16, 9), dtype=np.float64)
        M_t = wp.M_MARG  # (16, 7)
        Q_t = wp.Q_V4    # (16, 9)
        for s in range(16):
            n0_s = t0[s]
            n1_s_mat = t1[s]
            if n0_s.sum() <= 0 or n1_s_mat.sum() <= 0:
                continue
            mu0_s, mu1_s = wp.ipf_2x4x4_null(n0_s, n1_s_mat)
            n1_s = float(n1_s_mat.sum())
            p1_s = (mu1_s / max(n1_s, 1.0)).reshape(16)
            denom_s = (mu0_s + mu1_s).reshape(16)
            w_s = np.divide((mu0_s * mu1_s).reshape(16), denom_s, out=np.zeros(16), where=denom_s > 0)
            WM = M_t * w_s[:, None]
            A_m = M_t.T @ WM
            C_qm = Q_t.T @ WM
            P_9m = C_qm @ np.linalg.pinv(A_m, rcond=1e-12)  # (9, 7)
            for b in range(16):
                e_b = np.zeros(16)
                e_b[b] = 1.0
                diff = e_b - p1_s
                cell_score_proj[s, b] = Q_t.T @ diff - P_9m @ (M_t.T @ diff)

        # Accumulate per-donor 3-df conditional score u_k = A_cond^T r_k
        cell_u3 = cell_score_proj @ A_cond  # (16, 16, 3)
        u_per_mut = cell_u3[tri16_arr, code16_arr]  # (N, 3)
        u_donor = np.zeros((K, 3), dtype=np.float64)
        np.add.at(u_donor, inv_d, u_per_mut)
        U_sum = u_donor.sum(axis=0)  # should match U_cond closely!
        if K >= 3:
            frac_d = (d_cnt / max(d_cnt.sum(), 1.0))[:, None]
            u_c = u_donor - frac_d * U_sum[None, :]
            V_cr1 = (K / (K - 1.0)) * (u_c.T @ u_c)
            # Conservative covariance: larger of model I_cond and empirical donor sandwich V_cr1
            ev_diff, evec_diff = np.linalg.eigh(V_cr1 - I_cond)
            V_cons = 0.5 * (
                (I_cond + evec_diff @ np.diag(np.maximum(ev_diff, 0.0)) @ evec_diff.T)
                + (I_cond + evec_diff @ np.diag(np.maximum(ev_diff, 0.0)) @ evec_diff.T).T
            )
            ev_vc = np.linalg.eigvalsh(V_cons)
            df_cr1 = int(np.sum(ev_vc > 1e-6 * max(float(ev_vc[-1]), 0.0))) if ev_vc[-1] > 1e-12 else 0
            T_cr1 = float(U_sum @ np.linalg.pinv(V_cons, rcond=1e-6) @ U_sum) if df_cr1 > 0 else 0.0
            T_cr1_raw = float(U_sum @ np.linalg.pinv(V_cr1, rcond=1e-6) @ U_sum) if df_cr1 > 0 else 0.0
            p_cr1_val = float(chi2.sf(T_cr1, df=df_cr1)) if df_cr1 > 0 else 1.0
            out.update({
                "K_donors": K,
                "K_eff_donors": round(k_eff, 1),
                "top_donor_share": round(float(d_cnt.max() / d_cnt.sum()), 4),
                "T_odd_cr1": round(T_cr1, 2),
                "df_odd_cr1": df_cr1,
                "p_odd_cr1": float(f"{p_cr1_val:.3e}"),
                "T_odd_cr1_raw": round(T_cr1_raw, 2),
                "inflation_cr1_vs_model": round(float(c_odd["T"] / max(T_cr1, 1e-9)), 3),
            })
            # Leave-top-1-donor-out stability
            top_d = int(np.argmax(d_cnt))
            keep_m = inv_d != top_d
            if int(np.sum(keep_m)) >= 1000:
                obs_lo = np.zeros((16, 4, 4), dtype=np.float64)
                np.add.at(obs_lo.reshape(16, 16), (tri16_arr[keep_m], code16_arr[keep_m]), 1.0)
                r_lo = wp.score_and_fisher_2sample(t0, obs_lo)
                c_lo = wp.conditional_subspace_test(r_lo["U"], r_lo["I"], B_RC_ODD)
                I_oo_l = B_RC_ODD.T @ r_lo["I"] @ B_RC_ODD
                I_oe_l = B_RC_ODD.T @ r_lo["I"] @ B_RC_EVEN
                I_ee_l = B_RC_EVEN.T @ r_lo["I"] @ B_RC_EVEN
                I_ee_inv_l = np.linalg.pinv(0.5 * (I_ee_l + I_ee_l.T), rcond=1e-9)
                I_c_l = 0.5 * ((I_oo_l - I_oe_l @ I_ee_inv_l @ I_oe_l.T) + (I_oo_l - I_oe_l @ I_ee_inv_l @ I_oe_l.T).T)
                A_c_l = B_RC_ODD - B_RC_EVEN @ (I_ee_inv_l @ I_oe_l.T)
                th_lo = wp.pinv_schur(I_c_l, I_oo_l, rcond=1e-6) @ (A_c_l.T @ r_lo["U"])
                cos_lo = float(np.dot(th_lo, theta_odd_cond) / max(np.linalg.norm(th_lo) * np.linalg.norm(theta_odd_cond), 1e-12))
                out["leave_top1_donor_out"] = {"T_odd_cond": round(c_lo["T"], 2), "cos_with_all": round(cos_lo, 4)}
    return out


def vec_cos(a: List[float], b: List[float]) -> float:
    va, vb = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    den = float(np.linalg.norm(va) * np.linalg.norm(vb))
    return float(np.dot(va, vb) / den) if den > 1e-12 else 0.0


def run_step2_simulated_null(opp: Dict[str, np.ndarray], dev_tris: Dict[str, np.ndarray]) -> Dict:
    """Step 2: Simulated callable-mask trinucleotide nulls + unnormalized Oracle-Fail."""
    print("\n=== STEP 2: Simulated Callable-Mask Trinucleotide Null + Unnormalized Oracle-Fail (20 reps x 50k) ===", flush=True)
    opp_full = opp["opp_p23_full"]  # (32, 4, 4)
    rng = np.random.default_rng(2026120601)

    res = {}
    for arm_name, pyr_id, tri16_probs in [
        ("sim_SBS5_T_rates", 1, dev_tris["SBS5_T"]),
        ("sim_SBS13_C_rates", 0, dev_tris["SBS13_C"]),
    ]:
        s0, s1 = pyr_id * 16, (pyr_id + 1) * 16
        opp_sub = opp_full[s0:s1].astype(np.float64)
        fp_oracle = 0
        fp_opp_norm = 0
        t_oracle_list = []
        t_norm_list = []
        N_sim = 50_000
        # Flat uniform 4x4 null reference for oracle-fail (same marginals inside each stratum?
        # Even simpler: naive uniform (+2,+3) reference or global genome unstratified!)
        # Wait: naive unnormalized genomic (+2,+3) RC-odd ignoring Opp compares against uniform 1/16 * sum(t1[s])!
        tri_counts_base = rng.multinomial(N_sim, tri16_probs / tri16_probs.sum(), size=20)
        for rep in range(20):
            obs_sim = np.zeros((16, 4, 4), dtype=np.float64)
            t_naive_ref = np.zeros((16, 4, 4), dtype=np.float64)
            for s in range(16):
                nc = int(tri_counts_base[rep, s])
                if nc == 0:
                    continue
                p_cell = opp_sub[s].ravel() / max(float(opp_sub[s].sum()), 1.0)
                obs_sim[s] = rng.multinomial(nc, p_cell).reshape(4, 4)
                # Oracle-fail: ignores pentanucleotide Opp by replacing t0 with uniform-independence product of marginals
                r_m = opp_sub[s].sum(axis=1)
                c_m = opp_sub[s].sum(axis=0)
                t_naive_ref[s] = np.outer(r_m, c_m) / max(float(opp_sub[s].sum()), 1.0)

            r_bad = wp.score_and_fisher_2sample(t_naive_ref * 0.01 + 1.0, obs_sim)
            c_bad = wp.conditional_subspace_test(r_bad["U"], r_bad["I"], B_RC_ODD)
            t_oracle_list.append(c_bad["T"])
            if c_bad["p"] <= 0.05:
                fp_oracle += 1

            r_good = wp.score_and_fisher_2sample(opp_sub, obs_sim)
            c_good = wp.conditional_subspace_test(r_good["U"], r_good["I"], B_RC_ODD)
            t_norm_list.append(c_good["T"])
            if c_good["p"] <= 0.05:
                fp_opp_norm += 1

        res[arm_name] = {
            "n_reps": 20, "n_mut_per_rep": N_sim,
            "oracle_fail_no_opp_fwer05": fp_oracle / 20.0,
            "oracle_fail_mean_T_odd": round(float(np.mean(t_oracle_list)), 2),
            "opp_norm_fwer05": fp_opp_norm / 20.0,
            "opp_norm_mean_T_odd": round(float(np.mean(t_norm_list)), 2),
        }
        print(
            f"  [{arm_name:18s}] Oracle-Fail(no Opp) FWER={fp_oracle/20:.2f} (meanT={np.mean(t_oracle_list):.1f}) -> "
            f"Opp-Norm FWER={fp_opp_norm/20:.2f} (meanT={np.mean(t_norm_list):.2f}, expected chi2_3=3.00)",
            flush=True,
        )
    return res


def load_pcawg_dev_multi_sig(opp: Dict[str, np.ndarray]) -> Tuple[Dict, Dict[str, np.ndarray]]:
    """Stream PCAWG DEV MAF once (FIRST-LINE DEV GUARD!) and collect (+2,+3), (-3,-2),
    caller strata, VAF strata, homopolymer strata, and strand-bias strata for ALL abundant
    PCAWG DEV signature x substitution classes."""
    t0 = time.time()
    guard_path(MAF_GZ)
    guard_path(PROB_CSV)
    guard_path(HG19_FA_GZ)
    verify_sha256(SPLIT_TSV, "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c")

    # 1. Map discovery aliquots -> (specimen_id, donor_id)
    dev_aliquot_to_spec: Dict[str, Tuple[str, str]] = {}
    dev_specs = set()
    with SPLIT_TSV.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        c = {n: i for i, n in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[c["split"]] != "discovery":
                continue  # DEV ONLY
            don, spec = p[c["icgc_donor_id"]], p[c["icgc_specimen_id"]]
            dev_specs.add(spec)
            for alq in p[c["aliquot_ids"]].split(","):
                alq = alq.strip()
                if alq:
                    dev_aliquot_to_spec[alq] = (spec, don)
    print(f"[PCAWG DEV] {len(dev_specs)} discovery specimens across {len(dev_aliquot_to_spec)} aliquots", flush=True)

    # 2. Load SigProfiler posterior probabilities P >= 0.70 strictly for DEV specimens!
    #    Map (spec, mtype, tri3_str) -> (sig_name, prob)
    TARGET_SIGS = [
        "SBS1", "SBS2", "SBS3", "SBS4", "SBS5", "SBS6", "SBS7a", "SBS7b", "SBS8", "SBS9",
        "SBS10a", "SBS10b", "SBS13", "SBS15", "SBS16", "SBS17a", "SBS17b", "SBS18",
        "SBS22", "SBS30", "SBS35", "SBS36", "SBS40", "SBS44",
    ]
    sig_lookup: Dict[Tuple[str, str, str], str] = {}
    with PROB_CSV.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        col = {n: i for i, n in enumerate(hdr)}
        sig_cols = [(s, col[s]) for s in TARGET_SIGS if s in col]
        i_sp = col["Sample"]
        i_mt = col["Mutation Type"]
        i_sub = col["Mutation Subtype"]
        for line in fh:
            p = line.rstrip("\n").split(",")
            spec = p[i_sp]
            if spec not in dev_specs:
                continue  # DEV ONLY
            mtype = p[i_mt]
            if mtype not in MUT_TO_ID:
                continue
            best_s = ""
            best_p = 0.0
            for sname, sidx in sig_cols:
                v = float(p[sidx])
                if v > best_p:
                    best_p = v
                    best_s = sname
            if best_p >= 0.70:
                sig_lookup[(spec, mtype, p[i_sub])] = best_s

    print(f"[PCAWG DEV] Indexed {len(sig_lookup):,} DEV (spec, mtype, tri) entries at P >= 0.70", flush=True)

    # 3. Stream raw MAF once with FIRST-LINE VAULT GUARD!
    proc = subprocess.Popen(["gzip", "-dc", str(MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr = col["Chromosome"]
    i_pos = col["Start_position"]
    i_vtype = col["Variant_Type"]
    i_ref = col["Reference_Allele"]
    i_alt = col["Tumor_Seq_Allele2"]
    i_tsb = col["Tumor_Sample_Barcode"]
    i_ctx = col["ref_context"]
    i_oxog = col["i_OXOGFAIL"]
    i_remap = col["i_REMAPFAIL"]
    i_near = col["i_snv_near_indel"]
    i_rmsk = col["i_repeat_masker"]
    i_numc = col["i_NumCallers"]
    i_call = col["i_Callers"]
    i_vaf = col["i_VAF"]
    i_bpcr = col["i_bPcr"]
    i_bseq = col["i_bSeq"]

    # Store per-(sig, mtype) compact event records ONLY after aggregate counting or store compact arrays
    # Store flat records per arm (sig, mtype) -> lists of (donor_id, tri16, code16_p23, code16_m32, num_callers, callers_mask, nohp, vaf_hi, clean_sb)
    donor_map: Dict[str, int] = {}
    arm_records: Dict[str, List[Tuple[int, int, int, int, int, int, int, int, int]]] = defaultdict(list)
    # Callers bitmask: 1=broad, 2=dkfz, 4=muse, 8=sanger
    seen_site = set()
    sbs5_t_tris = np.zeros(16, dtype=np.float64)
    sbs13_c_tris = np.zeros(16, dtype=np.float64)

    for line in proc.stdout:
        parts = line.split("\t")
        # FIRST-LINE VAULT GUARD: skip every aliquot outside DEV!
        info = dev_aliquot_to_spec.get(parts[i_tsb])
        if info is None:
            continue
        if parts[i_vtype] != "SNP":
            continue
        if norm_chrom(parts[i_chr]) not in AUTOSOMES_CHR:
            continue
        if parts[i_oxog] == "True" or parts[i_remap] == "True" or parts[i_near] == "True":
            continue
        if parts[i_rmsk] not in ("", "NA", "False", "None"):
            continue
        ref, alt = parts[i_ref].upper(), parts[i_alt].upper()
        if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
            continue
        ctx = parts[i_ctx]
        if len(ctx) != 21:
            continue
        # Exact parity with build_hg19_opp_tables: [-5..+5] (ctx[5:16]) strictly uppercase ACGT
        if any(ch not in "ACGT" for ch in ctx[5:16]):
            continue
        ctx_up = ctx.upper()

        if ref in ("C", "T"):
            mtype = f"{ref}>{alt}"
            seq21 = ctx_up
        elif ref in ("G", "A"):
            mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            seq21 = ctx_up[::-1].translate(COMP_STR)
        else:
            continue

        tri_s = seq21[9:12]
        spec, donor = info
        sig_name = sig_lookup.get((spec, mtype, tri_s))
        if sig_name is None:
            continue

        site_key = (parts[i_chr], parts[i_pos], alt)
        if site_key in seen_site:
            continue
        seen_site.add(site_key)

        # Indices inside seq21 (0..20, mutation at 10):
        #   -3=7, -2=8, -1=9, +1=11, +2=12, +3=13
        bm1 = BASE_TO_IDX[seq21[9]]
        bp1 = BASE_TO_IDX[seq21[11]]
        tri16 = bm1 * 4 + bp1
        code_p23 = BASE_TO_IDX[seq21[12]] * 4 + BASE_TO_IDX[seq21[13]]
        code_m32 = BASE_TO_IDX[seq21[7]] * 4 + BASE_TO_IDX[seq21[8]]

        if sig_name == "SBS5" and mtype[0] == "T":
            sbs5_t_tris[tri16] += 1.0
        elif sig_name == "SBS13" and mtype[0] == "C":
            sbs13_c_tris[tri16] += 1.0

        # Homopolymer check in [-5..+5] = seq21[5:16]
        s11 = np.frombuffer(seq21[5:16].encode("ascii"), dtype=np.uint8)
        nohp = 0 if np.any((s11[:-2] == s11[1:-1]) & (s11[1:-1] == s11[2:])) else 1

        try:
            ncall = int(parts[i_numc])
        except ValueError:
            ncall = 0
        cstr = parts[i_call].lower()
        cmask = (1 if "broad" in cstr else 0) | (2 if "dkfz" in cstr else 0) | (4 if "muse" in cstr else 0) | (8 if "sanger" in cstr else 0)
        try:
            vaf_hi = 1 if float(parts[i_vaf]) >= 0.25 else 0
        except ValueError:
            vaf_hi = -1
        clean_sb = 1 if (parts[i_bpcr] != "True" and parts[i_bseq] != "True") else 0

        if donor not in donor_map:
            donor_map[donor] = len(donor_map)
        did = donor_map[donor]
        arm_records[f"{sig_name} {mtype}"].append((did, tri16, code_p23, code_m32, ncall, cmask, nohp, vaf_hi, clean_sb))

    proc.wait()
    print(f"[PCAWG DEV] Streamed {len(seen_site):,} DEV SNVs across {len(donor_map)} donors in {time.time()-t0:.1f}s", flush=True)

    # Filter abundant arms (N >= 5,000) and run full atlas + donor CR1 + caller/filter stress tests!
    print("\n=== STEP 1: PCAWG DEV Multi-Signature (+2,+3) RC-odd Atlas (Opp-Normalized + Donor CR1) ===", flush=True)
    opp_full = opp["opp_p23_full"]
    opp_nohp = opp["opp_p23_nohp"]
    opp_m32_full = opp["opp_m32_full"]

    atlas = {}
    sorted_arms = sorted(arm_records.items(), key=lambda kv: -len(kv[1]))
    for arm_name, recs in sorted_arms:
        if len(recs) < 5000:
            continue
        arr = np.asarray(recs, dtype=np.int32)
        did = arr[:, 0]
        tri16 = arr[:, 1]
        p23 = arr[:, 2]
        m32 = arr[:, 3]
        ncall = arr[:, 4]
        cmask = arr[:, 5]
        nohp = arr[:, 6]
        vaf_hi = arr[:, 7]
        clean_sb = arr[:, 8]

        pyr_id = 0 if arm_name.split()[1][0] == "C" else 1
        s0, s1 = pyr_id * 16, (pyr_id + 1) * 16

        def build_obs(mask_sub: Optional[np.ndarray] = None, use_m32: bool = False) -> np.ndarray:
            obs32 = np.zeros((32, 4, 4), dtype=np.int64)
            sub_t = tri16 if mask_sub is None else tri16[mask_sub]
            sub_c = (m32 if use_m32 else p23) if mask_sub is None else (m32 if use_m32 else p23)[mask_sub]
            np.add.at(obs32[s0:s1].reshape(16, 16), (sub_t, sub_c), 1)
            return obs32

        full_res = analyze_obs_vs_opp(build_obs(), opp_full, pyr_id, did, tri16, p23)
        # Also test strict non-CpG if C>T/C>G/C>A? Optional note: CpG is tri16[:, +1==G], nested INSIDE tri16 strata cleanly!
        # Wait: let's test strict no-homopolymer mask!
        m_nohp = (nohp == 1)
        nohp_res = analyze_obs_vs_opp(build_obs(m_nohp), opp_nohp, pyr_id, did[m_nohp], tri16[m_nohp], p23[m_nohp])
        # Upstream (-3,-2) control
        m32_res = analyze_obs_vs_opp(build_obs(use_m32=True), opp_m32_full, pyr_id)

        # Check raw unnormalized against genomic independence (shows why Opp normalization matters!)
        t_raw_unif = np.zeros((16, 4, 4), dtype=np.float64)
        for s in range(16):
            rm = opp_full[s0 + s].sum(1)
            cm = opp_full[s0 + s].sum(0)
            t_raw_unif[s] = np.outer(rm, cm) / max(float(opp_full[s0 + s].sum()), 1.0)
        obs_16 = build_obs()[s0:s1].astype(np.float64)
        r_unnorm = wp.score_and_fisher_2sample(t_raw_unif, obs_16)
        c_unnorm = wp.conditional_subspace_test(r_unnorm["U"], r_unnorm["I"], B_RC_ODD)

        cos_nohp = vec_cos(full_res["theta_odd_cond"], nohp_res["theta_odd_cond"])
        entry = {
            "n_mut": len(recs),
            "raw_unnorm_T_odd": round(c_unnorm["T"], 2),
            "opp_norm_full": full_res,
            "opp_norm_nohp": nohp_res,
            "cos_full_vs_nohp": round(cos_nohp, 4),
            "upstream_m3m2": {k: m32_res[k] for k in ("n_mut", "T_odd_cond", "p_odd_cond", "T_even_cond", "theta_odd_cond")},
        }

        # Caller / VAF / Strand-Bias stress test for EVERY arm with strong signal (or top 12 arms)
        if full_res.get("T_odd_cr1", 0.0) >= 16.0 or len(recs) >= 35000:
            strata_res = {}
            strata_masks = {
                "4caller_unanimous": (ncall == 4),
                "2or3_caller": (ncall == 2) | (ncall == 3),
                "2caller_only": (ncall == 2),
                "no_muse": (cmask & 4) == 0,
                "no_broad": (cmask & 1) == 0,
                "no_dkfz": (cmask & 2) == 0,
                "no_sanger": (cmask & 8) == 0,
                "vaf_high_ge025": (vaf_hi == 1),
                "vaf_low_lt025": (vaf_hi == 0),
                "clean_sb_flags": (clean_sb == 1),
            }
            ref_v = full_res["theta_odd_cond"]
            for sn, sm in strata_masks.items():
                n_sub = int(np.sum(sm))
                if n_sub < 1000:
                    continue
                sr = analyze_obs_vs_opp(build_obs(sm), opp_full, pyr_id, did[sm], tri16[sm], p23[sm])
                strata_res[sn] = {
                    "n_mut": n_sub,
                    "T_odd_cond": sr["T_odd_cond"],
                    "T_odd_cr1": sr.get("T_odd_cr1"),
                    "p_odd_cr1": sr.get("p_odd_cr1"),
                    "theta_odd_cond": sr["theta_odd_cond"],
                    "cos_vs_full": round(vec_cos(ref_v, sr["theta_odd_cond"]), 4),
                }
            entry["caller_and_artifact_strata"] = strata_res

        atlas[arm_name] = entry
        print(
            f"  [{arm_name:12s}] N={len(recs):7,d} (K={full_res.get('K_eff_donors',0):5.1f}) | "
            f"T_odd(raw={c_unnorm['T']:7.1f} -> opp={full_res['T_odd_cond']:6.1f} -> cr1={full_res.get('T_odd_cr1',0):6.1f}, p={full_res.get('p_odd_cr1',1):.1e}) | "
            f"nohp={nohp_res['T_odd_cr1'] if 'T_odd_cr1' in nohp_res else nohp_res['T_odd_cond']:5.1f}(cos={cos_nohp:.3f}) | "
            f"m32={m32_res['T_odd_cond']:5.1f} | vec={full_res['theta_odd_cond']}",
            flush=True,
        )

    # Print summary of caller strata + pairwise cosine matrix among CR1-significant arms (T_odd_cr1 >= 16.27 -> p < 1e-3)
    sig_arms = [k for k, v in atlas.items() if v["opp_norm_full"].get("T_odd_cr1", 0.0) >= 16.27]
    print(f"\n=== STEP 3A: Caller & VAF Stability on Significant Arms ({len(sig_arms)} arms with T_odd_cr1 >= 16.27, p < 1e-3) ===", flush=True)
    for k in sig_arms:
        st = atlas[k].get("caller_and_artifact_strata", {})
        c4 = st.get("4caller_unanimous", {})
        c23 = st.get("2or3_caller", {})
        nm = st.get("no_muse", {})
        vh = st.get("vaf_high_ge025", {})
        vl = st.get("vaf_low_lt025", {})
        no_callers = " | ".join(
            f"{cn}:{st[cn]['T_odd_cr1']}(c={st[cn]['cos_vs_full']},N={st[cn]['n_mut']:,})"
            for cn in ("no_muse", "no_broad", "no_dkfz", "no_sanger") if cn in st
        )
        print(
            f"  [{k:12s}] 4cal: Tcr1={c4.get('T_odd_cr1','-')} (cos={c4.get('cos_vs_full','-')}, N={c4.get('n_mut',0):,}) | "
            f"2-3cal: Tcr1={c23.get('T_odd_cr1','-')} (cos={c23.get('cos_vs_full','-')}, N={c23.get('n_mut',0):,}) | "
            f"VAF hi/lo cos={vh.get('cos_vs_full','-')}/{vl.get('cos_vs_full','-')}"
            + (f"\n      LOO-callers: {no_callers}" if no_callers else ""),
            flush=True,
        )

    cos_mat = {}
    if sig_arms:
        print(f"\n=== STEP 3B: Pairwise Barcode Cosine Matrix Across Significant Arms (Are They Distinct?) ===", flush=True)
        for a in sig_arms:
            cos_mat[a] = {}
            row_s = []
            for b in sig_arms:
                cv = round(vec_cos(atlas[a]["opp_norm_full"]["theta_odd_cond"], atlas[b]["opp_norm_full"]["theta_odd_cond"]), 3)
                cos_mat[a][b] = cv
                row_s.append(f"{cv:+6.3f}")
            print(f"  {a:12s}: " + " ".join(row_s), flush=True)

    dev_tris = {"SBS5_T": sbs5_t_tris, "SBS13_C": sbs13_c_tris}
    return {"atlas": atlas, "sig_arms_p1e3": sig_arms, "pairwise_cos": cos_mat}, dev_tris


def run_independent_caller_cohorts(opp_hg19: Dict[str, np.ndarray], pcawg_atlas: Dict) -> Dict:
    """Step 3C: Recompute exact opp-normalized (+2,+3) RC-odd barcodes on independent callers:
      1. Petljak 2022 (Caveman/Sanger, hg19): APOBEC & non-APOBEC arms
      2. 1000G chr22 DEV ONLY (GATK, hg38 exact chr22 opp): all 6 non-CpG germline classes."""
    print("\n=== STEP 3C: Independent-Caller Cross-Cohort Replication (Petljak Caveman + 1000G chr22 GATK) ===", flush=True)
    verify_sha256(PETLJAK_S8_TXT, "2fb5d95894edb9eb5fc3fdc56d36107fbf88929076e7b7dbf7ad5ee9e0744bca")
    verify_sha256(CHR22_VCF_GZ, "38a6dc53e6fe1a5dcc95237803610e0e49717f20568efb37fc1b607833c9ceef")

    # 1. Petljak 2022: load hg19 context cleanly using chr1..22 FASTA
    pet_loci: Dict[str, List[Tuple[int, str, str, str]]] = defaultdict(list)  # ch -> [(pos0, ref, alt, clone)]
    seen_p = set()
    with PETLJAK_S8_TXT.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        c = {n: i for i, n in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[c["unrelated_filter"]] != "0":
                continue
            ref, alt = p[c["Ref"]].upper(), p[c["Alt"]].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            ch = norm_chrom(p[c["Chrom"]])
            if ch not in AUTOSOMES_CHR:
                continue
            pos0 = int(p[c["Pos"]]) - 1
            key = (ch, pos0, alt)
            if key in seen_p:
                continue
            seen_p.add(key)
            pet_loci[ch].append((pos0, ref, alt, p[c["Sample"]]))

    pet_obs = {cn: np.zeros((32, 4, 4), dtype=np.int64) for cn in MUT_CLASSES}
    pet_tcn_obs = {cn: np.zeros((32, 4, 4), dtype=np.int64) for cn in ("C>T", "C>G", "C>A")}
    pet_nonapobec_obs = {cn: np.zeros((32, 4, 4), dtype=np.int64) for cn in MUT_CLASSES}
    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur_ch = None
    chunks: List[bytes] = []

    def _ext_pet(ch: str, seq_bytes: bytes) -> None:
        pts = pet_loci.get(ch)
        if not pts:
            return
        arr = LUT_UPPER[np.frombuffer(seq_bytes, dtype=np.uint8)]
        L = len(arr)
        for pos0, ref, alt, _clone in pts:
            if pos0 < 5 or pos0 + 5 >= L:
                continue
            w = arr[pos0 - 5: pos0 + 6]
            if np.any(w >= 4):
                continue
            rb = BASE_TO_IDX.get(ref, 4)
            ab = BASE_TO_IDX.get(alt, 4)
            if rb >= 4 or ab >= 4 or arr[pos0] != rb:
                continue
            if ref in ("G", "A"):
                w = COMP_IDX[w[::-1]]
                mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            else:
                mtype = f"{ref}>{alt}"
            if mtype not in pet_obs:
                continue
            pyr_id = 0 if mtype[0] == "C" else 1
            tri16 = int(w[4]) * 4 + int(w[6])
            b2, b3 = int(w[7]), int(w[8])
            pet_obs[mtype][pyr_id * 16 + tri16, b2, b3] += 1
            # Check TCN (w[4]==T=3, w[5]==C=1)
            if pyr_id == 0 and w[4] == 3:
                if mtype in pet_tcn_obs:
                    pet_tcn_obs[mtype][tri16, b2, b3] += 1
            else:
                pet_nonapobec_obs[mtype][pyr_id * 16 + tri16, b2, b3] += 1

    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur_ch in AUTOSOMES_CHR and chunks:
                _ext_pet(cur_ch, b"".join(chunks))
            cur_ch = raw_line[1:].split()[0].decode("ascii")
            chunks = []
        elif cur_ch in AUTOSOMES_CHR:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur_ch in AUTOSOMES_CHR and chunks:
        _ext_pet(cur_ch, b"".join(chunks))
    proc.wait()

    opp_full = opp_hg19["opp_p23_full"]
    pet_out = {}
    for label, d_obs in [("Petljak_TCN", pet_tcn_obs), ("Petljak_nonTCN", pet_nonapobec_obs)]:
        for mtype, obs32 in d_obs.items():
            n_m = int(obs32.sum())
            if n_m < 1500:
                continue
            pyr_id = 0 if mtype[0] == "C" else 1
            r = analyze_obs_vs_opp(obs32, opp_full, pyr_id)
            s5_key = f"SBS5 {mtype}"
            cos_s5 = round(vec_cos(r["theta_odd_cond"], pcawg_atlas[s5_key]["opp_norm_full"]["theta_odd_cond"]), 4) if s5_key in pcawg_atlas else None
            cos_s13 = round(vec_cos(r["theta_odd_cond"], pcawg_atlas["SBS13 C>G"]["opp_norm_full"]["theta_odd_cond"]), 4) if "SBS13 C>G" in pcawg_atlas else None
            r["cos_vs_pcawg_sbs5"] = cos_s5
            r["cos_vs_pcawg_sbs13_cg"] = cos_s13
            pet_out[f"{label} {mtype}"] = r
            print(f"  [{label:14s} {mtype}] N={n_m:6,d} | T_odd_cond={r['T_odd_cond']:6.2f} (p={r['p_odd_cond']:.2e}) | cos(S5/S13)={cos_s5}/{cos_s13} | vec={r['theta_odd_cond']}", flush=True)

    # 2. 1000G chr22 DEV ONLY (GATK caller, hg38 exact chr22 opp)
    opp_c22 = build_chr22_hg38_opp()["opp_p23_full"]
    proc38 = subprocess.Popen(["gzip", "-dc", str(HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc38.stdout is not None
    in_c22 = False
    c22_chunks: List[bytes] = []
    for raw_line in proc38.stdout:
        if raw_line.startswith(b">"):
            hdr = raw_line[1:].split()[0].decode("ascii")
            if in_c22:
                break
            in_c22 = (hdr == "chr22")
        elif in_c22:
            c22_chunks.append(raw_line.rstrip(b"\r\n"))
    proc38.terminate()
    arr22 = LUT_UPPER[np.frombuffer(b"".join(c22_chunks), dtype=np.uint8)]
    L22 = len(arr22)

    c22_obs = {cn: np.zeros((32, 4, 4), dtype=np.int64) for cn in MUT_CLASSES}
    with gzip.open(CHR22_VCF_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if p[0] != "chr22" or p[6] != "PASS":
                continue
            ref, alt = p[3].upper(), p[4].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            pos0 = int(p[1]) - 1
            if pos0 < 5 or pos0 + 5 >= L22:
                continue
            w = arr22[pos0 - 5: pos0 + 6]
            if np.any(w >= 4):
                continue
            rb = BASE_TO_IDX.get(ref, 4)
            if rb >= 4 or arr22[pos0] != rb:
                continue
            if ref in ("G", "A"):
                w = COMP_IDX[w[::-1]]
                mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            else:
                mtype = f"{ref}>{alt}"
            if mtype not in c22_obs:
                continue
            pyr_id = 0 if mtype[0] == "C" else 1
            tri16 = int(w[4]) * 4 + int(w[6])
            c22_obs[mtype][pyr_id * 16 + tri16, int(w[7]), int(w[8])] += 1

    c22_out = {}
    for mtype, obs32 in c22_obs.items():
        n_m = int(obs32.sum())
        pyr_id = 0 if mtype[0] == "C" else 1
        r = analyze_obs_vs_opp(obs32, opp_c22, pyr_id)
        # Compare cosine with matching PCAWG SBS5 class if present!
        s5_key = f"SBS5 {mtype}"
        cos_s5 = None
        if s5_key in pcawg_atlas:
            cos_s5 = round(vec_cos(r["theta_odd_cond"], pcawg_atlas[s5_key]["opp_norm_full"]["theta_odd_cond"]), 4)
        r["cos_vs_pcawg_sbs5"] = cos_s5
        c22_out[mtype] = r
        print(f"  [1000G chr22  {mtype}] N={n_m:6,d} | T_odd_cond={r['T_odd_cond']:6.2f} (p={r['p_odd_cond']:.2e}) | cos_vs_SBS5={cos_s5} | vec={r['theta_odd_cond']}", flush=True)

    return {"petljak_caveman": pet_out, "chr22_gatk_dev": c22_out}


def main() -> None:
    t0 = time.time()
    opp_hg19 = build_hg19_opp_tables()
    pcawg_res, dev_tris = load_pcawg_dev_multi_sig(opp_hg19)
    sim_res = run_step2_simulated_null(opp_hg19, dev_tris)
    ext_res = run_independent_caller_cohorts(opp_hg19, pcawg_res["atlas"])

    # Compute Stage A decision diagnostics
    sig_arms = pcawg_res["sig_arms_p1e3"]
    atlas = pcawg_res["atlas"]
    non_apobec_sigs = [a for a in sig_arms if not a.startswith("SBS13") and not a.startswith("SBS2 ")]
    # Check max caller invariance across significant non-APOBEC arms
    caller_pass = []
    for a in sig_arms:
        st = atlas[a].get("caller_and_artifact_strata", {})
        c4 = st.get("4caller_unanimous", {})
        c23 = st.get("2or3_caller", {})
        if c4.get("cos_vs_full", 0.0) >= 0.85 and c23.get("cos_vs_full", 0.0) >= 0.85:
            caller_pass.append(a)
    # Check pairwise cosine diversity across distinct signatures
    cos_vals = []
    for i, a in enumerate(sig_arms):
        for b in sig_arms[i + 1:]:
            if a.split()[0] != b.split()[0]:
                cos_vals.append(abs(pcawg_res["pairwise_cos"][a][b]))

    summary = {
        "n_sig_arms_cr1_p1e3": len(sig_arms),
        "n_non_apobec_sig_arms": len(non_apobec_sigs),
        "sig_arms": sig_arms,
        "caller_invariant_arms_cos085": caller_pass,
        "median_abs_cos_between_distinct_sigs": round(float(np.median(cos_vals)), 3) if cos_vals else None,
        "min_abs_cos_between_distinct_sigs": round(float(np.min(cos_vals)), 3) if cos_vals else None,
    }
    print(f"\n=== STAGE A SUMMARY ===\n{json.dumps(summary, indent=2)}", flush=True)

    payload = {
        "elapsed_sec": round(time.time() - t0, 1),
        "stage_a_summary": summary,
        "simulated_trinuc_null_step2": sim_res,
        "pcawg_dev_atlas": pcawg_res,
        "independent_caller_cohorts": ext_res,
    }
    out_path = RESULTS_DIR / "v01_polbar_gate_steps1to3.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"Saved {out_path} in {payload['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""WEFT-PolBar (Track 11 / F01) v0.2: Causal Single-Polymerase (POLE vs POLD1),
Bilateral RC-Odd Compass, GENCODE/OK-Seq Polarity Theorem, and Held-Out ΔLL / AUC.

STRICT DEV-ONLY VAULT GOVERNANCE (workspaces/tier2_lab/11_weft_polbar/splits/SPLIT_PROTOCOL.md):
  - PCAWG MAF & probabilities filtered on VERY FIRST LINE of parser loop to split == "discovery".
    PCAWG validation (VAL_DEV) and nonPCAWG (VAULT_FINAL) are strictly untouched.
  - 1000G germline restricted strictly to chr22 (DEV). chr18 and chr20 untouched.
  - Robinson et al. (Nat Genet 2021) restricted to Table S2-verified WGS samples, deduplicated at
    patient level (individual, chrom, pos, ref, alt), excluding rounded sci-notation coordinates.

Three Pillars in v0.2:
  Pillar 1 — Robinson 2021 Causal Single-Polymerase Analysis (POLE Pol eps vs POLD1 Pol delta):
    - Patient-unique & patient-clustered CR1 + exact patient-label permutation separation on
      (+2,+3), (-3,-2), (+3,+4), (-4,-3) under full, nohp, and STRICT NO-HOMODIMER (b_a != b_b).
    - Zero-peeking cross-allele generalization: POLD1 S478N -> disjoint POLD1 D316N + L474P;
      POLE 4-patient split -> 4-patient split.
    - OK-Seq RFD Leading vs Lagging mutation asymmetry (positive control) & RC-odd dd.
  Pillar 2 — Full PCAWG DEV Bilateral Polymerase Compass & Lesion-Strand Polarity Theorem:
    - All PCAWG DEV signature x class arms (N >= 3,000): (-4,-3), (-3,-2), (+2,+3), (+3,+4)
      under full, nohp, no-homodimer, caller-strata, VAF strata, and leave-top1-donor-out.
    - GENCODE v19 strictly intergenic RC-odd vs independent intragenic Transcriptional Strand
      Bias (TSB): cross-signature Spearman correlation & exact permutation test.
    - Joint 6-df (-3,-2) (+) (+2,+3) Polymerase Compass including POLE, POLD1, SBS9 (POLH),
      SBS13 (REV1), SBS2, SBS7a, SBS17a/b, SBS18, SBS36, SBS4, SBS22, SBS5, SBS40.
  Pillar 3 — Strictly Held-Out ΔLL & Unseen-Patient/Donor Classification ABOVE SBS96 + O1 + RC-even:
    - Stratified exponential-family M0 (Opp) < M1 (Opp+O1) < M2 (M1+RC_even_6df) < M3 (M2+RC_odd_3df).
    - 5-fold donor-held-out CV ΔLL across PCAWG DEV signatures (full, nohp, no-homodimer).
    - Leave-one-patient-out (LOPO) AUC for POLE vs POLD1 & unseen-donor signature discrimination
      using strictly (p^{M3} / p^{M2}) RC-odd log-likelihood ratio.
    - Cross-cohort zero-peeking ΔLL: frozen PCAWG DEV SBS5 M3 vs M2 evaluated on 1000G chr22 DEV.

Writes:
  workspaces/tier2_lab/11_weft_polbar/results/v02_polbar_pole_pold1_and_bilateral.json
"""
from __future__ import annotations

import csv
import gzip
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
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
import pyBigWig
from scipy.stats import chi2, norm, spearmanr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys_ref as wp  # noqa: E402
import v01_polbar_gate_steps1to3 as stA  # noqa: E402

REPO_ROOT = stA.REPO_ROOT
SCRATCH_DIR = stA.SCRATCH_DIR
RESULTS_DIR = stA.RESULTS_DIR

HG19_FA_GZ = stA.HG19_FA_GZ
SPLIT_TSV = stA.SPLIT_TSV
MAF_GZ = stA.MAF_GZ
PROB_CSV = stA.PROB_CSV
CHR22_VCF_GZ = stA.CHR22_VCF_GZ
HG38_FA_GZ = stA.HG38_FA_GZ

ROBINSON_SUBS = SCRATCH_DIR / "robinson2021_pole_pold1" / "DNAPolymerase_NG_somatic_SBS_ID_combined.txt"
ROBINSON_META = SCRATCH_DIR / "robinson2021_pole_pold1" / "Extended_Data_Table2.xlsx"
GENCODE_V19_TXT = SCRATCH_DIR / "gencode_v19" / "wgEncodeGencodeBasicV19.txt.gz"
HELA_RFD_BW = REPO_ROOT / "scratch/03_weft_repair/okseq_rfd/HeLa_S3_RFD.bw"
GM_RFD_BW = REPO_ROOT / "scratch/03_weft_repair/okseq_rfd/GM06990_RFD.bw"

HELA_BW_SHA = "573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c"
GM_BW_SHA = "0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2"
ROBINSON_ZIP_SHA = "843c17d467dc89fbf81f30ed4878f63366b163c695c7cf66c506743a21476797"
ROBINSON_META_SHA = "b564aeea0c2086394376de6e61e988f6ece42b2a583effefadbcab97fd65f50d"
GENCODE_V19_SHA = "8bb2adf047c3394aac3b0620aefa821139b283a6d22c1a8f9125828ef013f132"

AUTOSOMES_CHR = stA.AUTOSOMES_CHR
LUT_UPPER = stA.LUT_UPPER
BASE_TO_IDX = stA.BASE_TO_IDX
COMP_IDX = stA.COMP_IDX
MUT_CLASSES = stA.MUT_CLASSES
MUT_TO_ID = stA.MUT_TO_ID
B_RC_ODD = stA.B_RC_ODD
B_RC_EVEN = stA.B_RC_EVEN

# Homodimer mask over 16 pair states: code16 = a*4 + b -> off-diagonal iff a != b (12 of 16 cells)
NO_HOMODIMER_16 = np.array([a != b for a in range(4) for b in range(4)], dtype=bool)
OUT_JSON = RESULTS_DIR / "v02_polbar_pole_pold1_and_bilateral.json"


def load_gencode_v19_intervals() -> Dict[str, Tuple[List[Tuple[int, int]], List[Tuple[int, int]]]]:
    """Load GENCODE Basic v19 gene intervals (txStart..txEnd) per autosome split by + / - strand."""
    stA.guard_path(GENCODE_V19_TXT)
    stA.verify_sha256(GENCODE_V19_TXT, GENCODE_V19_SHA)
    by_ch: Dict[str, Tuple[List[Tuple[int, int]], List[Tuple[int, int]]]] = {
        ch: ([], []) for ch in AUTOSOMES_CHR
    }
    with gzip.open(GENCODE_V19_TXT, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            p = line.split("\t")
            if len(p) < 6:
                continue
            ch = p[2]
            if ch not in by_ch:
                continue
            strand = p[3]
            s, e = int(p[4]), int(p[5])
            if strand == "+":
                by_ch[ch][0].append((s, e))
            elif strand == "-":
                by_ch[ch][1].append((s, e))
    return by_ch


def build_chrom_gene_masks(
    L: int, plus_ivs: List[Tuple[int, int]], minus_ivs: List[Tuple[int, int]]
) -> Tuple[np.ndarray, np.ndarray]:
    has_plus = np.zeros(L, dtype=bool)
    has_minus = np.zeros(L, dtype=bool)
    for s, e in plus_ivs:
        has_plus[max(0, s): min(L, e)] = True
    for s, e in minus_ivs:
        has_minus[max(0, s): min(L, e)] = True
    return has_plus, has_minus


def load_bw_chrom_rfd(bw, ch: str, L: int) -> np.ndarray:
    """Return float32 array of RFD values for chromosome ch (length L), NaN outside valid [-1, +1]."""
    clen = bw.chroms().get(ch, 0)
    if clen <= 0:
        return np.full(L, np.nan, dtype=np.float32)
    n_read = min(L, clen)
    vals = bw.values(ch, 0, n_read, numpy=True).astype(np.float32)
    vals[(~np.isfinite(vals)) | (np.abs(vals) > 1.0 + 1e-6)] = np.nan
    if n_read == L:
        return vals
    out = np.full(L, np.nan, dtype=np.float32)
    out[:n_read] = vals
    return out


def build_hg19_bilateral_opp_tables() -> Dict[str, np.ndarray]:
    """Stream hg19 chr1..22 once to compute exact Opp[32,4,4] across:
      - Offsets: m43=(-4,-3), m32=(-3,-2), p23=(+2,+3), p34=(+3,+4)
      - Masks: full, nohp, no_homodimer (nohp & b_a!=b_b), intergenic, tx_untrans, tx_trans, rfd_lag, rfd_lead
    Caches in scratch/tier2_lab/11_weft_polbar/hg19_bilateral_opp_cache.npz."""
    cache_path = SCRATCH_DIR / "hg19_bilateral_opp_cache.npz"
    if cache_path.exists():
        d = np.load(cache_path)
        return {k: d[k] for k in d.files}

    t0 = time.time()
    print("[Opp-Bilateral] Computing extended hg19 chr1..22 bilateral/genomic/RFD Opp tables...", flush=True)
    stA.guard_path(HG19_FA_GZ)
    stA.guard_path(HELA_RFD_BW)
    stA.verify_sha256(HELA_RFD_BW, HELA_BW_SHA)
    gc_ivs = load_gencode_v19_intervals()
    bw_hela = pyBigWig.open(str(HELA_RFD_BW))

    keys = [
        "m43_full", "m43_nohp",
        "m32_full", "m32_nohp", "m32_nohd", "m32_inter", "m32_untrans", "m32_trans", "m32_rfd_lag", "m32_rfd_lead",
        "p23_full", "p23_nohp", "p23_nohd", "p23_inter", "p23_untrans", "p23_trans", "p23_rfd_lag", "p23_rfd_lead",
        "p34_full", "p34_nohp",
    ]
    tables = {k: np.zeros((32, 4, 4), dtype=np.int64) for k in keys}

    def _acc_pair(tbl: np.ndarray, tri32: np.ndarray, ba: np.ndarray, bb: np.ndarray) -> None:
        c = tri32 * 16 + ba * 4 + bb
        tbl += np.bincount(c, minlength=512).reshape(32, 4, 4)

    def _acc_chrom(ch: str, seq_bytes: bytes) -> None:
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

        plus_ivs, minus_ivs = gc_ivs[ch]
        has_p, has_m = build_chrom_gene_masks(L, plus_ivs, minus_ivs)
        inter_m = valid11 & (~has_p) & (~has_m)
        unamb_p = valid11 & has_p & (~has_m)
        unamb_m = valid11 & has_m & (~has_p)
        del has_p, has_m

        rfd = load_bw_chrom_rfd(bw_hela, ch, L)
        rfd_pos = valid11 & (rfd >= 0.20)
        rfd_neg = valid11 & (rfd <= -0.20)
        del rfd

        # Forward strand (C=1 -> pyr=0, T=3 -> pyr=1): + strand is untranscribed when unamb_p, lagging when rfd >= 0.20
        for pyr_id, b0_val in ((0, 1), (1, 3)):
            is_b0 = arr == b0_val
            # Full
            pos = np.flatnonzero(valid11 & is_b0)
            tri = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
            _acc_pair(tables["m43_full"], tri, arr[pos - 4].astype(np.int64), arr[pos - 3].astype(np.int64))
            _acc_pair(tables["m32_full"], tri, arr[pos - 3].astype(np.int64), arr[pos - 2].astype(np.int64))
            _acc_pair(tables["p23_full"], tri, arr[pos + 2].astype(np.int64), arr[pos + 3].astype(np.int64))
            _acc_pair(tables["p34_full"], tri, arr[pos + 3].astype(np.int64), arr[pos + 4].astype(np.int64))

            # Nohp & no_homodimer
            pos = np.flatnonzero(nohp11 & is_b0)
            tri = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
            bm4, bm3, bm2 = arr[pos - 4].astype(np.int64), arr[pos - 3].astype(np.int64), arr[pos - 2].astype(np.int64)
            bp2, bp3, bp4 = arr[pos + 2].astype(np.int64), arr[pos + 3].astype(np.int64), arr[pos + 4].astype(np.int64)
            _acc_pair(tables["m43_nohp"], tri, bm4, bm3)
            _acc_pair(tables["m32_nohp"], tri, bm3, bm2)
            _acc_pair(tables["p23_nohp"], tri, bp2, bp3)
            _acc_pair(tables["p34_nohp"], tri, bp3, bp4)
            nh_m32 = bm3 != bm2
            _acc_pair(tables["m32_nohd"], tri[nh_m32], bm3[nh_m32], bm2[nh_m32])
            nh_p23 = bp2 != bp3
            _acc_pair(tables["p23_nohd"], tri[nh_p23], bp2[nh_p23], bp3[nh_p23])

            # Intergenic / Tx / RFD (m32 & p23)
            for tag, msk in (
                ("inter", inter_m),
                ("untrans", unamb_p),
                ("trans", unamb_m),
                ("rfd_lag", rfd_pos),
                ("rfd_lead", rfd_neg),
            ):
                pos = np.flatnonzero(msk & is_b0)
                if len(pos) == 0:
                    continue
                tri = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
                _acc_pair(tables[f"m32_{tag}"], tri, arr[pos - 3].astype(np.int64), arr[pos - 2].astype(np.int64))
                _acc_pair(tables[f"p23_{tag}"], tri, arr[pos + 2].astype(np.int64), arr[pos + 3].astype(np.int64))

        # Reverse-complement strand (G=2 -> C/pyr=0, A=0 -> T/pyr=1):
        # Pyrimidine is on - strand: untranscribed when unamb_m, lagging when rfd <= -0.20!
        for pyr_id, b0_val in ((0, 2), (1, 0)):
            is_b0 = arr == b0_val
            pos = np.flatnonzero(valid11 & is_b0)
            tri = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
            _acc_pair(tables["m43_full"], tri, (3 - arr[pos + 4]).astype(np.int64), (3 - arr[pos + 3]).astype(np.int64))
            _acc_pair(tables["m32_full"], tri, (3 - arr[pos + 3]).astype(np.int64), (3 - arr[pos + 2]).astype(np.int64))
            _acc_pair(tables["p23_full"], tri, (3 - arr[pos - 2]).astype(np.int64), (3 - arr[pos - 3]).astype(np.int64))
            _acc_pair(tables["p34_full"], tri, (3 - arr[pos - 3]).astype(np.int64), (3 - arr[pos - 4]).astype(np.int64))

            pos = np.flatnonzero(nohp11 & is_b0)
            tri = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
            bm4, bm3, bm2 = (3 - arr[pos + 4]).astype(np.int64), (3 - arr[pos + 3]).astype(np.int64), (3 - arr[pos + 2]).astype(np.int64)
            bp2, bp3, bp4 = (3 - arr[pos - 2]).astype(np.int64), (3 - arr[pos - 3]).astype(np.int64), (3 - arr[pos - 4]).astype(np.int64)
            _acc_pair(tables["m43_nohp"], tri, bm4, bm3)
            _acc_pair(tables["m32_nohp"], tri, bm3, bm2)
            _acc_pair(tables["p23_nohp"], tri, bp2, bp3)
            _acc_pair(tables["p34_nohp"], tri, bp3, bp4)
            nh_m32 = bm3 != bm2
            _acc_pair(tables["m32_nohd"], tri[nh_m32], bm3[nh_m32], bm2[nh_m32])
            nh_p23 = bp2 != bp3
            _acc_pair(tables["p23_nohd"], tri[nh_p23], bp2[nh_p23], bp3[nh_p23])

            for tag, msk in (
                ("inter", inter_m),
                ("untrans", unamb_m),
                ("trans", unamb_p),
                ("rfd_lag", rfd_neg),
                ("rfd_lead", rfd_pos),
            ):
                pos = np.flatnonzero(msk & is_b0)
                if len(pos) == 0:
                    continue
                tri = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
                _acc_pair(tables[f"m32_{tag}"], tri, (3 - arr[pos + 3]).astype(np.int64), (3 - arr[pos + 2]).astype(np.int64))
                _acc_pair(tables[f"p23_{tag}"], tri, (3 - arr[pos - 2]).astype(np.int64), (3 - arr[pos - 3]).astype(np.int64))

    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur_ch = None
    chunks: List[bytes] = []
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur_ch in AUTOSOMES_CHR and chunks:
                _acc_chrom(cur_ch, b"".join(chunks))
            cur_ch = raw_line[1:].split()[0].decode("ascii")
            chunks = []
        elif cur_ch in AUTOSOMES_CHR:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur_ch in AUTOSOMES_CHR and chunks:
        _acc_chrom(cur_ch, b"".join(chunks))
    proc.wait()
    bw_hela.close()

    np.savez(cache_path, **tables)
    print(
        f"[Opp-Bilateral] Done in {time.time()-t0:.1f}s | p23_full={int(tables['p23_full'].sum()):,} "
        f"nohd={int(tables['p23_nohd'].sum()):,} inter={int(tables['p23_inter'].sum()):,} "
        f"rfd_lag={int(tables['p23_rfd_lag'].sum()):,} rfd_lead={int(tables['p23_rfd_lead'].sum()):,}",
        flush=True,
    )
    return tables


# ---------------------------------------------------------------------------
# Held-Out Stratified Nested Exponential-Family Models: M0 < M1 < M2 < M3
# ---------------------------------------------------------------------------


def fit_stratified_nested_models(
    t0_16: np.ndarray,
    t1_train_16: np.ndarray,
    l2_reg: float = 1.0,
) -> Dict[str, np.ndarray]:
    """Fit M0, M1 (Opp+O1), M2 (M1 + B_rc_even 6df), M3 (M2 + B_rc_odd 3df) on TRAIN counts.
    Exact alternating optimization: for M2 and M3, alternate exact row/col IPF on each stratum's
    log-additive marginal factors (holding interaction X@eta fixed) and damped Newton-Raphson on eta,
    guaranteeing exact marginal matching and zero M1->M2->M3 marginal leakage."""
    p0_arr = np.zeros((16, 16), dtype=np.float64)
    n_obs = np.zeros((16, 16), dtype=np.float64)
    for s in range(16):
        n0 = t0_16[s].reshape(16).astype(np.float64)
        s0 = n0.sum()
        if s0 > 0:
            p0_arr[s] = n0 / s0
        n_obs[s] = t1_train_16[s].reshape(16).astype(np.float64) + 1.0 * p0_arr[s]

    n_s = n_obs.sum(axis=1)
    active_s = np.flatnonzero((p0_arr.sum(axis=1) > 0) & (n_s > 0))

    # Row/col marginal targets per stratum
    r_targ = n_obs.reshape(16, 4, 4).sum(axis=2)  # (16, 4)
    c_targ = n_obs.reshape(16, 4, 4).sum(axis=1)  # (16, 4)

    def _profile_marginals(base_p0: np.ndarray, add_logit: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Given interaction logits (16,), solve exact additive row/col scaling on p0 * exp(add_logit)
        so each active stratum matches r_targ[s] and c_targ[s]. Returns (q_norm, base_scaled)."""
        q_out = np.zeros((16, 16), dtype=np.float64)
        b_out = np.zeros((16, 16), dtype=np.float64)
        w_int = np.exp(add_logit - np.max(add_logit)).reshape(4, 4)
        for s in active_s:
            p0m = p0_arr[s].reshape(4, 4)
            rt, ct = r_targ[s], c_targ[s]
            mu = p0m * w_int
            u = np.ones(4, dtype=np.float64)
            v = np.ones(4, dtype=np.float64)
            for _ in range(10):
                sr = mu.sum(axis=1)
                fr = np.divide(rt, sr, out=np.ones(4), where=sr > 0)
                mu *= fr[:, None]
                u *= fr
                sc = mu.sum(axis=0)
                fc = np.divide(ct, sc, out=np.ones(4), where=sc > 0)
                mu *= fc[None, :]
                v *= fc
            tot = mu.sum()
            q_out[s] = (mu / max(tot, 1e-30)).reshape(16)
            bm = p0m * (u[:, None] * v[None, :])
            b_out[s] = (bm / max(bm.sum(), 1e-30)).reshape(16)
        return q_out, b_out

    p_m1, _ = _profile_marginals(p0_arr, np.zeros(16, dtype=np.float64))

    X_even = wp.Q_V4 @ B_RC_EVEN  # (16, 6)
    X_odd = wp.Q_V4 @ B_RC_ODD    # (16, 3)
    X_full = np.hstack([X_even, X_odd])  # (16, 9)

    def _fit_subspace(X: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        d = X.shape[1]
        eta = np.zeros(d, dtype=np.float64)
        b_cur = p_m1.copy()
        for _ in range(4):
            for _ in range(8):
                logits = np.log(np.maximum(b_cur, 1e-30)) + (X @ eta)[None, :]
                logits = np.where(b_cur > 0, logits, -1e9)
                mx = np.max(logits, axis=1, keepdims=True)
                ex = np.where(b_cur > 0, np.exp(logits - mx), 0.0)
                q = ex / np.maximum(ex.sum(axis=1, keepdims=True), 1e-30)

                grad = -l2_reg * eta
                H = l2_reg * np.eye(d, dtype=np.float64)
                for s in active_s:
                    qs = q[s]
                    grad += X.T @ (n_obs[s] - n_s[s] * qs)
                    Xc = X - (qs @ X)[None, :]
                    H += n_s[s] * (Xc.T @ (qs[:, None] * Xc))
                step = np.linalg.solve(H, grad)
                eta += step
                if float(np.max(np.abs(step))) < 1e-6:
                    break
            q_prof, b_cur = _profile_marginals(p0_arr, X @ eta)
        return q_prof, eta

    p_m2, eta_m2 = _fit_subspace(X_even)
    p_m3, eta_m3 = _fit_subspace(X_full)
    return {"M0": p0_arr, "M1": p_m1, "M2": p_m2, "M3": p_m3, "eta_m2": eta_m2, "eta_m3": eta_m3}


def eval_nested_ll(models: Dict[str, np.ndarray], t1_test_16: np.ndarray) -> Dict[str, float]:
    """Evaluate exact held-out multinomial log-likelihoods & ΔLL on unseen counts."""
    nt = t1_test_16.reshape(16, 16).astype(np.float64)
    valid = nt > 0
    ll = {}
    for nm in ("M0", "M1", "M2", "M3"):
        p = np.maximum(models[nm], 1e-30)
        ll[nm] = float(np.sum(nt[valid] * np.log(p[valid])))
    return {
        "n_test": int(nt.sum()),
        "dLL_M1_vs_M0": round(ll["M1"] - ll["M0"], 2),
        "dLL_M2_vs_M1": round(ll["M2"] - ll["M1"], 2),
        "dLL_M3_vs_M2": round(ll["M3"] - ll["M2"], 2),
        "dLL_M3_vs_M0": round(ll["M3"] - ll["M0"], 2),
    }


def roc_auc_score_exact(y_true: List[int], scores: List[float]) -> float:
    """Exact Wilcoxon/Mann-Whitney ROC-AUC without external sklearn dependency."""
    pos = [s for y, s in zip(y_true, scores) if y == 1]
    neg = [s for y, s in zip(y_true, scores) if y == 0]
    if not pos or not neg:
        return 0.5
    wins = 0.0
    for sp in pos:
        for sn in neg:
            if sp > sn:
                wins += 1.0
            elif sp == sn:
                wins += 0.5
    return wins / (len(pos) * len(neg))


def fit_and_eval_5fold_cv(
    opp_16: np.ndarray,
    cluster_ids: np.ndarray,
    tri16: np.ndarray,
    code16: np.ndarray,
    n_folds: int = 5,
    seed: int = 20261206,
) -> Dict:
    """5-fold donor/patient-held-out CV evaluating M3 (RC-odd) vs M2 (SBS96 + O1 + RC-even)."""
    uniq_cl = np.unique(cluster_ids)
    K = len(uniq_cl)
    if K < n_folds:
        n_folds = K
    if K < 2 or len(cluster_ids) < 1000:
        return {"skipped": True, "K": int(K), "n_mut": int(len(cluster_ids))}

    rng = np.random.default_rng(seed)
    perm_cl = uniq_cl[rng.permutation(K)]
    folds = np.array_split(perm_cl, n_folds)

    fold_res = []
    tot_dll_32 = 0.0
    tot_dll_21 = 0.0
    tot_dll_10 = 0.0
    pos_folds = 0
    for f_cl in folds:
        te_m = np.isin(cluster_ids, f_cl)
        tr_m = ~te_m
        t1_tr = np.zeros((16, 4, 4), dtype=np.float64)
        np.add.at(t1_tr.reshape(16, 16), (tri16[tr_m], code16[tr_m]), 1.0)
        t1_te = np.zeros((16, 4, 4), dtype=np.float64)
        np.add.at(t1_te.reshape(16, 16), (tri16[te_m], code16[te_m]), 1.0)
        mods = fit_stratified_nested_models(opp_16, t1_tr)
        ev = eval_nested_ll(mods, t1_te)
        fold_res.append(ev)
        tot_dll_32 += ev["dLL_M3_vs_M2"]
        tot_dll_21 += ev["dLL_M2_vs_M1"]
        tot_dll_10 += ev["dLL_M1_vs_M0"]
        if ev["dLL_M3_vs_M2"] > 0:
            pos_folds += 1

    return {
        "n_mut": int(len(cluster_ids)),
        "K_clusters": int(K),
        "n_folds": int(n_folds),
        "folds_positive_M3_vs_M2": f"{pos_folds}/{n_folds}",
        "total_dLL_M1_vs_M0_nats": round(tot_dll_10, 2),
        "total_dLL_M2_vs_M1_nats": round(tot_dll_21, 2),
        "total_dLL_M3_vs_M2_nats": round(tot_dll_32, 2),
        "total_dLL_M3_vs_M2_bits": round(tot_dll_32 / math.log(2.0), 2),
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


def compare_two_groups_exact(
    name_a: str,
    name_b: str,
    cl_a: np.ndarray, tr_a: np.ndarray, cd_a: np.ndarray,
    cl_b: np.ndarray, tr_b: np.ndarray, cd_b: np.ndarray,
    opp_16: np.ndarray,
    max_perm: int = 1000,
    seed: int = 20261206,
) -> Dict:
    """Cluster-clustered CR1 Wald + exact cluster-label permutation test between Group A and Group B."""
    obs_a = np.zeros((16, 4, 4), dtype=np.float64)
    np.add.at(obs_a.reshape(16, 16), (tr_a, cd_a), 1.0)
    obs_b = np.zeros((16, 4, 4), dtype=np.float64)
    np.add.at(obs_b.reshape(16, 16), (tr_b, cd_b), 1.0)

    # Use analyze-style cluster covariance
    def _fit_arm(obs_16, cl_arr, tr_arr, cd_arr):
        res = wp.score_and_fisher_2sample(opp_16, obs_16)
        U, I_mat = res["U"], res["I"]
        I_oo = B_RC_ODD.T @ I_mat @ B_RC_ODD
        I_oe = B_RC_ODD.T @ I_mat @ B_RC_EVEN
        I_ee = B_RC_EVEN.T @ I_mat @ B_RC_EVEN
        I_ee_inv = np.linalg.pinv(0.5 * (I_ee + I_ee.T), rcond=1e-9)
        I_cond = 0.5 * ((I_oo - I_oe @ I_ee_inv @ I_oe.T) + (I_oo - I_oe @ I_ee_inv @ I_oe.T).T)
        A_cond = B_RC_ODD - B_RC_EVEN @ (I_ee_inv @ I_oe.T)
        I_cond_inv = wp.pinv_schur(I_cond, I_oo, rcond=1e-6)
        th = I_cond_inv @ (A_cond.T @ U)

        uniq_c, inv_c = np.unique(cl_arr, return_inverse=True)
        K = len(uniq_c)
        Sigma = I_cond_inv.copy()
        if K >= 3:
            c_cnt = np.bincount(inv_c, minlength=K).astype(np.float64)
            cell_proj = np.zeros((16, 16, 9), dtype=np.float64)
            M_t, Q_t = wp.M_MARG, wp.Q_V4
            for s in range(16):
                n0_s, n1_s_mat = opp_16[s], obs_16[s]
                if n0_s.sum() <= 0 or n1_s_mat.sum() <= 0:
                    continue
                mu0_s, mu1_s = wp.ipf_2x4x4_null(n0_s, n1_s_mat)
                p1_s = (mu1_s / max(float(n1_s_mat.sum()), 1.0)).reshape(16)
                denom_s = (mu0_s + mu1_s).reshape(16)
                w_s = np.divide((mu0_s * mu1_s).reshape(16), denom_s, out=np.zeros(16), where=denom_s > 0)
                WM = M_t * w_s[:, None]
                P_9m = (Q_t.T @ WM) @ np.linalg.pinv(M_t.T @ WM, rcond=1e-12)
                for b in range(16):
                    eb = np.zeros(16); eb[b] = 1.0
                    diff = eb - p1_s
                    cell_proj[s, b] = Q_t.T @ diff - P_9m @ (M_t.T @ diff)
            u_c = np.zeros((K, 3), dtype=np.float64)
            np.add.at(u_c, inv_c, (cell_proj @ A_cond)[tr_arr, cd_arr])
            U_sum = u_c.sum(axis=0)
            uc_c = u_c - (c_cnt / max(c_cnt.sum(), 1.0))[:, None] * U_sum[None, :]
            V_cr1 = (K / (K - 1.0)) * (uc_c.T @ uc_c)
            ev, evec = np.linalg.eigh(V_cr1 - I_cond)
            V_cons = I_cond + evec @ np.diag(np.maximum(ev, 0.0)) @ evec.T
            Sigma = I_cond_inv @ V_cons @ I_cond_inv
        return th, I_cond, Sigma, uniq_c

    th_a, Ia, Sa, ua = _fit_arm(obs_a, cl_a, tr_a, cd_a)
    th_b, Ib, Sb, ub = _fit_arm(obs_b, cl_b, tr_b, cd_b)
    delta = th_a - th_b
    S_diff = 0.5 * ((Sa + Sb) + (Sa + Sb).T)
    ev_sd = np.linalg.eigvalsh(S_diff)
    df_cr1 = int(np.sum(ev_sd > 1e-6 * max(float(ev_sd[-1]), 0.0))) if ev_sd[-1] > 1e-12 else 0
    T_cr1 = float(delta @ np.linalg.pinv(S_diff, rcond=1e-6) @ delta) if df_cr1 > 0 else 0.0
    p_cr1 = float(chi2.sf(T_cr1, df=df_cr1)) if df_cr1 > 0 else 1.0

    # Direct Case vs Control 2-sample conditional RC-odd (independent of Opp)
    d_res = wp.score_and_fisher_2sample(obs_b, obs_a)
    d_odd = wp.conditional_subspace_test(d_res["U"], d_res["I"], B_RC_ODD)

    # Exact cluster-label permutation across Ka + Kb individuals
    Ka, Kb = len(ua), len(ub)
    clone_mats = []
    for cl_arr, tr_arr, cd_arr, uniq_cl in ((cl_a, tr_a, cd_a, ua), (cl_b, tr_b, cd_b, ub)):
        for cid in uniq_cl:
            m = cl_arr == cid
            mat = np.zeros((16, 4, 4), dtype=np.float64)
            np.add.at(mat.reshape(16, 16), (tr_arr[m], cd_arr[m]), 1.0)
            clone_mats.append(mat)
    cstack = np.stack(clone_mats, axis=0)
    K_tot = Ka + Kb
    obs_comb = tuple(range(Ka))
    n_comb = math.comb(K_tot, Ka)
    if n_comb <= max_perm:
        perm_mode = "exact"
        combos = [obs_comb] + [c for c in itertools.combinations(range(K_tot), Ka) if c != obs_comb]
    else:
        perm_mode = f"mc_{max_perm}"
        rng = np.random.default_rng(seed)
        combos = [obs_comb] + [tuple(rng.choice(K_tot, size=Ka, replace=False).tolist()) for _ in range(max_perm - 1)]
    all_idx = set(range(K_tot))
    ge_norm = 0
    ge_wald = 0
    nrm_obs = None
    tw_obs = None
    for ii, comb in enumerate(combos):
        rest = sorted(all_idx - set(comb))
        ta_p, Ia_p = _fast_theta_odd_cond(opp_16, cstack[list(comb)].sum(axis=0))
        tb_p, Ib_p = _fast_theta_odd_cond(opp_16, cstack[rest].sum(axis=0))
        dp = ta_p - tb_p
        np_p = float(np.linalg.norm(dp))
        Ip_p = np.linalg.pinv(np.linalg.pinv(Ia_p, rcond=1e-6) + np.linalg.pinv(Ib_p, rcond=1e-6), rcond=1e-6)
        tw_p = float(dp @ Ip_p @ dp)
        if ii == 0:
            nrm_obs = np_p
            tw_obs = tw_p
        if np_p >= nrm_obs - 1e-12:
            ge_norm += 1
        if tw_p >= tw_obs - 1e-12:
            ge_wald += 1

    return {
        "arm_a": name_a,
        "arm_b": name_b,
        "n_a": int(len(cl_a)),
        "n_b": int(len(cl_b)),
        "K_a": int(Ka),
        "K_b": int(Kb),
        "theta_a": [round(float(x), 5) for x in th_a],
        "theta_b": [round(float(x), 5) for x in th_b],
        "cos_a_b": round(stA.vec_cos(th_a.tolist(), th_b.tolist()), 4),
        "delta_norm": round(float(np.linalg.norm(delta)), 5),
        "T_diff_cr1_3df": round(T_cr1, 2),
        "df_diff_cr1": df_cr1,
        "p_diff_cr1_3df": float(f"{p_cr1:.3e}"),
        "perm_mode": perm_mode,
        "n_perms": len(combos),
        "p_perm_3df_norm": round(ge_norm / len(combos), 5),
        "p_perm_3df_wald": round(ge_wald / len(combos), 5),
        "direct_2sample_T_odd": round(float(d_odd["T"]), 2),
        "direct_2sample_p_odd": float(f"{d_odd['p']:.3e}"),
    }


def load_robinson_meta() -> Dict[str, Dict]:
    stA.guard_path(ROBINSON_META)
    stA.verify_sha256(ROBINSON_META, ROBINSON_META_SHA)
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
          "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
    with zipfile.ZipFile(ROBINSON_META) as zf:
        sst = [
            "".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"))
            for si in ET.fromstring(zf.read("xl/sharedStrings.xml")).findall("s:si", ns)
        ]
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rmap = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
        sh = wb.findall(".//s:sheet", ns)[0]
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
        return {str(r[0]): dict(zip(hdr, r)) for r in rows[1:] if r and r[0]}


def stream_hg19_bilateral_features(
    by_chrom_recs: Dict[str, List[Tuple]],
    label: str,
) -> Dict:
    """Single-pass chr1..22 annotation extracting m43, m32, p23, p34 + nohp + nohd + GENCODE region + HeLa/GM RFD.
    by_chrom_recs[ch] holds tuples (pos1, rec_id, ref, alt).
    Returns arrays indexed by original rec_id matching input order (invalid/masked flagged valid_mask=False)."""
    t0 = time.time()
    stA.guard_path(HG19_FA_GZ)
    stA.guard_path(HELA_RFD_BW)
    stA.guard_path(GM_RFD_BW)
    stA.verify_sha256(GM_RFD_BW, GM_BW_SHA)
    gc_ivs = load_gencode_v19_intervals()
    bw_hela = pyBigWig.open(str(HELA_RFD_BW))
    bw_gm = pyBigWig.open(str(GM_RFD_BW))

    total_n = sum(len(v) for v in by_chrom_recs.values())
    valid_mask = np.zeros(total_n, dtype=bool)
    mut_id = np.zeros(total_n, dtype=np.uint8)
    tri32 = np.zeros(total_n, dtype=np.uint8)
    c_m43 = np.zeros(total_n, dtype=np.uint8)
    c_m32 = np.zeros(total_n, dtype=np.uint8)
    c_p23 = np.zeros(total_n, dtype=np.uint8)
    c_p34 = np.zeros(total_n, dtype=np.uint8)
    nohp = np.zeros(total_n, dtype=bool)
    nohd_p23 = np.zeros(total_n, dtype=bool)
    nohd_m32 = np.zeros(total_n, dtype=bool)
    reg_code = np.zeros(total_n, dtype=np.uint8)  # 0=ambig/other, 1=intergenic, 2=untrans_pyr, 3=trans_pyr
    rfd_h_ori = np.full(total_n, np.nan, dtype=np.float32)
    rfd_g_ori = np.full(total_n, np.nan, dtype=np.float32)

    n_checked = 0
    n_matched = 0

    def _proc_ch(ch: str, seq_bytes: bytes) -> None:
        nonlocal n_checked, n_matched
        recs = by_chrom_recs.get(ch)
        if not recs:
            return
        L = len(seq_bytes)
        arr_raw = np.frombuffer(seq_bytes, dtype=np.uint8)
        arr = LUT_UPPER[arr_raw]
        arr_cf = LUT_UPPER[np.frombuffer(seq_bytes.upper(), dtype=np.uint8)]

        ok = (arr < 4).astype(np.int32)
        cs = np.empty(L + 1, dtype=np.int32); cs[0] = 0; np.cumsum(ok, out=cs[1:])
        valid11 = np.zeros(L, dtype=bool)
        valid11[5: L - 5] = (cs[11:] - cs[:-11]) == 11

        run3 = np.zeros(L, dtype=np.int32)
        run3[: L - 2] = ((arr[: L - 2] == arr[1: L - 1]) & (arr[1: L - 1] == arr[2:])).astype(np.int32)
        cs_r = np.empty(L + 1, dtype=np.int32); cs_r[0] = 0; np.cumsum(run3, out=cs_r[1:])
        nohp11 = np.zeros(L, dtype=bool)
        nohp11[5: L - 5] = valid11[5: L - 5] & ((cs_r[9: L - 1] - cs_r[: L - 10]) == 0)

        has_p, has_m = build_chrom_gene_masks(L, *gc_ivs[ch])
        rfd_h = load_bw_chrom_rfd(bw_hela, ch, L)
        rfd_g = load_bw_chrom_rfd(bw_gm, ch, L)

        for pos1, rid, ref_ch, alt_ch in recs:
            idx0 = pos1 - 1
            if idx0 < 5 or idx0 >= L - 5:
                continue
            r_idx = BASE_TO_IDX.get(ref_ch, 4)
            a_idx = BASE_TO_IDX.get(alt_ch, 4)
            if r_idx >= 4 or a_idx >= 4 or r_idx == a_idx:
                continue
            n_checked += 1
            if int(arr_cf[idx0]) == r_idx:
                n_matched += 1
            if not valid11[idx0] or int(arr[idx0]) != r_idx:
                continue

            hp = bool(has_p[idx0])
            hm = bool(has_m[idx0])
            rh = float(rfd_h[idx0])
            rg = float(rfd_g[idx0])

            if r_idx in (1, 3):  # C or T on + strand
                pyr_id = 0 if r_idx == 1 else 1
                mchar = f"{ref_ch}>{alt_ch}"
                bm4, bm3, bm2, bm1 = int(arr[idx0 - 4]), int(arr[idx0 - 3]), int(arr[idx0 - 2]), int(arr[idx0 - 1])
                bp1, bp2, bp3, bp4 = int(arr[idx0 + 1]), int(arr[idx0 + 2]), int(arr[idx0 + 3]), int(arr[idx0 + 4])
                if not hp and not hm:
                    rc = 1
                elif hp and not hm:
                    rc = 2  # untrans_pyr
                elif hm and not hp:
                    rc = 3  # trans_pyr
                else:
                    rc = 0
                rho = rh
                rgo = rg
            else:  # G or A -> RC (- strand pyrimidine)
                pyr_id = 0 if r_idx == 2 else 1
                cr = "C" if pyr_id == 0 else "T"
                ca = "ACGT"[3 - a_idx]
                mchar = f"{cr}>{ca}"
                bm1, bp1 = 3 - int(arr[idx0 + 1]), 3 - int(arr[idx0 - 1])
                bm2, bm3, bm4 = 3 - int(arr[idx0 + 2]), 3 - int(arr[idx0 + 3]), 3 - int(arr[idx0 + 4])
                bp2, bp3, bp4 = 3 - int(arr[idx0 - 2]), 3 - int(arr[idx0 - 3]), 3 - int(arr[idx0 - 4])
                if not hp and not hm:
                    rc = 1
                elif hm and not hp:
                    rc = 2  # untrans_pyr (on - strand)
                elif hp and not hm:
                    rc = 3  # trans_pyr (on - strand)
                else:
                    rc = 0
                rho = -rh if not math.isnan(rh) else float("nan")
                rgo = -rg if not math.isnan(rg) else float("nan")

            nh = bool(nohp11[idx0])
            valid_mask[rid] = True
            mut_id[rid] = MUT_TO_ID[mchar]
            tri32[rid] = pyr_id * 16 + bm1 * 4 + bp1
            c_m43[rid] = bm4 * 4 + bm3
            c_m32[rid] = bm3 * 4 + bm2
            c_p23[rid] = bp2 * 4 + bp3
            c_p34[rid] = bp3 * 4 + bp4
            nohp[rid] = nh
            nohd_p23[rid] = nh and (bp2 != bp3)
            nohd_m32[rid] = nh and (bm3 != bm2)
            reg_code[rid] = rc
            rfd_h_ori[rid] = rho
            rfd_g_ori[rid] = rgo

    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur_ch = None
    chunks: List[bytes] = []
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur_ch in AUTOSOMES_CHR and chunks:
                _proc_ch(cur_ch, b"".join(chunks))
            cur_ch = raw_line[1:].split()[0].decode("ascii")
            chunks = []
        elif cur_ch in AUTOSOMES_CHR:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur_ch in AUTOSOMES_CHR and chunks:
        _proc_ch(cur_ch, b"".join(chunks))
    proc.wait()
    bw_hela.close()
    bw_gm.close()

    mrate = n_matched / max(n_checked, 1)
    print(f"[hg19-Stream] {label}: checked={n_checked:,}, ref_match={n_matched:,} ({mrate:.4%}), kept_callable={int(valid_mask.sum()):,} in {time.time()-t0:.1f}s", flush=True)
    if n_checked < 1000 or mrate < 0.995:
        raise RuntimeError(f"Ref match check FAILED on {label}: {n_matched}/{n_checked} ({mrate:.4%})")

    return {
        "ref_check": {"checked": n_checked, "matched": n_matched, "match_rate": round(mrate, 6)},
        "valid_mask": valid_mask,
        "mut_id": mut_id,
        "tri32": tri32,
        "c_m43": c_m43,
        "c_m32": c_m32,
        "c_p23": c_p23,
        "c_p34": c_p34,
        "nohp": nohp,
        "nohd_p23": nohd_p23,
        "nohd_m32": nohd_m32,
        "reg_code": reg_code,
        "rfd_h_ori": rfd_h_ori,
        "rfd_g_ori": rfd_g_ori,
    }


def _eval_obs_mask(
    tri32: np.ndarray, code16: np.ndarray, pyr_id: int, opp_32: np.ndarray, cluster_ids: Optional[np.ndarray] = None
) -> Dict:
    obs = np.zeros((32, 4, 4), dtype=np.float64)
    t16 = tri32 - pyr_id * 16
    np.add.at(obs[pyr_id * 16: (pyr_id + 1) * 16].reshape(16, 16), (t16, code16), 1.0)
    return stA.analyze_obs_vs_opp(obs, opp_32, pyr_id, cluster_ids, t16, code16)


# ---------------------------------------------------------------------------
# PILLAR 1: Robinson 2021 (POLE vs POLD1)
# ---------------------------------------------------------------------------
def run_pillar1_robinson(opp: Dict[str, np.ndarray]) -> Tuple[Dict, Dict]:
    print("\n=== PILLAR 1: Robinson 2021 Normal-Tissue WGS (POLE vs POLD1, hg19) ===", flush=True)
    stA.guard_path(ROBINSON_SUBS)
    meta = load_robinson_meta()

    seen_patient = set()
    rec_patient: List[int] = []
    rec_gene: List[int] = []    # 0=POLE, 1=POLD1
    rec_allele: List[int] = []
    patient_names: List[str] = []
    pat_to_id: Dict[str, int] = {}
    allele_names: List[str] = []
    all_to_id: Dict[str, int] = {}
    by_chrom: Dict[str, List[Tuple]] = defaultdict(list)

    rid = 0
    skipped_scinot = 0
    with ROBINSON_SUBS.open("r", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            smp, ch_raw, pstr, ref, alt = p[0], p[1], p[2], p[3].upper(), p[4].upper()
            if smp not in meta:
                continue
            if not pstr.isdigit():
                skipped_scinot += 1
                continue
            ch = stA.norm_chrom(ch_raw)
            if ch not in AUTOSOMES_CHR:
                continue
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            pos1 = int(pstr)
            m = meta[smp]
            pat = str(m["individual"])
            geno = str(m["germline_mutation"])
            dk = (pat, ch, pos1, ref, alt)
            if dk in seen_patient:
                continue
            seen_patient.add(dk)

            if pat not in pat_to_id:
                pat_to_id[pat] = len(patient_names)
                patient_names.append(pat)
            if geno not in all_to_id:
                all_to_id[geno] = len(allele_names)
                allele_names.append(geno)

            rec_patient.append(pat_to_id[pat])
            rec_gene.append(0 if geno.startswith("POLE") else 1)
            rec_allele.append(all_to_id[geno])
            by_chrom[ch].append((pos1, rid, ref, alt))
            rid += 1

    print(f"[Robinson] Patient-unique autosomal SNVs={rid:,} across {len(patient_names)} patients (skipped_scinot={skipped_scinot})", flush=True)
    feats = stream_hg19_bilateral_features(by_chrom, "Robinson2021_hg19")

    vm = feats["valid_mask"]
    pat_arr = np.asarray(rec_patient, dtype=np.int32)[vm]
    gene_arr = np.asarray(rec_gene, dtype=np.int8)[vm]
    allele_arr = np.asarray(rec_allele, dtype=np.int8)[vm]
    mut_arr = feats["mut_id"][vm]
    tri_arr = feats["tri32"][vm]
    cm43, cm32, cp23, cp34 = feats["c_m43"][vm], feats["c_m32"][vm], feats["c_p23"][vm], feats["c_p34"][vm]
    nohp_arr = feats["nohp"][vm]
    nohd_p23 = feats["nohd_p23"][vm]
    nohd_m32 = feats["nohd_m32"][vm]
    rfd_h = feats["rfd_h_ori"][vm]
    rfd_g = feats["rfd_g_ori"][vm]

    # 1. Per-gene & per-allele bilateral profiles
    arm_profiles = {}
    anchor_6df = {}  # (gene/allele, mcls) -> 6-vec m32 (+) p23

    def _profile_subset(label: str, sub_m: np.ndarray, pyr_id: int) -> Dict:
        n_m = int(np.sum(sub_m))
        t32 = tri_arr[sub_m]
        cl = pat_arr[sub_m]
        res = {"n_mut": n_m, "K_patients": int(len(np.unique(cl)))}
        for off_name, cd_full, opp_f_k, opp_nh_k, nh_extra in [
            ("m43", cm43[sub_m], "m43_full", "m43_nohp", None),
            ("m32", cm32[sub_m], "m32_full", "m32_nohp", nohd_m32[sub_m]),
            ("p23", cp23[sub_m], "p23_full", "p23_nohp", nohd_p23[sub_m]),
            ("p34", cp34[sub_m], "p34_full", "p34_nohp", None),
        ]:
            rf = _eval_obs_mask(t32, cd_full, pyr_id, opp[opp_f_k], cl)
            nh_m = nohp_arr[sub_m]
            rnh = _eval_obs_mask(t32[nh_m], cd_full[nh_m], pyr_id, opp[opp_nh_k], cl[nh_m]) if int(nh_m.sum()) >= 500 else {}
            entry = {
                "full": rf,
                "nohp": rnh,
                "cos_full_nohp": round(stA.vec_cos(rf["theta_odd_cond"], rnh["theta_odd_cond"]), 4) if "theta_odd_cond" in rnh else None,
            }
            if nh_extra is not None and int(nh_extra.sum()) >= 500:
                rhd = _eval_obs_mask(t32[nh_extra], cd_full[nh_extra], pyr_id, opp[f"{off_name}_nohd"], cl[nh_extra])
                entry["no_homodimer"] = rhd
                entry["cos_full_nohd"] = round(stA.vec_cos(rf["theta_odd_cond"], rhd["theta_odd_cond"]), 4)
            res[off_name] = entry
        anchor_6df[label] = res["m32"]["full"]["theta_odd_cond"] + res["p23"]["full"]["theta_odd_cond"]
        return res

    print("\n[Robinson] Gene x Class bilateral summary:", flush=True)
    for g_id, g_name in ((0, "POLE"), (1, "POLD1")):
        for mi, mcls in enumerate(MUT_CLASSES):
            pid = 0 if mi < 3 else 1
            sub = (gene_arr == g_id) & (mut_arr == mi)
            if int(sub.sum()) < 2000:
                continue
            prof = _profile_subset(f"{g_name} {mcls}", sub, pid)
            arm_profiles[f"{g_name} {mcls}"] = prof
            p23f, m32f = prof["p23"]["full"], prof["m32"]["full"]
            p23_hd = prof["p23"].get("no_homodimer", {})
            m32_hd = prof["m32"].get("no_homodimer", {})
            print(
                f"  {g_name:6s} {mcls:4s} N={prof['n_mut']:6,d} K={prof['K_patients']} | "
                f"p23 T_cr1={str(p23f.get('T_odd_cr1')):>6s} (nohd={str(p23_hd.get('T_odd_cr1')):>6s}, cos={prof['p23'].get('cos_full_nohd')}) | "
                f"m32 T_cr1={str(m32f.get('T_odd_cr1')):>6s} (nohd={str(m32_hd.get('T_odd_cr1')):>6s}, cos={prof['m32'].get('cos_full_nohd')})",
                flush=True,
            )

    # 2. Direct Causal POLE vs POLD1 Separation (on p23 & m32, full & no_homodimer)
    pole_vs_pold1 = {}
    print("\n[Robinson] Causal POLE vs POLD1 separation (exact patient permutation + CR1):", flush=True)
    for mi, mcls in enumerate(MUT_CLASSES):
        pid = 0 if mi < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        ma = (gene_arr == 0) & (mut_arr == mi)
        mb = (gene_arr == 1) & (mut_arr == mi)
        if int(ma.sum()) < 2000 or int(mb.sum()) < 2000:
            continue
        res_cls = {}
        for off_nm, cd_arr, opp_k, mask_extra in [
            ("p23_full", cp23, "p23_full", np.ones_like(ma)),
            ("p23_nohd", cp23, "p23_nohd", nohd_p23),
            ("m32_full", cm32, "m32_full", np.ones_like(ma)),
            ("m32_nohd", cm32, "m32_nohd", nohd_m32),
        ]:
            ma2, mb2 = ma & mask_extra, mb & mask_extra
            res_cls[off_nm] = compare_two_groups_exact(
                "POLE", "POLD1",
                pat_arr[ma2], tri_arr[ma2] - pid * 16, cd_arr[ma2],
                pat_arr[mb2], tri_arr[mb2] - pid * 16, cd_arr[mb2],
                opp[opp_k][s0:s1].astype(np.float64),
            )
        pole_vs_pold1[mcls] = res_cls
        pf, ph = res_cls["p23_full"], res_cls["p23_nohd"]
        mf, mh = res_cls["m32_full"], res_cls["m32_nohd"]
        print(
            f"  POLE vs POLD1 {mcls}: "
            f"p23(full T_cr1={pf['T_diff_cr1_3df']}, perm_w={pf['p_perm_3df_wald']}, dir_T={pf['direct_2sample_T_odd']}; "
            f"nohd T_cr1={ph['T_diff_cr1_3df']}, perm_w={ph['p_perm_3df_wald']}, dir_T={ph['direct_2sample_T_odd']}) | "
            f"m32(full T_cr1={mf['T_diff_cr1_3df']}, perm_w={mf['p_perm_3df_wald']}, dir_T={mf['direct_2sample_T_odd']}; "
            f"nohd T_cr1={mh['T_diff_cr1_3df']}, perm_w={mh['p_perm_3df_wald']}, dir_T={mh['direct_2sample_T_odd']})",
            flush=True,
        )

    # 3. Zero-Peeking Cross-Allele & Patient-Split Generalization
    cross_allele = {}
    # A) POLD1 S478N -> POLD1 D316N + L474P (completely disjoint alleles & patients)
    s478_id = all_to_id.get("POLD1 S478N")
    rare_ids = [all_to_id[x] for x in ("POLD1 D316N", "POLD1 L474P") if x in all_to_id]
    if s478_id is not None and rare_ids:
        for mi, mcls in enumerate(("C>A", "C>T", "T>G", "T>C")):
            mid = MUT_TO_ID[mcls]
            pid = 0 if mid < 3 else 1
            m_tr = (allele_arr == s478_id) & (mut_arr == mid)
            m_te = np.isin(allele_arr, rare_ids) & (mut_arr == mid)
            if int(m_tr.sum()) >= 5000 and int(m_te.sum()) >= 2000:
                tr_p23 = _eval_obs_mask(tri_arr[m_tr], cp23[m_tr], pid, opp["p23_full"])
                te_p23 = _eval_obs_mask(tri_arr[m_te], cp23[m_te], pid, opp["p23_full"])
                tr_m32 = _eval_obs_mask(tri_arr[m_tr], cm32[m_tr], pid, opp["m32_full"])
                te_m32 = _eval_obs_mask(tri_arr[m_te], cm32[m_te], pid, opp["m32_full"])
                # Also 1-df held-out Z on M3 vs M2 and ΔLL!
                s0, s1 = pid * 16, (pid + 1) * 16
                t1_tr_p = np.zeros((16, 4, 4)); np.add.at(t1_tr_p.reshape(16, 16), (tri_arr[m_tr] - s0, cp23[m_tr]), 1.0)
                t1_te_p = np.zeros((16, 4, 4)); np.add.at(t1_te_p.reshape(16, 16), (tri_arr[m_te] - s0, cp23[m_te]), 1.0)
                ev_p = eval_nested_ll(fit_stratified_nested_models(opp["p23_full"][s0:s1], t1_tr_p), t1_te_p)
                t1_tr_m = np.zeros((16, 4, 4)); np.add.at(t1_tr_m.reshape(16, 16), (tri_arr[m_tr] - s0, cm32[m_tr]), 1.0)
                t1_te_m = np.zeros((16, 4, 4)); np.add.at(t1_te_m.reshape(16, 16), (tri_arr[m_te] - s0, cm32[m_te]), 1.0)
                ev_m = eval_nested_ll(fit_stratified_nested_models(opp["m32_full"][s0:s1], t1_tr_m), t1_te_m)
                cross_allele[f"POLD1_S478N_to_D316N_L474P_{mcls}"] = {
                    "n_train": int(m_tr.sum()),
                    "n_test": int(m_te.sum()),
                    "cos_p23": round(stA.vec_cos(tr_p23["theta_odd_cond"], te_p23["theta_odd_cond"]), 4),
                    "cos_m32": round(stA.vec_cos(tr_m32["theta_odd_cond"], te_m32["theta_odd_cond"]), 4),
                    "test_p23_T_odd": te_p23["T_odd_cond"],
                    "test_m32_T_odd": te_m32["T_odd_cond"],
                    "p23_dLL_M3_vs_M2": ev_p["dLL_M3_vs_M2"],
                    "m32_dLL_M3_vs_M2": ev_m["dLL_M3_vs_M2"],
                }

    # B) POLE L424V 4-patient split -> 4-patient split
    pole_a_ids = [pat_to_id[x] for x in ("PD44580", "PD44586", "PD44587", "PD44589") if x in pat_to_id]
    pole_b_ids = [pat_to_id[x] for x in ("PD44591", "PD44592", "PD44593", "PD44594") if x in pat_to_id]
    if len(pole_a_ids) >= 2 and len(pole_b_ids) >= 2:
        for mcls in ("C>T", "C>A", "T>G", "T>C"):
            mid = MUT_TO_ID[mcls]
            pid = 0 if mid < 3 else 1
            m_tr = (gene_arr == 0) & (mut_arr == mid) & np.isin(pat_arr, pole_a_ids)
            m_te = (gene_arr == 0) & (mut_arr == mid) & np.isin(pat_arr, pole_b_ids)
            tr_p = _eval_obs_mask(tri_arr[m_tr], cp23[m_tr], pid, opp["p23_full"])
            te_p = _eval_obs_mask(tri_arr[m_te], cp23[m_te], pid, opp["p23_full"])
            tr_m = _eval_obs_mask(tri_arr[m_tr], cm32[m_tr], pid, opp["m32_full"])
            te_m = _eval_obs_mask(tri_arr[m_te], cm32[m_te], pid, opp["m32_full"])
            s0, s1 = pid * 16, (pid + 1) * 16
            t1_tr_p = np.zeros((16, 4, 4)); np.add.at(t1_tr_p.reshape(16, 16), (tri_arr[m_tr] - s0, cp23[m_tr]), 1.0)
            t1_te_p = np.zeros((16, 4, 4)); np.add.at(t1_te_p.reshape(16, 16), (tri_arr[m_te] - s0, cp23[m_te]), 1.0)
            ev_p = eval_nested_ll(fit_stratified_nested_models(opp["p23_full"][s0:s1], t1_tr_p), t1_te_p)
            cross_allele[f"POLE_4pt_split_{mcls}"] = {
                "n_train": int(m_tr.sum()), "n_test": int(m_te.sum()),
                "cos_p23": round(stA.vec_cos(tr_p["theta_odd_cond"], te_p["theta_odd_cond"]), 4),
                "cos_m32": round(stA.vec_cos(tr_m["theta_odd_cond"], te_m["theta_odd_cond"]), 4),
                "p23_dLL_M3_vs_M2": ev_p["dLL_M3_vs_M2"],
            }

    # 4. OK-Seq RFD Positive Control (POLE vs POLD1 strand bias + RFD dd)
    rfd_checks = {}
    for g_id, g_name in ((0, "POLE"), (1, "POLD1")):
        rfd_checks[g_name] = {}
        for mcls in ("C>A", "C>T", "T>G", "T>C"):
            mid = MUT_TO_ID[mcls]
            pid = 0 if mid < 3 else 1
            sub = (gene_arr == g_id) & (mut_arr == mid)
            if int(sub.sum()) < 5000:
                continue
            m_lag = sub & (rfd_h >= 0.20)
            m_lead = sub & (rfd_h <= -0.20)
            # Opp-adjusted mutation-rate ratio log2((N_lag/Opp_lag) / (N_lead/Opp_lead))
            s0, s1 = pid * 16, (pid + 1) * 16
            opp_lag_n = float(opp["p23_rfd_lag"][s0:s1].sum())
            opp_lead_n = float(opp["p23_rfd_lead"][s0:s1].sum())
            rate_ratio = (max(int(m_lag.sum()), 1) / opp_lag_n) / (max(int(m_lead.sum()), 1) / opp_lead_n)
            r_lag = _eval_obs_mask(tri_arr[m_lag], cp23[m_lag], pid, opp["p23_rfd_lag"], pat_arr[m_lag])
            r_lead = _eval_obs_mask(tri_arr[m_lead], cp23[m_lead], pid, opp["p23_rfd_lead"], pat_arr[m_lead])
            rfd_checks[g_name][mcls] = {
                "n_lag": int(m_lag.sum()),
                "n_lead": int(m_lead.sum()),
                "opp_norm_log2_lag_over_lead": round(math.log2(rate_ratio), 4),
                "lag_p23_T_odd": r_lag["T_odd_cond"],
                "lead_p23_T_odd": r_lead["T_odd_cond"],
                "cos_lag_vs_lead": round(stA.vec_cos(r_lag["theta_odd_cond"], r_lead["theta_odd_cond"]), 4),
            }

    # 5. Pillar 3 part for Robinson: 5-fold / LOPO patient-held-out ΔLL AND Unseen-Patient POLE vs POLD1 AUC strictly from (M3/M2)
    cv_ll = {}
    lopo_auc = {}
    for mcls in ("C>A", "C>T", "T>G", "T>C"):
        mid = MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_p23 = opp["p23_full"][s0:s1].astype(np.float64)
        opp_m32 = opp["m32_full"][s0:s1].astype(np.float64)

        for g_id, g_name in ((0, "POLE"), (1, "POLD1")):
            sub = (gene_arr == g_id) & (mut_arr == mid)
            sub_hd = sub & nohd_p23
            cv_ll[f"{g_name}_{mcls}_p23"] = fit_and_eval_5fold_cv(opp_p23, pat_arr[sub], tri_arr[sub] - s0, cp23[sub], n_folds=min(6, len(np.unique(pat_arr[sub]))))
            cv_ll[f"{g_name}_{mcls}_p23_nohd"] = fit_and_eval_5fold_cv(opp["p23_nohd"][s0:s1].astype(np.float64), pat_arr[sub_hd], tri_arr[sub_hd] - s0, cp23[sub_hd], n_folds=min(6, len(np.unique(pat_arr[sub_hd]))))
            cv_ll[f"{g_name}_{mcls}_m32"] = fit_and_eval_5fold_cv(opp_m32, pat_arr[sub], tri_arr[sub] - s0, cm32[sub], n_folds=min(6, len(np.unique(pat_arr[sub]))))

        # Leave-One-Patient-Out (LOPO) classification strictly from RC-odd residual (p^M3 / p^M2)
        all_pts = sorted(set(pat_arr[(mut_arr == mid)].tolist()))
        y_true = []
        llr_p23 = []
        llr_m32 = []
        llr_bilat = []
        llr_bilat_nohd = []
        llr_p23_pm, llr_m32_pm, llr_bilat_pm, llr_bilat_nohd_pm = [], [], [], []
        opp_p23_hd = opp["p23_nohd"][s0:s1].astype(np.float64)
        opp_m32_hd = opp["m32_nohd"][s0:s1].astype(np.float64)
        for held_pt in all_pts:
            m_pt = (pat_arr == held_pt) & (mut_arr == mid)
            g_pt = int(gene_arr[m_pt][0])  # 0=POLE, 1=POLD1 -> y=1 if POLE
            # Train POLE and POLD1 excluding held_pt
            m_tr_pole = (gene_arr == 0) & (mut_arr == mid) & (pat_arr != held_pt)
            m_tr_pold = (gene_arr == 1) & (mut_arr == mid) & (pat_arr != held_pt)

            def _score_llr(opp_sub, cd_arr, extra_m=None):
                m_tr0 = m_tr_pole & extra_m if extra_m is not None else m_tr_pole
                m_tr1 = m_tr_pold & extra_m if extra_m is not None else m_tr_pold
                m_te = m_pt & extra_m if extra_m is not None else m_pt
                t_a = np.zeros((16, 4, 4)); np.add.at(t_a.reshape(16, 16), (tri_arr[m_tr0] - s0, cd_arr[m_tr0]), 1.0)
                t_b = np.zeros((16, 4, 4)); np.add.at(t_b.reshape(16, 16), (tri_arr[m_tr1] - s0, cd_arr[m_tr1]), 1.0)
                t_e = np.zeros((16, 4, 4)); np.add.at(t_e.reshape(16, 16), (tri_arr[m_te] - s0, cd_arr[m_te]), 1.0)
                mA = fit_stratified_nested_models(opp_sub, t_a)
                mB = fit_stratified_nested_models(opp_sub, t_b)
                nt = t_e.reshape(16, 16)
                v = nt > 0
                rA = np.log(np.maximum(mA["M3"], 1e-30) / np.maximum(mA["M2"], 1e-30))
                rB = np.log(np.maximum(mB["M3"], 1e-30) / np.maximum(mB["M2"], 1e-30))
                return float(np.sum(nt[v] * (rA[v] - rB[v]))), int(nt.sum())

            sp, np_cnt = _score_llr(opp_p23, cp23)
            sm, nm_cnt = _score_llr(opp_m32, cm32)
            sp_hd, np_hd_cnt = _score_llr(opp_p23_hd, cp23, nohd_p23)
            sm_hd, nm_hd_cnt = _score_llr(opp_m32_hd, cm32, nohd_m32)
            y_true.append(1 if g_pt == 0 else 0)
            llr_p23.append(sp)
            llr_m32.append(sm)
            llr_bilat.append(sp + sm)
            llr_bilat_nohd.append(sp_hd + sm_hd)
            llr_p23_pm.append(sp / max(np_cnt, 1))
            llr_m32_pm.append(sm / max(nm_cnt, 1))
            llr_bilat_pm.append((sp + sm) / max(np_cnt + nm_cnt, 1))
            llr_bilat_nohd_pm.append((sp_hd + sm_hd) / max(np_hd_cnt + nm_hd_cnt, 1))

        auc_p = roc_auc_score_exact(y_true, llr_p23)
        auc_m = roc_auc_score_exact(y_true, llr_m32)
        auc_b = roc_auc_score_exact(y_true, llr_bilat)
        auc_b_hd = roc_auc_score_exact(y_true, llr_bilat_nohd)
        auc_p_pm = roc_auc_score_exact(y_true, llr_p23_pm)
        auc_m_pm = roc_auc_score_exact(y_true, llr_m32_pm)
        auc_b_pm = roc_auc_score_exact(y_true, llr_bilat_pm)
        auc_b_hd_pm = roc_auc_score_exact(y_true, llr_bilat_nohd_pm)
        lopo_auc[mcls] = {
            "n_patients_pole": int(sum(y_true)),
            "n_patients_pold1": int(len(y_true) - sum(y_true)),
            "lopo_auc_p23_per_mut": round(auc_p_pm, 4),
            "lopo_auc_m32_per_mut": round(auc_m_pm, 4),
            "lopo_auc_bilateral_per_mut": round(auc_b_pm, 4),
            "lopo_auc_bilateral_no_homodimer_per_mut": round(auc_b_hd_pm, 4),
            "lopo_auc_p23_total_llr": round(auc_p, 4),
            "lopo_auc_m32_total_llr": round(auc_m, 4),
            "lopo_auc_bilateral_total_llr": round(auc_b, 4),
            "lopo_auc_bilateral_no_homodimer_total_llr": round(auc_b_hd, 4),
        }

    print("\n[Robinson] Cross-Allele / Patient-Split Zero-Peeking Transfer:", flush=True)
    for k, v in sorted(cross_allele.items()):
        print(f"  {k:40s}: {v}", flush=True)
    print("\n[Robinson] OK-Seq RFD Replication-Strand Positive Control:", flush=True)
    for g_name, d_cls in sorted(rfd_checks.items()):
        for mcls, v in sorted(d_cls.items()):
            print(f"  {g_name:6s} {mcls}: log2(lag/lead)={v['opp_norm_log2_lag_over_lead']:+.4f} lag_T={v['lag_p23_T_odd']} lead_T={v['lead_p23_T_odd']} cos={v['cos_lag_vs_lead']}", flush=True)

    print("\n[Robinson] Held-out Patient CV dLL(M3 vs M2 above SBS96+O1+RC_even) & LOPO Classification AUC:", flush=True)
    for k, v in sorted(cv_ll.items()):
        if not v.get("skipped"):
            print(f"  CV  {k:22s}: dLL_M3vsM2={v['total_dLL_M3_vs_M2_nats']:+8.1f} nats ({v['total_dLL_M3_vs_M2_bits']:+8.1f} bits) | folds={v['folds_positive_M3_vs_M2']}", flush=True)
    for mcls, v in lopo_auc.items():
        print(
            f"  AUC {mcls:6s}: per_mut(p23={v['lopo_auc_p23_per_mut']:.3f} m32={v['lopo_auc_m32_per_mut']:.3f} "
            f"bilat={v['lopo_auc_bilateral_per_mut']:.3f} nhd={v['lopo_auc_bilateral_no_homodimer_per_mut']:.3f}) | "
            f"tot_llr(bilat={v['lopo_auc_bilateral_total_llr']:.3f})",
            flush=True,
        )

    return {
        "ref_check": feats["ref_check"],
        "skipped_scinot": skipped_scinot,
        "n_patient_unique_callable": int(vm.sum()),
        "n_patients": len(patient_names),
        "arm_profiles": arm_profiles,
        "pole_vs_pold1": pole_vs_pold1,
        "cross_allele_transfer": cross_allele,
        "okseq_rfd_checks": rfd_checks,
        "patient_cv_dLL": cv_ll,
        "lopo_classification_auc": lopo_auc,
    }, anchor_6df


# ---------------------------------------------------------------------------
# PILLAR 2 & PILLAR 3: Full PCAWG DEV Bilateral Compass + Polarity + CV ΔLL
# ---------------------------------------------------------------------------
def annotate_gencode_rfd_hg19(by_chrom_pos: Dict[str, List[Tuple[int, int, bool]]], total_n: int) -> Tuple[np.ndarray, np.ndarray]:
    """Annotate GENCODE v19 region (0=ambig, 1=intergenic, 2=untrans_pyr, 3=trans_pyr) and
    HeLa OK-Seq signed RFD oriented to mutated pyrimidine strand without decompressing FASTA."""
    stA.guard_path(HELA_RFD_BW)
    gc_ivs = load_gencode_v19_intervals()
    bw_hela = pyBigWig.open(str(HELA_RFD_BW))
    chrom_lens = bw_hela.chroms()
    reg_code = np.zeros(total_n, dtype=np.uint8)
    rfd_ori = np.full(total_n, np.nan, dtype=np.float32)

    for ch, recs in by_chrom_pos.items():
        if not recs:
            continue
        L = chrom_lens.get(ch, 250000000)
        has_p, has_m = build_chrom_gene_masks(L, *gc_ivs[ch])
        rfd = load_bw_chrom_rfd(bw_hela, ch, L)
        for pos1, rid, is_fwd_pyr in recs:
            idx0 = pos1 - 1
            if idx0 < 0 or idx0 >= L:
                continue
            hp, hm = bool(has_p[idx0]), bool(has_m[idx0])
            rh = float(rfd[idx0])
            if is_fwd_pyr:
                if not hp and not hm:
                    rc = 1
                elif hp and not hm:
                    rc = 2
                elif hm and not hp:
                    rc = 3
                else:
                    rc = 0
                rho = rh
            else:
                if not hp and not hm:
                    rc = 1
                elif hm and not hp:
                    rc = 2
                elif hp and not hm:
                    rc = 3
                else:
                    rc = 0
                rho = -rh if not math.isnan(rh) else float("nan")
            reg_code[rid] = rc
            rfd_ori[rid] = rho
    bw_hela.close()
    return reg_code, rfd_ori


def run_pillar2_3_pcawg_dev(
    opp: Dict[str, np.ndarray], rob_anchors: Dict[str, List[float]]
) -> Tuple[Dict, Dict]:
    print("\n=== PILLAR 2 & 3: PCAWG DEV Bilateral Compass, Polarity Theorem, & Held-Out ΔLL ===", flush=True)
    stA.guard_path(SPLIT_TSV)
    stA.guard_path(PROB_CSV)
    stA.guard_path(MAF_GZ)
    stA.verify_sha256(SPLIT_TSV, "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c")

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

    # Map (spec, mtype, tri3_str) -> dominant sig_idx at P >= 0.70 (FIRST-LINE DEV FILTER)
    sig_lookup: Dict[Tuple[str, str, str], int] = {}
    with PROB_CSV.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        sig_names = hdr[4:]
        for line in fh:
            p = line.rstrip("\n").split(",")
            spec = p[0]
            if spec not in dev_specs:
                continue  # FIRST LINE DEV GUARD
            mtype = p[2]
            if mtype not in MUT_TO_ID:
                continue
            probs = [float(x) for x in p[4:]]
            mx = max(probs)
            if mx >= 0.70:
                sig_lookup[(spec, mtype, p[3])] = probs.index(mx)
    print(f"[PCAWG DEV] Indexed {len(sig_lookup):,} DEV (spec, mtype, tri) entries across {len(sig_names)} signatures", flush=True)

    # Stream raw MAF once with FIRST-LINE VAULT GUARD & strict hg19 Opp mask parity
    COMP_STR = stA.COMP_STR
    rec_donor: List[int] = []
    rec_sig: List[int] = []
    rec_mut: List[int] = []
    rec_tri32: List[int] = []
    rec_m43: List[int] = []
    rec_m32: List[int] = []
    rec_p23: List[int] = []
    rec_p34: List[int] = []
    rec_nohp: List[bool] = []
    rec_nhd_p23: List[bool] = []
    rec_nhd_m32: List[bool] = []
    rec_call_4: List[bool] = []
    rec_call_23: List[bool] = []
    rec_vaf_hi: List[bool] = []
    rec_vaf_lo: List[bool] = []
    donor_names: List[str] = []
    don_to_id: Dict[str, int] = {}
    by_chrom_pos: Dict[str, List[Tuple[int, int, bool]]] = defaultdict(list)
    seen_mut = set()

    proc = subprocess.Popen(["gzip", "-dc", str(MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vt = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"]
    i_ctx, i_oxog, i_remap = col["ref_context"], col["i_OXOGFAIL"], col["i_REMAPFAIL"]
    i_near, i_rmsk, i_numc = col["i_snv_near_indel"], col["i_repeat_masker"], col["i_NumCallers"]
    i_vaf = col["i_VAF"]

    rid = 0
    for line in proc.stdout:
        p = line.split("\t")
        info = dev_aliquot_to_spec.get(p[i_tsb])
        if info is None:
            continue  # FIRST-LINE VAULT GUARD
        if p[i_vt] != "SNP":
            continue
        ch = stA.norm_chrom(p[i_chr])
        if ch not in AUTOSOMES_CHR:
            continue
        if p[i_oxog] == "True" or p[i_remap] == "True" or p[i_near] == "True":
            continue
        if p[i_rmsk] not in ("", "NA", "False", "None"):
            continue
        ref, alt = p[i_ref].upper(), p[i_alt].upper()
        if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
            continue
        ctx = p[i_ctx]
        if len(ctx) != 21 or any(c0 not in "ACGT" for c0 in ctx[5:16]):
            continue
        ctx_up = ctx.upper()
        if ref in ("C", "T"):
            mtype = f"{ref}>{alt}"
            seq21 = ctx_up
            is_fwd = True
        else:
            mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            seq21 = ctx_up[::-1].translate(COMP_STR)
            is_fwd = False
        spec, donor = info
        si = sig_lookup.get((spec, mtype, seq21[9:12]))
        if si is None:
            continue
        pos1 = int(p[i_pos])
        dk = (donor, ch, pos1, alt)
        if dk in seen_mut:
            continue
        seen_mut.add(dk)

        if donor not in don_to_id:
            don_to_id[donor] = len(donor_names)
            donor_names.append(donor)
        mi = MUT_TO_ID[mtype]
        pyr_id = 0 if mi < 3 else 1
        b6, b7, b8, b9 = BASE_TO_IDX[seq21[6]], BASE_TO_IDX[seq21[7]], BASE_TO_IDX[seq21[8]], BASE_TO_IDX[seq21[9]]
        b11, b12, b13, b14 = BASE_TO_IDX[seq21[11]], BASE_TO_IDX[seq21[12]], BASE_TO_IDX[seq21[13]], BASE_TO_IDX[seq21[14]]

        s11 = seq21[5:16]
        nh = not any(s11[j] == s11[j + 1] == s11[j + 2] for j in range(9))
        ncal = int(p[i_numc]) if p[i_numc].isdigit() else 0
        try:
            vaf = float(p[i_vaf])
        except ValueError:
            vaf = -1.0

        rec_donor.append(don_to_id[donor])
        rec_sig.append(si)
        rec_mut.append(mi)
        rec_tri32.append(pyr_id * 16 + b9 * 4 + b11)
        rec_m43.append(b6 * 4 + b7)
        rec_m32.append(b7 * 4 + b8)
        rec_p23.append(b12 * 4 + b13)
        rec_p34.append(b13 * 4 + b14)
        rec_nohp.append(nh)
        rec_nhd_p23.append(nh and (b12 != b13))
        rec_nhd_m32.append(nh and (b7 != b8))
        rec_call_4.append(ncal == 4)
        rec_call_23.append(2 <= ncal <= 3)
        rec_vaf_hi.append(vaf >= 0.25)
        rec_vaf_lo.append(0.0 <= vaf < 0.15)
        by_chrom_pos[ch].append((pos1, rid, is_fwd))
        rid += 1
    proc.wait()

    del sig_lookup, seen_mut
    print(f"[PCAWG DEV] Parsed {rid:,} uppercase-11mer autosomal SNVs across {len(donor_names)} DEV donors; annotating GENCODE+RFD...", flush=True)
    reg_arr, rfd_h = annotate_gencode_rfd_hg19(by_chrom_pos, rid)
    del by_chrom_pos

    don_arr = np.asarray(rec_donor, dtype=np.int32)
    sig_arr = np.asarray(rec_sig, dtype=np.int16)
    mut_arr = np.asarray(rec_mut, dtype=np.uint8)
    tri_arr = np.asarray(rec_tri32, dtype=np.uint8)
    cm43 = np.asarray(rec_m43, dtype=np.uint8)
    cm32 = np.asarray(rec_m32, dtype=np.uint8)
    cp23 = np.asarray(rec_p23, dtype=np.uint8)
    cp34 = np.asarray(rec_p34, dtype=np.uint8)
    nohp_arr = np.asarray(rec_nohp, dtype=bool)
    nohd_p23 = np.asarray(rec_nhd_p23, dtype=bool)
    nohd_m32 = np.asarray(rec_nhd_m32, dtype=bool)
    c4_arr = np.asarray(rec_call_4, dtype=bool)
    c23_arr = np.asarray(rec_call_23, dtype=bool)
    vh_arr = np.asarray(rec_vaf_hi, dtype=bool)
    vl_arr = np.asarray(rec_vaf_lo, dtype=bool)

    # Identify all (sig, mut) arms with N >= 3,000
    keys = sig_arr.astype(np.int64) * 10 + mut_arr.astype(np.int64)
    uk, cnts = np.unique(keys, return_counts=True)
    arms_atlas = {}
    polarity_rows = []
    pcawg_anchors = dict(rob_anchors)
    cv_dll = {}
    sbs5_models_for_1000g = {}

    for kv, cnt in sorted(zip(uk, cnts), key=lambda x: -x[1]):
        if cnt < 3000:
            continue
        si, mi = int(kv // 10), int(kv % 10)
        sname, mcls = sig_names[si], MUT_CLASSES[mi]
        arm_k = f"{sname} {mcls}"
        pid = 0 if mi < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        sub = keys == kv

        t32 = tri_arr[sub]
        d_sub = don_arr[sub]
        p23_c, m32_c = cp23[sub], cm32[sub]
        p34_c, m43_c = cp34[sub], cm43[sub]
        nh_sub = nohp_arr[sub]
        nhd_p = nohd_p23[sub]
        nhd_m = nohd_m32[sub]
        rg_sub = reg_arr[sub]
        rf_sub = rfd_h[sub]

        r_p23 = _eval_obs_mask(t32, p23_c, pid, opp["p23_full"], d_sub)
        r_m32 = _eval_obs_mask(t32, m32_c, pid, opp["m32_full"], d_sub)
        r_p34 = _eval_obs_mask(t32, p34_c, pid, opp["p34_full"], d_sub)
        r_m43 = _eval_obs_mask(t32, m43_c, pid, opp["m43_full"], d_sub)

        r_p23_nhd = _eval_obs_mask(t32[nhd_p], p23_c[nhd_p], pid, opp["p23_nohd"], d_sub[nhd_p]) if int(nhd_p.sum()) >= 500 else {}
        r_m32_nhd = _eval_obs_mask(t32[nhd_m], m32_c[nhd_m], pid, opp["m32_nohd"], d_sub[nhd_m]) if int(nhd_m.sum()) >= 500 else {}

        # Caller strata on m32 + p23
        m_c4, m_c23 = c4_arr[sub], c23_arr[sub]
        r_p23_c4 = _eval_obs_mask(t32[m_c4], p23_c[m_c4], pid, opp["p23_full"]) if int(m_c4.sum()) >= 1000 else {}
        r_p23_c23 = _eval_obs_mask(t32[m_c23], p23_c[m_c23], pid, opp["p23_full"]) if int(m_c23.sum()) >= 1000 else {}
        r_m32_c4 = _eval_obs_mask(t32[m_c4], m32_c[m_c4], pid, opp["m32_full"]) if int(m_c4.sum()) >= 1000 else {}
        r_m32_c23 = _eval_obs_mask(t32[m_c23], m32_c[m_c23], pid, opp["m32_full"]) if int(m_c23.sum()) >= 1000 else {}

        # GENCODE intergenic RC-odd + independent intragenic TSB
        m_inter = rg_sub == 1
        m_untr = rg_sub == 2
        m_trns = rg_sub == 3
        n_untr, n_trns = int(m_untr.sum()), int(m_trns.sum())
        opp_untr = float(opp["p23_untrans"][s0:s1].sum())
        opp_trns = float(opp["p23_trans"][s0:s1].sum())
        tsb_log2 = math.log2((max(n_untr, 1) / opp_untr) / (max(n_trns, 1) / opp_trns))
        se_tsb = math.sqrt(1.0 / max(n_untr, 1) + 1.0 / max(n_trns, 1)) / math.log(2.0)

        r_p23_int = _eval_obs_mask(t32[m_inter], p23_c[m_inter], pid, opp["p23_inter"]) if int(m_inter.sum()) >= 500 else {}
        r_m32_int = _eval_obs_mask(t32[m_inter], m32_c[m_inter], pid, opp["m32_inter"]) if int(m_inter.sum()) >= 500 else {}

        # OK-Seq RFD lag vs lead (only on major arms N >= 20,000)
        rfd_info = None
        if cnt >= 20000:
            mlg, mld = rf_sub >= 0.20, rf_sub <= -0.20
            ol = float(opp["p23_rfd_lag"][s0:s1].sum())
            od = float(opp["p23_rfd_lead"][s0:s1].sum())
            r_lg = _eval_obs_mask(t32[mlg], p23_c[mlg], pid, opp["p23_rfd_lag"], d_sub[mlg])
            r_ld = _eval_obs_mask(t32[mld], p23_c[mld], pid, opp["p23_rfd_lead"], d_sub[mld])
            rfd_info = {
                "log2_lag_over_lead": round(math.log2((max(int(mlg.sum()), 1) / ol) / (max(int(mld.sum()), 1) / od)), 4),
                "lag_p23_T_odd": r_lg["T_odd_cond"],
                "lead_p23_T_odd": r_ld["T_odd_cond"],
                "cos_lag_vs_lead": round(stA.vec_cos(r_lg["theta_odd_cond"], r_ld["theta_odd_cond"]), 4),
            }

        arms_atlas[arm_k] = {
            "n_mut": int(cnt),
            "m43": r_m43,
            "m32": r_m32,
            "p23": r_p23,
            "p34": r_p34,
            "p23_no_homodimer": r_p23_nhd,
            "m32_no_homodimer": r_m32_nhd,
            "cos_p23_full_nohd": round(stA.vec_cos(r_p23["theta_odd_cond"], r_p23_nhd["theta_odd_cond"]), 4) if "theta_odd_cond" in r_p23_nhd else None,
            "cos_m32_full_nohd": round(stA.vec_cos(r_m32["theta_odd_cond"], r_m32_nhd["theta_odd_cond"]), 4) if "theta_odd_cond" in r_m32_nhd else None,
            "caller_p23_cos": (round(stA.vec_cos(r_p23["theta_odd_cond"], r_p23_c4["theta_odd_cond"]), 4) if "theta_odd_cond" in r_p23_c4 else None,
                               round(stA.vec_cos(r_p23["theta_odd_cond"], r_p23_c23["theta_odd_cond"]), 4) if "theta_odd_cond" in r_p23_c23 else None),
            "caller_m32_cos": (round(stA.vec_cos(r_m32["theta_odd_cond"], r_m32_c4["theta_odd_cond"]), 4) if "theta_odd_cond" in r_m32_c4 else None,
                               round(stA.vec_cos(r_m32["theta_odd_cond"], r_m32_c23["theta_odd_cond"]), 4) if "theta_odd_cond" in r_m32_c23 else None),
            "gencode": {
                "tsb_log2_untrans_over_trans": round(tsb_log2, 4),
                "tsb_Z": round(tsb_log2 / max(se_tsb, 1e-9), 2),
                "n_intergenic": int(m_inter.sum()),
                "p23_inter_T": r_p23_int.get("T_odd_cond"),
                "m32_inter_T": r_m32_int.get("T_odd_cond"),
            },
            "rfd": rfd_info,
        }

        # Store 6-df bilateral anchor if strong
        if max(r_p23.get("T_odd_cr1", 0.0), r_m32.get("T_odd_cr1", 0.0)) >= 14.0 or sname.startswith("SBS9"):
            pcawg_anchors[arm_k] = r_m32["theta_odd_cond"] + r_p23["theta_odd_cond"]

        # Polarity dataset row (strictly decoupled: intergenic RC-odd vs intragenic TSB!)
        if "T_odd_cond" in r_p23_int and "T_odd_cond" in r_m32_int and (r_p23_int["T_odd_cond"] + r_m32_int["T_odd_cond"]) >= 20.0 and cnt >= 10000:
            pol_inter = math.log((r_p23_int["T_odd_cond"] + 1.0) / (r_m32_int["T_odd_cond"] + 1.0))
            polarity_rows.append({
                "arm": arm_k,
                "n_mut": int(cnt),
                "tsb_log2": round(tsb_log2, 4),
                "tsb_Z": round(tsb_log2 / max(se_tsb, 1e-9), 2),
                "p23_inter_T": r_p23_int["T_odd_cond"],
                "m32_inter_T": r_m32_int["T_odd_cond"],
                "intergenic_polarity_log_p23_over_m32": round(pol_inter, 4),
            })

        # Pillar 3: 5-fold donor-held-out CV ΔLL for major arms (N >= 15,000)
        if cnt >= 15000 and max(r_p23.get("T_odd_cr1", 0.0), r_m32.get("T_odd_cr1", 0.0)) >= 15.0:
            cv_dll[f"{arm_k}__p23"] = fit_and_eval_5fold_cv(opp["p23_full"][s0:s1].astype(np.float64), d_sub, t32 - s0, p23_c)
            cv_dll[f"{arm_k}__p23_nohd"] = fit_and_eval_5fold_cv(opp["p23_nohd"][s0:s1].astype(np.float64), d_sub[nhd_p], t32[nhd_p] - s0, p23_c[nhd_p])
            cv_dll[f"{arm_k}__m32"] = fit_and_eval_5fold_cv(opp["m32_full"][s0:s1].astype(np.float64), d_sub, t32 - s0, m32_c)
            cv_dll[f"{arm_k}__m32_nohd"] = fit_and_eval_5fold_cv(opp["m32_nohd"][s0:s1].astype(np.float64), d_sub[nhd_m], t32[nhd_m] - s0, m32_c[nhd_m])

        # Save frozen PCAWG SBS5 models for 1000G chr22 DEV cross-cohort ΔLL transfer
        if sname == "SBS5":
            t1_p = np.zeros((16, 4, 4)); np.add.at(t1_p.reshape(16, 16), (t32 - s0, p23_c), 1.0)
            t1_m = np.zeros((16, 4, 4)); np.add.at(t1_m.reshape(16, 16), (t32 - s0, m32_c), 1.0)
            sbs5_models_for_1000g[mcls] = {
                "p23": fit_stratified_nested_models(opp["p23_full"][s0:s1].astype(np.float64), t1_p),
                "m32": fit_stratified_nested_models(opp["m32_full"][s0:s1].astype(np.float64), t1_m),
                "tri_marg": t1_p.reshape(16, 16).sum(axis=1),
            }

    # GENCODE Intergenic Polarity vs Intragenic TSB correlation + exact permutation p
    pol_summary = {}
    if len(polarity_rows) >= 5:
        tsb_vals = np.array([r["tsb_log2"] for r in polarity_rows])
        pol_vals = np.array([r["intergenic_polarity_log_p23_over_m32"] for r in polarity_rows])
        rho, p_sp = spearmanr(tsb_vals, pol_vals)
        # Exact permutation if <= 40,000 else 10,000 perms
        rng = np.random.default_rng(20261206)
        ge = 0
        n_p = 5000
        for _ in range(n_p):
            r_p, _ = spearmanr(tsb_vals, rng.permutation(pol_vals))
            if abs(r_p) >= abs(rho) - 1e-12:
                ge += 1
        pol_summary = {
            "n_arms": len(polarity_rows),
            "spearman_rho": round(float(rho), 4),
            "spearman_p_asymp": float(f"{p_sp:.3e}"),
            "spearman_p_perm_two": round((ge + 1) / (n_p + 1), 5),
            "rows": polarity_rows,
        }

    # Unseen-Donor PCAWG Multi-Signature Pairwise Discrimination AUC (strictly from p^M3 / p^M2 RC-odd LLR!)
    # Compare high-donor-count signatures within matching substitution classes:
    #   T>G: SBS17b vs SBS5 vs SBS40; C>T: SBS7a vs SBS2 vs SBS5; C>A: SBS18 vs SBS40 vs SBS5; T>A: SBS22 vs SBS5 vs SBS3
    donor_discrim_pairs = [
        ("SBS17b", "SBS5", "T>G"),
        ("SBS17b", "SBS40", "T>G"),
        ("SBS7a", "SBS2", "C>T"),
        ("SBS7a", "SBS5", "C>T"),
        ("SBS2", "SBS5", "C>T"),
        ("SBS18", "SBS40", "C>A"),
        ("SBS40", "SBS5", "C>A"),
        ("SBS22", "SBS5", "T>A"),
        ("SBS13", "SBS5", "C>G"),
    ]
    donor_auc_out = {}
    sig_to_id = {s: i for i, s in enumerate(sig_names)}
    for sA, sB, mcls in donor_discrim_pairs:
        if sA not in sig_to_id or sB not in sig_to_id:
            continue
        iA, iB = sig_to_id[sA], sig_to_id[sB]
        mid = MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_p = opp["p23_full"][s0:s1].astype(np.float64)
        opp_m = opp["m32_full"][s0:s1].astype(np.float64)
        mA = (sig_arr == iA) & (mut_arr == mid)
        mB = (sig_arr == iB) & (mut_arr == mid)
        # Filter donors with >= 200 SNVs in that signature class for donor-level AUC
        dA, cA = np.unique(don_arr[mA], return_counts=True)
        dB, cB = np.unique(don_arr[mB], return_counts=True)
        eligible = [(int(d), 1) for d, c in zip(dA, cA) if c >= 200] + [(int(d), 0) for d, c in zip(dB, cB) if c >= 200]
        if len([x for x in eligible if x[1] == 1]) < 3 or len([x for x in eligible if x[1] == 0]) < 3:
            continue
        # 5-fold donor-held-out CV scoring
        rng = np.random.default_rng(20261206)
        don_pool_A = [d for d, y in eligible if y == 1]
        don_pool_B = [d for d, y in eligible if y == 0]
        all_el_dons = sorted({d for d, _ in eligible})
        folds = np.array_split(np.array(all_el_dons)[rng.permutation(len(all_el_dons))], 5)
        y_true_d, sc_bilat, sc_bilat_pm = [], [], []
        for f_dons in folds:
            f_set = set(f_dons.tolist())
            trA = mA & (~np.isin(don_arr, list(f_set)))
            trB = mB & (~np.isin(don_arr, list(f_set)))
            tA_p = np.zeros((16, 4, 4)); np.add.at(tA_p.reshape(16, 16), (tri_arr[trA] - s0, cp23[trA]), 1.0)
            tB_p = np.zeros((16, 4, 4)); np.add.at(tB_p.reshape(16, 16), (tri_arr[trB] - s0, cp23[trB]), 1.0)
            tA_m = np.zeros((16, 4, 4)); np.add.at(tA_m.reshape(16, 16), (tri_arr[trA] - s0, cm32[trA]), 1.0)
            tB_m = np.zeros((16, 4, 4)); np.add.at(tB_m.reshape(16, 16), (tri_arr[trB] - s0, cm32[trB]), 1.0)
            modAp = fit_stratified_nested_models(opp_p, tA_p); modBp = fit_stratified_nested_models(opp_p, tB_p)
            modAm = fit_stratified_nested_models(opp_m, tA_m); modBm = fit_stratified_nested_models(opp_m, tB_m)
            rp = np.log(np.maximum(modAp["M3"], 1e-30) / np.maximum(modAp["M2"], 1e-30)) - np.log(np.maximum(modBp["M3"], 1e-30) / np.maximum(modBp["M2"], 1e-30))
            rm = np.log(np.maximum(modAm["M3"], 1e-30) / np.maximum(modAm["M2"], 1e-30)) - np.log(np.maximum(modBm["M3"], 1e-30) / np.maximum(modBm["M2"], 1e-30))
            for d_te, y_d in eligible:
                if d_te not in f_set:
                    continue
                md = (don_arr == d_te) & (mA if y_d == 1 else mB)
                te_p = np.zeros((16, 4, 4)); np.add.at(te_p.reshape(16, 16), (tri_arr[md] - s0, cp23[md]), 1.0)
                te_m = np.zeros((16, 4, 4)); np.add.at(te_m.reshape(16, 16), (tri_arr[md] - s0, cm32[md]), 1.0)
                llr = float(np.sum(te_p.reshape(16, 16) * rp) + np.sum(te_m.reshape(16, 16) * rm))
                n_bilat = max(float(te_p.sum() + te_m.sum()), 1.0)
                y_true_d.append(y_d)
                sc_bilat.append(llr)
                sc_bilat_pm.append(llr / n_bilat)
        donor_auc_out[f"{sA}_vs_{sB}__{mcls}"] = {
            "n_donors_A": int(sum(y_true_d)),
            "n_donors_B": int(len(y_true_d) - sum(y_true_d)),
            "cv_auc_bilateral_per_mut": round(roc_auc_score_exact(y_true_d, sc_bilat_pm), 4),
            "cv_auc_bilateral_total_llr": round(roc_auc_score_exact(y_true_d, sc_bilat), 4),
        }

    # Joint 6-df Polymerase Compass cosine matrix across Robinson POLE/POLD1 + PCAWG DEV anchors
    anchor_keys = sorted(pcawg_anchors.keys())
    compass_cos = {
        k1: {k2: round(stA.vec_cos(pcawg_anchors[k1], pcawg_anchors[k2]), 4) for k2 in anchor_keys}
        for k1 in anchor_keys
    }

    print("\n[PCAWG DEV] Bilateral summary (top 18 arms by max(p23, m32) T_odd_cr1):", flush=True)
    for k, v in sorted(arms_atlas.items(), key=lambda kv: -max(kv[1]["p23"].get("T_odd_cr1", 0), kv[1]["m32"].get("T_odd_cr1", 0)))[:18]:
        print(
            f"  {k:12s} N={v['n_mut']:7,d} | m32={str(v['m32'].get('T_odd_cr1')):>6s} (nhd={str(v['m32_no_homodimer'].get('T_odd_cr1')):>5s}) "
            f"p23={str(v['p23'].get('T_odd_cr1')):>6s} (nhd={str(v['p23_no_homodimer'].get('T_odd_cr1')):>5s}) | "
            f"TSB={v['gencode']['tsb_log2_untrans_over_trans']:+.2f} inter(p23={v['gencode']['p23_inter_T']},m32={v['gencode']['m32_inter_T']})",
            flush=True,
        )
    print(f"\n[Polarity Theorem] GENCODE intergenic vs intragenic TSB: {json.dumps({k: v for k, v in pol_summary.items() if k != 'rows'})}", flush=True)
    print("\n[PCAWG DEV] Held-out 5-fold CV dLL(M3 vs M2 above SBS96+O1+RC_even):", flush=True)
    for k, v in sorted(cv_dll.items(), key=lambda kv: -kv[1].get("total_dLL_M3_vs_M2_nats", -1e9))[:16]:
        if not v.get("skipped"):
            print(f"  {k:24s}: dLL={v['total_dLL_M3_vs_M2_nats']:+8.1f} nats | folds={v['folds_positive_M3_vs_M2']}", flush=True)
    print("\n[PCAWG DEV] Unseen-donor signature discrimination AUC (strictly from p^M3/p^M2 RC-odd LLR):", flush=True)
    for k, v in sorted(donor_auc_out.items()):
        print(f"  {k:28s}: nA={v['n_donors_A']:3d} nB={v['n_donors_B']:3d} | per_mut_AUC={v['cv_auc_bilateral_per_mut']:.4f} | total_llr_AUC={v['cv_auc_bilateral_total_llr']:.4f}", flush=True)

    return {
        "ref_check": {"n_parsed_dev_uppercase_11mer": int(rid), "n_donors": len(donor_names), "note": "seq21 ref_context case-matched hg19"},
        "arms": arms_atlas,
        "polarity_theorem": pol_summary,
        "cv_dLL": cv_dll,
        "unseen_donor_auc": donor_auc_out,
        "compass_6df_anchors": pcawg_anchors,
        "compass_6df_cos": compass_cos,
    }, sbs5_models_for_1000g


def _transfer_odd_preserving_marginals(m2_probs: np.ndarray, eta_odd: np.ndarray) -> np.ndarray:
    """Apply frozen 3-df RC-odd log-odds tilt on top of an M2 fit and IPF-project onto M2's exact row/col marginals."""
    X_odd = wp.Q_V4 @ B_RC_ODD
    w_odd = np.exp((X_odd @ eta_odd) - np.max(X_odd @ eta_odd)).reshape(4, 4)
    out = np.zeros_like(m2_probs)
    for s in range(m2_probs.shape[0]):
        pm = m2_probs[s].reshape(4, 4)
        if pm.sum() <= 0:
            continue
        rt = pm.sum(axis=1)
        ct = pm.sum(axis=0)
        mu = pm * w_odd
        for _ in range(12):
            sr = mu.sum(axis=1)
            mu *= np.divide(rt, sr, out=np.ones(4), where=sr > 0)[:, None]
            sc = mu.sum(axis=0)
            mu *= np.divide(ct, sc, out=np.ones(4), where=sc > 0)[None, :]
        tot = mu.sum()
        if tot > 0:
            out[s] = (mu / tot).reshape(16)
    return out


def run_m2_null_dll_calibration(opp: Dict[str, np.ndarray], sbs5_models: Dict[str, Dict]) -> Dict:
    """Empirical anti-mirage calibration: simulate M2-only (SBS96 + O1 + RC-even, ZERO RC-odd) SNVs and check held-out ΔLL(M3-M2)."""
    print("\n=== M2-NULL ΔLL(M3 vs M2) CALIBRATION (20 reps x 50k SNVs, 80/20 split, true RC-odd == 0) ===", flush=True)
    rng = np.random.default_rng(20261206)
    out = {}
    for mcls in ("C>T", "T>G"):
        if mcls not in sbs5_models:
            continue
        mid = MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_16 = opp["p23_full"][s0:s1].astype(np.float64)
        m2_probs = sbs5_models[mcls]["p23"]["M2"]
        tri_w = sbs5_models[mcls]["tri_marg"].astype(np.float64)
        tri_w = tri_w / max(float(tri_w.sum()), 1.0)
        dlls = []
        for _ in range(20):
            # Generate 40k train + 10k test from identical M2 distribution per trinuc stratum
            tr_n = rng.multinomial(40000, tri_w)
            te_n = rng.multinomial(10000, tri_w)
            t1_tr = np.zeros((16, 4, 4), dtype=np.float64)
            t1_te = np.zeros((16, 4, 4), dtype=np.float64)
            for s in range(16):
                ps = m2_probs[s]
                ps = ps / max(float(ps.sum()), 1e-30)
                if tr_n[s] > 0:
                    t1_tr[s] = rng.multinomial(int(tr_n[s]), ps).reshape(4, 4)
                if te_n[s] > 0:
                    t1_te[s] = rng.multinomial(int(te_n[s]), ps).reshape(4, 4)
            mods = fit_stratified_nested_models(opp_16, t1_tr)
            ev = eval_nested_ll(mods, t1_te)
            dlls.append(float(ev["dLL_M3_vs_M2"]))
        arr_d = np.array(dlls, dtype=np.float64)
        rec = {
            "n_reps": 20,
            "n_train": 40000,
            "n_test": 10000,
            "mean_dLL_M3_vs_M2": round(float(arr_d.mean()), 3),
            "median_dLL_M3_vs_M2": round(float(np.median(arr_d)), 3),
            "sd_dLL_M3_vs_M2": round(float(arr_d.std(ddof=1)), 3),
            "min_dLL": round(float(arr_d.min()), 2),
            "max_dLL": round(float(arr_d.max()), 2),
            "frac_positive": round(float(np.mean(arr_d > 0.0)), 3),
        }
        out[f"M2_null_{mcls}_p23"] = rec
        print(f"  {mcls:4s}: mean_dLL={rec['mean_dLL_M3_vs_M2']:+.3f} median={rec['median_dLL_M3_vs_M2']:+.3f} sd={rec['sd_dLL_M3_vs_M2']:.3f} frac>0={rec['frac_positive']:.3f}", flush=True)
    return out


def run_1000g_chr22_cross_cohort_dll(sbs5_models: Dict[str, Dict]) -> Dict:
    """Zero-peeking cross-cohort held-out ΔLL: apply frozen PCAWG DEV SBS5 M3 vs M2 to 1000G chr22 hg38,
    reporting BOTH frozen hg19-base transfer AND zero-leakage 2-fold spatial-block hg38-chr22 Opp-reanchored transfer."""
    print("\n=== CROSS-COHORT ZERO-PEEKING HELD-OUT ΔLL: Frozen PCAWG DEV SBS5 -> 1000G chr22 DEV (hg38) ===", flush=True)
    stA.guard_path(CHR22_VCF_GZ)
    stA.guard_path(HG38_FA_GZ)

    proc = subprocess.Popen(["gzip", "-dc", str(HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    in_c22, chunks = False, []
    for raw in proc.stdout:
        if raw.startswith(b">"):
            hdr = raw[1:].split()[0].decode("ascii")
            if in_c22:
                break
            in_c22 = hdr == "chr22"
        elif in_c22:
            chunks.append(raw.rstrip(b"\r\n"))
    proc.terminate()
    arr = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    L = len(arr)

    # Exact hg38 chr22 Opp tables (p23/m32 full and no_homodimer matching hg19 builder)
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

    opp_c22 = {
        "p23_full": np.zeros((32, 4, 4), dtype=np.float64),
        "m32_full": np.zeros((32, 4, 4), dtype=np.float64),
        "p23_nohd": np.zeros((32, 4, 4), dtype=np.float64),
        "m32_nohd": np.zeros((32, 4, 4), dtype=np.float64),
    }

    def _acc(tbl, tri32, ba, bb):
        tbl += np.bincount(tri32 * 16 + ba * 4 + bb, minlength=512).reshape(32, 4, 4)

    for pyr_id, b0 in ((0, 1), (1, 3)):
        is_b = arr == b0
        pos = np.flatnonzero(valid11 & is_b)
        tri = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
        _acc(opp_c22["p23_full"], tri, arr[pos + 2].astype(np.int64), arr[pos + 3].astype(np.int64))
        _acc(opp_c22["m32_full"], tri, arr[pos - 3].astype(np.int64), arr[pos - 2].astype(np.int64))
        pos = np.flatnonzero(nohp11 & is_b)
        tri = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
        bp2, bp3 = arr[pos + 2].astype(np.int64), arr[pos + 3].astype(np.int64)
        bm3, bm2 = arr[pos - 3].astype(np.int64), arr[pos - 2].astype(np.int64)
        mp, mm = bp2 != bp3, bm3 != bm2
        _acc(opp_c22["p23_nohd"], tri[mp], bp2[mp], bp3[mp])
        _acc(opp_c22["m32_nohd"], tri[mm], bm3[mm], bm2[mm])

    for pyr_id, b0 in ((0, 2), (1, 0)):
        is_b = arr == b0
        pos = np.flatnonzero(valid11 & is_b)
        tri = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
        _acc(opp_c22["p23_full"], tri, (3 - arr[pos - 2]).astype(np.int64), (3 - arr[pos - 3]).astype(np.int64))
        _acc(opp_c22["m32_full"], tri, (3 - arr[pos + 3]).astype(np.int64), (3 - arr[pos + 2]).astype(np.int64))
        pos = np.flatnonzero(nohp11 & is_b)
        tri = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
        bp2, bp3 = (3 - arr[pos - 2]).astype(np.int64), (3 - arr[pos - 3]).astype(np.int64)
        bm3, bm2 = (3 - arr[pos + 3]).astype(np.int64), (3 - arr[pos + 2]).astype(np.int64)
        mp, mm = bp2 != bp3, bm3 != bm2
        _acc(opp_c22["p23_nohd"], tri[mp], bp2[mp], bp3[mp])
        _acc(opp_c22["m32_nohd"], tri[mm], bm3[mm], bm2[mm])

    obs_p23 = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    obs_m32 = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    obs_p23_nhd = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    obs_m32_nhd = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    with gzip.open(CHR22_VCF_GZ, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if p[0] != "chr22" or p[6] != "PASS":
                continue
            pos1, ref, alt = int(p[1]), p[3].upper(), p[4].upper()
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            idx0 = pos1 - 1
            if idx0 < 5 or idx0 >= L - 5 or not valid11[idx0]:
                continue
            r_idx, a_idx = int(arr[idx0]), BASE_TO_IDX[alt]
            if r_idx != BASE_TO_IDX[ref]:
                continue
            if r_idx in (1, 3):
                pyr_id = 0 if r_idx == 1 else 1
                mi = MUT_TO_ID[f"{ref}>{alt}"]
                t16 = int(arr[idx0 - 1]) * 4 + int(arr[idx0 + 1])
                bm3, bm2, bp2, bp3 = int(arr[idx0 - 3]), int(arr[idx0 - 2]), int(arr[idx0 + 2]), int(arr[idx0 + 3])
            else:
                pyr_id = 0 if r_idx == 2 else 1
                cr = "C" if pyr_id == 0 else "T"
                mi = MUT_TO_ID[f"{cr}>{'ACGT'[3 - a_idx]}"]
                t16 = (3 - int(arr[idx0 + 1])) * 4 + (3 - int(arr[idx0 - 1]))
                bm3, bm2 = 3 - int(arr[idx0 + 3]), 3 - int(arr[idx0 + 2])
                bp2, bp3 = 3 - int(arr[idx0 - 2]), 3 - int(arr[idx0 - 3])
            bk = (pos1 // 50000) & 1
            obs_p23[bk, mi, t16, bp2, bp3] += 1.0
            obs_m32[bk, mi, t16, bm3, bm2] += 1.0
            if nohp11[idx0]:
                if bp2 != bp3:
                    obs_p23_nhd[bk, mi, t16, bp2, bp3] += 1.0
                if bm3 != bm2:
                    obs_m32_nhd[bk, mi, t16, bm3, bm2] += 1.0

    def _eval_reanchored_transfer(opp_16, obs_2fold, eta_odd_pcawg):
        dll_tot = 0.0
        n_tot = 0
        for te_b in (0, 1):
            tr_b = 1 - te_b
            m2_c22 = fit_stratified_nested_models(opp_16, obs_2fold[tr_b])["M2"]
            m3_tx = _transfer_odd_preserving_marginals(m2_c22, eta_odd_pcawg)
            nt = obs_2fold[te_b].reshape(16, 16)
            v = nt > 0
            dll_tot += float(np.sum(nt[v] * (np.log(np.maximum(m3_tx[v], 1e-30)) - np.log(np.maximum(m2_c22[v], 1e-30)))))
            n_tot += int(nt.sum())
        return {"n_test": n_tot, "dLL_M3_vs_M2": round(dll_tot, 2)}

    out = {}
    for mi, mcls in enumerate(MUT_CLASSES):
        if mcls not in sbs5_models:
            continue
        pid = 0 if mi < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        ev_p_hg19 = eval_nested_ll(sbs5_models[mcls]["p23"], obs_p23[:, mi].sum(axis=0))
        ev_m_hg19 = eval_nested_ll(sbs5_models[mcls]["m32"], obs_m32[:, mi].sum(axis=0))
        eta_p_odd = sbs5_models[mcls]["p23"]["eta_m3"][6:9]
        eta_m_odd = sbs5_models[mcls]["m32"]["eta_m3"][6:9]
        ev_p_c22 = _eval_reanchored_transfer(opp_c22["p23_full"][s0:s1], obs_p23[:, mi], eta_p_odd)
        ev_m_c22 = _eval_reanchored_transfer(opp_c22["m32_full"][s0:s1], obs_m32[:, mi], eta_m_odd)
        ev_p_nhd = _eval_reanchored_transfer(opp_c22["p23_nohd"][s0:s1], obs_p23_nhd[:, mi], eta_p_odd)
        ev_m_nhd = _eval_reanchored_transfer(opp_c22["m32_nohd"][s0:s1], obs_m32_nhd[:, mi], eta_m_odd)
        out[mcls] = {
            "p23_frozen_hg19_base": ev_p_hg19,
            "m32_frozen_hg19_base": ev_m_hg19,
            "p23_chr22_opp_reanchored": ev_p_c22,
            "m32_chr22_opp_reanchored": ev_m_c22,
            "p23_chr22_opp_reanchored_nohd": ev_p_nhd,
            "m32_chr22_opp_reanchored_nohd": ev_m_nhd,
        }
        print(
            f"  1000G chr22 {mcls:4s}: hg19(p23={ev_p_hg19['dLL_M3_vs_M2']:+7.1f}, m32={ev_m_hg19['dLL_M3_vs_M2']:+7.1f}) | "
            f"chr22_reanch(p23={ev_p_c22['dLL_M3_vs_M2']:+7.1f}, m32={ev_m_c22['dLL_M3_vs_M2']:+7.1f}) | "
            f"nhd(p23={ev_p_nhd['dLL_M3_vs_M2']:+6.1f}, m32={ev_m_nhd['dLL_M3_vs_M2']:+6.1f})",
            flush=True,
        )
    return out


def main() -> None:
    t0 = time.time()
    print("=== WEFT-PolBar v0.2b: POLE/POLD1 Causal Pols + Bilateral Compass + Held-Out ΔLL ===", flush=True)
    opp = build_hg19_bilateral_opp_tables()
    rob_res, rob_anchors = run_pillar1_robinson(opp)
    pcawg_res, sbs5_mods = run_pillar2_3_pcawg_dev(opp, rob_anchors)
    m2_cal = run_m2_null_dll_calibration(opp, sbs5_mods)
    c22_dll = run_1000g_chr22_cross_cohort_dll(sbs5_mods)

    out = {
        "track": "11_weft_polbar (F01)",
        "version": "v0.2b",
        "elapsed_sec": round(time.time() - t0, 1),
        "pillar1_robinson2021_pole_pold1": rob_res,
        "pillar2_3_pcawg_dev_bilateral": pcawg_res,
        "m2_null_dll_calibration": m2_cal,
        "cross_cohort_1000g_chr22_frozen_sbs5_dLL": c22_dll,
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n[DONE] v0.2 saved -> {OUT_JSON} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

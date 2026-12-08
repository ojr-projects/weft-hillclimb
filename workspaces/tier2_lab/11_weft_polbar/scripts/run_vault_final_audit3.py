#!/usr/bin/env python3
"""Frozen VAULT_FINAL Confirmatory Runner for Track 11 (WEFT-PolBar, v0.3b).

Pre-registered, hash-locked evaluation script for AUDIT 3 (`VAULT_FINAL`: nonPCAWG WGS + 1000G chr20):
  - `--split discovery`: exact regression mode reusing `run_val_dev_audit2` (forbids validation/nonpcawg/chr20).
  - `--split validation --confirm-audit1-go`: exact regression mode reusing `run_val_dev_audit2` (forbids nonpcawg/chr20).
  - `--split vault_final --confirm-audit2-preunseal-go`: one-shot VAULT_FINAL evaluation on:
      1) Independent nonPCAWG WGS (`WGS_Other.20180413.simple.gz`, hg19 builds only, zero PCAWG overlap,
         emulated Bayesian posterior P >= 0.70 / P >= 0.95 via `Accuracy >= 0.70`, artifact SBS43..60 <= 0.05,
         hg19 valid11 uppercase + ref-base check, canonical `(sample, ch, pos1, alt)` dedup,
         same-sample `min_dist >= 10 bp`, sample cluster unit):
           - H1a: 7 frozen class arms (fixed denom 7, >= 6/7)
           - H1b: 3 claim arms (`SBS17b T>G__p23`, `SBS13 C>G__p23`, `SBS2 C>T__p23`; fixed denom 3, >= 2/3),
                  requiring M >= 7, K_eff >= 3.0, tx_ok, alpha95 > 0, alpha95_ci_lo > 0, R_proj >= 0.85,
                  AND Fable's `R_proj_ci_lo > max_mix_expected_R`, with runtime calibrated nested-set oracle
                  called at observed vault geometry! `SBS7a C>T__m32` run as non-claim diagnostic only.
           - H1c: 5 frozen single-trinucleotide arms (fixed denom 5, >= 4/5)
           - H2 : 4 frozen-DEV bilateral `delta_dev` unseen-sample pairs (`nA, nB >= 5`, `gamma_te` ONLY, 4/4)
           - H3 : OMITTED / WITHDRAWN (failed on VAL_DEV rho=0.325, p=0.113)
      2) `1000G 30x chr20` (`H4`: 5 frozen `PCAWG DEV SBS5` cells, fixed denom 5, >= 4/5 > +5.0 nats).

STRICT VAULT SEALS & NO-OVERWRITE GUARD:
  - `--split vault_final` refuses BEFORE any I/O without `--confirm-audit2-preunseal-go`.
  - `--split vault_final` refuses BEFORE any I/O if `results/vault_final_audit3_results.json` already exists.
  - `--out-path` override is allowed ONLY for `discovery`/`validation` regression tests and forbidden for `vault_final`.
  - `verify_sha` rejects any digest mismatch (no placeholder tokens).
"""
from __future__ import annotations

import argparse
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
import pandas as pd
from scipy.optimize import brentq

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys_ref as wp  # noqa: E402
import v01_polbar_gate_steps1to3 as stA  # noqa: E402
import v02_polbar_pole_pold1_and_bilateral as v02  # noqa: E402
import v03b_polbar_audit1_pass3 as v03b  # noqa: E402
import run_val_dev_audit2 as val_runner  # noqa: E402
import v03b_h1b_nested_oracle_fail as h1b_oracle  # noqa: E402

REPO_ROOT = stA.REPO_ROOT
SCRATCH_DIR = stA.SCRATCH_DIR
RESULTS_DIR = stA.RESULTS_DIR

FROZEN_PARAMS_JSON = RESULTS_DIR / "frozen_dev_params_v03b.json"
FROZEN_DEV_PARAMS_SHA256 = "bc814878b4871eda2d0547885a9ec65615405801c01be3c7b75f2767971d2a54"
SPLIT_TSV_SHA256 = "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c"

PCAWG_DIR = Path("/home/oliver/code/WEFT/data/pcawg")
PCAWG_SHEET = PCAWG_DIR / "pcawg_sample_sheet.tsv"
NONPCAWG_DIR = Path("/home/oliver/code/WEFT/data/nonpcawg")
NONPCAWG_WGS_SIMPLE = NONPCAWG_DIR / "WGS_Other.20180413.simple.gz"
NONPCAWG_WGS_EXP = NONPCAWG_DIR / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv"
NONPCAWG_REF_SIG = NONPCAWG_DIR / "sigProfiler_SBS_signatures_2019_05_22.csv"
CHR20_VCF_GZ = Path("/home/oliver/code/WEFT/data/germline/1000g_30x_chr20.annotated.vcf.gz")

ALLOWED_HG19_BUILDS = {"GRCh37", "hg19", "hs37d5"}
ARTIFACT_SIGS = {f"SBS{i}" for i in range(43, 61)}
AUTOSOMES_CHR = stA.AUTOSOMES_CHR
BASE_TO_IDX = stA.BASE_TO_IDX
MUT_TO_ID = stA.MUT_TO_ID
LUT_UPPER = stA.LUT_UPPER

H1B_CLAIM_ARMS = ("SBS17b T>G__p23", "SBS13 C>G__p23", "SBS2 C>T__p23")
H1B_DIAG_ARMS = ("SBS7a C>T__m32",)
VAULT_OUT_JSON = RESULTS_DIR / "vault_final_audit3_results.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_sha_strict(path: Path, expected: str, label: str) -> str:
    if not expected or len(expected) != 64:
        raise RuntimeError(f"Invalid expected SHA256 for {label}: {expected!r}")
    got = sha256_file(path)
    if got != expected:
        raise RuntimeError(f"SHA256 mismatch on {label} ({path}): {got} != {expected}")
    return got


def load_pcawg_exclusions() -> Tuple[set, List[str]]:
    verify_sha_strict(v02.SPLIT_TSV, SPLIT_TSV_SHA256, "SPLIT_TSV")
    pc_split = pd.read_csv(v02.SPLIT_TSV, sep="\t")
    pc_sheet = pd.read_csv(PCAWG_SHEET, sep="\t")
    exact = set(pc_split["icgc_specimen_id"].astype(str)) | set(pc_split["icgc_donor_id"].astype(str))
    for col in pc_sheet.columns:
        exact |= set(pc_sheet[col].dropna().astype(str))
    prefixes = [
        tok for tok in pc_sheet["submitter_donor_id"].dropna().astype(str).unique()
        if len(tok) >= 7 and not tok.isdigit()
    ]
    return exact, prefixes


def is_pcawg_overlap(sample: str, exact: set, prefixes: List[str]) -> bool:
    if sample in exact:
        return True
    if len(sample) >= 7:
        for p in prefixes:
            if sample.startswith(p):
                return True
    return False


def load_hg19_autosomes_and_valid11() -> Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray]]:
    t0 = time.time()
    chroms: Dict[str, np.ndarray] = {}
    cur = None
    chunks: List[bytes] = []
    proc = subprocess.Popen(["gzip", "-dc", str(v02.HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur is not None and cur in AUTOSOMES_CHR:
                chroms[cur] = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
            cur = raw_line[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur in AUTOSOMES_CHR:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur is not None and cur in AUTOSOMES_CHR and cur not in chroms:
        chroms[cur] = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    proc.wait()

    v11: Dict[str, np.ndarray] = {}
    for ch, arr in chroms.items():
        ok = (arr < 4).astype(np.int32)
        cs = np.empty(len(arr) + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(ok, out=cs[1:])
        m = np.zeros(len(arr), dtype=bool)
        m[5: len(arr) - 5] = (cs[11:] - cs[:-11]) == 11
        v11[ch] = m
    print(f"[hg19] Loaded {len(chroms)} autosomes & valid11 mask in {time.time() - t0:.1f}s", flush=True)
    return chroms, v11


def run_runtime_h1b_oracle(
    opp_16: np.ndarray,
    arm_name: str,
    M: int,
    n_mut_p70_matched: int,
    share95: float,
    c95: float,
    c70_95: float,
    target_norm95: float,
    seed: int = 2026120899,
) -> Dict:
    """Call committed nested-set oracle logic at the observed vault geometry."""
    if M < 3 or n_mut_p70_matched < 100 or target_norm95 <= 1e-3:
        return {"skipped": True, "reason": f"M={M}, n_mut_p70={n_mut_p70_matched}, norm95={target_norm95:.4f}"}
    mean_n_d = max(100, int(round(n_mut_p70_matched / M)))
    arm_spec = {
        "name": arm_name,
        "M": int(M),
        "n_per_donor_p70": mean_n_d,
        "share95": float(share95),
        "c95": float(c95),
        "c70_95": float(c70_95),
        "target_norm95": float(target_norm95),
    }
    rng = np.random.default_rng(seed)
    fams = {}
    exp_rs = []
    for fam in ("mix_add_rceven_vs_flat", "mix_opposite_additive"):
        try:
            fr = h1b_oracle._calibrate_and_sample_arm(rng, opp_16, arm_spec, fam, n_reps=16)
            fams[fam] = fr
            exp_rs.append(float(fr["expected_pop_R_proj"]))
        except Exception as exc:
            fams[fam] = {"error": str(exc)}
    max_exp = round(max(exp_rs), 4) if exp_rs else None
    return {"skipped": False, "arm_spec_observed": arm_spec, "max_expected_R_proj": max_exp, "families": fams}


def eval_nonpcawg_vault(opp: Dict[str, np.ndarray], frozen: Dict) -> Dict:
    t0 = time.time()
    excl_exact, excl_pref = load_pcawg_exclusions()
    exp_df = pd.read_csv(NONPCAWG_WGS_EXP)
    ref_df = pd.read_csv(NONPCAWG_REF_SIG)

    sig_cols = [c for c in exp_df.columns if c.startswith("SBS") and c in ref_df.columns]
    W_mat = ref_df[sig_cols].to_numpy(dtype=np.float64)
    ch_keys = list(zip(ref_df["Type"].astype(str), ref_df["SubType"].astype(str)))
    sig_to_id = {s: i for i, s in enumerate(sig_cols)}
    art_idxs = [i for i, c in enumerate(sig_cols) if c in ARTIFACT_SIGS]

    bayes_p70: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    clean_samples = set()
    n_excl_ov, n_excl_acc, n_excl_art = 0, 0, 0

    exp_mat = exp_df[sig_cols].to_numpy(dtype=np.float64)
    samps = exp_df["Sample Names"].astype(str).to_numpy()
    accs = exp_df["Accuracy"].to_numpy(dtype=np.float64)
    for i in range(len(exp_df)):
        sp = samps[i]
        if is_pcawg_overlap(sp, excl_exact, excl_pref):
            n_excl_ov += 1
            continue
        if accs[i] < 0.70:
            n_excl_acc += 1
            continue
        e = exp_mat[i]
        tot = float(e.sum())
        if tot <= 0.0:
            continue
        if art_idxs and float(e[art_idxs].sum()) / tot > 0.05:
            n_excl_art += 1
            continue
        clean_samples.add(sp)
        num = W_mat * e[None, :]
        den = num.sum(axis=1)
        ok = den > 0
        post = np.zeros_like(num)
        post[ok] = num[ok] / den[ok, None]
        for ci, (mt, tri) in enumerate(ch_keys):
            mx = float(post[ci].max())
            if mx >= 0.70:
                bayes_p70[(sp, mt, tri)] = (int(np.argmax(post[ci])), mx)

    chroms, v11_map = load_hg19_autosomes_and_valid11()
    proc = subprocess.Popen(["gzip", "-dc", str(NONPCAWG_WGS_SIMPLE)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None

    raw_recs = []
    samp_map: Dict[str, int] = {}
    samp_names: List[str] = []
    seen_mut = set()
    n_lines, n_ref_ok, n_ref_mis = 0, 0, 0
    for line in proc.stdout:
        n_lines += 1
        ps = line.split("\t")
        if len(ps) < 10:
            continue
        if ps[3] not in ALLOWED_HG19_BUILDS:
            continue
        if ps[4] not in ("SNP", "SNV"):
            continue
        sp = ps[1]
        if sp not in clean_samples:
            continue
        ref, alt = ps[8].upper(), ps[9].upper()
        if len(ref) != 1 or len(alt) != 1 or ref == alt or ref not in "ACGT" or alt not in "ACGT":
            continue
        ch_raw = ps[5]
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        arr = chroms.get(ch)
        if arr is None:
            continue
        pos1 = int(ps[6])
        pos0 = pos1 - 1
        if pos0 < 5 or pos0 >= len(arr) - 5 or not v11_map[ch][pos0]:
            continue
        rc_code = BASE_TO_IDX[ref]
        if int(arr[pos0]) != rc_code:
            n_ref_mis += 1
            continue
        n_ref_ok += 1

        a_idx = BASE_TO_IDX[alt]
        if rc_code in (1, 3):
            mtype = f"{ref}>{alt}"
            tri3 = "ACGT"[int(arr[pos0 - 1])] + ref + "ACGT"[int(arr[pos0 + 1])]
            pyr = 0 if rc_code == 1 else 1
            bm3, bm2, bm1 = int(arr[pos0 - 3]), int(arr[pos0 - 2]), int(arr[pos0 - 1])
            bp1, bp2, bp3 = int(arr[pos0 + 1]), int(arr[pos0 + 2]), int(arr[pos0 + 3])
        else:
            cr = "C" if rc_code == 2 else "T"
            mtype = f"{cr}>{'ACGT'[3 - a_idx]}"
            bm1_c, bp1_c = 3 - int(arr[pos0 + 1]), 3 - int(arr[pos0 - 1])
            tri3 = "ACGT"[bm1_c] + cr + "ACGT"[bp1_c]
            pyr = 0 if rc_code == 2 else 1
            bm3, bm2, bm1 = 3 - int(arr[pos0 + 3]), 3 - int(arr[pos0 + 2]), bm1_c
            bp1, bp2, bp3 = bp1_c, 3 - int(arr[pos0 - 2]), 3 - int(arr[pos0 - 3])

        lu = bayes_p70.get((sp, mtype, tri3))
        if lu is None:
            continue
        si, mx_p = lu
        dk = (sp, ch, pos1, alt)
        if dk in seen_mut:
            continue
        seen_mut.add(dk)

        s_idx = samp_map.get(sp)
        if s_idx is None:
            s_idx = len(samp_names)
            samp_names.append(sp)
            samp_map[sp] = s_idx
        tri32 = pyr * 16 + bm1 * 4 + bp1
        raw_recs.append((s_idx, ch, pos1, si, MUT_TO_ID[mtype], tri32, bm3 * 4 + bm2, bp2 * 4 + bp3, mx_p >= 0.95, mx_p))
    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"gzip stream failed on {NONPCAWG_WGS_SIMPLE}: rc={proc.returncode}")

    # Same-sample min_dist >= 10 bp filter
    by_sc: Dict[Tuple[int, str], List[Tuple[int, int]]] = defaultdict(list)
    for idx_r, r in enumerate(raw_recs):
        by_sc[(r[0], r[1])].append((r[2], idx_r))
    keep_mask = np.ones(len(raw_recs), dtype=bool)
    for items in by_sc.values():
        if len(items) < 2:
            continue
        items.sort()
        for j in range(len(items) - 1):
            if items[j + 1][0] - items[j][0] < 10:
                keep_mask[items[j][1]] = False
                keep_mask[items[j + 1][1]] = False
    n_mindist_dropped = int((~keep_mask).sum())

    recs = [r for r, k in zip(raw_recs, keep_mask) if k]
    don_arr = np.asarray([r[0] for r in recs], dtype=np.int32)
    sig_arr = np.asarray([r[3] for r in recs], dtype=np.int16)
    mut_arr = np.asarray([r[4] for r in recs], dtype=np.uint8)
    tri_arr = np.asarray([r[5] for r in recs], dtype=np.uint8)
    cm32 = np.asarray([r[6] for r in recs], dtype=np.uint8)
    cp23 = np.asarray([r[7] for r in recs], dtype=np.uint8)
    hi95_arr = np.asarray([r[8] for r in recs], dtype=bool)
    p_emul_arr = np.asarray([r[9] for r in recs], dtype=np.float64)
    print(
        f"[nonPCAWG] {n_lines:,} lines, clean={len(clean_samples):,}, active={len(samp_names):,}, "
        f"p70={len(recs):,}, p95={int(hi95_arr.sum()):,} (dropped min_dist<10: {n_mindist_dropped:,})",
        flush=True,
    )

    # --- H1a: 7 Frozen Class Arms (fixed denom 7, >= 6/7) ---
    h1a_res = {}
    h1a_pass_cnt = 0
    for ak, info_eta in frozen["pcawg_prereg_h1a_eta_odd"].items():
        left, arm_tag = ak.split("__")
        sname, mcls = left.split(" ")
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_16 = opp[f"{arm_tag}_full"][s0:s1].astype(np.float64)
        cd_full = cp23 if arm_tag == "p23" else cm32
        sub = (sig_arr == si) & (mut_arr == mid)
        eta_fr = np.asarray(info_eta["eta_odd_m3"], dtype=np.float64)
        cv = v03b.run_5fold_mix_cv(opp_16, don_arr[sub], tri_arr[sub] - s0, cd_full[sub], frozen_eta_odd=eta_fr, label=f"vault_H1a_{ak}")
        t1_full = np.zeros((16, 4, 4), dtype=np.float64)
        np.add.at(t1_full.reshape(16, 16), (tri_arr[sub] - s0, cd_full[sub]), 1.0)
        eta_split = v03b.fit_nested_flex(opp_16, t1_full)["eta_m3"][6:9] if int(sub.sum()) > 0 else np.zeros(3)
        cos_dev = v03b.vec_cos(eta_split, eta_fr)
        req_f = cv.get("req_pos_folds", 999)
        passed = (
            (not cv.get("skipped", False))
            and cv["K"] >= 3
            and cv["dLL_frozen_tx_M3_vs_M2"] > 0.0 and cv["pos_dLL_frozen_tx_M3_vs_M2"] >= req_f
            and cv["dLL_M3_vs_M2"] > 0.0 and cv["pos_dLL_M3_vs_M2"] >= req_f
        )
        if passed:
            h1a_pass_cnt += 1
        h1a_res[ak] = {**cv, "cos_vs_frozen_dev": round(cos_dev, 4), "pass": bool(passed)}

    # --- H1b: 3 Claim Arms (fixed denom 3, >= 2/3) + descriptive SBS7a m32 diagnostic ---
    h1b_claim_res, h1b_diag_res = {}, {}
    h1b_pass_cnt = 0
    for idx_h1b, ak in enumerate(H1B_CLAIM_ARMS + H1B_DIAG_ARMS):
        is_claim = ak in H1B_CLAIM_ARMS
        h1b_info = frozen["pcawg_prereg_h1b_u_ref"][ak]
        left, arm_tag = ak.split("__")
        sname, mcls = left.split(" ")
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_16 = opp[f"{arm_tag}_full"][s0:s1].astype(np.float64)
        cd_full = cp23 if arm_tag == "p23" else cm32
        base_m = (sig_arr == si) & (mut_arr == mid)
        sub95 = base_m & hi95_arr
        eta_fr = np.asarray(h1b_info["eta_odd_m3_p95"], dtype=np.float64)
        u_ref = np.asarray(h1b_info["u_ref_theta_p70_unit"], dtype=np.float64)

        cv95 = v03b.run_5fold_mix_cv(opp_16, don_arr[sub95], tri_arr[sub95] - s0, cd_full[sub95], frozen_eta_odd=eta_fr, label=f"vault_H1b_{ak}")
        req_f = cv95.get("req_pos_folds", 999)
        tx_ok = (not cv95.get("skipped", False)) and cv95["K"] >= 3 and cv95["dLL_frozen_tx_M3_vs_M2"] > 0.0 and cv95["pos_dLL_frozen_tx_M3_vs_M2"] >= req_f

        d95_ids = np.unique(don_arr[sub95])
        M = len(d95_ids)
        if M > 0:
            d_to_row = {int(d): i for i, d in enumerate(d95_ids)}
            c70_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
            c95_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
            m70_in = base_m & np.isin(don_arr, d95_ids)
            rows70 = np.array([d_to_row[int(d)] for d in don_arr[m70_in]], dtype=np.int32)
            np.add.at(c70_d.reshape(M, 16, 16), (rows70, tri_arr[m70_in] - s0, cd_full[m70_in]), 1.0)
            rows95 = np.array([d_to_row[int(d)] for d in don_arr[sub95]], dtype=np.int32)
            np.add.at(c95_d.reshape(M, 16, 16), (rows95, tri_arr[sub95] - s0, cd_full[sub95]), 1.0)
            pur_d = v03b.paired_donor_bootstrap_purity(opp_16, c70_d, c95_d, u_ref, n_boot=1000, seed=2026120688)
            m_low_in = m70_in & (~hi95_arr)
            c95_cont = float(np.mean(1.0 - p_emul_arr[sub95]))
            c70_95_cont = float(np.mean(1.0 - p_emul_arr[m_low_in])) if m_low_in.any() else 0.12
            share95 = float(pur_d["n_mut_p95_matched"] / max(pur_d["n_mut_p70_matched"], 1))
            cc_p95 = v03b.cluster_concentration(don_arr[sub95])
        else:
            pur_d = {"n_matched_donors": 0, "n_mut_p70_matched": 0, "n_mut_p95_matched": 0, "alpha_proj_p95_matched": 0.0, "alpha_proj_p95_ci95": [0.0, 0.0], "R_proj_matched": 0.0, "R_proj_matched_ci95": [0.0, 0.0], "norm_theta_p95_matched": 0.0}
            c95_cont, c70_95_cont, share95 = 0.0, 0.0, 0.0
            cc_p95 = {"K": 0, "K_eff": 0.0, "top_cluster_share": 0.0}

        oracle_res = run_runtime_h1b_oracle(
            opp_16, ak, M, pur_d["n_mut_p70_matched"], share95, c95_cont, c70_95_cont,
            pur_d["norm_theta_p95_matched"], seed=2026120899 + idx_h1b,
        )
        max_mix_exp = oracle_res.get("max_expected_R_proj")
        floor_ok = bool(M >= 7 and cc_p95["K_eff"] >= 3.0)
        base_pur_ok = bool(
            pur_d["alpha_proj_p95_matched"] > 0.0
            and pur_d["alpha_proj_p95_ci95"][0] > 0.0
            and pur_d["R_proj_matched"] >= 0.85
        )
        base_pass = bool(floor_ok and tx_ok and base_pur_ok)
        fable_ci_ok = bool((max_mix_exp is not None) and (pur_d["R_proj_matched_ci95"][0] > max_mix_exp))
        passed = bool(base_pass and fable_ci_ok)

        print(
            f"  [H1b {'CLAIM' if is_claim else 'DIAG '}] {ak:16s}: M={M}, K_eff={cc_p95['K_eff']:.2f}, "
            f"top_share={cc_p95['top_cluster_share']:.3f}, share95={share95:.3f}, "
            f"obs_R={pur_d['R_proj_matched']:.4f} {pur_d['R_proj_matched_ci95']} vs mix_exp_R={max_mix_exp}, "
            f"base_pass={base_pass}, fable_pass={passed}",
            flush=True,
        )
        rec = {
            "role": "confirmatory_claim" if is_claim else "non_claim_diagnostic_excluded_from_denom",
            "cv_p95": cv95,
            "K_eff_p95": cc_p95["K_eff"],
            "top_sample_share_p95": cc_p95["top_cluster_share"],
            "share95": round(share95, 4),
            "contam_p95": round(c95_cont, 4),
            "contam_p70_95": round(c70_95_cont, 4),
            "matched_D95_purity": pur_d,
            "runtime_calibrated_mixture_oracle": oracle_res,
            "floor_ok_M7_Keff3": floor_ok,
            "tx_ok": bool(tx_ok),
            "base_rule_pass": base_pass,
            "fable_ci_gt_mix_exp_ok": fable_ci_ok,
            "pass": passed,
        }
        if is_claim:
            if passed:
                h1b_pass_cnt += 1
            h1b_claim_res[ak] = rec
        else:
            h1b_diag_res[ak] = rec

    # --- H1c: 5 Single-Trinucleotide Arms (fixed denom 5, >= 4/5) ---
    h1c_res = {}
    h1c_pass_cnt = 0
    for ak, info_c in frozen["pcawg_prereg_h1c_eta_odd"].items():
        head, arm_tag, p_lbl = ak.split("__")
        sname, tri_mut = head.split("_")
        tri3, alt_b = tri_mut.split(">")
        mcls = f"{tri3[1]}>{alt_b}"
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        t_idx = v03b.tri_idx_from_str(tri3)
        cd_full = cp23 if arm_tag == "p23" else cm32
        sub = (sig_arr == si) & (mut_arr == mid) & (tri_arr == t_idx)
        if p_lbl == "p95":
            sub = sub & hi95_arr
        eta_fr = np.asarray(info_c["eta_odd_m3"], dtype=np.float64)
        cv = v03b.run_5fold_mix_cv(
            opp[f"{arm_tag}_full"][t_idx: t_idx + 1].astype(np.float64),
            don_arr[sub], np.zeros(int(sub.sum()), dtype=np.int64), cd_full[sub],
            frozen_eta_odd=eta_fr, label=f"vault_H1c_{ak}",
        )
        req_f = cv.get("req_pos_folds", 999)
        eligible = (not cv.get("skipped", False)) and cv["K"] >= 3 and cv["K_eff"] >= 2.0 and cv["n_mut"] >= 1500
        passed = bool(
            eligible
            and cv["dLL_frozen_tx_M3_vs_M2"] > 0.0 and cv["pos_dLL_frozen_tx_M3_vs_M2"] >= req_f
            and cv["dLL_M3_vs_M2"] > 0.0 and cv["pos_dLL_M3_vs_M2"] >= req_f
        )
        if passed:
            h1c_pass_cnt += 1
        h1c_res[ak] = {**cv, "eligible": bool(eligible), "pass": passed}

    # --- H2: Frozen-DEV Bilateral delta_dev Unseen-Sample gamma_te AUC (fixed denom 4, 4/4, nA,nB>=5) ---
    h2_res = {}
    h2_pass_cnt = 0
    rng_h2 = np.random.default_rng(2026120655)
    for pk, dinfo in frozen["pcawg_prereg_h2_delta"].items():
        pair_l, mcls = pk.split("__")
        sA, sB = pair_l.split("_vs_")
        iA, iB = sig_to_id[sA], sig_to_id[sB]
        mid = MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_p, opp_m = opp["p23_full"][s0:s1].astype(np.float64), opp["m32_full"][s0:s1].astype(np.float64)
        dp_fr = np.asarray(dinfo["delta_p23_dev"], dtype=np.float64)
        dm_fr = np.asarray(dinfo["delta_m32_dev"], dtype=np.float64)

        mA = (sig_arr == iA) & (mut_arr == mid)
        mB = (sig_arr == iB) & (mut_arr == mid)
        dA, cA = np.unique(don_arr[mA], return_counts=True)
        dB, cB = np.unique(don_arr[mB], return_counts=True)
        elA = [(int(d), 1) for d, c in zip(dA, cA) if c >= 200]
        elB = [(int(d), 0) for d, c in zip(dB, cB) if c >= 200]
        nA_cnt, nB_cnt = len(elA), len(elB)
        if nA_cnt < 5 or nB_cnt < 5:
            h2_res[pk] = {"nA": nA_cnt, "nB": nB_cnt, "skipped": True, "reason": "nA<5 or nB<5", "pass": False}
            continue

        y_all, g_all, cached_te = [], [], []
        for d_te, y_d in elA + elB:
            md = (don_arr == d_te) & (mA if y_d == 1 else mB)
            tep = np.zeros((16, 4, 4), dtype=np.float64); np.add.at(tep.reshape(16, 16), (tri_arr[md] - s0, cp23[md]), 1.0)
            tem = np.zeros((16, 4, 4), dtype=np.float64); np.add.at(tem.reshape(16, 16), (tri_arr[md] - s0, cm32[md]), 1.0)
            up, ip, qp_m2 = v03b.donor_m2_cond_score(opp_p, tep)
            um, im, qm_m2 = v03b.donor_m2_cond_score(opp_m, tem)
            num = float(dp_fr @ up + dm_fr @ um)
            den = max(float(dp_fr @ ip @ dp_fr + dm_fr @ im @ dm_fr), 1e-12)
            y_all.append(y_d)
            g_all.append(num / den)
            cached_te.append((tep.sum(axis=(1, 2)), qp_m2, tem.sum(axis=(1, 2)), qm_m2))

        null_g = []
        for _ in range(12):
            sg_n = []
            for nps, qp, nms, qm in cached_te:
                up, ip, _ = v03b.donor_m2_cond_score(opp_p, v03b.sample_from_m2_table(rng_h2, qp, nps))
                um, im, _ = v03b.donor_m2_cond_score(opp_m, v03b.sample_from_m2_table(rng_h2, qm, nms))
                sg_n.append(float(dp_fr @ up + dm_fr @ um) / max(float(dp_fr @ ip @ dp_fr + dm_fr @ im @ dm_fr), 1e-12))
            null_g.append(v02.roc_auc_score_exact(y_all, sg_n))

        pt, lo, hi = v03b.stratified_donor_bootstrap_auc(y_all, g_all, n_boot=2000, seed=2026120699)
        ctrl_m = round(float(np.mean(null_g)), 4)
        passed = bool((pt >= 0.80) and (lo > 0.70) and (0.43 <= ctrl_m <= 0.57))
        if passed:
            h2_pass_cnt += 1
        h2_res[pk] = {
            "nA": nA_cnt, "nB": nB_cnt,
            "gamma_te_AUC_frozen_dev_delta": pt, "gamma_te_ci95": [lo, hi],
            "m2_zero_odd_ctrl_mean_AUC": ctrl_m, "pass": passed,
        }

    return {
        "cluster_unit": "sample",
        "elapsed_sec": round(time.time() - t0, 1),
        "sample_qc": {
            "total_exposure_rows": len(exp_df),
            "n_excl_pcawg_overlap": n_excl_ov,
            "n_excl_acc_lt_070": n_excl_acc,
            "n_excl_art_gt_005": n_excl_art,
            "clean_samples": len(clean_samples),
            "active_samples_post_maf": len(samp_names),
        },
        "snv_stats": {
            "simple_lines": n_lines,
            "n_ref_ok": n_ref_ok,
            "n_ref_mismatch": n_ref_mis,
            "n_mindist_lt10_dropped": n_mindist_dropped,
            "n_snvs_p70": len(recs),
            "n_snvs_p95": int(hi95_arr.sum()),
        },
        "H1a_class_arms": {"pass_count": h1a_pass_cnt, "total": len(h1a_res), "pass": h1a_pass_cnt >= 6, "arms": h1a_res},
        "H1b_purity_arms": {
            "pass_count": h1b_pass_cnt, "total": len(h1b_claim_res), "pass": h1b_pass_cnt >= 2,
            "claim_arms": h1b_claim_res, "diagnostic_non_claim_arms": h1b_diag_res,
        },
        "H1c_single_trinuc_arms": {"pass_count": h1c_pass_cnt, "total": len(h1c_res), "pass": h1c_pass_cnt >= 4, "arms": h1c_res},
        "H2_unseen_sample_gamma_te": {"pass_count": h2_pass_cnt, "total": len(h2_res), "pass": h2_pass_cnt == 4, "pairs": h2_res},
        "H3_polarity_correlation": {"status": "OMITTED_WITHDRAWN_POST_VAL_DEV", "dev_rho": 0.6214, "val_dev_rho": 0.3250, "val_dev_p_one_perm": 0.11338},
    }


def eval_1000g_chr20_h4(frozen: Dict) -> Dict:
    """Evaluate H4 on 1000G 30x chr20 (same individuals as chr22/chr18, independent chromosome)."""
    vcf_path = CHR20_VCF_GZ
    proc = subprocess.Popen(["gzip", "-dc", str(v02.HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    in_c, chunks = False, []
    for raw in proc.stdout:
        if raw.startswith(b">"):
            hdr = raw[1:].split()[0].decode("ascii")
            if in_c:
                break
            in_c = hdr == "chr20"
        elif in_c:
            chunks.append(raw.rstrip(b"\r\n"))
    proc.stdout.close()
    proc.terminate()
    proc.wait()
    arr = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    L = len(arr)

    ok = (arr < 4).astype(np.int32)
    cs = np.empty(L + 1, dtype=np.int32); cs[0] = 0; np.cumsum(ok, out=cs[1:])
    valid11 = np.zeros(L, dtype=bool)
    valid11[5: L - 5] = (cs[11:] - cs[:-11]) == 11

    opp_c = {"p23_full": np.zeros((32, 4, 4)), "m32_full": np.zeros((32, 4, 4))}
    def _acc(tbl, tri32, ba, bb):
        tbl += np.bincount(tri32 * 16 + ba * 4 + bb, minlength=512).reshape(32, 4, 4)

    for pyr_id, b0 in ((0, 1), (1, 3)):
        pos = np.flatnonzero(valid11 & (arr == b0))
        tri = pyr_id * 16 + arr[pos - 1].astype(np.int64) * 4 + arr[pos + 1].astype(np.int64)
        _acc(opp_c["p23_full"], tri, arr[pos + 2].astype(np.int64), arr[pos + 3].astype(np.int64))
        _acc(opp_c["m32_full"], tri, arr[pos - 3].astype(np.int64), arr[pos - 2].astype(np.int64))
    for pyr_id, b0 in ((0, 2), (1, 0)):
        pos = np.flatnonzero(valid11 & (arr == b0))
        tri = pyr_id * 16 + (3 - arr[pos + 1]).astype(np.int64) * 4 + (3 - arr[pos - 1]).astype(np.int64)
        _acc(opp_c["p23_full"], tri, (3 - arr[pos - 2]).astype(np.int64), (3 - arr[pos - 3]).astype(np.int64))
        _acc(opp_c["m32_full"], tri, (3 - arr[pos + 3]).astype(np.int64), (3 - arr[pos + 2]).astype(np.int64))

    obs_p23 = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    obs_m32 = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    with gzip.open(vcf_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if p[0] != "chr20" or p[6] != "PASS":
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
                mi = MUT_TO_ID[f"{ref}>{alt}"]
                t16 = int(arr[idx0 - 1]) * 4 + int(arr[idx0 + 1])
                bm3, bm2, bp2, bp3 = int(arr[idx0 - 3]), int(arr[idx0 - 2]), int(arr[idx0 + 2]), int(arr[idx0 + 3])
            else:
                cr = "C" if r_idx == 2 else "T"
                mi = MUT_TO_ID[f"{cr}>{'ACGT'[3 - a_idx]}"]
                t16 = (3 - int(arr[idx0 + 1])) * 4 + (3 - int(arr[idx0 - 1]))
                bm3, bm2 = 3 - int(arr[idx0 + 3]), 3 - int(arr[idx0 + 2])
                bp2, bp3 = 3 - int(arr[idx0 - 2]), 3 - int(arr[idx0 - 3])
            bk = (pos1 // 50000) & 1
            obs_p23[bk, mi, t16, bp2, bp3] += 1.0
            obs_m32[bk, mi, t16, bm3, bm2] += 1.0

    sbs5_frozen = frozen["pcawg_sbs5_transfer_params"]
    cells_res = {}
    pass_cnt = 0
    for mcls, arm_tag in frozen["chr18_prereg_cells"]:
        mi = MUT_TO_ID[mcls]
        pid = 0 if mi < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_16 = opp_c[f"{arm_tag}_full"][s0:s1]
        obs_arr = obs_p23[:, mi] if arm_tag == "p23" else obs_m32[:, mi]
        eta_m3 = np.asarray(sbs5_frozen[mcls][f"{arm_tag}_m3_eta_odd"], dtype=np.float64)
        dll_m2, dll_mg, n_tot = 0.0, 0.0, 0
        for te_b in (0, 1):
            mf = v03b.fit_nested_flex(opp_16, obs_arr[1 - te_b])
            m2_c = mf["M2"]
            m3_tx = v02._transfer_odd_preserving_marginals(m2_c, eta_m3)
            mg = v03b.fit_mix2_model(mf, use_even=False, use_odd=False)
            v03b.assert_m3_mixg_nested(mf, mg["probs"], label=f"H4_chr20_{mcls}_{arm_tag}_b{te_b}")
            nt = obs_arr[te_b].reshape(16, 16)
            v = nt > 0
            dll_m2 += float(np.sum(nt[v] * (np.log(np.maximum(m3_tx[v], 1e-30)) - np.log(np.maximum(m2_c[v], 1e-30)))))
            dll_mg += float(np.sum(nt[v] * (np.log(np.maximum(m3_tx[v], 1e-30)) - np.log(np.maximum(mg["probs"][v], 1e-30)))))
            n_tot += int(nt.sum())
        passed = bool(dll_m2 > 5.0)
        if passed:
            pass_cnt += 1
        cells_res[f"{mcls}__{arm_tag}"] = {
            "n_test": n_tot,
            "reanch_dLL_M3_vs_M2": round(dll_m2, 2),
            "descriptive_reanch_dLL_M3tx_vs_mixG": round(dll_mg, 2),
            "pass": passed,
        }
    return {
        "chrom": "chr20",
        "provenance_note": "third_same_individual_independent_chromosome_1000G_chr20",
        "pass_count": pass_cnt,
        "total": len(cells_res),
        "pass": pass_cnt >= 4,
        "cells": cells_res,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Frozen VAULT_FINAL Confirmatory Runner for Track 11 (v0.3b)")
    ap.add_argument("--split", choices=["discovery", "validation", "vault_final"], default="discovery")
    ap.add_argument("--confirm-audit1-go", action="store_true", default=False)
    ap.add_argument("--confirm-audit2-preunseal-go", action="store_true", default=False)
    ap.add_argument("--out-path", type=str, default=None, help="Optional output path for discovery/validation regression only")
    args = ap.parse_args()

    if args.split == "validation" and not args.confirm_audit1_go:
        raise RuntimeError("REFUSED: --split validation requires --confirm-audit1-go after AUDIT 1 GO")
    if args.split == "vault_final":
        if not args.confirm_audit2_preunseal_go:
            raise RuntimeError("REFUSED: --split vault_final requires --confirm-audit2-preunseal-go after Pre-Unseal GO")
        if args.out_path is not None:
            raise RuntimeError("REFUSED: --out-path is forbidden in --split vault_final mode")
        if VAULT_OUT_JSON.exists():
            raise RuntimeError(f"REFUSED: {VAULT_OUT_JSON} already exists (one-shot no-overwrite guard)")

    t0 = time.time()
    verify_sha_strict(FROZEN_PARAMS_JSON, FROZEN_DEV_PARAMS_SHA256, "frozen_dev_params_v03b.json")
    verify_sha_strict(SCRATCH_DIR / "hg19_bilateral_opp_cache.npz", v03b.HG19_OPP_CACHE_SHA, "hg19_bilateral_opp_cache.npz")
    frozen = json.loads(FROZEN_PARAMS_JSON.read_text(encoding="utf-8"))
    opp = v02.build_hg19_bilateral_opp_tables()

    v03b.NESTEDNESS_AUDIT["n_checks"] = 0
    v03b.NESTEDNESS_AUDIT["min_train_nobs_dLL_M3_vs_mixG"] = float("inf")
    v03b.NESTEDNESS_AUDIT["min_train_raw_dLL_M3_vs_mixG"] = float("inf")
    v03b.NESTEDNESS_AUDIT["failures"] = 0

    if args.split in ("discovery", "validation"):
        pcawg_res = val_runner.eval_pcawg_split(args.split, opp, frozen)
        target_chrom = "chr22" if args.split == "discovery" else "chr18"
        h4_res = val_runner.eval_1000g_chrom_h4(target_chrom, frozen)
        nested_summary = {
            "n_checks": int(v03b.NESTEDNESS_AUDIT["n_checks"]),
            "min_train_nobs_dLL_M3_vs_mixG": round(float(v03b.NESTEDNESS_AUDIT["min_train_nobs_dLL_M3_vs_mixG"]), 6),
            "min_train_raw_dLL_M3_vs_mixG": round(float(v03b.NESTEDNESS_AUDIT["min_train_raw_dLL_M3_vs_mixG"]), 6),
            "failures": int(v03b.NESTEDNESS_AUDIT["failures"]),
        }
        default_name = "val_dev_runner_discovery_dryrun.json" if args.split == "discovery" else "val_dev_audit2_results.json"
        out_path = Path(args.out_path) if args.out_path else (RESULTS_DIR / default_name)
        payload = {
            "track": "11_weft_polbar (v0.3b)",
            "split": args.split,
            "frozen_dev_params_sha256": sha256_file(FROZEN_PARAMS_JSON),
            "elapsed_sec": round(time.time() - t0, 1),
            "nestedness_audit": nested_summary,
            "pcawg": pcawg_res,
            "H4_1000g_sbs5_transfer": h4_res,
        }
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with out_path.open("w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2)
        print(f"[DONE] Regression ({args.split}) saved -> {out_path} in {time.time() - t0:.1f}s", flush=True)
        return

    # --- VAULT_FINAL ONE-SHOT EXECUTION ---
    input_digests = {
        "run_vault_final_audit3.py": sha256_file(Path(__file__).resolve()),
        "frozen_dev_params_v03b.json": sha256_file(FROZEN_PARAMS_JSON),
        "hg19_bilateral_opp_cache.npz": sha256_file(SCRATCH_DIR / "hg19_bilateral_opp_cache.npz"),
        "WGS_Other.20180413.simple.gz": sha256_file(NONPCAWG_WGS_SIMPLE),
        "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv": sha256_file(NONPCAWG_WGS_EXP),
        "sigProfiler_SBS_signatures_2019_05_22.csv": sha256_file(NONPCAWG_REF_SIG),
        "1000g_30x_chr20.annotated.vcf.gz": sha256_file(CHR20_VCF_GZ),
    }
    print(f"[Runtime SHA256] {json.dumps(input_digests)}", flush=True)

    nonpcawg_res = eval_nonpcawg_vault(opp, frozen)
    h4_res = eval_1000g_chr20_h4(frozen)
    nested_summary = {
        "n_checks": int(v03b.NESTEDNESS_AUDIT["n_checks"]),
        "min_train_nobs_dLL_M3_vs_mixG": round(float(v03b.NESTEDNESS_AUDIT["min_train_nobs_dLL_M3_vs_mixG"]), 6),
        "min_train_raw_dLL_M3_vs_mixG": round(float(v03b.NESTEDNESS_AUDIT["min_train_raw_dLL_M3_vs_mixG"]), 6),
        "failures": int(v03b.NESTEDNESS_AUDIT["failures"]),
    }
    payload = {
        "track": "11_weft_polbar (v0.3b VAULT_FINAL confirmatory)",
        "split": "vault_final",
        "elapsed_sec": round(time.time() - t0, 1),
        "runtime_input_sha256": input_digests,
        "nestedness_audit": nested_summary,
        "nonpcawg": nonpcawg_res,
        "H4_1000g_chr20_sbs5_transfer": h4_res,
    }
    with VAULT_OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"[DONE] VAULT_FINAL saved -> {VAULT_OUT_JSON} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

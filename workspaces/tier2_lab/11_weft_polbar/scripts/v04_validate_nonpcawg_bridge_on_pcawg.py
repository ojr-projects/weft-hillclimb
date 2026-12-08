#!/usr/bin/env python3
"""T11-S22 Pre-Unseal Validation: Emulated nonPCAWG Posterior & Filter Bridge on PCAWG DEV & VAL_DEV.

STRICT ZERO-VAULT-I/O GUARD:
  - Strictly forbids reading any file containing `nonpcawg` or `chr20`.
  - Infers COSMIC reference W_mat strictly from PCAWG `discovery` (DEV) exposures + official
    posteriors, then applies the exact nonPCAWG-available schema to PCAWG `discovery` and `validation`:
      1. Sample QC: `Accuracy >= 0.70` and artifact-signature fraction `sum(SBS43..SBS60)/total <= 0.05`.
      2. Emulated posterior: P_emul(k | s, c96) = E[s, k] * W_dev[c96, k] / sum_j E[s, j] * W_dev[c96, j],
         assigning argmax >= 0.70 (and flagging hi95 >= 0.95).
      3. MAF flags IGNORED (no i_OXOGFAIL, i_REMAPFAIL, i_snv_near_indel, i_repeat_masker, ref_context).
      4. Instead: `hg19.fa.gz` 11-bp uppercase mask (`valid11`) + reference base verification + canonical
         `(sample, chrom, pos1, alt)` dedup + same-sample `min_dist >= 10 bp` guard, clustering by sample.
  - Compares emulated H1a, H1b, H1c, H2 results & bin contamination side-by-side against committed
    official PCAWG DEV and VAL_DEV results.

Writes:
  workspaces/tier2_lab/11_weft_polbar/results/v04_nonpcawg_bridge_validation.json
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import v01_polbar_gate_steps1to3 as stA  # noqa: E402
import v02_polbar_pole_pold1_and_bilateral as v02  # noqa: E402
import v03b_polbar_audit1_pass3 as v03b  # noqa: E402
import run_val_dev_audit2 as runner  # noqa: E402

RESULTS_DIR = stA.RESULTS_DIR
SCRATCH_DIR = stA.SCRATCH_DIR
PCAWG_DIR = stA.PCAWG_DIR
SIG_CSV = PCAWG_DIR / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv"
PROB_CSV = stA.PROB_CSV
HG19_FA_GZ = stA.HG19_FA_GZ
OUT_JSON = RESULTS_DIR / "v04_nonpcawg_bridge_validation.json"

VALID_CHROMS = stA.AUTOSOMES_CHR
LUT_UPPER = stA.LUT_UPPER
BASE_TO_IDX = stA.BASE_TO_IDX
MUT_TO_ID = stA.MUT_TO_ID
ARTIFACT_SIGS = {f"SBS{i}" for i in range(43, 61)}
TARGET_SIGS = ["SBS17b", "SBS7a", "SBS13", "SBS2", "SBS40", "SBS1", "SBS5"]


def guard_vault_final(path: Path) -> None:
    low = str(path).lower()
    if "nonpcawg" in low or "chr20" in low:
        raise RuntimeError(f"VAULT_FINAL HARD SEAL VIOLATION: {path}")


def load_hg19_autosomes_and_valid11() -> Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray]]:
    guard_vault_final(HG19_FA_GZ)
    t0 = time.time()
    chroms: Dict[str, np.ndarray] = {}
    cur = None
    chunks: List[bytes] = []
    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur is not None and cur in VALID_CHROMS:
                chroms[cur] = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
            cur = raw_line[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur in VALID_CHROMS:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur is not None and cur in VALID_CHROMS and cur not in chroms:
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


def infer_reference_W_from_pcawg_dev(
    sig_df: pd.DataFrame, prob_df: pd.DataFrame, dev_specs: set
) -> Tuple[np.ndarray, List[str], List[Tuple[str, str]]]:
    """Infer COSMIC 96-channel W_mat strictly from PCAWG DEV samples (zero nonPCAWG I/O)."""
    sig_cols = [c for c in sig_df.columns if c.startswith("SBS") and c in prob_df.columns]
    sd = sig_df[sig_df["Sample Names"].isin(dev_specs)].set_index("Sample Names")
    pd_dev = prob_df[prob_df["Sample"].isin(dev_specs)].copy()
    ch_df = pd_dev[["Mutation Type", "Mutation Subtype"]].drop_duplicates().sort_values(
        ["Mutation Type", "Mutation Subtype"]
    )
    ch_keys = list(zip(ch_df["Mutation Type"].astype(str), ch_df["Mutation Subtype"].astype(str)))
    ch_idx = {k: i for i, k in enumerate(ch_keys)}

    common_s = sorted(set(sd.index) & set(pd_dev["Sample"].unique()))
    s_idx = {s: i for i, s in enumerate(common_s)}
    E = sd.loc[common_s, sig_cols].to_numpy(dtype=np.float64)
    S_n, K_n = E.shape
    P_obs = np.zeros((S_n, 96, K_n), dtype=np.float64)
    has_sc = np.zeros((S_n, 96), dtype=bool)
    s_arr = pd_dev["Sample"].map(s_idx).to_numpy()
    c_arr = np.array([ch_idx[(mt, sub)] for mt, sub in zip(pd_dev["Mutation Type"], pd_dev["Mutation Subtype"])], dtype=np.int64)
    valid = ~np.isnan(s_arr)
    si_v = s_arr[valid].astype(np.int64)
    ci_v = c_arr[valid]
    P_obs[si_v, ci_v, :] = pd_dev.loc[valid, sig_cols].to_numpy(dtype=np.float64)
    has_sc[si_v, ci_v] = True

    W = np.full((96, K_n), 1.0 / 96.0, dtype=np.float64)
    for _ in range(40):
        R_sc = E @ W.T
        R_m = np.where(has_sc, R_sc, 0.0)
        num = np.einsum("sck,sc->ck", P_obs, R_m)
        den = has_sc.T.astype(np.float64) @ E
        W_new = np.divide(num, den, out=W.copy(), where=den > 1e-9)
        col_s = W_new.sum(axis=0, keepdims=True)
        W = np.divide(W_new, col_s, out=W_new, where=col_s > 1e-12)
    return W, sig_cols, ch_keys


def eval_split_emulated(
    target_split: str,
    split_df: pd.DataFrame,
    sig_df: pd.DataFrame,
    prob_df: pd.DataFrame,
    W_mat: np.ndarray,
    sig_cols: List[str],
    ch_keys: List[Tuple[str, str]],
    chroms: Dict[str, np.ndarray],
    v11_map: Dict[str, np.ndarray],
    opp: Dict[str, np.ndarray],
    frozen: Dict,
    official_json: Dict,
) -> Dict:
    t0 = time.time()
    sub_df = split_df[split_df["split"] == target_split]
    split_specs = set(sub_df["icgc_specimen_id"].astype(str))
    aliquot_to_spec: Dict[str, str] = {}
    for row in sub_df.itertuples(index=False):
        sp = str(row.icgc_specimen_id)
        for alq in str(row.aliquot_ids).split(","):
            alq = alq.strip()
            if alq:
                aliquot_to_spec[alq] = sp

    sig_to_id = {s: i for i, s in enumerate(sig_cols)}

    # 1. Official argmax posteriors for concordance checks
    p_sub = prob_df[prob_df["Sample"].isin(split_specs)]
    off_p70: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    off_p95: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    off_probs_map: Dict[Tuple[str, str], np.ndarray] = {}
    p_mat_sub = p_sub[sig_cols].to_numpy(dtype=np.float64)
    p_samps = p_sub["Sample"].astype(str).to_numpy()
    p_mts = p_sub["Mutation Type"].astype(str).to_numpy()
    p_tris = p_sub["Mutation Subtype"].astype(str).to_numpy()
    for i in range(len(p_sub)):
        row_p = p_mat_sub[i]
        mx = float(row_p.max())
        k = (p_samps[i], p_mts[i], p_tris[i])
        if mx >= 0.70:
            si = int(np.argmax(row_p))
            off_p70[k] = (si, mx)
            if mx >= 0.95:
                off_p95[k] = (si, mx)

    # 2. Emulated nonPCAWG posterior + sample QC (Accuracy >= 0.70, art_frac <= 0.05)
    s_sub = sig_df[sig_df["Sample Names"].isin(split_specs)]
    art_idxs = [i for i, c in enumerate(sig_cols) if c in ARTIFACT_SIGS]
    emul_p70: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    emul_p95: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    emul_prob_vec: Dict[Tuple[str, str, str], np.ndarray] = {}
    clean_specs = set()
    n_excl_acc = 0
    n_excl_art = 0
    exp_mat = s_sub[sig_cols].to_numpy(dtype=np.float64)
    s_names = s_sub["Sample Names"].astype(str).to_numpy()
    s_accs = s_sub["Accuracy"].to_numpy(dtype=np.float64)
    for i in range(len(s_sub)):
        sp = s_names[i]
        if s_accs[i] < 0.70:
            n_excl_acc += 1
            continue
        e = exp_mat[i]
        tot = float(e.sum())
        if tot <= 0.0:
            continue
        if art_idxs and float(e[art_idxs].sum()) / tot > 0.05:
            n_excl_art += 1
            continue
        clean_specs.add(sp)
        num = W_mat * e[None, :]
        den = num.sum(axis=1)
        ok = den > 0
        post = np.zeros_like(num)
        post[ok] = num[ok] / den[ok, None]
        for ci, (mt, tri) in enumerate(ch_keys):
            pvec = post[ci]
            mx = float(pvec.max())
            if mx >= 0.70:
                si = int(np.argmax(pvec))
                k = (sp, mt, tri)
                emul_p70[k] = (si, mx)
                emul_prob_vec[k] = pvec
                if mx >= 0.95:
                    emul_p95[k] = (si, mx)

    # Concordance stats at P>=0.70 and P>=0.95 (on samples passing clean QC)
    def _conc(off_d: Dict, emul_d: Dict) -> Dict:
        ok_keys = {k for k in off_d if k[0] in clean_specs}
        ek_keys = set(emul_d.keys())
        inter = ok_keys & ek_keys
        exact_lbl = sum(1 for k in inter if off_d[k][0] == emul_d[k][0])
        per_sig = {}
        for sn in TARGET_SIGS:
            si = sig_to_id[sn]
            o_s = {k for k in ok_keys if off_d[k][0] == si}
            e_s = {k for k in ek_keys if emul_d[k][0] == si}
            tp = len(o_s & e_s)
            per_sig[sn] = {
                "off_n_keys": len(o_s),
                "emul_n_keys": len(e_s),
                "recall": round(tp / max(len(o_s), 1), 4),
                "precision": round(tp / max(len(e_s), 1), 4),
            }
        return {
            "off_clean_keys": len(ok_keys),
            "emul_keys": len(ek_keys),
            "exact_label_overlap": exact_lbl,
            "precision": round(exact_lbl / max(len(ek_keys), 1), 4),
            "recall": round(exact_lbl / max(len(ok_keys), 1), 4),
            "jaccard": round(exact_lbl / max(len(ok_keys | ek_keys), 1), 4),
            "per_signature": per_sig,
        }

    # Probability max abs error over active rows in clean_specs
    p_clean = p_sub[p_sub["Sample"].isin(clean_specs)]
    max_p_diff = 0.0
    if len(p_clean) > 0:
        pc_mat = p_clean[sig_cols].to_numpy(dtype=np.float64)
        pc_s = p_clean["Sample"].astype(str).to_numpy()
        pc_m = p_clean["Mutation Type"].astype(str).to_numpy()
        pc_t = p_clean["Mutation Subtype"].astype(str).to_numpy()
        diffs = []
        for i in range(len(p_clean)):
            k = (pc_s[i], pc_m[i], pc_t[i])
            pv = emul_prob_vec.get(k)
            if pv is not None:
                diffs.append(float(np.max(np.abs(pc_mat[i] - pv))))
        max_p_diff = round(max(diffs) if diffs else 0.0, 5)

    # Also store official per-channel probability lookup for E22-style comparison inside H1b bins
    off_prob_by_key: Dict[Tuple[str, str, str], np.ndarray] = {}
    if len(p_clean) > 0:
        pc_mat = p_clean[sig_cols].to_numpy(dtype=np.float64)
        pc_s = p_clean["Sample"].astype(str).to_numpy()
        pc_m = p_clean["Mutation Type"].astype(str).to_numpy()
        pc_t = p_clean["Mutation Subtype"].astype(str).to_numpy()
        for i in range(len(p_clean)):
            k = (pc_s[i], pc_m[i], pc_t[i])
            if k in emul_p70:
                off_prob_by_key[k] = pc_mat[i]

    # 3. Stream MAF ignoring i_OXOGFAIL / i_REMAPFAIL / i_snv_near_indel / i_repeat_masker / ref_context!
    guard_vault_final(stA.MAF_GZ)
    proc = subprocess.Popen(["gzip", "-dc", str(stA.MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vt = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"]

    raw_recs = []  # (spec_idx, ch, pos1, sig_id, mut_id, tri32, bm32, bp23, hi95, mx_p_emul, mx_p_off)
    spec_map: Dict[str, int] = {}
    spec_names: List[str] = []
    seen_mut = set()
    n_ref_ok = 0
    n_ref_mis = 0
    for line in proc.stdout:
        p = line.split("\t")
        spec = aliquot_to_spec.get(p[i_tsb])
        if spec is None or spec not in clean_specs:
            continue
        if p[i_vt] != "SNP":
            continue
        ch = stA.norm_chrom(p[i_chr])
        arr = chroms.get(ch)
        if arr is None:
            continue
        pos1 = int(p[i_pos])
        pos0 = pos1 - 1
        if pos0 < 5 or pos0 >= len(arr) - 5 or not v11_map[ch][pos0]:
            continue
        ref, alt = p[i_ref].upper(), p[i_alt].upper()
        if len(ref) != 1 or len(alt) != 1 or ref == alt or ref not in "ACGT" or alt not in "ACGT":
            continue
        rc_code = BASE_TO_IDX[ref]
        if int(arr[pos0]) != rc_code:
            n_ref_mis += 1
            continue
        n_ref_ok += 1

        a_idx = BASE_TO_IDX[alt]
        if rc_code in (1, 3):  # C or T
            mtype = f"{ref}>{alt}"
            tri3 = "ACGT"[int(arr[pos0 - 1])] + ref + "ACGT"[int(arr[pos0 + 1])]
            pyr = 0 if rc_code == 1 else 1
            bm3, bm2, bm1 = int(arr[pos0 - 3]), int(arr[pos0 - 2]), int(arr[pos0 - 1])
            bp1, bp2, bp3 = int(arr[pos0 + 1]), int(arr[pos0 + 2]), int(arr[pos0 + 3])
        else:  # G or A
            cr = "C" if rc_code == 2 else "T"
            mtype = f"{cr}>{'ACGT'[3 - a_idx]}"
            bm1_c, bp1_c = 3 - int(arr[pos0 + 1]), 3 - int(arr[pos0 - 1])
            tri3 = "ACGT"[bm1_c] + cr + "ACGT"[bp1_c]
            pyr = 0 if rc_code == 2 else 1
            bm3, bm2, bm1 = 3 - int(arr[pos0 + 3]), 3 - int(arr[pos0 + 2]), bm1_c
            bp1, bp2, bp3 = bp1_c, 3 - int(arr[pos0 - 2]), 3 - int(arr[pos0 - 3])

        key = (spec, mtype, tri3)
        lu = emul_p70.get(key)
        if lu is None:
            continue
        si, mx_p = lu
        # Canonical within-sample dedup matching nonPCAWG schema
        dk = (spec, ch, pos1, alt)
        if dk in seen_mut:
            continue
        seen_mut.add(dk)

        s_idx = spec_map.get(spec)
        if s_idx is None:
            s_idx = len(spec_names)
            spec_names.append(spec)
            spec_map[spec] = s_idx

        op_vec = off_prob_by_key.get(key)
        p_off_for_si = float(op_vec[si]) if op_vec is not None else float("nan")
        tri32 = pyr * 16 + bm1 * 4 + bp1
        raw_recs.append((s_idx, ch, pos1, si, MUT_TO_ID[mtype], tri32, bm3 * 4 + bm2, bp2 * 4 + bp3, mx_p >= 0.95, mx_p, p_off_for_si))
    proc.wait()

    # Apply same-sample min_dist >= 10 bp guard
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
    p_off_arr = np.asarray([r[10] for r in recs], dtype=np.float64)

    # Evaluate H1a, H1b, H1c, H2 identically to run_val_dev_audit2.py
    h1a_res = {}
    h1a_pass = 0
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
        cv = v03b.run_5fold_mix_cv(opp_16, don_arr[sub], tri_arr[sub] - s0, cd_full[sub], frozen_eta_odd=eta_fr, label=f"bridge_{target_split}_H1a_{ak}")
        req_f = cv.get("req_pos_folds", 999)
        passed = (
            (not cv.get("skipped", False))
            and cv["K"] >= 3
            and cv["dLL_frozen_tx_M3_vs_M2"] > 0.0 and cv["pos_dLL_frozen_tx_M3_vs_M2"] >= req_f
            and cv["dLL_M3_vs_M2"] > 0.0 and cv["pos_dLL_M3_vs_M2"] >= req_f
        )
        if passed:
            h1a_pass += 1
        off_arm = official_json["pcawg"]["H1a_class_arms"]["arms"][ak]
        h1a_res[ak] = {
            "emul": {"n_mut": cv["n_mut"], "K": cv["K"], "K_eff": cv["K_eff"], "dLL_tx": cv.get("dLL_frozen_tx_M3_vs_M2"), "folds_tx": cv.get("folds_dLL_frozen_tx_M3_vs_M2"), "dLL_M3_M2": cv.get("dLL_M3_vs_M2"), "folds_M3_M2": cv.get("folds_dLL_M3_vs_M2"), "pass": bool(passed)},
            "official": {"n_mut": off_arm["n_mut"], "K": off_arm["K"], "K_eff": off_arm["K_eff"], "dLL_tx": off_arm.get("dLL_frozen_tx_M3_vs_M2"), "folds_tx": off_arm.get("folds_dLL_frozen_tx_M3_vs_M2"), "dLL_M3_M2": off_arm.get("dLL_M3_vs_M2"), "pass": off_arm["pass"]},
        }

    h1b_res = {}
    h1b_pass = 0
    for ak, h1b_info in frozen["pcawg_prereg_h1b_u_ref"].items():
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

        cv95 = v03b.run_5fold_mix_cv(opp_16, don_arr[sub95], tri_arr[sub95] - s0, cd_full[sub95], frozen_eta_odd=eta_fr, label=f"bridge_{target_split}_H1b_{ak}")
        req_f = cv95.get("req_pos_folds", 999)
        tx_ok = (not cv95.get("skipped", False)) and cv95["K"] >= 3 and cv95["dLL_frozen_tx_M3_vs_M2"] > 0.0 and cv95["pos_dLL_frozen_tx_M3_vs_M2"] >= req_f

        d95_ids = np.unique(don_arr[sub95])
        d_to_row = {int(d): i for i, d in enumerate(d95_ids)}
        M = len(d95_ids)
        c70_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
        c95_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
        m70_in = base_m & np.isin(don_arr, d95_ids)
        rows70 = np.array([d_to_row[int(d)] for d in don_arr[m70_in]], dtype=np.int32)
        np.add.at(c70_d.reshape(M, 16, 16), (rows70, tri_arr[m70_in] - s0, cd_full[m70_in]), 1.0)
        rows95 = np.array([d_to_row[int(d)] for d in don_arr[sub95]], dtype=np.int32)
        np.add.at(c95_d.reshape(M, 16, 16), (rows95, tri_arr[sub95] - s0, cd_full[sub95]), 1.0)
        pur_d = v03b.paired_donor_bootstrap_purity(opp_16, c70_d, c95_d, u_ref, n_boot=1000)

        # Contamination in P_emul>=0.95 and 0.70<=P_emul<0.95 bins on D95 samples
        m_low_in = m70_in & (~hi95_arr)
        contam_emul_95 = round(float(np.mean(1.0 - p_emul_arr[sub95])) if sub95.any() else 0.0, 4)
        contam_emul_lo = round(float(np.mean(1.0 - p_emul_arr[m_low_in])) if m_low_in.any() else 0.0, 4)
        valid_off_95 = sub95 & np.isfinite(p_off_arr)
        valid_off_lo = m_low_in & np.isfinite(p_off_arr)
        contam_off_95 = round(float(np.mean(1.0 - p_off_arr[valid_off_95])) if valid_off_95.any() else 0.0, 4)
        contam_off_lo = round(float(np.mean(1.0 - p_off_arr[valid_off_lo])) if valid_off_lo.any() else 0.0, 4)
        share95 = round(float(pur_d["n_mut_p95_matched"] / max(pur_d["n_mut_p70_matched"], 1)), 4)

        pur_ok = (
            pur_d["alpha_proj_p95_matched"] > 0.0
            and pur_d["alpha_proj_p95_ci95"][0] > 0.0
            and pur_d["R_proj_matched"] >= 0.85
        )
        passed = bool(tx_ok and pur_ok)
        if passed:
            h1b_pass += 1
        off_b = official_json["pcawg"]["H1b_purity_arms"]["arms"][ak]
        off_p = off_b["matched_D95_purity"]
        h1b_res[ak] = {
            "emul": {
                "M": pur_d["n_matched_donors"],
                "K_eff_p95": cv95["K_eff"],
                "top_share_p95": cv95["top_cluster_share"],
                "n_mut_p70_matched": pur_d["n_mut_p70_matched"],
                "n_mut_p95_matched": pur_d["n_mut_p95_matched"],
                "share95": share95,
                "R_proj": pur_d["R_proj_matched"],
                "R_proj_ci95": pur_d["R_proj_matched_ci95"],
                "alpha95": round(pur_d["alpha_proj_p95_matched"], 4),
                "contam_emul_p95": contam_emul_95,
                "contam_emul_p70_95": contam_emul_lo,
                "contam_off_in_emul_p95": contam_off_95,
                "contam_off_in_emul_p70_95": contam_off_lo,
                "tx_ok": bool(tx_ok),
                "pass": passed,
            },
            "official": {
                "M": off_p["n_matched_donors"],
                "K_eff_p95": off_b["cv_p95"]["K_eff"],
                "top_share_p95": off_b["cv_p95"]["top_cluster_share"],
                "share95": round(float(off_p["n_mut_p95_matched"] / max(off_p["n_mut_p70_matched"], 1)), 4),
                "R_proj": off_p["R_proj_matched"],
                "R_proj_ci95": off_p["R_proj_matched_ci95"],
                "pass": off_b["pass"],
            },
        }

    h1c_res = {}
    h1c_pass = 0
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
            frozen_eta_odd=eta_fr, label=f"bridge_{target_split}_H1c_{ak}",
        )
        req_f = cv.get("req_pos_folds", 999)
        eligible = (not cv.get("skipped", False)) and cv["K"] >= 3 and cv["K_eff"] >= 2.0 and cv["n_mut"] >= 1500
        passed = bool(
            eligible
            and cv["dLL_frozen_tx_M3_vs_M2"] > 0.0 and cv["pos_dLL_frozen_tx_M3_vs_M2"] >= req_f
            and cv["dLL_M3_vs_M2"] > 0.0 and cv["pos_dLL_M3_vs_M2"] >= req_f
        )
        if passed:
            h1c_pass += 1
        off_c = official_json["pcawg"]["H1c_single_trinuc_arms"]["arms"][ak]
        h1c_res[ak] = {
            "emul": {"n_mut": cv["n_mut"], "K": cv["K"], "K_eff": cv["K_eff"], "dLL_tx": cv.get("dLL_frozen_tx_M3_vs_M2"), "dLL_M3_M2": cv.get("dLL_M3_vs_M2"), "pass": passed},
            "official": {"n_mut": off_c["n_mut"], "K": off_c["K"], "K_eff": off_c["K_eff"], "dLL_tx": off_c.get("dLL_frozen_tx_M3_vs_M2"), "dLL_M3_M2": off_c.get("dLL_M3_vs_M2"), "pass": off_c["pass"]},
        }

    h2_res = {}
    h2_pass = 0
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
        eligible = [(int(d), 1) for d, c in zip(dA, cA) if c >= 200] + [(int(d), 0) for d, c in zip(dB, cB) if c >= 200]
        y_all, g_all, cached_te = [], [], []
        for d_te, y_d in eligible:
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
            h2_pass += 1
        off_h2 = official_json["pcawg"]["H2_unseen_donor_gamma_te"]["pairs"][pk]
        h2_res[pk] = {
            "emul": {"nA": int(sum(y_all)), "nB": int(len(y_all) - sum(y_all)), "gamma_te_AUC": pt, "ci95": [lo, hi], "m2_ctrl": ctrl_m, "pass": passed},
            "official": {"nA": off_h2["nA"], "nB": off_h2["nB"], "gamma_te_AUC": off_h2["gamma_te_AUC_frozen_dev_delta"], "ci95": off_h2["gamma_te_ci95"], "m2_ctrl": off_h2["m2_zero_odd_ctrl_mean_AUC"], "pass": off_h2["pass"]},
        }

    print(
        f"[Bridge {target_split}] H1a={h1a_pass}/7 H1b={h1b_pass}/4 H1c={h1c_pass}/5 H2={h2_pass}/4 "
        f"(elapsed={time.time() - t0:.1f}s)",
        flush=True,
    )
    return {
        "split": target_split,
        "elapsed_sec": round(time.time() - t0, 1),
        "sample_qc": {
            "total_split_specs": len(split_specs),
            "n_excl_acc_lt_070": n_excl_acc,
            "n_excl_art_gt_005": n_excl_art,
            "clean_specs": len(clean_specs),
            "active_samples_post_maf": len(spec_names),
        },
        "maf_filter_stats": {
            "n_ref_ok": n_ref_ok,
            "n_ref_mismatch": n_ref_mis,
            "n_mindist_lt10_dropped": n_mindist_dropped,
            "n_snvs_p70": len(recs),
            "n_snvs_p95": int(hi95_arr.sum()),
        },
        "concordance_96ch": {
            "max_abs_prob_diff_clean": max_p_diff,
            "P70": _conc(off_p70, emul_p70),
            "P95": _conc(off_p95, emul_p95),
        },
        "H1a": {"pass_count": h1a_pass, "total": len(h1a_res), "pass": h1a_pass >= 6, "arms": h1a_res},
        "H1b": {"pass_count": h1b_pass, "total": len(h1b_res), "pass": h1b_pass >= 3, "arms": h1b_res},
        "H1c": {"pass_count": h1c_pass, "total": len(h1c_res), "pass": h1c_pass >= 4, "arms": h1c_res},
        "H2": {"pass_count": h2_pass, "total": len(h2_res), "pass": h2_pass == 4, "pairs": h2_res},
    }


def main() -> None:
    t0 = time.time()
    print("=== Track 11 T11-S22 Emulated nonPCAWG Posterior Bridge Validation (PCAWG DEV + VAL_DEV) ===", flush=True)
    for p in (SIG_CSV, PROB_CSV, HG19_FA_GZ, v02.SPLIT_TSV, stA.MAF_GZ, runner.FROZEN_PARAMS_JSON):
        guard_vault_final(p)
    runner.verify_sha(runner.FROZEN_PARAMS_JSON, runner.FROZEN_DEV_PARAMS_SHA256, "frozen_dev_params_v03b.json")
    runner.verify_sha(v02.SPLIT_TSV, "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c", "SPLIT_TSV")
    runner.verify_sha(SCRATCH_DIR / "hg19_bilateral_opp_cache.npz", v03b.HG19_OPP_CACHE_SHA, "hg19_bilateral_opp_cache.npz")

    frozen = json.loads(runner.FROZEN_PARAMS_JSON.read_text(encoding="utf-8"))
    off_dev = json.loads((RESULTS_DIR / "val_dev_runner_discovery_dryrun.json").read_text(encoding="utf-8"))
    off_val = json.loads((RESULTS_DIR / "val_dev_audit2_results.json").read_text(encoding="utf-8"))
    opp = v02.build_hg19_bilateral_opp_tables()

    split_df = pd.read_csv(v02.SPLIT_TSV, sep="\t")
    sig_df = pd.read_csv(SIG_CSV)
    prob_df = pd.read_csv(PROB_CSV)
    dev_specs = set(split_df[split_df["split"] == "discovery"]["icgc_specimen_id"].astype(str))
    W_dev, sig_cols, ch_keys = infer_reference_W_from_pcawg_dev(sig_df, prob_df, dev_specs)
    print(f"[W_dev] Inferred 96 x {len(sig_cols)} reference matrix from {len(dev_specs)} PCAWG DEV specimens", flush=True)

    chroms, v11_map = load_hg19_autosomes_and_valid11()
    dev_res = eval_split_emulated("discovery", split_df, sig_df, prob_df, W_dev, sig_cols, ch_keys, chroms, v11_map, opp, frozen, off_dev)
    val_res = eval_split_emulated("validation", split_df, sig_df, prob_df, W_dev, sig_cols, ch_keys, chroms, v11_map, opp, frozen, off_val)

    payload = {
        "track": "11_weft_polbar (T11-S22 nonPCAWG emulated-posterior bridge validation on PCAWG DEV & VAL_DEV)",
        "elapsed_sec": round(time.time() - t0, 1),
        "vault_final_io": "ZERO (nonPCAWG and 1000G chr20 untouched)",
        "discovery": dev_res,
        "validation": val_res,
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"[DONE] Saved -> {OUT_JSON} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

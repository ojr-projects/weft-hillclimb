#!/usr/bin/env python3
"""Frozen VAL_DEV / AUDIT 2 Replication Runner for Track 11 (WEFT-PolBar, v0.3b).

Pre-registered, hash-locked evaluation script implementing all six hypothesis families
(H1a, H1b, H1c, H2, H3, H4) from splits/VAL_DEV_PREREG.md cleanly and deterministically:
  - Default `--split discovery` reads ONLY PCAWG `split == "discovery"` + 1000G `chr22` (DEV dry-run)
    and writes `results/val_dev_runner_discovery_dryrun.json`.
  - `--split validation --confirm-audit1-go` reads PCAWG `split == "validation"` + 1000G `chr18`
    and writes `results/val_dev_audit2_results.json`. Requires explicit `--confirm-audit1-go`
    after Claude Fable AUDIT 1 GO.
  - VAULT_FINAL (`nonpcawg`, `chr20`) is strictly forbidden under every mode.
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
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy.stats import spearmanr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys_ref as wp  # noqa: E402
import v01_polbar_gate_steps1to3 as stA  # noqa: E402
import v02_polbar_pole_pold1_and_bilateral as v02  # noqa: E402
import v03b_polbar_audit1_pass3 as v03b  # noqa: E402

REPO_ROOT = stA.REPO_ROOT
SCRATCH_DIR = stA.SCRATCH_DIR
RESULTS_DIR = stA.RESULTS_DIR

FROZEN_PARAMS_JSON = RESULTS_DIR / "frozen_dev_params_v03b.json"
FROZEN_DEV_PARAMS_SHA256 = "bc814878b4871eda2d0547885a9ec65615405801c01be3c7b75f2767971d2a54"

MUT_CLASSES = stA.MUT_CLASSES
MUT_TO_ID = stA.MUT_TO_ID
AUTOSOMES_CHR = stA.AUTOSOMES_CHR
BASE_TO_IDX = stA.BASE_TO_IDX
LUT_UPPER = stA.LUT_UPPER


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_sha(path: Path, expected: str, label: str) -> str:
    got = sha256_file(path)
    if expected != "TBD_UPDATE_AFTER_V03B" and got != expected:
        raise RuntimeError(f"SHA256 mismatch on {label} ({path}): {got} != {expected}")
    return got


def guard_vault_final(path: Path) -> None:
    low = str(path).lower()
    if "nonpcawg" in low or "chr20" in low:
        raise RuntimeError(f"VAULT_FINAL HARD SEAL VIOLATION: {path}")


def eval_pcawg_split(target_split: str, opp: Dict[str, np.ndarray], frozen: Dict) -> Dict:
    verify_sha(v02.SPLIT_TSV, "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c", "SPLIT_TSV")
    verify_sha(v02.GENCODE_V19_TXT, v02.GENCODE_V19_SHA, "GENCODE_V19")

    split_aliquot_to_spec: Dict[str, Tuple[str, str]] = {}
    split_specs = set()
    with v02.SPLIT_TSV.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        c = {n: i for i, n in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[c["split"]] != target_split:
                continue  # FIRST-LINE SPLIT GUARD
            don, spec = p[c["icgc_donor_id"]], p[c["icgc_specimen_id"]]
            split_specs.add(spec)
            for alq in p[c["aliquot_ids"]].split(","):
                alq = alq.strip()
                if alq:
                    split_aliquot_to_spec[alq] = (spec, don)

    sig_lookup: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    with v02.PROB_CSV.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        sig_names = hdr[4:]
        for line in fh:
            p = line.rstrip("\n").split(",")
            spec = p[0]
            if spec not in split_specs:
                continue
            mtype = p[2]
            if mtype not in MUT_TO_ID:
                continue
            probs = [float(x) for x in p[4:]]
            mx = max(probs)
            if mx >= 0.70:
                sig_lookup[(spec, mtype, p[3])] = (probs.index(mx), mx)

    COMP_STR = stA.COMP_STR
    rec_donor, rec_sig, rec_mut, rec_tri32 = [], [], [], []
    rec_m32, rec_p23, rec_hi95 = [], [], []
    rec_pos_ch: Dict[str, List[Tuple]] = defaultdict(list)
    donor_map: Dict[str, int] = {}
    donor_names: List[str] = []
    seen_mut = set()

    proc = subprocess.Popen(["gzip", "-dc", str(v02.MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vt = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"]
    i_ctx, i_oxog, i_remap = col["ref_context"], col["i_OXOGFAIL"], col["i_REMAPFAIL"]
    i_near, i_rmsk = col["i_snv_near_indel"], col["i_repeat_masker"]

    rid = 0
    for line in proc.stdout:
        p = line.split("\t")
        info = split_aliquot_to_spec.get(p[i_tsb])
        if info is None:
            continue  # FIRST-LINE SPLIT GUARD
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
            mtype, seq21, is_fwd = f"{ref}>{alt}", ctx_up, True
        else:
            mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            seq21 = ctx_up[::-1].translate(COMP_STR)
            is_fwd = False
        spec, donor = info
        lu = sig_lookup.get((spec, mtype, seq21[9:12]))
        if lu is None:
            continue
        si, mx_p = lu
        pos1 = int(p[i_pos])
        dk = (donor, ch, pos1, alt)
        if dk in seen_mut:
            continue
        seen_mut.add(dk)

        di = donor_map.get(donor)
        if di is None:
            di = len(donor_names)
            donor_names.append(donor)
            donor_map[donor] = di

        bm3, bm2, bm1 = BASE_TO_IDX[seq21[7]], BASE_TO_IDX[seq21[8]], BASE_TO_IDX[seq21[9]]
        bp1, bp2, bp3 = BASE_TO_IDX[seq21[11]], BASE_TO_IDX[seq21[12]], BASE_TO_IDX[seq21[13]]
        pyr = 0 if mtype[0] == "C" else 1
        rec_donor.append(di)
        rec_sig.append(si)
        rec_mut.append(MUT_TO_ID[mtype])
        rec_tri32.append(pyr * 16 + bm1 * 4 + bp1)
        rec_m32.append(bm3 * 4 + bm2)
        rec_p23.append(bp2 * 4 + bp3)
        rec_hi95.append(mx_p >= 0.95)
        rec_pos_ch[ch].append((pos1, rid, is_fwd))
        rid += 1
    proc.wait()

    don_arr = np.asarray(rec_donor, dtype=np.int32)
    sig_arr = np.asarray(rec_sig, dtype=np.int16)
    mut_arr = np.asarray(rec_mut, dtype=np.uint8)
    tri_arr = np.asarray(rec_tri32, dtype=np.uint8)
    cm32 = np.asarray(rec_m32, dtype=np.uint8)
    cp23 = np.asarray(rec_p23, dtype=np.uint8)
    hi95_arr = np.asarray(rec_hi95, dtype=bool)
    reg_arr, _ = v02.annotate_gencode_rfd_hg19(rec_pos_ch, rid)
    sig_to_id = {s: i for i, s in enumerate(sig_names)}

    # --- H1a: 7 Frozen Class Arms (Frozen-DEV eta_odd transfer + within-split M3 vs M2 CV) ---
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
        cv = v03b.run_5fold_mix_cv(opp_16, don_arr[sub], tri_arr[sub] - s0, cd_full[sub], frozen_eta_odd=eta_fr, label=f"runner_H1a_{ak}")
        t1_full = np.zeros((16, 4, 4), dtype=np.float64)
        np.add.at(t1_full.reshape(16, 16), (tri_arr[sub] - s0, cd_full[sub]), 1.0)
        eta_split = v03b.fit_nested_flex(opp_16, t1_full)["eta_m3"][6:9]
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

    # --- H1b: 4 High-Purity Arms (P >= 0.95 frozen transfer + matched-donor D_95 unbiased projection retention) ---
    h1b_res = {}
    h1b_pass_cnt = 0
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

        cv95 = v03b.run_5fold_mix_cv(opp_16, don_arr[sub95], tri_arr[sub95] - s0, cd_full[sub95], frozen_eta_odd=eta_fr, label=f"runner_H1b_{ak}")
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

        pur_ok = (
            pur_d["alpha_proj_p95_matched"] > 0.0
            and pur_d["alpha_proj_p95_ci95"][0] > 0.0
            and pur_d["R_proj_matched"] >= 0.85
        )
        passed = bool(tx_ok and pur_ok)
        if passed:
            h1b_pass_cnt += 1
        h1b_res[ak] = {"cv_p95": cv95, "matched_D95_purity": pur_d, "tx_ok": bool(tx_ok), "purity_ok": bool(pur_ok), "pass": passed}

    # --- H1c: 5 Frozen Single-Dominant-Trinucleotide Arms (Strict Fixed Denominator = 5) ---
    h1c_res = {}
    h1c_pass_cnt = 0
    for ak, info_c in frozen["pcawg_prereg_h1c_eta_odd"].items():
        # Format: SBS17b_CTT>G__p23__p70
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
            frozen_eta_odd=eta_fr, label=f"runner_H1c_{ak}",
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

    # --- H2: Frozen-DEV Bilateral delta_dev Unseen-Donor gamma_te AUC + Stratified Donor-Bootstrap CI ---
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
            h2_pass_cnt += 1
        h2_res[pk] = {
            "nA": int(sum(y_all)), "nB": int(len(y_all) - sum(y_all)),
            "gamma_te_AUC_frozen_dev_delta": pt, "gamma_te_ci95": [lo, hi],
            "m2_zero_odd_ctrl_mean_AUC": ctrl_m, "pass": passed,
        }

    # --- H3: Frozen 15 Signatures / 24 Arms Intergenic Polarity vs Intragenic TSB ---
    sig_groups = defaultdict(list)
    for arm_str in frozen["polarity_prereg_24_arms"]:
        sname, mcls = arm_str.split(" ")
        si, mi = sig_to_id[sname], MUT_TO_ID[mcls]
        pid = 0 if mi < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        sub = (sig_arr == si) & (mut_arr == mi)
        rg = reg_arr[sub]
        m_int, m_un, m_tr = rg == 1, rg == 2, rg == 3
        t32 = tri_arr[sub]
        r_p = v02._eval_obs_mask(t32[m_int], cp23[sub][m_int], pid, opp["p23_inter"])
        r_m = v02._eval_obs_mask(t32[m_int], cm32[sub][m_int], pid, opp["m32_inter"])
        opp_u, opp_t = float(opp["p23_untrans"][s0:s1].sum()), float(opp["p23_trans"][s0:s1].sum())
        tsb = math.log2((max(int(m_un.sum()), 1) / opp_u) / (max(int(m_tr.sum()), 1) / opp_t))
        pol = math.log((r_p["T_odd_cond"] + 1.0) / (r_m["T_odd_cond"] + 1.0))
        sig_groups[sname].append((tsb, pol))

    ts15 = np.array([float(np.mean([x[0] for x in sig_groups[s]])) for s in frozen["polarity_prereg_15_signatures"]])
    pl15 = np.array([float(np.mean([x[1] for x in sig_groups[s]])) for s in frozen["polarity_prereg_15_signatures"]])
    rho15, p_as15 = spearmanr(ts15, pl15)
    rng_h3 = np.random.default_rng(2026120666)
    ge15_one = ge15_two = 0
    for _ in range(5000):
        rp, _ = spearmanr(ts15, rng_h3.permutation(pl15))
        if rp >= rho15 - 1e-12:
            ge15_one += 1
        if abs(rp) >= abs(rho15) - 1e-12:
            ge15_two += 1
    p_one_perm = (ge15_one + 1) / 5001.0
    p_two_perm = (ge15_two + 1) / 5001.0
    nonuv_idx = [i for i, s in enumerate(frozen["polarity_prereg_15_signatures"]) if not s.startswith("SBS7")]
    rho_nouv, p_nouv = spearmanr(ts15[nonuv_idx], pl15[nonuv_idx])
    h3_pass = bool(rho15 > 0.0 and p_one_perm < 0.025 and rho_nouv > 0.30)
    h3_res = {
        "n_signatures": len(frozen["polarity_prereg_15_signatures"]),
        "spearman_rho": round(float(rho15), 4),
        "p_one_perm_5000": round(p_one_perm, 5),
        "p_two_perm_5000": round(p_two_perm, 5),
        "non_uv_n": len(nonuv_idx),
        "non_uv_spearman_rho": round(float(rho_nouv), 4),
        "non_uv_p_two": float(f"{p_nouv:.3e}"),
        "pass": h3_pass,
    }

    return {
        "n_donors": len(donor_names),
        "n_snvs_p70": int(rid),
        "n_snvs_p95": int(hi95_arr.sum()),
        "H1a_class_arms": {"pass_count": h1a_pass_cnt, "total": len(h1a_res), "pass": h1a_pass_cnt >= 6, "arms": h1a_res},
        "H1b_purity_arms": {"pass_count": h1b_pass_cnt, "total": len(h1b_res), "pass": h1b_pass_cnt >= 3, "arms": h1b_res},
        "H1c_single_trinuc_arms": {"pass_count": h1c_pass_cnt, "total": len(h1c_res), "pass": h1c_pass_cnt >= 4, "arms": h1c_res},
        "H2_unseen_donor_gamma_te": {"pass_count": h2_pass_cnt, "total": len(h2_res), "pass": h2_pass_cnt == 4, "pairs": h2_res},
        "H3_polarity_correlation": h3_res,
    }


def eval_1000g_chrom_h4(target_chrom: str, frozen: Dict) -> Dict:
    if target_chrom not in ("chr22", "chr18"):
        raise RuntimeError(f"Unsupported chromosome {target_chrom!r}")
    vcf_path = Path(f"/home/oliver/code/WEFT/data/germline/1000g_30x_{target_chrom}.annotated.vcf.gz")
    guard_vault_final(vcf_path)
    guard_vault_final(v02.HG38_FA_GZ)

    proc = subprocess.Popen(["gzip", "-dc", str(v02.HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    in_c, chunks = False, []
    for raw in proc.stdout:
        if raw.startswith(b">"):
            hdr = raw[1:].split()[0].decode("ascii")
            if in_c:
                break
            in_c = hdr == target_chrom
        elif in_c:
            chunks.append(raw.rstrip(b"\r\n"))
    if proc.stdout is not None:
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

    if target_chrom == "chr22":
        c22_cache = SCRATCH_DIR / "hg38_chr22_opp_cache.npz"
        verify_sha(c22_cache, v03b.HG38_CHR22_OPP_CACHE_SHA, "hg38_chr22_opp_cache.npz")
        cached_p23 = np.load(c22_cache)["opp_p23_full"].astype(np.float64)
        assert np.array_equal(cached_p23, opp_c["p23_full"]), "chr22 cached opp_p23_full mismatch"

    obs_p23 = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    obs_m32 = np.zeros((2, 6, 16, 4, 4), dtype=np.float64)
    with gzip.open(vcf_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if p[0] != target_chrom or p[6] != "PASS":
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
            v03b.assert_m3_mixg_nested(mf, mg["probs"], label=f"H4_{target_chrom}_{mcls}_{arm_tag}_b{te_b}")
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
    return {"chrom": target_chrom, "pass_count": pass_cnt, "total": len(cells_res), "pass": pass_cnt >= 4, "cells": cells_res}


def main() -> None:
    ap = argparse.ArgumentParser(description="Frozen VAL_DEV Replication Runner for Track 11 (v0.3b)")
    ap.add_argument("--split", choices=["discovery", "validation"], default="discovery")
    ap.add_argument("--confirm-audit1-go", action="store_true", default=False)
    args = ap.parse_args()

    if args.split == "validation" and not args.confirm_audit1_go:
        raise RuntimeError("REFUSED: --split validation requires --confirm-audit1-go after AUDIT 1 GO")

    t0 = time.time()
    verify_sha(FROZEN_PARAMS_JSON, FROZEN_DEV_PARAMS_SHA256, "frozen_dev_params_v03b.json")
    verify_sha(SCRATCH_DIR / "hg19_bilateral_opp_cache.npz", v03b.HG19_OPP_CACHE_SHA, "hg19_bilateral_opp_cache.npz")
    frozen = json.loads(FROZEN_PARAMS_JSON.read_text(encoding="utf-8"))
    opp = v02.build_hg19_bilateral_opp_tables()

    v03b.NESTEDNESS_AUDIT["n_checks"] = 0
    v03b.NESTEDNESS_AUDIT["min_train_nobs_dLL_M3_vs_mixG"] = float("inf")
    v03b.NESTEDNESS_AUDIT["min_train_raw_dLL_M3_vs_mixG"] = float("inf")
    v03b.NESTEDNESS_AUDIT["failures"] = 0

    pcawg_res = eval_pcawg_split(args.split, opp, frozen)
    target_chrom = "chr22" if args.split == "discovery" else "chr18"
    h4_res = eval_1000g_chrom_h4(target_chrom, frozen)

    nested_summary = {
        "n_checks": int(v03b.NESTEDNESS_AUDIT["n_checks"]),
        "min_train_nobs_dLL_M3_vs_mixG": round(float(v03b.NESTEDNESS_AUDIT["min_train_nobs_dLL_M3_vs_mixG"]), 6),
        "min_train_raw_dLL_M3_vs_mixG": round(float(v03b.NESTEDNESS_AUDIT["min_train_raw_dLL_M3_vs_mixG"]), 6),
        "failures": int(v03b.NESTEDNESS_AUDIT["failures"]),
    }

    out_name = "val_dev_runner_discovery_dryrun.json" if args.split == "discovery" else "val_dev_audit2_results.json"
    out_path = RESULTS_DIR / out_name
    payload = {
        "track": "11_weft_polbar (v0.3b)",
        "split": args.split,
        "frozen_dev_params_sha256": sha256_file(FROZEN_PARAMS_JSON),
        "elapsed_sec": round(time.time() - t0, 1),
        "nestedness_audit": nested_summary,
        "pcawg": pcawg_res,
        "H4_1000g_sbs5_transfer": h4_res,
    }
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"[DONE] Runner ({args.split}) saved -> {out_path} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""T11-S22 Pre-Unseal Power Certificates & Fable Optional APOBEC Rule Analysis (PCAWG DEV + VAL_DEV).

STRICT ZERO-VAULT-I/O GUARD:
  - Reads ONLY official PCAWG `discovery` (DEV) + `validation` (VAL_DEV) and `hg19.fa.gz`/`opp_cache`.
  - Refuses any path containing `nonpcawg` or `chr20`.

Computes:
  1. Subsampling power certificates (>= 80% pass probability) for H1a (7 arms), H1c (5 arms), H2 (4 pairs),
     and H1b (3 claim arms: SBS17b T>G__p23, SBS13 C>G__p23, SBS2 C>T__p23).
  2. Head-to-head empirical Power(genuine) vs FPR(calibrated nested mixture) comparing:
       (A) Base H1b rule: tx_ok & alpha95 > 0 & alpha95_ci_lo > 0 & R_proj >= 0.85
       (B) Fable optional rule: Base rule AND R_proj_ci_lo > mix_expected_R
     under both equal-burden donors and realistic concentrated donors (matching VAL_DEV APOBEC K_eff).

Writes:
  workspaces/tier2_lab/11_weft_polbar/results/v04_power_certificates_dev_val.json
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
from scipy.optimize import brentq

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import v01_polbar_gate_steps1to3 as stA  # noqa: E402
import v02_polbar_pole_pold1_and_bilateral as v02  # noqa: E402
import v03b_polbar_audit1_pass3 as v03b  # noqa: E402
import run_val_dev_audit2 as runner  # noqa: E402

RESULTS_DIR = stA.RESULTS_DIR
SCRATCH_DIR = stA.SCRATCH_DIR
OUT_JSON = RESULTS_DIR / "v04_power_certificates_dev_val.json"

MUT_TO_ID = stA.MUT_TO_ID
AUTOSOMES_CHR = stA.AUTOSOMES_CHR
BASE_TO_IDX = stA.BASE_TO_IDX


def guard_vault_final(path: Path) -> None:
    low = str(path).lower()
    if "nonpcawg" in low or "chr20" in low:
        raise RuntimeError(f"VAULT_FINAL HARD SEAL VIOLATION: {path}")


def load_pcawg_official_dev_and_val() -> Dict:
    """Load official PCAWG discovery + validation SNVs matching run_val_dev_audit2.py."""
    for p in (v02.SPLIT_TSV, v02.PROB_CSV, v02.MAF_GZ, runner.FROZEN_PARAMS_JSON):
        guard_vault_final(p)
    runner.verify_sha(v02.SPLIT_TSV, "854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c", "SPLIT_TSV")

    split_aliquot_to_info: Dict[str, Tuple[str, str, str]] = {}
    target_specs = set()
    with v02.SPLIT_TSV.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        c = {n: i for i, n in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            sp_name = p[c["split"]]
            if sp_name not in ("discovery", "validation"):
                continue  # FIRST-LINE SPLIT GUARD (ZERO nonPCAWG)
            don, spec = p[c["icgc_donor_id"]], p[c["icgc_specimen_id"]]
            target_specs.add(spec)
            for alq in p[c["aliquot_ids"]].split(","):
                alq = alq.strip()
                if alq:
                    split_aliquot_to_info[alq] = (sp_name, spec, don)

    sig_lookup: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    with v02.PROB_CSV.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split(",")
        sig_names = hdr[4:]
        for line in fh:
            p = line.rstrip("\n").split(",")
            spec = p[0]
            if spec not in target_specs:
                continue
            mtype = p[2]
            if mtype not in MUT_TO_ID:
                continue
            probs = [float(x) for x in p[4:]]
            mx = max(probs)
            if mx >= 0.70:
                sig_lookup[(spec, mtype, p[3])] = (probs.index(mx), mx)

    COMP_STR = stA.COMP_STR
    rec_split, rec_donor, rec_sig, rec_mut, rec_tri32 = [], [], [], [], []
    rec_m32, rec_p23, rec_hi95, rec_prob = [], [], [], []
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

    for line in proc.stdout:
        p = line.split("\t")
        info = split_aliquot_to_info.get(p[i_tsb])
        if info is None:
            continue
        sp_name, spec, donor = info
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
            mtype, seq21 = f"{ref}>{alt}", ctx_up
        else:
            mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            seq21 = ctx_up[::-1].translate(COMP_STR)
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
        rec_split.append(0 if sp_name == "discovery" else 1)
        rec_donor.append(di)
        rec_sig.append(si)
        rec_mut.append(MUT_TO_ID[mtype])
        rec_tri32.append(pyr * 16 + bm1 * 4 + bp1)
        rec_m32.append(bm3 * 4 + bm2)
        rec_p23.append(bp2 * 4 + bp3)
        rec_hi95.append(mx_p >= 0.95)
        rec_prob.append(mx_p)
    proc.wait()

    return {
        "sig_names": sig_names,
        "split_arr": np.asarray(rec_split, dtype=np.uint8),
        "don_arr": np.asarray(rec_donor, dtype=np.int32),
        "sig_arr": np.asarray(rec_sig, dtype=np.int16),
        "mut_arr": np.asarray(rec_mut, dtype=np.uint8),
        "tri_arr": np.asarray(rec_tri32, dtype=np.uint8),
        "cm32": np.asarray(rec_m32, dtype=np.uint8),
        "cp23": np.asarray(rec_p23, dtype=np.uint8),
        "hi95_arr": np.asarray(rec_hi95, dtype=bool),
        "prob_arr": np.asarray(rec_prob, dtype=np.float64),
    }


def build_donor_tensors(
    don_sub: np.ndarray, tri_sub: np.ndarray, cd_sub: np.ndarray, S: int
) -> Tuple[np.ndarray, np.ndarray]:
    """Group SNVs into exact per-donor count tensors C_donors (K, S, 4, 4)."""
    uniq_d, inv = np.unique(don_sub, return_inverse=True)
    K = len(uniq_d)
    C_donors = np.zeros((K, S, 4, 4), dtype=np.float64)
    np.add.at(C_donors.reshape(K, S, 16), (inv, tri_sub, cd_sub), 1.0)
    return uniq_d, C_donors


def run_5fold_m2_m3_tx_cv_from_tensors(
    opp_S: np.ndarray,
    C_donors: np.ndarray,
    frozen_eta_odd: np.ndarray,
    n_folds: int = 5,
    seed: int = 20261206,
) -> Dict:
    """Bit-identical to v03b.run_5fold_mix_cv for M2, M3, and frozen_tx (skips mixG for speed)."""
    K = C_donors.shape[0]
    counts_d = C_donors.sum(axis=(1, 2, 3))
    n_mut = int(counts_d.sum())
    sq_sum = float(np.sum(counts_d ** 2))
    k_eff = float((float(n_mut) ** 2) / sq_sum) if sq_sum > 0.0 else 0.0
    if K < n_folds:
        n_folds = K
    if K < 2 or n_mut < 500:
        return {
            "skipped": True,
            "K": int(K),
            "K_eff": round(k_eff, 2),
            "n_mut": n_mut,
            "dLL_M3_vs_M2": 0.0,
            "pos_dLL_M3_vs_M2": 0,
            "dLL_frozen_tx_M3_vs_M2": 0.0,
            "pos_dLL_frozen_tx_M3_vs_M2": 0,
            "pass": False,
        }

    rng = np.random.default_rng(seed)
    perm_idx = rng.permutation(K)
    folds = np.array_split(perm_idx, n_folds)
    t_total = C_donors.sum(axis=0)

    dll_m2, dll_tx = 0.0, 0.0
    pos_m2, pos_tx = 0, 0
    for f_idx in folds:
        t1_te = C_donors[f_idx].sum(axis=0)
        t1_tr = t_total - t1_te
        mods = v03b.fit_nested_flex(opp_S, t1_tr, l2_reg=0.02)
        ll_m2 = v03b.eval_probs_ll(mods["M2"], t1_te)
        ll_m3 = v03b.eval_probs_ll(mods["M3"], t1_te)
        m3_tx = v02._transfer_odd_preserving_marginals(mods["M2"], frozen_eta_odd)
        ll_tx = v03b.eval_probs_ll(m3_tx, t1_te)
        d_m2 = ll_m3 - ll_m2
        d_tx = ll_tx - ll_m2
        dll_m2 += d_m2
        dll_tx += d_tx
        if d_m2 > 0.0:
            pos_m2 += 1
        if d_tx > 0.0:
            pos_tx += 1

    req_f = int(math.ceil(0.8 * n_folds)) if n_folds >= 3 else 999
    passed = bool(K >= 3 and dll_tx > 0.0 and pos_tx >= req_f and dll_m2 > 0.0 and pos_m2 >= req_f)
    return {
        "skipped": False,
        "K": int(K),
        "K_eff": round(k_eff, 2),
        "n_mut": n_mut,
        "dLL_M3_vs_M2": round(dll_m2, 2),
        "pos_dLL_M3_vs_M2": pos_m2,
        "dLL_frozen_tx_M3_vs_M2": round(dll_tx, 2),
        "pos_dLL_frozen_tx_M3_vs_M2": pos_tx,
        "pass": passed,
    }


def calibrate_mixture_expected_r(
    opp_16: np.ndarray, share95: float, c95: float, c70_95: float, target_norm95: float
) -> Dict:
    """Compute exact expected R_proj under calibrated mix_add_rceven_vs_flat & mix_opposite_additive."""
    s = opp_16.sum(axis=(1, 2), keepdims=True)
    p0 = np.divide(opp_16, s, out=np.zeros_like(opp_16), where=s > 0)
    rA = np.array([-0.8, -0.3, 0.2, 0.9], dtype=np.float64)
    cA = np.array([-0.8, 0.9, -0.3, 0.2], dtype=np.float64)
    ev_log = (v03b.X_EVEN @ np.array([0.30, -0.25, 0.20, 0.20, -0.15, 0.10]))[None, :].reshape(1, 4, 4)

    res = {}
    for fam in ("mix_add_rceven_vs_flat", "mix_opposite_additive"):
        def _build(amp: float):
            if fam == "mix_add_rceven_vs_flat":
                pt = p0 * np.exp(amp * (rA[None, :, None] + cA[None, None, :]) + ev_log)
                pt /= pt.sum(axis=(1, 2), keepdims=True)
                pc = p0
            else:
                pt = p0 * np.exp(amp * (rA[None, :, None] + cA[None, None, :]))
                pt /= pt.sum(axis=(1, 2), keepdims=True)
                pc = p0 * np.exp(-amp * (rA[None, :, None] + cA[None, None, :]))
                pc /= pc.sum(axis=(1, 2), keepdims=True)
            p95 = (1.0 - c95) * pt + c95 * pc
            p95 /= p95.sum(axis=(1, 2), keepdims=True)
            plo = (1.0 - c70_95) * pt + c70_95 * pc
            plo /= plo.sum(axis=(1, 2), keepdims=True)
            p70 = share95 * p95 + (1.0 - share95) * plo
            p70 /= p70.sum(axis=(1, 2), keepdims=True)
            return p95, plo, p70

        amp_star = brentq(
            lambda a: float(np.linalg.norm(v02._fast_theta_odd_cond(opp_16, 1e6 * _build(a)[0])[0])) - target_norm95,
            0.02, 4.5, xtol=1e-4,
        )
        p95, plo, p70 = _build(amp_star)
        th70, _ = v02._fast_theta_odd_cond(opp_16, 1e6 * p70)
        th95, _ = v02._fast_theta_odd_cond(opp_16, 1e6 * p95)
        u_ref = th70 / max(float(np.linalg.norm(th70)), 1e-12)
        exp_r = float(u_ref @ th95) / max(float(u_ref @ th70), 1e-12)
        res[fam] = {"amp": round(float(amp_star), 4), "exp_R_proj": round(exp_r, 4), "p95": p95, "plo": plo, "u_ref": u_ref}
    max_exp = max(res["mix_add_rceven_vs_flat"]["exp_R_proj"], res["mix_opposite_additive"]["exp_R_proj"])
    return {"max_exp_R_proj": round(max_exp, 4), "families": res}


def _eval_h1b_base_and_fable(
    opp_16: np.ndarray,
    c70_d: np.ndarray,
    c95_d: np.ndarray,
    u_ref: np.ndarray,
    eta_fr95: np.ndarray,
    mix_exp_r: float,
    tx_seed: int,
    boot_seed: int,
    n_boot: int = 200,
) -> Tuple[bool, bool, float, Dict]:
    """Exact short-circuit evaluator for Base vs Fable optional H1b rule (zero approximation)."""
    M = c95_d.shape[0]
    counts_95 = c95_d.sum(axis=(1, 2, 3))
    if M >= 3 and int(counts_95.sum()) >= 500:
        cv_tx = run_5fold_m2_m3_tx_cv_from_tensors(opp_16, c95_d, eta_fr95, seed=tx_seed)
        tx_ok = (not cv_tx["skipped"]) and cv_tx["dLL_frozen_tx_M3_vs_M2"] > 0.0 and cv_tx["pos_dLL_frozen_tx_M3_vs_M2"] >= int(math.ceil(0.8 * min(5, M)))
    else:
        sq = float(np.sum(counts_95 ** 2))
        k_eff = float((float(counts_95.sum()) ** 2) / sq) if sq > 0.0 else 0.0
        cv_tx = {"K_eff": round(k_eff, 2), "n_mut": int(counts_95.sum())}
        tx_ok = False

    t70, t95 = c70_d.sum(axis=0), c95_d.sum(axis=0)
    th70, _ = v02._fast_theta_odd_cond(opp_16, t70)
    th95, _ = v02._fast_theta_odd_cond(opp_16, t95)
    a70 = float(u_ref @ th70)
    a95 = float(u_ref @ th95)
    r_proj = a95 / a70 if abs(a70) > 1e-12 else 0.0
    if (not tx_ok) or a95 <= 0.0 or r_proj < 0.85:
        return False, False, r_proj, cv_tx

    pur = v03b.paired_donor_bootstrap_purity(opp_16, c70_d, c95_d, u_ref, n_boot=n_boot, seed=boot_seed)
    b_ok = bool(pur["alpha_proj_p95_matched"] > 0.0 and pur["alpha_proj_p95_ci95"][0] > 0.0 and pur["R_proj_matched"] >= 0.85)
    f_ok = bool(b_ok and pur["R_proj_matched_ci95"][0] > mix_exp_r)
    return b_ok, f_ok, pur["R_proj_matched"], cv_tx


def eval_fpr_under_weights(
    rng: np.random.Generator,
    opp_16: np.ndarray,
    p95_pop: np.ndarray,
    plo_pop: np.ndarray,
    u_ref: np.ndarray,
    weights: np.ndarray,
    tot_p70: int,
    share95: float,
    eta_fr95: np.ndarray,
    mix_exp_r: float,
    n_reps: int = 32,
) -> Dict:
    M = len(weights)
    w = weights / weights.sum()
    tri_w = opp_16.sum(axis=(1, 2))
    tri_w /= tri_w.sum()
    base_pass, fable_pass = 0, 0
    r_vals = []
    for r_i in range(n_reps):
        c95_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
        c70_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
        n70_per_d = np.maximum(np.round(tot_p70 * w).astype(int), 20)
        for d in range(M):
            n95_d = max(1, int(round(n70_per_d[d] * share95)))
            nlo_d = max(1, int(n70_per_d[d] - n95_d))
            t95_cnt = rng.multinomial(n95_d, tri_w)
            tlo_cnt = rng.multinomial(nlo_d, tri_w)
            low_d = np.zeros((16, 4, 4), dtype=np.float64)
            for s in range(16):
                if t95_cnt[s] > 0:
                    c95_d[d, s] = rng.multinomial(int(t95_cnt[s]), p95_pop[s].ravel()).reshape(4, 4)
                if tlo_cnt[s] > 0:
                    low_d[s] = rng.multinomial(int(tlo_cnt[s]), plo_pop[s].ravel()).reshape(4, 4)
            c70_d[d] = c95_d[d] + low_d

        b_ok, f_ok, r_proj, _ = _eval_h1b_base_and_fable(
            opp_16, c70_d, c95_d, u_ref, eta_fr95, mix_exp_r,
            tx_seed=92000 + r_i, boot_seed=93000 + r_i, n_boot=200,
        )
        r_vals.append(r_proj)
        if b_ok:
            base_pass += 1
        if f_ok:
            fable_pass += 1
    return {
        "M": M,
        "K_eff": round(float(1.0 / np.sum(w ** 2)), 2),
        "top_share": round(float(w.max()), 3),
        "mean_R": round(float(np.mean(r_vals)), 4),
        "base_FPR": round(base_pass / n_reps, 4),
        "fable_FPR": round(fable_pass / n_reps, 4),
        "base_passes": f"{base_pass}/{n_reps}",
        "fable_passes": f"{fable_pass}/{n_reps}",
    }


def main() -> None:
    t0 = time.time()
    print("=== Track 11 T11-S22 Power Certificates & Fable APOBEC Rule Check ===", flush=True)
    runner.verify_sha(runner.FROZEN_PARAMS_JSON, runner.FROZEN_DEV_PARAMS_SHA256, "frozen_dev_params_v03b.json")
    runner.verify_sha(SCRATCH_DIR / "hg19_bilateral_opp_cache.npz", v03b.HG19_OPP_CACHE_SHA, "hg19_bilateral_opp_cache.npz")

    frozen = json.loads(runner.FROZEN_PARAMS_JSON.read_text(encoding="utf-8"))
    val_off = json.loads((RESULTS_DIR / "val_dev_audit2_results.json").read_text(encoding="utf-8"))
    opp = v02.build_hg19_bilateral_opp_tables()
    data = load_pcawg_official_dev_and_val()
    sig_to_id = {s: i for i, s in enumerate(data["sig_names"])}

    # --- PARITY ASSERTION against committed val_dev_audit2_results.json ---
    print("[Parity] Asserting fast tensor 5-fold CV == run_val_dev_audit2.py on VAL_DEV...", flush=True)
    for ak in ("SBS17b T>G__p23", "SBS13 C>G__p23", "SBS1 T>G__p23" if False else "SBS40 C>A__p23"):
        left, arm_tag = ak.split("__")
        sname, mcls = left.split(" ")
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_16 = opp[f"{arm_tag}_full"][s0:s1].astype(np.float64)
        cd_full = data["cp23"] if arm_tag == "p23" else data["cm32"]
        m_val = (data["split_arr"] == 1) & (data["sig_arr"] == si) & (data["mut_arr"] == mid)
        _, C_val = build_donor_tensors(data["don_arr"][m_val], data["tri_arr"][m_val] - s0, cd_full[m_val], 16)
        eta_fr = np.asarray(frozen["pcawg_prereg_h1a_eta_odd"][ak]["eta_odd_m3"], dtype=np.float64)
        cv_fast = run_5fold_m2_m3_tx_cv_from_tensors(opp_16, C_val, eta_fr)
        cv_ref = val_off["pcawg"]["H1a_class_arms"]["arms"][ak]
        assert abs(cv_fast["dLL_M3_vs_M2"] - cv_ref["dLL_M3_vs_M2"]) < 1e-6, f"Parity M2 fail on {ak}"
        assert abs(cv_fast["dLL_frozen_tx_M3_vs_M2"] - cv_ref["dLL_frozen_tx_M3_vs_M2"]) < 1e-6, f"Parity tx fail on {ak}"
    print("[Parity] Passed exact (< 1e-6) parity!", flush=True)

    rng = np.random.default_rng(2026120801)

    # --- 1. H1a & H1c Subsampling Power Certificates (Pooled DEV + VAL_DEV) ---
    def _power_curve_cv(opp_S: np.ndarray, C_d: np.ndarray, eta_fr: np.ndarray, req_eligible_n: int = 1500, is_h1c: bool = False) -> Dict:
        K_tot = C_d.shape[0]
        grid = [k for k in (5, 7, 10, 15, 20, 25, 35, 50, 75, 100, 120, 200, 350, 500) if k < K_tot] + [K_tot]
        rows = []
        k80, n80 = None, None
        consec_hi = 0
        for k in grid:
            if k > 120 and k < K_tot and k80 is not None:
                continue
            if k < K_tot and consec_hi >= 2:
                continue
            n_reps = 1 if k == K_tot else 30
            passes, ns, keffs = 0, [], []
            for _ in range(n_reps):
                idx = np.arange(K_tot) if k == K_tot else rng.choice(K_tot, size=k, replace=False)
                cv = run_5fold_m2_m3_tx_cv_from_tensors(opp_S, C_d[idx], eta_fr)
                ok = cv["pass"] and ((not is_h1c) or (cv["K_eff"] >= 2.0 and cv["n_mut"] >= req_eligible_n))
                if ok:
                    passes += 1
                ns.append(cv["n_mut"])
                keffs.append(cv["K_eff"])
            pr = passes / n_reps
            if k < K_tot:
                consec_hi = consec_hi + 1 if pr >= 0.95 else 0
            med_n = int(round(float(np.median(ns))))
            rows.append({
                "K": int(k), "n_reps": n_reps, "pass_rate": round(pr, 4),
                "median_n_mut": med_n, "median_K_eff": round(float(np.median(keffs)), 2),
            })
            if k80 is None and pr >= 0.80:
                k80, n80 = int(k), med_n
        return {"K_avail": int(K_tot), "N_avail": int(C_d.sum()), "K_80pct": k80, "median_N_80pct": n80, "grid": rows}

    print("[Power] Computing H1a (7 arms)...", flush=True)
    h1a_pwr = {}
    for ak, info_eta in frozen["pcawg_prereg_h1a_eta_odd"].items():
        left, arm_tag = ak.split("__")
        sname, mcls = left.split(" ")
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_16 = opp[f"{arm_tag}_full"][s0:s1].astype(np.float64)
        cd_full = data["cp23"] if arm_tag == "p23" else data["cm32"]
        sub = (data["sig_arr"] == si) & (data["mut_arr"] == mid)
        _, C_d = build_donor_tensors(data["don_arr"][sub], data["tri_arr"][sub] - s0, cd_full[sub], 16)
        eta_fr = np.asarray(info_eta["eta_odd_m3"], dtype=np.float64)
        h1a_pwr[ak] = _power_curve_cv(opp_16, C_d, eta_fr, is_h1c=False)
        print(f"  H1a {ak:20s}: K_80={h1a_pwr[ak]['K_80pct']} (N~{h1a_pwr[ak]['median_N_80pct']})", flush=True)

    print("[Power] Computing H1c (5 arms)...", flush=True)
    h1c_pwr = {}
    for ak, info_c in frozen["pcawg_prereg_h1c_eta_odd"].items():
        head, arm_tag, p_lbl = ak.split("__")
        sname, tri_mut = head.split("_")
        tri3, alt_b = tri_mut.split(">")
        mcls = f"{tri3[1]}>{alt_b}"
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        t_idx = v03b.tri_idx_from_str(tri3)
        cd_full = data["cp23"] if arm_tag == "p23" else data["cm32"]
        sub = (data["sig_arr"] == si) & (data["mut_arr"] == mid) & (data["tri_arr"] == t_idx)
        if p_lbl == "p95":
            sub = sub & data["hi95_arr"]
        _, C_d = build_donor_tensors(data["don_arr"][sub], np.zeros(int(sub.sum()), dtype=np.int64), cd_full[sub], 1)
        eta_fr = np.asarray(info_c["eta_odd_m3"], dtype=np.float64)
        h1c_pwr[ak] = _power_curve_cv(opp[f"{arm_tag}_full"][t_idx: t_idx + 1].astype(np.float64), C_d, eta_fr, req_eligible_n=1500, is_h1c=True)
        print(f"  H1c {ak:25s}: K_80={h1c_pwr[ak]['K_80pct']} (N~{h1c_pwr[ak]['median_N_80pct']})", flush=True)

    # --- 2. H2 Subsampling Power Certificates (Pooled DEV + VAL_DEV, precomputing gamma_te once) ---
    print("[Power] Computing H2 (4 pairs)...", flush=True)
    h2_pwr = {}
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

        mA = (data["sig_arr"] == iA) & (data["mut_arr"] == mid)
        mB = (data["sig_arr"] == iB) & (data["mut_arr"] == mid)
        dA, cA = np.unique(data["don_arr"][mA], return_counts=True)
        dB, cB = np.unique(data["don_arr"][mB], return_counts=True)
        elA = [(int(d), int(c)) for d, c in zip(dA, cA) if c >= 200]
        elB = [(int(d), int(c)) for d, c in zip(dB, cB) if c >= 200]

        def _scores_for(el_list, mask):
            g_arr, c_arr = [], []
            for d_te, cnt in el_list:
                md = (data["don_arr"] == d_te) & mask
                tep = np.zeros((16, 4, 4), dtype=np.float64); np.add.at(tep.reshape(16, 16), (data["tri_arr"][md] - s0, data["cp23"][md]), 1.0)
                tem = np.zeros((16, 4, 4), dtype=np.float64); np.add.at(tem.reshape(16, 16), (data["tri_arr"][md] - s0, data["cm32"][md]), 1.0)
                up, ip, _ = v03b.donor_m2_cond_score(opp_p, tep)
                um, im, _ = v03b.donor_m2_cond_score(opp_m, tem)
                g_arr.append(float(dp_fr @ up + dm_fr @ um) / max(float(dp_fr @ ip @ dp_fr + dm_fr @ im @ dm_fr), 1e-12))
                c_arr.append(cnt)
            return np.asarray(g_arr, dtype=np.float64), np.asarray(c_arr, dtype=np.int64)

        gA, cntA = _scores_for(elA, mA)
        gB, cntB = _scores_for(elB, mB)
        n_min_av = min(len(gA), len(gB))
        grid = [n for n in (6, 8, 10, 12, 15, 20, 25, 30, 40, 60) if n < n_min_av] + [n_min_av]
        rows = []
        n80, b80A, b80B = None, None, None
        for n_d in grid:
            n_reps = 1 if n_d == n_min_av else 200
            passes, bA_list, bB_list = 0, [], []
            for r_i in range(n_reps):
                i_a = np.arange(len(gA)) if n_d == len(gA) else rng.choice(len(gA), size=n_d, replace=False)
                i_b = np.arange(len(gB)) if n_d == len(gB) else rng.choice(len(gB), size=n_d, replace=False)
                y_sub = [1] * n_d + [0] * n_d
                s_sub = list(gA[i_a]) + list(gB[i_b])
                pt, lo, _ = v03b.stratified_donor_bootstrap_auc(y_sub, s_sub, n_boot=500, seed=71000 + r_i)
                if pt >= 0.80 and lo > 0.70:
                    passes += 1
                bA_list.append(int(cntA[i_a].sum()))
                bB_list.append(int(cntB[i_b].sum()))
            pr = passes / n_reps
            rows.append({
                "n_per_class": int(n_d), "n_reps": n_reps, "pass_rate": round(pr, 4),
                "median_snvs_A": int(round(float(np.median(bA_list)))),
                "median_snvs_B": int(round(float(np.median(bB_list)))),
            })
            if n80 is None and pr >= 0.80:
                n80 = int(n_d)
                b80A, b80B = rows[-1]["median_snvs_A"], rows[-1]["median_snvs_B"]
        h2_pwr[pk] = {"nA_avail": len(gA), "nB_avail": len(gB), "n_per_class_80pct": n80, "median_snvs_A_80": b80A, "median_snvs_B_80": b80B, "grid": rows}
        print(f"  H2 {pk:22s}: n_80={n80}/class (N_A~{b80A}, N_B~{b80B})", flush=True)

    # --- 3. H1b Power (Base vs Fable Optional Rule) + Calibrated Mixture FPR ---
    print("[Power] Computing H1b Base vs Fable Rule (Power & FPR)...", flush=True)
    h1b_pwr = {}
    for ak in ("SBS17b T>G__p23", "SBS13 C>G__p23", "SBS2 C>T__p23"):
        left, arm_tag = ak.split("__")
        sname, mcls = left.split(" ")
        si, mid = sig_to_id[sname], MUT_TO_ID[mcls]
        pid = 0 if mid < 3 else 1
        s0, s1 = pid * 16, (pid + 1) * 16
        opp_16 = opp[f"{arm_tag}_full"][s0:s1].astype(np.float64)
        cd_full = data["cp23"] if arm_tag == "p23" else data["cm32"]
        h1b_info = frozen["pcawg_prereg_h1b_u_ref"][ak]
        u_ref = np.asarray(h1b_info["u_ref_theta_p70_unit"], dtype=np.float64)
        eta_fr95 = np.asarray(h1b_info["eta_odd_m3_p95"], dtype=np.float64)

        base_m = (data["sig_arr"] == si) & (data["mut_arr"] == mid)
        sub95 = base_m & data["hi95_arr"]
        d95_ids, C95_d = build_donor_tensors(data["don_arr"][sub95], data["tri_arr"][sub95] - s0, cd_full[sub95], 16)
        m70_in = base_m & np.isin(data["don_arr"], d95_ids)
        # Align donor rows of C70_d to d95_ids
        d_to_r = {int(d): i for i, d in enumerate(d95_ids)}
        C70_d = np.zeros_like(C95_d)
        r70 = np.array([d_to_r[int(d)] for d in data["don_arr"][m70_in]], dtype=np.int32)
        np.add.at(C70_d.reshape(len(d95_ids), 16, 16), (r70, data["tri_arr"][m70_in] - s0, cd_full[m70_in]), 1.0)

        M_av = len(d95_ids)
        cnt70_d = C70_d.sum(axis=(1, 2, 3))
        cnt95_d = C95_d.sum(axis=(1, 2, 3))
        tot70 = int(cnt70_d.sum())
        tot95 = int(cnt95_d.sum())
        share95 = float(tot95 / max(tot70, 1))

        # Pooled contamination rates in bins + target norm95
        m_low_in = m70_in & (~data["hi95_arr"])
        c95_emp = float(np.mean(1.0 - data["prob_arr"][sub95]))
        c70_95_emp = float(np.mean(1.0 - data["prob_arr"][m_low_in])) if m_low_in.any() else 0.12
        th95_pool, _ = v02._fast_theta_odd_cond(opp_16, C95_d.sum(axis=0))
        norm95_pool = float(np.linalg.norm(th95_pool))
        mix_cal = calibrate_mixture_expected_r(opp_16, share95, c95_emp, c70_95_emp, norm95_pool)
        mix_exp_r = mix_cal["max_exp_R_proj"]

        # Subsample M donors (without replacement <= M_av, plus with-replacement bootstrap-extrapolation at 15/20 for APOBEC)
        m_grid_wor = [m for m in (4, 7, 10, 15, 20) if m < M_av] + [M_av]
        m_grid_wr = [m for m in (15, 20) if m > M_av]
        power_rows = []
        for mode, m_list in (("without_replacement", m_grid_wor), ("with_replacement_extrap", m_grid_wr)):
            for m_sub in m_list:
                n_reps = 1 if (mode == "without_replacement" and m_sub == M_av) else 30
                b_pass, f_pass, keffs, n95s = 0, 0, [], []
                for r_i in range(n_reps):
                    if mode == "without_replacement":
                        idx = np.arange(M_av) if m_sub == M_av else rng.choice(M_av, size=m_sub, replace=False)
                    else:
                        idx = rng.choice(M_av, size=m_sub, replace=True)
                    c95_s, c70_s = C95_d[idx], C70_d[idx]
                    b_ok, f_ok, _, cv_tx = _eval_h1b_base_and_fable(
                        opp_16, c70_s, c95_s, u_ref, eta_fr95, mix_exp_r,
                        tx_seed=81000 + r_i, boot_seed=82000 + r_i, n_boot=200,
                    )
                    if b_ok:
                        b_pass += 1
                    if f_ok:
                        f_pass += 1
                    keffs.append(cv_tx["K_eff"])
                    n95s.append(int(c95_s.sum()))
                row_p = {
                    "M": int(m_sub), "sampling": mode, "n_reps": n_reps,
                    "median_n95": int(round(float(np.median(n95s)))),
                    "median_K_eff_p95": round(float(np.median(keffs)), 2),
                    "base_power": round(b_pass / n_reps, 4),
                    "fable_power": round(f_pass / n_reps, 4),
                }
                power_rows.append(row_p)
                print(f"    [H1b pwr {ak}] M={m_sub:2d} ({mode}): base={row_p['base_power']:.3f} fable={row_p['fable_power']:.3f}", flush=True)

        # Calibrated mixture FPR across equal vs concentrated donor weights (worst-case family)
        worst_fam = max(
            ("mix_add_rceven_vs_flat", "mix_opposite_additive"),
            key=lambda fn: mix_cal["families"][fn]["exp_R_proj"],
        )
        p95_m = mix_cal["families"][worst_fam]["p95"]
        plo_m = mix_cal["families"][worst_fam]["plo"]
        u_m = mix_cal["families"][worst_fam]["u_ref"]
        fpr_rows = []
        w_emp_sorted = np.sort(cnt70_d)[::-1]
        fpr_m_grid = (7, 15, 28) if ak == "SBS17b T>G__p23" else (4, 7, 10, 15)
        for m_fpr in fpr_m_grid:
            mean_d70 = max(500, int(round(tot70 / M_av)))
            res_eq = eval_fpr_under_weights(
                rng, opp_16, p95_m, plo_m, u_m,
                np.ones(m_fpr, dtype=np.float64), m_fpr * mean_d70, share95, eta_fr95, mix_exp_r, n_reps=32,
            )
            res_eq["weight_regime"] = "equal_donors"
            fpr_rows.append(res_eq)
            print(f"    [H1b FPR {ak}] M={m_fpr:2d} equal: base={res_eq['base_passes']} fable={res_eq['fable_passes']}", flush=True)
            if ak != "SBS17b T>G__p23":
                if m_fpr <= len(w_emp_sorted):
                    w_conc = w_emp_sorted[:m_fpr].copy()
                else:
                    w_conc = np.concatenate([w_emp_sorted, np.full(m_fpr - len(w_emp_sorted), max(100.0, w_emp_sorted[-1]))])
                res_co = eval_fpr_under_weights(
                    rng, opp_16, p95_m, plo_m, u_m,
                    w_conc, int(w_conc.sum()), share95, eta_fr95, mix_exp_r, n_reps=32,
                )
                res_co["weight_regime"] = "empirical_concentrated_donors"
                fpr_rows.append(res_co)
                print(f"    [H1b FPR {ak}] M={m_fpr:2d} conc : base={res_co['base_passes']} fable={res_co['fable_passes']}", flush=True)

        h1b_pwr[ak] = {
            "M_avail_pooled": M_av, "share95_pooled": round(share95, 4),
            "c95_emp": round(c95_emp, 4), "c70_95_emp": round(c70_95_emp, 4),
            "norm95_pooled": round(norm95_pool, 4),
            "mix_calibrated_expected_R": mix_exp_r,
            "worst_mixture_family": worst_fam,
            "genuine_power_curve": power_rows,
            "mixture_fpr_table": fpr_rows,
        }
        print(f"  H1b {ak:18s}: M_av={M_av}, share95={share95:.3f}, mix_exp_R={mix_exp_r:.4f}", flush=True)

    payload = {
        "track": "11_weft_polbar (T11-S22 power certificates & Fable optional rule analysis)",
        "elapsed_sec": round(time.time() - t0, 1),
        "vault_final_io": "ZERO (official PCAWG DEV + VAL_DEV only)",
        "H1a_power": h1a_pwr,
        "H1c_power": h1c_pwr,
        "H2_power": h2_pwr,
        "H1b_power_and_fable_option": h1b_pwr,
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"[DONE] Saved -> {OUT_JSON} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

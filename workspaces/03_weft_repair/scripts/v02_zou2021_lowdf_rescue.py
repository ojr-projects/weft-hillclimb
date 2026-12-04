#!/usr/bin/env python3
"""v02_zou2021_lowdf_rescue.py — Zero-Peeking Small-N Repair-KO Rescue Benchmark
on Zou et al. (Nature Cancer 2021) Isogenic Human iPSC Repair Knockouts
(OGG1, MLH1, MSH2, MSH6, PMS2, EXO1, UNG, plus ATP2B4 non-repair negative control).

ZERO-PEEKING DESIGN & STRICT TWO-VAULT GUARD:
  - Discovers & freezes 1-df interaction templates strictly from PCAWG discovery (DEV ONLY):
    discovery/SBS18.tsv.gz, discovery/MMR_MSI_C.tsv.gz, discovery/MMR_MSI_T.tsv.gz.
  - First-line vault guard rejects any path containing validation / nonpcawg / chr18 / chr20.
  - Evaluates Zou 2021 KOs with 3:1 local +-500bp repeat-masked exact-trinucleotide + 50-bp GC-matched
    controls (plus real-genome unpaired ctrl-vs-ctrl null calibration).
  - Benchmarks 9-df whole-window scan vs 1-3 df B-DNA biophysical / V4 subspaces vs 1-df frozen PCAWG DEV
    transfer templates on small-N (N ~ 1k-6k) KO clones!

Outputs: workspaces/03_weft_repair/results/v02_zou2021_lowdf_rescue.json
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
from scipy.stats import chi2

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import weft_phys as wp

PCAWG_DISC = Path("/home/oliver/code/WEFT/data/pcawg/cohorts/discovery")
HG19_FA_GZ = Path("/home/oliver/code/WEFT/data/pcawg/hg19.fa.gz")
ZOU_SUBS = Path("/home/oliver/code/weft-hillclimb/scratch/03_weft_repair/zou2021/ymn3ykkmyx-3/MutationData/denovo_subs_43genes.txt")
OUT_JSON = SCRIPT_DIR.parent / "results" / "v02_zou2021_lowdf_rescue.json"

EXPECTED_ZOU_SHA = "6531b537b8043baf037b7f3f6877858a583544838b667b566cbd788f51619039"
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
OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}
OFFSETS_30 = list(range(-15, 0)) + list(range(1, 16))
OFF_IDX_30 = {o: i for i, o in enumerate(OFFSETS_30)}
PAIRS_PM10 = [(a, b) for ia, a in enumerate(OFFSETS_20) for b in OFFSETS_20[ia + 1 :] if not (a == -1 and b == 1)]

LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
COMP_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
COMP_BASE = {"A": "T", "C": "G", "G": "C", "T": "A"}

TARGET_KOS = ["OGG1", "MLH1", "MSH2", "MSH6", "PMS2", "EXO1", "UNG", "ATP2B4"]


def guard_path(p: Path) -> None:
    s = str(p).lower()
    for tok in FORBIDDEN_TOKENS:
        if tok in s:
            raise RuntimeError(f"VAULT GUARD VIOLATION: '{tok}' in {p}")


def discover_pcawg_dev_templates(cohort_name: str, top_k: int = 5) -> dict:
    """Scan a PCAWG discovery (DEV ONLY) cohort across all 189 pairs in +-10 (excl -1,+1)
    and freeze its FWER < 0.01 top-K 1-df templates."""
    gz_path = PCAWG_DISC / f"{cohort_name}.tsv.gz"
    guard_path(gz_path)
    seqs, grps = [], []
    with gzip.open(gz_path, "rt") as f:
        for line in f:
            seq, grp, _ = line.rstrip("\n").split("\t")
            seqs.append(seq.encode("ascii"))
            grps.append(1 if grp == "1" else 0)
    arr = LUT_UPPER[np.frombuffer(b"".join(seqs), dtype=np.uint8).reshape(len(seqs), 30)]
    grp = np.array(grps, dtype=np.int8)
    tri = arr[:, 14].astype(np.int32) * 4 + arr[:, 15].astype(np.int32)

    n_pairs = len(PAIRS_PM10)
    thr_001 = float(chi2.ppf(1.0 - 0.01 / n_pairs, df=9))
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()

    hits = []
    for o1, o2 in PAIRS_PM10:
        t0, t1 = wp.build_stratified_2sample_tables(arr, grp, tri, OFF_IDX_30[o1], OFF_IDX_30[o2])
        res = wp.score_and_fisher_2sample(t0, t1)
        if res["T9_score"] >= thr_001:
            th = res["theta_hat"]
            u = th / max(np.linalg.norm(th), 1e-12)
            r_rce = wp.project_subspace_test(res["U"], res["I"], subs["V4_rc_even_6df"])
            r_rco = wp.project_subspace_test(res["U"], res["I"], subs["V4_rc_odd_3df"])
            r_diag = wp.project_subspace_test(res["U"], res["I"], subs["V4_diag_3df"])
            r_phys = wp.project_subspace_test(res["U"], res["I"], phys["phys_dG_Roll_Twist_3df"])
            hits.append({
                "pair": [o1, o2],
                "T9_dev": round(res["T9_score"], 2),
                "p_bonf_dev": float(f"{min(1.0, res['p_T9'] * n_pairs):.3e}"),
                "rc_even_share": round(r_rce["T"] / res["T9_score"], 3),
                "rc_odd_share": round(r_rco["T"] / res["T9_score"], 3),
                "diag_share": round(r_diag["T"] / res["T9_score"], 3),
                "dG_Roll_Twist_3df_share": round(r_phys["T"] / res["T9_score"], 3),
                "unit_theta_v4": u.tolist(),
            })
    hits.sort(key=lambda x: x["T9_dev"], reverse=True)
    print(f"[PCAWG DEV {cohort_name}] fg={int(grp.sum()):,} | {len(hits)} FWER<0.01 pairs | top3={[(h['pair'], h['T9_dev'], h['dG_Roll_Twist_3df_share']) for h in hits[:3]]}", flush=True)
    return {
        "cohort": cohort_name,
        "n_fg": int(grp.sum()),
        "n_bg": int((grp == 0).sum()),
        "n_fwer_001": len(hits),
        "frozen_templates": hits[:top_k],
    }


def extract_zou_with_matched_controls() -> Dict[Tuple[str, str], dict]:
    """Stream Zou 2021 denovo_subs_43genes.txt & hg19.fa.gz to extract +-10 bp windows
    + 3:1 local +-500bp repeat-masked exact-tri + 50-bp GC-matched controls per (KO_gene, pyr_base)."""
    t0 = time.time()
    # Collect unique (chrom, pos0, pyr_base) per (ko_gene, pyr_base), preserving C>A flag and subclone Sample!
    verify_sha256(ZOU_SUBS, EXPECTED_ZOU_SHA)
    loci: Dict[Tuple[str, str], Dict[str, List[Tuple[int, str, bool, str]]]] = {
        (ko, pyr): defaultdict(list) for ko in TARGET_KOS for pyr in ("C", "T")
    }
    seen: Dict[Tuple[str, str], set] = {(ko, pyr): set() for ko in TARGET_KOS for pyr in ("C", "T")}

    with open(ZOU_SUBS, "r", encoding="ascii") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        col = {n: i for i, n in enumerate(hdr)}
        i_ko, i_chr, i_pos, i_ref, i_alt, i_samp = col["Ko_gene"], col["Chrom"], col["Pos"], col["Ref"], col["Alt"], col["Sample"]
        for line in f:
            ps = line.rstrip("\n").split("\t")
            ko = ps[i_ko]
            if ko not in TARGET_KOS:
                continue
            ch_raw = ps[i_chr]
            ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
            if ch not in VALID_CHROMS:
                continue
            ref, alt = ps[i_ref].upper(), ps[i_alt].upper()
            if len(ref) != 1 or len(alt) != 1 or ref == alt or ref not in "ACGT" or alt not in "ACGT":
                continue
            pyr = "C" if ref in ("C", "G") else "T"
            is_ca = (ref == "C" and alt == "A") or (ref == "G" and alt == "T")
            pos0 = int(ps[i_pos]) - 1
            key = (ch, pos0)
            if key in seen[(ko, pyr)]:
                continue
            seen[(ko, pyr)].add(key)
            loci[(ko, pyr)][ch].append((pos0, ref, is_ca, ps[i_samp]))

    rng = np.random.default_rng(2026120488)
    HALF_WIN = 500
    MIN_SEP = 32
    GC_HALF = 25
    N_CTRL = 3
    offs_rel = np.array(OFFSETS_20, dtype=np.int64)
    cand_offsets = np.concatenate([np.arange(-HALF_WIN, -MIN_SEP + 1), np.arange(MIN_SEP, HALF_WIN + 1)])

    fg_store: Dict[Tuple[str, str], List[np.ndarray]] = {(ko, pyr): [] for ko in TARGET_KOS for pyr in ("C", "T")}
    bg_store: Dict[Tuple[str, str], List[np.ndarray]] = {(ko, pyr): [] for ko in TARGET_KOS for pyr in ("C", "T")}
    ca_store: Dict[Tuple[str, str], List[np.ndarray]] = {(ko, pyr): [] for ko in TARGET_KOS for pyr in ("C", "T")}
    samp_store: Dict[Tuple[str, str], List[List[str]]] = {(ko, pyr): [] for ko in TARGET_KOS for pyr in ("C", "T")}
    n_ref_ok = 0
    n_ref_tot = 0

    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur_ch = None
    chunks: List[bytes] = []

    def process_ch(ch_name: str, seq_bytes: bytes) -> None:
        nonlocal n_ref_ok, n_ref_tot
        if ch_name not in VALID_CHROMS:
            return
        arr = LUT_UPPER[np.frombuffer(seq_bytes, dtype=np.uint8)]
        L = len(arr)
        ok = (arr < 4).astype(np.int32)
        cs_ok = np.empty(L + 1, dtype=np.int32); cs_ok[0] = 0; np.cumsum(ok, out=cs_ok[1:])
        valid51 = np.zeros(L, dtype=bool)
        valid51[GC_HALF : L - GC_HALF] = (cs_ok[2 * GC_HALF + 1 :] - cs_ok[: -(2 * GC_HALF + 1)]) == (2 * GC_HALF + 1)

        is_gc = ((arr == 1) | (arr == 2)).astype(np.int32)
        cs_gc = np.empty(L + 1, dtype=np.int32); cs_gc[0] = 0; np.cumsum(is_gc, out=cs_gc[1:])
        gc51 = np.zeros(L, dtype=np.int16)
        gc51[GC_HALF : L - GC_HALF] = (cs_gc[2 * GC_HALF + 1 :] - cs_gc[: -(2 * GC_HALF + 1)]).astype(np.int16)

        for ko in TARGET_KOS:
            for pyr in ("C", "T"):
                pts = loci[(ko, pyr)].get(ch_name)
                if not pts:
                    continue
                pyr_b = 1 if pyr == "C" else 3
                rc_b = 3 - pyr_b
                ch_fg, ch_bg, ch_ca, ch_samp = [], [], [], []
                for pos0, ref, is_ca, samp in pts:
                    if pos0 < HALF_WIN + GC_HALF or pos0 >= L - HALF_WIN - GC_HALF:
                        continue
                    if not valid51[pos0]:
                        continue
                    b0 = int(arr[pos0])
                    n_ref_tot += 1
                    if "ACGT"[b0] == ref:
                        n_ref_ok += 1
                    else:
                        continue
                    if b0 == pyr_b:
                        need_rc = False
                        l_b, r_b = int(arr[pos0 - 1]), int(arr[pos0 + 1])
                    elif b0 == rc_b:
                        need_rc = True
                        l_b, r_b = int(3 - arr[pos0 + 1]), int(3 - arr[pos0 - 1])
                    else:
                        continue
                    gc_target = int(gc51[pos0])
                    cpos = pos0 + cand_offsets
                    cmask = valid51[cpos] & (np.abs(gc51[cpos] - gc_target) <= 1)
                    cpos = cpos[cmask]
                    if len(cpos) < N_CTRL:
                        continue
                    cb0 = arr[cpos]
                    m_fwd = (cb0 == pyr_b) & (arr[cpos - 1] == l_b) & (arr[cpos + 1] == r_b)
                    m_rc = (cb0 == rc_b) & (arr[cpos + 1] == (3 - l_b)) & (arr[cpos - 1] == (3 - r_b))
                    gf = cpos[m_fwd]
                    gr = cpos[m_rc]
                    ng = len(gf) + len(gr)
                    if ng < N_CTRL:
                        continue
                    pick = rng.choice(ng, size=N_CTRL, replace=False)
                    w_fg = arr[pos0 + offs_rel]
                    if need_rc:
                        w_fg = COMP_LUT[w_fg[::-1]]
                    ch_fg.append(w_fg)
                    ch_ca.append(is_ca)
                    ch_samp.append(samp)
                    for idx_p in pick:
                        if idx_p < len(gf):
                            cp = gf[idx_p]
                            w_bg = arr[cp + offs_rel]
                        else:
                            cp = gr[idx_p - len(gf)]
                            w_bg = COMP_LUT[arr[cp + offs_rel][::-1]]
                        ch_bg.append(w_bg)
                if ch_fg:
                    fg_store[(ko, pyr)].append(np.vstack(ch_fg))
                    bg_store[(ko, pyr)].append(np.vstack(ch_bg))
                    ca_store[(ko, pyr)].append(np.array(ch_ca, dtype=bool))
                    samp_store[(ko, pyr)].append(ch_samp)

    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur_ch is not None:
                process_ch(cur_ch, b"".join(chunks))
            cur_ch = raw_line[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur_ch in VALID_CHROMS:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur_ch is not None:
        process_ch(cur_ch, b"".join(chunks))
    proc.wait()

    assert n_ref_ok == n_ref_tot and n_ref_tot > 10_000, f"Zou hg19 ref mismatch: {n_ref_ok}/{n_ref_tot}"
    print(f"[Zou hg19] Matched {n_ref_ok:,}/{n_ref_tot:,} (100.0%) repeat-masked SNVs with 3:1 50-bp GC+tri controls ({time.time()-t0:.1f}s)", flush=True)

    out = {}
    for k in fg_store:
        if fg_store[k]:
            fg_a = np.vstack(fg_store[k])
            bg_a = np.vstack(bg_store[k])
            ca_a = np.concatenate(ca_store[k])
            s_a = np.array([s for sub in samp_store[k] for s in sub], dtype=object)
            out[k] = {"fg": fg_a, "bg": bg_a, "is_ca": ca_a, "sample": s_a}
    return out, {"n_ref_ok": n_ref_ok, "n_ref_tot": n_ref_tot}


def _perm_1df_within_tri(arr: np.ndarray, grp: np.ndarray, tri: np.ndarray, i1: int, i2: int, u_dev: np.ndarray, z_obs: float, n_perm: int = 500) -> dict:
    """Exact within-trinucleotide label permutation calibration for small-N 1-df frozen template Z."""
    cell = arr[:, i1].astype(np.int64) * 4 + arr[:, i2].astype(np.int64)
    strata_cells, strata_n1, strata_ctot = [], [], []
    for s in range(16):
        idx = np.flatnonzero(tri == s)
        if len(idx) == 0:
            continue
        n1_s = int(grp[idx].sum())
        if n1_s == 0 or n1_s == len(idx):
            continue
        cs = cell[idx]
        strata_cells.append(cs)
        strata_n1.append(n1_s)
        strata_ctot.append(np.bincount(cs, minlength=16))
    rng = np.random.default_rng(2026120491)
    z_p = np.empty(n_perm, dtype=np.float64)
    for b in range(n_perm):
        t0_p, t1_p = [], []
        for cs, n1_s, c_tot in zip(strata_cells, strata_n1, strata_ctot):
            c1 = rng.multivariate_hypergeometric(c_tot, n1_s)
            t1_p.append(c1.reshape(4, 4))
            t0_p.append((c_tot - c1).reshape(4, 4))
        rb = wp.score_and_fisher_2sample(t0_p, t1_p)
        z_p[b] = wp.project_subspace_test(rb["U"], rb["I"], u_dev[:, None])["Z"]
    p_emp = float((1 + np.sum(z_p >= z_obs)) / (n_perm + 1))
    return {
        "n_perm": n_perm,
        "p_perm_1s": float(f"{p_emp:.3e}"),
        "perm_null_sd_Z": round(float(np.std(z_p, ddof=1)), 3),
    }


def eval_ko_against_templates(ko_name: str, pyr: str, dataset: dict, dev_info: dict) -> dict:
    """Evaluate a Zou 2021 KO (fg vs 3:1 matched bg) against frozen PCAWG DEV templates
    AND zero-peeking 3-df B-DNA biophysical / V_4 projectors."""
    fg = dataset["fg"]
    bg = dataset["bg"]
    arr = np.vstack([fg, bg])
    grp = np.concatenate([np.ones(len(fg), dtype=np.int8), np.zeros(len(bg), dtype=np.int8)])
    tri = arr[:, 9].astype(np.int32) * 4 + arr[:, 10].astype(np.int32)

    n_pairs = len(PAIRS_PM10)
    thr_9_189 = float(chi2.ppf(1.0 - 0.05 / n_pairs, df=9))
    thr_3_189 = float(chi2.ppf(1.0 - 0.05 / n_pairs, df=3))
    thr_1_189 = float(chi2.ppf(1.0 - 0.05 / n_pairs, df=1))
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()

    # 1. Evaluate every frozen PCAWG DEV template on this KO
    template_results = []
    for tmpl in dev_info["frozen_templates"]:
        o1, o2 = tmpl["pair"]
        u_dev = np.array(tmpl["unit_theta_v4"], dtype=np.float64)
        t0, t1 = wp.build_stratified_2sample_tables(arr, grp, tri, OFF_IDX_20[o1], OFF_IDX_20[o2])
        res = wp.score_and_fisher_2sample(t0, t1)
        p1_dev = wp.project_subspace_test(res["U"], res["I"], u_dev[:, None])
        p3_phys = wp.project_subspace_test(res["U"], res["I"], phys["phys_dG_Roll_Twist_3df"])
        p1_dg = wp.project_subspace_test(res["U"], res["I"], phys["phys_SantaLucia_dG_1df"])
        p3_diag = wp.project_subspace_test(res["U"], res["I"], subs["V4_diag_3df"])
        p1_id = wp.project_subspace_test(res["U"], res["I"], subs["V4_id_1df"])
        th = res["theta_hat"]
        cos_v = float(np.dot(th, u_dev) / max(np.linalg.norm(th), 1e-12))

        tr_rec = {
            "pair": [o1, o2],
            "T9_pcawg_dev": tmpl["T9_dev"],
            "T9_ko": round(res["T9_score"], 2),
            "df_eff_ko": int(res["df_eff"]),
            "p_9df_ko": float(f"{res['p_T9']:.3e}"),
            "passes_9df_189fwer": bool(res["df_eff"] > 0 and res["p_T9"] < 0.05 / n_pairs),
            "Z_1df_frozen_dev": round(p1_dev["Z"], 3),
            "p_1df_1sided_pos": float(f"{p1_dev['p_one_sided_pos']:.3e}"),
            "p_1df_2sided": float(f"{p1_dev['p']:.3e}"),
            "gamma_1df": round(p1_dev["gamma"], 4),
            "se_1df": round(p1_dev["se"], 4),
            "cos_ko_vs_dev": round(cos_v, 4),
            "T_3df_dG_Roll_Twist": round(p3_phys["T"], 2),
            "p_3df_dG_Roll_Twist": float(f"{p3_phys['p']:.3e}"),
            "passes_3df_phys_189fwer": bool(p3_phys["df"] > 0 and p3_phys["p"] < 0.05 / n_pairs),
            "Z_1df_SantaLucia_dG": round(p1_dg["Z"], 2),
            "T_3df_V4_diag": round(p3_diag["T"], 2),
            "Z_1df_V4_id": round(p1_id["Z"], 2),
            "rescued_by_1df_dev_at_p01": bool((res["p_T9"] >= 0.05 / n_pairs) and (p1_dev["p_one_sided_pos"] < 0.01)),
            "rescued_by_3df_phys_fwer": bool((res["p_T9"] >= 0.05 / n_pairs) and (p3_phys["p"] < 0.05 / n_pairs)),
        }
        if p1_dev["Z"] >= 2.0:
            tr_rec["exact_perm_calib"] = _perm_1df_within_tri(arr, grp, tri, OFF_IDX_20[o1], OFF_IDX_20[o2], u_dev, p1_dev["Z"], n_perm=500)
            if "sample" in dataset:
                samps = dataset["sample"]
                uniq_s = sorted(set(samps.tolist()))
                if len(uniq_s) >= 2:
                    sub_zs = []
                    loso_zs = []
                    for s_name in uniq_s:
                        idx_s = np.flatnonzero(samps == s_name)
                        if len(idx_s) >= 10:
                            bg_idx_s = np.concatenate([np.arange(3 * i, 3 * i + 3) for i in idx_s])
                            a_s = np.vstack([fg[idx_s], bg[bg_idx_s]])
                            g_s = np.concatenate([np.ones(len(idx_s), dtype=np.int8), np.zeros(len(bg_idx_s), dtype=np.int8)])
                            t_s = a_s[:, 9].astype(np.int32) * 4 + a_s[:, 10].astype(np.int32)
                            t0s, t1s = wp.build_stratified_2sample_tables(a_s, g_s, t_s, OFF_IDX_20[o1], OFF_IDX_20[o2])
                            rs = wp.score_and_fisher_2sample(t0s, t1s)
                            sub_zs.append(round(wp.project_subspace_test(rs["U"], rs["I"], u_dev[:, None])["Z"], 2))
                        idx_lo = np.flatnonzero(samps != s_name)
                        if len(idx_lo) >= 10:
                            bg_idx_lo = np.concatenate([np.arange(3 * i, 3 * i + 3) for i in idx_lo])
                            a_l = np.vstack([fg[idx_lo], bg[bg_idx_lo]])
                            g_l = np.concatenate([np.ones(len(idx_lo), dtype=np.int8), np.zeros(len(bg_idx_lo), dtype=np.int8)])
                            t_l = a_l[:, 9].astype(np.int32) * 4 + a_l[:, 10].astype(np.int32)
                            t0l, t1l = wp.build_stratified_2sample_tables(a_l, g_l, t_l, OFF_IDX_20[o1], OFF_IDX_20[o2])
                            rl = wp.score_and_fisher_2sample(t0l, t1l)
                            loso_zs.append(round(wp.project_subspace_test(rl["U"], rl["I"], u_dev[:, None])["Z"], 2))
                    tr_rec["subclone_consistency"] = {
                        "n_subclones": len(uniq_s),
                        "n_pos_subclones": int(sum(1 for z in sub_zs if z > 0)),
                        "per_subclone_Z": sub_zs,
                        "loso_min_Z": min(loso_zs) if loso_zs else float("nan"),
                    }
        template_results.append(tr_rec)

    # 2. Unpaired ctrl-vs-ctrl real-genome null calibration (interleaved across chromosomes: even vs odd loci!)
    n_fg = len(fg)
    bg_a = bg[0 : 3 * n_fg : 6]       # 1 ctrl per even-indexed locus (chromosome-balanced!)
    bg_b = bg[3 : 3 * n_fg : 6]       # 1 ctrl per odd-indexed locus (chromosome-balanced!)
    arr_n = np.vstack([bg_a, bg_b])
    grp_n = np.concatenate([np.ones(len(bg_a), dtype=np.int8), np.zeros(len(bg_b), dtype=np.int8)])
    tri_n = arr_n[:, 9].astype(np.int32) * 4 + arr_n[:, 10].astype(np.int32)
    t9_null = []
    n_fwer_005_null = 0
    for o1, o2 in PAIRS_PM10:
        t0, t1 = wp.build_stratified_2sample_tables(arr_n, grp_n, tri_n, OFF_IDX_20[o1], OFF_IDX_20[o2])
        rn = wp.score_and_fisher_2sample(t0, t1)
        t9_null.append(rn["T9_score"])
        if rn["df_eff"] > 0 and rn["p_T9"] < 0.05 / n_pairs:
            n_fwer_005_null += 1
    t9_null = np.array(t9_null)

    return {
        "ko_gene": ko_name,
        "pyr": pyr,
        "pcawg_dev_source": dev_info["cohort"],
        "n_fg_matched": n_fg,
        "n_bg_matched": len(bg),
        "asymptotic_9df_reliable_n300": bool(n_fg >= 300),
        "templates_eval": template_results,
        "unpaired_ctrl_null": {
            "note": "chromosome_interleaved_even_vs_odd_loci_thresholded_on_p_T9_and_df_eff_gt_0",
            "n_arm_null": int(len(bg_a)),
            "asymptotic_9df_reliable_n300": bool(len(bg_a) >= 300 and len(bg_b) >= 300),
            "lambda_9df": round(float(np.median(t9_null) / chi2.ppf(0.5, df=9)), 4),
            "max_T9": round(float(np.max(t9_null)), 2),
            "n_fwer_005": int(n_fwer_005_null),
        },
    }


def main() -> None:
    t0 = time.time()
    print("=== [1/3] Discovering & freezing PCAWG DEV templates (SBS18, MMR_MSI_C, MMR_MSI_T) ===", flush=True)
    dev_sbs18 = discover_pcawg_dev_templates("SBS18", top_k=5)
    dev_mmr_c = discover_pcawg_dev_templates("MMR_MSI_C", top_k=5)
    dev_mmr_t = discover_pcawg_dev_templates("MMR_MSI_T", top_k=5)
    dev_sbs5_c = discover_pcawg_dev_templates("SBS5_C", top_k=5)

    print("\n=== [2/3] Extracting Zou 2021 KO SNVs + 3:1 50-bp GC+tri matched hg19 controls ===", flush=True)
    zou_data, zou_ref_stats = extract_zou_with_matched_controls()
    for (ko, pyr), ds in sorted(zou_data.items()):
        print(f"  Zou {ko:7s} ({pyr}): n_fg={len(ds['fg']):5d}, n_bg={len(ds['bg']):5d}", flush=True)

    print("\n=== [3/3] Evaluating Small-N Low-df KO Rescue (Zero Peeking) ===", flush=True)
    eval_specs = [
        ("OGG1", "C", dev_sbs18),
        ("MSH6", "C", dev_mmr_c),
        ("MSH6", "T", dev_mmr_t),
        ("MLH1", "C", dev_mmr_c),
        ("MLH1", "T", dev_mmr_t),
        ("MSH2", "C", dev_mmr_c),
        ("MSH2", "T", dev_mmr_t),
        ("PMS2", "C", dev_mmr_c),
        ("PMS2", "T", dev_mmr_t),
        ("EXO1", "C", dev_mmr_c),
        ("EXO1", "T", dev_mmr_t),
        ("UNG", "C", dev_sbs5_c),
        # Negative control: ATP2B4 (non-repair KO!) tested against all 3 signatures!
        ("ATP2B4", "C", dev_sbs18),
        ("ATP2B4", "C", dev_mmr_c),
        ("ATP2B4", "T", dev_mmr_t),
    ]

    results = {}
    n_total_matched_pairs = 0
    n_9df_hit = 0
    n_1df_hit = 0
    n_rescued_1df = 0
    n_neg_ctrl_fp = 0
    n_neg_ctrl_tests = 0

    for ko, pyr, dev_info in eval_specs:
        if (ko, pyr) not in zou_data:
            continue
        key = f"{ko}_{pyr}_vs_{dev_info['cohort']}"
        ev = eval_ko_against_templates(ko, pyr, zou_data[(ko, pyr)], dev_info)
        results[key] = ev
        is_neg = (ko == "ATP2B4")
        print(f"\n  [{key}] n_fg={ev['n_fg_matched']} | null_lam={ev['unpaired_ctrl_null']['lambda_9df']}, null_fp005={ev['unpaired_ctrl_null']['n_fwer_005']}")
        for tr in ev["templates_eval"]:
            if not is_neg and ko != "UNG":
                n_total_matched_pairs += 1
                n_9df_hit += int(tr["passes_9df_189fwer"])
                n_1df_hit += int(tr["p_1df_1sided_pos"] < 0.01)
                n_rescued_1df += int(tr["rescued_by_1df_dev_at_p01"])
            elif is_neg:
                n_neg_ctrl_tests += 1
                n_neg_ctrl_fp += int(tr["p_1df_1sided_pos"] < 0.01)
            tag = "RESCUED!" if tr["rescued_by_1df_dev_at_p01"] else ("BOTH" if tr["passes_9df_189fwer"] and tr["p_1df_1sided_pos"] < 0.01 else ("1df_hit" if tr["p_1df_1sided_pos"] < 0.01 else ""))
            print(f"    pair={str(tuple(tr['pair'])):>8s} | T9_ko={tr['T9_ko']:6.2f} (9df={str(tr['passes_9df_189fwer']):5s}) | Z1_dev={tr['Z_1df_frozen_dev']:+6.2f} (p1s={tr['p_1df_1sided_pos']:.2e}, cos={tr['cos_ko_vs_dev']:+.2f}) | T3_phys={tr['T_3df_dG_Roll_Twist']:5.2f} | Z_id={tr['Z_1df_V4_id']:+5.2f} | {tag}")

    # Subtype verification for OGG1 & ATP2B4: C>A (8-oxoG SBS18!) vs C>T+C>G (non-SBS18 negative control)
    sbs18_subtype_check = {}
    for ko_sub in ("OGG1", "ATP2B4"):
        ds = zou_data[(ko_sub, "C")]
        m_ca = ds["is_ca"]
        for label, mask_f in (("CA_only", m_ca), ("nonCA_CT_CG", ~m_ca)):
            idx_f = np.flatnonzero(mask_f)
            bg_idx = np.concatenate([np.arange(3 * i, 3 * i + 3) for i in idx_f])
            sub_ds = {"fg": ds["fg"][idx_f], "bg": ds["bg"][bg_idx], "sample": ds["sample"][idx_f]}
            sbs18_subtype_check[f"{ko_sub}_{label}_vs_SBS18"] = eval_ko_against_templates(f"{ko_sub}_{label}", "C", sub_ds, dev_sbs18)

    # Direct 2-sample OGG1 vs ATP2B4 test on SBS18 (+2,+3) (T03-S14)
    u_sbs18_23 = np.array(dev_sbs18["frozen_templates"][0]["unit_theta_v4"], dtype=np.float64)
    o1_s18, o2_s18 = dev_sbs18["frozen_templates"][0]["pair"]
    direct_ogg1_vs_atp2b4 = {}
    for lbl_d, only_ca in (("all_C", False), ("CA_only", True)):
        fg_o = zou_data[("OGG1", "C")]["fg"][zou_data[("OGG1", "C")]["is_ca"]] if only_ca else zou_data[("OGG1", "C")]["fg"]
        fg_a = zou_data[("ATP2B4", "C")]["fg"][zou_data[("ATP2B4", "C")]["is_ca"]] if only_ca else zou_data[("ATP2B4", "C")]["fg"]
        arr_oa = np.vstack([fg_a, fg_o])
        grp_oa = np.concatenate([np.zeros(len(fg_a), dtype=np.int8), np.ones(len(fg_o), dtype=np.int8)])
        tri_oa = arr_oa[:, 9].astype(np.int32) * 4 + arr_oa[:, 10].astype(np.int32)
        t0_oa, t1_oa = wp.build_stratified_2sample_tables(arr_oa, grp_oa, tri_oa, OFF_IDX_20[o1_s18], OFF_IDX_20[o2_s18])
        r_oa = wp.score_and_fisher_2sample(t0_oa, t1_oa)
        p_oa = wp.project_subspace_test(r_oa["U"], r_oa["I"], u_sbs18_23[:, None])
        direct_ogg1_vs_atp2b4[lbl_d] = {
            "pair": [o1_s18, o2_s18],
            "n_atp2b4": int(len(fg_a)),
            "n_ogg1": int(len(fg_o)),
            "T9": round(r_oa["T9_score"], 2),
            "p_9df": float(f"{r_oa['p_T9']:.3e}"),
            "Z_1df_ogg1_minus_atp2b4": round(p_oa["Z"], 3),
            "p_1df_2sided": float(f"{p_oa['p']:.3e}"),
            "gamma_diff": round(p_oa["gamma"], 4),
            "se_diff": round(p_oa["se"], 4),
        }

    # Matched-alpha rescue table across all 35 biological KO x template pairs (T03-S13)
    bio_trs = [
        tr
        for k, ev in results.items()
        if not k.startswith("ATP2B4_") and not k.startswith("UNG_")
        for tr in ev["templates_eval"]
    ]
    n_bio = len(bio_trs)
    def _bh_count(pvals: List[float], q: float = 0.05) -> int:
        m = len(pvals)
        order = np.argsort(pvals)
        ps = np.array(pvals)[order]
        passed = np.where(ps <= q * (np.arange(1, m + 1) / m))[0]
        return int(passed[-1] + 1) if len(passed) > 0 else 0

    p9_bio = [tr["p_9df_ko"] for tr in bio_trs]
    p1_1s_bio = [tr["p_1df_1sided_pos"] for tr in bio_trs]
    p1_2s_bio = [tr["p_1df_2sided"] for tr in bio_trs]

    matched_alpha_rescue = {
        "n_bio_pairs": n_bio,
        "uncorrected_p_lt_001": {
            "hits_9df": int(sum(p < 0.01 for p in p9_bio)),
            "hits_1df_1sided": int(sum(p < 0.01 for p in p1_1s_bio)),
            "hits_1df_2sided": int(sum(p < 0.01 for p in p1_2s_bio)),
            "ratio_1sided_vs_9df": round(sum(p < 0.01 for p in p1_1s_bio) / max(sum(p < 0.01 for p in p9_bio), 1), 2),
            "ratio_2sided_vs_9df": round(sum(p < 0.01 for p in p1_2s_bio) / max(sum(p < 0.01 for p in p9_bio), 1), 2),
        },
        "bonf_35pairs_p_lt_005_over_35": {
            "hits_9df": int(sum(p < 0.05 / n_bio for p in p9_bio)),
            "hits_1df_1sided": int(sum(p < 0.05 / n_bio for p in p1_1s_bio)),
            "hits_1df_2sided": int(sum(p < 0.05 / n_bio for p in p1_2s_bio)),
            "ratio_1sided_vs_9df": round(sum(p < 0.05 / n_bio for p in p1_1s_bio) / max(sum(p < 0.05 / n_bio for p in p9_bio), 1), 2),
            "ratio_2sided_vs_9df": round(sum(p < 0.05 / n_bio for p in p1_2s_bio) / max(sum(p < 0.05 / n_bio for p in p9_bio), 1), 2),
        },
        "fwer_189pairs_p_lt_005_over_189": {
            "hits_9df": int(sum(p < 0.05 / 189.0 for p in p9_bio)),
            "hits_1df_1sided": int(sum(p < 0.05 / 189.0 for p in p1_1s_bio)),
            "hits_1df_2sided": int(sum(p < 0.05 / 189.0 for p in p1_2s_bio)),
            "ratio_1sided_vs_9df": round(sum(p < 0.05 / 189.0 for p in p1_1s_bio) / max(sum(p < 0.05 / 189.0 for p in p9_bio), 1), 2),
            "ratio_2sided_vs_9df": round(sum(p < 0.05 / 189.0 for p in p1_2s_bio) / max(sum(p < 0.05 / 189.0 for p in p9_bio), 1), 2),
        },
        "bh_fdr_005_over_35": {
            "hits_9df": _bh_count(p9_bio, 0.05),
            "hits_1df_1sided": _bh_count(p1_1s_bio, 0.05),
            "hits_1df_2sided": _bh_count(p1_2s_bio, 0.05),
            "ratio_1sided_vs_9df": round(_bh_count(p1_1s_bio, 0.05) / max(_bh_count(p9_bio, 0.05), 1), 2),
            "ratio_2sided_vs_9df": round(_bh_count(p1_2s_bio, 0.05) / max(_bh_count(p9_bio, 0.05), 1), 2),
        },
    }

    n_atp_mmr_fp = sum(
        int(tr["p_1df_1sided_pos"] < 0.01)
        for k_neg in ("ATP2B4_C_vs_MMR_MSI_C", "ATP2B4_T_vs_MMR_MSI_T")
        if k_neg in results
        for tr in results[k_neg]["templates_eval"]
    )
    n_atp_mmr_tot = sum(
        len(results[k_neg]["templates_eval"])
        for k_neg in ("ATP2B4_C_vs_MMR_MSI_C", "ATP2B4_T_vs_MMR_MSI_T")
        if k_neg in results
    )
    n_atp_nonca_fp = sum(
        int(tr["p_1df_1sided_pos"] < 0.01)
        for tr in sbs18_subtype_check["ATP2B4_nonCA_CT_CG_vs_SBS18"]["templates_eval"]
    )
    summary = {
        "cohort_totals": {
            "n_ref_ok_hg19": zou_ref_stats["n_ref_ok"],
            "n_ref_tot_hg19": zou_ref_stats["n_ref_tot"],
            "n_fg_matched_total_across_8kos": int(sum(len(ds["fg"]) for ds in zou_data.values())),
        },
        "n_biological_ko_template_pairs": n_total_matched_pairs,
        "matched_alpha_rescue": matched_alpha_rescue,
        "hits_9df_fwer005": n_9df_hit,
        "hits_1df_frozen_p001": n_1df_hit,
        "neg_ctrl_ATP2B4_prespecified_all_at_p001": f"{n_neg_ctrl_fp}/{n_neg_ctrl_tests}",
        "neg_ctrl_ATP2B4_MMR_and_nonCA_underpowered_N86_111": f"{n_atp_mmr_fp + n_atp_nonca_fp}/{n_atp_mmr_tot + 5}",
        "direct_OGG1_vs_ATP2B4_SBS18_23": direct_ogg1_vs_atp2b4,
    }
    print("\n=== ZOU 2021 RESCUE SUMMARY ===", json.dumps(summary, indent=2), flush=True)

    out = {
        "split_seal": "PCAWG discovery (DEV) ONLY; validation (VAL_DEV) and nonPCAWG (VAULT_FINAL) untouched.",
        "runtime_sec": round(time.time() - t0, 2),
        "pcawg_dev_templates": {
            "SBS18": dev_sbs18,
            "MMR_MSI_C": dev_mmr_c,
            "MMR_MSI_T": dev_mmr_t,
            "SBS5_C": dev_sbs5_c,
        },
        "rescue_summary": summary,
        "ko_evaluations": results,
        "sbs18_ca_vs_nonca_subtype_check": sbs18_subtype_check,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

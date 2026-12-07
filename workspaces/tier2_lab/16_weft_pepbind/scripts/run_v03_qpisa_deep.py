#!/usr/bin/env python3
"""
Step 2 (v0.3): Comprehensive qPISA (PXD042089) DEV-Only Deepening, Negative Controls,
P6' Confounder Audit, Decoupled-Penalty Gate-4 Benchmark, High-Capacity SIM Stress Test,
and Exact Biological Residue-Pair / VHSE-Axis Attribution.

Strictly enforces first-line `split == "DEV"` exclusion guard and fail-closed SHA256.
VAL_DEV and VAULT_FINAL remain completely sealed.
"""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import csv
import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc

ROOT = Path(__file__).resolve().parents[4]
RAW_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/raw"
PROC_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/processed"
SPLIT_HASH_FILE = ROOT / "workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json"
OUT_JSON = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results/v03_qpisa_deep.json"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _verify_hashes(manifest: Dict) -> None:
    p_tsv = PROC_DIR / "qpisa_pxd042089.tsv"
    if _sha256(p_tsv) != manifest["processed_sha256"].get("qpisa_pxd042089.tsv"):
        raise RuntimeError("SHA256 mismatch on qpisa_pxd042089.tsv")
    p_raw = RAW_DIR / "PXD042089_PeptideGroups.txt"
    if _sha256(p_raw) != manifest["raw_sha256"].get("pxd042089_peptides"):
        raise RuntimeError("SHA256 mismatch on PXD042089_PeptideGroups.txt")


def load_qpisa_dev_with_replicates(manifest: Dict) -> pd.DataFrame:
    """Load ONLY DEV split rows from qpisa_pxd042089.tsv and attach individual TMT channels."""
    _verify_hashes(manifest)
    dev_rows = []
    n_sealed_skipped = 0
    with open(PROC_DIR / "qpisa_pxd042089.tsv", "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["split"] != "DEV":  # MANDATORY FIRST-LINE VAULT GUARD
                n_sealed_skipped += 1
                continue
            dev_rows.append({
                "Sequence": row["Sequence"].strip(),
                "cluster_id": int(row["cluster_id"]),
                "y_dpp4_tsv": float(row["y_dpp4"]),
                "y_dpf3_tsv": float(row["y_dpf3"]),
            })
    if n_sealed_skipped == 0 or not dev_rows:
        raise RuntimeError("Vault guard sanity check failed on qpisa_pxd042089.tsv")
    dev_df = pd.DataFrame(dev_rows)
    dev_seq_set = set(dev_df["Sequence"])

    # Compute exact global n_flank_ok channel medians (matching build_v02_splits.py)
    raw_df = pd.read_csv(RAW_DIR / "PXD042089_PeptideGroups.txt", sep="\t", low_memory=False)
    ann_parts = raw_df["Annotated Sequence"].astype(str).str.split(".", expand=True)
    n_flank_ok = ann_parts[0].str.len() == 3
    flank_n = ann_parts[0].str[1:-1]
    flank_c = ann_parts[2].str[1:-1]
    last_aa = raw_df["Sequence"].astype(str).str[-1]
    sel_tryptic = flank_n.isin(["R", "K"]) & last_aa.isin(["R", "K"])
    sel_termini = ((flank_n == "-") & last_aa.isin(["R", "K"])) | ((flank_c == "-") & flank_n.isin(["R", "K"]))
    sel_orig = n_flank_ok & (sel_tryptic | sel_termini)

    ab_cols = [
        "Abundance F1 131C Sample Ce_DPF3_240min_S07",
        "Abundance F1 132N Sample Ce_DPF3_240min_S08",
        "Abundance F1 132C Sample Ce_DPF3_240min_S09",
        "Abundance F1 133N Sample Hs_DPP4_240min_S10",
        "Abundance F1 133C Sample Hs_DPP4_240min_S11",
        "Abundance F1 134N Sample Hs_DPP4_240min_S12",
        "Abundance F1 126 Sample no_enzyme_0min_S01",
        "Abundance F1 127N Sample no_enzyme_0min_S02",
        "Abundance F1 127C Sample no_enzyme_0min_S03",
        "Abundance F1 128N Sample no_enzyme_0min_S04",
        "Abundance F1 130C Sample no_enzyme_0min_S05",
        "Abundance F1 131N Sample no_enzyme_0min_S06",
    ]
    sub_all = raw_df.loc[n_flank_ok].copy()
    mat = np.log2(sub_all[ab_cols].replace(0, np.nan).astype(float))
    ch_med = mat.median(axis=0)
    mat_norm = mat.sub(ch_med, axis=1)
    row_mean = mat_norm.mean(axis=1)

    keep = sel_orig.loc[sub_all.index] & mat_norm.notna().all(axis=1) & (row_mean > -4.7)
    sub = sub_all.loc[keep, ["Sequence"]].copy()
    sub["Sequence"] = sub["Sequence"].astype(str).str.strip().str.upper()
    # Filter immediately to DEV sequence set ONLY
    in_dev = sub["Sequence"].isin(dev_seq_set)
    sub = sub.loc[in_dev].copy()
    sub["row_mean"] = row_mean.loc[keep].loc[in_dev].values
    short_names = ["dpf3_1", "dpf3_2", "dpf3_3", "dpp4_1", "dpp4_2", "dpp4_3", "no1", "no2", "no3", "no4", "no5", "no6"]
    for col, sn in zip(ab_cols, short_names):
        sub[sn] = mat_norm.loc[keep].loc[in_dev, col].values

    sub = sub.sort_values("row_mean", ascending=False).drop_duplicates("Sequence").sort_values("Sequence").reset_index(drop=True)
    merged = pd.merge(dev_df, sub, on="Sequence", how="inner")
    if len(merged) != len(dev_df):
        raise RuntimeError(f"DEV replicate merge mismatch: {len(merged)} != {len(dev_df)}")

    merged["y_dpp4"] = merged[["dpp4_1", "dpp4_2", "dpp4_3"]].mean(axis=1) - merged[["no4", "no5", "no6"]].mean(axis=1)
    merged["y_dpf3"] = merged[["dpf3_1", "dpf3_2", "dpf3_3"]].mean(axis=1) - merged[["no1", "no2", "no3"]].mean(axis=1)
    merged["log2_noenz"] = merged[["no1", "no2", "no3", "no4", "no5", "no6"]].mean(axis=1)
    merged["y_noenz_diff"] = merged[["no1", "no2", "no3"]].mean(axis=1) - merged[["no4", "no5", "no6"]].mean(axis=1)

    err_dpp4 = float(np.max(np.abs(merged["y_dpp4"].values - merged["y_dpp4_tsv"].values)))
    err_dpf3 = float(np.max(np.abs(merged["y_dpf3"].values - merged["y_dpf3_tsv"].values)))
    if max(err_dpp4, err_dpf3) > 1e-9:
        raise RuntimeError(f"Replicate reconstruction error too large: {err_dpp4}, {err_dpf3}")
    return merged


def build_qpisa_covariates(seqs: List[str], log2_noenz: np.ndarray) -> np.ndarray:
    """Build nuisance covariate matrix (full-peptide length, baseline intensity, C-term, MS flyability)."""
    N = len(seqs)
    lens = np.array([len(s) for s in seqs], dtype=np.float64)
    cterm_k = np.array([1.0 if s[-1] == "K" else 0.0 for s in seqs], dtype=np.float64)
    has_cys = np.array([1.0 if "C" in s else 0.0 for s in seqs], dtype=np.float64)

    q_net = np.array([sum(pc.AA_CHARGE[pc.AA_TO_IDX[ch]] for ch in s) for s in seqs], dtype=np.float64)
    gravy = np.array([sum(pc.AA_HYDRO[pc.AA_TO_IDX[ch]] for ch in s) for s in seqs], dtype=np.float64)
    qc = q_net - q_net.mean()
    gc = gravy - gravy.mean()
    q2, g2 = qc * qc, gc * gc

    blocks = [
        lens[:, None],
        (lens == 7).astype(np.float64)[:, None],
        (lens == 8).astype(np.float64)[:, None],
        pc.eval_hinge_basis(lens, pc.make_quantile_knots(lens, 7)),
        log2_noenz[:, None],
        pc.eval_hinge_basis(log2_noenz, pc.make_quantile_knots(log2_noenz, 7)),
        cterm_k[:, None],
        has_cys[:, None],
        qc[:, None],
        gc[:, None],
        q2[:, None],
        g2[:, None],
        (q2 * g2)[:, None],
        pc.eval_hinge_basis(q2, pc.make_quantile_knots(q2, 6)),
        pc.eval_hinge_basis(g2, pc.make_quantile_knots(g2, 6)),
    ]
    Z = np.hstack(blocks)
    Z -= Z.mean(axis=0, keepdims=True)
    sd = Z.std(axis=0, keepdims=True)
    return Z / np.where(sd > 1e-8, sd, 1.0)


def _encode_win(seqs: List[str], win_len: int) -> np.ndarray:
    return np.array([[pc.AA_TO_IDX[ch] for ch in s[:win_len]] for s in seqs], dtype=np.int32)


def _summarize_scan(res: Dict, pos_labels: List[str], alpha: float = 0.05) -> Dict:
    pairs = res["pairs"]
    sig_pairs = []
    top = []
    for idx in np.argsort(res["p_unif"]):
        i, j = pairs[idx]
        p_u = float(res["p_unif"][idx])
        if p_u <= alpha:
            sig_pairs.append((i, j))
        if p_u <= alpha or len(top) < 5:
            top.append({
                "pair": [int(i), int(j)],
                "label": f"{pos_labels[i]}:{pos_labels[j]}",
                "p_unif": round(p_u, 5),
                "p_harm": round(float(res["p_harm"][idx]), 5),
                "p_skat": round(float(res["p_skat"][idx]), 5),
                "p_cell361": round(float(res["p_cell361"][idx]), 5),
            })
        if len(top) >= 14 and p_u > alpha:
            break
    return {
        "n_pairs": len(pairs),
        "min_p_harm": round(float(res["min_p_harm"]), 5),
        "min_p_skat": round(float(res["min_p_skat"]), 5),
        "min_p_unif": round(float(res["min_p_unif"]), 5),
        "min_p_cell361": round(float(res["min_p_cell361"]), 5),
        "n_sig_harm": int(np.sum(res["p_harm"] <= alpha)),
        "n_sig_skat": int(np.sum(res["p_skat"] <= alpha)),
        "n_sig_unif": int(np.sum(res["p_unif"] <= alpha)),
        "n_sig_cell361": int(np.sum(res["p_cell361"] <= alpha)),
        "sig_pairs": [[int(a), int(b)] for a, b in sig_pairs],
        "top_unif": top,
    }


def main() -> None:
    t0 = time.time()
    with open(SPLIT_HASH_FILE, "r") as f:
        manifest = json.load(f)
    df = load_qpisa_dev_with_replicates(manifest)
    pos6 = ["P2", "P1", "P1'", "P2'", "P3'", "P4'"]
    pos8 = ["P2", "P1", "P1'", "P2'", "P3'", "P4'", "P5'", "P6'"]

    seqs6 = df["Sequence"].tolist()
    X6 = _encode_win(seqs6, 6)
    cl6 = df["cluster_id"].values.astype(np.int64)
    Z6_cov = build_qpisa_covariates(seqs6, df["log2_noenz"].values)

    mask8 = df["Sequence"].str.len().values >= 8
    seqs8 = df.loc[mask8, "Sequence"].tolist()
    X8 = _encode_win(seqs8, 8)
    cl8 = df.loc[mask8, "cluster_id"].values.astype(np.int64)
    Z8_cov = build_qpisa_covariates(seqs8, df.loc[mask8, "log2_noenz"].values)

    mask10 = df["Sequence"].str.len().values >= 10
    seqs10 = df.loc[mask10, "Sequence"].tolist()
    X8_int = _encode_win(seqs10, 8)
    cl8_int = df.loc[mask10, "cluster_id"].values.astype(np.int64)
    Z8_int_cov = build_qpisa_covariates(seqs10, df.loc[mask10, "log2_noenz"].values)

    out: Dict = {
        "metadata": pc.get_run_metadata("run_v03_qpisa_deep.py", {"n_boot": 500, "split": "DEV_ONLY"}),
        "sizes": {
            "dev_6mer": {"N": int(len(X6)), "C": int(len(np.unique(cl6)))},
            "dev_8mer_ge8": {"N": int(len(X8)), "C": int(len(np.unique(cl8)))},
            "dev_8mer_ge10": {"N": int(len(X8_int)), "C": int(len(np.unique(cl8_int)))},
        },
        "exp1_negative_controls": {},
        "exp2_and_3_confounder_gate4": {},
        "exp4_highcap_sim_stress": {},
        "exp5_drivers": {},
    }

    # --- EXP 1: Empirical Zero-Signal Negative Controls ---
    print("=== EXP 1: Empirical Negative Controls (nk=30, +Cov) ===", flush=True)
    for lbl, X_c, cl_c, pos_c, y_c, Z_c in [
        ("no_enzyme_123_vs_456_6mer", X6, cl6, pos6, df["y_noenz_diff"].values, Z6_cov),
        ("no_enzyme_123_vs_456_8mer", X8, cl8, pos8, df.loc[mask8, "y_noenz_diff"].values, Z8_cov),
    ]:
        sc = pc.scan_continuous_sim(X_c, y_c, cluster_ids=cl_c, Z_extra=Z_c, sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=101)
        cv = pc.eval_continuous_sim_cv(X_c, y_c, cluster_ids=cl_c, Z_extra=Z_c, sim_n_knots=30, sim_max_iter=20, seed=102)
        out["exp1_negative_controls"][lbl] = {"scan": _summarize_scan(sc, pos_c), "cv": cv}
        print(
            f"  [{lbl}] n_sig_u={out['exp1_negative_controls'][lbl]['scan']['n_sig_unif']} "
            f"min_p_u={sc['min_p_unif']:.4f} dR2_u={cv['dR2_unif_vs_sim1d']['est']:.5f} {cv['dR2_unif_vs_sim1d']['ci95']}",
            flush=True,
        )

    rep_contrasts = [
        ("Hs_DPP4_rep1_vs_rep2", df["dpp4_1"].values - df["no4"].values, df["dpp4_2"].values - df["no5"].values),
        ("Hs_DPP4_rep2_vs_rep3", df["dpp4_2"].values - df["no5"].values, df["dpp4_3"].values - df["no6"].values),
        ("Ce_DPF3_rep1_vs_rep2", df["dpf3_1"].values - df["no1"].values, df["dpf3_2"].values - df["no2"].values),
        ("Ce_DPF3_rep2_vs_rep3", df["dpf3_2"].values - df["no2"].values, df["dpf3_3"].values - df["no3"].values),
    ]
    for rname, ya, yb in rep_contrasts:
        for smode in ("raw", "zscore"):
            k = f"{rname}_{smode}"
            dd = pc.scan_continuous_paired_dd(
                X6, ya, yb, cluster_ids=cl6, scale_mode=smode, Z_extra=Z6_cov,
                sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=110,
            )
            out["exp1_negative_controls"][k] = {"scan": _summarize_scan(dd, pos6), "cv_dd_r2": dd["cv_dd_r2"]}
            print(
                f"  [{k}] n_sig_u={out['exp1_negative_controls'][k]['scan']['n_sig_unif']} "
                f"min_p_u={dd['min_p_unif']:.4f} dR2_u={dd['cv_dd_r2']['dR2_unif_vs_null']['est']:.5f} "
                f"{dd['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
                flush=True,
            )

    # 15-rep cluster-sign-flipped calibration check on real (dpp4_1 - dpp4_2) residuals
    _, cl6_inv = np.unique(cl6, return_inverse=True)
    C6 = int(cl6_inv.max()) + 1
    d_rep_raw = (df["dpp4_1"].values - df["no4"].values) - (df["dpp4_2"].values - df["no5"].values)
    cal_counts = {"harm": 0, "skat": 0, "unif": 0, "cell361": 0}
    for r_i in range(15):
        rng_c = np.random.default_rng(2000 + r_i)
        sgn_c = rng_c.choice([-1.0, 1.0], size=C6)[cl6_inv]
        sc_c = pc.scan_continuous_sim(X6, d_rep_raw * sgn_c, cluster_ids=cl6, sim_n_knots=30, sim_max_iter=20, n_boot=150, seed=r_i)
        cal_counts["harm"] += int(sc_c["min_p_harm"] <= 0.05)
        cal_counts["skat"] += int(sc_c["min_p_skat"] <= 0.05)
        cal_counts["unif"] += int(sc_c["min_p_unif"] <= 0.05)
        cal_counts["cell361"] += int(sc_c["min_p_cell361"] <= 0.05)
    out["exp1_negative_controls"]["calibration_sign_flip_15rep"] = {**cal_counts, "n_reps": 15}
    print(f"  [calibration_sign_flip_15rep] {out['exp1_negative_controls']['calibration_sign_flip_15rep']}", flush=True)

    # --- EXP 2 & EXP 3: P6' Confounder Audit + Decoupled-Penalty Gate 4 (nk=30) ---
    print("=== EXP 2 & 3: +Cov Adjustment, len>=10 Internal 8-mer, & Decoupled Gate-4 (nk=30) ===", flush=True)
    y6_dpp4, y6_dpf3 = df["y_dpp4"].values, df["y_dpf3"].values
    y8_dpp4, y8_dpf3 = df.loc[mask8, "y_dpp4"].values, df.loc[mask8, "y_dpf3"].values
    y10_dpp4, y10_dpf3 = df.loc[mask10, "y_dpp4"].values, df.loc[mask10, "y_dpf3"].values

    configs = [
        ("6mer_cov", X6, cl6, pos6, y6_dpp4, y6_dpf3, Z6_cov, True),
        ("8mer_ge8_cov", X8, cl8, pos8, y8_dpp4, y8_dpf3, Z8_cov, False),
        ("8mer_ge10_nocov", X8_int, cl8_int, pos8, y10_dpp4, y10_dpf3, None, False),
        ("8mer_ge10_cov", X8_int, cl8_int, pos8, y10_dpp4, y10_dpf3, Z8_int_cov, True),
    ]
    for cname, Xc, clc, posc, yd4, yd3, Zc, extract_drv in configs:
        block: Dict = {"targets": {}, "paired_dd": {}}
        for tlbl, yt in [("Hs_DPP4", yd4), ("Ce_DPF3", yd3)]:
            sc = pc.scan_continuous_sim(
                Xc, yt, cluster_ids=clc, Z_extra=Zc, sim_n_knots=30, sim_max_iter=20,
                n_boot=500, seed=201, return_frame=extract_drv,
            )
            cv = pc.eval_continuous_sim_cv(
                Xc, yt, cluster_ids=clc, Z_extra=Zc, sim_n_knots=30, sim_max_iter=20, seed=202,
            )
            sc_sum = _summarize_scan(sc, posc)
            block["targets"][tlbl] = {"scan": sc_sum, "cv": cv}
            print(
                f"  [{cname} {tlbl}] SIM={cv['r2_sim_1d']:.4f} VHSE={cv['r2_sim_vhse']:.4f} "
                f"Unif={cv['r2_sim_unif']:.4f} Cell={cv['r2_sim_cell361']:.4f} | "
                f"dR2_u={cv['dR2_unif_vs_sim1d']['est']:.5f} u-c={cv['dR2_unif_minus_cell361']['est']:.5f} "
                f"{cv['dR2_unif_minus_cell361']['ci95']} | n_sig={sc_sum['n_sig_unif']}",
                flush=True,
            )
            if extract_drv:
                sig_p = [tuple(p) for p in sc_sum["sig_pairs"]]
                if not sig_p:
                    sig_p = [tuple(sc_sum["top_unif"][0]["pair"])]
                out["exp5_drivers"][f"{cname}_{tlbl}"] = pc.extract_continuous_epistasis_drivers(
                    Xc, sc, sig_p[:8], pos_labels=posc
                )
        for smode in ("raw", "zscore"):
            ret_f = extract_drv and (smode == "raw")
            dd = pc.scan_continuous_paired_dd(
                Xc, yd4, yd3, cluster_ids=clc, scale_mode=smode, Z_extra=Zc,
                sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=220, return_frame=ret_f,
            )
            sc_sum = _summarize_scan(dd, posc)
            block["paired_dd"][smode] = {"scan": sc_sum, "cv_dd_r2": dd["cv_dd_r2"]}
            cvm = dd["cv_dd_r2"]
            print(
                f"  [{cname} dd_{smode}] n_sig={sc_sum['n_sig_unif']} min_p={dd['min_p_unif']:.4f} | "
                f"dR2_v={cvm['dR2_vhse_vs_null']['est']:.5f} dR2_u={cvm['dR2_unif_vs_null']['est']:.5f} "
                f"dR2_c={cvm['dR2_cell361_vs_null']['est']:.5f} u-c={cvm['dR2_unif_minus_cell361']['est']:.5f} "
                f"{cvm['dR2_unif_minus_cell361']['ci95']}",
                flush=True,
            )
            if ret_f:
                sig_p = [tuple(p) for p in sc_sum["sig_pairs"]]
                if not sig_p:
                    sig_p = [tuple(sc_sum["top_unif"][0]["pair"])]
                out["exp5_drivers"][f"{cname}_dd_raw"] = pc.extract_continuous_epistasis_drivers(
                    Xc, dd, sig_p[:10], pos_labels=posc
                )
        out["exp2_and_3_confounder_gate4"][cname] = block

    # --- EXP 4: High-Capacity SIM Flexibility Stress Test (n_knots=40, max_iter=25) ---
    print("=== EXP 4: High-Capacity SIM Stress Test (knots=40, iter=25) ===", flush=True)
    for tlbl, yt in [("Hs_DPP4", y6_dpp4), ("Ce_DPF3", y6_dpf3)]:
        sc = pc.scan_continuous_sim(X6, yt, cluster_ids=cl6, Z_extra=Z6_cov, sim_n_knots=40, sim_max_iter=25, n_boot=500, seed=301)
        cv = pc.eval_continuous_sim_cv(X6, yt, cluster_ids=cl6, Z_extra=Z6_cov, sim_n_knots=40, sim_max_iter=25, seed=302)
        out["exp4_highcap_sim_stress"][tlbl] = {"scan": _summarize_scan(sc, pos6), "cv": cv}
        print(
            f"  [stress40 {tlbl}] SIM={cv['r2_sim_1d']:.4f}->Unif={cv['r2_sim_unif']:.4f} "
            f"dR2_u={cv['dR2_unif_vs_sim1d']['est']:.5f} {cv['dR2_unif_vs_sim1d']['ci95']} | n_sig={out['exp4_highcap_sim_stress'][tlbl]['scan']['n_sig_unif']}",
            flush=True,
        )
    for smode in ("raw", "zscore"):
        dd = pc.scan_continuous_paired_dd(
            X6, y6_dpp4, y6_dpf3, cluster_ids=cl6, scale_mode=smode, Z_extra=Z6_cov,
            sim_n_knots=40, sim_max_iter=25, n_boot=500, seed=320,
        )
        out["exp4_highcap_sim_stress"][f"dd_{smode}"] = {"scan": _summarize_scan(dd, pos6), "cv_dd_r2": dd["cv_dd_r2"]}
        print(
            f"  [stress40 dd_{smode}] n_sig={out['exp4_highcap_sim_stress'][f'dd_{smode}']['scan']['n_sig_unif']} "
            f"dR2_u={dd['cv_dd_r2']['dR2_unif_vs_null']['est']:.5f} {dd['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
            flush=True,
        )

    out["elapsed_s"] = round(time.time() - t0, 2)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE run_v03_qpisa_deep.py in {out['elapsed_s']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()

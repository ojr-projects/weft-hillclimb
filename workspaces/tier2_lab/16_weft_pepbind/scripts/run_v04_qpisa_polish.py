#!/usr/bin/env python3
"""
Step 2 (v0.4): Final qPISA Stone's-Throw Polish (DEV Only).

Covers:
  - Exp A: Verbatim Gudipati et al. (2024) pmin(y, 0) reproduction (6mer, nocov & +cov)
  - Exp B: Clean no_enzyme negative controls (Z_cov_nonoenz, zero self-conditioning)
  - Exp C: Within-enzyme biological replicate `dd` nulls under `scale_mode="signal_sd"`
           (plus direct raw/zscore/signal_sd comparison on Hs_DPP4 rep1 vs rep2)
  - Exp D: Hs_DPP4 vs Ce_DPF3 `dd` sensitivity to `signal_sd` and common-pool `no1..6` baseline
           (6mer_cov and 8mer_ge10_cov + exact driver attribution)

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
OUT_JSON = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results/v04_qpisa_polish.json"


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

    merged["no_123"] = merged[["no1", "no2", "no3"]].mean(axis=1)
    merged["no_456"] = merged[["no4", "no5", "no6"]].mean(axis=1)
    merged["log2_noenz"] = merged[["no1", "no2", "no3", "no4", "no5", "no6"]].mean(axis=1)
    merged["y_dpp4"] = merged[["dpp4_1", "dpp4_2", "dpp4_3"]].mean(axis=1) - merged["no_456"]
    merged["y_dpf3"] = merged[["dpf3_1", "dpf3_2", "dpf3_3"]].mean(axis=1) - merged["no_123"]
    merged["y_dpp4_common"] = merged[["dpp4_1", "dpp4_2", "dpp4_3"]].mean(axis=1) - merged["log2_noenz"]
    merged["y_dpf3_common"] = merged[["dpf3_1", "dpf3_2", "dpf3_3"]].mean(axis=1) - merged["log2_noenz"]
    merged["y_noenz_123_456"] = merged["no_123"] - merged["no_456"]
    merged["y_noenz_135_246"] = merged[["no1", "no3", "no5"]].mean(axis=1) - merged[["no2", "no4", "no6"]].mean(axis=1)
    merged["y_noenz_1_2"] = merged["no1"] - merged["no2"]

    err_dpp4 = float(np.max(np.abs(merged["y_dpp4"].values - merged["y_dpp4_tsv"].values)))
    err_dpf3 = float(np.max(np.abs(merged["y_dpf3"].values - merged["y_dpf3_tsv"].values)))
    if max(err_dpp4, err_dpf3) > 1e-9:
        raise RuntimeError(f"Replicate reconstruction error too large: {err_dpp4}, {err_dpf3}")
    return merged


def build_qpisa_covariates(seqs: List[str], log2_noenz: Optional[np.ndarray] = None) -> np.ndarray:
    """Build nuisance covariate matrix (full-peptide length, optional baseline intensity, C-term, MS flyability)."""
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
    if log2_noenz is not None:
        blocks.extend([
            log2_noenz[:, None],
            pc.eval_hinge_basis(log2_noenz, pc.make_quantile_knots(log2_noenz, 7)),
        ])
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


def _verbatim_ols_r2(X3: np.ndarray, y: np.ndarray) -> Dict:
    """Verbatim unpenalized OLS adjusted R^2 matching determineSpecificity_dpp4.r on P2, P1, P1'."""
    N = len(X3)
    # Full-rank one-hot columns for P2 (0), P1 (1), P1' (2)
    cols_1d = []
    pos_cols: List[List[np.ndarray]] = [[], [], []]
    for l in range(3):
        ref = 0  # AA 'A' as in R lm()
        for a in range(20):
            if a == ref:
                continue
            v = (X3[:, l] == a).astype(np.float64)
            if np.sum(v) == 0:
                continue
            pos_cols[l].append(v)
            cols_1d.append(v)

    def _fit_adj_r2(cols: List[np.ndarray]) -> float:
        M = np.column_stack([np.ones(N, dtype=np.float64)] + cols)
        beta, _, rank, _ = np.linalg.lstsq(M, y, rcond=None)
        resid = y - M @ beta
        r2 = 1.0 - float(np.sum(resid * resid)) / max(float(np.sum((y - y.mean()) ** 2)), 1e-12)
        adj = 1.0 - (1.0 - r2) * (N - 1.0) / max(N - rank, 1)
        return round(float(adj), 5)

    def _pair_cols(i: int, j: int) -> List[np.ndarray]:
        out_c = []
        for ci in pos_cols[i]:
            for cj in pos_cols[j]:
                v = ci * cj
                if np.sum(v) > 0:
                    out_c.append(v)
        return out_c

    adj_123 = _fit_adj_r2(cols_1d)
    p2p1 = _pair_cols(0, 1)
    p1p1p = _pair_cols(1, 2)
    adj_p2p1 = _fit_adj_r2(cols_1d + p2p1)
    adj_p1p1p = _fit_adj_r2(cols_1d + p1p1p)
    adj_both = _fit_adj_r2(cols_1d + p2p1 + p1p1p)
    return {
        "adj_r2_P2_P1_P1p": adj_123,
        "adj_r2_plus_P2P1": adj_p2p1,
        "adj_r2_plus_P1P1p": adj_p1p1p,
        "adj_r2_plus_both": adj_both,
        "delta_ols_adj_r2": round(adj_both - adj_123, 5),
    }


def _strip_scan_for_json(res: Dict, pos_labels: List[str]) -> Dict:
    return {
        "scan": _summarize_scan(res, pos_labels),
        "cv_dd_r2": res["cv_dd_r2"],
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
    Z6_nonoenz = build_qpisa_covariates(seqs6, None)

    mask10 = df["Sequence"].str.len().values >= 10
    seqs10 = df.loc[mask10, "Sequence"].tolist()
    X8_int = _encode_win(seqs10, 8)
    cl8_int = df.loc[mask10, "cluster_id"].values.astype(np.int64)
    Z8_int_cov = build_qpisa_covariates(seqs10, df.loc[mask10, "log2_noenz"].values)
    Z8_int_nonoenz = build_qpisa_covariates(seqs10, None)

    out: Dict = {
        "metadata": pc.get_run_metadata("run_v04_qpisa_polish.py", {"n_boot": 500, "sim_n_knots": 30, "sim_max_iter": 20, "split": "DEV_ONLY"}),
        "sizes": {
            "dev_6mer": {"N": int(len(X6)), "C": int(len(np.unique(cl6)))},
            "dev_8mer_ge10": {"N": int(len(X8_int)), "C": int(len(np.unique(cl8_int)))},
        },
        "expA_clamped_repro": {},
        "expB_clean_noenz": {},
        "expC_replicate_dd_signal_sd": {},
        "expD_orthologue_dd_polish": {},
        "expD_drivers": {},
    }

    # --- EXP A: Verbatim Gudipati et al. pmin(y, 0) Reproduction ---
    print("=== EXP A: Verbatim pmin(y, 0) Clamped Reproduction (6mer) ===", flush=True)
    y_dpp4_clamped = np.minimum(df["y_dpp4"].values, 0.0)
    y_dpf3_clamped = np.minimum(df["y_dpf3"].values, 0.0)
    for enz, yy in [("Hs_DPP4_clamped", y_dpp4_clamped), ("Ce_DPF3_clamped", y_dpf3_clamped)]:
        ols_verbatim = _verbatim_ols_r2(X6[:, :3], yy)
        for cov_lbl, Z_c in [("nocov", None), ("cov", Z6_cov)]:
            key = f"{enz}_{cov_lbl}"
            sc = pc.scan_continuous_sim(X6, yy, cluster_ids=cl6, Z_extra=Z_c, sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=401)
            cv = pc.eval_continuous_sim_cv(X6, yy, cluster_ids=cl6, Z_extra=Z_c, sim_n_knots=30, sim_max_iter=20, seed=402)
            out["expA_clamped_repro"][key] = {
                "verbatim_3pos_ols": ols_verbatim if cov_lbl == "nocov" else None,
                "scan": _summarize_scan(sc, pos6),
                "cv": cv,
            }
            print(
                f"  [{key}] SIM={cv['r2_sim_1d']:.4f} OLS+Pair={cv['r2_ols_pair']:.4f} "
                f"dR2_unif={cv['dR2_unif_vs_sim1d']['est']:+.5f} {cv['dR2_unif_vs_sim1d']['ci95']} "
                f"n_sig_u={out['expA_clamped_repro'][key]['scan']['n_sig_unif']}",
                flush=True,
            )

    # --- EXP B: Clean No-Enzyme Negative Controls (No log2_noenz) ---
    print("=== EXP B: Clean No-Enzyme Negative Controls (Z_nonoenz) ===", flush=True)
    noenz_specs = [
        ("no123_vs_no456_6mer_nonoenz", X6, cl6, pos6, df["y_noenz_123_456"].values, Z6_nonoenz),
        ("no123_vs_no456_8mer_ge10_nonoenz", X8_int, cl8_int, pos8, df.loc[mask10, "y_noenz_123_456"].values, Z8_int_nonoenz),
        ("no135_vs_no246_6mer_nonoenz", X6, cl6, pos6, df["y_noenz_135_246"].values, Z6_nonoenz),
        ("no135_vs_no246_8mer_ge10_nonoenz", X8_int, cl8_int, pos8, df.loc[mask10, "y_noenz_135_246"].values, Z8_int_nonoenz),
        ("no1_vs_no2_6mer_nonoenz", X6, cl6, pos6, df["y_noenz_1_2"].values, Z6_nonoenz),
    ]
    for lbl, X_c, cl_c, pos_c, y_c, Z_c in noenz_specs:
        sc = pc.scan_continuous_sim(X_c, y_c, cluster_ids=cl_c, Z_extra=Z_c, sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=411)
        cv = pc.eval_continuous_sim_cv(X_c, y_c, cluster_ids=cl_c, Z_extra=Z_c, sim_n_knots=30, sim_max_iter=20, seed=412)
        out["expB_clean_noenz"][lbl] = {"scan": _summarize_scan(sc, pos_c), "cv": cv}
        print(
            f"  [{lbl}] n_sig_u={out['expB_clean_noenz'][lbl]['scan']['n_sig_unif']} "
            f"(min_p_u={out['expB_clean_noenz'][lbl]['scan']['min_p_unif']}) "
            f"dR2_unif={cv['dR2_unif_vs_sim1d']['est']:+.5f} {cv['dR2_unif_vs_sim1d']['ci95']}",
            flush=True,
        )

    # --- EXP C: Within-Enzyme Replicate dd Nulls Under signal_sd ---
    print("=== EXP C: Within-Enzyme Replicate dd Nulls (signal_sd + r1_vs_r2 modes) ===", flush=True)
    dpp_reps = [df[c].values - df["no_456"].values for c in ("dpp4_1", "dpp4_2", "dpp4_3")]
    dpf_reps = [df[c].values - df["no_123"].values for c in ("dpf3_1", "dpf3_2", "dpf3_3")]

    for sm in ("raw", "zscore", "signal_sd"):
        dd_r = pc.scan_continuous_paired_dd(
            X6, dpp_reps[0], dpp_reps[1], cluster_ids=cl6, scale_mode=sm,
            n_boot=500, seed=420, Z_extra=Z6_cov, sim_n_knots=30, sim_max_iter=20,
        )
        out["expC_replicate_dd_signal_sd"][f"Hs_DPP4_r1_vs_r2_{sm}"] = _strip_scan_for_json(dd_r, pos6)
        print(
            f"  [Hs_DPP4 r1 vs r2 | {sm:9s}] n_sig_h={out['expC_replicate_dd_signal_sd'][f'Hs_DPP4_r1_vs_r2_{sm}']['scan']['n_sig_harm']} "
            f"n_sig_u={out['expC_replicate_dd_signal_sd'][f'Hs_DPP4_r1_vs_r2_{sm}']['scan']['n_sig_unif']} "
            f"dR2_unif={dd_r['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} {dd_r['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
            flush=True,
        )

    rep_specs = [
        ("Hs_DPP4_r2_vs_r3_signal_sd", dpp_reps[1], dpp_reps[2], 421),
        ("Hs_DPP4_r1_vs_r3_signal_sd", dpp_reps[0], dpp_reps[2], 422),
        ("Ce_DPF3_r1_vs_r2_signal_sd", dpf_reps[0], dpf_reps[1], 423),
        ("Ce_DPF3_r2_vs_r3_signal_sd", dpf_reps[1], dpf_reps[2], 424),
        ("Ce_DPF3_r1_vs_r3_signal_sd", dpf_reps[0], dpf_reps[2], 425),
    ]
    for lbl, ya, yb, sd in rep_specs:
        dd_r = pc.scan_continuous_paired_dd(
            X6, ya, yb, cluster_ids=cl6, scale_mode="signal_sd",
            n_boot=500, seed=sd, Z_extra=Z6_cov, sim_n_knots=30, sim_max_iter=20,
        )
        out["expC_replicate_dd_signal_sd"][lbl] = _strip_scan_for_json(dd_r, pos6)
        print(
            f"  [{lbl}] n_sig_h={out['expC_replicate_dd_signal_sd'][lbl]['scan']['n_sig_harm']} "
            f"n_sig_u={out['expC_replicate_dd_signal_sd'][lbl]['scan']['n_sig_unif']} "
            f"dR2_unif={dd_r['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} {dd_r['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
            flush=True,
        )

    # --- EXP D: Hs_DPP4 vs Ce_DPF3 dd Sensitivity (signal_sd & Common-Pool Baseline) ---
    print("=== EXP D: Orthologue dd Sensitivity (signal_sd & common no1..6) ===", flush=True)
    y_dpp_m, y_dpf_m = df["y_dpp4"].values, df["y_dpf3"].values
    y_dpp_c, y_dpf_c = df["y_dpp4_common"].values, df["y_dpf3_common"].values

    orth_specs = [
        ("6mer_matched_signal_sd", X6, cl6, pos6, y_dpp_m, y_dpf_m, Z6_cov, "signal_sd", False, 431),
        ("6mer_common_raw", X6, cl6, pos6, y_dpp_c, y_dpf_c, Z6_cov, "raw", False, 432),
        ("6mer_common_signal_sd", X6, cl6, pos6, y_dpp_c, y_dpf_c, Z6_cov, "signal_sd", False, 433),
        ("8mer_ge10_matched_signal_sd", X8_int, cl8_int, pos8, y_dpp_m[mask10], y_dpf_m[mask10], Z8_int_cov, "signal_sd", True, 434),
        ("8mer_ge10_common_raw", X8_int, cl8_int, pos8, y_dpp_c[mask10], y_dpf_c[mask10], Z8_int_cov, "raw", False, 435),
        ("8mer_ge10_common_signal_sd", X8_int, cl8_int, pos8, y_dpp_c[mask10], y_dpf_c[mask10], Z8_int_cov, "signal_sd", True, 436),
    ]
    for lbl, X_w, cl_w, pos_w, ya, yb, Z_w, sm, want_drv, sd in orth_specs:
        dd_r = pc.scan_continuous_paired_dd(
            X_w, ya, yb, cluster_ids=cl_w, scale_mode=sm, n_boot=500, seed=sd,
            Z_extra=Z_w, sim_n_knots=30, sim_max_iter=20, return_frame=want_drv,
        )
        out["expD_orthologue_dd_polish"][lbl] = _strip_scan_for_json(dd_r, pos_w)
        print(
            f"  [{lbl}] n_sig_u={out['expD_orthologue_dd_polish'][lbl]['scan']['n_sig_unif']} "
            f"(min_p={out['expD_orthologue_dd_polish'][lbl]['scan']['min_p_unif']}) "
            f"dR2_unif={dd_r['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} "
            f"vs cell361={dd_r['cv_dd_r2']['dR2_unif_minus_cell361']['est']:+.5f} {dd_r['cv_dd_r2']['dR2_unif_minus_cell361']['ci95']}",
            flush=True,
        )
        if want_drv:
            sig_pairs = [tuple(p) for p in out["expD_orthologue_dd_polish"][lbl]["scan"]["sig_pairs"]]
            if not sig_pairs:
                sig_pairs = [(0, 1), (1, 2), (0, 7)]
            out["expD_drivers"][lbl] = pc.extract_continuous_epistasis_drivers(
                X_w, dd_r, sig_pairs=sig_pairs, pos_labels=pos_w, min_cell_clusters=12, min_obs=15, top_k_cells=8, top_k_axes=4
            )

    out["elapsed_s"] = round(time.time() - t0, 2)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE run_v04_qpisa_polish in {out['elapsed_s']}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()

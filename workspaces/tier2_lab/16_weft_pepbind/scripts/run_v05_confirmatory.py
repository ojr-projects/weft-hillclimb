#!/usr/bin/env python3
"""
Locked Confirmatory Runner for Track 16 (`WEFT-PepBind` v0.5) — `--split {DEV,VAL_DEV}`.

Implements all AUDIT 1 steers (`T16-S1`..`T16-S9`):
  - Single script running identically on DEV or VAL_DEV via `--split`.
  - Refuses `--split VAL_DEV` without explicit `--unseal-val-dev` flag (exit code 2).
  - Refuses `--force` when `--split VAL_DEV`, and enforces no-overwrite on output JSON.
  - Records runtime SHA256 digests of raw data, processed TSVs, pepbind_core.py, and self.
  - Uses `common` (`log2_noenz = mean(no1..6)`) baseline + `scale_mode="sym_qmap"` as primary dd.
  - Evaluates:
      * H1: Like-for-like held-out Monotone-Floor Mirage (`SIM_1D` vs `OLS+Pair` at 3-site & 6-site)
      * H2: `qPISA` `8mer_ge10` `common` `sym_qmap` orthologue `dd` + full split-matched controls
            + pre-registered frozen-DEV-cell driver sign-concordance test on VAL_DEV
      * H3: `pTyr-Var` cross-modality `SIM_1D` vs `OLS_1D` gain across 7 kinases, 3 SH2, 4G10 + controls.
"""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import argparse
import csv
import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import scipy.stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc

ROOT = Path(__file__).resolve().parents[4]
RAW_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/raw"
PROC_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/processed"
SPLITS_DIR = ROOT / "workspaces/tier2_lab/16_weft_pepbind/splits"
SPLIT_HASH_FILE = SPLITS_DIR / "split_hashes.json"
RESULTS_DIR = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results"

POS3 = ["P2", "P1", "P1'"]
POS6 = ["P2", "P1", "P1'", "P2'", "P3'", "P4'"]
POS8 = ["P2", "P1", "P1'", "P2'", "P3'", "P4'", "P5'", "P6'"]
POS10 = ["P-5", "P-4", "P-3", "P-2", "P-1", "P+1", "P+2", "P+3", "P+4", "P+5"]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _verify_all_input_hashes(manifest: Dict) -> Dict[str, str]:
    checks = {
        "qpisa_pxd042089.tsv": (PROC_DIR / "qpisa_pxd042089.tsv", manifest["processed_sha256"].get("qpisa_pxd042089.tsv")),
        "PXD042089_PeptideGroups.txt": (RAW_DIR / "PXD042089_PeptideGroups.txt", manifest["raw_sha256"].get("pxd042089_peptides")),
        "ptyrvar_kinases.tsv": (PROC_DIR / "ptyrvar_kinases.tsv", manifest["processed_sha256"].get("ptyrvar_kinases.tsv")),
        "ptyrvar_sh2.tsv": (PROC_DIR / "ptyrvar_sh2.tsv", manifest["processed_sha256"].get("ptyrvar_sh2.tsv")),
        "ptyrvar_tyrfree.tsv": (PROC_DIR / "ptyrvar_tyrfree.tsv", manifest["processed_sha256"].get("ptyrvar_tyrfree.tsv")),
    }
    observed: Dict[str, str] = {}
    for label, (path, expected) in checks.items():
        if not path.exists() or not expected:
            raise RuntimeError(f"Missing input file or expected hash for {label}: {path}")
        actual = _sha256(path)
        if actual != expected:
            raise RuntimeError(f"SHA256 mismatch on {label}: expected {expected}, got {actual}")
        observed[label] = actual
    return observed


def load_qpisa_split_with_replicates(split_target: str, manifest: Dict) -> pd.DataFrame:
    """Load ONLY `split_target` rows from qpisa_pxd042089.tsv; attach label-free median-normalized TMT channels."""
    _verify_all_input_hashes(manifest)
    rows = []
    n_excluded = 0
    with open(PROC_DIR / "qpisa_pxd042089.tsv", "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["split"] != split_target:  # LOGICAL SPLIT FILTER GUARD
                n_excluded += 1
                continue
            rows.append({
                "Sequence": row["Sequence"].strip(),
                "cluster_id": int(row["cluster_id"]),
                "y_dpp4_tsv": float(row["y_dpp4"]),
                "y_dpf3_tsv": float(row["y_dpf3"]),
            })
    if n_excluded == 0 or not rows:
        raise RuntimeError(f"Split guard sanity check failed for qPISA split={split_target!r}")
    sp_df = pd.DataFrame(rows)
    sp_seq_set = set(sp_df["Sequence"])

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
    ch_med = mat.median(axis=0)  # Label-free column medians computed over unsplit table
    mat_norm = mat.sub(ch_med, axis=1)
    row_mean = mat_norm.mean(axis=1)

    keep = sel_orig.loc[sub_all.index] & mat_norm.notna().all(axis=1) & (row_mean > -4.7)
    sub = sub_all.loc[keep, ["Sequence"]].copy()
    sub["Sequence"] = sub["Sequence"].astype(str).str.strip().str.upper()
    in_sp = sub["Sequence"].isin(sp_seq_set)
    sub = sub.loc[in_sp].copy()
    sub["row_mean"] = row_mean.loc[keep].loc[in_sp].values
    short_names = ["dpf3_1", "dpf3_2", "dpf3_3", "dpp4_1", "dpp4_2", "dpp4_3", "no1", "no2", "no3", "no4", "no5", "no6"]
    for col, sn in zip(ab_cols, short_names):
        sub[sn] = mat_norm.loc[keep].loc[in_sp, col].values

    sub = sub.sort_values("row_mean", ascending=False).drop_duplicates("Sequence").sort_values("Sequence").reset_index(drop=True)
    merged = pd.merge(sp_df, sub, on="Sequence", how="inner")
    if len(merged) != len(sp_df):
        raise RuntimeError(f"Replicate merge mismatch for split={split_target!r}: {len(merged)} != {len(sp_df)}")

    merged["no_123"] = merged[["no1", "no2", "no3"]].mean(axis=1)
    merged["no_456"] = merged[["no4", "no5", "no6"]].mean(axis=1)
    merged["log2_noenz"] = merged[["no1", "no2", "no3", "no4", "no5", "no6"]].mean(axis=1)
    merged["y_dpp4_matched"] = merged[["dpp4_1", "dpp4_2", "dpp4_3"]].mean(axis=1) - merged["no_456"]
    merged["y_dpf3_matched"] = merged[["dpf3_1", "dpf3_2", "dpf3_3"]].mean(axis=1) - merged["no_123"]
    merged["y_dpp4_common"] = merged[["dpp4_1", "dpp4_2", "dpp4_3"]].mean(axis=1) - merged["log2_noenz"]
    merged["y_dpf3_common"] = merged[["dpf3_1", "dpf3_2", "dpf3_3"]].mean(axis=1) - merged["log2_noenz"]
    merged["y_noenz_135_246"] = merged[["no1", "no3", "no5"]].mean(axis=1) - merged[["no2", "no4", "no6"]].mean(axis=1)

    err_dpp4 = float(np.max(np.abs(merged["y_dpp4_matched"].values - merged["y_dpp4_tsv"].values)))
    err_dpf3 = float(np.max(np.abs(merged["y_dpf3_matched"].values - merged["y_dpf3_tsv"].values)))
    if max(err_dpp4, err_dpf3) > 1e-9:
        raise RuntimeError(f"Replicate reconstruction error: {err_dpp4}, {err_dpf3}")
    return merged


def load_ptyrvar_split_guarded(tsv_name: str, split_target: str, manifest: Dict) -> pd.DataFrame:
    """Verify SHA256 fail-closed and parse ONLY rows matching `split_target`."""
    p = PROC_DIR / tsv_name
    exp_hash = manifest["processed_sha256"].get(tsv_name)
    if not exp_hash or _sha256(p) != exp_hash:
        raise RuntimeError(f"SHA256 mismatch on {tsv_name}")
    rows = []
    n_excluded = 0
    with open(p, "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["split"] != split_target:  # LOGICAL SPLIT FILTER GUARD
                n_excluded += 1
                continue
            rows.append(row)
    if n_excluded == 0 or not rows:
        raise RuntimeError(f"Split guard sanity check failed on {tsv_name} split={split_target!r}")
    df = pd.DataFrame(rows)
    df["cluster_id"] = df["cluster_id"].astype(np.int64)
    for col in df.columns:
        if col.startswith("log2_"):
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def build_qpisa_covariates(seqs: List[str], log2_noenz: Optional[np.ndarray] = None) -> np.ndarray:
    """Nuisance covariates (peptide length, optional baseline intensity, C-term, MS flyability)."""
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


def _encode_flank10(seqs: List[str]) -> np.ndarray:
    return np.array([[pc.AA_TO_IDX[ch] for ch in s] for s in seqs], dtype=np.int32)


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


def _eval_driver_sign_concordance(
    X: np.ndarray,
    scan_res: Dict,
    pos_labels: List[str],
    frozen_candidates: Optional[List[Dict]] = None,
) -> Dict:
    """Extract top candidates on DEV, or evaluate exact frozen sign concordance on VAL_DEV."""
    frame = scan_res["frame"]
    r_orth = frame["e_raw"] / np.maximum(frame["psi"], 1e-8)

    if frozen_candidates is None:
        sig_pairs = [tuple(p) for p in _summarize_scan(scan_res, pos_labels)["sig_pairs"]]
        if not sig_pairs:
            return {"mode": "DEV_extract", "candidates": []}
        drv = pc.extract_continuous_epistasis_drivers(
            X, scan_res, sig_pairs=sig_pairs, pos_labels=pos_labels,
            min_cell_clusters=12, min_obs=15, top_k_cells=6, top_k_axes=4,
        )
        cands = []
        for p_entry in drv:
            i, j = p_entry["pair"]
            for tc in p_entry["top_cells"]:
                if abs(tc["z_bperp"]) >= 2.5 or len(cands) < 12:
                    cands.append({
                        "pair": [int(i), int(j)],
                        "label": p_entry["label"],
                        "cell": tc["cell"],
                        "dev_mean_resid": float(tc["mean_resid"]),
                        "dev_z_bperp": float(tc["z_bperp"]),
                        "dev_sign": 1 if tc["mean_resid"] > 0 else -1,
                    })
        return {"mode": "DEV_extract", "drivers_full": drv, "candidates": cands}

    # VAL_DEV evaluation strictly against frozen DEV candidate list (no re-selection!)
    results = []
    n_same = 0
    for c in frozen_candidates:
        i, j = c["pair"]
        a1 = pc.AA_TO_IDX[c["cell"][0]]
        a2 = pc.AA_TO_IDX[c["cell"][1]]
        m = (X[:, i] == a1) & (X[:, j] == a2)
        n_obs = int(np.sum(m))
        val_mean = float(np.mean(r_orth[m])) if n_obs > 0 else 0.0
        val_sign = 1 if val_mean > 0 else (-1 if val_mean < 0 else 0)
        same = (val_sign == int(c["dev_sign"])) and n_obs > 0
        if same:
            n_same += 1
        results.append({
            **c,
            "val_n_obs": n_obs,
            "val_mean_resid": round(val_mean, 5),
            "same_sign": bool(same),
        })
    n_tot = len(results)
    p_binom = float(scipy.stats.binomtest(n_same, n_tot, p=0.5, alternative="greater").pvalue) if n_tot > 0 else 1.0
    return {
        "mode": "VAL_DEV_frozen_sign_test",
        "n_same_sign": int(n_same),
        "n_total": int(n_tot),
        "concordance": round(float(n_same) / max(n_tot, 1), 4),
        "p_binom_one_sided": p_binom,
        "details": results,
    }


def _T_monotone(y: np.ndarray, g: float, c: float) -> np.ndarray:
    return np.log2((np.power(2.0, g * y) + c) / (1.0 + c))


def _rank_map(y_src: np.ndarray, y_tgt: np.ndarray) -> np.ndarray:
    out = np.empty_like(y_src)
    out[np.argsort(y_src, kind="mergesort")] = np.sort(y_tgt)
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--split", choices=["DEV", "VAL_DEV"], default="DEV")
    parser.add_argument("--unseal-val-dev", action="store_true")
    parser.add_argument("--out", type=str, default=None)
    parser.add_argument("--dev-ref", type=str, default=str(RESULTS_DIR / "v05_confirmatory_DEV.json"))
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    if args.split == "VAL_DEV":
        if not args.unseal_val_dev:
            print("REFUSED: --split VAL_DEV requires explicit --unseal-val-dev after AUDIT 1 clearance.", file=sys.stderr)
            sys.exit(2)
        if args.force:
            print("REFUSED: --force is forbidden on VAL_DEV to enforce single-shot confirmatory run.", file=sys.stderr)
            sys.exit(2)

    out_path = Path(args.out) if args.out else (RESULTS_DIR / f"v05_confirmatory_{args.split}.json")
    if out_path.exists() and not args.force:
        print(f"REFUSED: Output already exists (no-overwrite guard): {out_path}", file=sys.stderr)
        sys.exit(2)

    t0 = time.time()
    with open(SPLIT_HASH_FILE, "r") as f:
        manifest = json.load(f)
    input_hashes = _verify_all_input_hashes(manifest)

    frozen_candidates = None
    dev_ref_sha = None
    if args.split == "VAL_DEV":
        dev_ref_path = Path(args.dev_ref)
        if not dev_ref_path.exists():
            print(f"REFUSED: Missing frozen DEV reference file {dev_ref_path} for driver sign test.", file=sys.stderr)
            sys.exit(2)
        dev_ref_sha = _sha256(dev_ref_path)
        dev_data = json.load(open(dev_ref_path, "r"))
        frozen_candidates = dev_data["H2_qpisa_dd"]["driver_sign_test"]["candidates"]

    df_q = load_qpisa_split_with_replicates(args.split, manifest)
    df_k = load_ptyrvar_split_guarded("ptyrvar_kinases.tsv", args.split, manifest)
    df_s = load_ptyrvar_split_guarded("ptyrvar_sh2.tsv", args.split, manifest)
    df_0 = load_ptyrvar_split_guarded("ptyrvar_tyrfree.tsv", args.split, manifest)

    seqs6 = df_q["Sequence"].tolist()
    X6 = _encode_win(seqs6, 6)
    X3 = X6[:, :3]
    cl6 = df_q["cluster_id"].values.astype(np.int64)
    Z6_cov = build_qpisa_covariates(seqs6, df_q["log2_noenz"].values)

    mask10 = df_q["Sequence"].str.len().values >= 10
    seqs10 = df_q.loc[mask10, "Sequence"].tolist()
    X8 = _encode_win(seqs10, 8)
    cl8 = df_q.loc[mask10, "cluster_id"].values.astype(np.int64)
    Z8_cov = build_qpisa_covariates(seqs10, df_q.loc[mask10, "log2_noenz"].values)
    Z8_nonoenz = build_qpisa_covariates(seqs10, None)

    out: Dict = {
        "metadata": {
            **pc.get_run_metadata("run_v05_confirmatory.py", {
                "split": args.split, "n_boot": 500, "sim_n_knots_qpisa": 30, "sim_max_iter_qpisa": 20,
                "sim_n_knots_ptyr": 18, "sim_max_iter_ptyr": 15, "primary_dd_baseline": "common_no1_6",
                "primary_dd_scale_mode": "sym_qmap",
            }),
            "input_sha256": input_hashes,
            "dev_ref_sha256": dev_ref_sha,
        },
        "sizes": {
            "qpisa_6mer": {"N": int(len(X6)), "C": int(len(np.unique(cl6)))},
            "qpisa_8mer_ge10": {"N": int(len(X8)), "C": int(len(np.unique(cl8)))},
            "ptyrvar_singleY": {"N": int(len(df_k)), "C": int(df_k["cluster_id"].nunique())},
            "ptyrvar_tyrfree": {"N": int(len(df_0)), "C": int(df_0["cluster_id"].nunique())},
        },
        "H1_qpisa_monotone_floor": {},
        "H2_qpisa_dd": {"controls": {}},
        "H3_ptyrvar_monotone_link": {"kinases": {}, "sh2_and_antibody": {}, "tyrfree_controls": {}, "exploratory_dd": {}},
    }

    # --- H1: Like-for-Like Held-Out Monotone-Floor Mirage (3-site & 6-site) ---
    print(f"=== [{args.split}] H1: Like-for-Like Monotone-Floor Mirage (3-site & 6-site) ===", flush=True)
    y_dpp_c = df_q["y_dpp4_common"].values
    y_dpf_c = df_q["y_dpf3_common"].values
    h1_specs = [
        ("Ce_DPF3_3site_clamped_nocov", X3, POS3, np.minimum(y_dpf_c, 0.0), None, 101),
        ("Ce_DPF3_3site_clamped_cov", X3, POS3, np.minimum(y_dpf_c, 0.0), Z6_cov, 102),
        ("Ce_DPF3_6site_clamped_nocov", X6, POS6, np.minimum(y_dpf_c, 0.0), None, 103),
        ("Ce_DPF3_6site_clamped_cov", X6, POS6, np.minimum(y_dpf_c, 0.0), Z6_cov, 104),
        ("Hs_DPP4_3site_clamped_nocov", X3, POS3, np.minimum(y_dpp_c, 0.0), None, 105),
        ("Hs_DPP4_3site_clamped_cov", X3, POS3, np.minimum(y_dpp_c, 0.0), Z6_cov, 106),
        ("Hs_DPP4_6site_clamped_nocov", X6, POS6, np.minimum(y_dpp_c, 0.0), None, 107),
        ("Hs_DPP4_6site_clamped_cov", X6, POS6, np.minimum(y_dpp_c, 0.0), Z6_cov, 108),
    ]
    for lbl, X_h, pos_h, y_h, Z_h, sd in h1_specs:
        cv = pc.eval_continuous_sim_cv(X_h, y_h, cluster_ids=cl6, Z_extra=Z_h, sim_n_knots=30, sim_max_iter=20, seed=sd)
        sc = pc.scan_continuous_sim(X_h, y_h, cluster_ids=cl6, Z_extra=Z_h, sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=sd + 10)
        out["H1_qpisa_monotone_floor"][lbl] = {"cv": cv, "scan": _summarize_scan(sc, pos_h)}
        bd = cv["boot_diff_sim_vs_olspair"]
        print(
            f"  [{lbl:28s}] OLS+P={cv['r2_ols_pair']:.4f} SIM={cv['r2_sim_1d']:.4f} "
            f"(SIM-OLSP={bd['est']:+.4f} {bd['ci95']}) dR2_u={cv['dR2_unif_vs_sim1d']['est']:+.5f} "
            f"h={out['H1_qpisa_monotone_floor'][lbl]['scan']['n_sig_harm']} u={out['H1_qpisa_monotone_floor'][lbl]['scan']['n_sig_unif']}",
            flush=True,
        )

    # --- H2: qPISA 8mer_ge10 Common Baseline sym_qmap Orthologue dd & Controls ---
    print(f"=== [{args.split}] H2: qPISA 8mer_ge10 Common sym_qmap Orthologue dd & Controls ===", flush=True)
    y8_dpp = df_q.loc[mask10, "y_dpp4_common"].values
    y8_dpf = df_q.loc[mask10, "y_dpf3_common"].values
    dd8 = pc.scan_continuous_paired_dd(
        X8, y8_dpp, y8_dpf, cluster_ids=cl8, scale_mode="sym_qmap", n_boot=500, seed=201,
        Z_extra=Z8_cov, sim_n_knots=30, sim_max_iter=20, return_frame=True,
    )
    dd8_sc = _summarize_scan(dd8, POS8)
    drv_test = _eval_driver_sign_concordance(X8, dd8, POS8, frozen_candidates=frozen_candidates)
    out["H2_qpisa_dd"]["primary_8mer_ge10"] = {"scan": dd8_sc, "cv_dd_r2": dd8["cv_dd_r2"]}
    out["H2_qpisa_dd"]["driver_sign_test"] = drv_test
    print(
        f"  [PRIMARY 8mer_ge10 common sym_qmap] h={dd8_sc['n_sig_harm']} sk={dd8_sc['n_sig_skat']} u={dd8_sc['n_sig_unif']} "
        f"dR2_u={dd8['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} {dd8['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
        flush=True,
    )

    dd6 = pc.scan_continuous_paired_dd(
        X6, y_dpp_c, y_dpf_c, cluster_ids=cl6, scale_mode="sym_qmap", n_boot=500, seed=202,
        Z_extra=Z6_cov, sim_n_knots=30, sim_max_iter=20,
    )
    out["H2_qpisa_dd"]["sensitivity_6mer"] = {"scan": _summarize_scan(dd6, POS6), "cv_dd_r2": dd6["cv_dd_r2"]}
    print(
        f"  [SENS    6mer      common sym_qmap] h={out['H2_qpisa_dd']['sensitivity_6mer']['scan']['n_sig_harm']} "
        f"sk={out['H2_qpisa_dd']['sensitivity_6mer']['scan']['n_sig_skat']} "
        f"u={out['H2_qpisa_dd']['sensitivity_6mer']['scan']['n_sig_unif']} "
        f"dR2_u={dd6['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} {dd6['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
        flush=True,
    )

    no_all8 = df_q.loc[mask10, "log2_noenz"].values
    dpp_r = [df_q.loc[mask10, c].values - no_all8 for c in ("dpp4_1", "dpp4_2", "dpp4_3")]
    dpf_r = [df_q.loc[mask10, c].values - no_all8 for c in ("dpf3_1", "dpf3_2", "dpf3_3")]
    ctrl_specs = [
        ("DPP4_r1_vs_r2", dpp_r[0], dpp_r[1], Z8_cov, 211),
        ("DPP4_r2_vs_r3", dpp_r[1], dpp_r[2], Z8_cov, 212),
        ("DPP4_r1_vs_r3", dpp_r[0], dpp_r[2], Z8_cov, 213),
        ("DPF3_r1_vs_r2", dpf_r[0], dpf_r[1], Z8_cov, 214),
        ("DPF3_r2_vs_r3", dpf_r[1], dpf_r[2], Z8_cov, 215),
        ("DPF3_r1_vs_r3", dpf_r[0], dpf_r[2], Z8_cov, 216),
        ("DPP4_r1_vs_T_g15_c010_r2", dpp_r[0], _T_monotone(dpp_r[1], 1.5, 0.10), Z8_cov, 217),
        ("DPF3_r1_vs_T_g15_c010_r2", dpf_r[0], _T_monotone(dpf_r[1], 1.5, 0.10), Z8_cov, 218),
        ("DPP4_r1_vs_r2_to_DPF3_marg", dpp_r[0], _rank_map(dpp_r[1], y8_dpf), Z8_cov, 219),
        ("DPF3_r1_vs_r2_to_DPP4_marg", dpf_r[0], _rank_map(dpf_r[1], y8_dpp), Z8_cov, 220),
        ("noenz_135_vs_246", df_q.loc[mask10, ["no1", "no3", "no5"]].mean(axis=1).values,
         df_q.loc[mask10, ["no2", "no4", "no6"]].mean(axis=1).values, Z8_nonoenz, 221),
    ]
    for lbl, ya, yb, Zw, sd in ctrl_specs:
        rc = pc.scan_continuous_paired_dd(
            X8, ya, yb, cluster_ids=cl8, scale_mode="sym_qmap", n_boot=500, seed=sd,
            Z_extra=Zw, sim_n_knots=30, sim_max_iter=20,
        )
        rsc = _summarize_scan(rc, POS8)
        out["H2_qpisa_dd"]["controls"][lbl] = {"scan": rsc, "cv_dd_r2": rc["cv_dd_r2"]}
        print(
            f"  [CTRL {lbl:27s}] h={rsc['n_sig_harm']} sk={rsc['n_sig_skat']} u={rsc['n_sig_unif']} "
            f"dR2_u={rc['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} {rc['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
            flush=True,
        )

    # --- H3: pTyr-Var Cross-Modality Monotone-Link 1D Gain & Controls ---
    print(f"=== [{args.split}] H3: pTyr-Var Monotone-Link 1D Gain & Controls ===", flush=True)
    kinases = ["c-Src", "Fyn", "Hck", "c-Abl", "AncSZ", "FGFR1", "EPHB1"]
    for idx, kname in enumerate(kinases):
        col = f"log2_{kname}"
        v1 = df_k[col].dropna().values
        v0 = df_0[col].dropna().values
        out["H3_ptyrvar_monotone_link"]["tyrfree_controls"][kname] = {
            "n_1Y": int(len(v1)), "mean_1Y": round(float(np.mean(v1)), 4), "sd_1Y": round(float(np.std(v1)), 4),
            "n_0Y": int(len(v0)), "mean_0Y": round(float(np.mean(v0)), 4), "sd_0Y": round(float(np.std(v0)), 4),
        }
        sub = df_k.loc[np.isfinite(df_k[col].values)]
        Xk = _encode_flank10(sub["Flank10"].tolist())
        yk = sub[col].values.astype(np.float64)
        clk = sub["cluster_id"].values.astype(np.int64)
        cv = pc.eval_continuous_sim_cv(Xk, yk, cluster_ids=clk, sim_n_knots=18, sim_max_iter=15, seed=300 + idx)
        sc = pc.scan_continuous_sim(Xk, yk, cluster_ids=clk, sim_n_knots=18, sim_max_iter=15, n_boot=500, seed=350 + idx)
        out["H3_ptyrvar_monotone_link"]["kinases"][kname] = {"cv": cv, "scan": _summarize_scan(sc, POS10)}
        bd = cv["boot_diff_sim_vs_ols1d"]
        print(
            f"  [Kin {kname:6s}] OLS1D={cv['r2_ols_1d']:.4f} OLSP={cv['r2_ols_pair']:.4f} SIM={cv['r2_sim_1d']:.4f} "
            f"(SIM-OLS1D={bd['est']:+.4f} {bd['ci95']}) u={out['H3_ptyrvar_monotone_link']['kinases'][kname]['scan']['n_sig_unif']}",
            flush=True,
        )

    for idx, sname in enumerate(["c-Src", "SHP2-C", "Grb2", "4G10"]):
        col = f"log2_{sname}"
        sub = df_s.loc[np.isfinite(df_s[col].values)]
        Xs = _encode_flank10(sub["Flank10"].tolist())
        ys = sub[col].values.astype(np.float64)
        cls = sub["cluster_id"].values.astype(np.int64)
        cv = pc.eval_continuous_sim_cv(Xs, ys, cluster_ids=cls, sim_n_knots=18, sim_max_iter=15, seed=400 + idx)
        sc = pc.scan_continuous_sim(Xs, ys, cluster_ids=cls, sim_n_knots=18, sim_max_iter=15, n_boot=500, seed=450 + idx)
        out["H3_ptyrvar_monotone_link"]["sh2_and_antibody"][sname] = {"cv": cv, "scan": _summarize_scan(sc, POS10)}
        bd = cv["boot_diff_sim_vs_ols1d"]
        print(
            f"  [SH2 {sname:6s}] OLS1D={cv['r2_ols_1d']:.4f} SIM={cv['r2_sim_1d']:.4f} "
            f"(SIM-OLS1D={bd['est']:+.4f} {bd['ci95']}) dR2_u={cv['dR2_unif_vs_sim1d']['est']:+.5f} "
            f"u={out['H3_ptyrvar_monotone_link']['sh2_and_antibody'][sname]['scan']['n_sig_unif']}",
            flush=True,
        )

    for idx, (lbl, ca, cb) in enumerate([
        ("c-Src_vs_Fyn", "log2_c-Src", "log2_Fyn"),
        ("FGFR1_vs_FGFR3", "log2_FGFR1", "log2_FGFR3"),
        ("c-Src_vs_FGFR1", "log2_c-Src", "log2_FGFR1"),
    ]):
        valid = np.isfinite(df_k[ca].values) & np.isfinite(df_k[cb].values)
        sub = df_k.loc[valid]
        Xw = _encode_flank10(sub["Flank10"].tolist())
        ddk = pc.scan_continuous_paired_dd(
            Xw, sub[ca].values.astype(np.float64), sub[cb].values.astype(np.float64),
            cluster_ids=sub["cluster_id"].values.astype(np.int64), scale_mode="sym_qmap",
            n_boot=500, min_cell_clusters=10, seed=500 + idx, sim_n_knots=18, sim_max_iter=15,
        )
        out["H3_ptyrvar_monotone_link"]["exploratory_dd"][lbl] = {"scan": _summarize_scan(ddk, POS10), "cv_dd_r2": ddk["cv_dd_r2"]}
        print(
            f"  [Expl dd {lbl:15s}] u={out['H3_ptyrvar_monotone_link']['exploratory_dd'][lbl]['scan']['n_sig_unif']} "
            f"dR2_u={ddk['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} {ddk['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
            flush=True,
        )

    out["elapsed_s"] = round(time.time() - t0, 2)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nDONE run_v05_confirmatory ({args.split}) in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()

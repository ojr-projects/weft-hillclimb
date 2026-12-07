#!/usr/bin/env python3
"""
Step 5 (v0.4): Second-Modality Cross-Enzyme Benchmark on Li & Shah (2023) pTyr-Var (DEV Only).

Covers:
  - Exp 1: Tyr-free negative-control summary across kinases + 15-rep cluster sign-flip calibration (c-Src)
  - Exp 2: Single-enzyme Monotone-Floor Mirage vs post-monotone epistasis across 7 diverse tyrosine kinases
           (c-Src, Fyn, Hck, c-Abl, AncSZ, FGFR1, EPHB1)
  - Exp 3: Non-catalytic SH2 reader domains (c-Src SH2, SHP2-C SH2, Grb2 SH2) + 4G10 antibody control
  - Exp 4: Matched-library kinase-vs-kinase differential epistasis (`dd`, signal_sd & raw)
           (c-Src vs Fyn, FGFR1 vs FGFR3, c-Src vs c-Abl, c-Src vs AncSZ, c-Src vs FGFR1)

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
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc

ROOT = Path(__file__).resolve().parents[4]
PROC_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/processed"
SPLIT_HASH_FILE = ROOT / "workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json"
OUT_JSON = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results/v04_ptyrvar_dev.json"

POS10 = ["P-5", "P-4", "P-3", "P-2", "P-1", "P+1", "P+2", "P+3", "P+4", "P+5"]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_dev_tsv_guarded(tsv_name: str, manifest: Dict) -> pd.DataFrame:
    """Verify SHA256 fail-closed and parse ONLY split == 'DEV' rows via first-line guard."""
    p = PROC_DIR / tsv_name
    exp_hash = manifest["processed_sha256"].get(tsv_name)
    if not exp_hash or _sha256(p) != exp_hash:
        raise RuntimeError(f"SHA256 mismatch on {tsv_name}")
    dev_rows = []
    n_sealed_skipped = 0
    with open(p, "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["split"] != "DEV":  # MANDATORY FIRST-LINE VAULT GUARD
                n_sealed_skipped += 1
                continue
            dev_rows.append(row)
    if n_sealed_skipped == 0 or not dev_rows:
        raise RuntimeError(f"Vault guard sanity check failed on {tsv_name}")
    df = pd.DataFrame(dev_rows)
    df["cluster_id"] = df["cluster_id"].astype(np.int64)
    for col in df.columns:
        if col.startswith("log2_"):
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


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


def _run_single_arm(
    df: pd.DataFrame,
    col: str,
    seed: int,
    sim_n_knots: int = 18,
    sim_max_iter: int = 15,
    n_boot: int = 500,
    min_cell_clusters: int = 10,
) -> Dict:
    valid = np.isfinite(df[col].values)
    sub = df.loc[valid]
    X = _encode_flank10(sub["Flank10"].tolist())
    y = sub[col].values.astype(np.float64)
    cl = sub["cluster_id"].values.astype(np.int64)
    sc = pc.scan_continuous_sim(
        X, y, cluster_ids=cl, sim_n_knots=sim_n_knots, sim_max_iter=sim_max_iter,
        n_boot=n_boot, min_cell_clusters=min_cell_clusters, seed=seed, return_frame=True,
    )
    cv = pc.eval_continuous_sim_cv(
        X, y, cluster_ids=cl, sim_n_knots=sim_n_knots, sim_max_iter=sim_max_iter, seed=seed + 10,
    )
    sc_sum = _summarize_scan(sc, POS10)
    sig_pairs = [tuple(p) for p in sc_sum["sig_pairs"]]
    drivers = (
        pc.extract_continuous_epistasis_drivers(
            X, sc, sig_pairs=sig_pairs, pos_labels=POS10,
            min_cell_clusters=min_cell_clusters, min_obs=12, top_k_cells=6, top_k_axes=4,
        )
        if sig_pairs
        else []
    )
    return {"scan": sc_sum, "cv": cv, "drivers": drivers}


def main() -> None:
    t0 = time.time()
    with open(SPLIT_HASH_FILE, "r") as f:
        manifest = json.load(f)

    df_k = _load_dev_tsv_guarded("ptyrvar_kinases.tsv", manifest)
    df_s = _load_dev_tsv_guarded("ptyrvar_sh2.tsv", manifest)
    df_0 = _load_dev_tsv_guarded("ptyrvar_tyrfree.tsv", manifest)

    out: Dict = {
        "metadata": pc.get_run_metadata("run_v04_ptyrvar_dev.py", {
            "n_boot": 500, "sim_n_knots": 18, "sim_max_iter": 15, "min_cell_clusters": 10, "split": "DEV_ONLY",
        }),
        "sizes": {
            "dev_singleY_N": int(len(df_k)),
            "dev_singleY_C": int(df_k["cluster_id"].nunique()),
            "dev_tyrfree_N": int(len(df_0)),
        },
        "exp1_negative_controls": {},
        "exp2_kinases": {},
        "exp3_sh2_and_antibody": {},
        "exp4_kinase_dd": {},
    }

    # --- EXP 1: Tyr-Free Controls + 15-Rep Cluster Sign-Flip Calibration on c-Src Residuals ---
    print("=== EXP 1: Tyr-Free Controls & 15-Rep Calibration (c-Src) ===", flush=True)
    kinases = ["c-Src", "Fyn", "Hck", "c-Abl", "AncSZ", "FGFR1", "EPHB1"]
    tyrfree_summary = {}
    for name in kinases:
        col = f"log2_{name}"
        v1 = df_k[col].dropna().values
        v0 = df_0[col].dropna().values
        tyrfree_summary[name] = {
            "n_singleY": int(len(v1)),
            "mean_singleY": round(float(np.mean(v1)), 4),
            "sd_singleY": round(float(np.std(v1)), 4),
            "q95_singleY": round(float(np.quantile(v1, 0.95)), 4),
            "n_tyrfree": int(len(v0)),
            "mean_tyrfree": round(float(np.mean(v0)), 4),
            "sd_tyrfree": round(float(np.std(v0)), 4),
            "q95_tyrfree": round(float(np.quantile(v0, 0.95)), 4),
        }
    out["exp1_negative_controls"]["tyrfree_vs_singleY"] = tyrfree_summary

    valid_src = np.isfinite(df_k["log2_c-Src"].values)
    sub_src = df_k.loc[valid_src]
    X_src = _encode_flank10(sub_src["Flank10"].tolist())
    cl_src = sub_src["cluster_id"].values.astype(np.int64)
    sc_src = pc.scan_continuous_sim(
        X_src, sub_src["log2_c-Src"].values.astype(np.float64),
        cluster_ids=cl_src, sim_n_knots=18, sim_max_iter=15,
        n_boot=200, min_cell_clusters=10, seed=500, return_frame=True,
    )
    resid_src = sc_src["frame"]["resid_raw"]
    _, cl_inv = np.unique(cl_src, return_inverse=True)
    C_src = int(cl_inv.max()) + 1
    rng = np.random.default_rng(20261207)
    n_cal = 15
    fp = {"harm": 0, "skat": 0, "unif": 0, "cell361": 0}
    for rep in range(n_cal):
        signs = rng.choice(np.array([-1.0, 1.0]), size=C_src)
        y_null = resid_src * signs[cl_inv]
        sc_n = pc.scan_continuous_sim(
            X_src, y_null, cluster_ids=cl_src, sim_n_knots=18, sim_max_iter=15,
            n_boot=250, min_cell_clusters=10, seed=510 + rep,
        )
        if sc_n["min_p_harm"] <= 0.05:
            fp["harm"] += 1
        if sc_n["min_p_skat"] <= 0.05:
            fp["skat"] += 1
        if sc_n["min_p_unif"] <= 0.05:
            fp["unif"] += 1
        if sc_n["min_p_cell361"] <= 0.05:
            fp["cell361"] += 1
    out["exp1_negative_controls"]["calibration_sign_flip_15rep"] = {**fp, "n_reps": n_cal}
    print(f"  Calibration FP (out of {n_cal}): {fp}", flush=True)

    # --- EXP 2: 7 Tyrosine Kinases Single-Enzyme Epistasis vs Monotone-Floor Mirage ---
    print("=== EXP 2: 7 Tyrosine Kinases (Flank10, nk=18, iter=15) ===", flush=True)
    for idx, name in enumerate(kinases):
        res_k = _run_single_arm(df_k, f"log2_{name}", seed=600 + 20 * idx)
        out["exp2_kinases"][name] = res_k
        cv = res_k["cv"]
        sc = res_k["scan"]
        print(
            f"  [{name:6s}] OLS_1D={cv['r2_ols_1d']:.4f} OLS+Pair={cv['r2_ols_pair']:.4f} "
            f"(dR2_ols={cv['dR2_ols_pair_vs_1d']['est']:+.4f}) | "
            f"SIM_1D={cv['r2_sim_1d']:.4f} Unif={cv['r2_sim_unif']:.4f} "
            f"(dR2_u={cv['dR2_unif_vs_sim1d']['est']:+.5f} {cv['dR2_unif_vs_sim1d']['ci95']}) "
            f"n_sig_u={sc['n_sig_unif']} top={sc['top_unif'][0]['label'] if sc['top_unif'] else '-'}",
            flush=True,
        )

    # --- EXP 3: Non-Catalytic SH2 Reader Domains + 4G10 Antibody Control ---
    print("=== EXP 3: SH2 Domains & 4G10 Antibody Control ===", flush=True)
    for idx, name in enumerate(["c-Src", "SHP2-C", "Grb2", "4G10"]):
        res_s = _run_single_arm(df_s, f"log2_{name}", seed=800 + 20 * idx)
        out["exp3_sh2_and_antibody"][name] = res_s
        cv = res_s["cv"]
        sc = res_s["scan"]
        print(
            f"  [SH2/{name:6s}] OLS+Pair={cv['r2_ols_pair']:.4f} SIM_1D={cv['r2_sim_1d']:.4f} "
            f"dR2_u={cv['dR2_unif_vs_sim1d']['est']:+.5f} {cv['dR2_unif_vs_sim1d']['ci95']} "
            f"n_sig_u={sc['n_sig_unif']}",
            flush=True,
        )

    # --- EXP 4: Kinase-vs-Kinase Differential Epistasis (`dd`) ---
    print("=== EXP 4: Matched-Library Kinase-vs-Kinase `dd` ===", flush=True)
    dd_pairs = [
        ("c-Src_vs_Fyn", "log2_c-Src", "log2_Fyn"),
        ("FGFR1_vs_FGFR3", "log2_FGFR1", "log2_FGFR3"),
        ("c-Src_vs_c-Abl", "log2_c-Src", "log2_c-Abl"),
        ("c-Src_vs_AncSZ", "log2_c-Src", "log2_AncSZ"),
        ("c-Src_vs_FGFR1", "log2_c-Src", "log2_FGFR1"),
    ]
    for p_idx, (label, col_a, col_b) in enumerate(dd_pairs):
        valid = np.isfinite(df_k[col_a].values) & np.isfinite(df_k[col_b].values)
        sub = df_k.loc[valid]
        X_w = _encode_flank10(sub["Flank10"].tolist())
        ya = sub[col_a].values.astype(np.float64)
        yb = sub[col_b].values.astype(np.float64)
        cl_w = sub["cluster_id"].values.astype(np.int64)
        out["exp4_kinase_dd"][label] = {}
        for sm in ("signal_sd", "raw"):
            dd_r = pc.scan_continuous_paired_dd(
                X_w, ya, yb, cluster_ids=cl_w, scale_mode=sm, n_boot=500,
                min_cell_clusters=10, seed=900 + 20 * p_idx + (0 if sm == "signal_sd" else 5),
                sim_n_knots=18, sim_max_iter=15, return_frame=(sm == "signal_sd"),
            )
            sc_sum = _summarize_scan(dd_r, POS10)
            sig_pairs = [tuple(p) for p in sc_sum["sig_pairs"]]
            drivers = (
                pc.extract_continuous_epistasis_drivers(
                    X_w, dd_r, sig_pairs=sig_pairs, pos_labels=POS10,
                    min_cell_clusters=10, min_obs=12, top_k_cells=6, top_k_axes=4,
                )
                if (sm == "signal_sd" and sig_pairs)
                else []
            )
            out["exp4_kinase_dd"][label][sm] = {
                "N": int(len(sub)),
                "C": int(sub["cluster_id"].nunique()),
                "scan": sc_sum,
                "cv_dd_r2": dd_r["cv_dd_r2"],
                "drivers": drivers,
            }
            print(
                f"  [{label:15s} | {sm:9s}] n_sig_u={sc_sum['n_sig_unif']} (min_p={sc_sum['min_p_unif']}) "
                f"dR2_unif={dd_r['cv_dd_r2']['dR2_unif_vs_null']['est']:+.5f} "
                f"{dd_r['cv_dd_r2']['dR2_unif_vs_null']['ci95']}",
                flush=True,
            )

    out["elapsed_s"] = round(time.time() - t0, 2)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE run_v04_ptyrvar_dev in {out['elapsed_s']}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()

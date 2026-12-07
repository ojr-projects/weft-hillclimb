#!/usr/bin/env python3
"""
Step 4: WEFT-PepBind v0.2 DEV-Only Smoke Evaluation across Arm A & Arm B.

Strictly enforces first-line `split == "DEV"` exclusion guard before any sequence,
feature, or outcome enters memory. VAL_DEV and VAULT_FINAL remain sealed.
"""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import csv
import hashlib
import json
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc

ROOT = Path(__file__).resolve().parents[4]
PROC_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/processed"
SPLIT_HASH_FILE = ROOT / "workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json"
OUT_JSON = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results/v02_dev_smoke.json"


def _verify_file_sha256(fname: str, expected_hashes: Dict[str, str]) -> None:
    fpath = PROC_DIR / fname
    h = hashlib.sha256()
    with open(fpath, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    actual = h.hexdigest()
    exp = expected_hashes.get(fname)
    if exp is None or actual != exp:
        raise RuntimeError(f"SHA256 mismatch or missing manifest hash for {fname}: {actual} != {exp}")


def load_dev_tsv(
    fname: str,
    expected_hashes: Dict[str, str],
    seq_col: str,
    window_len: Optional[int] = None,
    min_seq_len: int = 1,
    extra_cols: Tuple[str, ...] = (),
) -> Tuple[np.ndarray, np.ndarray, Dict[str, np.ndarray]]:
    """
    Load ONLY rows with split == 'DEV' (first-line exclusion guard).
    VAL_DEV and VAULT_FINAL rows are skipped immediately and never stored.
    """
    _verify_file_sha256(fname, expected_hashes)
    fpath = PROC_DIR / fname
    seqs: List[str] = []
    cids: List[int] = []
    extras: Dict[str, List[float]] = {c: [] for c in extra_cols}
    n_sealed_skipped = 0

    with open(fpath, "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["split"] != "DEV":  # MANDATORY FIRST-LINE VAULT GUARD
                n_sealed_skipped += 1
                continue
            s = row[seq_col].strip()
            if len(s) < min_seq_len:
                continue
            if window_len is not None:
                s = s[:window_len]
            seqs.append(s)
            cids.append(int(row["cluster_id"]))
            for c in extra_cols:
                extras[c].append(float(row[c]))

    if n_sealed_skipped == 0:
        raise RuntimeError(f"Vault guard sanity check failed on {fname}: expected sealed VAL_DEV/VAULT_FINAL rows!")

    X = np.array([[pc.AA_TO_IDX[ch] for ch in s] for s in seqs], dtype=np.int32)
    cl = np.array(cids, dtype=np.int64)
    ext_arr = {c: np.array(v, dtype=np.float64) for c, v in extras.items()}
    return X, cl, ext_arr


def _summarize_scan(res: Dict, pos_labels: Optional[List[str]] = None, alpha: float = 0.05) -> Dict:
    pairs = res["pairs"]
    def _sig_list(pvals: np.ndarray, stats: np.ndarray) -> List[Dict]:
        out = []
        for idx in np.argsort(pvals):
            if float(pvals[idx]) <= alpha or len(out) < 3:
                i, j = pairs[idx]
                lbl = f"{pos_labels[i]}:{pos_labels[j]}" if pos_labels else f"P{i+1}:P{j+1}"
                out.append({
                    "pair": [int(i), int(j)],
                    "label": lbl,
                    "p_fwer": round(float(pvals[idx]), 5),
                    "stat": round(float(stats[idx]), 3),
                })
            if len(out) >= 12 and float(pvals[idx]) > alpha:
                break
        return out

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
        "top_unif": _sig_list(res["p_unif"], np.maximum(res["t_harm"], res["t_skat"])),
        "top_harm": _sig_list(res["p_harm"], res["t_harm"]),
        "top_skat": _sig_list(res["p_skat"], res["t_skat"]),
        "top_cell361": _sig_list(res["p_cell361"], res["t_cell361"]),
    }


def run_arm_a_single(expected_hashes: Dict[str, str], n_boot: int = 500) -> Dict:
    alleles = [
        ("sarkizova_C1502", "sarkizova_C1502.tsv"),
        ("sarkizova_A0207", "sarkizova_A0207.tsv"),
        ("sarkizova_B4901", "sarkizova_B4901.tsv"),
        ("sarkizova_B1501", "sarkizova_B1501.tsv"),
        ("sarkizova_C1601", "sarkizova_C1601.tsv"),
        ("sarkizova_A0201", "sarkizova_A0201.tsv"),
        ("pxd046825_B4405_WT", "pxd046825_B4405_WT.tsv"),
        ("pxd046825_B4405_TPNKO", "pxd046825_B4405_TPNKO.tsv"),
    ]
    out = {}
    pos9 = [f"P{i}" for i in range(1, 10)]
    for name, fname in alleles:
        t0 = time.time()
        X, cl, _ = load_dev_tsv(fname, expected_hashes, seq_col="sequence")
        n_cl = len(np.unique(cl))
        res_a: Dict = {"N_dev": int(len(X)), "C_dev": int(n_cl), "K": {}}
        for K in (1, 2, 3):
            scan = pc.scan_single_arm_mixk(X, K=K, cluster_ids=cl, cluster_boot=True, n_boot=n_boot, seed=100 + K)
            cv = pc.eval_single_arm_pairwise_cv(X, cluster_ids=cl, K=K, n_folds=5, seed=200 + K)
            res_a["K"][str(K)] = {
                "scan": _summarize_scan(scan, pos_labels=pos9),
                "cv": cv,
            }
        res_a["elapsed_s"] = round(time.time() - t0, 2)
        out[name] = res_a
        k3 = res_a["K"]["3"]
        print(
            f"[Arm A-single {name}] N={len(X)} C={n_cl} | "
            f"K=1 unif_p={res_a['K']['1']['scan']['min_p_unif']:.4f} dPLL_u={res_a['K']['1']['cv']['dPLL_unif_vs_null']['est']:.4f} | "
            f"K=3 unif_p={k3['scan']['min_p_unif']:.4f} n_sig={k3['scan']['n_sig_unif']} "
            f"dPLL_v={k3['cv']['dPLL_vhse_vs_null']['est']:.4f} dPLL_u={k3['cv']['dPLL_unif_vs_null']['est']:.4f} "
            f"dPLL_c={k3['cv']['dPLL_cell361_vs_null']['est']:.4f} ({res_a['elapsed_s']}s)",
            flush=True,
        )
    return out


def run_arm_a_dd(expected_hashes: Dict[str, str], n_boot: int = 500) -> Dict:
    contrasts = [
        ("pxd046825_B4402WT_vs_B4405WT", "pxd046825_B4402WT_vs_B4405WT.tsv"),
        ("pxd046825_B4405WT_vs_B4405TPNKO", "pxd046825_B4405WT_vs_B4405TPNKO.tsv"),
    ]
    out = {}
    pos9 = [f"P{i}" for i in range(1, 10)]
    for name, fname in contrasts:
        t0 = time.time()
        X, cl, ext = load_dev_tsv(fname, expected_hashes, seq_col="sequence", extra_cols=("arm",))
        arm = ext["arm"].astype(np.int32)
        res_c: Dict = {"N_dev": int(len(X)), "C_dev": int(len(np.unique(cl))), "modes": {}}
        for ms_ctrl in (False, True):
            mkey = "ms_ctrl" if ms_ctrl else "raw_arm1d"
            res_c["modes"][mkey] = {}
            for K in (1, 2, 3):
                scan = pc.scan_two_arm_dd_mixk(
                    X, arm, K=K, cluster_ids=cl, cluster_boot=True,
                    include_arm_1d=True, control_ms_comp=ms_ctrl,
                    n_boot=n_boot, seed=300 + 10 * int(ms_ctrl) + K,
                )
                cv = pc.eval_two_arm_dd_cv(
                    X, arm, cluster_ids=cl, K=K, include_arm_1d=True,
                    control_ms_comp=ms_ctrl, n_folds=5, seed=400 + 10 * int(ms_ctrl) + K,
                )
                res_c["modes"][mkey][str(K)] = {
                    "scan": _summarize_scan(scan, pos_labels=pos9),
                    "cv": cv,
                    "pi1_hat": scan["pi1_hat"],
                    "pi0_hat": scan["pi0_hat"],
                }
        res_c["elapsed_s"] = round(time.time() - t0, 2)
        out[name] = res_c
        for mk in ("raw_arm1d", "ms_ctrl"):
            k3 = res_c["modes"][mk]["3"]
            print(
                f"[Arm A-dd {name} {mk}] K=3 unif_p={k3['scan']['min_p_unif']:.4f} "
                f"n_sig={k3['scan']['n_sig_unif']} cell_p={k3['scan']['min_p_cell361']:.4f} "
                f"dLL_v={k3['cv']['dLL_vhse_vs_null']['est']:.5f} dLL_u={k3['cv']['dLL_unif_vs_null']['est']:.5f} "
                f"dLL_c={k3['cv']['dLL_cell361_vs_null']['est']:.5f}",
                flush=True,
            )
    return out


def run_arm_b_qpisa(expected_hashes: Dict[str, str], n_boot: int = 500) -> Dict:
    out: Dict = {}
    pos6 = ["P2", "P1", "P1'", "P2'", "P3'", "P4'"]
    pos8 = ["P2", "P1", "P1'", "P2'", "P3'", "P4'", "P5'", "P6'"]

    # 1. 6-mer window across all len>=6 DEV peptides
    t0 = time.time()
    X6, cl6, ext6 = load_dev_tsv(
        "qpisa_pxd042089.tsv", expected_hashes, seq_col="Sequence",
        window_len=6, min_seq_len=6, extra_cols=("y_dpp4", "y_dpf3"),
    )
    y_dpp4 = ext6["y_dpp4"]
    y_dpf3 = ext6["y_dpf3"]
    w6_res: Dict = {"N_dev": int(len(X6)), "C_dev": int(len(np.unique(cl6))), "targets": {}, "paired_dd": {}}

    for targ_name, y_raw in [("Hs_DPP4_unclipped", y_dpp4),
                             ("Hs_DPP4_qPISA_clip", np.minimum(y_dpp4, 0.0)),
                             ("Ce_DPF3_unclipped", y_dpf3),
                             ("Ce_DPF3_qPISA_clip", np.minimum(y_dpf3, 0.0))]:
        scan = pc.scan_continuous_sim(X6, y_raw, cluster_ids=cl6, stratified_sim=True, cluster_boot=True, n_boot=n_boot, seed=500)
        cv = pc.eval_continuous_sim_cv(X6, y_raw, cluster_ids=cl6, n_folds=5, seed=600)
        w6_res["targets"][targ_name] = {"scan": _summarize_scan(scan, pos_labels=pos6), "cv": cv}
        print(
            f"[Arm B 6mer {targ_name}] N={len(X6)} icc={cv['emp_icc_sim1d']:.4f} N_eff_emp={cv['n_eff_emp_sim1d']} | "
            f"OLS_R2={cv['r2_ols_1d']:.4f}->OLS+P={cv['r2_ols_pair']:.4f} (dR2={cv['dR2_ols_pair_vs_1d']['est']:.4f}) | "
            f"SIM_R2={cv['r2_sim_1d']:.4f}->VHSE={cv['r2_sim_vhse']:.4f}->Unif={cv['r2_sim_unif']:.4f}->Cell={cv['r2_sim_cell361']:.4f} | "
            f"dR2_unif={cv['dR2_unif_vs_sim1d']['est']:.5f} {cv['dR2_unif_vs_sim1d']['ci95']} | "
            f"scan: min_p_unif={scan['min_p_unif']:.4f} n_sig_u={int(np.sum(scan['p_unif']<=0.05))} "
            f"(harm={int(np.sum(scan['p_harm']<=0.05))}, skat={int(np.sum(scan['p_skat']<=0.05))}, cell={int(np.sum(scan['p_cell361']<=0.05))})",
            flush=True,
        )

    for smode in ("raw", "zscore"):
        for clip_lbl, ya, yb in [("unclipped", y_dpp4, y_dpf3), ("qPISA_clip", np.minimum(y_dpp4, 0.0), np.minimum(y_dpf3, 0.0))]:
            k = f"DPP4_vs_DPF3_{clip_lbl}_{smode}"
            dd = pc.scan_continuous_paired_dd(X6, ya, yb, cluster_ids=cl6, scale_mode=smode, n_boot=n_boot, seed=700)
            w6_res["paired_dd"][k] = {"scan": _summarize_scan(dd, pos_labels=pos6), "cv_dd_r2": dd["cv_dd_r2"]}
            print(
                f"[Arm B 6mer dd {k}] min_p_unif={dd['min_p_unif']:.4f} n_sig_u={int(np.sum(dd['p_unif']<=0.05))} "
                f"dR2_v={dd['cv_dd_r2']['dR2_vhse_vs_null']['est']:.5f} dR2_u={dd['cv_dd_r2']['dR2_unif_vs_null']['est']:.5f} "
                f"dR2_c={dd['cv_dd_r2']['dR2_cell361_vs_null']['est']:.5f}",
                flush=True,
            )
    w6_res["elapsed_s"] = round(time.time() - t0, 2)
    out["win6"] = w6_res

    # 2. 8-mer distal sensitivity check (unclipped + paired dd)
    t1 = time.time()
    X8, cl8, ext8 = load_dev_tsv(
        "qpisa_pxd042089.tsv", expected_hashes, seq_col="Sequence",
        window_len=8, min_seq_len=8, extra_cols=("y_dpp4", "y_dpf3"),
    )
    y8_dpp4 = ext8["y_dpp4"]
    y8_dpf3 = ext8["y_dpf3"]
    w8_res: Dict = {"N_dev": int(len(X8)), "C_dev": int(len(np.unique(cl8))), "targets": {}, "paired_dd": {}}
    for targ_name, y_raw in [("Hs_DPP4_unclipped", y8_dpp4), ("Ce_DPF3_unclipped", y8_dpf3)]:
        scan = pc.scan_continuous_sim(X8, y_raw, cluster_ids=cl8, stratified_sim=True, cluster_boot=True, n_boot=n_boot, seed=800)
        cv = pc.eval_continuous_sim_cv(X8, y_raw, cluster_ids=cl8, n_folds=5, seed=850)
        w8_res["targets"][targ_name] = {"scan": _summarize_scan(scan, pos_labels=pos8), "cv": cv}
        print(
            f"[Arm B 8mer {targ_name}] N={len(X8)} SIM_R2={cv['r2_sim_1d']:.4f}->Unif={cv['r2_sim_unif']:.4f} "
            f"dR2_unif={cv['dR2_unif_vs_sim1d']['est']:.5f} {cv['dR2_unif_vs_sim1d']['ci95']} | "
            f"scan n_sig_u={int(np.sum(scan['p_unif']<=0.05))} min_p_u={scan['min_p_unif']:.4f}",
            flush=True,
        )
    for smode in ("raw", "zscore"):
        dd8 = pc.scan_continuous_paired_dd(X8, y8_dpp4, y8_dpf3, cluster_ids=cl8, scale_mode=smode, n_boot=n_boot, seed=900)
        w8_res["paired_dd"][f"DPP4_vs_DPF3_unclipped_{smode}"] = {
            "scan": _summarize_scan(dd8, pos_labels=pos8),
            "cv_dd_r2": dd8["cv_dd_r2"],
        }
        print(
            f"[Arm B 8mer dd {smode}] n_sig_u={int(np.sum(dd8['p_unif']<=0.05))} min_p_u={dd8['min_p_unif']:.4f} "
            f"dR2_u={dd8['cv_dd_r2']['dR2_unif_vs_null']['est']:.5f}",
            flush=True,
        )
    w8_res["elapsed_s"] = round(time.time() - t1, 2)
    out["win8"] = w8_res
    return out


def main() -> None:
    t_all = time.time()
    with open(SPLIT_HASH_FILE, "r") as f:
        manifest = json.load(f)
    expected_hashes = manifest["processed_sha256"]

    results = {
        "metadata": pc.get_run_metadata("run_v02_dev_smoke.py", {"n_boot": 500, "split": "DEV_ONLY"}),
        "arm_b_qpisa": run_arm_b_qpisa(expected_hashes, n_boot=500),
        "arm_a_dd": run_arm_a_dd(expected_hashes, n_boot=500),
        "arm_a_single": run_arm_a_single(expected_hashes, n_boot=500),
    }
    results["total_elapsed_s"] = round(time.time() - t_all, 2)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"ALL v0.2 DEV SMOKE COMPLETED in {results['total_elapsed_s']}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
DEV-Only Pre-Noise Monotone/Hard-Censoring Null Family (`T16-S11`, `T16-S14` #4).

Commits and reproduces the 8-member real-data link-before-noise null family at locked
runner settings (30 knots, 20 iterations, 500 bootstraps) on `8mer_ge10` `common` `sym_qmap` (`DEV` only):
  Arm A = single replicate (r1 or r3).
  Arm B = mean of the other two replicates of the SAME enzyme, transformed (or hard-clamped
          via min(., median)) BEFORE adding real single-replicate noise `(r1 - r2)/sqrt(2)` from
          the other enzyme's channels.

Strictly DEV only (`split == "DEV"` guard + fail-closed SHA256).
Saves: `workspaces/tier2_lab/16_weft_pepbind/results/v06_dev_pre_noise_nulls.json`.
"""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import json
import sys
import time
from pathlib import Path
from typing import Dict

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc
from run_v05_confirmatory import (
    POS8,
    SPLIT_HASH_FILE,
    _T_monotone,
    _encode_win,
    _rank_map,
    _summarize_scan,
    _verify_all_input_hashes,
    build_qpisa_covariates,
    load_qpisa_split_with_replicates,
)

ROOT = Path(__file__).resolve().parents[4]
OUT_JSON = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results/v06_dev_pre_noise_nulls.json"


def main() -> None:
    t0 = time.time()
    with open(SPLIT_HASH_FILE, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    input_hashes = _verify_all_input_hashes(manifest)

    df_q = load_qpisa_split_with_replicates("DEV", manifest)
    mask10 = df_q["Sequence"].str.len().values >= 10
    seqs10 = df_q.loc[mask10, "Sequence"].tolist()
    X8 = _encode_win(seqs10, 8)
    cl8 = df_q.loc[mask10, "cluster_id"].values.astype(np.int64)
    Z8_cov = build_qpisa_covariates(seqs10, df_q.loc[mask10, "log2_noenz"].values)

    no_all = df_q.loc[mask10, "log2_noenz"].values
    dpp_r = [df_q.loc[mask10, c].values - no_all for c in ("dpp4_1", "dpp4_2", "dpp4_3")]
    dpf_r = [df_q.loc[mask10, c].values - no_all for c in ("dpf3_1", "dpf3_2", "dpf3_3")]
    y8_dpp = df_q.loc[mask10, "y_dpp4_common"].values
    y8_dpf = df_q.loc[mask10, "y_dpf3_common"].values

    s23_dpp = 0.5 * (dpp_r[1] + dpp_r[2])
    s12_dpp = 0.5 * (dpp_r[0] + dpp_r[1])
    s23_dpf = 0.5 * (dpf_r[1] + dpf_r[2])
    s12_dpf = 0.5 * (dpf_r[0] + dpf_r[1])
    noise_dpf = (dpf_r[0] - dpf_r[1]) / np.sqrt(2.0)
    noise_dpp = (dpp_r[0] - dpp_r[1]) / np.sqrt(2.0)

    specs = [
        ("DPP4_r1_vs_s23_plus_noise", dpp_r[0], s23_dpp + noise_dpf, 901),
        ("DPP4_r1_vs_s23_to_DPF3_plus_noise", dpp_r[0], _rank_map(s23_dpp, y8_dpf) + noise_dpf, 902),
        ("DPP4_r1_vs_T_g05_c010_s23_plus_noise", dpp_r[0], _T_monotone(s23_dpp, 0.5, 0.10) + noise_dpf, 903),
        ("DPP4_r1_vs_T_g15_c010_s23_plus_noise", dpp_r[0], _T_monotone(s23_dpp, 1.5, 0.10) + noise_dpf, 904),
        ("DPP4_r1_vs_min_med_s23_plus_noise", dpp_r[0], np.minimum(s23_dpp, float(np.median(s23_dpp))) + noise_dpf, 905),
        ("DPF3_r1_vs_s23_to_DPP4_plus_noise", dpf_r[0], _rank_map(s23_dpf, y8_dpp) + noise_dpp, 906),
        ("DPP4_r3_vs_s12_to_DPF3_plus_noise", dpp_r[2], _rank_map(s12_dpp, y8_dpf) + noise_dpf, 907),
        ("DPF3_r3_vs_s12_to_DPP4_plus_noise", dpf_r[2], _rank_map(s12_dpf, y8_dpp) + noise_dpp, 908),
    ]

    null_results: Dict = {}
    for lbl, ya, yb, sd in specs:
        res = pc.scan_continuous_paired_dd(
            X8, ya, yb, cluster_ids=cl8, scale_mode="sym_qmap", n_boot=500, seed=sd,
            Z_extra=Z8_cov, sim_n_knots=30, sim_max_iter=20,
        )
        sc = _summarize_scan(res, POS8)
        dr = res["cv_dd_r2"]["dR2_unif_vs_null"]
        null_results[lbl] = {"scan": sc, "cv_dd_r2": res["cv_dd_r2"]}
        print(
            f"  [PRE-NOISE {lbl:38s}] h={sc['n_sig_harm']} sk={sc['n_sig_skat']} u={sc['n_sig_unif']} "
            f"dR2={dr['est']:+.5f} {dr['ci95']}",
            flush=True,
        )

    real_r1 = pc.scan_continuous_paired_dd(
        X8, dpp_r[0], dpf_r[0], cluster_ids=cl8, scale_mode="sym_qmap", n_boot=500, seed=999,
        Z_extra=Z8_cov, sim_n_knots=30, sim_max_iter=20,
    )
    real_sc = _summarize_scan(real_r1, POS8)
    real_dr = real_r1["cv_dd_r2"]["dR2_unif_vs_null"]
    print(
        f"  [REAL SINGLE-REP DPP4_r1_vs_DPF3_r1         ] h={real_sc['n_sig_harm']} sk={real_sc['n_sig_skat']} u={real_sc['n_sig_unif']} "
        f"dR2={real_dr['est']:+.5f} {real_dr['ci95']}",
        flush=True,
    )

    max_null_dr2 = max(float(v["cv_dd_r2"]["dR2_unif_vs_null"]["est"]) for v in null_results.values())
    max_null_ub = max(float(v["cv_dd_r2"]["dR2_unif_vs_null"]["ci95"][1]) for v in null_results.values())
    n_null_unif_hits = sum(1 for v in null_results.values() if v["scan"]["n_sig_unif"] > 0)
    n_null_ci_gt0 = sum(1 for v in null_results.values() if v["cv_dd_r2"]["dR2_unif_vs_null"]["ci95"][0] > 0.0)

    out = {
        "metadata": {
            **pc.get_run_metadata("run_v06_dev_pre_noise_nulls.py", {
                "split": "DEV_ONLY", "window": "8mer_ge10", "baseline": "common_no1_6",
                "scale_mode": "sym_qmap", "sim_n_knots": 30, "sim_max_iter": 20, "n_boot": 500,
            }),
            "input_sha256": input_hashes,
        },
        "sizes": {"N": int(len(X8)), "C": int(len(np.unique(cl8)))},
        "noise_sd": {"dpf_12": round(float(np.std(noise_dpf)), 4), "dpp_12": round(float(np.std(noise_dpp)), 4)},
        "pre_noise_nulls_8": null_results,
        "real_single_rep_DPP4_r1_vs_DPF3_r1": {"scan": real_sc, "cv_dd_r2": real_r1["cv_dd_r2"]},
        "summary": {
            "n_nulls": len(null_results),
            "n_null_unif_hits": n_null_unif_hits,
            "n_null_dR2_ci_gt0": n_null_ci_gt0,
            "max_null_dR2_unif": round(max_null_dr2, 5),
            "max_null_ci95_upper": round(max_null_ub, 5),
            "real_single_rep_dR2_unif": round(float(real_dr["est"]), 5),
            "real_single_rep_ci95_lower": round(float(real_dr["ci95"][0]), 5),
            "real_lb_exceeds_max_null_ub": bool(float(real_dr["ci95"][0]) > max_null_ub),
        },
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"DONE run_v06_dev_pre_noise_nulls in {out['elapsed_s']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()

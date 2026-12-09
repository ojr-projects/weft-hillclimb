#!/usr/bin/env python3
"""
DEV+VAL_DEV Conservative Power Estimation at Exact VAULT_FINAL Evaluation Sizes (`T16-S14` #3).

Strictly `DEV` + `VAL_DEV` ONLY (`VAULT_FINAL` is NEVER read!).
Draws `n_draws=20` disjoint cluster partitions from pooled `DEV + VAL_DEV`:
  - qPISA evaluation subset: `C_ev = 1,564` clusters (`VAULT_FINAL` = 5,933 - 4,369 = 1,564),
    training pooled H1 on the remaining 2,805 clusters (conservative vs. full 4,369 train pool).
  - pTyr-Var evaluation subset: `C_ev = 537` clusters (`VAULT_FINAL` = 1,918 - 1,381 = 537),
    training pooled H3 on the remaining 844 clusters (conservative vs. full 1,381 train pool).
  - Tyr-free evaluation subset: `C_ev = 72` clusters (`VAULT_FINAL` = 264 - 192 = 72).

Estimates empirical power for EVERY single pre-registered gate in `VAULT_FINAL_PREREGISTRATION.md`.
Saves: `workspaces/tier2_lab/16_weft_pepbind/results/v06_vault_power.json`.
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
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc
from run_v05_confirmatory import (
    SPLIT_HASH_FILE,
    _T_monotone,
    _encode_flank10,
    _encode_win,
    _rank_map,
    _verify_all_input_hashes,
    build_qpisa_covariates,
    load_ptyrvar_split_guarded,
    load_qpisa_split_with_replicates,
)

ROOT = Path(__file__).resolve().parents[4]
OUT_JSON = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results/v06_vault_power.json"

C_QPISA_VAULT = 1564      # 5,933 - (2,773 + 1,596)
C_PTYR_VAULT = 537        # 1,918 - (883 + 498)
C_TYRFREE_VAULT = 72      # 264 - (119 + 73)


def main() -> None:
    t0 = time.time()
    n_draws = 20
    rng = np.random.default_rng(20261209)

    with open(SPLIT_HASH_FILE, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    input_hashes = _verify_all_input_hashes(manifest)

    # Strictly load DEV + VAL_DEV only
    df_q = pd.concat([
        load_qpisa_split_with_replicates("DEV", manifest),
        load_qpisa_split_with_replicates("VAL_DEV", manifest),
    ], ignore_index=True)
    df_k = pd.concat([
        load_ptyrvar_split_guarded("ptyrvar_kinases.tsv", "DEV", manifest),
        load_ptyrvar_split_guarded("ptyrvar_kinases.tsv", "VAL_DEV", manifest),
    ], ignore_index=True)
    df_0 = pd.concat([
        load_ptyrvar_split_guarded("ptyrvar_tyrfree.tsv", "DEV", manifest),
        load_ptyrvar_split_guarded("ptyrvar_tyrfree.tsv", "VAL_DEV", manifest),
    ], ignore_index=True)

    seqs_q = df_q["Sequence"].tolist()
    X6_q = _encode_win(seqs_q, 6)
    X3_q = X6_q[:, :3]
    cl_q = df_q["cluster_id"].values.astype(np.int64)
    uq_q = np.unique(cl_q)
    Z6_cov_q = build_qpisa_covariates(seqs_q, df_q["log2_noenz"].values)
    y_dpf_cl = np.minimum(df_q["y_dpf3_common"].values, 0.0)
    y_dpp_cl = np.minimum(df_q["y_dpp4_common"].values, 0.0)

    mask10 = df_q["Sequence"].str.len().values >= 10
    seqs_8 = df_q.loc[mask10, "Sequence"].tolist()
    X8_all = _encode_win(seqs_8, 8)
    cl8_all = df_q.loc[mask10, "cluster_id"].values.astype(np.int64)
    Z8_cov_all = build_qpisa_covariates(seqs_8, df_q.loc[mask10, "log2_noenz"].values)
    no8 = df_q.loc[mask10, "log2_noenz"].values
    dpp8_r1 = df_q.loc[mask10, "dpp4_1"].values - no8
    dpp8_r2 = df_q.loc[mask10, "dpp4_2"].values - no8
    dpf8_r1 = df_q.loc[mask10, "dpf3_1"].values - no8
    dpf8_r2 = df_q.loc[mask10, "dpf3_2"].values - no8
    y8_dpp = df_q.loc[mask10, "y_dpp4_common"].values
    y8_dpf = df_q.loc[mask10, "y_dpf3_common"].values

    uq_k = df_k["cluster_id"].unique()
    uq_0 = df_0["cluster_id"].unique()
    active4 = ["c-Src", "Fyn", "Hck", "FGFR1"]
    all7 = ["c-Src", "Fyn", "Hck", "c-Abl", "AncSZ", "FGFR1", "EPHB1"]

    h1_item1_cnts = {"Ce_DPF3_3site_cov": 0, "Ce_DPF3_6site_cov": 0, "Hs_DPP4_6site_cov": 0, "all3_joint": 0}
    h1_item2_cnts = {"Ce_DPF3_3site_cov_lt_0_015": 0, "Ce_DPF3_6site_cov_lt_0_015": 0, "both_joint": 0}
    h2_cnts = {"item1_ci_gt0": 0, "item2_gt_3ctrls": 0, "item1_and_item2_joint": 0}
    h2_dr2_vals = []
    h3_kin_ci = {k: 0 for k in all7}
    h3_kin_pos = {k: 0 for k in all7}
    h3_act4_means = []
    h3_pass_mean02_2pos_1ci = 0
    h3_pass_mean02_3pos_2ci = 0
    h3_pass_mean03_3pos_1ci = 0
    h3_tyrfree_act4_cnt = 0

    for d in range(n_draws):
        # 1. qPISA partition
        ev_cl_q = set(rng.choice(uq_q, size=C_QPISA_VAULT, replace=False).tolist())
        m6_ev = np.array([c in ev_cl_q for c in cl_q], dtype=bool)
        m6_tr = ~m6_ev

        r_dpf3 = pc.eval_out_of_split_sim(
            X3_q[m6_tr], y_dpf_cl[m6_tr], cl_q[m6_tr], X3_q[m6_ev], y_dpf_cl[m6_ev], cl_q[m6_ev],
            Z_extra_tr=Z6_cov_q[m6_tr], Z_extra_te=Z6_cov_q[m6_ev], sim_n_knots=24, sim_max_iter=15, n_boot_ci=200, seed=100 + d,
        )
        r_dpf6 = pc.eval_out_of_split_sim(
            X6_q[m6_tr], y_dpf_cl[m6_tr], cl_q[m6_tr], X6_q[m6_ev], y_dpf_cl[m6_ev], cl_q[m6_ev],
            Z_extra_tr=Z6_cov_q[m6_tr], Z_extra_te=Z6_cov_q[m6_ev], sim_n_knots=24, sim_max_iter=15, n_boot_ci=200, seed=200 + d,
        )
        r_dpp6 = pc.eval_out_of_split_sim(
            X6_q[m6_tr], y_dpp_cl[m6_tr], cl_q[m6_tr], X6_q[m6_ev], y_dpp_cl[m6_ev], cl_q[m6_ev],
            Z_extra_tr=Z6_cov_q[m6_tr], Z_extra_te=Z6_cov_q[m6_ev], sim_n_knots=24, sim_max_iter=15, n_boot_ci=200, seed=300 + d,
        )
        ok_3 = r_dpf3["boot_diff_sim_vs_olspair"]["ci95"][0] > 0.0
        ok_6 = r_dpf6["boot_diff_sim_vs_olspair"]["ci95"][0] > 0.0
        ok_d = r_dpp6["boot_diff_sim_vs_olspair"]["ci95"][0] > 0.0
        if ok_3: h1_item1_cnts["Ce_DPF3_3site_cov"] += 1
        if ok_6: h1_item1_cnts["Ce_DPF3_6site_cov"] += 1
        if ok_d: h1_item1_cnts["Hs_DPP4_6site_cov"] += 1
        if ok_3 and ok_6 and ok_d: h1_item1_cnts["all3_joint"] += 1

        cv_3s = pc.eval_continuous_sim_cv(X3_q[m6_ev], y_dpf_cl[m6_ev], cluster_ids=cl_q[m6_ev], Z_extra=Z6_cov_q[m6_ev], sim_n_knots=24, sim_max_iter=15, n_boot_ci=200, seed=400 + d)
        cv_6s = pc.eval_continuous_sim_cv(X6_q[m6_ev], y_dpf_cl[m6_ev], cluster_ids=cl_q[m6_ev], Z_extra=Z6_cov_q[m6_ev], sim_n_knots=24, sim_max_iter=15, n_boot_ci=200, seed=500 + d)
        ok_r3 = cv_3s["dR2_unif_vs_sim1d"]["est"] < 0.015
        ok_r6 = cv_6s["dR2_unif_vs_sim1d"]["est"] < 0.015
        if ok_r3: h1_item2_cnts["Ce_DPF3_3site_cov_lt_0_015"] += 1
        if ok_r6: h1_item2_cnts["Ce_DPF3_6site_cov_lt_0_015"] += 1
        if ok_r3 and ok_r6: h1_item2_cnts["both_joint"] += 1

        # 2. H2-Primary + 3 representative controls at VAULT_FINAL C_ev = 1,564
        m8_ev = np.array([c in ev_cl_q for c in cl8_all], dtype=bool)
        dd_prim = pc.scan_continuous_paired_dd(
            X8_all[m8_ev], y8_dpp[m8_ev], y8_dpf[m8_ev], cluster_ids=cl8_all[m8_ev], scale_mode="sym_qmap",
            n_boot=200, seed=600 + d, Z_extra=Z8_cov_all[m8_ev], sim_n_knots=24, sim_max_iter=15,
        )
        p_dr2 = dd_prim["cv_dd_r2"]["dR2_unif_vs_null"]
        h2_dr2_vals.append(round(float(p_dr2["est"]), 5))
        c_vals = []
        for c_idx, (ya_c, yb_c) in enumerate([
            (dpp8_r1[m8_ev], dpp8_r2[m8_ev]),
            (dpf8_r1[m8_ev], _T_monotone(dpf8_r2[m8_ev], 1.5, 0.10)),
            (dpp8_r1[m8_ev], _rank_map(dpp8_r2[m8_ev], y8_dpf[m8_ev])),
        ]):
            rc = pc.scan_continuous_paired_dd(
                X8_all[m8_ev], ya_c, yb_c, cluster_ids=cl8_all[m8_ev], scale_mode="sym_qmap",
                n_boot=200, seed=700 + 10 * d + c_idx, Z_extra=Z8_cov_all[m8_ev], sim_n_knots=24, sim_max_iter=15,
            )
            c_vals.append(float(rc["cv_dd_r2"]["dR2_unif_vs_null"]["est"]))
        ok_h2_i1 = p_dr2["ci95"][0] > 0.0
        ok_h2_i2 = float(p_dr2["est"]) > max(c_vals)
        if ok_h2_i1: h2_cnts["item1_ci_gt0"] += 1
        if ok_h2_i2: h2_cnts["item2_gt_3ctrls"] += 1
        if ok_h2_i1 and ok_h2_i2: h2_cnts["item1_and_item2_joint"] += 1

        # 3. pTyr-Var pooled partition (C_ev = 537)
        ev_cl_k = set(rng.choice(uq_k, size=C_PTYR_VAULT, replace=False).tolist())
        mk_ev = df_k["cluster_id"].isin(ev_cl_k).values
        mk_tr = ~mk_ev
        ev_cl_0 = set(rng.choice(uq_0, size=C_TYRFREE_VAULT, replace=False).tolist())
        df0_ev = df_0.loc[df_0["cluster_id"].isin(ev_cl_0).values]

        diffs_a4 = []
        n_pos_a4 = 0
        n_ci_a4 = 0
        tf_ok = True
        for ki, kname in enumerate(all7):
            col = f"log2_{kname}"
            sk_tr = df_k.loc[mk_tr & np.isfinite(df_k[col].values)]
            sk_ev = df_k.loc[mk_ev & np.isfinite(df_k[col].values)]
            r_k = pc.eval_out_of_split_sim(
                _encode_flank10(sk_tr["Flank10"].tolist()), sk_tr[col].values.astype(np.float64), sk_tr["cluster_id"].values.astype(np.int64),
                _encode_flank10(sk_ev["Flank10"].tolist()), sk_ev[col].values.astype(np.float64), sk_ev["cluster_id"].values.astype(np.int64),
                sim_n_knots=18, sim_max_iter=15, n_boot_ci=200, seed=800 + 10 * d + ki,
            )
            bd_k = r_k["boot_diff_sim_vs_ols1d"]
            if bd_k["est"] > 0.0: h3_kin_pos[kname] += 1
            if bd_k["ci95"][0] > 0.0: h3_kin_ci[kname] += 1
            if kname in active4:
                diffs_a4.append(float(bd_k["est"]))
                if bd_k["est"] > 0.0: n_pos_a4 += 1
                if bd_k["ci95"][0] > 0.0: n_ci_a4 += 1
                v1, v0 = sk_ev[col].values, df0_ev[col].dropna().values
                if not (float(np.mean(v0)) < float(np.mean(v1)) and float(np.std(v0)) < float(np.std(v1))):
                    tf_ok = False
        m_a4 = float(np.mean(diffs_a4))
        h3_act4_means.append(round(m_a4, 5))
        if m_a4 > 0.02 and n_pos_a4 >= 2 and n_ci_a4 >= 1:
            h3_pass_mean02_2pos_1ci += 1
        if m_a4 > 0.02 and n_pos_a4 >= 3 and n_ci_a4 >= 2:
            h3_pass_mean02_3pos_2ci += 1
        if m_a4 > 0.03 and n_pos_a4 >= 3 and n_ci_a4 >= 1:
            h3_pass_mean03_3pos_1ci += 1
        if tf_ok:
            h3_tyrfree_act4_cnt += 1

        print(f"  [Draw {d+1:2d}/{n_draws}] H1_joint={ok_3 and ok_6 and ok_d} | H2_dR2={p_dr2['est']:+.4f} (i1&i2={ok_h2_i1 and ok_h2_i2}) | H3_a4_mean={m_a4:+.4f} (pos={n_pos_a4}/4, ci={n_ci_a4}/4)", flush=True)

    out = {
        "metadata": {
            **pc.get_run_metadata("run_v06_vault_power.py", {
                "source_splits": ["DEV", "VAL_DEV"], "n_draws": n_draws,
                "C_qpisa_eval": C_QPISA_VAULT, "C_ptyr_eval": C_PTYR_VAULT, "C_tyrfree_eval": C_TYRFREE_VAULT,
            }),
            "input_sha256": input_hashes,
        },
        "H1_power": {
            "item1_rates": {k: round(v / n_draws, 3) for k, v in h1_item1_cnts.items()},
            "item2_rates": {k: round(v / n_draws, 3) for k, v in h1_item2_cnts.items()},
        },
        "H2_primary_power": {
            "rates": {k: round(v / n_draws, 3) for k, v in h2_cnts.items()},
            "dR2_ests": h2_dr2_vals,
            "dR2_median": round(float(np.median(h2_dr2_vals)), 5),
        },
        "H3_pooled_power": {
            "active4_kinases": active4,
            "active4_mean_ests": h3_act4_means,
            "active4_median_of_means": round(float(np.median(h3_act4_means)), 5),
            "per_kinase_pos_rate": {k: round(v / n_draws, 3) for k, v in h3_kin_pos.items()},
            "per_kinase_ci_gt0_rate": {k: round(v / n_draws, 3) for k, v in h3_kin_ci.items()},
            "rule_mean_gt_0_02_pos_ge2_ci_ge1": round(h3_pass_mean02_2pos_1ci / n_draws, 3),
            "rule_mean_gt_0_02_pos_ge3_ci_ge2": round(h3_pass_mean02_3pos_2ci / n_draws, 3),
            "rule_mean_gt_0_03_pos_ge3_ci_ge1": round(h3_pass_mean03_3pos_1ci / n_draws, 3),
            "tyrfree_active4_rate": round(h3_tyrfree_act4_cnt / n_draws, 3),
        },
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nDONE run_v06_vault_power in {out['elapsed_s']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Step 3 (v0.5): Exhaustive DEV S1/S2 Link-Matched Null Family, 9 Single-Replicate Orthologues,
and 20-Draw Cluster-Subsampling Power Analysis at VAL_DEV Size.

Strictly DEV only (`split == "DEV"` guard + fail-closed SHA256).
Uses `common` (`log2_noenz = mean(no1..6)`) baseline + `scale_mode="sym_qmap"` throughout.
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
from typing import Dict, List, Tuple

import numpy as np
import scipy.stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc
from run_v05_confirmatory import (
    POS6,
    POS8,
    POS10,
    SPLIT_HASH_FILE,
    _T_monotone,
    _encode_flank10,
    _encode_win,
    _rank_map,
    _summarize_scan,
    _verify_all_input_hashes,
    build_qpisa_covariates,
    load_ptyrvar_split_guarded,
    load_qpisa_split_with_replicates,
)

ROOT = Path(__file__).resolve().parents[4]
OUT_JSON = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results/v05_s1_null_family_dev.json"


def _run_family_for_window(
    label: str,
    X: np.ndarray,
    cl: np.ndarray,
    Z_cov: np.ndarray,
    Z_nonoenz: np.ndarray,
    pos_labels: List[str],
    dpp_reps: List[np.ndarray],
    dpf_reps: List[np.ndarray],
    y_dpp_mean: np.ndarray,
    y_dpf_mean: np.ndarray,
    no_123: np.ndarray,
    no_456: np.ndarray,
    no_135: np.ndarray,
    no_246: np.ndarray,
    sim_n_knots: int = 25,
    sim_max_iter: int = 15,
    n_boot: int = 500,
) -> Dict:
    out: Dict = {"direct_replicates": {}, "marginal_mapped_nulls": {}, "parametric_transform_nulls": {}, "no_enzyme_controls": {}, "orthologue_9pairs": {}, "orthologue_mean": {}}

    def _eval_dd(ya, yb, Z_use, sd):
        r = pc.scan_continuous_paired_dd(
            X, ya, yb, cluster_ids=cl, scale_mode="sym_qmap", n_boot=n_boot,
            seed=sd, Z_extra=Z_use, sim_n_knots=sim_n_knots, sim_max_iter=sim_max_iter,
        )
        sc = _summarize_scan(r, pos_labels)
        return {"scan": sc, "cv_dd_r2": r["cv_dd_r2"]}

    # 1. Direct within-enzyme replicate nulls (6)
    for i, j in ((0, 1), (1, 2), (0, 2)):
        k1 = f"DPP4_r{i+1}_vs_r{j+1}"
        out["direct_replicates"][k1] = _eval_dd(dpp_reps[i], dpp_reps[j], Z_cov, 100 + 10 * i + j)
        k2 = f"DPF3_r{i+1}_vs_r{j+1}"
        out["direct_replicates"][k2] = _eval_dd(dpf_reps[i], dpf_reps[j], Z_cov, 200 + 10 * i + j)

    # 2. All 12 ordered link-matched marginal-mapped replicate nulls
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            ka = f"DPP4_r{i+1}_vs_r{j+1}_to_DPF3"
            out["marginal_mapped_nulls"][ka] = _eval_dd(dpp_reps[i], _rank_map(dpp_reps[j], y_dpf_mean), Z_cov, 300 + 10 * i + j)
            kb = f"DPF3_r{i+1}_vs_r{j+1}_to_DPP4"
            out["marginal_mapped_nulls"][kb] = _eval_dd(dpf_reps[i], _rank_map(dpf_reps[j], y_dpp_mean), Z_cov, 400 + 10 * i + j)

    # 3. 6 parametric monotone transform + hard-ceiling nulls
    param_specs = [
        ("DPP4_r1_vs_T_g10_c025_r2", dpp_reps[0], _T_monotone(dpp_reps[1], 1.0, 0.25), 501),
        ("DPP4_r1_vs_T_g15_c010_r2", dpp_reps[0], _T_monotone(dpp_reps[1], 1.5, 0.10), 502),
        ("DPP4_r1_vs_min_med_r2", dpp_reps[0], np.minimum(dpp_reps[1], float(np.median(dpp_reps[1]))), 503),
        ("DPF3_r1_vs_T_g10_c025_r2", dpf_reps[0], _T_monotone(dpf_reps[1], 1.0, 0.25), 504),
        ("DPF3_r1_vs_T_g15_c010_r2", dpf_reps[0], _T_monotone(dpf_reps[1], 1.5, 0.10), 505),
        ("DPF3_r1_vs_min_med_r2", dpf_reps[0], np.minimum(dpf_reps[1], float(np.median(dpf_reps[1]))), 506),
    ]
    for lbl, ya, yb, sd in param_specs:
        out["parametric_transform_nulls"][lbl] = _eval_dd(ya, yb, Z_cov, sd)

    # 4. No-enzyme controls (both single-arm diff & dd sym_qmap with Z_nonoenz)
    for lbl, ya, yb, sd in [
        ("no123_vs_no456", no_123, no_456, 601),
        ("no135_vs_no246", no_135, no_246, 602),
    ]:
        sc_1 = pc.scan_continuous_sim(X, ya - yb, cluster_ids=cl, Z_extra=Z_nonoenz, sim_n_knots=sim_n_knots, sim_max_iter=sim_max_iter, n_boot=n_boot, seed=sd)
        cv_1 = pc.eval_continuous_sim_cv(X, ya - yb, cluster_ids=cl, Z_extra=Z_nonoenz, sim_n_knots=sim_n_knots, sim_max_iter=sim_max_iter, seed=sd + 10)
        dd_n = _eval_dd(ya, yb, Z_nonoenz, sd + 20)
        out["no_enzyme_controls"][lbl] = {
            "single_arm_diff": {"scan": _summarize_scan(sc_1, pos_labels), "cv": cv_1},
            "dd_sym_qmap": dd_n,
        }

    # 5. All 9 single-replicate orthologue pairs + mean DPP4 vs DPF3
    for i in range(3):
        for j in range(3):
            ko = f"DPP4_r{i+1}_vs_DPF3_r{j+1}"
            out["orthologue_9pairs"][ko] = _eval_dd(dpp_reps[i], dpf_reps[j], Z_cov, 700 + 10 * i + j)
    out["orthologue_mean"] = _eval_dd(y_dpp_mean, y_dpf_mean, Z_cov, 799)

    # Aggregate 24-null vs 9-orthologue summary
    all_24_nulls = (
        list(out["direct_replicates"].values())
        + list(out["marginal_mapped_nulls"].values())
        + list(out["parametric_transform_nulls"].values())
    )
    all_9_real = list(out["orthologue_9pairs"].values())

    def _agg(items):
        dr2 = np.array([x["cv_dd_r2"]["dR2_unif_vs_null"]["est"] for x in items], dtype=float)
        ci_gt0 = int(sum(1 for x in items if x["cv_dd_r2"]["dR2_unif_vs_null"]["ci95"][0] > 0.0))
        u_hit = int(sum(1 for x in items if x["scan"]["n_sig_unif"] > 0))
        h_hit = int(sum(1 for x in items if x["scan"]["n_sig_harm"] > 0))
        sk_hit = int(sum(1 for x in items if x["scan"]["n_sig_skat"] > 0))
        return {
            "n": len(items),
            "n_unif_hit": u_hit,
            "n_harm_hit": h_hit,
            "n_skat_hit": sk_hit,
            "n_dR2_ci_gt0": ci_gt0,
            "dR2_min": round(float(np.min(dr2)), 5),
            "dR2_median": round(float(np.median(dr2)), 5),
            "dR2_max": round(float(np.max(dr2)), 5),
            "dR2_values": [round(float(v), 5) for v in dr2],
        }

    s_null = _agg(all_24_nulls)
    s_real = _agg(all_9_real)
    mw = scipy.stats.mannwhitneyu(s_real["dR2_values"], s_null["dR2_values"], alternative="greater")
    out["summary"] = {
        "null_24": s_null,
        "real_9": s_real,
        "mann_whitney_p_one_sided": float(mw.pvalue),
        "strict_separation_min_real_gt_max_null": bool(s_real["dR2_min"] > s_null["dR2_max"]),
    }
    print(
        f"[{label}] NULL24: unif_hits={s_null['n_unif_hit']}/24 (h={s_null['n_harm_hit']}, sk={s_null['n_skat_hit']}) "
        f"dR2_ci>0={s_null['n_dR2_ci_gt0']}/24 dR2=[{s_null['dR2_min']:+.5f}, {s_null['dR2_max']:+.5f}] | "
        f"REAL9: unif_hits={s_real['n_unif_hit']}/9 dR2_ci>0={s_real['n_dR2_ci_gt0']}/9 "
        f"dR2=[{s_real['dR2_min']:+.5f}, {s_real['dR2_max']:+.5f}] MW_p={mw.pvalue:.2e}",
        flush=True,
    )
    return out


def _subsampling_power_valdev_size(
    df_q,
    df_k,
    n_draws: int = 20,
) -> Dict:
    """Estimate VAL_DEV pass probability by cluster-subsampling DEV to exact VAL_DEV cluster fractions."""
    rng = np.random.default_rng(20261208)
    cl_q_all = df_q["cluster_id"].values.astype(np.int64)
    uq_q = np.unique(cl_q_all)
    frac_q = 11457.0 / 18709.0  # Exact VAL_DEV / DEV ratio for qPISA
    n_cl_q_sub = int(round(frac_q * len(uq_q)))

    mask10 = df_q["Sequence"].str.len().values >= 10
    seqs6 = df_q["Sequence"].tolist()
    X3_all = _encode_win(seqs6, 3)
    y_dpf_cl = np.minimum(df_q["y_dpf3_common"].values, 0.0)
    Z6_all = build_qpisa_covariates(seqs6, df_q["log2_noenz"].values)

    seqs10 = df_q.loc[mask10, "Sequence"].tolist()
    X8_all = _encode_win(seqs10, 8)
    cl8_all = df_q.loc[mask10, "cluster_id"].values.astype(np.int64)
    y8_dpp = df_q.loc[mask10, "y_dpp4_common"].values
    y8_dpf = df_q.loc[mask10, "y_dpf3_common"].values
    Z8_all = build_qpisa_covariates(seqs10, df_q.loc[mask10, "log2_noenz"].values)

    h1_pass = 0
    h2_dR2_pass = 0
    h2_scan_pass = 0
    h1_diffs, h2_dr2s = [], []

    for d in range(n_draws):
        chosen_cl = set(rng.choice(uq_q, size=n_cl_q_sub, replace=False).tolist())
        m6 = np.array([c in chosen_cl for c in cl_q_all], dtype=bool)
        cv_h1 = pc.eval_continuous_sim_cv(
            X3_all[m6], y_dpf_cl[m6], cluster_ids=cl_q_all[m6], Z_extra=Z6_all[m6],
            sim_n_knots=24, sim_max_iter=15, n_boot_ci=200, seed=1000 + d,
        )
        bd = cv_h1["boot_diff_sim_vs_olspair"]
        h1_diffs.append(round(bd["est"], 5))
        if bd["ci95"][0] > 0.0:
            h1_pass += 1

        m8 = np.array([c in chosen_cl for c in cl8_all], dtype=bool)
        dd_sub = pc.scan_continuous_paired_dd(
            X8_all[m8], y8_dpp[m8], y8_dpf[m8], cluster_ids=cl8_all[m8], scale_mode="sym_qmap",
            n_boot=200, seed=2000 + d, Z_extra=Z8_all[m8], sim_n_knots=24, sim_max_iter=15,
        )
        c2 = dd_sub["cv_dd_r2"]["dR2_unif_vs_null"]
        h2_dr2s.append(round(c2["est"], 5))
        if c2["ci95"][0] > 0.0:
            h2_dR2_pass += 1
        if dd_sub["min_p_unif"] <= 0.05:
            h2_scan_pass += 1

    # pTyr-Var subsampling power (6 nonlinear kinases: c-Src, Fyn, Hck, c-Abl, FGFR1, EPHB1)
    uq_p = df_k["cluster_id"].unique()
    n_cl_p_sub = int(round((2036.0 / 3331.0) * len(uq_p)))
    kin_names = ["c-Src", "Fyn", "Hck", "c-Abl", "FGFR1", "EPHB1"]
    kin_pass = {k: 0 for k in kin_names}
    all5_of_6_pass = 0
    for d in range(n_draws):
        chosen_p = set(rng.choice(uq_p, size=n_cl_p_sub, replace=False).tolist())
        mp = df_k["cluster_id"].isin(chosen_p).values
        sub_d = df_k.loc[mp]
        passed_d = 0
        for ki, kname in enumerate(kin_names):
            col = f"log2_{kname}"
            sk = sub_d.loc[np.isfinite(sub_d[col].values)]
            Xk = _encode_flank10(sk["Flank10"].tolist())
            yk = sk[col].values.astype(np.float64)
            clk = sk["cluster_id"].values.astype(np.int64)
            cv_k = pc.eval_continuous_sim_cv(Xk, yk, cluster_ids=clk, sim_n_knots=18, sim_max_iter=15, n_boot_ci=200, seed=3000 + 10 * d + ki)
            if cv_k["boot_diff_sim_vs_ols1d"]["ci95"][0] > 0.0:
                kin_pass[kname] += 1
                passed_d += 1
        if passed_d >= 5:
            all5_of_6_pass += 1

    res = {
        "n_draws": n_draws,
        "qpisa_subsample_clusters": n_cl_q_sub,
        "ptyrvar_subsample_clusters": n_cl_p_sub,
        "H1_Ce_DPF3_3site_SIM_gt_OLSP_CIgt0": {"k": h1_pass, "n": n_draws, "prob": round(h1_pass / n_draws, 3), "ests": h1_diffs},
        "H2_8mer_ge10_dd_dR2_CIgt0": {"k": h2_dR2_pass, "n": n_draws, "prob": round(h2_dR2_pass / n_draws, 3), "ests": h2_dr2s},
        "H2_8mer_ge10_dd_unif_hit": {"k": h2_scan_pass, "n": n_draws, "prob": round(h2_scan_pass / n_draws, 3)},
        "H3_ptyrvar_SIM_gt_OLS1D_CIgt0": {k: round(v / n_draws, 3) for k, v in kin_pass.items()},
        "H3_at_least_5_of_6_nonlinear_kinases": {"k": all5_of_6_pass, "n": n_draws, "prob": round(all5_of_6_pass / n_draws, 3)},
    }
    print(f"=== VAL_DEV Cluster-Subsampling Power ({n_draws} draws): H1={res['H1_Ce_DPF3_3site_SIM_gt_OLSP_CIgt0']['prob']}, H2_dR2={res['H2_8mer_ge10_dd_dR2_CIgt0']['prob']}, H2_scan={res['H2_8mer_ge10_dd_unif_hit']['prob']}, H3(>=5/6)={res['H3_at_least_5_of_6_nonlinear_kinases']['prob']} ===", flush=True)
    return res


def main() -> None:
    t0 = time.time()
    with open(SPLIT_HASH_FILE, "r") as f:
        manifest = json.load(f)
    input_hashes = _verify_all_input_hashes(manifest)

    df_q = load_qpisa_split_with_replicates("DEV", manifest)
    df_k = load_ptyrvar_split_guarded("ptyrvar_kinases.tsv", "DEV", manifest)

    seqs6 = df_q["Sequence"].tolist()
    X6 = _encode_win(seqs6, 6)
    cl6 = df_q["cluster_id"].values.astype(np.int64)
    Z6_cov = build_qpisa_covariates(seqs6, df_q["log2_noenz"].values)
    Z6_no = build_qpisa_covariates(seqs6, None)
    no_all6 = df_q["log2_noenz"].values
    dpp6 = [df_q[c].values - no_all6 for c in ("dpp4_1", "dpp4_2", "dpp4_3")]
    dpf6 = [df_q[c].values - no_all6 for c in ("dpf3_1", "dpf3_2", "dpf3_3")]

    mask10 = df_q["Sequence"].str.len().values >= 10
    seqs10 = df_q.loc[mask10, "Sequence"].tolist()
    X8 = _encode_win(seqs10, 8)
    cl8 = df_q.loc[mask10, "cluster_id"].values.astype(np.int64)
    Z8_cov = build_qpisa_covariates(seqs10, df_q.loc[mask10, "log2_noenz"].values)
    Z8_no = build_qpisa_covariates(seqs10, None)
    no_all8 = df_q.loc[mask10, "log2_noenz"].values
    dpp8 = [df_q.loc[mask10, c].values - no_all8 for c in ("dpp4_1", "dpp4_2", "dpp4_3")]
    dpf8 = [df_q.loc[mask10, c].values - no_all8 for c in ("dpf3_1", "dpf3_2", "dpf3_3")]

    res_8 = _run_family_for_window(
        "8mer_ge10", X8, cl8, Z8_cov, Z8_no, POS8,
        dpp8, dpf8, df_q.loc[mask10, "y_dpp4_common"].values, df_q.loc[mask10, "y_dpf3_common"].values,
        df_q.loc[mask10, "no_123"].values, df_q.loc[mask10, "no_456"].values,
        df_q.loc[mask10, ["no1", "no3", "no5"]].mean(axis=1).values,
        df_q.loc[mask10, ["no2", "no4", "no6"]].mean(axis=1).values,
    )
    res_6 = _run_family_for_window(
        "6mer", X6, cl6, Z6_cov, Z6_no, POS6,
        dpp6, dpf6, df_q["y_dpp4_common"].values, df_q["y_dpf3_common"].values,
        df_q["no_123"].values, df_q["no_456"].values,
        df_q[["no1", "no3", "no5"]].mean(axis=1).values,
        df_q[["no2", "no4", "no6"]].mean(axis=1).values,
    )
    sub_pwr = _subsampling_power_valdev_size(df_q, df_k, n_draws=20)

    out = {
        "metadata": {**pc.get_run_metadata("run_v05_s1_null_family_dev.py", {
            "split": "DEV_ONLY", "sim_n_knots": 25, "sim_max_iter": 15, "n_boot": 500, "baseline": "common_no1_6", "scale_mode": "sym_qmap",
        }), "input_sha256": input_hashes},
        "window_8mer_ge10": res_8,
        "window_6mer": res_6,
        "valdev_subsampling_power": sub_pwr,
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nDONE run_v05_s1_null_family_dev in {out['elapsed_s']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()

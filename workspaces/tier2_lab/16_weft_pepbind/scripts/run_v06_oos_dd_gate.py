#!/usr/bin/env python3
"""
Gate Verification for Out-of-Split Paired Differential Interaction (`eval_out_of_split_paired_dd`).

Verifies `eval_out_of_split_paired_dd` (from `run_v06_vault_final.py`) on:
  1. Synthetic cluster-disjoint train/test splits (65% train / 35% test clusters, n_boot=300) across:
     - Panel 8  (`dd` additive, steep sigmoid+floor vs linear links, 50 reps)
     - Panel 9  (`dd` shared latent epistasis across different monotone links, 50 reps)
     - Panel 10 (`dd` low-noise biological replicate + 60% gain shift, 50 reps)
     - Panel 11 (`dd` heavy-tailed Student-t(df=2.5) cluster+peptide noise, 50 reps)
     - Panel 12 (`dd` planted smooth + lock differential epistasis power, 30 reps)
  2. Strict `DEV`-only internal 60/40 cluster split across all 8 pre-noise link/censoring nulls
     plus real single-replicate `DPP4_r1_vs_DPF3_r1` at locked 30/20/500 settings.

Strictly synthetic + `DEV` ONLY (`VAULT_FINAL` is NEVER read).
Saves: `workspaces/tier2_lab/16_weft_pepbind/results/v06_oos_dd_gate.json`.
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
from scipy.special import expit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc
from pepbind_v01_gate import (
    AA_CHARGE,
    AA_VOL,
    IDX_N,
    IDX_T,
    _sample_paralog_l6,
)
from run_v05_confirmatory import (
    SPLIT_HASH_FILE,
    _T_monotone,
    _encode_win,
    _rank_map,
    _verify_all_input_hashes,
    load_qpisa_split_with_replicates,
)
from run_v06_vault_final import (
    _build_qpisa_covariates_fit_transform,
    eval_out_of_split_paired_dd,
)

ROOT = Path(__file__).resolve().parents[4]
OUT_JSON = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results/v06_oos_dd_gate.json"


def _split_clusters(rng: np.random.Generator, cid: np.ndarray, train_frac: float = 0.65):
    uq = np.unique(cid)
    perm = rng.permutation(uq)
    n_tr = int(round(train_frac * len(uq)))
    tr_set = set(perm[:n_tr].tolist())
    tr = np.array([int(c) in tr_set for c in cid], dtype=bool)
    return tr, ~tr


def _gen_p8(rng: np.random.Generator):
    X, cid = _sample_paralog_l6(rng, n_clusters=800, mean_cluster_size=3.2)
    eff = rng.normal(0.0, 0.55, size=(6, 20))
    phi = sum(eff[l, X[:, l]] for l in range(6))
    phi = (phi - phi.mean()) / (phi.std() + 1e-8)
    ya = np.maximum(expit(3.5 * (phi - 0.30)), 0.25) + rng.normal(0.0, 0.04, size=len(X))
    yb = 0.9 * phi + rng.normal(0.0, 0.12, size=len(X))
    return X, cid, ya, yb


def _gen_p9(rng: np.random.Generator):
    X, cid = _sample_paralog_l6(rng, n_clusters=800, mean_cluster_size=3.2)
    m2 = rng.random(len(X)) < 0.14
    X[m2, 2] = IDX_N
    m3 = rng.random(len(X)) < 0.14
    X[m3, 3] = IDX_T
    eff = rng.normal(0.0, 0.40, size=(6, 20))
    phi = sum(eff[l, X[:, l]] for l in range(6))
    phi = (phi - phi.mean()) / (phi.std() + 1e-8)
    sm = -AA_CHARGE[X[:, 0]] * AA_CHARGE[X[:, 1]] - 0.5 * AA_VOL[X[:, 0]] * AA_VOL[X[:, 1]]
    sm = (sm - sm.mean()) / (sm.std() + 1e-8)
    lk = ((X[:, 2] == IDX_N) & (X[:, 3] == IDX_T)).astype(np.float64)
    latent = phi + 0.55 * sm + 2.2 * lk
    ya = 1.1 * latent + rng.normal(0.0, 0.18, size=len(X))
    yb = expit(2.5 * (latent - 0.20)) + 0.05 * latent + rng.normal(0.0, 0.03, size=len(X))
    return X, cid, ya, yb


def _gen_p10(rng: np.random.Generator):
    X, cid = _sample_paralog_l6(rng, n_clusters=800, mean_cluster_size=3.2)
    m2 = rng.random(len(X)) < 0.14
    X[m2, 2] = IDX_N
    m3 = rng.random(len(X)) < 0.14
    X[m3, 3] = IDX_T
    eff = rng.normal(0.0, 0.40, size=(6, 20))
    phi = sum(eff[l, X[:, l]] for l in range(6))
    phi = (phi - phi.mean()) / (phi.std() + 1e-8)
    sm = -AA_CHARGE[X[:, 0]] * AA_CHARGE[X[:, 1]]
    sm = (sm - sm.mean()) / (sm.std() + 1e-8)
    lk = ((X[:, 2] == IDX_N) & (X[:, 3] == IDX_T)).astype(np.float64)
    f_sig = np.tanh(phi + 0.55 * sm + 2.2 * lk)
    ya = 1.60 * f_sig + rng.normal(0.0, 0.10, size=len(X))
    yb = 1.00 * f_sig + rng.normal(0.0, 0.10, size=len(X))
    return X, cid, ya, yb


def _gen_p11(rng: np.random.Generator):
    X, cid = _sample_paralog_l6(rng, n_clusters=800, mean_cluster_size=4.5)
    eff = rng.normal(0.0, 0.40, size=(6, 20))
    phi = sum(eff[l, X[:, l]] for l in range(6))
    phi = (phi - phi.mean()) / (phi.std() + 1e-8)
    C = int(cid.max()) + 1
    c_t_a = 0.25 * rng.standard_t(df=2.5, size=C)[cid]
    c_t_b = 0.25 * rng.standard_t(df=2.5, size=C)[cid]
    ya = np.maximum(expit(2.5 * phi), 0.20) + c_t_a + 0.12 * rng.standard_t(df=2.5, size=len(X))
    yb = 0.8 * phi + c_t_b + 0.16 * rng.standard_t(df=2.5, size=len(X))
    return X, cid, ya, yb


def _gen_p12(rng: np.random.Generator):
    X, cid = _sample_paralog_l6(rng, n_clusters=950, mean_cluster_size=3.2)
    m2 = rng.random(len(X)) < 0.15
    X[m2, 2] = IDX_N
    m3 = rng.random(len(X)) < 0.15
    X[m3, 3] = IDX_T
    eff = rng.normal(0.0, 0.40, size=(6, 20))
    phi = sum(eff[l, X[:, l]] for l in range(6))
    phi = (phi - phi.mean()) / (phi.std() + 1e-8)
    sm = -AA_CHARGE[X[:, 0]] * AA_CHARGE[X[:, 1]] - 0.5 * AA_VOL[X[:, 0]] * AA_VOL[X[:, 1]]
    sm = (sm - sm.mean()) / (sm.std() + 1e-8)
    lk = ((X[:, 2] == IDX_N) & (X[:, 3] == IDX_T)).astype(np.float64)
    lat_a = phi + 0.45 * sm
    lat_b = phi + 2.4 * lk
    ya = np.maximum(expit(2.4 * lat_a), 0.15) + rng.normal(0.0, 0.05, size=len(X))
    yb = np.log2((np.power(2.0, 1.4 * lat_b) + 0.15) / 1.15) + rng.normal(0.0, 0.15, size=len(X))
    return X, cid, ya, yb


def _gen_p13(rng: np.random.Generator):
    """Panel 13 OOS: Different 1D additive specificity profiles + additive offset, zero pairwise term."""
    X, cid = _sample_paralog_l6(rng, n_clusters=800, mean_cluster_size=3.2)
    eff_a = rng.normal(0.0, 0.50, size=(6, 20))
    eff_b = 0.5 * eff_a + rng.normal(0.0, 0.45, size=(6, 20))
    pa = sum(eff_a[l, X[:, l]] for l in range(6))
    pa = (pa - pa.mean()) / (pa.std() + 1e-8)
    pb = sum(eff_b[l, X[:, l]] for l in range(6))
    pb = (pb - pb.mean()) / (pb.std() + 1e-8)
    ya = np.maximum(expit(3.0 * (pa - 0.20)), 0.20) + rng.normal(0.0, 0.05, size=len(X))
    yb = 0.9 * pb + 0.40 + rng.normal(0.0, 0.12, size=len(X))
    return X, cid, ya, yb


def _run_synth_panel(name: str, gen_fn, n_reps: int, seed_base: int) -> Dict:
    t0 = time.time()
    n_ci_gt0 = 0
    n_p_le05 = 0
    ests = []
    for r in range(n_reps):
        rng = np.random.default_rng(seed_base + r)
        X, cid, ya, yb = gen_fn(rng)
        tr, te = _split_clusters(rng, cid, train_frac=0.65)
        res = eval_out_of_split_paired_dd(
            X[tr], ya[tr], yb[tr], cid[tr],
            X[te], ya[te], yb[te], cid[te],
            scale_mode="sym_qmap", sim_n_knots=18, sim_max_iter=12, n_boot=300, seed=seed_base + r,
        )
        dr = res["dR2_unif_vs_null"]
        ests.append(float(dr["est"]))
        if dr["ci95"][0] > 0.0:
            n_ci_gt0 += 1
        if dr["p_boot_le0"] <= 0.05:
            n_p_le05 += 1
    out = {
        "panel": name,
        "n_reps": n_reps,
        "elapsed_s": round(time.time() - t0, 2),
        "rate_ci95_gt0": pc.rate_with_ci(n_ci_gt0, n_reps),
        "rate_p_le05": pc.rate_with_ci(n_p_le05, n_reps),
        "median_dR2_unif": round(float(np.median(ests)), 5),
    }
    print(
        f"  [{name:42s} ({n_reps} reps, {out['elapsed_s']:.1f}s)] "
        f"CI95>0={out['rate_ci95_gt0']['rate']:.3f} {out['rate_ci95_gt0']['ci95']} | med_dR2={out['median_dR2_unif']:+.5f}",
        flush=True,
    )
    return out


def main() -> None:
    t0 = time.time()
    with open(SPLIT_HASH_FILE, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    input_hashes = _verify_all_input_hashes(manifest)

    print("=== Synthetic OOS Paired-dd Gate (Panels 8-13, 65% train / 35% eval clusters) ===", flush=True)
    p8 = _run_synth_panel("Panel 8 OOS: Additive Diff Links", _gen_p8, 50, 81000)
    p9 = _run_synth_panel("Panel 9 OOS: Shared Epistasis Diff Links", _gen_p9, 50, 91000)
    p10 = _run_synth_panel("Panel 10 OOS: Low-Noise Replicate + Gain", _gen_p10, 50, 101000)
    p11 = _run_synth_panel("Panel 11 OOS: Heavy-Tail Student-t", _gen_p11, 50, 111000)
    p12 = _run_synth_panel("Panel 12 OOS: Planted Differential Power", _gen_p12, 30, 121000)
    p13 = _run_synth_panel("Panel 13 OOS: Diff Additive Profiles + Offset", _gen_p13, 50, 131000)

    print("\n=== DEV-Internal 60/40 OOS Pre-Noise Null Family (8 Nulls vs Real r1) ===", flush=True)
    df_q = load_qpisa_split_with_replicates("DEV", manifest)
    mask10 = df_q["Sequence"].str.len().values >= 10
    df8 = df_q.loc[mask10].reset_index(drop=True)
    seqs = df8["Sequence"].tolist()
    X8 = _encode_win(seqs, 8)
    cl8 = df8["cluster_id"].values.astype(np.int64)

    rng_dev = np.random.default_rng(20261209)
    tr_m, ev_m = _split_clusters(rng_dev, cl8, train_frac=0.60)
    X8_tr, cl8_tr = X8[tr_m], cl8[tr_m]
    X8_ev, cl8_ev = X8[ev_m], cl8[ev_m]
    seqs_tr = [s for s, m in zip(seqs, tr_m) if m]
    seqs_ev = [s for s, m in zip(seqs, ev_m) if m]
    Z8_tr, ref_z8 = _build_qpisa_covariates_fit_transform(seqs_tr, df8.loc[tr_m, "log2_noenz"].values, ref=None)
    Z8_ev, _ = _build_qpisa_covariates_fit_transform(seqs_ev, df8.loc[ev_m, "log2_noenz"].values, ref=ref_z8)

    def _build_arms(m_sub: np.ndarray):
        no = df8.loc[m_sub, "log2_noenz"].values
        dpp = [df8.loc[m_sub, c].values - no for c in ("dpp4_1", "dpp4_2", "dpp4_3")]
        dpf = [df8.loc[m_sub, c].values - no for c in ("dpf3_1", "dpf3_2", "dpf3_3")]
        y_dpp = df8.loc[m_sub, "y_dpp4_common"].values
        y_dpf = df8.loc[m_sub, "y_dpf3_common"].values
        s23_p, s12_p = 0.5 * (dpp[1] + dpp[2]), 0.5 * (dpp[0] + dpp[1])
        s23_f, s12_f = 0.5 * (dpf[1] + dpf[2]), 0.5 * (dpf[0] + dpf[1])
        n_f = (dpf[0] - dpf[1]) / np.sqrt(2.0)
        n_p = (dpp[0] - dpp[1]) / np.sqrt(2.0)
        return {
            "DPP4_r1_vs_s23_plus_noise": (dpp[0], s23_p + n_f),
            "DPP4_r1_vs_s23_to_DPF3_plus_noise": (dpp[0], _rank_map(s23_p, y_dpf) + n_f),
            "DPP4_r1_vs_T_g05_c010_s23_plus_noise": (dpp[0], _T_monotone(s23_p, 0.5, 0.10) + n_f),
            "DPP4_r1_vs_T_g15_c010_s23_plus_noise": (dpp[0], _T_monotone(s23_p, 1.5, 0.10) + n_f),
            "DPP4_r1_vs_min_med_s23_plus_noise": (dpp[0], np.minimum(s23_p, float(np.median(s23_p))) + n_f),
            "DPF3_r1_vs_s23_to_DPP4_plus_noise": (dpf[0], _rank_map(s23_f, y_dpp) + n_p),
            "DPP4_r3_vs_s12_to_DPF3_plus_noise": (dpp[2], _rank_map(s12_p, y_dpf) + n_f),
            "DPF3_r3_vs_s12_to_DPP4_plus_noise": (dpf[2], _rank_map(s12_f, y_dpp) + n_p),
            "REAL_DPP4_r1_vs_DPF3_r1": (dpp[0], dpf[0]),
            "REAL_common_DPP4_vs_DPF3": (y_dpp, y_dpf),
        }

    arms_tr = _build_arms(tr_m)
    arms_ev = _build_arms(ev_m)
    dev_oos_nulls: Dict = {}
    for idx, name in enumerate([k for k in arms_tr if not k.startswith("REAL_")]):
        res = eval_out_of_split_paired_dd(
            X8_tr, arms_tr[name][0], arms_tr[name][1], cl8_tr,
            X8_ev, arms_ev[name][0], arms_ev[name][1], cl8_ev,
            scale_mode="sym_qmap", Z_extra_tr=Z8_tr, Z_extra_te=Z8_ev,
            sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=920 + idx,
        )
        dev_oos_nulls[name] = res
        dr = res["dR2_unif_vs_null"]
        print(f"  [DEV OOS NULL {name:38s}] dR2={dr['est']:+.5f} {dr['ci95']} p={dr['p_boot_le0']:.4f}", flush=True)

    real_oos = eval_out_of_split_paired_dd(
        X8_tr, arms_tr["REAL_DPP4_r1_vs_DPF3_r1"][0], arms_tr["REAL_DPP4_r1_vs_DPF3_r1"][1], cl8_tr,
        X8_ev, arms_ev["REAL_DPP4_r1_vs_DPF3_r1"][0], arms_ev["REAL_DPP4_r1_vs_DPF3_r1"][1], cl8_ev,
        scale_mode="sym_qmap", Z_extra_tr=Z8_tr, Z_extra_te=Z8_ev,
        sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=999,
    )
    rdr = real_oos["dR2_unif_vs_null"]
    print(f"  [DEV OOS REAL DPP4_r1_vs_DPF3_r1               ] dR2={rdr['est']:+.5f} {rdr['ci95']} p={rdr['p_boot_le0']:.4f}", flush=True)

    real_common_oos = eval_out_of_split_paired_dd(
        X8_tr, arms_tr["REAL_common_DPP4_vs_DPF3"][0], arms_tr["REAL_common_DPP4_vs_DPF3"][1], cl8_tr,
        X8_ev, arms_ev["REAL_common_DPP4_vs_DPF3"][0], arms_ev["REAL_common_DPP4_vs_DPF3"][1], cl8_ev,
        scale_mode="sym_qmap", Z_extra_tr=Z8_tr, Z_extra_te=Z8_ev,
        sim_n_knots=30, sim_max_iter=20, n_boot=500, seed=998,
    )
    rcm_dr = real_common_oos["dR2_unif_vs_null"]
    print(f"  [DEV OOS REAL common DPP4_vs_DPF3              ] dR2={rcm_dr['est']:+.5f} {rcm_dr['ci95']} p={rcm_dr['p_boot_le0']:.4f}", flush=True)

    max_null_est = max(float(v["dR2_unif_vs_null"]["est"]) for v in dev_oos_nulls.values())
    max_null_ub = max(float(v["dR2_unif_vs_null"]["ci95"][1]) for v in dev_oos_nulls.values())
    n_null_ci_gt0 = sum(1 for v in dev_oos_nulls.values() if v["dR2_unif_vs_null"]["ci95"][0] > 0.0)

    gates = {
        "panel8_fpr_le_0_10_wilson_05": bool(p8["rate_ci95_gt0"]["rate"] <= 0.10 and p8["rate_ci95_gt0"]["ci95"][0] <= 0.05),
        "panel9_fpr_le_0_10_wilson_05": bool(p9["rate_ci95_gt0"]["rate"] <= 0.10 and p9["rate_ci95_gt0"]["ci95"][0] <= 0.05),
        "panel10_fpr_le_0_10_wilson_05": bool(p10["rate_ci95_gt0"]["rate"] <= 0.10 and p10["rate_ci95_gt0"]["ci95"][0] <= 0.05),
        "panel11_fpr_le_0_10_wilson_05": bool(p11["rate_ci95_gt0"]["rate"] <= 0.10 and p11["rate_ci95_gt0"]["ci95"][0] <= 0.05),
        "panel12_power_ge_0_90": bool(p12["rate_ci95_gt0"]["rate"] >= 0.90),
        "panel13_fpr_le_0_10_wilson_05": bool(p13["rate_ci95_gt0"]["rate"] <= 0.10 and p13["rate_ci95_gt0"]["ci95"][0] <= 0.05),
        "dev_oos_pre_noise_le_1_ci_gt0": bool(n_null_ci_gt0 <= 1),
        "dev_oos_real_r1_est_gt_max_null_ub": bool(float(rdr["est"]) > max_null_ub),
        "dev_oos_real_common_ci_gt0": bool(float(rcm_dr["ci95"][0]) > 0.0),
    }
    all_passed = bool(all(gates.values()))

    out = {
        "metadata": {
            **pc.get_run_metadata("run_v06_oos_dd_gate.py", {
                "synth_null_reps": 50,
                "synth_power_reps": 30,
                "synth_train_frac": 0.65,
                "dev_split": "DEV_ONLY_60_40_cluster",
                "n_boot_synth": 300,
                "n_boot_dev": 500,
            }),
            "input_sha256": input_hashes,
        },
        "synthetic_panels": {"panel8": p8, "panel9": p9, "panel10": p10, "panel11": p11, "panel12": p12, "panel13": p13},
        "dev_internal_oos": {
            "N_tr": int(len(X8_tr)), "C_tr": int(len(np.unique(cl8_tr))),
            "N_ev": int(len(X8_ev)), "C_ev": int(len(np.unique(cl8_ev))),
            "pre_noise_nulls_8": dev_oos_nulls,
            "real_single_rep_DPP4_r1_vs_DPF3_r1": real_oos,
            "real_common_DPP4_vs_DPF3": real_common_oos,
            "summary": {
                "n_nulls": len(dev_oos_nulls),
                "n_null_ci_gt0": n_null_ci_gt0,
                "max_null_est": max_null_est,
                "max_null_ub": max_null_ub,
                "real_r1_est": float(rdr["est"]),
                "real_r1_lb": float(rdr["ci95"][0]),
                "real_r1_lb_gt_max_null_ub": bool(float(rdr["ci95"][0]) > max_null_ub),
                "real_common_est": float(rcm_dr["est"]),
                "real_common_lb": float(rcm_dr["ci95"][0]),
            },
        },
        "gate_checks": gates,
        "all_gates_passed": all_passed,
        "elapsed_s": round(time.time() - t0, 2),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nALL_OOS_DD_GATES_PASSED={all_passed} in {out['elapsed_s']}s -> {OUT_JSON}", flush=True)
    if not all_passed:
        print(f"FAILED GATES: {[k for k, v in gates.items() if not v]}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()

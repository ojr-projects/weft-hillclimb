#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) v0.3 — Pre-AUDIT-1 Polish: Black-Box Comparators (GBDT/MLP) & E. coli Δefp LB-Media Check.

STRICT VAULT GOVERNANCE (workspaces/05_weft_ribo/splits/SPLIT_PROTOCOL.md):
  - Uses locked DEV-only loaders (load_dev_single_exon_orfs, load_ecoli_dev_orfs) with
    MANDATORY FIRST-LINE PARSER GUARD rejecting all ORFs with ribo_gene_split(orf_id) != 'DEV'.
  - VAL_DEV and VAULT_FINAL remain logically sealed by first-line parser guard.

Part A — Strong Black-Box Nonlinear Comparators on Yeast GSE89704 (Exact Same 5-Fold Unseen-Gene DEV Split):
  Compares on identical unseen-gene QB quasi-log-likelihood (profiling unseen-gene intercepts a_te identically!):
    1. O1 (420 codon main effects)
    2. O1 + HistGBDT(depth=4) & HistGBDT(depth=6) (native categorical AA + codon + 28 biophysical features)
    3. O1 + MLP(128, 64) (ReLU network on 140 one-hot AA + 28 biophysical features)
    4. WEFT-Ribo v0.3 (Adaptive-EB Exit-Tunnel Harmonic + B^perp Sparse Spike EB)
    5. Ceiling Check: WEFT-Ribo v0.3 + HistGBDT(depth=6) on post-v0.3 residual

Part B — E. coli Δefp Rich LB-Media Check (GSE64488_RAW.tar, wt_lb_rep1/2 vs efp_lb_rep1/2):
  Tests whether removing MOPS minimal-media Ile-starvation confounding (I-I +22.8 in MOPS):
    1. Cleanly isolates canonical Pro-Pro / X-P-P / P-P-X stalling in Δefp (LB),
    2. Replicates 5/5 unseen-gene CV folds over O1 + iXnos-Adj (and positive O3), and
    3. Clarifies 3-billion-year cross-kingdom Yeast eIF5A <-> E. coli Δefp biophysical harmonic transfer!

Writes:
  workspaces/05_weft_ribo/results/v03_ribo_audit1_polish.json
"""

from __future__ import annotations

import json
import sys
import tarfile
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.special import expit
from scipy.stats import pearsonr
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.neural_network import MLPRegressor

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import (  # noqa: E402
    AA_20, CODON_TO_AA,
    encode_order1_design,
    estimate_qb_weights,
    fit_cond_binomial_with_gene_fe,
)
from ribo_v01_gateB_yeast_dev import (  # noqa: E402
    RESULTS_DIR, TAR_PATH as TAR_YEAST,
    calibrate_asite_offset,
    extract_codon_window_dataset,
    load_dev_single_exon_orfs,
    load_saccer3_genome,
    load_wig_integer_counts,
)
from ribo_v02_harmonic_skat_gate import (  # noqa: E402
    AA_TUNNEL_RAW,
    engine_sha256,
    eval_harmonic_pair_design,
    eval_harmonic_triad_design,
    fit_site_harmonic_tables,
    scan_o2_harmonic_skat,
    test_o3_triad_harmonic_skat,
)
from ribo_v02_ecoli_antibiotics_dev import (  # noqa: E402
    calibrate_ecoli_asite,
    extract_ecoli_dataset,
    load_ecoli_dev_orfs,
    load_ecoli_genome,
)
from ribo_v03_stones_throw import (  # noqa: E402
    TAR_64488,
    eval_5fold_cv_with_eb_o3,
    eval_zeroshot_transfer_z,
    fit_universal_harmonic_profile,
    load_ecoli_fixedstep_wig,
)


def build_gbdt_features(X: np.ndarray, Xa: np.ndarray) -> np.ndarray:
    """Build rich -6..0 feature matrix for HistGBDT (7 AA cat + 7 codon cat + 28 biophysical features)."""
    N = X.shape[0]
    bio = AA_TUNNEL_RAW[Xa].reshape(N, 28)
    return np.hstack([Xa.astype(np.float64), X.astype(np.float64), bio])


def build_mlp_features(Xa: np.ndarray) -> np.ndarray:
    """Build dense -6..0 feature matrix for 2-layer ReLU MLP (140 one-hot AA + 28 biophysical features)."""
    N = Xa.shape[0]
    oh = np.zeros((N, 140), dtype=np.float32)
    rows = np.arange(N, dtype=np.int32)
    for j in range(7):
        oh[rows, j * 20 + Xa[:, j]] = 1.0
    bio = AA_TUNNEL_RAW[Xa].reshape(N, 28).astype(np.float32)
    return np.hstack([oh, bio])


def eval_qll_given_offset(
    off_te: np.ndarray,
    y_te: np.ndarray,
    w_te: np.ndarray,
    gid_te: np.ndarray,
    ng_te: int,
) -> float:
    """Profile unseen-gene intercepts a_te identically across ALL methods and return exact QB QLL."""
    a_te = np.zeros(ng_te, dtype=np.float64)
    for _ in range(10):
        p = expit(np.clip(a_te[gid_te] + off_te, -12.0, 12.0))
        v = w_te * np.maximum(p * (1.0 - p), 1e-5)
        r = w_te * (y_te - p)
        a_te += np.clip(
            np.bincount(gid_te, weights=r, minlength=ng_te)
            / np.maximum(np.bincount(gid_te, weights=v, minlength=ng_te) + 1e-4, 1e-12),
            -2.0, 2.0,
        )
    p = np.clip(expit(np.clip(a_te[gid_te] + off_te, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
    return float(np.sum(w_te * (y_te * np.log(p) + (1.0 - y_te) * np.log(1.0 - p))))


def calibrate_additive_offset_on_train(
    base_off_tr: np.ndarray,
    pred_tr: np.ndarray,
    pred_te: np.ndarray,
    kt_tr: np.ndarray,
    nt_tr: np.ndarray,
    gid_tr: np.ndarray,
    ng_tr: int,
    w_tr: np.ndarray,
) -> Tuple[float, np.ndarray]:
    """Fit a single scalar step-size gamma strictly on TRAIN via exact 1-df conditional-binomial IRLS."""
    y_tr = kt_tr / np.maximum(nt_tr, 1.0)
    mu_tr = float(np.mean(pred_tr))
    pc = pred_tr - mu_tr
    pc_te = pred_te - mu_tr
    gamma = 1.0
    a = np.zeros(ng_tr, dtype=np.float64)
    for _ in range(6):
        p = expit(np.clip(a[gid_tr] + base_off_tr + gamma * pc, -12.0, 12.0))
        v = w_tr * np.maximum(p * (1.0 - p), 1e-5)
        r = w_tr * (y_tr - p)
        vg = np.bincount(gid_tr, weights=v, minlength=ng_tr)
        rg = np.bincount(gid_tr, weights=r, minlength=ng_tr)
        a += np.clip(rg / np.maximum(vg + 1e-4, 1e-12), -2.0, 2.0)

        p = expit(np.clip(a[gid_tr] + base_off_tr + gamma * pc, -12.0, 12.0))
        v = w_tr * np.maximum(p * (1.0 - p), 1e-5)
        r = w_tr * (y_tr - p)
        vg = np.maximum(np.bincount(gid_tr, weights=v, minlength=ng_tr), 1e-12)
        pc_c = pc - (np.bincount(gid_tr, weights=v * pc, minlength=ng_tr) / vg)[gid_tr]
        h_g = float(np.sum(v * pc_c * pc_c)) + 1.0
        g_g = float(np.sum(pc_c * r))
        gamma += float(np.clip(g_g / h_g, -1.0, 1.0))
    gamma = float(np.clip(gamma, 0.0, 2.0))
    return gamma, gamma * pc_te


def run_partA_yeast_blackbox_benchmark(ds: Dict) -> Dict:
    """Exact same 5-fold unseen-gene split as v0.1/v0.2 (seed=202605) comparing O1, GBDT(d4/d6), MLP, v0.3, and v0.3+GBDT."""
    print("\n=== Part A: Yeast GSE89704 5-Fold Unseen-Gene CV — WEFT-Ribo v0.3 vs Black-Box GBDT & MLP ===", flush=True)
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    kt, nt = ds["k_eif5ad"], ds["n_tot"]
    y_rate = kt / np.maximum(nt, 1.0)
    Xa = CODON_TO_AA[X]

    X_gbdt = build_gbdt_features(X, Xa)
    X_mlp = build_mlp_features(Xa)
    cat_cols = list(range(14))

    adj_aa_specs = [(Xa[:, 5] * 20 + Xa[:, 6], 400, 25), (Xa[:, 4] * 20 + Xa[:, 5], 400, 25)]
    adj_syn_specs = [(X[:, 5] * 61 + X[:, 6], 3721, 20), (X[:, 4] * 61 + X[:, 5], 3721, 20)]
    nonadj_pairs = [(i, j) for i, j in combinations(range(7), 2) if (i, j) not in ((5, 6), (4, 5))]
    nonadj_aa_specs = [(Xa[:, i] * 20 + Xa[:, j], 400, 25) for i, j in nonadj_pairs]
    tri_aa_specs = [(Xa[:, 4] * 400 + Xa[:, 5] * 20 + Xa[:, 6], 8000, 20)]

    rng = np.random.default_rng(202605)
    g_perm = rng.permutation(ng)
    g_fold = np.zeros(ng, dtype=np.int32)
    for idx, g in enumerate(g_perm):
        g_fold[g] = idx % 5
    site_fold = g_fold[gid]

    fold_rows = []
    for f in range(5):
        t_f = time.time()
        tr = site_fold != f
        te = site_fold == f

        def remap_g(mask: np.ndarray) -> Tuple[np.ndarray, int]:
            u = np.unique(gid[mask])
            mp = {int(g): i for i, g in enumerate(u)}
            return np.array([mp[int(g)] for g in gid[mask]], dtype=np.int32), len(u)

        gid_tr, ng_tr = remap_g(tr)
        gid_te, ng_te = remap_g(te)

        Z1 = encode_order1_design(X, mode="codon", tr_mask=tr)
        m_init = fit_cond_binomial_with_gene_fe(Z1[tr], kt[tr], nt[tr], gid_tr, ng_tr, np.minimum(nt[tr], 25.0), ridge=20.0, max_iter=6)
        w_tr, rho_hat = estimate_qb_weights(kt[tr], nt[tr], m_init["p"])
        w_te = nt[te] / (1.0 + rho_hat * np.maximum(nt[te] - 1.0, 0.0))
        tbl_tr = fit_site_harmonic_tables(Xa[tr], weights=w_tr)

        def screen(specs: List[Tuple], r_vec: np.ndarray, z_thr: float, eb_lam: float, max_cols: int = 80) -> Tuple[np.ndarray, np.ndarray]:
            r_sq = r_vec * r_vec
            r_sum = float(np.sum(r_vec))
            n_tr = int(np.sum(tr))
            cands = []
            for code_arr, K, min_cnt in specs:
                c_tr = code_arr[tr]
                cnt = np.bincount(c_tr, minlength=K)
                s1 = np.bincount(c_tr, weights=r_vec, minlength=K)
                s2 = np.bincount(c_tr, weights=r_sq, minlength=K)
                mu = cnt / float(n_tr)
                num = s1 - mu * r_sum
                z_pre = np.abs(num) / np.sqrt(np.maximum(s2, 1e-12))
                for cid in np.flatnonzero((cnt >= min_cnt) & (z_pre >= 2.2)):
                    ind_tr = (c_tr == cid).astype(np.float64) - mu[cid]
                    gs = np.bincount(gid_tr, weights=ind_tr * r_vec, minlength=ng_tr)
                    z_g = float(np.sum(gs) / np.sqrt(max(float(np.sum(gs * gs)), 1e-12)))
                    if abs(z_g) >= z_thr:
                        cands.append((abs(z_g), code_arr, int(cid), float(mu[cid])))
            cands.sort(key=lambda x: -x[0])
            kept = cands[:max_cols]
            if not kept:
                return np.empty((n_tr, 0)), np.empty((int(np.sum(te)), 0))
            tr_c, te_c = [], []
            for az, carr, cid, mu_c in kept:
                eff_lam = eb_lam / max(az * az - z_thr * z_thr + 1.0, 1.0)
                sc = 1.0 / np.sqrt(max(eff_lam, 3.0))
                tr_c.append(((carr[tr] == cid).astype(np.float64) - mu_c) * sc)
                te_c.append(((carr[te] == cid).astype(np.float64) - mu_c) * sc)
            return np.column_stack(tr_c), np.column_stack(te_c)

        def fit_model(tr_p: List[np.ndarray], te_p: List[np.ndarray]) -> Tuple[float, Dict, np.ndarray, np.ndarray]:
            Z_tr, Z_te = np.hstack(tr_p), np.hstack(te_p)
            m = fit_cond_binomial_with_gene_fe(Z_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, ridge=1.0, max_iter=10)
            off_tr = Z_tr @ m["beta"]
            off_te = Z_te @ m["beta"]
            qll = eval_qll_given_offset(off_te, y_rate[te], w_te, gid_te, ng_te)
            return qll, m, off_tr, off_te

        base_tr, base_te = Z1[tr] / np.sqrt(40.0), Z1[te] / np.sqrt(40.0)
        ll_o1, m_o1, off_o1_tr, off_o1_te = fit_model([base_tr], [base_te])

        p1_tr = np.clip(m_o1["p"], 0.02, 0.98)
        v1_tr = w_tr * p1_tr * (1.0 - p1_tr)
        z_res1 = np.clip((y_rate[tr] - p1_tr) / (p1_tr * (1.0 - p1_tr)), -4.0, 4.0)

        gbdt4 = HistGradientBoostingRegressor(
            max_depth=4, max_iter=250, learning_rate=0.05, min_samples_leaf=50,
            l2_regularization=15.0, categorical_features=cat_cols, random_state=100 + f,
        )
        gbdt4.fit(X_gbdt[tr], z_res1, sample_weight=v1_tr)
        _, delta_gbdt4_te = calibrate_additive_offset_on_train(
            off_o1_tr, gbdt4.predict(X_gbdt[tr]), gbdt4.predict(X_gbdt[te]),
            kt[tr], nt[tr], gid_tr, ng_tr, w_tr,
        )
        ll_gbdt4 = eval_qll_given_offset(off_o1_te + delta_gbdt4_te, y_rate[te], w_te, gid_te, ng_te)

        gbdt6 = HistGradientBoostingRegressor(
            max_depth=6, max_iter=300, learning_rate=0.04, min_samples_leaf=40,
            l2_regularization=15.0, categorical_features=cat_cols, random_state=200 + f,
        )
        gbdt6.fit(X_gbdt[tr], z_res1, sample_weight=v1_tr)
        _, delta_gbdt6_te = calibrate_additive_offset_on_train(
            off_o1_tr, gbdt6.predict(X_gbdt[tr]), gbdt6.predict(X_gbdt[te]),
            kt[tr], nt[tr], gid_tr, ng_tr, w_tr,
        )
        ll_gbdt6 = eval_qll_given_offset(off_o1_te + delta_gbdt6_te, y_rate[te], w_te, gid_te, ng_te)

        rng_m = np.random.default_rng(300 + f)
        probs_v1 = v1_tr / float(np.sum(v1_tr))
        idx_resamp = rng_m.choice(int(np.sum(tr)), size=int(np.sum(tr)), replace=True, p=probs_v1)
        mlp = MLPRegressor(
            hidden_layer_sizes=(128, 64), activation="relu", alpha=2.0,
            batch_size=512, learning_rate_init=1e-3, max_iter=30,
            early_stopping=True, validation_fraction=0.1, n_iter_no_change=5, random_state=300 + f,
        )
        mlp.fit(X_mlp[tr][idx_resamp], z_res1[idx_resamp])
        _, delta_mlp_te = calibrate_additive_offset_on_train(
            off_o1_tr, mlp.predict(X_mlp[tr]), mlp.predict(X_mlp[te]),
            kt[tr], nt[tr], gid_tr, ng_tr, w_tr,
        )
        ll_mlp = eval_qll_given_offset(off_o1_te + delta_mlp_te, y_rate[te], w_te, gid_te, ng_te)

        h_adj_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        h_adj_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        _, m_ha, _, _ = fit_model([base_tr, h_adj_tr], [base_te, h_adj_te])
        spa_tr, spa_te = screen(adj_aa_specs + adj_syn_specs, w_tr * (y_rate[tr] - m_ha["p"]), 3.3, 30.0)

        h_na_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        h_na_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        _, m_nah, _, _ = fit_model([base_tr, h_adj_tr, spa_tr, h_na_tr], [base_te, h_adj_te, spa_te, h_na_te])
        spn_tr, spn_te = screen(nonadj_aa_specs, w_tr * (y_rate[tr] - m_nah["p"]), 3.5, 35.0)
        _, m_o2, _, _ = fit_model([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te])
        r_o2 = w_tr * (y_rate[tr] - m_o2["p"])

        H3_tr_raw = eval_harmonic_triad_design(Xa[tr], tbl_tr, 4, 5, 6)
        H3_te_raw = eval_harmonic_triad_design(Xa[te], tbl_tr, 4, 5, 6)
        z2_sum = 0.0
        for col_k in range(64):
            gs = np.bincount(gid_tr, weights=H3_tr_raw[:, col_k] * r_o2, minlength=ng_tr)
            vk = float(np.sum(gs * gs))
            if vk > 1e-12:
                z2_sum += (float(np.sum(gs)) ** 2) / vk
        eb_tau = np.sqrt(max(0.0, (z2_sum - 64.0) / z2_sum)) if z2_sum > 86.6 else 0.0
        if eb_tau > 0.0:
            h3_tr = H3_tr_raw * (eb_tau / np.sqrt(140.0))
            h3_te = H3_te_raw * (eb_tau / np.sqrt(140.0))
            _, m_o3h, _, _ = fit_model([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te, h3_te])
            sp3_tr, sp3_te = screen(tri_aa_specs, w_tr * (y_rate[tr] - m_o3h["p"]), 3.3, 30.0)
            ll_v3, m_v3, off_v3_tr, off_v3_te = fit_model(
                [base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_tr, sp3_tr],
                [base_te, h_adj_te, spa_te, h_na_te, spn_te, h3_te, sp3_te],
            )
        else:
            sp3_tr, sp3_te = screen(tri_aa_specs, r_o2, 3.3, 30.0)
            ll_v3, m_v3, off_v3_tr, off_v3_te = fit_model(
                [base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, sp3_tr],
                [base_te, h_adj_te, spa_te, h_na_te, spn_te, sp3_te],
            )

        pv3_tr = np.clip(m_v3["p"], 0.02, 0.98)
        vv3_tr = w_tr * pv3_tr * (1.0 - pv3_tr)
        z_res_v3 = np.clip((y_rate[tr] - pv3_tr) / (pv3_tr * (1.0 - pv3_tr)), -4.0, 4.0)
        gbdt_res = HistGradientBoostingRegressor(
            max_depth=6, max_iter=250, learning_rate=0.04, min_samples_leaf=50,
            l2_regularization=20.0, categorical_features=cat_cols, random_state=400 + f,
        )
        gbdt_res.fit(X_gbdt[tr], z_res_v3, sample_weight=vv3_tr)
        _, delta_res_te = calibrate_additive_offset_on_train(
            off_v3_tr, gbdt_res.predict(X_gbdt[tr]), gbdt_res.predict(X_gbdt[te]),
            kt[tr], nt[tr], gid_tr, ng_tr, w_tr,
        )
        ll_v3_plus_gbdt = eval_qll_given_offset(off_v3_te + delta_res_te, y_rate[te], w_te, gid_te, ng_te)

        row = {
            "fold": f, "o3_tr_z2": round(z2_sum, 1), "eb_tau": round(eb_tau, 3),
            "dLL_gbdt_d4_vs_o1": round(ll_gbdt4 - ll_o1, 2),
            "dLL_gbdt_d6_vs_o1": round(ll_gbdt6 - ll_o1, 2),
            "dLL_mlp_vs_o1": round(ll_mlp - ll_o1, 2),
            "dLL_v3_vs_o1": round(ll_v3 - ll_o1, 2),
            "dLL_v3_plus_gbdt_vs_o1": round(ll_v3_plus_gbdt - ll_o1, 2),
            "dLL_v3_vs_gbdt_d6": round(ll_v3 - ll_gbdt6, 2),
            "dLL_v3_vs_mlp": round(ll_v3 - ll_mlp, 2),
            "dLL_residual_gbdt_over_v3": round(ll_v3_plus_gbdt - ll_v3, 2),
            "sec": round(time.time() - t_f, 1),
        }
        fold_rows.append(row)
        print(
            f"  [Fold {f}] GBDT(d4)={row['dLL_gbdt_d4_vs_o1']:+.1f} | GBDT(d6)={row['dLL_gbdt_d6_vs_o1']:+.1f} | "
            f"MLP={row['dLL_mlp_vs_o1']:+.1f} | WEFT-v0.3={row['dLL_v3_vs_o1']:+.1f} | "
            f"v0.3+GBDT={row['dLL_v3_plus_gbdt_vs_o1']:+.1f} (resid={row['dLL_residual_gbdt_over_v3']:+.1f}) [{row['sec']}s]",
            flush=True,
        )

    keys = [
        "dLL_gbdt_d4_vs_o1", "dLL_gbdt_d6_vs_o1", "dLL_mlp_vs_o1",
        "dLL_v3_vs_o1", "dLL_v3_plus_gbdt_vs_o1",
        "dLL_v3_vs_gbdt_d6", "dLL_v3_vs_mlp", "dLL_residual_gbdt_over_v3",
    ]
    summary = {f"total_{k}": round(sum(r[k] for r in fold_rows), 2) for k in keys}
    summary["folds_v3_beats_gbdt_d6"] = sum(1 for r in fold_rows if r["dLL_v3_vs_gbdt_d6"] > 0)
    summary["folds_v3_beats_mlp"] = sum(1 for r in fold_rows if r["dLL_v3_vs_mlp"] > 0)
    v3_tot = summary["total_dLL_v3_vs_o1"]
    ceil_tot = max(summary["total_dLL_v3_plus_gbdt_vs_o1"], 1.0)
    summary["pct_nonlinear_ceiling_captured_by_v3"] = round(100.0 * v3_tot / ceil_tot, 2)
    print(f"  [Part A Summary] {summary}", flush=True)
    return {"folds": fold_rows, "summary": summary}


def run_partB_ecoli_defp_lb(ds_yeast: Dict) -> Dict:
    """Part B: E. coli Δefp in Rich LB Media (GSE64488_RAW.tar, zero MOPS starvation!) + Cross-Kingdom Transfer."""
    print("\n=== Part B: E. coli Δefp Rich LB-Media Check (GSE64488, DEV ORFs ONLY!) ===", flush=True)
    ec_genome = load_ecoli_genome()
    ec_orfs, ec_orf_counts = load_ecoli_dev_orfs(ec_genome)
    g_len = len(ec_genome)

    lb_files = {
        "wt_lb1": ("GSM1572273_cw26_plus.wig.gz", "GSM1572273_cw26_minus.wig.gz"),
        "wt_lb2": ("GSM1572275_cw30_plus.wig.gz", "GSM1572275_cw30_minus.wig.gz"),
        "efp_lb1": ("GSM1572274_cw28_plus.wig.gz", "GSM1572274_cw28_minus.wig.gz"),
        "efp_lb2": ("GSM1572277_cw33_plus.wig.gz", "GSM1572277_cw33_minus.wig.gz"),
    }
    lb_libs = {}
    with tarfile.open(TAR_64488, "r") as tf:
        for k, (fp, fm) in lb_files.items():
            f_arr, qf = load_ecoli_fixedstep_wig(tf, fp, g_len)
            r_arr, _ = load_ecoli_fixedstep_wig(tf, fm, g_len)
            lb_libs[k] = (f_arr, r_arr)
            print(f"  [{k:7s}] exact recovered reads={int(f_arr.sum() + r_arr.sum()):,} (q={qf:.5f})", flush=True)

    cal_lb = calibrate_ecoli_asite(ec_orfs, lb_libs["wt_lb1"][0], lb_libs["wt_lb1"][1])
    delta_lb = cal_lb["calibrated_delta_nt"]
    print(f"  GSE64488 LB calibration: {cal_lb}", flush=True)

    ds_lb = extract_ecoli_dataset(
        ec_orfs,
        lb_libs["efp_lb1"][0] + lb_libs["efp_lb2"][0], lb_libs["efp_lb1"][1] + lb_libs["efp_lb2"][1],
        lb_libs["wt_lb1"][0] + lb_libs["wt_lb2"][0], lb_libs["wt_lb1"][1] + lb_libs["wt_lb2"][1],
        delta_lb, sum_3nt=True, min_tot_reads=20.0,
    )
    print(f"  Extracted Δefp (LB) DEV: N={len(ds_lb['X']):,} sites across {ds_lb['n_genes']:,} genes (top-50={ds_lb['top50_gene_read_share']*100:.1f}%)", flush=True)

    ds_wt_null = extract_ecoli_dataset(
        ec_orfs, lb_libs["wt_lb1"][0], lb_libs["wt_lb1"][1], lb_libs["wt_lb2"][0], lb_libs["wt_lb2"][1],
        delta_lb, sum_3nt=True, min_tot_reads=15.0,
    )
    o2_null = scan_o2_harmonic_skat(
        ds_wt_null["X"], ds_wt_null["kt"], ds_wt_null["nt"],
        ds_wt_null["gene_id"], ds_wt_null["n_genes"], ds_wt_null["gene_id"], ds_wt_null["n_genes"],
        n_boot=300, min_cell_n=20, seed=4010,
    )
    o3_null = test_o3_triad_harmonic_skat(
        ds_wt_null["X"], ds_wt_null["kt"], ds_wt_null["nt"],
        ds_wt_null["gene_id"], ds_wt_null["n_genes"], ds_wt_null["gene_id"], ds_wt_null["n_genes"],
        triad=(4, 5, 6), n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=4011,
    )
    print(
        f"  [Δefp LB WT1 vs WT2 Null] O2: max_Harm16={np.max(o2_null['t_harm']):.1f} (sig={int(np.sum(o2_null['p_fwer_harm']<=0.05))}/21), "
        f"max_SKAT1={np.max(o2_null['t_skat']):.1f} (sig={int(np.sum(o2_null['p_fwer_skat']<=0.05))}/21) | "
        f"O3: Harm64={o3_null['t_harm_64df']:.1f} (p={o3_null['p_harm_64df']:.4f}), SKAT1={o3_null['t_skat_1df']:.1f} (p={o3_null['p_skat_1df']:.4f})",
        flush=True,
    )

    o2_lb = scan_o2_harmonic_skat(
        ds_lb["X"], ds_lb["kt"], ds_lb["nt"],
        ds_lb["gene_id"], ds_lb["n_genes"], ds_lb["gene_id"], ds_lb["n_genes"],
        n_boot=300, min_cell_n=20, seed=4020,
    )
    o2_top = []
    for idx in np.argsort(-o2_lb["t_harm"])[:6]:
        i, j = o2_lb["pairs"][idx]
        spikes = [f"{AA_20[c // 20]}-{AA_20[c % 20]}({zs:+.1f})" for c, zs, _ in o2_lb["top_cells_all"][idx][:4]]
        o2_top.append({
            "pair": f"({i-6},{j-6})", "t_harm_16df": round(float(o2_lb["t_harm"][idx]), 2),
            "p_fwer_harm": round(float(o2_lb["p_fwer_harm"][idx]), 4),
            "t_skat_1df": round(float(o2_lb["t_skat"][idx]), 2),
            "p_fwer_skat": round(float(o2_lb["p_fwer_skat"][idx]), 4),
            "top_bperp_spikes": spikes,
        })
    print(f"  [Δefp LB vs WT O2] rho={o2_lb['rho_hat']:.4f} | Harm16 sig={int(np.sum(o2_lb['p_fwer_harm']<=0.05))}/21 | SKAT1 sig={int(np.sum(o2_lb['p_fwer_skat']<=0.05))}/21", flush=True)
    for r in o2_top[:5]:
        print(f"    {r['pair']:7s}: Harm16={r['t_harm_16df']:6.1f} (p={r['p_fwer_harm']:.4f}) | SKAT1={r['t_skat_1df']:7.1f} (p={r['p_fwer_skat']:.4f}) | {r['top_bperp_spikes']}", flush=True)

    o3_lb = test_o3_triad_harmonic_skat(
        ds_lb["X"], ds_lb["kt"], ds_lb["nt"],
        ds_lb["gene_id"], ds_lb["n_genes"], ds_lb["gene_id"], ds_lb["n_genes"],
        triad=(4, 5, 6), n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=4021,
    )
    print(
        f"  [Δefp LB vs WT O3 (-2,-1,0)] Harm64={o3_lb['t_harm_64df']:.1f} (p={o3_lb['p_harm_64df']:.4f}) | "
        f"SKAT1={o3_lb['t_skat_1df']:.1f} (p={o3_lb['p_skat_1df']:.4f}) | top={o3_lb['top_bperp_tripeptides'][:8]}",
        flush=True,
    )

    cv_lb = eval_5fold_cv_with_eb_o3(ds_lb, seed=202644)
    print(f"  [Δefp LB 5-Fold CV] {cv_lb['summary']}", flush=True)

    prof_y = fit_universal_harmonic_profile(ds_yeast)
    prof_lb = fit_universal_harmonic_profile(ds_lb)
    r2, p2 = pearsonr(prof_y["beta_o2_48"], prof_lb["beta_o2_48"])
    r3, p3 = pearsonr(prof_y["beta_o3_64"], prof_lb["beta_o3_64"])
    zs_y2e = eval_zeroshot_transfer_z(prof_y["beta_o2_48"], prof_y["beta_o3_64"], ds_lb)
    zs_e2y = eval_zeroshot_transfer_z(prof_lb["beta_o2_48"], prof_lb["beta_o3_64"], ds_yeast)
    xfer = {
        "o2_48_pearson_r": round(float(r2), 4), "o2_48_p": float(f"{p2:.2e}"),
        "o3_64_pearson_r": round(float(r3), 4), "o3_64_p": float(f"{p3:.2e}"),
        "zeroshot_yeast_to_ecoli_lb": zs_y2e,
        "zeroshot_ecoli_lb_to_yeast": zs_e2y,
    }
    print(f"  [Yeast eIF5A <-> E. coli Δefp (LB) Cross-Kingdom] {xfer}", flush=True)

    return {
        "orf_counts": ec_orf_counts,
        "calibration": cal_lb,
        "n_dev_sites": int(len(ds_lb["X"])),
        "n_dev_genes": int(ds_lb["n_genes"]),
        "wt1_vs_wt2_null": {
            "o2_max_harm16": round(float(np.max(o2_null["t_harm"])), 2),
            "o2_n_sig_harm16": int(np.sum(o2_null["p_fwer_harm"] <= 0.05)),
            "o2_max_skat1": round(float(np.max(o2_null["t_skat"])), 2),
            "o2_n_sig_skat1": int(np.sum(o2_null["p_fwer_skat"] <= 0.05)),
            "o3_harm64": o3_null["t_harm_64df"], "o3_p_harm64": o3_null["p_harm_64df"],
            "o3_skat1": o3_null["t_skat_1df"], "o3_p_skat1": o3_null["p_skat_1df"],
        },
        "o2_scan": {
            "rho_hat": round(o2_lb["rho_hat"], 4),
            "n_sig_harm16": int(np.sum(o2_lb["p_fwer_harm"] <= 0.05)),
            "n_sig_skat1": int(np.sum(o2_lb["p_fwer_skat"] <= 0.05)),
            "top_pairs": o2_top,
        },
        "o3_epa": o3_lb,
        "cv_5fold_eb_o3": cv_lb,
        "cross_kingdom_yeast_eif5a_vs_ecoli_defp_lb": xfer,
    }


def main() -> None:
    t0 = time.time()
    print("=== Loading Yeast GSE89704 DEV Dataset (FIRST-LINE VAULT GUARD!) ===", flush=True)
    y_genome, y_acc = load_saccer3_genome()
    y_orfs, y_orf_counts = load_dev_single_exon_orfs(y_genome, y_acc)
    y_lens = {k: len(v) for k, v in y_genome.items()}
    y_libs = {}
    with tarfile.open(TAR_YEAST, "r") as tf:
        for k, (fp, fm) in [
            ("WT1", ("GSM2387084_WT1HS_plus.wig.gz", "GSM2387084_WT1HS_minus.wig.gz")),
            ("WT2", ("GSM2532891_WT2HS_plus.wig.gz", "GSM2532891_WT2HS_minus.wig.gz")),
            ("d1", ("GSM2387085_eIF5Ad1HS_plus.wig.gz", "GSM2387085_eIF5Ad1HS_minus.wig.gz")),
            ("d2", ("GSM2532892_eIF5Ad2HS_plus.wig.gz", "GSM2532892_eIF5Ad2HS_minus.wig.gz")),
        ]:
            y_libs[k] = (load_wig_integer_counts(tf, fp, y_lens)[0], load_wig_integer_counts(tf, fm, y_lens)[0])
    y_cal = calibrate_asite_offset(y_orfs, y_libs["WT1"][0], y_libs["WT1"][1])
    ds_yeast_raw = extract_codon_window_dataset(y_orfs, y_libs, y_cal["calibrated_asite_delta_nt"], min_tot_reads=20)
    ds_yeast_std = {
        "X": ds_yeast_raw["X"], "gene_id": ds_yeast_raw["gene_id"], "n_genes": ds_yeast_raw["n_genes"],
        "kt": ds_yeast_raw["k_eif5ad"], "nt": ds_yeast_raw["n_tot"],
    }

    part_a = run_partA_yeast_blackbox_benchmark(ds_yeast_raw)
    part_b = run_partB_ecoli_defp_lb(ds_yeast_std)

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "yeast_orf_counts": y_orf_counts,
        "partA_yeast_blackbox_comparators": part_a,
        "partB_ecoli_defp_lb_media": part_b,
    }
    out_path = RESULTS_DIR / "v03_ribo_audit1_polish.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

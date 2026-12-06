#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) v0.2 — Yeast RNase I DEV Benchmark (GSE89704 eIF5A Depletion).

Upgrades over v0.1:
  1. Batch-Stratified Conditional-Binomial dd (B1: d1 vs WT1, B2: d2 vs WT2) with separate
     per-gene x batch fixed effects alpha_{g,b} and pooled QB overdispersion rho_hat, while
     clustering the Rademacher wild bootstrap at the GENE level (same sign across B1 & B2!).
  2. Exit-Tunnel Biophysical Harmonic (r=4: Charge, Bulk, Pro/Gly Kink, Hydrophobicity)
     + 1-df Gene-Clustered B^perp SKAT:
       - Order-2 (21 pairs in -6..0): 16-df Harmonic + 1-df B^perp SKAT (400 AA cells)
       - Order-3 tripeptides (-2,-1,0) & (-3,-2,-1): 64-df Harmonic + 1-df B^perp SKAT (8,000 cells),
         conditioning on Order-1 + all 3 pairwise Order-2 harmonics & active AA-pair faces!
  3. Replicate Concordance Audit: reports independent B1 vs B2 Z-scores for top B^perp spikes.
  4. Strictly Held-Out Unseen-Gene 5-Fold CV dLL (Inside DEV) + B1 <-> B2 Cross-Batch CV:
       Head-to-head ablation:
         - O1 (420 codon main effects)
         - O1 + iXnos-Adj (dense ridge-shrunk adjacent AA pairs (-1,0) & (-2,-1) + adj syn)
         - v0.1 Adaptive Sparse EB (G6 + AA + G6^3 + AA^3)
         - v0.2 Biophysical Harmonic (O2 16-df + O3 64-df) + B^perp Sparse Spike EB

STRICT VAULT GOVERNANCE:
  - Uses load_dev_single_exon_orfs() from ribo_v01_gateB_yeast_dev.py (MANDATORY FIRST-LINE
    PARSER VAULT GUARD: rejects all ORFs with ribo_gene_split(orf_id) != 'DEV').
  - VAL_DEV and VAULT_FINAL remain logically sealed by first-line parser guard.

Writes:
  workspaces/05_weft_ribo/results/v02_ribo_yeast_dev.json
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

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import (  # noqa: E402
    AA_20, CODON_TO_AA, CODON_TO_G6, G6_NAMES,
    encode_order1_design,
    estimate_qb_weights,
    fit_cond_binomial_with_gene_fe,
)
from ribo_v01_gateB_yeast_dev import (  # noqa: E402
    RESULTS_DIR, TAR_PATH,
    calibrate_asite_offset,
    extract_codon_window_dataset,
    load_dev_single_exon_orfs,
    load_saccer3_genome,
    load_wig_integer_counts,
)
from ribo_v02_harmonic_skat_gate import (  # noqa: E402
    TUNNEL_AXIS_NAMES,
    engine_sha256,
    eval_harmonic_pair_design,
    eval_harmonic_triad_design,
    fit_site_harmonic_tables,
    scan_o2_harmonic_skat,
    test_o3_triad_harmonic_skat,
)


def build_batch_stratified_arrays(ds: Dict, min_batch_reads: int = 8) -> Dict:
    """Stack B1 (d1 vs WT1) and B2 (d2 vs WT2) observations with separate gene x batch FEs
    while keeping `gene_id` as the shared gene-level cluster ID!"""
    n1 = ds["d1"] + ds["wt1"]
    n2 = ds["d2"] + ds["wt2"]
    m1 = n1 >= min_batch_reads
    m2 = n2 >= min_batch_reads

    X_st = np.vstack([ds["X"][m1], ds["X"][m2]])
    kt_st = np.concatenate([ds["d1"][m1], ds["d2"][m2]])
    nt_st = np.concatenate([n1[m1], n2[m2]])
    gid_raw = np.concatenate([ds["gene_id"][m1], ds["gene_id"][m2]])
    batch_id = np.concatenate([
        np.zeros(int(m1.sum()), dtype=np.int32),
        np.ones(int(m2.sum()), dtype=np.int32),
    ])

    # Remap gene_id cleanly
    u_g = np.unique(gid_raw)
    mp_g = {int(g): i for i, g in enumerate(u_g)}
    gid_st = np.array([mp_g[int(g)] for g in gid_raw], dtype=np.int32)

    # Remap (gene_id, batch_id) -> compact fe_id
    fe_raw = gid_st * 2 + batch_id
    u_fe = np.unique(fe_raw)
    mp_fe = {int(f): i for i, f in enumerate(u_fe)}
    fe_id = np.array([mp_fe[int(f)] for f in fe_raw], dtype=np.int32)

    return {
        "X": X_st, "kt": kt_st, "nt": nt_st,
        "gene_id": gid_st, "n_genes": len(u_g),
        "fe_id": fe_id, "n_fe": len(u_fe),
        "batch_id": batch_id,
        "n_b1": int(m1.sum()), "n_b2": int(m2.sum()),
    }


def compute_batch_concordance_z(
    ds: Dict,
    motifs: List[Tuple[str, np.ndarray]],
) -> List[Dict]:
    """Compute independent gene-clustered Z-scores in B1 (d1 vs WT1) and B2 (d2 vs WT2)
    on Order-1+Order-2 residuals for a list of (name, boolean_mask) motifs."""
    out = []
    # Fit separate O1+O2-face models in B1 and B2 once
    resids = {}
    for bname, k_t_all, k_c_all in [
        ("B1", ds["d1"], ds["wt1"]),
        ("B2", ds["d2"], ds["wt2"]),
    ]:
        n_all = k_t_all + k_c_all
        m = n_all >= 8
        Xb, ktb, ntb = ds["X"][m], k_t_all[m], n_all[m]
        gid_raw = ds["gene_id"][m]
        u_g = np.unique(gid_raw)
        mp = {int(g): i for i, g in enumerate(u_g)}
        gid_b = np.array([mp[int(g)] for g in gid_raw], dtype=np.int32)
        Z1 = encode_order1_design(Xb, mode="codon")
        m0 = fit_cond_binomial_with_gene_fe(Z1, ktb, ntb, gid_b, len(u_g), np.minimum(ntb, 25.0), ridge=20.0, max_iter=6)
        wb, _ = estimate_qb_weights(ktb, ntb, m0["p"])
        # Include 3 pairwise O2 harmonics on (-2,-1,0) so O3 concordance is post-O2-harmonic!
        Xa_b = CODON_TO_AA[Xb]
        tbl_b = fit_site_harmonic_tables(Xa_b, weights=wb)
        H_o2 = np.hstack([
            eval_harmonic_pair_design(Xa_b, tbl_b, 4, 5),
            eval_harmonic_pair_design(Xa_b, tbl_b, 5, 6),
            eval_harmonic_pair_design(Xa_b, tbl_b, 4, 6),
        ])
        Z_b = np.hstack([Z1, H_o2])
        m1 = fit_cond_binomial_with_gene_fe(Z_b, ktb, ntb, gid_b, len(u_g), wb, ridge=20.0, max_iter=8)
        r_b = wb * (ktb / np.maximum(ntb, 1.0) - m1["p"])
        resids[bname] = (m, gid_b, len(u_g), r_b)

    for mname, full_mask in motifs:
        row = {"motif": mname, "n_dev_sites": int(full_mask.sum())}
        for bname in ("B1", "B2"):
            m, gid_b, ng_b, r_b = resids[bname]
            ind = full_mask[m].astype(np.float64)
            cnt = int(ind.sum())
            if cnt < 5:
                row[f"z_{bname}"] = 0.0
                row[f"n_{bname}"] = cnt
            else:
                xc = ind - float(ind.mean())
                gs = np.bincount(gid_b, weights=xc * r_b, minlength=ng_b)
                se = float(np.sqrt(max(float(np.sum(gs * gs)), 1e-12)))
                row[f"z_{bname}"] = round(float(np.sum(gs) / se), 2)
                row[f"n_{bname}"] = cnt
        row["concordant_sign"] = bool((row["z_B1"] * row["z_B2"]) > 0 and min(abs(row["z_B1"]), abs(row["z_B2"])) >= 2.0)
        out.append(row)
    return out


def eval_5fold_gene_cv_v02_ablation(ds: Dict) -> Dict:
    """Strictly held-out unseen-gene 5-fold CV dLL (inside DEV ORFs) comparing:
      1. O1 (420 codon main effects)
      2. O1 + iXnos-Adj (dense ridge-shrunk adjacent AA pairs (-1,0) & (-2,-1) + screened adj codon pairs)
      3. v0.1 Adaptive Sparse EB (G6 + AA + G6^3 + AA^3)
      4. v0.2 Biophysical Harmonic + B^perp Sparse Spike EB:
           - O1 + Adj-Harmonic + Adj-B^perp
           - + NonAdj-Harmonic (19 pairs x 16 df = 304 df, ridge-shrunk)
           - + NonAdj-B^perp Sparse Spikes
           - + O3-Harmonic (64 df on (-2,-1,0))
           - + O3-B^perp Sparse Spikes (8,000-cell residual spikes)
    """
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    kt, nt = ds["k_eif5ad"], ds["n_tot"]
    y_rate = kt / np.maximum(nt, 1.0)
    Xg, Xa = CODON_TO_G6[X], CODON_TO_AA[X]

    # Prebuild discrete code specs
    adj_aa_specs = [
        (Xa[:, 5] * 20 + Xa[:, 6], 400, 25),
        (Xa[:, 4] * 20 + Xa[:, 5], 400, 25),
    ]
    adj_syn_specs = [
        (X[:, 5] * 61 + X[:, 6], 3721, 20),
        (X[:, 4] * 61 + X[:, 5], 3721, 20),
    ]
    adj_v01_specs = [
        (Xg[:, 5] * 6 + Xg[:, 6], 36, 40),
        (Xg[:, 4] * 6 + Xg[:, 5], 36, 40),
    ] + adj_aa_specs + adj_syn_specs

    nonadj_pairs = [(i, j) for i, j in combinations(range(7), 2) if (i, j) not in ((5, 6), (4, 5))]
    nonadj_v01_specs = []
    nonadj_aa_specs = []
    for i, j in nonadj_pairs:
        nonadj_v01_specs.append((Xg[:, i] * 6 + Xg[:, j], 36, 40))
        nonadj_v01_specs.append((Xa[:, i] * 20 + Xa[:, j], 400, 30))
        nonadj_aa_specs.append((Xa[:, i] * 20 + Xa[:, j], 400, 25))

    tri_v01_specs = [
        (Xg[:, 4] * 36 + Xg[:, 5] * 6 + Xg[:, 6], 216, 30),
        (Xa[:, 4] * 400 + Xa[:, 5] * 20 + Xa[:, 6], 8000, 20),
    ]
    tri_aa_specs = [
        (Xa[:, 4] * 400 + Xa[:, 5] * 20 + Xa[:, 6], 8000, 20),
    ]

    # Same deterministic 5-fold gene split as v0.1 for exact apples-to-apples comparison!
    rng = np.random.default_rng(202605)
    g_perm = rng.permutation(ng)
    g_fold = np.zeros(ng, dtype=np.int32)
    for idx, g in enumerate(g_perm):
        g_fold[g] = idx % 5
    site_fold = g_fold[gid]

    fold_rows = []
    for f in range(5):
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

        # Fit biophysical harmonic tables STRICTLY on TRAIN!
        tbl_tr = fit_site_harmonic_tables(Xa[tr], weights=w_tr)

        def screen_sparse(
            specs: List[Tuple],
            r_vec: np.ndarray,
            z_thr: float,
            eb_lam: float,
            max_cols: int = 80,
        ) -> Tuple[np.ndarray, np.ndarray]:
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
                    g_s = np.bincount(gid_tr, weights=ind_tr * r_vec, minlength=ng_tr)
                    z_g = float(np.sum(g_s) / np.sqrt(max(float(np.sum(g_s * g_s)), 1e-12)))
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

        def build_dense_adj_aa(scale: float = 1.0 / np.sqrt(55.0)) -> Tuple[np.ndarray, np.ndarray]:
            """iXnos-style dense ridge-shrunk adjacent AA pairs (-1,0) & (-2,-1) (all active cells)."""
            tr_list, te_list = [], []
            for i, j in [(5, 6), (4, 5)]:
                codes = Xa[:, i] * 20 + Xa[:, j]
                cnt = np.bincount(codes[tr], minlength=400)
                act = np.flatnonzero(cnt >= 15)
                if len(act) > 1:
                    ref_c = act[np.argmax(cnt[act])]
                    act = act[act != ref_c]
                    mu = cnt[act] / float(np.sum(tr))
                    remap = np.full(400, -1, dtype=np.int32)
                    remap[act] = np.arange(len(act), dtype=np.int32)
                    # Train
                    D_tr = np.zeros((int(np.sum(tr)), len(act)), dtype=np.float64)
                    id_tr = remap[codes[tr]]
                    m_tr = id_tr >= 0
                    D_tr[np.flatnonzero(m_tr), id_tr[m_tr]] = 1.0
                    D_tr = (D_tr - mu[None, :]) * scale
                    # Test
                    D_te = np.zeros((int(np.sum(te)), len(act)), dtype=np.float64)
                    id_te = remap[codes[te]]
                    m_te = id_te >= 0
                    D_te[np.flatnonzero(m_te), id_te[m_te]] = 1.0
                    D_te = (D_te - mu[None, :]) * scale
                    tr_list.append(D_tr)
                    te_list.append(D_te)
            return np.hstack(tr_list), np.hstack(te_list)

        def fit_eval(tr_parts: List[np.ndarray], te_parts: List[np.ndarray]) -> Tuple[float, np.ndarray]:
            Z_tr = np.hstack(tr_parts)
            Z_te = np.hstack(te_parts)
            m = fit_cond_binomial_with_gene_fe(Z_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, ridge=1.0, max_iter=10)
            off = Z_te @ m["beta"]
            a_te = np.zeros(ng_te, dtype=np.float64)
            for _ in range(8):
                p = expit(np.clip(a_te[gid_te] + off, -12.0, 12.0))
                v = w_te * np.maximum(p * (1.0 - p), 1e-5)
                r = w_te * (y_rate[te] - p)
                a_te += np.clip(
                    np.bincount(gid_te, weights=r, minlength=ng_te) / np.maximum(np.bincount(gid_te, weights=v, minlength=ng_te) + 1e-4, 1e-12),
                    -2.0, 2.0,
                )
            p = np.clip(expit(np.clip(a_te[gid_te] + off, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
            qll = float(np.sum(w_te * (y_rate[te] * np.log(p) + (1.0 - y_rate[te]) * np.log(1.0 - p))))
            return qll, w_tr * (y_rate[tr] - m["p"])

        # 1. Order-1 baseline
        base_tr, base_te = Z1[tr] / np.sqrt(40.0), Z1[te] / np.sqrt(40.0)
        ll_o1, r_o1 = fit_eval([base_tr], [base_te])

        # 2. Strong Incumbent: O1 + iXnos-style dense ridge adjacent AA pairs + screened adj syn
        ix_aa_tr, ix_aa_te = build_dense_adj_aa(scale=1.0 / np.sqrt(55.0))
        _, r_ix0 = fit_eval([base_tr, ix_aa_tr], [base_te, ix_aa_te])
        ix_syn_tr, ix_syn_te = screen_sparse(adj_syn_specs, r_ix0, z_thr=3.3, eb_lam=30.0)
        ll_ixnos_adj, _ = fit_eval([base_tr, ix_aa_tr, ix_syn_tr], [base_te, ix_aa_te, ix_syn_te])

        # 3. v0.1 Adaptive Sparse EB (G6 + AA + G6^3 + AA^3)
        v1_adj_tr, v1_adj_te = screen_sparse(adj_v01_specs, r_o1, z_thr=3.3, eb_lam=30.0)
        ll_v1_adj, r_v1_adj = fit_eval([base_tr, v1_adj_tr], [base_te, v1_adj_te])
        v1_na_tr, v1_na_te = screen_sparse(nonadj_v01_specs, r_v1_adj, z_thr=3.5, eb_lam=35.0)
        ll_v1_o2, r_v1_o2 = fit_eval([base_tr, v1_adj_tr, v1_na_tr], [base_te, v1_adj_te, v1_na_te])
        v1_tri_tr, v1_tri_te = screen_sparse(tri_v01_specs, r_v1_o2, z_thr=3.3, eb_lam=30.0)
        ll_v1_full, _ = fit_eval([base_tr, v1_adj_tr, v1_na_tr, v1_tri_tr], [base_te, v1_adj_te, v1_na_te, v1_tri_te])

        # 4. v0.2 Biophysical Harmonic + B^perp Sparse Spike EB!
        #    4a. Adjacent Harmonics (2 x 16 = 32 df) + Adjacent B^perp Spikes (AA + syn)
        sc_h2 = 1.0 / np.sqrt(60.0)
        h_adj_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) * sc_h2
        h_adj_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) * sc_h2
        _, r_h_adj = fit_eval([base_tr, h_adj_tr], [base_te, h_adj_te])
        sp_adj_tr, sp_adj_te = screen_sparse(adj_aa_specs + adj_syn_specs, r_h_adj, z_thr=3.3, eb_lam=30.0)
        ll_v2_adj, r_v2_adj = fit_eval([base_tr, h_adj_tr, sp_adj_tr], [base_te, h_adj_te, sp_adj_te])

        #    4b. Non-Adjacent Harmonics (19 x 16 = 304 df, ridge-shrunk)
        sc_hna = 1.0 / np.sqrt(120.0)
        h_na_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in nonadj_pairs]) * sc_hna
        h_na_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in nonadj_pairs]) * sc_hna
        ll_v2_o2_harm, r_v2_o2h = fit_eval([base_tr, h_adj_tr, sp_adj_tr, h_na_tr], [base_te, h_adj_te, sp_adj_te, h_na_te])

        #    4c. + Non-Adjacent B^perp Sparse Spikes (screened on post-harmonic residual!)
        sp_na_tr, sp_na_te = screen_sparse(nonadj_aa_specs, r_v2_o2h, z_thr=3.5, eb_lam=35.0)
        ll_v2_o2_full, r_v2_o2 = fit_eval(
            [base_tr, h_adj_tr, sp_adj_tr, h_na_tr, sp_na_tr],
            [base_te, h_adj_te, sp_adj_te, h_na_te, sp_na_te],
        )

        #    4d. + Order-3 Biophysical Harmonic (64 df on (-2,-1,0), ridge-shrunk)
        sc_h3 = 1.0 / np.sqrt(140.0)
        h3_tr = eval_harmonic_triad_design(Xa[tr], tbl_tr, 4, 5, 6) * sc_h3
        h3_te = eval_harmonic_triad_design(Xa[te], tbl_tr, 4, 5, 6) * sc_h3
        ll_v2_o3_harm, r_v2_o3h = fit_eval(
            [base_tr, h_adj_tr, sp_adj_tr, h_na_tr, sp_na_tr, h3_tr],
            [base_te, h_adj_te, sp_adj_te, h_na_te, sp_na_te, h3_te],
        )

        #    4e. + Order-3 B^perp Sparse Spikes (8,000 cells screened on post-O3-harmonic residual!)
        sp_o3_tr, sp_o3_te = screen_sparse(tri_aa_specs, r_v2_o3h, z_thr=3.3, eb_lam=30.0)
        ll_v2_full, _ = fit_eval(
            [base_tr, h_adj_tr, sp_adj_tr, h_na_tr, sp_na_tr, h3_tr, sp_o3_tr],
            [base_te, h_adj_te, sp_adj_te, h_na_te, sp_na_te, h3_te, sp_o3_te],
        )

        row = {
            "fold": f,
            "rho_hat": round(rho_hat, 4),
            "dLL_ixnos_adj_vs_o1": round(ll_ixnos_adj - ll_o1, 2),
            "dLL_v1_full_vs_o1": round(ll_v1_full - ll_o1, 2),
            "dLL_v1_full_vs_ixnos_adj": round(ll_v1_full - ll_ixnos_adj, 2),
            "dLL_v2_adj_vs_o1": round(ll_v2_adj - ll_o1, 2),
            "dLL_v2_o2harm_vs_v2adj": round(ll_v2_o2_harm - ll_v2_adj, 2),
            "dLL_v2_o2bperp_vs_o2harm": round(ll_v2_o2_full - ll_v2_o2_harm, 2),
            "dLL_v2_o3harm_vs_o2full": round(ll_v2_o3_harm - ll_v2_o2_full, 2),
            "dLL_v2_o3bperp_vs_o3harm": round(ll_v2_full - ll_v2_o3_harm, 2),
            "dLL_v2_full_vs_o1": round(ll_v2_full - ll_o1, 2),
            "dLL_v2_full_vs_ixnos_adj": round(ll_v2_full - ll_ixnos_adj, 2),
            "dLL_v2_full_vs_v1_full": round(ll_v2_full - ll_v1_full, 2),
            "n_v2_spikes_adj_na_o3": [int(sp_adj_tr.shape[1]), int(sp_na_tr.shape[1]), int(sp_o3_tr.shape[1])],
        }
        fold_rows.append(row)
        print(
            f"  [Fold {f}] iXnosAdj={row['dLL_ixnos_adj_vs_o1']:+.1f} | v0.1={row['dLL_v1_full_vs_o1']:+.1f} | "
            f"v0.2={row['dLL_v2_full_vs_o1']:+.1f} (v0.2 vs v0.1={row['dLL_v2_full_vs_v1_full']:+.1f}, "
            f"v0.2 vs iXnosAdj={row['dLL_v2_full_vs_ixnos_adj']:+.1f}) | "
            f"O3_harm={row['dLL_v2_o3harm_vs_o2full']:+.1f} + O3_Bperp={row['dLL_v2_o3bperp_vs_o3harm']:+.1f}",
            flush=True,
        )

    keys_sum = [
        "dLL_ixnos_adj_vs_o1", "dLL_v1_full_vs_o1", "dLL_v1_full_vs_ixnos_adj",
        "dLL_v2_adj_vs_o1", "dLL_v2_o2harm_vs_v2adj", "dLL_v2_o2bperp_vs_o2harm",
        "dLL_v2_o3harm_vs_o2full", "dLL_v2_o3bperp_vs_o3harm",
        "dLL_v2_full_vs_o1", "dLL_v2_full_vs_ixnos_adj", "dLL_v2_full_vs_v1_full",
    ]
    summary = {f"total_{k}": round(sum(r[k] for r in fold_rows), 2) for k in keys_sum}
    summary["folds_v2_beats_v1"] = sum(1 for r in fold_rows if r["dLL_v2_full_vs_v1_full"] > 0)
    summary["folds_v2_beats_ixnos_adj"] = sum(1 for r in fold_rows if r["dLL_v2_full_vs_ixnos_adj"] > 0)
    summary["folds_o3harm_pos"] = sum(1 for r in fold_rows if r["dLL_v2_o3harm_vs_o2full"] > 0)
    summary["folds_o3bperp_pos"] = sum(1 for r in fold_rows if r["dLL_v2_o3bperp_vs_o3harm"] > 0)
    return {"folds": fold_rows, "summary": summary}


def main() -> None:
    t0 = time.time()
    print("=== 1. Loading Yeast DEV ORFs & GSE89704 Counts (FIRST-LINE VAULT GUARD!) ===", flush=True)
    genome, acc_to_chr = load_saccer3_genome()
    dev_orfs, orf_counts = load_dev_single_exon_orfs(genome, acc_to_chr)
    chrom_lens = {k: len(v) for k, v in genome.items()}
    lib_files = {
        "WT1": ("GSM2387084_WT1HS_plus.wig.gz", "GSM2387084_WT1HS_minus.wig.gz"),
        "WT2": ("GSM2532891_WT2HS_plus.wig.gz", "GSM2532891_WT2HS_minus.wig.gz"),
        "d1": ("GSM2387085_eIF5Ad1HS_plus.wig.gz", "GSM2387085_eIF5Ad1HS_minus.wig.gz"),
        "d2": ("GSM2532892_eIF5Ad2HS_plus.wig.gz", "GSM2532892_eIF5Ad2HS_minus.wig.gz"),
    }
    lib_counts = {}
    with tarfile.open(TAR_PATH, "r") as tf:
        for key, (fp, fm) in lib_files.items():
            lib_counts[key] = (
                load_wig_integer_counts(tf, fp, chrom_lens)[0],
                load_wig_integer_counts(tf, fm, chrom_lens)[0],
            )
    cal = calibrate_asite_offset(dev_orfs, lib_counts["WT1"][0], lib_counts["WT1"][1])
    ds = extract_codon_window_dataset(dev_orfs, lib_counts, cal["calibrated_asite_delta_nt"], min_tot_reads=20)
    print(f"  N={len(ds['X']):,} DEV sites across {ds['n_genes']:,} genes (A-site delta={cal['calibrated_asite_delta_nt']:+d} nt)", flush=True)

    # 2. Batch-Stratified Arrays (B1 + B2, separate gene x batch FEs, shared gene cluster!)
    bs = build_batch_stratified_arrays(ds, min_batch_reads=8)
    print(f"\n=== 2. Batch-Stratified O2 Scan (16-df Harmonic + 1-df B^perp SKAT, N_obs={len(bs['X']):,}, B1={bs['n_b1']:,}, B2={bs['n_b2']:,}) ===", flush=True)
    o2_scan = scan_o2_harmonic_skat(
        bs["X"], bs["kt"], bs["nt"], bs["fe_id"], bs["n_fe"],
        bs["gene_id"], bs["n_genes"], use_qb_cap=True, gene_clustered_boot=True,
        n_boot=400, min_cell_n=20, seed=20261,
    )
    o2_top = []
    for idx in np.argsort(-o2_scan["t_harm"])[:8]:
        i, j = o2_scan["pairs"][idx]
        spikes = [
            f"{AA_20[c // 20]}-{AA_20[c % 20]}({zs:+.1f})"
            for c, zs, _ in o2_scan["top_cells_all"][idx][:4]
        ]
        o2_top.append({
            "pair": f"({i-6},{j-6})",
            "t_harm_16df": round(float(o2_scan["t_harm"][idx]), 2),
            "p_fwer_harm": round(float(o2_scan["p_fwer_harm"][idx]), 4),
            "t_skat_1df": round(float(o2_scan["t_skat"][idx]), 2),
            "p_fwer_skat": round(float(o2_scan["p_fwer_skat"][idx]), 4),
            "top_bperp_spikes": spikes,
        })
    print(
        f"  [Batch-Stratified O2] rho={o2_scan['rho_hat']:.4f} | "
        f"Harm16 sig={int(np.sum(o2_scan['p_fwer_harm']<=0.05))}/21 | "
        f"SKAT1 sig={int(np.sum(o2_scan['p_fwer_skat']<=0.05))}/21",
        flush=True,
    )
    for row in o2_top:
        print(
            f"    {row['pair']:7s}: Harm16={row['t_harm_16df']:6.1f} (p={row['p_fwer_harm']:.4f}) | "
            f"SKAT1={row['t_skat_1df']:7.1f} (p={row['p_fwer_skat']:.4f}) | spikes={row['top_bperp_spikes']}",
            flush=True,
        )

    # 3. Real-Data Biological Replicate Null (WT1 vs WT2) on O2 & O3
    print("\n=== 3. Real-Data Replicate Null (WT1 vs WT2) on O2 & O3 Harmonic + B^perp SKAT ===", flush=True)
    m_wt = (ds["wt1"] + ds["wt2"]) >= 10
    u_g = np.unique(ds["gene_id"][m_wt])
    mp = {int(g): i for i, g in enumerate(u_g)}
    gid_wt = np.array([mp[int(g)] for g in ds["gene_id"][m_wt]], dtype=np.int32)
    o2_wt_null = scan_o2_harmonic_skat(
        ds["X"][m_wt], ds["wt1"][m_wt], ds["wt1"][m_wt] + ds["wt2"][m_wt],
        gid_wt, len(u_g), gid_wt, len(u_g), use_qb_cap=True, gene_clustered_boot=True,
        n_boot=300, min_cell_n=20, seed=20262,
    )
    o3_wt_null = test_o3_triad_harmonic_skat(
        ds["X"][m_wt], ds["wt1"][m_wt], ds["wt1"][m_wt] + ds["wt2"][m_wt],
        gid_wt, len(u_g), gid_wt, len(u_g), triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
        n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=20263,
    )
    print(
        f"  [WT1 vs WT2 Null] O2: max_Harm16={np.max(o2_wt_null['t_harm']):.1f} (sig={int(np.sum(o2_wt_null['p_fwer_harm']<=0.05))}/21), "
        f"max_SKAT1={np.max(o2_wt_null['t_skat']):.1f} (sig={int(np.sum(o2_wt_null['p_fwer_skat']<=0.05))}/21) | "
        f"O3(-2,-1,0): Harm64={o3_wt_null['t_harm_64df']:.1f} (p={o3_wt_null['p_harm_64df']:.4f}), "
        f"SKAT1={o3_wt_null['t_skat_1df']:.1f} (p={o3_wt_null['p_skat_1df']:.4f})",
        flush=True,
    )

    # 4. Batch-Stratified Order-3 Tripeptide Tests: E-P-A (-2,-1,0) and Exit-E-P (-3,-2,-1)
    print("\n=== 4. Batch-Stratified Order-3 Tripeptides (8,000 df -> 64 df Harmonic + 1 df B^perp SKAT) ===", flush=True)
    o3_epa = test_o3_triad_harmonic_skat(
        bs["X"], bs["kt"], bs["nt"], bs["fe_id"], bs["n_fe"],
        bs["gene_id"], bs["n_genes"], triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
        n_boot=400, min_cell_n=20, z2_thresh=3.0, seed=20264,
    )
    o3_eep = test_o3_triad_harmonic_skat(
        bs["X"], bs["kt"], bs["nt"], bs["fe_id"], bs["n_fe"],
        bs["gene_id"], bs["n_genes"], triad=(3, 4, 5), use_qb_cap=True, gene_clustered_boot=True,
        n_boot=400, min_cell_n=20, z2_thresh=3.0, seed=20265,
    )
    print(f"  [E-P-A (-2,-1,0)] Harm64={o3_epa['t_harm_64df']:.1f} (p={o3_epa['p_harm_64df']:.4f}) | SKAT1={o3_epa['t_skat_1df']:.1f} (p={o3_epa['p_skat_1df']:.4f}) | active_cells={o3_epa['n_active_tri_cells']}", flush=True)
    print(f"    Top B^perp E-P-A spikes: {o3_epa['top_bperp_tripeptides'][:8]}", flush=True)
    print(f"  [Exit (-3,-2,-1)] Harm64={o3_eep['t_harm_64df']:.1f} (p={o3_eep['p_harm_64df']:.4f}) | SKAT1={o3_eep['t_skat_1df']:.1f} (p={o3_eep['p_skat_1df']:.4f}) | active_cells={o3_eep['n_active_tri_cells']}", flush=True)
    print(f"    Top B^perp (-3,-2,-1) spikes: {o3_eep['top_bperp_tripeptides'][:5]}", flush=True)

    # 5. Independent B1 vs B2 Replicate Concordance on Top O3 B^perp Spikes!
    print("\n=== 5. Independent B1 vs B2 Replicate Concordance on Top E-P-A Tripeptide Spikes ===", flush=True)
    Xa = CODON_TO_AA[ds["X"]]
    motif_list = []
    for item in o3_epa["top_bperp_tripeptides"][:8]:
        a, b, c = item["motif"].split("-")
        ia, ib, ic = AA_20.index(a), AA_20.index(b), AA_20.index(c)
        motif_list.append((item["motif"], (Xa[:, 4] == ia) & (Xa[:, 5] == ib) & (Xa[:, 6] == ic)))
    conc = compute_batch_concordance_z(ds, motif_list)
    for row in conc:
        print(f"    {row['motif']:7s} (N={row['n_dev_sites']:4d}): Z_B1={row['z_B1']:+6.2f} | Z_B2={row['z_B2']:+6.2f} | concordant={row['concordant_sign']}", flush=True)

    # 6. 5-Fold Unseen-Gene CV dLL Ablation (O1 vs iXnos-Adj vs v0.1 vs v0.2 Harmonic + B^perp)
    print("\n=== 6. 5-Fold Unseen-Gene CV dLL Ablation (Inside DEV ORFs) ===", flush=True)
    cv_ablation = eval_5fold_gene_cv_v02_ablation(ds)
    print(f"  [5-Fold Ablation Summary] {cv_ablation['summary']}", flush=True)

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "orf_counts": orf_counts,
        "batch_stratified_o2_scan": {
            "rho_hat": round(o2_scan["rho_hat"], 4),
            "n_sig_harm16": int(np.sum(o2_scan["p_fwer_harm"] <= 0.05)),
            "n_sig_skat1": int(np.sum(o2_scan["p_fwer_skat"] <= 0.05)),
            "top_pairs": o2_top,
        },
        "wt1_vs_wt2_null": {
            "o2_max_harm16": round(float(np.max(o2_wt_null["t_harm"])), 2),
            "o2_n_sig_harm16": int(np.sum(o2_wt_null["p_fwer_harm"] <= 0.05)),
            "o2_max_skat1": round(float(np.max(o2_wt_null["t_skat"])), 2),
            "o2_n_sig_skat1": int(np.sum(o2_wt_null["p_fwer_skat"] <= 0.05)),
            "o3_epa_harm64": o3_wt_null["t_harm_64df"],
            "o3_epa_p_harm64": o3_wt_null["p_harm_64df"],
            "o3_epa_skat1": o3_wt_null["t_skat_1df"],
            "o3_epa_p_skat1": o3_wt_null["p_skat_1df"],
        },
        "batch_stratified_o3_epa": o3_epa,
        "batch_stratified_o3_eep": o3_eep,
        "b1_vs_b2_o3_concordance": conc,
        "cv_5fold_v02_ablation": cv_ablation,
    }
    out_path = RESULTS_DIR / "v02_ribo_yeast_dev.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

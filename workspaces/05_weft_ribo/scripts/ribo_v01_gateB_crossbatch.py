#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) Gate B Cross-Batch Replication & Gamble Synonymous Pair Check (DEV ONLY).

Verifies that the massive held-out unseen-gene dLL of Adaptive Sparse EB Order-2 + Order-3
tripeptides (above Order-1 + adjacent pairs) in GSE89704 replicates STRICTLY ACROSS
independent biological batches (Batch 1: d1 vs WT1 -> Batch 2: d2 vs WT2 on UNSEEN DEV genes,
and vice versa), ruling out Batch-1 vs Batch-2 RNase/ligation drift!
Also checks Gamble et al. 2016 synonymous inhibitory codon pairs (CGA-CCG, CGA-CGG, CGA-CTG,
CTC-CCG, etc.) vs Pro-Pro/Asp-Pro in WT basal vs eIF5A-depletion dd.

Writes:
  workspaces/tier2_lab/05_weft_ribo/results/v01_ribo_gateB_crossbatch.json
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
    CODONS_61, CODON_TO_IDX, AA_20, G6_NAMES, CODON_TO_AA, CODON_TO_G6,
    encode_order1_design, fit_cond_binomial_with_gene_fe, estimate_qb_weights,
)
from ribo_v01_gateB_yeast_dev import (  # noqa: E402
    TAR_PATH, RESULTS_DIR,
    load_saccer3_genome, load_dev_single_exon_orfs, load_wig_integer_counts,
    calibrate_asite_offset, extract_codon_window_dataset,
)

GAMBLE_INHIB_PAIRS = [
    ("CGA", "CCG"), ("CGA", "CGG"), ("CGA", "CTG"), ("CGA", "GCG"),
    ("CTC", "CCG"), ("CTG", "CCG"), ("AGG", "CGA"), ("AGG", "CCT"),
    ("ATA", "CGA"), ("GTA", "CGA"), ("CGA", "ATA"), ("CGA", "CGA"),
]


def run_cross_batch_unseen_gene_test(ds: Dict) -> Dict:
    """Train strictly on Batch A (50% DEV genes) -> evaluate frozen beta on Batch B (other 50% UNSEEN DEV genes)!"""
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    Xg, Xa = CODON_TO_G6[X], CODON_TO_AA[X]

    adj_specs = []
    for i, j in [(5, 6), (4, 5)]:
        oi, oj = i - 6, j - 6
        adj_specs.append((Xg[:, i] * 6 + Xg[:, j], 36, 40))
        adj_specs.append((Xa[:, i] * 20 + Xa[:, j], 400, 30))
        adj_specs.append((X[:, i] * 61 + X[:, j], 3721, 20))
    nonadj_specs = []
    for i, j in combinations(range(7), 2):
        if (i, j) in ((5, 6), (4, 5)):
            continue
        nonadj_specs.append((Xg[:, i] * 6 + Xg[:, j], 36, 40))
        nonadj_specs.append((Xa[:, i] * 20 + Xa[:, j], 400, 30))
    tri_specs = [
        (Xg[:, 4] * 36 + Xg[:, 5] * 6 + Xg[:, 6], 216, 30),
        (Xa[:, 4] * 400 + Xa[:, 5] * 20 + Xa[:, 6], 8000, 25),
    ]

    rng = np.random.default_rng(202699)
    g_perm = rng.permutation(ng)
    half = ng // 2
    g_half0 = set(g_perm[:half].tolist())
    m_h0 = np.array([int(g) in g_half0 for g in gid], dtype=bool)
    m_h1 = ~m_h0

    batches = {
        "B1": (ds["d1"], ds["d1"] + ds["wt1"]),
        "B2": (ds["d2"], ds["d2"] + ds["wt2"]),
    }

    out = {}
    for tr_name, te_name, tr_g, te_g in [
        ("B1", "B2", m_h0, m_h1),
        ("B2", "B1", m_h1, m_h0),
    ]:
        kt_tr_all, nt_tr_all = batches[tr_name]
        kt_te_all, nt_te_all = batches[te_name]
        tr = tr_g & (nt_tr_all >= 10)
        te = te_g & (nt_te_all >= 10)

        def remap(mask: np.ndarray) -> Tuple[np.ndarray, int]:
            u = np.unique(gid[mask])
            mp = {int(g): i for i, g in enumerate(u)}
            return np.array([mp[int(g)] for g in gid[mask]], dtype=np.int32), len(u)

        gid_tr, ng_tr = remap(tr)
        gid_te, ng_te = remap(te)
        kt_tr, nt_tr = kt_tr_all[tr], nt_tr_all[tr]
        kt_te, nt_te = kt_te_all[te], nt_te_all[te]
        y_tr = kt_tr / nt_tr
        y_te = kt_te / nt_te

        Z1 = encode_order1_design(X, mode="codon", tr_mask=tr)
        m_init = fit_cond_binomial_with_gene_fe(Z1[tr], kt_tr, nt_tr, gid_tr, ng_tr, np.minimum(nt_tr, 25.0), ridge=20.0, max_iter=6)
        w_tr, rho_tr = estimate_qb_weights(kt_tr, nt_tr, m_init["p"])
        w_te = nt_te / (1.0 + rho_tr * np.maximum(nt_te - 1.0, 0.0))

        def screen(specs: List[Tuple], r_vec: np.ndarray, z_thr: float, eb_lam: float, max_cols: int = 80) -> Tuple[np.ndarray, np.ndarray]:
            r_sq = r_vec * r_vec
            r_sum = float(np.sum(r_vec))
            n_tr = len(r_vec)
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
                return np.empty((n_tr, 0)), np.empty((int(te.sum()), 0))
            tr_c, te_c = [], []
            for az, carr, cid, mu_c in kept:
                eff_lam = eb_lam / max(az * az - z_thr * z_thr + 1.0, 1.0)
                sc = 1.0 / np.sqrt(max(eff_lam, 3.0))
                tr_c.append(((carr[tr] == cid).astype(np.float64) - mu_c) * sc)
                te_c.append(((carr[te] == cid).astype(np.float64) - mu_c) * sc)
            return np.column_stack(tr_c), np.column_stack(te_c)

        def fit_eval(tr_parts: List[np.ndarray], te_parts: List[np.ndarray]) -> Tuple[float, np.ndarray]:
            Z_tr, Z_te = np.hstack(tr_parts), np.hstack(te_parts)
            m = fit_cond_binomial_with_gene_fe(Z_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, ridge=1.0, max_iter=10)
            off = Z_te @ m["beta"]
            a_te = np.zeros(ng_te, dtype=np.float64)
            for _ in range(8):
                p = expit(np.clip(a_te[gid_te] + off, -12.0, 12.0))
                v = w_te * np.maximum(p * (1.0 - p), 1e-5)
                r = w_te * (y_te - p)
                a_te += np.clip(np.bincount(gid_te, weights=r, minlength=ng_te) / np.maximum(np.bincount(gid_te, weights=v, minlength=ng_te) + 1e-4, 1e-12), -2.0, 2.0)
            p = np.clip(expit(np.clip(a_te[gid_te] + off, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
            qll = float(np.sum(w_te * (y_te * np.log(p) + (1.0 - y_te) * np.log(1.0 - p))))
            return qll, w_tr * (y_tr - m["p"])

        b_tr, b_te = Z1[tr] / np.sqrt(40.0), Z1[te] / np.sqrt(40.0)
        ll_o1, r1 = fit_eval([b_tr], [b_te])
        a_tr, a_te = screen(adj_specs, r1, 3.3, 30.0)
        ll_adj, r2 = fit_eval([b_tr, a_tr], [b_te, a_te])
        na_tr, na_te = screen(nonadj_specs, r2, 3.5, 35.0)
        ll_o2, r3 = fit_eval([b_tr, a_tr, na_tr], [b_te, a_te, na_te])
        t_tr, t_te = screen(tri_specs, r3, 3.3, 30.0)
        ll_full, _ = fit_eval([b_tr, a_tr, na_tr, t_tr], [b_te, a_te, na_te, t_te])

        key = f"train_{tr_name}_test_{te_name}_unseen_genes"
        out[key] = {
            "n_tr_sites": int(tr.sum()), "n_te_sites": int(te.sum()),
            "rho_tr": round(rho_tr, 4),
            "sel_adj_nonadj_tri": [int(a_tr.shape[1]), int(na_tr.shape[1]), int(t_tr.shape[1])],
            "dLL_adj_vs_o1": round(ll_adj - ll_o1, 2),
            "dLL_o2all_vs_adj": round(ll_o2 - ll_adj, 2),
            "dLL_tri_vs_o2all": round(ll_full - ll_o2, 2),
            "dLL_full_vs_adj": round(ll_full - ll_adj, 2),
            "dLL_full_vs_o1": round(ll_full - ll_o1, 2),
        }
        print(f"  [{key}] {out[key]}", flush=True)
    return out


def run_gamble_syn_check(ds: Dict) -> Dict:
    """Compare Gamble 2016 synonymous inhibitory codon pairs in WT basal vs eIF5A-depletion dd."""
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    k_wt, k_d, n_tot = ds["k_wt"], ds["k_eif5ad"], ds["n_tot"]
    Z1 = encode_order1_design(X, mode="codon")
    m0 = fit_cond_binomial_with_gene_fe(Z1, k_d, n_tot, gid, ng, np.minimum(n_tot, 25.0), ridge=20.0, max_iter=6)
    w_qb, _ = estimate_qb_weights(k_d, n_tot, m0["p"])
    m1 = fit_cond_binomial_with_gene_fe(Z1, k_d, n_tot, gid, ng, w_qb, ridge=20.0, max_iter=8)
    r_dd = w_qb * (k_d / np.maximum(n_tot, 1.0) - m1["p"])

    g_wt_sum = np.bincount(gid, weights=k_wt, minlength=ng)
    g_cnt = np.bincount(gid, minlength=ng)
    wt_pause = k_wt / np.maximum((g_wt_sum / np.maximum(g_cnt, 1.0))[gid], 1e-6)
    y_wt = np.log1p(wt_pause)
    y_wt_c = y_wt - (np.bincount(gid, weights=y_wt, minlength=ng) / np.maximum(g_cnt, 1.0))[gid]
    beta_wt = np.linalg.solve(Z1.T @ Z1 + 20.0 * np.eye(Z1.shape[1]), Z1.T @ y_wt_c)
    r_wt = y_wt_c - Z1 @ beta_wt

    # Pooled Gamble 12-pair indicator at P-A (-1, 0)
    gamble_mask = np.zeros(len(X), dtype=bool)
    for c1, c2 in GAMBLE_INHIB_PAIRS:
        gamble_mask |= (X[:, 5] == CODON_TO_IDX[c1]) & (X[:, 6] == CODON_TO_IDX[c2])

    def gz(mask: np.ndarray, resid: np.ndarray) -> Tuple[float, int]:
        cnt = int(mask.sum())
        if cnt < 5: return 0.0, cnt
        x = mask.astype(np.float64) - float(mask.mean())
        gs = np.bincount(gid, weights=x * resid, minlength=ng)
        return round(float(np.sum(gs) / np.sqrt(max(float(np.sum(gs * gs)), 1e-12))), 2), cnt

    z_wt, cnt = gz(gamble_mask, r_wt)
    z_dd, _ = gz(gamble_mask, r_dd)
    res = {"gamble_12_inhib_syn_pairs_PA": {"n_dev_sites": cnt, "wt_basal_z": z_wt, "eif5a_dd_z": z_dd}}
    print(f"  [Gamble 12 Syn Inhibitory Pairs (-1,0)] N={cnt} | WT_basal_Z={z_wt:+.2f} | eIF5A_dd_Z={z_dd:+.2f}", flush=True)
    return res


def main() -> None:
    t0 = time.time()
    genome, acc_to_chr = load_saccer3_genome()
    dev_orfs, _ = load_dev_single_exon_orfs(genome, acc_to_chr)
    chrom_lens = {k: len(v) for k, v in genome.items()}
    lib_files = {
        "WT1": ("GSM2387084_WT1HS_plus.wig.gz", "GSM2387084_WT1HS_minus.wig.gz"),
        "WT2": ("GSM2532891_WT2HS_plus.wig.gz", "GSM2532891_WT2HS_minus.wig.gz"),
        "d1": ("GSM2387085_eIF5Ad1HS_plus.wig.gz", "GSM2387085_eIF5Ad1HS_minus.wig.gz"),
        "d2": ("GSM2532892_eIF5Ad2HS_plus.wig.gz", "GSM2532892_eIF5Ad2HS_minus.wig.gz"),
    }
    lib_counts = {}
    with tarfile.open(TAR_PATH, "r") as tf:
        for k, (fp, fm) in lib_files.items():
            lib_counts[k] = (load_wig_integer_counts(tf, fp, chrom_lens)[0], load_wig_integer_counts(tf, fm, chrom_lens)[0])
    cal = calibrate_asite_offset(dev_orfs, lib_counts["WT1"][0], lib_counts["WT1"][1])
    ds = extract_codon_window_dataset(dev_orfs, lib_counts, cal["calibrated_asite_delta_nt"], min_tot_reads=20)
    print("=== Cross-Batch Unseen-Gene Replication (B1 <-> B2, Strictly DEV!) ===", flush=True)
    cb = run_cross_batch_unseen_gene_test(ds)
    print("\n=== Gamble 2016 Synonymous Inhibitory Codon Pairs (WT Basal vs eIF5A dd) ===", flush=True)
    gm = run_gamble_syn_check(ds)
    out = {"elapsed_sec": round(time.time() - t0, 1), "cross_batch": cb, "gamble_syn": gm}
    out_path = RESULTS_DIR / "v01_ribo_gateB_crossbatch.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

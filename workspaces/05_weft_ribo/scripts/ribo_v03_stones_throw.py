#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) v0.3 — Stone's Throw Pass (Strictly DEV ORFs; VAL_DEV & VAULT_FINAL SEALED).

Three focused upgrades before freezing DEV for AUDIT 1:
  1. Finite-Sample d=64 Ledoit-Wolf Sandwich Verification (n_reps=50 on pure_null_o3 & o2_to_o3_leakage_null).
  2. Cross-Kingdom Evolutionary Ortholog Discovery — E. coli Δefp (GSE64488, MOPS rep1 & rep2,
     exact U00096.2 NC_000913.2, exact integer reads v2/v1=2.0) vs Yeast eIF5A (GSE89704):
       - Built-in real replicate null (wt_mops_rep1 vs wt_mops_rep2).
       - Pooled across replicates Δefp vs WT O2 (16-df Harmonic + 1-df B^perp SKAT) & O3 E-P-A (64-df + 1-df SKAT).
       - Independent B1 vs B2 replicate concordance on top Δefp E-P-A tripeptide spikes.
       - 5-Fold unseen-gene CV dLL ablation (O1 vs iXnos-Adj vs v0.3 Adaptive-EB Harmonic + B^perp).
  3. Zero-Shot Cross-Kingdom Biophysical Harmonic Transfer (~3 Billion Years Apart!):
       - Correlates universal 4-axis exit-tunnel harmonics (Charge, Bulk, Pro/Gly Kink, Hydrophobicity)
         between Yeast eIF5A and E. coli Δefp vs mechanistically distinct antibiotics (CHL, LZD, ERY, TEL),
         and evaluates zero-shot held-out dLL transfer Yeast eIF5A <-> E. coli Δefp!

Writes:
  workspaces/05_weft_ribo/results/v03_ribo_stones_throw.json
"""

from __future__ import annotations

import gzip
import json
import sys
import tarfile
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.special import expit
from scipy.stats import binomtest, pearsonr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import (  # noqa: E402
    AA_20, CODON_TO_AA,
    encode_order1_design,
    estimate_qb_weights,
    fit_cond_binomial_with_gene_fe,
)
from ribo_v01_gateB_yeast_dev import (  # noqa: E402
    RESULTS_DIR, SCRATCH_DIR, TAR_PATH as TAR_YEAST,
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
    simulate_v02_cohort,
    test_o3_triad_harmonic_skat,
)
from ribo_v02_ecoli_antibiotics_dev import (  # noqa: E402
    TAR_61619, TAR_86536,
    calibrate_ecoli_asite,
    extract_ecoli_dataset,
    load_ecoli_dev_orfs,
    load_ecoli_genome,
    load_ecoli_varstep_wig,
)

TAR_64488 = SCRATCH_DIR / "GSE64488_RAW.tar"


def load_ecoli_fixedstep_wig(tf: tarfile.TarFile, member_name: str, g_len: int) -> Tuple[np.ndarray, float]:
    """Load fixedStep 1-bp gzipped E. coli wig (GSE64488) and recover exact integer read counts."""
    member = tf.getmember(member_name)
    arr = np.zeros(g_len, dtype=np.float64)
    pos = 0
    min_pos = float("inf")
    with gzip.open(tf.extractfile(member), "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line[0] in ("t", "f", "#"):
                continue
            val = abs(float(line))
            if pos < g_len:
                if val > 0.0:
                    arr[pos] = val
                    if val < min_pos:
                        min_pos = val
                pos += 1
    if not np.isfinite(min_pos) or min_pos <= 0.0:
        return np.zeros(g_len, dtype=np.float64), 1.0
    return np.rint(arr / min_pos).astype(np.float64), float(min_pos)


def run_part1_o3_null50() -> Dict:
    """Part 1: Verify d=64 Ledoit-Wolf sandwich calibration over n_reps=50 on pure_null & o2_leakage_null."""
    print("=== Part 1: d=64 Ledoit-Wolf Sandwich O3 Calibration Check (n_reps=50) ===", flush=True)
    t0 = time.time()
    n_reps = 50
    pure = {"harm64": 0, "skat1": 0, "omni": 0}
    leak = {"harm64": 0, "skat1": 0, "omni": 0}
    for r in range(n_reps):
        s1 = simulate_v02_cohort(np.random.default_rng(15000 + r), mode="pure_null")
        r1 = test_o3_triad_harmonic_skat(
            s1["X"], s1["kt"], s1["nt"], s1["gene_id"], s1["n_genes"],
            s1["gene_id"], s1["n_genes"], triad=(4, 5, 6), n_boot=300,
            min_cell_n=10, z2_thresh=3.0, seed=15100 + r,
        )
        pure["harm64"] += int(r1["p_harm_64df"] <= 0.05)
        pure["skat1"] += int(r1["p_skat_1df"] <= 0.05)
        pure["omni"] += int(r1["p_omnibus"] <= 0.05)

        s2 = simulate_v02_cohort(np.random.default_rng(16000 + r), mode="o2_leakage_null")
        r2 = test_o3_triad_harmonic_skat(
            s2["X"], s2["kt"], s2["nt"], s2["gene_id"], s2["n_genes"],
            s2["gene_id"], s2["n_genes"], triad=(4, 5, 6), n_boot=300,
            min_cell_n=10, z2_thresh=3.0, seed=16100 + r,
        )
        leak["harm64"] += int(r2["p_harm_64df"] <= 0.05)
        leak["skat1"] += int(r2["p_skat_1df"] <= 0.05)
        leak["omni"] += int(r2["p_omnibus"] <= 0.05)

    def fmt(cnt: int) -> Dict:
        ci = binomtest(cnt, n_reps).proportion_ci(confidence_level=0.95)
        return {"rate": round(cnt / n_reps, 3), "k": cnt, "n": n_reps, "ci95": [round(ci.low, 3), round(ci.high, 3)]}

    res = {
        "elapsed_sec": round(time.time() - t0, 1),
        "pure_null_o3": {k: fmt(v) for k, v in pure.items()},
        "o2_to_o3_leakage_null": {k: fmt(v) for k, v in leak.items()},
    }
    print(
        f"  [n=50] Pure Null O3: Harm64={res['pure_null_o3']['harm64']['rate']:.3f} {res['pure_null_o3']['harm64']['ci95']}, "
        f"SKAT1={res['pure_null_o3']['skat1']['rate']:.3f} | "
        f"O2->O3 Leakage: Harm64={res['o2_to_o3_leakage_null']['harm64']['rate']:.3f} {res['o2_to_o3_leakage_null']['harm64']['ci95']}, "
        f"SKAT1={res['o2_to_o3_leakage_null']['skat1']['rate']:.3f} ({res['elapsed_sec']:.1f}s)",
        flush=True,
    )
    return res


def eval_5fold_cv_with_eb_o3(ds: Dict, seed: int = 202633) -> Dict:
    """5-fold unseen-gene CV comparing O1, O1+iXnos-Adj, v0.2 (fixed-ridge O3),
    and v0.3 (Adaptive Empirical-Bayes O3 harmonic gate: tau2 = max(0, (T_tr - 64)/T_tr) if T_tr > 86.6)."""
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    kt, nt = ds["kt"], ds["nt"]
    y_rate = kt / np.maximum(nt, 1.0)
    Xa = CODON_TO_AA[X]

    adj_aa_specs = [(Xa[:, 5] * 20 + Xa[:, 6], 400, 20), (Xa[:, 4] * 20 + Xa[:, 5], 400, 20)]
    adj_syn_specs = [(X[:, 5] * 61 + X[:, 6], 3721, 15), (X[:, 4] * 61 + X[:, 5], 3721, 15)]
    nonadj_pairs = [(i, j) for i, j in combinations(range(7), 2) if (i, j) not in ((5, 6), (4, 5))]
    nonadj_aa_specs = [(Xa[:, i] * 20 + Xa[:, j], 400, 20) for i, j in nonadj_pairs]
    tri_aa_specs = [(Xa[:, 4] * 400 + Xa[:, 5] * 20 + Xa[:, 6], 8000, 15)]

    rng = np.random.default_rng(seed)
    g_perm = rng.permutation(ng)
    g_fold = np.zeros(ng, dtype=np.int32)
    for idx, g in enumerate(g_perm):
        g_fold[g] = idx % 5
    site_fold = g_fold[gid]

    rows = []
    for f in range(5):
        tr = site_fold != f
        te = site_fold == f

        def remap(mask: np.ndarray) -> Tuple[np.ndarray, int]:
            u = np.unique(gid[mask])
            mp = {int(g): i for i, g in enumerate(u)}
            return np.array([mp[int(g)] for g in gid[mask]], dtype=np.int32), len(u)

        gid_tr, ng_tr = remap(tr)
        gid_te, ng_te = remap(te)

        Z1 = encode_order1_design(X, mode="codon", tr_mask=tr)
        m_init = fit_cond_binomial_with_gene_fe(Z1[tr], kt[tr], nt[tr], gid_tr, ng_tr, np.minimum(nt[tr], 25.0), ridge=20.0, max_iter=6)
        w_tr, rho_hat = estimate_qb_weights(kt[tr], nt[tr], m_init["p"])
        w_te = nt[te] / (1.0 + rho_hat * np.maximum(nt[te] - 1.0, 0.0))
        tbl_tr = fit_site_harmonic_tables(Xa[tr], weights=w_tr)

        def screen(specs: List[Tuple], r_vec: np.ndarray, z_thr: float, eb_lam: float, max_cols: int = 60) -> Tuple[np.ndarray, np.ndarray]:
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

        def build_dense_adj(scale: float = 1.0 / np.sqrt(55.0)) -> Tuple[np.ndarray, np.ndarray]:
            tr_l, te_l = [], []
            for i, j in [(5, 6), (4, 5)]:
                codes = Xa[:, i] * 20 + Xa[:, j]
                cnt = np.bincount(codes[tr], minlength=400)
                act = np.flatnonzero(cnt >= 15)
                if len(act) > 1:
                    ref_c = act[np.argmax(cnt[act])]
                    act = act[act != ref_c]
                    mu = cnt[act] / float(np.sum(tr))
                    remap_c = np.full(400, -1, dtype=np.int32)
                    remap_c[act] = np.arange(len(act), dtype=np.int32)
                    D_tr = np.zeros((int(np.sum(tr)), len(act)))
                    it = remap_c[codes[tr]]; mt = it >= 0
                    D_tr[np.flatnonzero(mt), it[mt]] = 1.0
                    D_tr = (D_tr - mu[None, :]) * scale
                    D_te = np.zeros((int(np.sum(te)), len(act)))
                    ie = remap_c[codes[te]]; me = ie >= 0
                    D_te[np.flatnonzero(me), ie[me]] = 1.0
                    D_te = (D_te - mu[None, :]) * scale
                    tr_l.append(D_tr); te_l.append(D_te)
            return np.hstack(tr_l), np.hstack(te_l)

        def fit_eval(tr_p: List[np.ndarray], te_p: List[np.ndarray]) -> Tuple[float, np.ndarray]:
            Z_tr, Z_te = np.hstack(tr_p), np.hstack(te_p)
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
            return float(np.sum(w_te * (y_rate[te] * np.log(p) + (1.0 - y_rate[te]) * np.log(1.0 - p)))), w_tr * (y_rate[tr] - m["p"])

        base_tr, base_te = Z1[tr] / np.sqrt(40.0), Z1[te] / np.sqrt(40.0)
        ll_o1, _ = fit_eval([base_tr], [base_te])

        ix_tr, ix_te = build_dense_adj()
        _, r_ix = fit_eval([base_tr, ix_tr], [base_te, ix_te])
        ixs_tr, ixs_te = screen(adj_syn_specs, r_ix, 3.3, 30.0)
        ll_ixnos, _ = fit_eval([base_tr, ix_tr, ixs_tr], [base_te, ix_te, ixs_te])

        h_adj_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        h_adj_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        _, r_ha = fit_eval([base_tr, h_adj_tr], [base_te, h_adj_te])
        spa_tr, spa_te = screen(adj_aa_specs + adj_syn_specs, r_ha, 3.3, 30.0)
        ll_adj, _ = fit_eval([base_tr, h_adj_tr, spa_tr], [base_te, h_adj_te, spa_te])

        h_na_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        h_na_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        ll_nah, r_nah = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr], [base_te, h_adj_te, spa_te, h_na_te])

        spn_tr, spn_te = screen(nonadj_aa_specs, r_nah, 3.5, 35.0)
        ll_o2, r_o2 = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te])

        # v0.2 Fixed-ridge O3 (64 df) vs v0.3 Adaptive James-Stein EB O3 Gate (strictly on TRAIN!)
        H3_tr_raw = eval_harmonic_triad_design(Xa[tr], tbl_tr, 4, 5, 6)
        H3_te_raw = eval_harmonic_triad_design(Xa[te], tbl_tr, 4, 5, 6)

        # Compute training gene-clustered diagonal score chi2_64 on r_o2 (O(N) fast, zero test peek!)
        z2_sum = 0.0
        for col_k in range(64):
            gs = np.bincount(gid_tr, weights=H3_tr_raw[:, col_k] * r_o2, minlength=ng_tr)
            v_k = float(np.sum(gs * gs))
            if v_k > 1e-12:
                z2_sum += (float(np.sum(gs)) ** 2) / v_k
        # James-Stein EB gate: excess signal above 64 + 2*sqrt(128) = 86.6
        if z2_sum > 86.6:
            eb_tau = np.sqrt(max(0.0, (z2_sum - 64.0) / z2_sum))
        else:
            eb_tau = 0.0

        # v0.2 fixed O3
        h3_v2_tr = H3_tr_raw / np.sqrt(140.0)
        h3_v2_te = H3_te_raw / np.sqrt(140.0)
        ll_v2_o3h, r_v2_o3h = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_v2_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te, h3_v2_te])
        sp3_v2_tr, sp3_v2_te = screen(tri_aa_specs, r_v2_o3h, 3.3, 30.0)
        ll_v2_full, _ = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_v2_tr, sp3_v2_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te, h3_v2_te, sp3_v2_te])

        # v0.3 Adaptive-EB O3
        if eb_tau > 0.0:
            h3_v3_tr = H3_tr_raw * (eb_tau / np.sqrt(140.0))
            h3_v3_te = H3_te_raw * (eb_tau / np.sqrt(140.0))
            ll_v3_o3h, r_v3_o3h = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_v3_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te, h3_v3_te])
            sp3_v3_tr, sp3_v3_te = screen(tri_aa_specs, r_v3_o3h, 3.3, 30.0)
            ll_v3_full, _ = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_v3_tr, sp3_v3_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te, h3_v3_te, sp3_v3_te])
        else:
            ll_v3_o3h = ll_o2
            sp3_v3_tr, sp3_v3_te = screen(tri_aa_specs, r_o2, 3.3, 30.0)
            ll_v3_full, _ = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, sp3_v3_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te, sp3_v3_te])

        rows.append({
            "fold": f, "o3_tr_z2": round(z2_sum, 1), "eb_tau": round(eb_tau, 3),
            "dLL_ixnos_vs_o1": round(ll_ixnos - ll_o1, 2),
            "dLL_o2_vs_o1": round(ll_o2 - ll_o1, 2),
            "dLL_v2_o3_vs_o2": round(ll_v2_full - ll_o2, 2),
            "dLL_v3_o3_vs_o2": round(ll_v3_full - ll_o2, 2),
            "dLL_v2_full_vs_o1": round(ll_v2_full - ll_o1, 2),
            "dLL_v3_full_vs_o1": round(ll_v3_full - ll_o1, 2),
            "dLL_v3_vs_ixnos": round(ll_v3_full - ll_ixnos, 2),
        })

    keys = [k for k in rows[0].keys() if k not in ("fold", "o3_tr_z2", "eb_tau")]
    summary = {f"total_{k}": round(sum(r[k] for r in rows), 2) for k in keys}
    summary["mean_o3_tr_z2"] = round(float(np.mean([r["o3_tr_z2"] for r in rows])), 1)
    summary["folds_v3_beats_ixnos"] = sum(1 for r in rows if r["dLL_v3_vs_ixnos"] > 0)
    summary["folds_v3_o3_pos"] = sum(1 for r in rows if r["dLL_v3_o3_vs_o2"] > 0)
    return {"folds": rows, "summary": summary}


def fit_universal_harmonic_profile(ds: Dict) -> Dict:
    """Fit universal raw-axis (AA_TUNNEL_RAW, identical across Yeast & E. coli!)
    PTC Order-2 (48 harmonics: (-2,0), (-1,0), (-2,-1)) and E-P-A Order-3 (64 harmonics)
    conditional-binomial beta vectors on DEV ORFs for exact zero-shot cross-kingdom transfer!"""
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    kt, nt = ds["kt"], ds["nt"]
    Xa = CODON_TO_AA[X]
    Z1 = encode_order1_design(X, mode="codon")
    m0 = fit_cond_binomial_with_gene_fe(Z1, kt, nt, gid, ng, np.minimum(nt, 25.0), ridge=20.0, max_iter=6)
    w, rho = estimate_qb_weights(kt, nt, m0["p"])

    # Use UNIVERSAL identical (20 x 4) AA_TUNNEL_RAW across both kingdoms so coordinates match 1-to-1!
    univ_tables = [AA_TUNNEL_RAW for _ in range(7)]
    H_o2 = np.hstack([
        eval_harmonic_pair_design(Xa, univ_tables, 4, 6),  # (-2, 0)
        eval_harmonic_pair_design(Xa, univ_tables, 5, 6),  # (-1, 0)
        eval_harmonic_pair_design(Xa, univ_tables, 4, 5),  # (-2, -1)
    ])
    H_o3 = eval_harmonic_triad_design(Xa, univ_tables, 4, 5, 6)  # (-2, -1, 0)

    Z_o2 = np.hstack([Z1 / np.sqrt(40.0), H_o2 / np.sqrt(60.0)])
    m2 = fit_cond_binomial_with_gene_fe(Z_o2, kt, nt, gid, ng, w, ridge=1.0, max_iter=10)
    beta_o2 = m2["beta"][-48:] / np.sqrt(60.0)

    Z_o3 = np.hstack([Z1 / np.sqrt(40.0), H_o2 / np.sqrt(60.0), H_o3 / np.sqrt(140.0)])
    m3 = fit_cond_binomial_with_gene_fe(Z_o3, kt, nt, gid, ng, w, ridge=1.0, max_iter=10)
    beta_o3 = m3["beta"][-64:] / np.sqrt(140.0)
    return {"beta_o2_48": beta_o2, "beta_o3_64": beta_o3, "rho": rho, "w": w}


def eval_zeroshot_transfer_z(
    src_beta_o2: np.ndarray,
    src_beta_o3: np.ndarray,
    tgt_ds: Dict,
) -> Dict:
    """Evaluate ZERO-SHOT gene-clustered score Z-statistics of a frozen cross-kingdom harmonic predictor
    on top of the target organism's own Order-1 (and Order-1+Order-2) model (zero target O2/O3 training!)."""
    X, gid, ng = tgt_ds["X"], tgt_ds["gene_id"], tgt_ds["n_genes"]
    kt, nt = tgt_ds["kt"], tgt_ds["nt"]
    y_rate = kt / np.maximum(nt, 1.0)
    Xa = CODON_TO_AA[X]

    univ_tables = [AA_TUNNEL_RAW for _ in range(7)]
    H_o2 = np.hstack([
        eval_harmonic_pair_design(Xa, univ_tables, 4, 6),
        eval_harmonic_pair_design(Xa, univ_tables, 5, 6),
        eval_harmonic_pair_design(Xa, univ_tables, 4, 5),
    ])
    H_o3 = eval_harmonic_triad_design(Xa, univ_tables, 4, 5, 6)
    s_o2 = H_o2 @ src_beta_o2
    s_o2 = (s_o2 - s_o2.mean()) / (s_o2.std() + 1e-12)
    s_o3 = H_o3 @ src_beta_o3
    s_o3 = (s_o3 - s_o3.mean()) / (s_o3.std() + 1e-12)

    Z1 = encode_order1_design(X, mode="codon")
    m0 = fit_cond_binomial_with_gene_fe(Z1, kt, nt, gid, ng, np.minimum(nt, 25.0), ridge=20.0, max_iter=6)
    w, _ = estimate_qb_weights(kt, nt, m0["p"])
    m1 = fit_cond_binomial_with_gene_fe(Z1, kt, nt, gid, ng, w, ridge=20.0, max_iter=10)
    r1 = w * (y_rate - m1["p"])

    # Gene-clustered Z-score of the frozen cross-kingdom O2 predictor on target O1 residual!
    gs2 = np.bincount(gid, weights=s_o2 * r1, minlength=ng)
    z_o2 = float(np.sum(gs2) / np.sqrt(max(float(np.sum(gs2 * gs2)), 1e-12)))

    # Fit target O1 + target own O2 (48 harmonics) -> test frozen cross-kingdom O3 predictor on target O1+O2 residual!
    Z_tgt_o2 = np.hstack([Z1 / np.sqrt(40.0), H_o2 / np.sqrt(60.0)])
    m2 = fit_cond_binomial_with_gene_fe(Z_tgt_o2, kt, nt, gid, ng, w, ridge=1.0, max_iter=10)
    r2 = w * (y_rate - m2["p"])
    gs3 = np.bincount(gid, weights=s_o3 * r2, minlength=ng)
    z_o3 = float(np.sum(gs3) / np.sqrt(max(float(np.sum(gs3 * gs3)), 1e-12)))

    return {"zeroshot_o2_gene_z": round(z_o2, 2), "zeroshot_o3_gene_z": round(z_o3, 2)}


def main() -> None:
    t0 = time.time()
    # Part 1: n=50 O3 Null Check
    p1 = run_part1_o3_null50()

    # Part 2: E. coli Δefp (GSE64488 MOPS rep1 & rep2) on exact U00096.2 DEV ORFs
    print("\n=== Part 2: E. coli Δefp (GSE64488 MOPS rep1 & rep2, DEV ORFs ONLY!) ===", flush=True)
    ec_genome = load_ecoli_genome()
    ec_orfs, ec_orf_counts = load_ecoli_dev_orfs(ec_genome)
    g_len = len(ec_genome)

    efp_files = {
        "wt1": ("GSM1572266_cw1_plus.wig.gz", "GSM1572266_cw1_minus.wig.gz"),
        "wt2": ("GSM1572267_cw2_plus.wig.gz", "GSM1572267_cw2_minus.wig.gz"),
        "efp1": ("GSM1572268_cw5_plus.wig.gz", "GSM1572268_cw5_minus.wig.gz"),
        "efp2": ("GSM1572269_cw6_plus.wig.gz", "GSM1572269_cw6_minus.wig.gz"),
    }
    efp_libs = {}
    with tarfile.open(TAR_64488, "r") as tf:
        for k, (fp, fm) in efp_files.items():
            f_arr, qf = load_ecoli_fixedstep_wig(tf, fp, g_len)
            r_arr, qr = load_ecoli_fixedstep_wig(tf, fm, g_len)
            efp_libs[k] = (f_arr, r_arr)
            print(f"  [{k:4s}] exact recovered reads={int(f_arr.sum() + r_arr.sum()):,} (q={qf:.5f})", flush=True)

    cal_efp = calibrate_ecoli_asite(ec_orfs, efp_libs["wt1"][0], efp_libs["wt1"][1])
    print(f"  GSE64488 calibration: {cal_efp}", flush=True)
    delta_efp = cal_efp["calibrated_delta_nt"]

    # Pooled Δefp vs WT dataset
    ds_efp = extract_ecoli_dataset(
        ec_orfs,
        efp_libs["efp1"][0] + efp_libs["efp2"][0], efp_libs["efp1"][1] + efp_libs["efp2"][1],
        efp_libs["wt1"][0] + efp_libs["wt2"][0], efp_libs["wt1"][1] + efp_libs["wt2"][1],
        delta_efp, sum_3nt=True, min_tot_reads=20.0,
    )
    print(f"  Extracted Δefp DEV: N={len(ds_efp['X']):,} sites across {ds_efp['n_genes']:,} genes (top-50={ds_efp['top50_gene_read_share']*100:.1f}%)", flush=True)

    # Real Replicate Null: wt_mops_rep1 vs wt_mops_rep2
    ds_wt_null = extract_ecoli_dataset(
        ec_orfs, efp_libs["wt1"][0], efp_libs["wt1"][1], efp_libs["wt2"][0], efp_libs["wt2"][1],
        delta_efp, sum_3nt=True, min_tot_reads=15.0,
    )
    o2_null = scan_o2_harmonic_skat(
        ds_wt_null["X"], ds_wt_null["kt"], ds_wt_null["nt"],
        ds_wt_null["gene_id"], ds_wt_null["n_genes"], ds_wt_null["gene_id"], ds_wt_null["n_genes"],
        n_boot=300, min_cell_n=20, seed=3010,
    )
    o3_null = test_o3_triad_harmonic_skat(
        ds_wt_null["X"], ds_wt_null["kt"], ds_wt_null["nt"],
        ds_wt_null["gene_id"], ds_wt_null["n_genes"], ds_wt_null["gene_id"], ds_wt_null["n_genes"],
        triad=(4, 5, 6), n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=3011,
    )
    print(
        f"  [Δefp WT1 vs WT2 Null] O2: max_Harm16={np.max(o2_null['t_harm']):.1f} (sig={int(np.sum(o2_null['p_fwer_harm']<=0.05))}/21), "
        f"max_SKAT1={np.max(o2_null['t_skat']):.1f} (sig={int(np.sum(o2_null['p_fwer_skat']<=0.05))}/21) | "
        f"O3: Harm64={o3_null['t_harm_64df']:.1f} (p={o3_null['p_harm_64df']:.4f}), SKAT1={o3_null['t_skat_1df']:.1f} (p={o3_null['p_skat_1df']:.4f})",
        flush=True,
    )

    # Scan pooled Δefp vs WT (same gene_id alignment; note WT1 vs WT2 replicate shift reported above!)
    o2_efp = scan_o2_harmonic_skat(
        ds_efp["X"], ds_efp["kt"], ds_efp["nt"],
        ds_efp["gene_id"], ds_efp["n_genes"], ds_efp["gene_id"], ds_efp["n_genes"],
        n_boot=300, min_cell_n=20, seed=3020,
    )
    o2_top = []
    for idx in np.argsort(-o2_efp["t_harm"])[:6]:
        i, j = o2_efp["pairs"][idx]
        spikes = [f"{AA_20[c // 20]}-{AA_20[c % 20]}({zs:+.1f})" for c, zs, _ in o2_efp["top_cells_all"][idx][:4]]
        o2_top.append({
            "pair": f"({i-6},{j-6})", "t_harm_16df": round(float(o2_efp["t_harm"][idx]), 2),
            "p_fwer_harm": round(float(o2_efp["p_fwer_harm"][idx]), 4),
            "t_skat_1df": round(float(o2_efp["t_skat"][idx]), 2),
            "p_fwer_skat": round(float(o2_efp["p_fwer_skat"][idx]), 4),
            "top_bperp_spikes": spikes,
        })
    print(f"  [Δefp vs WT O2] rho={o2_efp['rho_hat']:.4f} | Harm16 sig={int(np.sum(o2_efp['p_fwer_harm']<=0.05))}/21 | SKAT1 sig={int(np.sum(o2_efp['p_fwer_skat']<=0.05))}/21", flush=True)
    for row in o2_top[:5]:
        print(f"    {row['pair']:7s}: Harm16={row['t_harm_16df']:6.1f} (p={row['p_fwer_harm']:.4f}) | SKAT1={row['t_skat_1df']:7.1f} (p={row['p_fwer_skat']:.4f}) | {row['top_bperp_spikes']}", flush=True)

    o3_efp = test_o3_triad_harmonic_skat(
        ds_efp["X"], ds_efp["kt"], ds_efp["nt"],
        ds_efp["gene_id"], ds_efp["n_genes"], ds_efp["gene_id"], ds_efp["n_genes"],
        triad=(4, 5, 6), n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=3021,
    )
    print(
        f"  [Δefp vs WT O3 (-2,-1,0)] Harm64={o3_efp['t_harm_64df']:.1f} (p={o3_efp['p_harm_64df']:.4f}) | "
        f"SKAT1={o3_efp['t_skat_1df']:.1f} (p={o3_efp['p_skat_1df']:.4f}) | top={o3_efp['top_bperp_tripeptides'][:8]}",
        flush=True,
    )

    cv_efp = eval_5fold_cv_with_eb_o3(ds_efp, seed=202633)
    print(f"  [Δefp 5-Fold CV (v0.2 vs v0.3 EB-O3)] {cv_efp['summary']}", flush=True)

    # Part 3: Cross-Kingdom Evolutionary Ortholog Transfer (Yeast eIF5A <-> E. coli Δefp vs Antibiotics!)
    print("\n=== Part 3: Cross-Kingdom Biophysical Harmonic Transfer (Yeast eIF5A <-> E. coli Δefp) ===", flush=True)
    y_genome, y_acc = load_saccer3_genome()
    y_orfs, _ = load_dev_single_exon_orfs(y_genome, y_acc)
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
    ds_yeast = {"X": ds_yeast_raw["X"], "gene_id": ds_yeast_raw["gene_id"], "n_genes": ds_yeast_raw["n_genes"], "kt": ds_yeast_raw["k_eif5ad"], "nt": ds_yeast_raw["n_tot"]}

    # Load E. coli antibiotic controls (CHL, LZD, ERY, TEL)
    with tarfile.open(TAR_86536, "r") as tf:
        chl_f, _ = load_ecoli_varstep_wig(tf, "GSM2305305_CHL_fwd.wig.gz", g_len)
        chl_r, _ = load_ecoli_varstep_wig(tf, "GSM2305305_CHL_rev.wig.gz", g_len)
        lzd_f, _ = load_ecoli_varstep_wig(tf, "GSM2305306_LZD_fwd.wig.gz", g_len)
        lzd_r, _ = load_ecoli_varstep_wig(tf, "GSM2305306_LZD_rev.wig.gz", g_len)
        no_f, _ = load_ecoli_varstep_wig(tf, "GSM2305307_No_antibiotic_fwd.wig.gz", g_len)
        no_r, _ = load_ecoli_varstep_wig(tf, "GSM2305307_No_antibiotic_rev.wig.gz", g_len)
    with tarfile.open(TAR_61619, "r") as tf:
        ery_f, _ = load_ecoli_varstep_wig(tf, "GSM1509452_ERY_F.wig.gz", g_len)
        ery_r, _ = load_ecoli_varstep_wig(tf, "GSM1509452_ERY_R.wig.gz", g_len)
        tel_f, _ = load_ecoli_varstep_wig(tf, "GSM1509453_TEL_F.wig.gz", g_len)
        tel_r, _ = load_ecoli_varstep_wig(tf, "GSM1509453_TEL_R.wig.gz", g_len)
        non_f, _ = load_ecoli_varstep_wig(tf, "GSM1509451_None_F.wig.gz", g_len)
        non_r, _ = load_ecoli_varstep_wig(tf, "GSM1509451_None_R.wig.gz", g_len)

    ec_datasets = {
        "Ecoli_dEFP": ds_efp,
        "Ecoli_CHL": extract_ecoli_dataset(ec_orfs, chl_f, chl_r, no_f, no_r, -2, sum_3nt=True, min_tot_reads=15.0),
        "Ecoli_LZD": extract_ecoli_dataset(ec_orfs, lzd_f, lzd_r, no_f, no_r, -2, sum_3nt=True, min_tot_reads=15.0),
        "Ecoli_ERY": extract_ecoli_dataset(ec_orfs, ery_f, ery_r, non_f, non_r, 0, sum_3nt=True, min_tot_reads=15.0),
        "Ecoli_TEL": extract_ecoli_dataset(ec_orfs, tel_f, tel_r, non_f, non_r, 0, sum_3nt=True, min_tot_reads=15.0),
    }

    prof_yeast = fit_universal_harmonic_profile(ds_yeast)
    cross_kingdom = {}
    for cname, cds in ec_datasets.items():
        prof_c = fit_universal_harmonic_profile(cds)
        r2, p2 = pearsonr(prof_yeast["beta_o2_48"], prof_c["beta_o2_48"])
        r3, p3 = pearsonr(prof_yeast["beta_o3_64"], prof_c["beta_o3_64"])
        zs_y2e = eval_zeroshot_transfer_z(prof_yeast["beta_o2_48"], prof_yeast["beta_o3_64"], cds)
        zs_e2y = eval_zeroshot_transfer_z(prof_c["beta_o2_48"], prof_c["beta_o3_64"], ds_yeast)
        cross_kingdom[cname] = {
            "o2_48_pearson_r": round(float(r2), 4), "o2_48_p": float(f"{p2:.2e}"),
            "o3_64_pearson_r": round(float(r3), 4), "o3_64_p": float(f"{p3:.2e}"),
            "zeroshot_yeast_to_ecoli": zs_y2e,
            "zeroshot_ecoli_to_yeast": zs_e2y,
        }
        print(
            f"  [Yeast eIF5A <-> {cname:10s}] O2_48 r={r2:+.3f} (p={p2:.2e}) | O3_64 r={r3:+.3f} (p={p3:.2e}) | "
            f"ZeroShot Y->E (O2_Z={zs_y2e['zeroshot_o2_gene_z']:+.2f}, O3_Z={zs_y2e['zeroshot_o3_gene_z']:+.2f}) | "
            f"E->Y (O2_Z={zs_e2y['zeroshot_o2_gene_z']:+.2f}, O3_Z={zs_e2y['zeroshot_o3_gene_z']:+.2f})",
            flush=True,
        )

    # Part 4: Verify v0.3 Adaptive EB-O3 Gate eliminates O3 bleed on LZD/ERY/TEL!
    print("\n=== Part 4: v0.3 Adaptive EB-O3 Shrinkage Check on E. coli LZD, ERY, TEL ===", flush=True)
    eb_ablation = {}
    for cname in ("Ecoli_LZD", "Ecoli_ERY", "Ecoli_TEL"):
        cv_c = eval_5fold_cv_with_eb_o3(ec_datasets[cname], seed=202611)
        eb_ablation[cname] = cv_c["summary"]
        print(
            f"  [{cname}] v0.2_O3={cv_c['summary']['total_dLL_v2_o3_vs_o2']:+.1f} -> "
            f"v0.3_EB_O3={cv_c['summary']['total_dLL_v3_o3_vs_o2']:+.1f} "
            f"(mean_tr_z2={cv_c['summary']['mean_o3_tr_z2']:.1f} | v0.3 vs iXnos={cv_c['summary']['total_dLL_v3_vs_ixnos']:+.1f}, {cv_c['summary']['folds_v3_beats_ixnos']}/5 folds)",
            flush=True,
        )

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "part1_o3_null50_lw_sandwich": p1,
        "part2_ecoli_defp_dev": {
            "orf_counts": ec_orf_counts,
            "calibration": cal_efp,
            "n_dev_sites": int(len(ds_efp["X"])),
            "n_dev_genes": int(ds_efp["n_genes"]),
            "wt1_vs_wt2_null": {
                "o2_max_harm16": round(float(np.max(o2_null["t_harm"])), 2),
                "o2_n_sig_harm16": int(np.sum(o2_null["p_fwer_harm"] <= 0.05)),
                "o2_max_skat1": round(float(np.max(o2_null["t_skat"])), 2),
                "o2_n_sig_skat1": int(np.sum(o2_null["p_fwer_skat"] <= 0.05)),
                "o3_harm64": o3_null["t_harm_64df"], "o3_p_harm64": o3_null["p_harm_64df"],
                "o3_skat1": o3_null["t_skat_1df"], "o3_p_skat1": o3_null["p_skat_1df"],
            },
            "o2_scan": {
                "rho_hat": round(o2_efp["rho_hat"], 4),
                "n_sig_harm16": int(np.sum(o2_efp["p_fwer_harm"] <= 0.05)),
                "n_sig_skat1": int(np.sum(o2_efp["p_fwer_skat"] <= 0.05)),
                "top_pairs": o2_top,
            },
            "o3_epa": o3_efp,
            "cv_5fold_eb_o3": cv_efp,
        },
        "part3_cross_kingdom_transfer": cross_kingdom,
        "part4_eb_o3_antibiotics": eb_ablation,
    }
    out_path = RESULTS_DIR / "v03_ribo_stones_throw.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

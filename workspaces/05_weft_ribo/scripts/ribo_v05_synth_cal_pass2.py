#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) Pass 2 — Locked-Engine Synthetic Calibration & Oracle-Fail Suite (T05-S1, S3, S11).

Verifies under the exact locked `ribo_v02_harmonic_skat_gate.py` engine:
  0. Inline mathematical equivalence unit tests:
       - SparseNuisanceProjector vs NuisanceProjector: max_abs_diff < 1e-10
       - fit_cond_binomial_sparse_lbfgs vs fit_cond_binomial_with_gene_fe: QLL diff < 1e-3
  1. n = 200 Order-2 Pure Null under locked engine (exact Clopper-Pearson 95% CIs)
  2. n = 30 Naive-SKAT Oracle-Fail Null (strong ACF + OD: uncapped, site-level boot, disp_scale=1.0
     vs QB + Gene-Clustered B^perp SKAT on identical cohorts)
  3. n = 100 Dense-O2 -> O3 Leakage Null (80 planted AA pairs/face across all 3 faces of (-2,-1,0)
     so 40-cell cap saturates cleanly, ZERO Order-3):
       - Old capped `test_o3_triad_harmonic_skat` (first 30 reps) vs
       - New uncapped `test_o3_triad_uncapped_o2` (all 100 reps)

Writes:
  workspaces/05_weft_ribo/results/v05_ribo_synth_cal_pass2.json
"""

from __future__ import annotations

import json
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve
from scipy.special import expit
from scipy.stats import beta as beta_dist

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import (  # noqa: E402
    AA_TO_IDX, CODON_TO_AA, CODON_TO_G6,
    encode_order1_design,
    estimate_qb_weights,
    fit_cond_binomial_with_gene_fe,
)
from ribo_v02_harmonic_skat_gate import (  # noqa: E402
    NuisanceProjector,
    RESULTS_DIR,
    SparseNuisanceProjector,
    build_sparse_o1_csr,
    engine_sha256,
    eval_harmonic_pair_design,
    fit_cond_binomial_sparse_lbfgs,
    fit_site_harmonic_tables,
    scan_o2_harmonic_skat,
    simulate_v02_cohort,
    test_o3_triad_harmonic_skat,
    test_o3_triad_uncapped_o2,
)


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Tuple[float, float]:
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return round(lo, 4), round(hi, 4)


def run_unit_tests() -> Dict:
    rng = np.random.default_rng(12345)
    sim = simulate_v02_cohort(rng, mode="pure_null", n_genes=80, gene_len=70)
    X, kt, nt, gid, ng = sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"]
    Z1 = encode_order1_design(X, mode="codon")
    Z1_csr = build_sparse_o1_csr(X)
    w = np.minimum(nt, 25.0)
    y = kt / np.maximum(nt, 1.0)

    m_irls = fit_cond_binomial_with_gene_fe(Z1, kt, nt, gid, ng, w, ridge=20.0, max_iter=20)
    m_lb = fit_cond_binomial_sparse_lbfgs(Z1_csr, kt, nt, gid, ng, w, ridge_vec=20.0, max_iter=250, alpha_ridge=1e-6)
    q_irls = float(np.sum(w * (y * np.log(m_irls["p"]) + (1.0 - y) * np.log(1.0 - m_irls["p"]))))
    q_lb = float(np.sum(w * (y * np.log(m_lb["p"]) + (1.0 - y) * np.log(1.0 - m_lb["p"]))))
    qll_diff = abs(q_irls - q_lb)
    p_max_diff = float(np.max(np.abs(m_irls["p"] - m_lb["p"])))

    v = w * np.maximum(m_irls["p"] * (1.0 - m_irls["p"]), 1e-5)
    Xa = CODON_TO_AA[X]
    tbl = fit_site_harmonic_tables(Xa, weights=w)
    H = eval_harmonic_pair_design(Xa, tbl, 4, 5)
    p_dense = NuisanceProjector(Z1, v, gid, ng, ridge=20.0)
    p_sparse = SparseNuisanceProjector(Z1_csr, v, gid, ng, ridge_vec=20.0)
    proj_diff = float(np.max(np.abs(p_dense.project(H) - p_sparse.project(H))))
    hc2_diff = float(np.max(np.abs(p_dense.compute_hc2_leverage() - p_sparse.compute_hc2_leverage())))
    xi_test = np.random.default_rng(777).choice(np.array([-1.0, 1.0]), size=(ng, 10))
    rb_test = w * (y - m_irls["p"])
    bz_diff = float(
        np.max(
            np.abs(
                p_dense.compute_z_boot_coefs(rb_test, gid, ng, xi_test)
                - p_sparse.compute_z_boot_coefs(rb_test, gid, ng, xi_test)
            )
        )
    )

    assert qll_diff < 1e-3, f"L-BFGS QLL diff too large: {qll_diff}"
    assert proj_diff < 1e-10, f"SparseNuisanceProjector diff too large: {proj_diff}"
    assert hc2_diff < 1e-10, f"HC2 leverage diff too large: {hc2_diff}"
    assert bz_diff < 1e-10, f"Bz_boot diff too large: {bz_diff}"
    out = {
        "qll_diff_lbfgs_vs_irls": qll_diff,
        "p_max_diff_lbfgs_vs_irls": p_max_diff,
        "proj_max_abs_diff": proj_diff,
        "hc2_max_abs_diff": hc2_diff,
        "bz_boot_max_abs_diff": bz_diff,
        "passed": True,
    }
    print(f"  [Unit Tests PASS] {out}", flush=True)
    return out


def naive_site_fisher_skat_scan(
    X: np.ndarray,
    kt: np.ndarray,
    nt: np.ndarray,
    gid: np.ndarray,
    ng: int,
    n_boot: int = 200,
    min_cell_n: int = 10,
    z2_thresh: float = 2.0,
    harm_ridge: float = 10.0,
    seed: int = 0,
) -> float:
    """Oracle-fail Naive B^perp SKAT: standard parametric i.i.d. Binomial Fisher-information null
    (uncapped w = N, draws r_null ~ N(0, V_Fisher), ignores Beta-Binomial OD & within-gene ACF)."""
    N = len(X)
    Xa = CODON_TO_AA[X]
    Z1 = encode_order1_design(X, mode="codon")
    w = nt.astype(np.float64)
    m1 = fit_cond_binomial_with_gene_fe(Z1, kt, nt, gid, ng, w, ridge=20.0, max_iter=10)
    p_hat = m1["p"]
    v = w * np.maximum(p_hat * (1.0 - p_hat), 1e-5)
    r_resid = w * (kt / np.maximum(nt, 1.0) - p_hat)

    tables = fit_site_harmonic_tables(Xa, weights=w)
    proj = NuisanceProjector(Z1, v, gid, ng, ridge=20.0)
    rng = np.random.default_rng(seed)
    r_null = rng.normal(0.0, 1.0, size=(N, n_boot)) * np.sqrt(v)[:, None]
    Bz_null = cho_solve(proj.cho, proj.Z0_c.T @ r_null)

    pairs = list(combinations(range(7), 2))
    P = len(pairs)
    t_skat = np.zeros(P)
    tb_skat = np.zeros((P, n_boot))

    for idx, (i, j) in enumerate(pairs):
        H_orth = proj.project(eval_harmonic_pair_design(Xa, tables, i, j))
        d = H_orth.shape[1]
        HvH = H_orth.T @ (v[:, None] * H_orth)
        HvH.flat[:: d + 1] += harm_ridge
        cho_h = cho_factor(HvH, lower=True)
        beta_h = cho_solve(cho_h, H_orth.T @ r_resid)
        r_perp = r_resid - v * (H_orth @ beta_h)

        codes = Xa[:, i] * 20 + Xa[:, j]
        cnts = np.bincount(codes, minlength=400)
        active = np.flatnonzero(cnts >= min_cell_n)
        n_act = len(active)
        if n_act == 0:
            continue
        remap = np.full(400, -1, dtype=np.int32)
        remap[active] = np.arange(n_act, dtype=np.int32)
        cid = remap[codes]
        keep = cid >= 0
        s_idx = np.flatnonzero(keep).astype(np.int32)

        S_cs = sparse.csr_matrix((r_perp[keep], (cid[keep], s_idx)), shape=(n_act, N))
        u_obs = np.asarray(S_cs.sum(axis=1)).ravel()
        v_fisher = np.bincount(cid[keep], weights=v[keep], minlength=n_act)
        med_v = float(np.median(v_fisher[v_fisher > 0])) if np.any(v_fisher > 0) else 1.0
        denom = v_fisher + max(0.05 * med_v, 1e-8)

        z2_obs = (u_obs * u_obs) / denom
        t_skat[idx] = float(np.sum(np.maximum(0.0, z2_obs - z2_thresh) ** 2))

        S_ind = sparse.csr_matrix((np.ones(int(np.sum(keep))), (cid[keep], s_idx)), shape=(n_act, N))
        U_raw = S_ind @ r_null
        C_agg = sparse.csr_matrix((v[keep], (cid[keep], s_idx)), shape=(n_act, N))
        M_cell_h = C_agg @ H_orth
        M_cell_z = C_agg @ proj.Z0_c
        A_null = H_orth.T @ r_null
        U_corr = U_raw - M_cell_h @ cho_solve(cho_h, A_null) - M_cell_z @ Bz_null
        Z2_boot = (U_corr * U_corr) / denom[:, None]
        tb_skat[idx] = np.sum(np.maximum(0.0, Z2_boot - z2_thresh) ** 2, axis=0)

    max_bs = np.max(tb_skat, axis=0)
    p_fwer = (1.0 + np.sum(max_bs[None, :] >= t_skat[:, None], axis=1)) / (n_boot + 1.0)
    return float(np.min(p_fwer))


def simulate_dense_o2_leakage_cohort(
    rng: np.random.Generator,
    n_genes: int = 240,
    gene_len: int = 90,
    n_pairs_per_face: int = 80,
    effect_sd: float = 0.55,
    od_rho: float = 0.04,
    acf_phi: float = 0.65,
) -> Dict:
    """Simulate cohort with ZERO Order-3, but dense Order-2 effects (80 non-null AA pairs on EACH
    of the 3 faces (-2,-1), (-1,0), (-2,0)) so a 40-cell/face cap saturates cleanly!"""
    base_freq = rng.dirichlet(np.full(61, 2.0))
    for aa_ch, min_p in (("C", 0.025), ("D", 0.045), ("A", 0.025), ("P", 0.025), ("K", 0.020), ("R", 0.015)):
        base_freq[CODON_TO_AA == AA_TO_IDX[aa_ch]] = np.maximum(base_freq[CODON_TO_AA == AA_TO_IDX[aa_ch]], min_p)
    base_freq /= base_freq.sum()

    ranks = np.arange(1, n_genes + 1, dtype=np.float64)
    gene_expr = 800.0 * (ranks ** -1.05)
    rng.shuffle(gene_expr)
    alpha_g = rng.normal(0.0, 0.35, size=n_genes)

    rnase_o1 = rng.normal(0.0, 0.8, size=(7, 61))
    rnase_g6 = rng.normal(0.0, 0.6, size=(6, 6))

    # Plant 80 random non-null AA pairs on EACH face (4,5), (5,6), (4,6) -> ZERO Order-3!
    face_effects = {}
    for a, b in [(4, 5), (5, 6), (4, 6)]:
        eff = np.zeros(400, dtype=np.float64)
        chosen = rng.choice(400, size=n_pairs_per_face, replace=False)
        eff[chosen] = rng.normal(0.0, effect_sd, size=n_pairs_per_face)
        face_effects[(a, b)] = eff

    idx_P = AA_TO_IDX["P"]
    idx_D = AA_TO_IDX["D"]
    X_list, gid_list, kt_list, kc_list = [], [], [], []
    for g in range(n_genes):
        seq = rng.choice(61, size=gene_len + 6, p=base_freq)
        Xg = np.lib.stride_tricks.sliding_window_view(seq, 7)
        Xa = CODON_TO_AA[Xg]
        Xg6 = CODON_TO_G6[Xg]

        b_site = np.zeros(gene_len, dtype=np.float64)
        for pos in range(7):
            b_site += rnase_o1[pos, Xg[:, pos]]
        b_site += rnase_g6[Xg6[:, 5], Xg6[:, 6]]
        b_site += rng.normal(0.0, 0.7, size=gene_len)

        eta_dd = np.full(gene_len, alpha_g[g], dtype=np.float64)
        eta_dd += 0.35 * (Xa[:, 5] == idx_P) + 0.25 * (Xa[:, 6] == idx_D)
        for (a, b), eff in face_effects.items():
            eta_dd += eff[Xa[:, a] * 20 + Xa[:, b]]

        eps = np.zeros(gene_len, dtype=np.float64)
        sig_u = 0.25 * np.sqrt(1.0 - acf_phi ** 2)
        for t in range(gene_len):
            eps[t] = (acf_phi * eps[t - 1] if t > 0 else 0.0) + rng.normal(0.0, sig_u)
        p_true = expit(np.clip(eta_dd + eps, -8.0, 8.0))

        mu_n = np.clip(gene_expr[g] * np.exp(b_site * 0.45), 4.0, 2500.0)
        n_s = rng.poisson(mu_n)
        conc = (1.0 - od_rho) / od_rho
        p_draw = rng.beta(np.maximum(p_true * conc, 1e-3), np.maximum((1.0 - p_true) * conc, 1e-3))
        kt_s = rng.binomial(n_s, p_draw)
        kc_s = n_s - kt_s

        keep = n_s >= 5
        if np.any(keep):
            X_list.append(Xg[keep])
            gid_list.append(np.full(int(keep.sum()), g, dtype=np.int32))
            kt_list.append(kt_s[keep])
            kc_list.append(kc_s[keep])

    X = np.vstack(X_list)
    gid = np.concatenate(gid_list)
    kt = np.concatenate(kt_list)
    kc = np.concatenate(kc_list)
    nt = kt + kc
    u_g = np.unique(gid)
    mp = {int(g): idx for idx, g in enumerate(u_g)}
    gid = np.array([mp[int(g)] for g in gid], dtype=np.int32)
    return {"X": X, "gene_id": gid, "n_genes": len(u_g), "kt": kt, "kc": kc, "nt": nt}


def main() -> None:
    t0 = time.time()
    print("=== WEFT-Ribo Pass 2 Synthetic Calibration & Oracle-Fail Suite ===", flush=True)
    unit = run_unit_tests()

    # 1. n = 200 Order-2 Pure Null under locked engine
    t1 = time.time()
    n_o2 = 200
    c_harm, c_skat, c_omni = 0, 0, 0
    for r in range(n_o2):
        sim = simulate_v02_cohort(np.random.default_rng(30000 + r), mode="pure_null")
        res = scan_o2_harmonic_skat(
            sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
            sim["gene_id"], sim["n_genes"], use_qb_cap=True, gene_clustered_boot=True,
            n_boot=200, min_cell_n=10, seed=31000 + r,
        )
        c_harm += int(res["min_p_harm"] <= 0.05)
        c_skat += int(res["min_p_skat"] <= 0.05)
        c_omni += int(res["min_p_omnibus"] <= 0.05)
        if (r + 1) % 50 == 0:
            print(f"  [O2 Null200 {r+1}/{n_o2}] Harm={c_harm}/{r+1}, SKAT={c_skat}/{r+1}, Omni={c_omni}/{r+1} ({time.time()-t1:.1f}s)", flush=True)

    o2_null200 = {
        "n_reps": n_o2,
        "elapsed_sec": round(time.time() - t1, 1),
        "harm16": {"rej": c_harm, "rate": round(c_harm / n_o2, 4), "ci95": list(clopper_pearson_ci(c_harm, n_o2))},
        "skat1": {"rej": c_skat, "rate": round(c_skat / n_o2, 4), "ci95": list(clopper_pearson_ci(c_skat, n_o2))},
        "omnibus": {"rej": c_omni, "rate": round(c_omni / n_o2, 4), "ci95": list(clopper_pearson_ci(c_omni, n_o2))},
    }

    # 2. n = 30 Naive-SKAT Oracle-Fail Null (ACF=0.80, OD=0.06)
    t2 = time.time()
    n_or = 30
    or_naive_rej, or_method_harm, or_method_skat = 0, 0, 0
    for r in range(n_or):
        sim = simulate_v02_cohort(np.random.default_rng(32000 + r), mode="pure_null", od_rho=0.06, acf_phi=0.80)
        p_naive = naive_site_fisher_skat_scan(
            sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
            n_boot=200, min_cell_n=10, seed=32500 + r,
        )
        or_naive_rej += int(p_naive <= 0.05)

        res_m = scan_o2_harmonic_skat(
            sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
            sim["gene_id"], sim["n_genes"], use_qb_cap=True, gene_clustered_boot=True,
            n_boot=200, min_cell_n=10, seed=32800 + r,
        )
        or_method_harm += int(res_m["min_p_harm"] <= 0.05)
        or_method_skat += int(res_m["min_p_skat"] <= 0.05)
    naive_skat_oracle = {
        "n_reps": n_or,
        "elapsed_sec": round(time.time() - t2, 1),
        "oracle_fail_naive_skat": {"rej": or_naive_rej, "rate": round(or_naive_rej / n_or, 4), "ci95": list(clopper_pearson_ci(or_naive_rej, n_or))},
        "method_qb_gene_harm16": {"rej": or_method_harm, "rate": round(or_method_harm / n_or, 4), "ci95": list(clopper_pearson_ci(or_method_harm, n_or))},
        "method_qb_gene_skat1": {"rej": or_method_skat, "rate": round(or_method_skat / n_or, 4), "ci95": list(clopper_pearson_ci(or_method_skat, n_or))},
    }
    print(f"  [Naive-SKAT Oracle-Fail n={n_or}] {naive_skat_oracle}", flush=True)

    # 3. n = 100 Dense-O2 -> O3 Leakage Null (old capped vs new uncapped)
    t3 = time.time()
    n_leak = 100
    n_cap_oracle = 30
    cap_h, cap_s = 0, 0
    unc_h, unc_s, unc_o = 0, 0, 0
    nuis_cols_cap, nuis_cols_unc = [], []
    for r in range(n_leak):
        sim = simulate_dense_o2_leakage_cohort(np.random.default_rng(34000 + r))
        if r < n_cap_oracle:
            r_cap = test_o3_triad_harmonic_skat(
                sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
                sim["gene_id"], sim["n_genes"], triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
                n_boot=200, min_cell_n=10, z2_thresh=3.0, seed=34500 + r,
            )
            cap_h += int(r_cap["p_harm_64df"] <= 0.05)
            cap_s += int(r_cap["p_skat_1df"] <= 0.05)
            nuis_cols_cap.append(r_cap["n_nuis_cols"])

        r_unc = test_o3_triad_uncapped_o2(
            sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
            sim["gene_id"], sim["n_genes"], triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
            n_boot=200, min_cell_n=10, z2_thresh=3.0, seed=35000 + r,
        )
        unc_h += int(r_unc["p_harm_64df"] <= 0.05)
        unc_s += int(r_unc["p_skat_1df"] <= 0.05)
        unc_o += int(r_unc["p_omnibus"] <= 0.05)
        nuis_cols_unc.append(r_unc["n_nuis_cols"])
        if (r + 1) % 25 == 0:
            print(f"  [Dense-O2 Leakage {r+1}/{n_leak}] Uncapped Harm64={unc_h}/{r+1}, SKAT1={unc_s}/{r+1} ({time.time()-t3:.1f}s)", flush=True)

    dense_leak = {
        "n_reps_uncapped": n_leak,
        "n_reps_capped_oracle": n_cap_oracle,
        "elapsed_sec": round(time.time() - t3, 1),
        "mean_nuis_cols_capped": round(float(np.mean(nuis_cols_cap)), 1),
        "mean_nuis_cols_uncapped": round(float(np.mean(nuis_cols_unc)), 1),
        "capped_oracle_harm64": {"rej": cap_h, "rate": round(cap_h / n_cap_oracle, 4), "ci95": list(clopper_pearson_ci(cap_h, n_cap_oracle))},
        "capped_oracle_skat1": {"rej": cap_s, "rate": round(cap_s / n_cap_oracle, 4), "ci95": list(clopper_pearson_ci(cap_s, n_cap_oracle))},
        "uncapped_harm64": {"rej": unc_h, "rate": round(unc_h / n_leak, 4), "ci95": list(clopper_pearson_ci(unc_h, n_leak))},
        "uncapped_skat1": {"rej": unc_s, "rate": round(unc_s / n_leak, 4), "ci95": list(clopper_pearson_ci(unc_s, n_leak))},
        "uncapped_omnibus": {"rej": unc_o, "rate": round(unc_o / n_leak, 4), "ci95": list(clopper_pearson_ci(unc_o, n_leak))},
    }

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "unit_tests": unit,
        "o2_pure_null_200": o2_null200,
        "naive_skat_oracle_fail_30": naive_skat_oracle,
        "dense_o2_to_o3_leakage_100": dense_leak,
    }
    out_path = RESULTS_DIR / "v05_ribo_synth_cal_pass2.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

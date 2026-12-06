#!/usr/bin/env python3
"""WEFT-PolBar (Track 11 / F01) v0.3b Companion: E13 & E14 High-Burden gamma_te Null Calibration (T11-S15).

Runs strictly synthetic hg19-Opp-anchored controls (ZERO biological data, ZERO sealed splits):
  1. E13 exact population limit (10^6 SNVs) under differing margins AND opposite RC-even (zero RC-odd).
  2. E13 multi-direction high-burden adversarial zero-odd null: 6 random delta directions x 240 independent
     donors/arm (= 1,440 independent donors/arm) across N in {200, 1000, 4800, 20000} SNVs/donor.
  3. E14 burden-contrast calibration at (20,000 vs 300) and (5,000 vs 1,000) SNVs/donor under BOTH strong
     (||theta||=0.44) and biological (||theta||=0.15) identical nonzero RC-odd barcodes, demonstrating Z_te's
     AUC=1.000 failure vs gamma_te invariance (+ disclosing N=300 1/I_cond upward small-N mean shift).

Writes:
  workspaces/tier2_lab/11_weft_polbar/results/v03b_e13_e14_gamma_calibration.json
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import v01_polbar_gate_steps1to3 as stA  # noqa: E402
import v02_polbar_pole_pold1_and_bilateral as v02  # noqa: E402
import v03b_polbar_audit1_pass3 as v03b  # noqa: E402

RESULTS_DIR = stA.RESULTS_DIR
SCRATCH_DIR = stA.SCRATCH_DIR
OUT_JSON = RESULTS_DIR / "v03b_e13_e14_gamma_calibration.json"


def _sample_donor_counts(rng: np.random.Generator, p_S: np.ndarray, n_donors: int, n_mut: int) -> list:
    tri_u = np.ones(16, dtype=np.float64) / 16.0
    out = []
    for _ in range(n_donors):
        tc = rng.multinomial(n_mut, tri_u)
        tb = np.zeros((16, 4, 4), dtype=np.float64)
        for s in range(16):
            if tc[s] > 0:
                tb[s] = rng.multinomial(int(tc[s]), p_S[s].ravel()).reshape(4, 4)
        out.append(tb)
    return out


def main() -> None:
    t0 = time.time()
    print("=== WEFT-PolBar v0.3b E13/E14 High-Burden gamma_te Calibration ===", flush=True)
    opp_cache = SCRATCH_DIR / "hg19_bilateral_opp_cache.npz"
    stA.verify_sha256(opp_cache, v03b.HG19_OPP_CACHE_SHA)
    opp = v02.build_hg19_bilateral_opp_tables()["p23_full"][16:32].astype(np.float64)
    p0 = opp / opp.sum(axis=(1, 2), keepdims=True)

    rA = p0 * np.exp(np.array([0.0, -0.5, -0.5, 1.2])[None, :, None] + np.array([0.0, -0.5, -0.5, 1.2])[None, None, :])
    rA /= rA.sum(axis=(1, 2), keepdims=True)
    rB = p0 * np.exp(np.array([0.8, -0.3, -0.3, -0.2])[None, :, None] + np.array([-0.4, 0.6, -0.2, 0.0])[None, None, :])
    rB /= rB.sum(axis=(1, 2), keepdims=True)
    w_ev = np.exp((v03b.X_EVEN @ np.array([0.45, -0.35, 0.25, 0.25, -0.20, 0.15]))[None, :]).reshape(1, 4, 4)
    w_ev_inv = np.exp((v03b.X_EVEN @ (-np.array([0.45, -0.35, 0.25, 0.25, -0.20, 0.15])))[None, :]).reshape(1, 4, 4)
    pA_e13 = rA * w_ev; pA_e13 /= pA_e13.sum(axis=(1, 2), keepdims=True)
    pB_e13 = rB * w_ev_inv; pB_e13 /= pB_e13.sum(axis=(1, 2), keepdims=True)

    d_ref = np.array([0.30, -0.25, 0.20], dtype=np.float64)
    uA_ex, iA_ex, _ = v03b.donor_m2_cond_score(opp, 1e6 * pA_e13)
    uB_ex, iB_ex, _ = v03b.donor_m2_cond_score(opp, 1e6 * pB_e13)
    ex_lim = {
        "gamma_exact_expectation_A": float(f"{float(d_ref @ uA_ex) / float(d_ref @ iA_ex @ d_ref):.3e}"),
        "gamma_exact_expectation_B": float(f"{float(d_ref @ uB_ex) / float(d_ref @ iB_ex @ d_ref):.3e}"),
    }
    print(f"  E13 exact expectation (1e6 SNVs): A={ex_lim['gamma_exact_expectation_A']:.3e}, B={ex_lim['gamma_exact_expectation_B']:.3e}", flush=True)

    rng = np.random.default_rng(2026120690)
    # 6 fixed random unit directions, each with its own independent 240 donors/arm (= 1,440 independent donors/arm)
    dirs = [rng.normal(size=3) for _ in range(6)]
    dirs = [d / np.linalg.norm(d) for d in dirs]

    e13_multi = {}
    for n_burd in (200, 1000, 4800, 20000):
        dir_aucs = []
        per_dir_scores = []
        for dvec in dirs:
            donsA = _sample_donor_counts(rng, pA_e13, 240, n_burd)
            donsB = _sample_donor_counts(rng, pB_e13, 240, n_burd)
            g_pos = np.array([
                float(dvec @ u) / max(float(dvec @ I @ dvec), 1e-12)
                for u, I in (v03b.donor_m2_cond_score(opp, tb)[:2] for tb in donsA)
            ], dtype=np.float64)
            g_neg = np.array([
                float(dvec @ u) / max(float(dvec @ I @ dvec), 1e-12)
                for u, I in (v03b.donor_m2_cond_score(opp, tb)[:2] for tb in donsB)
            ], dtype=np.float64)
            yd = [1] * 240 + [0] * 240
            dir_aucs.append(v02.roc_auc_score_exact(yd, g_pos.tolist() + g_neg.tolist()))
            per_dir_scores.append((g_pos, g_neg))

        # Stratified independent-donor bootstrap of mean_dir_AUC (resampling 240 pos + 240 neg within each direction)
        brng = np.random.default_rng(8100 + n_burd)
        boot_means = np.empty(2000, dtype=np.float64)
        for b in range(2000):
            s_auc = 0.0
            for gp, gn in per_dir_scores:
                sp = gp[brng.integers(0, 240, size=240)]
                sn = gn[brng.integers(0, 240, size=240)]
                diff = sp[:, None] - sn[None, :]
                s_auc += (np.sum(diff > 0.0) + 0.5 * np.sum(diff == 0.0)) / (240.0 * 240.0)
            boot_means[b] = s_auc / len(per_dir_scores)
        lo, hi = np.quantile(boot_means, [0.025, 0.975])
        mean_pt = round(float(np.mean(dir_aucs)), 4)
        e13_multi[f"N_{n_burd}"] = {
            "n_directions": 6,
            "n_donors_per_arm_per_dir": 240,
            "n_independent_donors_per_arm": 6 * 240,
            "per_dir_AUCs": [round(x, 4) for x in dir_aucs],
            "mean_dir_AUC": mean_pt,
            "mean_dir_AUC_ci95": [round(float(lo), 4), round(float(hi), 4)],
        }
        print(f"  E13 6-dir N={n_burd:5d}: dir_AUCs={e13_multi[f'N_{n_burd}']['per_dir_AUCs']} | mean={mean_pt:.4f} {[round(float(lo), 4), round(float(hi), 4)]}", flush=True)

    # E14 burden contrast across strong (||theta||=0.44) & biological (||theta||=0.15), (20k vs 300) & (5k vs 1k)
    rng_e14 = np.random.default_rng(2026120691)
    e14_out = {}
    for amp_lbl, th_vec in [("strong_norm044", np.array([0.30, -0.25, 0.20])), ("bio_norm015", np.array([0.10, -0.085, 0.07]))]:
        p_sig = p0 * w_ev * np.exp((v03b.X_ODD @ th_vec)[None, :]).reshape(1, 4, 4)
        p_sig /= p_sig.sum(axis=(1, 2), keepdims=True)
        for n_hi, n_lo in [(20000, 300), (5000, 1000)]:
            d_hi = _sample_donor_counts(rng_e14, p_sig, 240, n_hi)
            d_lo = _sample_donor_counts(rng_e14, p_sig, 240, n_lo)
            g_hi, g_lo, z_hi, z_lo = [], [], [], []
            for lst_g, lst_z, dlist in ((g_hi, z_hi, d_hi), (g_lo, z_lo, d_lo)):
                for tb in dlist:
                    u, I, _ = v03b.donor_m2_cond_score(opp, tb)
                    num = float(th_vec @ u)
                    den = max(float(th_vec @ I @ th_vec), 1e-12)
                    lst_g.append(num / den)
                    lst_z.append(num / math.sqrt(den))
            yy = [1] * 240 + [0] * 240
            g_pt, g_lo95, g_hi95 = v03b.stratified_donor_bootstrap_auc(yy, g_hi + g_lo, n_boot=2000, seed=8200 + n_hi + n_lo)
            z_pt = round(v02.roc_auc_score_exact(yy, z_hi + z_lo), 4)
            k = f"{amp_lbl}__{n_hi}_vs_{n_lo}"
            e14_out[k] = {
                "n_donors_per_arm": 240,
                "hi_burden": n_hi, "lo_burden": n_lo,
                "gamma_hi_mean_med_sd": [round(float(np.mean(g_hi)), 4), round(float(np.median(g_hi)), 4), round(float(np.std(g_hi)), 4)],
                "gamma_lo_mean_med_sd": [round(float(np.mean(g_lo)), 4), round(float(np.median(g_lo)), 4), round(float(np.std(g_lo)), 4)],
                "gamma_te_AUC": g_pt, "gamma_te_ci95": [g_lo95, g_hi95],
                "Z_te_oracle_fail_AUC": z_pt,
            }
            print(f"  E14 {k:30s}: gamma_AUC={g_pt:.4f} {[g_lo95, g_hi95]} (hi_med={e14_out[k]['gamma_hi_mean_med_sd'][1]:.3f}, lo_med={e14_out[k]['gamma_lo_mean_med_sd'][1]:.3f}) | Z_te={z_pt:.4f}", flush=True)

    payload = {
        "track": "11_weft_polbar (v0.3b T11-S15 companion calibration)",
        "elapsed_sec": round(time.time() - t0, 2),
        "e13_exact_expectation": ex_lim,
        "e13_multi_direction_null": e13_multi,
        "e14_burden_contrast_calibration": e14_out,
        "note_on_small_N_gamma_te": "At nonzero RC-odd signal and very low donor burden (N=300), estimating unsmoothed I_cond inflates 1/(delta' I_cond delta) by ~10%, nudging gamma_te AUC slightly BELOW 0.50 when the higher-burden arm is positive (conservative, in stark contrast to Z_te's false-positive AUC=1.000).",
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"[DONE] Saved -> {OUT_JSON} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

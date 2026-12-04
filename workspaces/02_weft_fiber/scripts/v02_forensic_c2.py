#!/usr/bin/env python3
"""v02_forensic_c2.py — Forensic anti-mirage audit of C2 (and NAPA/WASF1/C1) in DEV:
  1. PCR duplicate / clonal fiber check (nearest-neighbor Hamming distance on Z & raw k/n)
  2. Exact 25 bp mean deamination profile across all 4 DEV loci (identify real open CRE peaks vs nucleosomes)
  3. Top PC1/PC2 eigenvector loadings of C2 (domain switch? periodic phasing? localized CRE hub?)
  4. Threshold sensitivity (min_frac in {0.10, 0.25, 0.40, 0.50}) on C2 hits
  5. What genomic feature is C2 (chr22:37,029,079-37,034,130) & check read-level alignment quality!
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from vault_guard import assert_dev_only
from v02_analyze_dev import load_dev_fiber_matrix, make_joint_strata, compute_lto_flank_rates, scan_locus_triplets
from weft_fiber_core import exact_stratified_2x2x2_fisher, stratified_tables_from_binary

EXT_DIR = Path(__file__).resolve().parents[3] / "scratch" / "02_weft_fiber" / "extracted"


def check_pcr_duplicates(run_acc: str, locus: str, label: str) -> None:
    assert_dev_only(run_accession=run_acc, locus=locus)
    d = load_dev_fiber_matrix(run_acc, locus)
    Z = d["Z_full"]  # (N, M)
    k = d["k_full"].astype(np.float32)
    n = np.maximum(d["n_full"].astype(np.float32), 1.0)
    frac = k / n
    st = d["strand"]
    N, M = Z.shape

    rng = np.random.default_rng(42)
    # Check within CT strand (and within GA strand) nearest-neighbor L1 distance on raw frac!
    for sid, sname in ((0, "CT"), (1, "GA")):
        idx = np.flatnonzero(st == sid)
        if idx.size < 200:
            continue
        sub = idx if idx.size <= 800 else rng.choice(idx, size=800, replace=False)
        F = frac[sub]  # (S, M)
        Zs = Z[sub]
        # Pairwise L1 distance on raw frac (S x S)
        # Use float32 L2 for speed then inspect near-identical pairs
        dists = np.sqrt(np.maximum(0.0, np.sum((F[:, None, :] - F[None, :, :]) ** 2, axis=2) / M))
        np.fill_diagonal(dists, 999.0)
        nn_rmse = dists.min(axis=1)
        # Also binary Hamming distance on Z
        hdist = np.abs(Zs[:, None, :].astype(np.int16) - Zs[None, :, :].astype(np.int16)).sum(axis=2)
        np.fill_diagonal(hdist, 999)
        nn_ham = hdist.min(axis=1)
        frac_exact_z = float((nn_ham == 0).mean())
        frac_near_rmse = float((nn_rmse < 0.05).mean())
        frac_very_near = float((nn_rmse < 0.10).mean())
        print(
            f"  [PCR-Dup {label:14s} {sname} n={sub.size:3d}/{idx.size:4d}] "
            f"NN_RMSE(p01/p05/p50)={np.quantile(nn_rmse,0.01):.3f}/{np.quantile(nn_rmse,0.05):.3f}/{np.quantile(nn_rmse,0.50):.3f} | "
            f"frac(RMSE<0.05)={frac_near_rmse:.3f}, frac(RMSE<0.10)={frac_very_near:.3f} | "
            f"NN_Ham(p05/p50)={np.quantile(nn_ham,0.05):.1f}/{np.quantile(nn_ham,0.50):.1f} (exactZ={frac_exact_z:.3f})"
        )


def check_profiles_and_eigenvectors(run_acc: str, locus: str, label: str) -> None:
    assert_dev_only(run_accession=run_acc, locus=locus)
    d = load_dev_fiber_matrix(run_acc, locus, bin_bp=100)
    k = d["k_full"].astype(np.float64)
    n = np.maximum(d["n_full"].astype(np.float64), 1.0)
    frac = k / n
    centers = d["bin_centers_full"]
    mean_f = frac.mean(axis=0)
    std_f = frac.std(axis=0)

    print(f"\n  [Profile {label:14s} N={d['N_keep']:4d} M={frac.shape[1]} core=[{d['core_lo']},{d['core_hi']}]]")
    # Print compact 100 bp mean deamination profile
    prof_str = " ".join(f"{int(c)//100}:{mf:.2f}" for c, mf in zip(centers, mean_f))
    print(f"    100bp mean(k/n): {prof_str}")

    # Regress out fiber global rate from continuous frac and check PC1/PC2 loadings!
    gr = k.sum(axis=1) / np.maximum(n.sum(axis=1), 1.0)
    gr_z = (gr - gr.mean()) / (gr.std() + 1e-12)
    fc = frac - mean_f[None, :]
    beta = (gr_z[:, None] * fc).mean(axis=0)
    f_res = fc - gr_z[:, None] * beta[None, :]
    R = np.corrcoef(f_res.T)
    evals, evecs = np.linalg.eigh(R)
    order = np.argsort(evals)[::-1]
    evals = evals[order]
    evecs = evecs[:, order]
    print(f"    Continuous frac RESIDUAL top-5 evals: {[round(float(x), 2) for x in evals[:5]]} (PC1={100*evals[0]/len(evals):.1f}%)")
    pc1 = evecs[:, 0]
    pc2 = evecs[:, 1]
    print(f"    PC1 loadings (100bp): {[round(float(x), 2) for x in pc1]}")
    print(f"    PC2 loadings (100bp): {[round(float(x), 2) for x in pc2]}")
    # Check lag autocorrelation of mean_f and of PC1 (looking for ~180-200 bp nucleosome phasing!)
    pc1_ac = [round(float(np.corrcoef(pc1[:-lag], pc1[lag:])[0, 1]), 2) for lag in range(1, 8)]
    print(f"    PC1 spatial ACF (lags 100..700 bp): {pc1_ac}")


def check_c2_threshold_sensitivity() -> None:
    print("\n=== Threshold Sensitivity on K562_C2 & GM12878_C2 (Fixed-Width B=20 LTO) ===")
    for run_acc, label in (("SRR34300553", "K562_C2"), ("SRR34300039", "GM12878_C2")):
        assert_dev_only(run_accession=run_acc, locus="C2")
        for min_frac in (0.10, 0.25, 0.40, 0.50):
            d = load_dev_fiber_matrix(run_acc, "C2", bin_bp=100, min_k=2, min_frac=min_frac)
            mean_occ = float(d["Z_full"].mean())
            sc = scan_locus_triplets(d, strat_mode="fixed_width_lto", do_cv_and_strand=True)
            regs = sc.get("regimes", {})
            loc_r = regs.get("local_lt300", {})
            med_r = regs.get("medium_300_999", {})
            lng_r = regs.get("long_ge1000", {})
            print(
                f"  [{label:10s} frac>={min_frac:.2f}] mean_occ={mean_occ:.3f} M={sc.get('M_informative'):2d} | "
                f"local +/{loc_r.get('n_sig_pos',0)} -/{loc_r.get('n_sig_neg',0)} | "
                f"med +/{med_r.get('n_sig_pos',0)}(srep={med_r.get('n_sig_pos_strand_replicated',0)}) -/{med_r.get('n_sig_neg',0)} | "
                f"long +/{lng_r.get('n_sig_pos',0)}(srep={lng_r.get('n_sig_pos_strand_replicated',0)},cv+={lng_r.get('n_sig_pos_oof_dll_positive',0)}) -/{lng_r.get('n_sig_neg',0)}"
            )


def main() -> None:
    print("=== 1. PCR Duplicate / Clonal Fiber Forensic Check ===")
    for run_acc, loc, label in (
        ("SRR34300553", "C2", "K562_C2"),
        ("SRR34300039", "C2", "GM12878_C2"),
        ("SRR34300034", "NAPA", "GM12878_NAPA"),
        ("SRR34300035", "WASF1", "GM12878_WASF1"),
        ("SRR34300040", "C1", "GM12878_C1"),
    ):
        check_pcr_duplicates(run_acc, loc, label)

    print("\n=== 2. 100 bp Mean Deamination Profiles & Residual Eigenvectors ===")
    for run_acc, loc, label in (
        ("SRR34300553", "C2", "K562_C2"),
        ("SRR34300039", "C2", "GM12878_C2"),
        ("SRR34300034", "NAPA", "GM12878_NAPA"),
        ("SRR34300035", "WASF1", "GM12878_WASF1"),
        ("SRR34300040", "C1", "GM12878_C1"),
    ):
        check_profiles_and_eigenvectors(run_acc, loc, label)

    check_c2_threshold_sensitivity()


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""v02_diagnose_c2.py — Deep diagnostic inspection of DEV loci (especially C2)
to distinguish genuine multi-CRE 3-way hubs from domain-wide bistability,
haplotype/aneuploidy mixtures, repeats, or residual enzyme heterogeneity.

Enforces vault_guard.assert_dev_only() on all loci and runs.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np

from vault_guard import assert_dev_only
from v02_analyze_dev import load_dev_fiber_matrix, make_joint_strata, compute_lto_flank_rates
from weft_fiber_core import exact_stratified_2x2x2_fisher, stratified_tables_from_binary, pythagorean_cmi_2x2x2

RESULTS_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dev_results.json"
LOCI_META_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dev_loci_coords.json"
RMSK_PATH = Path("/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz")


def main() -> None:
    res = json.loads(RESULTS_PATH.read_text())
    loci_meta = json.loads(LOCI_META_PATH.read_text())
    for loc in loci_meta:
        assert_dev_only(locus=loc)

    print("=== 1. Top Long-Range (>=1 kb) & Medium (300-999 bp) Hits in EXP 3 ===")
    for ds_name, sc in res["exp3_dev_3way_scans"].items():
        for reg in ("long_ge1000", "medium_300_999"):
            r = sc.get("regimes", {}).get(reg, {})
            hits = r.get("top_pos_hits", [])
            if hits:
                print(f"\n  [{ds_name} | {reg}] total_pos={r['n_sig_pos']} (srep={r['n_sig_pos_strand_replicated']}, cv+={r['n_sig_pos_oof_dll_positive']})")
                for h in hits[:5]:
                    print(
                        f"    bp={h['centers_bp']} sep={h['min_sep_bp']} occ={h['marginals']} "
                        f"th={h['theta_cmle']} z={h['z_exact_lto']} p+={h['p_pos']:.2e} "
                        f"CT={h.get('CT_only',{}).get('z')}/{h.get('CT_only',{}).get('theta')} "
                        f"GA={h.get('GA_only',{}).get('z')}/{h.get('GA_only',{}).get('theta')} "
                        f"srep={h.get('strand_replicated')} "
                        f"cv_dLL={h.get('cv_delta_ll3',{}).get('oof_delta_ll_nats')} "
                        f"skel={h.get('skeleton_regime_dom_stratum')} TFs={h.get('tfs_at_bins')}"
                    )

    print("\n=== 2. Top Cell-Type dd Hits in EXP 4 (GM12878 vs K562 on C2) ===")
    c2_dd = res["exp4_celltype_dd"]["C2"]
    print("  2-way dd top 5:")
    for h in c2_dd["dd_2way_ge300bp"]["top_hits"][:5]:
        print(f"    bp={h['centers_bp']} sep={h['sep_bp']} GM={h['occ_GM']} K5={h['occ_K562']} dth={h['dtheta_12_cmle']} p={h['p_two']:.2e} srep={h['strand_replicated']} TFs={h['tfs']}")
    print("  3-way dd top 5:")
    for h in c2_dd["dd_3way_ge500bp"]["top_hits"][:5]:
        print(f"    bp={h['centers_bp']} sep={h['min_sep_bp']} dth={h['dtheta_123_cmle']} z={h['z_exact']} p={h['p_two']:.2e} srep={h['strand_replicated']}")

    print("\n=== 3. Per-Fiber Global Rate Histogram & Bin-Occupancy Profile for C2 (GM12878 vs K562) ===")
    for run_acc, label in (("SRR34300039", "GM12878_C2"), ("SRR34300553", "K562_C2"), ("SRR34300034", "GM12878_NAPA")):
        loc = label.split("_")[1]
        assert_dev_only(run_accession=run_acc, locus=loc)
        d = load_dev_fiber_matrix(run_acc, loc)
        Z = d["Z_full"]
        gr = d["k_full"].sum(axis=1) / np.maximum(d["n_full"].sum(axis=1), 1)
        qs = np.quantile(gr, [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95])
        hist, _ = np.histogram(gr, bins=np.linspace(0, 0.8, 17))
        occ = Z.mean(axis=0)
        print(f"\n  [{label}] N={d['N_keep']} M={Z.shape[1]} core=[{d['core_lo']},{d['core_hi']}]")
        print(f"    global_rate quantiles (5..95%): {[round(float(x),3) for x in qs]}")
        print(f"    global_rate hist (0.00..0.80 step 0.05): {hist.tolist()}")
        print(f"    bin occ (100bp): {[round(float(x),2) for x in occ]}")
        # Check PCA / top eigenvalues of Z correlation matrix (is there a latent 1D/2D domain mode?)
        Zc = Z - Z.mean(axis=0, keepdims=True)
        sd = Zc.std(axis=0, keepdims=True)
        ok = sd.ravel() > 0.05
        R_mat = np.corrcoef(Z[:, ok].T)
        eigvals = np.sort(np.linalg.eigvalsh(R_mat))[::-1]
        print(f"    top 6 correlation eigenvalues (of {ok.sum()} bins): {[round(float(x),2) for x in eigvals[:6]]} (PC1 frac={eigvals[0]/ok.sum():.3f})")
        # Also check partial correlation eigenvalues AFTER regressing out global_rate!
        gr_std = (gr - gr.mean()) / (gr.std() + 1e-12)
        Z_ok = Z[:, ok].astype(np.float64)
        beta = (gr_std[:, None] * (Z_ok - Z_ok.mean(axis=0))).mean(axis=0)
        Z_res = Z_ok - Z_ok.mean(axis=0) - gr_std[:, None] * beta[None, :]
        R_res = np.corrcoef(Z_res.T)
        ev_res = np.sort(np.linalg.eigvalsh(R_res))[::-1]
        print(f"    top 6 RESIDUAL (post global_rate) eigenvalues: {[round(float(x),2) for x in ev_res[:6]]} (PC1 frac={ev_res[0]/ok.sum():.3f})")

    print("\n=== 4. RepeatMasker Check Across All 4 DEV Loci ===")
    if RMSK_PATH.exists():
        by_chrom = {}
        for loc, info in loci_meta.items():
            by_chrom.setdefault(info["chrom"], []).append((loc, info["ref_start"], info["ref_end"]))
        rmsk_hits = {loc: [] for loc in loci_meta}
        with gzip.open(RMSK_PATH, "rt") as fin:
            for line in fin:
                p = line.split("\t")
                if len(p) < 13:
                    continue
                ch = p[5]
                if ch not in by_chrom:
                    continue
                s, e = int(p[6]), int(p[7])
                rname, rclass = p[10], p[11]
                for loc, r0, r1 in by_chrom[ch]:
                    if e >= r0 and s <= r1:
                        rmsk_hits[loc].append((max(0, s - r0), min(r1 - r0, e - r0), rname, rclass))
        for loc, hits in rmsk_hits.items():
            cov = sum(e - s for s, e, _, _ in hits)
            tot = loci_meta[loc]["ref_len_bp"]
            print(f"  {loc:5s}: {len(hits)} repeats covering {cov}/{tot} bp ({100*cov/tot:.1f}%) -> {hits[:6]}")


if __name__ == "__main__":
    main()

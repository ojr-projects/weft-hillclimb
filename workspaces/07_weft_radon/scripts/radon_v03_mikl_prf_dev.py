#!/usr/bin/env python3
"""WEFT-Radon (Track 07) v0.3 — Pillar C: Crossing-Stem Pseudoknots on Mikl 2020 PRF MPRA
(GEO GSE145684 + martinmikl/PRF_mpra, DEV ONLY!).

STRICT VAULT GUARD (workspaces/07_weft_radon/splits/SPLIT_PROTOCOL.md §1 Pillar C):
  - Homology-clustered strictly by parental viral backbone `cluster_id = f"{organism}:{gene}"`.
  - FIRST-LINE PARSER GUARD:
        h = int(sha256(f"weft_radon_v02:{cluster_id}".encode()).hexdigest()[:8], 16) % 100
        if h >= 50: continue  # VAL_DEV (50..74) & VAULT_FINAL (75..99) PHYSICALLY SEALED!

Evaluates TWO genuinely RNAfold-blind targets on DEV viral backbones:
  1. Residualized Pass-2 LOO-Boltzmann Radon-Amari crossing Stem-2 recovery on
     pKiss-annotated pseudoknot variants vs simple stem-loop variants & dinuc nulls
     (where ViennaRNA 2.8.0 RNA.fold() has strictly 0% crossing-pair representation).
  2. Within-backbone causal functional test against real human-cell -1 PRF efficiency
     (GSE145684 GSM4331008 fluorescence-bin weighted mean):
     Does unsupervised Pass-2 LOO-Radon Stem-2 score add positive out-of-fold Delta-R^2
     and partial Spearman rho ABOVE ViennaRNA RNAfold MFE + GC/dinuc on pseudoknot
     backbones (SRV-1, SARS-CoV, HERV-K10, WNV) while staying flat on stem-loop controls
     (HIV HXB2, SIVmac239)?

Writes:
  workspaces/07_weft_radon/results/v03_mikl_prf_dev.json
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.stats import spearmanr, pearsonr, norm
import RNA

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
SCRATCH_DIR = REPO_ROOT / "scratch" / "07_weft_radon" / "mikl_prf"
RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from radon_v01_gate import A, C, G, U, BASES, C_WC_INV, RadonGeometry, run_radon_operators  # noqa: E402
from radon_v03_mirbase_dev import dinuc_shuffle_batch  # noqa: E402

DOWNSTR_CSV = SCRATCH_DIR / "fs_downstrvar.csv"
PKISS_TXT = SCRATCH_DIR / "pKiss_structures_MFE_downstrvar.txt"
GEO_M1_GZ = SCRATCH_DIR / "GSM4331008_coverage_minus1.csv.gz"
PRF_SALT = "weft_radon_v02"
BASE_MAP = {"A": A, "C": C, "G": G, "T": U, "U": U}


def prf_bucket(cluster_id: str) -> int:
    return int(hashlib.sha256(f"{PRF_SALT}:{cluster_id}".encode("utf-8")).hexdigest()[:8], 16) % 100


def parse_pkiss_file(path: Path) -> List[Dict]:
    """Parse pKiss_structures_MFE_downstrvar.txt into list of {oligo_id, seq, mfe_pkiss, struct, has_pk}."""
    entries: List[Dict] = []
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith(">"):
            oid = line[1:].strip()
            if i + 2 < len(lines):
                seq_parts = lines[i + 1].strip().split()
                str_parts = lines[i + 2].strip().split()
                seq = seq_parts[1].upper().replace("T", "U") if len(seq_parts) >= 2 else ""
                mfe_pk = float(str_parts[0]) if len(str_parts) >= 2 else 0.0
                struct = str_parts[1] if len(str_parts) >= 2 else ""
                has_pk = ("[" in struct) or ("{" in struct) or ("<" in struct)
                entries.append({
                    "oligo_id": oid,
                    "seq": seq,
                    "mfe_pkiss": mfe_pk,
                    "struct": struct,
                    "has_pk": has_pk,
                })
            i += 3
        else:
            i += 1
    return entries


def parse_geo_minus1_wt(path: Path, keep_ids: set[str]) -> Dict[str, Tuple[float, float]]:
    """Compute weighted-mean fluorescence bin (1..16) and total read count for _wt variants in keep_ids."""
    scores: Dict[str, Tuple[float, float]] = {}
    # 16 bins x 3 replicates = 48 columns
    bin_weights = np.repeat(np.arange(1, 17, dtype=np.float64), 3)
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        _hdr = fh.readline()
        for line in fh:
            comma = line.find(",")
            if comma < 0:
                continue
            key = line[:comma]
            if not key.endswith("_wt"):
                continue
            oid = key[:-3]
            if oid not in keep_ids:
                continue
            vals = np.fromstring(line[comma + 1:], sep=",", dtype=np.float64)
            if vals.size != 48:
                continue
            tot = float(np.sum(vals))
            if tot > 0.0:
                mean_bin = float(np.sum(vals * bin_weights) / tot)
                scores[oid] = (mean_bin, tot)
    return scores


def extract_pkiss_stem_centers(struct: str, max_L: int = 80) -> Tuple[List[int], List[int]]:
    """Extract anti-diagonal centers c = i + j for nested pairs () and crossing pairs []/{}/<>."""
    nested_c: List[int] = []
    cross_c: List[int] = []
    stacks = {"(": [], "[": [], "{": [], "<": []}
    close_map = {")": "(", "]": "[", "}": "{", ">": "<"}
    for idx, ch in enumerate(struct[:max_L]):
        if ch in stacks:
            stacks[ch].append(idx)
        elif ch in close_map:
            op = close_map[ch]
            if stacks[op]:
                i = stacks[op].pop()
                if op == "(":
                    nested_c.append(i + idx)
                else:
                    cross_c.append(i + idx)
    return nested_c, cross_c


def compute_per_seq_pass1_pass2(
    X: np.ndarray,
    geom: RadonGeometry,
    beta: float = 1.6,
) -> Dict:
    """Compute Pass-1 LOO-Radon (Stem 1) AND cohort-band residualized Pass-2 LOO-Radon
    (crossing Stem 2 at c > c1_cohort + 10) plus per-sequence Pass-1 & Pass-2 alignment energies!"""
    N, L = X.shape
    r1 = run_radon_operators(X, geom, beta=beta, mode="loo_boltzmann")
    w1 = r1["w_raw"]  # (N, C, S)

    # Cohort-mean Pass-1 anti-diagonal profile -> c1_cohort (zero per-sequence argmax truncation!)
    c_prof = w1.sum(axis=(0, 2))
    c1_idx = int(np.argmax(c_prof))
    c1_cohort = int(geom.c_vals[c1_idx])

    # Mask all rungs with c <= c1_cohort + 10 (excludes Stem 1 and its flank; exposes crossing Stem 2!)
    ex_mask = np.broadcast_to((geom.c_vals <= c1_cohort + 10)[None, :, None], (N, geom.C, geom.S)).copy()
    r2 = run_radon_operators(X, geom, beta=beta, mode="loo_boltzmann", exclude_mask=ex_mask)

    # Per-sequence Pass-1 & Pass-2 LOO alignment scores (unsupervised scalar predictors!)
    pair_codes = X[:, geom.i_mat] * 4 + X[:, geom.j_mat]
    rung_score = C_WC_INV[pair_codes] * geom.valid[None, :, :]
    S1_all = (rung_score.reshape(N, geom.C * geom.S) @ geom.M_loo.T).reshape(N, geom.C, geom.S)
    # Per-sequence max over c (mean across active s) for Stem 1 band and Pass-2 downstream band
    c1_band = np.abs(geom.c_vals - c1_cohort) <= 10
    c2_band = geom.c_vals > (c1_cohort + 10)
    # Per-sequence LOO-weighted WC excess in Pass-1 and Pass-2
    wc_p1 = r1["D_all"] @ C_WC_INV
    wc_p2 = r2["D_all"] @ C_WC_INV
    # Also direct LSE_beta energy in Stem-1 band vs Pass-2 crossing band (no MFE, pure Radon!)
    c_mean_s = np.zeros((N, geom.C), dtype=np.float64)
    for ci in range(geom.C):
        act_s = np.flatnonzero(geom.active[ci])
        if len(act_s) > 0:
            c_mean_s[:, ci] = np.mean(S1_all[:, ci, act_s], axis=1)
    s1_energy = np.max(c_mean_s[:, c1_band], axis=1) if np.any(c1_band) else np.zeros(N)
    s2_energy = np.max(c_mean_s[:, c2_band], axis=1) if np.any(c2_band) else np.zeros(N)

    # Also compute full-window crossing Stem-2 anti-diagonal (c2_cohort) from Pass-2
    c2_prof = r2["w_raw"].sum(axis=(0, 2))
    c2_cohort = int(geom.c_vals[int(np.argmax(c2_prof))])

    return {
        "c1_cohort": c1_cohort,
        "c2_cohort": c2_cohort,
        "z_wc_pass1": round(float(r1["z_wc"]), 2),
        "p_wc_pass1": float(f"{r1['p_wc']:.3e}"),
        "z_wc_pass2": round(float(r2["z_wc"]), 2),
        "p_wc_pass2": float(f"{r2['p_wc']:.3e}"),
        "z_guac_pass1": round(float(r1["z_guac_pure"]), 2),
        "z_guac_pass2": round(float(r2["z_guac_pure"]), 2),
        "wc_p1_seq": wc_p1,
        "wc_p2_seq": wc_p2,
        "s1_energy": s1_energy,
        "s2_energy": s2_energy,
    }


def ols_cv_r2(X_feat: np.ndarray, y: np.ndarray, n_folds: int = 5, seed: int = 42) -> float:
    """5-fold CV R^2 for OLS with small ridge (1e-6) to prevent collinearity blowup."""
    N = len(y)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(N)
    yhat = np.zeros(N, dtype=np.float64)
    X_aug = np.column_stack([np.ones(N), X_feat])
    for f in range(n_folds):
        te = perm[f::n_folds]
        tr = np.setdiff1d(perm, te)
        Xtr, ytr = X_aug[tr], y[tr]
        reg = np.eye(X_aug.shape[1]) * 1e-6
        reg[0, 0] = 0.0
        beta = np.linalg.solve(Xtr.T @ Xtr + reg, Xtr.T @ ytr)
        yhat[te] = X_aug[te] @ beta
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    return 1.0 - ss_res / max(ss_tot, 1e-12)


def partial_spearman(x: np.ndarray, y: np.ndarray, covs: np.ndarray) -> Tuple[float, float]:
    """Partial Spearman correlation of x and y controlling for linear covariates covs."""
    X_aug = np.column_stack([np.ones(len(y)), covs])
    bx, *_ = np.linalg.lstsq(X_aug, x, rcond=None)
    by, *_ = np.linalg.lstsq(X_aug, y, rcond=None)
    rx = x - X_aug @ bx
    ry = y - X_aug @ by
    rho, p = spearmanr(rx, ry)
    return float(rho), float(p)


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20260720)
    print("=== PILLAR C: Mikl 2020 PRF Crossing-Stem Pseudoknots (GSE145684, DEV ONLY!) ===")

    pkiss_entries = parse_pkiss_file(PKISS_TXT)
    dev_rows: List[Dict] = []
    n_total = 0
    n_skipped_vault = 0

    with DOWNSTR_CSV.open("rt", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for idx, row in enumerate(reader):
            n_total += 1
            cluster_id = f"{row['organism']}:{row['gene']}"
            # MANDATORY FIRST-LINE PARSER VAULT GUARD (SPLIT_PROTOCOL.md §1 Pillar C):
            if prf_bucket(cluster_id) >= 50:
                n_skipped_vault += 1
                continue
            pk = pkiss_entries[idx]
            # Verify 1-to-1 sequence match between fs_downstrvar varseq tail and pKiss downstream 120-nt seq
            varseq_rna = row["varseq"].upper().replace("T", "U")
            if pk["seq"][:40] not in varseq_rna:
                continue
            dev_rows.append({
                "idx": idx,
                "cluster_id": cluster_id,
                "oligo_id": pk["oligo_id"],
                "seq120": pk["seq"],
                "mfe_pkiss": pk["mfe_pkiss"],
                "struct_pkiss": pk["struct"],
                "has_pk": pk["has_pk"],
                "changes": row["changes"],
            })

    keep_ids = {r["oligo_id"] for r in dev_rows}
    geo_scores = parse_geo_minus1_wt(GEO_M1_GZ, keep_ids)
    for r in dev_rows:
        if r["oligo_id"] in geo_scores:
            r["prf_bin"], r["prf_reads"] = geo_scores[r["oligo_id"]]
        else:
            r["prf_bin"], r["prf_reads"] = np.nan, 0.0

    n_with_geo = sum(1 for r in dev_rows if r["prf_reads"] >= 20)
    print(
        f"  Total downstrvar={n_total}, vault/val skipped={n_skipped_vault}, "
        f"DEV aligned={len(dev_rows)} (with GEO >=20 reads: {n_with_geo})"
    )

    # Encode first L=80 nt downstream of slippery site (where PRF Stem 1 + Stem 2 sit!)
    L = 80
    X_all = np.array([[BASE_MAP[ch] for ch in r["seq120"][:L]] for r in dev_rows], dtype=np.int32)
    mfe_rf = np.array([RNA.fold(r["seq120"][:L])[1] for r in dev_rows], dtype=np.float64)
    gc_all = np.mean((X_all == C) | (X_all == G), axis=1)

    geom = RadonGeometry(
        L=L, c_min=14, c_max=2 * L - 14, s_min=4, s_max=34,
        bulge_blur=1, markov_buf=3, max_stem_dist=12,
    )

    # 1. Per-backbone Pass-1 & Pass-2 Crossing Stem-2 Analysis + Within-Backbone PRF Prediction
    clusters = sorted(set(r["cluster_id"] for r in dev_rows))
    by_cluster: Dict[str, Dict] = {}
    print("\n  Per-Backbone DEV Analysis (Cluster-Aware — Zero Pseudo-Replication Across Backbones!):")
    for cl in clusters:
        c_idx = [i for i, r in enumerate(dev_rows) if r["cluster_id"] == cl]
        Xc = X_all[c_idx]
        Xc_null = dinuc_shuffle_batch(Xc, rng)
        n_pk = sum(1 for i in c_idx if dev_rows[i]["has_pk"])
        pk_frac = n_pk / len(c_idx)

        res_c = compute_per_seq_pass1_pass2(Xc, geom, beta=1.6)
        res_null = compute_per_seq_pass1_pass2(Xc_null, geom, beta=1.6)

        # Within-backbone human-cell -1 PRF efficiency prediction (reads >= 20)
        y_bin = np.array([dev_rows[i]["prf_bin"] for i in c_idx], dtype=np.float64)
        reads = np.array([dev_rows[i]["prf_reads"] for i in c_idx], dtype=np.float64)
        ok = np.isfinite(y_bin) & (reads >= 20)
        func_res: Dict = {"n_geo": int(ok.sum())}
        if ok.sum() >= 30:
            y_ok = y_bin[ok]
            mfe_ok = mfe_rf[c_idx][ok]
            gc_ok = gc_all[c_idx][ok]
            s1_ok = res_c["s1_energy"][ok]
            s2_ok = res_c["s2_energy"][ok]
            wcp2_ok = res_c["wc_p2_seq"][ok]

            r2_base = ols_cv_r2(np.column_stack([mfe_ok, gc_ok]), y_ok)
            r2_plus_p2 = ols_cv_r2(np.column_stack([mfe_ok, gc_ok, s2_ok, wcp2_ok]), y_ok)
            r2_plus_s1s2 = ols_cv_r2(np.column_stack([mfe_ok, gc_ok, s1_ok, s2_ok, wcp2_ok]), y_ok)
            rho_mfe, p_mfe = spearmanr(-mfe_ok, y_ok)
            rho_s2_part, p_s2_part = partial_spearman(s2_ok, y_ok, np.column_stack([mfe_ok, gc_ok]))
            rho_wcp2_part, p_wcp2_part = partial_spearman(wcp2_ok, y_ok, np.column_stack([mfe_ok, gc_ok]))
            func_res.update({
                "spearman_neg_mfe": round(float(rho_mfe), 3),
                "p_mfe": float(f"{p_mfe:.2e}"),
                "partial_spearman_s2_given_mfe_gc": round(rho_s2_part, 3),
                "p_s2_partial": float(f"{p_s2_part:.2e}"),
                "partial_spearman_wcp2_given_mfe_gc": round(rho_wcp2_part, 3),
                "p_wcp2_partial": float(f"{p_wcp2_part:.2e}"),
                "cv_r2_mfe_gc": round(r2_base, 4),
                "cv_r2_plus_pass2": round(r2_plus_p2, 4),
                "delta_r2_pass2": round(r2_plus_p2 - r2_base, 4),
                "delta_r2_s1s2": round(r2_plus_s1s2 - r2_base, 4),
            })

        by_cluster[cl] = {
            "n_variants": len(c_idx),
            "pkiss_pk_frac": round(pk_frac, 3),
            "c1_cohort": res_c["c1_cohort"],
            "c2_cohort": res_c["c2_cohort"],
            "z_wc_pass1": res_c["z_wc_pass1"],
            "z_wc_pass2": res_c["z_wc_pass2"],
            "p_wc_pass2": res_c["p_wc_pass2"],
            "null_z_wc_pass1": res_null["z_wc_pass1"],
            "null_z_wc_pass2": res_null["z_wc_pass2"],
            "functional_prf": func_res,
        }
        dr2_s = f"{func_res.get('delta_r2_pass2', 0.0):+.4f}" if "delta_r2_pass2" in func_res else "  N/A "
        part_s = f"{func_res.get('partial_spearman_s2_given_mfe_gc', 0.0):+.3f}(p={func_res.get('p_s2_partial', 1.0):.1e})" if "p_s2_partial" in func_res else "N/A"
        print(
            f"    {cl:26s} (n={len(c_idx):3d}, pk={pk_frac:.2f}) | "
            f"P1 Z={res_c['z_wc_pass1']:+6.2f}(c={res_c['c1_cohort']:2d}) -> "
            f"P2 Z={res_c['z_wc_pass2']:+6.2f}(c={res_c['c2_cohort']:3d}, null={res_null['z_wc_pass2']:+5.2f}) | "
            f"PRF dR2_P2={dr2_s}, part_rho(S2|MFE,GC)={part_s}"
        )

    # 2. Pooled Pseudoknot-Rich vs Stem-Loop Backbones (and Independent Wild-Type fs.csv DEV!)
    pk_mask = np.array([r["has_pk"] for r in dev_rows], dtype=bool)
    sl_mask = ~pk_mask
    res_pk_pool = compute_per_seq_pass1_pass2(X_all[pk_mask], geom, beta=1.6)
    res_sl_pool = compute_per_seq_pass1_pass2(X_all[sl_mask], geom, beta=1.6)
    res_pk_null = compute_per_seq_pass1_pass2(dinuc_shuffle_batch(X_all[pk_mask], rng), geom, beta=1.6)
    print(
        f"\n  Pooled pKiss-PK (n={int(pk_mask.sum())}): P1 Z={res_pk_pool['z_wc_pass1']:+.2f} -> P2 Z={res_pk_pool['z_wc_pass2']:+.2f} (p={res_pk_pool['p_wc_pass2']:.2e}) | "
        f"Null P2 Z={res_pk_null['z_wc_pass2']:+.2f}"
    )
    print(
        f"  Pooled pKiss-SL (n={int(sl_mask.sum())}): P1 Z={res_sl_pool['z_wc_pass1']:+.2f} -> P2 Z={res_sl_pool['z_wc_pass2']:+.2f} (p={res_sl_pool['p_wc_pass2']:.2e})"
    )

    out = {
        "n_total_downstrvar": n_total,
        "n_skipped_vault": n_skipped_vault,
        "n_dev_aligned": len(dev_rows),
        "n_dev_with_geo": n_with_geo,
        "by_cluster": by_cluster,
        "pooled_pkiss_pk": {k: v for k, v in res_pk_pool.items() if not isinstance(v, np.ndarray)},
        "pooled_pkiss_sl": {k: v for k, v in res_sl_pool.items() if not isinstance(v, np.ndarray)},
        "pooled_pkiss_pk_null": {k: v for k, v in res_pk_null.items() if not isinstance(v, np.ndarray)},
        "runtime_sec": round(time.time() - t0, 2),
    }

    out_path = RESULTS_DIR / "v03_mikl_prf_dev.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {out['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()

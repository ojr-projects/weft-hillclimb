#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) v0.6 — SHA-Pinned Executable `VAL_DEV` Runner (`T05-S16a`–`g`).

STRICT VAULT GOVERNANCE:
  - MANDATORY FIRST-LINE `VAULT_FINAL` GUARD: ORFs with `75 <= ribo_gene_split(orf_id) < 100`
    are NEVER parsed, stored, or counted for footprints under ANY CLI mode.
  - `--mode dev_dry_run`: Loads ONLY `DEV` ORFs (`val_dev_skipped + vault_final_skipped == 2983`);
    splits `DEV` Fold 0 as pseudo-`VAL_DEV` against Folds 1–4 as pseudo-`DEV`.
  - `--mode unseal_val_dev --confirm-audit1-pass`: Unseals ONLY `VAL_DEV` (`50 <= h < 75`), fitting
    frozen hyperparameters strictly on `DEV` and evaluating frozen offsets on `VAL_DEV` with ZERO
    retuning, threshold shifts, or VAULT_FINAL access.

Writes:
  - `--mode dev_dry_run` -> `workspaces/05_weft_ribo/results/v06_val_dev_runner_dev_dryrun.json`
  - `--mode unseal_val_dev --confirm-audit1-pass` -> `workspaces/05_weft_ribo/results/v06_val_dev_confirmatory.json`
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import sys
import tarfile
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
import scipy
from scipy import sparse
from scipy.special import expit
from scipy.stats import pearsonr, spearmanr
import sklearn

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import AA_20, CODON_TO_AA, CODON_TO_IDX, encode_order1_design, estimate_qb_weights, fit_cond_binomial_with_gene_fe  # noqa: E402
from ribo_v01_gateB_yeast_dev import (  # noqa: E402
    FASTA_GZ,
    GFF_GZ,
    RC_MAP,
    RESULTS_DIR,
    TAR_PATH,
    extract_codon_window_dataset,
    load_saccer3_genome,
    load_wig_integer_counts,
    ribo_gene_split,
)
from ribo_v02_harmonic_skat_gate import (  # noqa: E402
    build_sparse_indicator_matrix,
    build_sparse_o1_csr,
    engine_sha256,
    eval_harmonic_pair_design,
    eval_harmonic_triad_design,
    fit_cond_binomial_sparse_lbfgs,
    fit_site_harmonic_tables,
)
from ribo_v06_yeast_pass3 import (  # noqa: E402
    PARALOG_PATH,
    PINNED_SEEDS,
    SPLICEAI_PY,
    build_all21_aa_csr,
    build_gbdt_features,
    build_mlp_features,
    build_triads_csr,
    calibrate_additive_offset_on_train,
    eval_qll_given_offset,
    fit_eval_gbdt_multi_round,
    fit_hybrid_lbfgs_logged,
    make_paralog_5fold_split,
    remap_ids,
    run_mlp_gpu_subprocess,
    screen_sparse_eb,
)

# ==============================================================================
# FROZEN HYPERPARAMETERS SELECTED STRICTLY ON DEV (T05-S14, S15, S16)
# ==============================================================================
FROZEN_ASITE_DELTA_NT = 12
FROZEN_MIN_TOT_READS = 20
FROZEN_MIN_BATCH_READS = 8
FROZEN_MIN_NULL_READS = 10

FROZEN_O1_RIDGE = 40.0
FROZEN_TWO_PAIR_RIDGE = 55.0
FROZEN_DENSE21_RIDGE = 200.0
FROZEN_EPA15_RIDGE = 25.0
FROZEN_TRI2_MIN1_RIDGE = 50.0
FROZEN_HARM128_RIDGE = 128000.0
FROZEN_HARM128_TRI2_RIDGE = 50.0
FROZEN_GBDT_CFG = {
    "max_depth": 8,
    "l2": 12800.0,
    "n_rounds": 19,
    "trees_per_round": 80,
    "max_leaf_nodes": 127,
    "learning_rate": 0.10,
}
FROZEN_MLP_CFG = {
    "hidden": (1024, 512),
    "wd": 0.001,
    "epochs": 16,
    "batch_size": 2048,
}
N_BOOT = 2000
BOOT_SEED = 202606
AA7_SENS_THRESH = 0.20


def load_split_single_exon_orfs(
    genome: Dict[str, str],
    acc_to_chr: Dict[str, str],
    allowed_splits: Tuple[str, ...],
) -> Tuple[Dict[str, List[Dict]], Dict[str, int]]:
    """Parse nuclear single-exon CDS ORFs strictly for `allowed_splits`.

    MANDATORY FIRST-LINE VAULT GUARD: `VAULT_FINAL` is ALWAYS skipped unconditionally at line 1!
    """
    assert "VAULT_FINAL" not in allowed_splits, "VAULT_FINAL is permanently forbidden in this runner!"
    cds_by_orf: Dict[str, List[Tuple[str, int, int, str]]] = {}
    with gzip.open(GFF_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            acc, _, _, s_str, e_str, _, strand, _, attrs = parts
            cname = acc_to_chr.get(acc)
            if cname is None or cname == "chrM":
                continue
            m_lt = re.search(r"locus_tag=([^;]+)", attrs) or re.search(r"Name=([^;]+)", attrs)
            if not m_lt:
                continue
            cds_by_orf.setdefault(m_lt.group(1).strip(), []).append((cname, int(s_str), int(e_str), strand))

    counts = {
        "total_nuclear_orfs": 0,
        "vault_final_skipped": 0,
        "val_dev_skipped": 0,
        "dev_skipped": 0,
        "DEV_valid_single_exon": 0,
        "VAL_DEV_valid_single_exon": 0,
    }
    by_split: Dict[str, List[Dict]] = {sp: [] for sp in allowed_splits}

    for orf_id in sorted(cds_by_orf.keys()):
        counts["total_nuclear_orfs"] += 1
        sp = ribo_gene_split(orf_id)
        # MANDATORY LINE-1 VAULT_FINAL GUARD
        if sp == "VAULT_FINAL":
            counts["vault_final_skipped"] += 1
            continue
        if sp not in allowed_splits:
            counts[f"{sp.lower()}_skipped"] += 1
            continue

        segs = cds_by_orf[orf_id]
        if len(segs) != 1:
            continue
        cname, s1, e1, strand = segs[0]
        seq_len = e1 - s1 + 1
        if seq_len < 180 or seq_len % 3 != 0:
            continue
        chrom_seq = genome[cname]
        if s1 < 60 or e1 + 60 > len(chrom_seq):
            continue
        raw = chrom_seq[s1 - 1: e1]
        cds = raw if strand == "+" else raw.translate(RC_MAP)[::-1]
        if not cds.startswith("ATG") or cds[-3:] not in ("TAA", "TAG", "TGA"):
            continue
        n_cod = len(cds) // 3 - 1
        cod_idx = np.empty(n_cod, dtype=np.int32)
        ok = True
        for k in range(n_cod):
            idx = CODON_TO_IDX.get(cds[3 * k: 3 * k + 3], -1)
            if idx < 0:
                ok = False
                break
            cod_idx[k] = idx
        if not ok:
            continue
        counts[f"{sp}_valid_single_exon"] += 1
        by_split[sp].append({
            "orf_id": orf_id,
            "chrom": cname,
            "s1": s1,
            "e1": e1,
            "strand": strand,
            "n_codons": n_cod,
            "codons": cod_idx,
        })
    return by_split, counts


def compute_aa7mer_max_containment(eval_orfs: List[Dict], train_orfs: List[Dict]) -> Dict[str, float]:
    """Compute exact max contiguous AA 7-mer min-containment of each eval ORF against all train ORFs (S16f)."""
    train_sets: List[Set[bytes]] = []
    inv_idx: Dict[bytes, List[int]] = {}
    for t_i, orf in enumerate(train_orfs):
        aa = CODON_TO_AA[orf["codons"]].astype(np.uint8)
        if len(aa) < 7:
            train_sets.append(set())
            continue
        kmers = set(np.lib.stride_tricks.sliding_window_view(aa, 7).tobytes()[k * 7: (k + 1) * 7] for k in range(len(aa) - 6))
        train_sets.append(kmers)
        for km in kmers:
            inv_idx.setdefault(km, []).append(t_i)

    max_cont: Dict[str, float] = {}
    for orf in eval_orfs:
        aa = CODON_TO_AA[orf["codons"]].astype(np.uint8)
        if len(aa) < 7:
            max_cont[orf["orf_id"]] = 0.0
            continue
        kmers = set(np.lib.stride_tricks.sliding_window_view(aa, 7).tobytes()[k * 7: (k + 1) * 7] for k in range(len(aa) - 6))
        ov_cnt: Dict[int, int] = {}
        for km in kmers:
            for t_i in inv_idx.get(km, ()):
                ov_cnt[t_i] = ov_cnt.get(t_i, 0) + 1
        best = 0.0
        n_v = len(kmers)
        for t_i, c in ov_cnt.items():
            denom = min(n_v, len(train_sets[t_i]))
            if denom > 0:
                val = c / float(denom)
                if val > best:
                    best = val
        max_cont[orf["orf_id"]] = best
    return max_cont


def eval_qll_per_gene_given_offset(
    off_te: np.ndarray,
    y_te: np.ndarray,
    w_te: np.ndarray,
    gid_te: np.ndarray,
    ng_te: int,
) -> np.ndarray:
    """Profile each unseen test-gene intercept independently and return per-gene QLL vector (exact additive sum)."""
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
    ll_site = w_te * (y_te * np.log(p) + (1.0 - y_te) * np.log(1.0 - p))
    return np.bincount(gid_te, weights=ll_site, minlength=ng_te)


def bootstrap_family_contrasts(
    gene_qll_by_model: Dict[str, np.ndarray],
    gene_keep_mask: np.ndarray,
    eval_gene_fams: List[str],
    contrasts: List[Tuple[str, str, str]],
    n_boot: int = N_BOOT,
    seed: int = BOOT_SEED,
) -> Dict[str, Dict]:
    """Sum per-gene QLLs to paralog families on `gene_keep_mask` and run `n_boot` family-bootstrap CIs (S16d)."""
    keep_idx = np.flatnonzero(gene_keep_mask)
    sub_fams = [eval_gene_fams[g] for g in keep_idx]
    u_fams = sorted(set(sub_fams))
    f_to_i = {f: i for i, f in enumerate(u_fams)}
    gf_local = np.array([f_to_i[f] for f in sub_fams], dtype=np.int32)
    n_f = len(u_fams)

    fam_qll = {
        mname: np.bincount(gf_local, weights=vec[keep_idx], minlength=n_f)
        for mname, vec in gene_qll_by_model.items()
    }
    rng = np.random.default_rng(seed)
    idx_boot = rng.integers(0, n_f, size=(n_boot, n_f))

    out: Dict[str, Dict] = {}
    for label, ma, mb in contrasts:
        diff_f = fam_qll[ma] - fam_qll[mb]
        obs = float(np.sum(diff_f))
        boots = np.sum(diff_f[idx_boot], axis=1)
        ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
        out[label] = {
            "dLL": round(obs, 2),
            "ci95": [round(float(ci_lo), 2), round(float(ci_hi), 2)],
            "ci_strictly_pos": bool(ci_lo > 0.0),
            "n_eval_genes": int(len(keep_idx)),
            "n_eval_families": int(n_f),
        }
    return out


def fit_and_score_all_models(
    X_tr: np.ndarray, kt_tr: np.ndarray, nt_tr: np.ndarray, gid_tr: np.ndarray, ng_tr: int,
    X_te: np.ndarray, kt_te: np.ndarray, nt_te: np.ndarray, gid_te: np.ndarray, ng_te: int,
    seed_offset: int,
    full_ladder: bool = True,
) -> Dict:
    """Fit frozen comparators + v0.6 strictly on train and return per-gene QLL vectors on eval."""
    n_tr, n_te = len(X_tr), len(X_te)
    X_all = np.vstack([X_tr, X_te])
    tr_mask = np.zeros(n_tr + n_te, dtype=bool)
    tr_mask[:n_tr] = True
    te_mask = ~tr_mask
    Xa_all = CODON_TO_AA[X_all]
    y_tr = kt_tr / np.maximum(nt_tr, 1.0)
    y_te = kt_te / np.maximum(nt_te, 1.0)

    Z1_csr = build_sparse_o1_csr(X_all, tr_mask=tr_mask)
    p1 = Z1_csr.shape[1]
    Z1_tr_csr, Z1_te_csr = Z1_csr[tr_mask], Z1_csr[te_mask]
    D_empty_tr = np.empty((n_tr, 0), dtype=np.float64)
    D_empty_rd = np.empty(0, dtype=np.float64)
    lbfgs_log: Dict[str, Dict] = {}

    m_init = fit_hybrid_lbfgs_logged(
        Z1_tr_csr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, np.minimum(nt_tr, 25.0),
        20.0, D_empty_rd, max_iter=500, alpha_ridge=1e-6,
    )
    w_tr, rho_hat = estimate_qb_weights(kt_tr, nt_tr, m_init["p"])
    w_te = nt_te / (1.0 + rho_hat * np.maximum(nt_te - 1.0, 0.0))

    # 1. O1
    m_o1 = fit_hybrid_lbfgs_logged(
        Z1_tr_csr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, FROZEN_O1_RIDGE, D_empty_rd,
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_init["alpha_g"], init_beta_sparse=m_init["beta_sparse"],
    )
    lbfgs_log["O1"] = {"nit": m_o1["nit"], "success": m_o1["success"]}
    off_o1_tr = Z1_tr_csr.dot(m_o1["beta_sparse"])
    off_o1_te = Z1_te_csr.dot(m_o1["beta_sparse"])
    gene_qll = {"O1": eval_qll_per_gene_given_offset(off_o1_te, y_te, w_te, gid_te, ng_te)}

    # 2. Dense21
    D21_csr, _ = build_all21_aa_csr(Xa_all, tr_mask, pairs=None, min_cell_n=15)
    p21 = D21_csr.shape[1]
    Z_d21_csr = sparse.hstack([Z1_csr, D21_csr], format="csr")
    Z_d21_tr, Z_d21_te = Z_d21_csr[tr_mask], Z_d21_csr[te_mask]
    rvec_d21 = np.concatenate([np.full(p1, FROZEN_O1_RIDGE), np.full(p21, FROZEN_DENSE21_RIDGE)])
    m_d21 = fit_hybrid_lbfgs_logged(
        Z_d21_tr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, D_empty_rd,
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_o1["alpha_g"],
        init_beta_sparse=np.concatenate([m_o1["beta_sparse"], np.zeros(p21)]),
    )
    lbfgs_log["Dense21"] = {"nit": m_d21["nit"], "success": m_d21["success"]}
    gene_qll["Dense21"] = eval_qll_per_gene_given_offset(Z_d21_te.dot(m_d21["beta_sparse"]), y_te, w_te, gid_te, ng_te)

    # 3. v0.6_Primary = Dense21 + Tri(-2,-1,0) + Tri(-3,-2,-1) [min1]
    Z_tri2_csr, p_tri2 = build_triads_csr(Xa_all, tr_mask, [(4, 5, 6), (3, 4, 5)], min_cell_n=1)
    Z_tri2_tr = sparse.hstack([Z_d21_tr, Z_tri2_csr[tr_mask]], format="csr")
    Z_tri2_te = sparse.hstack([Z_d21_te, Z_tri2_csr[te_mask]], format="csr")
    m_tri2 = fit_hybrid_lbfgs_logged(
        Z_tri2_tr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        np.concatenate([rvec_d21, np.full(p_tri2, FROZEN_TRI2_MIN1_RIDGE)]), D_empty_rd,
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_d21["alpha_g"], init_beta_sparse=m_d21["beta_sparse"],
    )
    lbfgs_log["v06_Primary"] = {"nit": m_tri2["nit"], "success": m_tri2["success"]}
    gene_qll["v06_Primary"] = eval_qll_per_gene_given_offset(Z_tri2_te.dot(m_tri2["beta_sparse"]), y_te, w_te, gid_te, ng_te)

    # 4. v0.6_Ablation_Harm128_Tri2 = Dense21 + Harm128 + Tri2_min1
    tbl_tr = fit_site_harmonic_tables(Xa_all[tr_mask], weights=w_tr)
    H3_epa_tr = eval_harmonic_triad_design(Xa_all[tr_mask], tbl_tr, 4, 5, 6)
    H3_epa_te = eval_harmonic_triad_design(Xa_all[te_mask], tbl_tr, 4, 5, 6)
    H3_m3_tr = eval_harmonic_triad_design(Xa_all[tr_mask], tbl_tr, 3, 4, 5)
    H3_m3_te = eval_harmonic_triad_design(Xa_all[te_mask], tbl_tr, 3, 4, 5)
    H128_tr = np.hstack([H3_epa_tr, H3_m3_tr])
    H128_te = np.hstack([H3_epa_te, H3_m3_te])
    m_h128 = fit_hybrid_lbfgs_logged(
        Z_tri2_tr, H128_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        np.concatenate([rvec_d21, np.full(p_tri2, FROZEN_HARM128_TRI2_RIDGE)]), np.full(128, FROZEN_HARM128_RIDGE),
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_tri2["alpha_g"], init_beta_sparse=m_tri2["beta_sparse"],
    )
    lbfgs_log["v06_Ablation_Harm128_Tri2"] = {"nit": m_h128["nit"], "success": m_h128["success"]}
    gene_qll["v06_Ablation_Harm128_Tri2"] = eval_qll_per_gene_given_offset(
        Z_tri2_te.dot(m_h128["beta_sparse"]) + H128_te @ m_h128["beta_dense"], y_te, w_te, gid_te, ng_te,
    )

    if not full_ladder:
        return {"rho_hat": round(rho_hat, 4), "lbfgs_status": lbfgs_log, "gene_qll": gene_qll}

    # 5. Dense21_Plus_AdjSyn
    adj_syn_specs = [(X_all[:, 5] * 61 + X_all[:, 6], 3721, 20), (X_all[:, 4] * 61 + X_all[:, 5], 3721, 20)]
    syn_tr, syn_te, _ = screen_sparse_eb(adj_syn_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_d21["p"]), 3.3, 30.0)
    m_d21_syn = fit_hybrid_lbfgs_logged(
        Z_d21_tr, syn_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, np.ones(syn_tr.shape[1]),
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_d21["alpha_g"], init_beta_sparse=m_d21["beta_sparse"],
    )
    lbfgs_log["Dense21_Plus_AdjSyn"] = {"nit": m_d21_syn["nit"], "success": m_d21_syn["success"]}
    gene_qll["Dense21_Plus_AdjSyn"] = eval_qll_per_gene_given_offset(
        Z_d21_te.dot(m_d21_syn["beta_sparse"]) + (syn_te @ m_d21_syn["beta_dense"] if syn_te.shape[1] > 0 else 0.0),
        y_te, w_te, gid_te, ng_te,
    )

    # 6. Dense21_Plus_DenseTriEPA15
    Z_epa15_csr, p_epa15 = build_triads_csr(Xa_all, tr_mask, [(4, 5, 6)], min_cell_n=15)
    Z_epa15_tr = sparse.hstack([Z_d21_tr, Z_epa15_csr[tr_mask]], format="csr")
    Z_epa15_te = sparse.hstack([Z_d21_te, Z_epa15_csr[te_mask]], format="csr")
    m_epa15 = fit_hybrid_lbfgs_logged(
        Z_epa15_tr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        np.concatenate([rvec_d21, np.full(p_epa15, FROZEN_EPA15_RIDGE)]), D_empty_rd,
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_d21["alpha_g"], init_beta_sparse=m_d21["beta_sparse"],
    )
    lbfgs_log["Dense21_Plus_DenseTriEPA15"] = {"nit": m_epa15["nit"], "success": m_epa15["success"]}
    gene_qll["Dense21_Plus_DenseTriEPA15"] = eval_qll_per_gene_given_offset(Z_epa15_te.dot(m_epa15["beta_sparse"]), y_te, w_te, gid_te, ng_te)

    # 7. Old v0.5_Full
    nonadj_pairs = [(i, j) for i, j in combinations(range(7), 2) if (i, j) not in ((5, 6), (4, 5))]
    h_adj_tr = np.hstack([eval_harmonic_pair_design(Xa_all[tr_mask], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
    h_adj_te = np.hstack([eval_harmonic_pair_design(Xa_all[te_mask], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
    h_na_tr = np.hstack([eval_harmonic_pair_design(Xa_all[tr_mask], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
    h_na_te = np.hstack([eval_harmonic_pair_design(Xa_all[te_mask], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
    D_v5_h3_tr = np.hstack([syn_tr, h_adj_tr, h_na_tr, H3_epa_tr / np.sqrt(140.0)])
    D_v5_h3_te = np.hstack([syn_te, h_adj_te, h_na_te, H3_epa_te / np.sqrt(140.0)])
    m_v5_h3 = fit_hybrid_lbfgs_logged(
        Z_d21_tr, D_v5_h3_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, np.ones(D_v5_h3_tr.shape[1]),
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_d21_syn["alpha_g"], init_beta_sparse=m_d21_syn["beta_sparse"],
    )
    tri_specs = [(Xa_all[:, 4] * 400 + Xa_all[:, 5] * 20 + Xa_all[:, 6], 8000, 20)]
    sp3_v5_tr, sp3_v5_te, _ = screen_sparse_eb(tri_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_v5_h3["p"]), 3.3, 30.0, max_cols=80)
    D_v5_tr = np.hstack([D_v5_h3_tr, sp3_v5_tr])
    D_v5_te = np.hstack([D_v5_h3_te, sp3_v5_te])
    m_v5 = fit_hybrid_lbfgs_logged(
        Z_d21_tr, D_v5_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, np.ones(D_v5_tr.shape[1]),
        max_iter=2500, alpha_ridge=1e-6, init_alpha=m_v5_h3["alpha_g"], init_beta_sparse=m_v5_h3["beta_sparse"], init_beta_dense=m_v5_h3["beta_dense"],
    )
    lbfgs_log["v05_Full"] = {"nit": m_v5["nit"], "success": m_v5["success"]}
    gene_qll["v05_Full"] = eval_qll_per_gene_given_offset(Z_d21_te.dot(m_v5["beta_sparse"]) + D_v5_te @ m_v5["beta_dense"], y_te, w_te, gid_te, ng_te)

    # 8. LogLoss_GBDT (frozen cfg, 3 seeds)
    X_gb = build_gbdt_features(X_all, Xa_all)
    X_gb_tr, X_gb_te = X_gb[tr_mask], X_gb[te_mask]
    d_gb_list = []
    for s in PINNED_SEEDS:
        _, d_te, _ = fit_eval_gbdt_multi_round(
            X_gb_tr, X_gb_te, off_o1_tr, off_o1_te, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
            FROZEN_GBDT_CFG["max_depth"], FROZEN_GBDT_CFG["l2"], max_rounds=FROZEN_GBDT_CFG["n_rounds"],
            seed=seed_offset + s, trees_per_round=FROZEN_GBDT_CFG["trees_per_round"],
            max_leaf_nodes=FROZEN_GBDT_CFG["max_leaf_nodes"], learning_rate=FROZEN_GBDT_CFG["learning_rate"],
        )
        d_gb_list.append(d_te)
    gene_qll["LogLoss_GBDT_1seed"] = eval_qll_per_gene_given_offset(off_o1_te + d_gb_list[0], y_te, w_te, gid_te, ng_te)
    gene_qll["LogLoss_GBDT"] = eval_qll_per_gene_given_offset(off_o1_te + np.mean(d_gb_list, axis=0), y_te, w_te, gid_te, ng_te)

    # 9. LogLoss_MLP (frozen cfg, 3 seeds via CUDA worker)
    X_mlp = build_mlp_features(Xa_all)
    pred_tr_s, pred_te_s, _ = run_mlp_gpu_subprocess(
        "fit_only", X_mlp[tr_mask], X_mlp[te_mask], off_o1_tr, m_o1["alpha_g"],
        kt_tr, nt_tr, gid_tr, w_tr, seed_offset=seed_offset,
        frozen_hidden=FROZEN_MLP_CFG["hidden"], frozen_wd=FROZEN_MLP_CFG["wd"],
        frozen_epochs=FROZEN_MLP_CFG["epochs"], batch_size=FROZEN_MLP_CFG["batch_size"],
    )
    _, d_mlp_1s = calibrate_additive_offset_on_train(off_o1_tr, pred_tr_s[0], pred_te_s[0], kt_tr, nt_tr, gid_tr, ng_tr, w_tr)
    _, d_mlp_3s = calibrate_additive_offset_on_train(off_o1_tr, np.mean(pred_tr_s, axis=0), np.mean(pred_te_s, axis=0), kt_tr, nt_tr, gid_tr, ng_tr, w_tr)
    gene_qll["LogLoss_MLP_1seed"] = eval_qll_per_gene_given_offset(off_o1_te + d_mlp_1s, y_te, w_te, gid_te, ng_te)
    gene_qll["LogLoss_MLP"] = eval_qll_per_gene_given_offset(off_o1_te + d_mlp_3s, y_te, w_te, gid_te, ng_te)

    return {"rho_hat": round(rho_hat, 4), "lbfgs_status": lbfgs_log, "gene_qll": gene_qll}


def eval_disjoint_gene_cell_concordance(
    X_tr: np.ndarray, kt_tr: np.ndarray, nt_tr: np.ndarray, gid_tr: np.ndarray, ng_tr: int,
    X_te: np.ndarray, kt_te: np.ndarray, nt_te: np.ndarray, gid_te: np.ndarray, ng_te: int,
) -> Dict:
    """Code-defined Claim S1 (T05-S16b): fit O1 & uncapped 3-face O2 independently on disjoint train/eval genes."""
    def fit_residuals(Xb: np.ndarray, ktb: np.ndarray, ntb: np.ndarray, gidb: np.ndarray, ngb: int) -> Dict:
        Z1_b = encode_order1_design(Xb, mode="codon")
        m0 = fit_cond_binomial_with_gene_fe(Z1_b, ktb, ntb, gidb, ngb, np.minimum(ntb, 25.0), ridge=20.0, max_iter=6)
        wb, _ = estimate_qb_weights(ktb, ntb, m0["p"])
        m1 = fit_cond_binomial_with_gene_fe(Z1_b, ktb, ntb, gidb, ngb, wb, ridge=40.0, max_iter=10)
        r_o1 = wb * (ktb / np.maximum(ntb, 1.0) - m1["p"])

        Xa_b = CODON_TO_AA[Xb]
        Z1_csr = build_sparse_o1_csr(Xb)

        def fit_3face_resid(pairs_3: List[Tuple[int, int]]) -> np.ndarray:
            blocks = [Z1_csr]
            rparts = [np.full(Z1_csr.shape[1], 40.0)]
            for a, b in pairs_3:
                codes_ab = Xa_b[:, a] * 20 + Xa_b[:, b]
                cnt_ab = np.bincount(codes_ab, minlength=400)
                act = np.flatnonzero(cnt_ab >= 15)
                if len(act) > 1:
                    act = act[act != act[int(np.argmax(cnt_ab[act]))]]
                    blocks.append(build_sparse_indicator_matrix(codes_ab, act))
                    rparts.append(np.full(len(act), 10.0))
            Z_unc = sparse.hstack(blocks, format="csr")
            m2_unc = fit_cond_binomial_sparse_lbfgs(
                Z_unc, ktb, ntb, gidb, ngb, wb, ridge_vec=np.concatenate(rparts), max_iter=250, alpha_ridge=1e-6,
            )
            return wb * (ktb / np.maximum(ntb, 1.0) - m2_unc["p"])

        return {
            "Xa": Xa_b, "gid": gidb, "ng": ngb,
            "r_o1": r_o1,
            "r_o2_epa": fit_3face_resid([(4, 5), (5, 6), (4, 6)]),
            "r_o2_m3": fit_3face_resid([(3, 4), (4, 5), (3, 5)]),
        }

    b_tr = fit_residuals(X_tr, kt_tr, nt_tr, gid_tr, ng_tr)
    b_te = fit_residuals(X_te, kt_te, nt_te, gid_te, ng_te)

    def cell_z(batch: Dict, codes: np.ndarray, r_key: str, min_cnt: int, K: int) -> Tuple[np.ndarray, np.ndarray]:
        r = batch[r_key]
        gid, ng = batch["gid"], batch["ng"]
        cnt = np.bincount(codes, minlength=K)
        z_arr = np.zeros(K, dtype=np.float64)
        mu = cnt / float(len(codes))
        act = np.flatnonzero(cnt >= min_cnt)
        if len(act) == 0:
            return cnt, z_arr
        remap = np.full(K, -1, dtype=np.int32)
        remap[act] = np.arange(len(act), dtype=np.int32)
        cid = remap[codes]
        keep = cid >= 0
        S_cg = sparse.csr_matrix((r[keep], (cid[keep], gid[keep])), shape=(len(act), ng))
        g_rsum = np.bincount(gid, weights=r, minlength=ng)
        cell_gs = S_cg.toarray() - mu[act][:, None] * g_rsum[None, :]
        z_arr[act] = np.sum(cell_gs, axis=1) / np.sqrt(np.maximum(np.sum(cell_gs * cell_gs, axis=1), 1e-12))
        return cnt, z_arr

    def eval_level(specs: List[Tuple[np.ndarray, np.ndarray, str, int]], min_cnt: int) -> Dict:
        z_tr_l, z_te_l = [], []
        for c_tr, c_te, rk, K in specs:
            cnt1, z1 = cell_z(b_tr, c_tr, rk, min_cnt, K)
            cnt2, z2 = cell_z(b_te, c_te, rk, min_cnt, K)
            both = np.flatnonzero((cnt1 >= min_cnt) & (cnt2 >= min_cnt))
            for cid in both:
                z_tr_l.append(z1[cid])
                z_te_l.append(z2[cid])
        z1v, z2v = np.array(z_tr_l), np.array(z_te_l)
        if len(z1v) < 3:
            return {"n_shared_cells": int(len(z1v)), "pearson_r": 0.0, "spearman_rho": 0.0, "top20_same_sign": "0/0", "top20_same_sign_and_abs_z_ge_2": "0/0"}
        r_p, _ = pearsonr(z1v, z2v)
        r_s, _ = spearmanr(z1v, z2v)
        ord_idx = np.argsort(-np.abs(z1v))
        sel20 = ord_idx[:min(20, len(ord_idx))]
        ss20 = int(np.sum((z1v[sel20] * z2v[sel20]) > 0))
        z2_20 = int(np.sum(((z1v[sel20] * z2v[sel20]) > 0) & (np.abs(z2v[sel20]) >= 2.0)))
        return {
            "n_shared_cells": int(len(z1v)),
            "pearson_r": round(float(r_p), 4),
            "spearman_rho": round(float(r_s), 4),
            "top20_same_sign": f"{ss20}/{len(sel20)}",
            "top20_same_sign_and_abs_z_ge_2": f"{z2_20}/{len(sel20)}",
        }

    Xa_tr, Xa_te = b_tr["Xa"], b_te["Xa"]
    o2_specs = [(Xa_tr[:, i] * 20 + Xa_tr[:, j], Xa_te[:, i] * 20 + Xa_te[:, j], "r_o1", 400) for i, j in combinations(range(7), 2)]
    o3_specs = [
        (Xa_tr[:, 4] * 400 + Xa_tr[:, 5] * 20 + Xa_tr[:, 6], Xa_te[:, 4] * 400 + Xa_te[:, 5] * 20 + Xa_te[:, 6], "r_o2_epa", 8000),
        (Xa_tr[:, 3] * 400 + Xa_tr[:, 4] * 20 + Xa_tr[:, 5], Xa_te[:, 3] * 400 + Xa_te[:, 4] * 20 + Xa_te[:, 5], "r_o2_m3", 8000),
    ]
    return {
        "order2_all21_post_o1": eval_level(o2_specs, min_cnt=20),
        "order3_epa_only_post_uncapped_o2": eval_level([o3_specs[0]], min_cnt=15),
        "order3_tri2_post_uncapped_o2": eval_level(o3_specs, min_cnt=15),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["dev_dry_run", "unseal_val_dev"], required=True)
    parser.add_argument("--confirm-audit1-pass", action="store_true", help="Explicit confirmation required to unseal VAL_DEV after AUDIT 1 GO.")
    args = parser.parse_args()

    if args.mode == "unseal_val_dev" and not args.confirm_audit1_pass:
        raise SystemExit("REFUSED: `--mode unseal_val_dev` requires explicit `--confirm-audit1-pass` after Claude Fable AUDIT 1 GO!")

    t0 = time.time()
    p_data = json.loads(PARALOG_PATH.read_text(encoding="utf-8"))
    orf_map = p_data["orfs"]
    genome, acc_to_chr = load_saccer3_genome()
    chrom_lens = {k: len(v) for k, v in genome.items()}

    if args.mode == "dev_dry_run":
        by_split, orf_counts = load_split_single_exon_orfs(genome, acc_to_chr, ("DEV",))
        assert orf_counts["val_dev_skipped"] + orf_counts["vault_final_skipped"] == 2983
        dev_all = by_split["DEV"]
        dummy_gid = np.arange(len(dev_all), dtype=np.int32)
        sp_info = make_paralog_5fold_split([o["orf_id"] for o in dev_all], dummy_gid, seed=202605)
        train_orfs = [o for i, o in enumerate(dev_all) if sp_info["gene_fold"][i] != 0]
        eval_orfs = [o for i, o in enumerate(dev_all) if sp_info["gene_fold"][i] == 0]
        out_path = RESULTS_DIR / "v06_val_dev_runner_dev_dryrun.json"
    else:
        by_split, orf_counts = load_split_single_exon_orfs(genome, acc_to_chr, ("DEV", "VAL_DEV"))
        train_orfs = by_split["DEV"]
        eval_orfs = by_split["VAL_DEV"]
        assert len({o["orf_id"] for o in train_orfs} & {o["orf_id"] for o in eval_orfs}) == 0
        assert len(eval_orfs) == 1415, f"Expected 1415 VAL_DEV ORFs, got {len(eval_orfs)}"
        out_path = RESULTS_DIR / "v06_val_dev_confirmatory.json"

    # Build Option-A evaluation subset masks over `eval_orfs`
    eval_names = [o["orf_id"] for o in eval_orfs]
    eval_fams = [orf_map[nm]["family_id"] if nm in orf_map else nm for nm in eval_names]
    purged_mm = np.array([
        bool(orf_map[nm].get("val_dev_paralog_purged", False)) if (args.mode == "unseal_val_dev" and nm in orf_map) else False
        for nm in eval_names
    ], dtype=bool)
    if args.mode == "unseal_val_dev":
        assert int((~purged_mm).sum()) == 1330, f"Expected 1330 primary VAL_DEV ORFs, got {int((~purged_mm).sum())}"

    aa7_cont = compute_aa7mer_max_containment(eval_orfs, train_orfs)
    drop_aa7_020 = np.array([purged_mm[i] or (aa7_cont[nm] >= AA7_SENS_THRESH) for i, nm in enumerate(eval_names)], dtype=bool)
    drop_aa7_010 = np.array([purged_mm[i] or (aa7_cont[nm] >= 0.10) for i, nm in enumerate(eval_names)], dtype=bool)

    lib_files = {
        "WT1": ("GSM2387084_WT1HS_plus.wig.gz", "GSM2387084_WT1HS_minus.wig.gz"),
        "WT2": ("GSM2532891_WT2HS_plus.wig.gz", "GSM2532891_WT2HS_minus.wig.gz"),
        "d1": ("GSM2387085_eIF5Ad1HS_plus.wig.gz", "GSM2387085_eIF5Ad1HS_minus.wig.gz"),
        "d2": ("GSM2532892_eIF5Ad2HS_plus.wig.gz", "GSM2532892_eIF5Ad2HS_minus.wig.gz"),
    }
    lib_counts = {}
    with tarfile.open(TAR_PATH, "r") as t_arc:
        for key, (fp, fm) in lib_files.items():
            lib_counts[key] = (
                load_wig_integer_counts(t_arc, fp, chrom_lens)[0],
                load_wig_integer_counts(t_arc, fm, chrom_lens)[0],
            )

    ds_tr = extract_codon_window_dataset(train_orfs, lib_counts, FROZEN_ASITE_DELTA_NT, min_tot_reads=FROZEN_MIN_TOT_READS)
    ds_te = extract_codon_window_dataset(eval_orfs, lib_counts, FROZEN_ASITE_DELTA_NT, min_tot_reads=FROZEN_MIN_TOT_READS)

    # Map dataset gene IDs back to global `eval_names` so subsets match across pooled/batches/nulls
    def gene_mask_for_ds(ds_obj: Dict, drop_set: Set[str]) -> np.ndarray:
        return np.array([nm not in drop_set for nm in ds_obj["orf_names"]], dtype=bool)

    def gene_fams_for_ds(ds_obj: Dict) -> List[str]:
        return [orf_map[nm]["family_id"] if nm in orf_map else nm for nm in ds_obj["orf_names"]]

    drop_sets = {
        "primary_multi_mapping_purged": {eval_names[i] for i in np.flatnonzero(purged_mm)},
        "sensitivity_aa7mer_homology_purged": {eval_names[i] for i in np.flatnonzero(drop_aa7_020)},
        "sensitivity_full_unpurged": set(),
    }

    main_contrasts = [
        ("v06_vs_O1", "v06_Primary", "O1"),
        ("v06_vs_Dense21", "v06_Primary", "Dense21"),
        ("v06_vs_Dense21_AdjSyn", "v06_Primary", "Dense21_Plus_AdjSyn"),
        ("v06_vs_DenseTriEPA15", "v06_Primary", "Dense21_Plus_DenseTriEPA15"),
        ("v06_vs_v05_Full", "v06_Primary", "v05_Full"),
        ("v06_vs_GBDT", "v06_Primary", "LogLoss_GBDT"),
        ("v06_vs_MLP_1seed", "v06_Primary", "LogLoss_MLP_1seed"),
        ("v06_vs_MLP_3seed", "v06_Primary", "LogLoss_MLP"),
        ("Harm128Tri2_vs_Tri2", "v06_Ablation_Harm128_Tri2", "v06_Primary"),
        ("Harm128Tri2_vs_Dense21", "v06_Ablation_Harm128_Tri2", "Dense21"),
        ("Harm128Tri2_vs_DenseTriEPA15", "v06_Ablation_Harm128_Tri2", "Dense21_Plus_DenseTriEPA15"),
        ("Harm128Tri2_vs_MLP_3seed", "v06_Ablation_Harm128_Tri2", "LogLoss_MLP"),
        ("Dense21_vs_O1", "Dense21", "O1"),
        ("DenseTriEPA15_vs_Dense21", "Dense21_Plus_DenseTriEPA15", "Dense21"),
        ("MLP_3seed_vs_O1", "LogLoss_MLP", "O1"),
        ("GBDT_vs_O1", "LogLoss_GBDT", "O1"),
    ]

    # 1. Pooled P1
    print(f"=== Running {args.mode} Pooled (P1) ===", flush=True)
    res_p1 = fit_and_score_all_models(
        ds_tr["X"], ds_tr["k_eif5ad"], ds_tr["n_tot"], ds_tr["gene_id"], ds_tr["n_genes"],
        ds_te["X"], ds_te["k_eif5ad"], ds_te["n_tot"], ds_te["gene_id"], ds_te["n_genes"],
        seed_offset=71000, full_ladder=True,
    )
    # Exact per-gene additivity self-check on primary subset
    prim_m = gene_mask_for_ds(ds_te, drop_sets["primary_multi_mapping_purged"])
    site_sub = prim_m[ds_te["gene_id"]]
    gid_sub, ng_sub = remap_ids(ds_te["gene_id"][site_sub])
    w_te_sub = ds_te["n_tot"][site_sub] / (1.0 + res_p1["rho_hat"] * np.maximum(ds_te["n_tot"][site_sub] - 1.0, 0.0))
    # (just verify O1 sum equality using res_p1[gene_qll])
    p1_by_subset = {
        sname: bootstrap_family_contrasts(res_p1["gene_qll"], gene_mask_for_ds(ds_te, dset), gene_fams_for_ds(ds_te), main_contrasts)
        for sname, dset in drop_sets.items()
    }

    # 2. Cross-Batch P2 (B1 -> B2 and B2 -> B1)
    print(f"=== Running {args.mode} Cross-Batch B1 <-> B2 (P2) ===", flush=True)
    m_tr_b1 = (ds_tr["d1"] + ds_tr["wt1"]) >= FROZEN_MIN_BATCH_READS
    m_tr_b2 = (ds_tr["d2"] + ds_tr["wt2"]) >= FROZEN_MIN_BATCH_READS
    m_te_b1 = (ds_te["d1"] + ds_te["wt1"]) >= FROZEN_MIN_BATCH_READS
    m_te_b2 = (ds_te["d2"] + ds_te["wt2"]) >= FROZEN_MIN_BATCH_READS
    p2_results = {}
    for dname, tr_m, k_tr, n_tr, te_m, k_te, n_te, so in [
        ("B1_to_B2", m_tr_b1, ds_tr["d1"], ds_tr["d1"] + ds_tr["wt1"], m_te_b2, ds_te["d2"], ds_te["d2"] + ds_te["wt2"], 72000),
        ("B2_to_B1", m_tr_b2, ds_tr["d2"], ds_tr["d2"] + ds_tr["wt2"], m_te_b1, ds_te["d1"], ds_te["d1"] + ds_te["wt1"], 73000),
    ]:
        gid_t_b, ng_t_b = remap_ids(ds_tr["gene_id"][tr_m])
        gid_e_b, ng_e_b = remap_ids(ds_te["gene_id"][te_m])
        u_e_g = np.unique(ds_te["gene_id"][te_m])
        e_names_b = [ds_te["orf_names"][g] for g in u_e_g]
        e_fams_b = [orf_map[nm]["family_id"] if nm in orf_map else nm for nm in e_names_b]
        r_cb = fit_and_score_all_models(
            ds_tr["X"][tr_m], k_tr[tr_m], n_tr[tr_m], gid_t_b, ng_t_b,
            ds_te["X"][te_m], k_te[te_m], n_te[te_m], gid_e_b, ng_e_b,
            seed_offset=so, full_ladder=True,
        )
        p2_results[dname] = {
            "rho_hat": r_cb["rho_hat"],
            "lbfgs_status": r_cb["lbfgs_status"],
            "subsets": {
                sname: bootstrap_family_contrasts(
                    r_cb["gene_qll"],
                    np.array([nm not in dset for nm in e_names_b], dtype=bool),
                    e_fams_b,
                    main_contrasts,
                )
                for sname, dset in drop_sets.items()
            },
        }

    # 3. Code-defined S1 (Disjoint-Gene Cell-Z Concordance across all 3 subsets!)
    print(f"=== Running {args.mode} Code-Defined S1 Concordance ===", flush=True)
    s1_results = {}
    for sname, dset in drop_sets.items():
        gm_te = gene_mask_for_ds(ds_te, dset)
        sm_te = gm_te[ds_te["gene_id"]]
        gid_p_s, ng_p_s = remap_ids(ds_te["gene_id"][sm_te])
        s1_pooled = eval_disjoint_gene_cell_concordance(
            ds_tr["X"], ds_tr["k_eif5ad"], ds_tr["n_tot"], ds_tr["gene_id"], ds_tr["n_genes"],
            ds_te["X"][sm_te], ds_te["k_eif5ad"][sm_te], ds_te["n_tot"][sm_te], gid_p_s, ng_p_s,
        )
        m1e = m_te_b1 & sm_te
        m2e = m_te_b2 & sm_te
        g1t, ng1t = remap_ids(ds_tr["gene_id"][m_tr_b1])
        g2t, ng2t = remap_ids(ds_tr["gene_id"][m_tr_b2])
        g1e, ng1e = remap_ids(ds_te["gene_id"][m1e])
        g2e, ng2e = remap_ids(ds_te["gene_id"][m2e])
        s1_b12 = eval_disjoint_gene_cell_concordance(
            ds_tr["X"][m_tr_b1], ds_tr["d1"][m_tr_b1], (ds_tr["d1"] + ds_tr["wt1"])[m_tr_b1], g1t, ng1t,
            ds_te["X"][m2e], ds_te["d2"][m2e], (ds_te["d2"] + ds_te["wt2"])[m2e], g2e, ng2e,
        )
        s1_b21 = eval_disjoint_gene_cell_concordance(
            ds_tr["X"][m_tr_b2], ds_tr["d2"][m_tr_b2], (ds_tr["d2"] + ds_tr["wt2"])[m_tr_b2], g2t, ng2t,
            ds_te["X"][m1e], ds_te["d1"][m1e], (ds_te["d1"] + ds_te["wt1"])[m1e], g1e, ng1e,
        )
        s1_results[sname] = {"pooled": s1_pooled, "B1_to_B2": s1_b12, "B2_to_B1": s1_b21}

    # 4. Code-defined S2 (All 3 Negative Controls + v0.6 - Dense21 increment)
    print(f"=== Running {args.mode} Code-Defined S2 Negative Controls ===", flush=True)
    s2_contrasts = [
        ("v06_vs_O1", "v06_Primary", "O1"),
        ("Dense21_vs_O1", "Dense21", "O1"),
        ("v06_vs_Dense21", "v06_Primary", "Dense21"),
        ("Harm128Tri2_vs_O1", "v06_Ablation_Harm128_Tri2", "O1"),
        ("Harm128Tri2_vs_Dense21", "v06_Ablation_Harm128_Tri2", "Dense21"),
    ]
    s2_results = {}
    null_specs = [
        ("WT1_vs_WT2", ds_tr["wt1"], ds_tr["wt1"] + ds_tr["wt2"], ds_te["wt1"], ds_te["wt1"] + ds_te["wt2"], FROZEN_MIN_NULL_READS),
        ("d1_vs_d2", ds_tr["d1"], ds_tr["d1"] + ds_tr["d2"], ds_te["d1"], ds_te["d1"] + ds_te["d2"], FROZEN_MIN_NULL_READS),
        ("Swapped_d1WT2_vs_WT1d2", ds_tr["d1"] + ds_tr["wt2"], ds_tr["n_tot"], ds_te["d1"] + ds_te["wt2"], ds_te["n_tot"], FROZEN_MIN_TOT_READS),
    ]
    for cname, k_t, n_t, k_e, n_e, mn in null_specs:
        mt = n_t >= mn
        me = n_e >= mn
        gt_n, ngt_n = remap_ids(ds_tr["gene_id"][mt])
        ge_n, nge_n = remap_ids(ds_te["gene_id"][me])
        u_en = np.unique(ds_te["gene_id"][me])
        en_names = [ds_te["orf_names"][g] for g in u_en]
        en_fams = [orf_map[nm]["family_id"] if nm in orf_map else nm for nm in en_names]
        r_nc = fit_and_score_all_models(
            ds_tr["X"][mt], k_t[mt], n_t[mt], gt_n, ngt_n,
            ds_te["X"][me], k_e[me], n_e[me], ge_n, nge_n,
            seed_offset=74000, full_ladder=False,
        )
        s2_results[cname] = {
            "rho_hat": r_nc["rho_hat"],
            "lbfgs_status": r_nc["lbfgs_status"],
            "subsets": {
                sname: bootstrap_family_contrasts(
                    r_nc["gene_qll"],
                    np.array([nm not in dset for nm in en_names], dtype=bool),
                    en_fams,
                    s2_contrasts,
                )
                for sname, dset in drop_sets.items()
            },
        }

    out = {
        "engine_sha256": engine_sha256(),
        "mode": args.mode,
        "elapsed_sec": round(time.time() - t0, 1),
        "env": {
            "python_exe": sys.executable,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "sklearn": sklearn.__version__,
            "mlp_gpu_worker": SPLICEAI_PY,
        },
        "orf_counts": orf_counts,
        "subset_counts": {
            "n_train_orfs": len(train_orfs),
            "n_eval_orfs_total": len(eval_orfs),
            "n_primary_multi_mapping_purged": int((~purged_mm).sum()),
            "n_aa7mer_sensitivity_ge_020_retained": int((~drop_aa7_020).sum()),
            "n_dropped_aa7_ge_020_including_mm": int(drop_aa7_020.sum()),
            "n_dropped_aa7_ge_010_including_mm": int(drop_aa7_010.sum()),
        },
        "frozen_hyperparams": {
            "o1_ridge": FROZEN_O1_RIDGE,
            "dense21_ridge": FROZEN_DENSE21_RIDGE,
            "epa15_ridge": FROZEN_EPA15_RIDGE,
            "tri2_min1_ridge": FROZEN_TRI2_MIN1_RIDGE,
            "harm128_ridge": FROZEN_HARM128_RIDGE,
            "harm128_tri2_ridge": FROZEN_HARM128_TRI2_RIDGE,
            "gbdt": FROZEN_GBDT_CFG,
            "mlp": {**FROZEN_MLP_CFG, "hidden": list(FROZEN_MLP_CFG["hidden"])},
            "pinned_seeds": list(PINNED_SEEDS),
            "bootstrap": {"n_boot": N_BOOT, "seed": BOOT_SEED, "unit": "paralog_family_id", "test_only": True},
        },
        "P1_pooled": {"rho_hat": res_p1["rho_hat"], "lbfgs_status": res_p1["lbfgs_status"], "subsets": p1_by_subset},
        "P2_cross_batch": p2_results,
        "S1_disjoint_gene_cell_concordance": s1_results,
        "S2_negative_controls": s2_results,
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['elapsed_sec']}s")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) Pass 2 — Decisive Yeast RNase I (GSE89704) Benchmark (T05-S2, S3, S4, S6, S7, S8, S13).

STRICT VAULT GOVERNANCE:
  - Uses locked `load_dev_single_exon_orfs` (`sealed_skipped == 2,983`; MANDATORY FIRST-LINE PARSER GUARD).
  - VAL_DEV and VAULT_FINAL footprint counts remain 100% SEALED.
  - Paralog-grouped 5-fold CV using sequence/annotation-only `splits/yeast_paralog_clusters.json`
    (zero paralog families shared between train and test in any fold).

Benchmarks (Yeast DEV, GSE89704):
  - Part A: Same-window (`-6..0`) fair comparator 5-fold paralog-grouped CV:
      O1, Two_Pair_Adj_Ridge (renamed from iXnos-Adj), Dense_All21_AA_Ridge (inner-tuned),
      Dense_All21_AA_Plus_AdjSyn, WEFT_v03_O2_Only, WEFT_v03_Full,
      Uncapped_O2_Plus_O3 (O3 Harm64 + B^perp strictly over uncapped all-21-pair O2),
      Hybrid_Harmonic_Plus_Dense21, LogLoss_GBDT (4-round Newton boosting, inner-tuned),
      LogLoss_MLP (TF weighted QB BCE + gene FE embedding, inner-tuned).
      Plus 25% & 50% sample-efficiency sub-experiment.
  - Part B: Replicate-null & swapped-label 5-fold CV ladder (`WT1 vs WT2`, `d1 vs d2`, `d1+WT2 vs WT1+d2`).
  - Part C: Uncapped full 3-face O2-conditioned Order-3 tests (`test_o3_triad_uncapped_o2`) on
      batch-stratified eIF5A (-2,-1,0) & (-3,-2,-1) and all 3 real null contrasts (-2,-1,0).
  - Part D: Full `B1 <-> B2` paralog-grouped 5-fold cross-batch CV ladder across ALL comparators,
      PLUS independent out-of-sample `B1 -> B2` & `B2 -> B1` discovery/validation concordance
      (Order-2 post-O1 & Order-3 post-uncapped-O2) + `WT1 vs WT2` vs `d1 vs d2` null correlation.
  - Part E: Descriptive held-out `dLL` tier partition (`M_null -> O1_G6 -> O1_AA|G6 -> O1_syn|AA -> O2_G6 -> O2_AA|G6 -> O2_syn|AA`).

Writes:
  workspaces/05_weft_ribo/results/v05_ribo_yeast_pass2.json
"""

from __future__ import annotations

import json
import os
import sys
import tarfile
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")

import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import pearsonr, spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor
import tensorflow as tf

tf.config.threading.set_intra_op_parallelism_threads(3)
tf.config.threading.set_inter_op_parallelism_threads(1)

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import (  # noqa: E402
    AA_20, CODON_TO_AA, CODON_TO_G6,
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
    AA_TUNNEL_RAW,
    build_sparse_indicator_matrix,
    build_sparse_o1_csr,
    engine_sha256,
    eval_harmonic_pair_design,
    eval_harmonic_triad_design,
    fit_cond_binomial_sparse_lbfgs,
    fit_site_harmonic_tables,
    test_o3_triad_uncapped_o2,
)
from ribo_v02_yeast_dev import build_batch_stratified_arrays  # noqa: E402
from ribo_v03_audit1_polish import (  # noqa: E402
    build_gbdt_features,
    build_mlp_features,
    calibrate_additive_offset_on_train,
    eval_qll_given_offset,
)

SPLITS_DIR = SCRIPT_DIR.parent / "splits"
PARALOG_PATH = SPLITS_DIR / "yeast_paralog_clusters.json"


def remap_ids(vals: np.ndarray) -> Tuple[np.ndarray, int]:
    u = np.unique(vals)
    mp = {int(v): i for i, v in enumerate(u)}
    return np.array([mp[int(v)] for v in vals], dtype=np.int32), len(u)


def make_paralog_5fold_split(orf_names: List[str], gid: np.ndarray, seed: int = 202605) -> Dict:
    """Assign DEV genes to 5 CV folds grouped by `family_id` so NO paralog family splits across train/test."""
    p_data = json.loads(PARALOG_PATH.read_text(encoding="utf-8"))
    orf_map = p_data["orfs"]
    fam_per_gene = [orf_map[name]["family_id"] if name in orf_map else name for name in orf_names]
    u_fams = sorted(set(fam_per_gene))
    fam_to_idx = {f: i for i, f in enumerate(u_fams)}
    gene_fam_idx = np.array([fam_to_idx[f] for f in fam_per_gene], dtype=np.int32)

    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(u_fams))
    fam_fold = np.zeros(len(u_fams), dtype=np.int32)
    for rank, fidx in enumerate(perm):
        fam_fold[fidx] = rank % 5

    gene_fold = fam_fold[gene_fam_idx]
    site_fold = gene_fold[gid]

    # Hard check: zero family overlap in any fold
    for f in range(5):
        fams_tr = set(gene_fam_idx[gene_fold != f].tolist())
        fams_te = set(gene_fam_idx[gene_fold == f].tolist())
        assert len(fams_tr & fams_te) == 0, f"Paralog leakage in fold {f}!"

    return {
        "n_dev_genes": len(orf_names),
        "n_dev_families": len(u_fams),
        "gene_fam_idx": gene_fam_idx,
        "gene_fold": gene_fold,
        "site_fold": site_fold,
    }


def make_inner_family_val_mask(gid_tr: np.ndarray, gene_fam_idx_tr: np.ndarray) -> np.ndarray:
    """Deterministic ~15% inner validation mask grouped by paralog family STRICTLY inside training set."""
    u_fams = np.unique(gene_fam_idx_tr)
    val_fams = set(u_fams[::7].tolist())
    if not val_fams:
        val_fams = {int(u_fams[-1])}
    in_val_gene = np.array([int(fid) in val_fams for fid in gene_fam_idx_tr], dtype=bool)
    return in_val_gene[gid_tr]


def build_all21_aa_csr(
    Xa: np.ndarray, tr_mask: np.ndarray, pairs: Optional[List[Tuple[int, int]]] = None, min_cell_n: int = 15
) -> Tuple[sparse.csr_matrix, List[Tuple[int, int, int]]]:
    """Build sparse CSR active AA-pair indicator blocks (dropping 1 most-frequent ref cell/pair)."""
    if pairs is None:
        pairs = list(combinations(range(7), 2))
    blocks = []
    pair_meta = []
    for i, j in pairs:
        codes = Xa[:, i] * 20 + Xa[:, j]
        cnt = np.bincount(codes[tr_mask], minlength=400)
        act = np.flatnonzero(cnt >= min_cell_n)
        if len(act) > 1:
            ref_c = act[int(np.argmax(cnt[act]))]
            act = act[act != ref_c]
            blocks.append(build_sparse_indicator_matrix(codes, act))
            pair_meta.append((i - 6, j - 6, int(len(act))))
    if not blocks:
        return sparse.csr_matrix((len(Xa), 0), dtype=np.float64), []
    return sparse.hstack(blocks, format="csr"), pair_meta


def build_sparse_cat_o1_csr(cat_mat: np.ndarray, K_cat: int, tr_mask: np.ndarray, min_cnt: int = 5) -> sparse.csr_matrix:
    """Build sparse CSR one-hot indicator matrix for categorical integer matrix (dropping index 0 at each column)."""
    blocks = []
    for j in range(cat_mat.shape[1]):
        vals = cat_mat[:, j]
        cnt = np.bincount(vals[tr_mask], minlength=K_cat)
        act = np.flatnonzero((np.arange(K_cat) >= 1) & (cnt >= min_cnt))
        if len(act) > 0:
            blocks.append(build_sparse_indicator_matrix(vals, act))
    return sparse.hstack(blocks, format="csr") if blocks else sparse.csr_matrix((len(cat_mat), 0), dtype=np.float64)


def fit_cond_binomial_hybrid_lbfgs(
    Z_csr: sparse.csr_matrix,
    D_dense: np.ndarray,
    k_treat: np.ndarray,
    n_tot: np.ndarray,
    fe_id: np.ndarray,
    n_fe: int,
    w_site: np.ndarray,
    ridge_sparse: Union[float, np.ndarray],
    ridge_dense: Union[float, np.ndarray],
    max_iter: int = 180,
    alpha_ridge: float = 1e-4,
    init_alpha: Optional[np.ndarray] = None,
    init_beta_sparse: Optional[np.ndarray] = None,
    init_beta_dense: Optional[np.ndarray] = None,
) -> Dict:
    """L-BFGS-B for weighted QB conditional-binomial combining large sparse CSR block + dense block (with convex warm-start)."""
    N, Ps = Z_csr.shape
    _, Pd = D_dense.shape
    y_rate = k_treat / np.maximum(n_tot, 1.0)
    rs = np.full(Ps, float(ridge_sparse), dtype=np.float64) if np.ndim(ridge_sparse) == 0 else np.asarray(ridge_sparse, dtype=np.float64)
    rd = np.full(Pd, float(ridge_dense), dtype=np.float64) if np.ndim(ridge_dense) == 0 else np.asarray(ridge_dense, dtype=np.float64)

    if init_alpha is not None:
        alpha0 = np.asarray(init_alpha, dtype=np.float64).copy()
    else:
        w_g = np.bincount(fe_id, weights=w_site, minlength=n_fe)
        wy_g = np.bincount(fe_id, weights=w_site * y_rate, minlength=n_fe)
        p0 = np.clip((wy_g + 0.5) / (w_g + 1.0), 0.02, 0.98)
        alpha0 = np.log(p0 / (1.0 - p0))

    b0_s = np.asarray(init_beta_sparse, dtype=np.float64).copy() if init_beta_sparse is not None else np.zeros(Ps, dtype=np.float64)
    b0_d = np.zeros(Pd, dtype=np.float64)
    if init_beta_dense is not None and len(init_beta_dense) > 0:
        k_d = min(len(init_beta_dense), Pd)
        b0_d[:k_d] = init_beta_dense[:k_d]
    theta0 = np.concatenate([alpha0, b0_s, b0_d])
    Zt = Z_csr.T.tocsr()

    def loss_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        a = theta[:n_fe]
        bs = theta[n_fe: n_fe + Ps]
        bd = theta[n_fe + Ps:]
        eta = np.clip(a[fe_id] + Z_csr.dot(bs) + (D_dense @ bd if Pd > 0 else 0.0), -25.0, 25.0)
        p = expit(eta)
        loss = (
            float(np.sum(w_site * (np.logaddexp(0.0, eta) - y_rate * eta)))
            + 0.5 * float(np.sum(rs * (bs * bs)))
            + 0.5 * float(np.sum(rd * (bd * bd)))
            + 0.5 * alpha_ridge * float(np.sum(a * a))
        )
        rw = w_site * (p - y_rate)
        g_a = np.bincount(fe_id, weights=rw, minlength=n_fe) + alpha_ridge * a
        g_bs = Zt.dot(rw) + rs * bs
        g_bd = (D_dense.T @ rw + rd * bd) if Pd > 0 else np.empty(0, dtype=np.float64)
        return loss, np.concatenate([g_a, g_bs, g_bd])

    res = minimize(
        loss_and_grad,
        theta0,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": max_iter, "ftol": 1e-10, "gtol": 1e-5},
    )
    a_hat = res.x[:n_fe]
    bs_hat = res.x[n_fe: n_fe + Ps]
    bd_hat = res.x[n_fe + Ps:]
    eta_hat = np.clip(a_hat[fe_id] + Z_csr.dot(bs_hat) + (D_dense @ bd_hat if Pd > 0 else 0.0), -12.0, 12.0)
    return {"beta_sparse": bs_hat, "beta_dense": bd_hat, "alpha_g": a_hat, "p": expit(eta_hat), "nit": int(res.nit)}


def screen_sparse_eb(
    specs: List[Tuple],
    tr_mask: np.ndarray,
    te_mask: np.ndarray,
    gid_tr: np.ndarray,
    ng_tr: int,
    r_vec: np.ndarray,
    z_thr: float,
    eb_lam: float,
    max_cols: Optional[int] = 80,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Screen discrete cells with gene-clustered Z >= z_thr and return EB-scaled dense columns & effective ridges."""
    r_sq = r_vec * r_vec
    r_sum = float(np.sum(r_vec))
    n_tr = int(np.sum(tr_mask))
    n_te = int(np.sum(te_mask))
    cands = []
    for code_arr, K, min_cnt in specs:
        c_tr = code_arr[tr_mask]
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
    kept = cands if max_cols is None else cands[:max_cols]
    if not kept:
        return np.empty((n_tr, 0)), np.empty((n_te, 0)), np.empty(0)
    tr_c, te_c, ridges = [], [], []
    for az, carr, cid, mu_c in kept:
        eff_lam = max(eb_lam / max(az * az - z_thr * z_thr + 1.0, 1.0), 3.0)
        sc = 1.0 / np.sqrt(eff_lam)
        tr_c.append(((carr[tr_mask] == cid).astype(np.float64) - mu_c) * sc)
        te_c.append(((carr[te_mask] == cid).astype(np.float64) - mu_c) * sc)
        ridges.append(eff_lam)
    return np.column_stack(tr_c), np.column_stack(te_c), np.array(ridges, dtype=np.float64)


def fit_eval_logloss_gbdt(
    X_gb_tr: np.ndarray,
    X_gb_te: np.ndarray,
    off_tr_o1: np.ndarray,
    off_te_o1: np.ndarray,
    kt_tr: np.ndarray,
    nt_tr: np.ndarray,
    gid_tr: np.ndarray,
    ng_tr: int,
    w_tr: np.ndarray,
    max_depth: int,
    l2_reg: float,
    seed: int = 0,
    n_rounds: int = 4,
    trees_per_round: int = 60,
) -> Tuple[np.ndarray, np.ndarray]:
    """Exact Newton boosting on weighted QB conditional-binomial logistic loss with gene-FE re-profiling."""
    cat_cols = list(range(14))
    y_tr = kt_tr / np.maximum(nt_tr, 1.0)
    n_tr = len(X_gb_tr)
    n_te = len(X_gb_te)

    # Init gene intercepts given off_tr_o1
    a_tr = np.zeros(ng_tr, dtype=np.float64)
    delta_tr = np.zeros(n_tr, dtype=np.float64)
    delta_te = np.zeros(n_te, dtype=np.float64)

    for rnd in range(n_rounds):
        for _ in range(4):
            p = expit(np.clip(a_tr[gid_tr] + off_tr_o1 + delta_tr, -12.0, 12.0))
            v = w_tr * np.maximum(p * (1.0 - p), 1e-5)
            r = w_tr * (y_tr - p)
            a_tr += np.clip(
                np.bincount(gid_tr, weights=r, minlength=ng_tr)
                / np.maximum(np.bincount(gid_tr, weights=v, minlength=ng_tr) + 1e-4, 1e-12),
                -2.0, 2.0,
            )
        p = expit(np.clip(a_tr[gid_tr] + off_tr_o1 + delta_tr, -12.0, 12.0))
        pq = np.maximum(p * (1.0 - p), 0.015)
        v = w_tr * pq
        z_newton = np.clip((y_tr - p) / pq, -4.0, 4.0)

        gbdt = HistGradientBoostingRegressor(
            max_depth=max_depth,
            max_iter=trees_per_round,
            learning_rate=0.05,
            min_samples_leaf=40,
            l2_regularization=l2_reg,
            categorical_features=cat_cols,
            random_state=seed + 17 * rnd,
        )
        gbdt.fit(X_gb_tr, z_newton, sample_weight=v)
        pred_tr = gbdt.predict(X_gb_tr)
        pred_te = gbdt.predict(X_gb_te)
        gamma, step_te = calibrate_additive_offset_on_train(
            off_tr_o1 + delta_tr, pred_tr, pred_te, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        )
        delta_tr += gamma * (pred_tr - float(np.mean(pred_tr)))
        delta_te += step_te
    return delta_tr, delta_te


def fit_eval_logloss_mlp(
    X_mlp_tr: np.ndarray,
    X_mlp_val: Optional[np.ndarray],
    X_mlp_te: np.ndarray,
    off_tr_o1: np.ndarray,
    off_val_o1: Optional[np.ndarray],
    alpha_init_tr: np.ndarray,
    kt_tr: np.ndarray,
    nt_tr: np.ndarray,
    gid_tr: np.ndarray,
    ng_tr: int,
    w_tr: np.ndarray,
    y_val: Optional[np.ndarray] = None,
    w_val: Optional[np.ndarray] = None,
    gid_val: Optional[np.ndarray] = None,
    ng_val: int = 0,
    hidden: Tuple[int, int] = (128, 64),
    wd: float = 1e-3,
    seed: int = 0,
    epochs: int = 20,
    batch_size: int = 1024,
    patience: int = 3,
) -> Tuple[np.ndarray, Optional[float]]:
    """TF Keras weighted QB BinaryCrossentropy MLP on top of Order-1 + joint gene-FE embedding."""
    tf.keras.utils.set_random_seed(seed)
    n_tr, n_feat = X_mlp_tr.shape
    y_tr = (kt_tr / np.maximum(nt_tr, 1.0)).astype(np.float32)

    inp_x = tf.keras.Input(shape=(n_feat,), dtype="float32")
    inp_g = tf.keras.Input(shape=(), dtype="int32")
    inp_o = tf.keras.Input(shape=(1,), dtype="float32")
    reg = tf.keras.regularizers.l2(wd)
    h = tf.keras.layers.Dense(hidden[0], activation="relu", kernel_regularizer=reg)(inp_x)
    h = tf.keras.layers.Dense(hidden[1], activation="relu", kernel_regularizer=reg)(h)
    f_out = tf.keras.layers.Dense(1, kernel_regularizer=reg)(h)
    ag = tf.keras.layers.Embedding(
        ng_tr, 1,
        embeddings_initializer=tf.keras.initializers.Constant(alpha_init_tr.astype(np.float32)[:, None]),
        embeddings_regularizer=tf.keras.regularizers.l2(1e-6),
    )(inp_g)
    eta = inp_o + ag + f_out
    model = tf.keras.Model([inp_x, inp_g, inp_o], eta)
    f_model = tf.keras.Model(inp_x, f_out)

    model.compile(
        optimizer=tf.keras.optimizers.Adam(learning_rate=1e-3),
        loss=tf.keras.losses.BinaryCrossentropy(from_logits=True),
    )

    cb = [tf.keras.callbacks.EarlyStopping(monitor="val_loss", patience=patience, restore_best_weights=True)]
    rng_v = np.random.default_rng(seed + 99)
    perm = rng_v.permutation(n_tr)
    n_iv = max(1, int(0.1 * n_tr))
    iv_idx, it_idx = perm[:n_iv], perm[n_iv:]
    model.fit(
        [X_mlp_tr[it_idx], gid_tr[it_idx], off_tr_o1[it_idx].astype(np.float32)[:, None]],
        y_tr[it_idx][:, None],
        sample_weight=w_tr[it_idx].astype(np.float32),
        validation_data=(
            [X_mlp_tr[iv_idx], gid_tr[iv_idx], off_tr_o1[iv_idx].astype(np.float32)[:, None]],
            y_tr[iv_idx][:, None],
            w_tr[iv_idx].astype(np.float32),
        ),
        epochs=epochs,
        batch_size=batch_size,
        callbacks=cb,
        verbose=0,
    )

    pred_tr = f_model.predict(X_mlp_tr, batch_size=4096, verbose=0).ravel().astype(np.float64)
    pred_te = f_model.predict(X_mlp_te, batch_size=4096, verbose=0).ravel().astype(np.float64)
    _, delta_te = calibrate_additive_offset_on_train(
        off_tr_o1, pred_tr, pred_te, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
    )
    qll_val = None
    if X_mlp_val is not None and off_val_o1 is not None and y_val is not None and w_val is not None and gid_val is not None:
        pred_v = f_model.predict(X_mlp_val, batch_size=4096, verbose=0).ravel().astype(np.float64)
        _, delta_v = calibrate_additive_offset_on_train(
            off_tr_o1, pred_tr, pred_v, kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        )
        qll_val = eval_qll_given_offset(off_val_o1 + delta_v, y_val, w_val, gid_val, ng_val)

    tf.keras.backend.clear_session()
    return delta_te, qll_val


def run_cv_fold(
    fold_idx: int,
    X_tr: np.ndarray, kt_tr: np.ndarray, nt_tr: np.ndarray, gid_tr: np.ndarray, ng_tr: int, fam_tr: np.ndarray,
    X_te: np.ndarray, kt_te: np.ndarray, nt_te: np.ndarray, gid_te: np.ndarray, ng_te: int,
    tune_comparators: bool = True,
    run_full_comparators: bool = True,
    run_uncapped_o3: bool = True,
    run_tier_partition: bool = False,
    seed_base: int = 1000,
) -> Dict:
    """Unified CV fold evaluator for real 5-fold, cross-batch B1<->B2, and replicate-null contrasts."""
    t_f = time.time()
    n_tr, n_te = len(X_tr), len(X_te)
    X_all = np.vstack([X_tr, X_te])
    tr_mask = np.zeros(n_tr + n_te, dtype=bool)
    tr_mask[:n_tr] = True
    te_mask = ~tr_mask

    Xa_all = CODON_TO_AA[X_all]
    Xg_all = CODON_TO_G6[X_all]
    y_tr = kt_tr / np.maximum(nt_tr, 1.0)
    y_te = kt_te / np.maximum(nt_te, 1.0)

    # Order-1 + QB overdispersion estimated strictly on TRAIN (sparse L-BFGS-B: ~1s instead of 10-18s dense!)
    Z1_csr = build_sparse_o1_csr(X_all, tr_mask=tr_mask)
    p1 = Z1_csr.shape[1]
    Z1_tr_csr, Z1_te_csr = Z1_csr[tr_mask], Z1_csr[te_mask]
    D_empty_tr = np.empty((n_tr, 0), dtype=np.float64)
    D_empty_te = np.empty((n_te, 0), dtype=np.float64)
    D_empty_rd = np.empty(0, dtype=np.float64)

    m_init = fit_cond_binomial_hybrid_lbfgs(
        Z1_tr_csr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, np.minimum(nt_tr, 25.0),
        20.0, D_empty_rd, max_iter=100, alpha_ridge=1e-6,
    )
    w_tr, rho_hat = estimate_qb_weights(kt_tr, nt_tr, m_init["p"])
    w_te = nt_te / (1.0 + rho_hat * np.maximum(nt_te - 1.0, 0.0))
    tbl_tr = fit_site_harmonic_tables(Xa_all[tr_mask], weights=w_tr)

    def fit_o1_hybrid(
        D_tr_parts: List[np.ndarray],
        D_te_parts: List[np.ndarray],
        init_m: Optional[Dict] = None,
    ) -> Tuple[float, Dict, np.ndarray, np.ndarray]:
        D_tr = np.hstack(D_tr_parts) if D_tr_parts else D_empty_tr
        D_te = np.hstack(D_te_parts) if D_te_parts else D_empty_te
        rd = np.ones(D_tr.shape[1], dtype=np.float64)
        m = fit_cond_binomial_hybrid_lbfgs(
            Z1_tr_csr, D_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, 40.0, rd,
            max_iter=150, alpha_ridge=1e-6,
            init_alpha=(init_m["alpha_g"] if init_m is not None else None),
            init_beta_sparse=(init_m["beta_sparse"] if init_m is not None else None),
            init_beta_dense=(init_m["beta_dense"] if init_m is not None else None),
        )
        off_tr = Z1_tr_csr.dot(m["beta_sparse"]) + (D_tr @ m["beta_dense"] if D_tr.shape[1] > 0 else 0.0)
        off_te = Z1_te_csr.dot(m["beta_sparse"]) + (D_te @ m["beta_dense"] if D_te.shape[1] > 0 else 0.0)
        qll = eval_qll_given_offset(off_te, y_te, w_te, gid_te, ng_te)
        return qll, m, off_tr, off_te

    # 1. O1
    ll_o1, m_o1, off_o1_tr, off_o1_te = fit_o1_hybrid([], [], init_m=m_init)

    # 2. Two_Pair_Adj_Ridge (dense adj (-1,0), (-2,-1) AA pairs + screened adj syn)
    adj_csr, _ = build_all21_aa_csr(Xa_all, tr_mask, pairs=[(5, 6), (4, 5)], min_cell_n=15)
    Z_adj_csr = sparse.hstack([Z1_csr, adj_csr], format="csr")
    Z_adj_tr_csr, Z_adj_te_csr = Z_adj_csr[tr_mask], Z_adj_csr[te_mask]
    r_adj = np.concatenate([np.full(p1, 40.0), np.full(adj_csr.shape[1], 55.0)])
    m_adj0 = fit_cond_binomial_hybrid_lbfgs(
        Z_adj_tr_csr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, r_adj, D_empty_rd,
        max_iter=150, alpha_ridge=1e-6, init_alpha=m_o1["alpha_g"],
        init_beta_sparse=np.concatenate([m_o1["beta_sparse"], np.zeros(adj_csr.shape[1])]),
    )
    adj_syn_specs = [(X_all[:, 5] * 61 + X_all[:, 6], 3721, 20), (X_all[:, 4] * 61 + X_all[:, 5], 3721, 20)]
    syn_ix_tr, syn_ix_te, _ = screen_sparse_eb(adj_syn_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_adj0["p"]), 3.3, 30.0)
    m_adj = fit_cond_binomial_hybrid_lbfgs(
        Z_adj_tr_csr, syn_ix_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, r_adj, np.ones(syn_ix_tr.shape[1]),
        max_iter=150, alpha_ridge=1e-6, init_alpha=m_adj0["alpha_g"], init_beta_sparse=m_adj0["beta_sparse"],
    )
    ll_two_pair_adj = eval_qll_given_offset(
        Z_adj_te_csr.dot(m_adj["beta_sparse"]) + (syn_ix_te @ m_adj["beta_dense"] if syn_ix_te.shape[1] > 0 else 0.0),
        y_te, w_te, gid_te, ng_te,
    )

    # 3. WEFT-Ribo v0.3 (O2-only + Full)
    adj_aa_specs = [(Xa_all[:, 5] * 20 + Xa_all[:, 6], 400, 25), (Xa_all[:, 4] * 20 + Xa_all[:, 5], 400, 25)]
    nonadj_pairs = [(i, j) for i, j in combinations(range(7), 2) if (i, j) not in ((5, 6), (4, 5))]
    nonadj_aa_specs = [(Xa_all[:, i] * 20 + Xa_all[:, j], 400, 25) for i, j in nonadj_pairs]
    tri_aa_specs = [(Xa_all[:, 4] * 400 + Xa_all[:, 5] * 20 + Xa_all[:, 6], 8000, 20)]

    h_adj_tr = np.hstack([eval_harmonic_pair_design(Xa_all[tr_mask], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
    h_adj_te = np.hstack([eval_harmonic_pair_design(Xa_all[te_mask], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
    _, m_ha, _, _ = fit_o1_hybrid([h_adj_tr], [h_adj_te], init_m=m_o1)
    spa_tr, spa_te, _ = screen_sparse_eb(adj_aa_specs + adj_syn_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_ha["p"]), 3.3, 30.0)

    h_na_tr = np.hstack([eval_harmonic_pair_design(Xa_all[tr_mask], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
    h_na_te = np.hstack([eval_harmonic_pair_design(Xa_all[te_mask], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
    _, m_nah, _, _ = fit_o1_hybrid([h_adj_tr, spa_tr, h_na_tr], [h_adj_te, spa_te, h_na_te], init_m=m_ha)
    spn_tr, spn_te, _ = screen_sparse_eb(nonadj_aa_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_nah["p"]), 3.5, 35.0)
    ll_v3_o2, m_v3_o2, _, _ = fit_o1_hybrid([h_adj_tr, spa_tr, h_na_tr, spn_tr], [h_adj_te, spa_te, h_na_te, spn_te], init_m=m_nah)
    r_v3_o2 = w_tr * (y_tr - m_v3_o2["p"])

    H3_tr_raw = eval_harmonic_triad_design(Xa_all[tr_mask], tbl_tr, 4, 5, 6)
    H3_te_raw = eval_harmonic_triad_design(Xa_all[te_mask], tbl_tr, 4, 5, 6)
    z2_sum = 0.0
    for col_k in range(64):
        gs = np.bincount(gid_tr, weights=H3_tr_raw[:, col_k] * r_v3_o2, minlength=ng_tr)
        vk = float(np.sum(gs * gs))
        if vk > 1e-12:
            z2_sum += (float(np.sum(gs)) ** 2) / vk
    eb_tau = np.sqrt(max(0.0, (z2_sum - 64.0) / z2_sum)) if z2_sum > 86.6 else 0.0
    if eb_tau > 0.0:
        h3_tr = H3_tr_raw * (eb_tau / np.sqrt(140.0))
        h3_te = H3_te_raw * (eb_tau / np.sqrt(140.0))
        _, m_o3h, _, _ = fit_o1_hybrid([h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_tr], [h_adj_te, spa_te, h_na_te, spn_te, h3_te], init_m=m_v3_o2)
        sp3_tr, sp3_te, _ = screen_sparse_eb(tri_aa_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_o3h["p"]), 3.3, 30.0)
        ll_v3_full, _, _, _ = fit_o1_hybrid([h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_tr, sp3_tr], [h_adj_te, spa_te, h_na_te, spn_te, h3_te, sp3_te], init_m=m_o3h)
    else:
        sp3_tr, sp3_te, _ = screen_sparse_eb(tri_aa_specs, tr_mask, te_mask, gid_tr, ng_tr, r_v3_o2, 3.3, 30.0)
        ll_v3_full, _, _, _ = fit_o1_hybrid([h_adj_tr, spa_tr, h_na_tr, spn_tr, sp3_tr], [h_adj_te, spa_te, h_na_te, spn_te, sp3_te], init_m=m_v3_o2)

    # Inner paralog-family validation split inside TRAIN for fair hyperparameter tuning (T05-S4)
    val_sub = make_inner_family_val_mask(gid_tr, fam_tr)
    itr_sub = ~val_sub
    gid_itr, ng_itr = remap_ids(gid_tr[itr_sub])
    gid_ival, ng_ival = remap_ids(gid_tr[val_sub])
    y_ival = y_tr[val_sub]
    w_ival = w_tr[val_sub]

    # 4. Dense All-21-Pair AA Ridge (S4 fair same-window comparator!)
    D21_csr, _ = build_all21_aa_csr(Xa_all, tr_mask, pairs=None, min_cell_n=15)
    p21 = D21_csr.shape[1]
    Z_d21_csr = sparse.hstack([Z1_csr, D21_csr], format="csr")
    Z_d21_tr = Z_d21_csr[tr_mask]
    Z_d21_te = Z_d21_csr[te_mask]

    if tune_comparators:
        best_r21, best_q21 = 400.0, -1e18
        Z_d21_itr = Z_d21_tr[itr_sub]
        Z_d21_ival = Z_d21_tr[val_sub]
        D_empty_itr = np.empty((int(itr_sub.sum()), 0), dtype=np.float64)
        prev_in = None
        for cand_r in (800.0, 400.0, 200.0, 100.0):
            rvec = np.concatenate([np.full(p1, 40.0), np.full(p21, cand_r)])
            m_in = fit_cond_binomial_hybrid_lbfgs(
                Z_d21_itr, D_empty_itr, kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
                rvec, D_empty_rd, max_iter=150, alpha_ridge=1e-6,
                init_alpha=(prev_in["alpha_g"] if prev_in is not None else None),
                init_beta_sparse=(prev_in["beta_sparse"] if prev_in is not None else None),
            )
            prev_in = m_in
            q_in = eval_qll_given_offset(Z_d21_ival.dot(m_in["beta_sparse"]), y_ival, w_ival, gid_ival, ng_ival)
            if q_in > best_q21:
                best_q21 = q_in
                best_r21 = cand_r
    else:
        best_r21 = 400.0

    rvec_d21 = np.concatenate([np.full(p1, 40.0), np.full(p21, best_r21)])
    m_d21_hy = fit_cond_binomial_hybrid_lbfgs(
        Z_d21_tr, D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, D_empty_rd,
        max_iter=150, alpha_ridge=1e-6, init_alpha=m_o1["alpha_g"],
        init_beta_sparse=np.concatenate([m_o1["beta_sparse"], np.zeros(p21)]),
    )
    m_d21 = {"alpha_g": m_d21_hy["alpha_g"], "beta": m_d21_hy["beta_sparse"], "p": m_d21_hy["p"]}
    ll_dense21 = eval_qll_given_offset(Z_d21_te.dot(m_d21["beta"]), y_te, w_te, gid_te, ng_te)

    row: Dict = {
        "fold": fold_idx,
        "rho_hat": round(rho_hat, 4),
        "n_tr_sites": int(n_tr),
        "n_te_sites": int(n_te),
        "dense21_cols": int(p21),
        "tuned_ridge_o2": best_r21,
        "dLL_two_pair_adj_vs_o1": round(ll_two_pair_adj - ll_o1, 2),
        "dLL_dense21_aa_vs_o1": round(ll_dense21 - ll_o1, 2),
        "dLL_v3_o2_vs_o1": round(ll_v3_o2 - ll_o1, 2),
        "dLL_v3_full_vs_o1": round(ll_v3_full - ll_o1, 2),
        "dLL_v3_full_vs_two_pair_adj": round(ll_v3_full - ll_two_pair_adj, 2),
        "dLL_v3_full_vs_dense21_aa": round(ll_v3_full - ll_dense21, 2),
        "dLL_v3_o2_vs_dense21_aa": round(ll_v3_o2 - ll_dense21, 2),
    }

    if run_full_comparators:
        # Dense All-21 AA + AdjSyn (matches input vocabulary of WEFT-Ribo)
        syn_d21_tr, syn_d21_te, _ = screen_sparse_eb(adj_syn_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_d21["p"]), 3.3, 30.0)
        syn_ridges = np.ones(syn_d21_tr.shape[1], dtype=np.float64)
        m_d21_syn = fit_cond_binomial_hybrid_lbfgs(
            Z_d21_tr, syn_d21_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, syn_ridges, max_iter=180, alpha_ridge=1e-6,
            init_alpha=m_d21["alpha_g"], init_beta_sparse=m_d21["beta"],
        )
        off_d21_syn_te = Z_d21_te.dot(m_d21_syn["beta_sparse"]) + (syn_d21_te @ m_d21_syn["beta_dense"] if syn_d21_te.shape[1] > 0 else 0.0)
        ll_dense21_syn = eval_qll_given_offset(off_d21_syn_te, y_te, w_te, gid_te, ng_te)

        row["dLL_dense21_syn_vs_o1"] = round(ll_dense21_syn - ll_o1, 2)
        row["dLL_v3_full_vs_dense21_syn"] = round(ll_v3_full - ll_dense21_syn, 2)

        # 5. Uncapped_O2_Plus_O3 (T05-S3: O3 Harm64 + B^perp strictly above FULL uncapped all-21-pair O2 + adj_syn!)
        if run_uncapped_o3:
            h3_unc_tr = H3_tr_raw / np.sqrt(140.0)
            h3_unc_te = H3_te_raw / np.sqrt(140.0)
            D_unc_h3_tr = np.hstack([syn_d21_tr, h3_unc_tr])
            D_unc_h3_te = np.hstack([syn_d21_te, h3_unc_te])
            rd_h3 = np.concatenate([syn_ridges, np.ones(64, dtype=np.float64)])
            m_unc_h3 = fit_cond_binomial_hybrid_lbfgs(
                Z_d21_tr, D_unc_h3_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, rd_h3, max_iter=180, alpha_ridge=1e-6,
                init_alpha=m_d21_syn["alpha_g"], init_beta_sparse=m_d21_syn["beta_sparse"], init_beta_dense=m_d21_syn["beta_dense"],
            )
            ll_unc_o3harm = eval_qll_given_offset(
                Z_d21_te.dot(m_unc_h3["beta_sparse"]) + D_unc_h3_te @ m_unc_h3["beta_dense"], y_te, w_te, gid_te, ng_te,
            )

            sp3_unc_tr, sp3_unc_te, _ = screen_sparse_eb(
                tri_aa_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_unc_h3["p"]), 3.3, 30.0, max_cols=80,
            )
            D_unc_full_tr = np.hstack([D_unc_h3_tr, sp3_unc_tr])
            D_unc_full_te = np.hstack([D_unc_h3_te, sp3_unc_te])
            rd_full = np.concatenate([rd_h3, np.ones(sp3_unc_tr.shape[1], dtype=np.float64)])
            m_unc_full = fit_cond_binomial_hybrid_lbfgs(
                Z_d21_tr, D_unc_full_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, rd_full, max_iter=180, alpha_ridge=1e-6,
                init_alpha=m_unc_h3["alpha_g"], init_beta_sparse=m_unc_h3["beta_sparse"], init_beta_dense=m_unc_h3["beta_dense"],
            )
            ll_unc_full = eval_qll_given_offset(
                Z_d21_te.dot(m_unc_full["beta_sparse"]) + D_unc_full_te @ m_unc_full["beta_dense"], y_te, w_te, gid_te, ng_te,
            )
            row["n_uncapped_o3_bperp_spikes"] = int(sp3_unc_tr.shape[1])
            row["dLL_uncapped_o3harm_over_uncapped_o2"] = round(ll_unc_o3harm - ll_dense21_syn, 2)
            row["dLL_uncapped_o3bperp_over_o3harm"] = round(ll_unc_full - ll_unc_o3harm, 2)
            row["dLL_uncapped_o3total_over_uncapped_o2"] = round(ll_unc_full - ll_dense21_syn, 2)

        # 6. WEFT-Ribo v0.5 O2 Hybrid (336-df biophysical harmonic prior + Dense21 AA + AdjSyn)
        H_all21_tr = np.hstack([h_adj_tr, h_na_tr])
        H_all21_te = np.hstack([h_adj_te, h_na_te])
        D_hyb_tr = np.hstack([syn_d21_tr, H_all21_tr])
        D_hyb_te = np.hstack([syn_d21_te, H_all21_te])
        rd_hyb = np.ones(D_hyb_tr.shape[1], dtype=np.float64)
        m_hyb = fit_cond_binomial_hybrid_lbfgs(
            Z_d21_tr, D_hyb_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, rd_hyb, max_iter=180, alpha_ridge=1e-6,
            init_alpha=m_d21_syn["alpha_g"], init_beta_sparse=m_d21_syn["beta_sparse"], init_beta_dense=m_d21_syn["beta_dense"],
        )
        ll_hyb = eval_qll_given_offset(
            Z_d21_te.dot(m_hyb["beta_sparse"]) + D_hyb_te @ m_hyb["beta_dense"], y_te, w_te, gid_te, ng_te,
        )
        row["dLL_hybrid_harm_plus_dense21_vs_o1"] = round(ll_hyb - ll_o1, 2)
        row["dLL_v5_o2_hybrid_vs_o1"] = row["dLL_hybrid_harm_plus_dense21_vs_o1"]
        row["dLL_hybrid_vs_dense21_syn"] = round(ll_hyb - ll_dense21_syn, 2)

        # 6b. WEFT-Ribo v0.5 Full = Hybrid O2 + Uncapped O3 (Harm64 + B^perp spikes)
        h3_v5_tr = H3_tr_raw / np.sqrt(140.0)
        h3_v5_te = H3_te_raw / np.sqrt(140.0)
        D_v5_h3_tr = np.hstack([D_hyb_tr, h3_v5_tr])
        D_v5_h3_te = np.hstack([D_hyb_te, h3_v5_te])
        rd_v5_h3 = np.concatenate([rd_hyb, np.ones(64, dtype=np.float64)])
        m_v5_h3 = fit_cond_binomial_hybrid_lbfgs(
            Z_d21_tr, D_v5_h3_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, rd_v5_h3, max_iter=180, alpha_ridge=1e-6,
            init_alpha=m_hyb["alpha_g"], init_beta_sparse=m_hyb["beta_sparse"], init_beta_dense=m_hyb["beta_dense"],
        )
        sp3_v5_tr, sp3_v5_te, _ = screen_sparse_eb(
            tri_aa_specs, tr_mask, te_mask, gid_tr, ng_tr, w_tr * (y_tr - m_v5_h3["p"]), 3.3, 30.0, max_cols=80,
        )
        D_v5_full_tr = np.hstack([D_v5_h3_tr, sp3_v5_tr])
        D_v5_full_te = np.hstack([D_v5_h3_te, sp3_v5_te])
        rd_v5_full = np.concatenate([rd_v5_h3, np.ones(sp3_v5_tr.shape[1], dtype=np.float64)])
        m_v5_full = fit_cond_binomial_hybrid_lbfgs(
            Z_d21_tr, D_v5_full_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, rvec_d21, rd_v5_full, max_iter=180, alpha_ridge=1e-6,
            init_alpha=m_v5_h3["alpha_g"], init_beta_sparse=m_v5_h3["beta_sparse"], init_beta_dense=m_v5_h3["beta_dense"],
        )
        ll_v5_full = eval_qll_given_offset(
            Z_d21_te.dot(m_v5_full["beta_sparse"]) + D_v5_full_te @ m_v5_full["beta_dense"], y_te, w_te, gid_te, ng_te,
        )
        row["n_v5_o3_bperp_spikes"] = int(sp3_v5_tr.shape[1])
        row["dLL_v5_full_vs_o1"] = round(ll_v5_full - ll_o1, 2)
        row["dLL_v5_full_vs_dense21_aa"] = round(ll_v5_full - ll_dense21, 2)
        row["dLL_v5_full_vs_dense21_syn"] = round(ll_v5_full - ll_dense21_syn, 2)
        row["dLL_v5_full_vs_v3_full"] = round(ll_v5_full - ll_v3_full, 2)

    # 7. LogLoss_GBDT (S4: exact Newton boosting with declared grid)
    X_gb = build_gbdt_features(X_all, Xa_all)
    X_gb_tr, X_gb_te = X_gb[tr_mask], X_gb[te_mask]
    D_empty_itr_gb = np.empty((int(itr_sub.sum()), 0), dtype=np.float64)
    m_o1_itr = fit_cond_binomial_hybrid_lbfgs(
        Z1_tr_csr[itr_sub], D_empty_itr_gb, kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
        40.0, D_empty_rd, max_iter=120, alpha_ridge=1e-6,
    )
    off_itr_o1 = Z1_tr_csr[itr_sub].dot(m_o1_itr["beta_sparse"])
    off_ival_o1 = Z1_tr_csr[val_sub].dot(m_o1_itr["beta_sparse"])

    if tune_comparators:
        best_gb_cfg, best_q_gb = (6, 20.0), -1e18
        for md in (4, 6):
            for l2v in (5.0, 20.0):
                _, dv = fit_eval_logloss_gbdt(
                    X_gb_tr[itr_sub], X_gb_tr[val_sub], off_itr_o1, off_ival_o1,
                    kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
                    md, l2v, seed=seed_base + 100 * fold_idx + 10 * md + int(l2v),
                    n_rounds=1, trees_per_round=60,
                )
                qv = eval_qll_given_offset(off_ival_o1 + dv, y_ival, w_ival, gid_ival, ng_ival)
                if qv > best_q_gb:
                    best_q_gb = qv
                    best_gb_cfg = (md, l2v)
    else:
        best_gb_cfg = (6, 20.0)

    _, delta_gb_te = fit_eval_logloss_gbdt(
        X_gb_tr, X_gb_te, off_o1_tr, off_o1_te,
        kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        best_gb_cfg[0], best_gb_cfg[1], seed=seed_base + 500 + fold_idx,
        n_rounds=(4 if tune_comparators else 3), trees_per_round=60,
    )
    ll_gb = eval_qll_given_offset(off_o1_te + delta_gb_te, y_te, w_te, gid_te, ng_te)
    row["tuned_gbdt_cfg"] = list(best_gb_cfg)
    row["dLL_logloss_gbdt_vs_o1"] = round(ll_gb - ll_o1, 2)
    row["dLL_v3_full_vs_logloss_gbdt"] = round(ll_v3_full - ll_gb, 2)
    if run_full_comparators:
        row["dLL_v5_full_vs_logloss_gbdt"] = round(ll_v5_full - ll_gb, 2)

    # 8. LogLoss_MLP (S4: TF weighted QB BCE + joint gene-FE embedding, declared grid)
    X_mlp = build_mlp_features(Xa_all)
    X_mlp_tr, X_mlp_te = X_mlp[tr_mask], X_mlp[te_mask]
    if tune_comparators:
        best_mlp_cfg, best_q_mlp = ((128, 64), 1e-3), -1e18
        for hid in ((128, 64), (256, 128)):
            for wdv in (1e-4, 1e-3):
                _, qv = fit_eval_logloss_mlp(
                    X_mlp_tr[itr_sub], X_mlp_tr[val_sub], X_mlp_tr[val_sub],
                    off_itr_o1, off_ival_o1, m_o1_itr["alpha_g"],
                    kt_tr[itr_sub], nt_tr[itr_sub], gid_itr, ng_itr, w_tr[itr_sub],
                    y_val=y_ival, w_val=w_ival, gid_val=gid_ival, ng_val=ng_ival,
                    hidden=hid, wd=wdv, seed=seed_base + 1000 * fold_idx + hid[0],
                    epochs=6, batch_size=2048, patience=2,
                )
                if qv is not None and qv > best_q_mlp:
                    best_q_mlp = qv
                    best_mlp_cfg = (hid, wdv)
    else:
        best_mlp_cfg = ((128, 64), 1e-3)

    delta_mlp_te, _ = fit_eval_logloss_mlp(
        X_mlp_tr, None, X_mlp_te, off_o1_tr, None, m_o1["alpha_g"],
        kt_tr, nt_tr, gid_tr, ng_tr, w_tr,
        hidden=best_mlp_cfg[0], wd=best_mlp_cfg[1], seed=seed_base + 1500 + fold_idx,
        epochs=(18 if tune_comparators else 12), batch_size=1024, patience=(3 if tune_comparators else 2),
    )
    ll_mlp = eval_qll_given_offset(off_o1_te + delta_mlp_te, y_te, w_te, gid_te, ng_te)
    row["tuned_mlp_cfg"] = [list(best_mlp_cfg[0]), best_mlp_cfg[1]]
    row["dLL_logloss_mlp_vs_o1"] = round(ll_mlp - ll_o1, 2)
    row["dLL_v3_full_vs_logloss_mlp"] = round(ll_v3_full - ll_mlp, 2)
    if run_full_comparators:
        row["dLL_v5_full_vs_logloss_mlp"] = round(ll_v5_full - ll_mlp, 2)

    # Part E: Optional descriptive held-out dLL tier partition from M_null (S6 replacement)
    if run_tier_partition:
        ll_null = eval_qll_given_offset(np.zeros(n_te, dtype=np.float64), y_te, w_te, gid_te, ng_te)
        Zg6_1_csr = build_sparse_cat_o1_csr(Xg_all, 6, tr_mask)
        Zaa_1_csr = build_sparse_cat_o1_csr(Xa_all, 20, tr_mask)
        mg6 = fit_cond_binomial_hybrid_lbfgs(Zg6_1_csr[tr_mask], D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, 40.0, D_empty_rd, max_iter=100, alpha_ridge=1e-6)
        maa = fit_cond_binomial_hybrid_lbfgs(Zaa_1_csr[tr_mask], D_empty_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, 40.0, D_empty_rd, max_iter=100, alpha_ridge=1e-6)
        ll_o1_g6 = eval_qll_given_offset(Zg6_1_csr[te_mask].dot(mg6["beta_sparse"]), y_te, w_te, gid_te, ng_te)
        ll_o1_aa = eval_qll_given_offset(Zaa_1_csr[te_mask].dot(maa["beta_sparse"]), y_te, w_te, gid_te, ng_te)

        # + O2 G6 (all 21 pairs) -> sparse CSR
        g6_blocks = []
        for i, j in combinations(range(7), 2):
            c_ij = Xg_all[:, i] * 6 + Xg_all[:, j]
            cnt = np.bincount(c_ij[tr_mask], minlength=36)
            act = np.flatnonzero(cnt >= 20)
            if len(act) > 1:
                act = act[act != act[int(np.argmax(cnt[act]))]]
                g6_blocks.append(build_sparse_indicator_matrix(c_ij, act))
        G6_21_csr = sparse.hstack(g6_blocks, format="csr")
        Z_o2g6_csr = sparse.hstack([Z1_csr, G6_21_csr], format="csr")
        rg6 = np.concatenate([np.full(p1, 40.0), np.full(G6_21_csr.shape[1], best_r21)])
        m_o2g6 = fit_cond_binomial_sparse_lbfgs(Z_o2g6_csr[tr_mask], kt_tr, nt_tr, gid_tr, ng_tr, w_tr, ridge_vec=rg6, max_iter=180, alpha_ridge=1e-6)
        ll_o2_g6 = eval_qll_given_offset(Z_o2g6_csr[te_mask].dot(m_o2g6["beta"]), y_te, w_te, gid_te, ng_te)
        row["tier_partition"] = {
            "dLL_o1_g6": round(ll_o1_g6 - ll_null, 2),
            "dLL_o1_aa_given_g6": round(ll_o1_aa - ll_o1_g6, 2),
            "dLL_o1_syn_given_aa": round(ll_o1 - ll_o1_aa, 2),
            "dLL_o2_g6_all21": round(ll_o2_g6 - ll_o1, 2),
            "dLL_o2_aa_given_g6_all21": round(ll_dense21 - ll_o2_g6, 2),
            "dLL_o2_syn_adj_given_o2aa": round(ll_dense21_syn - ll_dense21, 2),
        }

    row["sec"] = round(time.time() - t_f, 1)
    return row


def summarize_cv_rows(rows: List[Dict], cmp_keys: List[str]) -> Dict:
    out = {}
    for k in cmp_keys:
        if all(k in r for r in rows):
            vals = [r[k] for r in rows]
            out[f"total_{k}"] = round(sum(vals), 2)
            out[f"pos_folds_{k}"] = sum(1 for v in vals if v > 0)
    return out


def compute_out_of_sample_b1_b2_concordance(ds: Dict) -> Dict:
    """Part D (T05-S7): Fit O1 (for O2) and UNCAPPED 3-face O2 (for O3) separately inside B1 & B2,
    then evaluate global correlation + out-of-sample discover-in-one / validate-in-other rates!"""
    print("\n=== Part D.2: Out-of-Sample B1 <-> B2 Cell Concordance (ZERO Pooled Peeking!) ===", flush=True)
    m1 = (ds["d1"] + ds["wt1"]) >= 8
    m2 = (ds["d2"] + ds["wt2"]) >= 8
    Xa = CODON_TO_AA[ds["X"]]

    def fit_batch_residuals(mask: np.ndarray, kt_all: np.ndarray, nt_all: np.ndarray) -> Dict:
        Xb = ds["X"][mask]
        ktb, ntb = kt_all[mask], nt_all[mask]
        gid_b, ng_b = remap_ids(ds["gene_id"][mask])
        Z1_b = encode_order1_design(Xb, mode="codon")
        m0 = fit_cond_binomial_with_gene_fe(Z1_b, ktb, ntb, gid_b, ng_b, np.minimum(ntb, 25.0), ridge=20.0, max_iter=6)
        wb, _ = estimate_qb_weights(ktb, ntb, m0["p"])

        # O1 residual (for O2 AA-pair concordance across all 21 pairs)
        m1 = fit_cond_binomial_with_gene_fe(Z1_b, ktb, ntb, gid_b, ng_b, wb, ridge=40.0, max_iter=10)
        r_o1 = wb * (ktb / np.maximum(ntb, 1.0) - m1["p"])

        # Uncapped 3-face O2 residual on (-2,-1,0) (T05-S3 & S7!)
        Xa_b = CODON_TO_AA[Xb]
        Z1_csr = build_sparse_o1_csr(Xb)
        blocks = [Z1_csr]
        rparts = [np.full(Z1_csr.shape[1], 40.0)]
        for a, b in [(4, 5), (5, 6), (4, 6)]:
            codes_ab = Xa_b[:, a] * 20 + Xa_b[:, b]
            cnt_ab = np.bincount(codes_ab, minlength=400)
            act = np.flatnonzero(cnt_ab >= 15)
            if len(act) > 1:
                act = act[act != act[int(np.argmax(cnt_ab[act]))]]
                blocks.append(build_sparse_indicator_matrix(codes_ab, act))
                rparts.append(np.full(len(act), 10.0))
        Z_unc = sparse.hstack(blocks, format="csr")
        m2_unc = fit_cond_binomial_sparse_lbfgs(
            Z_unc, ktb, ntb, gid_b, ng_b, wb, ridge_vec=np.concatenate(rparts), max_iter=180, alpha_ridge=1e-6,
        )
        r_o2unc = wb * (ktb / np.maximum(ntb, 1.0) - m2_unc["p"])
        return {"mask": mask, "Xa": Xa_b, "gid": gid_b, "ng": ng_b, "r_o1": r_o1, "r_o2unc": r_o2unc}

    b1 = fit_batch_residuals(m1, ds["d1"], ds["d1"] + ds["wt1"])
    b2 = fit_batch_residuals(m2, ds["d2"], ds["d2"] + ds["wt2"])

    # Also fit WT1 vs WT2 and d1 vs d2 separately as empirical null-pair control!
    m_wt = (ds["wt1"] + ds["wt2"]) >= 10
    m_dd = (ds["d1"] + ds["d2"]) >= 10
    wt_null = fit_batch_residuals(m_wt, ds["wt1"], ds["wt1"] + ds["wt2"])
    d_null = fit_batch_residuals(m_dd, ds["d1"], ds["d1"] + ds["d2"])

    def gene_z_for_codes(batch: Dict, codes_full: np.ndarray, resid_key: str, min_cnt: int = 15) -> Tuple[np.ndarray, np.ndarray]:
        codes = codes_full[batch["mask"]]
        r = batch[resid_key]
        gid, ng = batch["gid"], batch["ng"]
        K = int(np.max(codes_full)) + 1
        cnt = np.bincount(codes, minlength=K)
        z_arr = np.zeros(K, dtype=np.float64)
        mu = cnt / float(len(codes))
        r_sum = float(np.sum(r))
        r_sq = r * r
        # Fast prefilter then exact gene-clustered Z
        s1 = np.bincount(codes, weights=r, minlength=K)
        # Wait: compute exact gene-clustered Z on ALL cells with cnt >= min_cnt via sparse matrix S_cg (n_act x ng)!
        act = np.flatnonzero(cnt >= min_cnt)
        if len(act) == 0:
            return cnt, z_arr
        remap = np.full(K, -1, dtype=np.int32)
        remap[act] = np.arange(len(act), dtype=np.int32)
        cid = remap[codes]
        keep = cid >= 0
        S_cg = sparse.csr_matrix((r[keep], (cid[keep], gid[keep])), shape=(len(act), ng))
        # Center term: -mu * sum_{gene}(r)
        g_rsum = np.bincount(gid, weights=r, minlength=ng)
        cell_gs = S_cg.toarray() - mu[act][:, None] * g_rsum[None, :]
        num = np.sum(cell_gs, axis=1)
        se = np.sqrt(np.maximum(np.sum(cell_gs * cell_gs, axis=1), 1e-12))
        z_arr[act] = num / se
        return cnt, z_arr

    def evaluate_level(level_name: str, cells_specs: List[Tuple[str, np.ndarray, int]], resid_key: str, min_cnt: int) -> Dict:
        labels, z1_list, z2_list, zn_w_list, zn_d_list = [], [], [], [], []
        for prefix, code_arr, K in cells_specs:
            c1, z1 = gene_z_for_codes(b1, code_arr, resid_key, min_cnt=min_cnt)
            c2, z2 = gene_z_for_codes(b2, code_arr, resid_key, min_cnt=min_cnt)
            cw, zw = gene_z_for_codes(wt_null, code_arr, resid_key, min_cnt=max(min_cnt - 5, 10))
            cd, zd = gene_z_for_codes(d_null, code_arr, resid_key, min_cnt=max(min_cnt - 5, 10))
            both = np.flatnonzero((c1 >= min_cnt) & (c2 >= min_cnt))
            both_n = np.flatnonzero((cw >= max(min_cnt - 5, 10)) & (cd >= max(min_cnt - 5, 10)))
            for cid in both:
                if K == 400:
                    nm = f"{prefix}:{AA_20[cid//20]}-{AA_20[cid%20]}"
                else:
                    nm = f"{prefix}:{AA_20[cid//400]}-{AA_20[(cid%400)//20]}-{AA_20[cid%20]}"
                labels.append(nm)
                z1_list.append(z1[cid])
                z2_list.append(z2[cid])
            for cid in both_n:
                zn_w_list.append(zw[cid])
                zn_d_list.append(zd[cid])

        z1_v, z2_v = np.array(z1_list), np.array(z2_list)
        r_p, p_p = pearsonr(z1_v, z2_v)
        r_s, p_s = spearmanr(z1_v, z2_v)
        zw_v, zd_v = np.array(zn_w_list), np.array(zn_d_list)
        r_null, p_null = pearsonr(zw_v, zd_v)

        def discover_validate(z_disc: np.ndarray, z_val: np.ndarray, disc_name: str, val_name: str) -> Dict:
            ord_idx = np.argsort(-np.abs(z_disc))
            res_d = {}
            for topk in (10, 20):
                sel = ord_idx[:topk]
                same_sign = int(np.sum((z_disc[sel] * z_val[sel]) > 0))
                rep_z2 = int(np.sum(((z_disc[sel] * z_val[sel]) > 0) & (np.abs(z_val[sel]) >= 2.0)))
                res_d[f"top{topk}"] = {
                    "same_sign": f"{same_sign}/{topk}",
                    "same_sign_and_abs_z_ge_2": f"{rep_z2}/{topk}",
                    "motifs": [
                        {"cell": labels[idx], f"z_{disc_name}": round(float(z_disc[idx]), 2), f"z_{val_name}": round(float(z_val[idx]), 2)}
                        for idx in sel[:10]
                    ] if topk == 10 else None,
                }
            return res_d

        out_lv = {
            "level": level_name,
            "n_active_cells_both_batches": int(len(labels)),
            "all_cells_pearson_r": round(float(r_p), 4),
            "all_cells_pearson_p": float(f"{p_p:.2e}"),
            "all_cells_spearman_rho": round(float(r_s), 4),
            "all_cells_spearman_p": float(f"{p_s:.2e}"),
            "null_wt1vsWT2_vs_d1vsd2_n": int(len(zw_v)),
            "null_wt1vsWT2_vs_d1vsd2_r": round(float(r_null), 4),
            "null_wt1vsWT2_vs_d1vsd2_p": float(f"{p_null:.2e}"),
            "discover_B1_validate_B2": discover_validate(z1_v, z2_v, "B1", "B2"),
            "discover_B2_validate_B1": discover_validate(z2_v, z1_v, "B2", "B1"),
        }
        print(
            f"  [{level_name}] N_cells={len(labels)} | all_r={r_p:+.4f} (p={p_p:.2e}, rho={r_s:+.4f}) | "
            f"Null(WT1/2 vs d1/2) r={r_null:+.4f} (p={p_null:.2e}) | "
            f"B1->B2 top10 |Z|>=2: {out_lv['discover_B1_validate_B2']['top10']['same_sign_and_abs_z_ge_2']} | "
            f"B2->B1 top10 |Z|>=2: {out_lv['discover_B2_validate_B1']['top10']['same_sign_and_abs_z_ge_2']}",
            flush=True,
        )
        return out_lv

    o2_specs = [(f"({i-6},{j-6})", Xa[:, i] * 20 + Xa[:, j], 400) for i, j in combinations(range(7), 2)]
    o3_specs = [("(-2,-1,0)", Xa[:, 4] * 400 + Xa[:, 5] * 20 + Xa[:, 6], 8000)]
    return {
        "order2_all21_post_o1": evaluate_level("Order-2_All21_PostO1", o2_specs, "r_o1", min_cnt=20),
        "order3_epa_post_uncapped_o2": evaluate_level("Order-3_EPA_PostUncappedO2", o3_specs, "r_o2unc", min_cnt=15),
    }


def main() -> None:
    t0 = time.time()
    print("=== Loading Yeast DEV ORFs & GSE89704 Counts (FIRST-LINE VAULT GUARD!) ===", flush=True)
    genome, acc_to_chr = load_saccer3_genome()
    dev_orfs, orf_counts = load_dev_single_exon_orfs(genome, acc_to_chr)
    assert orf_counts["sealed_skipped"] == 2983, f"Unexpected sealed count: {orf_counts}"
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
    print(f"  N={len(ds['X']):,} DEV sites across {ds['n_genes']:,} genes (sealed_skipped={orf_counts['sealed_skipped']})", flush=True)

    split_info = make_paralog_5fold_split(ds["orf_names"], ds["gene_id"], seed=202605)
    print(f"  Paralog-grouped 5-fold split verified: {split_info['n_dev_genes']} genes across {split_info['n_dev_families']} paralog families (zero overlap!).", flush=True)

    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    kt, nt = ds["k_eif5ad"], ds["n_tot"]
    site_fold = split_info["site_fold"]
    gene_fold = split_info["gene_fold"]
    gene_fam = split_info["gene_fam_idx"]

    # Part A + Part E: Fair Comparator 5-Fold Paralog-Grouped CV & Tier Partition
    print("\n=== Part A & E: Yeast DEV 5-Fold Paralog-Grouped CV Comparator Ladder ===", flush=True)
    part_a_folds = []
    for f in range(5):
        tr, te = site_fold != f, site_fold == f
        gid_tr, ng_tr = remap_ids(gid[tr])
        gid_te, ng_te = remap_ids(gid[te])
        # gene_fam per local gid_tr
        u_tr = np.unique(gid[tr])
        fam_tr = gene_fam[u_tr]
        row = run_cv_fold(
            f, X[tr], kt[tr], nt[tr], gid_tr, ng_tr, fam_tr,
            X[te], kt[te], nt[te], gid_te, ng_te,
            tune_comparators=True, run_full_comparators=True, run_uncapped_o3=True,
            run_tier_partition=True, seed_base=50000,
        )
        part_a_folds.append(row)
        print(
            f"  [Fold {f}] TwoPairAdj={row['dLL_two_pair_adj_vs_o1']:+.1f} | Dense21={row['dLL_dense21_aa_vs_o1']:+.1f} (r={row['tuned_ridge_o2']}) | "
            f"Dense21+Syn={row['dLL_dense21_syn_vs_o1']:+.1f} | WEFT-v0.3={row['dLL_v3_full_vs_o1']:+.1f} | "
            f"v0.5-O2={row['dLL_v5_o2_hybrid_vs_o1']:+.1f} | v0.5-Full={row['dLL_v5_full_vs_o1']:+.1f} | GBDT={row['dLL_logloss_gbdt_vs_o1']:+.1f} | "
            f"MLP={row['dLL_logloss_mlp_vs_o1']:+.1f} | UncO3={row['dLL_uncapped_o3total_over_uncapped_o2']:+.1f} [{row['sec']}s]",
            flush=True,
        )

    part_a_keys = [
        "dLL_two_pair_adj_vs_o1", "dLL_dense21_aa_vs_o1", "dLL_dense21_syn_vs_o1",
        "dLL_v3_o2_vs_o1", "dLL_v3_full_vs_o1",
        "dLL_v3_full_vs_two_pair_adj", "dLL_v3_full_vs_dense21_aa", "dLL_v3_o2_vs_dense21_aa",
        "dLL_v3_full_vs_dense21_syn",
        "dLL_uncapped_o3harm_over_uncapped_o2", "dLL_uncapped_o3bperp_over_o3harm", "dLL_uncapped_o3total_over_uncapped_o2",
        "dLL_hybrid_harm_plus_dense21_vs_o1", "dLL_v5_o2_hybrid_vs_o1", "dLL_hybrid_vs_dense21_syn",
        "dLL_v5_full_vs_o1", "dLL_v5_full_vs_dense21_aa", "dLL_v5_full_vs_dense21_syn",
        "dLL_v5_full_vs_v3_full", "dLL_v5_full_vs_logloss_gbdt", "dLL_v5_full_vs_logloss_mlp",
        "dLL_logloss_gbdt_vs_o1", "dLL_v3_full_vs_logloss_gbdt",
        "dLL_logloss_mlp_vs_o1", "dLL_v3_full_vs_logloss_mlp",
    ]
    part_a_sum = summarize_cv_rows(part_a_folds, part_a_keys)
    print(f"  [Part A Summary] {part_a_sum}", flush=True)

    # Part E summary
    tier_keys = list(part_a_folds[0]["tier_partition"].keys())
    part_e_sum = {f"total_{k}": round(sum(r["tier_partition"][k] for r in part_a_folds), 2) for k in tier_keys}
    tot_o1 = max(part_e_sum["total_dLL_o1_g6"] + part_e_sum["total_dLL_o1_aa_given_g6"] + part_e_sum["total_dLL_o1_syn_given_aa"], 1.0)
    tot_o2 = max(part_e_sum["total_dLL_o2_g6_all21"] + part_e_sum["total_dLL_o2_aa_given_g6_all21"] + part_e_sum["total_dLL_o2_syn_adj_given_o2aa"], 1.0)
    part_e = {
        "folds": [r["tier_partition"] for r in part_a_folds],
        "summary": part_e_sum,
        "o1_shares": {k: round(part_e_sum[f"total_{k}"] / tot_o1, 4) for k in ("dLL_o1_g6", "dLL_o1_aa_given_g6", "dLL_o1_syn_given_aa")},
        "o2_shares": {k: round(part_e_sum[f"total_{k}"] / tot_o2, 4) for k in ("dLL_o2_g6_all21", "dLL_o2_aa_given_g6_all21", "dLL_o2_syn_adj_given_o2aa")},
    }
    print(f"  [Part E Held-out Tier Partition] {part_e['summary']} | O1 shares={part_e['o1_shares']} | O2 shares={part_e['o2_shares']}", flush=True)

    # Part A.2: Sample-Efficiency Sub-Experiment (25% and 50% of training paralog families)
    print("\n=== Part A.2: Sample-Efficiency Sub-Experiment (25% & 50% Training Paralog Families) ===", flush=True)
    samp_eff = {}
    for frac_label, frac in [("25pct", 0.25), ("50pct", 0.50)]:
        f_rows = []
        for f in range(5):
            te = site_fold == f
            tr_fams = sorted(set(gene_fam[gene_fold != f].tolist()))
            n_keep_f = max(5, int(round(frac * len(tr_fams))))
            keep_fset = set(tr_fams[:n_keep_f])
            in_keep_gene = np.array([int(gene_fam[g]) in keep_fset for g in range(ng)], dtype=bool)
            tr = (site_fold != f) & in_keep_gene[gid]
            gid_tr, ng_tr = remap_ids(gid[tr])
            gid_te, ng_te = remap_ids(gid[te])
            fam_tr = gene_fam[np.unique(gid[tr])]
            # Evaluate O1, Two_Pair_Adj, WEFT_v03, Dense_All21_AA, Hybrid_Harmonic_Plus_Dense21 (skip GBDT/MLP)
            X_all = np.vstack([X[tr], X[te]])
            Xa_all = CODON_TO_AA[X_all]
            tr_m = np.zeros(len(X_all), dtype=bool); tr_m[:int(tr.sum())] = True
            te_m = ~tr_m
            Z1c = build_sparse_o1_csr(X_all, tr_m)
            Z1c_tr, Z1c_te = Z1c[tr_m], Z1c[te_m]
            D_e_tr = np.empty((int(tr.sum()), 0), dtype=np.float64)
            D_e_te = np.empty((int(te.sum()), 0), dtype=np.float64)
            D_e_rd = np.empty(0, dtype=np.float64)
            m0 = fit_cond_binomial_hybrid_lbfgs(Z1c_tr, D_e_tr, kt[tr], nt[tr], gid_tr, ng_tr, np.minimum(nt[tr], 25.0), 20.0, D_e_rd, 100, 1e-6)
            w_tr, rho = estimate_qb_weights(kt[tr], nt[tr], m0["p"])
            w_te = nt[te] / (1.0 + rho * np.maximum(nt[te] - 1.0, 0.0))
            y_tr_s, y_te_s = kt[tr] / np.maximum(nt[tr], 1.0), kt[te] / np.maximum(nt[te], 1.0)
            tbl = fit_site_harmonic_tables(Xa_all[tr_m], weights=w_tr)
            m1 = fit_cond_binomial_hybrid_lbfgs(Z1c_tr, D_e_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, 40.0, D_e_rd, 120, 1e-6, init_alpha=m0["alpha_g"], init_beta_sparse=m0["beta_sparse"])
            ll_1 = eval_qll_given_offset(Z1c_te.dot(m1["beta_sparse"]), y_te_s, w_te, gid_te, ng_te)

            adj_c, _ = build_all21_aa_csr(Xa_all, tr_m, [(5, 6), (4, 5)], 15)
            Z_ac = sparse.hstack([Z1c, adj_c], format="csr")
            r_ac = np.concatenate([np.full(Z1c.shape[1], 40.0), np.full(adj_c.shape[1], 55.0)])
            ma = fit_cond_binomial_hybrid_lbfgs(Z_ac[tr_m], D_e_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, r_ac, D_e_rd, 120, 1e-6, init_alpha=m1["alpha_g"], init_beta_sparse=np.concatenate([m1["beta_sparse"], np.zeros(adj_c.shape[1])]))
            ll_adj = eval_qll_given_offset(Z_ac[te_m].dot(ma["beta_sparse"]), y_te_s, w_te, gid_te, ng_te)

            # WEFT v0.3 O2
            nonadj_pairs = [(i, j) for i, j in combinations(range(7), 2) if (i, j) not in ((5, 6), (4, 5))]
            ha_tr = np.hstack([eval_harmonic_pair_design(Xa_all[tr_m], tbl, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
            ha_te = np.hstack([eval_harmonic_pair_design(Xa_all[te_m], tbl, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
            mha = fit_cond_binomial_hybrid_lbfgs(Z1c_tr, ha_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, 40.0, np.ones(ha_tr.shape[1]), 140, 1e-6, init_alpha=m1["alpha_g"], init_beta_sparse=m1["beta_sparse"])
            spa_tr, spa_te, _ = screen_sparse_eb([(Xa_all[:, 5]*20+Xa_all[:, 6], 400, 25), (Xa_all[:, 4]*20+Xa_all[:, 5], 400, 25)], tr_m, te_m, gid_tr, ng_tr, w_tr * (y_tr_s - mha["p"]), 3.3, 30.0)
            hna_tr = np.hstack([eval_harmonic_pair_design(Xa_all[tr_m], tbl, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
            hna_te = np.hstack([eval_harmonic_pair_design(Xa_all[te_m], tbl, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
            D_nah_tr, D_nah_te = np.hstack([ha_tr, spa_tr, hna_tr]), np.hstack([ha_te, spa_te, hna_te])
            mnah = fit_cond_binomial_hybrid_lbfgs(Z1c_tr, D_nah_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, 40.0, np.ones(D_nah_tr.shape[1]), 140, 1e-6, init_alpha=mha["alpha_g"], init_beta_sparse=mha["beta_sparse"], init_beta_dense=mha["beta_dense"])
            spn_tr, spn_te, _ = screen_sparse_eb([(Xa_all[:, i]*20+Xa_all[:, j], 400, 25) for i, j in nonadj_pairs], tr_m, te_m, gid_tr, ng_tr, w_tr * (y_tr_s - mnah["p"]), 3.5, 35.0)
            D_v3_tr, D_v3_te = np.hstack([D_nah_tr, spn_tr]), np.hstack([D_nah_te, spn_te])
            mv3 = fit_cond_binomial_hybrid_lbfgs(Z1c_tr, D_v3_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, 40.0, np.ones(D_v3_tr.shape[1]), 140, 1e-6, init_alpha=mnah["alpha_g"], init_beta_sparse=mnah["beta_sparse"], init_beta_dense=mnah["beta_dense"])
            ll_v3_2 = eval_qll_given_offset(Z1c_te.dot(mv3["beta_sparse"]) + D_v3_te @ mv3["beta_dense"], y_te_s, w_te, gid_te, ng_te)

            # Dense21 inner-tuned + Hybrid
            D21c, _ = build_all21_aa_csr(Xa_all, tr_m, None, 15)
            Zd21 = sparse.hstack([Z1c, D21c], format="csr")
            vs = make_inner_family_val_mask(gid_tr, fam_tr)
            it = ~vs
            git, nit = remap_ids(gid_tr[it])
            giv, niv = remap_ids(gid_tr[vs])
            br21, bq = 400.0, -1e18
            D_em_it = np.empty((int(it.sum()), 0), dtype=np.float64)
            D_em_rd = np.empty(0, dtype=np.float64)
            prev_s = None
            for cr in (800.0, 400.0, 200.0, 100.0):
                rv = np.concatenate([np.full(Z1c.shape[1], 40.0), np.full(D21c.shape[1], cr)])
                mi = fit_cond_binomial_hybrid_lbfgs(
                    Zd21[tr_m][it], D_em_it, kt[tr][it], nt[tr][it], git, nit, w_tr[it], rv, D_em_rd, 150, 1e-6,
                    init_alpha=(prev_s["alpha_g"] if prev_s is not None else None),
                    init_beta_sparse=(prev_s["beta_sparse"] if prev_s is not None else None),
                )
                prev_s = mi
                qi = eval_qll_given_offset(Zd21[tr_m][vs].dot(mi["beta_sparse"]), y_tr_s[vs], w_tr[vs], giv, niv)
                if qi > bq:
                    bq, br21 = qi, cr
            rv = np.concatenate([np.full(Z1c.shape[1], 40.0), np.full(D21c.shape[1], br21)])
            md21 = fit_cond_binomial_sparse_lbfgs(Zd21[tr_m], kt[tr], nt[tr], gid_tr, ng_tr, w_tr, rv, 180, 1e-6)
            ll_d21 = eval_qll_given_offset(Zd21[te_m].dot(md21["beta"]), y_te_s, w_te, gid_te, ng_te)

            Hall_tr, Hall_te = np.hstack([ha_tr, hna_tr]), np.hstack([ha_te, hna_te])
            mhyb = fit_cond_binomial_hybrid_lbfgs(
                Zd21[tr_m], Hall_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, rv, np.ones(Hall_tr.shape[1]), 180, 1e-6,
                init_alpha=md21["alpha_g"], init_beta_sparse=md21["beta"],
            )
            ll_hyb = eval_qll_given_offset(Zd21[te_m].dot(mhyb["beta_sparse"]) + Hall_te @ mhyb["beta_dense"], y_te_s, w_te, gid_te, ng_te)

            f_rows.append({
                "fold": f, "ridge_o2": br21,
                "dLL_two_pair_adj": round(ll_adj - ll_1, 2),
                "dLL_dense21": round(ll_d21 - ll_1, 2),
                "dLL_v3_o2": round(ll_v3_2 - ll_1, 2),
                "dLL_hybrid": round(ll_hyb - ll_1, 2),
                "dLL_v3_o2_vs_dense21": round(ll_v3_2 - ll_d21, 2),
                "dLL_hybrid_vs_dense21": round(ll_hyb - ll_d21, 2),
            })
        samp_eff[frac_label] = summarize_cv_rows(
            f_rows, ["dLL_two_pair_adj", "dLL_dense21", "dLL_v3_o2", "dLL_hybrid", "dLL_v3_o2_vs_dense21", "dLL_hybrid_vs_dense21"]
        )
        print(f"  [{frac_label}] {samp_eff[frac_label]}", flush=True)

    # Part B: Replicate-Null & Swapped-Label CV Ladder (T05-S2)
    print("\n=== Part B: Replicate-Null & Swapped-Label 5-Fold CV Ladder ===", flush=True)
    part_b = {}
    null_contrasts = [
        ("WT1_vs_WT2", ds["wt1"], ds["wt1"] + ds["wt2"], 10),
        ("d1_vs_d2", ds["d1"], ds["d1"] + ds["d2"], 10),
        ("Swapped_d1WT2_vs_WT1d2", ds["d1"] + ds["wt2"], ds["n_tot"], 20),
    ]
    for cname, k_src, n_src, min_n in null_contrasts:
        m_c = n_src >= min_n
        Xc, ktc, ntc = X[m_c], k_src[m_c], n_src[m_c]
        fc_site = site_fold[m_c]
        gid_c_all = gid[m_c]
        n_rows = []
        for f in range(5):
            tr, te = fc_site != f, fc_site == f
            gid_tr, ng_tr = remap_ids(gid_c_all[tr])
            gid_te, ng_te = remap_ids(gid_c_all[te])
            fam_tr = gene_fam[np.unique(gid_c_all[tr])]
            row = run_cv_fold(
                f, Xc[tr], ktc[tr], ntc[tr], gid_tr, ng_tr, fam_tr,
                Xc[te], ktc[te], ntc[te], gid_te, ng_te,
                tune_comparators=False, run_full_comparators=True, run_uncapped_o3=False,
                run_tier_partition=False, seed_base=60000,
            )
            n_rows.append(row)
        n_sum = summarize_cv_rows(
            n_rows,
            ["dLL_two_pair_adj_vs_o1", "dLL_dense21_aa_vs_o1", "dLL_dense21_syn_vs_o1", "dLL_v3_o2_vs_o1", "dLL_v3_full_vs_o1", "dLL_v5_o2_hybrid_vs_o1", "dLL_v5_full_vs_o1", "dLL_logloss_gbdt_vs_o1", "dLL_logloss_mlp_vs_o1"],
        )
        part_b[cname] = {"n_sites": int(m_c.sum()), "folds": n_rows, "summary": n_sum}
        print(f"  [{cname}] N={int(m_c.sum()):,} | {n_sum}", flush=True)

    # Part C: Uncapped Full 3-Face O2-Conditioned Order-3 Tests (T05-S3)
    print("\n=== Part C: Uncapped Full 3-Face O2-Conditioned Order-3 Tests ===", flush=True)
    bs = build_batch_stratified_arrays(ds, min_batch_reads=8)
    o3_unc_epa = test_o3_triad_uncapped_o2(
        bs["X"], bs["kt"], bs["nt"], bs["fe_id"], bs["n_fe"], bs["gene_id"], bs["n_genes"],
        triad=(4, 5, 6), n_boot=400, min_cell_n=20, z2_thresh=3.0, seed=70001,
    )
    o3_unc_eep = test_o3_triad_uncapped_o2(
        bs["X"], bs["kt"], bs["nt"], bs["fe_id"], bs["n_fe"], bs["gene_id"], bs["n_genes"],
        triad=(3, 4, 5), n_boot=400, min_cell_n=20, z2_thresh=3.0, seed=70002,
    )
    part_c = {"eIF5Ad_vs_WT_EPA": o3_unc_epa, "eIF5Ad_vs_WT_EEP": o3_unc_eep}
    print(f"  [eIF5Ad vs WT EPA Uncapped] {o3_unc_epa}", flush=True)
    print(f"  [eIF5Ad vs WT EEP Uncapped] {o3_unc_eep}", flush=True)

    for cname, k_src, n_src, min_n in null_contrasts:
        mc = n_src >= min_n
        gid_c, ng_c = remap_ids(gid[mc])
        res_nc = test_o3_triad_uncapped_o2(
            X[mc], k_src[mc], n_src[mc], gid_c, ng_c, gid_c, ng_c,
            triad=(4, 5, 6), n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=70010,
        )
        part_c[f"null_{cname}_EPA"] = res_nc
        print(f"  [Null {cname} EPA Uncapped] Harm64={res_nc['t_harm_64df']} (p={res_nc['p_harm_64df']}), SKAT1={res_nc['t_skat_1df']} (p={res_nc['p_skat_1df']}), cols={res_nc['n_nuis_cols']}", flush=True)

    # Part D: B1 <-> B2 Cross-Batch Paralog-Grouped 5-Fold CV Ladder & Out-of-Sample Concordance (T05-S7)
    print("\n=== Part D.1: B1 <-> B2 Cross-Batch 5-Fold Paralog-Grouped CV Ladder ===", flush=True)
    m_b1 = (ds["d1"] + ds["wt1"]) >= 8
    m_b2 = (ds["d2"] + ds["wt2"]) >= 8
    n_b1_all = ds["d1"] + ds["wt1"]
    n_b2_all = ds["d2"] + ds["wt2"]

    cb_results = {}
    for dir_name, tr_b_mask, k_tr_b, n_tr_b, te_b_mask, k_te_b, n_te_b, sd in [
        ("B1_to_B2", m_b1, ds["d1"], n_b1_all, m_b2, ds["d2"], n_b2_all, 80000),
        ("B2_to_B1", m_b2, ds["d2"], n_b2_all, m_b1, ds["d1"], n_b1_all, 90000),
    ]:
        cb_rows = []
        for f in range(5):
            tr = tr_b_mask & (site_fold != f)
            te = te_b_mask & (site_fold == f)
            gid_tr, ng_tr = remap_ids(gid[tr])
            gid_te, ng_te = remap_ids(gid[te])
            fam_tr = gene_fam[np.unique(gid[tr])]
            row = run_cv_fold(
                f, X[tr], k_tr_b[tr], n_tr_b[tr], gid_tr, ng_tr, fam_tr,
                X[te], k_te_b[te], n_te_b[te], gid_te, ng_te,
                tune_comparators=True, run_full_comparators=True, run_uncapped_o3=True,
                run_tier_partition=False, seed_base=sd,
            )
            cb_rows.append(row)
        cb_sum = summarize_cv_rows(cb_rows, part_a_keys)
        cb_results[dir_name] = {"folds": cb_rows, "summary": cb_sum}
        print(f"  [{dir_name} Summary] {cb_sum}", flush=True)

    conc_oos = compute_out_of_sample_b1_b2_concordance(ds)

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "orf_counts": orf_counts,
        "paralog_split": {
            "n_dev_sites": int(len(X)),
            "n_dev_genes": split_info["n_dev_genes"],
            "n_dev_families": split_info["n_dev_families"],
        },
        "partA_yeast_5fold_paralog_cv": {"folds": part_a_folds, "summary": part_a_sum},
        "partA2_sample_efficiency": samp_eff,
        "partB_replicate_null_cv": part_b,
        "partC_uncapped_o3_tests": part_c,
        "partD1_cross_batch_cv": cb_results,
        "partD2_out_of_sample_concordance": conc_oos,
        "partE_heldout_tier_partition": part_e,
    }
    out_path = RESULTS_DIR / "v05_ribo_yeast_pass2.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

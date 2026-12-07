#!/usr/bin/env python3
"""Core Statistical Engine for Track 16 — WEFT-PepBind.

Implements:
  1. Domain-native d=5 biophysical basis (Kyte-Doolittle hydrophobicity, Zamyatnin
     volume, pH 7.4 net charge, aromaticity, Pro/Gly rigidity) with per-position
     weighted ZCA orthonormalization (adapted from Track 05 / Track 06).
  2. Sparse-vectorized single-arm K-component additive product-multinomial EM (`M_mixK`)
     + exact analytical M-estimation efficient-score scanner for:
       - d=5 biophysical bilinear harmonic block (25 df, cluster sandwich Wald)
       - Exact orthogonal-complement 1-df B^perp SKAT (distinct-cluster filtered +
         model-variance floor v_use = max(v_emp, 0.80 * v_mod))
       - Unified Bonferroni combination p_unif = min(1, 2 * min(p_harm, p_skat))
       - Regularized cell-score categorical baseline (Gate-4 comparison)
       - Cluster-level Westfall-Young Rademacher wild bootstrap (with unclustered
         and K=1 additive oracle-fail toggles)
       - Held-out cluster-disjoint CV log-likelihood comparison (`M_mixK` vs `M_add`).
  3. Sparse-vectorized two-arm variable-weight sub-motif mixture `dd` (`M_mixK_varPi`)
     + discriminative logistic nuisance adjustment (optional arm-specific 1D main
     effects + Cys-masked smooth global Q_net/GRAVY polynomial for MS flyability)
     + exact joint M-estimation influence-function correction + conditional null-
     variance-floored B^perp SKAT + cluster-level Westfall-Young wild bootstrap.
  4. Cluster-disjoint 5-fold cross-fitted Monotone I-Spline Single-Index Model (SIM)
     + Neyman-orthogonal frame (adapted from Track 04 / Track 06) + v_loc(phi)-
     stabilized B^perp SKAT + cluster-level wild bootstrap for continuous/censored data.
"""

from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import subprocess
import sys
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import scipy
import scipy.linalg
import scipy.stats
from scipy import sparse
from scipy.optimize import nnls
from scipy.special import expit, logsumexp

# =============================================================================
# 0. Amino-Acid Alphabet & d=5 Biophysical Basis
# =============================================================================

AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA_ALPHABET)}
IDX_C = AA_TO_IDX["C"]
IDX_D = AA_TO_IDX["D"]
IDX_G = AA_TO_IDX["G"]
IDX_K = AA_TO_IDX["K"]
IDX_P = AA_TO_IDX["P"]

_RAW_AA_FEATS = {
    "A": ( 1.8,  88.6,  0.0, 0.0,  0.0),
    "C": ( 2.5, 108.5,  0.0, 0.0,  0.0),
    "D": (-3.5, 111.1, -1.0, 0.0,  0.0),
    "E": (-3.5, 138.4, -1.0, 0.0,  0.0),
    "F": ( 2.8, 189.9,  0.0, 1.0,  0.0),
    "G": (-0.4,  60.1,  0.0, 0.0, -0.5),
    "H": (-3.2, 153.2,  0.1, 0.5,  0.0),
    "I": ( 4.5, 166.7,  0.0, 0.0,  0.0),
    "K": (-3.9, 168.6,  1.0, 0.0,  0.0),
    "L": ( 3.8, 166.7,  0.0, 0.0,  0.0),
    "M": ( 1.9, 162.9,  0.0, 0.0,  0.0),
    "N": (-3.5, 114.1,  0.0, 0.0,  0.0),
    "P": (-1.6, 112.7,  0.0, 0.0,  1.0),
    "Q": (-3.5, 143.8,  0.0, 0.0,  0.0),
    "R": (-4.5, 173.4,  1.0, 0.0,  0.0),
    "S": (-0.8,  89.0,  0.0, 0.0,  0.0),
    "T": (-0.7, 116.1,  0.0, 0.0,  0.0),
    "V": ( 4.2, 140.0,  0.0, 0.0,  0.0),
    "W": (-0.9, 227.8,  0.0, 1.0,  0.0),
    "Y": (-1.3, 193.6,  0.0, 1.0,  0.0),
}
PHYS_AXIS_NAMES = ("Hydro", "Volume", "Charge", "Arom", "PGRigid")
AA_PHYS_RAW = np.array([_RAW_AA_FEATS[a] for a in AA_ALPHABET], dtype=np.float64)
AA_PHYS_TABLE = (AA_PHYS_RAW - AA_PHYS_RAW.mean(axis=0)) / AA_PHYS_RAW.std(axis=0)
AA_HYDRO = AA_PHYS_TABLE[:, 0]
AA_VOL = AA_PHYS_TABLE[:, 1]
AA_CHARGE = AA_PHYS_TABLE[:, 2]


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Tuple[float, float]:
    """Exact two-sided Clopper-Pearson (1 - alpha) binomial confidence interval."""
    if n <= 0:
        return (0.0, 1.0)
    lo = 0.0 if k <= 0 else float(scipy.stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k >= n else float(scipy.stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return (round(lo, 4), round(hi, 4))


def rate_with_ci(k: int, n: int, alpha: float = 0.05) -> Dict:
    """Return rate k/n alongside exact counts and Clopper-Pearson 95% CI."""
    lo, hi = clopper_pearson_ci(int(k), int(n), alpha=alpha)
    return {"k": int(k), "n": int(n), "rate": round(float(k) / max(int(n), 1), 4), "ci95": [lo, hi]}


def get_run_metadata(script_name: str, extra_config: Optional[Dict] = None) -> Dict:
    """Return git commit SHA, Python/library versions, and explicit config for provenance."""
    repo_root = Path(__file__).resolve().parents[4]
    try:
        sha = subprocess.check_output(
            ["git", "-C", str(repo_root), "rev-parse", "--short", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        dirty = bool(
            subprocess.check_output(
                ["git", "-C", str(repo_root), "status", "--porcelain", "--", "workspaces/tier2_lab/16_weft_pepbind/scripts/"],
                stderr=subprocess.DEVNULL,
                text=True,
            ).strip()
        )
    except Exception:
        sha, dirty = "unknown", True
    meta = {
        "script": script_name,
        "git_sha": sha,
        "scripts_dirty": dirty,
        "python_version": sys.version.split()[0],
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
    }
    if extra_config is not None:
        meta["config"] = extra_config
    return meta


# =============================================================================
# 1. Orthonormalization, Biophysical Harmonics & Cluster-Aware Bootstrap
# =============================================================================

def fast_orthonormal_basis(A: np.ndarray, rcond: float = 1e-7) -> np.ndarray:
    """Rank-revealing orthonormal basis Q for tall matrix A (N x P, N >> P)."""
    if A.ndim != 2 or A.shape[1] == 0:
        return np.zeros((A.shape[0], 0), dtype=np.float64)
    G = A.T @ A
    ev, V = np.linalg.eigh(G)
    max_ev = float(ev[-1]) if len(ev) > 0 else 0.0
    if max_ev <= 1e-16:
        return np.zeros((A.shape[0], 0), dtype=np.float64)
    keep = ev > max((rcond * rcond) * max_ev, 1e-16)
    if not np.any(keep):
        return np.zeros((A.shape[0], 0), dtype=np.float64)
    if float(ev[keep][0]) < 1e-10 * max_ev:
        u_svd, s_svd, _ = np.linalg.svd(A, full_matrices=False)
        s_max = float(s_svd[0]) if len(s_svd) > 0 else 0.0
        if s_max <= 1e-12:
            return np.zeros((A.shape[0], 0), dtype=np.float64)
        return u_svd[:, s_svd > max(rcond * s_max, 1e-12)]
    return A @ (V[:, keep] * (1.0 / np.sqrt(ev[keep]))[None, :])


def fit_site_harmonic_tables(
    X: np.ndarray,
    weights: Optional[np.ndarray] = None,
    rcond: float = 1e-4,
) -> List[np.ndarray]:
    """Build per-position (20 x r_j) lookup tables B_j orthonormal in L^2(p_j)."""
    N, L = X.shape
    w = np.ones(N, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)
    w_sum = max(float(np.sum(w)), 1e-12)
    tables: List[np.ndarray] = []
    for j in range(L):
        p_aa = np.bincount(X[:, j], weights=w, minlength=20) / w_sum
        mu = p_aa @ AA_PHYS_TABLE
        Fc = AA_PHYS_TABLE - mu[None, :]
        cov = (Fc * p_aa[:, None]).T @ Fc
        eigvals, eigvecs = np.linalg.eigh(cov)
        max_ev = float(eigvals[-1]) if len(eigvals) > 0 else 0.0
        if max_ev <= 1e-12:
            tables.append(np.zeros((20, 0), dtype=np.float64))
            continue
        keep = eigvals > max(rcond * max_ev, 1e-10)
        if not np.any(keep):
            tables.append(np.zeros((20, 0), dtype=np.float64))
            continue
        W_zca = eigvecs[:, keep] @ np.diag(1.0 / np.sqrt(eigvals[keep])) @ eigvecs[:, keep].T
        tables.append(Fc @ W_zca)
    return tables


def _cluster_indices(cluster_ids: Optional[np.ndarray], N: int) -> Tuple[np.ndarray, int]:
    """Remap arbitrary integer cluster_ids to contiguous 0..C-1."""
    if cluster_ids is None:
        return np.arange(N, dtype=np.int32), N
    _, inv = np.unique(cluster_ids, return_inverse=True)
    inv = inv.astype(np.int32)
    return inv, (int(inv.max()) + 1 if N > 0 else 0)


def _aggregate_clusters(U: np.ndarray, cid: np.ndarray, C: int) -> np.ndarray:
    """Sum rows of U (N x d) within each cluster 0..C-1 -> (C x d)."""
    N = U.shape[0]
    if U.shape[1] == 0:
        return np.zeros((C, 0), dtype=np.float64)
    if C == N and np.array_equal(cid, np.arange(C)):
        return U
    S_cl = sparse.csr_matrix(
        (np.ones(N, dtype=np.float64), (cid, np.arange(N, dtype=np.int32))),
        shape=(C, N),
    )
    return S_cl @ U


def _cluster_wald_and_boot(
    U_c: np.ndarray,
    Xi: np.ndarray,
    s_obs_override: Optional[np.ndarray] = None,
    rcond: float = 1e-3,
    min_eig_floor: float = 1e-12,
) -> Tuple[float, np.ndarray]:
    """Cluster-clustered sandwich Wald s^T V^+ s and exact matching Rademacher wild bootstrap."""
    C, d = U_c.shape
    if d == 0 or C <= 1:
        return 0.0, np.zeros(Xi.shape[1], dtype=np.float64)
    V = (U_c.T @ U_c) * (float(C) / float(C - 1))
    eigvals, eigvecs = np.linalg.eigh(V)
    max_ev = float(eigvals[-1]) if len(eigvals) > 0 else 0.0
    if max_ev <= min_eig_floor:
        return 0.0, np.zeros(Xi.shape[1], dtype=np.float64)
    keep = eigvals > max(rcond * max_ev, min_eig_floor)
    if not np.any(keep):
        return 0.0, np.zeros(Xi.shape[1], dtype=np.float64)
    inv_sqrt = 1.0 / np.sqrt(eigvals[keep])
    A = eigvecs[:, keep] * inv_sqrt[None, :]

    s_obs = U_c.sum(axis=0) if s_obs_override is None else s_obs_override
    z_obs = A.T @ s_obs
    t_obs = float(z_obs @ z_obs)

    S_boot = U_c.T @ Xi
    Z_boot = A.T @ S_boot
    t_boot = np.sum(Z_boot * Z_boot, axis=0)
    return t_obs, t_boot


def _build_sparse_onehot(X: np.ndarray) -> sparse.csr_matrix:
    """Build sparse (N, L*20) one-hot matrix for vectorized EM."""
    N, L = X.shape
    rows = np.repeat(np.arange(N, dtype=np.int32), L)
    cols = (np.arange(L, dtype=np.int32)[None, :] * 20 + X).ravel()
    data = np.ones(N * L, dtype=np.float64)
    return sparse.csr_matrix((data, (rows, cols)), shape=(N, L * 20))


# =============================================================================
# 2. Sparse-Vectorized Single-Arm `M_mixK` EM & Efficient-Score Scan
# =============================================================================

def fit_mix_k_em(
    X: np.ndarray,
    K: int = 2,
    n_starts: int = 3,
    max_iter: int = 400,
    tol: float = 1e-10,
    alpha_dir: float = 1e-5,
    seed: int = 0,
) -> Dict:
    """Fit K-component product-multinomial mixture P(x) = sum_m pi_m prod_l p_{m,l}(x_l)."""
    N, L = X.shape
    rng = np.random.default_rng(seed)

    if K == 1:
        pwms = np.zeros((1, L, 20), dtype=np.float64)
        for l in range(L):
            cnt = np.bincount(X[:, l], minlength=20).astype(np.float64) + alpha_dir
            pwms[0, l] = cnt / cnt.sum()
        log_pwms = np.log(np.maximum(pwms, 1e-30))
        ll_n = np.zeros(N, dtype=np.float64)
        for l in range(L):
            ll_n += log_pwms[0, l, X[:, l]]
        return {
            "K": 1,
            "pi": np.array([1.0], dtype=np.float64),
            "pwms": pwms,
            "gamma": np.ones((N, 1), dtype=np.float64),
            "ll": float(ll_n.sum()),
        }

    S_x = _build_sparse_onehot(X)
    S_xT = S_x.T.tocsr()
    best_ll = -np.inf
    best_pi = None
    best_pwms = None
    best_gamma = None

    for s in range(n_starts):
        if s == 0:
            vars_l = [float(np.var(np.bincount(X[:, l], minlength=20))) for l in range(L)]
            l_split = int(np.argmax(vars_l))
            top_aas = np.argsort(np.bincount(X[:, l_split], minlength=20))[-K:]
            gamma = np.full((N, K), 0.1 / max(K - 1, 1), dtype=np.float64)
            for m_i, aa_val in enumerate(top_aas):
                hit = X[:, l_split] == aa_val
                gamma[hit, :] = 0.05 / max(K - 1, 1)
                gamma[hit, m_i] = 0.95
            gamma += rng.uniform(0.0, 0.05, size=(N, K))
            gamma /= gamma.sum(axis=1, keepdims=True)
        else:
            gamma = rng.dirichlet(np.full(K, 1.5), size=N)

        prev_ll = -np.inf
        pwms = np.zeros((K, L, 20), dtype=np.float64)
        pi = np.full(K, 1.0 / K, dtype=np.float64)

        for _ in range(max_iter):
            nk = gamma.sum(axis=0)
            pi = np.maximum(nk, 1e-6) / float(N)
            cnt = (S_xT @ gamma).reshape(L, 20, K) + alpha_dir
            pwms_lk = cnt / cnt.sum(axis=1, keepdims=True)
            pwms = pwms_lk.transpose(2, 0, 1)

            log_pwms_2d = np.log(np.maximum(pwms_lk, 1e-30)).reshape(L * 20, K)
            log_prob = (S_x @ log_pwms_2d) + np.log(np.maximum(pi, 1e-30))[None, :]
            lse = logsumexp(log_prob, axis=1)
            ll = float(lse.sum())
            gamma = np.exp(log_prob - lse[:, None])
            if abs(ll - prev_ll) < max(tol * max(1.0, abs(ll)), 1e-7):
                prev_ll = ll
                break
            prev_ll = ll

        if prev_ll > best_ll:
            best_ll = prev_ll
            best_pi = pi.copy()
            best_pwms = pwms.copy()
            best_gamma = gamma.copy()

    return {
        "K": K,
        "pi": best_pi,
        "pwms": best_pwms,
        "gamma": best_gamma,
        "ll": float(best_ll),
    }


def eval_mix_k_ll(model: Dict, X: np.ndarray) -> float:
    """Evaluate exact total log-likelihood of X under fitted M_mixK model."""
    N, L = X.shape
    K = model["K"]
    pi = model["pi"]
    S_x = _build_sparse_onehot(X)
    log_pwms_2d = np.log(np.maximum(model["pwms"], 1e-30)).transpose(1, 2, 0).reshape(L * 20, K)
    log_prob = (S_x @ log_pwms_2d) + np.log(np.maximum(pi, 1e-30))[None, :]
    return float(logsumexp(log_prob, axis=1).sum())


def eval_mixk_cluster_cv(
    X: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    n_folds: int = 5,
    seed: int = 0,
) -> Dict:
    """Cluster-disjoint K-fold CV log-likelihood comparing M_add (K=1) vs M_mix2 vs M_mix3."""
    N, _ = X.shape
    cid, C = _cluster_indices(cluster_ids, N)
    rng = np.random.default_rng(seed)
    c_perm = rng.permutation(C)
    c_fold = np.empty(C, dtype=np.int32)
    for f in range(n_folds):
        c_fold[c_perm[f::n_folds]] = f
    obs_fold = c_fold[cid]

    lls = {1: 0.0, 2: 0.0, 3: 0.0}
    for f in range(n_folds):
        tr = obs_fold != f
        va = obs_fold == f
        for K in (1, 2, 3):
            mod = fit_mix_k_em(X[tr], K=K, n_starts=3 if K > 1 else 1, seed=seed + 100 * K + f)
            lls[K] += eval_mix_k_ll(mod, X[va])

    return {
        "cv_ll_K1": float(lls[1]),
        "cv_ll_K2": float(lls[2]),
        "cv_ll_K3": float(lls[3]),
        "dLL_mix2_vs_add": float(lls[2] - lls[1]),
        "dLL_mix3_vs_mix2": float(lls[3] - lls[2]),
    }


def _build_mixk_score_info(
    X: np.ndarray,
    model: Dict,
    cid: np.ndarray,
    C: int,
    min_eff_cnt: float = 3.0,
) -> Tuple[np.ndarray, Dict, List[int], List[List[int]]]:
    """Build exact MLE score info A_th_c = agg_c(U_th @ I_tt_inv) and parameter index maps."""
    N, L = X.shape
    K = model["K"]
    pi = model["pi"]
    pwms = model["pwms"]
    gamma = model["gamma"]

    cols: List[np.ndarray] = []
    param_map: Dict = {}
    pi_idx: List[int] = []
    pos_idx: List[List[int]] = [[] for _ in range(L)]
    idx_p = 0

    for m in range(K - 1):
        cols.append(gamma[:, m] - pi[m])
        param_map[("pi", m)] = idx_p
        pi_idx.append(idx_p)
        idx_p += 1

    for m in range(K):
        gm = gamma[:, m]
        for l in range(L):
            xl = X[:, l]
            eff = np.bincount(xl, weights=gm, minlength=20)
            ref = int(np.argmax(eff))
            for a in range(20):
                if a == ref or eff[a] < min_eff_cnt:
                    continue
                cols.append(gm * ((xl == a).astype(np.float64) - pwms[m, l, a]))
                param_map[("p", m, l, a)] = idx_p
                pos_idx[l].append(idx_p)
                idx_p += 1

    if not cols:
        return np.zeros((C, 0), dtype=np.float64), param_map, pi_idx, pos_idx

    U_th = np.column_stack(cols)
    I_tt = U_th.T @ U_th
    P_th = I_tt.shape[0]
    tr_scale = float(np.trace(I_tt)) / max(P_th, 1)
    I_inv = np.linalg.inv(I_tt + max(1e-3 * tr_scale, 1e-8) * np.eye(P_th))
    A_th_c = _aggregate_clusters(U_th @ I_inv, cid, C)
    return A_th_c, param_map, pi_idx, pos_idx


def scan_single_arm_mixk(
    X: np.ndarray,
    K: int = 2,
    cluster_ids: Optional[np.ndarray] = None,
    cluster_boot: bool = True,
    n_boot: int = 300,
    min_cell_clusters: int = 12,
    seed: int = 0,
    model_precomputed: Optional[Dict] = None,
) -> Dict:
    """Scan all (L choose 2) pairs on single-arm peptide data X under M_mixK null.

    Uses exact analytical M-estimation gradient G_ij, distinct-cluster cell filtering,
    and model-variance floor v_use = max(v_emp, 0.80 * v_mod) for B^perp SKAT & cell361.
    """
    N, L = X.shape
    model = (
        model_precomputed
        if model_precomputed is not None
        else fit_mix_k_em(X, K=K, n_starts=3 if K > 1 else 1, seed=seed)
    )
    pi = model["pi"]
    pwms = model["pwms"]
    tables = fit_site_harmonic_tables(X)

    cid, C = _cluster_indices(cluster_ids if cluster_boot else None, N)
    n_c = np.bincount(cid, minlength=C).astype(np.float64)
    d_eff = float(np.sum(n_c * n_c)) / max(float(N), 1.0)
    A_th_c, param_map, pi_idx, pos_idx = _build_mixk_score_info(X, model, cid, C)

    rng = np.random.default_rng(seed + 50011)
    Xi = rng.choice(np.array([-1.0, 1.0]), size=(C, n_boot))

    pairs = list(combinations(range(L), 2))
    P = len(pairs)
    t_harm = np.zeros(P, dtype=np.float64)
    t_skat = np.zeros(P, dtype=np.float64)
    t_cell = np.zeros(P, dtype=np.float64)
    max_b_harm = np.zeros(n_boot, dtype=np.float64)
    max_b_skat = np.zeros(n_boot, dtype=np.float64)
    max_b_cell = np.zeros(n_boot, dtype=np.float64)

    for idx, (i, j) in enumerate(pairs):
        nz_list = pi_idx + pos_idx[i] + pos_idx[j]
        nz_loc = {g_i: k_i for k_i, g_i in enumerate(nz_list)}
        P_nz = len(nz_list)

        # 1. d=5 biophysical bilinear harmonic block
        Bi, Bj = tables[i], tables[j]
        if Bi.shape[1] > 0 and Bj.shape[1] > 0:
            Hi = Bi[X[:, i]]
            Hj = Bj[X[:, j]]
            H_ij = (Hi[:, :, None] * Hj[:, None, :]).reshape(N, Bi.shape[1] * Bj.shape[1])
            d_h = H_ij.shape[1]
            mu_i = [pwms[m, i] @ Bi for m in range(K)]
            mu_j = [pwms[m, j] @ Bj for m in range(K)]
            e_h = np.zeros(d_h, dtype=np.float64)
            for m in range(K):
                e_h += pi[m] * np.outer(mu_i[m], mu_j[m]).ravel()
            H_c = H_ij - e_h[None, :]
            Uc_raw = _aggregate_clusters(H_c, cid, C)
            if K > 1 and P_nz > 0:
                G_h = np.zeros((P_nz, d_h), dtype=np.float64)
                for m in range(K - 1):
                    G_h[nz_loc[param_map[("pi", m)]]] = float(N) * pi[m] * (np.outer(mu_i[m], mu_j[m]).ravel() - e_h)
                for m in range(K):
                    for a in range(20):
                        if ("p", m, i, a) in param_map:
                            G_h[nz_loc[param_map[("p", m, i, a)]]] = float(N) * pi[m] * pwms[m, i, a] * np.outer(Bi[a] - mu_i[m], mu_j[m]).ravel()
                        if ("p", m, j, a) in param_map:
                            G_h[nz_loc[param_map[("p", m, j, a)]]] = float(N) * pi[m] * pwms[m, j, a] * np.outer(mu_i[m], Bj[a] - mu_j[m]).ravel()
                Uc_h = Uc_raw - A_th_c[:, nz_list] @ G_h
            else:
                Uc_h = Uc_raw
            th, tbh = _cluster_wald_and_boot(Uc_h, Xi, s_obs_override=Uc_raw.sum(axis=0))
            t_harm[idx] = th
            max_b_harm = np.maximum(max_b_harm, tbh)
            Q_hc = fast_orthonormal_basis(Uc_h, rcond=1e-5)
        else:
            Q_hc = np.zeros((C, 0), dtype=np.float64)

        # 2. Distinct-cluster filtered active cells for B^perp SKAT & cell361
        codes = X[:, i].astype(np.int64) * 20 + X[:, j].astype(np.int64)
        S_cl_all = np.bincount(cid.astype(np.int64) * 400 + codes, minlength=C * 400).reshape(C, 400).astype(np.float64)
        n_cl_cell = np.sum(S_cl_all > 0, axis=0)
        p_exp_400 = np.zeros(400, dtype=np.float64)
        for m in range(K):
            p_exp_400 += pi[m] * np.outer(pwms[m, i], pwms[m, j]).ravel()

        act = np.flatnonzero((n_cl_cell >= min_cell_clusters) & (float(N) * p_exp_400 / max(d_eff, 1.0) >= 8.0))
        M_act = len(act)
        if M_act == 0:
            continue

        mu_c = p_exp_400[act]
        Uc_c_raw = S_cl_all[:, act] - n_c[:, None] * mu_c[None, :]
        if P_nz > 0:
            G_c = np.zeros((P_nz, M_act), dtype=np.float64)
            aa_a = act // 20
            aa_b = act % 20
            for m in range(K - 1):
                pm_ab = pwms[m, i, aa_a] * pwms[m, j, aa_b]
                G_c[nz_loc[param_map[("pi", m)]]] = float(N) * pi[m] * (pm_ab - mu_c)
            for m in range(K):
                pm_ia = pwms[m, i, aa_a]
                pm_jb = pwms[m, j, aa_b]
                for a in range(20):
                    if ("p", m, i, a) in param_map:
                        G_c[nz_loc[param_map[("p", m, i, a)]]] = float(N) * pi[m] * pwms[m, i, a] * ((aa_a == a).astype(np.float64) - pm_ia) * pm_jb
                    if ("p", m, j, a) in param_map:
                        G_c[nz_loc[param_map[("p", m, j, a)]]] = float(N) * pi[m] * pwms[m, j, a] * pm_ia * ((aa_b == a).astype(np.float64) - pm_jb)
            Uc_c = Uc_c_raw - A_th_c[:, nz_list] @ G_c
        else:
            Uc_c = Uc_c_raw

        v_mod_all = d_eff * float(N) * mu_c * (1.0 - mu_c)
        cr1_f = float(C) / max(C - 1, 1)

        # (a) Gate-4 baseline: active non-reference mutant cells
        wi_ref = int(np.argmax(np.bincount(X[:, i], minlength=20)))
        wj_ref = int(np.argmax(np.bincount(X[:, j], minlength=20)))
        nonref_mask = np.array([(c // 20 != wi_ref) and (c % 20 != wj_ref) for c in act], dtype=bool)
        if np.any(nonref_mask):
            Uc_nr = Uc_c[:, nonref_mask]
            v_emp_nr = np.sum(Uc_nr * Uc_nr, axis=0) * cr1_f
            v_use_nr = np.maximum(v_emp_nr, 0.80 * v_mod_all[nonref_mask]) + 1e-12
            s_nr = Uc_nr.sum(axis=0)
            t_cell[idx] = float(np.sum((s_nr * s_nr) / v_use_nr))
            Sb_nr = Uc_nr.T @ Xi
            t_b_cell = np.sum((Sb_nr * Sb_nr) / v_use_nr[:, None], axis=0)
            max_b_cell = np.maximum(max_b_cell, t_b_cell)

        # (b) 1-df B^perp SKAT: orthogonal to cluster harmonic space Q_hc
        Uc_perp = Uc_c - Q_hc @ (Q_hc.T @ Uc_c) if Q_hc.shape[1] > 0 else Uc_c
        v_emp = np.sum(Uc_perp * Uc_perp, axis=0) * cr1_f
        v_use = np.maximum(v_emp, 0.80 * v_mod_all) + 1e-12
        s_perp = Uc_perp.sum(axis=0)
        z2_obs = (s_perp * s_perp) / v_use
        t_skat[idx] = float(np.sum(np.maximum(0.0, z2_obs - 2.0) ** 2))
        Sb_perp = Uc_perp.T @ Xi
        Z2_boot = (Sb_perp * Sb_perp) / v_use[:, None]
        max_b_skat = np.maximum(max_b_skat, np.sum(np.maximum(0.0, Z2_boot - 2.0) ** 2, axis=0))

    p_harm = (1.0 + np.sum(max_b_harm[None, :] >= t_harm[:, None], axis=1)) / (n_boot + 1.0)
    p_skat = (1.0 + np.sum(max_b_skat[None, :] >= t_skat[:, None], axis=1)) / (n_boot + 1.0)
    p_cell = (1.0 + np.sum(max_b_cell[None, :] >= t_cell[:, None], axis=1)) / (n_boot + 1.0)
    p_unif = np.minimum(1.0, 2.0 * np.minimum(p_harm, p_skat))

    return {
        "pairs": pairs,
        "t_harm": t_harm,
        "t_skat": t_skat,
        "t_cell361": t_cell,
        "p_harm": p_harm,
        "p_skat": p_skat,
        "p_unif": p_unif,
        "p_cell361": p_cell,
        "min_p_harm": float(np.min(p_harm)),
        "min_p_skat": float(np.min(p_skat)),
        "min_p_unif": float(np.min(p_unif)),
        "min_p_cell361": float(np.min(p_cell)),
    }


# =============================================================================
# 3. Sparse-Vectorized Two-Arm `M_mixK_varPi` EM & Discriminative `dd` Scanner
# =============================================================================

def fit_joint_mixk_varpi_em(
    X: np.ndarray,
    y: np.ndarray,
    K: int = 2,
    n_starts: int = 3,
    max_iter: int = 400,
    tol: float = 1e-10,
    alpha_dir: float = 1e-5,
    seed: int = 0,
) -> Dict:
    """Fit shared-PWM, arm-specific-mixing-weight K-component mixture on (X, y in {0,1})."""
    N, L = X.shape
    y_bool = y.astype(bool)
    N1 = int(np.sum(y_bool))
    N0 = N - N1
    rng = np.random.default_rng(seed)

    if K == 1:
        pwms = np.zeros((1, L, 20), dtype=np.float64)
        for l in range(L):
            cnt = np.bincount(X[:, l], minlength=20).astype(np.float64) + alpha_dir
            pwms[0, l] = cnt / cnt.sum()
        log_pwms = np.log(np.maximum(pwms, 1e-30))
        lp = np.zeros(N, dtype=np.float64)
        for l in range(L):
            lp += log_pwms[0, l, X[:, l]]
        return {
            "K": 1,
            "pi1": np.array([1.0]),
            "pi0": np.array([1.0]),
            "pwms": pwms,
            "gamma": np.ones((N, 1), dtype=np.float64),
            "log_P1": lp,
            "log_P0": lp,
            "ll": float(lp.sum()),
        }

    S_x = _build_sparse_onehot(X)
    S_xT = S_x.T.tocsr()
    best_ll = -np.inf
    best = None

    for s in range(n_starts):
        if s == 0:
            vars_l = [float(np.var(np.bincount(X[:, l], minlength=20))) for l in range(L)]
            l_split = int(np.argmax(vars_l))
            top_aas = np.argsort(np.bincount(X[:, l_split], minlength=20))[-K:]
            gamma = np.full((N, K), 0.1 / max(K - 1, 1), dtype=np.float64)
            for m_i, aa_val in enumerate(top_aas):
                hit = X[:, l_split] == aa_val
                gamma[hit, :] = 0.05 / max(K - 1, 1)
                gamma[hit, m_i] = 0.95
            gamma += rng.uniform(0.0, 0.05, size=(N, K))
            gamma /= gamma.sum(axis=1, keepdims=True)
        else:
            gamma = rng.dirichlet(np.full(K, 1.5), size=N)

        prev_ll = -np.inf
        pwms = np.zeros((K, L, 20), dtype=np.float64)
        pi1 = np.full(K, 1.0 / K, dtype=np.float64)
        pi0 = np.full(K, 1.0 / K, dtype=np.float64)

        for _ in range(max_iter):
            pi1 = np.maximum(gamma[y_bool].sum(axis=0), 1e-6) / max(float(N1), 1.0)
            pi0 = np.maximum(gamma[~y_bool].sum(axis=0), 1e-6) / max(float(N0), 1.0)
            cnt = (S_xT @ gamma).reshape(L, 20, K) + alpha_dir
            pwms_lk = cnt / cnt.sum(axis=1, keepdims=True)
            pwms = pwms_lk.transpose(2, 0, 1)

            log_pwms_2d = np.log(np.maximum(pwms_lk, 1e-30)).reshape(L * 20, K)
            log_comp = S_x @ log_pwms_2d
            log_p1_comp = log_comp + np.log(np.maximum(pi1, 1e-30))[None, :]
            log_p0_comp = log_comp + np.log(np.maximum(pi0, 1e-30))[None, :]
            log_joint = np.where(y_bool[:, None], log_p1_comp, log_p0_comp)
            lse = logsumexp(log_joint, axis=1)
            ll = float(lse.sum())
            gamma = np.exp(log_joint - lse[:, None])
            if abs(ll - prev_ll) < max(tol * max(1.0, abs(ll)), 1e-7):
                prev_ll = ll
                break
            prev_ll = ll

        if prev_ll > best_ll:
            best_ll = prev_ll
            lse1 = logsumexp(log_p1_comp, axis=1)
            lse0 = logsumexp(log_p0_comp, axis=1)
            gamma1 = np.exp(log_p1_comp - lse1[:, None])
            gamma0 = np.exp(log_p0_comp - lse0[:, None])
            best = {
                "K": K,
                "pi1": pi1.copy(),
                "pi0": pi0.copy(),
                "pwms": pwms.copy(),
                "gamma": gamma.copy(),
                "gamma1": gamma1,
                "gamma0": gamma0,
                "log_P1": lse1,
                "log_P0": lse0,
                "ll": float(best_ll),
            }

    return best


def encode_aa_additive_design(X: np.ndarray, min_count: int = 8) -> np.ndarray:
    """Centered uncollapsed 20-AA 1D design matrix (drops most frequent ref AA per site)."""
    N, L = X.shape
    cols = []
    for l in range(L):
        xl = X[:, l]
        cnt = np.bincount(xl, minlength=20)
        ref = int(np.argmax(cnt))
        for a in range(20):
            if a == ref or cnt[a] < min_count:
                continue
            c = (xl == a).astype(np.float64)
            cols.append(c - c.mean())
    return np.column_stack(cols) if cols else np.zeros((N, 0), dtype=np.float64)


def compute_ms_flyability_covariates(X: np.ndarray) -> np.ndarray:
    """Smooth piecewise-linear hinge basis in (Q_net, GRAVY) for Cys-masked MS control."""
    q_net = AA_CHARGE[X].sum(axis=1)
    gravy = AA_HYDRO[X].sum(axis=1)
    qc = q_net - q_net.mean()
    gc = gravy - gravy.mean()
    q2 = qc * qc
    g2 = gc * gc
    Z = np.column_stack([
        qc,
        gc,
        q2,
        g2,
        eval_hinge_basis(q2, make_quantile_knots(q2, n_knots=7)),
        eval_hinge_basis(g2, make_quantile_knots(g2, n_knots=7)),
        eval_hinge_basis(q2 + g2, make_quantile_knots(q2 + g2, n_knots=8)),
        q2 * g2,
    ])
    Z -= Z.mean(axis=0, keepdims=True)
    sd = Z.std(axis=0, keepdims=True)
    return np.divide(Z, np.where(sd > 1e-8, sd, 1.0))


def _fit_logistic_with_offset(
    Z: np.ndarray,
    y: np.ndarray,
    offset: np.ndarray,
    ridge: float = 1e-3,
    max_iter: int = 35,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit logistic regression logit(q) = Z @ beta + offset via damped Newton-IRLS."""
    _, P = Z.shape
    y_f = y.astype(np.float64)
    beta = np.zeros(P, dtype=np.float64)
    beta[0] = float(np.log(max(y_f.mean(), 1e-4) / max(1.0 - y_f.mean(), 1e-4)))
    reg_diag = np.full(P, ridge, dtype=np.float64)
    reg_diag[0] = 0.0

    for _ in range(max_iter):
        eta = np.clip(Z @ beta + offset, -25.0, 25.0)
        q = expit(eta)
        w = np.maximum(q * (1.0 - q), 1e-8)
        grad = Z.T @ (y_f - q) - reg_diag * beta
        H = (Z * w[:, None]).T @ Z + np.diag(reg_diag + 1e-8)
        step = np.linalg.solve(H, grad)
        if np.max(np.abs(step)) < 1e-7:
            beta += step
            break
        beta += step

    eta = np.clip(Z @ beta + offset, -25.0, 25.0)
    q = expit(eta)
    w = np.maximum(q * (1.0 - q), 1e-8)
    return beta, q, w


def _build_joint_mixk_scores(
    X: np.ndarray,
    y: np.ndarray,
    model: Dict,
    min_eff_cnt: float = 3.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """Return (U_theta, Delta_U_theta) for joint M_mixK_varPi EM."""
    N, L = X.shape
    K = model["K"]
    pi1, pi0, pwms = model["pi1"], model["pi0"], model["pwms"]
    y_f = y.astype(np.float64)
    gamma = model["gamma"]

    if K == 1:
        return np.zeros((N, 0), dtype=np.float64), np.zeros((N, 0), dtype=np.float64)

    gamma1, gamma0 = model["gamma1"], model["gamma0"]
    u_cols: List[np.ndarray] = []
    d_cols: List[np.ndarray] = []

    for m in range(K - 1):
        u_cols.append(y_f * (gamma1[:, m] - pi1[m]))
        d_cols.append(gamma1[:, m] - pi1[m])

    for m in range(K - 1):
        u_cols.append((1.0 - y_f) * (gamma0[:, m] - pi0[m]))
        d_cols.append(-(gamma0[:, m] - pi0[m]))

    for m in range(K):
        gm = gamma[:, m]
        g1m = gamma1[:, m]
        g0m = gamma0[:, m]
        for l in range(L):
            xl = X[:, l]
            eff_cnt = np.bincount(xl, weights=gm, minlength=20)
            ref = int(np.argmax(eff_cnt))
            for a in range(20):
                if a == ref or eff_cnt[a] < min_eff_cnt:
                    continue
                ind_m_p = (xl == a).astype(np.float64) - pwms[m, l, a]
                u_cols.append(gm * ind_m_p)
                d_cols.append((g1m - g0m) * ind_m_p)

    return np.column_stack(u_cols), np.column_stack(d_cols)


def scan_two_arm_dd_mixk(
    X: np.ndarray,
    y: np.ndarray,
    K: int = 2,
    cluster_ids: Optional[np.ndarray] = None,
    cluster_boot: bool = True,
    include_arm_1d: bool = True,
    control_ms_comp: bool = False,
    n_boot: int = 300,
    min_cell_clusters: int = 12,
    seed: int = 0,
    model_precomputed: Optional[Dict] = None,
) -> Dict:
    """Two-arm differential interaction (`dd`) scan under `M_mixK_varPi` + optional MS/1D controls."""
    if control_ms_comp:
        keep_nc = ~np.any(X == IDX_C, axis=1)
        X = X[keep_nc]
        y = y[keep_nc]
        if cluster_ids is not None:
            cluster_ids = cluster_ids[keep_nc]
        model_precomputed = None  # Re-fit on Cys-masked cohort

    N, L = X.shape
    model = (
        model_precomputed
        if model_precomputed is not None
        else fit_joint_mixk_varpi_em(X, y, K=K, n_starts=3 if K > 1 else 1, seed=seed)
    )
    offset_raw = model["log_P1"] - model["log_P0"]

    z_blocks = [np.ones((N, 1), dtype=np.float64)]
    if control_ms_comp:
        z_blocks.append(offset_raw[:, None])
    if include_arm_1d:
        Z1d = encode_aa_additive_design(X, min_count=15)
        if Z1d.shape[1] > 0:
            z_blocks.append(Z1d)
    if control_ms_comp:
        z_blocks.append(compute_ms_flyability_covariates(X))
    Z_cov = np.column_stack(z_blocks)
    if Z_cov.shape[1] > 1:
        Q_z_rest = fast_orthonormal_basis(Z_cov[:, 1:] - Z_cov[:, 1:].mean(axis=0, keepdims=True), rcond=1e-6)
        Z_cov = np.column_stack([np.ones((N, 1), dtype=np.float64), Q_z_rest * np.sqrt(N)])

    ridge_val = 1.0 if include_arm_1d else 1e-2
    offset_fixed = np.zeros(N, dtype=np.float64) if control_ms_comp else offset_raw
    _, q_hat, w_hat = _fit_logistic_with_offset(Z_cov, y, offset_fixed, ridge=ridge_val)
    r_raw = y.astype(np.float64) - q_hat

    ZWZ = (Z_cov * w_hat[:, None]).T @ Z_cov
    reg_z = np.full(Z_cov.shape[1], ridge_val, dtype=np.float64)
    reg_z[0] = 0.0
    ZWZ_inv = np.linalg.inv(ZWZ + np.diag(reg_z))
    W_Z = w_hat[:, None] * Z_cov

    cid, C = _cluster_indices(cluster_ids if cluster_boot else None, N)
    M_c = _aggregate_clusters(W_Z, cid, C)
    W_c = np.maximum(np.bincount(cid, weights=w_hat, minlength=C), 1e-12)
    h_c = np.clip(np.sum((M_c @ ZWZ_inv) * M_c, axis=1) / W_c, 0.0, 0.75)
    hc2_c = 1.0 / np.sqrt(np.maximum(1.0 - h_c, 0.25))
    r_hc2 = r_raw * hc2_c[cid]

    if not control_ms_comp:
        U_theta, D_theta = _build_joint_mixk_scores(X, y, model)
    else:
        U_theta = np.zeros((N, 0), dtype=np.float64)
        D_theta = np.zeros((N, 0), dtype=np.float64)

    if U_theta.shape[1] > 0:
        U_theta_c = U_theta - U_theta.mean(axis=0, keepdims=True)
        I_tt = U_theta_c.T @ U_theta_c
        tr_scale = float(np.trace(I_tt)) / max(I_tt.shape[0], 1)
        I_tt_inv = np.linalg.inv(I_tt + max(1e-3 * tr_scale, 1e-8) * np.eye(I_tt.shape[0]))
        A_theta = U_theta_c @ I_tt_inv
        W_D_theta = w_hat[:, None] * D_theta
        WtD_Z = W_D_theta.T @ Z_cov
    else:
        A_theta = np.zeros((N, 0), dtype=np.float64)
        W_D_theta = np.zeros((N, 0), dtype=np.float64)
        WtD_Z = np.zeros((0, Z_cov.shape[1]), dtype=np.float64)

    S_cl_rZ_hc2 = _aggregate_clusters(r_hc2[:, None] * Z_cov, cid, C)
    r_raw_Z_sum = (r_raw[:, None] * Z_cov).sum(axis=0)
    S_cl_A = _aggregate_clusters(A_theta, cid, C)

    tables = fit_site_harmonic_tables(X, weights=w_hat)
    rng = np.random.default_rng(seed + 60013)
    Xi = rng.choice(np.array([-1.0, 1.0]), size=(C, n_boot))

    pairs = list(combinations(range(L), 2))
    P = len(pairs)
    t_harm = np.zeros(P, dtype=np.float64)
    t_skat = np.zeros(P, dtype=np.float64)
    t_cell = np.zeros(P, dtype=np.float64)
    max_b_harm = np.zeros(n_boot, dtype=np.float64)
    max_b_skat = np.zeros(n_boot, dtype=np.float64)
    max_b_cell = np.zeros(n_boot, dtype=np.float64)

    sqrt_w = np.sqrt(w_hat)
    y_bool = y.astype(bool)
    cr1_f = float(C) / max(C - 1, 1)

    for idx, (i, j) in enumerate(pairs):
        Bi, Bj = tables[i], tables[j]
        if Bi.shape[1] > 0 and Bj.shape[1] > 0:
            Hi = Bi[X[:, i]]
            Hj = Bj[X[:, j]]
            H_ij = (Hi[:, :, None] * Hj[:, None, :]).reshape(N, Bi.shape[1] * Bj.shape[1])
            H_orthZ = H_ij - Z_cov @ (ZWZ_inv @ (W_Z.T @ H_ij))
            s_obs_h = (r_raw[:, None] * H_orthZ).sum(axis=0)
            if A_theta.shape[1] > 0:
                U_harm = r_hc2[:, None] * H_orthZ - A_theta @ (W_D_theta.T @ H_orthZ)
            else:
                U_harm = r_hc2[:, None] * H_orthZ
            Uc_h = _aggregate_clusters(U_harm, cid, C)
            th, tbh = _cluster_wald_and_boot(Uc_h, Xi, s_obs_override=s_obs_h)
            t_harm[idx] = th
            max_b_harm = np.maximum(max_b_harm, tbh)
        else:
            Uc_h = np.zeros((C, 0), dtype=np.float64)
            s_obs_h = np.zeros(0, dtype=np.float64)

        codes = X[:, i].astype(np.int64) * 20 + X[:, j].astype(np.int64)
        S_cl_cnt1 = np.bincount(cid[y_bool].astype(np.int64) * 400 + codes[y_bool], minlength=C * 400).reshape(C, 400)
        S_cl_cnt0 = np.bincount(cid[~y_bool].astype(np.int64) * 400 + codes[~y_bool], minlength=C * 400).reshape(C, 400)
        n_cl_tot = np.sum((S_cl_cnt1 + S_cl_cnt0) > 0, axis=0)
        n_cl_1 = np.sum(S_cl_cnt1 > 0, axis=0)
        n_cl_0 = np.sum(S_cl_cnt0 > 0, axis=0)
        min_arm_cl = 2 if C >= 50 else 1
        act = np.flatnonzero((n_cl_tot >= min_cell_clusters) & (n_cl_1 >= min_arm_cl) & (n_cl_0 >= min_arm_cl))
        M_act = len(act)
        if M_act == 0:
            continue

        remap = np.full(400, -1, dtype=np.int32)
        remap[act] = np.arange(M_act, dtype=np.int32)
        cid_cell = remap[codes]
        keep_idx = np.flatnonzero(cid_cell >= 0)
        flat_cl_cell = cid[keep_idx].astype(np.int64) * M_act + cid_cell[keep_idx].astype(np.int64)

        s_rE_raw = np.bincount(cid_cell[keep_idx], weights=r_raw[keep_idx], minlength=M_act)
        S_cl_rE_hc2 = np.bincount(flat_cl_cell, weights=r_hc2[keep_idx], minlength=C * M_act).reshape(C, M_act)
        S_cl_wE = np.bincount(flat_cl_cell, weights=sqrt_w[keep_idx], minlength=C * M_act).reshape(C, M_act)
        v_null_w = np.sum(S_cl_wE * S_cl_wE, axis=0) * cr1_f

        E_cell = sparse.csr_matrix(
            (np.ones(len(keep_idx), dtype=np.float64), (cid_cell[keep_idx], keep_idx)),
            shape=(M_act, N),
        )
        WZ_E = E_cell @ W_Z
        K_ZE = ZWZ_inv @ WZ_E.T

        if A_theta.shape[1] > 0:
            WD_E = E_cell @ W_D_theta
            Uc_cell_Z = S_cl_rE_hc2 - S_cl_rZ_hc2 @ K_ZE - S_cl_A @ (WD_E.T - WtD_Z @ K_ZE)
        else:
            Uc_cell_Z = S_cl_rE_hc2 - S_cl_rZ_hc2 @ K_ZE
        s_cell_Z = s_rE_raw - r_raw_Z_sum @ K_ZE

        # (a) Gate-4 baseline: non-reference mutant cells with v_null_w floor
        wi_ref = int(np.argmax(np.bincount(X[:, i], minlength=20)))
        wj_ref = int(np.argmax(np.bincount(X[:, j], minlength=20)))
        nonref_mask = np.array([(c // 20 != wi_ref) and (c % 20 != wj_ref) for c in act], dtype=bool)
        if np.any(nonref_mask):
            Uc_nr = Uc_cell_Z[:, nonref_mask]
            v_emp_nr = np.sum(Uc_nr * Uc_nr, axis=0) * cr1_f
            v_use_nr = np.maximum(v_emp_nr, 0.75 * v_null_w[nonref_mask]) + 1e-12
            s_nr = s_cell_Z[nonref_mask]
            t_cell[idx] = float(np.sum((s_nr * s_nr) / v_use_nr))
            Sb_nr = Uc_nr.T @ Xi
            t_b_cell = np.sum((Sb_nr * Sb_nr) / v_use_nr[:, None], axis=0)
            max_b_cell = np.maximum(max_b_cell, t_b_cell)

        # (b) 1-df B^perp SKAT: project orthogonal to Uc_h while keeping unweighted s_perp!
        if Uc_h.shape[1] > 0 and float(np.linalg.norm(Uc_h)) > 1e-10:
            K_hc, _, _, _ = np.linalg.lstsq(Uc_h, Uc_cell_Z, rcond=1e-5)
            Uc_perp = Uc_cell_Z - Uc_h @ K_hc
            s_perp = s_cell_Z - s_obs_h @ K_hc
        else:
            Uc_perp = Uc_cell_Z
            s_perp = s_cell_Z

        v_emp = np.sum(Uc_perp * Uc_perp, axis=0) * cr1_f
        v_use = np.maximum(v_emp, 0.75 * v_null_w) + 1e-12
        z2_obs = (s_perp * s_perp) / v_use
        t_skat[idx] = float(np.sum(np.maximum(0.0, z2_obs - 2.0) ** 2))
        Sb_perp = Uc_perp.T @ Xi
        Z2_boot = (Sb_perp * Sb_perp) / v_use[:, None]
        max_b_skat = np.maximum(max_b_skat, np.sum(np.maximum(0.0, Z2_boot - 2.0) ** 2, axis=0))

    p_harm = (1.0 + np.sum(max_b_harm[None, :] >= t_harm[:, None], axis=1)) / (n_boot + 1.0)
    p_skat = (1.0 + np.sum(max_b_skat[None, :] >= t_skat[:, None], axis=1)) / (n_boot + 1.0)
    p_cell = (1.0 + np.sum(max_b_cell[None, :] >= t_cell[:, None], axis=1)) / (n_boot + 1.0)
    p_unif = np.minimum(1.0, 2.0 * np.minimum(p_harm, p_skat))

    return {
        "pairs": pairs,
        "t_harm": t_harm,
        "t_skat": t_skat,
        "t_cell361": t_cell,
        "p_harm": p_harm,
        "p_skat": p_skat,
        "p_unif": p_unif,
        "p_cell361": p_cell,
        "min_p_harm": float(np.min(p_harm)),
        "min_p_skat": float(np.min(p_skat)),
        "min_p_unif": float(np.min(p_unif)),
        "min_p_cell361": float(np.min(p_cell)),
        "pi1_hat": model["pi1"].tolist(),
        "pi0_hat": model["pi0"].tolist(),
    }


# =============================================================================
# 4. Monotone I-Spline SIM + Neyman-Orthogonal Continuous Scanner
# =============================================================================

def eval_ispline_basis(x: np.ndarray, knots: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Evaluate C^1 piecewise-quadratic I-splines I_k(x) and exact derivatives M_k(x) >= 0."""
    x = np.asarray(x, dtype=np.float64)
    t = np.asarray(knots, dtype=np.float64)
    n, K = len(x), len(t)
    I_mat = np.zeros((n, K), dtype=np.float64)
    M_mat = np.zeros((n, K), dtype=np.float64)

    h0 = t[1] - t[0]
    slope0 = 2.0 / h0
    m_lo = x < t[0]
    m_mid = (x >= t[0]) & (x < t[1])
    m_hi = x >= t[1]
    I_mat[m_lo, 0] = (x[m_lo] - t[0]) * slope0
    M_mat[m_lo, 0] = slope0
    u = (t[1] - x[m_mid]) / h0
    I_mat[m_mid, 0] = 1.0 - u * u
    M_mat[m_mid, 0] = slope0 * u
    I_mat[m_hi, 0] = 1.0

    for k in range(1, K - 1):
        a, b, c = t[k - 1], t[k], t[k + 1]
        span, hl, hr = c - a, b - a, c - b
        ml = (x > a) & (x <= b)
        mr = (x > b) & (x < c)
        mge = x >= c
        if np.any(ml):
            dx = x[ml] - a
            I_mat[ml, k] = (dx * dx) / (span * hl)
            M_mat[ml, k] = (2.0 * dx) / (span * hl)
        if np.any(mr):
            dx = c - x[mr]
            I_mat[mr, k] = 1.0 - (dx * dx) / (span * hr)
            M_mat[mr, k] = (2.0 * dx) / (span * hr)
        I_mat[mge, k] = 1.0

    h1 = t[-1] - t[-2]
    slope1 = 2.0 / h1
    m_mid = (x > t[-2]) & (x <= t[-1])
    m_hi = x > t[-1]
    u = (x[m_mid] - t[-2]) / h1
    I_mat[m_mid, K - 1] = u * u
    M_mat[m_mid, K - 1] = slope1 * u
    I_mat[m_hi, K - 1] = 1.0 + (x[m_hi] - t[-1]) * slope1
    M_mat[m_hi, K - 1] = slope1
    return I_mat, M_mat


def eval_hinge_basis(x: np.ndarray, knots: np.ndarray) -> np.ndarray:
    """Piecewise-linear monotone hinge basis for sharp kinks/plateaus."""
    x = np.asarray(x, dtype=np.float64)
    t = np.asarray(knots, dtype=np.float64)
    K = len(t) - 1
    H = np.zeros((len(x), K), dtype=np.float64)
    for k in range(K):
        h = max(t[k + 1] - t[k], 1e-12)
        H[:, k] = np.clip((x - t[k]) / h, 0.0, 1.0)
    return H


def make_quantile_knots(phi: np.ndarray, n_knots: int = 22) -> np.ndarray:
    """Build strictly increasing quantile knots spanning phi."""
    raw = np.quantile(phi, np.linspace(0.0, 1.0, n_knots))
    uniq = [float(raw[0])]
    span = max(float(raw[-1] - raw[0]), 1e-6)
    min_gap = span * 1e-4
    for v in raw[1:]:
        if float(v) > uniq[-1] + min_gap:
            uniq.append(float(v))
    if len(uniq) < 3:
        lo, hi = float(np.min(phi)), float(np.max(phi))
        if hi <= lo + 1e-6:
            lo, hi = lo - 1.0, hi + 1.0
        uniq = np.linspace(lo, hi, 5).tolist()
    pad = 0.02 * (uniq[-1] - uniq[0])
    uniq[0] -= pad
    uniq[-1] += pad
    return np.array(uniq, dtype=np.float64)


def fit_monotone_sim(
    Z: np.ndarray,
    y: np.ndarray,
    n_knots: int = 22,
    max_iter: int = 18,
    ridge_init: float = 5.0,
) -> Dict:
    """Fit monotone Single-Index Model y = g(Z @ beta) + eps."""
    N, P = Z.shape
    y = np.asarray(y, dtype=np.float64)
    y_mean = float(y.mean())
    y_c = y - y_mean
    ZtZ = Z.T @ Z
    beta = np.linalg.solve(ZtZ + ridge_init * np.eye(P), Z.T @ y_c)
    if np.linalg.norm(beta) < 1e-12:
        ranks = np.argsort(np.argsort(y)).astype(np.float64)
        ranks = (ranks - ranks.mean()) / (ranks.std() + 1e-8)
        beta = np.linalg.solve(ZtZ + ridge_init * np.eye(P), Z.T @ ranks)

    def fit_g(b: np.ndarray):
        phi_raw = Z @ b
        mu_p = float(phi_raw.mean())
        sd_p = max(float(phi_raw.std()), 1e-10)
        phi = (phi_raw - mu_p) / sd_p
        knots = make_quantile_knots(phi, n_knots=n_knots)
        I_mat, M_mat = eval_ispline_basis(phi, knots)
        I_mean = I_mat.mean(axis=0)
        coef, _ = nnls(I_mat - I_mean, y_c)
        c0 = y_mean - float(I_mean @ coef)
        yhat = c0 + I_mat @ coef
        deriv = M_mat @ coef
        mse = float(np.mean((y - yhat) ** 2))
        return phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse

    phi_0 = Z @ beta
    if np.std(phi_0) > 1e-10 and np.std(y) > 1e-10 and np.corrcoef(phi_0, y)[0, 1] < 0:
        beta = -beta

    phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse = fit_g(beta)
    beta = beta / sd_p
    mu_p = float((Z @ beta).mean())

    for _ in range(max_iter):
        r = y - yhat
        d_cap = np.minimum(deriv, np.quantile(deriv, 0.99) + 1e-8)
        J = d_cap[:, None] * Z
        JtJ = J.T @ J
        diag_scale = float(np.trace(JtJ)) / max(P, 1)
        if diag_scale < 1e-14:
            break
        Jtr = J.T @ r
        improved = False
        for damp in (1e-2, 1e-1, 1.0):
            try:
                step = np.linalg.solve(JtJ + (damp * diag_scale + 1e-6) * np.eye(P), Jtr)
            except np.linalg.LinAlgError:
                continue
            for alpha in (1.0, 0.5, 0.25):
                b_try = beta + alpha * step
                res_try = fit_g(b_try)
                if res_try[8] < mse * (1.0 - 1e-6):
                    phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse = res_try
                    beta = b_try / sd_p
                    mu_p = float((Z @ beta).mean())
                    improved = True
                    break
            if improved:
                break
        if not improved:
            break

    r2 = (y - yhat) ** 2
    var_knots = make_quantile_knots(phi, n_knots=10)
    H_var = np.column_stack([np.ones(N), eval_hinge_basis(phi, var_knots)])
    med_r2 = float(np.median(r2)) + 1e-10
    log_r2 = np.log(r2 + 0.05 * med_r2)
    reg = np.eye(H_var.shape[1]) * 5.0
    reg[0, 0] = 0.0
    var_coef = np.linalg.solve(H_var.T @ H_var + reg, H_var.T @ log_r2)
    pred_s2 = np.exp(np.clip(H_var @ var_coef, -20.0, 20.0))
    ratio_s2 = r2 / np.maximum(pred_s2, 1e-12)
    scale = float(np.median(ratio_s2))
    if not np.isfinite(scale) or scale <= 1e-12:
        scale = 1.0

    return {
        "beta": beta,
        "mu_p": mu_p,
        "knots": knots,
        "c0": c0,
        "coef": coef,
        "var_knots": var_knots,
        "var_coef": var_coef,
        "var_scale": scale,
        "y_var": float(np.var(y)),
    }


def predict_monotone_sim(model: Dict, Z: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Predict (phi, yhat, deriv, sigma_hat) on Z."""
    phi = Z @ model["beta"] - model["mu_p"]
    I_mat, M_mat = eval_ispline_basis(phi, model["knots"])
    yhat = model["c0"] + I_mat @ model["coef"]
    deriv = M_mat @ model["coef"]
    H_var = np.column_stack([np.ones(len(phi)), eval_hinge_basis(phi, model["var_knots"])])
    s2 = model["var_scale"] * np.exp(np.clip(H_var @ model["var_coef"], -20.0, 20.0))
    sigma_hat = np.sqrt(np.maximum(s2, max(1e-3 * model["y_var"], 1e-10)))
    return phi, yhat, deriv, sigma_hat


def fit_oof_continuous_sim(
    X: np.ndarray,
    y: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    n_folds: int = 5,
    seed: int = 0,
) -> Dict:
    """Fit cluster-disjoint K-fold cross-fitted Monotone SIM + Neyman-orthogonal frame."""
    N, _ = X.shape
    Z1 = encode_aa_additive_design(X, min_count=15)
    Zc = Z1 - Z1.mean(axis=0, keepdims=True)
    cid, C = _cluster_indices(cluster_ids, N)

    rng_cv = np.random.default_rng(seed)
    c_perm = rng_cv.permutation(C)
    c_fold = np.empty(C, dtype=np.int32)
    for k in range(n_folds):
        c_fold[c_perm[k::n_folds]] = k
    fold_id = c_fold[cid]

    phi_oof = np.empty(N, dtype=np.float64)
    yhat_oof = np.empty(N, dtype=np.float64)
    deriv_oof = np.empty(N, dtype=np.float64)
    sigma_oof = np.empty(N, dtype=np.float64)
    for k in range(n_folds):
        tr, va = fold_id != k, fold_id == k
        mu_tr = Z1[tr].mean(axis=0, keepdims=True)
        m = fit_monotone_sim(Z1[tr] - mu_tr, y[tr], n_knots=20, max_iter=10, ridge_init=8.0)
        p, yh, d, sig = predict_monotone_sim(m, Z1[va] - mu_tr)
        phi_oof[va], yhat_oof[va], deriv_oof[va], sigma_oof[va] = p, yh, d, sig

    inv_sig = 1.0 / sigma_oof
    med_w = float(np.median(inv_sig))
    psi = np.clip(inv_sig, 0.02 * med_w, 50.0 * med_w)
    d_cap = np.minimum(deriv_oof, np.quantile(deriv_oof, 0.99) + 1e-8)
    H_phi = eval_hinge_basis(phi_oof, make_quantile_knots(phi_oof, n_knots=26))
    fold_dummies = np.column_stack([(fold_id == k).astype(np.float64) for k in range(1, n_folds)])
    U = np.column_stack([np.ones(N), fold_dummies, d_cap[:, None] * Zc, H_phi])
    Q = fast_orthonormal_basis(psi[:, None] * U, rcond=1e-7)
    e_w = psi * (y - yhat_oof)
    e_raw = e_w - Q @ (Q.T @ e_w)

    return {"Z1": Z1, "psi": psi, "Q": Q, "e_raw": e_raw, "phi_oof": phi_oof}


def scan_continuous_sim(
    X: np.ndarray,
    y: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    stratified_sim: bool = True,
    cluster_boot: bool = True,
    n_folds: int = 5,
    n_boot: int = 300,
    min_cell_clusters: int = 12,
    seed: int = 0,
    oof_precomputed: Optional[Dict] = None,
) -> Dict:
    """Scan all (L choose 2) pairs on continuous/censored outcome y."""
    N, L = X.shape
    if stratified_sim:
        frame = (
            oof_precomputed
            if oof_precomputed is not None
            else fit_oof_continuous_sim(X, y, cluster_ids=cluster_ids, n_folds=n_folds, seed=seed)
        )
        psi, Q, e_raw, phi_oof = frame["psi"], frame["Q"], frame["e_raw"], frame["phi_oof"]
    else:
        Z1 = encode_aa_additive_design(X, min_count=15)
        psi = np.ones(N, dtype=np.float64)
        U = np.column_stack([np.ones(N), Z1])
        Q = fast_orthonormal_basis(U, rcond=1e-7)
        e_raw = y - Q @ (Q.T @ y)
        phi_oof = None

    cid_boot, C_boot = _cluster_indices(cluster_ids if cluster_boot else None, N)
    SQ = _aggregate_clusters(Q, cid_boot, C_boot)
    n_c_boot = np.maximum(np.bincount(cid_boot, minlength=C_boot).astype(np.float64), 1.0)
    h_c = np.clip(np.sum(SQ * SQ, axis=1) / n_c_boot, 0.0, 0.75)
    hc2_cl = 1.0 / np.sqrt(np.maximum(1.0 - h_c, 0.25))
    e_hc2 = e_raw * hc2_cl[cid_boot]

    if stratified_sim and phi_oof is not None:
        e2 = e_hc2 * e_hc2
        sig2_g = float(np.mean(e2)) + 1e-12
        Hv = np.column_stack([np.ones(N), eval_hinge_basis(phi_oof, make_quantile_knots(phi_oof, n_knots=10))])
        reg = np.eye(Hv.shape[1]) * 10.0
        reg[0, 0] = 0.0
        v_loc = np.clip(Hv @ np.linalg.solve(Hv.T @ Hv + reg, Hv.T @ e2), 0.20 * sig2_g, 5.0 * sig2_g)
        v_loc *= sig2_g / (float(np.mean(v_loc)) + 1e-12)
    else:
        v_loc = np.full(N, float(np.mean(e_hc2 * e_hc2)) + 1e-12, dtype=np.float64)

    tables = fit_site_harmonic_tables(X, weights=psi * psi)

    rng_b = np.random.default_rng(seed + 70019)
    Xi = rng_b.choice(np.array([-1.0, 1.0]), size=(C_boot, n_boot))

    pairs = list(combinations(range(L), 2))
    P = len(pairs)
    t_harm = np.zeros(P, dtype=np.float64)
    t_skat = np.zeros(P, dtype=np.float64)
    t_cell = np.zeros(P, dtype=np.float64)
    max_b_harm = np.zeros(n_boot, dtype=np.float64)
    max_b_skat = np.zeros(n_boot, dtype=np.float64)
    max_b_cell = np.zeros(n_boot, dtype=np.float64)

    SQ_e_hc2 = _aggregate_clusters(Q * e_hc2[:, None], cid_boot, C_boot)
    psi_sqrt_v = psi * np.sqrt(v_loc)
    cr1_f = float(C_boot) / max(C_boot - 1, 1)

    for idx, (i, j) in enumerate(pairs):
        Bi, Bj = tables[i], tables[j]
        if Bi.shape[1] > 0 and Bj.shape[1] > 0:
            H_ij = (Bi[X[:, i]][:, :, None] * Bj[X[:, j]][:, None, :]).reshape(N, Bi.shape[1] * Bj.shape[1])
            Hw = psi[:, None] * H_ij
            H_orth = Hw - Q @ (Q.T @ Hw)
            s_obs_h = H_orth.T @ e_raw
            Uc_h = _aggregate_clusters(H_orth * e_hc2[:, None], cid_boot, C_boot)
            th, tbh = _cluster_wald_and_boot(Uc_h, Xi, s_obs_override=s_obs_h)
            t_harm[idx] = th
            max_b_harm = np.maximum(max_b_harm, tbh)
            Qh = fast_orthonormal_basis(H_orth, rcond=1e-7)
        else:
            Qh = np.zeros((N, 0), dtype=np.float64)

        codes = X[:, i].astype(np.int64) * 20 + X[:, j].astype(np.int64)
        S_cl_cnt = np.bincount(cid_boot.astype(np.int64) * 400 + codes, minlength=C_boot * 400).reshape(C_boot, 400)
        n_cl = np.sum(S_cl_cnt > 0, axis=0)
        act = np.flatnonzero(n_cl >= min_cell_clusters)
        M_act = len(act)
        if M_act == 0:
            continue

        remap = np.full(400, -1, dtype=np.int32)
        remap[act] = np.arange(M_act, dtype=np.int32)
        cid_cell = remap[codes]
        keep_idx = np.flatnonzero(cid_cell >= 0)
        flat_cl_cell = cid_boot[keep_idx].astype(np.int64) * M_act + cid_cell[keep_idx].astype(np.int64)

        s_psi_e = np.bincount(cid_cell[keep_idx], weights=psi[keep_idx] * e_raw[keep_idx], minlength=M_act)
        S_cl_psi_e = np.bincount(flat_cl_cell, weights=psi[keep_idx] * e_hc2[keep_idx], minlength=C_boot * M_act).reshape(C_boot, M_act)
        S_cl_vE = np.bincount(flat_cl_cell, weights=psi_sqrt_v[keep_idx], minlength=C_boot * M_act).reshape(C_boot, M_act)
        v_null_loc = np.sum(S_cl_vE * S_cl_vE, axis=0) * cr1_f

        E_cell = sparse.csr_matrix(
            (np.ones(len(keep_idx), dtype=np.float64), (cid_cell[keep_idx], keep_idx)),
            shape=(M_act, N),
        )
        Qt_psiE = E_cell @ (psi[:, None] * Q)
        Uc_cell_Q = S_cl_psi_e - SQ_e_hc2 @ Qt_psiE.T
        s_cell_Q = s_psi_e - (Q.T @ e_raw) @ Qt_psiE.T

        wi_ref = int(np.argmax(np.bincount(X[:, i], minlength=20)))
        wj_ref = int(np.argmax(np.bincount(X[:, j], minlength=20)))
        nonref_mask = np.array([(c // 20 != wi_ref) and (c % 20 != wj_ref) for c in act], dtype=bool)
        if np.any(nonref_mask):
            Uc_nr = Uc_cell_Q[:, nonref_mask]
            v_emp_nr = np.sum(Uc_nr * Uc_nr, axis=0) * cr1_f
            v_use_nr = np.maximum(v_emp_nr, 0.85 * v_null_loc[nonref_mask]) + 1e-12
            s_nr = s_cell_Q[nonref_mask]
            t_cell[idx] = float(np.sum((s_nr * s_nr) / v_use_nr))
            Sb_nr = Uc_nr.T @ Xi
            t_b_cell = np.sum((Sb_nr * Sb_nr) / v_use_nr[:, None], axis=0)
            max_b_cell = np.maximum(max_b_cell, t_b_cell)

        if Qh.shape[1] > 0:
            SQh_e = _aggregate_clusters(Qh * e_hc2[:, None], cid_boot, C_boot)
            Qht_psiE = E_cell @ (psi[:, None] * Qh)
            Uc_perp = Uc_cell_Q - SQh_e @ Qht_psiE.T
            s_perp = s_cell_Q - (Qh.T @ e_raw) @ Qht_psiE.T
        else:
            Uc_perp = Uc_cell_Q
            s_perp = s_cell_Q

        v_emp = np.sum(Uc_perp * Uc_perp, axis=0) * cr1_f
        v_use = np.maximum(v_emp, 0.85 * v_null_loc) + 1e-12
        z2_obs = (s_perp * s_perp) / v_use
        t_skat[idx] = float(np.sum(np.maximum(0.0, z2_obs - 2.0) ** 2))
        Sb_perp = Uc_perp.T @ Xi
        Z2_boot = (Sb_perp * Sb_perp) / v_use[:, None]
        max_b_skat = np.maximum(max_b_skat, np.sum(np.maximum(0.0, Z2_boot - 2.0) ** 2, axis=0))

    p_harm = (1.0 + np.sum(max_b_harm[None, :] >= t_harm[:, None], axis=1)) / (n_boot + 1.0)
    p_skat = (1.0 + np.sum(max_b_skat[None, :] >= t_skat[:, None], axis=1)) / (n_boot + 1.0)
    p_cell = (1.0 + np.sum(max_b_cell[None, :] >= t_cell[:, None], axis=1)) / (n_boot + 1.0)
    p_unif = np.minimum(1.0, 2.0 * np.minimum(p_harm, p_skat))

    return {
        "pairs": pairs,
        "t_harm": t_harm,
        "t_skat": t_skat,
        "t_cell361": t_cell,
        "p_harm": p_harm,
        "p_skat": p_skat,
        "p_unif": p_unif,
        "p_cell361": p_cell,
        "min_p_harm": float(np.min(p_harm)),
        "min_p_skat": float(np.min(p_skat)),
        "min_p_unif": float(np.min(p_unif)),
        "min_p_cell361": float(np.min(p_cell)),
    }


def scan_separate_arm_diff_oracle(
    X: np.ndarray,
    y: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    n_boot: int = 300,
    seed: int = 0,
) -> Dict:
    """Oracle-fail baseline: compare separate-arm K=1 (M_add) bilinear couplings directly.

    Demonstrates that subtracting pairwise covariances between two arms sharing identical
    additive sub-motifs with shifted mixing weights (Delta-pi) explodes at FWER ~ 1.0.
    """
    N, L = X.shape
    y_b = y.astype(bool)
    N1 = max(int(np.sum(y_b)), 1)
    N0 = max(N - N1, 1)
    cid, C = _cluster_indices(cluster_ids, N)
    tables = fit_site_harmonic_tables(X)

    p1 = np.zeros((L, 20), dtype=np.float64)
    p0 = np.zeros((L, 20), dtype=np.float64)
    for l in range(L):
        c1 = np.bincount(X[y_b, l], minlength=20).astype(np.float64)
        c0 = np.bincount(X[~y_b, l], minlength=20).astype(np.float64)
        p1[l] = c1 / max(c1.sum(), 1.0)
        p0[l] = c0 / max(c0.sum(), 1.0)

    rng = np.random.default_rng(seed + 81001)
    Xi = rng.choice(np.array([-1.0, 1.0]), size=(C, n_boot))
    pairs = list(combinations(range(L), 2))
    t_obs = np.zeros(len(pairs), dtype=np.float64)
    max_b = np.zeros(n_boot, dtype=np.float64)

    for idx, (i, j) in enumerate(pairs):
        Bi, Bj = tables[i], tables[j]
        if Bi.shape[1] == 0 or Bj.shape[1] == 0:
            continue
        H_ij = (Bi[X[:, i]][:, :, None] * Bj[X[:, j]][:, None, :]).reshape(N, Bi.shape[1] * Bj.shape[1])
        e1 = np.outer(p1[i] @ Bi, p1[j] @ Bj).ravel()
        e0 = np.outer(p0[i] @ Bi, p0[j] @ Bj).ravel()
        U_diff = np.where(y_b[:, None], (H_ij - e1[None, :]) / float(N1), -(H_ij - e0[None, :]) / float(N0))
        Uc = _aggregate_clusters(U_diff, cid, C)
        t_ij, tb_ij = _cluster_wald_and_boot(Uc, Xi)
        t_obs[idx] = t_ij
        max_b = np.maximum(max_b, tb_ij)

    p_fwer = (1.0 + np.sum(max_b[None, :] >= t_obs[:, None], axis=1)) / (n_boot + 1.0)
    return {"pairs": pairs, "t_obs": t_obs, "p_fwer": p_fwer, "min_p_fwer": float(np.min(p_fwer))}

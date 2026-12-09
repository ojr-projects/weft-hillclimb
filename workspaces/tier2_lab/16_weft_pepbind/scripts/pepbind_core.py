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

import hashlib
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


def _file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get_run_metadata(script_name: str, extra_config: Optional[Dict] = None) -> Dict:
    """Return git commit SHA, script SHA256 digests, versions, and config for provenance."""
    repo_root = Path(__file__).resolve().parents[4]
    core_path = Path(__file__).resolve()
    script_path = core_path.parent / script_name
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
        "core_sha256": _file_sha256(core_path),
        "script_sha256": _file_sha256(script_path) if script_path.exists() else None,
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


def _fit_sim_path(
    Z: np.ndarray,
    y: np.ndarray,
    n_knots: int,
    max_iter: int,
    lam_base: float,
    sp_reg: float,
    Zva: Optional[np.ndarray] = None,
    yva: Optional[np.ndarray] = None,
    n_clusters: Optional[int] = None,
    return_curve: bool = False,
):
    """Run penalized Gauss-Newton SIM path with optional early-stopping tracking on (Zva, yva)."""
    N, P = Z.shape
    n_eff_cl = min(float(N), 2.5 * float(max(n_clusters, 1))) if n_clusters is not None else float(N)
    y_mean = float(y.mean())
    y_c = y - y_mean
    y_sd = max(float(np.std(y_c)), 1e-8)
    y_c_norm = y_c / y_sd
    ZtZ = Z.T @ Z if P > 0 else np.zeros((0, 0), dtype=np.float64)
    beta = np.linalg.solve(ZtZ + max(lam_base, 1.0) * np.eye(P), Z.T @ y_c) if P > 0 else np.zeros(0, dtype=np.float64)
    if P > 0 and np.linalg.norm(beta) < 1e-12:
        ranks = np.argsort(np.argsort(y)).astype(np.float64)
        ranks = (ranks - ranks.mean()) / (ranks.std() + 1e-8)
        beta = np.linalg.solve(ZtZ + max(lam_base, 1.0) * np.eye(P), Z.T @ ranks)

    def fg(b: np.ndarray, lam_fixed: Optional[float] = None):
        phi_raw = Z @ b if P > 0 else np.zeros(N, dtype=np.float64)
        mu_p = float(phi_raw.mean())
        sd_p = max(float(phi_raw.std()), 1e-10)
        phi = (phi_raw - mu_p) / sd_p
        knots = make_quantile_knots(phi, n_knots=n_knots)
        I_mat, M_mat = eval_ispline_basis(phi, knots)
        I_mean = I_mat.mean(axis=0)
        K_sp = I_mat.shape[1]
        if sp_reg > 0.0:
            D1 = np.diff(np.eye(K_sp, dtype=np.float64), n=1, axis=0) if K_sp > 1 else np.zeros((0, K_sp), dtype=np.float64)
            A = np.vstack([
                I_mat - I_mean,
                np.sqrt(sp_reg) * D1,
                np.sqrt(0.1 * sp_reg) * np.eye(K_sp, dtype=np.float64),
            ])
            rhs = np.concatenate([y_c_norm, np.zeros(len(D1) + K_sp, dtype=np.float64)])
            coef_norm, _ = nnls(A, rhs)
            coef = y_sd * coef_norm
            pen_c = sp_reg * float(np.sum((D1 @ coef) ** 2)) + 0.1 * sp_reg * float(np.sum(coef * coef))
        else:
            coef_norm, _ = nnls(I_mat - I_mean, y_c_norm)
            coef = y_sd * coef_norm
            pen_c = 0.0
        c0 = y_mean - float(I_mean @ coef)
        yhat = c0 + I_mat @ coef
        deriv = M_mat @ coef
        dc = np.minimum(deriv, np.quantile(deriv, 0.99) + 1e-8)
        d2 = max(float(np.mean(dc * dc)), 1e-8)
        kurt = max(1.0, float(np.mean((dc * dc) ** 2)) / (d2 * d2))
        n_act = n_eff_cl / kurt
        mult = max(1.0, 6.0 * (float(P) / max(n_act, 1.0))) if P > 0 else 1.0
        lam_eff = float(lam_fixed) if lam_fixed is not None else float(lam_base) * d2 * mult
        bn = b / sd_p if P > 0 else b
        obj = float(np.sum((y - yhat) ** 2)) + lam_eff * float(np.sum(bn * bn)) + pen_c
        return phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, obj, lam_eff, d2, kurt

    def eval_val(b: np.ndarray, kn: np.ndarray, c0_v: float, coef_v: np.ndarray) -> float:
        mp_f = float((Z @ b).mean()) if P > 0 else 0.0
        pva = np.clip((Zva @ b) - mp_f, kn[0], kn[-1]) if P > 0 else np.zeros(len(yva), dtype=np.float64)
        Iva, _ = eval_ispline_basis(pva, kn)
        return float(np.mean((yva - (c0_v + Iva @ coef_v)) ** 2))

    phi_0 = Z @ beta if P > 0 else np.zeros(N, dtype=np.float64)
    if np.std(phi_0) > 1e-10 and np.std(y) > 1e-10 and np.corrcoef(phi_0, y)[0, 1] < 0:
        beta = -beta

    phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, obj, lam_eff, _, _ = fg(beta)
    if P > 0:
        beta = beta / sd_p

    best_it = 0
    has_val = Zva is not None and yva is not None
    best_val = eval_val(beta, knots, c0, coef) if has_val else np.inf
    curve = [best_val] if has_val else []

    for it in range(1, max_iter + 1):
        if P == 0:
            if has_val:
                curve.extend([curve[-1]] * (max_iter - it + 1))
            break
        r = y - yhat
        d_cap = np.minimum(deriv, np.quantile(deriv, 0.99) + 1e-8)
        J = d_cap[:, None] * Z
        JtJ = J.T @ J
        diag_scale = float(np.trace(JtJ)) / max(P, 1)
        if diag_scale < 1e-14:
            if has_val:
                curve.extend([curve[-1]] * (max_iter - it + 1))
            break
        g_pen = J.T @ r - lam_eff * beta
        improved = False
        for damp in (1e-2, 1e-1, 1.0):
            try:
                step = np.linalg.solve(JtJ + (lam_eff + damp * diag_scale + 1e-6) * np.eye(P), g_pen)
            except np.linalg.LinAlgError:
                continue
            for alpha in (1.0, 0.5, 0.25):
                b_try = beta + alpha * step
                res_try = fg(b_try, lam_fixed=lam_eff)
                if res_try[8] < obj * (1.0 - 1e-6):
                    phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, obj, _, d2_new, k_new = res_try
                    beta = b_try / sd_p
                    n_act_n = n_eff_cl / k_new
                    lam_eff = max(lam_eff, float(lam_base) * d2_new * max(1.0, 6.0 * (float(P) / max(n_act_n, 1.0))))
                    improved = True
                    break
            if improved:
                break
        if not improved:
            if has_val:
                curve.extend([curve[-1]] * (max_iter - it + 1))
            break
        if has_val:
            vm = eval_val(beta, knots, c0, coef)
            curve.append(vm)
            if vm < best_val:
                best_val = vm
                best_it = it

    mu_p = float((Z @ beta).mean()) if P > 0 else 0.0
    if return_curve:
        return beta, mu_p, knots, c0, coef, phi, yhat, deriv, best_it, best_val, curve
    return beta, mu_p, knots, c0, coef, phi, yhat, deriv, best_it, best_val


def _fit_linear_monotone_ridge(Z: np.ndarray, y: np.ndarray, lam_b: float) -> Tuple[np.ndarray, float, float, float, np.ndarray, np.ndarray]:
    """Nested linear link candidate g(phi) = c0 + c1 * phi (c1 >= 0)."""
    N, P = Z.shape
    y_mean = float(y.mean())
    y_c = y - y_mean
    if P == 0:
        phi = np.zeros(N, dtype=np.float64)
        return np.zeros(0, dtype=np.float64), 0.0, y_mean, 0.0, phi, np.full(N, y_mean, dtype=np.float64)
    b = np.linalg.solve(Z.T @ Z + lam_b * np.eye(P), Z.T @ y_c)
    p0 = Z @ b
    if np.std(p0) > 1e-10 and np.std(y) > 1e-10 and np.corrcoef(p0, y)[0, 1] < 0:
        b = -b
    pr = Z @ b
    sd_p = max(float(pr.std()), 1e-10)
    beta = b / sd_p
    mu_p = float((Z @ beta).mean())
    phi = (Z @ beta) - mu_p
    c1 = max(float(np.dot(phi, y_c)) / max(float(np.dot(phi, phi)), 1e-12), 0.0)
    yhat = y_mean + c1 * phi
    return beta, mu_p, y_mean, c1, phi, yhat


def _fit_2stage_oof_iso(
    Z: np.ndarray,
    y: np.ndarray,
    cluster_ids: Optional[np.ndarray],
    lam_lin: float,
) -> Dict:
    """Two-stage OOF-Ridge linear index + monotone isotonic link (bounded tail extrapolation)."""
    from sklearn.isotonic import IsotonicRegression

    N, P = Z.shape
    y = np.asarray(y, dtype=np.float64)
    y_mean = float(y.mean())
    if P == 0:
        return {
            "beta": np.zeros(0, dtype=np.float64),
            "mu_p": 0.0,
            "phi": np.zeros(N, dtype=np.float64),
            "yhat": np.full(N, y_mean, dtype=np.float64),
            "iso_x": np.array([0.0], dtype=np.float64),
            "iso_y": np.array([y_mean], dtype=np.float64),
            "iso_slopes": np.zeros(0, dtype=np.float64),
        }

    cid, C = _cluster_indices(cluster_ids, N)
    n_folds = min(5, max(2, C)) if C >= 2 else 2
    folds = _make_cluster_folds(cid, max(C, 2), n_folds, seed=779) if C >= 2 else (np.arange(N) % 2)
    b_full = np.linalg.solve(Z.T @ Z + lam_lin * np.eye(P), Z.T @ (y - y_mean))
    mu_p = float((Z @ b_full).mean())
    phi_full = (Z @ b_full) - mu_p

    phi_oof = np.zeros(N, dtype=np.float64)
    for j in range(int(folds.max()) + 1):
        jt, jv = folds != j, folds == j
        if not np.any(jt) or not np.any(jv):
            continue
        mj = Z[jt].mean(axis=0, keepdims=True)
        Zt, Zv = Z[jt] - mj, Z[jv] - mj
        yt_m = float(y[jt].mean())
        bj = np.linalg.solve(Zt.T @ Zt + lam_lin * np.eye(P), Zt.T @ (y[jt] - yt_m))
        phi_oof[jv] = (Zv @ bj) - float((Zt @ bj).mean())

    iso = IsotonicRegression(out_of_bounds="clip").fit(phi_oof, y)
    iso_x = np.asarray(iso.X_thresholds_, dtype=np.float64)
    iso_y = np.asarray(iso.y_thresholds_, dtype=np.float64)
    iso_slopes = (
        np.diff(iso_y) / np.maximum(np.diff(iso_x), 1e-8)
        if len(iso_x) >= 2
        else np.zeros(0, dtype=np.float64)
    )
    yhat = np.interp(phi_full, iso_x, iso_y)
    return {
        "beta": b_full,
        "mu_p": mu_p,
        "phi": phi_full,
        "yhat": yhat,
        "iso_x": iso_x,
        "iso_y": iso_y,
        "iso_slopes": iso_slopes,
    }


def fit_monotone_sim(
    Z: np.ndarray,
    y: np.ndarray,
    n_knots: int = 22,
    max_iter: int = 18,
    ridge_init: float = 8.0,
    cluster_ids: Optional[np.ndarray] = None,
) -> Dict:
    """Fit curve-aligned 3-fold cluster-CV regularized monotone SIM (Linear, 2-Stage OOF Isotonic, and Joint GN)."""
    N, P = Z.shape
    y = np.asarray(y, dtype=np.float64)
    model_kind = "linear"
    is_iso = False
    iso_x = np.zeros(0, dtype=np.float64)
    iso_y = np.zeros(0, dtype=np.float64)
    iso_slopes = np.zeros(0, dtype=np.float64)

    if P == 0:
        y_mean = float(y.mean())
        phi = np.zeros(N, dtype=np.float64)
        yhat = np.full(N, y_mean, dtype=np.float64)
        knots = make_quantile_knots(phi, n_knots=5)
        is_lin = True
        c1 = 0.0
        beta = np.zeros(0, dtype=np.float64)
        mu_p = 0.0
        c0 = y_mean
        coef = np.zeros(0, dtype=np.float64)
    else:
        cid_loc, C_loc = _cluster_indices(cluster_ids, N)
        n_cv = 3 if C_loc >= 15 else (2 if C_loc >= 6 else 1)
        if n_cv >= 2:
            in_fold = _make_cluster_folds(cid_loc, C_loc, n_cv, seed=777)
            fold_masks = [in_fold == k for k in range(n_cv)]
        else:
            fold_masks = [(np.arange(N) % 5) == 0]

        splits = []
        for iva in fold_masks:
            itr = ~iva
            mu_i = Z[itr].mean(axis=0, keepdims=True)
            splits.append((Z[itr] - mu_i, Z[iva] - mu_i, y[itr], y[iva], cid_loc[itr]))

        best_mse = np.inf
        best_spec: Tuple = ("spline", 8.0, 1e-2, 0)
        lin_base = max(float(ridge_init), 1e-2)

        for lam_lin in (lin_base, 5.0 * lin_base, 20.0 * lin_base):
            mses = []
            for Ztr, Zva, ytr, yva, _ in splits:
                b_l, mp_l, c0_l, c1_l, _, _ = _fit_linear_monotone_ridge(Ztr, ytr, lam_lin)
                pred_va = c0_l + c1_l * ((Zva @ b_l) - mp_l)
                mses.append(float(np.mean((yva - pred_va) ** 2)))
            mse_l = float(np.mean(mses))
            if mse_l < best_mse:
                best_mse = mse_l
                best_spec = ("linear", lam_lin, 0.0, 0)

        for lam_lin in (15.0, 40.0, 120.0):
            mses = []
            for Ztr, Zva, ytr, yva, ctr in splits:
                m2 = _fit_2stage_oof_iso(Ztr, ytr, ctr, lam_lin)
                pred_va = np.interp((Zva @ m2["beta"]) - m2["mu_p"], m2["iso_x"], m2["iso_y"])
                mses.append(float(np.mean((yva - pred_va) ** 2)))
            mse_i = float(np.mean(mses))
            if mse_i < best_mse:
                best_mse = mse_i
                best_spec = ("iso2", lam_lin, 0.0, 0)

        gn_grid = [(0.5, 1e-4), (8.0, 1e-2), (40.0, 5e-2), (120.0, 0.15)]
        if C_loc >= 3 * P:
            gn_grid = [(0.0, 0.0)] + gn_grid
        for lam_b, sp_r in gn_grid:
            curves = []
            for Ztr, Zva, ytr, yva, ctr in splits:
                _, c_tr = _cluster_indices(ctr, len(ytr))
                _, _, _, _, _, _, _, _, _, _, crv = _fit_sim_path(
                    Ztr, ytr, n_knots, max_iter, lam_b, sp_r, Zva=Zva, yva=yva, n_clusters=c_tr, return_curve=True
                )
                curves.append(crv)
            mean_curve = np.mean(np.array(curves, dtype=np.float64), axis=0)
            bit = int(np.argmin(mean_curve))
            bval = float(mean_curve[bit])
            if bval < best_mse:
                best_mse = bval
                best_spec = ("spline", lam_b, sp_r, bit)

        model_kind = str(best_spec[0])
        if best_spec[0] == "linear":
            is_lin = True
            beta, mu_p, c0, c1, phi, yhat = _fit_linear_monotone_ridge(Z, y, best_spec[1])
            knots = make_quantile_knots(phi, n_knots=min(10, n_knots))
            coef = np.zeros(0, dtype=np.float64)
        elif best_spec[0] == "iso2":
            is_lin = False
            is_iso = True
            c1 = 0.0
            c0 = 0.0
            coef = np.zeros(0, dtype=np.float64)
            m2_full = _fit_2stage_oof_iso(Z, y, cid_loc, best_spec[1])
            beta, mu_p, phi, yhat = m2_full["beta"], m2_full["mu_p"], m2_full["phi"], m2_full["yhat"]
            iso_x, iso_y, iso_slopes = m2_full["iso_x"], m2_full["iso_y"], m2_full["iso_slopes"]
            knots = make_quantile_knots(phi, n_knots=min(10, n_knots))
        else:
            is_lin = False
            c1 = 0.0
            beta, mu_p, knots, c0, coef, phi, yhat, _, _, _ = _fit_sim_path(
                Z, y, n_knots, best_spec[3], best_spec[1], best_spec[2], n_clusters=C_loc
            )

    r2 = (y - yhat) ** 2
    if is_iso and len(iso_x) >= 2:
        phi_v = np.clip(phi, iso_x[0], iso_x[-1])
    elif not is_lin:
        phi_v = np.clip(phi, knots[0], knots[-1])
    else:
        phi_v = phi
    var_knots = make_quantile_knots(phi_v, n_knots=10)
    H_var = np.column_stack([np.ones(N), eval_hinge_basis(phi_v, var_knots)])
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
        "is_linear": is_lin,
        "is_iso": is_iso,
        "model_kind": model_kind,
        "iso_x": iso_x,
        "iso_y": iso_y,
        "iso_slopes": iso_slopes,
        "c1": float(c1),
        "var_knots": var_knots,
        "var_coef": var_coef,
        "var_scale": scale,
        "y_var": float(np.var(y)),
    }


def predict_monotone_sim(model: Dict, Z: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Predict (phi, yhat, deriv, sigma_hat) on Z (supporting linear, 2-stage isotonic, or clamped spline)."""
    phi = (Z @ model["beta"] - model["mu_p"]) if Z.shape[1] > 0 else np.zeros(Z.shape[0], dtype=np.float64)
    if model.get("is_linear", False):
        c1 = float(model.get("c1", 0.0))
        yhat = model["c0"] + c1 * phi
        deriv = np.full(len(phi), c1, dtype=np.float64)
        phi_c = np.clip(phi, model["var_knots"][0], model["var_knots"][-1])
    elif model.get("is_iso", False):
        ix = model["iso_x"]
        iy = model["iso_y"]
        sl = model["iso_slopes"]
        yhat = np.interp(phi, ix, iy)
        if len(sl) > 0:
            idx = np.clip(np.searchsorted(ix, phi, side="right") - 1, 0, len(sl) - 1)
            deriv = np.where((phi >= ix[0]) & (phi <= ix[-1]), sl[idx], 0.0)
        else:
            deriv = np.zeros(len(phi), dtype=np.float64)
        phi_c = np.clip(phi, model["var_knots"][0], model["var_knots"][-1])
    else:
        phi_c = np.clip(phi, model["knots"][0], model["knots"][-1])
        I_mat, M_mat = eval_ispline_basis(phi_c, model["knots"])
        yhat = model["c0"] + I_mat @ model["coef"]
        deriv = M_mat @ model["coef"]
    H_var = np.column_stack([np.ones(len(phi)), eval_hinge_basis(phi_c, model["var_knots"])])
    s2 = model["var_scale"] * np.exp(np.clip(H_var @ model["var_coef"], -20.0, 20.0))
    sigma_hat = np.sqrt(np.maximum(s2, max(1e-3 * model["y_var"], 1e-10)))
    return phi, yhat, deriv, sigma_hat


def fit_oof_continuous_sim(
    X: np.ndarray,
    y: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    n_folds: int = 5,
    seed: int = 0,
    Z_extra: Optional[np.ndarray] = None,
    sim_n_knots: int = 20,
    sim_max_iter: int = 10,
) -> Dict:
    """Fit cluster-disjoint K-fold cross-fitted Monotone SIM + Neyman-orthogonal frame."""
    N, _ = X.shape
    Z1 = encode_aa_additive_design(X, min_count=15)
    Zc = Z1 - Z1.mean(axis=0, keepdims=True)
    has_ext = Z_extra is not None and Z_extra.shape[1] > 0
    if has_ext:
        Z_ext = np.asarray(Z_extra, dtype=np.float64)
        Z_ext_c = Z_ext - Z_ext.mean(axis=0, keepdims=True)
        sd_ext_g = np.where(Z_ext_c.std(axis=0, keepdims=True) > 1e-8, Z_ext_c.std(axis=0, keepdims=True), 1.0)
        Z_ext_c = Z_ext_c / sd_ext_g
    else:
        Z_ext = np.zeros((N, 0), dtype=np.float64)
        Z_ext_c = Z_ext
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
        Ztr = Z1[tr] - mu_tr
        Zva = Z1[va] - mu_tr
        if has_ext:
            mu_e = Z_ext[tr].mean(axis=0, keepdims=True)
            sd_e = np.where(Z_ext[tr].std(axis=0, keepdims=True) > 1e-8, Z_ext[tr].std(axis=0, keepdims=True), 1.0)
            Ztr = np.hstack([Ztr, (Z_ext[tr] - mu_e) / sd_e])
            Zva = np.hstack([Zva, (Z_ext[va] - mu_e) / sd_e])
        m = fit_monotone_sim(Ztr, y[tr], n_knots=sim_n_knots, max_iter=sim_max_iter, ridge_init=8.0, cluster_ids=cid[tr])
        p, yh, d, sig = predict_monotone_sim(m, Zva)
        phi_oof[va], yhat_oof[va], deriv_oof[va], sigma_oof[va] = p, yh, d, sig

    inv_sig = 1.0 / sigma_oof
    med_w = float(np.median(inv_sig))
    psi = np.clip(inv_sig, 0.02 * med_w, 50.0 * med_w)
    d_cap = np.minimum(deriv_oof, np.quantile(deriv_oof, 0.99) + 1e-8)
    H_phi = eval_hinge_basis(phi_oof, make_quantile_knots(phi_oof, n_knots=max(26, sim_n_knots + 6)))
    fold_dummies = np.column_stack([(fold_id == k).astype(np.float64) for k in range(1, n_folds)])
    u_blocks = [np.ones(N), fold_dummies, d_cap[:, None] * Zc, H_phi]
    if has_ext:
        u_blocks.extend([Z_ext_c, d_cap[:, None] * Z_ext_c])
    U = np.column_stack(u_blocks)
    Q = fast_orthonormal_basis(psi[:, None] * U, rcond=1e-7)
    resid_oof = y - yhat_oof
    e_w = psi * resid_oof
    e_raw = e_w - Q @ (Q.T @ e_w)

    return {"Z1": Z1, "psi": psi, "Q": Q, "e_raw": e_raw, "phi_oof": phi_oof, "resid_raw": resid_oof}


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
    Z_extra: Optional[np.ndarray] = None,
    sim_n_knots: int = 20,
    sim_max_iter: int = 10,
    return_frame: bool = False,
) -> Dict:
    """Scan all (L choose 2) pairs on continuous/censored outcome y."""
    N, L = X.shape
    if stratified_sim:
        frame = (
            oof_precomputed
            if oof_precomputed is not None
            else fit_oof_continuous_sim(
                X, y, cluster_ids=cluster_ids, n_folds=n_folds, seed=seed,
                Z_extra=Z_extra, sim_n_knots=sim_n_knots, sim_max_iter=sim_max_iter,
            )
        )
        psi, Q, e_raw, phi_oof = frame["psi"], frame["Q"], frame["e_raw"], frame["phi_oof"]
        resid_raw = frame.get("resid_raw", e_raw / np.maximum(psi, 1e-8))
    else:
        Z1 = encode_aa_additive_design(X, min_count=15)
        psi = np.ones(N, dtype=np.float64)
        u_list = [np.ones(N), Z1]
        if Z_extra is not None and Z_extra.shape[1] > 0:
            u_list.append(np.asarray(Z_extra, dtype=np.float64))
        U = np.column_stack(u_list)
        Q = fast_orthonormal_basis(U, rcond=1e-7)
        e_raw = y - Q @ (Q.T @ y)
        resid_raw = e_raw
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

    out_res = {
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
    if return_frame:
        out_res["frame"] = {
            "psi": psi,
            "Q": Q,
            "e_raw": e_raw,
            "e_hc2": e_hc2,
            "v_loc": v_loc,
            "resid_raw": resid_raw,
            "tables": tables,
            "cid_boot": cid_boot,
            "C_boot": C_boot,
        }
    return out_res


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


# =============================================================================
# 5. Held-Out Cluster-CV Double Barrier & Continuous Paired `dd`
# =============================================================================

def cluster_paired_boot_ci(
    diff_per_obs: np.ndarray,
    cluster_ids: np.ndarray,
    n_boot: int = 500,
    seed: int = 0,
    normalize_by_n: bool = True,
) -> Dict:
    """Cluster-paired bootstrap CI for mean (or sum) per-observation held-out gain."""
    N = len(diff_per_obs)
    cid, C = _cluster_indices(cluster_ids, N)
    cl_sums = np.bincount(cid, weights=diff_per_obs, minlength=C)
    cl_ns = np.bincount(cid, minlength=C).astype(np.float64)
    rng = np.random.default_rng(seed)
    idx_b = rng.integers(0, C, size=(n_boot, C))
    num_b = cl_sums[idx_b].sum(axis=1)
    if normalize_by_n:
        den_b = np.maximum(cl_ns[idx_b].sum(axis=1), 1.0)
        vals = num_b / den_b
        est = float(np.sum(diff_per_obs) / max(N, 1))
    else:
        vals = num_b
        est = float(np.sum(diff_per_obs))
    lo, hi = np.quantile(vals, [0.025, 0.975])
    se = float(np.std(vals, ddof=1)) if n_boot > 1 else 0.0
    p_one = float((1.0 + np.sum(vals <= 0.0)) / (n_boot + 1.0))
    return {
        "est": est,
        "se": se,
        "ci95": [float(lo), float(hi)],
        "p_boot_le0": p_one,
    }


def _make_cluster_folds(cid: np.ndarray, C: int, n_folds: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    c_perm = rng.permutation(C)
    c_fold = np.empty(C, dtype=np.int32)
    for f in range(n_folds):
        c_fold[c_perm[f::n_folds]] = f
    return c_fold[cid]


def _mixk_conditional_logp_for_pos(model: Dict, X: np.ndarray, pos_i: int) -> np.ndarray:
    """Exact log P_{M_mixK}(x_i = a | x_{-i}) -> (N x 20) for a=0..19."""
    N, L = X.shape
    K = model["K"]
    log_pwms = np.log(np.maximum(model["pwms"], 1e-30))  # (K, L, 20)
    log_pi = np.log(np.maximum(model["pi"], 1e-30))      # (K,)
    log_comp_minus_i = np.broadcast_to(log_pi[None, :], (N, K)).copy()
    for l in range(L):
        if l == pos_i:
            continue
        log_comp_minus_i += log_pwms[:, l, X[:, l]].T
    # (N, K, 20) -> logsumexp over K
    joint = log_comp_minus_i[:, :, None] + log_pwms[:, pos_i, :][None, :, :]
    unnorm = logsumexp(joint, axis=1)
    return unnorm - logsumexp(unnorm, axis=1, keepdims=True)


def _fit_offset_bilinear_multinomial(
    F_tr: np.ndarray,
    B_i: np.ndarray,
    y_tr: np.ndarray,
    off_tr: np.ndarray,
    l2: float,
    max_iter: int = 80,
) -> Tuple[np.ndarray, np.ndarray]:
    """Fit 20-class multinomial logit: eta_a = off_a + intercept_a + B_i[a] @ W @ F.

    W has shape (r_i, P_feat); intercept has shape (20,).
    """
    N, P_feat = F_tr.shape
    r_i = B_i.shape[1]
    Y_oh = np.zeros((N, 20), dtype=np.float64)
    Y_oh[np.arange(N), y_tr] = 1.0

    def unpack(theta: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        b0 = theta[:20]
        W = theta[20:].reshape(r_i, P_feat)
        return b0, W

    def obj_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        b0, W = unpack(theta)
        eta = off_tr + b0[None, :] + (F_tr @ W.T) @ B_i.T
        lse = logsumexp(eta, axis=1, keepdims=True)
        P_hat = np.exp(eta - lse)
        nll = -float(np.sum(eta[np.arange(N), y_tr] - lse[:, 0]))
        reg = 0.5 * l2 * float(np.sum(W * W)) + 0.5 * 0.1 * float(np.sum(b0 * b0))
        R = P_hat - Y_oh  # (N, 20)
        g_b0 = R.sum(axis=0) + 0.1 * b0
        g_W = (R @ B_i).T @ F_tr + l2 * W
        return nll + reg, np.concatenate([g_b0, g_W.ravel()])

    theta0 = np.zeros(20 + r_i * P_feat, dtype=np.float64)
    res = scipy.optimize.minimize(
        obj_grad, theta0, jac=True, method="L-BFGS-B", options={"maxiter": max_iter, "ftol": 1e-8}
    )
    return unpack(res.x)


def eval_single_arm_pairwise_cv(
    X: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    K: int = 2,
    n_folds: int = 5,
    l2_grid: Tuple[float, ...] = (20.0, 80.0, 320.0, 1280.0, 10000.0),
    n_boot_ci: int = 500,
    seed: int = 0,
) -> Dict:
    """Cluster-disjoint K-fold CV pseudolikelihood (PLL) double barrier above M_mixK.

    Compares M_mixK vs:
      - M_mixK + WEFT_VHSE (bilinear d=5 harmonic couplings, 5 x 5*(L-1))
      - M_mixK + WEFT_Unified (VHSE + train-selected B^perp one-hot cell locks)
      - M_mixK + 361-Cell (full one-hot non-ref neighbor couplings)
    Strictly fits EM, harmonic tables, B^perp cell selection, and ridge inside train folds.
    """
    N, L = X.shape
    cid, C = _cluster_indices(cluster_ids, N)
    obs_fold = _make_cluster_folds(cid, C, n_folds, seed)

    pll_null = np.zeros(N, dtype=np.float64)
    pll_vhse = np.zeros(N, dtype=np.float64)
    pll_unif = np.zeros(N, dtype=np.float64)
    pll_cell = np.zeros(N, dtype=np.float64)
    ll_k1 = 0.0
    ll_k = 0.0

    row_all = np.arange(N)
    for f in range(n_folds):
        tr, va = obs_fold != f, obs_fold == f
        X_tr, X_va = X[tr], X[va]
        cid_tr, C_tr = _cluster_indices(cid[tr], len(X_tr))
        inner_fold = _make_cluster_folds(cid_tr, C_tr, 3, seed + 500 + f)

        mod_tr = fit_mix_k_em(X_tr, K=K, n_starts=3 if K > 1 else 1, seed=seed + 100 * K + f)
        ll_k += eval_mix_k_ll(mod_tr, X_va)
        if K == 1:
            ll_k1 = ll_k
        else:
            mod_1 = fit_mix_k_em(X_tr, K=1, n_starts=1, seed=seed + 100 + f)
            ll_k1 += eval_mix_k_ll(mod_1, X_va)

        tables_tr = fit_site_harmonic_tables(X_tr)
        # Full one-hot design per position built strictly from tr reference AA
        onehot_cols_tr: List[np.ndarray] = []
        onehot_cols_va: List[np.ndarray] = []
        for l in range(L):
            cnt = np.bincount(X_tr[:, l], minlength=20)
            ref = int(np.argmax(cnt))
            cols_t, cols_v = [], []
            for a in range(20):
                if a == ref or cnt[a] < 5:
                    continue
                ct = (X_tr[:, l] == a).astype(np.float64)
                mu_t = ct.mean()
                cols_t.append(ct - mu_t)
                cols_v.append((X_va[:, l] == a).astype(np.float64) - mu_t)
            onehot_cols_tr.append(np.column_stack(cols_t) if cols_t else np.zeros((len(X_tr), 0)))
            onehot_cols_va.append(np.column_stack(cols_v) if cols_v else np.zeros((len(X_va), 0)))

        # Precompute top train-selected B^perp locks from scan on X_tr (fast, n_boot=1, K=K)
        # Identify excess residuals per cell (j, aa_j, i, aa_i) with n_cl >= 10 in tr
        tr_idx = np.flatnonzero(tr)
        va_idx = np.flatnonzero(va)

        for i in range(L):
            off_tr = _mixk_conditional_logp_for_pos(mod_tr, X_tr, i)
            off_va = _mixk_conditional_logp_for_pos(mod_tr, X_va, i)
            y_tr_i = X_tr[:, i]
            y_va_i = X_va[:, i]
            n_tr = len(X_tr)
            n_va = len(X_va)

            pll_null[va_idx] += off_va[np.arange(n_va), y_va_i] / float(L)

            Bi = tables_tr[i]
            if Bi.shape[1] == 0:
                pll_vhse[va_idx] += off_va[np.arange(n_va), y_va_i] / float(L)
                pll_unif[va_idx] += off_va[np.arange(n_va), y_va_i] / float(L)
                pll_cell[va_idx] += off_va[np.arange(n_va), y_va_i] / float(L)
                continue

            Fv_tr = np.hstack([tables_tr[j][X_tr[:, j]] for j in range(L) if j != i])
            Fv_va = np.hstack([tables_tr[j][X_va[:, j]] for j in range(L) if j != i])
            Fc_tr = np.hstack([onehot_cols_tr[j] for j in range(L) if j != i])
            Fc_va = np.hstack([onehot_cols_va[j] for j in range(L) if j != i])

            # Select candidate B^perp locks strictly inside a training subset (never peeking at eval rows)
            def _select_unif_locks(X_s, X_ev, y_s, cid_s, C_s, off_s, Fv_s, Fv_ev):
                b0_tmp, W_tmp = _fit_offset_bilinear_multinomial(Fv_s, Bi, y_s, off_s, l2=40.0, max_iter=40)
                eta_vh_s = off_s + b0_tmp[None, :] + (Fv_s @ W_tmp.T) @ Bi.T
                P_vh_s = np.exp(eta_vh_s - logsumexp(eta_vh_s, axis=1, keepdims=True))
                n_s = len(X_s)
                Y_oh_s = np.zeros((n_s, 20), dtype=np.float64)
                Y_oh_s[np.arange(n_s), y_s] = 1.0
                R_vh_s = Y_oh_s - P_vh_s
                cand_scores = []
                for j in range(L):
                    if j == i or tables_tr[j].shape[1] == 0:
                        continue
                    for a_j in range(20):
                        mj_s = X_s[:, j] == a_j
                        if int(np.sum(mj_s)) < 12 or len(np.unique(cid_s[mj_s])) < 8:
                            continue
                        for a_i in range(20):
                            mij_s = mj_s & (y_s == a_i)
                            if len(np.unique(cid_s[mij_s])) < 6:
                                continue
                            r_vec = np.where(mj_s, R_vh_s[:, a_i], 0.0)
                            cl_s = np.bincount(cid_s, weights=r_vec, minlength=C_s)
                            s_tot = float(cl_s.sum())
                            v_mod = float(np.sum(np.where(mj_s, P_vh_s[:, a_i] * (1.0 - P_vh_s[:, a_i]), 0.0)))
                            v_cl = float(np.sum(cl_s * cl_s)) * (float(C_s) / max(C_s - 1, 1))
                            z2 = (s_tot * s_tot) / (max(v_cl, 0.80 * v_mod) + 1e-9)
                            if z2 > 6.5:
                                cand_scores.append((z2, j, a_j, a_i))
                cand_scores.sort(reverse=True)
                B_i_aug = Bi.copy()
                F_u_s_extra, F_u_ev_extra = [], []
                seen_jaj, seen_ai = set(), set()
                for _, j, a_j, a_i in cand_scores[:4]:
                    if (j, a_j) not in seen_jaj:
                        seen_jaj.add((j, a_j))
                        raw_t = (X_s[:, j] == a_j).astype(np.float64)
                        mu_j = float(raw_t.mean())
                        F_u_s_extra.append(raw_t - mu_j)
                        F_u_ev_extra.append((X_ev[:, j] == a_j).astype(np.float64) - mu_j)
                    if a_i not in seen_ai:
                        seen_ai.add(a_i)
                        e_ai = np.zeros((20, 1), dtype=np.float64)
                        e_ai[a_i, 0] = 1.0
                        B_i_aug = np.hstack([B_i_aug, e_ai])
                Fu_s = np.column_stack([Fv_s] + F_u_s_extra) if F_u_s_extra else Fv_s
                Fu_ev = np.column_stack([Fv_ev] + F_u_ev_extra) if F_u_ev_extra else Fv_ev
                return Fu_s, Fu_ev, B_i_aug, bool(F_u_s_extra)

            # Inner-CV ridge selection for VHSE
            best_l2_v, best_val_v = l2_grid[0], -np.inf
            for l2 in l2_grid:
                ll_in = 0.0
                for kf in range(3):
                    itr, iva = inner_fold != kf, inner_fold == kf
                    b0, W = _fit_offset_bilinear_multinomial(Fv_tr[itr], Bi, y_tr_i[itr], off_tr[itr], l2=l2, max_iter=50)
                    eta = off_tr[iva] + b0[None, :] + (Fv_tr[iva] @ W.T) @ Bi.T
                    ll_in += float(np.sum(eta[np.arange(np.sum(iva)), y_tr_i[iva]] - logsumexp(eta, axis=1)))
                if ll_in > best_val_v:
                    best_val_v, best_l2_v = ll_in, l2
            b0, W = _fit_offset_bilinear_multinomial(Fv_tr, Bi, y_tr_i, off_tr, l2=best_l2_v, max_iter=80)
            eta_v = off_va + b0[None, :] + (Fv_va @ W.T) @ Bi.T
            pll_vhse[va_idx] += (eta_v[np.arange(n_va), y_va_i] - logsumexp(eta_v, axis=1)) / float(L)

            # Unified: unbiased inner-CV selection (locks chosen strictly inside each inner itr fold)
            inner_unif = []
            any_inner_locks = False
            for kf in range(3):
                itr, iva = inner_fold != kf, inner_fold == kf
                cid_in, C_in = _cluster_indices(cid_tr[itr], int(np.sum(itr)))
                Fu_in_tr, Fu_in_va, Bi_in, has_lk = _select_unif_locks(
                    X_tr[itr], X_tr[iva], y_tr_i[itr], cid_in, C_in, off_tr[itr], Fv_tr[itr], Fv_tr[iva]
                )
                any_inner_locks = any_inner_locks or has_lk
                inner_unif.append((itr, iva, Fu_in_tr, Fu_in_va, Bi_in, has_lk))
            if any_inner_locks:
                best_l2_u, best_val_u = l2_grid[0], -np.inf
                for l2 in l2_grid:
                    ll_in = 0.0
                    for itr, iva, Fu_in_tr, Fu_in_va, Bi_in, has_lk in inner_unif:
                        if has_lk:
                            b0, W = _fit_offset_bilinear_multinomial(Fu_in_tr, Bi_in, y_tr_i[itr], off_tr[itr], l2=l2, max_iter=50)
                            eta = off_tr[iva] + b0[None, :] + (Fu_in_va @ W.T) @ Bi_in.T
                        else:
                            b0, W = _fit_offset_bilinear_multinomial(Fv_tr[itr], Bi, y_tr_i[itr], off_tr[itr], l2=l2, max_iter=50)
                            eta = off_tr[iva] + b0[None, :] + (Fv_tr[iva] @ W.T) @ Bi.T
                        ll_in += float(np.sum(eta[np.arange(np.sum(iva)), y_tr_i[iva]] - logsumexp(eta, axis=1)))
                    if ll_in > best_val_u:
                        best_val_u, best_l2_u = ll_in, l2
                if best_val_u > best_val_v + 1e-3:
                    Fu_tr, Fu_va, B_i_aug, has_full_lk = _select_unif_locks(
                        X_tr, X_va, y_tr_i, cid_tr, C_tr, off_tr, Fv_tr, Fv_va
                    )
                    if has_full_lk:
                        b0, W = _fit_offset_bilinear_multinomial(Fu_tr, B_i_aug, y_tr_i, off_tr, l2=best_l2_u, max_iter=80)
                        eta_u = off_va + b0[None, :] + (Fu_va @ W.T) @ B_i_aug.T
                        pll_unif[va_idx] += (eta_u[np.arange(n_va), y_va_i] - logsumexp(eta_u, axis=1)) / float(L)
                    else:
                        pll_unif[va_idx] += (eta_v[np.arange(n_va), y_va_i] - logsumexp(eta_v, axis=1)) / float(L)
                else:
                    pll_unif[va_idx] += (eta_v[np.arange(n_va), y_va_i] - logsumexp(eta_v, axis=1)) / float(L)
            else:
                pll_unif[va_idx] += (eta_v[np.arange(n_va), y_va_i] - logsumexp(eta_v, axis=1)) / float(L)

            # 361-Cell: full 20-class target one-hot (identity matrix I_20 on non-ref targets)
            if Fc_tr.shape[1] > 0:
                cnt_i = np.bincount(y_tr_i, minlength=20)
                ref_i = int(np.argmax(cnt_i))
                I_nr = np.eye(20, dtype=np.float64)[:, [a for a in range(20) if a != ref_i and cnt_i[a] >= 5]]
                best_l2_c, best_val_c = l2_grid[-1], -np.inf
                c_grid = tuple(max(l2 * 2.0, 20.0) for l2 in l2_grid)
                for l2 in c_grid:
                    ll_in = 0.0
                    for kf in range(3):
                        itr, iva = inner_fold != kf, inner_fold == kf
                        b0, W = _fit_offset_bilinear_multinomial(Fc_tr[itr], I_nr, y_tr_i[itr], off_tr[itr], l2=l2, max_iter=45)
                        eta = off_tr[iva] + b0[None, :] + (Fc_tr[iva] @ W.T) @ I_nr.T
                        ll_in += float(np.sum(eta[np.arange(np.sum(iva)), y_tr_i[iva]] - logsumexp(eta, axis=1)))
                    if ll_in > best_val_c:
                        best_val_c, best_l2_c = ll_in, l2
                b0, W = _fit_offset_bilinear_multinomial(Fc_tr, I_nr, y_tr_i, off_tr, l2=best_l2_c, max_iter=70)
                eta_c = off_va + b0[None, :] + (Fc_va @ W.T) @ I_nr.T
                pll_cell[va_idx] += (eta_c[np.arange(n_va), y_va_i] - logsumexp(eta_c, axis=1)) / float(L)
            else:
                pll_cell[va_idx] += off_va[np.arange(n_va), y_va_i] / float(L)

    d_vhse = pll_vhse - pll_null
    d_unif = pll_unif - pll_null
    d_cell = pll_cell - pll_null
    return {
        "K": int(K),
        "N": int(N),
        "C": int(C),
        "cv_ll_K1": float(ll_k1),
        "cv_ll_K": float(ll_k),
        "cv_dLL_K_vs_K1": float(ll_k - ll_k1),
        "mean_pll_null": float(pll_null.mean()),
        "mean_pll_vhse": float(pll_vhse.mean()),
        "mean_pll_unif": float(pll_unif.mean()),
        "mean_pll_cell361": float(pll_cell.mean()),
        "dPLL_vhse_vs_null": cluster_paired_boot_ci(d_vhse, cid, n_boot=n_boot_ci, seed=seed + 1),
        "dPLL_unif_vs_null": cluster_paired_boot_ci(d_unif, cid, n_boot=n_boot_ci, seed=seed + 2),
        "dPLL_cell361_vs_null": cluster_paired_boot_ci(d_cell, cid, n_boot=n_boot_ci, seed=seed + 3),
        "dPLL_unif_minus_cell361": cluster_paired_boot_ci(pll_unif - pll_cell, cid, n_boot=n_boot_ci, seed=seed + 4),
    }


def _eval_joint_mixk_logp(model: Dict, X: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Evaluate (log_P1, log_P0) on new X under fitted M_mixK_varPi."""
    N, L = X.shape
    K = model["K"]
    S_x = _build_sparse_onehot(X)
    log_pwms_2d = np.log(np.maximum(model["pwms"], 1e-30)).transpose(1, 2, 0).reshape(L * 20, K)
    log_comp = S_x @ log_pwms_2d
    log_P1 = logsumexp(log_comp + np.log(np.maximum(model["pi1"], 1e-30))[None, :], axis=1)
    log_P0 = logsumexp(log_comp + np.log(np.maximum(model["pi0"], 1e-30))[None, :], axis=1)
    return log_P1, log_P0


def _build_pairwise_vhse_matrix(X: np.ndarray, tables: List[np.ndarray]) -> np.ndarray:
    N, L = X.shape
    cols = []
    for i, j in combinations(range(L), 2):
        Bi, Bj = tables[i], tables[j]
        if Bi.shape[1] == 0 or Bj.shape[1] == 0:
            continue
        Hij = (Bi[X[:, i]][:, :, None] * Bj[X[:, j]][:, None, :]).reshape(N, Bi.shape[1] * Bj.shape[1])
        cols.append(Hij)
    return np.hstack(cols) if cols else np.zeros((N, 0), dtype=np.float64)


def _build_pairwise_cell_train_val(
    X_tr: np.ndarray,
    X_va: np.ndarray,
    min_count: int = 8,
) -> Tuple[sparse.csr_matrix, sparse.csr_matrix]:
    """Build train-centered sparse one-hot pairwise matrix on active non-ref cells."""
    N_tr, L = X_tr.shape
    N_va = len(X_va)
    refs = [int(np.argmax(np.bincount(X_tr[:, l], minlength=20))) for l in range(L)]

    tr_rows, tr_cols, tr_data = [], [], []
    va_rows, va_cols, va_data = [], [], []
    col_ptr = 0
    for i, j in combinations(range(L), 2):
        ri, rj = refs[i], refs[j]
        c_tr = X_tr[:, i].astype(np.int64) * 20 + X_tr[:, j].astype(np.int64)
        c_va = X_va[:, i].astype(np.int64) * 20 + X_va[:, j].astype(np.int64)
        cnt = np.bincount(c_tr, minlength=400)
        act = np.flatnonzero(cnt >= min_count)
        for code in act:
            a, b = int(code // 20), int(code % 20)
            if a == ri or b == rj:
                continue
            hit_tr = np.flatnonzero(c_tr == code)
            hit_va = np.flatnonzero(c_va == code)
            tr_rows.append(hit_tr)
            tr_cols.append(np.full(len(hit_tr), col_ptr, dtype=np.int32))
            tr_data.append(np.ones(len(hit_tr), dtype=np.float64))
            if len(hit_va) > 0:
                va_rows.append(hit_va)
                va_cols.append(np.full(len(hit_va), col_ptr, dtype=np.int32))
                va_data.append(np.ones(len(hit_va), dtype=np.float64))
            col_ptr += 1

    if col_ptr == 0:
        return sparse.csr_matrix((N_tr, 0)), sparse.csr_matrix((N_va, 0))
    S_tr = sparse.csr_matrix((np.concatenate(tr_data), (np.concatenate(tr_rows), np.concatenate(tr_cols))), shape=(N_tr, col_ptr))
    if va_rows:
        S_va = sparse.csr_matrix((np.concatenate(va_data), (np.concatenate(va_rows), np.concatenate(va_cols))), shape=(N_va, col_ptr))
    else:
        S_va = sparse.csr_matrix((N_va, col_ptr))
    return S_tr, S_va


def _fit_ridge_logistic_dual_or_dense(
    Z_null_tr: np.ndarray,
    F_tr: np.ndarray,
    y_tr: np.ndarray,
    off_tr: np.ndarray,
    Z_null_va: np.ndarray,
    F_va: np.ndarray,
    off_va: np.ndarray,
    ridge_null: float,
    l2_f: float,
    max_iter: int = 45,
) -> np.ndarray:
    """Fit logistic regression with unpenalized/lightly penalized null + heavily penalized F."""
    _, Pn = Z_null_tr.shape
    Pf = F_tr.shape[1]
    if Pf == 0:
        b, _, _ = _fit_logistic_with_offset(Z_null_tr, y_tr, off_tr, ridge=ridge_null)
        return Z_null_va @ b + off_va

    from sklearn.linear_model import LogisticRegression
    # Fast L-BFGS on [Z_null, F] via custom scipy minimize with exact Hessian-free gradient
    N = len(y_tr)
    y_f = y_tr.astype(np.float64)
    reg_n = np.full(Pn, ridge_null, dtype=np.float64)
    reg_n[0] = 0.0

    def obj_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        bn = theta[:Pn]
        bf = theta[Pn:]
        eta = np.clip(off_tr + Z_null_tr @ bn + F_tr @ bf, -25.0, 25.0)
        q = expit(eta)
        # log(1 + exp(eta)) - y*eta
        nll = float(np.sum(np.logaddexp(0.0, eta) - y_f * eta))
        reg = 0.5 * float(np.sum(reg_n * bn * bn)) + 0.5 * l2_f * float(np.sum(bf * bf))
        r = q - y_f
        gb_n = Z_null_tr.T @ r + reg_n * bn
        gb_f = F_tr.T @ r + l2_f * bf
        return nll + reg, np.concatenate([gb_n, gb_f])

    th0 = np.zeros(Pn + Pf, dtype=np.float64)
    th0[0] = float(np.log(max(y_f.mean(), 1e-4) / max(1.0 - y_f.mean(), 1e-4)))
    res = scipy.optimize.minimize(obj_grad, th0, jac=True, method="L-BFGS-B", options={"maxiter": max_iter, "ftol": 1e-9})
    bn, bf = res.x[:Pn], res.x[Pn:]
    return off_va + Z_null_va @ bn + F_va @ bf


def eval_two_arm_dd_cv(
    X: np.ndarray,
    y: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    K: int = 2,
    include_arm_1d: bool = True,
    control_ms_comp: bool = False,
    n_folds: int = 5,
    l2_grid: Tuple[float, ...] = (20.0, 80.0, 320.0, 1280.0, 10000.0),
    n_boot_ci: int = 500,
    seed: int = 0,
) -> Dict:
    """Cluster-disjoint K-fold CV Bernoulli LL double barrier for two-arm dd above M_mixK_varPi."""
    if control_ms_comp:
        keep_nc = ~np.any(X == IDX_C, axis=1)
        X = X[keep_nc]
        y = y[keep_nc]
        if cluster_ids is not None:
            cluster_ids = cluster_ids[keep_nc]

    N, L = X.shape
    cid, C = _cluster_indices(cluster_ids, N)
    obs_fold = _make_cluster_folds(cid, C, n_folds, seed)
    y_f = y.astype(np.float64)

    ll_null = np.zeros(N, dtype=np.float64)
    ll_vhse = np.zeros(N, dtype=np.float64)
    ll_unif = np.zeros(N, dtype=np.float64)
    ll_cell = np.zeros(N, dtype=np.float64)

    for f in range(n_folds):
        tr, va = obs_fold != f, obs_fold == f
        X_tr, X_va = X[tr], X[va]
        y_tr, y_va = y_f[tr], y_f[va]
        cid_tr, C_tr = _cluster_indices(cid[tr], len(X_tr))
        inner_fold = _make_cluster_folds(cid_tr, C_tr, 3, seed + 700 + f)

        mod_tr = fit_joint_mixk_varpi_em(X_tr, y_tr, K=K, n_starts=3 if K > 1 else 1, seed=seed + 100 * K + f)
        lp1_tr, lp0_tr = mod_tr["log_P1"], mod_tr["log_P0"]
        lp1_va, lp0_va = _eval_joint_mixk_logp(mod_tr, X_va)
        off_raw_tr = lp1_tr - lp0_tr
        off_raw_va = lp1_va - lp0_va

        # Build null covariate blocks strictly from tr stats
        z_tr_blocks = [np.ones((len(X_tr), 1), dtype=np.float64)]
        z_va_blocks = [np.ones((len(X_va), 1), dtype=np.float64)]
        if control_ms_comp:
            z_tr_blocks.append(off_raw_tr[:, None])
            z_va_blocks.append(off_raw_va[:, None])
            off_fix_tr = np.zeros(len(X_tr), dtype=np.float64)
            off_fix_va = np.zeros(len(X_va), dtype=np.float64)
        else:
            off_fix_tr = off_raw_tr
            off_fix_va = off_raw_va

        if include_arm_1d:
            for l in range(L):
                cnt = np.bincount(X_tr[:, l], minlength=20)
                ref = int(np.argmax(cnt))
                for a in range(20):
                    if a == ref or cnt[a] < 15:
                        continue
                    ct = (X_tr[:, l] == a).astype(np.float64)
                    mu_t = ct.mean()
                    z_tr_blocks.append((ct - mu_t)[:, None])
                    z_va_blocks.append(((X_va[:, l] == a).astype(np.float64) - mu_t)[:, None])

        if control_ms_comp:
            # Compute MS flyability hinges strictly using tr quantiles & centering
            def _ms_cov(X_sub: np.ndarray, ref_stats: Optional[Dict] = None):
                qn = AA_CHARGE[X_sub].sum(axis=1)
                gr = AA_HYDRO[X_sub].sum(axis=1)
                if ref_stats is None:
                    ref_stats = {"qm": float(qn.mean()), "gm": float(gr.mean())}
                    qc = qn - ref_stats["qm"]
                    gc = gr - ref_stats["gm"]
                    q2, g2 = qc * qc, gc * gc
                    ref_stats["kq"] = make_quantile_knots(q2, 7)
                    ref_stats["kg"] = make_quantile_knots(g2, 7)
                    ref_stats["kqg"] = make_quantile_knots(q2 + g2, 8)
                else:
                    qc = qn - ref_stats["qm"]
                    gc = gr - ref_stats["gm"]
                    q2, g2 = qc * qc, gc * gc
                Z = np.column_stack([
                    qc, gc, q2, g2,
                    eval_hinge_basis(q2, ref_stats["kq"]),
                    eval_hinge_basis(g2, ref_stats["kg"]),
                    eval_hinge_basis(q2 + g2, ref_stats["kqg"]),
                    q2 * g2,
                ])
                if "zm" not in ref_stats:
                    ref_stats["zm"] = Z.mean(axis=0, keepdims=True)
                    sd = Z.std(axis=0, keepdims=True)
                    ref_stats["zsd"] = np.where(sd > 1e-8, sd, 1.0)
                return (Z - ref_stats["zm"]) / ref_stats["zsd"], ref_stats

            ms_tr, ms_st = _ms_cov(X_tr)
            ms_va, _ = _ms_cov(X_va, ms_st)
            z_tr_blocks.append(ms_tr)
            z_va_blocks.append(ms_va)

        Z_tr = np.hstack(z_tr_blocks)
        Z_va = np.hstack(z_va_blocks)
        ridge_n = 1.0 if include_arm_1d else 1e-2

        bn, qn_tr, _ = _fit_logistic_with_offset(Z_tr, y_tr, off_fix_tr, ridge=ridge_n)
        eta_n_va = np.clip(Z_va @ bn + off_fix_va, -25.0, 25.0)
        ll_null[va] = y_va * eta_n_va - np.logaddexp(0.0, eta_n_va)

        # Pairwise VHSE features strictly weighted/centered on tr
        tables_tr = fit_site_harmonic_tables(X_tr, weights=np.maximum(qn_tr * (1.0 - qn_tr), 1e-8))
        Fv_tr = _build_pairwise_vhse_matrix(X_tr, tables_tr)
        Fv_va = _build_pairwise_vhse_matrix(X_va, tables_tr)
        if Fv_tr.shape[1] > 0:
            mu_fv = Fv_tr.mean(axis=0, keepdims=True)
            Fv_tr -= mu_fv
            Fv_va -= mu_fv

        # Inner CV for VHSE
        best_l2_v, best_val_v = l2_grid[0], -np.inf
        for l2 in l2_grid:
            ll_in = 0.0
            for kf in range(3):
                itr, iva = inner_fold != kf, inner_fold == kf
                eta = np.clip(_fit_ridge_logistic_dual_or_dense(
                    Z_tr[itr], Fv_tr[itr], y_tr[itr], off_fix_tr[itr],
                    Z_tr[iva], Fv_tr[iva], off_fix_tr[iva], ridge_n, l2, max_iter=35
                ), -25.0, 25.0)
                ll_in += float(np.sum(y_tr[iva] * eta - np.logaddexp(0.0, eta)))
            if ll_in > best_val_v:
                best_val_v, best_l2_v = ll_in, l2
        eta_v = np.clip(_fit_ridge_logistic_dual_or_dense(
            Z_tr, Fv_tr, y_tr, off_fix_tr, Z_va, Fv_va, off_fix_va, ridge_n, best_l2_v, max_iter=50
        ), -25.0, 25.0)
        ll_vhse[va] = y_va * eta_v - np.logaddexp(0.0, eta_v)

        # Sparse one-hot 361-Cell matrix
        S_tr, S_va = _build_pairwise_cell_train_val(X_tr, X_va, min_count=10)
        Fc_tr = S_tr.toarray()
        Fc_va = S_va.toarray()
        if Fc_tr.shape[1] > 0:
            mu_fc = Fc_tr.mean(axis=0, keepdims=True)
            Fc_tr -= mu_fc
            Fc_va -= mu_fc

            def _select_dd_top_cells(Z_s, Fv_s, y_s, off_s, Fc_s, cid_s, C_s):
                eta_v_s = np.clip(_fit_ridge_logistic_dual_or_dense(
                    Z_s, Fv_s, y_s, off_s, Z_s, Fv_s, off_s, ridge_n, best_l2_v, max_iter=40
                ), -25.0, 25.0)
                r_v_s = y_s - expit(eta_v_s)
                cl_s = np.zeros((C_s, Fc_s.shape[1]), dtype=np.float64)
                np.add.at(cl_s, cid_s, Fc_s * r_v_s[:, None])
                s_tot = cl_s.sum(axis=0)
                v_cl = np.sum(cl_s * cl_s, axis=0) * (float(C_s) / max(C_s - 1, 1))
                z2_cells = (s_tot * s_tot) / (v_cl + 1.0)
                top_c = np.flatnonzero(z2_cells > 5.5)
                if len(top_c) > 15:
                    top_c = top_c[np.argsort(z2_cells[top_c])[-15:]]
                return top_c

            # Unbiased inner-CV comparison: select top_cells strictly inside each inner itr fold
            inner_unif = []
            any_inner_cells = False
            for kf in range(3):
                itr, iva = inner_fold != kf, inner_fold == kf
                cid_in, C_in = _cluster_indices(cid_tr[itr], int(np.sum(itr)))
                tc_in = _select_dd_top_cells(
                    Z_tr[itr], Fv_tr[itr], y_tr[itr], off_fix_tr[itr], Fc_tr[itr], cid_in, C_in
                )
                if len(tc_in) > 0:
                    any_inner_cells = True
                    Fu_in_tr = np.hstack([Fv_tr[itr], Fc_tr[itr][:, tc_in]])
                    Fu_in_va = np.hstack([Fv_tr[iva], Fc_tr[iva][:, tc_in]])
                else:
                    Fu_in_tr = Fv_tr[itr]
                    Fu_in_va = Fv_tr[iva]
                inner_unif.append((itr, iva, Fu_in_tr, Fu_in_va))

            if any_inner_cells:
                best_l2_u, best_val_u = l2_grid[0], -np.inf
                for l2 in l2_grid:
                    ll_in = 0.0
                    for itr, iva, Fu_in_tr, Fu_in_va in inner_unif:
                        eta = np.clip(_fit_ridge_logistic_dual_or_dense(
                            Z_tr[itr], Fu_in_tr, y_tr[itr], off_fix_tr[itr],
                            Z_tr[iva], Fu_in_va, off_fix_tr[iva], ridge_n, l2, max_iter=35
                        ), -25.0, 25.0)
                        ll_in += float(np.sum(y_tr[iva] * eta - np.logaddexp(0.0, eta)))
                    if ll_in > best_val_u:
                        best_val_u, best_l2_u = ll_in, l2
                if best_val_u > best_val_v + 1e-3:
                    top_cells = _select_dd_top_cells(Z_tr, Fv_tr, y_tr, off_fix_tr, Fc_tr, cid_tr, C_tr)
                    if len(top_cells) > 0:
                        Fu_tr = np.hstack([Fv_tr, Fc_tr[:, top_cells]])
                        Fu_va = np.hstack([Fv_va, Fc_va[:, top_cells]])
                        eta_u = np.clip(_fit_ridge_logistic_dual_or_dense(
                            Z_tr, Fu_tr, y_tr, off_fix_tr, Z_va, Fu_va, off_fix_va, ridge_n, best_l2_u, max_iter=50
                        ), -25.0, 25.0)
                        ll_unif[va] = y_va * eta_u - np.logaddexp(0.0, eta_u)
                    else:
                        ll_unif[va] = ll_vhse[va]
                else:
                    ll_unif[va] = ll_vhse[va]
            else:
                ll_unif[va] = ll_vhse[va]

            best_l2_c, best_val_c = l2_grid[-1], -np.inf
            for l2 in l2_grid:
                ll_in = 0.0
                for kf in range(3):
                    itr, iva = inner_fold != kf, inner_fold == kf
                    eta = np.clip(_fit_ridge_logistic_dual_or_dense(
                        Z_tr[itr], Fc_tr[itr], y_tr[itr], off_fix_tr[itr],
                        Z_tr[iva], Fc_tr[iva], off_fix_tr[iva], ridge_n, l2, max_iter=35
                    ), -25.0, 25.0)
                    ll_in += float(np.sum(y_tr[iva] * eta - np.logaddexp(0.0, eta)))
                if ll_in > best_val_c:
                    best_val_c, best_l2_c = ll_in, l2
            eta_c = np.clip(_fit_ridge_logistic_dual_or_dense(
                Z_tr, Fc_tr, y_tr, off_fix_tr, Z_va, Fc_va, off_fix_va, ridge_n, best_l2_c, max_iter=50
            ), -25.0, 25.0)
            ll_cell[va] = y_va * eta_c - np.logaddexp(0.0, eta_c)
        else:
            ll_unif[va] = ll_vhse[va]
            ll_cell[va] = ll_null[va]

    return {
        "K": int(K),
        "N": int(N),
        "C": int(C),
        "control_ms_comp": bool(control_ms_comp),
        "mean_ll_null": float(ll_null.mean()),
        "mean_ll_vhse": float(ll_vhse.mean()),
        "mean_ll_unif": float(ll_unif.mean()),
        "mean_ll_cell361": float(ll_cell.mean()),
        "dLL_vhse_vs_null": cluster_paired_boot_ci(ll_vhse - ll_null, cid, n_boot=n_boot_ci, seed=seed + 11),
        "dLL_unif_vs_null": cluster_paired_boot_ci(ll_unif - ll_null, cid, n_boot=n_boot_ci, seed=seed + 12),
        "dLL_cell361_vs_null": cluster_paired_boot_ci(ll_cell - ll_null, cid, n_boot=n_boot_ci, seed=seed + 13),
        "dLL_unif_minus_cell361": cluster_paired_boot_ci(ll_unif - ll_cell, cid, n_boot=n_boot_ci, seed=seed + 14),
    }


def _fit_ridge_dense_inner_cv(
    F_tr: np.ndarray,
    r_tr: np.ndarray,
    F_va: np.ndarray,
    inner_fold: np.ndarray,
    l2_grid: Tuple[float, ...],
) -> Tuple[np.ndarray, float, float]:
    """Closed-form Cholesky ridge regression with strictly fold-isolated 3-fold inner cluster-CV."""
    if F_tr.shape[1] == 0:
        pred_zero = np.full(len(F_va), float(r_tr.mean()), dtype=np.float64)
        return pred_zero, 0.0, -np.inf
    best_l2 = l2_grid[0]
    best_mse = np.inf
    K_in = int(inner_fold.max()) + 1
    P = F_tr.shape[1]
    eye_P = np.eye(P, dtype=np.float64)
    # Precompute fold-isolated centered Gram matrices and RHS (never touching iva means)
    grams, rhs, f_means, r_means = [], [], [], []
    for kf in range(K_in):
        itr = inner_fold != kf
        mu_f_in = F_tr[itr].mean(axis=0, keepdims=True)
        mu_r_in = float(r_tr[itr].mean())
        Ft = F_tr[itr] - mu_f_in
        rt = r_tr[itr] - mu_r_in
        grams.append(Ft.T @ Ft)
        rhs.append(Ft.T @ rt)
        f_means.append(mu_f_in)
        r_means.append(mu_r_in)
    for l2 in l2_grid:
        se = 0.0
        for kf in range(K_in):
            iva = inner_fold == kf
            w = scipy.linalg.solve(grams[kf] + l2 * eye_P, rhs[kf], assume_a="pos")
            pred_in = r_means[kf] + (F_tr[iva] - f_means[kf]) @ w
            diff = r_tr[iva] - pred_in
            se += float(np.sum(diff * diff))
        if se < best_mse:
            best_mse = se
            best_l2 = l2
    mu_f_full = F_tr.mean(axis=0, keepdims=True)
    mu_r_full = float(r_tr.mean())
    Fc_full = F_tr - mu_f_full
    w_full = scipy.linalg.solve(Fc_full.T @ Fc_full + best_l2 * eye_P, Fc_full.T @ (r_tr - mu_r_full), assume_a="pos")
    return mu_r_full + (F_va - mu_f_full) @ w_full, float(best_l2), -best_mse


def _eval_unif_continuous_cv(
    Fv_tr: np.ndarray,
    r_tr: np.ndarray,
    Fv_va: np.ndarray,
    S_tr: sparse.csr_matrix,
    S_va: sparse.csr_matrix,
    cid_tr: np.ndarray,
    C_tr: int,
    inner_fold: np.ndarray,
    l2_grid: Tuple[float, ...],
    best_l2_v: float,
    neg_mse_v: float,
    p_vh_va: np.ndarray,
    l2_lock_grid: Tuple[float, ...] = (1.0, 4.0, 16.0, 64.0, 256.0),
) -> np.ndarray:
    """Unbiased inner-CV selection and decoupled two-block ridge prediction for SIM/dd + WEFT_Unified."""
    if S_tr.shape[1] == 0:
        return p_vh_va

    def _select_top_cells(Fv_s: np.ndarray, r_s: np.ndarray, S_s: sparse.csr_matrix, cid_s: np.ndarray, C_s: int) -> np.ndarray:
        mu_f = Fv_s.mean(axis=0, keepdims=True) if Fv_s.shape[1] > 0 else np.zeros((1, 0), dtype=np.float64)
        mu_r = float(r_s.mean())
        Fc = Fv_s - mu_f
        rc = r_s - mu_r
        if Fc.shape[1] > 0:
            w_vh = scipy.linalg.solve(Fc.T @ Fc + best_l2_v * np.eye(Fc.shape[1]), Fc.T @ rc, assume_a="pos")
            r_after = rc - Fc @ w_vh
        else:
            r_after = rc
        S_agg = sparse.csr_matrix((np.ones(len(r_s)), (cid_s, np.arange(len(r_s)))), shape=(C_s, len(r_s)))
        cl_s = (S_agg @ S_s.multiply(r_after[:, None])).toarray()
        s_tot = cl_s.sum(axis=0)
        v_cl = np.sum(cl_s * cl_s, axis=0) * (float(C_s) / max(C_s - 1, 1))
        n_cl_pos = np.asarray(((S_agg @ S_s) > 0).sum(axis=0)).ravel()
        z2_cells = np.where(n_cl_pos >= 12, (s_tot * s_tot) / (v_cl + 1e-6), 0.0)
        top_c = np.flatnonzero(z2_cells > 6.5)
        if len(top_c) > 80:
            top_c = top_c[np.argsort(z2_cells[top_c])[-80:]]
        return top_c

    K_in = int(inner_fold.max()) + 1
    P_v = Fv_tr.shape[1]
    inner_pre = []
    any_cells = False
    for kf in range(K_in):
        itr, iva = inner_fold != kf, inner_fold == kf
        cid_in, C_in = _cluster_indices(cid_tr[itr], int(np.sum(itr)))
        tc_in = _select_top_cells(Fv_tr[itr], r_tr[itr], S_tr[itr], cid_in, C_in)
        P_l = len(tc_in)
        if P_l > 0:
            any_cells = True
            S_in_tr = S_tr[itr][:, tc_in].toarray()
            S_in_va = S_tr[iva][:, tc_in].toarray()
            Fu_in_tr = np.hstack([Fv_tr[itr], S_in_tr])
            Fu_in_va = np.hstack([Fv_tr[iva], S_in_va])
        else:
            Fu_in_tr = Fv_tr[itr]
            Fu_in_va = Fv_tr[iva]
        mu_f_in = Fu_in_tr.mean(axis=0, keepdims=True)
        mu_r_in = float(r_tr[itr].mean())
        Ft = Fu_in_tr - mu_f_in
        rt = r_tr[itr] - mu_r_in
        inner_pre.append((Ft.T @ Ft, Ft.T @ rt, Fu_in_va - mu_f_in, r_tr[iva] - mu_r_in, P_l))

    if not any_cells:
        return p_vh_va

    lv_cands = [best_l2_v]
    lv_up = min(best_l2_v * 3.0, l2_grid[-1])
    if lv_up > best_l2_v * 1.1:
        lv_cands.append(lv_up)

    best_lv_u, best_ll_u = best_l2_v, l2_lock_grid[0]
    best_mse_u = np.inf
    for lv in lv_cands:
        for ll in l2_lock_grid:
            se = 0.0
            for G_in, rhs_in, F_iva_c, r_iva_c, P_l in inner_pre:
                P_in = G_in.shape[0]
                if P_in == 0:
                    diff = r_iva_c
                else:
                    reg = np.empty(P_in, dtype=np.float64)
                    reg[:P_v] = lv
                    reg[P_v:] = ll
                    w_in = scipy.linalg.solve(G_in + np.diag(reg), rhs_in, assume_a="pos")
                    diff = r_iva_c - F_iva_c @ w_in
                se += float(np.sum(diff * diff))
            if se < best_mse_u:
                best_mse_u = se
                best_lv_u, best_ll_u = lv, ll

    if -best_mse_u <= neg_mse_v:
        return p_vh_va

    top_cells = _select_top_cells(Fv_tr, r_tr, S_tr, cid_tr, C_tr)
    P_l_full = len(top_cells)
    if P_l_full == 0:
        return p_vh_va
    Fu_tr = np.hstack([Fv_tr, S_tr[:, top_cells].toarray()])
    Fu_va = np.hstack([Fv_va, S_va[:, top_cells].toarray()])
    mu_f = Fu_tr.mean(axis=0, keepdims=True)
    mu_r = float(r_tr.mean())
    Fc = Fu_tr - mu_f
    reg_full = np.empty(Fc.shape[1], dtype=np.float64)
    reg_full[:P_v] = best_lv_u
    reg_full[P_v:] = best_ll_u
    w_u = scipy.linalg.solve(Fc.T @ Fc + np.diag(reg_full), Fc.T @ (r_tr - mu_r), assume_a="pos")
    return mu_r + (Fu_va - mu_f) @ w_u


def _fit_ridge_sparse_inner_cv(
    S_tr: sparse.csr_matrix,
    r_tr: np.ndarray,
    S_va: sparse.csr_matrix,
    inner_fold: np.ndarray,
    l2_grid: Tuple[float, ...],
) -> Tuple[np.ndarray, float, float]:
    """Fast sparse Ridge regression with inner cluster-CV alpha selection."""
    if S_tr.shape[1] == 0:
        return np.full(S_va.shape[0], float(r_tr.mean()), dtype=np.float64), 0.0, -np.inf
    from sklearn.linear_model import Ridge

    K_in = int(inner_fold.max()) + 1
    best_l2 = l2_grid[0]
    best_mse = np.inf
    for l2 in l2_grid:
        se = 0.0
        for kf in range(K_in):
            itr, iva = inner_fold != kf, inner_fold == kf
            mod = Ridge(alpha=l2, fit_intercept=True, solver="lsqr", tol=1e-4)
            mod.fit(S_tr[itr], r_tr[itr])
            diff = r_tr[iva] - mod.predict(S_tr[iva])
            se += float(np.sum(diff * diff))
        if se < best_mse:
            best_mse = se
            best_l2 = l2
    mod = Ridge(alpha=best_l2, fit_intercept=True, solver="lsqr", tol=1e-4)
    mod.fit(S_tr, r_tr)
    return mod.predict(S_va), float(best_l2), -best_mse


def _cluster_icc(resid: np.ndarray, cid: np.ndarray, C: int) -> float:
    """One-way random-effects intra-cluster correlation ICC(1) for unbalanced clusters."""
    N = len(resid)
    if C <= 1 or N <= C:
        return 0.0
    n_c = np.bincount(cid, minlength=C).astype(np.float64)
    mu = float(resid.mean())
    s_c = np.bincount(cid, weights=resid - mu, minlength=C)
    ss_tot = float(np.sum((resid - mu) ** 2))
    ss_b = float(np.sum((s_c * s_c) / np.maximum(n_c, 1.0)))
    ss_w = max(ss_tot - ss_b, 0.0)
    ms_b = ss_b / max(C - 1, 1)
    ms_w = ss_w / max(N - C, 1)
    k0 = (N - float(np.sum(n_c * n_c)) / float(N)) / max(C - 1, 1)
    if k0 <= 1e-8:
        return 0.0
    icc = (ms_b - ms_w) / max(ms_b + (k0 - 1.0) * ms_w, 1e-12)
    return float(max(0.0, icc))


def eval_continuous_sim_cv(
    X: np.ndarray,
    y: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    n_folds: int = 5,
    l2_grid: Tuple[float, ...] = (30.0, 150.0, 600.0, 2500.0, 10000.0, 50000.0, 250000.0, 1e9),
    n_boot_ci: int = 500,
    seed: int = 0,
    Z_extra: Optional[np.ndarray] = None,
    sim_n_knots: int = 20,
    sim_max_iter: int = 10,
    ols_pair_l2_grid: Optional[Tuple[float, ...]] = None,
) -> Dict:
    """Cluster-disjoint K-fold CV R^2 comparing OLS vs Monotone-SIM and pairwise WEFT vs 361-Cell."""
    N, L = X.shape
    y = np.asarray(y, dtype=np.float64)
    has_ext = Z_extra is not None and Z_extra.shape[1] > 0
    Z_ext = np.asarray(Z_extra, dtype=np.float64) if has_ext else np.zeros((N, 0), dtype=np.float64)
    cid, C = _cluster_indices(cluster_ids, N)
    obs_fold = _make_cluster_folds(cid, C, n_folds, seed)

    pred_ols_1d = np.zeros(N, dtype=np.float64)
    pred_ols_pair = np.zeros(N, dtype=np.float64)
    pred_sim_1d = np.zeros(N, dtype=np.float64)
    pred_sim_vhse = np.zeros(N, dtype=np.float64)
    pred_sim_unif = np.zeros(N, dtype=np.float64)
    pred_sim_cell = np.zeros(N, dtype=np.float64)

    for f in range(n_folds):
        tr, va = obs_fold != f, obs_fold == f
        X_tr, X_va = X[tr], X[va]
        y_tr, y_va = y[tr], y[va]
        cid_tr, C_tr = _cluster_indices(cid[tr], len(X_tr))
        inner_fold = _make_cluster_folds(cid_tr, C_tr, 3, seed + 900 + f)

        # Build 1D additive one-hot design strictly from tr reference AA
        z_tr_l, z_va_l = [], []
        for l in range(L):
            cnt = np.bincount(X_tr[:, l], minlength=20)
            ref = int(np.argmax(cnt))
            for a in range(20):
                if a == ref or cnt[a] < 15:
                    continue
                ct = (X_tr[:, l] == a).astype(np.float64)
                mu_t = ct.mean()
                z_tr_l.append((ct - mu_t)[:, None])
                z_va_l.append(((X_va[:, l] == a).astype(np.float64) - mu_t)[:, None])
        Z1_tr = np.hstack(z_tr_l) if z_tr_l else np.zeros((len(X_tr), 0))
        Z1_va = np.hstack(z_va_l) if z_va_l else np.zeros((len(X_va), 0))
        if has_ext:
            mu_e = Z_ext[tr].mean(axis=0, keepdims=True)
            sd_e = np.where(Z_ext[tr].std(axis=0, keepdims=True) > 1e-8, Z_ext[tr].std(axis=0, keepdims=True), 1.0)
            Z1_tr = np.hstack([Z1_tr, (Z_ext[tr] - mu_e) / sd_e])
            Z1_va = np.hstack([Z1_va, (Z_ext[va] - mu_e) / sd_e])

        # 1. OLS_1D
        from sklearn.linear_model import Ridge
        ols1 = Ridge(alpha=5.0, fit_intercept=True).fit(Z1_tr, y_tr) if Z1_tr.shape[1] > 0 else None
        p_o1_tr = ols1.predict(Z1_tr) if ols1 is not None else np.full(len(X_tr), float(y_tr.mean()))
        p_o1_va = ols1.predict(Z1_va) if ols1 is not None else np.full(len(X_va), float(y_tr.mean()))
        pred_ols_1d[va] = p_o1_va

        # Sparse cell pairwise features strictly from tr
        S_tr, S_va = _build_pairwise_cell_train_val(X_tr, X_va, min_count=10)

        # 2. OLS_1D + OLS_Pairwise (ridge on OLS residuals)
        op_grid = ols_pair_l2_grid if ols_pair_l2_grid is not None else (0.5, 2.0, 10.0, 50.0, 250.0, 1000.0, 5000.0, 25000.0, 1e9)
        p_op_va, _, _ = _fit_ridge_sparse_inner_cv(S_tr, y_tr - p_o1_tr, S_va, inner_fold, op_grid)
        pred_ols_pair[va] = p_o1_va + p_op_va

        # 3. Monotone-SIM 1D
        sim_m = fit_monotone_sim(Z1_tr, y_tr, n_knots=sim_n_knots, max_iter=sim_max_iter, ridge_init=8.0, cluster_ids=cid_tr)
        _, p_s1_tr, _, _ = predict_monotone_sim(sim_m, Z1_tr)
        _, p_s1_va, _, _ = predict_monotone_sim(sim_m, Z1_va)
        pred_sim_1d[va] = p_s1_va
        r_tr = y_tr - p_s1_tr

        # 4. SIM_1D + WEFT_VHSE
        tables_tr = fit_site_harmonic_tables(X_tr)
        Fv_tr = _build_pairwise_vhse_matrix(X_tr, tables_tr)
        Fv_va = _build_pairwise_vhse_matrix(X_va, tables_tr)
        if Fv_tr.shape[1] > 0:
            mu_fv = Fv_tr.mean(axis=0, keepdims=True)
            Fv_tr -= mu_fv
            Fv_va -= mu_fv
        p_vh_va, best_l2_v, neg_mse_v = _fit_ridge_dense_inner_cv(Fv_tr, r_tr, Fv_va, inner_fold, l2_grid)
        pred_sim_vhse[va] = p_s1_va + p_vh_va

        # 5. SIM_1D + WEFT_Unified (unbiased inner-CV B^perp lock selection)
        pred_sim_unif[va] = p_s1_va + _eval_unif_continuous_cv(
            Fv_tr, r_tr, Fv_va, S_tr, S_va, cid_tr, C_tr, inner_fold, l2_grid, best_l2_v, neg_mse_v, p_vh_va
        )

        # 6. SIM_1D + 361-Cell
        p_c_va, _, _ = _fit_ridge_sparse_inner_cv(S_tr, r_tr, S_va, inner_fold, l2_grid)
        pred_sim_cell[va] = p_s1_va + p_c_va

    var_y = float(np.var(y)) + 1e-12
    def _r2(p: np.ndarray) -> float:
        return float(1.0 - np.mean((y - p) ** 2) / var_y)

    e_s1 = (y - pred_sim_1d) ** 2
    e_vh = (y - pred_sim_vhse) ** 2
    e_un = (y - pred_sim_unif) ** 2
    e_c3 = (y - pred_sim_cell) ** 2
    e_o1 = (y - pred_ols_1d) ** 2
    e_op = (y - pred_ols_pair) ** 2

    icc_sim = _cluster_icc(y - pred_sim_1d, cid, C)
    n_c = np.bincount(cid, minlength=C).astype(np.float64)
    deff_emp = 1.0 + icc_sim * ((float(np.sum(n_c * n_c)) / max(float(N), 1.0)) - 1.0)

    return {
        "N": int(N),
        "C": int(C),
        "emp_icc_sim1d": round(icc_sim, 5),
        "n_eff_emp_sim1d": round(float(N) / max(deff_emp, 1.0), 1),
        "r2_ols_1d": _r2(pred_ols_1d),
        "r2_ols_pair": _r2(pred_ols_pair),
        "dR2_ols_pair_vs_1d": cluster_paired_boot_ci((e_o1 - e_op) / var_y, cid, n_boot=n_boot_ci, seed=seed + 21),
        "r2_sim_1d": _r2(pred_sim_1d),
        "r2_sim_vhse": _r2(pred_sim_vhse),
        "r2_sim_unif": _r2(pred_sim_unif),
        "r2_sim_cell361": _r2(pred_sim_cell),
        "dR2_vhse_vs_sim1d": cluster_paired_boot_ci((e_s1 - e_vh) / var_y, cid, n_boot=n_boot_ci, seed=seed + 22),
        "dR2_unif_vs_sim1d": cluster_paired_boot_ci((e_s1 - e_un) / var_y, cid, n_boot=n_boot_ci, seed=seed + 23),
        "dR2_cell361_vs_sim1d": cluster_paired_boot_ci((e_s1 - e_c3) / var_y, cid, n_boot=n_boot_ci, seed=seed + 24),
        "dR2_unif_minus_cell361": cluster_paired_boot_ci((e_c3 - e_un) / var_y, cid, n_boot=n_boot_ci, seed=seed + 25),
        "boot_diff_sim_vs_olspair": cluster_paired_boot_ci((e_op - e_s1) / var_y, cid, n_boot=n_boot_ci, seed=seed + 26),
        "boot_diff_sim_vs_ols1d": cluster_paired_boot_ci((e_o1 - e_s1) / var_y, cid, n_boot=n_boot_ci, seed=seed + 27),
    }


def _fit_apply_sym_qmap(
    ya_tr: np.ndarray,
    yb_tr: np.ndarray,
    ya_ev: np.ndarray,
    yb_ev: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Fold-isolated symmetric quantile map onto shared average empirical marginal 0.5*(Q_a + Q_b)."""
    sa = np.sort(ya_tr)
    sb = np.sort(yb_tr)
    q_avg = 0.5 * (sa + sb)

    def _umap(s_arr: np.ndarray, q_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        u, idx, cnt = np.unique(s_arr, return_index=True, return_counts=True)
        return u, np.add.reduceat(q_arr, idx) / cnt

    ua, qa = _umap(sa, q_avg)
    ub, qb = _umap(sb, q_avg)
    return (
        np.interp(ya_tr, ua, qa),
        np.interp(yb_tr, ub, qb),
        np.interp(ya_ev, ua, qa),
        np.interp(yb_ev, ub, qb),
    )


def _fit_shared_pair_sim(
    Ztr: np.ndarray,
    ya_t: np.ndarray,
    yb_t: np.ndarray,
    Zva: np.ndarray,
    cid_loc_raw: np.ndarray,
    n_knots: int,
    max_iter: int,
    ridge_init: float = 8.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Fit both paired arms using ONE jointly selected regularization spec on an internal holdout inside tr."""
    N, P = Ztr.shape
    N_va = Zva.shape[0]
    if P == 0:
        ma, mb = float(ya_t.mean()), float(yb_t.mean())
        return (
            np.zeros(N_va, dtype=np.float64),
            np.full(N_va, ma, dtype=np.float64),
            np.zeros(N_va, dtype=np.float64),
            np.full(N, ma, dtype=np.float64),
            np.zeros(N_va, dtype=np.float64),
            np.full(N_va, mb, dtype=np.float64),
            np.zeros(N_va, dtype=np.float64),
            np.full(N, mb, dtype=np.float64),
        )

    cid_loc, C_loc = _cluster_indices(cid_loc_raw, N)
    if C_loc >= 5:
        in_f = _make_cluster_folds(cid_loc, C_loc, 5, seed=777)
        iva_i = in_f == 0
    else:
        iva_i = (np.arange(N) % 5) == 0
    itr_i = ~iva_i
    mu_i = Ztr[itr_i].mean(axis=0, keepdims=True)
    Zi_tr, Zi_va = Ztr[itr_i] - mu_i, Ztr[iva_i] - mu_i
    va_v = max(float(np.var(ya_t[iva_i])), 1e-8)
    vb_v = max(float(np.var(yb_t[iva_i])), 1e-8)

    best_sc = np.inf
    best_spec: Tuple = ("spline", 8.0, 1e-2, 0)
    lin_base = max(float(ridge_init), 1e-2)
    for lam_lin in (lin_base, 5.0 * lin_base):
        ba_l, mpa_l, c0a_l, c1a_l, _, _ = _fit_linear_monotone_ridge(Zi_tr, ya_t[itr_i], lam_lin)
        bb_l, mpb_l, c0b_l, c1b_l, _, _ = _fit_linear_monotone_ridge(Zi_tr, yb_t[itr_i], lam_lin)
        msea = float(np.mean((ya_t[iva_i] - (c0a_l + c1a_l * ((Zi_va @ ba_l) - mpa_l))) ** 2))
        mseb = float(np.mean((yb_t[iva_i] - (c0b_l + c1b_l * ((Zi_va @ bb_l) - mpb_l))) ** 2))
        sc = msea / va_v + mseb / vb_v
        if sc < best_sc:
            best_sc = sc
            best_spec = ("linear", lam_lin, 0.0, 0)

    for lam_b, sp_r in ((0.0, 0.0), (0.5, 1e-4), (8.0, 1e-2), (40.0, 5e-2)):
        _, _, _, _, _, _, _, _, bita, msea = _fit_sim_path(Zi_tr, ya_t[itr_i], n_knots, max_iter, lam_b, sp_r, Zi_va, ya_t[iva_i])
        _, _, _, _, _, _, _, _, bitb, mseb = _fit_sim_path(Zi_tr, yb_t[itr_i], n_knots, max_iter, lam_b, sp_r, Zi_va, yb_t[iva_i])
        sc = msea / va_v + mseb / vb_v
        if sc < best_sc:
            best_sc = sc
            best_spec = ("spline", lam_b, sp_r, int(round(0.5 * (bita + bitb))))

    if best_spec[0] == "linear":
        ba, mpa, c0a, c1a, _, yha_tr = _fit_linear_monotone_ridge(Ztr, ya_t, best_spec[1])
        bb, mpb, c0b, c1b, _, yhb_tr = _fit_linear_monotone_ridge(Ztr, yb_t, best_spec[1])
        pa = Zva @ ba - mpa
        yha = c0a + c1a * pa
        da = np.full(N_va, c1a, dtype=np.float64)
        pb = Zva @ bb - mpb
        yhb = c0b + c1b * pb
        db = np.full(N_va, c1b, dtype=np.float64)
    else:
        _, lam_b, sp_r, bit = best_spec
        ba, mpa, kna, c0a, cfa, _, yha_tr, _, _, _ = _fit_sim_path(Ztr, ya_t, n_knots, bit, lam_b, sp_r)
        bb, mpb, knb, c0b, cfb, _, yhb_tr, _, _, _ = _fit_sim_path(Ztr, yb_t, n_knots, bit, lam_b, sp_r)
        pa = Zva @ ba - mpa
        Ia, Ma = eval_ispline_basis(np.clip(pa, kna[0], kna[-1]), kna)
        yha = c0a + Ia @ cfa
        da = Ma @ cfa
        pb = Zva @ bb - mpb
        Ib, Mb = eval_ispline_basis(np.clip(pb, knb[0], knb[-1]), knb)
        yhb = c0b + Ib @ cfb
        db = Mb @ cfb
    return pa, yha, da, yha_tr, pb, yhb, db, yhb_tr


def scan_continuous_paired_dd(
    X: np.ndarray,
    y_a: np.ndarray,
    y_b: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    scale_mode: str = "sym_qmap",
    n_folds: int = 5,
    n_boot: int = 500,
    min_cell_clusters: int = 12,
    seed: int = 0,
    Z_extra: Optional[np.ndarray] = None,
    sim_n_knots: int = 20,
    sim_max_iter: int = 10,
    return_frame: bool = False,
) -> Dict:
    """Matched-pool continuous differential interaction (`dd`) between y_a and y_b on identical peptides."""
    if scale_mode not in {"sym_qmap", "raw", "zscore", "signal_sd"}:
        raise ValueError(f"Unsupported scale_mode={scale_mode!r}; expected 'sym_qmap', 'raw', 'zscore', or 'signal_sd'")
    N, L = X.shape
    y_a = np.asarray(y_a, dtype=np.float64)
    y_b = np.asarray(y_b, dtype=np.float64)
    has_ext = Z_extra is not None and Z_extra.shape[1] > 0
    if has_ext:
        Z_ext = np.asarray(Z_extra, dtype=np.float64)
        Z_ext_c = Z_ext - Z_ext.mean(axis=0, keepdims=True)
        sd_ext_g = np.where(Z_ext_c.std(axis=0, keepdims=True) > 1e-8, Z_ext_c.std(axis=0, keepdims=True), 1.0)
        Z_ext_c = Z_ext_c / sd_ext_g
    else:
        Z_ext = np.zeros((N, 0), dtype=np.float64)
        Z_ext_c = Z_ext
    cid, C = _cluster_indices(cluster_ids, N)
    obs_fold = _make_cluster_folds(cid, C, n_folds, seed)

    Z1 = encode_aa_additive_design(X, min_count=15)
    Zc = Z1 - Z1.mean(axis=0, keepdims=True)

    phi_a_oof = np.empty(N, dtype=np.float64)
    phi_b_oof = np.empty(N, dtype=np.float64)
    der_a_oof = np.empty(N, dtype=np.float64)
    der_b_oof = np.empty(N, dtype=np.float64)
    d_oof = np.empty(N, dtype=np.float64)

    for k in range(n_folds):
        tr, va = obs_fold != k, obs_fold == k
        mu_tr = Z1[tr].mean(axis=0, keepdims=True)
        Ztr = Z1[tr] - mu_tr
        Zva = Z1[va] - mu_tr
        if has_ext:
            mu_e = Z_ext[tr].mean(axis=0, keepdims=True)
            sd_e = np.where(Z_ext[tr].std(axis=0, keepdims=True) > 1e-8, Z_ext[tr].std(axis=0, keepdims=True), 1.0)
            Ztr = np.hstack([Ztr, (Z_ext[tr] - mu_e) / sd_e])
            Zva = np.hstack([Zva, (Z_ext[va] - mu_e) / sd_e])

        if scale_mode == "sym_qmap":
            ya_t, yb_t, ya_v, yb_v = _fit_apply_sym_qmap(y_a[tr], y_b[tr], y_a[va], y_b[va])
            pa, yha, da, _, pb, yhb, db, _ = _fit_shared_pair_sim(
                Ztr, ya_t, yb_t, Zva, cid[tr], sim_n_knots, sim_max_iter, 8.0
            )
            phi_a_oof[va], der_a_oof[va] = pa, da
            phi_b_oof[va], der_b_oof[va] = pb, db
            d_oof[va] = (ya_v - yha) - (yb_v - yhb)
        elif scale_mode == "signal_sd":
            pa, yha, da, yha_tr, pb, yhb, db, yhb_tr = _fit_shared_pair_sim(
                Ztr, y_a[tr], y_b[tr], Zva, cid[tr], sim_n_knots, sim_max_iter, 8.0
            )
            sa = max(float(np.std(yha_tr)), 0.1 * float(np.std(y_a[tr])), 1e-6)
            sb = max(float(np.std(yhb_tr)), 0.1 * float(np.std(y_b[tr])), 1e-6)
            phi_a_oof[va], der_a_oof[va] = pa, da / sa
            phi_b_oof[va], der_b_oof[va] = pb, db / sb
            d_oof[va] = (y_a[va] - yha) / sa - (y_b[va] - yhb) / sb
        else:
            sa = 1.0 if scale_mode == "raw" else max(float(np.std(y_a[tr])), 1e-6)
            sb = 1.0 if scale_mode == "raw" else max(float(np.std(y_b[tr])), 1e-6)
            pa, yha, da, _, pb, yhb, db, _ = _fit_shared_pair_sim(
                Ztr, y_a[tr] / sa, y_b[tr] / sb, Zva, cid[tr], sim_n_knots, sim_max_iter, 8.0
            )
            phi_a_oof[va], der_a_oof[va] = pa, da
            phi_b_oof[va], der_b_oof[va] = pb, db
            d_oof[va] = (y_a[va] / sa - yha) - (y_b[va] / sb - yhb)

    # Combined Neyman-orthogonal frame with inverse-variance weights on paired contrast residual
    r2_d = d_oof * d_oof
    med_r2 = float(np.median(r2_d)) + 1e-10
    Hd = np.column_stack([
        np.ones(N),
        eval_hinge_basis(phi_a_oof, make_quantile_knots(phi_a_oof, 8)),
        eval_hinge_basis(phi_b_oof, make_quantile_knots(phi_b_oof, 8)),
    ])
    reg = np.eye(Hd.shape[1]) * 5.0
    reg[0, 0] = 0.0
    v_c = np.linalg.solve(Hd.T @ Hd + reg, Hd.T @ np.log(r2_d + 0.05 * med_r2))
    sig_d = np.sqrt(np.maximum(np.exp(np.clip(Hd @ v_c, -20.0, 20.0)), 1e-8))
    inv_sig = 1.0 / sig_d
    med_w = float(np.median(inv_sig))
    psi = np.clip(inv_sig, 0.02 * med_w, 50.0 * med_w)

    da_cap = np.minimum(der_a_oof, np.quantile(der_a_oof, 0.99) + 1e-8)
    db_cap = np.minimum(der_b_oof, np.quantile(der_b_oof, 0.99) + 1e-8)
    fold_d = np.column_stack([(obs_fold == k).astype(np.float64) for k in range(1, n_folds)])
    u_blocks = [
        np.ones(N),
        fold_d,
        Zc,
        da_cap[:, None] * Zc,
        db_cap[:, None] * Zc,
        eval_hinge_basis(phi_a_oof, make_quantile_knots(phi_a_oof, max(18, sim_n_knots))),
        eval_hinge_basis(phi_b_oof, make_quantile_knots(phi_b_oof, max(18, sim_n_knots))),
    ]
    if has_ext:
        u_blocks.extend([Z_ext_c, da_cap[:, None] * Z_ext_c, db_cap[:, None] * Z_ext_c])
    U = np.column_stack(u_blocks)
    Q = fast_orthonormal_basis(psi[:, None] * U, rcond=1e-7)
    e_w = psi * d_oof
    e_raw = e_w - Q @ (Q.T @ e_w)

    scan_res = scan_continuous_sim(
        X,
        d_oof,
        cluster_ids=cluster_ids,
        stratified_sim=True,
        cluster_boot=True,
        n_folds=n_folds,
        n_boot=n_boot,
        min_cell_clusters=min_cell_clusters,
        seed=seed + 300,
        oof_precomputed={"Z1": Z1, "psi": psi, "Q": Q, "e_raw": e_raw, "phi_oof": phi_a_oof - phi_b_oof, "resid_raw": d_oof},
        return_frame=return_frame,
    )

    # Also compute strictly fold-isolated held-out cluster-CV R^2 predicting d_oof[va]
    l2_grid = (30.0, 150.0, 600.0, 2500.0, 10000.0, 50000.0, 250000.0, 1e9)
    pred_vh = np.zeros(N, dtype=np.float64)
    pred_un = np.zeros(N, dtype=np.float64)
    pred_c3 = np.zeros(N, dtype=np.float64)
    pred_0 = np.zeros(N, dtype=np.float64)
    for f in range(n_folds):
        tr, va = obs_fold != f, obs_fold == f
        X_tr, X_va = X[tr], X[va]
        Z1_tr = Z1[tr]
        ya_tr, yb_tr = y_a[tr], y_b[tr]
        cid_tr, C_tr = _cluster_indices(cid[tr], len(X_tr))
        inner_fold = _make_cluster_folds(cid_tr, C_tr, 3, seed + 1200 + f)

        r_tr = np.empty(len(X_tr), dtype=np.float64)
        Z_ext_tr = Z_ext[tr] if has_ext else None
        for kf in range(3):
            itr, iva = inner_fold != kf, inner_fold == kf
            mu_in = Z1_tr[itr].mean(axis=0, keepdims=True)
            Z_in_tr = Z1_tr[itr] - mu_in
            Z_in_va = Z1_tr[iva] - mu_in
            if has_ext:
                mu_ei = Z_ext_tr[itr].mean(axis=0, keepdims=True)
                sd_ei = np.where(Z_ext_tr[itr].std(axis=0, keepdims=True) > 1e-8, Z_ext_tr[itr].std(axis=0, keepdims=True), 1.0)
                Z_in_tr = np.hstack([Z_in_tr, (Z_ext_tr[itr] - mu_ei) / sd_ei])
                Z_in_va = np.hstack([Z_in_va, (Z_ext_tr[iva] - mu_ei) / sd_ei])
            if scale_mode == "sym_qmap":
                yat_i, ybt_i, yav_i, ybv_i = _fit_apply_sym_qmap(ya_tr[itr], yb_tr[itr], ya_tr[iva], yb_tr[iva])
                _, yha_in, _, _, _, yhb_in, _, _ = _fit_shared_pair_sim(
                    Z_in_tr, yat_i, ybt_i, Z_in_va, cid_tr[itr], sim_n_knots, sim_max_iter, 8.0
                )
                r_tr[iva] = (yav_i - yha_in) - (ybv_i - yhb_in)
            elif scale_mode == "signal_sd":
                _, yha_in, _, yha_itr, _, yhb_in, _, yhb_itr = _fit_shared_pair_sim(
                    Z_in_tr, ya_tr[itr], yb_tr[itr], Z_in_va, cid_tr[itr], sim_n_knots, sim_max_iter, 8.0
                )
                sa_in = max(float(np.std(yha_itr)), 0.1 * float(np.std(ya_tr[itr])), 1e-6)
                sb_in = max(float(np.std(yhb_itr)), 0.1 * float(np.std(yb_tr[itr])), 1e-6)
                r_tr[iva] = (ya_tr[iva] - yha_in) / sa_in - (yb_tr[iva] - yhb_in) / sb_in
            else:
                sa_in = 1.0 if scale_mode == "raw" else max(float(np.std(ya_tr[itr])), 1e-6)
                sb_in = 1.0 if scale_mode == "raw" else max(float(np.std(yb_tr[itr])), 1e-6)
                _, yha_in, _, _, _, yhb_in, _, _ = _fit_shared_pair_sim(
                    Z_in_tr, ya_tr[itr] / sa_in, yb_tr[itr] / sb_in, Z_in_va, cid_tr[itr], sim_n_knots, sim_max_iter, 8.0
                )
                r_tr[iva] = (ya_tr[iva] / sa_in - yha_in) - (yb_tr[iva] / sb_in - yhb_in)

        pred_0[va] = float(r_tr.mean())

        tables_tr = fit_site_harmonic_tables(X_tr)
        Fv_tr = _build_pairwise_vhse_matrix(X_tr, tables_tr)
        Fv_va = _build_pairwise_vhse_matrix(X_va, tables_tr)
        if Fv_tr.shape[1] > 0:
            mu_fv = Fv_tr.mean(axis=0, keepdims=True)
            Fv_tr -= mu_fv
            Fv_va -= mu_fv
        p_vh_va, best_l2_v, neg_mse_v = _fit_ridge_dense_inner_cv(Fv_tr, r_tr, Fv_va, inner_fold, l2_grid)
        pred_vh[va] = p_vh_va

        S_tr, S_va = _build_pairwise_cell_train_val(X_tr, X_va, min_count=10)
        pred_un[va] = _eval_unif_continuous_cv(
            Fv_tr, r_tr, Fv_va, S_tr, S_va, cid_tr, C_tr, inner_fold, l2_grid, best_l2_v, neg_mse_v, p_vh_va
        )
        if S_tr.shape[1] > 0:
            pred_c3[va], _, _ = _fit_ridge_sparse_inner_cv(S_tr, r_tr, S_va, inner_fold, l2_grid)
        else:
            pred_c3[va] = pred_0[va]

    var_d = float(np.var(d_oof)) + 1e-12
    e0 = (d_oof - pred_0) ** 2
    ev = (d_oof - pred_vh) ** 2
    eu = (d_oof - pred_un) ** 2
    ec = (d_oof - pred_c3) ** 2
    scan_res["cv_dd_r2"] = {
        "scale_mode": scale_mode,
        "r2_vhse": float(1.0 - np.mean(ev) / var_d),
        "r2_unif": float(1.0 - np.mean(eu) / var_d),
        "r2_cell361": float(1.0 - np.mean(ec) / var_d),
        "dR2_vhse_vs_null": cluster_paired_boot_ci((e0 - ev) / var_d, cid, n_boot=500, seed=seed + 31),
        "dR2_unif_vs_null": cluster_paired_boot_ci((e0 - eu) / var_d, cid, n_boot=500, seed=seed + 32),
        "dR2_cell361_vs_null": cluster_paired_boot_ci((e0 - ec) / var_d, cid, n_boot=500, seed=seed + 33),
        "dR2_unif_minus_cell361": cluster_paired_boot_ci((ec - eu) / var_d, cid, n_boot=500, seed=seed + 34),
    }
    return scan_res


def extract_continuous_epistasis_drivers(
    X: np.ndarray,
    scan_res: Dict,
    sig_pairs: List[Tuple[int, int]],
    pos_labels: Optional[List[str]] = None,
    min_cell_clusters: int = 12,
    min_obs: int = 15,
    top_k_cells: int = 8,
    top_k_axes: int = 5,
) -> List[Dict]:
    """Attribute FWER-significant continuous/dd pairs to exact (AA_i, AA_j) locks & VHSE axes."""
    frame = scan_res["frame"]
    psi = frame["psi"]
    Q = frame["Q"]
    e_raw = frame["e_raw"]
    e_hc2 = frame["e_hc2"]
    v_loc = frame["v_loc"]
    tables = frame["tables"]
    cid_boot = frame["cid_boot"]
    C_boot = frame["C_boot"]
    N = X.shape[0]
    cr1_f = float(C_boot) / max(C_boot - 1, 1)

    # Exact unweighted Neyman-orthogonalized residual in original outcome units: r_orth = e_raw / psi
    r_orth = e_raw / np.maximum(psi, 1e-8)
    SQ_e_hc2 = _aggregate_clusters(Q * e_hc2[:, None], cid_boot, C_boot)
    psi_sqrt_v = psi * np.sqrt(v_loc)

    out = []
    for (i, j) in sig_pairs:
        lbl_i = pos_labels[i] if pos_labels else f"P{i+1}"
        lbl_j = pos_labels[j] if pos_labels else f"P{j+1}"
        Bi, Bj = tables[i], tables[j]

        top_axes = []
        if Bi.shape[1] > 0 and Bj.shape[1] > 0:
            H_ij = (Bi[X[:, i]][:, :, None] * Bj[X[:, j]][:, None, :]).reshape(N, Bi.shape[1] * Bj.shape[1])
            Hw = psi[:, None] * H_ij
            H_orth = Hw - Q @ (Q.T @ Hw)
            s_obs_h = H_orth.T @ e_raw
            Uc_h = _aggregate_clusters(H_orth * e_hc2[:, None], cid_boot, C_boot)
            v_h = np.sum(Uc_h * Uc_h, axis=0) * cr1_f + 1e-12
            z_h = s_obs_h / np.sqrt(v_h)
            Qh = fast_orthonormal_basis(H_orth, rcond=1e-7)

            # Project ZCA-orthonormalized Bi, Bj back onto interpretable physical axes (Z = B @ (B^T Fc) via corr)
            ri, rj = Bi.shape[1], Bj.shape[1]
            axis_order = np.argsort(np.abs(z_h))[::-1]
            for a_idx in axis_order[:top_k_axes]:
                bi_k, bj_k = int(a_idx // rj), int(a_idx % rj)
                # Dominant physical axis loading for ZCA basis mode
                load_i = Bi.T @ AA_PHYS_TABLE[:, :5]
                load_j = Bj.T @ AA_PHYS_TABLE[:, :5]
                dom_i = int(np.argmax(np.abs(load_i[bi_k])))
                dom_j = int(np.argmax(np.abs(load_j[bj_k])))
                sgn = float(np.sign(load_i[bi_k, dom_i]) * np.sign(load_j[bj_k, dom_j]))
                top_axes.append({
                    "mode": [bi_k, bj_k],
                    "dom_phys": f"{PHYS_AXIS_NAMES[dom_i]}({lbl_i}) x {PHYS_AXIS_NAMES[dom_j]}({lbl_j})",
                    "z_phys": round(float(z_h[a_idx]) * sgn, 3),
                    "z_cl": round(float(z_h[a_idx]), 3),
                })
        else:
            Qh = np.zeros((N, 0), dtype=np.float64)

        codes = X[:, i].astype(np.int64) * 20 + X[:, j].astype(np.int64)
        n_obs_400 = np.bincount(codes, minlength=400)
        S_cl_cnt = np.bincount(cid_boot.astype(np.int64) * 400 + codes, minlength=C_boot * 400).reshape(C_boot, 400)
        n_cl_400 = np.sum(S_cl_cnt > 0, axis=0)
        act = np.flatnonzero((n_cl_400 >= min_cell_clusters) & (n_obs_400 >= min_obs))
        M_act = len(act)
        top_cells = []
        if M_act > 0:
            remap = np.full(400, -1, dtype=np.int32)
            remap[act] = np.arange(M_act, dtype=np.int32)
            cid_cell = remap[codes]
            keep_idx = np.flatnonzero(cid_cell >= 0)
            flat_cl_cell = cid_boot[keep_idx].astype(np.int64) * M_act + cid_cell[keep_idx].astype(np.int64)

            s_psi_e = np.bincount(cid_cell[keep_idx], weights=psi[keep_idx] * e_raw[keep_idx], minlength=M_act)
            S_cl_psi_e = np.bincount(flat_cl_cell, weights=psi[keep_idx] * e_hc2[keep_idx], minlength=C_boot * M_act).reshape(C_boot, M_act)
            S_cl_vE = np.bincount(flat_cl_cell, weights=psi_sqrt_v[keep_idx], minlength=C_boot * M_act).reshape(C_boot, M_act)
            v_null_loc = np.sum(S_cl_vE * S_cl_vE, axis=0) * cr1_f

            E_cell = sparse.csr_matrix((np.ones(len(keep_idx)), (cid_cell[keep_idx], keep_idx)), shape=(M_act, N))
            Qt_psiE = E_cell @ (psi[:, None] * Q)
            Uc_cell_Q = S_cl_psi_e - SQ_e_hc2 @ Qt_psiE.T
            s_cell_Q = s_psi_e - (Q.T @ e_raw) @ Qt_psiE.T
            v_use_tot = np.maximum(np.sum(Uc_cell_Q * Uc_cell_Q, axis=0) * cr1_f, 0.85 * v_null_loc) + 1e-12
            z_tot = s_cell_Q / np.sqrt(v_use_tot)

            if Qh.shape[1] > 0:
                SQh_e = _aggregate_clusters(Qh * e_hc2[:, None], cid_boot, C_boot)
                Qht_psiE = E_cell @ (psi[:, None] * Qh)
                Uc_perp = Uc_cell_Q - SQh_e @ Qht_psiE.T
                s_perp = s_cell_Q - (Qh.T @ e_raw) @ Qht_psiE.T
            else:
                Uc_perp = Uc_cell_Q
                s_perp = s_cell_Q
            v_use_perp = np.maximum(np.sum(Uc_perp * Uc_perp, axis=0) * cr1_f, 0.85 * v_null_loc) + 1e-12
            z_perp = s_perp / np.sqrt(v_use_perp)

            mean_r_cell = np.bincount(cid_cell[keep_idx], weights=r_orth[keep_idx], minlength=M_act) / np.maximum(n_obs_400[act], 1)

            # Rank by max(|z_tot|, |z_perp|)
            rank_score = np.maximum(np.abs(z_tot), np.abs(z_perp))
            for k_idx in np.argsort(rank_score)[::-1][:top_k_cells]:
                c_val = int(act[k_idx])
                aa_i, aa_j = AA_ALPHABET[c_val // 20], AA_ALPHABET[c_val % 20]
                top_cells.append({
                    "cell": f"{aa_i}{aa_j}",
                    "n_obs": int(n_obs_400[c_val]),
                    "n_cl": int(n_cl_400[c_val]),
                    "mean_resid": round(float(mean_r_cell[k_idx]), 4),
                    "z_total": round(float(z_tot[k_idx]), 3),
                    "z_bperp": round(float(z_perp[k_idx]), 3),
                })

        out.append({
            "pair": [int(i), int(j)],
            "label": f"{lbl_i}:{lbl_j}",
            "top_axes": top_axes,
            "top_cells": top_cells,
        })
    return out




def eval_out_of_split_sim(
    X_tr: np.ndarray,
    y_tr: np.ndarray,
    cl_tr: np.ndarray,
    X_te: np.ndarray,
    y_te: np.ndarray,
    cl_te: np.ndarray,
    Z_extra_tr: Optional[np.ndarray] = None,
    Z_extra_te: Optional[np.ndarray] = None,
    sim_n_knots: int = 20,
    sim_max_iter: int = 15,
    n_boot_ci: int = 500,
    seed: int = 0,
    ols1d_grid: Tuple[float, ...] = (0.5, 2.0, 5.0, 15.0, 40.0, 120.0, 400.0),
    ols_pair_l2_grid: Optional[Tuple[float, ...]] = None,
) -> Dict:
    """Train strictly on (X_tr, y_tr, cl_tr) and evaluate once out-of-split on (X_te, y_te, cl_te)."""
    y_tr = np.asarray(y_tr, dtype=np.float64)
    y_te = np.asarray(y_te, dtype=np.float64)
    N_tr, L = X_tr.shape
    N_te = X_te.shape[0]
    cid_tr, C_tr = _cluster_indices(cl_tr, N_tr)
    cid_te, C_te = _cluster_indices(cl_te, N_te)
    inner_fold = _make_cluster_folds(cid_tr, C_tr, min(5, max(2, C_tr)), seed + 901)

    z_tr_l, z_te_l = [], []
    for l in range(L):
        cnt = np.bincount(X_tr[:, l], minlength=20)
        ref = int(np.argmax(cnt))
        for a in range(20):
            if a == ref or cnt[a] < 15:
                continue
            ct = (X_tr[:, l] == a).astype(np.float64)
            mu_t = float(ct.mean())
            z_tr_l.append((ct - mu_t)[:, None])
            z_te_l.append(((X_te[:, l] == a).astype(np.float64) - mu_t)[:, None])
    Z1_tr = np.hstack(z_tr_l) if z_tr_l else np.zeros((N_tr, 0), dtype=np.float64)
    Z1_te = np.hstack(z_te_l) if z_te_l else np.zeros((N_te, 0), dtype=np.float64)
    if Z_extra_tr is not None and Z_extra_tr.shape[1] > 0:
        Z_ex_tr = np.asarray(Z_extra_tr, dtype=np.float64)
        Z_ex_te = np.asarray(Z_extra_te, dtype=np.float64)
        mu_e = Z_ex_tr.mean(axis=0, keepdims=True)
        sd_e = np.where(Z_ex_tr.std(axis=0, keepdims=True) > 1e-8, Z_ex_tr.std(axis=0, keepdims=True), 1.0)
        Z1_tr = np.hstack([Z1_tr, (Z_ex_tr - mu_e) / sd_e])
        Z1_te = np.hstack([Z1_te, (Z_ex_te - mu_e) / sd_e])

    # 1. Tune OLS_1D inside tr
    P1 = Z1_tr.shape[1]
    y_tr_mean = float(y_tr.mean())
    best_a1 = float(ols1d_grid[0])
    if P1 > 0:
        n_kf = int(inner_fold.max()) + 1
        folds_pre = []
        for kf in range(n_kf):
            itr, iva = inner_fold != kf, inner_fold == kf
            mf = Z1_tr[itr].mean(axis=0, keepdims=True)
            ym = float(y_tr[itr].mean())
            Zt_k = Z1_tr[itr] - mf
            folds_pre.append((Zt_k.T @ Zt_k, Zt_k.T @ (y_tr[itr] - ym), Z1_tr[iva] - mf, y_tr[iva] - ym))
        eye1 = np.eye(P1, dtype=np.float64)
        best_mse1 = np.inf
        for a1 in ols1d_grid:
            se = 0.0
            for G, rhs, Zva_k, yva_k in folds_pre:
                w = scipy.linalg.solve(G + float(a1) * eye1, rhs, assume_a="pos")
                d = yva_k - Zva_k @ w
                se += float(np.dot(d, d))
            mse = se / max(N_tr, 1)
            if mse < best_mse1:
                best_mse1 = mse
                best_a1 = float(a1)
        mu1 = Z1_tr.mean(axis=0, keepdims=True)
        w_full = scipy.linalg.solve((Z1_tr - mu1).T @ (Z1_tr - mu1) + best_a1 * eye1, (Z1_tr - mu1).T @ (y_tr - y_tr_mean), assume_a="pos")
        p_o1_tr = y_tr_mean + (Z1_tr - mu1) @ w_full
        p_o1_te = y_tr_mean + (Z1_te - mu1) @ w_full
    else:
        p_o1_tr = np.full(N_tr, y_tr_mean, dtype=np.float64)
        p_o1_te = np.full(N_te, y_tr_mean, dtype=np.float64)

    # 2. Tune OLS_1D + OLS_Pair inside tr
    S_tr, S_te = _build_pairwise_cell_train_val(X_tr, X_te, min_count=10)
    op_grid = ols_pair_l2_grid if ols_pair_l2_grid is not None else (0.5, 2.0, 10.0, 50.0, 250.0, 1000.0, 5000.0, 25000.0, 1e9)
    p_op_te, best_op_l2, _ = _fit_ridge_sparse_inner_cv(S_tr, y_tr - p_o1_tr, S_te, inner_fold, op_grid)
    pred_ols_pair = p_o1_te + p_op_te

    # 3. v0.6 Monotone-SIM strictly on tr -> te
    sim_m = fit_monotone_sim(Z1_tr, y_tr, n_knots=sim_n_knots, max_iter=sim_max_iter, ridge_init=8.0, cluster_ids=cid_tr)
    _, pred_sim_1d, _, _ = predict_monotone_sim(sim_m, Z1_te)

    var_y = float(np.var(y_te)) + 1e-12
    def _r2(p: np.ndarray) -> float:
        return float(1.0 - np.mean((y_te - p) ** 2) / var_y)

    e_o1 = (y_te - p_o1_te) ** 2
    e_op = (y_te - pred_ols_pair) ** 2
    e_s1 = (y_te - pred_sim_1d) ** 2
    icc_sim = _cluster_icc(y_te - pred_sim_1d, cid_te, C_te)

    return {
        "N_tr": int(N_tr),
        "C_tr": int(C_tr),
        "N_te": int(N_te),
        "C_te": int(C_te),
        "emp_icc_sim1d": round(icc_sim, 5),
        "best_ols1d_alpha": best_a1,
        "best_olspair_l2": float(best_op_l2),
        "sim_model_kind": str(sim_m.get("model_kind", "spline")),
        "r2_ols_1d": _r2(p_o1_te),
        "r2_ols_pair": _r2(pred_ols_pair),
        "r2_sim_1d": _r2(pred_sim_1d),
        "boot_diff_sim_vs_olspair": cluster_paired_boot_ci((e_op - e_s1) / var_y, cid_te, n_boot=n_boot_ci, seed=seed + 26),
        "boot_diff_sim_vs_ols1d": cluster_paired_boot_ci((e_o1 - e_s1) / var_y, cid_te, n_boot=n_boot_ci, seed=seed + 27),
    }

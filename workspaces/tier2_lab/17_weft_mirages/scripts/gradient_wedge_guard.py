#!/usr/bin/env python3
"""
Reusable Double-Robust Vector Gradient-Wedge Antisymmetric Guard (Theorem G7b)
===============================================================================
Prevents spurious antisymmetric bilinear detections (z_i ^ z_j, e.g. 3D VCG
loop chirality p_i x p_j or 2D/3D atmospheric helicity u_i*v_j - v_i*u_j)
caused by monotone link curvature g''(eta) acting on rotating 1D gradients
(grad f_i != parallel grad f_j).

Features:
  - Alternating joint Single-Index Model (SIM) fit for additive 1D potentials
    f_i_hat(z_i) + f_j_hat(z_j) and flexible truncated cubic spline link g_hat(eta).
  - Double-robust 1-df outer-product wedge guard W_ij = f_i_hat * f_j_hat
    (plus cubic asymmetry guards f_i_hat^2 * f_j_hat, f_i_hat * f_j_hat^2)
    which preserves ALL d*(d-1)//2 antisymmetric components including d=2.
  - Rank-guarded HC3 (unclustered) or exact leave-one-cluster-out CR3
    jackknife with F(df, G-1) inference (clustered).

See ../THEOREM_G7B_GRADIENT_WEDGE.md for Theorems 1-2 and domain guidance.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import optimize, special, stats

MIN_EIG_FLOOR = 1e-12


def antisymmetric_basis(zi: np.ndarray, zj: np.ndarray) -> Tuple[np.ndarray, List[Tuple[int, int]]]:
    """
    Construct all d*(d-1)//2 antisymmetric bilinear components:
      A_{ab} = zi[:, a]*zj[:, b] - zi[:, b]*zj[:, a] for 0 <= a < b < d.
    """
    zi = np.asarray(zi, dtype=np.float64)
    zj = np.asarray(zj, dtype=np.float64)
    if zi.ndim != 2 or zj.ndim != 2 or zi.shape != zj.shape:
        raise ValueError(f"Expected matching 2D arrays (N, d), got {zi.shape} and {zj.shape}")
    n, d = zi.shape
    if d < 2:
        raise ValueError(f"Antisymmetric basis requires d >= 2, got d={d}")
    cols = []
    pairs: List[Tuple[int, int]] = []
    for a in range(d):
        for b in range(a + 1, d):
            cols.append(zi[:, a] * zj[:, b] - zi[:, b] * zj[:, a])
            pairs.append((a, b))
    return np.column_stack(cols) if cols else np.empty((n, 0)), pairs


def _poly_1d_features(zi: np.ndarray, zj: np.ndarray, poly_deg: int = 2) -> Tuple[np.ndarray, slice, slice]:
    """
    Build additive 1D polynomial design [1, poly(zi), poly(zj)] with zero cross-terms.
    Returns (X, slice_i, slice_j).
    """
    if poly_deg < 1:
        raise ValueError(f"poly_deg must be >= 1, got {poly_deg}")
    n, _ = zi.shape
    parts_i = [zi ** deg for deg in range(1, poly_deg + 1)]
    parts_j = [zj ** deg for deg in range(1, poly_deg + 1)]
    fi = np.hstack(parts_i)
    fj = np.hstack(parts_j)
    X = np.column_stack([np.ones(n, dtype=np.float64), fi, fj])
    p_i = fi.shape[1]
    p_j = fj.shape[1]
    return X, slice(1, 1 + p_i), slice(1 + p_i, 1 + p_i + p_j)


def _spline_basis_and_deriv(eta: np.ndarray, knots: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Truncated cubic power spline basis B(eta) and derivative dB/d(eta)."""
    d_mat = np.maximum(eta[:, None] - knots[None, :], 0.0)
    B = np.column_stack([np.ones_like(eta), eta, eta ** 2, eta ** 3, d_mat ** 3])
    dB = np.column_stack([np.zeros_like(eta), np.ones_like(eta), 2.0 * eta, 3.0 * (eta ** 2), 3.0 * (d_mat ** 2)])
    return B, dB


def fit_additive_sim_1d(
    zi: np.ndarray,
    zj: np.ndarray,
    y: np.ndarray,
    family: str = "binary",
    poly_deg: int = 2,
    n_link_knots: int = 8,
    n_sim_rounds: int = 3,
    l2_reg: float = 1e-5,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Alternating joint Single-Index Model (SIM) for additive 1D potentials + flexible spline link:
      y ~ g(b_0 + f_i(zi) + f_j(zj))
    where f_i, f_j are poly_deg polynomials and g is a truncated cubic spline.
    Jointly refines (f_i, f_j) under the fitted spline link g_hat so non-elliptical
    1D polynomial features remain unbiased under correlated (zi, zj) and curved links.

    Returns (r_sim, f_i_hat, f_j_hat, eta_hat, mu_hat).
    """
    zi = np.asarray(zi, dtype=np.float64)
    zj = np.asarray(zj, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if zi.ndim != 2 or zj.ndim != 2 or zi.shape != zj.shape:
        raise ValueError(f"Expected matching 2D arrays (N, d), got {zi.shape} and {zj.shape}")
    if y.ndim != 1 or len(y) != zi.shape[0] or len(y) < 2:
        raise ValueError(f"Expected 1D y of length {zi.shape[0]} >= 2, got shape {y.shape}")
    if family not in ("binary", "continuous"):
        raise ValueError(f"Unsupported family={family!r}; expected 'binary' or 'continuous'")

    y_mean = 0.0
    y_scale = 1.0
    if family == "continuous":
        y_mean = float(np.mean(y))
        y_scale = float(np.std(y))
        if y_scale <= 1e-30:
            eta_zero = np.zeros(len(y), dtype=np.float64)
            mu_zero = np.full(len(y), y_mean, dtype=np.float64)
            zeros = np.zeros(len(y), dtype=np.float64)
            return zeros, zeros.copy(), zeros.copy(), eta_zero, mu_zero
        y_work = (y - y_mean) / y_scale
    else:
        y_work = y

    n = float(len(y))
    X1, sl_i, sl_j = _poly_1d_features(zi, zj, poly_deg=poly_deg)
    X_feat = X1[:, 1:]
    col_mean = np.mean(X_feat, axis=0)
    col_scale = np.maximum(np.std(X_feat, axis=0), 1e-6)
    Xs = (X_feat - col_mean) / col_scale
    p_dim = Xs.shape[1]
    p_i = sl_i.stop - sl_i.start

    # Initial index vector from canonical GLM / OLS
    if family == "binary":
        X1_std = np.column_stack([np.ones(len(y), dtype=np.float64), Xs])

        def init_bin(b0: np.ndarray) -> Tuple[float, np.ndarray]:
            sc_raw = X1_std @ b0
            sc = np.clip(sc_raw, -30.0, 30.0)
            pr = special.expit(sc)
            nll = -float(
                np.sum(y * np.log(np.clip(pr, 1e-12, 1.0)) + (1.0 - y) * np.log(np.clip(1.0 - pr, 1e-12, 1.0)))
            ) / n
            resid = np.where((sc_raw > -30.0) & (sc_raw < 30.0), pr - y, 0.0)
            grad = (X1_std.T @ resid) / n
            grad[1:] += l2_reg * b0[1:]
            return nll + 0.5 * l2_reg * float(np.sum(b0[1:] ** 2)), grad

        b_init = optimize.minimize(init_bin, np.zeros(p_dim + 1), jac=True, method="BFGS").x[1:]
    else:
        gram = (Xs.T @ Xs) / n + l2_reg * np.eye(p_dim)
        b_init = np.linalg.solve(gram, (Xs.T @ y_work) / n)

    b_norm = float(np.linalg.norm(b_init))
    b = (b_init / b_norm) if b_norm > 1e-8 else (np.ones(p_dim) / np.sqrt(p_dim))

    def _fit_link_given_eta(eta_v: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        knots = np.unique(np.quantile(eta_v, np.linspace(0.02, 0.98, n_link_knots)))
        B, _ = _spline_basis_and_deriv(eta_v, knots)
        sp_scale = np.ones(B.shape[1], dtype=np.float64)
        sp_scale[1:] = np.maximum(np.std(B[:, 1:], axis=0), 1e-6)
        B_std = B / sp_scale[None, :]
        sp_reg = 1e-6 if family == "continuous" else 1e-4

        if family == "binary":
            def sp_obj(g_s: np.ndarray) -> Tuple[float, np.ndarray]:
                sc_raw = B_std @ g_s
                sc = np.clip(sc_raw, -30.0, 30.0)
                pr = special.expit(sc)
                nll = -float(
                    np.sum(y * np.log(np.clip(pr, 1e-12, 1.0)) + (1.0 - y) * np.log(np.clip(1.0 - pr, 1e-12, 1.0)))
                ) / n
                resid = np.where((sc_raw > -30.0) & (sc_raw < 30.0), pr - y, 0.0)
                grad = (B_std.T @ resid) / n
                grad[1:] += sp_reg * g_s[1:]
                return nll + 0.5 * sp_reg * float(np.sum(g_s[1:] ** 2)), grad

            g_s = optimize.minimize(sp_obj, np.zeros(B_std.shape[1]), jac=True, method="BFGS").x
            g_raw = g_s / sp_scale
            mu = special.expit(np.clip(B @ g_raw, -30.0, 30.0))
        else:
            gram_sp = (B_std.T @ B_std) / n
            gram_sp[1:, 1:] += sp_reg * np.eye(B_std.shape[1] - 1)
            g_s = np.linalg.solve(gram_sp, (B_std.T @ y_work) / n)
            g_raw = g_s / sp_scale
            mu = B @ g_raw
        return g_raw, knots, mu

    # Alternating joint SIM refinement
    for _ in range(n_sim_rounds):
        eta_v = Xs @ b
        eta_std_val = max(float(np.std(eta_v)), 1e-6)
        eta_n = (eta_v - float(np.mean(eta_v))) / eta_std_val
        g_raw, knots, _ = _fit_link_given_eta(eta_n)

        def idx_obj(bv: np.ndarray) -> Tuple[float, np.ndarray]:
            ev = Xs @ bv
            B_e, dB_e = _spline_basis_and_deriv(ev, knots)
            sc = B_e @ g_raw
            dsc = dB_e @ g_raw
            if family == "binary":
                sc_c = np.clip(sc, -30.0, 30.0)
                pr = special.expit(sc_c)
                val = -float(
                    np.sum(y * np.log(np.clip(pr, 1e-12, 1.0)) + (1.0 - y) * np.log(np.clip(1.0 - pr, 1e-12, 1.0)))
                ) / n + 0.5 * l2_reg * float(np.sum(bv ** 2))
                dsc_eff = np.where((sc > -30.0) & (sc < 30.0), dsc, 0.0)
                grad = Xs.T @ (((pr - y) * dsc_eff) / n) + l2_reg * bv
            else:
                res = sc - y_work
                val = 0.5 * float(np.mean(res ** 2)) + 0.5 * l2_reg * float(np.sum(bv ** 2))
                grad = Xs.T @ ((res * dsc) / n) + l2_reg * bv
            return val, grad

        b_new = optimize.minimize(idx_obj, b / eta_std_val, jac=True, method="BFGS", options={"maxiter": 30}).x
        bn = float(np.linalg.norm(b_new))
        if bn > 1e-8:
            b = b_new / bn

    eta_final = Xs @ b
    eta_final = (eta_final - float(np.mean(eta_final))) / max(float(np.std(eta_final)), 1e-6)
    _, _, mu_hat_work = _fit_link_given_eta(eta_final)
    mu_hat = y_mean + y_scale * mu_hat_work if family == "continuous" else mu_hat_work
    r_sim = y - mu_hat

    f_i_hat = Xs[:, :p_i] @ b[:p_i]
    f_j_hat = Xs[:, p_i:] @ b[p_i:]
    f_i_hat = f_i_hat - np.mean(f_i_hat)
    f_j_hat = f_j_hat - np.mean(f_j_hat)
    return r_sim, f_i_hat, f_j_hat, eta_final, mu_hat


def sandwich_wald_pval(
    X: np.ndarray,
    r: np.ndarray,
    test_cols: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
) -> Tuple[float, float, int, float, np.ndarray, np.ndarray]:
    """
    Rank-guarded HC3 (when cluster_ids is None) or exact leave-one-cluster-out CR3
    jackknife with effective-cluster K_eff F(df, K_eff-1) p-value (when cluster_ids is provided).
    Returns (pval, stat, df, k_eff, beta_sub, se_sub).
    """
    X = np.asarray(X, dtype=np.float64)
    r = np.asarray(r, dtype=np.float64)
    test_cols = np.asarray(test_cols, dtype=np.int64)
    if len(test_cols) == 0:
        n_obs_or_cl = float(len(r) if cluster_ids is None else len(np.unique(cluster_ids)))
        return 1.0, 0.0, 0, n_obs_or_cl, np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)

    XtX = X.T @ X
    XtX_inv = np.linalg.pinv(XtX, rcond=1e-12)
    beta = XtX_inv @ (X.T @ r)
    e = r - X @ beta

    diffs_c = None
    if cluster_ids is None:
        h = np.sum((X @ XtX_inv) * X, axis=1)
        denom = np.maximum(1.0 - h, 0.25)
        w = (e / denom) ** 2
        meat = (X * w[:, None]).T @ X
        cov = XtX_inv @ meat @ XtX_inv
        n_clusters = None
    else:
        cluster_ids = np.asarray(cluster_ids)
        _, inv_idx = np.unique(cluster_ids, return_inverse=True)
        n_clusters = int(np.max(inv_idx)) + 1
        p_dim = X.shape[1]
        order = np.argsort(inv_idx)
        X_sorted = X[order]
        e_sorted = e[order]
        counts = np.bincount(inv_idx, minlength=n_clusters)
        starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
        diffs = np.empty((n_clusters, p_dim), dtype=np.float64)
        for g in range(n_clusters):
            Xg = X_sorted[starts[g] : starts[g] + counts[g]]
            eg = e_sorted[starts[g] : starts[g] + counts[g]]
            M_g = XtX - (Xg.T @ Xg)
            diffs[g] = np.linalg.pinv(M_g, rcond=1e-12) @ (Xg.T @ eg)
        diffs_c = diffs - np.mean(diffs, axis=0, keepdims=True)
        cov = ((n_clusters - 1.0) / max(n_clusters, 1)) * (diffs_c.T @ diffs_c)

    b_sub = beta[test_cols]
    c_sub = 0.5 * (cov[np.ix_(test_cols, test_cols)] + cov[np.ix_(test_cols, test_cols)].T)
    se_sub = np.sqrt(np.maximum(np.diag(c_sub), 0.0))

    eigvals, eigvecs = np.linalg.eigh(c_sub)
    max_eig = float(np.max(eigvals))
    r_ms = float(np.mean(r ** 2))
    e_ms = float(np.mean(e ** 2))
    xtx_sub_scale = max(float(np.max(np.diag(XtX_inv)[test_cols])), 1e-30)
    if (
        max_eig <= 0.0
        or (r_ms > 0.0 and e_ms <= 1e-24 * r_ms)
        or max_eig <= 1e-24 * e_ms * xtx_sub_scale
    ):
        return 1.0, 0.0, 0, float(len(r) if n_clusters is None else n_clusters), b_sub, se_sub
    keep = eigvals > MIN_EIG_FLOOR * max_eig
    c_inv = eigvecs[:, keep] @ np.diag(1.0 / eigvals[keep]) @ eigvecs[:, keep].T
    chi2 = max(0.0, float(b_sub @ c_inv @ b_sub))
    df = int(np.sum(keep))
    if cluster_ids is None:
        k_eff = float(len(r))
        pval = float(stats.chi2.sf(chi2, df=df))
    else:
        d_sub = diffs_c[:, test_cols]
        norms2 = np.sum((d_sub @ c_inv) * d_sub, axis=1)
        denom_k = float(np.sum(norms2 ** 2))
        k_eff = float((np.sum(norms2) ** 2) / denom_k) if denom_k > 1e-15 else float(n_clusters)
        k_eff = max(min(k_eff, float(n_clusters)), 2.0)
        pval = float(stats.f.sf(chi2 / df, df, max(k_eff - 1.0, 1.0)))
    return pval, chi2, df, k_eff, b_sub, se_sub


def gradient_wedge_antisym_test(
    zi: np.ndarray,
    zj: np.ndarray,
    y: np.ndarray,
    family: str = "binary",
    poly_deg: int = 2,
    use_sim_link: bool = True,
    project_wedge: bool = True,
    cluster_ids: Optional[np.ndarray] = None,
) -> Dict:
    """
    Full Theorem G7b antisymmetric bilinear test across ALL d*(d-1)//2 cross-terms.

    Recommended defaults (`use_sim_link=True, project_wedge=True`):
      1. Fits alternating joint additive 1D index + flexible spline link g_hat(eta_hat) -> r_sim.
      2. Projects out 1D polynomial nuisances AND the scalar outer-product wedge guard
         W_ij = f_i_hat * f_j_hat (plus cubic asymmetry guards f_i_hat^2 * f_j_hat,
         f_i_hat * f_j_hat^2) while testing ALL d*(d-1)//2 antisymmetric terms.
    Works for BOTH d=2 (preserving 2D helicity!) and d >= 3, and supports CR3 clustering.
    """
    zi = np.asarray(zi, dtype=np.float64)
    zj = np.asarray(zj, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)

    A, pairs = antisymmetric_basis(zi, zj)
    X1, sl_i, sl_j = _poly_1d_features(zi, zj, poly_deg=poly_deg)

    if use_sim_link:
        target_r, fi_hat, fj_hat, _, _ = fit_additive_sim_1d(
            zi, zj, y, family=family, poly_deg=poly_deg
        )
    else:
        target_r = y
        b_ols = np.linalg.lstsq(X1, y, rcond=None)[0]
        fi_hat = X1[:, sl_i] @ b_ols[sl_i]
        fj_hat = X1[:, sl_j] @ b_ols[sl_j]
        fi_hat = fi_hat - np.mean(fi_hat)
        fj_hat = fj_hat - np.mean(fj_hat)

    nuisance_blocks = [X1]
    if project_wedge:
        w_ij = fi_hat * fj_hat
        w_i2j = (fi_hat ** 2) * fj_hat
        w_ij2 = fi_hat * (fj_hat ** 2)
        nuisance_blocks.append(np.column_stack([w_ij, w_i2j, w_ij2]))

    X_nuis = np.hstack(nuisance_blocks)
    start_col = X_nuis.shape[1]
    X_full = np.hstack([X_nuis, A])
    test_cols = np.arange(start_col, start_col + A.shape[1], dtype=np.int64)

    pval, chi2, df, k_eff, b_sub, se_sub = sandwich_wald_pval(
        X_full, target_r, test_cols, cluster_ids=cluster_ids
    )
    return {
        "pval": pval,
        "chi2": chi2,
        "df": df,
        "k_eff": k_eff,
        "pairs": pairs,
        "beta_antisym": b_sub.tolist(),
        "se_antisym": se_sub.tolist(),
    }

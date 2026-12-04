#!/usr/bin/env python3
"""WEFT-ScaleFree (Track 04) Core Statistical Engine v0.1.

Implements the Unified Two-Tier Scale-Free Epistasis Engine + Baselines:
  - Tier 1 (`run_acm_l2`): Exact 4x4 monotone-additive cone projection (ACM-L2)
    paired with WEFT Amari Entropy Balancing on out-of-fold S_{-ij} (killing LD
    marginalization bias) and 3 fast single-bootstrap cone-boundary calibrators
    ('plugin', 'gms', 'envelope') using exact lower-abort max-T FWER.
  - Tier 2 (`run_ge_weft`): Cross-fitted C^1 quadratic I-spline Single-Index Model
    with inverse-SD variance stabilization, Neyman-orthogonal nuisance projection,
    HC2 sandwich Wald score, and observation-level Rademacher wild bootstrap max-T.
  - Baselines: Standard WEFT ANOVA (HC2 Wald + wild bootstrap), Log-scale ANOVA,
    and Carlson-style 2x2 rank-inversion max-min z test.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import nnls

from acm_cone import ACM4x4Projector


# =============================================================================
# 1. C^1 Quadratic I-Spline / Linear M-Spline Basis (Exact Analytical Derivative)
# =============================================================================

def eval_ispline_basis(x: np.ndarray, knots: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Evaluate C^1 piecewise-quadratic I-splines I_k(x) and exact derivatives M_k(x) >= 0.

    knots: strictly increasing 1D array t_0 < t_1 < ... < t_{m+1} (length >= 3).
    Returns (I_mat, M_mat) each of shape (len(x), len(knots)).
    Outside [t_0, t_{m+1}], linearly extends with positive boundary slopes so
    extrapolation remains C^1-smooth and non-decreasing everywhere on R.
    """
    x = np.asarray(x, dtype=np.float64)
    t = np.asarray(knots, dtype=np.float64)
    n = len(x)
    K = len(t)
    assert K >= 3 and np.all(np.diff(t) > 0), "Need >= 3 strictly increasing knots"

    I_mat = np.zeros((n, K), dtype=np.float64)
    M_mat = np.zeros((n, K), dtype=np.float64)

    # Left boundary half-hat (k = 0) supported on [t_0, t_1], linear tail on (-inf, t_0)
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
    M_mat[m_hi, 0] = 0.0

    # Interior hats k = 1 .. K-2 supported on [t_{k-1}, t_{k+1}]
    for k in range(1, K - 1):
        a, b, c = t[k - 1], t[k], t[k + 1]
        span = c - a
        hl = b - a
        hr = c - b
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

    # Right boundary half-hat (k = K-1) supported on [t_{K-2}, t_{K-1}], linear tail on (t_{K-1}, +inf)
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
    """Piecewise-linear monotone hinge basis for sharp kinks/plateaus in nuisance projection."""
    x = np.asarray(x, dtype=np.float64)
    t = np.asarray(knots, dtype=np.float64)
    K = len(t) - 1
    H = np.zeros((len(x), K), dtype=np.float64)
    for k in range(K):
        h = max(t[k + 1] - t[k], 1e-12)
        H[:, k] = np.clip((x - t[k]) / h, 0.0, 1.0)
    return H


def make_quantile_knots(phi: np.ndarray, n_knots: int = 22) -> np.ndarray:
    """Build strictly increasing quantile knots spanning phi with small padding."""
    qs = np.linspace(0.0, 1.0, n_knots)
    raw = np.quantile(phi, qs)
    # Deduplicate / enforce strict spacing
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
    # Slight boundary pad so OOF points rarely extrapolate
    pad = 0.02 * (uniq[-1] - uniq[0])
    uniq[0] -= pad
    uniq[-1] += pad
    return np.array(uniq, dtype=np.float64)


# =============================================================================
# 2. Sequence Encoding & Cross-Fitted Monotone Single-Index Model (SIM)
# =============================================================================

def encode_additive_design(X: np.ndarray) -> np.ndarray:
    """Encode X in {0,1,2,3}^{N x L} as centered one-hot design Z in R^{N x 3L}."""
    N, L = X.shape
    Z = np.zeros((N, 3 * L), dtype=np.float64)
    for j in range(L):
        xj = X[:, j]
        Z[:, 3 * j] = (xj == 1).astype(np.float64)
        Z[:, 3 * j + 1] = (xj == 2).astype(np.float64)
        Z[:, 3 * j + 2] = (xj == 3).astype(np.float64)
    Z -= Z.mean(axis=0, keepdims=True)
    return Z


def fit_monotone_sim(
    Z: np.ndarray,
    y: np.ndarray,
    n_knots: int = 24,
    max_iter: int = 20,
    ridge_init: float = 1.0,
) -> Dict:
    """Fit monotone Single-Index Model y = g(Z @ beta) + eps via alternating I-spline NNLS
    and damped Gauss-Newton updates.
    """
    N, P = Z.shape
    y = np.asarray(y, dtype=np.float64)
    y_mean = float(y.mean())
    y_c = y - y_mean

    # Init beta via ridge regression on y (fallback to rank-y if flat)
    ZtZ = Z.T @ Z
    beta = np.linalg.solve(ZtZ + ridge_init * np.eye(P), Z.T @ y_c)
    if np.linalg.norm(beta) < 1e-12:
        ranks = np.argsort(np.argsort(y)).astype(np.float64)
        ranks = (ranks - ranks.mean()) / (ranks.std() + 1e-8)
        beta = np.linalg.solve(ZtZ + ridge_init * np.eye(P), Z.T @ ranks)

    def fit_g_given_beta(b: np.ndarray):
        phi_raw = Z @ b
        mu_p = float(phi_raw.mean())
        sd_p = float(phi_raw.std())
        if sd_p < 1e-10:
            sd_p = 1.0
        phi = (phi_raw - mu_p) / sd_p
        knots = make_quantile_knots(phi, n_knots=n_knots)
        I_mat, M_mat = eval_ispline_basis(phi, knots)
        I_mean = I_mat.mean(axis=0)
        I_c = I_mat - I_mean
        coef, _ = nnls(I_c, y_c)
        c0 = y_mean - float(I_mean @ coef)
        yhat = c0 + I_mat @ coef
        deriv = M_mat @ coef
        mse = float(np.mean((y - yhat) ** 2))
        return phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse

    # Check sign orientation so g is non-decreasing
    phi_0 = Z @ beta
    if np.corrcoef(phi_0, y)[0, 1] < 0 if np.std(phi_0) > 1e-10 and np.std(y) > 1e-10 else False:
        beta = -beta

    phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse = fit_g_given_beta(beta)
    beta = beta / sd_p
    mu_p = float((Z @ beta).mean())
    sd_p = 1.0

    for _ in range(max_iter):
        r = y - yhat
        # Jacobian wrt beta: d_n * Z_n (using capped derivative to avoid single-point explosion)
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
                res_try = fit_g_given_beta(b_try)
                if res_try[8] < mse * (1.0 - 1e-6):
                    phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse = res_try
                    beta = b_try / sd_p
                    mu_p = float((Z @ beta).mean())
                    sd_p = 1.0
                    improved = True
                    break
            if improved:
                break
        if not improved:
            break

    # Fit smooth OOF-usable variance function log(sigma^2(phi)) via ridge on hinge basis of phi
    r2 = (y - yhat) ** 2
    var_knots = make_quantile_knots(phi, n_knots=10)
    H_var = eval_hinge_basis(phi, var_knots)
    H_var = np.column_stack([np.ones(N), H_var])
    med_r2 = float(np.median(r2)) + 1e-10
    log_r2 = np.log(r2 + 0.05 * med_r2)
    # Strong ridge for smooth variance estimate
    reg = np.eye(H_var.shape[1]) * 5.0
    reg[0, 0] = 0.0
    var_coef = np.linalg.solve(H_var.T @ H_var + reg, H_var.T @ log_r2)
    # Calibrate scale robustly via median(r2 / pred_s2), falling back to winsorized mean if >50% floor-censored
    pred_s2 = np.exp(np.clip(H_var @ var_coef, -20.0, 20.0))
    ratio_s2 = r2 / np.maximum(pred_s2, 1e-12)
    scale = float(np.median(ratio_s2))
    if not np.isfinite(scale) or scale <= 1e-12:
        q99_r = float(np.quantile(ratio_s2, 0.99))
        scale = float(np.mean(np.minimum(ratio_s2, max(q99_r, 1e-12))))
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
    """Predict (phi, yhat, deriv, sigma_hat) on new Z."""
    phi = Z @ model["beta"] - model["mu_p"]
    I_mat, M_mat = eval_ispline_basis(phi, model["knots"])
    yhat = model["c0"] + I_mat @ model["coef"]
    deriv = M_mat @ model["coef"]
    H_var = np.column_stack([np.ones(len(phi)), eval_hinge_basis(phi, model["var_knots"])])
    s2 = model["var_scale"] * np.exp(np.clip(H_var @ model["var_coef"], -20.0, 20.0))
    # Floor sigma to prevent dead-floor censored cells from blowing up inverse-SD weights
    s2_floor = max(1e-3 * model["y_var"], 1e-10)
    sigma_hat = np.sqrt(np.maximum(s2, s2_floor))
    return phi, yhat, deriv, sigma_hat


def fit_oof_sim(
    X: np.ndarray,
    y: np.ndarray,
    n_folds: int = 5,
    n_knots: int = 24,
    seed: int = 0,
) -> Dict:
    """K-fold cross-fitted monotone SIM producing strictly out-of-fold phi, yhat, deriv,
    sigma_hat, and per-site beta_oof (for computing OOF S_{-ij} in WEFT LD-balancing).
    """
    N, L = X.shape
    Z = encode_additive_design(X)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(N)
    fold_id = np.empty(N, dtype=np.int32)
    for k in range(n_folds):
        fold_id[perm[k::n_folds]] = k

    phi_oof = np.empty(N, dtype=np.float64)
    yhat_oof = np.empty(N, dtype=np.float64)
    deriv_oof = np.empty(N, dtype=np.float64)
    sigma_oof = np.empty(N, dtype=np.float64)
    # Store per-fold beta reshaped to (L, 4) centered site effects (with base 0 = 0)
    site_betas_folds = np.zeros((n_folds, L, 4), dtype=np.float64)
    models = []

    # Empirical allele frequencies matching encode_additive_design centering
    p_freqs = np.zeros((L, 4), dtype=np.float64)
    for l in range(L):
        xl = X[:, l]
        for a in range(4):
            p_freqs[l, a] = float(np.mean(xl == a))

    for k in range(n_folds):
        tr = fold_id != k
        va = fold_id == k
        m = fit_monotone_sim(Z[tr], y[tr], n_knots=n_knots)
        models.append(m)
        p, yh, d, sig = predict_monotone_sim(m, Z[va])
        phi_oof[va] = p
        yhat_oof[va] = yh
        deriv_oof[va] = d
        sigma_oof[va] = sig
        b_mat = m["beta"].reshape(L, 3)
        b_full = np.zeros((L, 4), dtype=np.float64)
        b_full[:, 1:4] = b_mat
        # Center each site's 4-allele effect by empirical allele frequencies so
        # site_betas_folds[k, l, X[n, l]] == Z[n, 3l:3l+3] @ beta_k[3l:3l+3] identically!
        b_full -= np.sum(b_full * p_freqs, axis=1, keepdims=True)
        site_betas_folds[k] = b_full

    # Also fit one shared monotone g_bar on (phi_oof, y) for guaranteed-M_add DR marginalization
    knots_bar = make_quantile_knots(phi_oof, n_knots=n_knots)
    I_bar, _ = eval_ispline_basis(phi_oof, knots_bar)
    I_mean = I_bar.mean(axis=0)
    y_mean = float(y.mean())
    coef_bar, _ = nnls(I_bar - I_mean, y - y_mean)
    c0_bar = y_mean - float(I_mean @ coef_bar)

    return {
        "Z": Z,
        "fold_id": fold_id,
        "phi_oof": phi_oof,
        "yhat_oof": yhat_oof,
        "deriv_oof": deriv_oof,
        "sigma_oof": sigma_oof,
        "site_betas_folds": site_betas_folds,
        "n_folds": n_folds,
        "g_bar": {"knots": knots_bar, "c0": c0_bar, "coef": coef_bar},
    }


# =============================================================================
# 3. Tier 2: GE-WEFT (Neyman-Orthogonal Shared-Link Wild-Bootstrap Score Test)
# =============================================================================

def _pair_interaction_cols(X: np.ndarray, i: int, j: int) -> np.ndarray:
    """9 centered interaction indicator columns for pair (i, j) on alphabet {0,1,2,3}."""
    xi = X[:, i]
    xj = X[:, j]
    Ai = np.column_stack([(xi == 1), (xi == 2), (xi == 3)]).astype(np.float64)
    Bj = np.column_stack([(xj == 1), (xj == 2), (xj == 3)]).astype(np.float64)
    Ai -= Ai.mean(axis=0, keepdims=True)
    Bj -= Bj.mean(axis=0, keepdims=True)
    # 9 pairwise products
    W = (Ai[:, :, None] * Bj[:, None, :]).reshape(len(X), 9)
    return W


def _sandwich_wald_and_boot(
    W_orth: np.ndarray,
    e: np.ndarray,
    e_boot: np.ndarray,
    rcond: float = 1e-4,
) -> Tuple[float, np.ndarray]:
    """Compute HC sandwich Wald statistic s^T V^+ s and exact matching wild-bootstrap vector.
    W_orth: (N, d), e: (N,), e_boot: (N, B).
    Note: With Rademacher wild multipliers (+1/-1), V = sum_n e_n^2 w_n w_n^T is IDENTICAL
    across all bootstrap draws, making studentized wild bootstrap exact & O(N*d*B)!
    """
    We = W_orth * e[:, None]  # (N, d)
    V = We.T @ We             # (d, d)
    # Stable spectral pseudoinverse
    eigvals, eigvecs = np.linalg.eigh(V)
    max_ev = float(eigvals[-1]) if len(eigvals) > 0 else 0.0
    if max_ev <= 1e-14:
        return 0.0, np.zeros(e_boot.shape[1], dtype=np.float64)
    keep = eigvals > rcond * max_ev
    inv_sqrt = np.zeros_like(eigvals)
    inv_sqrt[keep] = 1.0 / np.sqrt(eigvals[keep])
    # Whiten matrix A = V^{-1/2}: (d, k)
    A = eigvecs[:, keep] * inv_sqrt[keep][None, :]

    s_obs = W_orth.T @ e          # (d,)
    z_obs = A.T @ s_obs           # (k,)
    t_obs = float(z_obs @ z_obs)

    S_boot = W_orth.T @ e_boot    # (d, B)
    Z_boot = A.T @ S_boot         # (k, B)
    t_boot = np.sum(Z_boot * Z_boot, axis=0)
    return t_obs, t_boot


def run_ge_weft(
    X: np.ndarray,
    y: np.ndarray,
    oof: Optional[Dict] = None,
    n_boot: int = 400,
    n_folds: int = 5,
    seed: int = 0,
    xi: Optional[np.ndarray] = None,
) -> Dict:
    """Run Tier-2 GE-WEFT across all L*(L-1)/2 pairs with Westfall-Young max-T FWER."""
    N, L = X.shape
    if oof is None:
        oof = fit_oof_sim(X, y, n_folds=n_folds, seed=seed)

    Z = oof["Z"]
    phi = oof["phi_oof"]
    yhat = oof["yhat_oof"]
    deriv = oof["deriv_oof"]
    sigma = oof["sigma_oof"]
    fold_id = oof["fold_id"]

    # Inverse-SD variance-stabilizing weights (capped at 50x median to maintain high Kish n_eff)
    inv_sig = 1.0 / sigma
    med_w = float(np.median(inv_sig))
    psi = np.clip(inv_sig, 0.02 * med_w, 50.0 * med_w)

    # Neyman-orthogonal nuisance matrix U = [1, fold dummies, d_cap*Z, hinge(phi)]
    d_cap = np.minimum(deriv, np.quantile(deriv, 0.99) + 1e-8)
    hinge_knots = make_quantile_knots(phi, n_knots=28)
    H_phi = eval_hinge_basis(phi, hinge_knots)
    fold_dummies = np.column_stack([(fold_id == k).astype(np.float64) for k in range(1, oof["n_folds"])])
    U = np.column_stack([np.ones(N), fold_dummies, d_cap[:, None] * Z, H_phi])
    Uw = psi[:, None] * U

    # Orthonormal basis Q for Uw via SVD (handles any rank deficiency on flat plateaus cleanly)
    u_svd, s_svd, _ = np.linalg.svd(Uw, full_matrices=False)
    rank = int(np.sum(s_svd > 1e-9 * s_svd[0]))
    Q = u_svd[:, :rank]

    # Leverage HC2 scaling
    h_lev = np.sum(Q * Q, axis=1)
    hc2 = 1.0 / np.sqrt(np.maximum(1.0 - h_lev, 0.25))

    # Weighted, orthogonalized residual
    r_raw = y - yhat
    e_w = psi * r_raw
    e_orth = (e_w - Q @ (Q.T @ e_w)) * hc2

    # Shared observation-level Rademacher wild multipliers
    if xi is None:
        rng = np.random.default_rng(seed + 10007)
        xi = rng.choice(np.array([-1.0, 1.0]), size=(N, n_boot))
    e_boot = e_orth[:, None] * xi

    pairs = [(i, j) for i in range(L) for j in range(i + 1, L)]
    P = len(pairs)
    t_obs = np.zeros(P, dtype=np.float64)
    max_boot = np.zeros(n_boot, dtype=np.float64)

    for idx, (i, j) in enumerate(pairs):
        W = _pair_interaction_cols(X, i, j)
        Ww = psi[:, None] * W
        W_orth = Ww - Q @ (Q.T @ Ww)
        to, tb = _sandwich_wald_and_boot(W_orth, e_orth, e_boot)
        t_obs[idx] = to
        max_boot = np.maximum(max_boot, tb)

    p_fwer = (1.0 + np.sum(max_boot[None, :] >= t_obs[:, None], axis=1)) / (n_boot + 1.0)
    return {
        "pairs": pairs,
        "t_obs": t_obs,
        "p_fwer": p_fwer,
        "min_p_fwer": float(np.min(p_fwer)),
        "max_t_obs": float(np.max(t_obs)),
        "oof": oof,
    }


# =============================================================================
# 4. Tier 1: ACM-L2 + WEFT Entropy Balancing (LD) + Fast Cone Calibrators
# =============================================================================

def entropy_balance_weights(psi_cell: np.ndarray, target_mean: np.ndarray, ridge: float = 1e-3) -> np.ndarray:
    """Convex dual Amari I-projection (entropy balancing) for a single cell.

    Finds weights w_n >= 0, sum w_n = 1 minimizing KL(w || Uniform) subject to
    sum w_n psi_n ~ target_mean (ridge-regularized for finite-sample overlap safety).
    """
    n, d = psi_cell.shape
    if n <= 2:
        return np.full(n, 1.0 / max(n, 1), dtype=np.float64)
    D = psi_cell - target_mean[None, :]  # (n, d)
    lam = np.zeros(d, dtype=np.float64)
    eye_d = ridge * np.eye(d, dtype=np.float64)

    for _ in range(12):
        logits = D @ lam
        logits -= np.max(logits)
        ew = np.exp(logits)
        w = ew / np.sum(ew)
        grad = D.T @ w + ridge * lam
        if float(np.max(np.abs(grad))) < 1e-7:
            break
        # Weighted covariance Hessian + ridge
        Dw = D - (w @ D)[None, :]
        H = (Dw.T * w[None, :]) @ Dw + eye_d
        try:
            step = np.linalg.solve(H, grad)
        except np.linalg.LinAlgError:
            break
        # Backtracking line search on exact dual objective
        z0 = D @ lam
        z0m = float(np.max(z0))
        f0 = float(np.log(np.mean(np.exp(z0 - z0m))) + z0m + 0.5 * ridge * (lam @ lam))
        alpha = 1.0
        for _ls in range(6):
            l_try = lam - alpha * step
            z_try = D @ l_try
            zm = float(np.max(z_try))
            f_try = float(np.log(np.mean(np.exp(z_try - zm))) + zm + 0.5 * ridge * (l_try @ l_try))
            if f_try <= f0 + 1e-12:
                lam = l_try
                break
            alpha *= 0.5
        else:
            break

    logits = D @ lam
    logits -= np.max(logits)
    w = np.exp(logits)
    w /= np.sum(w)
    # Exact capped-simplex projection: enforce max(w) <= cap and sum(w) == 1
    cap = max(0.15, 5.0 / n)
    if cap < 1.0 and np.max(w) > cap:
        for _ in range(10):
            over = w > cap
            if not np.any(over):
                break
            rem = 1.0 - cap * float(np.sum(over))
            under_sum = float(np.sum(w[~over]))
            if rem <= 1e-15 or under_sum <= 1e-15:
                w = np.full(n, 1.0 / n, dtype=np.float64)
                break
            w[over] = cap
            w[~over] *= rem / under_sum
    return w


def _make_s_basis(s: np.ndarray) -> np.ndarray:
    """Smooth 5-feature basis of standardized S_{-ij} for WEFT LD entropy balancing."""
    sd = float(np.std(s))
    if sd < 1e-10:
        return np.zeros((len(s), 1), dtype=np.float64)
    z = (s - float(np.mean(s))) / sd
    zc = np.clip(z, -3.0, 3.0)
    q25, q50, q75 = np.quantile(zc, [0.25, 0.50, 0.75])
    B = np.column_stack([
        zc,
        zc * zc,
        np.maximum(0.0, zc - q25),
        np.maximum(0.0, zc - q50),
        np.maximum(0.0, zc - q75),
    ])
    # Standardize columns for well-conditioned Newton step
    B -= B.mean(axis=0, keepdims=True)
    bsd = B.std(axis=0, keepdims=True)
    B = np.where(bsd > 1e-8, B / np.maximum(bsd, 1e-8), 0.0)
    return B


def _gms_snap_projection(
    proj_4x4: np.ndarray,
    W_4x4: np.ndarray,
    state: Tuple[int, int, int],
    projector: ACM4x4Projector,
    kappa: float,
) -> np.ndarray:
    """Snap near-tied adjacent levels in proj_4x4 along its optimal cone order (GMS)."""
    rp, cp, k = state
    rperm = projector.perms24[rp]
    cperm = projector.perms24[cp]
    ord_k = projector.canon_ords[k]

    Mp = proj_4x4[np.ix_(rperm, cperm)].ravel()[ord_k]
    Wp = W_4x4[np.ix_(rperm, cperm)].ravel()[ord_k]

    # Build initial blocks of identical values
    blocks = []  # each: [sum_wm, sum_w, indices_list]
    for pos in range(16):
        val = float(Mp[pos])
        wt = float(Wp[pos])
        if blocks and abs(val - blocks[-1][0] / blocks[-1][1]) <= 1e-10:
            blocks[-1][0] += wt * val
            blocks[-1][1] += wt
            blocks[-1][2].append(pos)
        else:
            blocks.append([wt * val, wt, [pos]])

    # Greedily merge closest adjacent pair with z-gap < kappa
    while len(blocks) > 1:
        best_g = -1
        best_z = float("inf")
        for g in range(len(blocks) - 1):
            m1 = blocks[g][0] / blocks[g][1]
            m2 = blocks[g + 1][0] / blocks[g + 1][1]
            se = np.sqrt(1.0 / blocks[g][1] + 1.0 / blocks[g + 1][1])
            z = (m2 - m1) / max(se, 1e-12)
            if z < best_z:
                best_z = z
                best_g = g
        if best_z < kappa:
            blocks[best_g][0] += blocks[best_g + 1][0]
            blocks[best_g][1] += blocks[best_g + 1][1]
            blocks[best_g][2].extend(blocks[best_g + 1][2])
            blocks.pop(best_g + 1)
        else:
            break

    snapped_ord = np.empty(16, dtype=np.float64)
    for swm, sw, idxs in blocks:
        m = swm / sw
        for pos in idxs:
            snapped_ord[pos] = m

    Mp_out = np.empty(16, dtype=np.float64)
    Mp_out[ord_k] = snapped_ord
    Mp_out = Mp_out.reshape(4, 4)
    out = np.empty((4, 4), dtype=np.float64)
    out[np.ix_(rperm, cperm)] = Mp_out
    return out


def _marginal_boundary_centers(mu: np.ndarray, W: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Row-only (beta=0) and col-only (alpha=0) boundary matrices in M_add."""
    row_m = np.sum(W * mu, axis=1, keepdims=True) / np.sum(W, axis=1, keepdims=True)
    col_m = np.sum(W * mu, axis=0, keepdims=True) / np.sum(W, axis=0, keepdims=True)
    return np.broadcast_to(row_m, (4, 4)).copy(), np.broadcast_to(col_m, (4, 4)).copy()


def compute_pair_cell_stats(
    X: np.ndarray,
    y: np.ndarray,
    i: int,
    j: int,
    oof: Optional[Dict] = None,
    use_ld_balancing: bool = True,
) -> Tuple[np.ndarray, np.ndarray, List[np.ndarray], List[np.ndarray], np.ndarray]:
    """Compute Doubly-Robust WEFT-balanced cell means mu_4x4, sandwich variances var_4x4,
    cell index lists, cell weights, and per-observation centered residuals y_eff (N,)
    for pair (i, j).

    When use_ld_balancing=True and oof is provided, uses Doubly-Robust (AIPW) WEFT
    Marginalization:
      mu_DR(a,b) = E_{s ~ P*(S_{-ij})}[g_bar(b_i(a) + b_j(b) + s)]
                   + sum_{n in C_{ab}} w_n^{EB} * (Y_n - yhat_oof_n),
    where the first term lies strictly in M_add(4x4) identically and the second term
    is both entropy-balanced over P*(S_{-ij}) AND variance-reduced by subtracting yhat_oof!
    """
    N = len(y)
    cell_code = X[:, i] * 4 + X[:, j]

    if use_ld_balancing and oof is not None:
        fold_id = oof["fold_id"]
        site_betas = oof["site_betas_folds"]  # (K, L, 4)
        bi = site_betas[fold_id, i, X[:, i]]
        bj = site_betas[fold_id, j, X[:, j]]
        s_rest = oof["phi_oof"] - bi - bj
        psi_all = _make_s_basis(s_rest)
        target_mean = np.zeros(psi_all.shape[1], dtype=np.float64)

        # Guaranteed-M_add g-computation baseline over 64 midpoint quantile points of P*(S_{-ij})
        mean_bi = site_betas[:, i, :].mean(axis=0)  # (4,)
        mean_bj = site_betas[:, j, :].mean(axis=0)  # (4,)
        s_grid = np.quantile(s_rest, (np.arange(64) + 0.5) / 64.0)
        gb = oof["g_bar"]
        g_base = np.zeros(16, dtype=np.float64)
        for a in range(4):
            for b in range(4):
                phi_ab = mean_bi[a] + mean_bj[b] + s_grid
                I_ab, _ = eval_ispline_basis(phi_ab, gb["knots"])
                g_base[a * 4 + b] = float(np.mean(gb["c0"] + I_ab @ gb["coef"]))
        y_res = y - oof["yhat_oof"]
    else:
        psi_all = None
        target_mean = None
        g_base = np.zeros(16, dtype=np.float64)
        y_res = y

    mu = np.zeros(16, dtype=np.float64)
    var = np.zeros(16, dtype=np.float64)
    cell_idx_list: List[np.ndarray] = []
    cell_w_list: List[np.ndarray] = []
    res_centered = np.zeros(N, dtype=np.float64)

    for c in range(16):
        idx = np.flatnonzero(cell_code == c)
        cell_idx_list.append(idx)
        n_c = len(idx)
        if n_c == 0:
            cell_w_list.append(np.empty(0, dtype=np.float64))
            mu[c] = g_base[c] if (use_ld_balancing and oof is not None) else float(np.mean(y))
            var[c] = float(np.var(y_res)) + 1.0
            continue
        yc = y_res[idx]
        if psi_all is not None and n_c >= 8:
            w = entropy_balance_weights(psi_all[idx], target_mean, ridge=1e-2)
        else:
            w = np.full(n_c, 1.0 / n_c, dtype=np.float64)
        cell_w_list.append(w)
        r_bar = float(w @ yc)
        mu[c] = g_base[c] + r_bar
        res_centered[idx] = yc - r_bar
        sum_w2 = float(np.sum(w * w))
        denom = max(1.0 - sum_w2, 0.2)
        v_c = float(np.sum((w * w) * ((yc - r_bar) ** 2))) / denom
        var[c] = v_c

    pos_vars = var[var > 1e-12]
    v_med = float(np.median(pos_vars)) if len(pos_vars) > 0 else float(np.var(y_res)) / max(N / 16.0, 1.0)
    v_floor = max(1e-3 * v_med, 1e-10)
    var = np.maximum(var, v_floor)

    return mu.reshape(4, 4), var.reshape(4, 4), cell_idx_list, cell_w_list, res_centered


def run_acm_l2(
    X: np.ndarray,
    y: np.ndarray,
    projector: ACM4x4Projector,
    oof: Optional[Dict] = None,
    use_ld_balancing: bool = True,
    n_boot: int = 250,
    seed: int = 0,
    xi: Optional[np.ndarray] = None,
    calibrators: Tuple[str, ...] = ("plugin", "gms", "envelope"),
    fast_max_only: bool = True,
    target_pair_idx: Optional[int] = None,
) -> Dict:
    """Run Tier-1 ACM-L2 across all L*(L-1)/2 pairs with exact cone projection,
    WEFT LD-balancing, and single-bootstrap cone-boundary calibrators.

    If fast_max_only=True, uses the exact mathematical lower-abort short-circuit
    at tau = max_p T_p (guaranteed bit-for-bit identical FWER decision for max_p T_p,
    and exact for all pairs with T_p >= tau; for power checks on top pairs, use
    lower_abort = min(top-5 T_p) or fast_max_only=False).
    """
    N, L = X.shape
    if use_ld_balancing and oof is None:
        oof = fit_oof_sim(X, y, n_folds=5, seed=seed)

    pairs = [(i, j) for i in range(L) for j in range(i + 1, L)]
    P = len(pairs)

    if xi is None:
        rng = np.random.default_rng(seed + 20011)
        xi = rng.choice(np.array([-1.0, 1.0]), size=(N, n_boot))

    t_obs = np.zeros(P, dtype=np.float64)
    projs = []
    states = []
    Ws = []
    mus = []
    cell_idxs_all = []
    cell_ws_all = []
    res_cent_all = []

    for idx, (i, j) in enumerate(pairs):
        mu, var, c_idxs, c_ws, r_cent = compute_pair_cell_stats(
            X, y, i, j, oof=oof, use_ld_balancing=use_ld_balancing
        )
        W = 1.0 / var
        sse, proj, st = projector.project_with_state(mu, W)
        t_obs[idx] = sse
        projs.append(proj)
        states.append(st)
        Ws.append(W)
        mus.append(mu)
        cell_idxs_all.append(c_idxs)
        cell_ws_all.append(c_ws)
        res_cent_all.append(r_cent)

    max_t_obs = float(np.max(t_obs))
    # GMS tuning parameter kappa_n = sqrt(log(N / 16)) clipped to [2.2, 3.5]
    kappa = float(np.clip(np.sqrt(np.log(max(N / 16.0, 10.0))), 2.2, 3.5))
    need_plug = ("plugin" in calibrators) or ("envelope" in calibrators)
    need_gms = ("gms" in calibrators) or ("envelope" in calibrators)
    need_env = "envelope" in calibrators
    pair_order = np.argsort(-t_obs) if fast_max_only else np.arange(P)

    def eval_max_exceedance(tau: float) -> Dict[str, np.ndarray]:
        """Exact indicator (max_p T_p^{*(b)} >= tau) for each calibrator using
        exact lower-abort + active-bootstrap short-circuiting."""
        mb = {cal: np.zeros(n_boot, dtype=np.float64) for cal in calibrators}
        if tau <= 1e-12:
            return {cal: np.ones(n_boot, dtype=bool) for cal in calibrators}
        la = tau * (1.0 - 1e-12) if fast_max_only else 0.0
        us = tau * (1.0 + 1e-12) if fast_max_only else float("inf")
        for idx in pair_order:
            act_plug = (mb["plugin"] < us) if "plugin" in calibrators else np.zeros(n_boot, dtype=bool)
            act_gms = (mb["gms"] < us) if "gms" in calibrators else np.zeros(n_boot, dtype=bool)
            act_env = (mb["envelope"] < us) if "envelope" in calibrators else np.zeros(n_boot, dtype=bool)
            any_act = act_plug | act_gms | act_env
            if not np.any(any_act):
                break

            mu = mus[idx]
            W = Ws[idx]
            proj = projs[idx]
            st = states[idx]
            c_idxs = cell_idxs_all[idx]
            c_ws = cell_ws_all[idx]
            r_cent = res_cent_all[idx]

            act_idx = np.flatnonzero(any_act)
            eps_b = np.zeros((len(act_idx), 16), dtype=np.float64)
            for c in range(16):
                ci = c_idxs[c]
                if len(ci) == 0:
                    continue
                cw = c_ws[c]
                sum_w2 = float(np.sum(cw * cw))
                scale = 1.0 / np.sqrt(max(1.0 - sum_w2, 0.2))
                rc = r_cent[ci] * cw * scale
                eps_b[:, c] = rc @ xi[np.ix_(ci, act_idx)]

            if need_plug:
                sub_pos = np.flatnonzero((act_plug | act_env)[act_idx])
                if len(sub_pos) > 0:
                    sse_p = projector.project_batch_lower_abort(
                        proj.ravel()[None, :] + eps_b[sub_pos], W, lower_abort=la, hint_state=st
                    )
                    g_idx = act_idx[sub_pos]
                    if "plugin" in calibrators:
                        mb["plugin"][g_idx] = np.maximum(mb["plugin"][g_idx], sse_p)
                    if need_env:
                        mb["envelope"][g_idx] = np.maximum(mb["envelope"][g_idx], sse_p)

            if need_gms:
                act_env_now = (mb["envelope"] < us) if need_env else np.zeros(n_boot, dtype=bool)
                sub_pos = np.flatnonzero((act_gms | act_env_now)[act_idx])
                if len(sub_pos) > 0:
                    gms_center = _gms_snap_projection(proj, W, st, projector, kappa=kappa)
                    sse_g = projector.project_batch_lower_abort(
                        gms_center.ravel()[None, :] + eps_b[sub_pos], W, lower_abort=la, hint_state=st
                    )
                    g_idx = act_idx[sub_pos]
                    if "gms" in calibrators:
                        mb["gms"][g_idx] = np.maximum(mb["gms"][g_idx], sse_g)
                    if need_env:
                        mb["envelope"][g_idx] = np.maximum(mb["envelope"][g_idx], sse_g)

            if need_env:
                sub_pos = np.flatnonzero((mb["envelope"] < us)[act_idx])
                if len(sub_pos) > 0:
                    row_c, col_c = _marginal_boundary_centers(mu, W)
                    g_idx = act_idx[sub_pos]
                    sse_r = projector.project_batch_lower_abort(
                        row_c.ravel()[None, :] + eps_b[sub_pos], W, lower_abort=la, hint_state=st
                    )
                    mb["envelope"][g_idx] = np.maximum(mb["envelope"][g_idx], sse_r)
                    sub_pos2 = np.flatnonzero((mb["envelope"] < us)[act_idx])
                    if len(sub_pos2) > 0:
                        g_idx2 = act_idx[sub_pos2]
                        sse_c = projector.project_batch_lower_abort(
                            col_c.ravel()[None, :] + eps_b[sub_pos2], W, lower_abort=la, hint_state=st
                        )
                        mb["envelope"][g_idx2] = np.maximum(mb["envelope"][g_idx2], sse_c)
        return {cal: (mb[cal] >= tau) for cal in calibrators}

    res_cal = {}
    if fast_max_only and target_pair_idx is not None and P > 1:
        # Evaluate target threshold and max_other threshold separately (each takes ~0.5s, 100% exact!)
        t_targ = float(t_obs[target_pair_idx])
        other_idxs = [k for k in range(P) if k != target_pair_idx]
        max_other_idx = other_idxs[int(np.argmax(t_obs[other_idxs]))]
        t_other = float(t_obs[max_other_idx])
        exc_targ = eval_max_exceedance(t_targ)
        exc_other = eval_max_exceedance(t_other)
        for cal in calibrators:
            p_vec = np.ones(P, dtype=np.float64)
            p_vec[target_pair_idx] = (1.0 + float(np.sum(exc_targ[cal]))) / (n_boot + 1.0)
            p_vec[max_other_idx] = (1.0 + float(np.sum(exc_other[cal]))) / (n_boot + 1.0)
            res_cal[cal] = {
                "p_fwer": p_vec,
                "min_p_fwer": float(np.min(p_vec)),
            }
    elif fast_max_only:
        exc_max = eval_max_exceedance(max_t_obs)
        max_idx = int(np.argmax(t_obs))
        for cal in calibrators:
            p_vec = np.ones(P, dtype=np.float64)
            p_vec[max_idx] = (1.0 + float(np.sum(exc_max[cal]))) / (n_boot + 1.0)
            res_cal[cal] = {
                "p_fwer": p_vec,
                "min_p_fwer": float(p_vec[max_idx]),
            }
    else:
        # Full exact p-value vector for all P pairs
        mb_full = {cal: np.zeros(n_boot, dtype=np.float64) for cal in calibrators}
        for idx in range(P):
            mu, W, proj, st = mus[idx], Ws[idx], projs[idx], states[idx]
            c_idxs, c_ws, r_cent = cell_idxs_all[idx], cell_ws_all[idx], res_cent_all[idx]
            eps_b = np.zeros((n_boot, 16), dtype=np.float64)
            for c in range(16):
                ci = c_idxs[c]
                if len(ci) == 0:
                    continue
                cw = c_ws[c]
                scale = 1.0 / np.sqrt(max(1.0 - float(np.sum(cw * cw)), 0.2))
                eps_b[:, c] = (r_cent[ci] * cw * scale) @ xi[ci, :]
            if need_plug:
                sp = projector.project_batch_lower_abort(proj.ravel()[None, :] + eps_b, W, 0.0, st)
                if "plugin" in calibrators: mb_full["plugin"] = np.maximum(mb_full["plugin"], sp)
                if need_env: mb_full["envelope"] = np.maximum(mb_full["envelope"], sp)
            if need_gms:
                gc = _gms_snap_projection(proj, W, st, projector, kappa=kappa)
                sg = projector.project_batch_lower_abort(gc.ravel()[None, :] + eps_b, W, 0.0, st)
                if "gms" in calibrators: mb_full["gms"] = np.maximum(mb_full["gms"], sg)
                if need_env: mb_full["envelope"] = np.maximum(mb_full["envelope"], sg)
            if need_env:
                rc, cc = _marginal_boundary_centers(mu, W)
                sr = projector.project_batch_lower_abort(rc.ravel()[None, :] + eps_b, W, 0.0, st)
                sc = projector.project_batch_lower_abort(cc.ravel()[None, :] + eps_b, W, 0.0, st)
                mb_full["envelope"] = np.maximum(mb_full["envelope"], np.maximum(sr, sc))
        for cal in calibrators:
            mb = mb_full[cal]
            p_fwer = (1.0 + np.sum(mb[None, :] >= t_obs[:, None], axis=1)) / (n_boot + 1.0)
            res_cal[cal] = {"p_fwer": p_fwer, "min_p_fwer": float(np.min(p_fwer))}

    return {
        "pairs": pairs,
        "t_obs": t_obs,
        "max_t_obs": max_t_obs,
        "calibrators": res_cal,
    }


# =============================================================================
# 5. Baselines: Standard WEFT ANOVA, Log-ANOVA, Carlson 2x2 Rank-Inversion
# =============================================================================

def run_weft_anova(
    X: np.ndarray,
    y: np.ndarray,
    n_boot: int = 400,
    seed: int = 0,
    log_transform: bool = False,
    xi: Optional[np.ndarray] = None,
) -> Dict:
    """Standard WEFT raw-scale (or log-scale) Order-2 Wald + wild bootstrap baseline."""
    N, L = X.shape
    y_use = np.asarray(y, dtype=np.float64)
    if log_transform:
        ymin = float(np.min(y_use))
        shift = (1e-3 * max(float(np.std(y_use)), 1.0) - ymin) if ymin <= 0 else 0.0
        y_use = np.log(y_use + shift)

    Z = encode_additive_design(X)
    U = np.column_stack([np.ones(N), Z])
    u_svd, s_svd, _ = np.linalg.svd(U, full_matrices=False)
    rank = int(np.sum(s_svd > 1e-9 * s_svd[0]))
    Q = u_svd[:, :rank]
    h_lev = np.sum(Q * Q, axis=1)
    hc2 = 1.0 / np.sqrt(np.maximum(1.0 - h_lev, 0.25))
    e_orth = (y_use - Q @ (Q.T @ y_use)) * hc2

    if xi is None:
        rng = np.random.default_rng(seed + 30013)
        xi = rng.choice(np.array([-1.0, 1.0]), size=(N, n_boot))
    e_boot = e_orth[:, None] * xi

    pairs = [(i, j) for i in range(L) for j in range(i + 1, L)]
    P = len(pairs)
    t_obs = np.zeros(P, dtype=np.float64)
    max_boot = np.zeros(n_boot, dtype=np.float64)

    for idx, (i, j) in enumerate(pairs):
        W = _pair_interaction_cols(X, i, j)
        W_orth = W - Q @ (Q.T @ W)
        to, tb = _sandwich_wald_and_boot(W_orth, e_orth, e_boot)
        t_obs[idx] = to
        max_boot = np.maximum(max_boot, tb)

    p_fwer = (1.0 + np.sum(max_boot[None, :] >= t_obs[:, None], axis=1)) / (n_boot + 1.0)
    return {
        "pairs": pairs,
        "t_obs": t_obs,
        "p_fwer": p_fwer,
        "min_p_fwer": float(np.min(p_fwer)),
    }


def _carlson_2x2_stat(mu: np.ndarray, var: np.ndarray) -> float:
    """Carlson-style 2x2 rank-inversion statistic across all 36 2x2 submatrices:
    A 2x2 submatrix (a1,a2) x (b1,b2) exhibits crossover rank-inversion iff BOTH
    row differences have strictly opposite signs AND column differences have strictly
    opposite signs, i.e., either (m11 > m12 & m22 > m21) OR (m12 > m11 & m21 > m22)
    (and likewise for columns). Stat = max over all 36 submatrices of
    max(min(z(11-12), z(22-21), z(11-21), z(22-12)),
        min(z(12-11), z(21-22), z(12-22), z(21-11))).
    Wait: strict single-cancellation violation on 2x2 only requires ONE pair of
    rows to flip column order (e.g. m11 > m12 and m21 < m22) OR one pair of cols
    to flip row order! So test max over all 36 2x2 submatrices of:
      row-flip: max(min(z(m11-m12), z(m22-m21)), min(z(m12-m11), z(m21-m22)))
      col-flip: max(min(z(m11-m21), z(m22-m12)), min(z(m21-m11), z(m12-m22)))
    """
    best = 0.0
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            for b1 in range(4):
                for b2 in range(b1 + 1, 4):
                    m11, m12 = mu[a1, b1], mu[a1, b2]
                    m21, m22 = mu[a2, b1], mu[a2, b2]
                    v11, v12 = var[a1, b1], var[a1, b2]
                    v21, v22 = var[a2, b1], var[a2, b2]
                    # Row-order inversions
                    zr1 = (m11 - m12) / np.sqrt(v11 + v12)
                    zr2 = (m22 - m21) / np.sqrt(v22 + v21)
                    s_r = max(min(zr1, zr2), min(-zr1, -zr2))
                    # Col-order inversions
                    zc1 = (m11 - m21) / np.sqrt(v11 + v21)
                    zc2 = (m22 - m12) / np.sqrt(v22 + v12)
                    s_c = max(min(zc1, zc2), min(-zc1, -zc2))
                    val = max(s_r, s_c)
                    if val > best:
                        best = val
    return float(best)


def run_carlson_rank_inversion(X: np.ndarray, y: np.ndarray) -> Dict:
    """Carlson-style 2x2 rank-inversion FWER test (unbalanced marginal cells + Bonferroni
    over P * 36 * 4 directed 2x2 sign-inversion events, matching intersection-union bound)."""
    from scipy.stats import norm

    N, L = X.shape
    pairs = [(i, j) for i in range(L) for j in range(i + 1, L)]
    P = len(pairs)
    t_obs = np.zeros(P, dtype=np.float64)
    for idx, (i, j) in enumerate(pairs):
        mu, var, _, _, _ = compute_pair_cell_stats(X, y, i, j, oof=None, use_ld_balancing=False)
        t_obs[idx] = _carlson_2x2_stat(mu, var)

    # Under H0 (no sign flip), for each directed flip event min(Z1, Z2) <= Z_binding ~ N(0,1),
    # so P(min(Z1, Z2) >= t) <= 1 - Phi(t); union bound over P * 36 * 4 directed flips!
    # (Notice: this is conservative under i.i.d. H0, and tests whether LD breaks it!)
    p_raw = norm.sf(t_obs)
    p_fwer = np.minimum(1.0, p_raw * (P * 36 * 4))
    return {
        "pairs": pairs,
        "t_obs": t_obs,
        "p_fwer": p_fwer,
        "min_p_fwer": float(np.min(p_fwer)),
    }

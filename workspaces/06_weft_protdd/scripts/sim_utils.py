#!/usr/bin/env python3
"""Self-contained Monotone I-Spline SIM & Sandwich Wald Utilities for WEFT-ProtDD (Track 06).

Snapshotted from workspaces/04_weft_scalefree/scripts/scalefree_engine.py (post-review
commit b0ab040) per AGENTS.md §1 so Chat 6 (`06_weft_protdd`) is 100% decoupled from
concurrent refactors in Chat 5 (`04_weft_scalefree`).
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np
from scipy.optimize import nnls


def eval_ispline_basis(x: np.ndarray, knots: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Evaluate C^1 piecewise-quadratic I-splines I_k(x) and exact derivatives M_k(x) >= 0."""
    x = np.asarray(x, dtype=np.float64)
    t = np.asarray(knots, dtype=np.float64)
    n = len(x)
    K = len(t)
    assert K >= 3 and np.all(np.diff(t) > 0), "Need >= 3 strictly increasing knots"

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
    M_mat[m_hi, 0] = 0.0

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

    phi_0 = Z @ beta
    if np.corrcoef(phi_0, y)[0, 1] < 0 if np.std(phi_0) > 1e-10 and np.std(y) > 1e-10 else False:
        beta = -beta

    phi, mu_p, sd_p, knots, c0, coef, yhat, deriv, mse = fit_g_given_beta(beta)
    beta = beta / sd_p
    mu_p = float((Z @ beta).mean())
    sd_p = 1.0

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

    r2 = (y - yhat) ** 2
    var_knots = make_quantile_knots(phi, n_knots=10)
    H_var = eval_hinge_basis(phi, var_knots)
    H_var = np.column_stack([np.ones(N), H_var])
    med_r2 = float(np.median(r2)) + 1e-10
    log_r2 = np.log(r2 + 0.05 * med_r2)
    reg = np.eye(H_var.shape[1]) * 5.0
    reg[0, 0] = 0.0
    var_coef = np.linalg.solve(H_var.T @ H_var + reg, H_var.T @ log_r2)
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
    s2_floor = max(1e-3 * model["y_var"], 1e-10)
    sigma_hat = np.sqrt(np.maximum(s2, s2_floor))
    return phi, yhat, deriv, sigma_hat


def _sandwich_wald_and_boot(
    W_orth: np.ndarray,
    e: np.ndarray,
    e_boot: np.ndarray,
    rcond: float = 1e-4,
) -> Tuple[float, np.ndarray]:
    """Compute HC sandwich Wald statistic s^T V^+ s and exact matching wild-bootstrap vector."""
    We = W_orth * e[:, None]
    V = We.T @ We
    eigvals, eigvecs = np.linalg.eigh(V)
    max_ev = float(eigvals[-1]) if len(eigvals) > 0 else 0.0
    if max_ev <= 1e-14:
        return 0.0, np.zeros(e_boot.shape[1], dtype=np.float64)
    keep = eigvals > rcond * max_ev
    inv_sqrt = np.zeros_like(eigvals)
    inv_sqrt[keep] = 1.0 / np.sqrt(eigvals[keep])
    A = eigvecs[:, keep] * inv_sqrt[keep][None, :]

    s_obs = W_orth.T @ e
    z_obs = A.T @ s_obs
    t_obs = float(z_obs @ z_obs)

    S_boot = W_orth.T @ e_boot
    Z_boot = A.T @ S_boot
    t_boot = np.sum(Z_boot * Z_boot, axis=0)
    return t_obs, t_boot

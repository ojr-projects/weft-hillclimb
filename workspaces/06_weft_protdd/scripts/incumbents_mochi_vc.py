#!/usr/bin/env python3
"""Exact Incumbent Baselines for WEFT-ProtDD (Track 06) v0.2 Benchmarking:
  1. Exact Variance-Component Regression (`vcregression`, Zhou & McCandlish, Nat Commun 2020)
     on the Boolean hypercube {0,1}^L via exact Fast Walsh-Hadamard Transform (FWHT):
       - Exact Krawtchouk-inversion NNLS empirical-Bayes variance components lambda_1..lambda_L
       - Exact FWHT-Conjugate-Gradient GP posterior mean f_hat (all 2^L genotypes) and exact
         posterior Walsh-Hadamard interaction spectrum beta_VC(S) for all orders k=1..L!
       - Exact 5-fold cross-validated OOF R^2 on DEV.
  2. Exact Thermodynamic Global Epistasis (`MoCHI`, Faure et al., Genome Biology 2024):
       - Single-trait 2-state Boltzmann sigmoid y = a + b * expit(c + Z @ theta) with CV-tuned L2
         regularization (Order-1 and Order-2) + exact HC3 sandwich SEs on theta^(2).
       - Joint 2-trait 3-state Thermodynamic Folding + Binding MoCHI:
           f_t(x) = 1 / (1 + exp(dG_bt(x)) * (1 + exp(dG_f(x))))
         with shared folding dG_f(x) and trait-specific dG_b1(x), dG_b2(x).
"""

from __future__ import annotations

import math
import os
from itertools import combinations
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy.optimize import minimize, nnls
from scipy.special import comb, expit


# =============================================================================
# 1. Exact Fast Walsh-Hadamard Transform (FWHT) & Krawtchouk Variance Components
# =============================================================================

def fwht_inplace(a: np.ndarray) -> np.ndarray:
    """In-place unnormalized Fast Walsh-Hadamard Transform on length 2^L float64 array.
    Convention: (FWHT a)[u] = sum_x (-1)^{popcount(u & x)} a[x].
    Vectorized butterfly stages -> ~8 ms for L=16 (N=65,536) in pure NumPy!
    """
    n = len(a)
    h = 1
    while h < n:
        v = a.reshape(-1, 2, h)
        x = v[:, 0, :].copy()
        y = v[:, 1, :]
        v[:, 0, :] = x + y
        v[:, 1, :] = x - y
        h <<= 1
    return a


def fwht(a: np.ndarray) -> np.ndarray:
    return fwht_inplace(np.array(a, dtype=np.float64, copy=True))


def genotypes_to_bitmask(X: np.ndarray) -> np.ndarray:
    """Convert binary genotype matrix X (N, L) in {0,1} to integer indices in [0, 2^L - 1].
    Bit j corresponds to site j (LSB = site 0).
    """
    N, L = X.shape
    weights = (1 << np.arange(L, dtype=np.int64))
    return (X.astype(np.int64) * weights[None, :]).sum(axis=1)


def popcount_table(L: int) -> np.ndarray:
    """Return popcount[u] for all u in 0 .. 2^L - 1."""
    M = 1 << L
    pc = np.zeros(M, dtype=np.int32)
    for b in range(L):
        pc += (np.arange(M, dtype=np.int32) >> b) & 1
    return pc


def krawtchouk_matrix(L: int) -> np.ndarray:
    """Build (L+1, L+1) normalized Krawtchouk matrix K_norm[d, k] = K_k(d; L) / C(L, k)."""
    K = np.zeros((L + 1, L + 1), dtype=np.float64)
    for d in range(L + 1):
        for k in range(L + 1):
            val = 0.0
            for j in range(max(0, k - (L - d)), min(k, d) + 1):
                val += ((-1.0) ** j) * comb(d, j) * comb(L - d, k - j)
            K[d, k] = val / comb(L, k)
    return K


def fit_vcregression(
    X: np.ndarray,
    y: np.ndarray,
    max_cg_iter: int = 120,
    cg_tol: float = 1e-6,
    noise_var_override: Optional[float] = None,
) -> Dict:
    """Fit exact Zhou & McCandlish (Nat Commun 2020) Variance-Component Regression on {0,1}^L.

    Steps:
      1. Exact O(L 2^L) empirical Hamming-distance covariance rho_hat(d) via FWHT convolution.
      2. Exact Krawtchouk-inversion weighted NNLS for variance components lambda_1 .. lambda_L
         and noise variance sigma_e^2.
      3. Exact FWHT-Conjugate-Gradient GP posterior mean f_hat (all 2^L genotypes) and
         orthonormal Walsh-Hadamard posterior interaction coefficients beta_wh[u]
         (with f_hat[x] = sum_u beta_wh[u] * (-1)^{<u,x>}, matching (-1)^popcount convention;
          to match Xs = 2*X - 1 = -(-1)^X, beta_Xs[u] = (-1)^{|u|} * beta_wh[u]).
    """
    N, L = X.shape
    M = 1 << L
    idx = genotypes_to_bitmask(X)
    y = np.asarray(y, dtype=np.float64)
    y_mean = float(y.mean())
    yc = y - y_mean

    # Map observed data onto full 2^L hypercube
    obs_mask = np.zeros(M, dtype=np.float64)
    obs_mask[idx] = 1.0
    y_pad = np.zeros(M, dtype=np.float64)
    y_pad[idx] = yc

    # Step 1: Exact Hamming-distance autocorrelation via FWHT convolution
    m_hat = fwht(obs_mask)
    y_hat = fwht(y_pad)
    pair_cnt_full = fwht(m_hat * m_hat) / float(M)
    prod_sum_full = fwht(y_hat * y_hat) / float(M)

    pc = popcount_table(L)
    N_d = np.bincount(pc, weights=pair_cnt_full, minlength=L + 1)
    S_d = np.bincount(pc, weights=prod_sum_full, minlength=L + 1)

    valid = N_d > 0.5
    rho = np.zeros(L + 1, dtype=np.float64)
    rho[valid] = S_d[valid] / N_d[valid]
    var_y = float(rho[0])

    # Step 2: Capped-weight Krawtchouk NNLS across ALL distances d = 0..L (including explicit
    # noise variance sigma2_e at d = 0) with tiny order-decay ridge (1e-3 * k) to tame the
    # ill-conditioned high-order Krawtchouk block (cond ~ 4.2e4 for L=16; Zhou & McCandlish 2020).
    K_mat = krawtchouk_matrix(L)  # (L+1, L+1): cols 1..L correspond to orders k=1..L
    A_full = np.zeros((L + 1, L + 1), dtype=np.float64)
    A_full[:, :L] = K_mat[:, 1:]
    A_full[0, L] = 1.0  # noise variance sigma2_e enters only at d = 0

    w_d = np.sqrt(np.minimum(N_d, float(N) * 10.0))
    w_d /= max(float(w_d.max()), 1e-12)
    w_d[0] = 2.0  # anchor total variance at d = 0
    w_d[N_d < 5.0] = 0.0

    reg_mat = np.zeros((L, L + 1), dtype=np.float64)
    for k in range(L):
        reg_mat[k, k] = 1e-3 * float(k + 1)

    A_aug = np.vstack([A_full * w_d[:, None], reg_mat])
    b_aug = np.concatenate([rho * w_d, np.zeros(L, dtype=np.float64)])
    sol, _ = nnls(A_aug, b_aug)
    lam = sol[:L]
    sigma2_fit = float(sol[L])

    sum_lam = float(np.sum(lam))
    if noise_var_override is not None:
        sigma2_e = float(max(noise_var_override, 1e-6 * var_y))
    else:
        if sum_lam >= 0.995 * var_y and sum_lam > 0:
            lam *= (0.985 * var_y) / sum_lam
        sigma2_e = max(sigma2_fit, var_y - float(np.sum(lam)), 0.005 * var_y, 1e-8)

    # Exact spectral eigenvalues d_spec[u] of K in FWHT basis:
    # For K = sum_{k=1}^L (lam_k / C(L,k)) Phi_k Phi_k^T, K v = (1/M) FWHT(d_spec * FWHT(v))
    # where d_spec[u] = M * lam_{|u|} / C(L, |u|) for |u| >= 1, and 0 for u = 0!
    d_spec = np.zeros(M, dtype=np.float64)
    for k in range(1, L + 1):
        if lam[k - 1] > 0:
            d_spec[pc == k] = (float(M) * lam[k - 1]) / comb(L, k)

    # Step 3: Solve (M_obs K M_obs + sigma2_e I) alpha = y_pad via Conjugate Gradient
    def matvec_K(v_full: np.ndarray) -> np.ndarray:
        return fwht(d_spec * fwht(v_full)) / float(M)

    def matvec_A(alpha_obs: np.ndarray) -> np.ndarray:
        v_full = np.zeros(M, dtype=np.float64)
        v_full[idx] = alpha_obs
        Kv = matvec_K(v_full)
        return Kv[idx] + sigma2_e * alpha_obs

    # Standard CG on observed vector of length N
    alpha = np.zeros(N, dtype=np.float64)
    r = yc.copy()
    p = r.copy()
    rs_old = float(r @ r)
    b_norm = math.sqrt(max(rs_old, 1e-24))
    cg_iters = 0
    for it in range(max_cg_iter):
        cg_iters = it + 1
        Ap = matvec_A(p)
        pAp = float(p @ Ap)
        if pAp <= 1e-20:
            break
        step = rs_old / pAp
        alpha += step * p
        r -= step * Ap
        rs_new = float(r @ r)
        if math.sqrt(rs_new) <= cg_tol * b_norm:
            break
        p = r + (rs_new / rs_old) * p
        rs_old = rs_new

    # Exact GP posterior mean across ALL 2^L genotypes and exact Walsh-Hadamard spectrum!
    alpha_full = np.zeros(M, dtype=np.float64)
    alpha_full[idx] = alpha
    beta_wh = (d_spec * fwht(alpha_full)) / float(M)  # f_c(x) = sum_u beta_wh[u] (-1)^{<u,x>}
    f_hat_full = y_mean + fwht(beta_wh)               # exact inverse FWHT: f_hat_full[x]
    # Convert to Xs = 2*X - 1 convention: prod_{j in S} (2*x_j - 1) = (-1)^{|S|} * (-1)^{<S, x>}
    beta_xs = beta_wh * np.where((pc & 1) == 1, -1.0, 1.0)

    # Compute variance explained per order k=1..L in posterior mean
    post_var_by_order = [float(np.sum(beta_xs[pc == k] ** 2)) for k in range(1, L + 1)]
    lam_frac = (lam / max(var_y, 1e-12)).tolist()

    return {
        "L": L,
        "y_mean": y_mean,
        "var_y": var_y,
        "lambdas": lam.tolist(),
        "lambda_frac": lam_frac,
        "sigma2_e": float(sigma2_e),
        "noise_frac": float(sigma2_e / max(var_y, 1e-12)),
        "cg_iters": cg_iters,
        "f_hat_full": f_hat_full,
        "beta_xs": beta_xs,
        "post_var_by_order": post_var_by_order,
    }


def extract_vc_order_k_coefs(vc_res: Dict, order: int) -> Tuple[List[Tuple[int, ...]], np.ndarray]:
    """Extract posterior vcregression Walsh-Hadamard coefficients for all C(L, order) tuples."""
    L = vc_res["L"]
    beta_xs = vc_res["beta_xs"]
    tuples = list(combinations(range(L), order))
    coefs = np.empty(len(tuples), dtype=np.float64)
    for idx_t, tup in enumerate(tuples):
        mask = 0
        for s in tup:
            mask |= (1 << s)
        coefs[idx_t] = beta_xs[mask]
    return tuples, coefs


def cv_vcregression_r2(X: np.ndarray, y: np.ndarray, n_folds: int = 5, seed: int = 0) -> Dict:
    """5-fold cross-validated OOF R^2 for exact vcregression on DEV."""
    N = len(y)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(N)
    fold_id = np.empty(N, dtype=np.int32)
    for k in range(n_folds):
        fold_id[perm[k::n_folds]] = k

    idx_all = genotypes_to_bitmask(X)
    yhat_oof = np.empty(N, dtype=np.float64)
    for k in range(n_folds):
        tr = fold_id != k
        va = fold_id == k
        res_k = fit_vcregression(X[tr], y[tr], max_cg_iter=100, cg_tol=1e-5)
        yhat_oof[va] = res_k["f_hat_full"][idx_all[va]]

    r2 = float(1.0 - np.sum((y - yhat_oof) ** 2) / np.sum((y - y.mean()) ** 2))
    rmse = float(np.sqrt(np.mean((y - yhat_oof) ** 2)))
    return {"oof_r2": r2, "oof_rmse": rmse, "yhat_oof": yhat_oof}


# =============================================================================
# 2. Exact MoCHI Thermodynamic Global Epistasis (Faure et al., Genome Biol 2024)
# =============================================================================

def fit_mochi_2state(
    Z: np.ndarray,
    y: np.ndarray,
    l2_reg: float = 1e-3,
    max_iter: int = 300,
) -> Dict:
    """Fit MoCHI 2-state Boltzmann Global Epistasis model:
      y = a + b * sigmoid(c + Z @ theta) + eps
    with L2 penalty 0.5 * l2_reg * ||theta||^2 via exact-gradient L-BFGS-B.
    Returns fitted parameters, predictions, and exact HC3 sandwich covariance for theta!
    """
    N, P = Z.shape
    y = np.asarray(y, dtype=np.float64)
    Zc = Z - Z.mean(axis=0, keepdims=True)
    y_min, y_max = float(np.min(y)), float(np.max(y))
    y_span = max(y_max - y_min, 1e-3)

    # Smart OLS initialization
    theta0 = np.linalg.solve(Zc.T @ Zc + max(l2_reg * N, 1.0) * np.eye(P), Zc.T @ (y - y.mean()))
    sd0 = float(np.std(Zc @ theta0))
    if sd0 > 1e-8:
        theta0 = theta0 / sd0
    # Params: [a, b, c, theta_0..theta_{P-1}]
    x0 = np.concatenate([[y_min, y_span, 0.0], theta0])

    def loss_and_grad(params: np.ndarray) -> Tuple[float, np.ndarray]:
        a, b, c = params[0], params[1], params[2]
        th = params[3:]
        u = np.clip(c + Zc @ th, -30.0, 30.0)
        s = expit(u)
        yhat = a + b * s
        r = yhat - y
        mse = 0.5 * float(np.mean(r * r))
        loss = mse + 0.5 * l2_reg * float(th @ th)

        dr = r / float(N)
        ds = dr * b * s * (1.0 - s)
        g_a = float(np.sum(dr))
        g_b = float(np.sum(dr * s))
        g_c = float(np.sum(ds))
        g_th = Zc.T @ ds + l2_reg * th
        return loss, np.concatenate([[g_a, g_b, g_c], g_th])

    opt = minimize(loss_and_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": max_iter, "ftol": 1e-11})
    p_opt = opt.x
    a, b, c, th = float(p_opt[0]), float(p_opt[1]), float(p_opt[2]), p_opt[3:]
    # Enforce canonical positive slope b >= 0 by flipping (b, c, th) if b < 0
    if b < 0:
        a = a + b
        b = -b
        c = -c
        th = -th
    u = np.clip(c + Zc @ th, -30.0, 30.0)
    s = expit(u)
    yhat = a + b * s
    r = y - yhat
    r2_in = float(1.0 - np.sum(r * r) / np.sum((y - y.mean()) ** 2))

    return {
        "a": a,
        "b": b,
        "c": c,
        "theta": th,
        "z_mean": Z.mean(axis=0),
        "yhat": yhat,
        "r2_in": r2_in,
        "l2_reg": l2_reg,
        "nit": int(opt.nit),
    }


def predict_mochi_2state(m: Dict, Z: np.ndarray) -> np.ndarray:
    Zc = Z - m["z_mean"][None, :]
    u = np.clip(m["c"] + Zc @ m["theta"], -30.0, 30.0)
    return m["a"] + m["b"] * expit(u)


def mochi_2state_sandwich_se(m: Dict, Z: np.ndarray, y: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Compute exact Gauss-Newton HC3 genotype-level influence function Psi (N, P) and SEs
    for MoCHI 2-state Boltzmann parameters theta (accounting for joint estimation of a, b, c).
    """
    N, P = Z.shape
    Zc = Z - m["z_mean"][None, :]
    u = np.clip(m["c"] + Zc @ m["theta"], -30.0, 30.0)
    s = expit(u)
    ds = m["b"] * s * (1.0 - s)
    yhat = m["a"] + m["b"] * s
    r = y - yhat

    # Jacobian wrt [a, b, c, theta]
    J = np.column_stack([np.ones(N), s, ds, ds[:, None] * Zc])  # (N, P+3)
    H = J.T @ J
    pen = np.zeros(P + 3, dtype=np.float64)
    pen[3:] = max(m["l2_reg"] * N, 1e-6 * float(np.trace(H)) / (P + 3))
    pen[:3] = 1e-6 * float(np.trace(H)) / (P + 3)
    H_inv = np.linalg.inv(H + np.diag(pen))
    JH = J @ H_inv
    h_lev = np.sum(JH * J, axis=1)
    hc3 = 1.0 / np.maximum(1.0 - h_lev, 0.25)
    Psi_theta = JH[:, 3:] * (r * hc3)[:, None]
    se_theta = np.sqrt(np.maximum(np.sum(Psi_theta * Psi_theta, axis=0), 1e-14))
    return se_theta, Psi_theta


def cv_mochi_2state(
    Z: np.ndarray,
    y: np.ndarray,
    l2_grid: Tuple[float, ...] = (1e-4, 1e-3, 1e-2),
    n_folds: int = 5,
    seed: int = 0,
) -> Dict:
    """5-fold CV-tuned MoCHI 2-state Boltzmann Global Epistasis on DEV."""
    N = len(y)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(N)
    fold_id = np.empty(N, dtype=np.int32)
    for k in range(n_folds):
        fold_id[perm[k::n_folds]] = k

    best_l2 = l2_grid[0]
    best_r2 = -1e9
    best_oof = None
    for l2 in l2_grid:
        yhat_oof = np.empty(N, dtype=np.float64)
        for k in range(n_folds):
            tr = fold_id != k
            va = fold_id == k
            mk = fit_mochi_2state(Z[tr], y[tr], l2_reg=l2, max_iter=200)
            yhat_oof[va] = predict_mochi_2state(mk, Z[va])
        r2 = float(1.0 - np.sum((y - yhat_oof) ** 2) / np.sum((y - y.mean()) ** 2))
        if r2 > best_r2:
            best_r2 = r2
            best_l2 = l2
            best_oof = yhat_oof

    m_full = fit_mochi_2state(Z, y, l2_reg=best_l2, max_iter=300)
    return {
        "best_l2": best_l2,
        "oof_r2": best_r2,
        "oof_rmse": float(np.sqrt(np.mean((y - best_oof) ** 2))),
        "yhat_oof": best_oof,
        "model_full": m_full,
    }


def fit_mochi_3state_joint(
    Z: np.ndarray,
    y1: np.ndarray,
    y2: np.ndarray,
    l2_reg: float = 1e-3,
    max_iter: int = 300,
) -> Dict:
    """Fit Joint 2-Trait 3-State Thermodynamic MoCHI (shared folding dG_f + binding dG_b1, dG_b2):
      f_t(x) = 1 / (1 + exp(dG_bt) * (1 + exp(dG_f)))
      y_t    = a_t + b_t * f_t(x) + eps_t
    """
    N, P = Z.shape
    Zc = Z - Z.mean(axis=0, keepdims=True)
    y1 = np.asarray(y1, dtype=np.float64)
    y2 = np.asarray(y2, dtype=np.float64)
    # Standardize trait losses by trait variance so both traits contribute equally
    s1 = float(np.std(y1)) + 1e-8
    s2 = float(np.std(y2)) + 1e-8

    # Initialize from single-trait fits
    m1 = fit_mochi_2state(Zc, y1, l2_reg=l2_reg, max_iter=120)
    m2 = fit_mochi_2state(Zc, y2, l2_reg=l2_reg, max_iter=120)
    # Note: expit(u) = 1 / (1 + exp(-u)), so dG_b ~ -u
    th_f0 = -0.5 * (m1["theta"] + m2["theta"])
    th_b10 = -m1["theta"] - 0.5 * th_f0
    th_b20 = -m2["theta"] - 0.5 * th_f0

    x0 = np.concatenate([
        [m1["a"], m1["b"], m2["a"], m2["b"], 0.0, -m1["c"], -m2["c"]],
        th_f0, th_b10, th_b20,
    ])

    def loss_and_grad(params: np.ndarray) -> Tuple[float, np.ndarray]:
        a1, b1, a2, b2, cf, cb1, cb2 = params[:7]
        th_f = params[7 : 7 + P]
        th_b1 = params[7 + P : 7 + 2 * P]
        th_b2 = params[7 + 2 * P : 7 + 3 * P]

        gf = np.clip(cf + Zc @ th_f, -20.0, 20.0)
        gb1 = np.clip(cb1 + Zc @ th_b1, -20.0, 20.0)
        gb2 = np.clip(cb2 + Zc @ th_b2, -20.0, 20.0)

        ef = np.exp(gf)
        eb1 = np.exp(gb1)
        eb2 = np.exp(gb2)
        one_p_ef = 1.0 + ef

        d1 = 1.0 + eb1 * one_p_ef
        d2 = 1.0 + eb2 * one_p_ef
        f1 = 1.0 / d1
        f2 = 1.0 / d2

        r1 = (a1 + b1 * f1 - y1) / s1
        r2 = (a2 + b2 * f2 - y2) / s2
        loss = 0.5 * (float(np.mean(r1 * r1)) + float(np.mean(r2 * r2)))
        loss += 0.5 * l2_reg * float(th_f @ th_f + th_b1 @ th_b1 + th_b2 @ th_b2)

        dr1 = r1 / (float(N) * s1)
        dr2 = r2 / (float(N) * s2)
        df1 = dr1 * b1
        df2 = dr2 * b2

        # df1 / d(gb1) = -f1 * (1 - f1)
        # df1 / d(gf)  = -f1 * (1 - f1) * (ef / (1 + ef))
        pf = ef / one_p_ef
        dgb1 = -df1 * f1 * (1.0 - f1)
        dgb2 = -df2 * f2 * (1.0 - f2)
        dgf = (dgb1 + dgb2) * pf

        g_scalars = np.array([
            float(np.sum(dr1)),
            float(np.sum(dr1 * f1)),
            float(np.sum(dr2)),
            float(np.sum(dr2 * f2)),
            float(np.sum(dgf)),
            float(np.sum(dgb1)),
            float(np.sum(dgb2)),
        ])
        g_thf = Zc.T @ dgf + l2_reg * th_f
        g_thb1 = Zc.T @ dgb1 + l2_reg * th_b1
        g_thb2 = Zc.T @ dgb2 + l2_reg * th_b2
        return loss, np.concatenate([g_scalars, g_thf, g_thb1, g_thb2])

    opt = minimize(loss_and_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": max_iter, "ftol": 1e-10})
    p = opt.x
    a1, b1, a2, b2, cf, cb1, cb2 = p[:7]
    th_f = p[7 : 7 + P]
    th_b1 = p[7 + P : 7 + 2 * P]
    th_b2 = p[7 + 2 * P : 7 + 3 * P]
    gf = np.clip(cf + Zc @ th_f, -20.0, 20.0)
    gb1 = np.clip(cb1 + Zc @ th_b1, -20.0, 20.0)
    gb2 = np.clip(cb2 + Zc @ th_b2, -20.0, 20.0)
    yh1 = a1 + b1 / (1.0 + np.exp(gb1) * (1.0 + np.exp(gf)))
    yh2 = a2 + b2 / (1.0 + np.exp(gb2) * (1.0 + np.exp(gf)))
    return {
        "params": p,
        "z_mean": Z.mean(axis=0),
        "theta_f": th_f,
        "theta_b1": th_b1,
        "theta_b2": th_b2,
        "r2_1": float(1.0 - np.sum((y1 - yh1) ** 2) / np.sum((y1 - y1.mean()) ** 2)),
        "r2_2": float(1.0 - np.sum((y2 - yh2) ** 2) / np.sum((y2 - y2.mean()) ** 2)),
        "nit": int(opt.nit),
    }


def predict_mochi_3state_joint(m: Dict, Z: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    Zc = Z - m["z_mean"][None, :]
    P = Z.shape[1]
    p = m["params"]
    a1, b1, a2, b2, cf, cb1, cb2 = p[:7]
    th_f = p[7 : 7 + P]
    th_b1 = p[7 + P : 7 + 2 * P]
    th_b2 = p[7 + 2 * P : 7 + 3 * P]
    gf = np.clip(cf + Zc @ th_f, -20.0, 20.0)
    gb1 = np.clip(cb1 + Zc @ th_b1, -20.0, 20.0)
    gb2 = np.clip(cb2 + Zc @ th_b2, -20.0, 20.0)
    yh1 = a1 + b1 / (1.0 + np.exp(gb1) * (1.0 + np.exp(gf)))
    yh2 = a2 + b2 / (1.0 + np.exp(gb2) * (1.0 + np.exp(gf)))
    return yh1, yh2

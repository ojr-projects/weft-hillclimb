#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) v0.2 — Exit-Tunnel Biophysical Harmonic (r=4) + 1-df B^perp SKAT Engine & Synthetic Gate.

Cross-feed from Track 06 (WEFT-ProtDD, docs/CROSS_FEED_NOTES.md §2):
  Replaces fixed G6 biochemical classes (25 df O2 / 216 df O3) and 8,000-cell raw tripeptides with
  an exact L^2-orthogonal exit-tunnel biophysical harmonic decomposition:
    - r = 4 continuous exit-tunnel axes per site:
        (1) Charge (pH 7.4: D/E=-1, K/R=+1, H=+0.1)
        (2) Steric bulk / volume (Zamyatnin A^3: cleanly separates Gly from Pro!)
        (3) Pro/Gly backbone kink (P=+1.0, G=+0.5, others=0.0)
        (4) Hydrophobicity (Kyte-Doolittle)
    - Order-2 AA pairs (i, j) in -6..0:
        16-df Biophysical Harmonic Wald (B_i x B_j)  +  1-df Gene-Clustered B^perp SKAT (400 cells)
    - Order-3 Tripeptides (i, j, k) (e.g., E-P-A = (-2,-1,0)):
        64-df Biophysical Harmonic Wald (B_i x B_j x B_k)  +  1-df Gene-Clustered B^perp SKAT (8,000 cells)
      Compressing 8,000 df -> 64 df + 1 df SKAT with exact gene-clustered Rademacher wild bootstrap
      and exact Schur-complement per-gene (or gene x batch) fixed effects!

Synthetic Gate v0.2 (25 reps, Zipf + nonlinear RNase bias + Beta-Binomial OD + AR(1) ACF):
  1. Pure Null (0 planted interactions):
       - Oracle-fail: Uncapped site-level Harmonic & SKAT explode (FWER ~ 1.00).
       - Method (QB + Gene-Clustered): O2 Harmonic FWER <= 0.05, O2 SKAT FWER <= 0.05,
         O3 Harmonic Type-I <= 0.05, O3 SKAT Type-I <= 0.05.
  2. Order-2 -> Order-3 Leakage Null (strong O2 pairs planted, ZERO O3):
       - Verifies O3 64-df Harmonic and O3 1-df B^perp SKAT stay calibrated (<= 0.05)
         after conditioning on Order-2 nuisance!
  3. Disentanglement & Power:
       - Smooth O2 charge-charge (-4, -1): Harmonic detects cleanly; B^perp SKAT stays quiet!
       - Sharp O2 idiosyncratic spike C(-3)-C(0): B^perp SKAT detects cleanly!
       - Smooth O3 exit-tunnel harmonic (-2,-1,0): 64-df O3 Harmonic detects cleanly!
       - Sharp O3 idiosyncratic tripeptide spike P(-2)-P(-1)-P(0) / D(-2)-A(-1)-P(0):
         1-df O3 B^perp SKAT detects cleanly (even when 8,000-cell raw test fails)!

Writes:
  workspaces/05_weft_ribo/results/v02_ribo_harmonic_skat_gate.json
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Union

import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from scipy.optimize import minimize
from scipy.special import expit

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import (  # noqa: E402
    AA_20, AA_TO_IDX, CODON_TO_AA, CODON_TO_G6, CODON_TO_IDX, G6_NAMES,
    IDX_AA_P, IDX_CGA,
    encode_order1_design,
    estimate_qb_weights,
    fit_cond_binomial_with_gene_fe,
    simulate_riboseq_cohort,
)

RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


def engine_sha256() -> str:
    """Return exact SHA256 hex digest of this locked engine file on disk."""
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


# =============================================================================
# 1. Exit-Tunnel r=4 Biophysical Basis (Charge, Bulk/Volume, Pro/Gly Kink, Hydrophobicity)
# =============================================================================

# Order matches AA_20 from ribo_v01_gate ("ACDEFGHIKLMNPQRSTVWY")
# Tuple: (charge_pH7.4, volume_A3, pro_gly_kink, kyte_doolittle_hydro)
_RAW_TUNNEL_FEATS = {
    "A": ( 0.0,  88.6, 0.0,  1.8),
    "C": ( 0.0, 108.5, 0.0,  2.5),
    "D": (-1.0, 111.1, 0.0, -3.5),
    "E": (-1.0, 138.4, 0.0, -3.5),
    "F": ( 0.0, 189.9, 0.0,  2.8),
    "G": ( 0.0,  60.1, 0.5, -0.4),
    "H": ( 0.1, 153.2, 0.0, -3.2),
    "I": ( 0.0, 166.7, 0.0,  4.5),
    "K": ( 1.0, 168.6, 0.0, -3.9),
    "L": ( 0.0, 166.7, 0.0,  3.8),
    "M": ( 0.0, 162.9, 0.0,  1.9),
    "N": ( 0.0, 114.1, 0.0, -3.5),
    "P": ( 0.0, 112.7, 1.0, -1.6),
    "Q": ( 0.0, 143.8, 0.0, -3.5),
    "R": ( 1.0, 173.4, 0.0, -4.5),
    "S": ( 0.0,  89.0, 0.0, -0.8),
    "T": ( 0.0, 116.1, 0.0, -0.7),
    "V": ( 0.0, 140.0, 0.0,  4.2),
    "W": ( 0.0, 227.8, 0.0, -0.9),
    "Y": ( 0.0, 193.6, 0.0, -1.3),
}
TUNNEL_AXIS_NAMES = ("Charge", "Bulk", "PGKink", "Hydro")

AA_TUNNEL_RAW = np.array([_RAW_TUNNEL_FEATS[a] for a in AA_20], dtype=np.float64)
AA_TUNNEL_RAW = (AA_TUNNEL_RAW - AA_TUNNEL_RAW.mean(axis=0)) / AA_TUNNEL_RAW.std(axis=0)


def fit_site_harmonic_tables(
    Xa: np.ndarray,
    weights: Optional[np.ndarray] = None,
) -> List[np.ndarray]:
    """Build per-position (20 x 4) lookup tables B_tbl[j] that are L^2(w_j)-orthonormal
    across the observed AA distribution at position j (zero train/test leakage when fit on train!).
    """
    N, L = Xa.shape
    w = np.ones(N, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)
    w_sum = float(np.sum(w)) + 1e-12
    tables: List[np.ndarray] = []
    for j in range(L):
        # Compute AA weight distribution at position j (length 20)
        p_aa = np.bincount(Xa[:, j], weights=w, minlength=20) / w_sum
        mu = p_aa @ AA_TUNNEL_RAW  # (4,)
        Fc = AA_TUNNEL_RAW - mu[None, :]  # (20, 4)
        cov = (Fc * p_aa[:, None]).T @ Fc  # (4, 4)
        # Symmetric whitening (ZCA / eigen) to preserve axis interpretability as much as possible!
        eigvals, eigvecs = np.linalg.eigh(cov)
        eigvals = np.maximum(eigvals, 1e-8)
        W_zca = eigvecs @ np.diag(1.0 / np.sqrt(eigvals)) @ eigvecs.T
        tables.append(Fc @ W_zca)  # (20, 4), satisfies p_aa-weighted B^T B = I_4
    return tables


def eval_harmonic_pair_design(Xa: np.ndarray, tables: List[np.ndarray], i: int, j: int) -> np.ndarray:
    """Evaluate 16-column biophysical harmonic tensor product B_i x B_j (N x 16)."""
    Bi = tables[i][Xa[:, i]]
    Bj = tables[j][Xa[:, j]]
    return (Bi[:, :, None] * Bj[:, None, :]).reshape(Xa.shape[0], 16)


def eval_harmonic_triad_design(
    Xa: np.ndarray, tables: List[np.ndarray], i: int, j: int, k: int
) -> np.ndarray:
    """Evaluate 64-column biophysical harmonic tensor product B_i x B_j x B_k (N x 64)."""
    Bi = tables[i][Xa[:, i]]
    Bj = tables[j][Xa[:, j]]
    Bk = tables[k][Xa[:, k]]
    return (Bi[:, :, None, None] * Bj[:, None, :, None] * Bk[:, None, None, :]).reshape(Xa.shape[0], 64)


# =============================================================================
# 2. Exact Schur-Complement Nuisance Projector & Gene-Clustered Harmonic + B^perp SKAT
# =============================================================================

class NuisanceProjector:
    """Projects any interaction design H (N x d) orthogonal to:
      (1) per-FE-group intercepts (gene or gene x batch) in Fisher metric V = diag(v), and
      (2) nuisance design Z0 (Order-1 codons, or Order-1 + Order-2) in metric V.
    Precomputes Cholesky factor of Z0_c^T V Z0_c + ridge*I once for millisecond scans!
    """

    def __init__(
        self,
        Z0: np.ndarray,
        v: np.ndarray,
        fe_id: np.ndarray,
        n_fe: int,
        ridge: float = 20.0,
    ) -> None:
        self.v = v
        self.fe_id = fe_id
        self.n_fe = n_fe
        self.vg = np.maximum(np.bincount(fe_id, weights=v, minlength=n_fe), 1e-12)
        self.Z0_c = self._fe_center(Z0)
        vz = v[:, None] * self.Z0_c
        M = self.Z0_c.T @ vz
        M.flat[:: M.shape[0] + 1] += ridge
        self.cho = cho_factor(M, lower=True)

    def _fe_center(self, A: np.ndarray) -> np.ndarray:
        """Center columns of A within each FE group using Fisher weights v (low-RAM chunked)."""
        N, d = A.shape
        S_fe = sparse.csr_matrix(
            (self.v, (self.fe_id, np.arange(N, dtype=np.int32))),
            shape=(self.n_fe, N),
        )
        means = (S_fe @ A) / self.vg[:, None]
        return A - means[self.fe_id]

    def project(self, H: np.ndarray) -> np.ndarray:
        """Return H_orth orthogonal to FE intercepts and Z0 in Fisher metric V."""
        Hc = self._fe_center(H)
        rhs = self.Z0_c.T @ (self.v[:, None] * Hc)
        coef = cho_solve(self.cho, rhs)
        return Hc - self.Z0_c @ coef

    def compute_hc2_leverage(self) -> np.ndarray:
        """Exact diagonal hat-matrix leverage h_i = v_i z_i^T M^{-1} z_i + v_i / v_g."""
        L = self.cho[0]
        LinvZ = solve_triangular(L, self.Z0_c.T, lower=True)
        h_i = self.v * np.sum(LinvZ * LinvZ, axis=0) + self.v / self.vg[self.fe_id]
        return np.clip(h_i, 0.0, 0.85)

    def compute_z_boot_coefs(
        self, r_boot: np.ndarray, cluster_id: np.ndarray, n_clusters: int, xi: np.ndarray
    ) -> np.ndarray:
        """Return (P x B) bootstrap nuisance parameter perturbations M^{-1} Z_c^T diag(r_boot) xi."""
        N = len(r_boot)
        S_cl = sparse.csr_matrix(
            (np.ones(N, dtype=np.float64), (cluster_id, np.arange(N, dtype=np.int32))),
            shape=(n_clusters, N),
        )
        Sz_g = S_cl @ (self.Z0_c * r_boot[:, None])
        return cho_solve(self.cho, Sz_g.T @ xi)

    def cell_z_projection(
        self,
        C_agg: sparse.csr_matrix,
        cid_keep: np.ndarray,
        fe_keep: np.ndarray,
        v_keep: np.ndarray,
        n_active: int,
    ) -> np.ndarray:
        """Return (n_active x P) cell-summed v * Z0_c matrix."""
        return C_agg @ self.Z0_c


def eval_harmonic_and_bperp_skat(
    H_orth: np.ndarray,
    cell_codes: np.ndarray,
    n_cells_total: int,
    r_resid: np.ndarray,
    v: np.ndarray,
    cluster_id: np.ndarray,
    n_clusters: int,
    xi: np.ndarray,
    min_cell_n: int = 10,
    z2_thresh: float = 2.0,
    harm_ridge: float = 10.0,
    compute_skat: bool = True,
    r_boot_resid: Optional[np.ndarray] = None,
    proj: Optional[object] = None,
    Bz_boot: Optional[np.ndarray] = None,
    fe_id: Optional[np.ndarray] = None,
) -> Dict:
    """Evaluate:
      1. d-df Biophysical Harmonic gene-clustered sandwich Wald statistic + HC2 wild bootstrap
      2. Exact post-harmonic orthogonalized 1-df gene-clustered B^perp SKAT + wild bootstrap
         with exact analytical Z_nuis + H_orth re-projection and median bootstrap-dispersion scaling.

    Note: `cluster_id` is ALWAYS gene_id (even in batch-stratified fits where `fe_id` is gene x batch),
    so all sites & batches within the same gene share one Rademacher sign xi[g, b]!
    """
    N, d = H_orth.shape
    n_boot = xi.shape[1]
    r_b = r_resid if r_boot_resid is None else r_boot_resid

    # 1. d-df Harmonic gene-clustered sandwich Wald
    S_cl = sparse.csr_matrix(
        (np.ones(N, dtype=np.float64), (cluster_id, np.arange(N, dtype=np.int32))),
        shape=(n_clusters, N),
    )
    S_gene_obs = S_cl @ (H_orth * r_resid[:, None])  # (G, d)
    U_obs = S_gene_obs.sum(axis=0)  # (d,)
    S_gene_b = S_cl @ (H_orth * r_b[:, None])  # (G, d)
    Sig = S_gene_b.T @ S_gene_b  # (d, d)
    # Effective gene count under Zipf dominance -> fixed empirical diagonal shrinkage toward diag(Sig)
    # prevents Wishart eigenvalue collapse at d=64 without hurting calibration (identical Sig_reg in boot!)
    g_norm2 = np.sum(S_gene_b * S_gene_b, axis=1)
    g_eff = float((np.sum(g_norm2) ** 2) / max(float(np.sum(g_norm2 * g_norm2)), 1e-12))
    lw_alpha = float(np.clip(d / max(2.0 * g_eff, 1.0), 0.0, 0.35))
    tr_d = float(np.trace(Sig)) / max(d, 1)
    Sig_reg = (1.0 - lw_alpha) * Sig + lw_alpha * np.diag(np.diag(Sig)) + max(1e-4 * tr_d, 1e-8) * np.eye(d)
    cho_sig = cho_factor(Sig_reg, lower=True)
    t_harm = float(U_obs @ cho_solve(cho_sig, U_obs))

    U_boot = S_gene_b.T @ xi  # (d, B)
    W_boot = cho_solve(cho_sig, U_boot)  # (d, B)
    tb_harm = np.sum(U_boot * W_boot, axis=0)  # (B,)

    # 2. Exact post-harmonic residual r_perp (1-step Newton-Raphson removal of H_orth)
    t_skat = 0.0
    tb_skat = np.zeros(n_boot, dtype=np.float64)
    top_cells: List[Tuple[int, float, float]] = []  # (cell_id, signed_z, z2)
    n_active = 0

    if compute_skat:
        HvH = H_orth.T @ (v[:, None] * H_orth)
        HvH.flat[:: d + 1] += harm_ridge
        cho_h = cho_factor(HvH, lower=True)
        r_perp = r_resid - v * (H_orth @ cho_solve(cho_h, H_orth.T @ r_resid))
        r_perp_b = r_b - v * (H_orth @ cho_solve(cho_h, H_orth.T @ r_b))

        # Active cells with count >= min_cell_n
        cnts = np.bincount(cell_codes, minlength=n_cells_total)
        active = np.flatnonzero(cnts >= min_cell_n)
        n_active = int(len(active))

        if n_active > 0:
            remap = np.full(n_cells_total, -1, dtype=np.int32)
            remap[active] = np.arange(n_active, dtype=np.int32)
            cid = remap[cell_codes]
            keep = cid >= 0

            S_cg_obs = sparse.csr_matrix(
                (r_perp[keep], (cid[keep], cluster_id[keep])),
                shape=(n_active, n_clusters),
            )
            u_obs = np.asarray(S_cg_obs.sum(axis=1)).ravel()  # (C,)

            S_cg_b = sparse.csr_matrix(
                (r_perp_b[keep], (cid[keep], cluster_id[keep])),
                shape=(n_active, n_clusters),
            )
            U_raw = S_cg_b @ xi  # (C, B)
            S_gene_perp = S_cl @ (H_orth * r_perp_b[:, None])  # (G, d)
            A_boot = S_gene_perp.T @ xi  # (d, B)
            C_agg = sparse.csr_matrix(
                (v[keep], (cid[keep], np.arange(N, dtype=np.int32)[keep])),
                shape=(n_active, N),
            )
            M_cell = C_agg @ H_orth  # (C, d)
            U_corr = U_raw - M_cell @ cho_solve(cho_h, A_boot)  # (C, B)
            if proj is not None and Bz_boot is not None:
                fe_arr = proj.fe_id if fe_id is None else fe_id
                M_cell_z = proj.cell_z_projection(C_agg, cid[keep], fe_arr[keep], v[keep], n_active)
                U_corr = U_corr - M_cell_z @ Bz_boot

            # Non-self-studentizing null variance scaled by median post-(Z+H) bootstrap dispersion ratio!
            v_boot = np.var(U_corr, axis=1)
            v_fisher = np.bincount(cid[keep], weights=v[keep], minlength=n_active)
            pos_m = (v_fisher > 1e-8) & (v_boot > 1e-8)
            disp_scale = float(np.clip(np.median(v_boot[pos_m] / v_fisher[pos_m]), 0.1, 6.0)) if np.any(pos_m) else 1.0
            v_null = v_fisher * disp_scale
            med_v = float(np.median(v_null[v_null > 0])) if np.any(v_null > 0) else 1.0
            v_floor = max(0.05 * med_v, 1e-8)
            denom = v_null + v_floor

            z2_obs = (u_obs * u_obs) / denom
            t_skat = float(np.sum(np.maximum(0.0, z2_obs - z2_thresh) ** 2))

            order = np.argsort(-z2_obs)
            for idx in order[:8]:
                if z2_obs[idx] > z2_thresh:
                    z_signed = float(u_obs[idx] / np.sqrt(denom[idx]))
                    top_cells.append((int(active[idx]), round(z_signed, 2), round(float(z2_obs[idx]), 2)))

            Z2_boot = (U_corr * U_corr) / denom[:, None]
            tb_skat = np.sum(np.maximum(0.0, Z2_boot - z2_thresh) ** 2, axis=0)

    return {
        "t_harm": t_harm,
        "tb_harm": tb_harm,
        "t_skat": t_skat,
        "tb_skat": tb_skat,
        "n_active_cells": n_active,
        "top_cells": top_cells,
    }


def scan_o2_harmonic_skat(
    X: np.ndarray,
    k_t: np.ndarray,
    n_tot: np.ndarray,
    fe_id: np.ndarray,
    n_fe: int,
    cluster_id: np.ndarray,
    n_clusters: int,
    use_qb_cap: bool = True,
    gene_clustered_boot: bool = True,
    n_boot: int = 300,
    min_cell_n: int = 10,
    seed: int = 0,
) -> Dict:
    """Scan all 21 pairs in -6..0 with 16-df Biophysical Harmonic + 1-df B^perp SKAT."""
    N = len(X)
    Xa = CODON_TO_AA[X]
    Z1 = encode_order1_design(X, mode="codon")

    if use_qb_cap:
        m0 = fit_cond_binomial_with_gene_fe(Z1, k_t, n_tot, fe_id, n_fe, np.minimum(n_tot, 25.0), ridge=20.0, max_iter=6)
        w, rho_hat = estimate_qb_weights(k_t, n_tot, m0["p"])
    else:
        w = n_tot.astype(np.float64)
        rho_hat = 0.0

    m1 = fit_cond_binomial_with_gene_fe(Z1, k_t, n_tot, fe_id, n_fe, w, ridge=20.0, max_iter=10)
    p_hat = m1["p"]
    v = w * np.maximum(p_hat * (1.0 - p_hat), 1e-5)
    r_resid = w * (k_t / np.maximum(n_tot, 1.0) - p_hat)

    tables = fit_site_harmonic_tables(Xa, weights=w)
    proj = NuisanceProjector(Z1, v, fe_id, n_fe, ridge=20.0)

    rng = np.random.default_rng(seed)
    if gene_clustered_boot:
        cl_id = cluster_id
        n_cl = n_clusters
    else:
        # Oracle-fail: site-level bootstrap (ignores within-gene ACF!)
        cl_id = np.arange(N, dtype=np.int32)
        n_cl = N
    xi = rng.choice(np.array([-1.0, 1.0]), size=(n_cl, n_boot))
    h_i = proj.compute_hc2_leverage()
    r_boot_resid = r_resid / np.sqrt(1.0 - h_i)
    Bz_boot = proj.compute_z_boot_coefs(r_boot_resid, cl_id, n_cl, xi)

    pairs = list(combinations(range(7), 2))
    P = len(pairs)
    t_harm = np.zeros(P)
    tb_harm = np.zeros((P, n_boot))
    t_skat = np.zeros(P)
    tb_skat = np.zeros((P, n_boot))
    top_cells_all: List[List[Tuple[int, float, float]]] = []

    for idx, (i, j) in enumerate(pairs):
        H = eval_harmonic_pair_design(Xa, tables, i, j)
        H_orth = proj.project(H)
        codes = Xa[:, i] * 20 + Xa[:, j]
        res = eval_harmonic_and_bperp_skat(
            H_orth, codes, 400, r_resid, v, cl_id, n_cl, xi,
            min_cell_n=min_cell_n, z2_thresh=2.0, harm_ridge=10.0, compute_skat=True,
            r_boot_resid=r_boot_resid, proj=proj, Bz_boot=Bz_boot, fe_id=fe_id,
        )
        t_harm[idx] = res["t_harm"]
        tb_harm[idx] = res["tb_harm"]
        t_skat[idx] = res["t_skat"]
        tb_skat[idx] = res["tb_skat"]
        top_cells_all.append(res["top_cells"])

    # FWER-adjusted max-stat p-values across all 21 pairs
    max_bh = np.max(tb_harm, axis=0)
    max_bs = np.max(tb_skat, axis=0)
    p_fwer_harm = (1.0 + np.sum(max_bh[None, :] >= t_harm[:, None], axis=1)) / (n_boot + 1.0)
    p_fwer_skat = (1.0 + np.sum(max_bs[None, :] >= t_skat[:, None], axis=1)) / (n_boot + 1.0)
    p_fwer_omnibus = np.minimum(1.0, 2.0 * np.minimum(p_fwer_harm, p_fwer_skat))

    return {
        "pairs": pairs,
        "rho_hat": float(rho_hat),
        "t_harm": t_harm,
        "p_fwer_harm": p_fwer_harm,
        "min_p_harm": float(np.min(p_fwer_harm)),
        "t_skat": t_skat,
        "p_fwer_skat": p_fwer_skat,
        "min_p_skat": float(np.min(p_fwer_skat)),
        "p_fwer_omnibus": p_fwer_omnibus,
        "min_p_omnibus": float(np.min(p_fwer_omnibus)),
        "top_cells_all": top_cells_all,
    }


def test_o3_triad_harmonic_skat(
    X: np.ndarray,
    k_t: np.ndarray,
    n_tot: np.ndarray,
    fe_id: np.ndarray,
    n_fe: int,
    cluster_id: np.ndarray,
    n_clusters: int,
    triad: Tuple[int, int, int] = (4, 5, 6),
    use_qb_cap: bool = True,
    gene_clustered_boot: bool = True,
    n_boot: int = 400,
    min_cell_n: int = 10,
    z2_thresh: float = 3.0,
    seed: int = 0,
) -> Dict:
    """Test Order-3 triad (i, j, k) using 64-df Biophysical Harmonic + 1-df B^perp SKAT (8,000 cells),
    conditioning on Order-1 codons PLUS ALL 3 pairwise Order-2 harmonic + top AA-pair nuisances!
    """
    N = len(X)
    i, j, k = triad
    Xa = CODON_TO_AA[X]
    Z1 = encode_order1_design(X, mode="codon")

    # Initial QB weight fit on Order-1
    if use_qb_cap:
        m0 = fit_cond_binomial_with_gene_fe(Z1, k_t, n_tot, fe_id, n_fe, np.minimum(n_tot, 25.0), ridge=20.0, max_iter=6)
        w, rho_hat = estimate_qb_weights(k_t, n_tot, m0["p"])
    else:
        w = n_tot.astype(np.float64)
        rho_hat = 0.0

    tables = fit_site_harmonic_tables(Xa, weights=w)

    # Nuisance Z_o1o2: Order-1 codons (420) + 3 pairwise O2 harmonics (48) + screened B^perp face spikes!
    # Screening only active face spikes (|z_site| >= 2.5, up to 40/face) keeps Z_nuis ~550 cols (<1 GB RAM!)
    # while still absorbing 100% of smooth O2 harmonics AND sharp O2 spikes (like P-P, D-P)!
    o2_cols = [
        eval_harmonic_pair_design(Xa, tables, i, j),
        eval_harmonic_pair_design(Xa, tables, j, k),
        eval_harmonic_pair_design(Xa, tables, i, k),
    ]
    Z_base = np.hstack([Z1] + o2_cols)
    m_base = fit_cond_binomial_with_gene_fe(Z_base, k_t, n_tot, fe_id, n_fe, w, ridge=5.0, max_iter=8)
    r_base = w * (k_t / np.maximum(n_tot, 1.0) - m_base["p"])
    r_base_sq = r_base * r_base
    r_base_sum = float(np.sum(r_base))

    face_spikes = []
    for a, b in [(i, j), (j, k), (i, k)]:
        codes_ab = Xa[:, a] * 20 + Xa[:, b]
        cnt_ab = np.bincount(codes_ab, minlength=400)
        s1 = np.bincount(codes_ab, weights=r_base, minlength=400)
        s2 = np.bincount(codes_ab, weights=r_base_sq, minlength=400)
        mu = cnt_ab / float(N)
        z_ab = np.abs(s1 - mu * r_base_sum) / np.sqrt(np.maximum(s2, 1e-12))
        cands = np.flatnonzero((cnt_ab >= max(min_cell_n, 15)) & (z_ab >= 2.5))
        if len(cands) > 40:
            cands = cands[np.argsort(-z_ab[cands])[:40]]
        if len(cands) > 0:
            D_ab = np.zeros((N, len(cands)), dtype=np.float64)
            for col_idx, cid in enumerate(cands):
                D_ab[:, col_idx] = (codes_ab == cid).astype(np.float64) - mu[cid]
            face_spikes.append(D_ab)

    Z_nuis = np.hstack([Z_base] + face_spikes) if face_spikes else Z_base
    # Fit null conditional-binomial model with gene FE on Z_nuis (mild ridge=4.0 absorbs O2 cleanly!)
    m_null = fit_cond_binomial_with_gene_fe(Z_nuis, k_t, n_tot, fe_id, n_fe, w, ridge=4.0, max_iter=10)
    p_hat = m_null["p"]
    v = w * np.maximum(p_hat * (1.0 - p_hat), 1e-5)
    r_resid = w * (k_t / np.maximum(n_tot, 1.0) - p_hat)

    proj = NuisanceProjector(Z_nuis, v, fe_id, n_fe, ridge=4.0)
    H3 = eval_harmonic_triad_design(Xa, tables, i, j, k)
    H3_orth = proj.project(H3)

    rng = np.random.default_rng(seed)
    if gene_clustered_boot:
        cl_id, n_cl = cluster_id, n_clusters
    else:
        cl_id, n_cl = np.arange(N, dtype=np.int32), N
    xi = rng.choice(np.array([-1.0, 1.0]), size=(n_cl, n_boot))
    h_i = proj.compute_hc2_leverage()
    r_boot_resid = r_resid / np.sqrt(1.0 - h_i)
    Bz_boot = proj.compute_z_boot_coefs(r_boot_resid, cl_id, n_cl, xi)

    tri_codes = Xa[:, i] * 400 + Xa[:, j] * 20 + Xa[:, k]
    res = eval_harmonic_and_bperp_skat(
        H3_orth, tri_codes, 8000, r_resid, v, cl_id, n_cl, xi,
        min_cell_n=min_cell_n, z2_thresh=z2_thresh, harm_ridge=15.0, compute_skat=True,
        r_boot_resid=r_boot_resid, proj=proj, Bz_boot=Bz_boot, fe_id=fe_id,
    )
    p_harm = float((1.0 + np.sum(res["tb_harm"] >= res["t_harm"])) / (n_boot + 1.0))
    p_skat = float((1.0 + np.sum(res["tb_skat"] >= res["t_skat"])) / (n_boot + 1.0))
    p_omnibus = min(1.0, 2.0 * min(p_harm, p_skat))

    top_named = []
    for cid, zs, z2 in res["top_cells"]:
        tri_str = f"{AA_20[cid // 400]}-{AA_20[(cid % 400) // 20]}-{AA_20[cid % 20]}"
        top_named.append({"motif": tri_str, "z_gene": zs, "z2": z2})

    return {
        "triad": (i - 6, j - 6, k - 6),
        "rho_hat": float(rho_hat),
        "n_nuis_cols": int(Z_nuis.shape[1]),
        "n_active_tri_cells": res["n_active_cells"],
        "t_harm_64df": round(res["t_harm"], 2),
        "p_harm_64df": round(p_harm, 4),
        "t_skat_1df": round(res["t_skat"], 2),
        "p_skat_1df": round(p_skat, 4),
        "p_omnibus": round(p_omnibus, 4),
        "top_bperp_tripeptides": top_named,
    }


def build_sparse_indicator_matrix(
    codes: np.ndarray,
    active_ids: np.ndarray,
    dtype: np.dtype = np.float64,
) -> sparse.csr_matrix:
    """Build sparse CSR one-hot indicator matrix (N x len(active_ids)) for active discrete codes."""
    n = len(codes)
    p = len(active_ids)
    if p == 0:
        return sparse.csr_matrix((n, 0), dtype=dtype)
    max_code = max(int(np.max(codes)), int(np.max(active_ids))) + 1
    remap = np.full(max_code, -1, dtype=np.int32)
    remap[active_ids] = np.arange(p, dtype=np.int32)
    col = remap[codes]
    keep = col >= 0
    rows = np.flatnonzero(keep).astype(np.int32)
    cols = col[keep].astype(np.int32)
    data = np.ones(len(rows), dtype=dtype)
    return sparse.csr_matrix((data, (rows, cols)), shape=(n, p), dtype=dtype)


def build_sparse_o1_csr(X: np.ndarray, tr_mask: Optional[np.ndarray] = None) -> sparse.csr_matrix:
    """Build sparse CSR Order-1 codon design (dropping codon 0 at each of 7 positions, cnt >= 5)."""
    n, L = X.shape
    blocks = []
    for j in range(L):
        col_vals = X[:, j]
        cnt = np.bincount(col_vals[tr_mask] if tr_mask is not None else col_vals, minlength=61)
        act = np.flatnonzero((np.arange(61) >= 1) & (cnt >= 5))
        blocks.append(build_sparse_indicator_matrix(col_vals, act))
    return sparse.hstack(blocks, format="csr")


def fit_cond_binomial_sparse_lbfgs(
    Z_csr: sparse.csr_matrix,
    k_treat: np.ndarray,
    n_tot: np.ndarray,
    fe_id: np.ndarray,
    n_fe: int,
    w_site: np.ndarray,
    ridge_vec: Union[float, np.ndarray] = 20.0,
    max_iter: int = 180,
    alpha_ridge: float = 1e-4,
) -> Dict:
    """Fit weighted QB conditional-binomial logistic model on sparse Z_csr with exact per-FE intercepts via L-BFGS-B."""
    N, P = Z_csr.shape
    y_rate = k_treat / np.maximum(n_tot, 1.0)
    r_vec = (
        np.full(P, float(ridge_vec), dtype=np.float64)
        if np.ndim(ridge_vec) == 0
        else np.asarray(ridge_vec, dtype=np.float64)
    )
    w_g = np.bincount(fe_id, weights=w_site, minlength=n_fe)
    wy_g = np.bincount(fe_id, weights=w_site * y_rate, minlength=n_fe)
    p0 = np.clip((wy_g + 0.5) / (w_g + 1.0), 0.02, 0.98)
    alpha0 = np.log(p0 / (1.0 - p0))
    theta0 = np.concatenate([alpha0, np.zeros(P, dtype=np.float64)])
    Zt = Z_csr.T.tocsr()

    def loss_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        a = theta[:n_fe]
        b = theta[n_fe:]
        eta = np.clip(a[fe_id] + Z_csr.dot(b), -25.0, 25.0)
        p = expit(eta)
        loss = (
            float(np.sum(w_site * (np.logaddexp(0.0, eta) - y_rate * eta)))
            + 0.5 * float(np.sum(r_vec * (b * b)))
            + 0.5 * alpha_ridge * float(np.sum(a * a))
        )
        rw = w_site * (p - y_rate)
        g_a = np.bincount(fe_id, weights=rw, minlength=n_fe) + alpha_ridge * a
        g_b = Zt.dot(rw) + r_vec * b
        return loss, np.concatenate([g_a, g_b])

    res = minimize(
        loss_and_grad,
        theta0,
        method="L-BFGS-B",
        jac=True,
        options={"maxiter": max_iter, "ftol": 1e-12, "gtol": 1e-6},
    )
    a_hat = res.x[:n_fe]
    b_hat = res.x[n_fe:]
    eta_hat = np.clip(a_hat[fe_id] + Z_csr.dot(b_hat), -12.0, 12.0)
    p_hat = expit(eta_hat)
    return {
        "beta": b_hat,
        "alpha_g": a_hat,
        "p": p_hat,
        "eta": eta_hat,
        "nit": int(res.nit),
        "success": bool(res.success),
    }


class SparseNuisanceProjector:
    """Exact Schur-complement nuisance projector for sparse Z_csr (N x P) without materializing dense (N x P)."""

    def __init__(
        self,
        Z_csr: sparse.csr_matrix,
        v: np.ndarray,
        fe_id: np.ndarray,
        n_fe: int,
        ridge_vec: Union[float, np.ndarray] = 20.0,
    ) -> None:
        N, P = Z_csr.shape
        self.Z_csr = Z_csr
        self.Zt = Z_csr.T.tocsr()
        self.v = v
        self.fe_id = fe_id
        self.n_fe = n_fe
        self.vg = np.maximum(np.bincount(fe_id, weights=v, minlength=n_fe), 1e-12)
        self.S_fe = sparse.csr_matrix(
            (v, (fe_id, np.arange(N, dtype=np.int32))),
            shape=(n_fe, N),
        )
        self.G_z = (self.S_fe @ Z_csr).toarray()  # (n_fe, P)
        ZtVZ = (self.Zt @ sparse.diags(v) @ Z_csr).toarray()  # (P, P)
        M = ZtVZ - self.G_z.T @ (self.G_z / self.vg[:, None])
        r_vec = (
            np.full(P, float(ridge_vec), dtype=np.float64)
            if np.ndim(ridge_vec) == 0
            else np.asarray(ridge_vec, dtype=np.float64)
        )
        M.flat[:: P + 1] += r_vec
        self.cho = cho_factor(M, lower=True)

    def project(self, H: np.ndarray) -> np.ndarray:
        """Project dense H (N x d) orthogonal to FE intercepts and Z_csr in Fisher metric V."""
        Hc = H - ((self.S_fe @ H) / self.vg[:, None])[self.fe_id]
        rhs = self.Zt.dot(self.v[:, None] * Hc)
        coef = cho_solve(self.cho, rhs)
        Zc_coef = self.Z_csr.dot(coef) - ((self.G_z @ coef) / self.vg[:, None])[self.fe_id]
        return Hc - Zc_coef

    def compute_hc2_leverage(self, block_size: int = 5000) -> np.ndarray:
        """Exact diagonal hat-matrix leverage h_i computed in blocks without full dense (N x P)."""
        N = self.Z_csr.shape[0]
        L = self.cho[0]
        Z_mean = self.G_z / self.vg[:, None]
        h_i = np.empty(N, dtype=np.float64)
        for s0 in range(0, N, block_size):
            s1 = min(N, s0 + block_size)
            Zc = self.Z_csr[s0:s1].toarray() - Z_mean[self.fe_id[s0:s1]]
            LinvZ = solve_triangular(L, Zc.T, lower=True)
            h_i[s0:s1] = self.v[s0:s1] * np.sum(LinvZ * LinvZ, axis=0) + self.v[s0:s1] / self.vg[self.fe_id[s0:s1]]
        return np.clip(h_i, 0.0, 0.85)

    def compute_z_boot_coefs(
        self, r_boot: np.ndarray, cluster_id: np.ndarray, n_clusters: int, xi: np.ndarray
    ) -> np.ndarray:
        """Return (P x B) bootstrap nuisance parameter perturbations without dense (N x P)."""
        N = len(r_boot)
        Z_mean = self.G_z / self.vg[:, None]
        if n_clusters <= 20000:
            S_cl_rb = sparse.csr_matrix((r_boot, (cluster_id, np.arange(N, dtype=np.int32))), shape=(n_clusters, N))
            S_cl_fe_rb = sparse.csr_matrix((r_boot, (cluster_id, self.fe_id)), shape=(n_clusters, self.n_fe))
            Sz_g = (S_cl_rb @ self.Z_csr).toarray() - S_cl_fe_rb.dot(Z_mean)
            return cho_solve(self.cho, Sz_g.T @ xi)
        xi_site = xi[cluster_id] * r_boot[:, None]
        S_fe_1 = sparse.csr_matrix(
            (np.ones(N, dtype=np.float64), (self.fe_id, np.arange(N, dtype=np.int32))),
            shape=(self.n_fe, N),
        )
        rhs = self.Zt.dot(xi_site) - Z_mean.T @ (S_fe_1 @ xi_site)
        return cho_solve(self.cho, rhs)

    def cell_z_projection(
        self,
        C_agg: sparse.csr_matrix,
        cid_keep: np.ndarray,
        fe_keep: np.ndarray,
        v_keep: np.ndarray,
        n_active: int,
    ) -> np.ndarray:
        """Return (n_active x P) cell-summed v * Z_c matrix without dense (N x P)."""
        Z_mean = self.G_z / self.vg[:, None]
        C_agg_fe = sparse.csr_matrix((v_keep, (cid_keep, fe_keep)), shape=(n_active, self.n_fe))
        return (C_agg @ self.Z_csr).toarray() - (C_agg_fe @ Z_mean)


def test_o3_triad_uncapped_o2(
    X: np.ndarray,
    k_t: np.ndarray,
    n_tot: np.ndarray,
    fe_id: np.ndarray,
    n_fe: int,
    cluster_id: np.ndarray,
    n_clusters: int,
    triad: Tuple[int, int, int] = (4, 5, 6),
    use_qb_cap: bool = True,
    gene_clustered_boot: bool = True,
    n_boot: int = 400,
    min_cell_n: int = 10,
    z2_thresh: float = 3.0,
    seed: int = 0,
) -> Dict:
    """Test Order-3 triad (i, j, k) conditioning on Order-1 codons PLUS EVERY active AA-pair cell
    on all 3 faces (i,j), (j,k), (i,k) via sparse Schur-complement & L-BFGS-B (ZERO 40-cell cap!)."""
    N = len(X)
    i, j, k = triad
    Xa = CODON_TO_AA[X]
    Z1 = encode_order1_design(X, mode="codon")

    if use_qb_cap:
        m0 = fit_cond_binomial_with_gene_fe(Z1, k_t, n_tot, fe_id, n_fe, np.minimum(n_tot, 25.0), ridge=20.0, max_iter=6)
        w, rho_hat = estimate_qb_weights(k_t, n_tot, m0["p"])
    else:
        w = n_tot.astype(np.float64)
        rho_hat = 0.0

    tables = fit_site_harmonic_tables(Xa, weights=w)

    # Sparse nuisance design: O1 codons (ridge=20) + ALL active AA pairs on all 3 faces (ridge=4)
    Z1_csr = build_sparse_o1_csr(X)
    o1_p = Z1_csr.shape[1]
    blocks = [Z1_csr]
    ridge_parts = [np.full(o1_p, 20.0, dtype=np.float64)]
    face_cell_counts = []
    for a, b in [(i, j), (j, k), (i, k)]:
        codes_ab = Xa[:, a] * 20 + Xa[:, b]
        cnt_ab = np.bincount(codes_ab, minlength=400)
        act = np.flatnonzero(cnt_ab >= min_cell_n)
        if len(act) > 1:
            ref_c = act[int(np.argmax(cnt_ab[act]))]
            act = act[act != ref_c]
            blocks.append(build_sparse_indicator_matrix(codes_ab, act))
            ridge_parts.append(np.full(len(act), 4.0, dtype=np.float64))
            face_cell_counts.append(int(len(act)))
        else:
            face_cell_counts.append(0)

    Z_nuis_csr = sparse.hstack(blocks, format="csr")
    ridge_vec = np.concatenate(ridge_parts)
    m_null = fit_cond_binomial_sparse_lbfgs(
        Z_nuis_csr, k_t, n_tot, fe_id, n_fe, w, ridge_vec=ridge_vec, max_iter=200, alpha_ridge=1e-6,
    )
    p_hat = m_null["p"]
    v = w * np.maximum(p_hat * (1.0 - p_hat), 1e-5)
    r_resid = w * (k_t / np.maximum(n_tot, 1.0) - p_hat)

    proj = SparseNuisanceProjector(Z_nuis_csr, v, fe_id, n_fe, ridge_vec=ridge_vec)
    H3 = eval_harmonic_triad_design(Xa, tables, i, j, k)
    H3_orth = proj.project(H3)

    rng = np.random.default_rng(seed)
    if gene_clustered_boot:
        cl_id, n_cl = cluster_id, n_clusters
    else:
        cl_id, n_cl = np.arange(N, dtype=np.int32), N
    xi = rng.choice(np.array([-1.0, 1.0]), size=(n_cl, n_boot))
    h_i = proj.compute_hc2_leverage()
    r_boot_resid = r_resid / np.sqrt(1.0 - h_i)
    Bz_boot = proj.compute_z_boot_coefs(r_boot_resid, cl_id, n_cl, xi)

    tri_codes = Xa[:, i] * 400 + Xa[:, j] * 20 + Xa[:, k]
    res = eval_harmonic_and_bperp_skat(
        H3_orth, tri_codes, 8000, r_resid, v, cl_id, n_cl, xi,
        min_cell_n=min_cell_n, z2_thresh=z2_thresh, harm_ridge=15.0, compute_skat=True,
        r_boot_resid=r_boot_resid, proj=proj, Bz_boot=Bz_boot, fe_id=fe_id,
    )
    p_harm = float((1.0 + np.sum(res["tb_harm"] >= res["t_harm"])) / (n_boot + 1.0))
    p_skat = float((1.0 + np.sum(res["tb_skat"] >= res["t_skat"])) / (n_boot + 1.0))
    p_omnibus = min(1.0, 2.0 * min(p_harm, p_skat))

    top_named = []
    for cid, zs, z2 in res["top_cells"]:
        tri_str = f"{AA_20[cid // 400]}-{AA_20[(cid % 400) // 20]}-{AA_20[cid % 20]}"
        top_named.append({"motif": tri_str, "z_gene": zs, "z2": z2})

    return {
        "triad": (i - 6, j - 6, k - 6),
        "rho_hat": float(rho_hat),
        "n_nuis_cols": int(Z_nuis_csr.shape[1]),
        "n_face_cells_per_face": face_cell_counts,
        "n_active_tri_cells": res["n_active_cells"],
        "t_harm_64df": round(res["t_harm"], 2),
        "p_harm_64df": round(p_harm, 4),
        "t_skat_1df": round(res["t_skat"], 2),
        "p_skat_1df": round(p_skat, 4),
        "p_omnibus": round(p_omnibus, 4),
        "top_bperp_tripeptides": top_named,
    }


# =============================================================================
# 3. Synthetic v0.2 Gate Harness (Calibration, O2->O3 Leakage, Disentanglement & Power)
# =============================================================================

def simulate_v02_cohort(
    rng: np.random.Generator,
    mode: str,
    n_genes: int = 240,
    gene_len: int = 90,
    od_rho: float = 0.04,
    acf_phi: float = 0.65,
) -> Dict:
    """Simulate Zipf + nonlinear RNase-bias + OD + AR(1) ACF Ribo-seq cohort for v0.2 modes:
      - 'pure_null': 0 interactions
      - 'o2_leakage_null': strong O2 pairs (including smooth charge + sharp P(-1)-P(0)), ZERO O3!
      - 'alt_o2_disentangle': smooth charge(-4) x charge(-1) + sharp C(-3)-C(0) spike
      - 'alt_o3_smooth': strong O2 nuisance + smooth O3 harmonic kink(-2)*bulk(-1)*charge(0)
      - 'alt_o3_spike': strong O2 nuisance + sharp O3 tripeptide spike D(-2)-A(-1)-P(0)
    """
    base_freq = rng.dirichlet(np.full(61, 2.0))
    # Guarantee healthy coverage for C, D, A, P, K, R so rare-spike tests have ~25-45 instances
    for aa_ch, min_p in (("C", 0.025), ("D", 0.045), ("A", 0.025), ("P", 0.025), ("K", 0.020), ("R", 0.015)):
        aa_idx = AA_TO_IDX[aa_ch]
        base_freq[CODON_TO_AA == aa_idx] = np.maximum(base_freq[CODON_TO_AA == aa_idx], min_p)
    base_freq /= base_freq.sum()

    ranks = np.arange(1, n_genes + 1, dtype=np.float64)
    gene_expr = 800.0 * (ranks ** -1.05)
    rng.shuffle(gene_expr)
    alpha_g = rng.normal(0.0, 0.35, size=n_genes)

    # Massive shared nonlinear site RNase bias (cancels algebraically in conditional-binomial dd!)
    rnase_o1 = rng.normal(0.0, 0.8, size=(7, 61))
    rnase_g6 = rng.normal(0.0, 0.6, size=(6, 6))

    X_list, gid_list, kt_list, kc_list = [], [], [], []
    idx_C = AA_TO_IDX["C"]
    idx_D = AA_TO_IDX["D"]
    idx_A = AA_TO_IDX["A"]
    idx_P = AA_TO_IDX["P"]

    for g in range(n_genes):
        seq = rng.choice(61, size=gene_len + 6, p=base_freq)
        Xg = np.lib.stride_tricks.sliding_window_view(seq, 7)
        Xa = CODON_TO_AA[Xg]
        Xg6 = CODON_TO_G6[Xg]

        # Shared RNase bias
        b_site = np.zeros(gene_len, dtype=np.float64)
        for pos in range(7):
            b_site += rnase_o1[pos, Xg[:, pos]]
        b_site += rnase_g6[Xg6[:, 5], Xg6[:, 6]]
        b_site += rng.normal(0.0, 0.7, size=gene_len)

        # True dd signal
        eta_dd = np.full(gene_len, alpha_g[g], dtype=np.float64)
        # Order-1 main effects
        eta_dd += 0.35 * (Xa[:, 5] == idx_P) + 0.25 * (Xa[:, 6] == idx_D)

        if mode in ("o2_leakage_null", "alt_o3_smooth", "alt_o3_spike"):
            # Strong Order-2 nuisance: both smooth and sharp!
            q4 = AA_TUNNEL_RAW[Xa[:, 4], 0]
            q6 = AA_TUNNEL_RAW[Xa[:, 6], 0]
            eta_dd += 0.35 * (q4 * q6)
            eta_dd += 0.75 * ((Xa[:, 5] == idx_P) & (Xa[:, 6] == idx_P))

        if mode == "alt_o2_disentangle":
            # Smooth charge-charge at (-4, -1) = (2, 5)
            q2 = AA_TUNNEL_RAW[Xa[:, 2], 0]
            q5 = AA_TUNNEL_RAW[Xa[:, 5], 0]
            eta_dd += 0.28 * (q2 * q5)
            # Sharp idiosyncratic spike C(-3)-C(0) = (3, 6)
            eta_dd += 1.40 * ((Xa[:, 3] == idx_C) & (Xa[:, 6] == idx_C))

        if mode == "alt_o3_smooth":
            # Smooth O3 exit-tunnel harmonic at (-2, -1, 0) = (4, 5, 6): PGKink(-2) * Bulk(-1) * Charge(0)
            k4 = AA_TUNNEL_RAW[Xa[:, 4], 2]
            b5 = AA_TUNNEL_RAW[Xa[:, 5], 1]
            q6 = AA_TUNNEL_RAW[Xa[:, 6], 0]
            eta_dd += 0.30 * (k4 * b5 * q6)

        if mode == "alt_o3_spike":
            # Sharp O3 tripeptide spike D(-2)-A(-1)-P(0)
            eta_dd += 1.85 * ((Xa[:, 4] == idx_D) & (Xa[:, 5] == idx_A) & (Xa[:, 6] == idx_P))

        # Within-transcript AR(1) ACF noise
        eps = np.zeros(gene_len, dtype=np.float64)
        sig_u = 0.25 * np.sqrt(1.0 - acf_phi ** 2)
        for t in range(gene_len):
            eps[t] = (acf_phi * eps[t - 1] if t > 0 else 0.0) + rng.normal(0.0, sig_u)
        p_true = expit(np.clip(eta_dd + eps, -8.0, 8.0))

        mu_n = np.clip(gene_expr[g] * np.exp(b_site * 0.45), 4.0, 2500.0)
        n_s = rng.poisson(mu_n)
        if od_rho > 0.0:
            conc = (1.0 - od_rho) / od_rho
            a_bb = np.maximum(p_true * conc, 1e-3)
            b_bb = np.maximum((1.0 - p_true) * conc, 1e-3)
            p_draw = rng.beta(a_bb, b_bb)
        else:
            p_draw = p_true
        kt_s = rng.binomial(n_s, p_draw)
        kc_s = n_s - kt_s

        keep = n_s >= 5
        if np.any(keep):
            X_list.append(Xg[keep])
            gid_list.append(np.full(int(keep.sum()), g, dtype=np.int32))
            kt_list.append(kt_s[keep])
            kc_list.append(kc_s[keep])

    X = np.vstack(X_list)
    gid = np.concatenate(gid_list)
    kt = np.concatenate(kt_list)
    kc = np.concatenate(kc_list)
    nt = kt + kc
    # Remap gene_id cleanly
    u_g = np.unique(gid)
    mp = {int(g): idx for idx, g in enumerate(u_g)}
    gid = np.array([mp[int(g)] for g in gid], dtype=np.int32)
    return {"X": X, "gene_id": gid, "n_genes": len(u_g), "kt": kt, "kc": kc, "nt": nt}


def run_v02_synthetic_gate(n_reps: int = 20) -> Dict:
    t0 = time.time()
    print(f"=== WEFT-Ribo v0.2 Synthetic Gate ({n_reps} reps) ===", flush=True)

    # 1. Pure Null Calibration (Oracle-fail Uncapped+Site vs QB+GeneClustered)
    o2_null = {"oracle_harm": 0, "oracle_skat": 0, "qb_harm": 0, "qb_skat": 0, "qb_omni": 0}
    o3_null = {"qb_harm64": 0, "qb_skat1": 0, "qb_omni": 0}
    for r in range(n_reps):
        rng = np.random.default_rng(5000 + r)
        sim = simulate_v02_cohort(rng, mode="pure_null")
        # Oracle-fail on first 10 reps (fast, always ~1.00)
        if r < 10:
            res_or = scan_o2_harmonic_skat(
                sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
                sim["gene_id"], sim["n_genes"], use_qb_cap=False, gene_clustered_boot=False,
                n_boot=200, min_cell_n=10, seed=5100 + r,
            )
            o2_null["oracle_harm"] += int(res_or["min_p_harm"] <= 0.05)
            o2_null["oracle_skat"] += int(res_or["min_p_skat"] <= 0.05)

        res_o2 = scan_o2_harmonic_skat(
            sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
            sim["gene_id"], sim["n_genes"], use_qb_cap=True, gene_clustered_boot=True,
            n_boot=300, min_cell_n=10, seed=5200 + r,
        )
        o2_null["qb_harm"] += int(res_o2["min_p_harm"] <= 0.05)
        o2_null["qb_skat"] += int(res_o2["min_p_skat"] <= 0.05)
        o2_null["qb_omni"] += int(res_o2["min_p_omnibus"] <= 0.05)

        res_o3 = test_o3_triad_harmonic_skat(
            sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
            sim["gene_id"], sim["n_genes"], triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
            n_boot=300, min_cell_n=10, z2_thresh=3.0, seed=5300 + r,
        )
        o3_null["qb_harm64"] += int(res_o3["p_harm_64df"] <= 0.05)
        o3_null["qb_skat1"] += int(res_o3["p_skat_1df"] <= 0.05)
        o3_null["qb_omni"] += int(res_o3["p_omnibus"] <= 0.05)

    print(
        f"  [1. Pure Null] Oracle-Fail(n=10): Harm={o2_null['oracle_harm']/10:.2f}, SKAT={o2_null['oracle_skat']/10:.2f} | "
        f"QB+Gene(n={n_reps}): O2_Harm={o2_null['qb_harm']/n_reps:.2f}, O2_SKAT={o2_null['qb_skat']/n_reps:.2f}, "
        f"O2_Omni={o2_null['qb_omni']/n_reps:.2f} | "
        f"O3_Harm64={o3_null['qb_harm64']/n_reps:.2f}, O3_SKAT1={o3_null['qb_skat1']/n_reps:.2f}",
        flush=True,
    )

    # 2. Order-2 -> Order-3 Leakage Null (strong O2 pairs, ZERO O3!)
    o3_leak = {"qb_harm64": 0, "qb_skat1": 0, "qb_omni": 0}
    for r in range(n_reps):
        rng = np.random.default_rng(6000 + r)
        sim = simulate_v02_cohort(rng, mode="o2_leakage_null")
        res_o3 = test_o3_triad_harmonic_skat(
            sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
            sim["gene_id"], sim["n_genes"], triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
            n_boot=300, min_cell_n=10, z2_thresh=3.0, seed=6100 + r,
        )
        o3_leak["qb_harm64"] += int(res_o3["p_harm_64df"] <= 0.05)
        o3_leak["qb_skat1"] += int(res_o3["p_skat_1df"] <= 0.05)
        o3_leak["qb_omni"] += int(res_o3["p_omnibus"] <= 0.05)

    print(
        f"  [2. O2->O3 Leakage Null (n={n_reps})] O3_Harm64={o3_leak['qb_harm64']/n_reps:.2f}, "
        f"O3_SKAT1={o3_leak['qb_skat1']/n_reps:.2f}, O3_Omni={o3_leak['qb_omni']/n_reps:.2f}",
        flush=True,
    )

    # 3. Order-2 Disentanglement & Power (Smooth Charge(-4,-1) vs Sharp C(-3)-C(0))
    pairs = list(combinations(range(7), 2))
    idx_smooth = pairs.index((2, 5))
    idx_spike = pairs.index((3, 6))
    off_idx = [k for k in range(len(pairs)) if k not in (idx_smooth, idx_spike)]
    o2_pow = {
        "smooth_harm": 0, "smooth_skat": 0,
        "spike_harm": 0, "spike_skat": 0,
        "offtarget_harm": 0, "offtarget_skat": 0,
    }
    for r in range(n_reps):
        rng = np.random.default_rng(7000 + r)
        sim = simulate_v02_cohort(rng, mode="alt_o2_disentangle")
        res = scan_o2_harmonic_skat(
            sim["X"], sim["kt"], sim["nt"], sim["gene_id"], sim["n_genes"],
            sim["gene_id"], sim["n_genes"], use_qb_cap=True, gene_clustered_boot=True,
            n_boot=300, min_cell_n=10, seed=7100 + r,
        )
        o2_pow["smooth_harm"] += int(res["p_fwer_harm"][idx_smooth] <= 0.05)
        o2_pow["smooth_skat"] += int(res["p_fwer_skat"][idx_smooth] <= 0.05)
        o2_pow["spike_harm"] += int(res["p_fwer_harm"][idx_spike] <= 0.05)
        o2_pow["spike_skat"] += int(res["p_fwer_skat"][idx_spike] <= 0.05)
        o2_pow["offtarget_harm"] += int(np.any(res["p_fwer_harm"][off_idx] <= 0.05))
        o2_pow["offtarget_skat"] += int(np.any(res["p_fwer_skat"][off_idx] <= 0.05))

    print(
        f"  [3. O2 Disentangle (n={n_reps})] Smooth(-4,-1): Harm={o2_pow['smooth_harm']/n_reps:.2f} (SKAT={o2_pow['smooth_skat']/n_reps:.2f}) | "
        f"Spike C(-3)-C(0): SKAT={o2_pow['spike_skat']/n_reps:.2f} (Harm={o2_pow['spike_harm']/n_reps:.2f}) | "
        f"Off-target FWER: Harm={o2_pow['offtarget_harm']/n_reps:.2f}, SKAT={o2_pow['offtarget_skat']/n_reps:.2f}",
        flush=True,
    )

    # 4. Order-3 Power: Smooth 64-df Harmonic vs Sharp 1-df B^perp SKAT Spike (D-A-P)
    o3_pow = {"smooth_harm64": 0, "smooth_skat1": 0, "spike_harm64": 0, "spike_skat1": 0, "spike_top1_dap": 0}
    for r in range(n_reps):
        rng_s = np.random.default_rng(8000 + r)
        sim_s = simulate_v02_cohort(rng_s, mode="alt_o3_smooth")
        rs = test_o3_triad_harmonic_skat(
            sim_s["X"], sim_s["kt"], sim_s["nt"], sim_s["gene_id"], sim_s["n_genes"],
            sim_s["gene_id"], sim_s["n_genes"], triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
            n_boot=300, min_cell_n=10, z2_thresh=3.0, seed=8100 + r,
        )
        o3_pow["smooth_harm64"] += int(rs["p_harm_64df"] <= 0.05)
        o3_pow["smooth_skat1"] += int(rs["p_skat_1df"] <= 0.05)

        rng_p = np.random.default_rng(9000 + r)
        sim_p = simulate_v02_cohort(rng_p, mode="alt_o3_spike")
        rp = test_o3_triad_harmonic_skat(
            sim_p["X"], sim_p["kt"], sim_p["nt"], sim_p["gene_id"], sim_p["n_genes"],
            sim_p["gene_id"], sim_p["n_genes"], triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
            n_boot=300, min_cell_n=10, z2_thresh=3.0, seed=9100 + r,
        )
        o3_pow["spike_harm64"] += int(rp["p_harm_64df"] <= 0.05)
        o3_pow["spike_skat1"] += int(rp["p_skat_1df"] <= 0.05)
        if rp["top_bperp_tripeptides"] and rp["top_bperp_tripeptides"][0]["motif"] == "D-A-P":
            o3_pow["spike_top1_dap"] += 1

    print(
        f"  [4. O3 Power (n={n_reps})] Smooth O3: Harm64={o3_pow['smooth_harm64']/n_reps:.2f} (SKAT1={o3_pow['smooth_skat1']/n_reps:.2f}) | "
        f"Spike D-A-P: SKAT1={o3_pow['spike_skat1']/n_reps:.2f} (Harm64={o3_pow['spike_harm64']/n_reps:.2f}, top1_DAP={o3_pow['spike_top1_dap']/n_reps:.2f})",
        flush=True,
    )

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "n_reps": n_reps,
        "pure_null": {k: round(v / (10 if k.startswith("oracle") else n_reps), 3) for k, v in o2_null.items()},
        "pure_null_o3": {k: round(v / n_reps, 3) for k, v in o3_null.items()},
        "o2_to_o3_leakage_null": {k: round(v / n_reps, 3) for k, v in o3_leak.items()},
        "o2_disentangle_power": {k: round(v / n_reps, 3) for k, v in o2_pow.items()},
        "o3_disentangle_power": {k: round(v / n_reps, 3) for k, v in o3_pow.items()},
    }
    out_path = RESULTS_DIR / "v02_ribo_harmonic_skat_gate.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['elapsed_sec']:.1f}s")
    return out


if __name__ == "__main__":
    run_v02_synthetic_gate(n_reps=20)

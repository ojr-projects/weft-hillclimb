#!/usr/bin/env python3
"""weft_phys.py — Exact Klein-Four (V_4), RC-Parity, Biophysical DNA-Shape/Stacking,
and Kirchhoff Multi-Step Subspace Projection Engine for WEFT-Repair (Track 03).

Mathematical Core:
  1. For any anchored pair (i, j), the double-centered 4x4 interaction tensor theta_ij
     lives in the 9-df zero-marginal subspace V_2 = R_0^3 (x) R_0^3.
  2. Exact orthonormal Klein-four V_4 basis (A=0, C=1, G=2, T=3):
       chi_R = (+1, -1, +1, -1)  [Purine/Pyrimidine]
       chi_S = (-1, +1, +1, -1)  [Strong/Weak]
       chi_K = (-1, -1, +1, +1)  [Keto/Amino]
     e_{alpha,beta} = (1/4) chi_alpha (x) chi_beta  (9 orthonormal 4x4 matrices).
     Orthogonal decompositions of V_2 (9 df):
       (a) Pairing symmetry:
           V4_diag (3 df):     {e_RR, e_SS, e_KK}
           V4_off  (6 df):     {e_RS, e_SR, e_RK, e_KR, e_SK, e_KS}
             = V4_off_sym (3 df) (+) V4_off_anti (3 df)
       (b) Reverse-complement (dsDNA duplex) parity under (a,b) -> (comp(b), comp(a)):
           V4_RC_even (6 df):  {e_RR, e_SS, e_KK, (e_RK+e_KR)/sqrt2, (e_RS-e_SR)/sqrt2, (e_SK-e_KS)/sqrt2}
                               (spans ALL double-stranded B-DNA stacking & helical step properties!)
           V4_RC_odd  (3 df):  {(e_RK-e_KR)/sqrt2, (e_RS+e_SR)/sqrt2, (e_SK+e_KS)/sqrt2}
                               (identically 0 for any dsDNA step property; pure ssDNA/strand-polar contact!)
  3. Exact stratified null IPF + Rao Score + Profiled Fisher Information:
     - 2-sample stratified 2 x 4 x 4 (case vs control or SBS2 vs SBS13)
     - 2 x 2 x 4 x 4 factorial difference-in-differences (dd)
     - Yields exact score U in R^9, exact profiled Fisher info I in R^{9x9},
       and exact low-df subspace projection statistic:
         T_B = U^T B (B^T I B)^{-1} B^T U  ~  chi^2_d   (d = rank(B) <= 9),
       which equals hat_theta^T Sigma^{-1} B (B^T Sigma^{-1} B)^{-1} B^T Sigma^{-1} hat_theta
       for the 1-step Fisher MLE hat_theta = I^{-1} U, Sigma = I^{-1}, while remaining
       numerically stable even when sparse small-N tables have near-singular 9-df I!
     - For d=1 (frozen transfer vector b), returns signed Z = b^T U / sqrt(b^T I b) ~ N(0,1).
  4. Kirchhoff Rank-12 Flow-Conservation Multi-Step Whitening:
     - Jointly tests overlapping adjacent dinucleotide steps across a contiguous window
       (e.g., +1..+8) accounting for exact 3-df/boundary flow conservation and step overlap.
"""
from __future__ import annotations

import math
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
from scipy.stats import chi2, norm

BASES = "ACGT"
BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
COMP_IDX = np.array([3, 2, 1, 0], dtype=np.int64)

# ---------------------------------------------------------------------------
# 1. Exact V_4 Orthonormal Basis & Subspace Projections
# ---------------------------------------------------------------------------
CHI_R = np.array([+1.0, -1.0, +1.0, -1.0], dtype=np.float64)  # A,G (+1) vs C,T (-1)
CHI_S = np.array([-1.0, +1.0, +1.0, -1.0], dtype=np.float64)  # C,G (+1) vs A,T (-1)
CHI_K = np.array([-1.0, -1.0, +1.0, +1.0], dtype=np.float64)  # G,T (+1) vs A,C (-1)
CHIS = {"R": CHI_R, "S": CHI_S, "K": CHI_K}

# Canonical 9-element V_4 ordering: 3 diagonal followed by 6 off-diagonal
V4_NAMES: Tuple[str, ...] = ("RR", "SS", "KK", "RS", "SR", "RK", "KR", "SK", "KS")


def build_v4_basis() -> np.ndarray:
    """Return Q of shape (16, 9) whose columns are vec(e_{alpha,beta}) in row-major 4x4 order."""
    cols = []
    for name in V4_NAMES:
        a, b = name[0], name[1]
        mat = 0.25 * np.outer(CHIS[a], CHIS[b])
        cols.append(mat.reshape(16))
    Q = np.column_stack(cols)
    return Q


Q_V4 = build_v4_basis()  # (16, 9), Q^T Q = I_9

# Nuisance row+col marginal design matrix M in R^{16 x 7}: [1, R_1, R_2, R_3, C_1, C_2, C_3]
def _build_marginal_design() -> np.ndarray:
    cols = [np.ones(16, dtype=np.float64)]
    for ch in (CHI_R, CHI_S, CHI_K):
        cols.append(np.outer(ch, np.ones(4)).reshape(16) / 4.0)
    for ch in (CHI_R, CHI_S, CHI_K):
        cols.append(np.outer(np.ones(4), ch).reshape(16) / 4.0)
    return np.column_stack(cols)


M_MARG = _build_marginal_design()  # (16, 7), strictly orthogonal to Q_V4


def project_table_to_v4(mat4x4: np.ndarray, normalize: bool = True) -> np.ndarray:
    """Project a 4x4 real table onto the 9-df zero-marginal V_4 basis."""
    v = Q_V4.T @ np.asarray(mat4x4, dtype=np.float64).reshape(16)
    if normalize:
        nrm = float(np.linalg.norm(v))
        if nrm > 0:
            v = v / nrm
    return v


def v4_to_table(v9: np.ndarray) -> np.ndarray:
    """Map a 9-vector in V_4 coordinates back to its zero-marginal 4x4 interaction matrix."""
    return (Q_V4 @ np.asarray(v9, dtype=np.float64)).reshape(4, 4)


def build_named_subspaces() -> Dict[str, np.ndarray]:
    """Return dictionary mapping subspace name -> orthonormal basis B of shape (9, d)."""
    s2 = 1.0 / math.sqrt(2.0)
    I9 = np.eye(9, dtype=np.float64)
    # Indices: 0:RR, 1:SS, 2:KK, 3:RS, 4:SR, 5:RK, 6:KR, 7:SK, 8:KS

    # 1. Diagonal (3 df) vs Off-diagonal (6 df)
    B_diag = I9[:, [0, 1, 2]]
    B_off = I9[:, [3, 4, 5, 6, 7, 8]]

    # 2. Symmetric off-diag (3 df) vs Antisymmetric off-diag (3 df)
    B_off_sym = np.zeros((9, 3), dtype=np.float64)
    B_off_sym[[3, 4], 0] = [s2, s2]   # (RS + SR)/sqrt2
    B_off_sym[[5, 6], 1] = [s2, s2]   # (RK + KR)/sqrt2
    B_off_sym[[7, 8], 2] = [s2, s2]   # (SK + KS)/sqrt2

    B_off_anti = np.zeros((9, 3), dtype=np.float64)
    B_off_anti[[3, 4], 0] = [s2, -s2]  # (RS - SR)/sqrt2
    B_off_anti[[5, 6], 1] = [s2, -s2]  # (RK - KR)/sqrt2
    B_off_anti[[7, 8], 2] = [s2, -s2]  # (SK - KS)/sqrt2

    # 3. Reverse-Complement (dsDNA duplex) parity: RC-even (6 df) (+) RC-odd (3 df)
    # Under (a,b) -> (comp(b), comp(a)):
    #   RR -> +RR, SS -> +SS, KK -> +KK
    #   RK -> +KR  => (RK+KR) even, (RK-KR) odd
    #   RS -> -SR  => (RS-SR) even, (RS+SR) odd
    #   SK -> -KS  => (SK-KS) even, (SK+KS) odd
    B_rc_even = np.zeros((9, 6), dtype=np.float64)
    B_rc_even[0, 0] = 1.0
    B_rc_even[1, 1] = 1.0
    B_rc_even[2, 2] = 1.0
    B_rc_even[[5, 6], 3] = [s2, s2]    # (RK + KR)/sqrt2
    B_rc_even[[3, 4], 4] = [s2, -s2]   # (RS - SR)/sqrt2
    B_rc_even[[7, 8], 5] = [s2, -s2]   # (SK - KS)/sqrt2

    B_rc_odd = np.zeros((9, 3), dtype=np.float64)
    B_rc_odd[[5, 6], 0] = [s2, -s2]    # (RK - KR)/sqrt2
    B_rc_odd[[3, 4], 1] = [s2, s2]     # (RS + SR)/sqrt2
    B_rc_odd[[7, 8], 2] = [s2, s2]     # (SK + KS)/sqrt2

    # 4. Canonical pairing 1-df directions inside V4_diag (note: cos(v_id, v_wc) = -1/3!)
    v_wc = np.array([-1.0, +1.0, -1.0, 0, 0, 0, 0, 0, 0], dtype=np.float64) / math.sqrt(3.0)
    v_id = np.array([+1.0, +1.0, +1.0, 0, 0, 0, 0, 0, 0], dtype=np.float64) / math.sqrt(3.0)
    v_ry = np.array([+1.0, 0.0, 0.0, 0, 0, 0, 0, 0, 0], dtype=np.float64)  # e_RR: R-R/Y-Y vs R-Y/Y-R
    v_sw = np.array([0.0, +1.0, 0.0, 0, 0, 0, 0, 0, 0], dtype=np.float64)  # e_SS: S-S/W-W vs S-W/W-S
    v_km = np.array([0.0, 0.0, +1.0, 0, 0, 0, 0, 0, 0], dtype=np.float64)  # e_KK: K-K/M-M vs K-M/M-K
    # Exact 3-vector orthonormal frame inside V4_diag anchored on WC:
    v_id_orth_wc = np.array([+1.0, +2.0, +1.0, 0, 0, 0, 0, 0, 0], dtype=np.float64) / math.sqrt(6.0)
    v_tr_vs_tv = np.array([+1.0, 0.0, -1.0, 0, 0, 0, 0, 0, 0], dtype=np.float64) / math.sqrt(2.0)

    return {
        "V4_full_9df": I9,
        "V4_diag_3df": B_diag,
        "V4_off_6df": B_off,
        "V4_off_sym_3df": B_off_sym,
        "V4_off_anti_3df": B_off_anti,
        "V4_rc_even_6df": B_rc_even,
        "V4_rc_odd_3df": B_rc_odd,
        "V4_wc_1df": v_wc[:, None],
        "V4_id_1df": v_id[:, None],
        "V4_rr_1df": v_ry[:, None],
        "V4_ss_1df": v_sw[:, None],
        "V4_kk_1df": v_km[:, None],
        "V4_id_orth_wc_1df": v_id_orth_wc[:, None],
        "V4_tr_vs_tv_1df": v_tr_vs_tv[:, None],
    }


# ---------------------------------------------------------------------------
# 2. Zero-Peeking Published B-DNA Dinucleotide Biophysical Tables
#    All tables strictly 5'-AB-3' (rows=A,C,G,T; cols=A,C,G,T) and RC-symmetric!
# ---------------------------------------------------------------------------
def _make_dinuc_table(vals: Dict[str, float]) -> np.ndarray:
    mat = np.zeros((4, 4), dtype=np.float64)
    for dinuc, v in vals.items():
        mat[BASE_TO_IDX[dinuc[0]], BASE_TO_IDX[dinuc[1]]] = float(v)
    return mat


# SantaLucia (1998) PNAS 95:1460-1465 unified nearest-neighbor Delta G^0_37 (kcal/mol)
SANTALUCIA_DG37 = _make_dinuc_table({
    "AA": -1.00, "TT": -1.00, "AT": -0.88, "TA": -0.58,
    "CA": -1.45, "TG": -1.45, "GT": -1.44, "AC": -1.44,
    "CT": -1.28, "AG": -1.28, "GA": -1.30, "TC": -1.30,
    "CG": -2.17, "GC": -2.24, "GG": -1.84, "CC": -1.84,
})

# Olson et al. (1998) PNAS 95:11163-11168 B-DNA protein-DNA crystal average step parameters
# Table 1 / Table 2 canonical dinucleotide step averages:
OLSON_ROLL = _make_dinuc_table({
    "AA": 0.6, "TT": 0.6, "AT": 1.1, "TA": 3.3,
    "CA": 4.7, "TG": 4.7, "GT": 0.7, "AC": 0.7,
    "CT": 4.5, "AG": 4.5, "GA": 1.9, "TC": 1.9,
    "CG": 5.4, "GC": 0.3, "GG": 3.6, "CC": 3.6,
})

OLSON_TWIST = _make_dinuc_table({
    "AA": 35.1, "TT": 35.1, "AT": 29.3, "TA": 37.8,
    "CA": 37.3, "TG": 37.3, "GT": 34.8, "AC": 34.8,
    "CT": 36.3, "AG": 36.3, "GA": 36.3, "TC": 36.3,
    "CG": 36.1, "GC": 33.6, "GG": 32.9, "CC": 32.9,
})

OLSON_SLIDE = _make_dinuc_table({
    "AA": -0.03, "TT": -0.03, "AT": -0.37, "TA": 0.74,
    "CA": 1.46, "TG": 1.46, "GT": -0.13, "AC": -0.13,
    "CT": 0.47, "AG": 0.47, "GA": -0.07, "TC": -0.07,
    "CG": 0.63, "GC": 0.42, "GG": 0.81, "CC": 0.81,
})

# Olson et al. (1998) conformational deformability volume (flexibility: YR steps >> RY steps)
OLSON_FLEX = _make_dinuc_table({
    "AA": 2.9, "TT": 2.9, "AT": 2.4, "TA": 6.3,
    "CA": 9.8, "TG": 9.8, "GT": 3.9, "AC": 3.9,
    "CT": 4.5, "AG": 4.5, "GA": 4.5, "TC": 4.5,
    "CG": 12.1, "GC": 4.0, "GG": 6.1, "CC": 6.1,
})

# Note: Pure YR-minus-RY (+1 on TA/CA/TG/CG, -1 on AT/AC/GT/GC) is strictly Order-1
# additive = (chi_R(b) - chi_R(a))/2 and therefore has identically zero Order-2 residual!
# Its genuine Order-2 analogue is e_RR (RR/YY vs RY/YR), already in V4_rr_1df.

BIOPHYS_TABLES: Dict[str, np.ndarray] = {
    "SantaLucia_dG": SANTALUCIA_DG37,
    "Olson_Roll": OLSON_ROLL,
    "Olson_Twist": OLSON_TWIST,
    "Olson_Slide": OLSON_SLIDE,
    "Olson_Flex": OLSON_FLEX,
}


def build_biophys_subspaces() -> Dict[str, np.ndarray]:
    """Build orthonormal 1-df and 2-3 df joint B-DNA biophysical subspaces in V_4 coordinates."""
    out: Dict[str, np.ndarray] = {}
    vecs = {}
    for name, mat in BIOPHYS_TABLES.items():
        v = project_table_to_v4(mat, normalize=True)
        vecs[name] = v
        out[f"phys_{name}_1df"] = v[:, None]

    # Joint 3-df B-DNA mechanics basis: QR orthonormalization of (SantaLucia dG, Olson Roll, Olson Twist)
    M3 = np.column_stack([vecs["SantaLucia_dG"], vecs["Olson_Roll"], vecs["Olson_Twist"]])
    Q3, _ = np.linalg.qr(M3)
    out["phys_dG_Roll_Twist_3df"] = Q3

    # Joint 4-df B-DNA mechanics basis: + Slide
    M4 = np.column_stack([vecs["SantaLucia_dG"], vecs["Olson_Roll"], vecs["Olson_Twist"], vecs["Olson_Slide"]])
    Q4, _ = np.linalg.qr(M4)
    out["phys_dG_Roll_Twist_Slide_4df"] = Q4
    return out


# ---------------------------------------------------------------------------
# 3. Exact Stratified IPF + Rao Score + Profiled Fisher Information
# ---------------------------------------------------------------------------
def ipf_2x4x4_null(n0: np.ndarray, n1: np.ndarray, max_iter: int = 400, tol: float = 1e-9) -> Tuple[np.ndarray, np.ndarray]:
    """Exact null IPF for a single stratum 2x4x4 table (matching (g,a), (g,b), and (a,b) margins).
    Returns (mu0, mu1) each of shape (4, 4).
    """
    n0 = np.asarray(n0, dtype=np.float64)
    n1 = np.asarray(n1, dtype=np.float64)
    ntot = n0 + n1
    r0, c0 = n0.sum(axis=1), n0.sum(axis=0)
    r1, c1 = n1.sum(axis=1), n1.sum(axis=0)
    tot0, tot1 = r0.sum(), r1.sum()
    if tot0 <= 0.0 or tot1 <= 0.0:
        return n0.copy(), n1.copy()

    # Initialize proportional to total (preserves exact structural zeros in ntot!)
    mu0 = ntot * (tot0 / (tot0 + tot1))
    mu1 = ntot * (tot1 / (tot0 + tot1))

    for _ in range(max_iter):
        # Match (g, a) row margins
        sr0 = mu0.sum(axis=1)
        sr1 = mu1.sum(axis=1)
        f0 = np.divide(r0, sr0, out=np.zeros_like(r0), where=sr0 > 0)
        f1 = np.divide(r1, sr1, out=np.zeros_like(r1), where=sr1 > 0)
        mu0 *= f0[:, None]
        mu1 *= f1[:, None]

        # Match (g, b) col margins
        sc0 = mu0.sum(axis=0)
        sc1 = mu1.sum(axis=0)
        g0 = np.divide(c0, sc0, out=np.zeros_like(c0), where=sc0 > 0)
        g1 = np.divide(c1, sc1, out=np.zeros_like(c1), where=sc1 > 0)
        mu0 *= g0[None, :]
        mu1 *= g1[None, :]

        # Match (a, b) cell sum margins
        s_ab = mu0 + mu1
        h = np.divide(ntot, s_ab, out=np.zeros_like(ntot), where=s_ab > 0)
        mu0 *= h
        mu1 *= h

        err0 = max(float(np.max(np.abs(mu0.sum(axis=1) - r0))), float(np.max(np.abs(mu0.sum(axis=0) - c0))))
        err1 = max(float(np.max(np.abs(mu1.sum(axis=1) - r1))), float(np.max(np.abs(mu1.sum(axis=0) - c1))))
        if err0 <= tol * max(1.0, tot0) and err1 <= tol * max(1.0, tot1):
            break

    return mu0, mu1


def ipf_2x2x4x4_null(
    n00: np.ndarray,
    n01: np.ndarray,
    n10: np.ndarray,
    n11: np.ndarray,
    max_iter: int = 300,
    tol: float = 1e-11,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact null IPF for a single stratum 2x2x4x4 factorial dd table (cond c in {0,1}, grp g in {0,1}).
    Matches all four 3-way faces: (c,g,a), (c,g,b), (c,a,b), (g,a,b) => zero 4-way interaction!
    """
    obs = np.stack([n00, n01, n10, n11], axis=0).astype(np.float64).reshape(2, 2, 4, 4)
    if obs.sum() <= 0:
        return obs[0, 0], obs[0, 1], obs[1, 0], obs[1, 1]

    m_cga = obs.sum(axis=3, keepdims=True)  # (2,2,4,1)
    m_cgb = obs.sum(axis=2, keepdims=True)  # (2,2,1,4)
    m_cab = obs.sum(axis=1, keepdims=True)  # (2,1,4,4)
    m_gab = obs.sum(axis=0, keepdims=True)  # (1,2,4,4)

    # Structural support mask: any face zero forces cell zero
    mu = np.ones((2, 2, 4, 4), dtype=np.float64)
    mu *= (m_cga > 0) & (m_cgb > 0) & (m_cab > 0) & (m_gab > 0)
    if mu.sum() == 0:
        return obs[0, 0], obs[0, 1], obs[1, 0], obs[1, 1]
    mu *= obs.sum() / mu.sum()

    for _ in range(max_iter):
        s = mu.sum(axis=3, keepdims=True)
        mu *= np.divide(m_cga, s, out=np.zeros_like(s), where=s > 0)

        s = mu.sum(axis=2, keepdims=True)
        mu *= np.divide(m_cgb, s, out=np.zeros_like(s), where=s > 0)

        s = mu.sum(axis=1, keepdims=True)
        mu *= np.divide(m_cab, s, out=np.zeros_like(s), where=s > 0)

        s = mu.sum(axis=0, keepdims=True)
        mu *= np.divide(m_gab, s, out=np.zeros_like(s), where=s > 0)

        err = max(
            float(np.max(np.abs(mu.sum(axis=3, keepdims=True) - m_cga))),
            float(np.max(np.abs(mu.sum(axis=2, keepdims=True) - m_cgb))),
            float(np.max(np.abs(mu.sum(axis=1, keepdims=True) - m_cab))),
            float(np.max(np.abs(mu.sum(axis=0, keepdims=True) - m_gab))),
        )
        if err < tol:
            break

    return mu[0, 0], mu[0, 1], mu[1, 0], mu[1, 1]


def _profiled_fisher_from_cell_weights(w16: np.ndarray) -> np.ndarray:
    """Given 16-vector of cell precisions w16 >= 0 after profiling cell-specific nuisance parameters,
    profile out the 7 row+col marginal parameters M_MARG to return exact 9x9 Fisher info I_s.
    Uses Moore-Penrose pseudoinverse on the 7x7 nuisance block to handle structural zeros cleanly.
    """
    w = np.asarray(w16, dtype=np.float64).reshape(16)
    if np.all(w <= 0):
        return np.zeros((9, 9), dtype=np.float64)
    WM = M_MARG * w[:, None]          # (16, 7)
    WQ = Q_V4 * w[:, None]            # (16, 9)
    A = M_MARG.T @ WM                 # (7, 7)
    C = Q_V4.T @ WM                   # (9, 7)
    # Exact Moore-Penrose pseudoinverse handles any zero-row/zero-col stratum gracefully
    A_pinv = np.linalg.pinv(A, rcond=1e-12)
    I_s = (Q_V4.T @ WQ) - C @ A_pinv @ C.T
    I_s = 0.5 * (I_s + I_s.T)
    return I_s


PINV_RCOND = 1e-3
MIN_EIG_FLOOR = 1e-12


def _g2_term(obs: np.ndarray, exp: np.ndarray) -> float:
    mask = (obs > 0) & (exp > 0)
    return float(2.0 * np.sum(obs[mask] * np.log(obs[mask] / exp[mask])))


def score_and_fisher_2sample(
    tables_0: Sequence[np.ndarray],
    tables_1: Sequence[np.ndarray],
) -> Dict[str, object]:
    """Compute exact stratified 2-sample Rao score U (9,), profiled Fisher info I (9,9),
    exact likelihood-ratio G^2_9, and 1-step Fisher MLE theta_hat = I^+ U.
    tables_0[s], tables_1[s] are (4,4) count matrices for stratum s.
    """
    U = np.zeros(9, dtype=np.float64)
    I_tot = np.zeros((9, 9), dtype=np.float64)
    g2_total = 0.0
    n0_tot = 0.0
    n1_tot = 0.0

    for n0, n1 in zip(tables_0, tables_1):
        n0 = np.asarray(n0, dtype=np.float64)
        n1 = np.asarray(n1, dtype=np.float64)
        if n0.sum() <= 0 or n1.sum() <= 0:
            continue
        n0_tot += float(n0.sum())
        n1_tot += float(n1.sum())
        mu0, mu1 = ipf_2x4x4_null(n0, n1)
        U += Q_V4.T @ (n1 - mu1).reshape(16)
        denom = mu0 + mu1
        w = np.divide(mu0 * mu1, denom, out=np.zeros_like(denom), where=denom > 0)
        I_tot += _profiled_fisher_from_cell_weights(w)
        g2_total += _g2_term(n0, mu0) + _g2_term(n1, mu1)

    I_tot = 0.5 * (I_tot + I_tot.T)
    eigvals = np.linalg.eigvalsh(I_tot)
    if eigvals[-1] <= MIN_EIG_FLOOR:
        theta_hat = np.zeros(9, dtype=np.float64)
        T9_score = 0.0
        df_eff = 0
        p_T9 = 1.0
    else:
        df_eff = int(np.sum(eigvals > PINV_RCOND * float(eigvals[-1])))
        I_pinv = np.linalg.pinv(I_tot, rcond=PINV_RCOND)
        theta_hat = I_pinv @ U
        T9_score = float(max(0.0, U @ theta_hat))
        p_T9 = float(chi2.sf(T9_score, df=max(df_eff, 1))) if df_eff > 0 else 1.0

    return {
        "U": U,
        "I": I_tot,
        "theta_hat": theta_hat,
        "theta_4x4": v4_to_table(theta_hat),
        "G2_strata_sum": g2_total,
        "T9_score": T9_score,
        "df_eff": df_eff,
        "p_T9": p_T9,
        "n0": n0_tot,
        "n1": n1_tot,
    }


def score_and_fisher_factorial_dd(
    tables_00: Sequence[np.ndarray],
    tables_01: Sequence[np.ndarray],
    tables_10: Sequence[np.ndarray],
    tables_11: Sequence[np.ndarray],
) -> Dict[str, object]:
    """Compute exact stratified 2x2x4x4 factorial dd Rao score U (9,), profiled Fisher info I (9,9),
    exact G^2_dd, and 1-step Fisher MLE theta_dd_hat.
    """
    U = np.zeros(9, dtype=np.float64)
    I_tot = np.zeros((9, 9), dtype=np.float64)
    g2_total = 0.0
    counts = np.zeros(4, dtype=np.float64)

    for n00, n01, n10, n11 in zip(tables_00, tables_01, tables_10, tables_11):
        arrs = [np.asarray(x, dtype=np.float64) for x in (n00, n01, n10, n11)]
        if any(a.sum() <= 0 for a in arrs):
            continue
        for k in range(4):
            counts[k] += float(arrs[k].sum())
        m00, m01, m10, m11 = ipf_2x2x4x4_null(*arrs)
        U += Q_V4.T @ (arrs[3] - m11).reshape(16)

        # Harmonic cell precision across the 4 cells (00, 01, 10, 11)
        pos = (m00 > 0) & (m01 > 0) & (m10 > 0) & (m11 > 0)
        inv_sum = np.zeros((4, 4), dtype=np.float64)
        inv_sum[pos] = (1.0 / m00[pos]) + (1.0 / m01[pos]) + (1.0 / m10[pos]) + (1.0 / m11[pos])
        w = np.zeros((4, 4), dtype=np.float64)
        w[pos] = 1.0 / inv_sum[pos]
        I_tot += _profiled_fisher_from_cell_weights(w)

        for a, m in zip(arrs, (m00, m01, m10, m11)):
            g2_total += _g2_term(a, m)

    I_tot = 0.5 * (I_tot + I_tot.T)
    eigvals = np.linalg.eigvalsh(I_tot)
    if eigvals[-1] <= MIN_EIG_FLOOR:
        theta_hat = np.zeros(9, dtype=np.float64)
        T9_score = 0.0
        df_eff = 0
        p_T9 = 1.0
    else:
        df_eff = int(np.sum(eigvals > PINV_RCOND * float(eigvals[-1])))
        I_pinv = np.linalg.pinv(I_tot, rcond=PINV_RCOND)
        theta_hat = I_pinv @ U
        T9_score = float(max(0.0, U @ theta_hat))
        p_T9 = float(chi2.sf(T9_score, df=max(df_eff, 1))) if df_eff > 0 else 1.0

    return {
        "U": U,
        "I": I_tot,
        "theta_hat": theta_hat,
        "theta_4x4": v4_to_table(theta_hat),
        "G2_strata_sum": g2_total,
        "T9_score": T9_score,
        "df_eff": df_eff,
        "p_T9": p_T9,
        "counts_00_01_10_11": counts.tolist(),
    }


def project_subspace_test(
    U: np.ndarray,
    I_mat: np.ndarray,
    B: np.ndarray,
) -> Dict[str, float]:
    """Compute exact low-df MARGINAL subspace projection Rao score statistic:
        T_B = U^T B (B^T I B)^{-1} B^T U  ~  chi^2_d  (testing H_0: theta = 0 along B).
    Note: Because I_mat is generally non-diagonal (non-uniform genome base composition),
    Euclidean-orthogonal subspaces (B_1, B_2) are NOT I-orthogonal (B_1^T I B_2 != 0),
    so T_{B_1} + T_{B_2} != T_9 and a strong signal in B_2 can leak into marginal T_{B_1}.
    To test H_0: B^T theta = 0 allowing arbitrary B_perp^T theta != 0, use
    conditional_subspace_test(U, I_mat, B) instead!
    Returns:
      - T, df, p
      - Z, p_one_sided_pos, gamma, se (meaningful when d == 1; NaN otherwise)
    """
    B = np.asarray(B, dtype=np.float64)
    if B.ndim == 1:
        B = B[:, None]
    d = B.shape[1]
    u_b = B.T @ U                 # (d,)
    I_b = B.T @ I_mat @ B         # (d, d)
    I_b = 0.5 * (I_b + I_b.T)
    ev = np.linalg.eigvalsh(I_b)
    if ev[-1] <= MIN_EIG_FLOOR:
        return {"T": 0.0, "df": 0, "p": 1.0, "Z": 0.0, "p_one_sided_pos": 0.5, "gamma": 0.0, "se": float("inf")}
    rank = int(np.sum(ev > PINV_RCOND * ev[-1]))
    I_b_pinv = np.linalg.pinv(I_b, rcond=PINV_RCOND)
    gamma = I_b_pinv @ u_b
    T_val = float(max(0.0, u_b @ gamma))
    p_val = float(chi2.sf(T_val, df=rank))

    out = {
        "T": T_val,
        "df": rank,
        "p": p_val,
    }
    if d == 1 and rank == 1:
        se = 1.0 / math.sqrt(float(I_b[0, 0]))
        z = float(u_b[0]) * se
        out["Z"] = z
        out["p_one_sided_pos"] = float(norm.sf(z))
        out["gamma"] = float(gamma[0])
        out["se"] = se
    else:
        out["Z"] = float("nan")
        out["p_one_sided_pos"] = float("nan")
        out["gamma"] = float(np.linalg.norm(gamma))
        out["se"] = float("nan")
    return out


def conditional_subspace_test(
    U: np.ndarray,
    I_mat: np.ndarray,
    B: np.ndarray,
) -> Dict[str, float]:
    """Compute exact CONDITIONAL (profile / Schur-complement) subspace test of H_0: theta in span(B_perp)
    while allowing arbitrary nonzero components in the orthogonal complement B_perp:
        I_cond = I_BB - I_{B,perp} I_{perp,perp}^+ I_{perp,B},
        U_cond = (B_orth - B_perp I_{perp,perp}^+ I_{perp,B})^T U,
        T_{B | B_perp} = U_cond^T I_cond^+ U_cond  ~  chi^2_{rank(I_cond)}.
    Using the exact Schur complement (rather than B^T I^+ B) prevents B_perp -> B leakage
    even when I_mat is rank-deficient with nullspace vectors straddling B and B_perp.
    """
    B = np.asarray(B, dtype=np.float64)
    if B.ndim == 1:
        B = B[:, None]
    d = B.shape[1]
    I_sym = 0.5 * (I_mat + I_mat.T)
    ev_I = np.linalg.eigvalsh(I_sym)
    if ev_I[-1] <= MIN_EIG_FLOOR:
        return {"T": 0.0, "df": 0, "p": 1.0, "Z": 0.0, "p_one_sided_pos": 0.5, "alpha": 0.0, "se": float("inf")}

    if d == 1:
        bn = float(np.linalg.norm(B[:, 0]))
        if bn <= 1e-12:
            return {"T": 0.0, "df": 0, "p": 1.0, "Z": 0.0, "p_one_sided_pos": 0.5, "alpha": 0.0, "se": float("inf")}
        B_orth = (B[:, 0] / bn)[:, None]
        _, _, Vt = np.linalg.svd(B_orth.T, full_matrices=True)
        B_perp = Vt[1:].T
        r = 1
    else:
        Ub, sb, _ = np.linalg.svd(B, full_matrices=True)
        r = int(np.sum(sb > 1e-10 * sb[0])) if len(sb) > 0 and sb[0] > 0 else 0
        if r == 0:
            return {"T": 0.0, "df": 0, "p": 1.0, "Z": 0.0, "p_one_sided_pos": 0.5, "alpha": 0.0, "se": float("inf")}
        B_orth = Ub[:, :r]
        B_perp = Ub[:, r:]

    I_oo = B_orth.T @ I_sym @ B_orth
    if B_perp.shape[1] > 0:
        I_oe = B_orth.T @ I_sym @ B_perp
        I_ee = B_perp.T @ I_sym @ B_perp
        I_ee = 0.5 * (I_ee + I_ee.T)
        I_ee_inv = np.linalg.pinv(I_ee, rcond=1e-9)
        I_cond = I_oo - I_oe @ I_ee_inv @ I_oe.T
        U_cond = (B_orth - B_perp @ (I_ee_inv @ I_oe.T)).T @ U
    else:
        I_cond = I_oo
        U_cond = B_orth.T @ U

    I_cond = 0.5 * (I_cond + I_cond.T)
    ev = np.linalg.eigvalsh(I_cond)
    if ev[-1] <= max(MIN_EIG_FLOOR, 1e-6 * float(ev_I[-1])):
        return {"T": 0.0, "df": 0, "p": 1.0, "Z": 0.0, "p_one_sided_pos": 0.5, "alpha": 0.0, "se": float("inf")}
    rank = int(np.sum(ev > PINV_RCOND * ev[-1]))
    I_cond_pinv = np.linalg.pinv(I_cond, rcond=PINV_RCOND)
    alpha_hat = I_cond_pinv @ U_cond
    T_val = float(max(0.0, U_cond @ alpha_hat))
    p_val = float(chi2.sf(T_val, df=rank))

    out = {"T": T_val, "df": rank, "p": p_val}
    if d == 1 and rank == 1:
        se = 1.0 / math.sqrt(float(I_cond[0, 0]))
        z = float(U_cond[0]) * se
        out["Z"] = z
        out["p_one_sided_pos"] = float(norm.sf(z))
        out["alpha"] = float(alpha_hat[0])
        out["se"] = se
    else:
        out["Z"] = float("nan")
        out["p_one_sided_pos"] = float("nan")
        out["alpha"] = float(np.linalg.norm(alpha_hat))
        out["se"] = float("nan")
    return out


def pinv_schur(I_cond: np.ndarray, I_oo: np.ndarray, rcond: float = 1e-6) -> np.ndarray:
    """Symmetric spectral pseudoinverse of Schur complement I_cond, zeroing eigenvalues
    <= max(1e-9, rcond * eigmax(I_oo)) so identically-zero (rounding-noise) Schur blocks
    map cleanly to zero rather than blowing up to O(1e7).
    """
    sym = 0.5 * (I_cond + I_cond.T)
    oo_max = float(np.max(np.linalg.eigvalsh(0.5 * (I_oo + I_oo.T))))
    thr = max(1e-9, rcond * max(oo_max, 0.0))
    ev, evec = np.linalg.eigh(sym)
    inv_ev = np.where(ev > thr, 1.0 / np.maximum(ev, thr), 0.0)
    return (evec * inv_ev) @ evec.T


# ---------------------------------------------------------------------------
# 4. Fast Stratified Contingency Table Builder from Encoded uint8 Sequences
# ---------------------------------------------------------------------------
def build_stratified_2sample_tables(
    seqs_u8: np.ndarray,
    group: np.ndarray,
    strata: np.ndarray,
    idx_i: int,
    idx_j: int,
) -> Tuple[List[np.ndarray], List[np.ndarray]]:
    """Fast vectorized (4,4) table builder per stratum using np.bincount.
    seqs_u8: (N, L) values in {0,1,2,3}; group: {0,1}; strata: integer IDs.
    """
    _, inv = np.unique(strata, return_inverse=True)
    S = int(inv.max()) + 1 if len(inv) > 0 else 0
    if S == 0:
        return [], []
    cell = seqs_u8[:, idx_i].astype(np.int64) * 4 + seqs_u8[:, idx_j].astype(np.int64)
    g = group.astype(np.int64)
    flat_idx = (inv * 2 + g) * 16 + cell
    cnts = np.bincount(flat_idx, minlength=S * 32).reshape(S, 2, 4, 4)
    t0 = [cnts[s, 0] for s in range(S)]
    t1 = [cnts[s, 1] for s in range(S)]
    return t0, t1


def build_stratified_factorial_tables(
    seqs_u8: np.ndarray,
    cond: np.ndarray,
    group: np.ndarray,
    strata: np.ndarray,
    idx_i: int,
    idx_j: int,
) -> Tuple[List[np.ndarray], List[np.ndarray], List[np.ndarray], List[np.ndarray]]:
    """Fast vectorized (4,4) table builder per stratum for 2x2x4x4 factorial dd."""
    _, inv = np.unique(strata, return_inverse=True)
    S = int(inv.max()) + 1 if len(inv) > 0 else 0
    if S == 0:
        return [], [], [], []
    cell = seqs_u8[:, idx_i].astype(np.int64) * 4 + seqs_u8[:, idx_j].astype(np.int64)
    cg = cond.astype(np.int64) * 2 + group.astype(np.int64)
    flat_idx = (inv * 4 + cg) * 16 + cell
    cnts = np.bincount(flat_idx, minlength=S * 64).reshape(S, 4, 4, 4)
    return (
        [cnts[s, 0] for s in range(S)],
        [cnts[s, 1] for s in range(S)],
        [cnts[s, 2] for s in range(S)],
        [cnts[s, 3] for s in range(S)],
    )


# ---------------------------------------------------------------------------
# 5. Kirchhoff Rank-12 Flow-Conservation Multi-Step Dinucleotide Whitening
#    (Adapted from weft-phase v0.2 for contiguous multi-step +1..+8 windows)
# ---------------------------------------------------------------------------
def kirchhoff_multistep_test(
    seqs_u8: np.ndarray,
    group: np.ndarray,
    strata: np.ndarray,
    step_indices: Sequence[Tuple[int, int]],
    template_4x4: Optional[np.ndarray] = None,
) -> Dict[str, object]:
    """Joint multi-step score test across overlapping adjacent dinucleotide steps
    (e.g., (+1,+2), (+2,+3), ..., (+7,+8)) accounting for BOTH:
      (a) Exact 3-df/boundary Kirchhoff flow conservation (sum_a I_m(a,b) = sum_c I_{m+1}(b,c)),
          and full within-stratum Order-1 marginal orthogonalization at every position in the window!
      (b) Exact cross-step covariance from overlapping bases via individual-sequence score residuals.

    If template_4x4 is provided (e.g. SantaLucia_dG or Olson_Roll):
      - Projects each step's double-centered interaction residual onto template_4x4 (1 df/step -> K df joint)
      - Also computes the 1-df pooled/summed window biophysical statistic across all K steps!
    If template_4x4 is None:
      - Runs the full Kirchhoff-reduced pure-order-2 multi-step joint test (rank <= 9*K,
        strictly orthogonal to all Order-1 bases at every position in the window).
    """
    step_indices = list(step_indices)
    K = len(step_indices)
    N = len(group)
    g = group.astype(np.float64)

    # Identify all unique positions touched by these steps
    uniq_pos = sorted({p for pair in step_indices for p in pair})
    pos_to_local = {p: idx for idx, p in enumerate(uniq_pos)}
    P = len(uniq_pos)

    # Build raw feature matrix F (N, M) for the K steps in V_4 interaction coordinates
    # Note: Using Q_V4 directly already guarantees every step feature is strictly centered wrt uniform;
    # we then project out ALL Order-1 base indicators at all P positions within EACH stratum!
    if template_4x4 is not None:
        b_vec = project_table_to_v4(template_4x4, normalize=True)  # (9,)
        cell_scores = Q_V4 @ b_vec  # (16,) zero-marginal biophysical score per dinucleotide
        F = np.empty((N, K), dtype=np.float64)
        for m, (i, j) in enumerate(step_indices):
            c = seqs_u8[:, i].astype(np.int64) * 4 + seqs_u8[:, j].astype(np.int64)
            F[:, m] = cell_scores[c]
    else:
        F = np.empty((N, 9 * K), dtype=np.float64)
        for m, (i, j) in enumerate(step_indices):
            c = seqs_u8[:, i].astype(np.int64) * 4 + seqs_u8[:, j].astype(np.int64)
            F[:, 9 * m : 9 * (m + 1)] = Q_V4[c]

    M = F.shape[1]

    # Build Order-1 nuisance matrix X1 (N, 1 + 3*P): intercept + 3 V_4 characters per position
    # Wait: because all 3 Kirchhoff flow constraints per shared boundary ARE linear combinations
    # of the 3 Order-1 base indicators at the shared position, residualizing F against X1
    # simultaneously enforces BOTH Order-1 independence AND exact Kirchhoff flow conservation!
    X1 = np.empty((N, 1 + 3 * P), dtype=np.float64)
    X1[:, 0] = 1.0
    char_mat = np.column_stack([CHI_R, CHI_S, CHI_K])  # (4, 3)
    for lp, p in enumerate(uniq_pos):
        X1[:, 1 + 3 * lp : 1 + 3 * (lp + 1)] = char_mat[seqs_u8[:, p]]

    # Within each stratum s, residualize BOTH F and g against X1 (exact Frisch-Waugh-Lovell
    # conditional score test under H_0: log-odds depends arbitrarily on stratum x Order-1 bases!).
    # Using logistic/binomial variance weight w_s = p_s (1 - p_s) from stratum prevalence:
    # Even better: fit within-stratum Order-1 logistic null? For speed & exactness under H_0,
    # within-stratum OLS residualization of F against X1 weighted by p_hat*(1-p_hat) is exact
    # when Order-1 effects are moderate, OR we can compute the exact stratum-wise centered score
    # with empirical sandwich covariance V_emp = sum_s sum_{i in s} r_i^2 f_tilde_i f_tilde_i^T!
    U_tot = np.zeros(M, dtype=np.float64)
    V_tot = np.zeros((M, M), dtype=np.float64)

    _, inv = np.unique(strata, return_inverse=True)
    S = int(inv.max()) + 1 if len(inv) > 0 else 0
    for s in range(S):
        idx = np.flatnonzero(inv == s)
        if len(idx) < 20:
            continue
        gs = g[idx]
        p_s = float(gs.mean())
        if p_s <= 0.0 or p_s >= 1.0:
            continue
        Xs = X1[idx]
        Fs = F[idx]
        # Fit Order-1 logistic regression (damped IRLS with backtracking) in this stratum so Order-1
        # main effects (even strong ones!) NEVER leak into the multi-step pairwise score!
        beta = np.zeros(Xs.shape[1], dtype=np.float64)
        beta[0] = math.log(p_s / (1.0 - p_s))
        reg_s = 1e-6 * np.eye(Xs.shape[1], dtype=np.float64)
        reg_s[0, 0] = 0.0

        def _nll(bv: np.ndarray) -> float:
            et = np.clip(Xs @ bv, -25.0, 25.0)
            return float(np.sum(np.logaddexp(0.0, et) - gs * et) + 0.5 * 1e-6 * np.sum(bv[1:] ** 2))

        cur_nll = _nll(beta)
        for _ in range(15):
            eta = np.clip(Xs @ beta, -20.0, 20.0)
            p_hat = 1.0 / (1.0 + np.exp(-eta))
            w_i = np.clip(p_hat * (1.0 - p_hat), 1e-8, None)
            H = (Xs.T * w_i) @ Xs + reg_s + 1e-9 * np.eye(Xs.shape[1])
            grad = Xs.T @ (gs - p_hat) - reg_s @ beta
            step = np.linalg.solve(H, grad)
            alpha = 1.0
            while alpha > 1e-4:
                cand = beta + alpha * step
                cand_nll = _nll(cand)
                if cand_nll <= cur_nll + 1e-9:
                    beta = cand
                    cur_nll = cand_nll
                    break
                alpha *= 0.5
            if float(np.max(np.abs(alpha * step))) < 1e-8:
                break
        eta = np.clip(Xs @ beta, -20.0, 20.0)
        p_hat = 1.0 / (1.0 + np.exp(-eta))
        w_i = np.clip(p_hat * (1.0 - p_hat), 1e-8, None)
        resid = gs - p_hat  # (n_s,)

        # Exact weighted Gram orthogonalization of Fs against Xs (removes Order-1 & Kirchhoff flows)
        XtWX = (Xs.T * w_i) @ Xs + 1e-9 * np.eye(Xs.shape[1])
        XtWF = (Xs.T * w_i) @ Fs
        F_orth = Fs - Xs @ np.linalg.solve(XtWX, XtWF)

        U_tot += F_orth.T @ resid
        # Exact Fisher variance under null: F_orth^T W F_orth
        V_tot += (F_orth.T * w_i) @ F_orth

    V_tot = 0.5 * (V_tot + V_tot.T)
    ev = np.linalg.eigvalsh(V_tot)
    max_ev = float(ev[-1]) if len(ev) > 0 else 0.0
    if max_ev <= 1e-12:
        return {"T_joint": 0.0, "df_joint": 0, "p_joint": 1.0, "T_pooled_1df": 0.0, "Z_pooled_1df": 0.0, "p_pooled_1df": 1.0}
    rank = int(np.sum(ev > 1e-9 * max_ev))
    V_pinv = np.linalg.pinv(V_tot, rcond=1e-9)
    T_joint = float(max(0.0, U_tot @ V_pinv @ U_tot))
    p_joint = float(chi2.sf(T_joint, df=rank))

    res: Dict[str, object] = {
        "T_joint": T_joint,
        "df_joint": rank,
        "p_joint": p_joint,
        "n_steps": K,
        "U": U_tot,
        "V": V_tot,
    }
    if template_4x4 is not None:
        # 1-df pooled window directional sum across all K steps
        ones = np.ones(K, dtype=np.float64)
        var_sum = float(ones @ V_tot @ ones)
        z_sum = float(ones @ U_tot) / math.sqrt(var_sum) if var_sum > 1e-14 else 0.0
        res["Z_pooled_1df"] = z_sum
        res["T_pooled_1df"] = z_sum * z_sum
        res["p_pooled_1df"] = float(chi2.sf(z_sum * z_sum, df=1))
    return res

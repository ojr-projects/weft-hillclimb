#!/usr/bin/env python3
"""weft_qec_core.py — Core mathematical primitives for Track 12 (WEFT-QEC).

Implements:
1. Cross-platform u64 bitplane AND + POPCNT triplet scanner (C99 ctypes wrapper
   around bitplane_popcnt.c compiled to scratch/tier2_lab/12_weft_qec/).
2. Collider-free disjoint-half stratification:
   (time_block x fixed_width_disjoint_half_activity), plus quantile & in-window
   variants strictly for oracle-fail demonstrations.
3. Dual-WEFT XOR-DEM Engine (Walsh-Hadamard space C = H_8 p):
   - Exact closed-form 8-term alternating-sign Mobius transform w_123
   - Batched constrained XOR-2 profile MLE (Newton / Fisher scoring)
   - Stratified 1-df dd-XOR2 profile-likelihood ratio G^2_{dd-XOR2} (Hardware vs Stim)
4. Incumbent Baselines (Gate 3 / Gate 4):
   - 30-line connected cumulant k_ijk (systematically biased on pairwise XOR triangles)
   - Moment-inverted w_123 / p_ijk plug-in with marginal-null & delta-method Wald SE
5. Primal Binary 2x2^3 IPF & dd (from 02_weft_fiber) for Gate 1 Oracle-Fail #1.
6. Primal Ternary A=3 ({0, 1, leaked}) 2x3^3 4-marginal e-flat IPF + stratified
   8-df CMH & 1-df (2,1,1) leakage-synergy contrast.
7. 4-Detector Witness M_mix2 Barrier (M_local3 vs M_burst2_quad) + D_l=0 invariance.

Bit convention for 8-cell binary tables (b in 0..7):
    b = 4*i + 2*j + k   for (i, j, k) in {0, 1}^3
"""

from __future__ import annotations

import ctypes
import math
import platform
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp

_REPO_ROOT = Path(__file__).resolve().parents[4]
_C_SRC = Path(__file__).resolve().parent / "bitplane_popcnt.c"
_SO_PATH = _REPO_ROOT / "scratch" / "tier2_lab" / "12_weft_qec" / "bitplane_popcnt.so"
_LIB_CACHE: Optional[ctypes.CDLL] = None

CANONICAL_ACT_EDGES = np.array(
    [0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.24, 0.28, 0.35, 0.50],
    dtype=np.float64,
)
CANONICAL_CONFIG: Dict[str, object] = {
    "act_edges": CANONICAL_ACT_EDGES.tolist(),
    "n_time_blocks": 4,
    "n_act_bins": int(CANONICAL_ACT_EDGES.size) + 1,
    "s_max": 4 * (int(CANONICAL_ACT_EDGES.size) + 1),
    "min_stratum_n": 500,
    "boundary_eps": 1e-4,
    "refine_top_k_o3": 256,
    "refine_top_k_o4": 275,
    "rao_pre_thresh": 2.0,
    "max_iter_h0": 80,
    "max_iter_h1": 80,
}

# ---------------------------------------------------------------------------
# Constants: Walsh-Hadamard H_8 and XOR-DEM incidence matrix
# ---------------------------------------------------------------------------

def _popcount_arr(x: np.ndarray) -> np.ndarray:
    out = np.zeros_like(x, dtype=np.int64)
    v = x.copy()
    while np.any(v > 0):
        out += (v & 1)
        v >>= 1
    return out


_IDX8 = np.arange(8, dtype=np.int64)
H8 = np.where((_popcount_arr(_IDX8[:, None] & _IDX8[None, :]) & 1) == 0, 1.0, -1.0)
# Subset bitmasks for w = (w_i, w_j, w_k, w_ij, w_ik, w_jk, w_ijk)
# Recall b = 4*i + 2*j + k -> i is bit 4, j is bit 2, k is bit 1.
S_MASKS_3 = np.array([4, 2, 1, 6, 5, 3, 7], dtype=np.int64)
M_XOR_3 = (_popcount_arr(_IDX8[:, None] & S_MASKS_3[None, :]) & 1).astype(np.float64)  # (8, 7)

# Alternating signs in Walsh-Hadamard Mobius identity:
# sum_{a=0}^7 (-1)^{pop(a)} log C_a = +8 * w_123
WH_ALT_SIGNS = np.where((_popcount_arr(_IDX8) & 1) == 0, 1.0, -1.0)

# Primal 2x2x2 sign vector: odd popcount (+), even popcount (-)
SIGN_VEC_PRIMAL = np.array([-1.0, +1.0, +1.0, -1.0, +1.0, -1.0, -1.0, +1.0], dtype=np.float64)

# 4-detector Walsh-Hadamard H_16 and pairwise XOR-DEM incidence (10 weights)
_IDX16 = np.arange(16, dtype=np.int64)
H16 = np.where((_popcount_arr(_IDX16[:, None] & _IDX16[None, :]) & 1) == 0, 1.0, -1.0)
# 4 detectors (i=8, j=4, k=2, l=1): 4 singletons + 6 pairs + optional 3-body {i,j,k} (mask 14)
S_MASKS_4_LOCAL3 = np.array([8, 4, 2, 1, 12, 10, 9, 6, 5, 3, 14], dtype=np.int64)
M_XOR_4_LOCAL3 = (_popcount_arr(_IDX16[:, None] & S_MASKS_4_LOCAL3[None, :]) & 1).astype(np.float64)
M_XOR_4_PAIR = M_XOR_4_LOCAL3[:, :10]


# ---------------------------------------------------------------------------
# 1. C99 Bitplane AND + POPCNT Scanner (Arm64 & x86_64 safe)
# ---------------------------------------------------------------------------

def _load_bitplane_lib() -> ctypes.CDLL:
    global _LIB_CACHE
    if _LIB_CACHE is not None:
        return _LIB_CACHE

    _SO_PATH.parent.mkdir(parents=True, exist_ok=True)
    need_build = (not _SO_PATH.exists()) or (_C_SRC.stat().st_mtime > _SO_PATH.stat().st_mtime)
    if need_build:
        cc = shutil.which("clang") or shutil.which("gcc")
        if cc is None:
            raise RuntimeError("No C compiler (clang/gcc) found for bitplane_popcnt.c")
        cmd = [cc, "-O3"]
        if platform.machine().lower() in ("x86_64", "amd64"):
            cmd.append("-mpopcnt")
        cmd.extend(["-shared", "-fPIC", "-o", str(_SO_PATH), str(_C_SRC), "-lm"])
        subprocess.run(cmd, check=True)

    lib = ctypes.CDLL(str(_SO_PATH))
    lib.scan_triplets_stratified_u64.argtypes = [
        ctypes.POINTER(ctypes.c_uint64),  # bitplanes
        ctypes.c_int,                     # S
        ctypes.c_int,                     # M
        ctypes.POINTER(ctypes.c_int32),   # stratum_N
        ctypes.POINTER(ctypes.c_int32),   # word_offsets
        ctypes.POINTER(ctypes.c_int32),   # out_n111
        ctypes.POINTER(ctypes.c_int32),   # out_n1
        ctypes.POINTER(ctypes.c_int32),   # out_n2
        ctypes.POINTER(ctypes.c_double),  # out_z
        ctypes.POINTER(ctypes.c_double),  # out_g2
        ctypes.POINTER(ctypes.c_double),  # out_num
        ctypes.POINTER(ctypes.c_double),  # out_var
    ]
    lib.scan_triplets_stratified_u64.restype = ctypes.c_int
    _LIB_CACHE = lib
    return lib


def triplet_index_list(M: int) -> np.ndarray:
    """Return (C(M, 3), 3) int32 array of (i, j, k) with 0 <= i < j < k < M."""
    out = []
    for i in range(M - 2):
        for j in range(i + 1, M - 1):
            for k in range(j + 1, M):
                out.append((i, j, k))
    return np.array(out, dtype=np.int32)


def pack_stratified_bitplanes(
    Z: np.ndarray,
    strata: Optional[np.ndarray] = None,
    n_strata: int = 1,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pack binary (N, M) matrix Z into concatenated u64 bitplanes per stratum."""
    Z_raw = np.asarray(Z)
    if Z_raw.ndim != 2:
        raise ValueError(f"Expected 2D binary array Z, got {Z_raw.shape}")
    Z = Z_raw.astype(np.uint8, copy=False)
    N, M = Z.shape
    if strata is None or n_strata <= 1:
        strata = np.zeros(N, dtype=np.int32)
        n_strata = 1
    else:
        strata = np.asarray(strata, dtype=np.int32)
        if strata.shape != (N,):
            raise ValueError(f"Expected strata shape ({N},), got {strata.shape}")
        if N > 0 and (int(strata.min()) < 0 or int(strata.max()) >= n_strata):
            raise ValueError(f"strata values must lie in [0, {n_strata - 1}]")

    chunks: List[np.ndarray] = []
    stratum_N = np.zeros(n_strata, dtype=np.int32)
    word_offsets = np.zeros(n_strata + 1, dtype=np.int32)

    for s in range(n_strata):
        Zs = Z[strata == s]
        Ns = int(Zs.shape[0])
        stratum_N[s] = Ns
        W = (Ns + 63) // 64
        word_offsets[s + 1] = word_offsets[s] + W
        if W == 0:
            continue
        pad = W * 64 - Ns
        Zt = np.ascontiguousarray(Zs.T)
        if pad > 0:
            Zt = np.pad(Zt, ((0, 0), (0, pad)), mode="constant", constant_values=0)
        packed_u8 = np.packbits(Zt, axis=1, bitorder="little")
        packed_u64 = np.ascontiguousarray(packed_u8).view(np.uint64)
        chunks.append(packed_u64.ravel())

    bitplanes = (
        np.ascontiguousarray(np.concatenate(chunks), dtype=np.uint64)
        if chunks
        else np.zeros(0, dtype=np.uint64)
    )
    return bitplanes, stratum_N, word_offsets


def extract_all_stratified_tables(
    Z: np.ndarray,
    strata: Optional[np.ndarray] = None,
    n_strata: int = 1,
    compute_primal_g2: bool = False,
) -> Dict[str, np.ndarray]:
    """Use C99 u64 bitplane AND+POPCNT to extract (T, S, 8) tables for ALL triplets."""
    lib = _load_bitplane_lib()
    Z = np.asarray(Z)
    N, M = Z.shape
    bitplanes, stratum_N, word_offsets = pack_stratified_bitplanes(Z, strata=strata, n_strata=n_strata)
    S = int(stratum_N.size)
    n_triplets = (M * (M - 1) * (M - 2)) // 6

    out_z = np.zeros(n_triplets, dtype=np.float64)
    out_num = np.zeros(n_triplets, dtype=np.float64)
    out_var = np.zeros(n_triplets, dtype=np.float64)
    out_n111 = np.zeros((S, n_triplets), dtype=np.int32)
    out_n1 = np.zeros((S, M), dtype=np.int32)
    out_n2 = np.zeros((S, M, M), dtype=np.int32)

    if compute_primal_g2:
        out_g2 = np.zeros(n_triplets, dtype=np.float64)
        p_g2 = out_g2.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    else:
        out_g2 = None
        p_g2 = ctypes.POINTER(ctypes.c_double)()

    bp_ptr = (
        bitplanes.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
        if bitplanes.size > 0
        else ctypes.POINTER(ctypes.c_uint64)()
    )

    rc = lib.scan_triplets_stratified_u64(
        bp_ptr,
        int(S),
        int(M),
        stratum_N.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        word_offsets.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        out_n111.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        out_n1.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        out_n2.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        out_z.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        p_g2,
        out_num.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_var.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if rc != 0:
        raise RuntimeError(f"scan_triplets_stratified_u64 failed with rc={rc}")

    triplets = triplet_index_list(M)
    ii = triplets[:, 0]
    jj = triplets[:, 1]
    kk = triplets[:, 2]

    n111_ts = out_n111.T.astype(np.int64)
    ni = out_n1[:, ii].T.astype(np.int64)
    nj = out_n1[:, jj].T.astype(np.int64)
    nk = out_n1[:, kk].T.astype(np.int64)
    nij = out_n2[:, ii, jj].T.astype(np.int64)
    nik = out_n2[:, ii, kk].T.astype(np.int64)
    njk = out_n2[:, jj, kk].T.astype(np.int64)
    Ns = stratum_N[None, :].astype(np.int64)

    tabs = np.empty((n_triplets, S, 8), dtype=np.int64)
    tabs[:, :, 7] = n111_ts
    tabs[:, :, 6] = nij - n111_ts
    tabs[:, :, 5] = nik - n111_ts
    tabs[:, :, 3] = njk - n111_ts
    tabs[:, :, 4] = ni - nij - nik + n111_ts
    tabs[:, :, 2] = nj - nij - njk + n111_ts
    tabs[:, :, 1] = nk - nik - njk + n111_ts
    tabs[:, :, 0] = Ns - ni - nj - nk + nij + nik + njk - n111_ts

    res = {
        "tables": tabs,
        "triplets": triplets,
        "stratum_N": stratum_N.astype(np.int64),
        "primal_z": out_z,
        "primal_num": out_num,
        "primal_var": out_var,
    }
    if out_g2 is not None:
        res["primal_g2"] = out_g2
    return res


# ---------------------------------------------------------------------------
# 2. Collider-Free Disjoint-Half + Time-Block Stratification
# ---------------------------------------------------------------------------

def compute_joint_strata_pair(
    activity_source_A: np.ndarray,
    time_A: np.ndarray,
    activity_source_B: np.ndarray,
    time_B: np.ndarray,
    n_act_bins: int = 20,
    method: str = "fixed_width",
) -> Tuple[np.ndarray, np.ndarray, int]:
    """Assign matching integer strata 0..S-1 to Hardware (A) and Stim (B).

    Uses strictly fixed-width value-space bins [0, 1] by default (bin width
    1/n_act_bins = 0.05 for n_act_bins=20) so quiet shots (~0.01-0.04) and
    cosmic-ray burst shots (~0.15-0.30) NEVER share a stratum, avoiding the
    equal-quantile valley-straddling trap.

    `method="quantile"` is provided strictly for oracle-fail demonstrations.
    """
    rA = np.asarray(activity_source_A, dtype=np.float64)
    rB = np.asarray(activity_source_B, dtype=np.float64)
    if rA.ndim == 2:
        rA = rA.mean(axis=1)
    if rB.ndim == 2:
        rB = rB.mean(axis=1)
    tA = np.asarray(time_A, dtype=np.int64)
    tB = np.asarray(time_B, dtype=np.int64)

    if n_act_bins <= 1:
        bA = np.zeros(rA.size, dtype=np.int64)
        bB = np.zeros(rB.size, dtype=np.int64)
    elif method == "fixed_width":
        bA = np.clip(np.floor(rA * n_act_bins).astype(np.int64), 0, n_act_bins - 1)
        bB = np.clip(np.floor(rB * n_act_bins).astype(np.int64), 0, n_act_bins - 1)
    elif method == "quantile":
        qs = np.linspace(0.0, 1.0, n_act_bins + 1)[1:-1]
        edges = np.unique(np.quantile(np.concatenate([rA, rB]), qs))
        bA = np.searchsorted(edges, rA, side="right").astype(np.int64)
        bB = np.searchsorted(edges, rB, side="right").astype(np.int64)
    else:
        raise ValueError(f"Unknown stratification method: {method}")

    stride = max(int(bA.max()) + 1, int(bB.max()) + 1, 1)
    rawA = tA * stride + bA
    rawB = tB * stride + bB
    raw_all = np.concatenate([rawA, rawB])
    _, compact = np.unique(raw_all, return_inverse=True)
    compact = compact.astype(np.int32)
    nA = rA.size
    return compact[:nA], compact[nA:], int(compact.max()) + 1


# ---------------------------------------------------------------------------
# 3. Dual-WEFT XOR-DEM Engine (Walsh-Hadamard Space)
# ---------------------------------------------------------------------------

def xor_dem_probs(w: np.ndarray) -> np.ndarray:
    """Exact 8-cell probabilities p_b = (1/8) H_8 exp(-2 M w) from 7 weights w."""
    w = np.asarray(w, dtype=np.float64)
    eta = -2.0 * np.einsum("...m,am->...a", w, M_XOR_3)
    c = np.exp(np.clip(eta, -50.0, 50.0))
    return 0.125 * np.einsum("...a,ba->...b", c, H8)


def xor_dem_w_from_probs(p: np.ndarray, eps: float = 1e-12) -> np.ndarray:
    """Exact inverse Walsh-Hadamard Mobius map from 8-cell probabilities to 7 weights."""
    p = np.asarray(p, dtype=np.float64)
    c = np.einsum("...b,ab->...a", p, H8)
    c_pos = np.maximum(c, eps)
    log_c = np.log(c_pos)
    # Inverse of log_c = -2 M w: note for any subset s in S_MASKS_3,
    # sum_a (-1)^{pop(a & s)} log_c[a] ? Wait: H8[a, s] = (-1)^{pop(a & s)},
    # M[a, m] = (1 - H8[a, s_m]) / 2, so for m in 0..6:
    # sum_{a=0}^7 H8[a, s_m] log_c[a] = -2 sum_n w_n sum_a H8[a, s_m] (1 - H8[a, s_n])/2 = +8 w_m!
    # Check m=6 (s=7): sum_a H8[a, 7] log_c[a] = sum_a (-1)^{pop(a)} log_c[a] = +8 w_123!
    h_sub = H8[:, S_MASKS_3]  # (8, 7)
    return 0.125 * np.einsum("...a,am->...m", log_c, h_sub)


def xor_dem_w123_plugin(tables: np.ndarray, pseudocount: float = 0.0) -> Tuple[np.ndarray, np.ndarray]:
    """Closed-form plug-in w_123 and delta-method Wald SE on (..., 8) tables."""
    t = np.asarray(tables, dtype=np.float64) + pseudocount
    N = np.maximum(t.sum(axis=-1), 1.0)
    p = t / N[..., None]
    c = np.einsum("...b,ab->...a", p, H8)
    c_safe = np.maximum(c, 1e-12)
    log_c = np.log(c_safe)
    w123 = 0.125 * np.einsum("...a,a->...", log_c, WH_ALT_SIGNS)
    # Derivative d(w123)/d(p_b) = (1/8) * sum_a (-1)^{pop(a)} * H8[b, a] / c_a
    # Since H8 is symmetric:
    inv_c_signed = (WH_ALT_SIGNS / c_safe)  # (..., 8)
    grad_p = 0.125 * np.einsum("...a,ba->...b", inv_c_signed, H8)
    eg1 = np.sum(p * grad_p, axis=-1)
    eg2 = np.sum(p * (grad_p * grad_p), axis=-1)
    var_w = np.maximum(eg2 - eg1 * eg1, 0.0) / N
    return w123, np.sqrt(var_w)


def _eval_xor_probs_grad_fisher(
    n: np.ndarray,
    w: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate p, log-likelihood, score grad_w, and expected Fisher info I_w on (K, 8) tables."""
    K = n.shape[0]
    eta = -2.0 * (w @ M_XOR_3.T)
    c = np.exp(np.clip(eta, -40.0, 40.0))
    p = 0.125 * (c @ H8.T)  # (K, 8)
    p_safe = np.maximum(p, 1e-300)
    ll = np.sum(np.where(n > 0.0, n * np.log(p_safe), 0.0), axis=-1)

    r = np.where(n > 0.0, n / p_safe, 0.0)
    grad_w = -0.25 * (((r @ H8) * c) @ M_XOR_3)  # (K, 7)

    # dp[k, b, m] = -0.25 * sum_a H8[b, a] * c[k, a] * M_XOR_3[a, m] via single BLAS gemm
    cM = (-0.25 * c[:, :, None] * M_XOR_3[None, :, :]).transpose(1, 0, 2).reshape(8, -1)
    dp = (H8 @ cM).reshape(8, K, 7).transpose(1, 0, 2)  # (K, 8, 7)

    N_tot = np.sum(n, axis=-1, keepdims=True)
    p_fisher = np.maximum(p, 1e-12)
    wt = np.sqrt(N_tot / p_fisher)[:, :, None] * dp
    I_w = np.matmul(wt.transpose(0, 2, 1), wt)  # (K, 7, 7)
    return p, ll, grad_w, I_w


def _init_feasible_w(n: np.ndarray) -> np.ndarray:
    """Initialize strictly interior weights w (all p_b > 1e-9) from Jeffreys counts."""
    N = np.maximum(n.sum(axis=-1, keepdims=True), 1.0)
    p0 = (n + 0.5) / (N + 4.0)
    w = xor_dem_w_from_probs(p0, eps=1e-6)
    w = np.clip(w, -2.0, 5.0)
    p = xor_dem_probs(w)
    bad = np.min(p, axis=-1) <= 1e-7
    if np.any(bad):
        # Clamp to valid Bernoulli XOR-DEM cone (w_i >= 2e-3, w_ij >= 0, w_123 = 0)
        w[bad, :3] = np.maximum(w[bad, :3], 2e-3)
        w[bad, 3:6] = np.maximum(w[bad, 3:6], 0.0)
        w[bad, 6] = 0.0
    return w


def fit_xor2_profile_mle_batch(
    counts: np.ndarray,
    w123_fixed: float | np.ndarray = 0.0,
    max_iter: int = 25,
    tol: float = 1e-10,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Batched exact 6-parameter XOR-2 profile MLE with fixed w_123.

    Returns:
        q_hat: (..., 8) fitted probabilities
        ll:    (...,) log-likelihood
        u_hat: (..., 6) fitted 1-body + 2-body weights
    """
    orig_shape = np.asarray(counts).shape[:-1]
    n = np.asarray(counts, dtype=np.float64).reshape(-1, 8)
    K = n.shape[0]
    w_fix = np.broadcast_to(np.asarray(w123_fixed, dtype=np.float64), orig_shape).reshape(K)

    w = _init_feasible_w(n)
    w[:, 6] = w_fix
    p_init = xor_dem_probs(w)
    bad = np.min(p_init, axis=-1) <= 1e-7
    if np.any(bad):
        # Independent-marginal XOR-DEM fallback (interior for nonnegative marginals)
        nb = n[bad]
        Nb = np.maximum(nb.sum(axis=-1, keepdims=True), 1.0)
        pm = np.stack([
            nb[:, 4:].sum(axis=-1),
            nb[:, [2, 3, 6, 7]].sum(axis=-1),
            nb[:, [1, 3, 5, 7]].sum(axis=-1),
        ], axis=-1) / Nb
        pm = np.clip(pm, 1e-3, 0.49)
        w[bad, :3] = -0.5 * np.log(1.0 - 2.0 * pm)
        w[bad, 3:6] = 0.0
        still = np.min(xor_dem_probs(w[bad]), axis=-1) <= 1e-7
        if np.any(still):
            idx_s = np.where(bad)[0][still]
            w[idx_s, :3] = np.maximum(w[idx_s, :3], np.maximum(0.8, np.abs(w_fix[idx_s])[:, None] + 0.8))
            w[idx_s, 3:6] = 0.0

    N_tot = n.sum(axis=-1)
    active = N_tot > 0.0
    reg = 1e-11 * np.eye(6, dtype=np.float64)[None, :, :]

    for _ in range(max_iter):
        if not np.any(active):
            break
        idx = np.where(active)[0]
        na = n[idx]
        wa = w[idx]
        p, ll, grad_w, I_w = _eval_xor_probs_grad_fisher(na, wa)
        g_u = grad_w[:, :6]
        tr_u = np.maximum(np.trace(I_w[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
        J = I_w[:, :6, :6] + (1e-9 * tr_u)[:, None, None] * np.eye(6, dtype=np.float64)[None, :, :]

        # Check convergence (scale-invariant relative gradient + step size)
        g_norm = np.max(np.abs(g_u), axis=-1)
        step_u = np.linalg.solve(J, g_u[:, :, None])[..., 0]
        snorm = np.max(np.abs(step_u), axis=-1)
        conv = (g_norm < tol * np.maximum(N_tot[idx], 1.0)) | (snorm < 1e-8)
        if np.all(conv):
            break
        active[idx[conv]] = False
        keep = ~conv
        idx_k = idx[keep]
        na_k = na[keep]
        wa_k = wa[keep]
        ll_k = ll[keep]
        step_u = step_u[keep]

        # Cap step norm for stability
        scale = np.minimum(1.0, 0.5 / np.maximum(snorm[keep], 1e-12))
        step_u *= scale[:, None]

        # Vectorized backtracking line search preserving p > 1e-15 & non-decreasing ll
        alpha = np.ones(idx_k.size, dtype=np.float64)
        accepted = np.zeros(idx_k.size, dtype=bool)
        u_new = wa_k[:, :6].copy()
        for _ls in range(20):
            rem = ~accepted
            if not np.any(rem):
                break
            w_cand = wa_k[rem].copy()
            w_cand[:, :6] += alpha[rem, None] * step_u[rem]
            p_cand = xor_dem_probs(w_cand)
            feas = np.min(p_cand, axis=-1) > 1e-12
            p_safe = np.maximum(p_cand, 1e-300)
            ll_cand = np.sum(np.where(na_k[rem] > 0.0, na_k[rem] * np.log(p_safe), 0.0), axis=-1)
            ok = feas & (ll_cand >= ll_k[rem] - 1e-11 * np.maximum(1.0, np.abs(ll_k[rem])))
            rem_idx = np.where(rem)[0]
            ok_idx = rem_idx[ok]
            u_new[ok_idx] = w_cand[ok, :6]
            accepted[ok_idx] = True
            alpha[rem_idx[~ok]] *= 0.5

        w[idx_k[accepted], :6] = u_new[accepted]
        active[idx_k[~accepted]] = False

    p_final, ll_final, _, _ = _eval_xor_probs_grad_fisher(n, w)
    return (
        p_final.reshape(*orig_shape, 8),
        ll_final.reshape(orig_shape),
        w[:, :6].reshape(*orig_shape, 6),
    )


def xor2_g2_1sample_batch(counts: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact 1-sample Dual-WEFT G^2_XOR2 and signed Z against w_123 = 0."""
    n = np.asarray(counts, dtype=np.float64)
    N = np.maximum(n.sum(axis=-1, keepdims=True), 1.0)
    p_sat = n / N
    ll_sat = np.sum(np.where(n > 0.0, n * np.log(np.maximum(p_sat, 1e-300)), 0.0), axis=-1)
    _, ll_null, _ = fit_xor2_profile_mle_batch(n, w123_fixed=0.0)
    g2 = np.maximum(0.0, 2.0 * (ll_sat - ll_null))
    w123_hat, _ = xor_dem_w123_plugin(n, pseudocount=0.5)
    z = np.sign(w123_hat) * np.sqrt(g2)
    return g2, z, w123_hat


def _schur_solve_ab_h0(
    nA: np.ndarray,
    nB: np.ndarray,
    wA: np.ndarray,
    wB: np.ndarray,
    max_iter: int = 20,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Solve H0: common gamma_{t,s} across A and B, wA=(uA, gamma), wB=(uB, gamma).

    Inputs have shape (M_act, 8) / (M_act, 7) for active (triple, stratum) pairs.
    Returns (wA, wB, ll_tot, (gA_f, IA_f, gB_f, IB_f)).
    """
    M_act = nA.shape[0]
    if M_act == 0:
        z0 = np.zeros(0, dtype=np.float64)
        return wA, wB, z0, z0, z0

    reg6 = 1e-11 * np.eye(6, dtype=np.float64)[None, :, :]
    active = np.ones(M_act, dtype=bool)

    for _ in range(max_iter):
        idx = np.where(active)[0]
        if idx.size == 0:
            break
        nA_a, nB_a = nA[idx], nB[idx]
        wA_a, wB_a = wA[idx], wB[idx]
        _, llA, gA, IA = _eval_xor_probs_grad_fisher(nA_a, wA_a)
        _, llB, gB, IB = _eval_xor_probs_grad_fisher(nB_a, wB_a)
        ll_tot = llA + llB

        eye6 = np.eye(6, dtype=np.float64)[None, :, :]
        trA = np.maximum(np.trace(IA[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
        trB = np.maximum(np.trace(IB[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
        JA = IA[:, :6, :6] + (1e-9 * trA)[:, None, None] * eye6
        JB = IB[:, :6, :6] + (1e-9 * trB)[:, None, None] * eye6
        bA = IA[:, :6, 6]
        bB = IB[:, :6, 6]
        hA = IA[:, 6, 6]
        hB = IB[:, 6, 6]
        rhsA = np.stack([bA, gA[:, :6]], axis=-1)  # (K, 6, 2)
        rhsB = np.stack([bB, gB[:, :6]], axis=-1)
        solA = np.linalg.solve(JA, rhsA)
        solB = np.linalg.solve(JB, rhsB)
        vA, rA = solA[:, :, 0], solA[:, :, 1]
        vB, rB = solB[:, :, 0], solB[:, :, 1]

        IprofA = np.maximum(hA - np.sum(bA * vA, axis=-1), 1e-12)
        IprofB = np.maximum(hB - np.sum(bB * vB, axis=-1), 1e-12)
        gtilA = gA[:, 6] - np.sum(bA * rA, axis=-1)
        gtilB = gB[:, 6] - np.sum(bB * rB, axis=-1)

        d_gamma = (gtilA + gtilB) / (IprofA + IprofB)
        d_uA = rA - vA * d_gamma[:, None]
        d_uB = rB - vB * d_gamma[:, None]

        # Check convergence (scale-invariant relative gradient + step size)
        max_g = np.maximum(
            np.max(np.abs(gA[:, :6]), axis=-1),
            np.maximum(np.max(np.abs(gB[:, :6]), axis=-1), np.abs(gA[:, 6] + gB[:, 6])),
        )
        dwA = np.concatenate([d_uA, d_gamma[:, None]], axis=-1)
        dwB = np.concatenate([d_uB, d_gamma[:, None]], axis=-1)
        sn = np.maximum(np.max(np.abs(dwA), axis=-1), np.max(np.abs(dwB), axis=-1))
        N_scale = np.maximum(nA_a.sum(axis=-1) + nB_a.sum(axis=-1), 1.0)
        conv = (max_g < 1e-10 * N_scale) | (sn < 1e-8)
        if np.all(conv):
            break
        active[idx[conv]] = False
        keep = ~conv
        idx_k = idx[keep]
        nA_k, nB_k = nA_a[keep], nB_a[keep]
        wA_k, wB_k = wA_a[keep], wB_a[keep]
        ll_k = ll_tot[keep]

        dwA = dwA[keep]
        dwB = dwB[keep]
        sc = np.minimum(1.0, 0.5 / np.maximum(sn[keep], 1e-12))
        dwA *= sc[:, None]
        dwB *= sc[:, None]

        alpha = np.ones(idx_k.size, dtype=np.float64)
        acc = np.zeros(idx_k.size, dtype=bool)
        wA_new, wB_new = wA_k.copy(), wB_k.copy()
        for _ls in range(20):
            rem = ~acc
            if not np.any(rem):
                break
            cA = wA_k[rem] + alpha[rem, None] * dwA[rem]
            cB = wB_k[rem] + alpha[rem, None] * dwB[rem]
            pA = xor_dem_probs(cA)
            pB = xor_dem_probs(cB)
            feas = (np.min(pA, axis=-1) > 1e-12) & (np.min(pB, axis=-1) > 1e-12)
            llA_c = np.sum(np.where(nA_k[rem] > 0.0, nA_k[rem] * np.log(np.maximum(pA, 1e-300)), 0.0), axis=-1)
            llB_c = np.sum(np.where(nB_k[rem] > 0.0, nB_k[rem] * np.log(np.maximum(pB, 1e-300)), 0.0), axis=-1)
            ok = feas & ((llA_c + llB_c) >= ll_k[rem] - 1e-11 * np.maximum(1.0, np.abs(ll_k[rem])))
            rem_idx = np.where(rem)[0]
            ok_idx = rem_idx[ok]
            wA_new[ok_idx] = cA[ok]
            wB_new[ok_idx] = cB[ok]
            acc[ok_idx] = True
            alpha[rem_idx[~ok]] *= 0.5

        wA[idx_k[acc]] = wA_new[acc]
        wB[idx_k[acc]] = wB_new[acc]
        active[idx_k[~acc]] = False

    _, llA_f, gA_f, IA_f = _eval_xor_probs_grad_fisher(nA, wA)
    _, llB_f, gB_f, IB_f = _eval_xor_probs_grad_fisher(nB, wB)
    return wA, wB, llA_f + llB_f, (gA_f, IA_f, gB_f, IB_f)


def dd_xor2_stratified_batch(
    tables_A: np.ndarray,
    tables_B: np.ndarray,
    refine_top_k: Optional[int] = None,
    rao_pre_thresh: float = 2.0,
    max_iter_h0: int = 50,
    max_iter_h1: int = 60,
    min_stratum_n: int = 25,
    boundary_eps: float = 1e-4,
) -> Dict[str, np.ndarray]:
    """Stratified 1-df Dual-WEFT dd-XOR2 profile-likelihood test (Hardware A vs Stim B).

    Accepts (T, S, 8) tables (or (S, 8) / (8,) single triple).
    Tests H0: w_{123}^{(A,s)} = w_{123}^{(B,s)} = gamma_s
       vs H1: w_{123}^{(A,s)} = gamma_s + Delta, w_{123}^{(B,s)} = gamma_s.
    Strata where either N_{A,s} < min_stratum_n or N_{B,s} < min_stratum_n drop out.
    """
    A_in = np.asarray(tables_A, dtype=np.float64)
    B_in = np.asarray(tables_B, dtype=np.float64)
    squeeze_out = False
    if A_in.ndim == 1:
        A_in = A_in[None, None, :]
        B_in = B_in[None, None, :]
        squeeze_out = True
    elif A_in.ndim == 2:
        A_in = A_in[None, :, :]
        B_in = B_in[None, :, :]

    T, S, _ = A_in.shape
    NA_sum = A_in.sum(axis=-1)
    NB_sum = B_in.sum(axis=-1)

    def _marg_ok(X: np.ndarray) -> np.ndarray:
        ni = X[..., 4:].sum(axis=-1)
        nj = X[..., [2, 3, 6, 7]].sum(axis=-1)
        nk = X[..., [1, 3, 5, 7]].sum(axis=-1)
        return (ni >= 3.0) & (nj >= 3.0) & (nk >= 3.0)

    valid_mask = (
        (NA_sum >= float(min_stratum_n))
        & (NB_sum >= float(min_stratum_n))
        & _marg_ok(A_in)
        & _marg_ok(B_in)
    )  # (T, S)

    t_idx, s_idx = np.where(valid_mask)
    if t_idx.size == 0:
        z0 = np.zeros(T, dtype=np.float64)
        out = {"g2": z0, "z": z0, "delta_hat": z0, "z_rao": z0}
        return {k: float(v[0]) for k, v in out.items()} if squeeze_out else out

    nA_act = A_in[t_idx, s_idx] + boundary_eps
    nB_act = B_in[t_idx, s_idx] + boundary_eps
    wA0 = _init_feasible_w(nA_act)
    wB0 = _init_feasible_w(nB_act)
    # Initialize common gamma_s inside feasible domain of both A and B
    gamma0 = 0.5 * (wA0[:, 6] + wB0[:, 6])
    wA0[:, 6] = gamma0
    wB0[:, 6] = gamma0
    pA = xor_dem_probs(wA0)
    pB = xor_dem_probs(wB0)
    bad = (np.min(pA, axis=-1) <= 1e-7) | (np.min(pB, axis=-1) <= 1e-7)
    if np.any(bad):
        # A nonnegative pairwise XOR-DEM with w_123 = 0 is strictly interior (p_b > 0)
        wA0[bad, 6] = 0.0
        wB0[bad, 6] = 0.0
        wA0[bad, :3] = np.maximum(wA0[bad, :3], 2e-3)
        wB0[bad, :3] = np.maximum(wB0[bad, :3], 2e-3)
        wA0[bad, 3:6] = np.maximum(wA0[bad, 3:6], 0.0)
        wB0[bad, 3:6] = np.maximum(wB0[bad, 3:6], 0.0)

    wA_h0, wB_h0, ll_h0_act, (gA, IA, gB, IB) = _schur_solve_ab_h0(
        nA_act, nB_act, wA0, wB0, max_iter=max_iter_h0
    )

    # Exact Rao score across strata for each triple
    eye6 = np.eye(6, dtype=np.float64)[None, :, :]
    trA0 = np.maximum(np.trace(IA[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
    trB0 = np.maximum(np.trace(IB[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
    solA = np.linalg.solve(IA[:, :6, :6] + (1e-9 * trA0)[:, None, None] * eye6, np.stack([IA[:, :6, 6], gA[:, :6]], axis=-1))
    solB = np.linalg.solve(IB[:, :6, :6] + (1e-9 * trB0)[:, None, None] * eye6, np.stack([IB[:, :6, 6], gB[:, :6]], axis=-1))
    vA, rA = solA[:, :, 0], solA[:, :, 1]
    vB, rB = solB[:, :, 0], solB[:, :, 1]
    IprofA = np.maximum(IA[:, 6, 6] - np.sum(IA[:, :6, 6] * vA, axis=-1), 1e-12)
    IprofB = np.maximum(IB[:, 6, 6] - np.sum(IB[:, :6, 6] * vB, axis=-1), 1e-12)
    gtilA = gA[:, 6] - np.sum(IA[:, :6, 6] * rA, axis=-1)
    gtilB = gB[:, 6] - np.sum(IB[:, :6, 6] * rB, axis=-1)

    w_sum0 = np.maximum(IprofA + IprofB, 1e-12)
    fracA0 = IprofA / w_sum0
    fracB0 = IprofB / w_sum0
    num_act = fracB0 * gtilA - fracA0 * gtilB
    info_act = np.where(IprofA <= IprofB, IprofA * fracB0, IprofB * fracA0)

    U_tot = np.bincount(t_idx, weights=num_act, minlength=T)
    I_tot = np.bincount(t_idx, weights=info_act, minlength=T)
    ll_h0_tot = np.bincount(t_idx, weights=ll_h0_act, minlength=T)
    z_rao = np.where(I_tot > 1e-12, U_tot / np.sqrt(np.maximum(I_tot, 1e-12)), 0.0)

    # Choose subset of triples for exact H1 profile-likelihood optimization
    if refine_top_k is None:
        sel_mask = np.ones(T, dtype=bool)
    else:
        sel_mask = np.abs(z_rao) >= rao_pre_thresh
        top_k = min(int(refine_top_k), T)
        if top_k > 0:
            top_idx = np.argpartition(np.abs(z_rao), -top_k)[-top_k:]
            sel_mask[top_idx] = True

    sel_triples = np.where(sel_mask)[0]
    g2_out = z_rao ** 2
    delta_out = np.where(I_tot > 1e-12, U_tot / np.maximum(I_tot, 1e-12), 0.0)

    if sel_triples.size > 0:
        # Map selected active pairs to compact triple indices 0..T_sel-1
        inv_map = np.full(T, -1, dtype=np.int64)
        inv_map[sel_triples] = np.arange(sel_triples.size, dtype=np.int64)
        pair_sel = inv_map[t_idx] >= 0
        sub_t = inv_map[t_idx[pair_sel]]
        T_sel = sel_triples.size

        nA_s = nA_act[pair_sel]
        nB_s = nB_act[pair_sel]
        wA_s = wA_h0[pair_sel].copy()
        wB_s = wB_h0[pair_sel].copy()
        ll_h0_sel = ll_h0_tot[sel_triples]
        ll_curr_sel = ll_h0_sel.copy()
        delta_t = np.zeros(T_sel, dtype=np.float64)
        active_t = np.ones(T_sel, dtype=bool)

        for _ in range(max_iter_h1):
            pair_act = active_t[sub_t]
            if not np.any(pair_act):
                break
            _, llA_c, gA_c, IA_c = _eval_xor_probs_grad_fisher(nA_s, wA_s)
            _, llB_c, gB_c, IB_c = _eval_xor_probs_grad_fisher(nB_s, wB_s)
            ll_curr_sel = np.bincount(sub_t, weights=llA_c + llB_c, minlength=T_sel)

            trAc = np.maximum(np.trace(IA_c[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
            trBc = np.maximum(np.trace(IB_c[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
            solA = np.linalg.solve(
                IA_c[:, :6, :6] + (1e-9 * trAc)[:, None, None] * eye6, np.stack([IA_c[:, :6, 6], gA_c[:, :6]], axis=-1)
            )
            solB = np.linalg.solve(
                IB_c[:, :6, :6] + (1e-9 * trBc)[:, None, None] * eye6, np.stack([IB_c[:, :6, 6], gB_c[:, :6]], axis=-1)
            )
            vA, rA = solA[:, :, 0], solA[:, :, 1]
            vB, rB = solB[:, :, 0], solB[:, :, 1]
            IprofA = np.maximum(IA_c[:, 6, 6] - np.sum(IA_c[:, :6, 6] * vA, axis=-1), 1e-12)
            IprofB = np.maximum(IB_c[:, 6, 6] - np.sum(IB_c[:, :6, 6] * vB, axis=-1), 1e-12)
            gtilA = gA_c[:, 6] - np.sum(IA_c[:, :6, 6] * rA, axis=-1)
            gtilB = gB_c[:, 6] - np.sum(IB_c[:, :6, 6] * rB, axis=-1)

            w_sum_p = np.maximum(IprofA + IprofB, 1e-12)
            fracA_p = IprofA / w_sum_p
            fracB_p = IprofB / w_sum_p
            num_p = fracB_p * gtilA - fracA_p * gtilB
            den_p = np.where(IprofA <= IprofB, IprofA * fracB_p, IprofB * fracA_p)
            num_t = np.bincount(sub_t, weights=num_p, minlength=T_sel)
            den_t = np.bincount(sub_t, weights=den_p, minlength=T_sel)

            d_Delta_t = np.where(den_t > 1e-12, num_t / np.maximum(den_t, 1e-12), 0.0)
            d_Delta_p = d_Delta_t[sub_t]
            d_gamma_p = (gtilA + gtilB) / w_sum_p - fracA_p * d_Delta_p
            dwA_p = np.concatenate([rA - vA * (d_gamma_p + d_Delta_p)[:, None], (d_gamma_p + d_Delta_p)[:, None]], axis=-1)
            dwB_p = np.concatenate([rB - vB * d_gamma_p[:, None], d_gamma_p[:, None]], axis=-1)

            # Cap step per triple & check convergence
            max_p = np.maximum(np.max(np.abs(dwA_p), axis=-1), np.max(np.abs(dwB_p), axis=-1))
            max_t = np.zeros(T_sel, dtype=np.float64)
            np.maximum.at(max_t, sub_t, max_p)
            N_t = np.bincount(sub_t, weights=nA_s.sum(axis=-1) + nB_s.sum(axis=-1), minlength=T_sel)
            conv_t = (np.abs(num_t) < 1e-9 * np.maximum(N_t, 1.0)) | (max_t < 1e-8) | (~active_t)
            if np.all(conv_t):
                break
            sc_t = np.minimum(1.0, 0.5 / np.maximum(max_t, 1e-12))
            sc_p = sc_t[sub_t]
            dwA_p *= sc_p[:, None]
            dwB_p *= sc_p[:, None]
            d_Delta_t *= sc_t

            # Triple-level backtracking line search
            alpha_t = np.ones(T_sel, dtype=np.float64)
            acc_t = conv_t.copy()
            for _ls in range(20):
                rem_t = ~acc_t
                if not np.any(rem_t):
                    break
                rem_p = rem_t[sub_t]
                a_p = alpha_t[sub_t[rem_p], None]
                cA = wA_s[rem_p] + a_p * dwA_p[rem_p]
                cB = wB_s[rem_p] + a_p * dwB_p[rem_p]
                pA = xor_dem_probs(cA)
                pB = xor_dem_probs(cB)
                feas_p = (np.min(pA, axis=-1) > 1e-12) & (np.min(pB, axis=-1) > 1e-12)
                feas_t = np.ones(T_sel, dtype=bool)
                np.logical_and.at(feas_t, sub_t[rem_p], feas_p)

                llA_c = np.sum(np.where(nA_s[rem_p] > 0.0, nA_s[rem_p] * np.log(np.maximum(pA, 1e-300)), 0.0), axis=-1)
                llB_c = np.sum(np.where(nB_s[rem_p] > 0.0, nB_s[rem_p] * np.log(np.maximum(pB, 1e-300)), 0.0), axis=-1)
                ll_cand_t = np.bincount(sub_t[rem_p], weights=llA_c + llB_c, minlength=T_sel)
                ok_t = rem_t & feas_t & (ll_cand_t >= ll_curr_sel - 1e-11 * np.maximum(1.0, np.abs(ll_curr_sel)))

                if np.any(ok_t):
                    ok_p = ok_t[sub_t]
                    a_ok = alpha_t[sub_t[ok_p], None]
                    wA_s[ok_p] += a_ok * dwA_p[ok_p]
                    wB_s[ok_p] += a_ok * dwB_p[ok_p]
                    delta_t[ok_t] += alpha_t[ok_t] * d_Delta_t[ok_t]
                    acc_t[ok_t] = True

                fail_t = rem_t & (~ok_t)
                alpha_t[fail_t] *= 0.5

            failed_ls = (~acc_t) & (~conv_t)
            active_t[failed_ls] = False

        _, llA_f, _, _ = _eval_xor_probs_grad_fisher(nA_s, wA_s)
        _, llB_f, _, _ = _eval_xor_probs_grad_fisher(nB_s, wB_s)
        ll_h1_sel = np.bincount(sub_t, weights=llA_f + llB_f, minlength=T_sel)
        g2_sel = np.maximum(0.0, 2.0 * (ll_h1_sel - ll_h0_sel))
        g2_out[sel_triples] = g2_sel
        delta_out[sel_triples] = delta_t

    z_out = np.sign(np.where(delta_out != 0.0, delta_out, z_rao)) * np.sqrt(np.maximum(g2_out, 0.0))
    out = {"g2": g2_out, "z": z_out, "delta_hat": delta_out, "z_rao": z_rao}
    if squeeze_out:
        return {k: float(v[0]) for k, v in out.items()}
    return out


# ---------------------------------------------------------------------------
# 4. Incumbent Baselines (Gate 3 & Gate 4 Benchmarks)
# ---------------------------------------------------------------------------

def baseline_connected_cumulant_dd(tables_A: np.ndarray, tables_B: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """30-line 3-point connected cumulant k_ijk = E[(D_i - mu_i)(D_j - mu_j)(D_k - mu_k)]
    with analytical delta-method Wald Z (pooled across strata).
    Systematically biased on pairwise XOR-DEM triangles!
    """
    A = np.asarray(tables_A, dtype=np.float64)
    B = np.asarray(tables_B, dtype=np.float64)
    if A.ndim == 2:
        A_sum = A
        B_sum = B
    else:
        A_sum = A.sum(axis=-2)
        B_sum = B.sum(axis=-2)

    def _k123_and_var(tab: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        N = np.maximum(tab.sum(axis=-1), 1.0)
        p = tab / N[..., None]
        mu_i = p[..., 4] + p[..., 5] + p[..., 6] + p[..., 7]
        mu_j = p[..., 2] + p[..., 3] + p[..., 6] + p[..., 7]
        mu_k = p[..., 1] + p[..., 3] + p[..., 5] + p[..., 7]
        bits = np.array([[b >> 2 & 1, b >> 1 & 1, b & 1] for b in range(8)], dtype=np.float64)
        di = bits[:, 0][None, :] - mu_i[..., None]
        dj = bits[:, 1][None, :] - mu_j[..., None]
        dk = bits[:, 2][None, :] - mu_k[..., None]
        prod = di * dj * dk
        k3 = np.sum(p * prod, axis=-1)
        # Influence function phi_b = (di*dj*dk - k3) - E[dj*dk](1{b_i}-mu_i) - ...
        e_jk = np.sum(p * (dj * dk), axis=-1, keepdims=True)
        e_ik = np.sum(p * (di * dk), axis=-1, keepdims=True)
        e_ij = np.sum(p * (di * dj), axis=-1, keepdims=True)
        phi = prod - k3[..., None] - e_jk * di - e_ik * dj - e_ij * dk
        var_k3 = np.sum(p * (phi * phi), axis=-1) / N
        return k3, np.maximum(var_k3, 1e-18)

    kA, vA = _k123_and_var(A_sum)
    kB, vB = _k123_and_var(B_sum)
    z = (kA - kB) / np.sqrt(vA + vB)
    return z, kA - kB


def baseline_plugin_pijk_marginal_wald_dd(
    tables_A: np.ndarray,
    tables_B: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Naive marginal-SE p_ijk Wald (miscalibrated SE oracle-fail illustration; NOT SOTA).

    Uses plug-in w_123 divided by marginal-product sqrt(p_i p_j p_k (1/N_A + 1/N_B)),
    causing ~37-40% false rejection at nominal 5% (Gate 3 Oracle-Fail #3).
    """
    A = np.asarray(tables_A, dtype=np.float64)
    B = np.asarray(tables_B, dtype=np.float64)
    if A.ndim == 3:
        A = A.sum(axis=-2)
        B = B.sum(axis=-2)

    NA = np.maximum(A.sum(axis=-1), 1.0)
    NB = np.maximum(B.sum(axis=-1), 1.0)
    # Zero-pseudocount (or tiny clip) empirical Walsh moments
    wA, _ = xor_dem_w123_plugin(A, pseudocount=0.0)
    wB, _ = xor_dem_w123_plugin(B, pseudocount=0.0)

    # Naive marginal-product variance SE_0 = sqrt(p_i*p_j*p_k*(1/N_A + 1/N_B))
    p_pool = (A + B) / (NA + NB)[..., None]
    p_i = np.maximum(p_pool[..., 4] + p_pool[..., 5] + p_pool[..., 6] + p_pool[..., 7], 1e-6)
    p_j = np.maximum(p_pool[..., 2] + p_pool[..., 3] + p_pool[..., 6] + p_pool[..., 7], 1e-6)
    p_k = np.maximum(p_pool[..., 1] + p_pool[..., 3] + p_pool[..., 5] + p_pool[..., 7], 1e-6)
    se0 = np.sqrt(p_i * p_j * p_k * (1.0 / NA + 1.0 / NB))
    z = (wA - wB) / np.maximum(se0, 1e-15)
    return z, wA - wB


# ---------------------------------------------------------------------------
# 5. Primal Binary 2x2^3 IPF & Stratified MH dd (Oracle-Fail #1)
# ---------------------------------------------------------------------------

def _ipf_no3way_single(counts: np.ndarray) -> Tuple[np.ndarray, float, float]:
    n = np.asarray(counts, dtype=np.float64)
    n0, n1, n2, n3, n4, n5, n6, n7 = n
    lo = -min(n7, n4, n2, n1)
    hi = min(n6, n5, n3, n0)
    if hi - lo <= 1e-14:
        return n.copy(), 0.0, 0.0
    a, b, d = lo, hi, 0.0
    for _ in range(40):
        p7, p4, p2, p1 = n7 + d, n4 + d, n2 + d, n1 + d
        q6, q5, q3, q0 = n6 - d, n5 - d, n3 - d, n0 - d
        f = (p7 * p4 * p2 * p1) - (q6 * q5 * q3 * q0)
        if f > 0.0:
            b = d
        elif f < 0.0:
            a = d
        else:
            break
        if b - a < 1e-13 * max(1.0, abs(a) + abs(b)):
            d = 0.5 * (a + b)
            break
        fp = (
            p4 * p2 * p1 + p7 * p2 * p1 + p7 * p4 * p1 + p7 * p4 * p2
            + q5 * q3 * q0 + q6 * q3 * q0 + q6 * q5 * q0 + q6 * q5 * q3
        )
        d_new = d - f / fp if fp > 0.0 else 0.5 * (a + b)
        if not (a < d_new < b):
            d_new = 0.5 * (a + b)
        if abs(d_new - d) < 1e-13 * max(1.0, abs(d)):
            d = d_new
            break
        d = d_new
    m = np.maximum(n + SIGN_VEC_PRIMAL * d, 0.0)
    mask = (n > 0.0) & (m > 0.0)
    g2 = float(2.0 * np.sum(n[mask] * np.log(n[mask] / m[mask])))
    return m, float(d), max(0.0, g2)


def primal_ipf_dd_batch(tables_A: np.ndarray, tables_B: np.ndarray) -> np.ndarray:
    """Fast stratified Primal 2x2^3 log-linear dd Z-score (tests Delta theta_123 = 0).

    Uses cubic IPF fitted 3-way odds-ratio + asymptotic inverse-Fisher variance
    per stratum and combines via Mantel-Haenszel Z across strata.
    Demonstrates Oracle-Fail #1: explodes under pairwise XOR-DEM miscalibration!
    """
    A = np.asarray(tables_A, dtype=np.float64)
    B = np.asarray(tables_B, dtype=np.float64)
    if A.ndim == 2:
        A = A[:, None, :]
        B = B[:, None, :]
    T, S, _ = A.shape
    z_out = np.zeros(T, dtype=np.float64)

    for t in range(T):
        num = 0.0
        var = 0.0
        for s in range(S):
            nA = A[t, s]
            nB = B[t, s]
            if nA.sum() <= 0 or nB.sum() <= 0:
                continue
            # Use +0.5 Haldane only if any cell is 0 so log-odds is finite and asymptotic var works
            cA = nA + (0.5 if np.any(nA == 0) else 0.0)
            cB = nB + (0.5 if np.any(nB == 0) else 0.0)
            thA = float(np.sum(SIGN_VEC_PRIMAL * np.log(cA)))
            thB = float(np.sum(SIGN_VEC_PRIMAL * np.log(cB)))
            vA = float(np.sum(1.0 / cA))
            vB = float(np.sum(1.0 / cB))
            w = 1.0 / (vA + vB)
            num += w * (thA - thB)
            var += w
        if var > 0.0:
            z_out[t] = num / math.sqrt(var)
    return z_out


# ---------------------------------------------------------------------------
# 6. Primal Ternary A=3 ({0, 1, leaked}) 2x3^3 4-Marginal e-flat IPF + CMH
# ---------------------------------------------------------------------------

def _build_ternary_2x3x3x3_constraint_system() -> Tuple[np.ndarray, np.ndarray]:
    """Build 54-cell constraint matrix for [ijk][Yij][Yik][Yjk] and orthonormal
    8-dim kernel basis V_8 for the 3-way differential interaction space.
    Cell index: idx = 27*y + 9*i + 3*j + k for y in {0,1}, i,j,k in {0,1,2}.
    """
    rows = []
    # [ijk] (27)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                r = np.zeros(54, dtype=np.float64)
                for y in range(2):
                    r[27 * y + 9 * i + 3 * j + k] = 1.0
                rows.append(r)
    # [Yij] (18)
    for y in range(2):
        for i in range(3):
            for j in range(3):
                r = np.zeros(54, dtype=np.float64)
                for k in range(3):
                    r[27 * y + 9 * i + 3 * j + k] = 1.0
                rows.append(r)
    # [Yik] (18)
    for y in range(2):
        for i in range(3):
            for k in range(3):
                r = np.zeros(54, dtype=np.float64)
                for j in range(3):
                    r[27 * y + 9 * i + 3 * j + k] = 1.0
                rows.append(r)
    # [Yjk] (18)
    for y in range(2):
        for j in range(3):
            for k in range(3):
                r = np.zeros(54, dtype=np.float64)
                for i in range(3):
                    r[27 * y + 9 * i + 3 * j + k] = 1.0
                rows.append(r)

    A_full = np.array(rows, dtype=np.float64)
    U, S_vals, Vt = np.linalg.svd(A_full, full_matrices=True)
    rank = int(np.sum(S_vals > 1e-10))  # exact rank = 46 -> 54 - 46 = 8
    C_basis = Vt[:rank, :]        # (46, 54) orthonormal rowspace basis
    V8 = Vt[rank:, :].T           # (54, 8) orthonormal nullspace basis
    return C_basis, V8


_C46_TERNARY, _V8_TERNARY = _build_ternary_2x3x3x3_constraint_system()


def fit_ternary_dd_ipf_single(tab_A: np.ndarray, tab_B: np.ndarray, max_iter: int = 300) -> np.ndarray:
    """Exact 4-marginal e-flat IPF [ijk][Yij][Yik][Yjk] on a (2, 3, 3, 3) table.

    tab_A, tab_B: shape (3, 3, 3). Returns fitted (2, 3, 3, 3) array Q2.
    """
    N = np.stack([np.asarray(tab_A, dtype=np.float64), np.asarray(tab_B, dtype=np.float64)], axis=0)
    tot = float(N.sum())
    if tot <= 0.0:
        return np.zeros((2, 3, 3, 3), dtype=np.float64)

    m_ijk = N.sum(axis=0, keepdims=True)
    m_yij = N.sum(axis=3, keepdims=True)
    m_yik = N.sum(axis=2, keepdims=True)
    m_yjk = N.sum(axis=1, keepdims=True)

    # Support initialization (zero out cells barred by any zero margin)
    supp = (m_ijk > 0.0) & (m_yij > 0.0) & (m_yik > 0.0) & (m_yjk > 0.0)
    Q = np.where(supp, 1.0, 0.0)
    q_sum = float(Q.sum())
    if q_sum <= 0.0:
        return N.copy()
    Q *= tot / q_sum

    for it in range(max_iter):
        for marg, ax in ((m_ijk, 0), (m_yij, 3), (m_yik, 2), (m_yjk, 1)):
            cur = Q.sum(axis=ax, keepdims=True)
            Q = np.where(cur > 0.0, Q * (marg / np.where(cur > 0.0, cur, 1.0)), 0.0)
        if it % 10 == 9:
            err = max(
                float(np.max(np.abs(Q.sum(axis=0, keepdims=True) - m_ijk))),
                float(np.max(np.abs(Q.sum(axis=3, keepdims=True) - m_yij))),
                float(np.max(np.abs(Q.sum(axis=2, keepdims=True) - m_yik))),
                float(np.max(np.abs(Q.sum(axis=1, keepdims=True) - m_yjk))),
            )
            if err < 1e-11 * max(1.0, tot):
                break
    return Q


def primal_ternary_dd_cmh(
    tabs_A: np.ndarray,
    tabs_B: np.ndarray,
    contrast_vec_3x3x3: Optional[np.ndarray] = None,
) -> Dict[str, float]:
    """Stratified Generalized CMH test on (S, 3, 3, 3) ternary tables for A vs B.

    Returns:
      - chi2_8: exact 8-df stratified CMH test for common Delta theta_{ijk} != 0
      - p_8: chi2(df=8) p-value
      - z_leak_1df: exact 1-df CMH Z-score for leakage-cascade contrast
        (default: excess in (i=2 leaked, j=1, k=1) in A relative to B).
    """
    A = np.asarray(tabs_A, dtype=np.float64)
    B = np.asarray(tabs_B, dtype=np.float64)
    if A.ndim == 3:
        A = A[None, :, :, :]
        B = B[None, :, :, :]

    if contrast_vec_3x3x3 is None:
        # Contrast testing A > B on cell (i=2 leaked, j=1, k=1)
        v3 = np.zeros((3, 3, 3), dtype=np.float64)
        v3[2, 1, 1] = 1.0
    else:
        v3 = np.asarray(contrast_vec_3x3x3, dtype=np.float64)

    # Full 54-cell contrast: +v3 on Y=A (y=0), -v3 on Y=B (y=1) -> scalar multiple of 0.5*v3
    v54 = np.concatenate([v3.ravel(), -v3.ravel()])
    c8 = _V8_TERNARY.T @ v54  # Projection into 8-df interaction space

    U_tot = np.zeros(8, dtype=np.float64)
    V_tot = np.zeros((8, 8), dtype=np.float64)

    for s in range(A.shape[0]):
        if A[s].sum() <= 0 or B[s].sum() <= 0:
            continue
        Q2 = fit_ternary_dd_ipf_single(A[s], B[s])
        N_vec = np.concatenate([A[s].ravel(), B[s].ravel()])
        Q_vec = Q2.ravel()
        r_vec = N_vec - Q_vec
        z_s = _V8_TERNARY.T @ r_vec
        U_tot += z_s

        # Exact conditional covariance V_8^T [W - W C^T (C W C^T)^+ C W] V_8
        W = Q_vec
        WCt = W[:, None] * _C46_TERNARY.T  # (54, 46)
        CWCt = _C46_TERNARY @ WCt          # (46, 46)
        WV = W[:, None] * _V8_TERNARY      # (54, 8)
        CWV = _C46_TERNARY @ WV            # (46, 8)
        sol = np.linalg.lstsq(CWCt, CWV, rcond=1e-12)[0]
        cov_s = _V8_TERNARY.T @ WV - CWV.T @ sol
        V_tot += 0.5 * (cov_s + cov_s.T)

    # Pseudoinverse in case any state is completely unpopulated
    evals, evecs = np.linalg.eigh(V_tot)
    keep = evals > 1e-10 * max(1.0, float(evals.max()))
    if not np.any(keep):
        return {"chi2_8": 0.0, "df": 0, "p_8": 1.0, "z_1df": 0.0}
    V_pinv = (evecs[:, keep] / evals[keep]) @ evecs[:, keep].T
    chi2_8 = float(max(0.0, U_tot @ V_pinv @ U_tot))
    df_eff = int(np.sum(keep))
    from scipy.stats import chi2 as sp_chi2
    p_8 = float(sp_chi2.sf(chi2_8, df=df_eff))

    var_1df = float(c8 @ V_tot @ c8)
    z_1df = float((c8 @ U_tot) / math.sqrt(var_1df)) if var_1df > 1e-12 else 0.0
    return {"chi2_8": chi2_8, "df": df_eff, "p_8": p_8, "z_1df": z_1df}


# ---------------------------------------------------------------------------
# 7. 4-Detector Witness M_mix2 Barrier (M_local3 vs M_burst2_quad)
# ---------------------------------------------------------------------------

def _xor4_probs(w: np.ndarray, M_mat: np.ndarray) -> np.ndarray:
    eta = -2.0 * (M_mat @ w)
    c = np.exp(np.clip(eta, -40.0, 40.0))
    return 0.0625 * (H16 @ c)


def _fit_xor4_normalized(
    n_vec: np.ndarray,
    M_mat: np.ndarray,
    w_init: np.ndarray,
    fixed_tail: Optional[Tuple[np.ndarray, float]] = None,
) -> Tuple[float, np.ndarray]:
    """Fit 4-detector XOR-DEM MLE using N-normalized NLL + exact analytical gradient."""
    N = float(n_vec.sum())
    if N <= 0.0:
        return 0.0, w_init.copy()
    f = n_vec / N
    eta_off = 0.0 if fixed_tail is None else (-2.0 * fixed_tail[1] * fixed_tail[0])

    def nll_and_grad(w: np.ndarray) -> Tuple[float, np.ndarray]:
        eta = eta_off - 2.0 * (M_mat @ w)
        c = np.exp(np.clip(eta, -40.0, 40.0))
        p = 0.0625 * (H16 @ c)
        if np.any(p <= 1e-15):
            viol = np.maximum(1e-15 - p, 0.0)
            pen = 1e6 * float(np.sum(viol * viol)) + 1e3 * float(np.sum(viol))
            dpen_dp = -(2e6 * viol + 1e3 * (p <= 1e-15).astype(np.float64))
            grad_pen = -0.125 * (M_mat.T @ ((H16 @ dpen_dp) * c))
            return 10.0 + pen, grad_pen
        pos = f > 0.0
        nll = -float(np.sum(f[pos] * np.log(p[pos])))
        r = np.zeros_like(f)
        r[pos] = f[pos] / p[pos]
        grad = 0.125 * (M_mat.T @ ((H16 @ r) * c))
        return nll, grad

    best_x = w_init.copy()
    best_nll, _ = nll_and_grad(best_x)
    for meth in ("BFGS", "L-BFGS-B"):
        res = minimize(
            nll_and_grad,
            best_x,
            jac=True,
            method=meth,
            options={"gtol": 1e-9, "maxiter": 300} if meth == "BFGS" else {"gtol": 1e-9, "ftol": 1e-14, "maxiter": 300},
        )
        if float(res.fun) < best_nll:
            best_nll = float(res.fun)
            best_x = res.x.copy()
        if res.success:
            break
    return -N * best_nll, best_x


def _fit_burst2_normalized(
    n_vec: np.ndarray,
    starts: Sequence[np.ndarray],
    ll_floor: float,
    fixed_tail: Optional[Tuple[np.ndarray, float]] = None,
) -> float:
    """Fit 12-param 2-state burst mixture MLE using N-normalized NLL + analytical gradient."""
    N = float(n_vec.sum())
    if N <= 0.0:
        return ll_floor
    f = n_vec / N
    eta_off = 0.0 if fixed_tail is None else (-2.0 * fixed_tail[1] * fixed_tail[0])
    m_burst = M_XOR_4_PAIR[:, :4].sum(axis=1)

    def nll_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        w0 = theta[:10]
        raw_lpi = float(theta[10])
        lpi = float(np.clip(raw_lpi, -15.0, 15.0))
        pi = 1.0 / (1.0 + math.exp(-lpi))
        raw_ldb = float(theta[11])
        ldb = float(np.clip(raw_ldb, -12.0, 3.0))
        db = math.exp(ldb)

        eta_q = eta_off - 2.0 * (M_XOR_4_PAIR @ w0)
        eta_b = eta_q - 2.0 * db * m_burst
        c_q = np.exp(np.clip(eta_q, -40.0, 40.0))
        c_b = np.exp(np.clip(eta_b, -40.0, 40.0))
        p_q = 0.0625 * (H16 @ c_q)
        p_b = 0.0625 * (H16 @ c_b)

        if np.any(p_q <= 1e-15) or np.any(p_b <= 1e-15):
            vq = np.maximum(1e-15 - p_q, 0.0)
            vb = np.maximum(1e-15 - p_b, 0.0)
            pen = 1e6 * float(np.sum(vq * vq) + np.sum(vb * vb)) + 1e3 * float(np.sum(vq) + np.sum(vb))
            dq = -(2e6 * vq + 1e3 * (p_q <= 1e-15).astype(np.float64))
            db_p = -(2e6 * vb + 1e3 * (p_b <= 1e-15).astype(np.float64))
            Hq = (H16 @ dq) * c_q
            Hb = (H16 @ db_p) * c_b
            g_w0 = -0.125 * (M_XOR_4_PAIR.T @ (Hq + Hb))
            g_ldb = -0.125 * db * float(np.sum(Hb * m_burst)) if (-12.0 < raw_ldb < 3.0) else 0.0
            return 10.0 + pen, np.concatenate([g_w0, [0.0, g_ldb]])

        pm = (1.0 - pi) * p_q + pi * p_b
        pos = f > 0.0
        nll = -float(np.sum(f[pos] * np.log(pm[pos])))
        r = np.zeros_like(f)
        r[pos] = f[pos] / pm[pos]
        Hr = H16 @ r
        g_w0 = 0.125 * (M_XOR_4_PAIR.T @ (Hr * ((1.0 - pi) * c_q + pi * c_b)))
        g_lpi = -pi * (1.0 - pi) * float(np.sum(r * (p_b - p_q))) if (-15.0 < raw_lpi < 15.0) else 0.0
        g_ldb = 0.125 * pi * db * float(np.sum(Hr * c_b * m_burst)) if (-12.0 < raw_ldb < 3.0) else 0.0
        return nll, np.concatenate([g_w0, [g_lpi, g_ldb]])

    best_ll = ll_floor
    for th0 in starts:
        res = minimize(
            nll_and_grad,
            th0,
            jac=True,
            method="BFGS",
            options={"gtol": 1e-8, "maxiter": 300},
        )
        ll_cand = -N * float(res.fun)
        if ll_cand > best_ll:
            best_ll = ll_cand
    return best_ll


def quad_mix2_barrier(
    counts_16: np.ndarray,
    n_restarts: int = 4,
    seed: int = 0,
) -> Dict[str, float]:
    """4-detector witness barrier separating a true local 3-body hyperedge on {i,j,k}
    from a 2-state local-patch burst mixture across {i,j,k,l}.

    counts_16: (16,) counts indexed by 8*i + 4*j + 2*k + l.
    Fits:
      1. M_local3 (11 params): 4 one-body + 6 pairwise + w_ijk
      2. M_burst2_quad (12 params, zero 3-body):
         (1 - pi) * P_XOR2(w0) + pi * P_XOR2(w0 + w_burst_uniform)
    Also computes w_{123 | D_l = 0} G^2_XOR2 invariance check.
    """
    n = np.asarray(counts_16, dtype=np.float64).ravel()
    if n.size != 16:
        raise ValueError(f"Expected 16 cells, got {n.size}")
    N = float(n.sum())
    if N <= 0.0:
        return {"dll_local3_vs_burst2": 0.0, "g2_local3": 0.0, "g2_given_l0": 0.0, "w123_given_l0": 0.0}

    p0 = (n + 0.5) / (N + 8.0)
    c0 = np.maximum(H16 @ p0, 1e-6)
    w_init_11 = np.clip(0.0625 * (H16[:, S_MASKS_4_LOCAL3].T @ np.log(c0)), -1.5, 4.0)

    ll_pair4, w_pair4 = _fit_xor4_normalized(n, M_XOR_4_PAIR, w_init_11[:10])
    ll_local3, w_local3 = _fit_xor4_normalized(n, M_XOR_4_LOCAL3, np.append(w_pair4, w_init_11[10]))
    if ll_local3 < ll_pair4:
        ll_local3 = ll_pair4
        w_local3 = np.append(w_pair4, 0.0)

    rng = np.random.default_rng(seed)
    starts = [
        np.concatenate([w_pair4, [-5.0, -1.0]]),
        np.concatenate([w_pair4 * 0.7, [-3.0, -0.5]]),
        np.concatenate([w_pair4 * 0.5, [-2.0, 0.0]]),
        np.concatenate([w_pair4 * 0.8 + rng.normal(0.0, 0.01, 10), [-4.0, -0.8]]),
    ][:n_restarts]
    best_ll_burst = _fit_burst2_normalized(n, starts, ll_pair4)

    # 3. External-witness invariance check: G^2_XOR2 on {i,j,k} restricted to D_l == 0
    tab_l0 = n[0::2]  # indices where l=0: 0,2,4,6,8,10,12,14 -> 4*i+2*j+k
    g2_l0, _, w123_l0 = xor2_g2_1sample_batch(tab_l0[None, :])

    return {
        "dll_local3_vs_burst2": float(ll_local3 - best_ll_burst),
        "g2_local3": float(max(0.0, 2.0 * (ll_local3 - ll_pair4))),
        "w123_local3": float(w_local3[10]),
        "ll_local3": float(ll_local3),
        "ll_burst2": float(best_ll_burst),
        "g2_given_l0": float(g2_l0[0]),
        "w123_given_l0": float(w123_l0[0]),
    }


def quad_mix2_barrier_dd(
    counts_16_A: np.ndarray,
    counts_16_B: np.ndarray,
    n_restarts: int = 3,
    seed: int = 0,
) -> Dict[str, float]:
    """2-sample Hardware vs Stim 4-detector witness barrier.

    Uses Stim baseline B (counts_16_B) to anchor the shared circuit 3-body projection
    w123_B (e.g. from matched 4-body Y4 plaquettes), then on Hardware A (counts_16_A)
    compares:
      1. M_local3_dd (11 params): w0_A (10) + free w123_A (local 3-body excess)
      2. M_burst2_dd (12 params, Delta w123 = 0):
         (1 - pi) * P_XOR(w0_A, w123_B) + pi * P_XOR(w0_A + [db,db,db,db,0..0], w123_B)
    """
    nA = np.asarray(counts_16_A, dtype=np.float64).ravel()
    nB = np.asarray(counts_16_B, dtype=np.float64).ravel()
    if nA.size != 16 or nB.size != 16:
        raise ValueError("Expected 16-cell tables for counts_16_A and counts_16_B")
    NA = float(nA.sum())
    NB = float(nB.sum())
    if NA <= 0.0 or NB <= 0.0:
        return {"dll_local3_vs_burst2": 0.0, "w123_B": 0.0, "w123_A": 0.0, "g2_given_l0": 0.0}

    # 1. Fit Stim baseline B to extract known circuit projection w123_B
    p0B = (nB + 0.5) / (NB + 8.0)
    c0B = np.maximum(H16 @ p0B, 1e-6)
    w_init_B = np.clip(0.0625 * (H16[:, S_MASKS_4_LOCAL3].T @ np.log(c0B)), -1.5, 4.0)
    _, w_B = _fit_xor4_normalized(nB, M_XOR_4_LOCAL3, w_init_B)
    w123_B = float(w_B[10])

    # 2. On Hardware A, fit M_null_dd (w123 = w123_B fixed) and M_local3_dd (free w123_A)
    p0A = (nA + 0.5) / (NA + 8.0)
    c0A = np.maximum(H16 @ p0A, 1e-6)
    w_init_A = np.clip(0.0625 * (H16[:, S_MASKS_4_LOCAL3].T @ np.log(c0A)), -1.5, 4.0)

    tail = (M_XOR_4_LOCAL3[:, 10], w123_B)
    ll_null_dd, w_null_A = _fit_xor4_normalized(nA, M_XOR_4_PAIR, w_init_A[:10], fixed_tail=tail)
    ll_local3_dd, w_local3_A = _fit_xor4_normalized(nA, M_XOR_4_LOCAL3, np.append(w_null_A, w123_B))
    if ll_local3_dd < ll_null_dd:
        ll_local3_dd = ll_null_dd
        w_local3_A = np.append(w_null_A, w123_B)

    # 3. Fit M_burst2_dd (12 params: w0 (10) + logit(pi) + log(db), both components at w123_B)
    rng = np.random.default_rng(seed)
    starts = [
        np.concatenate([w_null_A, [-5.5, -0.5]]),
        np.concatenate([w_null_A * 0.8, [-4.0, -0.8]]),
        np.concatenate([w_null_A * 0.7 + rng.normal(0.0, 0.005, 10), [-3.0, -0.3]]),
    ][:n_restarts]
    best_ll_burst = _fit_burst2_normalized(nA, starts, ll_null_dd, fixed_tail=tail)

    # 4. 2-sample dd-XOR2 invariance on {i,j,k} restricted to D_l == 0
    tabA_l0 = nA[0::2]
    tabB_l0 = nB[0::2]
    res_l0 = dd_xor2_stratified_batch(tabA_l0, tabB_l0)

    return {
        "dll_local3_vs_burst2": float(ll_local3_dd - best_ll_burst),
        "g2_local3_dd": float(max(0.0, 2.0 * (ll_local3_dd - ll_null_dd))),
        "w123_B": w123_B,
        "w123_A": float(w_local3_A[10]),
        "ll_local3_dd": float(ll_local3_dd),
        "ll_burst2_dd": float(best_ll_burst),
        "g2_given_l0": float(res_l0["g2"]),
    }


# ---------------------------------------------------------------------------
# 6. Exact Order-4 (16-state) Dual-WEFT Walsh-Hadamard XOR-3 Engine
# ---------------------------------------------------------------------------

S_MASKS_4_FULL = np.array([8, 4, 2, 1, 12, 10, 9, 6, 5, 3, 14, 13, 11, 7, 15], dtype=np.int64)
M_XOR_4_FULL = (_popcount_arr(_IDX16[:, None] & S_MASKS_4_FULL[None, :]) & 1).astype(np.float64)
WH_ALT_SIGNS_4 = np.where((_popcount_arr(_IDX16) & 1) == 0, 1.0, -1.0)


def xor4_dem_probs(w15: np.ndarray) -> np.ndarray:
    """Exact probability table (..., 16) from 15-parameter Order-4 XOR-DEM weights."""
    w = np.asarray(w15, dtype=np.float64)
    eta = -2.0 * np.einsum("...m,am->...a", w, M_XOR_4_FULL)
    c = np.exp(np.clip(eta, -40.0, 40.0))
    return 0.0625 * np.einsum("...a,ba->...b", c, H16)


def xor4_dem_w_from_probs(p16: np.ndarray, eps: float = 1e-15) -> np.ndarray:
    """Exact inverse Walsh-Hadamard Mobius map from (..., 16) probabilities to w_{1..15}."""
    p = np.asarray(p16, dtype=np.float64)
    c = np.einsum("...b,ab->...a", p, H16)
    log_c = np.log(np.maximum(c, eps))
    return 0.0625 * np.einsum("...a,am->...m", log_c, H16[:, S_MASKS_4_FULL])


def xor_dem_w1234_plugin(
    counts_16: np.ndarray, pseudocount: float = 0.5
) -> Tuple[np.ndarray, np.ndarray]:
    """Closed-form plug-in w_1234 and exact delta-method Wald SE on (..., 16) tables."""
    t = np.asarray(counts_16, dtype=np.float64) + pseudocount
    N = np.maximum(t.sum(axis=-1), 1.0)
    p = t / N[..., None]
    c = np.einsum("...b,ab->...a", p, H16)
    c_safe = np.maximum(c, 1e-12)
    log_c = np.log(c_safe)
    w1234 = 0.0625 * np.einsum("...a,a->...", log_c, WH_ALT_SIGNS_4)
    inv_c_signed = WH_ALT_SIGNS_4 / c_safe
    grad_p = 0.0625 * np.einsum("...a,ba->...b", inv_c_signed, H16)
    eg1 = np.sum(p * grad_p, axis=-1)
    eg2 = np.sum(p * (grad_p * grad_p), axis=-1)
    var_w = np.maximum(eg2 - eg1 * eg1, 0.0) / N
    return w1234, np.sqrt(var_w)


def _eval_xor4_probs_grad_fisher(
    n: np.ndarray, w: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate p, log-likelihood, score grad_w (K,15), and expected Fisher I_w (K,15,15)."""
    K = n.shape[0]
    eta = -2.0 * (w @ M_XOR_4_FULL.T)
    c = np.exp(np.clip(eta, -40.0, 40.0))
    p = 0.0625 * (c @ H16.T)
    p_safe = np.maximum(p, 1e-300)
    ll = np.sum(np.where(n > 0.0, n * np.log(p_safe), 0.0), axis=-1)

    r = np.where(n > 0.0, n / p_safe, 0.0)
    grad_w = -0.125 * (((r @ H16) * c) @ M_XOR_4_FULL)

    cM = (-0.125 * c[:, :, None] * M_XOR_4_FULL[None, :, :]).transpose(1, 0, 2).reshape(16, -1)
    dp = (H16 @ cM).reshape(16, K, 15).transpose(1, 0, 2)

    N_tot = np.sum(n, axis=-1, keepdims=True)
    p_fisher = np.maximum(p, 1e-12)
    wt = np.sqrt(N_tot / p_fisher)[:, :, None] * dp
    I_w = np.matmul(wt.transpose(0, 2, 1), wt)
    return p, ll, grad_w, I_w


def _init_feasible_w4(n: np.ndarray) -> np.ndarray:
    """Initialize strictly interior 15-param Order-4 weights from Jeffreys counts."""
    N = np.maximum(n.sum(axis=-1, keepdims=True), 1.0)
    p0 = (n + 0.5) / (N + 8.0)
    w = xor4_dem_w_from_probs(p0, eps=1e-6)
    w = np.clip(w, -1.5, 4.5)
    p = xor4_dem_probs(w)
    bad = np.min(p, axis=-1) <= 1e-7
    if np.any(bad):
        w[bad, :4] = np.maximum(w[bad, :4], 5e-3)
        w[bad, 4:14] = np.maximum(w[bad, 4:14], 0.0)
        w[bad, 14] = 0.0
    return w


def fit_xor3_profile_mle_batch(
    counts_16: np.ndarray,
    w1234_fixed: float | np.ndarray = 0.0,
    boundary_eps: float = 1e-4,
    max_iter: int = 40,
    tol: float = 1e-10,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Batched 14-parameter Order-4 XOR-3 profile MLE with fixed w_{1234}."""
    orig_shape = np.asarray(counts_16).shape[:-1]
    n = np.asarray(counts_16, dtype=np.float64).reshape(-1, 16)
    if boundary_eps > 0.0:
        n = n + boundary_eps
    K = n.shape[0]
    w_fix = np.broadcast_to(np.asarray(w1234_fixed, dtype=np.float64), orig_shape).reshape(K)

    w = _init_feasible_w4(n)
    w[:, 14] = w_fix
    bad = np.min(xor4_dem_probs(w), axis=-1) <= 1e-7
    if np.any(bad):
        # Independent-marginal XOR-DEM fallback (matches empirical margins, avoids p=0.475 stall)
        nb = n[bad]
        Nb = np.maximum(nb.sum(axis=-1, keepdims=True), 1.0)
        pm = np.stack([
            nb[:, 8:].sum(axis=-1),
            nb[:, [4, 5, 6, 7, 12, 13, 14, 15]].sum(axis=-1),
            nb[:, [2, 3, 6, 7, 10, 11, 14, 15]].sum(axis=-1),
            nb[:, [1, 3, 5, 7, 9, 11, 13, 15]].sum(axis=-1),
        ], axis=-1) / Nb
        pm = np.clip(pm, 1e-3, 0.49)
        w[bad, :4] = -0.5 * np.log(1.0 - 2.0 * pm)
        w[bad, 4:14] = 0.0
        still = np.min(xor4_dem_probs(w[bad]), axis=-1) <= 1e-7
        if np.any(still):
            idx_s = np.where(bad)[0][still]
            w[idx_s, :4] = np.maximum(w[idx_s, :4], np.abs(w_fix[idx_s])[:, None] + 1.2)
            w[idx_s, 4:14] = 0.0

    N_tot = n.sum(axis=-1)
    active = N_tot > 0.0
    eye14 = np.eye(14, dtype=np.float64)[None, :, :]

    for _ in range(max_iter):
        if not np.any(active):
            break
        idx = np.where(active)[0]
        na = n[idx]
        wa = w[idx]
        _, ll, grad_w, I_w = _eval_xor4_probs_grad_fisher(na, wa)
        g_u = grad_w[:, :14]
        tr_u = np.maximum(np.trace(I_w[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
        J = I_w[:, :14, :14] + (1e-9 * tr_u)[:, None, None] * eye14

        g_norm = np.max(np.abs(g_u), axis=-1)
        step_u = np.linalg.solve(J, g_u[:, :, None])[..., 0]
        snorm = np.max(np.abs(step_u), axis=-1)
        conv = (g_norm < tol * np.maximum(N_tot[idx], 1.0)) | (snorm < 1e-8)
        if np.all(conv):
            break
        active[idx[conv]] = False
        keep = ~conv
        idx_k = idx[keep]
        na_k = na[keep]
        wa_k = wa[keep]
        ll_k = ll[keep]
        step_u = step_u[keep]

        scale = np.minimum(1.0, 0.5 / np.maximum(snorm[keep], 1e-12))
        step_u *= scale[:, None]

        alpha = np.ones(idx_k.size, dtype=np.float64)
        accepted = np.zeros(idx_k.size, dtype=bool)
        u_new = wa_k[:, :14].copy()
        for _ls in range(30):
            rem = ~accepted
            if not np.any(rem):
                break
            w_cand = wa_k[rem].copy()
            w_cand[:, :14] += alpha[rem, None] * step_u[rem]
            p_cand = xor4_dem_probs(w_cand)
            feas = np.min(p_cand, axis=-1) > 1e-12
            p_safe = np.maximum(p_cand, 1e-300)
            ll_cand = np.sum(np.where(na_k[rem] > 0.0, na_k[rem] * np.log(p_safe), 0.0), axis=-1)
            ok = feas & (ll_cand >= ll_k[rem] - 1e-11 * np.maximum(1.0, np.abs(ll_k[rem])))
            rem_idx = np.where(rem)[0]
            ok_idx = rem_idx[ok]
            u_new[ok_idx] = w_cand[ok, :14]
            accepted[ok_idx] = True
            alpha[rem_idx[~ok]] *= 0.5

        w[idx_k[accepted], :14] = u_new[accepted]
        active[idx_k[~accepted]] = False

    p_final, ll_final, _, _ = _eval_xor4_probs_grad_fisher(n, w)
    return (
        p_final.reshape(*orig_shape, 16),
        ll_final.reshape(orig_shape),
        w[:, :14].reshape(*orig_shape, 14),
    )


def xor3_g2_1sample_batch(
    counts_16: np.ndarray, boundary_eps: float = 1e-4, max_iter: int = 40
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact 1-sample Order-4 Dual-WEFT G^2_XOR3 and signed Z against w_1234 = 0."""
    n_raw = np.asarray(counts_16, dtype=np.float64)
    n = n_raw + boundary_eps if boundary_eps > 0.0 else n_raw
    N = np.maximum(n.sum(axis=-1, keepdims=True), 1.0)
    p_sat = n / N
    ll_sat = np.sum(np.where(n > 0.0, n * np.log(np.maximum(p_sat, 1e-300)), 0.0), axis=-1)
    _, ll_null, _ = fit_xor3_profile_mle_batch(
        n_raw, w1234_fixed=0.0, boundary_eps=boundary_eps, max_iter=max_iter
    )
    g2 = np.maximum(0.0, 2.0 * (ll_sat - ll_null))
    w1234_hat, _ = xor_dem_w1234_plugin(n_raw, pseudocount=0.5)
    z = np.sign(w1234_hat) * np.sqrt(g2)
    return g2, z, w1234_hat


def _schur_solve_ab4_h0(
    nA: np.ndarray,
    nB: np.ndarray,
    wA: np.ndarray,
    wB: np.ndarray,
    max_iter: int = 40,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    """Solve Order-4 H0: common gamma_s = w_1234 across A and B using Schur complement."""
    M_act = nA.shape[0]
    if M_act == 0:
        z0 = np.zeros(0, dtype=np.float64)
        return wA, wB, z0, (z0, z0, z0, z0)

    eye14 = np.eye(14, dtype=np.float64)[None, :, :]
    active = np.ones(M_act, dtype=bool)
    for _ in range(max_iter):
        idx = np.where(active)[0]
        if idx.size == 0:
            break
        nA_a, nB_a = nA[idx], nB[idx]
        wA_a, wB_a = wA[idx], wB[idx]
        _, llA, gA, IA = _eval_xor4_probs_grad_fisher(nA_a, wA_a)
        _, llB, gB, IB = _eval_xor4_probs_grad_fisher(nB_a, wB_a)
        ll_tot = llA + llB

        trA = np.maximum(np.trace(IA[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
        trB = np.maximum(np.trace(IB[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
        solA = np.linalg.solve(
            IA[:, :14, :14] + (1e-9 * trA)[:, None, None] * eye14,
            np.stack([IA[:, :14, 14], gA[:, :14]], axis=-1),
        )
        solB = np.linalg.solve(
            IB[:, :14, :14] + (1e-9 * trB)[:, None, None] * eye14,
            np.stack([IB[:, :14, 14], gB[:, :14]], axis=-1),
        )
        vA, rA = solA[:, :, 0], solA[:, :, 1]
        vB, rB = solB[:, :, 0], solB[:, :, 1]
        IprofA = np.maximum(IA[:, 14, 14] - np.sum(IA[:, :14, 14] * vA, axis=-1), 1e-12)
        IprofB = np.maximum(IB[:, 14, 14] - np.sum(IB[:, :14, 14] * vB, axis=-1), 1e-12)
        gtilA = gA[:, 14] - np.sum(IA[:, :14, 14] * rA, axis=-1)
        gtilB = gB[:, 14] - np.sum(IB[:, :14, 14] * rB, axis=-1)

        d_gamma = (gtilA + gtilB) / (IprofA + IprofB)
        d_uA = rA - vA * d_gamma[:, None]
        d_uB = rB - vB * d_gamma[:, None]

        max_g = np.maximum(
            np.max(np.abs(gA[:, :14]), axis=-1),
            np.maximum(np.max(np.abs(gB[:, :14]), axis=-1), np.abs(gA[:, 14] + gB[:, 14])),
        )
        dwA = np.concatenate([d_uA, d_gamma[:, None]], axis=-1)
        dwB = np.concatenate([d_uB, d_gamma[:, None]], axis=-1)
        sn = np.maximum(np.max(np.abs(dwA), axis=-1), np.max(np.abs(dwB), axis=-1))
        N_scale = np.maximum(nA_a.sum(axis=-1) + nB_a.sum(axis=-1), 1.0)
        conv = (max_g < 1e-10 * N_scale) | (sn < 1e-8)
        if np.all(conv):
            break
        active[idx[conv]] = False
        keep = ~conv
        idx_k = idx[keep]
        nA_k, nB_k = nA_a[keep], nB_a[keep]
        wA_k, wB_k = wA_a[keep], wB_a[keep]
        ll_k = ll_tot[keep]
        dwA, dwB = dwA[keep], dwB[keep]
        sc = np.minimum(1.0, 0.5 / np.maximum(sn[keep], 1e-12))
        dwA *= sc[:, None]
        dwB *= sc[:, None]

        alpha = np.ones(idx_k.size, dtype=np.float64)
        acc = np.zeros(idx_k.size, dtype=bool)
        wA_new, wB_new = wA_k.copy(), wB_k.copy()
        for _ls in range(20):
            rem = ~acc
            if not np.any(rem):
                break
            cA = wA_k[rem] + alpha[rem, None] * dwA[rem]
            cB = wB_k[rem] + alpha[rem, None] * dwB[rem]
            pA = xor4_dem_probs(cA)
            pB = xor4_dem_probs(cB)
            feas = (np.min(pA, axis=-1) > 1e-12) & (np.min(pB, axis=-1) > 1e-12)
            llA_c = np.sum(np.where(nA_k[rem] > 0.0, nA_k[rem] * np.log(np.maximum(pA, 1e-300)), 0.0), axis=-1)
            llB_c = np.sum(np.where(nB_k[rem] > 0.0, nB_k[rem] * np.log(np.maximum(pB, 1e-300)), 0.0), axis=-1)
            ok = feas & ((llA_c + llB_c) >= ll_k[rem] - 1e-11 * np.maximum(1.0, np.abs(ll_k[rem])))
            rem_idx = np.where(rem)[0]
            ok_idx = rem_idx[ok]
            wA_new[ok_idx] = cA[ok]
            wB_new[ok_idx] = cB[ok]
            acc[ok_idx] = True
            alpha[rem_idx[~ok]] *= 0.5

        wA[idx_k[acc]] = wA_new[acc]
        wB[idx_k[acc]] = wB_new[acc]
        active[idx_k[~acc]] = False

    _, llA_f, gA_f, IA_f = _eval_xor4_probs_grad_fisher(nA, wA)
    _, llB_f, gB_f, IB_f = _eval_xor4_probs_grad_fisher(nB, wB)
    return wA, wB, llA_f + llB_f, (gA_f, IA_f, gB_f, IB_f)


def dd_xor3_stratified_batch(
    tables_A_16: np.ndarray,
    tables_B_16: np.ndarray,
    refine_top_k: Optional[int] = None,
    rao_pre_thresh: float = 2.0,
    max_iter_h0: int = 40,
    max_iter_h1: int = 40,
    min_stratum_n: int = 40,
    boundary_eps: float = 1e-4,
) -> Dict[str, np.ndarray]:
    """Stratified 1-df Order-4 Dual-WEFT dd-XOR3 profile-likelihood test (w_1234^{(A)} vs w_1234^{(B)})."""
    A_in = np.asarray(tables_A_16, dtype=np.float64)
    B_in = np.asarray(tables_B_16, dtype=np.float64)
    squeeze_out = False
    if A_in.ndim == 1:
        A_in = A_in[None, None, :]
        B_in = B_in[None, None, :]
        squeeze_out = True
    elif A_in.ndim == 2:
        A_in = A_in[None, :, :]
        B_in = B_in[None, :, :]

    T, _, _ = A_in.shape
    NA_sum = A_in.sum(axis=-1)
    NB_sum = B_in.sum(axis=-1)

    def _marg_ok4(X: np.ndarray) -> np.ndarray:
        ni = X[..., 8:].sum(axis=-1)
        nj = X[..., [4, 5, 6, 7, 12, 13, 14, 15]].sum(axis=-1)
        nk = X[..., [2, 3, 6, 7, 10, 11, 14, 15]].sum(axis=-1)
        nl = X[..., [1, 3, 5, 7, 9, 11, 13, 15]].sum(axis=-1)
        return (ni >= 3.0) & (nj >= 3.0) & (nk >= 3.0) & (nl >= 3.0)

    valid_mask = (
        (NA_sum >= float(min_stratum_n))
        & (NB_sum >= float(min_stratum_n))
        & _marg_ok4(A_in)
        & _marg_ok4(B_in)
    )
    t_idx, s_idx = np.where(valid_mask)
    if t_idx.size == 0:
        z0 = np.zeros(T, dtype=np.float64)
        out = {"g2": z0, "z": z0, "delta_hat": z0, "z_rao": z0}
        return {k: float(v[0]) for k, v in out.items()} if squeeze_out else out

    nA_act = A_in[t_idx, s_idx] + boundary_eps
    nB_act = B_in[t_idx, s_idx] + boundary_eps
    wA0 = _init_feasible_w4(nA_act)
    wB0 = _init_feasible_w4(nB_act)
    gamma0 = 0.5 * (wA0[:, 14] + wB0[:, 14])
    wA0[:, 14] = gamma0
    wB0[:, 14] = gamma0
    bad = (np.min(xor4_dem_probs(wA0), axis=-1) <= 1e-7) | (np.min(xor4_dem_probs(wB0), axis=-1) <= 1e-7)
    if np.any(bad):
        wA0[bad, 14] = 0.0
        wB0[bad, 14] = 0.0
        wA0[bad, :4] = np.maximum(wA0[bad, :4], 5e-3)
        wB0[bad, :4] = np.maximum(wB0[bad, :4], 5e-3)
        wA0[bad, 4:14] = np.maximum(wA0[bad, 4:14], 0.0)
        wB0[bad, 4:14] = np.maximum(wB0[bad, 4:14], 0.0)

    wA_h0, wB_h0, ll_h0_act, (gA, IA, gB, IB) = _schur_solve_ab4_h0(
        nA_act, nB_act, wA0, wB0, max_iter=max_iter_h0
    )

    eye14 = np.eye(14, dtype=np.float64)[None, :, :]
    trA0 = np.maximum(np.trace(IA[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
    trB0 = np.maximum(np.trace(IB[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
    solA = np.linalg.solve(
        IA[:, :14, :14] + (1e-9 * trA0)[:, None, None] * eye14,
        np.stack([IA[:, :14, 14], gA[:, :14]], axis=-1),
    )
    solB = np.linalg.solve(
        IB[:, :14, :14] + (1e-9 * trB0)[:, None, None] * eye14,
        np.stack([IB[:, :14, 14], gB[:, :14]], axis=-1),
    )
    vA, rA = solA[:, :, 0], solA[:, :, 1]
    vB, rB = solB[:, :, 0], solB[:, :, 1]
    IprofA = np.maximum(IA[:, 14, 14] - np.sum(IA[:, :14, 14] * vA, axis=-1), 1e-12)
    IprofB = np.maximum(IB[:, 14, 14] - np.sum(IB[:, :14, 14] * vB, axis=-1), 1e-12)
    gtilA = gA[:, 14] - np.sum(IA[:, :14, 14] * rA, axis=-1)
    gtilB = gB[:, 14] - np.sum(IB[:, :14, 14] * rB, axis=-1)

    w_sum0 = np.maximum(IprofA + IprofB, 1e-12)
    fracA0 = IprofA / w_sum0
    fracB0 = IprofB / w_sum0
    num_act = fracB0 * gtilA - fracA0 * gtilB
    info_act = np.where(IprofA <= IprofB, IprofA * fracB0, IprofB * fracA0)

    U_tot = np.bincount(t_idx, weights=num_act, minlength=T)
    I_tot = np.bincount(t_idx, weights=info_act, minlength=T)
    ll_h0_tot = np.bincount(t_idx, weights=ll_h0_act, minlength=T)
    z_rao = np.where(I_tot > 1e-12, U_tot / np.sqrt(np.maximum(I_tot, 1e-12)), 0.0)

    if refine_top_k is None:
        sel_mask = np.ones(T, dtype=bool)
    else:
        sel_mask = np.abs(z_rao) >= rao_pre_thresh
        top_k = min(int(refine_top_k), T)
        if top_k > 0:
            sel_mask[np.argpartition(np.abs(z_rao), -top_k)[-top_k:]] = True

    sel_quads = np.where(sel_mask)[0]
    g2_out = z_rao ** 2
    delta_out = np.where(I_tot > 1e-12, U_tot / np.maximum(I_tot, 1e-12), 0.0)

    if sel_quads.size > 0:
        inv_map = np.full(T, -1, dtype=np.int64)
        inv_map[sel_quads] = np.arange(sel_quads.size, dtype=np.int64)
        pair_sel = inv_map[t_idx] >= 0
        sub_t = inv_map[t_idx[pair_sel]]
        T_sel = sel_quads.size

        nA_s = nA_act[pair_sel]
        nB_s = nB_act[pair_sel]
        wA_s = wA_h0[pair_sel].copy()
        wB_s = wB_h0[pair_sel].copy()
        ll_h0_sel = ll_h0_tot[sel_quads]
        ll_curr_sel = ll_h0_sel.copy()
        delta_t = np.zeros(T_sel, dtype=np.float64)
        active_t = np.ones(T_sel, dtype=bool)

        for _ in range(max_iter_h1):
            if not np.any(active_t[sub_t]):
                break
            _, llA_c, gA_c, IA_c = _eval_xor4_probs_grad_fisher(nA_s, wA_s)
            _, llB_c, gB_c, IB_c = _eval_xor4_probs_grad_fisher(nB_s, wB_s)
            ll_curr_sel = np.bincount(sub_t, weights=llA_c + llB_c, minlength=T_sel)

            trAc = np.maximum(np.trace(IA_c[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
            trBc = np.maximum(np.trace(IB_c[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
            solA = np.linalg.solve(
                IA_c[:, :14, :14] + (1e-9 * trAc)[:, None, None] * eye14,
                np.stack([IA_c[:, :14, 14], gA_c[:, :14]], axis=-1),
            )
            solB = np.linalg.solve(
                IB_c[:, :14, :14] + (1e-9 * trBc)[:, None, None] * eye14,
                np.stack([IB_c[:, :14, 14], gB_c[:, :14]], axis=-1),
            )
            vA, rA = solA[:, :, 0], solA[:, :, 1]
            vB, rB = solB[:, :, 0], solB[:, :, 1]
            IprofA = np.maximum(IA_c[:, 14, 14] - np.sum(IA_c[:, :14, 14] * vA, axis=-1), 1e-12)
            IprofB = np.maximum(IB_c[:, 14, 14] - np.sum(IB_c[:, :14, 14] * vB, axis=-1), 1e-12)
            gtilA = gA_c[:, 14] - np.sum(IA_c[:, :14, 14] * rA, axis=-1)
            gtilB = gB_c[:, 14] - np.sum(IB_c[:, :14, 14] * rB, axis=-1)

            w_sum_p = np.maximum(IprofA + IprofB, 1e-12)
            fracA_p = IprofA / w_sum_p
            fracB_p = IprofB / w_sum_p
            num_p = fracB_p * gtilA - fracA_p * gtilB
            den_p = np.where(IprofA <= IprofB, IprofA * fracB_p, IprofB * fracA_p)
            num_t = np.bincount(sub_t, weights=num_p, minlength=T_sel)
            den_t = np.bincount(sub_t, weights=den_p, minlength=T_sel)

            d_Delta_t = np.where(den_t > 1e-12, num_t / np.maximum(den_t, 1e-12), 0.0)
            d_Delta_p = d_Delta_t[sub_t]
            d_gamma_p = (gtilA + gtilB) / w_sum_p - fracA_p * d_Delta_p
            dwA_p = np.concatenate([rA - vA * (d_gamma_p + d_Delta_p)[:, None], (d_gamma_p + d_Delta_p)[:, None]], axis=-1)
            dwB_p = np.concatenate([rB - vB * d_gamma_p[:, None], d_gamma_p[:, None]], axis=-1)

            max_p = np.maximum(np.max(np.abs(dwA_p), axis=-1), np.max(np.abs(dwB_p), axis=-1))
            max_t = np.zeros(T_sel, dtype=np.float64)
            np.maximum.at(max_t, sub_t, max_p)
            N_t = np.bincount(sub_t, weights=nA_s.sum(axis=-1) + nB_s.sum(axis=-1), minlength=T_sel)
            conv_t = (np.abs(num_t) < 1e-9 * np.maximum(N_t, 1.0)) | (max_t < 1e-8) | (~active_t)
            if np.all(conv_t):
                break
            sc_t = np.minimum(1.0, 0.5 / np.maximum(max_t, 1e-12))
            sc_p = sc_t[sub_t]
            dwA_p *= sc_p[:, None]
            dwB_p *= sc_p[:, None]
            d_Delta_t *= sc_t

            alpha_t = np.ones(T_sel, dtype=np.float64)
            acc_t = conv_t.copy()
            for _ls in range(20):
                rem_t = ~acc_t
                if not np.any(rem_t):
                    break
                rem_p = rem_t[sub_t]
                a_p = alpha_t[sub_t[rem_p], None]
                cA = wA_s[rem_p] + a_p * dwA_p[rem_p]
                cB = wB_s[rem_p] + a_p * dwB_p[rem_p]
                pA = xor4_dem_probs(cA)
                pB = xor4_dem_probs(cB)
                feas_p = (np.min(pA, axis=-1) > 1e-12) & (np.min(pB, axis=-1) > 1e-12)
                feas_t = np.ones(T_sel, dtype=bool)
                np.logical_and.at(feas_t, sub_t[rem_p], feas_p)

                llA_c = np.sum(np.where(nA_s[rem_p] > 0.0, nA_s[rem_p] * np.log(np.maximum(pA, 1e-300)), 0.0), axis=-1)
                llB_c = np.sum(np.where(nB_s[rem_p] > 0.0, nB_s[rem_p] * np.log(np.maximum(pB, 1e-300)), 0.0), axis=-1)
                ll_cand_t = np.bincount(sub_t[rem_p], weights=llA_c + llB_c, minlength=T_sel)
                ok_t = rem_t & feas_t & (ll_cand_t >= ll_curr_sel - 1e-11 * np.maximum(1.0, np.abs(ll_curr_sel)))

                if np.any(ok_t):
                    ok_p = ok_t[sub_t]
                    a_ok = alpha_t[sub_t[ok_p], None]
                    wA_s[ok_p] += a_ok * dwA_p[ok_p]
                    wB_s[ok_p] += a_ok * dwB_p[ok_p]
                    delta_t[ok_t] += alpha_t[ok_t] * d_Delta_t[ok_t]
                    acc_t[ok_t] = True

                alpha_t[rem_t & (~ok_t)] *= 0.5

            active_t[(~acc_t) & (~conv_t)] = False

        _, llA_f, _, _ = _eval_xor4_probs_grad_fisher(nA_s, wA_s)
        _, llB_f, _, _ = _eval_xor4_probs_grad_fisher(nB_s, wB_s)
        ll_h1_sel = np.bincount(sub_t, weights=llA_f + llB_f, minlength=T_sel)
        g2_out[sel_quads] = np.maximum(0.0, 2.0 * (ll_h1_sel - ll_h0_sel))
        delta_out[sel_quads] = delta_t

    z_out = np.sign(np.where(delta_out != 0.0, delta_out, z_rao)) * np.sqrt(np.maximum(g2_out, 0.0))
    out = {"g2": g2_out, "z": z_out, "delta_hat": delta_out, "z_rao": z_rao}
    if squeeze_out:
        return {k: float(v[0]) for k, v in out.items()}
    return out


# ---------------------------------------------------------------------------
# 8. Stratified 1-Sample Order-3 & Order-4 Profile-LRT & Delta-Method Wald
# ---------------------------------------------------------------------------

def xor2_g2_1sample_stratified_batch(
    tables_A: np.ndarray,
    w_null: float | np.ndarray = 0.0,
    refine_top_k: Optional[int] = 256,
    rao_pre_thresh: float = 2.0,
    max_iter_h0: int = 50,
    max_iter_h1: int = 60,
    min_stratum_n: int = 500,
    boundary_eps: float = 1e-4,
) -> Dict[str, np.ndarray]:
    """Stratified 1-df Order-3 Dual-WEFT profile-LRT (H0: w_123^{(s)} = w_null vs H1: w_null + Delta)."""
    A_in = np.asarray(tables_A, dtype=np.float64)
    squeeze_out = False
    if A_in.ndim == 1:
        A_in = A_in[None, None, :]
        squeeze_out = True
    elif A_in.ndim == 2:
        A_in = A_in[None, :, :]

    T, S, C = A_in.shape
    if C != 8:
        raise ValueError(f"Expected 8-cell tables, got {C}")
    w_null_arr = np.broadcast_to(np.asarray(w_null, dtype=np.float64), (T,)).copy()
    NA_sum = A_in.sum(axis=-1)

    ni = A_in[..., 4:].sum(axis=-1)
    nj = A_in[..., [2, 3, 6, 7]].sum(axis=-1)
    nk = A_in[..., [1, 3, 5, 7]].sum(axis=-1)
    valid_mask = (NA_sum >= float(min_stratum_n)) & (ni >= 3.0) & (nj >= 3.0) & (nk >= 3.0)

    t_idx, s_idx = np.where(valid_mask)
    if t_idx.size == 0:
        z0 = np.zeros(T, dtype=np.float64)
        out = {
            "g2": z0,
            "z": z0,
            "delta_hat": z0,
            "w_hat": np.where(np.isfinite(w_null_arr), w_null_arr, 0.0),
            "se_prof": z0,
            "z_rao": z0,
            "n_active_strata": np.zeros(T, dtype=np.int64),
        }
        return {k: (int(v[0]) if k == "n_active_strata" else float(v[0])) for k, v in out.items()} if squeeze_out else out

    nA_act = A_in[t_idx, s_idx] + boundary_eps if boundary_eps > 0.0 else A_in[t_idx, s_idx].copy()
    w_fix_act = w_null_arr[t_idx]
    _, _, u_h0 = fit_xor2_profile_mle_batch(nA_act, w123_fixed=w_fix_act, max_iter=max_iter_h0)
    wA_h0 = np.concatenate([u_h0, w_fix_act[:, None]], axis=-1)
    _, ll_h0_act, gA, IA = _eval_xor_probs_grad_fisher(nA_act, wA_h0)

    eye6 = np.eye(6, dtype=np.float64)[None, :, :]
    trA0 = np.maximum(np.trace(IA[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
    solA = np.linalg.solve(
        IA[:, :6, :6] + (1e-9 * trA0)[:, None, None] * eye6,
        np.stack([IA[:, :6, 6], gA[:, :6]], axis=-1),
    )
    vA, rA = solA[:, :, 0], solA[:, :, 1]
    IprofA = np.maximum(IA[:, 6, 6] - np.sum(IA[:, :6, 6] * vA, axis=-1), 1e-12)
    gtilA = gA[:, 6] - np.sum(IA[:, :6, 6] * rA, axis=-1)

    U_tot = np.bincount(t_idx, weights=gtilA, minlength=T)
    I_tot = np.bincount(t_idx, weights=IprofA, minlength=T)
    ll_h0_tot = np.bincount(t_idx, weights=ll_h0_act, minlength=T)
    n_active = np.bincount(t_idx, minlength=T).astype(np.int64)
    z_rao = np.where(I_tot > 1e-12, U_tot / np.sqrt(np.maximum(I_tot, 1e-12)), 0.0)

    if refine_top_k is None or refine_top_k >= T:
        sel_mask = n_active > 0
    else:
        sel_mask = (np.abs(z_rao) >= rao_pre_thresh) & (n_active > 0)
        top_k = min(int(refine_top_k), T)
        if top_k > 0:
            sel_mask[np.argpartition(np.abs(z_rao), -top_k)[-top_k:]] = True
        sel_mask &= n_active > 0

    sel_triples = np.where(sel_mask)[0]
    g2_out = z_rao ** 2
    delta_out = np.where(I_tot > 1e-12, U_tot / np.maximum(I_tot, 1e-12), 0.0)
    I_out = I_tot.copy()

    if sel_triples.size > 0:
        inv_map = np.full(T, -1, dtype=np.int64)
        inv_map[sel_triples] = np.arange(sel_triples.size, dtype=np.int64)
        pair_sel = inv_map[t_idx] >= 0
        sub_t = inv_map[t_idx[pair_sel]]
        T_sel = sel_triples.size

        nA_s = nA_act[pair_sel]
        wA_s = wA_h0[pair_sel].copy()
        ll_h0_sel = ll_h0_tot[sel_triples]
        delta_t = np.zeros(T_sel, dtype=np.float64)
        active_t = np.ones(T_sel, dtype=bool)
        N_t = np.bincount(sub_t, weights=nA_s.sum(axis=-1), minlength=T_sel)

        for _ in range(max_iter_h1):
            if not np.any(active_t):
                break
            _, llA_c, gA_c, IA_c = _eval_xor_probs_grad_fisher(nA_s, wA_s)
            ll_curr_sel = np.bincount(sub_t, weights=llA_c, minlength=T_sel)

            trAc = np.maximum(np.trace(IA_c[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
            solAc = np.linalg.solve(
                IA_c[:, :6, :6] + (1e-9 * trAc)[:, None, None] * eye6,
                np.stack([IA_c[:, :6, 6], gA_c[:, :6]], axis=-1),
            )
            vA_c, rA_c = solAc[:, :, 0], solAc[:, :, 1]
            Iprof_c = np.maximum(IA_c[:, 6, 6] - np.sum(IA_c[:, :6, 6] * vA_c, axis=-1), 1e-12)
            gtil_c = gA_c[:, 6] - np.sum(IA_c[:, :6, 6] * rA_c, axis=-1)

            U_s = np.bincount(sub_t, weights=gtil_c, minlength=T_sel)
            I_s = np.bincount(sub_t, weights=Iprof_c, minlength=T_sel)
            d_delta_t = np.where(I_s > 1e-12, U_s / np.maximum(I_s, 1e-12), 0.0)
            d_delta_p = d_delta_t[sub_t]
            dwA_p = np.concatenate([rA_c - vA_c * d_delta_p[:, None], d_delta_p[:, None]], axis=-1)

            max_p = np.max(np.abs(dwA_p), axis=-1)
            max_t = np.zeros(T_sel, dtype=np.float64)
            np.maximum.at(max_t, sub_t, max_p)
            conv_t = (np.abs(U_s) < 1e-9 * np.maximum(N_t, 1.0)) | (max_t < 1e-8) | (~active_t)
            if np.all(conv_t):
                break
            sc_t = np.minimum(1.0, 0.5 / np.maximum(max_t, 1e-12))
            dwA_p *= sc_t[sub_t, None]
            d_delta_t *= sc_t

            alpha_t = np.ones(T_sel, dtype=np.float64)
            acc_t = conv_t.copy()
            for _ls in range(20):
                rem_t = ~acc_t
                if not np.any(rem_t):
                    break
                rem_p = rem_t[sub_t]
                cA = wA_s[rem_p] + alpha_t[sub_t[rem_p], None] * dwA_p[rem_p]
                pA = xor_dem_probs(cA)
                feas_p = np.min(pA, axis=-1) > 1e-12
                feas_t = np.ones(T_sel, dtype=bool)
                np.logical_and.at(feas_t, sub_t[rem_p], feas_p)

                ll_c = np.sum(np.where(nA_s[rem_p] > 0.0, nA_s[rem_p] * np.log(np.maximum(pA, 1e-300)), 0.0), axis=-1)
                ll_cand_t = np.bincount(sub_t[rem_p], weights=ll_c, minlength=T_sel)
                ok_t = rem_t & feas_t & (ll_cand_t >= ll_curr_sel - 1e-11 * np.maximum(1.0, np.abs(ll_curr_sel)))

                if np.any(ok_t):
                    ok_p = ok_t[sub_t]
                    wA_s[ok_p] += alpha_t[sub_t[ok_p], None] * dwA_p[ok_p]
                    delta_t[ok_t] += alpha_t[ok_t] * d_delta_t[ok_t]
                    acc_t[ok_t] = True

                alpha_t[rem_t & (~ok_t)] *= 0.5

            active_t[(~acc_t) & (~conv_t)] = False

        _, llA_f, _, IA_f = _eval_xor_probs_grad_fisher(nA_s, wA_s)
        trAf = np.maximum(np.trace(IA_f[:, :6, :6], axis1=1, axis2=2) / 6.0, 1.0)
        solAf = np.linalg.solve(
            IA_f[:, :6, :6] + (1e-9 * trAf)[:, None, None] * eye6,
            IA_f[:, :6, 6][..., None],
        )[..., 0]
        Iprof_f = np.maximum(IA_f[:, 6, 6] - np.sum(IA_f[:, :6, 6] * solAf, axis=-1), 1e-12)
        I_h1_sel = np.bincount(sub_t, weights=Iprof_f, minlength=T_sel)
        ll_h1_sel = np.bincount(sub_t, weights=llA_f, minlength=T_sel)

        g2_out[sel_triples] = np.maximum(0.0, 2.0 * (ll_h1_sel - ll_h0_sel))
        delta_out[sel_triples] = delta_t
        I_out[sel_triples] = I_h1_sel

    w_hat = w_null_arr + delta_out
    se_prof = np.where(I_out > 1e-12, 1.0 / np.sqrt(np.maximum(I_out, 1e-12)), 0.0)
    z_out = np.sign(np.where(delta_out != 0.0, delta_out, z_rao)) * np.sqrt(np.maximum(g2_out, 0.0))
    out = {
        "g2": g2_out,
        "z": z_out,
        "delta_hat": delta_out,
        "w_hat": w_hat,
        "se_prof": se_prof,
        "z_rao": z_rao,
        "n_active_strata": n_active,
    }
    if squeeze_out:
        return {k: (int(v[0]) if k == "n_active_strata" else float(v[0])) for k, v in out.items()}
    return out


def xor3_g2_1sample_stratified_batch(
    tables_A_16: np.ndarray,
    w_null: float | np.ndarray = 0.0,
    refine_top_k: Optional[int] = 275,
    rao_pre_thresh: float = 2.0,
    max_iter_h0: int = 40,
    max_iter_h1: int = 40,
    min_stratum_n: int = 500,
    boundary_eps: float = 1e-4,
) -> Dict[str, np.ndarray]:
    """Stratified 1-df Order-4 Dual-WEFT profile-LRT (H0: w_1234^{(s)} = w_null vs H1: w_null + Delta)."""
    A_in = np.asarray(tables_A_16, dtype=np.float64)
    squeeze_out = False
    if A_in.ndim == 1:
        A_in = A_in[None, None, :]
        squeeze_out = True
    elif A_in.ndim == 2:
        A_in = A_in[None, :, :]

    T, S, C = A_in.shape
    if C != 16:
        raise ValueError(f"Expected 16-cell tables, got {C}")
    w_null_arr = np.broadcast_to(np.asarray(w_null, dtype=np.float64), (T,)).copy()
    NA_sum = A_in.sum(axis=-1)

    ni = A_in[..., 8:].sum(axis=-1)
    nj = A_in[..., [4, 5, 6, 7, 12, 13, 14, 15]].sum(axis=-1)
    nk = A_in[..., [2, 3, 6, 7, 10, 11, 14, 15]].sum(axis=-1)
    nl = A_in[..., [1, 3, 5, 7, 9, 11, 13, 15]].sum(axis=-1)
    valid_mask = (NA_sum >= float(min_stratum_n)) & (ni >= 3.0) & (nj >= 3.0) & (nk >= 3.0) & (nl >= 3.0)

    t_idx, s_idx = np.where(valid_mask)
    if t_idx.size == 0:
        z0 = np.zeros(T, dtype=np.float64)
        out = {
            "g2": z0,
            "z": z0,
            "delta_hat": z0,
            "w_hat": np.where(np.isfinite(w_null_arr), w_null_arr, 0.0),
            "se_prof": z0,
            "z_rao": z0,
            "n_active_strata": np.zeros(T, dtype=np.int64),
        }
        return {k: (int(v[0]) if k == "n_active_strata" else float(v[0])) for k, v in out.items()} if squeeze_out else out

    nA_act = A_in[t_idx, s_idx] + boundary_eps if boundary_eps > 0.0 else A_in[t_idx, s_idx].copy()
    w_fix_act = w_null_arr[t_idx]
    _, _, u_h0 = fit_xor3_profile_mle_batch(
        nA_act, w1234_fixed=w_fix_act, boundary_eps=0.0, max_iter=max_iter_h0
    )
    wA_h0 = np.concatenate([u_h0, w_fix_act[:, None]], axis=-1)
    _, ll_h0_act, gA, IA = _eval_xor4_probs_grad_fisher(nA_act, wA_h0)

    eye14 = np.eye(14, dtype=np.float64)[None, :, :]
    trA0 = np.maximum(np.trace(IA[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
    solA = np.linalg.solve(
        IA[:, :14, :14] + (1e-9 * trA0)[:, None, None] * eye14,
        np.stack([IA[:, :14, 14], gA[:, :14]], axis=-1),
    )
    vA, rA = solA[:, :, 0], solA[:, :, 1]
    IprofA = np.maximum(IA[:, 14, 14] - np.sum(IA[:, :14, 14] * vA, axis=-1), 1e-12)
    gtilA = gA[:, 14] - np.sum(IA[:, :14, 14] * rA, axis=-1)

    U_tot = np.bincount(t_idx, weights=gtilA, minlength=T)
    I_tot = np.bincount(t_idx, weights=IprofA, minlength=T)
    ll_h0_tot = np.bincount(t_idx, weights=ll_h0_act, minlength=T)
    n_active = np.bincount(t_idx, minlength=T).astype(np.int64)
    z_rao = np.where(I_tot > 1e-12, U_tot / np.sqrt(np.maximum(I_tot, 1e-12)), 0.0)

    if refine_top_k is None or refine_top_k >= T:
        sel_mask = n_active > 0
    else:
        sel_mask = (np.abs(z_rao) >= rao_pre_thresh) & (n_active > 0)
        top_k = min(int(refine_top_k), T)
        if top_k > 0:
            sel_mask[np.argpartition(np.abs(z_rao), -top_k)[-top_k:]] = True
        sel_mask &= n_active > 0

    sel_quads = np.where(sel_mask)[0]
    g2_out = z_rao ** 2
    delta_out = np.where(I_tot > 1e-12, U_tot / np.maximum(I_tot, 1e-12), 0.0)
    I_out = I_tot.copy()

    if sel_quads.size > 0:
        inv_map = np.full(T, -1, dtype=np.int64)
        inv_map[sel_quads] = np.arange(sel_quads.size, dtype=np.int64)
        pair_sel = inv_map[t_idx] >= 0
        sub_t = inv_map[t_idx[pair_sel]]
        T_sel = sel_quads.size

        nA_s = nA_act[pair_sel]
        wA_s = wA_h0[pair_sel].copy()
        ll_h0_sel = ll_h0_tot[sel_quads]
        delta_t = np.zeros(T_sel, dtype=np.float64)
        active_t = np.ones(T_sel, dtype=bool)
        N_t = np.bincount(sub_t, weights=nA_s.sum(axis=-1), minlength=T_sel)

        for _ in range(max_iter_h1):
            if not np.any(active_t):
                break
            _, llA_c, gA_c, IA_c = _eval_xor4_probs_grad_fisher(nA_s, wA_s)
            ll_curr_sel = np.bincount(sub_t, weights=llA_c, minlength=T_sel)

            trAc = np.maximum(np.trace(IA_c[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
            solAc = np.linalg.solve(
                IA_c[:, :14, :14] + (1e-9 * trAc)[:, None, None] * eye14,
                np.stack([IA_c[:, :14, 14], gA_c[:, :14]], axis=-1),
            )
            vA_c, rA_c = solAc[:, :, 0], solAc[:, :, 1]
            Iprof_c = np.maximum(IA_c[:, 14, 14] - np.sum(IA_c[:, :14, 14] * vA_c, axis=-1), 1e-12)
            gtil_c = gA_c[:, 14] - np.sum(IA_c[:, :14, 14] * rA_c, axis=-1)

            U_s = np.bincount(sub_t, weights=gtil_c, minlength=T_sel)
            I_s = np.bincount(sub_t, weights=Iprof_c, minlength=T_sel)
            d_delta_t = np.where(I_s > 1e-12, U_s / np.maximum(I_s, 1e-12), 0.0)
            d_delta_p = d_delta_t[sub_t]
            dwA_p = np.concatenate([rA_c - vA_c * d_delta_p[:, None], d_delta_p[:, None]], axis=-1)

            max_p = np.max(np.abs(dwA_p), axis=-1)
            max_t = np.zeros(T_sel, dtype=np.float64)
            np.maximum.at(max_t, sub_t, max_p)
            conv_t = (np.abs(U_s) < 1e-9 * np.maximum(N_t, 1.0)) | (max_t < 1e-8) | (~active_t)
            if np.all(conv_t):
                break
            sc_t = np.minimum(1.0, 0.5 / np.maximum(max_t, 1e-12))
            dwA_p *= sc_t[sub_t, None]
            d_delta_t *= sc_t

            alpha_t = np.ones(T_sel, dtype=np.float64)
            acc_t = conv_t.copy()
            for _ls in range(30):
                rem_t = ~acc_t
                if not np.any(rem_t):
                    break
                rem_p = rem_t[sub_t]
                cA = wA_s[rem_p] + alpha_t[sub_t[rem_p], None] * dwA_p[rem_p]
                pA = xor4_dem_probs(cA)
                feas_p = np.min(pA, axis=-1) > 1e-12
                feas_t = np.ones(T_sel, dtype=bool)
                np.logical_and.at(feas_t, sub_t[rem_p], feas_p)

                ll_c = np.sum(np.where(nA_s[rem_p] > 0.0, nA_s[rem_p] * np.log(np.maximum(pA, 1e-300)), 0.0), axis=-1)
                ll_cand_t = np.bincount(sub_t[rem_p], weights=ll_c, minlength=T_sel)
                ok_t = rem_t & feas_t & (ll_cand_t >= ll_curr_sel - 1e-11 * np.maximum(1.0, np.abs(ll_curr_sel)))

                if np.any(ok_t):
                    ok_p = ok_t[sub_t]
                    wA_s[ok_p] += alpha_t[sub_t[ok_p], None] * dwA_p[ok_p]
                    delta_t[ok_t] += alpha_t[ok_t] * d_delta_t[ok_t]
                    acc_t[ok_t] = True

                alpha_t[rem_t & (~ok_t)] *= 0.5

            active_t[(~acc_t) & (~conv_t)] = False

        _, llA_f, _, IA_f = _eval_xor4_probs_grad_fisher(nA_s, wA_s)
        trAf = np.maximum(np.trace(IA_f[:, :14, :14], axis1=1, axis2=2) / 14.0, 1.0)
        solAf = np.linalg.solve(
            IA_f[:, :14, :14] + (1e-9 * trAf)[:, None, None] * eye14,
            IA_f[:, :14, 14][..., None],
        )[..., 0]
        Iprof_f = np.maximum(IA_f[:, 14, 14] - np.sum(IA_f[:, :14, 14] * solAf, axis=-1), 1e-12)
        I_h1_sel = np.bincount(sub_t, weights=Iprof_f, minlength=T_sel)
        ll_h1_sel = np.bincount(sub_t, weights=llA_f, minlength=T_sel)

        g2_out[sel_quads] = np.maximum(0.0, 2.0 * (ll_h1_sel - ll_h0_sel))
        delta_out[sel_quads] = delta_t
        I_out[sel_quads] = I_h1_sel

    w_hat = w_null_arr + delta_out
    se_prof = np.where(I_out > 1e-12, 1.0 / np.sqrt(np.maximum(I_out, 1e-12)), 0.0)
    z_out = np.sign(np.where(delta_out != 0.0, delta_out, z_rao)) * np.sqrt(np.maximum(g2_out, 0.0))
    out = {
        "g2": g2_out,
        "z": z_out,
        "delta_hat": delta_out,
        "w_hat": w_hat,
        "se_prof": se_prof,
        "z_rao": z_rao,
        "n_active_strata": n_active,
    }
    if squeeze_out:
        return {k: (int(v[0]) if k == "n_active_strata" else float(v[0])) for k, v in out.items()}
    return out


def _strat_marg_mask_any(X: np.ndarray, min_stratum_n: int) -> np.ndarray:
    C = X.shape[-1]
    N_sum = X.sum(axis=-1)
    if C == 8:
        ni = X[..., 4:].sum(axis=-1)
        nj = X[..., [2, 3, 6, 7]].sum(axis=-1)
        nk = X[..., [1, 3, 5, 7]].sum(axis=-1)
        return (N_sum >= float(min_stratum_n)) & (ni >= 3.0) & (nj >= 3.0) & (nk >= 3.0)
    if C == 16:
        ni = X[..., 8:].sum(axis=-1)
        nj = X[..., [4, 5, 6, 7, 12, 13, 14, 15]].sum(axis=-1)
        nk = X[..., [2, 3, 6, 7, 10, 11, 14, 15]].sum(axis=-1)
        nl = X[..., [1, 3, 5, 7, 9, 11, 13, 15]].sum(axis=-1)
        return (N_sum >= float(min_stratum_n)) & (ni >= 3.0) & (nj >= 3.0) & (nk >= 3.0) & (nl >= 3.0)
    raise ValueError(f"Expected 8 or 16 cells, got {C}")


def baseline_delta_method_wald_1sample(
    tables_A: np.ndarray,
    w_null: float | np.ndarray = 0.0,
    pseudocount: float = 0.5,
    min_stratum_n: int = 500,
) -> Dict[str, np.ndarray]:
    """Stratified 1-sample plug-in Walsh-Hadamard Mobius test with exact delta-method SE (Order 3 or 4)."""
    A_in = np.asarray(tables_A, dtype=np.float64)
    squeeze_out = False
    if A_in.ndim == 1:
        A_in = A_in[None, None, :]
        squeeze_out = True
    elif A_in.ndim == 2:
        A_in = A_in[None, :, :]

    T, _, C = A_in.shape
    w_null_arr = np.broadcast_to(np.asarray(w_null, dtype=np.float64), (T,)).copy()
    valid = _strat_marg_mask_any(A_in, min_stratum_n)
    plugin_fn = xor_dem_w123_plugin if C == 8 else xor_dem_w1234_plugin

    w_all, se_all = plugin_fn(A_in, pseudocount=pseudocount)
    prec = np.where(valid & (se_all > 0.0), 1.0 / np.maximum(se_all ** 2, 1e-30), 0.0)
    sum_prec = prec.sum(axis=-1)
    w_hat = np.where(sum_prec > 0.0, np.sum(prec * w_all, axis=-1) / np.maximum(sum_prec, 1e-30), 0.0)
    se_hat = np.where(sum_prec > 0.0, 1.0 / np.sqrt(np.maximum(sum_prec, 1e-30)), 0.0)
    delta_hat = w_hat - w_null_arr
    z = np.where(sum_prec > 0.0, delta_hat / np.maximum(se_hat, 1e-30), 0.0)
    g2 = z ** 2
    out = {"g2": g2, "z": z, "delta_hat": delta_hat, "w_hat": w_hat, "se": se_hat}
    if squeeze_out:
        return {k: float(v[0]) for k, v in out.items()}
    return out


def baseline_delta_method_wald_dd(
    tables_A: np.ndarray,
    tables_B: np.ndarray,
    pseudocount: float = 0.5,
    min_stratum_n: int = 500,
) -> Dict[str, np.ndarray]:
    """Stratified 2-sample plug-in Walsh-Hadamard Mobius test with exact delta-method SE (Order 3 or 4)."""
    A_in = np.asarray(tables_A, dtype=np.float64)
    B_in = np.asarray(tables_B, dtype=np.float64)
    squeeze_out = False
    if A_in.ndim == 1:
        A_in = A_in[None, None, :]
        B_in = B_in[None, None, :]
        squeeze_out = True
    elif A_in.ndim == 2:
        A_in = A_in[None, :, :]
        B_in = B_in[None, :, :]

    C = A_in.shape[-1]
    valid = _strat_marg_mask_any(A_in, min_stratum_n) & _strat_marg_mask_any(B_in, min_stratum_n)
    plugin_fn = xor_dem_w123_plugin if C == 8 else xor_dem_w1234_plugin

    wA, seA = plugin_fn(A_in, pseudocount=pseudocount)
    wB, seB = plugin_fn(B_in, pseudocount=pseudocount)
    var_s = seA ** 2 + seB ** 2
    prec = np.where(valid & (var_s > 0.0), 1.0 / np.maximum(var_s, 1e-30), 0.0)
    sum_prec = prec.sum(axis=-1)
    delta_hat = np.where(sum_prec > 0.0, np.sum(prec * (wA - wB), axis=-1) / np.maximum(sum_prec, 1e-30), 0.0)
    se_hat = np.where(sum_prec > 0.0, 1.0 / np.sqrt(np.maximum(sum_prec, 1e-30)), 0.0)
    z = np.where(sum_prec > 0.0, delta_hat / np.maximum(se_hat, 1e-30), 0.0)
    g2 = z ** 2
    out = {"g2": g2, "z": z, "delta_hat": delta_hat, "se": se_hat}
    if squeeze_out:
        return {k: float(v[0]) for k, v in out.items()}
    return out


def compute_fixed_activity_strata(
    Z_rem: np.ndarray,
    t_blocks: np.ndarray,
    act_edges: np.ndarray = CANONICAL_ACT_EDGES,
) -> Tuple[np.ndarray, int]:
    """Deterministic (time_block x fixed_width_disjoint_half_activity) stratum IDs."""
    rates = np.asarray(Z_rem, dtype=np.float64).mean(axis=1)
    n_bins = int(act_edges.size) + 1
    b_idx = np.searchsorted(act_edges, rates, side="right")
    tb = np.asarray(t_blocks, dtype=np.int32)
    n_tb = int(tb.max()) + 1 if tb.size > 0 else 1
    return (tb * n_bins + b_idx).astype(np.int32), n_tb * n_bins

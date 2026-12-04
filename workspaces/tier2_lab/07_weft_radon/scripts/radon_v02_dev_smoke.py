#!/usr/bin/env python3
"""WEFT-Radon (Track 07) v0.2 Real-Data DEV Smoke & Make-or-Break RNAfold-Blind Gate.

STRICT VAULT GOVERNANCE (workspaces/tier2_lab/07_weft_radon/splits/SPLIT_PROTOCOL.md):
  - Pillar A (GSE95211 Rend-seq): DEV ONLY = E. coli K-12 MG1655 (NC_000913.2, N=1,348
    from weft-microbe/splits/p2a_dev_manifest.tsv). B. subtilis VAL_DEV and
    C. vibrioides / V. natriegens VAULT_FINAL are NEVER touched.
  - Pillar B (GSE67058 WT vs Delta-nusA Term-seq): DEV ONLY = B. subtilis 168 blocks
    block_id % 5 in {0, 1} with 5-kb boundary buffers (first-line parser guard!).
    VAL_DEV (mod 5 == 2) and VAULT_FINAL (mod 5 in {3, 4}) are physically sealed.

Evaluates BOTH:
  1. Rescue of Gate 3A on the EXACT N=1,348 E. coli Rend-seq windows where fixed-offset
     WEFT failed (p=0.086) and fixed T_diag failed (p=0.661), alongside mandatory
     matched-GC genomic background, antisense reverse-complement control, and 1-line
     Lag-1/Poly-U red-noise controls.
  2. Genuinely RNAfold-blind biological signals (Go / No-Go criterion in tracks/07_weft_radon.md §3):
     - Selection-free GU-vs-AC RNA strandedness (+ on sense, - on antisense, 0 on background)
     - Empirical in vivo selection-free 4x4 Amari H_2 base-pair table & GC:AU:GU log-ORs
     - Non-canonical sheared G.A / mismatch & oriented C-G apical-loop closing epistasis
     - Causal perturbation dd: NusA-dependent vs NusA-independent terminators (GSE67058 DEV),
       including LOO stem chemistry, center-offset shift p(c), and incremental signal beyond
       ViennaRNA RNAfold MFE + U-tract!

Writes:
  workspaces/tier2_lab/07_weft_radon/results/v02_radon_dev_smoke.json
"""

from __future__ import annotations

import gzip
import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.stats import norm, mannwhitneyu, ttest_ind
import RNA

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from radon_v01_gate import (  # noqa: E402
    A, C, G, U, BASES,
    C_WC_INV, C_WC_GU_INV, C_GU_AC_PURE, C_GA_CU, C_CG_ORIENT, C_GC_AU,
    RadonGeometry,
    run_radon_operators,
    mask_polyu_3prime_tail,
    compute_lag1_polyu_control,
)

REPO_ROOT = SCRIPT_DIR.parents[3]
SCRATCH_DIR = REPO_ROOT / "scratch" / "tier2_lab" / "07_radon_dev"
RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

P2A_DEV_MANIFEST = Path("/home/oliver/code/weft-microbe/splits/p2a_dev_manifest.tsv")
ECOLI_FASTA = SCRATCH_DIR / "NC_000913.2.fna"
NUSA_TERM_GZ = SCRATCH_DIR / "GSE67058_terminators.txt.gz"

BASE_MAP = {"A": A, "C": C, "G": G, "T": U, "U": U}
COMP_ARR = np.array([U, G, C, A], dtype=np.int32)  # A<->U, C<->G


def load_fasta_single(path: Path) -> str:
    chunks = []
    with path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                chunks.append(line.strip().upper())
    return "".join(chunks)


def encode_rna_seqs(seqs: List[str]) -> np.ndarray:
    L = len(seqs[0])
    arr = np.empty((len(seqs), L), dtype=np.int32)
    for i, s in enumerate(seqs):
        arr[i] = [BASE_MAP[ch] for ch in s]
    return arr


def revcomp_int(X: np.ndarray) -> np.ndarray:
    return COMP_ARR[X[:, ::-1]]


def extract_ecoli_rendseq_windows(genome: str, win_len: int = 45) -> Dict:
    """Extract strand-oriented [-44..0] (length 45) RNA windows for all 1,348 E. coli DEV 3'-ends
    plus GC-matched random genomic background windows from NC_000913.2 (far from manifest loci)."""
    G_len = len(genome)
    seqs = []
    tes = []
    heights = []
    manifest_pos = []

    with P2A_DEV_MANIFEST.open("rt", encoding="utf-8") as fh:
        hdr = fh.readline()
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) < 5:
                continue
            chrom, pos0_s, strand, height_s, te_s = parts[:5]
            if chrom != "NC_000913.2":
                continue
            pos0 = int(pos0_s)
            if strand == "+":
                s0 = pos0 - (win_len - 1)
                e0 = pos0 + 1
                if s0 < 0 or e0 > G_len:
                    continue
                sub = genome[s0:e0]
            else:
                s0 = pos0
                e0 = pos0 + win_len
                if s0 < 0 or e0 > G_len:
                    continue
                # Reverse complement to 5'->3' RNA orientation
                raw = genome[s0:e0]
                rc_map = str.maketrans("ACGT", "TGCA")
                sub = raw.translate(rc_map)[::-1]
            if set(sub) - {"A", "C", "G", "T"}:
                continue
            seqs.append(sub)
            tes.append(float(te_s))
            heights.append(float(height_s))
            manifest_pos.append(pos0)

    X_fg = encode_rna_seqs(seqs)
    tes_arr = np.array(tes, dtype=np.float64)

    # Build GC-matched random background windows >= 200 bp away from all manifest loci
    rng = np.random.default_rng(202607)
    fg_gc = np.mean((X_fg == C) | (X_fg == G), axis=1)
    forbidden = np.zeros(G_len, dtype=bool)
    for p in manifest_pos:
        forbidden[max(0, p - 200): min(G_len, p + 201)] = True

    # Sample pool of 15,000 valid genomic windows and match each FG window's GC closely
    pool_seqs = []
    pool_gcs = []
    rc_map = str.maketrans("ACGT", "TGCA")
    while len(pool_seqs) < 15000:
        cand = rng.integers(win_len, G_len - win_len, size=4000)
        strands = rng.integers(0, 2, size=4000)
        for p, st in zip(cand, strands):
            if forbidden[p]:
                continue
            sub = genome[p:p + win_len] if st == 0 else genome[p:p + win_len].translate(rc_map)[::-1]
            if set(sub) - {"A", "C", "G", "T"}:
                continue
            gc = (sub.count("C") + sub.count("G")) / win_len
            pool_seqs.append(sub)
            pool_gcs.append(gc)
            if len(pool_seqs) >= 15000:
                break
    pool_gcs = np.array(pool_gcs)
    used = np.zeros(len(pool_seqs), dtype=bool)
    bg_seqs = []
    for g_tgt in fg_gc:
        dists = np.abs(pool_gcs - g_tgt) + used * 10.0
        best = int(np.argmin(dists))
        used[best] = True
        bg_seqs.append(pool_seqs[best])
    X_bg = encode_rna_seqs(bg_seqs)
    return {"X_fg": X_fg, "X_bg": X_bg, "te": tes_arr, "heights": np.array(heights)}


def compute_full_4x4_amari_z(X: np.ndarray, geom: RadonGeometry, beta: float = 1.6) -> Dict:
    """Compute selection-free LOO-Boltzmann 4x4 Amari H_2 excess Z-matrix & empirical log-ORs."""
    r = run_radon_operators(X, geom, beta=beta, mode="loo_boltzmann")
    # Recompute exact cohort-level P_all and P_unif_all from w_raw to get empirical pair frequencies & log-ORs!
    N = X.shape[0]
    pair_codes = X[:, geom.i_mat] * 4 + X[:, geom.j_mat]
    w_raw = r["w_raw"]
    # Cohort mean weight baseline w_bar
    w_bar = np.mean(w_raw, axis=0, keepdims=True)
    P_aln = np.zeros((N, 16), dtype=np.float64)
    P_bar = np.zeros((N, 16), dtype=np.float64)
    P_bar_if = np.zeros((N, 16), dtype=np.float64)
    for b in range(16):
        ind = (pair_codes == b)
        P_aln[:, b] = np.sum(w_raw * ind, axis=(1, 2))
        P_bar[:, b] = np.sum(w_bar * ind, axis=(1, 2))
        ind_bar = np.mean(ind, axis=0, keepdims=True)
        P_bar_if[:, b] = P_bar[:, b] + np.sum((w_raw - w_bar) * ind_bar, axis=(1, 2))

    M_aln = np.mean(P_aln, axis=0).reshape(4, 4)
    M_bar = np.mean(P_bar, axis=0).reshape(4, 4)
    # Normalize to probability tables
    p_a = M_aln / max(M_aln.sum(), 1e-12)
    p_b = M_bar / max(M_bar.sum(), 1e-12)
    # Marginals under p_a vs p_b
    ra, ca = p_a.sum(1), p_a.sum(0)
    rb, cb = p_b.sum(1), p_b.sum(0)
    # Selection-free enrichment ratio (observed / independent-marginal product) in LOO-aligned vs baseline!
    or_aln = np.log(np.maximum(p_a, 1e-12) / np.maximum(np.outer(ra, ca), 1e-12))
    or_bar = np.log(np.maximum(p_b, 1e-12) / np.maximum(np.outer(rb, cb), 1e-12))
    diff_log_or = or_aln - or_bar  # exact selection-free in vivo log-OR excess!

    # Per-cell delta-method Z-scores on Amari H_2 excess (M_aln - ra*ca) - (M_bar - rb*cb)
    z_mat = np.zeros((4, 4), dtype=np.float64)
    for a in range(4):
        for b in range(4):
            e_ab = np.zeros(16)
            e_ab[a * 4 + b] = 1.0
            Ma, Mb = M_aln, M_bar
            Ta, Tb = max(Ma.sum(), 1e-12), max(Mb.sum(), 1e-12)
            ra_, ca_ = Ma.sum(1), Ma.sum(0)
            rb_, cb_ = Mb.sum(1), Mb.sum(0)
            C4 = e_ab.reshape(4, 4)
            va = float(np.sum(C4 * (Ma - np.outer(ra_, ca_) / Ta)))
            vb = float(np.sum(C4 * (Mb - np.outer(rb_, cb_) / Tb)))
            ga = (C4 - (C4 @ ca_)[:, None] / Ta - (ra_ @ C4)[None, :] / Ta + float(ra_ @ C4 @ ca_) / (Ta * Ta)).ravel()
            gb = (C4 - (C4 @ cb_)[:, None] / Tb - (rb_ @ C4)[None, :] / Tb + float(rb_ @ C4 @ cb_) / (Tb * Tb)).ravel()
            inf = (P_aln - Ma.ravel()[None, :]) @ ga - (P_bar_if - Mb.ravel()[None, :]) @ gb
            se = float(np.std(inf, ddof=1)) / np.sqrt(N)
            z_mat[a, b] = (va - vb) / max(se, 1e-12)

    return {
        "z_matrix_4x4": {f"{BASES[a]}{BASES[b]}": round(float(z_mat[a, b]), 2) for a in range(4) for b in range(4)},
        "log_or_4x4": {f"{BASES[a]}{BASES[b]}": round(float(diff_log_or[a, b]), 4) for a in range(4) for b in range(4)},
        "in_vivo_log_or_summary": {
            "GC_CG": round(float(0.5 * (diff_log_or[C, G] + diff_log_or[G, C])), 4),
            "AU_UA": round(float(0.5 * (diff_log_or[A, U] + diff_log_or[U, A])), 4),
            "GU_UG": round(float(0.5 * (diff_log_or[G, U] + diff_log_or[U, G])), 4),
            "AC_CA": round(float(0.5 * (diff_log_or[A, C] + diff_log_or[C, A])), 4),
            "GA_AG": round(float(0.5 * (diff_log_or[G, A] + diff_log_or[A, G])), 4),
            "CU_UC": round(float(0.5 * (diff_log_or[C, U] + diff_log_or[U, C])), 4),
        },
        "radon_summary": {
            "z_wc": round(r["z_wc"], 2), "p_wc": float(r["p_wc"]),
            "z_wcgu": round(r["z_wcgu"], 2), "p_wcgu": float(r["p_wcgu"]),
            "z_guac_pure": round(r["z_guac_pure"], 2), "p_guac_pure": float(r["p_guac_pure"]),
            "z_ga_rung": round(r["z_ga_rung"], 2), "p_ga_rung": float(r["p_ga_rung"]),
            "z_cg_apical": round(r["z_cg_apical"], 2), "p_cg_apical": float(r["p_cg_apical"]),
        },
        "w_raw": w_raw,
        "D_all": r["D_all"],
    }


def run_pillar_a_ecoli_rendseq() -> Dict:
    print("=== PILLAR A: E. coli Rend-seq DEV Rescue & RNAfold-Blind Scan (N=1,348, NC_000913.2) ===")
    genome = load_fasta_single(ECOLI_FASTA)
    data = extract_ecoli_rendseq_windows(genome, win_len=45)
    X_fg, X_bg, te = data["X_fg"], data["X_bg"], data["te"]
    N = len(X_fg)
    print(f"  Loaded N={N} E. coli DEV 3'-ends (TE median={np.median(te):.3f}) + N={len(X_bg)} GC-matched genomic bg")

    # Apply unsupervised 3'-poly-U tail mask identically to FG, BG, and Antisense!
    X_fg_m, keep_len = mask_polyu_3prime_tail(X_fg, u_thresh=0.45, min_tail_start=20)
    # Trim BG and Antisense to the exact same keep_len (for apples-to-apples geometry!)
    X_bg_m = X_bg[:, :keep_len]
    # Antisense = exact reverse complement of the SAME trimmed stem region (flips G-U <-> C-A!)
    X_anti_m = revcomp_int(X_fg_m)
    print(f"  Unsupervised 3'-poly-U mask trimmed L=45 -> L_eff={keep_len} (removed last {45 - keep_len} nt U-tract)")

    geom = RadonGeometry(
        L=keep_len, c_min=10, c_max=2 * keep_len - 10, s_min=3, s_max=min(24, keep_len - 6),
        bulge_blur=1, markov_buf=3,
    )

    def eval_s3_tetraloop_noncanonical(X_mat: np.ndarray) -> Dict:
        """Evaluate 100% RNAfold-forbidden s=3 (j - i == 3) non-canonical tetraloop base pairs
        (GNRA sheared 5'-G1.A4-3' and UNCG trans-wobble 5'-U1.G4-3') using strictly stem-aligned
        LOO weights (markov_buf=3 -> zero loop leakage, zero Turner prior!)."""
        res = run_radon_operators(X_mat, geom, beta=1.6, mode="loo_boltzmann")
        si3 = int(np.flatnonzero(geom.s_vals == 3)[0])
        n_seq = len(X_mat)
        pc = X_mat[:, geom.i_mat] * 4 + X_mat[:, geom.j_mat]
        w = res["w_raw"][:, :, si3]
        wb = np.mean(w, axis=0, keepdims=True)
        Pa = np.zeros((n_seq, 16), dtype=np.float64)
        Pb = np.zeros((n_seq, 16), dtype=np.float64)
        Pb_if = np.zeros((n_seq, 16), dtype=np.float64)
        for b in range(16):
            ind = (pc[:, :, si3] == b)
            Pa[:, b] = np.sum(w * ind, axis=1)
            Pb[:, b] = np.sum(wb * ind, axis=1)
            ind_bar = np.mean(ind, axis=0, keepdims=True)
            Pb_if[:, b] = Pb[:, b] + np.sum((w - wb) * ind_bar, axis=1)
        Ma, Mb = Pa.mean(0).reshape(4, 4), Pb.mean(0).reshape(4, 4)
        Ta, Tb = max(float(Ma.sum()), 1e-12), max(float(Mb.sum()), 1e-12)
        ra, ca = Ma.sum(1), Ma.sum(0)
        rb, cb = Mb.sum(1), Mb.sum(0)

        contrasts = {
            "GA_vs_CU_s3": C_GA_CU,
            "G1_A4_GNRA_s3": np.eye(16)[G * 4 + A],
            "U1_G4_UNCG_s3": np.eye(16)[U * 4 + G],
            "G1_U4_rev_s3": np.eye(16)[G * 4 + U],
            "A1_G4_rev_s3": np.eye(16)[A * 4 + G],
        }
        out = {}
        for cname, cvec in contrasts.items():
            C4 = cvec.reshape(4, 4)
            va = float(np.sum(C4 * (Ma - np.outer(ra, ca) / Ta)))
            vb = float(np.sum(C4 * (Mb - np.outer(rb, cb) / Tb)))
            ga = (C4 - (C4 @ ca)[:, None] / Ta - (ra @ C4)[None, :] / Ta + float(ra @ C4 @ ca) / (Ta * Ta)).ravel()
            gb = (C4 - (C4 @ cb)[:, None] / Tb - (rb @ C4)[None, :] / Tb + float(rb @ C4 @ cb) / (Tb * Tb)).ravel()
            inf = (Pa - Ma.ravel()[None, :]) @ ga - (Pb_if - Mb.ravel()[None, :]) @ gb
            z = (va - vb) / max(float(np.std(inf, ddof=1)) / np.sqrt(n_seq), 1e-12)
            out[cname] = {"z": round(float(z), 2), "p_one": float(norm.sf(z))}
        return out

    # Compare Fixed T_diag (Gate 3A baseline), Linear Op A, and LOO-Boltzmann Op C on FG, Antisense, BG!
    td_fg = run_radon_operators(X_fg_m, geom, mode="fixed_tdiag")
    lin_fg = run_radon_operators(X_fg_m, geom, mode="linear")
    fg_full = compute_full_4x4_amari_z(X_fg_m, geom, beta=1.6)
    anti_full = compute_full_4x4_amari_z(X_anti_m, geom, beta=1.6)
    bg_full = compute_full_4x4_amari_z(X_bg_m, geom, beta=1.6)

    # Dose-response stratification: high-TE (>= 0.7) vs low-TE (< 0.3)
    hi_m = te >= 0.70
    lo_m = te < 0.30
    hi_full = compute_full_4x4_amari_z(X_fg_m[hi_m], geom, beta=1.6)
    lo_full = compute_full_4x4_amari_z(X_fg_m[lo_m], geom, beta=1.6)

    # 100% RNAfold-forbidden s=3 tetraloop non-canonical pair audit!
    s3_audit = {
        "fg_all": eval_s3_tetraloop_noncanonical(X_fg_m),
        "fg_high_te": eval_s3_tetraloop_noncanonical(X_fg_m[hi_m]),
        "fg_low_te": eval_s3_tetraloop_noncanonical(X_fg_m[lo_m]),
        "antisense": eval_s3_tetraloop_noncanonical(X_anti_m),
        "bg_gc_matched": eval_s3_tetraloop_noncanonical(X_bg_m),
    }

    ctrl_fg = compute_lag1_polyu_control(X_fg)
    ctrl_fg_m = compute_lag1_polyu_control(X_fg_m)
    ctrl_bg_m = compute_lag1_polyu_control(X_bg_m)

    # Also check apical-loop separation sweep s in {4, 5, 6, 7, 8} for oriented C-G / G-A / tetraloop closure
    r_fg = run_radon_operators(X_fg_m, geom, beta=1.6, mode="loo_boltzmann")
    r_bg = run_radon_operators(X_bg_m, geom, beta=1.6, mode="loo_boltzmann")
    apical_sweep = {}
    for s_val in (4, 5, 6, 7, 8):
        if s_val in geom.s_vals:
            si = int(np.flatnonzero(geom.s_vals == s_val)[0])
            # Sequence-level D_by_s contrast
            u_cg = r_fg["D_by_s"][:, si, :] @ C_CG_ORIENT
            z_cg = float(np.mean(u_cg) / max(np.std(u_cg, ddof=1) / np.sqrt(N), 1e-12))
            u_ga = r_fg["D_by_s"][:, si, :] @ C_GA_CU
            z_ga = float(np.mean(u_ga) / max(np.std(u_ga, ddof=1) / np.sqrt(N), 1e-12))
            apical_sweep[f"s={s_val}"] = {"z_cg_orient": round(z_cg, 2), "z_ga_cu": round(z_ga, 2)}

    print(f"  [Fixed T_diag] maxZ={td_fg['max_z_wc']:+.2f} (p_fwer={td_fg['p_fwer_wc']:.3e}) | [Linear Op A] Z_wcgu={lin_fg['z_wcgu']:+.2f}")
    print(f"  [LOO Op C FG   (N={N:4d})] {fg_full['radon_summary']}")
    print(f"  [LOO Op C ANTI (N={N:4d})] {anti_full['radon_summary']}")
    print(f"  [LOO Op C BG   (N={N:4d})] {bg_full['radon_summary']}")
    print(f"  [High-TE >=0.7 (N={int(hi_m.sum()):4d})] {hi_full['radon_summary']}")
    print(f"  [Low-TE  < 0.3 (N={int(lo_m.sum()):4d})] {lo_full['radon_summary']}")
    print(f"  [In Vivo Selection-Free Log-ORs (FG)] {fg_full['in_vivo_log_or_summary']}")
    print(f"  [4x4 Amari Z-Matrix (FG)] {fg_full['z_matrix_4x4']}")
    print(f"  [Apical Sweep s=4..8] {apical_sweep}")
    print(f"  [RNAfold-Forbidden s=3 Tetraloop Audit] FG={ {k: v['z'] for k, v in s3_audit['fg_all'].items()} }")
    print(f"                                          HiTE={ {k: v['z'] for k, v in s3_audit['fg_high_te'].items()} } | LoTE={ {k: v['z'] for k, v in s3_audit['fg_low_te'].items()} }")
    print(f"                                          ANTI={ {k: v['z'] for k, v in s3_audit['antisense'].items()} } | BG={ {k: v['z'] for k, v in s3_audit['bg_gc_matched'].items()} }")
    print(f"  [Lag-1/PolyU Controls] rawFG={ctrl_fg} | trimFG={ctrl_fg_m} | trimBG={ctrl_bg_m}")

    # Strip large arrays before returning JSON-safe dict
    for d in (fg_full, anti_full, bg_full, hi_full, lo_full):
        d.pop("w_raw", None)
        d.pop("D_all", None)

    return {
        "n_fg": N, "l_raw": 45, "l_trimmed": keep_len,
        "fixed_tdiag": td_fg,
        "linear_op_a": {"z_wcgu": round(lin_fg["z_wcgu"], 2), "z_guac_pure": round(lin_fg["z_guac_pure"], 2)},
        "loo_fg": fg_full,
        "loo_antisense": anti_full,
        "loo_bg_gc_matched": bg_full,
        "loo_high_te": {"n": int(hi_m.sum()), **hi_full},
        "loo_low_te": {"n": int(lo_m.sum()), **lo_full},
        "s3_rnafold_forbidden_tetraloop_audit": s3_audit,
        "apical_sweep": apical_sweep,
        "lag1_polyu_controls": {"raw_fg": ctrl_fg, "trimmed_fg": ctrl_fg_m, "trimmed_bg": ctrl_bg_m},
    }


def run_pillar_b_nusa_termseq_dd() -> Dict:
    print("\n=== PILLAR B: B. subtilis WT vs Delta-nusA Term-seq Causal dd (GSE67058, DEV ONLY!) ===")
    rows = []
    n_total_file = 0
    n_sealed_skipped = 0
    with gzip.open(NUSA_TERM_GZ, "rt", encoding="utf-8", errors="replace") as fh:
        _hdr = fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10 or not parts[0].isdigit():
                continue
            n_total_file += 1
            pot = int(parts[0])
            # MANDATORY FIRST-LINE PARSER VAULT GUARD (07_weft_radon/splits/SPLIT_PROTOCOL.md):
            # DEV ONLY = block_id % 5 in {0, 1} with 5-kb boundary buffers.
            # VAL_DEV (mod 5 == 2) and VAULT_FINAL (mod 5 in {3, 4}) are PHYSICALLY SEALED!
            if (pot // 100_000) % 5 not in (0, 1) or not (5_000 <= (pot % 100_000) < 95_000):
                n_sealed_skipped += 1
                continue
            seq = parts[7].strip().upper().replace("T", "U")
            if len(seq) != 50 or (set(seq) - {"A", "C", "G", "U"}):
                continue
            try:
                t_plus = float(parts[3])
                t_minus = float(parts[4])
                d_t = float(parts[5])
                pval = float(parts[6])
                dg_pub = float(parts[9])
            except ValueError:
                continue
            rows.append({
                "pot": pot, "strand": parts[1], "seq": seq,
                "t_plus": t_plus, "t_minus": t_minus, "d_t": d_t, "pval": pval,
                "u_tract": parts[8], "dg_pub": dg_pub,
            })

    print(f"  File rows={n_total_file}, vault/val/buffer skipped={n_sealed_skipped}, DEV loaded={len(rows)}")
    seqs = [r["seq"] for r in rows]
    X_all = encode_rna_seqs(seqs)
    d_t = np.array([r["d_t"] for r in rows])
    t_minus = np.array([r["t_minus"] for r in rows])
    pvals = np.array([r["pval"] for r in rows])
    u_cnt = np.array([r["u_tract"].upper().count("U") for r in rows], dtype=np.float64)
    # Compute exact ViennaRNA 2.8.0 MFE on the same 50-nt windows
    mfe_rf = np.array([RNA.fold(s)[1] for s in seqs], dtype=np.float64)

    # Trim 3'-poly-U tail unsupervised (cohort U > 0.45)
    X_m, keep_len = mask_polyu_3prime_tail(X_all, u_thresh=0.45, min_tail_start=25)
    print(f"  Unsupervised U-tail mask trimmed L=50 -> L_eff={keep_len}")
    geom = RadonGeometry(
        L=keep_len, c_min=10, c_max=2 * keep_len - 10, s_min=4, s_max=min(24, keep_len - 6),
        bulge_blur=1, markov_buf=3,
    )

    # Overall DEV B. subtilis terminators LOO-Radon scan (and antisense check!)
    dev_all = compute_full_4x4_amari_z(X_m, geom, beta=1.6)
    dev_anti = compute_full_4x4_amari_z(revcomp_int(X_m), geom, beta=1.6)

    # Causal dd groups inside DEV:
    #   NusA-dependent: d_t >= 25.0 and pval <= 0.01
    #   NusA-independent: abs(d_t) <= 5.0 and t_minus >= 70.0
    dep_m = (d_t >= 25.0) & (pvals <= 0.01)
    ind_m = (np.abs(d_t) <= 5.0) & (t_minus >= 70.0)
    print(f"  DEV causal contrast: NusA-dependent N={int(dep_m.sum())} vs NusA-independent N={int(ind_m.sum())}")

    dep_full = compute_full_4x4_amari_z(X_m[dep_m], geom, beta=1.6)
    ind_full = compute_full_4x4_amari_z(X_m[ind_m], geom, beta=1.6)

    # Extract per-sequence LOO stem features (on FULL X_m so cohort weights are neutral!)
    # 1. LOO stem center E[c | n] = sum_{c,s} w_raw[n,c,s] * c / sum w_raw
    w_all = dev_all["w_raw"]  # (N, C, S)
    w_c = np.mean(w_all, axis=2)  # (N, C)
    w_c /= np.maximum(w_c.sum(axis=1, keepdims=True), 1e-12)
    c_mean_n = w_c @ geom.c_vals  # per-sequence LOO stem anti-diagonal center!
    # 2. Per-sequence LOO WC+GU, GU-AC, GC-AU, G.A excesses
    D_all = dev_all["D_all"]
    wcgu_n = D_all @ C_WC_GU_INV
    guac_n = D_all @ C_GU_AC_PURE
    gcau_n = D_all @ C_GC_AU
    ga_n = D_all @ C_GA_CU

    def dd_compare(feat: np.ndarray, name: str) -> Dict:
        a, b = feat[dep_m], feat[ind_m]
        t_st, p_t = ttest_ind(a, b, equal_var=False)
        _, p_mw = mannwhitneyu(a, b, alternative="two-sided")
        return {
            "feature": name,
            "dep_mean": round(float(np.mean(a)), 4),
            "ind_mean": round(float(np.mean(b)), 4),
            "diff_dep_minus_ind": round(float(np.mean(a) - np.mean(b)), 4),
            "welch_t": round(float(t_st), 2),
            "welch_p": float(p_t),
            "mw_p": float(p_mw),
        }

    dd_table = [
        dd_compare(mfe_rf, "RNAfold_MFE_kcal"),
        dd_compare(u_cnt, "U_tract_count_9nt"),
        dd_compare(c_mean_n, "LOO_stem_center_c"),
        dd_compare(wcgu_n, "LOO_WC_GU_excess"),
        dd_compare(guac_n, "LOO_GU_vs_AC_excess"),
        dd_compare(gcau_n, "LOO_GC_vs_AU_excess"),
        dd_compare(ga_n, "LOO_GA_vs_CU_excess"),
    ]
    for row in dd_table:
        print(
            f"    [{row['feature']:20s}] dep={row['dep_mean']:+7.3f} vs ind={row['ind_mean']:+7.3f} "
            f"| diff={row['diff_dep_minus_ind']:+7.3f} | t={row['welch_t']:+5.2f} (p={row['welch_p']:.2e})"
        )

    # Incremental predictive check: does LOO stem features (c_mean, guac, ga, gcau, wcgu) add held-out R^2
    # for predicting Delta-%T ABOVE ViennaRNA RNAfold MFE + U-tract count (5-fold block CV inside DEV!)?
    from sklearn.linear_model import Ridge
    X_base = np.column_stack([mfe_rf, u_cnt, mfe_rf * u_cnt])
    X_plus = np.column_stack([X_base, c_mean_n, wcgu_n, guac_n, gcau_n, ga_n])
    # 5-fold CV grouped by 100-kb block_id (spatial block CV!)
    b_ids = np.array([r["pot"] // 100_000 for r in rows])
    uniq_b = np.unique(b_ids)
    fold_map = {int(b): i % 5 for i, b in enumerate(uniq_b)}
    folds = np.array([fold_map[int(b)] for b in b_ids])

    oof_base = np.zeros(len(rows))
    oof_plus = np.zeros(len(rows))
    for f in range(5):
        tr, te = folds != f, folds == f
        mu_b, sd_b = X_base[tr].mean(0), np.maximum(X_base[tr].std(0), 1e-8)
        mu_p, sd_p = X_plus[tr].mean(0), np.maximum(X_plus[tr].std(0), 1e-8)
        mb = Ridge(alpha=10.0).fit((X_base[tr] - mu_b) / sd_b, d_t[tr])
        mp = Ridge(alpha=10.0).fit((X_plus[tr] - mu_p) / sd_p, d_t[tr])
        oof_base[te] = mb.predict((X_base[te] - mu_b) / sd_b)
        oof_plus[te] = mp.predict((X_plus[te] - mu_p) / sd_p)
    ss_tot = float(np.sum((d_t - np.mean(d_t)) ** 2))
    r2_base = 1.0 - float(np.sum((d_t - oof_base) ** 2)) / ss_tot
    r2_plus = 1.0 - float(np.sum((d_t - oof_plus) ** 2)) / ss_tot
    print(f"  [Spatial-Block 5-fold CV for Delta-%T (DEV)] R2(RNAfold+U)={r2_base:.4f} -> R2(+LOO_Radon)={r2_plus:.4f} (dR2={r2_plus - r2_base:+.4f})")

    print(f"  [B.sub DEV ALL (N={len(rows)})] {dev_all['radon_summary']} | LogORs={dev_all['in_vivo_log_or_summary']}")
    print(f"  [B.sub DEV ANTI          ] {dev_anti['radon_summary']}")
    print(f"  [B.sub NusA-Dep (N={int(dep_m.sum())})] {dep_full['radon_summary']} | LogORs={dep_full['in_vivo_log_or_summary']}")
    print(f"  [B.sub NusA-Ind (N={int(ind_m.sum())})] {ind_full['radon_summary']} | LogORs={ind_full['in_vivo_log_or_summary']}")

    for d in (dev_all, dev_anti, dep_full, ind_full):
        d.pop("w_raw", None)
        d.pop("D_all", None)

    return {
        "n_total_file": n_total_file,
        "n_sealed_skipped": n_sealed_skipped,
        "n_dev": len(rows),
        "l_trimmed": keep_len,
        "n_nusa_dep": int(dep_m.sum()),
        "n_nusa_ind": int(ind_m.sum()),
        "dev_all": dev_all,
        "dev_antisense": dev_anti,
        "nusa_dep": dep_full,
        "nusa_ind": ind_full,
        "dd_feature_comparisons": dd_table,
        "spatial_block_cv_delta_t": {
            "r2_rnafold_plus_u": round(r2_base, 4),
            "r2_plus_loo_radon": round(r2_plus, 4),
            "delta_r2": round(r2_plus - r2_base, 4),
        },
    }


def main() -> None:
    t0 = time.time()
    p_a = run_pillar_a_ecoli_rendseq()
    p_b = run_pillar_b_nusa_termseq_dd()
    out = {
        "elapsed_sec": round(time.time() - t0, 1),
        "pillar_a_ecoli_rendseq_dev": p_a,
        "pillar_b_bsub_nusa_termseq_dev": p_b,
    }
    out_path = RESULTS_DIR / "v02_radon_dev_smoke.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

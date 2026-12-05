#!/usr/bin/env python3
"""WEFT-Radon (Track 07) v0.3 — Experiment 1:
  1. Upgraded contiguous 3'-suffix poly-U mask + full s = 3..11 selection-free non-canonical
     & oriented-closure atlas on E. coli Rend-seq DEV (N=1,348) & B. subtilis GSE67058 DEV (N=546).
  2. LOO-Radon (markov_buf=3, strictly disjoint outer stem) x WEFT-Skeleton exact 4^3
     Pythagorean CMI + WEFT-Secant Excess IUT on:
       - 4 Adversarial synthetic nulls (N1..N4) + planted 3-body tetraloop positive control
       - Real E. coli Rend-seq DEV (All, High-TE >= 0.7, GC-matched BG, Antisense RC)
       - Real B. subtilis GSE67058 DEV (All, Antisense RC)

Writes:
  workspaces/07_weft_radon/results/v03_terminators_triads.json
"""

from __future__ import annotations

import gzip
import json
import sys
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from radon_v01_gate import (  # noqa: E402
    A, C, G, U, BASES,
    sample_ecoli_dinuc_seqs,
    sample_gc_het_seqs,
    sample_polyu_rednoise_seqs,
    plant_hairpins,
)
from radon_v02_dev_smoke import (  # noqa: E402
    ECOLI_FASTA,
    NUSA_TERM_GZ,
    load_fasta_single,
    extract_ecoli_rendseq_windows,
    encode_rna_seqs,
    revcomp_int,
)


def load_bsubtilis_nusa_dev() -> Dict:
    seqs = []
    n_skipped = 0
    with gzip.open(NUSA_TERM_GZ, "rt", encoding="utf-8", errors="replace") as fh:
        _hdr = fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10 or not parts[0].isdigit():
                continue
            pot = int(parts[0])
            # MANDATORY FIRST-LINE PARSER VAULT GUARD (07_weft_radon/splits/SPLIT_PROTOCOL.md):
            if (pot // 100_000) % 5 not in (0, 1) or not (5_000 <= (pot % 100_000) < 95_000):
                n_skipped += 1
                continue
            seq = parts[7].strip().upper().replace("T", "U")
            if len(seq) != 50 or (set(seq) - {"A", "C", "G", "U"}):
                continue
            seqs.append(seq)
    return {"X": encode_rna_seqs(seqs), "n_skipped_vault_or_buf": n_skipped}
from radon_v03_engine import (  # noqa: E402
    mask_polyu_3prime_suffix,
    run_separation_atlas,
    analyze_loo_triad,
)


def sample_planted_3body_tetraloops(
    rng: np.random.Generator,
    N: int = 1348,
    L: int = 45,
    sigma_d: float = 4.0,
) -> np.ndarray:
    """Synthetic positive control: jittered hairpins (sigma_d=4 nt) with a planted
    3-body tetraloop grammar (C0-G5 closes U1-U2-C3-G4 [UNCG] or G1-A2-A3-A4 [GNRA],
    while G0-C5 closes G1-A2-A3-A4 or U1-C2-U3-U4) so (L1, L4, L3) and (C5, C3, L1)
    have genuine 3-body D_3 + non-K2 structure with ZERO MSA!"""
    X = sample_ecoli_dinuc_seqs(rng, N, L)
    wc_pairs = [(C, G), (G, C), (A, U), (U, A), (G, U)]
    wc_probs = [0.33, 0.33, 0.14, 0.14, 0.06]
    # 4 balanced 3-body tetraloop states (rank > 2!) planted in 60% of sequences
    for n in range(N):
        if rng.random() > 0.60:
            continue
        # Jittered center c (odd for tetraloop)
        m = int(np.clip(round(20 + rng.normal(0.0, sigma_d)), 10, L - 13))
        # Plant 6-bp outer stem (rungs k = 3..8 away from loop midpoint, i.e. s = 7..17)
        for k in range(3, 9):
            i = m - k
            j = m + 1 + k
            if 0 <= i < j < L:
                pi = int(rng.choice(len(wc_pairs), p=wc_probs))
                X[n, i], X[n, j] = wc_pairs[pi]
        # Plant closing pair (m-2, m+3) and tetraloop (m-1, m, m+1, m+2) with 3-body coupling
        state = int(rng.integers(0, 4))
        if state == 0:
            # C-G closing U-U-C-G (UNCG)
            X[n, m - 2], X[n, m + 3] = C, G
            X[n, m - 1], X[n, m], X[n, m + 1], X[n, m + 2] = U, U, C, G
        elif state == 1:
            # C-G closing G-A-A-A (GNRA)
            X[n, m - 2], X[n, m + 3] = C, G
            X[n, m - 1], X[n, m], X[n, m + 1], X[n, m + 2] = G, A, A, A
        elif state == 2:
            # G-C closing A-U-G-C (non-UNCG/GNRA)
            X[n, m - 2], X[n, m + 3] = G, C
            X[n, m - 1], X[n, m], X[n, m + 1], X[n, m + 2] = A, U, G, C
        else:
            # A-U closing C-G-U-A
            X[n, m - 2], X[n, m + 3] = A, U
            X[n, m - 1], X[n, m], X[n, m + 1], X[n, m + 2] = C, G, U, A
    return X


TETRALOOP_TRIADS = [
    ("L1_L4_L3_tetraloop_core", (-1, 2, 1)),      # (L1, L4, L3): G1-A4-R3 / U1-G4-C3!
    ("L1_L4_L2_tetraloop_5p", (-1, 2, 0)),        # (L1, L4, L2): G1-A4-N2 / U1-G4-U2
    ("C5_C3_L1_close_x_L1", (-2, 3, -1)),         # (C5, C3, L1): closing s=5 pair x L1
    ("C5_C3_L4_close_x_L4", (-2, 3, 2)),          # (C5, C3, L4): closing s=5 pair x L4
    ("C5_C3_L3_close_x_L3", (-2, 3, 1)),          # (C5, C3, L3): closing s=5 pair x L3
    ("L1_L4_C5_loop_x_C5", (-1, 2, -2)),          # (L1, L4, C5): tetraloop s=3 pair x closing 5'
    ("L1_L4_C3_loop_x_C3", (-1, 2, 3)),           # (L1, L4, C3): tetraloop s=3 pair x closing 3'
]


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20260703)
    out: Dict = {}

    # -------------------------------------------------------------------------
    # PART 1: Synthetic Null Calibration + Planted 3-Body Positive Control
    # -------------------------------------------------------------------------
    print("=== PART 1: LOO-Radon (markov_buf=3) x WEFT-Skeleton Synthetic Null & Positive Gate ===")
    synth_sets = {
        "N1_dinuc_ecoli": sample_ecoli_dinuc_seqs(rng, 1348, 45),
        "N2_gc_het_012": sample_gc_het_seqs(rng, 1348, 45),
        "N3_polyU_rednoise": sample_polyu_rednoise_seqs(rng, 1348, 45),
        "N4_dsdna_palindrome": plant_hairpins(rng, 1348, 45, sigma_d=4.0, is_dsdna_palindrome=True),
        "POS_planted_3body_tetraloop": sample_planted_3body_tetraloops(rng, 1348, 45, sigma_d=4.0),
    }
    synth_res = {}
    for sname, X_raw in synth_sets.items():
        X_m, keep_len = mask_polyu_3prime_suffix(X_raw, u_thresh=0.45, min_keep_len=20)
        # Test key triads: L1_L4_L3 and C5_C3_L1
        r_core = analyze_loo_triad(
            X_m, "L1_L4_L3_tetraloop_core", (-1, 2, 1),
            c_parity=1, markov_buf=3, n_perm=300, n_boot_secant=150, seed=101,
        )
        r_cl1 = analyze_loo_triad(
            X_m, "C5_C3_L1_close_x_L1", (-2, 3, -1),
            c_parity=1, markov_buf=3, n_perm=300, n_boot_secant=150, seed=102,
        )
        synth_res[sname] = {
            "keep_len": keep_len,
            "L1_L4_L3": r_core,
            "C5_C3_L1": r_cl1,
        }
        print(
            f"  {sname:28s} (L={keep_len}) | "
            f"L1-L4-L3: G2_d3={r_core['g2_d3']:6.1f} p_d3={r_core['p_d3_pair']:.4f} p_iut={r_core['p_iut']:.4f} [{r_core['secant_verdict']}] | "
            f"C5-C3-L1: G2_d3={r_cl1['g2_d3']:6.1f} p_d3={r_cl1['p_d3_pair']:.4f} p_iut={r_cl1['p_iut']:.4f} [{r_cl1['secant_verdict']}]"
        )
    out["synthetic_triad_gate"] = synth_res

    # -------------------------------------------------------------------------
    # PART 2: E. coli Rend-seq DEV (N=1,348) — Contiguous Suffix Mask, s=3..11 Atlas & Triads
    # -------------------------------------------------------------------------
    print("\n=== PART 2: E. coli Rend-seq DEV (N=1,348) — s=3..11 Atlas + 3-Body Triads ===")
    genome = load_fasta_single(ECOLI_FASTA)
    ec = extract_ecoli_rendseq_windows(genome, win_len=45)
    X_fg, X_bg, te = ec["X_fg"], ec["X_bg"], ec["te"]
    X_fg_m, keep_fg = mask_polyu_3prime_suffix(X_fg, u_thresh=0.45, min_keep_len=20)
    X_bg_m = X_bg[:, :keep_fg]
    X_rc_m = revcomp_int(X_fg_m)
    hi_mask = te >= 0.70
    lo_mask = te < 0.30
    print(f"  Contiguous 3'-suffix mask keep_len = {keep_fg} (High-TE n={int(hi_mask.sum())}, Low-TE n={int(lo_mask.sum())})")

    atlas_ecoli = {
        "keep_len": keep_fg,
        "all": run_separation_atlas(X_fg_m, markov_buf=3),
        "high_te": run_separation_atlas(X_fg_m[hi_mask], markov_buf=3),
        "low_te": run_separation_atlas(X_fg_m[lo_mask], markov_buf=3),
        "bg": run_separation_atlas(X_bg_m, markov_buf=3),
        "antisense_rc": run_separation_atlas(X_rc_m, markov_buf=3),
    }
    print("  s=3..11 E. coli All (markov_buf=3):")
    for sk, sv in atlas_ecoli["all"]["by_s"].items():
        print(
            f"    {sk:4s}: WC={sv['wc_inv']['z']:+6.2f}  GU-AC={sv['gu_vs_ac']['z']:+5.2f}  "
            f"GA-CU={sv['ga_vs_cu']['z']:+5.2f}  G.A={sv['ga_cell']['z']:+5.2f}  "
            f"U.G={sv['ug_cell']['z']:+5.2f}  C-G_or={sv['cg_orient']['z']:+5.2f}  A.A={sv['aa_cell']['z']:+5.2f}"
        )

    triads_ecoli: Dict[str, Dict] = {"all": {}, "high_te": {}, "low_te": {}, "bg": {}, "antisense_rc": {}}
    print("\n  E. coli Rend-seq DEV LOO-Radon (markov_buf=3) x WEFT-Skeleton 3-Body Triads:")
    for tname, toffs in TETRALOOP_TRIADS:
        r_all = analyze_loo_triad(X_fg_m, tname, toffs, c_parity=1, markov_buf=3, n_perm=400, n_boot_secant=200, seed=201)
        r_hi = analyze_loo_triad(X_fg_m[hi_mask], tname, toffs, c_parity=1, markov_buf=3, n_perm=400, n_boot_secant=200, seed=202)
        r_lo = analyze_loo_triad(X_fg_m[lo_mask], tname, toffs, c_parity=1, markov_buf=3, n_perm=400, n_boot_secant=200, seed=205)
        r_bg = analyze_loo_triad(X_bg_m, tname, toffs, c_parity=1, markov_buf=3, n_perm=400, n_boot_secant=200, seed=203)
        r_rc = analyze_loo_triad(X_rc_m, tname, toffs, c_parity=1, markov_buf=3, n_perm=400, n_boot_secant=200, seed=204)
        triads_ecoli["all"][tname] = r_all
        triads_ecoli["high_te"][tname] = r_hi
        triads_ecoli["low_te"][tname] = r_lo
        triads_ecoli["bg"][tname] = r_bg
        triads_ecoli["antisense_rc"][tname] = r_rc
        top3 = ", ".join(f"{m['motif']}({m['excess']:+.1f})" for m in r_all["top_d3_motifs"][:3])
        print(
            f"    {tname:24s} | ALL: D3={r_all['g2_d3']:5.1f}(p={r_all['p_d3_pair']:.3f},IUT={r_all['p_iut']:.3f}) | "
            f"HiTE D3={r_hi['g2_d3']:5.1f}(p={r_hi['p_d3_pair']:.3f},IUT={r_hi['p_iut']:.3f}) | "
            f"LoTE D3={r_lo['g2_d3']:4.1f}(p={r_lo['p_d3_pair']:.3f}) | "
            f"BG D3={r_bg['g2_d3']:4.1f}(p={r_bg['p_d3_pair']:.3f}) | top={top3}"
        )

    out["ecoli_rendseq_dev"] = {
        "atlas": atlas_ecoli,
        "triads": triads_ecoli,
    }

    # -------------------------------------------------------------------------
    # PART 3: B. subtilis GSE67058 DEV (N=546, VAULT_FINAL & VAL_DEV SEALED)
    # -------------------------------------------------------------------------
    print("\n=== PART 3: B. subtilis GSE67058 DEV (N=546) — s=3..11 Atlas + 3-Body Triads ===")
    bsub = load_bsubtilis_nusa_dev()
    X_bs = bsub["X"]
    X_bs_m, keep_bs = mask_polyu_3prime_suffix(X_bs, u_thresh=0.45, min_keep_len=20)
    X_bs_rc = revcomp_int(X_bs_m)
    print(f"  Loaded B. subtilis DEV N={len(X_bs)} (guarded={bsub['n_skipped_vault_or_buf']}), suffix keep_len={keep_bs}")
    atlas_bs = {
        "keep_len": keep_bs,
        "all": run_separation_atlas(X_bs_m, markov_buf=3),
        "antisense_rc": run_separation_atlas(X_bs_rc, markov_buf=3),
    }
    for sk, sv in atlas_bs["all"]["by_s"].items():
        print(
            f"    {sk:4s}: WC={sv['wc_inv']['z']:+6.2f}  GU-AC={sv['gu_vs_ac']['z']:+5.2f}  "
            f"GA-CU={sv['ga_vs_cu']['z']:+5.2f}  G.A={sv['ga_cell']['z']:+5.2f}  "
            f"U.G={sv['ug_cell']['z']:+5.2f}  C-G_or={sv['cg_orient']['z']:+5.2f}"
        )

    triads_bs: Dict[str, Dict] = {"all": {}, "antisense_rc": {}}
    for tname, toffs in TETRALOOP_TRIADS[:4]:
        r_all = analyze_loo_triad(X_bs_m, tname, toffs, c_parity=1, markov_buf=3, n_perm=300, n_boot_secant=150, seed=301)
        r_rc = analyze_loo_triad(X_bs_rc, tname, toffs, c_parity=1, markov_buf=3, n_perm=300, n_boot_secant=150, seed=302)
        triads_bs["all"][tname] = r_all
        triads_bs["antisense_rc"][tname] = r_rc
        print(
            f"    {tname:24s} | Bsub ALL: CMI={r_all['g2_cmi']:5.1f}(p={r_all['p_cmi_perm']:.3f}) "
            f"D3={r_all['g2_d3']:5.1f}(p={r_all['p_d3_pair']:.3f}) IUT={r_all['p_iut']:.3f} [{r_all['secant_verdict']}]"
        )

    out["bsubtilis_dev"] = {
        "n_dev": int(len(X_bs)),
        "n_skipped_vault_or_buf": int(bsub["n_skipped_vault_or_buf"]),
        "atlas": atlas_bs,
        "triads": triads_bs,
    }
    out["runtime_sec"] = round(time.time() - t0, 2)

    out_path = RESULTS_DIR / "v03_terminators_triads.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {out['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()

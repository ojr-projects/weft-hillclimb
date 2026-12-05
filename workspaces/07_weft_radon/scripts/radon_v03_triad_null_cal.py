#!/usr/bin/env python3
"""WEFT-Radon (Track 07) v0.3 — 40-Rep Adversarial Null Calibration for
LOO-Radon (markov_buf=3) x WEFT-Skeleton 4^3 3-Body Triads.

Runs 40 replicates (N=1,348, L=45, c_parity=1, markov_buf=3) across all 4
adversarial nulls from v0.1:
  - N1_dinuc_ecoli
  - N2_gc_het_012
  - N3_polyU_rednoise (after mask_polyu_3prime_suffix)
  - N4_dsdna_palindrome (plant_hairpins with is_dsdna_palindrome=True)

For the 4 key tetraloop-closure triads:
  - L1_L4_L3_tetraloop_core: (-1, 2, 1)
  - L1_L4_C5_loop_x_C5:      (-1, 2, -2)
  - L1_L4_C3_loop_x_C3:      (-1, 2, 3)
  - C5_C3_L1_close_x_L1:     (-2, 3, -1)

For each (null, triad) across 40 reps, computes:
  - mean_g2_d3, sd_g2_d3
  - fpr_chi2_27_alpha05 (chi2.sf(g2_d3, 27) < 0.05)
  - fpr_boot_d3_alpha05 (exact parametric Q_pair multinomial bootstrap, n_boot=60)
  - fpr_iut_alpha05 (for any rep with p_d3_boot <= 0.05, runs calibrate_weft_secant_excess
    with n_boot=60 to compute exact max(p_d3_boot, p_secant_mix2) <= 0.05 without double-gating D_3!)

Writes:
  workspaces/07_weft_radon/results/v03_triad_null_calibration.json
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.stats import chi2

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
SKELETON_SCRIPTS = REPO_ROOT / "workspaces" / "01_weft_skeleton" / "scripts"
RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
if str(SKELETON_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SKELETON_SCRIPTS))

from radon_v01_gate import (  # noqa: E402
    sample_ecoli_dinuc_seqs,
    sample_gc_het_seqs,
    sample_polyu_rednoise_seqs,
    plant_hairpins,
)
from radon_v03_engine import (  # noqa: E402
    align_center_loo_disjoint,
    mask_polyu_3prime_suffix,
)
from weft_skeleton import (  # noqa: E402
    count_triplet_table,
    pythagorean_decompose,
)
from weft_skeleton_v2 import (  # noqa: E402
    calibrate_weft_secant_excess,
)

TRIADS: List[Tuple[str, Tuple[int, int, int]]] = [
    ("L1_L4_L3_tetraloop_core", (-1, 2, 1)),
    ("L1_L4_C5_loop_x_C5", (-1, 2, -2)),
    ("L1_L4_C3_loop_x_C3", (-1, 2, 3)),
    ("C5_C3_L1_close_x_L1", (-2, 3, -1)),
]


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20260740)
    n_reps = 40
    n_seq = 1348
    L = 45
    n_boot = 60

    null_names = [
        "N1_dinuc_ecoli",
        "N2_gc_het_012",
        "N3_polyU_rednoise",
        "N4_dsdna_palindrome",
    ]

    # Collect per-rep statistics
    stats: Dict[str, Dict[str, Dict[str, List[float]]]] = {
        nn: {
            tname: {
                "g2_d3": [],
                "p_chi2": [],
                "p_d3_boot": [],
                "p_iut": [],
            }
            for tname, _ in TRIADS
        }
        for nn in null_names
    }

    for rep in range(n_reps):
        batches = {
            "N1_dinuc_ecoli": sample_ecoli_dinuc_seqs(rng, n_seq, L),
            "N2_gc_het_012": sample_gc_het_seqs(rng, n_seq, L),
            "N3_polyU_rednoise": mask_polyu_3prime_suffix(
                sample_polyu_rednoise_seqs(rng, n_seq, L),
                u_thresh=0.45,
                min_keep_len=20,
            )[0],
            "N4_dsdna_palindrome": plant_hairpins(
                rng, n_seq, L, sigma_d=4.0, is_dsdna_palindrome=True
            ),
        }
        for nn in null_names:
            X = batches[nn]
            for tname, offs in TRIADS:
                X_triad, _, _, valid_mask = align_center_loo_disjoint(
                    X=X,
                    triad_offsets=offs,
                    c_parity=1,
                    markov_buf=3,
                    bulge_blur=1,
                    max_stem_dist=12,
                    c_min=14,
                )
                Xt = X_triad[valid_mask]
                n_used = int(Xt.shape[0])
                tab = count_triplet_table(Xt[:, 0], Xt[:, 1], Xt[:, 2])
                dec = pythagorean_decompose(tab, tol=1e-12, max_iter=500, exact_facial_lp=True)
                obs_ex = pythagorean_decompose(tab, tol=1e-11, max_iter=400, exact_facial_lp=False)
                d3_obs = float(dec["d3"])
                g2_d3 = float(2.0 * n_used * d3_obs)
                p_chi2 = float(chi2.sf(g2_d3, 27))

                # Parametric Q_pair bootstrap (n_boot=60) with strictly exchangeable IPF settings
                q_pair = np.maximum(np.asarray(dec["q_pair"], dtype=np.float64), 0.0)
                qp_flat = q_pair.ravel()
                qp_flat /= max(float(qp_flat.sum()), 1e-300)
                boot_tabs = (
                    rng.multinomial(n_used, qp_flat, size=n_boot)
                    .reshape(n_boot, 4, 4, 4)
                    .astype(np.float64)
                )
                bd = pythagorean_decompose(boot_tabs, tol=1e-11, max_iter=400, exact_facial_lp=False)
                p_d3_boot = float((1 + np.sum(bd["d3"] >= float(obs_ex["d3"]) - 1e-15)) / (n_boot + 1))

                # Exact IUT check whenever bootstrap D_3 passes <= 0.05 (otherwise max(p_d3_boot, p_secant_mix2) >= p_d3_boot > 0.05)
                # Reuse p_d3_boot directly (not sec["p_d3_pair"]) to avoid double-gating D_3 on two separate bootstrap draws.
                if p_d3_boot <= 0.05:
                    sec = calibrate_weft_secant_excess(
                        tab,
                        rank=2,
                        n_boot=n_boot,
                        n_restarts_obs=24,
                        n_restarts_boot=8,
                        rng=rng,
                    )
                    p_iut = max(p_d3_boot, float(sec["p_secant_mix2"]))
                else:
                    p_iut = p_d3_boot

                st = stats[nn][tname]
                st["g2_d3"].append(g2_d3)
                st["p_chi2"].append(p_chi2)
                st["p_d3_boot"].append(p_d3_boot)
                st["p_iut"].append(p_iut)

    summary: Dict[str, Dict] = {}
    for nn in null_names:
        summary[nn] = {}
        print(f"=== {nn} ({n_reps} reps, N={n_seq}, L={L}, markov_buf=3) ===")
        for tname, offs in TRIADS:
            st = stats[nn][tname]
            g2_arr = np.asarray(st["g2_d3"], dtype=np.float64)
            p_chi_arr = np.asarray(st["p_chi2"], dtype=np.float64)
            p_boot_arr = np.asarray(st["p_d3_boot"], dtype=np.float64)
            p_iut_arr = np.asarray(st["p_iut"], dtype=np.float64)

            entry = {
                "offsets": list(offs),
                "mean_g2_d3": round(float(np.mean(g2_arr)), 2),
                "sd_g2_d3": round(float(np.std(g2_arr, ddof=1)), 2),
                "fpr_chi2_27_alpha05": round(float(np.mean(p_chi_arr < 0.05)), 4),
                "fpr_boot_d3_alpha05": round(float(np.mean(p_boot_arr <= 0.05)), 4),
                "fpr_iut_alpha05": round(float(np.mean(p_iut_arr <= 0.05)), 4),
                "n_fp_boot_d3": int(np.sum(p_boot_arr <= 0.05)),
                "n_fp_iut": int(np.sum(p_iut_arr <= 0.05)),
            }
            summary[nn][tname] = entry
            print(
                f"  {tname:24s} | mean_G2_D3={entry['mean_g2_d3']:5.2f} (sd={entry['sd_g2_d3']:4.2f}) | "
                f"FPR chi2={entry['fpr_chi2_27_alpha05']:.3f} | "
                f"boot_D3={entry['fpr_boot_d3_alpha05']:.3f} ({entry['n_fp_boot_d3']}/{n_reps}) | "
                f"IUT={entry['fpr_iut_alpha05']:.3f} ({entry['n_fp_iut']}/{n_reps})"
            )

    out = {
        "config": {
            "n_reps": n_reps,
            "n_seq": n_seq,
            "L": L,
            "c_parity": 1,
            "markov_buf": 3,
            "bulge_blur": 1,
            "max_stem_dist": 12,
            "n_boot": n_boot,
            "seed": 20260740,
        },
        "nulls": summary,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = RESULTS_DIR / "v03_triad_null_calibration.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

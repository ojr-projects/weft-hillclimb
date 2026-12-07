#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) Pass 3 — Fresh-Seed Order-3 Dense-O2 Leakage Calibration Check (T05-S18).

Runs n = 100 completely fresh, disjoint seeds (`950000..950099` for cohort simulation,
`951000..951099` for uncapped Order-3 bootstrap) under the untouched locked engine
(`engine_sha256 = 0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1`).

Writes:
  workspaces/05_weft_ribo/results/v06_ribo_o3_fresh_seed_check.json
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from scipy.stats import beta as beta_dist

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gateB_yeast_dev import RESULTS_DIR  # noqa: E402
from ribo_v02_harmonic_skat_gate import (  # noqa: E402
    engine_sha256,
    test_o3_triad_uncapped_o2,
)
from ribo_v05_synth_cal_pass2 import (  # noqa: E402
    simulate_dense_o2_leakage_cohort,
)


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Tuple[float, float]:
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return round(lo, 4), round(hi, 4)


def main() -> None:
    t0 = time.time()
    n_reps = 100
    sim_seed_start = 950000
    boot_seed_start = 951000
    c_harm, c_skat, c_omni = 0, 0, 0
    nuis_cols = []

    print("=== Track 05 Pass 3: Fresh-Seed Order-3 Dense-O2 Leakage Calibration (n=100) ===", flush=True)
    for r in range(n_reps):
        sim = simulate_dense_o2_leakage_cohort(
            np.random.default_rng(sim_seed_start + r),
            n_genes=240,
            gene_len=90,
            n_pairs_per_face=80,
            effect_sd=0.55,
            od_rho=0.04,
            acf_phi=0.65,
        )
        res = test_o3_triad_uncapped_o2(
            sim["X"], sim["kt"], sim["nt"],
            sim["gene_id"], sim["n_genes"],
            sim["gene_id"], sim["n_genes"],
            triad=(4, 5, 6),
            use_qb_cap=True,
            gene_clustered_boot=True,
            n_boot=250,
            min_cell_n=20,
            z2_thresh=3.0,
            seed=boot_seed_start + r,
        )
        c_harm += int(res["p_harm_64df"] <= 0.05)
        c_skat += int(res["p_skat_1df"] <= 0.05)
        c_omni += int(res["p_omnibus"] <= 0.05)
        nuis_cols.append(int(res["n_nuis_cols"]))
        if (r + 1) % 25 == 0:
            print(
                f"  [{r + 1}/{n_reps}] Harm64={c_harm}/{r + 1}, SKAT1={c_skat}/{r + 1}, "
                f"Omnibus={c_omni}/{r + 1} ({time.time() - t0:.1f}s)",
                flush=True,
            )

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "n_reps": n_reps,
        "sim_seed_range": [sim_seed_start, sim_seed_start + n_reps - 1],
        "boot_seed_range": [boot_seed_start, boot_seed_start + n_reps - 1],
        "params": {
            "n_genes": 240,
            "gene_len": 90,
            "n_pairs_per_face": 80,
            "effect_sd": 0.55,
            "od_rho": 0.04,
            "acf_phi": 0.65,
            "triad": [4, 5, 6],
            "n_boot": 250,
            "min_cell_n": 20,
            "z2_thresh": 3.0,
        },
        "mean_nuis_cols": round(float(np.mean(nuis_cols)), 1),
        "harm64": {"rej": c_harm, "rate": round(c_harm / n_reps, 4), "ci95": list(clopper_pearson_ci(c_harm, n_reps))},
        "skat1": {"rej": c_skat, "rate": round(c_skat / n_reps, 4), "ci95": list(clopper_pearson_ci(c_skat, n_reps))},
        "omnibus": {"rej": c_omni, "rate": round(c_omni / n_reps, 4), "ci95": list(clopper_pearson_ci(c_omni, n_reps))},
    }
    out_path = RESULTS_DIR / "v06_ribo_o3_fresh_seed_check.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

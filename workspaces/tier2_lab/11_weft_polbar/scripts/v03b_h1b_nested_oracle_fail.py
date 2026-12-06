#!/usr/bin/env python3
"""WEFT-PolBar (Track 11 / F01) Standalone Synthetic H1b Nested-Set Oracle-Fail Test (T11-S18).

Demonstrates empirically on purely synthetic hg19-Opp counts (ZERO real data, ZERO edits to locked
AUDIT 1/2 files) that the pre-registered H1b nested-set rule inside `v03b.paired_donor_bootstrap_purity`
fails zero-RC-odd labelled-signature admixtures calibrated to each H1b arm's contamination structure,
while passing genuine RC-odd interactions under the identical nested bin geometry.

Writes:
  workspaces/tier2_lab/11_weft_polbar/results/v03b_h1b_nested_oracle_fail.json
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Dict

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import numpy as np
from scipy.optimize import brentq

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import v01_polbar_gate_steps1to3 as stA  # noqa: E402
import v02_polbar_pole_pold1_and_bilateral as v02  # noqa: E402
import v03b_polbar_audit1_pass3 as v03b  # noqa: E402

RESULTS_DIR = stA.RESULTS_DIR
SCRATCH_DIR = stA.SCRATCH_DIR
OUT_JSON = RESULTS_DIR / "v03b_h1b_nested_oracle_fail.json"


def _norm_s(arr: np.ndarray) -> np.ndarray:
    s = arr.sum(axis=(1, 2), keepdims=True)
    return np.divide(arr, s, out=np.zeros_like(arr), where=s > 0)


def _calibrate_and_sample_arm(
    rng: np.random.Generator,
    opp_16: np.ndarray,
    arm_spec: Dict,
    family: str,
    n_reps: int = 16,
) -> Dict:
    p0 = _norm_s(opp_16)
    M = arm_spec["M"]
    n_p70 = arm_spec["n_per_donor_p70"]
    share95 = arm_spec["share95"]
    c95 = arm_spec["c95"]
    c70_95 = arm_spec["c70_95"]
    targ_norm = arm_spec["target_norm95"]

    rA = np.array([-0.8, -0.3, 0.2, 0.9], dtype=np.float64)
    cA = np.array([-0.8, 0.9, -0.3, 0.2], dtype=np.float64)
    ev_log = (v03b.X_EVEN @ np.array([0.30, -0.25, 0.20, 0.20, -0.15, 0.10]))[None, :].reshape(1, 4, 4)
    od_dir = (v03b.X_ODD @ np.array([0.45, -0.75, 0.35]))[None, :].reshape(1, 4, 4)

    def _build_pair(amp: float):
        if family == "mix_add_rceven_vs_flat":
            pt = _norm_s(p0 * np.exp(amp * (rA[None, :, None] + cA[None, None, :]) + ev_log))
            pc = p0
        elif family == "mix_opposite_additive":
            pt = _norm_s(p0 * np.exp(amp * (rA[None, :, None] + cA[None, None, :])))
            pc = _norm_s(p0 * np.exp(-amp * (rA[None, :, None] + cA[None, None, :])))
        elif family == "genuine_rcodd_plus_flat":
            pt = _norm_s(p0 * np.exp(0.5 * ev_log + amp * od_dir))
            pc = p0
        else:
            raise ValueError(family)
        p_95 = _norm_s((1.0 - c95) * pt + c95 * pc)
        p_low = _norm_s((1.0 - c70_95) * pt + c70_95 * pc)
        p_70 = _norm_s(share95 * p_95 + (1.0 - share95) * p_low)
        return p_95, p_low, p_70

    def _err(amp: float) -> float:
        p95, _, _ = _build_pair(amp)
        th95, _ = v02._fast_theta_odd_cond(opp_16, 1e6 * p95)
        return float(np.linalg.norm(th95)) - targ_norm

    amp_star = brentq(_err, 0.02, 4.5, xtol=1e-4)
    p95_pop, plow_pop, p70_pop = _build_pair(amp_star)
    th70_pop, _ = v02._fast_theta_odd_cond(opp_16, 1e6 * p70_pop)
    th95_pop, _ = v02._fast_theta_odd_cond(opp_16, 1e6 * p95_pop)
    u_ref_pop = th70_pop / max(float(np.linalg.norm(th70_pop)), 1e-12)
    exp_r_proj = float(u_ref_pop @ th95_pop) / max(float(u_ref_pop @ th70_pop), 1e-12)

    tri_w = opp_16.sum(axis=(1, 2))
    tri_w = tri_w / tri_w.sum()
    n95_d = int(round(n_p70 * share95))
    nlow_d = max(1, n_p70 - n95_d)

    r_vals = []
    pass_cnt = 0
    for r_i in range(n_reps):
        c95_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
        c70_d = np.zeros((M, 16, 4, 4), dtype=np.float64)
        for d in range(M):
            t95_cnt = rng.multinomial(n95_d, tri_w)
            tlo_cnt = rng.multinomial(nlow_d, tri_w)
            low_d = np.zeros((16, 4, 4), dtype=np.float64)
            for s in range(16):
                if t95_cnt[s] > 0:
                    c95_d[d, s] = rng.multinomial(int(t95_cnt[s]), p95_pop[s].ravel()).reshape(4, 4)
                if tlo_cnt[s] > 0:
                    low_d[s] = rng.multinomial(int(tlo_cnt[s]), plow_pop[s].ravel()).reshape(4, 4)
            c70_d[d] = c95_d[d] + low_d  # Exact nested superset on identical M donors

        res = v03b.paired_donor_bootstrap_purity(opp_16, c70_d, c95_d, u_ref_pop, n_boot=1000, seed=91000 + r_i)
        r_vals.append(res["R_proj_matched"])
        if res["alpha_proj_p95_matched"] > 0.0 and res["alpha_proj_p95_ci95"][0] > 0.0 and res["R_proj_matched"] >= 0.85:
            pass_cnt += 1

    return {
        "n_reps": n_reps,
        "expected_pop_R_proj": round(exp_r_proj, 4),
        "mean_R_proj_matched": round(float(np.mean(r_vals)), 4),
        "min_R_proj_matched": round(float(np.min(r_vals)), 4),
        "max_R_proj_matched": round(float(np.max(r_vals)), 4),
        "pass_count": pass_cnt,
        "pass_rate": f"{pass_cnt}/{n_reps}",
    }


def main() -> None:
    t0 = time.time()
    print("=== WEFT-PolBar Synthetic H1b Nested-Set Oracle-Fail Test (T11-S18) ===", flush=True)
    opp_cache = SCRATCH_DIR / "hg19_bilateral_opp_cache.npz"
    stA.verify_sha256(opp_cache, v03b.HG19_OPP_CACHE_SHA)
    opp = v02.build_hg19_bilateral_opp_tables()

    arm_specs = [
        {"name": "SBS17b T>G__p23", "opp_key": "p23_full", "pid": 1, "M": 28, "n_per_donor_p70": 6100, "share95": 0.63, "c95": 0.025, "c70_95": 0.140, "target_norm95": 0.698},
        {"name": "SBS7a C>T__m32", "opp_key": "m32_full", "pid": 0, "M": 25, "n_per_donor_p70": 57300, "share95": 0.37, "c95": 0.023, "c70_95": 0.172, "target_norm95": 0.180},
        {"name": "SBS13 C>G__p23", "opp_key": "p23_full", "pid": 0, "M": 10, "n_per_donor_p70": 2310, "share95": 0.93, "c95": 0.011, "c70_95": 0.107, "target_norm95": 0.411},
        {"name": "SBS2 C>T__p23", "opp_key": "p23_full", "pid": 0, "M": 6, "n_per_donor_p70": 4950, "share95": 0.94, "c95": 0.017, "c70_95": 0.140, "target_norm95": 0.188},
    ]

    rng = np.random.default_rng(2026120618)
    out = {}
    for spec in arm_specs:
        s0 = spec["pid"] * 16
        opp_16 = opp[spec["opp_key"]][s0: s0 + 16].astype(np.float64)
        fam_res = {}
        mix_pass = 0
        for fam in ("mix_add_rceven_vs_flat", "mix_opposite_additive", "genuine_rcodd_plus_flat"):
            fr = _calibrate_and_sample_arm(rng, opp_16, spec, fam, n_reps=16)
            fam_res[fam] = fr
            if fam.startswith("mix_"):
                mix_pass += fr["pass_count"]
        fam_res["mixture_pooled_pass_rate"] = f"{mix_pass}/32"
        out[spec["name"]] = fam_res
        print(
            f"  {spec['name']:18s} (share95={spec['share95']:.2f}): "
            f"mix1_R={fam_res['mix_add_rceven_vs_flat']['expected_pop_R_proj']:.3f}({fam_res['mix_add_rceven_vs_flat']['pass_rate']}) | "
            f"mix2_R={fam_res['mix_opposite_additive']['expected_pop_R_proj']:.3f}({fam_res['mix_opposite_additive']['pass_rate']}) | "
            f"mix_pool={fam_res['mixture_pooled_pass_rate']} | "
            f"genuine_R={fam_res['genuine_rcodd_plus_flat']['expected_pop_R_proj']:.3f}({fam_res['genuine_rcodd_plus_flat']['pass_rate']})",
            flush=True,
        )

    payload = {
        "track": "11_weft_polbar (v0.3b T11-S18 H1b nested-set synthetic oracle-fail)",
        "elapsed_sec": round(time.time() - t0, 2),
        "arms": out,
    }
    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"[DONE] Saved -> {OUT_JSON} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()

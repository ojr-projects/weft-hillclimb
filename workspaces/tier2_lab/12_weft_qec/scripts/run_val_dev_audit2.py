#!/usr/bin/env python3
"""
Pre-registered Confirmatory Split Runner for Track 12 (WEFT-QEC) AUDIT 2 (`T12-S4`).

Strict Vault Governance:
  - `--split dev` runs exclusively on sealed-safe `DEV` (`r50, r70`) and verifies
    numerical parity (< 1e-10) against `results/v05_willow_dev_unified.json`.
  - `--split val_dev` requires explicit `--confirm-audit1-go` authorization AND
    refuses before any fetch/disk read otherwise (`PermissionError`).
  - One-shot non-overwrite guard: refuses if `--split val_dev` output already exists.
  - Verifies SHA256 of `results/frozen_dev_manifest_v05.json` against frozen digest.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, Tuple

import numpy as np

SCRIPTS_DIR = Path(__file__).resolve().parent
TRACK_DIR = SCRIPTS_DIR.parent
RESULTS_DIR = TRACK_DIR / "results"
MANIFEST_PATH = RESULTS_DIR / "frozen_dev_manifest_v05.json"
DEV_UNIFIED_PATH = RESULTS_DIR / "v05_willow_dev_unified.json"

FROZEN_MANIFEST_SHA256 = "3668fe330500b7ee2069f1fc69a4db8a234a9ef0d83e5a652836bb915dca5163"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import vault_guard
import willow_io as wio
import v05_willow_dev_unified as v05_u


def _max_json_diff(a: Any, b: Any, prefix: str = "") -> Tuple[float, str]:
    """Recursively compute max numerical diff between two nested JSON structures."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a.keys()) != set(b.keys()):
            missing = set(a.keys()) ^ set(b.keys())
            return float("inf"), f"{prefix}:key_mismatch:{sorted(missing)}"
        worst, worst_k = 0.0, ""
        for k in a:
            d, dk = _max_json_diff(a[k], b[k], f"{prefix}.{k}")
            if d > worst:
                worst, worst_k = d, dk
        return worst, worst_k
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return float("inf"), f"{prefix}:len_mismatch:{len(a)}!={len(b)}"
        worst, worst_k = 0.0, ""
        for i, (xa, xb) in enumerate(zip(a, b)):
            d, dk = _max_json_diff(xa, xb, f"{prefix}[{i}]")
            if d > worst:
                worst, worst_k = d, dk
        return worst, worst_k
    if isinstance(a, bool) or isinstance(b, bool):
        return (0.0 if a == b else 1.0), prefix
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return float(abs(float(a) - float(b))), prefix
    return (0.0 if a == b else 1.0), prefix


def evaluate_preregistered_hypotheses(part2: Dict[str, Any]) -> Dict[str, Any]:
    """Evaluate frozen H1-H4 confirmatory decision criteria without dropping failing runs."""
    rounds = list(part2["rounds_evaluated"])
    rA = rounds[0]

    # H1: Burst quarantine & stratified null calibration
    burst_flags = {}
    for k, an in part2["burst_anatomies"].items():
        burst_flags[k] = {
            "frac_gt_2x_med": an["frac_gt_2x_med"],
            "quartile_drift_ratio": an["quartile_drift_ratio"],
            "regime": "BURST_ACTIVE" if float(an["frac_gt_2x_med"]) >= 0.005 else "CLEAN_OR_MILD",
        }

    def _o3_ctrl_check(per_run: Dict[str, Any]) -> Dict[str, Any]:
        means = [float(v["controls_200"]["strat_1s_w0"]["mean_g2"]) for v in per_run.values()]
        bonfs = [int(v["controls_200"]["strat_1s_w0"]["hits_bonf"]) for v in per_run.values()]
        max_mean = max(means)
        avg_mean = float(np.mean(means))
        tot_bonf = int(sum(bonfs))
        return {
            "n_runs": len(means),
            "avg_mean_g2": round(avg_mean, 4),
            "max_run_mean_g2": round(max_mean, 4),
            "total_bonf_hits": tot_bonf,
            "passed": bool((avg_mean <= 1.25) and (max_mean <= 1.40) and (tot_bonf <= 1)),
        }

    h1_d7_o3 = _o3_ctrl_check(part2["d7_order3"]["per_run"])
    h1_d5_o3 = _o3_ctrl_check(part2["d5_order3"]["per_run"])
    o4_means = [float(v["controls_100"]["strat_1s_w0"]["mean_g2"]) for v in part2["d7_order4"]["by_run"].values()]
    o4_bonfs = [int(v["controls_100"]["strat_1s_w0"]["hits_bonf"]) for v in part2["d7_order4"]["by_run"].values()]
    h1_d7_o4 = {
        "n_runs": len(o4_means),
        "avg_mean_g2": round(float(np.mean(o4_means)), 4),
        "max_run_mean_g2": round(max(o4_means), 4),
        "total_bonf_hits": int(sum(o4_bonfs)),
        "passed": bool(float(np.mean(o4_means)) <= 1.60),
    }
    h1_pass = bool(h1_d7_o3["passed"] and h1_d5_o3["passed"] and h1_d7_o4["passed"])

    # H2: Within-geometry & SI-residualized cross-basis replication across ALL rounds
    h2_failures = []
    for patch_k in ("d7_order3", "d5_order3"):
        cb = part2[patch_k]["cross_basis"]
        for rnd in rounds:
            rec = cb[rnd]
            for fam in ("B1_ClassI", "B2_ClassI"):
                if float(rec[fam]["weft_within_geom_r"]) < 0.90:
                    h2_failures.append(f"{patch_k}/{rnd}/{fam}/within_geom_r={rec[fam]['weft_within_geom_r']}")
                if float(rec[fam].get("weft_si_residual_r", 0.0)) < 0.90:
                    h2_failures.append(f"{patch_k}/{rnd}/{fam}/si_resid_r={rec[fam].get('weft_si_residual_r')}")
            for fam in ("B1_ClassII", "B2_ClassII"):
                if float(rec[fam]["weft_within_geom_r"]) < 0.70:
                    h2_failures.append(f"{patch_k}/{rnd}/{fam}/within_geom_r={rec[fam]['weft_within_geom_r']}")
    h2_pass = len(h2_failures) == 0

    # H3: R_{4/3} D1 vs B2 separation on primary round rA (X and Z)
    r43 = part2["r43_unified"]
    h3_checks = {}
    h3_pass = True
    for key in ("X_primary", "Z_primary"):
        sub = r43[key]
        ok = (
            float(sub["D1_mean"]) > 0.55
            and float(sub["B2_quads_mean"]) < 0.45
            and float(sub["diff_boot_ci95"][0]) > 0.20
        )
        h3_checks[key] = {
            "D1_mean": sub["D1_mean"],
            "B2_quads_mean": sub["B2_quads_mean"],
            "diff_boot_ci95": sub["diff_boot_ci95"],
            "passed": bool(ok),
        }
        if not ok:
            h3_pass = False

    # H4: Frozen Class II top-10 replication + persistent hotspots (stabs 0 & 26)
    c2_rep = part2["h4_class2_and_hotspots"]["class2_top10_rep"]
    c2_failures = []
    for rk, vals in c2_rep.items():
        if int(vals["n_same_sign"]) < 8 or int(vals["n_bonf_sig"]) < 5:
            c2_failures.append(f"{rk}:same={vals['n_same_sign']},bonf={vals['n_bonf_sig']}")
    hotspots = part2["h4_class2_and_hotspots"]["persistent_hotspots"]
    hs_summary = {}
    hs_pass = True
    for sid in ("0", "26"):
        runs_d = hotspots[sid]["runs"]
        frac_a1 = float(np.mean([1.0 if r["A1_sig_48"] else 0.0 for r in runs_d.values()]))
        hs_summary[sid] = {"frac_A1_sig_48": round(frac_a1, 4), "passed": bool(frac_a1 >= 0.75)}
        if frac_a1 < 0.75:
            hs_pass = False
    h4_pass = (len(c2_failures) == 0) and hs_pass

    overall = bool(h1_pass and h2_pass and h3_pass and h4_pass)
    return {
        "overall_go": overall,
        "primary_round": rA,
        "burst_regime_flags": burst_flags,
        "H1_null_calibration": {"passed": h1_pass, "d7_o3": h1_d7_o3, "d5_o3": h1_d5_o3, "d7_o4": h1_d7_o4},
        "H2_cross_basis_residuals": {"passed": h2_pass, "failures": h2_failures},
        "H3_r43_separation": {"passed": h3_pass, **h3_checks},
        "H4_class2_and_hotspots": {
            "passed": h4_pass,
            "class2_top10_failures": c2_failures,
            "persistent_hotspots_0_26": hs_summary,
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Frozen AUDIT 2 confirmatory split runner for Track 12 WEFT-QEC.")
    parser.add_argument("--split", required=True, choices=["dev", "val_dev"], help="Target split: dev or val_dev.")
    parser.add_argument(
        "--confirm-audit1-go",
        action="store_true",
        help="Required explicit Audit-1 GO confirmation before touching val_dev.",
    )
    parser.add_argument("--out", default="", help="Optional explicit output JSON path.")
    args = parser.parse_args()

    # Vault lock MUST fire before ANY fetch, file read, or directory creation for val_dev
    if args.split == "val_dev":
        vault_guard.assert_val_dev_unlocked("willow_val_dev_r90_to_r150", allow_val_dev=bool(args.confirm_audit1_go))
        if not args.confirm_audit1_go:
            raise PermissionError("AUDIT 1 GO confirmation (--confirm-audit1-go) is required for --split val_dev.")
        out_path = Path(args.out) if args.out else (RESULTS_DIR / "val_dev_audit2_results.json")
        if out_path.exists():
            raise FileExistsError(
                f"One-shot confirmatory guard: VAL_DEV output already exists at {out_path}. Never overwrite."
            )
    else:
        out_path = Path(args.out) if args.out else (RESULTS_DIR / "dev_dryrun_audit2_results.json")

    if not MANIFEST_PATH.exists():
        raise FileNotFoundError(f"Frozen manifest not found: {MANIFEST_PATH}")
    actual_sha = hashlib.sha256(MANIFEST_PATH.read_bytes()).hexdigest()
    if actual_sha != FROZEN_MANIFEST_SHA256:
        raise ValueError(
            f"Frozen manifest SHA256 mismatch!\n  expected: {FROZEN_MANIFEST_SHA256}\n  actual:   {actual_sha}"
        )
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))

    t0 = time.time()
    if args.split == "val_dev":
        print("=== FETCHING & UNSEALING WILLOW VAL_DEV (r90..r150) ===", flush=True)
        fetch_info = wio.fetch_willow_val_dev_runs(confirm_audit1_go=True)
        part2 = v05_u.evaluate_split_cohort(
            rounds=("r90", "r110", "r130", "r150"),
            rounds_d7_order4=("r90", "r110", "r130", "r150"),
            manifest=manifest,
            loader_fn=wio.load_willow_val_dev_run,
            loader_kwargs={"confirm_audit1_go": True},
        )
    else:
        fetch_info = {"mode": "local_dev_only"}
        print("=== DEV DRY-RUN PARITY CHECK (r50, r70) ===", flush=True)
        part2 = v05_u.evaluate_split_cohort(
            rounds=("r50", "r70"),
            rounds_d7_order4=("r50", "r70"),
            manifest=manifest,
            loader_fn=wio.load_willow_dev_run,
        )

    hyp = evaluate_preregistered_hypotheses(part2)
    parity_info: Dict[str, Any] = {}
    if args.split == "dev" and DEV_UNIFIED_PATH.exists():
        ref_p2 = json.loads(DEV_UNIFIED_PATH.read_text(encoding="utf-8"))["part2_dev_tomography"]
        max_diff, diff_key = _max_json_diff(part2, ref_p2, prefix="part2")
        parity_info = {
            "reference_path": str(DEV_UNIFIED_PATH),
            "max_abs_diff": max_diff,
            "worst_key": diff_key,
            "parity_pass_lt_1e10": bool(max_diff < 1e-10),
        }
        print(f"  DEV Parity vs v05_willow_dev_unified.json: max_diff={max_diff:.3e} ({diff_key})", flush=True)
        if not parity_info["parity_pass_lt_1e10"]:
            raise AssertionError(f"DEV dry-run parity failed: max_diff={max_diff} at {diff_key}")

    elapsed = round(time.time() - t0, 2)
    out = {
        "track": "12_weft_qec",
        "version": "v0.5",
        "split": args.split,
        "manifest_path": str(MANIFEST_PATH),
        "manifest_sha256": actual_sha,
        "elapsed_sec": elapsed,
        "fetch_info": fetch_info,
        "dev_parity": parity_info,
        "preregistered_hypotheses": hyp,
        "results": part2,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nDONE run_val_dev_audit2 --split {args.split} in {elapsed:.1f}s -> {out_path}", flush=True)
    print(f"  overall_go={hyp['overall_go']} | H1={hyp['H1_null_calibration']['passed']} H2={hyp['H2_cross_basis_residuals']['passed']} H3={hyp['H3_r43_separation']['passed']} H4={hyp['H4_class2_and_hotspots']['passed']}", flush=True)


if __name__ == "__main__":
    main()

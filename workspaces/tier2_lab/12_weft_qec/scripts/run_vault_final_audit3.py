#!/usr/bin/env python3
"""
Pre-registered Confirmatory Split Runner for Track 12 (WEFT-QEC) AUDIT 3 (`VAULT_FINAL`, Route 1).

Scope (`T12-S15`):
  - Route 1: H2 is permanently withdrawn post-VAL_DEV (cross-basis tables logged descriptively
    only); confirmatory scorecard binds on `overall_go = H1 and H3 and H4`.
  - `--split dev` runs exclusively on sealed-safe `DEV` (`r50, r70`) and verifies deterministic
    round-trip parity (< 1e-10) against `results/v05_willow_dev_unified.json`.
  - `--split vault_final` (`r170, r190, r210, r230, r250`) requires explicit
    `--confirm-audit3-preunseal-go`, forbids `--out`, refuses before any fetch/disk read
    otherwise (`PermissionError`), and checks non-overwrite of BOTH `vault_final_audit3_results.json`
    and `vault_final_audit3_sidecar.json`.
  - Verifies EVERY digest in `splits/LOCK_VAULT_FINAL_SHA256.txt` (11 files) and
    `FROZEN_MANIFEST_SHA256` at startup before reading any hardware data.
  - External vaults (`72Q`, `6804040`, `repetition`, `obs_flips_{predicted,actual}`) remain
    permanently blocked.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

SCRIPTS_DIR = Path(__file__).resolve().parent
TRACK_DIR = SCRIPTS_DIR.parent
REPO_ROOT = TRACK_DIR.parents[2]
RESULTS_DIR = TRACK_DIR / "results"
MANIFEST_PATH = RESULTS_DIR / "frozen_dev_manifest_v05.json"
DEV_UNIFIED_PATH = RESULTS_DIR / "v05_willow_dev_unified.json"
LOCK_FILE_PATH = TRACK_DIR / "splits" / "LOCK_VAULT_FINAL_SHA256.txt"

CANONICAL_VAULT_OUT = RESULTS_DIR / "vault_final_audit3_results.json"
CANONICAL_VAULT_SIDECAR = RESULTS_DIR / "vault_final_audit3_sidecar.json"
CHECKPOINT_ROOT = REPO_ROOT / "scratch" / "tier2_lab" / "12_weft_qec" / "runner_checkpoints"

FROZEN_MANIFEST_SHA256 = "7d897f9da4ac317912d829f288eb24d82bed912794ae24d781927b7134ddbfcf"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import vault_guard
import willow_io as wio
import v05_willow_dev_unified as v05_u

VAULT_FINAL_ROUNDS: Tuple[str, ...] = ("r170", "r190", "r210", "r230", "r250")
VAULT_FINAL_RUNS: List[Tuple[str, str, str]] = list(wio.TARGET_VAULT_FINAL_RUNS)
VAULT_FINAL_CACHE_DIR: Path = wio.WILLOW_VAULT_FINAL_DIR

REQUIRED_LOCKED_FILES = {
    "workspaces/tier2_lab/12_weft_qec/splits/SPLIT_PROTOCOL.md",
    "workspaces/tier2_lab/12_weft_qec/splits/VAULT_FINAL_PREREG.md",
    "workspaces/tier2_lab/12_weft_qec/scripts/vault_guard.py",
    "workspaces/tier2_lab/12_weft_qec/scripts/willow_io.py",
    "workspaces/tier2_lab/12_weft_qec/scripts/weft_qec_core.py",
    "workspaces/tier2_lab/12_weft_qec/scripts/v02_willow_dev_probe.py",
    "workspaces/tier2_lab/12_weft_qec/scripts/v03_willow_hyperedge_tomography.py",
    "workspaces/tier2_lab/12_weft_qec/scripts/v04_willow_audit_polish.py",
    "workspaces/tier2_lab/12_weft_qec/scripts/v05_willow_dev_unified.py",
    "workspaces/tier2_lab/12_weft_qec/scripts/run_vault_final_audit3.py",
    "workspaces/tier2_lab/12_weft_qec/results/frozen_dev_manifest_v05.json",
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_all_locked_digests(lock_path: Path = LOCK_FILE_PATH) -> Dict[str, Any]:
    """Verify every SHA256 digest in LOCK_VAULT_FINAL_SHA256.txt and enforce 11-file coverage."""
    if not lock_path.exists():
        raise FileNotFoundError(f"Lock file missing: {lock_path}")
    parsed: Dict[str, str] = {}
    for ln in lock_path.read_text(encoding="utf-8").splitlines():
        s = ln.strip()
        if not s:
            continue
        digest, rel_path = s.split(None, 1)
        rel_path = rel_path.strip()
        if len(digest) != 64:
            raise ValueError(f"Malformed SHA256 line in {lock_path}: {ln}")
        parsed[rel_path] = digest
    missing_coverage = sorted(REQUIRED_LOCKED_FILES - set(parsed.keys()))
    if missing_coverage:
        raise ValueError(f"{lock_path.name} missing required locked files: {missing_coverage}")
    for rel_path, expected_sha in parsed.items():
        fp = REPO_ROOT / rel_path
        if not fp.exists():
            raise FileNotFoundError(f"Locked file missing on disk: {fp}")
        actual_sha = _sha256_file(fp)
        if actual_sha != expected_sha:
            raise ValueError(
                f"Lock digest mismatch for {rel_path}!\n  expected: {expected_sha}\n  actual:   {actual_sha}"
            )
    return {
        "lock_path": str(lock_path),
        "n_locked_files": len(parsed),
        "all_ok": True,
        "digests": parsed,
    }


def _get_git_provenance() -> Dict[str, Any]:
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True
        ).strip()
        dirty_txt = subprocess.check_output(
            ["git", "status", "--porcelain", "--", str(TRACK_DIR)],
            cwd=REPO_ROOT,
            text=True,
        ).strip()
        return {"git_commit": commit, "git_track12_dirty": bool(dirty_txt)}
    except Exception as exc:
        return {"git_commit": None, "git_track12_dirty": None, "git_error": str(exc)}


def _atomic_write_json(dest_path: Path, payload: Dict[str, Any]) -> None:
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dest_path.with_name(f".{dest_path.name}.tmp")
    text = json.dumps(payload, indent=2, allow_nan=False)
    tmp_path.write_text(text, encoding="utf-8")
    tmp_path.replace(dest_path)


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


def evaluate_vault_final_hypotheses(
    part2: Dict[str, Any],
    manifest: Optional[Dict[str, Any]] = None,
    sidecar: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Evaluate pre-registered Route 1 confirmatory criteria (H1, H3, H4; H2 withdrawn post-VAL_DEV)."""
    rounds = list(part2["rounds_evaluated"])
    rA = rounds[0]  # r170 on VAULT_FINAL, r50 on DEV

    burst_flags: Dict[str, Dict[str, Any]] = {}
    for k, an in part2["burst_anatomies"].items():
        burst_flags[k] = {
            "frac_gt_2x_med": an["frac_gt_2x_med"],
            "quartile_drift_ratio": an["quartile_drift_ratio"],
            "regime": "BURST_ACTIVE" if float(an["frac_gt_2x_med"]) >= 0.005 else "CLEAN_OR_MILD",
        }

    def _o3_ctrl_check(patch_name: str, spec_key: str, per_run: Dict[str, Any]) -> Dict[str, Any]:
        clean_means: List[float] = []
        burst_means: List[float] = []
        burst_rks: List[str] = []
        all_means: List[float] = []
        bonfs: List[int] = []
        for rk, v in per_run.items():
            mg2 = float(v["controls_200"]["strat_1s_w0"]["mean_g2"])
            all_means.append(mg2)
            bonfs.append(int(v["controls_200"]["strat_1s_w0"]["hits_bonf"]))
            if burst_flags[f"{patch_name}/{rk}"]["regime"] == "BURST_ACTIVE":
                burst_means.append(mg2)
                burst_rks.append(rk)
            else:
                clean_means.append(mg2)

        tot_bonf = int(sum(bonfs))
        clean_ok = True
        if clean_means:
            clean_ok = (float(np.mean(clean_means)) <= 1.25) and (max(clean_means) <= 1.40)

        burst_ok = True
        pooled_burst_q999: Optional[float] = None
        n_pooled_burst_tests = 0
        if burst_means:
            burst_ok = max(burst_means) <= 2.00
            if sidecar is not None and manifest is not None:
                ctrl_idx = [
                    i
                    for i, m in enumerate(manifest[spec_key]["motifs"])
                    if m["family"] == "C_distant_ctrl"
                ]
                pooled_arr = np.concatenate([
                    np.asarray(sidecar["order3_per_motif"][patch_name][rk]["strat_1s_w0"]["g2"], dtype=np.float64)[ctrl_idx]
                    for rk in burst_rks
                ])
                n_pooled_burst_tests = int(pooled_arr.size)
                pooled_burst_q999 = round(float(np.quantile(pooled_arr, 0.999)), 3)
                if n_pooled_burst_tests >= 1000:
                    burst_ok = burst_ok and (pooled_burst_q999 <= 12.8)

        return {
            "n_runs": len(all_means),
            "n_clean_runs": len(clean_means),
            "n_burst_active_runs": len(burst_means),
            "avg_mean_g2_all": round(float(np.mean(all_means)), 4),
            "avg_mean_g2_clean": round(float(np.mean(clean_means)), 4) if clean_means else None,
            "max_run_mean_g2_clean": round(max(clean_means), 4) if clean_means else None,
            "max_run_mean_g2_burst": round(max(burst_means), 4) if burst_means else None,
            "n_pooled_burst_tests": n_pooled_burst_tests,
            "pooled_burst_emp_q999": pooled_burst_q999,
            "total_bonf_hits": tot_bonf,
            "passed": bool((tot_bonf <= 1) and clean_ok and burst_ok),
        }

    h1_d7_o3 = _o3_ctrl_check("d7_at_q6_7", "d7_spec", part2["d7_order3"]["per_run"])
    h1_d5_o3 = _o3_ctrl_check("d5_at_q4_7", "d5_spec", part2["d5_order3"]["per_run"])

    # H1 Order-4: tightened inflation bound requiring avg_mean_g2 <= 1.60 AND excess/W <= 0.040 AND |w4_hat| <= 1.5e-5
    o4_by_run = part2["d7_order4"]["by_run"]
    o4_means = [float(v["controls_100"]["strat_1s_w0"]["mean_g2"]) for v in o4_by_run.values()]
    o4_wins = [int(v["n_windows"]) for v in o4_by_run.values()]
    o4_bonfs = [int(v["controls_100"]["strat_1s_w0"]["hits_bonf"]) for v in o4_by_run.values()]
    o4_abs_w4 = [abs(float(v["controls_100"]["strat_1s_w0"]["mean_w4_hat"])) for v in o4_by_run.values()]
    avg_o4_mean = float(np.mean(o4_means))
    mean_o4_W = float(np.mean(o4_wins))
    o4_excess_per_w = float((avg_o4_mean - 1.0) / mean_o4_W)
    max_abs_w4_hat = float(max(o4_abs_w4))
    h1_d7_o4_inflation_bound = {
        "note": "Tightened inflation bound (NOT nominal chi2_1 calibration): requires avg_mean_g2 <= 1.60, excess/W <= 0.040, max|w4_hat| <= 1.5e-5.",
        "n_runs": len(o4_means),
        "avg_mean_g2": round(avg_o4_mean, 4),
        "mean_n_windows": round(mean_o4_W, 2),
        "excess_mean_g2_per_window": round(o4_excess_per_w, 6),
        "max_run_abs_mean_w4_hat": round(max_abs_w4_hat, 8),
        "max_run_mean_g2": round(max(o4_means), 4),
        "total_bonf_hits": int(sum(o4_bonfs)),
        "passed": bool((avg_o4_mean <= 1.60) and (o4_excess_per_w <= 0.040) and (max_abs_w4_hat <= 1.5e-5)),
    }
    h1_pass = bool(h1_d7_o3["passed"] and h1_d5_o3["passed"] and h1_d7_o4_inflation_bound["passed"])

    # H2: Route 1 — withdrawn post-VAL_DEV (failed in 3 of 4 d7 Class I rounds); logged descriptively only
    h2_descriptive = {
        "status": "WITHDRAWN_POST_VAL_DEV_DESCRIPTIVE_ONLY",
        "confirmatory_gated": False,
        "note": "Pre-registered H2 failed on VAL_DEV (d7 Class I in r90, r130, r150); cross-basis correlations remain logged descriptively.",
    }

    # H3: R_{4/3} D1 vs B2 separation on primary round rA (r170 on VAULT_FINAL; X and Z)
    r43 = part2["r43_unified"]
    h3_checks: Dict[str, Any] = {}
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
            "D1_boot_mean": sub.get("D1_boot_mean"),
            "B2_quads_mean": sub["B2_quads_mean"],
            "B2_quads_boot_mean": sub.get("B2_quads_boot_mean"),
            "diff_boot_ci95": sub["diff_boot_ci95"],
            "passed": bool(ok),
        }
        if not ok:
            h3_pass = False

    # H4: Frozen Class II top-10 replication + persistent hotspots (stabs 0 & 26)
    c2_rep = part2["h4_class2_and_hotspots"]["class2_top10_rep"]
    c2_failures: List[str] = []
    for rk, vals in c2_rep.items():
        if int(vals["n_same_sign"]) < 8 or int(vals["n_bonf_sig"]) < 5:
            c2_failures.append(f"{rk}:same={vals['n_same_sign']},bonf={vals['n_bonf_sig']}")
    hotspots = part2["h4_class2_and_hotspots"]["persistent_hotspots"]
    hs_summary: Dict[str, Any] = {}
    hs_pass = True
    for sid in ("0", "26"):
        runs_d = hotspots[sid]["runs"]
        frac_a1 = float(np.mean([1.0 if r["A1_sig_48"] else 0.0 for r in runs_d.values()]))
        hs_summary[sid] = {"frac_A1_sig_48": round(frac_a1, 4), "passed": bool(frac_a1 >= 0.75)}
        if frac_a1 < 0.75:
            hs_pass = False
    h4_pass = (len(c2_failures) == 0) and hs_pass

    overall = bool(h1_pass and h3_pass and h4_pass)
    return {
        "overall_go": overall,
        "confirmatory_family": ["H1", "H3", "H4"],
        "primary_round": rA,
        "burst_regime_flags": burst_flags,
        "H1_null_calibration": {
            "passed": h1_pass,
            "d7_o3": h1_d7_o3,
            "d5_o3": h1_d5_o3,
            "d7_o4_inflation_bound": h1_d7_o4_inflation_bound,
        },
        "H2_cross_basis_descriptive_only": h2_descriptive,
        "H3_r43_separation": {"passed": h3_pass, **h3_checks},
        "H4_class2_and_hotspots": {
            "passed": h4_pass,
            "class2_top10_failures": c2_failures,
            "persistent_hotspots_0_26": hs_summary,
        },
    }


def main(argv: Optional[Sequence[str]] = None) -> None:
    parser = argparse.ArgumentParser(description="Frozen AUDIT 3 confirmatory VAULT_FINAL runner for Track 12 WEFT-QEC (Route 1).")
    parser.add_argument("--split", required=True, choices=["dev", "vault_final"], help="Target split: dev or vault_final.")
    parser.add_argument(
        "--confirm-audit3-preunseal-go",
        action="store_true",
        help="Required explicit AUDIT 3 Pre-Unseal GO confirmation before touching vault_final.",
    )
    parser.add_argument("--out", default="", help="Optional explicit output JSON path (permitted ONLY for --split dev).")
    args = parser.parse_args(list(argv) if argv is not None else None)

    # 1. Vault lock MUST fire before ANY fetch, lock check, or disk read for vault_final
    if args.split == "vault_final":
        vault_guard.assert_vault_final_unlocked(
            "willow_vault_final_r170_to_r250",
            allow_vault_final=bool(args.confirm_audit3_preunseal_go),
        )
        if not args.confirm_audit3_preunseal_go:
            raise PermissionError(
                "AUDIT 3 Pre-Unseal GO confirmation (--confirm-audit3-preunseal-go) is required for --split vault_final."
            )
        if args.out:
            raise ValueError("--out is prohibited for --split vault_final; canonical output path is enforced.")
        out_path = CANONICAL_VAULT_OUT
        sidecar_path = CANONICAL_VAULT_SIDECAR
        if out_path.exists() or sidecar_path.exists():
            raise FileExistsError(
                f"One-shot confirmatory guard: VAULT_FINAL output already exists ({out_path} / {sidecar_path}). Never overwrite."
            )
        ckpt_dir = CHECKPOINT_ROOT / "vault_final"
    else:
        out_path = Path(args.out) if args.out else (RESULTS_DIR / "dev_dryrun_audit3_results.json")
        sidecar_path = out_path.with_name(f"{out_path.stem}_sidecar.json")
        ckpt_dir = (
            CHECKPOINT_ROOT / "dev_audit3"
            if out_path.parent.resolve() == RESULTS_DIR.resolve()
            else out_path.parent / f".{out_path.stem}_checkpoints"
        )

    # 2. Startup full 11-file lock verification + manifest SHA256 verification + git provenance
    lock_info = verify_all_locked_digests(LOCK_FILE_PATH)
    if not MANIFEST_PATH.exists():
        raise FileNotFoundError(f"Frozen manifest not found: {MANIFEST_PATH}")
    actual_sha = _sha256_file(MANIFEST_PATH)
    if actual_sha != FROZEN_MANIFEST_SHA256:
        raise ValueError(
            f"Frozen manifest SHA256 mismatch!\n  expected: {FROZEN_MANIFEST_SHA256}\n  actual:   {actual_sha}"
        )
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    git_prov = _get_git_provenance()

    t0 = time.time()
    part2: Optional[Dict[str, Any]] = None
    sidecar: Optional[Dict[str, Any]] = None
    hyp: Optional[Dict[str, Any]] = None
    fetch_info: Dict[str, Any] = {}
    size_check: Dict[str, Any] = {}

    try:
        if args.split == "vault_final":
            print("=== FETCHING & UNSEALING WILLOW VAULT_FINAL (r170..r250) ===", flush=True)
            run_dirs = wio.fetch_willow_vault_final_runs(
                runs=VAULT_FINAL_RUNS,
                cache_dir=VAULT_FINAL_CACHE_DIR,
                confirm_audit3_preunseal_go=True,
            )
            fetch_info = {"mode": "vault_final_fetch", "run_dirs": [str(p) for p in run_dirs]}
            size_check = wio.verify_run_file_sizes(
                runs=VAULT_FINAL_RUNS,
                cache_dir=VAULT_FINAL_CACHE_DIR,
                allow_vault_final=(VAULT_FINAL_CACHE_DIR == wio.WILLOW_VAULT_FINAL_DIR),
            )
            part2, sidecar = v05_u.evaluate_split_cohort(
                rounds=VAULT_FINAL_ROUNDS,
                rounds_d7_order4=VAULT_FINAL_ROUNDS,
                manifest=manifest,
                loader_fn=wio.load_willow_vault_final_run,
                loader_kwargs={"cache_dir": VAULT_FINAL_CACHE_DIR, "confirm_audit3_preunseal_go": True},
                checkpoint_dir=ckpt_dir,
                return_sidecar=True,
            )
        else:
            fetch_info = {"mode": "local_dev_only"}
            size_check = wio.verify_run_file_sizes(
                runs=wio.TARGET_DEV_RUNS,
                cache_dir=wio.WILLOW_DEV_DIR,
                allow_val_dev=False,
                allow_vault_final=False,
            )
            print("=== DEV DETERMINISTIC ROUND-TRIP CHECK FOR AUDIT 3 RUNNER (r50, r70) ===", flush=True)
            part2, sidecar = v05_u.evaluate_split_cohort(
                rounds=("r50", "r70"),
                rounds_d7_order4=("r50", "r70"),
                manifest=manifest,
                loader_fn=wio.load_willow_dev_run,
                checkpoint_dir=ckpt_dir,
                return_sidecar=True,
            )

        hyp = evaluate_vault_final_hypotheses(part2, manifest=manifest, sidecar=sidecar)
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
                raise AssertionError(f"DEV round-trip parity failed: max_diff={max_diff} at {diff_key}")

        _atomic_write_json(sidecar_path, sidecar)
        sidecar_sha256 = _sha256_file(sidecar_path)

        elapsed = round(time.time() - t0, 2)
        out = {
            "track": "12_weft_qec",
            "version": "v0.5",
            "route": "Route_1_H1_H3_H4_confirmatory_H2_withdrawn",
            "split": args.split,
            "git_provenance": git_prov,
            "lock_sha256_verified": bool(lock_info["all_ok"]),
            "n_locked_files": int(lock_info["n_locked_files"]),
            "manifest_path": str(MANIFEST_PATH),
            "manifest_sha256": actual_sha,
            "sidecar_path": str(sidecar_path),
            "sidecar_sha256": sidecar_sha256,
            "file_size_verification": {
                "n_files_verified": size_check["n_files_verified"],
                "all_sizes_match": size_check["all_sizes_match"],
            },
            "elapsed_sec": elapsed,
            "fetch_info": fetch_info,
            "dev_parity": parity_info,
            "preregistered_hypotheses": hyp,
            "results": part2,
        }
        _atomic_write_json(out_path, out)
    except Exception as exc:
        emergency_path = CHECKPOINT_ROOT / f"emergency_{args.split}_recovery.json"
        emergency_payload = {
            "error": repr(exc),
            "split": args.split,
            "git_provenance": git_prov,
            "fetch_info": fetch_info,
            "size_check": size_check,
            "hypotheses": hyp,
            "results": part2,
        }
        emergency_path.parent.mkdir(parents=True, exist_ok=True)
        emergency_path.write_text(json.dumps(emergency_payload, indent=2, default=str), encoding="utf-8")
        raise

    print(f"\nDONE run_vault_final_audit3 --split {args.split} in {elapsed:.1f}s -> {out_path} (sidecar {sidecar_path.name})", flush=True)
    print(f"  overall_go={hyp['overall_go']} | H1={hyp['H1_null_calibration']['passed']} H2={hyp['H2_cross_basis_descriptive_only']['status']} H3={hyp['H3_r43_separation']['passed']} H4={hyp['H4_class2_and_hotspots']['passed']}", flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
End-to-End Test of `run_val_dev_audit2.py` `--split val_dev` Branch on DEV Data (`T12-S11`).

Verifies WITHOUT touching or downloading any held-out VAL_DEV data:
  1. Negative guard tests: missing `--confirm-audit1-go` (PermissionError), `--out` override (ValueError),
     and existing canonical output/sidecar (FileExistsError).
  2. Full execution of `run_val_dev_audit2.main(["--split", "val_dev", "--confirm-audit1-go"])`
     redirected to DEV cache (`r50, r70`), returning real `List[Path]` objects from
     `fetch_willow_val_dev_runs` through atomic JSON serialization of both main output and sidecar.
  3. Exact schema, SHA256 lock verification (`11/11`), sidecar completeness, and `0.0` parity vs DEV baseline.
"""

from __future__ import annotations

import hashlib
import json
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

SCRIPTS_DIR = Path(__file__).resolve().parent
TRACK_DIR = SCRIPTS_DIR.parent
RESULTS_DIR = TRACK_DIR / "results"
E2E_OUT_PATH = RESULTS_DIR / "v05_val_dev_branch_e2e_test.json"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import run_val_dev_audit2 as runner
import willow_io as wio


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    neg_tests: Dict[str, str] = {}

    # 1. Negative test A: missing --confirm-audit1-go raises PermissionError
    try:
        runner.main(["--split", "val_dev"])
        raise AssertionError("Expected PermissionError without --confirm-audit1-go")
    except PermissionError as exc:
        neg_tests["missing_flag_permission_error"] = str(exc)

    # 2. Negative test B: --out with --split val_dev raises ValueError
    try:
        runner.main(["--split", "val_dev", "--confirm-audit1-go", "--out", "/tmp/illegal_out.json"])
        raise AssertionError("Expected ValueError with --out on --split val_dev")
    except ValueError as exc:
        neg_tests["out_override_value_error"] = str(exc)

    with tempfile.TemporaryDirectory(prefix="weft_qec_e2e_") as tmp_dir_s:
        tmp_dir = Path(tmp_dir_s)
        tmp_out = tmp_dir / "val_dev_e2e_out.json"
        tmp_sidecar = tmp_dir / "val_dev_e2e_sidecar.json"

        orig_vals = (
            runner.VAL_DEV_ROUNDS,
            runner.VAL_DEV_RUNS,
            runner.VAL_DEV_CACHE_DIR,
            runner.CANONICAL_VAL_DEV_OUT,
            runner.CANONICAL_VAL_DEV_SIDECAR,
            runner.CHECKPOINT_ROOT,
            wio.fetch_willow_val_dev_runs,
            wio.load_willow_val_dev_run,
        )
        try:
            runner.CHECKPOINT_ROOT = tmp_dir / "runner_checkpoints"
            # 3. Negative test C: existing canonical output or sidecar raises FileExistsError
            tmp_out.write_text("{}", encoding="utf-8")
            runner.CANONICAL_VAL_DEV_OUT = tmp_out
            runner.CANONICAL_VAL_DEV_SIDECAR = tmp_sidecar
            try:
                runner.main(["--split", "val_dev", "--confirm-audit1-go"])
                raise AssertionError("Expected FileExistsError when output already exists")
            except FileExistsError as exc:
                neg_tests["existing_out_file_exists_error"] = str(exc)
            tmp_out.unlink()

            tmp_sidecar.write_text("{}", encoding="utf-8")
            try:
                runner.main(["--split", "val_dev", "--confirm-audit1-go"])
                raise AssertionError("Expected FileExistsError when sidecar already exists")
            except FileExistsError as exc:
                neg_tests["existing_sidecar_file_exists_error"] = str(exc)
            tmp_sidecar.unlink()

            # 3b. Synthetic VAL_DEV loader check (verifies allow_val_dev=True inside load_willow_val_dev_run)
            import numpy as np
            syn_root = tmp_dir / "willow_val_dev"
            syn_rdir = syn_root / "d7_at_q6_7" / "X" / "r90"
            syn_dem_dir = syn_rdir / "decoding_results" / "correlated_matching_decoder_with_rl_optimized_prior"
            syn_dem_dir.mkdir(parents=True)
            (syn_rdir / "metadata.json").write_text(json.dumps({"shots": 4}), encoding="utf-8")
            (syn_rdir / "circuit_ideal.stim").write_text("# synthetic\n", encoding="utf-8")
            (syn_dem_dir / "error_model.dem").write_text(
                "detector(0, 0, 1) D0\ndetector(2, 0, 1) D1\nerror(0.01) D0 D1\n", encoding="utf-8"
            )
            np.packbits(np.zeros((4, 2), dtype=np.uint8), axis=1, bitorder="little").tofile(syn_rdir / "detection_events.b8")
            try:
                wio.load_willow_val_dev_run("d7_at_q6_7", "X", "r90", cache_dir=syn_root, confirm_audit1_go=False)
                raise AssertionError("Expected PermissionError without confirm_audit1_go")
            except PermissionError as exc:
                neg_tests["val_dev_loader_sealed_permission_error"] = str(exc)
            syn_loaded = wio.load_willow_val_dev_run("d7_at_q6_7", "X", "r90", cache_dir=syn_root, confirm_audit1_go=True)
            assert syn_loaded["n_det"] == 2 and syn_loaded["n_shots"] == 4 and syn_loaded["Z_hw"].shape == (4, 2)

            # 4. Full val_dev branch execution pointed at local DEV cache (Path list returned!)
            runner.VAL_DEV_ROUNDS = ("r50", "r70")
            runner.VAL_DEV_RUNS = list(wio.TARGET_DEV_RUNS)
            runner.VAL_DEV_CACHE_DIR = wio.WILLOW_DEV_DIR

            def _mock_fetch_dev_paths(
                runs=wio.TARGET_DEV_RUNS, cache_dir=wio.WILLOW_DEV_DIR, confirm_audit1_go: bool = False
            ) -> List[Path]:
                assert confirm_audit1_go is True
                return [cache_dir / p / b / r for p, b, r in runs]

            def _mock_load_dev_via_valdev(
                patch: str, basis: str, rnd: str, prior: str = "rl_optimized",
                cache_dir: Path = wio.WILLOW_DEV_DIR, confirm_audit1_go: bool = False
            ) -> Dict[str, object]:
                assert confirm_audit1_go is True
                return wio.load_willow_dev_run(patch, basis, rnd, prior=prior, cache_dir=cache_dir)

            wio.fetch_willow_val_dev_runs = _mock_fetch_dev_paths  # type: ignore[assignment]
            wio.load_willow_val_dev_run = _mock_load_dev_via_valdev  # type: ignore[assignment]

            runner.main(["--split", "val_dev", "--confirm-audit1-go"])

            assert tmp_out.exists() and tmp_sidecar.exists(), "Expected both main output and sidecar JSONs"
            out_data = json.loads(tmp_out.read_text(encoding="utf-8"))
            sidecar_data = json.loads(tmp_sidecar.read_text(encoding="utf-8"))
            assert out_data["lock_sha256_verified"] is True
            assert out_data["n_locked_files"] == 11
            assert out_data["sidecar_sha256"] == _sha256_file(tmp_sidecar)
            assert isinstance(out_data["fetch_info"]["run_dirs"], list)
            assert len(out_data["fetch_info"]["run_dirs"]) == 8
            assert all(isinstance(x, str) for x in out_data["fetch_info"]["run_dirs"])
            assert out_data["file_size_verification"]["n_files_verified"] == 40
            assert out_data["file_size_verification"]["all_sizes_match"] is True
            assert out_data["preregistered_hypotheses"]["overall_go"] is True

            ref_dev = json.loads((RESULTS_DIR / "v05_willow_dev_unified.json").read_text(encoding="utf-8"))["part2_dev_tomography"]
            max_diff, diff_k = runner._max_json_diff(out_data["results"], ref_dev, prefix="valdev_e2e")
            assert max_diff < 1e-10, f"E2E DEV parity mismatch: {max_diff} at {diff_k}"

            # Check full per-motif/per-quad/bootstrap sidecar structure
            assert len(sidecar_data["order3_per_motif"]["d7_at_q6_7"]["X/r50"]["strat_1s_w0"]["g2"]) == 1236
            assert len(sidecar_data["order3_per_motif"]["d5_at_q4_7"]["X/r50"]["strat_1s_w0"]["g2"]) == 632
            assert len(sidecar_data["order4_per_quad"]["X/r50"]["strat_1s_w0"]["g2"]) == 275
            assert len(sidecar_data["r43_bootstrap_replicates"]["X_primary"]["d1_boots"]) == 200
            assert len(sidecar_data["r43_bootstrap_replicates"]["Z_primary"]["d1_boots"]) == 200

            summary = {
                "passed": True,
                "negative_guard_tests": neg_tests,
                "lock_sha256_verified": out_data["lock_sha256_verified"],
                "n_locked_files": out_data["n_locked_files"],
                "fetch_run_dirs_count": len(out_data["fetch_info"]["run_dirs"]),
                "file_size_verified_count": out_data["file_size_verification"]["n_files_verified"],
                "max_diff_vs_dev_unified": max_diff,
                "overall_go": out_data["preregistered_hypotheses"]["overall_go"],
                "sidecar_sha256_verified": True,
                "sidecar_sizes": {
                    "d7_o3_motifs": len(sidecar_data["order3_per_motif"]["d7_at_q6_7"]["X/r50"]["strat_1s_w0"]["g2"]),
                    "d5_o3_motifs": len(sidecar_data["order3_per_motif"]["d5_at_q4_7"]["X/r50"]["strat_1s_w0"]["g2"]),
                    "d7_o4_quads": len(sidecar_data["order4_per_quad"]["X/r50"]["strat_1s_w0"]["g2"]),
                    "r43_boot_reps": len(sidecar_data["r43_bootstrap_replicates"]["X_primary"]["d1_boots"]),
                },
            }
            E2E_OUT_PATH.write_text(json.dumps(summary, indent=2), encoding="utf-8")
            print("VAL_DEV_BRANCH_E2E_TEST PASSED:", json.dumps(summary))
        finally:
            (
                runner.VAL_DEV_ROUNDS,
                runner.VAL_DEV_RUNS,
                runner.VAL_DEV_CACHE_DIR,
                runner.CANONICAL_VAL_DEV_OUT,
                runner.CANONICAL_VAL_DEV_SIDECAR,
                runner.CHECKPOINT_ROOT,
                wio.fetch_willow_val_dev_runs,
                wio.load_willow_val_dev_run,
            ) = orig_vals


if __name__ == "__main__":
    main()

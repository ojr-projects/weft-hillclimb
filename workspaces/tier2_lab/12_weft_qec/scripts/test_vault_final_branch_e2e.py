#!/usr/bin/env python3
"""
End-to-End Test of `run_vault_final_audit3.py` `--split vault_final` Branch on DEV Data (`T12-S15`).

Verifies WITHOUT touching or downloading any held-out VAULT_FINAL data:
  1. Negative & seal guard tests: missing `--confirm-audit3-preunseal-go` (`PermissionError`),
     `--out` override (`ValueError`), existing canonical output & sidecar (`FileExistsError`),
     real `load_willow_vault_final_run()` on synthetic temp `willow_vault_final/d7_at_q6_7/X/r170`
     (`confirm_audit3_preunseal_go=False` -> `PermissionError`, `True` -> loads cleanly), and
     permanent external vault seal (`72Q`, `6804040`, `repetition`, `obs_flips_*`).
  2. Full execution of `run_vault_final_audit3.main(["--split", "vault_final", "--confirm-audit3-preunseal-go"])`
     redirected to DEV cache (`r50, r70`), returning real `List[Path]` objects through atomic JSON
     serialization of both main output and sidecar (`11/11` lock check, `40/40` file sizes, `0.0` parity,
     and Route 1 `overall_go = H1 ∧ H3 ∧ H4 = True`).
"""

from __future__ import annotations

import hashlib
import json
import sys
import tempfile
from pathlib import Path
from typing import Dict, List

SCRIPTS_DIR = Path(__file__).resolve().parent
TRACK_DIR = SCRIPTS_DIR.parent
RESULTS_DIR = TRACK_DIR / "results"
E2E_OUT_PATH = RESULTS_DIR / "v05_vault_final_branch_e2e_test.json"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import run_vault_final_audit3 as runner
import vault_guard
import willow_io as wio


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    neg_tests: Dict[str, str] = {}

    # 1. Missing --confirm-audit3-preunseal-go -> PermissionError
    try:
        runner.main(["--split", "vault_final"])
        raise AssertionError("Expected PermissionError without --confirm-audit3-preunseal-go")
    except PermissionError as exc:
        neg_tests["missing_flag_permission_error"] = str(exc)

    # 2. --out with --split vault_final -> ValueError
    try:
        runner.main(["--split", "vault_final", "--confirm-audit3-preunseal-go", "--out", "/tmp/illegal.json"])
        raise AssertionError("Expected ValueError with --out on --split vault_final")
    except ValueError as exc:
        neg_tests["out_override_value_error"] = str(exc)

    # 3. Permanent external seal even when allow_vault_final=True
    for ext in ("72q", "6804040", "repetition", "obs_flips_predicted", "obs_flips_actual"):
        try:
            vault_guard.assert_vault_final_unlocked(ext, allow_vault_final=True)
            raise AssertionError(f"Expected PermissionError on external token {ext}")
        except PermissionError as exc:
            neg_tests[f"external_sealed_{ext}"] = str(exc)

    with tempfile.TemporaryDirectory(prefix="weft_qec_vf_e2e_") as tmp_dir_s:
        tmp_dir = Path(tmp_dir_s)
        tmp_out = tmp_dir / "vault_final_e2e_out.json"
        tmp_sidecar = tmp_dir / "vault_final_e2e_sidecar.json"
        tmp_ckpts = tmp_dir / "runner_checkpoints"

        # 4. Real load_willow_vault_final_run on 4-shot synthetic willow_vault_final/.../r170 dir
        syn_root = tmp_dir / "willow_vault_final"
        syn_run = syn_root / "d7_at_q6_7" / "X" / "r170"
        syn_dem_rl = syn_run / "decoding_results" / "correlated_matching_decoder_with_rl_optimized_prior"
        syn_dem_rl.mkdir(parents=True, exist_ok=True)
        (syn_run / "metadata.json").write_text(json.dumps({"shots": 4}), encoding="utf-8")
        (syn_run / "circuit_ideal.stim").write_text("M 0\n", encoding="utf-8")
        (syn_dem_rl / "error_model.dem").write_text(
            "detector(1, 1, 0) D0\ndetector(1, 3, 0) D1\nerror(0.01) D0\nerror(0.01) D1\n",
            encoding="utf-8",
        )
        (syn_run / "detection_events.b8").write_bytes(b"\x01\x00\x02\x03")

        try:
            wio.load_willow_vault_final_run("d7_at_q6_7", "X", "r170", cache_dir=syn_root, confirm_audit3_preunseal_go=False)
            raise AssertionError("Expected PermissionError without confirm_audit3_preunseal_go")
        except PermissionError as exc:
            neg_tests["vault_final_loader_sealed_permission_error"] = str(exc)

        loaded_syn = wio.load_willow_vault_final_run(
            "d7_at_q6_7", "X", "r170", cache_dir=syn_root, confirm_audit3_preunseal_go=True
        )
        assert loaded_syn["n_det"] == 2 and loaded_syn["n_shots"] == 4
        assert loaded_syn["Z_hw"].shape == (4, 2)

        orig_vals = (
            runner.VAULT_FINAL_ROUNDS,
            runner.VAULT_FINAL_RUNS,
            runner.VAULT_FINAL_CACHE_DIR,
            runner.CANONICAL_VAULT_OUT,
            runner.CANONICAL_VAULT_SIDECAR,
            runner.CHECKPOINT_ROOT,
            wio.fetch_willow_vault_final_runs,
            wio.load_willow_vault_final_run,
        )
        try:
            runner.CANONICAL_VAULT_OUT = tmp_out
            runner.CANONICAL_VAULT_SIDECAR = tmp_sidecar
            runner.CHECKPOINT_ROOT = tmp_ckpts

            # 5a. Existing main output -> FileExistsError
            tmp_out.write_text("{}", encoding="utf-8")
            try:
                runner.main(["--split", "vault_final", "--confirm-audit3-preunseal-go"])
                raise AssertionError("Expected FileExistsError when canonical output exists")
            except FileExistsError as exc:
                neg_tests["existing_out_file_exists_error"] = str(exc)
            tmp_out.unlink()

            # 5b. Existing sidecar -> FileExistsError
            tmp_sidecar.write_text("{}", encoding="utf-8")
            try:
                runner.main(["--split", "vault_final", "--confirm-audit3-preunseal-go"])
                raise AssertionError("Expected FileExistsError when canonical sidecar exists")
            except FileExistsError as exc:
                neg_tests["existing_sidecar_file_exists_error"] = str(exc)
            tmp_sidecar.unlink()

            # 6. Full end-to-end vault_final branch on DEV cache returning List[Path]
            runner.VAULT_FINAL_ROUNDS = ("r50", "r70")
            runner.VAULT_FINAL_RUNS = list(wio.TARGET_DEV_RUNS)
            runner.VAULT_FINAL_CACHE_DIR = wio.WILLOW_DEV_DIR

            def _mock_fetch_dev_paths(
                runs=wio.TARGET_DEV_RUNS, cache_dir=wio.WILLOW_DEV_DIR, confirm_audit3_preunseal_go: bool = False
            ) -> List[Path]:
                assert confirm_audit3_preunseal_go is True
                return [cache_dir / p / b / r for p, b, r in runs]

            def _mock_load_dev_via_vf(
                patch: str, basis: str, rnd: str, prior: str = "rl_optimized",
                cache_dir: Path = wio.WILLOW_DEV_DIR, confirm_audit3_preunseal_go: bool = False
            ) -> Dict[str, object]:
                assert confirm_audit3_preunseal_go is True
                return wio.load_willow_dev_run(patch, basis, rnd, prior=prior, cache_dir=cache_dir)

            wio.fetch_willow_vault_final_runs = _mock_fetch_dev_paths  # type: ignore[assignment]
            wio.load_willow_vault_final_run = _mock_load_dev_via_vf  # type: ignore[assignment]

            runner.main(["--split", "vault_final", "--confirm-audit3-preunseal-go"])

            assert tmp_out.exists() and tmp_sidecar.exists()
            out_data = json.loads(tmp_out.read_text(encoding="utf-8"))
            sidecar_data = json.loads(tmp_sidecar.read_text(encoding="utf-8"))
            assert out_data["lock_sha256_verified"] is True
            assert out_data["n_locked_files"] == 11
            assert out_data["sidecar_sha256"] == _sha256_file(tmp_sidecar)
            assert isinstance(out_data["fetch_info"]["run_dirs"], list) and len(out_data["fetch_info"]["run_dirs"]) == 8
            assert all(isinstance(x, str) for x in out_data["fetch_info"]["run_dirs"])
            assert out_data["file_size_verification"]["n_files_verified"] == 40
            assert out_data["file_size_verification"]["all_sizes_match"] is True
            assert out_data["preregistered_hypotheses"]["confirmatory_family"] == ["H1", "H3", "H4"]
            assert out_data["preregistered_hypotheses"]["H2_cross_basis_descriptive_only"]["confirmatory_gated"] is False
            assert out_data["preregistered_hypotheses"]["overall_go"] is True

            ref_dev = json.loads((RESULTS_DIR / "v05_willow_dev_unified.json").read_text(encoding="utf-8"))["part2_dev_tomography"]
            max_diff, diff_k = runner._max_json_diff(out_data["results"], ref_dev, prefix="vf_e2e")
            assert max_diff < 1e-10, f"E2E parity mismatch: {max_diff} at {diff_k}"

            summary = {
                "passed": True,
                "negative_guard_tests": neg_tests,
                "synthetic_vault_final_loader_ok": True,
                "lock_sha256_verified": out_data["lock_sha256_verified"],
                "n_locked_files": out_data["n_locked_files"],
                "fetch_run_dirs_count": len(out_data["fetch_info"]["run_dirs"]),
                "file_size_verified_count": out_data["file_size_verification"]["n_files_verified"],
                "max_diff_vs_dev_unified": max_diff,
                "confirmatory_family": out_data["preregistered_hypotheses"]["confirmatory_family"],
                "h2_status": out_data["preregistered_hypotheses"]["H2_cross_basis_descriptive_only"]["status"],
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
            print("VAULT_FINAL_BRANCH_E2E_TEST PASSED:", json.dumps(summary))
        finally:
            (
                runner.VAULT_FINAL_ROUNDS,
                runner.VAULT_FINAL_RUNS,
                runner.VAULT_FINAL_CACHE_DIR,
                runner.CANONICAL_VAULT_OUT,
                runner.CANONICAL_VAULT_SIDECAR,
                runner.CHECKPOINT_ROOT,
                wio.fetch_willow_vault_final_runs,
                wio.load_willow_vault_final_run,
            ) = orig_vals


if __name__ == "__main__":
    main()

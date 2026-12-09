#!/usr/bin/env python3
"""
Deterministic AUDIT 3 Scorer for Track 16 (`WEFT-PepBind` v0.6.3 `VAULT_FINAL`).

Implements `T16-S14` #5:
  - Hashes `pepbind_core.py`, `run_v06_vault_final.py`, `VAULT_FINAL_PREREGISTRATION.md`,
    and `split_hashes.json` DIRECTLY ON DISK before reading any confirmatory output.
  - Supports `--check-lock-only` for pre-unseal verification prior to running `VAULT_FINAL`.
  - Verifies ancestry from `LOCK['locked_scripts_git_sha']` with zero diff on locked code
    and split hashes (handling concurrent sibling commits safely), exact SHA256 digests,
    `scripts_dirty == False`, `h2_design == 'pooled_oos'`, `len(controls) == 11`, and
    hypothesis list `["H1", "H2_Primary", "H3"]` (zero H2-Secondary).
  - Computes every H1, H2-Primary, and H3 gating & non-gating criterion strictly from
    `results/v06_vault_final_confirmatory.json` and writes `results/v06_audit3_scorecard.json`.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from typing import Dict

ROOT = Path(__file__).resolve().parents[4]
BASE = ROOT / "workspaces/tier2_lab/16_weft_pepbind"

CORE_PATH = BASE / "scripts/pepbind_core.py"
RUNNER_PATH = BASE / "scripts/run_v06_vault_final.py"
PREREG_PATH = BASE / "splits/VAULT_FINAL_PREREGISTRATION.md"
SPLIT_HASH_FILE = BASE / "splits/split_hashes.json"
VAULT_JSON = BASE / "results/v06_vault_final_confirmatory.json"
OUT_SCORECARD = BASE / "results/v06_audit3_scorecard.json"

LOCKED_REPO_PATHS = [
    "workspaces/tier2_lab/16_weft_pepbind/scripts/pepbind_core.py",
    "workspaces/tier2_lab/16_weft_pepbind/scripts/run_v06_vault_final.py",
    "workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json",
]

# Stamped at Step 5 pre-unseal freeze immediately after committing updated VAULT_FINAL_PREREGISTRATION.md.
LOCK = {
    "locked_scripts_git_sha": "38f5538bde43ff1b52110694eb88cba090f2fc7d",
    "core_sha256": "2536e793ac10d1f1c75ee7baf752746e52bebcd876ea1eb84785f5a99de5f866",
    "runner_sha256": "e84c3e4899f072bb78ca84f188e3ac91b9659cb2012fea137f162da71249d905",
    "prereg_sha256": "273a82cd53ec5da614af821222393c50afb171ba6b7db69542fda73e30a3e224",
    "split_hashes_sha256": "29a8af8a7df87e18ee5aa89d80520fdc8ddd11c89c1ff290634e4ebce3334161",
}

EXPECTED_HYPOTHESES = ["H1", "H2_Primary", "H3"]
H3_ACTIVE_KINASES = ("c-Src", "Fyn", "Hck", "FGFR1")
ALL_7_KINASES = ("c-Src", "Fyn", "Hck", "c-Abl", "AncSZ", "FGFR1", "EPHB1")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_disk_lock() -> Dict[str, str]:
    if LOCK["locked_scripts_git_sha"] in ("", "UNSET_PREUNSEAL", "unknown"):
        raise RuntimeError(f"LOCK['locked_scripts_git_sha'] is unstamped: {LOCK['locked_scripts_git_sha']!r}")
    for key in ("core_sha256", "runner_sha256", "prereg_sha256", "split_hashes_sha256"):
        if LOCK[key] in ("", "UNSET_PREUNSEAL", "unknown"):
            raise RuntimeError(f"LOCK[{key!r}] is unstamped: {LOCK[key]!r}")
    disk = {
        "core_sha256": _sha256(CORE_PATH),
        "runner_sha256": _sha256(RUNNER_PATH),
        "prereg_sha256": _sha256(PREREG_PATH),
        "split_hashes_sha256": _sha256(SPLIT_HASH_FILE),
    }
    mismatches = {k: (LOCK[k], v) for k, v in disk.items() if LOCK[k] != v}
    if mismatches:
        raise RuntimeError(f"Disk SHA256 lock mismatch: {mismatches}")
    return disk


def _git_ok(args) -> bool:
    proc = subprocess.run(["git", *args], cwd=str(ROOT), capture_output=True, text=True)
    return proc.returncode == 0


def verify_vault_provenance(vault: Dict, disk_hashes: Dict[str, str], manifest: Dict) -> Dict:
    meta = vault["metadata"]
    cfg = meta["config"]
    exp_inputs = {
        "qpisa_pxd042089.tsv": manifest["processed_sha256"]["qpisa_pxd042089.tsv"],
        "PXD042089_PeptideGroups.txt": manifest["raw_sha256"]["pxd042089_peptides"],
        "ptyrvar_kinases.tsv": manifest["processed_sha256"]["ptyrvar_kinases.tsv"],
        "ptyrvar_sh2.tsv": manifest["processed_sha256"]["ptyrvar_sh2.tsv"],
        "ptyrvar_tyrfree.tsv": manifest["processed_sha256"]["ptyrvar_tyrfree.tsv"],
    }
    obs_inputs = meta.get("input_sha256", {})
    ctrls = vault["H2_qpisa_dd_contrast"]["controls"]
    obs_sha = str(meta.get("git_sha", ""))
    locked_sha = LOCK["locked_scripts_git_sha"]

    git_commit_exists = bool(obs_sha) and _git_ok(["rev-parse", "--verify", f"{obs_sha}^{{commit}}"])
    git_ancestor_ok = git_commit_exists and _git_ok(["merge-base", "--is-ancestor", locked_sha, obs_sha])
    git_diff_clean = git_ancestor_ok and _git_ok(["diff", "--quiet", locked_sha, obs_sha, "--", *LOCKED_REPO_PATHS])

    obs_sizes = vault.get("sizes", {})
    checks = {
        "mode_is_unseal_vault_final": cfg.get("mode") == "unseal_vault_final",
        "eval_split_is_VAULT_FINAL": cfg.get("eval_split") == "VAULT_FINAL",
        "train_splits_is_DEV_VAL_DEV": cfg.get("train_splits") == ["DEV", "VAL_DEV"],
        "h2_design_is_pooled_oos": cfg.get("h2_design") == "pooled_oos",
        "scripts_dirty_is_False": meta.get("scripts_dirty") is False,
        "git_commit_exists": git_commit_exists,
        "git_descends_from_locked_scripts_sha": git_ancestor_ok,
        "git_locked_files_diff_empty": git_diff_clean,
        "core_sha256_match": meta.get("core_sha256") == disk_hashes["core_sha256"],
        "runner_sha256_match": meta.get("script_sha256") == disk_hashes["runner_sha256"],
        "prereg_sha256_match": meta.get("prereg_sha256") == disk_hashes["prereg_sha256"],
        "split_hashes_sha256_match": meta.get("split_hashes_sha256") == disk_hashes["split_hashes_sha256"],
        "hypotheses_list_exact": cfg.get("hypotheses") == EXPECTED_HYPOTHESES,
        "exactly_11_h2_controls": len(ctrls) == 11,
        "eval_qpisa_6mer_size_exact": obs_sizes.get("eval_qpisa_6mer") == {"N": 11384, "C": 1564},
        "eval_ptyrvar_singleY_size_exact": obs_sizes.get("eval_ptyrvar_singleY") == {"N": 2015, "C": 537},
        "eval_ptyrvar_tyrfree_size_exact": obs_sizes.get("eval_ptyrvar_tyrfree") == {"N": 93, "C": 72},
    }
    for k, exp in exp_inputs.items():
        checks[f"input_sha256_{k}"] = obs_inputs.get(k) == exp
    if not all(checks.values()):
        bad = [k for k, ok in checks.items() if not ok]
        raise RuntimeError(f"VAULT_FINAL provenance/lock verification failed: {bad}")
    return {
        "passed": True,
        "git_sha": obs_sha,
        "locked_scripts_git_sha": locked_sha,
        "disk_hashes": disk_hashes,
        "checks": checks,
    }


def score_h1(vault: Dict) -> Dict:
    h1 = vault["H1_qpisa_monotone_floor"]
    dpf3_oos = h1["Ce_DPF3_3site_clamped_cov"]["pooled_oos"]["boot_diff_sim_vs_olspair"]
    dpf6_oos = h1["Ce_DPF3_6site_clamped_cov"]["pooled_oos"]["boot_diff_sim_vs_olspair"]
    dpp6_oos_pair = h1["Hs_DPP4_6site_clamped_cov"]["pooled_oos"]["boot_diff_sim_vs_olspair"]
    dpp6_oos_1d = h1["Hs_DPP4_6site_clamped_cov"]["pooled_oos"]["boot_diff_sim_vs_ols1d"]

    item1_pass = bool(
        float(dpf3_oos["ci95"][0]) > 0.0
        and float(dpf6_oos["ci95"][0]) > 0.0
        and float(dpp6_oos_pair["est"]) > 0.0
        and float(dpp6_oos_1d["ci95"][0]) > 0.0
    )

    cov2_keys = ("Ce_DPF3_3site_clamped_cov", "Ce_DPF3_6site_clamped_cov")
    item2_cov_details = {k: h1[k]["eval_standalone_cv"]["dR2_unif_vs_sim1d"] for k in cov2_keys}
    item2_pass = all(float(v["est"]) < 0.015 for v in item2_cov_details.values())

    nocov_keys = ("Ce_DPF3_3site_clamped_nocov", "Ce_DPF3_6site_clamped_nocov")
    nocov_sens = {k: h1[k]["eval_standalone_cv"]["dR2_unif_vs_sim1d"] for k in nocov_keys}

    return {
        "passed": bool(item1_pass and item2_pass),
        "gating": True,
        "item1_gating_pass": item1_pass,
        "item1_details": {
            "Ce_DPF3_3site_clamped_cov_vs_olspair": dpf3_oos,
            "Ce_DPF3_6site_clamped_cov_vs_olspair": dpf6_oos,
            "Hs_DPP4_6site_clamped_cov_vs_olspair": dpp6_oos_pair,
            "Hs_DPP4_6site_clamped_cov_vs_ols1d": dpp6_oos_1d,
        },
        "secondary_nongating_dpp4_vs_olspair_ci_gt0": bool(float(dpp6_oos_pair["ci95"][0]) > 0.0),
        "item2_dpf3_cov_residual_lt_0_015_pass": bool(item2_pass),
        "item2_cov_details": item2_cov_details,
        "item2_nocov_sensitivity_nongating": nocov_sens,
    }


def score_h2_primary(vault: Dict) -> Dict:
    h2 = vault["H2_qpisa_dd_contrast"]
    prim = h2["primary_8mer_ge10"]
    prim_dr2 = prim["oos_dd_r2"]["dR2_unif_vs_null"]
    prim_est = float(prim_dr2["est"])
    prim_lb = float(prim_dr2["ci95"][0])

    ctrls = h2["controls"]
    if len(ctrls) != 11:
        raise RuntimeError(f"Expected 11 H2 controls, got {len(ctrls)}")

    ctrl_rows = {}
    for name, cval in ctrls.items():
        cdr2 = cval["oos_dd_r2"]["dR2_unif_vs_null"]
        ctrl_rows[name] = {
            "dR2_unif": float(cdr2["est"]),
            "dR2_ci95": cdr2["ci95"],
            "p_boot_le0": float(cdr2["p_boot_le0"]),
            "dR2_ci_gt0": bool(float(cdr2["ci95"][0]) > 0.0),
        }
    max_ctrl_est = max(r["dR2_unif"] for r in ctrl_rows.values())
    max_ctrl_ub = max(float(r["dR2_ci95"][1]) for r in ctrl_rows.values())
    n_ctrl_ci_gt0 = sum(1 for r in ctrl_rows.values() if r["dR2_ci_gt0"])

    item1 = prim_lb > 0.0
    item2 = prim_est > max_ctrl_est
    item3 = not ((n_ctrl_ci_gt0 > 2) and (max_ctrl_est >= 0.25 * prim_est))
    return {
        "passed": bool(item1 and item2 and item3),
        "gating": True,
        "item1_ci_gt0": bool(item1),
        "item2_gt_max_control": bool(item2),
        "item3_ctrl_cal_guard_pass": bool(item3),
        "primary_oos_dR2_unif": prim_dr2,
        "max_control_dR2_unif": max_ctrl_est,
        "max_control_ci95_upper": max_ctrl_ub,
        "primary_lb_gt_max_ctrl_ub": bool(prim_lb > max_ctrl_ub),
        "n_ctrl_ci_gt0": n_ctrl_ci_gt0,
        "exploratory_eval_cv_dR2_unif": prim.get("exploratory_eval_cv_dR2_unif"),
        "exploratory_primary_sig_pairs": prim.get("exploratory_sig_pair_labels", []),
        "controls": ctrl_rows,
    }


def score_h3(vault: Dict) -> Dict:
    h3 = vault["H3_ptyrvar_monotone_link"]
    kin = h3["kinases"]
    tf = h3["tyrfree_data_check"]
    ab = h3["sh2_and_antibody"]

    act4_diffs = {k: kin[k]["pooled_oos"]["boot_diff_sim_vs_ols1d"] for k in H3_ACTIVE_KINASES}
    mean_gain = sum(float(v["est"]) for v in act4_diffs.values()) / len(H3_ACTIVE_KINASES)
    n_pos = sum(1 for v in act4_diffs.values() if float(v["est"]) > 0.0)
    n_ci_gt0 = sum(1 for v in act4_diffs.values() if float(v["ci95"][0]) > 0.0)

    item1_pass = bool((mean_gain > 0.02) and (n_pos >= 3) and (n_ci_gt0 >= 2))
    tf_checks = {k: bool((tf[k]["mean_0Y"] < tf[k]["mean_1Y"]) and (tf[k]["sd_0Y"] < tf[k]["sd_1Y"])) for k in ALL_7_KINASES}
    item2_tf_pass = all(tf_checks[k] for k in H3_ACTIVE_KINASES)

    g410 = ab["4G10"]["pooled_oos"]["boot_diff_sim_vs_ols1d"]
    return {
        "passed": bool(item1_pass and item2_tf_pass),
        "gating": True,
        "item1_pooled_active4_pass": item1_pass,
        "active4_kinases": list(H3_ACTIVE_KINASES),
        "active4_mean_sim_minus_ols1d": round(mean_gain, 6),
        "active4_n_positive": n_pos,
        "active4_n_ci_gt0": n_ci_gt0,
        "item2_tyrfree_active4_data_check_pass": bool(item2_tf_pass),
        "tyrfree_per_kinase_ok": tf_checks,
        "ab_4G10_nongating_diff": g410,
        "ab_4G10_ci95_le0": bool(float(g410["ci95"][0]) <= 0.0),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-lock-only", action="store_true")
    args = parser.parse_args()

    disk_hashes = verify_disk_lock()
    print(f"DISK_LOCK_OK: {disk_hashes}")
    if args.check_lock_only:
        return

    vault = json.loads(VAULT_JSON.read_text(encoding="utf-8"))
    manifest = json.loads(SPLIT_HASH_FILE.read_text(encoding="utf-8"))
    prov = verify_vault_provenance(vault, disk_hashes, manifest)
    h1 = score_h1(vault)
    h2 = score_h2_primary(vault)
    h3 = score_h3(vault)

    overall_pass = bool(prov["passed"] and h1["passed"] and h2["passed"] and h3["passed"])
    scorecard = {
        "provenance": prov,
        "vault_final_json_sha256": _sha256(VAULT_JSON),
        "overall_audit3_pass": overall_pass,
        "overall_rule": "PASS iff provenance AND H1 AND H2_Primary AND H3 all pass",
        "H1": h1,
        "H2_Primary": h2,
        "H3": h3,
    }
    OUT_SCORECARD.write_text(json.dumps(scorecard, indent=2), encoding="utf-8")

    print(f"PROVENANCE: PASS (git_sha={prov['git_sha']}, vault_sha256={scorecard['vault_final_json_sha256']})")
    print(f"H1 (Monotone-Floor):    {'PASS' if h1['passed'] else 'FAIL'} | item1={h1['item1_gating_pass']} item2={h1['item2_dpf3_cov_residual_lt_0_015_pass']}")
    print(f"H2-Primary (OOS dd):    {'PASS' if h2['passed'] else 'FAIL'} | dR2={h2['primary_oos_dR2_unif']['est']:+.5f} {h2['primary_oos_dR2_unif']['ci95']} vs max_ctrl_ub={h2['max_control_ci95_upper']:+.5f}")
    print(f"H3 (pTyr-Var 1D Gain):  {'PASS' if h3['passed'] else 'FAIL'} | mean={h3['active4_mean_sim_minus_ols1d']:+.4f} pos={h3['active4_n_positive']}/4 CI>0={h3['active4_n_ci_gt0']}/4 TyrFree={h3['item2_tyrfree_active4_data_check_pass']}")
    print(f"OVERALL_AUDIT3_PASS={overall_pass} -> {OUT_SCORECARD}")
    if not overall_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()

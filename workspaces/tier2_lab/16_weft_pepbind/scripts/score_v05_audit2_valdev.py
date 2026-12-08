#!/usr/bin/env python3
"""
Deterministic AUDIT 2 Scorer for Track 16 (`WEFT-PepBind` v0.5 `VAL_DEV`).

Implements `T16-S10` ("Verdicts by script") and `VAL_DEV_PREREGISTRATION.md` (§§1–5):
  - Fails closed if `v05_confirmatory_VAL_DEV.json` metadata/digests mismatch the Pass 2 / T16-S10 lock.
  - Computes every H1, H2-Primary, H2-Secondary, and H3 gating & reporting criterion strictly from JSON.
  - Writes `workspaces/tier2_lab/16_weft_pepbind/results/v05_audit2_valdev_scorecard.json`.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parents[4]
BASE = ROOT / "workspaces/tier2_lab/16_weft_pepbind"
VAL_JSON = BASE / "results/v05_confirmatory_VAL_DEV.json"
DEV_JSON = BASE / "results/v05_confirmatory_DEV.json"
SPLIT_HASH_FILE = BASE / "splits/split_hashes.json"
OUT_SCORECARD = BASE / "results/v05_audit2_valdev_scorecard.json"

LOCKED_DIGESTS = {
    "core_sha256": "5e840764d70cff8b788853e195c7e4f0dc9d20646afe8fb88e593e29baa8f693",
    "script_sha256": "a7aff5fc6d6c386536fe7ab5242760ed125b493a44367ad818b51d2339dc8f62",
    "dev_ref_sha256": "dc5f837378cc683fff84c9cfe75c681554cd931129b173650289e25706438a24",
    "split_hashes_sha256": "29a8af8a7df87e18ee5aa89d80520fdc8ddd11c89c1ff290634e4ebce3334161",
}

H3_ACTIVE_KINASES = ("c-Src", "Fyn", "Hck", "FGFR1")
ALL_7_KINASES = ("c-Src", "Fyn", "Hck", "c-Abl", "AncSZ", "FGFR1", "EPHB1")
H2_PREREG_PAIRS = {"P1:P1'", "P1:P2'"}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_provenance(val: Dict, dev_sha_disk: str, manifest: Dict) -> Dict:
    meta = val["metadata"]
    cfg = meta["config"]
    checks = {
        "split_is_VAL_DEV": cfg.get("split") == "VAL_DEV",
        "scripts_dirty_is_False": meta.get("scripts_dirty") is False,
        "core_sha256_match": meta.get("core_sha256") == LOCKED_DIGESTS["core_sha256"],
        "script_sha256_match": meta.get("script_sha256") == LOCKED_DIGESTS["script_sha256"],
        "dev_ref_sha256_match": meta.get("dev_ref_sha256") == LOCKED_DIGESTS["dev_ref_sha256"] == dev_sha_disk,
        "split_hashes_sha256_match": _sha256(SPLIT_HASH_FILE) == LOCKED_DIGESTS["split_hashes_sha256"],
    }
    exp_inputs = {
        "qpisa_pxd042089.tsv": manifest["processed_sha256"]["qpisa_pxd042089.tsv"],
        "PXD042089_PeptideGroups.txt": manifest["raw_sha256"]["pxd042089_peptides"],
        "ptyrvar_kinases.tsv": manifest["processed_sha256"]["ptyrvar_kinases.tsv"],
        "ptyrvar_sh2.tsv": manifest["processed_sha256"]["ptyrvar_sh2.tsv"],
        "ptyrvar_tyrfree.tsv": manifest["processed_sha256"]["ptyrvar_tyrfree.tsv"],
    }
    obs_inputs = meta.get("input_sha256", {})
    for k, exp in exp_inputs.items():
        checks[f"input_sha256_{k}"] = obs_inputs.get(k) == exp
    if not all(checks.values()):
        bad = [k for k, ok in checks.items() if not ok]
        raise RuntimeError(f"Provenance lock verification failed: {bad}")
    return {"passed": True, "checks": checks, "git_sha": meta.get("git_sha")}


def score_h1(val: Dict) -> Dict:
    h1 = val["H1_qpisa_monotone_floor"]
    item1_keys = ("Ce_DPF3_3site_clamped_cov", "Ce_DPF3_6site_clamped_cov", "Hs_DPP4_6site_clamped_cov")
    item2_keys = ("Ce_DPF3_3site_clamped_nocov", "Ce_DPF3_3site_clamped_cov", "Ce_DPF3_6site_clamped_nocov", "Ce_DPF3_6site_clamped_cov")
    item1_details = {k: h1[k]["cv"]["boot_diff_sim_vs_olspair"] for k in item1_keys}
    item2_details = {k: h1[k]["cv"]["dR2_unif_vs_sim1d"] for k in item2_keys}
    item1_pass = all(v["ci95"][0] > 0.0 for v in item1_details.values())
    item2_pass = all(v["est"] < 0.015 for v in item2_details.values())
    return {
        "passed": bool(item1_pass and item2_pass),
        "item1_sim_gt_olspair_pass": bool(item1_pass),
        "item1_details": item1_details,
        "item2_dpf3_residual_lt_0_015_pass": bool(item2_pass),
        "item2_details": item2_details,
    }


def score_h2(val: Dict) -> Dict:
    h2 = val["H2_qpisa_dd"]
    prim = h2["primary_8mer_ge10"]
    prim_dr2 = prim["cv_dd_r2"]["dR2_unif_vs_null"]
    prim_est = float(prim_dr2["est"])
    prim_scan = prim["scan"]
    pos8 = ["P2", "P1", "P1'", "P2'", "P3'", "P4'", "P5'", "P6'"]

    def _pair_labels(scan_dict: Dict) -> List[str]:
        return [f"{pos8[i]}:{pos8[j]}" for i, j in scan_dict.get("sig_pairs", [])]

    prim_sig_labels = _pair_labels(prim_scan)
    ctrl_rows = {}
    for name, cval in h2["controls"].items():
        cdr2 = cval["cv_dd_r2"]["dR2_unif_vs_null"]
        csc = cval["scan"]
        ctrl_rows[name] = {
            "n_sig_harm": int(csc["n_sig_harm"]),
            "n_sig_skat": int(csc["n_sig_skat"]),
            "n_sig_unif": int(csc["n_sig_unif"]),
            "sig_pair_labels": _pair_labels(csc),
            "dR2_unif": float(cdr2["est"]),
            "dR2_ci95": cdr2["ci95"],
            "dR2_ci_gt0": bool(cdr2["ci95"][0] > 0.0),
        }

    max_ctrl_dr2 = max(r["dR2_unif"] for r in ctrl_rows.values())
    n_ctrl_ci_gt0 = sum(1 for r in ctrl_rows.values() if r["dR2_ci_gt0"])
    n_ctrl_unif_hit = sum(1 for r in ctrl_rows.values() if r["n_sig_unif"] > 0)

    item1_ci_gt0 = bool(prim_dr2["ci95"][0] > 0.0)
    item2_gt_all_ctrls = bool(prim_est > max_ctrl_dr2)
    # T16-S10 binding reading: fails item 3 iff > 2/11 controls have dR2_unif CI>0 AND any control >= 0.25 * primary
    item3_fail_trigger = bool((n_ctrl_ci_gt0 > 2) and (max_ctrl_dr2 >= 0.25 * prim_est))
    item3_pass = not item3_fail_trigger
    h2_primary_pass = bool(item1_ci_gt0 and item2_gt_all_ctrls and item3_pass)

    # H2-Secondary (T16-S12: only P1:P1' or P1:P2' counts; plain binomial sign test descriptive)
    prereg_hits = [lbl for lbl in prim_sig_labels if lbl in H2_PREREG_PAIRS]
    sec_loc_pass = len(prereg_hits) >= 1
    dst = h2["driver_sign_test"]
    sec_sign_pass = bool(float(dst["p_binom_one_sided"]) < 0.05)

    return {
        "H2_Primary": {
            "passed": h2_primary_pass,
            "item1_ci_gt0": item1_ci_gt0,
            "item2_gt_max_control": item2_gt_all_ctrls,
            "item3_t16_s10_guard_pass": item3_pass,
            "primary_dR2_unif": prim_dr2,
            "max_control_dR2_unif": max_ctrl_dr2,
            "n_ctrl_ci_gt0": n_ctrl_ci_gt0,
            "n_ctrl_unif_hit_reported_nongating": n_ctrl_unif_hit,
            "primary_sig_pair_labels": prim_sig_labels,
            "controls": ctrl_rows,
        },
        "H2_Secondary": {
            "localization_prereg_pairs_passed": sec_loc_pass,
            "prereg_target_pairs": sorted(H2_PREREG_PAIRS),
            "observed_primary_sig_pairs": prim_sig_labels,
            "matched_prereg_pairs": prereg_hits,
            "driver_sign_test_binom_passed": sec_sign_pass,
            "driver_sign_test": {
                "n_same_sign": int(dst["n_same_sign"]),
                "n_total": int(dst["n_total"]),
                "concordance": float(dst["concordance"]),
                "p_binom_one_sided": float(dst["p_binom_one_sided"]),
            },
        },
    }


def score_h3(val: Dict) -> Dict:
    h3 = val["H3_ptyrvar_monotone_link"]
    kin = h3["kinases"]
    tf = h3["tyrfree_controls"]
    ab = h3["sh2_and_antibody"]

    active_diffs = {k: kin[k]["cv"]["boot_diff_sim_vs_ols1d"] for k in H3_ACTIVE_KINASES}
    mean_gain = sum(float(v["est"]) for v in active_diffs.values()) / len(H3_ACTIVE_KINASES)
    n_pos = sum(1 for v in active_diffs.values() if v["est"] > 0.0)
    n_ci_gt0 = sum(1 for v in active_diffs.values() if v["ci95"][0] > 0.0)
    item1_pass = bool((mean_gain > 0.03) and (n_pos >= 3) and (n_ci_gt0 >= 1))

    # T16-S10 + pre-unseal Section 5 addendum: Item 3 gates on the 4 active kinases; all 7 reported.
    tf_checks = {
        k: bool((tf[k]["mean_0Y"] < tf[k]["mean_1Y"]) and (tf[k]["sd_0Y"] < tf[k]["sd_1Y"]))
        for k in ALL_7_KINASES
    }
    item3_active_pass = all(tf_checks[k] for k in H3_ACTIVE_KINASES)
    item3_all7_pass = all(tf_checks[k] for k in ALL_7_KINASES)

    g410 = ab["4G10"]["cv"]["boot_diff_sim_vs_ols1d"]
    return {
        "passed": bool(item1_pass and item3_active_pass),
        "item1_active4_pass": item1_pass,
        "active4_kinases": list(H3_ACTIVE_KINASES),
        "active4_mean_sim_minus_ols1d": round(mean_gain, 6),
        "active4_n_positive": n_pos,
        "active4_n_ci_gt0": n_ci_gt0,
        "item3_tyrfree_active4_pass": bool(item3_active_pass),
        "tyrfree_all7_attenuated_reported": bool(item3_all7_pass),
        "tyrfree_per_kinase_ok": tf_checks,
        "ab_4G10_nongating_diff": g410,
        "ab_4G10_ci95_le0": bool(g410["ci95"][0] <= 0.0),
    }


def main() -> None:
    val = json.loads(VAL_JSON.read_text(encoding="utf-8"))
    manifest = json.loads(SPLIT_HASH_FILE.read_text(encoding="utf-8"))
    dev_sha_disk = _sha256(DEV_JSON)
    prov = verify_provenance(val, dev_sha_disk, manifest)
    h1 = score_h1(val)
    h2 = score_h2(val)
    h3 = score_h3(val)

    overall_gating_pass = bool(prov["passed"] and h1["passed"] and h2["H2_Primary"]["passed"] and h3["passed"])
    scorecard = {
        "provenance": prov,
        "val_dev_sha256": _sha256(VAL_JSON),
        "overall_gating_pass": overall_gating_pass,
        "H1": h1,
        "H2": h2,
        "H3": h3,
    }
    OUT_SCORECARD.write_text(json.dumps(scorecard, indent=2), encoding="utf-8")

    print(f"PROVENANCE: PASS (git_sha={prov['git_sha']}, scripts_dirty=False, val_dev_sha256={scorecard['val_dev_sha256']})")
    print(f"H1 (Monotone-Floor):      {'PASS' if h1['passed'] else 'FAIL'} | item1={h1['item1_sim_gt_olspair_pass']}, item2={h1['item2_dpf3_residual_lt_0_015_pass']}")
    hp, hs = h2["H2_Primary"], h2["H2_Secondary"]
    print(
        f"H2-Primary (dd contrast): {'PASS' if hp['passed'] else 'FAIL'} | "
        f"dR2={hp['primary_dR2_unif']['est']:+.5f} {hp['primary_dR2_unif']['ci95']} vs max_ctrl={hp['max_control_dR2_unif']:+.5f} | "
        f"ctrl_ci>0={hp['n_ctrl_ci_gt0']}/11, ctrl_unif_hit={hp['n_ctrl_unif_hit_reported_nongating']}/11"
    )
    print(
        f"H2-Secondary (pair/sign): loc={'PASS' if hs['localization_prereg_pairs_passed'] else 'FAIL'} "
        f"(obs={hs['observed_primary_sig_pairs']} vs prereg={hs['prereg_target_pairs']}) | "
        f"sign={'PASS' if hs['driver_sign_test_binom_passed'] else 'FAIL'} "
        f"({hs['driver_sign_test']['n_same_sign']}/{hs['driver_sign_test']['n_total']}, p={hs['driver_sign_test']['p_binom_one_sided']:.4f})"
    )
    print(
        f"H3 (pTyr-Var 1D gain):    {'PASS' if h3['passed'] else 'FAIL'} | "
        f"mean={h3['active4_mean_sim_minus_ols1d']:+.4f}, pos={h3['active4_n_positive']}/4, CI>0={h3['active4_n_ci_gt0']}/4 | "
        f"Tyr-free(4)={h3['item3_tyrfree_active4_pass']} (all7={h3['tyrfree_all7_attenuated_reported']}) | "
        f"4G10={h3['ab_4G10_nongating_diff']['est']:+.4f} {h3['ab_4G10_nongating_diff']['ci95']}"
    )
    print(f"OVERALL_GATING_PASS={overall_gating_pass} -> {OUT_SCORECARD}")
    if not overall_gating_pass:
        sys.exit(1)


if __name__ == "__main__":
    main()

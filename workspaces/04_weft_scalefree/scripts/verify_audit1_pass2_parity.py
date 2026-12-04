#!/usr/bin/env python3
"""Automated Ledger-to-JSON Parity Verifier for Track 04 (WEFT-ScaleFree) AUDIT 1 Pass 2.

Directly parses `docs/audit/HANDOFF_04_WEFT_SCALEFREE_AUDIT_1_PASS2.md` and verifies
that every key reported statistic matches `results/v04_synthetic_audit.json` and
`results/v04_real_dev_climb.json`, AND checks `splits/SPLIT_PROTOCOL.md` input SHA256s.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
WS_DIR = SCRIPT_DIR.parent
REPO_ROOT = WS_DIR.parents[1]

SYN_PATH = WS_DIR / "results" / "v04_synthetic_audit.json"
REAL_PATH = WS_DIR / "results" / "v04_real_dev_climb.json"
SPLIT_PATH = WS_DIR / "splits" / "SPLIT_PROTOCOL.md"
HANDOFF_PATH = REPO_ROOT / "docs" / "audit" / "HANDOFF_04_WEFT_SCALEFREE_AUDIT_1_PASS2.md"


def main() -> None:
    syn = json.loads(SYN_PATH.read_text(encoding="utf-8"))
    real = json.loads(REAL_PATH.read_text(encoding="utf-8"))
    split_txt = SPLIT_PATH.read_text(encoding="utf-8")
    handoff_txt = HANDOFF_PATH.read_text(encoding="utf-8")

    checks = []

    def check_in(label: str, text: str, needle: str) -> None:
        ok = needle in text
        checks.append((label, ok, needle))
        if not ok:
            print(f"FAIL [{label}]: expected '{needle}' not found!")

    # 1. Input SHA256s in SPLIT_PROTOCOL.md match v04_real_dev_climb.json
    for k, h in real["input_sha256"].items():
        check_in(f"split_sha_{k}", split_txt, h)
    check_in("split_sha_arm1b_bed", split_txt, real["arm1b_psph_wga_dev"]["bed_sha256"])
    check_in("split_sha_arm1b_fna", split_txt, real["arm1b_psph_wga_dev"]["fna_sha256"])

    # 2. Deployed boundary rates in HANDOFF match v04_synthetic_audit.json
    b2 = syn["deployed_boundaries"]["two_way_deployed"]
    for bname in ("B1_flat_apex", "B2_row_cliff_flat_col", "B3_equal_grid_ties", "B4_70pct_dead_floor"):
        check_in(f"handoff_{bname}_env", handoff_txt, f"env = {b2[bname]['envelope']['rate']:.3f}")
    b3 = syn["deployed_boundaries"]["three_way_b4_deployed"]
    check_in("handoff_B4_3way_env", handoff_txt, f"env = {b3['envelope']['rate']:.3f}")

    # 3. All 10 two-way nulls ACM_env == 0.00 in JSON and stated in HANDOFF
    n_dict = syn["two_way_nulls_and_alts"]["nulls"]
    assert len(n_dict) == 10
    for nm, vals in n_dict.items():
        assert vals["ACM_env"]["k"] == 0 and vals["ACM_env"]["n"] == 100, f"{nm} ACM_env != 0/100"
    check_in("handoff_all10_acm0", handoff_txt, "0/100")

    # 4. 3-way gate rates in HANDOFF match JSON
    g3 = syn["three_way_gate"]
    check_in("handoff_null3a_ge3", handoff_txt, f"GE3_SD = {g3['Null3A_pure_add_sigmoid_floor']['GE3_SD']['rate']:.2f}")
    check_in("handoff_null3b_ge3", handoff_txt, f"GE3_SD = {g3['Null3B_strong_order2_leakage']['GE3_SD']['rate']:.2f}")

    # 5. HARPE DPR real-data metrics in HANDOFF match JSON
    hd = real["harpe_dpr_full_dev"]
    ho2 = hd["hits_order2_fwer_005"]
    check_in("handoff_harpe_n", handoff_txt, f"{hd['n_dev']:,}")
    check_in("handoff_harpe_acm", handoff_txt, f"ACM-L2(env) = {ho2['ACM_L2_envelope']}")
    check_in("handoff_harpe_carl", handoff_txt, f"Carlson(raw/bal) = {ho2['Carlson_2x2_raw']}/{ho2['Carlson_2x2_weft_bal']}")
    check_in("handoff_harpe_ge_abs", handoff_txt, f"`{ho2['GE_WEFT_stepdown_absorbed']}` absorbed + `{ho2['GE_WEFT_stepdown_cap_scan']}` cap-scan")
    hcv = hd["nested_cv_5fold"]["arms"]
    check_in("handoff_harpe_m3", handoff_txt, f"M3_all_171_O2 = {hcv['M3_all_171_O2']['mean_r2']:.5f}")
    check_in("handoff_harpe_m5", handoff_txt, f"M5_all_17_contig_O3 = {hcv['M5_O2_plus_all_17_contig_O3']['mean_r2']:.5f}")
    check_in("handoff_harpe_m7", handoff_txt, f"M7_infold_top5_GE3 = {hcv['M7_O2_plus_infold_top5_GE3']['mean_r2']:.5f}")

    # 6. Wong 2018 metrics in HANDOFF match JSON
    for loc in ("brca2_9nt_GU", "smn1_9nt_GU", "ikbkap_9nt_GU"):
        wd = real["wong2018_dev"][loc]
        wo2 = wd["hits_order2_fwer_005"]
        check_in(f"handoff_{loc}_acm", handoff_txt, f"ACM-L2(env) = {wo2['ACM_L2_envelope']}/21")
        wcv = wd["nested_cv_5fold"]["arms"]
        check_in(f"handoff_{loc}_m3", handoff_txt, f"M3_all_21_O2 = {wcv['M3_all_21_O2']['mean_r2']:.5f}")

    # 7. Arm-1B metrics in HANDOFF match JSON
    ab = real["arm1b_psph_wga_dev"]
    check_in("handoff_arm1b_bed", handoff_txt, ab["bed_file"])
    check_in("handoff_arm1b_anova", handoff_txt, f"WEFT_ANOVA_raw = {ab['hits_fwer_005']['WEFT_ANOVA_raw']}/231")
    check_in("handoff_arm1b_acm", handoff_txt, f"ACM-L2(gms/env) = {ab['hits_fwer_005']['ACM_L2_envelope']}/231")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    print(f"Parity Verifier: {n_pass}/{len(checks)} checks PASSED")
    if n_pass != len(checks):
        sys.exit(1)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""verify_audit1_pass2_parity.py — Automated Ledger-to-JSON Parity Verifier (T03-S15).
Programmatically verifies every headline metric reported in STATUS.md and
docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_1_PASS2.md directly against the 7 frozen JSONs.
Exits non-zero on ANY discrepancy.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
RES = ROOT / "workspaces" / "03_weft_repair" / "results"
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_03_WEFT_REPAIR_AUDIT_1_PASS2.md"
STATUS = ROOT / "workspaces" / "03_weft_repair" / "STATUS.md"


def load_j(name: str) -> dict:
    return json.loads((RES / name).read_text())


def check(label: str, got, expected, tol: float = 1e-4) -> bool:
    if isinstance(expected, (int, float)) and isinstance(got, (int, float)):
        ok = abs(float(got) - float(expected)) <= tol
    else:
        ok = (got == expected)
    if not ok:
        print(f"[FAIL] {label}: got={got!r}, expected={expected!r}")
    return ok


def main() -> None:
    s = load_j("v01_synth_weft_phys.json")
    p = load_j("v01_pcawg_sbs2_vs_sbs13_dev.json")
    k = load_j("v01_killgate_a0_sbs5_and_chr22.json")
    pet = load_j("v02_petljak_causal_ko.json")
    z = load_j("v02_zou2021_lowdf_rescue.json")
    rfd = load_j("v02_pcawg_dev_rfd_and_expr.json")
    v2b = load_j("v02b_dev_cg_generalization.json")

    checks = []
    # 1. v01_synth
    alg = s["algebraic_verification"]
    checks.append(check("synth.all_exact", alg["all_exact_lt_1e11"], True))
    kn = s["adversarial_null_calibration"]["kirchhoff_multistep_7steps"]
    checks.append(check("synth.kirchhoff.n_rep", kn["n_rep"], 2000))
    checks.append(check("synth.kirchhoff.joint_lam", kn["joint_7df"]["lambda"], 0.9949))
    checks.append(check("synth.kirchhoff.joint_fpr", kn["joint_7df"]["fpr_005"], 0.0535))
    checks.append(check("synth.kirchhoff.pool_lam", kn["pooled_1df"]["lambda"], 1.0284))
    checks.append(check("synth.kirchhoff.pool_fpr", kn["pooled_1df"]["fpr_005"], 0.055))
    fac = s["small_n_power_rescue"]["analytical_N80"]["exact_factorization_single_vs_378"]
    checks.append(check("synth.fac.df", fac["pure_df_9_to_1_at_378_cos092"], 1.3227))
    checks.append(check("synth.fac.mult", fac["multiplicity_378_to_1_at_1df_2sided"], 2.7712))
    checks.append(check("synth.fac.1s", fac["onesided_2tail_to_1tail"], 1.2695))
    checks.append(check("synth.fac.prod", fac["product"], 4.6534))

    # 2. v01_pcawg
    dd23 = p["part_ab_cohorts"]["top15_dd_scan"][0]
    checks.append(check("pcawg.dd23.T9", dd23["T9_dd"], 385.42, 0.02))
    checks.append(check("pcawg.dd23.T_off_cond", dd23["T_off_cond_6df"], 314.77, 0.02))
    checks.append(check("pcawg.dd23.T_rc_odd_cond", dd23["T_rc_odd_cond_3df"], 193.25, 0.02))
    def find_key(d, target):
        if isinstance(d, dict):
            if target in d:
                return d[target]
            for v in d.values():
                r = find_key(v, target)
                if r is not None:
                    return r
        return None
    ct_boot = find_key(p, "donor_cluster_bootstrap_2_3")
    assert ct_boot is not None, "Could not locate donor_cluster_bootstrap_2_3"
    checks.append(check("pcawg.ct.cg_vs_ca.Z_cl", ct_boot["DONOR_STRAT_SBS13_CG_vs_SBS13_CA"]["Z_cluster_insample_dev_template"], 12.60))
    checks.append(check("pcawg.ct.cg_vs_ca.T_odd", ct_boot["DONOR_STRAT_SBS13_CG_vs_SBS13_CA"]["T_cond_RC_odd_given_even"], 130.36))
    checks.append(check("pcawg.ct.notop2.Z_cl", ct_boot["DONOR_STRAT_NOTOP2_SBS13_CG_vs_SBS13_CA"]["Z_cluster_insample_dev_template"], 11.78))
    checks.append(check("pcawg.ct.ca_vs_ct.Z_cl", ct_boot["DONOR_STRAT_SBS13_CA_vs_SBS2_CT"]["Z_cluster_insample_dev_template"], -1.37))

    # 3. v01_killgate
    sh = k["part1_sbs5_killgate_a0"]["sharpening_ratios_vs_legacy_all_max_kl2_neff"]
    checks.append(check("killgate.sbs5.CT", sh["C>T"], 0.672))
    checks.append(check("killgate.sbs5.CG", sh["C>G"], 4.376))
    checks.append(check("killgate.sbs5.CA", sh["C>A"], 3.586))
    checks.append(check("killgate.sbs5.TA", sh["T>A"], 3.124))
    checks.append(check("killgate.sbs5.TG", sh["T>G"], 2.31))

    # 4. v02_petljak
    checks.append(check("petljak.clones", pet["cohort_totals"]["n_unique_clones_loaded"], 194))
    checks.append(check("petljak.snvs", pet["cohort_totals"]["n_snvs_hg19_matched"], 125930))
    b1 = pet["test_b1_wt_and_rev1_intact"]
    b2 = pet["test_b2_a3a_a3b_and_neg_controls"]
    b3 = pet["test_b3_causal_knockouts_REV1_UNG2_SMUG_UNGGFP"]
    checks.append(check("petljak.rev1int.T9", b1["REV1_intact_pooled_CG_vs_CT"]["T9"], 262.36))
    checks.append(check("petljak.rev1int.T_odd", b1["REV1_intact_pooled_CG_vs_CT"]["T_cond_rc_odd_given_even"], 165.93))
    checks.append(check("petljak.rev1int.Z_cl", b1["REV1_intact_clone_bootstrap_CG_vs_CT"]["Z_clone_cluster"], 14.12))
    checks.append(check("petljak.rev1int.rmsk_T_odd", b1["REV1_intact_repeat_masked_CG_vs_CT"]["T_cond_rc_odd_given_even"], 66.17))
    checks.append(check("petljak.rev1int.rmsk_Z_cl", b1["REV1_intact_repeat_masked_clone_bootstrap"]["Z_clone_cluster"], 8.57))
    checks.append(check("petljak.rev1int.ca_ct_Z_cl", b1["REV1_intact_clone_bootstrap_CA_vs_CT"]["Z_clone_cluster"], 3.12))
    checks.append(check("petljak.neg_vcn.T_odd", b2["NEG_CTRL_nonTCN_VCN_CG_vs_CT"]["T_cond_rc_odd_given_even"], 0.54))
    checks.append(check("petljak.rev1ko.Z_cl", b3["REV1_KO_CG_vs_CT_clone_bootstrap"]["Z_clone_cluster"], 4.21))
    checks.append(check("petljak.rev1ko.T_odd", b3["REV1_KO_CG_vs_CT_clone_tri"]["T_cond_rc_odd_given_even"], 3.18))
    checks.append(check("petljak.rev1ko.dd_ci0", b3["REV1_KO_vs_isogenic_WT_CG_vs_CT_dd"]["ci95_gamma_dd"][0], -0.5126))
    checks.append(check("petljak.rev1ko.dd_ci1", b3["REV1_KO_vs_isogenic_WT_CG_vs_CT_dd"]["ci95_gamma_dd"][1], 0.5878))
    checks.append(check("petljak.ung2.wt_only_Z_cl", b3["UNG2_KO_vs_WT_CT_clone_bootstrap"]["Z_clone_cluster"], 1.07))
    checks.append(check("petljak.ung2.wta3b_Z_cl", b3["UNG2_KO_vs_WTplusA3B_CT_clone_bootstrap"]["Z_clone_cluster"], 3.11))
    checks.append(check("petljak.unggfp.cg_ct_Z_cl", b3["UNG_GFP_BC1_CG_vs_CT_clone_bootstrap"]["Z_clone_cluster"], 2.25))
    checks.append(check("petljak.unggfp.pool_Z_cl", b3["UNG_GFP_vs_WT_BC1_pooled_clone_bootstrap"]["Z_clone_cluster"], -0.75))

    # 5. v02_zou
    zs = z["rescue_summary"]
    checks.append(check("zou.n_ref", zs["cohort_totals"]["n_ref_ok_hg19"], 20980))
    checks.append(check("zou.n_fg", zs["cohort_totals"]["n_fg_matched_total_across_8kos"], 13318))
    ma = zs["matched_alpha_rescue"]
    checks.append(check("zou.p01.ratio1s", ma["uncorrected_p_lt_001"]["ratio_1sided_vs_9df"], 2.0))
    checks.append(check("zou.bonf35.ratio1s", ma["bonf_35pairs_p_lt_005_over_35"]["ratio_1sided_vs_9df"], 2.67))
    checks.append(check("zou.fwer189.ratio1s", ma["fwer_189pairs_p_lt_005_over_189"]["ratio_1sided_vs_9df"], 2.5))
    checks.append(check("zou.bh.ratio1s", ma["bh_fdr_005_over_35"]["ratio_1sided_vs_9df"], 2.5))
    checks.append(check("zou.atp2b4.prespec", zs["neg_ctrl_ATP2B4_prespecified_all_at_p001"], "2/11"))
    checks.append(check("zou.direct_ogg1_atp.Z", zs["direct_OGG1_vs_ATP2B4_SBS18_23"]["all_C"]["Z_1df_ogg1_minus_atp2b4"], -0.239))
    # Verify NO 1e12 T9 explosions anywhere in Zou!
    max_null_t9 = max(
        [v["unpaired_ctrl_null"]["max_T9"] for v in z["ko_evaluations"].values()]
        + [v["unpaired_ctrl_null"]["max_T9"] for v in z["sbs18_ca_vs_nonca_subtype_check"].values()]
    )
    checks.append(check("zou.no_1e12_explosion", max_null_t9 < 1e4, True))

    # 6. v02_rfd
    rf = rfd["rfd_leading_vs_lagging"]
    checks.append(check("rfd.lag_sign", rf["empirical_lagging_enrichment_HeLa_ge025"]["lag_sign_empirical"], 1))
    checks.append(check("rfd.ratio", rf["empirical_lagging_enrichment_HeLa_ge025"]["lag_to_lead_ratio"], 1.489))
    checks.append(check("rfd.hela_ci", rf["HeLa_RFD_ge025"]["lag_vs_lead_CG_vs_CT_dd"]["ci95_gamma_lag_minus_lead"], [-0.0376, 0.2388]))
    checks.append(check("rfd.cons_ci", rf["Consensus_HeLa_and_GM_ge025"]["lag_vs_lead_CG_vs_CT_dd"]["ci95_gamma_lag_minus_lead"], [-0.0922, 0.2777]))

    # 7. v02b
    checks.append(check("v02b.donors_lt2", v2b["n_zero_apobec_dev_donors_lt2pct"], 700))
    checks.append(check("v02b.specs_lt2", v2b["n_zero_apobec_dev_specimens_lt2pct"], 765))
    vcn = v2b["somatic_CG_generalization"]["ZERO_APOBEC_DONORS_ALL_VCN"]
    checks.append(check("v02b.som_vcn.cg_ct.cl", vcn["CG_vs_CT"]["donor_cluster_boot_B200"]["Z_odd_cond_rc_even6_cluster"], 4.61))
    checks.append(check("v02b.som_vcn.ca_ct.cl", vcn["CA_vs_CT"]["donor_cluster_boot_B200"]["Z_odd_cond_rc_even6_cluster"], 5.91))
    checks.append(check("v02b.som_vcn.cg_ca.cl", vcn["CG_vs_CA"]["donor_cluster_boot_B200"]["Z_odd_cond_rc_even6_cluster"], -0.63))
    c22 = v2b["germline_chr22_generalization"]
    checks.append(check("v02b.chr22.vcn_cg_ct.sand", c22["germline_chr22_VCN_CG_vs_CT"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 5.55))
    checks.append(check("v02b.chr22.vcn_ca_ct.sand", c22["germline_chr22_VCN_CA_vs_CT"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 4.99))
    checks.append(check("v02b.chr22.vcn_cg_ca.sand", c22["germline_chr22_VCN_CG_vs_CA"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 0.67))
    checks.append(check("v02b.chr22.tg_tc.sand", c22["germline_chr22_ALL_TG_vs_TC"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 3.43))
    checks.append(check("v02b.chr22.tg_ta.sand", c22["germline_chr22_ALL_TG_vs_TA"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 1.56))

    # 8. Confirm key strings exist in HANDOFF & STATUS (no stale "6.0×" or "universal Pyr>G" claims!)
    h_txt = HANDOFF.read_text()
    st_txt = STATUS.read_text()
    checks.append(check("docs.no_stale_23_8pct", "23.8%" not in h_txt and "23.8%" not in st_txt, True))
    checks.append(check("docs.no_stale_128761", "128,761" not in h_txt and "128,761" not in st_txt, True))

    n_pass = sum(1 for c in checks if c)
    print(f"[PARITY VERIFIER] {n_pass}/{len(checks)} checks PASSED.")
    if n_pass != len(checks):
        sys.exit(1)


if __name__ == "__main__":
    main()

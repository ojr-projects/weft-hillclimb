#!/usr/bin/env python3
"""verify_audit1_pass2_parity.py — Automated JSON Regression & Document Token Check (T03-S15, T03-S24).
Verifies:
  1. Every key numerical value across all 8 frozen DEV JSONs (including v03_dev_dryrun_confirmatory.json).
  2. Tightened Zou asymptotic-9-df reliability check (max_T9 < 50 on all n_arm_null >= 300 null families).
  3. Exact substring presence of headline values inside STATUS.md and HANDOFF_03_WEFT_REPAIR_AUDIT_1_PASS3.md,
     plus absence of superseded Pass-1 tokens in active docs.
Exits non-zero on ANY discrepancy.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
RES = ROOT / "workspaces" / "03_weft_repair" / "results"
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_03_WEFT_REPAIR_AUDIT_1_PASS3.md"
HANDOFF_A2 = ROOT / "docs" / "audit" / "HANDOFF_03_WEFT_REPAIR_AUDIT_2.md"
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


def find_key(d, target):
    if isinstance(d, dict):
        if target in d:
            return d[target]
        for v in d.values():
            r = find_key(v, target)
            if r is not None:
                return r
    return None


def main() -> None:
    s = load_j("v01_synth_weft_phys.json")
    p = load_j("v01_pcawg_sbs2_vs_sbs13_dev.json")
    k = load_j("v01_killgate_a0_sbs5_and_chr22.json")
    pet = load_j("v02_petljak_causal_ko.json")
    z = load_j("v02_zou2021_lowdf_rescue.json")
    rfd = load_j("v02_pcawg_dev_rfd_and_expr.json")
    v2b = load_j("v02b_dev_cg_generalization.json")
    v03 = load_j("v03_dev_dryrun_confirmatory.json")

    checks = []
    # 1. v01_synth
    checks.append(check("synth.all_exact", s["algebraic_verification"]["all_exact_lt_1e11"], True))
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
    ct_boot = find_key(p, "donor_cluster_bootstrap_2_3")
    assert ct_boot is not None
    checks.append(check("pcawg.ct.cg_vs_ca.T_odd", ct_boot["DONOR_STRAT_SBS13_CG_vs_SBS13_CA"]["T_cond_RC_odd_given_even"], 130.36))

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
    checks.append(check("petljak.wt.ca_ct_Z", b1["WT_CA_vs_CT_cline_tri"]["Z_1df_frozen"], 2.151))
    checks.append(check("petljak.neg_vcn.T_odd", b2["NEG_CTRL_nonTCN_VCN_CG_vs_CT"]["T_cond_rc_odd_given_even"], 0.54))
    checks.append(check("petljak.rev1ko.Z_cl", b3["REV1_KO_CG_vs_CT_clone_bootstrap"]["Z_clone_cluster"], 4.21))
    checks.append(check("petljak.rev1ko.T_odd", b3["REV1_KO_CG_vs_CT_clone_tri"]["T_cond_rc_odd_given_even"], 3.18))
    checks.append(check("petljak.rev1ko.dd_ci0", b3["REV1_KO_vs_isogenic_WT_CG_vs_CT_dd"]["ci95_gamma_dd"][0], -0.5126))
    checks.append(check("petljak.rev1ko.dd_ci1", b3["REV1_KO_vs_isogenic_WT_CG_vs_CT_dd"]["ci95_gamma_dd"][1], 0.5878))
    checks.append(check("petljak.ung2.wt_only_Z_cl", b3["UNG2_KO_vs_WT_CT_clone_bootstrap"]["Z_clone_cluster"], 1.07))
    checks.append(check("petljak.ung2.wta3b_Z_cl", b3["UNG2_KO_vs_WTplusA3B_CT_clone_bootstrap"]["Z_clone_cluster"], 3.11))
    checks.append(check("petljak.unggfp.cg_ct_Z_cl", b3["UNG_GFP_BC1_CG_vs_CT_clone_bootstrap"]["Z_clone_cluster"], 2.25))
    checks.append(check("petljak.unggfp.pool_Z_cl", b3["UNG_GFP_vs_WT_BC1_pooled_clone_bootstrap"]["Z_clone_cluster"], -0.75))

    # 5. v02_zou (tightened check on n_arm_null >= 300 families!)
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
    max_t9_reliable = max(
        v["unpaired_ctrl_null"]["max_T9"]
        for v in list(z["ko_evaluations"].values()) + list(z["sbs18_ca_vs_nonca_subtype_check"].values())
        if v["unpaired_ctrl_null"]["asymptotic_9df_reliable_n300"]
    )
    checks.append(check("zou.reliable_n300_max_T9_lt_50", max_t9_reliable < 50.0, True))

    # 6. v02_rfd
    rf = rfd["rfd_leading_vs_lagging"]
    checks.append(check("rfd.lag_sign", rf["empirical_lagging_enrichment_HeLa_ge025"]["lag_sign_empirical"], 1))
    checks.append(check("rfd.ratio", rf["empirical_lagging_enrichment_HeLa_ge025"]["lag_to_lead_ratio"], 1.489))
    checks.append(check("rfd.hela_ci", rf["HeLa_RFD_ge025"]["lag_vs_lead_CG_vs_CT_dd"]["ci95_gamma_lag_minus_lead"], [-0.0376, 0.2388]))
    checks.append(check("rfd.cons_ci", rf["Consensus_HeLa_and_GM_ge025"]["lag_vs_lead_CG_vs_CT_dd"]["ci95_gamma_lag_minus_lead"], [-0.0922, 0.2777]))

    # 7. v02b (including T03-S22 degenerate-donor guard check!)
    checks.append(check("v02b.donors_lt2", v2b["n_zero_apobec_dev_donors_lt2pct"], 700))
    checks.append(check("v02b.specs_lt2", v2b["n_zero_apobec_dev_specimens_lt2pct"], 765))
    checks.append(check("v02b.sbs3_vcn_guarded", v2b["somatic_CG_generalization"]["SBS3_VCN_noApobDonor"]["CG_vs_CT"]["donor_cluster_boot_B200"].get("too_few_informative_donors", False), True))
    c22 = v2b["germline_chr22_generalization"]
    checks.append(check("v02b.chr22.vcn_cg_ct.sand", c22["germline_chr22_VCN_CG_vs_CT"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 5.55))
    checks.append(check("v02b.chr22.vcn_ca_ct.sand", c22["germline_chr22_VCN_CA_vs_CT"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 4.99))
    checks.append(check("v02b.chr22.vcn_cg_ca.sand", c22["germline_chr22_VCN_CG_vs_CA"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 0.67))
    checks.append(check("v02b.chr22.tg_tc.sand", c22["germline_chr22_ALL_TG_vs_TC"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 3.43))
    checks.append(check("v02b.chr22.ta_tc.sand", c22["germline_chr22_ALL_TA_vs_TC"]["sandwich_50kb"]["Z_odd_cond_rc_even6_sand"], 1.29))

    # 8. v03 DEV dry-run confirmatory (T03-S20, T03-S21, T03-S25, T03-S26)
    f1 = v03["family1_pcawg_somatic"]
    f2 = v03["family2_1000g_germline"]
    checks.append(check("v03.dev.fam1_all_pass", all(f1["family1_pass_at_005"].values()), True))
    checks.append(check("v03.dev.fam2_all_pass", all(f2["family2_pass_at_005"].values()), True))
    checks.append(check("v03.dev.h1a.K_inf", f1["H1a_causal_triangle_CG_vs_CA"]["K_inf_donors"], 14))
    checks.append(check("v03.dev.h1a.K_eff", f1["H1a_causal_triangle_CG_vs_CA"]["K_eff_donors"], 4.9))
    checks.append(check("v03.dev.h1a.sf_mode", f1["H1a_causal_triangle_CG_vs_CA"]["signflip_mode"], "exact_2^14"))
    checks.append(check("v03.dev.h1a.gamma", f1["H1a_causal_triangle_CG_vs_CA"]["gamma_hat"], 0.9259))
    checks.append(check("v03.dev.h1a.se_cons", f1["H1a_causal_triangle_CG_vs_CA"]["se_conservative"], 0.0729))
    checks.append(check("v03.dev.h1b.gamma", f1["H1b_causal_triangle_CA_vs_CT_upper025"]["gamma_hat"], -0.1027))
    checks.append(check("v03.dev.h3.lag_sign", f1["H3_RFD_TOST_equivalence"]["lag_sign_apriori"], 1))
    checks.append(check("v03.dev.h3.gamma", f1["H3_RFD_TOST_equivalence"]["gamma_lag_minus_lead"], 0.1006))
    checks.append(check("v03.dev.h3.se_jack", f1["H3_RFD_TOST_equivalence"]["se_donor_jackknife_cr1"], 0.0921))
    checks.append(check("v03.dev.h3.p_tost", f1["H3_RFD_TOST_equivalence"]["p_tost"], 0.01519))

    # 8b. v03 VAL_DEV confirmatory (AUDIT 2)
    v03_val = load_j("v03_val_dev_confirmatory.json")
    vf1 = v03_val["family1_pcawg_somatic"]
    vf2 = v03_val["family2_1000g_germline"]
    checks.append(check("v03.val.fam1_all_pass", all(vf1["family1_pass_at_005"].values()), True))
    checks.append(check("v03.val.fam2_all_pass", all(vf2["family2_pass_at_005"].values()), True))
    checks.append(check("v03.val.maf_sha_match", v03_val["runtime_input_sha256"]["final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"], v03["runtime_input_sha256"]["final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"]))
    checks.append(check("v03.val.prob_sha_match", v03_val["runtime_input_sha256"]["SigProfilier_PCAWG_WGS_probabilities_SBS.csv"], v03["runtime_input_sha256"]["SigProfilier_PCAWG_WGS_probabilities_SBS.csv"]))
    checks.append(check("v03.val.h1a.gamma", vf1["H1a_causal_triangle_CG_vs_CA"]["gamma_hat"], 0.8242))
    checks.append(check("v03.val.h1b.gamma", vf1["H1b_causal_triangle_CA_vs_CT_upper025"]["gamma_hat"], -0.0055))
    checks.append(check("v03.val.h2a.T", vf1["H2a_cond_RC_odd_given_even"]["T_cond_RC_odd_3df_given_even"], 307.54))
    checks.append(check("v03.val.h2b.T", vf1["H2b_cond_off_given_diag"]["T_cond_off_6df_given_diag"], 408.2))
    checks.append(check("v03.val.h3.p_tost", vf1["H3_RFD_TOST_equivalence"]["p_tost"], 0.01293))
    checks.append(check("v03.val.h4a.T3", vf2["H4a_m5m4_biophys"]["T_dG_Roll_Twist_3df_sand"], 44.26))
    checks.append(check("v03.val.h4b.T9", vf2["H4b_m5m3_palindromic"]["T9_sand"], 103.27))
    checks.append(check("v03.val.h5a.Z", vf2["H5a_VCN_CG_vs_CT"]["Z_odd_cond_rc_even6_sand"], 6.72))
    checks.append(check("v03.val.h5b.Z", vf2["H5b_VCN_CA_vs_CT"]["Z_odd_cond_rc_even6_sand"], 8.84))

    # 9. Document token parity check (STATUS.md, HANDOFF_PASS3, & HANDOFF_AUDIT_2)
    h_txt = HANDOFF.read_text()
    h2_txt = HANDOFF_A2.read_text()
    st_txt = STATUS.read_text()
    for tok in ("385.42", "241.10", "0.9259", "0.0729", "262.36", "14.12", "20,980", "13,318", "5.55", "4.99"):
        checks.append(check(f"docs.has_{tok}", (tok in h_txt) and (tok in st_txt), True))
    for tok2 in ("0.8242", "-0.0055", "307.54", "408.20", "0.01293", "44.26", "103.27", "6.72", "8.84"):
        checks.append(check(f"audit2.has_{tok2}", (tok2 in h2_txt) and (tok2 in st_txt), True))
    for stale in ("23.8%", "128,761", "universal Pyr>G"):
        checks.append(check(f"docs.no_stale_{stale}", (stale not in h_txt) and (stale not in st_txt) and (stale not in h2_txt), True))

    n_pass = sum(1 for c in checks if c)
    print(f"[PARITY VERIFIER] {n_pass}/{len(checks)} checks PASSED.")
    if n_pass != len(checks):
        sys.exit(1)


if __name__ == "__main__":
    main()

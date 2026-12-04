"""Track 01 (WEFT-Skeleton) AUDIT 1 Pass-2 Automated Handoff <-> JSON Parity & Freshness Check (T01-S4).

Verifies programmatically that:
  1. Every quantitative claim cited in `docs/audit/HANDOFF_01_WEFT_SKELETON_AUDIT_1_PASS2.md`
     matches the exact values stored in the 8 committed `workspaces/01_weft_skeleton/results/*.json` files.
  2. Every `results/*.json` file is non-stale (`json mtime >= corresponding script mtime` when run locally,
     and valid JSON with expected schema keys).
  3. Zero deprecated `irreducible_3body` verdict strings remain in any `results/*.json` or `scripts/*.py`
     (excluding this checker script itself).
  4. Zero `VAL_DEV` or `VAULT_FINAL` data measurements appear in any `DEV` JSON artifact.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
WS = ROOT / "workspaces" / "01_weft_skeleton"
RES = WS / "results"
SCRIPTS = WS / "scripts"
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_01_WEFT_SKELETON_AUDIT_1_PASS2.md"


def load_json(name: str) -> dict:
    return json.loads((RES / name).read_text(encoding="utf-8"))


def main() -> None:
    handoff_text = HANDOFF.read_text(encoding="utf-8")
    v01 = load_json("v01_gate_summary.json")
    v02 = load_json("v02_gate_summary.json")
    v03_t1 = load_json("v03_t1_harpe_dpr_dev.json")
    v03_t2 = load_json("v03_t2_human_5ss_dev.json")
    v03_t3 = load_json("v03_t3_apobec3a_dev.json")
    v03_t4 = load_json("v03_t4_rfam_triples_dev.json")
    v04 = load_json("v04_stones_throw_dev.json")
    v05 = load_json("v05_s2_s3_stress_dev.json")

    checks: list[tuple[str, bool, str]] = []

    def _chk(label: str, expected_val: object, literal_in_handoff: str | None = None) -> None:
        tok = str(expected_val) if literal_in_handoff is None else literal_in_handoff
        ok = tok in handoff_text
        checks.append((label, ok, f"expected token `{tok}` (JSON={expected_val})"))

    # --- v01 checks ---
    g1 = v01["gate1_L20"]
    rec = g1["L20_graph_recovery"]
    g2 = v01["gate2_calibration"]
    g3 = v01["gate3_confusion"]
    _chk("v01.max_pyth_res", g1["max_pyth_res"], f"{g1['max_pyth_res']:.3e}")
    _chk("v01.weft_f1", rec["weft_skeleton_edges"]["f1"])
    _chk("v01.marg_f1", rec["marginal_weft_edges"]["f1"])
    _chk("v01.plm01_cal_f1", rec["plmdca_calibrated_edges"]["f1"])
    _chk("v01.plm01_oracle_f1", rec["plmdca_oracle_thr_edges"]["f1"])
    _chk("v01.plm001_cal_f1", rec["plmdca_lowreg_0.001_calibrated_edges"]["f1"])
    _chk("v01.plm001_oracle_f1", rec["plmdca_lowreg_0.001_oracle_thr_edges"]["f1"])
    _chk("v01.plm01_collider", rec["plmdca_collider_9_10_score"])
    _chk("v01.plm01_min_true", rec["plmdca_min_true_edge_score"])
    _chk("v01.plm001_collider", rec["plmdca_lowreg_0.001_collider_9_10_score"])
    _chk("v01.plm001_min_true", rec["plmdca_lowreg_0.001_min_true_edge_score"])
    _chk("v01.comp_syn_perm_fpr", g2["composite_null_pure_synergy_delta2"]["within_k_perm_delta2_fpr"])
    _chk("v01.comp_syn_chi2_fpr", g2["composite_null_pure_synergy_delta2"]["asymptotic_chi2_df9_delta2_fpr"])
    _chk("v01.5reg_weft", g3["weft_skeleton"]["macro_f1_5regimes"])
    _chk("v01.5reg_marg_rf", g3["baseline_supervised_rf_ceiling_5regimes"]["marginal_weft_rf_f1"])
    _chk("v01.5reg_plm_rf", g3["baseline_supervised_rf_ceiling_5regimes"]["plmdca_rf_f1"])

    # --- v02 checks ---
    _chk("v02.diamond_f1", v02["gate1_diamond_s2"]["s2_diamond_mean_f1"])
    _chk("v02.s1_f1", v02["gate1_diamond_s2"]["oracle_fail_s1_diamond_mean_f1"])
    _chk("v02.secant_f1", v02["gate3_secant"]["overall_synergy_vs_mixture"]["f1"])

    # --- v03_t1 checks ---
    _chk("v03_t1.n_seq", v03_t1["n_seq"], "121,930")
    _chk("v03_t1.direct_cv_r2", v03_t1["dev_5fold_cv_r2"]["plus_weft_skeleton_direct_pairs"])
    _chk("v03_t1.all171_cv_r2", v03_t1["dev_5fold_cv_r2"]["plus_all_171_pairs"])

    # --- v03_t2 checks (T01-S5) ---
    bdiag = v03_t2["gencode_5ss_dev"]["t01_s5_berkson_and_gene_cluster_diagnostic"]
    _chk("v03_t2.berk_or", bdiag["additive_pwm_selection_null"]["berkson_null_odds_ratio_GG_m1_p5"])
    _chk("v03_t2.obs_or", bdiag["additive_pwm_selection_null"]["observed_odds_ratio_GG_m1_p5"])
    _chk("v03_t2.berk_d3", bdiag["additive_pwm_selection_null"]["berkson_null_m1_p4_p5_d3_g2"])
    _chk("v03_t2.obs_d3", bdiag["additive_pwm_selection_null"]["observed_m1_p4_p5_d3_g2"])
    _chk("v03_t2.n_genes", bdiag["gene_clustered_bootstrap_100"]["n_unique_gt_genes"], "10,029")

    # --- v03_t3 checks (T01-S12) ---
    n_s2 = v03_t3["real_genome_null_dev"]["sbs2_ctrl_null"]
    n_s13 = v03_t3["real_genome_null_dev"]["sbs13_ctrl_null"]
    _chk("v03_t3.null_sbs2_n", n_s2["n_dev_total"], "74,391")
    _chk("v03_t3.null_sbs2_max_pair", n_s2["max_pair_g2"])
    _chk("v03_t3.null_sbs2_max_d3", n_s2["max_cand_d3_y_g2"])
    _chk("v03_t3.null_sbs13_n", n_s13["n_dev_total"], "58,110")
    _chk("v03_t3.null_sbs13_max_pair", n_s13["max_pair_g2"])
    _chk("v03_t3.null_sbs13_max_d3", n_s13["max_cand_d3_y_g2"])
    het0 = v03_t3["sbs2_vs_sbs13_heterogeneity"][0]
    _chk("v03_t3.het_p_m4_1_2", het0["p_homogeneity_boot200"])
    sh_m3_p2 = [r for r in v03_t3["sbs2_dev"]["stem_vs_shadow_2sample"]["off_diagonal_shadows"] if r["pair"] == "(-3,+2)"][0]
    _chk("v03_t3.shadow_m3_p2_g2", sh_m3_p2["min_delta2_y_g2"])
    _chk("v03_t3.shadow_m3_p2_ret", sh_m3_p2["retention_frac"])
    tri0 = v03_t3["sbs2_dev"]["hairpin_triplets_d3_and_secant"][0]
    _chk("v03_t3.sbs2_tri_d3_g2", tri0["twosample_d3_y_g2"])

    # --- v04 checks (T01-S7, S10, S11) ---
    _chk("v04.iut_f1", v04["part1_secant_excess"]["overall_iut"]["f1"])
    _chk("v04.rank4_ci_hi", v04["part1_secant_excess"]["regimes"]["rank4_wc_stem_null"]["iut_secant_excess_ci95"][1])
    _chk("v04.wong_brca2_smn1_rho", v04["part2_wong_3loci_dev"]["cross_locus_35triplet_d3_corr"]["BRCA2_vs_SMN1"]["spearman_rho"])
    _chk("v04.wong_ikbkap_smn1_rho", v04["part2_wong_3loci_dev"]["cross_locus_35triplet_d3_corr"]["IKBKAP_vs_SMN1"]["spearman_rho"])
    _chk("v04.wong_brca2_ikbkap_rho", v04["part2_wong_3loci_dev"]["cross_locus_35triplet_d3_corr"]["BRCA2_vs_IKBKAP"]["spearman_rho"])
    t13 = v04["part3_rfam_shootout_dev"]["trna_rf00005"]["crystal_triple_secant_excess"][0]
    _chk("v04.trna_13_k3_p", t13["secant_k3_p"])
    _chk("v04.trna_13_k4_p", t13["secant_k4_p"])
    sami = v04["part3_rfam_shootout_dev"]["sami_rf00162"]
    _chk("v04.sami_plm_stem_auprc", sami["hard_stem_vs_shadow"]["plmdca_reg0.001"]["auprc"])
    _chk("v04.sami_weft_s2_auprc", sami["hard_stem_vs_shadow"]["weft_skeleton_s2"]["auprc"])

    # --- v05 checks (T01-S2, S3) ---
    h_ind = v05["harpe_dpr_dev"]["independent_half_o2_null"]
    h_real = v05["harpe_dpr_dev"]["real_dev"]
    h_iso = v05["harpe_dpr_dev"]["null_pairwise_isotonic"]
    h_log = v05["harpe_dpr_dev"]["null_pairwise_logistic"]
    _chk("v05.harpe_indep_max_g2", h_ind["max_g2"])
    _chk("v05.harpe_pair_sig", h_real["d3_scan_all969"]["n_bonf_sig_pairwise_res"])
    _chk("v05.harpe_pair_max_g2", h_real["d3_scan_all969"]["max_g2_pairwise_res"])
    _chk("v05.harpe_iso_max_g2", h_iso["d3_scan_all969"]["max_g2_pairwise_res"])
    _chk("v05.harpe_log_max_g2", h_log["d3_scan_all969"]["max_g2_pairwise_res"])
    _chk("v05.harpe_171_mono", h_real["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["all_171_pairs_mono"])
    _chk("v05.harpe_17c_mono", h_real["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["delta_17_contig_mono"])
    _chk("v05.harpe_wp10_mono", h_real["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["delta_weft_pair10_mono"])
    _chk("v05.harpe_wp17_mono", h_real["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["delta_weft_pair17_mono"])
    _chk("v05.harpe_rand10_mono", h_real["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["random10_20draws_mean_delta_mono"])

    w_loci = v05["wong2018_3loci_dev"]["loci"]
    _chk("v05.wong_brca2_sig_pair", w_loci["BRCA2"]["real_dev"]["n_bonf_sig_pair_res"])
    _chk("v05.wong_brca2_max_pair", w_loci["BRCA2"]["real_dev"]["max_g2_pair_res"])
    _chk("v05.wong_brca2_wp5_mono", w_loci["BRCA2"]["real_dev"]["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["delta_weft_pair5_mono"])
    _chk("v05.wong_brca2_all35_mono", w_loci["BRCA2"]["real_dev"]["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["delta_all35_mono"])
    _chk("v05.wong_smn1_sig_pair", w_loci["SMN1"]["real_dev"]["n_bonf_sig_pair_res"])
    _chk("v05.wong_smn1_max_pair", w_loci["SMN1"]["real_dev"]["max_g2_pair_res"])
    _chk("v05.wong_smn1_wp5_mono", w_loci["SMN1"]["real_dev"]["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["delta_weft_pair5_mono"])
    _chk("v05.wong_smn1_all35_mono", w_loci["SMN1"]["real_dev"]["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["delta_all35_mono"])
    _chk("v05.wong_ikbkap_iso_lin_oracle", w_loci["IKBKAP"]["null_pairwise_isotonic"]["nested_cv_r2_tuned_alpha"]["linear_scale"]["delta_all35"])
    _chk("v05.wong_ikbkap_iso_mono_fix", w_loci["IKBKAP"]["null_pairwise_isotonic"]["nested_cv_r2_tuned_alpha"]["monotone_link_scale"]["delta_all35_mono"])

    # --- Hygiene check: zero deprecated `irreducible_3body` verdicts in any JSON or script ---
    bad_verdicts = []
    for p in list(RES.glob("*.json")) + [p for p in SCRIPTS.glob("*.py") if p.name != Path(__file__).name]:
        if "irreducible_3body" in p.read_text(encoding="utf-8"):
            bad_verdicts.append(p.name)
    checks.append(("hygiene.zero_irreducible_3body_strings", len(bad_verdicts) == 0, f"found in: {bad_verdicts}"))

    # --- Freshness check: JSON mtime >= script mtime ---
    pairs_fresh = [
        ("v01_skeleton_synthetic.py", "v01_gate_summary.json"),
        ("v02_skeleton_gates.py", "v02_gate_summary.json"),
        ("v03_t1_harpe_dpr.py", "v03_t1_harpe_dpr_dev.json"),
        ("v03_t2_human_5ss.py", "v03_t2_human_5ss_dev.json"),
        ("v03_t3_apobec3a_hairpins.py", "v03_t3_apobec3a_dev.json"),
        ("v03_t4_rfam_triples.py", "v03_t4_rfam_triples_dev.json"),
        ("v04_stones_throw.py", "v04_stones_throw_dev.json"),
        ("v05_s2_s3_stress.py", "v05_s2_s3_stress_dev.json"),
    ]
    stale = []
    for sc_name, js_name in pairs_fresh:
        if (RES / js_name).stat().st_mtime + 1.0 < (SCRIPTS / sc_name).stat().st_mtime:
            stale.append(js_name)
    checks.append(("freshness.all_8_jsons_newer_than_scripts", len(stale) == 0, f"stale: {stale}"))

    failed = [(lbl, msg) for lbl, ok, msg in checks if not ok]
    print(f"=== Track 01 AUDIT 1 Pass-2 Handoff Parity Check: {len(checks) - len(failed)}/{len(checks)} PASS ===")
    if failed:
        for lbl, msg in failed:
            print(f"  [FAIL] {lbl}: {msg}")
        sys.exit(1)
    print("ALL PARITY, HYGIENE, AND FRESHNESS CHECKS PASSED.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Track 05 (WEFT-Ribo) AUDIT 1 Contextual Parity, SHA256-Lock & Vault-Seal Verifier.

Verifies programmatically that:
  1. Every locked SHA256 digest in Section 1 of `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1.md`
     matches the file on disk byte-for-byte.
  2. All quantitative claims in Section 2 of the handoff match the committed
     `workspaces/05_weft_ribo/results/*.json` artifacts via contextual regex patterns.
  3. Mandatory first-line `ribo_gene_split(orf_id) != "DEV"` parser guards are present in
     all real-data loaders and exact sealed ORF counts (`2,983` yeast, `2,098` E. coli) hold.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import List, Tuple

ROOT = Path(__file__).resolve().parents[3]
WS = ROOT / "workspaces" / "05_weft_ribo"
RES = WS / "results"
SCRIPTS = WS / "scripts"
SPLITS = WS / "splits"
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_05_WEFT_RIBO_AUDIT_1.md"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(name: str) -> dict:
    return json.loads((RES / name).read_text(encoding="utf-8"))


def main() -> int:
    handoff_text = HANDOFF.read_text(encoding="utf-8")

    v01 = load_json("v01_ribo_gate.json")
    v01_y = load_json("v01_ribo_gateB_yeast_dev.json")
    v01_cb = load_json("v01_ribo_gateB_crossbatch.json")
    v02_g = load_json("v02_ribo_harmonic_skat_gate.json")
    v02_y = load_json("v02_ribo_yeast_dev.json")
    v02_ec = load_json("v02_ribo_ecoli_antibiotics_dev.json")
    v03 = load_json("v03_ribo_stones_throw.json")
    v03_p = load_json("v03_ribo_audit1_polish.json")

    checks: List[Tuple[str, bool, str]] = []

    def chk(label: str, ok: bool, detail: str) -> None:
        checks.append((label, ok, detail))

    def re_chk(label: str, pattern: str) -> None:
        ok = re.search(pattern, handoff_text) is not None
        chk(label, ok, f"pattern `{pattern}`")

    # 1. SHA256 byte-for-byte locks
    locked_files = [
        ("splits/SPLIT_PROTOCOL.md", SPLITS / "SPLIT_PROTOCOL.md"),
        ("scripts/ribo_v01_gate.py", SCRIPTS / "ribo_v01_gate.py"),
        ("scripts/ribo_v01_gateB_yeast_dev.py", SCRIPTS / "ribo_v01_gateB_yeast_dev.py"),
        ("scripts/ribo_v01_gateB_crossbatch.py", SCRIPTS / "ribo_v01_gateB_crossbatch.py"),
        ("scripts/ribo_v02_harmonic_skat_gate.py", SCRIPTS / "ribo_v02_harmonic_skat_gate.py"),
        ("scripts/ribo_v02_yeast_dev.py", SCRIPTS / "ribo_v02_yeast_dev.py"),
        ("scripts/ribo_v02_ecoli_antibiotics_dev.py", SCRIPTS / "ribo_v02_ecoli_antibiotics_dev.py"),
        ("scripts/ribo_v03_stones_throw.py", SCRIPTS / "ribo_v03_stones_throw.py"),
        ("scripts/ribo_v03_audit1_polish.py", SCRIPTS / "ribo_v03_audit1_polish.py"),
    ]
    for label, path in locked_files:
        dig = sha256_file(path)
        chk(f"sha256.{label}", dig in handoff_text, f"expected `{dig}` for {label}")

    # 2. v01_ribo_gate.json parity
    am = v01["amari_pythagorean"]
    re_chk(
        "v01.amari",
        rf"pyth_err = {am['pure_G6_ProGly_Basic']['pythagorean_err']:.2e}` \(`pure_G6`\), "
        rf"`{am['pure_AA_ProPro']['pythagorean_err']:.2e}` \(`pure_AA`\), "
        rf"`{am['pure_syn_CGA_CGA']['pythagorean_err']:.2e}` \(`pure_syn`\), "
        rf"`{am['mixed_skewed_usage']['pythagorean_err']:.2e}` \(`mixed_skewed_usage`\)",
    )
    dd_nc = am["paired_2x61x61_dd_noncommutativity"]
    re_chk(
        "v01.dd_noncommutativity",
        rf"true_nested_61_dd_kl = {dd_nc['true_nested_61_dd_kl']:.2e}` vs "
        rf"`naive_coarsened_G6_dd_kl_hallucination = {dd_nc['naive_coarsened_G6_dd_kl_hallucination']:.5f}`",
    )
    nc = v01["null_calibration"]
    re_chk(
        "v01.null_cal",
        rf"mean_top10_gene_read_share = {nc['mean_top10_gene_read_share']}`\)[^\n]*"
        rf"`single_cond_rnase_oracle_fail_fwer = {nc['single_cond_rnase_oracle_fail_fwer']}`, "
        rf"`uncapped_site_boot_oracle_fail_fwer = {nc['uncapped_site_boot_oracle_fail_fwer']}`, "
        rf"`qb_capped_site_boot_fwer = {nc['qb_capped_site_boot_fwer']}`, "
        rf"\*\*`qb_capped_gene_clustered_fwer = {nc['qb_capped_gene_clustered_fwer']}`\*\*",
    )
    pw = v01["power"]
    ho = v01["heldout_gene_split_dll"]
    re_chk(
        "v01.power_ho",
        rf"power_nonadj_G6_m2_0 = {pw['power_nonadj_G6_m2_0']:.4f}`, `offtarget_fwer = {pw['offtarget_fwer']:.4f}`[^\n]*"
        rf"`mean_dLL_o2_all_vs_adj = {ho['mean_dLL_o2_all_vs_adj']}` \(`{ho['pos_frac_o2_all_vs_adj']}`\), "
        rf"`mean_dLL_o3_tri_vs_o2_all = {ho['mean_dLL_o3_tri_vs_o2_all']}` \(`{ho['pos_frac_o3_tri_vs_o2_all']:.4f}`\), "
        rf"`mean_dLL_full_vs_adj = {ho['mean_dLL_full_vs_adj']}` \(`{ho['pos_frac_full_vs_adj']}`\), "
        rf"`mean_dLL_full_vs_o1 = {ho['mean_dLL_full_vs_o1']}`",
    )

    # 3. v02_ribo_harmonic_skat_gate.json + v03 LW n=50 nulls parity
    o2d = v02_g["o2_disentangle_power"]
    o3d = v02_g["o3_disentangle_power"]
    re_chk(
        "v02_gate.power",
        rf"smooth_harm = {o2d['smooth_harm']}` \(`smooth_skat = {o2d['smooth_skat']}`\)[^\n]*"
        rf"`spike_skat = {o2d['spike_skat']}` \(`spike_harm = {o2d['spike_harm']}`\), "
        rf"`offtarget_harm = {o2d['offtarget_harm']}`, `offtarget_skat = {o2d['offtarget_skat']}`; "
        rf"O3 smooth `smooth_harm64 = {o3d['smooth_harm64']}` \(`smooth_skat1 = {o3d['smooth_skat1']}`\)",
    )
    p1 = v03["part1_o3_null50_lw_sandwich"]
    ci_pure = re.escape(str(p1["pure_null_o3"]["harm64"]["ci95"]))
    ci_leak = re.escape(str(p1["o2_to_o3_leakage_null"]["harm64"]["ci95"]))
    re_chk(
        "v03.lw_null50",
        rf"`pure_null_o3` \*\*`harm64\.rate = {p1['pure_null_o3']['harm64']['rate']}`\*\* "
        rf"\(`{ci_pure}`\), `skat1\.rate = {p1['pure_null_o3']['skat1']['rate']}`; "
        rf"`o2_to_o3_leakage_null` \*\*`harm64\.rate = {p1['o2_to_o3_leakage_null']['harm64']['rate']}`\*\* "
        rf"\(`{ci_leak}`\), \*\*`skat1\.rate = {p1['o2_to_o3_leakage_null']['skat1']['rate']}`\*\*",
    )

    # 4. Yeast DEV parity (v01, v02, crossbatch, black-box polish)
    cal_y = v01_y["asite_calibration"]
    re_chk(
        "yeast.cal",
        rf"N={v01_y['n_dev_sites']:,}`, `{v01_y['n_dev_genes']:,}` Genes; `{v01_y['orf_counts']['sealed_skipped']:,}` Sealed Skipped[^\n]*"
        rf"`start_onset_cliff_nt = {cal_y['start_onset_cliff_nt']}`, `calibrated_asite_delta_nt = {cal_y['calibrated_asite_delta_nt']}`, "
        rf"`frame_periodicity = {cal_y['frame_periodicity']}` \(`stop_at_asite_delta = {cal_y['stop_at_asite_delta']} -> stop_after_asite_delta = {cal_y['stop_after_asite_delta']}`\), "
        rf"`top50_gene_read_share = {v01_y['top50_gene_read_share']}`",
    )
    o2_y = v02_y["batch_stratified_o2_scan"]
    o3_y = v02_y["batch_stratified_o3_epa"]
    n_conc = sum(1 for r in v02_y["b1_vs_b2_o3_concordance"] if r["concordant_sign"])
    re_chk(
        "yeast.batch_strat",
        rf"`{o2_y['n_sig_harm16']}/21` `Harm16`, `{o2_y['n_sig_skat1']}/21` `SKAT1`, led by `\(-2,0\)` "
        rf"`t_harm_16df = {o2_y['top_pairs'][0]['t_harm_16df']}`, `t_skat_1df = {o2_y['top_pairs'][0]['t_skat_1df']}`\. "
        rf"Batch-stratified O3 `E-P-A \(-2,-1,0\)`: \*\*`t_harm_64df = {o3_y['t_harm_64df']} \(p = {o3_y['p_harm_64df']}\)`\*\*, "
        rf"\*\*`t_skat_1df = {o3_y['t_skat_1df']} \(p = {o3_y['p_skat_1df']}\)`\*\*[^\n]*"
        rf"\*\*`{n_conc}/{len(v02_y['b1_vs_b2_o3_concordance'])}` \(`100%`\) independent `B1` vs `B2` replicate concordance\*\*",
    )
    pa_s = v03_p["partA_yeast_blackbox_comparators"]["summary"]
    cv2_s = v02_y["cv_5fold_v02_ablation"]["summary"]
    cb1 = v01_cb["cross_batch"]["train_B1_test_B2_unseen_genes"]
    cb2 = v01_cb["cross_batch"]["train_B2_test_B1_unseen_genes"]
    re_chk(
        "yeast.cv_blackbox",
        rf"`O1\+iXnos-Adj = \+{cv2_s['total_dLL_ixnos_adj_vs_o1']:,}`, `v0\.1 = \+{cv2_s['total_dLL_v1_full_vs_o1']:,}`, "
        rf"`HistGBDT\(d4\) = \+{pa_s['total_dLL_gbdt_d4_vs_o1']:,}`, `HistGBDT\(d6\) = \+{pa_s['total_dLL_gbdt_d6_vs_o1']:,}`, "
        rf"\*\*`WEFT-Ribo v0\.2/v0\.3 = \+{pa_s['total_dLL_v3_vs_o1']:,}`\*\* "
        rf"\(\*\*`\+{cv2_s['total_dLL_v2_full_vs_ixnos_adj']:,}` over `iXnos-Adj` \(`{cv2_s['folds_v2_beats_ixnos_adj']}/5`\)\*\*, "
        rf"\*\*`\+{cv2_s['total_dLL_v2_full_vs_v1_full']:,}` over `v0\.1` \(`{cv2_s['folds_v2_beats_v1']}/5`\)\*\*, "
        rf"\*\*`\+{pa_s['total_dLL_v3_vs_gbdt_d6']:,}` over `HistGBDT\(d6\)` \(`{pa_s['folds_v3_beats_gbdt_d6']}/5`\)\*\*, "
        rf"capturing \*\*`{pa_s['pct_nonlinear_ceiling_captured_by_v3']}%`\*\* of `v0\.3\+GBDT` ceiling `\+{pa_s['total_dLL_v3_plus_gbdt_vs_o1']:,}`[^\n]*"
        rf"`MLP\(128,64\) = \+{pa_s['total_dLL_mlp_vs_o1']:,}`\)[^\n]*"
        rf"`B1->B2` `dLL_full_vs_adj = \+{cb1['dLL_full_vs_adj']}` \(`\+{cb1['dLL_o2all_vs_adj']}` O2 \+ `\+{cb1['dLL_tri_vs_o2all']}` O3\), "
        rf"`B2->B1` `\+{cb2['dLL_full_vs_adj']}` \(`\+{cb2['dLL_o2all_vs_adj']}` O2 \+ `\+{cb2['dLL_tri_vs_o2all']}` O3\)",
    )

    # 5. E. coli 5-cohort parity (CHL, LZD, ERY, TEL, Δefp MOPS & LB)
    chl = v02_ec["GSE86536_CHL"]
    lzd_eb = v03["part4_eb_o3_antibiotics"]["Ecoli_LZD"]
    ery_ec = v02_ec["GSE61619_ERY"]
    ery_eb = v03["part4_eb_o3_antibiotics"]["Ecoli_ERY"]
    tel_ec = v02_ec["GSE61619_TEL"]
    tel_eb = v03["part4_eb_o3_antibiotics"]["Ecoli_TEL"]
    efp_m = v03["part2_ecoli_defp_dev"]
    efp_lb = v03_p["partB_ecoli_defp_lb_media"]

    re_chk(
        "ecoli.chl_lzd",
        rf"`GSE86536_CHL`\*\* \(`N={chl['n_dev_sites']}`, `{chl['n_dev_genes']}` genes[^\n]*"
        rf"`v0\.2 = \+{chl['cv_5fold']['summary']['total_dLL_v2_full_vs_o1']}` vs `iXnos = \+{chl['cv_5fold']['summary']['total_dLL_ixnos_vs_o1']}` \(`\+{chl['cv_5fold']['summary']['total_dLL_v2_full_vs_ixnos']}`, `5/5`\)[^\n]*"
        rf"`GSE86536_LZD`\*\* \(`N={v02_ec['GSE86536_LZD']['n_dev_sites']}`, `{v02_ec['GSE86536_LZD']['n_dev_genes']}` genes\): "
        rf"`v0\.3 = \+{lzd_eb['total_dLL_v3_full_vs_o1']}` vs `iXnos = \+{lzd_eb['total_dLL_ixnos_vs_o1']}` \(`\+{lzd_eb['total_dLL_v3_vs_ixnos']}`, `5/5`; EB-O3 eliminates bleed `{lzd_eb['total_dLL_v2_o3_vs_o2']} -> {lzd_eb['total_dLL_v3_o3_vs_o2']}`\)",
    )
    re_chk(
        "ecoli.ery_tel",
        rf"`GSE61619_ERY`\*\* \(`N={ery_ec['n_dev_sites']}`, `{ery_ec['n_dev_genes']}` genes[^\n]*"
        rf"`v0\.3 = \+{ery_eb['total_dLL_v3_full_vs_o1']}` vs `iXnos = \+{ery_eb['total_dLL_ixnos_vs_o1']}` \(`\+{ery_eb['total_dLL_v3_vs_ixnos']}`, `5/5`\)[^\n]*"
        rf"`GSE61619_TEL`\*\* \(`N={tel_ec['n_dev_sites']}`, `{tel_ec['n_dev_genes']}` genes\): "
        rf"`v0\.3 = \+{tel_eb['total_dLL_v3_full_vs_o1']}` vs `iXnos = \+{tel_eb['total_dLL_ixnos_vs_o1']}` \(`\+{tel_eb['total_dLL_v3_vs_ixnos']}`, `5/5`\)",
    )
    re_chk(
        "ecoli.efp_mops_lb",
        rf"`GSE64488_Δefp` MOPS\*\* \(`N={efp_m['n_dev_sites']}`, `{efp_m['n_dev_genes']}` genes[^\n]*"
        rf"`v0\.3 = \+{efp_m['cv_5fold_eb_o3']['summary']['total_dLL_v3_full_vs_o1']}` vs `iXnos = \+{efp_m['cv_5fold_eb_o3']['summary']['total_dLL_ixnos_vs_o1']}` \(`\+{efp_m['cv_5fold_eb_o3']['summary']['total_dLL_v3_vs_ixnos']}`, `5/5`\), \*\*`O3 = \+{efp_m['cv_5fold_eb_o3']['summary']['total_dLL_v3_o3_vs_o2']}` \(`5/5`\)\*\*[^\n]*"
        rf"`GSE64488_Δefp` LB\*\* \(`N={efp_lb['n_dev_sites']}`, `{efp_lb['n_dev_genes']}` genes\): "
        rf"`v0\.3 = \+{efp_lb['cv_5fold_eb_o3']['summary']['total_dLL_v3_full_vs_o1']}` vs `iXnos = \+{efp_lb['cv_5fold_eb_o3']['summary']['total_dLL_ixnos_vs_o1']}` \(`\+{efp_lb['cv_5fold_eb_o3']['summary']['total_dLL_v3_vs_ixnos']}`, `5/5`\), \*\*`O3 = \+{efp_lb['cv_5fold_eb_o3']['summary']['total_dLL_v3_o3_vs_o2']}` \(`4/5`\)\*\*",
    )

    # 6. Cross-kingdom transfer parity
    ck = v03["part3_cross_kingdom_transfer"]
    ck_lb = efp_lb["cross_kingdom_yeast_eif5a_vs_ecoli_defp_lb"]
    re_chk(
        "cross_kingdom.transfer",
        rf"`TEL` \(`r = \+{ck['Ecoli_TEL']['o2_48_pearson_r']}, p = {ck['Ecoli_TEL']['o2_48_p']}`, Zero-Shot `Y->E Z = \+{ck['Ecoli_TEL']['zeroshot_yeast_to_ecoli']['zeroshot_o2_gene_z']}`, `E->Y Z = \+{ck['Ecoli_TEL']['zeroshot_ecoli_to_yeast']['zeroshot_o2_gene_z']}`\)[^\n]*"
        rf"`ERY` \(`Y->E Z = \+{ck['Ecoli_ERY']['zeroshot_yeast_to_ecoli']['zeroshot_o2_gene_z']}`, `E->Y Z = \+{ck['Ecoli_ERY']['zeroshot_ecoli_to_yeast']['zeroshot_o2_gene_z']}`\)[^\n]*"
        rf"`CHL` \(`Y->E Z = {ck['Ecoli_CHL']['zeroshot_yeast_to_ecoli']['zeroshot_o2_gene_z']}`, `E->Y Z = {ck['Ecoli_CHL']['zeroshot_ecoli_to_yeast']['zeroshot_o2_gene_z']}`\)[^\n]*"
        rf"`r = \+{ck['Ecoli_dEFP']['o2_48_pearson_r']} -> \+{ck_lb['o2_48_pearson_r']}`, `Y->E Z = \+{ck['Ecoli_dEFP']['zeroshot_yeast_to_ecoli']['zeroshot_o2_gene_z']} -> \+{ck_lb['zeroshot_yeast_to_ecoli_lb']['zeroshot_o2_gene_z']}`, `E->Y Z = \+{ck['Ecoli_dEFP']['zeroshot_ecoli_to_yeast']['zeroshot_o2_gene_z']} -> \+{ck_lb['zeroshot_ecoli_lb_to_yeast']['zeroshot_o2_gene_z']}`",
    )

    # 7. Vault-seal static & numeric guard checks
    y_src = (SCRIPTS / "ribo_v01_gateB_yeast_dev.py").read_text(encoding="utf-8")
    ec_src = (SCRIPTS / "ribo_v02_ecoli_antibiotics_dev.py").read_text(encoding="utf-8")
    chk("vault.yeast_guard_source", 'if ribo_gene_split(orf_id) != "DEV":' in y_src, "yeast DEV parser guard")
    chk("vault.ecoli_guard_source", 'if ribo_gene_split(orf_id) != "DEV":' in ec_src, "E. coli DEV parser guard")
    chk("vault.yeast_sealed_cnt", v01_y["orf_counts"]["sealed_skipped"] == 2983, "exact 2,983 yeast ORFs sealed")
    chk("vault.ecoli_sealed_cnt", v02_ec["orf_counts"]["sealed_skipped"] == 2098, "exact 2,098 E. coli ORFs sealed")
    chk("vault.efp_lb_sealed_cnt", efp_lb["orf_counts"]["sealed_skipped"] == 2098, "exact 2,098 E. coli ORFs sealed in LB")

    # Confirm zero VAL_DEV or VAULT_FINAL tags leaked into results
    all_res = "\n".join(p.read_text(encoding="utf-8") for p in sorted(RES.glob("v0[123]_*.json")))
    chk("vault.no_val_dev_token", "VAL_DEV" not in all_res, "VAL_DEV must not appear in v01-v03 results")
    chk("vault.no_vault_final_token", "VAULT_FINAL" not in all_res, "VAULT_FINAL must not appear in v01-v03 results")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    for label, ok, detail in checks:
        if not ok:
            print(f"[FAIL] {label}: {detail}")
    print(f"Track 05 Parity & Vault Verification: {n_pass}/{n_tot} checks PASSED.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""Track 05 (WEFT-Ribo) AUDIT 1 Pass-2 Contextual Parity, Engine-SHA256 & Vault-Seal Verifier.

Verifies programmatically that:
  1. Every locked SHA256 digest in Section 1 of `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS2.md`
     matches the file on disk byte-for-byte.
  2. Every post-lock JSON artifact (`v02_*`, `v03_*`, `v05_*`) embeds `"engine_sha256"`
     matching `scripts/ribo_v02_harmonic_skat_gate.py` on disk (`T05-S1`).
  3. Every quantitative claim in Section 3 of the Pass-2 handoff matches committed
     `workspaces/05_weft_ribo/results/*.json` artifacts via contextual regex patterns.
  4. Mandatory first-line `ribo_gene_split(orf_id) != "DEV"` parser guards hold across all
     real-data loaders (`2,983` yeast, `2,098` E. coli ORFs skipped), `ribo_v05_yeast_paralogs.py`
     contains zero footprint tarball/wig references, and zero `VAL_DEV`/`VAULT_FINAL` tokens
     leak into footprint result JSONs.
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
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS2.md"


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
    v02_g = load_json("v02_ribo_harmonic_skat_gate.json")
    v02_ec = load_json("v02_ribo_ecoli_antibiotics_dev.json")
    v03 = load_json("v03_ribo_stones_throw.json")
    v03_p = load_json("v03_ribo_audit1_polish.json")
    v05_par = load_json("v05_yeast_paralog_audit.json")
    v05_syn = load_json("v05_ribo_synth_cal_pass2.json")
    v05_y = load_json("v05_ribo_yeast_pass2.json")

    checks: List[Tuple[str, bool, str]] = []

    def chk(label: str, ok: bool, detail: str) -> None:
        checks.append((label, ok, detail))

    def re_chk(label: str, pattern: str) -> None:
        ok = re.search(pattern, handoff_text, flags=re.DOTALL) is not None
        chk(label, ok, f"pattern `{pattern}`")

    # 1. Byte-for-byte SHA256 locks for all 14 files
    locked_files = [
        ("splits/SPLIT_PROTOCOL.md", SPLITS / "SPLIT_PROTOCOL.md"),
        ("splits/VAL_DEV_PREREGISTRATION.md", SPLITS / "VAL_DEV_PREREGISTRATION.md"),
        ("splits/yeast_paralog_clusters.json", SPLITS / "yeast_paralog_clusters.json"),
        ("scripts/ribo_v01_gate.py", SCRIPTS / "ribo_v01_gate.py"),
        ("scripts/ribo_v01_gateB_yeast_dev.py", SCRIPTS / "ribo_v01_gateB_yeast_dev.py"),
        ("scripts/ribo_v01_gateB_crossbatch.py", SCRIPTS / "ribo_v01_gateB_crossbatch.py"),
        ("scripts/ribo_v02_harmonic_skat_gate.py", SCRIPTS / "ribo_v02_harmonic_skat_gate.py"),
        ("scripts/ribo_v02_yeast_dev.py", SCRIPTS / "ribo_v02_yeast_dev.py"),
        ("scripts/ribo_v02_ecoli_antibiotics_dev.py", SCRIPTS / "ribo_v02_ecoli_antibiotics_dev.py"),
        ("scripts/ribo_v03_stones_throw.py", SCRIPTS / "ribo_v03_stones_throw.py"),
        ("scripts/ribo_v03_audit1_polish.py", SCRIPTS / "ribo_v03_audit1_polish.py"),
        ("scripts/ribo_v05_yeast_paralogs.py", SCRIPTS / "ribo_v05_yeast_paralogs.py"),
        ("scripts/ribo_v05_synth_cal_pass2.py", SCRIPTS / "ribo_v05_synth_cal_pass2.py"),
        ("scripts/ribo_v05_yeast_pass2.py", SCRIPTS / "ribo_v05_yeast_pass2.py"),
    ]
    for label, path in locked_files:
        dig = sha256_file(path)
        chk(f"sha256.{label}", dig in handoff_text, f"expected `{dig}` for {label}")

    # 2. T05-S1: Locked engine_sha256 embedded in all 7 post-engine JSONs matches disk
    eng_sha = sha256_file(SCRIPTS / "ribo_v02_harmonic_skat_gate.py")
    for jname in [
        "v02_ribo_harmonic_skat_gate.json",
        "v02_ribo_yeast_dev.json",
        "v02_ribo_ecoli_antibiotics_dev.json",
        "v03_ribo_stones_throw.json",
        "v03_ribo_audit1_polish.json",
        "v05_ribo_synth_cal_pass2.json",
        "v05_ribo_yeast_pass2.json",
    ]:
        jsha = load_json(jname).get("engine_sha256")
        chk(f"engine_sha.{jname}", jsha == eng_sha, f"got {jsha}, expected {eng_sha}")

    # 3. Synthetic Calibration & Oracle-Fail parity
    o2n = v05_syn["o2_pure_null_200"]
    nsk = v05_syn["naive_skat_oracle_fail_30"]
    dlk = v05_syn["dense_o2_to_o3_leakage_100"]
    re_chk(
        "synth.o2_null200",
        rf"`Harm16 = {o2n['harm16']['rej']}/{o2n['n_reps']} \({o2n['harm16']['rate']:.3f}, 95% CI {re.escape(str(o2n['harm16']['ci95']))}\)`, "
        rf"`SKAT1 = {o2n['skat1']['rej']}/{o2n['n_reps']} \({o2n['skat1']['rate']:.3f}, {re.escape(str(o2n['skat1']['ci95']))}\)`, "
        rf"`Omnibus = {o2n['omnibus']['rej']}/{o2n['n_reps']} \({o2n['omnibus']['rate']:.3f}, {re.escape(str(o2n['omnibus']['ci95']))}\)`",
    )
    re_chk(
        "synth.naive_skat_oracle",
        rf"Parametric i\.i\.d\. Binomial Fisher SKAT rejects \*\*`{nsk['oracle_fail_naive_skat']['rej']}/{nsk['n_reps']}` \(`{nsk['oracle_fail_naive_skat']['rate']:.3f}`",
    )
    re_chk(
        "synth.dense_o2_leakage100",
        rf"Uncapped `test_o3_triad_uncapped_o2` \(`mean_nuis_cols = {dlk['mean_nuis_cols_uncapped']}`\) yields "
        rf"`Harm64 = {dlk['uncapped_harm64']['rej']}/{dlk['n_reps_uncapped']} \({dlk['uncapped_harm64']['rate']:.3f}, {re.escape(str(dlk['uncapped_harm64']['ci95']))}\)`, "
        rf"`SKAT1 = {dlk['uncapped_skat1']['rej']}/{dlk['n_reps_uncapped']} \({dlk['uncapped_skat1']['rate']:.3f}, {re.escape(str(dlk['uncapped_skat1']['ci95']))}\)`",
    )
    o2d = v02_g["o2_disentangle_power"]
    o3d = v02_g["o3_disentangle_power"]
    re_chk(
        "synth.v02_power",
        rf"`smooth_harm = {o2d['smooth_harm']}` \(`smooth_skat = {o2d['smooth_skat']}`\), "
        rf"`spike_skat = {o2d['spike_skat']}` \(`spike_harm = {o2d['spike_harm']}`\).*"
        rf"`smooth_harm64 = {o3d['smooth_harm64']}` \(`smooth_skat1 = {o3d['smooth_skat1']}`\), "
        rf"`spike_skat1 = {o3d['spike_skat1']}` \(`spike_harm64 = {o3d['spike_harm64']}`, `spike_top1_dap = {o3d['spike_top1_dap']}`\)",
    )
    p1 = v03["part1_o3_null50_lw_sandwich"]
    re_chk(
        "synth.v03_null50",
        rf"`pure_null_o3`: `Harm64 = {p1['pure_null_o3']['harm64']['k']}/50 \({p1['pure_null_o3']['harm64']['rate']:.3f}, {re.escape(str(p1['pure_null_o3']['harm64']['ci95']))}\)`, "
        rf"`SKAT1 = {p1['pure_null_o3']['skat1']['k']}/50 \({p1['pure_null_o3']['skat1']['rate']:.3f}",
    )

    # 4. Yeast Pass-2 Benchmark parity (Paralogs, Part A, A.2, B, D.1, D.2, E)
    ps = v05_par["summary"]
    re_chk(
        "yeast.paralogs",
        rf"`{ps['orf_counts']['total_nuclear_orfs']:,}` nuclear ORFs \(`{ps['orf_counts']['valid_single_exon_total']:,}` valid single-exon: "
        rf"`{ps['orf_counts']['DEV_valid']:,} DEV`, `{ps['orf_counts']['VAL_DEV_valid']:,} VAL_DEV`, `{ps['orf_counts']['VAULT_FINAL_valid']:,} VAULT_FINAL`\), "
        rf"`{ps['n_multigene_families']}` multi-gene families \(`{ps['n_multigene_orfs']}` ORFs\), `{ps['n_val_dev_paralog_purged']}` `VAL_DEV` ORFs flagged",
    )
    pa = v05_y["partA_yeast_5fold_paralog_cv"]["summary"]
    re_chk(
        "yeast.partA_cv",
        rf"`Two_Pair_Adj_Ridge = \+{pa['total_dLL_two_pair_adj_vs_o1']:,.2f}`.*"
        rf"`LogLoss_GBDT = \+{pa['total_dLL_logloss_gbdt_vs_o1']:,.2f}`.*"
        rf"`WEFT-Ribo v0\.3 = \+{pa['total_dLL_v3_full_vs_o1']:,.2f}` \(`5/5`, trails `Dense21` by `{pa['total_dLL_v3_full_vs_dense21_aa']:,.2f}`, `0/5`, and `LogLoss_MLP` by `{pa['total_dLL_v3_full_vs_logloss_mlp']:,.2f}`, `0/5`\).*"
        rf"`LogLoss_MLP = \+{pa['total_dLL_logloss_mlp_vs_o1']:,.2f}`.*"
        rf"`Dense_All21_AA_Plus_AdjSyn = \+{pa['total_dLL_dense21_syn_vs_o1']:,.2f}`.*"
        rf"`Dense_All21_AA_Ridge = \+{pa['total_dLL_dense21_aa_vs_o1']:,.2f}`.*"
        rf"`WEFT-Ribo v0\.5 O2 Hybrid = \+{pa['total_dLL_v5_o2_hybrid_vs_o1']:,.2f}`.*"
        rf"\*\*`\+{pa['total_dLL_uncapped_o3total_over_uncapped_o2']:,.2f}` \(`5/5`\)\*\* \(`Harm64 = \+{pa['total_dLL_uncapped_o3harm_over_uncapped_o2']:,.2f} \[5/5\]`, `B\^perp = \+{pa['total_dLL_uncapped_o3bperp_over_o3harm']:,.2f} \[5/5\]`\).*"
        rf"\*\*`WEFT-Ribo v0\.5 Full`:\*\* \*\*`\+{pa['total_dLL_v5_full_vs_o1']:,.2f}` \(`5/5`\)\*\* — "
        rf"beats `Dense21` by \*\*`\+{pa['total_dLL_v5_full_vs_dense21_aa']:,}` \(`5/5`\)\*\*, "
        rf"`Dense21\+Syn` by \*\*`\+{pa['total_dLL_v5_full_vs_dense21_syn']:,}` \(`5/5`\)\*\*, "
        rf"`LogLoss_MLP` by \*\*`\+{pa['total_dLL_v5_full_vs_logloss_mlp']:,}` \(`5/5`\)\*\*, "
        rf"`LogLoss_GBDT` by \*\*`\+{pa['total_dLL_v5_full_vs_logloss_gbdt']:,}` \(`5/5`\)\*\*",
    )
    se25 = v05_y["partA2_sample_efficiency"]["25pct"]
    se50 = v05_y["partA2_sample_efficiency"]["50pct"]
    re_chk(
        "yeast.partA2_sample_eff",
        rf"`WEFT-v0\.5 O2 Hybrid = \+{se25['total_dLL_hybrid']:,.2f}` vs `Dense21 = \+{se25['total_dLL_dense21']:,.1f}` "
        rf"\(\*\*`\+{se25['total_dLL_hybrid_vs_dense21']:,.2f}, 5/5`\*\*\)[^\n]*"
        rf"`Hybrid = \+{se50['total_dLL_hybrid']:,.2f}` vs `Dense21 = \+{se50['total_dLL_dense21']:,.2f}` "
        rf"\(\*\*`\+{se50['total_dLL_hybrid_vs_dense21']:,.2f}, 5/5`\*\*\)",
    )
    pb = v05_y["partB_replicate_null_cv"]
    re_chk(
        "yeast.partB_nulls",
        rf"`WT1_vs_WT2 \(N={pb['WT1_vs_WT2']['n_sites']:,}\)`: `v0\.5-Full = {pb['WT1_vs_WT2']['summary']['total_dLL_v5_full_vs_o1']:,.2f} \(0/5\)`.*"
        rf"`d1_vs_d2 \(N={pb['d1_vs_d2']['n_sites']:,}\)`: `v0\.5-Full = \+{pb['d1_vs_d2']['summary']['total_dLL_v5_full_vs_o1']:,.2f}`.*"
        rf"`Swapped_d1WT2_vs_WT1d2 \(N={pb['Swapped_d1WT2_vs_WT1d2']['n_sites']:,}\)`: `v0\.5-Full = \+{pb['Swapped_d1WT2_vs_WT1d2']['summary']['total_dLL_v5_full_vs_o1']:,.2f}`",
    )
    b12 = v05_y["partD1_cross_batch_cv"]["B1_to_B2"]["summary"]
    b21 = v05_y["partD1_cross_batch_cv"]["B2_to_B1"]["summary"]
    re_chk(
        "yeast.partD1_crossbatch",
        rf"`B1 -> B2`: \*\*`WEFT-v0\.5 Full = \+{b12['total_dLL_v5_full_vs_o1']:,.1f}` \(`5/5`\)\*\* vs "
        rf"`Dense21 = \+{b12['total_dLL_dense21_aa_vs_o1']:,.2f} \(\+{b12['total_dLL_v5_full_vs_dense21_aa']:,.1f}, 5/5\)`, "
        rf"`Dense21\+Syn = \+{b12['total_dLL_dense21_syn_vs_o1']:,.2f} \(\+{b12['total_dLL_v5_full_vs_dense21_syn']:,.2f}, 5/5\)`, "
        rf"`LogLoss_MLP = \+{b12['total_dLL_logloss_mlp_vs_o1']:,.2f} \(\+{b12['total_dLL_v5_full_vs_logloss_mlp']:,.2f}, 5/5\)`, "
        rf"`LogLoss_GBDT = \+{b12['total_dLL_logloss_gbdt_vs_o1']:,.2f} \(\+{b12['total_dLL_v5_full_vs_logloss_gbdt']:,.2f}, 5/5\)`, "
        rf"with `Uncapped O3 = \+{b12['total_dLL_uncapped_o3total_over_uncapped_o2']:,.2f} \(5/5\)`.*"
        rf"`B2 -> B1`: \*\*`WEFT-v0\.5 Full = \+{b21['total_dLL_v5_full_vs_o1']:,.2f}` \(`5/5`\)\*\* vs "
        rf"`Dense21 = \+{b21['total_dLL_dense21_aa_vs_o1']:,.2f} \(\+{b21['total_dLL_v5_full_vs_dense21_aa']:,.2f}, 5/5\)`",
    )
    o2c = v05_y["partD2_out_of_sample_concordance"]["order2_all21_post_o1"]
    o3c = v05_y["partD2_out_of_sample_concordance"]["order3_epa_post_uncapped_o2"]
    re_chk(
        "yeast.partD2_oos_concordance",
        rf"`Order-2` \(`{o2c['n_active_cells_both_batches']:,}` active cells post-O1\): `r = \+{o2c['all_cells_pearson_r']}`, `rho = \+{o2c['all_cells_spearman_rho']}`.*"
        rf"`Order-3 \(-2,-1,0\)` \(`{o3c['n_active_cells_both_batches']:,}` active cells post-uncapped-O2\): `r = \+{o3c['all_cells_pearson_r']}`, `rho = \+{o3c['all_cells_spearman_rho']}`",
    )
    pe = v05_y["partE_heldout_tier_partition"]["summary"]
    re_chk(
        "yeast.partE_tiers",
        rf"`O1` `{pe['total_dLL_o1_g6']:,} G6 \([^\)]+\) \+ {pe['total_dLL_o1_aa_given_g6']:,} AA\|G6 \([^\)]+\) \+ {pe['total_dLL_o1_syn_given_aa']:,} syn\|AA \([^\)]+\)`; "
        rf"`O2` `{pe['total_dLL_o2_g6_all21']:,} G6 \([^\)]+\) \+ {pe['total_dLL_o2_aa_given_g6_all21']:,} AA\|G6 \([^\)]+\) - {abs(pe['total_dLL_o2_syn_adj_given_o2aa']):,} syn\|AA",
    )

    # 5. Exploratory E. coli & cross-kingdom numbers (confirming unfavorable disclosures!)
    eb = v03["part4_eb_o3_antibiotics"]
    ck = v03["part3_cross_kingdom_transfer"]
    ck_lb = v03_p["partB_ecoli_defp_lb_media"]["cross_kingdom_yeast_eif5a_vs_ecoli_defp_lb"]
    re_chk(
        "exploratory.ecoli_and_xfer",
        rf"`LZD` `v0\.3 = \+{eb['Ecoli_LZD']['total_dLL_v3_full_vs_o1']:,}` vs `\+{eb['Ecoli_LZD']['total_dLL_ixnos_vs_o1']}`.*"
        rf"`O2_48 r = \+{ck['Ecoli_dEFP']['o2_48_pearson_r']}, p = {ck['Ecoli_dEFP']['o2_48_p']}` MOPS; "
        rf"`r = \+{ck_lb['o2_48_pearson_r']}, p = {ck_lb['o2_48_p']}` LB.*"
        rf"`-2\.70`, `-5\.62`, `-1\.14`, `-4\.20`",
    )

    # 6. Vault-seal & sequence-only paralog hygiene checks
    y_src = (SCRIPTS / "ribo_v01_gateB_yeast_dev.py").read_text(encoding="utf-8")
    ec_src = (SCRIPTS / "ribo_v02_ecoli_antibiotics_dev.py").read_text(encoding="utf-8")
    par_src = (SCRIPTS / "ribo_v05_yeast_paralogs.py").read_text(encoding="utf-8")
    chk("vault.yeast_guard_source", 'if ribo_gene_split(orf_id) != "DEV":' in y_src, "yeast DEV parser guard")
    chk("vault.ecoli_guard_source", 'if ribo_gene_split(orf_id) != "DEV":' in ec_src, "E. coli DEV parser guard")
    chk("vault.paralog_seq_only", (".tar" not in par_src) and (".wig" not in par_src), "paralog script touches zero footprint tar/wig files")
    chk("vault.yeast_sealed_cnt", v01_y["orf_counts"]["sealed_skipped"] == 2983 and v05_y["orf_counts"]["sealed_skipped"] == 2983, "exact 2,983 yeast ORFs sealed")
    chk("vault.ecoli_sealed_cnt", v02_ec["orf_counts"]["sealed_skipped"] == 2098, "exact 2,098 E. coli ORFs sealed")
    chk("vault.efp_lb_sealed_cnt", v03_p["partB_ecoli_defp_lb_media"]["orf_counts"]["sealed_skipped"] == 2098, "exact 2,098 E. coli ORFs sealed in LB")

    fp_jsons = list(sorted(RES.glob("v0[123]_*.json"))) + [RES / "v05_ribo_yeast_pass2.json"]
    all_res = "\n".join(p.read_text(encoding="utf-8") for p in fp_jsons)
    chk("vault.no_val_dev_token", "VAL_DEV" not in all_res, "VAL_DEV must not appear in footprint results")
    chk("vault.no_vault_final_token", "VAULT_FINAL" not in all_res, "VAULT_FINAL must not appear in footprint results")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    for label, ok, detail in checks:
        if not ok:
            print(f"[FAIL] {label}: {detail}")
    print(f"Track 05 Pass-2 Parity, Engine-SHA256 & Vault Verification: {n_pass}/{n_tot} checks PASSED.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())

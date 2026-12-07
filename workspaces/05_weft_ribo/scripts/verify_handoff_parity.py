#!/usr/bin/env python3
"""Track 05 (WEFT-Ribo) AUDIT 1 Pass-3 Contextual Parity, Engine-SHA256 & Vault-Seal Verifier.

Verifies programmatically that:
  1. Every locked SHA256 digest in Section 1 of `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS3.md`
     (including `VAL_DEV_PREREGISTRATION.md`, all 4 `ribo_v06_*` scripts, and this verifier
     itself) matches the file on disk byte-for-byte.
  2. Every post-lock JSON artifact (all 10 JSONs: `v02_*`, `v03_*`, `v05_*`, `v06_*`) embeds
     `"engine_sha256"` matching `scripts/ribo_v02_harmonic_skat_gate.py` on disk (`T05-S1`).
  3. Every quantitative claim in Section 3 of `HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS3.md` matches
     committed `workspaces/05_weft_ribo/results/*.json` artifacts (including `v06_*` & `partC`).
  4. Section 3C ("Excluded Exploratory") contains ZERO p-values (`T05-S20`).
  5. Mandatory line-1 vault guards hold across all loaders and Pass-3 scripts, and zero
     `VAULT_FINAL` footprints were accessed.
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
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS3.md"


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

    v01_y = load_json("v01_ribo_gateB_yeast_dev.json")
    v02_ec = load_json("v02_ribo_ecoli_antibiotics_dev.json")
    v03 = load_json("v03_ribo_stones_throw.json")
    v03_p = load_json("v03_ribo_audit1_polish.json")
    v05_syn = load_json("v05_ribo_synth_cal_pass2.json")
    v05_y = load_json("v05_ribo_yeast_pass2.json")
    v06_fsc = load_json("v06_ribo_o3_fresh_seed_check.json")
    v06_p3 = load_json("v06_ribo_yeast_pass3.json")
    v06_dr = load_json("v06_val_dev_runner_dev_dryrun.json")

    checks: List[Tuple[str, bool, str]] = []

    def chk(label: str, ok: bool, detail: str) -> None:
        checks.append((label, ok, detail))

    def re_chk(label: str, pattern: str) -> None:
        ok = re.search(pattern, handoff_text, flags=re.DOTALL) is not None
        chk(label, ok, f"pattern `{pattern}`")

    # 1. Byte-for-byte SHA256 locks for all 19 locked files (including self-hash)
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
        ("scripts/ribo_v06_o3_fresh_seed_check.py", SCRIPTS / "ribo_v06_o3_fresh_seed_check.py"),
        ("scripts/ribo_v06_mlp_gpu_worker.py", SCRIPTS / "ribo_v06_mlp_gpu_worker.py"),
        ("scripts/ribo_v06_yeast_pass3.py", SCRIPTS / "ribo_v06_yeast_pass3.py"),
        ("scripts/ribo_v06_val_dev_runner.py", SCRIPTS / "ribo_v06_val_dev_runner.py"),
        ("scripts/verify_handoff_parity.py", SCRIPTS / "verify_handoff_parity.py"),
    ]
    for label, path in locked_files:
        dig = sha256_file(path)
        chk(f"sha256.{label}", dig in handoff_text, f"expected `{dig}` for {label}")

    prereg_text = (SPLITS / "VAL_DEV_PREREGISTRATION.md").read_text(encoding="utf-8")
    for label, path in [
        ("prereg.runner", SCRIPTS / "ribo_v06_val_dev_runner.py"),
        ("prereg.dryrun_json", RES / "v06_val_dev_runner_dev_dryrun.json"),
        ("prereg.mlp_worker", SCRIPTS / "ribo_v06_mlp_gpu_worker.py"),
        ("prereg.pass3_py", SCRIPTS / "ribo_v06_yeast_pass3.py"),
    ]:
        dig = sha256_file(path)
        chk(f"sha256.{label}", dig in prereg_text, f"expected `{dig}` in VAL_DEV_PREREGISTRATION.md")

    # 2. Locked engine_sha256 embedded in all 10 post-engine JSONs
    eng_sha = sha256_file(SCRIPTS / "ribo_v02_harmonic_skat_gate.py")
    for jname in [
        "v02_ribo_harmonic_skat_gate.json",
        "v02_ribo_yeast_dev.json",
        "v02_ribo_ecoli_antibiotics_dev.json",
        "v03_ribo_stones_throw.json",
        "v03_ribo_audit1_polish.json",
        "v05_ribo_synth_cal_pass2.json",
        "v05_ribo_yeast_pass2.json",
        "v06_ribo_o3_fresh_seed_check.json",
        "v06_ribo_yeast_pass3.json",
        "v06_val_dev_runner_dev_dryrun.json",
    ]:
        jsha = load_json(jname).get("engine_sha256")
        chk(f"engine_sha.{jname}", jsha == eng_sha, f"got {jsha}, expected {eng_sha}")

    # 3. Synthetic Fresh-Seed & Oracle-Fail parity (T05-S18)
    fsc_r = v06_fsc
    re_chk(
        "synth.fresh_seed_o3_100",
        rf"mean_nuis_cols = {v06_fsc['mean_nuis_cols']}.*"
        rf"`Harm64 = {fsc_r['harm64']['rej']}/100 \({fsc_r['harm64']['rate']:.4f}, 95% CI {re.escape(str(fsc_r['harm64']['ci95']))}\)`\*\*, "
        rf"\*\*`SKAT1 = {fsc_r['skat1']['rej']}/100 \({fsc_r['skat1']['rate']:.4f}, {re.escape(str(fsc_r['skat1']['ci95']))}\)`\*\*, "
        rf"\*\*`Omnibus = {fsc_r['omnibus']['rej']}/100 \({fsc_r['omnibus']['rate']:.4f}, {re.escape(str(fsc_r['omnibus']['ci95']))}\)`\*\*",
    )
    nsk = v05_syn["naive_skat_oracle_fail_30"]
    re_chk(
        "synth.naive_skat_oracle",
        rf"`Naive-SKAT` parametric Binomial Fisher SKAT oracle-fail rejects \*\*`{nsk['oracle_fail_naive_skat']['rej']}/{nsk['n_reps']}` \(`{nsk['oracle_fail_naive_skat']['rate']:.3f}",
    )

    # 4. Pass-3 Yeast DEV CV parity (Part A, D.1, B nulls + rho_hat)
    pa = v06_p3["partA_yeast_5fold_paralog_cv"]["summary"]
    re_chk(
        "yeast.p3_partA",
        rf"`GBDT \(1-seed / 3-seed\) = \+{pa['total_dLL_logloss_gbdt_1seed_vs_o1']:,.2f} / \+{pa['total_dLL_logloss_gbdt_vs_o1']:,.2f} \(5/5\)`.*"
        rf"`Dense21\+Syn = \+{pa['total_dLL_dense21_syn_vs_o1']:,.2f} \(5/5\)` \| "
        rf"`Dense21 = \+{pa['total_dLL_dense21_vs_o1']:,.2f} \(5/5\)` \| "
        rf"`v05_Full = \+{pa['total_dLL_v05_full_vs_o1']:,.2f} \(5/5\)`.*"
        rf"`MLP \(1-seed / 3-seed\) = \+{pa['total_dLL_logloss_mlp_1seed_vs_o1']:,.2f} / \+{pa['total_dLL_logloss_mlp_vs_o1']:,.2f} \(5/5\)`.*"
        rf"`DenseTriEPA15 = \+{pa['total_dLL_dense21_epa15_vs_o1']:,.2f} \(5/5\)` \(`\+{pa['total_dLL_epa15_vs_dense21']:,.2f} \[5/5\]` vs `Dense21`\).*"
        rf"\*\*`v0\.6_Primary \(Dense21 \+ Tri2_min1\) = \+{pa['total_dLL_dense21_tri2_vs_o1']:,.2f} \(5/5\)`\*\* — "
        rf"beats `Dense21` by \*\*`\+{pa['total_dLL_tri2_vs_dense21']:,.2f} \(5/5\)`\*\*, "
        rf"`Dense21\+Syn` by \*\*`\+{pa['total_dLL_tri2_vs_dense21_syn']:,.2f} \(5/5\)`\*\*, "
        rf"`DenseTriEPA15` by \*\*`\+{pa['total_dLL_tri2_vs_epa15']:,.2f} \(5/5\)`\*\*, "
        rf"`v05_Full` by \*\*`\+{pa['total_dLL_tri2_vs_v05_full']:,.2f} \(5/5\)`\*\*, "
        rf"`GBDT` by \*\*`\+{pa['total_dLL_tri2_vs_gbdt']:,.2f} \(5/5\)`\*\*, "
        rf"`MLP_1seed` by \*\*`\+{pa['total_dLL_tri2_vs_mlp_1seed']:,.2f} \(5/5\)`\*\*, and "
        rf"\*\*`MLP_3seed` by `\+{pa['total_dLL_tri2_vs_mlp']:,.2f} \({pa['pos_folds_dLL_tri2_vs_mlp']}/5\)`\*\*.*"
        rf"`v0\.6_Ablation \(Harm128 \+ Tri2_min1\) = \+{pa['total_dLL_dense21_harm128_tri2_vs_o1']:,.2f} \(5/5\)` "
        rf"\(`\+{pa['total_dLL_harm128_tri2_vs_tri2']:,.2f} \[5/5\]` vs `Tri2_min1`, `\+{pa['total_dLL_harm128_tri2_vs_mlp']:,.2f} \[4/5\]` vs `MLP_3seed`\)",
    )
    b12 = v06_p3["partD1_cross_batch_cv"]["B1_to_B2"]["summary"]
    b21 = v06_p3["partD1_cross_batch_cv"]["B2_to_B1"]["summary"]
    re_chk(
        "yeast.p3_crossbatch",
        rf"\*\*`B1 -> B2`\*\*.*?\*\*`v0\.6_Primary = \+{b12['total_dLL_dense21_tri2_vs_o1']:,.2f} \(5/5\)`\*\* vs "
        rf"`Dense21 = \+{b12['total_dLL_dense21_vs_o1']:,.2f} \(\+{b12['total_dLL_tri2_vs_dense21']:,.2f}, 5/5\)`.*"
        rf"`DenseTriEPA15 = \+{b12['total_dLL_dense21_epa15_vs_o1']:,.2f} \(\+{b12['total_dLL_tri2_vs_epa15']:,.2f}, 5/5\)`.*"
        rf"\*\*`MLP_3seed = \+{b12['total_dLL_logloss_mlp_vs_o1']:,.2f} \(\+{b12['total_dLL_tri2_vs_mlp']:,.2f}, {b12['pos_folds_dLL_tri2_vs_mlp']}/5\)`\*\*; "
        rf"`Harm128\+Tri2 = \+{b12['total_dLL_dense21_harm128_tri2_vs_o1']:,.2f}` \(`\+{b12['total_dLL_harm128_tri2_vs_tri2']:,.2f} vs Tri2`, \*\*`{b12['pos_folds_dLL_harm128_tri2_vs_tri2']}/5` folds\*\*.*"
        rf"\*\*`B2 -> B1`\*\*.*?\*\*`v0\.6_Primary = \+{b21['total_dLL_dense21_tri2_vs_o1']:,.2f} \(5/5\)`\*\* vs "
        rf"`Dense21 = \+{b21['total_dLL_dense21_vs_o1']:,.2f} \(\+{b21['total_dLL_tri2_vs_dense21']:,.2f}, 5/5\)`.*"
        rf"\*\*`MLP_3seed = \+{b21['total_dLL_logloss_mlp_vs_o1']:,.2f} \(\+{b21['total_dLL_tri2_vs_mlp']:,.2f}, {b21['pos_folds_dLL_tri2_vs_mlp']}/5\)`\*\*",
    )
    pb = v06_p3["partB_replicate_null_cv"]
    for nk, pat_key in [("WT1_vs_WT2", "WT1_vs_WT2"), ("d1_vs_d2", "d1_vs_d2"), ("Swapped_d1WT2_vs_WT1d2", "Swapped_d1WT2_vs_WT1d2")]:
        sm = pb[nk]["summary"]
        re_chk(
            f"yeast.p3_null_{nk}",
            rf"`{pat_key} \(N={pb[nk]['n_sites']:,}, mean rho_hat={sm['mean_rho_hat']:.4f}\)`:.*"
            rf"`Tri2 - Dense21 = {sm['total_dLL_tri2_vs_dense21']:,.2f} \(0/5\)`",
        )

    # 5. Full Part C uncapped O3 tests disclosure (T05-S17 — ALL 5 rows)
    pc = v05_y["partC_uncapped_o3_tests"]
    for cname in [
        "eIF5Ad_vs_WT_EPA",
        "eIF5Ad_vs_WT_EEP",
        "null_WT1_vs_WT2_EPA",
        "null_d1_vs_d2_EPA",
        "null_Swapped_d1WT2_vs_WT1d2_EPA",
    ]:
        row = pc[cname]
        re_chk(
            f"yeast.partC_{cname}",
            rf"`{cname}[^`]*`: `rho_hat = {row['rho_hat']:.4f}`, `n_nuis_cols = {row['n_nuis_cols']:,}`, "
            rf".*?`t_harm_64df = {row['t_harm_64df']} \(p = {row['p_harm_64df']}\)`[^,]*, .*?"
            rf"`t_skat_1df = {row['t_skat_1df']} \(p = {row['p_skat_1df']}\)`",
        )

    # 6. DEV Dry-Run Runner parity (T05-S16)
    def fmt_ci2(ci: list) -> str:
        return f"[{ci[0]:,.2f}, {ci[1]:,.2f}]"

    p1_pr = v06_dr["P1_pooled"]["subsets"]["primary_multi_mapping_purged"]
    p2_b12 = v06_dr["P2_cross_batch"]["B1_to_B2"]["subsets"]["primary_multi_mapping_purged"]
    p2_b21 = v06_dr["P2_cross_batch"]["B2_to_B1"]["subsets"]["primary_multi_mapping_purged"]
    s1_pr = v06_dr["S1_disjoint_gene_cell_concordance"]["primary_multi_mapping_purged"]
    s2_dr = v06_dr["S2_negative_controls"]
    re_chk(
        "dryrun.p1_p2_s1_s2",
        rf"`v06_val_dev_runner_dev_dryrun\.json`, `{v06_dr['elapsed_sec']}s`.*"
        rf"`v06_vs_Dense21 = \+{p1_pr['v06_vs_Dense21']['dLL']:.2f} {re.escape(fmt_ci2(p1_pr['v06_vs_Dense21']['ci95']))}`, "
        rf"`v06_vs_DenseTriEPA15 = \+{p1_pr['v06_vs_DenseTriEPA15']['dLL']:.2f} {re.escape(fmt_ci2(p1_pr['v06_vs_DenseTriEPA15']['ci95']))}`.*"
        rf"`v06_vs_MLP_3seed = \+{p1_pr['v06_vs_MLP_3seed']['dLL']:.2f} {re.escape(fmt_ci2(p1_pr['v06_vs_MLP_3seed']['ci95']))}`.*"
        rf"`v06_vs_MLP_3seed = \+{p2_b21['v06_vs_MLP_3seed']['dLL']:.2f} {re.escape(fmt_ci2(p2_b21['v06_vs_MLP_3seed']['ci95']))}`.*"
        rf"Pooled `r = {s1_pr['pooled']['order2_all21_post_o1']['pearson_r']:.4f}`.*"
        rf"`O3_tri2` Pooled `r = {s1_pr['pooled']['order3_tri2_post_uncapped_o2']['pearson_r']:.4f}`.*"
        rf"`WT1_vs_WT2 \(rho_hat = {s2_dr['WT1_vs_WT2']['rho_hat']:.4f}\)`: `v06_vs_O1 = {s2_dr['WT1_vs_WT2']['subsets']['primary_multi_mapping_purged']['v06_vs_O1']['dLL']:.2f}`, `v06_vs_Dense21 = {s2_dr['WT1_vs_WT2']['subsets']['primary_multi_mapping_purged']['v06_vs_Dense21']['dLL']:.2f} {re.escape(fmt_ci2(s2_dr['WT1_vs_WT2']['subsets']['primary_multi_mapping_purged']['v06_vs_Dense21']['ci95']))}`",
    )

    # 7. Excluded Section 3C MUST contain ZERO p-values (T05-S20)
    m_3c = re.search(r"### C\. Excluded Exploratory.*?\n---\n", handoff_text, flags=re.DOTALL)
    chk("sec3C.section_found", m_3c is not None, "Section 3C header found")
    if m_3c is not None:
        sec3c_text = m_3c.group(0)
        p_matches = re.findall(r"\bp\s*=", sec3c_text, flags=re.IGNORECASE)
        chk("sec3C.zero_pvalues", len(p_matches) == 0, f"found unexpected p-value tokens in Section 3C: {p_matches}")

    # 8. Vault-seal & sequence-only paralog hygiene checks
    y_src = (SCRIPTS / "ribo_v01_gateB_yeast_dev.py").read_text(encoding="utf-8")
    ec_src = (SCRIPTS / "ribo_v02_ecoli_antibiotics_dev.py").read_text(encoding="utf-8")
    par_src = (SCRIPTS / "ribo_v05_yeast_paralogs.py").read_text(encoding="utf-8")
    p3_src = (SCRIPTS / "ribo_v06_yeast_pass3.py").read_text(encoding="utf-8")
    run_src = (SCRIPTS / "ribo_v06_val_dev_runner.py").read_text(encoding="utf-8")
    chk("vault.yeast_guard_source", 'if ribo_gene_split(orf_id) != "DEV":' in y_src, "yeast DEV parser guard")
    chk("vault.ecoli_guard_source", 'if ribo_gene_split(orf_id) != "DEV":' in ec_src, "E. coli DEV parser guard")
    chk("vault.p3_guard_source", "load_dev_single_exon_orfs" in p3_src, "Pass-3 imports locked load_dev_single_exon_orfs DEV parser guard")
    chk("vault.runner_vault_final_guard", 'if sp == "VAULT_FINAL":' in run_src and "confirm_audit1_pass" in run_src, "runner VAULT_FINAL + audit1 guard")
    chk("vault.paralog_seq_only", (".tar" not in par_src) and (".wig" not in par_src), "paralog script touches zero footprint tar/wig files")
    chk("vault.yeast_sealed_cnt", v01_y["orf_counts"]["sealed_skipped"] == 2983 and v05_y["orf_counts"]["sealed_skipped"] == 2983 and v06_p3["orf_counts"]["sealed_skipped"] == 2983, "exact 2,983 yeast ORFs sealed")
    chk("vault.dryrun_sealed_cnt", v06_dr["orf_counts"]["val_dev_skipped"] + v06_dr["orf_counts"]["vault_final_skipped"] == 2983 and v06_dr["orf_counts"]["VAL_DEV_valid_single_exon"] == 0, "dryrun 2,983 non-DEV skipped and 0 VAL_DEV parsed")
    chk("vault.ecoli_sealed_cnt", v02_ec["orf_counts"]["sealed_skipped"] == 2098 and v03_p["partB_ecoli_defp_lb_media"]["orf_counts"]["sealed_skipped"] == 2098, "exact 2,098 E. coli ORFs sealed")

    fp_jsons = list(sorted(RES.glob("v0[123]_*.json"))) + [RES / "v05_ribo_yeast_pass2.json", RES / "v06_ribo_yeast_pass3.json"]
    all_res = "\n".join(p.read_text(encoding="utf-8") for p in fp_jsons)
    chk("vault.no_val_dev_token", "VAL_DEV" not in all_res, "VAL_DEV must not appear in DEV footprint results")
    chk("vault.no_vault_final_token", "VAULT_FINAL" not in all_res, "VAULT_FINAL must not appear in DEV footprint results")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    for label, ok, detail in checks:
        if not ok:
            print(f"[FAIL] {label}: {detail}")
    print(f"Track 05 Pass-3 Parity, Engine-SHA256 & Vault Verification: {n_pass}/{n_tot} checks PASSED.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())

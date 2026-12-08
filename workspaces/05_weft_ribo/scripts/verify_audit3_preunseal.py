#!/usr/bin/env python3
"""Track 05 (WEFT-Ribo) AUDIT 3 VAULT_FINAL Pre-Unseal Positional & Non-Mutating Verifier (`T05-S29`).

Guarantees:
  - NEVER writes or overwrites any committed JSON before checking.
  - Recomputes `score_vault_claims(reg)` in memory and checks exact equality against `reg["scorecard"]`.
  - Checks exact zero-diff regression parity of `v06_vault_runner_valdev_regression.json` against
    `v06_val_dev_confirmatory.json` and `v06_val_dev_s22_null_concordance.json`.
  - Parses every Markdown table row positionally by `|` cells in `HANDOFF_05_WEFT_RIBO_VAULT_PREUNSEAL.md`
    (verifying primary, aa7mer, full_unpurged, S2 CIs, Spearman+Pearson+sign+z>=2, and Dense21_vs_O1).
  - Verifies every SHA256 digest in `VAULT_FINAL_PREREGISTRATION.md` and handoff §1 (including self-SHA256),
    logical `VAULT_FINAL` isolation (`vault_final_skipped == 1465`, no confirmatory JSON on disk).
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[3]
WS = ROOT / "workspaces" / "05_weft_ribo"
RES = WS / "results"
SCRIPTS = WS / "scripts"
SPLITS = WS / "splits"
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_05_WEFT_RIBO_VAULT_PREUNSEAL.md"
PREREG = SPLITS / "VAULT_FINAL_PREREGISTRATION.md"

PRIM = "primary_multi_mapping_purged"
AA7 = "sensitivity_aa7mer_homology_purged"
FULL = "sensitivity_full_unpurged"

sys.path.insert(0, str(SCRIPTS))
from ribo_v06_vault_final_runner import score_vault_claims  # noqa: E402


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_md_tables(md_text: str) -> List[List[str]]:
    """Return every non-header markdown table data row as stripped list of cell strings."""
    rows: List[List[str]] = []
    lines = md_text.splitlines()
    for i, ln in enumerate(lines):
        s = ln.strip()
        if not (s.startswith("|") and s.endswith("|")):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if all(c.replace("-", "").replace(":", "") == "" for c in cells):
            continue
        if i + 1 < len(lines):
            nxt = lines[i + 1].strip()
            if nxt.startswith("|") and all(c.strip().replace("-", "").replace(":", "") == "" for c in nxt.strip("|").split("|")):
                continue
        rows.append(cells)
    return rows


def fmt_ci(d: Dict) -> str:
    return f"`{d['dLL']:+.2f} [{d['ci95'][0]:+.2f}, {d['ci95'][1]:+.2f}]`"


def fmt_s1_cell(d: Dict) -> str:
    return f"`r={d['pearson_r']:.4f} / rho={d['spearman_rho']:.4f} ({d['top20_same_sign']}, z2={d['top20_same_sign_and_abs_z_ge_2']})`"


def main() -> int:
    reg_text = (RES / "v06_vault_runner_valdev_regression.json").read_text(encoding="utf-8")
    vd_text = (RES / "v06_val_dev_confirmatory.json").read_text(encoding="utf-8")
    s22_text = (RES / "v06_val_dev_s22_null_concordance.json").read_text(encoding="utf-8")
    purge_text = (SPLITS / "vault_final_paralog_purge.json").read_text(encoding="utf-8")

    reg = json.loads(reg_text)
    vd = json.loads(vd_text)
    s22 = json.loads(s22_text)
    purge = json.loads(purge_text)

    handoff_text = HANDOFF.read_text(encoding="utf-8")
    prereg_text = PREREG.read_text(encoding="utf-8")
    md_rows = parse_md_tables(handoff_text)

    checks: List[Tuple[str, bool, str]] = []

    def chk(label: str, ok: bool, detail: str) -> None:
        checks.append((label, ok, detail))

    # 1. Exact SHA256 digests in PREREG and HANDOFF (including self-hash)
    pinned = [
        ("splits/VAULT_FINAL_PREREGISTRATION.md", PREREG),
        ("splits/yeast_paralog_clusters.json", SPLITS / "yeast_paralog_clusters.json"),
        ("splits/vault_final_paralog_purge.json", SPLITS / "vault_final_paralog_purge.json"),
        ("scripts/ribo_v02_harmonic_skat_gate.py", SCRIPTS / "ribo_v02_harmonic_skat_gate.py"),
        ("scripts/ribo_v06_val_dev_runner.py", SCRIPTS / "ribo_v06_val_dev_runner.py"),
        ("scripts/ribo_v06_mlp_gpu_worker.py", SCRIPTS / "ribo_v06_mlp_gpu_worker.py"),
        ("scripts/ribo_v06_yeast_pass3.py", SCRIPTS / "ribo_v06_yeast_pass3.py"),
        ("scripts/ribo_v06_vault_paralog_audit.py", SCRIPTS / "ribo_v06_vault_paralog_audit.py"),
        ("scripts/ribo_v06_vault_final_runner.py", SCRIPTS / "ribo_v06_vault_final_runner.py"),
        ("scripts/verify_audit3_preunseal.py", SCRIPTS / "verify_audit3_preunseal.py"),
        ("results/v06_vault_runner_valdev_regression.json", RES / "v06_vault_runner_valdev_regression.json"),
    ]
    for label, path in pinned:
        dig = sha256_file(path)
        chk(f"handoff.sha256.{label}", dig in handoff_text, f"missing {dig} for {label}")
        if path not in (PREREG, SCRIPTS / "verify_audit3_preunseal.py"):
            chk(f"prereg.sha256.{label}", dig in prereg_text, f"missing {dig} in prereg for {label}")

    # 2. VAULT_FINAL isolation & no-unseal guards
    eng_sha = sha256_file(SCRIPTS / "ribo_v02_harmonic_skat_gate.py")
    chk("engine_sha.reg", reg.get("engine_sha256") == eng_sha, f"got {reg.get('engine_sha256')}")
    chk("vault_final.no_output_yet", not (RES / "v06_vault_final_confirmatory.json").exists(), "v06_vault_final_confirmatory.json must NOT exist")
    reg_text_no_zero_key = reg_text.replace('"VAULT_FINAL_valid_single_exon": 0', "")
    chk(
        "vault_final.reg_skipped_1465",
        reg["orf_counts"]["vault_final_skipped"] == 1465
        and reg["orf_counts"]["VAULT_FINAL_valid_single_exon"] == 0
        and ("VAULT_FINAL" not in reg_text_no_zero_key),
        "regression must skip 1,465 VAULT_FINAL nuclear ORFs and leave zero VAULT_FINAL tokens beyond the zero-count schema field",
    )
    pa_src = (SCRIPTS / "ribo_v06_vault_paralog_audit.py").read_text(encoding="utf-8")
    chk("vault_audit.zero_footprint_refs", (".tar" not in pa_src) and (".wig" not in pa_src), "paralog audit must reference zero tar/wig")
    vr_src = (SCRIPTS / "ribo_v06_vault_final_runner.py").read_text(encoding="utf-8")
    chk("vault_runner.guards", ("confirm_audit2_preunseal_go" in vr_src) and ("default_vf.exists()" in vr_src) and ("vault_final_paralog_purge.json" in vr_src), "runner guards intact")

    # 3. Exact zero-diff regression parity + in-memory scorecard equality (T05-S29: NO overwrite!)
    chk("reg_parity.subset_counts", reg["subset_counts"] == vd["subset_counts"], "subset_counts mismatch")
    chk("reg_parity.P1", reg["P1_pooled"] == vd["P1_pooled"], "P1 mismatch")
    chk("reg_parity.P2", reg["P2_cross_batch"] == vd["P2_cross_batch"], "P2 mismatch")
    chk("reg_parity.S1_real", reg["S1_disjoint_gene_cell_concordance"] == vd["S1_disjoint_gene_cell_concordance"], "S1 mismatch")
    chk("reg_parity.S2", reg["S2_negative_controls"] == vd["S2_negative_controls"], "S2 mismatch")
    chk("reg_parity.S22_nulls", reg["S1_null_concordance_pooled_design"] == s22["null_concordance_pooled_design"], "S22 nulls mismatch")
    recomputed_sc = score_vault_claims(reg)
    chk("reg_parity.inmem_scorecard_exact", recomputed_sc == reg["scorecard"], "score_vault_claims(reg) != reg['scorecard']")

    # 4. VAULT_FINAL sequence-only purge counts in prereg & handoff
    ps = purge["summary"]
    for tok_name, val in [
        ("vf_nuclear", f"{ps['vault_final_nuclear_in_hash_range']:,}"),
        ("vf_valid", f"{ps['VAULT_FINAL_valid_single_exon']:,}"),
        ("vf_purged", str(ps["n_vault_final_paralog_purged"])),
        ("vf_prim", f"{ps['n_primary_multi_mapping_purged_retained']:,}"),
        ("vf_aa7", f"{ps['n_aa7mer_sensitivity_ge_020_retained']:,}"),
        ("vf_aa7_drop", str(ps["n_dropped_aa7_ge_020_including_mm"])),
    ]:
        chk(f"purge_count.prereg.{tok_name}", val in prereg_text, f"{val} in prereg")
        chk(f"purge_count.handoff.{tok_name}", val in handoff_text, f"{val} in handoff")

    # 5. Positional table-cell verification against HANDOFF_05_WEFT_RIBO_VAULT_PREUNSEAL.md (T05-S29)
    # Build lookup of parsed rows by (col0_clean, col1_clean) or exact row matching
    def find_row(col0_sub: str, col1_sub: str, min_cols: int) -> List[str] | None:
        for row in md_rows:
            if len(row) >= min_cols and col0_sub in row[0] and col1_sub in row[1]:
                return row
        return None

    # Table 2: all P1, P2, S1, S2 primary_rows + secondary_rows across PRIM, AA7, FULL positionally!
    for r in recomputed_sc["primary_rows"] + recomputed_sc["secondary_rows"]:
        fam, sp, met = r["family"], r["split"], r["metric"]
        sp_lbl = {"pooled": "Pooled", "B1_to_B2": "`B1 -> B2`", "B2_to_B1": "`B2 -> B1`"}.get(sp, f"`{sp}`")
        fam_lbl = f"**{fam} {sp_lbl}**"
        row = find_row(fam_lbl, f"`{met}`", 7)
        if row is None:
            chk(f"pos_table2.{fam}.{sp}.{met}", False, f"row not found for ({fam_lbl}, `{met}`)")
            continue
        if fam in ("P1", "P2"):
            exp_p = fmt_ci(r["subsets"][PRIM])
            exp_a = fmt_ci(r["subsets"][AA7])
            exp_f = fmt_ci(r["subsets"][FULL])
            chk(f"pos_table2.{fam}.{sp}.{met}.cells", row[3] == exp_p and row[4] == exp_a and row[5] == exp_f,
                f"got ({row[3]}, {row[4]}, {row[5]}) vs ({exp_p}, {exp_a}, {exp_f})")
        elif fam == "S1":
            exp_p = f"`r={r['subsets'][PRIM]['pearson_r']:.4f} / rho={r['subsets'][PRIM]['spearman_rho']:.4f} (null {r['subsets'][PRIM]['max_null_r']:.4f} / {r['subsets'][PRIM]['max_null_spearman_rho']:.4f})`"
            exp_a = f"`r={r['subsets'][AA7]['pearson_r']:.4f} / rho={r['subsets'][AA7]['spearman_rho']:.4f} (null {r['subsets'][AA7]['max_null_r']:.4f} / {r['subsets'][AA7]['max_null_spearman_rho']:.4f})`"
            exp_f = f"`r={r['subsets'][FULL]['pearson_r']:.4f} / rho={r['subsets'][FULL]['spearman_rho']:.4f} (null {r['subsets'][FULL]['max_null_r']:.4f} / {r['subsets'][FULL]['max_null_spearman_rho']:.4f})`"
            chk(f"pos_table2.S1.{sp}.{met}.cells", row[3] == exp_p and row[4] == exp_a and row[5] == exp_f,
                f"got ({row[3]}, {row[4]}, {row[5]}) vs ({exp_p}, {exp_a}, {exp_f})")
        elif fam == "S2":
            for s_idx, sub in [(3, PRIM), (4, AA7), (5, FULL)]:
                d_s = r["subsets"][sub]
                exp_s = f"`O1 {d_s['v06_vs_O1']['dLL']:+.2f}; D21 {d_s['v06_vs_Dense21']['dLL']:+.2f} [{d_s['v06_vs_Dense21']['ci95'][0]:+.2f}, {d_s['v06_vs_Dense21']['ci95'][1]:+.2f}]`"
                chk(f"pos_table2.S2.{sp}.{sub}.cell", row[s_idx] == exp_s, f"got {row[s_idx]} vs {exp_s}")

    # Table 3a: S1 nulls (all 4 contrasts) + real splits across PRIM and AA7 with r, rho, sign, z2
    s1_null = reg["S1_null_concordance_pooled_design"]
    s1_real = reg["S1_disjoint_gene_cell_concordance"]
    for cname, data_src in [(c, s1_null[c]["subsets"]) for c in ("WT1_vs_WT2", "d1_vs_d2", "Swapped_d1WT2_vs_WT1d2", "Batch_B1_vs_B2")]:
        for sub, slbl in [(PRIM, "`primary`"), (AA7, "`aa7mer`")]:
            row = find_row(f"**`{cname}`**", slbl, 5)
            chk(f"pos_table3a.{cname}.{sub}.found", row is not None, f"missing row {cname} {slbl}")
            if row is not None:
                c2 = fmt_s1_cell(data_src[sub]["order2_all21_post_o1"])
                c3e = fmt_s1_cell(data_src[sub]["order3_epa_only_post_uncapped_o2"])
                c3t = fmt_s1_cell(data_src[sub]["order3_tri2_post_uncapped_o2"])
                chk(f"pos_table3a.{cname}.{sub}.cells", row[2] == c2 and row[3] == c3e and row[4] == c3t, f"got {(row[2], row[3], row[4])}")

    for sp, rlbl in [("pooled", "`Real P1 Pooled`"), ("B1_to_B2", "`Real P2 B1->B2`"), ("B2_to_B1", "`Real P2 B2->B1`")]:
        for sub, slbl in [(PRIM, "`primary`"), (AA7, "`aa7mer`")]:
            row = find_row(f"**{rlbl}**", slbl, 5)
            chk(f"pos_table3a.{sp}.{sub}.found", row is not None, f"missing row {sp} {slbl}")
            if row is not None:
                c2 = fmt_s1_cell(s1_real[sub][sp]["order2_all21_post_o1"])
                c3e = fmt_s1_cell(s1_real[sub][sp]["order3_epa_only_post_uncapped_o2"])
                c3t = fmt_s1_cell(s1_real[sub][sp]["order3_tri2_post_uncapped_o2"])
                chk(f"pos_table3a.{sp}.{sub}.cells", row[2] == c2 and row[3] == c3e and row[4] == c3t, f"got {(row[2], row[3], row[4])}")

    # Table 3b: S2 Dense21_vs_O1 + v06_vs_O1 + v06_vs_Dense21 across PRIM, AA7, FULL (6 cols to distinguish from Table 3a)
    for cname in ("WT1_vs_WT2", "d1_vs_d2", "Swapped_d1WT2_vs_WT1d2"):
        for sub, slbl in [(PRIM, "`primary`"), (AA7, "`aa7mer`"), (FULL, "`full`")]:
            row = find_row(f"**S2 `{cname}`**", slbl, 6)
            chk(f"pos_table3b.{cname}.{sub}.found", row is not None, f"missing S2 row {cname} {slbl}")
            if row is not None:
                nsub = reg["S2_negative_controls"][cname]["subsets"][sub]
                e_d21 = fmt_ci(nsub["Dense21_vs_O1"])
                e_vo1 = fmt_ci(nsub["v06_vs_O1"])
                e_vd21 = fmt_ci(nsub["v06_vs_Dense21"])
                chk(f"pos_table3b.{cname}.{sub}.cells", row[2] == e_d21 and row[3] == e_vo1 and row[4] == e_vd21,
                    f"got {(row[2], row[3], row[4])} vs {(e_d21, e_vo1, e_vd21)}")

    # 6. T05-S27 scoping phrase present whenever 32/32 is stated + forbidden Pass-3 phrases absent
    chk("wording.s27_demotion_present", "demoted" in handoff_text and "-253.92" in handoff_text and "-43.30" in handoff_text, "T05-S27 required note present")
    for bad in ("CV Modes", "conservative power floor", "proves contiguous double-triad exceeds single EPA triad", "100% sealed with zero access"):
        chk(f"wording.no_stale_phrase.{bad[:12]}", (bad not in prereg_text) and (bad not in handoff_text), f"forbidden phrase found: {bad}")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    for label, ok, detail in checks:
        if not ok:
            print(f"[FAIL] {label}: {detail}")
    print(f"Track 05 AUDIT 3 Pre-Unseal Positional, Parity & Seal Verification: {n_pass}/{n_tot} checks PASSED.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())

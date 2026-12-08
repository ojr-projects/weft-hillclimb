#!/usr/bin/env python3
"""Track 05 (WEFT-Ribo) AUDIT 3 VAULT_FINAL Confirmatory Non-Mutating Verifier (`T05-S30`–`T05-S32`).

Guarantees:
  - NEVER writes or modifies any committed JSON.
  - Verifies all 5 logged `input_sha256s` inside `v06_vault_final_confirmatory.json`
    match the locked AUDIT 3 pre-unseal digests (`T05-S30` #1).
  - Verifies `33/33` L-BFGS `success == True` fits (`T05-S30` #5).
  - Recomputes `score_vault_claims(vf)` in memory and checks exact equality with `vf["scorecard"]`.
  - Parses every Markdown table row positionally across Table 2 (`P1`, `P2`, `MLP`, `S1`, `S2`,
    secondary `Harm128`), Table 3a (`S1` nulls + real `r`, `rho`, sign, `z2`), and Table 3b
    (`S2` `Dense21_vs_O1`, `v06_vs_O1`, `v06_vs_Dense21`) in `HANDOFF_05_WEFT_RIBO_AUDIT_3.md`.
  - Enforces all `T05-S27`, `T05-S30`–`T05-S32` required disclosures and forbidden-phrase exclusions.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[3]
WS = ROOT / "workspaces" / "05_weft_ribo"
RES = WS / "results"
SCRIPTS = WS / "scripts"
SPLITS = WS / "splits"
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_05_WEFT_RIBO_AUDIT_3.md"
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


def walk_success(obj: Any) -> List[bool]:
    out: List[bool] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k == "success" and isinstance(v, bool):
                out.append(v)
            else:
                out.extend(walk_success(v))
    elif isinstance(obj, list):
        for v in obj:
            out.extend(walk_success(v))
    return out


def main() -> int:
    vf_path = RES / "v06_vault_final_confirmatory.json"
    log_path = RES / "v06_vault_final_confirmatory_stdout.log"
    vf = json.loads(vf_path.read_text(encoding="utf-8"))
    handoff_text = HANDOFF.read_text(encoding="utf-8")
    md_rows = parse_md_tables(handoff_text)

    checks: List[Tuple[str, bool, str]] = []

    def chk(label: str, ok: bool, detail: str) -> None:
        checks.append((label, ok, detail))

    # 1. All locked pre-unseal + raw AUDIT 3 + verifier digests present in HANDOFF_05_WEFT_RIBO_AUDIT_3.md
    locked_preunseal = {
        "splits/VAULT_FINAL_PREREGISTRATION.md": "cc4960ac6efdb9f297efae9c050d852a89cbc9e6a463f28f38fe53d468d44211",
        "scripts/ribo_v06_vault_final_runner.py": "fdc3947ef626aa577b916968716cb2c4eb76a318607445f981bbe2b9c31ae55e",
        "splits/vault_final_paralog_purge.json": "48b4ef3f1003127887cc755279d05897436d900872eab1c84494b6ba31f440e1",
        "scripts/ribo_v06_vault_paralog_audit.py": "49cc452dd17582d8517a5f8228ecab04cc68ae0683dbd7e132be5735a2586622",
        "splits/yeast_paralog_clusters.json": "d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01",
        "scripts/ribo_v02_harmonic_skat_gate.py": "0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1",
        "scripts/ribo_v06_val_dev_runner.py": "c82ac13582624ca2de04655262c491b7fcf2f4cf88b003879d34c0dd60dcdd1b",
        "scripts/ribo_v06_mlp_gpu_worker.py": "c1f187451e849cff3d1aeeca38604becef4d25f2c3289b5662a7a93befcaabb2",
        "scripts/ribo_v06_yeast_pass3.py": "90d73f11e6dabac60defbf98bd38573d86cde30f684a477a0d736ea86fafe938",
        "results/v06_vault_runner_valdev_regression.json": "93bf68c627c988d19970ebff018ffb239f067e235c978ce7dbf90cda6191a49c",
        "scripts/verify_audit3_preunseal.py": "67d22bee0d338492305a2ad7e2a00f3a506fb32194b89cdcd55033c0e2b47137",
    }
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
        ("results/v06_vault_final_confirmatory.json", vf_path),
        ("results/v06_vault_final_confirmatory_stdout.log", log_path),
        ("scripts/verify_audit3_confirmatory.py", SCRIPTS / "verify_audit3_confirmatory.py"),
    ]
    digests = {label: sha256_file(path) for label, path in pinned}
    for label, exp_dig in locked_preunseal.items():
        chk(f"preunseal.sha256.{label}", digests[label] == exp_dig, f"got {digests[label]} vs locked {exp_dig}")
    for label, dig in digests.items():
        chk(f"handoff.sha256.{label}", dig in handoff_text, f"missing {dig} for {label}")

    # 2. T05-S30 #1: All 5 recorded input_sha256s match locked pre-unseal digests
    ish = vf.get("input_sha256s", {})
    chk("s30.input_sha256.engine", ish.get("engine_sha256") == digests["scripts/ribo_v02_harmonic_skat_gate.py"], str(ish.get("engine_sha256")))
    chk("s30.input_sha256.runner", ish.get("runner_sha256") == digests["scripts/ribo_v06_vault_final_runner.py"], str(ish.get("runner_sha256")))
    chk("s30.input_sha256.prereg", ish.get("prereg_sha256") == digests["splits/VAULT_FINAL_PREREGISTRATION.md"], str(ish.get("prereg_sha256")))
    chk("s30.input_sha256.paralog_clusters", ish.get("paralog_clusters_sha256") == digests["splits/yeast_paralog_clusters.json"], str(ish.get("paralog_clusters_sha256")))
    chk("s30.input_sha256.vault_purge", ish.get("vault_purge_sha256") == digests["splits/vault_final_paralog_purge.json"], str(ish.get("vault_purge_sha256")))

    # 3. T05-S30 #5: L-BFGS convergence + exact ORF/subset counts + in-memory scorecard parity
    succ = walk_success(vf)
    chk("s30.lbfgs_33_of_33", len(succ) == 33 and all(succ), f"len={len(succ)}, true={sum(succ)}")

    oc = vf["orf_counts"]
    sc_cnt = vf["subset_counts"]
    chk("counts.orf", oc["total_nuclear_orfs"] == 6008 and oc["DEV_valid_single_exon"] == 2806 and oc["VAL_DEV_valid_single_exon"] == 1415 and oc["VAULT_FINAL_valid_single_exon"] == 1356, str(oc))
    chk("counts.subsets", sc_cnt["n_train_orfs"] == 4221 and sc_cnt["n_eval_orfs_total"] == 1356 and sc_cnt["n_primary_multi_mapping_purged"] == 1264 and sc_cnt["n_aa7mer_sensitivity_ge_020_retained"] == 1234, str(sc_cnt))

    recomputed_sc = score_vault_claims(vf)
    chk("scorecard.inmem_exact", recomputed_sc == vf["scorecard"], "score_vault_claims(vf) != vf['scorecard']")

    # 4. Positional table-cell verification across Table 2, Table 3a, Table 3b
    def find_row(col0_sub: str, col1_sub: str, min_cols: int) -> List[str] | None:
        for row in md_rows:
            if len(row) >= min_cols and col0_sub in row[0] and col1_sub in row[1]:
                return row
        return None

    for r in recomputed_sc["primary_rows"] + recomputed_sc["secondary_rows"]:
        fam, sp, met = r["family"], r["split"], r["metric"]
        sp_lbl = {"pooled": "Pooled", "B1_to_B2": "`B1 -> B2`", "B2_to_B1": "`B2 -> B1`"}.get(sp, f"`{sp}`")
        fam_lbl = f"**{fam} {sp_lbl}**"
        row = find_row(fam_lbl, f"`{met}`", 7)
        if row is None:
            chk(f"pos_table2.{fam}.{sp}.{met}", False, f"row not found for ({fam_lbl}, `{met}`)")
            continue
        if fam in ("P1", "P2"):
            exp_p, exp_a, exp_f = fmt_ci(r["subsets"][PRIM]), fmt_ci(r["subsets"][AA7]), fmt_ci(r["subsets"][FULL])
            chk(f"pos_table2.{fam}.{sp}.{met}.cells", row[3] == exp_p and row[4] == exp_a and row[5] == exp_f,
                f"got ({row[3]}, {row[4]}, {row[5]}) vs ({exp_p}, {exp_a}, {exp_f})")
        elif fam == "S1":
            exp_p = f"`r={r['subsets'][PRIM]['pearson_r']:.4f} / rho={r['subsets'][PRIM]['spearman_rho']:.4f} (null {r['subsets'][PRIM]['max_null_r']:.4f} / {r['subsets'][PRIM]['max_null_spearman_rho']:.4f})`"
            exp_a = f"`r={r['subsets'][AA7]['pearson_r']:.4f} / rho={r['subsets'][AA7]['spearman_rho']:.4f} (null {r['subsets'][AA7]['max_null_r']:.4f} / {r['subsets'][AA7]['max_null_spearman_rho']:.4f})`"
            exp_f = f"`r={r['subsets'][FULL]['pearson_r']:.4f} / rho={r['subsets'][FULL]['spearman_rho']:.4f} (null {r['subsets'][FULL]['max_null_r']:.4f} / {r['subsets'][FULL]['max_null_spearman_rho']:.4f})`"
            chk(f"pos_table2.S1.{sp}.{met}.cells", row[3] == exp_p and row[4] == exp_a and row[5] == exp_f,
                f"got ({row[3]}, {row[4]}, {row[5]}) vs ({exp_p}, {exp_a}, {exp_f})")
            if sp in ("B1_to_B2", "B2_to_B1") and met == "order2_all21_post_o1":
                chk(f"pos_table2.S1.{sp}.{met}.status", "Spearman < max null" in row[6], f"got status {row[6]}")
            else:
                chk(f"pos_table2.S1.{sp}.{met}.status", "Pearson & Spearman > null" in row[6], f"got status {row[6]}")
        elif fam == "S2":
            for s_idx, sub in [(3, PRIM), (4, AA7), (5, FULL)]:
                d_s = r["subsets"][sub]
                exp_s = f"`O1 {d_s['v06_vs_O1']['dLL']:+.2f}; D21 {d_s['v06_vs_Dense21']['dLL']:+.2f} [{d_s['v06_vs_Dense21']['ci95'][0]:+.2f}, {d_s['v06_vs_Dense21']['ci95'][1]:+.2f}]`"
                chk(f"pos_table2.S2.{sp}.{sub}.cell", row[s_idx] == exp_s, f"got {row[s_idx]} vs {exp_s}")

    s1_null = vf["S1_null_concordance_pooled_design"]
    s1_real = vf["S1_disjoint_gene_cell_concordance"]
    for cname, data_src in [(c, s1_null[c]["subsets"]) for c in ("WT1_vs_WT2", "d1_vs_d2", "Swapped_d1WT2_vs_WT1d2", "Batch_B1_vs_B2")]:
        for sub, slbl in [(PRIM, "`primary`"), (AA7, "`aa7mer`")]:
            row = find_row(f"**`{cname}`**", slbl, 5)
            chk(f"pos_table3a.{cname}.{sub}.found", row is not None, f"missing {cname} {slbl}")
            if row is not None:
                c2 = fmt_s1_cell(data_src[sub]["order2_all21_post_o1"])
                c3e = fmt_s1_cell(data_src[sub]["order3_epa_only_post_uncapped_o2"])
                c3t = fmt_s1_cell(data_src[sub]["order3_tri2_post_uncapped_o2"])
                chk(f"pos_table3a.{cname}.{sub}.cells", row[2] == c2 and row[3] == c3e and row[4] == c3t, f"got {(row[2], row[3], row[4])}")

    for sp, rlbl in [("pooled", "`Real P1 Pooled`"), ("B1_to_B2", "`Real P2 B1->B2`"), ("B2_to_B1", "`Real P2 B2->B1`")]:
        for sub, slbl in [(PRIM, "`primary`"), (AA7, "`aa7mer`")]:
            row = find_row(f"**{rlbl}**", slbl, 5)
            chk(f"pos_table3a.{sp}.{sub}.found", row is not None, f"missing {sp} {slbl}")
            if row is not None:
                c2 = fmt_s1_cell(s1_real[sub][sp]["order2_all21_post_o1"])
                c3e = fmt_s1_cell(s1_real[sub][sp]["order3_epa_only_post_uncapped_o2"])
                c3t = fmt_s1_cell(s1_real[sub][sp]["order3_tri2_post_uncapped_o2"])
                chk(f"pos_table3a.{sp}.{sub}.cells", row[2] == c2 and row[3] == c3e and row[4] == c3t, f"got {(row[2], row[3], row[4])}")

    for cname in ("WT1_vs_WT2", "d1_vs_d2", "Swapped_d1WT2_vs_WT1d2"):
        for sub, slbl in [(PRIM, "`primary`"), (AA7, "`aa7mer`"), (FULL, "`full`")]:
            row = find_row(f"**S2 `{cname}`**", slbl, 6)
            chk(f"pos_table3b.{cname}.{sub}.found", row is not None, f"missing S2 row {cname} {slbl}")
            if row is not None:
                nsub = vf["S2_negative_controls"][cname]["subsets"][sub]
                e_d21 = fmt_ci(nsub["Dense21_vs_O1"])
                e_vo1 = fmt_ci(nsub["v06_vs_O1"])
                e_vd21 = fmt_ci(nsub["v06_vs_Dense21"])
                chk(f"pos_table3b.{cname}.{sub}.cells", row[2] == e_d21 and row[3] == e_vo1 and row[4] == e_vd21,
                    f"got {(row[2], row[3], row[4])} vs {(e_d21, e_vo1, e_vd21)}")

    # 5. Mandatory T05-S27 / T05-S30 / T05-S31 / T05-S32 wording checks & forbidden phrases across all 4 docs
    status_text = (WS / "STATUS.md").read_text(encoding="utf-8")
    nb_lines = (WS / "LAB_NOTEBOOK.md").read_text(encoding="utf-8").splitlines()
    nb_a3_idx = next(i for i, ln in enumerate(nb_lines) if ln.startswith("## `AUDIT 3` — `VAULT_FINAL`"))
    nb_a3_text = "\n".join(nb_lines[nb_a3_idx:])
    nb_prep_text = "\n".join(nb_lines[178:])
    audit_state_t05 = next(ln for ln in (ROOT / "AUDIT_STATE.md").read_text(encoding="utf-8").splitlines() if "`05_weft_ribo`" in ln)

    for doc_lbl, txt in [
        ("handoff", handoff_text),
        ("status", status_text),
        ("lab_notebook_a3", nb_a3_text),
        ("audit_state_t05", audit_state_t05),
    ]:
        chk(f"wording.{doc_lbl}.s27_valdev_demotion", "demoted" in txt and "-253.92" in txt and "-43.30" in txt, f"T05-S27 VAL_DEV disclosure in {doc_lbl}")
        chk(
            f"wording.{doc_lbl}.s30_spearman_crossbatch",
            all(tok in txt for tok in ("0.3613", "0.3673", "0.3708", "0.3583", "0.3631", "0.3657", "0.3669", "0.3723", "0.3812")),
            f"T05-S30 #4 Spearman cross-batch O2 miss across prim/aa7/full in {doc_lbl}",
        )
        chk(f"wording.{doc_lbl}.no_mechanistic", "mechanistic" not in txt.lower(), f"forbidden 'mechanistic' found in {doc_lbl}")

    chk("wording.lab_notebook_prep.no_mechanistic", "mechanistic" not in nb_prep_text.lower(), "forbidden 'mechanistic' in LAB_NOTEBOOK L179+")
    chk("wording.handoff.s1_min_r_04465", "0.4465" in handoff_text and "0.4504–0.7170" not in handoff_text, "S1 Pearson range must include AA7 min 0.4465")
    chk("wording.handoff.s2_d21_8549_19", "8,549.19" in handoff_text and "8,549.20" not in handoff_text, "P1 Dense21_vs_O1 exact 8,549.19")
    chk("wording.handoff.s32_gbdt_scale", "19" in handoff_text and "1.9" in handoff_text and "4,221" in handoff_text, "T05-S32 GBDT & training-size note")
    chk("wording.handoff.s2_pcts", all(p in handoff_text for p in ("0.4%", "6.5%", "16.7%", "1.95%", "9.33%")), "S2 percentages in handoff")
    chk("wording.lab_notebook.s2_pcts", all(p in nb_a3_text for p in ("0.4%", "6.5%", "16.7%", "1.95%", "9.33%")), "S2 percentages in LAB_NOTEBOOK")

    for bad in (
        "CV Modes",
        "conservative power floor",
        "proves contiguous double-triad exceeds single EPA triad",
        "100% sealed with zero access",
        "interpretable mechanistic",
        "asserts and logs",
        "absorbs shared non-biological coverage shifts that v06 avoids",
    ):
        chk(f"wording.forbidden.{bad[:14]}", bad not in handoff_text and bad not in status_text and bad not in nb_a3_text and bad not in audit_state_t05, f"forbidden phrase found: {bad}")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    for label, ok, detail in checks:
        if not ok:
            print(f"[FAIL] {label}: {detail}")
    print(f"Track 05 AUDIT 3 Confirmatory Non-Mutating Verification: {n_pass}/{n_tot} checks PASSED.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())

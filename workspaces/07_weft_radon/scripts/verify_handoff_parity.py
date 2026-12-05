#!/usr/bin/env python3
"""Track 07 (WEFT-Radon) AUDIT 1 Contextual Parity, SHA256-Lock & Vault-Seal Verifier.

Verifies programmatically that:
  1. All quantitative claims in `docs/audit/HANDOFF_07_WEFT_RADON_AUDIT_1.md` match the
     exact committed `workspaces/07_weft_radon/results/*.json` artifacts via contextual
     regex patterns (no bare short tokens).
  2. Every locked SHA256 digest in Section 1 of the handoff matches disk byte-for-byte.
  3. Static & output vault-seal checks pass across Pillars A-D (`SPLIT_PROTOCOL.md`).
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path
from typing import List, Tuple

ROOT = Path(__file__).resolve().parents[3]
WS = ROOT / "workspaces" / "07_weft_radon"
RES = WS / "results"
SCRIPTS = WS / "scripts"
SPLITS = WS / "splits"
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_07_WEFT_RADON_AUDIT_1.md"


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

    v01 = load_json("v01_radon_gate.json")
    v02 = load_json("v02_radon_dev_smoke.json")
    v03_t = load_json("v03_terminators_triads.json")
    v03_cal = load_json("v03_triad_null_calibration.json")
    v03_mir = load_json("v03_mirbase_dev.json")
    v03_prf = load_json("v03_mikl_prf_dev.json")

    checks: List[Tuple[str, bool, str]] = []

    def chk(label: str, ok: bool, detail: str) -> None:
        checks.append((label, ok, detail))

    def re_chk(label: str, pattern: str) -> None:
        ok = re.search(pattern, handoff_text) is not None
        chk(label, ok, f"pattern `{pattern}`")

    def fmt_p_sci(val: float) -> str:
        return re.sub(r"e([+-])0(\d)\b", r"e\1\2", f"{val:.2e}")

    # 1. SHA256 byte-for-byte locks
    locked_files = [
        ("splits/SPLIT_PROTOCOL.md", SPLITS / "SPLIT_PROTOCOL.md"),
        ("scripts/radon_v01_gate.py", SCRIPTS / "radon_v01_gate.py"),
        ("scripts/radon_v02_dev_smoke.py", SCRIPTS / "radon_v02_dev_smoke.py"),
        ("scripts/radon_v03_engine.py", SCRIPTS / "radon_v03_engine.py"),
        ("scripts/radon_v03_terminators_triads.py", SCRIPTS / "radon_v03_terminators_triads.py"),
        ("scripts/radon_v03_triad_null_cal.py", SCRIPTS / "radon_v03_triad_null_cal.py"),
        ("scripts/radon_v03_mirbase_dev.py", SCRIPTS / "radon_v03_mirbase_dev.py"),
        ("scripts/radon_v03_mikl_prf_dev.py", SCRIPTS / "radon_v03_mikl_prf_dev.py"),
    ]
    for label, path in locked_files:
        dig = sha256_file(path)
        chk(f"sha256.{label}", dig in handoff_text, f"expected `{dig}` for {label}")

    # 2. v01_radon_gate.json contextual parity
    n1 = v01["nulls"]["N1_dinuc_ecoli"]
    n2 = v01["nulls"]["N2_gc_het_012"]
    n3 = v01["nulls"]["N3_polyU_rednoise"]
    n4 = v01["nulls"]["N4_dsdna_palindrome"]
    re_chk("v01.naive_mean_z", rf"\+{n1['mean_z']['naive_wc']}` `N1`, `\+{n2['mean_z']['naive_wc']}` `N2`, `\+{n3['mean_z']['naive_wc']}` `N3`, `\+{n4['mean_z']['naive_wc']}` `N4`")
    rh = v01["rnafold_null_hallucination"]
    re_chk("v01.rnafold_hallucination", rf"z_wc_inv = \+{rh['z_wc_inv']:.2f}`, `z_gu_ac_pure = \+{rh['z_gu_ac_pure']:.2f}`, `z_gc_au = \+{rh['z_gc_au']:.2f}`")
    re_chk("v01.n3_lag1_polyu", rf"lag1_homopolymer_frac = {n3['lag1_polyu_control']['lag1_homopolymer_frac']}`, `polyU_3prime_10nt_frac = {n3['lag1_polyu_control']['polyU_3prime_10nt_frac']}`")
    pk = v01["pseudoknot_stem2"]
    re_chk("v01.pk_stem2", rf"Pass-1 Z = \+{pk['pass1_stem1_z_wcgu']} -> Pass-2 Crossing Stem 2 Z = \+{pk['pass2_crossing_stem2_z_wcgu']} \(p = {re.escape(fmt_p_sci(pk['pass2_crossing_stem2_p']))}\)")
    re_chk("v01.pk_null", rf"Stem-1-Only Null Pass-2 Z = \+{pk['stem1_only_null_pass2_z_wcgu']} \(p = {pk['stem1_only_null_pass2_p']:.3f}\)")

    # v01 power_grid contextual parity
    pg_cells = list(v01["power_grid"].values())
    wc_zs = [c["mean_z"]["loo_wc"] for c in pg_cells]
    cg_zs = [c["mean_z"]["loo_cg"] for c in pg_cells]
    guac_pw = [c["power_p001"]["loo_guac"] for c in pg_cells]
    guac_zs = [c["mean_z"]["loo_guac"] for c in pg_cells]
    ga_pw = [c["power_p001"]["loo_ga_noncanon"] for c in pg_cells]
    ga_zs = [c["mean_z"]["loo_ga"] for c in pg_cells]
    re_chk(
        "v01.power_grid",
        rf"Power at `p <= 0\.01`[^\n]*`loo_blur_wcgu = {min(c['power_p001']['loo_blur_wcgu'] for c in pg_cells)}` \(`mean_z = {min(wc_zs):.2f}\.\.{max(wc_zs):.1f}`\), "
        rf"`loo_cg_apical = {min(c['power_p001']['loo_cg_apical'] for c in pg_cells)}` \(`mean_z = {min(cg_zs):.2f}\.\.{max(cg_zs):.2f}`\), "
        rf"`loo_guac = {min(guac_pw):.3f}\.\.{max(guac_pw):.1f}` \(`mean_z = {min(guac_zs):.2f}\.\.{max(guac_zs):.2f}`\), "
        rf"`loo_ga_noncanon = {min(ga_pw):.3f}\.\.{max(ga_pw):.1f}` \(`mean_z = {min(ga_zs):.2f}\.\.{max(ga_zs):.2f}`\)",
    )

    # 3. v02_radon_dev_smoke.json contextual parity
    pa = v02["pillar_a_ecoli_rendseq_dev"]
    re_chk("v02.ecoli_tdiag_lin", rf"fixed_tdiag max_z_wc = \+{pa['fixed_tdiag']['max_z_wc']:.2f}` and `linear_op_a z_wcgu = \+{pa['linear_op_a']['z_wcgu']}`")
    re_chk("v02.ecoli_wc_rescue", rf"LOO z_wc = \+{pa['loo_fg']['radon_summary']['z_wc']} \(p = {re.escape(fmt_p_sci(pa['loo_fg']['radon_summary']['p_wc']))}\)")
    re_chk("v02.ecoli_te_bg", rf"High-TE n={pa['loo_high_te']['n']}: \+{pa['loo_high_te']['radon_summary']['z_wc']}`, `Low-TE n={pa['loo_low_te']['n']}: \+{pa['loo_low_te']['radon_summary']['z_wc']}`, GC-matched `BG: {pa['loo_bg_gc_matched']['radon_summary']['z_wc']}`")
    lor = pa["loo_fg"]["in_vivo_log_or_summary"]
    re_chk("v02.ecoli_log_or", rf"`GC_CG = {lor['GC_CG']}`, `AU_UA = {lor['AU_UA']}`, `GU_UG = {lor['GU_UG']}`")
    s3 = pa["s3_rnafold_forbidden_tetraloop_audit"]
    re_chk("v02.s3_ga", rf"G1_A4_GNRA_s3 Z = \+{s3['fg_all']['G1_A4_GNRA_s3']['z']} \(p = {re.escape(fmt_p_sci(s3['fg_all']['G1_A4_GNRA_s3']['p_one']))}\)`\*\* \(`High-TE = \+{s3['fg_high_te']['G1_A4_GNRA_s3']['z']}`, `Low-TE = {s3['fg_low_te']['G1_A4_GNRA_s3']['z']}`, `BG = {s3['bg_gc_matched']['G1_A4_GNRA_s3']['z']}`\)")
    re_chk("v02.s3_ug", rf"U1_G4_UNCG_s3 = \+{s3['fg_all']['U1_G4_UNCG_s3']['z']} \(p = {re.escape(fmt_p_sci(s3['fg_all']['U1_G4_UNCG_s3']['p_one']))}\)`\*\* \(vs reversed `G1_U4_rev_s3 = {s3['fg_all']['G1_U4_rev_s3']['z']}`, `A1_G4_rev_s3 = {s3['fg_all']['A1_G4_rev_s3']['z']}`, `BG = \+{s3['bg_gc_matched']['U1_G4_UNCG_s3']['z']}`\)")
    re_chk("v02.s5_cg", rf"z_cg_apical = \+{pa['loo_fg']['radon_summary']['z_cg_apical']} \(p = {re.escape(fmt_p_sci(pa['loo_fg']['radon_summary']['p_cg_apical']))}\)` \(`High-TE = \+{pa['loo_high_te']['radon_summary']['z_cg_apical']}`, `Low-TE = \+{pa['loo_low_te']['radon_summary']['z_cg_apical']}`, `BG = {pa['loo_bg_gc_matched']['radon_summary']['z_cg_apical']}`\)")
    pb = v02["pillar_b_bsub_nusa_termseq_dev"]
    re_chk("v02.bsub_counts_wc", rf"`N={pb['n_dev']}`, `{pb['n_sealed_skipped']}` Vault/Val/Buf Guarded\)[^\n]*`z_wc = \+{pb['dev_all']['radon_summary']['z_wc']} \(p = {re.escape(fmt_p_sci(pb['dev_all']['radon_summary']['p_wc']))}\)`")
    re_chk("v02.bsub_guac", rf"z_guac_pure = \+{pb['dev_all']['radon_summary']['z_guac_pure']} \(p = {pb['dev_all']['radon_summary']['p_guac_pure']:.3g}\)`[^\n]*to `{pb['dev_antisense']['radon_summary']['z_guac_pure']}`")
    re_chk("v02.bsub_nusa_neg", rf"delta_r2 = {pb['spatial_block_cv_delta_t']['delta_r2']}` \(`{pb['spatial_block_cv_delta_t']['r2_rnafold_plus_u']} -> {pb['spatial_block_cv_delta_t']['r2_plus_loo_radon']}`\)")

    # 4. v03_triad_null_calibration.json contextual parity (anchored per triad!)
    for tkey, hlabel in [
        ("L1_L4_L3_tetraloop_core", "L1_L4_L3"),
        ("L1_L4_C5_loop_x_C5", "L1_L4_C5"),
        ("L1_L4_C3_loop_x_C3", "L1_L4_C3"),
        ("C5_C3_L1_close_x_L1", "C5_C3_L1"),
    ]:
        vals = [v03_cal["nulls"][nn][tkey]["mean_g2_d3"] for nn in v03_cal["nulls"]]
        iuts = [v03_cal["nulls"][nn][tkey]["fpr_iut_alpha05"] for nn in v03_cal["nulls"]]
        re_chk(
            f"v03_cal.{hlabel}",
            rf"{hlabel}`\*?\*?\s+`?mean_g2_d3 = {min(vals):.2f}\.\.{max(vals):.2f}`[^\n]*fpr_iut_alpha05 = {min(iuts)}\.\.{max(iuts)}",
        )

    # 5. v03_terminators_triads.json contextual parity
    pos = v03_t["synthetic_triad_gate"]["POS_planted_3body_tetraloop"]
    re_chk("v03.pos_planted", rf"L1_L4_L3` `g2_d3 = {pos['L1_L4_L3']['g2_d3']} \(p_iut = {pos['L1_L4_L3']['p_iut']}\)`, `C5_C3_L1` `g2_d3 = {pos['C5_C3_L1']['g2_d3']} \(p_iut = {pos['C5_C3_L1']['p_iut']}\)`")
    ec_t = v03_t["ecoli_rendseq_dev"]["triads"]
    for tname, short in [("L1_L4_L3_tetraloop_core", "L1_L4_L3"), ("L1_L4_C5_loop_x_C5", "L1_L4_C5"), ("L1_L4_C3_loop_x_C3", "L1_L4_C3")]:
        a = ec_t["all"][tname]
        h = ec_t["high_te"][tname]
        lo = ec_t["low_te"][tname]
        bg = ec_t["bg"][tname]
        re_chk(
            f"v03.ecoli_{short}",
            rf"\*\*`{short}`\*\* \(`All(?: g2_d3)? = {a['g2_d3']}, p_iut = {a['p_iut']}`; \*\*`High-TE = {h['g2_d3']}, p_iut = {h['p_iut']}`\*\*; `Low-TE = {lo['g2_d3']}, p={lo['p_d3_pair']}`; `BG = {bg['g2_d3']}, p={bg['p_d3_pair']}`",
        )
    bys = v03_t["ecoli_rendseq_dev"]["atlas"]["all"]["by_s"]
    re_chk("v03.atlas_s357", rf"s=3 GA-CU = \+{bys['s=3']['ga_vs_cu']['z']}, G\.A = \+{bys['s=3']['ga_cell']['z']}, U\.G = \+{bys['s=3']['ug_cell']['z']}; s=5 C-G_or = \+{bys['s=5']['cg_orient']['z']}; s=7 GU-AC = \+{bys['s=7']['gu_vs_ac']['z']}`")
    bs_t = v03_t["bsubtilis_dev"]
    bs_ps = [v["p_d3_pair"] for v in bs_t["triads"]["all"].values()]
    re_chk("v03.bsub_triads", rf"\*B\. subtilis\* `DEV` \(`N={bs_t['n_dev']}`\): `p_d3_pair = {min(bs_ps):.4f}\.\.{max(bs_ps):.4f}`")

    # 6. v03_mirbase_dev.json contextual parity
    hsa_ps = [v["p_d3_pair"] for v in v03_mir["hsa_dev"]["triads_fg"].values()]
    meta_ps = [v["p_d3_pair"] for v in v03_mir["metazoan_dev_3perfam"]["triads_fg"].values()]
    meta_s3 = v03_mir["metazoan_dev_3perfam"]["atlas_fg"]["by_s"]["s=3"]
    re_chk("v03.mirbase_guard_cnt", rf"miRBase v22` Pri-miRNA `DEV` Specificity Control \(`{v03_mir['n_skipped_vault']:,}` Guarded\)")
    re_chk("v03.mirbase_hsa", rf"N={v03_mir['n_hsa_dev']}, {v03_mir['n_hsa_fams']} fams`\): `z_wc = \+{v03_mir['hsa_dev']['pooled_fg']['radon_summary']['z_wc']}` \(`Null = {v03_mir['hsa_dev']['pooled_null']['z_wc']}`\), all 5 tested triads null \(`p_d3_pair = {min(hsa_ps):.4f}\.\.{max(hsa_ps):.4f}`\)")
    re_chk("v03.mirbase_meta", rf"N={v03_mir['n_meta_dev']:,}, {v03_mir['n_meta_fams']:,} fams`, `≤3/fam`\): `z_wc = \+{v03_mir['metazoan_dev_3perfam']['pooled_fg']['radon_summary']['z_wc']}` \(`Null = {v03_mir['metazoan_dev_3perfam']['pooled_null']['z_wc']}`\), zero `s=3` tetraloop spike \(`ga_cell = {meta_s3['ga_cell']['z']}`, `ug_cell = \+{meta_s3['ug_cell']['z']}`\) and zero 3-body triads \(`p_d3_pair = {min(meta_ps):.4f}\.\.{max(meta_ps):.4f}`\)")

    # 7. v03_mikl_prf_dev.json contextual parity
    re_chk("v03.prf_counts", rf"Mikl 2020` PRF `DEV` Honest Negative \(`{v03_prf['n_skipped_vault']:,}` Guarded, {len(v03_prf['by_cluster'])} Backbones\)[^\n]*`n_dev_aligned = {v03_prf['n_dev_aligned']:,}` \(`n_dev_with_geo = {v03_prf['n_dev_with_geo']}` ≥20 reads\)")
    srv = v03_prf["by_cluster"]["simian srv1 retrovirus:"]["functional_prf"]
    wnv = v03_prf["by_cluster"]["west nile virus:"]["functional_prf"]
    siv = v03_prf["by_cluster"]["SIVmac239:"]["functional_prf"]
    sars = v03_prf["by_cluster"]["SARS coronavirus:"]["functional_prf"]
    herv = v03_prf["by_cluster"]["human:HERV-K10"]["functional_prf"]
    oaz = v03_prf["by_cluster"]["human:OAZ1"]["functional_prf"]
    hcv = v03_prf["by_cluster"]["HCV:F protein"]["functional_prf"]
    hiv = v03_prf["by_cluster"]["HIV HXB2:"]["functional_prf"]
    re_chk("v03.prf_srv1", rf"delta_r2_pass2 = \+{srv['delta_r2_pass2']}`, `part_rho = \+{srv['partial_spearman_s2_given_mfe_gc']}, p = {srv['p_s2_partial']}`")
    re_chk(
        "v03.prf_all_clusters",
        rf"west nile virus` \(`\+{wnv['delta_r2_pass2']}`\), and `SIVmac239` \(`\+{siv['delta_r2_pass2']}`\), but negative on `SARS coronavirus` \(`{sars['delta_r2_pass2']}`\), `human:HERV-K10` \(`{herv['delta_r2_pass2']}`\), `human:OAZ1` \(`{oaz['delta_r2_pass2']}`\), `HCV:F protein` \(`{hcv['delta_r2_pass2']}`\), `HIV HXB2` \(`{hiv['delta_r2_pass2']}`\)",
    )

    # 8. Vault-seal static & result integrity guards
    v02_src = (SCRIPTS / "radon_v02_dev_smoke.py").read_text(encoding="utf-8")
    v03t_src = (SCRIPTS / "radon_v03_terminators_triads.py").read_text(encoding="utf-8")
    v03m_src = (SCRIPTS / "radon_v03_mirbase_dev.py").read_text(encoding="utf-8")
    v03p_src = (SCRIPTS / "radon_v03_mikl_prf_dev.py").read_text(encoding="utf-8")
    chk("vault.ecoli_v02_guard", 'if chrom != "NC_000913.2":' in v02_src, "E. coli DEV-only chrom guard in v02")
    chk("vault.bsub_v02_guard", "(pot // 100_000) % 5 not in (0, 1)" in v02_src and "5_000 <= (pot % 100_000) < 95_000" in v02_src, "B. subtilis DEV guard in v02")
    chk("vault.bsub_v03_guard", "(pot // 100_000) % 5 not in (0, 1)" in v03t_src and "5_000 <= (pot % 100_000) < 95_000" in v03t_src, "B. subtilis DEV guard in v03")
    chk("vault.mirbase_guard", "if mirbase_bucket(fam) >= 50:" in v03m_src, "miRBase DEV bucket guard in v03")
    chk("vault.prf_guard", "if prf_bucket(cluster_id) >= 50:" in v03p_src, "Mikl PRF DEV bucket guard in v03")

    # Ensure zero sealed identifiers leaked into results/*.json
    forbidden_tokens = ["GSM2500127", "NC_000964", "GSM2971251", "GSM2971249", "Caulobacter", "Vibrio"]
    all_res_text = "\n".join(p.read_text(encoding="utf-8") for p in sorted(RES.glob("*.json")))
    for tok in forbidden_tokens:
        chk(f"vault.no_leak_{tok}", tok not in all_res_text, f"must not appear in results/*.json")

    # Verify every cluster in v03_mikl_prf_dev.json strictly satisfies prf_bucket < 50
    for cl in v03_prf["by_cluster"]:
        b = int(hashlib.sha256(f"weft_radon_v02:{cl}".encode("utf-8")).hexdigest()[:8], 16) % 100
        chk(f"vault.prf_cluster_{cl}", b < 50, f"bucket={b} must be < 50")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    for label, ok, detail in checks:
        status = "PASS" if ok else "FAIL"
        if not ok:
            print(f"[{status}] {label}: {detail}")
    print(f"Parity & Vault Verification: {n_pass}/{n_tot} checks PASSED.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())

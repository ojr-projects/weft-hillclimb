#!/usr/bin/env python3
"""Track 05 (WEFT-Ribo) AUDIT 2 (`VAL_DEV` Unseal) Deterministic Scorecard & Parity Verifier.

Modes:
  - `--score-only`: Deterministically scores every pre-registered gate under `T05-S21` +
    pre-unseal `T05-S23` amendment (`a7ef4e4`), integrates `T05-S22` null concordance, verifies
    `engine_sha256` + `VAULT_FINAL` isolation, and writes `results/v06_audit2_scorecard.json`.
  - Default (full verification): Recomputes/checks `v06_audit2_scorecard.json`, verifies every
    SHA256 digest in §1 of `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_2.md` (including self-SHA256),
    and verifies complete numeric & gate-table parity across the handoff.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parents[3]
WS = ROOT / "workspaces" / "05_weft_ribo"
RES = WS / "results"
SCRIPTS = WS / "scripts"
SPLITS = WS / "splits"
HANDOFF = ROOT / "docs" / "audit" / "HANDOFF_05_WEFT_RIBO_AUDIT_2.md"

PRIM = "primary_multi_mapping_purged"
AA7 = "sensitivity_aa7mer_homology_purged"
FULL = "sensitivity_full_unpurged"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_ratio(s: str) -> Tuple[int, int]:
    a, b = s.split("/")
    return int(a), int(b)


def build_scorecard(vd: Dict, s22: Dict) -> Dict:
    subsets = (PRIM, AA7, FULL)
    gated_subsets = (PRIM, AA7)
    rows: List[Dict] = []

    def add_gate_row(
        family: str,
        split: str,
        metric: str,
        bar_desc: str,
        gated: bool,
        eval_fn,
    ) -> None:
        per_sub = {}
        for sub in subsets:
            val_str, ok, extra = eval_fn(sub)
            per_sub[sub] = {"value": val_str, "pass": bool(ok), **extra}
        gated_pass = all(per_sub[sub]["pass"] for sub in gated_subsets) if gated else None
        rows.append(
            {
                "family": family,
                "split": split,
                "metric": metric,
                "bar": bar_desc,
                "gated": gated,
                "gated_pass": gated_pass,
                "subsets": per_sub,
            }
        )

    def fmt_ci(entry: Dict) -> str:
        return f"{entry['dLL']:+.2f} [{entry['ci95'][0]:+.2f}, {entry['ci95'][1]:+.2f}]"

    # P1 Pooled (T05-S21 + T05-S23 demotion of MLP_3seed)
    for cname, gated, rule_desc, fn in [
        ("v06_vs_O1", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_Dense21", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_Dense21_AdjSyn", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_DenseTriEPA15", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_v05_Full", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_GBDT", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_MLP_1seed", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_MLP_3seed", False, "Reported benchmark only (T05-S23)", lambda e: True),
        ("Harm128Tri2_vs_Tri2", False, "Secondary ablation only", lambda e: True),
        ("Harm128Tri2_vs_Dense21", False, "Secondary ablation only", lambda e: True),
    ]:
        def mk_p1(cn=cname, f=fn):
            def _ev(sub: str):
                e = vd["P1_pooled"]["subsets"][sub][cn]
                return fmt_ci(e), f(e), {"dLL": e["dLL"], "ci95": e["ci95"]}
            return _ev
        add_gate_row("P1", "pooled", cname, rule_desc, gated, mk_p1())

    # P2 B1 -> B2 (T05-S21 #3)
    for cname, gated, rule_desc, fn in [
        ("v06_vs_O1", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_Dense21", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_Dense21_AdjSyn", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_DenseTriEPA15", True, "dLL > 0.0", lambda e: e["dLL"] > 0.0),
        ("v06_vs_v05_Full", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_GBDT", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_MLP_1seed", False, "Reported only (T05-S21)", lambda e: True),
        ("v06_vs_MLP_3seed", False, "Reported only (T05-S21)", lambda e: True),
        ("Harm128Tri2_vs_Tri2", False, "Secondary ablation only", lambda e: True),
    ]:
        def mk_b12(cn=cname, f=fn):
            def _ev(sub: str):
                e = vd["P2_cross_batch"]["B1_to_B2"]["subsets"][sub][cn]
                return fmt_ci(e), f(e), {"dLL": e["dLL"], "ci95": e["ci95"]}
            return _ev
        add_gate_row("P2", "B1_to_B2", cname, rule_desc, gated, mk_b12())

    # P2 B2 -> B1 (T05-S21 #2)
    for cname, gated, rule_desc, fn in [
        ("v06_vs_O1", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_Dense21", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_Dense21_AdjSyn", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_DenseTriEPA15", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_v05_Full", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_GBDT", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_MLP_1seed", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_MLP_3seed", False, "Reported only (T05-S21)", lambda e: True),
        ("Harm128Tri2_vs_Tri2", False, "Secondary ablation only", lambda e: True),
    ]:
        def mk_b21(cn=cname, f=fn):
            def _ev(sub: str):
                e = vd["P2_cross_batch"]["B2_to_B1"]["subsets"][sub][cn]
                return fmt_ci(e), f(e), {"dLL": e["dLL"], "ci95": e["ci95"]}
            return _ev
        add_gate_row("P2", "B2_to_B1", cname, rule_desc, gated, mk_b21())

    # S1 Disjoint-Gene Concordance (T05-S21 #5 & T05-S22)
    s22_sum = s22["real_vs_max_null_summary"]
    for sp in ("pooled", "B1_to_B2", "B2_to_B1"):
        r_min_o2 = 0.45 if sp == "pooled" else 0.35
        def mk_o2(split=sp, thr=r_min_o2):
            def _ev(sub: str):
                d = vd["S1_disjoint_gene_cell_concordance"][sub][split]["order2_all21_post_o1"]
                sn, sd = parse_ratio(d["top20_same_sign"])
                zn, zd = parse_ratio(d["top20_same_sign_and_abs_z_ge_2"])
                ok = (d["pearson_r"] >= thr) and (sn >= 18) and (zn >= 18)
                null_info = s22_sum[sub]["order2_all21_post_o1"]
                ex = bool(d["pearson_r"] > null_info["max_null_r"])
                return (
                    f"r={d['pearson_r']:.4f}, sign={d['top20_same_sign']}, z2={d['top20_same_sign_and_abs_z_ge_2']}",
                    ok,
                    {**d, "s22_max_null_r": null_info["max_null_r"], "s22_max_null_contrast": null_info["max_null_contrast"], "s22_exceeds_all_nulls": ex},
                )
            return _ev
        add_gate_row("S1", sp, "order2_all21_post_o1", f"r >= {r_min_o2:.2f}; sign >= 18/20; z2 >= 18/20", True, mk_o2())

        r_min_o3 = 0.35 if sp == "pooled" else 0.25
        for o3k in ("order3_epa_only_post_uncapped_o2", "order3_tri2_post_uncapped_o2"):
            def mk_o3(split=sp, stat=o3k, thr=r_min_o3):
                def _ev(sub: str):
                    d = vd["S1_disjoint_gene_cell_concordance"][sub][split][stat]
                    sn, _ = parse_ratio(d["top20_same_sign"])
                    ok = (d["pearson_r"] >= thr) and (sn >= 13)
                    null_info = s22_sum[sub][stat]
                    ex = bool(d["pearson_r"] > null_info["max_null_r"])
                    return (
                        f"r={d['pearson_r']:.4f}, sign={d['top20_same_sign']}, z2={d['top20_same_sign_and_abs_z_ge_2']}",
                        ok,
                        {**d, "s22_max_null_r": null_info["max_null_r"], "s22_max_null_contrast": null_info["max_null_contrast"], "s22_exceeds_all_nulls": ex},
                    )
                return _ev
            add_gate_row("S1", sp, o3k, f"r >= {r_min_o3:.2f}; sign >= 13/20", True, mk_o3())

    # S2 Negative Controls (T05-S21 #1 & #6)
    for cname, rule_desc, fn in [
        ("WT1_vs_WT2", "v06_vs_O1 ci_strictly_pos==False AND v06_vs_Dense21 <= 0.0",
         lambda nsub, p1_o1: (not nsub["v06_vs_O1"]["ci_strictly_pos"]) and (nsub["v06_vs_Dense21"]["dLL"] <= 0.0)),
        ("d1_vs_d2", "(v06_vs_O1 ci_pos==False OR < 0.10*P1) AND v06_vs_Dense21 <= 0.0",
         lambda nsub, p1_o1: ((not nsub["v06_vs_O1"]["ci_strictly_pos"]) or (nsub["v06_vs_O1"]["dLL"] < 0.10 * p1_o1)) and (nsub["v06_vs_Dense21"]["dLL"] <= 0.0)),
        ("Swapped_d1WT2_vs_WT1d2", "v06_vs_Dense21 <= 0.0 AND v06_vs_O1 < 0.25*P1",
         lambda nsub, p1_o1: (nsub["v06_vs_Dense21"]["dLL"] <= 0.0) and (nsub["v06_vs_O1"]["dLL"] < 0.25 * p1_o1)),
    ]:
        def mk_s2(cn=cname, f=fn):
            def _ev(sub: str):
                nsub = vd["S2_negative_controls"][cn]["subsets"][sub]
                p1_o1 = vd["P1_pooled"]["subsets"][sub]["v06_vs_O1"]["dLL"]
                ok = f(nsub, p1_o1)
                return (
                    f"v06_O1={nsub['v06_vs_O1']['dLL']:+.2f}; v06_D21={nsub['v06_vs_Dense21']['dLL']:+.2f} [{nsub['v06_vs_Dense21']['ci95'][0]:+.2f}, {nsub['v06_vs_Dense21']['ci95'][1]:+.2f}]",
                    ok,
                    {"v06_vs_O1": nsub["v06_vs_O1"], "v06_vs_Dense21": nsub["v06_vs_Dense21"], "p1_v06_vs_O1": p1_o1},
                )
            return _ev
        add_gate_row("S2", cname, "v06_vs_O1 & v06_vs_Dense21", rule_desc, True, mk_s2())

    gated_rows = [r for r in rows if r["gated"]]
    n_gated = len(gated_rows)
    n_prim_pass = sum(1 for r in gated_rows if r["subsets"][PRIM]["pass"])
    n_aa7_pass = sum(1 for r in gated_rows if r["subsets"][AA7]["pass"])
    n_both_pass = sum(1 for r in gated_rows if r["gated_pass"])
    all_confirmed = (n_both_pass == n_gated)

    # Check §5 AA7 homology sign-reversal rule explicitly
    core_keys = ("v06_vs_Dense21", "v06_vs_DenseTriEPA15", "v06_vs_v05_Full", "v06_vs_GBDT")
    aa7_sign_rev = False
    for r in rows:
        if r["family"] in ("P1", "P2") and r["metric"] in core_keys:
            if r["subsets"][PRIM]["pass"] and (r["subsets"][AA7]["dLL"] <= 0.0):
                aa7_sign_rev = True

    if all_confirmed:
        verdict = "CONFIRMED — VAL_DEV PASSED (READY FOR AUDIT 2 -> AUDIT 3 VAULT_FINAL PRE-UNSEAL)"
    elif aa7_sign_rev:
        verdict = "FAIL / HOMOLOGY-CONFOUNDED"
    else:
        verdict = "FAIL — ONE OR MORE GATED CLAIMS MISSED ON VAL_DEV"

    # L-BFGS convergence check across all blocks
    lbfgs_blocks = [
        ("P1_pooled", vd["P1_pooled"]["lbfgs_status"]),
        ("P2_B1_to_B2", vd["P2_cross_batch"]["B1_to_B2"]["lbfgs_status"]),
        ("P2_B2_to_B1", vd["P2_cross_batch"]["B2_to_B1"]["lbfgs_status"]),
        ("S2_WT1_vs_WT2", vd["S2_negative_controls"]["WT1_vs_WT2"]["lbfgs_status"]),
        ("S2_d1_vs_d2", vd["S2_negative_controls"]["d1_vs_d2"]["lbfgs_status"]),
        ("S2_Swapped", vd["S2_negative_controls"]["Swapped_d1WT2_vs_WT1d2"]["lbfgs_status"]),
    ]
    n_lbfgs_tot = sum(len(b) for _, b in lbfgs_blocks)
    n_lbfgs_ok = sum(1 for _, b in lbfgs_blocks for m in b.values() if m["success"])

    return {
        "verdict": verdict,
        "all_gated_confirmed": all_confirmed,
        "aa7_homology_sign_reversal": aa7_sign_rev,
        "counts": {
            "n_gated_rows": n_gated,
            "primary_pass": n_prim_pass,
            "aa7mer_pass": n_aa7_pass,
            "joint_both_pass": n_both_pass,
            "lbfgs_success": n_lbfgs_ok,
            "lbfgs_total": n_lbfgs_tot,
        },
        "subset_counts": vd["subset_counts"],
        "orf_counts": vd["orf_counts"],
        "rows": rows,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--score-only", action="store_true", help="Compute and save v06_audit2_scorecard.json without handoff parity checks.")
    args = ap.parse_args()

    vd_path = RES / "v06_val_dev_confirmatory.json"
    s22_path = RES / "v06_val_dev_s22_null_concordance.json"
    sc_path = RES / "v06_audit2_scorecard.json"

    vd_text = vd_path.read_text(encoding="utf-8")
    s22_text = s22_path.read_text(encoding="utf-8")
    vd = json.loads(vd_text)
    s22 = json.loads(s22_text)

    sc = build_scorecard(vd, s22)
    sc_path.write_text(json.dumps(sc, indent=2), encoding="utf-8")
    print(f"Scorecard Verdict: {sc['verdict']}")
    print(f"Gated Pass Summary: primary={sc['counts']['primary_pass']}/{sc['counts']['n_gated_rows']}, aa7={sc['counts']['aa7mer_pass']}/{sc['counts']['n_gated_rows']}, joint={sc['counts']['joint_both_pass']}/{sc['counts']['n_gated_rows']}; L-BFGS={sc['counts']['lbfgs_success']}/{sc['counts']['lbfgs_total']}")

    if args.score_only:
        return 0

    handoff_text = HANDOFF.read_text(encoding="utf-8")
    checks: List[Tuple[str, bool, str]] = []

    def chk(label: str, ok: bool, detail: str) -> None:
        checks.append((label, ok, detail))

    def fmt_ci2(ci: list) -> str:
        return f"[{ci[0]:+.2f}, {ci[1]:+.2f}]"

    # 1. File SHA256s in §1 of HANDOFF_05_WEFT_RIBO_AUDIT_2.md (including self-hash)
    sha_files = [
        ("splits/VAL_DEV_PREREGISTRATION.md", SPLITS / "VAL_DEV_PREREGISTRATION.md"),
        ("splits/yeast_paralog_clusters.json", SPLITS / "yeast_paralog_clusters.json"),
        ("scripts/ribo_v02_harmonic_skat_gate.py", SCRIPTS / "ribo_v02_harmonic_skat_gate.py"),
        ("scripts/ribo_v06_val_dev_runner.py", SCRIPTS / "ribo_v06_val_dev_runner.py"),
        ("scripts/ribo_v06_mlp_gpu_worker.py", SCRIPTS / "ribo_v06_mlp_gpu_worker.py"),
        ("scripts/ribo_v06_yeast_pass3.py", SCRIPTS / "ribo_v06_yeast_pass3.py"),
        ("scripts/ribo_v06_val_dev_s22_null_concordance.py", SCRIPTS / "ribo_v06_val_dev_s22_null_concordance.py"),
        ("scripts/verify_audit2_parity.py", SCRIPTS / "verify_audit2_parity.py"),
        ("results/v06_val_dev_confirmatory.json", vd_path),
        ("results/v06_val_dev_confirmatory_stdout.log", RES / "v06_val_dev_confirmatory_stdout.log"),
        ("results/v06_val_dev_s22_null_concordance.json", s22_path),
        ("results/v06_audit2_scorecard.json", sc_path),
    ]
    for label, path in sha_files:
        dig = sha256_file(path)
        chk(f"sha256.{label}", dig in handoff_text, f"expected {dig} for {label}")

    # 2. Locked engine_sha256 & VAULT_FINAL isolation
    eng_sha = sha256_file(SCRIPTS / "ribo_v02_harmonic_skat_gate.py")
    chk("engine_sha.val_dev", vd.get("engine_sha256") == eng_sha, f"got {vd.get('engine_sha256')}")
    chk("engine_sha.s22", s22.get("engine_sha256") == eng_sha, f"got {s22.get('engine_sha256')}")
    chk(
        "vault_final.sealed",
        vd["orf_counts"]["vault_final_skipped"] == 1465
        and s22["orf_counts"]["vault_final_skipped"] == 1465
        and vd["orf_counts"]["VAL_DEV_valid_single_exon"] == 1415
        and vd["subset_counts"]["n_primary_multi_mapping_purged"] == 1330
        and ("VAULT_FINAL" not in vd_text)
        and ("VAULT_FINAL" not in s22_text),
        "VAULT_FINAL must be strictly skipped (1465) and absent from result JSONs",
    )

    # 3. Every gate metric's primary & aa7mer dLL / r must appear in HANDOFF_05_WEFT_RIBO_AUDIT_2.md
    for r in sc["rows"]:
        fam, sp, met = r["family"], r["split"], r["metric"]
        if fam in ("P1", "P2"):
            for sub in (PRIM, AA7):
                d = r["subsets"][sub]
                tok = f"{d['dLL']:+.2f}"
                ci_tok = fmt_ci2(d["ci95"])
                chk(f"parity.{fam}.{sp}.{met}.{sub}", (tok in handoff_text) and (ci_tok in handoff_text), f"missing {tok} {ci_tok}")
        elif fam == "S1":
            for sub in (PRIM, AA7):
                d = r["subsets"][sub]
                r_tok = f"{d['pearson_r']:.4f}"
                chk(f"parity.S1.{sp}.{met}.{sub}", (r_tok in handoff_text) and (d["top20_same_sign"] in handoff_text), f"missing {r_tok} / {d['top20_same_sign']}")
        elif fam == "S2":
            for sub in (PRIM, AA7):
                d = r["subsets"][sub]
                o1_tok = f"{d['v06_vs_O1']['dLL']:+.2f}"
                d21_tok = f"{d['v06_vs_Dense21']['dLL']:+.2f}"
                chk(f"parity.S2.{sp}.{sub}", (o1_tok in handoff_text) and (d21_tok in handoff_text), f"missing {o1_tok} / {d21_tok}")

    # 4. S22 null concordance numbers in HANDOFF
    for cname, cdata in s22["null_concordance_pooled_design"].items():
        for sub in (PRIM, AA7):
            for stat in ("order2_all21_post_o1", "order3_epa_only_post_uncapped_o2", "order3_tri2_post_uncapped_o2"):
                rtok = f"{cdata['subsets'][sub][stat]['pearson_r']:.4f}"
                chk(f"parity.S22.{cname}.{stat}.{sub}", rtok in handoff_text, f"missing {rtok}")

    # 5. Summary counts & verdict present in HANDOFF
    chk("parity.verdict_present", sc["verdict"] in handoff_text, f"missing verdict `{sc['verdict']}`")
    cnt_tok = f"{sc['counts']['joint_both_pass']}/{sc['counts']['n_gated_rows']}"
    chk("parity.gated_count", cnt_tok in handoff_text, f"missing count `{cnt_tok}`")

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_tot = len(checks)
    for label, ok, detail in checks:
        if not ok:
            print(f"[FAIL] {label}: {detail}")
    print(f"Track 05 AUDIT 2 Parity, Engine-SHA256 & Vault Verification: {n_pass}/{n_tot} checks PASSED.")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())

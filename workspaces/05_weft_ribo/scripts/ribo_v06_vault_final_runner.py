#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) v0.6 — SHA-Pinned Executable `VAULT_FINAL` Runner (`AUDIT 3`, `T05-S26`).

STRICT VAULT GOVERNANCE:
  - `--mode dev_val_regression`: Loads ONLY `("DEV", "VAL_DEV")` (`vault_final_skipped == 1465`
    asserted BEFORE any sequence/count extraction; `VAULT_FINAL` ORFs are NEVER parsed). Fits on
    `DEV` (`2,806` ORFs) and scores `VAL_DEV` (`1,415` ORFs), reproducing `v06_val_dev_confirmatory.json`
    and `v06_val_dev_s22_null_concordance.json` identically across all shared statistics plus computing
    the `AUDIT 3` embedded scorecard.
  - `--mode unseal_vault_final --confirm-audit2-preunseal-go`: Fits frozen `v0.6` hyperparameters
    strictly on `DEV + VAL_DEV` (`4,221` ORFs) and evaluates `VAULT_FINAL` (`1,356` ORFs: `1,264`
    `primary_multi_mapping_purged` and `1,234` `sensitivity_aa7mer_homology_purged`), running all 4
    `S22` null contrasts in the same execution and refusing to overwrite any existing output JSON.

Writes:
  - `--mode dev_val_regression` -> `workspaces/05_weft_ribo/results/v06_vault_runner_valdev_regression.json`
  - `--mode unseal_vault_final --confirm-audit2-preunseal-go` -> `workspaces/05_weft_ribo/results/v06_vault_final_confirmatory.json`
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import sys
import tarfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
import scipy
import sklearn

SCRIPT_DIR = Path(__file__).resolve().parent
SPLITS_DIR = SCRIPT_DIR.parent / "splits"
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import CODON_TO_IDX  # noqa: E402
from ribo_v01_gateB_yeast_dev import (  # noqa: E402
    FASTA_GZ,
    GFF_GZ,
    RC_MAP,
    RESULTS_DIR,
    TAR_PATH,
    extract_codon_window_dataset,
    load_saccer3_genome,
    load_wig_integer_counts,
    ribo_gene_split,
)
from ribo_v02_harmonic_skat_gate import engine_sha256  # noqa: E402
from ribo_v06_val_dev_runner import (  # noqa: E402
    AA7_SENS_THRESH,
    BOOT_SEED,
    FROZEN_ASITE_DELTA_NT,
    FROZEN_DENSE21_RIDGE,
    FROZEN_EPA15_RIDGE,
    FROZEN_GBDT_CFG,
    FROZEN_HARM128_RIDGE,
    FROZEN_HARM128_TRI2_RIDGE,
    FROZEN_MIN_BATCH_READS,
    FROZEN_MIN_NULL_READS,
    FROZEN_MIN_TOT_READS,
    FROZEN_MLP_CFG,
    FROZEN_O1_RIDGE,
    FROZEN_TRI2_MIN1_RIDGE,
    N_BOOT,
    PARALOG_PATH,
    bootstrap_family_contrasts,
    compute_aa7mer_max_containment,
    eval_disjoint_gene_cell_concordance,
    fit_and_score_all_models,
    remap_ids,
)
from ribo_v06_yeast_pass3 import PINNED_SEEDS, SPLICEAI_PY  # noqa: E402

PREREG_PATH = SPLITS_DIR / "VAULT_FINAL_PREREGISTRATION.md"
VAULT_PURGE_PATH = SPLITS_DIR / "vault_final_paralog_purge.json"

PRIM = "primary_multi_mapping_purged"
AA7 = "sensitivity_aa7mer_homology_purged"
FULL = "sensitivity_full_unpurged"


def sha256_file_if_exists(path: Path) -> Optional[str]:
    if not path.exists():
        return None
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_all_split_single_exon_orfs(
    genome: Dict[str, str],
    acc_to_chr: Dict[str, str],
    allowed_splits: Tuple[str, ...],
) -> Tuple[Dict[str, List[Dict]], Dict[str, int]]:
    """Parse nuclear single-exon CDS ORFs strictly for `allowed_splits`."""
    cds_by_orf: Dict[str, List[Tuple[str, int, int, str]]] = {}
    with gzip.open(GFF_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            acc, _, _, s_str, e_str, _, strand, _, attrs = parts
            cname = acc_to_chr.get(acc)
            if cname is None or cname == "chrM":
                continue
            m_lt = re.search(r"locus_tag=([^;]+)", attrs) or re.search(r"Name=([^;]+)", attrs)
            if not m_lt:
                continue
            cds_by_orf.setdefault(m_lt.group(1).strip(), []).append((cname, int(s_str), int(e_str), strand))

    counts = {
        "total_nuclear_orfs": 0,
        "vault_final_skipped": 0,
        "val_dev_skipped": 0,
        "dev_skipped": 0,
        "DEV_valid_single_exon": 0,
        "VAL_DEV_valid_single_exon": 0,
        "VAULT_FINAL_valid_single_exon": 0,
    }
    by_split: Dict[str, List[Dict]] = {sp: [] for sp in allowed_splits}

    for orf_id in sorted(cds_by_orf.keys()):
        counts["total_nuclear_orfs"] += 1
        sp = ribo_gene_split(orf_id)
        if sp not in allowed_splits:
            counts[f"{sp.lower()}_skipped"] += 1
            continue

        segs = cds_by_orf[orf_id]
        if len(segs) != 1:
            continue
        cname, s1, e1, strand = segs[0]
        seq_len = e1 - s1 + 1
        if seq_len < 180 or seq_len % 3 != 0:
            continue
        chrom_seq = genome[cname]
        if s1 < 60 or e1 + 60 > len(chrom_seq):
            continue
        raw = chrom_seq[s1 - 1: e1]
        cds = raw if strand == "+" else raw.translate(RC_MAP)[::-1]
        if not cds.startswith("ATG") or cds[-3:] not in ("TAA", "TAG", "TGA"):
            continue
        n_cod = len(cds) // 3 - 1
        cod_idx = np.empty(n_cod, dtype=np.int32)
        ok = True
        for k in range(n_cod):
            idx = CODON_TO_IDX.get(cds[3 * k: 3 * k + 3], -1)
            if idx < 0:
                ok = False
                break
            cod_idx[k] = idx
        if not ok:
            continue
        counts[f"{sp}_valid_single_exon"] += 1
        by_split[sp].append({
            "orf_id": orf_id,
            "chrom": cname,
            "s1": s1,
            "e1": e1,
            "strand": strand,
            "n_codons": n_cod,
            "codons": cod_idx,
        })
    return by_split, counts


def score_vault_claims(out_core: Dict) -> Dict:
    """Deterministically evaluate the 30 primary gated claims + 3 secondary Harm128 claims (`T05-S26`)."""
    subsets = (PRIM, AA7, FULL)
    gated_subsets = (PRIM, AA7)
    rows: List[Dict] = []
    sec_rows: List[Dict] = []

    def fmt_ci(entry: Dict) -> str:
        return f"{entry['dLL']:+.2f} [{entry['ci95'][0]:+.2f}, {entry['ci95'][1]:+.2f}]"

    def add_row(target_list: List[Dict], family: str, split: str, metric: str, rule_desc: str, gated: bool, ev_fn) -> None:
        per_sub = {}
        for sub in subsets:
            val_str, ok, extra = ev_fn(sub)
            per_sub[sub] = {"value": val_str, "pass": bool(ok), **extra}
        joint = all(per_sub[s]["pass"] for s in gated_subsets)
        target_list.append({
            "family": family,
            "split": split,
            "metric": metric,
            "bar": rule_desc,
            "gated": gated,
            "joint_prim_aa7_pass": joint,
            "subsets": per_sub,
        })

    # P1 Pooled: 6 gated claims (zero MLP gates per T05-S26 #4); MLP & Harm128 reported separately
    for cname, gated, rule_desc in [
        ("v06_vs_O1", True, "ci_lo > 0.0"),
        ("v06_vs_Dense21", True, "ci_lo > 0.0"),
        ("v06_vs_Dense21_AdjSyn", True, "ci_lo > 0.0"),
        ("v06_vs_DenseTriEPA15", True, "ci_lo > 0.0"),
        ("v06_vs_v05_Full", True, "ci_lo > 0.0"),
        ("v06_vs_GBDT", True, "ci_lo > 0.0"),
        ("v06_vs_MLP_1seed", False, "Reported benchmark only (T05-S26 #4)"),
        ("v06_vs_MLP_3seed", False, "Reported benchmark only (T05-S26 #4)"),
    ]:
        def mk_p1(cn=cname):
            def _ev(sub: str):
                e = out_core["P1_pooled"]["subsets"][sub][cn]
                return fmt_ci(e), e["ci95"][0] > 0.0, {"dLL": e["dLL"], "ci95": e["ci95"]}
            return _ev
        add_row(rows, "P1", "pooled", cname, rule_desc, gated, mk_p1())

    # P2 B1 -> B2: 6 gated claims (DenseTriEPA15 point > 0; rest ci_lo > 0)
    for cname, gated, rule_desc, fn in [
        ("v06_vs_O1", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_Dense21", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_Dense21_AdjSyn", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_DenseTriEPA15", True, "dLL > 0.0", lambda e: e["dLL"] > 0.0),
        ("v06_vs_v05_Full", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_GBDT", True, "ci_lo > 0.0", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_MLP_1seed", False, "Reported benchmark only (T05-S26 #4)", lambda e: e["ci95"][0] > 0.0),
        ("v06_vs_MLP_3seed", False, "Reported benchmark only (T05-S26 #4)", lambda e: e["ci95"][0] > 0.0),
    ]:
        def mk_b12(cn=cname, f=fn):
            def _ev(sub: str):
                e = out_core["P2_cross_batch"]["B1_to_B2"]["subsets"][sub][cn]
                return fmt_ci(e), f(e), {"dLL": e["dLL"], "ci95": e["ci95"]}
            return _ev
        add_row(rows, "P2", "B1_to_B2", cname, rule_desc, gated, mk_b12())

    # P2 B2 -> B1: 6 gated claims
    for cname, gated, rule_desc in [
        ("v06_vs_O1", True, "ci_lo > 0.0"),
        ("v06_vs_Dense21", True, "ci_lo > 0.0"),
        ("v06_vs_Dense21_AdjSyn", True, "ci_lo > 0.0"),
        ("v06_vs_DenseTriEPA15", True, "ci_lo > 0.0"),
        ("v06_vs_v05_Full", True, "ci_lo > 0.0"),
        ("v06_vs_GBDT", True, "ci_lo > 0.0"),
        ("v06_vs_MLP_1seed", False, "Reported benchmark only (T05-S26 #4)"),
        ("v06_vs_MLP_3seed", False, "Reported benchmark only (T05-S26 #4)"),
    ]:
        def mk_b21(cn=cname):
            def _ev(sub: str):
                e = out_core["P2_cross_batch"]["B2_to_B1"]["subsets"][sub][cn]
                return fmt_ci(e), e["ci95"][0] > 0.0, {"dLL": e["dLL"], "ci95": e["ci95"]}
            return _ev
        add_row(rows, "P2", "B2_to_B1", cname, rule_desc, gated, mk_b21())

    # S1: 9 gated claims based strictly on Pearson real_r > max_null_r in the same run (T05-S26 #3)
    s1_sum = out_core["S1_real_vs_max_null_summary"]
    for sp in ("pooled", "B1_to_B2", "B2_to_B1"):
        for stat in ("order2_all21_post_o1", "order3_epa_only_post_uncapped_o2", "order3_tri2_post_uncapped_o2"):
            def mk_s1(split=sp, st=stat):
                def _ev(sub: str):
                    d = out_core["S1_disjoint_gene_cell_concordance"][sub][split][st]
                    nsum = s1_sum[sub][st]
                    ok = d["pearson_r"] > nsum["max_null_r"]
                    return (
                        f"r={d['pearson_r']:.4f} (rho={d['spearman_rho']:.4f}) vs max_null_r={nsum['max_null_r']:.4f}",
                        ok,
                        {
                            "pearson_r": d["pearson_r"],
                            "spearman_rho": d["spearman_rho"],
                            "max_null_r": nsum["max_null_r"],
                            "max_null_spearman_rho": nsum["max_null_spearman_rho"],
                            "max_null_contrast": nsum["max_null_contrast"],
                            "margin_r": round(float(d["pearson_r"] - nsum["max_null_r"]), 4),
                            "margin_rho": round(float(d["spearman_rho"] - nsum["max_null_spearman_rho"]), 4),
                        },
                    )
                return _ev
            add_row(rows, "S1", sp, stat, "real_pearson_r > max_null_r (in-run T05-S26 #3)", True, mk_s1())

    # S2: 3 gated negative controls (Dense21_vs_O1 also logged for T05-S28)
    for cname, rule_desc, fn in [
        ("WT1_vs_WT2", "v06_vs_O1 ci_pos==False AND v06_vs_Dense21 <= 0.0",
         lambda nsub, p1_o1: (not nsub["v06_vs_O1"]["ci_strictly_pos"]) and (nsub["v06_vs_Dense21"]["dLL"] <= 0.0)),
        ("d1_vs_d2", "(v06_vs_O1 ci_pos==False OR <0.10*P1) AND v06_vs_Dense21 <= 0.0",
         lambda nsub, p1_o1: ((not nsub["v06_vs_O1"]["ci_strictly_pos"]) or (nsub["v06_vs_O1"]["dLL"] < 0.10 * p1_o1)) and (nsub["v06_vs_Dense21"]["dLL"] <= 0.0)),
        ("Swapped_d1WT2_vs_WT1d2", "v06_vs_Dense21 <= 0.0 AND v06_vs_O1 < 0.25*P1",
         lambda nsub, p1_o1: (nsub["v06_vs_Dense21"]["dLL"] <= 0.0) and (nsub["v06_vs_O1"]["dLL"] < 0.25 * p1_o1)),
    ]:
        def mk_s2(cn=cname, f=fn):
            def _ev(sub: str):
                nsub = out_core["S2_negative_controls"][cn]["subsets"][sub]
                p1_o1 = out_core["P1_pooled"]["subsets"][sub]["v06_vs_O1"]["dLL"]
                ok = f(nsub, p1_o1)
                return (
                    f"v06_O1={nsub['v06_vs_O1']['dLL']:+.2f}; v06_D21={nsub['v06_vs_Dense21']['dLL']:+.2f}; D21_O1={nsub['Dense21_vs_O1']['dLL']:+.2f}",
                    ok,
                    {
                        "v06_vs_O1": nsub["v06_vs_O1"],
                        "v06_vs_Dense21": nsub["v06_vs_Dense21"],
                        "Dense21_vs_O1": nsub["Dense21_vs_O1"],
                    },
                )
            return _ev
        add_row(rows, "S2", cname, "v06_vs_O1 & v06_vs_Dense21", rule_desc, True, mk_s2())

    # Secondary Harm128Tri2_vs_Tri2 claims (non-gating on primary, T05-S26 #6)
    for fam, blk, sp in [
        ("P1", out_core["P1_pooled"], "pooled"),
        ("P2", out_core["P2_cross_batch"]["B1_to_B2"], "B1_to_B2"),
        ("P2", out_core["P2_cross_batch"]["B2_to_B1"], "B2_to_B1"),
    ]:
        def mk_sec(b=blk):
            def _ev(sub: str):
                e = b["subsets"][sub]["Harm128Tri2_vs_Tri2"]
                return fmt_ci(e), e["ci95"][0] > 0.0, {"dLL": e["dLL"], "ci95": e["ci95"]}
            return _ev
        add_row(sec_rows, fam, sp, "Harm128Tri2_vs_Tri2", "Secondary ablation: ci_lo > 0.0", False, mk_sec())

    gated_rows = [r for r in rows if r["gated"]]
    n_gated = len(gated_rows)
    n_prim = sum(1 for r in gated_rows if r["subsets"][PRIM]["pass"])
    n_aa7 = sum(1 for r in gated_rows if r["subsets"][AA7]["pass"])
    n_joint = sum(1 for r in gated_rows if r["joint_prim_aa7_pass"])
    core_keys = ("v06_vs_Dense21", "v06_vs_DenseTriEPA15", "v06_vs_v05_Full", "v06_vs_GBDT")
    aa7_rev = any(
        r["subsets"][PRIM]["pass"] and (r["subsets"][AA7]["dLL"] <= 0.0)
        for r in gated_rows if r["family"] in ("P1", "P2") and r["metric"] in core_keys
    )
    if n_joint == n_gated:
        verdict = "CONFIRMED — ALL PRIMARY GATES PASSED JOINTLY"
    elif aa7_rev:
        verdict = "FAIL / HOMOLOGY-CONFOUNDED"
    else:
        verdict = "FAIL — ONE OR MORE PRIMARY GATED CLAIMS MISSED"

    return {
        "verdict": verdict,
        "all_primary_confirmed": bool(n_joint == n_gated),
        "aa7_homology_sign_reversal": bool(aa7_rev),
        "counts": {
            "n_primary_gated": n_gated,
            "primary_pass": n_prim,
            "aa7mer_pass": n_aa7,
            "joint_pass": n_joint,
            "secondary_harm128_joint_pass": sum(1 for r in sec_rows if r["joint_prim_aa7_pass"]),
            "secondary_harm128_total": len(sec_rows),
        },
        "primary_rows": rows,
        "secondary_rows": sec_rows,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["dev_val_regression", "unseal_vault_final"], required=True)
    parser.add_argument("--confirm-audit2-preunseal-go", action="store_true")
    parser.add_argument("--out-path", type=str, default=None, help="Optional scratch override for dev_val_regression only.")
    args = parser.parse_args()

    if args.mode == "unseal_vault_final":
        if not args.confirm_audit2_preunseal_go:
            raise SystemExit("REFUSED: `--mode unseal_vault_final` requires explicit `--confirm-audit2-preunseal-go` after Claude Fable pre-unseal GO!")
        if args.out_path is not None:
            raise SystemExit("REFUSED: `--out-path` is forbidden in `unseal_vault_final` mode.")
        default_vf = RESULTS_DIR / "v06_vault_final_confirmatory.json"
        if default_vf.exists():
            raise SystemExit(f"REFUSED (no-overwrite guard): {default_vf} already exists!")
        out_path = default_vf
        allowed_splits = ("DEV", "VAL_DEV", "VAULT_FINAL")
    else:
        out_path = Path(args.out_path) if args.out_path else (RESULTS_DIR / "v06_vault_runner_valdev_regression.json")
        allowed_splits = ("DEV", "VAL_DEV")

    t0 = time.time()
    p_data = json.loads(PARALOG_PATH.read_text(encoding="utf-8"))
    orf_map = p_data["orfs"]
    vf_purge_data = json.loads(VAULT_PURGE_PATH.read_text(encoding="utf-8"))

    genome, acc_to_chr = load_saccer3_genome()
    chrom_lens = {k: len(v) for k, v in genome.items()}
    by_split, orf_counts = load_all_split_single_exon_orfs(genome, acc_to_chr, allowed_splits)

    assert orf_counts["total_nuclear_orfs"] == 6008
    if args.mode == "dev_val_regression":
        assert "VAULT_FINAL" not in by_split
        assert orf_counts["vault_final_skipped"] == 1465
        assert len(by_split["DEV"]) == 2806
        assert len(by_split["VAL_DEV"]) == 1415
        train_orfs = by_split["DEV"]
        eval_orfs = by_split["VAL_DEV"]
        eval_names = [o["orf_id"] for o in eval_orfs]
        purged_mm = np.array([bool(orf_map[nm].get("val_dev_paralog_purged", False)) for nm in eval_names], dtype=bool)
        assert int((~purged_mm).sum()) == 1330
    else:
        assert orf_counts["vault_final_skipped"] == 0
        assert len(by_split["DEV"]) == 2806
        assert len(by_split["VAL_DEV"]) == 1415
        assert len(by_split["VAULT_FINAL"]) == 1356
        train_orfs = by_split["DEV"] + by_split["VAL_DEV"]
        eval_orfs = by_split["VAULT_FINAL"]
        assert len(train_orfs) == 4221
        assert len({o["orf_id"] for o in train_orfs} & {o["orf_id"] for o in eval_orfs}) == 0
        eval_names = [o["orf_id"] for o in eval_orfs]
        vf_map = vf_purge_data["vault_final_orfs"]
        assert set(vf_map.keys()) == set(eval_names)
        purged_mm = np.array([bool(vf_map[nm]["vault_final_paralog_purged"]) for nm in eval_names], dtype=bool)
        assert int(purged_mm.sum()) == 92
        assert int((~purged_mm).sum()) == 1264

    aa7_cont = compute_aa7mer_max_containment(eval_orfs, train_orfs)
    drop_aa7_020 = np.array([purged_mm[i] or (aa7_cont[nm] >= AA7_SENS_THRESH) for i, nm in enumerate(eval_names)], dtype=bool)
    drop_aa7_010 = np.array([purged_mm[i] or (aa7_cont[nm] >= 0.10) for i, nm in enumerate(eval_names)], dtype=bool)
    if args.mode == "unseal_vault_final":
        vf_map = vf_purge_data["vault_final_orfs"]
        for i, nm in enumerate(eval_names):
            assert bool(drop_aa7_020[i]) == bool(vf_map[nm]["aa7mer_ge_020_purged"]), f"AA7 0.20 mismatch on {nm}"
        assert int((~drop_aa7_020).sum()) == 1234

    lib_files = {
        "WT1": ("GSM2387084_WT1HS_plus.wig.gz", "GSM2387084_WT1HS_minus.wig.gz"),
        "WT2": ("GSM2532891_WT2HS_plus.wig.gz", "GSM2532891_WT2HS_minus.wig.gz"),
        "d1": ("GSM2387085_eIF5Ad1HS_plus.wig.gz", "GSM2387085_eIF5Ad1HS_minus.wig.gz"),
        "d2": ("GSM2532892_eIF5Ad2HS_plus.wig.gz", "GSM2532892_eIF5Ad2HS_minus.wig.gz"),
    }
    lib_counts = {}
    with tarfile.open(TAR_PATH, "r") as t_arc:
        for key, (fp, fm) in lib_files.items():
            lib_counts[key] = (
                load_wig_integer_counts(t_arc, fp, chrom_lens)[0],
                load_wig_integer_counts(t_arc, fm, chrom_lens)[0],
            )

    ds_tr = extract_codon_window_dataset(train_orfs, lib_counts, FROZEN_ASITE_DELTA_NT, min_tot_reads=FROZEN_MIN_TOT_READS)
    ds_te = extract_codon_window_dataset(eval_orfs, lib_counts, FROZEN_ASITE_DELTA_NT, min_tot_reads=FROZEN_MIN_TOT_READS)

    def gene_mask_for_ds(ds_obj: Dict, drop_set: Set[str]) -> np.ndarray:
        return np.array([nm not in drop_set for nm in ds_obj["orf_names"]], dtype=bool)

    def gene_fams_for_ds(ds_obj: Dict) -> List[str]:
        return [orf_map[nm]["family_id"] if nm in orf_map else nm for nm in ds_obj["orf_names"]]

    drop_sets = {
        PRIM: {eval_names[i] for i in np.flatnonzero(purged_mm)},
        AA7: {eval_names[i] for i in np.flatnonzero(drop_aa7_020)},
        FULL: set(),
    }
    main_contrasts = [
        ("v06_vs_O1", "v06_Primary", "O1"),
        ("v06_vs_Dense21", "v06_Primary", "Dense21"),
        ("v06_vs_Dense21_AdjSyn", "v06_Primary", "Dense21_Plus_AdjSyn"),
        ("v06_vs_DenseTriEPA15", "v06_Primary", "Dense21_Plus_DenseTriEPA15"),
        ("v06_vs_v05_Full", "v06_Primary", "v05_Full"),
        ("v06_vs_GBDT", "v06_Primary", "LogLoss_GBDT"),
        ("v06_vs_MLP_1seed", "v06_Primary", "LogLoss_MLP_1seed"),
        ("v06_vs_MLP_3seed", "v06_Primary", "LogLoss_MLP"),
        ("Harm128Tri2_vs_Tri2", "v06_Ablation_Harm128_Tri2", "v06_Primary"),
        ("Harm128Tri2_vs_Dense21", "v06_Ablation_Harm128_Tri2", "Dense21"),
        ("Harm128Tri2_vs_DenseTriEPA15", "v06_Ablation_Harm128_Tri2", "Dense21_Plus_DenseTriEPA15"),
        ("Harm128Tri2_vs_MLP_3seed", "v06_Ablation_Harm128_Tri2", "LogLoss_MLP"),
        ("Dense21_vs_O1", "Dense21", "O1"),
        ("DenseTriEPA15_vs_Dense21", "Dense21_Plus_DenseTriEPA15", "Dense21"),
        ("MLP_3seed_vs_O1", "LogLoss_MLP", "O1"),
        ("GBDT_vs_O1", "LogLoss_GBDT", "O1"),
    ]

    # 1. P1 Pooled
    print(f"=== Running {args.mode} Pooled (P1) ===", flush=True)
    res_p1 = fit_and_score_all_models(
        ds_tr["X"], ds_tr["k_eif5ad"], ds_tr["n_tot"], ds_tr["gene_id"], ds_tr["n_genes"],
        ds_te["X"], ds_te["k_eif5ad"], ds_te["n_tot"], ds_te["gene_id"], ds_te["n_genes"],
        seed_offset=71000, full_ladder=True,
    )
    p1_by_subset = {
        sname: bootstrap_family_contrasts(res_p1["gene_qll"], gene_mask_for_ds(ds_te, dset), gene_fams_for_ds(ds_te), main_contrasts)
        for sname, dset in drop_sets.items()
    }

    # 2. P2 Cross-Batch B1 <-> B2
    print(f"=== Running {args.mode} Cross-Batch B1 <-> B2 (P2) ===", flush=True)
    m_tr_b1 = (ds_tr["d1"] + ds_tr["wt1"]) >= FROZEN_MIN_BATCH_READS
    m_tr_b2 = (ds_tr["d2"] + ds_tr["wt2"]) >= FROZEN_MIN_BATCH_READS
    m_te_b1 = (ds_te["d1"] + ds_te["wt1"]) >= FROZEN_MIN_BATCH_READS
    m_te_b2 = (ds_te["d2"] + ds_te["wt2"]) >= FROZEN_MIN_BATCH_READS
    p2_results = {}
    for dname, tr_m, k_tr, n_tr, te_m, k_te, n_te, so in [
        ("B1_to_B2", m_tr_b1, ds_tr["d1"], ds_tr["d1"] + ds_tr["wt1"], m_te_b2, ds_te["d2"], ds_te["d2"] + ds_te["wt2"], 72000),
        ("B2_to_B1", m_tr_b2, ds_tr["d2"], ds_tr["d2"] + ds_tr["wt2"], m_te_b1, ds_te["d1"], ds_te["d1"] + ds_te["wt1"], 73000),
    ]:
        gid_t_b, ng_t_b = remap_ids(ds_tr["gene_id"][tr_m])
        gid_e_b, ng_e_b = remap_ids(ds_te["gene_id"][te_m])
        u_e_g = np.unique(ds_te["gene_id"][te_m])
        e_names_b = [ds_te["orf_names"][g] for g in u_e_g]
        e_fams_b = [orf_map[nm]["family_id"] if nm in orf_map else nm for nm in e_names_b]
        r_cb = fit_and_score_all_models(
            ds_tr["X"][tr_m], k_tr[tr_m], n_tr[tr_m], gid_t_b, ng_t_b,
            ds_te["X"][te_m], k_te[te_m], n_te[te_m], gid_e_b, ng_e_b,
            seed_offset=so, full_ladder=True,
        )
        p2_results[dname] = {
            "rho_hat": r_cb["rho_hat"],
            "lbfgs_status": r_cb["lbfgs_status"],
            "subsets": {
                sname: bootstrap_family_contrasts(
                    r_cb["gene_qll"],
                    np.array([nm not in dset for nm in e_names_b], dtype=bool),
                    e_fams_b,
                    main_contrasts,
                )
                for sname, dset in drop_sets.items()
            },
        }

    # 3. S1 Disjoint-Gene Concordance (real contrasts)
    print(f"=== Running {args.mode} S1 Real Concordance ===", flush=True)
    s1_results = {}
    for sname, dset in drop_sets.items():
        gm_te = gene_mask_for_ds(ds_te, dset)
        sm_te = gm_te[ds_te["gene_id"]]
        gid_p_s, ng_p_s = remap_ids(ds_te["gene_id"][sm_te])
        s1_pooled = eval_disjoint_gene_cell_concordance(
            ds_tr["X"], ds_tr["k_eif5ad"], ds_tr["n_tot"], ds_tr["gene_id"], ds_tr["n_genes"],
            ds_te["X"][sm_te], ds_te["k_eif5ad"][sm_te], ds_te["n_tot"][sm_te], gid_p_s, ng_p_s,
        )
        m1e, m2e = m_te_b1 & sm_te, m_te_b2 & sm_te
        g1t, ng1t = remap_ids(ds_tr["gene_id"][m_tr_b1])
        g2t, ng2t = remap_ids(ds_tr["gene_id"][m_tr_b2])
        g1e, ng1e = remap_ids(ds_te["gene_id"][m1e])
        g2e, ng2e = remap_ids(ds_te["gene_id"][m2e])
        s1_b12 = eval_disjoint_gene_cell_concordance(
            ds_tr["X"][m_tr_b1], ds_tr["d1"][m_tr_b1], (ds_tr["d1"] + ds_tr["wt1"])[m_tr_b1], g1t, ng1t,
            ds_te["X"][m2e], ds_te["d2"][m2e], (ds_te["d2"] + ds_te["wt2"])[m2e], g2e, ng2e,
        )
        s1_b21 = eval_disjoint_gene_cell_concordance(
            ds_tr["X"][m_tr_b2], ds_tr["d2"][m_tr_b2], (ds_tr["d2"] + ds_tr["wt2"])[m_tr_b2], g2t, ng2t,
            ds_te["X"][m1e], ds_te["d1"][m1e], (ds_te["d1"] + ds_te["wt1"])[m1e], g1e, ng1e,
        )
        s1_results[sname] = {"pooled": s1_pooled, "B1_to_B2": s1_b12, "B2_to_B1": s1_b21}

    # 3b. In-Run S1 Null Concordance Reference across all 4 contrasts (T05-S26 #3)
    print(f"=== Running {args.mode} S1 4-Contrast Null Reference (T05-S26 #3) ===", flush=True)
    null_s1_specs = [
        ("WT1_vs_WT2", ds_tr["wt1"], ds_tr["wt1"] + ds_tr["wt2"], ds_te["wt1"], ds_te["wt1"] + ds_te["wt2"], 10),
        ("d1_vs_d2", ds_tr["d1"], ds_tr["d1"] + ds_tr["d2"], ds_te["d1"], ds_te["d1"] + ds_te["d2"], 10),
        ("Swapped_d1WT2_vs_WT1d2", ds_tr["d1"] + ds_tr["wt2"], ds_tr["n_tot"], ds_te["d1"] + ds_te["wt2"], ds_te["n_tot"], 20),
        ("Batch_B1_vs_B2", ds_tr["d1"] + ds_tr["wt1"], ds_tr["n_tot"], ds_te["d1"] + ds_te["wt1"], ds_te["n_tot"], 20),
    ]
    s1_null_results: Dict[str, Dict] = {}
    for cname, k_t, n_t, k_e, n_e, min_reads in null_s1_specs:
        mt, me = n_t >= min_reads, n_e >= min_reads
        gt, ngt = remap_ids(ds_tr["gene_id"][mt])
        s1_null_results[cname] = {"min_reads": min_reads, "subsets": {}}
        for sname, dset in drop_sets.items():
            sm_te = me & gene_mask_for_ds(ds_te, dset)[ds_te["gene_id"]]
            ge, nge = remap_ids(ds_te["gene_id"][sm_te])
            s1_null_results[cname]["subsets"][sname] = eval_disjoint_gene_cell_concordance(
                ds_tr["X"][mt], k_t[mt], n_t[mt], gt, ngt,
                ds_te["X"][sm_te], k_e[sm_te], n_e[sm_te], ge, nge,
            )

    stats_list = ("order2_all21_post_o1", "order3_epa_only_post_uncapped_o2", "order3_tri2_post_uncapped_o2")
    s1_real_vs_null: Dict[str, Dict] = {}
    for sname in drop_sets:
        s1_real_vs_null[sname] = {}
        for st in stats_list:
            null_rs = {c: s1_null_results[c]["subsets"][sname][st]["pearson_r"] for c, *_ in null_s1_specs}
            null_rhos = {c: s1_null_results[c]["subsets"][sname][st]["spearman_rho"] for c, *_ in null_s1_specs}
            max_c = max(null_rs, key=lambda c: null_rs[c])
            max_r = null_rs[max_c]
            max_rho_c = max(null_rhos, key=lambda c: null_rhos[c])
            max_rho = null_rhos[max_rho_c]
            s1_real_vs_null[sname][st] = {
                "null_r_by_contrast": null_rs,
                "null_spearman_rho_by_contrast": null_rhos,
                "max_null_r": max_r,
                "max_null_contrast": max_c,
                "max_null_spearman_rho": max_rho,
                "max_null_spearman_contrast": max_rho_c,
                "splits": {
                    sp: {
                        "real_r": s1_results[sname][sp][st]["pearson_r"],
                        "real_spearman_rho": s1_results[sname][sp][st]["spearman_rho"],
                        "exceeds_all_null_r": bool(s1_results[sname][sp][st]["pearson_r"] > max_r),
                        "exceeds_all_null_rho": bool(s1_results[sname][sp][st]["spearman_rho"] > max_rho),
                    }
                    for sp in ("pooled", "B1_to_B2", "B2_to_B1")
                },
            }

    # 4. S2 Negative Controls (with Dense21_vs_O1 included in runner contrasts)
    print(f"=== Running {args.mode} S2 Negative Controls ===", flush=True)
    s2_contrasts = [
        ("v06_vs_O1", "v06_Primary", "O1"),
        ("Dense21_vs_O1", "Dense21", "O1"),
        ("v06_vs_Dense21", "v06_Primary", "Dense21"),
        ("Harm128Tri2_vs_O1", "v06_Ablation_Harm128_Tri2", "O1"),
        ("Harm128Tri2_vs_Dense21", "v06_Ablation_Harm128_Tri2", "Dense21"),
    ]
    s2_results = {}
    for cname, k_t, n_t, k_e, n_e, mn in [
        ("WT1_vs_WT2", ds_tr["wt1"], ds_tr["wt1"] + ds_tr["wt2"], ds_te["wt1"], ds_te["wt1"] + ds_te["wt2"], FROZEN_MIN_NULL_READS),
        ("d1_vs_d2", ds_tr["d1"], ds_tr["d1"] + ds_tr["d2"], ds_te["d1"], ds_te["d1"] + ds_te["d2"], FROZEN_MIN_NULL_READS),
        ("Swapped_d1WT2_vs_WT1d2", ds_tr["d1"] + ds_tr["wt2"], ds_tr["n_tot"], ds_te["d1"] + ds_te["wt2"], ds_te["n_tot"], FROZEN_MIN_TOT_READS),
    ]:
        mt, me = n_t >= mn, n_e >= mn
        gt_n, ngt_n = remap_ids(ds_tr["gene_id"][mt])
        ge_n, nge_n = remap_ids(ds_te["gene_id"][me])
        u_en = np.unique(ds_te["gene_id"][me])
        en_names = [ds_te["orf_names"][g] for g in u_en]
        en_fams = [orf_map[nm]["family_id"] if nm in orf_map else nm for nm in en_names]
        r_nc = fit_and_score_all_models(
            ds_tr["X"][mt], k_t[mt], n_t[mt], gt_n, ngt_n,
            ds_te["X"][me], k_e[me], n_e[me], ge_n, nge_n,
            seed_offset=74000, full_ladder=False,
        )
        s2_results[cname] = {
            "rho_hat": r_nc["rho_hat"],
            "lbfgs_status": r_nc["lbfgs_status"],
            "subsets": {
                sname: bootstrap_family_contrasts(
                    r_nc["gene_qll"],
                    np.array([nm not in dset for nm in en_names], dtype=bool),
                    en_fams,
                    s2_contrasts,
                )
                for sname, dset in drop_sets.items()
            },
        }

    out_core = {
        "engine_sha256": engine_sha256(),
        "mode": args.mode,
        "elapsed_sec": round(time.time() - t0, 1),
        "input_sha256s": {
            "engine_sha256": engine_sha256(),
            "runner_sha256": sha256_file_if_exists(Path(__file__).resolve()),
            "prereg_sha256": sha256_file_if_exists(PREREG_PATH),
            "paralog_clusters_sha256": sha256_file_if_exists(PARALOG_PATH),
            "vault_purge_sha256": sha256_file_if_exists(VAULT_PURGE_PATH),
        },
        "env": {
            "python_exe": sys.executable,
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "sklearn": sklearn.__version__,
            "mlp_gpu_worker": SPLICEAI_PY,
        },
        "orf_counts": orf_counts,
        "subset_counts": {
            "n_train_orfs": len(train_orfs),
            "n_eval_orfs_total": len(eval_orfs),
            "n_primary_multi_mapping_purged": int((~purged_mm).sum()),
            "n_aa7mer_sensitivity_ge_020_retained": int((~drop_aa7_020).sum()),
            "n_dropped_aa7_ge_020_including_mm": int(drop_aa7_020.sum()),
            "n_dropped_aa7_ge_010_including_mm": int(drop_aa7_010.sum()),
        },
        "frozen_hyperparams": {
            "o1_ridge": FROZEN_O1_RIDGE,
            "dense21_ridge": FROZEN_DENSE21_RIDGE,
            "epa15_ridge": FROZEN_EPA15_RIDGE,
            "tri2_min1_ridge": FROZEN_TRI2_MIN1_RIDGE,
            "harm128_ridge": FROZEN_HARM128_RIDGE,
            "harm128_tri2_ridge": FROZEN_HARM128_TRI2_RIDGE,
            "gbdt": FROZEN_GBDT_CFG,
            "mlp": {**FROZEN_MLP_CFG, "hidden": list(FROZEN_MLP_CFG["hidden"])},
            "pinned_seeds": list(PINNED_SEEDS),
            "bootstrap": {"n_boot": N_BOOT, "seed": BOOT_SEED, "unit": "paralog_family_id", "test_only": True},
        },
        "P1_pooled": {"rho_hat": res_p1["rho_hat"], "lbfgs_status": res_p1["lbfgs_status"], "subsets": p1_by_subset},
        "P2_cross_batch": p2_results,
        "S1_disjoint_gene_cell_concordance": s1_results,
        "S1_null_concordance_pooled_design": s1_null_results,
        "S1_real_vs_max_null_summary": s1_real_vs_null,
        "S2_negative_controls": s2_results,
    }
    out_core["scorecard"] = score_vault_claims(out_core)
    out_path.write_text(json.dumps(out_core, indent=2), encoding="utf-8")
    print(f"Saved {out_path} in {out_core['elapsed_sec']}s; verdict={out_core['scorecard']['verdict']}")


if __name__ == "__main__":
    main()

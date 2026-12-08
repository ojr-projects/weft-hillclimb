#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) AUDIT 2 Companion Script — `T05-S22` `VAL_DEV`-Scale Null Concordance.

Runs the locked runner's `eval_disjoint_gene_cell_concordance` UNCHANGED on all 4 null / library-level
contrasts (`WT1_vs_WT2`, `d1_vs_d2`, `Swapped_d1WT2_vs_WT1d2`, `Batch_B1_vs_B2`) at `DEV -> VAL_DEV`
scale (pooled design, read thresholds `10, 10, 20, 20`) across all 3 Option-A evaluation subsets, and
compares every `S1` real correlation in `v06_val_dev_confirmatory.json` against the maximum null `r`.

STRICT VAULT GOVERNANCE:
  - Uses locked `load_split_single_exon_orfs(..., ("DEV", "VAL_DEV"))`; `VAULT_FINAL` is NEVER parsed
    (`vault_final_skipped == 1465` asserted).

Writes:
  `workspaces/05_weft_ribo/results/v06_val_dev_s22_null_concordance.json`
"""

from __future__ import annotations

import json
import os
import sys
import tarfile
import time
from pathlib import Path
from typing import Dict, Set

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gateB_yeast_dev import RESULTS_DIR, TAR_PATH, extract_codon_window_dataset, load_saccer3_genome, load_wig_integer_counts  # noqa: E402
from ribo_v02_harmonic_skat_gate import engine_sha256  # noqa: E402
from ribo_v06_val_dev_runner import (  # noqa: E402
    AA7_SENS_THRESH,
    FROZEN_ASITE_DELTA_NT,
    FROZEN_MIN_TOT_READS,
    PARALOG_PATH,
    compute_aa7mer_max_containment,
    eval_disjoint_gene_cell_concordance,
    load_split_single_exon_orfs,
    remap_ids,
)


def main() -> None:
    t0 = time.time()
    p_data = json.loads(PARALOG_PATH.read_text(encoding="utf-8"))
    orf_map = p_data["orfs"]
    genome, acc_to_chr = load_saccer3_genome()
    chrom_lens = {k: len(v) for k, v in genome.items()}

    by_split, orf_counts = load_split_single_exon_orfs(genome, acc_to_chr, ("DEV", "VAL_DEV"))
    assert orf_counts["vault_final_skipped"] == 1465, f"Expected 1465 VAULT_FINAL skipped, got {orf_counts['vault_final_skipped']}"
    train_orfs = by_split["DEV"]
    eval_orfs = by_split["VAL_DEV"]
    assert len(eval_orfs) == 1415, f"Expected 1415 VAL_DEV ORFs, got {len(eval_orfs)}"
    assert len({o["orf_id"] for o in train_orfs} & {o["orf_id"] for o in eval_orfs}) == 0

    eval_names = [o["orf_id"] for o in eval_orfs]
    purged_mm = np.array(
        [bool(orf_map[nm].get("val_dev_paralog_purged", False)) if nm in orf_map else False for nm in eval_names],
        dtype=bool,
    )
    assert int((~purged_mm).sum()) == 1330, f"Expected 1330 primary VAL_DEV ORFs, got {int((~purged_mm).sum())}"

    aa7_cont = compute_aa7mer_max_containment(eval_orfs, train_orfs)
    drop_aa7_020 = np.array([purged_mm[i] or (aa7_cont[nm] >= AA7_SENS_THRESH) for i, nm in enumerate(eval_names)], dtype=bool)

    drop_sets: Dict[str, Set[str]] = {
        "primary_multi_mapping_purged": {eval_names[i] for i in np.flatnonzero(purged_mm)},
        "sensitivity_aa7mer_homology_purged": {eval_names[i] for i in np.flatnonzero(drop_aa7_020)},
        "sensitivity_full_unpurged": set(),
    }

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

    contrast_specs = [
        ("WT1_vs_WT2", ds_tr["wt1"], ds_tr["wt1"] + ds_tr["wt2"], ds_te["wt1"], ds_te["wt1"] + ds_te["wt2"], 10),
        ("d1_vs_d2", ds_tr["d1"], ds_tr["d1"] + ds_tr["d2"], ds_te["d1"], ds_te["d1"] + ds_te["d2"], 10),
        ("Swapped_d1WT2_vs_WT1d2", ds_tr["d1"] + ds_tr["wt2"], ds_tr["n_tot"], ds_te["d1"] + ds_te["wt2"], ds_te["n_tot"], 20),
        ("Batch_B1_vs_B2", ds_tr["d1"] + ds_tr["wt1"], ds_tr["n_tot"], ds_te["d1"] + ds_te["wt1"], ds_te["n_tot"], 20),
    ]

    null_results: Dict[str, Dict[str, Dict]] = {}
    for cname, k_t, n_t, k_e, n_e, min_reads in contrast_specs:
        mt = n_t >= min_reads
        me = n_e >= min_reads
        gt, ngt = remap_ids(ds_tr["gene_id"][mt])
        null_results[cname] = {"min_reads": min_reads, "subsets": {}}
        for sname, dset in drop_sets.items():
            gm_te = np.array([nm not in dset for nm in ds_te["orf_names"]], dtype=bool)
            sm_te = me & gm_te[ds_te["gene_id"]]
            ge, nge = remap_ids(ds_te["gene_id"][sm_te])
            print(f"[S22] Running {cname} / {sname} (n_tr={int(mt.sum())}, n_te={int(sm_te.sum())}, min_reads={min_reads})", flush=True)
            null_results[cname]["subsets"][sname] = eval_disjoint_gene_cell_concordance(
                ds_tr["X"][mt], k_t[mt], n_t[mt], gt, ngt,
                ds_te["X"][sm_te], k_e[sm_te], n_e[sm_te], ge, nge,
            )

    val_dev_path = RESULTS_DIR / "v06_val_dev_confirmatory.json"
    real_s1 = json.loads(val_dev_path.read_text(encoding="utf-8"))["S1_disjoint_gene_cell_concordance"]
    stats_list = [
        "order2_all21_post_o1",
        "order3_epa_only_post_uncapped_o2",
        "order3_tri2_post_uncapped_o2",
    ]
    real_vs_null: Dict[str, Dict] = {}
    for sname in drop_sets:
        real_vs_null[sname] = {}
        for stat in stats_list:
            null_rs = {cname: null_results[cname]["subsets"][sname][stat]["pearson_r"] for cname, *_ in contrast_specs}
            max_cname = max(null_rs, key=lambda c: null_rs[c])
            max_r = null_rs[max_cname]
            real_vs_null[sname][stat] = {
                "null_r_by_contrast": null_rs,
                "max_null_r": max_r,
                "max_null_contrast": max_cname,
                "splits": {},
            }
            for sp in ("pooled", "B1_to_B2", "B2_to_B1"):
                rr = real_s1[sname][sp][stat]["pearson_r"]
                real_vs_null[sname][stat]["splits"][sp] = {
                    "real_r": rr,
                    "exceeds_all_nulls": bool(rr > max_r),
                    "margin_over_max_null": round(float(rr - max_r), 4),
                }

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "orf_counts": orf_counts,
        "subset_counts": {
            "n_train_orfs": len(train_orfs),
            "n_eval_orfs_total": len(eval_orfs),
            "n_primary_multi_mapping_purged": int((~purged_mm).sum()),
            "n_aa7mer_sensitivity_ge_020_retained": int((~drop_aa7_020).sum()),
            "n_dropped_aa7_ge_020_including_mm": int(drop_aa7_020.sum()),
        },
        "null_concordance_pooled_design": null_results,
        "real_vs_max_null_summary": real_vs_null,
    }
    out_path = RESULTS_DIR / "v06_val_dev_s22_null_concordance.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved {out_path} in {out['elapsed_sec']}s")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Step 3 (v0.3): Arm A-1 (Sarkizova 2020 Mono-Allelic) Proteome-Background &
MS-Flyability Anti-Mirage Gate (DEV Split Only).

Tests whether Arm A-1 within-allele epistasis survives:
  1. Comparison against random internal 9-mers from the DEV human proteome (`qpisa_pxd042089.tsv`)
     as a single-arm null check; and
  2. Two-arm discriminative `dd` (`Allele EL` vs `Proteome 9-mer Background`) under `M_mixK_varPi`
     with full `control_ms_comp=True` (Cys masking + Q_net/GRAVY hinges + 1D main effects).

Strictly enforces first-line `split == "DEV"` vault guard and fail-closed SHA256.
VAL_DEV and VAULT_FINAL remain completely sealed.
"""
from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import csv
import hashlib
import json
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pepbind_core as pc
import build_v02_splits as bsp

ROOT = Path(__file__).resolve().parents[4]
PROC_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/processed"
SPLIT_HASH_FILE = ROOT / "workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json"
OUT_JSON = ROOT / "workspaces/tier2_lab/16_weft_pepbind/results/v03_arma_antimirage.json"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _verify_file(fname: str, expected_hashes: Dict[str, str]) -> Path:
    fpath = PROC_DIR / fname
    exp = expected_hashes.get(fname)
    if exp is None or _sha256(fpath) != exp:
        raise RuntimeError(f"SHA256 verification failed for {fname}")
    return fpath


def load_dev_9mers(fname: str, expected_hashes: Dict[str, str]) -> List[Tuple[str, List[str]]]:
    fpath = _verify_file(fname, expected_hashes)
    rows: List[Tuple[str, List[str]]] = []
    n_sealed_skipped = 0
    with open(fpath, "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["split"] != "DEV":  # MANDATORY FIRST-LINE VAULT GUARD
                n_sealed_skipped += 1
                continue
            seq = row["sequence"].strip()
            prots = [p for p in row["proteins"].split("|") if p]
            rows.append((seq, prots))
    if n_sealed_skipped == 0 or not rows:
        raise RuntimeError(f"Vault guard failed on {fname}")
    return rows


def load_proteome_bg_9mers(expected_hashes: Dict[str, str], max_bg: int = 1600) -> List[Tuple[str, List[str]]]:
    """Deterministically extract 1 internal 9-mer (seq[1:10]) per DEV protein cluster in qPISA."""
    fpath = _verify_file("qpisa_pxd042089.tsv", expected_hashes)
    cl_cands: Dict[int, List[Tuple[str, str]]] = defaultdict(list)
    n_sealed_skipped = 0
    with open(fpath, "r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row["split"] != "DEV":  # MANDATORY FIRST-LINE VAULT GUARD
                n_sealed_skipped += 1
                continue
            seq = row["Sequence"].strip()
            if len(seq) >= 11:
                cl_cands[int(row["cluster_id"])].append((seq, row["proteins"].strip()))
    if n_sealed_skipped == 0 or not cl_cands:
        raise RuntimeError("Vault guard failed on qpisa_pxd042089.tsv")

    seen_9mers = set()
    recs: List[Tuple[str, List[str], str]] = []
    for cl_id in sorted(cl_cands.keys()):
        cands = sorted(cl_cands[cl_id], key=lambda x: x[0])
        seq, pstr = cands[0]
        k9 = seq[1:10]
        if k9 in seen_9mers:
            continue
        seen_9mers.add(k9)
        h = hashlib.sha256(f"BG9:{k9}".encode()).hexdigest()
        prots = [p for p in pstr.split("|") if p] + [f"BGCL_{cl_id}"]
        recs.append((h, k9, prots))
    recs.sort(key=lambda x: x[0])
    return [(k9, prots) for _, k9, prots in recs[:max_bg]]


def _summarize_scan(res: Dict, alpha: float = 0.05) -> Dict:
    pairs = res["pairs"]
    top = []
    for idx in np.argsort(res["p_unif"]):
        i, j = pairs[idx]
        p_u = float(res["p_unif"][idx])
        if p_u <= alpha or len(top) < 4:
            top.append({
                "label": f"P{i+1}:P{j+1}",
                "p_unif": round(p_u, 5),
                "p_harm": round(float(res["p_harm"][idx]), 5),
                "p_skat": round(float(res["p_skat"][idx]), 5),
                "p_cell361": round(float(res["p_cell361"][idx]), 5),
            })
        if len(top) >= 12 and p_u > alpha:
            break
    return {
        "min_p_harm": round(float(res["min_p_harm"]), 5),
        "min_p_skat": round(float(res["min_p_skat"]), 5),
        "min_p_unif": round(float(res["min_p_unif"]), 5),
        "min_p_cell361": round(float(res["min_p_cell361"]), 5),
        "n_sig_harm": int(np.sum(res["p_harm"] <= alpha)),
        "n_sig_skat": int(np.sum(res["p_skat"] <= alpha)),
        "n_sig_unif": int(np.sum(res["p_unif"] <= alpha)),
        "n_sig_cell361": int(np.sum(res["p_cell361"] <= alpha)),
        "top_unif": top,
    }


def main() -> None:
    t0 = time.time()
    with open(SPLIT_HASH_FILE, "r") as f:
        manifest = json.load(f)
    expected = manifest["processed_sha256"]

    bg_recs = load_proteome_bg_9mers(expected, max_bg=1600)
    bg_seqs = [s for s, _ in bg_recs]
    bg_prots = [p for _, p in bg_recs]

    out: Dict = {
        "metadata": pc.get_run_metadata("run_v03_arma_antimirage.py", {"n_boot": 500, "split": "DEV_ONLY"}),
        "n_bg_proteome_9mers": len(bg_recs),
        "test1_proteome_single_arm_null": {},
        "test2_allele_vs_proteome_dd": {},
    }

    # --- Test 1: Random Human-Proteome 9-mer Single-Arm Check (N=1100) ---
    print("=== TEST 1: Proteome 9-mer Single-Arm Null Check ===", flush=True)
    sub_seqs = bg_seqs[:1100]
    sub_prots = bg_prots[:1100]
    cl_bg, info_bg = bsp.cluster_9mers(sub_seqs, sub_prots)
    X_bg = np.array([[pc.AA_TO_IDX[c] for c in s] for s in sub_seqs], dtype=np.int32)
    t1_res = {"clustering": info_bg, "K": {}}
    for K in (1, 2, 3):
        sc = pc.scan_single_arm_mixk(X_bg, K=K, cluster_ids=cl_bg, cluster_boot=True, n_boot=500, seed=10 + K)
        cv = pc.eval_single_arm_pairwise_cv(X_bg, cluster_ids=cl_bg, K=K, n_folds=5, seed=20 + K)
        t1_res["K"][str(K)] = {"scan": _summarize_scan(sc), "cv": cv}
        print(
            f"  [Proteome BG K={K}] N={len(X_bg)} C={info_bg['n_clusters']} | "
            f"n_sig_u={t1_res['K'][str(K)]['scan']['n_sig_unif']} min_p_u={sc['min_p_unif']:.4f} | "
            f"dPLL_u={cv['dPLL_unif_vs_null']['est']:.4f} {cv['dPLL_unif_vs_null']['ci95']}",
            flush=True,
        )
    out["test1_proteome_single_arm_null"] = t1_res

    # --- Test 2: Allele EL vs Proteome 9-mer Background Two-Arm dd ---
    print("=== TEST 2: Sarkizova Allele EL vs Proteome 9-mer dd (MS-Ctrl & Raw) ===", flush=True)
    alleles = ["C1502", "A0207", "B4901", "B1501", "C1601", "A0201"]
    for al in alleles:
        al_recs = load_dev_9mers(f"sarkizova_{al}.tsv", expected)
        # Cluster union of allele + proteome peptides so shared/homologs sit in identical clusters
        comb_seqs = [s for s, _ in al_recs] + bg_seqs
        comb_prots = [p for _, p in al_recs] + bg_prots
        arm = np.array([1] * len(al_recs) + [0] * len(bg_seqs), dtype=np.int32)
        cl_u, info_u = bsp.cluster_9mers(comb_seqs, comb_prots)
        X_u = np.array([[pc.AA_TO_IDX[c] for c in s] for s in comb_seqs], dtype=np.int32)

        al_res: Dict = {"n_allele": len(al_recs), "n_bg": len(bg_seqs), "clustering": info_u, "modes": {}}
        for ms_ctrl in (False, True):
            mkey = "ms_ctrl" if ms_ctrl else "raw_arm1d"
            al_res["modes"][mkey] = {}
            for K in (1, 2, 3):
                sc = pc.scan_two_arm_dd_mixk(
                    X_u, arm, K=K, cluster_ids=cl_u, cluster_boot=True,
                    include_arm_1d=True, control_ms_comp=ms_ctrl, n_boot=500, seed=300 + K,
                )
                cv = pc.eval_two_arm_dd_cv(
                    X_u, arm, cluster_ids=cl_u, K=K, include_arm_1d=True,
                    control_ms_comp=ms_ctrl, n_folds=5, seed=400 + K,
                )
                al_res["modes"][mkey][str(K)] = {"scan": _summarize_scan(sc), "cv": cv}
            k3 = al_res["modes"][mkey]["3"]
            print(
                f"  [{al} vs BG {mkey}] K=3 n_sig_u={k3['scan']['n_sig_unif']} "
                f"(h={k3['scan']['n_sig_harm']}, s={k3['scan']['n_sig_skat']}, c={k3['scan']['n_sig_cell361']}) "
                f"min_p_u={k3['scan']['min_p_unif']:.4f} | "
                f"dLL_u={k3['cv']['dLL_unif_vs_null']['est']:.5f} {k3['cv']['dLL_unif_vs_null']['ci95']} "
                f"vs cell={k3['cv']['dLL_cell361_vs_null']['est']:.5f}",
                flush=True,
            )
        out["test2_allele_vs_proteome_dd"][al] = al_res

    out["elapsed_s"] = round(time.time() - t0, 2)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE run_v03_arma_antimirage.py in {out['elapsed_s']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()

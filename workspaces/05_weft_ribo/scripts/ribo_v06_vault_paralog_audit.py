#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) AUDIT 3 Prep — Sequence/Annotation-Only `VAULT_FINAL` Paralog & AA 7-mer Purge (`T05-S26` #1).

STRICT ISOLATION:
  - Opens ONLY `sacCer3.fna.gz`, `sacCer3.gff.gz`, and `splits/yeast_paralog_clusters.json` via
    sequence-only `ribo_v05_yeast_paralogs` helpers.
  - Contains ZERO footprint archive/coverage references and performs ZERO footprint I/O.
  - Defines primary paralog purge (`family_id` overlap against `DEV + VAL_DEV`) AND strict AA 7-mer
    min-containment (`>= 0.20` against `DEV + VAL_DEV`) before any `VAULT_FINAL` footprint is read.

Writes:
  `workspaces/05_weft_ribo/splits/vault_final_paralog_purge.json`
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import sys
import time
from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[2]
SPLITS = SCRIPT_DIR.parent / "splits"
PARALOG_PATH = SPLITS / "yeast_paralog_clusters.json"
OUT_PATH = SPLITS / "vault_final_paralog_purge.json"

sys.path.insert(0, str(SCRIPT_DIR))
from ribo_v01_gate import CODON_TO_AA, CODON_TO_IDX  # noqa: E402
from ribo_v05_yeast_paralogs import GFF_GZ, RC_MAP, load_saccer3_genome_seqonly, ribo_gene_split  # noqa: E402


def compute_aa7mer_max_containment(eval_orfs: List[Dict], train_orfs: List[Dict]) -> Dict[str, float]:
    """Compute exact max contiguous AA 7-mer min-containment of each eval ORF against all train ORFs."""
    train_sets: List[Set[bytes]] = []
    inv_idx: Dict[bytes, List[int]] = {}
    for t_i, orf in enumerate(train_orfs):
        aa = CODON_TO_AA[orf["codons"]].astype(np.uint8)
        if len(aa) < 7:
            train_sets.append(set())
            continue
        kmers = set(np.lib.stride_tricks.sliding_window_view(aa, 7).tobytes()[k * 7: (k + 1) * 7] for k in range(len(aa) - 6))
        train_sets.append(kmers)
        for km in kmers:
            inv_idx.setdefault(km, []).append(t_i)

    max_cont: Dict[str, float] = {}
    for orf in eval_orfs:
        aa = CODON_TO_AA[orf["codons"]].astype(np.uint8)
        if len(aa) < 7:
            max_cont[orf["orf_id"]] = 0.0
            continue
        kmers = set(np.lib.stride_tricks.sliding_window_view(aa, 7).tobytes()[k * 7: (k + 1) * 7] for k in range(len(aa) - 6))
        ov_cnt: Dict[int, int] = {}
        for km in kmers:
            for t_i in inv_idx.get(km, ()):
                ov_cnt[t_i] = ov_cnt.get(t_i, 0) + 1
        best = 0.0
        n_v = len(kmers)
        for t_i, c in ov_cnt.items():
            denom = min(n_v, len(train_sets[t_i]))
            if denom > 0:
                val = c / float(denom)
                if val > best:
                    best = val
        max_cont[orf["orf_id"]] = best
    return max_cont


def main() -> None:
    t0 = time.time()
    p_data = json.loads(PARALOG_PATH.read_text(encoding="utf-8"))
    orf_map = p_data["orfs"]
    genome, acc_to_chr = load_saccer3_genome_seqonly()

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

    total_nuclear_orfs = 0
    nuclear_in_split = {"DEV": 0, "VAL_DEV": 0, "VAULT_FINAL": 0}
    valid_by_split: Dict[str, List[Dict]] = {"DEV": [], "VAL_DEV": [], "VAULT_FINAL": []}

    for orf_id in sorted(cds_by_orf.keys()):
        total_nuclear_orfs += 1
        sp = ribo_gene_split(orf_id)
        nuclear_in_split[sp] += 1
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
        valid_by_split[sp].append({"orf_id": orf_id, "codons": cod_idx})

    assert total_nuclear_orfs == 6008
    assert nuclear_in_split["VAULT_FINAL"] == 1465
    assert len(valid_by_split["DEV"]) == 2806
    assert len(valid_by_split["VAL_DEV"]) == 1415
    assert len(valid_by_split["VAULT_FINAL"]) == 1356

    train_orfs = valid_by_split["DEV"] + valid_by_split["VAL_DEV"]
    vault_orfs = valid_by_split["VAULT_FINAL"]

    train_families = {orf_map[o["orf_id"]]["family_id"] for o in train_orfs}
    aa7_cont = compute_aa7mer_max_containment(vault_orfs, train_orfs)

    vf_entries = {}
    n_mm_purged = 0
    n_aa7_ge_020_dropped = 0
    n_aa7_ge_010_dropped = 0
    for o in vault_orfs:
        nm = o["orf_id"]
        fam = orf_map[nm]["family_id"]
        mm_purged = fam in train_families
        cont = round(float(aa7_cont[nm]), 6)
        drop_020 = bool(mm_purged or (aa7_cont[nm] >= 0.20))
        drop_010 = bool(mm_purged or (aa7_cont[nm] >= 0.10))
        if mm_purged:
            n_mm_purged += 1
        if drop_020:
            n_aa7_ge_020_dropped += 1
        if drop_010:
            n_aa7_ge_010_dropped += 1
        vf_entries[nm] = {
            "family_id": fam,
            "vault_final_paralog_purged": mm_purged,
            "aa7mer_max_containment_vs_dev_val": cont,
            "aa7mer_ge_020_purged": drop_020,
            "aa7mer_ge_010_purged": drop_010,
        }

    assert n_mm_purged == 92
    n_prim = len(vault_orfs) - n_mm_purged
    assert n_prim == 1264

    out = {
        "training_split": "DEV+VAL_DEV",
        "elapsed_sec": round(time.time() - t0, 2),
        "paralog_clusters_sha256": hashlib.sha256(PARALOG_PATH.read_bytes()).hexdigest(),
        "summary": {
            "total_nuclear_orfs": total_nuclear_orfs,
            "vault_final_nuclear_in_hash_range": nuclear_in_split["VAULT_FINAL"],
            "DEV_valid_single_exon": len(valid_by_split["DEV"]),
            "VAL_DEV_valid_single_exon": len(valid_by_split["VAL_DEV"]),
            "DEV_VAL_train_orfs": len(train_orfs),
            "VAULT_FINAL_valid_single_exon": len(vault_orfs),
            "n_vault_final_paralog_purged": n_mm_purged,
            "n_primary_multi_mapping_purged_retained": n_prim,
            "n_aa7mer_sensitivity_ge_020_retained": len(vault_orfs) - n_aa7_ge_020_dropped,
            "n_dropped_aa7_ge_020_including_mm": n_aa7_ge_020_dropped,
            "n_dropped_aa7_ge_010_including_mm": n_aa7_ge_010_dropped,
        },
        "vault_final_orfs": vf_entries,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("Saved", OUT_PATH)
    print(json.dumps(out["summary"], indent=2))


if __name__ == "__main__":
    main()

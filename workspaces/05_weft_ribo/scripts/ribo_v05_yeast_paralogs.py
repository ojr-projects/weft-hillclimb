#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) — Sequence & Annotation-Only Yeast Paralog Clustering (T05-S8).

Authorized by O.J.R. (2026-12-06):
  Operates STRICTLY on sacCer3 genomic sequence (sacCer3.fna.gz) and RefSeq GFF
  annotation (sacCer3.gff.gz). NEVER opens, imports, or indexes any Ribo-seq
  footprint tarball or wig count file!

Clusters ALL valid nuclear single-exon yeast ORFs across DEV, VAL_DEV, and VAULT_FINAL
whenever any of three sequence/annotation rules holds:
  - Rule A (Annotation A/B ohnologs): gene symbols matching ^([A-Z0-9]{3,})([AB])$
    with identical stem (e.g. RPL1A / RPL1B, RPS4A / RPS4B).
  - Rule B (Exact 28-nt footprint multi-mapping): >= 5 shared identical 28-bp
    sense-strand nucleotide k-mers (excluding ubiquitous repeats > 50 ORFs).
  - Rule C (Coding homology): codon-aligned 15-bp (5-codon) k-mer min-containment
    |K_u & K_v| / min(|K_u|, |K_v|) >= 0.15 (excluding repeats > 50 ORFs).

Outputs:
  - workspaces/05_weft_ribo/splits/yeast_paralog_clusters.json
  - workspaces/05_weft_ribo/results/v05_yeast_paralog_audit.json
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Set, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import CODON_TO_IDX  # noqa: E402

REPO_ROOT = SCRIPT_DIR.parents[2]
SCRATCH_DIR = REPO_ROOT / "scratch" / "05_weft_ribo"
SPLITS_DIR = SCRIPT_DIR.parent / "splits"
RESULTS_DIR = SCRIPT_DIR.parent / "results"
SPLITS_DIR.mkdir(parents=True, exist_ok=True)
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

FASTA_GZ = SCRATCH_DIR / "sacCer3.fna.gz"
GFF_GZ = SCRATCH_DIR / "sacCer3.gff.gz"
RC_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASE_BITS = {"A": 0, "C": 1, "G": 2, "T": 3}


def ribo_gene_split(gene_id: str) -> str:
    """Locked deterministic split rule (workspaces/05_weft_ribo/splits/SPLIT_PROTOCOL.md)."""
    h = int(hashlib.sha256(f"weft_ribo_v01:{gene_id}".encode("utf-8")).hexdigest()[:8], 16) % 100
    if h < 50:
        return "DEV"
    if h < 75:
        return "VAL_DEV"
    return "VAULT_FINAL"


def load_saccer3_genome_seqonly() -> Tuple[Dict[str, str], Dict[str, str]]:
    acc_to_chr: Dict[str, str] = {}
    seqs: Dict[str, List[str]] = {}
    cur_chr = None
    with gzip.open(FASTA_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                hdr = line[1:].strip()
                acc = hdr.split()[0]
                m = re.search(r"chromosome\s+([IVX]+)\b", hdr)
                if m:
                    cname = f"chr{m.group(1)}"
                elif "mitochondrion" in hdr.lower():
                    cname = "chrM"
                else:
                    cname = acc
                acc_to_chr[acc] = cname
                cur_chr = cname
                seqs[cur_chr] = []
            elif cur_chr is not None:
                seqs[cur_chr].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}, acc_to_chr


def load_all_valid_single_exon_orfs(
    genome: Dict[str, str], acc_to_chr: Dict[str, str]
) -> Tuple[List[Dict], Dict[str, int]]:
    """Parse ALL nuclear single-exon CDS ORFs across DEV / VAL_DEV / VAULT_FINAL (sequence + annotation ONLY)."""
    cds_by_orf: Dict[str, List[Tuple[str, int, int, str, str]]] = {}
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
            m_lt = re.search(r"locus_tag=([^;]+)", attrs)
            if not m_lt:
                m_lt = re.search(r"Name=([^;]+)", attrs)
            if not m_lt:
                continue
            orf_id = m_lt.group(1).strip()
            m_gene = re.search(r"gene=([^;]+)", attrs)
            gene_name = m_gene.group(1).strip() if m_gene else orf_id
            cds_by_orf.setdefault(orf_id, []).append((cname, int(s_str), int(e_str), strand, gene_name))

    counts = {
        "total_nuclear_orfs": 0,
        "valid_single_exon_total": 0,
        "DEV_valid": 0,
        "VAL_DEV_valid": 0,
        "VAULT_FINAL_valid": 0,
    }
    orfs: List[Dict] = []

    for orf_id in sorted(cds_by_orf.keys()):
        counts["total_nuclear_orfs"] += 1
        segs = cds_by_orf[orf_id]
        if len(segs) != 1:
            continue
        cname, s1, e1, strand, gene_name = segs[0]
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
        ok = True
        for k in range(0, len(cds) - 3, 3):
            if CODON_TO_IDX.get(cds[k: k + 3], -1) < 0:
                ok = False
                break
        if not ok:
            continue
        split = ribo_gene_split(orf_id)
        counts["valid_single_exon_total"] += 1
        counts[f"{split}_valid"] += 1
        orfs.append({
            "orf_id": orf_id,
            "gene_name": gene_name,
            "split": split,
            "chrom": cname,
            "cds": cds,
        })
    return orfs, counts


def encode_28mers_rolling(cds: str) -> List[int]:
    """Encode all sense-strand 28-bp substrings into exact 56-bit integers."""
    mask56 = (1 << 56) - 1
    out: List[int] = []
    val = 0
    for idx, ch in enumerate(cds):
        val = ((val << 2) | BASE_BITS[ch]) & mask56
        if idx >= 27:
            out.append(val)
    return out


def encode_codon15mers(cds: str) -> Set[int]:
    """Encode unique codon-aligned 15-bp (5-codon) substrings into exact 30-bit integers."""
    mask30 = (1 << 30) - 1
    out: Set[int] = set()
    val = 0
    n_cod = (len(cds) - 3) // 3
    for c_idx in range(n_cod):
        s = c_idx * 3
        c6 = (BASE_BITS[cds[s]] << 4) | (BASE_BITS[cds[s + 1]] << 2) | BASE_BITS[cds[s + 2]]
        val = ((val << 6) | c6) & mask30
        if c_idx >= 4:
            out.add(val)
    return out


def main() -> None:
    t0 = time.time()
    print("=== 1. Parsing ALL Valid Single-Exon sacCer3 ORFs (Sequence & Annotation ONLY) ===", flush=True)
    genome, acc_to_chr = load_saccer3_genome_seqonly()
    orfs, counts = load_all_valid_single_exon_orfs(genome, acc_to_chr)
    N = len(orfs)
    print(f"  Counts: {counts}", flush=True)

    # Rule A: Annotation A/B ohnologs
    stem_groups: Dict[str, List[int]] = defaultdict(list)
    ab_re = re.compile(r"^([A-Z0-9]{3,})([AB])$")
    for idx, o in enumerate(orfs):
        m = ab_re.match(o["gene_name"])
        if m:
            stem_groups[m.group(1)].append(idx)

    edges_a: Set[Tuple[int, int]] = set()
    for stem, idxs in stem_groups.items():
        if len(idxs) > 1:
            for a in range(len(idxs)):
                for b in range(a + 1, len(idxs)):
                    edges_a.add((idxs[a], idxs[b]))

    # Rule B: >= 5 shared identical 28-bp k-mers (4 sharded passes keeps RAM < 200 MB!)
    pair_shared_28: Counter[Tuple[int, int]] = Counter()
    for shard in range(4):
        k28_inv: Dict[int, List[int]] = defaultdict(list)
        for idx, o in enumerate(orfs):
            # unique 28-mers in this ORF and shard
            seen_u: Set[int] = set()
            for km in encode_28mers_rolling(o["cds"]):
                if (km & 3) == shard and km not in seen_u:
                    seen_u.add(km)
                    k28_inv[km].append(idx)
        for km, holders in k28_inv.items():
            if 2 <= len(holders) <= 50:
                m = len(holders)
                for a in range(m):
                    u = holders[a]
                    for b in range(a + 1, m):
                        v = holders[b]
                        pair_shared_28[(u, v)] += 1
        del k28_inv

    edges_b: Set[Tuple[int, int]] = {pair for pair, cnt in pair_shared_28.items() if cnt >= 5}

    # Rule C: Codon-aligned 15-bp min-containment >= 0.15
    k15_sets: List[Set[int]] = [encode_codon15mers(o["cds"]) for o in orfs]
    k15_sizes = [max(len(s), 1) for s in k15_sets]
    k15_inv: Dict[int, List[int]] = defaultdict(list)
    for idx, s in enumerate(k15_sets):
        for km in s:
            k15_inv[km].append(idx)

    pair_shared_15: Counter[Tuple[int, int]] = Counter()
    for km, holders in k15_inv.items():
        if 2 <= len(holders) <= 50:
            m = len(holders)
            for a in range(m):
                u = holders[a]
                for b in range(a + 1, m):
                    pair_shared_15[(u, v if False else holders[b])] += 1
    del k15_inv, k15_sets

    edges_c: Set[Tuple[int, int]] = set()
    for (u, v), cnt in pair_shared_15.items():
        denom = min(k15_sizes[u], k15_sizes[v])
        if cnt / float(denom) >= 0.15:
            edges_c.add((u, v))

    all_edges = edges_a | edges_b | edges_c
    print(
        f"  Edges found: Rule A (A/B gene)={len(edges_a)}, Rule B (28-mer>=5)={len(edges_b)}, "
        f"Rule C (15-mer>=0.15)={len(edges_c)}, Union={len(all_edges)}",
        flush=True,
    )

    # Union-Find
    parent = list(range(N))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for u, v in all_edges:
        union(u, v)

    comps: Dict[int, List[int]] = defaultdict(list)
    for idx in range(N):
        comps[find(idx)].append(idx)

    # Build deterministic family metadata
    orf_map: Dict[str, Dict] = {}
    multi_fams: List[Dict] = []
    n_dev_paralog_fams = 0
    n_val_dev_with_dev_paralog = 0
    n_val_dev_orfs_with_cross_split = 0

    for comp_idxs in comps.values():
        fam_orfs = [orfs[i] for i in comp_idxs]
        fam_id = min(o["orf_id"] for o in fam_orfs)
        fam_size = len(fam_orfs)
        splits_in_fam = {o["split"] for o in fam_orfs}
        has_dev = "DEV" in splits_in_fam
        dev_count = sum(1 for o in fam_orfs if o["split"] == "DEV")
        if fam_size > 1 and dev_count > 0:
            n_dev_paralog_fams += 1
        for o in fam_orfs:
            purged = (o["split"] == "VAL_DEV") and has_dev and (fam_size > 1)
            if purged:
                n_val_dev_with_dev_paralog += 1
            if o["split"] == "VAL_DEV" and fam_size > 1:
                n_val_dev_orfs_with_cross_split += 1
            orf_map[o["orf_id"]] = {
                "family_id": fam_id,
                "split": o["split"],
                "gene_name": o["gene_name"],
                "family_size": fam_size,
                "has_dev_paralog": bool(has_dev and fam_size > 1),
                "val_dev_paralog_purged": bool(purged),
            }
        if fam_size > 1:
            multi_fams.append({
                "family_id": fam_id,
                "size": fam_size,
                "genes": [f"{o['gene_name']}({o['orf_id']}:{o['split']})" for o in fam_orfs],
                "splits": sorted(list(splits_in_fam)),
                "has_dev_and_val_dev": ("DEV" in splits_in_fam and "VAL_DEV" in splits_in_fam),
            })

    multi_fams.sort(key=lambda d: (-d["size"], d["family_id"]))
    summary = {
        "elapsed_sec": round(time.time() - t0, 2),
        "orf_counts": counts,
        "edge_counts": {
            "rule_a_ab_ohnologs": len(edges_a),
            "rule_b_shared_28mer_ge5": len(edges_b),
            "rule_c_codon15mer_ge15pct": len(edges_c),
            "union_edges": len(all_edges),
        },
        "n_total_families": len(comps),
        "n_multigene_families": len(multi_fams),
        "n_multigene_orfs": sum(f["size"] for f in multi_fams),
        "n_dev_paralog_families": n_dev_paralog_fams,
        "n_val_dev_orfs_in_multigene_families": n_val_dev_orfs_with_cross_split,
        "n_val_dev_paralog_purged": n_val_dev_with_dev_paralog,
        "max_family_size": multi_fams[0]["size"] if multi_fams else 1,
    }
    print(f"  Summary: {summary}", flush=True)

    clusters_out = {
        "policy": "Sequence & annotation only (zero footprint counts touched). Authorized by O.J.R. 2026-12-06.",
        "rules": {
            "rule_a": "gene symbol matching ^([A-Z0-9]{3,})([AB])$ with shared stem",
            "rule_b": ">= 5 shared exact 28-bp sense nucleotide k-mers (excluding ubiquitous repeats > 50 ORFs)",
            "rule_c": "codon-aligned 15-bp k-mer min-containment >= 0.15 (excluding repeats > 50 ORFs)",
        },
        "summary": summary,
        "orfs": orf_map,
    }
    (SPLITS_DIR / "yeast_paralog_clusters.json").write_text(json.dumps(clusters_out, indent=2))

    audit_out = {
        "summary": summary,
        "top_15_largest_families": multi_fams[:15],
        "sample_dev_val_dev_paralog_pairs": [f for f in multi_fams if f["has_dev_and_val_dev"]][:25],
    }
    (RESULTS_DIR / "v05_yeast_paralog_audit.json").write_text(json.dumps(audit_out, indent=2))
    print(f"Saved splits/yeast_paralog_clusters.json and results/v05_yeast_paralog_audit.json in {summary['elapsed_sec']}s")


if __name__ == "__main__":
    main()

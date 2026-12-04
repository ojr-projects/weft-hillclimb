#!/usr/bin/env python3
"""v02_download_and_locate_dev.py — Download ONLY DEV-whitelisted PRJNA1203351 DAF-seq
FASTQs (enforcing vault_guard.assert_dev_only on every run) and extract exact hg38
locus reference FASTAs for the 4 DEV loci (NAPA, WASF1, C1, C2).

All raw FASTQs and extracted locus references live strictly inside gitignored
scratch/02_weft_fiber/.
"""

from __future__ import annotations

import gzip
import json
import subprocess
import time
from collections import Counter
from pathlib import Path
from typing import Dict, List, Tuple

from vault_guard import assert_dev_only

REPO_ROOT = Path(__file__).resolve().parents[3]
SCRATCH = REPO_ROOT / "scratch" / "02_weft_fiber"
FASTQ_DIR = SCRATCH / "fastq"
REF_DIR = SCRATCH / "refs"
CATALOG_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_run_catalog.json"
LOCI_META_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dev_loci_coords.json"

HG38_GZ = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
MINIMAP2 = "/home/oliver/micromamba/envs/modtools/bin/minimap2"

# Strictly DEV-only runs (verified via vault_guard.assert_dev_only before download!)
# Includes: NAPA Untreated control, 16x SsDddA titration extremes (0.25 uM vs 4 uM on NAPA & WASF1),
# and all 4 DEV loci (NAPA, WASF1, C1, C2) paired across GM12878 & K562 (~237 MB total).
DEV_TARGET_RUNS: List[Tuple[str, str, str]] = [
    ("SRR33130903", "NAPA", "Revio_GM12878_NAPA_Untreated"),
    ("SRR34300548", "NAPA", "ONT_K562_NAPA"),
    ("SRR34300554", "C1", "ONT_K562_C1"),
    ("SRR34300040", "C1", "ONT_GM12878_C1"),
    ("SRR34300039", "C2", "ONT_GM12878_C2"),
    ("SRR34300549", "WASF1", "ONT_K562_WASF1"),
    ("SRR34300035", "WASF1", "ONT_GM12878_WASF1"),
    ("SRR34300034", "NAPA", "ONT_GM12878_NAPA"),
    ("SRR34300553", "C2", "ONT_K562_C2"),
]

# Probe runs used to locate each single DEV locus in hg38
LOCUS_PROBE_RUN = {
    "NAPA": ("SRR33130903", "map-pb"),
    "WASF1": ("SRR34300035", "map-ont"),
    "C1": ("SRR34300040", "map-ont"),
    "C2": ("SRR34300039", "map-ont"),
}


def load_ftp_map() -> Dict[str, str]:
    cat = json.loads(CATALOG_PATH.read_text())
    out = {}
    for r in cat["prjna1203351_runs"]:
        acc = r["run_accession"]
        ftp = r.get("fastq_ftp", "")
        if ftp:
            # Store bare host/path; downloader tries http:// then ftp:// fallback
            out[acc] = ftp.split(";")[0]
    return out


def _download_one(args: Tuple[str, str, str, str]) -> Tuple[str, Path]:
    run_acc, locus, label, bare_path = args
    # FIRST-LINE VAULT GUARD!
    assert_dev_only(run_accession=run_acc, locus=locus)
    dest = FASTQ_DIR / f"{run_acc}.fastq.gz"
    if dest.exists() and dest.stat().st_size > 100_000:
        print(f"  [CACHED] {run_acc} ({label}) -> {dest.stat().st_size / 1e6:.1f} MB", flush=True)
        return run_acc, dest

    tmp = FASTQ_DIR / f"{run_acc}.fastq.gz.part"
    url = "http://" + bare_path
    last_err = None
    for attempt in range(1, 25):
        print(f"  [DL #{attempt}] {run_acc} ({label}) -> {url}", flush=True)
        rc = subprocess.run(
            [
                "curl", "-fsSL", "-C", "-", "--connect-timeout", "25",
                "--speed-time", "30", "--speed-limit", "5000",
                "-o", str(tmp), url,
            ],
            capture_output=True,
            text=True,
        )
        if rc.returncode == 0 and tmp.exists() and tmp.stat().st_size > 100_000:
            # Verify gzip trailer integrity before finalizing
            chk = subprocess.run(["gzip", "-t", str(tmp)], capture_output=True, text=True)
            if chk.returncode == 0:
                tmp.rename(dest)
                print(f"  [OK] {run_acc} ({label}) -> {dest.stat().st_size / 1e6:.1f} MB", flush=True)
                return run_acc, dest
            last_err = f"gzip integrity check failed: {chk.stderr.strip()}"
            tmp.unlink(missing_ok=True)
        else:
            last_err = rc.stderr.strip()
        time.sleep(2)
    raise RuntimeError(f"Failed downloading {run_acc}: {last_err}")


def download_dev_fastqs() -> Dict[str, Path]:
    FASTQ_DIR.mkdir(parents=True, exist_ok=True)
    ftp_map = load_ftp_map()
    local_paths: Dict[str, Path] = {}
    # Sequential polite downloads avoid ENA per-IP 403 throttling
    for run_acc, locus, label in DEV_TARGET_RUNS:
        # FIRST-LINE VAULT GUARD!
        assert_dev_only(run_accession=run_acc, locus=locus)
        bare = ftp_map.get(run_acc)
        if not bare:
            raise RuntimeError(f"No fastq_ftp URL for {run_acc}")
        acc, path = _download_one((run_acc, locus, label, bare))
        local_paths[acc] = path
        time.sleep(1.0)
    return local_paths


def sample_probe_fastq(gz_path: Path, out_fq: Path, max_reads: int = 150) -> int:
    n = 0
    with gzip.open(gz_path, "rt") as fin, out_fq.open("w") as fout:
        while n < max_reads:
            h = fin.readline()
            if not h:
                break
            seq = fin.readline()
            p = fin.readline()
            q = fin.readline()
            if not q:
                break
            fout.write(h + seq + p + q)
            n += 1
    return n


def locate_dev_loci(local_paths: Dict[str, Path]) -> Dict[str, dict]:
    REF_DIR.mkdir(parents=True, exist_ok=True)
    probe_dir = SCRATCH / "probes"
    probe_dir.mkdir(parents=True, exist_ok=True)

    # Write combined tagged probe FASTQ so we only stream hg38.fa.gz ONCE!
    combined_fq = probe_dir / "dev_4loci_probes.fastq"
    with combined_fq.open("w") as fout:
        for locus, (run_acc, _preset) in LOCUS_PROBE_RUN.items():
            assert_dev_only(run_accession=run_acc, locus=locus)
            gz_path = local_paths[run_acc]
            n = 0
            with gzip.open(gz_path, "rt") as fin:
                while n < 120:
                    h = fin.readline()
                    if not h:
                        break
                    seq = fin.readline()
                    p = fin.readline()
                    q = fin.readline()
                    if not q:
                        break
                    rid = h.strip().split()[0].lstrip("@")
                    fout.write(f"@{locus}__{rid}\n{seq}{p}{q}")
                    n += 1
            print(f"  Prepared {n} probe reads for {locus} ({run_acc})", flush=True)

    paf_path = probe_dir / "dev_4loci_probes.paf"
    if not (paf_path.exists() and paf_path.stat().st_size > 1000):
        print("  Aligning 480 probe reads against hg38.fa.gz (minimap2 -I 300M -t 3)...", flush=True)
        with paf_path.open("w") as pf:
            subprocess.run(
                [MINIMAP2, "-I", "300M", "-t", "3", "-x", "map-ont", "--secondary=no", str(HG38_GZ), str(combined_fq)],
                stdout=pf,
                check=True,
            )
    else:
        print(f"  [CACHED] Reusing {paf_path}", flush=True)

    hits: Dict[str, List[Tuple[str, int, int, int, int]]] = {k: [] for k in LOCUS_PROBE_RUN}
    with paf_path.open() as pf:
        for line in pf:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 12:
                continue
            qname = parts[0]
            locus = qname.split("__", 1)[0]
            qlen = int(parts[1])
            chrom = parts[5]
            tstart = int(parts[7])
            tend = int(parts[8])
            mapq = int(parts[11])
            if locus in hits and mapq >= 20 and (tend - tstart) >= 1000:
                hits[locus].append((chrom, tstart, tend, qlen, mapq))

    loci_coords: Dict[str, dict] = {}
    for locus, lst in hits.items():
        if not lst:
            raise RuntimeError(f"Failed to locate DEV locus {locus} in hg38!")
        # Pick modal (chrom, 20kb_bin) cluster to reject off-target chr hits cleanly!
        cluster_counts = Counter((x[0], x[1] // 20000) for x in lst)
        (dom_chrom, dom_bin), dom_n = cluster_counts.most_common(1)[0]
        dom_hits = [x for x in lst if x[0] == dom_chrom and abs((x[1] // 20000) - dom_bin) <= 1]
        starts = sorted(x[1] for x in dom_hits)
        ends = sorted(x[2] for x in dom_hits)
        # Use 10th and 90th percentile within modal cluster + 500 bp padding
        p10 = starts[max(0, int(0.10 * len(starts)))]
        p90 = ends[min(len(ends) - 1, int(0.90 * len(ends)))]
        ref_start = max(0, p10 - 500)
        ref_end = p90 + 500
        loci_coords[locus] = {
            "chrom": dom_chrom,
            "core_start": p10,
            "core_end": p90,
            "ref_start": ref_start,
            "ref_end": ref_end,
            "ref_len_bp": ref_end - ref_start,
            "probe_hits_total": len(lst),
            "probe_hits_modal_cluster": len(dom_hits),
            "median_read_len": int(sorted(x[3] for x in dom_hits)[len(dom_hits) // 2]),
        }
        print(
            f"  [LOCATED] {locus:5s}: {dom_chrom}:{ref_start:,}-{ref_end:,} "
            f"({ref_end - ref_start:,} bp, {len(dom_hits)}/{len(lst)} modal hits, med_len={loci_coords[locus]['median_read_len']} bp)",
            flush=True,
        )

    # Stream hg38.fa.gz ONCE to extract the 4 tiny locus reference sequences!
    needed_chroms = {v["chrom"] for v in loci_coords.values()}
    seqs: Dict[str, str] = {}
    print(f"  Streaming hg38.fa.gz to extract {len(needed_chroms)} target chromosomes: {sorted(needed_chroms)}...", flush=True)
    cur_chrom = None
    buf: List[str] = []
    with gzip.open(HG38_GZ, "rt") as fin:
        for line in fin:
            if line.startswith(">"):
                if cur_chrom in needed_chroms:
                    seqs[cur_chrom] = "".join(buf).upper()
                cur_chrom = line[1:].strip().split()[0]
                buf = []
                if len(seqs) == len(needed_chroms):
                    break
            elif cur_chrom in needed_chroms:
                buf.append(line.strip())
        if cur_chrom in needed_chroms and cur_chrom not in seqs:
            seqs[cur_chrom] = "".join(buf).upper()

    for locus, info in loci_coords.items():
        assert_dev_only(locus=locus)
        chrom_seq = seqs[info["chrom"]]
        subseq = chrom_seq[info["ref_start"] : info["ref_end"]]
        fa_path = REF_DIR / f"{locus}.fa"
        with fa_path.open("w") as fout:
            fout.write(f">{locus}_{info['chrom']}_{info['ref_start']}_{info['ref_end']}\n")
            for pos in range(0, len(subseq), 80):
                fout.write(subseq[pos : pos + 80] + "\n")
        info["ref_fasta"] = str(fa_path)
        info["gc_frac"] = round((subseq.count("G") + subseq.count("C")) / max(1, len(subseq)), 4)

    LOCI_META_PATH.parent.mkdir(parents=True, exist_ok=True)
    LOCI_META_PATH.write_text(json.dumps(loci_coords, indent=2) + "\n")
    print(f"  Wrote {LOCI_META_PATH}", flush=True)
    return loci_coords


def main() -> None:
    print("=== Step 3A: Download DEV-only PRJNA1203351 FASTQs ===", flush=True)
    local_paths = download_dev_fastqs()
    print("\n=== Step 3B: Locate & Extract 4 DEV Locus Reference FASTAs ===", flush=True)
    locate_dev_loci(local_paths)
    print("\nDONE Step 3A/3B!", flush=True)


if __name__ == "__main__":
    main()

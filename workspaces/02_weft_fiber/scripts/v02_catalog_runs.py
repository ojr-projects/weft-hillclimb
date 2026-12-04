#!/usr/bin/env python3
"""v02_catalog_runs.py — Fetch complete run catalog for PRJNA1203351 (DAF-seq)
and check E-MTAB-9033 / E-MTAB-14663 download URLs + local WSL bio-tools.
Metadata-only (zero sequence data downloaded).
"""

from __future__ import annotations

import json
import shutil
import urllib.request
from pathlib import Path

OUT_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_run_catalog.json"


def fetch_json(url: str, timeout: int = 25):
    req = urllib.request.Request(url, headers={"User-Agent": "weft-fiber-v02/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def main() -> None:
    # 1. Local tools check
    tool_paths = {}
    search_bins = [
        Path("/usr/bin"),
        Path("/usr/local/bin"),
        *sorted(Path("/home/oliver/micromamba/envs").glob("*/bin")),
        *sorted(Path("/home/oliver/venvs").glob("*/bin")),
    ]
    for tool in ("samtools", "minimap2", "pysam", "bcftools", "bedtools", "prefetch", "fasterq-dump", "curl", "wget"):
        found = shutil.which(tool)
        if not found:
            for d in search_bins:
                cand = d / tool
                if cand.exists():
                    found = str(cand)
                    break
        tool_paths[tool] = found

    # Also check python packages across envs
    py_pysam = []
    for py in sorted(Path("/home/oliver/micromamba/envs").glob("*/bin/python3")) + sorted(
        Path("/home/oliver/venvs").glob("*/bin/python3")
    ):
        site = list(py.parent.parent.glob("lib/python*/site-packages/pysam"))
        if site:
            py_pysam.append(str(py))
    tool_paths["python_with_pysam"] = py_pysam

    # 2. Full PRJNA1203351 ENA filereport
    ena_url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1203351"
        "&result=read_run&fields=run_accession,experiment_title,sample_title,read_count,"
        "base_count,fastq_bytes,fastq_ftp,submitted_bytes,submitted_ftp,submitted_format,sra_bytes,sra_ftp&format=json"
    )
    runs = fetch_json(ena_url)
    runs.sort(key=lambda r: r.get("run_accession", ""))

    # 3. Also check E-MTAB-9033 (Sonmezer amplicon SMF) and E-MTAB-14663 (Boulanger ONT-SMF) ENA links via BioStudies
    def get_biostudies_ena(acc: str):
        d = fetch_json(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}")
        # Recursively find all links / files
        links, files = [], []

        def walk(obj):
            if isinstance(obj, dict):
                if "url" in obj and isinstance(obj["url"], str):
                    links.append(obj["url"])
                if "path" in obj and isinstance(obj["path"], str):
                    files.append(obj["path"])
                for v in obj.values():
                    walk(v)
            elif isinstance(obj, list):
                for x in obj:
                    walk(x)

        walk(d)
        return {"links": links[:20], "files": files[:20]}

    emtab_info = {
        "E-MTAB-9033": get_biostudies_ena("E-MTAB-9033"),
        "E-MTAB-14663": get_biostudies_ena("E-MTAB-14663"),
    }

    catalog = {
        "local_tools": tool_paths,
        "prjna1203351_total_runs": len(runs),
        "prjna1203351_runs": runs,
        "emtab_links": emtab_info,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(catalog, indent=2) + "\n")

    print("Local tools:", json.dumps(tool_paths, indent=2))
    print(f"\nPRJNA1203351 total runs: {len(runs)}")
    for r in runs:
        title = r.get("experiment_title", "")
        rc = int(r["read_count"]) if str(r.get("read_count", "")).isdigit() else 0
        fq_mb = round(sum(int(x) for x in str(r.get("fastq_bytes", "")).split(";") if x.isdigit()) / 1e6, 1)
        sub_mb = round(sum(int(x) for x in str(r.get("submitted_bytes", "")).split(";") if x.isdigit()) / 1e6, 1)
        sra_mb = round(sum(int(x) for x in str(r.get("sra_bytes", "")).split(";") if x.isdigit()) / 1e6, 1)
        fmt = r.get("submitted_format", "")
        if not any(x in title for x in ("scDAF-seq Cell",)):
            print(f"  {r['run_accession']} | n={rc:8d} | fq={fq_mb:7.1f}MB sub={sub_mb:7.1f}MB({fmt}) sra={sra_mb:6.1f}MB | {title}")
    print("\nE-MTAB links:", json.dumps(emtab_info, indent=2))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Verify live metadata, file sizes, and accessions for v0.2 deep single-molecule
footprinting datasets (NO large downloads; metadata-only Rule 5 pre-check).

Datasets checked:
1. DAF-seq (Swanson et al., Nat Biotech 2025) - Zenodo 15391983 & BioProject PRJNA1203351
2. ONT-SMF long-range co-accessibility (Boulanger & Krebs, Mol Cell 2026) - E-MTAB-14663
3. Amplicon / Bait-capture SMF (Sonmezer & Krebs, Mol Cell 2021) - E-MTAB-9033, E-MTAB-9123
"""

import json
import urllib.request
from pathlib import Path

OUT_PATH = Path(__file__).resolve().parent.parent / "results" / "v01_data_access_manifest.json"


def fetch_json(url: str, timeout: int = 20) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "weft-fiber-v01/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def check_zenodo(record_id: str) -> dict:
    url = f"https://zenodo.org/api/records/{record_id}"
    try:
        d = fetch_json(url)
        files = [
            {
                "key": f.get("key"),
                "size_mb": round(f.get("size", 0) / 1e6, 3),
                "checksum": f.get("checksum"),
                "download_url": f.get("links", {}).get("self"),
            }
            for f in d.get("files", [])
        ]
        total_mb = round(sum(f["size_mb"] for f in files), 3)
        return {
            "status": "OK",
            "url": url,
            "title": d.get("metadata", {}).get("title"),
            "doi": d.get("doi"),
            "n_files": len(files),
            "total_size_mb": total_mb,
            "files": files[:30],
        }
    except Exception as exc:
        return {"status": "ERROR", "url": url, "error": str(exc)}


def check_biostudies(acc: str) -> dict:
    url = f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}"
    try:
        d = fetch_json(url)
        sec = d.get("section", {})
        attrs = {a.get("name"): a.get("value") for a in sec.get("attributes", []) if "name" in a}
        links = []
        for sub in sec.get("subsections", []):
            if isinstance(sub, dict):
                for lnk in sub.get("links", []):
                    links.append(lnk.get("url"))
        # Also query ENA filereport if an ENA/BioProject link exists
        ena_info = None
        for lnk in links:
            if lnk and (lnk.startswith("ERP") or lnk.startswith("PRJ")):
                ena_url = (
                    f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={lnk}"
                    "&result=read_run&fields=run_accession,sample_alias,read_count,base_count,fastq_bytes,library_strategy&format=json"
                )
                try:
                    runs = fetch_json(ena_url)
                    total_gb = round(
                        sum(
                            sum(int(x) for x in str(r.get("fastq_bytes", "0")).split(";") if x.isdigit())
                            for r in runs
                        )
                        / 1e9,
                        3,
                    )
                    ena_info = {
                        "project": lnk,
                        "n_runs": len(runs),
                        "total_fastq_gb": total_gb,
                        "sample_runs": runs[:5],
                    }
                except Exception as exc:
                    ena_info = {"project": lnk, "error": str(exc)}
                break
        return {
            "status": "OK",
            "accession": acc,
            "url": url,
            "title": attrs.get("Title"),
            "release_date": d.get("releaseDate"),
            "links": links[:10],
            "ena_summary": ena_info,
        }
    except Exception as exc:
        return {"status": "ERROR", "accession": acc, "url": url, "error": str(exc)}


def check_ena_project(proj: str) -> dict:
    url = (
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={proj}"
        "&result=read_run&fields=run_accession,experiment_title,read_count,base_count,fastq_bytes,submitted_bytes,instrument_platform&format=json"
    )
    try:
        runs = fetch_json(url)
        total_fastq_gb = round(
            sum(
                sum(int(x) for x in str(r.get("fastq_bytes", "0")).split(";") if x.isdigit())
                for r in runs
            )
            / 1e9,
            3,
        )
        return {
            "status": "OK",
            "project": proj,
            "n_runs": len(runs),
            "total_fastq_gb": total_fastq_gb,
            "sample_runs": runs[:8],
        }
    except Exception as exc:
        return {"status": "ERROR", "project": proj, "error": str(exc)}


def main() -> None:
    manifest = {
        "note": "Metadata-only Rule 5 verification for WEFT-Fiber v0.2 candidate deep footprinting datasets. Corrected GSE155069 (ChIP-seq) -> E-MTAB-9033 / E-MTAB-9123 (Sonmezer & Krebs Mol Cell 2021).",
        "daf_seq_zenodo_15391983": check_zenodo("15391983"),
        "daf_seq_bioproject_PRJNA1203351": check_ena_project("PRJNA1203351"),
        "boulanger_ont_smf_EMTAB14663": check_biostudies("E-MTAB-14663"),
        "sonmezer_smf_EMTAB9033": check_biostudies("E-MTAB-9033"),
        "sonmezer_smf_EMTAB9123": check_biostudies("E-MTAB-9123"),
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Wrote {OUT_PATH}")
    for k, v in manifest.items():
        if k == "note":
            continue
        status = v.get("status")
        extra = ""
        if "total_size_mb" in v:
            extra = f" | {v['n_files']} files, {v['total_size_mb']} MB | title={v.get('title')}"
        elif "total_fastq_gb" in v:
            extra = f" | {v['n_runs']} runs, {v['total_fastq_gb']} GB fastq"
        elif "title" in v:
            ena = v.get("ena_summary") or {}
            extra = f" | title={str(v.get('title'))[:75]} | ena_runs={ena.get('n_runs')} ({ena.get('total_fastq_gb')} GB)"
        print(f"  [{status}] {k}{extra}")


if __name__ == "__main__":
    main()

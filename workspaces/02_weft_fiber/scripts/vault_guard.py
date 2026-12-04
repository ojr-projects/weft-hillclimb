#!/usr/bin/env python3
"""vault_guard.py — First-line SHA256-verified DEV-only exclusion guard for WEFT-Fiber.

Every script that downloads, aligns, or parses real sequencing data MUST call
assert_dev_only() as its very first guard statement so VAL_DEV and VAULT_FINAL
remain physically sealed throughout SANDBOX.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Optional

MANIFEST_PATH = Path(__file__).resolve().parent.parent / "splits" / "split_manifest.json"
EXPECTED_SHA256 = "318867305996542d950bb61d4f29b4036ffa0c39e6508a8f41d1d0562bc83b4a"

_CACHE: Optional[dict] = None


def load_verified_manifest() -> dict:
    global _CACHE
    if _CACHE is not None:
        return _CACHE
    raw = MANIFEST_PATH.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != EXPECTED_SHA256:
        raise RuntimeError(
            f"VAULT INTEGRITY FAILURE: {MANIFEST_PATH} sha256={digest} != expected {EXPECTED_SHA256}"
        )
    _CACHE = json.loads(raw.decode("utf-8"))
    return _CACHE


def assert_dev_only(run_accession: Optional[str] = None, locus: Optional[str] = None) -> None:
    """Hard-abort if run_accession or locus belongs to VAL_DEV, VAULT_FINAL, or is not whitelisted in DEV."""
    m = load_verified_manifest()
    dev_runs = set(m["splits"]["DEV"]["runs"])
    dev_loci = set(m["splits"]["DEV"]["loci"])
    sealed_runs = set(m["splits"]["VAL_DEV"]["runs"]) | set(m["splits"]["VAULT_FINAL"]["runs"])
    sealed_loci = set(m["splits"]["VAL_DEV"]["loci"]) | set(m["splits"]["VAULT_FINAL"]["loci"])

    if run_accession is not None:
        if run_accession in sealed_runs:
            raise PermissionError(f"VAULT SEAL BREACH BLOCKED: run {run_accession} is SEALED (VAL_DEV/VAULT_FINAL)!")
        if run_accession not in dev_runs:
            raise PermissionError(f"VAULT GUARD BLOCKED: run {run_accession} is not in DEV whitelist!")

    if locus is not None:
        if locus in sealed_loci:
            raise PermissionError(f"VAULT SEAL BREACH BLOCKED: locus {locus} is SEALED (VAL_DEV/VAULT_FINAL)!")
        if locus not in dev_loci:
            raise PermissionError(f"VAULT GUARD BLOCKED: locus {locus} is not in DEV whitelist!")

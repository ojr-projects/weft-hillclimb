#!/usr/bin/env python3
"""willow_io.py — DEV-only HTTP Range fetcher, .b8 loader, and Stim .dem parser/sampler
for Track 12 (WEFT-QEC).

Every remote entry and local path passes through vault_guard.assert_dev_only() first.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import struct
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

import vault_guard

REPO_ROOT = Path(__file__).resolve().parents[4]
WILLOW_DEV_DIR = REPO_ROOT / "scratch" / "tier2_lab" / "12_weft_qec" / "willow_dev"
WILLOW_VAL_DEV_DIR = REPO_ROOT / "scratch" / "tier2_lab" / "12_weft_qec" / "willow_val_dev"
WILLOW_VAULT_FINAL_DIR = REPO_ROOT / "scratch" / "tier2_lab" / "12_weft_qec" / "willow_vault_final"
WILLOW_105Q_URL = (
    "https://zenodo.org/records/13273331/files/google_105Q_surface_code_d3_d5_d7.zip?download=1"
)
ZIP_ROOT_PREFIX = "google_105Q_surface_code_d3_d5_d7"

TARGET_DEV_RUNS: List[Tuple[str, str, str]] = [
    ("d7_at_q6_7", "X", "r50"),
    ("d7_at_q6_7", "Z", "r50"),
    ("d7_at_q6_7", "X", "r70"),
    ("d7_at_q6_7", "Z", "r70"),
    ("d5_at_q4_7", "X", "r50"),
    ("d5_at_q4_7", "Z", "r50"),
    ("d5_at_q4_7", "X", "r70"),
    ("d5_at_q4_7", "Z", "r70"),
]

TARGET_VAL_DEV_RUNS: List[Tuple[str, str, str]] = [
    (patch, basis, rnd)
    for patch in ("d7_at_q6_7", "d5_at_q4_7")
    for basis in ("X", "Z")
    for rnd in ("r90", "r110", "r130", "r150")
]

TARGET_VAULT_FINAL_RUNS: List[Tuple[str, str, str]] = [
    (patch, basis, rnd)
    for patch in ("d7_at_q6_7", "d5_at_q4_7")
    for basis in ("X", "Z")
    for rnd in ("r170", "r190", "r210", "r230", "r250")
]


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

TARGET_FILES_PER_RUN: List[str] = [
    "metadata.json",
    "detection_events.b8",
    "circuit_ideal.stim",
    "decoding_results/correlated_matching_decoder_with_si1000_prior/error_model.dem",
    "decoding_results/correlated_matching_decoder_with_rl_optimized_prior/error_model.dem",
]


# ---------------------------------------------------------------------------
# 1. HTTP Range Central-Directory Reader & DEV-Only Downloader
# ---------------------------------------------------------------------------

def _http_range_get(url: str, start: int, end_inclusive: int, max_retries: int = 5) -> bytes:
    for attempt in range(max_retries):
        req = urllib.request.Request(
            url,
            headers={
                "Range": f"bytes={start}-{end_inclusive}",
                "User-Agent": "weft-qec/0.2",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                return resp.read()
        except (urllib.error.HTTPError, TimeoutError, urllib.error.URLError) as exc:
            if attempt == max_retries - 1:
                raise
            wait = 2.0 * (2 ** attempt)
            if isinstance(exc, urllib.error.HTTPError):
                ra = exc.headers.get("Retry-After")
                if ra is not None:
                    try:
                        wait = max(wait, float(ra) + 0.5)
                    except ValueError:
                        pass
            time.sleep(min(wait, 35.0))
    raise RuntimeError("Unreachable")


def read_remote_zip_cd(
    url: str = WILLOW_105Q_URL,
    cache_path: Optional[Path] = None,
) -> Dict[str, Tuple[int, int, int, int]]:
    """Read remote Zip64 central directory via HTTP Range without downloading the archive."""
    if cache_path is not None and cache_path.exists():
        raw = json.loads(cache_path.read_text(encoding="utf-8"))
        return {k: tuple(v) for k, v in raw.items()}

    size = None
    for attempt in range(5):
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "weft-qec/0.2"})
        try:
            with urllib.request.urlopen(req, timeout=45) as resp:
                size = int(resp.headers["Content-Length"])
            break
        except (urllib.error.HTTPError, TimeoutError, urllib.error.URLError):
            if attempt == 4:
                raise
            time.sleep(2.0 * (2 ** attempt))
    assert size is not None

    tail_len = min(size, 262144)
    tail = _http_range_get(url, size - tail_len, size - 1)
    z64_loc = tail.rfind(b"PK\x06\x07")
    eocd = tail.rfind(b"PK\x05\x06")
    if z64_loc != -1:
        _, _, z64_off, _ = struct.unpack("<IIQI", tail[z64_loc : z64_loc + 20])
        z64 = _http_range_get(url, z64_off, z64_off + 128)
        _, cd_off = struct.unpack("<QQ", z64[40:56])
    elif eocd != -1:
        _, cd_off = struct.unpack("<II", tail[eocd + 12 : eocd + 20])
    else:
        raise RuntimeError("Could not locate ZIP central directory")

    cd = _http_range_get(url, cd_off, size - 1)
    pos = 0
    index: Dict[str, Tuple[int, int, int, int]] = {}
    while pos + 46 <= len(cd) and cd[pos : pos + 4] == b"PK\x01\x02":
        comp_m, _, _, _, comp_sz, uncomp_sz, fn_len, ex_len, cm_len, _, _, _, lfh_off = struct.unpack(
            "<HHHIIIHHHHHII", cd[pos + 10 : pos + 46]
        )
        fn = cd[pos + 46 : pos + 46 + fn_len].decode("utf-8", errors="replace")
        extra = cd[pos + 46 + fn_len : pos + 46 + fn_len + ex_len]
        if lfh_off == 0xFFFFFFFF or comp_sz == 0xFFFFFFFF or uncomp_sz == 0xFFFFFFFF:
            ep = 0
            while ep + 4 <= len(extra):
                hid, hsz = struct.unpack("<HH", extra[ep : ep + 4])
                if hid == 0x0001:
                    vals = extra[ep + 4 : ep + 4 + hsz]
                    vp = 0
                    if uncomp_sz == 0xFFFFFFFF:
                        uncomp_sz = struct.unpack("<Q", vals[vp : vp + 8])[0]
                        vp += 8
                    if comp_sz == 0xFFFFFFFF:
                        comp_sz = struct.unpack("<Q", vals[vp : vp + 8])[0]
                        vp += 8
                    if lfh_off == 0xFFFFFFFF:
                        lfh_off = struct.unpack("<Q", vals[vp : vp + 8])[0]
                        vp += 8
                    break
                ep += 4 + hsz
        index[fn] = (comp_m, comp_sz, uncomp_sz, lfh_off)
        pos += 46 + fn_len + ex_len + cm_len
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(index), encoding="utf-8")
    return index


def _fetch_zip_entry(url: str, meta: Tuple[int, int, int, int]) -> bytes:
    comp_m, comp_sz, _, lfh_off = meta
    hdr = _http_range_get(url, lfh_off, lfh_off + 29)
    fn_l, ex_l = struct.unpack("<HH", hdr[26:30])
    data_off = lfh_off + 30 + fn_l + ex_l
    raw = _http_range_get(url, data_off, data_off + comp_sz - 1)
    if comp_m == 0:
        return raw
    if comp_m == 8:
        return zlib.decompress(raw, -15)
    raise ValueError(f"Unsupported ZIP compression method: {comp_m}")


def fetch_willow_dev_runs(
    runs: Sequence[Tuple[str, str, str]] = TARGET_DEV_RUNS,
    cache_dir: Path = WILLOW_DEV_DIR,
    url: str = WILLOW_105Q_URL,
) -> List[Path]:
    """Download ONLY pre-registered DEV runs via HTTP Range requests."""
    cd_index: Optional[Dict[str, Tuple[int, int, int, int]]] = None
    run_dirs: List[Path] = []

    for patch, basis, rnd in runs:
        run_rel = f"{patch}/{basis}/{rnd}"
        vault_guard.assert_dev_only(run_rel)
        local_dir = cache_dir / patch / basis / rnd
        local_dir.mkdir(parents=True, exist_ok=True)
        run_dirs.append(local_dir)

        for rel_file in TARGET_FILES_PER_RUN:
            zip_key = f"{ZIP_ROOT_PREFIX}/{run_rel}/{rel_file}"
            vault_guard.assert_dev_only(zip_key)
            out_path = local_dir / rel_file
            vault_guard.assert_dev_only(out_path)
            if out_path.exists() and out_path.stat().st_size > 0:
                continue
            if cd_index is None:
                cd_index = read_remote_zip_cd(url, cache_path=cache_dir / "_cd_index.json")
            if zip_key not in cd_index:
                raise FileNotFoundError(f"Missing remote ZIP entry: {zip_key}")
            out_path.parent.mkdir(parents=True, exist_ok=True)
            data = _fetch_zip_entry(url, cd_index[zip_key])
            out_path.write_bytes(data)
            time.sleep(0.25)

    return run_dirs


# ---------------------------------------------------------------------------
# 2. Exact .b8 Loader & Stim .dem Parser / Vectorized Sampler
# ---------------------------------------------------------------------------

def _expand_dem_repeats(lines: List[str]) -> List[str]:
    """Recursively expand `repeat N { ... }` blocks in Stim .dem files."""
    out: List[str] = []
    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i].split("#", 1)[0].strip()
        if not ln:
            i += 1
            continue
        if ln.startswith("repeat "):
            # Format: repeat <count> {
            m = re.match(r"^repeat\s+(\d+)\s*\{$", ln)
            if not m:
                raise ValueError(f"Unexpected repeat syntax: {ln}")
            count = int(m.group(1))
            depth = 1
            j = i + 1
            body: List[str] = []
            while j < n and depth > 0:
                inner = lines[j].split("#", 1)[0].strip()
                if inner.endswith("{"):
                    depth += 1
                    body.append(inner)
                elif inner == "}":
                    depth -= 1
                    if depth > 0:
                        body.append(inner)
                else:
                    body.append(inner)
                j += 1
            if depth != 0:
                raise ValueError("Unclosed repeat block in DEM")
            expanded_body = _expand_dem_repeats(body)
            for _ in range(count):
                out.extend(expanded_body)
            i = j
        else:
            out.append(ln)
            i += 1
    return out


def _assert_path_scope(
    path_or_entry: str | Path,
    allow_val_dev: bool = False,
    allow_vault_final: bool = False,
) -> None:
    if allow_vault_final:
        vault_guard.assert_vault_final_unlocked(path_or_entry, allow_vault_final=True)
    else:
        vault_guard.assert_val_dev_unlocked(path_or_entry, allow_val_dev=allow_val_dev)


def parse_stim_dem(
    dem_path: Path, allow_val_dev: bool = False, allow_vault_final: bool = False
) -> Dict[str, object]:
    """Parse a Stim .dem file into detector coordinates and XOR error mechanisms."""
    _assert_path_scope(dem_path, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)
    raw_lines = dem_path.read_text(encoding="utf-8").splitlines()
    lines = _expand_dem_repeats(raw_lines)

    det_offset = 0
    coord_shift = [0.0, 0.0, 0.0]
    det_coords: Dict[int, Tuple[float, float, float]] = {}
    mechanisms: List[Tuple[float, Tuple[int, ...]]] = []
    max_det_seen = -1

    for ln in lines:
        if ln.startswith("error("):
            m = re.match(r"^error\(([^)]+)\)\s*(.*)$", ln)
            if not m:
                raise ValueError(f"Malformed error line: {ln}")
            prob = float(m.group(1))
            toks = m.group(2).split()
            parity_set = set()
            for tok in toks:
                if tok == "^" or tok.startswith("L"):
                    continue
                if tok.startswith("D"):
                    d = det_offset + int(tok[1:])
                    if d > max_det_seen:
                        max_det_seen = d
                    if d in parity_set:
                        parity_set.remove(d)
                    else:
                        parity_set.add(d)
                else:
                    raise ValueError(f"Unknown DEM target token '{tok}' in line: {ln}")
            if prob > 0.0 and parity_set:
                mechanisms.append((prob, tuple(sorted(parity_set))))
        elif ln.startswith("shift_detectors"):
            m = re.match(r"^shift_detectors(?:\(([^)]*)\))?\s+(-?\d+)$", ln)
            if not m:
                raise ValueError(f"Malformed shift_detectors line: {ln}")
            if m.group(1):
                c_parts = [float(x.strip()) for x in m.group(1).split(",") if x.strip()]
                for idx_c in range(min(3, len(c_parts))):
                    coord_shift[idx_c] += c_parts[idx_c]
            det_offset += int(m.group(2))
        elif ln.startswith("detector"):
            m = re.match(r"^detector(?:\(([^)]*)\))?\s+(.+)$", ln)
            if not m:
                raise ValueError(f"Malformed detector line: {ln}")
            local_coords = (
                [float(x.strip()) for x in m.group(1).split(",") if x.strip()]
                if m.group(1)
                else [0.0, 0.0, 0.0]
            )
            full_c = (
                (local_coords[0] if len(local_coords) > 0 else 0.0) + coord_shift[0],
                (local_coords[1] if len(local_coords) > 1 else 0.0) + coord_shift[1],
                (local_coords[2] if len(local_coords) > 2 else 0.0) + coord_shift[2],
            )
            for tok in m.group(2).split():
                if tok.startswith("D"):
                    d = det_offset + int(tok[1:])
                    if d > max_det_seen:
                        max_det_seen = d
                    det_coords[d] = full_c
        elif ln.startswith("logical_observable"):
            continue
        else:
            raise ValueError(f"Unhandled DEM instruction: {ln}")

    n_det = max(max_det_seen + 1, (max(det_coords.keys()) + 1) if det_coords else 0)
    coords_arr = np.full((n_det, 3), np.nan, dtype=np.float64)
    for d, xyz in det_coords.items():
        coords_arr[d] = xyz

    return {
        "n_det": n_det,
        "coords": coords_arr,
        "mechanisms": mechanisms,
    }


def load_b8_detections(
    b8_path: Path,
    n_det: int,
    n_shots: int,
    allow_val_dev: bool = False,
    allow_vault_final: bool = False,
) -> np.ndarray:
    """Load Stim .b8 little-endian bit-packed detection events into (n_shots, n_det) uint8."""
    _assert_path_scope(b8_path, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)
    raw = np.fromfile(b8_path, dtype=np.uint8)
    bytes_per_shot = (n_det + 7) // 8
    expected_bytes = n_shots * bytes_per_shot
    if raw.size != expected_bytes:
        raise ValueError(
            f"{b8_path}: expected {expected_bytes} bytes ({n_shots} x {bytes_per_shot}), got {raw.size}"
        )
    mat_bytes = raw.reshape(n_shots, bytes_per_shot)
    bits = np.unpackbits(mat_bytes, axis=1, bitorder="little")[:, :n_det]
    return np.ascontiguousarray(bits, dtype=np.uint8)


def load_willow_dev_run(
    patch: str,
    basis: str,
    rnd: str,
    prior: str = "rl_optimized",
    cache_dir: Path = WILLOW_DEV_DIR,
) -> Dict[str, object]:
    """Load hardware detection_events.b8 + metadata + parsed Stim .dem for a DEV run."""
    run_rel = f"{patch}/{basis}/{rnd}"
    vault_guard.assert_dev_only(run_rel)
    run_dir = cache_dir / patch / basis / rnd
    vault_guard.assert_dev_only(run_dir)

    meta_path = run_dir / "metadata.json"
    b8_path = run_dir / "detection_events.b8"
    dem_sub = (
        "decoding_results/correlated_matching_decoder_with_rl_optimized_prior/error_model.dem"
        if prior == "rl_optimized"
        else "decoding_results/correlated_matching_decoder_with_si1000_prior/error_model.dem"
    )
    dem_path = run_dir / dem_sub
    vault_guard.assert_dev_only(meta_path)
    vault_guard.assert_dev_only(b8_path)
    vault_guard.assert_dev_only(dem_path)

    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    dem = parse_stim_dem(dem_path, allow_val_dev=False)
    n_det = int(dem["n_det"])
    n_shots = int(meta.get("shots", meta.get("num_shots")))
    Z_hw = load_b8_detections(b8_path, n_det=n_det, n_shots=n_shots, allow_val_dev=False)

    return {
        "patch": patch,
        "basis": basis,
        "round": rnd,
        "prior": prior,
        "meta": meta,
        "n_det": n_det,
        "n_shots": n_shots,
        "coords": dem["coords"],
        "mechanisms": dem["mechanisms"],
        "Z_hw": Z_hw,
        "file_sha256": {
            "metadata.json": _sha256_file(meta_path),
            "detection_events.b8": _sha256_file(b8_path),
            f"{prior}_error_model.dem": _sha256_file(dem_path),
        },
    }


def verify_run_file_sizes(
    runs: Sequence[Tuple[str, str, str]],
    cache_dir: Path,
    cd_path: Path = WILLOW_DEV_DIR / "_cd_index.json",
    allow_val_dev: bool = False,
    allow_vault_final: bool = False,
) -> Dict[str, object]:
    """Verify every cached run file exists and matches its Zip64 central-directory uncompressed byte size."""
    if not cd_path.exists():
        raise FileNotFoundError(f"Missing Zip64 central-directory index: {cd_path}")
    cd_raw = json.loads(cd_path.read_text(encoding="utf-8"))
    cd_index = {k: tuple(v) for k, v in cd_raw.items()}
    checked_files: Dict[str, Dict[str, int]] = {}
    for patch, basis, rnd in runs:
        run_rel = f"{patch}/{basis}/{rnd}"
        _assert_path_scope(run_rel, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)
        for rel_file in TARGET_FILES_PER_RUN:
            zip_key = f"{ZIP_ROOT_PREFIX}/{run_rel}/{rel_file}"
            if zip_key not in cd_index:
                raise FileNotFoundError(f"Missing Zip64 central-directory entry: {zip_key}")
            local_path = cache_dir / patch / basis / rnd / rel_file
            _assert_path_scope(local_path, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)
            if not local_path.exists():
                raise FileNotFoundError(f"Missing cached file: {local_path}")
            actual = int(local_path.stat().st_size)
            expected = int(cd_index[zip_key][2])
            if actual != expected:
                raise ValueError(
                    f"Byte-size mismatch for {run_rel}/{rel_file}: actual={actual} != cd_index={expected}"
                )
            checked_files[f"{run_rel}/{rel_file}"] = {
                "actual_bytes": actual,
                "expected_bytes": expected,
            }
    return {
        "n_files_verified": len(checked_files),
        "all_sizes_match": True,
        "cd_index_path": str(cd_path),
        "files": checked_files,
    }


def _fetch_scoped_runs(
    runs: Sequence[Tuple[str, str, str]],
    cache_dir: Path,
    url: str,
    allow_val_dev: bool = False,
    allow_vault_final: bool = False,
) -> List[Path]:
    """Shared atomic Range fetcher enforcing vault scope and Zip64 byte-size checks."""
    cd_path = WILLOW_DEV_DIR / "_cd_index.json"
    cd_index = read_remote_zip_cd(url, cache_path=cd_path)
    run_dirs: List[Path] = []
    for patch, basis, rnd in runs:
        run_rel = f"{patch}/{basis}/{rnd}"
        _assert_path_scope(run_rel, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)
        local_dir = cache_dir / patch / basis / rnd
        local_dir.mkdir(parents=True, exist_ok=True)
        run_dirs.append(local_dir)
        for rel_file in TARGET_FILES_PER_RUN:
            zip_key = f"{ZIP_ROOT_PREFIX}/{run_rel}/{rel_file}"
            _assert_path_scope(zip_key, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)
            out_path = local_dir / rel_file
            _assert_path_scope(out_path, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)
            if zip_key not in cd_index:
                raise FileNotFoundError(f"Missing remote ZIP entry: {zip_key}")
            expected_size = int(cd_index[zip_key][2])
            if out_path.exists() and int(out_path.stat().st_size) == expected_size:
                continue
            out_path.parent.mkdir(parents=True, exist_ok=True)
            data = _fetch_zip_entry(url, cd_index[zip_key])
            if len(data) != expected_size:
                raise ValueError(
                    f"Fetched size mismatch for {zip_key}: got {len(data)} bytes != expected {expected_size}"
                )
            tmp_path = out_path.with_name(f".{out_path.name}.tmp")
            tmp_path.write_bytes(data)
            tmp_path.replace(out_path)
            if int(out_path.stat().st_size) != expected_size:
                raise ValueError(
                    f"Post-write size mismatch for {out_path}: {out_path.stat().st_size} != {expected_size}"
                )
            time.sleep(0.25)
    return run_dirs


def _load_scoped_run(
    patch: str,
    basis: str,
    rnd: str,
    prior: str,
    cache_dir: Path,
    allow_val_dev: bool = False,
    allow_vault_final: bool = False,
) -> Dict[str, object]:
    """Shared hardware detection + Stim .dem loader enforcing explicit vault scope."""
    run_rel = f"{patch}/{basis}/{rnd}"
    _assert_path_scope(run_rel, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)
    run_dir = cache_dir / patch / basis / rnd
    _assert_path_scope(run_dir, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)

    meta_path = run_dir / "metadata.json"
    b8_path = run_dir / "detection_events.b8"
    stim_path = run_dir / "circuit_ideal.stim"
    dem_sub = (
        "decoding_results/correlated_matching_decoder_with_rl_optimized_prior/error_model.dem"
        if prior == "rl_optimized"
        else "decoding_results/correlated_matching_decoder_with_si1000_prior/error_model.dem"
    )
    dem_path = run_dir / dem_sub
    for p in (meta_path, b8_path, stim_path, dem_path):
        _assert_path_scope(p, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)

    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    dem = parse_stim_dem(dem_path, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final)
    n_det = int(dem["n_det"])
    n_shots = int(meta.get("shots", meta.get("num_shots")))
    Z_hw = load_b8_detections(
        b8_path, n_det=n_det, n_shots=n_shots, allow_val_dev=allow_val_dev, allow_vault_final=allow_vault_final
    )
    return {
        "patch": patch,
        "basis": basis,
        "round": rnd,
        "prior": prior,
        "meta": meta,
        "n_det": n_det,
        "n_shots": n_shots,
        "coords": dem["coords"],
        "mechanisms": dem["mechanisms"],
        "Z_hw": Z_hw,
        "file_sha256": {
            "metadata.json": _sha256_file(meta_path),
            "detection_events.b8": _sha256_file(b8_path),
            "circuit_ideal.stim": _sha256_file(stim_path),
            f"{prior}_error_model.dem": _sha256_file(dem_path),
        },
    }


def fetch_willow_val_dev_runs(
    runs: Sequence[Tuple[str, str, str]] = TARGET_VAL_DEV_RUNS,
    cache_dir: Path = WILLOW_VAL_DEV_DIR,
    url: str = WILLOW_105Q_URL,
    confirm_audit1_go: bool = False,
) -> List[Path]:
    """Download VAL_DEV runs ONLY when confirm_audit1_go=True after AUDIT 1 GO."""
    if not confirm_audit1_go:
        raise PermissionError("VAL_DEV is sealed until AUDIT 1 GO and --confirm-audit1-go")
    return _fetch_scoped_runs(runs, cache_dir=cache_dir, url=url, allow_val_dev=True, allow_vault_final=False)


def load_willow_val_dev_run(
    patch: str,
    basis: str,
    rnd: str,
    prior: str = "rl_optimized",
    cache_dir: Path = WILLOW_VAL_DEV_DIR,
    confirm_audit1_go: bool = False,
) -> Dict[str, object]:
    """Load VAL_DEV hardware detections + Stim .dem ONLY when confirm_audit1_go=True."""
    if not confirm_audit1_go:
        raise PermissionError("VAL_DEV is sealed until AUDIT 1 GO and --confirm-audit1-go")
    return _load_scoped_run(patch, basis, rnd, prior=prior, cache_dir=cache_dir, allow_val_dev=True, allow_vault_final=False)


def fetch_willow_vault_final_runs(
    runs: Sequence[Tuple[str, str, str]] = TARGET_VAULT_FINAL_RUNS,
    cache_dir: Path = WILLOW_VAULT_FINAL_DIR,
    url: str = WILLOW_105Q_URL,
    confirm_audit3_preunseal_go: bool = False,
) -> List[Path]:
    """Download VAULT_FINAL runs ONLY when confirm_audit3_preunseal_go=True after AUDIT 3 Pre-Unseal GO."""
    if not confirm_audit3_preunseal_go:
        raise PermissionError("VAULT_FINAL is sealed until AUDIT 3 Pre-Unseal GO and --confirm-audit3-preunseal-go")
    return _fetch_scoped_runs(runs, cache_dir=cache_dir, url=url, allow_val_dev=False, allow_vault_final=True)


def load_willow_vault_final_run(
    patch: str,
    basis: str,
    rnd: str,
    prior: str = "rl_optimized",
    cache_dir: Path = WILLOW_VAULT_FINAL_DIR,
    confirm_audit3_preunseal_go: bool = False,
) -> Dict[str, object]:
    """Load VAULT_FINAL hardware detections + Stim .dem ONLY when confirm_audit3_preunseal_go=True."""
    if not confirm_audit3_preunseal_go:
        raise PermissionError("VAULT_FINAL is sealed until AUDIT 3 Pre-Unseal GO and --confirm-audit3-preunseal-go")
    return _load_scoped_run(patch, basis, rnd, prior=prior, cache_dir=cache_dir, allow_val_dev=False, allow_vault_final=True)


def sample_dem_shots(
    mechanisms: Sequence[Tuple[float, Tuple[int, ...]]],
    n_det: int,
    n_shots: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Sample exact GF(2) XOR shots from parsed Stim .dem mechanisms via geometric inter-arrivals."""
    Z = np.zeros((n_shots, n_det), dtype=np.uint8)
    for prob, dets in mechanisms:
        if prob <= 0.0:
            continue
        if prob >= 1.0:
            Z[:, dets] ^= 1
            continue
        if prob >= 0.02:
            rows = np.where(rng.random(n_shots) < prob)[0]
        else:
            # Exact i.i.d. Bernoulli(prob) via Geometric(prob) inter-arrival gaps
            est = max(16, int(n_shots * prob + 6.0 * math.sqrt(n_shots * prob) + 16))
            pos_list = []
            cursor = 0
            while cursor < n_shots:
                gaps = rng.geometric(prob, size=est)
                cs = np.cumsum(gaps) + cursor - 1
                valid = cs[cs < n_shots]
                if valid.size > 0:
                    pos_list.append(valid)
                if cs[-1] >= n_shots:
                    break
                cursor = int(cs[-1]) + 1
            rows = np.concatenate(pos_list) if pos_list else np.empty(0, dtype=np.int64)
        if rows.size > 0:
            for d in dets:
                Z[rows, d] ^= 1
    return Z

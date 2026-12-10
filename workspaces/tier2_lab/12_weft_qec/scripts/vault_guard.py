#!/usr/bin/env python3
"""vault_guard.py — First-line physical & programmatic vault seal for Track 12 (WEFT-QEC).

Strictly permits ONLY Willow 105Q DEV cycle-count runs:
    DEV_ROUNDS = {'r01', 'r10', 'r13', 'r30', 'r50', 'r70'}
Blocks VAL_DEV, VAULT_FINAL, 72Q archives, Sycamore 6804040, and decoder outputs.
"""

from __future__ import annotations

import re
from pathlib import Path

DEV_ROUNDS = frozenset({"r01", "r10", "r13", "r30", "r50", "r70"})
VAL_DEV_ROUNDS = frozenset({"r90", "r110", "r130", "r150"})
VAULT_FINAL_ROUNDS = frozenset({"r170", "r190", "r210", "r230", "r250"})
EXTERNAL_PERMANENTLY_SEALED_TOKENS = frozenset(
    {"72q", "6804040", "repetition", "obs_flips_predicted", "obs_flips_actual"}
)
PERMANENTLY_SEALED_TOKENS = frozenset(
    set(VAULT_FINAL_ROUNDS)
    | EXTERNAL_PERMANENTLY_SEALED_TOKENS
    | {"vault_final"}
)
SEALED_TOKENS = frozenset(
    set(VAL_DEV_ROUNDS) | set(PERMANENTLY_SEALED_TOKENS) | {"val_dev"}
)
_ROUND_RE = re.compile(r"(?:^|/)(r\d+)(?:/|$)")


def assert_dev_only(path_or_entry: str | Path) -> None:
    """Raise PermissionError if path_or_entry touches any sealed vault or non-DEV round."""
    s = str(path_or_entry).replace("\\", "/")
    s_low = s.lower()

    for tok in SEALED_TOKENS:
        if tok in VAL_DEV_ROUNDS or tok in VAULT_FINAL_ROUNDS:
            if re.search(rf"(?:^|/){tok}(?:/|$)", s_low):
                raise PermissionError(f"VAULT SEAL VIOLATION: sealed round '{tok}' in {s}")
        elif tok in s_low:
            raise PermissionError(f"VAULT SEAL VIOLATION: sealed token '{tok}' in {s}")

    rounds = _ROUND_RE.findall(s_low)
    for r in rounds:
        if r not in DEV_ROUNDS:
            raise PermissionError(f"VAULT SEAL VIOLATION: non-DEV round '{r}' in {s}")


def assert_val_dev_unlocked(path_or_entry: str | Path, allow_val_dev: bool = False) -> None:
    """Raise PermissionError on permanently sealed tokens, or on VAL_DEV unless unlocked."""
    if not allow_val_dev:
        assert_dev_only(path_or_entry)
        return

    s = str(path_or_entry).replace("\\", "/")
    s_low = s.lower()
    for tok in PERMANENTLY_SEALED_TOKENS:
        if tok in VAULT_FINAL_ROUNDS:
            if re.search(rf"(?:^|/){tok}(?:/|$)", s_low):
                raise PermissionError(f"PERMANENT VAULT SEAL VIOLATION: sealed round '{tok}' in {s}")
        elif tok in s_low:
            raise PermissionError(f"PERMANENT VAULT SEAL VIOLATION: sealed token '{tok}' in {s}")

    allowed = DEV_ROUNDS | VAL_DEV_ROUNDS
    for r in _ROUND_RE.findall(s_low):
        if r not in allowed:
            raise PermissionError(f"VAULT SEAL VIOLATION: unauthorized round '{r}' in {s}")


def assert_vault_final_unlocked(path_or_entry: str | Path, allow_vault_final: bool = False) -> None:
    """Raise PermissionError on external permanently sealed tokens, or on VAL_DEV/VAULT_FINAL unless unlocked."""
    if not allow_vault_final:
        assert_dev_only(path_or_entry)
        return

    s = str(path_or_entry).replace("\\", "/")
    s_low = s.lower()
    for tok in EXTERNAL_PERMANENTLY_SEALED_TOKENS:
        if tok in s_low:
            raise PermissionError(f"EXTERNAL VAULT SEAL VIOLATION: sealed token '{tok}' in {s}")

    allowed = DEV_ROUNDS | VAL_DEV_ROUNDS | VAULT_FINAL_ROUNDS
    for r in _ROUND_RE.findall(s_low):
        if r not in allowed:
            raise PermissionError(f"VAULT SEAL VIOLATION: unauthorized round '{r}' in {s}")

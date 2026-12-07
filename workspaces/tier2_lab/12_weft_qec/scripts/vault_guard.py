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
SEALED_TOKENS = frozenset(
    set(VAL_DEV_ROUNDS)
    | set(VAULT_FINAL_ROUNDS)
    | {"72q", "6804040", "repetition", "obs_flips_predicted", "val_dev", "vault_final"}
)
_ROUND_RE = re.compile(r"(?:^|/)(r\d+)(?:/|$)")


def assert_dev_only(path_or_entry: str | Path) -> None:
    """Raise PermissionError if path_or_entry touches any sealed vault or non-DEV round."""
    s = str(path_or_entry).replace("\\", "/")
    s_low = s.lower()

    for tok in SEALED_TOKENS:
        if tok in {"r90", "r110", "r130", "r150", "r170", "r190", "r210", "r230", "r250"}:
            if re.search(rf"(?:^|/){tok}(?:/|$)", s_low):
                raise PermissionError(f"VAULT SEAL VIOLATION: sealed round '{tok}' in {s}")
        elif tok in s_low:
            raise PermissionError(f"VAULT SEAL VIOLATION: sealed token '{tok}' in {s}")

    rounds = _ROUND_RE.findall(s_low)
    for r in rounds:
        if r not in DEV_ROUNDS:
            raise PermissionError(f"VAULT SEAL VIOLATION: non-DEV round '{r}' in {s}")

#!/usr/bin/env python3
"""WEFT-Radon (Track 07) v0.3 — Pillar D: Variable-Register Pri-miRNA / Drosha Hairpins
(miRBase v22 hairpin.fa, DEV ONLY!).

STRICT VAULT GUARD (workspaces/07_weft_radon/splits/SPLIT_PROTOCOL.md §1 Pillar D):
  - Homology-clustered by miRNA gene-family root (e.g. hsa-let-7a-1 -> let-7,
    hsa-mir-196b-2 -> mir-196) so ALL paralogs and orthologs land in the exact same split.
  - FIRST-LINE PARSER GUARD:
        h = int(sha256(f"weft_radon_mirbase_v03:{family_root}".encode()).hexdigest()[:8], 16) % 100
        if h >= 50: continue  # VAL_DEV (50..74) & VAULT_FINAL (75..99) PHYSICALLY SEALED!

Evaluates:
  1. Human (hsa) DEV pri-miRNAs (with realistic +/-6 nt variable-register jitter, L=75)
     and deduplicated Vertebrate/Metazoan DEV pri-miRNAs (1 per family+species, deduped):
     - Full s = 3..15 selection-free LOO-Radon-Amari non-canonical & oriented-closure atlas
       (markov_buf = 3, bulge_blur = 1) vs dinucleotide-shuffled null & antisense RC.
     - Selection-free GU-vs-AC RNA strandedness (+ sense, exact - antisense, 0 dinuc null).
     - Non-canonical mismatch enrichment (G.A, U.G, A.A, U.U) & empirical in vivo log-ORs.
  2. LOO-Radon (markov_buf=3, strictly disjoint outer stem) x WEFT-Skeleton exact 4^3
     Pythagorean CMI + WEFT-Secant Excess IUT on apical/closing-pair triads!

Writes:
  workspaces/07_weft_radon/results/v03_mirbase_dev.json
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
SCRATCH_DIR = REPO_ROOT / "scratch" / "07_weft_radon"
RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from radon_v01_gate import A, C, G, U, BASES, RadonGeometry  # noqa: E402
from radon_v02_dev_smoke import compute_full_4x4_amari_z, revcomp_int  # noqa: E402
from radon_v03_engine import run_separation_atlas, analyze_loo_triad  # noqa: E402

HAIRPIN_FA = SCRATCH_DIR / "mirbase" / "hairpin.fa"
BASE_MAP = {"A": A, "C": C, "G": G, "T": U, "U": U}
MIRBASE_SALT = "weft_radon_mirbase_v03"


def extract_mirna_family_root(mir_name: str) -> str:
    """Map e.g. 'hsa-let-7a-1' -> 'let-7', 'hsa-mir-196a-2' -> 'mir-196',
    'hsa-mir-21' -> 'mir-21', 'mmu-mir-124a-1' -> 'mir-124', 'ath-MIR156a' -> 'mir-156'
    so all paralogs and orthologs share one homology cluster."""
    parts = mir_name.strip().lower().split("-")
    if len(parts) >= 2:
        core = "-".join(parts[1:])  # strip species prefix (hsa-, mmu-, cel-, ath-, dme-, etc.)
    else:
        core = mir_name.strip().lower()
    # Normalize plant-style 'mir156a' -> 'mir-156a'
    core = re.sub(r"^(mir|let)(\d+)", r"\1-\2", core)
    # Strip trailing -5p / -3p BEFORE stripping copy numbers
    core = re.sub(r"-(5p|3p)$", "", core)
    # Strip trailing copy numbers (-1, -2, ...) ONLY when a family token precedes them
    # (preserves family numbers like 'mir-21', 'let-7', 'lsy-6' while stripping '-1' from 'mir-16-1' / 'let-7a-1')
    toks = core.split("-")
    while len(toks) >= 3 and toks[-1].isdigit():
        toks.pop()
    core = "-".join(toks)
    # Strip trailing paralog letters after digits (e.g. mir-196a -> mir-196, let-7f -> let-7, mir-548aa -> mir-548)
    core = re.sub(r"(\d+)[a-z]+$", r"\1", core)
    return core


def mirbase_bucket(family_root: str) -> int:
    return int(hashlib.sha256(f"{MIRBASE_SALT}:{family_root}".encode("utf-8")).hexdigest()[:8], 16) % 100


def dinuc_shuffle_batch(X: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """First-order Markov (dinucleotide-preserving) matched null per sequence cohort."""
    N, L = X.shape
    # Fit empirical transition matrix T[a, b] on X
    counts = np.ones((4, 4), dtype=np.float64) * 1e-6
    for j in range(L - 1):
        idx = X[:, j] * 4 + X[:, j + 1]
        counts += np.bincount(idx, minlength=16).reshape(4, 4)
    T = counts / counts.sum(axis=1, keepdims=True)
    cdf = np.cumsum(T, axis=1)
    cdf[:, -1] = 1.0
    p0 = np.bincount(X[:, 0], minlength=4).astype(np.float64)
    p0 /= p0.sum()
    X_null = np.empty_like(X)
    X_null[:, 0] = rng.choice(4, size=N, p=p0)
    u = rng.random((N, L - 1))
    for j in range(1, L):
        X_null[:, j] = (u[:, j - 1, None] > cdf[X_null[:, j - 1]]).sum(axis=1)
    return X_null


def parse_mirbase_dev_only(
    fa_path: Path,
    win_len: int = 75,
    jitter_sd: float = 5.0,
    seed: int = 20260711,
) -> Dict:
    """Parse miRBase hairpin.fa keeping ONLY DEV families (bucket < 50).
    Returns human (hsa) DEV and deduplicated mammalian/metazoan DEV (1 per family+seq)."""
    rng = np.random.default_rng(seed)
    hsa_seqs: List[str] = []
    hsa_fams: set[str] = set()
    meta_by_fam: Dict[str, List[str]] = {}
    n_total = 0
    n_skipped_vault = 0

    def _flush(header: str, seq_chunks: List[str]) -> None:
        nonlocal n_total, n_skipped_vault
        if not header:
            return
        mir_name = header.split()[0]
        fam = extract_mirna_family_root(mir_name)
        n_total += 1
        # MANDATORY FIRST-LINE PARSER VAULT GUARD (SPLIT_PROTOCOL.md §1 Pillar D):
        if mirbase_bucket(fam) >= 50:
            n_skipped_vault += 1
            return
        seq = "".join(seq_chunks).upper().replace("T", "U")
        if len(seq) < win_len or (set(seq) - {"A", "C", "G", "U"}):
            return
        # Center-crop with realistic variable-register jitter (simulating unaligned genomic windows!)
        mid = len(seq) // 2
        max_shift = max(0, (len(seq) - win_len) // 2)
        shift = int(np.clip(round(rng.normal(0.0, jitter_sd)), -max_shift, max_shift)) if max_shift > 0 else 0
        start = max(0, min(len(seq) - win_len, mid - win_len // 2 + shift))
        sub = seq[start:start + win_len]
        if mir_name.startswith("hsa-"):
            hsa_seqs.append(sub)
            hsa_fams.add(fam)
        # Keep up to 3 diverse sequences per DEV family for pan-metazoan non-redundant set
        lst = meta_by_fam.setdefault(fam, [])
        if len(lst) < 3 and sub not in lst:
            lst.append(sub)

    cur_hdr = ""
    cur_chunks: List[str] = []
    with fa_path.open("rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                _flush(cur_hdr, cur_chunks)
                cur_hdr = line[1:]
                cur_chunks = []
            else:
                cur_chunks.append(line)
        _flush(cur_hdr, cur_chunks)

    def _encode(seqs: List[str]) -> np.ndarray:
        arr = np.empty((len(seqs), win_len), dtype=np.int32)
        for i, s in enumerate(seqs):
            arr[i] = [BASE_MAP[ch] for ch in s]
        return arr

    # Deduplicate hsa_seqs
    hsa_unique = list(dict.fromkeys(hsa_seqs))
    # Flatten pan-metazoan (capped at 3 per DEV family -> zero clade domination!)
    meta_unique = []
    seen = set()
    for fam in sorted(meta_by_fam.keys()):
        for s in meta_by_fam[fam]:
            if s not in seen:
                seen.add(s)
                meta_unique.append(s)

    return {
        "n_total_file": n_total,
        "n_skipped_vault": n_skipped_vault,
        "X_hsa": _encode(hsa_unique),
        "n_hsa_fams": len(hsa_fams),
        "X_meta": _encode(meta_unique),
        "n_meta_fams": len(meta_by_fam),
    }


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(20260712)
    print("=== PILLAR D: miRBase v22 Pri-miRNA / Drosha Hairpins (DEV ONLY, family-clustered) ===")
    data = parse_mirbase_dev_only(HAIRPIN_FA, win_len=75, jitter_sd=5.0)
    X_hsa = data["X_hsa"]
    X_meta = data["X_meta"]
    print(
        f"  File entries={data['n_total_file']}, vault/val skipped={data['n_skipped_vault']} | "
        f"DEV hsa N={len(X_hsa)} ({data['n_hsa_fams']} families) | "
        f"DEV metazoan (<=3/fam) N={len(X_meta)} ({data['n_meta_fams']} families)"
    )

    out: Dict = {
        "n_total_file": data["n_total_file"],
        "n_skipped_vault": data["n_skipped_vault"],
        "n_hsa_dev": int(len(X_hsa)),
        "n_hsa_fams": data["n_hsa_fams"],
        "n_meta_dev": int(len(X_meta)),
        "n_meta_fams": data["n_meta_fams"],
    }

    for label, X in [("hsa_dev", X_hsa), ("metazoan_dev_3perfam", X_meta)]:
        print(f"\n--- Cohort: {label} (N={len(X)}, L={X.shape[1]}) ---")
        X_rc = revcomp_int(X)
        X_null = dinuc_shuffle_batch(X, rng)
        geom = RadonGeometry(
            L=X.shape[1], c_min=24, c_max=2 * X.shape[1] - 24,
            s_min=4, s_max=34, bulge_blur=1, markov_buf=3, max_stem_dist=14,
        )
        full_fg = compute_full_4x4_amari_z(X, geom, beta=1.6)
        full_rc = compute_full_4x4_amari_z(X_rc, geom, beta=1.6)
        full_null = compute_full_4x4_amari_z(X_null, geom, beta=1.6)
        print(
            f"  Pooled LOO (markov_buf=3): "
            f"FG WC={full_fg['radon_summary']['z_wc']:+6.2f}, GU-AC={full_fg['radon_summary']['z_guac_pure']:+6.2f}, "
            f"G.A_rung={full_fg['radon_summary']['z_ga_rung']:+5.2f}, C-G_ap={full_fg['radon_summary']['z_cg_apical']:+5.2f} | "
            f"RC GU-AC={full_rc['radon_summary']['z_guac_pure']:+6.2f} | "
            f"Null WC={full_null['radon_summary']['z_wc']:+5.2f}, GU-AC={full_null['radon_summary']['z_guac_pure']:+5.2f}"
        )
        print(f"  In vivo log-ORs: {full_fg['in_vivo_log_or_summary']}")
        print(f"  4x4 Z-matrix: {full_fg['z_matrix_4x4']}")

        atlas_fg = run_separation_atlas(
            X, s_min=3, s_max=27, report_s=(3, 4, 5, 6, 7, 8, 9, 11, 13, 15),
            markov_buf=3, bulge_blur=1, max_stem_dist=14, c_min=24, c_max=2 * X.shape[1] - 24,
        )
        atlas_null = run_separation_atlas(
            X_null, s_min=3, s_max=27, report_s=(3, 4, 5, 6, 7, 8, 9, 11, 13, 15),
            markov_buf=3, bulge_blur=1, max_stem_dist=14, c_min=24, c_max=2 * X.shape[1] - 24,
        )
        print("  Separation-resolved s=3..15 (FG):")
        for sk, sv in atlas_fg["by_s"].items():
            print(
                f"    {sk:4s}: WC={sv['wc_inv']['z']:+6.2f}  GU-AC={sv['gu_vs_ac']['z']:+5.2f}  "
                f"GA-CU={sv['ga_vs_cu']['z']:+5.2f}  G.A={sv['ga_cell']['z']:+5.2f}  "
                f"U.G={sv['ug_cell']['z']:+5.2f}  C-G_or={sv['cg_orient']['z']:+5.2f}  A.A={sv['aa_cell']['z']:+5.2f}"
            )

        # LOO-Radon x WEFT-Skeleton 3-body triads (apical loop + stem stacking)
        triad_specs = [
            ("L1_L4_L3_tetraloop", (-1, 2, 1), 1),
            ("C5_C3_L1_close_x_L1", (-2, 3, -1), 1),
            ("C5_C3_L4_close_x_L4", (-2, 3, 2), 1),
            ("S5_S3_C5_stem_stack", (-3, 4, -2), 1),
            ("OddLoop_C4_C4_center", (-2, 2, 0), 0),
        ]
        triads_fg = {}
        triads_null = {}
        print("  LOO-Radon x WEFT-Skeleton 3-Body Triads:")
        for tname, toffs, cpar in triad_specs:
            rf = analyze_loo_triad(
                X, tname, toffs, c_parity=cpar, markov_buf=3, bulge_blur=1,
                max_stem_dist=14, c_min=24, c_max=2 * X.shape[1] - 24,
                n_perm=300, n_boot_secant=150, seed=401,
            )
            rn = analyze_loo_triad(
                X_null, tname, toffs, c_parity=cpar, markov_buf=3, bulge_blur=1,
                max_stem_dist=14, c_min=24, c_max=2 * X.shape[1] - 24,
                n_perm=300, n_boot_secant=150, seed=402,
            )
            triads_fg[tname] = rf
            triads_null[tname] = rn
            top3 = ", ".join(f"{m['motif']}({m['excess']:+.1f})" for m in rf.get("top_d3_motifs", [])[:3])
            print(
                f"    {tname:22s} | FG: CMI={rf['g2_cmi']:6.1f}(p={rf['p_cmi_perm']:.3f}) "
                f"D3={rf['g2_d3']:5.1f}(p={rf['p_d3_pair']:.3f}) IUT={rf['p_iut']:.3f} [{rf['secant_verdict']}] | "
                f"Null D3={rn['g2_d3']:4.1f}(p={rn['p_d3_pair']:.3f}) | top={top3}"
            )

        out[label] = {
            "pooled_fg": {k: v for k, v in full_fg.items() if k not in ("w_raw", "D_all")},
            "pooled_rc_guac": full_rc["radon_summary"]["z_guac_pure"],
            "pooled_null": full_null["radon_summary"],
            "atlas_fg": atlas_fg,
            "atlas_null": atlas_null,
            "triads_fg": triads_fg,
            "triads_null": triads_null,
        }

    out["runtime_sec"] = round(time.time() - t0, 2)
    out_path = RESULTS_DIR / "v03_mirbase_dev.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {out['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()

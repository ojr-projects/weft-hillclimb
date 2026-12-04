#!/usr/bin/env python3
"""v03_exp_radon_apobec_hairpins.py — Exploratory Post-AUDIT-2 Cross-Feed Check:
Applies 07_weft_radon's selection-free LOO-Boltzmann Radon transform (s_min=3, markov_buf=3,
bulge_blur=1) to PCAWG DEV SBS2 vs SBS13 31-nt ssDNA windows ([-15..0(C)..+15]).

STRICT TWO-VAULT GUARD:
  - DEV ONLY: reads ONLY /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/{SBS2,SBS13}.tsv.gz
    (SHA256-verified against splits/SPLIT_PROTOCOL.md).
  - Never touches VAL_DEV or VAULT_FINAL.
  - Clearly labeled EXPLORATORY (non-confirmatory).

Outputs: workspaces/03_weft_repair/results/v03_exp_radon_apobec_hairpins.json
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from scipy.stats import norm

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(REPO_ROOT / "workspaces" / "07_weft_radon" / "scripts"))

from radon_v01_gate import (  # noqa: E402
    A, C, G, U,
    C_WC_INV, C_GU_AC_PURE, C_GA_CU, C_CG_ORIENT, C_GC_AU,
    RadonGeometry,
    run_radon_operators,
)

PCAWG_DISC = Path("/home/oliver/code/WEFT/data/pcawg/cohorts/discovery")
SBS2_GZ = PCAWG_DISC / "SBS2.tsv.gz"
SBS13_GZ = PCAWG_DISC / "SBS13.tsv.gz"
OUT_JSON = SCRIPT_DIR.parent / "results" / "v03_exp_radon_apobec_hairpins.json"

EXPECTED_SHA = {
    SBS2_GZ: "765ba9ed3151288ed8a6777ef07b274f5802553e0650970dc7d39be431439975",
    SBS13_GZ: "cd05cd39e86c89f587c33a61ddb7ecaae7e59c4e1422265dff61d3a74c8f267e",
}
FORBIDDEN_TOKENS = ("validation", "nonpcawg", "chr18", "chr20")
BASE_LUT = np.full(256, -1, dtype=np.int32)
BASE_LUT[ord("A")] = A
BASE_LUT[ord("C")] = C
BASE_LUT[ord("G")] = G
BASE_LUT[ord("T")] = U


def guard_and_hash() -> None:
    for p, exp in EXPECTED_SHA.items():
        s = str(p).lower()
        for tok in FORBIDDEN_TOKENS:
            if tok in s:
                raise RuntimeError(f"VAULT GUARD VIOLATION: {tok} in {p}")
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for ch in iter(lambda: f.read(1 << 20), b""):
                h.update(ch)
        if h.hexdigest() != exp:
            raise RuntimeError(f"SHA256 mismatch for {p}")


def load_31nt_cohort(gz_path: Path, max_per_grp: int = 30000, seed: int = 20261204) -> tuple[np.ndarray, np.ndarray]:
    """Load 30-nt flanks and insert central mutated 'C' at index 15 -> 31-nt ssDNA [-15..0..+15]."""
    fg_list, bg_list = [], []
    with gzip.open(gz_path, "rt") as f:
        for line in f:
            seq, grp, _ = line.rstrip("\n").split("\t")
            s31 = (seq[:15] + "C" + seq[15:]).encode("ascii")
            if grp == "1":
                fg_list.append(s31)
            else:
                bg_list.append(s31)
    rng = np.random.default_rng(seed)
    def _to_arr(lst):
        if len(lst) > max_per_grp:
            idx = np.sort(rng.choice(len(lst), size=max_per_grp, replace=False))
            lst = [lst[i] for i in idx]
        raw = np.frombuffer(b"".join(lst), dtype=np.uint8).reshape(len(lst), 31)
        return BASE_LUT[raw]
    return _to_arr(fg_list), _to_arr(bg_list)


def analyze_arm(name: str, X: np.ndarray, geom: RadonGeometry, beta: float = 1.6) -> dict:
    r = run_radon_operators(X, geom, beta=beta, mode="loo_boltzmann")
    N = X.shape[0]
    w_raw = r["w_raw"]  # (N, C, S)
    pair_codes = X[:, geom.i_mat] * 4 + X[:, geom.j_mat]  # (N, C, S)

    # Center-offset posterior p(c) averaged across active separations s
    p_c = w_raw.mean(axis=(0, 2))
    p_c = p_c / max(float(p_c.sum()), 1e-12)
    top_c_idx = np.argsort(p_c)[::-1][:6]
    top_centers = [
        {"c": int(geom.c_vals[ci]), "prob": round(float(p_c[ci]), 4)}
        for ci in top_c_idx
    ]

    # Per-separation s in {3..12} selection-free contrasts (WC, GT_vs_AC, GA_vs_CT, CG_orient)
    by_s = {}
    contrasts = {
        "WC_inv": C_WC_INV.reshape(4, 4),
        "GT_vs_AC": C_GU_AC_PURE.reshape(4, 4),
        "GA_vs_CT": C_GA_CU.reshape(4, 4),
        "CG_orient": C_CG_ORIENT.reshape(4, 4),
        "GC_vs_AU": C_GC_AU.reshape(4, 4),
    }
    for si, s_val in enumerate(geom.s_vals):
        if s_val > 12:
            continue
        cs = geom.active_c_per_s[si]
        if len(cs) < 3:
            continue
        ws = w_raw[:, cs, si]  # (N, K_c)
        wbar = ws.mean(axis=0, keepdims=True)
        pc = pair_codes[:, cs, si]  # (N, K_c)
        # Per-sequence 16-cell aligned & baseline
        P_a = np.zeros((N, 16), dtype=np.float64)
        P_b = np.zeros((N, 16), dtype=np.float64)
        P_bif = np.zeros((N, 16), dtype=np.float64)
        for b in range(16):
            ind = (pc == b)
            P_a[:, b] = np.sum(ws * ind, axis=1)
            P_b[:, b] = np.sum(wbar * ind, axis=1)
            ind_bar = np.mean(ind, axis=0, keepdims=True)
            P_bif[:, b] = P_b[:, b] + np.sum((ws - wbar) * ind_bar, axis=1)
        Ma = P_a.mean(axis=0).reshape(4, 4)
        Mb = P_b.mean(axis=0).reshape(4, 4)
        Ta, Tb = max(Ma.sum(), 1e-12), max(Mb.sum(), 1e-12)
        ra, ca = Ma.sum(1), Ma.sum(0)
        rb, cb = Mb.sum(1), Mb.sum(0)
        s_rec = {"n_active_c": int(len(cs))}
        for cname, C4 in contrasts.items():
            va = float(np.sum(C4 * (Ma - np.outer(ra, ca) / Ta)))
            vb = float(np.sum(C4 * (Mb - np.outer(rb, cb) / Tb)))
            ga = (C4 - (C4 @ ca)[:, None] / Ta - (ra @ C4)[None, :] / Ta + float(ra @ C4 @ ca) / (Ta * Ta)).ravel()
            gb = (C4 - (C4 @ cb)[:, None] / Tb - (rb @ C4)[None, :] / Tb + float(rb @ C4 @ cb) / (Tb * Tb)).ravel()
            inf = (P_a - Ma.ravel()[None, :]) @ ga - (P_bif - Mb.ravel()[None, :]) @ gb
            se = float(np.std(inf, ddof=1)) / np.sqrt(N)
            z = (va - vb) / max(se, 1e-12)
            s_rec[cname] = {"diff": round(va - vb, 5), "se": round(se, 5), "Z": round(z, 2)}
        # Also record top-c mass around canonical A3A loops c=27 ((-4,+1) 4-nt loop) & c=28 ((-3,+1) 3-nt loop)
        c_probs_s = ws.mean(axis=0)
        c_map_s = {int(geom.c_vals[c_idx]): float(c_probs_s[j]) for j, c_idx in enumerate(cs)}
        s_rec["p_c27_4nt_loop"] = round(c_map_s.get(27, 0.0), 4)
        s_rec["p_c28_3nt_loop"] = round(c_map_s.get(28, 0.0), 4)
        s_rec["p_c29_shift"] = round(c_map_s.get(29, 0.0), 4)
        by_s[f"s={int(s_val)}"] = s_rec

    return {
        "name": name,
        "N": int(N),
        "global_Z_wc_loo": round(float(r["z_wc"]), 2),
        "global_Z_gt_ac_loo": round(float(r["z_guac_pure"]), 2),
        "global_Z_ga_ct_loo": round(float(r["z_ga"]), 2),
        "global_Z_cg_orient_loo": round(float(r["z_cg_apical"]), 2),
        "top_loop_centers": top_centers,
        "by_separation": by_s,
    }


def main() -> None:
    t0 = time.time()
    guard_and_hash()
    X_s2_fg, X_s2_bg = load_31nt_cohort(SBS2_GZ, max_per_grp=30000, seed=202612041)
    X_s13_fg, X_s13_bg = load_31nt_cohort(SBS13_GZ, max_per_grp=30000, seed=202612042)
    print(f"[Loaded DEV 31-nt ssDNA] SBS2 fg={len(X_s2_fg):,} bg={len(X_s2_bg):,} | SBS13 fg={len(X_s13_fg):,} bg={len(X_s13_bg):,}", flush=True)

    # L=31, c=i+j centered around mutated C (idx 15 -> 2*15 = 30; canonical 3/4-nt loops at c=27,28,29!)
    geom = RadonGeometry(
        L=31,
        c_min=16,
        c_max=44,
        s_min=3,
        s_max=18,
        bulge_blur=1,
        markov_buf=3,
        max_stem_dist=10,
    )

    res_s2_fg = analyze_arm("SBS2_fg", X_s2_fg, geom)
    res_s2_bg = analyze_arm("SBS2_bg", X_s2_bg, geom)
    res_s13_fg = analyze_arm("SBS13_fg", X_s13_fg, geom)
    res_s13_bg = analyze_arm("SBS13_bg", X_s13_bg, geom)

    # Also compare YTCA (A3A) vs RTCA (A3B) inside SBS2_fg (pos -2 is idx 13; C=1, T=3 => Y; A=0, G=2 => R)
    is_tca_s2 = (X_s2_fg[:, 14] == U) & (X_s2_fg[:, 16] == A)
    m_ytca = is_tca_s2 & ((X_s2_fg[:, 13] == C) | (X_s2_fg[:, 13] == U))
    m_rtca = is_tca_s2 & ((X_s2_fg[:, 13] == A) | (X_s2_fg[:, 13] == G))
    res_ytca = analyze_arm("SBS2_YTCA_A3A", X_s2_fg[m_ytca], geom)
    res_rtca = analyze_arm("SBS2_RTCA_A3B", X_s2_fg[m_rtca], geom)

    # Direct SBS2_fg vs SBS13_fg diff Z per separation on WC_inv, GT_vs_AC, GA_vs_CT, CG_orient
    sbs2_vs_sbs13_diff = {}
    for sk in res_s2_fg["by_separation"]:
        d_s = {}
        for cn in ("WC_inv", "GT_vs_AC", "GA_vs_CT", "CG_orient"):
            a = res_s2_fg["by_separation"][sk][cn]
            b = res_s13_fg["by_separation"][sk][cn]
            se_d = float(np.sqrt(a["se"] ** 2 + b["se"] ** 2))
            z_d = (a["diff"] - b["diff"]) / max(se_d, 1e-12)
            d_s[cn] = {"diff_s2_minus_s13": round(a["diff"] - b["diff"], 5), "Z_s2_minus_s13": round(z_d, 2)}
        sbs2_vs_sbs13_diff[sk] = d_s

    # Also run markov_buf=1 (short 3-5 bp APOBEC3A ssDNA stems are masked out by markov_buf=3!)
    # and report fg-minus-bg (canceling human genomic background!)
    geom_b1 = RadonGeometry(
        L=31, c_min=20, c_max=38, s_min=3, s_max=16, bulge_blur=1, markov_buf=1, max_stem_dist=8,
    )
    b1_s2_fg = analyze_arm("SBS2_fg_mb1", X_s2_fg, geom_b1)
    b1_s2_bg = analyze_arm("SBS2_bg_mb1", X_s2_bg, geom_b1)
    b1_s13_fg = analyze_arm("SBS13_fg_mb1", X_s13_fg, geom_b1)
    b1_s13_bg = analyze_arm("SBS13_bg_mb1", X_s13_bg, geom_b1)
    b1_ytca = analyze_arm("SBS2_YTCA_mb1", X_s2_fg[m_ytca], geom_b1)
    b1_rtca = analyze_arm("SBS2_RTCA_mb1", X_s2_fg[m_rtca], geom_b1)

    out = {
        "status": "EXPLORATORY_POST_AUDIT_2_DEV_ONLY",
        "split_seal": "PCAWG discovery (DEV) ONLY; VAL_DEV and VAULT_FINAL untouched.",
        "geometry": {"L": 31, "c_min": 16, "c_max": 44, "s_min": 3, "s_max": 18, "bulge_blur": 1, "markov_buf": 3, "beta": 1.6},
        "runtime_sec": round(time.time() - t0, 2),
        "arms": {
            "SBS2_fg": res_s2_fg,
            "SBS2_bg": res_s2_bg,
            "SBS13_fg": res_s13_fg,
            "SBS13_bg": res_s13_bg,
            "SBS2_YTCA_A3A": res_ytca,
            "SBS2_RTCA_A3B": res_rtca,
        },
        "SBS2_fg_minus_SBS13_fg_by_s": sbs2_vs_sbs13_diff,
        "short_stem_mb1_arms": {
            "SBS2_fg": b1_s2_fg,
            "SBS2_bg": b1_s2_bg,
            "SBS13_fg": b1_s13_fg,
            "SBS13_bg": b1_s13_bg,
            "SBS2_YTCA_A3A": b1_ytca,
            "SBS2_RTCA_A3B": b1_rtca,
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    print("\n=== EXPLORATORY LOO-RADON (s_min=3, markov_buf=3, bulge_blur=1) ON PCAWG DEV SBS2 vs SBS13 ===")
    for nm, arm in out["arms"].items():
        print(f"  {nm:14s} (N={arm['N']:5d}) | Z_WC={arm['global_Z_wc_loo']:+6.2f} | Z_GT/AC={arm['global_Z_gt_ac_loo']:+6.2f} | Z_GA/CT={arm['global_Z_ga_ct_loo']:+6.2f} | Z_CGori={arm['global_Z_cg_orient_loo']:+6.2f} | top_c={arm['top_loop_centers'][:3]}")
    print("\n=== SHORT-STEM LOO-RADON (s_min=3, markov_buf=1, bulge_blur=1) ===")
    for nm, arm in out["short_stem_mb1_arms"].items():
        print(f"  {nm:14s} (N={arm['N']:5d}) | Z_WC={arm['global_Z_wc_loo']:+6.2f} | Z_GT/AC={arm['global_Z_gt_ac_loo']:+6.2f} | Z_GA/CT={arm['global_Z_ga_ct_loo']:+6.2f} | Z_CGori={arm['global_Z_cg_orient_loo']:+6.2f} | top_c={arm['top_loop_centers'][:3]}")
    print("\n--- Short-stem mb=1 Per-Separation s=3..8 (fg - bg WC_inv diff Z) ---")
    for sk in ("s=3", "s=4", "s=5", "s=6", "s=7", "s=8"):
        s2f, s2b = b1_s2_fg["by_separation"][sk], b1_s2_bg["by_separation"][sk]
        s13f, s13b = b1_s13_fg["by_separation"][sk], b1_s13_bg["by_separation"][sk]
        z_s2_fgbg = (s2f["WC_inv"]["diff"] - s2b["WC_inv"]["diff"]) / max(np.sqrt(s2f["WC_inv"]["se"]**2 + s2b["WC_inv"]["se"]**2), 1e-12)
        z_s13_fgbg = (s13f["WC_inv"]["diff"] - s13b["WC_inv"]["diff"]) / max(np.sqrt(s13f["WC_inv"]["se"]**2 + s13b["WC_inv"]["se"]**2), 1e-12)
        z_dd = ((s2f["WC_inv"]["diff"] - s2b["WC_inv"]["diff"]) - (s13f["WC_inv"]["diff"] - s13b["WC_inv"]["diff"])) / max(np.sqrt(s2f["WC_inv"]["se"]**2 + s2b["WC_inv"]["se"]**2 + s13f["WC_inv"]["se"]**2 + s13b["WC_inv"]["se"]**2), 1e-12)
        print(f"  {sk:3s} | WC (fg-bg) Z: SBS2={z_s2_fgbg:+6.2f}, SBS13={z_s13_fgbg:+6.2f}, dd(S2-S13)={z_dd:+5.2f} | GA/CT Z: S2={s2f['GA_vs_CT']['Z']:+5.2f} (bg={s2b['GA_vs_CT']['Z']:+5.2f}), S13={s13f['GA_vs_CT']['Z']:+5.2f}")
    print("\n--- Per-Separation s=3..8 (SBS2_fg vs SBS13_fg vs SBS2_bg) ---")
    for sk in ("s=3", "s=4", "s=5", "s=6", "s=7", "s=8"):
        s2 = res_s2_fg["by_separation"][sk]
        s13 = res_s13_fg["by_separation"][sk]
        bg = res_s2_bg["by_separation"][sk]
        df = sbs2_vs_sbs13_diff[sk]
        print(f"  {sk:3s} | WC Z: S2={s2['WC_inv']['Z']:+6.2f}, S13={s13['WC_inv']['Z']:+6.2f}, bg={bg['WC_inv']['Z']:+5.2f} (S2-S13 Z={df['WC_inv']['Z_s2_minus_s13']:+5.2f}) | GA/CT Z: S2={s2['GA_vs_CT']['Z']:+5.2f}, S13={s13['GA_vs_CT']['Z']:+5.2f} | CGori Z: S2={s2['CG_orient']['Z']:+5.2f}, S13={s13['CG_orient']['Z']:+5.2f} | p(c=27/28) S2={s2['p_c27_4nt_loop']:.3f}/{s2['p_c28_3nt_loop']:.3f} vs S13={s13['p_c27_4nt_loop']:.3f}/{s13['p_c28_3nt_loop']:.3f}")
    print(f"\n[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)


if __name__ == "__main__":
    main()

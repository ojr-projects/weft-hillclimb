#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) v0.2 — E. coli Antibiotic DEV Expansion (GSE86536 CHL/LZD + GSE61619 ERY/TEL).

STRICT VAULT GOVERNANCE (workspaces/05_weft_ribo/splits/SPLIT_PROTOCOL.md):
  - Deterministic gene-level SHA256 hash on E. coli MG1655 locus_tag (b0001..):
      if ribo_gene_split(locus_tag) != "DEV": continue
  - VAL_DEV and VAULT_FINAL remain logically sealed by first-line parser guard.

Tests Fatal-Flaw Fences #1 (Order-1+Adj Saturation) & #3 (MNase +-1..2 nt Frame Uncertainty):
  1. Auto-calibrates A-site offset delta* on DEV START/STOP metagene profiles and measures
     bacterial MNase 3-nt periodicity vs yeast RNase I (89.5%).
  2. Explicit MNase Frame-Uncertainty Sensitivity Check (delta* + {-2, -1, 0, +1, +2} nt vs
     3-nt codon-summed footprint window).
  3. Runs v0.2 Exit-Tunnel Biophysical Harmonic (16-df O2 + 64-df O3) + 1-df B^perp SKAT on:
       - GSE86536 Chloramphenicol (CHL vs No_ab) — PTC peptidyl-transfer antibiotic
       - GSE86536 Linezolid (LZD vs No_ab)       — PTC oxazolidinone
       - GSE61619 Erythromycin (ERY vs None)     — Exit-tunnel macrolide (R/K-x-R/K)
       - GSE61619 Telithromycin (TEL vs None)    — Exit-tunnel ketolide
  4. Strictly Held-Out Unseen-Gene 5-Fold CV dLL Ablation (inside DEV ORFs) comparing:
       O1 vs O1+iXnosAdj vs v0.2 (Harmonic + B^perp) NonAdj & Order-3 Tripeptides!

Writes:
  workspaces/05_weft_ribo/results/v02_ribo_ecoli_antibiotics_dev.json
"""

from __future__ import annotations

import gzip
import json
import re
import sys
import tarfile
import time
from itertools import combinations
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.special import expit

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import (  # noqa: E402
    AA_20, CODON_TO_AA, CODON_TO_IDX,
    encode_order1_design,
    estimate_qb_weights,
    fit_cond_binomial_with_gene_fe,
)
from ribo_v01_gateB_yeast_dev import (  # noqa: E402
    RC_MAP, REPO_ROOT, RESULTS_DIR, SCRATCH_DIR,
    ribo_gene_split,
)
from ribo_v02_harmonic_skat_gate import (  # noqa: E402
    engine_sha256,
    eval_harmonic_pair_design,
    eval_harmonic_triad_design,
    fit_site_harmonic_tables,
    scan_o2_harmonic_skat,
    test_o3_triad_harmonic_skat,
)

ECOLI_FASTA_GZ = SCRATCH_DIR / "ecoli_u00096_2.fna.gz"
ECOLI_FT_GZ = SCRATCH_DIR / "ecoli_u00096_2.ft.gz"
TAR_86536 = SCRATCH_DIR / "GSE86536_RAW.tar"
TAR_61619 = SCRATCH_DIR / "GSE61619_RAW.tar"


def load_ecoli_genome() -> str:
    chunks = []
    with gzip.open(ECOLI_FASTA_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                chunks.append(line.strip().upper())
    return "".join(chunks)


def load_ecoli_dev_orfs(genome: str) -> Tuple[List[Dict], Dict[str, int]]:
    """Parse E. coli MG1655 U00096.2 CDS ORFs from NCBI feature table with MANDATORY FIRST-LINE DEV VAULT GUARD!"""
    # Step 1: Parse (start, end, strand) -> locus_tag from 'gene' records, and collect exact 'CDS' spans
    gene_span_to_lt: Dict[Tuple[int, int, str], str] = {}
    cds_spans: List[Tuple[int, int, str]] = []

    cur_feat = None
    cur_span = None
    cur_multi = False
    with gzip.open(ECOLI_FT_GZ, "rt", encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if not line or line.startswith(">"):
                continue
            if not line.startswith("\t"):
                parts = line.split("\t")
                if len(parts) >= 3 and parts[0].isdigit() and parts[1].isdigit():
                    a, b = int(parts[0]), int(parts[1])
                    strand = "+" if a <= b else "-"
                    s1, e1 = (a, b) if a <= b else (b, a)
                    cur_feat = parts[2].strip()
                    cur_span = (s1, e1, strand)
                    cur_multi = False
                    if cur_feat == "CDS":
                        cds_spans.append(cur_span)
                elif len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
                    # Multi-interval feature (e.g., frameshift/programmed): mark & skip
                    cur_multi = True
                else:
                    cur_feat = None
                    cur_span = None
            else:
                if cur_feat == "gene" and cur_span is not None and not cur_multi:
                    toks = line.strip().split("\t")
                    if len(toks) >= 2 and toks[0] == "locus_tag":
                        gene_span_to_lt[cur_span] = toks[1].strip()

    counts = {"total_cds": 0, "dev_checked": 0, "sealed_skipped": 0, "dev_valid": 0}
    orfs: List[Dict] = []
    seen = set()
    g_len = len(genome)

    for span in cds_spans:
        orf_id = gene_span_to_lt.get(span)
        if not orf_id or orf_id in seen:
            continue
        seen.add(orf_id)
        counts["total_cds"] += 1

        # MANDATORY FIRST-LINE PARSER VAULT GUARD (SPLIT_PROTOCOL.md):
        if ribo_gene_split(orf_id) != "DEV":
            counts["sealed_skipped"] += 1
            continue

        counts["dev_checked"] += 1
        s1, e1, strand = span
        seq_len = e1 - s1 + 1
        if seq_len < 180 or seq_len % 3 != 0 or s1 < 60 or e1 + 60 > g_len:
            continue
        raw = genome[s1 - 1: e1]
        cds = raw if strand == "+" else raw.translate(RC_MAP)[::-1]
        if cds[:3] not in ("ATG", "GTG", "TTG") or cds[-3:] not in ("TAA", "TAG", "TGA"):
            continue
        n_cod = len(cds) // 3 - 1
        cod_idx = np.empty(n_cod, dtype=np.int32)
        ok = True
        for k in range(n_cod):
            idx = CODON_TO_IDX.get(cds[3 * k: 3 * k + 3], -1)
            if idx < 0:
                ok = False
                break
            cod_idx[k] = idx
        if not ok:
            continue
        counts["dev_valid"] += 1
        orfs.append({
            "orf_id": orf_id, "s1": s1, "e1": e1, "strand": strand,
            "n_codons": n_cod, "codons": cod_idx,
        })
    return orfs, counts


def load_ecoli_varstep_wig(tf: tarfile.TarFile, member_name: str, g_len: int) -> Tuple[np.ndarray, float]:
    """Load variableStep 1-bp gzipped wig and recover true 1-read-scaled counts.

    Handles both:
      - Exact integer-count RPM tracks (e.g., GSE86536): smallest distinct values satisfy v2 / v1 == 2.0,
        so q_1read = v1 and counts = rint(arr / q_1read).
      - Center-weighted fractional RPM tracks (e.g., GSE61619): each read of trimmed width m <= M
        deposits q_1read / m per bp, so v1 = q_1read / M and v2 = q_1read / (M - 1) (ratio < 1.25),
        giving exact q_1read = (v1 * v2) / (v2 - v1) and fractional read counts arr / q_1read
        (preventing M-fold = 21x pseudo-count inflation!).
    """
    member = tf.getmember(member_name)
    arr = np.zeros(g_len, dtype=np.float64)
    with gzip.open(tf.extractfile(member), "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line[0] in ("t", "v", "f", "#"):
                continue
            p_str, v_str = line.split()
            pos0 = int(p_str) - 1
            val = abs(float(v_str))
            if 0 <= pos0 < g_len and val > 0.0:
                arr[pos0] = val
    pos_vals = arr[arr > 0.0]
    if pos_vals.size == 0:
        return np.zeros(g_len, dtype=np.float64), 1.0
    v1 = float(np.min(pos_vals))
    above_v1 = pos_vals[pos_vals > v1 * (1.0 + 1e-4)]
    if above_v1.size > 0:
        v2 = float(np.min(above_v1))
        if (v2 / v1) < 1.25:
            # Center-weighted fractional track: exact 1-read quantum from 1/v1 - 1/v2 = 1/q_1read
            q_1read = (v1 * v2) / (v2 - v1)
            return (arr / q_1read).astype(np.float64), float(q_1read)
    # Exact integer-count track
    cnts = np.rint(arr / v1).astype(np.float64)
    return cnts, float(v1)


def calibrate_ecoli_asite(dev_orfs: List[Dict], fwd: np.ndarray, rev: np.ndarray) -> Dict:
    """Calibrate A-site offset on E. coli DEV ORFs using START/STOP metagene cliffs + 3-nt periodicity."""
    # Search delta in [-20..+25] nt around codon start (pos 0 of codon)
    win = np.arange(-24, 31)
    start_prof = np.zeros(len(win), dtype=np.float64)
    stop_prof = np.zeros(len(win), dtype=np.float64)
    frame_tot = np.zeros(3, dtype=np.float64)

    for o in dev_orfs:
        s0 = o["s1"] - 1
        e0 = o["e1"] - 1
        strand = o["strand"]
        arr = fwd if strand == "+" else rev
        # Normalize each gene by its interior mean so top genes don't distort metagene
        if strand == "+":
            interior = arr[s0 + 30: e0 - 30]
        else:
            interior = arr[e0 - 30: s0 + 30: -1]
        g_mean = float(np.mean(interior))
        if g_mean <= 0.5:
            continue
        inv_m = 1.0 / g_mean
        if strand == "+":
            start_prof += arr[s0 + win] * inv_m
            stop_prof += arr[(e0 - 2) + win] * inv_m
            frame_tot[0] += interior[0::3].sum() * inv_m
            frame_tot[1] += interior[1::3].sum() * inv_m
            frame_tot[2] += interior[2::3].sum() * inv_m
        else:
            start_prof += arr[e0 - win] * inv_m
            stop_prof += arr[(s0 + 2) - win] * inv_m
            frame_tot[0] += interior[0::3].sum() * inv_m
            frame_tot[1] += interior[1::3].sum() * inv_m
            frame_tot[2] += interior[2::3].sum() * inv_m

    # Find STOP cliff: largest positive peak in stop_prof where signal drops sharply right after
    # For 3'-end mapped bacterial Ribo-seq (GSE86536), A-site is ~11-15 nt upstream of 3'-end -> delta in [+10..+18]
    # For center-weighted (GSE61619), delta is ~0..+3 nt!
    best_delta = 0
    best_score = -1e18
    for idx, d in enumerate(win):
        if -5 <= d <= 20:
            # Drop from [d-2..d+2] to [d+4..d+10]
            pre = float(np.mean(stop_prof[max(0, idx - 2): min(len(win), idx + 3)]))
            post = float(np.mean(stop_prof[min(len(win) - 1, idx + 4): min(len(win), idx + 10)]))
            sc = pre - 1.5 * post
            if sc > best_score:
                best_score = sc
                best_delta = int(d)

    # Also check peak near STOP cliff
    peak_idx = int(np.argmax(stop_prof[(win >= -5) & (win <= 20)]))
    stop_peak_nt = int(win[(win >= -5) & (win <= 20)][peak_idx])
    per = float(np.max(frame_tot) / max(np.sum(frame_tot), 1e-12))
    return {
        "calibrated_delta_nt": int(stop_peak_nt),
        "cliff_delta_nt": int(best_delta),
        "frame_periodicity": round(per, 4),
        "dominant_frame": int(np.argmax(frame_tot)),
    }


def extract_ecoli_dataset(
    dev_orfs: List[Dict],
    t_fwd: np.ndarray, t_rev: np.ndarray,
    c_fwd: np.ndarray, c_rev: np.ndarray,
    delta_nt: int,
    sum_3nt: bool = True,
    min_tot_reads: float = 15.0,
) -> Dict:
    """Extract codon -6..0 windows + paired (treat, ctrl) counts on DEV E. coli ORFs.
    When `sum_3nt=True`, sums the 3 nt of each codon window [pos, pos+1, pos+2] to absorb MNase +-1 nt fuzziness!
    """
    X_list, gid_list, kt_list, kc_list = [], [], [], []
    g_reads = []
    g_idx = 0

    for o in dev_orfs:
        s0 = o["s1"] - 1
        e0 = o["e1"] - 1
        strand = o["strand"]
        n_cod = o["n_codons"]
        cod = o["codons"]
        tf = t_fwd if strand == "+" else t_rev
        cf = c_fwd if strand == "+" else c_rev

        # Exclude first 10 and last 10 codons (initiation / termination ramps)
        ks = np.arange(10, n_cod - 10, dtype=np.int32)
        if len(ks) < 10:
            continue
        if strand == "+":
            pos = s0 + 3 * ks + delta_nt
            if sum_3nt:
                kt = tf[pos] + tf[pos + 1] + tf[pos + 2]
                kc = cf[pos] + cf[pos + 1] + cf[pos + 2]
            else:
                kt = tf[pos]
                kc = cf[pos]
        else:
            pos = e0 - 3 * ks - delta_nt
            if sum_3nt:
                kt = tf[pos] + tf[pos - 1] + tf[pos - 2]
                kc = cf[pos] + cf[pos - 1] + cf[pos - 2]
            else:
                kt = tf[pos]
                kc = cf[pos]

        nt = kt + kc
        keep = nt >= min_tot_reads
        if int(keep.sum()) < 5:
            continue

        ks_k = ks[keep]
        W = np.stack([cod[ks_k - 6 + off] for off in range(7)], axis=1)
        X_list.append(W)
        gid_list.append(np.full(len(ks_k), g_idx, dtype=np.int32))
        kt_list.append(kt[keep])
        kc_list.append(kc[keep])
        g_reads.append(float(nt[keep].sum()))
        g_idx += 1

    X = np.vstack(X_list)
    gid = np.concatenate(gid_list)
    kt = np.concatenate(kt_list)
    kc = np.concatenate(kc_list)
    nt = kt + kc
    g_reads_arr = np.sort(np.array(g_reads))[::-1]
    top50 = float(g_reads_arr[:50].sum() / max(g_reads_arr.sum(), 1.0))
    return {
        "X": X, "gene_id": gid, "n_genes": g_idx,
        "kt": kt, "kc": kc, "nt": nt,
        "top50_gene_read_share": round(top50, 4),
    }


def eval_ecoli_5fold_cv(ds: Dict) -> Dict:
    """5-fold unseen-gene CV dLL ablation (inside DEV E. coli ORFs):
    O1 vs O1+iXnosAdj vs v0.2 (Adj + NonAdj Harmonic + NonAdj B^perp + O3 Harmonic + O3 B^perp)."""
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    kt, nt = ds["kt"], ds["nt"]
    y_rate = kt / np.maximum(nt, 1.0)
    Xa = CODON_TO_AA[X]

    adj_aa_specs = [(Xa[:, 5] * 20 + Xa[:, 6], 400, 20), (Xa[:, 4] * 20 + Xa[:, 5], 400, 20)]
    adj_syn_specs = [(X[:, 5] * 61 + X[:, 6], 3721, 15), (X[:, 4] * 61 + X[:, 5], 3721, 15)]
    nonadj_pairs = [(i, j) for i, j in combinations(range(7), 2) if (i, j) not in ((5, 6), (4, 5))]
    nonadj_aa_specs = [(Xa[:, i] * 20 + Xa[:, j], 400, 20) for i, j in nonadj_pairs]
    tri_aa_specs = [(Xa[:, 4] * 400 + Xa[:, 5] * 20 + Xa[:, 6], 8000, 15)]

    rng = np.random.default_rng(202611)
    g_perm = rng.permutation(ng)
    g_fold = np.zeros(ng, dtype=np.int32)
    for idx, g in enumerate(g_perm):
        g_fold[g] = idx % 5
    site_fold = g_fold[gid]

    rows = []
    for f in range(5):
        tr = site_fold != f
        te = site_fold == f

        def remap(mask: np.ndarray) -> Tuple[np.ndarray, int]:
            u = np.unique(gid[mask])
            mp = {int(g): i for i, g in enumerate(u)}
            return np.array([mp[int(g)] for g in gid[mask]], dtype=np.int32), len(u)

        gid_tr, ng_tr = remap(tr)
        gid_te, ng_te = remap(te)

        Z1 = encode_order1_design(X, mode="codon", tr_mask=tr)
        m_init = fit_cond_binomial_with_gene_fe(Z1[tr], kt[tr], nt[tr], gid_tr, ng_tr, np.minimum(nt[tr], 25.0), ridge=20.0, max_iter=6)
        w_tr, rho_hat = estimate_qb_weights(kt[tr], nt[tr], m_init["p"])
        w_te = nt[te] / (1.0 + rho_hat * np.maximum(nt[te] - 1.0, 0.0))
        tbl_tr = fit_site_harmonic_tables(Xa[tr], weights=w_tr)

        def screen(specs: List[Tuple], r_vec: np.ndarray, z_thr: float, eb_lam: float, max_cols: int = 60) -> Tuple[np.ndarray, np.ndarray]:
            r_sq = r_vec * r_vec
            r_sum = float(np.sum(r_vec))
            n_tr = int(np.sum(tr))
            cands = []
            for code_arr, K, min_cnt in specs:
                c_tr = code_arr[tr]
                cnt = np.bincount(c_tr, minlength=K)
                s1 = np.bincount(c_tr, weights=r_vec, minlength=K)
                s2 = np.bincount(c_tr, weights=r_sq, minlength=K)
                mu = cnt / float(n_tr)
                num = s1 - mu * r_sum
                z_pre = np.abs(num) / np.sqrt(np.maximum(s2, 1e-12))
                for cid in np.flatnonzero((cnt >= min_cnt) & (z_pre >= 2.2)):
                    ind_tr = (c_tr == cid).astype(np.float64) - mu[cid]
                    gs = np.bincount(gid_tr, weights=ind_tr * r_vec, minlength=ng_tr)
                    z_g = float(np.sum(gs) / np.sqrt(max(float(np.sum(gs * gs)), 1e-12)))
                    if abs(z_g) >= z_thr:
                        cands.append((abs(z_g), code_arr, int(cid), float(mu[cid])))
            cands.sort(key=lambda x: -x[0])
            kept = cands[:max_cols]
            if not kept:
                return np.empty((n_tr, 0)), np.empty((int(np.sum(te)), 0))
            tr_c, te_c = [], []
            for az, carr, cid, mu_c in kept:
                eff_lam = eb_lam / max(az * az - z_thr * z_thr + 1.0, 1.0)
                sc = 1.0 / np.sqrt(max(eff_lam, 3.0))
                tr_c.append(((carr[tr] == cid).astype(np.float64) - mu_c) * sc)
                te_c.append(((carr[te] == cid).astype(np.float64) - mu_c) * sc)
            return np.column_stack(tr_c), np.column_stack(te_c)

        def build_dense_adj(scale: float = 1.0 / np.sqrt(55.0)) -> Tuple[np.ndarray, np.ndarray]:
            tr_l, te_l = [], []
            for i, j in [(5, 6), (4, 5)]:
                codes = Xa[:, i] * 20 + Xa[:, j]
                cnt = np.bincount(codes[tr], minlength=400)
                act = np.flatnonzero(cnt >= 15)
                if len(act) > 1:
                    ref_c = act[np.argmax(cnt[act])]
                    act = act[act != ref_c]
                    mu = cnt[act] / float(np.sum(tr))
                    remap_c = np.full(400, -1, dtype=np.int32)
                    remap_c[act] = np.arange(len(act), dtype=np.int32)
                    D_tr = np.zeros((int(np.sum(tr)), len(act)))
                    it = remap_c[codes[tr]]; mt = it >= 0
                    D_tr[np.flatnonzero(mt), it[mt]] = 1.0
                    D_tr = (D_tr - mu[None, :]) * scale
                    D_te = np.zeros((int(np.sum(te)), len(act)))
                    ie = remap_c[codes[te]]; me = ie >= 0
                    D_te[np.flatnonzero(me), ie[me]] = 1.0
                    D_te = (D_te - mu[None, :]) * scale
                    tr_l.append(D_tr); te_l.append(D_te)
            return np.hstack(tr_l), np.hstack(te_l)

        def fit_eval(tr_p: List[np.ndarray], te_p: List[np.ndarray]) -> Tuple[float, np.ndarray]:
            Z_tr, Z_te = np.hstack(tr_p), np.hstack(te_p)
            m = fit_cond_binomial_with_gene_fe(Z_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, ridge=1.0, max_iter=10)
            off = Z_te @ m["beta"]
            a_te = np.zeros(ng_te, dtype=np.float64)
            for _ in range(8):
                p = expit(np.clip(a_te[gid_te] + off, -12.0, 12.0))
                v = w_te * np.maximum(p * (1.0 - p), 1e-5)
                r = w_te * (y_rate[te] - p)
                a_te += np.clip(
                    np.bincount(gid_te, weights=r, minlength=ng_te) / np.maximum(np.bincount(gid_te, weights=v, minlength=ng_te) + 1e-4, 1e-12),
                    -2.0, 2.0,
                )
            p = np.clip(expit(np.clip(a_te[gid_te] + off, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
            return float(np.sum(w_te * (y_rate[te] * np.log(p) + (1.0 - y_rate[te]) * np.log(1.0 - p)))), w_tr * (y_rate[tr] - m["p"])

        base_tr, base_te = Z1[tr] / np.sqrt(40.0), Z1[te] / np.sqrt(40.0)
        ll_o1, r_o1 = fit_eval([base_tr], [base_te])

        ix_tr, ix_te = build_dense_adj()
        _, r_ix = fit_eval([base_tr, ix_tr], [base_te, ix_te])
        ixs_tr, ixs_te = screen(adj_syn_specs, r_ix, 3.3, 30.0)
        ll_ixnos, _ = fit_eval([base_tr, ix_tr, ixs_tr], [base_te, ix_te, ixs_te])

        # v0.2 Harmonic + B^perp
        h_adj_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        h_adj_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        _, r_ha = fit_eval([base_tr, h_adj_tr], [base_te, h_adj_te])
        spa_tr, spa_te = screen(adj_aa_specs + adj_syn_specs, r_ha, 3.3, 30.0)
        ll_v2_adj, _ = fit_eval([base_tr, h_adj_tr, spa_tr], [base_te, h_adj_te, spa_te])

        h_na_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        h_na_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        ll_v2_na_h, r_nah = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr], [base_te, h_adj_te, spa_te, h_na_te])

        spn_tr, spn_te = screen(nonadj_aa_specs, r_nah, 3.5, 35.0)
        ll_v2_o2, r_o2 = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te])

        h3_tr = eval_harmonic_triad_design(Xa[tr], tbl_tr, 4, 5, 6) / np.sqrt(140.0)
        h3_te = eval_harmonic_triad_design(Xa[te], tbl_tr, 4, 5, 6) / np.sqrt(140.0)
        ll_v2_o3h, r_o3h = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te, h3_te])

        sp3_tr, sp3_te = screen(tri_aa_specs, r_o3h, 3.3, 30.0)
        ll_v2_full, _ = fit_eval([base_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr, h3_tr, sp3_tr], [base_te, h_adj_te, spa_te, h_na_te, spn_te, h3_te, sp3_te])

        rows.append({
            "fold": f,
            "dLL_ixnos_vs_o1": round(ll_ixnos - ll_o1, 2),
            "dLL_v2adj_vs_o1": round(ll_v2_adj - ll_o1, 2),
            "dLL_v2_naharm_vs_adj": round(ll_v2_na_h - ll_v2_adj, 2),
            "dLL_v2_nabperp_vs_naharm": round(ll_v2_o2 - ll_v2_na_h, 2),
            "dLL_v2_o3harm_vs_o2": round(ll_v2_o3h - ll_v2_o2, 2),
            "dLL_v2_o3bperp_vs_o3harm": round(ll_v2_full - ll_v2_o3h, 2),
            "dLL_v2_full_vs_o1": round(ll_v2_full - ll_o1, 2),
            "dLL_v2_full_vs_ixnos": round(ll_v2_full - ll_ixnos, 2),
        })

    keys = [k for k in rows[0].keys() if k != "fold"]
    summary = {f"total_{k}": round(sum(r[k] for r in rows), 2) for k in keys}
    summary["folds_v2_beats_ixnos"] = sum(1 for r in rows if r["dLL_v2_full_vs_ixnos"] > 0)
    summary["folds_o3_total_pos"] = sum(1 for r in rows if (r["dLL_v2_o3harm_vs_o2"] + r["dLL_v2_o3bperp_vs_o3harm"]) > 0)
    return {"folds": rows, "summary": summary}


def run_drug_analysis(
    name: str,
    dev_orfs: List[Dict],
    t_fwd: np.ndarray, t_rev: np.ndarray,
    c_fwd: np.ndarray, c_rev: np.ndarray,
    delta_nt: int,
    run_mnase_shift_check: bool = False,
) -> Dict:
    print(f"\n=== [{name}] Extracting DEV Sites (delta={delta_nt:+d} nt, 3-nt codon sum) ===", flush=True)
    ds = extract_ecoli_dataset(dev_orfs, t_fwd, t_rev, c_fwd, c_rev, delta_nt, sum_3nt=True, min_tot_reads=15.0)
    print(f"  N={len(ds['X']):,} DEV sites across {ds['n_genes']:,} genes (top-50 share={ds['top50_gene_read_share']*100:.1f}%)", flush=True)

    o2 = scan_o2_harmonic_skat(
        ds["X"], ds["kt"], ds["nt"], ds["gene_id"], ds["n_genes"],
        ds["gene_id"], ds["n_genes"], use_qb_cap=True, gene_clustered_boot=True,
        n_boot=300, min_cell_n=15, seed=301,
    )
    o2_top = []
    for idx in np.argsort(-o2["t_harm"])[:6]:
        i, j = o2["pairs"][idx]
        spikes = [f"{AA_20[c // 20]}-{AA_20[c % 20]}({zs:+.1f})" for c, zs, _ in o2["top_cells_all"][idx][:3]]
        o2_top.append({
            "pair": f"({i-6},{j-6})",
            "t_harm_16df": round(float(o2["t_harm"][idx]), 2),
            "p_fwer_harm": round(float(o2["p_fwer_harm"][idx]), 4),
            "t_skat_1df": round(float(o2["t_skat"][idx]), 2),
            "p_fwer_skat": round(float(o2["p_fwer_skat"][idx]), 4),
            "top_bperp_spikes": spikes,
        })
    print(f"  [{name} O2] rho={o2['rho_hat']:.4f} | Harm16 sig={int(np.sum(o2['p_fwer_harm']<=0.05))}/21 | SKAT1 sig={int(np.sum(o2['p_fwer_skat']<=0.05))}/21", flush=True)
    for r in o2_top[:4]:
        print(f"    {r['pair']:7s}: Harm16={r['t_harm_16df']:6.1f} (p={r['p_fwer_harm']:.4f}) | SKAT1={r['t_skat_1df']:7.1f} (p={r['p_fwer_skat']:.4f}) | {r['top_bperp_spikes']}", flush=True)

    o3 = test_o3_triad_harmonic_skat(
        ds["X"], ds["kt"], ds["nt"], ds["gene_id"], ds["n_genes"],
        ds["gene_id"], ds["n_genes"], triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
        n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=302,
    )
    print(
        f"  [{name} O3 (-2,-1,0)] Harm64={o3['t_harm_64df']:.1f} (p={o3['p_harm_64df']:.4f}) | "
        f"SKAT1={o3['t_skat_1df']:.1f} (p={o3['p_skat_1df']:.4f}) | top={o3['top_bperp_tripeptides'][:5]}",
        flush=True,
    )

    cv = eval_ecoli_5fold_cv(ds)
    print(f"  [{name} 5-Fold CV] {cv['summary']}", flush=True)

    mnase_check = None
    if run_mnase_shift_check:
        # Fatal-Flaw Fence #3: sensitivity across delta + {-2, -1, 0, +1, +2} nt (1-nt exact vs 3-nt summed!)
        mnase_check = {}
        for shift in (-2, -1, 0, 1, 2):
            ds_s = extract_ecoli_dataset(dev_orfs, t_fwd, t_rev, c_fwd, c_rev, delta_nt + shift, sum_3nt=False, min_tot_reads=10.0)
            o2_s = scan_o2_harmonic_skat(
                ds_s["X"], ds_s["kt"], ds_s["nt"], ds_s["gene_id"], ds_s["n_genes"],
                ds_s["gene_id"], ds_s["n_genes"], use_qb_cap=True, gene_clustered_boot=True,
                n_boot=200, min_cell_n=15, seed=400 + shift,
            )
            top_idx = int(np.argmax(o2_s["t_harm"]))
            pi, pj = o2_s["pairs"][top_idx]
            mnase_check[f"shift_{shift:+d}nt"] = {
                "n_sites": int(len(ds_s["X"])),
                "n_sig_harm16": int(np.sum(o2_s["p_fwer_harm"] <= 0.05)),
                "top_pair": f"({pi-6},{pj-6})",
                "top_harm16": round(float(o2_s["t_harm"][top_idx]), 1),
            }
        print(f"  [{name} MNase +-2nt Sensitivity] {mnase_check}", flush=True)

    return {
        "n_dev_sites": int(len(ds["X"])),
        "n_dev_genes": int(ds["n_genes"]),
        "top50_gene_read_share": ds["top50_gene_read_share"],
        "o2_scan": {
            "rho_hat": round(o2["rho_hat"], 4),
            "n_sig_harm16": int(np.sum(o2["p_fwer_harm"] <= 0.05)),
            "n_sig_skat1": int(np.sum(o2["p_fwer_skat"] <= 0.05)),
            "top_pairs": o2_top,
        },
        "o3_epa": o3,
        "cv_5fold": cv,
        "mnase_shift_sensitivity": mnase_check,
    }


def main() -> None:
    t0 = time.time()
    print("=== 1. Loading E. coli MG1655 Genome & DEV-Only ORFs (FIRST-LINE VAULT GUARD!) ===", flush=True)
    genome = load_ecoli_genome()
    dev_orfs, orf_counts = load_ecoli_dev_orfs(genome)
    g_len = len(genome)
    print(f"  Genome len={g_len:,} bp | ORF counts={orf_counts}", flush=True)

    # GSE86536 (CHL, LZD, No_antibiotic)
    print("\n=== 2. Loading GSE86536 (CHL, LZD, No_antibiotic) ===", flush=True)
    with tarfile.open(TAR_86536, "r") as tf:
        chl_f, q_chl = load_ecoli_varstep_wig(tf, "GSM2305305_CHL_fwd.wig.gz", g_len)
        chl_r, _ = load_ecoli_varstep_wig(tf, "GSM2305305_CHL_rev.wig.gz", g_len)
        lzd_f, q_lzd = load_ecoli_varstep_wig(tf, "GSM2305306_LZD_fwd.wig.gz", g_len)
        lzd_r, _ = load_ecoli_varstep_wig(tf, "GSM2305306_LZD_rev.wig.gz", g_len)
        no_f, q_no = load_ecoli_varstep_wig(tf, "GSM2305307_No_antibiotic_fwd.wig.gz", g_len)
        no_r, _ = load_ecoli_varstep_wig(tf, "GSM2305307_No_antibiotic_rev.wig.gz", g_len)
    cal_86536 = calibrate_ecoli_asite(dev_orfs, no_f, no_r)
    print(f"  GSE86536 calibration: {cal_86536} | quanta=(CHL:{q_chl:.4f}, LZD:{q_lzd:.4f}, No:{q_no:.4f})", flush=True)

    res_chl = run_drug_analysis("GSE86536_CHL", dev_orfs, chl_f, chl_r, no_f, no_r, cal_86536["calibrated_delta_nt"], run_mnase_shift_check=True)
    res_lzd = run_drug_analysis("GSE86536_LZD", dev_orfs, lzd_f, lzd_r, no_f, no_r, cal_86536["calibrated_delta_nt"], run_mnase_shift_check=False)

    # GSE61619 (ERY, TEL, None)
    print("\n=== 3. Loading GSE61619 (ERY, TEL, None) ===", flush=True)
    with tarfile.open(TAR_61619, "r") as tf:
        ery_f, q_ery = load_ecoli_varstep_wig(tf, "GSM1509452_ERY_F.wig.gz", g_len)
        ery_r, _ = load_ecoli_varstep_wig(tf, "GSM1509452_ERY_R.wig.gz", g_len)
        tel_f, q_tel = load_ecoli_varstep_wig(tf, "GSM1509453_TEL_F.wig.gz", g_len)
        tel_r, _ = load_ecoli_varstep_wig(tf, "GSM1509453_TEL_R.wig.gz", g_len)
        non_f, q_non = load_ecoli_varstep_wig(tf, "GSM1509451_None_F.wig.gz", g_len)
        non_r, _ = load_ecoli_varstep_wig(tf, "GSM1509451_None_R.wig.gz", g_len)
    cal_61619 = calibrate_ecoli_asite(dev_orfs, non_f, non_r)
    print(f"  GSE61619 calibration: {cal_61619} | quanta=(ERY:{q_ery:.5f}, TEL:{q_tel:.5f}, None:{q_non:.5f})", flush=True)

    res_ery = run_drug_analysis("GSE61619_ERY", dev_orfs, ery_f, ery_r, non_f, non_r, cal_61619["calibrated_delta_nt"], run_mnase_shift_check=False)
    res_tel = run_drug_analysis("GSE61619_TEL", dev_orfs, tel_f, tel_r, non_f, non_r, cal_61619["calibrated_delta_nt"], run_mnase_shift_check=False)

    out = {
        "engine_sha256": engine_sha256(),
        "elapsed_sec": round(time.time() - t0, 1),
        "orf_counts": orf_counts,
        "cal_gse86536": cal_86536,
        "cal_gse61619": cal_61619,
        "GSE86536_CHL": res_chl,
        "GSE86536_LZD": res_lzd,
        "GSE61619_ERY": res_ery,
        "GSE61619_TEL": res_tel,
    }
    out_path = RESULTS_DIR / "v02_ribo_ecoli_antibiotics_dev.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

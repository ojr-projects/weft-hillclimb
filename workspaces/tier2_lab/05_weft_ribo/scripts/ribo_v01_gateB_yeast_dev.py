#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) v0.1 Gate B — Yeast RNase I DEV Smoke (GSE89704 eIF5A Depletion).

STRICT VAULT GOVERNANCE (workspaces/tier2_lab/05_weft_ribo/splits/SPLIT_PROTOCOL.md):
  - Deterministic gene-level SHA256 hash:
      h = int(sha256(f"weft_ribo_v01:{orf_id}".encode()).hexdigest()[:8], 16) % 100
      DEV: h < 50 | VAL_DEV (SEALED): 50 <= h < 75 | VAULT_FINAL (SEALED): 75 <= h < 100
  - MANDATORY FIRST-LINE PARSER GUARD rejects all ORFs with h >= 50 before reading any
    sequence or footprint counts.

Gate B Tests (strictly on DEV yeast ORFs, exact integer counts reconstructed from RPM quanta):
  1. Exact 0-nt Frame & A-Site Offset Auto-Calibration on DEV START/STOP metagene profiles.
  2. Real-Data Empirical Null Control (WT1HS vs WT2HS biological replicate dd):
     - Oracle-fail: Uncapped Binomial + site-level bootstrap (explodes on Zipf + OD + ACF!)
     - Method: Quasi-Binomial overdispersion-capped + gene-clustered wild bootstrap!
  3. eIF5A Depletion (eIF5Ad vs WT) Conditional-Binomial dd Scan across all 21 codon pairs
     in -6..0 (G6 25-df gene-clustered wild bootstrap FWER + top AA/syn/Order-3 tripeptides).
  4. Strictly Held-Out Unseen-Gene 5-Fold CV dLL (strictly inside DEV ORFs):
     - Tests whether Adaptive Sparse EB Order-2 (all -6..0) + Order-3 tripeptides (-2,-1,0)
       delivers strictly positive held-out dLL ABOVE Order-1 + adjacent pairs ((-1,0), (-2,-1))!
  5. Exact 3-Way Amari Pythagorean Mechanistic Dissociation (G6 + AA|G6 + syn|AA):
     - Compares basal WT pausing (enriched for synonymous CGA-CGA decoding stalls -> syn|AA)
       against eIF5A-depletion dd stalling (enriched for Pro-Pro / PPD / PPP PTC stalls -> AA & G6)!

Writes:
  workspaces/tier2_lab/05_weft_ribo/results/v01_ribo_gateB_yeast_dev.json
"""

from __future__ import annotations

import gzip
import hashlib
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
from scipy.stats import norm

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import (  # noqa: E402
    CODON_TABLE, CODONS_61, CODON_TO_IDX, AA_20, AA_TO_IDX,
    G6_NAMES, CODON_TO_AA, CODON_TO_G6, IDX_CGA, IDX_AA_P,
    exact_3way_amari_split,
    encode_order1_design,
    fit_cond_binomial_with_gene_fe,
    estimate_qb_weights,
    run_g6_pair_scan_dd,
)

REPO_ROOT = SCRIPT_DIR.parents[3]
SCRATCH_DIR = REPO_ROOT / "scratch" / "tier2_lab" / "05_ribo_dev"
RESULTS_DIR = SCRIPT_DIR.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

TAR_PATH = SCRATCH_DIR / "GSE89704_RAW.tar"
FASTA_GZ = SCRATCH_DIR / "sacCer3.fna.gz"
GFF_GZ = SCRATCH_DIR / "sacCer3.gff.gz"

RC_MAP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def ribo_gene_split(gene_id: str) -> str:
    """Locked deterministic split rule (workspaces/tier2_lab/05_weft_ribo/splits/SPLIT_PROTOCOL.md)."""
    h = int(hashlib.sha256(f"weft_ribo_v01:{gene_id}".encode("utf-8")).hexdigest()[:8], 16) % 100
    if h < 50:
        return "DEV"
    if h < 75:
        return "VAL_DEV"
    return "VAULT_FINAL"


def load_saccer3_genome() -> Tuple[Dict[str, str], Dict[str, str]]:
    """Load sacCer3 FASTA indexed by UCSC chr name (chrI..chrXVI, chrM) + acc->chr map."""
    acc_to_chr: Dict[str, str] = {}
    seqs: Dict[str, List[str]] = {}
    cur_chr = None
    with gzip.open(FASTA_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                hdr = line[1:].strip()
                acc = hdr.split()[0]
                m = re.search(r"chromosome\s+([IVX]+)\b", hdr)
                if m:
                    cname = f"chr{m.group(1)}"
                elif "mitochondrion" in hdr.lower():
                    cname = "chrM"
                else:
                    cname = acc
                acc_to_chr[acc] = cname
                cur_chr = cname
                seqs[cur_chr] = []
            elif cur_chr is not None:
                seqs[cur_chr].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}, acc_to_chr


def load_dev_single_exon_orfs(genome: Dict[str, str], acc_to_chr: Dict[str, str]) -> Tuple[List[Dict], Dict[str, int]]:
    """Parse nuclear single-exon CDS ORFs from sacCer3.gff.gz with MANDATORY FIRST-LINE DEV GUARD!"""
    # Collect CDS segments per Parent/locus_tag (without reading any sequences yet!)
    cds_by_orf: Dict[str, List[Tuple[str, int, int, str]]] = {}
    with gzip.open(GFF_GZ, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            acc, _, _, s_str, e_str, _, strand, _, attrs = parts
            cname = acc_to_chr.get(acc)
            if cname is None or cname == "chrM":
                continue
            m_lt = re.search(r"locus_tag=([^;]+)", attrs)
            if not m_lt:
                m_lt = re.search(r"Name=([^;]+)", attrs)
            if not m_lt:
                continue
            orf_id = m_lt.group(1).strip()
            cds_by_orf.setdefault(orf_id, []).append((cname, int(s_str), int(e_str), strand))

    counts = {"total_nuclear_orfs": 0, "dev_orfs_checked": 0, "sealed_skipped": 0, "dev_valid_single_exon": 0}
    dev_orfs: List[Dict] = []

    for orf_id in sorted(cds_by_orf.keys()):
        counts["total_nuclear_orfs"] += 1
        # MANDATORY FIRST-LINE PARSER VAULT GUARD (05_weft_ribo/splits/SPLIT_PROTOCOL.md):
        if ribo_gene_split(orf_id) != "DEV":
            counts["sealed_skipped"] += 1
            continue
        counts["dev_orfs_checked"] += 1
        segs = cds_by_orf[orf_id]
        if len(segs) != 1:
            continue  # keep strictly single-exon ORFs (no splice ambiguity; ~95% of yeast ORFs!)
        cname, s1, e1, strand = segs[0]
        seq_len = e1 - s1 + 1
        if seq_len < 180 or seq_len % 3 != 0:
            continue
        chrom_seq = genome[cname]
        if s1 < 60 or e1 + 60 > len(chrom_seq):
            continue
        raw = chrom_seq[s1 - 1: e1]
        cds = raw if strand == "+" else raw.translate(RC_MAP)[::-1]
        if not cds.startswith("ATG") or cds[-3:] not in ("TAA", "TAG", "TGA"):
            continue
        # Encode sense codons (excluding terminal stop codon)
        n_cod = len(cds) // 3 - 1
        cod_idx = np.empty(n_cod, dtype=np.int32)
        ok = True
        for k in range(n_cod):
            c_str = cds[3 * k: 3 * k + 3]
            idx = CODON_TO_IDX.get(c_str, -1)
            if idx < 0:
                ok = False
                break
            cod_idx[k] = idx
        if not ok:
            continue
        counts["dev_valid_single_exon"] += 1
        dev_orfs.append({
            "orf_id": orf_id, "chrom": cname, "s1": s1, "e1": e1, "strand": strand,
            "n_codons": n_cod, "codons": cod_idx,
        })
    return dev_orfs, counts


def load_wig_integer_counts(tf: tarfile.TarFile, member_name: str, chrom_lens: Dict[str, int]) -> Tuple[Dict[str, np.ndarray], float]:
    """Load fixedStep 1-bp gzipped wig and recover EXACT integer read counts via min positive RPM quantum."""
    member = tf.getmember(member_name)
    raw_arrays: Dict[str, np.ndarray] = {}
    cur_chr = None
    cur_arr = None
    pos = 0
    min_pos = float("inf")

    with gzip.open(tf.extractfile(member), "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("track"):
                continue
            if line.startswith("fixedStep"):
                m_c = re.search(r"chrom=(\S+)", line)
                m_s = re.search(r"start=(\d+)", line)
                cname = m_c.group(1)
                start1 = int(m_s.group(1))
                if cname in chrom_lens:
                    cur_chr = cname
                    if cname not in raw_arrays:
                        raw_arrays[cname] = np.zeros(chrom_lens[cname], dtype=np.float32)
                    cur_arr = raw_arrays[cname]
                    pos = start1 - 1
                else:
                    cur_chr = None
                    cur_arr = None
            elif cur_arr is not None:
                v = float(line)
                if pos < len(cur_arr):
                    if v > 0.0:
                        cur_arr[pos] = v
                        if v < min_pos:
                            min_pos = v
                    pos += 1

    # Convert RPM floats -> exact integer counts using min_pos quantum!
    int_arrays: Dict[str, np.ndarray] = {}
    for c, arr in raw_arrays.items():
        int_arrays[c] = np.rint(arr / min_pos).astype(np.int32)
    return int_arrays, float(min_pos)


def calibrate_asite_offset(dev_orfs: List[Dict], plus_cnt: Dict[str, np.ndarray], minus_cnt: Dict[str, np.ndarray]) -> Dict:
    """Auto-calibrate exact A-site offset (relative to wig coordinate) using DEV START & STOP metagene."""
    win = 40  # check [-20 .. +39] around START (0 = A of ATG) and [-39 .. +20] around STOP (0 = first nt of stop)
    start_meta = np.zeros(60, dtype=np.float64)
    stop_meta = np.zeros(60, dtype=np.float64)
    for o in dev_orfs:
        c = o["chrom"]
        if o["strand"] == "+":
            arr = plus_cnt.get(c)
            if arr is None: continue
            s0 = o["s1"] - 1
            e0 = o["e1"] - 3  # first nt of STOP codon
            start_meta += arr[s0 - 20: s0 + 40]
            stop_meta += arr[e0 - 40: e0 + 20]
        else:
            arr = minus_cnt.get(c)
            if arr is None: continue
            # On minus strand, A of ATG is at e1 - 1 (0-based), moving 5'->3' decrements index!
            s0 = o["e1"] - 1
            e0 = o["s1"] + 1  # first nt of STOP codon on minus strand
            start_meta += arr[s0 + 20: s0 - 40: -1]
            stop_meta += arr[e0 + 40: e0 - 20: -1]

    # Detect exact 3'-end-to-A-site offset from the START initiation cliff (P-site=0 -> A-site=+3)
    # and verify against the STOP termination cliff (A-site=0):
    # First frame-0 position >= -15 jumping > 10x over prior position marks initiating ribosome (P=0).
    frame_sums = np.zeros(3, dtype=np.float64)
    for o in dev_orfs:
        c = o["chrom"]
        arr = plus_cnt.get(c) if o["strand"] == "+" else minus_cnt.get(c)
        if arr is None: continue
        if o["strand"] == "+":
            body = arr[o["s1"] - 1 + 45: o["e1"] - 15]
        else:
            body = arr[o["e1"] - 1 - 45: o["s1"] - 1 + 15: -1]
        m = (len(body) // 3) * 3
        if m >= 30:
            frame_sums += body[:m].reshape(-1, 3).sum(axis=0)
    dom_frame = int(np.argmax(frame_sums))
    periodicity = float(frame_sums[dom_frame] / max(frame_sums.sum(), 1.0))

    start_rel = np.arange(-20, 40)
    stop_rel = np.arange(-40, 20)
    # Find START onset cliff on dominant reading frame: first offset where count >= 0.35 * max(start_meta)
    s_max = float(np.max(start_meta))
    start_onset = 15
    for k in range(-18, 30):
        if (k % 3) == dom_frame and start_meta[k + 20] >= 0.35 * s_max:
            start_onset = k
            break
    # Initiating ribosome has AUG in P-site (0) and 2nd codon in A-site (+3):
    #   wig_pos(P-site=0) = start_onset  =>  wig_pos(A-site=0) = start_onset - 3!
    best_delta = start_onset - 3
    # Verify STOP cliff: count at stop_rel == best_delta vs best_delta + 3
    stop_at_delta = int(stop_meta[best_delta + 40]) if -40 <= best_delta < 20 else 0
    stop_after_delta = int(stop_meta[best_delta + 3 + 40]) if -40 <= best_delta + 3 < 20 else 0

    return {
        "start_onset_cliff_nt": start_onset,
        "stop_at_asite_delta": stop_at_delta,
        "stop_after_asite_delta": stop_after_delta,
        "frame_totals": [int(x) for x in frame_sums],
        "dominant_frame": dom_frame,
        "frame_periodicity": round(periodicity, 4),
        "calibrated_asite_delta_nt": best_delta,
    }


def extract_codon_window_dataset(
    dev_orfs: List[Dict],
    lib_counts: Dict[str, Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray]]],
    asite_delta: int,
    min_tot_reads: int = 10,
) -> Dict:
    """Extract 7-codon windows [-6, -5, -4, -3, -2, -1, 0] (0 = A-site, -1 = P-site, -2 = E-site)
    strictly on interior DEV codons (trim first 15, last 5 codons) with exact integer counts
    summed over each codon's 3 reading-frame nucleotides centered on asite_delta."""
    X_list = []
    gid_list = []
    wt1_list, wt2_list, d1_list, d2_list = [], [], [], []
    orf_names = []

    for g_idx, o in enumerate(dev_orfs):
        c = o["chrom"]
        n_cod = o["n_codons"]
        if n_cod < 30:
            continue
        # Extract 1-bp track along the ORF (5'->3') shifted by asite_delta!
        def get_codon_counts(lib_key: str) -> np.ndarray:
            p_dict, m_dict = lib_counts[lib_key]
            arr = p_dict.get(c) if o["strand"] == "+" else m_dict.get(c)
            if arr is None:
                return np.zeros(n_cod, dtype=np.int32)
            # For codon k (0-indexed from ATG), first base of codon k is at:
            #   + strand: s1 - 1 + 3*k, wig pos = s1 - 1 + 3*k + asite_delta
            #   - strand: e1 - 1 - 3*k, wig pos = e1 - 1 - 3*k - asite_delta
            if o["strand"] == "+":
                base0 = (o["s1"] - 1) + asite_delta
                # Sum the 3 bases [base0 + 3k .. base0 + 3k + 2] (or center +/-1 around dominant frame!)
                # Using [base0 - 1, base0, base0 + 1] captures 100% of frame-0 + +/-1 nt RNase jitter cleanly!
                seg = arr[base0 - 1: base0 - 1 + 3 * n_cod]
            else:
                base0 = (o["e1"] - 1) - asite_delta
                seg = arr[base0 + 1: base0 + 1 - 3 * n_cod: -1]
            if len(seg) != 3 * n_cod:
                return np.zeros(n_cod, dtype=np.int32)
            return seg.reshape(n_cod, 3).sum(axis=1).astype(np.int32)

        c_wt1 = get_codon_counts("WT1")
        c_wt2 = get_codon_counts("WT2")
        c_d1 = get_codon_counts("d1")
        c_d2 = get_codon_counts("d2")

        # Keep interior codons [15 .. n_cod - 6] (excludes initiation ramp & stop codon!)
        lo, hi = 15, n_cod - 5
        if hi <= lo:
            continue
        k_wt = c_wt1[lo:hi] + c_wt2[lo:hi]
        k_d = c_d1[lo:hi] + c_d2[lo:hi]
        n_tot = k_wt + k_d
        keep = n_tot >= min_tot_reads
        if int(np.sum(keep)) < 5:
            continue

        # Build 7-codon contexts [-6, -5, -4, -3, -2, -1, 0] for kept positions
        cods = o["codons"]
        pos_idx = np.flatnonzero(keep) + lo
        wins = np.stack([cods[pos_idx - 6 + j] for j in range(7)], axis=1)
        cur_gid = len(orf_names)
        orf_names.append(o["orf_id"])
        X_list.append(wins)
        gid_list.append(np.full(len(pos_idx), cur_gid, dtype=np.int32))
        wt1_list.append(c_wt1[pos_idx])
        wt2_list.append(c_wt2[pos_idx])
        d1_list.append(c_d1[pos_idx])
        d2_list.append(c_d2[pos_idx])

    X = np.vstack(X_list).astype(np.int32)
    gid = np.concatenate(gid_list)
    wt1 = np.concatenate(wt1_list).astype(np.float64)
    wt2 = np.concatenate(wt2_list).astype(np.float64)
    d1 = np.concatenate(d1_list).astype(np.float64)
    d2 = np.concatenate(d2_list).astype(np.float64)
    k_wt = wt1 + wt2
    k_d = d1 + d2
    n_tot = k_wt + k_d
    g_reads = np.bincount(gid, weights=n_tot, minlength=len(orf_names))
    top50_share = float(np.sort(g_reads)[-min(50, len(g_reads)):].sum() / max(g_reads.sum(), 1.0))

    return {
        "X": X, "gene_id": gid, "n_genes": len(orf_names), "orf_names": orf_names,
        "wt1": wt1, "wt2": wt2, "d1": d1, "d2": d2,
        "k_wt": k_wt, "k_eif5ad": k_d, "n_tot": n_tot,
        "top50_gene_read_share": round(top50_share, 4),
    }


def eval_yeast_5fold_gene_cv_dll(ds: Dict) -> Dict:
    """Strictly held-out 5-fold unseen-gene CV inside DEV ORFs using O(N) zero-RAM categorical
    screening (never materializes dense 8000-column matrices!):
    Tests whether Adaptive Sparse EB Order-2 (all -6..0) + Order-3 tripeptides (-2,-1,0)
    beats BOTH Order-1 AND Order-1 + adjacent pairs ((-1,0), (-2,-1))!"""
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    kt, nt = ds["k_eif5ad"], ds["n_tot"]
    N = len(X)
    y_rate = kt / np.maximum(nt, 1.0)
    Xg = CODON_TO_G6[X]
    Xa = CODON_TO_AA[X]

    # Precompute compact integer category arrays (N,) — tiny memory (~20 MB total)!
    adj_specs = []
    for i, j in [(5, 6), (4, 5)]:
        oi, oj = i - 6, j - 6
        adj_specs.append((Xg[:, i] * 6 + Xg[:, j], 36, 40, lambda c, oi=oi, oj=oj: f"G6({oi},{oj}):{G6_NAMES[c//6]}-{G6_NAMES[c%6]}"))
        adj_specs.append((Xa[:, i] * 20 + Xa[:, j], 400, 30, lambda c, oi=oi, oj=oj: f"AA({oi},{oj}):{AA_20[c//20]}{AA_20[c%20]}"))
        adj_specs.append((X[:, i] * 61 + X[:, j], 3721, 20, lambda c, oi=oi, oj=oj: f"SYN({oi},{oj}):{CODONS_61[c//61]}-{CODONS_61[c%61]}"))

    nonadj_specs = []
    for i, j in combinations(range(7), 2):
        if (i, j) in ((5, 6), (4, 5)):
            continue
        oi, oj = i - 6, j - 6
        nonadj_specs.append((Xg[:, i] * 6 + Xg[:, j], 36, 40, lambda c, oi=oi, oj=oj: f"G6({oi},{oj}):{G6_NAMES[c//6]}-{G6_NAMES[c%6]}"))
        nonadj_specs.append((Xa[:, i] * 20 + Xa[:, j], 400, 30, lambda c, oi=oi, oj=oj: f"AA({oi},{oj}):{AA_20[c//20]}{AA_20[c%20]}"))

    tri_specs = [
        (Xg[:, 4] * 36 + Xg[:, 5] * 6 + Xg[:, 6], 216, 30, lambda c: f"G6_TRI:{G6_NAMES[c//36]}-{G6_NAMES[(c%36)//6]}-{G6_NAMES[c%6]}"),
        (Xa[:, 4] * 400 + Xa[:, 5] * 20 + Xa[:, 6], 8000, 25, lambda c: f"AA_TRI:{AA_20[c//400]}{AA_20[(c%400)//20]}{AA_20[c%20]}"),
    ]

    rng = np.random.default_rng(202605)
    g_perm = rng.permutation(ng)
    g_fold = np.zeros(ng, dtype=np.int32)
    for idx, g in enumerate(g_perm):
        g_fold[g] = idx % 5
    site_fold = g_fold[gid]

    fold_rows = []
    top_hits_fold0 = {}

    for f in range(5):
        tr = site_fold != f
        te = site_fold == f

        def remap_g(mask: np.ndarray) -> Tuple[np.ndarray, int]:
            u = np.unique(gid[mask])
            mp = {int(g): i for i, g in enumerate(u)}
            return np.array([mp[int(g)] for g in gid[mask]], dtype=np.int32), len(u)

        gid_tr, ng_tr = remap_g(tr)
        gid_te, ng_te = remap_g(te)

        # Estimate Order-1 and QB weights strictly on TRAIN!
        Z1 = encode_order1_design(X, mode="codon", tr_mask=tr)
        m_init = fit_cond_binomial_with_gene_fe(Z1[tr], kt[tr], nt[tr], gid_tr, ng_tr, np.minimum(nt[tr], 25.0), ridge=20.0, max_iter=6)
        w_tr, rho_hat = estimate_qb_weights(kt[tr], nt[tr], m_init["p"])
        w_te = nt[te] / (1.0 + rho_hat * np.maximum(nt[te] - 1.0, 0.0))

        def screen_specs_zero_ram(
            specs: List[Tuple],
            r_vec: np.ndarray,
            z_thr: float,
            eb_lam: float,
            max_cols: int = 80,
        ) -> Tuple[np.ndarray, np.ndarray, List[Tuple[str, float]]]:
            """O(N) zero-RAM screening: bincount pre-screen -> exact gene-clustered z -> Adaptive Sparse EB."""
            r_sq = r_vec * r_vec
            r_sum = float(np.sum(r_vec))
            n_tr = int(np.sum(tr))
            candidates = []  # (abs_z, signed_z, name, code_arr, cat_id, mu_tr)

            for code_arr, K, min_cnt, name_fn in specs:
                c_tr = code_arr[tr]
                cnt = np.bincount(c_tr, minlength=K)
                s1 = np.bincount(c_tr, weights=r_vec, minlength=K)
                s2 = np.bincount(c_tr, weights=r_sq, minlength=K)
                mu = cnt / float(n_tr)
                num = s1 - mu * r_sum
                # Fast site-level lower-bound pre-screen (|z_site| >= 2.3) before computing gene-clustered SE!
                se_site = np.sqrt(np.maximum(s2, 1e-12))
                z_pre = np.abs(num) / se_site
                cand_ids = np.flatnonzero((cnt >= min_cnt) & (z_pre >= 2.3))
                for cid in cand_ids:
                    mask_tr = (c_tr == cid)
                    ind_tr = mask_tr.astype(np.float64) - mu[cid]
                    g_s = np.bincount(gid_tr, weights=ind_tr * r_vec, minlength=ng_tr)
                    se_g = float(np.sqrt(max(np.sum(g_s * g_s), 1e-12)))
                    z_g = float(np.sum(g_s) / se_g)
                    candidates.append((abs(z_g), z_g, name_fn(int(cid)), code_arr, int(cid), float(mu[cid])))

            candidates.sort(key=lambda x: -x[0])
            top = [(c[2], round(c[1], 2)) for c in candidates[:10]]
            kept = [c for c in candidates if c[0] >= z_thr][:max_cols]
            if not kept:
                return np.empty((n_tr, 0), dtype=np.float64), np.empty((int(np.sum(te)), 0), dtype=np.float64), top

            tr_cols, te_cols = [], []
            for abs_z, _, _, code_arr, cid, mu_c in kept:
                eff_lam = eb_lam / max(abs_z * abs_z - z_thr * z_thr + 1.0, 1.0)
                scale = 1.0 / np.sqrt(max(eff_lam, 3.0))
                tr_cols.append(((code_arr[tr] == cid).astype(np.float64) - mu_c) * scale)
                te_cols.append(((code_arr[te] == cid).astype(np.float64) - mu_c) * scale)
            return np.column_stack(tr_cols), np.column_stack(te_cols), top

        def fit_eval(tr_parts: List[np.ndarray], te_parts: List[np.ndarray]) -> Tuple[float, np.ndarray]:
            Z_tr = np.hstack(tr_parts)
            Z_te = np.hstack(te_parts)
            m = fit_cond_binomial_with_gene_fe(Z_tr, kt[tr], nt[tr], gid_tr, ng_tr, w_tr, ridge=1.0, max_iter=10)
            offset_te = Z_te @ m["beta"]
            a_te = np.zeros(ng_te, dtype=np.float64)
            for _ in range(8):
                p_te = expit(np.clip(a_te[gid_te] + offset_te, -12.0, 12.0))
                v_te = w_te * np.maximum(p_te * (1.0 - p_te), 1e-5)
                r_te = w_te * (y_rate[te] - p_te)
                vg = np.bincount(gid_te, weights=v_te, minlength=ng_te)
                rg = np.bincount(gid_te, weights=r_te, minlength=ng_te)
                a_te += np.clip(rg / np.maximum(vg + 1e-4, 1e-12), -2.0, 2.0)
            p_te = np.clip(expit(np.clip(a_te[gid_te] + offset_te, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
            qll = float(np.sum(w_te * (y_rate[te] * np.log(p_te) + (1.0 - y_rate[te]) * np.log(1.0 - p_te))))
            r_tr_resid = w_tr * (y_rate[tr] - m["p"])
            return qll, r_tr_resid

        base_tr, base_te = Z1[tr] / np.sqrt(40.0), Z1[te] / np.sqrt(40.0)
        ll_o1, r_o1 = fit_eval([base_tr], [base_te])

        adj_tr, adj_te, top_adj = screen_specs_zero_ram(adj_specs, r_o1, z_thr=3.3, eb_lam=30.0)
        ll_adj, r_adj = fit_eval([base_tr, adj_tr], [base_te, adj_te])

        nonadj_tr, nonadj_te, top_nonadj = screen_specs_zero_ram(nonadj_specs, r_adj, z_thr=3.5, eb_lam=35.0)
        ll_o2_all, r_o2 = fit_eval([base_tr, adj_tr, nonadj_tr], [base_te, adj_te, nonadj_te])

        tri_tr, tri_te, top_tri = screen_specs_zero_ram(tri_specs, r_o2, z_thr=3.3, eb_lam=30.0)
        ll_full, _ = fit_eval([base_tr, adj_tr, nonadj_tr, tri_tr], [base_te, adj_te, nonadj_te, tri_te])

        row = {
            "fold": f, "rho_hat": round(rho_hat, 4),
            "n_sel_adj": int(adj_tr.shape[1]), "n_sel_nonadj": int(nonadj_tr.shape[1]), "n_sel_tri": int(tri_tr.shape[1]),
            "dLL_adj_vs_o1": round(ll_adj - ll_o1, 2),
            "dLL_o2all_vs_adj": round(ll_o2_all - ll_adj, 2),
            "dLL_tri_vs_o2all": round(ll_full - ll_o2_all, 2),
            "dLL_full_vs_adj": round(ll_full - ll_adj, 2),
            "dLL_full_vs_o1": round(ll_full - ll_o1, 2),
        }
        fold_rows.append(row)
        if f == 0:
            top_hits_fold0 = {"adj_on_O1_resid": top_adj, "nonadj_on_O1Adj_resid": top_nonadj, "tri_on_O1O2_resid": top_tri}
        print(
            f"  [Fold {f}] rho={rho_hat:.4f} | sel(adj/nonadj/tri)={row['n_sel_adj']}/{row['n_sel_nonadj']}/{row['n_sel_tri']} | "
            f"dLL(Adj vs O1)={row['dLL_adj_vs_o1']:+.1f} | dLL(O2all vs Adj)={row['dLL_o2all_vs_adj']:+.1f} | "
            f"dLL(O3tri vs O2all)={row['dLL_tri_vs_o2all']:+.1f} | dLL(Full vs O1+Adj)={row['dLL_full_vs_adj']:+.1f}",
            flush=True,
        )

    summary = {
        "total_dLL_adj_vs_o1": round(sum(r["dLL_adj_vs_o1"] for r in fold_rows), 2),
        "total_dLL_o2all_vs_adj": round(sum(r["dLL_o2all_vs_adj"] for r in fold_rows), 2),
        "total_dLL_tri_vs_o2all": round(sum(r["dLL_tri_vs_o2all"] for r in fold_rows), 2),
        "total_dLL_full_vs_adj": round(sum(r["dLL_full_vs_adj"] for r in fold_rows), 2),
        "total_dLL_full_vs_o1": round(sum(r["dLL_full_vs_o1"] for r in fold_rows), 2),
        "folds_full_vs_adj_pos": sum(1 for r in fold_rows if r["dLL_full_vs_adj"] > 0),
        "folds_tri_vs_o2all_pos": sum(1 for r in fold_rows if r["dLL_tri_vs_o2all"] > 0),
        "folds_o2all_vs_adj_pos": sum(1 for r in fold_rows if r["dLL_o2all_vs_adj"] > 0),
    }
    return {"folds": fold_rows, "summary": summary, "top_hits_fold0": top_hits_fold0}


def eval_mechanistic_dissociation(ds: Dict) -> Dict:
    """Compare WT basal pausing (CGA-CGA synonymous decoding!) vs eIF5A-depletion dd
    (Pro-Pro / PPD / PPP PTC stalling!) using BOTH exact 3-way Amari Pythagorean splits
    AND direct gene-clustered Z-scores on Pro-Pro vs CGA-CGA!"""
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    k_wt, k_d, n_tot = ds["k_wt"], ds["k_eif5ad"], ds["n_tot"]
    # 1. Exact 61x61 P-A (-1, 0) tables weighted by QB-capped counts (kills Zipf gene dominance!)
    #    - WT basal pausing: ratio of site WT count to gene mean WT count (top-decile pause sites vs all)
    g_wt_sum = np.bincount(gid, weights=k_wt, minlength=ng)
    g_cnt = np.bincount(gid, minlength=ng)
    g_wt_mean = g_wt_sum / np.maximum(g_cnt, 1.0)
    wt_pause = k_wt / np.maximum(g_wt_mean[gid], 1e-6)

    # Build normalized 61x61 P-A table of WT pause-enriched sites (wt_pause >= 3.0) vs eIF5A-depletion dd-enriched sites!
    # For eIF5Ad vs WT: normalize each gene's rate so gene-level DE doesn't confound P-A enrichment!
    g_d_sum = np.bincount(gid, weights=k_d, minlength=ng)
    p_gene = g_d_sum / np.maximum(g_wt_sum + g_d_sum, 1.0)
    dd_excess = (k_d / np.maximum(n_tot, 1.0)) - p_gene[gid]
    # Standardize dd_excess by binomial SE to pick genuine eIF5A-dependent stall sites!
    dd_z_site = dd_excess / np.sqrt(np.maximum(p_gene[gid] * (1.0 - p_gene[gid]) / np.maximum(n_tot, 1.0), 1e-6))

    P_wt_pause = np.full((61, 61), 0.5, dtype=np.float64)
    P_eif5a_dd = np.full((61, 61), 0.5, dtype=np.float64)
    m_wt_hi = wt_pause >= 3.0
    m_eif_hi = dd_z_site >= 2.5
    np.add.at(P_wt_pause, (X[m_wt_hi, 5], X[m_wt_hi, 6]), 1.0)
    np.add.at(P_eif5a_dd, (X[m_eif_hi, 5], X[m_eif_hi, 6]), 1.0)

    sp_wt = exact_3way_amari_split(P_wt_pause)
    sp_eif = exact_3way_amari_split(P_eif5a_dd)

    def share(sp: Dict) -> Dict:
        tot = max(sp["kl_total"], 1e-12)
        return {
            "kl_total": round(sp["kl_total"], 5),
            "g6_share": round(sp["kl_g6"] / tot, 3),
            "aa_given_g6_share": round(sp["kl_aa_given_g6"] / tot, 3),
            "syn_given_aa_share": round(sp["kl_syn_given_aa"] / tot, 3),
            "pyth_err": sp["pythagorean_err"],
        }

    # 2. Direct gene-clustered Z-scores after Order-1 codon adjustment for canonical landmarks:
    #    - CGA(-1)-CGA(0) (synonymous decoding stall: MUST be huge in WT basal, ~0 or small in eIF5Ad dd!)
    #    - Pro(-1)-Pro(0) (AA PTC stall: MUST be huge in eIF5Ad dd!)
    #    - Pro(-2)-Pro(-1)-Asp(0) / Pro-Pro-Pro (Order-3 PTC tripeptide stalls in eIF5Ad dd!)
    Z1 = encode_order1_design(X, mode="codon")
    m0 = fit_cond_binomial_with_gene_fe(Z1, k_d, n_tot, gid, ng, np.minimum(n_tot, 25.0), ridge=20.0, max_iter=6)
    w_qb, rho_dd = estimate_qb_weights(k_d, n_tot, m0["p"])
    m1 = fit_cond_binomial_with_gene_fe(Z1, k_d, n_tot, gid, ng, w_qb, ridge=20.0, max_iter=8)
    r_dd = w_qb * (k_d / np.maximum(n_tot, 1.0) - m1["p"])

    # For WT basal pause residual (log1p(wt_pause) centered within gene & adjusted for Order-1 codon via Ridge):
    y_wt = np.log1p(wt_pause)
    y_wt_c = y_wt - (np.bincount(gid, weights=y_wt, minlength=ng) / np.maximum(g_cnt, 1.0))[gid]
    # Quick ridge adjustment for Order-1 codon main effects on WT basal pausing
    beta_wt = np.linalg.solve(Z1.T @ Z1 + 20.0 * np.eye(Z1.shape[1]), Z1.T @ y_wt_c)
    r_wt = y_wt_c - Z1 @ beta_wt

    Xa = CODON_TO_AA[X]
    IDX_D = AA_TO_IDX["D"]
    IDX_E = AA_TO_IDX["E"]
    IDX_G = AA_TO_IDX["G"]
    motifs = {
        "CGA_CGA_PA_syn": (X[:, 5] == IDX_CGA) & (X[:, 6] == IDX_CGA),
        "Pro_Pro_PA_AA": (Xa[:, 5] == IDX_AA_P) & (Xa[:, 6] == IDX_AA_P),
        "Asp_Pro_PA_AA": (Xa[:, 5] == IDX_D) & (Xa[:, 6] == IDX_AA_P),
        "Pro_Pro_Asp_EPA_tri": (Xa[:, 4] == IDX_AA_P) & (Xa[:, 5] == IDX_AA_P) & (Xa[:, 6] == IDX_D),
        "Pro_Pro_Pro_EPA_tri": (Xa[:, 4] == IDX_AA_P) & (Xa[:, 5] == IDX_AA_P) & (Xa[:, 6] == IDX_AA_P),
        "Pro_Pro_Gly_EPA_tri": (Xa[:, 4] == IDX_AA_P) & (Xa[:, 5] == IDX_AA_P) & (Xa[:, 6] == IDX_G),
    }

    def gene_z(ind: np.ndarray, resid: np.ndarray) -> Tuple[float, int]:
        cnt = int(np.sum(ind))
        if cnt < 5:
            return 0.0, cnt
        x = ind.astype(np.float64) - float(np.mean(ind))
        g_s = np.bincount(gid, weights=x * resid, minlength=ng)
        se = float(np.sqrt(max(np.sum(g_s * g_s), 1e-12)))
        return round(float(np.sum(g_s) / se), 2), cnt

    motif_cmp = {}
    for mname, mask in motifs.items():
        z_wt, cnt = gene_z(mask, r_wt)
        z_dd, _ = gene_z(mask, r_dd)
        motif_cmp[mname] = {"n_dev_sites": cnt, "wt_basal_z": z_wt, "eif5a_dd_z": z_dd}

    return {
        "n_wt_pause_hi": int(m_wt_hi.sum()),
        "n_eif5a_dd_hi": int(m_eif_hi.sum()),
        "amari_3way_wt_basal_pause": share(sp_wt),
        "amari_3way_eif5a_dd_stall": share(sp_eif),
        "landmark_motif_dissociation": motif_cmp,
    }


def main() -> None:
    t0 = time.time()
    print("=== 1. Loading sacCer3 Genome & DEV-Only Single-Exon ORFs (FIRST-LINE VAULT GUARD!) ===")
    genome, acc_to_chr = load_saccer3_genome()
    dev_orfs, orf_counts = load_dev_single_exon_orfs(genome, acc_to_chr)
    print(f"  ORF counts: {orf_counts}")
    chrom_lens = {k: len(v) for k, v in genome.items()}

    print("\n=== 2. Loading GSE89704 Integer Footprint Counts (Exact RPM Quantum Recovery) ===")
    lib_files = {
        "WT1": ("GSM2387084_WT1HS_plus.wig.gz", "GSM2387084_WT1HS_minus.wig.gz"),
        "WT2": ("GSM2532891_WT2HS_plus.wig.gz", "GSM2532891_WT2HS_minus.wig.gz"),
        "d1": ("GSM2387085_eIF5Ad1HS_plus.wig.gz", "GSM2387085_eIF5Ad1HS_minus.wig.gz"),
        "d2": ("GSM2532892_eIF5Ad2HS_plus.wig.gz", "GSM2532892_eIF5Ad2HS_minus.wig.gz"),
    }
    lib_counts = {}
    quanta = {}
    with tarfile.open(TAR_PATH, "r") as tf:
        for key, (fp, fm) in lib_files.items():
            p_arr, qp = load_wig_integer_counts(tf, fp, chrom_lens)
            m_arr, qm = load_wig_integer_counts(tf, fm, chrom_lens)
            lib_counts[key] = (p_arr, m_arr)
            quanta[key] = {"plus_rpm_quantum": round(qp, 6), "minus_rpm_quantum": round(qm, 6)}
            tot_r = sum(int(a.sum()) for a in p_arr.values()) + sum(int(a.sum()) for a in m_arr.values())
            print(f"  [{key:4s}] exact recovered integer reads={tot_r:,} (RPM quantum={qp:.6f})")

    print("\n=== 3. Exact 0-nt Frame & A-Site Offset Calibration on DEV Metagene ===")
    cal = calibrate_asite_offset(dev_orfs, lib_counts["WT1"][0], lib_counts["WT1"][1])
    print(
        f"  start_onset_cliff={cal['start_onset_cliff_nt']:+d} nt, "
        f"3-nt periodicity={cal['frame_periodicity']*100:.1f}% (frame {cal['dominant_frame']}) -> "
        f"calibrated_asite_delta={cal['calibrated_asite_delta_nt']:+d} nt "
        f"(STOP at delta={cal['stop_at_asite_delta']:,} -> +3nt={cal['stop_after_asite_delta']:,})",
        flush=True,
    )

    ds = extract_codon_window_dataset(dev_orfs, lib_counts, cal["calibrated_asite_delta_nt"], min_tot_reads=20)
    print(
        f"\n  Extracted N={len(ds['X']):,} DEV codon sites across {ds['n_genes']:,} genes "
        f"(top-50 genes = {ds['top50_gene_read_share']*100:.1f}% of all reads!)",
        flush=True,
    )

    print("\n=== 4. Real-Data Empirical Null (WT1HS vs WT2HS Biological Replicate dd!) ===")
    m_wt = (ds["wt1"] + ds["wt2"]) >= 10
    # Remap gene_id cleanly for WT1 vs WT2 subset
    u_g = np.unique(ds["gene_id"][m_wt])
    mp = {int(g): i for i, g in enumerate(u_g)}
    gid_wt = np.array([mp[int(g)] for g in ds["gene_id"][m_wt]], dtype=np.int32)
    X_wt = ds["X"][m_wt]
    k_wt1 = ds["wt1"][m_wt]
    n_wt12 = ds["wt1"][m_wt] + ds["wt2"][m_wt]

    null_uncapped = run_g6_pair_scan_dd(X_wt, k_wt1, n_wt12, gid_wt, len(u_g), use_qb_cap=False, gene_clustered_boot=False, n_boot=300, seed=101)
    null_qb_gene = run_g6_pair_scan_dd(X_wt, k_wt1, n_wt12, gid_wt, len(u_g), use_qb_cap=True, gene_clustered_boot=True, n_boot=300, seed=101)
    print(
        f"  [WT1 vs WT2 Real Null] Uncapped+Site (oracle-fail): min_p_fwer={null_uncapped['min_p_fwer']:.4f} "
        f"(n_sig={int(np.sum(null_uncapped['p_fwer'] <= 0.05))}/21, max_T={np.max(null_uncapped['t_obs']):.1f}) | "
        f"QB+GeneCluster: rho_hat={null_qb_gene['rho_hat']:.4f}, min_p_fwer={null_qb_gene['min_p_fwer']:.4f} "
        f"(n_sig={int(np.sum(null_qb_gene['p_fwer'] <= 0.05))}/21, max_T={np.max(null_qb_gene['t_obs']):.1f})"
    )

    print("\n=== 5. eIF5A Depletion (eIF5Ad vs WT) Conditional-Binomial dd Scan (-6..0) ===")
    dd_scan = run_g6_pair_scan_dd(ds["X"], ds["k_eif5ad"], ds["n_tot"], ds["gene_id"], ds["n_genes"], use_qb_cap=True, gene_clustered_boot=True, n_boot=400, seed=202)
    sig_pairs = []
    for idx in np.argsort(-dd_scan["t_obs"])[:8]:
        i, j = dd_scan["pairs"][idx]
        sig_pairs.append({
            "pair": f"({i-6},{j-6})", "T_stat": round(float(dd_scan["t_obs"][idx]), 2),
            "p_fwer": round(float(dd_scan["p_fwer"][idx]), 4),
        })
    print(f"  [eIF5Ad vs WT] rho_hat={dd_scan['rho_hat']:.4f}, n_sig_fwer05={int(np.sum(dd_scan['p_fwer'] <= 0.05))}/21 | top pairs: {sig_pairs}")

    print("\n=== 6. Strictly Held-Out Unseen-Gene 5-Fold CV dLL (Inside DEV ORFs) ===")
    cv_res = eval_yeast_5fold_gene_cv_dll(ds)
    print(f"  [5-Fold Summary] {cv_res['summary']}")
    print(f"  [Top Fold-0 Non-Adj on O1+Adj resid] {cv_res['top_hits_fold0']['nonadj_on_O1Adj_resid'][:6]}")
    print(f"  [Top Fold-0 Order-3 on O1+O2  resid] {cv_res['top_hits_fold0']['tri_on_O1O2_resid'][:8]}")

    print("\n=== 7. Exact 3-Way Amari Pythagorean Dissociation (WT Basal vs eIF5A Depletion dd) ===")
    diss_res = eval_mechanistic_dissociation(ds)
    print(f"  [WT Basal Pause 3-Way Split ] {diss_res['amari_3way_wt_basal_pause']}")
    print(f"  [eIF5A-dep dd   3-Way Split ] {diss_res['amari_3way_eif5a_dd_stall']}")
    print(f"  [Landmark Motif Dissociation]")
    for k, v in diss_res["landmark_motif_dissociation"].items():
        print(f"    {k:22s}: N={v['n_dev_sites']:5d} | WT_basal_Z={v['wt_basal_z']:+6.2f} | eIF5A_dd_Z={v['eif5a_dd_z']:+6.2f}")

    out = {
        "elapsed_sec": round(time.time() - t0, 1),
        "orf_counts": orf_counts,
        "rpm_quanta": quanta,
        "asite_calibration": cal,
        "n_dev_sites": int(len(ds["X"])),
        "n_dev_genes": int(ds["n_genes"]),
        "top50_gene_read_share": ds["top50_gene_read_share"],
        "real_null_wt1_vs_wt2": {
            "uncapped_site_min_p_fwer": round(null_uncapped["min_p_fwer"], 4),
            "uncapped_site_n_sig": int(np.sum(null_uncapped["p_fwer"] <= 0.05)),
            "uncapped_site_max_T": round(float(np.max(null_uncapped["t_obs"])), 2),
            "qb_gene_rho_hat": round(null_qb_gene["rho_hat"], 4),
            "qb_gene_min_p_fwer": round(null_qb_gene["min_p_fwer"], 4),
            "qb_gene_n_sig": int(np.sum(null_qb_gene["p_fwer"] <= 0.05)),
            "qb_gene_max_T": round(float(np.max(null_qb_gene["t_obs"])), 2),
        },
        "eif5a_dd_g6_scan": {
            "rho_hat": round(dd_scan["rho_hat"], 4),
            "n_sig_fwer05": int(np.sum(dd_scan["p_fwer"] <= 0.05)),
            "top_pairs": sig_pairs,
        },
        "heldout_5fold_gene_cv_dll": cv_res,
        "mechanistic_dissociation": diss_res,
    }
    out_path = RESULTS_DIR / "v01_ribo_gateB_yeast_dev.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

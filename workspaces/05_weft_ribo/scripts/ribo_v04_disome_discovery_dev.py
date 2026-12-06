#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) v0.4 — Exploratory Yeast Disome & RQC Discovery (GSE139036, Strictly DEV ORFs).

Novel-Biology Discovery Pass on top of frozen AUDIT 1 commit (ZERO mutation to v0.1-v0.3 files!):
  1. Calibrates leading-ribosome A-site offsets & 3-nt periodicity on DEV ORFs for both
     WT Monosome (SM015F) and WT Disome (SM015Fd), and runs built-in biological replicate nulls
     (WT_diso_1 vs WT_diso_2 and WT_mono_1 vs WT_mono_2).
  2. Contrast 1 — WT Disome vs WT Monosome (Pure Ribosome-Collision Epistasis):
     - Exact 3-way Amari Pythagorean split (G6 + AA|G6 + syn|AA)
     - Batch-stratified O2 (16-df Harmonic + 1-df B^perp SKAT) & O3 (64-df + 1-df SKAT on E-P-A & Exit)
     - Independent B1 vs B2 replicate concordance on top O2 & O3 collision spikes
     - 5-fold unseen-gene CV (O1 vs iXnos-Adj vs v0.3) + B1 <-> B2 cross-batch replication
     - Anti-mirage offset sensitivity check: Diso(delta=+15) vs Mono(delta=+12)
  3. Contrast 2 — RQC-Cleared Collision Motifs (hel2Δ Disome vs WT Disome & slh1Δ Disome vs WT Disome):
     - Disome-vs-Disome = ZERO footprint-length offset!
     - Batch-stratified O2 & O3 scans, B1 vs B2 concordance, 5-fold CV, and Hel2 vs Slh1 concordance
  4. Cross-Mechanism Specificity Matrix:
     - Universal O2_48 & O3_64 harmonic correlations and zero-shot transfer Z-scores between
       WT Disome/Monosome, hel2Δ, slh1Δ, and Yeast eIF5A (GSE89704).

STRICT VAULT GOVERNANCE (workspaces/05_weft_ribo/splits/SPLIT_PROTOCOL.md):
  - Enforces load_dev_single_exon_orfs() mandatory first-line DEV parser guard (2,983 ORFs sealed).
  - VAL_DEV and VAULT_FINAL remain 100% physically SEALED.

Writes:
  workspaces/05_weft_ribo/results/v04_ribo_disome_discovery_dev.json
"""

from __future__ import annotations

import json
import sys
import tarfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.special import expit
from scipy.stats import pearsonr

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from ribo_v01_gate import (  # noqa: E402
    AA_20, CODON_TO_AA, CODONS_61,
    encode_order1_design,
    estimate_qb_weights,
    exact_3way_amari_split,
    fit_cond_binomial_with_gene_fe,
)
from ribo_v01_gateB_yeast_dev import (  # noqa: E402
    RESULTS_DIR, SCRATCH_DIR, TAR_PATH as TAR_EIF5A,
    calibrate_asite_offset,
    extract_codon_window_dataset,
    load_dev_single_exon_orfs,
    load_saccer3_genome,
    load_wig_integer_counts,
)
from ribo_v02_harmonic_skat_gate import (  # noqa: E402
    eval_harmonic_pair_design,
    fit_site_harmonic_tables,
    scan_o2_harmonic_skat,
    test_o3_triad_harmonic_skat,
)
from ribo_v03_stones_throw import (  # noqa: E402
    eval_5fold_cv_with_eb_o3,
    eval_zeroshot_transfer_z,
    fit_universal_harmonic_profile,
)

TAR_DISOME = SCRATCH_DIR / "GSE139036_RAW.tar"


def _codon_counts_for_orf(
    o: Dict,
    p_dict: Dict[str, np.ndarray],
    m_dict: Dict[str, np.ndarray],
    delta: int,
) -> np.ndarray:
    """Sum exact 3-nt codon counts centered on `delta` along a single-exon DEV ORF."""
    n_cod = o["n_codons"]
    c = o["chrom"]
    arr = p_dict.get(c) if o["strand"] == "+" else m_dict.get(c)
    if arr is None:
        return np.zeros(n_cod, dtype=np.int32)
    if o["strand"] == "+":
        base0 = (o["s1"] - 1) + delta
        if base0 - 1 < 0 or base0 - 1 + 3 * n_cod > len(arr):
            return np.zeros(n_cod, dtype=np.int32)
        seg = arr[base0 - 1: base0 - 1 + 3 * n_cod]
    else:
        base0 = (o["e1"] - 1) - delta
        if base0 + 1 - 3 * n_cod < 0 or base0 + 1 >= len(arr):
            return np.zeros(n_cod, dtype=np.int32)
        seg = arr[base0 + 1: base0 + 1 - 3 * n_cod: -1]
    if len(seg) != 3 * n_cod:
        return np.zeros(n_cod, dtype=np.int32)
    return seg.reshape(n_cod, 3).sum(axis=1).astype(np.int32)


def extract_paired_cohort(
    dev_orfs: List[Dict],
    t1: Tuple[Dict, Dict], t2: Tuple[Dict, Dict],
    c1: Tuple[Dict, Dict], c2: Tuple[Dict, Dict],
    delta_t: int = 12,
    delta_c: int = 12,
    min_tot_reads: int = 15,
) -> Dict:
    """Extract paired 2-batch (B1, B2) codon -6..0 dataset on interior DEV codons [15 .. n_cod - 5]."""
    X_list, gid_list = [], []
    kt1_l, kt2_l, kc1_l, kc2_l = [], [], [], []
    orf_names = []
    lo_trim, hi_trim = 15, 5

    for o in dev_orfs:
        n_cod = o["n_codons"]
        if n_cod < 30:
            continue
        lo, hi = lo_trim, n_cod - hi_trim
        if hi <= lo:
            continue
        wt1 = _codon_counts_for_orf(o, c1[0], c1[1], delta_c)[lo:hi]
        wt2 = _codon_counts_for_orf(o, c2[0], c2[1], delta_c)[lo:hi]
        tr1 = _codon_counts_for_orf(o, t1[0], t1[1], delta_t)[lo:hi]
        tr2 = _codon_counts_for_orf(o, t2[0], t2[1], delta_t)[lo:hi]
        n_tot = wt1 + wt2 + tr1 + tr2
        keep = n_tot >= min_tot_reads
        if int(np.sum(keep)) < 5:
            continue

        cods = o["codons"]
        pos_idx = np.flatnonzero(keep) + lo
        wins = np.stack([cods[pos_idx - 6 + j] for j in range(7)], axis=1)
        cur_gid = len(orf_names)
        orf_names.append(o["orf_id"])
        X_list.append(wins)
        gid_list.append(np.full(len(pos_idx), cur_gid, dtype=np.int32))
        kt1_l.append(tr1[keep])
        kt2_l.append(tr2[keep])
        kc1_l.append(wt1[keep])
        kc2_l.append(wt2[keep])

    X = np.vstack(X_list).astype(np.int32)
    gid = np.concatenate(gid_list)
    kt1 = np.concatenate(kt1_l).astype(np.float64)
    kt2 = np.concatenate(kt2_l).astype(np.float64)
    kc1 = np.concatenate(kc1_l).astype(np.float64)
    kc2 = np.concatenate(kc2_l).astype(np.float64)
    kt = kt1 + kt2
    kc = kc1 + kc2
    nt = kt + kc

    g_reads = np.sort(np.bincount(gid, weights=nt, minlength=len(orf_names)))[::-1]
    top50 = float(g_reads[:50].sum() / max(g_reads.sum(), 1.0))
    return {
        "X": X, "gene_id": gid, "n_genes": len(orf_names),
        "kt1": kt1, "kt2": kt2, "kc1": kc1, "kc2": kc2,
        "kt": kt, "kc": kc, "nt": nt,
        "top50_gene_read_share": round(top50, 4),
    }


def extract_single_pair(
    dev_orfs: List[Dict],
    t_lib: Tuple[Dict, Dict],
    c_lib: Tuple[Dict, Dict],
    delta: int = 12,
    min_tot_reads: int = 12,
) -> Dict:
    """Extract single-batch paired (t_lib vs c_lib) dataset for replicate null checks."""
    return extract_paired_cohort(dev_orfs, t_lib, ( {}, {} ), c_lib, ( {}, {} ), delta, delta, min_tot_reads)


def build_batch_stratified(ds: Dict, min_batch_reads: int = 6) -> Dict:
    """Stack B1 (kt1 vs kc1) and B2 (kt2 vs kc2) with separate gene x batch FEs, shared gene cluster."""
    n1 = ds["kt1"] + ds["kc1"]
    n2 = ds["kt2"] + ds["kc2"]
    m1 = n1 >= min_batch_reads
    m2 = n2 >= min_batch_reads

    X_st = np.vstack([ds["X"][m1], ds["X"][m2]])
    kt_st = np.concatenate([ds["kt1"][m1], ds["kt2"][m2]])
    nt_st = np.concatenate([n1[m1], n2[m2]])
    gid_raw = np.concatenate([ds["gene_id"][m1], ds["gene_id"][m2]])
    batch_id = np.concatenate([np.zeros(int(m1.sum()), dtype=np.int32), np.ones(int(m2.sum()), dtype=np.int32)])

    u_g = np.unique(gid_raw)
    mp_g = {int(g): i for i, g in enumerate(u_g)}
    gid_st = np.array([mp_g[int(g)] for g in gid_raw], dtype=np.int32)

    fe_raw = gid_st * 2 + batch_id
    u_fe = np.unique(fe_raw)
    mp_fe = {int(f): i for i, f in enumerate(u_fe)}
    fe_id = np.array([mp_fe[int(f)] for f in fe_raw], dtype=np.int32)

    return {
        "X": X_st, "kt": kt_st, "nt": nt_st,
        "gene_id": gid_st, "n_genes": len(u_g),
        "fe_id": fe_id, "n_fe": len(u_fe),
        "n_b1": int(m1.sum()), "n_b2": int(m2.sum()),
    }


def compute_b1_b2_concordance(
    ds: Dict,
    motifs: List[Tuple[str, np.ndarray]],
    include_o2_epa_nuis: bool = False,
) -> List[Dict]:
    """Compute independent gene-clustered Z-scores in B1 (kt1 vs kc1) and B2 (kt2 vs kc2)."""
    resids = {}
    for bname, kt_all, kc_all in [("B1", ds["kt1"], ds["kc1"]), ("B2", ds["kt2"], ds["kc2"])]:
        n_all = kt_all + kc_all
        m = n_all >= 6
        Xb, ktb, ntb = ds["X"][m], kt_all[m], n_all[m]
        gid_raw = ds["gene_id"][m]
        u_g = np.unique(gid_raw)
        mp = {int(g): i for i, g in enumerate(u_g)}
        gid_b = np.array([mp[int(g)] for g in gid_raw], dtype=np.int32)

        Z1 = encode_order1_design(Xb, mode="codon")
        m0 = fit_cond_binomial_with_gene_fe(Z1, ktb, ntb, gid_b, len(u_g), np.minimum(ntb, 25.0), ridge=20.0, max_iter=6)
        wb, _ = estimate_qb_weights(ktb, ntb, m0["p"])
        if include_o2_epa_nuis:
            Xa_b = CODON_TO_AA[Xb]
            tbl_b = fit_site_harmonic_tables(Xa_b, weights=wb)
            H_o2 = np.hstack([
                eval_harmonic_pair_design(Xa_b, tbl_b, 4, 5),
                eval_harmonic_pair_design(Xa_b, tbl_b, 5, 6),
                eval_harmonic_pair_design(Xa_b, tbl_b, 4, 6),
            ])
            Z_b = np.hstack([Z1, H_o2])
        else:
            Z_b = Z1
        m1 = fit_cond_binomial_with_gene_fe(Z_b, ktb, ntb, gid_b, len(u_g), wb, ridge=20.0, max_iter=8)
        r_b = wb * (ktb / np.maximum(ntb, 1.0) - m1["p"])
        resids[bname] = (m, gid_b, len(u_g), r_b)

    out = []
    for mname, full_mask in motifs:
        row = {"motif": mname, "n_dev_sites": int(full_mask.sum())}
        for bname in ("B1", "B2"):
            m, gid_b, ng_b, r_b = resids[bname]
            ind = full_mask[m].astype(np.float64)
            cnt = int(ind.sum())
            if cnt < 5:
                row[f"z_{bname}"] = 0.0
                row[f"n_{bname}"] = cnt
            else:
                xc = ind - float(ind.mean())
                gs = np.bincount(gid_b, weights=xc * r_b, minlength=ng_b)
                se = float(np.sqrt(max(float(np.sum(gs * gs)), 1e-12)))
                row[f"z_{bname}"] = round(float(np.sum(gs) / se), 2)
                row[f"n_{bname}"] = cnt
        row["concordant_sign"] = bool((row["z_B1"] * row["z_B2"]) > 0 and min(abs(row["z_B1"]), abs(row["z_B2"])) >= 2.0)
        out.append(row)
    return out


def compute_amari_split_for_contrast(ds: Dict) -> Dict:
    """Exact 3-way Amari Pythagorean split (G6 + AA|G6 + syn|AA) on basal control vs dd-enriched sites."""
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    kc, kt, nt = ds["kc"], ds["kt"], ds["nt"]

    g_c_sum = np.bincount(gid, weights=kc, minlength=ng)
    g_t_sum = np.bincount(gid, weights=kt, minlength=ng)
    g_cnt = np.bincount(gid, minlength=ng)
    g_c_mean = g_c_sum / np.maximum(g_cnt, 1.0)
    c_pause = kc / np.maximum(g_c_mean[gid], 1e-6)
    p_gene = g_t_sum / np.maximum(g_c_sum + g_t_sum, 1.0)
    dd_excess = (kt / np.maximum(nt, 1.0)) - p_gene[gid]
    dd_z = dd_excess / np.sqrt(np.maximum(p_gene[gid] * (1.0 - p_gene[gid]) / np.maximum(nt, 1.0), 1e-6))

    P_ctrl = np.full((61, 61), 0.5, dtype=np.float64)
    P_dd = np.full((61, 61), 0.5, dtype=np.float64)
    m_c = c_pause >= 3.0
    m_d = dd_z >= 2.5
    np.add.at(P_ctrl, (X[m_c, 5], X[m_c, 6]), 1.0)
    np.add.at(P_dd, (X[m_d, 5], X[m_d, 6]), 1.0)

    sp_c = exact_3way_amari_split(P_ctrl)
    sp_d = exact_3way_amari_split(P_dd)

    def fmt(sp: Dict) -> Dict:
        tot = max(sp["kl_total"], 1e-12)
        return {
            "kl_total": round(sp["kl_total"], 5),
            "g6_share": round(sp["kl_g6"] / tot, 3),
            "aa_given_g6_share": round(sp["kl_aa_given_g6"] / tot, 3),
            "syn_given_aa_share": round(sp["kl_syn_given_aa"] / tot, 3),
            "pyth_err": sp["pythagorean_err"],
        }

    return {
        "n_ctrl_hi": int(m_c.sum()), "n_dd_hi": int(m_d.sum()),
        "amari_3way_ctrl_pause": fmt(sp_c),
        "amari_3way_dd_stall": fmt(sp_d),
    }


def run_cross_batch_cv(ds: Dict, seed: int = 202688) -> Dict:
    """Train strictly on Batch A (50% DEV genes) -> evaluate frozen beta on Batch B (other 50% UNSEEN DEV genes)."""
    X, gid, ng = ds["X"], ds["gene_id"], ds["n_genes"]
    Xa = CODON_TO_AA[X]

    adj_aa_specs = [(Xa[:, 5] * 20 + Xa[:, 6], 400, 20), (Xa[:, 4] * 20 + Xa[:, 5], 400, 20)]
    adj_syn_specs = [(X[:, 5] * 61 + X[:, 6], 3721, 15), (X[:, 4] * 61 + X[:, 5], 3721, 15)]
    nonadj_pairs = [(i, j) for i, j in [(a, b) for a in range(7) for b in range(a + 1, 7)] if (i, j) not in ((5, 6), (4, 5))]
    nonadj_aa_specs = [(Xa[:, i] * 20 + Xa[:, j], 400, 20) for i, j in nonadj_pairs]

    rng = np.random.default_rng(seed)
    g_perm = rng.permutation(ng)
    g_h0 = set(g_perm[: ng // 2].tolist())
    m_h0 = np.array([int(g) in g_h0 for g in gid], dtype=bool)
    m_h1 = ~m_h0

    batches = {
        "B1": (ds["kt1"], ds["kt1"] + ds["kc1"]),
        "B2": (ds["kt2"], ds["kt2"] + ds["kc2"]),
    }
    out = {}
    for tr_name, te_name, tr_g, te_g in [("B1", "B2", m_h0, m_h1), ("B2", "B1", m_h1, m_h0)]:
        kt_tr_all, nt_tr_all = batches[tr_name]
        kt_te_all, nt_te_all = batches[te_name]
        tr = tr_g & (nt_tr_all >= 6)
        te = te_g & (nt_te_all >= 6)

        def remap(mask: np.ndarray) -> Tuple[np.ndarray, int]:
            u = np.unique(gid[mask])
            mp = {int(g): i for i, g in enumerate(u)}
            return np.array([mp[int(g)] for g in gid[mask]], dtype=np.int32), len(u)

        gid_tr, ng_tr = remap(tr)
        gid_te, ng_te = remap(te)
        kt_tr, nt_tr = kt_tr_all[tr], nt_tr_all[tr]
        kt_te, nt_te = kt_te_all[te], nt_te_all[te]
        y_tr = kt_tr / nt_tr
        y_te = kt_te / nt_te

        Z1 = encode_order1_design(X, mode="codon", tr_mask=tr)
        m_init = fit_cond_binomial_with_gene_fe(Z1[tr], kt_tr, nt_tr, gid_tr, ng_tr, np.minimum(nt_tr, 25.0), ridge=20.0, max_iter=6)
        w_tr, rho_tr = estimate_qb_weights(kt_tr, nt_tr, m_init["p"])
        w_te = nt_te / (1.0 + rho_tr * np.maximum(nt_te - 1.0, 0.0))
        tbl_tr = fit_site_harmonic_tables(Xa[tr], weights=w_tr)

        def screen(specs: List[Tuple], r_vec: np.ndarray, z_thr: float, eb_lam: float, max_cols: int = 60) -> Tuple[np.ndarray, np.ndarray]:
            r_sq = r_vec * r_vec
            r_sum = float(np.sum(r_vec))
            n_tr = len(r_vec)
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
                return np.empty((n_tr, 0)), np.empty((int(te.sum()), 0))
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
            m = fit_cond_binomial_with_gene_fe(Z_tr, kt_tr, nt_tr, gid_tr, ng_tr, w_tr, ridge=1.0, max_iter=10)
            off = Z_te @ m["beta"]
            a_te = np.zeros(ng_te, dtype=np.float64)
            for _ in range(8):
                p = expit(np.clip(a_te[gid_te] + off, -12.0, 12.0))
                v = w_te * np.maximum(p * (1.0 - p), 1e-5)
                r = w_te * (y_te - p)
                a_te += np.clip(
                    np.bincount(gid_te, weights=r, minlength=ng_te) / np.maximum(np.bincount(gid_te, weights=v, minlength=ng_te) + 1e-4, 1e-12),
                    -2.0, 2.0,
                )
            p = np.clip(expit(np.clip(a_te[gid_te] + off, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
            return float(np.sum(w_te * (y_te * np.log(p) + (1.0 - y_te) * np.log(1.0 - p)))), w_tr * (y_tr - m["p"])

        b_tr, b_te = Z1[tr] / np.sqrt(40.0), Z1[te] / np.sqrt(40.0)
        ll_o1, _ = fit_eval([b_tr], [b_te])

        ix_tr, ix_te = build_dense_adj()
        _, r_ix = fit_eval([b_tr, ix_tr], [b_te, ix_te])
        ixs_tr, ixs_te = screen(adj_syn_specs, r_ix, 3.3, 30.0)
        ll_ixnos, _ = fit_eval([b_tr, ix_tr, ixs_tr], [b_te, ix_te, ixs_te])

        h_adj_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        h_adj_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in [(5, 6), (4, 5)]]) / np.sqrt(60.0)
        _, r_ha = fit_eval([b_tr, h_adj_tr], [b_te, h_adj_te])
        spa_tr, spa_te = screen(adj_aa_specs + adj_syn_specs, r_ha, 3.3, 30.0)

        h_na_tr = np.hstack([eval_harmonic_pair_design(Xa[tr], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        h_na_te = np.hstack([eval_harmonic_pair_design(Xa[te], tbl_tr, i, j) for i, j in nonadj_pairs]) / np.sqrt(120.0)
        _, r_nah = fit_eval([b_tr, h_adj_tr, spa_tr, h_na_tr], [b_te, h_adj_te, spa_te, h_na_te])
        spn_tr, spn_te = screen(nonadj_aa_specs, r_nah, 3.5, 35.0)
        ll_v3, _ = fit_eval([b_tr, h_adj_tr, spa_tr, h_na_tr, spn_tr], [b_te, h_adj_te, spa_te, h_na_te, spn_te])

        out[f"train_{tr_name}_test_{te_name}_unseen_genes"] = {
            "n_tr_sites": int(tr.sum()), "n_te_sites": int(te.sum()),
            "dLL_ixnos_vs_o1": round(ll_ixnos - ll_o1, 2),
            "dLL_v3_o2_vs_o1": round(ll_v3 - ll_o1, 2),
            "dLL_v3_o2_vs_ixnos": round(ll_v3 - ll_ixnos, 2),
        }
    return out


def analyze_contrast(
    name: str,
    ds: Dict,
    seed: int = 5000,
    run_extra: bool = False,
) -> Dict:
    """Run batch-stratified O2 + O3 Harmonic/B^perp scan, B1/B2 concordance, and 5-fold CV on a 2-batch contrast."""
    print(f"\n=== [{name}] N={len(ds['X']):,} DEV sites across {ds['n_genes']:,} genes (top50={ds['top50_gene_read_share']*100:.1f}%) ===", flush=True)
    bs = build_batch_stratified(ds, min_batch_reads=6)
    print(f"  Stacked B1={bs['n_b1']:,} + B2={bs['n_b2']:,} = {len(bs['X']):,} obs ({bs['n_fe']} gene x batch FEs)", flush=True)

    o2 = scan_o2_harmonic_skat(
        bs["X"], bs["kt"], bs["nt"], bs["fe_id"], bs["n_fe"],
        bs["gene_id"], bs["n_genes"], use_qb_cap=True, gene_clustered_boot=True,
        n_boot=300, min_cell_n=15, seed=seed,
    )
    o2_top = []
    Xa = CODON_TO_AA[ds["X"]]
    o2_conc_motifs = []
    for idx in np.argsort(-o2["t_harm"])[:8]:
        i, j = o2["pairs"][idx]
        spikes = [f"{AA_20[c // 20]}-{AA_20[c % 20]}({zs:+.1f})" for c, zs, _ in o2["top_cells_all"][idx][:4]]
        o2_top.append({
            "pair": f"({i-6},{j-6})",
            "t_harm_16df": round(float(o2["t_harm"][idx]), 2),
            "p_fwer_harm": round(float(o2["p_fwer_harm"][idx]), 4),
            "t_skat_1df": round(float(o2["t_skat"][idx]), 2),
            "p_fwer_skat": round(float(o2["p_fwer_skat"][idx]), 4),
            "top_bperp_spikes": spikes,
        })
        for c, zs, _ in o2["top_cells_all"][idx][:2]:
            aa1, aa2 = c // 20, c % 20
            o2_conc_motifs.append((f"({i-6},{j-6}):{AA_20[aa1]}-{AA_20[aa2]}", (Xa[:, i] == aa1) & (Xa[:, j] == aa2)))
    print(f"  [{name} O2] rho={o2['rho_hat']:.4f} | Harm16 sig={int(np.sum(o2['p_fwer_harm']<=0.05))}/21 | SKAT1 sig={int(np.sum(o2['p_fwer_skat']<=0.05))}/21", flush=True)
    for r in o2_top[:5]:
        print(f"    {r['pair']:7s}: Harm16={r['t_harm_16df']:6.1f} (p={r['p_fwer_harm']:.4f}) | SKAT1={r['t_skat_1df']:8.1f} (p={r['p_fwer_skat']:.4f}) | {r['top_bperp_spikes']}", flush=True)

    o2_conc = compute_b1_b2_concordance(ds, o2_conc_motifs[:10], include_o2_epa_nuis=False)

    o3_epa = test_o3_triad_harmonic_skat(
        bs["X"], bs["kt"], bs["nt"], bs["fe_id"], bs["n_fe"],
        bs["gene_id"], bs["n_genes"], triad=(4, 5, 6), use_qb_cap=True, gene_clustered_boot=True,
        n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=seed + 1,
    )
    print(f"  [{name} O3 (-2,-1,0)] Harm64={o3_epa['t_harm_64df']:.1f} (p={o3_epa['p_harm_64df']:.4f}) | SKAT1={o3_epa['t_skat_1df']:.1f} (p={o3_epa['p_skat_1df']:.4f}) | top={o3_epa['top_bperp_tripeptides'][:6]}", flush=True)

    o3_conc_motifs = []
    for item in o3_epa["top_bperp_tripeptides"][:8]:
        a, b, c = item["motif"].split("-")
        ia, ib, ic = AA_20.index(a), AA_20.index(b), AA_20.index(c)
        o3_conc_motifs.append((item["motif"], (Xa[:, 4] == ia) & (Xa[:, 5] == ib) & (Xa[:, 6] == ic)))
    o3_conc = compute_b1_b2_concordance(ds, o3_conc_motifs, include_o2_epa_nuis=True)
    print(f"  [{name} B1 vs B2 Concordance] O2={sum(1 for r in o2_conc if r['concordant_sign'])}/{len(o2_conc)}, O3={sum(1 for r in o3_conc if r['concordant_sign'])}/{len(o3_conc)}", flush=True)

    cv = eval_5fold_cv_with_eb_o3(ds, seed=seed + 10)
    print(f"  [{name} 5-Fold CV] {cv['summary']}", flush=True)

    res = {
        "n_dev_sites": int(len(ds["X"])),
        "n_dev_genes": int(ds["n_genes"]),
        "top50_gene_read_share": ds["top50_gene_read_share"],
        "o2_scan": {
            "rho_hat": round(o2["rho_hat"], 4),
            "n_sig_harm16": int(np.sum(o2["p_fwer_harm"] <= 0.05)),
            "n_sig_skat1": int(np.sum(o2["p_fwer_skat"] <= 0.05)),
            "top_pairs": o2_top,
        },
        "o2_b1_b2_concordance": o2_conc,
        "o3_epa": o3_epa,
        "o3_b1_b2_concordance": o3_conc,
        "cv_5fold_eb_o3": cv,
    }

    if run_extra:
        o3_eep = test_o3_triad_harmonic_skat(
            bs["X"], bs["kt"], bs["nt"], bs["fe_id"], bs["n_fe"],
            bs["gene_id"], bs["n_genes"], triad=(3, 4, 5), use_qb_cap=True, gene_clustered_boot=True,
            n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=seed + 2,
        )
        print(f"  [{name} O3 (-3,-2,-1)] Harm64={o3_eep['t_harm_64df']:.1f} (p={o3_eep['p_harm_64df']:.4f}) | SKAT1={o3_eep['t_skat_1df']:.1f} (p={o3_eep['p_skat_1df']:.4f}) | top={o3_eep['top_bperp_tripeptides'][:5]}", flush=True)
        res["o3_eep"] = o3_eep
        res["amari_3way_dissociation"] = compute_amari_split_for_contrast(ds)
        res["cross_batch_b1_b2"] = run_cross_batch_cv(ds, seed=seed + 20)
        print(f"  [{name} Amari Split] {res['amari_3way_dissociation']}", flush=True)
        print(f"  [{name} Cross-Batch B1<->B2] {res['cross_batch_b1_b2']}", flush=True)

    return res


def main() -> None:
    t0 = time.time()
    print("=== 1. Loading sacCer3 Genome & DEV-Only Single-Exon ORFs (FIRST-LINE VAULT GUARD!) ===", flush=True)
    genome, acc_to_chr = load_saccer3_genome()
    dev_orfs, orf_counts = load_dev_single_exon_orfs(genome, acc_to_chr)
    chrom_lens = {k: len(v) for k, v in genome.items()}
    print(f"  ORF counts: {orf_counts}", flush=True)

    print("\n=== 2. Loading GSE139036 Exact Integer Read Counts (WT Mono/Diso, hel2Δ Diso, slh1Δ Diso) ===", flush=True)
    lib_files = {
        "wt_m1": ("GSM4127876_end3SM015F_plus.wig.gz", "GSM4127876_end3SM015F_minus.wig.gz"),
        "wt_m2": ("GSM4127878_end3SM023F_plus.wig.gz", "GSM4127878_end3SM023F_minus.wig.gz"),
        "wt_d1": ("GSM4127880_end3SM015Fd_plus.wig.gz", "GSM4127880_end3SM015Fd_minus.wig.gz"),
        "wt_d2": ("GSM4127882_end3SM023Fd_plus.wig.gz", "GSM4127882_end3SM023Fd_minus.wig.gz"),
        "hel2_d1": ("GSM4127881_end3SM016Fd_plus.wig.gz", "GSM4127881_end3SM016Fd_minus.wig.gz"),
        "hel2_d2": ("GSM4127883_end3SM024Fd_plus.wig.gz", "GSM4127883_end3SM024Fd_minus.wig.gz"),
        "slh1_d1": ("GSM4127884_end3SM025Fd_plus.wig.gz", "GSM4127884_end3SM025Fd_minus.wig.gz"),
        "slh1_d2": ("GSM4127885_end3SM029Fd_plus.wig.gz", "GSM4127885_end3SM029Fd_minus.wig.gz"),
    }
    libs = {}
    quanta = {}
    with tarfile.open(TAR_DISOME, "r") as tf:
        for k, (fp, fm) in lib_files.items():
            pa, qp = load_wig_integer_counts(tf, fp, chrom_lens)
            ma, qm = load_wig_integer_counts(tf, fm, chrom_lens)
            libs[k] = (pa, ma)
            tot_r = sum(int(a.sum()) for a in pa.values()) + sum(int(a.sum()) for a in ma.values())
            quanta[k] = {"reads": tot_r, "q_plus": round(qp, 6), "q_minus": round(qm, 6)}
            print(f"  [{k:7s}] exact recovered reads={tot_r:,} (q={qp:.6f})", flush=True)

    cal_wt_mono = calibrate_asite_offset(dev_orfs, libs["wt_m1"][0], libs["wt_m1"][1])
    cal_wt_diso = calibrate_asite_offset(dev_orfs, libs["wt_d1"][0], libs["wt_d1"][1])
    print(f"  Calibration WT_Mono={cal_wt_mono['calibrated_asite_delta_nt']:+d} nt ({cal_wt_mono['frame_periodicity']*100:.1f}%) | WT_Diso={cal_wt_diso['calibrated_asite_delta_nt']:+d} nt ({cal_wt_diso['frame_periodicity']*100:.1f}%)", flush=True)
    delta = cal_wt_diso["calibrated_asite_delta_nt"]

    # 3. Built-in Replicate Nulls (WT_diso_1 vs WT_diso_2, WT_mono_1 vs WT_mono_2)
    print("\n=== 3. Real-Data Replicate Nulls (WT_diso_1 vs WT_diso_2 & WT_mono_1 vs WT_mono_2) ===", flush=True)
    rep_nulls = {}
    for nname, l1, l2, s0 in [
        ("WT_diso_rep1_vs_rep2", libs["wt_d1"], libs["wt_d2"], 7010),
        ("WT_mono_rep1_vs_rep2", libs["wt_m1"], libs["wt_m2"], 7020),
    ]:
        dsn = extract_single_pair(dev_orfs, l1, l2, delta=delta, min_tot_reads=10)
        o2n = scan_o2_harmonic_skat(dsn["X"], dsn["kt"], dsn["nt"], dsn["gene_id"], dsn["n_genes"], dsn["gene_id"], dsn["n_genes"], n_boot=300, min_cell_n=15, seed=s0)
        o3n = test_o3_triad_harmonic_skat(dsn["X"], dsn["kt"], dsn["nt"], dsn["gene_id"], dsn["n_genes"], dsn["gene_id"], dsn["n_genes"], triad=(4, 5, 6), n_boot=300, min_cell_n=15, z2_thresh=3.0, seed=s0 + 1)
        rep_nulls[nname] = {
            "n_dev_sites": int(len(dsn["X"])), "n_dev_genes": int(dsn["n_genes"]),
            "o2_max_harm16": round(float(np.max(o2n["t_harm"])), 2), "o2_n_sig_harm16": int(np.sum(o2n["p_fwer_harm"] <= 0.05)),
            "o2_max_skat1": round(float(np.max(o2n["t_skat"])), 2), "o2_n_sig_skat1": int(np.sum(o2n["p_fwer_skat"] <= 0.05)),
            "o3_harm64": o3n["t_harm_64df"], "o3_p_harm64": o3n["p_harm_64df"],
            "o3_skat1": o3n["t_skat_1df"], "o3_p_skat1": o3n["p_skat_1df"],
        }
        print(f"  [{nname}] N={len(dsn['X']):,} | O2: Harm16={rep_nulls[nname]['o2_max_harm16']} (sig={rep_nulls[nname]['o2_n_sig_harm16']}/21), SKAT={rep_nulls[nname]['o2_max_skat1']} (sig={rep_nulls[nname]['o2_n_sig_skat1']}/21) | O3: Harm64={o3n['t_harm_64df']} (p={o3n['p_harm_64df']}), SKAT={o3n['t_skat_1df']} (p={o3n['p_skat_1df']})", flush=True)

    # 4. Contrast 1: WT Disome vs WT Monosome + Offset Sensitivity Check (Diso +15 vs Mono +12)
    ds_wt_dvm = extract_paired_cohort(dev_orfs, libs["wt_d1"], libs["wt_d2"], libs["wt_m1"], libs["wt_m2"], delta_t=delta, delta_c=delta, min_tot_reads=15)
    res_wt_dvm = analyze_contrast("WT_Disome_vs_WT_Monosome", ds_wt_dvm, seed=8000, run_extra=True)

    print("\n=== 4b. Anti-Mirage Offset Sensitivity Check: Diso(+15 nt) vs Mono(+12 nt) ===", flush=True)
    ds_shift = extract_paired_cohort(dev_orfs, libs["wt_d1"], libs["wt_d2"], libs["wt_m1"], libs["wt_m2"], delta_t=delta + 3, delta_c=delta, min_tot_reads=15)
    o2_shift = scan_o2_harmonic_skat(ds_shift["X"], ds_shift["kt"], ds_shift["nt"], ds_shift["gene_id"], ds_shift["n_genes"], ds_shift["gene_id"], ds_shift["n_genes"], n_boot=250, min_cell_n=15, seed=8100)
    cv_shift = eval_5fold_cv_with_eb_o3(ds_shift, seed=8110)
    shift_top = [{"pair": f"({o2_shift['pairs'][idx][0]-6},{o2_shift['pairs'][idx][1]-6})", "t_harm_16df": round(float(o2_shift["t_harm"][idx]), 2), "t_skat_1df": round(float(o2_shift["t_skat"][idx]), 2)} for idx in np.argsort(-o2_shift["t_harm"])[:4]]
    print(f"  [Diso(+15) vs Mono(+12)] N={len(ds_shift['X']):,} | O2 sig Harm={int(np.sum(o2_shift['p_fwer_harm']<=0.05))}/21 | top={shift_top}", flush=True)
    print(f"  [Diso(+15) vs Mono(+12) CV] {cv_shift['summary']}", flush=True)

    # 5. Contrast 2: RQC-Cleared Collisions — hel2Δ Disome vs WT Disome & slh1Δ Disome vs WT Disome
    ds_hel2 = extract_paired_cohort(dev_orfs, libs["hel2_d1"], libs["hel2_d2"], libs["wt_d1"], libs["wt_d2"], delta_t=delta, delta_c=delta, min_tot_reads=12)
    res_hel2 = analyze_contrast("hel2d_Disome_vs_WT_Disome", ds_hel2, seed=8200, run_extra=False)

    ds_slh1 = extract_paired_cohort(dev_orfs, libs["slh1_d1"], libs["slh1_d2"], libs["wt_d1"], libs["wt_d2"], delta_t=delta, delta_c=delta, min_tot_reads=12)
    res_slh1 = analyze_contrast("slh1d_Disome_vs_WT_Disome", ds_slh1, seed=8400, run_extra=False)

    # Hel2 vs Slh1 concordance on top hel2Δ spikes!
    Xa_s = CODON_TO_AA[ds_slh1["X"]]
    Z1_s = encode_order1_design(ds_slh1["X"], mode="codon")
    ms0 = fit_cond_binomial_with_gene_fe(Z1_s, ds_slh1["kt"], ds_slh1["nt"], ds_slh1["gene_id"], ds_slh1["n_genes"], np.minimum(ds_slh1["nt"], 25.0), ridge=20.0, max_iter=6)
    ws, _ = estimate_qb_weights(ds_slh1["kt"], ds_slh1["nt"], ms0["p"])
    ms1 = fit_cond_binomial_with_gene_fe(Z1_s, ds_slh1["kt"], ds_slh1["nt"], ds_slh1["gene_id"], ds_slh1["n_genes"], ws, ridge=20.0, max_iter=8)
    rs_resid = ws * (ds_slh1["kt"] / np.maximum(ds_slh1["nt"], 1.0) - ms1["p"])
    hel2_vs_slh1 = []
    for row in res_hel2["o2_b1_b2_concordance"][:8]:
        pair_s, motif_s = row["motif"].split(":")
        pi, pj = [int(v) + 6 for v in pair_s.strip("()").split(",")]
        aa1, aa2 = [AA_20.index(a) for a in motif_s.split("-")]
        ind = ((Xa_s[:, pi] == aa1) & (Xa_s[:, pj] == aa2)).astype(np.float64)
        xc = ind - float(ind.mean())
        gs = np.bincount(ds_slh1["gene_id"], weights=xc * rs_resid, minlength=ds_slh1["n_genes"])
        z_slh1 = round(float(np.sum(gs) / np.sqrt(max(float(np.sum(gs * gs)), 1e-12))), 2)
        hel2_vs_slh1.append({"motif": row["motif"], "hel2_z_B1": row["z_B1"], "hel2_z_B2": row["z_B2"], "slh1_z": z_slh1})

    # 6. Cross-Mechanism Specificity Matrix vs Yeast eIF5A (GSE89704)
    print("\n=== 6. Cross-Mechanism Specificity Matrix (Disome Collisions & RQC vs Yeast eIF5A) ===", flush=True)
    eif_libs = {}
    with tarfile.open(TAR_EIF5A, "r") as tf:
        for k, (fp, fm) in [
            ("WT1", ("GSM2387084_WT1HS_plus.wig.gz", "GSM2387084_WT1HS_minus.wig.gz")),
            ("WT2", ("GSM2532891_WT2HS_plus.wig.gz", "GSM2532891_WT2HS_minus.wig.gz")),
            ("d1", ("GSM2387085_eIF5Ad1HS_plus.wig.gz", "GSM2387085_eIF5Ad1HS_minus.wig.gz")),
            ("d2", ("GSM2532892_eIF5Ad2HS_plus.wig.gz", "GSM2532892_eIF5Ad2HS_minus.wig.gz")),
        ]:
            eif_libs[k] = (load_wig_integer_counts(tf, fp, chrom_lens)[0], load_wig_integer_counts(tf, fm, chrom_lens)[0])
    eif_cal = calibrate_asite_offset(dev_orfs, eif_libs["WT1"][0], eif_libs["WT1"][1])
    ds_eif_raw = extract_codon_window_dataset(dev_orfs, eif_libs, eif_cal["calibrated_asite_delta_nt"], min_tot_reads=20)
    ds_eif = {"X": ds_eif_raw["X"], "gene_id": ds_eif_raw["gene_id"], "n_genes": ds_eif_raw["n_genes"], "kt": ds_eif_raw["k_eif5ad"], "nt": ds_eif_raw["n_tot"]}

    prof_eif = fit_universal_harmonic_profile(ds_eif)
    spec_matrix = {}
    for cname, cds in [("WT_Diso_vs_Mono", ds_wt_dvm), ("hel2d_vs_WT_Diso", ds_hel2), ("slh1d_vs_WT_Diso", ds_slh1)]:
        pc = fit_universal_harmonic_profile(cds)
        r2, p2 = pearsonr(prof_eif["beta_o2_48"], pc["beta_o2_48"])
        r3, p3 = pearsonr(prof_eif["beta_o3_64"], pc["beta_o3_64"])
        z_eif_to_c = eval_zeroshot_transfer_z(prof_eif["beta_o2_48"], prof_eif["beta_o3_64"], cds)
        z_c_to_eif = eval_zeroshot_transfer_z(pc["beta_o2_48"], pc["beta_o3_64"], ds_eif)
        spec_matrix[cname] = {
            "vs_eIF5A_o2_48_r": round(float(r2), 4), "vs_eIF5A_o2_48_p": float(f"{p2:.2e}"),
            "vs_eIF5A_o3_64_r": round(float(r3), 4), "vs_eIF5A_o3_64_p": float(f"{p3:.2e}"),
            "zeroshot_eIF5A_to_target": z_eif_to_c,
            "zeroshot_target_to_eIF5A": z_c_to_eif,
        }
        print(f"  [eIF5A <-> {cname:16s}] O2_48 r={r2:+.3f} (p={p2:.2e}) | O3_64 r={r3:+.3f} (p={p3:.2e}) | eIF->tgt={z_eif_to_c} | tgt->eIF={z_c_to_eif}", flush=True)

    # Also Hel2 <-> Slh1 correlation
    p_hel2 = fit_universal_harmonic_profile(ds_hel2)
    p_slh1 = fit_universal_harmonic_profile(ds_slh1)
    r2_hs, p2_hs = pearsonr(p_hel2["beta_o2_48"], p_slh1["beta_o2_48"])
    r3_hs, p3_hs = pearsonr(p_hel2["beta_o3_64"], p_slh1["beta_o3_64"])
    spec_matrix["hel2d_vs_slh1d_RQC_concordance"] = {
        "o2_48_r": round(float(r2_hs), 4), "o2_48_p": float(f"{p2_hs:.2e}"),
        "o3_64_r": round(float(r3_hs), 4), "o3_64_p": float(f"{p3_hs:.2e}"),
        "top_motif_z_comparison": hel2_vs_slh1,
    }
    print(f"  [hel2Δ <-> slh1Δ RQC] O2_48 r={r2_hs:+.3f} (p={p2_hs:.2e}) | O3_64 r={r3_hs:+.3f} (p={p3_hs:.2e})", flush=True)

    out = {
        "elapsed_sec": round(time.time() - t0, 1),
        "orf_counts": orf_counts,
        "library_quanta": quanta,
        "cal_wt_mono": cal_wt_mono,
        "cal_wt_diso": cal_wt_diso,
        "replicate_nulls": rep_nulls,
        "WT_Disome_vs_WT_Monosome": res_wt_dvm,
        "offset_sensitivity_diso15_vs_mono12": {
            "n_dev_sites": int(len(ds_shift["X"])),
            "o2_n_sig_harm16": int(np.sum(o2_shift["p_fwer_harm"] <= 0.05)),
            "o2_top_pairs": shift_top,
            "cv_5fold_summary": cv_shift["summary"],
        },
        "hel2d_Disome_vs_WT_Disome": res_hel2,
        "slh1d_Disome_vs_WT_Disome": res_slh1,
        "cross_mechanism_specificity": spec_matrix,
    }
    out_path = RESULTS_DIR / "v04_ribo_disome_discovery_dev.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()

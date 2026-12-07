#!/usr/bin/env python3
"""
Step 2: Deterministic homology- and protein-disjoint DEV / VAL_DEV / VAULT_FINAL
splits + CP0 N_eff diagnostics for WEFT-PepBind v0.2.

Zero outcome/epistasis statistics are computed or inspected here.
VAL_DEV and VAULT_FINAL rows are written to processed TSVs strictly in scratch/
and remain sealed during all SANDBOX analysis.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

AA20 = "ACDEFGHIKLMNPQRSTVWY"
AA_SET = set(AA20)

ROOT = Path(__file__).resolve().parents[4]
RAW_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/raw"
PROC_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/processed"
SPLIT_DIR = ROOT / "workspaces/tier2_lab/16_weft_pepbind/splits"

RAW_FILES = {
    "sarkizova_moesm3": RAW_DIR / "Sarkizova_MOESM3_ESM.xlsx",
    "pxd046825_mzid": RAW_DIR / "PXD046825_peptides_1_1_0.mzid.gz",
    "pxd046825_sdrf": RAW_DIR / "PXD046825_sdrf.tsv",
    "pxd042089_peptides": RAW_DIR / "PXD042089_PeptideGroups.txt",
    "pxd042089_expdesign": RAW_DIR / "PXD042089_ExpDesign.txt",
}


class UnionFind:
    def __init__(self, n: int):
        self.parent = list(range(n))
        self.size = [1] * n

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.size[ra] < self.size[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        self.size[ra] += self.size[rb]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _col_idx(ref: str) -> int:
    m = re.match(r"([A-Z]+)", ref)
    idx = 0
    for ch in m.group(1):
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def cluster_9mers(seqs: list[str], proteins_list: list[list[str]]) -> tuple[np.ndarray, dict]:
    """
    Exact connected components where two 9-mers are linked if:
      (a) they share any protein/gene symbol accession, OR
      (b) Hamming distance <= 2 (>= 7/9 = 77.8% AA identity, stronger than <= 70%).
    """
    n = len(seqs)
    uf = UnionFind(n)

    # (a) Exact protein / gene-symbol union
    prot_owner: dict[str, int] = {}
    for i, prots in enumerate(proteins_list):
        for p in prots:
            if not p:
                continue
            if p in prot_owner:
                uf.union(i, prot_owner[p])
            else:
                prot_owner[p] = i

    # (b) Exact Hamming <= 2 via 3-block pigeonhole index (each block len 3)
    b0: dict[str, list[int]] = defaultdict(list)
    b1: dict[str, list[int]] = defaultdict(list)
    b2: dict[str, list[int]] = defaultdict(list)
    for i, s in enumerate(seqs):
        b0[s[0:3]].append(i)
        b1[s[3:6]].append(i)
        b2[s[6:9]].append(i)

    def _check_bucket(bucket_dict: dict[str, list[int]]) -> None:
        for idxs in bucket_dict.values():
            m = len(idxs)
            if m <= 1:
                continue
            for a_i in range(m):
                u = idxs[a_i]
                su = seqs[u]
                for b_i in range(a_i + 1, m):
                    v = idxs[b_i]
                    if uf.find(u) == uf.find(v):
                        continue
                    sv = seqs[v]
                    # Hamming distance <= 2 check
                    mm = 0
                    for pos in range(9):
                        if su[pos] != sv[pos]:
                            mm += 1
                            if mm > 2:
                                break
                    if mm <= 2:
                        uf.union(u, v)

    _check_bucket(b0)
    _check_bucket(b1)
    _check_bucket(b2)

    roots = np.array([uf.find(i) for i in range(n)], dtype=np.int64)
    _, cl_ids = np.unique(roots, return_inverse=True)
    sizes = np.bincount(cl_ids)
    info = {
        "n_unique_peptides": int(n),
        "n_clusters": int(len(sizes)),
        "max_cluster_size": int(sizes.max()) if n else 0,
        "max_cluster_frac": float(sizes.max() / n) if n else 0.0,
    }
    return cl_ids, info


def cluster_qpisa(seqs: list[str], proteins_list: list[list[str]]) -> tuple[np.ndarray, dict]:
    """
    Union two tryptic+ peptides if:
      (a) they share any Master Protein Accession, OR
      (b) they share an identical 6-mer N-terminal cleavage window seq[:6], OR
      (c) they share any 8-mer substring anywhere in the peptide.
    """
    n = len(seqs)
    uf = UnionFind(n)

    prot_owner: dict[str, int] = {}
    for i, prots in enumerate(proteins_list):
        for p in prots:
            if not p:
                continue
            if p in prot_owner:
                uf.union(i, prot_owner[p])
            else:
                prot_owner[p] = i

    w6_owner: dict[str, int] = {}
    k8_owner: dict[str, int] = {}
    for i, s in enumerate(seqs):
        w6 = s[:6]
        if w6 in w6_owner:
            uf.union(i, w6_owner[w6])
        else:
            w6_owner[w6] = i
        L = len(s)
        for j in range(L - 7):
            k8 = s[j : j + 8]
            if k8 in k8_owner:
                uf.union(i, k8_owner[k8])
            else:
                k8_owner[k8] = i

    roots = np.array([uf.find(i) for i in range(n)], dtype=np.int64)
    _, cl_ids = np.unique(roots, return_inverse=True)
    sizes = np.bincount(cl_ids)
    info = {
        "n_unique_peptides": int(n),
        "n_clusters": int(len(sizes)),
        "max_cluster_size": int(sizes.max()) if n else 0,
        "max_cluster_frac": float(sizes.max() / n) if n else 0.0,
    }
    return cl_ids, info


def assign_splits(
    cohort_name: str,
    seqs: list[str],
    cl_ids: np.ndarray,
    frac_dev: float = 0.45,
    frac_val: float = 0.275,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Deterministically assign cluster_ids -> DEV / VAL_DEV / VAULT_FINAL
    using sha256(WEFT_PEPBIND_V02:<cohort>:<min_seq_in_cluster>).
    """
    cl_min_seq: dict[int, str] = {}
    cl_count: Counter[int] = Counter()
    for s, c in zip(seqs, cl_ids):
        ci = int(c)
        cl_count[ci] += 1
        if ci not in cl_min_seq or s < cl_min_seq[ci]:
            cl_min_seq[ci] = s

    ranked = []
    for ci, mseq in cl_min_seq.items():
        digest = hashlib.sha256(f"WEFT_PEPBIND_V02:{cohort_name}:{mseq}".encode()).hexdigest()
        ranked.append((digest, ci))
    ranked.sort()

    total_n = len(seqs)
    dev_target = frac_dev * total_n
    val_target = (frac_dev + frac_val) * total_n

    cl_to_split: dict[int, str] = {}
    cl_to_dense: dict[int, int] = {}
    cum = 0
    for dense_idx, (_, ci) in enumerate(ranked):
        cl_to_dense[ci] = dense_idx
        if cum < dev_target:
            cl_to_split[ci] = "DEV"
        elif cum < val_target:
            cl_to_split[ci] = "VAL_DEV"
        else:
            cl_to_split[ci] = "VAULT_FINAL"
        cum += cl_count[ci]

    splits = np.array([cl_to_split[int(c)] for c in cl_ids], dtype=object)
    dense_cl = np.array([cl_to_dense[int(c)] for c in cl_ids], dtype=np.int64)
    return splits, dense_cl


def cp0_metrics_for_clusters(cl_ids_dev: np.ndarray, arm_dev: np.ndarray | None = None) -> dict:
    n = int(len(cl_ids_dev))
    if n == 0:
        return {
            "N": 0, "C": 0, "N_eff_worst": 0.0, "N_eff_rho01": 0.0,
            "max_cl": 0, "mde80_vhse_r2": None, "mde80_skat_r2": None, "status": "UNDERPOWERED_CP0",
        }
    _, inv = np.unique(cl_ids_dev, return_inverse=True)
    sizes = np.bincount(inv).astype(float)
    n_sum = float(sizes.sum())
    sq_sum = float(np.sum(sizes ** 2))
    n_eff_worst = (n_sum ** 2) / sq_sum
    deff_rho01 = 1.0 + 0.10 * ((sq_sum / n_sum) - 1.0)
    n_eff_rho01 = n_sum / deff_rho01
    c = int(len(sizes))
    out: dict = {
        "N": n,
        "C": c,
        "N_eff_worst": round(float(n_eff_worst), 1),
        "N_eff_rho01": round(float(n_eff_rho01), 1),
        "max_cl": int(sizes.max()),
    }
    if arm_dev is not None:
        n1 = int(np.sum(arm_dev == 1))
        n0 = int(np.sum(arm_dev == 0))
        p = n1 / n
        bal = 4.0 * p * (1.0 - p)
        n_eff_w2 = n_eff_worst * bal
        n_eff_r2 = n_eff_rho01 * bal
        out["n_arm0"] = n0
        out["n_arm1"] = n1
        out["N_eff_worst"] = round(float(n_eff_w2), 1)
        out["N_eff_rho01"] = round(float(n_eff_r2), 1)
        eff_worst = n_eff_w2
        eff_rho01 = n_eff_r2
    else:
        eff_worst = n_eff_worst
        eff_rho01 = n_eff_rho01

    if eff_worst >= 1000.0 or (c >= 1000 and eff_rho01 >= 2000.0):
        status = "PASS_CP0"
    elif eff_worst >= 800.0:
        status = "BORDERLINE_CP0"
    else:
        status = "UNDERPOWERED_CP0"

    mde_base = eff_rho01 if (c >= 1000 and eff_rho01 >= 2000.0 and eff_worst < 1000.0) else eff_worst
    out["mde80_vhse_r2"] = round(float(44.3 / max(mde_base, 1.0)), 4)
    out["mde80_skat_r2"] = round(float(17.5 / max(mde_base, 1.0)), 4)
    out["status"] = status
    return out


def verify_zero_leakage(df: pd.DataFrame, seq_col: str, prot_col: str = "proteins") -> None:
    split_sets = {}
    for sp in ("DEV", "VAL_DEV", "VAULT_FINAL"):
        sub = df[df["split"] == sp]
        seqs = set(sub[seq_col].astype(str))
        prots = set()
        for pstr in sub[prot_col].fillna("").astype(str):
            for tok in pstr.split("|"):
                if tok:
                    prots.add(tok)
        cls = set(sub["cluster_id"].astype(int))
        split_sets[sp] = (seqs, prots, cls)
    names = ("DEV", "VAL_DEV", "VAULT_FINAL")
    for i in range(3):
        for j in range(i + 1, 3):
            a, b = names[i], names[j]
            assert not (split_sets[a][0] & split_sets[b][0]), f"Sequence overlap {a} vs {b}"
            assert not (split_sets[a][1] & split_sets[b][1]), f"Protein overlap {a} vs {b}"
            assert not (split_sets[a][2] & split_sets[b][2]), f"Cluster overlap {a} vs {b}"


def load_sarkizova(alleles: list[str]) -> dict[str, pd.DataFrame]:
    path = RAW_FILES["sarkizova_moesm3"]
    out = {}
    with zipfile.ZipFile(path) as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rmap = {r.attrib["Id"]: r.attrib["Target"] for r in rels}
        smap = {
            s.attrib["name"]: "xl/" + rmap[s.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]]
            for s in wb.findall(".//m:sheet", ns)
        }
        ss_root = ET.fromstring(z.read("xl/sharedStrings.xml"))
        ss = ["".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")) for si in ss_root]

        for allele in alleles:
            if allele not in smap:
                continue
            wf = smap[allele]
            header_map = {}
            rows = []
            with z.open(wf) as f:
                for ev, el in ET.iterparse(f, events=("end",)):
                    if el.tag.endswith("}row"):
                        row_d = {}
                        for c in el:
                            ci = _col_idx(c.attrib["r"])
                            t = c.attrib.get("t", "")
                            v = c.find("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}v")
                            if v is not None and v.text is not None:
                                row_d[ci] = ss[int(v.text)] if t == "s" else v.text
                        if not header_map:
                            header_map = {val: idx for idx, val in row_d.items()}
                        else:
                            seq = str(row_d.get(header_map["sequence"], "")).strip().upper()
                            if len(seq) == 9 and set(seq).issubset(AA_SET):
                                acc = str(row_d.get(header_map["accession_number"], "")).strip()
                                gene = str(row_d.get(header_map.get("hg19.kgXref.geneSymbol", -1), "")).strip()
                                accs = str(row_d.get(header_map.get("accession_numbers", -1), "")).strip()
                                prot_tokens = [x for x in (accs.split("|") + [acc, gene]) if x and x != "nan"]
                                rows.append((seq, "|".join(sorted(set(prot_tokens)))))
                        el.clear()
            # Deduplicate exact sequences while merging protein tokens
            merged: dict[str, set[str]] = defaultdict(set)
            for seq, pstr in rows:
                for tok in pstr.split("|"):
                    if tok:
                        merged[seq].add(tok)
            recs = [{"sequence": seq, "proteins": "|".join(sorted(ps))} for seq, ps in sorted(merged.items())]
            out[allele] = pd.DataFrame(recs)
    return out


def load_pxd046825() -> pd.DataFrame:
    sdrf = pd.read_csv(RAW_FILES["pxd046825_sdrf"], sep="\t")
    file_to_cond = {}
    for _, r in sdrf.iterrows():
        fn = str(r["comment[data file]"]).strip().replace(".raw", "")
        sn = str(r["source name"]).strip()
        file_to_cond[fn] = "-".join(sn.split("-")[:2])

    ns = "{http://psidev.info/psi/pi/mzIdentML/1.1}"
    sd_map, pep_map, db_map, ev_map = {}, {}, {}, {}
    cond_seq_prots: dict[tuple[str, str], set[str]] = defaultdict(set)

    with gzip.open(RAW_FILES["pxd046825_mzid"], "rb") as f:
        for ev, el in ET.iterparse(f, events=("end",)):
            tag = el.tag
            if tag == ns + "SpectraData":
                base = (el.attrib.get("location", "") or el.attrib.get("name", "")).replace("\\", "/").split("/")[-1].replace(".mgf", "")
                sd_map[el.attrib["id"]] = base
            elif tag == ns + "DBSequence":
                raw_acc = el.attrib.get("accession", "")
                is_dec_acc = raw_acc.lower().startswith("rev_") or ("DECOY" in raw_acc.upper())
                parts = raw_acc.split("|")
                acc = parts[1] if (is_dec_acc and len(parts) >= 2) else parts[0]
                db_map[el.attrib["id"]] = (is_dec_acc, acc)
            elif tag == ns + "Peptide":
                pep_map[el.attrib["id"]] = el.findtext(ns + "PeptideSequence") or ""
            elif tag == ns + "PeptideEvidence":
                is_dec_attr = el.attrib.get("isDecoy", "false").lower() in ("true", "1")
                db_ref = el.attrib.get("dBSequence_ref", "")
                is_dec_acc, acc = db_map.get(db_ref, (False, db_ref))
                ev_map[el.attrib["id"]] = (is_dec_attr or is_dec_acc, acc)
            elif tag == ns + "SpectrumIdentificationResult":
                fn = sd_map.get(el.attrib.get("spectraData_ref", ""), "")
                cond = file_to_cond.get(fn, "UNMAPPED")
                if cond != "UNMAPPED":
                    for sii in el.findall(ns + "SpectrumIdentificationItem"):
                        if sii.attrib.get("rank") == "1" and sii.attrib.get("passThreshold", "true").lower() in ("true", "1"):
                            ev_infos = [ev_map.get(er.attrib.get("peptideEvidence_ref"), (False, "")) for er in sii.findall(ns + "PeptideEvidenceRef")]
                            if any(d for d, _ in ev_infos):
                                continue
                            seq = pep_map.get(sii.attrib.get("peptide_ref"), "").strip().upper()
                            if len(seq) == 9 and set(seq).issubset(AA_SET):
                                for _, acc in ev_infos:
                                    if acc:
                                        cond_seq_prots[(cond, seq)].add(acc)
                el.clear()

    recs = [
        {"condition": cond, "sequence": seq, "proteins": "|".join(sorted(prots))}
        for (cond, seq), prots in sorted(cond_seq_prots.items())
    ]
    return pd.DataFrame(recs)


def load_qpisa() -> pd.DataFrame:
    df = pd.read_csv(RAW_FILES["pxd042089_peptides"], sep="\t", low_memory=False)
    ann_parts = df["Annotated Sequence"].astype(str).str.split(".", expand=True)
    n_flank_ok = ann_parts[0].str.len() == 3
    flank_n = ann_parts[0].str[1:-1]
    flank_c = ann_parts[2].str[1:-1]
    last_aa = df["Sequence"].astype(str).str[-1]
    sel_tryptic = flank_n.isin(["R", "K"]) & last_aa.isin(["R", "K"])
    sel_termini = ((flank_n == "-") & last_aa.isin(["R", "K"])) | ((flank_c == "-") & flank_n.isin(["R", "K"]))
    sel_orig = n_flank_ok & (sel_tryptic | sel_termini)

    ab_cols = [
        "Abundance F1 131C Sample Ce_DPF3_240min_S07",
        "Abundance F1 132N Sample Ce_DPF3_240min_S08",
        "Abundance F1 132C Sample Ce_DPF3_240min_S09",
        "Abundance F1 133N Sample Hs_DPP4_240min_S10",
        "Abundance F1 133C Sample Hs_DPP4_240min_S11",
        "Abundance F1 134N Sample Hs_DPP4_240min_S12",
        "Abundance F1 126 Sample no_enzyme_0min_S01",
        "Abundance F1 127N Sample no_enzyme_0min_S02",
        "Abundance F1 127C Sample no_enzyme_0min_S03",
        "Abundance F1 128N Sample no_enzyme_0min_S04",
        "Abundance F1 130C Sample no_enzyme_0min_S05",
        "Abundance F1 131N Sample no_enzyme_0min_S06",
    ]

    sub_all = df.loc[n_flank_ok].copy()
    mat = np.log2(sub_all[ab_cols].replace(0, np.nan).astype(float))
    # Median centering across all n_flank_ok peptides (matching einprot center.median normalization)
    ch_med = mat.median(axis=0)
    mat_norm = mat.sub(ch_med, axis=1)
    row_mean = mat_norm.mean(axis=1)

    keep = sel_orig.loc[sub_all.index] & mat_norm.notna().all(axis=1) & (row_mean > -4.7)
    sub = sub_all.loc[keep, ["Sequence", "Master Protein Accessions"]].copy()
    sub["row_mean"] = row_mean.loc[keep].values
    sub["log2_dpf3"] = mat_norm.loc[keep, ab_cols[0:3]].mean(axis=1).values
    sub["log2_dpp4"] = mat_norm.loc[keep, ab_cols[3:6]].mean(axis=1).values
    sub["log2_noenz123"] = mat_norm.loc[keep, ab_cols[6:9]].mean(axis=1).values
    sub["log2_noenz456"] = mat_norm.loc[keep, ab_cols[9:12]].mean(axis=1).values
    sub["y_dpf3"] = sub["log2_dpf3"] - sub["log2_noenz123"]
    sub["y_dpp4"] = sub["log2_dpp4"] - sub["log2_noenz456"]

    sub["Sequence"] = sub["Sequence"].astype(str).str.strip().str.upper()
    sub = sub[sub["Sequence"].apply(lambda s: len(s) >= 6 and set(s).issubset(AA_SET))].copy()
    # Deduplicate by max row_mean (matching determineSpecificity_dpp4.r line 32)
    sub = sub.sort_values("row_mean", ascending=False).drop_duplicates("Sequence").sort_values("Sequence").reset_index(drop=True)
    sub["proteins"] = sub["Master Protein Accessions"].fillna("").astype(str).apply(
        lambda x: "|".join(sorted({p.strip() for p in x.split(";") if p.strip()}))
    )
    return sub[["Sequence", "proteins", "y_dpp4", "y_dpf3", "row_mean"]]


def main() -> None:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    SPLIT_DIR.mkdir(parents=True, exist_ok=True)

    # First verify cluster sizes on qPISA before locking
    qpisa = load_qpisa()
    q_seqs = qpisa["Sequence"].tolist()
    q_prots = [p.split("|") if p else [] for p in qpisa["proteins"].tolist()]
    q_cl, q_info = cluster_qpisa(q_seqs, q_prots)
    print("qPISA clustering check:", q_info)
    if q_info["max_cluster_frac"] > 0.10:
        raise RuntimeError(f"STOPPING: qPISA clustering collapsed {q_info['max_cluster_frac']:.3f} into one component!")

    # Load Sarkizova top deep alleles + B4402/B4403
    sark_alleles = ["C1502", "A0207", "B4901", "C1601", "B1501", "A0201", "A1101", "B0702", "B4402", "B4403"]
    sark_data = load_sarkizova(sark_alleles)

    # Load PXD046825
    pxd_df = load_pxd046825()

    manifest = {
        "raw_sha256": {k: sha256_file(v) for k, v in RAW_FILES.items()},
        "cohorts": {},
        "processed_sha256": {},
    }

    # 1. Process qPISA cohort
    q_splits, q_dense = assign_splits("qpisa_pxd042089", q_seqs, q_cl)
    qpisa_out = qpisa.copy()
    qpisa_out["cluster_id"] = q_dense
    qpisa_out["split"] = q_splits
    q_path = PROC_DIR / "qpisa_pxd042089.tsv"
    verify_zero_leakage(qpisa_out, "Sequence")
    qpisa_out.to_csv(q_path, sep="\t", index=False)
    manifest["processed_sha256"]["qpisa_pxd042089.tsv"] = sha256_file(q_path)
    dev_mask = q_splits == "DEV"
    split_counts = dict(Counter(q_splits.tolist()))
    len8_dev = int((qpisa_out.loc[dev_mask, "Sequence"].str.len() >= 8).sum())
    manifest["cohorts"]["qpisa_pxd042089"] = {
        "clustering": q_info,
        "split_counts": split_counts,
        "dev_cp0": cp0_metrics_for_clusters(q_dense[dev_mask]),
        "dev_len8_N": len8_dev,
    }
    print("qPISA CP0:", manifest["cohorts"]["qpisa_pxd042089"]["dev_cp0"], "len8_dev:", len8_dev)

    # 2. Process Sarkizova single alleles
    for allele, df_a in sark_data.items():
        seqs = df_a["sequence"].tolist()
        prots = [p.split("|") if p else [] for p in df_a["proteins"].tolist()]
        cl, info = cluster_9mers(seqs, prots)
        splits, dense = assign_splits(f"sarkizova_{allele}", seqs, cl)
        out_df = df_a.copy()
        out_df["cluster_id"] = dense
        out_df["split"] = splits
        fname = f"sarkizova_{allele}.tsv"
        fpath = PROC_DIR / fname
        verify_zero_leakage(out_df, "sequence")
        out_df.to_csv(fpath, sep="\t", index=False)
        manifest["processed_sha256"][fname] = sha256_file(fpath)
        dm = splits == "DEV"
        cp0 = cp0_metrics_for_clusters(dense[dm])
        manifest["cohorts"][f"sarkizova_{allele}"] = {
            "clustering": info,
            "split_counts": dict(Counter(splits.tolist())),
            "dev_cp0": cp0,
        }
        print(f"Sarkizova {allele} CP0:", cp0)

    # 3. Process Sarkizova B4402 vs B4403 two-arm cohort (cluster union of peptides!)
    if "B4402" in sark_data and "B4403" in sark_data:
        df0 = sark_data["B4402"].assign(arm=0, allele="B4402")
        df1 = sark_data["B4403"].assign(arm=1, allele="B4403")
        comb = pd.concat([df0, df1], ignore_index=True)
        # Cluster on union of unique peptides so shared/homolog peptides never split across vault!
        uniq_prots: dict[str, set[str]] = defaultdict(set)
        for _, r in comb.iterrows():
            for tok in r["proteins"].split("|"):
                if tok:
                    uniq_prots[r["sequence"]].add(tok)
        u_seqs = sorted(uniq_prots.keys())
        u_prots = [sorted(uniq_prots[s]) for s in u_seqs]
        cl_u, info_u = cluster_9mers(u_seqs, u_prots)
        splits_u, dense_u = assign_splits("sarkizova_B4402_vs_B4403", u_seqs, cl_u)
        s2sp = {s: (sp, int(dc)) for s, sp, dc in zip(u_seqs, splits_u, dense_u)}
        comb["split"] = [s2sp[s][0] for s in comb["sequence"]]
        comb["cluster_id"] = [s2sp[s][1] for s in comb["sequence"]]
        fpath = PROC_DIR / "sarkizova_B4402_vs_B4403.tsv"
        verify_zero_leakage(comb, "sequence")
        comb.to_csv(fpath, sep="\t", index=False)
        manifest["processed_sha256"]["sarkizova_B4402_vs_B4403.tsv"] = sha256_file(fpath)
        dm = comb["split"].values == "DEV"
        cp0 = cp0_metrics_for_clusters(comb.loc[dm, "cluster_id"].values, comb.loc[dm, "arm"].values)
        manifest["cohorts"]["sarkizova_B4402_vs_B4403"] = {
            "clustering": info_u,
            "split_counts": dict(Counter(comb["split"].tolist())),
            "dev_cp0": cp0,
        }
        print("Sarkizova B4402 vs B4403 CP0:", cp0)

    # 4. Process PXD046825 contrasts & pooled conditions
    contrasts = [
        ("pxd046825_B4402WT_vs_B4405WT", "B4402-WT", "B4405-WT"),
        ("pxd046825_B4405WT_vs_B4405TPNKO", "B4405-WT", "B4405-TPNKO"),
    ]
    for cname, cond0, cond1 in contrasts:
        sub0 = pxd_df[pxd_df["condition"] == cond0].assign(arm=0)
        sub1 = pxd_df[pxd_df["condition"] == cond1].assign(arm=1)
        comb = pd.concat([sub0, sub1], ignore_index=True)
        uniq_prots: dict[str, set[str]] = defaultdict(set)
        for _, r in comb.iterrows():
            for tok in r["proteins"].split("|"):
                if tok:
                    uniq_prots[r["sequence"]].add(tok)
        u_seqs = sorted(uniq_prots.keys())
        u_prots = [sorted(uniq_prots[s]) for s in u_seqs]
        cl_u, info_u = cluster_9mers(u_seqs, u_prots)
        splits_u, dense_u = assign_splits(cname, u_seqs, cl_u)
        s2sp = {s: (sp, int(dc)) for s, sp, dc in zip(u_seqs, splits_u, dense_u)}
        comb["split"] = [s2sp[s][0] for s in comb["sequence"]]
        comb["cluster_id"] = [s2sp[s][1] for s in comb["sequence"]]
        # Also record overlap flag (whether peptide is present in both arms)
        s0 = set(sub0["sequence"])
        s1 = set(sub1["sequence"])
        shared = s0 & s1
        comb["in_both_arms"] = comb["sequence"].isin(shared).astype(int)
        fname = f"{cname}.tsv"
        fpath = PROC_DIR / fname
        verify_zero_leakage(comb, "sequence")
        comb.to_csv(fpath, sep="\t", index=False)
        manifest["processed_sha256"][fname] = sha256_file(fpath)
        dm = comb["split"].values == "DEV"
        cp0 = cp0_metrics_for_clusters(comb.loc[dm, "cluster_id"].values, comb.loc[dm, "arm"].values)
        cp0["n_shared_peptides_total"] = len(shared)
        manifest["cohorts"][cname] = {
            "clustering": info_u,
            "split_counts": dict(Counter(comb["split"].tolist())),
            "dev_cp0": cp0,
        }
        print(f"{cname} CP0:", cp0)

    # Also save PXD046825 single conditions
    for cond in ["B4402-WT", "B4405-WT", "B4405-TPNKO"]:
        sub = pxd_df[pxd_df["condition"] == cond].copy()
        seqs = sub["sequence"].tolist()
        prots = [p.split("|") if p else [] for p in sub["proteins"].tolist()]
        cl, info = cluster_9mers(seqs, prots)
        cname = f"pxd046825_{cond.replace('-', '_')}"
        splits, dense = assign_splits(cname, seqs, cl)
        sub["cluster_id"] = dense
        sub["split"] = splits
        fname = f"{cname}.tsv"
        fpath = PROC_DIR / fname
        verify_zero_leakage(sub, "sequence")
        sub.to_csv(fpath, sep="\t", index=False)
        manifest["processed_sha256"][fname] = sha256_file(fpath)
        dm = splits == "DEV"
        cp0 = cp0_metrics_for_clusters(dense[dm])
        manifest["cohorts"][cname] = {
            "clustering": info,
            "split_counts": dict(Counter(splits.tolist())),
            "dev_cp0": cp0,
        }
        print(f"{cname} CP0:", cp0)

    with open(SPLIT_DIR / "split_hashes.json", "w") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
    print("Wrote split_hashes.json successfully.")


if __name__ == "__main__":
    main()

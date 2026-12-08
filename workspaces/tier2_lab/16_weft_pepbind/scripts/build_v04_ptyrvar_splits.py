#!/usr/bin/env python3
"""
Step 4 (v0.4): Build leak-proof protein/gene/7-mer-disjoint DEV/VAL_DEV/VAULT_FINAL splits
for Li & Shah (2023) eLife 82345 pTyr-Var (13 tyrosine kinases, 3 SH2 domains + 4G10,
and 370 Tyr-free negative controls) and lock SHA256 hashes in splits/split_hashes.json
and splits/SPLIT_PROTOCOL.md BEFORE any signal or epistasis measurement.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[4]
RAW_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/raw"
PROC_DIR = ROOT / "scratch/tier2_lab/16_weft_pepbind/processed"
SPLITS_DIR = ROOT / "workspaces/tier2_lab/16_weft_pepbind/splits"
HASH_JSON = SPLITS_DIR / "split_hashes.json"
PROTOCOL_MD = SPLITS_DIR / "SPLIT_PROTOCOL.md"

CANONICAL_AA = set("ACDEFGHIKLMNPQRSTVWY")
SPLIT_SEED = 20261207

KINASE_NAMES = [
    "c-Src", "Fyn", "Hck", "c-Abl", "Jak2", "AncSZ",
    "Fer", "Fes", "FGFR1", "FGFR3", "EPHB1", "EPHB2", "MERTK",
]
SH2_NAMES = ["c-Src", "SHP2-C", "Grb2", "4G10"]


class UnionFind:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _gene_token(row: pd.Series) -> str:
    if pd.notna(row["Gene"]) and str(row["Gene"]).strip():
        return "GENE:" + str(row["Gene"]).strip()
    return "SYN:" + str(row["Name"]).strip().split("_")[0]


def _cluster_ptyrvar(df: pd.DataFrame, kmer_len: int = 7) -> tuple[np.ndarray, dict, list[str]]:
    seqs = df["Sequence"].tolist()
    genes = [_gene_token(row) for _, row in df.iterrows()]
    n = len(seqs)
    uf = UnionFind(n)

    gene_owner: dict[str, int] = {}
    kmer_owner: dict[str, int] = {}
    for i, (seq, g) in enumerate(zip(seqs, genes)):
        if g in gene_owner:
            uf.union(i, gene_owner[g])
        else:
            gene_owner[g] = i
        for pos in range(len(seq) - kmer_len + 1):
            km = seq[pos : pos + kmer_len]
            if km in kmer_owner:
                uf.union(i, kmer_owner[km])
            else:
                kmer_owner[km] = i

    roots = np.array([uf.find(i) for i in range(n)], dtype=np.int64)
    _, cl_ids = np.unique(roots, return_inverse=True)
    sizes = np.bincount(cl_ids)
    info = {
        "n_unique_peptides": int(n),
        "n_clusters": int(len(sizes)),
        "max_cluster_size": int(sizes.max()) if n else 0,
        "max_cluster_frac": float(sizes.max() / n) if n else 0.0,
    }
    return cl_ids, info, genes


def _assign_splits(
    cohort_name: str,
    seqs: list[str],
    cl_ids: np.ndarray,
    frac_dev: float = 0.45,
    frac_val: float = 0.275,
) -> tuple[np.ndarray, np.ndarray]:
    cl_min_seq: dict[int, str] = {}
    cl_count: Counter[int] = Counter()
    for s, c in zip(seqs, cl_ids):
        ci = int(c)
        cl_count[ci] += 1
        if ci not in cl_min_seq or s < cl_min_seq[ci]:
            cl_min_seq[ci] = s

    ranked = []
    for ci, mseq in cl_min_seq.items():
        digest = hashlib.sha256(f"WEFT_PEPBIND_V04:{SPLIT_SEED}:{cohort_name}:{mseq}".encode()).hexdigest()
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


def _cp0_metrics(cl_ids_dev: np.ndarray) -> dict:
    n = int(len(cl_ids_dev))
    _, inv = np.unique(cl_ids_dev, return_inverse=True)
    sizes = np.bincount(inv).astype(float)
    c = int(len(sizes))
    max_cl = int(sizes.max()) if c else 0
    deff_worst = float((sizes ** 2).sum() / max(n, 1))
    deff_rho01 = float(1.0 + 0.1 * ((sizes ** 2).sum() / max(n, 1) - 1.0))
    n_eff_worst = n / max(deff_worst, 1.0)
    n_eff_rho01 = n / max(deff_rho01, 1.0)
    # 10 flanking positions => 45 pairs, 250 df_vhse
    mde_vhse = float(math.sqrt(84.0 / max(n_eff_rho01, 1.0) * 0.5))
    mde_skat = float(math.sqrt(12.0 / max(n_eff_rho01, 1.0) * 0.5))
    return {
        "N": n,
        "C": c,
        "max_cl": max_cl,
        "N_eff_worst": round(n_eff_worst, 1),
        "N_eff_rho01": round(n_eff_rho01, 1),
        "mde80_vhse_r2": round(mde_vhse, 4),
        "mde80_skat_r2": round(mde_skat, 4),
        "status": "PASS_CP0" if n_eff_rho01 >= 1000.0 else "UNDERPOWERED_CP0",
    }


def _verify_zero_leakage(seqs: list[str], genes: list[str], splits: np.ndarray, kmer_len: int = 7) -> None:
    by_sp_seq: dict[str, set[str]] = {"DEV": set(), "VAL_DEV": set(), "VAULT_FINAL": set()}
    by_sp_gene: dict[str, set[str]] = {"DEV": set(), "VAL_DEV": set(), "VAULT_FINAL": set()}
    by_sp_km: dict[str, set[str]] = {"DEV": set(), "VAL_DEV": set(), "VAULT_FINAL": set()}
    for seq, g, sp in zip(seqs, genes, splits):
        by_sp_seq[sp].add(seq)
        by_sp_gene[sp].add(g)
        for pos in range(len(seq) - kmer_len + 1):
            by_sp_km[sp].add(seq[pos : pos + kmer_len])
    pairs = [("DEV", "VAL_DEV"), ("DEV", "VAULT_FINAL"), ("VAL_DEV", "VAULT_FINAL")]
    for a, b in pairs:
        if by_sp_seq[a] & by_sp_seq[b]:
            raise RuntimeError(f"Sequence overlap {a} vs {b}")
        if by_sp_gene[a] & by_sp_gene[b]:
            raise RuntimeError(f"Gene overlap {a} vs {b}: {list(by_sp_gene[a] & by_sp_gene[b])[:5]}")
        if by_sp_km[a] & by_sp_km[b]:
            raise RuntimeError(f"7-mer overlap {a} vs {b}: {list(by_sp_km[a] & by_sp_km[b])[:5]}")


def _log2_pos(series: pd.Series) -> pd.Series:
    v = pd.to_numeric(series, errors="coerce")
    return np.log2(v.where(v > 0.0))


def main() -> None:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    kin_xlsx = RAW_DIR / "elife-82345-fig4-data1-v2.xlsx"
    sh2_xlsx = RAW_DIR / "elife-82345-fig6-data2-v2.xlsx"

    df_k = pd.read_excel(kin_xlsx, sheet_name="kinase-vs-peptide", engine="openpyxl")
    df_s = pd.read_excel(sh2_xlsx, sheet_name="SH2-vs-peptide", engine="openpyxl")

    for col in ("Index", "Name", "Sequence", "# of Ys"):
        if not (df_k[col].fillna("") == df_s[col].fillna("")).all():
            raise RuntimeError(f"Misaligned metadata column {col} between fig4-data1 and fig6-data2")

    df_k["Sequence"] = df_k["Sequence"].astype(str).str.strip().str.upper()
    df_s["Sequence"] = df_k["Sequence"]
    is_can11 = df_k["Sequence"].apply(lambda s: len(s) == 11 and set(s) <= CANONICAL_AA)

    mask_y1 = is_can11 & (df_k["# of Ys"] == 1) & (df_k["Sequence"].str[5] == "Y")
    mask_y0 = is_can11 & (df_k["# of Ys"] == 0)

    k1 = df_k.loc[mask_y1].copy().reset_index(drop=True)
    s1 = df_s.loc[mask_y1].copy().reset_index(drop=True)
    if len(k1) != int(k1["Sequence"].nunique()):
        raise RuntimeError("Expected unique sequences in single-central-Y pTyr-Var subset")

    cl_ids, cl_info, genes_y1 = _cluster_ptyrvar(k1, kmer_len=7)
    if cl_info["max_cluster_frac"] >= 0.05:
        raise RuntimeError(f"Cluster chaining exceeded 5%: {cl_info}")
    splits_y1, dense_cl_y1 = _assign_splits("ptyrvar", k1["Sequence"].tolist(), cl_ids)
    _verify_zero_leakage(k1["Sequence"].tolist(), genes_y1, splits_y1, kmer_len=7)

    gene_to_split = {g: sp for g, sp in zip(genes_y1, splits_y1)}

    out_k = pd.DataFrame({
        "split": splits_y1,
        "cluster_id": dense_cl_y1,
        "Sequence": k1["Sequence"],
        "Flank10": k1["Sequence"].str[:5] + k1["Sequence"].str[6:],
        "Name": k1["Name"].fillna("").astype(str),
        "Gene": [g for g in genes_y1],
        "Phosphosite": k1["Phosphosite"].fillna("").astype(str),
    })
    for name in KINASE_NAMES:
        out_k[f"log2_{name}"] = _log2_pos(k1[f"{name} (mean)"])
    p_k_tsv = PROC_DIR / "ptyrvar_kinases.tsv"
    out_k.to_csv(p_k_tsv, sep="\t", index=False)

    out_s = pd.DataFrame({
        "split": splits_y1,
        "cluster_id": dense_cl_y1,
        "Sequence": s1["Sequence"],
        "Flank10": s1["Sequence"].str[:5] + s1["Sequence"].str[6:],
        "Name": s1["Name"].fillna("").astype(str),
        "Gene": [g for g in genes_y1],
        "Phosphosite": s1["Phosphosite"].fillna("").astype(str),
    })
    for name in SH2_NAMES:
        out_s[f"log2_{name}"] = _log2_pos(s1[f"{name} (mean)"])
    p_s_tsv = PROC_DIR / "ptyrvar_sh2.tsv"
    out_s.to_csv(p_s_tsv, sep="\t", index=False)

    # Tyr-free negative controls: cluster cleanly and respect any shared Gene split
    k0 = df_k.loc[mask_y0].copy().reset_index(drop=True)
    cl0, cl0_info, genes_y0 = _cluster_ptyrvar(k0, kmer_len=7)
    splits_y0, dense_cl0 = _assign_splits("ptyrvar_tyrfree", k0["Sequence"].tolist(), cl0)
    # Force any cluster touching a gene in y1 to inherit that split so combined y1+y0 has zero leakage
    cl_override: dict[int, str] = {}
    for ci, g in zip(dense_cl0, genes_y0):
        if g in gene_to_split:
            cl_override[int(ci)] = gene_to_split[g]
    splits_y0 = np.array([cl_override.get(int(ci), sp) for ci, sp in zip(dense_cl0, splits_y0)], dtype=object)
    _verify_zero_leakage(
        k1["Sequence"].tolist() + k0["Sequence"].tolist(),
        genes_y1 + genes_y0,
        np.concatenate([splits_y1, splits_y0]),
        kmer_len=7,
    )

    out_0 = pd.DataFrame({
        "split": splits_y0,
        "cluster_id": dense_cl0,
        "Sequence": k0["Sequence"],
        "Name": k0["Name"].fillna("").astype(str),
        "Gene": [g for g in genes_y0],
    })
    for name in KINASE_NAMES:
        out_0[f"log2_{name}"] = _log2_pos(k0[f"{name} (mean)"])
    p_0_tsv = PROC_DIR / "ptyrvar_tyrfree.tsv"
    out_0.to_csv(p_0_tsv, sep="\t", index=False)

    # Compute DEV stats
    dev_m = splits_y1 == "DEV"
    cp0_y1 = _cp0_metrics(dense_cl_y1[dev_m])
    dev_tyrfree_c = int(len(np.unique(dense_cl0[splits_y0 == "DEV"])))
    split_counts_y1 = {sp: int(np.sum(splits_y1 == sp)) for sp in ("DEV", "VAL_DEV", "VAULT_FINAL")}
    split_counts_y0 = {sp: int(np.sum(splits_y0 == sp)) for sp in ("DEV", "VAL_DEV", "VAULT_FINAL")}

    # Update splits/split_hashes.json preserving all v0.2 entries
    with open(HASH_JSON, "r") as f:
        manifest = json.load(f)

    sha_fig4 = _sha256(kin_xlsx)
    sha_fig6 = _sha256(sh2_xlsx)
    sha_pk = _sha256(p_k_tsv)
    sha_ps = _sha256(p_s_tsv)
    sha_p0 = _sha256(p_0_tsv)

    manifest["raw_sha256"]["elife82345_fig4_data1"] = sha_fig4
    manifest["raw_sha256"]["elife82345_fig6_data2"] = sha_fig6
    manifest["processed_sha256"]["ptyrvar_kinases.tsv"] = sha_pk
    manifest["processed_sha256"]["ptyrvar_sh2.tsv"] = sha_ps
    manifest["processed_sha256"]["ptyrvar_tyrfree.tsv"] = sha_p0
    manifest["cohorts"]["ptyrvar_kinases"] = {
        "clustering": cl_info,
        "dev_cp0": cp0_y1,
        "split_counts": split_counts_y1,
    }
    manifest["cohorts"]["ptyrvar_sh2"] = {
        "clustering": cl_info,
        "dev_cp0": cp0_y1,
        "split_counts": split_counts_y1,
    }
    manifest["cohorts"]["ptyrvar_tyrfree"] = {
        "clustering": cl0_info,
        "split_counts": split_counts_y0,
    }
    with open(HASH_JSON, "w") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)

    # Append v0.4 section to SPLIT_PROTOCOL.md idempotently
    proto_txt = PROTOCOL_MD.read_text()
    marker = "\n---\n\n## 4. `v0.4` Second-Modality"
    if marker in proto_txt:
        proto_txt = proto_txt[: proto_txt.index(marker)]
    addition = (
        f"\n---\n\n## 4. `v0.4` Second-Modality Cross-Enzyme Extension (`Li & Shah 2023`, *eLife* `82345` `pTyr-Var`)\n\n"
        f"> **LOCKED BEFORE ANY `pTyr-Var` OUTCOME OR EPISTASIS MEASUREMENT (`seed={SPLIT_SEED}`).**\n\n"
        f"- **Cohort Filter & Sequence Representation:**\n"
        f"  - `ptyrvar_kinases.tsv` & `ptyrvar_sh2.tsv`: Canonical 20-AA `11-mer` peptides with `# of Ys == 1` and central `Sequence[5] == 'Y'` (`N = {len(k1)}`, `{cl_info['n_clusters']:,}` clusters; `Flank10 = seq[:5] + seq[6:]` over positions `P-5..P+5`). Enrichment means strictly `> 0` are transformed via `log2(mean)` (no pseudocount clamping).\n"
        f"  - `ptyrvar_tyrfree.tsv`: Canonical 20-AA `11-mer` Tyr-free negative controls (`# of Ys == 0`, `N = {len(k0)}`).\n"
        f"- **Union-Find Clustering:** Shared `Gene` (or `SYN:<Name_prefix>` for the 22 synthetic control peptides) OR any shared `7-mer` substring (`max_cluster_size = {cl_info['max_cluster_size']}`, `{100.0 * cl_info['max_cluster_frac']:.2f}%`). Zero sequence, gene, or `7-mer` overlap verified across `DEV` / `VAL_DEV` / `VAULT_FINAL` (including joint `single-Y + Tyr-free` check).\n"
        f"- **`DEV` Split & `CP0` Table:**\n\n"
        f"| Cohort | Total `N` | `DEV N` | `DEV C` | `max_cl` | `DEV N_eff_worst` | `DEV N_eff_rho01` | `MDE80` (`VHSE` / `SKAT`) | `VAL_DEV` | `VAULT_FINAL` | Status |\n"
        f"|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|\n"
        f"| **`ptyrvar_kinases`** (13 kinases) | {len(k1):,} | {split_counts_y1['DEV']:,} | {cp0_y1['C']:,} | {cp0_y1['max_cl']} | {cp0_y1['N_eff_worst']} | {cp0_y1['N_eff_rho01']} | {cp0_y1['mde80_vhse_r2']} / {cp0_y1['mde80_skat_r2']} | {split_counts_y1['VAL_DEV']:,} | {split_counts_y1['VAULT_FINAL']:,} | **`{cp0_y1['status']}`** |\n"
        f"| **`ptyrvar_sh2`** (3 SH2 + `4G10`) | {len(s1):,} | {split_counts_y1['DEV']:,} | {cp0_y1['C']:,} | {cp0_y1['max_cl']} | {cp0_y1['N_eff_worst']} | {cp0_y1['N_eff_rho01']} | {cp0_y1['mde80_vhse_r2']} / {cp0_y1['mde80_skat_r2']} | {split_counts_y1['VAL_DEV']:,} | {split_counts_y1['VAULT_FINAL']:,} | **`{cp0_y1['status']}`** |\n"
        f"| `ptyrvar_tyrfree` (0-Y controls) | {len(k0):,} | {split_counts_y0['DEV']:,} | {dev_tyrfree_c:,} (tot {cl0_info['n_clusters']:,}) | {cl0_info['max_cluster_size']} | — | — | — | {split_counts_y0['VAL_DEV']:,} | {split_counts_y0['VAULT_FINAL']:,} | `NEG_CTRL` |\n\n"
        f"- **SHA256 Lock:**\n"
        f"  - `elife-82345-fig4-data1-v2.xlsx`: `{sha_fig4}`\n"
        f"  - `elife-82345-fig6-data2-v2.xlsx`: `{sha_fig6}`\n"
        f"  - `ptyrvar_kinases.tsv`: `{sha_pk}`\n"
        f"  - `ptyrvar_sh2.tsv`: `{sha_ps}`\n"
        f"  - `ptyrvar_tyrfree.tsv`: `{sha_p0}`\n"
    )
    PROTOCOL_MD.write_text(proto_txt.rstrip() + "\n" + addition)

    print("Cluster info:", cl_info)
    print("DEV CP0:", cp0_y1)
    print("Split counts (single-Y):", split_counts_y1)
    print("Split counts (Tyr-free):", split_counts_y0)
    print("Updated:", HASH_JSON, "and", PROTOCOL_MD)


if __name__ == "__main__":
    main()

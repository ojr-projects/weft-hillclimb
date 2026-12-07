# `WEFT-PepBind` (`16_weft_pepbind`) `v0.2` Vault-Sealed Split Protocol & `CP0` Ledger

> **LOCKED BEFORE ANY REAL-DATA OUTCOME OR EPISTASIS MEASUREMENT (`AGENTS.md` §2.6).**
> Raw and processed split TSVs live strictly in gitignored `scratch/tier2_lab/16_weft_pepbind/`.
> **`VAL_DEV` (~27.5%) and `VAULT_FINAL` (~27.5%) MUST remain sealed throughout `SANDBOX` and `AUDIT 1`.** Every parser script MUST apply a first-line `row["split"] == "DEV"` exclusion guard before loading arrays into memory.

---

## 1. Clustering & Disjointness Rules

1. **Arm A (9-mer pMHC-I: `Sarkizova 2020` & `PXD046825`):**
   - Canonical filter: `len(seq) == 9` over standard 20 amino acids `ACDEFGHIKLMNPQRSTVWY`; decoy peptides excluded; exact `(condition, seq)` duplicates collapsed while merging all mapped protein/gene tokens.
   - **Connected-component clustering (Union-Find):** Two peptides are placed in the SAME `cluster_id` if **either**:
     1. They share ANY source protein accession or gene symbol token (`proteins`), **or**
     2. Their Hamming distance is $\le 2$ ($\ge 7/9 = 77.8\%$ sequence identity, strictly stronger than the $\le 70\%$ identity barrier; computed exactly via a 3-block pigeonhole index).
   - For two-arm cohorts (`sarkizova_B4402_vs_B4403`, `pxd046825_B4402WT_vs_B4405WT`, `pxd046825_B4405WT_vs_B4405TPNKO`), clustering is performed on the **union of unique peptides across both arms**, guaranteeing identical/homologous/same-protein peptides NEVER cross `DEV`/`VAL_DEV`/`VAULT_FINAL` boundaries.
2. **Arm B (`qPISA 2024`, `PXD042089` tryptic+ proteome peptides):**
   - Exact `determineSpecificity_dpp4.r` biochemical filter: unambiguous 3-char N-terminal flank, original tryptic or protein-terminal cleavage (`selOriginal`), median-centered $\log_2$ TMT abundance complete across all 12 channels (`Ce_DPF3` `S07–S09`, `Hs_DPP4` `S10–S12`, `no_enzyme` `S01–S06`), `rowMean > -4.7`, canonical 20-AA `len >= 6`, deduplicated by `Sequence` keeping max mean intensity (`N = 41,550`).
   - **Connected-component clustering (Union-Find):** Two peptides share the same `cluster_id` if **any** of:
     1. They share ANY `Master Protein Accession`, **or**
     2. They share an identical N-terminal 6-mer cleavage window `seq[:6]`, **or**
     3. They share ANY 8-mer substring anywhere in the full peptide (`5,933` clusters; `max_cluster_size = 574`, `1.38%` of library — preventing 7-mer low-complexity repeat chaining while blocking protein/paralog/cleavage-site leakage).
3. **Deterministic Split Assignment:**
   - Clusters are sorted ascending by `sha256("WEFT_PEPBIND_V02:" + cohort_name + ":" + min_peptide_in_cluster)` and partitioned cumulatively into **`DEV` (45.0%) / `VAL_DEV` (27.5%) / `VAULT_FINAL` (27.5%)**.
   - `verify_zero_leakage()` asserts zero sequence, protein-token, or cluster-ID intersection across any pair of splits before writing TSVs.

---

## 2. Exact `CP0` Sample-Size & Effective-$N$ Table (`DEV` Only)

| Cohort | Arm | Total `N` | `DEV N` | `DEV C` | `max_cl` | `DEV N_eff_worst` | `DEV N_eff_rho01` | `MDE80` (`VHSE` / `SKAT`) | `CP0` Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`qpisa_pxd042089`** (`len>=6`) | B | 41,550 | 18,709 | 2,773 | 197 | 673.8 | 5,088.9 | 0.0087 / 0.0034 | **`PASS_CP0`** (`len>=8`: 17,321) |
| **`sarkizova_C1502`** | A-1 | 2,783 | 1,253 | 875 | 10 | 587.4 | 1,125.5 | 0.0754 / 0.0298 | `UNDERPOWERED_CP0` *(smoke)* |
| **`sarkizova_A0207`** | A-1 | 2,678 | 1,214 | 837 | 19 | 524.9 | 1,073.1 | 0.0844 / 0.0333 | `UNDERPOWERED_CP0` *(smoke)* |
| **`sarkizova_B4901`** | A-1 | 2,469 | 1,112 | 782 | 9 | 553.5 | 1,010.1 | 0.0800 / 0.0316 | `UNDERPOWERED_CP0` *(smoke)* |
| **`sarkizova_B1501`** | A-1 | 2,269 | 1,022 | 764 | 11 | 543.4 | 939.3 | 0.0815 / 0.0322 | `UNDERPOWERED_CP0` *(smoke)* |
| **`sarkizova_C1601`** | A-1 | 2,253 | 1,014 | 765 | 8 | 565.6 | 939.5 | 0.0783 / 0.0309 | `UNDERPOWERED_CP0` *(smoke)* |
| **`sarkizova_A0201`** | A-1 | 2,106 | 950 | 695 | 9 | 504.2 | 872.8 | 0.0879 / 0.0347 | `UNDERPOWERED_CP0` *(smoke)* |
| `sarkizova_A1101` | A-1 | 2,070 | 933 | 730 | 8 | 556.9 | 874.0 | 0.0795 / 0.0314 | `UNDERPOWERED_CP0` *(skip)* |
| `sarkizova_B0702` | A-1 | 1,070 | 482 | 378 | 12 | 263.4 | 445.1 | 0.1682 / 0.0664 | `UNDERPOWERED_CP0` *(skip)* |
| `sarkizova_B4402` | A-1 | 461 | 208 | 187 | 4 | 166.4 | 202.9 | 0.2662 / 0.1052 | `UNDERPOWERED_CP0` *(skip)* |
| `sarkizova_B4403` | A-1 | 393 | 177 | 152 | 5 | 126.8 | 170.3 | 0.3493 / 0.1380 | `UNDERPOWERED_CP0` *(skip)* |
| `sarkizova_B4402_vs_B4403` | A-1 `dd` | 854 | 378 | 242 | 5 | 186.3 | 340.2 | 0.2378 / 0.0939 | `UNDERPOWERED_CP0` *(skip)* |
| **`pxd046825_B4402WT_vs_B4405WT`** | A-2 `dd` | 3,554 | 1,589 | 759 | 21 | 427.5 | 1,222.8 | 0.1036 / 0.0409 | `UNDERPOWERED_CP0` *(smoke; 767 shared total)* |
| **`pxd046825_B4405WT_vs_B4405TPNKO`** | A-2 `dd` | 4,460 | 2,001 | 795 | 29 | 396.6 | 1,420.5 | 0.1117 / 0.0441 | `UNDERPOWERED_CP0` *(smoke; 1,363 shared total)* |
| `pxd046825_B4405_WT` | A-2 | 2,080 | 937 | 627 | 10 | 428.1 | 837.4 | 0.1035 / 0.0409 | `UNDERPOWERED_CP0` *(smoke)* |
| `pxd046825_B4405_TPNKO` | A-2 | 2,380 | 1,072 | 662 | 19 | 359.1 | 894.4 | 0.1234 / 0.0487 | `UNDERPOWERED_CP0` *(smoke)* |
| `pxd046825_B4402_WT` | A-2 | 1,474 | 664 | 503 | 10 | 353.8 | 610.5 | 0.1252 / 0.0495 | `UNDERPOWERED_CP0` *(skip)* |

*(Note: `PXD046825` contains `B4402-WT`, `B4405-WT`, and `B4405-TPNKO`, with zero `B4402-TPNKO` runs; `MOESM3_ESM.xlsx` lacks `B4405`. Per our locked plan, we still evaluate the bolded deeper Arm A smoke cohorts alongside `PASS_CP0` Arm B `qPISA` in `v0.2` DEV smoke, with `N_eff` limitations pre-registered above.)*

---

## 3. Raw & Processed File SHA256 Lock (`split_hashes.json`)

- **Raw files (`scratch/tier2_lab/16_weft_pepbind/raw/`):**
  - `Sarkizova_MOESM3_ESM.xlsx`: `e024a954d15042689c934d9b72322e5ee0e4210f203418f7891da0362781f250`
  - `PXD046825_peptides_1_1_0.mzid.gz`: `678801d83c4c19f495155ff6084a860104483d80ad27e61f5d46c76cfe9fc9e8`
  - `PXD046825_sdrf.tsv`: `134adfdf86641cd7877921a6f2cc67d89d7211b1770f6ac9ca73769ef1151b73`
  - `PXD042089_PeptideGroups.txt`: `dc3e89396d589a3ffc06adc8d03af8a503472f35dda31e8909d0a1a855d05dc6`
  - `PXD042089_ExpDesign.txt`: `26f77689b301620617cda4c06a0385c76d8d27e59fa6a321f6c2c36dce59db09`
- **Processed TSVs (`scratch/tier2_lab/16_weft_pepbind/processed/`):** exact hashes recorded in [`split_hashes.json`](file:///Users/oliverrimington/Documents/WEFT_all/weft-hillclimb/workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json), including `qpisa_pxd042089.tsv` (`d28c3f37660fed16836f93eb442e035007756044d1dd9f4e4ac6fbbf35b2319d`).

# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — Track 05 (`WEFT-Ribo`)

> **Governance (`AGENTS.md` §2.6):** Defined and locked BEFORE inspecting any real Ribo-seq dataset. Every real-data parser in `workspaces/tier2_lab/05_weft_ribo/scripts/` MUST enforce the `DEV`-only first-line parser guard throughout `SANDBOX`, keeping `VAL_DEV` and `VAULT_FINAL` physically sealed.

---

## 1. Deterministic Gene-Level Hash Split Rule

To guarantee zero transcript-level or ORF-level leakage across folds, every gene/ORF (systematic gene ID, e.g., *S. cerevisiae* `YAL001C` or *E. coli* locus tag) is deterministically assigned via:

```python
import hashlib

def ribo_gene_split(gene_id: str) -> str:
    h = int(hashlib.sha256(f"weft_ribo_v01:{gene_id}".encode("utf-8")).hexdigest()[:8], 16) % 100
    if h < 50:
        return "DEV"
    if h < 75:
        return "VAL_DEV"
    return "VAULT_FINAL"
```

- **`DEV` (`50%` of ORFs, `h < 50`, OPEN IN SANDBOX):** All Gate B real-data smoke tests, gene-split internal CV held-out `ΔLL` evaluations (80/20 gene splits strictly *inside* `DEV`), and `syn|AA` vs `AA` mechanistic dissociation analyses run exclusively on `DEV` ORFs.
- **`VAL_DEV` (`25%` of ORFs, `50 <= h < 75`, SEALED IN SANDBOX):** Never opened until `AUDIT 1` clears.
- **`VAULT_FINAL` (`25%` of ORFs, `75 <= h < 100`, SEALED):** Never opened until `AUDIT 2` clears.

### Mandatory First-Line Parser Guard
Every real-data loader MUST reject non-`DEV` ORFs on the very first line of the gene loop:
```python
if ribo_gene_split(gene_id) != "DEV":
    continue  # VAL_DEV and VAULT_FINAL physically sealed in SANDBOX
```

---

## 2. Target Datasets Covered by This Lock
1. **Primary Gate B Oracle 1 (`GSE89704`, Schuller et al. 2017 *Mol Cell*):** *S. cerevisiae* RNase I Ribo-seq (`WT1HS`/`WT2HS` vs `eIF5Ad1HS`/`eIF5Ad2HS`, 2 biological replicates each, 28-nt PTC stalling oracle).
2. **Primary Gate B Oracle 2 (`GSE115160` + `GSE115161` / `GSE115162`, Wu et al. 2019 *Mol Cell*):** *S. cerevisiae* RNase I 21-nt vs 28-nt footprint decoding vs PTC oracle (`GSE115160_CHX_21ntRPF_occupancy2.csv.gz` + `GSE89704` WT 28-nt).
3. **Future `v0.2` Expansion (ONLY if Gate B passes):** *E. coli* `GSE86536` (`Cam`/`Lzd`), `GSE64488` (`Δefp`), `GSE61619` (`Ery`/`Tel`), using the exact same `ribo_gene_split(locus_tag)` hash rule.

---

## 3. Seal Status & Audit Log
- **Protocol Locked:** 2026-12-04 (prior to any real Ribo-seq download or analysis in `05_weft_ribo`)
- **`VAL_DEV` Status:** `SEALED`
- **`VAULT_FINAL` Status:** `SEALED`

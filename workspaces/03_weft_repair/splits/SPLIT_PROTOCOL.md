# Split & Vault Seal Protocol — `03_weft_repair` (`WEFT-Repair`)

> **Locked:** 2026-12-04 (prior to touching any real biological data in `03_weft_repair`).
> **Governance:** Two-Speed `SANDBOX` (`DEV` only) -> Builder-Submitted `CONFIRMATORY` (`AUDIT 1` -> `VAL_DEV` -> `AUDIT 2` -> `VAULT_FINAL` -> `AUDIT 3`).

---

## 1. Strict Disjoint Split Definitions

### A. Somatic Cancer WGS (Mystery B: `SBS2 vs SBS13` `+2..+8`; Mystery A: `SBS5`)
- **`DEV` (SANDBOX Open — Only Data Touched in `v0.1`–`v0.2`):**
  - PCAWG `discovery` donor split (`split == "discovery"`, 920 donors) from frozen `/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv`.
  - Pre-extracted cohort files strictly under `/home/oliver/code/WEFT/data/pcawg/cohorts/discovery/` (`SBS2.tsv.gz`, `SBS13.tsv.gz`, `SBS5_C.tsv.gz`, etc.).
  - Raw PCAWG MAF (`/home/oliver/code/WEFT/data/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`) filtered **as the very first line of every parser loop** to aliquots belonging strictly to `split == "discovery"`.
- **`VAL_DEV` (SEALED Throughout `SANDBOX` — Untouched Until `AUDIT 1` Clears):**
  - PCAWG `validation` donor split (`split == "validation"`, 911 donors) and `/home/oliver/code/WEFT/data/pcawg/cohorts/validation/*`.
- **`VAULT_FINAL` (SEALED Throughout `SANDBOX` & `VAL_DEV` — Untouched Until `AUDIT 2` Clears):**
  - External independent non-PCAWG WGS cohorts under `/home/oliver/code/WEFT/data/nonpcawg/`.

### B. 1000G 30x Germline Polymorphism (Mystery A: `±5..±8` Biophysical Dissection)
- Inherited strictly from `weft-audit` Habitat #2 lock:
  - **`DEV` (SANDBOX Open):** `chr22` (`/home/oliver/code/WEFT/data/germline/chr22_a3_bench.tsv.gz`, `1000g_30x_chr22.annotated.vcf.gz`).
  - **`VAL_DEV` (SEALED):** `chr18` (`1000g_30x_chr18.annotated.vcf.gz`).
  - **`VAULT_FINAL` (SEALED):** `chr20` (`1000g_30x_chr20.annotated.vcf.gz`).

### C. Experimental Repair-KO Clones (`v0.2+`, `Petljak 2022` / `Zou 2021`)
- Zero-peeking **1-df frozen transfer**: all projection templates (`Δθ_DEV`, `V_4` / DNA-shape subspaces) are frozen on PCAWG `DEV` *before* evaluating on experimental KO clones.

---

## 2. Mandatory First-Line Parser Vault Guard
Every real-data script in `workspaces/03_weft_repair/scripts/` MUST:
1. Verify the SHA256 of `pcawg_donor_split_v1.tsv` (for PCAWG scripts) before parsing any SNV.
2. Enforce a **first-line path & record exclusion guard** rejecting any path containing `validation`, `nonpcawg`, `chr18`, or `chr20`, and skipping any PCAWG donor where `split != "discovery"`.

---

## 3. Cryptographic SHA256 Checksums (Locked 2026-12-04)

```text
854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c  /home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv
765ba9ed3151288ed8a6777ef07b274f5802553e0650970dc7d39be431439975  /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/SBS2.tsv.gz
cd05cd39e86c89f587c33a61ddb7ecaae7e59c4e1422265dff61d3a74c8f267e  /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/SBS13.tsv.gz
5b53d950523ace8ff5ce078ab38bd6895f8a00cfd9caa435fc94c6acb775dfde  /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/SBS5_C.tsv.gz
d8f8399d6a4e4d9f4c2e7c77594615d848200cd6ba3ad1cf270afd9840067ae9  /home/oliver/code/WEFT/data/germline/chr22_a3_bench.tsv.gz
```

# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — Track 11 (`WEFT-PolBar`, Intake `F01`)

> **Governance (`AGENTS.md` §2.6):** Defined and SHA256-locked BEFORE inspecting any real-data discovery statistics in `11_weft_polbar`. Every real-data parser MUST place the `DEV`-only exclusion guard on the very first line inside its parsing loop. **`VAL_DEV` and `VAULT_FINAL` remain physically sealed throughout `SANDBOX`.**

---

## 1. Strict Disjoint Split Definitions

### A. PCAWG Somatic WGS (`hg19`, Multi-Signature Atlas & Caller Stress Tests)
- **`DEV` (`920` donors, OPEN IN SANDBOX):** Aliquots/donors with `split == "discovery"` in `/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv`.
- **`VAL_DEV` (`911` donors, SEALED IN SANDBOX):** Donors with `split == "validation"` (zero donor/specimen/aliquot overlap with `discovery`). Never opened until `AUDIT 1` clears.
- **`VAULT_FINAL` (SEALED):** External `/home/oliver/code/WEFT/data/nonpcawg/`. Never opened until `AUDIT 2` clears.

### B. 1000G 30x Germline Polymorphism (`hg38`, Independent Caller Negative/Calibration Check)
- **`DEV` (OPEN IN SANDBOX):** `1000g_30x_chr22.annotated.vcf.gz` (`chr22`).
- **`VAL_DEV` (SEALED IN SANDBOX):** `chr18`.
- **`VAULT_FINAL` (SEALED):** `chr20`.

### C. Experimental Clones (`Petljak 2022`, `Zou 2021`, Stage B `Hwang 2025 TK6`, `Kucab 2019`)
- **Zero-peeking transfer:** Frozen 1-df / 3-df `(+2,+3)` `RC-odd` barcode vectors trained strictly on PCAWG `DEV` are evaluated out-of-sample on experimental KO/mutagen clones.
- **Clone-level holdout (when fitting or screening across KO clones in Stage B):** Deterministic SHA256 clone hash:
  ```python
  h = int(hashlib.sha256(f"weft_polbar_v01:{clone_id}".encode("utf-8")).hexdigest()[:8], 16) % 100
  # DEV: h < 60 | VAL_DEV (SEALED): 60 <= h < 80 | VAULT_FINAL (SEALED): 80 <= h < 100
  ```

---

## 2. Mandatory First-Line Parser Guard
Every real-data loader MUST reject forbidden tokens (`validation`, `nonpcawg`, `chr18`, `chr20`) on path checks and filter PCAWG MAF lines on the very first statement of the loop:
```python
info = dev_aliquot_to_spec.get(parts[i_tsb])
if info is None:
    continue  # VAL_DEV & non-discovery physically sealed in SANDBOX
```

---

## 3. Locked Reference SHA256 Checksums
```text
854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c  /home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv
64727fff8463e04385e92e9c5f175ba0b1ed3022d5b31d0b079a4a38a71710bd  /home/oliver/code/WEFT/data/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz
4c4939f000611b59d69d15e9df0e6de4674e0bacf15d0ae134a48809e4e924e1  /home/oliver/code/WEFT/data/pcawg/SigProfilier_PCAWG_WGS_probabilities_SBS.csv
ac73947d38df63ccb00724520a5c31d880c1ca423702ca7ccb7e6c2182a362d9  /home/oliver/code/WEFT/data/pcawg/hg19.fa.gz
38a6dc53e6fe1a5dcc95237803610e0e49717f20568efb37fc1b607833c9ceef  /home/oliver/code/WEFT/data/germline/1000g_30x_chr22.annotated.vcf.gz
c1dd87068c254eb53d944f71e51d1311964fce8de24d6fc0effc9c61c01527d4  /home/oliver/data/weft_shared/hg38.fa.gz
2fb5d95894edb9eb5fc3fdc56d36107fbf88929076e7b7dbf7ad5ee9e0744bca  scratch/03_weft_repair/petljak2022/41586_2022_4972_MOESM10_ESM/Table_S8_SBS.txt
9136e12272b2bab2c5d50745f493828e581b391d574bc745724a8aecc588fd65  scratch/03_weft_repair/zou2021/zou2021_v3.zip
```

---

## 4. Seal Status
- **Locked:** 2026-12-06 (prior to Stage A / Stage B execution)
- **`VAL_DEV` Status:** `SEALED`
- **`VAULT_FINAL` Status:** `SEALED`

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


---

## 5. `v0.2` Addendum — Robinson 2021 (`POLE`/`POLD1`), GENCODE v19, & OK-Seq RFD (2026-12-06)

- **Deduplication & Clustering Unit for `Robinson 2021` (`hg19`):**
  - Only samples verified in `Extended_Data_Table2.xlsx` (`197` WGS crypt/gland samples across `14` individuals: `8` `POLE L424V` + `6` `POLD1` across `S478N` [`4` pts], `D316N` [`1` pt], `L474P` [`1` pt]) are included; unmatched duplex/NanoSeq samples are excluded, and scientific-notation rounded `pos` entries (`not pos.isdigit()`, `2` rows) are excluded.
  - Primary unit of inference is **patient-unique autosomal SNVs** `(patient_id, chrom, pos, ref, alt)` (preventing clonal inflation across sibling crypts of the same individual) clustered at the **patient (`individual`) level**.
  - **Out-of-sample generalization protocols (frozen prior to `v0.2` run):**
    1. *Within-patient-held-out `ΔLL` CV:* Leave-one-patient-out (LOPO) across all `14` patients (`6` `POLD1`, `8` `POLE`) for strictly held-out `RC-odd` log-likelihood ratio classification and `ΔLL(M3 vs M2)` evaluation above `SBS96 + O1 + RC-even`.
    2. *Zero-peeking cross-allele transfer:* Freeze `POLD1 S478N` (`4` patients) `RC-odd` direction → test on disjoint `POLD1 D316N + L474P` (`2` patients); split `POLE L424V` patients `4` vs `4` (`['PD44580','PD44586','PD44587','PD44589']` vs `['PD44591','PD44592','PD44593','PD44594']`).
    3. *Zero-peeking cross-cohort transfer:* PCAWG `DEV` `SBS10a`/`SBS10b`/`SBS14`/`SBS20` and `SBS5`/`SBS40` evaluated against frozen `Robinson 2021 POLE`/`POLD1` vectors; `1000G chr22 DEV` (`hg38`) evaluated with frozen `PCAWG DEV SBS5` `M3 vs M2` model.
- **`v0.2` Reference Checksums (SHA256):**
```text
843c17d467dc89fbf81f30ed4878f63366b163c695c7cf66c506743a21476797  scratch/tier2_lab/11_weft_polbar/robinson2021_pole_pold1/DNAPolymerase_NG_somatic_SBS_ID_combined.txt.zip
b564aeea0c2086394376de6e61e988f6ece42b2a583effefadbcab97fd65f50d  scratch/tier2_lab/11_weft_polbar/robinson2021_pole_pold1/Extended_Data_Table2.xlsx
8bb2adf047c3394aac3b0620aefa821139b283a6d22c1a8f9125828ef013f132  scratch/tier2_lab/11_weft_polbar/gencode_v19/wgEncodeGencodeBasicV19.txt.gz
573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c  scratch/03_weft_repair/okseq_rfd/HeLa_S3_RFD.bw
0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2  scratch/03_weft_repair/okseq_rfd/GM06990_RFD.bw
```


---

## 6. `v0.3` Audit-Driven Seal Attestation & Protocol Amendments (`AUDIT 1` Pass 2, 2026-12-06)

- **Experimental Clones (`Hwang 2025`, `Kucab 2019`, `Zou 2021`) — HONEST `BURNED` ATTESTATION (`T11-S4`):**
  - `v01_polbar_gate_step4_tk6_kucab.py` did **NOT** implement the §1C `h < 60` SHA256 clone-hash split and did **NOT** filter out specific `Kucab 2019` treatments (`run_kucab_part` registers every `Sample.Name` arm in Table S1).
  - Accordingly, the clone-level `VAL_DEV` / `VAULT_FINAL` partitions of `Hwang 2025`, `Kucab 2019`, and `Zou 2021` are **PERMANENTLY BURNED** (`exploratory-null only`). **Zero confirmatory claims** rest on `Hwang`, `Kucab`, or `Zou`.
- **Robinson 2021 (`POLE` vs `POLD1`) — `DEV`-Only Status (`T11-S5`):**
  - All `14` Robinson 2021 individuals (`8 POLE L424V`, `6 POLD1`) were analyzed on `DEV`; **there is no sealed `VAL_DEV`/`VAULT_FINAL` replication cohort for Pillar 1 (`Robinson 2021`)**.
  - Note also that `POLD1` SNV counts are heavily concentrated in patient/allele `S478N` (`K_eff = 1.4` for `C>A`, `1.8` `T>G`, `2.1` `T>C`, `3.6` `C>T`), so Robinson separates those 14 patients robustly as a **germline-genotype contrast** rather than proving a single allele-invariant `POLD1` signature.
- **Canonical PCAWG Deduplication (`T11-S10`):**
  - Canonical dedup for all `v0.2+` and `v0.3+` PCAWG analyses is **within-donor `(donor, chrom, pos1, alt)`** (`3,237,312` uppercase-11mer autosomal SNVs across `920` `DEV` donors at `P >= 0.70`; `987,263` at `P >= 0.95`; `308,536` at `P >= 0.99`). Stage A (`v01_polbar_gate_steps1to3.py`) used cross-donor site dedup `(chrom, pos1, alt)` (`3,082,872` SNVs across `919` donors) for unique-locus caller stress tests.
- **Opportunity Cache SHA256 Integrity (`T11-S11`):**
  ```text
  ee39a6b076446c7675436f25a9147de692e5cc33b3ccd066ddb3f645bf41a9cf  scratch/tier2_lab/11_weft_polbar/hg19_bilateral_opp_cache.npz
  759af83170878cf69888df31991dd86ca66de0962af9be699ddb3d0488b3c96c  scratch/tier2_lab/11_weft_polbar/hg38_chr22_opp_cache.npz
  ```
- **Frozen `VAL_DEV` Pre-Registration (`T11-S3`):** Exact `VAL_DEV` hypotheses, frozen parameters, arm lists, test statistics, one-sidedness, and failure-capable anti-mixture criteria are SHA256-locked in `splits/VAL_DEV_PREREG.md` and `results/frozen_dev_params_v03.json`.

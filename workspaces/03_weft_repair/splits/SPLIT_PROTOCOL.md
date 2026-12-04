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

### A. Frozen Local `WEFT` Reference & `DEV` Files
```text
854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c  /home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv
765ba9ed3151288ed8a6777ef07b274f5802553e0650970dc7d39be431439975  /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/SBS2.tsv.gz
cd05cd39e86c89f587c33a61ddb7ecaae7e59c4e1422265dff61d3a74c8f267e  /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/SBS13.tsv.gz
5b53d950523ace8ff5ce078ab38bd6895f8a00cfd9caa435fc94c6acb775dfde  /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/SBS5_C.tsv.gz
d8f8399d6a4e4d9f4c2e7c77594615d848200cd6ba3ad1cf270afd9840067ae9  /home/oliver/code/WEFT/data/germline/chr22_a3_bench.tsv.gz
```

### B. External `scratch/` Experimental KO & OK-Seq Inputs (`T03-S10`, `T03-S19`)
Canonical sources & SHA256 checksums verified on load by every `v02_*` script:
- **Petljak et al. (2022) *Nature* (`doi:10.1038/s41586-022-04972-y`):**
  - `41586_2022_4972_MOESM10_ESM/Table_S8_SBS.txt` (`https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-022-04972-y/MediaObjects/41586_2022_4972_MOESM10_ESM.zip`)
  - `41586_2022_4972_MOESM3_ESM.xlsx` (`https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-022-04972-y/MediaObjects/41586_2022_4972_MOESM3_ESM.xlsx`)
- **Zou et al. (2021) *Nature Cancer* (`doi:10.1038/s43018-021-00200-0`, Mendeley Data `doi:10.17632/ymn3ykkmyx.3`):**
  - `ymn3ykkmyx-3/MutationData/denovo_subs_43genes.txt`
- **OK-Seq RFD Tracks (`CL-CHEN-Lab/OK-Seq`, hg19):**
  - `HeLa_S3_RFD.bw`, `GM06990_RFD.bw`

```text
2fb5d95894edb9eb5fc3fdc56d36107fbf88929076e7b7dbf7ad5ee9e0744bca  scratch/03_weft_repair/petljak2022/41586_2022_4972_MOESM10_ESM/Table_S8_SBS.txt
f9e50e8987478ccff83557ab4815b20bb0108cdc159f98eeb6cb8daa2f674f01  scratch/03_weft_repair/petljak2022/41586_2022_4972_MOESM3_ESM.xlsx
6531b537b8043baf037b7f3f6877858a583544838b667b566cbd788f51619039  scratch/03_weft_repair/zou2021/ymn3ykkmyx-3/MutationData/denovo_subs_43genes.txt
573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c  scratch/03_weft_repair/okseq_rfd/HeLa_S3_RFD.bw
0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2  scratch/03_weft_repair/okseq_rfd/GM06990_RFD.bw
```

---

## 4. Burned-Claims Ledger (`T03-S1`)

Before unsealing `VAL_DEV` or `VAULT_FINAL`, we explicitly record every contrast previously evaluated on PCAWG `validation` or `nonPCAWG` WGS by parent `WEFT v1` (`/home/oliver/code/WEFT/benchmarks/results/`). **None of these burned contrasts may be counted as confirmatory replication on `VAL_DEV` or `VAULT_FINAL`** (they may be shown only as non-confirmatory re-runs for completeness):

1. **PCAWG `validation` (`p5_pcawg/factorial_dd/validation/` & `a2_mechanistic/dd_dissect/PCAWG_val_*`):**
   - `SBS2_vs_SBS13` (full `±10` order-2 `dd`, plus `TCA_stem0`, `hairpin_stem2plus`, `joint_tri_stem`, `linear_stem0` dissections).
   - `MMR_MSI_T_vs_SBS3_T`, `SBS13_vs_SBS5_C`, `SBS17a_vs_SBS3_T`, `SBS17b_vs_SBS17a`, `SBS17b_vs_SBS3_T`, `SBS18_vs_SBS5_C`, `SBS1_vs_SBS5_C`, `SBS22_vs_SBS3_T`, `SBS2_vs_SBS5_C`, `SBS7a_vs_SBS5_C`, `SBS9_vs_SBS3_T`.
2. **External `nonPCAWG` WGS (`a1_nonpcawg/wgs_dd/` & `a2_mechanistic/dd_dissect/nonPCAWG_*`):**
   - `SBS2_vs_SBS13` (full `±10` order-2 `dd` including `(+2,+3) G^2 = 838.5`, plus `TCA_stem0`, `hairpin_stem2plus`, `joint_tri_stem`, `linear_stem0`).
   - `MMR_MSI_T_vs_SBS3_T`, `SBS13_vs_SBS5_C`, `SBS17a_vs_SBS3_T`, `SBS17b_vs_SBS3_T`, `SBS18_vs_SBS5_C`, `SBS1_vs_SBS5_C`, `SBS22_vs_SBS3_T`, `SBS28_vs_SBS3_T`, `SBS2_vs_SBS5_C`, `SBS4_vs_SBS5_C`, `SBS7a_vs_SBS5_C`.
3. **1000G 30x Germline (`chr18` `VAL_DEV`, `chr20` `VAULT_FINAL`):**
   - **0 burned contrasts.** Neither `WEFT v1` nor `weft-audit` has unsealed `chr18` or `chr20` (confirmed by ext4 `atime` `2026-12-02` prior to Track 03).

---

## 5. Strictly Non-Burned Pre-Registered `VAL_DEV` Plan (`AUDIT 2`)

Only genuinely **non-burned** hypotheses (never previously evaluated on PCAWG `validation` or `1000G chr18`) are pre-registered for confirmatory testing upon `AUDIT 1` clearance:

1. **PCAWG `validation` (`911` donors) — 4 Pre-Registered Non-Burned Hypotheses (Holm-Bonferroni across 4):**
   - **H1 (Causal Triangle — `SBS13 C>G` vs `SBS13 C>A`):** Within-donor `donor × tri` stratified `(+2,+3)` `T9` and `T_cond(RC_odd | RC_even)` + frozen `DEV` 1-df projection (with donor-cluster bootstrap SE), testing whether `SBS13 C>G` separates strongly from `SBS13 C>A` while `SBS13 C>A vs SBS2 C>T` remains non-positive.
   - **H2 (Conditional `RC-odd` Subspace & `off(6)` Dominance on `SBS2 vs SBS13`):** Conditional `T_cond(RC_odd | RC_even)` and `T_cond(off | diag)` on `(+2,+3)` (never computed in `WEFT v1`, which tested only unfactored 9-df `G^2`), plus 5-fold CV `ΔLL` above Order-1 + composition cubics + hairpins. *(Note: unfactored `T9` on `SBS2 vs SBS13` is burned and reported strictly as non-confirmatory.)*
   - **H3 (OK-Seq Replication Strand Symmetry):** Conditional `RC-odd` and frozen `DEV` `(+2,+3)` `SBS2 vs SBS13` projection stratified by OK-Seq leading vs lagging strand (`|RFD| >= 0.25`), reporting 95% CI on `Δγ_lag-lead`.
   - **H4 (Non-CpG `SBS5` 6-Class Transversion Null):** 6-class 50-bp GC-matched `SBS5` calibration + `max T9` across all 189 pairs (never evaluated on PCAWG `validation`).
2. **1000G 30x `chr18` (`VAL_DEV`, completely unburned) — 2 Pre-Registered Hypotheses (Holm-Bonferroni across 2):**
   - **H5 (`chr18` `(-5,-4)` Biophysical `dG+Roll+Twist` & `RC-even` Dominance):** `50-kb` block-sandwich `T9`, conditional `T_cond(RC_even | RC_odd)` and `T_cond(dG+Roll+Twist | phys_perp)` on `chr18` `±3..±8` (with `true_cpg` exclusion).
   - **H6 (`chr18` Non-APOBEC `VCN` `C>G` & `C>A` vs `C>T` `(+2,+3)` `RC-odd` Axis):** `50-kb` block-sandwich conditional `Z_odd | RC_even` (2-sided) for `VCN C>G vs C>T` and `VCN C>A vs C>T` (testing the corrected `DEV` finding that germline `(+2,+3)` separates `C>T` from *both* transversions, with `C>G vs C>A` null).
   - *(Note: Somatic `v02b` non-APOBEC contrasts are retained as `DEV`-only descriptive/exploratory per O.J.R.'s `T03-S5` scope narrowing and are NOT entered into `VAL_DEV`.)*


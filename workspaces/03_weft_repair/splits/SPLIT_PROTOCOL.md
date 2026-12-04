# Split & Vault Seal Protocol — `03_weft_repair` (`WEFT-Repair`)

> **Provenance & Dated Amendments (`T03-S23`):**
> - **2026-12-04 08:40 UTC (Initial Lock, `v0.1`):** §1, §2, and §3A locked prior to touching any real biological data in `03_weft_repair`.
> - **2026-12-04 13:35 UTC (`AUDIT 1`, Pass 2 Amendment):** Added §3B (`scratch/` external KO & OK-Seq SHA256s), §4 (voluntary `WEFT v1` burned-claims ledger), and initial §5 `VAL_DEV` plan.
> - **2026-12-04 15:45 UTC (`AUDIT 1`, Pass 3 Amendment):** Replaced §5 with operational, test-by-test pre-registered `VAL_DEV` specification (Families 1 & 2, 9 primary tests, few-cluster-valid H1 inference, TOST margins, fixed `lag_sign = +1`), added SHA256 locks for `v01_frozen_dev_sbs2_sbs13_template.json` and `v03_val_dev_confirmatory.py`, added direct source URLs for Zou/OK-Seq, corrected germline replication provenance, and logged `VAULT_FINAL` `manifest.json` metadata disclosure.
> - **2026-12-04 19:05 UTC (`AUDIT 1`, Pass 4 Amendment — `T03-S25`, `T03-S26`):** Upgraded H3 TOST SE to donor-cluster conservative `max(se_model, se_donor_jackknife_cr1)` over all donors in the `dd`; added `T03-S26` hygiene riders (exact $2^K$ sign-flip when $K \le 20$, `K_eff` & per-donor sign count, analytic CR1 docstring, one-sided H1b wording `γ < +0.25`, safe `K_inf < 2` FAIL dict, one-shot no-overwrite guard + runtime SHA256 recording on unseal, unclustered label on H2a/H2b); re-locked `v03_val_dev_confirmatory.py` SHA256 (`1eec3f69...`) and updated `DEV` dry-run row.
> - **2026-12-04 19:48 UTC (`AUDIT 2` GO -> `VAULT_FINAL` Pre-Registration Amendment):** Following `AUDIT 2` straight GO (`docs/audit/AUDIT_LOG.md` L1505–1610), added §3C SHA256 lock for `v04_vault_final_confirmatory.py` (`dd04cabe...`) and §6 `VAULT_FINAL` Pre-Registration (`nonPCAWG` WGS `hg19` + `1000G chr20`, same 9 primary tests/statistics/margins/Holm families, `K_inf >= 10` hard FAIL rule, pre-unseal schema bridge validation on `DEV`/`VAL_DEV` only, artifact & `min_dist >= 10 bp` guards, and `secondary_2s_p_zero` label). Zero `nonPCAWG` or `chr20` files have been opened.
>
> **Governance:** Two-Speed `SANDBOX` (`DEV` only) -> Builder-Submitted `CONFIRMATORY` (`AUDIT 1` -> `VAL_DEV` -> `AUDIT 2` -> `VAULT_FINAL` -> `AUDIT 3`).
> **Holdout Scope Ruling (O.J.R., 2026-12-04):** Held-out splits are defined **within-track only**; parent `WEFT v1` or sibling-track analyses do not burn Track 03's `VAL_DEV`/`VAULT_FINAL`. Section 4 is retained as voluntary extra conservatism.

---

## 1. Strict Disjoint Split Definitions

### A. Somatic Cancer WGS (Mystery B: `SBS2 vs SBS13` `+2..+8`; Mystery A: `SBS5`)
- **`DEV` (SANDBOX Open — Only Data Touched in `v0.1`–`v0.2b`):**
  - PCAWG `discovery` donor split (`split == "discovery"`, 920 donors) from frozen `/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv`.
  - Pre-extracted cohort files strictly under `/home/oliver/code/WEFT/data/pcawg/cohorts/discovery/` (`SBS2.tsv.gz`, `SBS13.tsv.gz`, `SBS5_C.tsv.gz`, etc.).
  - Raw PCAWG MAF (`/home/oliver/code/WEFT/data/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`) filtered **as the very first line of every parser loop** to aliquots belonging strictly to `split == "discovery"`.
- **`VAL_DEV` (SEALED Throughout `SANDBOX` — Untouched Until `AUDIT 1` Clears):**
  - PCAWG `validation` donor split (`split == "validation"`, 911 donors, zero donor/specimen/aliquot overlap with `discovery`).
- **`VAULT_FINAL` (SEALED Throughout `SANDBOX` & `VAL_DEV` — Untouched Until `AUDIT 2` Clears):**
  - External independent non-PCAWG WGS cohorts under `/home/oliver/code/WEFT/data/nonpcawg/`.

### B. 1000G 30x Germline Polymorphism (Same-Individuals, Different-Chromosome Replication)
- Inherited from `weft-audit` Habitat #2 chromosome split (note: `chr22`, `chr18`, and `chr20` come from the same 1000G individuals, so `chr18` vs `chr22` is **same-individuals, independent-chromosome** replication, not independent individuals):
  - **`DEV` (SANDBOX Open):** `chr22` (`chr22_a3_bench.tsv.gz`, `1000g_30x_chr22.annotated.vcf.gz`).
  - **`VAL_DEV` (SEALED):** `chr18` (`1000g_30x_chr18.annotated.vcf.gz`).
  - **`VAULT_FINAL` (SEALED):** `chr20` (`1000g_30x_chr20.annotated.vcf.gz`).

### C. Experimental Repair-KO Clones (`v0.2+`, `Petljak 2022` / `Zou 2021`)
- Zero-peeking **1-df frozen transfer**: all projection templates (`Δθ_DEV`, `V_4` / DNA-shape subspaces) are frozen on PCAWG `DEV` *before* evaluating on experimental KO clones.

---

## 2. Mandatory First-Line Parser Vault Guard
Every real-data script in `workspaces/03_weft_repair/scripts/` MUST:
1. Verify locked SHA256 checksums before parsing any SNV.
2. Enforce a **first-line path & record exclusion guard** rejecting any path containing `validation`, `nonpcawg`, `chr18`, or `chr20` during `DEV` runs (and rejecting `nonpcawg` / `chr20` during `VAL_DEV` runs), and skipping any PCAWG donor outside the active split.

---

## 3. Cryptographic SHA256 Checksums

### A. Frozen Local `WEFT` Reference & `DEV` Files (Locked 2026-12-04 08:40 UTC)
```text
854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c  /home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv
765ba9ed3151288ed8a6777ef07b274f5802553e0650970dc7d39be431439975  /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/SBS2.tsv.gz
cd05cd39e86c89f587c33a61ddb7ecaae7e59c4e1422265dff61d3a74c8f267e  /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/SBS13.tsv.gz
5b53d950523ace8ff5ce078ab38bd6895f8a00cfd9caa435fc94c6acb775dfde  /home/oliver/code/WEFT/data/pcawg/cohorts/discovery/SBS5_C.tsv.gz
d8f8399d6a4e4d9f4c2e7c77594615d848200cd6ba3ad1cf270afd9840067ae9  /home/oliver/code/WEFT/data/germline/chr22_a3_bench.tsv.gz
```

### B. External `scratch/` Experimental KO & OK-Seq Inputs (Locked 2026-12-04 13:35 UTC; URLs completed 15:45 UTC)
Canonical sources & SHA256 checksums verified on load by every `v02_*` / `v03_*` script:
- **Petljak et al. (2022) *Nature* (`doi:10.1038/s41586-022-04972-y`):**
  - `Table_S8_SBS.txt`: `https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-022-04972-y/MediaObjects/41586_2022_4972_MOESM10_ESM.zip`
  - `41586_2022_4972_MOESM3_ESM.xlsx`: `https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-022-04972-y/MediaObjects/41586_2022_4972_MOESM3_ESM.xlsx`
- **Zou et al. (2021) *Nature Cancer* (`doi:10.1038/s43018-021-00200-0`, Mendeley Data `doi:10.17632/ymn3ykkmyx.3`):**
  - `denovo_subs_43genes.txt`: `https://data.mendeley.com/public-files/datasets/ymn3ykkmyx/files/` (archive `ymn3ykkmyx-3.zip` via `https://data.mendeley.com/datasets/ymn3ykkmyx/3`)
- **OK-Seq RFD Tracks (`CL-CHEN-Lab/OK-Seq`, hg19):**
  - `HeLa_S3_RFD.bw`: `https://github.com/CL-CHEN-Lab/OK-Seq/raw/master/data/RFD_bigwig/HeLa_S3_RFD.bw`
  - `GM06990_RFD.bw`: `https://github.com/CL-CHEN-Lab/OK-Seq/raw/master/data/RFD_bigwig/GM06990_RFD.bw`

```text
2fb5d95894edb9eb5fc3fdc56d36107fbf88929076e7b7dbf7ad5ee9e0744bca  scratch/03_weft_repair/petljak2022/41586_2022_4972_MOESM10_ESM/Table_S8_SBS.txt
f9e50e8987478ccff83557ab4815b20bb0108cdc159f98eeb6cb8daa2f674f01  scratch/03_weft_repair/petljak2022/41586_2022_4972_MOESM3_ESM.xlsx
6531b537b8043baf037b7f3f6877858a583544838b667b566cbd788f51619039  scratch/03_weft_repair/zou2021/ymn3ykkmyx-3/MutationData/denovo_subs_43genes.txt
573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c  scratch/03_weft_repair/okseq_rfd/HeLa_S3_RFD.bw
0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2  scratch/03_weft_repair/okseq_rfd/GM06990_RFD.bw
```

### C. Frozen `DEV` Templates & Pre-Registered Confirmatory Scripts (`T03-S20`, `T03-S25`, `VAULT_FINAL`)
```text
9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe  workspaces/03_weft_repair/results/v01_frozen_dev_sbs2_sbs13_template.json
1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee  workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py
dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6  workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py
```

---

## 4. Voluntary Burned-Claims Ledger & `VAULT_FINAL` Metadata Disclosure (`T03-S1`, `T03-S23`)

1. **Parent `WEFT v1` historical evaluations (voluntary conservatism):** Parent `WEFT v1` previously evaluated unfactored 9-df `SBS2_vs_SBS13` (plus `TCA_stem0`/`hairpin`/`linear` dissections and 11 other signature pairs) on PCAWG `validation` and `nonPCAWG`. Even though O.J.R.'s 2026-12-04 holdout-scope ruling defines holdouts within-track only, we voluntarily exclude unfactored `SBS2 vs SBS13` `T9` from confirmatory claims in §5 and report it strictly as non-confirmatory context.
2. **Germline `chr18`/`chr20`:** No Track 03 script has ever opened `1000g_30x_chr18.annotated.vcf.gz` or `1000g_30x_chr20.annotated.vcf.gz` (verified by code guards and 2026-12-02 ext4 `atime`).
3. **`VAULT_FINAL` `nonpcawg/cohorts/manifest.json` 13:36:11 `atime` disclosure (`T03-S23`):** No Track 03 script or Chat 3 command opened `nonpcawg/cohorts/manifest.json` (our §4 ledger was compiled exclusively via `ls -1 ~/code/WEFT/benchmarks/results/...`). If a sibling chat or background process touched `manifest.json` at 13:36:11, Chat 3 has never read its contents; all `nonpcawg` data files remain untouched since 2026-12-03.

---

## 5. Operational Pre-Registered `VAL_DEV` Analysis Plan (`AUDIT 2`; `T03-S20`, `T03-S21`)

Implemented verbatim in frozen `workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py` (`SHA256: 1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee`), dry-run on `DEV` (`results/v03_dev_dryrun_confirmatory.json`, **9/9 PASS**). Upon `AUDIT 1` GO, it is executed **once** (enforced by one-shot no-overwrite guard; runtime SHA256s of `MAF_GZ`, `PROB_CSV`, and `chr18` VCF logged in output JSON) via:
`python3 workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py --split val_dev --confirm-audit1-go`

### Family 1 — PCAWG `validation` (`911` donors; 5 primary tests, Holm-Bonferroni at family-wise $\alpha = 0.05$)
- **Cohort construction:** Raw PCAWG MAF filtered strictly to `split == "validation"` aliquots, `Variant_Type == "SNP"`, `i_OXOGFAIL/i_REMAPFAIL/i_snv_near_indel != True`, `i_repeat_masker` empty, unique `(chr, pos, alt)`, joined with `SigProfilier_PCAWG_WGS_probabilities_SBS.csv` at `P(SBS2) >= 0.70` (`C>T` only) or `P(SBS13) >= 0.70` (`C>G` or `C>A` only).
- **Few-cluster-valid inference (`T03-S21`, `T03-S26`):** For H1a & H1b, `K_inf` counts only donors contributing $\ge 1$ SNV to *both* arms within at least one shared trinucleotide stratum (pre-registered minimum **`K_inf >= 10`**; if `K_inf < 2`, returns a pre-registered FAIL dict). Conservative SE = `max(se_model, se_cr1)` where `se_cr1` is the analytic CR1 cluster SE $\sqrt{\tfrac{K}{K-1}\sum_k (u_k - \hat\gamma h_k)^2}/\sum_k h_k$, evaluated against $t_{K_{\text{inf}}-1}$ (co-reporting `K_eff = (Σh)²/Σh²`, per-donor $\gamma_k > 0$ count, and exact $2^K$ donor sign-flip p-value when $K_{\text{inf}} \le 20$).
- **Donor-cluster TOST SE for H3 (`T03-S25`):** H3 uses `se_cons = max(se_model, se_donor_jackknife_cr1)` computed via exact delete-1 donor jackknife over all donors in the `dd` ($K = 91$ on `DEV`), with normal reference in both TOST arms and the 95% CI.

| Test ID | Contrast & Stratification | Primary Statistic | Sidedness / Null | Success Rule (Holm across 5) | `DEV` Dry-Run Result |
|---|---|---|---|---|---|
| **H1a** | `SBS13(C>G) vs SBS13(C>A)` `(+2,+3)`, `donor × tri` | Frozen `b_23_fg` $\hat\gamma / \text{se}_{\text{cons}}$ ($t_{K_{\text{inf}}-1}$) | 1-sided ($\gamma > 0$) | `K_inf >= 10` & $\hat\gamma > 0$ & `p_holm < 0.05` | `K_inf=14` (`K_eff=4.9`, `14/14 >0`), $\hat\gamma=+0.9259 \pm 0.0729$, `p_holm=1.59e-8` (exact $2^{14}$ `p=6.10e-5`, **PASS**) |
| **H1b** | `SBS13(C>A) vs SBS2(C>T)` `(+2,+3)`, `donor × tri` | One-sided upper bound $(\hat\gamma - 0.25) / \text{se}_{\text{cons}}$ ($t_{K_{\text{inf}}-1}$) | 1-sided ($\gamma < +0.25$) | `K_inf >= 10` & `p_holm < 0.05` | `K_inf=14` (`K_eff=4.76`), $\hat\gamma=-0.1027 \pm 0.0736$, `p_holm=3.51e-4` (**PASS**) |
| **H2a** | `SBS13(C>G+C>A) vs SBS2(C>T)` `(+2,+3)`, `donor × tri` | Unclustered model `T_cond(RC_odd_3df \| RC_even_6df)` ($\chi^2_3$) | 1-sided upper | `p_holm < 0.05` | `T=253.94`, `p_holm=3.67e-54` (**PASS**) |
| **H2b** | `SBS13(C>G+C>A) vs SBS2(C>T)` `(+2,+3)`, `donor × tri` | Unclustered model `T_cond(off_6df \| diag_3df)` ($\chi^2_6$) | 1-sided upper | `p_holm < 0.05` | `T=414.44`, `p_holm=1.10e-85` (**PASS**) |
| **H3** | OK-Seq HeLa (`\|RFD\| >= 0.25`, **fixed `lag_sign = +1`**) lag vs lead `dd` `(+2,+3)` | TOST on frozen `b_23_fg` $\Delta\gamma_{\text{lag-lead}}$ using `max(se_model, se_donor_jackknife_cr1)` | TOST $\|\Delta\gamma\| < 0.30$ | `p_TOST_holm < 0.05` | $\Delta\gamma=+0.1006 \pm 0.0921$ (`CI [-0.0799, +0.2811]`), `p_holm=0.01519` (**PASS**) |

### Family 2 — 1000G 30x `chr18` (`VAL_DEV`, unburned; 4 primary tests, Holm-Bonferroni at family-wise $\alpha = 0.05$)
- **Cohort construction:** `1000g_30x_chr18.annotated.vcf.gz` (`FILTER == "PASS"`, biallelic SNVs matching uppercase repeat-masked `hg38.fa.gz` over 51-bp window, true CpG excluded for C-mutations). For H4a/H4b, 2:1 local `±500 bp` (`MIN_SEP=32`) exact-trinucleotide + 50-bp GC-matched (`±1`) repeat-masked controls (deterministically capped at `40,000`/class, class-stratified sum across 6 pyrimidine classes). All SEs use exact **50-kb block sandwich** variance.

| Test ID | Contrast & Pair | Primary Statistic | Sidedness / Null | Success Rule (Holm across 4) | `DEV` (`chr22`) Dry-Run Result |
|---|---|---|---|---|---|
| **H4a** | Class-stratified SNV vs 2:1 local ctrl, `(-5,-4)` | 50-kb sandwich `T_sand(dG+Roll+Twist, 3 df)` ($\chi^2_3$) | 1-sided upper + `RC-even > RC-odd` | `p_holm < 0.05` & `T_cond(RC_even\|odd) > T_cond(RC_odd\|even)` | `T_3_sand=18.49`, `30.24 > 3.45`, `p_holm=3.48e-4` (**PASS**) |
| **H4b** | Class-stratified SNV vs 2:1 local ctrl, `(-5,-3)` | 50-kb sandwich `T9_sand` ($\chi^2_9$) | 1-sided upper + `RC-even > RC-odd` | `p_holm < 0.05` & `T_cond(RC_even\|odd) > T_cond(RC_odd\|even)` | `T9_sand=55.28`, `53.90 > 7.59`, `p_holm=3.24e-8` (**PASS**) |
| **H5a** | `VCN C>G vs C>T`, `(+2,+3)`, `tri`-stratified | 50-kb sandwich conditional `Z_odd \| RC_even6` (frozen `b_odd`) | 2-sided (with sign $> 0$) | `Z > 0` & `p_2s_holm < 0.05` | `Z_sand=+6.20`, `p_holm=2.30e-9` (**PASS**) |
| **H5b** | `VCN C>A vs C>T`, `(+2,+3)`, `tri`-stratified | 50-kb sandwich conditional `Z_odd \| RC_even6` (frozen `b_odd`) | 2-sided (with sign $> 0$) | `Z > 0` & `p_2s_holm < 0.05` | `Z_sand=+4.87`, `p_holm=2.28e-6` (**PASS**) |

*(Non-confirmatory / exploratory exclusions: Somatic `v02b` contrasts, `SBS5` 6-class heterogeneity, `VCN C>G vs C>A` secondary arm, and unfactored `SBS2 vs SBS13` `T9` are excluded from confirmatory pass/fail scoring.)*

---

## 6. Operational Pre-Registered `VAULT_FINAL` Analysis Plan (`AUDIT 3`; Post-`AUDIT 2` GO)

Implemented verbatim in frozen `workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py` (`SHA256: dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6`), which imports `v03_val_dev_confirmatory.py` (`1eec3f69...`, untouched). Note (`T03-S31(5)`): `v04`'s `dev`/`val_dev` regression check exercises `v03` code directly; the new `vault_final` code paths (`run_nonpcawg_family1` and `run_germline_chr20`) were independently verified pre-unseal via Claude Fable's `DEV`-only smoke test (`scratchpad/smoke_v04.py` from `git archive e5e9b5e`, `AUDIT_LOG.md` L1714–1722: `0` hg19 ref mismatches, exact reproduction of `v03` `family2` on `chr22` and `v04` PCAWG bridge). Upon Claude Fable pre-unseal GO (`AUDIT_LOG.md` L1699–1743) and explicit O.J.R. authorization, it was executed **once** (without `--out-path`; enforced by `--confirm-audit2-preunseal-go` + one-shot no-overwrite guard; runtime SHA256s of all 4 `VAULT_FINAL` inputs logged in `results/v04_vault_final_confirmatory.json`) via:
`python3 -u workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py --split vault_final --confirm-audit2-preunseal-go`

1. **Identical 9 Primary Tests, Statistics, Margins, & Holm-Bonferroni Families:**
   - **Family 1 (`nonPCAWG` WGS `hg19`; 5 primary tests, Holm at $\alpha = 0.05$):** `H1a`, `H1b` ($\gamma < +0.25$), `H2a` (unclustered model $\chi^2_3$), `H2b` (unclustered model $\chi^2_6$), `H3` (fixed `lag_sign = +1`, donor-cluster jackknife CR1 SE, TOST $|\Delta\gamma| < 0.30$).
   - **Family 2 (`1000G 30x chr20`; 4 primary tests, Holm at $\alpha = 0.05$):** `H4a`, `H4b`, `H5a`, `H5b` (exact same 50-kb block sandwich, 2:1 local GC+tri controls, seed `2026120491`, and frozen `b_odd` template).
   - **Explicit `K_inf >= 10` Hard Rule:** If `K_inf < 10` on `nonPCAWG` WGS for `H1a` or `H1b`, that test is scored **FAIL** in code (`h1a["K_inf_donors"] >= 10` / `h1b["K_inf_donors"] >= 10`); no post-hoc relaxing of `P >= 0.70` or `K_inf`.
2. **`nonPCAWG` WGS Schema Bridge & Pre-Unseal Validation (`DEV` & `VAL_DEV` Only — Zero `nonPCAWG` I/O):**
   - Schema read strictly from frozen parent extractor `/home/oliver/code/WEFT/benchmarks/a1_nonpcawg_extract.py`: WGS-only (`WGS_Other.20180413.simple.gz`), native `hg19` builds (`{"GRCh37", "hg19", "hs37d5"}`, matching `HeLa_S3_RFD.bw` with zero liftover), `vtype in {"SNP", "SNV"}`, exact PCAWG zero-overlap exclusion (`pcawg_donor_split_v1.tsv` + `pcawg_sample_sheet.tsv`).
   - Because `nonPCAWG` provides sample-level signature exposures (`nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv`) + COSMIC v3 reference profiles (`sigProfiler_SBS_signatures_2019_05_22.csv`) rather than per-SNV PCAWG MAF flags, `v04` applies: (a) Bayes posterior $P(\text{sig} \mid \text{sample}, c_{96}) \ge 0.70$ with sample `Accuracy >= 0.70`, (b) sequencing-artifact exclusion (`sum(SBS43..SBS60) / total > 0.05`, notably `SBS45` 8-oxoG), (c) `hg19.fa.gz` 21-bp uppercase soft-mask (repeat-masker proxy), and (d) same-sample `min_dist >= 10 bp` (near-indel/MNV guard).
   - Pre-unseal bridge validation on PCAWG `DEV` & `VAL_DEV` (`results/v04_nonpcawg_schema_validation_on_pcawg.json`): Bayes posterior matches official PCAWG posteriors at **`recall = 1.000`**, **`precision = 0.9655`** (`DEV`) / **`0.9464`** (`VAL_DEV`), and reproduces `H1a` $\hat\gamma = +0.9177$ vs $+0.9259$ (`DEV`) and $+0.8014$ vs $+0.8242$ (`VAL_DEV`), `K_inf = 14 / 12`, `H1b = -0.0999 / +0.0111`, `H2a = 240.22 / 292.55`, `H2b = 397.06 / 400.41`.
3. **Germline `chr20` Provenance & Secondary Labels:**
   - `1000g_30x_chr20.annotated.vcf.gz` is explicitly disclosed as a **third same-individual, independent chromosome** replication (`provenance_note = "third_same_individual_independent_chromosome_1000G_chr20"`).
   - H3's two-sided p-value against $\Delta\gamma = 0$ is explicitly labeled `secondary_2s_p_zero` (non-confirmatory); primary H3 claim remains strictly $|\Delta\gamma| < 0.30$ TOST bounded.

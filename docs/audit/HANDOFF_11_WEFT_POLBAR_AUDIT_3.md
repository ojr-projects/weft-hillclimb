# Handoff: Track 11 (`11_weft_polbar` / `WEFT-PolBar`) — `AUDIT 3` (`VAULT_FINAL`: `nonPCAWG` + `1000G chr20`)

**Date:** `2026-12-08`
**Track:** `11_weft_polbar` (`WEFT-PolBar` — Bilateral `(+2,+3)`/`(-3,-2)` `RC-Odd` Mutational Barcodes, `v0.3b`)
**Implementer:** Gemini Neon -> **External Auditor:** Claude Fable (via O.J.R.)
**Stage:** **`CONFIRMATORY — AWAITING AUDIT (AUDIT 3)`** (`VAULT_FINAL` executed **once** under Pre-Unseal GO `T11-S26`–`T11-S29`)

---

## 1. Locked Code, Pre-Run Digests & Raw Vault Commit Ledger (`T11-S28`)

All `VAULT_FINAL` code, parameters, and pre-registration remained untouched throughout execution and analysis:

| Artifact | Path / Commit | SHA256 / Value |
|---|---|---|
| **Raw Vault Commit (pre-analysis)** | `git` commit `VAULT_RAW_COMMIT` | `a54130e04f2da7690419e3100d093be7006e2495` |
| **Logs & `AUDIT_STATE` Commit** | `git` commit (`LAB_NOTEBOOK` Entry 014, `STATUS`, `AUDIT_STATE`) | `eece2ce56dda1a3386b8d13e30a4390d576d45bc` |
| **Locked Vault Runner** | [`run_vault_final_audit3.py`](../../workspaces/tier2_lab/11_weft_polbar/scripts/run_vault_final_audit3.py) | `ffabeea6009ccec27a41d8835a14d9795163336cd028c2a867fcc33e9428f6ce` |
| **Locked Pre-Registration** | [`VAULT_FINAL_PREREG.md`](../../workspaces/tier2_lab/11_weft_polbar/splits/VAULT_FINAL_PREREG.md) | `2fe0688c3a750f07b3c355beb5e9a329f5f903829d46f57d001bbc0b25d80b8a` |
| **Frozen `DEV` Params (`v0.3b`)** | [`frozen_dev_params_v03b.json`](../../workspaces/tier2_lab/11_weft_polbar/results/frozen_dev_params_v03b.json) | `bc814878b4871eda2d0547885a9ec65615405801c01be3c7b75f2767971d2a54` |
| **Frozen `PCAWG` Split Manifest** | `/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv` | `854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c` |
| **Pre-Run Digest File (`14/14` OK)** | [`vault_final_audit3_prerun_digests.txt`](../../workspaces/tier2_lab/11_weft_polbar/results/vault_final_audit3_prerun_digests.txt) | `c3e5dfbf1a6072fbb26991aa5f010c8ed7ba4a9ac34fb4160849506863cdc04f` |
| **Captured Stdout + Stderr Log** | [`vault_final_audit3_stdout.log`](../../workspaces/tier2_lab/11_weft_polbar/results/vault_final_audit3_stdout.log) | `10b01317aa7b703d5fcff59fc500974c485549fa4a2232c2142b570f42d41490` |
| **Unmodified Vault Results JSON** | [`vault_final_audit3_results.json`](../../workspaces/tier2_lab/11_weft_polbar/results/vault_final_audit3_results.json) | `787b84c4514e0aa6d44472a7649899622e73909b13fe159164538d2e276b9d13` |
| **Runtime `nonPCAWG` MAF** | `WGS_Other.20180413.simple.gz` | `38a5bb23ecfb19695b0ed606cfaba640770794fdf799b512877311b9b557e540` |
| **Runtime `nonPCAWG` Exposures** | `nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv` | `8dcb1f15d0cee88ab892656063883c0173da5afe95094ee1a55405ac7aea6fc7` |
| **Runtime COSMIC v3 Matrix** | `sigProfiler_SBS_signatures_2019_05_22.csv` | `511dc55b3afa7038eec76f694242ee9ae35f007cb4433dfbbd0c59a47bb04e40` |
| **Runtime `1000G chr20` VCF** | `1000g_30x_chr20.annotated.vcf.gz` | `60fef2bb16db39a3f63366963b95e19614eab79f6f1f1ddfedde04dbb1f27350` |

- **Execution Environment & Command (`T11-S28`):** `/home/oliver/micromamba/envs/chimera/bin/python` (`Python 3.12.16`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`), `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2`, executed alone (`1188.4s` total: `nonpcawg 1155.2s`, `chr20 ~33.2s`, exit `0`).
- **Numerical & Internal Integrity Verification:**
  - `vault_final_audit3_results.json`: **`0` NaN/Inf**; `nestedness_audit` **`90` checks (`min_train_nobs_dLL_M3_vs_mixG = +4.649731`, `min_train_raw_dLL_M3_vs_mixG = +4.651143`, `failures = 0`)**.
  - [`verify_polbar_integrity.py`](../../workspaces/tier2_lab/11_weft_polbar/scripts/verify_polbar_integrity.py): exit `0` (**`ALL 6 INTEGRITY VERIFICATION SUITES PASSED!`**).
  - **Fresh Internal `AUDIT 3` Results Integrity Reviewer (`self`, `ff339f7f`):** Verdict **`CLEAN`** (`14/14` pre-run digests OK on disk, `7/7` runtime SHA256s + `SPLIT_TSV` OK, `8/8` stdout lines match JSON verbatim, every boolean verdict verified against `VAULT_FINAL_PREREG.md`).

---

## 2. Upfront `nonPCAWG` Sample QC, Parse & Donor-Multiplicity Audit (`T11-S29`)

1. **Sample Funnel:**
   - Total exposure CSV rows: **`1,865`** (across `27` cancer types)
   - Excluded (`PCAWG` overlap): **`149`** (`n_excl_pcawg_overlap`)
   - Excluded (`Accuracy < 0.70`): **`13`** (`n_excl_acc_lt_070`)
   - Excluded (artifact `SBS43..60 > 0.05`): **`114`** (`n_excl_art_gt_005`)
   - Excluded (zero total exposure): **`0`**
   - **Clean Samples:** **`1,589`** (`1,589` unique `Sample Names`; `0` samples span `>1` `(cancer_type, doi, build)`)
   - **Active Samples Post-MAF (`hg19`/`GRCh37`/`hs37d5` autosomal QC):** **`1,419`** (`170` clean samples had zero qualifying SNVs, notably due to `286,190` `GRCh38` lines excluded by `ALLOWED_HG19_BUILDS` alongside `24,128,128` `GRCh37` and `1,298,379` `hg19` lines across clean samples).
2. **Parse & Reference Check:**
   - Total `WGS_Other.20180413.simple.gz` lines streamed: **`28,717,344`**
   - `n_ref_ok`: **`11,239,392`**
   - **`n_ref_mismatch`: `9,616` (`9,616 / 11,249,008 = 0.0855%`)** — cleanly rejected by the `hg19` reference guard; `< 0.09%` minor mismatch consistent with rare patch/liftover differences rather than a strand/build inversion.
   - `n_mindist_lt10_dropped`: **`50,651`**
   - Total qualifying SNVs at emulated `P >= 0.70`: **`7,573,381`**; at emulated `P >= 0.95`: **`2,015,966`**.
3. **Emulated Purity Caveat (`T11-S29`, per Fable `E26` Limits):**
   - `nonPCAWG` has no per-mutation `SigProfiler` posterior table. Every purity stratum (`P >= 0.70` vs `P >= 0.95`) in `VAULT_FINAL` is **emulated** from sample exposures and the COSMIC v3 96-channel reference matrix `sigProfiler_SBS_signatures_2019_05_22.csv`. Agreement with per-mutation `SigProfiler` posteriors was validated on `PCAWG` (`DEV` and `VAL_DEV`, `98.5–99.6%` concordance, `20/20` parity), not directly measurable on `nonPCAWG`.
4. **Cluster Unit & Multi-Sample-Per-Donor Audit (`T11-S29`):**
   - The clustering and bootstrap unit in `eval_nonpcawg_vault` is the **`sample`** (`cluster_unit = "sample"`), because `WGS_Other.20180413.simple.gz` stores `Cancer Type` in column 0 and `Sample Name` in column 1 with **no explicit donor-ID column**.
   - An identifier-prefix/suffix stem heuristic (`PD<digits>[a-z]...`, `_D\d*`, `_E`, `_S`, `AML`/`MDS` paired suffixes) detected **`15` multi-sample donor pairs** (`15` extra samples) across all `1,589` clean samples (`288033AML`/`288033MDS`, `461282AML`/`461282MDS`, `SJHGG019_E`/`SJHGG019_S`, and 12 `SJLGG*_D`/`SJLGG*` pairs).
   - **Critical check on `H1b` cohorts:** Inside all four `P >= 0.95` cohorts (`SBS17b M=32`, `SBS13 M=57`, `SBS2 M=25`, `SBS7a M=111`), **zero (`0`)** multi-sample donor stem pairs exist (`ff339f7f` + clean-cohort check). Inside `SBS40 C>A P >= 0.70` (`290` clean samples), `1` pair (`SJHGG019_E`/`SJHGG019_S`) exists (`K_eff` and CIs on `H1b` claim arms are unaffected by known multi-sample stems, though occult unannotated same-donor aliases cannot be excluded without metadata).

---

## 3. Complete Unfiltered `VAULT_FINAL` Outcomes

### 3.1 `H1a` — 5-Fold Held-Out `M3 vs M2` Class Generalization (`6 / 7` PASS — Threshold `>= 6/7`)

Every arm's realized cluster count `K` is reported beside its `PCAWG` subsampling `K_80` certificate (`T11-S26`):

| Arm | `n_mut` | `K` (`K_80` / `N_80`) | `K_eff` (`top`) | `dLL M3-M2` (`folds`) | `dLL frozen tx` (`folds`) | `cos_dev` | `dLL M3-mixG` (`folds`) | `VAULT_FINAL` | Caveats / Notes |
|---|---|---|---|---|---|---|---|---|---|
| `SBS17b T>G__p23` | `160,045` | `97` (`K_80=7`, `14.8k`) | `27.61` (`0.0897`) | `+2085.41` (`5/5`) | `+2077.94` (`5/5`) | `0.9996` | `+329.28` (`5/5`) | **PASS** | Primary high-margin signal |
| `SBS7a C>T__p23` | `4,750,046` | `116` (`K_80=5`, `171k`) | `27.69` (`0.1328`) | `+2260.91` (`5/5`) | `+1829.68` (`5/5`) | `0.9975` | `+1542.65` (`5/5`) | **PASS** | `DEV 0.731` purity-loss caveat |
| `SBS7a C>T__m32` | `4,750,046` | `116` (`K_80=5`, `197k`) | `27.69` (`0.1328`) | `+1565.90` (`5/5`) | `+1427.24` (`5/5`) | `0.9994` | `+9275.15` (`5/5`) | **PASS** | `VAL_DEV 0.709` non-retention caveat |
| `SBS13 C>G__p23` | `171,546` | `240` (`K_80=25`, `16.6k`) | `36.81` (`0.0977`) | `+449.92` (`5/5`) | `+405.74` (`5/5`) | `0.9990` | `+68.42` (`5/5`) | **PASS** | — |
| `SBS2 C>T__p23` | `165,472` | `263` (`K_80=25`, `19.2k`) | `32.32` (`0.1081`) | `+194.01` (`5/5`) | `+185.55` (`5/5`) | `0.9856` | `+138.66` (`5/5`) | **PASS** | — |
| **`SBS40 C>A__p23`** | **`45,222`** | **`203`** (`K_80=100`, `32.3k`) | `58.64` (`0.0510`) | **`+8.20` (`3/5`)** | **`+13.51` (`3/5`)** | `0.9712` | `+40.61` (`5/5`) | **FAIL** | **Non-replicated on `nonPCAWG` (`3/5 < 4/5`)** |
| `SBS1 C>T__p23` | `189,400` | `1,198` (`K_80=200`, `44.6k`) | `466.32` (`0.0135`) | `+98.78` (`5/5`) | `+88.70` (`5/5`) | `0.9239` | `+151.60` (`5/5`) | **PASS** | — |

*(Note: `SBS40 C>A__p23` reached `K=203 > K_80=100` but had `N=45,222` mutations — roughly half its `PCAWG DEV` (`~100k`) / `VAL_DEV` (`~114k`) burden — and scored positive out-of-sample `dLL` in only `3/5` folds, failing the `>= 4/5` fold rule. Both `SBS40` and `SBS1` were already excluded from `H1b` anti-mixture claims.)*

---

### 3.2 `H1b` — Matched-Donor Emulated Purity Test (`3 / 3` Claim Arms PASS — Threshold `>= 2/3`)

**Cross-Split Locked Rule Comparison (`T11-S26`):** Under the locked `M >= 7, K_eff >= 3.0` + `R_proj_ci_lo > max_expected_R_proj` rule, `PCAWG` passes **`2/3`** on `DEV` (`SBS17b M=28 K_eff=13.31 PASS`, `SBS13 M=10 K_eff=4.14 PASS`, `SBS2 M=6 < 7 K_eff=2.85 < 3 FAIL`) and **`1/3`** on `VAL_DEV` (`SBS17b M=28 K_eff=15.54 PASS`, `SBS13 M=7 K_eff=2.12 < 3 FAIL`, `SBS2 M=5 < 7 K_eff=1.87 < 3 FAIL`; Fable `E26`). On `nonPCAWG` (`VAULT_FINAL`), sample sizes in all three claim cohorts exceed the floor (`M = 32, 57, 25`; `K_eff = 17.51, 18.61, 10.65`) and all three clear both the base rule and Fable's CI bound (`3/3` Case `(d)`).

**Per-Arm Reading Order (`T11-S26`: `(a)` floor check -> `(b)` mixture ceiling `< 0.85` -> `(c)`/`(d)` rule pass/fail) & Complete Telemetry (`T11-S29`):**

| Arm (Role) | `M` (`K_eff`, `top`) | `n_p70` -> `n_p95` (`share95`) | `c95` / `c70_95` | `floor_ok` / `tx_ok`* (`tx_dLL`, `folds`) | `alpha95` `[CI]` | `R_proj` `[CI]` (`norm_ratio`) | Runtime Mixture Oracle (`max_exp_R`; err=`0`) | `base` / `fable_ci` / Reading |
|---|---|---|---|---|---|---|---|---|
| **`SBS17b T>G__p23`** (`claim`) | `32` (`17.51`, `0.1156`) | `113,165` -> `72,250` (`0.6384`) | `0.0227` / `0.1322` | `True` / `True` (`+1079.66`, `5/5`) | `0.68333` `[0.6433, 0.7239]` | **`1.0473` `[1.0205, 1.0767]`** (`1.0473`) | **`0.6825`** (`add+RCeven: 0.6825, 0/16`; `opp_add: 0.6731, 0/16`) | `True` / `True` / **Case `(d)` PASS** |
| **`SBS13 C>G__p23`** (`claim`, APOBEC) | `57` (`18.61`, `0.1424`) | `126,671` -> `113,694` (`0.8976`) | `0.0151` / `0.0984` | `True` / `True` (`+307.48`, `5/5`) | `0.31892` `[0.2882, 0.3468]` | **`1.0399` `[1.0084, 1.0906]`** (`1.0407`) | **`0.7300`** (`add+RCeven: 0.7266, 1/16`; `opp_add: 0.7300, 0/16`) | `True` / `True` / **Case `(d)` PASS** |
| **`SBS2 C>T__p23`** (`claim`, APOBEC subset) | `25` (`10.65`, `0.1972`) | `95,407` -> `75,400` (`0.7903`) | `0.0251` / `0.1193` | `True` / `True` (`+80.01`, `4/5`) | `0.17985` `[0.1532, 0.2070]` | **`0.9577` `[0.8339, 1.0454]`** (`0.9639`) | **`0.6514`** (`add+RCeven: 0.6472, 0/16`; `opp_add: 0.6514, 0/16`) | `True` / `True` / **Case `(d)` PASS** |
| *`SBS7a C>T__m32` (`diag`, excl. from denom)* | `111` (`31.52`, `0.1155`) | `4,734,383` -> `1,233,451` (`0.2605`) | `0.0151` / `0.1615` | `True` / `True` (`+196.07`, `5/5`) | `0.13692` `[0.1176, 0.1545]` | `1.0572` `[0.8593, 1.2506]` (`1.4093`) | `0.2871` (`add+RCeven: 0.2871, 0/16`; `opp_add: 0.2779, 0/16`) | `True` / `True` / *Diag only* |

*\*`cv_p95` internal `M3-M2` / `M3-mixG` on `P>=0.95`: `SBS17b +1085.85 (5/5) / +210.64 (5/5)`; `SBS13 +344.41 (5/5) / +57.40 (5/5)`; `SBS2 +86.02 (5/5) / +60.09 (5/5)`; `SBS7a m32 +307.74 (5/5) / +3632.42 (5/5)`.*

**Required Anti-Mixture & Independence Qualification (`T11-S26`, `T11-S27`, `T11-S29`):**
1. **What `tx_ok` does NOT prove (`T11-S27`):** `tx_ok` tests only whether the `P >= 0.95` sample set aligns with the frozen `PCAWG DEV` `RC-odd` direction (`dLL_frozen_tx > 0` in `>= 4/5` folds). It is **NOT anti-mixture evidence**: if a signature's `PCAWG DEV` signal were itself caused by a labelled mixture, a similar mixture in `nonPCAWG` would also agree with that direction and pass `tx_ok` (Fable `E29`).
2. **Locked-Rule Power (`E28`, NOT floorless estimates):** Under the locked rule (`M >= 7, K_eff >= 3.0` + `R_proj_ci_lo > max_expected_R_proj`), Fable `E28` (`PCAWG DEV+VAL_DEV` without replacement) estimates genuine power at **`0.355` (`M=7`), `0.485` (`M=8`), `0.705` (`M=9`), `0.79` (`M=10`), `0.955` (`M=12`), `1.00` (`M=15`)** for `SBS13` (floor-met fraction `0.45 -> 0.83 -> 0.995`), and **`0.775` (`M=7`), `0.955` (`M=8`), `1.00` (`M=9`)** for `SBS2`. Both real `nonPCAWG` APOBEC cohorts (`M=57, K_eff=18.61`; `M=25, K_eff=10.65`) sit far above those power knees (`SBS17b` was unsimulated in `E28` for compute, passing both `PCAWG` halves with `K_eff > 13` and `nonPCAWG` with `K_eff = 17.51`).
3. **Locked-Rule Mixture False-Pass Rate (`E29`):** Without the transfer filter that mechanically rejects random-direction synthetic mixtures, Fable `E29` shows that calibrated mixtures at `SBS13` geometry (`share95=0.898, c95=0.012, c70_95=0.103`) pass the base purity rule in `38/200` (`19%`) draws at `(M=7, K_eff=3.22)`, `36/200` at `(7, 7.0)`, and `21/200` at `(10, 4.43)`, whereas adding **`R_proj_ci_lo > max_expected_R_proj` cuts false passes 3x–4x to `2.5–6.5%` (`13/200`, `9/200`, `5/200`)** for `add + RC-even vs flat` and **`0.5–1.0%` (`2/200`, `1/200`)** for `opposite_additive`. (Note: runtime oracle above includes `tx_ok`, so its `0/16` and `1/16` tallies are shown alongside `E29`'s unconditional rates rather than as zero-FPR claims; notice also `SBS13`'s `1/16` draw had `max_R_proj = 0.8636 < 1.0084`, while observed `nonPCAWG` `R_proj_ci_lo = 1.0084 > 0.7300`.)
4. **`SBS13` and `SBS2` Overlap (`25/25`, `100%`, `T11-S27`):** Across `nonPCAWG` clean samples, **`26/26` (`100%`)** of `SBS2 C>T P >= 0.95` samples also satisfy `SBS13 C>G P >= 0.95` (`58` total); post-MAF (`active`), **`25/25` (`100%`)** of `SBS2` `H1b` samples are a strict subset of the `57` `SBS13` `H1b` samples (`25` overlapping APOBEC tumors; `SBS13`-only `32`, `SBS2`-only `0`). Thus `SBS13` and `SBS2` represent **one coupled APOBEC co-occurrence signal rather than two independent donor replications**.
5. **Separate Margin Scoping (`T11-S23`/`T11-S29`):** **`SBS17b T>G__p23`** (`alpha95 = 0.68333`, `95% CI [0.6433, 0.7239]`, `R_proj = 1.0473 [1.0205, 1.0767]` vs `max_exp = 0.6825`) is the sole high-amplitude primary anti-mixture arm and shares only **`1`** `P >= 0.95` sample with `SBS13` (`0` with `SBS2`). Its margin is NOT lent to the lower-amplitude APOBEC arms (`alpha95 = 0.3189` and `0.1799`). Diagnostic **`SBS7a C>T__m32`** (`M=111, share95=0.2605`) passes on `nonPCAWG` (`1.0572 [0.8593, 1.2506] > 0.2871`) outside the claim denominator, but does not reverse `SBS7a C>T__m32`'s `VAL_DEV` (`0.7092 [0.5364, 0.8922]`) non-retention.

---

### 3.3 `H1c` — Single-Trinucleotide `M3 vs M2` Direction Persistence (`5 / 5` PASS — Threshold `>= 4/5`)

*(Direction persistence above `M2`; **NOT** anti-mixture evidence — `T11-S23` / `T11-S29`)*

| Arm | `n_mut` | `K` (`K_80` / `N_80`) | `K_eff` (`top`) | `dLL M3-M2` (`folds`) | `dLL frozen tx` (`folds`) | `dLL M3-mixG` (`folds`) | `VAULT_FINAL` |
|---|---|---|---|---|---|---|---|
| `SBS17b_CTT>G__p23__p70` | `102,116` | `97` (`K_80=10`, `12.9k`) | `26.99` (`0.0951`) | `+1363.46` (`5/5`) | `+1355.26` (`5/5`) | `+281.82` (`5/5`) | **PASS** |
| `SBS17b_CTT>G__p23__p95` | `65,335` | `32` (`K_80=5`, `13.7k`) | `18.98` (`0.1049`) | `+963.77` (`5/5`) | `+958.18` (`5/5`) | `+203.62` (`5/5`) | **PASS** |
| `SBS7a_TCC>T__p23__p70` | `2,054,407` | `115` (`K_80=25`) | `34.23` (`0.1085`) | `+1354.45` (`5/5`) | `+439.91` (`4/5`) | `+1635.20` (`5/5`) | **PASS** |
| `SBS7a_TCC>T__m32__p70` | `2,054,407` | `115` (`K_80=5`) | `34.23` (`0.1085`) | `+1828.89` (`5/5`) | `+1466.56` (`5/5`) | `+3700.25` (`5/5`) | **PASS** |
| `SBS13_TCA>G__p23__p70` | `71,178` | `240` (`K_80=25`, `6.4k`) | `43.16` (`0.0836`) | `+289.46` (`5/5`) | `+178.90` (`5/5`) | `+41.58` (`5/5`) | **PASS** |

---

### 3.4 `H2` — Unseen-Sample `gamma_te` Classifier (`4 / 4` PASS — Threshold `4/4`)

*(Frozen `PCAWG DEV` `delta_dev` applied to `gamma_te` ONLY; **NOT** anti-mixture evidence — `T11-S23` / `T11-S29`)*

| Pair | `(nA, nB)` (`n_80/class`) | `gamma_te AUC` `[95% CI]` | `M2` Zero-Odd Control AUC | `VAULT_FINAL` | Notes |
|---|---|---|---|---|---|
| `SBS17b_vs_SBS5__T>G` | `(67, 92)` (`10/class`) | **`0.9593`** `[0.9210, 0.9888]` | `0.5033` | **PASS** | — |
| `SBS17b_vs_SBS40__T>G` | `(67, 26)` (`15/class`) | **`0.8938`** `[0.8094, 0.9644]` | `0.5256` | **PASS** | — |
| `SBS13_vs_SBS5__C>G` | `(121, 121)` (`40/class`) | **`0.8275`** `[0.7689, 0.8765]` | `0.5089` | **PASS** | — |
| `SBS7a_vs_SBS2__C>T` | `(115, 129)` (`30/class`) | **`0.9194`** `[0.8749, 0.9557]` | `0.4938` | **PASS** | Carries `SBS7a` purity caveat |

---

### 3.5 `H3` — Withdrawn Pre-Registration Omission

- **`H3` (`OMITTED_WITHDRAWN_POST_VAL_DEV`):** Omitted from `VAULT_FINAL` per preregistration after failing `VAL_DEV` replication (`DEV rho = 0.6214` -> `VAL_DEV rho = 0.3250, p_one_perm = 0.11338`).

---

### 3.6 `H4` — `1000G 30x chr20` Re-Anchored `PCAWG DEV SBS5` Transfer (`5 / 5` PASS `> +5.0` nats)

*(Provenance note: **same `1,000 Genomes` individuals as `DEV chr22` and `VAL_DEV chr18`, tested on an independent autosome `chr20`** — NOT an independent human cohort.)*

| Frozen `DEV SBS5` Cell | `n_test` (`chr20`) | `reanch_dLL_M3_vs_M2` (Threshold `> +5.0`) | Descriptive `M3_tx vs mixG` | `VAULT_FINAL` |
|---|---|---|---|---|
| `C>G__p23` | `99,474` | **`+49.66`** | `+61.10` | **PASS** |
| `C>T__p23` | `466,041` | **`+13.57`** | `+35.41` | **PASS** |
| `C>A__p23` | `109,378` | **`+57.95`** | `+222.24` | **PASS** |
| `T>A__m32` | `66,038` | **`+86.99`** | `+49.31` | **PASS** |
| `T>G__p23` | `72,318` | **`+72.84`** | `-10.81` | **PASS** |

---

## 4. Failure Decision Map & Narrowed Claims (`VAULT_FINAL_PREREG.md`)

1. **`H1a` Narrowing — `SBS40 C>A__p23` Non-Replication:** Although `H1a` cleared the family gate (`6/7 >= 6/7`), **`SBS40 C>A__p23` failed replication on `nonPCAWG` (`+8.20` nats, `3/5` folds < `4/5`)** despite `K=203` clusters (`N=45,222`, ~40% of its `PCAWG` split burdens). Per `VAULT_FINAL_PREREG.md`, **`SBS40 C>A__p23` is withdrawn from cross-cohort generalization claims**.
2. **`H1b` Bounded Anti-Mixture Claim:** All 3 claim arms passed (`3/3`), led separately by primary high-margin **`SBS17b T>G__p23`** (`R_proj = 1.0473 [1.0205, 1.0767] > 0.6825`, `alpha95 = 0.6833`, `M = 32, K_eff = 17.51`, `31/32` non-APOBEC samples). Co-occurring **`SBS13 C>G__p23`** (`M = 57`) and **`SBS2 C>T__p23`** (`M = 25`) count as **one coupled APOBEC sample replication** (`25/25` overlap), bounded by `E26`'s emulated-posterior assumption (`PCAWG`-only validation) and `E29`'s `0.5–6.5%` calibrated-mixture tail at small-`M` floor (`SBS13` geometry). **`SBS7a C>T__p23`** (`DEV 0.731`) and **`SBS7a C>T__m32`** (`VAL_DEV 0.709` non-retention, diagnostic only on `nonPCAWG`) remain excluded from purity-retention anti-mixture claims.
3. **`H3` Remains Withdrawn** (`VAL_DEV rho = 0.325, p = 0.113`).

---

## 5. Steer Resolution Ledger (`T11-S26`–`T11-S29`)

| Steer | Tag | Resolution & Verification |
|---|---|---|
| **`T11-S26`** | WORDING | Resolved in `LAB_NOTEBOOK.md` (Entry 014), `STATUS.md`, `AUDIT_STATE.md`, and §3.1–§3.4 above: dropped unfloored power/penalty wording, cited Fable `E28` (`0.355`–`1.00` for `SBS13`, `0.775`–`1.00` for `SBS2`), applied `(a)`–`(d)` reading order, reported `DEV (2/3)` & `VAL_DEV (1/3)` alongside `nonPCAWG (3/3)`, and placed `K`/`(nA,nB)` next to `K_80`/`n_80`. |
| **`T11-S27`** | WORDING | Resolved: dropped transfer-filtered mixture-rate wording, cited Fable `E29` (`2.5–6.5%` / `0.5–1.0%`), stated `tx_ok` is NOT anti-mixture evidence, and quantified exact `25/25` (`100%`) `SBS2 ⊂ SBS13` active sample overlap. |
| **`T11-S28`** | WORDING | Resolved: recorded `/home/oliver/micromamba/envs/chimera/bin/python` + versions in `vault_final_audit3_prerun_digests.txt` (`14/14` hashes excluding vault files), captured `2>&1` in `vault_final_audit3_stdout.log`, ran alone (`1188.4s`), committed raw outputs at `VAULT_RAW_COMMIT=a54130e0` before analysis, and updated `AUDIT_STATE.md`. |
| **`T11-S29`** | WORDING | Resolved: reported all `H1b` claim + diagnostic metrics and oracle outputs (§3.2), upfront QC/parse counts incl. `n_ref_mismatch = 9,616 (0.0855%)` and `1,865 -> 1,589 -> 1,419` (§2), emulated-posterior caveat (`E26`), sample cluster unit + stem donor check (`15` overall, `0` inside `H1b P>=0.95`), `SBS17b` margin separation, `H1c`/`H2` non-anti-mixture scoping, and `SBS40 C>A` non-replication withdrawal. |

---

## 6. Copy-Paste Prompt for Claude Fable (`AUDIT 3`)

```text
Please conduct AUDIT 3 (`VAULT_FINAL`: nonPCAWG + 1000G chr20) for Track 11 (`11_weft_polbar`) via `docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_3.md`, `workspaces/tier2_lab/11_weft_polbar/results/vault_final_audit3_prerun_digests.txt`, `workspaces/tier2_lab/11_weft_polbar/results/vault_final_audit3_stdout.log`, `workspaces/tier2_lab/11_weft_polbar/results/vault_final_audit3_results.json` (`VAULT_RAW_COMMIT=a54130e04f2da7690419e3100d093be7006e2495`, runner `ffabeea6...`, prereg `2fe0688c...`), `workspaces/tier2_lab/LAB_NOTEBOOK.md` (Entry 014), and `AUDIT_STATE.md`.
```

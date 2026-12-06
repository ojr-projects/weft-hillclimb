# Audit Handoff — Track 11 (`WEFT-PolBar`, Intake `F01`) — `AUDIT 2` (`PCAWG VAL_DEV` + `1000G chr18`)

- **Track:** `11_weft_polbar` (`WEFT-PolBar`, Intake `F01`)
- **Governance Stage:** Builder Self-Submission for **`AUDIT 2` (`VAL_DEV` Replication Audit — Pre-Unseal of `VAULT_FINAL`)** (`AGENTS.md` §3 Mode B)
- **Prior Audit Decision:** `AUDIT 1`, Pass 3 (`e408585f`, handoff at `acb9e99`, `docs/audit/AUDIT_LOG.md` L2645–2740) -> **GO on unsealing `PCAWG VAL_DEV` (`split == "validation"`) + `1000G chr18` for `AUDIT 2`** with conditions **`T11-S18`–`T11-S21`**.
- **Commits (`origin/main`):**
  - Frozen `AUDIT 1` Pass-3 Candidate: `e408585f2d36b3dc6e8239f326eda21822ed98b3` (zero modifications to any Pass-3 locked script, param JSON, PREREG, verifier, or cached reference file)
  - `AUDIT 2` Outputs + `T11-S18` Oracle + Track Logs: `f1a53dd62dccbfe56e68e7accda502056c0fbb42`
- **`VAULT_FINAL` Seal Attestation (`T11-S21`):**
  - **`PCAWG VAULT_FINAL` (`nonPCAWG`): 100% SEALED** (never queried or opened; `run_val_dev_audit2.py` forbids `nonpcawg`).
  - **`1000G 30x chr20` (`VAULT_FINAL`): 100% SEALED.** Pre-run and post-run `stat /home/oliver/code/WEFT/data/germline/1000g_30x_chr20.annotated.vcf.gz` confirm identical `Access: 2026-12-04 20:02:26.429868377 +0000` (prior to Track 11 creation).
- **Single Locked `VAL_DEV` Run & Captured Output:**
  - Command executed once: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 /home/oliver/micromamba/envs/chimera/bin/python3 -u /home/oliver/code/weft-hillclimb/workspaces/tier2_lab/11_weft_polbar/scripts/run_val_dev_audit2.py --split validation --confirm-audit1-go`
  - Captured stdout: `[DONE] Runner (validation) saved -> /home/oliver/code/weft-hillclimb/workspaces/tier2_lab/11_weft_polbar/results/val_dev_audit2_results.json in 165.1s` (exit 0).
- **Post-Run Integrity Sweep & Independent Review (`da09e277`):**
  - Re-ran unmodified [`verify_polbar_integrity.py`](../../workspaces/tier2_lab/11_weft_polbar/scripts/verify_polbar_integrity.py): exited `0` (`ALL 6 INTEGRITY VERIFICATION SUITES PASSED!`).
  - Independent internal review subagent `da09e277-40f2-45ac-baa2-049112ab3997` verified byte-identity of all 8 Pass-3 files + caches, unchanged `chr20` `atime`, `0` NaN/Inf/blowups in both new JSONs, exact PREREG rule parity in `val_dev_audit2_results.json`, and nested-set `H1b` math in `v03b_h1b_nested_oracle_fail.py`: **VERDICT: CLEAN / ZERO P0–P1 BUGS FOUND**.

---

## 1. Locked SHA256 Digest Verification (`T11-S21`)

All 8 Pass-3 files and both opportunity caches remained byte-identical before and after `VAL_DEV` execution:

| Artifact (`workspaces/tier2_lab/11_weft_polbar/` or `scratch/...`) | Role | SHA256 Digest (Verified Pre- & Post-Run) |
|---|---|---|
| `results/frozen_dev_params_v03b.json` | Pass-3 locked `DEV` params (unmodified) | `bc814878b4871eda2d0547885a9ec65615405801c01be3c7b75f2767971d2a54` |
| `scripts/run_val_dev_audit2.py` | Pass-3 locked runner (unmodified) | `322139dd91a10943efd7a314ff67c092e5ad19cc24b35081d04aa53798017c47` |
| `scripts/v03b_polbar_audit1_pass3.py` | Pass-3 core suite (unmodified) | `4313a7e0a37860a232fb2cbb60160e1e1f02d86b03de4344b5497af5c5faaa0b` |
| `scripts/v02_polbar_pole_pold1_and_bilateral.py` | `v0.2b` bilateral compass (unmodified) | `5fe4bf82466413559ee9c764c8858dbb023e7932a9abb87c8a0dd5b41bd46c18` |
| `scripts/v01_polbar_gate_steps1to3.py` | Stage A loaders/dedup (unmodified) | `15dd0b5394d0632e7e44907da7d0a66f6f0c138b9cabd13908d25a3ae07b513a` |
| `scripts/weft_phys_ref.py` | Klein-4 / IPF / Schur engine (unmodified) | `1fa3e4d3fd4af1b9e6b8c8f43c272e8c00956710c09a9ef39c5ec08502cb85f1` |
| `splits/VAL_DEV_PREREG.md` | Locked `VAL_DEV` PREREG (unmodified) | `e951488ea9b21149c0a64303003d7c024662ac8ce4faf9c135dfa9206d0b6af6` |
| `scripts/verify_polbar_integrity.py` | Locked 6-suite verifier (unmodified) | `a3a88b80ff1f6879c3664eddbefc462125596a366d55dafbc497ad2b724fb256` |
| `hg19_bilateral_opp_cache.npz` / `hg38_chr22_opp_cache.npz` | Reference opportunity caches (unmodified) | `ee39a6b076446c7675436f25a9147de692e5cc33b3ccd066ddb3f645bf41a9cf` / `759af83170878cf69888df31991dd86ca66de0962af9be699ddb3d0488b3c96c` |
| **`results/val_dev_audit2_results.json`** | **New: single `VAL_DEV` output (`165.1s`)** | `9d3ad52961522adc441fa721f0bbc0dc5395d0cddc10d6a0cafd2bd4f9ef7d68` |
| **`scripts/v03b_h1b_nested_oracle_fail.py`** | **New (`T11-S18`): standalone `H1b` oracle** | `711e445ead50fa693362f8ef80f83f4eea4dbed6c969b559c63d5cf98bbe2036` |
| **`results/v03b_h1b_nested_oracle_fail.json`** | **New (`T11-S18`): `H1b` oracle output (`1411.62s`)** | `7a3d42d758ee26da53348940fcf4a6f27dd5e78eb22671c36ad56272bea17ca2` |

---

## 2. Complete Unfiltered `VAL_DEV` Replication Results ([`val_dev_audit2_results.json`](../../workspaces/tier2_lab/11_weft_polbar/results/val_dev_audit2_results.json))

- **Cohort & Nestedness Check (`split == "validation"`):** `910` active PCAWG donors; `2,545,548` SNVs at `P >= 0.70`, `610,568` at `P >= 0.95`; `nestedness_audit`: `89` train checks, `min_train_nobs = +3.089837`, `failures = 0`.
- **Headline Status vs `VAL_DEV_PREREG.md`:** **`H1a` `7/7` PASS** (`>=6/7`), **`H1b` `3/4` PASS** (`>=3/4`), **`H1c` `5/5` PASS** (`>=4/5`), **`H2` `4/4` PASS** (`4/4`, `gamma_te` ONLY), **`H3` FAIL** (`pass=False`, withdrawn per Decision Map), **`H4` (`1000G chr18`) `5/5` PASS** (`>=4/5 > +5.0`).

### A. `H1a` — Broad Signature Replication (`7/7` PASS, Frozen-`DEV` `eta_odd` Zero-Parameter Transfer)

| Arm | `N` | `K` (`K_eff`) | `M3-M2` (folds) | Frozen `tx` (folds) | `cos(VAL, DEV)` | `M3-mixG` (folds) | `pass` | `T11-S19` Caveat |
|---|---|---|---|---|---|---|---|---|
| `SBS17b T>G__p23` | `198,124` | `96` (`28.52`) | `+2594.55` (`5/5`) | `+2584.50` (`5/5`) | `1.0000` | `+477.53` (`5/5`) | **True** | Paired w/ `H1b` PASS |
| `SBS7a C>T__p23` | `722,318` | `24` (`12.95`) | `+302.33` (`5/5`) | `+229.94` (`5/5`) | `0.9912` | `+344.97` (`5/5`) | **True** | **Lost signal on purity in `DEV` (`R_proj=0.7312`)** |
| `SBS7a C>T__m32` | `722,318` | `24` (`12.95`) | `+478.59` (`5/5`) | `+395.60` (`5/5`) | `0.9771` | `+1691.95` (`5/5`) | **True** | **Failed `H1b` on `VAL_DEV` (`R_proj=0.7092`)** |
| `SBS13 C>G__p23` | `39,520` | `63` (`8.77`) | `+115.24` (`5/5`) | `+108.74` (`5/5`) | `0.9959` | `+15.68` (`4/5`) | **True** | Paired w/ `H1b` PASS |
| `SBS2 C>T__p23` | `46,620` | `66` (`7.99`) | `+62.70` (`4/5`) | `+63.62` (`4/5`) | `0.9973` | `+31.01` (`4/5`) | **True** | Paired w/ `H1b` PASS |
| `SBS40 C>A__p23` | `114,163` | `336` (`146.46`) | `+47.72` (`5/5`) | `+47.98` (`5/5`) | `0.9984` | `+39.66` (`5/5`) | **True** | No `H1b` purity arm |
| `SBS1 C>T__p23` | `169,244` | `753` (`243.75`) | `+81.66` (`5/5`) | `+83.21` (`5/5`) | `0.9924` | `+127.24` (`5/5`) | **True** | No `H1b` purity arm |

### B. `H1b` — Matched-Donor (`D_95`) Purity Retention (`3/4` PASS — Mixture-Discriminator Gate)

| Arm | `DEV` (`M`, `share95`, `R_proj` [95% CI]) | `VAL_DEV` (`M`, `n_p70`, `n_p95`, `share95`) | `VAL_DEV` `cv_p95` `M3-M2` / `tx` | `VAL_DEV` `alpha95` [95% CI] | `VAL_DEV` `R_proj` [95% CI] | `VAL_DEV` `pass` |
|---|---|---|---|---|---|---|
| **`SBS17b T>G__p23`** | `28`, `0.6302`, `1.0519 [1.0208, 1.0761]` | `27`, `138,471`, `88,674` (**`0.6404`**) | `+1347.23 (5/5)` / `+1334.80 (5/5)` | `0.6848 [0.6480, 0.7200]` | **`1.0488 [1.0218, 1.0794]`** | **True** |
| **`SBS7a C>T__m32`** | `25`, `0.3684`, `1.1675 [0.8299, 1.3684]` | `23`, `721,397`, `195,876` (**`0.2715`**) | `+58.61 (5/5)` / `+40.66 (4/5)` | `0.1148 [0.0877, 0.1442]` | **`0.7092 [0.5364, 0.8922]`** | **False (`<0.85`)** |
| **`SBS13 C>G__p23`** | `10`, `0.9292*`, `0.9835 [0.8673, 1.0122]` | `7`, `20,582`, `17,763` (**`0.8630`**) | `+71.81 (4/5)` / `+69.10 (4/5)` | `0.3809 [0.3003, 0.4597]` | **`0.9941 [0.8821, 1.0612]`** | **True** |
| **`SBS2 C>T__p23`** | `6`, `0.9377*`, `0.9729 [0.9229, 1.0330]` | `4`, `22,131`, `18,598` (**`0.8404`**) | `+22.66 (4/4)` / `+22.86 (4/4)` | `0.1923 [0.1327, 0.2884]` | **`0.9621 [0.6148, 1.0371]`** | **True** |

*\*Note (`T11-S18`): `DEV` `SBS13` (`0.9292`) and `DEV` `SBS2` (`0.9377`) had `share95 > 0.90` (lower-power nested dilution tests), whereas on `VAL_DEV` both arms sit below `0.90` (`0.8630` and `0.8404`) and still retain `R_proj = 0.9941` and `0.9621`.*

### C. `H1c` — Single-Trinucleotide Cross-Trinucleotide-Mixture-Free Replication (`5/5` PASS, Fixed Denominator `5`)

| Arm | `N` | `K` (`K_eff`) | `M3-M2` (folds) | Frozen `tx` (folds) | `M3-mixG` (folds) | `pass` | `T11-S19` Caveat |
|---|---|---|---|---|---|---|---|
| `SBS17b_CTT>G__p23__p70` | `124,674` | `96` (`30.97`) | `+1677.09` (`5/5`) | `+1668.69` (`5/5`) | `+376.56` (`5/5`) | **True** | Paired w/ `SBS17b` `H1b` PASS |
| `SBS17b_CTT>G__p23__p95` | `78,244` | `27` (`17.28`) | `+1188.44` (`5/5`) | `+1176.26` (`5/5`) | `+273.21` (`5/5`) | **True** | Paired w/ `SBS17b` `H1b` PASS |
| `SBS7a_TCC>T__p23__p70` | `360,743` | `24` (`12.33`) | `+233.21` (`5/5`) | `+76.64` (`5/5`) | `+346.00` (`5/5`) | **True** | Purity-loss caveat (`DEV p23` `0.731`) |
| `SBS7a_TCC>T__m32__p70` | `360,743` | `24` (`12.33`) | `+440.21` (`5/5`) | `+374.90` (`5/5`) | `+671.97` (`5/5`) | **True** | Failed `H1b` on `VAL_DEV` (`0.709`) |
| `SBS13_TCA>G__p23__p70` | `17,630` | `63` (`11.22`) | `+92.92` (`5/5`) | `+71.35` (`5/5`) | `+18.45` (`5/5`) | **True** | Paired w/ `SBS13` `H1b` PASS |

### D. `H2` — Unseen-Donor Frozen-`DEV` `gamma_te` AUC (`4/4` PASS, `gamma_te` ONLY)

| Pair (`>=200` SNVs/donor) | `nA, nB` | Frozen-`DEV` `gamma_te_AUC` [95% CI] | `M2`-ctrl mean AUC | `pass` | `T11-S19` Caveat |
|---|---|---|---|---|---|
| `SBS17b_vs_SBS5__T>G` | `74, 111` | **`0.9329 [0.8919, 0.9687]`** | `0.4970` | **True** | Double-validated (`H1b` PASS) |
| `SBS17b_vs_SBS40__T>G` | `74, 77` | **`0.9086 [0.8564, 0.9524]`** | `0.5272` | **True** | Double-validated (`H1b` PASS) |
| `SBS13_vs_SBS5__C>G` | `32, 124` | **`0.8357 [0.7575, 0.9032]`** | `0.4838` | **True** | Double-validated (`H1b` PASS) |
| `SBS7a_vs_SBS2__C>T` | `24, 36` | **`0.9074 [0.8148, 0.9792]`** | `0.5141` | **True** | Carries `SBS7a` purity-loss caveat (`R_proj=0.731/0.709`) |

### E. `H3` (`FAIL` — Withdrawn) & `H4` (`1000G chr18` `5/5` PASS)

- **`H3` (Exploratory Intergenic Polarity vs Intragenic TSB — FAILED & WITHDRAWN):** `15` signatures `spearman_rho = 0.3250`, `p_one_perm_5000 = 0.11338`, `p_two_perm_5000 = 0.22875`; `12` non-UV signatures `spearman_rho = 0.2727`, `p_two = 0.3911` (`pass=False`). Per `VAL_DEV_PREREG.md` Decision Map, this exploratory claim is **withdrawn cleanly** as non-replicated across tumors and will NOT be re-tested in `VAULT_FINAL`.
- **`H4` (`1000G chr18` Frozen-`chr22` Transfer — `5/5` PASS `> +5.0` nats):**

| `1000G chr18` Cell | `n_test` | Frozen `reanch_dLL_M3_vs_M2` | Descriptive `M3tx_vs_mixG` | `pass` (`> +5.0`) |
|---|---|---|---|---|
| `C>G__p23` | `116,297` | **`+38.63`** | `+62.51` | **True** |
| `C>T__p23` | `523,410` | **`+32.11`** | `+61.17` | **True** |
| `C>A__p23` | `136,686` | **`+91.67`** | `+232.73` | **True** |
| `T>A__m32` | `105,206` | **`+123.61`** | `+25.33` | **True** |
| `T>G__p23` | `114,163` | **`+94.70`** | `+2.82` | **True** |

---

## 3. Strict Confirmatory Scope Enforcement (`T11-S19`)

Under the locked `VAL_DEV_PREREG.md` Failure Decision Map and `T11-S19`, every real-data claim moving forward into `VAULT_FINAL` obeys these exact boundaries:
1. **Designated Anti-Mixture Evidence (Double-Validated on BOTH `DEV` & `VAL_DEV`):** Restricted **strictly to the 3 arms clearing `H1b` on both splits**: **`SBS17b T>G__p23`** (`1.0519` / `1.0488`), **`SBS13 C>G__p23`** (`0.9835` / `0.9941`), and **`SBS2 C>T__p23`** (`0.9729` / `0.9621`) (and single-trinuc `SBS17b CTT>G`, `SBS13 TCA>G`). Even here, `H1b` protects specifically against *labelled* `SigProfiler` contamination (subject to signature calibration; `SBS17b`'s `+2/+3` signature persists independently inside `CTT>G`).
2. **`SBS7a C>T` Anti-Mixture Claim Withdrawn:** `SBS7a C>T__m32` **failed** `H1b` on `VAL_DEV` (`R_proj = 0.7092 [0.5364, 0.8922] < 0.85`), and `SBS7a C>T__p23` lost ~27% magnitude with purity in `DEV` (`R_proj = 0.7312 [0.5762, 0.8229]`). Therefore: (i) **anti-mixture replication is NOT claimed for `SBS7a C>T__m32`**; (ii) `H1a`/`H1c`/`H2` passes involving `SBS7a` (`SBS7a p23`, `SBS7a_TCC>T`, `SBS7a_vs_SBS2`) explicitly carry the purity-loss caveat (`T11-S19`).
3. **`SBS40 C>A__p23` & `SBS1 C>T__p23`:** Both replicated cleanly in `H1a` (`+47.98` and `+83.21`), but **neither had an `H1b` purity arm** and therefore carries no purity-retention anti-mixture claim.
4. **`H3` Polarity Correlation:** **WITHDRAWN** (`VAL_DEV rho = 0.3250, p_one_perm = 0.1134`). Dropped prior to `VAULT_FINAL`.

---

## 4. `T11-S18` Standalone Synthetic `H1b` Nested-Set Oracle-Fail ([`v03b_h1b_nested_oracle_fail.py`](../../workspaces/tier2_lab/11_weft_polbar/scripts/v03b_h1b_nested_oracle_fail.py) -> [`v03b_h1b_nested_oracle_fail.json`](../../workspaces/tier2_lab/11_weft_polbar/results/v03b_h1b_nested_oracle_fail.json))

- **Why E15 (`R_proj = 0.06–0.08`) was too optimistic:** E15 simulated independent `100k`-SNV cohorts down to `0.975` purity (`0.975^2` mixture drop), whereas real `H1b` sets `c70_d = c95_d + low_d` inside matched `D_95` donors with `share95` empirically at `0.630–0.938` (`DEV`) and `0.272–0.863` (`VAL_DEV`).
- **Calibrated Nested-Set Simulation (`16` seeds × `2` mixture forms = `32` null draws/arm + `16` genuine `RC-odd` draws/arm, `hg19_bilateral_opp_cache.npz` + `v03b.paired_donor_bootstrap_purity`):**
  - `mix1_additive_plus_flat`: zero `RC-odd` additive component (`theta_u = +0.55`, `theta_v = -0.55`) mixed with flat contaminant (`low_d`) + pure `c95_d` (`p95`).
  - `mix2_add_plus_rceven`: additive + `RC-even` (`theta_even = +0.40`) mixed with flat `low_d` + `c95_d`.
  - `genuine_rcodd`: true `RC-odd` component (`theta_odd` matching `DEV` `u_ref`, scaled by `[0.55, 0.35]` to `DEV` amplitude) diluted with flat noise in `low_d`.

| Matched `D_95` Template | `DEV share95` | `VAL share95` | `mix1_add+flat` `R_proj` (`mean`, `[min, max]`, `pass/16`) | `mix2_add+RCeven` `R_proj` (`mean`, `[min, max]`, `pass/16`) | Null Total `pass/32` | `genuine_RCodd` `R_proj` (`mean`, `[min, max]`, `pass/16`) |
|---|---|---|---|---|---|---|
| `SBS17b T>G__p23` | `0.6302` | `0.6404` | `0.6816 [0.6118, 0.8127]` (`0/16`) | `0.6875 [0.6355, 0.7356]` (`0/16`) | **`0/32`** | `1.0490 [1.0266, 1.0750]` (**`16/16`**) |
| `SBS7a C>T__m32` | `0.3684` | `0.2715` | `0.3597 [0.3257, 0.3936]` (`0/16`) | `0.3538 [0.3321, 0.3724]` (`0/16`) | **`0/32`** | `1.0944 [1.0704, 1.1255]` (**`16/16`**) |
| `SBS13 C>G__p23` | `0.9292*` | `0.8630` | `0.7485 [0.4629, 0.9392]` (`4/16`) | `0.7227 [0.5961, 0.8085]` (`0/16`) | **`4/32`** | `1.0025 [0.9603, 1.0334]` (**`16/16`**) |
| `SBS2 C>T__p23` | `0.9377*` | `0.8404` | `0.6795 [-0.1080, 0.8958]` (`2/16`) | `0.7847 [0.6472, 0.8814]` (`3/16`) | **`5/32`** | `1.0014 [0.9219, 1.0466]` (**`16/16`**) |

- **Benchmark Revision (`T11-S18`):** E15's `0.06–0.08` benchmark is explicitly superseded by **`0.35–0.75`** (`0/32` on `SBS17b`/`SBS7a m32`, `4/32`–`5/32` at high `DEV` `share95 > 0.90` on `SBS13`/`SBS2`, vs **`64/64`** `1.001–1.094` for genuine `RC-odd`).

---

## 5. `T11-S20` Retroactive `DEV` Completeness Appendix (Unfiltered)

Per `T11-S20`, we report **all 27** `DEV single_trinuc_mix2_cv` rows from [`v03b_polbar_audit1_pass3.json`](../../workspaces/tier2_lab/11_weft_polbar/results/v03b_polbar_audit1_pass3.json) (`L2579–2985`) alongside both single-cohort (`v03b_polbar_audit1_pass3.json`) and 6-cohort (`v03b_e13_e14_gamma_calibration.json`) E13/E14 results:

### A. Complete `27`-Row `DEV single_trinuc_mix2_cv` Table (`v03b_polbar_audit1_pass3.json`)

| Arm | `n_mut` | `K` (`K_eff`) | `top_share` | `min_tr_nobs` | `dLL(M3-M2)` (`folds`, `req`) | `dLL(M3-mixG)` (`folds`) |
|---|---|---|---|---|---|---|
| `SBS17b_CTT>G__p23__p70` | `124,465` | `83` (`23.10`) | `0.1253` | `248.30476` | `+1764.90` (`5/5`, `4`) | `+400.88` (`5/5`) |
| `SBS17b_CTT>G__p23__p95` | `98,031` | `28` (`14.97`) | `0.1591` | `221.96530` | `+1472.00` (`5/5`, `4`) | `+320.98` (`5/5`) |
| `SBS17b_CTT>G__p23_nohd__p70` | `44,576` | `83` (`23.34`) | `0.1217` | `0.00132` | `0.00` (`3/5`, `4`) | `-0.01` (`4/5`) |
| `SBS17b_CTT>G__p23_nohd__p95` | `35,257` | `28` (`15.25`) | `0.1538` | `0.00194` | `-0.00` (`2/5`, `4`) | `-0.03` (`3/5`) |
| `SBS17b_TTT>G__p23__p70` | `29,723` | `27` (`15.85`) | `0.1310` | `15.90814` | `+278.13` (`5/5`, `4`) | `+22.57` (`4/5`) |
| `SBS7a_TCC>T__p23__p70` | `616,206` | `26` (`13.65`) | `0.1822` | `303.43094` | `+313.59` (`5/5`, `4`) | `+431.61` (`5/5`) |
| `SBS7a_TCC>T__p23__p95` | `148,924` | `2` (`1.59`) | `0.7539` | `34.95587` | `+31.70` (`2/2`, `req=999`) | `+52.44` (`2/2`) |
| `SBS7a_TCA>T__p23__p70` | `373,123` | `26` (`11.69`) | `0.2227` | `264.04447` | `+90.12` (`5/5`, `4`) | `+467.33` (`5/5`) |
| `SBS7a_TCA>T__p23__p95` | `373,063` | `25` (`11.68`) | `0.2228` | `261.49474` | `+87.22` (`4/5`, `4`) | `+444.94` (`5/5`) |
| `SBS7a_TCC>T__m32__p70` | `616,206` | `26` (`13.65`) | `0.1822` | `855.87879` | `+506.42` (`5/5`, `4`) | `+1146.51` (`5/5`) |
| `SBS7a_TCC>T__m32__p95` | `148,924` | `2` (`1.59`) | `0.7539` | `74.45683` | `+66.38` (`2/2`, `req=999`) | `+287.65` (`2/2`) |
| `SBS13_TCA>G__p23__p70` | `15,404` | `68` (`12.13`) | `0.2308` | `7.52256` | `+102.37` (`5/5`, `4`) | `+13.24` (`4/5`) |
| `SBS13_TCA>G__p23__p95` | `8,940` | `10` (`4.46`) | `0.3978` | `2.82896` | `+79.14` (`5/5`, `4`) | `+4.29` (`2/5`) |
| `SBS13_TCA>G__m32__p70` | `15,404` | `68` (`12.13`) | `0.2308` | `9.51655` | `+20.66` (`4/5`, `4`) | `+9.07` (`3/5`) |
| `SBS13_TCA>G__m32__p95` | `8,940` | `10` (`4.46`) | `0.3978` | `7.26735` | `+9.69` (`4/5`, `4`) | `+6.52` (`3/5`) |
| `SBS13_TCT>G__p23__p70` | `17,476` | `46` (`9.68`) | `0.2566` | `2.16223` | `+50.11` (`5/5`, `4`) | `+3.35` (`4/5`) |
| `SBS13_TCT>G__p23__p95` | `11,018` | `8` (`4.08`) | `0.4070` | `1.86466` | `+32.71` (`5/5`, `4`) | `+3.44` (`3/5`) |
| `SBS2_TCA>T__p23__p70` | `31,731` | `71` (`10.21`) | `0.2421` | `4.20231` | `+15.45` (`4/5`, `4`) | `+6.42` (`4/5`) |
| `SBS2_TCA>T__p23__p95` | `16,414` | `6` (`2.99`) | `0.4680` | `4.77794` | `+11.47` (`5/5`, `4`) | `+9.96` (`5/5`) |
| `SBS2_TCT>T__m32__p70` | `16,404` | `39` (`9.23`) | `0.2394` | `2.46755` | `-0.78` (`2/5`, `4`) | `-0.42` (`2/5`) |
| `SBS2_TCT>T__m32__p95` | `8,663` | `6` (`3.00`) | `0.4533` | `1.57696` | `-4.89` (`0/5`, `4`) | `+4.48` (`4/5`) |
| `SBS17a_CTT>C__p23__p70` | `46,426` | `43` (`24.85`) | `0.0900` | `11.91221` | `+365.43` (`5/5`, `4`) | `+14.79` (`5/5`) |
| `SBS1_TCG>T__p23__p70` | `12,175` | `233` (`134.73`) | `0.0177` | `1.48966` | `-1.65` (`4/5`, `4`) | `-2.66` (`2/5`) |
| `SBS1_CCG>T__p23__p70` | `28,235` | `447` (`229.90`) | `0.0152` | `4.55118` | `+7.28` (`4/5`, `4`) | `+2.92` (`3/5`) |
| `SBS40_CCA>A__p23__p70` | `8,596` | `272` (`119.43`) | `0.0427` | `0.99391` | `-3.35` (`3/5`, `4`) | `-2.10` (`1/5`) |
| `SBS40_CCA>A__p23__p95` | `1,579` | `27` (`18.69`) | `0.1001` | `1.90526` | `+1.93` (`3/5`, `4`) | `+2.20` (`4/5`) |
| `SBS18_TCT>A__p23__p70` | `8,718` | `86` (`33.66`) | `0.0742` | `0.62451` | `+9.74` (`4/5`, `4`) | `-3.08` (`3/5`) |

### B. Single-Cohort vs 6-Cohort E13 & E14 `gamma_te` Results + Direction-Dependence Note (`T11-S20`)

- **E13 zero-odd null (`gamma_te_AUC` [95% CI]):**
  - *Single-cohort (`v03b_polbar_audit1_pass3.json`, `240` donors/arm):* `N=200: 0.5209 [0.4669, 0.5729]`, `N=1,000: 0.4797 [0.4271, 0.5310]`, `N=4,800: 0.5398 [0.4895, 0.5902]`, `N=20,000: 0.5561 [0.5032, 0.6067]` *(slightly above 0.50 on single direction)*.
  - *6-cohort (`v03b_e13_e14_gamma_calibration.json`, `1,440` donors/arm):* `N=200: 0.5133 [0.4921, 0.5349]`, `N=1,000: 0.5075 [0.4871, 0.5283]`, `N=4,800: 0.4964 [0.4745, 0.5186]`, `N=20,000: 0.4855 [0.4654, 0.5067]`.
- **E14 equal-nonzero-odd burden-contrast (`240` donors/arm):**
  - *Single-cohort (`v03b`, `20k vs 300`):* `gamma_te_AUC = 0.3710 [0.3107, 0.4331]` (`Z_te_oracle_fail = 1.0000`).
  - *6-cohort / multi-regime (`v03b_e13_e14`):* `strong_norm044 20k vs 300: 0.4317 [0.3756, 0.4877]` (`gamma_hi mean/med = 0.9987/0.9946`, `gamma_lo = 1.0678/1.0619`, `Z_te = 1.0000`), `5k vs 1k: 0.4596 [0.4096, 0.5123]` (`Z_te = 0.9985`); `bio_norm015 20k vs 300: 0.4774 [0.4192, 0.5366]` (`gamma_hi 0.9938/0.9926`, `gamma_lo 1.1215/1.0864`, `Z_te = 0.9996`), `5k vs 1k: 0.5180 [0.4652, 0.5674]` (`Z_te = 0.8581`).
  - **Explicit direction-dependence disclosure (`T11-S20`):** Because finite-sample estimation of unsmoothed `1/(delta' I_cond delta)` inflates `gamma_lo` upward (~`6–12%` in mean/median) at very low donor burden (`N=300`) when nonzero `RC-odd` signal exists, comparing a `20k`-burden class A against a `300`-burden class B pushes `AUC(A > B)` **below 0.50** (`0.371–0.432`), and **by symmetry reversing the burdens (class A=`300` vs class B=`20k`) pushes `AUC(A > B)` upward to `1 - AUC ~= 0.57–0.63` at strong `||theta||=0.44`**. Above `N >= 1,000` at biological amplitude (`bio_norm015 5k vs 1k`), `gamma_te_AUC = 0.5180 [0.4652, 0.5674]`.

---

## 6. Copy-Paste Audit Prompt for Claude Fable (`AUDIT 2`)

```text
Audit Track 11 (`11_weft_polbar`, `WEFT-PolBar`, `v0.3b`) `AUDIT 2` (`PCAWG VAL_DEV` + `1000G chr18`) at commit `f1a53dd6` + handoff `docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_2.md`.
Read-only audit ONLY on `DEV` + `VAL_DEV` (`val_dev_audit2_results.json`) + `v03b_h1b_nested_oracle_fail.json`; DO NOT open `nonPCAWG` or `1000G chr20` (`VAULT_FINAL` must stay 100% sealed).
Verify `T11-S18`–`T11-S21`: Pass-3 files unmodified, single locked `VAL_DEV` run (`H1a 7/7`, `H1b 3/4`, `H1c 5/5`, `H2 4/4`, `H3 FAIL -> WITHDRAWN`, `H4 chr18 5/5`), nested-set `H1b` oracle (`0.35–0.75` vs `1.01–1.11`), restricted `T11-S19` anti-mixture scope (`SBS17b T>G p23`, `SBS13 C>G p23`, `SBS2 C>T p23`; `SBS7a m32` withdrawn), and `T11-S20` complete tables.
Issue `AUDIT 2` verdict + GO / NO-GO in `docs/audit/AUDIT_LOG.md` on unsealing `VAULT_FINAL` (`nonPCAWG` + `1000G chr20`, keeping `H3` withdrawn and restricting anti-mixture confirmatory scope to `SBS17b T>G__p23`, `SBS13 C>G__p23`, `SBS2 C>T__p23`) using frozen `run_val_dev_audit2.py` or a minimal scoped `VAULT_FINAL` runner.
```

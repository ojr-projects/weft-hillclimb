# `VAULT_FINAL` Pre-Registration Protocol — Track `16_weft_pepbind` (`WEFT-PepBind` v0.6.3)

**Status:** **PRE-UNSEAL LOCKED (`AUDIT 3` Re-Check Submission Package)**  
**Locked Runtime Scripts Commit:** `38f5538bde43ff1b52110694eb88cba090f2fc7d` (`c2b0dfc` preserves identical locked code/manifest digests)  
**Scope Governance:** `T16-S14` (#1–#7), `T16-S15`, `T16-S16`, & `T16-S17` (`docs/audit/AUDIT_LOG.md`)

> **Strict Vault Invariant:** `VAULT_FINAL` rows across all cohorts remain 100% sealed, unopened, and excluded from every script run prior to Claude Fable's `AUDIT 3` Pre-Unseal `GO`.

---

## 1. Carried-Forward Hypotheses & Unified Pooled-OOS Architecture (`T16-S14` #1, #6)

Only three pre-registered confirmatory hypotheses are carried forward into `VAULT_FINAL`:
1. **`H1` — `qPISA` Monotone-Floor Artifact Quantification & Pairwise Dissipation**
2. **`H2_Primary` — Differential Pairwise Structure in the `Hs_DPP4 vs. Ce_DPF3` Paired Contrast (`>= 10`-residue peptides, `8mer_ge10`, `sym_qmap`, Block-Separated Additive-Residualized OOS)**
3. **`H3` — `pTyr-Var` Monotone-Link 1D Predictive Gain Over Linear Additive Models**

*(Pair-level and driver-cell localization tests retired at `AUDIT 2` are permanently omitted from confirmatory hypotheses and excluded from gating; standalone evaluation-split pair scans in `run_v06_vault_final.py` are strictly non-gating exploratory diagnostics. "Differential pairwise structure in the paired contrast" replaces any "rewiring" terminology. `H2_Primary` is explicitly scoped to peptides of 10 or more residues (`8mer_ge10`); shorter peptides (7–9 aa) carry less flanking sequence context and are evaluated only as non-gating 6-mer sensitivity.)*

### Methods Upgrades Disclosed Between `VAL_DEV` (`v0.5`) and `VAULT_FINAL` (`v0.6` -> `v0.6.3`)
1. **`fit_monotone_sim` Tail-Jacobian Regularization + `iso2` Fallback (`v0.6`, `pepbind_core.py`, locked `SHA256 = 2536e793...`, motivated by `VAL_DEV` small-`$N$`/high-kurtosis kinase behavior):**
   - Replaces raw `$N$` with cluster-effective `$n_{\text{eff,cl}} = \min(N, 2.5 \cdot C)$` inside `$n_{\text{act}}$`, gates unpenalized `(0.0, 0.0)` I-spline fits on `$C_{\text{loc}} \ge 3P$`, aligns 3-fold inner CV along fixed-length curves, and adds a monotone 2-stage out-of-fold PAVA isotonic candidate (`iso2`).
   - Re-verified on the 12-panel `pepbind_v01_gate.py` (`ALL_GATES_PASSED=True`, `14/14` checks; invariant `gain_1_2x = 2.22e-16`, `T_g15_c010 = 2.13e-05`; `P3=0.010`, `P5=0.060`, `P8=0.010`, `P9=0.040`, `P10=0.010`, `P11=0.010`, `P12=1.00`).
   - *(Note: Because `v0.6` SIM changes were motivated by `VAL_DEV` diagnostics, `DEV -> VAL_DEV` parity is a sanity/parity check rather than an independent replication of `v0.6`; `AUDIT 2` (`v0.5`) remains the `VAL_DEV` record, and `VAULT_FINAL` is the only independent confirmation of `v0.6`/`v0.6.3`.)*
2. **Pooled Out-of-Split (`DEV + VAL_DEV -> VAULT_FINAL`) Evaluation & Replication Scope:**
   - All three hypotheses are fit strictly on pooled `DEV + VAL_DEV` (`4,369` qPISA clusters, `3,948` `>=10`-aa clusters; `1,381` pTyr-Var clusters) using train-only additive encoding, train-only covariate scaling, train-only `sym_qmap` / monotone-SIM parameters, and train-only ridge penalties, and evaluated ONCE out-of-split on `VAULT_FINAL` with cluster-paired bootstrap CIs (`n_boot = 500`).
   - **Experimental Replication Scope (`T16-S17`):** `DEV`, `VAL_DEV`, and `VAULT_FINAL` partition disjoint peptide sequence clusters from one shared qPISA experiment with three technical/assay tubes per enzyme (`dpp4_1..3`, `dpf3_1..3`). `VAULT_FINAL` therefore tests generalization to unseen peptide clusters, not to newly prepared enzyme tubes.
3. **Block-Separated Mandatory Additive Nuisance Removal in `eval_out_of_split_paired_dd` (`v0.6.3`, `T16-S16`, `run_v06_vault_final.py`):**
   - In `v0.6.2`, a single joint ridge penalty over 565 columns (`[Z, da*Z, db*Z, hinges]`) was rejected (`l2_u = 1e9`) because the 354 slope-interaction columns inflated inner-CV error, leaving residual 1D additive differences between arms to leak into sparse pairwise cells (`DPF3_r1_vs_r3` `dR2_unif = +0.0073` where `add_only = +0.0254`).
   - `v0.6.3` omits the slope-interaction block and separates nuisance removal into two strictly train-only inner-CV steps before evaluating any 2D pairwise model:
     - **Block 1 (`Z1_c`, bounded `0/1` centered 1D sequence additive indicators):** mandatory finite ridge penalty grid `(1.0, 5.0, 20.0, 80.0)` — `1e9` is excluded so additive sequence shifts between arms are always projected out (`r_tr_z1` computed strictly inner-OOF per fold; `d_te_z1` projected once).
     - **Block 2 (`Ze`, standardized peptide/no-enzyme covariates):** separate optional ridge grid `(50.0, 250.0, 1000.0, 5000.0, 25000.0, 1e9)` preventing rare-peptide covariate outliers (`max |Z8| ≈ 65.9`) from forcing heavy shrinkage onto `Z1_c`. When `best_l2_ext >= 1e8`, fold means are removed cleanly without injecting covariate noise.
   - Only after subtracting `p_z1 + p_ext` does Stage 4 evaluate whether 2D pairwise features (`Fv` + sparse cell `S`, with `< 1e-5 * sqrt(var_d)` exact-null clamp) predict remaining variance `d_te_orth`. The runner records `best_l2_z1`, `best_l2_ext`, `dR2_add_only_vs_null`, `dR2_unif_vs_null`, `dR2_unif_minus_add_only` (each with 95% cluster CI), plus `var_d_raw`, `var_d_orth`, `explained_var_add_only`, `explained_var_unif`, and `explained_var_unif_above_add`.

---

## 2. Exact `VAULT_FINAL` Evaluation Cohort Sizes (`T16-S14` #3)

Derived strictly by subtracting known `DEV` + `VAL_DEV` sizes from whole-cohort counts in `splits/split_hashes.json` (zero `VAULT_FINAL` rows inspected; asserted by `score_v06_audit3_vault_final.py`):

| Cohort | Train (`DEV + VAL_DEV`) `$N_{\text{tr}}$` | Train Clusters `$C_{\text{tr}}$` | Eval (`VAULT_FINAL`) `$N_{\text{ev}}$` | Eval Clusters `$C_{\text{ev}}$` |
|---|---|---|---|---|
| **`qPISA` (`6mer`, H1 & H2 sensitivity)** | `30,166` (`18,709 + 11,457`) | `4,369` (`2,773 + 1,596`) | **`11,384`** | **`1,564`** |
| **`qPISA` (`8mer_ge10`, `>=10` aa, H2-Primary)** | `21,136` (`13,085 + 8,051`) | `3,948` (`2,515 + 1,433`) | `~8,000` *(printed at unseal)* | `~1,400` *(printed at unseal)* |
| **`pTyr-Var` Single-Y Kinases & SH2 (H3)** | `5,367` (`3,331 + 2,036`) | `1,381` (`883 + 498`) | **`2,015`** | **`537`** |
| **`pTyr-Var` `0Y` Tyr-Free Data Check** | `277` (`157 + 120`) | `192` (`119 + 73`) | **`93`** | **`72`** |

---

## 3. Pre-Registered Gating Criteria, Non-Gating Outputs & Overall Verdict Rule (`T16-S14` #1–#3, `T16-S15`, `T16-S17`)

**Overall `AUDIT 3` Verdict Rule (Binary, Enforced Deterministically by `score_v06_audit3_vault_final.py`):**
> **`PASS` iff `provenance == PASS` AND `H1 == PASS` AND `H2_Primary == PASS` AND `H3 == PASS`.**

| Hypothesis | Sub-Criterion | Exact Mathematical Definition (Evaluated Once on `VAULT_FINAL`) | Gating? | Empirical Power Upper Bound (`v06_vault_power.json`, 20 draws)* |
|---|---|---|---|---|
| **Provenance** | Code, Hash, Sizes & Split Integrity | Disk SHA256s match `LOCK`, git descends from `38f5538` with zero diff on locked paths, `scripts_dirty == False`, `h2_design == "pooled_oos"`, `len(controls) == 11`, exact §2 eval sizes (`11384/1564`, `2015/537`, `93/72`), `hypotheses == ["H1", "H2_Primary", "H3"]`, all 5 input SHA256s match `split_hashes.json`. | **YES** | Deterministic (`1.00`) |
| **`H1`** | **Item 1 (Monotone-Floor Gap)** | `Ce_DPF3_3site_clamped_cov` `boot_diff_sim_vs_olspair.ci95[0] > 0` **AND** `Ce_DPF3_6site_clamped_cov` `boot_diff_sim_vs_olspair.ci95[0] > 0` **AND** `Hs_DPP4_6site_clamped_cov` `boot_diff_sim_vs_olspair.est > 0` **AND** `Hs_DPP4_6site_clamped_cov` `boot_diff_sim_vs_ols1d.ci95[0] > 0`. | **YES** | `0.95` *(components: `0.95, 1.00, 1.00, 1.00`)* |
| **`H1`** | Item 1 Secondary (`Hs_DPP4` CI) | `Hs_DPP4_6site_clamped_cov` `boot_diff_sim_vs_olspair.ci95[0] > 0` (also all 8 `_nocov`/`_cov`/`3site`/`6site` fits reported). State explicitly whether ungated CI clears zero. | **NO** | `0.65` |
| **`H1`** | **Item 2 (Pairwise Dissipation)** | `Ce_DPF3_3site_clamped_cov` `eval_standalone_cv.dR2_unif_vs_sim1d.est < 0.015` **AND** `Ce_DPF3_6site_clamped_cov` `eval_standalone_cv.dR2_unif_vs_sim1d.est < 0.015`. (`_nocov` sensitivity reported non-gating.) | **YES** | `0.80` *(fails 4/20 draws; `3site=0.80, 6site=0.90`; joint `H1`: `0.80`)* |
| **`H2_Primary`** | **Item 1 (Primary Positive CI)** | `primary_8mer_ge10.oos_dd_r2.dR2_unif_vs_null.ci95[0] > 0.0`. | **YES** | `1.00` |
| **`H2_Primary`** | **Item 2 (Beats All 11 Controls)** | `primary_est > max(control_est for all 11 OOS controls)`. | **YES** | `1.00` *(vs 3 proxy ctrls; joint I1&I2: `1.00`)* |
| **`H2_Primary`** | **Item 3 (Control Calibration Guard)** | `NOT ((n_ctrl_ci_gt0 > 2) AND (max_ctrl_est >= 0.25 * primary_est))`. | **YES** | *(not simulated in 20-draw power; `0/11` `CI>0` on `DEV->VAL_DEV`)* |
| **`H2_Primary`** | Margin vs Max Control UB (`T16-S15`) | Report `primary_lb > max_ctrl_ub` and absolute explained variance beside `dR2`; never divide by zero controls. | **NO** | `1.00` |
| **`H2_Primary`** | Exploratory Diagnostics | `sensitivity_6mer` (all peptide lengths), `exploratory_eval_cv_dR2_unif`, and `exploratory_sig_pair_labels` (`VAL_DEV`: `P2:P1`). | **NO** | — |
| **`H3`** | **Item 1 (Active-4 1D SIM Gain)** | Across `H3_ACTIVE_KINASES = ("c-Src", "Fyn", "Hck", "FGFR1")`: `mean(SIM_1D - OLS_1D) > 0.02` **AND** `>= 3/4` positive **AND** `>= 2/4` with `CI95_low > 0`. | **YES** | `0.95` *(median mean-gain `+0.10922`)* |
| **`H3`** | **Item 2 (`0Y` Data-Integrity Check)** | For all 4 active kinases (`mean_0Y < mean_1Y` AND `sd_0Y < sd_1Y`). Labelled strictly as data-integrity sanity check (`T16-S15`). All 7 kinases reported. | **YES** | `1.00` *(joint `H3`: `0.95`)* |
| **`H3`** | Secondary Kinases & SH2/4G10 | `c-Abl`, `AncSZ`, `EPHB1`, 3 SH2 domains (`c-Src`, `SHP2-C`, `Grb2`), and `4G10` (`CI95_low <= 0` null antibody expectation). | **NO** | `per-kinase >0`: `0.85–1.00` |
| **Joint** | All 3 Hypotheses Jointly | Provenance AND H1 AND H2_Primary AND H3 simultaneously pass on 20-draw `DEV+VAL_DEV` subsampling. | — | **`0.80` (upper bound\*)** |

*\*Power Upper-Bound Caveat (`T16-S17`): The 20-draw figures (including `0.80` joint power) are **upper bounds** because (i) power draws come from the `DEV+VAL_DEV` data where `v0.6` upgrades were designed, (ii) `H2` Item 2 uses 3 representative controls rather than all 11, and (iii) `H2` Item 3 is omitted from the power loop (`H1` Item 2 fails in `4/20` draws). Note on `H1`: On `Hs_DPP4`, residual pairwise epistasis (standalone `VAL_DEV` residual `dR2_unif = +0.00819 [+0.00461, +0.01228]`) boosts `OLS+Pair` (`0.6132 -> 0.6801`), explaining why its gating threshold uses `vs_olspair.est > 0` + `vs_ols1d.ci95[0] > 0` while keeping `vs_olspair CI95` reported honestly.*

---

## 4. Pre-Unseal Parity, Synthetic OOS Gate & Pre-Noise Calibration (`DEV` & `VAL_DEV` Only)

1. **12-Panel Adversarial Gate (`results/v01_pepbind_gate.json`, `scripts_dirty=False`):** `ALL_GATES_PASSED=True` (`14/14` checks). `P1=0.000`, `P2=0.080`, `P3(100)=0.010`, `P4=0.000`, `P5(100)=0.060`, `P6a/b=1.00`, `P7=0.84`, `P8(100)=0.010`, `P9(100)=0.040`, `P10(100)=0.010`, `P11(100)=0.010`, `P12(50)=1.00`.
2. **`v0.6.3` Synthetic & `DEV`-Internal OOS `dd` Gate (`results/v06_oos_dd_gate.json`, `scripts_dirty=False`):** `ALL_OOS_DD_GATES_PASSED=True`:
   - `Panel 8 OOS (50)`: `0.020 [0.0005, 0.1065]`; `Panel 9 OOS (50)`: `0.000 [0.0, 0.0711]`; `Panel 10 OOS (50)`: `0.000 [0.0, 0.0711]`; `Panel 11 OOS (50)`: `0.040 [0.0049, 0.1371]`; `Panel 12 OOS (30)`: **`0.967 [0.8278, 0.9992]`** (`med dR2 = +0.14179`); **`Panel 13 OOS (50, Diff Additive Profiles + Offset, Zero Pairwise)`**: **`0.040 [0.0049, 0.1371]`** (`<= 0.05`).
   - `DEV`-Internal `60/40` OOS (`C_tr=1,509 -> C_ev=1,006`): **`0/8` pre-noise nulls with `CI95_low > 0`** (`7/8` exact `+0.00000 [0.0, 0.0]`, 8th `-0.00001 [-0.00062, +0.00061]`, `max null est = 0.00000`, `max null UB = +0.000615`), vs. `REAL DPP4_r1_vs_DPF3_r1 = +0.00312 [-0.00069, +0.00692]` (`est > max_null_ub`, noisier single-rep at `C_tr=1,509`) and `REAL common DPP4_vs_DPF3 = +0.00169 [+0.00052, +0.00274]` (`p = 0.0060`, `CI95_low > 0`).
3. **`DEV` Standalone Pre-Noise Nulls (`results/v06_dev_pre_noise_nulls.json`, `30/20/500`, `scripts_dirty=False`):** `2/8` nulls had `CI95_low > 0` (`DPF3_r3_vs_s12_to_DPP4_plus_noise +0.00090 [+0.00016, +0.00175]`, `DPP4_r1_vs_s23_to_DPF3_plus_noise +0.00000 [+3e-8, +2.5e-7]`) and `1/8` (`DPP4_r3_vs_s12_to_DPF3_plus_noise`) had `n_sig_unif = 1` (`dR2 = -0.00042`), with `max null est = +0.00090`, `max null UB = +0.00175` vs. real single-rep `DPP4_r1_vs_DPF3_r1 = +0.02107 [+0.01440, +0.02903]`.
4. **`v0.6.3` `DEV -> VAL_DEV` Parity (`results/v06_dev_to_valdev_parity.json`, `scripts_dirty=False`):**
   - `H2_Primary` (`>= 10` aa, `8mer_ge10`, `l2=(80, 1e9)`): **`dR2_unif = +0.02212 [+0.01543, +0.02958]`** (`add_only = +0.02427 [+0.01333, +0.03609]`, `unif_over_add = +0.02155 [+0.01544, +0.02922]`, `var_d_raw = 0.28904`, `var_d_orth = 0.28202`, **`explained_var_unif = +0.006240`**).
   - **All 11/11 OOS Controls (`0/11` `CI95_low > 0`):** `7/11` snapped identically to **`+0.00000 [0.0, 0.0]` (`expvar = 0.000000`)**, including **`DPF3_r1_vs_r3`** (`add_only = +0.02531 [+0.01258, +0.03932]` -> **`dR2_unif = +0.00000 [0.0, 0.0]`**, `expvar = 0.000000`, proving the prior tube-3 control hit was purely an additive sequence shift rather than dispersion). The highest control interval across all 11 is `DPF3_r1_vs_r2_to_DPP4_marg = +0.00069 [-0.00003, +0.00144]` (`expvar = +0.000055`), well below **`primary_lb = +0.01543`** (`expvar = +0.006240`).
   - Non-gating 6-mer sensitivity (including shorter `< 10`-aa peptides): Under `v0.6.3`, `dR2_unif = +0.02236 [+0.01721, +0.02735]` (`expvar = +0.006343`; prior `v0.6.2` un-separated nuisance fit gave `+0.0020 [+0.0013, +0.0025]` when all peptide lengths were included).
   - `H1`: `Ce_DPF3_3site_cov +0.0580 [+0.0395, +0.0736]`, `Ce_DPF3_6site_cov +0.1194 [+0.1025, +0.1389]`, `Hs_DPP4_6site_cov +0.0306 [+0.0217, +0.0410]` (`vs_ols1d +0.0975 [+0.0847, +0.1112]`, standalone `VAL_DEV` residual `dR2_unif = +0.00819 [+0.00461, +0.01228]`); `Ce_DPF3` residual `-0.00304` and `+0.00350 < 0.015`.
   - `H3`: All `7/7` kinases `CI95_low > 0` (`c-Src +0.1210`, `Fyn +0.0960`, `Hck +0.1502`, `c-Abl +0.0566`, `AncSZ +0.0163`, `FGFR1 +0.1245`, `EPHB1 +0.0838`), `4G10 -0.0204 [-0.0610, +0.0109]`, and all Tyr-free `0Y` data-integrity checks pass. *(Parity check only; see §1.1.)*

---

## 5. Exact One-Shot Post-`GO` Unseal Execution & `T16-S10` Protocol (`T16-S14` #7)

Only after Claude Fable issues an explicit **`AUDIT 3` Pre-Unseal `GO`** and `score_v06_audit3_vault_final.py --check-lock-only` exits `0`:

1. Verify `git status` clean and lock check passes:
   ```bash
   /opt/anaconda3/bin/python workspaces/tier2_lab/16_weft_pepbind/scripts/score_v06_audit3_vault_final.py --check-lock-only
   ```
2. Run **exactly once** (writing raw stdout log via `tee`, never `--force`):
   ```bash
   OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 \
     /opt/anaconda3/bin/python workspaces/tier2_lab/16_weft_pepbind/scripts/run_v06_vault_final.py \
     --mode unseal_vault_final --confirm-audit3-preunseal-go \
     2>&1 | tee workspaces/tier2_lab/16_weft_pepbind/results/v06_vault_final_confirmatory_stdout.log
   ```
3. Immediately commit & push raw `v06_vault_final_confirmatory.json` and `v06_vault_final_confirmatory_stdout.log` to `origin/main` **before running any analysis or interpretation** (`T16-S10` rule).
4. Score deterministically via:
   ```bash
   /opt/anaconda3/bin/python workspaces/tier2_lab/16_weft_pepbind/scripts/score_v06_audit3_vault_final.py
   ```
   No post-hoc threshold edits, subgroup rescues, or second unseal shots are permitted regardless of outcome.

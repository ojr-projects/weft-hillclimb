# `VAULT_FINAL` Pre-Registration Protocol — Track `16_weft_pepbind` (`WEFT-PepBind` v0.6.2)

**Status:** **PRE-UNSEAL LOCKED (`AUDIT 3` Submission Package)**  
**Locked Scripts Git Commit:** `bb03991c348253994d85c622d3e164c654eb0757` (`origin/main`)  
**Scope Governance:** `T16-S14` (#1–#7) & `T16-S15` (`docs/audit/AUDIT_LOG.md`)

> **Strict Vault Invariant:** `VAULT_FINAL` rows across all cohorts remain 100% sealed, unopened, and excluded from every script run prior to Claude Fable's `AUDIT 3` Pre-Unseal `GO`.

---

## 1. Carried-Forward Hypotheses & Unified Pooled-OOS Architecture (`T16-S14` #1, #6, #7)

Only three pre-registered confirmatory hypotheses are carried forward into `VAULT_FINAL`:
1. **`H1` — `qPISA` Monotone-Floor Artifact Quantification & Pairwise Dissipation**
2. **`H2_Primary` — Differential Pairwise Structure in the `Hs_DPP4 vs. Ce_DPF3` Paired Contrast (`8mer_ge10`, `sym_qmap`, Neyman-Residualized OOS)**
3. **`H3` — `pTyr-Var` Monotone-Link 1D Predictive Gain Over Linear Additive Models**

*(Pair-level and driver-cell localization tests retired at `AUDIT 2` are permanently omitted from confirmatory hypotheses and excluded from gating; standalone evaluation-split pair scans in `run_v06_vault_final.py` are strictly non-gating exploratory diagnostics. The term "differential pairwise structure in the paired contrast" is used throughout rather than "rewiring".)*

### Methods Upgrades Disclosed Between `VAL_DEV` (`v0.5`) and `VAULT_FINAL` (`v0.6` -> `v0.6.2`)
1. **`fit_monotone_sim` Tail-Jacobian Regularization + `iso2` Fallback (`v0.6`, `pepbind_core.py`, motivated by `VAL_DEV` small-$N$/high-kurtosis kinase failures):**
   - Replaces raw `$N$` with cluster-effective `$n_{\text{eff,cl}} = \min(N, 2.5 \cdot C)$` inside `$n_{\text{act}}$`, gates unpenalized `(0.0, 0.0)` I-spline fits on `$C_{\text{loc}} \ge 3P$`, aligns 3-fold inner CV along fixed-length curves, and adds a monotone 2-stage out-of-fold PAVA isotonic candidate (`iso2`) alongside linear ridge and Gauss-Newton spline candidates.
   - Re-verified across the full 12-panel `pepbind_v01_gate.py` (`ALL_GATES_PASSED=True`, `14/14` checks; invariant `gain_1_2x = 2.22e-16`, `T_g15_c010 = 2.13e-05`; `P3=0.010`, `P5=0.060`, `P8=0.010`, `P9=0.040`, `P10=0.010`, `P11=0.010`, `P12=1.00`).
2. **Pooled Out-of-Split (`DEV + VAL_DEV -> VAULT_FINAL`) Architecture (`v0.6` for H1/H3; `v0.6.2` for H2-Primary):**
   - Rather than discarding `DEV` (`2,773` qPISA clusters, `883` pTyr-Var clusters) and `VAL_DEV` (`1,596` qPISA, `498` pTyr-Var) and fitting standalone CV models inside the smaller `VAULT_FINAL` evaluation cohort alone (which yielded only `0.55` empirical power for standalone 5-fold CV `H2_Primary` at `VAULT_FINAL` size), all three confirmatory hypotheses are fit strictly on pooled `DEV + VAL_DEV` (`4,369` qPISA clusters; `1,381` pTyr-Var clusters) with train-only additive encoding, train-only covariate standardization, train-only `sym_qmap` / monotone-SIM parameters, and train-only ridge regularization, and evaluated ONCE out-of-split on `VAULT_FINAL` with cluster-paired bootstrap confidence intervals (`n_boot = 500`, quantile 95% CIs) across `VAULT_FINAL` evaluation clusters.
3. **Train-Only Neyman-Orthogonal Nuisance Baseline `U` + Exact-Null Numerical Clamp (`v0.6.2`, `eval_out_of_split_paired_dd` in `run_v06_vault_final.py`):**
   - Inside `eval_out_of_split_paired_dd`, `_fit_shared_pair_sim` alone can leave `1.4%–6.0%` residual 1D/marginal curvature on high-$N$ OOS replicate/monotone controls. Fitting a train-only inner-CV ridge nuisance baseline on `U = [Z, cap(da)*Z, cap(db)*Z, hinge(phi_a), hinge(phi_b)]` (with inner-OOF orthogonalization of `r_tr_orth` and single-shot projection of `d_te_orth`), paired with snapping numerical-zero predictions (`std(p - p0_orth) < 1e-5 * sqrt(var_d)`) cleanly to `p0_orth`, eliminates `T_g15_c010` `DPP4` inflation (`+0.00231 -> 0.00000`) and passes both the 5-panel synthetic OOS gate (`P8=0.020`, `P9=P10=P11=0.000`, `P12=1.000`) and all 8 `DEV`-internal OOS pre-noise nulls (`0/8` false hits).

---

## 2. Exact `VAULT_FINAL` Evaluation Cohort Sizes (`T16-S14` #2)

Derived strictly by subtracting known `DEV` + `VAL_DEV` sizes from whole-cohort counts in `splits/split_hashes.json` (zero `VAULT_FINAL` rows inspected):

| Cohort | Train (`DEV + VAL_DEV`) `$N_{\text{tr}}$` | Train Clusters `$C_{\text{tr}}$` | Eval (`VAULT_FINAL`) `$N_{\text{ev}}$` | Eval Clusters `$C_{\text{ev}}$` |
|---|---|---|---|---|
| **`qPISA` (`6mer`, H1 & H2 sensitivity)** | `30,166` (`18,709 + 11,457`) | `4,369` (`2,773 + 1,596`) | **`11,384`** | **`1,564`** |
| **`qPISA` (`8mer_ge10`, H2-Primary)** | `21,136` (`13,085 + 8,051`) | `3,948` (`2,515 + 1,433`) | `~8,000` *(printed at unseal)* | `~1,400` *(printed at unseal)* |
| **`pTyr-Var` Single-Y Kinases & SH2 (H3)** | `5,367` (`3,331 + 2,036`) | `1,381` (`883 + 498`) | **`2,015`** | **`537`** |
| **`pTyr-Var` `0Y` Tyr-Free Data Check** | `277` (`157 + 120`) | `192` (`119 + 73`) | **`93`** | **`72`** |

---

## 3. Pre-Registered Gating Criteria, Non-Gating Outputs & Overall Verdict Rule (`T16-S14` #1, #2, #3)

**Overall `AUDIT 3` Verdict Rule (Binary, Enforced Deterministically by `score_v06_audit3_vault_final.py`):**
> **`PASS` iff `provenance == PASS` AND `H1 == PASS` AND `H2_Primary == PASS` AND `H3 == PASS`.**

| Hypothesis | Sub-Criterion | Exact Mathematical Definition (Evaluated Once on `VAULT_FINAL`) | Gating? | Empirical Power (`v06_vault_power.json`, 20 draws at `$C_{\text{ev}}$`) |
|---|---|---|---|---|
| **Provenance** | Code, Hash, Split Integrity | Disk SHA256s match `LOCK`, `git` descends from `bb03991` with zero diff on locked paths, `scripts_dirty == False`, `h2_design == "pooled_oos"`, `len(controls) == 11`, `hypotheses == ["H1", "H2_Primary", "H3"]`, all 5 input SHA256s match `split_hashes.json`. | **YES** | Deterministic (`1.00`) |
| **`H1`** | **Item 1 (Monotone-Floor Gap)** | `Ce_DPF3_3site_clamped_cov` `boot_diff_sim_vs_olspair.ci95[0] > 0` **AND** `Ce_DPF3_6site_clamped_cov` `boot_diff_sim_vs_olspair.ci95[0] > 0` **AND** `Hs_DPP4_6site_clamped_cov` `boot_diff_sim_vs_olspair.est > 0` **AND** `Hs_DPP4_6site_clamped_cov` `boot_diff_sim_vs_ols1d.ci95[0] > 0`. | **YES** | **`0.95`** *(components: `0.95, 1.00, 1.00, 1.00`)* |
| **`H1`** | Item 1 Secondary Check | `Hs_DPP4_6site_clamped_cov` `boot_diff_sim_vs_olspair.ci95[0] > 0` (also all 8 `_nocov`/`_cov`/`3site`/`6site` fits reported). | **NO** | `0.65` *(note below)* |
| **`H1`** | **Item 2 (Pairwise Dissipation)** | `Ce_DPF3_3site_clamped_cov` `eval_standalone_cv.dR2_unif_vs_sim1d.est < 0.015` **AND** `Ce_DPF3_6site_clamped_cov` `eval_standalone_cv.dR2_unif_vs_sim1d.est < 0.015`. (`_nocov` sensitivity reported non-gating.) | **YES** | **`0.80`** *(components: `0.80, 0.90`; joint `H1`: **`0.80`**)* |
| **`H2_Primary`** | **Item 1 (Primary Positive CI)** | `primary_8mer_ge10.oos_dd_r2.dR2_unif_vs_null.ci95[0] > 0.0`. | **YES** | **`0.95`** |
| **`H2_Primary`** | **Item 2 (Beats All 11 Controls)** | `primary_est > max(control_est for all 11 OOS controls)`. | **YES** | **`0.95`** *(joint Items 1&2: **`0.95`**)* |
| **`H2_Primary`** | **Item 3 (Control Calibration Guard)** | `NOT ((n_ctrl_ci_gt0 > 2) AND (max_ctrl_est >= 0.25 * primary_est))`. | **YES** | Verified on `DEV->VAL_DEV` (`2 <= 2`, `0.00731 < 0.00778`) & `45%` zero/single-ctrl rate across 3 controls |
| **`H2_Primary`** | Margin vs Max Control UB (`T16-S15`) | Report `primary_lb > max_ctrl_ub` directly (`DEV -> VAL_DEV`: `+0.01926 > +0.01397`); never report ratios against zero controls. | **NO** | **`0.90`** |
| **`H2_Primary`** | Exploratory Diagnostics | `sensitivity_6mer`, `exploratory_eval_cv_dR2_unif`, and `exploratory_sig_pair_labels` (`VAL_DEV`: `P2:P1`). | **NO** | — |
| **`H3`** | **Item 1 (Active-4 1D SIM Gain)** | Across `H3_ACTIVE_KINASES = ("c-Src", "Fyn", "Hck", "FGFR1")`: `mean(SIM_1D - OLS_1D) > 0.02` **AND** `>= 3/4` positive **AND** `>= 2/4` with `CI95_low > 0`. | **YES** | **`0.95`** *(median mean-gain `+0.10922`)* |
| **`H3`** | **Item 2 (`0Y` Data-Integrity Check)** | For all 4 active kinases (`mean_0Y < mean_1Y` AND `sd_0Y < sd_1Y`). Labelled strictly as data-integrity sanity check (`T16-S15`). All 7 kinases reported. | **YES** | **`1.00`** *(joint `H3`: **`0.95`**)* |
| **`H3`** | Secondary Kinases & SH2/4G10 | All 7 kinases (`c-Abl`, `AncSZ`, `EPHB1`), 3 SH2 domains (`c-Src`, `SHP2-C`, `Grb2`), and `4G10` (`CI95_low <= 0` null antibody expectation). | **NO** | `per-kinase >0`: `0.85–1.00` |
| **Joint** | All 3 Hypotheses Jointly | Provenance AND H1 AND H2_Primary AND H3 simultaneously pass on conservative power draws (`2,805 -> 1,564` qPISA; `844 -> 537` pTyr-Var). | — | **`0.80`** *(conservative vs full `4,369` / `1,381` train pools)* |

**Methodological Notes (`T16-S15` & Power Rationale):**
- *Why `Hs_DPP4_6site_cov` vs `OLS+Pair` is non-gating while `vs_olspair.est > 0` AND `vs_ols1d.ci95[0] > 0` gate:* On `Ce_DPF3`, residual pairwise signal is near zero (`dR2_unif <= +0.00350`), so adding pairwise features hurts linear baselines and leaves `SIM-1D − OLS+Pair` huge (`+0.058..+0.119`). On `Hs_DPP4`, real differential pairwise epistasis (the `H2` target) boosts `OLS+Pair` (`0.6132 -> 0.6801` on `DEV -> VAL_DEV`), shrinking the `SIM-1D − OLS+Pair` margin to `+0.0306 [+0.0217, +0.0410]`. Under the conservative power partition (`2,805` train clusters), `Hs_DPP4_6site_cov` vs `OLS+Pair` cleared `+0.0063..+0.0503` (`1.00` positive point estimate) and `1.00` vs `OLS-1D CI95_low > 0`, with `0.65` on `vs_olspair CI95_low > 0`; therefore Item 1 gates at `>= 0.95` power via the rule above while still reporting `Hs_DPP4 vs OLS+Pair CI95` transparently.
- *Why `DPF3_r1_vs_r3` reaches `+0.00731` in OOS `DEV -> VAL_DEV`:* Across both `DEV` and `VAL_DEV`, `DPF3` replicate 3 has ~9% lower dispersion (`sd = 0.745` in `DEV`, `0.777` in `VAL_DEV`) than replicates 1/2 (`0.809–0.847`) with slight Pro-adjacent sequence differences, whereas `DPP4` replicates (`1.00–1.025`) are uniform and snap cleanly to `0.00000`. Thus `Item 2` (`primary_est > max(all 11 controls)`) and `Item 3` (`not (n_ctrl > 2 and max_ctrl >= 0.25 * primary_est)`) test real replicate specificity honestly without artificially weakening or deleting `DPF3_r1_vs_r3`.

---

## 4. Pre-Unseal Empirical Parity, Null Calibration & Synthetic Gate Summary (`DEV` & `VAL_DEV` Only)

1. **12-Panel Adversarial Gate (`results/v01_pepbind_gate.json`, `scripts_dirty=False`):** `ALL_GATES_PASSED=True` (`14/14` checks). `P1=0.000`, `P2=0.080`, `P3(100)=0.010`, `P4=0.000`, `P5(100)=0.060`, `P6a/b=1.00`, `P7=0.84`, `P8(100)=0.010`, `P9(100)=0.040`, `P10(100)=0.010`, `P11(100)=0.010`, `P12(50) sm=1.00, lk=1.00, off=0.00, dR2>0=1.00`.
2. **Synthetic & `DEV`-Internal OOS `dd` Gate (`results/v06_oos_dd_gate.json`, `scripts_dirty=False`):** `ALL_OOS_DD_GATES_PASSED=True`:
   - `Panel 8 OOS (50)`: `0.020 [0.0005, 0.1065]`; `Panel 9 OOS (50)`: `0.000 [0.0, 0.0711]`; `Panel 10 OOS (50)`: `0.000 [0.0, 0.0711]`; `Panel 11 OOS (50)`: `0.000 [0.0, 0.0711]`; `Panel 12 OOS (30)`: `1.000 [0.8843, 1.0000]` (`med dR2 = +0.15103`).
   - `DEV`-Internal `60/40` OOS Pre-Noise Nulls (`C_tr=1,509 -> C_ev=1,006`): **`0/8` with `CI95_low > 0`** (`5/8` exact `0.00000 [0.0, 0.0]`, max null est `+0.00006`, max null UB `+0.000803`) vs. single-rep `REAL DPP4_r1_vs_DPF3_r1 = +0.00537 [+0.00090, +0.00938]` (`p = 0.0100`).
3. **`DEV` Standalone Pre-Noise Nulls (`results/v06_dev_pre_noise_nulls.json`, `scripts_dirty=False`):** `max null dR2 = +0.00090`, `max null UB = +0.00175` vs. single-rep `DPP4_r1_vs_DPF3_r1 = +0.02107 [+0.01440, +0.02903]`.
4. **`DEV -> VAL_DEV` Parity (`results/v06_dev_to_valdev_parity.json`, `scripts_dirty=False`):**
   - `H1`: `Ce_DPF3_3site_cov +0.0580 [+0.0395, +0.0736]`, `Ce_DPF3_6site_cov +0.1194 [+0.1025, +0.1389]`, `Hs_DPP4_6site_cov +0.0306 [+0.0217, +0.0410]` (`vs_ols1d +0.0975 [+0.0847, +0.1112]`); `Ce_DPF3` standalone residual `-0.00304` and `+0.00350 < 0.015`.
   - `H2_Primary` (OOS `DEV -> VAL_DEV`): `+0.03112 [+0.01926, +0.04469]` (`p=0.0020`), `2/11` controls `CI95_low > 0` (`DPF3_r1_vs_r3 +0.00731 [+0.00136, +0.01397]`, `DPF3_r1_vs_T_g15_c010_r2 +0.00091 [+0.00034, +0.00158]`; `max_ctrl_est = +0.00731 < 0.25 * 0.03112 = 0.00778`; `primary_lb (+0.01926) > max_ctrl_ub (+0.01397)`).
   - `H3` (`DEV -> VAL_DEV`): Active-4 mean `+0.1229` (`4/4` positive & `CI95_low > 0`: `c-Src +0.1210`, `Fyn +0.0960`, `Hck +0.1502`, `FGFR1 +0.1245`); all `7/7` kinases `CI95_low > 0`; `4G10 -0.0204 [-0.0610, +0.0109]`; all Tyr-free `0Y` checks pass.

---

## 5. Exact One-Shot Post-`GO` Unseal Execution & `T16-S10` Protocol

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

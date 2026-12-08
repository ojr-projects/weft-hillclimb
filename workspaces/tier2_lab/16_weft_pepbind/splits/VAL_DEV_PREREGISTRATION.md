# Track `16_weft_pepbind` (`WEFT-PepBind`) — Locked `VAL_DEV` Pre-Registration (`v0.5`)

> **Status:** **PRE-UNSEAL LOCKED** (`VAL_DEV` and `VAULT_FINAL` remain strictly sealed pending Claude Fable `AUDIT 1` Pass 2 `GO`).
> Addresses **`T16-S4`** (unambiguous single-script pre-registration, `common`-only primary baseline, `VAL_DEV`-size cluster-subsampling power estimates, frozen candidate driver table, and explicit pass/fail/demotion thresholds).

---

## 1. Frozen Runner Provenance & Exact Unseal Command

- **Locked Confirmatory Script:** `workspaces/tier2_lab/16_weft_pepbind/scripts/run_v05_confirmatory.py`
  - `SHA256`: `a7aff5fc6d6c386536fe7ab5242760ed125b493a44367ad818b51d2339dc8f62`
- **Locked Core Module:** `workspaces/tier2_lab/16_weft_pepbind/scripts/pepbind_core.py`
  - `SHA256`: `5e840764d70cff8b788853e195c7e4f0dc9d20646afe8fb88e593e29baa8f693`
- **Frozen `DEV` Reference Artifact:** `workspaces/tier2_lab/16_weft_pepbind/results/v05_confirmatory_DEV.json`
  - `SHA256`: `dc5f837378cc683fff84c9cfe75c681554cd931129b173650289e25706438a24` (`scripts_dirty: false`, `git_sha: 3120854`)
- **Split Manifest:** `workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json` (`29a8af8a7df87e18ee5aa89d80520fdc8ddd11c89c1ff290634e4ebce3334161`)
- **Post-GO Single-Shot `VAL_DEV` Command (forbidden to pass `--force` on `VAL_DEV`):**
  ```bash
  OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 \
    /opt/anaconda3/bin/python workspaces/tier2_lab/16_weft_pepbind/scripts/run_v05_confirmatory.py \
      --split VAL_DEV --unseal-val-dev
  ```
- **Guard Behavior Verified Pre-Unseal:**
  - `--split VAL_DEV` (without `--unseal-val-dev`) -> `exit 2`
  - `--split VAL_DEV --unseal-val-dev --force` -> `exit 2`
  - `--split DEV` repeat without `--force` -> `exit 2`
- **`VAULT_FINAL` Seal:** Remains completely unopened (`VAULT_FINAL` is not permitted by `run_v05_confirmatory.py` `--split {DEV,VAL_DEV}` until `AUDIT 2` clears).

---

## 2. Primary Hypothesis H1 — `qPISA` Monotone-Floor Mirage (`Ce_DPF3` & `Hs_DPP4`)

- **Biological / Statistical Claim:** Additive Single-Index Model (`SIM_1D`, 1D additive sequence score mapped through an out-of-fold penalized monotone I-spline) outperforms like-for-like held-out additive + all-pairwise ridge (`OLS+Pair`) on the exact 3-site (`P2, P1, P1'`) and 6-site (`P2..P4'`) turnover-clamped windows, while eliminating the residual pairwise `dR2_unif` inflation claimed as pairwise epistasis on `Ce_DPF3`.
- **Expected `VAL_DEV` Cohort Size:** `N = 11,457`, `C = 1,698` sequence-similarity clusters (matching `SPLIT_PROTOCOL.md` & `split_hashes.json`).
- **Pre-Registered Pass Criterion (`VAL_DEV`):**
  1. `boot_diff_sim_vs_olspair.ci95[0] > 0.0` (strictly positive cluster-paired 95% bootstrap lower bound for `R2(SIM_1D) - R2(OLS+Pair)`) for **ALL THREE** pre-registered configurations:
     - `Ce_DPF3_3site_clamped_cov` (`DEV = +0.0691 [+0.0540, +0.0852]`)
     - `Ce_DPF3_6site_clamped_cov` (`DEV = +0.1277 [+0.1108, +0.1454]`)
     - `Hs_DPP4_6site_clamped_cov` (`DEV = +0.0316 [+0.0244, +0.0396]`)
  2. Monotone-floor attenuation on `Ce_DPF3`: `dR2_unif_vs_sim1d.est < 0.015` across both `3site` and `6site` (`nocov` and `cov`; `DEV <= +0.00195`).
  3. **Sensitivity reporting:** `nocov` variants and `Hs_DPP4_3site_clamped_cov` reported alongside with full `95% CI`.
- **Empirical `VAL_DEV`-Size Subsampling Power (20 cluster-subsampling draws from `DEV`, `C_sub = 1,698`):**
  - `H1_Ce_DPF3_3site_SIM_gt_OLSP_CIgt0`: **`20/20 = 1.00`** (point estimates `+0.0403` to `+0.0803`).

---

## 3. Primary Hypothesis H2 — `qPISA` `8mer_ge10` `common` `sym_qmap` Differential Rewiring (`Hs_DPP4` vs `Ce_DPF3`)

- **Design Locked (`T16-S1`, `T16-S2`, `T16-S4`):**
  - **Single Primary Design:** Length-filtered `8mer_ge10` window (`P2..P6'`), **`common` baseline** (`y = mean(replicates) - mean(no1..6)`), fold-isolated symmetric quantile mapping (`scale_mode="sym_qmap"`), shared-hyperparameter pair SIM (`_fit_shared_pair_sim`), and expanded neutral subspace `U` including linear `Zc` + `l2_grid` up to `1e9`.
  - **`6mer` window** reported strictly as secondary sensitivity (`P2..P4'` has `12.47%` tryptic `R/K` at `P6'` vs `0.61%` on `8mer_ge10`).
- **Pre-Registered Pass Criterion (`VAL_DEV`):**
  - **H2-Primary (Quantitative Differential Structure & Null Clearance — BOTH required):**
    1. Primary `primary_8mer_ge10.cv_dd_r2.dR2_unif_vs_null.ci95[0] > 0.0` (`DEV = +0.02504 [+0.01235, +0.04277]`).
    2. Primary `dR2_unif` **strictly exceeds every single one of the 11 split-matched `VAL_DEV` negative controls**:
       - `DPP4_r{1,2,3}` pairwise (`3` contrasts)
       - `DPF3_r{1,2,3}` pairwise (`3` contrasts)
       - `DPP4_r1_vs_T_g15_c010_r2`, `DPF3_r1_vs_T_g15_c010_r2` (`2` parametric transforms)
       - `DPP4_r1_vs_r2_to_DPF3_marg`, `DPF3_r1_vs_r2_to_DPP4_marg` (`2` link-matched marginal maps)
       - `noenz_135_vs_246` (`1` zero-enzyme control)
       (`DEV`: `primary = +0.02504` vs `max(11 controls) = +0.00161`.)
    3. **Control Calibration Guard:** Across those 11 `VAL_DEV` controls, `<= 2/11` have `n_sig_unif > 0` (`DEV = 3/11` borderline at single pair count, `0/11` in `noenz` and parametric/marginal; `<= 2/11` have `dR2_unif CI > 0`: `DEV = 2/11`, with `max dR2_u = +0.00161`). Wait-and-watch calibration check: if more than `2/11` controls show `dR2_unif CI > 0` AND any control reaches `>= 0.25 * primary_dR2_unif`, H2 fails.
  - **H2-Secondary (Localization & Driver Replication):**
    1. Pairwise unified FWER localization: `primary_8mer_ge10.scan.n_sig_unif >= 1` hitting `P1:P1'` (`[1, 2]`) and/or `P1:P2'` (`[1, 3]`) (`DEV = 2` pairs: `P1:P1' p_unif=0.00399`, `P1:P2' p_unif=0.02794`).
    2. Frozen-DEV 12-cell driver sign concordance (`driver_sign_test`): cluster-adjusted `binomtest(n_same_sign, 12, p=0.5, alternative="greater")` one-sided `p < 0.05` (`>= 10/12` matching signs: exact one-sided binomial `p = 0.0193`) on `VAL_DEV` orthologue residuals orthogonalized within each `VAL_DEV` fold.
- **Empirical `VAL_DEV`-Size Subsampling Power (20 cluster-subsampling draws from `DEV`, `C_sub = 1,698`):**
  - `H2_8mer_ge10_dd_dR2_CIgt0`: **`14/20 = 0.70`** (median `+0.0142`, range `0.0000` to `+0.0324`).
  - `H2_8mer_ge10_dd_unif_hit`: **`15/20 = 0.75`**.
- **Explicit Frozen `DEV` Candidate Driver Cells (Locked for `VAL_DEV` Sign Test, `N_cells = 12`):**

| Pair | Label | Cell (`AA_i AA_j`) | `DEV` `mean_resid` | `DEV` `z_bperp` | Frozen `dev_sign` |
|---|---|---|---|---|---|
| `[1, 2]` | `P1:P1'` | `GG` | `-0.0343` | `+3.966` | `-1` |
| `[1, 2]` | `P1:P1'` | `GP` | `+0.4225` | `+3.908` | `+1` |
| `[1, 2]` | `P1:P1'` | `GA` | `-0.1161` | `-3.900` | `-1` |
| `[1, 2]` | `P1:P1'` | `GS` | `-0.1641` | `-3.564` | `-1` |
| `[1, 2]` | `P1:P1'` | `AD` | `+0.1539` | `+2.793` | `+1` |
| `[1, 2]` | `P1:P1'` | `YS` | `+0.0993` | `+2.226` | `+1` |
| `[1, 3]` | `P1:P2'` | `GS` | `+0.0451` | `+2.591` | `+1` |
| `[1, 3]` | `P1:P2'` | `SP` | `-0.4853` | `-2.150` | `-1` |
| `[1, 3]` | `P1:P2'` | `LA` | `+0.0409` | `+2.458` | `+1` |
| `[1, 3]` | `P1:P2'` | `IE` | `+0.0918` | `+2.331` | `+1` |
| `[1, 3]` | `P1:P2'` | `SV` | `+0.0618` | `+2.052` | `+1` |
| `[1, 3]` | `P1:P2'` | `NV` | `-0.0757` | `-2.316` | `-1` |

- **Pre-Registered Demotion Rule (`Path B` Fallback):**
  - If **H2-Primary** FAILS on `VAL_DEV` (e.g., `dR2_unif` CI covers `0` OR primary `dR2_unif` fails to exceed all 11 split-matched controls), **`H2` is formally withdrawn** (`NO_GO` on differential orthologue specificity claims), and Track 16 proceeds to `VAULT_FINAL` / manuscript strictly on **validated H1 + H3 (Monotone-Link Generalization)** without differential orthologue claims.

---

## 4. Cross-Modality Hypothesis H3 — `pTyr-Var` Monotone-Link 1D Gain (`SIM_1D` vs `OLS_1D`)

- **Justification from `DEV` & `VAL_DEV` Subsampling Power (`T16-S4`, `T16-S8`):**
  - On `DEV` (`N = 3,331`, `C = 883`), four of the seven kinases show strictly positive `SIM_1D - OLS_1D` gains (`c-Src +0.0827 [+0.0566, +0.1103]`, `Fyn +0.0761 [+0.0191, +0.1271]`, `Hck +0.1407 [+0.0904, +0.1900]`, `FGFR1 +0.0865 [+0.0301, +0.1484]`), `EPHB1` is borderline (`+0.0381 [-0.0188, +0.1010]`), and `c-Abl` (`+0.0027`) and reconstructed ancestor `AncSZ` (`+0.0051`) have near-linear response even at full `DEV`.
  - Accordingly, 20-draw `VAL_DEV`-size cluster subsampling (`C_sub = 540`, `N ≈ 2,036`) showed that an uncalibrated gate requiring `>= 5/6` kinases simultaneously clearing `CI95[0] > 0.0` has only **`0.05` (`1/20`)** power (per-kinase `CI95[0] > 0.0` probabilities: `c-Src 0.50`, `Fyn 0.45`, `Hck 0.50`, `c-Abl 0.20`, `FGFR1 0.10`, `EPHB1 0.05`).
- **Pre-Registered Pass Criterion (`VAL_DEV`):**
  1. Across the **4 DEV-active nonlinear kinases** (`{c-Src, Fyn, Hck, FGFR1}`), unweighted mean `boot_diff_sim_vs_ols1d.est > +0.03` (`DEV` mean = `+0.0965`), **at least `3/4` have positive point estimates (`> 0.0`)**, AND **at least `1/4` has `boot_diff_sim_vs_ols1d.ci95[0] > 0.0`**.
  2. All 7 kinases are reported transparently alongside the 3 SH2 domains (`c-Src`, `SHP2-C`, `Grb2`) and the pan-pTyr antibody **`4G10`** (negative nonlinear-gain control: `4G10` `boot_diff_sim_vs_ols1d.ci95[0] <= 0.0`; `DEV = -0.0273 [-0.0570, +0.0009]`).
  3. **Tyr-Free Control Gate (`ptyrvar_tyrfree.tsv`):** For all 7 kinases, mean enrichment and standard deviation on `0Y` peptides remain strictly attenuated relative to `1Y` peptides (`mean_0Y < mean_1Y` and `sd_0Y < sd_1Y`).
- **Exploratory Only (Not Gating):** `pTyr-Var` pairwise `dd` comparisons (`c-Src vs Fyn`, `FGFR1 vs FGFR3`, `c-Src vs FGFR1`) and `SH2`/`4G10` single-arm pairwise residual scans (`T16-S8`).


---

## 5. Pre-Unseal Addendum (`T16-S10` Binding Readings & H3 Item 3 Amendment)

Locked prior to running `run_v05_confirmatory.py --split VAL_DEV --unseal-val-dev` in response to Claude Fable's `AUDIT 1` Pass 2 steers (`T16-S10`–`T16-S13`):

1. **H1 (`T16-S10` Binding Reading):** Both H1 items 1 and 2 are required (`boot_diff_sim_vs_olspair.ci95[0] > 0.0` for `Ce_DPF3_3site_clamped_cov`, `Ce_DPF3_6site_clamped_cov`, `Hs_DPP4_6site_clamped_cov`; AND `dR2_unif_vs_sim1d.est < 0.015` across all **4** `Ce_DPF3` configurations: `3site_nocov`, `3site_cov`, `6site_nocov`, `6site_cov`).
2. **H2-Primary (`T16-S10` Binding Reading):** Passes iff (i) H2 item 1 holds (`primary_8mer_ge10.cv_dd_r2.dR2_unif_vs_null.ci95[0] > 0.0`), (ii) H2 item 2 holds (`primary dR2_unif > max(all 11 split-matched VAL_DEV controls dR2_unif)`), AND (iii) NOT (`> 2/11` controls have `dR2_unif CI95[0] > 0.0` AND any control reaches `>= 0.25 * primary dR2_unif`). The scan-hit count across the 11 controls (`<= 2/11` in draft §3) is reported cleanly alongside exact hit pairs and does **not** gate (`T16-S10`).
3. **H2-Secondary (`T16-S12` Binding Reading):** Pairwise localization counts `n_sig_unif >= 1` specifically at `P1:P1'` (`[1, 2]`) or `P1:P2'` (`[1, 3]`) only. The 12-cell `driver_sign_test` is a plain binomial test treated strictly as descriptive support (`T16-S12`).
4. **H3 (`T16-S10` Binding Reading & Pre-Unseal Item 3 Amendment):**
   - **Gating:** H3 Item 1 (mean `SIM_1D - OLS_1D > +0.03`, `>= 3/4` positive, `>= 1/4` `CI95[0] > 0.0` across `{c-Src, Fyn, Hck, FGFR1}`) AND H3 Item 3 **amended pre-unseal per `T16-S10`**: Tyr-free attenuation (`mean_0Y < mean_1Y` and `sd_0Y < sd_1Y`) gates on the same **4 DEV-active nonlinear kinases (`{c-Src, Fyn, Hck, FGFR1}`)** (`T16-S10` noted `AncSZ` was already `0.569` vs `0.612` on `DEV` `156` `0Y` peptides where H3 makes no claim). All 7 kinases' `0Y` and `1Y` metrics are still reported transparently.
   - **Non-gating:** `4G10` `boot_diff_sim_vs_ols1d.ci95` is reported alongside H3 without gating (`T16-S10`).
5. **Scorecard & Provenance:** Every pass/fail check is computed by committed deterministic script `score_v05_audit2_valdev.py` asserting exact `core_sha256`, `script_sha256`, `dev_ref_sha256`, `input_sha256`, and `scripts_dirty == False` after committing the raw one-shot `VAL_DEV` output and stdout log prior to analysis (`T16-S10`).

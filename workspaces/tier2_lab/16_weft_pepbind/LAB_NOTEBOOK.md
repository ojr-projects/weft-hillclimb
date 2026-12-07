# Lab Notebook — Track `16_weft_pepbind` (`WEFT-PepBind`)

---

## Entry 001 — 2026-12-07 — Pre-Exec Evaluation & `v0.1` Mathematical Specification

- **Pre-Exec Evaluation (`8fdf4556`):**
  - Audited 2023–2026 pMHC-I (`MixMHCpred 2.2/3.0`, `MixMHCp`, `MoDec`, `PMGen`, `Sarkizova 2020`, `Abelin 2017`, `Bashirova 2020`, `PXD011766`) and kinome/protease (`Johnson 2023`, `Yaron-Barir 2024`, `Li & Shah 2023 eLife`, `qPISA 2024`) literature.
  - Identified 3 critical non-audit confounders missing from the initial `BRIEF.md` synthetic spec:
    1. **Variable-weight sub-motif mixture `dd` trap (`M_mix2_varPi`):** Shifting mixing weights $\pi_A \to \pi_B$ across identical 100%-additive sub-motifs creates $\Delta[\pi(1-\pi)](\mu_1-\mu_2)(\mu_1-\mu_2)^\top \ne 0$, fabricating fake `dd` unless the shared-PWM variable-weight mixture is explicitly nuisance-projected.
    2. **BA Berkson pre-selection collider:** Historical `BA` peptides were pre-selected via additive PWMs ($\hat{S}_{\text{PWM}} > \tau$), fabricating negative P2–P9 anchor correlation relative to proteome-drawn `EL`.
    3. **MS Cys/charge/GRAVY flyability dropout:** LC-MS/MS ionization and thiol reactivity depend on global peptide charge balance and hydrophobicity, fabricating distant pairwise correlations in `EL`.
  - **Scope Sharpening:** Demoted raw `EL vs BA` `dd` to secondary/diagnostic; elevated matched-MS causal pMHC-I (`B*44:02 vs B*44:05`, `WT vs ERAP1/Tapasin-KO`) as Arm A-Primary and uniform-library single-enzyme (`Shah X5-Y-X5`, `qPISA` DPP4) as Arm B-Primary.
- **Core Math (`pepbind_core.py`):**
  - **$d=5$ Biophysical Bilinear $\oplus$ 1-df $\mathcal{B}^\perp$ SKAT:** Exact uncollapsed 20-AA 1D nuisance removal + per-position ZCA-orthonormalized 5D basis (Hydrophobicity, Volume, Charge, Aromaticity, Pro/Gly rigidity) + residual 1-df truncated $\mathcal{B}^\perp$ SKAT + unified Bonferroni $2\min(p_{\text{harm}}, p_{\text{skat}})$, compared head-to-head against regularized 361-df cell-score baseline (`Gate 4`).
  - **Single-Arm `M_mixK` Efficient Score:** Joint EM MLE $\hat{\theta}$ score matrix $U_\theta$ projected out of both $h_{ij}$ and $\mathcal{B}^\perp$ cells; cluster-summed influence matrix for sandwich Wald + Westfall–Young cluster wild bootstrap across all 36 pairs.
  - **Two-Arm `M_mixK_varPi` Discriminative Efficient-Score `dd`:** Joint EM with shared PWMs and arm-specific $\pi_{1,m}, \pi_{0,m}$ + optional extra nuisance covariates (`Z_extra` for Cys/charge/GRAVY or arm-specific 1D), exact M-estimation tangent correction $\tilde{u}_{\eta,n} = r_n h_n - (\sum w_k h_k \Delta u_{\theta,k}^\top)(\sum u_{\theta,k} u_{\theta,k}^\top + \lambda I)^{-1} u_{\theta,n}$, plus cluster-level Westfall–Young wild bootstrap.
  - **Continuous Monotone-SIM (`04`/`06` cross-pollination):** Cluster-disjoint 5-fold cross-fitted I-Spline SIM + Neyman-orthogonal frame + cluster wild bootstrap.
- **Next:** Implement `scripts/pepbind_core.py` and `scripts/pepbind_v01_gate.py` (7 adversarial panels), pass internal code integrity review, and log results.

---

## Entry 002 — 2026-12-07 — `16_weft_pepbind` `v0.1` — 7-Panel Adversarial Synthetic Oracle Gate & Internal Review

- **Scripts & Artifact:** `workspaces/tier2_lab/16_weft_pepbind/scripts/pepbind_core.py`, `workspaces/tier2_lab/16_weft_pepbind/scripts/pepbind_v01_gate.py`, `workspaces/tier2_lab/16_weft_pepbind/results/v01_pepbind_gate.json` (`--reps 25 --n-boot 300`, `698.12s`).
- **Key Mathematical Fixes Discovered During `v0.1` Hillclimb:**
  1. **Exact Analytical Gradient $G_{ij}$ (`M_mixK`):** Empirical projection onto all $P_\theta \approx 340$ score columns overfit $C \approx 1{,}100$ paralog clusters and replaced 266 exact zeros at $l \notin \{i,j\}$ with finite-sample noise. Switching to exact analytical gradients $G_h, G_c$ (nonzero only on $\pi$ and positions $i,j$) eliminated variance shrinkage and dropped Panel 1 from `1.000` to `0.000`.
  2. **Unweighted `s_obs` vs. Cluster-HC2 `Uc` Invariant:** Multiplying residual scores by cluster-varying leverage weights $\text{HC2}_c$ prior to summing `s_obs` broke exact orthogonality ($Z^\top r_{\text{raw}} = 0$, $Q^\top e_{\text{raw}} = 0$). Keeping `s_obs` strictly unweighted while applying cluster-HC2 only to `Uc` (covariance & wild bootstrap) calibrated Panel 2 (`0.080`) and Panel 5 (`0.000`).
  3. **Rare-Cell Distinct-Cluster Filter + Conditional Null-Variance Floor:** Under paralog clustering, cells with `n >= 5` peptides can sit in only 2 clusters ($t_1^2$ tail). Filtering active cells by distinct cluster count (`n_cl >= 12`) and flooring empirical variance by conditional null variance ($0.80\,v_{\text{mod}}$, $0.75\,v_{\text{null},w}$, $0.85\,v_{\text{null,loc}}$) identically in `t_obs` and `Z2_boot` stabilized `B^perp SKAT`.
  4. **MS Flyability Control (`control_ms_comp`):** Masking Cys-containing peptides plus adjusting for a smooth piecewise-linear hinge basis in $(Q_{\text{net}}, \text{GRAVY})$ and free `beta_off` inside `Z_cov` eliminated `92%` false positives from simulated ESI/LC dropout (`0.920 -> 0.000`).
- **Internal Code & Data Integrity Review (`18b291cd`):**
  - Finite-difference verification (`K=2, 3`): `U_th`, `G_h`, `G_c`, `U_theta`, `D_theta` all matched numerical derivatives to `<= 1.003e-8` (`max |mean_n U_th| <= 1.89e-7`).
  - **2 bugs caught and fixed in `pepbind_core.py`:** (1) Removed mismatched `C/(C-1)` (`cr1_f`) multiplier from bootstrap numerators (`_cluster_wald_and_boot`, `t_b_cell`, `Z2_boot`) so `t_obs` and `t_boot` share the identical CR1 denominator; (2) cast `codes`, `cid`, `cid_boot`, and `cid_cell` to `np.int64` prior to flattening arithmetic to prevent `uint8`/`int32` overflow.
  - Re-ran full 25-rep `pepbind_v01_gate.py` post-review (`results/v01_pepbind_gate.json`).

### Full Post-Review 25-Rep Results (`alpha = 0.05`, Clopper–Pearson 95% CIs)

| Panel | Oracle-Fail Check(s) | WEFT-PepBind Result (95% CI) | Gate-4 / Notes |
|---|---|---|---|
| **1. Single-Arm `M_mix2` + Paralogs Null** (`N~4393`) | `M_add (K=1)`: `1.000` `[0.863, 1.0]`<br>Unclustered: `1.000` `[0.863, 1.0]` | `harm=0.000`, `skat=0.000`, **`unif=0.000`** `[0.000, 0.137]` | Cluster-CV `dLL(M_mix2 - M_add) = +1498.3` |
| **2. Two-Arm `M_mix2_varPi` ($\Delta\pi$ `0.10->0.50`) `dd` Null** | Sep-Arm `M_add` diff: `1.000` `[0.863, 1.0]`<br>Unclustered: `1.000` `[0.863, 1.0]` | `harm=0.120`, `skat=0.040`, **`unif=0.080`** `[0.010, 0.260]` | Blocks mixture-weight-shift `dd` mirage |
| **3. `BA` Berkson Collider Null** (`q97` HLA-A*02) | Raw `EL vs BA` `dd`: `1.000` (`P2-P9=1.000`) | Continuous `BA` SIM: `harm=0.000`, `skat=0.080`, **`unif=0.000`** `[0.000, 0.137]` | Confirms demotion of raw `EL vs BA` `dd` |
| **4. MS Cys / $Q_{\text{net}}^2$ / $\text{GRAVY}^2$ Dropout Null** | Unadjusted `dd`: `0.920` `[0.740, 0.990]` | `harm=0.000`, `skat=0.000`, **`unif=0.000`** `[0.000, 0.137]` | Cys-mask + hinge $(Q_{\text{net}}, \text{GRAVY})$ |
| **5. Continuous Sigmoid + 30% Floor + Paralogs Null** | Linear OLS: `1.000` `[0.863, 1.0]`<br>Unclustered SIM: `1.000` `[0.863, 1.0]` | `harm=0.000`, `skat=0.000`, **`unif=0.000`** `[0.000, 0.137]` | Cluster-disjoint 5-fold SIM + cluster-HC2 |
| **6a_smooth. Single-Arm `M_mix2` Smooth `(P3,P5)`** | — | `VHSE=1.00` (off `0.04`), `SKAT=0.00`, **`Unif=1.00`** `[0.863, 1.0]` (off `0.00`) | `361-Cell=1.00` (off `0.00`) |
| **6a_lock. Single-Arm `M_mix2` Lock `(P4=N,P6=T)`** | — | `VHSE=0.56` (off `0.08`), `SKAT=1.00` (off `0.00`), **`Unif=1.00`** (off `0.04`) | **`361-Cell=0.00`** (off `0.08`) — decisive SKAT win |
| **6b. Continuous SIM Dual-Target `(P3,P5) + (P4=N,P6=T)`** | — | `VHSE`: sm=`1.00`, lk=`0.00` (off `0.04`)<br>`SKAT`: sm=`0.40`, lk=`0.92` (off `0.04`)<br>**`Unif`**: sm=`1.00`, lk=`0.88` (off `0.08`) | `361-Cell`: sm=`0.92`, **`lk=0.00`** (off `0.08`) |
| **7. Causal `dd` Power (`M_mix2_varPi` + Paralogs)** | — | `VHSE`: sm=`1.00`, lk=`0.00` (off `0.04`)<br>`SKAT`: sm=`0.00`, lk=`0.92` (off `0.08`)<br>**`Unif`**: sm=`1.00`, lk=`0.84` (off `0.00`) | `361-Cell`: sm=`0.36`, **`lk=0.00`** (off `0.08`) — `VHSE ⊕ SKAT` dominates on both |

- **Decision:** **`v0.1` PASS.** Advance to `v0.2` data-availability verification and SHA256-locked `splits/SPLIT_PROTOCOL.md`.


---

## Entry 003 — 2026-12-07 — `16_weft_pepbind` `v0.2` — Live `CP0` Staging, Vault-Seal Lock & `DEV` Smoke Across Arm A & Arm B

- **Scripts & Artifacts:**
  - [`scripts/build_v02_splits.py`](scripts/build_v02_splits.py) -> [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md) & [`splits/split_hashes.json`](splits/split_hashes.json)
  - [`scripts/pepbind_core.py`](scripts/pepbind_core.py) (added `cluster_paired_boot_ci`, `eval_single_arm_pairwise_cv`, `eval_two_arm_dd_cv`, `eval_continuous_sim_cv` with empirical ICC, `scan_continuous_paired_dd` with `cv_dd_r2`)
  - [`scripts/run_v02_dev_smoke.py`](scripts/run_v02_dev_smoke.py) -> [`results/v02_dev_smoke.json`](results/v02_dev_smoke.json) (`n_boot=500`, `1140.58s`)
- **Live Data `CP0` Reality Check (Before Any Signal Inspection):**
  - Mendeley (`zx3kjzc3yx`) is gated by Cloudflare Turnstile and Dryad v2 file downloads (`Li & Shah 2023`) require OAuth bearer auth — both untouched (`AGENTS.md`). We staged 5 direct-access datasets (< 125 MB total in gitignored `scratch/tier2_lab/16_weft_pepbind/raw/`): `Sarkizova_MOESM3_ESM.xlsx` (`67.3 MB`), `PXD046825` (`7.2 MB` mzid + SDRF), and `qPISA 2024` `PXD042089` (`54.7 MB` PeptideGroups + ExpDesign).
  - **Homology Clustering (`qPISA` 7-mer -> 8-mer Fix):** On `N = 41,550` deduplicated tryptic+ peptides, `prot + w6 + 7-mer` transitively collapsed `4,600` (`11.07%`) peptides into one component; switching to `prot + w6 + 8-mer` yielded `5,933` clusters (`max_cluster_size = 574`, `1.38%`), `DEV N = 18,709`, `C = 2,773`, `N_eff_rho01 = 5,088.9` (`PASS_CP0`).
  - **Arm A Depth Reality Check:** `Sarkizova_MOESM3_ESM.xlsx` lacks `HLA-B*44:05`, and `B*44:02` has only `461` unique 9-mers (`DEV N=208`). Deepest alleles are `C1502` (`2,783` total / `DEV 1,253`), `A0207` (`1,214`), `B4901` (`1,112`), `B1501` (`1,022`), `C1601` (`1,014`), `A0201` (`950`). `PXD046825` contains `B4402-WT` (`1,474`), `B4405-WT` (`2,080`), and `B4405-TPNKO` (`2,380`) with zero `B4402-TPNKO` runs, and high cross-arm overlap (`767` and `1,363` shared peptides), giving two-arm `DEV N = 1,589` and `2,001`.
- **Internal Code & Data Integrity Review (`11b4431b`) — 6 Bugs Caught & Fixed Before Re-Run:**
  1. **`PXD046825` `rev_sp` decoys (`isDecoy="false"`):** 80 `rev_sp` DBSequences in PEAKS `mzid` were not flagged by `isDecoy`, leaking 5–12 decoy rows and collapsing `max_cl` (`35 -> 21`). Filtered `rev_`/`DECOY` accessions and re-ran `build_v02_splits.py` (`qpisa` & `sarkizova` hashes unchanged).
  2. **`cv_dd_r2` cross-fold leakage:** Outer fold `tr` used `d_oof[tr]` cross-fitted with outer `va`; fixed by 3-fold inner cluster-CV of both SIMs strictly inside `tr`.
  3. **`_fit_ridge_dense_inner_cv` centering leak:** Centered inner `F_tr[itr]` and `r_tr[itr]` strictly using `itr` means.
  4. **`WEFT_Unified` inner-CV lock-selection leakage:** Moved candidate `B^perp` lock selection inside each `itr` fold across all 4 CV evaluators (`eval_single_arm_pairwise_cv`, `eval_two_arm_dd_cv`, `eval_continuous_sim_cv`, `cv_dd_r2`).
  5. **`predict_monotone_sim` boundary extrapolation:** Clamped `phi` to `[knots[0], knots[-1]]` before evaluating `I_mat`, `M_mat`, and `H_var`.
  6. **`_verify_file_sha256` fail-closed:** Changed to raise if filename missing from `split_hashes.json`.

### Post-Review `v0.2` `DEV`-Only Results (`results/v02_dev_smoke.json`)

#### 1. Arm B (`qPISA 2024` `PXD042089` — `N_dev = 18,709` 6-mer / `17,321` 8-mer, `C_dev = 2,773`)

| Analysis | `emp_icc` (`N_eff_emp`) | `OLS_1D -> OLS+Pair` $R^2$ | `SIM_1D` $R^2$ | `SIM + Unif` $R^2$ (`dR2` 95% CI) | `SIM + 361-Cell` $R^2$ (`Unif - Cell` CI) | FWER Pairs (`p <= 0.05`) |
|---|---:|---:|---:|---:|---:|---|
| **`Hs_DPP4` (6m, unclip)** | `0.0290` (`10,527.8`) | `0.5996 -> 0.6647` (`+0.0651`) | `0.6904` | `0.6916` (`+0.00123` `[0.00065, 0.00180]`) | `0.6953` (`-0.00366` `[-0.00647, -0.00142]`) | **5** (`skat=5, harm=0`, top `P2:P1, P1:P1'`) |
| **`Hs_DPP4` (6m, qPISA clip)** | `0.0030` (`17,337.3`) | `0.6053 -> 0.6719` (`+0.0666`) | `0.6962` | `0.6977` (`+0.00145` `[0.00080, 0.00219]`) | `0.7007` (`-0.00300` `[-0.00597, -0.00080]`) | **3** (`P2:P1, P1:P1', P1:P2'`) |
| **`Ce_DPF3` (6m, unclip)** | `0.0121` (`14,143.2`) | `0.4855 -> 0.5795` (`+0.0940`) | `0.6641` | `0.6664` (`+0.00224` `[0.00148, 0.00309]`) | `0.6656` (`+0.00078` `[-0.00002, +0.00163]`) | **10** (`harm=2, skat=10`) |
| **`Ce_DPF3` (6m, qPISA clip)** | `0.0000` (`18,709.0`) | `0.4953 -> 0.5959` (`+0.1005`) | `0.6890` | `0.6914` (`+0.00232` `[0.00146, 0.00325]`) | `0.6891` (`+0.00230` `[0.00144, 0.00325]`) | **3** (`harm=1, skat=3`) |
| **`Hs_DPP4` (8m, unclip)** | — | — | `0.6927` | `0.6936` (`+0.00088` `[0.00010, 0.00155]`) | `0.6955` (`-0.00193` `[-0.00331, -0.00066]`) | **3** (`P2:P1, P1:P1', P2:P6'`) |
| **`Ce_DPF3` (8m, unclip)** | — | — | `0.6674` | `0.6686` (`+0.00124` `[0.00025, 0.00228]`) | `0.6676` (`+0.00096` `[-0.00003, +0.00195]`) | **14** (distal `P2:P6', P1:P6', P2':P6'`) |
| **`dd` `DPP4 vs DPF3` (6m raw)** | — | — | — | `dR2 = +0.00995` `[0.00642, 0.01381]` | `cell = +0.01359` (`-0.00365`) | **8** (`min_p=0.00399`) |
| **`dd` `DPP4 vs DPF3` (6m z)** | — | — | — | `dR2 = +0.01047` `[0.00666, 0.01471]` | `cell = +0.01154` (`-0.00106`) | **8** (`clip-z`: `u-c = +0.00391`) |
| **`dd` `DPP4 vs DPF3` (8m raw)** | — | — | — | **`dR2 = +0.01043`** `[0.00772, 0.01325]` | `cell = +0.00398` (**`u-c = +0.00645`** `[0.00321, 0.00935]`) | **11** (`min_p=0.00399`) |
| **`dd` `DPP4 vs DPF3` (8m z)** | — | — | — | **`dR2 = +0.01072`** `[0.00759, 0.01376]` | `cell = +0.00117` (**`u-c = +0.00955`** `[0.00643, 0.01239]`) | **13** (`min_p=0.00399`) |

#### 2. Arm A-1 (`Sarkizova 2020` & `PXD046825` Single-Allele, `DEV` Only)

| Cohort (`N_dev`, `C_dev`) | `dLL(K2-K1)` / `dLL(K3-K1)` | `K=3` FWER Pairs (`h`/`s`/`c`) | `K=3` `dPLL_unif` (95% CI) | `K=3` `dPLL_cell361` | `Unif - Cell361` (95% CI) |
|---|---:|---:|---:|---:|---:|
| **`sarkizova_C1502`** (`1253`, `875`) | `-52.9` / `-376.8` | **8** (`8`/`0`/`0`) | `+0.0270` `[0.0171, 0.0358]` | `+0.0092` | **`+0.0178`** `[0.0086, 0.0267]` |
| **`sarkizova_A0207`** (`1214`, `837`) | `+26.7` / `-212.3` | **8** (`8`/`0`/`0`) | `+0.0126` `[0.0049, 0.0200]` | `+0.0044` | **`+0.0083`** `[0.0005, 0.0143]` |
| **`sarkizova_B4901`** (`1112`, `782`) | `-254.3` / `-871.8` | **8** (`9`/`0`/`0`) | `+0.0279` `[0.0201, 0.0360]` | `+0.0057` | **`+0.0222`** `[0.0153, 0.0290]` |
| **`sarkizova_B1501`** (`1022`, `764`) | `-120.9` / `-433.8` | **10** (`9`/`1`/`0`) | `+0.0323` `[0.0248, 0.0399]` | `+0.0074` | **`+0.0248`** `[0.0178, 0.0316]` |
| **`sarkizova_C1601`** (`1014`, `765`) | `+210.7` / `+25.5` | **11** (`12`/`0`/`0`) | `+0.0412` `[0.0305, 0.0520]` | `+0.0108` | **`+0.0304`** `[0.0210, 0.0406]` |
| **`sarkizova_A0201`** (`950`, `695`) | `-275.6` / `-568.4` | **6** (`9`/`0`/`0`) | `+0.0244` `[0.0180, 0.0303]` | `+0.0067` | **`+0.0177`** `[0.0112, 0.0238]` |
| `pxd046825_B4405_WT` (`937`, `627`) | `-220.5` / `-857.9` | **4** (`4`/`0`/`0`) | `+0.0135` `[0.0068, 0.0223]` | `+0.0077` | `+0.0058` `[-0.0006, 0.0134]` |
| `pxd046825_B4405_TPNKO` (`1072`, `662`) | `+4.9` / `-307.5` | **3** (`6`/`0`/`0`) | `+0.0137` `[0.0083, 0.0184]` | `+0.0043` | **`+0.0094`** `[0.0046, 0.0150]` |

#### 3. Arm A-2 (`PXD046825` Two-Arm `dd`)
- `pxd046825_B4402WT_vs_B4405WT` (`DEV N=1,589`, `C=759`): `K=3` `min_p_unif = 0.0958` (`raw`) / `0.6108` (`ms_ctrl`), `n_sig = 0`, `dLL_unif = +0.00099 [-0.0064, +0.0080]` / `+0.00029 [-0.0098, +0.0104]`.
- `pxd046825_B4405WT_vs_B4405TPNKO` (`DEV N=2,001`, `C=795`): `K=3` `min_p_unif = 0.0759` (`raw`) / `0.0878` (`ms_ctrl`), `n_sig = 0`, `dLL_unif = -0.00183` / `+0.00203 [-0.0028, +0.0067]`.

- **Honest Decisions:**
  1. **`Arm B` (`qPISA 2024`) -> `STRONG GO (v0.3)`:** Clear monotone-floor mirage diagnosis (`SIM_1D` beats published `OLS+Pair`!), genuine beyond-SIM epistasis (`dR2 > 0`, `min_p=0.00399`), plus a large, crisp **matched-pool continuous `dd` (`Hs_DPP4 vs Ce_DPF3`)** signal (`8–13` pairs, `dR2 ~ +0.010`, beating `361-Cell` on 8-mer by `+0.0065..+0.0096`). Notice two concrete `v0.3` upgrades: (a) tune a separate, lighter `l2` penalty for the sparse `B^perp` cell locks inside `WEFT_Unified` (currently shared single `l2` with `VHSE` suppresses single-enzyme `Hs_DPP4` Pro locks), and (b) add negative-control empirical calibration on `no_enzyme_123 vs no_enzyme_456` + biological subsite attribution (`S2-S1-S1'`).
  2. **`Arm A-1` (`Sarkizova 2020` mono-allelic) -> `GO WITH ANTI-MIRAGE GATE (v0.3)`:** Strong `d=5` biophysical couplings (`2×–5×` above `361-Cell`), but `v0.3` MUST adjust `M_mixK` for human-proteome 9-mer background & MS $(Q_{\text{net}}, \text{GRAVY})$ dropout to confirm biological pMHC-I epistasis vs proteome/MS background.
  3. **`Arm A-2` (`PXD046825` `B44` `dd`) -> `FAST-KILLED / PARKED`:** Zero surviving `dd` hits post decoy cleanup.

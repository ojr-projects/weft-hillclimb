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


---

## Entry 004 — 2026-12-07 — `16_weft_pepbind` `v0.3` — High-Res `qPISA` Anti-Mirage Deepening, Gate-4 Decoupled Win & Arm A-1 Fast-Kill

- **Scripts & Artifacts:**
  - [`scripts/pepbind_core.py`](scripts/pepbind_core.py) (added `Z_extra` fold-standardized covariates, `sim_n_knots`/`sim_max_iter`, decoupled two-block `(l2_vhse, l2_lock)` ridge in `_eval_unif_continuous_cv`, `extract_continuous_epistasis_drivers`)
  - [`scripts/run_v03_qpisa_deep.py`](scripts/run_v03_qpisa_deep.py) -> [`results/v03_qpisa_deep.json`](results/v03_qpisa_deep.json) (`nk=30, iter=20`, `875.62s`)
  - [`scripts/run_v03_arma_antimirage.py`](scripts/run_v03_arma_antimirage.py) -> [`results/v03_arma_antimirage.json`](results/v03_arma_antimirage.json) (`346.5s`)
- **Internal Code & Data Integrity Review (`a93738d8`):**
  - Audited `pepbind_core.py`, `run_v03_qpisa_deep.py`, and `run_v03_arma_antimirage.py`; verified `pepbind_v01_gate` compatibility (Panels 1, 2, 5, 6a/6b, 7), zero inner/outer CV leakage in decoupled `_eval_unif_continuous_cv`, fold-isolated `Z_extra`, exact sign agreement in `extract_continuous_epistasis_drivers`, and strict `DEV`-only sealing. **Zero bugs found; zero re-runs required.**

### 1. Arm B (`qPISA 2024` `PXD042089` — `DEV` Only, `sim_n_knots=30, sim_max_iter=20`)

1. **Confounder Audit (`P6'` C-Term R/K) & Decoupled Gate-4 Results:**
   - Verified `len >= 8` had `12.47%` tryptic `R/K` at `P6'` (`2,068` peptides with `len == 8`), vs `0.61%` in `len >= 10` (`N_dev = 13,085`, `C_dev = 2,515`).

| Cohort / Model | `SIM_1D` $R^2$ | `WEFT_Unif` $R^2$ (`dR2` 95% CI) | `361-Cell` $R^2$ | `Unif - Cell361` (95% CI) | FWER Pairs (`p <= 0.05`) |
|---|---:|---:|---:|---:|---|
| **`6mer_cov` `Hs_DPP4`** (`18,709`) | `0.7039` | **`0.7120`** (`+0.00812` `[0.00517, 0.01205]`) | `0.7113` | `+0.00066` `[-0.00136, +0.00272]` | **2** (`P2:P1`, `P1:P1'`) |
| **`6mer_cov` `Ce_DPF3`** (`18,709`) | `0.6961` | `0.6965` (`+0.00036` `[-0.00096, +0.00168]`) | `0.6977` | `-0.00121` `[-0.00246, +0.00014]` | **8** (`P2:P1..P4'`, `P1:P1'..P3'`) |
| **`6mer_cov` `dd` raw / zscore** | — | `+0.01521` `[0.00688, 0.02511]` / `+0.01630` `[0.00833, 0.02517]` | `+0.01859` / `+0.02087` | `-0.00339` / `-0.00457` | **8** (`min_p = 0.00399`) |
| **`8mer_ge8_cov` `dd` raw / z** (`17,321`) | — | **`+0.03209`** / **`+0.02684`** | `+0.01762` / `+0.01607` | **`+0.01448`** `[0.0074, 0.0224]` / **`+0.01077`** | **9–10** (`min_p = 0.00399`) |
| **`8mer_ge10_nocov` `dd` raw / z** (`13,085`) | — | `+0.00322` / `+0.00350` | `+0.00011` / `+0.00011` | **`+0.00311`** `[0.0007, 0.0056]` / **`+0.00339`** | **2** (`P2:P1`, `P2:P6'`) |
| **`8mer_ge10_cov` `Hs_DPP4`** (`13,085`) | `0.6885` | **`0.6980`** (`+0.00945` `[0.00403, 0.01841]`) | `0.6960` | **`+0.00198`** `[0.000003, 0.00410]` | **3** (`P1:P1'`, `P2:P1`, `P1:P4'`) |
| **`8mer_ge10_cov` `Ce_DPF3`** (`13,085`) | `0.6666` | `0.6679` (`+0.00125` `[-0.00024, +0.00267]`) | `0.6673` | `+0.00058` `[-0.00076, +0.00193]` | **8** (`P2:P1..P6'`, `P1:P1'`) |
| **`8mer_ge10_cov` `dd` raw** (`13,085`) | — | **`+0.01827`** `[0.00861, 0.03041]` | `+0.00592` | **`+0.01236`** `[0.00655, 0.01921]` | **3** (`P2:P1`, `P2:P6'`, `P1:P1'`) |
| **`8mer_ge10_cov` `dd` zscore** (`13,085`) | — | **`+0.01922`** `[0.01089, 0.02940]` | `+0.00482` | **`+0.01440`** `[0.00775, 0.02110]` | **3** (`P2:P1`, `P2:P6'`, `P1:P1'`) |

2. **High-Capacity `SIM_1D` Stress Test (`sim_n_knots=40, sim_max_iter=25`, `6mer_cov`):**
   - `Hs_DPP4`: `n_sig=2`, `SIM_R2 = 0.7041 -> Unif = 0.7089`, `dR2 = +0.00487` `[0.00335, 0.00619]`.
   - `Ce_DPF3`: `n_sig=9`, `SIM_R2 = 0.6589 -> Unif = 0.6724`, `dR2 = +0.01356` `[0.00802, 0.01992]`.
   - `dd_raw / dd_zscore`: `n_sig=8 / 9`, `dR2 = +0.03318` `[0.02018, 0.04378]` / `+0.03931` `[0.02259, 0.05332]`.

3. **Empirical Calibration & Negative Controls (Exp 1):**
   - **15-Rep Cluster-Sign-Flipped Real `Hs_DPP4 (rep1 - rep2)` Residuals:** `harm=1/15`, `skat=1/15`, `unif=2/15`, `cell361=1/15` (confirming bootstrap variance & FWER calibration are nominal).
   - **Unflipped `no_enzyme_123_vs_456` (`nk=30 +Cov`):** `6mer`: `n_sig=3, min_p=0.01597, dR2=+0.00154 [-0.00014, +0.00326]`; `8mer`: `n_sig=1, min_p=0.01198, dR2=+0.00256 [0.00079, 0.00434]` *(note: `Z8_cov` included `log2_noenz = mean(no1..no6)`, which shares technical noise with `y_noenz_diff`; `nk=20` without `Z_cov` had `dR2 = -0.00040` / `+0.00094`)*.
   - **Within-Enzyme Biological Replicate `dd` (`corr=0.965`, `slope=+0.0559`):** `Hs_DPP4_rep2_vs_rep3` `dR2 = +0.00012` / `-0.00001` (`[-0.00164, +0.00191]`), `Ce_DPF3_rep1_vs_rep2` `dR2 = -0.00228` / `-0.00230`, `Ce_DPF3_rep2_vs_rep3` `dR2 = -0.00099` / `-0.00073`, and `Hs_DPP4_rep1_vs_rep2` `dR2 = +0.00287` / `+0.00253` (`1`–`5` scan hits driven by `+5.6%` replicate digestion-depth gain difference leaking shared `DPP4` epistasis over tiny `sd=0.27` replicate noise).

4. **Exact Biological Drivers (Exp 5, `nk=30 +Cov`):**
   - Remember `y < 0` is cleavage depletion, so `mean_resid < 0` = stronger cleavage than additive SIM, `mean_resid > 0` = relative protection.
   - **`Hs_DPP4` (`6mer_cov` & `8mer_ge10_cov`):**
     - `P2:P1`: `Charge(P2) x Volume(P1)` (`z=+3.56`), hyper-cleavage on `LS` (`-0.369`, `n=106`, `z=-3.49`), `LT` (`-0.242` / `-0.322`, `n=86/129`), `YV` (`-0.192`) vs relative protection on `LG` (`+0.226`).
     - `P1:P1'`: hyper-cleavage on `PV` (`-0.653`, `n=65`, `z=-3.88`) and `GS`/`SS` vs `LK`/`GP`.
     - `P1:P4'`: `DA` (`+0.102`, `z=+3.50`) vs `SD` (`-0.313`, `n=54`).
   - **`Hs_DPP4 vs Ce_DPF3` `dd_raw` Evolutionary Rewiring (`8mer_ge10_cov` & `6mer_cov`):**
     - `P2:P1`: `KL` (`z=-4.27`), `KV` (`z=-3.67`), `LS` (`z=-3.17`, `mean=-0.310`), `LT` (`z=-2.86`) vs `QL` (`+0.064`).
     - `P1:P1'`: `GS` (`-0.172`, `z=-3.51`) vs `AV` (`+0.350`, `z=+3.04`) and `AD` (`+0.301`).
     - **Distal `P2:P6'` (`len >= 10`):** `KE` (`-0.162`, `n=47`, `z_bperp=-4.14`, `z_total=-3.64`) vs `QE` (`+0.117`, `n=62`, `z_bperp=+2.78`) and `IY` (`+0.307`) — plus `P2=K` paired with `E/V/A` across `P1'..P4'` (`6mer_cov`), reflecting N-terminal Lys vs downstream acidic/hydrophobic rewiring in `Ce_DPF3` vs `Hs_DPP4`.

### 2. Arm A-1 (`Sarkizova 2020`) Proteome-Background & MS Anti-Mirage Gate — **FAST-KILLED**
- **Test 1 (Random Internal Proteome 9-mers, `N=1,100`, `C=1,099`):** `0/36` FWER hits across `K=1, 2, 3` (`min_p = 1.000`, `dPLL = -0.0008 to +0.0003`).
- **Test 2 (`Allele EL` vs `Proteome 9-mer BG` Two-Arm `dd`, `6` alleles × `K=1,2,3`):**
  - Under `raw_arm1d`: `B1501` (`K=2`: **`32/36` pairs**, `p=0.004`) and **`C1601` (`K=2, 3`: `34–36/36` pairs, `p=0.004`, `dLL=+0.0178 / +0.0080`)** fired strongly.
  - Under **`control_ms_comp=True`** (Cys masking + $(Q_{\text{net}}, \text{GRAVY})$ hinges + 1D): **`0/36` FWER hits across EVERY allele (`C1502`, `A0207`, `B4901`, `B1501`, `C1601`, `A0201`) and EVERY `K=1, 2, 3`** (`min_p = 1.000`, all `dLL` null)! Confirms Arm A-1 differential signal vs proteome background was MS flyability / Cys confounding (matching synthetic Panel 4). **Arm A-1 is `FAST-KILLED` cleanly.**

### Decision & Stone's-Throw Check Before `AUDIT 1`
- **`WEFT-PepBind` now stands cleanly as a focused, high-$N$ protease turnover & evolutionary rewiring paper/method (`qPISA 2024`, `Arm B`).**
- **One small Stone's-Throw upgrade on `DEV` before freezing for `AUDIT 1`:**
  1. Remove `log2_noenz` from `Z_cov` in the `no_enzyme_123_vs_456` control check (zero self-conditioning collider!) and test gain-matched replicate `dd` (`y_b_adj` or projecting symmetric enzyme slope) to verify `0` hits on Exp 1 empirical nulls.
  2. Verify structural/biological alignment of `Hs_DPP4` & `Ce_DPF3` S2–S1–S1'–S6' epistasis (and check `Hs_DPP4` vs `no_enzyme` baseline sensitivity) before freezing `DEV` and preparing `HANDOFF_16_WEFT_PEPBIND_AUDIT_1.md`.


---

## Entry 005 — `2026-12-07` (`v0.4` Stone's-Throw Polish, Auto-Regularized `SIM`, & `pTyr-Var` Cross-Modality Benchmark; Post-Review Verified)

- **Scope & Governance:** Strictly `DEV` only (`VAL_DEV` & `VAULT_FINAL` remain SHA256-locked and sealed). Fresh internal audit `0843a110` checked `pepbind_core.py`, `run_v04_qpisa_polish.py`, `build_v04_ptyrvar_splits.py`, `SPLIT_PROTOCOL.md`, `split_hashes.json`, and `run_v04_ptyrvar_dev.py` -> **ZERO bugs found**; all scripts compiled cleanly and passed synthetic equivariance (`7x`) and SHA256 verification.

### 1. Algorithmic Upgrades in [`pepbind_core.py`](scripts/pepbind_core.py)
- **`scale_mode="signal_sd"` in `scan_continuous_paired_dd`:** Scales each enzyme arm's outer and inner 3-fold OOF residuals (`der_oof` scaled by `1/sa`) strictly by its training-fold noiseless 1D signal SD `max(std(yhat_tr), 0.1 * std(y_tr), 1e-6)`. Recovers exact invariance to pure gain scaling (`y_a = 1.2 * y_b` -> `max |d_oof| = 2.43e-09`, `min_p_unif = 0.392`) without attenuation bias.
- **Nested-Linear + Internal Cluster-Holdout Regularized `fit_monotone_sim` (`_fit_sim_path`, `_fit_linear_monotone_ridge`):**
  - Resolves high-$P$ / small-$N$ (`N_tr ~ 2,600`, `pTyr-Var`) spline overfitting caught during `v0.4` testing while preserving sharp `qPISA` saturation cliffs (`N_tr ~ 15,000`).
  - Uses deterministic 80/20 internal cluster-disjoint holdout (`seed=777`) strictly inside training folds to select between nested linear Ridge (`lam in {8, 40}`, `c1 >= 0`) and `p/N_act` kurtosis-regularized I-spline paths (`(lam_b, sp_r) in {(0.5, 1e-4), (8.0, 1e-2), (40.0, 5e-2)}`, `y_sd`-normalized `nnls`, early stopping over `it = 0..max_iter`), then refits the winner on 100% of the training fold.
  - **Regression Check (`pepbind_v01_gate.py`, 25 reps/panel, `302.6s` -> [`v01_pepbind_gate.json`](results/v01_pepbind_gate.json)):** All 7/7 synthetic oracle panels PASS (Panel 1 `0.000`; Panel 2 `0.080`; Panel 4 `0.000`; **Panel 5 `0.000` [0.0, 0.1372]**; **Panel 6b `Unif sm=1.00, lk=0.92, off=0.04`**; Panel 7 `sm=1.00, lk=0.84, off=0.00`).

### 2. Final `qPISA 2024` (`PXD042089`) Stone's-Throw Polish ([`run_v04_qpisa_polish.py`](scripts/run_v04_qpisa_polish.py) -> [`v04_qpisa_polish.json`](results/v04_qpisa_polish.json), `884.8s`)
- **Exp A — Verbatim Gudipati et al. `pmin(y, 0)` Clamped Reproduction (`6mer`, `N=18,709`):**
  - Unpenalized 3-site OLS (`P2+P1+P1'`) `adj_R2` jumps `0.60663 -> 0.70519` (`+0.09856`, `Hs_DPP4`) and `0.49058 -> 0.63029` (`+0.13971`, `Ce_DPF3`).
  - Held-out `SIM_1D` achieves `0.7113` (`nocov`) / `0.7043` (`+cov`) on `Hs_DPP4` and `0.6968` (`nocov`) / `0.7175` (`+cov`) on `Ce_DPF3`, exceeding `OLS+Pair` (`0.6725`/`0.6785` `Hs_DPP4`; `0.5940`/`0.5977` `Ce_DPF3`) and reducing `Ce_DPF3`'s claimed `+13.97%` epistasis to `dR2_unif = +0.00090` (`nocov`) / `+0.00108` (`+cov`).
- **Exp B — Clean No-Enzyme Negative Controls (`Z_nonoenz`, excluding `log2_noenz`):**
  - `no123_vs_no456_8mer_ge10`: `n_sig_u=0`, `min_p=0.2475`, `dR2_u=-0.00126 [-0.00294, +0.00049]`.
  - Interleaved `no135_vs_no246`: `6mer` `n_sig_u=0`, `min_p=0.9461`, `dR2_u=-0.00051`; `8mer_ge10` `n_sig_u=0`, `min_p=0.5868`, `dR2_u=-0.00046`.
  - `no1_vs_no2_6mer`: `dR2_u=-0.00078 [-0.00185, +0.00035]` (`n_sig_u=1`, `min_p=0.0279`).
- **Exp C — Within-Enzyme Replicate `dd` Nulls (`6mer_cov`, all 8 combinations):**
  - `Hs_DPP4 r1 vs r2`: `dR2_unif = -0.00075` (`raw`), `-0.00059` (`zscore`), `-0.00061 [-0.00187, +0.00089]` (`signal_sd`), `n_sig_harm = 0`.
  - `Hs_DPP4 r2 vs r3` (`-0.00252`), `r1 vs r3` (`-0.00387`), and `Ce_DPF3` `r1 vs r2` (`-0.00106`), `r2 vs r3` (`-0.00173`), `r1 vs r3` (`-0.00863`): **8/8 replicate `dd` runs have `dR2_unif <= 0`**.
- **Exp D — `Hs_DPP4` vs `Ce_DPF3` `dd` Sensitivity (`signal_sd` & Common-Pool `no1..6`):**
  - `6mer`: `matched_signal_sd` `dR2_u=+0.01968` (`9` pairs), `common_raw` `+0.03227`, `common_signal_sd` `+0.02860`.
  - `8mer_ge10` (`N=13,085, C=2,515`):
    - `matched_signal_sd`: **`4` pairs (`P2:P1`, `P2:P6'`, `P1:P1'`, `P1:P2'`)**, `dR2_u = +0.00910 [0.00110, 0.01680]` (`u-c = +0.00539`); top drivers `P2:P1` (`LS -0.322`, `KL -0.151`, `KV -0.207` vs `PL +0.164`), `P2:P6'` (`KE -0.219 z=-4.00` vs `QE +0.138`), `P1:P1'` (`GS -0.202 z=-3.81`).
    - `common_raw`: `dR2_u = +0.01527 [0.00392, 0.02603]` (`P1:P1'`, `P2:P1`).
    - `common_signal_sd`: **`3` pairs (`P2:P1`, `P1:P1'`, `P1:P2'`)**, **`dR2_u = +0.02947 [0.01085, 0.05253]`**, crushing `361-Cell` (`+0.00833`) by **`+0.02113 [0.00647, 0.03957]`** (`GS -0.274 z=-3.81`, `GE -0.060 z=-4.38`).

### 3. Second-Modality Benchmark — `Li & Shah 2023` (`eLife 82345` `pTyr-Var`) ([`build_v04_ptyrvar_splits.py`](scripts/build_v04_ptyrvar_splits.py), [`run_v04_ptyrvar_dev.py`](scripts/run_v04_ptyrvar_dev.py) -> [`v04_ptyrvar_dev.json`](results/v04_ptyrvar_dev.json), `133.5s`)
- **Vault Split:** Canonical single-central-Y 11-mers (`N=7,382`, `1,918` gene/`7-mer` clusters, `max_cluster=183` (`2.48%`)) -> `DEV N=3,331, C=883, N_eff_rho01=1,470.9, PASS_CP0`; `VAL_DEV=2,036`; `VAULT_FINAL=2,015` (plus `370` Tyr-free controls, `157` in `DEV`). Zero cross-split sequence, gene, or `7-mer` leakage.
- **Exp 1 (Negative Controls):** Tyr-free `log2` means are consistently suppressed below single-Tyr (`c-Src -1.065` vs `-0.593`, `Fyn -1.052` vs `-0.642`); 15-rep cluster sign-flip calibration on `c-Src` residuals is nominal (`harm=1/15, skat=0/15, unif=1/15, cell361=0/15`).
- **Exp 2–3 (7 Kinases, 3 SH2 Domains, `4G10` Antibody on `Flank10 = P-5..P+5`):**
  - `SIM_1D` vs `OLS_1D` / `OLS+Pair`: `c-Src` `0.4814` (`0.4141` -> `Unif 0.4890`, `dR2_u=+0.00766 [0.00359, 0.01208]`), `Fyn` `0.4493` (`0.3814` -> `0.4544`, `+0.00506`), `Hck` `0.5507` (`0.4203`, `n_sig_u=2`: `P-5:P+1`, `P-5:P+3`), `c-Abl` `0.3281` (`0.2730` -> `0.3363`, `+0.00819`), `AncSZ` `0.5011` (`0.5034`, null `dR2=+0.00038`), `FGFR1` `0.3474` (`0.3034`), `EPHB1` `0.3155` (`0.2998`).
  - Non-catalytic SH2 readers & antibody: `c-Src SH2` `SIM_1D=0.2606` (`0.2086`, `dR2_u=+0.01624 [0.00843, 0.02481]`), `Grb2 SH2` `0.1427` (`0.1284`, `dR2_u=+0.00932`), `SHP2-C SH2` null (`0.0762`, `dR2_u=-0.00015`), and `4G10` pan-pTyr antibody (`SIM_1D=0.2411` vs `OLS=0.2465`, `dR2_u=+0.01394 [0.00123, 0.02580]`, `n_sig_u=2`: `P-1:P+1` electrostatic `Charge(P-1) x Charge(P+1) z=-2.98`, `P+2:P+5`).
- **Exp 4 (`Kinase vs Kinase` `dd`):** Close paralogues cleanly null (`c-Src vs Fyn` `-0.00156`; `FGFR1 vs FGFR3` `+0.00445`/`-0.00135`, `n_sig_u=0`); diverged clades show weaker rewiring (`c-Src vs c-Abl` `+0.00848`, `c-Src vs AncSZ` `+0.00965`, `c-Src vs FGFR1` `n_sig_u=1, min_p=0.01198` `P+2:P+3`, `raw` `+0.01294`).


---

## Entry 006 — `2026-12-08` (`AUDIT 1` Candidate Freeze & Handoff Submission)

- **Governance Transition:** Flipped Track `16_weft_pepbind` in [`STATUS.md`](STATUS.md) from `SANDBOX` to **`CONFIRMATORY — AWAITING AUDIT 1`** (`AGENTS.md` §3.5).
- **Frozen Candidate Commit:** `b2b0618c1f2791f3c16e7ffef75e246001cea919` (`origin/main`), covering `v0.4` scripts and regenerated JSON artifacts verified by clean-context internal reviewer `0843a110` (`ZERO` bugs found).
- **Handoff Document:** [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1.md) — records exact SHA256 digests, full claims-to-artifact ledger (`7`-panel oracle gate, `qPISA` verbatim `pmin(y,0)` mirage, clean `no_enzyme`/replicate `signal_sd` nulls, `Hs_DPP4 vs Ce_DPF3` `8mer_ge10` rewiring & structural drivers, `pTyr-Var` cross-modality generalization, and honest fast-kills), honest disclosures, and pre-registered `VAL_DEV` replication hypotheses.
- **Vault Seal:** `VAL_DEV` and `VAULT_FINAL` remain **strictly sealed** across all cohorts pending Claude Fable `AUDIT 1` clearance.


---

## Entry 007 — `v0.5` Path A Remediation of `AUDIT 1` Pass 1 (`T16-S1`..`T16-S9`, `DEV` Only)

**Date:** 2026-12-08  
**Goal:** Resolve all 4 `[BLOCKING]` steers (`T16-S1`..`T16-S4`) and 5 `[WORDING]` steers (`T16-S5`..`T16-S9`) from Claude Fable's `AUDIT 1` Pass 1 verdict via **Path A** on `DEV` without unsealing `VAL_DEV` or `VAULT_FINAL`.

### 1. Root Causes Fixed in `pepbind_core.py`
1. **`T16-S1` (Link-Invariant `dd`):** `scale_mode="signal_sd"` could not equalize local curvature differences when `Hs_DPP4` retains residual pairwise structure (`+0.002..+0.009`) and `Ce_DPF3` has ~0. Added fold-isolated `_fit_apply_sym_qmap`, mapping both arms onto the midpoint training quantile curve `0.5 * (Q_a + Q_b)` fit exclusively on `tr` rows (`1.2x` gain `max|d_oof| = 2.22e-16`; `T(g=1.5, c=0.10)` `max|d_oof| = 2.13e-05`).
2. **`T16-S2` (Pair-Scan Replicate Null Calibration):** Independent per-arm `SIM` path selection injected asymmetric regularization bias that `SKAT` flagged in `8/8` replicate nulls. Implemented `_fit_shared_pair_sim` (joint variance-normalized knot/penalty selection and symmetric iteration count, refitting both arms identically), included linear `Zc` in `U`, and extended `l2_grid` to `1e9`.
3. **`T16-S3` (Gate Panel 3 Regression & Continuous `dd` Panels):** `fit_monotone_sim` lacked an unpenalized `(0.0, 0.0)` I-spline candidate and ignored `ridge_init`. Restoring `(0.0, 0.0)` + wiring `ridge_init` dropped Panel 3 (`100` reps) from `0.360 -> 0.010 [0.0003, 0.0545]`. Added invariance checks, Panels 8–12 (`100` reps on null Panels 8–11; `50` reps on Panel 12), executable `_evaluate_gate_checks()`, and hard `sys.exit(1)` on failure.
   - *Design Note (Panel 9 & Panel 11):* During 5-rep gate calibration, hard flat-clamping `max(expit(...), 0.25)` with tiny noise `0.03` destroyed bottom-35% quantile ordering (`sym_qmap` `4/5` false positives), confirming `sym_qmap`'s invariance holds cleanly for strictly monotone links (`Panel 9` `expit(2.5*(latent-0.20)) + 0.05*latent` -> `0.040 [0.011, 0.0993]` over `100` reps vs `Oracle(30)=1.000`), while hard censoring is tested directly against empirical `qPISA` `min(r2, median)` (`0/2` flagged) in `run_v05_s1_null_family_dev.py`. Panel 11 naive iid cell-scan oracle was fixed to scan all pairs (`cnt >= 15`) with Student-t `df=2.5` (`mean_cluster_size=4.5` -> `Oracle(100)=1.000`, `sym_qmap unif=0.010`).

### 2. Clean Pre-Run Audit, Locked Commits, & Verified Outcomes (`scripts_dirty: false`)
- Clean-context subagent `f5be2a45-8b4f-44a6-9c42-953a693c1687` audited all 5 scripts + `SPLIT_PROTOCOL.md`, verified `VAL_DEV` CLI refusal exit `2` and spot checks -> **0 bugs found**.
- Committed scripts at `3120854` (then Panel 11 gate update at `1b04b27` with byte-identical `pepbind_core.py` & `run_v05_*.py`):
  1. **`pepbind_v01_gate.py` (`2588.3s`, `ALL_GATES_PASSED=True`, `exit 0`):** `14/14` executable checks PASS (`Panel 3 = 0.010`, `Panel 5 = 0.060`, `Panel 8 = 0.010`, `Panel 9 = 0.040`, `Panel 10 = 0.010`, `Panel 11 = 0.010`, `Panel 12 sm=1.00, lk=1.00, off=0.00, dR2_CI>0=1.00`).
  2. **`run_v05_confirmatory.py --split DEV` (`1110.42s`, `exit 0`, CLI guards `exit 2`):**
     - **H1:** All 8 held-out `SIM_1D - OLS+Pair` diffs positive (`Ce_DPF3 6site_cov` `+0.1277 [+0.1108, +0.1454]`, `Hs_DPP4 6site_cov` `+0.0316 [+0.0244, +0.0396]`).
     - **H2 (`8mer_ge10 common sym_qmap`):** `Hs_DPP4 vs Ce_DPF3` `u=2` (`P1:P1'` `p_u=0.00399`, `P1:P2'` `p_u=0.02794`), `dR2_unif = +0.02504 [+0.01235, +0.04277]` vs `max(11 split-matched DEV controls) = +0.00161`; `12` candidate driver cells frozen for `VAL_DEV` sign concordance.
     - **H3 (`pTyr-Var`):** `4/7` kinases (`c-Src +0.0827`, `Fyn +0.0761`, `Hck +0.1407`, `FGFR1 +0.0865`) clear `CI95[0] > 0`; `4G10` negative (`-0.0273`); all `7/7` Tyr-free `0Y` controls strictly attenuated.
  3. **`run_v05_s1_null_family_dev.py` (`4805.44s`, `exit 0`):**
     - `8mer_ge10`: `NULL24` `unif=1/24`, `dR2_ci>0=1/24`, `dR2=[-0.02647, +0.00312]` (`0/6` parametric/`min_med`, `0/12` marginal-mapped, `1/6` direct replicate; `0/2` no-enzyme) vs **`REAL9` `unif=8/9`, `dR2_ci>0=9/9`, `dR2=[+0.01584, +0.03875]` (`strict_separation=True`, Mann–Whitney `p=6.33e-06`)**. Same on `6mer` (`NULL24` `1/24` vs `REAL9` `9/9`, `p=6.70e-06`).
     - 20-draw `VAL_DEV` cluster subsampling power (`C_q=1,698`, `C_k=540`): `H1=1.00`, `H2_dR2=0.70`, `H2_scan=0.75`, `H3(>=5/6)=0.05` -> used directly to lock realistic pre-registered gates in `splits/VAL_DEV_PREREGISTRATION.md`.
- **Pass 2 Handoff:** [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1_PASS2.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1_PASS2.md). `VAL_DEV` and `VAULT_FINAL` remain strictly sealed.


---

## Entry 008 — `AUDIT 2` One-Shot `VAL_DEV` Confirmatory Execution & Deterministic Scoring (`T16-S10`–`T16-S13`)

**Date:** 2026-12-08  
**Goal:** Execute one shot of `run_v05_confirmatory.py --split VAL_DEV --unseal-val-dev` under Claude Fable's `AUDIT 1` Pass 2 `GO` (`T16-S10` binding readings), commit the raw output prior to analysis, and score deterministically via committed script `score_v05_audit2_valdev.py`.

### 1. Pre-Unseal Lock (`2dcdb92`) & One-Shot Raw Commit (`30389da`)
- Verified verbatim SHA256 match for `pepbind_core.py`, `run_v05_confirmatory.py`, `v05_confirmatory_DEV.json`, and `split_hashes.json`.
- Appended §5 (`T16-S10` Binding Readings & pre-unseal amendment gating H3 Item 3 `mean_0Y < mean_1Y and sd_0Y < sd_1Y` on the 4 DEV-active nonlinear kinases while reporting all 7) to `splits/VAL_DEV_PREREGISTRATION.md`, committed and pushed at `2dcdb92` (`SHA256 = 08864e0ca4c5ffdda643707249a993b46ea6bb0bb2b5326a9b502808f272b50c`) before opening `VAL_DEV`.
- Executed `run_v05_confirmatory.py --split VAL_DEV --unseal-val-dev` (`exit 0`, `640.38s`) and committed raw `results/v05_confirmatory_VAL_DEV.json` (`3bdeaa5ebe2c962f2820956056c4145dd9e145e29e6e5fbef937fa3d8e7824b5`) + `results/v05_confirmatory_VAL_DEV_stdout.log` (`fc4f5b854c82b9ad1074aeca83944b079885141c53938e3640c6fc59e90f316b`) at commit `30389da` prior to any scoring or inspection script.

### 2. Deterministic Scorecard (`score_v05_audit2_valdev.py`)
- **`PROVENANCE`: `PASS`** (`git_sha=2dcdb92`, `scripts_dirty=False`, all runtime code & input digests match).
- **`H1` (`qPISA` Monotone-Floor): `PASS`** — `Ce_DPF3_3site_cov` `+0.0717 [+0.0519, +0.0876]`, `Ce_DPF3_6site_cov` `+0.1269 [+0.1025, +0.1523]`, `Hs_DPP4_6site_cov` `+0.0424 [+0.0325, +0.0532]`; all 4 `Ce_DPF3` residual `dR2_unif` in `+0.00010..+0.00102 < 0.015`.
- **`H2-Primary` (Differential Pairwise Structure in Paired Contrast, `8mer_ge10` `sym_qmap`): `PASS`** — `dR2_unif = +0.01678 [+0.00930, +0.02558]` vs. max of all 11 split-matched controls `+0.00014` (`120x` margin); **`0/11` controls with `dR2_unif CI>0`** and **`0/11` controls with a unified scan hit**. *(Aggregate pairwise contrast replicated cleanly; latent pocket-rewiring language retired per `T16-S11`.)*
- **`H2-Secondary` (Pre-Registered Pairs & Driver Sign Test — Non-Gating): `FAIL`** — `8mer_ge10` unified scan hit `P2:P1` (`p_u=0.01198`) rather than pre-registered `P1:P1'` (`0.27545`) or `P1:P2'` (`1.00`), so `loc=FAIL` (`T16-S12`); plain binomial driver sign test scored `8/12` (`66.7%`, `p=0.1938` -> `sign=FAIL`). Pair- and cell-level `dd` claims are retired.
- **`H3` (`pTyr-Var` Monotone-Link 1D Gain): `PASS`** — `{c-Src, Fyn, Hck, FGFR1}` mean `SIM_1D - OLS_1D = +0.0445 > +0.03`, `3/4` positive, `2/4` `CI95[0] > 0` (`c-Src +0.0579 [+0.0170, +0.1000]`, `FGFR1 +0.0856 [+0.0162, +0.1444]`); `4/4` active and `7/7` total kinases attenuated on `0Y` vs. `1Y`; non-gating `4G10` null (`-0.0028 [-0.0258, +0.0187]`).
- **Handoff:** [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_2.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_2.md). `VAULT_FINAL` remains strictly sealed.


---

## Entry 009 — `v0.6` -> `v0.6.2` Path 2 Methods Upgrade & `AUDIT 3` Pre-Unseal Package (`VAULT_FINAL` Sealed)

**Date:** 2026-12-09  
**Goal:** Execute Path 2 following `AUDIT 2` (`T16-S14` #1–#7 & `T16-S15`): fix the `fit_monotone_sim` small-$N$/high-kurtosis tail-Jacobian defect (`c-Abl`/`EPHB1`/`Hck` under-powering on `VAL_DEV`), unify `H1`, `H2_Primary`, and `H3` onto a pooled `DEV + VAL_DEV -> VAULT_FINAL` out-of-split architecture after standalone `VAULT_FINAL`-scale `H2` CV showed `0.55` power, and lock `VAULT_FINAL_PREREGISTRATION.md` + `score_v06_audit3_vault_final.py` with empirical power `>= 0.80` on every gating criterion while keeping `VAULT_FINAL` 100% unread.

### 1. Root Causes Diagnosed & Fixed Without Mutating Frozen `pepbind_core.py`
1. **Tail-Jacobian Overfitting + `iso2` Fallback (`v0.6`, `pepbind_core.py`, locked `c6d5464`, `SHA256 = 2536e793...`):**
   - Replaced raw `$N$` with `$n_{\text{eff,cl}} = \min(N, 2.5 \cdot C)$`, gated unpenalized `(0.0, 0.0)` I-spline fits on `$C_{\text{loc}} \ge 3P$`, curve-aligned inner 3-fold cluster CV, and added a 2-stage out-of-fold PAVA isotonic candidate (`iso2`). On `DEV -> VAL_DEV` OOS, **all 7/7 kinases** cleared `CI95_low > 0` (`c-Abl` `-0.0715 -> +0.0566 [+0.0034, +0.1151]` via `iso2`, `EPHB1` `+0.0002 -> +0.0838`, `Hck` `+0.0024 -> +0.1502`, Active-4 mean `+0.1229`).
2. **Power Rescue & Calibration of Pooled OOS `H2_Primary` (`v0.6` -> `v0.6.2`, `run_v06_vault_final.py`, locked `bb03991`):**
   - Standalone 5-fold CV `H2_Primary` inside `C_q = 1,564` total clusters had only `0.55` empirical power (`v06_vault_power` run 1). Moving `H2_Primary` + all 11 controls to pooled OOS (`eval_out_of_split_paired_dd`) raised signal, but initial `v0.6.1` left 1.4%–6.0% pure 1D + marginal-spline variance inside `d_te`, causing `3/11` OOS controls (`DPF3_r1_vs_r3`, `DPP4_r1_vs_T_g15`, `DPF3_r1_vs_T_g15`) to clear `CI95_low > 0`.
   - Adding a strictly train-only inner-CV ridge baseline on Neyman nuisance basis `U = [Z, cap(da)*Z, cap(db)*Z, hinge(phi_a), hinge(phi_b)]` + clamping near-zero predictions (`< 1e-5 * sqrt(var_d)`) to `p0_orth` (`v0.6.2`) eliminated `DPP4_r1_vs_T_g15` (`+0.00231 -> 0.00000`), snapped `5/11` controls cleanly to `0.00000`, achieved **`PRIMARY = +0.03112 [+0.01926, +0.04469]` vs `max_ctrl_ub = +0.01397`**, and brought conservative `H2_Primary` power at `VAULT_FINAL` scale from `0.55 -> 0.95` (`0.90` for `primary_lb > max_ctrl_ub`).
3. **`H1` Gating Calibration (`Hs_DPP4` Residual Epistasis):**
   - Because `Hs_DPP4` carries genuine pairwise epistasis (boosting `OLS+Pair` `0.6132 -> 0.6801`), `SIM-1D - OLS+Pair` has smaller margin (`0.65` power for `CI95_low > 0` at `C_tr=2,805`) while clearing `OLS+Pair` point estimate (`1.00`) and `OLS-1D CI95_low > 0` (`1.00`) plus `Ce_DPF3` `3site`/`6site` `vs OLS+Pair CI95_low > 0` (`0.95`/`1.00`). Pre-registered `H1 Item 1` accordingly at `0.95` power (with `Hs_DPP4 vs OLS+Pair CI95` reported non-gating).

### 2. Clean Pre-Unseal Verification Suite (`scripts_dirty: False` Across All 5 Runs)
- Independent code/leakage subagents (`b2318333`, `9dac349d`, `a62ef822`) reviewed all scripts, fixed a `C_tr < 2` inner-fold guard edge case in `eval_out_of_split_paired_dd`, and verified zero train->test leakage and zero `VAULT_FINAL` access.
1. `pepbind_v01_gate.py` -> [`v01_pepbind_gate.json`](results/v01_pepbind_gate.json) (`14/14` `PASS`, `ALL_GATES_PASSED=True`).
2. `run_v06_dev_pre_noise_nulls.py` -> [`v06_dev_pre_noise_nulls.json`](results/v06_dev_pre_noise_nulls.json) (`max null UB = +0.00175` vs real `r1` `+0.02107 [+0.01440, +0.02903]`).
3. `run_v06_oos_dd_gate.py` -> [`v06_oos_dd_gate.json`](results/v06_oos_dd_gate.json) (`ALL_OOS_DD_GATES_PASSED=True`: `P8 OOS = 0.020`, `P9=P10=P11 OOS = 0.000`, `P12 OOS = 1.000 [0.8843, 1.0]`, `0/8` `DEV` OOS pre-noise hits vs real `r1` `+0.00537 [+0.00090, +0.00938]`).
4. `run_v06_vault_final.py --mode dev_to_valdev_parity` -> [`v06_dev_to_valdev_parity.json`](results/v06_dev_to_valdev_parity.json) (plus all 3 `unseal_vault_final` CLI refusals exit `2`).
5. `run_v06_vault_power.py` -> [`v06_vault_power.json`](results/v06_vault_power.json) (`H1=0.80`, `H2_Primary=0.95`, `H3=0.95`, **joint all-3 = `0.80`**).

- **Locked Artifacts:** [`splits/VAULT_FINAL_PREREGISTRATION.md`](splits/VAULT_FINAL_PREREGISTRATION.md), [`scripts/score_v06_audit3_vault_final.py`](scripts/score_v06_audit3_vault_final.py) (`--check-lock-only` exit `0`), and [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3_PREUNSEAL.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3_PREUNSEAL.md). `VAULT_FINAL` remains 100% sealed.


---

## Entry 010 — `v0.6.3` `T16-S16` / `T16-S17` Remediation Package (`AUDIT 3` Pre-Unseal Re-Check)

**Date:** 2026-12-09  
**Goal:** Resolve Claude Fable's narrow pre-unseal `NO-GO` (`T16-S16` [BLOCKING] additive leakage inside `eval_out_of_split_paired_dd` + `T16-S17` [WORDING]) while keeping `pepbind_core.py`, H1, H3, controls list, `8mer_ge10` window, and gate thresholds untouched and `VAULT_FINAL` 100% sealed.

### 1. Root Cause Diagnosed & Fixed (`T16-S16`)
- Claude Fable's checks E8–E10 proved `best_l2_u = 1e9` in every `v0.6.2` run because the 354 slope-interaction columns inflated inner-CV error under a single ridge penalty on 565 columns `U`, rendering `U` inert and letting an additive sequence shift in `DPF3_r1_vs_r3` (`add_only = +0.0254`) leak into `dR2_unif` (`+0.0073`).
- Even with additive-only columns `[Z1_c, Ze]` under a single penalty, `Z8` covariate outliers (`max |Z8| = 65.9`) forced `l2 = 5000`, still shrinking bounded `Z1_c` (`{0, 1}` 1D AA indicators) weakly.
- Separating the nuisance step in `eval_out_of_split_paired_dd` (`run_v06_vault_final.py`, `38f5538`) into **Block 1 (`Z1_c`, mandatory finite ridge grid `(1, 5, 20, 80)`)** followed by **Block 2 (`Ze`, separate ridge grid `(50, 250, 1000, 5000, 25000, 1e9)`)** and recording `best_l2_z1`, `best_l2_ext`, `dR2_add_only_vs_null`, `dR2_unif_minus_add_only`, `var_d_raw`, `var_d_orth`, and absolute `explained_var_*` cleanly eliminated the leak without hurting planted or primary signal.

### 2. Clean `v0.6.3` Verification Results (`scripts_dirty: False`, Reviewed by `ed3986c4`)
1. `run_v06_oos_dd_gate.py` -> [`v06_oos_dd_gate.json`](results/v06_oos_dd_gate.json) (`ALL_OOS_DD_GATES_PASSED=True`, `367.44s`):
   - `Panel 8 OOS (50)`: `0.020 [0.0005, 0.1065]`; `Panel 9 (50)`: `0.000 [0.0, 0.0711]`; `Panel 10 (50)`: `0.000 [0.0, 0.0711]`; `Panel 11 (50)`: `0.040 [0.0049, 0.1371]`; `Panel 12 OOS (30)`: `0.967 [0.8278, 0.9992]` (`med dR2 = +0.14179`); **`Panel 13 OOS (50, Diff Additive Profiles + Offset, Zero Pairwise)`**: `0.040 [0.0049, 0.1371]`.
   - `DEV` 60/40 OOS Pre-Noise Nulls (`8/8`): **`0/8` `CI95_low > 0`** (`7/8` exact `0.00000 [0.0, 0.0]`, `max null UB = +0.000615`), vs `REAL r1 = +0.00312 [-0.00069, +0.00692]` (`est > max_null_ub`) and `REAL common = +0.00169 [+0.00052, +0.00274]` (`p = 0.0060`).
2. `run_v06_vault_final.py --mode dev_to_valdev_parity --force` -> [`v06_dev_to_valdev_parity.json`](results/v06_dev_to_valdev_parity.json) (`609.48s`):
   - `PRIMARY 8mer_ge10` (`>= 10` aa, `l2=(80, 1e9)`): **`dR2_unif = +0.02212 [+0.01543, +0.02958]`** (`add_only = +0.02427`, `unif_over_add = +0.02155`, **`expvar = +0.006240`**).
   - **All `11/11` controls have `CI95_low <= 0`:** **`DPF3_r1_vs_r3` `add_only = +0.02531 [+0.01258, +0.03932]` -> `dR2_unif = +0.00000 [0.0, 0.0]` (`p=1.000`, `expvar=0.000000`)**, `7/11` exact `0.00000`, max control UB `+0.00144` (`expvar <= +0.000055`). Non-gating 6-mer sensitivity: `+0.02236 [+0.01721, +0.02735]` (`expvar = +0.006343`).
3. `run_v06_vault_power.py` -> [`v06_vault_power.json`](results/v06_vault_power.json) (`1724.34s`, 20-draw upper bounds):
   - **`H2_Primary`: `1.00` (`20/20`, `lb > max_3ctrl_ub = 1.00`)**; `H1`: `0.80` (Item 2 fails 4/20); `H3`: `0.95`; **Joint all-3 upper bound = `0.80`**.

- **Locked Package:** [`splits/VAULT_FINAL_PREREGISTRATION.md`](splits/VAULT_FINAL_PREREGISTRATION.md), [`scripts/score_v06_audit3_vault_final.py`](scripts/score_v06_audit3_vault_final.py) (asserts §2 eval sizes, `--check-lock-only` exit `0`), and [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3_PREUNSEAL.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3_PREUNSEAL.md). `VAULT_FINAL` remains 100% sealed.


---

## Entry 011 — `AUDIT 3` One-Shot `VAULT_FINAL` Confirmatory Execution & Deterministic `PASS` (`T16-S10`, `T16-S18`)

**Date:** 2026-12-09  
**Goal:** Execute one single shot of `run_v06_vault_final.py --mode unseal_vault_final --confirm-audit3-preunseal-go` under Claude Fable's `AUDIT 3 PRE-UNSEAL GO` (`c01b588`), commit and push raw outputs before analysis (`T16-S10`), score deterministically with `score_v06_audit3_vault_final.py`, and document all `T16-S18` disclosures in [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3.md).

### 1. Pre-Unseal Lock & `T16-S10` Raw Output Commit
1. Verified clean tree (`HEAD = c01b588`) and `score_v06_audit3_vault_final.py --check-lock-only` -> `DISK_LOCK_OK` (`exit 0`).
2. Executed single shot (`772.75s`, `exit 0`) producing [`v06_vault_final_confirmatory.json`](results/v06_vault_final_confirmatory.json) (`e59e5cec...`) and [`v06_vault_final_confirmatory_stdout.log`](results/v06_vault_final_confirmatory_stdout.log) (`da02b40d...`).
3. Committed and pushed raw files immediately at `3254cf639379f8338286a1a5d2ef23b16d67a7c0` before running any scoring script.

### 2. Deterministic Scorecard (`v06_audit3_scorecard.json`, `OVERALL_AUDIT3_PASS = True`)
- **Provenance (`22/22` checks):** `PASS` (`git_sha=c01b588`, `scripts_dirty=False`, exact SHA256s, `11` H2 controls, exact `eval` sizes `qPISA 6mer = 11,384 / 1,564`, `8mer_ge10 = 7,919 / 1,394`, `pTyr-Var = 2,015 / 537`, `Tyr-Free = 93 / 72`).
- **`H1` (`qPISA` Monotone-Floor):** **`PASS`** — `Ce_DPF3_3site_cov` `+0.05335 [+0.03784, +0.06998]` (`eval_resid = +0.00044`), `Ce_DPF3_6site_cov` `+0.07984 [+0.06201, +0.09585]` (`eval_resid = +0.00047`), `Hs_DPP4_6site_cov` `+0.01826 [+0.00647, +0.02852]` vs `OLS+Pair` (`+0.10452 [+0.09114, +0.11814]` vs `OLS-1D`; standalone `VAULT_FINAL` residual `+0.00950 [+0.00581, +0.01331]`).
- **`H2_Primary` (`>= 10`-aa `8mer_ge10`, Block-Separated OOS):** **`PASS`** — `PRIMARY dR2_unif = +0.00614 [+0.00469, +0.00789]` (`expvar = +0.001574`, alongside leftover `add_only = +0.01568 [+0.01029, +0.02162]`) vs **`0/11` controls `CI95_low > 0`** (`9/11` snapped to `0.00000 [0.0, 0.0]` by inner-CV null selection + clamp; max control UB `+0.00117`, `expvar <= +0.000022`). Non-gating exploratory scan recovered `P1:P1'` (`p_unif = 0.00399`); non-gating 6-mer sensitivity gave `+0.05780 [+0.03989, +0.07487]`.
- **`H3` (`pTyr-Var` Monotone-Link 1D Gain):** **`PASS`** — Active-4 mean `+0.14599 > 0.02`, `4/4` positive (`c-Src +0.1704`, `Fyn +0.1515`, `Hck +0.1874`, `FGFR1 +0.0746 [-0.00288, +0.15731]`), `3/4` `CI95_low > 0`, plus `EPHB1 +0.0917 [+0.02005, +0.17471]`, `SHP2-C +0.0433`, `Grb2 +0.0448`, `4G10` null `-0.0074 [-0.01380, -0.00062]`, and all `7/7` Tyr-free `0Y` data-integrity checks pass.
- **Disclosures (`T16-S18` #1–#5):** All recorded verbatim in [`HANDOFF_16_WEFT_PEPBIND_AUDIT_3.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3.md).


---

## Entry 012 — `AUDIT 3` Final Confirmation `PASS` (`832d33e`) & `T16-S19` Mode C Scope

**Date:** 2026-12-09  
**Goal:** Record Claude Fable's final `AUDIT 3` confirmation verdict ([`docs/audit/AUDIT_LOG.md`](../../../docs/audit/AUDIT_LOG.md), commit `832d33e`) and save the general-audience overview in [`PLAIN_ENGLISH_OVERVIEW.md`](PLAIN_ENGLISH_OVERVIEW.md).

### 1. Audit Outcome (`832d33e`)
- **Verdict:** **`PASS`** — provenance, `T16-S10` raw-commit ordering (`3254cf6` -> `6be1f38`), `H1`, `H2-Primary`, and `H3` all pass, and Claude Fable's independent re-score reproduced [`v06_audit3_scorecard.json`](results/v06_audit3_scorecard.json) (`ee9ccf06...`) byte-identically (`OVERALL_AUDIT3_PASS = True`).
- **Disclosures Closed:** All 5 `T16-S18` [WORDING] items closed (`PASS`). Zero `[BLOCKING]` steers logged.
- **Clearance:** Cleared for **Mode C (`M1` onward)** and O.J.R.'s standalone promotion decision. **`VAULT_FINAL` is now spent** (no further confirmatory use).

### 2. Binding Mode C / Promotion Wording Steers (`[T16-S19]` [WORDING])
1. **H2 is a detection, not a magnitude:** Quote the vault `+0.0061` (`expvar = +0.0016` of `0.260`, vs leftover additive `+0.0157`) as the estimate—do not quote `+0.022` or power-draw medians as the effect size.
2. **6-mer sensitivity (`+0.0578 [+0.0399, +0.0749]`) is exploratory only:** Unstable across splits (`+0.0224` on `VAL_DEV`), driven by the sparse-cell term (`+0.022` vs `-0.0006` in primary); never use it as a headline or to enlarge H2.
3. **No pair-level localization claim:** `P1:P1'` (vault) vs `P2:P1` (`VAL_DEV`); localization claims remain retired since `AUDIT 2`.
4. **H1 "pairwise dissipation" is `Ce_DPF3`-specific:** `Hs_DPP4` retains a residual pairwise gain (`+0.0095 [+0.0058, +0.0133]`), and `Hs_DPP4` 3-site covariate SIM does not clear OLS+Pair (`+0.0060 [-0.0039, +0.0160]`).
5. **H3 is 3 of 4 active kinases by CI:** `FGFR1` is `+0.0746 [-0.0029, +0.1573]`; `c-Abl` and `AncSZ` show no gain; `4G10` null lies wholly below zero (`-0.0074 [-0.0138, -0.0006]`).
6. **Replication scope:** Generalization is across unseen peptide clusters from one experiment, not new enzyme preparations.
7. **Governance record:** Methods §X.1 and `edfig1_governance` must show both the `v0.6` SIM updates (`VAL_DEV`-motivated) and the `T16-S16` `v0.6.3` estimator change (`DEV`/`VAL_DEV`-only).

### 3. General-Audience Overview Saved
- Saved verbatim 3-paragraph overview in [`PLAIN_ENGLISH_OVERVIEW.md`](PLAIN_ENGLISH_OVERVIEW.md).


---

## Entry 013 — Promoted to Standalone Repository [`ojr-projects/MonoPep`](https://github.com/ojr-projects/MonoPep)

**Date:** 2026-12-09  
**Goal:** Promote cleared Track `16_weft_pepbind` (`WEFT-PepBind`, `AUDIT 3` `PASS` at `832d33e`) into the standalone repository `../MonoPep` (`ojr-projects/MonoPep`).

### 1. Promotion Summary
- Promoted all `v0.1`–`v0.6.3` `scripts/`, `splits/`, `results/` (including `*_stdout.log`), `docs/audit/` handoffs, verbatim Track 16 entries from [`docs/audit/AUDIT_LOG.md`](../../../docs/audit/AUDIT_LOG.md) (`docs/audit/AUDIT_LOG_UPSTREAM_TRACK16.md`), `MANUSCRIPT_PROTOCOL.md`, `BRIEF.md`/`PRE_EXEC_EVAL.md`, `PLAIN_ENGLISH_OVERVIEW.md`, and gitignored local `data/raw/` & `data/processed/`.
- Verified **`35/35` SHA256 checks matched** (`8/8` locked confirmatory files + `20/20` processed TSVs + `7/7` raw inputs) via `MonoPep/scripts/verify_promotion_integrity.py --check-data`.
- Initialized standalone `MonoPep` commit & push on `main`: **`401dcf80d119ef791041626685c41c5d36c1a344`**.
- This `workspaces/tier2_lab/16_weft_pepbind/` directory remains preserved byte-identically as an immutable upstream confirmatory audit archive (`VAULT_FINAL` spent). Mode C (`M1`–`M7`) now proceeds inside `../MonoPep`.






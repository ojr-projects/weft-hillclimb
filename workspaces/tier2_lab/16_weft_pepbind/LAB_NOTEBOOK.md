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

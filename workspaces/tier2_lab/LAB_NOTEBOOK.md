# Lab Notebook — `tier2_lab` (Chat 4 Tier-2 Experimentalist)

> **Exclusive log for Chat 4 (`workspaces/tier2_lab/`).** Sibling Tier-1 chats may read this freely; only Chat 4 writes here.
> Tag every entry by sub-track (`[04_weft_scalefree]`, `[05_weft_ribo]`, `[06_weft_protdd]`, `[07_weft_radon]`, `[08_weft_spacer]`), record exact 48h gate outcomes (`PROMOTE` vs. `DROP`), fresh internal code-review fixes, and cross-track insights (e.g., if `04_weft_scalefree` unlocks monotone-link calibration for `06_weft_protdd`!).

---

## Entry 000 — 2026-12-04 — Tier-2 Lab Initialized
- All 5 Tier-2/3 subdirectories (`scripts/`, `results/`, `splits/`) created and isolated from the 3 concurrent Tier-1 chats.
- Recommended first 48h toy gates: **`04_weft_scalefree`** (10-distortion null + Arm-1B zeroing) and **`06_weft_protdd`** (4-gate sigmoid/censoring + `Makowski`/`CR9114` `dd` smoke).

---

## Entry 001 — 2026-12-04 — `[04_weft_scalefree]` `v0.1` — 48h Kill Gate PASSED (`PROMOTE -> SANDBOX`)

- **Hypothesis & Core Mathematical Construction:**
  - Proved closure identity $\mathcal{M}_{\text{add}}(4 \times 4) = \bigcup_{\pi \in \mathcal{A}^{\text{strict}}_{4\times 4}} \mathcal{C}_\pi$ (all weak additive orders, ties, and censoring plateaus lie on faces of strict cones) and enumerated the exact canonical hyperplane arrangement in $\mathbb{R}_{>0}^6$ via LP-verified DFS with transitivity + transpose symmetry: **exact cardinality $K = 6{,}660$ canonical strict additive orders** (verified `5.33e-15` C vs Python parity and exact Scott LP agreement).
  - Built C-accelerated OpenMP (`<= 3` threads) branch-and-bound PAVA cone projector (`acm_cone.py`) with exact lower-abort + hint-cone + active-bootstrap max-$T$ short-circuit (`0` parity mismatches; `0.75s` for full 190-pair × 200-boot `ACM envelope` single-bootstrap calibration — zero double bootstrap!).
  - Built **Unified Two-Tier Engine** (`scalefree_engine.py`):
    - **Tier 1 (`ACM-L2`):** Exact $4 \times 4$ cone projection with **Doubly-Robust (AIPW) WEFT Marginalization** ($\hat{\mu}_{ab}^{\text{DR}} = \bar{g}_{ab} + \sum_{n \in C_{ab}} \hat{\omega}_n^{\text{EB}}(Y_n - \hat{y}_n^{\text{oof}})$) + GMS boundary-snapping / outer-envelope single bootstrap. Pure entropy balancing alone dropped LD Null #10 from `1.00 -> 0.40`; upgrading to Doubly-Robust WEFT Marginalization crushed it straight to **`0.00`**.
    - **Tier 2 (`GE-WEFT`):** K-fold cross-fitted $C^1$ quadratic I-spline Single-Index Model (24 quantile knots, 20 damped Gauss-Newton iters; analytical derivative error `3.14e-10`) + inverse-SD variance stabilization + Neyman-orthogonal nuisance projection + HC2 sandwich Wald + observation-level Rademacher wild bootstrap max-$T$.
- **Scripts & Artifacts:**
  - `workspaces/tier2_lab/04_weft_scalefree/scripts/acm_cone.py`
  - `workspaces/tier2_lab/04_weft_scalefree/scripts/scalefree_engine.py`
  - `workspaces/tier2_lab/04_weft_scalefree/scripts/run_v01_gate.py` -> `results/v01_toy_gate.json`
  - `workspaces/tier2_lab/04_weft_scalefree/scripts/run_v01_real_arm1b.py` -> `results/v01_real_dev_smoke.json`
  - Vault protocol locked prior to real data: `workspaces/tier2_lab/04_weft_scalefree/splits/SPLIT_PROTOCOL.md` (`VAL_DEV` & `VAULT_FINAL` sealed).
- **Synthetic Null, Cone-Boundary & Alternative Shootout (`results/v01_toy_gate.json`, post-review):**
  - **Adversarial Cone Boundaries (80 reps each, zero double bootstrap):**
    - `B1_flat_apex`: `plugin=0.025, gms=0.050, envelope=0.025`
    - `B2_row_cliff_flat_col`: `plugin=0.000, gms=0.050, envelope=0.000`
    - `B3_equal_grid_ties`: `plugin=0.013, gms=0.050, envelope=0.000`
    - `B4_70pct_dead_floor`: `plugin=0.138` (leaks!) -> `gms=0.087, envelope=0.075` (6/80; 95% CI covers 0.05)
  - **10 Nasty Monotonic Null Distortions (`N=3000, L=20, 190 pairs, 20 reps each = 200 total`):**
    - `WEFT_ANOVA` (oracle-fail): `1.00, 1.00, 1.00, 0.55, 0.15, 0.50, 1.00, 0.30, 1.00, 1.00`
    - `Log_ANOVA`: `1.00, 1.00, 0.60, 0.45, 1.00, 1.00, 0.10, 0.20, 1.00, 0.80`
    - `Carlson_2x2`: `0.00` on N01–N09, **`1.00` on `N10_emp_cdf_strong_LD`** (catastrophic LD failure!)
    - **`ACM_gms` & `ACM_envelope`:** **`0.00` on ALL 10 nulls (`0/200` total FPs!)**, including `0.00` on `N10_emp_cdf_strong_LD` where `ACM_noLD=1.00` (proving the Marginalization Theorem!)
    - **`GE_WEFT`:** pooled `12/200 = 0.060` (`0.00` on `N10` LD); **`Unified_env` (alpha/2 split):** pooled **`8/200 = 0.040`** (`0.00–0.05` on 9/10 nulls, `0.10` on `N07_mult_lognorm`).
  - **3 Planted Alternatives inside Curved Sigmoid (`N=3000, L=20, 20 reps`):**
    - `Alt1_crossover_WC`: `Carl=1.00, GE=1.00, ACM_env=1.00, Unif=1.00` (off-target FWER `0.00`)
    - `Alt2_noncrossover_DC` (strictly row/col monotone, `Carlson_stat=0.0`): **`Carl=0.00`**, **`ACM_env=1.00`**, `GE=1.00`, `Unif=1.00`
    - `Alt3_order_preserving_bilinear` (positive-factor bilinear $\in \mathcal{M}_{\text{add}}$): **`Carl=0.00`, `ACM_env=0.00`** (Exact Zero-Power Theorem!), **`GE=1.00`, `Unif=1.00`**
- **Real-Data `DEV` Zeroing & Positive Control (`results/v01_real_dev_smoke.json`, ZERO manual `log()`):**
  - **Arm 1B `Psph_WGA_Dorado` Negative Control (`N=15,000` thinned `DEV`, 231 outer pairs):** `WEFT_ANOVA_raw = 60/231` (oracle-fail), `Log_ANOVA = 9/231` -> **`ACM-L2(gms) = 0/231`, `ACM-L2(env) = 0/231`, `GE-WEFT = 3/231`**.
  - **HARPE DPR `+17..+35` Positive Control (`N=15,000` `DEV`, 171 pairs, raw skewed `RNArpm/DNArpm` score `[0, 21.8]`):**
    - Shuffled-label null on HARPE `DEV`: `GE min_p = 0.787`, `ACM-L2(env) min_p = 0.551` (`0` FPs).
    - Clean 3-way partition: `5` Removable Global Curvature (`ANOVA` only, `25` raw / `18` log), `16` Shared-Link Order-Preserving (`GE-WEFT` only), and **`5` Certified Non-Removable `ACM-L2` hits** (`5x` Carlson's `1` hit!): `(+17,+18)` (`T=87.99`), non-adjacent **`(+27,+29)`** (`T=58.14`), `(+18,+19)` (`39.69`), `(+30,+31)` (`36.56`), `(+31,+32)` (`27.45`).
- **Internal Code & Math Integrity Review (`3d7ed76c`):**
  - Caught & fixed 1 P0 (C `pava16_early` `wy2 - wy*m` catastrophic cancellation under shifted `Y` -> exact Chan/Welford zero-subtraction merge), 2 P1s (frequency-centered `site_betas_folds` + exact midpoint `s_grid`; Python fallback `project_with_state` returning `(-1,-1,-1)`), and 3 P2s (scale-invariant `zero_tol`, exact capped-simplex projection in `entropy_balance_weights`, winsorized variance fallback for `>50%` floors). Full 10-null + 4-boundary + 3-alt sweep re-run cleanly post-fix.
- **Decision & Cross-Track Insight:** **PROMOTE to Tier-1 `SANDBOX`!** Notice that 1-pass `GE-WEFT` exhibited `0.70–0.75` off-target FWER on `Alt2`/`Alt3` (where a single omitted strong pair distorted $\hat{g}$), while `ACM-L2` had **`0.00` off-target FWER** — the exact **Omitted-Epistasis Cascade** solved by Step-Down SIM in `06_weft_protdd`! Next (`v0.2`): port Step-Down SIM into `GE-WEFT` + extend to $4^3$ 3-way Scott LP + climb full HARPE DPR & Wong 2018 `DEV`.

---

## Entry 002 — 2026-12-04 — `[06_weft_protdd]` `v0.1` — 48h Kill Gate PASSED (`PROMOTE -> SANDBOX`)

- **Hypothesis & Core Mathematical Construction:**
  - Directly reused `04_weft_scalefree`'s cross-fitted $C^1$ I-spline SIM + Neyman-orthogonal tangent projection (`[1, fold, g'(phi)*Z, H(phi)]`), which algebraically kills Fatal-Flaw Fence #3 (`-g'(phi)*delta_phi` cliff leakage!).
  - Built all 3 primitives in `protdd_v01_gate.py`: (1) $L^2(q_j)$-orthonormal $r=4$ Biophysical Harmonic Tensor + orthogonal 1-df `B^perp SKAT` with null-variance denominator `(n_c + 1) * sigma_perp^2` (fixing an initial Cauchy-Schwarz cap bug); (2) Sequential $\hat{\phi}^{(2)}$ SIM + Forward-Stagewise Step-Down SIM for $k=3$ (solving Omitted-Epistasis Cascade where omitted `(0,1,2)` multiplied `g''` against `(1,2)` & `(3,4)` to fire `(0,3,4), (1,3,4), (2,3,4)`); (3) **Paired Latent-Scale Influence-Function `dd`** (`Latent-IF dd`) on the exact SIM tangent space $c^T \delta\beta = 0$ + paired-covariance Deming/Mahalanobis Huber `alpha` M-estimation + `psi_alpha` propagation, plus **Exact Discordant Conditional-Logistic `dd`** for binary FACS traits (`ANT=1,OVA=0` vs `ANT=0,OVA=1`, algebraically cancelling shared display/folding epistasis).
- **Scripts & Artifacts:**
  - `workspaces/tier2_lab/06_weft_protdd/scripts/protdd_v01_gate.py` -> `results/v01_protdd_gate.json`
  - `workspaces/tier2_lab/06_weft_protdd/scripts/run_v01_real_smoke.py` -> `results/v01_real_dev_smoke.json`
  - Vault protocol locked prior to real data: `workspaces/tier2_lab/06_weft_protdd/splits/SPLIT_PROTOCOL.md` (`VAL_DEV` & `VAULT_FINAL` sealed).
- **Synthetic 4-Gate Shootout (`results/v01_protdd_gate.json`, 25 reps each, post-P0-fixes):**
  - **Gate 1 (Steep Sigmoid `4.5` + 30% Hard Floor, `{0,1}^16`):** Null FWER `unstrat_WHT = 1.000` (oracle-fail) -> **`SIM_Neyman_k2 = 0.040`**; Alt Power = **`0.960`**, Step-Down off-target FWER = **`0.040`**.
  - **Gate 2 ($k=2 \to 3$ Leakage Null & Power, 560 triads):** Null FWER `phi1_only_k3 = 1.000` (oracle-fail) -> **`seq_phi2_k3 = 0.040`**; Alt Power = **`0.800`** (1-pass cascade `0.960` -> step-down `0.240`).
  - **Gate 3 (Sparse `10.8%` AA-Pair Coverage, `Sigma_20^20`, `mean n_CC = 9.7`, Steep Sigmoid + 30% Floor):**
    - `Full 20x20 Wald`: **`0.00 / 0.00 / 0.00`** (off-target `0.08`) — total collapse!
    - `Harmonic (r=4)`: **`salt = 0.76, hydro = 0.60, C-C = 0.00`** (off-target `0.20` from 1-pass multi-hit cascade)
    - `B^perp SKAT`: **`salt = 0.00, hydro = 0.00, C-C = 0.44`** (off-target `0.08`) — 100% orthogonal!
  - **Gate 4 (Dual-Trait `dd` Mismatched Slopes `4.8` vs `2.2` + 6 Shared Couplings + 30% Floors + Correlated Noise):**
    - `Naive (y2 - y1)`: `shared_FWER = 1.000, all_non_dec_FWER = 1.000` (oracle-fail!)
    - **`Latent-IF dd`:** **`shared_FWER = 0.000`, `all_non_dec_FWER = 0.000`, `alpha_hat = 1.027`, `Power = 1.000 / 1.000 (both = 1.000)`!**
- **Real-Data `DEV` Smoke (`results/v01_real_dev_smoke.json`):**
  - **Phillips `CR9114` ($2^{16}$, `DEV N = 31,334`, `100%` H1 above-floor vs `11.2%` H3 above-floor):**
    - **Exchangeable Replicate-Swap Null on REAL CR9114 H1 cliff (`N = 31,334`):** **`0 / 120` hits (`min_p = 0.234`, `alpha = 1.0170`)** — rock-solid calibration on a real landscape with massive $k=3$ epistasis!
    - Raw `H1_repa` vs `H1_repb` in `HA_unadj` showed a real sequence-dependent FACS batch shift (`R^2(repb-repa ~ Z12) = 0.1418`, `25–26` hits).
    - **Biological `H1 vs H3` `Latent-IF dd`:** **`47 / 120` specificity-decoupling couplings** (led by `(4,7)` `T=979.5`, `(5,6)` `933.0`, `(6,7)` `923.4`, `(1,2)` `784.9`, `alpha=0.887`) despite 88.8% floor censoring on H3!
    - **Single-Trait `H1` Sequential $k=3$:** **`70 / 560` triads** led by `(4,5,6)` (`T=1,896.1`), `(1,4,10)` (`658.4`), `(4,9,10)` (`523.9`).
  - **Makowski `Emibetuzumab` (`emi_binding.csv`, `DEV N = 2,046`, 8 library CDR sites `[33, 50, 55, 56, 57, 99, 101, 104]`):**
    - Permuted real-sequence null (20 reps): **`Harmonic FWER = 0.05`, `B^perp SKAT FWER = 0.00`**.
    - Discordant `dd` (`n_disc = 423`, only `73` Pareto `A1_O0` variants): `0 / 28` hits (top `VH(33,99)` `p=0.250`, `VH(33,55)` SKAT `p=0.319`) — honest sample-size wall on the 4,000-row subset (`v0.2` should use full NGS `PSERM` counts or `Omicron RBD` $2^{15}$ `N=32k`).
- **Internal Code & Math Integrity Review (`3d7ed76c`):**
  - Caught & fixed 3 P0 bugs: (1) near-singular SIM radial-scale nullspace in Gate 4 Hessian (`cond 32,400 -> 22.2`, eliminating 88x shared-pair variance inflation); (2) EIV attenuation + missing `cov12` + missing `psi_alpha` in `run_paired_dd_continuous` (`alpha_hat` bias dropped from `-21%` to `+0.6%`, power `0.96 -> 1.00`); (3) `458x` harmonic variance leak into `B^perp SKAT` wild bootstrap (applied to both `protdd_v01_gate.py` and `run_v01_real_smoke.py`); plus P2 monomorphic-site SVD floor. All 25-rep synthetic gates & real smokes re-run cleanly post-fix.
- **Decision:** **PROMOTE to Tier-1 `SANDBOX`!** Strongest differentiating wedge confirmed as `CR9114` $2^{16}$ (and `Omicron RBD` $2^{15}$) dual-trait `Latent-IF dd` + sequential $k=3,4$ epistasis; next (`v0.2`) benchmark head-to-head against `MoCHI` / `vcregression` on `DEV` and add step-down absorption to Gate 3 Harmonic+SKAT.

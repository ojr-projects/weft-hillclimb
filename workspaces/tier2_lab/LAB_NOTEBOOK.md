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

---

## Entry 003 — 2026-12-04 — `[07_weft_radon]` `v0.1` & `v0.2` — Synthetic + `RNAfold`-Blind Real `DEV` Gate PASSED (`PROMOTE -> SANDBOX`)

- **Hypothesis & Core Mathematical Construction:**
  - Implemented **Centered Leave-One-Rung-Out (LOO) Boltzmann Radon-Amari (Operator C)** with **exact 4-way Markov buffer** (`|i'-i|, |j'-j|, |i'-j|, |j'-i| >= 3` and local stem window `<= 10`), **bulge blur** ($\Delta c \in \{-1, 0, +1\}$, off-center weight `0.35`), **unsupervised 3'-poly-U tail masking** (`u_frac > 0.45`), **cohort-mean weight baseline** $\bar{w}_{c,s}$ (eliminating localized poly-U avoidance bias), **exact cohort Amari $\mathcal{H}_2$ double-centering with 2-term product-rule delta-method influence functions**, and **cohort-band residualized Pass-2** (`c > c1_cohort + 10`) for crossing-stem H-type pseudoknots (eliminating per-sequence `argmax` selection truncation that biased Pass-2 null to `-9.1`).
  - Crucially discovered that extending the evaluation grid down to **`s = 3` (`j - i = 3`)** while keeping stem alignment strictly at `markov_buf = 3` enables **100% selection-free, `RNAfold`-impossible measurement of non-canonical tetraloop base pairs** (`G₁·A₄` in `GNRA`, `U₁·G₄` in `UNCG` — structurally forbidden by ViennaRNA's `j - i >= 4` hairpin loop rule!).
- **Scripts, Splits & Artifacts:**
  - `workspaces/tier2_lab/07_weft_radon/scripts/radon_v01_gate.py` -> `results/v01_radon_gate.json`
  - `workspaces/tier2_lab/07_weft_radon/scripts/radon_v02_dev_smoke.py` -> `results/v02_radon_dev_smoke.json`
  - Vault protocol locked prior to real data: `workspaces/tier2_lab/07_weft_radon/splits/SPLIT_PROTOCOL.md` (inherits all `weft-microbe` seals: *C. vibrioides*, *V. natriegens*, and *B. subtilis* `block_id % 5 ∈ {3, 4}` physically sealed).
- **Synthetic `v0.1` Shootout (`results/v01_radon_gate.json`, `N=1,348, L=45, 40 reps`, post-review):**
  - **4 Adversarial Nulls (`alpha = 0.05` one-sided):**
    - `N1_dinuc_ecoli`: `NaiveBoltz = 1.00 (+139.9)` | `LOO: WC = 0.00 (-0.6), GU-AC = 0.10 (+0.1), G.A = 0.05 (+1.1), CG_ap = 0.07`
    - `N2_gc_het_012`: `NaiveBoltz = 1.00 (+134.7)` | `LOO: WC = 0.03 (-0.5), GU-AC = 0.00 (-0.1), G.A = 0.03 (+1.0), CG_ap = 0.07`
    - `N3_polyU_rednoise` (`Lag1 = 0.542, PolyU = 0.725`): `NaiveBoltz = 1.00 (+111.6)` | `LOO: WC = 0.00 (-1.2), GU-AC = 0.10 (+0.1), G.A = 0.05 (+1.1), CG_ap = 0.03`
    - `N4_dsdna_palindrome`: `LOO: WC = 1.00 (+27.8)` (true palindrome WC), **`GU-AC = 0.12 (+0.1), G.A = 0.05 (+1.1), CG_ap = 0.03`**
  - **ViennaRNA 2.8.0 `RNAfold` Null Hallucination Oracle-Fail (`N1` pure random null):** `mean_pairs = 10.16/seq`, hallucinated **`WC_inv = +135.0`, `GU>AC = +44.0`, `GC>AU = +29.1`**!
  - **8-Cell Jitter/Bulge Power Grid (`bulge {0%, 30%} x sigma_d {0, 2, 4, 6}`):** `LOO_blur` achieves **`1.00` power** on `WC+GU` (`Z = +13.5..+19.0`) & `CG_ap` (`Z = +9.8..+13.5`), `0.87..1.00` on `GU-AC` (`Z = +3.9..+6.2`), and `0.93..1.00` on rung-resolved `G·A` (`Z = +4.6..+6.7`).
  - **Crossing-Stem H-Type Pseudoknot (`N=1,348, L=55`):** `RNAfold` Stem-2 recall = `31.3%` (only when breaking Stem 1); **`LOO Pass-1 Z = +14.1 -> Pass-2 (Crossing Stem 2) Z = +8.7 (p = 1.55e-18)`** vs **`Stem-1-Only Null Pass-2 Z = +0.6 (p = 0.287)`**.
- **Real-Data `v0.2` Make-or-Break `DEV` Smoke (`results/v02_radon_dev_smoke.json`, post-review):**
  - **Pillar A (*E. coli* `Rend-seq` `DEV`, `N=1,348` on `NC_000913.2`, exact same loci where `weft-microbe` Gate 3A failed at `p=0.086` / `T_diag p=0.661`):**
    - **Gate 3A Rescued:** **`LOO Z_wc = +18.95 (p = 2.32e-80)`** (`High-TE >= 0.7: +18.73` vs `Low-TE < 0.3: +5.52`; `GC-matched BG: -0.51, p = 0.70`).
    - **`RNAfold`-Blind Hit #1 (`s = 3` Tetraloop Non-Canonical Pairs — 100% forbidden in ViennaRNA DP!):**
      - **`5'-G₁ · A₄-3'` (`GNRA` sheared trans-Hoogsteen/sugar-edge):** **`Z = +4.43`** overall (**`Z = +5.20, p = 1.0e-7`** in High-TE vs `-0.35` in Low-TE!), `GA_vs_CU = +4.22` (`+4.63` High-TE), flipping **EXACTLY to `-4.22`** on antisense reverse complement, and `+0.54` (`G₁·A₄ = -0.16`) on GC-matched BG!
      - **`5'-U₁ · G₄-3'` (`UNCG` trans-wobble):** **`Z = +3.39 (p = 3.5e-4)`** vs reversed `5'-G₁ · U₄-3' = -0.88` (directional!) and `+0.30` on BG!
    - **`RNAfold`-Blind Hit #2 (Selection-Free `s = 5` Oriented `5'-C₀ · G₅-3'` Apical Closure):** **`Z = +3.51 (p = 2.2e-4)`** (`High-TE = +3.76`, `Low-TE = +0.18`, `BG = -1.76`, sharply peaking at `s = 5` in `s = 4..8` sweep).
  - **Pillar B (*B. subtilis* `WT vs ΔnusA` `Term-seq`, `GSE67058`, `DEV` ONLY `N = 546`, `910` non-DEV/buffer rows rejected by first-line vault guard):**
    - **`RNAfold`-Blind Hit #3 (Selection-Free `GU-vs-AC` RNA Strandedness):** **`Z = +2.64 (p = 0.0041)`**, flipping **EXACTLY to `-2.64`** on reverse complement! (Also clean species dissociation: *B. subtilis* lacks *E. coli*'s `s=3` tetraloop `G₁·A₄`/`U₁·G₄` peak.)
    - **Honest Negative on `WT vs ΔnusA` `dd`:** `RNAfold MFE` (`t=+3.84`) + `U-tract` (`t=-6.06`) dominate NusA dependence; adding `LOO_Radon` features gives **`ΔR² = -0.0113`** (`0.0618 -> 0.0505`) on 5-fold spatial-block CV.
- **Internal Code & Math Integrity Review (`7e3b8822`):**
  - Caught & fixed 2 P1 bugs: (1) missing 2nd product-rule term `+(w - w_bar) * I_bar` in cohort delta-method influence function for `M_uni` (jackknife influence correlation `0.9669 -> 0.999998`; propagated identically to `radon_v02_dev_smoke.py`), and (2) off-by-1 endpoint guard in `plant_hairpins` silently dropping ~14% of valid stems at `sigma_d = 6`. Both `v0.1` and `v0.2` re-run cleanly post-fix.
- **Decision:** **PROMOTE (`READY FOR STANDALONE WORKSPACE / v0.3`)!** Clears `tracks/07_weft_radon.md` §3 Go/No-Go cleanly via **3 genuinely `RNAfold`-blind real hits** (especially `s=3` `RNAfold`-forbidden `GNRA` `G₁·A₄` and `UNCG` `U₁·G₄` tetraloop pairs!). Next (`v0.3`): expand to **Mikl 2020 PRF MPRA (`GSE145684`)** crossing Stem-2 pseudoknots & **Drosha pri-miRNA** non-canonical basal/apical epistasis (and drop chasing `ΔnusA` MFE prediction).

---

## Entry 004 — 2026-12-04 — `[05_weft_ribo]` `v0.1` — Synthetic Gate A & Yeast RNase I `DEV` Gate B PASSED (`PROMOTE -> SANDBOX`)

- **Hypothesis & Core Mathematical Construction:**
  - Built **Exact 3-Way Amari Pythagorean Alphabet Split** ($\mathcal{G}_6 \subset \mathcal{A}_{20} \subset \mathcal{C}_{61}$) via nested $61\times 61$ block-marginal IPF (`pyth_err = 2.08e-17..2.67e-17`) AND proved where alphabet coarsening and discrete IPF genuinely fail to commute: on paired **$2 \times 61 \times 61$ `dd` tables** (`Exact nested 61x61 dd KL = -7.59e-19` vs `Naive coarsened G6 dd KL = +0.00368` Simpson/IPF hallucination!).
  - Built **Bias-Cancelling Conditional-Binomial `dd`** with exact Schur-complement per-gene fixed effects $\alpha_g$, **Beta-Binomial MoM Quasi-Binomial Overdispersion-Capped Site Weights** (killing Zipf gene dominance where top-50 genes carry 52.6% of yeast reads!), **Gene-Clustered Rademacher Wild Bootstrap**, and **Zero-RAM `O(N)` `bincount` Adaptive Sparse Empirical-Bayes Screening** (replacing dense L2 ridge which overfitted 1,685 unselected interaction cells to negative held-out `ΔLL = -28.9`!).
- **Scripts, Splits & Artifacts:**
  - `workspaces/tier2_lab/05_weft_ribo/scripts/ribo_v01_gate.py` -> `results/v01_ribo_gate.json`
  - `workspaces/tier2_lab/05_weft_ribo/scripts/ribo_v01_gateB_yeast_dev.py` -> `results/v01_ribo_gateB_yeast_dev.json`
  - `workspaces/tier2_lab/05_weft_ribo/scripts/ribo_v01_gateB_crossbatch.py` -> `results/v01_ribo_gateB_crossbatch.json`
  - Vault protocol locked prior to real data: `workspaces/tier2_lab/05_weft_ribo/splits/SPLIT_PROTOCOL.md` (deterministic gene-level SHA256 split: `DEV` 50%, `VAL_DEV` 25% SEALED, `VAULT_FINAL` 25% SEALED; first-line parser guard skipped `2,983 / 6,008` nuclear yeast ORFs).
- **Synthetic Gate A (`results/v01_ribo_gate.json`, 25 reps, post-review):**
  - **Null Calibration (Zipf top-10% genes = `67.3%` reads, nonlinear site RNase bias, `od_rho=0.04`, `AR(1) phi=0.65`):** `SingleCond (oracle-fail) = 1.00`, `UncappedSite (oracle-fail) = 1.00`, `QB+Site = 0.08` -> **`QB+GeneCluster = 0.00`**!
  - **Planted Power & Held-Out Unseen-Gene `ΔLL` (12 splits):** `non-adj(-2,0) power = 0.93`, `off-target FWER = 0.07`; Sparse EB **`dLL(O2_all vs O1+Adj) = +17.2` (`100% > 0`)**, **`dLL(O3_tri vs O2_all) = +1.9` (`58% > 0`)**, **`dLL(Full vs O1+Adj) = +19.1` (`100% > 0`)**.
- **Real Yeast RNase I `DEV` Gate B (`GSE89704` `eIF5A` Depletion, `N = 173,239` `DEV` codon sites across `1,983` genes, exact integer footprint counts reconstructed from RPM quanta):**
  - **Exact 0-nt Frame Calibration:** `89.5%` reading-frame-0 periodicity, START cliff `+15 nt`, STOP cliff `+12 nt` (`4.1x` `eIF5A` stop-codon surge at `+12 nt` -> exact calibrated A-site delta = `+12 nt`).
  - **Conditional-Binomial `dd` `G6` Scan (`-6..0`, `rho_hat = 0.0820`, `17/21` pairs FWER `<= 0.05`):** Led by **non-adjacent `(-2, 0)` (`T = 604.8`)** ahead of adjacent `(-1, 0)` (`462.8`) and `(-2, -1)` (`390.2`)!
  - **Strictly Held-Out Unseen-Gene 5-Fold CV `ΔLL` (Inside `DEV`):** **`5/5` folds strictly positive on EVERY tier!!**
    - `total ΔLL(Adj vs O1) = +5,623.8` (`5/5`)
    - **`total ΔLL(O2_all vs O1+Adj) = +5,805.5` (`5/5`)** — led blind on `O1+Adj` residuals by **`G6(-2,0): Acidic-ProGly` (`Z = +18.23`)** and **`AA(-2,0): D-P` (`Z = +15.21`, canonical Schuller 2017 `eIF5A` `DxP` motif!)**!
    - **`total ΔLL(O3_tri vs O2_all) = +1,584.1` (`5/5`)** — pure Order-3 tripeptides above ALL Order-1 + Order-2!
    - **`total ΔLL(Full vs O1+Adj) = +7,389.5` (`5/5`; total `+13,013.4` vs Order-1)!**
  - **Independent Cross-Batch Unseen-Gene Replication (`results/v01_ribo_gateB_crossbatch.json`):** Because `WT1HS vs WT2HS` (processed 4 months apart, `GSM2387084` vs `GSM2532891`) showed real library-batch drift (`max_T = 117.1`, still `5.2x` smaller than `eIF5A dd` `604.8`), verified strictly **Batch 1 (`d1/WT1`) <-> Batch 2 (`d2/WT2`) across disjoint unseen `DEV` genes**:
    - `train_B1 -> test_B2 (57,958 unseen sites)`: **`ΔLL(Full vs O1+Adj) = +1,868.9`** (`+1,486.7` non-adj + `+382.2` Order-3)!
    - `train_B2 -> test_B1 (87,043 unseen sites)`: **`ΔLL(Full vs O1+Adj) = +1,557.9`** (`+1,488.2` non-adj + `+69.7` Order-3)!
  - **Textbook $2 \times 2$ Mechanistic Double Dissociation (`syn|AA` Decoding vs `AA`/`G6` PTC):**
    - **Exact 3-Way Amari Pythagorean Split (`pyth_err = 0.0`):** Basal `WT` pausing is **`73.1% syn|AA`** (`26.9% G6+AA`), whereas `eIF5A`-depletion `dd` shifts dramatically to **`48.4% G6+AA`** (`G6: 6.6% -> 10.2%`, `AA|G6: 20.3% -> 38.2%`, `syn|AA: 73.1% -> 51.5%`)!
    - **Landmark Motifs (post-420-codon Order-1 adjustment):** **Gamble 2016 12 synonymous inhibitory pairs (`N = 102`)** pause in `WT` (`Z = +3.67`) and invert on `eIF5A dd` (`Z = -3.42`); **`Pro-Pro` (`AA`, `N = 1,556`)** does the exact opposite (`WT = -3.18` -> **`eIF5A dd = +12.30`**)!
- **Internal Code & Math Integrity Review (`7e3b8822`):**
  - Caught & fixed 1 P1 bug: `fit_cond_binomial_with_gene_fe` checked only `max(|d_beta|)` for convergence (leaving `alpha_g` unconverged under strong DE or `P=0`); fixed to `max(max_beta_step, max_alpha_step) < 1e-5` and re-run cleanly.
- **Decision:** **PROMOTE (`READY FOR STANDALONE WORKSPACE / v0.2`)!** Overwhelming pass on BOTH Gate A and real yeast RNase I Gate B. Next (`v0.2`): add hierarchical BLOSUM62/group-shrunk Order-3 + batch-stratified replicate-robust SEs + expand to bacterial antibiotics (`GSE86536` Cam/Lzd, `GSE64488` `Δefp`, `GSE61619` Ery/Tel) & yeast disomes.

---

## Entry 005 — 2026-12-04 — Promoted `05_weft_ribo` (Chat 7) & `07_weft_radon` (Chat 8) to Standalone Top-Level Workspaces

- **Authorized by O.J.R.:** Promoted both Wave-2 Tier-2 passers (`388928b`) into standalone top-level exclusive workspaces matching the Wave-1 (`04`/`06`) governance template:
  - **`workspaces/05_weft_ribo/` (Chat 7):** Standalone `README.md`, `STATUS.md`, `LAB_NOTEBOOK.md`, `scripts/`, `results/`, `splits/SPLIT_PROTOCOL.md`, plus isolated pre-staged `scratch/05_weft_ribo/` (`GSE89704_RAW.tar`, `sacCer3.fna.gz`, `sacCer3.gff.gz`).
  - **`workspaces/07_weft_radon/` (Chat 8):** Standalone `README.md`, `STATUS.md`, `LAB_NOTEBOOK.md`, `scripts/`, `results/`, `splits/SPLIT_PROTOCOL.md`, plus isolated pre-staged `scratch/07_weft_radon/` (`NC_000913.2.fna`, `GSE67058_terminators.txt.gz`).
- Verified all promoted script imports and paths resolve strictly within their standalone workspaces with zero `tier2_lab` dependencies; added `PROMOTED.md` pointers in `workspaces/tier2_lab/{05_weft_ribo,07_weft_radon}/`.
- **Remaining in `tier2_lab`:** Only `08_weft_spacer` (`DEFERRED`, awaiting explicit O.J.R. decision) or any brand-new future track ideas.

---

## Entry 006 — 2026-12-05 — Pre-Execution Triage of Tracks `09_weft_snapback` (`DROPPED`) & `10_weft_dupguard` (`UTILITY-ONLY`)

- **Process (`AGENTS.md` §1):** Spawned two fresh, read-only adversarial evaluation subagents (`b2ccc402` for `09_weft_snapback`; `347bedae` for `10_weft_dupguard`) with zero code execution and zero contact with `eccdna_investigation` or `weft-phase`. Both decisions confirmed by O.J.R.
- **`[09_weft_snapback]` — `DROPPED` (Climbability `2.5/10`, Upside `2.0/10`; see `09_weft_snapback/DROPPED.md`):**
  - Zero new math beyond `07_weft_radon` (`C_WC_INV` & `C_GU_AC_PURE` dsDNA control already exist).
  - Fatal `markov_buf = 3` vs. `DNAfold` Catch-22: Polθ snap-back stems (`m = 2–6 bp`, `p = 2–5%`, `K_c = 60–120`) give $\bar{h} = 0\text{–}0.5$ and `dd Z = 0.00–0.34` (`<= 0.15` for `6 bp + 2 mm + bulge` even at `20k/arm`), swamped by `66.8` exact `3-bp` / `140.7` `6-bp <= 2-mm` random hairpins per `100 bp` flank; long stems (`>= 8 bp`) belong to `DNAfold`.
  - Wrong geometry (Polθ priming is 1D anchored at `j ∈ [-3, 0]`; `SBS2 vs SBS13` cancels upstream A3A hairpins). Salvage routes: banded SW + 1D anchored SD-MMEJ in `juncmech v2` (post-`AUDIT 3`), and pinned `c ∈ {-2,-3}` `SBS2+13 vs TCW` check inside `03`/`07`.
- **`[10_weft_dupguard]` — `UTILITY-ONLY (DEFERRED)` (Standalone Climbability `5.5/10`, Upside `2.5/10`, Helper Value `8.0/10`; see `10_weft_dupguard/UTILITY_ONLY.md`):**
  - Not a WEFT primitive; conflates `DAF-seq` natural-UMI PCR copies (already published by Stergachis et al. *Nat Biotech* 2025), discrete `PSERM` jackpots (`DiMSum`/`Rosace`), and multi-month `05_weft_ribo` batch drift.
  - Sanov/Gilbert–Varshamov boundary ($L_{\text{eff}} D_{\text{KL}} \gtrless \ln N$) shows open `DAF-seq` is a trivial $9\sigma$ chasm (`33.9 >> 6.91`, where majority-vote consensus beats Kish weighting) while closed chromatin (`2.75 << 7.60`), short-amplicon SMF, and 8% ONT collapse with state-dependent merge bias. Single-replicate UMI-free discrete libraries (`PSERM` $6^8$) are provably non-identifiable, and neighborhood-smoothness filtering both destroys `B^perp SKAT` epistasis and misses real Hamming-1 jackpot halos (`FGRRTAAY`/`YGRRTAAY`).
  - Held deferred per O.J.R. — do not build helper code right now.

---

## Entry 007 — 2026-12-06 — `[11_weft_polbar]` (`F01`) `v0.1` — Stage A Strong Pass / Stage B Causal Inconclusive (`PARKED`)

- **Hypothesis (`IDEATION_INTAKE_2026-12-05_FABLE.md` §`F01`):** Whether the 3-df reverse-complement-odd (`RC-odd`) downstream `(+2,+3)` pair interaction (`B_RC_ODD`, strictly orthogonal to all double-stranded B-DNA stacking/shape properties) is a genuine, caller-invariant, opportunity-normalized, multi-cluster polymerase barcode that separates TLS polymerases (`REV3L`/`REV7`, `REV1`, `POLH`, `POLK`, etc.) in human tumors and isogenic knockouts.
- **Vault Governance (`11_weft_polbar/splits/SPLIT_PROTOCOL.md`, SHA256-locked before real data):**
  - PCAWG `split == "discovery"` (`919` active `DEV` donors, `3,082,872` uppercase 11-mer autosomal SNVs); `validation` (`VAL_DEV`) and `nonPCAWG` (`VAULT_FINAL`) physically sealed.
  - `1000G 30x` `chr22` (`DEV`) only; `chr18` (`VAL_DEV`) and `chr20` (`VAULT_FINAL`) untouched.
- **Scripts & Regenerated Artifacts (Post-Review `d94f6814`):**
  - `workspaces/tier2_lab/11_weft_polbar/scripts/weft_phys_ref.py` (added scale-invariant relative convergence check in `ipf_2x4x4_null`, verified `< 2e-10` relative error vs 400 iters)
  - `workspaces/tier2_lab/11_weft_polbar/scripts/v01_polbar_gate_steps1to3.py` -> `results/v01_polbar_gate_steps1to3.json` (`98.6s`)
  - `workspaces/tier2_lab/11_weft_polbar/scripts/v01_polbar_gate_step4_tk6_kucab.py` -> `results/v01_polbar_gate_step4_tk6_kucab.json` (`268.5s`)
- **Stage A Results (Opportunity, Simulated Null, Caller/Filter Guillotine, Multi-Cohort Replication — STRONG PASS):**
  - **Simulated Trinucleotide Null + Oracle-Fail (`20 reps x 50,000` SNVs in exact `hg19` callable mask):**
    - `sim_SBS5_T_rates`: Unnormalized Oracle-Fail `FWER = 0.85 (meanT = 14.42)` -> Opp-Norm **`FWER = 0.00 (meanT = 2.53)`**.
    - `sim_SBS13_C_rates`: Unnormalized Oracle-Fail `FWER = 0.95 (meanT = 20.14)` -> Opp-Norm **`FWER = 0.05 (meanT = 2.86)`**.
  - **PCAWG `DEV` Multi-Signature Atlas (`919` donors):**
    - **`22` signature x substitution arms** clear donor-clustered CR1 `T_odd_cr1 >= 16.27` (`p < 1e-3`; **`20` non-APOBEC**), and **`13` arms clear `cos >= 0.85` across BOTH `4-caller unanimous` AND `2-3-caller` strata**: led by `SBS17b T>G` (`T_cr1 = 2298.6, nohp = 697.0, cos_nh = +0.916, 4cal/2-3cal = 1.000/1.000`), `SBS7a C>T` (`800.1, nohp = 425.6, cos_nh = +0.976`), `SBS17a T>C` (`406.1, nohp = 53.9`), `SBS13 C>G` (`183.8, nohp = 106.3, cos_nh = +0.994`), `SBS40 C>A` (`111.8, nohp = 20.5`), `SBS2 C>T` (`110.5, nohp = 37.1, cos_nh = +0.993`), `SBS5 T>G` (`86.6, nohp = 14.3`), `SBS40 T>G` (`83.6, nohp = 9.6`), `SBS18 C>A` (`35.3, nohp = 10.3, cos_nh = +0.996`), `SBS3 T>A` (`29.1`), and `SBS22 T>A` (`16.8, nohp = 9.6`).
    - *Homopolymer caveats (honest):* `SBS1 C>T` (`T_cr1 = 107.0`) flips sign under `nohp` (`cos_nh = -0.836`), and `SBS5 C>G` (`39.2 -> 2.5, cos = +0.029`) / `SBS5 C>A` (`28.1 -> 3.2, cos = +0.105`) collapse under `nohp`.
    - *Universal-artifact falsification:* `median |cos| = 0.619`, `min |cos| = 0.010` across distinct tumor signatures in `R^3`.
  - **Independent-Caller Cross-Cohort Replication:**
    - `1000G chr22 DEV` (`GATK`, `hg38`) replicates `PCAWG DEV SBS5` on `T>G` (`N=44,305, T=95.55, cos=+0.935`), `C>G` (`78,129, T=74.33, cos=+0.992`), `C>A` (`73,907, T=93.22, cos=+0.907`), and `C>T` (`346,896, T=48.73`).
    - `Petljak 2022` (`Caveman`, `hg19`) replicates `PCAWG DEV SBS13 C>G` on `TCN C>G` (`N=12,345, T=42.68, cos=+0.971`) and `TCN C>T` (`38,178, T=68.75`).
- **Stage B Results (Causal KO & Mutagen Attribution — INCONCLUSIVE / PARTIAL-NULL):**
  - **100.0000% Genome-Build Reference Match:** `Hwang 2025` vs `hg38` (`4,558,372 / 4,558,372` SNVs across `425` Table-S2-verified clones, `2,205,570` callable), `Kucab 2019` vs `hg19` (`358,490 / 358,490`), `Zou 2021` vs `hg19` (`74,837 / 74,837`).
  - **Power Wall in Single-KO & Mutagen Clones:** Typical `PCAWG DEV` barcodes have `||theta_odd|| ~ 0.13–0.17`, needing `N >= 10k–25k` callable SNVs/class. Hwang `2025` excludes `REV3`/`REV3L` from Supplementary Table S2, leaving `REV7`, `REV1`, `POLHKI`, `POLH`, `POLK`, `POLI`, `RAD18` at only `N = 144–850` callable SNVs/class in `p10`/`nodrug` (and `Zou 2021` at `700–3,441`); all single-KO contrasts and `Zou` contrasts (`p_perm_wald >= 0.052`) are underpowered nulls.
  - **Kucab 2019 (`hg19`):** Only 2 pooled agent arms pass `T_cr1 > 20`: `AGENT:Control_All C>A` (`N=2,360`, `T_cond=24.58`, `T_cr1=22.33`, `T_nh=5.47`, `cos_nh=+0.971`, matching culture 8-oxoG/`SBS18`/`SBS5`) and `AGENT:BPDE C>A` (`N=3,615`, `T_cond=41.54`, `T_cr1=37.93`, but dropping to **`T_nh=2.39`** under homopolymer masking). Other potent agents (`6-Nitrochrysene T>A` `9.67`, `SSR C>T` `8.59`, `PhIP C>A` `7.65`, `AAI T>A` `4.14`) sit below threshold (`n_agent_arms = 2`), failing to demonstrate multi-mutagen separation.
  - **High-Power `Hwang 2025` `MSH2 + TMZ C>T` (`N = 40,740–233,614` callable SNVs/arm):**
    - `MSH2 + TMZ C>T` exhibits a consistent, dose-invariant (`160uM vs 500uM`: `T_cr1 = 1.51, p = 0.681`) `RC-odd` vector (`||theta|| ~ 0.04–0.07`, reaching `T_cr1 = 33.52` in `FANCD2_MSH2 500uM` and `33.50` in `MSH2_p53 500uM`).
    - Yet under exact dose-stratified permutation (`400` perms, `K=6 vs 6` clones), **all tested `160+500uM` double KOs are null vs `MSH2`**: `MSH2_REV1` (`p_perm_wald = 0.430, T_cr1 = 2.17`), `MSH2_RAD18` (`0.375, 3.26`), `FANCD2_MSH2` (`0.620, 1.50`), `MSH2_MPG` (`0.520, 2.44`), `MSH2_p53` (`0.235, 3.56`). Dose-matched `160uM` `MSH2_REV7` vs `MSH2` (`50,801` vs `51,340`) is likewise not significant (`T_cr1 = 5.87, p = 0.118`, exact `p_perm = 0.100`). Mechanistically consistent with replicative Pol delta/epsilon (rather than Pol zeta/REV1) writing TMZ `O6meG:T` `C>T` in `MSH2-` cells.
- **Internal Code & Math Integrity Review (`d94f6814`):**
  - Caught & fixed 2 P1 bugs: (1) PCAWG parser mask parity (filtering `chr1..22` autosomes + uppercase raw `ctx[5:16]` to match `hg19 Opp`), and (2) removing non-exchangeable cross-dose `MSH2_REV7` (`80/160uM`) vs `MSH2` (`160/500uM`) pool and converting `160+500uM` pooled tests to `exact_dose_stratified` permutations (`400` exact perms) + adding `guard_path` on all inputs. Both Stage A and Stage B scripts were cleanly re-run post-fix.
- **Verdict:** **`PARKED — STAGE A PASS / STAGE B CAUSAL INCONCLUSIVE`** (do NOT promote without high-`N` causal evidence; awaiting O.J.R. decision to (a) fold the confirmed Stage A phenomenon into `03_weft_repair`, (b) test a `>= 10k/class` polymerase dataset such as `POLE`/`POLD1` or UV/cisplatin-treated TLS KOs, or (c) drop).


---

## Entry 008 — 2026-12-06 — `[11_weft_polbar]` (`F01`) `v0.2b` — `POLE`/`POLD1` Causal Polymerases, Bilateral Compass, Held-Out ΔLL & `AUDIT 1` Freeze

- **Pivot Rationale (`O.J.R.` green light on `POLE`/`POLD1` high-`N` causal cohort):** Stage B single-KO clones (`144–850`/class) were underpowered (`||theta|| ~ 0.15`), and `MSH2+TMZ` (`41k–234k`) was replicative Pol delta/epsilon-mediated (`REV1`/`RAD18`/`REV7` nulls). Pivoting to Robinson et al. (*Nat Genet* 2021) germline proofreading-deficient `POLE` (`K=8` patients) vs `POLD1` (`K=6` patients) normal-tissue WGS (`1,948,502 / 1,948,502 = 100.0000% hg19` ref match, `959,391` patient-unique callable SNVs, `2` sci-notation rows skipped, `Extended_Data_Table2.xlsx` matched, unmatched `_nanoseq`/`_ds` excluded) isolates single replicative polymerases at `10^5` scale.
- **Internal Code & Math Integrity Review (`3daf9f3c` + `pinv_schur` Zero-Rank Fix) & Full Regeneration:**
  - Review `3daf9f3c` fixed 2 P0 and 1 P1 rank-deficient Schur/df bugs (`np.linalg.solve(I_cond + 1e-12*I)` blowups under `no_homodimer` rank-1, `RC-even -> RC-odd` leakage under singular `NCG nohp` in `weft_phys_ref.py:conditional_subspace_test`, hardcoded `df=3` in CR1 p-values, and `guard_path` coverage in `v01_step4`).
  - Final sweep added `wp.pinv_schur(I_cond, I_oo)` thresholded against `max(1e-9, rcond * eigmax(I_oo))` so identically-zero Schur blocks (`SBS7d T>C p23_no_homodimer`) return `[0.0, 0.0, 0.0]` (`T_odd_cr1 = 0.0, df = 0`). Re-ran all 3 scripts (`v01_steps1to3` `84.1s`, `v01_step4` `193.5s`, `v02` `412.0s`) + `verify_v02_integrity.py` (`ALL 5 INTEGRITY VERIFICATION SUITES PASSED!`, `0` JSON blowups across all 3 JSONs).
- **Pillar 1 (`Robinson 2021`, `hg19`) — Causal `POLE` vs `POLD1`, Strand Polarity & Cross-Allele Transfer:**
  - **Causal `POLE` vs `POLD1` Separation (CR1 + `1,000` Patient-Label Permutations + Direct 2-Sample Case-vs-Control):**
    - `C>A`: `p23_full` `T_cr1=104.74` (`df=3`, `p_perm_wald=0.001`), `p23_nohd` `34.09` (`df=1`, `p_perm=0.002`), `m32_full` `30.68` (`p_perm=0.001`), `m32_nohd` `11.75` (`df=1`, `p_perm=0.002`), direct 2-sample `p23 T=211.62`, `m32 T=98.40`.
    - `C>T`: `p23_full` `T_cr1=144.59` (`p_perm=0.004`), `p23_nohd` `34.80` (`df=1`, `p_perm=0.001`), `m32_full` `43.24` (`p_perm=0.003`); `m32_nohd` null (`1.45, p_perm=0.216`).
    - `T>C`: `p23_full` `T_cr1=43.57` (`p_perm=0.008`); `m32_nohd` `p_perm_wald=0.051` (`p_perm_norm=0.039`).
    - `T>G`: `p23_full` `T_cr1=39.50` (`p_perm=0.021`), `m32_full` `52.32` (`p_perm=0.002`), `m32_nohd` `4.41` (`df=1`, `p_perm=0.001`). (`C>G` `N=6,960/3,172` and `T>A` are non-significant on permutation.)
  - **Zero-Peeking Cross-Patient & Cross-Allele Transfer:** Disjoint 4-vs-4 `POLE L424V` split yields `cos = +0.992..+0.998` across `C>T`/`C>A`/`T>G` with held-out `dLL(M3-M2) = +110.05` (`C>T`), `+54.78` (`T>G`), `+9.45` (`C>A`), `+1.45` (`T>C`). `POLD1 S478N -> D316N/L474P` (`n_test = 3,738–9,882`) has `cos_m32 = +0.6245` (`C>A`) and `cos_p23 = +0.8830` (`T>C`), though low `N` gives negative `dLL` on `C>A/C>T` (`-1.49` to `-10.35`) and `+0.77` on `T>C`.
  - **OK-Seq RFD Replication-Strand Control (HeLa-S3 `|RFD| >= 0.20`):** `POLE` enrichment is leading-strand (`opp_norm_log2(lag/lead) = -0.4068` `C>A`, `-0.5554` `C>T`, `-0.5555` `T>G`; `+0.0360` `T>C`), whereas `POLD1` is lagging-strand (`+0.7466`, `+0.3032`, `+0.4308`, `+0.7173`), yet `cos(lag, lead) = +0.873..+0.997` on the polymerase active-site barcode itself.
  - **Burden-Invariant LOPO AUC (`per_mut` LLR & Held-Out Patient CV `dLL`):**
    - LOPO bilateral `per_mut` AUCs (`M3/M2` `RC-odd` LLR divided by mutation count): `C>A = 0.9792` (`nohd = 0.8750`), `T>G = 0.9167` (`m32 = 0.9375`, `nohd = 0.0000`), `T>C = 0.8958` (`nohd = 0.9583`), `C>T = 0.8750` (`nohd = 0.8958`). Total-LLR AUCs: `C>A = 0.9792`, `T>C = 0.9583`, `C>T = 0.8750`, `T>G = 0.8750`.
    - Held-out patient CV `dLL(M3-M2)`: `POLE C>T p23 = +563.95` (`6/6`, `nohd = +199.87` `6/6`), `POLE C>A p23 = +246.73` (`5/6`), `POLE T>G p23 = +148.14` (`6/6`) / `m32 = +107.85` (`6/6`), `POLD1 T>C m32 = +65.18` (`5/6`), `POLD1 C>A p23 = +60.62` (`4/6`, `nohd = +9.80`).
- **Pillar 2 & 3 (`PCAWG DEV`, `920` Donors, `3,237,312` SNVs) + `M2`-Null Calibration + `1000G chr22` Cross-Cohort:**
  - **Bilateral `(-4,-3), (-3,-2), (+2,+3), (+3,+4)` & GENCODE Polarity Theorem:**Strictly decoupling intergenic (`~has_p & ~has_m`) `RC-odd` polarity `log((T_p23 + 1)/(T_m32 + 1))` from intragenic (`GENCODE v19`) transcription strand bias (`TSB`) across `n=24` major arms yields **`Spearman rho = +0.500` (`p_asymp = 0.01285`, exact two-sided `p_perm = 0.014`)**.
  - **5-Fold Donor-Held-Out `dLL(M3-M2)` above `SBS96+O1+RC_even`:** `SBS17b T>G p23 = +2,827.11` (`5/5`, `nohd = +29.78`), `SBS7a C>T p23 = +628.89` (`5/5`), `SBS7a C>T m32 = +411.9` (`5/5`), `SBS17a T>C p23 = +311.4` (`5/5`), `SBS13 C>G p23 = +148.8` (`5/5`; `m32_nohd = +12.49`), `SBS7c T>A p23 = +137.3` (`5/5`), `SBS5 T>A m32 = +123.1` (`5/5`), `SBS2 C>T p23 = +52.8` (`5/5`; `m32_nohd = +10.96`).
  - **Unseen-Donor Pairwise Signature AUC (`per_mut` vs `total_llr`):**
    - Burden-invariant `per_mut_AUC` (`>= 200` SNVs/donor): `SBS17b vs SBS5 (T>G) = 0.9695`, `SBS17b vs SBS40 (T>G) = 0.9318`, `SBS13 vs SBS5 (C>G) = 0.9151`, `SBS7a vs SBS2 (C>T) = 0.9024`, `SBS22 vs SBS5 (T>A) = 0.7613`, `SBS2 vs SBS5 (C>T) = 0.6954`, `SBS18 vs SBS40 (C>A) = 0.6894`, `SBS40 vs SBS5 (C>A) = 0.6438`, `SBS7a vs SBS5 (C>T) = 0.5973` (`total_llr = 0.9985`, disclosed as UV-burden-driven under per-mut normalization).
  - **`M2`-Null (`RC-even`-Only, Zero `RC-odd`) Calibration (`20 reps x 50k`, `80/20` split):** `C>T` `mean dLL = -0.512` (`median = -0.320, sd = 0.968, frac>0 = 0.400`); `T>G` `mean = -0.458` (`median = -0.215, sd = 0.733, frac>0 = 0.200`) — zero `M2 -> M3` leakage.
  - **`1000G chr22 DEV (hg38)` Cross-Cohort Frozen `PCAWG SBS5` Transfer:** Both frozen `hg19`-base AND zero-leakage 2-fold spatial-block `hg38 chr22` Opp-reanchored `dLL(M3-M2)` are positive on `C>G` (`p23 +32.84`, `m32 +45.11`), `T>A` (`m32 +47.04`), `T>G` (`p23 +42.86`), `C>A` (`p23 +32.50`), and `C>T` (`p23 +15.94`), negative on `T>C` (`-24.63 / -15.02`), and near-zero under `no_homodimer` (`-12.12` to `+1.20`, confirming germline `chr22` `SBS5`-like signal is homodimer-dominated unlike somatic `POLE`/`POLD1`/`SBS13`/`SBS2`/`SBS7a`/`SBS17b`/`SBS40 C>A`).
- **Pre-Registered `VAL_DEV` & `VAULT_FINAL` Replication Hypotheses (Locked Before Unsealing `VAL_DEV`):**
  1. `PCAWG VAL_DEV` (`validation` split): replicate intergenic `RC-odd` polarity vs intragenic TSB (`Spearman rho > 0` at `p < 0.05`), `>= 10` arms clearing `dLL(M3-M2) > 0` across `5/5` folds, and unseen-donor `per_mut_AUC >= 0.85` on `SBS17b vs SBS5 (T>G)`, `SBS17b vs SBS40 (T>G)`, `SBS13 vs SBS5 (C>G)`, and `SBS7a vs SBS2 (C>T)`.
  2. `1000G chr18 VAL_DEV` (`hg38`, 2-fold spatial-block Opp-reanchored): replicate positive frozen `PCAWG DEV SBS5` `dLL(M3-M2) > 0` on `C>G` (`p23, m32`), `T>G` (`p23`), `T>A` (`m32`), and `C>A` (`p23`).
- **Submission Status:** **`CONFIRMATORY — AWAITING AUDIT (AUDIT 1)`** via `docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_1.md`.


---

## Entry 009 — 2026-12-06 — `[11_weft_polbar]` (`F01`) `v0.3` — `AUDIT 1` Pass-2 Remediation (`T11-S1`–`T11-S11`)

- **Trigger:** Claude Fable's `AUDIT 1`, Pass 1 (`docs/audit/AUDIT_LOG.md` L2187–2326) returned **NO-GO on unsealing `VAL_DEV`** with 4 `[BLOCKING]` steers (`T11-S1`–`T11-S4`) and 7 `[WORDING]` steers (`T11-S5`–`T11-S11`). Zero linear-algebra bugs, zero blowups, exact ledger match, and `PCAWG`/`1000G`/`nonPCAWG` seals all passed.
- **`v0.3` Remediation & Verification (`v03_polbar_audit1_pass2.py` `402.5s`, `verify_polbar_integrity.py` `6/6` suites PASS, internal review `de9dcb41`):**
  1. **`T11-S1` Mixture-of-Additive Oracle Panel & Identifiable Double Barrier (`M_mix2_global`, `M_mix2_strat`, `P >= 0.95/0.99`, Single Trinucleotides):**
     - **Algebraic identifiability discovery:** An unconstrained 7-parameter mixture `(1-pi) + pi*exp(du+dv)` stacked *on top of* all 6 `RC-even` params (`M_mix2_even`, 13 params) spans all 9 df of `V_4` (`PURE_M3` synthetic zero-mixture check: `M3-mixE = +0.05`). The identifiable `T11-S1(b)` competitors are pure 2-component log-additive models **`M_mix2_global`** and per-stratum **`M_mix2_strat`** (zero `RC-even`), yielding a clean double barrier: `dLL(M3 - M2) > 0` AND `dLL(M3 - M_mix2_global) > 0`.
     - **E6 mixture oracle (`10` reps × `200k/50k`):** Fools old `M3 vs M2` (`oracle_T = 645.4–1,053.9`, `dLL(M3-M2) = +75.58..+133.26`; `nohd` `+277.96/+576.45`), yet **FAILS** against `M_mix2_global` (`-2.87 to -9.90`; `nohd` `-401.43/-836.21`) and `M_mix2_strat` (`-2.03 to -6.35`). Conversely, `PURE_M3` (`10` reps, zero mixture) crushes `M3-M2 = +178.67`, `M3-mixG = +87.08`, and `M3-mixStrat = +87.42`.
     - **Real `PCAWG DEV` (`P >= 0.70`, `0.95`, `0.99`) & Single-Trinucleotide Double-Barrier Results:**
       - `SBS17b T>G p23`: `P>=0.70`: `M3-M2 = +2,827.1 (5/5)`, `M3-mixG = +488.8 (5/5)`, `M3-mixStrat = +453.0 (5/5)`; `P>=0.95`: `+1,698.2 (5/5)`, **`+356.7 (5/5)`**; single trinuc `CTT>G p95`: **`+1,472.3 (5/5)`**, **`+320.2 (5/5)`**. Purity `||theta_odd_cond||` **increases**: `0.6568 -> 0.6979 -> 0.7166` (`K=1` flagged `K_eff=1.0` at `p99`). Note `p23_nohd` hits structural 0 df at `P>=0.95` because `nohp` removes `bp2 == T` behind `CTT/GTT`.
       - `SBS7a C>T`: `p23` (`+628.9 / +451.0`, `mixStrat +398.6` `5/5`; `p95`: `+121.7 / +374.3`), `m32` (`+411.9 / +2,661.4`; `p95`: `+149.5 / +1,116.9`), `m32` purity `||theta_odd||`: **`0.1292 -> 0.1795 -> 0.2255`**; single trinucs `TCC>T p23` (`+294.2 / +409.8` `5/5`), `TCA>T p95` (`+87.3 / +446.2` `5/5`), `TCC>T m32` (`+449.2 / +1,044.1` `5/5`).
       - `SBS13 C>G p23` (`+148.8 / +16.2` `5/5`; purity `0.3714 -> 0.4113 -> 0.4545`), `SBS2 C>T p23` (`p95`: `+34.0 / +11.3` `5/5`, purity `0.1676 -> 0.1880 -> 0.2540`), `SBS40 C>A p23` (`+54.0 / +48.6` `5/5`), `SBS1 C>T p23` (`+55.9 / +121.4` `5/5`; `p95`: `+11.9 / +53.5` `5/5`), `SBS17a CTT>C p23` (`+365.4 / +15.1` `5/5`).
       - `Robinson POLE` (`DEV`-only): `POLE C>T p23` (`+564.0 / +854.9`, `mixStrat +703.7`), `POLE C>A p23` (`+246.7 / +696.5`, `mixStrat +597.4`), `POLE TCT>A p23` (`+303.6 / +681.6` `6/6`), `POLE TCG>T p23` (`+238.8 / +144.2`).
  2. **`T11-S2` & `T11-S6` Test-Donor Marginal + `M2`-Orthogonalized AUCs (`donor_m2_cond_score`, Zero Pseudocount):**
     - **E7 zero-interaction control (`60` reps/arm):** old LLR gives `0.0000` (inverted), whereas `gamma_te` (`0.5206` at `N=320`, `0.4608` at `N=4,800`) and `Z_te` (`0.5194` / `0.4675`) return null `~0.50`.
     - **`PCAWG DEV` unseen-donor AUCs (`M2`-resampled zero-odd control AUCs in `0.4388–0.5379` across ALL `p70`/`p95` pairs):** `SBS17b vs SBS5`: `gamma/Z = 0.9718 / 0.9844` (`p95: 0.9530 / 1.0000`), `SBS17b vs SBS40`: `0.9255 / 0.9745`, `SBS13 vs SBS5`: `0.8515 / 0.8737`, `SBS7a vs SBS2`: `0.8527 / 0.9912`, `SBS7a vs SBS5`: `0.8090 / 0.9998`.
     - **`Robinson 2021` LOPO (all 8 cells/class reported; `M2` null controls `0.4719–0.5229`):** `C>A` (`gamma 1.000/1.000/1.000/0.854`, `Z 1.000/1.000/1.000/0.938`), `C>T` (`0.896/0.896/0.875/1.000`, `Z 0.896/0.896/0.875/0.979`), `T>G` (`1.000/0.979/1.000/0.708`, `Z 1.000/0.979/1.000/0.771` — prior `0.0000` inversion resolved!), `T>C` (`0.938/0.708/0.938/0.792`, `Z 0.917/0.562/0.896/0.750`).
  3. **`T11-S3`, `T11-S4`, `T11-S5`, `T11-S7`, `T11-S8`, `T11-S9`, `T11-S10`, `T11-S11`:**
     - SHA256-locked `VAL_DEV_PREREG.md` + `frozen_dev_params_v03.json` (`a86c982db601...`); documented `Hwang`/`Kucab`/`Zou` as `BURNED` (`SPLIT_PROTOCOL.md` §6); added `POLD1 K_eff` (`1.4–3.6`) & germline-genotype contrast wording; reported `T_even_cond` alongside `T_odd` and rank-1 `±1` signs; elevated 15-signature exploratory polarity correlation (`rho = +0.6214, p_perm = 0.0154, LOO = [0.5341, 0.7582]`, non-UV `rho = +0.6434, p = 0.024`); verified `300`-rep harder nulls (`p23_full 0.0333 [0.0182, 0.0603]`, `p23_nohd 0.0533 [0.0331, 0.0849]`); locked canonical PCAWG dedup `(donor, chrom, pos1, alt)`; committed `verify_polbar_integrity.py` and Opp cache SHA256 verification.
- **Submission Status:** **`CONFIRMATORY — AWAITING AUDIT (AUDIT 1 PASS 2)`** via `docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS2.md`.


---

## Entry 010 — 2026-12-06 — `[11_weft_polbar]` (`F01`) `v0.3b` — `AUDIT 1` Pass-3 Remediation (`T11-S12`–`T11-S17`)

- **Trigger:** Claude Fable's narrow Pass-2 NO-GO (`docs/audit/AUDIT_LOG.md` L2496–2643) closed 7+ Pass-1 steers (`T11-S2` for `gamma_te`, `S4`, `S5`, `S6` for Robinson, `S8`, `S9`, `S10`, `S11`) and accepted purity stratification (`H1b`) for `SBS17b T>G p23`, `SBS7a C>T m32`, `SBS13 C>G p23`, and `SBS2 C>T p23`, leaving 2 `[BLOCKING]` steers (`T11-S12`, `T11-S14`) and 4 `[WORDING]` steers (`T11-S13`, `T11-S15`–`S17`) — all `DEV`-only work.
- **Vault Seal Check:** `PCAWG VAL_DEV`/`nonPCAWG` and `1000G chr18`/`chr20` remain 100% sealed (`stat` confirms `chr18`/`chr20` access timestamps unchanged from `2026-12-04 19:20 / 20:02`).
- **`v0.3b` Fixes & Verification (`v03b_polbar_audit1_pass3.py` `1165.0s`, `v03b_e13_e14_gamma_calibration.py` `105.5s`, `run_val_dev_audit2.py --split discovery` `234.2s`, `verify_polbar_integrity.py` `6/6` PASS, internal review `8ee57e02`):**
  1. **`T11-S12` Exact `M2`/`M3` Convergence, Nestedness Assertion, Extended Oracle Panel, & Honest Framing:**
     - Replaced `fit_nested_flex` & `donor_m2_cond_score` inner loops with exact vectorized `ipf_profile_exact` (`tol=1e-12`) + L-BFGS-B analytical envelope-theorem gradient (`l2_reg = 0.02` in `fit_nested_flex`). Across **`961` `(M3, mixG)` training fits** in `v03b` (+ `90` in the `discovery` dry-run), **`min(train LL_nobs(M3) - LL_nobs(mixG)) = +0.000700`**, **`0` failures** (fixing E10's `-29..-35` under-convergence artifact).
     - Ran all `14` E6/E11/fixed-E12/`PURE_M3` scenarios through `run_5fold_mix_cv` (`40 donors x 5,000` SNVs/rep, `6` reps): `E6_70pct_same_T` drops to `0/6` (`M3-mixG = -2.62`), fixed `E6_70pct_diff_G_nohd_fixed` (sampled directly from `p23_nohd`) gives `M3-M2 = +106.19`, `M3-mixG = -0.23` (`1/6`; old `+576/-836` artifacts withdrawn), while `E11` mirages with `RC-even` (`70/90/95%`) or 3 additive components (`60/25/15`, including single trinuc `CTT`) pass `M3-mixG > 0` at `4/6–6/6`.
     - Accordingly, withdrew `M_mix2_global` as a general mixture discriminator (describing `M3 - mixG` only as testing whether the global `(+2,+3)` interaction deviates from two-component rank-one-mixture form) and designated **purity stratification (`H1b`)** as the mixture discriminator (E15 shows additive and `additive+RC-even` mirages collapse to `R_proj = 0.06–0.08` at `0.975` purity while genuine `RC-odd` retains `1.31 -> 1.27`).
  2. **`T11-S13` & `T11-S14` Locked `VAL_DEV_PREREG.md`, Frozen Runner, Matched-Donor Purity, & Zero-Parameter Transfers:**
     - Matched-donor (`D_95`) purity retention projecting onto frozen `DEV` unit vector `u_ref` (eliminating composition shift and small-`N` norm inflation; paired bootstrap `B = 1,000`) clears `>= 0.85` on all 4 `H1b` arms: `SBS17b T>G p23` (`M=28, R_proj = 1.0519 [1.0208, 1.0761]`), `SBS7a C>T m32` (`M=25, R_proj = 1.1675 [0.8299, 1.3684]` vs unmatched `1.389`), `SBS13 C>G p23` (`M=10, 0.9835 [0.8673, 1.0122]`), and `SBS2 C>T p23` (`M=6, 0.9729 [0.9229, 1.0330]`); all `14` non-structural `P >= 0.95` arms reported including the 3 that fall (`SBS7a C>T p23` `0.7312`, `SBS5 T>A m32` `0.6772`, `SBS40 C>A p23_nohd` `0.4951`); `P >= 0.99` excluded and `SBS17a` withdrawn from anti-mixture claims.
     - Exported `pcawg_prereg_h1a_eta_odd` (7 arms), `pcawg_prereg_h1b_u_ref` (4 arms), `pcawg_prereg_h1c_eta_odd` (5 clean non-`SBS17a` single-trinuc arms, fixed denominator `5`), and bilateral `pcawg_prereg_h2_delta` (including `SBS40 T>G`) in `frozen_dev_params_v03b.json` (`bc814878...`).
     - Committed hash-locked `run_val_dev_audit2.py` (`322139dd...`, refusing `--split validation` without `--confirm-audit1-go`); `--split discovery` dry-run reproduces `v0.3b` cleanly (`H1a 7/7`, `H1b 4/4`, `H1c 5/5`, `H2 4/4`, `H3 rho=+0.6214 PASS`, `H4 chr22 5/5 > +5.0`). Closed all 5 undefined PREREG clauses and added explicit Failure Decision Map.
  3. **`T11-S15` `gamma_te` ONLY Headline & `T11-S17` Verifier/Code Fixes:**
     - Removed `Z_te` from all pass rules/headlines; ran E13 (`6` independent 240-donor cohorts = `1,440` donors/arm/burden: `N=200: 0.5133 [0.4921, 0.5349]`, `N=1,000: 0.5075 [0.4871, 0.5283]`, `N=4,800: 0.4964 [0.4745, 0.5186]`, `N=20,000: 0.4855 [0.4654, 0.5067]`) and E14 (`bio_norm015 20k vs 300`: `gamma_te = 0.4774 [0.4192, 0.5366]` vs `Z_te = 0.9996`, disclosing small-`N=300` `1/I_cond` upward mean shift at strong amplitude `0.4317 [0.3756, 0.4877]`).
     - Fixed `POLD1 T>C TCT` -> `CTT`/`TTT` `m32`, cached `opp_p23_full` check in `chr22` transfer, live `||u_ex|| = 9.895e-08` at `theta_even=1.2`, scalar+list blowup audit across all 7 JSONs, and internal review (`8ee57e02`) fix decoupling E13 6-direction cohorts cleanly.
- **Submission Status:** **`CONFIRMATORY — AWAITING AUDIT (AUDIT 1 PASS 3)`** via `docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS3.md`.


---

## Entry 011 — 2026-12-06 — `[11_weft_polbar]` (`F01`) `AUDIT 2` (`PCAWG VAL_DEV` + `1000G chr18`) + `T11-S18` Nested-Set `H1b` Oracle

- **Trigger:** Claude Fable granted **GO on unsealing `PCAWG VAL_DEV` (`split == "validation"`) + `1000G chr18` for `AUDIT 2`** (`docs/audit/AUDIT_LOG.md` L2645–2740) with conditions `T11-S18`–`T11-S21`; O.J.R. authorized execution.
- **Lock & `VAULT_FINAL` Seal Check (`T11-S21`):** All Pass-3 files and reference caches (`e408585f`) verified byte-identical before and after execution (`run_val_dev_audit2.py` SHA256 `322139dd...`, `frozen_dev_params_v03b.json` `bc814878...`, `VAL_DEV_PREREG.md` `e951488e...`). `1000G chr20` (`VAULT_FINAL`) remained 100% untouched before and after (`stat` `Access: 2026-12-04 20:02:26.429868377 +0000`), and `nonPCAWG` was never queried.
- **Single Locked `VAL_DEV` Execution (`run_val_dev_audit2.py --split validation --confirm-audit1-go`, `165.1s`, exit 0 -> `val_dev_audit2_results.json` SHA256 `9d3ad529...`; `910` active donors, `2,545,548` SNVs `P>=0.70`, `610,568` `P>=0.95`, `89` train nestedness checks `min = +3.089837`, `0` failures):**
  - **`H1a` (`7/7` PASS, rule `>=6/7`):** Frozen-`DEV` transfer `tx`: `SBS17b T>G__p23` `+2584.50 (5/5, cos=1.0000)`, `SBS7a C>T__p23` `+229.94 (5/5, cos=0.9912)` *(carries purity-loss caveat per `T11-S19`)*, `SBS7a C>T__m32` `+395.60 (5/5, cos=0.9771)`, `SBS13 C>G__p23` `+108.74 (5/5, cos=0.9959)`, `SBS2 C>T__p23` `+63.62 (4/5, cos=0.9973)`, `SBS40 C>A__p23` `+47.98 (5/5, cos=0.9984)`, `SBS1 C>T__p23` `+83.21 (5/5, cos=0.9924)`.
  - **`H1b` (`3/4` PASS, rule `>=3/4` — matched-donor `D_95` purity retention):**
    - `SBS17b T>G__p23` (`M=27`, `share95=0.6404` vs `DEV 0.6302`): **`R_proj = 1.0488 [1.0218, 1.0794]`** -> **PASS**.
    - `SBS13 C>G__p23` (`M=7`, `share95=0.8630` vs `DEV 0.9292 > 0.90` lower-power): **`R_proj = 0.9941 [0.8821, 1.0612]`** -> **PASS**.
    - `SBS2 C>T__p23` (`M=4`, `share95=0.8404` vs `DEV 0.9377 > 0.90` lower-power): **`R_proj = 0.9621 [0.6148, 1.0371]`** -> **PASS**.
    - **`SBS7a C>T__m32` (`M=23`, `share95=0.2715` vs `DEV 0.3684`): `R_proj = 0.7092 [0.5364, 0.8922]` -> FAIL (`< 0.85`).** Per `T11-S19`, the anti-mixture claim is withdrawn from `SBS7a C>T__m32` and restricted strictly to the 3 arms clearing `H1b` on both `DEV` and `VAL_DEV` (`SBS17b T>G__p23`, `SBS13 C>G__p23`, `SBS2 C>T__p23`).
  - **`H1c` (`5/5` PASS, rule `>=4/5`, fixed denom `5`):** `SBS17b_CTT>G p70` `+1668.69 (5/5)`, `SBS17b_CTT>G p95` `+1176.26 (5/5)`, `SBS7a_TCC>T p23` `+76.64 (5/5)` *(purity-loss caveat)*, `SBS7a_TCC>T m32` `+374.90 (5/5)` *(failed `H1b`)*, `SBS13_TCA>G p23` `+71.35 (5/5)`.
  - **`H2` (`4/4` PASS, `gamma_te_AUC` ONLY, frozen-`DEV` bilateral `delta_dev`):** `SBS17b_vs_SBS5__T>G` `0.9329 [0.8919, 0.9687]` (`M2 0.4970`), `SBS17b_vs_SBS40__T>G` `0.9086 [0.8564, 0.9524]` (`0.5272`), `SBS13_vs_SBS5__C>G` `0.8357 [0.7575, 0.9032]` (`0.4838`), `SBS7a_vs_SBS2__C>T` `0.9074 [0.8148, 0.9792]` (`0.5141`, carries `SBS7a` purity-loss caveat).
  - **`H3` (`FAIL`, `pass=False` — Failure Decision Map triggered):** `15`-sig `spearman_rho = 0.3250` (`p_one_perm_5000 = 0.11338`, `p_two_perm_5000 = 0.22875`; `12` non-UV `rho = 0.2727`, `p_two = 0.3911`). Exploratory intergenic-polarity vs intragenic-TSB correlation claim **withdrawn cleanly**.
  - **`H4` (`1000G chr18`, `5/5` PASS `> +5.0` nats):** `C>G p23 +38.63`, `C>T p23 +32.11`, `C>A p23 +91.67`, `T>A m32 +123.61`, `T>G p23 +94.70`.
- **`T11-S18` Nested-Set Synthetic `H1b` Oracle-Fail (`v03b_h1b_nested_oracle_fail.py`, `1411.62s`, zero Pass-3 edits -> `v03b_h1b_nested_oracle_fail.json` SHA256 `7a3d42d7...`):**
  - Calibrated nested construction (`c70_d = c95_d + low_d` matched to empirical `DEV` donor counts, `16` reps × `2` mixture forms = `32` null draws/arm) shows additive/`add+RCeven` mixtures lose purity via nested dilution to **`R_proj = 0.35–0.75`** (`SBS17b`: `0/32` (`mean 0.682/0.688`), `SBS7a m32`: `0/32` (`0.360/0.354`), `SBS13`: `4/32` (`0.749/0.723`), `SBS2`: `5/32` (`0.680/0.785`)) vs **`1.01–1.11` (`64/64`)** for genuine `RC-odd` — superseding E15's low `0.06–0.08` unnested benchmark.
- **Post-Run Verification & Internal Review (`da09e277`):** Unmodified `verify_polbar_integrity.py` passed (`6/6` suites), and independent internal review `da09e277` verified byte-identity of all Pass-3 locked files, unchanged `chr20` `atime`, `0` NaN/Inf/blowups, exact PREREG parity, and nested oracle math (**`CLEAN / ZERO P0–P1 BUGS FOUND`**).
- **Submission Status:** **`CONFIRMATORY — AWAITING AUDIT (AUDIT 2)`** via `docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_2.md`.


---

## Entry 012 — 2026-12-07 — `[12_weft_qec .. 16_weft_pepbind]` — Tier-2 Intake: QEC Syndromes + Top-4 Bilinear-Projection WEFT Starter Tracks

- **Trigger:** Filed at O.J.R.'s request following cross-domain QEC + Bilinear-Projection WEFT adversarial feasibility sweep (12 domains audited; 4 killed and logged in graveyard).
- **Files Added/Updated (Strictly Inside `workspaces/tier2_lab/`):**
  - Intake summary & graveyard: [`IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`](IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md)
  - 5 starter track folders with `BRIEF.md` + `scripts/`, `results/`, `splits/` scaffolds:
    1. [`12_weft_qec/BRIEF.md`](12_weft_qec/BRIEF.md) — Native `weft v1.0` $2 \times A^k$ IPF (`Hardware vs. Stim DEM` pure order-3 crosstalk & $A=3$ leakage cascades; non-decoder-audit).
    2. [`13_weft_ecg/BRIEF.md`](13_weft_ecg/BRIEF.md) — Physically rank-3/5 Dower 3D cardiac dipole (`VCG`) bilinear interaction maps & clinical `dd` (`PTB-XL` / `MIMIC-IV-ECG`).
    3. [`14_weft_msms/BRIEF.md`](14_weft_msms/BRIEF.md) — Exact uncollapsed-1D ($A=20$) + $d=5$ gas-phase biophysical bilinear on synthetic `ProteomeTools` peptides & same-peptide HCD/CID/ETD `dd`.
    4. [`15_weft_atmo/BRIEF.md`](15_weft_atmo/BRIEF.md) — Exact Navier–Stokes primitive $(T,q,u,v,\omega)$ vertical-column bilinear couplings & regime `dd` (`IGRA v2` / `ERA5`).
    5. [`16_weft_pepbind/BRIEF.md`](16_weft_pepbind/BRIEF.md) — Uncollapsed-1D ($A=20$) + $d=5$ VHSE bilinear on pMHC-I `EL vs BA` `dd` (with `11_weft_polbar`-style `M_mix2` sub-motif barrier) & single-enzyme kinome/protease cooperativity.
  - Updated [`STATUS.md`](STATUS.md) and [`README.md`](README.md).
- **Governance Compliance:** All 5 starter tracks strictly exclude black-box model residual auditing (`AGENTS.md` §2.1), zero CRISPR, zero nucleosome phasing, zero root-file edits, and start at `v0.0` (`STARTER / PENDING TIER-2 PRE-EXEC EVALUATION`) pending Tier-2 pre-exec evaluation (`AGENTS.md` §1) and `v0.1` synthetic oracle-fail gates before touching any real data.


---

## Entry 013 — 2026-12-08 — `[11_weft_polbar]` (`F01`) `VAULT_FINAL` Pre-Unseal Packet (`T11-S22`–`T11-S25`, Zero Vault I/O)

- **Trigger:** Claude Fable issued **GO on `AUDIT 2` (`VAL_DEV` replication)** while gating `VAULT_FINAL` (`nonPCAWG` WGS + `1000G chr20`) on a dedicated Pre-Unseal Check (`T11-S22`–`T11-S25`, `docs/audit/AUDIT_LOG.md` L2893–3000).
- **`VAULT_FINAL` Seal Attestation (`T11-S21`/`S22`):** ZERO files inside `/home/oliver/code/WEFT/data/nonpcawg/` or `1000g_30x_chr20.annotated.vcf.gz` were opened, listed, or hashed; `chr20` `stat` remains `Access: 2026-12-04 20:02:26.429868377 +0000`; all Pass-3 and `AUDIT 2` locked files remain byte-identical.
- **1. Emulated `nonPCAWG` Posterior & Filter Bridge Validation ([`v04_validate_nonpcawg_bridge_on_pcawg.py`](11_weft_polbar/scripts/v04_validate_nonpcawg_bridge_on_pcawg.py) -> [`v04_nonpcawg_bridge_validation.json`](11_weft_polbar/results/v04_nonpcawg_bridge_validation.json), `290.9s`):**
  - Reconstructed 96-channel $W$ strictly from `PCAWG DEV`, ignored all PCAWG-specific MAF flags, and evaluated `Accuracy >= 0.70`, `sum(SBS43..60)/tot <= 0.05`, Bayes posterior `P >= 0.70`/`0.95`, `hg19` `valid11` uppercase mask + ref check, canonical `(sample, ch, pos1, alt)` dedup, same-sample `min_dist >= 10 bp`, sample cluster unit on `DEV` (`discovery`) and `VAL_DEV` (`validation`):
  - **Concordance:** `DEV`: `P>=0.70` prec `0.9896` / rec `0.9889` (`Jaccard 0.9787`), `P>=0.95` prec `0.9956` / rec `0.9902`; `VAL_DEV`: `P>=0.70` prec `0.9906` / rec `0.9852` (`Jaccard 0.9762`), `P>=0.95` prec `0.9961` / rec `0.9860`.
  - **20/20 Exact Pass/Fail Parity:** `DEV` (`H1a 7/7`, `H1b 4/4`, `H1c 5/5`, `H2 4/4`) and `VAL_DEV` (`H1a 7/7`, `H1b 3/4` with `SBS7a C>T__m32` still failing at `R_proj = 0.7272 [0.5462, 0.9393]`, `H1c 5/5`, `H2 4/4`), with matching matched-bin `1 - P` contamination (`SBS17b 0.0241 vs 0.1416`, `SBS7a 0.0172 vs 0.1856`, `SBS13 0.0119 vs 0.0973`, `SBS2 0.0220 vs 0.1058` on `VAL_DEV`).
- **2. Subsampling Power Certificates (`DEV + VAL_DEV`) & Fable Optional Rule Decision ([`v04_power_certificates_dev_val.py`](11_weft_polbar/scripts/v04_power_certificates_dev_val.py) -> [`v04_power_certificates_dev_val.json`](11_weft_polbar/results/v04_power_certificates_dev_val.json), `494.4s`):**
  - `H1a` `K_80` (`N_80`): `SBS17b` `7` (`14.8k`), `SBS7a p23/m32` `5` (`171k–197k`), `SBS13` `25` (`16.6k`), `SBS2` `25` (`19.2k`), `SBS40` `100` (`32.3k`), `SBS1` `200` (`44.6k`). `H1c` `K_80`: `SBS17b CTT>G p70/p95` `10`/`5` (`12.9k`/`13.7k`), `SBS7a TCC>T p23/m32` `25`/`5`, `SBS13 TCA>G p23` `25` (`6.4k`). `H2` `n_per_class_80`: `10 / 15 / 40 / 30` per class.
  - `H1b` Base vs Fable (`R_proj_ci_lo > max_mix_expected_R`) power: at `M=4`, `SBS2` genuine power drops `1.000 -> 0.767` due to top-heavy donor concentration, and `SBS13` has `0.367` under both; at **`M >= 7, K_eff >= 3.0`**, both rules achieve `1.000` (`SBS17b`, `SBS2`) and `0.800–1.000` (`SBS13`) with `0/32` mixture FPR in pooled geometry while closing E24's small-`M` equal-donor false passes. **Per O.J.R. approval, locked `M >= 7, K_eff >= 3.0` floor + Fable `CI_lo > max_expected_R_proj` rule on `H1b`.**
- **3. Locked Vault Pre-Registration, Runner, & `T11-S23`–`S25` Wording Remediation:**
  - Locked [`run_vault_final_audit3.py`](11_weft_polbar/scripts/run_vault_final_audit3.py) (`ffabeea6...`) + [`VAULT_FINAL_PREREG.md`](11_weft_polbar/splits/VAULT_FINAL_PREREG.md) (`2fe0688c...`). Exact regression verified (`0` JSON diff vs committed `discovery` dry-run & `VAL_DEV` JSONs excluding `elapsed_sec`; seal & no-overwrite guards tested; runtime oracle helper unit-tested; `verify_polbar_integrity.py` `6/6` PASS; internal review `71665af0` **CLEAN / ZERO P0–P1 BUGS**).
  - Applied `T11-S23`–`S25`: updated `STATUS.md` & root [`AUDIT_STATE.md`](../../AUDIT_STATE.md) with `M`, `K_eff`, `top_share` on `H1b` arms, scoped `SBS17b` margin separately from APOBEC (`SBS13`/`SBS2`), kept `H1c` & `H2` strictly outside anti-mixture claims, corrected `T11-S24` oracle family names (`mix_add_rceven_vs_flat`, `mix_opposite_additive` via `brentq`, 1 seed × 16 reps at `DEV` geometry, citing Fable E24 for `VAL_DEV` & dropping `0.06–0.08`), disclosed `1000G` shared individuals (`chr22`/`chr18`/`chr20`), and paired `DEV` `H3` `rho=0.621` with `VAL_DEV` `0.325 (p=0.113, withdrawn)`.
- **Submission Status:** **`CONFIRMATORY — AWAITING VAULT_FINAL PRE-UNSEAL CHECK`** via [`docs/audit/HANDOFF_11_WEFT_POLBAR_VAULT_PREUNSEAL.md`](../../docs/audit/HANDOFF_11_WEFT_POLBAR_VAULT_PREUNSEAL.md).

---

### Entry 014 (`11_weft_polbar`) — `2026-12-08`: `VAULT_FINAL` (`AUDIT 3`) One-Shot Execution (`nonPCAWG` + `1000G chr20`)

- **Pre-Unseal Authorization & Locked Artifacts:** Executed once under Claude Fable's `Pre-Unseal GO` (`docs/audit/AUDIT_LOG.md`, bound by `T11-S26`–`T11-S29`) and O.J.R.'s approval (`"yes let's proceed!"`), without touching any locked script, parameter file, or pre-registration:
  - Locked runner [`run_vault_final_audit3.py`](11_weft_polbar/scripts/run_vault_final_audit3.py) (`ffabeea6009ccec27a41d8835a14d9795163336cd028c2a867fcc33e9428f6ce`) + [`VAULT_FINAL_PREREG.md`](11_weft_polbar/splits/VAULT_FINAL_PREREG.md) (`2fe0688c...`) + [`frozen_dev_params_v03b.json`](11_weft_polbar/results/frozen_dev_params_v03b.json) (`bc814878...`).
  - Pre-run digests [`vault_final_audit3_prerun_digests.txt`](11_weft_polbar/results/vault_final_audit3_prerun_digests.txt) (`14/14` SHA256s verified on `/home/oliver/micromamba/envs/chimera/bin/python` `3.12.16`, numpy `2.5.5`, scipy `1.18.1`, pandas `3.1.2`, `ASSERTIONS_PASSED=1`).
  - One-shot run (`OMP/OPENBLAS/MKL=2`, `--split vault_final --confirm-audit2-preunseal-go`, `1188.4s`, exit `0`): [`vault_final_audit3_stdout.log`](11_weft_polbar/results/vault_final_audit3_stdout.log) + [`vault_final_audit3_results.json`](11_weft_polbar/results/vault_final_audit3_results.json).
  - Raw vault commit BEFORE analysis (`T11-S28`): **`VAULT_RAW_COMMIT=a54130e04f2da7690419e3100d093be7006e2495`** (`0` NaN/Inf, `nestedness_audit` `90/90` checks `min=+4.649731`, `failures=0`).
  - Post-run internal integrity review (`ff339f7f`): **`CLEAN`** (`14/14` pre-run digests OK, `7/7` runtime SHA256s + `SPLIT_TSV` OK, `8/8` stdout lines match JSON verbatim, all PREREG booleans verified, [`verify_polbar_integrity.py`](11_weft_polbar/scripts/verify_polbar_integrity.py) `6/6` PASS).
- **Upfront `nonPCAWG` Sample QC, Parse & Donor-Multiplicity Check (`T11-S29`):**
  - Exposure rows: `1,865` -> `-149` PCAWG overlap -> `-13` `Accuracy < 0.70` -> `-114` `SBS43..60 > 0.05` = **`1,589` clean samples** (`1,589` unique names; `0` spanning multiple cancer-type/DOI/build pairs) -> **`1,419` active post-MAF** (`170` with 0 surviving autosomal `hg19/GRCh37/hs37d5` SNVs, including `286,190` `GRCh38` lines in `WGS_Other.20180413.simple.gz` excluded by `ALLOWED_HG19_BUILDS`).
  - Lines parsed: `28,717,344`; `n_ref_ok = 11,239,392`, **`n_ref_mismatch = 9,616` (`0.0855%`)** (minor reference discrepancy cleanly dropped; NOT a strand/build failure); `n_mindist_lt10_dropped = 50,651`; `P>=0.70` SNVs = `7,573,381`; `P>=0.95` SNVs = `2,015,966`.
  - Purity strata in `nonPCAWG` are **emulated** from sample exposures + COSMIC v3 `W` (`PCAWG` concordance only, per Fable `E26`). Cluster unit = `sample` (no explicit donor column in `WGS_Other.simple.gz`); identifier-stem heuristic finds `15` multi-sample donor pairs across all `1,589` clean samples (`288033AML/MDS`, `461282AML/MDS`, `SJHGG019_E/S`, `12` `SJLGG*_D/parent`), **`0` inside `H1b P>=0.95` cohorts**, and `1` pair (`SJHGG019_E/S`) inside `SBS40 C>A P>=0.70`.
- **Complete `VAULT_FINAL` Outcomes:**
  - **`H1a` (`6 / 7` PASS, `pass=True`):** `SBS17b T>G__p23` (`K=97 vs K_80=7`, `+2085.41 5/5, tx +2077.94, cos=0.9996`), `SBS7a C>T__p23` (`K=116 vs 5`, `+2260.91 5/5`, carries `DEV 0.731` purity-loss caveat), `SBS7a C>T__m32` (`K=116 vs 5`, `+1565.90 5/5`, carries `VAL_DEV 0.709` non-retention caveat), `SBS13 C>G__p23` (`K=240 vs 25`, `+449.92 5/5`), `SBS2 C>T__p23` (`K=263 vs 25`, `+194.01 5/5`), **`SBS40 C>A__p23` FAILED (`K=203 > K_80=100`, `N=45,222`, `+8.20 3/5`, `tx +13.51 3/5`, `mixG +40.61 5/5` -> non-replicated on `nonPCAWG`, narrowed/withdrawn per PREREG Failure Map)**, `SBS1 C>T__p23` (`K=1,198 vs 200`, `+98.78 5/5`).
  - **`H1b` (`3 / 3` Claim Arms PASS, `pass=True`, locked rule `M>=7, K_eff>=3.0` + `R_proj_ci_lo > max_expected_R_proj`; compare locked-rule `DEV 2/3` & `VAL_DEV 1/3`):**
    1. `SBS17b T>G__p23` *(separate high-margin primary claim)*: `M=32, K_eff=17.51, top=0.1156, share95=0.6384, c95=0.0227, c70_95=0.1322`, `tx_ok=True (+1079.66 5/5; not anti-mixture)`, `alpha95=0.68333 [0.6433, 0.7239]`, **`R_proj = 1.0473 [1.0205, 1.0767]` > `max_expected_R_proj = 0.6825`** (`0/16, 0/16` runtime oracle passes) -> **Case `(d)` PASS**.
    2. `SBS13 C>G__p23` *(APOBEC)*: `M=57, K_eff=18.61, top=0.1424, share95=0.8976, c95=0.0151, c70_95=0.0984`, `tx_ok=True (+307.48 5/5; not anti-mixture)`, `alpha95=0.31892 [0.2882, 0.3468]`, **`R_proj = 1.0399 [1.0084, 1.0906]` > `max_expected_R_proj = 0.7300`** (`1/16, 0/16` runtime oracle passes; Fable `E28` locked power `0.355@M=7` / `0.955@M=12` / `1.00@M>=15`; Fable `E29` mixture FPR `2.5–6.5%` `add+RCeven vs flat`, `0.5–1.0%` `opposite_additive`) -> **Case `(d)` PASS**.
    3. `SBS2 C>T__p23` *(APOBEC — **25/25 (`100%`) active `P>=0.95` overlap with `SBS13`, NOT an independent APOBEC donor replication**; `SBS17b` overlaps `1` `SBS13` and `0` `SBS2` sample)*: `M=25, K_eff=10.65, top=0.1972, share95=0.7903, c95=0.0251, c70_95=0.1193`, `tx_ok=True (+80.01 4/5; not anti-mixture)`, `alpha95=0.17985 [0.1532, 0.2070]`, **`R_proj = 0.9577 [0.8339, 1.0454]` > `max_expected_R_proj = 0.6514`** (`0/16, 0/16` runtime oracle passes; Fable `E28` locked power `0.775@M=7` / `0.955@M=8` / `1.00@M>=9`) -> **Case `(d)` PASS**.
    4. *Diagnostic non-claim (excluded from denom)* `SBS7a C>T__m32`: `M=111, K_eff=31.52, top=0.1155, share95=0.2605, c95=0.0151, c70_95=0.1615`, `tx_ok=True`, `alpha95=0.13692 [0.1176, 0.1545]`, `R_proj=1.0572 [0.8593, 1.2506]` > `0.2871` (`0/16, 0/16`) -> `pass=True` diagnostic only (does not reverse `VAL_DEV` `0.709` non-retention).
  - **`H1c` (`5 / 5` PASS, direction persistence above `M2`, NOT anti-mixture):** `K=97 vs 10` (`+1363.46`), `K=32 vs 5` (`+963.77`), `K=115 vs 25` (`+1354.45`), `K=115 vs 5` (`+1828.89`), `K=240 vs 25` (`+289.46`).
  - **`H2` (`4 / 4` PASS, `gamma_te` ONLY, classifier replication, NOT anti-mixture):** `SBS17b_vs_SBS5` `0.9593 [0.9210, 0.9888]` (`n=(67,92) vs 10`), `SBS17b_vs_SBS40` `0.8938 [0.8094, 0.9644]` (`(67,26) vs 15`), `SBS13_vs_SBS5` `0.8275 [0.7689, 0.8765]` (`(121,121) vs 40`), `SBS7a_vs_SBS2` `0.9194 [0.8749, 0.9557]` (`(115,129) vs 30`; `SBS7a` purity caveat); `M2_ctrl = 0.4938–0.5256`.
  - **`H3`:** `OMITTED_WITHDRAWN_POST_VAL_DEV` (`DEV 0.6214` -> `VAL_DEV 0.3250, p=0.11338`).
  - **`H4` (`1000G chr20`, same `1000G` individuals as `chr22`/`chr18`, third independent chromosome, `5 / 5` PASS `> +5.0` nats):** `C>G__p23` `+49.66`, `C>T__p23` `+13.57`, `C>A__p23` `+57.95`, `T>A__m32` `+86.99`, `T>G__p23` `+72.84`.
- **Submission Status:** **`CONFIRMATORY — AWAITING AUDIT (AUDIT 3)`** via [`docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_3.md`](../../docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_3.md).

---

### Entry 015 (`11_weft_polbar`) — `2026-12-08`: `AUDIT 3` VERIFIED & `T11-S30`–`T11-S32` Cleanup -> Graduated to Mode C

- **External Audit Outcome ([`docs/audit/AUDIT_LOG.md`](../../docs/audit/AUDIT_LOG.md) L3920–4010, commit `4aedf63`):** Claude Fable issued **`VAULT_FINAL` replication VERIFIED (`H1a` 6/7, `H1b` 3/3, `H1c` 5/5, `H2` 4/4, `H4` 5/5 under locked pre-registration). Confirmatory record closed; Track 11 cleared to graduate to Mode C once `T11-S30` is fixed.** Independent `relatime` timestamp check (`E30`: `WGS_Other.simple.gz` / CSVs / `chr20` read at `12:47:16.55 UTC`, matching `13:07:04.95 - 1188.4s`), looser stem-overlap check (`E33`: `0` retained `PCAWG` overlaps), and cohort-composition check (`E34`) confirmed strict one-shot integrity.
- **Steer Cleanup (`T11-S30`–`T11-S32`, zero raw vault artifacts touched):**
  - **`T11-S30` `[BLOCKING]`:** Corrected the two mis-transcribed digest tails in [`HANDOFF_11_WEFT_POLBAR_AUDIT_3.md`](../../docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_3.md) §1 to verbatim `sha256sum` values (`vault_final_audit3_stdout.log` `10b0131786c310db15a500c85428fb9efa5e9022b0dc01c198314dd8429eec92`, `vault_final_audit3_results.json` `787b84c4249db280ba7061999dca4939b3c88e63ca6fec9c82b5de1bc77689b7`) and corrected `SBS17b_CTT>G__p23__p70` `top` share in §3.3 from `0.0951` to **`0.1143`**.
  - **`T11-S31` `[WORDING]`:** Cited Fable `E32`/`E33`/`E34` for exposure funnel (`1,865 -> 1,589`), `15` donor-stem pairs (`0` inside `H1b` cohorts), `SBS2 ⊂ SBS13` (`26/26` pre-MAF) / `SBS17b ∩ SBS13 = 1` (`pfg144T`), `0` retained `PCAWG` stems, and study composition; dropped unscripted build line counts and unverified `GRCh38` / inactive attributions from `HANDOFF`, `STATUS.md`, and `AUDIT_STATE.md`; noted any further `nonPCAWG`/`chr20` check is post-hoc exploratory.
  - **`T11-S32` `[WORDING]`:** Scoped `H1b` explicitly as **two independent signals, not three**, each dominated by one study (`E34`: primary **`SBS17b`** [`20` stomach `pfg...T`, `9` oesophagus, `2` breast, `2` pancreas]; coupled **`SBS13`/`SBS2`** APOBEC [`52/58` breast, `51` `PD...a`; `SBS2` strict subset w/ thinnest margin `CI_lo 0.834 < max_draw 0.843` though `> 0.651` `max_exp`]), kept all three anti-mixture qualifiers + non-independent COSMIC labels, stated `SBS40 C>A__p23` (`K=203 vs 100`, `N=45,222 vs ~32,300`) as an adequately powered non-replication, and bounded `H4` strictly as direction above `M2` on `chr20` (`T>G__p23` vs `mixG` = `-10.81`) in the same `1000G` individuals.
- **Status:** **`AUDIT 3 VERIFIED — GRADUATED TO MODE C`** (`VAULT_FINAL` burned; pending Mode C / joint manuscript decision with `~/code/weft-repair`).

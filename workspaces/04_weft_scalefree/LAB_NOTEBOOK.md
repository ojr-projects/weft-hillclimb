# Lab Notebook — `04_weft_scalefree` (`WEFT-ScaleFree`, Chat 5)

> **Exclusive log for Chat 5 (`workspaces/04_weft_scalefree/`).** Promoted from `workspaces/tier2_lab/` after clearing the 48h `v0.1` kill gate (`b0ab040`).

---

## Entry 001 — 2026-12-04 — `[04_weft_scalefree]` `v0.1` — 48h Kill Gate PASSED & Promoted to Standalone Workspace

- **Core Mathematical Construction:**
  - Exact enumeration of canonical $4 \times 4$ strict additive orders (`acm_cone.py`): **`K = 6,660`** canonical cones (cached in `scratch/04_weft_scalefree/canon_additive_orders_4x4.npy`), C vs Python parity `5.33e-15`, Chan/Welford zero-subtraction C PAVA (`_acm_pava_4x4.so`), exact lower-abort + active-bootstrap max-$T$ short-circuit (`0.75s` for full 190-pair `ACM envelope` single bootstrap — zero double bootstrap).
  - Unified Two-Tier Engine (`scalefree_engine.py`): **Tier 1 (`ACM-L2`)** with Doubly-Robust (AIPW) WEFT Marginalization ($\hat{\mu}_{ab}^{\text{DR}} = \bar{g}_{ab} + \sum_{n \in C_{ab}} \hat{\omega}_n^{\text{EB}}(Y_n - \hat{y}_n^{\text{oof}})$) + GMS/envelope single bootstrap; **Tier 2 (`GE-WEFT`)** cross-fitted $C^1$ quadratic I-spline SIM (24 knots, 20 damped Gauss-Newton iters) + inverse-SD stabilization + Neyman-orthogonal nuisance projection + HC2 wild bootstrap.
- **Post-Review `v0.1` Synthetic Gate (`results/v01_toy_gate.json`):**
  - **4 Adversarial Cone Boundaries (80 reps each):** `envelope` type-I = `0.025` (`B1_flat_apex`), `0.000` (`B2_row_cliff_flat_col`), `0.000` (`B3_equal_grid_ties`), `0.075` vs `plugin = 0.138` (`B4_70pct_dead_floor`).
  - **10 Nasty Monotonic Nulls (`N = 3,000, L = 20, 20 reps each = 200 total`):** `WEFT_ANOVA` hits `0.15–1.00` (`1.00` on 5/10 nulls); `Log_ANOVA` hits `0.10–1.00`; `Carlson_2x2` hits `1.00` on `N10` strong 2-clade LD; `ACM_noLD` hits `1.00` on `N10`; **`ACM_gms` & `ACM_envelope` hit `0.00` on ALL 10 nulls (`0/200` total FPs)**; `Unified_env` ($\alpha/2$) hits **`0.040` pooled (`8/200`)**.
  - **3 Planted Alternatives inside Curved Sigmoid:** `Alt1` WC crossover (`Carl=1.00, ACM_env=1.00, GE=1.00`); `Alt2` non-crossover double-cancellation (`Carl=0.00, ACM_env=1.00, GE=1.00`); `Alt3` order-preserving bilinear (`Carl=0.00, ACM_env=0.00, GE=1.00`).
- **Real-Data `DEV` Zeroing & Positive Control (`results/v01_real_dev_smoke.json`, `VAL_DEV`/`VAULT_FINAL` sealed in `splits/SPLIT_PROTOCOL.md`, zero manual `log()`):**
  - **Arm-1B `Psph_WGA_Dorado` (`N = 15,000` thinned `DEV`, 231 outer pairs):** `WEFT_ANOVA_raw = 60/231`, `Log_ANOVA = 9/231` → **`ACM-L2(gms) = 0/231`, `ACM-L2(env) = 0/231`, `GE-WEFT = 3/231`**.
  - **HARPE DPR `+17..+35` (`N = 15,000` `DEV`, 171 pairs, raw skewed score `[0, 21.8]`):** Shuffled null `min_p = 0.551 / 0.787`; 3-way partition = `5` Removable Global Curvature, `16` Shared-Link Order-Preserving (`GE-WEFT` only), **`5` Certified Non-Removable `ACM-L2` hits** (`5×` Carlson's `1` hit): `(+17,+18)`, non-adjacent `(+27,+29)`, `(+18,+19)`, `(+30,+31)`, `(+31,+32)`.
- **Internal Review (`3d7ed76c`):** Fixed Chan/Welford C PAVA cancellation (P0), frequency-centered `site_betas_folds` + midpoint `s_grid` (P1), Python fallback state return (P1), scale-invariant `zero_tol`, exact capped simplex, and winsorized variance fallback (P2); re-run cleanly post-fix.
- **Next (`v0.2`):**
  1. Port **Forward-Stagewise Step-Down SIM** (see `workspaces/06_weft_protdd/scripts/protdd_v01_gate.py`) into `GE-WEFT` to eliminate 1-pass Omitted-Epistasis Cascade off-target FWER (`0.70–0.75` on `Alt2`/`Alt3`, where `ACM-L2` already holds `0.00`).
  2. Tighten `B4_70pct_dead_floor` GMS snapping (bring `0.075` below `0.05`).
  3. Extend 12-variable Scott LP + PAVA to **$4^3$ 3-way epistasis** and climb full `HARPE DPR` (`N = 213k`) + `Wong 2018` 5'SS MPSA (`~/data/weft_shared/wong2018_loci`) on `DEV` head-to-head against Dunn & Anderson (2024/2026) and Carlson et al. (*PNAS* 2025).


---

## Entry 002 — 2026-12-04 — `[04_weft_scalefree]` `v0.2` — Step-Down `GE-WEFT`, $4^3$ 3-Way Scott LP + PAVA, and Full `DEV` Climb (`HARPE DPR 213k` + `Wong 2018` 5'SS MPSA)

- **Core Mathematical & Engineering Upgrades:**
  1. **Forward-Stagewise Step-Down SIM (`scalefree_engine.py`):** Ported sequential absorption into 4-letter `GE-WEFT` (`run_ge_weft_stepdown`) and Order-3 `GE-WEFT-3way` (`run_ge_weft_3way_stepdown`), powered by Gram-reduced exact NNLS (`max_err = 3.99e-14`), chunked low-RAM Gram + Cholesky re-orthogonalized Neyman frames (`orth_err = 4.44e-16`), exact `We^T @ xi` wild-bootstrap identity (zero `(N, B)` `float64` allocation), right-tail-only IRLS (`tail_ratio > 10.0`, `obs_w <= 1.0`), and chunked `JtJ` accumulation.
  2. **Plateau-Aware Cell-SE GMS Snapping (`_gms_snap_projection`):** Replaced pooled-only block SE with `max(se_pool, se_cell * sqrt(log(k_tot)))`, bringing all 4 adversarial cone boundaries (`B1`–`B4`, 120 reps each) strictly `<= 0.05` (`B4_70pct_dead_floor`: `plugin = 0.117` → `envelope = 0.042`).
  3. **$4^3$ Three-Way Scott LP + C-Accelerated PAVA (`acm_cone_3way.py`):** Implemented exact **12-variable Scott LP** for $\mathcal{M}_{\text{add}}(4^3)$ ($k=1$ vs $k\ge 2$) AND exact **37-variable Scott LP** for $\mathcal{M}_{\text{pair}}(4^3)$ (**true scale-free $k\le 2$ vs $k=3$ non-removability certificate**!), paired with a C/OpenMP multi-start Chan/Welford 64-cell PAVA + pattern-polish projector (`_acm_pava_3way.so`, `9.8 ms`/obs, `217.6 ms`/200-boot on 2 threads) and Doubly-Robust 64-cell WEFT LD-balancing.
- **Synthetic Verification Gate (`results/v02_synthetic_gate.json`):**
  - **Cone Boundaries (120 reps each):** `B1 = 0.033`, `B2 = 0.008`, `B3 = 0.000`, **`B4 = 0.042`** (vs `plugin = 0.117`).
  - **2-Way Cascade Elimination (`N = 3,000, L = 20, 20 reps`):** `Alt1` (`1-pass = 0.20 → SD = 0.10, Unif_SD = 0.05`), **`Alt2`** (`1-pass = 0.75 → SD = 0.05, Unif_SD = 0.05`), **`Alt3`** (`1-pass = 0.90 → SD = 0.05, Unif_SD = 0.05`) — all at `1.00` power! Right-tail-only IRLS holds `N07_mult_lognorm` at `0.05` (`Unif_SD = 0.00`).
  - **$4^3$ Three-Way Gate (`N = 6,000, L = 8, 56 triads, 15 reps`):**
    - `Null3B_strong_order2_leakage` (3 strong Order-2 pairs inside steep sigmoid, 0 Order-3): Oracle `phi1_GE3 = 1.00`, `ACM3_add(12-LP) = 1.00` → **`ACM3_pair(37-LP) = 0.00`** & **`GE3_seq_phi2 = 0.00`** (`0/15` FPs!).
    - `Alt3A_nonremovable_xor_triad`: Power **`ACM3_pair = 1.00`**, **`GE3_SD = 1.00`** | Off-target FWER: **`ACM3_pair = 0.00`**, `GE3_1p = 0.47 → GE3_SD = 0.07`.
    - `Alt3B_order_preserving_triad`: Power `ACM3_pair = 0.47`, **`GE3_SD = 1.00`** | Off-target FWER: **`ACM3_pair = 0.00`**, `GE3_1p = 0.73 → GE3_SD = 0.07`.
- **Full Real-Data `DEV` Climb (`results/v02_real_dev_climb.json`, `VAL_DEV`/`VAULT_FINAL` locked & sealed in `splits/SPLIT_PROTOCOL.md`):**
  - **Full `HARPE DPR` (`N_dev = 213,416`, `+17..+35`, raw skewed score `[0, 21.8]`, zero manual `log()`):**
    - **Order-2 (171 pairs):** `WEFT_ANOVA_raw = 137`, `Log_ANOVA = 105`, `Carlson(raw) = 35`, `Carlson(WEFT-bal) = 41`, `GE-WEFT Step-Down = 119` (`5` 1-pass FPs dropped, `5` masked pairs recovered), **`ACM-L2(env) = 49`** (`34.0s` total; `0` `acm_only_not_ge`). 3-Way Partition: `22` Removable Global Curvature, `70` Shared-Link Order-Preserving, **`49` Certified Non-Removable** (led by `(+17,+18)` `T = 962.0`, `(+18,+19)` `T = 714.5`, non-adjacent `(+27,+29)` `T = 557.7`).
    - **Order-3 ($4^3$, `min_active_cells = 64/64`, ~3,335 seqs/cell):** `ACM3_add(12-LP) = 17/17` contiguous 3-mers → **`ACM3_pair(37-LP)` certifies `3/17` genuine non-removable Order-3 triads**, all localized to the `+17..+21` DPR core: **`(+17,+18,+19)`** (`T = 317.8, p = 0.005`), **`(+19,+20,+21)`** (`T = 220.3, p = 0.015`), **`(+18,+19,+20)`** (`T = 216.6, p = 0.015`).
    - **5-Fold `DEV` CV $R^2$ Ladder:** Trivial GC/dinuc `0.15295` → Linear O1 `0.19230` → `SIM_O1` `0.19881` → `SIM + ACM_O2` **`0.30269`** (`+0.10388`) → `SIM + O2 + GE3_O3` **`0.30882`** (`+0.01121` from Order-3 above Order-2). Shuffled null: `GE min_p = 0.728`, `ACM_env min_p = 0.731`.
  - **`Wong 2018` 5'SS MPSA (`DEV` split, 3 contexts, bounded saturated PSI $\in [0, 1]$):**
    - `brca2_9nt_GU` (`N = 8,093`, `18.7%` ceil): Step-Down eliminates `10` 1-pass cascade FPs (`GE 17 → 7`; `ACM-L2 = 1` `[-1,+3]` vs `Carlson = 0`); 5-fold `DEV` CV $R^2$: `0.144` (GC/dinuc) → `0.305` (Lin O1) → `0.486` (`SIM_O1`) → **`0.794`** (7 Step-Down O2, `+0.308`) → **`0.863`** (3 Step-Down O3 triads `[-1,+3,+5]`, `[+4,+5,+6]`, `[-3,-2,-1]`, `+0.050` above all 21 O2 pairs); shuffled null `GE = 0.113`, `ACM = 0.473`.
    - `smn1_9nt_GU` (`N = 7,827`, `38.4%` ceil): **`ACM-L2(env) = 6/21`** (`[+3,+4], [-2,-1], [+5,+6], [-3,-1], [-3,+3], [-3,-2]`) vs `Carlson(raw) = 1/21` (`6×` gain); `SIM_O1 = 0.682` → `SIM + O2 = 0.798` (`+0.115`) → `SIM + O2 + O3 = 0.827` (`+0.043`); shuffled null `GE = 0.319`, `ACM = 0.114`.
    - `ikbkap_9nt_GU` (`N = 8,066`, `63.5%` dead floor `<= 0.05`): Active interior cells collapse to `2.0/16` (`ACM-L2 = 0`, `Carlson = 0` — empirical validation of Fatal-Flaw Fence #2!), yet `GE-WEFT` recovers `2` O2 pairs (`+0.108` `ΔR²`) and **`ACM3_pair(37-LP)` certifies `1/35` non-removable Order-3 triad `[-1,+3,+5]`** (`T = 161.8, p = 0.040`, matching `#1` `GE3` triad in `brca2`!). *Note for `v0.3`*: high-dim Order-3 `GE3_SD` overfit on `ikbkap`'s ~2,300 non-floor rows (`CV ΔR² = -0.142` as `Z_cur` grew `210 → 480` cols) — add an OOF-CV / effective-$N$ guard in `v0.3`.
    - `brca2_9nt_GUGC` (`N = 16,222`): Step-Down drops `11` cascade FPs (`17 → 6`), `ACM-L2 = 4` (all anchored at `-1`, reflecting the `GU`/`GC` mixture shift at `+2`); all shuffled nulls clean (`min_p = 0.692–0.977`).
  - **Arm-1B (`Psph_WGA_Dorado` `DEV`, 231 outer pairs, zero manual `log()`):** `WEFT_ANOVA_raw = 63/231`, `Log_ANOVA = 5/231` → **`ACM-L2(gms) = 0/231`**, **`ACM-L2(env) = 0/231`**, `GE-WEFT Step-Down = 3/231`.
- **Internal Code & Data Integrity Review (`6fef60ce`):** Caught and fixed P0 (`_gms_snap_64` inactive `W == 0` guard), P1 (`run_ge_weft_3way_stepdown` final SIM refit on `max_steps` + standardized hit-count reporting), and P2 (`pair_base >= 3*L` assertion + canonical pair normalization + unrounded `delta_R2`); all 5 unit/parity checks passed (`exit 0`).


---

## Entry 003 — 2026-12-04 — `[04_weft_scalefree]` `v0.3` — Stone's Throw Upgrade Complete & Frozen for `AUDIT 1`

- **Upgrades Applied:**
  1. **Strict OOF-CV MSE Guard (`oof_cv_guard=True` + adaptive ridge `max(ridge_init, 0.05 * P)`) in `run_ge_weft_3way_stepdown`:** Prevents 27-df Order-3 absorption from degrading out-of-fold MSE on heavily floor-censored loci. On `ikbkap_9nt_GU` (`63.5%` floor), Order-3 Step-Down now halts cleanly at `2/35` triads (`[-3,-2,+5]`, `[-2,+3,+4]`) and raises 5-fold `DEV` CV $R^2$ from `0.82327 → 0.83318` (**`+0.00990`**, vs. `-0.14218` in `v0.2`).
  2. **Arm-1B `Psph_WGA_Dorado` `GE-WEFT` `3/231` Hit Identity:** All `3/3` hits are immediately adjacent (`sep = 1`) downstream dinucleotides (`[+8,+9]` `T = 47.35, p = 0.0040`, `[+9,+10]` `T = 39.91, p = 0.0040`, `[+5,+6]` `T = 35.16, p = 0.0159`) — real nanopore helicase/reader nearest-neighbor stacking with **`0/211` non-adjacent false positives** (while `WEFT_ANOVA_raw = 63/231` and `ACM-L2(env) = 0/231`).
  3. **Full End-to-End Clean Re-Run (`results/v02_real_dev_climb.json`, `1312.2s`):** Incorporates reviewer `6fef60ce` P0/P1/P2 fixes + OOF-CV guard:
     - **HARPE DPR (`N_dev = 213,416`):** `M5_SIM_plus_O2_plus_GE3_O3 = 0.31041` (**`+0.01279`** above Order-2 + global monotone link; `ACM-L2(env) = 49/171`, `ACM3_pair(37-LP) = 3/17` in `+17..+21` DPR core).
     - **Wong 2018 (`DEV`, all 3 GU contexts):** Strictly positive Order-3 `DEV` CV $\Delta R^2$ above all 21 Order-2 pairs on every locus (`brca2`: `+0.0480` → `0.8611`; `smn1`: `+0.0320` → `0.8159`; `ikbkap`: `+0.0099` → `0.8332`).
- **Status:** Frozen as `v0.3` candidate and self-submitted to Claude Fable for **`AUDIT 1` (`DEV` Freeze Verification)** via `docs/audit/HANDOFF_04_WEFT_SCALEFREE_AUDIT_1.md`. `VAL_DEV` and `VAULT_FINAL` remain strictly sealed.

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

# Audit Handoff — Track 12 (`WEFT-QEC`, `12_weft_qec`) — `AUDIT 1` Pass 2 (`DEV` Freeze Verification)

- **Track:** `12_weft_qec` (`WEFT-QEC`, Intake: [`workspaces/tier2_lab/IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`](../workspaces/tier2_lab/IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md), Brief: [`workspaces/tier2_lab/12_weft_qec/BRIEF.md`](../workspaces/tier2_lab/12_weft_qec/BRIEF.md))
- **Governance Stage:** Builder Self-Submission for **`AUDIT 1` (`DEV` Freeze Verification), Pass 2** (resolving all 10 steers `T12-S1`–`T12-S10` from Pass 1 [`docs/audit/AUDIT_LOG.md`](AUDIT_LOG.md))
- **Frozen Candidate Commit (`origin/main`):** `54d25227874209e90519cc52c1c087bfc787fbbc` (`v0.5`, zero code/split/JSON changes after freeze)
- **Vault Status:** `VAL_DEV` (`r90, r110, r130, r150`), `VAULT_FINAL` (`r170, r190, r210, r230, r250`), `72Q`, Sycamore `6804040`, and `obs_flips_{predicted,actual}.b8` remain **100% SEALED** (`splits/LOCK_SHA256.txt` verified `8/8 OK`, `scratch/tier2_lab/12_weft_qec/` contains only `bitplane_popcnt.so` and `willow_dev/`, and `run_val_dev_audit2.py --split val_dev` without `--confirm-audit1-go` fails closed with `PermissionError`, exit 1).
- **Pass-2 Clean-Context Internal Integrity Review (`1b93c28f`, `qec_integrity_reviewer`):** Audited all `v0.5` scripts, preregistration, SHA256 locks, and vault seal. Caught & fixed 3 bugs directly before our final full re-runs: (1) `willow_io.parse_stim_dem` & `load_b8_detections` now accept `allow_val_dev=False` passed only inside `load_willow_val_dev_run(..., confirm_audit1_go=True)` (preventing `PermissionError` during `AUDIT 2`), (2) widened negative-`w_fix` fallback margins (`+0.8` O3, `+1.2` O4) in `weft_qec_core.py`, and (3) fixed `_compute_quad_r43_vector` negative-denominator clamp in `v05_willow_dev_unified.py`. All scripts, parity checks, 7 gates, and `LOCK_SHA256.txt` were re-verified after these final edits.

---

## 1. Frozen Pass-2 Artifacts & Locked SHA256 Digests

| Artifact | Role | SHA256 Digest |
|---|---|---|
| `splits/SPLIT_PROTOCOL.md` | Disjoint cycle-run `DEV` / `VAL_DEV` / `VAULT_FINAL` split protocol | `dd1178221ec19d16428039d5c33a29d581d00385ca8b054afd165ffaf61ee6c1` |
| `splits/VAL_DEV_PREREG.md` | Pre-registered `H1`–`H4`, `CANONICAL_CONFIG`, scope limit, Failure Decision Map | `991e7bfbd36460b14d563c0fd7edfc1fe3726c2d6e9d5b1f92f64c5a3706ec60` *(verified in `LOCK_SHA256.txt`)* |
| `splits/LOCK_SHA256.txt` | `shasum -a 256 -c` lock covering all 8 frozen files (`8/8 OK`) | `a8b4e2f61d849528d91c85d6b810faa87a8dd6f4649b6bc589a3b4ce2dea79fc` |
| `scripts/vault_guard.py` | Default-deny `DEV` seal + `assert_val_dev_unlocked` + permanent `r170+`/`72Q`/`6804040`/`obs_flips_{predicted,actual}` block | `11db900b1f4ecbfb06474421a2509636c0babf6ed2963d4755e7b1cc31a3120d` |
| `scripts/willow_io.py` | Zenodo `13273331` Range loader + `VAL_DEV` fetch/load API (`confirm_audit1_go=False` default) + file SHA256 logging | `1f953b8bbf395c8b5df90d2176a92be724778c6d5bed0ae34d3e675d230bcee6` |
| `scripts/weft_qec_core.py` | Unified `CANONICAL_CONFIG` (`boundary_eps=1e-4`), active-mask Newton + exact DEM fallback, stratified `1s`/`dd` & `DMW` baselines | `7485b13568314d90c09b0a8fe6404552aa92de195b0c04baf3efbb103b5f7114` |
| `scripts/v05_canonical_gates.py` | Canonical 7-gate suite (`Gate 0`–`Gate 6`: `n_tests`-aware quantiles, DMW comparisons, Willow O3+O4 bursts, Order-4 formal gate) | `cc17a3aba7677cfa135967a1dd8806f1d03faeeb2cedd8fe776f93b3edd54450` |
| `scripts/v05_willow_dev_unified.py` | Frozen `DEV` manifest builder, 2%/5% Willow burst + `M_mix2` check, and unified `DEV` evaluator (`d7` & `d5`, `R43`, hotspots) | `d6be910bfb640131e6492dd7c34bac6e81a741fa318607a53badba36f6c05ec2` |
| `scripts/run_val_dev_audit2.py` | Locked `AUDIT 2` runner (`FROZEN_MANIFEST_SHA256`, `--split {dev,val_dev}`, `--confirm-audit1-go`, non-overwrite & fail-not-drop `H1`–`H4`) | `11210bf5c14bd07f8413a25b548856e7cb3c2e856f49f0b4b0e4662d96a94795` |
| `results/frozen_dev_manifest_v05.json` | Frozen `DEV r50` motif/quad specs, Class I/II labels, `9` unique enclosing `B2_df` quads, top-10 & hotspot indices | `3668fe330500b7ee2069f1fc69a4db8a234a9ef0d83e5a652836bb915dca5163` |
| `results/v05_canonical_gates.json` | Regenerated Gate 0–6 verification JSON (`1404.4s`, `all_passed: true`) | `7aa534c1d4ab3ae141bf381553afd18956b202e92c59cd3f1039ab7fa869c25a` |
| `results/v05_willow_dev_unified.json` | Regenerated `DEV` Part 1 (bursts + `M_mix2`), Part 2 (`d7`/`d5` O3+O4, `R43`, hotspots), Part 3 (`R43=q` algebra) (`791.7s`) | `5ffec0ae801887d0c8c23586fed944ab9d28db2a8dc09f55f698fc2be2ac5733` |
| `results/dev_dryrun_audit2_results.json` | `--split dev` dry-run output verifying exact `0.000e+00` parity vs `v05_willow_dev_unified.json` (`669.0s`, `overall_go: true`) | `67e78fdff7c306e70b3814e1f51c7636ceb0a6f9a99ab5ce68dfa65cd1ca7b0f` |

---

## 2. Explicit Disposition of All 10 Claude Fable Steers (`T12-S1`–`T12-S10`)

### `[BLOCKING]` Steers (`T12-S1`–`T12-S5`)

- **`T12-S1` (Unified `CANONICAL_CONFIG`, `boundary_eps=1e-4`, Exact L-BFGS-B Parity & Willow `rl_optimized` O3+O4 Burst Gate):**
  - Unified `CANONICAL_CONFIG` (`n_time_blocks=4`, `n_act_bins=15` fixed edges `0.02..0.50`, `s_max=60`, `min_stratum_n=500`, `boundary_eps=1e-4`, `refine_top_k_o3=256`, `refine_top_k_o4=275`, `rao_pre_thresh=2.0`, `max_iter_h0=80`, `max_iter_h1=80`) across `v05_canonical_gates.py`, `v05_willow_dev_unified.py`, and `run_val_dev_audit2.py`.
  - **Gate 0 (`v05_canonical_gates.json`):** `max_mobius_err_o3 = 1.25e-16`, `max_mobius_err_o4 = 1.56e-16`, `c99_bitplane_max_diff = 0`, **`strat_1s_o3_vs_scipy_max_diff = 1.02e-10`**, **`strat_1s_o4_vs_scipy_max_diff = 8.73e-11`**.
  - **Gate 2 under `CANONICAL_CONFIG` (`boundary_eps=1e-4`, `N=150k x 50`):** Oracle-fails (`unstrat_dd = 1.00`, `pooled_1s = 1.00`, `inwindow = 1.00 (neg = 0.9903)`, `quantile = 0.980`); calibrated (`dd-XOR2 FWER = 0.060, q999 = 11.663`, `1s-XOR2 FWER = 0.020, q999 = 11.911`, `DMW-2s FWER = 0.000, q999 = 8.315`).
  - **Gate 5 (`d7/X/r50` `rl_optimized` DEM simulation, `M3=1236, M4=275, n_exact_null3=996`):**
    - Clean `10` seeds: `o3_strat_1s_all_wRL` `FWER = 0.0 (mean=1.0244, emp_q999=10.577)`, `o4_strat_1s_all_wRL` `FWER = 0.1 (mean=1.1077, n_tests=2750, emp_q999=11.844, calibrated=True)`.
    - `2%` bursts (`10` seeds): `o3_pooled_1s` `FWER = 1.0 (mean=7.8609)`, `o4_pooled_1s` `FWER = 1.0`, `o3_unstrat_dd` `FWER = 1.0`, vs **`o3_strat_1s_all_wRL FWER = 0.0 (mean=1.0256, emp_q999=10.772, calibrated=True)`**, `o3_strat_dd` `FWER = 0.0`, **`o4_strat_1s_all_wRL FWER = 0.1 (mean=1.0745, n_tests=2750, emp_q999=11.040, emp_q9999=20.706)`** *(note `_cal_summary` gates `emp_q9999 <= 18.0` only when `n_tests >= 10,000`, since on `2,750` points `q9999` is literally the single max draw)*.
    - `5%` burst stress (`5` seeds): `o3_pooled_1s` `FWER = 1.0 (mean=32.9086)`, `o3_unstrat_dd` `FWER = 1.0`, vs **`o3_strat_1s_all_wRL FWER = 0.0 (mean=1.1273, emp_q999=13.210)`** and **`o4_strat_1s_all_wRL FWER = 0.2 (mean=1.1364)`** (`fwer <= 0.25, mean_g2 <= 1.25`).
- **`T12-S2` (Real-Willow `2%` & `5%` Burst Stress + Unfiltered `M_mix2` Barrier):**
  - On real `d7/X/r50` (`v05_willow_dev_unified.json` Part 1): `burst_2pct` (`>2x_med=0.01082`) yields `O3` control Bonferroni hits `(pool_1s / strat_1s / unstrat_dd / strat_dd / pool_dmw / strat_dmw) = 118 / 0 / 72 / 0 / 100 / 1`, `O4` `(pool_1s / strat_1s) = 25 / 0`, and non-control recovery `r(w_hat) = 0.999981`. `burst_5pct` (`>2x_med=0.02524`) yields `O3` hits `= 199 / 0 / 192 / 0 / 198 / 0`, `O4 = 96 / 1`, and `r(w_hat) = 0.999956`.
  - Unfiltered `M_mix2` distant-witness barrier: rejects **`100%` (`20/20`)** of burst-induced unstratified `dd` control FPs (`med dLL = -52.05`, all `< 0`), passes `62%` of clean `RL_DEM` distant nulls slightly above `0` (`med dLL = +0.06`), and passes `2/5` top-5 unfiltered `B1` motifs (`[+2548.79, -11.08, +62.78, -3.80, -4.53]`) on the burst-contaminated real tensor (where smaller local `B1` signals below the injected 2% chip burst tilt toward the mixture model), showing why stratification is primary and `M_mix2` serves as an auxiliary mechanistic check rather than an unfiltered filter.
- **`T12-S3` (Delta-Method Wald `DMW` Side-by-Side + Genuine Stratified/Rare Profile LRT Advantage):**
  - Added exact closed-form `baseline_delta_method_wald_1sample` & `baseline_delta_method_wald_dd` (keeping `baseline_plugin_pijk_marginal_wald_dd` labeled `NOT SOTA`).
  - **Empirical Profile-LRT advantage across 3 distinct regimes:**
    1. **Rare-event sensitivity (`Gate 3`, `p~0.005, N=100k, p3=2.5e-4`):** Without pseudocount, `DMW_1s(pc=0)` fails `FWER = 1.00`; with `pc=0.5`, both stay null-calibrated (`0.00`), while **Profile LRT beats `DMW(pc=0.5)` on rare-event power: `LRT-2s = 0.90 vs DMW-2s = 0.73` (`+0.17`) and `LRT-1s = 1.00 vs DMW-1s = 0.89` (`+0.11`)**.
    2. **Stratified Neyman–Scott / pseudocount bias (`Gate 5`, `Gate 6`, and real `d7`):** Unstratified pooled `DMW(pc=0.5)` matches Profile LRT on clean nulls (`Gate 5 clean FWER=0.0`) but fails `2%/5%` bursts (`FWER = 1.0, mean = 7.14 / 28.06`). Stratified fine-stratum `DMW(pc=0.5)` suffers Neyman–Scott / pseudocount bias (`Gate 5 clean FWER = 0.50, mean = 1.5315`; `Gate 6 Order-4 FWER = 0.35, mean = 1.1516`), and fires `3` Bonferroni FPs (`mean_g2 = 1.53–2.15`) across the 4 real `d7` `DEV` runs vs **`0` Bonferroni FPs (`mean_g2 = 0.81–1.14`) for Stratified Profile LRT**.
    3. Real `DEV` discovery (`d7/X/r50` `B1_ClassII` & `B2_ClassII` hits `w0`): `LRT` detects `70/176` & `117/240` vs stratified `DMW` `54/176` & `90/240` (pooled `DMW` `66/176` & `114/240`).
- **`T12-S4` (Pre-Registered `VAL_DEV` Runner + Manifest Freeze + `DEV` Dry-Run Parity + `r90..r150` Metadata):**
  - Built [`scripts/run_val_dev_audit2.py`](../workspaces/tier2_lab/12_weft_qec/scripts/run_val_dev_audit2.py) and locked [`splits/VAL_DEV_PREREG.md`](../workspaces/tier2_lab/12_weft_qec/splits/VAL_DEV_PREREG.md) threshold-for-threshold (`H1`–`H4`, fail-not-drop accounting, local-burst `<4` scope limit, Failure Decision Map, `CANONICAL_CONFIG`, `FROZEN_MANIFEST_SHA256`).
  - Documented `_cd_index.json` `VAL_DEV` metadata (`r90, r110, r130, r150`, `n_shots=50,000`, `W=21, 26, 31, 36`; zero syndrome bytes read).
  - Verified `--split val_dev` without `--confirm-audit1-go` exits 1 (`PermissionError`) and `--split dev` achieves **`max_abs_diff = 0.000e+00`** vs `v05_willow_dev_unified.json["part2_dev_tomography"]` (`overall_go = True | H1=True H2=True H3=True H4=True`, `669.0s`).
- **`T12-S5` (Formal Order-4 Gate, Nonzero Lower-Order Marginal Null, Power & Enclosing `B2_df` Uniqueness):**
  - **Gate 6 (`M4=275, N=550k`):** All-14-lower-order-marginals-nonzero (`w_1,2,3 != 0, w_4 = 0`) null passes (`dd-XOR3 FWER = 0.05, mean=1.0245, q999=11.135`; `1s-XOR3 FWER = 0.05, mean=1.0121, q999=11.903`), power at `w4 = 6.5e-4` reaches **`1.00` (`1s-XOR3`) / `0.95` (`dd-XOR3`)** with unbiased `w4_hat = 0.000656` and exact `w123_eff - w4_hat = 0.004996` (true `0.005`), and Order-4 oracle-fails fail `1.00` (`primal16_miscal = 1.00` vs `Dual = 0.10`; `pooled_burst = 1.00` vs `Strat = 0.05`).
  - Every covered triple among top-15 interior `B2_df` (`10/15`, `7` unique data qubits) maps to **`1` unique geometric enclosing quad** (`9` unique enclosing quads total — zero `max(|w_1234|)` selection ambiguity). Unified `R_{4/3}` with `B=200` shot-cluster bootstrap on `d7`:
    - `X/r50`: `D1_mean = 0.7603` (`95% CI [0.7285, 0.7635]`) vs `B2_quads_mean = 0.2426` (`[0.1949, 0.2829]`), **`diff = +0.5177` (`[0.4740, 0.5641]`)**
    - `Z/r50`: `D1_mean = 0.7582` (`95% CI [0.7236, 0.7610]`) vs `B2_quads_mean = 0.2825` (`[0.2427, 0.3160]`), **`diff = +0.4757` (`[0.4156, 0.5142]`)**.

### `[WORDING]` Steers (`T12-S6`–`T12-S10`)

- **`T12-S6` (Mechanistic Overclaim Withdrawn):** Withdrawn the physical mechanism conclusion ("`anc_leak` not `data_leak`") because the checked `data_leak` ablation used `q=0.25` instead of `q=0.5`, which yields `+2.5e-4` matching Willow. `R_{4/3} = q` (`w_1234 = \epsilon q^4`) is retained strictly as verified exact first-order conditional-independence algebra (`v05_willow_dev_unified.json["part3_ratio_algebra_only"]`), while `B2_df` excess vs. `D1` empirically establishes distinct multi-detector order signatures on hardware without assigning a single physical noise source.
- **`T12-S7` (`~76%` Pure-3-Body Phrasing & `vs_RL_DEM` Decoder-Prior Framing):** Replaced "`~76% genuine pure 3-body`" with `"not explained by the tested 4-detector term"`. Framed all `vs_RL_DEM` checks strictly as decoder-prior characterization; explicitly report that frozen `RL_DEM` top-10 replicates **`10/10` same-sign in `X/r50` & `X/r70` vs `4/10` same-sign in `Z/r50` & `Z/r70`** (whereas hardware `w_hat` `Class II` top-10 replicates `10/10` same-sign & `10/10` Bonferroni significant across all 4 `X/Z x r50/r70` runs).
- **`T12-S8` (Full Side-by-Side Metrics + Geometry/SI Residuals + Prior Art Citations):** Report `within_geom_r` & `weft_si_residual_r` alongside `weft_raw_pearson_r`, `dmw_pearson_r`, `pooled_dmw_pearson_r`, and `naive_k3_pearson_r` (`d7 r50` `B1_ClassI`: `within_geom_r=0.9894, si_resid_r=0.9865`; `B2_ClassI`: `0.9761 / 0.9744`; `B1_ClassII within_geom_r=0.8398`, `B2_ClassII=0.9073`; `d5 r50`: `within_geom_r >= 0.8404`). Explicitly acknowledge prior Walsh–Hadamard / Pauli–syndrome correlation literature (Wagner et al. 2022–2023 Fourier/Walsh syndrome-moment estimation and standard `p_ij` / two-point DEM calibration families), noting WEFT-QEC's contribution as unified higher-order Möbius log-linear Profile LRT + distant-witness fixed-grid stratification across bursty multi-round syndrome tables.
- **`T12-S9` (Gate Separation & Ledger Accuracy):** Separated binary Gate 5 (`v05_canonical_gates.py`, Willow `rl_optimized` O3+O4 clean & 2%/5% burst null calibration) from ternary `A=3` cascade Gate 5 (`v01_qec_oracle_gate.py`). Noted shared-commit sequencing of `157fdde`, omitted unregenerable internal review diagnostics, and verified every Pass-2 number directly from regenerated JSONs.
- **`T12-S10` (Local-Burst `<4` Distance Scope Limit):** Explicitly documented in [`splits/VAL_DEV_PREREG.md`](../workspaces/tier2_lab/12_weft_qec/splits/VAL_DEV_PREREG.md) and here that distant-stabilizer stratification (`d >= 4`) quarantines chip-wide / wide-footprint bursts and drift, NOT strictly local bursts/cascades contained inside the `d < 4` exclusion halo.

---

## 3. Unified `DEV` Baseline Summary (`part2_dev_tomography`, Regenerated on `d7` & `d5`)

- **Distant Controls (`strat_1s_w0`, `n=200` O3 / `n=100` O4):**
  - `d7` O3 across `X/r50, Z/r50, X/r70, Z/r70`: **`0/200` Bonferroni hits on all 4 runs**, `mean_g2 = 1.0096, 1.1417, 0.8062, 1.0297` (vs stratified `DMW` `3` FPs total & `mean_g2 = 1.5324–2.1477`).
  - `d5` O3 across `X/r50, Z/r50, X/r70, Z/r70`: **`0/200` Bonferroni hits on all 4 runs**, `mean_g2 = 0.9216, 0.9914, 1.0096, 0.8216`.
  - `d7` O4 `D4_distant_ctrl4` across 4 runs: `mean_g2 = 1.2766, 1.3075, 1.3416, 1.4161`, `1` total Bonferroni hit (`Z/r70 max_g2=15.275`).
- **`VAL_DEV` Pre-Registered Dry Run (`run_val_dev_audit2.py --split dev`):** `H1=True, H2=True, H3=True, H4=True`, `overall_go=True`, `max_abs_diff = 0.000e+00` vs `v05_willow_dev_unified.json["part2_dev_tomography"]`.

---

## 4. Copy-Paste Prompt for Claude Fable (`AUDIT 1`, Pass 2)

```text
Perform AUDIT 1 Pass 2 (DEV Freeze Verification, read-only) on Track 12 (`WEFT-QEC` v0.5, frozen candidate commit `54d25227874209e90519cc52c1c087bfc787fbbc`) in `~/code/weft-hillclimb`.
Read `docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_1_PASS2.md`, `workspaces/tier2_lab/12_weft_qec/splits/VAL_DEV_PREREG.md`, `workspaces/tier2_lab/12_weft_qec/splits/LOCK_SHA256.txt`, and `workspaces/tier2_lab/12_weft_qec/LAB_NOTEBOOK.md` (Entry 007), and audit `workspaces/tier2_lab/12_weft_qec/scripts/{weft_qec_core.py,vault_guard.py,willow_io.py,v05_canonical_gates.py,v05_willow_dev_unified.py,run_val_dev_audit2.py}` against `results/{v05_canonical_gates.json,v05_willow_dev_unified.json,frozen_dev_manifest_v05.json,dev_dryrun_audit2_results.json}`.
Verify explicit closure of all 10 Pass-1 steers (`T12-S1`–`T12-S10`), SHA256 lock + `--split dev` 0.0 parity + `--split val_dev` PermissionError enforcement, and continued 100% vault seal of `VAL_DEV`/`VAULT_FINAL`/`72Q`/`6804040`/`obs_flips_*`.
If all gates and steers pass, issue explicit `AUDIT 1 GO` authorizing one-shot `run_val_dev_audit2.py --split val_dev --confirm-audit1-go` for `AUDIT 2`.
```

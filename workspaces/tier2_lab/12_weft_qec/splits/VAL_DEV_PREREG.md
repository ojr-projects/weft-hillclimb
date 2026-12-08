# Pre-Registered Confirmatory Protocol (`VAL_DEV` — Track `12_weft_qec` / `WEFT-QEC`)

- **Governance Tier:** `CONFIRMATORY AUDIT 2` (`T12-S4`)
- **Primary Source Dataset:** Google Quantum AI Willow 105-qubit surface code (`10.5281/zenodo.13273331`, `google_105Q_surface_code_d3_d5_d7.zip`)
- **Held-Out Split:** **`VAL_DEV` (`r90, r110, r130, r150`)** across `d7_at_q6_7` and `d5_at_q4_7` (`X` and `Z` bases, `16` runs total).
- **Seal Status at Registration:** **SEALED** (`0` syndrome bytes read or downloaded; only ZIP central-directory `_cd_index.json` run names and file sizes inspected: `n_shots = 50,000`, non-overlapping 4-round bulk windows `W = 21, 26, 31, 36` for `r90, r110, r130, r150`).
- **One-Shot Unseal Execution Rule:** Execute **ONLY ONCE** after Claude Fable issues explicit `AUDIT 1 GO`. Refuses without `--confirm-audit1-go` (`PermissionError`) and refuses if `results/val_dev_audit2_results.json` already exists (`FileExistsError`).

---

## 1. Frozen Algorithm, Manifest & Code Digests (SHA256)

All motif enumerations (`M3=1236` on `d7`, `M3=632` on `d5`), Order-4 geometric quad enumerations (`M4=275` on `d7`), `Class I/II` partitions, enclosing `B2_df` quads (`9` unique enclosing quads covering `7` distinct data qubits), `DEV r50` top-10 `Class II` indices/signs, `DEV r50` decoder-prior `RL_DEM` top-10 indices/signs, and persistent hotspot stabilizer indices (`0, 26, 13, 14`) are **frozen from `DEV r50` prior to unsealing `VAL_DEV`**:

| Artifact | SHA256 Digest |
|---|---|
| `workspaces/tier2_lab/12_weft_qec/splits/SPLIT_PROTOCOL.md` | `dd1178221ec19d16428039d5c33a29d581d00385ca8b054afd165ffaf61ee6c1` |
| `workspaces/tier2_lab/12_weft_qec/scripts/vault_guard.py` | `11db900b1f4ecbfb06474421a2509636c0babf6ed2963d4755e7b1cc31a3120d` |
| `workspaces/tier2_lab/12_weft_qec/scripts/willow_io.py` | `1f953b8bbf395c8b5df90d2176a92be724778c6d5bed0ae34d3e675d230bcee6` |
| `workspaces/tier2_lab/12_weft_qec/scripts/weft_qec_core.py` | `7485b13568314d90c09b0a8fe6404552aa92de195b0c04baf3efbb103b5f7114` |
| `workspaces/tier2_lab/12_weft_qec/scripts/v05_willow_dev_unified.py` | `d6be910bfb640131e6492dd7c34bac6e81a741fa318607a53badba36f6c05ec2` |
| `workspaces/tier2_lab/12_weft_qec/scripts/run_val_dev_audit2.py` | `11210bf5c14bd07f8413a25b548856e7cb3c2e856f49f0b4b0e4662d96a94795` |
| `workspaces/tier2_lab/12_weft_qec/results/frozen_dev_manifest_v05.json` | `3668fe330500b7ee2069f1fc69a4db8a234a9ef0d83e5a652836bb915dca5163` |

*(All 8 locked digests including `VAL_DEV_PREREG.md` itself are sealed in `workspaces/tier2_lab/12_weft_qec/splits/LOCK_SHA256.txt`.)*

---

## 2. Frozen `CANONICAL_CONFIG` (`weft_qec_core.py`)
- `n_time_blocks`: `4` (4 equal chronological shot quartiles)
- `n_act_bins`: `15` (14 interior cuts `CANONICAL_ACT_EDGES` uniformly spanning `0.02..0.50` -> `15` fixed bins; zero empirical-quantile leakage)
- `s_max`: `60` (`4 * 15`)
- `min_stratum_n`: `500`
- `boundary_eps`: `1e-4`
- `refine_top_k_o3`: `256`
- `refine_top_k_o4`: `275` (all Order-4 quads refined; zero top-K drop bug)
- `rao_pre_thresh`: `2.0`
- `max_iter_h0`: `80`
- `max_iter_h1`: `80`

---

## 3. Pre-Registered Confirmatory Hypotheses (`H1`–`H4`, Matching `run_val_dev_audit2.py` Threshold-for-Threshold)

All `16` `VAL_DEV` runs (`d7_at_q6_7` and `d5_at_q4_7`, `X`/`Z`, `r90, r110, r130, r150`) are evaluated with **fail-not-drop accounting**: burst anatomy and quartile drift are computed and logged **first** on every run; no run may ever be dropped or trimmed after seeing data. If `frac_gt_2x_med >= 0.005`, the run is flagged `BURST_ACTIVE` and remains fully in the denominator.

### `H1` — Stratified Distant-Control Null Calibration
- Evaluated using `strat_1s_w0` (`w_null=0.0` stratified 1-sample Profile LRT) across all `8` runs (`X`/`Z` x `4` rounds) per patch:
  - **`d7_o3`** (`C_distant_ctrl`, `200` motifs/run, `crit3_d7 = 16.850`): `avg_mean_g2 <= 1.25`, `max_run_mean_g2 <= 1.40`, and `total_bonf_hits <= 1`.
  - **`d5_o3`** (`C_distant_ctrl`, `200` motifs/run, `crit3_d5 = 15.579`): `avg_mean_g2 <= 1.25`, `max_run_mean_g2 <= 1.40`, and `total_bonf_hits <= 1`.
  - **`d7_o4`** (`D4_distant_ctrl4`, `100` quads/run, `crit4_d7 = 14.010`): `avg_mean_g2 <= 1.60` (`d7_o4` control Bonferroni hits and `max_run_mean_g2` are logged descriptively).
  - *(Comparison baselines `strat_dmw_w0`, `pooled_dmw_w0`, and `strat_1s_wSI`/`wRL` are logged alongside without altering `H1`.)*

### `H2` — Geometry-Residual & `SI`-Residual Cross-Basis (`X` vs `Z`) Correlation
- Evaluated on **ALL `4` rounds** (`r90, r110, r130, r150`) for **both `d7` and `d5`**:
  - **`B1_ClassI` & `B2_ClassI`:** `weft_within_geom_r >= 0.90` **AND** `weft_si_residual_r >= 0.90`.
  - **`B1_ClassII` & `B2_ClassII`:** `weft_within_geom_r >= 0.70`.
  - *(Also logged descriptively: `weft_raw_pearson_r`, `weft_spearman_rho`, `dmw_pearson_r`, `pooled_dmw_pearson_r`, `naive_k3_pearson_r`, and Order-4 `cross_basis`.)*

### `H3` — Order-4 / Order-3 Ratio $R_{4/3}$ Separation (`D1_diamond_t0` vs `B2_df` Enclosing Quads)
- Evaluated on primary `VAL_DEV` round **`rA = r90`** (`X_primary = X/r90` and `Z_primary = Z/r90`), using deterministic shot-cluster bootstrap (`B = 200`, fixed seeds `2026120801` and `2026120802`) over frozen `25` `D1` quads and `9` unique enclosing `B2_df` quads:
  - Both `X_primary` and `Z_primary` satisfy:
    - `D1_mean > 0.55`
    - `B2_quads_mean < 0.45`
    - `diff_boot_ci95[0] > 0.20` (lower 95% CI bound of `D1_mean - B2_quads_mean`)

### `H4` — Frozen `DEV r50` Top-10 `Class II` Motif & Persistent Hotspot Replication
- **`class2_top10_rep`:** The frozen `10` strongest `DEV r50` `Class II` motifs replicate across **every single `VAL_DEV` run (`X/Z` x `r90..r150`, `8` runs)**:
  - `n_same_sign >= 8` (out of `10`) **AND** `n_bonf_sig >= 5` (out of `10`, against `crit3_d7`).
- **`persistent_hotspots` (`A1_same_3r` & `A4`):** Frozen persistent hotspot stabilizers **`0`** `(0, 8)` and **`26`** `(6, 12)` satisfy `A1_sig_48 == True` (`G^2 > chi2_0.95/48 = 10.728`) in **`>= 75%` (`>= 6/8`)** of `VAL_DEV` runs. Round-emergent stabilizers `13` `(4, 10)` and `14` `(4, 12)` are logged descriptively without gating `H4`.
- **`decoder_prior_characterization_vs_RL_DEM`:** Logged descriptively (`n_same_sign`, `n_bonf_sig`) as decoder-prior characterization (including Z-basis `RL_DEM` asymmetry observed on `DEV`: `10/10` in X vs `4/10` in Z).

---

## 4. Scope Limitations & Failure Decision Map (`T12-S10`)

- **Local Burst Blindness Scope Limit:** Activity stratification uses distant stabilizers (`d >= 4` Manhattan/Euclidean grid units). Consequently, stratification quarantines chip-wide / wide-footprint bursts and baseline drift, **NOT** strictly local bursts or localized multi-qubit cascades whose spatial radius falls strictly inside the `d < 4` exclusion halo.
- **Failure Decision Map:**
  1. **If `H1` fails (with `BURST_ACTIVE` absent) OR multiple `H2`/`H3`/`H4` gates fail on `VAL_DEV`:** `AUDIT 2` is **`NO-GO`**. No post-hoc threshold edits or re-tuning against `VAL_DEV` are permitted; any further algorithm revision would require opening a new track/version on `DEV` without reusing `VAL_DEV` as `DEV`.
  2. **If `H1` sees real `VAL_DEV` bursts (`BURST_ACTIVE`) AND `strat_1s_w0` stays calibrated while pooled baselines blow up:** Counts as real-hardware burst-quarantine confirmation alongside `H2`–`H4`.
  3. **If `H4` top-10 misses on isolated high-round runs (`r130/r150`) due to run-specific drift or calibration shift while `H1`–`H3` hold cleanly:** Report the exact run-level failure count transparently without altering `overall_go` unless Fable / O.J.R. explicitly rule on scope narrowing.

---

## 5. Exact One-Shot Unseal Command (Do NOT Run Before `AUDIT 1 GO`)
```bash
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 PYTHONDONTWRITEBYTECODE=1 \
  /opt/anaconda3/bin/python workspaces/tier2_lab/12_weft_qec/scripts/run_val_dev_audit2.py \
  --split val_dev --confirm-audit1-go
```

# Pre-Registered Confirmatory Protocol (`VAL_DEV` — Track `12_weft_qec` / `WEFT-QEC`, Pass 3 Amendment)

- **Governance Tier:** `CONFIRMATORY AUDIT 2` (`T12-S4`, amended per Pass-2 steers `T12-S11`–`T12-S13`)
- **Primary Source Dataset:** Google Quantum AI Willow 105-qubit surface code (`10.5281/zenodo.13273331`, `google_105Q_surface_code_d3_d5_d7.zip`)
- **Held-Out Split:** **`VAL_DEV` (`r90, r110, r130, r150`)** across `d7_at_q6_7` and `d5_at_q4_7` (`X` and `Z` bases, `16` runs total).
- **Seal Status at Registration:** **100% SEALED** (`0` syndrome bytes read or downloaded; only ZIP central-directory `_cd_index.json` run names and byte sizes inspected: `n_shots = 50,000`, non-overlapping 4-round bulk windows `W = 21, 26, 31, 36` for `r90, r110, r130, r150`).
- **One-Shot Unseal Execution & Output Rules (`T12-S11`):**
  - Execute **ONLY ONCE** after Claude Fable issues explicit `AUDIT 1 GO`. Refuses without `--confirm-audit1-go` (`PermissionError`), refuses any `--out` override for `--split val_dev` (`ValueError`), and refuses if either canonical `results/val_dev_audit2_results.json` or `results/val_dev_audit2_sidecar.json` already exists (`FileExistsError`).
  - Both main summary (`results/val_dev_audit2_results.json`) and full per-motif/per-quad/bootstrap sidecar (`results/val_dev_audit2_sidecar.json`) are written atomically (`tmp -> replace`), with per-run JSON checkpoints saved under `scratch/tier2_lab/12_weft_qec/runner_checkpoints/val_dev/`.
  - **Post-Unseal Crash Recovery Policy:** If the one-shot `val_dev` run aborts cleanly due to an external interruption after `VAL_DEV` caching begins, a single completion re-run is permitted **ONLY** at **unchanged 11-file `LOCK_SHA256.txt` digests** (startup lock verification rejects any code edit), without altering thresholds, and must be logged transparently with checkpoints/emergency recovery state in the `AUDIT 2` handoff.

---

## 1. Frozen Algorithm, Manifest & 11-File Code/Split Digests (`T12-S12`)

All motif enumerations (`M3=1236` on `d7`, `M3=632` on `d5`), Order-4 geometric quad enumerations (`M4=275` on `d7`), `Class I/II` partitions, enclosing `B2_df` quads (`9` unique enclosing quads covering `7` distinct data qubits), `DEV r50` top-10 `Class II` indices/signs, `DEV r50` decoder-prior `RL_DEM` top-10 indices/signs, and persistent hotspot stabilizer indices (`0, 26, 13, 14`) are **frozen from `DEV r50` prior to unsealing `VAL_DEV`**:

| Artifact | SHA256 Digest |
|---|---|
| `workspaces/tier2_lab/12_weft_qec/splits/SPLIT_PROTOCOL.md` | `dd1178221ec19d16428039d5c33a29d581d00385ca8b054afd165ffaf61ee6c1` |
| `workspaces/tier2_lab/12_weft_qec/scripts/vault_guard.py` | `11db900b1f4ecbfb06474421a2509636c0babf6ed2963d4755e7b1cc31a3120d` |
| `workspaces/tier2_lab/12_weft_qec/scripts/willow_io.py` | `3ce1950bb1f4d57941bfc82b9da7a82ca729740700e09d5acd3ecc393b06dfb8` |
| `workspaces/tier2_lab/12_weft_qec/scripts/weft_qec_core.py` | `7485b13568314d90c09b0a8fe6404552aa92de195b0c04baf3efbb103b5f7114` |
| `workspaces/tier2_lab/12_weft_qec/scripts/v02_willow_dev_probe.py` | `df6242218cf0c31b7e3e0a90d4d625adebf890be6628a52bd0cf5203f5e610e0` |
| `workspaces/tier2_lab/12_weft_qec/scripts/v03_willow_hyperedge_tomography.py` | `9b141b3bcb4c257338ab2f611bd4f0818f2dff7a2a7eea801c490b6f44823d62` |
| `workspaces/tier2_lab/12_weft_qec/scripts/v04_willow_audit_polish.py` | `63c87f2689943a4bcd9e733e5980a77c6de0baf0915d36120e10fdc9233afe6f` |
| `workspaces/tier2_lab/12_weft_qec/scripts/v05_willow_dev_unified.py` | `f5c2eb9804b6131799f2957c3ff2d8f09e25e7d13624711e500a0e538a02c3d3` |
| `workspaces/tier2_lab/12_weft_qec/scripts/run_val_dev_audit2.py` | `780c6a628903e67a37d07cb82d0e4e47415d230fae7a6662e5c75603027db0cc` |
| `workspaces/tier2_lab/12_weft_qec/results/frozen_dev_manifest_v05.json` | `7d897f9da4ac317912d829f288eb24d82bed912794ae24d781927b7134ddbfcf` |

*(Plus `VAL_DEV_PREREG.md` itself — all 11 locked digests are verified at runner startup against `workspaces/tier2_lab/12_weft_qec/splits/LOCK_SHA256.txt` before reading any hardware data, alongside git commit provenance, per-file `_cd_index.json` byte sizes, and per-run `(xy, n_stab, bulk_ts, n_windows)` geometry assertions.)*

---

## 2. Frozen `CANONICAL_CONFIG` (`weft_qec_core.py`)
- `n_time_blocks`: `4` (4 equal chronological shot quartiles)
- `n_act_bins`: `15` (14 interior cuts `CANONICAL_ACT_EDGES`: `0.02..0.20` in steps of `0.02`, plus `0.24, 0.28, 0.35, 0.50` -> `15` fixed non-uniform activity bins; zero empirical-quantile leakage)
- `s_max`: `60` (`4 * 15`)
- `min_stratum_n`: `500`
- `boundary_eps`: `1e-4`
- `refine_top_k_o3`: `256`
- `refine_top_k_o4`: `275` (all Order-4 quads refined)
- `rao_pre_thresh`: `2.0`
- `max_iter_h0`: `80`
- `max_iter_h1`: `80`

---

## 3. Pre-Registered Confirmatory Hypotheses (`H1`–`H4`, Matching `run_val_dev_audit2.py` Threshold-for-Threshold)

All `16` `VAL_DEV` runs (`d7_at_q6_7` and `d5_at_q4_7`, `X`/`Z`, `r90, r110, r130, r150`) are evaluated with **fail-not-drop accounting**: burst anatomy and quartile drift are computed and logged **first** on every run; no run may ever be dropped or trimmed after seeing data. If `frac_gt_2x_med >= 0.005`, the run is flagged `BURST_ACTIVE` and remains fully in the evaluation.

### `H1` — Burst-Aware Order-3 Distant-Control Null Calibration + Order-4 Window-Normalized Inflation Bound
- **`d7_o3` (`C_distant_ctrl`, `200` motifs/run, `crit3_d7 = 16.850`) & `d5_o3` (`C_distant_ctrl`, `200` motifs/run, `crit3_d5 = 15.579`) using `strat_1s_w0`:**
  - Across **ALL `8` runs per patch:** `total_bonf_hits <= 1`.
  - Across **`CLEAN_OR_MILD` runs (`frac_gt_2x_med < 0.005`, if any):** `avg_mean_g2_clean <= 1.25` **AND** `max_run_mean_g2_clean <= 1.40`.
  - Across **`BURST_ACTIVE` runs (`frac_gt_2x_med >= 0.005`, if any):** `max_run_mean_g2_burst <= 2.00` **AND** (when total pooled burst distant-control tests `>= 1,000`) `pooled_burst_emp_q999 <= 12.8`. *(Rationale from `DEV` `2%`–`5%` burst injections: stratification holds the Bonferroni/`q999` tail while the mean body inflates mildly to `1.26–1.61`.)*
- **`d7_o4_inflation_bound` (`D4_distant_ctrl4`, `100` quads/run, `crit4_d7 = 14.010` — explicitly an inflation bound, NOT nominal $\chi^2_1$ calibration):**
  - `excess_mean_g2_per_window = (avg_mean_g2 - 1.0) / mean_n_windows <= 0.040` **AND** `max_run_abs_mean_w4_hat <= 1.5e-5`. *(On `DEV` `W=11..16`, `D4` shows `avg_mean_g2 = 1.335`, `excess/W = 0.0249`, `max |mean w4_hat| = 5.38e-6`; note Order-4 hits with `G2 < 20` are not secure at the nominal threshold, while `H3` uses only `D1` and enclosing `B2_df` quads.)*

### `H2` — Geometry-Residual & `SI`-Residual Cross-Basis (`X` vs `Z`) Correlation
- Evaluated on **ALL `4` rounds** (`r90, r110, r130, r150`) for **both `d7` and `d5`**:
  - **`B1_ClassI` & `B2_ClassI`:** `weft_within_geom_r >= 0.90` **AND** `weft_si_residual_r >= 0.90`.
  - **`B1_ClassII` & `B2_ClassII`:** `weft_within_geom_r >= 0.70`.
  - *(Also logged in results/handoff alongside WEFT: `weft_raw_pearson_r`, `weft_spearman_rho`, `dmw_pearson_r`, `pooled_dmw_pearson_r`, and `naive_k3_pearson_r` [`T12-S9`], plus Order-4 `cross_basis`.)*

### `H3` — Order-4 / Order-3 Ratio $R_{4/3}$ Separation (`D1_diamond_t0` vs `B2_df` Enclosing Quads)
- Evaluated on primary `VAL_DEV` round **`rA = r90`** (`X_primary = X/r90` and `Z_primary = Z/r90`), using deterministic shot-cluster bootstrap (`B = 200`, fixed seeds `2026120801` and `2026120802`) over frozen `25` `D1` quads and `9` unique enclosing `B2_df` quads:
  - Both `X_primary` and `Z_primary` satisfy:
    - `D1_mean > 0.55`
    - `B2_quads_mean < 0.45`
    - `diff_boot_ci95[0] > 0.20` (lower 95% CI bound of `D1_mean - B2_quads_mean`)
  - Report `D1_boot_mean`, `B2_quads_boot_mean`, and `diff_boot_mean` beside the point estimates (and store all `200` bootstrap replicates + `r_full` in `val_dev_audit2_sidecar.json`).

### `H4` — Frozen `DEV r50` Top-10 `Class II` Motif & Persistent Hotspot Replication
- **`class2_top10_rep`:** The frozen `10` strongest `DEV r50` `Class II` motifs replicate across **every single `VAL_DEV` run (`X/Z` x `r90..r150`, `8` runs)**:
  - `n_same_sign >= 8` (out of `10`) **AND** `n_bonf_sig >= 5` (out of `10`, against `crit3_d7`).
- **`persistent_hotspots` (`A1_same_3r` & `A4`):** Frozen persistent hotspot stabilizers **`0`** `(0, 8)` and **`26`** `(6, 12)` satisfy `A1_sig_48 == True` (`G^2 > chi2_0.95/48 = 10.728`) in **`>= 75%` (`>= 6/8`)** of `VAL_DEV` runs. Round-emergent stabilizers `13` `(4, 10)` and `14` `(4, 12)` are logged descriptively without gating `H4`.
- **`decoder_prior_characterization_vs_RL_DEM`:** Logged descriptively (`n_same_sign`, `n_bonf_sig`) without gating `H1`–`H4`.

---

## 4. Scope Limitations & Binding Decision Map (`T12-S10`, `T12-S12`)

- **Local Burst Blindness Scope Limit:** Activity stratification uses distant stabilizers (`d >= 4` Manhattan/Euclidean grid units). Consequently, stratification quarantines chip-wide / wide-footprint bursts and baseline drift, **NOT** strictly local bursts or localized multi-qubit cascades whose spatial radius falls strictly inside the `d < 4` exclusion halo.
- **Binding Decision Map (`overall_go = H1 ∧ H2 ∧ H3 ∧ H4`):**
  1. `run_val_dev_audit2.py`'s computed `overall_go` (`H1 and H2 and H3 and H4`) binds unconditionally.
  2. If **`overall_go == False`**, `AUDIT 2` fails cleanly as **`NO-GO`** (or partial replication if O.J.R./Fable restrict downstream claims), every failed hypothesis (`H1`–`H4`) is reported explicitly as **not confirmed**, and **zero post-hoc threshold edits, family filtering, or re-tuning against `VAL_DEV` are permitted**.
  3. If any `BURST_ACTIVE` runs appear on `VAL_DEV` and `H1`–`H4` all pass under the exact pre-registered rules above, that counts simultaneously as native hardware burst-quarantine confirmation and confirmatory replication.

---

## 5. Exact One-Shot Unseal Command (Do NOT Run Before `AUDIT 1 GO`)
```bash
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 PYTHONDONTWRITEBYTECODE=1 \
  /opt/anaconda3/bin/python workspaces/tier2_lab/12_weft_qec/scripts/run_val_dev_audit2.py \
  --split val_dev --confirm-audit1-go
```

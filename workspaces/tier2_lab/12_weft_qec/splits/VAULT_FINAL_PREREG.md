# Pre-Registered Confirmatory Protocol (`VAULT_FINAL` — Track `12_weft_qec` / `WEFT-QEC`, Route 1)

- **Governance Tier:** `CONFIRMATORY AUDIT 3` (`VAULT_FINAL` Confirmation, [`T12-S15`](../../../docs/audit/AUDIT_LOG.md#L4748))
- **Primary Source Dataset:** Google Quantum AI Willow 105-qubit surface code (`10.5281/zenodo.13273331`, `google_105Q_surface_code_d3_d5_d7.zip`)
- **Held-Out Split:** **`VAULT_FINAL` (`r170, r190, r210, r230, r250`)** across `d7_at_q6_7` and `d5_at_q4_7` (`X` and `Z` bases, `20` runs = `100` files total).
- **Seal Status at Registration:** **100% SEALED** (`0` syndrome bytes read or downloaded; only ZIP central-directory `_cd_index.json` run names and uncompressed byte sizes checked: `100/100` entries present, `n_shots = 50,000`, non-overlapping 4-round bulk windows `W = 41, 46, 51, 56, 61` (`mean_W = 51.0`) for `r170, r190, r210, r230, r250`). External archives (`72Q`, Sycamore `6804040`, `repetition`, `obs_flips_predicted.b8`, `obs_flips_actual.b8`) remain **permanently sealed**.
- **One-Shot Unseal & Fail-Closed Execution Rules:**
  - Execute **ONLY ONCE** after BOTH Claude Fable grants explicit `AUDIT 3 Pre-Unseal GO` **AND** O.J.R. authorizes launch. Refuses without `--confirm-audit3-preunseal-go` (`PermissionError`), refuses any `--out` override for `--split vault_final` (`ValueError`), and refuses if either canonical `results/vault_final_audit3_results.json` or `results/vault_final_audit3_sidecar.json` already exists (`FileExistsError`).
  - Both main summary (`results/vault_final_audit3_results.json`) and full per-motif/per-quad/bootstrap sidecar (`results/vault_final_audit3_sidecar.json`) are written atomically (`tmp -> replace`, `allow_nan=False`), with per-run checkpoints saved under `scratch/tier2_lab/12_weft_qec/runner_checkpoints/vault_final/`.
  - **Non-Finite Abort Rule (`allow_nan=False`):** Any `NaN`/`Inf` in a summary field raises `ValueError` during serialization; the code may NOT be patched or re-run, and the hypothesis owning that field is reported as not confirmed.
  - **Post-Unseal Crash Recovery Policy:** If the one-shot `vault_final` run is externally interrupted after `VAULT_FINAL` caching begins, a single completion re-run is permitted **ONLY** at **unchanged 11-file `LOCK_VAULT_FINAL_SHA256.txt` digests** (startup check rejects any edit), without altering thresholds, and must be logged with checkpoints in the `AUDIT 3` handoff.

---

## 1. Explicit `H2` Withdrawal & Route 1 Confirmatory Scope (`T12-S15(a)`–`(d)`)

- **Closed `VAL_DEV` Result (`overall_go = False`):** On `VAL_DEV` (`r90..r150`, commit `55fd2ac`), `H1`, `H3`, and `H4` passed the pre-registered bounds, whereas pre-registered **`H2`** (`d7` & `d5` cross-basis Pearson `weft_within_geom_r >= 0.90` & `weft_si_residual_r >= 0.90` on `Class I`) **failed in `3` of `4` `d7 Class I` rounds** (`r90: 0.701/0.665, B2 0.806/0.792`; `r130: 0.690/0.672`; `r150: 0.472/0.416`), with same-basis pairs also shifting across separate acquisitions (`X/r110 vs X/r130 = 0.60`, `Z/r130 vs Z/r150 = 0.56`) and all baselines failing identically.
- **Route 1 Binding Scope Decision:**
  1. **`H2` is permanently retired from the confirmatory family** and withdrawn as a stability claim (`d7` `Class I` hyperedge weights are **NOT** claimed to be stable across separate acquisitions at `r >= 0.90`).
  2. Cross-basis correlations (`weft_within_geom_r`, `weft_si_residual_r`, `weft_raw_pearson_r`, `weft_spearman_rho`, `dmw_pearson_r`, `pooled_dmw_pearson_r`, `naive_k3_pearson_r`) remain logged **purely descriptively** in `VAULT_FINAL` outputs without gating `overall_go`.
  3. Any future mention of `Class I` agreement (`DEV`, `VAL_DEV` `d5`, or `d7 Class II`) must state explicitly that the pre-registered `d7` `H2` test failed on `VAL_DEV` in 3 of 4 rounds.

---

## 2. Frozen Algorithm, Manifest & 11-File Lock Digests

All motif enumerations (`M3=1236` on `d7`, `M3=632` on `d5`), Order-4 quad enumerations (`M4=275` on `d7`), `Class I/II` partitions, enclosing `B2_df` quads (`9` unique enclosing quads over `7` distinct data qubits), `DEV r50` top-10 `Class II` indices/signs, and persistent hotspot stabilizer indices (`0, 26, 13, 14`) are **byte-identical** to `DEV`/`VAL_DEV` (`frozen_dev_manifest_v05.json` SHA256 unchanged from `f03307e`). `weft_qec_core.py`, `v02`, `v03`, `v04`, and `v05_willow_dev_unified.py` are also **byte-identical** to `f03307e`:

| Artifact | SHA256 Digest |
|---|---|
| `workspaces/tier2_lab/12_weft_qec/splits/SPLIT_PROTOCOL.md` | `dd1178221ec19d16428039d5c33a29d581d00385ca8b054afd165ffaf61ee6c1` |
| `workspaces/tier2_lab/12_weft_qec/scripts/vault_guard.py` | `899818240312b6bf6093c6b2b61d38e81cb1967b712a6680fa2af22781c1123f` |
| `workspaces/tier2_lab/12_weft_qec/scripts/willow_io.py` | `c3fd2d8ed8b4ee81f8e1a8ab046649c96137e8eff909f43891796427bf945055` |
| `workspaces/tier2_lab/12_weft_qec/scripts/weft_qec_core.py` | `7485b13568314d90c09b0a8fe6404552aa92de195b0c04baf3efbb103b5f7114` |
| `workspaces/tier2_lab/12_weft_qec/scripts/v02_willow_dev_probe.py` | `df6242218cf0c31b7e3e0a90d4d625adebf890be6628a52bd0cf5203f5e610e0` |
| `workspaces/tier2_lab/12_weft_qec/scripts/v03_willow_hyperedge_tomography.py` | `9b141b3bcb4c257338ab2f611bd4f0818f2dff7a2a7eea801c490b6f44823d62` |
| `workspaces/tier2_lab/12_weft_qec/scripts/v04_willow_audit_polish.py` | `63c87f2689943a4bcd9e733e5980a77c6de0baf0915d36120e10fdc9233afe6f` |
| `workspaces/tier2_lab/12_weft_qec/scripts/v05_willow_dev_unified.py` | `f5c2eb9804b6131799f2957c3ff2d8f09e25e7d13624711e500a0e538a02c3d3` |
| `workspaces/tier2_lab/12_weft_qec/scripts/run_vault_final_audit3.py` | `bdbbe58999c20c2ebcd0134090e4ef5ad8aca52e6d2f87dc6bac04075019b55a` |
| `workspaces/tier2_lab/12_weft_qec/results/frozen_dev_manifest_v05.json` | `7d897f9da4ac317912d829f288eb24d82bed912794ae24d781927b7134ddbfcf` |

*(Plus `VAULT_FINAL_PREREG.md` itself — all 11 locked digests are verified at runner startup against `workspaces/tier2_lab/12_weft_qec/splits/LOCK_VAULT_FINAL_SHA256.txt` before reading any hardware data.)*

---

## 3. Pre-Registered Confirmatory Family (`H1, H3, H4`, Unchanged or Stricter Thresholds vs `VAL_DEV`)

All `20` `VAULT_FINAL` runs (`d7_at_q6_7` and `d5_at_q4_7`, `X`/`Z`, `r170, r190, r210, r230, r250`) are evaluated with **fail-not-drop accounting** and per-run geometry (`xy`, `n_stab`, `bulk_ts == 1..r-1`, `len(t_st)`) + `_cd_index.json` size assertions.

### `H1` — Order-3 Stratified Distant-Control Null Calibration + Strictly Tightened Order-4 Inflation Bound
- **`d7_o3` (`C_distant_ctrl`, `200` motifs/run, `crit3_d7 = 16.850`, `10` runs) & `d5_o3` (`C_distant_ctrl`, `200` motifs/run, `crit3_d5 = 15.579`, `10` runs) via `strat_1s_w0`:**
  - Across **ALL `10` runs per patch:** `total_bonf_hits <= 1`.
  - Across **`CLEAN_OR_MILD` runs (`frac_gt_2x_med < 0.005`, if any):** `avg_mean_g2_clean <= 1.25` **AND** `max_run_mean_g2_clean <= 1.40`.
  - Across **`BURST_ACTIVE` runs (`frac_gt_2x_med >= 0.005`, if any):** `max_run_mean_g2_burst <= 2.00` **AND** (when `n_pooled_burst_tests >= 1,000`) `pooled_burst_emp_q999 <= 12.8`. Any burst-active pass is framed strictly as bounded-mean tail control, never calibration.
- **`d7_o4_inflation_bound` (`D4_distant_ctrl4`, `100` quads/run, `crit4_d7 = 14.010`, `10` runs — explicitly tightened inflation bound, NOT nominal $\chi^2_1$ calibration):**
  - Requires **ALL THREE:** `avg_mean_g2 <= 1.60` **AND** `excess_mean_g2_per_window = (avg_mean_g2 - 1.0) / mean_n_windows <= 0.040` **AND** `max_run_abs_mean_w4_hat <= 1.5e-5`.
  - Per-run `controls_100` `mean G2` and `mean_w4_hat` are reported beside every Order-4 hit count, and hits with `G2 < 20` are omitted from headlines.

### `H3` — Order-4 / Order-3 Ratio $R_{4/3}$ Separation (`D1_diamond_t0` vs `B2_df` Enclosing Quads on `r170`)
- Evaluated on pre-registered primary `VAULT_FINAL` round **`rA = r170`** (`X_primary = X/r170` and `Z_primary = Z/r170`), using deterministic shot-cluster bootstrap (`B = 200`, fixed seeds `2026120801` and `2026120802`) over frozen `25` `D1` quads and `9` unique enclosing `B2_df` quads:
  - Both `X_primary` and `Z_primary` satisfy: `D1_mean > 0.55`, `B2_quads_mean < 0.45`, and `diff_boot_ci95[0] > 0.20`.
  - Report `D1_boot_mean`, `B2_quads_boot_mean`, and `diff_boot_mean` beside the point estimates (all `200` bootstrap replicates stored in `vault_final_audit3_sidecar.json`).

### `H4` — Frozen `DEV r50` Top-10 `Class II` Motif & Persistent Hotspot Replication
- **`class2_top10_rep`:** The frozen `10` strongest `DEV r50` `Class II` motifs satisfy `n_same_sign >= 8` (of `10`) **AND** `n_bonf_sig >= 5` (of `10`, against `crit3_d7`) on **every single `VAULT_FINAL` run (`10/10` runs: `X/Z` x `r170..r250`)**.
- **`persistent_hotspots` (`A1_same_3r` & `A4`):** Frozen persistent hotspot stabilizers **`0`** `(0, 8)` and **`26`** `(6, 12)` satisfy `A1_sig_48 == True` in **`>= 75%` (`>= 8/10`)** of `VAULT_FINAL` runs. Stabilizers `13` and `14` plus `decoder_prior_characterization_vs_RL_DEM` are logged descriptively only.

---

## 4. Scope Limitations & Binding Decision Map (`T12-S10`, `T12-S15`)

- **Local Burst Blindness Scope Limit:** Distant-stabilizer stratification (`d >= 4`) quarantines wide-footprint bursts and baseline drift, NOT strictly local bursts/cascades inside the `d < 4` exclusion halo.
- **Binding Decision Map (`overall_go = H1 ∧ H3 ∧ H4`):**
  1. `run_vault_final_audit3.py`'s computed `overall_go` (`H1 and H3 and H4`) binds unconditionally; **zero post-hoc threshold edits, family filtering, or re-tuning against `VAULT_FINAL` are permitted**.
  2. If **`overall_go == False`**, any failed hypothesis among `{H1, H3, H4}` is reported explicitly as **not confirmed on `VAULT_FINAL`**, and `AUDIT 3` fails cleanly (`NO-GO` for full confirmatory claims).
  3. If **`overall_go == True`**, **`H1`, `H3`, and `H4` are confirmed across disjoint `DEV`, `VAL_DEV`, and `VAULT_FINAL` splits**, while `H2` remains explicitly recorded as **not confirmed on `VAL_DEV`** and descriptive-only on `VAULT_FINAL`.

---

## 5. Exact One-Shot Unseal Command (Do NOT Run Before Fable Pre-Unseal GO & O.J.R. Authorization)
```bash
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 PYTHONDONTWRITEBYTECODE=1 \
  /opt/anaconda3/bin/python workspaces/tier2_lab/12_weft_qec/scripts/run_vault_final_audit3.py \
  --split vault_final --confirm-audit3-preunseal-go
```

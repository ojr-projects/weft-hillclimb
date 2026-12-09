# Claude Fable Handoff — Track `16_weft_pepbind` (`WEFT-PepBind`) `AUDIT 3` Pre-Unseal Re-Check (`v0.6.3`)

- **Track:** `16_weft_pepbind` (`WEFT-PepBind`)
- **Governance Stage:** `CONFIRMATORY — AWAITING AUDIT 3 PRE-UNSEAL GO` (`T16-S16` & `T16-S17` Remediation Re-Check)
- **Locked Runtime Scripts Commit:** `38f5538bde43ff1b52110694eb88cba090f2fc7d` (`c2b0dfc` preserves identical locked code & manifest SHA256s; `pepbind_core.py` untouched at `2536e793...`)
- **Vault Seal Status:** **`VAULT_FINAL` STRICTLY SEALED & UNOPENED.** Zero scripts have ever read `VAULT_FINAL` rows; safe `unseal_vault_final` CLI refusal checks exit `2`.

---

## 1. `T16-S16`, `T16-S17`, & Logged `T16-S14` Compliance Matrix

| Steer | Requirement | Implementation & Verification | Status |
|---|---|---|---|
| `T16-S16` #1 | Change ONLY `eval_out_of_split_paired_dd` nuisance step so additive block (`Z1` + covariates) is removed unconditionally | Separated bounded `Z1_c` (mandatory finite ridge `(1, 5, 20, 80)`, no `1e9`) from standardized `Ze` (optional ridge `(50..25000, 1e9)`); dropped slope-interaction columns. | **PASS** |
| `T16-S16` #2 | Write per-block penalty, additive-only `dR2`, `dR2_unif - add_only` + CIs for primary & each control | `run_v06_vault_final.py` emits `best_l2_z1`, `best_l2_ext`, `dR2_add_only_vs_null`, `dR2_unif_minus_add_only`, `var_d_raw`, `var_d_orth`, `explained_var_add_only`, `explained_var_unif`, `explained_var_unif_above_add`. | **PASS** |
| `T16-S16` #3 | Evidence before lock: `DPF3_r1_vs_r3` CI not `>0`; synthetic diff-additive + offset null; Panel 12 still passes | `DPF3_r1_vs_r3` `DEV -> VAL_DEV`: `add_only = +0.02531 [+0.01258, +0.03932]` -> **`dR2_unif = +0.00000 [0.0, 0.0]`** (`0/11` controls `CI>0`); **Panel 13 OOS (50 reps) = `0.040 [0.0049, 0.1371]`**; **Panel 12 OOS (30 reps) = `0.967 [0.8278, 0.9992]`**. | **PASS** |
| `T16-S16` #4–#5 | Re-run gate, parity, power; re-stamp scorer; fix prereg §1.3 & `DPF3_r1_vs_r3` note; H1/H3/controls/window/thresholds untouched | Re-ran `v06_oos_dd_gate.json`, `v06_dev_to_valdev_parity.json`, `v06_vault_power.json` (`scripts_dirty=False`); updated prereg & re-stamped `score_v06_audit3_vault_final.py`; H1/H3/controls/window/thresholds untouched. | **PASS** |
| `T16-S17` | Fix §3A `v0.5` column, 6-mer scope note, power upper-bound caveat, H3 parity framing, `Hs_DPP4` CI/resid note, `2/8` standalone null count, `expvar`, tube/peptide replication scope, scorer size checks & docstring | Every item explicitly updated in `VAULT_FINAL_PREREGISTRATION.md`, `score_v06_audit3_vault_final.py`, `STATUS.md`, `LAB_NOTEBOOK.md`, and §2–§5 below. | **PASS** |
| `T16-S14` #1–#7 | (#1) `H1, H2_Primary, H3` only; (#2) gating/rule per item; (#3) `VAL_DEV`-scale H3, `VAULT_FINAL` `N/C`, power per gate; (#4) `DEV` `30/20/500` pre-noise nulls; (#5) disk-hash scorer; (#6) no `"rewiring"` in titles/names; (#7) one shot & `T16-S10` | All 7 logged items satisfied verbatim and verified by `score_v06_audit3_vault_final.py --check-lock-only` (`exit 0`). | **PASS** |

---

## 2. Cryptographic Lock & Verified Artifact Ledger (Full 64-Char SHA256)

| Artifact | SHA256 | Notes |
|---|---|---|
| `workspaces/tier2_lab/16_weft_pepbind/scripts/pepbind_core.py` | `2536e793ac10d1f1c75ee7baf752746e52bebcd876ea1eb84785f5a99de5f866` | Frozen `v0.6` (`c6d5464`, completely unchanged) |
| `workspaces/tier2_lab/16_weft_pepbind/scripts/run_v06_vault_final.py` | `e84c3e4899f072bb78ca84f188e3ac91b9659cb2012fea137f162da71249d905` | Locked at `38f5538` (`v0.6.3` block-separated nuisance) |
| `workspaces/tier2_lab/16_weft_pepbind/scripts/score_v06_audit3_vault_final.py` | `413bee0af4c33db829bda7d29f899bfe60e48e1d2d981670f9beb33c06ef1c53` | Re-stamped `LOCK`, asserts §2 eval sizes, `--check-lock-only` exit `0` |
| `workspaces/tier2_lab/16_weft_pepbind/splits/VAULT_FINAL_PREREGISTRATION.md` | `273a82cd53ec5da614af821222393c50afb171ba6b7db69542fda73e30a3e224` | Updated §1.3, `T16-S16`, & `T16-S17` |
| `workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json` | `29a8af8a7df87e18ee5aa89d80520fdc8ddd11c89c1ff290634e4ebce3334161` | Unchanged SHA256 split manifest |
| `workspaces/tier2_lab/16_weft_pepbind/results/v01_pepbind_gate.json` | `4528cd18b53b827d1552170a953164aabf4b745ea654a62bd3ebda86d9d408f4` | 12-panel `v0.6` gate (`14/14 PASS`, `scripts_dirty=False`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_dev_pre_noise_nulls.json` | `84efd5b9c6dd420c9e652448a11432f7b1040d1d907ed0558f7c57b7f917fd9f` | 8 `DEV` standalone pre-noise nulls (`scripts_dirty=False`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_oos_dd_gate.json` | `5c474516e9d1c1bc2375d258573870fc77e5441bcd33c6942b52569eb45035ba` | `v0.6.3` `P8–P13` OOS + 8 `DEV` OOS pre-noise nulls (`scripts_dirty=False`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_dev_to_valdev_parity.json` | `8c073c735227ff6c7a7b663a17c160b4ada5606ba0a5871b37adc4c84cb3da85` | `v0.6.3` `DEV -> VAL_DEV` parity (`scripts_dirty=False`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_vault_power.json` | `396108aaa822034ac5f6512ebda3fd1610e4c6f387a8c995eda2ccefc6b23f43` | `v0.6.3` 20-draw upper-bound `VAULT_FINAL` power (`scripts_dirty=False`) |

---

## 3. `v0.6.3` Parity & `T16-S17` Corrected Ledgers (`DEV` & `VAL_DEV` Only)

### A. `H3` (`pTyr-Var`) — Verbatim `v05_confirmatory_VAL_DEV.json` Baseline vs. `DEV -> VAL_DEV` `v0.6.3` Parity
*(Disclosure per `T16-S17`: Because `v0.6` SIM changes were motivated by `VAL_DEV`, `DEV -> VAL_DEV` is diagnostic parity only, NOT an independent replication of `v0.6`; `AUDIT 2` [`v05_confirmatory_VAL_DEV.json`] remains the `VAL_DEV` record, and `VAULT_FINAL` is the clean confirmatory test.)*

| Benchmark | Committed `v0.5` `VAL_DEV` CV (`v05_confirmatory_VAL_DEV.json`) | `v0.6.3` `DEV -> VAL_DEV` Parity OOS (`boot_diff_sim_vs_ols1d`) | Model Kind |
|---|---|---|---|
| **`c-Src`** (Active-4) | `+0.0579 [+0.0170, +0.1000]` | `+0.1210 [+0.0627, +0.1762]` | `spline` |
| **`Fyn`** (Active-4) | `-0.0017 [-0.0661, +0.0661]` | `+0.0960 [+0.0296, +0.1720]` | `spline` |
| **`Hck`** (Active-4) | `+0.0364 [-0.0571, +0.1330]` | `+0.1502 [+0.0759, +0.2239]` | `spline` |
| **`FGFR1`** (Active-4) | `+0.0856 [+0.0162, +0.1444]` | `+0.1245 [+0.0401, +0.2259]` | `spline` |
| **`c-Abl`** | `-0.0715 [-0.1954, +0.0237]` | `+0.0566 [+0.0034, +0.1151]` | `iso2` |
| **`AncSZ`** | `+0.0281 [-0.0089, +0.0728]` | `+0.0163 [+0.0002, +0.0370]` | `spline` |
| **`EPHB1`** | `+0.0018 [-0.1112, +0.0884]` | `+0.0838 [+0.0240, +0.1354]` | `spline` |
| `4G10` (Pan-pTyr Antibody) | `-0.0028 [-0.0258, +0.0187]` | `-0.0204 [-0.0610, +0.0109]` | `iso2` |

### B. `H2_Primary` (`v0.6.3` `DEV -> VAL_DEV`, `>= 10`-aa `8mer_ge10`, `sym_qmap`, `30/20/500`)
*(Replication scope per `T16-S17`: splits divide peptide clusters from one experiment with three tubes per enzyme — tests unseen peptides, not independent enzyme tubes.)*

| Series | `l2=(z1, ext)` | `var_d_raw` | `dR2_add_only` | `dR2_unif` (Gated Target) | `dR2_unif_minus_add` | `expvar_unif` (Abs.) |
|---|---|---|---|---|---|---|
| **`PRIMARY 8mer_ge10`** (`>= 10` aa) | `(80, 1e9)` | `0.28904` | `+0.02427 [+0.01333, +0.03609]` | **`+0.02212 [+0.01543, +0.02958]`** | `+0.02155 [+0.01544, +0.02922]` | **`+0.006240`** |
| `sensitivity_6mer` *(all lengths, non-gating)* | `(80, 25000)` | `0.29413` | `+0.03576 [+0.02418, +0.04842]` | `+0.02236 [+0.01721, +0.02735]` *(v0.6.2 was `+0.0020`)* | `+0.02155 [+0.01626, +0.02727]` | `+0.006343` |
| `DPP4_r1_vs_r2` | `(80, 5000)` | `0.04465` | `-0.01141 [-0.03316, +0.01061]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `+0.00000 [-0.00004, +0.00005]` | `0.000000` |
| `DPP4_r2_vs_r3` | `(80, 25000)` | `0.05126` | `-0.00863 [-0.01459, -0.00291]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `+0.00007 [-0.00001, +0.00013]` | `0.000000` |
| `DPP4_r1_vs_r3` | `(80, 1e9)` | `0.04952` | `-0.00747 [-0.01207, -0.00244]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `-0.00000 [-0.00001, -0.00000]` | `0.000000` |
| `DPF3_r1_vs_r2` | `(80, 1e9)` | `0.04959` | `-0.00275 [-0.00918, +0.00457]` | `-0.00542 [-0.01110, +0.00017]` (`p=0.970`) | `-0.00544 [-0.01103, -0.00005]` | `-0.000269` |
| `DPF3_r2_vs_r3` | `(80, 25000)` | `0.03807` | `-0.00016 [-0.00612, +0.00493]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `-0.00000 [-0.00001, +0.00000]` | `0.000000` |
| **`DPF3_r1_vs_r3`** (`T16-S16`) | **`(20, 1e9)`** | `0.05126` | **`+0.02531 [+0.01258, +0.03932]`** | **`+0.00000 [0.0, 0.0]` (`p=1.000`)** | `-0.00000 [-0.00001, +0.00000]` | **`0.000000`** |
| `DPP4_r1_vs_T_g15_c010_r2` | `(80, 1e9)` | `0.04998` | `+0.00629 [+0.00051, +0.01229]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `-0.00001 [-0.00007, +0.00004]` | `0.000000` |
| `DPF3_r1_vs_T_g15_c010_r2` | `(80, 25000)` | `0.04582` | `+0.01145 [+0.00325, +0.01890]` | `+0.00042 [-0.00014, +0.00101]` (`p=0.110`) | `+0.00039 [-0.00026, +0.00111]` | `+0.000019` |
| `DPP4_r1_vs_r2_to_DPF3_marg` | `(80, 1e9)` | `0.04324` | `-0.00124 [-0.00562, +0.00321]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `+0.00012 [+0.00006, +0.00017]` | `0.000000` |
| `DPF3_r1_vs_r2_to_DPP4_marg` | `(80, 1e9)` | `0.08053` | `+0.01340 [+0.00303, +0.02333]` | `+0.00069 [-0.00003, +0.00144]` (`p=0.034`) | `+0.00071 [+0.00002, +0.00149]` | `+0.000055` |
| `noenz_135_vs_246` | `(80, 1e9)` | `0.00936` | `-0.00122 [-0.00275, +0.00041]` | `-0.00004 [-0.00062, +0.00046]` (`p=0.557`) | `-0.00005 [-0.00060, +0.00050]` | `-0.000000` |

**`0/11` controls have `dR2_unif CI95_low > 0`.** Primary lower bound **`+0.01543`** exceeds the highest control upper bound **`+0.00144`** (`expvar +0.006240` vs. max control `+0.000055`).

### C. `H1` (`qPISA` Monotone-Floor) & `Hs_DPP4` Residual Note (`T16-S17`)
- `Ce_DPF3_3site_clamped_cov`: `+0.0580 [+0.03954, +0.07356]` vs `OLS+Pair` (`standalone residual dR2_unif = -0.00304 < 0.015`).
- `Ce_DPF3_6site_clamped_cov`: `+0.1194 [+0.10253, +0.13885]` vs `OLS+Pair` (`standalone residual dR2_unif = +0.00350 < 0.015`).
- `Hs_DPP4_6site_clamped_cov`: gated on point estimate vs `OLS+Pair` (`+0.0306`, ungated `CI95 = [+0.02168, +0.04102]` reported alongside) AND `vs_OLS1D CI95_low > 0` (`+0.0975 [+0.08468, +0.11122]`). Standalone `VAL_DEV` residual pairwise gain is **`+0.00819 [+0.00461, +0.01228]`**.

---

## 4. `v0.6.3` Synthetic OOS Gate, `DEV` Pre-Noise Nulls, & Upper-Bound Power

| Suite | Metric | Result | Notes |
|---|---|---|---|
| **Panel 8 OOS (50)** | Additive Diff Links | `0.020 [0.0005, 0.1065]` | `<= 0.10` (`Wilson 0.05` covered) |
| **Panel 9 OOS (50)** | Shared Epistasis Diff Links | **`0.000 [0.0, 0.0711]`** | `<= 0.10` |
| **Panel 10 OOS (50)** | Low-Noise Replicate + Gain | **`0.000 [0.0, 0.0711]`** | `<= 0.10` |
| **Panel 11 OOS (50)** | Heavy-Tail Student-t(df=2.5) | `0.040 [0.0049, 0.1371]` | `<= 0.10` |
| **Panel 12 OOS (30)** | Planted Differential Power | **`0.967 [0.8278, 0.9992]`** | `>= 0.90` (`med dR2 = +0.14179`) |
| **Panel 13 OOS (50, NEW `T16-S16`)** | Diff Additive Profiles + Offset (No Pairwise) | **`0.040 [0.0049, 0.1371]`** | `<= 0.10` (`Wilson 0.05` covered) |
| **`DEV` 60/40 OOS Nulls (8)** | Pre-noise / min-med / rank-map (`C_tr=1,509`) | **`0/8` `CI95_low > 0`** (`7/8` exact `0.0`, `max UB = +0.000615`) | vs. `REAL r1` `+0.00312 [-0.00069, +0.00692]` (`est > max_null_ub`) & `REAL common` **`+0.00169 [+0.00052, +0.00274]`** (`p=0.0060`) |
| **`DEV` Standalone Nulls (8)** | `run_v06_dev_pre_noise_nulls.py` (`30/20/500`) | **`2/8` `CI95_low > 0`**, **`1/8` scan hit** (`max est = +0.00090`, `max UB = +0.00175`) | vs. `REAL r1` `+0.02107 [+0.01440, +0.02903]` |

**20-Draw Upper-Bound Power at `VAULT_FINAL` Sizes (`v06_vault_power.json`):**  
`H1`: `0.80` (`Item 1 = 0.95`, `Item 2 = 0.80`, failing in `4/20` draws); **`H2_Primary`: `1.00`** (`Item 1 = 1.00`, `Item 2 = 1.00`, `primary_lb > max_3ctrl_ub = 1.00`, `med dR2 = +0.01113`; excludes H2 Item 3 & 8/11 controls); `H3`: `0.95` (`Active-4 = 0.95`, `TyrFree = 1.00`); **Joint all-3 upper bound = `0.80`**.

---

## 5. Operational Note & Short Re-Check Prompt for Claude Fable

*(Note for O.J.R.: Root `AUDIT_STATE.md` still has no Track 16 row and was left untouched per concurrent-chat `AGENTS.md` §1 rules.)*

```text
Short AUDIT 3 pre-unseal re-check of Track 16 (`v0.6.3`) for `T16-S16` and `T16-S17` in read-only mode.
Read `docs/audit/AUDIT_LOG.md` (`T16-S16`, `T16-S17`), `docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3_PREUNSEAL.md`, `workspaces/tier2_lab/16_weft_pepbind/splits/VAULT_FINAL_PREREGISTRATION.md`, `workspaces/tier2_lab/16_weft_pepbind/scripts/run_v06_vault_final.py`, `workspaces/tier2_lab/16_weft_pepbind/scripts/run_v06_oos_dd_gate.py`, and `workspaces/tier2_lab/16_weft_pepbind/scripts/score_v06_audit3_vault_final.py` plus `v06_oos_dd_gate.json`, `v06_dev_to_valdev_parity.json`, and `v06_vault_power.json`.
Verify `T16-S16` (block-separated additive removal, per-block penalties, `dR2_add_only`/`dR2_unif_minus_add_only`/`expvar`, `DPF3_r1_vs_r3 = 0.0000 [0, 0]`, Panel 13 OOS, Panel 12 OOS), `T16-S17` corrections, untouched H1/H3/controls/window/thresholds, and sealed `VAULT_FINAL`. If clean, issue `AUDIT 3 PRE-UNSEAL GO`.
```

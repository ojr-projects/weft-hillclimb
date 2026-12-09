# Claude Fable Handoff — Track `16_weft_pepbind` (`WEFT-PepBind`) `AUDIT 3` Pre-Unseal Submission (`v0.6.2`)

- **Track:** `16_weft_pepbind` (`WEFT-PepBind`)
- **Governance Stage:** `CONFIRMATORY — AWAITING AUDIT 3 PRE-UNSEAL GO` (Path 2: `v0.6.2` SIM tail-Jacobian + Neyman-residualized pooled OOS `DEV + VAL_DEV -> VAULT_FINAL`)
- **Locked Runtime Scripts Commit:** `bb03991c348253994d85c622d3e164c654eb0757` (`origin/main`)
- **Vault Seal Status:** **`VAULT_FINAL` STRICTLY SEALED & UNREAD.** Zero scripts have ever opened `VAULT_FINAL` rows; `--mode unseal_vault_final` fails closed (`exit 2` on all 3 CLI refusal tests).

---

## 1. `T16-S14` & `T16-S15` Steer Compliance Matrix

| Steer | Requirement | Implementation & Verification | Status |
|---|---|---|---|
| `T16-S14` #1 | Carry forward ONLY `H1`, `H2_Primary`, `H3` (drop retired pair/cell localization; explicit gating vs non-gating rules + binary overall pass rule) | Enforced in `VAULT_FINAL_PREREGISTRATION.md`, `run_v06_vault_final.py` (`hypotheses=["H1","H2_Primary","H3"]`), and `score_v06_audit3_vault_final.py`. Zero localization gating anywhere. | **PASS** |
| `T16-S14` #2 | Pre-register exact `VAULT_FINAL` `$N$` and `$C$` before unseal | Derived by subtraction from `split_hashes.json` without reading `VAULT_FINAL`: `qPISA 6mer` `11,384 / 1,564`, `pTyr-Var 1Y` `2,015 / 537`, `pTyr-Var 0Y` `93 / 72`. | **PASS** |
| `T16-S14` #3 | 20-draw `DEV+VAL_DEV` conservative power at exact `$C_{\text{ev}}$` >= 0.70 for every gating gate | `run_v06_vault_power.py` (`v06_vault_power.json`): `H1 Item1 = 0.95`, `H1 Item2 = 0.80` (`H1 joint = 0.80`); `H2_Primary Item1 = 0.95`, `Item2 = 0.95`, `joint = 0.95`; `H3 Active-4 = 0.95`, `TyrFree = 1.00`, `H3 joint = 0.95`; **all-3 joint = `0.80`**. | **PASS** |
| `T16-S14` #4 | Standalone pre-noise monotone/hard-censoring null script (`DEV` only, `30/20/500`) + OOS gate | `run_v06_dev_pre_noise_nulls.py` (`max UB = +0.00175` vs real `r1` `+0.02107 [+0.01440, +0.02903]`) AND `run_v06_oos_dd_gate.py` (`ALL_OOS_DD_GATES_PASSED=True`: `P8=0.020, P9=0.000, P10=0.000, P11=0.000, P12=1.000`; `0/8` `DEV` OOS pre-noise false hits). | **PASS** |
| `T16-S14` #5 | Executable deterministic scorer hashing `pepbind_core.py`, runner, prereg, and `split_hashes.json` on disk (`--check-lock-only`) | `score_v06_audit3_vault_final.py --check-lock-only` exits `0` (`DISK_LOCK_OK`) and checks git ancestry + zero diff from `bb03991`, `scripts_dirty=False`, `h2_design="pooled_oos"`, and 11 controls. | **PASS** |
| `T16-S14` #6 | Disclose `VAL_DEV`-motivated `v0.6`/`v0.6.2` upgrades & pooling honestly; retire "rewiring" terminology | Full disclosure in `VAULT_FINAL_PREREGISTRATION.md` §1 and §3; replaced throughout with "differential pairwise structure in the paired contrast". | **PASS** |
| `T16-S14` #7 | All pre-unseal scripts & JSONs clean (`scripts_dirty: false`) | Verified `scripts_dirty: false` in `v01_pepbind_gate.json`, `v06_dev_pre_noise_nulls.json`, `v06_oos_dd_gate.json`, `v06_dev_to_valdev_parity.json`, and `v06_vault_power.json`. | **PASS** |
| `T16-S15` | No ratios vs zero-penalty controls; label `0Y` as data-integrity check; note `Hs_DPP4` residual epistasis | Observed in `VAULT_FINAL_PREREGISTRATION.md`, `score_v06_audit3_vault_final.py`, `STATUS.md`, and `LAB_NOTEBOOK.md`. | **PASS** |

---

## 2. Cryptographic Lock & Verified Artifact Ledger (Full 64-Char SHA256)

| Artifact | SHA256 | Notes |
|---|---|---|
| `workspaces/tier2_lab/16_weft_pepbind/scripts/pepbind_core.py` | `2536e793ac10d1f1c75ee7baf752746e52bebcd876ea1eb84785f5a99de5f866` | Frozen `v0.6` (`git_sha` base `c6d5464`, unchanged) |
| `workspaces/tier2_lab/16_weft_pepbind/scripts/run_v06_vault_final.py` | `3d1bf5b49ccbc888cd68fc907f851fe3ade51ea0ce381e60f1e52bfa13f8b526` | Locked at `bb03991` (`v0.6.2` Neyman-OOS) |
| `workspaces/tier2_lab/16_weft_pepbind/scripts/score_v06_audit3_vault_final.py` | `dc77c44b037806ce4ae0cd017dcc546dc09b6225f7021c4496994e1d1e81a41a` | Stamped `LOCK`, `--check-lock-only` exit `0` |
| `workspaces/tier2_lab/16_weft_pepbind/splits/VAULT_FINAL_PREREGISTRATION.md` | `949b88aa1e6f0c4f1808e2e3c3842c11823560c96bafdc2ef6a97b4ea430d734` | Pre-unseal binding protocol |
| `workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json` | `29a8af8a7df87e18ee5aa89d80520fdc8ddd11c89c1ff290634e4ebce3334161` | Unchanged SHA256 split manifest |
| `workspaces/tier2_lab/16_weft_pepbind/results/v01_pepbind_gate.json` | `4528cd18b53b827d1552170a953164aabf4b745ea654a62bd3ebda86d9d408f4` | 12-panel `v0.6` gate (`14/14 PASS`, `scripts_dirty=False`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_dev_pre_noise_nulls.json` | `84efd5b9c6dd420c9e652448a11432f7b1040d1d907ed0558f7c57b7f917fd9f` | 8 `DEV` standalone pre-noise nulls (`scripts_dirty=False`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_oos_dd_gate.json` | `cc6826a500fe16472ee762a369547f4d4f1fae8fbf8274fee354f14bf8a8198d` | `P8–P12` OOS + 8 `DEV` OOS pre-noise nulls (`scripts_dirty=False`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_dev_to_valdev_parity.json` | `a5b9a09654838786b14e6c23c1ba3d0bce012be971f8fe2303bd5fb14ef1b46c` | `DEV -> VAL_DEV` full `v0.6.2` parity (`scripts_dirty=False`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_vault_power.json` | `4c6ab42567245cb5bee944a4dfc512106ea06bfda7649f2b81aa9d6310198755` | 20-draw conservative `VAULT_FINAL` power (`scripts_dirty=False`) |

---

## 3. `v0.6.2` Method Upgrades vs. `v0.5` Parity (`DEV -> VAL_DEV`, Exact Artifacts)

### A. `H3` (`pTyr-Var`) Tail-Jacobian Fix + `iso2` Fallback + Pooled Training
In `v0.5` `VAL_DEV` standalone CV (`C_va ≈ 100`/fold), zero-ridge `(0.0, 0.0)` and raw-`$N$` `$n_{\text{act}}$` overfit skewed tails on `c-Abl` (`-0.0715`) and `EPHB1` (`+0.0002`). With `v0.6` (`min(N, 2.5*C)/kurt`, `$C \ge 3P$` gating for `(0, 0)`, curve-aligned CV, `iso2`) and `DEV -> VAL_DEV` OOS evaluation:

| Benchmark | `v0.5` `VAL_DEV` Standalone CV | `v0.6.2` `DEV -> VAL_DEV` OOS (`boot_diff_sim_vs_ols1d`) | Model Kind |
|---|---|---|---|
| **`c-Src`** (Active) | `+0.0579 [+0.0170, +0.1000]` | **`+0.1210 [+0.0627, +0.1762]`** | `spline` |
| **`Fyn`** (Active) | `+0.0320 [-0.0252, +0.0956]` | **`+0.0960 [+0.0296, +0.1720]`** | `spline` |
| **`Hck`** (Active) | `+0.0024 [-0.0442, +0.0488]` | **`+0.1502 [+0.0759, +0.2239]`** | `spline` |
| **`FGFR1`** (Active) | `+0.0856 [+0.0162, +0.1444]` | **`+0.1245 [+0.0401, +0.2259]`** | `spline` |
| **`c-Abl`** | `-0.0715 [-0.1592, +0.0268]` | **`+0.0566 [+0.0034, +0.1151]`** | `iso2` |
| **`AncSZ`** | `+0.0131 [-0.0003, +0.0273]` | **`+0.0163 [+0.0002, +0.0370]`** | `spline` |
| **`EPHB1`** | `+0.0002 [-0.0493, +0.0490]` | **`+0.0838 [+0.0240, +0.1354]`** | `spline` |
| `4G10` (Pan-pTyr Antibody) | `-0.0028 [-0.0258, +0.0187]` | **`-0.0204 [-0.0610, +0.0109]`** | `iso2` |

All `7/7` kinases clear `CI95_low > 0`; `4G10` remains cleanly `<= 0` (`CI95_low = -0.0610`), and all `7/7` kinases satisfy `mean_0Y < mean_1Y` and `sd_0Y < sd_1Y` (`v06_dev_to_valdev_parity.json`).

### B. `H2_Primary` Neyman-Residualized Pooled OOS (`DEV -> VAL_DEV`, `8mer_ge10`, `sym_qmap`)
- **Primary `Hs_DPP4 vs. Ce_DPF3`:** **`dR2_unif = +0.03112 [+0.01926, +0.04469]` (`p = 0.0020`)** (`r2_vhse = +0.01175`, `r2_cell361 = +0.02181`), clearing **`primary_lb (+0.01926) > max_ctrl_ub (+0.01397)`** without dividing by zero controls (`T16-S15`).
- **All 11 OOS Split-Matched Controls (`2/11` `CI95_low > 0`):**
  - 5/11 (`DPP4_r1_vs_r2`, `r2_vs_r3`, `r1_vs_r3`, `DPP4_r1_vs_T_g15_c010_r2`, `DPP4_r1_vs_r2_to_DPF3_marg`): **`+0.00000 [0.0, 0.0]` (`p = 1.0000`)**.
  - `DPF3_r1_vs_r2`: `-0.00549 [-0.01081, +0.00036]`; `DPF3_r2_vs_r3`: `+0.00113 [-0.00022, +0.00243]`; `DPF3_r1_vs_r2_to_DPP4_marg`: `+0.00184 [-0.00141, +0.00506]`; `noenz_135_vs_246`: `+0.00001 [-0.00056, +0.00052]`.
  - 2/11 `CI95_low > 0`: `DPF3_r1_vs_r3` (`+0.00731 [+0.00136, +0.01397]`, `p=0.0060`, driven by ~9% lower dispersion in `DPF3` tube 3 `sd=0.745–0.777` vs `0.809–0.847`) and `DPF3_r1_vs_T_g15_c010_r2` (`+0.00091 [+0.00034, +0.00158]`, `p=0.0020`). Both satisfy `Item 3` (`n_ctrl_ci_gt0 = 2 <= 2` AND `max_ctrl_est = +0.00731 < 0.25 * 0.03112 = 0.00778`).

### C. `H1` (`qPISA` Monotone-Floor, `DEV -> VAL_DEV`)
- `Ce_DPF3_3site_clamped_cov`: **`+0.0580 [+0.03954, +0.07356]`** vs `OLS+Pair` (standalone residual `-0.00304 < 0.015`).
- `Ce_DPF3_6site_clamped_cov`: **`+0.1194 [+0.10253, +0.13885]`** vs `OLS+Pair` (standalone residual `+0.00350 < 0.015`).
- `Hs_DPP4_6site_clamped_cov`: **`+0.0306 [+0.02168, +0.04102]`** vs `OLS+Pair`, **`+0.0975 [+0.08468, +0.11122]`** vs `OLS-1D` (note real pairwise epistasis in `Hs_DPP4` boosts `OLS+Pair` `0.6132 -> 0.6801`).

---

## 4. Pre-Noise Nulls (`DEV`) & Synthetic OOS Gate (`v06_oos_dd_gate.json`)

| Suite | Metric | Result | Target / Separation |
|---|---|---|---|
| **Panel 8 OOS (50)** | Additive Diff Links FPR | `0.020 [0.0005, 0.1065]` | `<= 0.10` (`Wilson 0.05` covered) |
| **Panel 9 OOS (50)** | Shared Epistasis Diff Links FPR | **`0.000 [0.0, 0.0711]`** | `<= 0.10` |
| **Panel 10 OOS (50)** | Low-Noise Replicate + 1.6x Gain FPR | **`0.000 [0.0, 0.0711]`** | `<= 0.10` |
| **Panel 11 OOS (50)** | Heavy-Tail Student-t(df=2.5) FPR | **`0.000 [0.0, 0.0711]`** | `<= 0.10` |
| **Panel 12 OOS (30)** | Planted Differential Power | **`1.000 [0.8843, 1.0000]`** | `>= 0.90` (`med dR2 = +0.15103`) |
| **`DEV` 60/40 OOS Nulls (8)** | Pre-noise / min-med / rank-map OOS | **`0/8` `CI95_low > 0`** (`max UB = +0.00080`) | Real single-rep `r1`: `+0.00537 [+0.00090, +0.00938]` |
| **`DEV` Standalone Pre-Noise (8)** | `run_v06_dev_pre_noise_nulls.py` | `max est = +0.00090`, `max UB = +0.00175` | Real single-rep `r1`: `+0.02107 [+0.01440, +0.02903]` |

---

## 5. Conservative Empirical Power at Exact `VAULT_FINAL` Evaluation Sizes (`v06_vault_power.json`, 20 Draws)

- **`H1` (`qPISA` `C_tr=2,805 -> C_ev=1,564`):** `Item 1 = 0.95` (`Ce_DPF3_3site=0.95`, `Ce_DPF3_6site=1.00`, `Hs_DPP4_6site_vs_olspair_est>0=1.00`, `Hs_DPP4_6site_vs_ols1d_ci>0=1.00`), `Item 2 = 0.80` (`3site=0.80`, `6site=0.90`), **Joint `H1 = 0.80`**.
- **`H2_Primary` (`8mer_ge10` OOS):** `Item 1 (CI95_low > 0) = 0.95`, `Item 2 (> max 3 ctrls) = 0.95`, **Joint `H2 = 0.95`**, `primary_lb > max_3ctrl_ub = 0.90` (`median dR2 = +0.01643`).
- **`H3` (`pTyr-Var` `C_tr=844 -> C_ev=537`, `0Y C_ev=72`):** `Active-4 rule = 0.95` (`median mean = +0.10922`), `Tyr-Free = 1.00`, **Joint `H3 = 0.95`**.
- **Joint All 3 Hypotheses:** **`0.80`** (strictly conservative relative to full `VAULT_FINAL` training pools of `4,369` and `1,381` clusters).

---

## 6. Operational Note & Copy-Paste Prompt for Claude Fable

*(Note for O.J.R.: Root `AUDIT_STATE.md` was left untouched per concurrent-chat `AGENTS.md` §1 rules.)*

```text
Audit Track 16 (`WEFT-PepBind` v0.6.2) `AUDIT 3` pre-unseal submission in read-only mode.
Read `docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3_PREUNSEAL.md` and `workspaces/tier2_lab/16_weft_pepbind/splits/VAULT_FINAL_PREREGISTRATION.md`, verify `T16-S14` (#1-#7) & `T16-S15` compliance across `score_v06_audit3_vault_final.py`, `run_v06_vault_final.py`, `v06_oos_dd_gate.json`, `v06_dev_pre_noise_nulls.json`, `v06_dev_to_valdev_parity.json`, and `v06_vault_power.json`, and confirm `VAULT_FINAL` remains sealed.
If clean, issue `AUDIT 3 PRE-UNSEAL GO` authorizing the single-shot `--mode unseal_vault_final --confirm-audit3-preunseal-go` run.
```

# Claude Fable Handoff — Track `16_weft_pepbind` (`WEFT-PepBind`) `AUDIT 3` (`VAULT_FINAL` Confirmatory Confirmation)

- **Track:** `16_weft_pepbind` (`WEFT-PepBind`)
- **Governance Stage:** `CONFIRMATORY — AWAITING AUDIT 3 FINAL CONFIRMATION` (`AUDIT 3 PRE-UNSEAL GO` issued at `c01b588`; one-shot `VAULT_FINAL` unseal executed cleanly)
- **Raw Unseal Commit (`T16-S10`, pre-scoring):** `3254cf639379f8338286a1a5d2ef23b16d67a7c0`
- **Deterministic Verdict (`score_v06_audit3_vault_final.py`):** **`OVERALL_AUDIT3_PASS = True`** (`PROVENANCE = PASS`, `H1 = PASS`, `H2_Primary = PASS`, `H3 = PASS`)

---

## 1. `T16-S10` Raw Commit, Provenance & Cryptographic Lock Ledger (Full 64-Char SHA256)

| Artifact | SHA256 | Role & Verification |
|---|---|---|
| `workspaces/tier2_lab/16_weft_pepbind/scripts/pepbind_core.py` | `2536e793ac10d1f1c75ee7baf752746e52bebcd876ea1eb84785f5a99de5f866` | Frozen `v0.6` (`c6d5464`, byte-identical) |
| `workspaces/tier2_lab/16_weft_pepbind/scripts/run_v06_vault_final.py` | `e84c3e4899f072bb78ca84f188e3ac91b9659cb2012fea137f162da71249d905` | Locked `v0.6.3` (`38f5538`, byte-identical) |
| `workspaces/tier2_lab/16_weft_pepbind/scripts/score_v06_audit3_vault_final.py` | `413bee0af4c33db829bda7d29f899bfe60e48e1d2d981670f9beb33c06ef1c53` | Locked scorer (`3755b74`, zero diffs) |
| `workspaces/tier2_lab/16_weft_pepbind/splits/VAULT_FINAL_PREREGISTRATION.md` | `273a82cd53ec5da614af821222393c50afb171ba6b7db69542fda73e30a3e224` | Locked prereg (`3755b74`, byte-identical) |
| `workspaces/tier2_lab/16_weft_pepbind/splits/split_hashes.json` | `29a8af8a7df87e18ee5aa89d80520fdc8ddd11c89c1ff290634e4ebce3334161` | Split & input manifest (`22/22` provenance checks `True`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_vault_final_confirmatory.json` | `e59e5cec7327f1a3d1a766e370896611eac77419ac8792833d07ab0bf00b0d79` | One-shot raw output (`git_sha=c01b588`, `scripts_dirty=False`, `772.75s`, commit `3254cf6`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_vault_final_confirmatory_stdout.log` | `da02b40d6177c4f6bda08d7396245d66eacc560a60d2d05f5bbe3347abd469f2` | Raw `tee` stdout log (`3254cf6`) |
| `workspaces/tier2_lab/16_weft_pepbind/results/v06_audit3_scorecard.json` | `ee9ccf0652db6f86317f71155649b9470c132869e9f9ac7591f282d14409911f` | Deterministic `AUDIT 3` scorecard (`OVERALL_AUDIT3_PASS=True`) |

**Exact `VAULT_FINAL` Cohort Sizes Emitted by Run (`sizes`):**
- `train_qpisa_6mer`: `N = 30,166, C = 4,369` -> **`eval_qpisa_6mer`: `N = 11,384, C = 1,564`** (matches prereg §2 verbatim)
- `train_qpisa_8mer_ge10`: `N = 21,136, C = 3,948` -> **`eval_qpisa_8mer_ge10`: `N = 7,919, C = 1,394`**
- `train_ptyrvar_singleY`: `N = 5,367, C = 1,381` -> **`eval_ptyrvar_singleY`: `N = 2,015, C = 537`** (matches prereg §2 verbatim)
- **`eval_ptyrvar_tyrfree`: `N = 93, C = 72`** (matches prereg §2 verbatim)

---

## 2. Deterministic Scorecard (`v06_audit3_scorecard.json`) & Full `VAULT_FINAL` Findings

### A. `H1` — `qPISA` Monotone-Floor Artifact & Pairwise Dissipation: **`PASS`** (`item1=True`, `item2=True`)
| Fit (`DEV + VAL_DEV -> VAULT_FINAL`) | `OLS-1D` `$R^2$` | `OLS+Pair` `$R^2$` | `SIM-1D` `$R^2$` (`spline`) | `SIM-1D - OLS+Pair` `[95% CI]` | `SIM-1D - OLS-1D` `[95% CI]` | `eval_standalone_cv` Residual `dR2_unif` |
|---|---|---|---|---|---|---|
| `Ce_DPF3_3site_clamped_cov` *(Gating)* | `0.4969` | `0.6396` | `0.6930` | **`+0.05335 [+0.03784, +0.06998]`** | `+0.19611 [+0.16588, +0.22253]` | **`+0.00044 [-0.00106, +0.00207]`** (`< 0.015`) |
| `Ce_DPF3_6site_clamped_cov` *(Gating)* | `0.5005` | `0.6388` | `0.7186` | **`+0.07984 [+0.06201, +0.09585]`** | `+0.21810 [+0.18742, +0.24841]` | **`+0.00047 [-0.00031, +0.00129]`** (`< 0.015`) |
| `Hs_DPP4_6site_clamped_cov` *(Gating)* | `0.6284` | `0.7146` | `0.7329` | **`+0.01826 [+0.00647, +0.02852]`** | **`+0.10452 [+0.09114, +0.11814]`** | `+0.00950 [+0.00581, +0.01331]` |
| `Ce_DPF3_3site_clamped_nocov` | `0.4893` | `0.6350` | `0.6702` | `+0.0352 [+0.02255, +0.04590]` | `+0.1809 [+0.15724, +0.20616]` | `+0.00184 [-0.00019, +0.00405]` |
| `Ce_DPF3_6site_clamped_nocov` | `0.4933` | `0.6349` | `0.6937` | `+0.0587 [+0.04336, +0.07403]` | `+0.2004 [+0.16964, +0.23029]` | `-0.00081 [-0.00401, +0.00252]` |
| `Hs_DPP4_3site_clamped_nocov` | `0.6184` | `0.7123` | `0.7213` | `+0.0089 [+0.00406, +0.01403]` | `+0.1029 [+0.08932, +0.11549]` | `+0.00039 [-0.00001, +0.00082]` |
| `Hs_DPP4_3site_clamped_cov` | `0.6255` | `0.7167` | `0.7228` | `+0.0060 [-0.00386, +0.01598]` | `+0.0972 [+0.08377, +0.11061]` | `+0.00641 [+0.00325, +0.01001]` |
| `Hs_DPP4_6site_clamped_nocov` | `0.6210` | `0.7100` | `0.7412` | `+0.0312 [+0.02446, +0.03804]` | `+0.1202 [+0.10535, +0.13636]` | `+0.00220 [+0.00052, +0.00405]` |

- **Ungated `Hs_DPP4` CI Check:** Even the ungated `Hs_DPP4_6site_clamped_cov` interval against `OLS+Pair` strictly clears zero on `VAULT_FINAL` (`+0.01826 [+0.00647, +0.02852]`), while `Ce_DPF3` residual pairwise structure collapses cleanly to `+0.00044` / `+0.00047`.

### B. `H2_Primary` — Differential Pairwise Structure in `Hs_DPP4 vs. Ce_DPF3` Contrast (`>= 10` aa, `8mer_ge10`, `sym_qmap`, `30/20/500`): **`PASS`** (`item1=True`, `item2=True`, `item3=True`)
What `H2_Primary` shows (`T16-S18` #3): after fitting each arm's monotone-SIM additive model and then projecting out a further train-only linear additive block (`Z1_c`, plus optional covariates `Ze`), 2D pairwise features (`Fv` + sparse cells `S`) explain significant remaining out-of-split variance in the contrast. On the `VAULT_FINAL` primary (`>= 10` aa, `var_d_raw = 0.26040`, `var_d_orth = 0.25633`, `l2 = (80, 1e9)`):
- **Leftover Additive Component (`dR2_add_only_vs_null`):** **`+0.01568 [+0.01029, +0.02162]`** (`explained_var_add_only = +0.004084`).
- **Residual Pairwise Component (`dR2_unif_vs_null`, Gated):** **`+0.00614 [+0.00469, +0.00789]` (`p = 0.0020`, `explained_var_unif = +0.001574`)**; incremental `dR2_unif_minus_add_only = +0.00603 [+0.00455, +0.00754]`.
- **Non-Gating Exploratory Checks:** Standalone `VAULT_FINAL` CV `dR2_unif = +0.00531 [+0.00116, +0.00938]` (`exploratory_sig_pair_labels = ["P1:P1'"]`, `p_unif = 0.00399`); non-gating 6-mer sensitivity (all peptide lengths): `dR2_unif = +0.05780 [+0.03989, +0.07487]` (`add_only = +0.02378 [+0.01368, +0.03361]`, `expvar_unif = +0.014467`).
- **All 11 Split-Matched OOS Controls (`0/11` `CI95_low > 0`; `primary_lb (+0.00469) > max_ctrl_ub (+0.00117)`):**

| Control Contrast | `l2=(z1, ext)` | `var_d_raw` | `dR2_add_only_vs_null` | `dR2_unif_vs_null` `[95% CI]` | `expvar_unif` | Notes (`T16-S18` #4) |
|---|---|---|---|---|---|---|
| `DPP4_r1_vs_r2` | `(80, 25000)` | `0.04304` | `+0.00335 [-0.00313, +0.00912]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `0.000000` | Inner-CV null selection + clamp snap |
| `DPP4_r2_vs_r3` | `(80, 25000)` | `0.03882` | `-0.00203 [-0.01500, +0.00696]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `0.000000` | Inner-CV null selection + clamp snap |
| `DPP4_r1_vs_r3` | `(80, 25000)` | `0.04382` | `+0.00479 [-0.00053, +0.01018]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `0.000000` | Inner-CV null selection + clamp snap |
| `DPF3_r1_vs_r2` | `(80, 1e9)` | `0.04467` | `+0.01612 [+0.00938, +0.02224]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `0.000000` | Inner-CV null selection + clamp snap |
| `DPF3_r2_vs_r3` | `(80, 25000)` | `0.03615` | `+0.00535 [+0.00028, +0.01022]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `0.000000` | Inner-CV null selection + clamp snap |
| `DPF3_r1_vs_r3` | `(80, 25000)` | `0.04201` | `+0.04311 [+0.02755, +0.05739]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `0.000000` | Inner-CV null selection + clamp snap |
| `DPP4_r1_vs_T_g15_c010_r2` | `(80, 25000)` | `0.04694` | `+0.01802 [+0.01149, +0.02523]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `0.000000` | Inner-CV null selection + clamp snap |
| `DPF3_r1_vs_T_g15_c010_r2` | `(80, 1e9)` | `0.04420` | `+0.01472 [+0.00283, +0.02685]` | `-0.00014 [-0.00109, +0.00081]` (`p=0.631`) | `-0.000006` | CI spans 0 |
| `DPP4_r1_vs_r2_to_DPF3_marg` | `(80, 1e9)` | `0.04212` | `-0.03499 [-0.04971, -0.02102]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `0.000000` | Inner-CV null selection + clamp snap |
| `DPF3_r1_vs_r2_to_DPP4_marg` | `(80, 1e9)` | `0.07103` | `+0.03599 [+0.02144, +0.04961]` | `+0.00032 [-0.00062, +0.00117]` (`p=0.210`) | `+0.000022` | CI spans 0 (max control UB) |
| `noenz_135_vs_246` | `(80, 1e9)` | `0.01341` | `-0.01781 [-0.02355, -0.01157]` | `+0.00000 [0.0, 0.0]` (`p=1.000`) | `0.000000` | Inner-CV null selection + clamp snap |

### C. `H3` — `pTyr-Var` Monotone-Link 1D Predictive Gain (`DEV + VAL_DEV -> VAULT_FINAL`): **`PASS`** (`item1=True`, `item2=True`)
- **Active-4 (`c-Src`, `Fyn`, `Hck`, `FGFR1`):** **mean = `+0.14599` (`> 0.02`), `4/4` positive (`>= 3/4`), `3/4` with `CI95_low > 0` (`>= 2/4`)**.

| Assay | Kind | `N_tr -> N_te` (`C_te=537`) | `OLS-1D` `$R^2$` | `SIM-1D` `$R^2$` | `SIM-1D - OLS-1D` `[95% CI]` | `0Y` Data-Integrity Check (`N=93` vs `N=2,015`) |
|---|---|---|---|---|---|---|
| **`c-Src`** (Active-4) | `spline` | `5360 -> 2015` | `0.4363` | `0.6067` | **`+0.1704 [+0.11498, +0.22385]`** (`p=0.002`) | `mean_0Y=-1.0844 < -0.5858`, `sd_0Y=0.3687 < 1.0355` |
| **`Fyn`** (Active-4) | `spline` | `5356 -> 2015` | `0.3752` | `0.5268` | **`+0.1515 [+0.09334, +0.21213]`** (`p=0.002`) | `mean_0Y=-1.0450 < -0.6409`, `sd_0Y=0.3875 < 0.9989` |
| **`Hck`** (Active-4) | `spline` | `5356 -> 2015` | `0.4149` | `0.6023` | **`+0.1874 [+0.12363, +0.25208]`** (`p=0.002`) | `mean_0Y=-0.9336 < -0.5744`, `sd_0Y=0.4563 < 0.9842` |
| **`FGFR1`** (Active-4) | `spline` | `5356 -> 2014` | `0.2978` | `0.3725` | **`+0.0746 [-0.00288, +0.15731]`** (`p=0.032`) | `mean_0Y=-0.9748 < -0.7034`, `sd_0Y=0.3959 < 0.8051` |
| `EPHB1` *(Non-gating)* | `spline` | `5355 -> 2015` | `0.3489` | `0.4406` | **`+0.0917 [+0.02005, +0.17471]`** (`p=0.010`) | `mean_0Y=-0.9088 < -0.6334`, `sd_0Y=0.4196 < 0.9105` |
| `c-Abl` *(Non-gating)* | `spline` | `5361 -> 2015` | `0.2469` | `0.2443` | `-0.0026 [-0.09164, +0.08487]` (`p=0.535`) | `mean_0Y=-0.4543 < -0.4145`, `sd_0Y=0.4795 < 0.6859` |
| `AncSZ` *(Non-gating)* | `spline` | `5356 -> 2015` | `0.5135` | `0.5170` | `+0.0035 [-0.00761, +0.01728]` (`p=0.315`) | `mean_0Y=-0.2299 < -0.0870`, `sd_0Y=0.4694 < 0.6111` |
| `SH2 c-Src` *(Non-gating)* | `spline` | `5357 -> 2014` | `0.2665` | `0.3273` | `+0.0608 [-0.03303, +0.15474]` (`p=0.098`) | — |
| `SH2 SHP2-C` *(Non-gating)* | `iso2` | `5357 -> 2014` | `0.1271` | `0.1704` | `+0.0433 [+0.01416, +0.08879]` (`p=0.002`) | — |
| `SH2 Grb2` *(Non-gating)* | `iso2` | `5356 -> 2014` | `0.1742` | `0.2190` | `+0.0448 [+0.01005, +0.08575]` (`p=0.010`) | — |
| `4G10` *(Ab null, non-gating)* | `linear` | `5357 -> 2014` | `0.2386` | `0.2312` | **`-0.0074 [-0.01380, -0.00062]`** (`CI <= 0: True`) | — |

*(The `0Y` Tyr-free comparison is a strictly labelled data-integrity sanity check verifying non-tyrosine peptides deplete relative to `1Y` substrates, not a causal test of the monotone model.)*

---

## 3. Mandatory `T16-S18` Disclosures (`AUDIT_LOG.md`)

1. **Relaxation of `DEV`-Internal Gate Rule (`T16-S18` #1):** In commit `c2b0dfc`, the `DEV` 60/40 internal OOS gate inside `run_v06_oos_dd_gate.py` was changed after inspecting the `v0.6.3` single-replicate result (`+0.00312 [-0.00069, +0.00692]` vs. max null UB `+0.000615`), relaxing `real_r1_lb > max_null_ub` (which failed on that small 1,509-cluster subsplit) to `real_r1_est > max_null_ub` alongside adding `real_common_ci_gt0` (`+0.00169 [+0.00052, +0.00274]`, `p = 0.0060`). No `VAULT_FINAL` criterion or threshold was changed.
2. **Split-to-Split Spread of H2 Effect Size (`T16-S18` #2):** Across splits, `H2_Primary` `dR2_unif` measured `+0.00169 [+0.00052, +0.00274]` on `DEV` 60/40, `+0.02212 [+0.01543, +0.02958]` on `DEV -> VAL_DEV` parity, `+0.00289` to `+0.02309` (median `+0.01113`) across 20 subsampling power draws, and **`+0.00614 [+0.00469, +0.00789]` (`expvar = +0.001574`)** on `VAULT_FINAL`. Because splits partition one experiment with three tubes per enzyme across peptide clusters, generalization is across unseen peptides, not new enzyme preparations.
3. **Both Additive & Pairwise Contrasts Reported (`T16-S18` #3):** On `VAULT_FINAL`, residual leftover additive structure (`+0.01568`) and residual pairwise structure (`+0.00614`) are reported side by side.
4. **Interpretation of `0.0000 [0, 0]` Controls (`T16-S18` #4):** All `9/11` `0.0000 [0, 0]` (`p = 1.000`) control entries on `VAULT_FINAL` are exact zeros because 3-fold inner CV selected the null ridge penalty (`1e9` or near-zero deviation below `1e-5 * sqrt(var_d)`) and the exact-null clamp snapped predictions to `p0_orth`; they represent inner-CV null selections, not zero-variance measurements.
5. **Pre-Unseal Metadata Nits (`T16-S18` #5):** Prereg §4.2 annotates Panel 13 with `<= 0.05` whereas the executable gate check in `run_v06_oos_dd_gate.py` is `rate <= 0.10` with Wilson LB `<= 0.05`; `v06_dev_to_valdev_parity.json` preserves `c2b0dfc`'s earlier prereg digest (`949b88aa…`) because it was generated before §1.3/§4 wording updates; pre-unseal refusal exit-2 guards were verified by inspection in `AUDIT 3` pre-unseal (`c01b588`) and executed earlier under `c2b0dfc` (`missing_token` and `force_forbidden` exited `2`).

---

## 4. Operational Note & Copy-Paste Prompt for Claude Fable (`AUDIT 3` Confirmation)

*(Note for O.J.R.: Root `AUDIT_STATE.md` still has no Track 16 row and was left untouched per concurrent-chat `AGENTS.md` §1 rules.)*

```text
Perform final `AUDIT 3` confirmation review of Track 16 (`WEFT-PepBind` v0.6.3 `VAULT_FINAL`) in read-only mode.
Read `docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3.md`, verify `T16-S10` raw commit `3254cf6` preceded scoring, verify `v06_vault_final_confirmatory.json`, `v06_vault_final_confirmatory_stdout.log`, and `v06_audit3_scorecard.json` hashes/outputs match the locked `c01b588` code/prereg digests (`score_v06_audit3_vault_final.py` -> `OVERALL_AUDIT3_PASS=True`), verify `T16-S18` (#1-#5) compliance, and confirm scoped Mode C / promotion clearance.
```

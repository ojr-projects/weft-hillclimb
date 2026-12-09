# Track `16_weft_pepbind` (`WEFT-PepBind`) — Live Status

- **Mode:** **`CONFIRMATORY — AWAITING AUDIT 3 PRE-UNSEAL GO`** (Path 2 `v0.6.2`: `fit_monotone_sim` tail-Jacobian fix + Neyman-residualized pooled OOS `DEV + VAL_DEV -> VAULT_FINAL`, submitted via [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3_PREUNSEAL.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_3_PREUNSEAL.md))
- **Locked Scripts Commit:** `bb03991c348253994d85c622d3e164c654eb0757` (`pepbind_core.py` frozen at `2536e793ac10d1f1c75ee7baf752746e52bebcd876ea1eb84785f5a99de5f866`; `run_v06_vault_final.py` at `3d1bf5b49ccbc888cd68fc907f851fe3ade51ea0ce381e60f1e52bfa13f8b526`).
- **Pre-Registration & Deterministic Lock:** [`splits/VAULT_FINAL_PREREGISTRATION.md`](splits/VAULT_FINAL_PREREGISTRATION.md) (`949b88aa1e6f0c4f1808e2e3c3842c11823560c96bafdc2ef6a97b4ea430d734`) & [`scripts/score_v06_audit3_vault_final.py`](scripts/score_v06_audit3_vault_final.py) (`--check-lock-only` exit `0`, `DISK_LOCK_OK`).
- **Vault Seal (`VAULT_FINAL`):** **SHA256-LOCKED & 100% UNOPENED.** All 3 CLI refusal guards on `--mode unseal_vault_final` exited `2`.
- **Pre-Unseal Verification Artifacts (`scripts_dirty: False` across all 5):**
  - [`results/v01_pepbind_gate.json`](results/v01_pepbind_gate.json): Full 12-panel synthetic gate (`14/14` `PASS`; `Invariance` `2.22e-16` / `2.13e-05`; `P3=0.010`, `P5=0.060`, `P8=0.010`, `P9=0.040`, `P10=0.010`, `P11=0.010`, `P12=1.00`).
  - [`results/v06_dev_pre_noise_nulls.json`](results/v06_dev_pre_noise_nulls.json): 8 `DEV` standalone pre-noise nulls (`max UB = +0.00175` vs single-rep `DPP4_r1_vs_DPF3_r1 = +0.02107 [+0.01440, +0.02903]`).
  - [`results/v06_oos_dd_gate.json`](results/v06_oos_dd_gate.json): `ALL_OOS_DD_GATES_PASSED=True` (`Panel 8 OOS = 0.020`, `Panels 9–11 OOS = 0.000`, `Panel 12 OOS = 1.000 [0.8843, 1.0]`, and `0/8` `DEV` 60/40 OOS pre-noise false hits vs single-rep `+0.00537 [+0.00090, +0.00938]`).
  - [`results/v06_dev_to_valdev_parity.json`](results/v06_dev_to_valdev_parity.json):
    - **H1 (`DEV -> VAL_DEV`):** `Ce_DPF3_3site_cov +0.0580 [+0.0395, +0.0736]`, `Ce_DPF3_6site_cov +0.1194 [+0.1025, +0.1389]`, `Hs_DPP4_6site_cov +0.0306 [+0.0217, +0.0410]` (`vs_ols1d +0.0975 [+0.0847, +0.1112]`); `Ce_DPF3` standalone residual `<= +0.00350 < 0.015`.
    - **H2-Primary (OOS `DEV -> VAL_DEV`):** **`+0.03112 [+0.01926, +0.04469]` (`p=0.0020`)** vs `max_ctrl_ub = +0.01397` (`2/11` `CI95_low > 0`, `max_ctrl_est = +0.00731 < 0.25 * 0.03112`, `primary_lb > max_ctrl_ub`).
    - **H3 (`DEV -> VAL_DEV`):** All `7/7` kinases `CI95_low > 0` (`c-Src +0.1210`, `Fyn +0.0960`, `Hck +0.1502`, `c-Abl +0.0566`, `AncSZ +0.0163`, `FGFR1 +0.1245`, `EPHB1 +0.0838`); `4G10 -0.0204 [-0.0610, +0.0109]`; all Tyr-free `0Y` data-integrity checks pass.
  - [`results/v06_vault_power.json`](results/v06_vault_power.json): Conservative 20-draw power at exact `VAULT_FINAL` eval sizes (`C_q=1,564`, `C_k=537`, `C_tf=72`): `H1 = 0.80` (`Item1=0.95, Item2=0.80`), `H2_Primary = 0.95` (`primary_lb > max_3ctrl_ub = 0.90`), `H3 = 0.95` (`TyrFree=1.00`), **joint all 3 = `0.80`**.

- **Fast-Killed Tracks (Unchanged):** Arm A-1 (`Sarkizova 2020`, 0/6 alleles) & Arm A-2 (`PXD046825 B44`, 0 hits) remain `FAST-KILLED`.

- **Next Action:** Awaiting **Claude Fable `AUDIT 3` Pre-Unseal `GO`** before single-shot execution of `--mode unseal_vault_final --confirm-audit3-preunseal-go`. *(Note: O.J.R. to update root `AUDIT_STATE.md` per concurrent-chat `AGENTS.md` §1.)*

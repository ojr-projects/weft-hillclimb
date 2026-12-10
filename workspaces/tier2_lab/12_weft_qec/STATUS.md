# Track Status — `12_weft_qec` (`WEFT-QEC`)

- **Track:** `12_weft_qec` (`WEFT-QEC`: Exact Pure Order-3 & Order-4 Möbius Log-Linear Profile LRT & Distant-Witness Burst Stratification in QEC Syndromes)
- **Mode:** **`CONFIRMATORY — AWAITING `VAULT_FINAL` PRE-UNSEAL CHECK (ROUTE 1)`**
- **Current Version:** `v0.5` *(Route 1 frozen pre-unseal commit **`ffa32b6c6618234929b6cedad4eb93928728c90c`**; raw `VAL_DEV` commit `55fd2ac0ee387b09a1eae7dc2685dc6c4dd2400e`; pre-unseal handoff [`docs/audit/HANDOFF_12_WEFT_QEC_VAULT_PREUNSEAL.md`](../../../docs/audit/HANDOFF_12_WEFT_QEC_VAULT_PREUNSEAL.md))*
- **Held-Out Vaults (`VAL_DEV` / `VAULT_FINAL`):**
  - **`VAL_DEV` (`r90..r150`):** **UNSEALED ONCE** (`55fd2ac`, partial replication: `H1,H3,H4` passed pre-registered bounds, **`H2` not confirmed & retired** per `AUDIT 2` `bad2f9f`).
  - **`VAULT_FINAL` (`r170..r250`), `72Q`, `6804040`, `repetition`, `obs_flips_{predicted,actual}.b8`:** **100% SEALED** ([VAULT_FINAL_PREREG.md](splits/VAULT_FINAL_PREREG.md) `20a2b21d...`, [LOCK_VAULT_FINAL_SHA256.txt](splits/LOCK_VAULT_FINAL_SHA256.txt) `2c022d56...` `11/11 OK`; `DEV` dry-run & E2E `PASSED` `0.0` parity).
- **Last Internal Review:** `161cb020` (`qec_audit3_preunseal_verifier`, Pre-Unseal CLEAN: verified `11/11` lock, `0` diffs on the 7 frozen `f03307e` files, all fail-closed guards, `DEV` dry-run/E2E results, `T12-S15` threshold parity, and `T12-S16` wording).
- **`AUDIT 2` Remediation & Route 1 Package (`T12-S15`, `T12-S16`):**
  - Applied all `T12-S16(a)`–`(f)` wording fixes cleanly to [HANDOFF_12_WEFT_QEC_AUDIT_2.md](../../../docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_2.md), [AUDIT_STATE.md](../../../AUDIT_STATE.md#L22), and this file.
  - Built Route 1 pre-unseal package (`ffa32b6`): `H2` retired from confirmatory family (`WITHDRAWN_POST_VAL_DEV_DESCRIPTIVE_ONLY`), `{H1, H3(r170), H4}` confirmatory with tightened `H1` O4 bound (`avg_mean_g2 <= 1.60 ∧ excess/W <= 0.040 ∧ |w4_hat| <= 1.5e-5`), `11/11` lock startup verification, atomic main+sidecar writes, and permanent external vault blocks.
- **Next Concrete Action:** Await Claude Fable `AUDIT 3` Pre-Unseal Check ([HANDOFF_12_WEFT_QEC_VAULT_PREUNSEAL.md](../../../docs/audit/HANDOFF_12_WEFT_QEC_VAULT_PREUNSEAL.md)) and O.J.R.'s launch signal before executing one-shot `run_vault_final_audit3.py --split vault_final --confirm-audit3-preunseal-go`.

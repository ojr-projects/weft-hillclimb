# Track Status — `12_weft_qec` (`WEFT-QEC`)

- **Track:** `12_weft_qec` (`WEFT-QEC`: Exact Pure Order-3 & Order-4 Möbius Log-Linear Profile LRT & Distant-Witness Burst Stratification in QEC Syndromes)
- **Mode:** **`CONFIRMATORY — AWAITING `AUDIT 2` (`VAL_DEV` UNSEALED: `H1,H3,H4 PASS`, `H2 FAIL`)`**
- **Current Version:** `v0.5` *(Locked runner/prereg `a768785` / `f03307e`; raw `VAL_DEV` commit **`55fd2ac0ee387b09a1eae7dc2685dc6c4dd2400e`**; handoff [`docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_2.md`](../../../docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_2.md))*
- **Held-Out Vaults (`VAL_DEV` / `VAULT_FINAL`):**
  - **`VAL_DEV` (`r90, r110, r130, r150`):** **UNSEALED ONCE** (`1046.3s`, zero crashes, `git_track12_dirty = False`, `LOCK_SHA256.txt` `6852431ff...` `11/11 OK`, `80/80` `_cd_index.json` sizes verified).
  - **`VAULT_FINAL` (`r170..r250`), `72Q`, Sycamore `6804040`, `obs_flips_{predicted,actual}.b8`:** **100% SEALED**.
- **`VAL_DEV` Pre-Registered Verdict (`overall_go = False`):**
  - **`H1` (`PASS`):** `8/8` `d7` (`avg=1.0067, 1` Bonf) & `8/8` `d5` (`avg=0.9621, 1` Bonf) clean (`>2x_med=0.0`); `d7` O4 inflation bound `avg=1.1842, excess/W=0.006461 <= 0.040, max |w4_hat|=2.39e-6 <= 1.5e-5, 1` Bonf (`G2=19.296 < 20`).
  - **`H2` (`FAIL` — NOT CONFIRMED):** `d5` `16/16` and `d7 Class II` `8/8` passed; `d7 Class I` missed Pearson `0.90` in `r90` (`B1: 0.701/0.665, B2: 0.806/0.792`), `r130` (`B1: 0.690/0.672`), and `r150` (`B1: 0.472/0.416`), while Spearman `rho` stayed `0.839–0.959`.
  - **`H3` (`PASS`):** `R_{4/3}` on `r90` (`B=200` bootstrap): `X/r90` `0.7645` (`boot_mean 0.7608`) vs `0.2504` (`0.2480`), `diff CI [0.4825, 0.5406]`; `Z/r90` `0.7695` (`0.7678`) vs `0.2484` (`0.2487`), `diff CI [0.4856, 0.5517]`.
  - **`H4` (`PASS`):** Top-10 `Class II` `10/10` same-sign & `10/10` Bonf sig on **all `8/8` runs**; hotspot `0` `8/8` (`1.00`), hotspot `26` `6/8` (`0.75`).
- **Next Concrete Action:** Await Claude Fable `AUDIT 2` review & ruling on downstream `VAULT_FINAL` scope/amendment given `overall_go = False` (`H1,H3,H4 PASS`, `H2 FAIL`).

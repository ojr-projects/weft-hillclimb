# Track Status — `12_weft_qec` (`WEFT-QEC`)

- **Track:** `12_weft_qec` (`WEFT-QEC`: Exact Pure Order-3 & Order-4 Möbius Log-Linear Profile LRT & Distant-Witness Burst Stratification in QEC Syndromes)
- **Mode:** **`CONFIRMATORY — AUDIT 1 GO (AWAITING O.J.R. LAUNCH FOR `VAL_DEV`)`**
- **Current Version:** `v0.5` *(Frozen candidate commit `f03307e383107395fff1a5195a1f294a68fdfe20`; `AUDIT 1 GO` logged by Claude Fable in `45b1ba3`, [`docs/audit/AUDIT_LOG.md`](../../../docs/audit/AUDIT_LOG.md#L4631-L4694))*
- **Held-Out Vaults (`VAL_DEV` / `VAULT_FINAL`):** `100% SEALED (SHA256-locked)` in [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md) + [`splits/VAL_DEV_PREREG.md`](splits/VAL_DEV_PREREG.md) (`e0f7d2dd...`) + [`splits/LOCK_SHA256.txt`](splits/LOCK_SHA256.txt) (`6852431ff47ccba431c3500e94e1d8f250dd4345d9b31d802201a746de67ebba`, `11/11 OK`) + [`scripts/vault_guard.py`](scripts/vault_guard.py) (`DEV = {r01..r70}`, `VAL_DEV = {r90..r150}`, `VAULT_FINAL = {r170..r250}`; `72Q`, `6804040`, `obs_flips_*` permanently sealed; `VAL_DEV` unseal deferred per O.J.R.).
- **Pre-Exec Evaluation:** [`PRE_EXEC_EVAL.md`](PRE_EXEC_EVAL.md) (`GO TO v0.1`, Primal–Dual Möbius Duality verified)
- **Last Internal Review:** `a22572f0` (`qec_integrity_reviewer`, Pass 3 CLEAN)
- **`AUDIT 1` Verdict (`45b1ba3`):** **`AUDIT 1 GO`** (`T12-S11`–`T12-S13` **CLOSED**; runner `780c6a62...`, lock `6852431f...`, `E19`–`E25` verified; **nothing in the 11-file lock may change**).
- **Binding Steers for `AUDIT 2` (`T12-S14` `[WORDING]`, No Locked-File Edits):**
  1. Launch `val_dev` from a clean Track 12 tree (`git_track12_dirty = false`) matching `f03307e` and quote commit + dirty flag in the `AUDIT 2` handoff.
  2. Any `ValueError` from `allow_nan=False` aborts intentionally without patching — report the owning hypothesis as not confirmed.
  3. Frame any `BURST_ACTIVE` `H1` pass strictly as tail control (`<= 1` Bonferroni hit, bounded mean `<= 2.00`), never calibration, and explicitly note if `< 5` burst runs skip the pooled `q999` check.
  4. Report `controls_100` `mean G2` and `mean_w4_hat` per run beside every Order-4 hit count, and keep `G2 < 20` hits out of headlines.
  5. Disclose that `test_val_dev_branch_e2e.py` tested `DEV` stand-ins + a 4-shot synthetic loader dir (real fetch/full-size loader run first on `VAL_DEV` unseal), and log any crash-policy re-run with checkpoints.
  6. Carry forward `naive_k3_pearson_r` beside WEFT (`T12-S9`) and keep the unverified Wagner et al. prior-art caveat.
- **Next Concrete Action:** Paused at O.J.R.'s request (`VAL_DEV` stays 100% sealed); on O.J.R.'s launch signal, execute one-shot `OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 PYTHONDONTWRITEBYTECODE=1 /opt/anaconda3/bin/python workspaces/tier2_lab/12_weft_qec/scripts/run_val_dev_audit2.py --split val_dev --confirm-audit1-go`.

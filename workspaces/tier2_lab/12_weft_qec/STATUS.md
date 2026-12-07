# Track Status — `12_weft_qec` (`WEFT-QEC`)

- **Track:** `12_weft_qec` (`WEFT-QEC`: Exact Pure Order-3 Hardware Crosstalk & Multi-Round Leakage Cascades in QEC Syndromes)
- **Mode:** `SANDBOX — ACTIVE (v0.1 PASSED -> READY FOR v0.2)`
- **Current Version:** `v0.1` *(all 6 synthetic oracle gates PASSED after internal review)*
- **Held-Out Vaults (`VAL_DEV` / `VAULT_FINAL`):** `N/A (v0.1 Synthetic Only)` *(must lock `splits/SPLIT_PROTOCOL.md` before `v0.2` real Zenodo data)*
- **Pre-Exec Evaluation:** [`PRE_EXEC_EVAL.md`](PRE_EXEC_EVAL.md) (`GO TO v0.1`, Primal–Dual Möbius Duality verified)
- **Last Internal Review:** `69619c71` (`qec_integrity_reviewer`, 4 edge-case/UB fixes applied & verified via full post-edit re-run `task-341`)
- **Next Concrete Action:** Define & SHA256-lock `DEV` / `VAL_DEV` / `VAULT_FINAL` in `splits/SPLIT_PROTOCOL.md` for Google Willow (`zenodo.13273331`) / Sycamore (`zenodo.6804040`) and run `v0.2` real-hardware `dd-XOR2` + `M_mix2_dd` + leakage smoke test.

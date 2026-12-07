# Track `16_weft_pepbind` (`WEFT-PepBind`) — Live Status

- **Mode:** `SANDBOX — ACTIVE`
- **Version:** `v0.1` **PASS** (Post-Review 25-Rep 7-Panel Adversarial Synthetic Oracle Gate Cleared)
- **Vaults (`VAL_DEV` / `VAULT_FINAL`):** `N/A (Toy First)` — real-data splits (`<= 70%` sequence identity + orthogroup-disjoint) will be SHA256-locked in `splits/SPLIT_PROTOCOL.md` before touching any real dataset in `v0.2`.
- **Last Internal Review:** Subagent `18b291cd` (2026-12-07) — Verified finite-difference gradients (`<= 1.0e-8`), fixed CR1 `C/(C-1)` bootstrap mismatch and `uint8`/`int32` flattening overflow in `scripts/pepbind_core.py`; full 25-rep `scripts/pepbind_v01_gate.py` re-run post-fix (`results/v01_pepbind_gate.json`).
- **Pre-Exec Verdict:** `CONDITIONAL GO (v0.1)` / `SHARPENED (v0.2)` — see [`PRE_EXEC_EVAL.md`](PRE_EXEC_EVAL.md).
  - **Arm A-Primary:** Matched-MS causal pMHC-I `dd` (`HLA-B*44:02 vs B*44:05` + `WT vs ERAP1-KO / Tapasin-KO`) + within-allele beyond-`M_mixK` ($K=1,2,3$) epistasis.
  - **Arm A-Secondary (Stress-Test Only):** `EL vs BA` `dd` (demoted due to `BA` Berkson pre-selection collider + MS Cys/charge flyability confounding).
  - **Arm B-Primary (Co-Equal Pivot):** Uniform-library single-enzyme (`Shah X5-Y-X5` Tyr-kinase display + `qPISA 2024` DPP4). Low-$N$ cellular kinase MS cohorts excluded.
- **Next Action:** Verify live programmatic availability and sample sizes (`N`, `N_eff` post `<= 70%` identity + orthogroup clustering) of Sarkizova 2020 (`B*44:02 vs B*44:05`), `WT vs ERAP1-KO / Tapasin-KO`, and `Shah X5-Y-X5` / `qPISA` datasets; lock `splits/SPLIT_PROTOCOL.md` before `v0.2` `DEV` smoke.

# Track `16_weft_pepbind` (`WEFT-PepBind`) — Live Status

- **Mode:** **`CONFIRMATORY — AWAITING AUDIT 1 PASS 2`** (Path A Remediation Submitted to Claude Fable via [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1_PASS2.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1_PASS2.md); Clean Script Commits `3120854` & `1b04b27`)
- **Version:** `v0.5` (`DEV` Freeze Candidate) — [`v01_pepbind_gate.json`](results/v01_pepbind_gate.json), [`v05_confirmatory_DEV.json`](results/v05_confirmatory_DEV.json), [`v05_s1_null_family_dev.json`](results/v05_s1_null_family_dev.json).
- **Vaults (`VAL_DEV` / `VAULT_FINAL`):** **SHA256-LOCKED & SEALED** in [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md), [`splits/split_hashes.json`](splits/split_hashes.json), and [`splits/VAL_DEV_PREREGISTRATION.md`](splits/VAL_DEV_PREREGISTRATION.md) (logical row-filter guard + fail-closed CLI `--unseal-val-dev` refusal + runtime SHA256 verification). Neither `VAL_DEV` nor `VAULT_FINAL` has been unsealed.
- **Last Internal Review:** Subagent `f5be2a45-8b4f-44a6-9c42-953a693c1687` (`"v0.5 Pre-Run Code & Math Reviewer"`, 2026-12-08) — Audited all 5 `v0.5` scripts + `SPLIT_PROTOCOL.md`, ran `VAL_DEV` CLI refusal tests and synthetic `sym_qmap` invariance checks. **0 bugs found.**

---

### `v0.5` Path A Remediation Summary (`AUDIT 1` Pass 1 Steers `T16-S1`..`T16-S9` Resolved, `DEV` Only)

1. **`T16-S1` / `T16-S2` Mathematical Fix (`pepbind_core.py`):**
   - Implemented fold-isolated **symmetric quantile mapping (`_fit_apply_sym_qmap`)**, **shared-hyperparameter pair SIM (`_fit_shared_pair_sim`)**, wired `ridge_init` and `(0.0, 0.0)` unpenalized knot candidate in `fit_monotone_sim`, added linear `Zc` into orthogonalization matrix `U`, and extended `l2_grid` up to `1e9`.
   - **Exhaustive `DEV` Link-Matched Null Family (`run_v05_s1_null_family_dev.py`):** Across `24` real nulls (`6` direct replicates, `12` ordered link-matched marginal maps, `6` parametric transforms including `min_med`) on **`8mer_ge10`**, only **`1/24` unified FWER hit** and **`1/24` `dR2_unif CI > 0`** (`dR2=[-0.02647, +0.00312]`; `0/6` parametric/hard-ceiling hits; `0/2` no-enzyme hits), while **`9/9` single-replicate orthologue pairs (`DPP4_r{1..3} vs DPF3_r{1..3}`)** clear `CI95[0] > 0` (`8/9` FWER hits, `dR2=[+0.01584, +0.03875]`, zero overlap, Mann–Whitney `p = 6.33e-06`). Replicated cleanly on `6mer` (`NULL24` `1/24` vs `REAL9` `9/9`, `p = 6.70e-06`).

2. **`T16-S3` Adversarial Oracle Gate (`pepbind_v01_gate.py` — `14/14 PASS`, `exit 0`, `2588.3s`):**
   - Fixed Panel 3 (`100` reps: `0.36 -> 0.010 [0.0003, 0.0545]`), kept Panel 5 (`100` reps: `0.060`), and added deterministic `sym_qmap` invariance checks (`2.22e-16` gain, `2.13e-05` `T(1.5, 0.10)`) + continuous paired-`dd` Panels 8–12 (`100` reps on P8–P11 `unif=0.010, 0.040, 0.010, 0.010`, `dR2_CI>0 <= 0.020` vs `Oracle=1.000`; Panel 12 planted power `sm=1.00, lk=1.00, off=0.00, dR2_CI>0=1.00`).

3. **`T16-S4`..`T16-S9` Locked `DEV` Confirmatory & `VAL_DEV` Pre-Registration (`run_v05_confirmatory.py`):**
   - **H1 (`qPISA` Monotone-Floor):** All 8 held-out `SIM_1D - OLS+Pair` comparisons strictly positive on `DEV` (`+0.0129` to `+0.1277`; `Ce_DPF3 6site_cov` `+0.1277 [+0.1108, +0.1454]`).
   - **H2 (`qPISA 8mer_ge10` `common` `sym_qmap`):** `P1:P1'` (`p_unif=0.00399`, `SKAT`) and `P1:P2'` (`p_unif=0.02794`, `VHSE`), `dR2_unif = +0.02504 [+0.01235, +0.04277]` vs `max(11 split-matched DEV controls) = +0.00161`; `12` candidate driver cells locked.
   - **H3 (`pTyr-Var` Monotone-Link 1D Gain):** `4/7` kinases (`c-Src +0.0827`, `Fyn +0.0761`, `Hck +0.1407`, `FGFR1 +0.0865`) clear `CI95[0] > 0`; `4G10` null (`-0.0273`); all `7/7` Tyr-free `0Y` controls attenuated; `VAL_DEV` pre-registration calibrated via 20-draw cluster subsampling (`H1=1.00`, `H2_dR2=0.70`, `H2_scan=0.75`, `H3` 4-kinase active bar).

4. **Fast-Killed Tracks (Unchanged):** Arm A-1 (`Sarkizova 2020`, 0/6 alleles) & Arm A-2 (`PXD046825 B44`, 0 hits) remain `FAST-KILLED`.

- **Next Action:** Awaiting **Claude Fable `AUDIT 1` Pass 2 (`DEV` Freeze & Pre-Unseal Clearance)** via [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1_PASS2.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1_PASS2.md). *(Note: O.J.R. to add Track 16 row to root `AUDIT_STATE.md` per concurrent-chat `AGENTS.md` §1.)*

# Track `16_weft_pepbind` (`WEFT-PepBind`) — Live Status

- **Mode:** **`CONFIRMATORY — AWAITING AUDIT 2`** (One-Shot `VAL_DEV` Replication Submitted to Claude Fable via [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_2.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_2.md); Raw Output Committed at `30389da` Pre-Analysis)
- **Version:** `v0.5` (`VAL_DEV` Verified) — [`v01_pepbind_gate.json`](results/v01_pepbind_gate.json), [`v05_confirmatory_DEV.json`](results/v05_confirmatory_DEV.json), [`v05_s1_null_family_dev.json`](results/v05_s1_null_family_dev.json), [`v05_confirmatory_VAL_DEV.json`](results/v05_confirmatory_VAL_DEV.json), [`v05_audit2_valdev_scorecard.json`](results/v05_audit2_valdev_scorecard.json).
- **Vault Seal (`VAULT_FINAL`):** **SHA256-LOCKED & STRICTLY SEALED** in [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md) and [`splits/split_hashes.json`](splits/split_hashes.json). `VAL_DEV` was unsealed cleanly once under `AUDIT 1` Pass 2 `GO` (`2dcdb92`); `VAULT_FINAL` remains completely unopened.
- **Deterministic Scorer (`T16-S10`):** [`score_v05_audit2_valdev.py`](scripts/score_v05_audit2_valdev.py) (`OVERALL_GATING_PASS = True`):
  - **Provenance:** `PASS` (`git_sha=2dcdb92`, `scripts_dirty=False`, all code & input SHA256s match pre-unseal lock verbatim).
  - **H1 (`qPISA` Monotone-Floor):** **`PASS`** (`Ce_DPF3_3site_cov` `+0.0717 [+0.0519, +0.0876]`, `Ce_DPF3_6site_cov` `+0.1269 [+0.1025, +0.1523]`, `Hs_DPP4_6site_cov` `+0.0424 [+0.0325, +0.0532]`; all 4 `Ce_DPF3` residual `dR2_unif <= +0.00102 < 0.015`).
  - **H2-Primary (Differential Pairwise Structure in Paired Contrast, `8mer_ge10` `sym_qmap`):** **`PASS`** (`dR2_unif = +0.01678 [+0.00930, +0.02558]` vs max of all 11 split-matched controls `+0.00014`, `120x` margin; `0/11` controls `dR2_unif CI>0`; `0/11` control scan hits).
  - **H2-Secondary (Pre-Registered Pairs & Driver Signs — Non-Gating):** **`FAIL`** (`loc=FAIL` because `VAL_DEV` hit `P2:P1` `p_u=0.01198` rather than pre-registered `P1:P1'`/`P1:P2'`; plain binomial driver sign test `8/12`, `p=0.1938`). Pair-level & cell-level localization claims are retired (`T16-S11`, `T16-S12`).
  - **H3 (`pTyr-Var` Monotone-Link 1D Gain):** **`PASS`** (4 DEV-active kinases mean `+0.0445 > +0.03`, `3/4` positive, `2/4` `CI>0`: `c-Src +0.0579 [+0.0170, +0.1000]`, `FGFR1 +0.0856 [+0.0162, +0.1444]`; `4/4` active and `7/7` total kinases attenuated on `0Y` vs `1Y`; non-gating `4G10 -0.0028 [-0.0258, +0.0187]`).

- **Fast-Killed Tracks (Unchanged):** Arm A-1 (`Sarkizova 2020`, 0/6 alleles) & Arm A-2 (`PXD046825 B44`, 0 hits) remain `FAST-KILLED`.

- **Next Action:** Awaiting **Claude Fable `AUDIT 2` (`VAL_DEV` Verification & `VAULT_FINAL` Pre-Unseal Guidance)** via [`docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_2.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_2.md). *(Note: O.J.R. to add Track 16 row to root `AUDIT_STATE.md` per concurrent-chat `AGENTS.md` §1.)*

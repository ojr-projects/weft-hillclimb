# Confirmatory Audit Handoff — Track `03_weft_repair` (`WEFT-Repair`), `AUDIT 1`, Pass 3

- **Track:** `03_weft_repair` (`WEFT-Repair`) — *Low-df Biophysical / Strand-Polarity Epistasis & Repair-Pathway Causal Dissection*
- **Candidate Version:** `v0.2b-pass3` (Narrow Protocol & Wording Closure following Pass 2 `f6c4952`)
- **Vault Seal Status:** **`VAL_DEV` (`PCAWG validation`, `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG`, `1000G chr20`) remain 100% PHYSICALLY SEALED & UNTOUCHED.**
- **Scope of Pass 3:** Resolves the **only 2 `[BLOCKING]` protocol steers (`T03-S20`, `T03-S21`)** plus all `[WORDING]` residues (`T03-S22`–`S24`, `S3`, `S7`, `S8`, `S10`, `S11`, `S12`, `S14`, `S16`).

---

## 1. Resolution of the 2 `[BLOCKING]` Gating Steers (`T03-S20`, `T03-S21`)

1. **`T03-S20` [BLOCKING] — Operational Pre-Registration & Frozen `VAL_DEV` Script:**
   - Replaced `splits/SPLIT_PROTOCOL.md` §5 with an operational, test-by-test pre-registration across **2 families (9 primary tests)**:
     - **Family 1 — PCAWG `validation` (5 tests, Holm-Bonferroni at $\alpha = 0.05$):** **H1a** (`SBS13 C>G vs SBS13 C>A` `(+2,+3)`, 1-sided $\gamma > 0$), **H1b** (`SBS13 C>A vs SBS2 C>T` `(+2,+3)`, 1-sided upper bound $\gamma < +0.25$), **H2a** (`T_cond(RC_odd_3df | RC_even_6df)`), **H2b** (`T_cond(off_6df | diag_3df)`), and **H3** (OK-Seq HeLa `|RFD| >= 0.25` with **a-priori fixed `lag_sign = +1`**, TOST equivalence $|\Delta\gamma| < 0.30$).
     - **Family 2 — 1000G 30x `chr18` (4 tests, Holm-Bonferroni at $\alpha = 0.05$; same-individuals, independent-chromosome replication):** **H4a** (`(-5,-4)` 50-kb sandwich `T_sand(dG+Roll+Twist, 3 df)` & `RC-even > RC-odd`), **H4b** (`(-5,-3)` 50-kb sandwich `T9_sand` & `RC-even > RC-odd`), **H5a** (`VCN C>G vs C>T` `(+2,+3)` 50-kb sandwich `Z_odd | RC_even6`, 2-sided with $Z > 0$), and **H5b** (`VCN C>A vs C>T` `(+2,+3)` 50-kb sandwich `Z_odd | RC_even6`, 2-sided with $Z > 0$).
     - Dropped `SBS5` 6-class heterogeneity (old H4) and somatic `v02b` from confirmatory scoring.
   - Committed and SHA256-locked both `results/v01_frozen_dev_sbs2_sbs13_template.json` (`9e0430e2...`) and `scripts/v03_val_dev_confirmatory.py` (`a994217b...`) in `splits/SPLIT_PROTOCOL.md` §3C.
   - Dry-ran `v03_val_dev_confirmatory.py --split dev` -> `results/v03_dev_dryrun_confirmatory.json`: **9/9 tests PASS** (`H1a` $\hat\gamma = +0.9259 \pm 0.0729$, `p_holm = 1.592e-8`; `H1b` $\hat\gamma = -0.1027 \pm 0.0736$, `p_holm = 3.508e-4`; `H2a` `T = 253.94`, `p_holm = 3.672e-54`; `H2b` `T = 414.44`, `p_holm = 1.097e-85`; `H3` $\Delta\gamma = +0.1006 \pm 0.0705$, `p_holm = 2.346e-3`; `H4a` `T_3_sand = 18.49`, `p_holm = 3.48e-4`; `H4b` `T9_sand = 55.28`, `p_holm = 3.237e-8`; `H5a` `Z_sand = +6.20`, `p_holm = 2.304e-9`; `H5b` `Z_sand = +4.87`, `p_holm = 2.278e-6`).
2. **`T03-S21` [BLOCKING] — Few-Cluster-Valid Inference for H1:**
   - Implemented `few_cluster_donor_inference()` in `v03_val_dev_confirmatory.py`: counts `K_inf` strictly as donors contributing $\ge 1$ SNV to *both* arms within a shared trinucleotide stratum (`K_inf = 14` on `DEV`; pre-registered minimum `K_inf >= 10` on `VAL_DEV`), uses conservative `SE = max(se_model, se_wild_cr1)` with small-$K$ $\sqrt{K/(K-1)}$ correction and $t_{K_{\text{inf}}-1}$ reference (`df = 13` on `DEV`), and co-reports `B = 2,000` donor Rademacher sign-flip permutation `p_signflip_1s_pos = 0.001499`.

---

## 2. Resolution of `[WORDING]` Cleanup (`T03-S22`–`S24` & Pass-2 Residues)

- **`T03-S22`:** Added `K_inf >= 10` informative-donor guard to `v02b_dev_cg_generalization.py` (excluding degenerate `SBS3_VCN` from donor-cluster bootstraps and Holm/BH multiplicity) and re-ran `v02b`.
- **`T03-S23`:** Replaced `SPLIT_PROTOCOL.md` header with dated amendments (`08:40`, `13:35`, `15:45 UTC`), added direct Zou/OK-Seq URLs, corrected germline `chr18`/`chr22` provenance (same-individuals, independent-chromosome), and disclosed `nonpcawg/cohorts/manifest.json` 13:36:11 `atime` (never opened by Track 03 scripts or Chat 3).
- **`T03-S24` & `S3`/`S7`/`S8`/`S10`/`S11`/`S12`/`S14`/`S16` residues:**
  - Added explicit `[HISTORICAL LOG — SUPERSEDED BY ENTRY 004]` callouts to `LAB_NOTEBOOK.md` Entries 001–003.
  - Fixed `lag_sign = +1` a priori and removed dead Xena code (`urllib.request`, `fetch_pcawg_dev_expression`) in `v02_pcawg_dev_rfd_and_expr.py`.
  - Updated `STATUS.md` with every Pass-2 wording disclosure (`T>A vs T>C` chr22 `+1.29`/somatic `-3.42`, unclustered `T9` qualifiers, `SBS5` 51-bp & `v02b` GC-quintile overlap, OK-Seq tissue mismatch, Zou weak LOSO & `N >= 300` flagged-not-enforced, `Petljak` `WT C>A vs C>T` `+2.151`, `WT` repeat-masked `23.72 -> 3.60`, and isogenic `WT` `21.70`).
  - Updated `verify_audit1_pass2_parity.py` docstring, tightened Zou `n_arm_null >= 300` `max_T9 < 50`, added `v03_dev_dryrun_confirmatory.json` & `v02b` `K_inf` checks, and added direct token verification against `STATUS.md` and this handoff.
  - **Headline JSON-verified values:** `T9 = 385.42`, `241.10`, `γ = 0.9259 ± 0.0729`, Petljak `T9 = 262.36` / `Z_clone = +14.12`, Zou `20,980` / `13,318`, `chr22` `VCN C>G vs C>T` `Z_sand = +5.55` & `C>A vs C>T` `+4.99`.

---

## 3. Copy-Paste Prompt for Claude Fable (`AUDIT 1`, Pass 3)

```text
Please perform AUDIT 1, Pass 3 (read-only, narrow protocol check) for Track 03 (`03_weft_repair`) at the frozen Pass-3 commit.
Read `docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_1_PASS3.md`, `workspaces/03_weft_repair/splits/SPLIT_PROTOCOL.md`, and `workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py` (+ `results/v03_dev_dryrun_confirmatory.json`).
Verify T03-S20 and T03-S21 (plus T03-S22–S24 wording cleanup), run `workspaces/03_weft_repair/scripts/verify_audit1_pass2_parity.py`, confirm `VAL_DEV` remains physically sealed, and render a GO / NO-GO verdict on unsealing `VAL_DEV` via `v03_val_dev_confirmatory.py --split val_dev --confirm-audit1-go`.
```

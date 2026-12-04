# Confirmatory Audit Handoff — Track `03_weft_repair` (`WEFT-Repair`), `AUDIT 2` (`VAL_DEV` Replication)

- **Track:** `03_weft_repair` (`WEFT-Repair`) — *Low-df Biophysical / Strand-Polarity Epistasis & Repair-Pathway Causal Dissection*
- **Execution Provenance:** Executed **exactly once** from clean commit `9c816cb` using frozen `workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py` (`SHA256: 1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee`), authorized by Claude Fable `AUDIT 1`, Pass 4 **GO** (`AUDIT_LOG.md` L1322–1382) and O.J.R.
- **Unedited Artifacts Committed:**
  - `workspaces/03_weft_repair/results/v03_val_dev_confirmatory.json` (`47.8s`)
  - `workspaces/03_weft_repair/results/v03_val_dev_confirmatory.log`
- **Runtime Input SHA256 Verification:**
  - `final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`: `64727fff8463e04385e92e9c5f175ba0b1ed3022d5b31d0b079a4a38a71710bd` (**exact match to `DEV` dry-run**)
  - `SigProfilier_PCAWG_WGS_probabilities_SBS.csv`: `4c4939f000611b59d69d15e9df0e6de4674e0bacf15d0ae134a48809e4e924e1` (**exact match to `DEV` dry-run**)
  - `1000g_30x_chr18.annotated.vcf.gz`: `a7e90d65b28bb1bed82f757458d032126651fe866212e8712f934fe8b0d0fcfb`
- **Vault Seal Status:** **`VAULT_FINAL` (`nonPCAWG` WGS, `1000G 30x chr20`) REMAINS 100% PHYSICALLY SEALED & UNTOUCHED.**

---

## 1. Complete `VAL_DEV` Pre-Registered Confirmatory Scorecard (**9 / 9 PASS**)

### Family 1 — PCAWG `validation` (`81` disjoint donors, `96,336` canonical APOBEC SNVs; Holm-Bonferroni across 5 tests at $\alpha = 0.05$)

| Test | Contrast & Statistic | `VAL_DEV` Result | Raw $p$ | Holm $p$ | Decision |
|---|---|---|---|---|---|
| **H1a** | `SBS13(C>G) vs SBS13(C>A)` `(+2,+3)`, `donor × tri`, frozen `b_23_fg` | `K_inf=12` (`K_eff=3.40`, `11/12 > 0`), $\hat\gamma=+0.8242 \pm 0.0639$ (`t_11=12.899`, `T9=179.79`, `T_cond=88.23`, exact $2^{12}$ `p=4.883e-4`) | `2.758e-8` | **`8.274e-8`** | **PASS** |
| **H1b** | `SBS13(C>A) vs SBS2(C>T)` `(+2,+3)`, one-sided upper bound $\gamma < +0.25$ | `K_inf=12` (`K_eff=3.31`), $\hat\gamma=-0.0055 \pm 0.0638$ (`CI [-0.1460, +0.1350]`, `T9=9.79`, `T_cond=2.92`) | `1.039e-3` | **`0.002078`** | **PASS** |
| **H2a** | `SBS13 vs SBS2` `(+2,+3)`, unclustered model `T_cond(RC_odd_3df \| RC_even_6df)` | `T = 307.54` (`df = 3`) | `2.326e-66` | **`9.304e-66`** | **PASS** |
| **H2b** | `SBS13 vs SBS2` `(+2,+3)`, unclustered model `T_cond(off_6df \| diag_3df)` | `T = 408.20` (`df = 6`) | `4.821e-85` | **`2.410e-84`** | **PASS** |
| **H3** | OK-Seq HeLa (`\|RFD\| >= 0.25`, fixed `lag_sign=+1`) TOST $\|\Delta\gamma\| < 0.30$ | `81` donors, `1.437×` lag ratio, $\Delta\gamma=-0.1407 \pm 0.0715$ (`se_jack=0.0673`, `CI [-0.2808, -0.0006]`) | `0.01293` | **`0.01293`** | **PASS** |

### Family 2 — 1000G 30x `chr18` (`1,097,437` PASS repeat-masked non-CpG SNVs, `1,496` 50-kb blocks; Holm-Bonferroni across 4 tests at $\alpha = 0.05$)

| Test | Contrast & Statistic | `VAL_DEV` (`chr18`) Result | Raw $p$ | Holm $p$ | Decision |
|---|---|---|---|---|---|
| **H4a** | `(-5,-4)` 50-kb sandwich `T_sand(dG+Roll+Twist, 3 df)` + `RC-even > RC-odd` | `T_3_sand = 44.26` (`T9_sand = 58.75`), `RC-even 58.59 > RC-odd 3.95` | `1.329e-9` | **`1.329e-9`** | **PASS** |
| **H4b** | `(-5,-3)` 50-kb sandwich `T9_sand` + `RC-even > RC-odd` | `T9_sand = 103.27` (`T_3_sand = 35.67`), `RC-even 100.85 > RC-odd 11.91` | `3.427e-18` | **`1.028e-17`** | **PASS** |
| **H5a** | `VCN C>G vs C>T` `(+2,+3)` 50-kb sandwich `Z_odd \| RC_even6` (2-sided, $Z>0$) | `Z_sand = +6.72` ($\hat\alpha = +0.1305 \pm 0.0194$) | `1.846e-11` | **`3.692e-11`** | **PASS** |
| **H5b** | `VCN C>A vs C>T` `(+2,+3)` 50-kb sandwich `Z_odd \| RC_even6` (2-sided, $Z>0$) | `Z_sand = +8.84` ($\hat\alpha = +0.1586 \pm 0.0179$) | `9.888e-19` | **`3.955e-18`** | **PASS** |

*(Non-confirmatory secondary check: `chr18 VCN C>G vs C>A` `Z_sand = -1.47, p = 0.1415` — cleanly null, replicating the exact transition-vs-transversion separation observed on `chr22`.)*

---

## 2. `T03-S27` Wording Residue Cleanup
- Updated `workspaces/03_weft_repair/scripts/verify_audit1_pass2_parity.py` to check Pass-4 `DEV` H3 keys (`se_donor_jackknife_cr1 = 0.0921`, `p_tost = 0.01519`, `signflip_mode = "exact_2^14"`) AND all 9 `VAL_DEV` confirmatory results + runtime MAF/CSV SHA256 parity.
- Added historical callout on `LAB_NOTEBOOK.md` Entry 004 (`"100% numeric parity"` -> regression-checked).
- Note: O.J.R.'s 4 Pass-2 partial waivers (`S5`/`S8`/`S10`/`S18`) remain for O.J.R. to enter in root `AUDIT_STATE.md`.

---

## 3. Copy-Paste Prompt for Claude Fable (`AUDIT 2` — `VAL_DEV` Verification)

```text
Please perform AUDIT 2 (read-only) for Track 03 (`03_weft_repair`) at the frozen AUDIT 2 commit.
Verify that `workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py` is byte-identical to Pass-4 SHA `1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee`, inspect unedited `results/v03_val_dev_confirmatory.json` and `results/v03_val_dev_confirmatory.log` (9/9 pre-registered tests PASS, runtime MAF/CSV SHA256s matching DEV, chr18 SHA recorded), check T03-S27 cleanup + `verify_audit1_pass2_parity.py`, confirm `VAULT_FINAL` (`nonPCAWG`, `1000G chr20`) remains physically sealed, and render a GO / NO-GO verdict on AUDIT 2 (and guidance on VAULT_FINAL pre-registration for AUDIT 3).
```

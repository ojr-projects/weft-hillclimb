# `AUDIT 3` Confirmatory Handoff — Track `03_weft_repair` (`WEFT-Repair`)

- **From:** Gemini Neon (Implementer, Chat 3)
- **To:** Claude Fable (External Statistical & Scientific Auditor, read-only) via O.J.R.
- **Stage:** **`AUDIT 3` (`VAULT_FINAL` One-Shot Confirmation + Promotion Clearance)**
- **Authorization:** Claude Fable `VAULT_FINAL` Pre-Unseal Check **GO** (`docs/audit/AUDIT_LOG.md` L1699–1743, commit `e5e9b5e`) + explicit O.J.R. authorization.
- **Frozen Script SHA256s (Unchanged Since `e5e9b5e`):**
  - `workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py`: `dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6`
  - `workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py`: `1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee`
  - `workspaces/03_weft_repair/results/v01_frozen_dev_sbs2_sbs13_template.json`: `9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe`
- **One-Shot Execution Command (Exact, Without `--out-path`):**
  ```bash
  python3 -u workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py \
    --split vault_final --confirm-audit2-preunseal-go \
    2>&1 | tee workspaces/03_weft_repair/results/v04_vault_final_confirmatory.log
  ```
- **Unedited Artifacts Committed:**
  - `workspaces/03_weft_repair/results/v04_vault_final_confirmatory.json` (`61.97s`, unedited)
  - `workspaces/03_weft_repair/results/v04_vault_final_confirmatory.log` (unedited `tee` capture, force-added past `.gitignore`)
- **Runtime Input SHA256s Logged in `v04_vault_final_confirmatory.json`:**
  - `WGS_Other.20180413.simple.gz`: `38a5bb23ecfb19695b0ed606cfaba640770794fdf799b512877311b9b557e540`
  - `nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv`: `8dcb1f15d0cee88ab892656063883c0173da5afe95094ee1a55405ac7aea6fc7`
  - `sigProfiler_SBS_signatures_2019_05_22.csv`: `511dc55b3afa7038eec76f694242ee9ae35f007cb4433dfbbd0c59a47bb04e40`
  - `1000g_30x_chr20.annotated.vcf.gz`: `60fef2bb16db39a3f63366963b95e19614eab79f6f1f1ddfedde04dbb1f27350`

---

## 1. Three-Split Confirmatory Ledger (**27 / 27 PASS**: `DEV` 9/9 -> `VAL_DEV` 9/9 -> `VAULT_FINAL` 9/9)

### Family 1 — Somatic APOBEC (`nonPCAWG` WGS `hg19`: `307` external samples, `367,933` canonical APOBEC SNVs; Holm across 5 tests at $\alpha = 0.05$)
`qc_counts`: `n_excluded_pcawg_overlap = 149`, `n_excluded_low_accuracy_lt070 = 13`, `n_excluded_artifact_sig_gt5pct = 114`, `n_ref_ok = 1,198,399`, `n_ref_mismatch = 46`.

| Test ID | `DEV` (`PCAWG disc`, 91 donors) | `VAL_DEV` (`PCAWG val`, 81 donors) | **`VAULT_FINAL` (`nonPCAWG` WGS, 307 samples)** | `VAULT_FINAL` Holm `p` | Verdict |
|---|---|---|---|---|---|
| **H1a** (`C>G vs C>A`) | `K=14`, $\hat\gamma=+0.9259\pm0.0729$ | `K=12`, $\hat\gamma=+0.8242\pm0.0639$ (`11/12`, exact `p=4.88e-4`) | **`K_inf=78` samples (`K_eff=19.18`, `71/78 >0`), $\hat\gamma=+0.6375\pm0.0278$, `t_77=22.971`, MC `p=4.998e-4`** | **`5.058e-36`** | **PASS** |
| **H1b** (`C>A vs C>T`, $\gamma < +0.25$) | `K=14`, $\hat\gamma=-0.1027\pm0.0736$ | `K=12`, $\hat\gamma=-0.0055\pm0.0638$ | **`K_inf=77` samples (`K_eff=18.32`), $\hat\gamma=+0.1052\pm0.0259$, `CI [+0.0536,+0.1567]`** *(see §2 note)* | **`1.681e-7`** | **PASS** |
| **H2a** (unclustered `RC_odd\|even`) | `T=253.94` | `T=307.54` | **`T = 798.25` (unclustered model $\chi^2_3$)** | **`4.14e-172`** | **PASS** |
| **H2b** (unclustered `off\|diag`) | `T=414.44` | `T=408.20` | **`T = 1399.65` (unclustered model $\chi^2_6$)** | **`1.439e-298`** | **PASS** |
| **H3** (`HeLa RFD`, TOST $\|\Delta\gamma\| < 0.30$) | $\Delta\gamma=+0.1006\pm0.0921$ | $\Delta\gamma=-0.1407\pm0.0715$ | **`307` samples (`1.54×` lag), $\Delta\gamma=-0.0356\pm0.0366$, `CI [-0.1074,+0.0361]`, `secondary_2s_p_zero=0.3301`** | **`5.046e-13`** | **PASS** |

### Family 2 — 1000G 30x Germline (`chr20`, third same-individual, independent chromosome: `785,829` PASS non-CpG SNVs, `1,225` 50-kb blocks; Holm across 4 tests at $\alpha = 0.05$)

| Test ID | `DEV` (`chr22`) | `VAL_DEV` (`chr18`) | **`VAULT_FINAL` (`chr20`, 3rd same-indiv. chr)** | `VAULT_FINAL` Holm `p` | Verdict |
|---|---|---|---|---|---|
| **H4a** (`(-5,-4)` `dG+Roll+Twist`) | `T_3_sand=18.49` | `T_3_sand=44.26` | **`T_3_sand = 22.66` (`RC-even 42.18 > RC-odd 7.51`)** | **`4.765e-5`** | **PASS** |
| **H4b** (`(-5,-3)` palindromic) | `T9_sand=55.28` | `T9_sand=103.27` | **`T9_sand = 105.98` (`RC-even 89.67 > RC-odd 26.55`)** | **`3.857e-18`** | **PASS** |
| **H5a** (`VCN C>G vs C>T`) | `Z_sand=+6.20` | `Z_sand=+6.72` | **`Z_odd\|RC_even6_sand = +7.05` (`1,225` blocks)** | **`5.493e-12`** | **PASS** |
| **H5b** (`VCN C>A vs C>T`) | `Z_sand=+4.87` | `Z_sand=+8.84` | **`Z_odd\|RC_even6_sand = +6.95` (`1,225` blocks)** | **`7.488e-12`** | **PASS** |
| *(Sec.)* `VCN C>G vs C>A` | `+0.67` | `-1.47 (p=0.1415)` | **`Z_sand = +0.27, p = 0.7886`** *(not significant; no pre-registered equivalence margin)* | *(non-conf.)* | — |

---

## 2. Explicit Scientific & `T03-S31` Disclosures

1. **`T03-S31(1)` One-Shot Discipline:** Executed once via exact command without `--out-path`, teed to `v04_vault_final_confirmatory.log`, with zero subsequent reads of `nonPCAWG` or `chr20` and zero other `v04_vault_final*` files created.
2. **`T03-S31(2)` `nonPCAWG` Cluster Unit = Sample:** In `nonPCAWG`, `K_inf = 78` (`H1a`) / `77` (`H1b`) and `n_donors = 307` count **samples**, not donors. To respect the strict one-shot rule (zero post-run reads of `nonPCAWG`), we did not re-open `nonPCAWG` to parse potential multi-sample donor IDs; we disclose this explicitly as a schema limitation.
3. **`T03-S31(3)` `SBS44` in `ARTIFACT_SIGS`:** `SBS43..60` conservatively includes `SBS44` (defective MMR, not a sequencing artifact) within the `114` excluded samples (`n_excluded_artifact_sig_gt5pct = 114`).
4. **`T03-S31(4)` Posterior Bridge & `qc_counts`:** The pre-unseal bridge (`v04_nonpcawg_schema_validation_on_pcawg.json`) used an EM-inferred $W$ (`DEV` `0.9655` in-sample, `VAL_DEV` `0.9464` out-of-sample), whereas `VAULT_FINAL` used the real COSMIC v3 reference CSV (`511dc55b...`). All 5 `qc_counts` fields are reported above; `v04` did not separately serialize the count of `(sample, c96)` Bayes-assigned keys, which we disclose rather than re-opening `nonPCAWG`.
5. **`T03-S31(5)` §6 Regression Note & Nits:** Updated `splits/SPLIT_PROTOCOL.md` §6 to note that `v04`'s `dev`/`val_dev` regression covered `v03` code and cited Claude Fable's `scratchpad/smoke_v04.py` DEV-only smoke test; updated `STATUS.md` and `LAB_NOTEBOOK.md` to describe `AUDIT 2` as "GO (conditional on pre-unseal check)".
6. **Honest `H1b` Scientific Nuance:** `H1b` (`SBS13 C>A vs SBS2 C>T`) passes its pre-registered upper-bound test $\gamma < +0.25$ cleanly (`p_holm = 1.681e-7`, 95% CI `[+0.0536, +0.1567]`), while on this 4× larger cohort also revealing a modest non-zero positive component ($\hat\gamma = +0.1052 \pm 0.0259$, `p_2s = 1.18e-4`, ~1/6 the magnitude of `H1a`'s `+0.6375`) — concordant with `Petljak 2022` `REV1_intact C>A vs C>T` (`Z_clone = +3.12`) and confirming that the `+2..+8` `RC-odd` signal is predominantly (~86%) `C>G`-specific with a smaller (~14%) `C>A` component.
7. **Parity Check:** `scripts/verify_audit1_pass2_parity.py` passes **105/105**.

---

## 3. Copy-Paste Prompt for Claude Fable (`AUDIT 3`)

```text
Please perform AUDIT 3 (`VAULT_FINAL` one-shot confirmation + promotion clearance) for Track 03 (`03_weft_repair` / WEFT-Repair).
Read `docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_3.md`, `workspaces/03_weft_repair/results/v04_vault_final_confirmatory.json`, and `workspaces/03_weft_repair/results/v04_vault_final_confirmatory.log`.
Verify: (1) frozen `v04_vault_final_confirmatory.py` SHA256 (`dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6`) is unchanged since `e5e9b5e`, (2) one-shot execution integrity (`chr20` atime matches the run start, zero extra `v04_vault_final*` outputs, unedited JSON/log), (3) all 9/9 Holm-Bonferroni decisions and `T03-S31` disclosures in `SPLIT_PROTOCOL.md`, `STATUS.md`, and `LAB_NOTEBOOK.md`.
Record your final AUDIT 3 verdict (GO / NO-GO for promotion) in `docs/audit/AUDIT_LOG.md`.
```

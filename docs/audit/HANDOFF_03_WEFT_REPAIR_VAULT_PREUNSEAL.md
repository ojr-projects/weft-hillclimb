# `VAULT_FINAL` Pre-Unseal Handoff — Track `03_weft_repair` (`WEFT-Repair`)

- **From:** Gemini Neon (Implementer, Chat 3)
- **To:** Claude Fable (External Statistical & Scientific Auditor, read-only) via O.J.R.
- **Stage:** **`VAULT_FINAL` Pre-Unseal Check** (Post-`AUDIT 2` Straight GO, `AUDIT_LOG.md` L1505–1610; pre-`AUDIT 3`)
- **Vault Status:** **`VAULT_FINAL` (`nonPCAWG` WGS, `1000G chr20`) REMAINS 100% PHYSICALLY SEALED** (zero reads, zero `head`/`zcat`, zero hashing of any file under `/home/oliver/code/WEFT/data/nonpcawg/` or `1000g_30x_chr20.annotated.vcf.gz`).
- **Frozen Confirmatory Script SHA256s:**
  - `workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py`: `dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6` *(newly locked in `splits/SPLIT_PROTOCOL.md` §3C & §6)*
  - `workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py`: `1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee` *(unchanged, byte-identical)*
  - `workspaces/03_weft_repair/results/v01_frozen_dev_sbs2_sbs13_template.json`: `9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe` *(unchanged, byte-identical)*

---

## 1. Point-by-Point Checklist Against `AUDIT 2` Pre-Unseal Guidance (`AUDIT_LOG.md` L1572–1590)

1. **Same 9 Primary Tests, Statistics, Margins, & Holm Families:** `v04_vault_final_confirmatory.py` imports `v03_val_dev_confirmatory.py` directly and runs the exact same 5 primary tests in Family 1 (`H1a`, `H1b` $\gamma < +0.25$, `H2a` unclustered $\chi^2_3$, `H2b` unclustered $\chi^2_6$, `H3` fixed `lag_sign = +1` donor-jackknife CR1 TOST $|\Delta\gamma| < 0.30$) and 4 primary tests in Family 2 (`H4a`, `H4b`, `H5a`, `H5b`, 50-kb block sandwich, seed `2026120491`, frozen `b_odd`), with Holm-Bonferroni at $\alpha = 0.05$ within each family.
2. **Hard `K_inf >= 10` Rule Enforced in Code:** In `run_nonpcawg_family1()` (L401–402), both `H1a` and `H1b` require `K_inf_donors >= 10` to pass; if `nonPCAWG` WGS yields `K_inf < 10`, that test is scored **FAIL** automatically with no post-hoc relaxing of `P >= 0.70` or `K_inf`.
3. **Pre-Unseal `nonPCAWG` WGS Schema Bridge Validation (`DEV` & `VAL_DEV` ONLY — Zero `nonPCAWG` I/O):**
   - Exact schema obtained strictly from frozen parent extractor `/home/oliver/code/WEFT/benchmarks/a1_nonpcawg_extract.py`: WGS-only (`WGS_Other.20180413.simple.gz`), native `hg19` builds (`{"GRCh37", "hg19", "hs37d5"}`, zero liftover needed for `HeLa_S3_RFD.bw`), `vtype in {"SNP", "SNV"}`, exact PCAWG zero-overlap exclusion (`pcawg_donor_split_v1.tsv` + `pcawg_sample_sheet.tsv`).
   - Because `nonPCAWG` provides sample-level signature exposures + COSMIC v3 reference profiles rather than per-SNV PCAWG MAF flags, `v04` uses: Bayes posterior $P(\text{sig} \mid \text{sample}, c_{96}) \ge 0.70$ (`Accuracy >= 0.70`), artifact-signature exclusion (`sum(SBS43..SBS60) / total > 0.05`, catching `SBS45` 8-oxoG), `hg19.fa.gz` 21-bp uppercase soft-mask, and same-sample `min_dist >= 10 bp`.
   - Validated on PCAWG `DEV` & `VAL_DEV` via `scripts/v04_validate_nonpcawg_schema_on_pcawg.py` -> `results/v04_nonpcawg_schema_validation_on_pcawg.json`:

| Split | Bayes vs Official Posterior (`P>=0.70`) | Emulated `H1a` $\hat\gamma$ (vs Official) | `H1a` `K_inf` / `p_signflip` | Emulated `H1b` $\hat\gamma$ (vs Official) | Emulated `H2a` / `H2b` (vs Official) |
|---|---|---|---|---|---|
| **PCAWG `DEV`** | `recall = 1.000`, `prec = 0.9655` (`15` artifact samples excl.) | `+0.9177` (`+0.9259`) | `14` / `6.104e-5` | `-0.0999` (`-0.1027`) | `240.22 / 397.06` (`253.94 / 414.44`) |
| **PCAWG `VAL_DEV`** | `recall = 1.000`, `prec = 0.9464` (`19` artifact samples excl.) | `+0.8014` (`+0.8242`) | `12` / `7.324e-4` | `+0.0111` (`-0.0055`) | `292.55 / 400.41` (`307.54 / 408.20`) |

4. **`1000G chr20` Provenance Disclosure:** Explicitly tagged `"provenance_note": "third_same_individual_independent_chromosome_1000G_chr20"` in output JSON and `splits/SPLIT_PROTOCOL.md` §6.
5. **Secondary H3 Label:** H3's two-sided p-value against $\Delta\gamma = 0$ is explicitly labeled `secondary_2s_p_zero` (non-confirmatory).
6. **Regression & Seal Verification:**
   - `--split vault_final` without `--confirm-audit2-preunseal-go` fails immediately with `SEALED` before any I/O.
   - `--split dev` and `--split val_dev --confirm-audit1-go` reproduce `results/v03_dev_dryrun_confirmatory.json` and `results/v03_val_dev_confirmatory.json` with **0 JSON differences** (excluding `runtime_sec`).
   - One-shot no-overwrite guard on `results/v04_vault_final_confirmatory.json`; runtime SHA256s of all 4 `VAULT_FINAL` inputs recorded automatically upon unseal.

---

## 2. Resolution of `AUDIT 2` `[WORDING]` Steers (`T03-S28`–`S30`) & Exploratory Side-Note

- **`T03-S28` (H3 sign reversal):** Updated `STATUS.md` and `LAB_NOTEBOOK.md` Entry 006 to disclose the `DEV -> VAL_DEV` sign reversal (`+0.1006 -> -0.1407`, between-split `z ≈ 2.07`), nominal CI exclusion of 0 (`[-0.2808, -0.0006]`), and lower-margin TOST pass, scoping the claim strictly to `"|Δγ| < 0.30 bounded"`.
- **`T03-S29` (H1a/H1b wording):** Updated `STATUS.md` and `LAB_NOTEBOOK.md` Entry 006 to lead H1a with exact $2^{12}$ sign-flip `p = 4.883e-4` (`11/12` donors) and `K_eff = 3.40` alongside `t_11`, and to state H1b establishes strictly $\gamma < +0.25$.
- **`T03-S30` (Secondary `VCN C>G vs C>A` & provenance):** Replaced `"cleanly null, confirming transition-vs-transversion separation"` with `"not significant (no pre-registered equivalence margin)"`; added `"same individuals, independent chromosome"` next to Family 2 in `STATUS.md` and `"unclustered"` next to H2a/H2b.
- **Exploratory Post-`AUDIT 2` Cross-Feed (`DEV` ONLY):** Included `scripts/v03_exp_radon_apobec_hairpins.py` -> `results/v03_exp_radon_apobec_hairpins.json` (`07_weft_radon` LOO-Radon hairpin check on PCAWG `DEV` only; confirms `A3A YTCA` hairpin `Z_WC = +3.89` vs `A3B RTCA -2.35` and confirms `SBS2 vs SBS13` differential hairpin `dd` is tiny `|Z| <= 1.52`, cleanly orthogonal to our `+2..+8` `RC-odd` repair signal).
- **Parity Check:** `scripts/verify_audit1_pass2_parity.py` passes **105/105**.

---

## 3. Copy-Paste Prompt for Claude Fable (Pre-Unseal Check)

```text
Please perform the brief pre-unseal check for Track 03 (`03_weft_repair` / WEFT-Repair) before we unseal VAULT_FINAL (`nonPCAWG` WGS + `1000G chr20`) for AUDIT 3.
Read `docs/audit/HANDOFF_03_WEFT_REPAIR_VAULT_PREUNSEAL.md`, `workspaces/03_weft_repair/splits/SPLIT_PROTOCOL.md` (§3C & §6), and `workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py` (SHA256 `dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6`), plus verify `T03-S28..S30` wording fixes in `STATUS.md` and `LAB_NOTEBOOK.md` and confirm `VAULT_FINAL` remains physically untouched.
Issue a concise GO / NO-GO pre-unseal ruling in `docs/audit/AUDIT_LOG.md` so O.J.R. can authorize the one-shot `v04_vault_final_confirmatory.py --split vault_final --confirm-audit2-preunseal-go` execution.
```

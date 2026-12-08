# Pre-Registration — Track 05 (`WEFT-Ribo` `v0.6`) `VAULT_FINAL` Confirmatory Unseal Protocol (`AUDIT 3`)

- **Track:** `05_weft_ribo` ([`SPLIT_PROTOCOL.md`](SPLIT_PROTOCOL.md), [`yeast_paralog_clusters.json`](yeast_paralog_clusters.json), [`vault_final_paralog_purge.json`](vault_final_paralog_purge.json))
- **Status:** **`PRE-REGISTERED / VAULT_FINAL REMAINS LOGICALLY SEALED`** (written, regression-verified on `DEV -> VAL_DEV`, and SHA256-locked prior to any `VAULT_FINAL` footprint I/O under `AUDIT 2` steers `T05-S26`–`T05-S29`)
- **Confirmatory Scope:** Strictly **Yeast RNase I `GSE89704` (`eIF5Ad` vs `WT`, codon window `-6..0`, A-site `delta = +12 nt`)** evaluated on `VAULT_FINAL` nuclear single-exon ORFs (`75 <= h < 100`; `1,465` nuclear ORFs in hash range, `1,356` valid single-exon ORFs).
- **Training Split (`T05-S26` #2, Authorized by O.J.R. 2026-12-08):** **`DEV + VAL_DEV`** (`2,806 + 1,415 = 4,221` valid single-exon ORFs). All hyperparameters remain frozen as pinned below with zero retuning.
- **Logical Seal & Crash Protocol:** Reading of `GSE89704` coverage wig tracks extracts only admitted ORFs (logical seal). Prior to `--mode unseal_vault_final --confirm-audit2-preunseal-go` running after Claude Fable `AUDIT 3` pre-unseal `GO`, `results/v06_vault_final_confirmatory.json` must not exist; single-run execution captures combined stdout+stderr to `results/v06_vault_final_confirmatory_stdout.log`, and raw output JSON + stdout log are committed before analysis. If the run crashes, STOP immediately without editing the runner or pre-registration and report the log.

---

## 1. Execution Provenance, Environments & Pinned SHA256 Artifacts

- **Authorized Post-Pre-Unseal-GO Command:**
  ```bash
  OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 \
    /home/oliver/venvs/tf_dnacycp/bin/python3 \
    workspaces/05_weft_ribo/scripts/ribo_v06_vault_final_runner.py \
    --mode unseal_vault_final --confirm-audit2-preunseal-go \
    > workspaces/05_weft_ribo/results/v06_vault_final_confirmatory_stdout.log 2>&1
  ```
- **Target Output Artifact:** `workspaces/05_weft_ribo/results/v06_vault_final_confirmatory.json` (no-overwrite guard active)
- **Pinned File SHA256 Digests:**
  - `workspaces/05_weft_ribo/scripts/ribo_v06_vault_final_runner.py`: `fdc3947ef626aa577b916968716cb2c4eb76a318607445f981bbe2b9c31ae55e`
  - `workspaces/05_weft_ribo/results/v06_vault_runner_valdev_regression.json`: `93bf68c627c988d19970ebff018ffb239f067e235c978ce7dbf90cda6191a49c`
  - `workspaces/05_weft_ribo/scripts/ribo_v06_vault_paralog_audit.py`: `49cc452dd17582d8517a5f8228ecab04cc68ae0683dbd7e132be5735a2586622`
  - `workspaces/05_weft_ribo/splits/vault_final_paralog_purge.json`: `48b4ef3f1003127887cc755279d05897436d900872eab1c84494b6ba31f440e1`
  - `workspaces/05_weft_ribo/splits/yeast_paralog_clusters.json`: `d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01`
  - `workspaces/05_weft_ribo/scripts/ribo_v02_harmonic_skat_gate.py` (`engine_sha256`): `0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1`
  - `workspaces/05_weft_ribo/scripts/ribo_v06_val_dev_runner.py`: `c82ac13582624ca2de04655262c491b7fcf2f4cf88b003879d34c0dd60dcdd1b`
  - `workspaces/05_weft_ribo/scripts/ribo_v06_mlp_gpu_worker.py`: `c1f187451e849cff3d1aeeca38604becef4d25f2c3289b5662a7a93befcaabb2`
  - `workspaces/05_weft_ribo/scripts/ribo_v06_yeast_pass3.py`: `90d73f11e6dabac60defbf98bd38573d86cde30f684a477a0d736ea86fafe938`
- **Software & Accelerator Environments:** `/home/oliver/venvs/tf_dnacycp/bin/python3` (`Python 3.12.16`, `numpy 2.5.5`, `scipy 1.18.1`, `sklearn 1.9.1`) + `/home/oliver/micromamba/envs/spliceai/bin/python3` (`torch 2.6.0+cu124`, `RTX 4070`).
- **Pinned Seeds:** `PINNED_SEEDS = [101, 202, 303]`, block offsets `71000` (`P1`), `72000` (`P2 B1->B2`), `73000` (`P2 B2->B1`), `74000` (`S2`), bootstrap `B = 2,000`, `BOOT_SEED = 202606` over held-out `VAULT_FINAL` paralog families only.

---

## 2. Frozen Candidate & Hyperparameter Lock (`T05-S26` #6, `T05-S29`)

- **Primary Candidate:** `v0.6_Primary` = `Dense21_Plus_Tri2_min1` (`Dense21` all-21 AA pairs `min_cell_n=15` + contiguous double-triad `Tri(-2,-1,0) + Tri(-3,-2,-1)` with `min_cell_n=1`).
- **Pre-Registered Secondary Ablation (Non-Gating on Primary Verdict):** `v0.6_Ablation_Harm128_Tri2` (`harm128 = 128000.0`, `tri2 = 50.0`), evaluating whether adding the 128-df Order-3 biophysical harmonic basis improves held-out likelihood above `v0.6_Primary` (`Harm128Tri2_vs_Tri2 ci_lo > 0.0` across `P1`, `B1->B2`, `B2->B1`).
- **Frozen Hyperparameters (Zero Retuning on `VAULT_FINAL`):**
  - Extraction & QB weights: `delta = +12 nt`, `min_tot_reads = 20`, `min_batch_reads = 8`, `min_null_reads = 10`; `(w_tr, rho_hat)` estimated strictly on `DEV + VAL_DEV`.
  - Ridge penalties (`Dense21` `200.0` & `Tri2_min1` `50.0` were exact CV modes across all 15 Pass-3 `Part A`/`D.1` folds; `DenseTriEPA15` `25.0` was mode on `Part A`/`B2->B1`): `O1 = 40.0`, `Dense21 = 200.0`, `DenseTriEPA15 = 25.0`, `Tri2_min1 = 50.0`, `Harm128 = 128000.0`, `Harm128_Tri2 = 50.0`.
  - Fold-0 Pass-3 configurations for nonlinear comparators (`T05-S25`, non-gated neural reporting per `T05-S26` #4): `LogLoss_GBDT` (`max_depth = 8`, `l2 = 12800.0`, `n_rounds = 19`, `trees_per_round = 80`, `max_leaf_nodes = 127`, `lr = 0.10`), `LogLoss_MLP` (`hidden = [1024, 512]`, `wd = 0.001`, `epochs = 16`, `batch_size = 2048`).

---

## 3. Sequence/Annotation-Only `VAULT_FINAL` Purge Subsets (`T05-S26` #1)

Generated before any `VAULT_FINAL` footprint I/O by `ribo_v06_vault_paralog_audit.py` into `splits/vault_final_paralog_purge.json` (total `6,008` nuclear ORFs; `1,465` in `VAULT_FINAL` hash range; `1,356` valid single-exon `VAULT_FINAL` ORFs against `4,221` `DEV + VAL_DEV` training ORFs):
1. **`primary_multi_mapping_purged`:** Excludes the **`92`** `VAULT_FINAL` ORFs sharing `family_id` (in `yeast_paralog_clusters.json`) with any `DEV + VAL_DEV` ORF, retaining **`1,264 / 1,356`** ORFs.
2. **`sensitivity_aa7mer_homology_purged`:** Excludes those `92` paralog ORFs PLUS any `VAULT_FINAL` ORF with max contiguous 7-aa min-containment `>= 0.20` against any `DEV + VAL_DEV` ORF (`122` dropped in total, retaining **`1,234 / 1,356`** ORFs; `157` dropped at diagnostic `>= 0.10`).
3. **`sensitivity_full_unpurged`:** All `1,356` valid single-exon `VAULT_FINAL` ORFs (reported diagnostically only).

---

## 4. Pre-Registered `VAULT_FINAL` Primary (`30` Gates) & Secondary (`3` Ablations) Specifications

All gates below are evaluated in parallel on **`primary_multi_mapping_purged` (`1,264` ORFs)** and **`sensitivity_aa7mer_homology_purged` (`1,234` ORFs)** (`2,000` held-out test paralog-family bootstrap replicates, `seed = 202606`):

1. **`P1` Pooled Held-Out ΔLL (`6` gated claims):** `ci_lo > 0.0` for `v0.6_Primary` against `O1`, `Dense21`, `Dense21_Plus_AdjSyn`, `DenseTriEPA15`, `v0.5_Full`, and `LogLoss_GBDT`. *(Per `T05-S26` #4, `MLP_1seed` and `MLP_3seed` are reported with exact 95% CIs and are NOT gated.)*
2. **`P2` Cross-Batch Held-Out ΔLL (`12` gated claims — treatment vs library isolator):**
   - `B1 -> B2` (`6`): `ci_lo > 0.0` against `O1`, `Dense21`, `Dense21_Plus_AdjSyn`, `v0.5_Full`, `LogLoss_GBDT`; point estimate `dLL > 0.0` against `DenseTriEPA15` (with exact CI reported).
   - `B2 -> B1` (`6`): `ci_lo > 0.0` against `O1`, `Dense21`, `Dense21_Plus_AdjSyn`, `DenseTriEPA15`, `v0.5_Full`, `LogLoss_GBDT`.
   - `MLP_1seed` and `MLP_3seed` reported transparently in both directions without gating.
3. **`S1` In-Run Disjoint-Gene Cell-Z Concordance vs Nulls (`9` gated claims, `T05-S26` #3):**
   - In the SAME runner execution, `eval_disjoint_gene_cell_concordance` runs on `(DEV + VAL_DEV) -> VAULT_FINAL` across all 4 pooled null/library contrasts (`WT1_vs_WT2 [min_reads=10]`, `d1_vs_d2 [10]`, `Swapped_d1WT2_vs_WT1d2 [20]`, `Batch_B1_vs_B2 [20]`) on each subset.
   - **Pre-Registered Decision Metric (`T05-S26` #3, `T05-S28`):** **Pearson `real_r > max_null_r`** for all 9 (`statistic x split`) cells (`order2_all21_post_o1`, `order3_epa_only_post_uncapped_o2`, `order3_tri2_post_uncapped_o2` across `pooled`, `B1_to_B2`, `B2_to_B1`). Spearman `rho` (`real_rho` and `max_null_rho`) and `top20_same_sign` / `|Z|>=2` are reported side-by-side (`T05-S28`) without altering the Pearson pass/fail gate.
4. **`S2` Negative Controls (`3` gated claims, `T05-S21` / `T05-S28`):** Fitted on `DEV + VAL_DEV` control contrast, scored on `VAULT_FINAL`:
   - `WT1_vs_WT2`: `v06_vs_O1` `ci_strictly_pos == False` AND point estimate `v06_vs_Dense21 <= 0.0`.
   - `d1_vs_d2`: (`v06_vs_O1 ci_strictly_pos == False` OR `v06_vs_O1 < 0.10 * P1 v06_vs_O1`) AND point estimate `v06_vs_Dense21 <= 0.0`.
   - `Swapped_d1WT2_vs_WT1d2`: point estimate `v06_vs_Dense21 <= 0.0` AND `v06_vs_O1 < 0.25 * P1 v06_vs_O1`.
   - `Dense21_vs_O1` is explicitly reported on all 3 controls alongside `v06_vs_Dense21` (`T05-S28`).
5. **Secondary Claim (`3` non-gating rows, `T05-S26` #6):** `Harm128Tri2_vs_Tri2 ci_lo > 0.0` across `P1`, `B1->B2`, and `B2->B1` on both `primary` and `aa7mer`.

---

## 5. Global Decision Rule

- **`VAULT_FINAL` PRIMARY CONFIRMED:** All **`30 / 30`** primary gates pass jointly on BOTH `primary_multi_mapping_purged` (`1,264` ORFs) AND `sensitivity_aa7mer_homology_purged` (`1,234` ORFs). Primary confirmation does not depend on neural comparators (`MLP` reported non-gated, noting `v0.6_Primary` trailed 3-seed MLP on `VAL_DEV` pooled and `B1->B2`) or secondary `Harm128Tri2`.
- **`VAULT_FINAL` FAIL / HOMOLOGY-CONFOUNDED:** If `primary_multi_mapping_purged` passes while `sensitivity_aa7mer_homology_purged` reverses sign (`dLL <= 0`) on any core `P1`/`P2` contrast (`v06_vs_Dense21`, `DenseTriEPA15`, `v05_Full`, `GBDT`), or if any of the `30` gated claims misses on either subset, report FAIL cleanly with zero post-hoc edits. Disagreement vs `sensitivity_full_unpurged` (`1,356` ORFs) is diagnostic only.

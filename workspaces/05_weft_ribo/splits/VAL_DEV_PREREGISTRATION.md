# Pre-Registration — Track 05 (`WEFT-Ribo` `v0.6`) `VAL_DEV` Confirmatory Unseal Protocol (`AUDIT 2`)

- **Track:** `05_weft_ribo` ([`SPLIT_PROTOCOL.md`](SPLIT_PROTOCOL.md), [`yeast_paralog_clusters.json`](yeast_paralog_clusters.json))
- **Status:** **`PRE-REGISTERED / VAL_DEV STILL SEALED`** (calibrated solely on `DEV` via `ribo_v06_val_dev_runner.py --mode dev_dry_run`; written and SHA256-locked before any `VAL_DEV` footprint access under `AUDIT 1` Pass 3; pre-unseal amendment 2026-12-08 per O.J.R. under `T05-S23` demoting `P1 LogLoss_MLP_3seed` to reported benchmark comparison; scored under `T05-S21` binding readings)
- **Confirmatory Scope (O.J.R.-Authorized):** Strictly **Yeast RNase I `GSE89704` (`eIF5Ad` vs `WT`, codon window `-6..0`, A-site `delta = +12 nt`)** (`VAL_DEV` nuclear single-exon ORFs `50 <= h < 75`). All *E. coli* cohorts, cross-kingdom transfers, and `61x61` Amari `2x2` claims remain strictly OUT of `VAL_DEV` / `VAULT_FINAL` confirmatory scope.
- **`VAULT_FINAL` Isolation Guarantee:** Every script enforces the line-1 vault guard (`75 <= ribo_gene_split(orf_id) < 100` skipped before parsing coordinates, sequence, or counts). `--mode unseal_val_dev` additionally requires `--confirm-audit1-pass` after Claude Fable grants `AUDIT 1 GO`.

---

## 1. Execution Provenance, Environments & Pinned SHA256 Artifacts (`T05-S16a`, `T05-S16e`)

- **Authorized Post-`AUDIT 1 GO` Unseal Command:**
  ```bash
  OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3 \
    /home/oliver/venvs/tf_dnacycp/bin/python3 \
    workspaces/05_weft_ribo/scripts/ribo_v06_val_dev_runner.py \
    --mode unseal_val_dev --confirm-audit1-pass
  ```
- **Target Output Artifact:** `workspaces/05_weft_ribo/results/v06_val_dev_confirmatory.json`
- **Pinned File SHA256 Digests:**
  - `workspaces/05_weft_ribo/scripts/ribo_v06_val_dev_runner.py`: `c82ac13582624ca2de04655262c491b7fcf2f4cf88b003879d34c0dd60dcdd1b`
  - `workspaces/05_weft_ribo/results/v06_val_dev_runner_dev_dryrun.json`: `30a7f5b67da6a37035f657806368f6569fb1666ba917b93003d7872d44343386`
  - `workspaces/05_weft_ribo/scripts/ribo_v06_mlp_gpu_worker.py`: `c1f187451e849cff3d1aeeca38604becef4d25f2c3289b5662a7a93befcaabb2`
  - `workspaces/05_weft_ribo/scripts/ribo_v06_yeast_pass3.py`: `90d73f11e6dabac60defbf98bd38573d86cde30f684a477a0d736ea86fafe938`
  - `workspaces/05_weft_ribo/scripts/ribo_v02_harmonic_skat_gate.py` (`engine_sha256`): `0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1`
  - `workspaces/05_weft_ribo/splits/SPLIT_PROTOCOL.md`: `96acf20f6ac10a745c7ca9c1368d92468be259594436388d2cadcfea7f6f6f74`
  - `workspaces/05_weft_ribo/splits/yeast_paralog_clusters.json`: `d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01`
- **Pinned Software & Accelerator Environments:**
  - Primary runner Python: `/home/oliver/venvs/tf_dnacycp/bin/python3` (`Python 3.12.16`, `numpy 2.5.5`, `scipy 1.18.1`, `scikit-learn 1.9.1`).
  - Subprocess GPU MLP worker: `/home/oliver/micromamba/envs/spliceai/bin/python3` (`torch 2.6.0+cu124`, `NVIDIA GeForce RTX 4070`).
- **Pinned Stochastic Seeds (`PINNED_SEEDS`):** `[101, 202, 303]`, combined with deterministic block offsets (`71000` for `P1` pooled, `72000` for `P2 B1->B2`, `73000` for `P2 B2->B1`, `74000` for `S2` negative controls). All L-BFGS fits are strictly deterministic (`alpha_ridge = 1e-6`, `max_iter = 2500`).

---

## 2. Frozen `v0.6` Candidate Selection & Zero-Retuning Hyperparameter Lock (`T05-S14`, `T05-S15`, `T05-S16g`)

- **DEV Model Selection (`v06_ribo_yeast_pass3.json`):** `Dense21_Plus_Tri2_min1` (`v0.6_Primary`, `Dense21` all-21 AA pairs `min_cell_n=15` + contiguous double-triad `Tri(-2,-1,0) + Tri(-3,-2,-1)` with `min_cell_n=1`) was selected strictly on `DEV` as the primary confirmatory model (`Part A +21,072.13 vs O1 [5/5]`, `+2,688.54 [5/5]` vs `Dense21`, `+613.57 [5/5]` vs single-triad `DenseTriEPA15`, `+1,491.34 [5/5]` vs `v0.5_Full`, `+5,250.77 [5/5]` vs tuned `GBDT`, `+1,809.76 [5/5]` vs 1-seed `MLP`, `+116.99 [4/5]` vs 3-seed `MLP`). Its harmonic extension `v0.6_Ablation_Harm128_Tri2` (`+82.59 [5/5]` in Part A, `3/5` in `B1->B2`, `+68.33 [5/5]` in `B2->B1`) is tracked strictly as a **pre-registered secondary ablation** (`not` the gated primary candidate).
- **Exact Frozen Hyperparameters (Selected as `DEV` Part-A CV Modes; Zero Retuning on `VAL_DEV`):**
  - **Extraction & QB thresholds:** `FROZEN_ASITE_DELTA_NT = +12`, `min_tot_reads = 20`, `min_batch_reads = 8`, `min_null_reads = 10`; QB weights `(w_tr, rho_hat)` estimated strictly on `DEV` training sites.
  - **Linear / Sparse L-BFGS Ridge Penalties:** `O1` codons = `40.0`, `Dense21` (`min_cell_n=15`) = `200.0`, `DenseTriEPA15` (`(-2,-1,0)`, `min_cell_n=15`) = `25.0`, **`v0.6_Primary Tri2_min1`** = `50.0`, `v0.6_Ablation_Harm128_Tri2` = (`harm128 = 128000.0`, `tri2 = 50.0`), `v0.5_Full` (`sparse EB z>=3.3, l2=30.0`, unscaled `harm128/O2` tower).
  - **`LogLoss_GBDT` (3 seeds):** Exact logistic-loss boosted residual comparator (`max_depth = 8`, `l2_regularization = 12800.0`, `n_rounds = 19`, `trees_per_round = 80`, `max_leaf_nodes = 127`, `learning_rate = 0.10`, fit on `O1 + Dense21` categorical/ordinal encoding).
  - **`LogLoss_MLP` (3 seeds + `MLP_1seed` seed 101):** PyTorch weighted-BCE neural comparator (`hidden = [1024, 512]`, `weight_decay = 0.001`, `epochs = 16`, `batch_size = 2048`) with `train`-calibrated `O1 + alpha * g_nn` additive residual offset.
- **Zero-Retuning Rule:** No penalty (`ridge`), depth, learning rate, architecture, A-site offset, read filter, bootstrap seed, or evaluation subset threshold may be modified after `--mode unseal_val_dev` runs.

---

## 3. Inference Unit, Option-A Purge Protocol & Paralog Bootstrap (`T05-S16d`, `T05-S16f`)

- **Evaluation Conditioning:** Every model is fit solely on `DEV` (`<= 2,806` valid ORFs). For every held-out `VAL_DEV` gene `g`, its baseline gene intercept `a_te[g]` is profiled uniformly via 10 Newton-IRLS iterations given the frozen training sequence offset `off_te`, yielding an exact additive per-gene QB quasi-log-likelihood vector `gene_qll[model][g]`.
- **Paralog-Family Bootstrap Specification (`T05-S16d`):** Per-gene differences `diff[g] = gene_qll[A][g] - gene_qll[B][g]` are summed within each evaluation gene's `family_id` (loaded from locked `splits/yeast_paralog_clusters.json`, restricted strictly to evaluation ORFs in the active subset—zero `DEV` training families enter resampling). We draw `n_boot = 2,000` uniform with-replacement resamples over the `n_f` evaluation paralog families using `numpy.random.default_rng(202606).integers(0, n_f, size=(2000, n_f))` and report the percentile `[2.5, 97.5]` 95% confidence interval and `ci_strictly_pos = (ci_lo > 0.0)`.
- **Three Parallel Evaluation Subsets (`T05-S16f`, Option A):**
  1. **`primary_multi_mapping_purged` (Primary Confirmatory Subset):** Removes the `85` `VAL_DEV` ORFs flagged `val_dev_paralog_purged = True` in `splits/yeast_paralog_clusters.json`, leaving **`1,330 / 1,415`** valid single-exon `VAL_DEV` ORFs (`555 / 555` pseudo-`VAL_DEV` ORFs in `dev_dry_run`).
  2. **`sensitivity_aa7mer_homology_purged` (Strict AA-Homology Sensitivity Subset):** Removes all `val_dev_paralog_purged = True` ORFs **PLUS** every `VAL_DEV` ORF sharing maximum contiguous 7-aa min-containment `c / min(|kmers_7(eval)|, |kmers_7(train)|) >= 0.20` with any `DEV` training ORF (`544 / 555` retained in `dev_dry_run`, `11` dropped; diagnostic `>= 0.10` dropped `24` also logged).
  3. **`sensitivity_full_unpurged` (Diagnostic Full Set):** All `1,415` `VAL_DEV` single-exon ORFs (`555` in `dev_dry_run`), reported strictly as an auxiliary sensitivity table.

---

## 4. Pre-Registered Quantitative Pass Bars (`dev_dry_run` Calibrated, `T05-S16b`, `T05-S16c`, `T05-S16g`)

All `dev_dry_run` calibration numbers below come from `results/v06_val_dev_runner_dev_dryrun.json` (`2,251` pseudo-`DEV` Folds 1–4 ORFs -> `555` pseudo-`VAL_DEV` Fold 0 ORFs; `383` genes / `375` families in pooled `primary` >=20 reads, `376` genes / `370` families in `aa7mer >= 0.20`). Note that `VAL_DEV` (`1,330` primary ORFs) provides ~`2.4x` more test genes than Fold 0, so Fold 0 dry-run margins represent a conservative power floor.

### Primary & Cross-Batch `ΔLL` Gates (`P1`, `P2`)

| Claim | Contrast | Dry-Run `primary` Point (`[95% CI]`) | Dry-Run `aa7mer` Point (`[95% CI]`) | Pre-Registered `VAL_DEV` Confirmatory Requirement (Both `primary` & `sensitivity_aa7mer`) |
|---|---|---|---|---|
| **P1 (Pooled)** | `v0.6_Primary - O1` | `+3,622.94 [+3,070.48, +4,238.86]` | `+3,538.56 [+2,983.12, +4,136.64]` | `ci_lo > 0.0` (strictly positive 95% family CI) |
| **P1 (Pooled)** | `v0.6_Primary - Dense21` | `+444.31 [+352.05, +547.15]` | `+434.12 [+344.95, +535.21]` | `ci_lo > 0.0` |
| **P1 (Pooled)** | `v0.6_Primary - Dense21_Plus_AdjSyn` | `+462.32 [+369.41, +564.29]` | `+452.68 [+362.34, +555.26]` | `ci_lo > 0.0` |
| **P1 (Pooled)** | `v0.6_Primary - DenseTriEPA15` | `+84.01 [+38.34, +131.51]` | `+86.23 [+40.93, +134.20]` | `ci_lo > 0.0` *(proves contiguous double-triad exceeds single EPA triad)* |
| **P1 (Pooled)** | `v0.6_Primary - v0.5_Full` | `+288.30 [+203.86, +372.38]` | `+278.81 [+196.24, +367.58]` | `ci_lo > 0.0` |
| **P1 (Pooled)** | `v0.6_Primary - LogLoss_GBDT` | `+755.72 [+598.82, +922.16]` | `+740.07 [+587.38, +901.88]` | `ci_lo > 0.0` |
| **P1 (Pooled)** | `v0.6_Primary - LogLoss_MLP_1seed` | `+451.27 [+292.75, +611.67]` | `+438.78 [+285.80, +593.43]` | `ci_lo > 0.0` |
| **P1 (Pooled)** | `v0.6_Primary - LogLoss_MLP_3seed` *(Benchmarked)* | `+54.03 [-96.48, +198.57]` | `+68.17 [-78.19, +209.49]` | **Reported benchmark comparison only** (not a confirmation kill-switch; demoted pre-unseal per O.J.R. under `T05-S23`); exact point estimate and 95% family CI reported transparently |
| **P1 (Ablation)** | `Harm128Tri2 - Tri2` *(Secondary)* | `+3.96 [-4.14, +12.49]` | `+4.08 [-4.60, +12.34]` | Descriptive ablation only; `Harm128Tri2 - Dense21` & `- DenseTriEPA15` reported alongside |
| **P2 (`B1 -> B2`)** | `v0.6_Primary - Dense21` / `- AdjSyn` / `- v0.5_Full` / `- GBDT` | `+262.57` / `+295.95` / `+220.19` / `+404.64` (all `ci_lo > 0`) | `+255.56` / `+287.65` / `+211.08` / `+388.93` (all `ci_lo > 0`) | `ci_lo > 0.0` against `O1`, `Dense21`, `Dense21+AdjSyn`, `v0.5_Full`, and `GBDT` in `B1 -> B2` |
| **P2 (`B1 -> B2`)** | `v0.6_Primary - DenseTriEPA15` | `+45.29 [-1.87, +97.81]` | `+43.79 [-7.99, +95.05]` | Point estimate `> 0.0` in `B1 -> B2` (exact CI reported; non-gating on single-direction 95% CI due to shallower cross-batch N) |
| **P2 (`B2 -> B1`)** | `v0.6_Primary - Dense21` / `- EPA15` / `- v0.5_Full` / `- GBDT` / `- MLP_3seed` | `+214.69` / `+60.71` / `+199.00` / `+649.05` / `+691.47` (all `ci_lo > 0`) | `+207.81` / `+66.39` / `+193.43` / `+632.41` / `+674.52` (all `ci_lo > 0`) | `ci_lo > 0.0` against `O1`, `Dense21`, `Dense21+AdjSyn`, `DenseTriEPA15`, `v0.5_Full`, `GBDT`, and `MLP_1seed` in `B2 -> B1` |

*(Note: On `P2 B1 -> B2`, `dev_dry_run` shows `v06_vs_MLP_3seed = -193.56 [-369.15, -27.39]` while `P1` is `+54.03` and `B2 -> B1` is `+691.47 [+542.26, +846.90]`. Per O.J.R.'s pre-unseal decision under `T05-S23` (informed by Auditor E6 showing `v0.6` and a 3–10-seed MLP are statistically tied within CI), `v0.6_Primary vs MLP_3seed` is reported transparently with exact point estimates and 95% family CIs across `P1` and both `P2` directions without gating confirmation.)*

### Secondary Disjoint-Gene Cell-Z Concordance Gate (`S1` — Code-Defined in `ribo_v06_val_dev_runner.py`, `T05-S16b`)

Fits `O1` (`ridge=40.0`) and uncapped 3-face `O2` (`(-1,0), (-2,-1), (-2,0)` / `(-3,-2), (-2,-1), (-3,-1)`, active cells `>= 15`, dense ref-dropped, `ridge=10.0`) **independently** on `DEV` ORFs vs `VAL_DEV` subset ORFs (`eval_disjoint_gene_cell_concordance`), and computes gene-clustered cell-Z correlations across shared cells (`cnt >= 20` O2, `cnt >= 15` O3):

- **Order-2 (`order2_all21_post_o1`):**
  - `primary` dry-run: Pooled `r = 0.5604` (`20/20` sign, `20/20 |Z|>=2`); `B1->B2 r = 0.4136` (`20/20`, `20/20`); `B2->B1 r = 0.4666` (`20/20`, `20/20`). (`aa7mer`: `0.5597`, `0.4099 [19/20 |Z|>=2]`, `0.4675`.)
  - **`VAL_DEV` Pass Bar (both `primary` & `aa7mer`):** Pooled `r >= 0.45`, cross-batch `B1->B2` and `B2->B1` `r >= 0.35`, and `top20_same_sign >= 18/20` with `top20_same_sign_and_abs_z_ge_2 >= 18/20` across pooled, `B1->B2`, and `B2->B1`.
- **Order-3 (`order3_epa_only_post_uncapped_o2` & `order3_tri2_post_uncapped_o2`):**
  - `primary` dry-run: `EPA-only` Pooled `r = 0.5015` (`16/20` sign, `9/20 |Z|>=2`), `B1->B2 r = 0.5067` (`17/20`), `B2->B1 r = 0.3861` (`15/20`); `Tri2` Pooled `r = 0.4514` (`18/20`), `B1->B2 r = 0.4558` (`18/20`), `B2->B1 r = 0.3553` (`16/20`). (`aa7mer` min sign = `13/20` on `B2->B1 EPA`.)
  - **`VAL_DEV` Pass Bar (both `primary` & `aa7mer`):** Pooled `r >= 0.35`, cross-batch `B1->B2` and `B2->B1` `r >= 0.25`, and `top20_same_sign >= 13/20` in all three splits (`top20_same_sign_and_abs_z_ge_2` reported transparently without artificial `14/20` hard floor because eval-split Z-scores scale with `sqrt(N_VAL_DEV)`).

### Secondary Negative Controls & Incremental `O3 - Dense21` Gate (`S2` — `T05-S16c`)

All 3 negative controls (`WT1_vs_WT2`, `d1_vs_d2`, `Swapped_d1WT2_vs_WT1d2`) are fitted strictly on the `DEV` control contrast and scored on `VAL_DEV` (profiling held-out `VAL_DEV` test-gene intercepts identically to `P1`/`P2`, with `n_boot = 2,000` test-family bootstrap CIs; `dry_run primary`):
- **`WT1_vs_WT2` (`rho_hat = 0.0238`):** `v06_vs_O1 = -505.60 [-658.28, -370.01]` (`ci_strictly_pos = False`); `Dense21_vs_O1 = -193.29`; **`v06_vs_Dense21 = -312.31 [-402.23, -230.45]`** (`ci_strictly_pos = False`).
- **`d1_vs_d2` (`rho_hat = 0.0821`):** `v06_vs_O1 = -26.41 [-136.91, +76.85]` (`ci_strictly_pos = False`); `Dense21_vs_O1 = +148.62`; **`v06_vs_Dense21 = -175.03 [-233.77, -119.90]`** (`ci_strictly_pos = False`).
- **`Swapped_d1WT2_vs_WT1d2` (`rho_hat = 0.0364`):** `v06_vs_O1 = +220.72 [+56.72, +383.47]`; `Dense21_vs_O1 = +543.96`; **`v06_vs_Dense21 = -323.24 [-432.52, -222.72]`** (`ci_strictly_pos = False`).
- **`VAL_DEV` Pass Bar (both `primary` & `aa7mer`):**
  1. `WT1_vs_WT2`: `v06_vs_O1` `ci_strictly_pos == False` AND `v06_vs_Dense21 <= 0.0` (`ci_strictly_pos == False`).
  2. `d1_vs_d2`: `v06_vs_O1` `ci_strictly_pos == False` (or `< 0.10 * P1 v06_vs_O1`) AND **`v06_vs_Dense21 <= 0.0` (`ci_strictly_pos == False`)**.
  3. `Swapped_d1WT2_vs_WT1d2`: **`v06_vs_Dense21 <= 0.0` (`ci_strictly_pos == False`)** AND `v06_vs_O1 < 0.25 * P1 v06_vs_O1` (confirming any batch-interaction artifact sits `>= 4x` below biological signal and adds strictly negative O3 lift over `Dense21`).

---

## 5. Global Decision Rule (`T05-S16f`, `T05-S16g`)

- **`VAL_DEV` CONFIRMED (`READY FOR AUDIT 2 -> AUDIT 3 VAULT_FINAL`):** Every `P1`, `P2`, `S1`, and `S2` bar above holds simultaneously on **BOTH** `primary_multi_mapping_purged` (`1,330` ORFs) **AND** `sensitivity_aa7mer_homology_purged` (`AA 7-mer >= 0.20` removed).
- **`VAL_DEV` FAIL / HOMOLOGY-CONFOUNDED:** If `primary_multi_mapping_purged` passes any `P1` / `P2` bar above that reverses sign (`dLL <= 0`) on `sensitivity_aa7mer_homology_purged` for `v06_vs_Dense21`, `v06_vs_DenseTriEPA15`, `v06_vs_v05_Full`, or `v06_vs_GBDT`, OR if any `P1`/`P2`/`S1`/`S2` gate fails on either primary or AA7 sensitivity, the run MUST be classified as failed without modifying code, thresholds, or features.
- **Disagreement Between Primary (`1,330` ORFs) and Full Unpurged (`1,415` ORFs) Subsets (`T05-S16g`):** Confirmation is governed strictly by the joint `primary_multi_mapping_purged` (`1,330` ORFs) + `sensitivity_aa7mer_homology_purged` gate above; `sensitivity_full_unpurged` (`1,415` ORFs) is strictly diagnostic. If `primary_multi_mapping_purged` and `sensitivity_full_unpurged` disagree, the divergence is attributed to the `85` multi-mapping paralog ORFs removed from primary evaluation and neither overturns a joint primary+AA7 confirmation nor rescues a primary+AA7 failure.

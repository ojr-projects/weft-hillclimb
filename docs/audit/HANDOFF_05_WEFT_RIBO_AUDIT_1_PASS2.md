# Audit Handoff — Track 05 (`WEFT-Ribo`) — `AUDIT 1`, Pass 2 (`DEV` Freeze Verification)

- **Track:** `05_weft_ribo` ([`tracks/05_weft_ribo.md`](../../tracks/05_weft_ribo.md))
- **Governance Stage:** Builder Self-Submission for **`AUDIT 1`, Pass 2 (`DEV` Freeze Verification)** (`AGENTS.md` §3 Mode B; responding to Pass 1 steers `T05-S1`–`T05-S13` in [`docs/audit/AUDIT_LOG.md`](AUDIT_LOG.md))
- **Authorized Scope Narrowing (O.J.R. 2026-12-06):**
  - **Confirmatory `AUDIT 2` (`VAL_DEV`) Scope:** Strictly **Yeast RNase I `GSE89704` (`eIF5Ad vs WT`)** (`DEV` ORFs only; pre-registered in [`splits/VAL_DEV_PREREGISTRATION.md`](../../workspaces/05_weft_ribo/splits/VAL_DEV_PREREGISTRATION.md)).
  - **Demoted to Exploratory / Window-Level Descriptive (Excluded from `AUDIT 2`):** All 6 *E. coli* cohorts (`CHL`, `LZD`, `ERY`, `TEL`, `Δefp` MOPS/LB) and cross-kingdom transfer — zero p-values, zero position-specific claims (`T05-S4`/`T05-S5` GBDT/MLP & `-1/0/+1` offset sweeps on excluded *E. coli* cohorts marked `[WAIVED — O.J.R.]` in `AUDIT_STATE.md`).
  - **Withdrawn Claim & Brief Waiver:** Plug-in `61×61` Amari `2×2` double dissociation (`T05-S6`) is withdrawn (replaced descriptively by a held-out `ΔLL` tier partition inside `eIF5A`); the 21-nt vs 28-nt `GSE115162` brief item is marked `[WAIVED — O.J.R.]`.
- **Vault Seal Status:** `VAL_DEV` and `VAULT_FINAL` remain **logically sealed by first-line parser guard** (`ribo_gene_split(orf_id) != "DEV"` rejects `2,983 / 6,008` yeast ORFs and `2,098 / 4,266` *E. coli* ORFs before indexing any sequence or count). Paralog clustering (`splits/yeast_paralog_clusters.json`, authorized by O.J.R.) parsed genomic sequence + GFF annotation ONLY, opening zero footprint tarballs/wigs.
- **Candidate Version:** **`v0.5`** (`Hybrid Harmonics + Dense21 + AdjSyn + Uncapped O3`), frozen under locked engine `SHA256 = 0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1`.

---

## 1. Locked Core Files, Exact SHA256 Digests & Engine Provenance (`T05-S1`)

All 7 downstream JSON artifacts generated after the HC2 + `Z_nuis` engine lock embed `"engine_sha256": "0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1"` matching `workspaces/05_weft_ribo/scripts/ribo_v02_harmonic_skat_gate.py` byte-for-byte on disk (`verify_handoff_parity.py` enforces this check programmatically).

| File (`workspaces/05_weft_ribo/`) | Role | SHA256 Digest |
|---|---|---|
| `splits/SPLIT_PROTOCOL.md` | Locked `DEV`/`VAL_DEV`/`VAULT_FINAL` SHA256 split rules | `96acf20f6ac10a745c7ca9c1368d92468be259594436388d2cadcfea7f6f6f74` |
| `splits/VAL_DEV_PREREGISTRATION.md` | Pre-registered `AUDIT 2` claims, comparators & thresholds (`T05-S8`) | `9b45843d2fb70b0f335058feef2852944520e68722d75acad663de2b8bb6fc48` |
| `splits/yeast_paralog_clusters.json` | Sequence/annotation-only paralog clusters (`85` `VAL_DEV` ORFs purged) | `d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01` |
| `scripts/ribo_v01_gate.py` | Conditional-binomial `dd`, QB weights, Amari identity/paired-`dd`, Gate A | `0b6810ff1797024db11e84efe14858c7067b898d6f1c1942b63942882181ade2` |
| `scripts/ribo_v01_gateB_yeast_dev.py` | Yeast `sacCer3` `DEV` loader (first-line guard), RPM quantum, A-site cal | `e17bebc5107cd09c3006147bde960da4f63e4684e68a510db57d10ff3b9199d7` |
| `scripts/ribo_v01_gateB_crossbatch.py` | Yeast `v0.1` `B1 <-> B2` unseen-gene check | `e9f0692b5d135803cf4b7d5a8a29b26d9ab8302534f3c57deb50b0677e3cee5d` |
| `scripts/ribo_v02_harmonic_skat_gate.py` | Locked Harmonic + `B^perp` SKAT + HC2 + `Z_nuis` + Uncapped O3 engine | `0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1` |
| `scripts/ribo_v02_yeast_dev.py` | Regenerated `v0.2` yeast `DEV` run (with `engine_sha256`) | `7cd63cd98bff5ec65b100458ef35e1d58be974723c0ed236b3b1e8cb4f5c6f67` |
| `scripts/ribo_v02_ecoli_antibiotics_dev.py` | Regenerated *E. coli* exploratory run (`CHL`/`LZD`/`ERY`/`TEL`) | `bdc12bf7c6d1e7f57a36920938ccb333131c6e7492882d7ffdffb7fd1f0188d5` |
| `scripts/ribo_v03_stones_throw.py` | Regenerated `n=50` O3 nulls + exploratory `Δefp` MOPS / xfer / EB-O3 | `0223d734f6feb5177b57f86d6cb1856ca924c828057abb2b32f18ee7667dd6b8` |
| `scripts/ribo_v03_audit1_polish.py` | Regenerated `v0.3` black-box & exploratory `Δefp` LB run | `5b47e733a0a5f04eea671930fbe367c2ad8a49bf9669cb5c80a31bb01c55ecce` |
| `scripts/ribo_v05_yeast_paralogs.py` | Sequence/annotation-only paralog clustering (zero footprint files) | `24e06e034b894ad8c9884830b4e9c3d90847e7fb037211a0dabfe3fa472b6373` |
| `scripts/ribo_v05_synth_cal_pass2.py` | Unit tests + `n=200` O2 null + `n=30` Fisher SKAT oracle + `n=100` Dense-O2 O3 null | `a251ada6abbd44347cf9a836f7112c81021828f58654e231a288f339774d42d1` |
| `scripts/ribo_v05_yeast_pass2.py` | Decisive Yeast Pass-2 paralog-grouped CV, `B1<->B2`, nulls & Uncapped O3 | `3cb58b447018972930fb7c060070b27af1a9077ec9b4c2d06794a3712a172a9c` |

**Engine-Verified JSON Artifacts (`engine_sha256` match verified on all 7 post-engine JSONs):**
`results/v02_ribo_harmonic_skat_gate.json` (`196.3s`), `results/v02_ribo_yeast_dev.json` (`1482.8s`), `results/v02_ribo_ecoli_antibiotics_dev.json` (`1084.0s`), `results/v03_ribo_stones_throw.json` (`2309.8s`), `results/v03_ribo_audit1_polish.json` (`1391.4s`), `results/v05_ribo_synth_cal_pass2.json` (`729.9s`), `results/v05_ribo_yeast_pass2.json` (`3190.5s`), plus sequence-only `results/v05_yeast_paralog_audit.json` (`30.56s`) and pre-existing `v01_*` JSONs.

---

## 2. Complete Steer-by-Steer Resolution (`T05-S1`–`T05-S13`)

| Steer | Resolution Summary | Evidence Artifact |
|---|---|---|
| **`T05-S1`** *(Stale JSONs & O2 calibration)* | Added `engine_sha256()` to locked engine, regenerated ALL 5 `v02`/`v03` JSONs plus Pass-2 JSONs (`7/7` match disk SHA `0987c5dc...`), verified by `verify_handoff_parity.py`. Added `n=200` O2 null (`9/200 Harm16, 5/200 SKAT1`). Furthermore, Pass-2 `n=200` initial audit uncovered HC2 residual shrinkage (`19/200`) and missing `Z_nuis` SKAT re-projection (`0/200`), both mathematically fixed and re-verified! | `v05_ribo_synth_cal_pass2.json`, all regenerated `v02`/`v03` JSONs |
| **`T05-S2`** *(Replicate nulls & swapped CV)* | Withdrew ALL single-library p-values as confirmatory evidence; confirmatory inference now rests exclusively on cross-batch `B1 <-> B2` replication and paralog-grouped held-out `ΔLL`. Ran full CV ladder on `WT1 vs WT2` (`v0.5-Full = -542.82 [0/5]`), `d1 vs d2` (`+1,161.62`), and swapped `d1+WT2 vs WT1+d2` (`+2,870.67`, batch × treatment differential vs `+19,508.05` real = `6.8x`). All unreplicated cohorts reported descriptive-only with zero p-values. | `v05_ribo_yeast_pass2.json` (`partB_replicate_null_cv`) |
| **`T05-S3`** *(Uncapped O2 conditioning for O3)* | Implemented sparse `test_o3_triad_uncapped_o2` + `SparseNuisanceProjector` conditioning on EVERY active AA-pair cell on all 3 faces (`n_nuis_cols = 1,616`, `[398, 399, 399]` — ZERO 40/80-cell cap!). Verified `n=100` Dense-O2 (`80` pairs/face) -> O3 leakage null calibrates cleanly (`Harm64 = 1/100 [0.010], SKAT1 = 3/100 [0.030]`). On Yeast `DEV`, `Uncapped O3` adds **`+1,034.44 (5/5)`** in 5-fold CV and replicates cross-batch (**`+546.55` `B1->B2` [5/5]**, **`+338.91` `B2->B1` [5/5]**) above `Dense21+AdjSyn`. | `v05_ribo_synth_cal_pass2.json`, `v05_ribo_yeast_pass2.json` (`partA`, `partC`, `partD1`) |
| **`T05-S4`** *(Dense all-21 comparator, tuned GBDT/MLP)* | Added inner-paralog-validated `Dense_All21_AA_Ridge` (`r in {100,200,400,800}`, selecting interior `r=200.0` in `15/15` folds), `Dense21+Syn`, 4-round exact logistic-loss `LogLoss_GBDT` (4-config inner grid), and TF weighted-BCE `LogLoss_MLP` (4-config inner grid). Disclosed honestly that sparse `v0.3` lost `-3,037.93` vs `Dense21` (`0/5`); upgraded candidate to **`WEFT-Ribo v0.5 Full`** (`+19,508.05`), which beats `Dense21` (`+1,191.90, 5/5`), `Dense21+Syn` (`+1,211.32, 5/5`), `LogLoss_MLP` (`+1,308.70, 5/5`), and `LogLoss_GBDT` (`+6,804.48, 5/5`). *E. coli* GBDT/MLP sweeps `[WAIVED — O.J.R.]` (excluded from `AUDIT 2`). | `v05_ribo_yeast_pass2.json` (`partA`, `partD1`), `AUDIT_STATE.md` |
| **`T05-S5`** *(*E. coli* codon offset)* | Held ALL 6 *E. coli* cohorts strictly OUT of `AUDIT 2` confirmatory scope and demoted them to exploratory / window-level descriptive only (zero position-specific claims, zero p-values; `-1/0/+1` sweeps `[WAIVED — O.J.R.]`). | `VAL_DEV_PREREGISTRATION.md`, `AUDIT_STATE.md` |
| **`T05-S6`** *(Amari `2×2` dissociation & 21-vs-28)* | **Withdrawn** plug-in `61×61` Amari `2×2` double-dissociation claim completely (`Auditor E1` noise-floor finding accepted). Replaced descriptively on `DEV` by held-out `ΔLL` tier partition (`Part E`). 21-vs-28nt `GSE115162` gate `[WAIVED — O.J.R.]`. | `v05_ribo_yeast_pass2.json` (`partE`), `AUDIT_STATE.md` |
| **`T05-S7`** *(Cross-batch ladder & OOS concordance)* | Ran full `B1 <-> B2` paralog-grouped 5-fold CV ladder across ALL models (`v0.5-Full` beats `Dense21`, `Dense21+Syn`, `GBDT`, and `MLP` on `5/5` folds in BOTH `B1->B2` and `B2->B1`, and `Uncapped O3` adds `+546.55` / `+338.91` `5/5` both ways). Zero-peeking OOS concordance (fit in `B1`, test in `B2`, and vice versa): `Order-2 (8,342 cells) r = +0.7619`, `Top-20 |Z|>=2 = 20/20` both ways; `Order-3 post-uncapped-O2 (3,179 cells) r = +0.6778`, `20/20` (`B1->B2`) & `18/20` (`B2->B1`) (`20/20` same sign). | `v05_ribo_yeast_pass2.json` (`partD1`, `partD2`) |
| **`T05-S8`** *(`VAL_DEV` pre-reg, paralogs, state)* | Committed `VAL_DEV_PREREGISTRATION.md` with frozen hyperparameters and quantitative thresholds (`P1`–`P3`, `S1`–`S2`). Ran O.J.R.-authorized sequence/annotation-only paralog clustering (`splits/yeast_paralog_clusters.json`, purging `85` `VAL_DEV` ORFs and grouping all `DEV` CV folds by paralog family with zero overlap). Updated Track 05 row in `AUDIT_STATE.md` (with O.J.R. authorization). | `VAL_DEV_PREREGISTRATION.md`, `yeast_paralog_clusters.json`, `AUDIT_STATE.md` |
| **`T05-S9`–`S13`** *(Wording steers)* | Fixed `Sig_reg` wording (`fixed empirical diagonal shrinkage toward diag(Sig)`); added `Naive-SKAT` parametric Fisher oracle-fail (`30/30`); added CIs + disclosed `v0.2` O3 spike power (`0.50`) and `v0.1` adj power (`0.40`); renamed `iXnos-Adj` -> `Two-Pair Adj Ridge`; stated "logically sealed by first-line parser guard"; fixed `Δefp` pooled docstring; dropped `35/35` framing; reported unfavorable cross-kingdom numbers (`eIF5A<->Δefp r=+0.063/+0.149`, all 4 O3 Z negative); clarified `S9` single-table chain-rule vs `2×61×61` `dd` non-commutativity & `S10` shared-bias scope; noted EB gate only changed LZD (`-52.84 -> -2.02`). | This handoff + docstrings + `LAB_NOTEBOOK.md` |

---

## 3. Pass-2 Claims-to-Artifact Ledger (All Numbers Verified Against JSONs on Disk)

### A. Locked-Engine Synthetic Calibration & Oracle-Fail (`v05_ribo_synth_cal_pass2.json` & `v02_ribo_harmonic_skat_gate.json`)
- **Inline Equivalence Unit Tests:** `fit_cond_binomial_sparse_lbfgs` vs Newton-IRLS QLL diff `2.10e-4` (`< 1e-3`); `SparseNuisanceProjector` vs dense max diff `2.22e-15`; HC2 leverage diff `8.33e-17`; bootstrap `Bz_boot` diff `4.30e-16`.
- **`n = 200` Order-2 Pure Null:** `Harm16 = 9/200 (0.045, 95% CI [0.0208, 0.0837])`, `SKAT1 = 5/200 (0.025, [0.0082, 0.0574])`, `Omnibus = 6/200 (0.030, [0.0111, 0.0642])`.
- **`n = 30` Naive-SKAT Oracle-Fail (Strong ACF `0.80`, OD `0.06`):** Parametric i.i.d. Binomial Fisher SKAT rejects **`30/30` (`1.000`, 95% CI `[0.8843, 1.000]`)**, whereas `WEFT-Ribo` rejects `Harm16 = 2/30 (0.0667, [0.0082, 0.2207])` and `SKAT1 = 0/30 (0.000, [0.0, 0.1157])`.
- **`n = 100` Dense-O2 → O3 Leakage Null (`80` planted AA pairs/face across all 3 faces, ZERO O3):** Uncapped `test_o3_triad_uncapped_o2` (`mean_nuis_cols = 1366.7`) yields `Harm64 = 1/100 (0.010, [0.0003, 0.0545])`, `SKAT1 = 3/100 (0.030, [0.0062, 0.0852])`, `Omnibus = 1/100 (0.010, [0.0003, 0.0545])` (vs `n=30` capped oracle `Harm64 = 1/30 [0.0333], SKAT1 = 2/30 [0.0667]`).
- **`v02` Gate (`n = 20`):** `pure_null = 0.0 / 0.0 / 0.0` (95% upper CI `0.168`), `pure_null_o3 = 0.10 / 0.0 / 0.10`, `o2_to_o3_leakage_null = 0.0 / 0.0 / 0.0`; `o2_disentangle_power`: `smooth_harm = 1.0` (`smooth_skat = 0.0`), `spike_skat = 0.95` (`spike_harm = 0.0`), `offtarget_harm = 0.0`, `offtarget_skat = 0.0`; `o3_disentangle_power`: `smooth_harm64 = 1.0` (`smooth_skat1 = 0.2`), `spike_skat1 = 0.5` (`spike_harm64 = 0.1`, `spike_top1_dap = 0.45`). *(Also `v01` Gate A: `power_nonadj_G6_m2_0 = 0.9333`, `power_adj_PA_m1_0 = 0.4000`, `offtarget_fwer = 0.0667`.)*
- **`v03` `n = 50` O3 Nulls:** `pure_null_o3`: `Harm64 = 1/50 (0.020, [0.001, 0.106])`, `SKAT1 = 4/50 (0.080, [0.022, 0.192])`; `o2_to_o3_leakage_null`: `Harm64 = 1/50 (0.020, [0.001, 0.106])`, `SKAT1 = 1/50 (0.020, [0.001, 0.106])`.

### B. Yeast RNase I (`GSE89704`) Pass-2 Benchmark (`v05_ribo_yeast_pass2.json`, `v05_yeast_paralog_audit.json`)
- **Paralog Split (`sacCer3` sequence/annotation only):** `6,008` nuclear ORFs (`5,577` valid single-exon: `2,806 DEV`, `1,415 VAL_DEV`, `1,356 VAULT_FINAL`), `140` multi-gene families (`448` ORFs), `85` `VAL_DEV` ORFs flagged `val_dev_paralog_purged = True`. Inside `DEV`: `N = 173,239` sites across `1,983` genes / `1,937` paralog families (`2,983` sealed ORFs skipped at parse line 1); zero paralog family overlap in any CV fold.
- **Same-Window (`-6..0`) 5-Fold Paralog-Grouped CV (`Part A`, interior `ridge_o2 = 200.0` in `5/5` folds):**
  - `Two_Pair_Adj_Ridge = +8,655.37` (`5/5`)
  - `LogLoss_GBDT = +12,703.57` (`5/5`)
  - `WEFT-Ribo v0.3 = +15,278.22` (`5/5`, trails `Dense21` by `-3,037.93`, `0/5`, and `LogLoss_MLP` by `-2,921.11`, `0/5`)
  - `LogLoss_MLP = +18,199.33` (`5/5`)
  - `Dense_All21_AA_Plus_AdjSyn = +18,296.73` (`5/5`)
  - `Dense_All21_AA_Ridge = +18,316.16` (`5/5`)
  - `WEFT-Ribo v0.5 O2 Hybrid = +18,498.25` (`+201.52` over `Dense21+Syn`, `5/5`)
  - **`Uncapped_O2_Plus_O3` gain strictly over `Dense21+Syn`:** **`+1,034.44` (`5/5`)** (`Harm64 = +527.32 [5/5]`, `B^perp = +507.14 [5/5]`)
  - **`WEFT-Ribo v0.5 Full`:** **`+19,508.05` (`5/5`)** — beats `Dense21` by **`+1,191.9` (`5/5`)**, `Dense21+Syn` by **`+1,211.32` (`5/5`)**, `LogLoss_MLP` by **`+1,308.7` (`5/5`)**, `LogLoss_GBDT` by **`+6,804.48` (`5/5`)**, and `v0.3` by **`+4,229.81` (`5/5`)**.
- **Sample Efficiency (`Part A.2`):** At **25%** training paralog families, `WEFT-v0.5 O2 Hybrid = +13,148.26` vs `Dense21 = +12,280.0` (**`+868.26, 5/5`**). At **50%**, `Hybrid = +16,602.71` vs `Dense21 = +16,077.78` (**`+524.92, 5/5`**).
- **Replicate-Null & Swapped-Label 5-Fold CV (`Part B`):** *(Shared-bias algebra cancels bias ONLY when shared across paired libraries; non-zero replicate nulls measure library-specific digestion/depletion heterogeneity.)*
  - `WT1_vs_WT2 (N=133,208)`: `v0.5-Full = -542.82 (0/5)` (`Dense21 = -384.38`, `MLP = -1,279.35`, `GBDT = -59.86`).
  - `d1_vs_d2 (N=142,625)`: `v0.5-Full = +1,161.62` (`Dense21 = +1,348.77`, `MLP = +63.52`).
  - `Swapped_d1WT2_vs_WT1d2 (N=173,239)`: `v0.5-Full = +2,870.67` (`Dense21 = +2,838.38`, `MLP = +1,428.96`) — `6.8x` below real `+19,508.05`.
- **`B1 <-> B2` Cross-Batch Paralog-Grouped 5-Fold CV (`Part D.1`, `r = 200.0` in `10/10` folds):**
  - `B1 -> B2`: **`WEFT-v0.5 Full = +10,453.5` (`5/5`)** vs `Dense21 = +10,013.52 (+440.0, 5/5)`, `Dense21+Syn = +9,972.19 (+481.33, 5/5)`, `LogLoss_MLP = +9,614.26 (+839.27, 5/5)`, `LogLoss_GBDT = +6,760.81 (+3,692.69, 5/5)`, with `Uncapped O3 = +546.55 (5/5)`. *(Note transparently: O2-only `Hybrid = +9,934.3`, `-37.88` below `Dense21+Syn`, so the cross-batch full-model win comes from Uncapped O3.)*
  - `B2 -> B1`: **`WEFT-v0.5 Full = +8,363.49` (`5/5`)** vs `Dense21 = +8,149.07 (+214.43, 5/5)`, `Dense21+Syn = +8,087.55 (+275.95, 5/5)`, `LogLoss_MLP = +6,457.05 (+1,906.45, 5/5)`, `LogLoss_GBDT = +4,001.93 (+4,361.56, 5/5)`, with `Uncapped O3 = +338.91 (5/5)`. *(O2-only `Hybrid = +8,010.83`, `-76.72` vs `Dense21+Syn`.)*
- **Out-of-Sample `B1 <-> B2` Cell Concordance (`Part D.2`, Zero Pooled Peeking):**
  - `Order-2` (`8,342` active cells post-O1): `r = +0.7619`, `rho = +0.6086`, Top-10 `|Z|>=2 = 10/10` (`Top-20 = 20/20`) in BOTH directions (`Null WT1/2 vs d1/2 r = +0.1239`).
  - `Order-3 (-2,-1,0)` (`3,179` active cells post-uncapped-O2): `r = +0.6778`, `rho = +0.6359`, Top-10 `|Z|>=2 = 10/10` both ways, `Top-20 |Z|>=2 = 20/20` (`B1->B2`) & `18/20` (`B2->B1`, `20/20` same sign) (`Null WT1/2 vs d1/2 r = +0.1155`).
- **Descriptive Held-Out `ΔLL` Tier Partition (`Part E`, `T05-S6` replacement):** `O1` `36,803.25 G6 (52.64%) + 25,833.35 AA|G6 (36.95%) + 7,279.71 syn|AA (10.41%)`; `O2` `5,945.46 G6 (32.49%) + 12,370.71 AA|G6 (67.61%) - 19.43 syn|AA (-0.11%)`.
- **Single-Table vs Paired-`dd` Amari Note (`T05-S9`):** On a single `61×61` table, nested IPF equals the chain rule of MI (`pyth_err = 2.26e-17`, `naive_noncommutativity_err ~ 1e-17`); coarsening non-commutativity applies ONLY to paired `2×61×61` `dd` tables (`true_nested_61_dd_kl = -7.59e-19` vs `naive_coarsened_G6_dd_kl_hallucination = 0.00368`).

### C. Excluded Exploratory / Window-Level Descriptive Artifacts (Zero P-Values, Excluded from `AUDIT 2`)
- **Unreplicated 1-vs-1 *E. coli* cohorts (`v02_ribo_ecoli_antibiotics_dev.json`, `v03_ribo_stones_throw.json`, descriptive `ΔLL` vs `Two-Pair Adj Ridge` only):** `CHL` `+2,125.1` vs `+802.69`; `LZD` `v0.3 = +1,600.52` vs `+935.9` (EB gate shifts O3 `-52.84 -> -2.02`); `ERY` `v0.3 = +898.69` vs `+599.61` (O3 `-28.93`); `TEL` `v0.3 = +1,457.93` vs `+286.16` (O3 `-35.55`).
- ***E. coli* `Δefp` (`GSE64488`, pooled across replicates):** `MOPS` `v0.3 = +4,688.43` vs `+2,832.24` (`O3 = +127.33`); `LB` `v0.3 = +4,104.53` vs `+2,399.14` (`O3 = +37.37`). (`WT1 vs WT2` nulls show 9/21 & 5/21 Harm16 rejections, confirming library drift.)
- **Cross-Kingdom Transfer (Exploratory only):** `Yeast eIF5A <-> E. coli Δefp` shows near-zero correlation (`O2_48 r = +0.0634, p = 0.669` MOPS; `r = +0.1491, p = 0.312` LB) and negative O3 zero-shot Z in all 4 directions (`-2.70`, `-5.62`, `-1.14`, `-4.20`), while uncorrected correlations against antibiotics include `TEL r = +0.3443 (p = 0.0166)` and `CHL r = -0.1385 (p = 0.348)`.

---

## 4. Copy-Paste Prompt for Claude Fable (`AUDIT 1`, Pass 2)

```text
Perform AUDIT 1, Pass 2 (DEV Freeze Verification, read-only) on Track 05 (`WEFT-Ribo` v0.5) in `~/code/weft-hillclimb`, checking resolution of steers T05-S1 through T05-S13 in `docs/audit/AUDIT_LOG.md`.
Read `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS2.md`, `workspaces/05_weft_ribo/splits/VAL_DEV_PREREGISTRATION.md`, `workspaces/05_weft_ribo/splits/yeast_paralog_clusters.json` (summary & code provenance), `AUDIT_STATE.md` (Track 05 row waivers/status), and `workspaces/05_weft_ribo/scripts/{ribo_v02_harmonic_skat_gate.py,ribo_v05_yeast_paralogs.py,ribo_v05_synth_cal_pass2.py,ribo_v05_yeast_pass2.py,verify_handoff_parity.py}` against `workspaces/05_weft_ribo/results/*.json`.
Verify: (1) `engine_sha256` match across all 7 JSONs and `verify_handoff_parity.py` pass, (2) HC2 leverage + `Z_nuis` SKAT calibration (`n=200` O2 pure null, `n=30` Fisher oracle-fail, `n=100` uncapped Dense-O2->O3 leakage), (3) sequence-only paralog clustering + Yeast `DEV` 5-fold paralog-grouped & `B1<->B2` CV wins of `WEFT-v0.5 Full` against `Dense_All21_AA_Ridge`, `LogLoss_GBDT`, and `LogLoss_MLP`, plus `Uncapped O3` above full all-21 O2, and (4) readiness to unseal paralog-purged `VAL_DEV` for `AUDIT 2`.
```

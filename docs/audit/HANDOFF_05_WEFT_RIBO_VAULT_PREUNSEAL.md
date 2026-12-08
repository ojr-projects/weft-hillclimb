# Track 05 (`WEFT-Ribo` `v0.6`) — `AUDIT 3` (`VAULT_FINAL`) Pre-Unseal Check Handoff

- **Status:** `CONFIRMATORY — AWAITING VAULT_FINAL PRE-UNSEAL CHECK` (`T05-S26`–`T05-S29`, `[S23 pre-unseal MLP_3seed demotion — O.J.R.]`)
- **VAULT_FINAL Seal State:** **Logically sealed** (`vault_final_skipped = 1,465`, `VAULT_FINAL_valid_single_exon = 0`; zero `VAULT_FINAL` ORFs parsed or footprints scored in any regression or scoring script, with only sequence/annotation read in `ribo_v06_vault_paralog_audit.py` and zero `.tar`/`.wig` footprint I/O; `results/v06_vault_final_confirmatory.json` does **not** exist on disk; `--mode unseal_vault_final` has **not** been executed).
- **Zero-Diff `DEV -> VAL_DEV` Regression Runtime Check:** `ribo_v06_vault_final_runner.py --mode dev_val_regression` ran end-to-end against `v06_val_dev_confirmatory.json` and `v06_val_dev_s22_null_concordance.json` with exact zero-diff equality across every `P1`, `P2`, `S1`, `S2`, and `S22` metric, `33/33` L-BFGS fits converged, and `30/30` primary gated claims passing (`v06_vault_runner_valdev_regression.json`). On `VAL_DEV`, the frozen `32/32` gated claims passed jointly across `primary_multi_mapping_purged` and `sensitivity_aa7mer_homology_purged`, noting that `P1 Pooled v06_vs_MLP_3seed` was **demoted** pre-unseal by O.J.R. (`T05-S23`) and would have failed (`-253.92 [-462.45, -52.39]` vs the `-43.30` equivalence allowance).

---

## 1. Locked Pre-Unseal File Inventory & SHA256 Digests

*(Note on `v06_vault_runner_valdev_regression.json`: its metadata records `input_sha256s["prereg_sha256"] = null` because `VAULT_FINAL_PREREGISTRATION.md` was finalized immediately after the regression JSON so the preregistration could pin the regression JSON's SHA256. At authorized `--mode unseal_vault_final` runtime, the runner asserts and logs `VAULT_FINAL_PREREGISTRATION.md`'s exact SHA256 inside `v06_vault_final_confirmatory.json`.)*

| Artifact (relative to `workspaces/05_weft_ribo/`) | Role | SHA256 |
|---|---|---|
| `splits/VAULT_FINAL_PREREGISTRATION.md` | Authoritative `VAULT_FINAL` pre-unseal preregistration (`T05-S26`) | `cc4960ac6efdb9f297efae9c050d852a89cbc9e6a463f28f38fe53d468d44211` |
| `splits/yeast_paralog_clusters.json` | Frozen SacCer3 paralog clusters (shared sequence-only filter) | `d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01` |
| `splits/vault_final_paralog_purge.json` | Sequence-only `VAULT_FINAL` vs `DEV+VAL_DEV` purge manifest (`1,264` prim / `1,234` AA7) | `48b4ef3f1003127887cc755279d05897436d900872eab1c84494b6ba31f440e1` |
| `scripts/ribo_v02_harmonic_skat_gate.py` | Frozen `v0.6` model & feature-basis engine | `0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1` |
| `scripts/ribo_v06_val_dev_runner.py` | Frozen `AUDIT 2` runner & evaluation helpers | `c82ac13582624ca2de04655262c491b7fcf2f4cf88b003879d34c0dd60dcdd1b` |
| `scripts/ribo_v06_mlp_gpu_worker.py` | Frozen PyTorch GPU MLP baseline worker (seeds `101, 202, 303`) | `c1f187451e849cff3d1aeeca38604becef4d25f2c3289b5662a7a93befcaabb2` |
| `scripts/ribo_v06_yeast_pass3.py` | Frozen `PASS 3` `DEV` confirmatory baseline | `90d73f11e6dabac60defbf98bd38573d86cde30f684a477a0d736ea86fafe938` |
| `scripts/ribo_v06_vault_paralog_audit.py` | Sequence-only (`SacCer3` FNA/GFF only; zero `.tar`/`.wig`) purge generator | `49cc452dd17582d8517a5f8228ecab04cc68ae0683dbd7e132be5735a2586622` |
| `scripts/ribo_v06_vault_final_runner.py` | Frozen two-mode `VAULT_FINAL` runner (`dev_val_regression` / `unseal_vault_final`) | `fdc3947ef626aa577b916968716cb2c4eb76a318607445f981bbe2b9c31ae55e` |
| `scripts/verify_audit3_preunseal.py` | Non-mutating positional, parity, and seal verification script | `67d22bee0d338492305a2ad7e2a00f3a506fb32194b89cdcd55033c0e2b47137` |
| `results/v06_vault_runner_valdev_regression.json` | Zero-diff `dev_val_regression` verification output (`vault_final_skipped=1,465`) | `93bf68c627c988d19970ebff018ffb239f067e235c978ce7dbf90cda6191a49c` |

---

## 2. Explicit Disposition of Steers `T05-S26`–`T05-S29` & O.J.R. Approvals

| Steer | Requirement | Resolution & Evidence |
|---|---|---|
| **`T05-S26` (Preregistration & Scoring)** | Lock `VAULT_FINAL` training split, reconcile `1,465` vs `1,356` counts, align `S1` gate (`Pearson real > max null`) and `MLP` / `Harm128` gating rules before unseal. | Resolved in [`VAULT_FINAL_PREREGISTRATION.md`](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-hillclimb/workspaces/05_weft_ribo/splits/VAULT_FINAL_PREREGISTRATION.md) (`DEV + VAL_DEV` = `4,221` valid single-exon ORFs authorized by O.J.R.; `30` primary gated claims; all `v06_vs_MLP_1seed`/`MLP_3seed` contrasts reported transparently as **ungated** rows; `Harm128Tri2_vs_Tri2` retained as **3 secondary non-gating** ablation rows). |
| **`T05-S27` (VAL_DEV MLP Scoping)** | Record `[S23 pre-unseal MLP_3seed demotion — O.J.R.]`, disclose `P1 MLP_3seed` failure `-253.92` vs `-43.30` alongside `32/32`, and state scientific positioning clearly. | Recorded in [`AUDIT_STATE.md`](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-hillclimb/AUDIT_STATE.md), [`STATUS.md`](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-hillclimb/workspaces/05_weft_ribo/STATUS.md), [`LAB_NOTEBOOK.md`](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-hillclimb/workspaces/05_weft_ribo/LAB_NOTEBOOK.md), and paragraph 1 above. Scientifically, `WEFT-Ribo` (`v0.6`) is positioned as an **interpretable mechanistic higher-order codon/ribosome-site decomposition** (`+5,768`/`+4,549` nats cross-batch over `O1`, `+924`/`+585` over `Dense21`, `+1,404`/`+1,312` over `GBDT`) that learns reproducible site/pair/triad effects (`S1`) and beats non-linear `GBDT`, while matching (`+89.41` `B1->B2` 1-seed) or trailing (`-253.92` pooled / `-240.66` `B1->B2`) a multi-seed black-box `MLP_3seed` (and `+872.80` `B2->B1`, where the frozen MLP drops below `Dense21`; neither `B2->B1` nor 1-seed is presented as method superiority). |
| **`T05-S28` (Complete Metric Reporting)** | Report Spearman `rho` side-by-side with Pearson `r` across all `S1` rows, noting the tight cross-batch `O2` rank margin, and report `Dense21_vs_O1` across all 3 `S2` controls. | Full side-by-side `r / rho` reported in Table 2 and Table 3a: Order-2 cell concordance exceeds library-level structure clearly in the pooled design and modestly across batches (`O2 B1 -> B2` `rho=+0.3539` vs `0.3374` null [`+0.0165` margin]; `O2 B2 -> B1` `rho=+0.3667` vs `0.3374`; whereas `O3 EPA` `+0.4244 / +0.4044` vs `0.2058` and `O3 Tri2` `+0.3660 / +0.3552` vs `0.1580` exceed both Pearson and Spearman nulls decisively). Full `Dense21_vs_O1` reported in Table 3b (e.g., `Swapped` `Dense21 - O1 = +866.48` vs `v06 - Dense21 = -700.88`, showing `Dense21` absorbs shared non-biological coverage shifts that `v06` avoids). |
| **`T05-S29` (Verification Script)** | Non-mutating verification script checking in-memory `score_vault_claims`, exact parity, SHA256s, seal guards, and positional table equality. | Implemented in `verify_audit3_preunseal.py` (`100% PASS`; reads `v06_vault_runner_valdev_regression.json`, `v06_val_dev_confirmatory.json`, and `v06_val_dev_s22_null_concordance.json` strictly read-only). |

### Dual `VAULT_FINAL` ORF & Sequence-Only Purge Counts (`vault_final_paralog_purge.json`)

- **Total SacCer3 nuclear ORFs:** `6,008`
- **Hash split allocation (`h = crc32(orf) % 100`):** `DEV` (`h < 50`, `2,806` valid single-exon), `VAL_DEV` (`50 <= h < 75`, `1,415` valid single-exon), Combined frozen `VAULT_FINAL` training set **`DEV + VAL_DEV` = `4,221`** valid single-exon ORFs.
- **`VAULT_FINAL` hash range (`75 <= h < 100`):** **`1,465`** total nuclear ORFs in hash range -> excluding introns / invalid CDS / zero-coverage filters leaves **`1,356`** valid single-exon `VAULT_FINAL` ORFs.
- **Sequence-only purge against `DEV + VAL_DEV`:** **`92`** `VAULT_FINAL` paralogs purged (`family_id` overlap in `yeast_paralog_clusters.json` via Rule A A/B ohnologs, Rule B `>= 5` shared exact 28-bp k-mers, or Rule C codon-aligned 15-bp min-containment `>= 0.15`) -> **`1,264`** `primary_multi_mapping_purged` ORFs retained -> **`1,234`** `sensitivity_aa7mer_homology_purged` ORFs retained (`122` dropped at >= 0.20 aa 7-mer min-containment including multi-mapping; `157` dropped at >= 0.10 aa 7-mer min-containment including multi-mapping).

---

## 3. Zero-Diff `DEV -> VAL_DEV` Regression Scorecard (`ribo_v06_vault_final_runner.py --mode dev_val_regression`)

### Table 2: Complete `score_vault_claims(reg)` Rows (`30/30` Primary Gated PASS, `6` Ungated `MLP` Transparency Rows, `3/3` Secondary `Harm128` PASS)

| Family & Split | Metric | Tier / Gate | Primary (`1,330` ORFs) | AA-7mer (`1,310` ORFs) | Full (`1,415` ORFs) | Status |
|---|---|---|---|---|---|---|
| **P1 Pooled** | `v06_vs_O1` | Primary (Gated) | `+10049.55 [+9134.15, +11006.79]` | `+9617.00 [+8750.75, +10541.39]` | `+10546.70 [+9572.38, +11559.83]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_Dense21` | Primary (Gated) | `+1390.07 [+1222.87, +1564.07]` | `+1320.40 [+1164.60, +1486.78]` | `+1468.64 [+1304.70, +1655.19]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_Dense21_AdjSyn` | Primary (Gated) | `+1413.51 [+1234.54, +1606.56]` | `+1341.92 [+1172.56, +1526.43]` | `+1496.44 [+1322.44, +1696.75]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_DenseTriEPA15` | Primary (Gated) | `+345.39 [+259.05, +434.84]` | `+309.75 [+225.11, +396.32]` | `+373.05 [+284.62, +471.29]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_v05_Full` | Primary (Gated) | `+811.98 [+668.03, +969.17]` | `+753.91 [+612.17, +902.60]` | `+866.24 [+721.30, +1040.65]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_GBDT` | Primary (Gated) | `+1906.21 [+1667.13, +2148.16]` | `+1811.73 [+1578.05, +2054.42]` | `+1943.56 [+1698.05, +2197.66]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_MLP_1seed` | Ungated (Reported, `T05-S26`) | `+681.23 [+452.66, +911.14]` | `+650.65 [+438.65, +865.20]` | `+731.33 [+503.23, +961.22]` | Ungated (+CI) |
| **P1 Pooled** | `v06_vs_MLP_3seed` | Ungated (Reported, `T05-S26`) | `-253.92 [-462.45, -52.39]` | `-239.69 [-433.93, -52.83]` | `-266.15 [-481.22, -63.20]` | Demoted Pre-Unseal (`T05-S23`) — Fails `-43.30` |
| **P2 `B1 -> B2`** | `v06_vs_O1` | Primary (Gated) | `+5767.95 [+5132.26, +6430.98]` | `+5490.64 [+4858.70, +6152.29]` | `+6095.34 [+5418.88, +6804.32]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_Dense21` | Primary (Gated) | `+924.35 [+786.11, +1074.20]` | `+875.77 [+742.74, +1022.85]` | `+986.93 [+835.15, +1147.03]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_Dense21_AdjSyn` | Primary (Gated) | `+975.15 [+825.90, +1141.54]` | `+925.18 [+781.81, +1089.42]` | `+1041.92 [+881.04, +1224.02]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_DenseTriEPA15` | Primary (Gated) | `+200.55 [+119.58, +286.63]` | `+182.53 [+106.73, +262.90]` | `+223.10 [+134.08, +314.67]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_v05_Full` | Primary (Gated) | `+565.08 [+438.82, +690.55]` | `+521.07 [+403.75, +643.36]` | `+609.62 [+483.92, +740.17]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_GBDT` | Primary (Gated) | `+1403.51 [+1174.60, +1646.99]` | `+1355.22 [+1111.48, +1591.27]` | `+1436.11 [+1192.14, +1682.40]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_MLP_1seed` | Ungated (Reported, `T05-S26`) | `+89.41 [-101.68, +288.46]` | `+59.16 [-137.55, +253.09]` | `+127.14 [-71.33, +324.91]` | Ungated (CI straddles 0) |
| **P2 `B1 -> B2`** | `v06_vs_MLP_3seed` | Ungated (Reported, `T05-S26`) | `-240.66 [-425.67, -56.09]` | `-240.13 [-429.58, -43.15]` | `-235.82 [-420.79, -40.49]` | Ungated (`MLP_3seed` leads) |
| **P2 `B2 -> B1`** | `v06_vs_O1` | Primary (Gated) | `+4548.59 [+4108.29, +5015.26]` | `+4361.19 [+3923.29, +4815.76]` | `+4753.37 [+4274.57, +5253.53]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_Dense21` | Primary (Gated) | `+584.79 [+494.55, +679.45]` | `+558.01 [+469.71, +650.25]` | `+608.53 [+513.67, +708.12]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_Dense21_AdjSyn` | Primary (Gated) | `+605.16 [+509.24, +701.10]` | `+578.38 [+484.34, +679.00]` | `+631.13 [+527.00, +735.07]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_DenseTriEPA15` | Primary (Gated) | `+204.34 [+141.72, +267.83]` | `+188.37 [+125.94, +253.63]` | `+217.42 [+152.24, +288.37]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_v05_Full` | Primary (Gated) | `+471.62 [+367.80, +578.59]` | `+444.12 [+344.97, +548.37]` | `+500.72 [+393.90, +609.25]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_GBDT` | Primary (Gated) | `+1312.30 [+1135.52, +1505.12]` | `+1253.58 [+1070.58, +1447.13]` | `+1349.04 [+1158.32, +1553.08]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_MLP_1seed` | Ungated (Reported, `T05-S26`) | `+1171.42 [+971.77, +1379.56]` | `+1150.77 [+950.01, +1361.67]` | `+1221.09 [+1009.21, +1429.65]` | Ungated (+CI) |
| **P2 `B2 -> B1`** | `v06_vs_MLP_3seed` | Ungated (Reported, `T05-S26`) | `+872.80 [+689.06, +1061.90]` | `+864.01 [+678.61, +1056.99]` | `+902.51 [+704.85, +1094.08]` | Ungated (+CI) |
| **S1 Pooled** | `order2_all21_post_o1` | Primary (Gated) | `r=0.7020 / rho=0.4818 (null 0.4348 / 0.3374)` | `r=0.6958 / rho=0.4759 (null 0.4320 / 0.3352)` | `r=0.7093 / rho=0.4889 (null 0.4454 / 0.3466)` | PASS (Prim & AA7) |
| **S1 Pooled** | `order3_epa_only_post_uncapped_o2` | Primary (Gated) | `r=0.5760 / rho=0.5168 (null 0.2320 / 0.2058)` | `r=0.5772 / rho=0.5212 (null 0.2236 / 0.1991)` | `r=0.5766 / rho=0.5157 (null 0.2473 / 0.2181)` | PASS (Prim & AA7) |
| **S1 Pooled** | `order3_tri2_post_uncapped_o2` | Primary (Gated) | `r=0.5107 / rho=0.4444 (null 0.1762 / 0.1580)` | `r=0.5065 / rho=0.4405 (null 0.1651 / 0.1473)` | `r=0.5119 / rho=0.4455 (null 0.1827 / 0.1620)` | PASS (Prim & AA7) |
| **S1 `B1 -> B2`** | `order2_all21_post_o1` | Primary (Gated) | `r=0.5607 / rho=0.3539 (null 0.4348 / 0.3374)` | `r=0.5528 / rho=0.3487 (null 0.4320 / 0.3352)` | `r=0.5684 / rho=0.3586 (null 0.4454 / 0.3466)` | PASS (Prim & AA7) |
| **S1 `B1 -> B2`** | `order3_epa_only_post_uncapped_o2` | Primary (Gated) | `r=0.4849 / rho=0.4244 (null 0.2320 / 0.2058)` | `r=0.4937 / rho=0.4346 (null 0.2236 / 0.1991)` | `r=0.4880 / rho=0.4239 (null 0.2473 / 0.2181)` | PASS (Prim & AA7) |
| **S1 `B1 -> B2`** | `order3_tri2_post_uncapped_o2` | Primary (Gated) | `r=0.4272 / rho=0.3660 (null 0.1762 / 0.1580)` | `r=0.4277 / rho=0.3665 (null 0.1651 / 0.1473)` | `r=0.4334 / rho=0.3733 (null 0.1827 / 0.1620)` | PASS (Prim & AA7) |
| **S1 `B2 -> B1`** | `order2_all21_post_o1` | Primary (Gated) | `r=0.5789 / rho=0.3667 (null 0.4348 / 0.3374)` | `r=0.5738 / rho=0.3617 (null 0.4320 / 0.3352)` | `r=0.5842 / rho=0.3699 (null 0.4454 / 0.3466)` | PASS (Prim & AA7) |
| **S1 `B2 -> B1`** | `order3_epa_only_post_uncapped_o2` | Primary (Gated) | `r=0.4693 / rho=0.4044 (null 0.2320 / 0.2058)` | `r=0.4755 / rho=0.4127 (null 0.2236 / 0.1991)` | `r=0.4667 / rho=0.4017 (null 0.2473 / 0.2181)` | PASS (Prim & AA7) |
| **S1 `B2 -> B1`** | `order3_tri2_post_uncapped_o2` | Primary (Gated) | `r=0.4130 / rho=0.3552 (null 0.1762 / 0.1580)` | `r=0.4124 / rho=0.3554 (null 0.1651 / 0.1473)` | `r=0.4098 / rho=0.3515 (null 0.1827 / 0.1620)` | PASS (Prim & AA7) |
| **S2 `WT1_vs_WT2`** | `v06_vs_O1 & v06_vs_Dense21` | Primary (Gated) | `O1 -1383.03; D21 -932.49 [-1085.33, -785.48]` | `O1 -1304.95; D21 -887.53 [-1027.34, -748.87]` | `O1 -1341.36; D21 -936.07 [-1081.47, -791.03]` | PASS (Prim & AA7) |
| **S2 `d1_vs_d2`** | `v06_vs_O1 & v06_vs_Dense21` | Primary (Gated) | `O1 -55.50; D21 -347.93 [-431.10, -265.68]` | `O1 -39.06; D21 -330.07 [-414.54, -247.26]` | `O1 +40.40; D21 -336.42 [-421.64, -253.96]` | PASS (Prim & AA7) |
| **S2 `Swapped_d1WT2_vs_WT1d2`** | `v06_vs_O1 & v06_vs_Dense21` | Primary (Gated) | `O1 +165.61; D21 -700.88 [-839.86, -563.16]` | `O1 +188.53; D21 -678.27 [-817.41, -542.60]` | `O1 +251.68; D21 -700.95 [-847.39, -564.10]` | PASS (Prim & AA7) |
| **P1 Pooled** | `Harm128Tri2_vs_Tri2` | Secondary (Non-Gating) | `+30.86 [+15.81, +45.16]` | `+30.12 [+15.63, +45.17]` | `+31.85 [+17.54, +46.53]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `Harm128Tri2_vs_Tri2` | Secondary (Non-Gating) | `+28.99 [+14.03, +45.71]` | `+30.09 [+14.52, +45.76]` | `+29.53 [+13.90, +46.16]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `Harm128Tri2_vs_Tri2` | Secondary (Non-Gating) | `+25.29 [+10.24, +40.01]` | `+23.82 [+10.25, +38.05]` | `+24.47 [+10.38, +39.31]` | PASS (Prim & AA7) |

### Table 3a: `S1` In-Run Null vs. Real Gene-Disjoint Parameter Concordance (`r`, Spearman `rho`, Top-20 Sign & `z >= 2`)

| Contrast / Split | Subset | `order2_all21_post_o1` | `order3_epa_only_post_uncapped_o2` | `order3_tri2_post_uncapped_o2` |
|---|---|---|---|---|
| **`WT1_vs_WT2`** | `primary` | `r=0.2425 / rho=0.1916 (20/20, z2=11/20)` | `r=0.0434 / rho=0.0473 (7/20, z2=1/20)` | `r=0.0319 / rho=0.0305 (10/20, z2=1/20)` |
| **`WT1_vs_WT2`** | `aa7mer` | `r=0.2398 / rho=0.1900 (20/20, z2=10/20)` | `r=0.0409 / rho=0.0407 (6/20, z2=1/20)` | `r=0.0322 / rho=0.0311 (9/20, z2=1/20)` |
| **`d1_vs_d2`** | `primary` | `r=0.3191 / rho=0.2447 (20/20, z2=20/20)` | `r=0.1341 / rho=0.1265 (14/20, z2=1/20)` | `r=0.1054 / rho=0.0953 (12/20, z2=1/20)` |
| **`d1_vs_d2`** | `aa7mer` | `r=0.3175 / rho=0.2432 (20/20, z2=19/20)` | `r=0.1352 / rho=0.1239 (13/20, z2=1/20)` | `r=0.1060 / rho=0.0941 (12/20, z2=1/20)` |
| **`Swapped_d1WT2_vs_WT1d2`** | `primary` | `r=0.4348 / rho=0.3374 (20/20, z2=20/20)` | `r=0.2320 / rho=0.2058 (19/20, z2=3/20)` | `r=0.1762 / rho=0.1580 (18/20, z2=3/20)` |
| **`Swapped_d1WT2_vs_WT1d2`** | `aa7mer` | `r=0.4320 / rho=0.3352 (20/20, z2=20/20)` | `r=0.2236 / rho=0.1991 (19/20, z2=4/20)` | `r=0.1651 / rho=0.1473 (18/20, z2=4/20)` |
| **`Batch_B1_vs_B2`** | `primary` | `r=0.3566 / rho=0.2829 (20/20, z2=17/20)` | `r=0.1267 / rho=0.1125 (13/20, z2=0/20)` | `r=0.1025 / rho=0.0868 (13/20, z2=0/20)` |
| **`Batch_B1_vs_B2`** | `aa7mer` | `r=0.3555 / rho=0.2824 (20/20, z2=17/20)` | `r=0.1285 / rho=0.1146 (13/20, z2=0/20)` | `r=0.1009 / rho=0.0858 (15/20, z2=0/20)` |
| **`Real P1 Pooled`** | `primary` | `r=0.7020 / rho=0.4818 (20/20, z2=20/20)` | `r=0.5760 / rho=0.5168 (20/20, z2=16/20)` | `r=0.5107 / rho=0.4444 (20/20, z2=17/20)` |
| **`Real P1 Pooled`** | `aa7mer` | `r=0.6958 / rho=0.4759 (20/20, z2=20/20)` | `r=0.5772 / rho=0.5212 (20/20, z2=16/20)` | `r=0.5065 / rho=0.4405 (20/20, z2=17/20)` |
| **`Real P2 B1->B2`** | `primary` | `r=0.5607 / rho=0.3539 (20/20, z2=20/20)` | `r=0.4849 / rho=0.4244 (20/20, z2=13/20)` | `r=0.4272 / rho=0.3660 (20/20, z2=14/20)` |
| **`Real P2 B1->B2`** | `aa7mer` | `r=0.5528 / rho=0.3487 (20/20, z2=20/20)` | `r=0.4937 / rho=0.4346 (20/20, z2=13/20)` | `r=0.4277 / rho=0.3665 (20/20, z2=14/20)` |
| **`Real P2 B2->B1`** | `primary` | `r=0.5789 / rho=0.3667 (20/20, z2=20/20)` | `r=0.4693 / rho=0.4044 (20/20, z2=14/20)` | `r=0.4130 / rho=0.3552 (20/20, z2=16/20)` |
| **`Real P2 B2->B1`** | `aa7mer` | `r=0.5738 / rho=0.3617 (20/20, z2=20/20)` | `r=0.4755 / rho=0.4127 (20/20, z2=15/20)` | `r=0.4124 / rho=0.3554 (20/20, z2=16/20)` |

### Table 3b: `S2` Negative Controls — `Dense21_vs_O1` Nuisance Behavior vs. `v06_vs_O1` and `v06_vs_Dense21`

| S2 Control | Subset | `Dense21_vs_O1` [95% CI] | `v06_vs_O1` [95% CI] | `v06_vs_Dense21` [95% CI] | S2 Gate (`v06_vs_Dense21 <= 0` & `v06_vs_O1` null bound) |
|---|---|---|---|---|---|
| **S2 `WT1_vs_WT2`** | `primary` | `-450.53 [-610.81, -292.38]` | `-1383.03 [-1615.68, -1154.67]` | `-932.49 [-1085.33, -785.48]` | PASS |
| **S2 `WT1_vs_WT2`** | `aa7mer` | `-417.41 [-565.34, -267.44]` | `-1304.95 [-1525.57, -1073.72]` | `-887.53 [-1027.34, -748.87]` | PASS |
| **S2 `WT1_vs_WT2`** | `full` | `-405.30 [-572.77, -243.28]` | `-1341.36 [-1582.44, -1091.17]` | `-936.07 [-1081.47, -791.03]` | PASS |
| **S2 `d1_vs_d2`** | `primary` | `+292.43 [+128.93, +445.93]` | `-55.50 [-249.95, +134.57]` | `-347.93 [-431.10, -265.68]` | PASS |
| **S2 `d1_vs_d2`** | `aa7mer` | `+291.01 [+139.82, +445.60]` | `-39.06 [-220.09, +142.05]` | `-330.07 [-414.54, -247.26]` | PASS |
| **S2 `d1_vs_d2`** | `full` | `+376.83 [+218.17, +537.44]` | `+40.40 [-143.58, +230.14]` | `-336.42 [-421.64, -253.96]` | PASS |
| **S2 `Swapped_d1WT2_vs_WT1d2`** | `primary` | `+866.48 [+629.33, +1083.66]` | `+165.61 [-114.31, +435.40]` | `-700.88 [-839.86, -563.16]` | PASS |
| **S2 `Swapped_d1WT2_vs_WT1d2`** | `aa7mer` | `+866.80 [+650.49, +1084.69]` | `+188.53 [-70.36, +443.49]` | `-678.27 [-817.41, -542.60]` | PASS |
| **S2 `Swapped_d1WT2_vs_WT1d2`** | `full` | `+952.62 [+718.43, +1186.65]` | `+251.68 [-41.41, +529.86]` | `-700.95 [-847.39, -564.10]` | PASS |

---

## 4. Physical & Logical Seal Protections Verified Pre-Unseal

1. **Sequence-only paralog audit (`ribo_v06_vault_paralog_audit.py`):** References zero `.tar` or `.wig` footprint files; computes `VAULT_FINAL` vs `DEV + VAL_DEV` homology masks strictly from SacCer3 genomic coordinates/FASTA (`sacCer3.fna.gz`, `sacCer3.gff.gz`) and `yeast_paralog_clusters.json`.
2. **One-shot execution & non-overwrite guards (`ribo_v06_vault_final_runner.py`):**
   - `--mode unseal_vault_final` requires `--confirm-audit2-preunseal-go`, forbids custom `--out-path` overrides, and refuses to run if `results/v06_vault_final_confirmatory.json` already exists on disk.
   - Asserts exact ORF counts (`6,008` nuclear; `2,806` `DEV`; `1,415` `VAL_DEV`; `1,356` `VAULT_FINAL`; `92` paralogs; `1,264` primary; `1,234` AA7) and ORF-by-ORF equality on the frozen purge masks from `vault_final_paralog_purge.json`, and records `input_sha256s` (`engine_sha256`, `runner_sha256`, `prereg_sha256`, `paralog_clusters_sha256`, `vault_purge_sha256`) in the output JSON (pinned SHA256 equality across all 11 artifacts is verified pre-unseal by `verify_audit3_preunseal.py`).
3. **Non-mutating pre-unseal verifier (`verify_audit3_preunseal.py`):** Verified `100% PASS` across SHA256s, zero-diff regression parity, in-memory `score_vault_claims(reg)` equality, positional table values (`Table 2`, `Table 3a`, `Table 3b`), `T05-S27` scoping, and `VAULT_FINAL` non-access (`vault_final_skipped == 1,465`, zero `VAULT_FINAL` tokens in `v06_vault_runner_valdev_regression.json` outside the zero-count schema field `"VAULT_FINAL_valid_single_exon": 0`, and `v06_vault_final_confirmatory.json` absent).

---

## 5. Copy-Paste Prompt for Claude Fable (`AUDIT 3 Pre-Unseal Check`)

```text
Please perform the Track 05 (WEFT-Ribo v0.6) AUDIT 3 VAULT_FINAL Pre-Unseal Check on docs/audit/HANDOFF_05_WEFT_RIBO_VAULT_PREUNSEAL.md (and verify VAULT_FINAL_PREREGISTRATION.md, ribo_v06_vault_paralog_audit.py, vault_final_paralog_purge.json, ribo_v06_vault_final_runner.py, v06_vault_runner_valdev_regression.json, verify_audit3_preunseal.py, AUDIT_STATE.md, STATUS.md, LAB_NOTEBOOK.md). Verify resolution of T05-S26–S29, zero-diff DEV->VAL_DEV regression parity, logical seal of VAULT_FINAL (1,465 nuclear ORFs / 1,356 valid ORFs untouched, v06_vault_final_confirmatory.json absent), and issue your pre-unseal GO/NO-GO verdict in docs/audit/AUDIT_LOG.md.
```

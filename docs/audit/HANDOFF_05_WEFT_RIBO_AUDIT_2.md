# Audit Handoff — Track 05 (`WEFT-Ribo`) — `AUDIT 2` (`VAL_DEV` Confirmatory Replication)

- **Track:** `05_weft_ribo` (`WEFT-Ribo` `v0.6`, [`tracks/05_weft_ribo.md`](../../tracks/05_weft_ribo.md) exploratory original brief; confirmatory scope governed by [`AUDIT_STATE.md`](../../AUDIT_STATE.md) & [`VAL_DEV_PREREGISTRATION.md`](../../workspaces/05_weft_ribo/splits/VAL_DEV_PREREGISTRATION.md))
- **Governance Stage:** **`AUDIT 2` (`VAL_DEV` Replication Verification)** following Claude Fable `AUDIT 1`, Pass 3 **`GO`** (`74b3889`, [`AUDIT_LOG.md`](AUDIT_LOG.md#L3281-L3425)) and O.J.R.'s pre-unseal `T05-S23` amendment (`a7ef4e4`, demoting `P1 MLP_3seed` to reported benchmark).
- **One-Shot Execution Provenance (`T05-S21` #7):**
  - Authorized command executed **once, unchanged**, outputting [`v06_val_dev_confirmatory.json`](../../workspaces/05_weft_ribo/results/v06_val_dev_confirmatory.json) (`759.7s`, exit `0`) and [`v06_val_dev_confirmatory_stdout.log`](../../workspaces/05_weft_ribo/results/v06_val_dev_confirmatory_stdout.log).
  - **Raw Unseal Commit (Committed & Pushed Prior to Any Analysis):** **`e197f701684cae00ea4c1b684065ac7a0d5d90c3`** (`v06_val_dev_confirmatory.json` `SHA256 = 3abd56524b16ca1b46a6b95858ac1e61082d1947be204e42db20e13d9053bd88`).
- **`VAULT_FINAL` Isolation Status (`T05-S1`):** **`VAULT_FINAL` (`75 <= h < 100`) REMAINS 100% SEALED.** Both `ribo_v06_val_dev_runner.py` (`--mode unseal_val_dev`) and `ribo_v06_val_dev_s22_null_concordance.py` verify `vault_final_skipped == 1,465` before parsing coordinates/counts, zero `VAULT_FINAL` tokens appear in any result JSON, and `"engine_sha256"` (`0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1`) matches the untouched engine byte-for-byte.
- **Deterministic Verdict:** **`CONFIRMED — VAL_DEV PASSED (READY FOR AUDIT 2 -> AUDIT 3 VAULT_FINAL PRE-UNSEAL)`** — **`32/32`** gated claims PASS jointly across BOTH `primary_multi_mapping_purged` (`1,330` ORFs) and `sensitivity_aa7mer_homology_purged` (`1,310` ORFs, `AA 7-mer >= 0.20` purged), and **`32/32`** PASS on diagnostic `sensitivity_full_unpurged` (`1,415` ORFs), with `33/33` L-BFGS fits converged (`success = True`). Under `T05-S22`, **18/18** real `S1` correlations (`O2`, `O3-EPA`, `O3-Tri2` across `pooled`, `B1->B2`, `B2->B1` on both `primary` and `aa7mer`) exceed the maximum `VAL_DEV`-scale null correlation (`Swapped_d1WT2_vs_WT1d2`).

---

## 1. Locked Code, Data & Artifact SHA256 Digests

| File (`workspaces/05_weft_ribo/`) | Role | SHA256 Digest |
|---|---|---|
| `splits/VAL_DEV_PREREGISTRATION.md` | Pre-registered protocol (`a7ef4e4` `T05-S23` amendment, untouched post-GO) | `edaf453c4993d3464ff7f6efa8b0c5d99b61aaf10be5e1a5c30c27af6af0500d` |
| `splits/yeast_paralog_clusters.json` | Sequence/annotation paralog clusters (`85` `VAL_DEV` ORFs purged) | `d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01` |
| `scripts/ribo_v02_harmonic_skat_gate.py` | **Locked engine (`engine_sha256`)** | `0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1` |
| `scripts/ribo_v06_val_dev_runner.py` | **Locked one-shot `VAL_DEV` runner (unchanged since AUDIT 1 GO)** | `c82ac13582624ca2de04655262c491b7fcf2f4cf88b003879d34c0dd60dcdd1b` |
| `scripts/ribo_v06_mlp_gpu_worker.py` | Frozen PyTorch CUDA `RTX 4070` MLP worker (`[1024, 512]`, `wd=0.001`, `ep=16`) | `c1f187451e849cff3d1aeeca38604becef4d25f2c3289b5662a7a93befcaabb2` |
| `scripts/ribo_v06_yeast_pass3.py` | Shared Pass-3 feature/L-BFGS helpers (unchanged since AUDIT 1 GO) | `90d73f11e6dabac60defbf98bd38573d86cde30f684a477a0d736ea86fafe938` |
| `scripts/ribo_v06_val_dev_s22_null_concordance.py` | `T05-S22` companion calling unchanged `eval_disjoint_gene_cell_concordance` | `721f043588ddd0b229b481e82ab253fdf0c920981083518858a3ab35d052a56a` |
| `scripts/verify_audit2_parity.py` | Deterministic `T05-S21`/`S22` scorecard & parity verifier | `d94ddbfc2b7387f777b7c9e877cdffa4016692b8a6500e46694e35f4e8c04749` |
| `results/v06_val_dev_confirmatory.json` | Raw one-shot `VAL_DEV` JSON (committed at `e197f70`) | `3abd56524b16ca1b46a6b95858ac1e61082d1947be204e42db20e13d9053bd88` |
| `results/v06_val_dev_confirmatory_stdout.log` | Raw one-shot `VAL_DEV` stdout/stderr log (committed at `e197f70`) | `8e5bc8afa077315ae0812302b7f7edd5667f014750d641aa0a0156ca02ba743e` |
| `results/v06_val_dev_s22_null_concordance.json` | `T05-S22` `VAL_DEV`-scale null concordance across 4 null contrasts (`269.6s`) | `b851de4fdb39e8868da444bcbf54cebb75449f4d1f114948e724937bc623a06c` |
| `results/v06_audit2_scorecard.json` | Deterministic gate-by-gate `T05-S21`/`S22` scorecard | `609e8b4d52aee2e66f475bdb1317b2d1057902a2e301e127bd4388d21f7207d7` |

**Cohort & Optimization Provenance (`v06_val_dev_confirmatory.json`):**
- `total_nuclear_orfs = 6,008`, `vault_final_skipped = 1,465`, `DEV_valid_single_exon = 2,806`, `VAL_DEV_valid_single_exon = 1,415` (`1,330` primary multi-mapping purged; `1,310` `AA 7-mer >= 0.20` sensitivity retained [`105` dropped including multi-mapping, `139` at `>= 0.10`]). Site-level `>= 20`-read evaluation coverage in `P1`: `954` genes (`952` paralog families) in primary, `940` genes (`939` families) in `aa7mer`.
- **QB overdispersion (`rho_hat`) & L-BFGS convergence (`33/33` `success = True`):** `P1` `rho_hat = 0.0771` (`nit`: `O1 342`, `Dense21 960`, `v06_Primary 254`, `Harm128Tri2 338`, `AdjSyn 320`, `DenseTriEPA15 291`, `v05_Full 381`); `P2 B1->B2` `rho_hat = 0.0776` (`nit 216..846`); `P2 B2->B1` `rho_hat = 0.1175` (`nit 255..982`); `S2 WT1_vs_WT2` `rho_hat = 0.0241` (`nit 265..470`); `S2 d1_vs_d2` `rho_hat = 0.0819` (`nit 217..793`); `S2 Swapped` `rho_hat = 0.0369` (`nit 216..482`).

---

## 2. Complete One-Row-Per-Gate-Per-Subset Scorecard (`T05-S21` #8)

Every ΔLL entry reports point estimate and `[2.5, 97.5]` percentile bootstrap CI across `B = 2,000` held-out evaluation paralog families (`seed = 202606`, `DEV` training families excluded). All **`32/32` gated rows** pass on BOTH `primary_multi_mapping_purged` (`PRIM`) and `sensitivity_aa7mer_homology_purged` (`AA7`), as well as diagnostic `sensitivity_full_unpurged` (`FULL`).

| Family / Split | Metric | Pre-Registered Bar (`T05-S21` / `T05-S23`) | `primary_multi_mapping_purged` (`1,330` ORFs) | `sensitivity_aa7mer_homology_purged` (`1,310` ORFs) | `sensitivity_full_unpurged` (`1,415` ORFs) | Status |
|---|---|---|---|---|---|---|
| **P1 Pooled** | `v06_vs_O1` | `ci_lo > 0.0` | `+10049.55 [+9134.15, +11006.79]` | `+9617.00 [+8750.75, +10541.39]` | `+10546.70 [+9572.38, +11559.83]` | **PASS** |
| **P1 Pooled** | `v06_vs_Dense21` | `ci_lo > 0.0` | `+1390.07 [+1222.87, +1564.07]` | `+1320.40 [+1164.60, +1486.78]` | `+1468.64 [+1304.70, +1655.19]` | **PASS** |
| **P1 Pooled** | `v06_vs_Dense21_AdjSyn` | `ci_lo > 0.0` | `+1413.51 [+1234.54, +1606.56]` | `+1341.92 [+1172.56, +1526.43]` | `+1496.44 [+1322.44, +1696.75]` | **PASS** |
| **P1 Pooled** | `v06_vs_DenseTriEPA15` | `ci_lo > 0.0` | `+345.39 [+259.05, +434.84]` | `+309.75 [+225.11, +396.32]` | `+373.05 [+284.62, +471.29]` | **PASS** |
| **P1 Pooled** | `v06_vs_v05_Full` | `ci_lo > 0.0` | `+811.98 [+668.03, +969.17]` | `+753.91 [+612.17, +902.60]` | `+866.24 [+721.30, +1040.65]` | **PASS** |
| **P1 Pooled** | `v06_vs_GBDT` | `ci_lo > 0.0` | `+1906.21 [+1667.13, +2148.16]` | `+1811.73 [+1578.05, +2054.42]` | `+1943.56 [+1698.05, +2197.66]` | **PASS** |
| **P1 Pooled** | `v06_vs_MLP_1seed` | `ci_lo > 0.0` | `+681.23 [+452.66, +911.14]` | `+650.65 [+438.65, +865.20]` | `+731.33 [+503.23, +961.22]` | **PASS** |
| **P1 Pooled** | `v06_vs_MLP_3seed` | *Reported only (`T05-S23`)* | `-253.92 [-462.45, -52.39]` | `-239.69 [-433.93, -52.83]` | `-266.15 [-481.22, -63.20]` | *Non-gated* |
| **P1 Pooled** | `Harm128Tri2_vs_Tri2` | *Secondary ablation only* | `+30.86 [+15.81, +45.16]` | `+30.12 [+15.63, +45.17]` | `+31.85 [+17.54, +46.53]` | *Non-gated* |
| **P1 Pooled** | `Harm128Tri2_vs_Dense21` | *Secondary ablation only* | `+1420.93 [+1247.78, +1596.40]` | `+1350.52 [+1190.01, +1519.36]` | `+1500.48 [+1329.02, +1691.91]` | *Non-gated* |
| **P2 `B1 -> B2`** | `v06_vs_O1` | `ci_lo > 0.0` | `+5767.95 [+5132.26, +6430.98]` | `+5490.64 [+4858.70, +6152.29]` | `+6095.34 [+5418.88, +6804.32]` | **PASS** |
| **P2 `B1 -> B2`** | `v06_vs_Dense21` | `ci_lo > 0.0` | `+924.35 [+786.11, +1074.20]` | `+875.77 [+742.74, +1022.85]` | `+986.93 [+835.15, +1147.03]` | **PASS** |
| **P2 `B1 -> B2`** | `v06_vs_Dense21_AdjSyn` | `ci_lo > 0.0` | `+975.15 [+825.90, +1141.54]` | `+925.18 [+781.81, +1089.42]` | `+1041.92 [+881.04, +1224.02]` | **PASS** |
| **P2 `B1 -> B2`** | `v06_vs_DenseTriEPA15` | `dLL > 0.0` (`T05-S21` #3) | `+200.55 [+119.58, +286.63]` | `+182.53 [+106.73, +262.90]` | `+223.10 [+134.08, +314.67]` | **PASS** |
| **P2 `B1 -> B2`** | `v06_vs_v05_Full` | `ci_lo > 0.0` | `+565.08 [+438.82, +690.55]` | `+521.07 [+403.75, +643.36]` | `+609.62 [+483.92, +740.17]` | **PASS** |
| **P2 `B1 -> B2`** | `v06_vs_GBDT` | `ci_lo > 0.0` | `+1403.51 [+1174.60, +1646.99]` | `+1355.22 [+1111.48, +1591.27]` | `+1436.11 [+1192.14, +1682.40]` | **PASS** |
| **P2 `B1 -> B2`** | `v06_vs_MLP_1seed` | *Reported only (`T05-S21`)* | `+89.41 [-101.68, +288.46]` | `+59.16 [-137.55, +253.09]` | `+127.14 [-71.33, +324.91]` | *Non-gated* |
| **P2 `B1 -> B2`** | `v06_vs_MLP_3seed` | *Reported only (`T05-S21`)* | `-240.66 [-425.67, -56.09]` | `-240.13 [-429.58, -43.15]` | `-235.82 [-420.79, -40.49]` | *Non-gated* |
| **P2 `B1 -> B2`** | `Harm128Tri2_vs_Tri2` | *Secondary ablation only* | `+28.99 [+14.03, +45.71]` | `+30.09 [+14.52, +45.76]` | `+29.53 [+13.90, +46.16]` | *Non-gated* |
| **P2 `B2 -> B1`** | `v06_vs_O1` | `ci_lo > 0.0` | `+4548.59 [+4108.29, +5015.26]` | `+4361.19 [+3923.29, +4815.76]` | `+4753.37 [+4274.57, +5253.53]` | **PASS** |
| **P2 `B2 -> B1`** | `v06_vs_Dense21` | `ci_lo > 0.0` | `+584.79 [+494.55, +679.45]` | `+558.01 [+469.71, +650.25]` | `+608.53 [+513.67, +708.12]` | **PASS** |
| **P2 `B2 -> B1`** | `v06_vs_Dense21_AdjSyn` | `ci_lo > 0.0` | `+605.16 [+509.24, +701.10]` | `+578.38 [+484.34, +679.00]` | `+631.13 [+527.00, +735.07]` | **PASS** |
| **P2 `B2 -> B1`** | `v06_vs_DenseTriEPA15` | `ci_lo > 0.0` | `+204.34 [+141.72, +267.83]` | `+188.37 [+125.94, +253.63]` | `+217.42 [+152.24, +288.37]` | **PASS** |
| **P2 `B2 -> B1`** | `v06_vs_v05_Full` | `ci_lo > 0.0` | `+471.62 [+367.80, +578.59]` | `+444.12 [+344.97, +548.37]` | `+500.72 [+393.90, +609.25]` | **PASS** |
| **P2 `B2 -> B1`** | `v06_vs_GBDT` | `ci_lo > 0.0` | `+1312.30 [+1135.52, +1505.12]` | `+1253.58 [+1070.58, +1447.13]` | `+1349.04 [+1158.32, +1553.08]` | **PASS** |
| **P2 `B2 -> B1`** | `v06_vs_MLP_1seed` | `ci_lo > 0.0` | `+1171.42 [+971.77, +1379.56]` | `+1150.77 [+950.01, +1361.67]` | `+1221.09 [+1009.21, +1429.65]` | **PASS** |
| **P2 `B2 -> B1`** | `v06_vs_MLP_3seed` | *Reported only (`T05-S21`)* | `+872.80 [+689.06, +1061.90]` | `+864.01 [+678.61, +1056.99]` | `+902.51 [+704.85, +1094.08]` | *Non-gated* |
| **P2 `B2 -> B1`** | `Harm128Tri2_vs_Tri2` | *Secondary ablation only* | `+25.29 [+10.24, +40.01]` | `+23.82 [+10.25, +38.05]` | `+24.47 [+10.38, +39.31]` | *Non-gated* |
| **S1 Pooled** | `order2_all21_post_o1` | `r>=0.45; sign>=18/20; z2>=18/20` | `r=0.7020, 20/20, z2=20/20` *(max null 0.4348)* | `r=0.6958, 20/20, z2=20/20` *(max null 0.4320)* | `r=0.7093, 20/20, z2=20/20` | **PASS** *(>null)* |
| **S1 Pooled** | `order3_epa_only_post_uncapped_o2` | `r>=0.35; sign>=13/20` | `r=0.5760, 20/20, z2=16/20` *(max null 0.2320)* | `r=0.5772, 20/20, z2=16/20` *(max null 0.2236)* | `r=0.5766, 20/20, z2=16/20` | **PASS** *(>null)* |
| **S1 Pooled** | `order3_tri2_post_uncapped_o2` | `r>=0.35; sign>=13/20` | `r=0.5107, 20/20, z2=17/20` *(max null 0.1762)* | `r=0.5065, 20/20, z2=17/20` *(max null 0.1651)* | `r=0.5119, 20/20, z2=17/20` | **PASS** *(>null)* |
| **S1 `B1 -> B2`** | `order2_all21_post_o1` | `r>=0.35; sign>=18/20; z2>=18/20` | `r=0.5607, 20/20, z2=20/20` *(max null 0.4348)* | `r=0.5528, 20/20, z2=20/20` *(max null 0.4320)* | `r=0.5684, 20/20, z2=20/20` | **PASS** *(>null)* |
| **S1 `B1 -> B2`** | `order3_epa_only_post_uncapped_o2` | `r>=0.25; sign>=13/20` | `r=0.4849, 20/20, z2=13/20` *(max null 0.2320)* | `r=0.4937, 20/20, z2=13/20` *(max null 0.2236)* | `r=0.4880, 20/20, z2=13/20` | **PASS** *(>null)* |
| **S1 `B1 -> B2`** | `order3_tri2_post_uncapped_o2` | `r>=0.25; sign>=13/20` | `r=0.4272, 20/20, z2=14/20` *(max null 0.1762)* | `r=0.4277, 20/20, z2=14/20` *(max null 0.1651)* | `r=0.4334, 20/20, z2=14/20` | **PASS** *(>null)* |
| **S1 `B2 -> B1`** | `order2_all21_post_o1` | `r>=0.35; sign>=18/20; z2>=18/20` | `r=0.5789, 20/20, z2=20/20` *(max null 0.4348)* | `r=0.5738, 20/20, z2=20/20` *(max null 0.4320)* | `r=0.5842, 20/20, z2=20/20` | **PASS** *(>null)* |
| **S1 `B2 -> B1`** | `order3_epa_only_post_uncapped_o2` | `r>=0.25; sign>=13/20` | `r=0.4693, 20/20, z2=14/20` *(max null 0.2320)* | `r=0.4755, 20/20, z2=15/20` *(max null 0.2236)* | `r=0.4667, 20/20, z2=15/20` | **PASS** *(>null)* |
| **S1 `B2 -> B1`** | `order3_tri2_post_uncapped_o2` | `r>=0.25; sign>=13/20` | `r=0.4130, 20/20, z2=16/20` *(max null 0.1762)* | `r=0.4124, 20/20, z2=16/20` *(max null 0.1651)* | `r=0.4098, 20/20, z2=16/20` | **PASS** *(>null)* |
| **S2 `WT1_vs_WT2`** | `v06_vs_O1` & `v06_vs_Dense21` | `O1 ci_pos==False; v06_D21<=0.0` | `O1=-1383.03; D21=-932.49 [-1085.33, -785.48]` | `O1=-1304.95; D21=-887.53 [-1027.34, -748.87]` | `O1=-1341.36; D21=-936.07` | **PASS** |
| **S2 `d1_vs_d2`** | `v06_vs_O1` & `v06_vs_Dense21` | `O1 ci_pos==False or <0.1*P1; v06_D21<=0` | `O1=-55.50; D21=-347.93 [-431.10, -265.68]` | `O1=-39.06; D21=-330.07 [-414.54, -247.26]` | `O1=+40.40; D21=-336.42` | **PASS** |
| **S2 `Swapped`** | `v06_vs_O1` & `v06_vs_Dense21` | `D21<=0.0; O1 < 0.25*P1` | `O1=+165.61 (1.6%); D21=-700.88 [-839.86, -563.16]` | `O1=+188.53 (2.0%); D21=-678.27 [-817.41, -542.60]` | `O1=+251.68; D21=-700.95` | **PASS** |

**Additional Ancillary Baselines (`v06_val_dev_confirmatory.json`, primary subset):**
- `P1`: `Dense21_vs_O1 = +8659.48 [+7874.21, +9509.01]`; `DenseTriEPA15_vs_Dense21 = +1044.68 [+908.92, +1176.01]`; `MLP_3seed_vs_O1 = +10303.47 [+9353.34, +11322.64]`; `GBDT_vs_O1 = +8143.34 [+7389.70, +8926.33]`.
- `P2 B1 -> B2`: `Dense21_vs_O1 = +4843.60`; `DenseTriEPA15_vs_Dense21 = +723.80`; `MLP_3seed_vs_O1 = +6008.61`; `GBDT_vs_O1 = +4364.44`.
- `P2 B2 -> B1`: `Dense21_vs_O1 = +3963.80`; `DenseTriEPA15_vs_Dense21 = +380.46`; `MLP_3seed_vs_O1 = +3675.79`; `GBDT_vs_O1 = +3236.29`.

---

## 3. `T05-S22` Null-Concordance Reference at `DEV -> VAL_DEV` Scale (`v06_val_dev_s22_null_concordance.json`)

Executed via unchanged `eval_disjoint_gene_cell_concordance` across all 4 null / library-level contrasts at `DEV -> VAL_DEV` pooled scale (read thresholds `10, 10, 20, 20`):

| Null / Library Contrast | Subset | `order2_all21_post_o1` `r` (sign / `z>=2`) | `order3_epa_only_post_uncapped_o2` `r` (sign / `z>=2`) | `order3_tri2_post_uncapped_o2` `r` (sign / `z>=2`) |
|---|---|---|---|---|
| **`WT1_vs_WT2`** (`min_reads=10`) | `primary` | `0.2425` (`20/20`, `11/20`) | `0.0434` (`7/20`, `1/20`) | `0.0319` (`10/20`, `1/20`) |
| **`WT1_vs_WT2`** (`min_reads=10`) | `aa7mer` | `0.2398` (`20/20`, `10/20`) | `0.0409` (`6/20`, `1/20`) | `0.0322` (`9/20`, `1/20`) |
| **`d1_vs_d2`** (`min_reads=10`) | `primary` | `0.3191` (`20/20`, `20/20`) | `0.1341` (`14/20`, `1/20`) | `0.1054` (`12/20`, `1/20`) |
| **`d1_vs_d2`** (`min_reads=10`) | `aa7mer` | `0.3175` (`20/20`, `19/20`) | `0.1352` (`13/20`, `1/20`) | `0.1060` (`12/20`, `1/20`) |
| **`Swapped_d1WT2_vs_WT1d2`** (`min_reads=20`) | `primary` | `0.4348` (`20/20`, `20/20`) | `0.2320` (`19/20`, `3/20`) | `0.1762` (`18/20`, `3/20`) |
| **`Swapped_d1WT2_vs_WT1d2`** (`min_reads=20`) | `aa7mer` | `0.4320` (`20/20`, `20/20`) | `0.2236` (`19/20`, `4/20`) | `0.1651` (`18/20`, `4/20`) |
| **`Batch_B1_vs_B2`** (`min_reads=20`) | `primary` | `0.3566` (`20/20`, `17/20`) | `0.1267` (`13/20`, `0/20`) | `0.1025` (`13/20`, `0/20`) |
| **`Batch_B1_vs_B2`** (`min_reads=20`) | `aa7mer` | `0.3555` (`20/20`, `17/20`) | `0.1285` (`13/20`, `0/20`) | `0.1009` (`15/20`, `0/20`) |
| **Real `S1` Range (`pooled` / `B1->B2` / `B2->B1`)** | `primary` | **`0.7020` / `0.5607` / `0.5789`** (`+0.1259..+0.2672 > max null`) | **`0.5760` / `0.4849` / `0.4693`** (`+0.2373..+0.3440 > max null`) | **`0.5107` / `0.4272` / `0.4130`** (`+0.2368..+0.3345 > max null`) |
| **Real `S1` Range (`pooled` / `B1->B2` / `B2->B1`)** | `aa7mer` | **`0.6958` / `0.5528` / `0.5738`** (`+0.1208..+0.2638 > max null`) | **`0.5772` / `0.4937` / `0.4755`** (`+0.2519..+0.3536 > max null`) | **`0.5065` / `0.4277` / `0.4124`** (`+0.2473..+0.3414 > max null`) |

Every single one of the **18/18** real `S1` correlations (all 3 statistics × all 3 splits on both `primary` and `aa7mer`, and likewise `9/9` on `full_unpurged`) exceeds every `VAL_DEV`-scale null correlation (`max_null_contrast = Swapped_d1WT2_vs_WT1d2`) by at least `+0.1208` (`O2`) and `+0.2368` (`O3`). Per `T05-S22`, each statistic qualifies as evidence of out-of-sample replication distinct from library-level structure.

---

## 4. Methodological Wording & Context Disclosures (`T05-S23`–`T05-S25`)

- **Neural Comparator Parity (`T05-S23`):** `v0.6_Primary` (`Dense21_Plus_Tri2_min1`) **does not beat** the frozen 3-seed GPU MLP on `P1` pooled (`-253.92 [-462.45, -52.39]` primary, `-239.69 [-433.93, -52.83]` AA7) or `P2 B1->B2` (`-240.66 [-425.67, -56.09]` primary, `-240.13 [-429.58, -43.15]` AA7). On `P2 B2->B1` (`+872.80 [+689.06, +1,061.90]`), the frozen MLP itself falls below `Dense21` (`3,675.79` vs `3,963.80`), and the gated `MLP_1seed` contrasts (`+681.23` `P1`, `+1,171.42` `B2->B1`) compare against a 1-seed model with high seed variance; per `T05-S23`, neither is presented as evidence of method superiority over the MLP. Rather, `v0.6_Primary` trails the 3-seed MLP on `VAL_DEV` pooled and `B1->B2` while providing convex linear ridge fits and explicit tripeptide attribution.
- **Role of Cross-Batch `P2` vs Negative Controls `S2` (`T05-S24`):** Cross-batch `P2` (train on `B1`, evaluate on unseen `VAL_DEV` genes in `B2`, and vice versa: `v06_vs_Dense21 = +924.35` and `+584.79`; `v06_vs_DenseTriEPA15 = +200.55` and `+204.34`) is the primary design isolating treatment biology from library-specific drift. Negative controls `S2` (`v06_vs_Dense21 = -932.49`, `-347.93`, `-700.88` on primary) exclude any transferable Order-3 library artefact larger than the `~348–932` ΔLL overfitting cost of fitting `~15,300` tripeptide parameters on a null contrast; they do not imply zero Order-3 library heterogeneity.
- **Pre-Freeze Selection & Reporting Details (`T05-S25`):** Frozen GBDT (`depth=8, l2=12800.0, n_rounds=19`) and MLP (`[1024, 512], wd=0.001, ep=16`) settings were fold-0 configurations from Pass 3 (`MLP` widths across CV spans `[512,256]` in `B1->B2` fold 2 up to `[2048,1024]`), whereas `Dense21` (`200.0`) and `Tri2_min1` (`50.0`) ridge penalties were exact CV modes across all 15 `Part A`/`D.1` folds (and `DenseTriEPA15` `25.0` was the CV mode on `Part A` and `B2->B1`; `B1->B2` chose `50.0`). The `v0.6_Primary` double-triad parameterization was chosen among six scratch fold-0 O3 candidates (`diag_fold0_o3_vs_mlp.json`, now logged in `LAB_NOTEBOOK.md`), where comparing `DenseTriEPA15` (`+397.12` vs `Dense21` on fold 0) to `TriEPA_min1` (`+425.89`, `~+29` from lowering `min_cell_n 15 -> 1`) and `Tri2_min1` (`+541.73`, `~+116` from adding `(-3,-2,-1)`) separated the two effects; on `VAL_DEV`, the combined `v0.6_Primary - DenseTriEPA15` contrast replicates at `+345.39` (`[+259.05, +434.84]`, `P1`), `+200.55` (`B1->B2`), and `+204.34` (`B2->B1`).

---

## 5. Copy-Paste Prompt for Claude Fable (`AUDIT 2` & `AUDIT 3 VAULT_FINAL` Readiness Check)

```text
Perform AUDIT 2 (VAL_DEV Replication Verification, read-only) on Track 05 (`WEFT-Ribo` v0.6) in `~/code/weft-hillclimb`.
Read `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_2.md`, `workspaces/05_weft_ribo/splits/VAL_DEV_PREREGISTRATION.md`, `AUDIT_STATE.md` (Track 05 row), and `workspaces/05_weft_ribo/scripts/{ribo_v06_val_dev_runner.py,ribo_v06_val_dev_s22_null_concordance.py,verify_audit2_parity.py}` against `workspaces/05_weft_ribo/results/{v06_val_dev_confirmatory.json,v06_val_dev_confirmatory_stdout.log,v06_val_dev_s22_null_concordance.json,v06_audit2_scorecard.json}`.
Verify: (1) raw unseal commit `e197f70` preceded any analysis, `ribo_v06_val_dev_runner.py` (`c82ac135...`) and `VAL_DEV_PREREGISTRATION.md` (`edaf453c...`) match pre-unseal digests, `engine_sha256` (`0987c5dc...`) matches across all JSONs, and `verify_audit2_parity.py` passes cleanly, (2) `VAULT_FINAL` (`1,465` nuclear ORFs) remains 100% sealed with zero access, (3) all 32/32 gated `T05-S21` claims pass jointly on both `primary_multi_mapping_purged` (`1,330` ORFs) and `sensitivity_aa7mer_homology_purged` (`AA 7-mer >= 0.20`), (4) `T05-S22` null concordance holds (`18/18` real S1 `r > max_null_r`), and wording complies with `T05-S23`–`T05-S25`, and (5) confirm readiness to prepare `VAULT_FINAL` pre-unseal check (`AUDIT 3`).
```

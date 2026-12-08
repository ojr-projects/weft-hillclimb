# Track 05 (`WEFT-Ribo` `v0.6`) — `AUDIT 3` (`VAULT_FINAL`) Confirmatory Handoff

- **Verdict:** **`AUDIT 3 PASSED — 30/30 PRIMARY GATED CLAIMS CONFIRMED JOINTLY ON `VAULT_FINAL`** (`AUDIT_LOG.md` L4140–L4274, `T05-S33`–`T05-S35`; `primary_multi_mapping_purged` `1,264` ORFs & `sensitivity_aa7mer_homology_purged` `1,234` ORFs, plus `30/30` on `sensitivity_full_unpurged` `1,356` ORFs; **`33/33` L-BFGS fits converged with `success = True`**; **`3/3` secondary non-gating `Harm128Tri2_vs_Tri2` ablation rows PASS**; **`v0.6` trails `MLP_3seed` in the pooled design by `-500.97 [-703.41, -312.76]` (`aa7mer`: `-473.89 [-663.70, -286.28]`), and is indistinguishable across batches (`+118.56 [-60.68, +300.62]` `B1->B2`, `+52.61 [-115.67, +217.11]` `B2->B1`)**; note under `T05-S30` #4 that cross-batch `S1` `order2_all21_post_o1` passes Pearson while its Spearman `rho` falls below `Swapped` max-null on all subsets [`0.3613`/`0.3673` vs `0.3708` prim, `0.3583`/`0.3631` vs `0.3657` AA7, `0.3669`/`0.3723` vs `0.3812` full], whereas Order-2 Pooled and all Order-3 cells exceed both Pearson and Spearman nulls; prior `VAL_DEV` replication passed `32/32` gated claims noting that `P1 Pooled v06_vs_MLP_3seed` was **demoted** pre-unseal by O.J.R. under `T05-S23` and would have failed at `-253.92 [-462.45, -52.39]` vs the `-43.30` equivalence margin).
- **Important `S1` Spearman Disclosure (`T05-S30` #4):** All `9/9` `S1` gates pass on the pre-registered Pearson `real_r > max_null_r` rule (`0.4465–0.7170` vs `0.2009–0.4735` max null on gated `primary` + `aa7mer`; `0.4465–0.7258` vs `0.2009–0.4829` across all 3 subsets). Order-2 Pooled (`rho = 0.4843` vs `0.3708` prim; `0.4793` vs `0.3657` AA7; `0.4921` vs `0.3812` full) and all 6 Order-3 comparisons (`O3-EPA` & `O3-Tri2`, Pooled & cross-batch `rho = 0.3819–0.6033` vs `0.1744–0.2277` max null on gated `primary` + `aa7mer`; `0.3819–0.6055` vs `0.1744–0.2282` across all 3 subsets) also exceed their in-run maximum Spearman nulls cleanly; however, **cross-batch Order-2 (`order2_all21_post_o1` `B1 -> B2` & `B2 -> B1`) does NOT exceed the in-run `Swapped_d1WT2_vs_WT1d2` maximum null Spearman `rho`** on any subset (`B1 -> B2`: `0.3613` vs `0.3708` primary, `0.3583` vs `0.3657` AA7, `0.3669` vs `0.3812` full; `B2 -> B1`: `0.3673` vs `0.3708` primary, `0.3631` vs `0.3657` AA7, `0.3723` vs `0.3812` full).
- **One-Shot Provenance & Pre-Analysis Raw Commit (`T05-S30` #2):** Executed [`ribo_v06_vault_final_runner.py`](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-hillclimb/workspaces/05_weft_ribo/scripts/ribo_v06_vault_final_runner.py) `--mode unseal_vault_final --confirm-audit2-preunseal-go` **once**, unchanged from pre-unseal commit `58bd9a4` (`elapsed_sec = 1511.7s`, exit `0`), and committed + pushed raw [`v06_vault_final_confirmatory.json`](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-hillclimb/workspaces/05_weft_ribo/results/v06_vault_final_confirmatory.json) and [`v06_vault_final_confirmatory_stdout.log`](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-hillclimb/workspaces/05_weft_ribo/results/v06_vault_final_confirmatory_stdout.log) at **`VAULT_RAW_COMMIT = 350e7b1088f67cc9f856004d3a1321ddc2f123bb`** BEFORE running any analysis script.
- **Finality (`T05-S30` #6):** No held-out split remains beyond `VAULT_FINAL`. Zero post-unseal threshold, subset, metric, seed, or model changes have been made; all non-gated neural contrasts (`MLP_1seed`, `MLP_3seed`) and exploratory comparisons are reported strictly transparently as pre-registered.

---

## 1. Provenance, Digest Verification (`T05-S30` #1) & Cohort Counts

All five `input_sha256s` logged inside [`v06_vault_final_confirmatory.json`](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/weft-hillclimb/workspaces/05_weft_ribo/results/v06_vault_final_confirmatory.json) match the locked pre-unseal digests (`AUDIT_LOG.md` L4033–L4045) bit-for-bit. *(Per `T05-S31` #1: the runner logs `input_sha256s` in the output JSON without asserting digests at runtime; exact pre-vs-post digest equality across all 5 inputs and 14 pinned files is verified externally by `verify_audit3_confirmatory.py`.)*

| Artifact (relative to `workspaces/05_weft_ribo/`) | Role / `input_sha256s` Key | SHA256 (verified on disk + logged in JSON) |
|---|---|---|
| `splits/VAULT_FINAL_PREREGISTRATION.md` | Pre-registration (`prereg_sha256`, matched in JSON) | `cc4960ac6efdb9f297efae9c050d852a89cbc9e6a463f28f38fe53d468d44211` |
| `scripts/ribo_v06_vault_final_runner.py` | Frozen runner (`runner_sha256`, matched in JSON) | `fdc3947ef626aa577b916968716cb2c4eb76a318607445f981bbe2b9c31ae55e` |
| `splits/vault_final_paralog_purge.json` | Paralog purge (`vault_purge_sha256`, matched in JSON) | `48b4ef3f1003127887cc755279d05897436d900872eab1c84494b6ba31f440e1` |
| `splits/yeast_paralog_clusters.json` | Paralog map (`paralog_clusters_sha256`, matched in JSON) | `d09f74993d16487feb4c35d33b9145c86b638aadd8fde53f6dd2be83634ffb01` |
| `scripts/ribo_v02_harmonic_skat_gate.py` | Model engine (`engine_sha256`, matched in JSON) | `0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1` |
| `scripts/ribo_v06_vault_paralog_audit.py` | Sequence-only purge generator (`49cc452d...`) | `49cc452dd17582d8517a5f8228ecab04cc68ae0683dbd7e132be5735a2586622` |
| `scripts/ribo_v06_val_dev_runner.py` | Frozen `AUDIT 2` runner & evaluation helpers | `c82ac13582624ca2de04655262c491b7fcf2f4cf88b003879d34c0dd60dcdd1b` |
| `scripts/ribo_v06_mlp_gpu_worker.py` | Frozen PyTorch GPU MLP worker (`PINNED_SEEDS=[101,202,303]`) | `c1f187451e849cff3d1aeeca38604becef4d25f2c3289b5662a7a93befcaabb2` |
| `scripts/ribo_v06_yeast_pass3.py` | Frozen `PASS 3` `DEV` confirmatory baseline | `90d73f11e6dabac60defbf98bd38573d86cde30f684a477a0d736ea86fafe938` |
| `scripts/verify_audit3_preunseal.py` | Frozen pre-unseal verifier (`140/140 PASS`) | `67d22bee0d338492305a2ad7e2a00f3a506fb32194b89cdcd55033c0e2b47137` |
| `results/v06_vault_runner_valdev_regression.json` | Frozen `dev_val_regression` parity output | `93bf68c627c988d19970ebff018ffb239f067e235c978ce7dbf90cda6191a49c` |
| `results/v06_vault_final_confirmatory.json` | Raw one-shot `VAULT_FINAL` JSON (`350e7b1`) | `3228c5ab36cd0cac4f943e084b7a152c71256a2619bcb87dc2c26b0c8209e388` |
| `results/v06_vault_final_confirmatory_stdout.log` | Raw one-shot stdout+stderr log (`350e7b1`) | `56d4f770c8b3a36042c0455fa537da4bee21a579ae58562e28b86dec46f42bb1` |
| `scripts/verify_audit3_confirmatory.py` | Non-mutating `AUDIT 3` confirmatory verifier | `2c961c05866bf2df4a5dbc79453335ddcc2b83667e3c875ad3076b03815d6f8a` |

- **Observed `VAULT_FINAL` Counts (`orf_counts` / `subset_counts`):** `total_nuclear_orfs = 6,008`, `vault_final_skipped = 0`, training set **`DEV + VAL_DEV` = `4,221`** (`2,806` + `1,415`) ORFs, evaluation total **`VAULT_FINAL_valid_single_exon` = `1,356`** ORFs (`1,465` nuclear ORFs in hash range `75 <= h < 100`), **`92`** sequence-only paralogs purged -> **`1,264`** `primary_multi_mapping_purged` ORFs retained -> **`1,234`** `sensitivity_aa7mer_homology_purged` ORFs retained (`122` dropped at >= 0.20 aa 7-mer min-containment including multi-mapping; `157` dropped at >= 0.10).
- **L-BFGS Convergence (`T05-S30` #5):** **`33 / 33` fits converged** (`success = True`, `0` failed fits across all primary, ablation, batch, and negative-control fits).

---

## 2. Explicit Scope, Scientific Positioning & Pre-Unseal Steer Compliance (`T05-S27`, `T05-S30`–`T05-S32`)

- **Model Framing, Order-3 vs. Order-2 Strength & Scope (`T05-S27`, `T05-S31` #3, `T05-S33`–`T05-S35`):**
  - **Interpretable additive decomposition vs. neural baselines (`T05-S33`):** `WEFT-Ribo` (`v0.6`) is an **interpretable** additive log-ratio decomposition into codon (`O1`), amino-acid-pair (`Dense21`), and contiguous double-triad (`Tri2_min1`: positions `(-2,-1,0)` and `(-3,-2,-1)`) terms that beats every structured comparator (`O1`, `Dense21`, `Dense21+AdjSyn`, `DenseTriEPA15`, `v0.5_Full`) and the `GBDT` in Pooled and both cross-batch splits (`ci_lo > 0`). A small 3-seed neural ensemble (`MLP_3seed`, ungated per `T05-S26` #4) predicts held-out footprints better when both batches are pooled (`v0.6 - MLP_3seed = -500.97 [-703.41, -312.76]` primary, `-473.89 [-663.70, -286.28]` AA7), and is indistinguishable across batches (`+118.56 [-60.68, +300.62]` `B1->B2` and `+52.61 [-115.67, +217.11]` `B2->B1`); `v0.6 - MLP_1seed` differences (`+210.31 [+20.76, +385.32]`, `+337.05 [+129.06, +556.33]`, `+184.56 [+16.36, +351.02]`) compare against one seed of a model whose 3-seed ensemble is `~711` nats higher in Pooled and are reported as numbers without gating.
  - **Order-3 vs. Order-2 strength (`T05-S34`):** **Order-3** is confirmed without qualification: held-out likelihood gain over all pairs in all three designs (`+288.59`, `+162.94`, `+191.73` vs `DenseTriEPA15`), no transferable gain on any control (`v0.6 - Dense21 <= -362.97`, CIs strictly `< 0`), and cell concordance far above every null on both Pearson and Spearman. **Order-2** (`Dense21 - O1 = +8,549.19` pooled, `+4,747.86` `B1->B2`, `+3,987.85` `B2->B1`) is qualified: non-treatment contrasts carry transferable Order-2 gain of `6.5%` (`d1 vs d2`) and `16.7%` (`Swapped`) of the pooled figure (noting `d1 vs d2` `v0.6 - O1 = +194.12 [+14.24, +376.54]` passed via the `< 10%` clause at `1.95%`), and cross-batch Order-2 cell concordance falls below the `Swapped` null by rank (`rho = 0.3613` & `0.3673` vs `0.3708` max null).
  - **Confirmed scope & downstream boundaries (`T05-S35`):** Confirmation applies strictly to yeast `GSE89704` (`eIF5Ad` vs `WT`; *E. coli* cohorts, cross-kingdom transfer, and Amari `2x2` claims remain outside scope). `Harm128Tri2_vs_Tri2` (`+24.21`, `+18.08`, `+28.24` primary) is a small replicated secondary finding that does not replace `v0.6_Primary`, and nothing run after `VAULT_RAW_COMMIT = 350e7b1` is confirmatory.
- **Training-Size & Comparator Scaling Note (`T05-S32` #1, #3):** All ridge penalties (`O1=40.0`, `Dense21=200.0`, `DenseTriEPA15=25.0`, `Tri2_min1=50.0`, `Harm128=128000.0`) and comparator settings were tuned on `DEV` 5-fold training splits of `~2,250` ORFs and applied unchanged at `1.9x` that training size (`4,221` combined `DEV + VAL_DEV` ORFs); in particular, the `GBDT` gate compares against the frozen fold-0 `19`-round configuration (`max_depth=8, l2=12800.0`) run unchanged at `4,221` ORFs. Because `VAULT_FINAL` trains on a different, larger dataset (`4,221` vs `2,806` ORFs), it tests whether the pre-registered claims replicate rather than expecting identical point values.
- **S1 Decision Rule Choice & Timing (`T05-S32` #2 & `T05-S30` #4):** Pearson `r` was selected as the `S1` gating metric after `VAL_DEV` revealed tight cross-batch Order-2 Spearman margins (`0.014–0.030` vs `0.12–0.14` Pearson) and was locked prior to `VAULT_FINAL` unseal (`T05-S26` #3). As noted in the header, `VAULT_FINAL` Order-2 Pooled and Order-3 (`O3-EPA` & `O3-Tri2`) clear **both** Pearson and Spearman maximum nulls by wide margins in Pooled and cross-batch, whereas cross-batch Order-2 (`B1 -> B2` & `B2 -> B1`) passes Pearson (Primary: `0.5719` & `0.5961` vs `0.4735` null) while falling `-0.0026` to `-0.0143` below `Swapped` max-null Spearman `rho`.
- **O.J.R. Governance Record Note (`T05-S32` #4):** O.J.R.'s authorizations for the `T05-S23` `MLP_3seed` pre-unseal demotion (`[S23 pre-unseal MLP_3seed demotion — O.J.R.]`) and the `DEV + VAL_DEV` (`4,221` ORFs) training split were recorded in builder commits and workspace tracking documents.

---

## 3. Complete `VAULT_FINAL` Confirmatory Results (`score_vault_claims == scorecard`, Exact Match)

### Table 2: Complete `VAULT_FINAL` Scorecard (`30/30` Primary Gated PASS — noting cross-batch `S1 O2` Spearman `<` max null while Pearson passes, `6` Ungated `MLP` Rows, `3/3` Secondary `Harm128` PASS)

| Family & Split | Metric | Tier / Gate | Primary (`1,264` ORFs) | AA-7mer (`1,234` ORFs) | Full (`1,356` ORFs) | Status |
|---|---|---|---|---|---|---|
| **P1 Pooled** | `v06_vs_O1` | Primary (Gated) | `+9978.67 [+9012.35, +11092.51]` | `+9477.23 [+8489.10, +10584.85]` | `+10552.01 [+9504.36, +11676.63]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_Dense21` | Primary (Gated) | `+1429.47 [+1266.26, +1607.11]` | `+1348.82 [+1186.61, +1508.55]` | `+1507.76 [+1341.03, +1688.08]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_Dense21_AdjSyn` | Primary (Gated) | `+1395.90 [+1232.16, +1571.54]` | `+1317.62 [+1156.81, +1475.06]` | `+1467.72 [+1299.20, +1648.48]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_DenseTriEPA15` | Primary (Gated) | `+288.59 [+206.19, +368.11]` | `+281.77 [+200.55, +361.51]` | `+305.68 [+227.12, +386.45]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_v05_Full` | Primary (Gated) | `+713.59 [+592.11, +836.94]` | `+679.51 [+563.03, +801.72]` | `+748.83 [+628.06, +876.78]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_GBDT` | Primary (Gated) | `+1322.01 [+1117.07, +1525.12]` | `+1279.85 [+1077.25, +1484.23]` | `+1356.52 [+1146.30, +1587.43]` | PASS (Prim & AA7) |
| **P1 Pooled** | `v06_vs_MLP_1seed` | Ungated (Reported, `T05-S26`) | `+210.31 [+20.76, +385.32]` | `+191.27 [+8.17, +367.07]` | `+217.11 [+29.91, +400.45]` | Ungated (Reported) |
| **P1 Pooled** | `v06_vs_MLP_3seed` | Ungated (Reported, `T05-S26`) | `-500.97 [-703.41, -312.76]` | `-473.89 [-663.70, -286.28]` | `-524.57 [-720.89, -334.80]` | Ungated (`MLP_3seed` leads) |
| **P2 `B1 -> B2`** | `v06_vs_O1` | Primary (Gated) | `+5655.78 [+4961.81, +6459.14]` | `+5361.18 [+4673.87, +6146.58]` | `+6017.05 [+5270.50, +6828.25]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_Dense21` | Primary (Gated) | `+907.92 [+762.63, +1059.71]` | `+865.49 [+734.30, +1013.98]` | `+968.55 [+818.40, +1129.69]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_Dense21_AdjSyn` | Primary (Gated) | `+909.72 [+765.08, +1059.82]` | `+874.55 [+739.02, +1025.00]` | `+966.50 [+817.36, +1127.67]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_DenseTriEPA15` | Primary (Gated) | `+162.94 [+88.01, +240.48]` | `+173.74 [+97.48, +247.39]` | `+175.75 [+99.77, +253.40]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_v05_Full` | Primary (Gated) | `+499.09 [+386.77, +617.89]` | `+491.45 [+377.47, +612.50]` | `+522.67 [+402.63, +650.29]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_GBDT` | Primary (Gated) | `+1090.86 [+849.06, +1341.48]` | `+1061.17 [+832.60, +1319.01]` | `+1154.06 [+909.18, +1424.90]` | PASS (Prim & AA7) |
| **P2 `B1 -> B2`** | `v06_vs_MLP_1seed` | Ungated (Reported, `T05-S26`) | `+337.05 [+129.06, +556.33]` | `+317.78 [+115.98, +520.96]` | `+334.48 [+118.37, +560.46]` | Ungated (Reported) |
| **P2 `B1 -> B2`** | `v06_vs_MLP_3seed` | Ungated (Reported, `T05-S26`) | `+118.56 [-60.68, +300.62]` | `+117.23 [-61.03, +292.99]` | `+100.13 [-94.34, +289.35]` | Ungated (CI straddles 0) |
| **P2 `B2 -> B1`** | `v06_vs_O1` | Primary (Gated) | `+4664.51 [+4191.76, +5213.37]` | `+4415.80 [+3916.34, +4954.49]` | `+4909.32 [+4385.82, +5472.61]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_Dense21` | Primary (Gated) | `+676.66 [+575.13, +790.59]` | `+636.29 [+535.98, +743.94]` | `+692.70 [+580.81, +804.60]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_Dense21_AdjSyn` | Primary (Gated) | `+699.44 [+589.02, +820.37]` | `+655.89 [+546.90, +772.28]` | `+718.31 [+600.90, +838.84]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_DenseTriEPA15` | Primary (Gated) | `+191.73 [+129.49, +255.73]` | `+184.82 [+121.80, +251.43]` | `+193.94 [+127.11, +262.64]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_v05_Full` | Primary (Gated) | `+414.45 [+309.31, +516.34]` | `+394.51 [+298.76, +499.91]` | `+421.62 [+314.22, +532.21]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_GBDT` | Primary (Gated) | `+1213.67 [+1043.99, +1401.60]` | `+1160.03 [+990.23, +1341.69]` | `+1259.44 [+1076.77, +1451.03]` | PASS (Prim & AA7) |
| **P2 `B2 -> B1`** | `v06_vs_MLP_1seed` | Ungated (Reported, `T05-S26`) | `+184.56 [+16.36, +351.02]` | `+171.40 [+13.13, +335.64]` | `+213.73 [+48.48, +382.80]` | Ungated (Reported) |
| **P2 `B2 -> B1`** | `v06_vs_MLP_3seed` | Ungated (Reported, `T05-S26`) | `+52.61 [-115.67, +217.11]` | `+50.36 [-97.48, +199.33]` | `+69.67 [-84.16, +217.38]` | Ungated (CI straddles 0) |
| **S1 Pooled** | `order2_all21_post_o1` | Primary (Gated) | `r=0.7170 / rho=0.4843 (null 0.4735 / 0.3708)` | `r=0.7109 / rho=0.4793 (null 0.4666 / 0.3657)` | `r=0.7258 / rho=0.4921 (null 0.4829 / 0.3812)` | PASS (Pearson & Spearman > null) |
| **S1 Pooled** | `order3_epa_only_post_uncapped_o2` | Primary (Gated) | `r=0.6518 / rho=0.6033 (null 0.2674 / 0.2277)` | `r=0.6434 / rho=0.5948 (null 0.2584 / 0.2187)` | `r=0.6543 / rho=0.6055 (null 0.2678 / 0.2282)` | PASS (Pearson & Spearman > null) |
| **S1 Pooled** | `order3_tri2_post_uncapped_o2` | Primary (Gated) | `r=0.5556 / rho=0.4856 (null 0.2125 / 0.1832)` | `r=0.5509 / rho=0.4807 (null 0.2009 / 0.1744)` | `r=0.5583 / rho=0.4893 (null 0.2112 / 0.1845)` | PASS (Pearson & Spearman > null) |
| **S1 `B1 -> B2`** | `order2_all21_post_o1` | Primary (Gated) | `r=0.5719 / rho=0.3613 (null 0.4735 / 0.3708)` | `r=0.5657 / rho=0.3583 (null 0.4666 / 0.3657)` | `r=0.5801 / rho=0.3669 (null 0.4829 / 0.3812)` | PASS (Pearson > null; **Spearman < max null**) |
| **S1 `B1 -> B2`** | `order3_epa_only_post_uncapped_o2` | Primary (Gated) | `r=0.5559 / rho=0.5066 (null 0.2674 / 0.2277)` | `r=0.5407 / rho=0.4924 (null 0.2584 / 0.2187)` | `r=0.5557 / rho=0.5076 (null 0.2678 / 0.2282)` | PASS (Pearson & Spearman > null) |
| **S1 `B1 -> B2`** | `order3_tri2_post_uncapped_o2` | Primary (Gated) | `r=0.4695 / rho=0.4065 (null 0.2125 / 0.1832)` | `r=0.4655 / rho=0.4036 (null 0.2009 / 0.1744)` | `r=0.4660 / rho=0.4044 (null 0.2112 / 0.1845)` | PASS (Pearson & Spearman > null) |
| **S1 `B2 -> B1`** | `order2_all21_post_o1` | Primary (Gated) | `r=0.5961 / rho=0.3673 (null 0.4735 / 0.3708)` | `r=0.5902 / rho=0.3631 (null 0.4666 / 0.3657)` | `r=0.6036 / rho=0.3723 (null 0.4829 / 0.3812)` | PASS (Pearson > null; **Spearman < max null**) |
| **S1 `B2 -> B1`** | `order3_epa_only_post_uncapped_o2` | Primary (Gated) | `r=0.5450 / rho=0.4865 (null 0.2674 / 0.2277)` | `r=0.5444 / rho=0.4867 (null 0.2584 / 0.2187)` | `r=0.5491 / rho=0.4903 (null 0.2678 / 0.2282)` | PASS (Pearson & Spearman > null) |
| **S1 `B2 -> B1`** | `order3_tri2_post_uncapped_o2` | Primary (Gated) | `r=0.4504 / rho=0.3848 (null 0.2125 / 0.1832)` | `r=0.4465 / rho=0.3819 (null 0.2009 / 0.1744)` | `r=0.4536 / rho=0.3882 (null 0.2112 / 0.1845)` | PASS (Pearson & Spearman > null) |
| **S2 `WT1_vs_WT2`** | `v06_vs_O1 & v06_vs_Dense21` | Primary (Gated) | `O1 -664.20; D21 -701.16 [-837.80, -564.34]` | `O1 -613.04; D21 -654.76 [-784.06, -530.07]` | `O1 -646.46; D21 -703.97 [-854.64, -573.78]` | PASS (Prim & AA7) |
| **S2 `d1_vs_d2`** | `v06_vs_O1 & v06_vs_Dense21` | Primary (Gated) | `O1 +194.12; D21 -362.97 [-455.23, -272.52]` | `O1 +182.25; D21 -347.67 [-434.81, -266.32]` | `O1 +283.00; D21 -349.53 [-449.89, -256.66]` | PASS (Prim & AA7) |
| **S2 `Swapped_d1WT2_vs_WT1d2`** | `v06_vs_O1 & v06_vs_Dense21` | Primary (Gated) | `O1 +931.13; D21 -494.01 [-632.19, -360.84]` | `O1 +871.45; D21 -486.79 [-625.85, -361.08]` | `O1 +1008.74; D21 -499.07 [-641.98, -358.30]` | PASS (Prim & AA7) |
| **P1 Pooled** | `Harm128Tri2_vs_Tri2` | Secondary (Non-Gating) | `+24.21 [+12.74, +35.05]` | `+21.53 [+10.81, +32.48]` | `+25.95 [+14.71, +37.52]` | PASS (Ungated +CI) |
| **P2 `B1 -> B2`** | `Harm128Tri2_vs_Tri2` | Secondary (Non-Gating) | `+18.08 [+6.43, +29.61]` | `+17.37 [+6.21, +28.70]` | `+20.47 [+8.63, +32.42]` | PASS (Ungated +CI) |
| **P2 `B2 -> B1`** | `Harm128Tri2_vs_Tri2` | Secondary (Non-Gating) | `+28.24 [+15.67, +40.74]` | `+25.10 [+11.84, +38.14]` | `+28.28 [+14.75, +42.23]` | PASS (Ungated +CI) |

### Table 3a: `S1` In-Run Null vs. Real Gene-Disjoint Parameter Concordance (`r`, Spearman `rho`, Top-20 Sign & `z >= 2`)

| Contrast / Split | Subset | `order2_all21_post_o1` | `order3_epa_only_post_uncapped_o2` | `order3_tri2_post_uncapped_o2` |
|---|---|---|---|---|
| **`WT1_vs_WT2`** | `primary` | `r=0.2820 / rho=0.2191 (20/20, z2=15/20)` | `r=0.0751 / rho=0.0592 (10/20, z2=0/20)` | `r=0.0818 / rho=0.0679 (14/20, z2=1/20)` |
| **`WT1_vs_WT2`** | `aa7mer` | `r=0.2760 / rho=0.2154 (20/20, z2=14/20)` | `r=0.0856 / rho=0.0699 (11/20, z2=0/20)` | `r=0.0808 / rho=0.0688 (14/20, z2=0/20)` |
| **`d1_vs_d2`** | `primary` | `r=0.3531 / rho=0.2658 (20/20, z2=17/20)` | `r=0.1448 / rho=0.1422 (17/20, z2=2/20)` | `r=0.1069 / rho=0.1084 (14/20, z2=2/20)` |
| **`d1_vs_d2`** | `aa7mer` | `r=0.3472 / rho=0.2604 (20/20, z2=17/20)` | `r=0.1463 / rho=0.1455 (17/20, z2=1/20)` | `r=0.1049 / rho=0.1101 (16/20, z2=1/20)` |
| **`Swapped_d1WT2_vs_WT1d2`** | `primary` | `r=0.4735 / rho=0.3708 (20/20, z2=20/20)` | `r=0.2674 / rho=0.2277 (19/20, z2=5/20)` | `r=0.2125 / rho=0.1832 (18/20, z2=4/20)` |
| **`Swapped_d1WT2_vs_WT1d2`** | `aa7mer` | `r=0.4666 / rho=0.3657 (20/20, z2=20/20)` | `r=0.2584 / rho=0.2187 (19/20, z2=4/20)` | `r=0.2009 / rho=0.1744 (18/20, z2=4/20)` |
| **`Batch_B1_vs_B2`** | `primary` | `r=0.3884 / rho=0.2960 (20/20, z2=16/20)` | `r=0.1388 / rho=0.1296 (12/20, z2=1/20)` | `r=0.1000 / rho=0.0940 (10/20, z2=1/20)` |
| **`Batch_B1_vs_B2`** | `aa7mer` | `r=0.3818 / rho=0.2905 (20/20, z2=16/20)` | `r=0.1401 / rho=0.1305 (13/20, z2=1/20)` | `r=0.0996 / rho=0.0932 (10/20, z2=1/20)` |
| **`Real P1 Pooled`** | `primary` | `r=0.7170 / rho=0.4843 (20/20, z2=20/20)` | `r=0.6518 / rho=0.6033 (20/20, z2=17/20)` | `r=0.5556 / rho=0.4856 (20/20, z2=17/20)` |
| **`Real P1 Pooled`** | `aa7mer` | `r=0.7109 / rho=0.4793 (20/20, z2=20/20)` | `r=0.6434 / rho=0.5948 (20/20, z2=17/20)` | `r=0.5509 / rho=0.4807 (20/20, z2=18/20)` |
| **`Real P2 B1->B2`** | `primary` | `r=0.5719 / rho=0.3613 (20/20, z2=20/20)` | `r=0.5559 / rho=0.5066 (20/20, z2=14/20)` | `r=0.4695 / rho=0.4065 (20/20, z2=16/20)` |
| **`Real P2 B1->B2`** | `aa7mer` | `r=0.5657 / rho=0.3583 (20/20, z2=20/20)` | `r=0.5407 / rho=0.4924 (20/20, z2=13/20)` | `r=0.4655 / rho=0.4036 (20/20, z2=15/20)` |
| **`Real P2 B2->B1`** | `primary` | `r=0.5961 / rho=0.3673 (20/20, z2=20/20)` | `r=0.5450 / rho=0.4865 (20/20, z2=15/20)` | `r=0.4504 / rho=0.3848 (20/20, z2=14/20)` |
| **`Real P2 B2->B1`** | `aa7mer` | `r=0.5902 / rho=0.3631 (20/20, z2=20/20)` | `r=0.5444 / rho=0.4867 (20/20, z2=15/20)` | `r=0.4465 / rho=0.3819 (20/20, z2=14/20)` |

### Table 3b: `S2` Negative Controls — Transferable Order-2 Structure vs. Negative Order-3 Residual (`T05-S30` #3 & `T05-S31` #2)

On Primary (`1,264` ORFs), `S2` scaling uses `P1_pooled["v06_vs_O1"] = +9,978.67` (`Dense21_vs_O1 = +8,549.19`). Non-treatment contrasts carry transferable Order-2 structure (`0.4%` in `WT1 vs WT2`, `6.5%` in `d1 vs d2`, and `16.7%` in `Swapped` relative to `P1 Dense21_vs_O1`; while `v06_vs_O1` is `-664.20`, `+194.12` [`1.95% < 10%`], and `+931.13` [`9.33% < 25%`] relative to `P1 v06_vs_O1`, noting `Swapped` is a treatment-by-batch interaction that may contain biology), and **no Order-3 structure large enough to outweigh the tripeptide block's overfitting cost** (`v06 - Dense21 = -701.16`, `-362.97`, `-494.01`, every 95% CI strictly below zero).

| S2 Control | Subset | `Dense21_vs_O1` [95% CI] | `v06_vs_O1` [95% CI] | `v06_vs_Dense21` [95% CI] | S2 Gate (`v06_vs_Dense21 <= 0` & `v06_vs_O1` null bound) |
|---|---|---|---|---|---|
| **S2 `WT1_vs_WT2`** | `primary` | `+36.96 [-98.58, +169.07]` | `-664.20 [-868.15, -476.62]` | `-701.16 [-837.80, -564.34]` | PASS |
| **S2 `WT1_vs_WT2`** | `aa7mer` | `+41.72 [-83.29, +173.41]` | `-613.04 [-793.62, -439.39]` | `-654.76 [-784.06, -530.07]` | PASS |
| **S2 `WT1_vs_WT2`** | `full` | `+57.51 [-85.47, +206.16]` | `-646.46 [-854.63, -452.58]` | `-703.97 [-854.64, -573.78]` | PASS |
| **S2 `d1_vs_d2`** | `primary` | `+557.09 [+390.17, +724.47]` | `+194.12 [+14.24, +376.54]` | `-362.97 [-455.23, -272.52]` | PASS |
| **S2 `d1_vs_d2`** | `aa7mer` | `+529.92 [+375.78, +686.99]` | `+182.25 [+12.50, +351.12]` | `-347.67 [-434.81, -266.32]` | PASS |
| **S2 `d1_vs_d2`** | `full` | `+632.52 [+457.66, +814.78]` | `+283.00 [+73.64, +493.13]` | `-349.53 [-449.89, -256.66]` | PASS |
| **S2 `Swapped_d1WT2_vs_WT1d2`** | `primary` | `+1425.14 [+1212.70, +1649.04]` | `+931.13 [+701.87, +1163.44]` | `-494.01 [-632.19, -360.84]` | PASS |
| **S2 `Swapped_d1WT2_vs_WT1d2`** | `aa7mer` | `+1358.24 [+1147.68, +1565.88]` | `+871.45 [+650.53, +1080.84]` | `-486.79 [-625.85, -361.08]` | PASS |
| **S2 `Swapped_d1WT2_vs_WT1d2`** | `full` | `+1507.81 [+1288.89, +1725.02]` | `+1008.74 [+764.38, +1251.61]` | `-499.07 [-641.98, -358.30]` | PASS |

---

## 4. Copy-Paste Prompt for Claude Fable (`AUDIT 3`)

```text
Please perform the final Track 05 (WEFT-Ribo v0.6) AUDIT 3 confirmatory audit on VAULT_FINAL at VAULT_RAW_COMMIT 350e7b1088f67cc9f856004d3a1321ddc2f123bb and docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_3.md. Verify under T05-S30–S32 that: (1) all 5 input_sha256s in results/v06_vault_final_confirmatory.json match the locked AUDIT 3 pre-unseal digests (58bd9a4), (2) all 33/33 L-BFGS fits report success=True, (3) score_vault_claims reproduces 30/30 primary gated claims PASS (plus 3/3 secondary Harm128 PASS and full MLP transparency), (4) the cross-batch Order-2 Spearman miss vs in-run Swapped max null is accurately disclosed beside the Pearson verdict, and (5) T05-S27/S31/S32 wording constraints are satisfied across handoff, LAB_NOTEBOOK.md, STATUS.md, and AUDIT_STATE.md. Issue your AUDIT 3 verdict in docs/audit/AUDIT_LOG.md.
```

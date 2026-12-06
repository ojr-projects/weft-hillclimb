# Audit Handoff — Track 11 (`WEFT-PolBar`, Intake `F01`) — `AUDIT 1`, Pass 3 (`DEV` Freeze Verification)

- **Track:** `11_weft_polbar` (`WEFT-PolBar`, Intake `F01`: [`workspaces/tier2_lab/IDEATION_INTAKE_2026-12-05_FABLE.md`](../../workspaces/tier2_lab/IDEATION_INTAKE_2026-12-05_FABLE.md))
- **Governance Stage:** Builder Self-Submission for **`AUDIT 1` (`DEV` Freeze Verification), Pass 3** (`AGENTS.md` §3 Mode B)
- **Prior Audits:**
  - Pass 1 on `1a42b366` (`docs/audit/AUDIT_LOG.md` L2187–2326) -> NO-GO (`T11-S1`–`T11-S11`)
  - Pass 2 on `e4f34f85` (`docs/audit/AUDIT_LOG.md` L2496–2643) -> Narrow NO-GO gating **`T11-S12`** and **`T11-S14`** (`T11-S2` for `gamma_te`, `S4`, `S5`, `S6` for Robinson, `S8`, `S9`, `S10`, `S11` closed; purity stratification `H1b` accepted for `SBS17b T>G p23`, `SBS7a C>T m32`, `SBS13 C>G p23`, `SBS2 C>T p23`).
- **Frozen Candidate Commit (`origin/main`):** `e408585f2d36b3dc6e8239f326eda21822ed98b3` (`v0.3b`, prior to committing this handoff)
- **Vault Seal Attestation (`T11-S4`, `chr18`/`chr20` `stat` verified):**
  - **PCAWG (`VAL_DEV` `validation` & `VAULT_FINAL` `nonPCAWG`): SEALED.** All `DEV` scripts filter `split == "discovery"` on first line (`920` donors, `3,237,312` SNVs). `run_val_dev_audit2.py` refuses `--split validation` without `--confirm-audit1-go` and forbids `nonpcawg`/`chr20`. Only `--split discovery` was executed.
  - **1000G 30x (`chr18` `VAL_DEV` & `chr20` `VAULT_FINAL`): SEALED.** `stat` confirms access timestamps unchanged at `2026-12-04 19:20:23` (`chr18`) and `2026-12-04 20:02:26` (`chr20`), prior to Track 11 creation.
  - **Experimental Clones (`Hwang 2025`, `Kucab 2019`, `Zou 2021`): `BURNED` (`exploratory-null only`, zero confirmatory claims).**
  - **Robinson 2021 (`POLE` vs `POLD1`): `DEV`-only.** All `14` patients are `DEV`.
- **Internal Code & Math Review (`8ee57e02`, pre-freeze):** Caught & fixed P1 cross-direction pseudoreplication in `v03b_e13_e14_gamma_calibration.py` E13 (replaced single 240-donor projection with `6` **independent** 240-donor cohorts = `1,440` donors/arm/burden; decoupled E14 RNG; regenerated JSON & re-verified `6/6` suites in `verify_polbar_integrity.py`). Verified `fit_nested_flex` & `donor_m2_cond_score` analytical gradients against central finite differences to `1.98e-9`–`1.11e-8` relative error and sparse IPF convergence to `3.64e-13`.

---

## 1. Point-by-Point Steer Closure (`T11-S12`–`T11-S17`)

| Steer | Tag | Concrete Resolution in `v0.3b` (`e408585f`) |
|---|---|---|
| **`T11-S12`** | `[BLOCKING]` | **Resolved (`v03b_polbar_audit1_pass3.py`):** (1) Replaced `fit_nested_flex` & `donor_m2_cond_score` inner loops with exact vectorized `ipf_profile_exact` (`tol=1e-12`) + L-BFGS-B envelope-theorem gradient (`l2_reg = 0.02`); refroze `frozen_dev_params_v03b.json`. Across **`961` `(M3, mixG)` checks** in `v03b` (+ `90` in runner dry-run), **`min(train LL_nobs(M3) - LL_nobs(mixG)) = +0.000700`**, `0` failures. (2) Ran all `14` E6/E11/fixed-E12/`PURE_M3` scenarios through `run_5fold_mix_cv` (`40 donors x 5,000` SNVs, `6` reps/scenario) + E15 purity-scaling oracle (`0.70..0.995`). (3) Sampled `E6_70pct_diff_G_nohd_fixed` directly from `p23_nohd` (withdrawing old malformed `+576/-836` counts -> `M3-M2 = +106.19`, `M3-mixG = -0.23`, `rule=1/6`). (4) Withdrew `M_mix2_global` as a mixture discriminator; re-described `M3-mixG` solely as deviation from a two-component rank-one-mixture form; elevated **purity stratification (`H1b`)** as the mixture discriminator. |
| **`T11-S13`** | `[WORDING]` | **Resolved (`VAL_DEV_PREREG.md`, `v03b`, §3 below):** Designated `H1b` purity retention as the mixture discriminator scoped strictly to **labelled-signature contamination** (resting on per-donor × 96-channel `SigProfiler` calibration). Removed `P >= 0.99` (`K <= 3` on `SBS17b`/`SBS2`/`SBS13`) and `SBS17a` (no `P>=0.95` stratum, `-90.49` `0/5` vs `mixStrat`). Switched `H1b` to **matched-donor (`D_95`) unbiased frozen-`u_ref` projection** with paired donor bootstrap CI (`B=1,000`), eliminating small-`N` norm bias & composition shifts (`SBS7a m32` unmatched `1.389 -> matched 1.168`). Reported **all `14` non-structural `P >= 0.95` arms**, explicitly listing the 3 that drop (`SBS7a p23`, `SBS5 T>A m32`, `SBS40 p23_nohd`). |
| **`T11-S14`** | `[BLOCKING]` | **Resolved ([`VAL_DEV_PREREG.md`](../../workspaces/tier2_lab/11_weft_polbar/splits/VAL_DEV_PREREG.md) + [`run_val_dev_audit2.py`](../../workspaces/tier2_lab/11_weft_polbar/scripts/run_val_dev_audit2.py)):** (a) Elevated `H1b` as mixture discriminator; removed `SBS17a`. (b) Added **zero-parameter frozen-`DEV` transfer** to `H1a`/`H1b`/`H1c` and **frozen-`DEV` bilateral `delta_dev`** (`gamma_te` ONLY) to `H2`, exporting `SBS40 T>G` in `frozen_dev_params_v03b.json`. (c) Closed all 5 undefined clauses (`n_folds_eff = min(5, K)`, `K>=3`, `req = ceil(0.8*n_folds_eff)`; `H1c` fixed denominator `5` counting non-eligible arms as FAIL; `H2` single CI = stratified donor percentile bootstrap `B=2,000`; `H4` single threshold `> +5.0` nats; `H1b` matched `D_95` + frozen `u_ref` + paired bootstrap CI). (d) Removed `Z_te` from `H2` pass rule. (e) Added explicit Failure Decision Map + post-unseal modification lock. (f) Committed hash-locked `run_val_dev_audit2.py` (`322139dd...`) and dry-run verified on `discovery` (`H1a 7/7`, `H1b 4/4`, `H1c 5/5`, `H2 4/4`, `H3 PASS`, `H4 5/5`). |
| **`T11-S15`** | `[WORDING]` | **Resolved (`v03b_e13_e14_gamma_calibration.py`, §3 below):** Headlined **`gamma_te` ONLY**; deleted `"burden-invariant ... Z_te"` everywhere and marked `Z_te` descriptive-only. Ran E13 across `6` independent 240-donor cohorts (`1,440` donors/arm/burden: `N=20,000` `mean_dir_AUC = 0.4855 [0.4654, 0.5067]`) and E14 (`20k vs 300`, `5k vs 1k`, strong & bio amplitudes), disclosing small-`N=300` `1/I_cond` upward shift (`0.4317` at strong `||theta||=0.44` vs `0.4774 [0.4192, 0.5366]` at `||theta||=0.15`, while `Z_te = 0.9996–1.0000`). |
| **`T11-S16`** | `[WORDING]` | **Resolved (§3 Complete Tables below):** Removed all hype phrases (`"crush"`, `"ZERO cross-trinuc mixture"`, `"clean double barrier"`). Listed EVERY row of EVERY table: all `14` E6/E11/E12/`PURE_M3` rows + E15, all `17` `purity_all_arms` rows (`14` non-structural `P>=0.95`), all `mixStrat` rows (`SBS17a`, `SBS13`, etc.), all `9` PCAWG unseen-donor AUC pairs (`p70` & `p95`), and all `8` Robinson LOPO cells (`gamma_te`). |
| **`T11-S17`** | `[WORDING]` | **Resolved ([`verify_polbar_integrity.py`](../../workspaces/tier2_lab/11_weft_polbar/scripts/verify_polbar_integrity.py) & `v03b`):** (1) Suite 6 performs live synthetic recomputation of train nestedness `LL_nobs(M3) >= LL_nobs(mixG) - 1e-3` (`+1.518545`) plus asserts JSON `failures == 0`. (2) Computes, prints, & asserts exact-expectation `||u_ex|| = 9.895e-08` at `theta_even=1.2` (`< 1e-5`, matching JSON). (3) Fixed `POLD1 T>C` in `single_tris_rob` from impossible `TCT` to `CTT` & `TTT` (`m32`). (4) `eval_chr22_mix_transfer` loads `opp_p23_full` from `hg38_chr22_opp_cache.npz`, asserts `np.array_equal`, & documents why `m32_full` is built during the chr22 FASTA scan. (5) Suite 5 audits BOTH **scalars & lists** across all `7` Track 11 JSONs (`NaN`/`Inf` & blowup caps). |

---

## 2. Frozen Files & Locked SHA256 Digests (`workspaces/tier2_lab/11_weft_polbar/`)

| File | Role | SHA256 Digest |
|---|---|---|
| `splits/SPLIT_PROTOCOL.md` | Vault rules + `BURNED` clone disclosure + dedup & cache locks | `07778f77e61593e791ce633164bab9cf49c1fca9a4f49518cc8cedc5c576d595` |
| `splits/VAL_DEV_PREREG.md` | Locked `VAL_DEV` pre-registration (`H1a/b/c`, `H2`, `H3`, `H4` + Decision Map) | `e951488ea9b21149c0a64303003d7c024662ac8ce4faf9c135dfa9206d0b6af6` |
| `scripts/weft_phys_ref.py` | Klein-4 ($V_4$), `B_RC_ODD` / `B_RC_EVEN`, IPF, Schur & `pinv_schur` engine | `1fa3e4d3fd4af1b9e6b8c8f43c272e8c00956710c09a9ef39c5ec08502cb85f1` |
| `scripts/v01_polbar_gate_steps1to3.py` | Stage A (`sim_null`, PCAWG site-dedup atlas, `1000G chr22`, `Petljak`) | `15dd0b5394d0632e7e44907da7d0a66f6f0c138b9cabd13908d25a3ae07b513a` |
| `scripts/v02_polbar_pole_pold1_and_bilateral.py` | `v0.2b` bilateral compass, Robinson permutation/RFD, `M2`-null | `5fe4bf82466413559ee9c764c8858dbb023e7932a9abb87c8a0dd5b41bd46c18` |
| `scripts/v03b_polbar_audit1_pass3.py` | `v0.3b` Pass-3 suite (converged L-BFGS-B `M2`/`M3`/`donor_m2`, E6/E11/E15, purity, CIs) | `4313a7e0a37860a232fb2cbb60160e1e1f02d86b03de4344b5497af5c5faaa0b` |
| `scripts/v03b_e13_e14_gamma_calibration.py` | `T11-S15` E13 (`6` independent 240-donor cohorts) & E14 (`20k vs 300`/`5k vs 1k`) | `eb3998c95b76e10117820133575fd69a8db312735f99c9f6eea78153c8e3aa9f` |
| `scripts/run_val_dev_audit2.py` | Hash-locked `VAL_DEV` / `AUDIT 2` runner (`--split discovery|validation`) | `322139dd91a10943efd7a314ff67c092e5ad19cc24b35081d04aa53798017c47` |
| `scripts/verify_polbar_integrity.py` | Upgraded 6-suite live nestedness, `||u_ex||`, scalar blowup & lock verifier | `a3a88b80ff1f6879c3664eddbefc462125596a366d55dafbc497ad2b724fb256` |
| `results/frozen_dev_params_v03b.json` | Frozen `DEV` parameters (`H1a/b/c`, `H2` incl. `SBS40 T>G`, `H3`, `H4`) | `bc814878b4871eda2d0547885a9ec65615405801c01be3c7b75f2767971d2a54` |
| `results/v03b_polbar_audit1_pass3.json` | `v0.3b` complete Pass-3 results (`1165.0s`, `961` nestedness checks, `0` fails) | `406d1f1645348c6b58e502b5301f75ea0d1e8e9592f7e968367f336f325690df` |
| `results/v03b_e13_e14_gamma_calibration.json` | Independent E13/E14 high-burden calibration results (`105.5s`) | `800336ddc67771a0e4ac474989a201fe7eea46b1206395701116380a8052121b` |
| `results/val_dev_runner_discovery_dryrun.json` | `run_val_dev_audit2.py --split discovery` dry-run output (`234.2s`) | `13f5d8c004430ec3c25e5d8e60c58e306645a7e3e4474213bce1f2a3be45e0ff` |
| Opp caches (`scratch/tier2_lab/11_weft_polbar/`) | `hg19_bilateral_opp_cache.npz` & `hg38_chr22_opp_cache.npz` | `ee39a6b076446c7675436f25a9147de692e5cc33b3ccd066ddb3f645bf41a9cf` / `759af83170878cf69888df31991dd86ca66de0962af9be699ddb3d0488b3c96c` |

---

## 3. Complete Unfiltered Quantitative Evidence (`v0.3b`, Zero Omission per `T11-S16`)

### A. Module 1 (`300`-Rep Additive Null) & Complete `14`-Scenario E6/E11/E12/`PURE_M3` Donor-CV Oracle Panel (`40` donors × `5,000` SNVs, `6` reps/scenario) + E15 Purity Oracle

- **Module 1 (`300 x 50k` `N(0,0.6)`):** `p23_full` `df=[3]` `alpha=0.05: 0.0333 [0.0182, 0.0603]`, `alpha=0.01: 0.0067`; `p23_nohd` `df=[1]` `0.0533 [0.0331, 0.0849]`, `alpha=0.01: 0.0167`. **`30`-rep `M2`-null (`40k/10k`):** `mean(M3-M2) = -0.241`, `frac>0 = 0.500`, `max = +1.46`.

| Scenario (converged `fit_nested_flex`, `min tr_nobs M3-mixG` across all 30 folds) | `T_odd` | `M3-M2` | `M3-mixG` | `M3-mixStrat` | `tr_min` | Fold Rule (`4/5` each) |
|---|---|---|---|---|---|---|
| `ctrl_single_additive` | `4.81` | `-0.63` | `-1.05` | `+2.68` | `+0.0755` | `0/6` |
| `ctrl_single_add_plus_rceven` | `4.69` | `-1.12` | `+45.94` | `+57.56` | `+28.2900` | `0/6` |
| `E6_70pct_same_T` | `754.24` | `+389.25` | `-2.62` | `+4.62` | `+0.1892` | `0/6` |
| `E6_50pct_same_T` | `1084.86` | `+563.71` | `-2.71` | `+7.61` | `+0.1557` | `0/6` |
| `E6_70pct_diff_G` | `638.25` | `+326.08` | `-1.81` | `+6.86` | `+0.1795` | `0/6` |
| `E6_70pct_diff_G_nohd_fixed` (drawn from `p23_nohd`) | `219.34` | `+106.19` | `-0.23` | `—` | `+0.0007` | `1/6` |
| `E11_70pct_add_rceven_plus_flat` | `504.43` | `+248.68` | `+35.06` | `+45.53` | `+22.0408` | `6/6` |
| `E11_90pct_add_rceven_plus_flat` | `103.03` | `+46.40` | `+113.58` | `+127.08` | `+61.3491` | `6/6` |
| `E11_95pct_add_rceven_plus_flat` | `31.14` | `+11.56` | `+70.22` | `+81.06` | `+36.1576` | `4/6` |
| `E11_three_additive_60_25_15` | `420.04` | `+207.37` | `+162.11` | `+176.93` | `+111.2567` | `6/6` |
| `E11_two_add_stratum_margins_70_30` (1 additive + 1 flat w/ random `s` margins) | `4.31` | `-0.85` | `+0.98` | `+2.89` | `+0.5036` | `0/6` |
| `E11_single_tri_CTT_70pct_rceven` | `561.54` | `+276.96` | `+41.66` | `—` | `+18.7173` | `6/6` |
| `E11_single_tri_CTT_three_add` | `284.43` | `+133.38` | `+170.15` | `—` | `+117.5887` | `6/6` |
| `PURE_M3_genuine_rcodd` | `1669.72` | `+786.45` | `+303.68` | `+317.86` | `+210.4784` | `6/6` |

- **E15 Purity-Stratification Oracle (`100k` SNVs/step, `R_proj` vs `0.70` direction):** `mirage_additive_plus_flat`: `p0.70=1.000 -> p0.85=0.828 -> p0.93=0.558 -> p0.975=0.080 (T=4.97) -> p0.995=0.081 (T=1.01)`; `mirage_add_rceven_plus_flat`: `1.000 -> 0.661 -> 0.419 -> 0.057 (T=2.34) -> 0.250 (T=11.34)`; `genuine_rcodd_plus_flat`: `1.000 -> 1.210 -> 1.303 -> 1.309 (T=748.6) -> 1.269 (T=717.9)`.

### B. Complete `PCAWG DEV` Purity Table (`ALL` 17 `key_arms` in `v03b`, `14` with non-structural `P >= 0.95`, `P >= 0.99` Excluded from Claims)

*(Limits per `T11-S13`: addresses contamination between **labelled** `SigProfiler` signatures only; `SBS17a` lacks `P>=0.95`; `SBS17b p23_nohd p95` hits structural 0 df because `nohp` removes `bp2==T`; `POLD1`-like small-$K$ flagged via `K_eff < 5`.)*

| Arm | `p70` `N` (`K_eff`) | `p95` `N` (`K`, `K_eff`) | `unmatched norm_ratio` | Matched `D_95` (`M`) | Matched `alpha_95` [95% CI] | Matched `R_proj` [95% CI] | `p95` status |
|---|---|---|---|---|---|---|---|
| `SBS17b T>G__p23` (`H1b`) | `204,198 (20.6)` | `107,900 (28, 13.3)` | `1.0626` | `28` | `0.6978 [0.6735, 0.7210]` | **`1.0519 [1.0208, 1.0761]`** | `>= 0.85` |
| `SBS7a C>T__m32` (`H1b`) | `1,432,473 (11.0)` | `527,649 (25, 5.9)` | `1.3893` | `25` | `0.1509 [0.1211, 0.1661]` | **`1.1675 [0.8299, 1.3684]`** | `>= 0.85` |
| `SBS13 C>G__p23` (`H1b`) | `35,951 (10.1)` | `21,472 (10, 4.1*)` | `1.1074` | `10` | `0.4106 [0.3008, 0.4540]` | **`0.9835 [0.8673, 1.0122]`** | `>= 0.85` |
| `SBS2 C>T__p23` (`H1b`) | `53,073 (8.9)` | `27,856 (6, 2.9*)` | `1.1217` | `6` | `0.1860 [0.1598, 0.2584]` | **`0.9729 [0.9229, 1.0330]`** | `>= 0.85` |
| `SBS7a C>T__p23` | `1,432,473 (11.0)` | `527,649 (25, 5.9)` | **`0.7882`** | `25` | `0.1243 [0.0939, 0.1429]` | **`0.7312 [0.5762, 0.8229]`** | **Drops** (`< 0.85`) |
| `SBS13 C>G__m32_nohd` | `15,523 (10.2)` | `9,272 (10, 4.1*)` | `1.1282` | `10` | `0.1716 [0.1207, 0.2303]` | `1.0448 [0.9584, 1.2963]` | `>= 0.85` (`df=1`) |
| `SBS2 C>T__m32_nohd` | `24,482 (9.1)` | `12,773 (6, 2.9*)` | `1.2813` | `6` | `0.1609 [0.0993, 0.2650]` | `1.0992 [0.9698, 1.5951]` | `>= 0.85` (`df=1`) |
| `SBS5 T>A__m32` | `90,121 (145.2)` | `16,852 (192, 39.7)` | **`0.7214`** | `192` | `0.1360 [0.0530, 0.2199]` | **`0.6772 [0.3010, 0.9723]`** | **Drops** (`< 0.85`) |
| `SBS5 T>G__p23` | `61,093 (176.0)` | `21,339 (298, 102.5)` | `1.4099` | `298` | `0.2253 [0.1677, 0.2819]` | `1.3549 [1.1108, 1.6359]` | `>= 0.85` |
| `SBS40 C>A__p23` | `100,121 (129.3)` | `13,508 (40, 18.7)` | `1.2849` | `40` | `0.1563 [0.0856, 0.2182]` | `1.0381 [0.7036, 1.2842]` | `>= 0.85` |
| `SBS40 C>A__p23_nohd` | `37,380 (127.4)` | `5,154 (39, 19.2)` | **`0.5728`** | `39` | `0.0346 [-0.0633, 0.1239]` | **`0.4951 [-2.2187, 2.1613]`** | **Drops** (`T=0.52`) |
| `SBS1 C>T__p23` | `157,594 (336.8)` | `36,434 (260, 122.2)` | `1.0080` | `260` | `0.1128 [0.0645, 0.1601]` | `1.2086 [0.8353, 1.5539]` | `>= 0.85` |
| `SBS22 T>A__p23` | `22,269 (2.5*)` | `14,429 (3, 1.6*)` | `1.2265` | `3` | `0.1700 [0.1532, 0.4979]` | `1.1922 [-4.4757, 2.0606]` | `K_eff<2` (unstable CI) |
| `SBS36 C>A__p23` | `10,643 (1.3*)` | `9,622 (2, 1.1*)` | `1.0257` | `2` | `0.2066 [0.1983, 0.4100]` | `0.9975 [0.9861, 1.0000]` | `K=2` (`K_eff=1.1`) |
| `SBS17b T>G__p23_nohd` | `60,677 (21.4)` | `38,659 (28, 13.6)` | `0.0000` | `28` | `0.0000` | `0.0000` | Structural `0` df (`p95`) |
| `SBS17a T>C__p23` | `61,222 (24.0)` | `< 500` (none) | `—` | `—` | `—` | `—` | No `p95`; withdrawn |
| `SBS7c T>A__p23` | `32,006 (7.2)` | `< 500` (none) | `—` | `—` | `—` | `—` | No `p95` stratum |

- **ALL `mixStrat` (`M_mix2_strat`) `P >= 0.70` arms evaluated (unfiltered):** `SBS17b T>G p23`: `+447.68 (5/5)`; `SBS7a C>T p23`: `+355.26 (5/5)`; `SBS2 C>T p23`: `+30.39 (5/5)`; `SBS40 C>A p23`: `+18.77 (4/5)`; `SBS13 C>G p23`: `+4.65 (3/5)`; **`SBS17a T>C p23`: `-90.49 (0/5)`**.

### C. ALL `9` `PCAWG DEV` Unseen-Donor `gamma_te` AUC Pairs (`p70` & `p95`, Stratified Donor-Bootstrap 95% CIs, `Z_te` Excluded from Headlines)

| Pair (`>= 200` SNVs/donor) | `p70` (`nA, nB`) | `p70` `gamma_te_AUC` [95% CI] | `p70` `M2`-ctrl | `p95` (`nA, nB`) | `p95` `gamma_te_AUC` [95% CI] | `p95` `M2`-ctrl |
|---|---|---|---|---|---|---|
| `SBS17b_vs_SBS5__T>G` (`H2`) | `60, 113` | **`0.9724 [0.9450, 0.9935]`** | `0.4961` | `27, 26` | `0.9516 [0.8718, 1.0000]` | `0.5115` |
| `SBS17b_vs_SBS40__T>G` (`H2`) | `60, 66` | **`0.9245 [0.8712, 0.9717]`** | `0.4989` | `27, 8` | `0.9583 [0.8611, 1.0000]` | `0.5583` |
| `SBS13_vs_SBS5__C>G` (`H2`) | `29, 130` | **`0.8509 [0.7583, 0.9284]`** | `0.4885` | `8, 16` | `0.9141 [0.7812, 1.0000]` | `0.5326` |
| `SBS7a_vs_SBS2__C>T` (`H2`) | `25, 41` | **`0.8683 [0.7629, 0.9522]`** | `0.5065` | `25, 6` | `1.0000 [1.0000, 1.0000]` | `0.4689` |
| `SBS7a_vs_SBS5__C>T` | `25, 262` | `0.8156 [0.7696, 0.8621]` | `0.4992` | `25, 85` | `0.7464 [0.6526, 0.8311]` | `0.5035` |
| `SBS22_vs_SBS5__T>A` | `8, 122` | `0.7018 [0.4672, 0.9058]` | `0.4854` | `< 4` | `—` | `—` |
| `SBS2_vs_SBS5__C>T` | `41, 262` | `0.6738 [0.5746, 0.7692]` | `0.4963` | `6, 85` | `0.8471 [0.7431, 0.9392]` | `0.4730` |
| `SBS18_vs_SBS40__C>A` | `34, 150` | `0.7276 [0.6304, 0.8186]` | `0.5112` | `< 4` | `—` | `—` |
| `SBS40_vs_SBS5__C>A` | `150, 60` | `0.5788 [0.4965, 0.6597]` | `0.4960` | `18, 25` | `0.5311 [0.3556, 0.7001]` | `0.5506` |

### D. Expanded E13 & E14 `gamma_te` Null / Burden Calibration (`v03b_e13_e14_gamma_calibration.json`) + `||u_ex||`

- **Exact expectation (`10^6` SNVs):** E13 `A = -1.243e-15`, `B = -1.743e-16`; exact `theta_even=1.2` `||u_ex|| = 9.895e-08`.
- **E13 multi-direction high-burden adversarial zero-odd null (`6` independent 240-donor cohorts = `1,440` donors/arm/burden):**
  - `N = 200`: `mean_dir_AUC = 0.5133 [0.4921, 0.5349]`
  - `N = 1,000`: `0.5075 [0.4871, 0.5283]`
  - `N = 4,800`: `0.4964 [0.4745, 0.5186]`
  - `N = 20,000`: `0.4855 [0.4654, 0.5067]` (centered cleanly on `0.50`).
- **E14 burden-contrast calibration (`240` donors/arm, identical nonzero `theta_odd`):**
  - `bio_norm015` (`20,000 vs 300`): **`gamma_te_AUC = 0.4774 [0.4192, 0.5366]`**, `Z_te_oracle_fail = 0.9996`; (`5,000 vs 1,000`): **`0.5180 [0.4652, 0.5674]`**, `Z_te = 0.8581`.
  - `strong_norm044` (`20,000 vs 300`): `gamma_te_AUC = 0.4317 [0.3756, 0.4877]` (`hi_med=0.995`, `lo_med=1.062`), `Z_te = 1.0000`; (`5,000 vs 1,000`): `0.4596 [0.4096, 0.5123]`, `Z_te = 0.9985`. *(Honest disclosure: at nonzero `RC-odd` signal and very low donor burden `N=300`, estimating unsmoothed `I_cond` inflates `1/(delta' I_cond delta)` upward by ~6–7% at `||theta||=0.44`, pushing AUC conservatively below `0.50` when the higher-burden arm is positive — unlike `Z_te`'s false-positive `1.000` inflation.)*

### E. `Robinson 2021`, `H1c` Single-Trinucs, Exploratory Polarity, `chr22`, & Frozen Runner Discovery Dry-Run Parity

- **`Robinson 2021` (`DEV`-only, `K_eff`: `POLE 4.2–4.7`, `POLD1 1.4–3.6`; `gamma_te` ONLY):**
  - LOPO `gamma_te` (`p23 / m32 / bilat / bilat_nohd`, `M2`-ctrl `bilat / bilat_nohd`): `C>A`: `1.000 / 1.000 / 1.000 / 0.854` (`M2` `0.458 / 0.448`); `C>T`: `0.896 / 0.896 / 0.875 / 1.000` (`0.433 / 0.531`); `T>G`: `1.000 / 0.979 / 1.000 / 0.708` (`0.542 / 0.525`); `T>C`: `0.938 / 0.688 / 0.938 / 0.792` (`0.526 / 0.465`).
  - Fixed `POLD1 T>C` single trinucs: `POLD1_CTT>C__m32` (`N=2,780, K_eff=2.05, M3-M2=-7.06 4/6`) and `POLD1_TTT>C__m32` (`N=4,470, K_eff=1.75, M3-M2=+11.72 3/6`).
- **Frozen Runner Dry-Run Parity (`run_val_dev_audit2.py --split discovery` -> `val_dev_runner_discovery_dryrun.json`):**
  - `H1a`: **`7/7` PASS** (`SBS17b p23` tx `+2818.6`, `SBS7a p23` `+508.1`, `SBS7a m32` `+385.7`, `SBS13 p23` `+150.5`, `SBS2 p23` `+52.8`, `SBS40 p23` `+56.7`, `SBS1 p23` `+58.2`; exact parity with `v03b`).
  - `H1b`: **`4/4` PASS** (`R_proj` `1.0519`, `1.1675`, `0.9835`, `0.9729`).
  - `H1c` (5 clean non-`SBS17a` arms): **`5/5` PASS** (`SBS17b CTT>G p70` `+1751.5`, `CTT>G p95` `+1457.8`, `SBS7a TCC>T p23` `+50.8`, `TCC>T m32` `+398.9`, `SBS13 TCA>G p23` `+91.4`).
  - `H2` (frozen bilateral `delta_dev`, `gamma_te` only): **`4/4` PASS** (`0.9735 [0.9459, 0.9937]`, `0.9260 [0.8677, 0.9712]`, `0.8538 [0.7552, 0.9324]`, `0.8732 [0.7717, 0.9581]`; `M2` controls `0.5057–0.5268`).
  - `H3` (`15` sigs / `24` arms): **`PASS`** (`rho = +0.6214`, `p_one_perm = 0.0076`, non-UV `rho = +0.6434`).
  - `H4` (`1000G chr22`, `5` cells `> +5.0`): **`5/5` PASS** (`C>G p23 +32.84`, `C>T p23 +16.02`, `C>A p23 +32.49`, `T>A m32 +46.94`, `T>G p23 +42.85`, exact match to `v03b`).

---

## 4. Copy-Paste Audit Prompt for Claude Fable (`AUDIT 1`, Pass 3)

```text
Audit Track 11 (`11_weft_polbar`, `WEFT-PolBar`, `v0.3b`) `AUDIT 1`, Pass 3 at frozen commit `e408585f` + handoff `docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS3.md`.
Read-only audit ONLY on `DEV` + synthetic artifacts; DO NOT open `PCAWG validation`, `nonPCAWG`, `1000G chr18`, or `1000G chr20`.
Verify closure of `T11-S12`–`T11-S17`: converged `M2`/`M3`/`donor_m2_cond_score` (`961` train nestedness checks `min=+0.0007`, `||u_ex||=9.895e-08`), complete E6/E11/fixed-E12/E15 oracle panel, designated matched-donor `D_95` `H1b` purity discriminator (`R_proj`), expanded 6-cohort E13/E14 `gamma_te` calibration, full unfiltered tables (`T11-S16`), locked `VAL_DEV_PREREG.md` (`e951488e...`), and dry-run-verified frozen runner `run_val_dev_audit2.py` (`322139dd...`).
Run `verify_polbar_integrity.py` (`6/6` suites), check vault seals, and issue GO / NO-GO in `docs/audit/AUDIT_LOG.md` on unsealing `PCAWG VAL_DEV` + `1000G chr18` for `AUDIT 2`.
```

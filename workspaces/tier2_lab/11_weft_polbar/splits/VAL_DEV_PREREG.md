# Locked `VAL_DEV` Pre-Registration (`AUDIT 2` Replication Protocol) — Track 11 (`WEFT-PolBar`, `v0.3b`)

> **Governance (`AUDIT 1` Steers `T11-S3` & `T11-S14`):** Every parameter, arm list, test statistic, CI method, fold rule, threshold, frozen direction, and failure-decision map below is **frozen on `DEV` PRIOR to unsealing `PCAWG validation` (`VAL_DEV`) or `1000G chr18` (`VAL_DEV`)**. **Zero arms, pairs, frozen directions, thresholds, or evaluation formulas may be modified after unsealing.**
> - **Frozen DEV Parameter Artifact:** [`results/frozen_dev_params_v03b.json`](../results/frozen_dev_params_v03b.json) (`SHA256`: `bc814878b4871eda2d0547885a9ec65615405801c01be3c7b75f2767971d2a54`)
> - **Frozen `VAL_DEV` Execution Runner:** [`scripts/run_val_dev_audit2.py`](../scripts/run_val_dev_audit2.py) (`SHA256`: `322139dd91a10943efd7a314ff67c092e5ad19cc24b35081d04aa53798017c47`)
> - **Locked Imported Code Modules:**
>   - `scripts/v03b_polbar_audit1_pass3.py`: `4313a7e0a37860a232fb2cbb60160e1e1f02d86b03de4344b5497af5c5faaa0b`
>   - `scripts/v02_polbar_pole_pold1_and_bilateral.py`: `5fe4bf82466413559ee9c764c8858dbb023e7932a9abb87c8a0dd5b41bd46c18`
>   - `scripts/v01_polbar_gate_steps1to3.py`: `15dd0b5394d0632e7e44907da7d0a66f6f0c138b9cabd13908d25a3ae07b513a`
>   - `scripts/weft_phys_ref.py`: `1fa3e4d3fd4af1b9e6b8c8f43c272e8c00956710c09a9ef39c5ec08502cb85f1`
> - **Note on Non-`VAL_DEV` Cohorts:** `Robinson 2021` (`POLE`/`POLD1`) is `DEV`-only (no held-out replication cohort). `Hwang 2025`, `Kucab 2019`, and `Zou 2021` clone partitions are **BURNED** (`exploratory-null` only; zero confirmatory claims).

---

## Global Pre-Registered Rules Closing Undefined Clauses (`T11-S14(c)`)

1. **Fold-Count Rule When `K < 5` Donors:** `n_folds_eff = min(5, K)`. Any arm requires **`K >= 3`** and positive held-out `dLL` on at least **`req_pos_folds = ceil(0.8 * n_folds_eff)`** folds (`4/5`, `4/4`, or `3/3`; if `K < 3`, the arm fails).
2. **Mixture Discriminator Scope (`T11-S12` & `T11-S13`):**
   - **Purity stratification (`H1b`) is the designated discriminator against contamination by other labelled signatures.** It rests on per-donor × 96-channel `SigProfiler` posterior assignment and does not address an unlabelled sub-process merged inside a single signature.
   - Because `M_mix2_global ⊂ M3` lacks `RC-even` parameters, `dLL(M3 - M_mix2_global)` is reported **descriptively only** (testing *"whether the global interaction deviates from a single two-component rank-one-mixture form"*, NOT mixture rejection in general). `SBS17a` (no `P >= 0.95` stratum, loses to `mixStrat` `0/5`, co-occurs with `SBS17b`) is **withdrawn** from anti-mixture claims.
   - `P >= 0.99` strata (`K <= 3` on `SBS17b`/`SBS13`/`SBS2`) are **excluded** from monotonicity claims.
3. **Train Nestedness Invariant:** Every `(M3, mixG)` fit in `run_val_dev_audit2.py` asserts `LL_nobs(M3) >= LL_nobs(mixG) - 1e-3`.

---

## Hypothesis Family H1 — Replicable Frozen-Direction `RC-Odd` Interaction (`H1a`, `H1c`) & Matched-Donor Purity Retention (`H1b`) on `PCAWG VAL_DEV`

- **Cohort & Dedup:** `PCAWG` `split == "validation"` (`VAL_DEV`, `911` donors), canonical within-donor dedup `(donor, chrom, pos1, alt)`, identical `hg19` 11-mer mask and SHA256-locked `hg19_bilateral_opp_cache.npz` (`ee39a6b0...`).

### H1a — 7 Frozen Class Arms (`P >= 0.70`, Zero-Parameter `DEV` Transfer + Within-`VAL_DEV` 5-Fold CV)
1. `SBS17b T>G__p23` (`DEV` frozen-tx CV: `+2818.6`, `5/5`; CV `M3-M2`: `+2826.0`, `5/5`)
2. `SBS7a C>T__p23` (`DEV`: `+508.1`, `5/5`; `+629.5`, `5/5`)
3. `SBS7a C>T__m32` (`DEV`: `+385.7`, `4/5`; `+417.6`, `5/5`)
4. `SBS13 C>G__p23` (`DEV`: `+150.5`, `5/5`; `+148.8`, `5/5`)
5. `SBS2 C>T__p23` (`DEV`: `+52.8`, `5/5`; `+52.8`, `5/5`)
6. `SBS40 C>A__p23` (`DEV`: `+56.7`, `5/5`; `+54.0`, `5/5`)
7. `SBS1 C>T__p23` (`DEV`: `+58.2`, `5/5`; `+55.9`, `5/5`)
- **Pass Rule (`H1a`):** **`>= 6 / 7`** arms pass BOTH:
  - (i) Zero-parameter frozen-`DEV` `eta_odd` transfer (`pcawg_prereg_h1a_eta_odd`): `dLL_frozen_tx_M3_vs_M2 > 0` with `>= ceil(0.8 * n_folds_eff)` positive folds (`K >= 3`), AND
  - (ii) Within-`VAL_DEV` 5-fold donor-held-out CV: `dLL_M3_vs_M2 > 0` with `>= ceil(0.8 * n_folds_eff)` positive folds (`K >= 3`).

### H1b — 4 High-Purity Arms (`P >= 0.95`, Designated Labelled-Signature Mixture Discriminator)
Arms (no `SBS17a`): `SBS17b T>G__p23`, `SBS7a C>T__m32`, `SBS13 C>G__p23`, `SBS2 C>T__p23`.
- **Matched-Donor Unbiased Projection (`T11-S13` & `T11-S14(c)`):** Within `VAL_DEV`, identify donors `D_95` having `>= 1` mutation at `P >= 0.95`. On `D_95` ONLY (eliminating donor composition shifts), project both `theta_odd(P >= 0.70 on D_95)` and `theta_odd(P >= 0.95 on D_95)` onto the **frozen `DEV` unit vector `u_ref`** (`pcawg_prereg_h1b_u_ref`, eliminating small-`N` norm inflation and testing sign alignment):
  - `alpha_proj(p) = u_ref^T theta_odd(p on D_95)`, `R_proj = alpha_proj(0.95) / alpha_proj(0.70)`.
  - `DEV` matched benchmarks (`B = 1,000` paired donor bootstraps): `SBS17b p23`: `R_proj = 1.052 [1.021, 1.076]`, `SBS7a m32`: `1.167 [0.830, 1.368]`, `SBS13 p23`: `0.984 [0.867, 1.012]`, `SBS2 p23`: `0.973 [0.923, 1.033]` (vs. E15 synthetic admixture mirage `R_proj = 0.06–0.08` at `0.975` purity).
- **Pass Rule (`H1b`):** **`>= 3 / 4`** arms satisfy ALL of:
  - (i) Frozen-`DEV` `eta_odd_p95` transfer at `P >= 0.95`: `dLL_frozen_tx_M3_vs_M2 > 0` (`>= ceil(0.8 * n_folds_eff)` folds, `K >= 3`),
  - (ii) `alpha_proj(0.95) > 0` with paired donor-bootstrap (`B = 1,000`, `seed = 2026120688`) 95% lower CI **`> 0`**, AND
  - (iii) Matched-donor retention **`R_proj >= 0.85`**.

### H1c — 5 Clean Single-Dominant-Trinucleotide Arms (`DEV` & Labelled-Purity Free of `SBS17a`)
Arms (fixed denominator `= 5`; any arm with `K < 3`, `K_eff < 2.0`, or `N < 1,500` **counts as FAIL**, never dropped):
1. `SBS17b_CTT>G__p23__p70` (`DEV`: `N=124,465`, `K_eff=23.1`, `M3-M2=+1764.9 (5/5)`)
2. `SBS17b_CTT>G__p23__p95` (`DEV`: `N=98,031`, `K_eff=15.0`, `M3-M2=+1472.0 (5/5)`)
3. `SBS7a_TCC>T__p23__p70` (`DEV`: `N=616,206`, `K_eff=13.7`, `M3-M2=+313.6 (5/5)`)
4. `SBS7a_TCC>T__m32__p70` (`DEV`: `N=616,206`, `K_eff=13.7`, `M3-M2=+506.4 (5/5)`)
5. `SBS13_TCA>G__p23__p70` (`DEV`: `N=15,404`, `K_eff=12.1`, `M3-M2=+102.4 (5/5)`)
- **Pass Rule (`H1c`):** **`>= 4 / 5`** arms satisfy `K >= 3`, `K_eff >= 2.0`, `N >= 1,500`, frozen-`DEV` `eta_odd` transfer `dLL_frozen_tx_M3_vs_M2 > 0` (`>= ceil(0.8 * n_folds_eff)` folds), AND within-`VAL_DEV` `dLL_M3_vs_M2 > 0` (`>= ceil(0.8 * n_folds_eff)` folds).

---

## Hypothesis Family H2 — Zero-Parameter Frozen-`DEV` Bilateral Orthogonalized Unseen-Donor Discrimination (`gamma_te` ONLY)

- **Headline Metric (`T11-S15`):** `gamma_te = (delta_p23^T U_p23 + delta_m32^T U_m32) / (delta_p23^T I_p23 delta_p23 + delta_m32^T I_m32 delta_m32)` evaluated strictly at each `VAL_DEV` donor's own unsmoothed `M2`-converged marginals (`donor_m2_cond_score`) using **exact frozen `DEV` bilateral `delta_dev` vectors** (`pcawg_prereg_h2_delta` — including `SBS40 T>G`!). **`Z_te` is excluded from `H2` entirely due to $\sqrt{N}$ burden confounding.**
- **CI Method (Single Pre-Registered Method):** **Stratified donor-level percentile bootstrap (`B = 2,000`, `seed = 2026120699`, resampling donors independently within each class)**.
- **Exact 4 Frozen Pairs (`P >= 0.70`, `VAL_DEV` donors with `>= 200` SNVs in that class):**
  1. `SBS17b_vs_SBS5__T>G` (`DEV` 5-fold CV: `gamma_AUC = 0.9724 [0.9450, 0.9935]`)
  2. `SBS17b_vs_SBS40__T>G` (`DEV`: `0.9245 [0.8712, 0.9717]`)
  3. `SBS13_vs_SBS5__C>G` (`DEV`: `0.8509 [0.7583, 0.9284]`)
  4. `SBS7a_vs_SBS2__C>T` (`DEV`: `0.8683 [0.7629, 0.9522]`)
- **Pass Rule (`H2`):** **All `4 / 4`** pairs achieve `gamma_te_AUC_frozen >= 0.80`, stratified donor-bootstrap `95%` lower CI **`> 0.70`**, AND 12-replicate donor-specific `M2`-resampled zero-odd control mean AUC strictly inside **`[0.43, 0.57]`**.

---

## Hypothesis Family H3 — Frozen Signature-Level Exploratory Intergenic Polarity vs Intragenic TSB Correlation on `PCAWG VAL_DEV`

- **Frozen Cohort List (ZERO Re-Screening):** Exact `15` signatures (`SBS1`, `SBS12`, `SBS13`, `SBS17a`, `SBS17b`, `SBS18`, `SBS2`, `SBS22`, `SBS3`, `SBS36`, `SBS40`, `SBS5`, `SBS7a`, `SBS7c`, `SBS7d`) and `24` signature-class arms (`SBS1 C>T`, `SBS2 C>T`, `SBS3 C>A`, `SBS3 T>A`, `SBS5 C>T`, `SBS5 C>G`, `SBS5 C>A`, `SBS5 T>C`, `SBS5 T>A`, `SBS5 T>G`, `SBS7a C>T`, `SBS7c T>A`, `SBS7d T>C`, `SBS12 T>C`, `SBS13 C>G`, `SBS17a T>C`, `SBS17b T>G`, `SBS18 C>A`, `SBS22 T>A`, `SBS36 C>A`, `SBS40 C>G`, `SBS40 C>A`, `SBS40 T>A`, `SBS40 T>G`) locked in `frozen_dev_params_v03b.json` (`GENCODE v19` intergenic vs intragenic TSB).
- **Pass Rule (`H3`):** One-sided Spearman **`rho > 0`** with permutation **`p_one_sided < 0.025`** (`5,000` perms, `seed = 2026120666`) across the `15` frozen signatures (`DEV`: `rho = +0.6214`, `p_one_perm = 0.0088`), AND positive **`rho > +0.30`** on the `12` non-UV signatures (`DEV`: `rho = +0.6434`).

---

## Hypothesis Family H4 — Cross-Cohort Zero-Peeking Transfer of Frozen `PCAWG DEV SBS5` to `1000G chr18` (`hg38`, `VAL_DEV`)

- **Frozen Parameters:** Exact `pcawg_sbs5_transfer_params` from `frozen_dev_params_v03b.json` (`bc814878...`).
- **Evaluation Protocol:** 2-fold spatial-block (`(pos1 // 50000) & 1`) `hg38 chr18` Opp-reanchored marginal-preserving transfer across the **5 frozen `chr22`-positive cells**:
  1. `C>G p23` (`chr22`: `+32.84`)
  2. `C>T p23` (`chr22`: `+16.02`)
  3. `C>A p23` (`chr22`: `+32.49`)
  4. `T>A m32` (`chr22`: `+46.94`)
  5. `T>G p23` (`chr22`: `+42.85`)
- **Pass Rule (`H4`):** Single pre-registered threshold: **`>= 4 / 5`** cells achieve `reanch_dLL_M3_vs_M2 > +5.0` nats (`M3tx - mixG` logged descriptively only).

---

## Explicit Failure Decision Map (`T11-S14(e)`)

| Failed Hypothesis | Exact Consequence / Claim Withdrawn |
|---|---|
| `H1a` fails (`< 6/7`) | Withdraw general PCAWG somatic replicability of `(+2,+3)`/`(-3,-2)` `RC-odd` barcodes above `M2`; restrict to only surviving individually-replicated arms and investigate `VAL_DEV` cohort differences before `VAULT_FINAL`. |
| `H1b` fails (`< 3/4`) | **Mixture discriminator fails:** withdraw all anti-mixture claims against labelled-signature contamination (`T11-S1` re-opens); halt promotion of `PCAWG` arms as genuine `RC-odd` interactions rather than multi-signature admixtures. |
| `H1c` fails (`< 4/5`) | Withdraw cross-trinucleotide mixture-free claim (single-trinucleotide `(+2,+3)`/`(-3,-2)` persistence claim dropped). |
| `H2` fails (`< 4/4`) | Withdraw frozen-direction `gamma_te >= 0.80` unseen-donor mutational-process classifier claim for failing pairs (or as a standalone donor classifier); report `DEV`/`VAL_DEV` mismatch honestly. |
| `H3` fails (`p_one >= 0.025` or `rho_nonuv <= 0.30`) | Withdraw the exploratory intergenic-polarity vs intragenic-TSB correlation as non-replicated across tumors; keep purely as a `DEV`-only negative/exploratory observation. |
| `H4` fails (`< 4/5`) | Withdraw cross-cohort germline `PCAWG SBS5 -> 1000G` transfer claim (`chr18` non-replication). |

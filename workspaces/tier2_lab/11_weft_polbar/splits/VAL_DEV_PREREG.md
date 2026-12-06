# Locked `VAL_DEV` Pre-Registration (`AUDIT 2` Replication Protocol) — Track 11 (`WEFT-PolBar`, `v0.3`)

> **Governance (`AUDIT 1` Steer `T11-S3`):** Every parameter, arm list, test statistic, sidedness, and pass criterion below is **frozen on `DEV` PRIOR to unsealing `PCAWG validation` (`VAL_DEV`) or `1000G chr18` (`VAL_DEV`)**.
> - **Frozen DEV Parameter Artifact:** [`results/frozen_dev_params_v03.json`](../results/frozen_dev_params_v03.json)
> - **Frozen Parameter SHA256:** `a86c982db601a20d263fe3b4f52922e0e6e919a3e4f1ee2714aa26eb8c4ca838`
> - **Note on Cohorts Without `VAL_DEV` Holdouts:** `Robinson 2021` is `DEV`-only (no replication cohort). `Hwang 2025`, `Kucab 2019`, and `Zou 2021` clone holdouts are **BURNED** (`exploratory-null` only; zero confirmatory claims).

---

## Hypothesis Family H1 — Double-Barrier `RC-Odd` Interaction Beyond `M2` AND Latent 2-Component Log-Additive Mixtures (`M_mix2_global`) on `PCAWG VAL_DEV`

- **Cohort & Dedup:** `PCAWG` `split == "validation"` (`VAL_DEV`, `911` donors), canonical within-donor dedup `(donor, chrom, pos1, alt)`, identical `hg19` callable 11-mer mask and SHA256-verified `hg19_bilateral_opp_cache.npz` (`ee39a6b0...`).
- **Discriminator Role (`T11-S1`):** Under the pure additive-mixture null (Fable E6), held-out `dLL(M3 - M_mix2_global) <= 0` and purity filtering `P >= 0.70 -> P >= 0.95` shrinks `||theta_odd||` proportional to `1 - P`. Under a genuine `(+2,+3)` pair interaction (`PURE_M3`), BOTH `dLL(M3 - M2) > 0` AND `dLL(M3 - M_mix2_global) > 0` pass cleanly, single dominant trinucleotides remain positive, and `||theta_odd||` does not decay at `P >= 0.95`.
- **Pre-Registered Arm Lists, Statistics (5-Fold Donor-Held-Out CV), & One-Sided Pass Rules:**
  - **H1a (7 Named Class Arms at `P >= 0.70`):**
    1. `SBS17b T>G__p23` (`DEV`: `M3-M2 = +2827.1`, `M3-mixG = +488.8`)
    2. `SBS7a C>T__p23` (`DEV`: `+628.9`, `+451.0`)
    3. `SBS7a C>T__m32` (`DEV`: `+411.9`, `+2661.4`)
    4. `SBS13 C>G__p23` (`DEV`: `+148.8`, `+16.2`)
    5. `SBS2 C>T__p23` (`DEV`: `+52.8`, `+27.1`)
    6. `SBS40 C>A__p23` (`DEV`: `+54.0`, `+48.6`)
    7. `SBS1 C>T__p23` (`DEV`: `+55.9`, `+121.4`)
    - **Pass Rule (H1a):** One-sided positive `dLL(M3 - M2) > 0` AND `dLL(M3 - M_mix2_global) > 0` (`>= 4/5` positive folds each) on **`>= 6 / 7`** arms.
  - **H1b (3 High-Purity Class Arms at `P >= 0.95` + Purity Non-Decay):**
    1. `SBS17b T>G__p23__p95` (`DEV`: `+1698.2`, `+356.7`, `norm = 0.6979 vs 0.6568`)
    2. `SBS7a C>T__m32__p95` (`DEV`: `+149.5`, `+1116.9`, `norm = 0.1795 vs 0.1292`)
    3. `SBS2 C>T__p23__p95` (`DEV`: `+34.0`, `+11.3`, `norm = 0.1880 vs 0.1676`)
    - Plus `SBS13 C>G__p23__p95` (`norm = 0.4113 vs 0.3714`) for the `||theta_odd||` purity ratio check.
    - **Pass Rule (H1b):** **All `3 / 3`** named `P >= 0.95` arms clear `dLL(M3 - M2) > 0` AND `dLL(M3 - M_mix2_global) > 0` (`>= 4/5` folds each), AND **`>= 3 / 4`** of `{SBS17b T>G__p23, SBS7a C>T__m32, SBS2 C>T__p23, SBS13 C>G__p23}` satisfy `||theta_odd||_{P>=0.95} >= 0.90 * ||theta_odd||_{P>=0.70}` (falsifying the `(1 - P)` admixture decay scaling `<= 0.17 * norm`).
  - **H1c (6 Single-Dominant-Trinucleotide Arms — Zero Cross-Trinuc Mixture):**
    1. `SBS17b CTT>G__p23__p70` (`DEV`: `+1765.4`, `+400.1`)
    2. `SBS17b CTT>G__p23__p95` (`DEV`: `+1472.3`, `+320.2`)
    3. `SBS7a TCC>T__p23__p70` (`DEV`: `+294.2`, `+409.8`)
    4. `SBS7a TCA>T__p23__p95` (`DEV`: `+87.3`, `+446.2`)
    5. `SBS7a TCC>T__m32__p70` (`DEV`: `+449.2`, `+1044.1`)
    6. `SBS17a CTT>C__p23__p70` (`DEV`: `+365.4`, `+15.1`)
    - **Pass Rule (H1c):** **`>= 5 / 6`** arms clear BOTH `dLL(M3 - M2) > 0` AND `dLL(M3 - M_mix2_global) > 0` (`>= 4/5` folds each, provided `K_eff >= 2` and `N >= 1,500` in `VAL_DEV`).

---

## Hypothesis Family H2 — Test-Donor-Marginal & `M2`-Orthogonalized Unseen-Donor Discrimination (`gamma_te`, `Z_te`) on `PCAWG VAL_DEV`

- **Exact 4 Frozen Pairs (`P >= 0.70`, donors with `>= 200` SNVs/class, 5-fold donor CV):**
  1. `SBS17b_vs_SBS5__T>G` (`DEV`: `gamma_AUC = 0.9718, Z_AUC = 0.9844, M2_ctrl = 0.5028`)
  2. `SBS17b_vs_SBS40__T>G` (`DEV`: `gamma_AUC = 0.9255, Z_AUC = 0.9745, M2_ctrl = 0.5062`)
  3. `SBS13_vs_SBS5__C>G` (`DEV`: `gamma_AUC = 0.8515, Z_AUC = 0.8737, M2_ctrl = 0.4963`)
  4. `SBS7a_vs_SBS2__C>T` (`DEV`: `gamma_AUC = 0.8527, Z_AUC = 0.9912, M2_ctrl = 0.5220`)
- **Pass Rule (H2):** One-sided `gamma_te_AUC >= 0.80` AND `Z_te_AUC >= 0.82` on **all `4 / 4`** pairs (95% DeLong/bootstrap lower CI `> 0.70`), AND the 12-replicate donor-specific `M2`-resampled zero-odd control mean AUC stays strictly inside **`[0.43, 0.57]`** on **all `4 / 4`** pairs.

---

## Hypothesis Family H3 — Frozen Signature-Level Intergenic Polarity vs Intragenic TSB Correlation on `PCAWG VAL_DEV`

- **Frozen Cohort List (ZERO Re-Screening):** Compute intergenic (`GENCODE v19`) `log((T_p23 + 1)/(T_m32 + 1))` vs intragenic `TSB` using the exact frozen set of **`15` signatures** (`SBS1`, `SBS12`, `SBS13`, `SBS17a`, `SBS17b`, `SBS18`, `SBS2`, `SBS22`, `SBS3`, `SBS36`, `SBS40`, `SBS5`, `SBS7a`, `SBS7c`, `SBS7d`) and **`24` frozen signature-class arms** listed in `frozen_dev_params_v03.json`.
- **Pass Rule (H3):** One-sided Spearman `rho > 0` with permutation `p_one_sided < 0.025` (`5,000` perms) across the `15` frozen signatures (`DEV`: `rho = +0.6214`, two-sided `p_perm = 0.0154`), plus positive `rho > +0.30` on the `12` non-UV signatures (`DEV`: `rho = +0.6434`).

---

## Hypothesis Family H4 — Cross-Cohort Zero-Peeking Transfer of Frozen `PCAWG DEV SBS5` to `1000G chr18` (`hg38`, `VAL_DEV`)

- **Frozen Parameters:** Exact `pcawg_sbs5_transfer_params` from `frozen_dev_params_v03.json` (`a86c982d...`).
- **Evaluation Protocol:** 2-fold spatial-block (`pos1 // 50000 & 1`) `hg38 chr18` Opp-reanchored marginal-preserving transfer `_transfer_odd_preserving_marginals`, competing against `M2` (`chr18_reanch_dLL_M3_vs_M2`) and `chr18`'s own `M_mix2_global` (`chr18_reanch_dLL_M3tx_vs_mixG`) across the **5 frozen `chr22`-positive cells**:
  1. `C>G p23` (`chr22`: `M3-M2 = +32.8`, `M3tx-mixG = +28.3`) — double-barrier cell
  2. `C>T p23` (`chr22`: `+15.9`, `+27.5`) — double-barrier cell
  3. `C>A p23` (`chr22`: `+32.5`, `+99.3`) — double-barrier cell
  4. `T>A m32` (`chr22`: `+47.0`, `+26.5`) — double-barrier cell
  5. `T>G p23` (`chr22`: `+42.9`, `-1.0`) — `M3-M2`-only cell
- **Pass Rule (H4):** **`>= 4 / 5`** pre-registered cells yield total `chr18_reanch_dLL_M3_vs_M2 > 0` (`> +5.0` nats) AND **`>= 3 / 4`** double-barrier cells yield `chr18_reanch_dLL_M3tx_vs_mixG > 0` (`> +5.0` nats).

# `PRE_MERGE_DETAILS.md` — Track 11 (`11_weft_polbar` / `WEFT-PolBar`) Handoff for Unified Merge into `weft-repair`

**Target Receiving Repository:** `/home/oliver/code/weft-repair` (`WEFT-Repair`, promoted from `03_weft_repair`)
**Source Workspace:** `/home/oliver/code/weft-hillclimb/workspaces/tier2_lab/11_weft_polbar/`
**Date:** `2026-12-08`
**Confirmatory Status:** **`AUDIT 3` VERIFIED — GRADUATED TO MODE C** (Claude Fable verdict at `docs/audit/AUDIT_LOG.md` L3920–4010, commit `4aedf63`; `T11-S30`–`T11-S32` cleanup commit `bd986c94b9458f71781b284ea4afc977202ce9ad`; raw one-shot `VAULT_FINAL` commit `VAULT_RAW_COMMIT=a54130e04f2da7690419e3100d093be7006e2495`).

> **CRITICAL RULE BEFORE TOUCHING ANYTHING:**
> `VAL_DEV` (`PCAWG validation` + `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG` WGS + `1000G chr20`) are **BURNED** after their single pre-registered runs. **Never modify** any frozen Track 11 script, pre-registration, `frozen_dev_params_v03b.json`, `val_dev_audit2_results.json`, or `vault_final_audit3_*`, and **never re-run** `--split vault_final`.

---

## 1. Executive Summary: Why & How Track 11 Merges Cleanly with `WEFT-Repair`

Track 11 (`WEFT-PolBar`) grew directly out of the `weft-repair` symmetry algebra (`V_4 = R^3 \otimes R^3` split into exact `6`-df `RC-even` vs `3`-df `RC-odd` subspaces at `(+2,+3)` and `(-3,-2)`) and generalizes the discovery across human mutational signatures and germline contexts. Merging both into one unified publication inside `/home/oliver/code/weft-repair` avoids splitting one algebraic primitive and overlapping datasets across two papers, while mutually closing each track's largest gap:

1. **Exact Methodological Continuity:** Both tracks decompose `(+2,+3)`/`(-3,-2)` 2-body dinucleotide interactions orthogonal to single-site additive flanks (`M2`) and genomic pentanucleotide opportunity (`Opp[32,4,4]`), using the exact same symmetry basis (`RC-even` vs `RC-odd`).
2. **What `WEFT-PolBar` Adds to `WEFT-Repair`:**
   - **Pan-Signature Generality (`H1a`, `H1c`):** Out-of-sample `M3 vs M2` transfer across `6/7` major somatic signature classes (`SBS17b`, `SBS7a p23/m32`, `SBS13`, `SBS2`, `SBS1`; `SBS40 C>A` non-replicated) and `5/5` single-trinucleotide contexts (`CTT>G`, `TCC>T`, `TCA>G`).
   - **High-Margin Non-APOBEC Anti-Mixture Anchor (`H1b` `SBS17b T>G__p23`):** Establishes an independent primary `RC-odd` signal outside APOBEC (`alpha95 = 0.683`, `R_proj = 1.047 [1.021, 1.077]` vs largest of 32 synthetic mixture draws `0.771` and `max_exp = 0.683`, stomach/oesophagus-dominated) alongside the coupled APOBEC breast cohort (`SBS13`/`SBS2`).
   - **Formal Nested Additive-Mixture Falsification & Unseen-Sample Attribution (`H1b`, `H2`):** Quantifies directional retention at high purity (`P >= 0.95` vs `P >= 0.70`) against calibrated nested additive/`RC-even`/opposite-additive mixtures (`brentq`), plus unseen-sample etiology classification (`H2` `gamma_te` AUC `0.83–0.96` vs `0.49–0.53` for `M2` controls).
   - **Honest Boundary Conditions:** Shows where flanking structure fails purity-retention or cross-cohort replication (`SBS40 C>A` non-replication at adequate power; `SBS7a` purity-loss / non-retention caveats; exploratory `H3` polarity rank correlation withdrawn after `VAL_DEV`).
3. **What `WEFT-Repair` Adds to `WEFT-PolBar`:**
   - Deep physical-biochemical split (`RC-even` duplex `ΔG`/`Roll`/`Twist` at `(-5,-4)`/`(-5,-3)` vs `RC-odd` post-lesion repair at `(+2,+3)`).
   - Unburned somatic cohort (`POG570` `5/5` PASS + multi-lineage `OK-Seq` fork-independence `TOST`), normal human epithelium (`Wang 2023`, `Lawson 2020`, `Moore 2021`), selection-free human DNMs (`deCODE 2025`, `HGDP`), and causal yeast/human genetics (`Puzon 2026` `ung1Δ`/`REV1` + `Machado 2022`/`Taylor 2013` `AID` negative boundary).

### Critical Shared-Cohort Disclosure (Must Be Explicit in the Merged Manuscript!)
Both tracks ran on **the exact same three core dataset splits** under **two separate pre-registrations** (with `WEFT-PolBar` evaluated strictly under its own frozen `DEV` params & protocol):
- **Shared Somatic Splits:** `PCAWG discovery` (`DEV`), `PCAWG validation` (`VAL_DEV`), and `nonPCAWG` WGS `hg19` (`WGS_Other.20180413.simple.gz`, `1,865` exposure rows -> `1,589` clean samples). Thus `SBS13`/`SBS2` in `WEFT-PolBar` and `H1a`/`H1b`/`H2a`/`H2b` in `WEFT-Repair` interrogate **overlapping APOBEC tumors**, NOT two independent cohorts — **never double-count them as separate APOBEC replication cohorts**. (`SBS17b`, `SBS7a`, `SBS40`, `SBS1`, `H1b` purity retention, `H1c`, and `H2` are unique to `WEFT-PolBar`; `POG570`, `Wang`, `Lawson`, `Puzon`, `Machado`, `Taylor`, `deCODE`, `HGDP`, `Moore` are unique to `WEFT-Repair`.)
- **Shared Germline Splits:** `1000G 30x` `chr22` (`DEV`) -> `chr18` (`VAL_DEV`) -> `chr20` (`VAULT_FINAL`). Both tracks therefore test the **same `1000G` individuals across three independent autosomes**.
- **COSMIC v3 Label Non-Independence (`T11-S32`):** Per Fable `E33`, `nonPCAWG` has `0` retained sample/donor stem overlap with `PCAWG`, but the COSMIC v3 reference signatures (`sigProfiler_SBS_signatures_2019_05_22.csv`) and `nonPCAWG`/`PCAWG` exposures derive from the joint pan-cancer SigProfiler extraction; signature labels are therefore not independent (verify primary PCAWG/SigProfiler extraction citation during `M1` literature check).

### Recommended 3-Act Merged Paper Narrative Architecture
- **Act I (Theory + Pan-Signature Atlas & Anti-Mixture Validation):** Introduce the exact orthogonal $V_4$ (`RC-even` / `RC-odd`) operator; present `WEFT-PolBar` as one tight Results section + one Main Figure establishing pan-signature generalization (`H1a`, `H1c`, `H2`, `H4`) and nested-mixture falsification primarily in `SBS17b` and coupled `SBS13`/`SBS2` (`H1b`), alongside the principled triage of `SBS40`, `SBS7a`, and `H3`.
- **Act II (Physical Decomposition — Lesion Mechanics vs Post-Lesion Repair):** Transition to `WEFT-Repair`'s mechanistic split (`(-5,-4)`/`(-5,-3)` `RC-even` in germline `1000G`/`deCODE`/`HGDP`/`Moore` vs `(+2,+3)` `RC-odd` in `C>G vs C>A/T` across `PCAWG`/`nonPCAWG`/`POG570` + `OK-Seq` RFD fork-independence).
- **Act III (Causal Genetics):** `Wang 2023` + `Lawson 2020` normal epithelium -> `Puzon 2026` yeast `UNG1`/`REV1` genetic necessity proof + `Machado 2022`/`Taylor 2013` `AID` specificity boundary.

---

## 2. Complete Three-Split Confirmatory Results Ledger (`DEV` -> `VAL_DEV` -> `VAULT_FINAL`)

Data sources:
- `DEV`: [`val_dev_runner_discovery_dryrun.json`](results/val_dev_runner_discovery_dryrun.json) (`PCAWG discovery` + `1000G chr22`, `run_val_dev_audit2.py --split discovery`, matches frozen `DEV` candidate)
- `VAL_DEV`: [`val_dev_audit2_results.json`](results/val_dev_audit2_results.json) (`PCAWG validation` + `1000G chr18`, `AUDIT 2` GO `2893`)
- `VAULT_FINAL`: [`vault_final_audit3_results.json`](results/vault_final_audit3_results.json) (`nonPCAWG` WGS + `1000G chr20`, `AUDIT 3` VERIFIED `3920`; `0` NaN/Inf, `90/90` training nestedness checks `min_train_nobs_dLL_M3_vs_mixG = +4.649731`, `failures = 0`).

### 2.1 `nonPCAWG` Sample QC & Parse Funnel (`VAULT_FINAL`, Verified in `E31`–`E33`)
- `1,865` total exposure CSV rows (`27` cancer types) − `149` PCAWG overlap − `13` `Accuracy < 0.70` − `114` artifact signatures (`SBS43..60 > 0.05`, same conservative rule as `WEFT-Repair`) = **`1,589` clean unique sample names** (`0` retained PCAWG stem overlaps under `E33`) -> **`1,419` active post-MAF** (`170` clean samples contributed zero qualifying autosomal `hg19/GRCh37/hs37d5` SNVs reaching `P >= 0.70`).
- Streamed MAF lines: `28,717,344`; `n_ref_ok = 11,239,392`; `n_ref_mismatch = 9,616` (`0.0855%`); `n_mindist_lt10_dropped = 50,651`; qualifying autosomal SNVs: **`7,573,381` (`P >= 0.70`)**, **`2,015,966` (`P >= 0.95`)**.
- **Cluster Unit & Stem Check (`E32`):** `cluster_unit = "sample"` (no donor column in `WGS_Other.20180413.simple.gz`). Fable `E32` confirms `15` stem-heuristic donor pairs across all `1,589` clean samples and **`0` same-donor pairs inside any of the four `H1b P >= 0.95` cohorts**.

### 2.2 `H1a` — 5-Fold Held-Out `M3 vs M2` Class Generalization (Gate `>= 6/7`)

| Arm | `DEV` (`N` / `K` / `dLL_M3-M2` / `cos`) | `VAL_DEV` (`N` / `K` / `dLL_M3-M2` / `cos`) | `VAULT_FINAL` (`N` / `K` vs `K_80` / `K_eff` / `dLL_M3-M2` / `folds` / `tx` / `M3-mixG` / `cos`) | Status (`VAULT`) |
|---|---|---|---|---|
| `SBS17b T>G__p23` | `204,198` / `83` / `+2826.02` (`5/5`) / `1.0` | `198,124` / `96` / `+2594.55` (`5/5`) / `1.0` | `160,045` / `97` (`K_80=7, N_80=14.8k`) / `27.61` / `+2085.41` (`5/5`) / `+2077.94` (`5/5`) / `+329.28` / `0.9996` | **PASS** |
| `SBS7a C>T__p23` | `1,432,473` / `26` / `+629.47` (`5/5`) / `1.0` | `722,318` / `24` / `+302.33` (`5/5`) / `0.9912` | `4,750,046` / `116` (`K_80=5, 171k`) / `27.69` / `+2260.91` (`5/5`) / `+1829.68` (`5/5`) / `+1542.65` / `0.9975` | **PASS** *(DEV `0.731` purity caveat)* |
| `SBS7a C>T__m32` | `1,432,473` / `26` / `+417.56` (`5/5`) / `1.0` | `722,318` / `24` / `+478.59` (`5/5`) / `0.9771` | `4,750,046` / `116` (`K_80=5, 197k`) / `27.69` / `+1565.90` (`5/5`) / `+1427.24` (`5/5`) / `+9275.15` / `0.9994` | **PASS** *(VAL_DEV `0.709` non-ret. caveat)* |
| `SBS13 C>G__p23` | `35,951` / `68` / `+148.83` (`5/5`) / `1.0` | `39,520` / `63` / `+115.24` (`5/5`) / `0.9959` | `171,546` / `240` (`K_80=25, 16.6k`) / `36.81` / `+449.92` (`5/5`) / `+405.74` (`5/5`) / `+68.42` / `0.9990` | **PASS** |
| `SBS2 C>T__p23` | `53,073` / `71` / `+52.83` (`5/5`) / `1.0` | `46,620` / `66` / `+62.70` (`4/5`) / `0.9973` | `165,472` / `263` (`K_80=25, 19.2k`) / `32.32` / `+194.01` (`5/5`) / `+185.55` (`5/5`) / `+138.66` / `0.9856` | **PASS** |
| **`SBS40 C>A__p23`** | `100,121` / `319` / `+54.04` (`5/5`) / `1.0` | `114,163` / `336` / `+47.72` (`5/5`) / `0.9984` | **`45,222` / `203` (`K_80=100, 32.3k`) / `58.64` / `+8.20` (`3/5`) / `+13.51` (`3/5`) / `+40.61` / `0.9712`** | **FAIL** *(adequate-power non-repl.)* |
| `SBS1 C>T__p23` | `157,594` / `744` / `+55.93` (`5/5`) / `1.0` | `169,244` / `753` / `+81.66` (`5/5`) / `0.9924` | `189,400` / `1,198` (`K_80=200, 44.6k`) / `466.32` / `+98.78` (`5/5`) / `+88.70` (`5/5`) / `+151.60` / `0.9239` | **PASS** |

- **Totals:** `DEV 7/7` -> `VAL_DEV 7/7` -> **`VAULT_FINAL 6/7` (`PASS`)**. **`SBS40 C>A__p23` is withdrawn from cross-cohort claims** (powered above `K_80=100, N_80≈32.3k` yet scored `3/5` folds < `4/5`, per `E34`).

### 2.3 `H1b` — Matched-Cluster Purity Retention Against Calibrated Mixtures (`VAULT_FINAL`: `3 / 3` Claim Arms PASS, Gate `>= 2/3`)

Notice the **rule tightening** between `AUDIT 2` (`VAL_DEV`) and `AUDIT 3` (`VAULT_FINAL`): in `VAULT_FINAL_PREREG.md`, `H1b` switched from 4 arms under the base rule (`DEV 4/4`, `VAL_DEV 3/4` with `SBS7a m32` failing at `0.709`) to **3 claim arms (`SBS7a m32` moved to diagnostic non-claim)** under **locked floor `M >= 7, K_eff >= 3.0` AND `R_proj_ci_lo > max_expected_R_proj`**. Under this locked rule (`E26`), `PCAWG` passes **`2/3` (`DEV`)** and **`1/3` (`VAL_DEV`)** (failing `SBS2` on `DEV` & `VAL_DEV` and `SBS13` on `VAL_DEV` via the floor), whereas **`nonPCAWG` clears all floors (`M = 32, 57, 25`; `K_eff = 17.51, 18.61, 10.65`) and passes `3/3`**.

| Arm | `PCAWG DEV` (`M` / `K_eff` / `R_proj` [CI] — base vs locked) | `PCAWG VAL_DEV` (`M` / `K_eff` / `R_proj` [CI] — base vs locked) | `VAULT_FINAL` (`M` / `K_eff` / `top` / `n70->n95` / `share95` / `c95` / `c70_95` / `alpha95` [CI] / **`R_proj` [CI]** vs `max_exp` & `max_draw` [`E34`]) | Composition (`E34`) |
|---|---|---|---|---|
| **`SBS17b T>G__p23`** (`claim`) | `28` / `13.29` / `1.052 [1.021, 1.076]` (PASS / PASS) | `27` / `15.10` / `1.049 [1.022, 1.079]` (PASS / PASS) | `32` / `17.51` / `0.1156` / `113,165->72,250` (`0.6384`) / `0.0227`/`0.1322` / `0.6833 [0.643, 0.724]` / **`1.0473 [1.0205, 1.0767]`** (`> 0.6825` `max_exp`; `max_draw=0.771`, `0/16` both) — **Case `(d)` PASS** | `33` pre-MAF (`20` stomach `pfg...T` 1 study, `9` oesophagus, `2` breast, `2` pancreas) |
| **`SBS13 C>G__p23`** (`claim`, APOBEC) | `10` / `4.05` / `0.984 [0.867, 1.012]` (PASS / PASS) | `7` / `2.10` / `0.994 [0.882, 1.061]` (PASS / **FAIL `K_eff<3`**) | `57` / `18.61` / `0.1424` / `126,671->113,694` (`0.8976`) / `0.0151`/`0.0984` / `0.3189 [0.288, 0.347]` / **`1.0399 [1.0084, 1.0906]`** (`> 0.7300` `max_exp`; `max_draw=0.864`, `1/16` & `0/16`) — **Case `(d)` PASS** | `58` pre-MAF (`52` breast [`51` `PD...a` 1 series], `6` other) |
| **`SBS2 C>T__p23`** (`claim`, APOBEC subset) | `6` / `2.85` / `0.973 [0.923, 1.033]` (PASS / **FAIL floor**) | `4` / `1.72` / `0.962 [0.615, 1.037]` (PASS / **FAIL floor**) | `25` / `10.65` / `0.1972` / `95,407->75,400` (`0.7903`) / `0.0251`/`0.1193` / `0.1799 [0.153, 0.207]` / **`0.9577 [0.8339, 1.0454]`** (`> 0.6514` `max_exp`; `max_draw=0.843`, `0/16` both; **`CI_lo 0.834 < 0.843`**) — **Case `(d)` PASS** | `26` pre-MAF (`22` breast; **100% strict subset of `SBS13`** per `E32`) |
| *`SBS7a C>T__m32` (`diag`, excl. from denom)* | `25` / `5.94` / `1.168 [0.830, 1.368]` (PASS) | `23` / `12.82` / **`0.709 [0.536, 0.892]` (FAIL)** | `111` / `31.52` / `0.1155` / `4,734,383->1,233,451` (`0.2605`) / `0.0151`/`0.1615` / `0.1369 [0.118, 0.155]` / `1.0572 [0.8593, 1.2506]` (`> 0.2871`, `norm_ratio=1.4093`) — *Diag PASS (excl.)* | `112` pre-MAF (`111` melanoma) |

### 2.4 `H1c` (Single-Trinucleotide), `H2` (Classifier), `H3` (Withdrawn), & `H4` (`1000G` Germline)
- **`H1c` (`5/5` on all 3 splits, `dLL_M3_vs_M2` / `dLL_frozen_tx` — NOT anti-mixture):**
  - `SBS17b_CTT>G__p23__p70`: `DEV +1764.9/+1751.5`, `VAL +1677.1/+1668.7`, **`VAULT +1363.46/+1355.26`** (`5/5`, `N=102,116, K=97` [`K_80=10, 12.9k`], `K_eff=26.99`, **`top=0.1143`** [`T11-S30` fix!], `M3-mixG=+281.82`).
  - `SBS17b_CTT>G__p23__p95`: `DEV +1472.0/+1457.8`, `VAL +1188.4/+1176.3`, **`VAULT +963.77/+958.18`** (`5/5`, `N=65,335, K=32` [`K_80=5, 13.7k`], `K_eff=18.98`, `top=0.1049`, `M3-mixG=+203.62`).
  - `SBS7a_TCC>T__p23__p70`: `DEV +313.6/+50.8`, `VAL +233.2/+76.6`, **`VAULT +1354.45/+439.91`** (`5/5` / `4/5`, `N=2,054,407, K=115` [`K_80=25`], `K_eff=34.23`, `top=0.1085`, `M3-mixG=+1635.20`).
  - `SBS7a_TCC>T__m32__p70`: `DEV +506.4/+398.9`, `VAL +440.2/+374.9`, **`VAULT +1828.89/+1466.56`** (`5/5`, `N=2,054,407, K=115` [`K_80=5`], `K_eff=34.23`, `top=0.1085`, `M3-mixG=+3700.25`).
  - `SBS13_TCA>G__p23__p70`: `DEV +102.4/+91.4`, `VAL +92.9/+71.4`, **`VAULT +289.46/+178.90`** (`5/5`, `N=71,178, K=240` [`K_80=25, 6.4k`], `K_eff=43.16`, `top=0.0836`, `M3-mixG=+41.58`).
- **`H2` (`4/4` on all 3 splits, `gamma_te` ONLY using frozen `DEV` `delta_dev` — NOT anti-mixture):**
  - `SBS17b_vs_SBS5__T>G`: `DEV 0.9735`, `VAL 0.9329`, **`VAULT 0.9593 [0.9210, 0.9888]`** (`n=(67, 92)` vs `n_80=10/class`; `M2_ctrl=0.5033`).
  - `SBS17b_vs_SBS40__T>G`: `DEV 0.9260`, `VAL 0.9086`, **`VAULT 0.8938 [0.8094, 0.9644]`** (`n=(67, 26)` vs `15/class`; `M2_ctrl=0.5256`).
  - `SBS13_vs_SBS5__C>G`: `DEV 0.8538`, `VAL 0.8357`, **`VAULT 0.8275 [0.7689, 0.8765]`** (`n=(121, 121)` vs `40/class`; `M2_ctrl=0.5089`).
  - `SBS7a_vs_SBS2__C>T`: `DEV 0.8732`, `VAL 0.9074`, **`VAULT 0.9194 [0.8749, 0.9557]`** (`n=(115, 129)` vs `30/class`; `M2_ctrl=0.4938`; carries `SBS7a` purity caveat).
- **`H3` (Withdrawn):** `DEV` polarity-vs-consistency rank correlation `rho = 0.6214` (`15` sigs, `p = 0.0076`) -> `VAL_DEV rho = 0.3250, p_one_perm = 0.11338` -> **`WITHDRAWN`** (omitted from `VAULT_FINAL`).
- **`H4` (`1000G` frozen `PCAWG DEV SBS5` transfer, `5/5` > `+5.0` nats across `chr22 -> chr18 -> chr20`, same individuals):**
  - `C>G__p23`: `DEV +32.84`, `VAL +38.63`, **`VAULT +49.66`** (`n_test=99,474`; `M3_tx vs mixG = +61.10`).
  - `C>T__p23`: `DEV +16.02`, `VAL +32.11`, **`VAULT +13.57`** (`n_test=466,041`; `M3_tx vs mixG = +35.41`).
  - `C>A__p23`: `DEV +32.49`, `VAL +91.67`, **`VAULT +57.95`** (`n_test=109,378`; `M3_tx vs mixG = +222.24`).
  - `T>A__m32`: `DEV +46.94`, `VAL +123.61`, **`VAULT +86.99`** (`n_test=66,038`; `M3_tx vs mixG = +49.31`).
  - `T>G__p23`: `DEV +42.85`, `VAL +94.70`, **`VAULT +72.84`** (`n_test=72,318`; **`M3_tx vs mixG = -10.81`** -> proves `H4` is direction above `M2` only!).

---

## 3. Binding External Audit Guardrails (`T11-S23`–`T11-S32` DO / DO NOT Rules for the Merged Manuscript)

Claude Fable enforced strict interpretive rules across `AUDIT 2` and `AUDIT 3`. Violating any of these in the merged paper will break audit compliance:

1. **Frame `H1b` as TWO independent single-study signals, NOT three (`T11-S27`, `T11-S32`):**
   - **Primary Signal:** `SBS17b T>G__p23` (`33` pre-MAF / `32` post-MAF, dominated by `20` stomach `pfg...T` samples from one study + `9` oesophagus + `2` breast + `2` pancreas). Its high amplitude (`0.683`) and clean separation (`1.047` vs `max_draw 0.771`) belong to `SBS17b` alone and must NEVER be lent to APOBEC (`T11-S23`).
   - **Secondary Signal:** Coupled APOBEC (`SBS13 C>G__p23`, `58` pre-MAF / `57` post-MAF, `90%` [`52/58`] breast with `51` `PD...a` from one series; `SBS2 C>T__p23`, all `26/26` pre-MAF strictly a subset of `SBS13`, `25` post-MAF, thinnest margin with `CI_lo 0.834 < 0.843` max runtime mixture draw). Never call `SBS13` and `SBS2` two independent replications, and explicitly state single-study dominance (`E34`).
2. **Keep ALL THREE `H1b` anti-mixture qualifiers (`T11-S32`):**
   - Anti-mixture falsification on `VAULT_FINAL` applies only relative to (i) the two calibrated synthetic mixture families (`mix_add_rceven_vs_flat`, `mix_opposite_additive`), (ii) adjustment for contamination by COSMIC-labelled signatures, and (iii) **emulated** per-sample posteriors on `nonPCAWG` (validated against per-mutation SigProfiler posteriors on `PCAWG` only, `E26`).
3. **NEVER resurrect dead simulation figures (`T11-S26`, `T11-S27`, `T11-S24`):**
   - **NEVER** cite unfloored power figures (`"M=7: 80%"` / `"0% genuine power loss"`), **NEVER** quote `"0/32 mixture FPR"` from `v04_power_certificates_dev_val.json` (in `E29` Fable proved that transfer filter mechanically rejects synthetic directions `0/1000`), and **NEVER** quote the `v02` unnested `"0.06–0.08"` mixture benchmark.
   - Instead, cite Fable **`E28`** for floor-aware power (`SBS13`: `0.355` at `M=7`, `0.79` at `M=10`, `0.955` at `M=12`, `1.00` at `M=15`; `SBS2`: `0.775` at `M=7`, `0.955` at `M=8`, `1.00` at `M=9`) and Fable **`E29`** for the locked rule's false-pass rate without the direction filter (`SBS13` geometry: **`2.5–6.5%`** for `add+RCeven vs flat` [`13/200`, `9/200`, `5/200`] and **`0.5–1.0%`** for `opposite_additive` [`2/200`, `1/200`], cutting passes 3x–4x vs the base purity rule). Also state that `tx_ok` is **NOT** anti-mixture evidence.
4. **Keep `H1c`, `H2`, and `H4` strictly outside anti-mixture claims (`T11-S23`, `T11-S32`):**
   - `H1c` and `H4` prove out-of-sample `M3` direction persistence above `M2` only (note `H4` `T>G__p23` vs `mixG = -10.81`, and `1000G chr22/chr18/chr20` share the same individuals).
   - `H2` uses `gamma_te` ONLY (unconditional `gamma` calibration showed exact expectation `-1.2e-15` and burden-imbalanced `AUC ≈ 0.50` in `v03b_e13_e14_gamma_calibration.json`) and proves unseen-sample signature classification, not anti-mixture retention.
5. **Report Failures & Caveats Openly:**
   - `SBS40 C>A__p23` (`H1a` `nonPCAWG` `3/5` folds): report as a **non-replication at adequate certified power** (`K=203 vs 100, N=45,222 vs ~32,300`, `E34`) — do not excuse it via lower burden (`T11-S32`).
   - `SBS7a`: note `DEV 0.731` purity loss on `p23`, `VAL_DEV 0.709` non-retention on `m32` (diagnostic only on `nonPCAWG`), and carry that caveat into `H2 SBS7a_vs_SBS2`.
   - `H3`: report as tested and withdrawn after failing `VAL_DEV` (`rho=0.621 -> 0.325, p=0.113`).
6. **Provenance Rules (`T11-S31`):**
   - Cite Fable `E32`/`E33`/`E34` for funnel, donor stems, `SBS2 ⊂ SBS13` overlap, zero PCAWG stem match, and cohort tumor compositions. Do NOT invent or cite unscripted build line breakdowns for why `170` clean `nonPCAWG` samples were inactive (`E31`/`T11-S31`). Any new post-hoc script run on `nonPCAWG`/`chr20` for publication plotting/breakdowns MUST be committed and explicitly labelled **post-hoc exploratory**.

---

## 4. Exploratory Branches Fenced Outside Confirmatory Claims

Include or cite these ONLY as explicitly fenced `DEV`-only / methodological supporting context (same firewall as `weft-repair`'s `Petljak`/`Zou` vs Phase 3 confirmatory boundary):
- **`v01_polbar_gate_step4_tk6_kucab.py` (`results/v01_polbar_gate_step4_tk6_kucab.json`):** `DEV`-only chemical mutagen triage (`Hwang 2025` TK6, `Kucab 2019`, `Zou 2021`). Confirmatory claims do NOT depend on this.
- **`v02_polbar_pole_pold1_and_bilateral.py` (`results/v02_polbar_pole_pold1_and_bilateral.json`):** `DEV`-only `Robinson 2021` `POLE`/`POLD1` exo-domain check + early `PCAWG DEV` bilateral atlas scan + synthetic `M2` null calibration.
- **`v03b_e13_e14_gamma_calibration.json`:** Synthetic calibration justifying why `H2` uses `gamma_te` ONLY and fails `gamma_raw` under unequal cohort burdens.
- **`v04_nonpcawg_bridge_validation.json`:** `PCAWG DEV` & `VAL_DEV` pre-unseal validation of the `nonPCAWG` emulated posterior & QC filter (`20/20` exact pass/fail parity, `98.5–99.6%` 96-channel concordance).
- **`v04_power_certificates_dev_val.json`:** Valid `K_80`/`n_80` rough power guides for `H1a`/`H1c`/`H2`; **DO NOT** quote its `H1b` unfloored power or `mixture_fpr_table` (`T11-S26`, `T11-S27`).

---

## 5. Exact Artifact Inventory, SHA256 Locks & Technical Merge Pitfalls

### 5.1 Complete `11_weft_polbar` File Map
- **Splits / Pre-Registrations (`workspaces/tier2_lab/11_weft_polbar/splits/`):**
  - `SPLIT_PROTOCOL.md` (`07778f77e61593e791ce633164bab9cf49c1fca9a4f49518cc8cedc5c576d595`)
  - `VAL_DEV_PREREG.md` (`e951488ea9b21149c0a64303003d7c024662ac8ce4faf9c135dfa9206d0b6af6`)
  - `VAULT_FINAL_PREREG.md` (`2fe0688c3a750f07b3c355beb5e9a329f5f903829d46f57d001bbc0b25d80b8a`) — **LOCKED / IMMUTABLE**
- **Scripts (`workspaces/tier2_lab/11_weft_polbar/scripts/`):**
  - Core & Engine (`v01`–`v03b`): `weft_phys_ref.py`, `v01_polbar_gate_steps1to3.py`, `v01_polbar_gate_step4_tk6_kucab.py`, `v02_polbar_pole_pold1_and_bilateral.py`, `v03_polbar_audit1_pass2.py`, `v03b_polbar_audit1_pass3.py`, `v03b_e13_e14_gamma_calibration.py`, `v03b_h1b_nested_oracle_fail.py`
  - Confirmatory & Verifiers:
    - `run_val_dev_audit2.py` (`322139dd91a10943efd7a314ff67c092e5ad19cc24b35081d04aa53798017c47`) — **LOCKED**
    - `run_vault_final_audit3.py` (`ffabeea6009ccec27a41d8835a14d9795163336cd028c2a867fcc33e9428f6ce`) — **LOCKED**
    - `verify_polbar_integrity.py` (`a3a88b80ff1f6879c3664eddbefc462125596a366d55dafbc497ad2b724fb256`) — `6/6` suites pass!
  - Pre-unseal helpers: `v04_validate_nonpcawg_bridge_on_pcawg.py`, `v04_power_certificates_dev_val.py`
- **Results (`workspaces/tier2_lab/11_weft_polbar/results/`):**
  - `frozen_dev_params_v03.json` (historical Pass 2), **`frozen_dev_params_v03b.json`** (`bc814878b4871eda2d0547885a9ec65615405801c01be3c7b75f2767971d2a54` — **LOCKED**)
  - `val_dev_runner_discovery_dryrun.json`, **`val_dev_audit2_results.json`** (`9d3ad52961522adc441fa721f0bbc0dc5395d0cddc10d6a0cafd2bd4f9ef7d68` — **LOCKED**)
  - **`vault_final_audit3_prerun_digests.txt`** (`c3e5dfbf1a6072fbb26991aa5f010c8ed7ba4a9ac34fb4160849506863cdc04f` — **LOCKED**)
  - **`vault_final_audit3_stdout.log`** (`10b0131786c310db15a500c85428fb9efa5e9022b0dc01c198314dd8429eec92` — **LOCKED**)
  - **`vault_final_audit3_results.json`** (`787b84c4249db280ba7061999dca4939b3c88e63ca6fec9c82b5de1bc77689b7` — **LOCKED**)
  - Exploratory/DEV/Bridge JSONs: `v01_polbar_gate_steps1to3.json`, `v01_polbar_gate_step4_tk6_kucab.json`, `v02_polbar_pole_pold1_and_bilateral.json`, `v03_polbar_audit1_pass2.json`, `v03b_e13_e14_gamma_calibration.json`, `v03b_h1b_nested_oracle_fail.json`, `v03b_polbar_audit1_pass3.json`, `v04_nonpcawg_bridge_validation.json`, `v04_power_certificates_dev_val.json`
- **Audit Trail to Archive Verbatim into `weft-repair` (`docs/audit/`):**
  - All 6 Track 11 handoffs in `/home/oliver/code/weft-hillclimb/docs/audit/`: `HANDOFF_11_WEFT_POLBAR_AUDIT_1.md`, `HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS2.md`, `HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS3.md`, `HANDOFF_11_WEFT_POLBAR_AUDIT_2.md`, `HANDOFF_11_WEFT_POLBAR_VAULT_PREUNSEAL.md`, **`HANDOFF_11_WEFT_POLBAR_AUDIT_3.md`**.
  - All 6 Claude Fable entries in `/home/oliver/code/weft-hillclimb/docs/audit/AUDIT_LOG.md` starting at lines **`2187`** (`AUDIT 1` Pass 1), **`2496`** (`AUDIT 1` Pass 2), **`2645`** (`AUDIT 1` Pass 3 GO), **`2893`** (`AUDIT 2` GO), **`3431`** (`VAULT_FINAL` Pre-Unseal GO), and **`3920`**–`4010` (`AUDIT 3` VERIFIED).
  - Track 11 lab notebook entries: **Entries 008–015** in `/home/oliver/code/weft-hillclimb/workspaces/tier2_lab/LAB_NOTEBOOK.md` (save an extract / `LAB_NOTEBOOK_TRACK11_ARCHIVE.md` in `weft-repair` alongside `LAB_NOTEBOOK.md`).

### 5.2 Four Technical Pitfalls When Migrating Code into `/home/oliver/code/weft-repair`
1. **DO NOT Merge/Deduplicate `weft_phys_ref.py` and `weft-repair/scripts/weft_phys.py`:**
   - `weft_phys_ref.py` (`1fa3e4d3fd4af1b9e6b8c8f43c272e8c00956710c09a9ef39c5ec08502cb85f1`) and `weft-repair/scripts/weft_phys.py` (`d061fdb4bcfe5747093fe1bae02e0678df0bfbc29d74265680253fed541da3f4`) differ in IPF stopping convergence (`tol * max(1.0, tot)` vs `tol`). Replacing `weft_phys_ref.py` breaks frozen Track 11 SHA256s in `vault_final_audit3_prerun_digests.txt`!
   - **Clean Housing Solution:** Keep Track 11's scripts, splits, and JSONs in a dedicated immutable subdirectory inside `weft-repair` (e.g., `polbar/` or `tracks/polbar/` preserving `scripts/`, `results/`, `splits/` verbatim without modifying any line) and keep `weft-repair`'s existing `scripts/` + `src/weft_repair/` untouched (with an explicit note in `README.md` / plotting adapters).
2. **`REPO_ROOT = SCRIPT_DIR.parents[3]` & `SCRATCH_DIR` Path Coupling (`v01_polbar_gate_steps1to3.py` L52–54):**
   - `v01` sets `REPO_ROOT = SCRIPT_DIR.parents[3]` (expecting 4 levels deep: `repo/workspaces/tier2_lab/11_weft_polbar/scripts/`) and resolves `SCRATCH_DIR = REPO_ROOT / "scratch" / "tier2_lab" / "11_weft_polbar"`, where `hg19_bilateral_opp_cache.npz` (`ee39a6b0...`, listed in `vault_final_audit3_prerun_digests.txt`) is cached.
   - If you move `11_weft_polbar/` to `weft-repair/polbar/` (only 2 levels deep!) without keeping a matching relative layout or `scratch/tier2_lab/11_weft_polbar/hg19_bilateral_opp_cache.npz`, **re-running `verify_polbar_integrity.py` or `v01`–`run_vault_final_audit3.py` `--split discovery` would resolve the wrong `REPO_ROOT` unless symlinked/structured properly** — and editing `v01` would change its SHA256! Either preserve `workspaces/tier2_lab/11_weft_polbar/` / create a parity symlink or document read-only archive verification + `sha256sum` checking without modifying `.py` bytes.
   - Also check `/home/oliver/code/weft-hillclimb/scratch/tier2_lab/11_weft_polbar/hg19_bilateral_opp_cache.npz`: copy that cache (SHA256 matching `vault_final_audit3_prerun_digests.txt`) into `weft-repair/scratch/...` if you ever want `--split discovery` regression checks to run without rebuilding `hg19` opportunity from `hg19.fa.gz`.
3. **Python Environment:**
   - System `python3` has no `numpy`; always run Track 11 verification/plotting with **`/home/oliver/micromamba/envs/chimera/bin/python`** (`Python 3.12.16`, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.2`).
4. **`MANUSCRIPT_PROTOCOL.md` Alignment:**
   - `/home/oliver/code/weft-repair/docs/MANUSCRIPT_PROTOCOL.md` governs Mode C (`M1`–`M7`): any figure specification for `WEFT-PolBar` results (`FIGURE_SPEC.md` §1) should supply ONLY abstract figure messages + verified JSON artifact paths (never chart styling) and let Opus handle figure design/legends cleanly.

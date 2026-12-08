# Locked `VAULT_FINAL` Pre-Registration (`AUDIT 3` Confirmatory Protocol) — Track 11 (`WEFT-PolBar`, `v0.3b`)

> **Governance (`AUDIT 2` Pre-Unseal Steer `T11-S22`):** Every hypothesis, fixed denominator, arm list, floor, statistical rule, frozen parameter artifact, seed, and failure-decision map below is **locked PRIOR to unsealing `VAULT_FINAL` (`nonPCAWG` WGS and `1000G chr20`)**. Zero arms, pairs, directions, thresholds, or evaluation formulas may be modified after unsealing.
> - **Frozen `DEV` Parameter Artifact (Unchanged from Pass 3):** [`results/frozen_dev_params_v03b.json`](../results/frozen_dev_params_v03b.json) (`SHA256`: `bc814878b4871eda2d0547885a9ec65615405801c01be3c7b75f2767971d2a54`)
> - **Locked `VAULT_FINAL` Execution Runner:** [`scripts/run_vault_final_audit3.py`](../scripts/run_vault_final_audit3.py) (`SHA256`: `ffabeea6009ccec27a41d8835a14d9795163336cd028c2a867fcc33e9428f6ce`)
> - **Pre-Unseal Validation Artifacts (`DEV` + `VAL_DEV` Only, Zero Vault I/O):**
>   - Bridge Validation: [`scripts/v04_validate_nonpcawg_bridge_on_pcawg.py`](../scripts/v04_validate_nonpcawg_bridge_on_pcawg.py) (`6ce1067c...`) -> [`results/v04_nonpcawg_bridge_validation.json`](../results/v04_nonpcawg_bridge_validation.json) (`dfdcdb7a...`)
>   - Power Certificates: [`scripts/v04_power_certificates_dev_val.py`](../scripts/v04_power_certificates_dev_val.py) (`a9bf000c...`) -> [`results/v04_power_certificates_dev_val.json`](../results/v04_power_certificates_dev_val.json) (`957ab605...`)
> - **Locked Pass-3 Imported Engine Modules (Byte-Identical to `e408585f`):**
>   - `scripts/v03b_h1b_nested_oracle_fail.py`: `711e445ead50fa693362f8ef80f83f4eea4dbed6c969b559c63d5cf98bbe2036`
>   - `scripts/run_val_dev_audit2.py`: `322139dd91a10943efd7a314ff67c092e5ad19cc24b35081d04aa53798017c47`
>   - `scripts/v03b_polbar_audit1_pass3.py`: `4313a7e0a37860a232fb2cbb60160e1e1f02d86b03de4344b5497af5c5faaa0b`
>   - `scripts/v02_polbar_pole_pold1_and_bilateral.py`: `5fe4bf82466413559ee9c764c8858dbb023e7932a9abb87c8a0dd5b41bd46c18`
>   - `scripts/v01_polbar_gate_steps1to3.py`: `15dd0b5394d0632e7e44907da7d0a66f6f0c138b9cabd13908d25a3ae07b513a`
>   - `scripts/weft_phys_ref.py`: `1fa3e4d3fd4af1b9e6b8c8f43c272e8c00956710c09a9ef39c5ec08502cb85f1`
>   - `hg19_bilateral_opp_cache.npz`: `ee39a6b076446c7675436f25a9147de692e5cc33b3ccd066ddb3f645bf41a9cf`

---

## 1. Cohort Provenance, Prior-Knowledge Disclosure, & Cluster Unit (`T11-S22`)

1. **`nonPCAWG` WGS (`VAULT_FINAL` Somatic Replication Cohort):**
   - **Inputs & Exclusion:** `/home/oliver/code/WEFT/data/nonpcawg/WGS_Other.20180413.simple.gz`, `nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv`, and `sigProfiler_SBS_signatures_2019_05_22.csv`. Build filter: `{"GRCh37", "hg19", "hs37d5"}`, `Variant_Type in {"SNP", "SNV"}`, autosomes `chr1..chr22`. Strict zero-overlap exclusion against `PCAWG`: exact match against `pcawg_donor_split_v1.tsv` + all ID columns of `pcawg_sample_sheet.tsv` plus prefix match (`len >= 7` non-digit `submitter_donor_id`).
   - **Prior Knowledge Disclosure (`T11-S22`):** The `nonPCAWG` WGS file format and Bayes-posterior formula were learned solely from frozen parent pipeline [`/home/oliver/code/WEFT/benchmarks/a1_nonpcawg_extract.py`](file:///wsl.localhost/Ubuntu-24.04/home/oliver/code/WEFT/benchmarks/a1_nonpcawg_extract.py) and Track 03's pre-unseal handoff [`HANDOFF_03_WEFT_REPAIR_VAULT_PREUNSEAL.md`](../../../../docs/audit/HANDOFF_03_WEFT_REPAIR_VAULT_PREUNSEAL.md). Zero `nonPCAWG` files were ever opened or inspected by Track 11, zero Track 03 vault result files were consulted, and every Track 11 arm/pair was locked from `PCAWG DEV` in `frozen_dev_params_v03b.json` (`bc814878...`) prior to `AUDIT 1`.
   - **Cluster Unit:** `sample` (`Sample Names` in `nonPCAWG` WGS exposures). Deduplication key: `(sample, chrom, pos1, alt)`.
   - **Emulated Posterior & Filter Bridge:** `Accuracy >= 0.70`, artifact signature fraction `sum(SBS43..SBS60)/sum(all_SBS) <= 0.05`, exact Bayes posterior `P(sig | sample, 96-ch) >= 0.70` (`>= 0.95` for `H1b`/`H1c_p95`), `hg19.fa.gz` 11-bp uppercase window mask (`valid11`) + reference base equality (`arr[pos0] == ref`), and same-sample `min_dist >= 10 bp`. Validated in `v04_nonpcawg_bridge_validation.json` with **20/20** pass/fail parity against official `PCAWG` on both `DEV` (`H1a 7/7`, `H1b 4/4`, `H1c 5/5`, `H2 4/4`) and `VAL_DEV` (`H1a 7/7`, `H1b 3/4` with `SBS7a C>T__m32` still failing at `R_proj = 0.7272`, `H1c 5/5`, `H2 4/4`), `0.9852–0.9961` 96-channel label concordance, and matching matched-bin contamination (`1 - P`).
2. **`1000G 30x chr20` (`H4` Germline Replication):** Same `2,504` unrelated `1000 Genomes` individuals as `chr22` (`DEV`) and `chr18` (`VAL_DEV`) evaluated on an **independent chromosome (`chr20`, `GRCh38`)**, tagged `"provenance_note": "third_same_individual_independent_chromosome_1000G_chr20"`.

---

## 2. Pre-Registered Hypotheses, Fixed Denominators, Floors, & Decision Rules

All parameters are loaded strictly from `frozen_dev_params_v03b.json` (`bc814878...`). **`H3` (polarity vs TSB correlation) FAILED on `VAL_DEV` (`rho = 0.3250, p_one_perm = 0.11338`, withdrawn)** and is **OMITTED** from `VAULT_FINAL`. Every family below uses a **fixed denominator** (`K` or `M` below floor counts as **FAIL**, never dropped).

| Family | Arms / Pairs (Fixed Denom) | Arm-Level Pass Rule & Sample/Burden Floor | Family Pass Rule | Anti-Mixture / Scope Caveats |
|---|---|---|---|---|
| **`H1a`** | Same `7` class arms (`P >= 0.70`) | `K >= 3` samples, `req = ceil(0.8 * min(5, K))`, frozen `tx dLL > 0` (`>= req` folds) AND 5-fold CV `dLL(M3-M2) > 0` (`>= req` folds) | **`>= 6 / 7`** | Replicates `+2,+3`/`-3,-2` direction above `M2` only (NOT anti-mixture evidence); `SBS7a p23` carries `DEV` purity loss (`0.731`); `SBS7a m32` not retained (`VAL_DEV 0.709`); `SBS40`/`SBS1` have no `H1b` test. |
| **`H1b`** | **Claim (`3` arms):** `SBS17b T>G__p23` *(primary high-margin arm)*, `SBS13 C>G__p23`, `SBS2 C>T__p23`. *(Descriptive non-claim diagnostic only, outside denom: `SBS7a C>T__m32`)* | **`M >= 7` AND `K_eff_p95 >= 3.0`**; `tx_ok` (`P>=0.95` frozen transfer `>= req` folds); matched `alpha_proj(0.95) > 0` & 95% lower CI `> 0` (`B=1,000, seed=2026120688`); `R_proj >= 0.85`; **AND Fable rule: `R_proj_ci95_lo > max_expected_R_proj`** from runtime calibrated nested oracle (`seed=2026120899+idx`) | **`>= 2 / 3`** | Scoped strictly to contamination by *labelled* `SigProfiler` signatures. Report `M`, `K_eff`, `top_sample_share`, `share95`, and mixture `expected_pop_R_proj` for every arm; do not lend `SBS17b`'s margin to `SBS13`/`SBS2`. `H1b` passes are restricted strictly to passing `H1b` arms (never `H1c` or `H2`). |
| **`H1c`** | Same `5` clean single-trinuc arms | `K >= 3`, `K_eff >= 2.0`, `N >= 1,500`, frozen `tx dLL > 0` (`>= req` folds) AND 5-fold CV `dLL(M3-M2) > 0` (`>= req` folds) | **`>= 4 / 5`** | Cross-trinucleotide-mixture-free persistence above `M2` only (NOT standalone anti-mixture evidence). `SBS7a TCC>T` arms carry purity-loss / non-retention notes. |
| **`H2`** | Same `4` frozen bilateral pairs (`P >= 0.70`, `>= 200` SNVs/sample) | **`nA >= 5` AND `nB >= 5`**, `gamma_te_AUC >= 0.80`, stratified sample bootstrap `95%` lower CI `> 0.70` (`B=2,000, seed=2026120699`), 12-rep `M2`-null AUC in `[0.43, 0.57]` | **`4 / 4`** | Unseen-sample `gamma_te` signature discrimination (`gamma_te` ONLY). `SBS7a_vs_SBS2__C>T` carries `SBS7a` purity caveat (`0.731` / `0.709`). |
| **`H4`** | Same `5` frozen `chr22` cells on **`1000G chr20`** (`hg38`) | 2-fold 50-kb spatial-block re-anchored transfer `reanch_dLL_M3_vs_M2 > +5.0` nats (`assert LL_nobs(M3) >= LL_nobs(mixG) - 1e-3`) | **`>= 4 / 5`** | Same 1000G individuals as `chr22`/`chr18` on an independent autosome (`chr20`). |

---

## 3. Empirical `>= 80%` Power Certificates (`DEV + VAL_DEV`, [`v04_power_certificates_dev_val.json`](../results/v04_power_certificates_dev_val.json))

Obtained via subsampling without replacement on official `PCAWG DEV + VAL_DEV` (`K_avail` / `M_avail` pooled):

- **`H1a` (`7` arms):** `SBS17b T>G__p23` (`K_80=7, N~14.8k`), `SBS7a C>T__p23` (`5, ~170.6k`), `SBS7a C>T__m32` (`5, ~196.7k`), `SBS13 C>G__p23` (`25, ~16.6k`), `SBS2 C>T__p23` (`25, ~19.2k`), `SBS40 C>A__p23` (`100, ~32.3k`), `SBS1 C>T__p23` (`200, ~44.6k`).
- **`H1c` (`5` arms):** `SBS17b_CTT>G__p23__p70` (`10, ~12.9k`), `SBS17b_CTT>G__p23__p95` (`5, ~13.7k`), `SBS7a_TCC>T__p23__p70` (`25, ~495.8k`), `SBS7a_TCC>T__m32__p70` (`5, ~93.7k`), `SBS13_TCA>G__p23__p70` (`25, ~6.4k`).
- **`H2` (`4` pairs):** `SBS17b_vs_SBS5__T>G` (`10/class`), `SBS17b_vs_SBS40__T>G` (`15/class`), `SBS13_vs_SBS5__C>G` (`40/class`), `SBS7a_vs_SBS2__C>T` (`30/class`).
- **`H1b` (`3` claim arms — Base Rule vs Fable Rule `R_proj_ci_lo > max_mix_expected_R`):**
  - `SBS17b T>G__p23`: `>= 100%` power at all tested `M >= 4` under BOTH Base and Fable rules (`mix_exp_R = 0.6981`, mixture FPR `0/32` at `M=7, 15, 28`).
  - `SBS13 C>G__p23`: `M=4` (`36.7%` Base / `36.7%` Fable), **`M=7` (`80.0%` / `80.0%`)**, `M >= 10` (`96.7–100%` / `96.7–100%`; `mix_exp_R = 0.6772`, mixture FPR `0/32`).
  - `SBS2 C>T__p23`: `M=4` (`100%` Base vs `76.7%` Fable due to single-donor concentration bootstrap tails), **`M >= 7` (`100%` Base / `100%` Fable)** (`mix_exp_R = 0.7109`, mixture FPR `0/32`).
  - *Justification of paired `M >= 7, K_eff >= 3.0` floor + Fable rule:* At `M >= 7, K_eff >= 3.0`, Fable's `CI_lo > mix_exp_R` rule costs `0%` genuine power across all 3 arms while closing small-`M` equal-donor false passes observed in Fable E24 (`2/48` `SBS13`, `6/48` `SBS2`). Any vault arm with `M < 7` or `K_eff < 3.0` fails on power/floor grounds and is distinguished cleanly from well-powered non-replication.

---

## 4. Explicit `VAULT_FINAL` Failure Decision Map & Post-Unseal Execution Protocol (`T11-S21`/`S22`/`S25`)

| Failed `VAULT_FINAL` Family | Exact Consequence / Claim Restricted or Withdrawn |
|---|---|
| `H1a` fails (`< 6/7`) | Restrict `nonPCAWG` somatic replicability strictly to surviving individually passing arms; diagnose against power certificates (e.g. if `SBS40` has `< 100` or `SBS1` has `< 200` samples). |
| `H1b` fails (`< 2/3`) | Labelled-signature anti-mixture claim fails to replicate in `nonPCAWG`; if `SBS17b` passes cleanly (`R_proj >= 0.85, CI_lo > mix_exp_R`) while APOBEC arms fail floor/power (`M < 7` or `K_eff < 3`), restrict anti-mixture claims to **`SBS17b T>G__p23` ONLY**. |
| `H1c` fails (`< 4/5`) | Withdraw external-cohort cross-trinucleotide-mixture-free claim on failing single-trinuc arms. |
| `H2` fails (`< 4/4`) | Withdraw zero-parameter `nonPCAWG` `gamma_te >= 0.80` unseen-sample classifier claim for any failing pair (separating under-powered `n < n_80` vs non-replication). |
| `H4` fails (`< 4/5`) | Withdraw `chr20` independent-chromosome germline replication for `PCAWG SBS5 -> 1000G`. |

**Mandatory Execution & Log Protocol (`T11-S21` & `T11-S25`):**
1. Do NOT run `--split vault_final --confirm-audit2-preunseal-go` until Claude Fable issues Pre-Unseal GO in `docs/audit/AUDIT_LOG.md` and O.J.R. explicitly authorizes unseal.
2. Before running, capture exact pre-run SHA256 digests (`sha256sum ... > results/vault_final_audit3_prerun_digests.txt`).
3. Execute **at most once** with stdout saved verbatim to `results/vault_final_audit3_stdout.log`. If aborted before `results/vault_final_audit3_results.json` is written, STOP and diagnose without editing runner/PREREG. Commit stdout, pre-run digests file, and `vault_final_audit3_results.json` before `AUDIT 3`.

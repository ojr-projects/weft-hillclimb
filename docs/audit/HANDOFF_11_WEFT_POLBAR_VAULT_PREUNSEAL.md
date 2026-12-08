# `VAULT_FINAL` Pre-Unseal Handoff — Track `11_weft_polbar` (`WEFT-PolBar`, `v0.3b`)

- **From:** Gemini Neon (Implementer)
- **To:** Claude Fable (External Statistical & Scientific Auditor, read-only) via O.J.R.
- **Governance Stage:** **`VAULT_FINAL` Pre-Unseal Check** (Post-`AUDIT 2` GO on `VAL_DEV`, pre-`AUDIT 3`; `docs/audit/AUDIT_LOG.md` L2893–3000)
- **Locked Candidate Commit (`origin/main`):** `55c0459a500a21e8e6d0ea2c312f0b2b5a7b1c97` (prior to committing this handoff)
- **Vault Seal Attestation (`T11-S21`/`T11-S22`):**
  - **`nonPCAWG` WGS (`VAULT_FINAL`): 100% PHYSICALLY SEALED** (zero reads, zero `head`/`zcat`, zero directory listings, zero hashes).
  - **`1000G 30x chr20` (`VAULT_FINAL`): 100% PHYSICALLY SEALED.** `stat /home/oliver/code/WEFT/data/germline/1000g_30x_chr20.annotated.vcf.gz` confirms `Access: 2026-12-04 20:02:26.429868377 +0000` unchanged.
- **Verification & Internal Review (`71665af0`):**
  - Independent internal code & seal reviewer `71665af0-06b1-4fa5-8647-066aa2746333` verified zero `VAULT_FINAL` I/O, byte-identity of all 12 Pass-3/`AUDIT 2` locked files, seal/no-overwrite refusals, exact `discovery` regression parity, and all `eval_nonpcawg_vault`/`eval_1000g_chr20_h4` paths (**`CLEAN / ZERO P0–P1 BUGS FOUND`**).
  - `verify_polbar_integrity.py` passed (`6/6` suites).

---

## 1. Locked Digests & Point-by-Point Steer Closure (`T11-S22`–`T11-S25`)

| Artifact (`workspaces/tier2_lab/11_weft_polbar/`) | Role | SHA256 Digest |
|---|---|---|
| `scripts/run_vault_final_audit3.py` | **Locked `VAULT_FINAL` runner + exact regression** | `ffabeea6009ccec27a41d8835a14d9795163336cd028c2a867fcc33e9428f6ce` |
| `splits/VAULT_FINAL_PREREG.md` | **Locked `VAULT_FINAL` pre-registration & Decision Map** | `2fe0688c3a750f07b3c355beb5e9a329f5f903829d46f57d001bbc0b25d80b8a` |
| `scripts/v04_validate_nonpcawg_bridge_on_pcawg.py` | Emulated `nonPCAWG` posterior & filter bridge check | `6ce1067c6decf7cdce5ad7b5d6a78990ae5bf514c87d115556cf7f7d2b9a4b20` |
| `results/v04_nonpcawg_bridge_validation.json` | Bridge validation output (`DEV` + `VAL_DEV`, `290.9s`) | `dfdcdb7aa73526fab40ce4443faa6c31e607c1aba910141b623aa9285c372bc3` |
| `scripts/v04_power_certificates_dev_val.py` | Subsampling power & Base-vs-Fable rule analysis | `a9bf000c4b21a7847b01b6954c71108cdec605a387991e4f7dbd21303852b7e6` |
| `results/v04_power_certificates_dev_val.json` | Power certificates & mixture FPR JSON (`494.4s`) | `957ab605180299962a57dcbb1b043d317e02a5084a88c80fc31b1124257a5177` |
| `results/frozen_dev_params_v03b.json` | Frozen `DEV` params (unchanged from Pass 3) | `bc814878b4871eda2d0547885a9ec65615405801c01be3c7b75f2767971d2a54` |

- **`[T11-S22]` (`[BLOCKING]`) Resolved:**
  1. **Zero-Vault Emulated Bridge Validation (`v04_validate_nonpcawg_bridge_on_pcawg.py`):** Matches `a1_nonpcawg_extract.py` schema (`Accuracy >= 0.70`, `sum(SBS43..60)/tot <= 0.05`, Bayes posterior `P >= 0.70`/`0.95`, `hg19` `valid11` + ref check, canonical `(sample, chrom, pos1, alt)` dedup, same-sample `min_dist >= 10 bp`, sample cluster unit) with **20/20** pass/fail parity on BOTH `DEV` and `VAL_DEV` (§2).
  2. **Empirical `>= 80%` Power Certificates (`v04_power_certificates_dev_val.py`):** Subsampling curves (`H1a`, `H1b`, `H1c`, `H2`) computed on official `DEV + VAL_DEV` (§3).
  3. **Locked Runner + Optional Fable Rule Adopted (`O.J.R.` approved):** `VAULT_FINAL_PREREG.md` (`2fe0688c...`) & `run_vault_final_audit3.py` (`ffabeea6...`) lock fixed denominators (`H1a /7`, `H1b /3`, `H1c /5`, `H2 /4`, `H4 /5`; `H3` omitted), enforce **`M >= 7, K_eff >= 3.0`** floor + **`R_proj_ci95_lo > max_expected_R_proj`** (calling committed `_calibrate_and_sample_arm` at runtime on observed vault geometry) on `H1b` and `nA, nB >= 5` on `H2`, pass `discovery` & `validation` exact JSON parity (`0` diff outside `elapsed_sec`), enforce no-overwrite + `--confirm-audit2-preunseal-go` seals, remove `TBD`, compute runtime input SHA256s, label `chr20` as independent chromosome on the same 1000G individuals, and disclose Track 03 prior knowledge (§1 of `VAULT_FINAL_PREREG.md`).
- **`[T11-S23]` (`[WORDING]`) Resolved:** Report `M`, `K_eff`, and `top_cluster_share` for every `H1b` arm (`STATUS.md`, §4 below); keep `SBS17b`'s margin separate from `SBS13`/`SBS2` (`4–13%` E24 mixture FPR at `VAL_DEV` geometry); removed `"double-validated"` from `H2` & APOBEC `H1b`; excluded `H1c` & `H2` from anti-mixture claims; described `SBS7a C>T__m32` strictly as `"not retained in direction at high purity (R_proj 0.709, norm ratio 0.979)"`.
- **`[T11-S24]` (`[WORDING]`) Resolved:** §4 below corrects the §4 oracle table of `HANDOFF_11_WEFT_POLBAR_AUDIT_2.md` to match committed `v03b_h1b_nested_oracle_fail.py` (`mix_add_rceven_vs_flat` and `mix_opposite_additive`, amplitude solved via `brentq`, 1 seed × 16 replicates at `DEV` geometry only), cites exact literal sources (`AUDIT_LOG.md` E19 for `c95`, `c70_95`, `share95`; `DEV` `v03b_polbar_audit1_pass3.json` for `n_per_donor_p70` & `target_norm95`), cites E24 for `VAL_DEV` geometry, and drops `0.06–0.08` from all new docs.
- **`[T11-S25]` (`[WORDING]`) Resolved:** Added Track 11 row to root `AUDIT_STATE.md` (`9053a5f`, updated in `55c0459`), encoded pre-run digest + stdout file capture protocol (`results/vault_final_audit3_prerun_digests.txt` & `results/vault_final_audit3_stdout.log`) in `VAULT_FINAL_PREREG.md`, tagged `chr22`/`chr18`/`chr20` as same 1000G individuals, and paired `DEV` `H3` `rho=0.621` with `VAL_DEV` `0.325 (p=0.113, withdrawn)` everywhere.

---

## 2. Emulated `nonPCAWG` Bridge Validation (`DEV` & `VAL_DEV`, [`v04_nonpcawg_bridge_validation.json`](../../workspaces/tier2_lab/11_weft_polbar/results/v04_nonpcawg_bridge_validation.json))

- **96-Channel Posterior Concordance (clean samples, `W` inferred strictly from `DEV`):**
  - `DEV`: `P>=0.70` prec `0.9896`, rec `0.9889`, Jacc `0.9787` (`P>=0.95`: `0.9956`, `0.9902`, `0.9859`); `active=972`, `n_p70=3,249,290`, `n_p95=876,694`.
  - `VAL_DEV`: `P>=0.70` prec `0.9906`, rec `0.9852`, Jacc `0.9762` (`P>=0.95`: `0.9961`, `0.9860`, `0.9823`); `active=941`, `n_p70=2,501,438`, `n_p95=607,940`.

| Split | Family | Arm / Pair | Emulated Result (Pass/Fail) | Official Result (Pass/Fail) |
|---|---|---|---|---|
| `DEV` | `H1a` (`7/7`) | All `7` arms (`SBS17b..SBS1`) | `dLL_tx = +50.8..+2850.2` (**7/7 PASS**) | `dLL_tx = +52.8..+2818.6` (**7/7 PASS**) |
| `DEV` | `H1b` (`4/4`) | `SBS17b / SBS7a_m32 / SBS13 / SBS2` | `R_proj = 1.050 / 1.122 / 0.995 / 0.975` (**4/4 PASS**) | `1.052 / 1.168 / 0.984 / 0.973` (**4/4 PASS**) |
| `DEV` | `H1c` (`5/5`) | All `5` single-trinuc arms | `dLL_tx = +55.0..+1774.8` (**5/5 PASS**) | `+50.8..+1751.5` (**5/5 PASS**) |
| `DEV` | `H2` (`4/4`) | `SBS17b_5 / SBS17b_40 / SBS13_5 / SBS7a_2` | `0.9688 / 0.9340 / 0.8674 / 0.8644` (**4/4 PASS**) | `0.9735 / 0.9260 / 0.8538 / 0.8732` (**4/4 PASS**) |
| **`VAL_DEV`** | `H1a` (`7/7`) | `SBS17b / 7a_p23 / 7a_m32 / 13 / 2 / 40 / 1` | `+2593.6 / +233.0 / +390.1 / +112.0 / +63.3 / +53.6 / +81.8` (**7/7 PASS**) | `+2584.5 / +229.9 / +395.6 / +108.7 / +63.6 / +48.0 / +83.2` (**7/7 PASS**) |
| **`VAL_DEV`** | `H1b` (`3/4`) | **`SBS17b T>G__p23`** (`M=28`, `contam 0.0241 vs 0.1416`) | `R_proj = 1.0455 [1.0181, 1.0771]` (**PASS**) | `1.0488 [1.0218, 1.0794]` (**PASS**) |
| **`VAL_DEV`** | `H1b` | **`SBS7a C>T__m32`** (`M=23`, `contam 0.0172 vs 0.1856`) | `R_proj = 0.7272 [0.5462, 0.9393]` (**FAIL**) | `0.7092 [0.5364, 0.8922]` (**FAIL**) |
| **`VAL_DEV`** | `H1b` | **`SBS13 C>G__p23`** (`M=7`, `contam 0.0119 vs 0.0973`) | `R_proj = 1.0024 [0.9014, 1.0850]` (**PASS**) | `0.9941 [0.8821, 1.0612]` (**PASS**) |
| **`VAL_DEV`** | `H1b` | **`SBS2 C>T__p23`** (`M=5`, `contam 0.0220 vs 0.1058`) | `R_proj = 0.9483 [0.5873, 1.0284]` (**PASS**) | `0.9621 [0.6148, 1.0371]` (**PASS**) |
| **`VAL_DEV`** | `H1c` (`5/5`) | `17b_p70 / 17b_p95 / 7a_p23 / 7a_m32 / 13` | `+1658.2 / +1194.2 / +78.0 / +376.0 / +73.5` (**5/5 PASS**) | `+1668.7 / +1176.3 / +76.6 / +374.9 / +71.4` (**5/5 PASS**) |
| **`VAL_DEV`** | `H2` (`4/4`) | `SBS17b_5 / SBS17b_40 / SBS13_5 / SBS7a_2` | `0.9256 / 0.9000 / 0.8236 / 0.9062` (**4/4 PASS**) | `0.9329 / 0.9086 / 0.8357 / 0.9074` (**4/4 PASS**) |

---

## 3. Empirical `>= 80%` Power Certificates & Base vs Fable Rule ([`v04_power_certificates_dev_val.json`](../../workspaces/tier2_lab/11_weft_polbar/results/v04_power_certificates_dev_val.json))

| Family | Arm / Pair (`DEV+VAL_DEV` Pooled) | `K_80` / `n_80` (`>= 80%` Power) | Median Burden at `80%` | Pooled `K_avail` (`N_avail`) |
|---|---|---|---|---|
| `H1a` | `SBS17b T>G__p23` | `7` donors | `14,809` | `179` (`402,322`) |
| `H1a` | `SBS7a C>T__p23` / `__m32` | `5` / `5` donors | `170,562` / `196,704` | `50` (`2,154,791`) |
| `H1a` | `SBS13 C>G__p23` / `SBS2 C>T__p23` | `25` / `25` donors | `16,578` / `19,234` | `131` (`75,471`) / `137` (`99,693`) |
| `H1a` | `SBS40 C>A__p23` / `SBS1 C>T__p23` | `100` / `200` donors | `32,315` / `44,590` | `655` (`214,284`) / `1,497` (`326,838`) |
| `H1c` | `SBS17b CTT>G p70` / `p95` | `10` / `5` donors | `12,884` / `13,718` | `179` (`249,139`) / `55` (`176,275`) |
| `H1c` | `SBS7a TCC>T p23` / `m32` / `SBS13 TCA>G` | `25` / `5` / `25` donors | `495.8k` / `93.7k` / `6,386` | `50` / `50` / `131` |
| `H2` | `17b_vs_5` / `17b_vs_40` / `13_vs_5` / `7a_vs_2` | `10` / `15` / `40` / `30` per class | `29.5k+3.7k` .. `45.1k+16.8k` | `134..254` |
| `H1b` | `SBS17b T>G__p23` (`mix_exp_R = 0.6981`) | `M=4`: `1.000` Base / `1.000` Fable | `12,174` (`M=4`, `0/32` mix FPR) | `55` (`M >= 7` floor: `1.000`) |
| `H1b` | `SBS13 C>G__p23` (`mix_exp_R = 0.6772`) | `M=4`: `0.367` -> **`M=7`: `0.800 / 0.800`** | `16,025` (`M=7`, `0/32` mix FPR) | `17` (`M >= 10`: `0.967–1.000`) |
| `H1b` | `SBS2 C>T__p23` (`mix_exp_R = 0.7109`) | `M=4`: `1.000 / 0.767` -> **`M=7`: `1.000 / 1.000`** | `30,492` (`M=7`, `0/32` mix FPR) | `10` (`M >= 7`: `1.000 / 1.000`) |

---

## 4. Corrected `T11-S23` & `T11-S24` `H1b` Summary & Synthetic Nested Oracle Table

- **Real `PCAWG` `H1b` Sample Geometry (`T11-S23` — Strength Stated Individually per Arm):**
  - `SBS17b T>G__p23` *(primary high-margin arm)*: `DEV` `M=28, K_eff=13.29, top=0.1759, share95=0.6302, R_proj=1.0519 [1.0208, 1.0761]`; `VAL_DEV` `M=27, K_eff=15.10, top=0.1566, share95=0.6404, R_proj=1.0488 [1.0218, 1.0794]` (Fable E24 mixture passes `0/16`, max `0.82`).
  - `SBS13 C>G__p23` *(passed pre-registered rule on both splits)*: `DEV` `M=10, K_eff=4.05, top=0.4171, share95=0.9292, R_proj=0.9835 [0.8673, 1.0122]`; `VAL_DEV` `M=7, K_eff=2.10, top=0.6613, share95=0.8630, R_proj=0.9941 [0.8821, 1.0612]` (Fable E24: `2/48` mixture passes at `VAL_DEV` geometry).
  - `SBS2 C>T__p23` *(passed pre-registered rule on both splits)*: `DEV` `M=6, K_eff=2.85, top=0.4815, share95=0.9377, R_proj=0.9729 [0.9229, 1.0330]`; `VAL_DEV` `M=4, K_eff=1.72, top=0.7414, share95=0.8404, R_proj=0.9621 [0.6148, 1.0371]` (Fable E24: `6/48` mixture passes at `VAL_DEV` geometry).
  - `SBS7a C>T__m32`: `DEV` `M=25, K_eff=5.94, top=0.3703, share95=0.3684, R_proj=1.1675`; `VAL_DEV` `M=23, K_eff=12.82, top=0.1499, share95=0.2715`: **not retained in direction at high purity (`R_proj = 0.7092 [0.5364, 0.8922]`, norm ratio `0.979`)**.
- **Corrected Synthetic Oracle Description (`T11-S24` — Matching [`v03b_h1b_nested_oracle_fail.py`](../../workspaces/tier2_lab/11_weft_polbar/scripts/v03b_h1b_nested_oracle_fail.py)):** Simulated at `DEV` geometry only (`1` generator seed `2026120618`, `16` replicates/family; literal `c95, c70_95, share95` from `AUDIT_LOG.md` E19; `n_per_donor_p70, target_norm95` from `DEV` `v03b_polbar_audit1_pass3.json`; `VAL_DEV` geometry covered by Fable E24).

| `DEV` Template | `DEV share95` | `mix_add_rceven_vs_flat` `mean` `[min, max]` (`pass/16`) | `mix_opposite_additive` `mean` `[min, max]` (`pass/16`) | Null Pooled | `genuine_rcodd_plus_flat` `mean` `[min, max]` (`pass/16`) |
|---|---|---|---|---|---|
| `SBS17b T>G__p23` | `0.6302` (`M=28`) | `0.6816 [0.6118, 0.8127]` (`0/16`) | `0.6875 [0.6355, 0.7356]` (`0/16`) | **`0/32`** | `1.0490 [1.0266, 1.0750]` (`16/16`) |
| `SBS7a C>T__m32` | `0.3684` (`M=25`) | `0.3597 [0.3257, 0.3936]` (`0/16`) | `0.3538 [0.3321, 0.3724]` (`0/16`) | **`0/32`** | `1.0944 [1.0704, 1.1255]` (`16/16`) |
| `SBS13 C>G__p23` | `0.9292` (`M=10`) | `0.7485 [0.4629, 0.9392]` (`4/16`) | `0.7227 [0.5961, 0.8085]` (`0/16`) | **`4/32`** | `1.0025 [0.9603, 1.0334]` (`16/16`) |
| `SBS2 C>T__p23` | `0.9377` (`M=6`) | `0.6795 [-0.1080, 0.8958]` (`2/16`) | `0.7847 [0.6472, 0.8814]` (`3/16`) | **`5/32`** | `1.0014 [0.9219, 1.0466]` (`16/16`) |

---

## 5. Regression & Seal Tests Passed + Pre-Unseal Prompt for Claude Fable

- `run_vault_final_audit3.py --split vault_final` -> `REFUSED` (exit 1); `--out-path` in `vault_final` mode -> `REFUSED` (exit 1).
- `--split discovery` (`145.5s`) and `--split validation --confirm-audit1-go` (`150.0s`) matched `val_dev_runner_discovery_dryrun.json` and `val_dev_audit2_results.json` with **0 JSON differences** (excluding `elapsed_sec`). Runtime oracle unit test on `VAL_DEV SBS13` geometry returned `max_expected_R_proj = 0.6301`.

```text
Please perform the VAULT_FINAL Pre-Unseal Check for Track 11 (`11_weft_polbar`, `WEFT-PolBar`, `v0.3b`) at commit `55c0459a` + handoff `docs/audit/HANDOFF_11_WEFT_POLBAR_VAULT_PREUNSEAL.md`.
Read-only audit ONLY on `DEV`, `VAL_DEV`, `workspaces/tier2_lab/11_weft_polbar/splits/VAULT_FINAL_PREREG.md` (`2fe0688c...`), `scripts/run_vault_final_audit3.py` (`ffabeea6...`), `v04_nonpcawg_bridge_validation.json`, and `v04_power_certificates_dev_val.json` — DO NOT open `nonPCAWG` or `1000G chr20`.
Verify closure of `T11-S22`–`T11-S25`: 20/20 emulated `nonPCAWG` bridge parity on `DEV`/`VAL_DEV`, empirical `>= 80%` power certificates supporting `M >= 7, K_eff >= 3.0` + Fable `R_proj_ci_lo > max_expected_R_proj` on `H1b` (`3` claim arms, `>= 2/3`), exact `discovery`/`validation` regression parity, no-overwrite & pre-unseal guards, `AUDIT_STATE.md` Track 11 row, and corrected `T11-S23`/`T11-S24` wording.
Issue GO / NO-GO in `docs/audit/AUDIT_LOG.md` so O.J.R. can authorize the one-shot `run_vault_final_audit3.py --split vault_final --confirm-audit2-preunseal-go` run.
```

# Handoff: Track `16_weft_pepbind` (`WEFT-PepBind`) — `AUDIT 1`, Pass 2 (`DEV` Freeze Verification & Pre-Unseal Clearance)

> **Submitted by:** Implementer (Gemini Neon)  
> **Submitted to:** External Auditor (Claude Fable) & O.J.R.  
> **Track / Version:** Track `16_weft_pepbind` (`v0.5`, Path A Remediation)  
> **Audited Commits:** `3120854` (`v0.5` core, confirmatory & `S1` scripts) & `1b04b27` (`Panel 11` heavy-tail gate update; `core_sha256` and `run_v05_*.py` byte-identical across both commits; `scripts_dirty: false` in all 3 regenerated JSONs)  
> **Vault Seal Status:** **`VAL_DEV` AND `VAULT_FINAL` REMAIN STRICTLY SEALED**  
> **Pre-Registration & Runner:** [`VAL_DEV_PREREGISTRATION.md`](../../workspaces/tier2_lab/16_weft_pepbind/splits/VAL_DEV_PREREGISTRATION.md) & [`run_v05_confirmatory.py`](../../workspaces/tier2_lab/16_weft_pepbind/scripts/run_v05_confirmatory.py)

---

## 1. Point-by-Point Remediation Ledger (`T16-S1`..`T16-S9`)

| Steer | Severity | Summary of Pass 1 Issue | Pass 2 Remediation & Verification Artifact | Status |
|---|---|---|---|---|
| **`T16-S1`** | `[BLOCKING]` | `dd` (`signal_sd`) did not separate specificity rewiring from link/marginal shifts (`+0.0235..+0.0336` in E2; `-0.0242..+0.0142` in E3). | Implemented fold-isolated **symmetric quantile mapping (`_fit_apply_sym_qmap`)** inside `scan_continuous_paired_dd` (maps both arms onto `0.5*(Q_a+Q_b)` fit on training rows only), tested noiseless invariance (`max|d_oof| <= 2.13e-5`), and ran the full 24-null vs 9-orthologue `DEV` suite (`run_v05_s1_null_family_dev.py`). On `8mer_ge10`: `NULL24` `unif=1/24`, `dR2_ci>0=1/24`, `dR2=[-0.02647, +0.00312]`; `REAL9` `unif=8/9`, `dR2_ci>0=9/9`, `dR2=[+0.01584, +0.03875]` (`strict_separation=True`, MW `p=6.33e-06`). Same on `6mer`: `NULL24` `unif=1/24` vs `REAL9` `unif=9/9, dR2_ci>0=9/9` (`p=6.70e-06`). | **RESOLVED** |
| **`T16-S2`** | `[BLOCKING]` | `dd` unified scan hit `1–9` FWER pairs on `8/8` replicate nulls (`43/44` SKAT-only). | Added **`_fit_shared_pair_sim`** (jointly selects knot/penalty regularization and symmetric iteration count across arms, then refits both arms under identical `best_spec`), added linear `Zc` into `U` (`u_blocks`), and extended `l2_grid` up to `1e9`. Result: across `24` real `DEV` nulls (`8mer_ge10`), only `1/24` unified FWER hit (`0/6` parametric/hard-ceiling, `0/12` marginal-mapped, `1/6` direct replicates; `0/2` no-enzyme), while `8/9` single-rep orthologues and `mean` (`P1:P1'` `p_unif=0.00399`, `P1:P2'` `p_unif=0.02794`) trigger BOTH `SKAT` (`0.002`) and `VHSE` (`0.01397`). | **RESOLVED** |
| **`T16-S3`** | `[BLOCKING]` | Panel 3 regressed (`0.36` unif), gate lacked `scan_continuous_paired_dd` / `cv_dd_r2` coverage, 25-rep nulls too weak, no non-zero exit. | Fixed `fit_monotone_sim` (`(0.0, 0.0)` unpenalized knot candidate + wired `ridge_init`) and added `Zc` in `U`; Panel 3 (`100 reps`) dropped `0.36 -> 0.010 [0.0003, 0.0545]`. Added deterministic invariance checks, continuous paired-`dd` **Panels 8–12** (`100` reps on null Panels 8–11, `50` on P12), executable `_evaluate_gate_checks()`, and hard `sys.exit(1)`. **`14/14` checks PASS (`exit 0`, `2588.3s`)**. | **RESOLVED** |
| **`T16-S4`** | `[BLOCKING]` | No locked `VAL_DEV` runner or pre-registration; dual `common`+`matched` primary; no subsampling power; misleading "first line of every parser" claim. | Committed `run_v05_confirmatory.py` (`--split {DEV,VAL_DEV}`, `--unseal-val-dev` refusal `exit 2`, `--force` forbidden on `VAL_DEV` `exit 2`, no-overwrite refusal `exit 2`, runtime SHA256 check), locked **`common` as sole primary**, published 20-draw `VAL_DEV` subsampling power (`H1=1.00`, `H2_dR2=0.70`, `H2_scan=0.75`, `H3` calibrated to `4` DEV-active kinases), frozen 12-cell driver sign test, and [`VAL_DEV_PREREGISTRATION.md`](../../workspaces/tier2_lab/16_weft_pepbind/splits/VAL_DEV_PREREGISTRATION.md). Replaced "first-line parser" wording with "logical row-filter guard". | **RESOLVED** |
| **`T16-S5`** | `[WORDING]` | Overstated `"invariant"`, `"crushing 361-Cell"`, and `"PDB 8PBA pocket rewiring"` without committed structure analysis. | Re-framed orthologue claim strictly as differential pairwise sequence-window structure across `P1:P1'` and `P1:P2'` (`dR2_unif=+0.02504 [+0.01235, +0.04277]` at `8mer_ge10` `common` `sym_qmap`), reported exact 12 driver cells as locked sign-test candidates, dropped `matched` `P2:P6'`, `8PBA` extrapolations, and `361-Cell` supremacy claims. | **RESOLVED** |
| **`T16-S6`** | `[WORDING]` | Incomplete control reporting (`n_sig_unif`, `n_sig_skat`, missing `8mer_ge10` `dd` controls & missing 2 no-enzyme hits). | Reported ALL 11 `8mer_ge10` split-matched controls in `v05_confirmatory_DEV.json` + ALL 24 nulls + 2 no-enzyme controls at both `8mer_ge10` and `6mer` with `n_sig_harm`, `n_sig_skat`, `n_sig_unif`, and `dR2_unif` + `95% CI`. | **RESOLVED** |
| **`T16-S7`** | `[WORDING]` | In-sample vs held-out comparison; `Hs_DPP4` `+cov` sensitivity not disclosed. | Compared like-for-like held-out `SIM_1D` vs held-out `OLS+Pair` (`3-site` & `6-site`, `nocov`/`cov`) with `boot_diff_sim_vs_olspair`, and explicitly disclosed `Hs_DPP4` residual pairwise gain (`dR2_u=+0.00048` `nocov` vs `+0.00537` `+cov` at `6site`). | **RESOLVED** |
| **`T16-S8`** | `[WORDING]` | Overclaimed `pTyr-Var` clade-divergent `dd`, unreported Tyr-free `c-Abl`/`AncSZ` overlap, and `Hck` SKAT-only hits. | Framed `pTyr-Var` strictly as **monotone-link 1D gain** (`SIM_1D - OLS_1D`), moved `dd` and `SH2` scans to exploratory only, and reported all 7 kinases alongside all 7 Tyr-free `0Y` controls. | **RESOLVED** |
| **`T16-S9`** | `[WORDING]` | 63-char SHA256 typo, `scripts_dirty: true`, `SPLIT_PROTOCOL.md` literal `1,918`/`264`, ignored `ridge_init`, missing `AUDIT_STATE.md` row. | Wired `ridge_init` in `fit_monotone_sim`; fixed `build_v04_ptyrvar_splits.py` & `SPLIT_PROTOCOL.md` (`119 (tot 264)`); added `core_sha256` & `script_sha256` to `get_run_metadata`; regenerated all 3 JSONs at clean commits (`scripts_dirty: false`) with verbatim 64-char digests below. **Note for O.J.R.:** Root `AUDIT_STATE.md` was NOT edited by Neon per `AGENTS.md` §1 (concurrent chats) — please add the Track 16 row directly. | **RESOLVED (row pending O.J.R.)** |

---

## 2. Exact Provenance & SHA256 Digest Ledger (64-Char `shasum -a 256`)

| Artifact | SHA256 (64 hex chars) | Provenance Note |
|---|---|---|
| `scripts/pepbind_core.py` | `5e840764d70cff8b788853e195c7e4f0dc9d20646afe8fb88e593e29baa8f693` | Identical across `3120854` and `1b04b27` |
| `scripts/pepbind_v01_gate.py` | `8bd1f192dd11acb974a6e685b8357d78244d5716d23c0626a136aa70660f8535` | `1b04b27` |
| `scripts/build_v04_ptyrvar_splits.py` | `5b7d05e37a28017ec95f6fa47a989bbb76fe3edbdce51f1ec7e1a47b80100490` | `3120854` (TSVs unchanged) |
| `scripts/run_v05_confirmatory.py` | `a7aff5fc6d6c386536fe7ab5242760ed125b493a44367ad818b51d2339dc8f62` | `3120854` |
| `scripts/run_v05_s1_null_family_dev.py` | `261c8414bc7bd0fa7b760fbfda9e963a8779ee4ffa759f70e09d5ef53840c1d3` | `3120854` |
| `splits/SPLIT_PROTOCOL.md` | `dfca0fe2d258929190047e4771e39d56134bce0502366d00ba6d51050ca84812` | `3120854` |
| `splits/split_hashes.json` | `29a8af8a7df87e18ee5aa89d80520fdc8ddd11c89c1ff290634e4ebce3334161` | Split lock unchanged since `b2b0618` |
| `results/v01_pepbind_gate.json` | `78acb535fcb99c7c413aff430132dff63786a301438788527553816b88c02ee7` | `scripts_dirty: false`, `ALL_GATES_PASSED=True` |
| `results/v05_confirmatory_DEV.json` | `dc5f837378cc683fff84c9cfe75c681554cd931129b173650289e25706438a24` | `scripts_dirty: false`, `git_sha: 3120854` |
| `results/v05_s1_null_family_dev.json` | `138d5ecbcc5ff1a9a1cd85624dfffa4d653e2f9dac21f6d65831fddcafb6c9d0` | `scripts_dirty: false`, `git_sha: 3120854` |

*(Runtime input SHA256 digests recorded inside `v05_confirmatory_DEV.json` & `v05_s1_null_family_dev.json`: `qpisa_pxd042089.tsv` `d28c3f37...`, `PXD042089_PeptideGroups.txt` `dc3e8939...`, `ptyrvar_kinases.tsv` `615bde55...`, `ptyrvar_sh2.tsv` `3abe5889...`, `ptyrvar_tyrfree.tsv` `77122aa9...`.)*

---

## 3. Summary of Executed Verification & `DEV` Artifacts

### 3.1 `pepbind_v01_gate.py` — 12-Panel Adversarial Gate (`ALL_GATES_PASSED = True`, `exit 0`, `2588.3s`)

- **Invariance (`sym_qmap`):** `gain_1_2x` `max|d_oof|=2.22e-16` (`min_p_unif=1.0`); `T(g=1.5,c=0.10)` `max|d_oof|=2.13e-05` (`min_p_unif=1.0`).
- **Panels 1–7:** P1 `M_mix2` (`25` reps: `oracle=1.000/1.000`, `unif=0.000`); P2 `M_mix2_varPi` (`25` reps: `oracle=1.000/1.000`, `unif=0.080`); **P3 Berkson BA Collider (`100` reps: `oracle=1.000`, `ba_sim_unif=0.010 [0.0003, 0.0545]`)**; P4 MS flyability (`25` reps: `oracle=0.920`, `unif=0.000`); **P5 Continuous Sigmoid+Floor+Paralogs (`100` reps: `oracle_OLS=0.980`, `oracle_unclust=1.000`, `sim_unif=0.060 [0.0223, 0.126]`)**; P6 Power (`50` reps: `6a sm=1.00, lk=1.00`; `6b sm=1.00, lk=0.90, off=0.02`); P7 `dd` Power (`25` reps: `sm=1.00, lk=0.84, off=0.00`).
- **New Continuous Paired-`dd` Panels 8–12 (`100` reps null P8–P11, `50` reps P12):**
  - **P8 (`dd` additive, diff links):** `Oracle(100)=1.000` | `sym_qmap: harm=0.000, skat=0.020, unif=0.010, dR2_CI>0=0.010`.
  - **P9 (`dd` shared epistasis, diff strictly monotone links):** `Oracle(30)=1.000` | `sym_qmap: harm=0.020, skat=0.030, unif=0.040, dR2_CI>0=0.010`.
  - **P10 (`dd` low-noise replicate + 60% gain):** `Oracle(30)=1.000` | `sym_qmap: harm=0.010, skat=0.020, unif=0.010, dR2_CI>0=0.020`.
  - **P11 (`dd` heavy-tail `t(df=2.5)` + paralogs):** `Oracle(100)=1.000` | `sym_qmap: harm=0.010, skat=0.010, unif=0.010, dR2_CI>0=0.020`.
  - **P12 (`dd` planted differential power, diff links):** `sm=1.00, lk=1.00, off=0.00, dR2_CI>0=1.00`.

### 3.2 Honest Mathematical Scope of `sym_qmap` (Strictly Monotone vs. Hard Censoring)

Fold-isolated symmetric quantile mapping (`sym_qmap`) + shared hyperparameter selection (`_fit_shared_pair_sim`) is an exact invariance under **strictly monotone** link transformations $T_A, T_B$ (proven deterministically above and on Panel 9 at `0.040` vs oracle `1.000`). When an assay applies **non-invertible flat censoring** (e.g., hard clamping `max(y, c)` on low-noise latent values as observed in an intermediate diagnostic on synthetic Panel 9), quantile mapping cannot recover collapsed rank ordering within the flat region. To ensure real `qPISA` is not broken by finite censoring/saturation asymmetry, `T16-S1` evaluates all 6 parametric + hard-ceiling (`min(r2, median)`) transforms and all 12 ordered link-matched marginal maps directly on real `DEV` replicates in Section 3.4 below.

### 3.3 `run_v05_confirmatory.py --split DEV` (`exit 0`, `1110.42s`, `N=18,709` / `8mer_ge10 N=13,085` / `pTyr-Var N=3,331`)

- **H1 Like-for-Like Held-Out Monotone-Floor Mirage (`R²(SIM_1D) - R²(OLS+Pair)`):**

| Config (`N=18,709, C=2,773`) | `OLS_1D` | `OLS+Pair` | `SIM_1D` | `SIM_1D - OLS+Pair` (95% CI) | Residual `dR2_unif` (95% CI) | `h / sk / u` |
|---|---|---|---|---|---|---|
| `Ce_DPF3_3site_clamped_nocov` | `0.4892` | `0.6127` | `0.6530` | `+0.0403 [+0.0287, +0.0525]` | `+0.00195 [-0.00011, +0.00367]` | `1 / 2 / 2` |
| `Ce_DPF3_3site_clamped_cov` | `0.4962` | `0.6153` | `0.6844` | `+0.0691 [+0.0540, +0.0852]` | `+0.00019 [-0.00181, +0.00214]` | `1 / 1 / 1` |
| `Ce_DPF3_6site_clamped_nocov` | `0.4948` | `0.5915` | `0.6960` | `+0.1045 [+0.0878, +0.1202]` | `+0.00085 [-0.00024, +0.00199]` | `2 / 1 / 2` |
| `Ce_DPF3_6site_clamped_cov` | `0.5028` | `0.5986` | `0.7263` | `+0.1277 [+0.1108, +0.1454]` | `+0.00072 [-0.00010, +0.00151]` | `0 / 1 / 1` |
| `Hs_DPP4_3site_clamped_nocov` | `0.6038` | `0.6820` | `0.7024` | `+0.0205 [+0.0159, +0.0253]` | `+0.00055 [+0.00018, +0.00093]` | `1 / 2 / 3` |
| `Hs_DPP4_3site_clamped_cov` | `0.6111` | `0.6897` | `0.7026` | `+0.0129 [+0.0055, +0.0202]` | `+0.00740 [+0.00471, +0.01032]` | `1 / 2 / 2` |
| `Hs_DPP4_6site_clamped_nocov` | `0.6059` | `0.6667` | `0.7133` | `+0.0466 [+0.0402, +0.0532]` | `+0.00048 [-0.00006, +0.00107]` | `0 / 1 / 0` |
| `Hs_DPP4_6site_clamped_cov` | `0.6148` | `0.6754` | `0.7070` | `+0.0316 [+0.0244, +0.0396]` | `+0.00537 [+0.00334, +0.00727]` | `1 / 1 / 2` |

- **H2 `qPISA` `common` `sym_qmap` Primary (`8mer_ge10`, `N=13,085, C=2,515`) & All 11 Split-Matched Controls:**

| Contrast | `n_sig_harm` | `n_sig_skat` | `n_sig_unif` | Sig Pairs | `dR2_unif` (95% CI) |
|---|---|---|---|---|---|
| **`PRIMARY 8mer_ge10` (`Hs_DPP4 vs Ce_DPF3`)** | **`1`** | **`1`** | **`2`** | `P1:P1' (p_u=0.00399)`, `P1:P2' (p_u=0.02794)` | **`+0.02504 [+0.01235, +0.04277]`** |
| `SENS 6mer` (`Hs_DPP4 vs Ce_DPF3`) | `3` | `2` | `3` | `P1:P1'`, `P2:P1`, `P2:P1'` | `+0.03638 [+0.02574, +0.05028]` |
| `CTRL DPP4_r1_vs_r2` | `0` | `0` | `0` | `—` | `-0.00004 [-0.00019, +0.00014]` |
| `CTRL DPP4_r2_vs_r3` | `1` | `0` | `1` | `—` | `+0.00019 [-0.00012, +0.00047]` |
| `CTRL DPP4_r1_vs_r3` | `1` | `0` | `1` | `—` | `-0.00015 [-0.00094, +0.00066]` |
| `CTRL DPF3_r1_vs_r2` | `0` | `0` | `0` | `—` | `+0.00035 [-0.00031, +0.00109]` |
| `CTRL DPF3_r2_vs_r3` | `0` | `1` | `1` | `—` | `-0.00010 [-0.00090, +0.00066]` |
| `CTRL DPF3_r1_vs_r3` | `0` | `0` | `0` | `—` | `+0.00161 [+0.00050, +0.00283]` |
| `CTRL DPP4_r1_vs_T_g15_c010_r2` | `0` | `0` | `0` | `—` | `-0.00006 [-0.00026, +0.00017]` |
| `CTRL DPF3_r1_vs_T_g15_c010_r2` | `0` | `0` | `0` | `—` | `+0.00084 [+0.00032, +0.00135]` |
| `CTRL DPP4_r1_vs_r2_to_DPF3_marg` | `0` | `0` | `0` | `—` | `+0.00000 [-0.00000, +0.00000]` |
| `CTRL DPF3_r1_vs_r2_to_DPP4_marg` | `0` | `0` | `0` | `—` | `-0.00076 [-0.00220, +0.00062]` |
| `CTRL noenz_135_vs_246` | `0` | `0` | `0` | `—` | `-0.00014 [-0.00051, +0.00024]` |

- **H3 `pTyr-Var` All 7 Kinases + SH2 + `4G10` + All 7 Tyr-Free Controls (`DEV`, `C=883`, `tyrfree C=119`):**

| Construct (`N~3,325`) | `OLS_1D` | `OLS+Pair` | `SIM_1D` | `SIM_1D - OLS_1D` (95% CI) | Tyr-Free `0Y` vs `1Y` (`mean_0Y/sd_0Y` vs `mean_1Y/sd_1Y`) |
|---|---|---|---|---|---|
| `Kinase c-Src` | `0.4139` | `0.4139` | `0.4966` | `+0.0827 [+0.0566, +0.1103]` | `-1.0649 / 0.4384` vs `-0.5927 / 1.0446` |
| `Kinase Fyn` | `0.3846` | `0.3865` | `0.4607` | `+0.0761 [+0.0191, +0.1271]` | `-1.0523 / 0.3734` vs `-0.6417 / 1.0310` |
| `Kinase Hck` | `0.4240` | `0.4240` | `0.5646` | `+0.1407 [+0.0904, +0.1900]` | `-1.0076 / 0.3949` vs `-0.5709 / 1.0213` |
| `Kinase c-Abl` | `0.2707` | `0.2707` | `0.2734` | `+0.0027 [-0.0765, +0.0619]` | `-0.4770 / 0.5602` vs `-0.3796 / 0.8007` |
| `Kinase AncSZ` | `0.5084` | `0.5084` | `0.5135` | `+0.0051 [-0.0053, +0.0150]` | `-0.2708 / 0.5692` vs `-0.1037 / 0.6121` |
| `Kinase FGFR1` | `0.3173` | `0.3173` | `0.4039` | `+0.0865 [+0.0301, +0.1484]` | `-0.9559 / 0.3882` vs `-0.7089 / 0.8521` |
| `Kinase EPHB1` | `0.3117` | `0.3117` | `0.3498` | `+0.0381 [-0.0188, +0.1010]` | `-0.9652 / 0.5036` vs `-0.6444 / 0.9364` |
| `SH2 c-Src` (expl.) | `0.2079` | `0.2079` | `0.2673` | `+0.0594 [+0.0022, +0.1093]` | `—` |
| `SH2 SHP2-C` (expl.) | `0.0746` | `0.0746` | `0.0858` | `+0.0112 [-0.0455, +0.0625]` | `—` |
| `SH2 Grb2` (expl.) | `0.1433` | `0.1433` | `0.1834` | `+0.0401 [-0.0143, +0.0977]` | `—` |
| `Ab 4G10` (neg ctrl) | `0.2489` | `0.2489` | `0.2217` | `-0.0273 [-0.0570, +0.0009]` | `—` |

*(Exploratory `pTyr-Var` `dd`: `c-Src vs Fyn` `u=0, dR2=-0.00062`; `FGFR1 vs FGFR3` `u=0, dR2=+0.00002`; `c-Src vs FGFR1` `u=0, dR2=+0.00643 [-0.01034, +0.02201]`.)*

### 3.4 `run_v05_s1_null_family_dev.py` — 24 Link-Matched Nulls vs. 9 Single-Replicate Orthologues (`DEV`)

| Window | Family | `n_unif_hit` | `n_harm_hit` | `n_skat_hit` | `n_dR2_ci>0` | `dR2_unif` Range (`[min, max]`) | Strict Separation (`min_real > max_null`, MW `p`) |
|---|---|---|---|---|---|---|---|
| **`8mer_ge10`** | **`NULL24`** (`6` rep, `12` marg, `6` param/min_med) | **`1/24`** | `5/24` | `3/24` | **`1/24`** | `[-0.02647, +0.00312]` | `—` |
| **`8mer_ge10`** | **`REAL9`** (`DPP4_r{1..3} vs DPF3_r{1..3}`) | **`8/9`** | `7/9` | `8/9` | **`9/9`** | **`[+0.01584, +0.03875]`** | **`True` (`p = 6.33e-06`)** |
| **`8mer_ge10`** | `noenz` (`no123 vs no456`, `no135 vs no246`) | `0/2` | `0/2` | `0/2` | `0/2` | `[-0.00052, -0.00041]` | Both single-arm & `dd` null |
| `6mer` | `NULL24` | `1/24` | `3/24` | `2/24` | `4/24` | `[-0.01060, +0.00205]` | `—` |
| `6mer` | `REAL9` | `9/9` | `9/9` | `9/9` | `9/9` | `[+0.01946, +0.04098]` | **`True` (`p = 6.70e-06`)** |

---

## 4. Pre-Run Internal Review & `VAL_DEV` Subsampling Power (`T16-S4`)

- Fresh clean-context internal reviewer (`self`, `f5be2a45-8b4f-44a6-9c42-953a693c1687`, `"v0.5 Pre-Run Code & Math Reviewer"`): audited all 5 scripts + `SPLIT_PROTOCOL.md`, ran CLI refusal tests and synthetic invariance spot checks, found **0 bugs**.
- **20-Draw `VAL_DEV` Cluster-Subsampling Power (`C_q = 1,698`, `C_k = 540`):** `H1 = 1.00`; `H2 dR2_CI>0 = 0.70`, `H2 scan_unif = 0.75`; `H3` individual `CI>0` (`c-Src 0.50`, `Fyn 0.45`, `Hck 0.50`, `c-Abl 0.20`, `FGFR1 0.10`, `EPHB1 0.05` — informing the realistic 4-kinase active bar in [`VAL_DEV_PREREGISTRATION.md`](../../workspaces/tier2_lab/16_weft_pepbind/splits/VAL_DEV_PREREGISTRATION.md)).

---

## 5. Copy-Paste Prompt for Claude Fable (`AUDIT 1`, Pass 2)

```text
Audit Track 16 (`16_weft_pepbind`, `WEFT-PepBind`) `AUDIT 1`, Pass 2 (`DEV` Freeze Verification & Pre-Unseal Clearance) strictly read-only against `docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1_PASS2.md`, commits `3120854` and `1b04b27` (plus deliverables commit), `workspaces/tier2_lab/16_weft_pepbind/splits/VAL_DEV_PREREGISTRATION.md`, `workspaces/tier2_lab/16_weft_pepbind/scripts/{pepbind_core.py,pepbind_v01_gate.py,run_v05_confirmatory.py,run_v05_s1_null_family_dev.py}`, and `results/{v01_pepbind_gate.json,v05_confirmatory_DEV.json,v05_s1_null_family_dev.json}`.
Verify remediation of all Pass 1 steers (`T16-S1`..`T16-S9`): fold-isolated `sym_qmap` + `_fit_shared_pair_sim` + `Zc` in `U`, `NULL24` vs `REAL9` separation in `v05_s1_null_family_dev.json`, 14/14 checks in `v01_pepbind_gate.py`, CLI/SHA256 guards and subsampling-calibrated thresholds in `VAL_DEV_PREREGISTRATION.md`, without touching `VAL_DEV` or `VAULT_FINAL`.
Return PASS / FAIL verdict (`GO` / `NO-GO` on unsealing `VAL_DEV` with `run_v05_confirmatory.py --split VAL_DEV --unseal-val-dev` for `AUDIT 2`) and log to `docs/audit/AUDIT_LOG.md`.
```

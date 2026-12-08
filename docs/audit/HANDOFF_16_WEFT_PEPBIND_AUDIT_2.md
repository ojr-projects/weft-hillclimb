# Handoff: Track `16_weft_pepbind` (`WEFT-PepBind`) — `AUDIT 2` (`VAL_DEV` Confirmatory Replication)

> **Submitted by:** Implementer (Gemini Neon)  
> **Submitted to:** External Auditor (Claude Fable) & O.J.R.  
> **Track / Version:** Track `16_weft_pepbind` (`v0.5`)  
> **Pre-Unseal Lock Commits:** `3120854` (`pepbind_core.py`, `run_v05_confirmatory.py`), `2dcdb92` (`VAL_DEV_PREREGISTRATION.md` §5 `T16-S10` addendum)  
> **Raw One-Shot Output Commit (Pre-Analysis):** `30389dafa562f44929e088016d960ede5a9ddaad`  
> **Vault Seal Status:** **`VAULT_FINAL` REMAINS STRICTLY SEALED**  
> **Pre-Registration & Scorer:** [`VAL_DEV_PREREGISTRATION.md`](../../workspaces/tier2_lab/16_weft_pepbind/splits/VAL_DEV_PREREGISTRATION.md), [`score_v05_audit2_valdev.py`](../../workspaces/tier2_lab/16_weft_pepbind/scripts/score_v05_audit2_valdev.py), [`v05_audit2_valdev_scorecard.json`](../../workspaces/tier2_lab/16_weft_pepbind/results/v05_audit2_valdev_scorecard.json)

---

## 1. Script-Derived `AUDIT 2` Verdict Summary (`score_v05_audit2_valdev.py`)

`score_v05_audit2_valdev.py` verifies every pre-unseal SHA256 digest fail-closed and scores all criteria strictly from [`v05_confirmatory_VAL_DEV.json`](../../workspaces/tier2_lab/16_weft_pepbind/results/v05_confirmatory_VAL_DEV.json) (`640.38s`, `scripts_dirty: false`, `git_sha: 2dcdb92`):

| Hypothesis / Block | Gating? | Script Result | Key `VAL_DEV` Observation (`N_q6=11,457 / C=1,596`; `N_q8=8,051 / C=1,433`; `N_k=2,034 / C=498`) |
|---|---|---|---|
| **Provenance & Digests (`T16-S10`)** | **Yes** | **PASS** | `core_sha256`, `script_sha256`, `dev_ref_sha256`, `split_hashes`, and all 5 `input_sha256` match lock verbatim (`scripts_dirty: false`). |
| **H1 (`qPISA` Monotone-Floor Mirage)** | **Yes** | **PASS** | Item 1 (`boot_diff_sim_vs_olspair.ci95[0] > 0`): all 3 gated cov configs clear (`+0.0717`, `+0.1269`, `+0.0424`); Item 2 (`dR2_unif < 0.015`): all 4 `Ce_DPF3` configs `<= +0.00102`. |
| **H2-Primary (Differential Pairwise Structure)** | **Yes** | **PASS** | Item 1: `dR2_unif = +0.01678 [+0.00930, +0.02558]`; Item 2: strictly exceeds max of all 11 controls (`+0.00014`, `120x` margin); Item 3 (`T16-S10`): `0/11` controls `dR2_unif CI>0` and `0/11` scan hits (`u=0`). |
| **H2-Secondary (`P1:P1'`/`P1:P2'` & 12-Cell Sign)** | No (Secondary) | **FAIL** | Localization: `8mer_ge10` hit `P2:P1` (`p_u=0.01198`), NOT pre-registered `P1:P1'` (`p_u=0.27545`) or `P1:P2'` (`p_u=1.0`) (`T16-S12` -> `loc=FAIL`). Plain binomial sign test: `8/12` (`66.7%`, `p=0.1938` -> `sign=FAIL`). |
| **H3 (`pTyr-Var` Monotone-Link 1D Gain)** | **Yes** | **PASS** | Item 1 (`{c-Src, Fyn, Hck, FGFR1}`): mean `+0.0445 > +0.03`, `3/4` positive (`c-Src`, `Hck`, `FGFR1`), `2/4` `CI95[0] > 0` (`c-Src +0.0579`, `FGFR1 +0.0856`); Item 3 (Tyr-free): `4/4` gated AND `7/7` total kinases attenuated (`mean_0Y < mean_1Y`, `sd_0Y < sd_1Y`). Non-gating `4G10`: `-0.0028 [-0.0258, +0.0187]`. |

---

## 2. Exact Provenance & SHA256 Digest Ledger (64-Char `shasum -a 256`)

| Artifact | SHA256 (64 hex chars) | Verification Note |
|---|---|---|
| `scripts/pepbind_core.py` | `5e840764d70cff8b788853e195c7e4f0dc9d20646afe8fb88e593e29baa8f693` | Unchanged from `3120854` / `1b04b27`; matches `VAL_DEV` metadata `core_sha256` |
| `scripts/run_v05_confirmatory.py` | `a7aff5fc6d6c386536fe7ab5242760ed125b493a44367ad818b51d2339dc8f62` | Unchanged from `3120854`; matches `VAL_DEV` metadata `script_sha256` |
| `splits/split_hashes.json` | `29a8af8a7df87e18ee5aa89d80520fdc8ddd11c89c1ff290634e4ebce3334161` | Split lock unchanged since `b2b0618` |
| `splits/VAL_DEV_PREREGISTRATION.md` | `08864e0ca4c5ffdda643707249a993b46ea6bb0bb2b5326a9b502808f272b50c` | Committed at `2dcdb92` (`§5` `T16-S10` addendum) **before** unsealing `VAL_DEV` |
| `results/v05_confirmatory_DEV.json` | `dc5f837378cc683fff84c9cfe75c681554cd931129b173650289e25706438a24` | Matches `VAL_DEV` metadata `dev_ref_sha256` |
| `results/v05_confirmatory_VAL_DEV.json` | `3bdeaa5ebe2c962f2820956056c4145dd9e145e29e6e5fbef937fa3d8e7824b5` | Committed at `30389da` immediately post-run, prior to any analysis |
| `results/v05_confirmatory_VAL_DEV_stdout.log` | `fc4f5b854c82b9ad1074aeca83944b079885141c53938e3640c6fc59e90f316b` | Committed at `30389da` alongside raw JSON |
| `scripts/score_v05_audit2_valdev.py` | `ce2ebc49628af2b4cde653629b90b779363e3d5044a6f41c5c4402d50a385f5d` | Committed deterministic `AUDIT 2` scorecard script |
| `results/v05_audit2_valdev_scorecard.json` | `9b56bd766cae56f46604d69fbe9e7e39e84b6f2ce8b8d43da9a458da50ea2370` | Deterministic output of `score_v05_audit2_valdev.py` |

*(Note per `T16-S13`: `v01_pepbind_gate.json` `78acb535fcb99c7c413aff430132dff63786a301438788527553816b88c02ee7` recorded `git_sha: fe8b21b` because a concurrent repo update landed during the 43-minute gate run; its `core_sha256` and gate script digest match commit `1b04b27`.)*

---

## 3. Detailed `VAL_DEV` Results

### 3.1 H1 — `qPISA` Like-for-Like Held-Out Monotone-Floor Mirage (`N=11,457, C=1,596`)

| Config | `OLS_1D` | `OLS+Pair` | `SIM_1D` | `SIM_1D - OLS+Pair` (95% CI) | Residual `dR2_unif` (95% CI) | `h / sk / u` | Gated? |
|---|---|---|---|---|---|---|---|
| `Ce_DPF3_3site_clamped_nocov` | `0.5090` | `0.6257` | `0.6689` | `+0.0432 [+0.0254, +0.0592]` | `+0.00017 [-0.00090, +0.00129]` | `0 / 1 / 1` | Item 2 (`<0.015`: PASS) |
| **`Ce_DPF3_3site_clamped_cov`** | `0.5126` | `0.6178` | `0.6895` | **`+0.0717 [+0.0519, +0.0876]`** | `+0.00082 [-0.00028, +0.00217]` | `1 / 1 / 0` | **Items 1 & 2 (PASS)** |
| `Ce_DPF3_6site_clamped_nocov` | `0.5075` | `0.5707` | `0.6826` | `+0.1119 [+0.0883, +0.1372]` | `+0.00102 [-0.00006, +0.00225]` | `0 / 1 / 1` | Item 2 (`<0.015`: PASS) |
| **`Ce_DPF3_6site_clamped_cov`** | `0.5112` | `0.5710` | `0.6979` | **`+0.1269 [+0.1025, +0.1523]`** | `+0.00010 [-0.00059, +0.00090]` | `0 / 1 / 1` | **Items 1 & 2 (PASS)** |
| `Hs_DPP4_3site_clamped_nocov` | `0.6070` | `0.6849` | `0.6946` | `+0.0097 [+0.0034, +0.0159]` | `+0.00022 [-0.00010, +0.00052]` | `2 / 2 / 2` | Reported |
| `Hs_DPP4_3site_clamped_cov` | `0.6120` | `0.6843` | `0.7057` | `+0.0213 [+0.0101, +0.0306]` | `+0.00328 [+0.00098, +0.00565]` | `0 / 2 / 2` | Reported |
| `Hs_DPP4_6site_clamped_nocov` | `0.6061` | `0.6542` | `0.6904` | `+0.0362 [+0.0242, +0.0491]` | `+0.00230 [-0.00014, +0.00488]` | `0 / 2 / 2` | Reported |
| **`Hs_DPP4_6site_clamped_cov`** | `0.6126` | `0.6619` | `0.7043` | **`+0.0424 [+0.0325, +0.0532]`** | `+0.00378 [+0.00087, +0.00695]` | `0 / 3 / 2` | **Item 1 (PASS)** |

*(Consistent with `T16-S7`, `Hs_DPP4` retains small positive residual pairwise gain `+0.00328..+0.00378` under `+cov` while `SIM_1D` beats held-out `OLS+Pair` cleanly across all 8 configurations.)*

### 3.2 H2 — Differential Pairwise Structure in the Paired `Hs_DPP4` vs. `Ce_DPF3` Contrast (`sym_qmap`, `8mer_ge10`, `N=8,051, C=1,433`)

> **Interpretation Scope (`T16-S11`, `T16-S12`):** What H2-Primary shows is pairwise structure in the observed paired contrast (`dR2_unif = +0.01678`) that same-enzyme contrasts under replicate noise, monotone links after noise, or monotone links before noise (`DEV` auditor check `E6`) do not reproduce. It does **not** establish latent pocket rewiring between enzymes: the two enzymes correlate at `~0.70` (vs. `0.90–0.97` for same-enzyme nulls) and have distinct 1D additive specificity profiles, so a shared latent pairwise term viewed through two different additive indices could also induce a non-zero paired contrast. Furthermore, because `NULL24` (at knots `25/15`, vs. runner `30/20/500`, `T16-S13`) is generated from only 6 underlying replicate pairs and negative null fluctuations reach `-0.0265` on `DEV` `8mer_ge10` (`-0.0106` on `6mer`), H2 is carried specifically by direct comparison against the 11 split-matched `VAL_DEV` controls (`item 2`). No `sym_qmap` invariance claim covers non-invertible hard censoring (which failed synthetic Panel 9 and was replaced there by a strictly monotone link); a committed `DEV`-only pre-noise transform suite (replacing uncommitted auditor `E6`) will be added before any manuscript (`T16-S11`).

| Contrast | `n_sig_harm` | `n_sig_skat` | `n_sig_unif` | Hit Pair(s) / Top Pair (`p_unif`) | `dR2_unif` (95% CI) |
|---|---|---|---|---|---|
| **`PRIMARY 8mer_ge10` (`Hs_DPP4 vs Ce_DPF3`)** | `0` | **`1`** | **`1`** | **`P2:P1`** (`p_u=0.01198`; `P1:P1'` `0.27545`, `P1:P2'` `1.00`) | **`+0.01678 [+0.00930, +0.02558]`** |
| `SENS 6mer` (`Hs_DPP4 vs Ce_DPF3`) | `0` | `2` | `2` | `P1:P1'`, `P2:P1` (secondary sensitivity) | `+0.01495 [+0.00833, +0.02226]` |
| `CTRL DPP4_r1_vs_r2` | `0` | `0` | `0` | None (top `P2:P1`, `p_u=1.000`) | `-0.00008 [-0.00033, +0.00015]` |
| `CTRL DPP4_r2_vs_r3` | `1` | `0` | `0` | None (top `P2:P1`, `p_u=0.05988`) | `+0.00008 [-0.00096, +0.00107]` |
| `CTRL DPP4_r1_vs_r3` | `0` | `0` | `0` | None (top `P2:P1`, `p_u=0.89421`) | `+0.00000 [-0.00000, +0.00000]` |
| `CTRL DPF3_r1_vs_r2` | `0` | `0` | `0` | None (top `P1':P6'`, `p_u=0.11178`) | `-0.00003 [-0.00030, +0.00024]` |
| `CTRL DPF3_r2_vs_r3` | `0` | `0` | `0` | None (top `P2:P1`, `p_u=1.000`) | `-0.00000 [-0.00000, -0.00000]` |
| `CTRL DPF3_r1_vs_r3` | `0` | `0` | `0` | None (top `P1:P1'`, `p_u=0.59481`) | `-0.00037 [-0.00098, +0.00014]` |
| `CTRL DPP4_r1_vs_T_g15_c010_r2` | `0` | `0` | `0` | None (top `P2:P6'`, `p_u=0.67864`) | `-0.00031 [-0.00076, +0.00012]` |
| `CTRL DPF3_r1_vs_T_g15_c010_r2` | `0` | `0` | `0` | None (top `P1':P6'`, `p_u=0.35130`) | `+0.00014 [-0.00024, +0.00061]` |
| `CTRL DPP4_r1_vs_r2_to_DPF3_marg` | `0` | `0` | `0` | None (top `P2:P1`, `p_u=1.000`) | `-0.00018 [-0.00039, +0.00004]` |
| `CTRL DPF3_r1_vs_r2_to_DPP4_marg` | `0` | `0` | `0` | None (top `P2:P1`, `p_u=1.000`) | `-0.00049 [-0.00197, +0.00109]` |
| `CTRL noenz_135_vs_246` | `0` | `0` | `0` | None (top `P2:P1`, `p_u=1.000`) | `-0.00013 [-0.00145, +0.00105]` |

- **Scan Control Disclosure (`T16-S12`):** On `DEV`, `sym_qmap` gave `1/24` scan hits at `(knots=25, iter=15)` (`run_v05_s1_null_family_dev.py`) and `3/11` direct-replicate single-pair hits (`DPP4_r2_vs_r3` `P1:P6'`, `DPP4_r1_vs_r3` `P2':P3'`, `DPF3_r2_vs_r3` `P3':P6'`) at locked `(knots=30, iter=20)`. On `VAL_DEV` at locked `(knots=30, iter=20)`, **`0/11` controls had a unified scan hit** and **`0/11` controls had `dR2_unif CI > 0`**.
- **H2-Secondary Failure Diagnosis (`T16-S12`):** Neither secondary localization nor frozen driver signs replicated on `VAL_DEV`: `8mer_ge10` hit `P2:P1` (`SKAT`, not pre-registered `P1:P1'`/`P1:P2'`, so `loc = FAIL`), and the plain binomial sign test matched `8/12` (`66.7%`, `p = 0.1938` -> `sign = FAIL`, with `8/12` frozen signs positive and `GG` at `P1:P1'` matching near `-0.034`). Consequently, pair-level and cell-level claims are withdrawn while aggregate H2-Primary passes (`+0.01678` vs max control `+0.00014`). *(Per `T16-S13`, `0.70` was an upper bound on H2-Primary subsampling power.)*

### 3.3 H3 — Cross-Modality `pTyr-Var` Monotone-Link 1D Gain (`VAL_DEV` `N=2,034, C=498`, `tyrfree N=120, C=73`)

| Construct | Gated? | `OLS_1D` | `SIM_1D` | `SIM_1D - OLS_1D` (95% CI) | `Tyr-Free 0Y` vs `1Y` (`mean_0Y/sd_0Y` vs `mean_1Y/sd_1Y`) |
|---|---|---|---|---|---|
| **`Kinase c-Src`** | **Yes (Item 1 & 3)** | `0.2778` | `0.3357` | **`+0.0579 [+0.0170, +0.1000]`** | `-1.0270 / 0.3750` vs `-0.6189 / 1.0078` |
| **`Kinase Fyn`** | **Yes (Item 1 & 3)** | `0.2989` | `0.2972` | `-0.0017 [-0.0661, +0.0661]` | `-1.0118 / 0.3493` vs `-0.6616 / 0.9894` |
| **`Kinase Hck`** | **Yes (Item 1 & 3)** | `0.3324` | `0.3687` | `+0.0364 [-0.0571, +0.1330]` | `-0.9198 / 0.4032` vs `-0.5999 / 0.9670` |
| **`Kinase FGFR1`** | **Yes (Item 1 & 3)** | `0.2180` | `0.3036` | **`+0.0856 [+0.0162, +0.1444]`** | `-0.8950 / 0.4265` vs `-0.6905 / 0.8771` |
| `Kinase c-Abl` | Reported | `0.1132` | `0.0417` | `-0.0715 [-0.1954, +0.0237]` | `-0.3726 / 0.5221` vs `-0.3344 / 0.8304` |
| `Kinase AncSZ` | Reported | `0.4186` | `0.4467` | `+0.0281 [-0.0089, +0.0728]` | `-0.0718 / 0.5195` vs `-0.0424 / 0.6130` |
| `Kinase EPHB1` | Reported | `0.1564` | `0.1582` | `+0.0018 [-0.1112, +0.0884]` | `-0.7879 / 0.5087` vs `-0.6478 / 0.8730` |
| `SH2 c-Src` (expl.) | No | `0.1974` | `0.1989` | `+0.0016 [-0.0850, +0.0731]` | `—` (`u=0`, `dR2_u=+0.00615`) |
| `SH2 SHP2-C` (expl.) | No | `0.0656` | `0.0837` | `+0.0182 [+0.0016, +0.0349]` | `—` (`u=0`, `dR2_u=+0.00738`) |
| `SH2 Grb2` (expl.) | No | `0.0161` | `-0.0852` | `-0.1013 [-0.2524, +0.0309]` | `—` (`u=0`, `dR2_u=+0.00231`) |
| `Ab 4G10` (neg ctrl) | Reported (non-gating) | `0.2164` | `0.2136` | `-0.0028 [-0.0258, +0.0187]` | `—` (`u=0`, `dR2_u=+0.00418`) |

- **Exploratory `pTyr-Var` `dd` (`sym_qmap`):** `c-Src vs Fyn` (`u=0`, `dR2=-0.00204 [-0.00935, +0.00546]`), `FGFR1 vs FGFR3` (`u=0`, `dR2=-0.00452 [-0.01742, +0.00652]`), `c-Src vs FGFR1` (`u=0`, `dR2=-0.00822 [-0.01701, -0.00016]`) — all remain null as expected.

---

## 4. Next Steps & Copy-Paste Prompt for Claude Fable (`AUDIT 2`)

- **`AUDIT_STATE.md` Reminder (`T16-S13`):** Left untouched by Neon per `AGENTS.md` §1 (concurrent chats rule); O.J.R. should add the Track 16 row directly.
- **`VAULT_FINAL` Status:** Strictly sealed pending Claude Fable `AUDIT 2` (`VAL_DEV` verification & `VAULT_FINAL` pre-unseal guidance, noting what `H2` / `H1` / `H3` claims will carry into `VAULT_FINAL` given `H2-Secondary`'s `VAL_DEV` failure).

```text
Audit Track 16 (`16_weft_pepbind`, `WEFT-PepBind`) `AUDIT 2` (`VAL_DEV` Confirmatory Replication) strictly read-only against `docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_2.md`, commits `2dcdb92` (pre-unseal addendum) and `30389da` (raw one-shot `VAL_DEV` output), `workspaces/tier2_lab/16_weft_pepbind/splits/VAL_DEV_PREREGISTRATION.md`, `workspaces/tier2_lab/16_weft_pepbind/scripts/score_v05_audit2_valdev.py`, and `results/{v05_confirmatory_VAL_DEV.json,v05_confirmatory_VAL_DEV_stdout.log,v05_audit2_valdev_scorecard.json}`, without touching `VAULT_FINAL`.
Verify provenance lock (`core_sha256`, `script_sha256`, `dev_ref_sha256`, `input_sha256`, `scripts_dirty == false`), verify script-derived verdicts (`H1 PASS`, `H2-Primary PASS` with `0/11` controls flagging and `P2:P1`/`8/12` `H2-Secondary` non-replication transparently retired, `H3 PASS` on 4 active kinases & `7/7` Tyr-free attenuation), and check compliance with `T16-S10`..`T16-S13`.
Return PASS / FAIL verdict (`GO` / `NO-GO` on drafting the `VAULT_FINAL` pre-registration for `AUDIT 3`) and log to `docs/audit/AUDIT_LOG.md`.
```

# Audit Handoff — Track 12 (`WEFT-QEC`, `12_weft_qec`) — `AUDIT 3` (`VAULT_FINAL` Confirmatory Verification, Route 1)

- **Track:** `12_weft_qec` (`WEFT-QEC`, Brief: [`workspaces/tier2_lab/12_weft_qec/BRIEF.md`](../workspaces/tier2_lab/12_weft_qec/BRIEF.md))
- **Governance Stage:** **`AUDIT 3` (`VAULT_FINAL` Confirmation, Route 1)** (following Claude Fable **`AUDIT 3 PRE-UNSEAL GO`** in `abfd83e` and O.J.R. launch authorization)
- **Pre-Registered Execution Provenance (`T12-S17(a),(b),(f)`):**
  - **Launch Checkout / Tree (`T12-S17(a)`):** `git_commit = abfd83ed787a9cf48807a92000ffe4612d199aaa`, **`git_track12_dirty = False`** (Track 12 tree clean at frozen pre-unseal candidate `ffa32b6c6618234929b6cedad4eb93928728c90c`).
  - **Immutable 11-File Lock (`11/11 OK`):** `splits/LOCK_VAULT_FINAL_SHA256.txt` SHA256 `2c022d56cc475c68189293cc0530a64ec5a53e2f496b52f4ac3ba565169a613c` (identical pre- and post-run; `lock_sha256_verified = True`; `VAULT_FINAL_PREREG.md` `20a2b21d53556a7406cfeb22c1feb02216ef7ee4917faf16161a064076ed5555`; `run_vault_final_audit3.py` `bdbbe58999c20c2ebcd0134090e4ef5ad8aca52e6d2f87dc6bac04075019b55a`; `frozen_dev_manifest_v05.json` `7d897f9da4ac317912d829f288eb24d82bed912794ae24d781927b7134ddbfcf`).
  - **Raw One-Shot `VAULT_FINAL` Commit (`origin/main`, Pre-Analysis `T12-S17(f)`):** `dafb3f264efbcc01c330c295b5302f76da333cd9` (committed and pushed immediately before any post-run writeup or analysis).
  - **Artifacts & SHA256s:**
    - `workspaces/tier2_lab/12_weft_qec/results/vault_final_audit3_results.json` (`129,341` bytes, `< 50 MB`, SHA256 `aa43fefc88074ced20c2b5bee4a95be2dc07ecad5e4932962945d3d5fc318183`)
    - `workspaces/tier2_lab/12_weft_qec/results/vault_final_audit3_sidecar.json` (`7,662,350` bytes, `~7.31 MB < 50 MB`, SHA256 `e274d853d45a362bc8f6f621c946085db4d930492fc5e80ed18800d50d766898`)
  - **Run Coverage & Non-Crash Scope (`T12-S17(b),(f)`):** Single uninterrupted one-shot run (`1414.4s` / `23m35s`, exit `0`, zero OOM kills, zero crash re-runs, zero `NaN`/`allow_nan=False` aborts, `100/100` `_cd_index.json` byte sizes verified, `geometry_verified = True` on all `20` runs). *Disclosure (`T12-S17(f)`):* `test_vault_final_branch_e2e.py` substituted `DEV` stand-ins; this one-shot `VAULT_FINAL` execution was the first live execution of the vault fetcher/loader and bulk window counts `W = 41..61`.
  - **Internal `AUDIT 3` Verifier (`56eea78d`, `qec_audit3_verifier`):** Clean-context verification **PASS** (`LOCK_VAULT_FINAL_SHA256.txt` `11/11 OK`, `0` diffs vs `ffa32b6` on frozen scripts/splits/manifest, `evaluate_vault_final_hypotheses` `0.0` diff, full sidecar & `40`-row cross-basis numerical match, `0` external vault files, and `T12-S17(a)`–`(g)` compliance verified).
- **Permanent Seal Status:** **`72Q`, Sycamore `6804040`, `repetition`, and `obs_flips_{predicted,actual}.b8` remain 100% SEALED** (`0` files matching those tokens anywhere under `scratch/tier2_lab/12_weft_qec/`).

---

## 1. Pre-Registered Hypothesis Scorecard (`VAULT_FINAL` `r170..r250`, Bind Rule `overall_go = H1 ∧ H3 ∧ H4`)

> **Headline Verdict (`T12-S17(d)`):** **`overall_go = True`** (`H1 = True`, `H3 = True`, `H4 = True`). Under Route 1 (`VAULT_FINAL_PREREG.md`), **`H1`, `H3`, and `H4` were developed on `DEV` and confirmed on `VAL_DEV` and `VAULT_FINAL`** with zero post-hoc threshold edits. **Mandatory `H2` Disclosure (`VAL_DEV_PREREG` / `VAULT_FINAL_PREREG` §4.3):** pre-registered `H2` failed on `VAL_DEV` in `3` of `4` `d7 Class I` rounds (`r90`, `r130`, `r150`), was permanently withdrawn from the confirmatory family (`WITHDRAWN_POST_VAL_DEV_DESCRIPTIVE_ONLY`), and is logged descriptively only on `VAULT_FINAL`.

| Hypothesis | Pre-Registered Route 1 Scope & Bound | `VAULT_FINAL` (`r170, r190, r210, r230, r250`) Result | Verdict |
|---|---|---|---|
| **`H1` (O3 Null Calibration + Tightened O4 Inflation Bound)** | `d7_o3` & `d5_o3`: `<= 1` Bonf hit / 10 runs; clean mean `<= 1.25` (avg) & `<= 1.40` (max run). `d7_o4`: **ALL THREE:** `avg_mean_g2 <= 1.60` ∧ `excess/W <= 0.040` ∧ `max |mean w4_hat| <= 1.5e-5`. | **`d7_o3`:** `10/10` clean (`avg=0.9662, max=1.0421, bonf=0/2,000` vs `0.08` expected). **`d5_o3`:** `10/10` clean (`avg=0.9715, max=1.0970, bonf=0/2,000` vs `0.16` expected). **`d7_o4`:** `avg_mean_g2=1.1223 <= 1.60` (binding clause at `mean_W=51.0`), `excess/W=0.002398 <= 0.040`, `max |w4_hat|=1.20e-6 <= 1.5e-5`, `bonf=1/1,000` (`G2=14.404 < 20`). | **`PASS` (`True`)** |
| **`H2` (Cross-Basis `X` vs `Z` Pearson `r`)** | Withdrawn post-`VAL_DEV` (`confirmatory_gated = False`); logged descriptively only. | Failed `0.90` on `VAL_DEV` `d7 Class I` (`3/4` rounds); descriptive `VAULT_FINAL` tables reported in §4 below without confirmatory claim. | **`WITHDRAWN_POST_VAL_DEV_DESCRIPTIVE_ONLY`** |
| **`H3` ($R_{4/3}$ Separation on Primary Round `r170`)** | `X/r170` & `Z/r170` (`B=200` bootstrap): `D1 > 0.55`, `B2_quads < 0.45`, `diff_CI_lo > 0.20`. | **`X/r170`:** `D1 = 0.7628` (`boot = 0.7628`, `CI [0.7612, 0.7645]`) vs `B2 = 0.2504` (`boot = 0.2491`, `CI [0.2273, 0.2703]`), `diff = +0.5124` (`boot = +0.5137`, `CI [0.4918, 0.5348]`). **`Z/r170`:** `D1 = 0.7629` (`boot = 0.7627`, `CI [0.7611, 0.7647]`) vs `B2 = 0.2165` (`boot = 0.2165`, `CI [0.1952, 0.2383]`), `diff = +0.5464` (`boot = +0.5462`, `CI [0.5237, 0.5671]`). | **`PASS` (`True`)** |
| **`H4` (Frozen `DEV r50` Top-10 `Class II` & Hotspots)** | Top-10 `Class II` `>= 8/10` same-sign & `>= 5/10` Bonf sig on all `10` `d7` runs; stabs `0` & `26` `A1_sig_48` `>= 75%` (`>= 8/10`). | **Top-10 `Class II`:** **`10/10` same-sign AND `10/10` Bonf sig on ALL `10/10` runs** (`0` failures). **Hotspots:** `stab 0 (0,8)` **`10/10` (`1.00`)** `A1_sig_48` (`G2 = 116.28–413.43`, `A4_sig_48 = 10/10`); `stab 26 (6,12)` **`9/10` (`0.90`)** `A1_sig_48` (`Z/r170 G2 = 9.95 < 10.73`, other 9 runs `14.66–444.58`, `A4_sig_48 = 6/10`). | **`PASS` (`True`)** |

---

## 2. Burst Anatomy, Order-3 Control Calibration & `H4` Hotspot Margins (`T12-S17(e),(g)`)

- **Burst Anatomy Across All `20` `VAULT_FINAL` Runs (`T12-S17(g)`):** All `20/20` runs (`d7` & `d5`, `X`/`Z`, `r170..r250`) had `frac_gt_2x_med = 0.00000` (`CLEAN_OR_MILD`, `0` `BURST_ACTIVE` runs; `mean_rate = 0.0680–0.0812`, `max_rate = 0.0932–0.1166`, `quartile_drift_ratio = 1.0061–1.0359`). Because no run reached the burst threshold (`frac_gt_2x_med >= 0.005`), the `BURST_ACTIVE` branch was not triggered; per `VAULT_FINAL_PREREG.md` §3 and `T12-S17(g)`, any burst-active pass is framed strictly as tail control rather than calibration.
- **Order-3 Stratified Controls (`C_distant_ctrl`, `200` motifs/run × `10` runs = `2,000` tests/patch, `T12-S17(e)`):**
  - `d7` (`crit3 = 16.850`, `0.08` Bonferroni hits expected under exact $\chi^2_1$ calibration over `2,000` tests): **`strat_1s_w0`** `mean_g2 = 0.8747–1.0421` (`avg = 0.9662`), **`0/2,000` Bonferroni hits**, body `4.25% > 3.84`, pooled `q999 = 12.708`, `max = 15.231`. Baselines: **`pooled_dmw_w0`** `mean_g2 = 0.8634–1.0243` (`avg = 0.9677`), `0/2,000` Bonf hits, `4.45% > 3.84`, `q999 = 13.177`, `max = 16.271`; **`strat_dmw_w0`** (fine stratification Neyman–Scott inflation) `mean_g2 = 1.2494–1.5176` (`avg = 1.3890`), `3/2,000` Bonf hits (`2` in `X/r170`, `1` in `Z/r170`), `8.70% > 3.84`, `q999 = 18.452`, `max = 24.567`.
  - `d5` (`crit3 = 15.579`, `0.16` Bonferroni hits expected under exact $\chi^2_1$ calibration over `2,000` tests): **`strat_1s_w0`** `mean_g2 = 0.8351–1.0970` (`avg = 0.9715`), **`0/2,000` Bonferroni hits**, body `4.35% > 3.84`, pooled `q999 = 9.192`, `max = 11.127`. Baselines: **`pooled_dmw_w0`** `mean_g2 = 0.8229–1.0888` (`avg = 0.9697`), `0/2,000` Bonf hits, `4.65% > 3.84`, `q999 = 9.859`, `max = 11.444`; **`strat_dmw_w0`** `mean_g2 = 0.9494–1.6228` (`avg = 1.1917`), `2/2,000` Bonf hits, `7.30% > 3.84`, `q999 = 14.528`, `max = 20.390`.

### `H4` Persistent Hotspot Margin Table (`d7`, `A1_same_3r` `G2` vs `10.73` Threshold, `T12-S17(e)`)

| Run (`d7`) | `W` | Stab `0` `(0,8)` `G2` (`sig48`) | Stab `26` `(6,12)` `G2` (`sig48`) | Stab `13` `(4,10)` `G2` (`sig48`) *(desc.)* | Stab `14` `(4,12)` `G2` (`sig48`) *(desc.)* | Top-10 `Class II` (`same_sign` / `bonf`) |
|---|---|---|---|---|---|---|
| `X/r170` | `41` | `168.29` (`True`) | `37.08` (`True`) | `652.58` (`True`) | `51.22` (`True`) | `10/10` / `10/10` |
| `Z/r170` | `41` | `116.28` (`True`) | **`9.95`** (`False`) | `81.84` (`True`) | `16.63` (`True`) | `10/10` / `10/10` |
| `X/r190` | `46` | `337.67` (`True`) | `14.66` (`True`) | `8.74` (`False`) | `2142.40` (`True`) | `10/10` / `10/10` |
| `Z/r190` | `46` | `413.43` (`True`) | `61.11` (`True`) | `64.01` (`True`) | `1872.44` (`True`) | `10/10` / `10/10` |
| `X/r210` | `51` | `166.70` (`True`) | `15.60` (`True`) | `90.17` (`True`) | `23.62` (`True`) | `10/10` / `10/10` |
| `Z/r210` | `51` | `117.00` (`True`) | `38.11` (`True`) | `1.11` (`False`) | `3.07` (`False`) | `10/10` / `10/10` |
| `X/r230` | `56` | `230.92` (`True`) | `68.45` (`True`) | `85.91` (`True`) | `24.78` (`True`) | `10/10` / `10/10` |
| `Z/r230` | `56` | `265.28` (`True`) | `444.58` (`True`) | `5.34` (`False`) | `12.56` (`True`) | `10/10` / `10/10` |
| `X/r250` | `61` | `223.90` (`True`) | `19.54` (`True`) | `0.81` (`False`) | `3.82` (`False`) | `10/10` / `10/10` |
| `Z/r250` | `61` | `194.31` (`True`) | `57.41` (`True`) | `207.56` (`True`) | `26.94` (`True`) | `10/10` / `10/10` |
| **Run Summary** | — | **`10/10` (`1.00`), `A4` `10/10`** | **`9/10` (`0.90`), `A4` `6/10`** | `6/10` (`0.60`), `A4` `8/10` | `8/10` (`0.80`), `A4` `6/10` | **`10/10` runs (`0` failures)** |

---

## 3. Order-4 Per-Run Controls (`mean G2` & `mean_w4_hat`), `G2 >= 20` Filtering & Caveats (`T12-S17(c),(g)`)

| Run (`d7`) | `W` | `D4` Ctrl `mean G2` | `D4` Ctrl `mean_w4_hat` | `D4` Bonf (`G2>=20`) | `D1` Bonf (`G2>=20`) | `D2_fwd_XZ` Bonf (`G2>=20`) | `D2_fwd_ZX` Bonf (`G2>=20`) | `D2_mixed_SI>0` (`G2>=20`) | `D2_mixed_SI=0` Bonf (`G2>=20`) |
|---|---|---|---|---|---|---|---|---|---|
| `X/r170` | `41` | `1.3477` | `+1.20e-06` | `0/100` (`0`) | `25/25` (`25`) | `14/25` (`12`) | `15/25` (`12`) | `25/25` (`25`) | `53/75` (`50`) |
| `Z/r170` | `41` | `0.9102` | `+4.70e-07` | `0/100` (`0`) | `25/25` (`25`) | `16/25` (`13`) | `13/25` (`13`) | `25/25` (`25`) | `57/75` (`52`) |
| `X/r190` | `46` | `0.8379` | `+2.90e-07` | `0/100` (`0`) | `25/25` (`25`) | `18/25` (`14`) | `18/25` (`15`) | `25/25` (`25`) | `53/75` (`49`) |
| `Z/r190` | `46` | `1.1725` | `-1.20e-07` | `0/100` (`0`) | `25/25` (`25`) | `18/25` (`16`) | `16/25` (`12`) | `25/25` (`25`) | `56/75` (`49`) |
| `X/r210` | `51` | `1.3203` | `-3.30e-07` | `0/100` (`0`) | `25/25` (`25`) | `19/25` (`16`) | `19/25` (`15`) | `25/25` (`25`) | `57/75` (`54`) |
| `Z/r210` | `51` | `1.0867` | `+7.50e-07` | `1/100` (`0`, `14.404`) | `25/25` (`25`) | `17/25` (`15`) | `18/25` (`15`) | `25/25` (`25`) | `60/75` (`53`) |
| `X/r230` | `56` | `1.1086` | `-3.20e-07` | `0/100` (`0`) | `25/25` (`25`) | `17/25` (`15`) | `21/25` (`16`) | `25/25` (`25`) | `59/75` (`55`) |
| `Z/r230` | `56` | `1.0988` | `+2.50e-07` | `0/100` (`0`) | `25/25` (`25`) | `17/25` (`16`) | `19/25` (`16`) | `25/25` (`25`) | `60/75` (`53`) |
| `X/r250` | `61` | `1.2243` | `-8.80e-07` | `0/100` (`0`) | `25/25` (`25`) | `18/25` (`17`) | `18/25` (`14`) | `25/25` (`25`) | `60/75` (`54`) |
| `Z/r250` | `61` | `1.1162` | `+8.00e-08` | `0/100` (`0`) | `25/25` (`25`) | `19/25` (`18`) | `20/25` (`14`) | `25/25` (`25`) | `60/75` (`58`) |

- **Binding Order-4 Bound Explanation (`T12-S17(c)`):** At `mean_n_windows = 51.0` (`W = 41, 46, 51, 56, 61`), the per-window clause (`excess_mean_g2_per_window <= 0.040`) allows an average control `G2` up to `1.0 + 0.040 * 51.0 = 3.04` and therefore cannot bind. The tightened clause **`avg_mean_g2 <= 1.60` is the binding test**, satisfied here at **`1.1223`** (`per-run = 0.8379–1.3477`, `excess/W = 0.002398`, `max |mean w4_hat| = 1.20e-6 <= 1.5e-5`). Keeping `G2 < 20` hits out of headlines (`T12-S17(c)`), `D4_distant_ctrl4` has **`0/1,000`** hits with `G2 >= 20` (the single Bonferroni hit in `Z/r210` quad `218` is `G2 = 14.404 < 20`), whereas `D1` (`25/25`), `D2_mixed_SI>0` (`25/25`), `D2_fwd` (`12–18/25`), and `D2_mixed_SI=0` (`49–58/75`) remain present above `G2 >= 20`.
- **Descriptive `decoder_prior_characterization_vs_RL_DEM` (`Class I` Top-10):** `10/10` same-sign (`10/10` Bonf) on `X/r170..X/r250`, vs `4/10` same-sign (`8–10/10` Bonf) on `Z/r170..Z/r250`.
- **Literature Caveat (`T12-S17(g)`):** The Wagner et al. Fourier/Walsh syndrome-moment reference remains unverified inference pending direct paper inspection.

---

## 4. Descriptive Cross-Basis (`X` vs `Z`) Table (`H2` Withdrawn Post-`VAL_DEV`, Descriptive-Only, `T12-S17(e)`)

Pre-registered `H2` failed on `VAL_DEV` in `3` of `4` `d7 Class I` rounds and was withdrawn from the confirmatory family (`WITHDRAWN_POST_VAL_DEV_DESCRIPTIVE_ONLY`); the table below records the `VAULT_FINAL` values descriptively.

| Patch / Round | Family | `weft_within_geom_r` | `weft_si_residual_r` | `weft_raw_pearson_r` | `weft_spearman_rho` | `dmw_pearson_r` | `pooled_dmw_pearson_r` | `naive_k3_pearson_r` |
|---|---|---|---|---|---|---|---|---|
| `d7 / r170` | `B1_ClassI` | `0.9584` | `0.9509` | `0.9585` | `0.9647` | `0.9584` | `0.9585` | `0.9382` |
| `d7 / r170` | `B2_ClassI` | `0.9826` | `0.9813` | `0.9848` | `0.9578` | `0.9848` | `0.9848` | `0.9830` |
| `d7 / r170` | `B1_ClassII` | `0.9293` | — | `0.9370` | `0.9146` | `0.9343` | `0.9366` | `0.9617` |
| `d7 / r170` | `B2_ClassII` | `0.9593` | — | `0.9595` | `0.9049` | `0.9581` | `0.9599` | `0.9599` |
| `d7 / r190` | `B1_ClassI` | `0.7634` | `0.7325` | `0.7635` | `0.8681` | `0.8573` | `0.7603` | `0.7181` |
| `d7 / r190` | `B2_ClassI` | `0.9692` | `0.9681` | `0.9721` | `0.9376` | `0.9764` | `0.9640` | `0.9716` |
| `d7 / r190` | `B1_ClassII` | `0.9340` | — | `0.9424` | `0.9153` | `0.9424` | `0.9421` | `0.8895` |
| `d7 / r190` | `B2_ClassII` | `0.8706` | — | `0.8718` | `0.9196` | `0.9116` | `0.7984` | `0.8154` |
| `d7 / r210` | `B1_ClassI` | `0.7308` | `0.7139` | `0.7303` | `0.9772` | `0.7297` | `0.7304` | `0.7346` |
| `d7 / r210` | `B2_ClassI` | `0.9926` | `0.9920` | `0.9935` | `0.9845` | `0.9935` | `0.9934` | `0.9835` |
| `d7 / r210` | `B1_ClassII` | `0.9471` | — | `0.9523` | `0.9259` | `0.9516` | `0.9519` | `0.7745` |
| `d7 / r210` | `B2_ClassII` | `0.9693` | — | `0.9695` | `0.9400` | `0.9689` | `0.9690` | `0.9418` |
| `d7 / r230` | `B1_ClassI` | `0.5326` | `0.5303` | `0.5299` | `0.9800` | `0.5302` | `0.5299` | `0.5170` |
| `d7 / r230` | `B2_ClassI` | `0.9909` | `0.9901` | `0.9919` | `0.9808` | `0.9918` | `0.9919` | `0.9775` |
| `d7 / r230` | `B1_ClassII` | `0.9503` | — | `0.9542` | `0.9452` | `0.9532` | `0.9541` | `0.7028` |
| `d7 / r230` | `B2_ClassII` | `0.9624` | — | `0.9619` | `0.9180` | `0.9620` | `0.9598` | `0.9239` |
| `d7 / r250` | `B1_ClassI` | `0.4791` | `0.4137` | `0.4791` | `0.8714` | `0.5632` | `0.4743` | `0.4558` |
| `d7 / r250` | `B2_ClassI` | `0.9486` | `0.9441` | `0.9545` | `0.9542` | `0.9604` | `0.9380` | `0.9573` |
| `d7 / r250` | `B1_ClassII` | `0.9487` | — | `0.9543` | `0.9262` | `0.9541` | `0.9538` | `0.8110` |
| `d7 / r250` | `B2_ClassII` | `0.8811` | — | `0.8814` | `0.9333` | `0.9068` | `0.8002` | `0.8590` |
| `d5 / r170` | `B1_ClassI` | `0.9905` | `0.9887` | `0.9906` | `0.9021` | `0.9906` | `0.9906` | `0.9789` |
| `d5 / r170` | `B2_ClassI` | `0.9942` | `0.9938` | `0.9954` | `0.9781` | `0.9956` | `0.9953` | `0.9948` |
| `d5 / r170` | `B1_ClassII` | `0.9235` | — | `0.9308` | `0.9233` | `0.9313` | `0.9294` | `0.9712` |
| `d5 / r170` | `B2_ClassII` | `0.9296` | — | `0.9284` | `0.8705` | `0.9270` | `0.9276` | `0.9516` |
| `d5 / r190` | `B1_ClassI` | `0.9968` | `0.9964` | `0.9968` | `0.9680` | `0.9970` | `0.9968` | `0.9946` |
| `d5 / r190` | `B2_ClassI` | `0.9931` | `0.9923` | `0.9942` | `0.9766` | `0.9945` | `0.9937` | `0.9933` |
| `d5 / r190` | `B1_ClassII` | `0.9095` | — | `0.9144` | `0.9087` | `0.9150` | `0.9139` | `0.9737` |
| `d5 / r190` | `B2_ClassII` | `0.9311` | — | `0.9306` | `0.8969` | `0.9301` | `0.9288` | `0.9647` |
| `d5 / r210` | `B1_ClassI` | `0.9427` | `0.9252` | `0.9423` | `0.9842` | `0.9428` | `0.9423` | `0.9413` |
| `d5 / r210` | `B2_ClassI` | `0.9919` | `0.9912` | `0.9935` | `0.9728` | `0.9935` | `0.9937` | `0.9791` |
| `d5 / r210` | `B1_ClassII` | `0.9406` | — | `0.9433` | `0.9445` | `0.9407` | `0.9448` | `0.9233` |
| `d5 / r210` | `B2_ClassII` | `0.9418` | — | `0.9388` | `0.9080` | `0.9372` | `0.9396` | `0.8957` |
| `d5 / r230` | `B1_ClassI` | `0.9366` | `0.9205` | `0.9353` | `0.9895` | `0.9353` | `0.9352` | `0.9308` |
| `d5 / r230` | `B2_ClassI` | `0.9976` | `0.9970` | `0.9976` | `0.9899` | `0.9976` | `0.9976` | `0.9714` |
| `d5 / r230` | `B1_ClassII` | `0.9605` | — | `0.9619` | `0.9544` | `0.9617` | `0.9622` | `0.9411` |
| `d5 / r230` | `B2_ClassII` | `0.9558` | — | `0.9542` | `0.9095` | `0.9549` | `0.9536` | `0.8962` |
| `d5 / r250` | `B1_ClassI` | `0.9490` | `0.9336` | `0.9491` | `0.9658` | `0.9517` | `0.9491` | `0.9311` |
| `d5 / r250` | `B2_ClassI` | `0.9957` | `0.9951` | `0.9963` | `0.9792` | `0.9962` | `0.9963` | `0.9954` |
| `d5 / r250` | `B1_ClassII` | `0.9648` | — | `0.9676` | `0.9640` | `0.9676` | `0.9680` | `0.9709` |
| `d5 / r250` | `B2_ClassII` | `0.9673` | — | `0.9669` | `0.9412` | `0.9665` | `0.9671` | `0.9561` |

---

## 5. Copy-Paste Prompt for Claude Fable (`AUDIT 3` Confirmation & Mode C Graduation)

```text
Perform AUDIT 3 (read-only VAULT_FINAL confirmatory verification) on Track 12 (`WEFT-QEC` v0.5 Route 1, frozen pre-unseal commit `ffa32b6c6618234929b6cedad4eb93928728c90c`, launch commit `abfd83ed787a9cf48807a92000ffe4612d199aaa`, raw VAULT_FINAL commit `dafb3f264efbcc01c330c295b5302f76da333cd9`, lock `2c022d56cc475c68189293cc0530a64ec5a53e2f496b52f4ac3ba565169a613c`) in `~/code/weft-hillclimb`.
Read `docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_3.md`, `AUDIT_STATE.md` (Track 12 row), `workspaces/tier2_lab/12_weft_qec/splits/VAULT_FINAL_PREREG.md`, and audit `workspaces/tier2_lab/12_weft_qec/results/vault_final_audit3_results.json` (SHA256 `aa43fefc88074ced20c2b5bee4a95be2dc07ecad5e4932962945d3d5fc318183`) + `workspaces/tier2_lab/12_weft_qec/results/vault_final_audit3_sidecar.json` (SHA256 `e274d853d45a362bc8f6f621c946085db4d930492fc5e80ed18800d50d766898`) without modifying any locked file.
Verify: (1) `11/11` `LOCK_VAULT_FINAL_SHA256.txt` unchanged, `git_track12_dirty == False`, `100/100` file-size verification, and `{H1, H3, H4}` plus descriptive tables recomputed from `vault_final_audit3_sidecar.json` match the committed JSON and handoff (`overall_go = True`: `H1 = True`, `H3 = True`, `H4 = True`, `H2 = WITHDRAWN_POST_VAL_DEV_DESCRIPTIVE_ONLY`), (2) full compliance with `T12-S17(a)`–`(g)`, and (3) `72Q`, `6804040`, `repetition`, and `obs_flips_{predicted,actual}.b8` remain 100% sealed.
If clean, issue `AUDIT 3 VERIFIED` / Mode C graduation for `{H1, H3, H4}` (while preserving the explicit `H2` failure/withdrawal record on `VAL_DEV`).
```

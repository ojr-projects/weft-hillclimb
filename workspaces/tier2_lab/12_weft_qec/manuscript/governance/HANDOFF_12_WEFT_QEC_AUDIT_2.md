# Audit Handoff — Track 12 (`WEFT-QEC`, `12_weft_qec`) — `AUDIT 2` (`VAL_DEV` Confirmatory Replication)

- **Track:** `12_weft_qec` (`WEFT-QEC`, Brief: [`workspaces/tier2_lab/12_weft_qec/BRIEF.md`](../workspaces/tier2_lab/12_weft_qec/BRIEF.md))
- **Governance Stage:** **`AUDIT 2` (`VAL_DEV` Confirmatory Replication)** (following Fable **`AUDIT 1 GO`** in `45b1ba3`)
- **Pre-Registered Execution Provenance (`T12-S14`):**
  - **Launch Checkout / Tree:** `git_commit = a768785b785e2129f08aa9f115988051ecc0b948`, **`git_track12_dirty = false`** (Track 12 tree clean at frozen `f03307e` scripts/splits).
  - **Immutable Lock (`11/11 OK`):** `splits/LOCK_SHA256.txt` SHA256 `6852431ff47ccba431c3500e94e1d8f250dd4345d9b31d802201a746de67ebba` (identical pre- and post-run; `lock_sha256_verified = True`).
  - **Raw One-Shot `VAL_DEV` Commit (`origin/main`, Pre-Analysis):** `55fd2ac0ee387b09a1eae7dc2685dc6c4dd2400e`
  - **Artifacts & SHA256s:**
    - `workspaces/tier2_lab/12_weft_qec/results/val_dev_audit2_results.json` (`102K`, SHA256 `2a632ca96ba20fc10d9a1dee42f77c81a67e2c89ce4340c46ac51578c0c96c7c`)
    - `workspaces/tier2_lab/12_weft_qec/results/val_dev_audit2_sidecar.json` (`5.8M`, SHA256 `74ca1d64aa115b07a87070fd2079a9b8665c9c865f70d01e8886dd735baf555e`)
  - **Run Coverage & Non-Crash Scope (`T12-S14`):** Single uninterrupted one-shot run (`1046.3s`, exit `0`, zero crash re-runs, zero `NaN`/`allow_nan=False` aborts, `80/80` `_cd_index.json` byte sizes verified, `geometry_verified = True` on all `16` runs). *Disclosure:* Pass-3 `test_val_dev_branch_e2e.py` exercised `DEV` stand-ins + a 4-shot synthetic loader dir; this one-shot `VAL_DEV` execution was the first live Zenodo HTTP Range fetch and full-size (`50,000`-shot) `VAL_DEV` loader run.
- **Sealed Vault Status:** **`VAULT_FINAL` (`r170, r190, r210, r230, r250`), `72Q`, Sycamore `6804040`, and `obs_flips_{predicted,actual}.b8` remain 100% SEALED** (`scratch/tier2_lab/12_weft_qec/willow_val_dev/` contains exclusively the `80` `r90..r150` `d7`/`d5` files).

---

## 1. Pre-Registered Hypothesis Scorecard (`VAL_DEV` `r90..r150`, Bind Rule `overall_go = H1 ∧ H2 ∧ H3 ∧ H4`)

> **Headline Verdict:** **`overall_go = False`** (`H1 = True`, **`H2 = False` [NOT CONFIRMED]**, `H3 = True`, `H4 = True`). Per [`splits/VAL_DEV_PREREG.md`](../workspaces/tier2_lab/12_weft_qec/splits/VAL_DEV_PREREG.md) §4, `H2` is explicitly reported as **not confirmed** (`d7` `Class I` Pearson `weft_within_geom_r` & `weft_si_residual_r` fell below `0.90` in `r90`, `r130`, and `r150`), while `H1`, `H3`, and `H4` passed the pre-registered bounds on held-out `VAL_DEV` with zero post-hoc re-tuning. Exact passing margins (`T12-S16`): Order-3 controls gave `1` Bonferroni hit in each patch (maximum allowed `1`, against `0.19` expected total under exact calibration, Poisson $P(\ge 2) \approx 0.016$, both in `Z/r150`, body `5.6%` & `5.2%` > `3.84`, pooled `q999` `11.6` & `10.4` vs `10.8`); `stab 26` passed at `6/8` (`X/r90` `G2 = 12.6` vs `10.7`, `A4` significant in `4/8`); Order-4 control means sit at `1.00–1.48` (`1.48` and `1.31` on `r90`).

| Hypothesis | Pre-Registered Scope & Bound | `VAL_DEV` (`r90, r110, r130, r150`) Result | Verdict |
|---|---|---|---|
| **`H1` (O3 Null Calibration + O4 Inflation Bound)** | `d7_o3` & `d5_o3`: `<= 1` Bonf hit / 8 runs; clean mean `<= 1.25` (avg) & `<= 1.40` (max run). `d7_o4` inflation bound: `excess/W <= 0.040`, `max |mean w4_hat| <= 1.5e-5`. | **`d7_o3`:** `8/8` clean (`avg=1.0067, max=1.2157, bonf=1/1600` in `Z/r150`). **`d5_o3`:** `8/8` clean (`avg=0.9621, max=1.1456, bonf=1/1600` in `Z/r150`). **`d7_o4` inflation bound:** `avg=1.1842, mean_W=28.5, per-run 1.00–1.48, excess/W=0.006461, max |w4_hat|=2.39e-6, bonf=1/800` (`G2=19.296 < 20`). | **`PASS` (`True`)** |
| **`H2` (Within-Geom & SI-Residual Cross-Basis `r`)** | ALL 4 rounds x BOTH patches: `Class I` `within_geom_r >= 0.90` & `si_resid_r >= 0.90`; `Class II` `within_geom_r >= 0.70`. | **`d5` sub-result:** `16/16` (`Class I` `0.917–0.998`; `Class II` `0.787–0.930`). **`d7 Class II` sub-result:** `8/8` (`0.778–0.947`). **`d7 Class I`:** **`3` rounds (`4` family-round pairs) failed Pearson `0.90` cutoff** (`B1_ClassI` `r90: 0.701/0.665`, `r130: 0.690/0.672`, `r150: 0.472/0.416`; `B2_ClassI` `r90: 0.806/0.792`); `H2` is not confirmed and withdrawn from the `VAULT_FINAL` confirmatory family. | **`FAIL` (`False` — NOT CONFIRMED)** |
| **`H3` ($R_{4/3}$ Separation on `r90`)** | `X/r90` & `Z/r90` (`B=200` bootstrap): `D1 > 0.55`, `B2_quads < 0.45`, `diff_CI_lo > 0.20`. | **`X/r90`:** `D1 = 0.7645` (`boot_mean = 0.7608`, `CI [0.7338, 0.7749]`) vs `B2 = 0.2504` (`boot_mean = 0.2480`, `[0.2247, 0.2738]`), `diff = +0.5140` (`[0.4825, 0.5406]`). **`Z/r90`:** `D1 = 0.7695` (`boot_mean = 0.7678`, `[0.7393, 0.7723]`) vs `B2 = 0.2484` (`boot_mean = 0.2487`, `[0.2187, 0.2808]`), `diff = +0.5212` (`[0.4856, 0.5517]`). | **`PASS` (`True`)** |
| **`H4` (Frozen `DEV r50` Top-10 `Class II` & Hotspots)** | Top-10 `Class II` `>= 8/10` same-sign & `>= 5/10` Bonf sig on all `8` `d7` runs; stabs `0` & `26` `A1_sig_48` `>= 75%` (`6/8`). | **Top-10 `Class II`:** **`10/10` same-sign AND `10/10` Bonf sig on ALL `8/8` runs** (`0` failures). **Hotspots:** `stab 0 (0,8)` `8/8` (`1.00`) `A1_sig_48` (`8/8` `A4_sig_48`, `A1_z=+7.07..+14.23`); `stab 26 (6,12)` **`6/8` (`0.75`)** `A1_sig_48` (`X/r90` `G2=12.6` vs `10.7`, `A4_sig_48` `4/8`). | **`PASS` (`True`)** |

---

## 2. Burst Anatomy, Clean-Regime Disclosure & Order-3 Baselines (`T12-S14`)

- **Burst Anatomy Across All `16` `VAL_DEV` Runs:** Every `VAL_DEV` run showed `frac_gt_2x_med = 0.00000` (`CLEAN_OR_MILD`, zero `BURST_ACTIVE` runs; `mean_rate = 0.0708–0.0830`, `max_rate = 0.1026–0.1241`, `quartile_drift_ratio = 1.0031–1.0394`). Because no run reached the burst threshold (`frac_gt_2x_med >= 0.005`), the `BURST_ACTIVE` branch of `H1` was not triggered on `VAL_DEV` (and no pooled-burst `q999` clause needed evaluation); the reason no burst occurred is not established from the artifacts.
- **Order-3 Stratified Controls (`C_distant_ctrl`, `200` motifs/run, `8` runs/patch):**
  - `d7` (`crit3 = 16.850`): **`strat_1s_w0`** `mean_g2 = 0.8262–1.2157`, **`1/1600`** total Bonferroni hit (`Z/r150 max_g2=16.973`); **`pooled_dmw_w0`** `mean_g2 = 0.8523–1.2202`, `0/1600` Bonf hits; **`strat_dmw_w0`** (fine stratification Neyman–Scott inflation) `mean_g2 = 1.5136–2.0766`, **`3/1600`** Bonf hits (all in `X/r90`).
  - `d5` (`crit3 = 15.579`): **`strat_1s_w0`** `mean_g2 = 0.8037–1.1456`, **`1/1600`** Bonf hit (`Z/r150 max_g2=18.252`); **`pooled_dmw_w0`** `0.7894–1.1425`, `1` hit; **`strat_dmw_w0`** `1.1231–1.4565`, `1` hit.

### Order-3 Cross-Basis (`X` vs `Z`) Correlations — Full Side-by-Side Table (`T12-S9` & `T12-S14`, Including `naive_k3_pearson_r`)

| Patch / Round | Family | `weft_within_geom_r` | `weft_si_residual_r` | `weft_raw_pearson_r` | `weft_spearman_rho` | `dmw_pearson_r` | `pooled_dmw_pearson_r` | `naive_k3_pearson_r` |
|---|---|---|---|---|---|---|---|---|
| `d7 / r90` | `B1_ClassI` (**FAIL**) | **`0.7007`** | **`0.6652`** | `0.7007` | `0.9317` | `0.7076` | `0.6998` | `0.7111` |
| `d7 / r90` | `B2_ClassI` (**FAIL**) | **`0.8063`** | **`0.7922`** | `0.8268` | `0.9514` | `0.8262` | `0.8236` | `0.8009` |
| `d7 / r90` | `B1_ClassII` | `0.8841` | — | `0.8951` | `0.8449` | `0.8945` | `0.8953` | `0.7402` |
| `d7 / r90` | `B2_ClassII` | `0.9186` | — | `0.9199` | `0.8674` | `0.9235` | `0.8636` | `0.7961` |
| `d7 / r110` | `B1_ClassI` / `B2_ClassI` | `0.9939` / `0.9912` | `0.9929` / `0.9899` | `0.9938` / `0.9919` | `0.9762` / `0.9746` | `0.9939` / `0.9921` | `0.9938` / `0.9918` | `0.9911` / `0.9889` |
| `d7 / r110` | `B1_ClassII` / `B2_ClassII` | `0.9111` / `0.9396` | — | `0.9213` / `0.9402` | `0.8750` / `0.8770` | `0.9194` / `0.9378` | `0.9216` / `0.9394` | `0.9530` / `0.9406` |
| `d7 / r130` | `B1_ClassI` (**FAIL**) | **`0.6904`** | **`0.6721`** | `0.6881` | `0.9589` | `0.7267` | `0.6848` | `0.7130` |
| `d7 / r130` | `B2_ClassI` | `0.9368` | `0.9325` | `0.9423` | `0.9600` | `0.9455` | `0.9296` | `0.9643` |
| `d7 / r130` | `B1_ClassII` / `B2_ClassII` | `0.8819` / `0.9474` | — | `0.8981` / `0.9478` | `0.8633` / `0.8918` | `0.8968` / `0.9481` | `0.8971` / `0.9406` | `0.7420` / `0.9244` |
| `d7 / r150` | `B1_ClassI` (**FAIL**) | **`0.4723`** | **`0.4160`** | `0.4726` | `0.8386` | `0.5869` | `0.4668` | `0.4231` |
| `d7 / r150` | `B2_ClassI` / `B1_II` / `B2_II` | `0.9109` / `0.9426` / `0.7776` | `0.9031` / — / — | `0.9194` / `0.9496` / `0.7804` | `0.9300` / `0.9030` / `0.8747` | `0.9321` / `0.9465` / `0.8352` | `0.8850` / `0.9479` / `0.6502` | `0.9177` / `0.7912` / `0.7362` |
| `d5 / r90..r150` | `B1_ClassI` (min–max) | `0.9248–0.9980` | `0.9171–0.9976` | `0.9260–0.9980` | `0.9701–0.9920` | `0.9261–0.9983` | `0.9264–0.9979` | `0.9375–0.9968` |
| `d5 / r90..r150` | `B2_ClassI` (min–max) | `0.9772–0.9963` | `0.9750–0.9950` | `0.9815–0.9963` | `0.9063–0.9875` | `0.9816–0.9962` | `0.9813–0.9962` | `0.9731–0.9951` |
| `d5 / r90..r150` | `B1_ClassII` (min–max) | `0.7874–0.9246` | — | `0.8102–0.9320` | `0.8075–0.9159` | `0.8083–0.9318` | `0.8081–0.9310` | `0.7852–0.9724` |
| `d5 / r90..r150` | `B2_ClassII` (min–max) | `0.8219–0.9295` | — | `0.8224–0.9290` | `0.7548–0.8885` | `0.8204–0.9292` | `0.8208–0.9266` | `0.9086–0.9531` |

- **`H2` Acquisition-to-Acquisition Instability Anatomy (`AUDIT 2` Fable `E33` — `H2` Permanently Closed as Not Confirmed):** The instability is in the hardware data across separate acquisitions, not specific to `X`-vs-`Z` or to WEFT: all baselines (`naive_k3_pearson_r` = `0.7111, 0.7130, 0.4231` on `d7 B1 Class I`, plus pooled and stratified Wald) fail identically alongside WEFT. Same-basis `d7 B1 Class I` pairs across acquisitions fail as severely as cross-basis pairs (`X/r110 vs X/r130 = 0.60`, `Z/r130 vs Z/r150 = 0.56`, `X/r90 vs all others = 0.33–0.75`). In `r130`, one motif (`486 = [[13,0],[14,0],[20,0]]`, `0.0303` in `X` vs `0.0063` in the other 7 runs) drives the drop (without it `r = 0.986`); in `r150`, the cluster on stabs `[28,34,35,38]` is `4x` larger in `Z` (without the 25 motifs touching those stabs `r = 0.983`). By contrast, `r90` shows broad disagreement (`30/120` motifs differ between `X` and `Z` by `> 5 SE`, not attributable to `stab 14` — dropping `stab 14` leaves `r = 0.701`, and dropping top 5 differences reaches `0.85`). The cause of these acquisition-to-acquisition weight shifts is unknown. Descriptive Spearman `weft_spearman_rho` sits in the table above (`0.8386–0.9589`), alongside `d5` (`16/16`) and `d7 Class II` (`8/8`) sub-results.

---

## 3. Order-4 Per-Run Controls (`mean G2` & `mean_w4_hat`), `G2 >= 20` Threshold Filtering & `R43` (`T12-S14`)

| Run (`d7`) | `W` | `D4` Ctrl `mean G2` | `D4` Ctrl `mean_w4_hat` | `D4` Bonf (`G2>=20`) | `D1` Bonf (`G2>=20`) | `D2_fwd_XZ` Bonf (`G2>=20`) | `D2_fwd_ZX` Bonf (`G2>=20`) | `D2_mixed_SI>0` (`G2>=20`) | `D2_mixed_SI=0` Bonf (`G2>=20`) |
|---|---|---|---|---|---|---|---|---|---|
| `X/r90` | `21` | `1.4764` | `+2.39e-06` | `0` (`0`) | `25/25` (`25`) | `12/25` (`11`) | `13/25` (`11`) | `25/25` (`25`) | `40/75` (**`28`**) |
| `Z/r90` | `21` | `1.3097` | `+1.89e-06` | `1` (`0`, `19.296`) | `25/25` (`25`) | `10/25` (`8`) | `13/25` (`11`) | `25/25` (`25`) | `44/75` (**`34`**) |
| `X/r110` | `26` | `1.2318` | `-2.00e-07` | `0` (`0`) | `25/25` (`25`) | `13/25` (`11`) | `13/25` (`12`) | `25/25` (`25`) | `47/75` (**`41`**) |
| `Z/r110` | `26` | `1.1622` | `+1.49e-06` | `0` (`0`) | `25/25` (`25`) | `11/25` (`10`) | `12/25` (`11`) | `25/25` (`25`) | `40/75` (**`37`**) |
| `X/r130` | `31` | `0.9983` | `+5.30e-07` | `0` (`0`) | `25/25` (`25`) | `12/25` (`12`) | `14/25` (`12`) | `25/25` (`25`) | `55/75` (**`42`**) |
| `Z/r130` | `31` | `0.9976` | `+8.50e-07` | `0` (`0`) | `25/25` (`25`) | `14/25` (`12`) | `14/25` (`11`) | `25/25` (`25`) | `50/75` (**`38`**) |
| `X/r150` | `36` | `1.2626` | `+6.60e-07` | `0` (`0`) | `25/25` (`25`) | `17/25` (`15`) | `16/25` (`12`) | `25/25` (`25`) | `55/75` (**`44`**) |
| `Z/r150` | `36` | `1.0346` | `-7.30e-07` | `0` (`0`) | `25/25` (`25`) | `14/25` (`12`) | `14/25` (`13`) | `25/25` (`25`) | `55/75` (**`42`**) |

- **Order-4 Inflation Summary (`T12-S16`):** Per-run `D4` control means span `1.00–1.48` (`1.4764` on `X/r90`, `1.3097` on `Z/r90`; overall `avg_mean_g2 = 1.1842`, `mean_W = 28.5`, `excess_mean_g2_per_window = 0.006461 <= 0.040`, `max |mean w4_hat| = 2.39e-6 <= 1.5e-5`). The fall in `excess/W` (`0.025` on `DEV` to `0.0065` here) is **not** evidence of improvement: the bound divides by `W`, which doubled relative to `DEV`'s `13.5`. Keeping `G2 < 20` out of headlines (`T12-S14`), `D4` has **`0/800`** hits with `G2 >= 20` (the single `Z/r90 D4` Bonferroni hit is `19.296`), while `D1` (`25/25`), `D2_mixed_SI>0` (`25/25`), `D2_fwd` (`8–15/25`), and `D2_mixed_SI=0` (`28–44/75`) remain strongly present above `G2 >= 20`.
- **Note on Prior-Art Citation (`T12-S14`):** The Pass-2 prior-art reference to Wagner et al. Fourier/Walsh syndrome-moment estimation remains unverified inference pending direct paper inspection.
- **Descriptive `decoder_prior_characterization_vs_RL_DEM` (`Class I` Top-10):** `10/10` same-sign (`10/10` Bonf) on `X/r90..X/r150`, vs `4/10` same-sign (`9–10/10` Bonf) on `Z/r90..Z/r150` (replicating the `DEV` `RL_DEM` Z-basis prior asymmetry while hardware `Class II` top-10 replicates `10/10` on all 8 runs).

---

## 4. Copy-Paste Prompt for Claude Fable (`AUDIT 2` Verification)

```text
Perform AUDIT 2 (read-only VAL_DEV replication verification) on Track 12 (`WEFT-QEC` v0.5, raw VAL_DEV commit `55fd2ac0ee387b09a1eae7dc2685dc6c4dd2400e`, lock `6852431ff47ccba431c3500e94e1d8f250dd4345d9b31d802201a746de67ebba`) in `~/code/weft-hillclimb`.
Read `docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_2.md`, `AUDIT_STATE.md` (Track 12 row), `workspaces/tier2_lab/12_weft_qec/splits/VAL_DEV_PREREG.md`, and audit `results/val_dev_audit2_results.json` + `results/val_dev_audit2_sidecar.json` without modifying any locked file.
Verify: (1) `11/11` `LOCK_SHA256.txt` unchanged, `git_track12_dirty == False`, `80/80` file-size verification, and `H1`–`H4` recomputed from `val_dev_audit2_sidecar.json` match the committed JSON and handoff (`overall_go=False`: `H1=True`, `H2=False` [NOT CONFIRMED], `H3=True`, `H4=True`), (2) full compliance with `T12-S14`, and (3) `VAULT_FINAL` (`r170..r250`), `72Q`, `6804040`, and `obs_flips_*` remain 100% sealed.
Rule on downstream options cleanly given `H1,H3,H4=PASS` vs `H2=FAIL` (partial scope / amended hypothesis vs `NO-GO` for `VAULT_FINAL` unless pre-registered amendment passes `AUDIT 3` pre-unseal).
```

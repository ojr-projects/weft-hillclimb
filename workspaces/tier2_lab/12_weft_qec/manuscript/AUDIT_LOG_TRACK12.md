# Track 12 (`12_weft_qec`, `WEFT-QEC`) Verbatim Audit Log

> Extracted verbatim from `weft-hillclimb/docs/audit/AUDIT_LOG.md` at commit `a92e7de` for standalone Track 12 Mode C promotion & `Extended Data Fig. 1` provenance parsing.

---

## Track 12 (`12_weft_qec`) — `AUDIT 1`, Pass 1 — 2026-12-08 — Verdict: **NO-GO on unsealing `VAL_DEV` for `AUDIT 2`** (narrow; gating `T12-S1`..`T12-S5`). `DEV` freeze verified.

- **Audited:** frozen `1cd19ba5` (`v0.4`). `git diff 1cd19ba HEAD` on the track touches only `LAB_NOTEBOOK.md` and `STATUS.md`. Handoff: `HANDOFF_12_WEFT_QEC_AUDIT_1.md`. Prior steers: none (first pass). Waivers in `AUDIT_STATE.md`: none (the board has no Track 12 row).
- **Read-only.** No pipeline file was edited and no committed script's `main()` was run (each overwrites its JSON). One auditor script lived outside the repo, ran with `PYTHONDONTWRITEBYTECODE=1`, imported the committed functions unchanged, and wrote nothing into the repo.
- **No sealed content was opened.** The auditor script read `d7_at_q6_7/{X,Z}/r50` from the `DEV` cache (detection events, both DEMs, `circuit_ideal.stim`) and drew samples from those DEMs.

### Summary

The engine is correct and calibrated where it was tested, the handoff numbers match the JSONs, and the vault is sealed. The case for unsealing fails on four points:

1. **The tests that carry the hardware claims are not the tests that were gated.** Every Class II, Order-4, hotspot and `R_{4/3}` number, and `H1`–`H3`, uses the unstratified 1-sample tests. No gate covers them, and they inflate under bursts that the stratified `dd` test survives (`T12-S1`).
2. **The real-Willow burst stress test cannot fail.** In the builder's own JSON the unstratified `dd` test also scores `0/200` on the burst-injected data (`T12-S2`).
3. **The "SOTA" baseline is a wrong standard error, not a competing method.** The delta-method Wald test already in `weft_qec_core.py` is as calibrated as `dd-XOR2` and finds the same hits (`T12-S3`).
4. **`H1`–`H4` live in a handoff, not a locked file, and `H1` passes under substantial miscalibration** (`T12-S4`).

### Auditor Checks Run (All Read-Only)

| ID | What | Result |
|---|---|---|
| E1 | SHA256 of the 2 split files, 8 scripts and 4 JSONs | All 14 match the handoff; `LOCK_SHA256.txt` matches |
| E2 | Seal inspection | `scratch/tier2_lab/12_weft_qec/` holds 42 files: `r50`/`r70` of `d7_at_q6_7` and `d5_at_q4_7` only, no `obs_flips_*`. No sealed token in `results/*.json`, nor in any script other than `vault_guard.py`. `_cd_index.json` holds archive entry names and sizes only |
| E3 | Algebra by hand | `Σ_a H[a,s] log c_a = +2^n w_s` holds for `n = 3, 4`. Marginalising an XOR-DEM onto a detector subset sums the weights of every mechanism containing the subset, so `w_123^eff = w_123 + w_1234` exactly and `exact_dem_weights` is right. A mixture `(1-ε)P + ε(P ⊕ iid flips q)` gives `w_1234 = εq^4`, `w_123^eff = εq^3` to first order in `ε`. `boundary_eps` shifts each stratum's `w_123` by `eps/N_s`; at `eps = 0.25` the A-minus-B bias is about `1.5e-4 × (strata/60)`, below one SE on Willow |
| E4 | True-null panel at Willow geometry: 50k RL-DEM shots against an independent 100k RL-DEM sample, committed table builder and default config, 3 seeds, all 1,236 motifs | `dd-XOR2` stratified: 0 hits in each seed, mean `G2` 0.95 / 1.05 / 1.05, fraction above 3.84 of 0.045 / 0.056 / 0.056. 1-sample `XOR2` on the 996 motifs with `w_RL = 0`: 0 hits, mean 0.99 / 1.05 / 1.06. `dd-XOR3` on 275 quads (one seed): 0 hits, mean 1.02. 1-sample `XOR3` on 225 exact-null quads (one seed): mean 0.82, 3/225 above 3.84 |
| E5 | Same panel, two Wald tests on the same plug-in `w_123` | Delta-method SE (returned by `xor_dem_w123_plugin`): 0 hits, mean 0.93 / 1.04 / 1.01. Builder's `baseline_plugin_pijk_marginal_wald_dd`: 101 / 111 / 113 hits of 1,236, 37–40% above 3.84 |
| E6 | Bursts of the `v0.4` shape (`0.45·0.92^k`, 20 rounds, all stabilizers) injected into the null sample of E4 | See `T12-S1`, `T12-S2` |
| E7 | Real `d7/X/r50`, the 200 distant controls, full distribution | `dd` vs RL: mean 1.00, 9/200 above 3.84, max 7.05. 1-sample: mean 1.01, 11/200, max 9.09. `dd` vs SI1000: mean 1.15, 12/200, 5/200 above 6.63, max 13.87 |
| E8 | Real `d7/X/r50`, delta-method Wald against `dd-XOR2` | Hits vs RL: `B1` 113 vs 112, `B2` 95 vs 98, `A1` 4 vs 4; `r(z)` 0.993–0.999 |
| E9 | Cross-basis `r` on `d7`, with baselines | Reproduces the JSON to 4 d.p. (0.9892, 0.8575, 0.9789, 0.9072). Class I: `r(SI_X, SI_Z) = 1.000`, `r(HW, SI) = 0.46` and 0.43, `r` of residuals after regressing on SI 0.986 and 0.974. Within geometry class (distance signature × stabilizer type × round): 0.989, 0.844, 0.976, 0.908 |
| E10 | `data_leak_only` overlay of `v0.4` Part 4 re-run with the builder's constants, changing only `q_d` | See `T12-S6` |
| E11 | Handoff ledger against the four JSONs, field by field | Matches, except the items in `T12-S2`, `T12-S7` and `T12-S10` |

### What the `DEV` freeze supports

- **The mathematics.** The Order-3 and Order-4 Walsh–Hadamard inversions, the Schur-complement score and the profile LRT are right (E3), and on a true null at real geometry the `dd` tests and the 1-sample `XOR2` test follow `χ²₁` (E4). The real distant controls agree (E7).
- **Stratification does what Gate 2 says, at the Willow config.** With 2% and 5% of shots carrying a chip-wide burst, unstratified `dd` gives 62 and 547 false hits of 1,236 and stratified `dd` gives 0 (mean `G2` 0.96 and 1.01).
- **Class II structure is in the hardware.** Triples and quads with `w_SI = w_RL = 0` carry `w ≈ 3e-4–1.7e-3` at `G2` up to 258, consistent across `X/Z` and `r50/r70`, and the cross-basis correlation survives conditioning on geometry (E9). The `DEV` data have no bursts, so `T12-S1` does not undo this on `DEV`.

### Steers

**[T12-S1] [BLOCKING] — Protect and gate the 1-sample tests before they are run on unseen data.**
- `xor2_g2_1sample_batch` and `xor3_g2_1sample_batch` are called on `un_hw[:, 0, :]`: all shots and all 11 windows pooled, no strata. They produce every Class I/II hit count, all Order-4 hit counts, the hotspot `Z` values, `R_{4/3}`, and the cross-basis `r`. `H1` (in part), `H2` and `H3` are stated on them.
- None of the six gates calls either function. Gates 1–4 test `dd_xor2_stratified_batch` only.
- E6, 1-sample `XOR2` on exact-null motifs after bursts in the sample:

| Burst shots | Unstratified `dd` hits /1236 | Stratified `dd` hits /1236 | 1-sample hits, 996 exact-null motifs | 1-sample, 200 distant controls |
|---|---|---|---|---|
| 0.5% (the `v0.4` level) | 0 | 0 | 1 | 1 hit; mean `G2` 2.37; 39/200 above 3.84 |
| 2% | 62 | 0 | 121 | 90 hits |
| 5% | 547 | 0 | 679 | 195 hits |

- Handoff §3.1 defers native bursts to `VAL_DEV`. The test that would meet them there is the unprotected one.
- Required: (a) a stratified 1-sample test on the same `(time_block × remote activity)` strata (per-stratum nuisance, `H0: w = 0` in every stratum), for Order 3 and Order 4; (b) a committed gate at Willow geometry in which the pooled 1-sample test fails and the stratified one holds, with the tail checked at Bonferroni depth; (c) the `DEV` Class II and Order-4 tables regenerated with it. I expect (c) to change little.
- A burst confined to the neighbourhood of a motif is invisible to strata built from stabilizers at distance ≥ 4, and to a witness chosen as the farthest stabilizer. State that limit; do not claim immunity to it.

**[T12-S2] [BLOCKING] — Replace the `v0.4` burst stress test with one in which the naive estimator fails.**
- `v04_willow_audit_polish.json` has `ctrl_hits_unstrat_dd = 0` (max 13.31) and `ctrl_hits_k_ijk = 0` on the burst-injected data. The handoff reports `strat_dd = 0/200` and omits both. With 250 shots the burst contributes about `4e-5` to `w_123`, near one SE.
- The `8/200` for `wald_pijk` is not a burst effect. The same baseline gives `12/200` and `13/200` on the clean data (`v0.2`, `v0.3`).
- "`1.46x` SE underestimation" is in the handoff and notebook and in no script or JSON.
- The five "burst decoys" given to `quad_mix2_barrier_dd` have unstratified `G2` of 9.9–13.3, below the 16.85 threshold, so they are not false positives; one of them scores `dLL = +8.48`, which the Gate 4 rule (`dLL > 0`) counts as a true 3-body pass. Gate 4 never ran the barrier on a null triple.
- Required: raise the burst level until unstratified `dd` and the pooled 1-sample test fail on the controls (2% suffices, E6), report unstratified and stratified side by side, and either generate `1.46x` or delete it. Report the barrier's pass rate on null triples.

**[T12-S3] [BLOCKING] — Add the fair baseline; stop calling the current one SOTA.**
- `baseline_plugin_pijk_marginal_wald_dd` takes the same plug-in `w_123` as Dual-WEFT and divides by `sqrt(p_i p_j p_k (1/N_A + 1/N_B))`. On a true null it rejects 37–40% of tests at a nominal 5% (E5). Gate 3, and the `12/200`, `13/200`, `9/200` and `8/200` contrasts, measure that formula.
- The delta-method SE is already computed by `xor_dem_w123_plugin` and discarded. Used as a Wald test it is calibrated on the null panel and reproduces the `dd-XOR2` hit sets on Willow (E5, E8).
- Required: add delta-method Wald (2-sample and 1-sample) to Gates 1, 3 and 4 and to every Willow table. Claim an advantage for the profile LRT only where the gate shows one; the rare-event regime of Gate 3 (`p = 0.005`) is the place it might exist and it is untested.
- `LAB_NOTEBOOK.md` Entry 001 calls the Walsh–Hadamard log-ratio a "core mathematical discovery". From memory, and therefore inference: estimating Pauli/DEM hyperedge rates from Fourier moments of syndromes is the standard construction (Wagner, Kampermann, Bruß, Kliesch, 2022–23, and the `p_ij` family). Cite it or state the difference. `PRE_EXEC_EVAL.md` was not read.

**[T12-S4] [BLOCKING] — Lock a `VAL_DEV` pre-registration and a frozen runner, and submit them, before any `VAL_DEV` I/O.**
- `H1`–`H4` are four bullets in the handoff. No committed code can run them: `vault_guard.py` rejects `r90`–`r150` and is hash-locked.
- `H1` as written cannot fail short of gross breakage. At `crit ≈ 17` the expected count under the null is 0.008 per 200; with every statistic inflated 1.5× it is still about 0.2. Replace it with a distributional rule on the controls (mean `G2`, count above 3.84 inside a stated binomial band, maximum), for each test used.
- Freeze, as hashed files written from `DEV`: the motif and quad lists; the Class I/II and `SI_gt0`/`SI_eq0` labels; the `X/r50` top-10 list for `H4`; the covered `B2_df` list for `H3`.
- Freeze one test configuration (activity edges, time blocks, `min_stratum_n`, `boundary_eps`, `refine_top_k`, `N_sim`, seeds) and run the gates at that configuration. Gate 2 passes at 20 bins, `min_stratum_n = 500`, `eps = 0.1`; Willow is run at 4 × 15 strata, 25, `1e-4`. E4 and E6 show the Willow configuration is calibrated when A and B share a DEM. Against SI1000, where the two activity distributions differ, one control's `G2` moves from 15.09 to 11.67 as `eps` goes from `1e-4` to 0.25, with the threshold at 16.85.
- Fix `N_sim` or replace the simulated sample by exact DEM marginals. `B1` hits vs RL on the same hardware data are 118 (`v0.2`), 108 (`v0.4`) and 112 (E8) across three simulation seeds.
- `R_{4/3}`: one definition for both families, no choice of the enclosing quad by largest `|w_1234|`, a shot-bootstrap interval, and the unit of replication stated (the 10 covered triples sit on 7 data qubits).
- `H4` compares hardware with `RL_DEM`. The RL DEM's 3-body weights are identical at `r50` and `r70` (`rl_dem_pearson_r = 1.0`), so `10/10` across runs partly replicates one prior's misfit (`T12-S7`). State `H4` on Class II 1-sample quantities, or say what it tests.
- State the multiplicity family, a decision map, fail-not-drop, and what the builder already knows about `VAL_DEV` (round counts, window counts). Runner mechanics as in `T11-S22`: `DEV` mode reproduces the committed JSONs, the `VAL_DEV` mode refuses without an explicit flag, no-overwrite guard, input digests recorded, burst anatomy printed before any test.

**[T12-S5] [BLOCKING] — Commit a gate for the Order-4 engine.**
- `dd_xor3_stratified_batch` and `xor3_g2_1sample_batch` appear in no gate. The calibration figures in `LAB_NOTEBOOK.md` Entry 004 (FPR 0.06 and 0.04, `SE_plugin/MC_std = 0.975`, power 1.000) come from no committed script.
- E4 found nothing wrong with `dd-XOR3`. The 1-sample `XOR3` test gave 3/225 above 3.84 against 11 expected, on one draw of overlapping quads; check whether it is conservative.
- Required: a committed null with all 14 lower-order weights nonzero, tail calibration at the `M4` Bonferroni depth, one planted-`w_1234` power case, and one oracle-fail.

**[T12-S6] [WORDING] — Withdraw the leakage-mechanism conclusion.**
- The handoff says `data_leak_only` gives `D2_fwd_XZ w4 = +1.3e-5`, "~12x below Willow", and the notebook says this proves the excess "cannot be purely independent symmetric data-qubit leakage" and "implicates correlated multi-body crosstalk".
- The result is set by one literal. By the builder's own identity `w_1234 = εq^4`, moving `q_d` from 0.25 to 0.5 multiplies it by 16. E10, same code and constants: `q_d = 0.25` gives `+1.6e-5`, 0/25 hits; `q_d = 0.5` gives `+2.1e-4`, 25/25 hits, and `+2.3e-4` on `D2_mixed_SI_eq0`, against Willow's `+1.6e-4` and `+1.4e-4`. A leaked qubit randomising its neighbours' outcomes (`q = 0.5`) is the usual modelling assumption (from memory; inference).
- `p_ld = 0.0045`, `stay = 0.45`, `q_d = 0.25`, `0.0035`, `0.50`, `0.24` have no source or fit.
- It is not a 3-level simulation. It is a 2-state flag per qubit that flips detector bits on top of SI1000 samples. A leaked qubit corrupts measurements, and a detector is the XOR of two consecutive measurements.
- `anc_leak_only` gives `A1 = 39/48`; Willow shows a handful of hotspot stabilizers. No committed comparison supports "reproduces".
- Keep the ratio identity as algebra, with its conditions: first order in `ε`, conditionally independent flips.

**[T12-S7] [WORDING] — Report hits "vs `RL_DEM`" as a description of the decoder prior.**
- 9 of the 15 top `v0.2` hits are deficits, the largest included (`delta_hat = −0.0165` at `Z = −62`): there the prior carries 3-body weight the hardware lacks.
- The orthogonal-basis check failed and is absent from the handoff ledger: 4/10 same sign on `Z/r50`, 3/10 on `Z/r70`. The RL weights correlate at 0.61 across bases where the hardware correlates at 0.99.
- Whether the RL prior was optimised on these shots is not stated anywhere I read.
- Scope: the track reads `decoding_results/*/error_model.dem`. These are decoder inputs, and scoring them is the edge of model auditing. No drift into `weft-audit` yet; keep the hardware claims on the Class II and SI1000-structural-zero results and do not headline `118/296`.

**[T12-S8] [WORDING] — "Genuine pure 3-body" overstates the `R_{4/3}` evidence.**
- `w123_pure = w123_eff − w1234` removes one fourth detector. Hyperedges through any other neighbour stay inside `w123_eff`.
- The 15 triples are the top 15 by `G2` on the data that supply the denominator; the enclosing quad is picked by largest `|w_1234|`; `D1` uses a different denominator (mean of four sub-triples).
- 3 of the 10 covered rows have `|Z_boot4| < 1.4`. Row 4 reads `w_1234 = 4.4e-5` on `X50`, `3.1e-4` on `Z50`, `1.8e-4` on `X70`.
- Say: "not explained by the tested 4-detector term". Drop "~76% genuine pure 3-body".

**[T12-S9] [WORDING] — Cross-basis correlation is a device property, not an estimator advantage.**
- The JSON holds the naive `κ_ijk` correlations beside the WEFT ones and the handoff omits them. Class I `B1`: 0.984 vs 0.989. Class II `B1`: 0.887 vs 0.858, the baseline higher.
- E9 clears the concern that Class I's `r` is circuit geometry: within-class `r` is 0.989 and `r(HW, SI)` is 0.46. Report those two numbers; they make the claim stronger than the raw `r`.

**[T12-S10] [WORDING] — Record-keeping.**
- Gate 5 and the ternary `2×3^3` engine are used on no real data; Willow detection events are binary. Do not list Gate 5 as support for a `DEV` result.
- Gates pass on "FWER ≤ 0.08 or binomial `p` ≥ 0.05" over 50 replicates; 4/50 has a 95% upper bound near 0.19. Quote the pooled `q999`/`q9999`, which is the stronger evidence.
- `SPLIT_PROTOCOL.md` says it was locked before any hardware byte was read. The lock and the first real-data JSON entered git in one commit (`157fdde`), so the order cannot be verified.
- `SEALED_TOKENS` has `obs_flips_predicted` and not `obs_flips_actual`. Neither file is on disk. Add the token when the guard is next re-locked.
- The four internal-review figures (`68.5449/68.5449`, `52.435521`, and so on) cannot be regenerated from the repo.
- Add a Track 12 row to `AUDIT_STATE.md`.

### Go/No-Go

**NO-GO on unsealing `VAL_DEV`.** The path is narrow: `T12-S1`–`T12-S5`, all runnable on `DEV` and synthetic data. `VAL_DEV`, `VAULT_FINAL`, `72Q`, `6804040` and `obs_flips_*` stay sealed.

### Scope

**Read in full:** `HANDOFF_12_WEFT_QEC_AUDIT_1.md`; `splits/SPLIT_PROTOCOL.md`; `splits/LOCK_SHA256.txt`; `LAB_NOTEBOOK.md`; `STATUS.md`; `scripts/weft_qec_core.py`, `willow_io.py`, `vault_guard.py`, `v01_qec_oracle_gate.py`, `v02_willow_dev_probe.py`, `v03_willow_hyperedge_tomography.py`, `v04_willow_audit_polish.py`.

**Read in part:** the four `results/*.json` (every field the ledger cites, by script; the per-motif arrays of `v0.2` Part 3/4 and `v0.3` Part 3/4 in full, `data_to_stabs` not); `AUDIT_STATE.md` (searched for Track 12 and waivers); the first lines of one `DEV` `metadata.json` and one `error_model.dem`.

**Not read:** `BRIEF.md`; `PRE_EXEC_EVAL.md`; `IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`; `scripts/bitplane_popcnt.c` (digest only; the Willow path does not call it); `AGENTS.md` §2.1 and §3 (a search did not locate them); `docs/META_PLAN.md` and `docs/DEV_INSIGHTS.md` (not re-read this pass); internal reviews `69619c71`, `36b1348c`, `9a9ec99a`, `954b0f2a`; the `d5_at_q4_7` and `r70` cache files; every sealed file.

**Run:** one auditor script (E4–E10), 403 s. **Not run:** any committed `vNN` script. `v0.1` was not regenerated; its numbers were checked against its JSON only.

**Literature:** none verified. The prior-art statement in `T12-S3`, the `q = 0.5` convention in `T12-S6` and anything about how Google trained the RL prior are recalled or unknown, and marked as such.

**Scope drift:** none; boundary note in `T12-S7`. No CRISPR, no nucleosome phasing.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

## Track 12 (`12_weft_qec`) — `AUDIT 1`, Pass 2 — 2026-12-08 — Verdict: **NO-GO on running `run_val_dev_audit2.py --split val_dev` as frozen** (narrow; gating `T12-S11`, `T12-S12`). `T12-S1`–`T12-S10` are closed. `DEV` freeze and vault seal verified.

- **Audited:** frozen `54d2522` (`v0.5`). `git diff 54d2522 HEAD` on the track touches only `LAB_NOTEBOOK.md` and `STATUS.md`. Handoff: `HANDOFF_12_WEFT_QEC_AUDIT_1_PASS2.md`. Waivers in `AUDIT_STATE.md`: none for Track 12.
- **Read-only.** No pipeline file was edited. One committed script was run, `run_val_dev_audit2.py --split dev`, with `--out` pointed outside the repo and bytecode writing disabled; it wrote nothing into the repo (E14). Two auditor scripts lived outside the repo and imported committed functions unchanged (E15, E18).
- **No sealed content was opened.** I read `VAL_DEV` entry names and sizes in the cached archive index, which the pre-registration already declares as inspected. I did not execute the runner's `val_dev` branch, with or without the flag; its refusal was verified by reading and by calling `vault_guard` on path strings (E13).

### Summary

Every Pass-1 steer is closed, and closed with substance: the 1-sample tests are stratified and gated at Willow geometry, the burst test now makes the naive estimators fail, the fair baseline is in every table, and the Order-4 engine has a gate. The remaining obstacle is mechanical. The one branch of the runner that the `DEV` dry-run does not exercise would crash after `VAL_DEV` has been read and before any result is written, and the fix changes a hash-locked file. Because the lock must be reissued anyway, `T12-S12` lists the pre-registration items to settle in the same amendment.

| # | Finding | Steer |
|---|---|---|
| 1 | `--split val_dev` ends in `TypeError` at `json.dumps`: `fetch_info` is a list of `Path` objects. All 16 runs are read and evaluated first. | `S11` |
| 2 | The lock omits three imported modules that build every table; the decision map contradicts the runner and the builder's own burst numbers; the `H1` Order-4 bound is not invariant to window count; the output carries no per-motif values. | `S12` |
| 3 | Order-4 controls are inflated on hardware (mean `G2` 1.28–1.42), and distant controls keep a 20–60% body inflation under bursts while the tail holds. | `S13` |

### Verification of Pass-1 steers

| Steer | Status | Evidence |
|---|---|---|
| `T12-S1` [BLOCKING] | **Closed** | `xor2_`/`xor3_g2_1sample_stratified_batch` share strata with the `dd` tests: one common `Δ` over strata, per-stratum nuisance, Rao score for all motifs and LRT refinement for the top ones. Gate 5 at `d7/X/r50` geometry, 2% bursts, 10 seeds: pooled 1-sample FWER 1.0 (mean `G2` 7.86), stratified 0.0 (mean 1.03, `q999` 10.77); Order 4 pooled 1.0, stratified 0.1. Every `DEV` table is regenerated with the stratified tests. Local-burst limit stated in the pre-registration §4. |
| `T12-S2` [BLOCKING] | **Closed** | Real `d7/X/r50` with 2% injected bursts: control Bonferroni hits pooled 1-sample 118, unstratified `dd` 72, pooled delta-Wald 100, stratified 1-sample 0, stratified `dd` 0. At 5%: 199 / 192 / 198 / 0 / 0. `1.46x` is gone. The barrier is reported on null triples (62% score above 0) and on 5 real `B1` hits (2 of 5 pass), and is demoted to an auxiliary check; it is not used by `H1`–`H4`. |
| `T12-S3` [BLOCKING] | **Closed** | `baseline_delta_method_wald_{1sample,dd}` added to Gates 1–6 and every Willow table; the old baseline is labelled not-SOTA. Gate 1: delta-Wald and `dd-XOR2` both at FWER 0.04. Real `DEV`: LRT 70/176 and 117/240 Class II hits against pooled delta-Wald 66 and 114. Rare-event advantage re-checked in E15. |
| `T12-S4` [BLOCKING] | **Closed as written; new defects in `S11`, `S12`** | `VAL_DEV_PREREG.md`, the manifest and the runner are hash-locked (8/8). `H1` is distributional. One `CANONICAL_CONFIG` is used by gates, `DEV` and runner (`vp.ACT_EDGES` equals the canonical edges). Simulated references are replaced by exact DEM weights. `R_{4/3}` has one definition, a unique geometric enclosing quad (asserted), and a shot bootstrap. `H4` is on Class II. Runner thresholds match the pre-registration line by line. |
| `T12-S5` [BLOCKING] | **Closed** | Gate 6: null with all 14 lower-order weights nonzero, 20 reps × 275: `dd-XOR3` and stratified 1-sample both FWER 0.05, mean 1.02 and 1.01, `q999` 11.1 and 11.9. Power 0.95 and 1.00 at `w4 = 6.5e-4`, `w4_hat = 6.56e-4`. Oracle-fails: 16-cell primal 1.00, pooled under bursts 1.00. The Pass-1 worry that 1-sample `XOR3` is conservative is not borne out. |
| `T12-S6` [WORDING] | **Closed** | Mechanism conclusion withdrawn; Part 3 keeps the identity as algebra with its conditions. The handoff's "`+2.5e-4` matching Willow" is the algebra row at an arbitrary `ε = 0.004`, not an overlay result; drop the comparison. |
| `T12-S7` [WORDING] | **Closed** | `vs_RL_DEM` is logged as decoder-prior characterisation and gates nothing. `10/10` in X against `4/10` in Z is in the handoff, the JSON and the pre-registration. |
| `T12-S8` [WORDING] | **Closed** | "~76% genuine pure 3-body" replaced by "not explained by the tested 4-detector term". |
| `T12-S9` [WORDING] | **Closed** | Within-geometry and SI-residual `r` are the gated quantities; delta-Wald and naive `κ` correlations sit beside them in the JSON. The naive `κ` is still higher on Class II `B1` (0.887 vs 0.854 at `d7/r50`); print that column in the `AUDIT 2` report. |
| `T12-S10` [WORDING] | **Closed** | `obs_flips_actual` is in the guard; the ternary gate is separated from the binary Gate 5; quantiles are reported; the `157fdde` ordering is acknowledged; `AUDIT_STATE.md` has a Track 12 row. |

The handoff renumbers the wording steers (its `S7` merges log `S7` and `S8`; its `S10` is the local-burst item from log `S1`). The log numbering governs.

### Auditor checks run (all read-only)

| ID | What | Result |
|---|---|---|
| E12 | Digests at `54d2522` and on disk | `shasum -c LOCK_SHA256.txt`: 8/8 OK. All 13 handoff digests match. Every results JSON post-dates the last code edit. |
| E13 | Seal | `scratch/tier2_lab/12_weft_qec/` holds `bitplane_popcnt.so` and `willow_dev/` (42 files in all; runs `r50`/`r70` only). No `willow_val_dev/`. No sealed token in any `results/*.json`. `vault_guard` on path strings: `r90` and `val_dev` denied by default and allowed only with `allow_val_dev=True`; `r170`, `72Q`, `6804040`, `obs_flips_actual`, `obs_flips_predicted` denied in both modes. The runner raises `PermissionError` before any import-time or run-time I/O on `VAL_DEV` when the flag is absent (by reading). |
| E14 | `run_val_dev_audit2.py --split dev --out <outside repo>` | Exit 0 in 649 s. `max_abs_diff = 0.0` against `v05_willow_dev_unified.json`; `results` and the `H1`–`H4` block are identical to the committed `dev_dryrun_audit2_results.json`. `overall_go = True`. |
| E15 | Gate 3 power arm re-run with delta-Wald at pseudocounts 0, 0.05, 0.5 (200 planted, 400 null draws, one triple) | 2-sample power: LRT 0.90; delta-Wald 0.805 (`pc = 0`), 0.80 (0.05), 0.745 (0.5). 1-sample: LRT 1.00; delta-Wald 0.875–0.885, and at `pc ≤ 0.05` it rejects 33% of nulls at `G2 > 6.63`. The LRT advantage is real; against the fair 2-sample comparator it is +0.10, not +0.17. |
| E16 | `json.dumps` on the object the `val_dev` branch builds | `TypeError: Object of type PosixPath is not JSON serializable` (`S11`). |
| E17 | Archive index against the fetch list | All 80 `VAL_DEV` entry names exist; the guard accepts all 80 cache paths in unlocked mode. `r90`–`r150` give 21, 26, 31, 36 windows, as pre-registered. |
| E18 | Runner against pre-registration | `H1`–`H4` thresholds, run sets, strictness of inequalities and the hotspot rule match. `DEV` margins: `H2` minimum 0.947 against 0.90 and 0.840 against 0.70; `H3` `D1` 0.76 against 0.55, `B2` 0.24–0.28 against 0.45; `H4` 10/10 and 10/10. |

### What the freeze supports

- **Calibration of the tests that carry the claims.** At Willow geometry the stratified Order-3 1-sample test follows `χ²₁` on a clean null (mean 1.02, `q999` 10.6 over 12,360 tests) and holds its tail under 2% and 5% bursts while four pooled or unstratified tests fail in every seed. On hardware the 200 distant controls give 0 Bonferroni hits in all 8 `DEV` runs, mean `G2` 0.81–1.14.
- **Class II structure.** 70–84 of 176 `B1` and 117–153 of 240 `B2` circuit-forbidden triples are Bonferroni-significant on `d7`; the frozen top 10 replicate 10/10 in sign and significance across the four `d7` runs; within-geometry cross-basis `r` is 0.84–0.93.
- **`R_{4/3}` separation.** `D1` 0.76 against enclosing `B2_df` quads 0.24–0.28, difference interval above 0.41 in both bases, on 9 quads over 7 data qubits.

### Steers

**[T12-S11] [BLOCKING] — The `val_dev` branch of the locked runner cannot write its result.**
- `fetch_willow_val_dev_runs` returns `List[Path]`. The runner stores it as `out["fetch_info"]` and calls `json.dumps(out, indent=2)` with no `default`. The `dev` branch stores a dict of strings, so the dry-run never meets this (E16).
- Order of events on the one-shot run: all 80 files fetched, all 16 runs evaluated, bootstrap done, then `TypeError`. `H1`–`H4` verdicts are printed only after the write, so nothing is recorded. The data are unsealed, and the fix edits a file whose hash is in the lock and in the pre-registration.
- Required:
  - Fix the serialisation.
  - Exercise the `val_dev` branch end to end before resubmitting, on `DEV` data: for example a test that calls the same `main()` path with the fetch and loader pointed at the `DEV` cache, through to the written file. The dry-run parity proves only the branch it takes.
  - Write the per-run results to disk before the final assembly, or wrap the write so a late exception cannot lose the computation.
  - The no-overwrite guard tests the `--out` path. With `--out other.json` the `val_dev` branch runs again. Drop `--out` for `val_dev`, or test the canonical path regardless.
  - State the policy for a crash after unsealing: re-run permitted only at unchanged lock digests, and logged.

**[T12-S12] [BLOCKING] — Settle these in the same re-lock; none can be changed after `VAL_DEV` is read.**
- **Lock coverage.** `evaluate_split_cohort` builds every table with `v02_willow_dev_probe.build_bulk_tensor` and `build_single_dataset_tables`, and `v03_willow_hyperedge_tomography.build_single_dataset_tables_4` and `exact_dem_weights`; `v04` is imported. None of the three files is in `LOCK_SHA256.txt`. They are unchanged since `1cd19ba`, so nothing is wrong today. Add them, have the runner verify every digest in the lock at start, and record the git commit in the output.
- **Decision map against runner.** The runner sets `overall_go` to the conjunction of `H1`–`H4`. The map calls `NO-GO` only if `H1` fails without bursts or "multiple" of `H2`–`H4` fail, and is silent on one failure among `H2`–`H4` and on an `H1` failure with `BURST_ACTIVE`. State that the runner's verdict binds and that each failed hypothesis is reported as not confirmed.
- **`H1` under bursts contradicts map item 2.** Item 2 counts a burst-active run as confirmation if the stratified test "stays calibrated". The builder's own injection on real `d7/X/r50` gives stratified control mean `G2` of 1.26 at 2% and 1.61 at 5% (Gate 5: 1.20 and 1.43), against `H1` bounds of 1.25 average and 1.40 per run. A native 2% burst would fail `H1` as coded while meeting item 2 as worded. Choose one rule now: either `H1` applies unchanged and such a run is an `H1` failure, or a burst-active run is scored on Bonferroni hits and `q999` only, with the bound written down.
- **`H1` Order-4 bound and window count.** The `D4` controls have mean `G2` of 1.28 and 1.31 at 11 windows and 1.34 and 1.42 at 16, with mean `w4_hat` positive in all four runs (`+3e-6` to `+5e-6`). If that excess is a small real correlation it grows in proportion to the number of windows; `VAL_DEV` has 21–36. A linear extrapolation of four points (inference, and weak) puts the average near 1.7, above the 1.60 bound. If the excess is a sparse-stratum artefact it should shrink instead. Either state the bound in a form that does not depend on sample size (on `w4_hat`, or on `G2` per window), or keep 1.60 and record now that an Order-4 failure of `H1` will be read as a failure.
- **Per-motif output.** The output holds counts and summaries only. `AUDIT 2` cannot then check a hit count, a correlation or `R_{4/3}` without reading `VAL_DEV` again. Write `g2`, `z` and `w_hat` for every motif and quad of every run, and the bootstrap replicates for `H3`, into the result file or a hashed sidecar.
- **Geometry guard.** The manifest indexes stabilizers by sorted `xy` from `r50`. Assert, per `VAL_DEV` run and before any test, that `xy`, the stabilizer count and the bulk-round layout equal the manifest's. Check each fetched file's size against the archive index.

**[T12-S13] [WORDING] — Calibration statements that go further than the JSONs.**
- **Order 4 on hardware is not calibrated on the controls.** Mean `G2` 1.28–1.42 over four `DEV` runs, one Bonferroni hit (15.3 against 14.0); the synthetic Gate 5 clean arm gives 1.11 where the pooled test gives 0.99. Call `H1`'s Order-4 clause a bound on inflation. Order-4 hits with `G2` below about 20 (part of `D2_mixed_SI_eq0`, 26–35 of 75) are not secure at the nominal threshold; `H3` does not depend on them.
- **Bursts: the tail holds, the body does not.** "FWER 0.0" is accurate. The distant controls sit at mean 1.20–1.61 under 2–5% bursts, and the Gate 5 5% arm records `calibrated = false` for Order 3 (`q999` 13.2). The gate passes on a separate, looser rule. Report both.
- **Rare-event advantage.** Quote the 2-sample gap against delta-Wald without pseudocount (0.90 vs 0.805, E15). The 1-sample gap stands.
- **`R_{4/3}` interval.** `D1` point estimate 0.7603 with interval [0.7285, 0.7635], and 0.7582 with [0.7236, 0.7610]: the bootstrap distribution sits below the estimate in both bases. Report the bootstrap mean beside the estimate and say the percentile interval is biased low for `D1`.
- **Parity.** `--split dev` and `v05_willow_dev_unified.py` call the same function on the same manifest. Zero difference shows determinism and that the manifest survives a JSON round trip. It is not an independent reproduction.
- **Small corrections.** The activity edges are not "uniformly spanning" (steps of 0.02 to 0.20, then 0.24, 0.28, 0.35, 0.50). `load_willow_dev_run` passes `allow_val_dev=True` to the parser and the `.b8` loader; the outer `assert_dev_only` still fires, but the `DEV` loader should pass `False`. The unlock is a caller-supplied boolean, so the evidence of the seal is the absent cache directory, not the flag.

### Go/No-Go

**NO-GO on `run_val_dev_audit2.py --split val_dev --confirm-audit1-go` at runner SHA `11210bf5…`.** The statistics are ready; the runner is not. The path to GO is `T12-S11` and `T12-S12`, both small and both on `DEV`. A Pass 3 limited to the diff of the runner, the lock and the pre-registration, with the end-to-end test output, is enough. `VAL_DEV`, `VAULT_FINAL`, `72Q`, `6804040` and `obs_flips_*` stay sealed.

### Scope

**Read in full:** `HANDOFF_12_WEFT_QEC_AUDIT_1_PASS2.md`; `splits/VAL_DEV_PREREG.md`; `splits/LOCK_SHA256.txt`; `LAB_NOTEBOOK.md` Entry 007; `STATUS.md`; `scripts/vault_guard.py`, `run_val_dev_audit2.py`, `v05_willow_dev_unified.py`; `results/v05_canonical_gates.json` (all fields).

**Read in part:** `scripts/weft_qec_core.py` (`CANONICAL_CONFIG`, the two stratified 1-sample tests, both delta-Wald baselines; the rest of the 556-line diff not line by line, including the Newton fallback and line-search changes); `scripts/willow_io.py` (the full diff against `1cd19ba`, the fetch and index code); `scripts/v05_canonical_gates.py` (`_cal_summary`, Gate 3, Gate 5, pass rules of all gates; Gates 0, 1, 2, 4, 6 bodies not line by line); `v02`/`v03` table builders and `exact_dem_weights`; `results/v05_willow_dev_unified.json` and `dev_dryrun_audit2_results.json` (every summary field); `frozen_dev_manifest_v05.json` (`h3_frozen`, `h4_frozen`, family and class counts; the 1,868 motif records not individually); `AUDIT_STATE.md` (Track 12 row).

**Not read:** `BRIEF.md`; `PRE_EXEC_EVAL.md`; the ideation intake; `bitplane_popcnt.c`; `v04_willow_audit_polish.py` changes (none since Pass 1); `v01_qec_oracle_gate.py` (not re-read); internal review `1b93c28f`; every sealed file.

**Run:** `run_val_dev_audit2.py --split dev` with output outside the repo (E14); two auditor scripts (E15, and the guard and index checks of E13, E17). **Not run:** `v05_canonical_gates.py` (1,404 s; its JSON was checked field by field against the handoff, not regenerated); `v05_willow_dev_unified.py` `main()` (it rewrites the locked manifest); the `val_dev` branch in any form.

**Literature:** none verified. The handoff's prior-art sentence (Wagner et al.) repeats my Pass-1 recollection and remains inference until someone checks the papers.

**Scope drift:** none. Decoder-prior scoring is descriptive and gates nothing. No CRISPR, no nucleosome phasing.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

## Track 12 (`12_weft_qec`) — `AUDIT 1`, Pass 3 (diff audit of runner, lock, pre-registration, E2E test) — 2026-12-10 — Verdict: **`AUDIT 1 GO`** for one run of `run_val_dev_audit2.py --split val_dev --confirm-audit1-go` at runner SHA `780c6a62…`, under `VAL_DEV_PREREG.md` `e0f7d2dd…` and lock `6852431f…`; reading bound by `T12-S14`. `T12-S11`–`T12-S13` are closed.

- **Audited:** frozen `f03307e` (`v0.5`). `git diff f03307e HEAD` on the track touches only `LAB_NOTEBOOK.md` and `STATUS.md`. Against `54d2522`: `weft_qec_core.py`, `v05_canonical_gates.py` and its JSON, `vault_guard.py`, `v02`, `v03`, `v04` are byte-identical. Handoff: `HANDOFF_12_WEFT_QEC_AUDIT_1_PASS3.md`. Waivers: none.
- **Read-only.** No pipeline file was edited. One committed script was run, `run_val_dev_audit2.py --split dev`, with output, sidecar and checkpoints outside the repo (E21). `evaluate_preregistered_hypotheses` was called in memory on the committed `DEV` output (E22).
- **No sealed content was opened.** I did not execute the `val_dev` branch or the E2E test (the test writes into `results/` and invokes that branch); both were audited by reading, and the test's committed JSON was checked.

### Verification of Pass-2 steers

| Steer | Status | Evidence |
|---|---|---|
| `T12-S11` [BLOCKING] | **Closed** | `fetch_info` is now `{"mode", "run_dirs": [str(p) …]}`; every write goes through `json.dumps(..., allow_nan=False)` and `tmp → replace`. The sidecar is written and hashed before the main file. Per-run checkpoints are written as each run finishes, and a late exception dumps `part2` and the verdicts before re-raising. `--out` with `val_dev` raises `ValueError`; the no-overwrite guard tests both canonical paths. The crash policy is in the pre-registration. `test_val_dev_branch_e2e.py` drives `main(["--split", "val_dev", "--confirm-audit1-go"])` through to written files on the `DEV` cache with a fetch stub that returns real `Path` objects; its JSON records `passed: true`, 11 locked files, 40 sizes, difference 0.0. |
| `T12-S12` [BLOCKING] | **Closed** | **Lock:** 11 files, including `v02`–`v04`; `verify_all_locked_digests` requires all 11 names and checks every digest before any fetch; the commit and a dirty flag are recorded. **Decision map:** the runner's conjunction binds; each failed hypothesis is "not confirmed". **`H1` under bursts:** one rule, written down (below). **Order-4 bound:** `(avg mean G2 − 1) / mean windows ≤ 0.040` and `max |mean w4_hat| ≤ 1.5e-5`; `DEV` gives 0.0248 and `5.4e-6`. **Per-motif output:** sidecar with `g2`, `z`, `w_hat` for 1,236 + 632 motifs and 275 quads per run, and 200 bootstrap replicates per basis. **Guards:** `xy`, stabilizer count, bulk-round layout and window count asserted per run before any test; file sizes checked against the archive index at fetch and again before evaluation. |
| `T12-S13` [WORDING] | **Closed** | The pre-registration calls the Order-4 clause an inflation bound and says hits with `G2 < 20` are not secure; the tail-versus-body distinction, the 0.90 vs 0.805 power figure, the bootstrap means, the non-uniform edges and the "round-trip, not reproduction" wording are in the handoff or pre-registration. `load_willow_dev_run` passes `allow_val_dev=False`. |

### Auditor checks run (all read-only)

| ID | What | Result |
|---|---|---|
| E19 | Digests | `shasum -c LOCK_SHA256.txt`: 11/11 OK. All 17 handoff digests match disk and `f03307e`. The pre-registration's digest table agrees with the lock. |
| E20 | Seal | `scratch/tier2_lab/12_weft_qec/` holds `bitplane_popcnt.so`, `willow_dev/` (`r50`/`r70` only) and `runner_checkpoints/dev/` (14 summaries of `DEV` runs). No `willow_val_dev/`, no `val_dev_audit2_*` file. The only sealed token in `results/` is the guard's own refusal message (`willow_val_dev_r90_to_r150`) quoted in the E2E test JSON. |
| E21 | `--split dev --out <outside repo>` at `f03307e` | Exit 0 in 602 s. Lock 11/11 verified at start, 40/40 file sizes, `max_abs_diff = 0.0`. `results` and the verdict block equal the committed `dev_dryrun_audit2_results.json`; my sidecar is byte-identical to the committed one (same SHA256). `overall_go = True`. |
| E22 | `H1`–`H4` recomputed from the committed `DEV` output and sidecar | Identical to the committed verdict block. Sidecar SHA equals the one recorded in the main file. Control means, Bonferroni counts and `mean_w4_hat` recomputed from the sidecar equal the summary values in all 8 `d7` entries. |
| E23 | The `BURST_ACTIVE` branch of `H1`, which no `DEV` run reaches | With burst flags set in memory on 2 and on all 4 runs per patch, the branch executes, pools the right controls (400 and 800 tests), returns JSON-serialisable values and the same pass. With Order-4 control means scaled by 1.25 the inflation bound fails (0.0496 against 0.040), so the clause can fail. |
| E24 | Pass-2 against Pass-3 `DEV` results | 82 keys added (`emp_q999`, `n_windows`, `n_stab`, `geometry_verified`, `mean_w4_hat`, three bootstrap means); no value changed. The manifest gained 6 lines, all bootstrap means in the `DEV` reference block; every frozen index is unchanged. |
| E25 | `val_dev` path by reading | Guard, flag, `--out` and no-overwrite checks precede the lock check, which precedes the fetch. Fetch: each entry's decompressed length is compared with the index before an atomic write. Loader keyword arguments match `load_willow_val_dev_run`'s signature. Geometry assertions hold for `r90`–`r150` given the index sizes (540–900 bytes per shot on `d7` is `24 + 48·(r−1) + 24` detectors). |

### Pre-registered rules as they now stand (for `AUDIT 2`)

- **`H1`, Order 3, each patch:** at most 1 Bonferroni hit over the 8 runs. Clean runs: average mean `G2` ≤ 1.25 and each ≤ 1.40. Burst-active runs (`frac_gt_2x_med ≥ 0.005`): each mean ≤ 2.00, and pooled `q999` ≤ 12.8 when at least 1,000 control tests are pooled.
- **`H1`, Order 4:** the inflation bound above.
- **`H2`–`H4`:** unchanged from Pass 2.
- **Verdict:** `overall_go = H1 ∧ H2 ∧ H3 ∧ H4`, no post-hoc edits.

### Steers

**[T12-S14] [WORDING] — How the `VAL_DEV` run and its result are to be reported. Binding on the `AUDIT 2` handoff; nothing here changes a locked file.**
- **Clean tree.** `git_track12_dirty` is recorded, not enforced; the committed dry-run shows `true`. Run `val_dev` from a clean checkout whose Track 12 tree equals `f03307e`, and quote the recorded commit and flag.
- **Abort on a non-finite value.** `allow_nan=False` turns any `NaN` in a summary into an exception. That is the right behaviour: a `NaN` correlation would otherwise pass `H2`, since `NaN < 0.90` is false. If the run aborts this way, the hypothesis that owns the field is reported as not confirmed. The code is not patched and re-run.
- **Burst-active `H1` is tail control.** A pass with burst runs present shows at most one Bonferroni hit and a bounded mean (up to 2.00). Do not call it calibration. With fewer than five burst runs in a patch the `q999` clause is not evaluated; say so if that happens.
- **Order 4.** The `H1` clause bounds inflation per window. Report the control mean `G2` and `mean_w4_hat` per run beside every Order-4 hit count, and keep hits with `G2 < 20` out of any headline.
- **What the E2E test covers.** It exercises the runner's `val_dev` branch with the fetch and loader replaced by `DEV` stand-ins, plus the real loader on a 4-shot synthetic directory. The real fetch and the real loader on full-size files first run on the unseal. A fetch failure happens before any analysis; report any re-run under the crash policy with its checkpoints.
- **Carry forward.** Print `naive_k3_pearson_r` beside the WEFT correlations (`T12-S9`). The Wagner et al. prior-art sentence remains unverified inference.

### Go/No-Go

**`AUDIT 1 GO`.** One execution of the command in pre-registration §5:

`run_val_dev_audit2.py --split val_dev --confirm-audit1-go`

at the 11 digests of `LOCK_SHA256.txt` (lock file SHA `6852431ff47ccba431c3500e94e1d8f250dd4345d9b31d802201a746de67ebba`). Nothing in the lock may change after this entry. A second execution is permitted only under the crash policy of the pre-registration. `VAULT_FINAL`, `72Q`, `6804040` and `obs_flips_*` stay sealed.

### Scope

**Read in full:** `HANDOFF_12_WEFT_QEC_AUDIT_1_PASS3.md`; `splits/VAL_DEV_PREREG.md`; `splits/LOCK_SHA256.txt`; `scripts/run_val_dev_audit2.py`; `scripts/test_val_dev_branch_e2e.py`; the diffs against `54d2522` of `willow_io.py` and `v05_willow_dev_unified.py`; `results/v05_val_dev_branch_e2e_test.json`.

**Read in part:** `results/dev_dryrun_audit2_results.json` (provenance, parity and verdict blocks; `results` by comparison with the unified JSON); the sidecar (structure, and the `strat_1s_w0` vectors used in E22–E23); `frozen_dev_manifest_v05.json` (diff only); `willow_io.load_willow_val_dev_run` (guard and flag lines); `AUDIT_STATE.md` (Track 12 row).

**Not read:** `LAB_NOTEBOOK.md` Entry 008 and `STATUS.md` (the handoff was audited instead); internal review `a22572f0`; files unchanged since Pass 2; every sealed file.

**Run:** `--split dev` with outputs outside the repo (E21); in-memory calls of `evaluate_preregistered_hypotheses` (E22, E23). **Not run:** `test_val_dev_branch_e2e.py`; `v05_willow_dev_unified.py` `main()`; `v05_canonical_gates.py`; the `val_dev` branch.

**Literature:** none verified. **Scope drift:** none.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

## Track 12 (`12_weft_qec`) — `AUDIT 2` (`VAL_DEV` replication verification) — 2026-12-10 — Verdict: **`AUDIT 2` does not clear: `overall_go = False` binds. Partial replication recorded (`H1`, `H3`, `H4` confirmed on `VAL_DEV`; `H2` not confirmed). `VAULT_FINAL` stays sealed (`NO-GO`) until a `VAULT_FINAL` pre-registration passes a pre-unseal audit (`T12-S15`).**

- **Audited:** raw output commit `55fd2ac` (`v0.5`), handoff `HANDOFF_12_WEFT_QEC_AUDIT_2.md` at `9a4adf1`, `AUDIT_STATE.md` Track 12 row, `VAL_DEV_PREREG.md`. Waivers: none.
- **Read-only.** No pipeline file was edited and no committed script was run. All checks are auditor scripts outside the repo that read the two committed JSON files, the frozen manifest, the run checkpoints and (hash and size only) the 80 fetched `VAL_DEV` files.
- **No sealed content was opened.** `VAL_DEV` (`r90`–`r150`) is now unsealed under `AUDIT 1 GO`. `VAULT_FINAL`, `72Q`, `6804040` and `obs_flips_*` were not touched.

### Auditor checks (all read-only)

| # | Check | Result |
|---|---|---|
| E26 | Lock | `shasum -c LOCK_SHA256.txt` 11/11 OK; lock file SHA `6852431f…` unchanged. `git diff f03307e HEAD` on `scripts/`, `splits/`, the manifest and the `DEV` dry-run output is empty. |
| E27 | Provenance | Recorded `git_commit = a768785`, `git_track12_dirty = False`, `lock_sha256_verified = True`, `n_locked_files = 11`, `80/80` sizes. Result SHA256s equal the handoff (`2a632ca9…`, `74ca1d64…`); the recorded `sidecar_sha256` equals the file. |
| E28 | Single run | 26/26 checkpoints under `runner_checkpoints/val_dev/` equal the corresponding blocks of the committed JSON. Their mtimes run 09:08:37 → 09:23:45 in pipeline order; both result files 09:23:46; commit `55fd2ac` at 09:24:05, 19 s later. `git log --all` shows one version of each result file. No `.tmp`, emergency or second-run files. Consistent with one uninterrupted 1046 s run committed before analysis. |
| E29 | Fetched data | All 80 files on disk match the 80 SHA256s recorded in `results.file_sha256`, and their sizes match the ZIP central directory. Each run directory holds exactly `metadata.json`, `detection_events.b8`, `circuit_ideal.stim` and two `error_model.dem`. |
| E30 | Seal | `scratch/tier2_lab/12_weft_qec/` holds `willow_dev/` (`r50`, `r70`), `willow_val_dev/` (`r90`–`r150` only: 20 files per round), checkpoints and the `.so`. No `r170`–`r250` path, no `obs_flips*`, no `72Q` or `6804040` file anywhere under the track or its scratch. |
| E31 | `H1`–`H4` recomputed from the sidecar | Every control statistic (5 estimators × 16 runs), all 7 cross-basis correlations × 4 families × 4 rounds × 2 patches, Order-4 control means, `mean_w4_hat`, per-family hit counts, `R43` point estimates, bootstrap means and percentile CIs from the 200 stored replicates, top-10 sign/Bonferroni counts, decoder-prior counts and `A1` hotspot flags: **0 mismatches** with the committed JSON. Recomputed verdicts: `H1 = True`, `H2 = False`, `H3 = True`, `H4 = True`, `overall_go = False`. The 8 `H2` failure strings are reproduced verbatim. Not recomputable from the sidecar: burst anatomy and `A4_sig_48` (neither gates differently: all 16 runs have `frac_gt_2x_med = 0`; `H4` uses `A1_sig_48` only). |
| E32 | Handoff vs JSON | Every number in handoff §1–§3 that I checked equals the JSON (scorecard, burst ranges, three control estimators per patch, the full `d7` cross-basis table, `d5` ranges, the Order-4 table including the `G2 ≥ 20` counts). |
| E33 | `H2` anatomy (informative only) | See below. |

### Scorecard as verified

| | Rule | `VAL_DEV` | |
|---|---|---|---|
| `H1` | O3 controls: ≤ 1 Bonferroni hit per patch, clean avg ≤ 1.25, max ≤ 1.40. O4: excess/W ≤ 0.040, max \|mean `w4_hat`\| ≤ 1.5e-5 | `d7`: avg 1.0067, max 1.2157, 1 hit. `d5`: avg 0.9621, max 1.1456, 1 hit. O4: 0.00646, 2.39e-6 | pass |
| `H2` | Class I within-geometry and SI-residual r ≥ 0.90; Class II ≥ 0.70; all rounds, both patches | `d5` 16/16; `d7` Class II 8/8; `d7` Class I fails in `r90` (B1 0.70/0.67, B2 0.81/0.79), `r130` (B1 0.69/0.67), `r150` (B1 0.47/0.42) | **not confirmed** |
| `H3` | `D1` > 0.55, `B2` < 0.45, diff CI lower > 0.20 on `r90`, X and Z | X: 0.7645 vs 0.2504, CI lower 0.4825. Z: 0.7695 vs 0.2484, CI lower 0.4856 | pass |
| `H4` | top-10 Class II ≥ 8 same sign and ≥ 5 Bonferroni in all 8 runs; stabs 0 and 26 `A1_sig_48` in ≥ 6/8 | 10/10 and 10/10 in 8/8 runs (min `G2` 219); stab 0 8/8; stab 26 6/8 | pass |

### What the `H2` failure is (E33)

- **It is in the data, not the estimator.** The naive `κ3` baseline, the pooled and the stratified Wald baselines fail on the same cells with the same values (`d7` B1 Class I `naive_k3` r = 0.71, 0.71, 0.42). On this metric WEFT and the baselines are indistinguishable everywhere.
- **It is not specific to X-versus-Z.** Pairwise Pearson r of the 120 `d7` B1 Class I weights across the 8 runs: same-basis pairs are as bad as cross-basis pairs (X/`r110` vs X/`r130` 0.60; Z/`r130` vs Z/`r150` 0.56; X/`r90` vs every other run 0.33–0.75). Only `r110` X-vs-Z (0.994) and Z/`r130`-vs-X/`r150` (0.98) agree. What failed is stability of the Class I weight map between separate acquisitions.
- **`r130` and `r150` are local.** `r130`: one motif (486, stabs 13/14/20) is 0.0303 in X against 0.0063 in the other 7 runs; without it r = 0.986. `r150`: the cluster on stabs 28/34/35/38 is 4× larger in Z; without the 25 motifs touching those stabs r = 0.983. These changes are ≫ the estimator SE (median 7e-5).
- **`r90` is not local, and the handoff's explanation for it does not hold.** Removing the motifs touching stab 14 leaves r = 0.701. 30 of 120 motifs differ between X and Z by more than 5 SE; dropping the 5 largest differences only reaches 0.85. The stab 14 `A1_z` values quoted in the handoff are a same-stabilizer time correlation, not a B1 Class I weight.
- **`DEV` gave no warning:** `d7` Class I was 0.971–0.989 on both `DEV` rounds. The 0.90 bar was set from two rounds.

### Compliance with `T12-S14`

| Item | Status |
|---|---|
| Clean tree, commit and dirty flag quoted | Met (E26, E27). |
| `NaN` abort rule | Not triggered: exit 0, no re-run (E28). |
| Burst-active `H1` wording | Not triggered: 0 of 16 runs burst-active; the handoff says the branch was not exercised. One sentence fails claim discipline (`T12-S16a`). |
| O4 control mean `G2` and `mean_w4_hat` beside hit counts; `G2 < 20` out of headlines | Met (§3 table; the single O4 control hit, 19.296, is flagged). |
| E2E mock disclosure | Met. |
| `naive_k3_pearson_r` printed | Met. |
| Wagner et al. marked unverified | Met. |

### Steers

- **`[T12-S15] [BLOCKING]` `VAULT_FINAL` stays sealed; conditions for a pre-unseal submission.** `VAL_DEV_PREREG.md` §4 makes `overall_go` binding and `META_PLAN.md` §3.3 forbids unsealing until `AUDIT 2` clears. It has not cleared. The pre-registration allows a partial replication with restricted claims; I record that, with these terms:
  - **(a) `H2` is closed on `VAL_DEV`.** No re-test, re-thresholding, family filtering, outlier removal or switch of statistic on `r90`–`r150` may be reported as confirmation. Every later document that mentions cross-basis or cross-run agreement of Class I weights states that the pre-registered `d7` test failed in 3 of 4 rounds.
  - **(b) Claims withdrawn until re-earned:** that `d7` Class I hyperedge weights are a stable device property reproducible across bases or acquisitions at r ≥ 0.90. The `d5` result (16/16) and `d7` Class II (8/8) may be reported as the sub-results they are, never as "`H2` passed on `d5`".
  - **(c) To request unsealing,** submit a `VAULT_FINAL` pre-registration and a new lock for a pre-unseal audit. It must: keep `H1`, `H3`, `H4` with thresholds unchanged or stricter and all frozen indices unchanged; name the `H3` primary round(s) among `r170`–`r250` in advance; state the bind rule; state the crash policy; keep the runner's one-shot guards.
  - **(d) `H2` on `VAULT_FINAL`, one of two routes, chosen in that document.** Route 1 (recommended): `H2` leaves the confirmatory family and the cross-basis table is descriptive. Route 2: an amended `H2′`, labelled as formulated after seeing `VAL_DEV`, for which `VAL_DEV` is exploratory and `VAULT_FINAL` is the only test. Its statistic and threshold must be derived from a stated noise or power argument, not set under the smallest `VAL_DEV` value (Spearman at a bar below 0.84 would be exactly that). It must address acquisition-to-acquisition stability (E33), not only X-vs-Z. A pass is reported as `H2′`, never as replication of `H2`.
  - **(e)** O.J.R. decides whether the partial scope is worth a vault unseal; that authorisation is theirs under `META_PLAN.md` §3.1.
- **`[T12-S16] [WORDING]` Handoff, `AUDIT_STATE.md` and `STATUS.md`.**
  - **(a)** Remove "Google's public `VAL_DEV` acquisition runs are also pre-cleaned of large cosmic-ray bursts" and "TLS" as causes. Neither is shown by any artifact. Say: no run reached the burst threshold; the cause of the weight changes is unknown.
  - **(b)** Replace the `r90` diagnosis with E33: broad disagreement, not stab 14.
  - **(c)** Do not offer Spearman 0.84–0.96 as mitigation next to the verdict. Move it to the descriptive table only.
  - **(d)** State that the instability is between acquisitions (same-basis pairs fail too) and that all baselines fail identically.
  - **(e)** "`H1`, `H3`, `H4` replicated cleanly" → "passed the pre-registered bounds", with these margins beside it: O3 controls gave 1 Bonferroni hit in each patch, the maximum allowed, against 0.19 expected in total under exact calibration (Poisson P(≥ 2) ≈ 0.016), both in Z/`r150`; body is nominal (5.6 % and 5.2 % above 3.84; pooled q999 11.6 and 10.4 vs 10.8). Stab 26 passed at exactly 6/8, with X/`r90` at `G2` 12.6 against 10.7, and `A4` significant in 4/8. O4 control means are 1.48 and 1.31 on `r90`.
  - **(f)** The fall in O4 excess per window (0.025 on `DEV`, 0.0065 here) is not evidence of improvement: the bound divides by W and W doubled. Per-run control means are 1.00–1.48.

### Go/No-Go

- **`AUDIT 2`: not cleared.** Recorded outcome: partial replication, `H1`, `H3`, `H4` confirmed and `H2` not confirmed on `VAL_DEV`, verified from the raw one-shot output.
- **`VAULT_FINAL`: `NO-GO`** until `T12-S15(c)`–`(d)` pass a pre-unseal audit and O.J.R. authorises. No `VAULT_FINAL`, `72Q`, `6804040` or `obs_flips_*` byte may be fetched before that.
- The integrity of the run itself is not in question: one run, locked code, clean tree, results committed before analysis, failure reported as failure.

### Scope

**Read:** `HANDOFF_12_WEFT_QEC_AUDIT_2.md`; `AUDIT_STATE.md` (Track 12 row); `VAL_DEV_PREREG.md`; `LOCK_SHA256.txt`; `SPLIT_PROTOCOL.md` (split table lines); `META_PLAN.md` §3.3–3.4 (grep); `run_val_dev_audit2.py` lines 113–127 and 164–338; `v05_willow_dev_unified.py` lines 79–186, 243–300, 600–892; `results/val_dev_audit2_results.json` and `val_dev_audit2_sidecar.json` (programmatically, in full); `frozen_dev_manifest_v05.json` (programmatically); `dev_dryrun_audit2_results.json` (`d7` cross-basis only); 26 checkpoints; `willow_dev/_cd_index.json` (sizes of `VAL_DEV` entries); one `VAL_DEV` `metadata.json`; the 80 `VAL_DEV` files as bytes for hashing only.

**Not read:** `LAB_NOTEBOOK.md` Entries 009–010; `STATUS.md`; the internal `AUDIT 2` verifier's output; `BRIEF.md`; `ROADMAP.md`. Detection events were not parsed, so burst anatomy and `A4` values are taken from the committed JSON. No power certificate (`W`, `MDE_80%`) was submitted or audited.

**Run:** auditor scripts only. **Not run:** any committed pipeline script.

**Literature:** none verified; the Wagner et al. reference remains unverified inference. **Scope drift:** none.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

## Track 12 (`12_weft_qec`) — `AUDIT 3` pre-unseal check (Route 1) — 2026-12-10 — Verdict: **`AUDIT 3 PRE-UNSEAL GO`** for one run of `run_vault_final_audit3.py --split vault_final --confirm-audit3-preunseal-go` at runner SHA `bdbbe589…`, under `VAULT_FINAL_PREREG.md` `20a2b21d…` and lock `2c022d56…`, **subject to O.J.R.'s launch authorisation**. `T12-S15` and `T12-S16` are closed. Reading bound by `T12-S17`.

- **Audited:** frozen `ffa32b6` (`v0.5`, Route 1); handoff `HANDOFF_12_WEFT_QEC_VAULT_PREUNSEAL.md` at `238e771`. `git diff ffa32b6 HEAD` on the track touches only `LAB_NOTEBOOK.md` and `STATUS.md`. Waivers: none.
- **Read-only.** No pipeline file was edited. One committed script was run, `run_vault_final_audit3.py --split dev`, with output, sidecar and checkpoints outside the repo (E38). Guard functions and `evaluate_vault_final_hypotheses` were called in memory on path strings and on committed `DEV`/`VAL_DEV` outputs (E36, E39).
- **No sealed content was opened.** I did not execute the `vault_final` branch or `test_vault_final_branch_e2e.py`; both were audited by reading. For `r170`–`r250` I read only entry names and byte sizes in the ZIP central directory already cached under `willow_dev/`.

### Verification of `T12-S15` and `T12-S16`

| Steer | Status | Evidence |
|---|---|---|
| `T12-S15(a)` `H2` closed on `VAL_DEV` | **Closed** | `VAULT_FINAL_PREREG.md` §1 records the failure (3 of 4 `d7` Class I rounds) and requires it to be stated wherever Class I agreement is mentioned. `val_dev_audit2_*.json` unchanged since `55fd2ac`. |
| `T12-S15(b)` claims withdrawn | **Closed** | §1 item 1 withdraws the stability claim; `d5` 16/16 and `d7` Class II 8/8 are labelled sub-results in the prereg, the `AUDIT 2` handoff and `AUDIT_STATE.md`. |
| `T12-S15(c)` pre-registration terms | **Closed** | O3, `H3`, `H4` thresholds identical to the `VAL_DEV` runner (`diff` of the two runners, E37). O4 gains `avg_mean_g2 ≤ 1.60`. Hotspot rule is still `frac ≥ 0.75`, which is 8 of 10 runs. Manifest byte-identical. `H3` primary round is `r170` (`rounds[0]` of the hard-coded tuple). Bind rule, `NaN` rule, crash policy and one-shot guards are stated and coded. |
| `T12-S15(d)` route chosen | **Closed** | Route 1. The `H2` block in the runner has no `passed` field and does not enter `overall_go`; the cross-basis tables are still computed by the unchanged evaluator. |
| `T12-S16(a)`–`(f)` | **Closed** | Diff of `HANDOFF_12_WEFT_QEC_AUDIT_2.md` against `9a4adf1`: "pre-cleaned" sentence removed; `r90` diagnosis replaced by E33; Spearman moved out of the verdict cell; acquisition-to-acquisition and all-baselines statements added; "replicated cleanly" replaced with the bounds wording and the three margins; O4 per-window caveat added. `AUDIT_STATE.md` row and `STATUS.md` carry no "TLS" or "cleanly". |

### Auditor checks (all read-only)

| # | Check | Result |
|---|---|---|
| E34 | Lock | `shasum -c LOCK_VAULT_FINAL_SHA256.txt` 11/11 OK; lock file SHA `2c022d56…`; the 4 unlisted handoff digests (E2E test, dry-run, sidecar, E2E JSON) match. |
| E35 | Byte-identity to `f03307e` | `weft_qec_core.py`, `v02`, `v03`, `v04`, `v05_willow_dev_unified.py`, `run_val_dev_audit2.py`, `v05_canonical_gates.py`, the manifest, `SPLIT_PROTOCOL.md`, `VAL_DEV_PREREG.md`, `LOCK_SHA256.txt`: empty diff. |
| E36 | Guards on path strings | Without the flag, `r170`–`r250` paths are refused by `assert_dev_only`, by `assert_val_dev_unlocked(allow_val_dev=True)` and by `assert_vault_final_unlocked()`. With `allow_vault_final=True`: `r170`/`r250` allowed; `r270`, `obs_flips_actual`, `obs_flips_predicted`, `72Q`, `6804040`, `repetition` refused. `fetch_willow_vault_final_runs()` and `load_willow_vault_final_run()` raise without the flag. The `DEV` loader and the `VAL_DEV` loader (with its own flag) refuse `r170`. `TARGET_FILES_PER_RUN` is the same 5 files as before, none an `obs_flips` file. |
| E37 | Runner diff vs the audited `VAL_DEV` runner | Changes are: lock path, output names, round tuple, flag name, guard call, removal of the `H2` gate, the added `avg_mean_g2 ≤ 1.60` clause, and labels. Nothing else. `willow_io.py`: the `VAL_DEV` fetcher and loader were refactored into shared `_fetch_scoped_runs`/`_load_scoped_run`, so the vault fetch uses the code path that ran live on `VAL_DEV`. |
| E38 | `--split dev` round-trip, re-run by me | Exit 0 in 589 s; lock 11/11; 40/40 sizes; `max_abs_diff = 0.0`; results and hypotheses equal the committed dry-run; sidecar SHA identical (`b186286f…`); recorded `git_track12_dirty: False` at `238e771`. Peak memory footprint 1.80 GB. The `DEV` results and sidecar are also identical to the `AUDIT 2` runner's dry-run. |
| E39 | Gate can fail | `evaluate_vault_final_hypotheses` on the committed `VAL_DEV` output returns all-pass; each of these single edits flips `overall_go` to `False` through the right hypothesis: O4 avg 1.61; \|`w4_hat`\| 1.6e-5; a second `d5` Bonferroni hit; one `d7` run mean 1.41; `B2` 0.46; CI lower 0.19; top-10 same-sign 7. With 10 runs, stab 26 at 8/10 passes and at 7/10 fails. `_atomic_write_json` raises on `NaN`. |
| E40 | Seal | `scratch/tier2_lab/12_weft_qec/` holds `willow_dev/`, `willow_val_dev/`, checkpoints (`dev`, `dev_audit3`, `val_dev`) and the `.so`. No `willow_vault_final/`, no `vault_final_audit3_*`, no `r170`–`r250`, `obs_flips*`, `72Q`, `6804040` or `repetition` file. |
| E41 | Vault geometry from the ZIP index | 100/100 entries present, 1.25 GB uncompressed. Every `detection_events.b8` size equals 50,000 × `n_stab` × `r` / 8, and `range(2, r − 4, 4)` gives W = 41, 46, 51, 56, 61 as registered. |

### Steers

- **`[T12-S17] [WORDING]` Conditions on the run and its report.**
  - **(a) Clean tree.** Launch from a checkout whose Track 12 tree is clean, and quote the recorded commit and `git_track12_dirty`. The committed dry-run recorded `True`; the flag is recorded, not enforced.
  - **(b) Memory.** The evaluator keeps every run's unpacked detection tensor until the end: about 7.6 GB for the 20 vault runs (3.5 GB on `VAL_DEV`), and I estimate a 9–10 GB peak on a 16 GB machine. Run it with other heavy processes closed. An out-of-memory kill is an external interruption under the crash policy: one completion re-run at unchanged digests. If that also fails, report the run as not completed; the code is not patched.
  - **(c) Order-4 bound.** At mean W = 51 the per-window clause allows an average control `G2` of 3.04, so it cannot bind; the `≤ 1.60` clause is the test. Say so, and report per-run control means and `mean_w4_hat` beside every Order-4 hit count, with `G2 < 20` hits out of headlines.
  - **(d) Claim on a pass.** `DEV` is where the thresholds and frozen indices were chosen. Write "developed on `DEV`, confirmed on `VAL_DEV` and `VAULT_FINAL`", not "confirmed across `DEV`, `VAL_DEV` and `VAULT_FINAL`". The `H2` sentence of prereg §4.3 accompanies it every time.
  - **(e) Margins.** Report Bonferroni control hits against the number expected under exact calibration (0.08 for `d7`, 0.16 for `d5` over 2,000 tests each), the per-run hotspot table with `G2` beside the 10.73 threshold, and the descriptive cross-basis table including `naive_k3_pearson_r`, with no adjective.
  - **(f) First live execution.** The E2E test substitutes the fetch and the loader with `DEV` stand-ins. The real vault loader and W = 41–61 first execute on the unseal. Commit the raw outputs before any analysis, as was done for `VAL_DEV`.
  - **(g)** A burst-active pass, if any run is flagged, is tail control and not calibration (prereg §3). The Wagner et al. reference remains unverified inference.

### Go/No-Go

- **`AUDIT 3 PRE-UNSEAL GO`.** One execution of the command in `VAULT_FINAL_PREREG.md` §5, at the 11 digests in `LOCK_VAULT_FINAL_SHA256.txt`. Nothing in the lock may change. A second execution only under the registered crash policy.
- **O.J.R. authorises the launch.** The handoff says O.J.R. chose Route 1; I have no artifact for that, and the launch signal is the record.
- `72Q`, `6804040`, `repetition` and `obs_flips_*` stay sealed permanently.

### Scope

**Read:** `HANDOFF_12_WEFT_QEC_VAULT_PREUNSEAL.md`; `VAULT_FINAL_PREREG.md`; `LOCK_VAULT_FINAL_SHA256.txt`; `vault_guard.py` (full); `willow_io.py` (diff vs `f03307e`); `run_vault_final_audit3.py` (diff vs `run_val_dev_audit2.py`, and lines 333–470); `test_vault_final_branch_e2e.py` (full); `v05_vault_final_branch_e2e_test.json`; `dev_dryrun_audit3_results.json` and its sidecar (programmatically); the diff of `HANDOFF_12_WEFT_QEC_AUDIT_2.md`; `AUDIT_STATE.md` Track 12 row; `STATUS.md` (grep); `v05_willow_dev_unified.py` lines 541–600 and `v02_willow_dev_probe.py` `build_bulk_tensor` (memory); `_cd_index.json` (names and sizes of vault entries).

**Not read:** `LAB_NOTEBOOK.md` Entries 009–012; the internal verifier `161cb020`; `BRIEF.md`; `ROADMAP.md`.

**Run:** `run_vault_final_audit3.py --split dev` with outputs outside the repo. **Not run:** the `vault_final` branch; `test_vault_final_branch_e2e.py`.

**Literature:** none verified. **Scope drift:** none.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

## Track 12 (`12_weft_qec`) — `AUDIT 3` (`VAULT_FINAL` confirmatory verification, Route 1) — 2026-12-10 — Verdict: **`AUDIT 3 VERIFIED`** for `{H1, H3, H4}`. `overall_go = True` is reproduced from the sidecar with 0 mismatches, the run was a single execution at the locked digests, and the track is cleared from the audit side for Mode C. The `H2` failure on `VAL_DEV` stands, and `VAULT_FINAL` repeats it descriptively (E48). `T12-S17` is closed. New: `T12-S18` `[WORDING]`, binding on the manuscript.

- **Audited:** raw commit `dafb3f2` (outputs only), launch commit `abfd83e`, frozen package `ffa32b6`, handoff `HANDOFF_12_WEFT_QEC_AUDIT_3.md` at `23ef9a9`. Waivers: none.
- **Read-only.** No pipeline file was edited and no runner was executed. I did not re-run the `vault_final` branch; per-motif estimates in the sidecar are taken as produced by the locked runner, whose `DEV` round-trip I reproduced at pre-unseal (E38). `VAULT_FINAL` (`r170`–`r250`) is now legitimately unsealed and I read its files for hashing and one raw-rate spot check (E45).
- **Permanently sealed data not opened:** `72Q`, `6804040`, `repetition`, `obs_flips_*`.

### Verification of `T12-S17`

| Steer | Status | Evidence |
|---|---|---|
| `(a)` clean tree, commit and dirty flag quoted | **Closed** | Results JSON records `git_commit = abfd83e…`, `git_track12_dirty = False`; handoff, `STATUS.md` and `AUDIT_STATE.md` quote both. |
| `(b)` memory and crash policy | **Closed** | One run, exit 0, no re-run (E44). No peak-memory figure is reported; none was required. |
| `(c)` O4 binding clause | **Closed** | Handoff §3 states the per-window clause allows 3.04 at `W = 51` and that `≤ 1.60` is the test; per-run means and `G2 ≥ 20` counts tabulated and verified (E46). |
| `(d)` claim wording with the `H2` sentence | **Closed** | "developed on `DEV`, confirmed on `VAL_DEV` and `VAULT_FINAL`" appears with the `H2` failure sentence in the handoff headline, `STATUS.md`, `AUDIT_STATE.md` and Entry 012. Residue in `T12-S18(a)`. |
| `(e)` margins and tables | **Closed** | Expected hits 0.08 / 0.16 given; hotspot table and the 40-row cross-basis table with `naive_k3_pearson_r` given; all verified (E46–E48). Two literals corrected in `T12-S18(b)`. |
| `(f)` first live loader run disclosed; raw outputs committed before analysis | **Closed** | `dafb3f2` (11:21:00) contains only the two output files, 24 s after they were written (11:20:36); the handoff commit `23ef9a9` follows at 11:29:22. |
| `(g)` burst wording; Wagner et al. | **Closed** | All 20 runs `CLEAN_OR_MILD`; the burst-active branch was not exercised and the handoff says so. Reference still flagged as unverified inference. |

### Auditor checks (all read-only)

| # | Check | Result |
|---|---|---|
| E42 | Lock and frozen files | `shasum -c LOCK_VAULT_FINAL_SHA256.txt` 11/11 OK; lock SHA `2c022d56…`. `git diff ffa32b6 HEAD` is empty on `scripts/`, `splits/` and the manifest. Manifest SHA `7d897f9d…` equals the value recorded in the output. |
| E43 | Output identity | Working-tree and `dafb3f2` blobs of both outputs hash to `aa43fefc…` and `e274d853…`; the results JSON records the same sidecar SHA. `lock_sha256_verified = True`, `n_locked_files = 11`, `fetch mode = vault_final_fetch`, `confirmatory_family = [H1, H3, H4]`, `primary_round = r170`. |
| E44 | Single-run provenance | Launch commit `abfd83e` 10:33:03. First fetched file 10:57:02; 32 checkpoints written in strictly increasing order 11:00:52–11:20:36 (20 O3, 10 O4, `r43_unified`, `h4`); outputs 11:20:36. 11:20:36 − 1414.4 s = 10:57:02, matching `elapsed_sec`. One checkpoint set, no second output, no stray `vault_final_audit3_*` file. |
| E45 | Raw files | 100 files on disk (20 × `metadata.json`, `detection_events.b8`, `circuit_ideal.stim`, 2 DEMs). 100/100 SHA256 equal `file_sha256` in the output; 100/100 byte sizes equal the ZIP central-directory entries. `.b8` sizes equal 50,000 × rounds × stabilisers / 8 for every run. Raw-rate spot check from the `.b8` bits: `d7/Z/r170` bulk mean 0.078757 and `d5/X/r250` 0.067999, both equal to the recorded `mean_rate` to 6 dp. |
| E46 | `H1` recomputed from the sidecar | `d7` O3 controls: per-run means 0.8747–1.0421, avg 0.9663 (JSON 0.9662), 0/2,000 Bonferroni hits, max 15.231 < 16.850. `d5`: 0.8351–1.0970, avg 0.9715, 0/2,000, max 11.127 < 15.579. O4 (`D4`, 100 quads × 10 runs): avg 1.1223, per-run 0.8379–1.3477, excess/W 0.002399, max \|mean `w4_hat`\| 1.20e-6, 1/1,000 hit (`Z/r210`, 14.404; 0 at `G2 ≥ 20`). All three O4 clauses hold. Every per-run mean, max and hit count for all five estimator specs matches the JSON. |
| E47 | `H3` and `H4` recomputed | `H3` from the 200 bootstrap replicates: `X/r170` `D1` 0.7628, `B2` 0.2504, diff CI [0.4918, 0.5348]; `Z/r170` 0.7629, 0.2165, [0.5237, 0.5671]. `H4`: frozen top-10 Class II 10/10 same-sign and 10/10 Bonferroni in all 10 runs (smallest `G2` among them 281.5 against 16.85). Stab 0: 10/10. Stab 26: 9/10; the miss is `Z/r170` at 9.95, and two passes are modest (`X/r190` 14.66, `X/r210` 15.60). Handoff §2–§3 tables match cell for cell. |
| E48 | Descriptive cross-basis table | All 40 rows × 7 columns match. Applying the withdrawn `H2` rule gives 8 failures, all `d7` `B1` Class I: within-geometry `r` 0.7634, 0.7308, 0.5326, 0.4791 in `r190`–`r250` (only `r170` passes, 0.9584). `naive_k3` fails the same rows (0.46–0.73), so it is again the data and not the estimator. Anatomy (post hoc): `r210` and `r230` are one motif (index 594, stabilisers 27/33/34); dropping it gives 0.974 and 0.988. `r190` is mostly motif 668 (40/44/46): 0.893 without it. `r250` is a cluster on stabilisers 28/34/35/38 (motifs 599–601), the same site as `VAL_DEV` `r150`; dropping two motifs still leaves 0.64. Spearman stays 0.87–0.98. `d5` and `d7` Class II pass everywhere. |
| E49 | Seal | Filename search of the repo and `scratch/tier2_lab/12_weft_qec/` for `obs_flips`, `72Q`, `6804040`, `repetition`, `sycamore`: 0 files. |
| E50 | Baselines on the controls | `pooled_dmw_w0`: `d7` avg 0.9677, 0/2,000; `d5` 0.9697, 0/2,000. `strat_dmw_w0`: `d7` 1.3890 with 3 hits, `d5` 1.1917 with 2 hits. See `T12-S18(c)`. |

### Steers

- **[T12-S18] [WORDING] Claim discipline for the manuscript.**
  - **(a) `H2` on `VAULT_FINAL`.** State the outcome, not only the withdrawal: `d7` `B1` Class I cross-basis agreement is below 0.90 in 4 of 5 final rounds (E48), after 3 of 4 on `VAL_DEV`. Individual Class I weights are not stable between acquisitions on `d7`. The localisation in E48 is post hoc and may be reported as such; the recurrence at stabilisers 28/34/35/38 is an observation, not a confirmed result.
  - **(b) Two literals.** The 48-test hotspot threshold is `chi2.isf(0.05/48, 1) = 10.752`, not 10.73; the 10.73 in `T12-S17(e)` was my error. No verdict changes (9.95 fails both). The `d5` control body fraction is 86/2,000 = 4.30%, not 4.35%.
  - **(c) What `H1` supports.** On these 20 runs the pooled Wald baseline is as well calibrated on the controls as the stratified LRT (E50), and no run was burst-active. `VAULT_FINAL` therefore confirms calibration of the method; it does not show an advantage over the pooled baseline, and it does not test burst robustness. The inflated arm is fine-stratified Wald only. O4 remains an inflation bound, not calibration.
  - **(d) `H3` and `H4` scope.** `H3` is one pre-named round, 25 `D1` quads against 9 `B2` quads on 7 data qubits, with a shot bootstrap. `H4` hotspots are stabilisers 0 and 26 only; stab 26 passes at 9/10 with `A4` 6/10, and stabs 13 (6/10) and 14 (8/10) are descriptive. The decoder-prior top-10 is 4/10 same-sign in every `Z` run and carries no claim.
  - **(e) Generality.** One device and dataset, one `d7` and one `d5` patch. `72Q`, `6804040` and `repetition` were never tested and stay sealed. The Wagner et al. reference remains unverified inference until read.

### Scope

**Read:** `HANDOFF_12_WEFT_QEC_AUDIT_3.md`; `AUDIT_STATE.md` Track 12 row; diff of `STATUS.md` and `LAB_NOTEBOOK.md` Entry 012 since `dafb3f2`; `VAULT_FINAL_PREREG.md` (hotspot clause re-read; full read at pre-unseal); `LOCK_VAULT_FINAL_SHA256.txt`; `vault_final_audit3_results.json`; `vault_final_audit3_sidecar.json`; `frozen_dev_manifest_v05.json`; checkpoint listing and one checkpoint; the 100 raw `VAULT_FINAL` files (hashed; two `.b8` files decoded for E45); `_cd_index.json`.

**Not read:** internal verifier `56eea78d` output; `LAB_NOTEBOOK.md` Entries 009–011; `BRIEF.md`; `ROADMAP.md`; `circuit_ideal.stim` and DEM contents (hashed only). Scripts were not re-read; they are byte-identical to the versions audited at pre-unseal.

**Not run:** any runner or test.

**Literature:** none verified. **Scope drift:** none.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

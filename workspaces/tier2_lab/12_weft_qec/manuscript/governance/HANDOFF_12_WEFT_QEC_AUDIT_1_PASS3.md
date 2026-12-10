# Audit Handoff — Track 12 (`WEFT-QEC`, `12_weft_qec`) — `AUDIT 1` Pass 3 (`T12-S11`–`T12-S13` Diff Audit)

- **Track:** `12_weft_qec` (`WEFT-QEC`, Brief: [`workspaces/tier2_lab/12_weft_qec/BRIEF.md`](../workspaces/tier2_lab/12_weft_qec/BRIEF.md))
- **Governance Stage:** Builder Self-Submission for **`AUDIT 1` (`DEV` Freeze Verification), Pass 3** (targeted remediation of Pass-2 steers `T12-S11`, `T12-S12`, and `T12-S13` from [`docs/audit/AUDIT_LOG.md`](AUDIT_LOG.md); `T12-S1`–`T12-S10` closed in Pass 2)
- **Frozen Candidate Commit (`origin/main`):** `f03307e383107395fff1a5195a1f294a68fdfe20` (`v0.5`, zero changes to `weft_qec_core.py` or `v05_canonical_gates.py` since Pass 2 `54d2522`)
- **Vault Status:** `VAL_DEV` (`r90, r110, r130, r150`), `VAULT_FINAL` (`r170, r190, r210, r230, r250`), `72Q`, Sycamore `6804040`, and `obs_flips_{predicted,actual}.b8` remain **100% SEALED** (`shasum -a 256 -c splits/LOCK_SHA256.txt`: `11/11 OK`, `scratch/tier2_lab/12_weft_qec/` contains only `bitplane_popcnt.so`, `willow_dev/`, and `runner_checkpoints/dev/`).
- **Pass-3 Clean-Context Internal Integrity Review (`a22572f0`, `qec_integrity_reviewer`):** Audited all Pass-3 code, E2E test, 11-file lock, preregistration parity, and vault seal. Caught & fixed (1) `load_willow_val_dev_run()` calling `parse_stim_dem`/`load_b8_detections` with `allow_val_dev=False` (`allow_val_dev=True` restored inside `load_willow_val_dev_run` after `confirm_audit1_go` while keeping `load_willow_dev_run` strictly `allow_val_dev=False`), atomic `.tmp -> replace` writes in `fetch_willow_val_dev_runs()`, and (2) temp checkpoint isolation + sidecar overwrite test + synthetic `willow_val_dev` loader test in `test_val_dev_branch_e2e.py`. Re-ran `LOCK_SHA256.txt` (`11/11 OK`), `test_val_dev_branch_e2e.py` (`PASSED`), and `run_val_dev_audit2.py --split dev` (`650.1s`, `overall_go=True`) after final edits.

---

## 1. Pass-3 Frozen Artifacts & 11-File Lock Digests

| Artifact | Role | SHA256 Digest |
|---|---|---|
| `splits/SPLIT_PROTOCOL.md` | Disjoint cycle-run `DEV` / `VAL_DEV` / `VAULT_FINAL` protocol *(locked 1/11)* | `dd1178221ec19d16428039d5c33a29d581d00385ca8b054afd165ffaf61ee6c1` |
| `splits/VAL_DEV_PREREG.md` | Amended Pass-3 preregistration matching runner line-for-line *(locked 2/11)* | `e0f7d2dde59d149a4ab8b6b369fbe84c5cc8cf61dbd196bc9b6b33d6a7a3cbc3` |
| `scripts/vault_guard.py` | Default-deny `DEV` seal + `assert_val_dev_unlocked` + permanent `r170+` block *(locked 3/11)* | `11db900b1f4ecbfb06474421a2509636c0babf6ed2963d4755e7b1cc31a3120d` |
| `scripts/willow_io.py` | `load_willow_dev_run` (`allow_val_dev=False`), `verify_run_file_sizes()`, atomic `val_dev` fetch *(locked 4/11)* | `3ce1950bb1f4d57941bfc82b9da7a82ca729740700e09d5acd3ecc393b06dfb8` |
| `scripts/weft_qec_core.py` | Unchanged since Pass 2 `54d2522` *(locked 5/11)* | `7485b13568314d90c09b0a8fe6404552aa92de195b0c04baf3efbb103b5f7114` |
| `scripts/v02_willow_dev_probe.py` | Imported bulk-tensor & Order-3 table builder *(locked 6/11)* | `df6242218cf0c31b7e3e0a90d4d625adebf890be6628a52bd0cf5203f5e610e0` |
| `scripts/v03_willow_hyperedge_tomography.py` | Imported Order-4 table builder & `exact_dem_weights` *(locked 7/11)* | `9b141b3bcb4c257338ab2f611bd4f0818f2dff7a2a7eea801c490b6f44823d62` |
| `scripts/v04_willow_audit_polish.py` | Imported ratio-theorem / ablation helpers *(locked 8/11)* | `63c87f2689943a4bcd9e733e5980a77c6de0baf0915d36120e10fdc9233afe6f` |
| `scripts/v05_willow_dev_unified.py` | Geometry/window assertions, `emp_q999`, `boot_mean`, `mean_w4_hat`, checkpoints, sidecar *(locked 9/11)* | `f5c2eb9804b6131799f2957c3ff2d8f09e25e7d13624711e500a0e538a02c3d3` |
| `scripts/run_val_dev_audit2.py` | Startup 11-file lock check, git provenance, serialized `val_dev` branch, atomic sidecar+main *(locked 10/11)* | `780c6a628903e67a37d07cb82d0e4e47415d230fae7a6662e5c75603027db0cc` |
| `results/frozen_dev_manifest_v05.json` | Frozen `DEV r50` manifest with `boot_mean`, `mean_w4_hat`, `n_windows`, `emp_q999` *(locked 11/11)* | `7d897f9da4ac317912d829f288eb24d82bed912794ae24d781927b7134ddbfcf` |
| `splits/LOCK_SHA256.txt` | `11/11 OK` verification lock | `6852431ff47ccba431c3500e94e1d8f250dd4345d9b31d802201a746de67ebba` |
| `scripts/test_val_dev_branch_e2e.py` | End-to-end test of `--split val_dev --confirm-audit1-go` branch on `DEV` cache + 5 negative/loader checks | `2625eaba69944b3cc7fafa9cbd52c2099dbc669e0890ad26ded750ad6f039b44` |
| `results/v05_willow_dev_unified.json` | Regenerated `DEV` unified output (`793.8s`) | `8a4e1a8c6a4d7ced15ef5d562cf254e3fcacdc2ac05ce438cacad0a647d6e0ba` |
| `results/dev_dryrun_audit2_results.json` | `--split dev` post-final-edit output (`650.1s`, `max_diff=0.000e+00`, `overall_go: true`) | `ee4e3a59154beeb044d78844a2638b995c0cc816440e982393ca48fb3b35da16` |
| `results/dev_dryrun_audit2_results_sidecar.json` | Full per-motif (`1236`/`632`), per-quad (`275`), and `B=200` bootstrap replicate sidecar (`2.9M`) | `b186286fe06b2ed05a3652700ac2f5a7bb0e0f0e229c97d5848d4ef1eada0a49` |
| `results/v05_val_dev_branch_e2e_test.json` | Regenerated E2E test summary JSON (`passed: true`) | `cb8412e36afb8a5157d50c26c3847e68a51c052ab6f13f9b639678050048b8ef` |

---

## 2. Explicit Disposition of Pass-2 Steers (`T12-S11`–`T12-S13`)

### `T12-S11` `[BLOCKING]` — `val_dev` Branch Serialization, End-to-End Test, Checkpoints & Guarding
- **JSON Serialization Fixed:** `run_val_dev_audit2.py` converts `fetch_willow_val_dev_runs(...) -> List[Path]` via `[str(p) for p in run_dirs]` (`allow_nan=False`), fixing the `PosixPath` `TypeError`.
- **Checkpoints & Crash-Safe Assembly:** `evaluate_split_cohort` writes per-run atomic JSON checkpoints (`.tmp -> replace`) inside `scratch/tier2_lab/12_weft_qec/runner_checkpoints/<split>/`; `run_val_dev_audit2.py` writes `sidecar_path` atomically first, records `sidecar_sha256`, writes `out_path` atomically, and catches late exceptions with an emergency recovery dump before re-raising.
- **`--out` Locked Out on `val_dev` + Sidecar Guard:** Passing `--out` with `--split val_dev` raises `ValueError`; non-overwrite guard checks both `CANONICAL_VAL_DEV_OUT` and `CANONICAL_VAL_DEV_SIDECAR` (`FileExistsError`).
- **Post-Unseal Crash Policy (`VAL_DEV_PREREG.md`):** Completion re-run after an external abort is allowed **only** at unchanged 11-file `LOCK_SHA256.txt` digests and must be logged transparently with checkpoints in `AUDIT 2`.
- **Full End-to-End Test (`scripts/test_val_dev_branch_e2e.py` -> `results/v05_val_dev_branch_e2e_test.json`):** Verified all 5 negative/loader checks (`PermissionError` without `--confirm-audit1-go`, `ValueError` on `--out`, `FileExistsError` on main output & on sidecar, and `load_willow_val_dev_run()` on synthetic temp `willow_val_dev` path) plus full execution of `run_val_dev_audit2.main(["--split", "val_dev", "--confirm-audit1-go"])` redirected to `DEV` cache returning real `List[Path]` objects -> written main + sidecar JSONs with `11/11` lock verified, `40/40` file sizes verified, `0.0` diff, and `overall_go=True`.

### `T12-S12` `[BLOCKING]` — 11-File Lock, Decision Map, `H1` Burst & Order-4 Bounds, Sidecar & Geometry Guard
- **11-File Lock Coverage & Git Provenance:** Added `v02_willow_dev_probe.py`, `v03_willow_hyperedge_tomography.py`, and `v04_willow_audit_polish.py` to `LOCK_SHA256.txt` (`11/11 OK`). `verify_all_locked_digests()` verifies all 11 files at runner startup before reading hardware data, and `git_provenance` logs `git_commit` and `git_track12_dirty`.
- **Binding Decision Map (`VAL_DEV_PREREG.md` §4):** Explicitly commits that `overall_go = H1 and H2 and H3 and H4` binds unconditionally; every failed hypothesis is reported as not confirmed, with zero post-hoc re-tuning.
- **Burst-Aware `H1` (Order-3):** Scores `total_bonf_hits <= 1` across all 8 runs/patch, `avg_mean_g2_clean <= 1.25` and `max_run_mean_g2_clean <= 1.40` on `CLEAN_OR_MILD` runs, and `max_run_mean_g2_burst <= 2.00` + `pooled_burst_emp_q999 <= 12.8` (when pooled `n >= 1000`) on `BURST_ACTIVE` runs. (`DEV`: `4/4` clean `d7 avg=0.9968`, `0` bonf; `4/4` clean `d5 avg=0.9361`, `0` bonf.)
- **Window-Count-Invariant Order-4 `H1` Inflation Bound:** Evaluates `excess_mean_g2_per_window = (avg_mean_g2 - 1.0) / mean_n_windows <= 0.040` and `max_run_abs_mean_w4_hat <= 1.5e-5` (`DEV`: `avg_mean_g2 = 1.3355`, `mean_n_windows = 13.5`, `excess/W = 0.024848 <= 0.040`, `max |mean w4_hat| = 5.38e-6 <= 1.5e-5`, `H1=True`).
- **Per-Motif/Quad/Bootstrap Sidecar:** `dev_dryrun_audit2_results_sidecar.json` (`2.9M`, SHA256-verified in main JSON) saves `g2`, `z`, `w_hat` for all `1236` (`d7`) & `632` (`d5`) Order-3 motifs across 5 estimators + `naive_k3` + `w_si_run`, all `275` Order-4 quads across 4 estimators + `w4_si_run`, and `200` `R43` bootstrap replicates (`d1_boots`, `b2_boots`, `diff_boots`, `r_full`).
- **Per-Run Geometry & File-Size Guards:** Every run asserts `blk["xy"]`, `n_stab`, `bulk_ts == list(range(1, rnd))`, and `len(t_st)` equal the frozen manifest/round layout (`geometry_verified: True`), and `wio.verify_run_file_sizes()` verifies uncompressed `_cd_index.json` byte sizes for all files (`40/40` on `DEV`; checked before/after fetch for `80/80` `VAL_DEV`).

### `T12-S13` `[WORDING]` — Precision & Calibration Scope Corrections
- **Order-4 Controls Are Not Nominally Calibrated (`H1` Is an Inflation Bound):** On `DEV`, `D4_distant_ctrl4` shows `mean G2 = 1.2766–1.4161` (`1` Bonferroni hit `15.275 > 14.010` at `Z/r70`); `H1`'s Order-4 rule is explicitly an inflation bound, and Order-4 hits with `G2 < 20` (affecting `26–35/75` `D2_mixed_SI_eq0`) are not secure at the nominal cutoff (`H3` unaffected).
- **Bursts (`Tail vs Body`):** Stratification preserves tail calibration (`FWER = 0.0` at `2%` and `5%`), whereas control mean bodies inflate mildly (`1.26–1.61` on real `d7/X/r50` injections) and Gate 5's `5%` arm records `calibrated = False` (`q999 = 13.210 > 12.8`) while passing its explicit stress bound (`FWER <= 0.25, mean <= 1.25`).
- **Gate 3 Rare-Event Advantage (`E15`):** Quote the 2-sample power advantage cleanly against unpseudocounted `DMW` (`0.90 vs 0.805`) alongside `pc=0.5` (`0.90 vs 0.73`), and 1-sample (`1.00 vs 0.875–0.89`).
- **`R_{4/3}` Bootstrap Mean (`DEV r50`):** Point estimate vs bootstrap mean: `X/r50` `D1 = 0.7603` (`boot_mean = 0.7579`, `CI [0.7285, 0.7635]`), `B2_quads = 0.2426` (`boot_mean = 0.2400`), `diff = +0.5177` (`boot_mean = +0.5180`); `Z/r50` `D1 = 0.7582` (`boot_mean = 0.7516`, `CI [0.7236, 0.7610]`), `B2_quads = 0.2825` (`boot_mean = 0.2807`), `diff = +0.4757` (`boot_mean = +0.4709`), noting the low-biased percentile interval for `D1`.
- **Minor Corrections Applied/Noted:** `--split dev` parity (`0.000e+00`) is deterministic JSON round-trip verification (not independent reproduction); `CANONICAL_ACT_EDGES` has `14` fixed non-uniform cuts (`0.02..0.20` by `0.02`, then `0.24, 0.28, 0.35, 0.50` -> `15` bins); `load_willow_dev_run()` passes `allow_val_dev=False`; withdrawn Pass-2 `T12-S6` "`+2.5e-4` matching Willow" prose; retain `naive_k3_pearson_r` beside WEFT (`0.8867 vs 0.8538` on `d7/r50` `B1_ClassII`) and print it in `AUDIT 2`; Wagner et al. prior-art note remains unverified until directly read.

---

## 3. Copy-Paste Prompt for Claude Fable (`AUDIT 1`, Pass 3)

```text
Perform AUDIT 1 Pass 3 (read-only diff audit of runner, lock, preregistration, and E2E test) on Track 12 (`WEFT-QEC` v0.5, frozen candidate commit `f03307e383107395fff1a5195a1f294a68fdfe20`) in `~/code/weft-hillclimb`.
Read `docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_1_PASS3.md`, `workspaces/tier2_lab/12_weft_qec/splits/VAL_DEV_PREREG.md`, `workspaces/tier2_lab/12_weft_qec/splits/LOCK_SHA256.txt`, `workspaces/tier2_lab/12_weft_qec/LAB_NOTEBOOK.md` (Entry 008), and the diffs against `54d2522` in `scripts/{willow_io.py,v05_willow_dev_unified.py,run_val_dev_audit2.py,test_val_dev_branch_e2e.py}` plus `results/{v05_val_dev_branch_e2e_test.json,dev_dryrun_audit2_results.json,dev_dryrun_audit2_results_sidecar.json}`.
Verify explicit closure of `T12-S11`, `T12-S12`, and `T12-S13`, `11/11` `LOCK_SHA256.txt` enforcement, `DEV` E2E `--split val_dev` test + `--split dev` round-trip parity, and continued 100% vault seal of `VAL_DEV`/`VAULT_FINAL`/`72Q`/`6804040`/`obs_flips_*`.
If all Pass-3 steers clear cleanly, issue explicit `AUDIT 1 GO` authorizing one-shot `run_val_dev_audit2.py --split val_dev --confirm-audit1-go` for `AUDIT 2`.
```

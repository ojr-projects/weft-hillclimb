# Audit Handoff — Track 12 (`WEFT-QEC`, `12_weft_qec`) — `AUDIT 3` `VAULT_FINAL` Pre-Unseal Check (Route 1)

- **Track:** `12_weft_qec` (`WEFT-QEC`, Brief: [`workspaces/tier2_lab/12_weft_qec/BRIEF.md`](../workspaces/tier2_lab/12_weft_qec/BRIEF.md))
- **Governance Stage:** **`AUDIT 3` Pre-Unseal Check (Route 1)** requesting authorization for one-shot unseal of `VAULT_FINAL` (`r170, r190, r210, r230, r250`) following `AUDIT 2` (`bad2f9f`, [`docs/audit/AUDIT_LOG.md`](AUDIT_LOG.md#L4698-L4778)).
- **Frozen Pre-Unseal Candidate Commit (`origin/main`):** **`ffa32b6c6618234929b6cedad4eb93928728c90c`** (`v0.5` Route 1)
- **Byte-Identity Verification (`git diff f03307e`):** `weft_qec_core.py`, `v02_willow_dev_probe.py`, `v03_willow_hyperedge_tomography.py`, `v04_willow_audit_polish.py`, `v05_willow_dev_unified.py`, `run_val_dev_audit2.py`, and `frozen_dev_manifest_v05.json` are **100% byte-identical** to `f03307e` (`0` diffs).
- **Locked Seal Status:** **`VAULT_FINAL` (`r170..r250`), `72Q`, Sycamore `6804040`, `repetition`, and `obs_flips_{predicted,actual}.b8` remain 100% SEALED** (`shasum -a 256 -c splits/LOCK_VAULT_FINAL_SHA256.txt`: `11/11 OK`; `scratch/tier2_lab/12_weft_qec/` has zero `r170+`/`72Q`/`6804040`/`obs_flips_*` files; `run_vault_final_audit3.py --split vault_final` without `--confirm-audit3-preunseal-go` fails closed with `PermissionError`, exit 1).
- **Internal Pre-Unseal Verifier (`161cb020`, `qec_audit3_preunseal_verifier`):** Audited `vault_guard.py`, `willow_io.py`, `run_vault_final_audit3.py` vs `VAULT_FINAL_PREREG.md` threshold parity, `11/11` `LOCK_VAULT_FINAL_SHA256.txt` `OK`, `0` diffs on the 7 `f03307e` files, `dev_dryrun_audit3_results*.json`, `v05_vault_final_branch_e2e_test.json`, `T12-S16` wording in `HANDOFF_12_WEFT_QEC_AUDIT_2.md` & `STATUS.md` (applying 2 precision tightenings to `T12-S16(e),(f)`), and flagged `AUDIT_STATE.md` line 22 (fixed alongside this submission).

---

## 1. Frozen 11-File Lock & Pre-Unseal Artifacts (`splits/LOCK_VAULT_FINAL_SHA256.txt`)

| Artifact | Role | SHA256 Digest |
|---|---|---|
| `splits/SPLIT_PROTOCOL.md` | Disjoint cycle-run `DEV` / `VAL_DEV` / `VAULT_FINAL` split protocol *(1/11, unchanged)* | `dd1178221ec19d16428039d5c33a29d581d00385ca8b054afd165ffaf61ee6c1` |
| `splits/VAULT_FINAL_PREREG.md` | Pre-registered Route 1 protocol (`r170..r250`, `_cd_index.json` metadata, `H1,H3,H4`, `H2` withdrawn) *(2/11)* | `20a2b21d53556a7406cfeb22c1feb02216ef7ee4917faf16161a064076ed5555` |
| `scripts/vault_guard.py` | Existing `DEV`/`VAL_DEV` guards + `assert_vault_final_unlocked()` (`72Q`/`6804040`/`obs_flips_*` blocked even unlocked) *(3/11)* | `899818240312b6bf6093c6b2b61d38e81cb1967b712a6680fa2af22781c1123f` |
| `scripts/willow_io.py` | `load_willow_dev_run` (`allow_val_dev=False`), shared atomic fetcher/loader + `VAULT_FINAL` APIs *(4/11)* | `c3fd2d8ed8b4ee81f8e1a8ab046649c96137e8eff909f43891796427bf945055` |
| `scripts/weft_qec_core.py` | **Byte-identical to `f03307e`** *(5/11)* | `7485b13568314d90c09b0a8fe6404552aa92de195b0c04baf3efbb103b5f7114` |
| `scripts/v02_willow_dev_probe.py` | **Byte-identical to `f03307e`** *(6/11)* | `df6242218cf0c31b7e3e0a90d4d625adebf890be6628a52bd0cf5203f5e610e0` |
| `scripts/v03_willow_hyperedge_tomography.py` | **Byte-identical to `f03307e`** *(7/11)* | `9b141b3bcb4c257338ab2f611bd4f0818f2dff7a2a7eea801c490b6f44823d62` |
| `scripts/v04_willow_audit_polish.py` | **Byte-identical to `f03307e`** *(8/11)* | `63c87f2689943a4bcd9e733e5980a77c6de0baf0915d36120e10fdc9233afe6f` |
| `scripts/v05_willow_dev_unified.py` | **Byte-identical to `f03307e`** *(9/11)* | `f5c2eb9804b6131799f2957c3ff2d8f09e25e7d13624711e500a0e538a02c3d3` |
| `scripts/run_vault_final_audit3.py` | Locked Route 1 `VAULT_FINAL` runner (`overall_go = H1 and H3 and H4`, `rA=r170`, 11-file lock check) *(10/11)* | `bdbbe58999c20c2ebcd0134090e4ef5ad8aca52e6d2f87dc6bac04075019b55a` |
| `results/frozen_dev_manifest_v05.json` | **Byte-identical to `f03307e`** *(11/11)* | `7d897f9da4ac317912d829f288eb24d82bed912794ae24d781927b7134ddbfcf` |
| `splits/LOCK_VAULT_FINAL_SHA256.txt` | `11/11 OK` verification lock | `2c022d56cc475c68189293cc0530a64ec5a53e2f496b52f4ac3ba565169a613c` |
| `scripts/test_vault_final_branch_e2e.py` | E2E test of `--split vault_final --confirm-audit3-preunseal-go` + 6 negative/loader/external checks | `15c8ce218b1ab4ff6ff88482185e22d9ab58abf7e1f402e4fab6bbb7535b1bb8` |
| `results/dev_dryrun_audit3_results.json` | `--split dev` dry-run output (`610.0s`, `max_diff=0.0`, `overall_go: true`) | `c8c3f338378891e1c06b30590233d115a05dc231e5116baf54b348df62481cbe` |
| `results/dev_dryrun_audit3_results_sidecar.json` | `--split dev` Route 1 sidecar (`2.92 MB < 50 MB`) | `b186286fe06b2ed05a3652700ac2f5a7bb0e0f0e229c97d5848d4ef1eada0a49` |
| `results/v05_vault_final_branch_e2e_test.json` | Regenerated E2E test summary JSON (`passed: true`, `592.8s`) | `3ebe84b2efa17808e58f7c3eed0096beebc258467787c36c90628dbf40102a3c` |

---

## 2. Explicit Compliance Ledger (`T12-S15` `[BLOCKING]` & `T12-S16` `[WORDING]`)

1. **`T12-S15(a)`–`(b)` (`H2` Retired & Claims Withdrawn):** `VAULT_FINAL_PREREG.md` §1 and `run_vault_final_audit3.py` explicitly record that `H2` failed on `VAL_DEV` (`d7 Class I` in 3 of 4 rounds), withdraw any claim that `d7 Class I` weights are stable at `r >= 0.90` across separate acquisitions, and keep `d5` (`16/16`) and `d7 Class II` (`8/8`) scoped strictly as sub-results.
2. **`T12-S15(c)` (`VAULT_FINAL` Pre-Registration Terms):**
   - **Confirmatory family:** **`{H1, H3, H4}`**; **unchanged `O3` (`H1`), `H3`, and `H4` bounds**, **strictly tightened `H1` Order-4 inflation bound** (`avg_mean_g2 <= 1.60` **AND** `excess/W <= 0.040` **AND** `max |mean w4_hat| <= 1.5e-5`), and **all frozen indices unchanged** (`frozen_dev_manifest_v05.json` byte-identical to `f03307e`).
   - **Named primary `H3` round:** **`r170`** (`X/r170` & `Z/r170`) declared in advance (`W = 41, 46, 51, 56, 61` for `r170..r250`, `n_shots = 50,000`, `100/100` ZIP central-directory entries verified in `_cd_index.json`).
   - **Binding verdict rule, abort policy & crash policy:** `overall_go = H1 and H3 and H4` binds unconditionally; `allow_nan=False` aborts intentionally without re-running; post-unseal crash completion allowed only at unchanged 11-file lock digests; one-shot guards reject `--out` and refuse if either canonical output or sidecar exists.
3. **`T12-S15(d)` (Route 1 Selected by O.J.R.):** Route 1 chosen: `H2` leaves the confirmatory family (`"WITHDRAWN_POST_VAL_DEV_DESCRIPTIVE_ONLY"`, `confirmatory_gated: false`); cross-basis correlations (`weft`, `dmw`, `naive_k3_pearson_r`) stay logged descriptively in JSON/sidecar.
4. **`T12-S15(e)` (O.J.R. Authorization):** `VAULT_FINAL` remains 100% sealed pending both Fable Pre-Unseal `GO` and O.J.R.'s launch signal.
5. **`T12-S16` `[WORDING]` Applied:** All 6 wording edits `(a)`–`(f)` applied cleanly across [`docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_2.md`](HANDOFF_12_WEFT_QEC_AUDIT_2.md), [`AUDIT_STATE.md`](../AUDIT_STATE.md#L22), and [`workspaces/tier2_lab/12_weft_qec/STATUS.md`](../workspaces/tier2_lab/12_weft_qec/STATUS.md).

---

## 3. Copy-Paste Prompt for Claude Fable (`AUDIT 3` Pre-Unseal Check)

```text
Perform AUDIT 3 Pre-Unseal Check (read-only) on Track 12 (`WEFT-QEC` v0.5 Route 1, frozen pre-unseal commit `ffa32b6c6618234929b6cedad4eb93928728c90c`, lock `2c022d56cc475c68189293cc0530a64ec5a53e2f496b52f4ac3ba565169a613c`) in `~/code/weft-hillclimb`.
Read `docs/audit/HANDOFF_12_WEFT_QEC_VAULT_PREUNSEAL.md`, `workspaces/tier2_lab/12_weft_qec/splits/VAULT_FINAL_PREREG.md`, `workspaces/tier2_lab/12_weft_qec/splits/LOCK_VAULT_FINAL_SHA256.txt`, the updated `docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_2.md` + `AUDIT_STATE.md` (Track 12 row), and scripts `scripts/{vault_guard.py,willow_io.py,run_vault_final_audit3.py,test_vault_final_branch_e2e.py}` against `results/{dev_dryrun_audit3_results.json,dev_dryrun_audit3_results_sidecar.json,v05_vault_final_branch_e2e_test.json}`.
Verify: (1) full compliance with `T12-S15(a)`–`(d)` and `T12-S16(a)`–`(f)`, (2) `11/11` lock integrity and byte-identity of unchanged `f03307e` files (`weft_qec_core.py`, `v02`–`v05`, `frozen_dev_manifest_v05.json`), (3) fail-closed guards blocking `VAULT_FINAL` without flag and permanently blocking `72Q`/`6804040`/`repetition`/`obs_flips_*`, and (4) `VAULT_FINAL` (`r170..r250`) remains 100% sealed.
If clean, issue explicit `AUDIT 3 PRE-UNSEAL GO` authorizing one-shot `run_vault_final_audit3.py --split vault_final --confirm-audit3-preunseal-go` (subject to O.J.R. authorization).
```

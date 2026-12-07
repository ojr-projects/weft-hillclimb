# Vault Split Protocol — Track `12_weft_qec` (`WEFT-QEC`)

- **Locked Date:** 2026-12-07 (prior to downloading or reading any real hardware bytes)
- **Primary Source Dataset:** Google Quantum AI Willow 105-qubit surface code (`10.5281/zenodo.13273331`, archive `google_105Q_surface_code_d3_d5_d7.zip`, `5,716,907,033` bytes; 14 patches × 2 bases (`X`, `Z`) × 15 cycle-count acquisition runs).
- **Split Unit:** Disjoint hardware acquisition cycle-count runs (`r*`), ensuring independent experimental acquisition runs across `DEV`, `VAL_DEV`, and `VAULT_FINAL`.

---

## 1. Disjoint Split Assignments (`google_105Q_surface_code_d3_d5_d7.zip`)

| Split Tier | Cycle-Count Runs | Access Policy |
|---|---|---|
| **`DEV`** | `r01, r10, r13, r30, r50, r70` | **OPEN** for `v0.2` exploratory hardware-vs-DEM discovery, motif design, and cross-run/cross-basis checks (`d7_at_q6_7`, `d5_at_q4_7`, etc.). |
| **`VAL_DEV`** | `r90, r110, r130, r150` | **SEALED** throughout `SANDBOX` & `AUDIT 1`. Unsealed once only in `CONFIRMATORY AUDIT 2`. |
| **`VAULT_FINAL`** | `r170, r190, r210, r230, r250` | **SEALED** throughout `SANDBOX`, `AUDIT 1`, & `AUDIT 2`. Unsealed once only in `CONFIRMATORY AUDIT 3`. |

### External Cross-Chip Replication Vaults (SEALED)
- `google_72Q_surface_code_d3_d5_set1.zip` (`zenodo.13273331`) — **SEALED**
- `google_72Q_surface_code_d3_d5_set2.zip` (`zenodo.13273331`) — **SEALED**
- `google_72Q_repetition_code_d29.zip` (`zenodo.13273331`) — **SEALED**
- Sycamore `google_qec3v5_experiment_data.zip` (`zenodo.6804040`) — **SEALED**

---

## 2. Physical & Programmatic Enforcement
1. **Range-Fetch Exclusion:** `scripts/willow_io.py` extracts ONLY `DEV` runs via HTTP Range requests into gitignored `scratch/tier2_lab/12_weft_qec/willow_dev/`. Held-out `VAL_DEV` and `VAULT_FINAL` runs are never downloaded during `SANDBOX`.
2. **First-Line Parser Guard (`scripts/vault_guard.py`):** Every downloader and loader calls `vault_guard.assert_dev_only(path)` before any HTTP request or file read, raising `PermissionError` immediately on any `VAL_DEV`, `VAULT_FINAL`, or external-vault token.
3. **Scope Exclusion (`AGENTS.md` §2.1):** `obs_flips_predicted.b8` and `obs_flips_actual.b8` are never downloaded or analyzed (`WEFT-QEC` strictly characterizes physical syndrome correlations vs. circuit DEMs, zero decoder auditing).
4. **Integrity Seal:** SHA256 hashes of this protocol and `scripts/vault_guard.py` are locked in `LOCK_SHA256.txt`.

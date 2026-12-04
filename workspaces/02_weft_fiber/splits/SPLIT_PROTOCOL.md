# Held-Out Split & Vault Seal Protocol — `02_weft_fiber` (`WEFT-Fiber`)

> **Locked Date:** 2026-12-04 (BEFORE downloading or inspecting any real sequencing reads from `PRJNA1203351`!)
> **Split Manifest:** [`split_manifest.json`](split_manifest.json)
> **Manifest SHA256:** `318867305996542d950bb61d4f29b4036ffa0c39e6508a8f41d1d0562bc83b4a`

---

## 1. Disjoint-Locus Three-Vault Split (`PRJNA1203351` Targeted `DAF-seq`)

Splits are partitioned strictly by **disjoint genomic loci** so zero DNA fibers, zero reference sequences, and zero regulatory architectures overlap across vaults. Every vault includes paired `GM12878` vs `K562` targeted multi-kb datasets (`>= 2,000–10,000` fibers/locus).

| Vault | Status During `SANDBOX` | Disjoint Loci | Runs Included | Permitted Use |
|---|---|---|---|---|
| **`DEV`** | **OPEN (`SANDBOX`)** | `NAPA`, `WASF1`, `C1`, `C2` *(4 loci)* | `SRR31836999`–`SRR31837004` (Revio `0.25/1/4 uM` `SsDddA` titration, 10 & 20 min), `SRR33130903` (`NAPA` Untreated control), `SRR34300034`–`35`, `39`–`40` (`GM12878`), `SRR34300548`–`49`, `53`–`54` (`K562`) | Open `SANDBOX` development (`v0.2+`), enzyme-titration null calibration, strand-consistency checks, windowing & `dd` tuning |
| **`VAL_DEV`** | **PHYSICALLY SEALED** | `C3`, `C4`, `TCL1A` *(3 loci)* | `SRR34300031`, `37`, `38` (`GM12878`), `SRR34300545`, `51`, `52` (`K562`) | **UNTOUCHED** until `AUDIT 1` clears. First unseen replication test before `AUDIT 2`. |
| **`VAULT_FINAL`** | **PHYSICALLY SEALED** | `C5`, `NDP`, `UBA1`, `SLC39A4` *(4 loci)* | `SRR34300032`, `33`, `36`, `SRR34300546`, `47`, `50`, `SRR33130343`, `45`–`49`, `51`, `SRR33130898`–`902`, `904` | **UNTOUCHED** until `AUDIT 2` clears. Single-shot confirmation before `AUDIT 3`. |

---

## 2. Mandatory Enforcement Rules
1. **Physical Non-Download During `SANDBOX`:** No `VAL_DEV` or `VAULT_FINAL` run may be downloaded into `scratch/02_weft_fiber/` during `SANDBOX`.
2. **First-Line Parser Exclusion Guard:** Every script touching real data MUST call `vault_guard.assert_dev_only(run_id, locus)` (verifying `split_manifest.json` SHA256 intact and rejecting any non-`DEV` run or locus) as the **very first statement** of every downloader and parser loop.
3. **Immutable Lock:** `split_manifest.json` may NEVER be modified after `DEV` reads are downloaded.

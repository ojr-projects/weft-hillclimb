# Split, Data Seals & `VAL_DEV` Pre-Registration Protocol (`04_weft_scalefree` — `WEFT-ScaleFree`)

> **Provenance & Dated Amendments (`AUDIT 1` `T04-S9`, `T04-S12`):**
> - **2026-12-04 (`b0ab040`):** Initial Arm-1B (`Psph` vs `DC3000`/`BC`/`kp`) and HARPE DPR (`salt = "weft_scalefree_harpe_v1"`) salted-hash split rules committed alongside `v0.1` smoke results.
> - **2026-12-04 (`ddfe5ab`):** Wong 2018 5'SS MPSA (`salt = "weft_scalefree_wong2018_v1"`) salted-hash split rule committed alongside `v0.2` results.
> - **2026-12-04 (Pass-2 Amendment, `v0.4`):** Added exact raw input file SHA256 checksums, expected `DEV` row counts, partial-BED disclosure for Arm-1B, and the operational pre-registered `VAL_DEV` analysis plan (`§4`) prior to any `VAL_DEV` unsealing.
> - `VAL_DEV` and `VAULT_FINAL` remain **physically and code-sealed** throughout `SANDBOX` and `AUDIT 1`. Every parser script enforces a **first-line vault exclusion guard**.

---

## 1. Dataset A — `weft-microbe` Arm 1B (`Dorado WGA` Unmethylated DNA Negative Control)
Inherits strain-level vault boundaries from `weft-microbe/KILL_REPORT.md`:
- **`DEV` (Open in `SANDBOX`):** *P. syringae* 1448A `Psph` (`NC_005773.3`, `+`-strand A-sites, thinned at $d_{\text{thin}} = 100\text{ bp}$, subsampled to `N = 15,000`).
  - **Partial-BED Disclosure (`T04-S10`):** The staged `DEV` file is the 112 MB partial download `scratch/04_weft_scalefree/arm1b/Psph_WGA_Dorado.bed.part` (covering `NC_005773.3:1..2,603,920`, ~44% of the chromosome, `23,647` thinned sites, `15,000` used).
  - `Psph_WGA_Dorado.bed.part` SHA256: `166cabd18369f00dba5aa7a8b92cd4b7fe1c7c363650c6e82f95d80ccaa93894`
  - `Psph.fna.gz` SHA256: `d29a8266d2ff393761afd48fb8f4bf599374b4f5dd86e37a7a8836427d8385e4`
- **`VAL_DEV` (SEALED):** *P. syringae* `DC3000` (`DC3000WGA_Dorado.bed`) — **not downloaded or opened in `SANDBOX` / `AUDIT 1`**; SHA256 will be recorded upon download during `AUDIT 2`.
- **`VAULT_FINAL` (SEALED):** `BC` and `kp` strains (`BCWT`, `BCWGA`, `kp_wgs`, `kp_wga`) — **not downloaded or opened**.
- **First-Line Parser Guard:** Abort immediately if any input path or chromosome token matches `("DC3000", "BCWT", "BCWGA", "kp_wgs", "kp_wga", "NC_004578")`.

---

## 2. Dataset B — `HARPE DPR` (`+17..+35` Randomized Synthetic Promoters)
Read-only raw files at `/home/oliver/code/weft-audit/data/raw/harpe/`:
- `GSM4144994_DPR_cell_rep1.txt.gz` SHA256: `6e6c1cd8656f51d49c4cb26c379e09c0398472bb6f9379efd69ab60ca93bc02d`
- `GSM4144995_DPR_cell_rep2.txt.gz` SHA256: `5ec2c9358e31ff668cd04a6c53b829e0ee92eb601ff004bfd1811d977ec02964`
- **Deterministic Salted-Hash Split (`salt = "weft_scalefree_harpe_v1"` — independent of `weft-audit`'s `121,930` split):**
  `bucket = int(sha256(f"{salt}:{seq}".encode("utf-8")).hexdigest()[:8], 16) % 4`
  - **`DEV` (`bucket in {0, 1}`):** `N_dev = 213,416` paired rep1+rep2 sequences (`252,858` rep1 vault rows skipped).
  - **`VAL_DEV` (`bucket == 2`):** **SEALED** (`if bucket >= 2: continue` on line 1 of both rep1/rep2 loops).
  - **`VAULT_FINAL` (`bucket == 3`):** **SEALED** (`if bucket >= 2: continue`).

---

## 3. Dataset C — `Wong 2018` 5'SS MPSA (`psi_9nt.txt`, Bounded Saturated PSI $\in [0, 1]$)
Read-only raw file at `/home/oliver/data/weft_shared/wong2018_loci/psi_9nt.txt`:
- `psi_9nt.txt` SHA256: `c86059ef2d89179f04a604b5a730751c3f55fbb7e918c33593427245350f3984`
- **Deterministic Salted-Hash Split (`salt = "weft_scalefree_wong2018_v1"`):**
  `bucket = int(sha256(f"{salt}:{ss}".encode("utf-8")).hexdigest()[:8], 16) % 4`
  - **`DEV` (`bucket in {0, 1}`):** `16,397` vault rows skipped; canonical `GU` finite `DEV` counts: `brca2_9nt_GU = 8,093`, `smn1_9nt_GU = 7,827`, `ikbkap_9nt_GU = 8,066`.
  - **`VAL_DEV` (`bucket == 2`):** **SEALED** (`if bucket >= 2: continue` on line 1).
  - **`VAULT_FINAL` (`bucket == 3`):** **SEALED** (`if bucket >= 2: continue`).

---

## 4. Operational Pre-Registered `VAL_DEV` Replication Plan (`AUDIT 2`, `T04-S9`)
Executed **only after `AUDIT 1` clears**, on the frozen `v0.4` engine (`scalefree_engine.py`, `acm_cone.py`, `acm_cone_3way.py`) with `VAL_DEV` (`bucket == 2` / `DC3000`) unsealed once and `VAULT_FINAL` remaining strictly sealed:

| ID | Dataset (`VAL_DEV`) | Primary Confirmatory Endpoint & Test | Pre-Registered Success Criterion |
|---|---|---|---|
| **H1** | **HARPE DPR** (`bucket == 2`, raw score, zero `log()`) | Exact $4\times 4$ `ACM-L2(env)` (`B = 300`, WEFT LD-balanced) across all 171 pairs, testing replication of the frozen top-10 `DEV`-certified pairs `[[17,18],[18,19],[27,29],[29,30],[30,31],[26,27],[19,20],[34,35],[31,32],[32,33]]` + comparator vs. raw `Carlson_2x2`. | `>= 8/10` frozen top-10 pairs replicate at `ACM-L2(env) FWER <= 0.05`, AND total `ACM-L2(env)` hits `>` raw `Carlson_2x2` hits. |
| **H2** | **Wong 2018 `smn1_9nt_GU`** (`bucket == 2`) | Exact $4\times 4$ `ACM-L2(env)` (`B = 300`, WEFT LD-balanced) across all 21 pairs, testing replication of the frozen 6 `DEV`-certified pairs `[[3,4],[-2,-1],[5,6],[-3,-1],[-3,3],[-3,-2]]`. | `>= 3/6` frozen pairs replicate at `ACM-L2(env) FWER <= 0.05` (accounting for ~2× smaller `VAL_DEV` $N \approx 3,900$), AND total `ACM-L2(env)` hits `>=` raw `Carlson_2x2` hits. |
| **H3** | **HARPE DPR & Wong `brca2_GU` / `smn1_GU`** (`bucket == 2`) | Strictly out-of-sample `VAL_DEV` nested-CV $R^2$ (using the identical `run_v04_real_dev.py` inner-CV ridge + monotone I-spline pipeline) comparing `M2_SIM_O1`, `M3_all_O2`, `M4_O2_plus_3mer_counts`, `M5_O2_plus_all_cand_O3`, and `M6_rand_O3`. | `ΔR²(M3_all_O2 - M2_SIM_O1) > 0.05` on all 3 contexts, AND `ΔR²(M5_all_cand_O3 - M3_all_O2) > 0.01` on HARPE & `smn1_GU`. |
| **H4** | **Arm-1B `DC3000WGA_Dorado`** (`VAL_DEV` strain, 231 outer offsets, `N = 15,000` thinned, zero `log()`) | Tier-1 `ACM-L2(env)` (`B = 250`, WEFT LD-balanced) vs. oracle-fail `WEFT_ANOVA_raw`. | Oracle-fail `WEFT_ANOVA_raw >= 10/231` while Tier-1 **`ACM-L2(env) == 0/231`** (`FWER <= 0.05`). |

- **Step-Down Cap Policy on `VAL_DEV`:** `GE-WEFT Step-Down` uses `max_absorbed_pairs = 35, batch_top_k = 15` on HARPE (explicitly reporting `absorbed`, `cap_scan`, `capped`, `converged`) and `max_steps = 21, batch_top_k = 1` on Wong.
- **Multiplicity Across `H1`–`H4`:** Report each primary hypothesis pass/fail explicitly (all 4 must pass for full `AUDIT 2` confirmation).
- **Explicitly Exploratory (Non-Confirmatory on `VAL_DEV`):** HARPE 17-contiguous `ACM3_pair` (`plugin`-only on `DEV`), `ikbkap_9nt_GU` Order-3 `[-1,+3,+5]` (`9/64` interior-active cells on `63.5%` floor), HARPE `GE-WEFT` cap-scan pairs beyond the 35 absorbed pairs, and Arm-1B Tier-2 `GE-WEFT` hits.

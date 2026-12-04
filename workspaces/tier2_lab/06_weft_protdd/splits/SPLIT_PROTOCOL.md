# Split & Vault Protocol (`06_weft_protdd` — `WEFT-ProtDD`)

> **Locked BEFORE touching any real biological dataset (`AGENTS.md` §2.6).**
> `VAL_DEV` and `VAULT_FINAL` remain **physically sealed** throughout `SANDBOX` (`v0.1`–`v0.5`). Every parser script enforces a **first-line vault exclusion guard**.

---

## 1. Dataset A — `Phillips et al. (eLife 2021)` `CR9114` Combinatorial Library ($2^{16} = 65,536$)
Traits: H1 (`H1_mean`), H3 (`H3_mean`), FluB (`FluB_mean`) binding affinities (`-log10 Kd`) measured across the 16-mutation somatic-to-germline library.
- **Deterministic Genotype-Hash Split (`salt = "weft_protdd_cr9114_v1"`):**
  For each 16-bit genotype string `geno` (e.g. `"010011..."`), compute `bucket = int(sha256(f"{salt}:{geno}".encode()).hexdigest()[:8], 16) % 4`:
  - **`DEV` (`bucket in {0, 1}`, ~50%, ~32,768 variants):** Open for `SANDBOX` discovery & calibration.
  - **`VAL_DEV` (`bucket == 2`, ~25%, ~16,384 variants):** **SEALED** — excluded on line 1 of every parser loop (`if bucket >= 2: continue`).
  - **`VAULT_FINAL` (`bucket == 3`, ~25%, ~16,384 variants):** **SEALED** — excluded on line 1 of every parser loop (`if bucket >= 2: continue`).

## 2. Dataset B — `Makowski et al. (Nat Commun 2022)` `Emibetuzumab` Combinatorial Library ($6^8$)
Traits: Antigen binding affinity vs. non-specific binding / polyreactivity (FACS-sorted High/Low or continuous enrichment scores across 8 CDR positions).
- **Deterministic Variant-Hash Split (`salt = "weft_protdd_emi_v1"`):**
  For each 8-residue CDR variant string `seq`, compute `bucket = int(sha256(f"{salt}:{seq}".encode()).hexdigest()[:8], 16) % 4`:
  - **`DEV` (`bucket in {0, 1}`, ~50%):** Open for `SANDBOX` discovery & calibration.
  - **`VAL_DEV` (`bucket == 2`, ~25%):** **SEALED** — excluded on line 1 of every parser loop (`if bucket >= 2: continue`).
  - **`VAULT_FINAL` (`bucket == 3`, ~25%):** **SEALED** — excluded on line 1 of every parser loop (`if bucket >= 2: continue`).

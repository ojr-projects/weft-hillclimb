# Split & Vault Protocol (`04_weft_scalefree` — `WEFT-ScaleFree`)

> **Locked BEFORE touching any real biological dataset (`AGENTS.md` §2.6).**
> `VAL_DEV` and `VAULT_FINAL` remain **physically sealed** throughout `SANDBOX` (`v0.1`–`v0.5`). Every parser script enforces a **first-line vault exclusion guard**.

---

## 1. Dataset A — `weft-microbe` Arm 1B (`Dorado WGA` Unmethylated DNA Negative Control)
Inherits exact strain-level vault boundaries from `weft-microbe/KILL_REPORT.md`:
- **`DEV` (Open in `SANDBOX`):** *P. syringae* 1448A `Psph` (`NC_005773.3`, `Psph_WGA_Dorado.bed`, `+`-strand A-sites, thinned at $d_{\text{thin}} = 100\text{ bp}$).
- **`VAL_DEV` (SEALED):** *P. syringae* `DC3000` (`DC3000WGA_Dorado.bed`) — **NEVER downloaded or opened in `SANDBOX`**.
- **`VAULT_FINAL` (SEALED):** `BC` and `kp` strains (`BCWT`, `BCWGA`, `kp_wgs`, `kp_wga`) — **NEVER downloaded or opened in `SANDBOX`**.
- **First-Line Parser Guard:** Abort immediately if any input path or chromosome token matches `("DC3000", "BCWT", "BCWGA", "kp_wgs", "kp_wga", "NC_004578")`.

## 2. Dataset B — `HARPE DPR` (`+17..+35` Randomized Synthetic Promoters, Positive Control)
Already staged locally read-only at `/home/oliver/code/weft-audit/data/raw/harpe/GSM4144994_DPR_cell_rep1.txt.gz` & `GSM4144995_DPR_cell_rep2.txt.gz`.
- **Deterministic Sequence-Hash Split (`salt = "weft_scalefree_harpe_v1"`):**
  For each 19-bp DPR sequence `seq`, compute `bucket = int(sha256(f"{salt}:{seq}".encode()).hexdigest()[:8], 16) % 4`:
  - **`DEV` (`bucket in {0, 1}`, ~50%):** Open for `SANDBOX` development and positive-control partitioning.
  - **`VAL_DEV` (`bucket == 2`, ~25%):** **SEALED** — excluded on line 1 of every parser loop (`if bucket >= 2: continue`).
  - **`VAULT_FINAL` (`bucket == 3`, ~25%):** **SEALED** — excluded on line 1 of every parser loop (`if bucket >= 2: continue`).

## 3. Dataset C — `Wong 2018` 5'SS MPSA (`psi_9nt.txt`, Bounded Saturated PSI $\in [0, 1]$)
Already staged locally read-only at `/home/oliver/data/weft_shared/wong2018_loci/psi_9nt.txt` ($32,768 = 4^7 \times 2$ combinatorial 9-nt 5' splice sites across 3 minigene contexts: `brca2_9nt`, `ikbkap_9nt`, `smn1_9nt`).
- **Deterministic Sequence-Hash Split (`salt = "weft_scalefree_wong2018_v1"`):**
  For each 9-nt 5'SS sequence `ss`, compute `bucket = int(sha256(f"{salt}:{ss}".encode("utf-8")).hexdigest()[:8], 16) % 4`:
  - **`DEV` (`bucket in {0, 1}`, ~50%, ~16,384 sequences):** Open for `SANDBOX` development, Order-2 / Order-3 partitioning, and held-out `DEV` CV $\Delta R^2$.
  - **`VAL_DEV` (`bucket == 2`, ~25%, ~8,192 sequences):** **SEALED** — excluded on line 1 of every parser loop (`if bucket >= 2: continue`).
  - **`VAULT_FINAL` (`bucket == 3`, ~25%, ~8,192 sequences):** **SEALED** — excluded on line 1 of every parser loop (`if bucket >= 2: continue`).
- **First-Line Parser Guard:** Abort or skip immediately if `wong_bucket(ss) >= 2`. Never inspect `VAL_DEV` or `VAULT_FINAL` summary statistics or predictions during `SANDBOX`.

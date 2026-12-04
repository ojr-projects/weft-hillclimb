# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — Track 07 (`WEFT-Radon`)

> **Governance (`AGENTS.md` §2.6):** Defined and locked BEFORE inspecting any real biological data. Every real-data parser in `workspaces/tier2_lab/07_weft_radon/scripts/` MUST enforce the `DEV`-only first-line parser guard throughout `SANDBOX`, keeping `VAL_DEV` and `VAULT_FINAL` physically sealed.
> **Zero Vault Overlap with `weft-microbe`:** Strictly preserves every `weft-microbe` vault seal (*C. vibrioides*, *V. natriegens*, and *B. subtilis* `block_id % 5 ∈ {3, 4}`).

---

## 1. Pillar-Specific Split Definitions

### Pillar A — Bacterial 3'-End `Rend-seq` Rescue (`GEO GSE95211`)
- **`DEV` (OPEN IN SANDBOX):** *Escherichia coli* K-12 MG1655 (`GSM2500131`, `NC_000913.3`) — aligned with `weft-microbe/splits/p2a_dev_manifest.tsv` (`N = 1,348` thinned 3'-ends).
- **`VAL_DEV` (SEALED IN SANDBOX):** *Bacillus subtilis* 168 (`GSM2500127`, `NC_000964.3`), strictly restricted to non-vault blocks `block_id % 5 ∈ {0, 1, 2}` with 5-kb boundary buffers.
- **`VAULT_FINAL` (SEALED — NEVER EXTRACTED):** *Caulobacter vibrioides* (`GSM2971251`) and *Vibrio natriegens* (`GSM2971249`).

### Pillar B — Causal Perturbation `dd` (`WT vs ΔnusA` `Term-seq`, `GEO GSE67058` / `GEO GSE154522`, *B. subtilis* 168)
Sites on `NC_000964.3` are partitioned into disjoint 100-kb genomic blocks (`block_id = pos // 100_000`) with 5-kb boundary exclusion buffers (`5_000 <= pos % 100_000 < 95_000`):
- **`DEV` (OPEN IN SANDBOX):** `block_id % 5 ∈ {0, 1}` (~40% of genome, less buffers).
- **`VAL_DEV` (SEALED IN SANDBOX):** `block_id % 5 == 2` (~20% of genome, less buffers).
- **`VAULT_FINAL` (SEALED):** `block_id % 5 ∈ {3, 4}` (~40% of genome — matches `weft-microbe` seal identically).
- **Mandatory First-Line Parser Guard:**
  ```python
  block_id = pos // 100_000
  if (block_id % 5) not in (0, 1) or not (5_000 <= (pos % 100_000) < 95_000):
      continue  # VAULT_FINAL & VAL_DEV SEALED IN SANDBOX
  ```

### Pillar C — Crossing-Stem Pseudoknots / Viral PRF (`Mikl 2020`, `GEO GSE145684`, if staged)
Partitioned strictly by viral backbone / locus homology cluster via `h = int(sha256(f"weft_radon_v02:{cluster_id}".encode()).hexdigest()[:8], 16) % 100`:
- **`DEV` (OPEN IN SANDBOX):** `h < 50`
- **`VAL_DEV` (SEALED IN SANDBOX):** `50 <= h < 75`
- **`VAULT_FINAL` (SEALED):** `75 <= h < 100`

---

## 2. Seal Status & Audit Log
- **Protocol Locked:** 2026-12-04 (prior to any real biological download or analysis in `07_weft_radon`)
- **`VAL_DEV` Status:** `SEALED`
- **`VAULT_FINAL` Status:** `SEALED`

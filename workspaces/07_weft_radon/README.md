# Workspace 07 — `WEFT-Radon` (Chat 8 Exclusive Write Space)

- **Owner:** Chat 8 — Promoted Tier-1 Track (`tracks/07_weft_radon.md`, promoted from `tier2_lab` after passing both the 4-null + pseudoknot `v0.1` synthetic gate and the `RNAfold`-blind `v0.2` real `DEV` gate at commit `388928b`).
- **Write Scope:** **ONLY** edit/create files inside `workspaces/07_weft_radon/` (plus `docs/audit/HANDOFF_07_WEFT_RADON_AUDIT_<N>.md` when self-submitting to Claude Fable). Scratch files go in `scratch/07_weft_radon/` (gitignored; pre-populated with `NC_000913.2.fna` and `GSE67058_terminators.txt.gz`).
- **Read Scope:** Freely read `tracks/`, `TRIAGE.md`, and sibling workspaces (`01_weft_skeleton/`, `02_weft_fiber/`, `03_weft_repair/`, `04_weft_scalefree/`, `05_weft_ribo/`, `06_weft_protdd/`, `tier2_lab/`) — **never edit sibling workspaces or shared root docs during concurrent runs**.
- **Workstation Courtesy Cap (`AGENTS.md` §4):** With up to 8 concurrent chats sharing this WSL2 host, cap processes to **`<= 2` CPU threads** (`OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2`), **`< 2 GB` RAM**, and serialize all git writes with `flock -w 60 /tmp/weft-hillclimb-git.lock` staging **only** explicit `workspaces/07_weft_radon/` paths.
- **Directory Map:**
  - `STATUS.md` — Live mode, version, vault status, and next `v0.3` action.
  - `LAB_NOTEBOOK.md` — Exclusive iteration log (`v0.2 → v0.3 → ...`).
  - `scripts/` — `radon_v01_gate.py` (Centered LOO-Boltzmann Radon-Amari with 4-way `markov_buf=3`, bulge blur, unsupervised U-tail mask, exact 2-term cohort delta-method IF, cohort-band Pass-2 pseudoknots, ViennaRNA 2.8.0 null-hallucination audit), `radon_v02_dev_smoke.py` (*E. coli* `Rend-seq` rescue + `s=3` `RNAfold`-forbidden tetraloop audit + *B. subtilis* `GSE67058` `DEV`).
  - `results/` — Post-review `v01_radon_gate.json` and `v02_radon_dev_smoke.json`.
  - `splits/SPLIT_PROTOCOL.md` — Locked `DEV / VAL_DEV / VAULT_FINAL` vault seals inheriting all `weft-microbe` seals (*C. vibrioides*, *V. natriegens*, and *B. subtilis* `block_id % 5 ∈ {3, 4}` remain physically sealed throughout `SANDBOX`).

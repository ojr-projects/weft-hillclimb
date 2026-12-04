# Workspace 05 — `WEFT-Ribo` (Chat 7 Exclusive Write Space)

- **Owner:** Chat 7 — Promoted Tier-1 Track (`tracks/05_weft_ribo.md`, promoted from `tier2_lab` after passing both synthetic Gate A and real yeast RNase I `GSE89704` `DEV` Gate B at commit `388928b`).
- **Write Scope:** **ONLY** edit/create files inside `workspaces/05_weft_ribo/` (plus `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_<N>.md` when self-submitting to Claude Fable). Scratch files go in `scratch/05_weft_ribo/` (gitignored; pre-populated with `GSE89704_RAW.tar`, `GSE115160_CHX_21ntRPF_occupancy2.csv.gz`, `sacCer3.fna.gz`, `sacCer3.gff.gz`).
- **Read Scope:** Freely read `tracks/`, `TRIAGE.md`, and sibling workspaces (`01_weft_skeleton/`, `02_weft_fiber/`, `03_weft_repair/`, `04_weft_scalefree/`, `06_weft_protdd/`, `07_weft_radon/`, `tier2_lab/`) — **never edit sibling workspaces or shared root docs during concurrent runs**.
- **Workstation Courtesy Cap (`AGENTS.md` §4):** With up to 8 concurrent chats sharing this WSL2 host, cap processes to **`<= 2` CPU threads** (`OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2`), **`< 2 GB` RAM**, and serialize all git writes with `flock -w 60 /tmp/weft-hillclimb-git.lock` staging **only** explicit `workspaces/05_weft_ribo/` paths.
- **Directory Map:**
  - `STATUS.md` — Live mode, version, vault status, and next `v0.2` action.
  - `LAB_NOTEBOOK.md` — Exclusive iteration log (`v0.1 → v0.2 → ...`).
  - `scripts/` — `ribo_v01_gate.py` (exact 3-way Amari Pythagorean split + paired $2\times 61\times 61$ `dd` non-commutativity + QB Conditional-Binomial `dd` + Adaptive Sparse EB), `ribo_v01_gateB_yeast_dev.py` (yeast RNase I `GSE89704` `DEV` smoke), `ribo_v01_gateB_crossbatch.py` (`B1 <-> B2` unseen-gene cross-batch replication + Gamble 2016 synonymous inhibitory pair double-dissociation).
  - `results/` — Post-review `v01_ribo_gate.json`, `v01_ribo_gateB_yeast_dev.json`, `v01_ribo_gateB_crossbatch.json`.
  - `splits/SPLIT_PROTOCOL.md` — Locked deterministic SHA256 gene-level `DEV / VAL_DEV / VAULT_FINAL` vault seals (`VAL_DEV` & `VAULT_FINAL` remain strictly sealed throughout `SANDBOX`).

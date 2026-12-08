# Live Multi-Track Sandbox State (`AUDIT_STATE.md`) — `weft-hillclimb`

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (Per-Track, Zero Mechanical `AUDIT_DEBT` Halts).
> **4-Chat Concurrency Note:** During concurrent runs across Chats 1–4, this root board is a **read-only master rollup**; each chat updates its own live status inside `workspaces/<owner>/STATUS.md` and `workspaces/<owner>/LAB_NOTEBOOK.md` (`01_weft_skeleton/`, `02_weft_fiber/`, `03_weft_repair/`, `tier2_lab/`) so parallel chats never collide!
> **Last Updated:** 2026-12-04 (4 isolated concurrent workspaces created and ready for parallel launch.)

---

## Per-Track Live Status Board

| Track ID | Track Name | Triage Tier | Current Mode | Current Version | Held-Out Vaults (`VAL_DEV` / `VAULT_FINAL`) | Last Internal Review | Open Fable Steers | Next Concrete Action |
|---|---|---|---|---|---|---|---|---|
| **`01_weft_skeleton`** | `WEFT-Skeleton` (Pythagorean CMI + 5-Regime Graph + `WEFT-Secant`) | **TIER 1 (`CLIMB NOW`)** | `SANDBOX — READY` | `v0.0` | `N/A (Toy First)` | — | `NONE` | Build `<150`-line Python `v0.1` 5-regime synthetic exactness + FWER gate in `workspaces/01_weft_skeleton/scripts/` |
| **`02_weft_fiber`** | `WEFT-Fiber` ($2^k$ Möbius Single-Molecule Footprinting on `DAF-seq`/`SMF`) | **TIER 1 (`CLIMB NOW`)** | `SANDBOX — READY` | `v0.0` | `N/A (Toy First)` | — | `NONE` | Build `v0.1` Boltzmann sliding-nucleosome + enzyme-rate $\bar m_r$ simulator & verify `DAF-seq`/`GSE155069` access |
| **`03_weft_repair`** | `WEFT-Repair` (`SBS2 vs SBS13` `+2..+8` Causal + Low-df $V_4$/Shape KO Rescue + 2h `SBS5` Gate) | **TIER 1 (`CLIMB NOW`)** | `SANDBOX — READY` | `v0.0` | `SEALED` *(PCAWG `DEV` only)* | — | `NONE` | Run `v0.1` `weft-phys` projector + cached PCAWG `SBS2 vs SBS13` (`RFD`, `YTCA/RTCA`) + 2h `SBS5_C` Kill Gate A-0 |
| **`04_weft_scalefree`** | `WEFT-ScaleFree` (Two-Tier `ACM-L2` + `GE-WEFT` + LD-Balancing) | **TIER 2 (`48h TOY GATE`)** | `TOY_GATE — QUEUED` | `v0.0` | `N/A (Toy First)` | — | `NONE` | 48h `v0.1` 10-distortion null + LD + Arm-1B `Dorado WGA` zeroing shootout |
| **`05_weft_ribo`** | `WEFT-Ribo` (`Dense21 + Double-Triad Tri2_min1` Cond-Binomial `dd`) | **TIER 1 (`PROMOTED WORKSPACE`)** | `CONFIRMATORY — AWAITING AUDIT` | `v0.6` | `SEALED` *(logically sealed by first-line guards; `v0.6 VAL_DEV_PREREGISTRATION.md`, `ribo_v06_val_dev_runner.py`, and `yeast_paralog_clusters.json` SHA256-locked)* | Pass-3 internal review | Pass 3 submitted for `T05-S14`..`T05-S20` (`Tri2_min1` primary + `Harm128` ablation, CUDA `RTX 4070` interior MLP/GBDT, fresh-seed O3 check, executable `VAL_DEV` dry run); `[WAIVED — O.J.R.]` `S4`/`S5` GBDT/MLP & offset sweeps on excluded exploratory *E. coli* cohorts, `S6` 21-vs-28nt `GSE115162` gate (plug-in Amari `2x2` withdrawn) | Await Claude Fable `AUDIT 1`, Pass 3 (`docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS3.md`) |
| **`06_weft_protdd`** | `WEFT-ProtDD` (Dual-Trait `dd` + Sequential SIM $k=2,3,4$ + Harmonic/SKAT) | **TIER 2 (`48h TOY GATE`)** | `TOY_GATE — QUEUED` | `v0.0` | `N/A (Toy First)` | — | `NONE` | 48h `v0.1` 4-gate sigmoid/censoring synthetic harness + 1-day `Makowski`/`CR9114` smoke |
| **`07_weft_radon`** | `WEFT-Radon` (LOO-Boltzmann Radon-Amari for Non-Canonical / Pseudoknot / `ΔnusA` Stems) | **TIER 2 (`48h TOY GATE`)** | `TOY_GATE — QUEUED` | `v0.0` | `N/A (Toy First)` | — | `NONE` | 2h `v0.1` 4-null synthetic gate + 1-day check for ≥1 `RNAfold`-blind hit (`Rend-seq`/`ΔnusA`/Drosha/PRF) |
| **`08_weft_spacer_deferred`** | `WEFT-Spacer` (Dual-Anchor Lariat-seq `eBP × AG` & Cross-Tensor) | **TIER 3 (`DEFERRED`)** | `DEFERRED` | `v0.0` | `N/A` | — | `NONE` | Keep parked behind Tracks `01`–`07`; revisit only with synthetic N2 oracle gate |
| **`11_weft_polbar`** | `WEFT-PolBar` (`F01` Bilateral `(+2,+3)`/`(-3,-2)` `RC-Odd` Mutational Barcodes) | **TIER 1 (`PROMOTED FROM F01`)** | `CONFIRMATORY — AWAITING VAULT_FINAL PRE-UNSEAL CHECK` | `v0.3b` | `VAL_DEV` (`PCAWG validation` + `1000G chr18`) REPLICATED (`H1a 7/7`, `H1b 3/4`, `H1c 5/5`, `H2 4/4`, `H4 5/5`; `H3` `DEV 0.621` -> `VAL 0.325 p=0.113` WITHDRAWN); **`VAULT_FINAL` (`nonPCAWG` + `1000G chr20`) 100% SEALED** (`chr20 atime 2026-12-04 20:02:26`; `VAULT_FINAL_PREREG.md` `2fe0688c...`, `run_vault_final_audit3.py` `ffabeea6...`) | `71665af0` (Pre-Unseal CLEAN) | `T11-S22`–`T11-S25` submitted (`nonPCAWG` 20/20 emulated bridge + `DEV+VAL_DEV` power certs + locked runner w/ `M>=7, K_eff>=3` + Fable `CI_lo > mix_exp_R`) | Await Claude Fable Pre-Unseal Check (`docs/audit/HANDOFF_11_WEFT_POLBAR_VAULT_PREUNSEAL.md`) |
| **`12_weft_qec`** | `WEFT-QEC` (Order-3/4 Möbius Profile LRT + Distant-Witness Burst Stratification in QEC Syndromes) | **TIER 2 (`SANDBOX -> CONFIRMATORY`)** | `CONFIRMATORY — AWAITING AUDIT 1 PASS 2` | `v0.5` | `SEALED` (`DEV={r01..r70}`; **`VAL_DEV={r90..r150}`, `VAULT_FINAL={r170..r250}`, `72Q`, `6804040`, `obs_flips_*` 100% SEALED**; `VAL_DEV_PREREG.md` + `LOCK_SHA256.txt` `8/8 OK`; `DEV` dry-run `0.000e+00` parity) | `1b93c28f` (Pass-2 CLEAN) | Pass 2 submitted resolving `T12-S1`–`T12-S10` (`54d2522`, all 7 canonical gates `PASS=True`, `Gate 5` Willow `2%/5%` burst `FWER=0.0`, `Gate 6` Order-4 formal `FWER=0.05`, `DMW` rare/Neyman–Scott advantages, unified `d7`/`d5` + `B=200` `R43`) | Await Claude Fable `AUDIT 1` Pass 2 (`docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_1_PASS2.md`) |

---

## Mode Definitions
- `SANDBOX — READY` / `SANDBOX — ACTIVE`: Open hillclimbing on synthetic or `DEV` data; spontaneous internal code/data review subagents; zero `AUDIT_DEBT` halts.
- `TOY_GATE — QUEUED` / `TOY_GATE — RUNNING`: Strict 48-hour falsification gate before promoting to Tier-1 `SANDBOX` or marking `DROPPED`.
- `CONFIRMATORY — AWAITING AUDIT`: Track candidate frozen and self-submitted by builder for Claude Fable deep review (`AUDIT 1` / `AUDIT 2` / `AUDIT 3`).
- `PROMOTED`: Cleared confirmatory verification and spun out as a standalone publication/repository.
- `DROPPED`: Cleanly falsified with a crisp post-mortem logged in `LAB_NOTEBOOK.md`.

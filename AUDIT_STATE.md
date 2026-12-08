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
| **`05_weft_ribo`** | `WEFT-Ribo` (`Dense21 + Double-Triad Tri2_min1` Cond-Binomial `dd`) | **TIER 1 (`PROMOTED WORKSPACE`)** | `AUDIT 2 — AWAITING AUDIT` | `v0.6` | `VAL_DEV` UNSEALED (`e197f70`, `1,330` primary / `1,310` AA7; `32/32` gated PASS + `18/18` `S1 > max null`); **`VAULT_FINAL` (`1,465` ORFs) 100% SEALED** | AUDIT 2 internal review | `AUDIT 2` submitted (`T05-S21`–`T05-S25`); `[WAIVED — O.J.R.]` `S4`/`S5` GBDT/MLP & offset sweeps on excluded exploratory *E. coli* cohorts, `S6` 21-vs-28nt `GSE115162` gate (plug-in Amari `2x2` withdrawn) | Await Claude Fable `AUDIT 2` (`docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_2.md`) prior to `VAULT_FINAL` (`AUDIT 3`) pre-unseal check |
| **`06_weft_protdd`** | `WEFT-ProtDD` (Dual-Trait `dd` + Sequential SIM $k=2,3,4$ + Harmonic/SKAT) | **TIER 2 (`48h TOY GATE`)** | `TOY_GATE — QUEUED` | `v0.0` | `N/A (Toy First)` | — | `NONE` | 48h `v0.1` 4-gate sigmoid/censoring synthetic harness + 1-day `Makowski`/`CR9114` smoke |
| **`07_weft_radon`** | `WEFT-Radon` (LOO-Boltzmann Radon-Amari for Non-Canonical / Pseudoknot / `ΔnusA` Stems) | **TIER 2 (`48h TOY GATE`)** | `TOY_GATE — QUEUED` | `v0.0` | `N/A (Toy First)` | — | `NONE` | 2h `v0.1` 4-null synthetic gate + 1-day check for ≥1 `RNAfold`-blind hit (`Rend-seq`/`ΔnusA`/Drosha/PRF) |
| **`08_weft_spacer_deferred`** | `WEFT-Spacer` (Dual-Anchor Lariat-seq `eBP × AG` & Cross-Tensor) | **TIER 3 (`DEFERRED`)** | `DEFERRED` | `v0.0` | `N/A` | — | `NONE` | Keep parked behind Tracks `01`–`07`; revisit only with synthetic N2 oracle gate |
| **`11_weft_polbar`** | `WEFT-PolBar` (`F01` Bilateral `(+2,+3)`/`(-3,-2)` `RC-Odd` Mutational Barcodes) | **TIER 1 (`PROMOTED FROM F01`)** | `CONFIRMATORY — AWAITING AUDIT (AUDIT 3)` | `v0.3b` | **`VAULT_FINAL` UNSEALED & EXECUTED ONCE** (`VAULT_RAW_COMMIT=a54130e0`, `1188.4s`, `0` NaN/Inf, `90/90` nested `min=+4.6497`): **`H1a 6/7`** (**`SBS40 C>A` FAIL `+8.20 3/5`, withdrawn**), **`H1b 3/3` claim PASS** (`SBS17b` `1.0473 [1.0205, 1.0767]`, `SBS13` `1.0399 [1.0084, 1.0906]`, `SBS2` `0.9577 [0.8339, 1.0454]`, `25/25` `SBS2⊂SBS13` overlap; diag `SBS7a m32` `1.0572` outside denom), **`H1c 5/5`**, **`H2 4/4`**, **`H4 chr20 5/5`** (`H3` withdrawn) | `ff339f7f` (`AUDIT 3` Results CLEAN) | `T11-S26`–`T11-S29` resolved (locked `M>=7, K_eff>=3` + `CI_lo > max_exp`, E28 power, E29 mix FPR, `nonPCAWG` QC `1589/1419`, `n_ref_mismatch=9,616 (0.0855%)`, `SBS13/2` overlap & stem donor audit) | Await Claude Fable **`AUDIT 3`** (`docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_3.md`) |
| **`12_weft_qec`** | `WEFT-QEC` (Order-3/4 Möbius Profile LRT + Distant-Witness Burst Stratification in QEC Syndromes) | **TIER 2 (`SANDBOX -> CONFIRMATORY`)** | `CONFIRMATORY — AWAITING AUDIT 1 PASS 2` | `v0.5` | `SEALED` (`DEV={r01..r70}`; **`VAL_DEV={r90..r150}`, `VAULT_FINAL={r170..r250}`, `72Q`, `6804040`, `obs_flips_*` 100% SEALED**; `VAL_DEV_PREREG.md` + `LOCK_SHA256.txt` `8/8 OK`; `DEV` dry-run `0.000e+00` parity) | `1b93c28f` (Pass-2 CLEAN) | Pass 2 submitted resolving `T12-S1`–`T12-S10` (`54d2522`, all 7 canonical gates `PASS=True`, `Gate 5` Willow `2%/5%` burst `FWER=0.0`, `Gate 6` Order-4 formal `FWER=0.05`, `DMW` rare/Neyman–Scott advantages, unified `d7`/`d5` + `B=200` `R43`) | Await Claude Fable `AUDIT 1` Pass 2 (`docs/audit/HANDOFF_12_WEFT_QEC_AUDIT_1_PASS2.md`) |

---

## Mode Definitions
- `SANDBOX — READY` / `SANDBOX — ACTIVE`: Open hillclimbing on synthetic or `DEV` data; spontaneous internal code/data review subagents; zero `AUDIT_DEBT` halts.
- `TOY_GATE — QUEUED` / `TOY_GATE — RUNNING`: Strict 48-hour falsification gate before promoting to Tier-1 `SANDBOX` or marking `DROPPED`.
- `CONFIRMATORY — AWAITING AUDIT`: Track candidate frozen and self-submitted by builder for Claude Fable deep review (`AUDIT 1` / `AUDIT 2` / `AUDIT 3`).
- `PROMOTED`: Cleared confirmatory verification and spun out as a standalone publication/repository.
- `DROPPED`: Cleanly falsified with a crisp post-mortem logged in `LAB_NOTEBOOK.md`.

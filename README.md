# `weft-hillclimb` — Open Multi-Track R&D Sandbox for Clever-Stats Sequence Science

> **Mission:** A freewheeling, hypothesis-driven multi-track research bed for **fiddly, unsolved sequence problems close to the sequence itself**—small-scale clever statistics, Amari/Möbius/Walsh–Hadamard theory, synthetic toy proofs, and high-signal biological discovery—governed by **Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` Governance**.

---

## Core Design Principles

1. **Strictly Non-Audit, Strictly Close to the Sequence:**
   - **ZERO "we can audit XYZ model" outcomes.** Any bright model-auditing idea discovered here gets routed directly downstream to [`weft-audit`](https://github.com/ojr-projects/weft-audit).
   - **ZERO nucleosome phasing overlap** with [`weft-phase`](https://github.com/ojr-projects/weft-phase).
   - **ZERO CRISPR real-data analyses** anywhere.
2. **Open `SANDBOX` Hillclimbing First, Deep Fable Audits Only When Worth It:**
   - Start with tiny synthetic toy experiments, algebraic derivations, or fast `DEV` smokes in your assigned `workspaces/<owner>/scripts/`.
   - **No mechanical `500-LOC` `AUDIT_DEBT` hard-halts** while exploring. Instead, spawn fresh internal **code & data integrity review subagents** spontaneously to catch bugs before climbing the wrong hill, log iterations in [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md), and apply the **"Stone's Throw" pause** before freezing.
   - Only when a track is genuinely working (crushing hard nulls + strong incumbents) does the builder **self-submit** that track to external auditor **Claude Fable** (`CLAUDE.md`) for confirmatory verification—or spin it out into its own flagship repo!
   - Dead ends get a crisp 1-paragraph post-mortem in `LAB_NOTEBOOK.md` and `AUDIT_STATE.md` (`DROPPED`) with zero sunk-cost drama.

---

## 4-Chat Concurrent Workspace Map (Read All, Write Only Your Own)

This repo is pre-partitioned for **4 simultaneous chats** (3 primary Tier-1 hills + 1 Tier-2 experimentalist). Every chat can read all sibling workspaces to cross-pollinate ideas, while writing exclusively inside its own workspace (`scripts/`, `results/`, `splits/`, `STATUS.md`, `LAB_NOTEBOOK.md`) with `flock`-serialized explicit-path commits (see [`AGENTS.md`](AGENTS.md) §1 & §4):

| Chat | Exclusive Write Workspace | Scratch (Gitignored) | Focus |
|---|---|---|---|
| **Chat 1** | [`workspaces/01_weft_skeleton/`](workspaces/01_weft_skeleton/) | `scratch/01_weft_skeleton/` | Tier 1 #1 — `WEFT-Skeleton` |
| **Chat 2** | [`workspaces/02_weft_fiber/`](workspaces/02_weft_fiber/) | `scratch/02_weft_fiber/` | Tier 1 #2 — `WEFT-Fiber` |
| **Chat 3** | [`workspaces/03_weft_repair/`](workspaces/03_weft_repair/) | `scratch/03_weft_repair/` | Tier 1 #3 — `WEFT-Repair` |
| **Chat 4** | [`workspaces/tier2_lab/`](workspaces/tier2_lab/) (`04`–`08` subdirs) | `scratch/tier2_lab/` | Tier 2 Experimentalist (`04_weft_scalefree`, `05_weft_ribo`, `06_weft_protdd`, `07_weft_radon`, `08_weft_spacer`) |

---

## Start Here

- **[`TRIAGE.md`](TRIAGE.md)** — Full ranked triage of all **8 agent-evaluated candidate hills** (3 `TIER 1 — CLIMB NOW`, 4 `TIER 2 — 48h TOY THEORY FIRST`, 1 `TIER 3 — DEFERRED`, plus an explicit Graveyard of killed sub-ideas).
- **[`AUDIT_STATE.md`](AUDIT_STATE.md)** — Live per-track status board (`SANDBOX` / `TOY_GATE` / `CONFIRMATORY` / `PROMOTED` / `DROPPED`).
- **[`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md)** — Master cross-track experiment & iteration ledger.
- **[`AGENTS.md`](AGENTS.md)** & **[`CLAUDE.md`](CLAUDE.md)** — Two-Speed Implementer & External Auditor charters.
- **[`tracks/`](tracks/)** — Detailed mathematical, synthetic-gate, `DEV`, and fatal-flaw briefs for Tracks `01`–`08`.

---

## Top-Line Triage Snapshot (See [`TRIAGE.md`](TRIAGE.md) for Full Details)

| Rank | Track | Title | Climbability | Upside | Verdict |
|---:|---|---|---:|---:|---|
| **1** | [`01_weft_skeleton`](tracks/01_weft_skeleton.md) | **`WEFT-Skeleton`**: Exact Pythagorean CMI ($I(i;j\mid k)=\Delta_{ij\mid k}^{(2)}+D_3$) & 5-Regime Graphical Disambiguation | **9.0 / 10** | **8.5 / 10** | **`CLIMB NOW`** |
| **2** | [`02_weft_fiber`](tracks/02_weft_fiber.md) | **`WEFT-Fiber`**: Single-Molecule Chromatin Footprinting ($2^k$ Möbius Co-Occupancy on `DAF-seq` / `SMF` / `ONT-SMF`) | **8.0 / 10** | **8.5 / 10** | **`CLIMB NOW`** |
| **3** | [`03_weft_repair`](tracks/03_weft_repair.md) | **`WEFT-Repair`**: Causal `SBS2 vs SBS13` `+2..+8` Epistasis + Low-df $V_4$/DNA-Shape Small-$N$ KO Rescue *(+ 2h `SBS5` Kill Gate)* | **8.0 / 10** | **8.5 / 10** | **`CLIMB NOW`** |
| **4** | [`04_weft_scalefree`](tracks/04_weft_scalefree.md) | **`WEFT-ScaleFree`**: Two-Tier Scale-Free Epistasis (Exact Conjoint `ACM-L2` + Cross-Fitted `GE-WEFT` + LD-Balancing) | **7.5 / 10** | **7.5 / 10** | **`48h TOY GATE`** |
| **5** | [`05_weft_ribo`](tracks/05_weft_ribo.md) | **`WEFT-Ribo`**: Mixed-Radix Tree-Shrunk Ribosome PTC Epistasis ($\mathcal{G}_6 \subset \mathcal{A}_{20} \subset \mathcal{C}_{61}$) & Cond-Binomial `dd` | **7.5 / 10** | **7.0 / 10** | **`48h TOY GATE`** |
| **6** | [`06_weft_protdd`](tracks/06_weft_protdd.md) | **`WEFT-ProtDD`**: Dual-Trait `dd` Protein Specificity-Decoupling + Sequential SIM $k=2,3,4$ + Biophysical Harmonic/SKAT | **7.0 / 10** | **7.5 / 10** | **`48h TOY GATE`** |
| **7** | [`07_weft_radon`](tracks/07_weft_radon.md) | **`WEFT-Radon`**: LOO-Boltzmann Radon-Amari for Jittered Non-Canonical / Pseudoknot / `ΔnusA` `dd` RNA Stems | **8.0 / 10** | **6.5 / 10** | **`48h TOY GATE`** |
| **8** | [`08_weft_spacer_deferred`](tracks/08_weft_spacer_deferred.md) | **`WEFT-Spacer`**: Dual-Anchor Lariat-seq `eBP × AG` & Global-Epistasis Cross-Tensor | **5.5 / 10** | **7.0 / 10** | **`DEFER (LOW PRIORITY)`** |

---

## Frozen Foundation & Shared Vault
- Frozen `WEFT v1.0.0` binary: `/home/oliver/data/weft_shared/weft_v1_bin` (`~/code/WEFT` is strictly read-only).
- Shared read-only reference data: `/home/oliver/data/weft_shared/` (`hg38.fa.gz`, `pcawg/`, `nonpcawg/`, `wong2018_loci/`, etc.).

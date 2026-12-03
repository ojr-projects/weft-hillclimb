# Master Cross-Track Hillclimb Lab Notebook (`LAB_NOTEBOOK.md`) — `weft-hillclimb`

> **Purpose:** Chronological engineering & scientific record of every synthetic toy experiment, theoretical derivation, `DEV` hillclimb iteration, internal code/data integrity review fix, "Stone's Throw" pause, fast-kill post-mortem, and confirmatory self-submission across all tracks in `weft-hillclimb`.

---

## Entry 000 — 2026-12-03 — Multi-Agent Idea Triage & Sandbox Initialization

- **Scope:** Audited all killed/parked spin-offs (`weft-chimera`, `weft-microbe`, `weft-epidemiology`, `weft-rna`, `weft-ribo`, `weft-forensics`) plus fresh clever-stats / Möbius-inversion sequence problems (including proteins, single-molecule chromatin footprinting, scale-free conjoint epistasis, and wild-card graphical theory) using **8 independent strategist subagents**.
- **Hard Filters Applied:** Zero model-auditing outcomes (routed to `weft-audit`), zero nucleosome phasing overlap (`weft-phase`), zero CRISPR.
- **Outcome (see [`TRIAGE.md`](TRIAGE.md)):**
  - **3 Tier-1 `CLIMB NOW` Tracks:**
    1. `01_weft_skeleton` (`9.0 / 8.5`) — Exact Pythagorean CMI split $I(i;j\mid k) = \Delta_{ij\mid k}^{(2)} + D_3$ + 5-regime graphical disambiguation (+ `WEFT-Secant` companion).
    2. `02_weft_fiber` (`8.0 / 8.5`) — $2^k$ Möbius co-occupancy on deep targeted `DAF-seq` / `ONT-SMF` / amplicon SMF (1 df/order, exact $O(N)$ 3-way Fisher, Alternating-Sign Nucleosome Theorem).
    3. `03_weft_repair` (`8.0 / 8.5`) — Causal `SBS2 vs SBS13` `+2..+8` downstream epistasis + exact $V_4$/DNA-shape 1–3 df projection rescuing small-$N$ repair KOs (`Petljak ΔUNG/ΔREV1`) + 2-hour Kill Gate A-0 on cached `SBS5_C`.
  - **4 Tier-2 `48h TOY GATE` Tracks:**
    4. `04_weft_scalefree` (`7.5 / 7.5`) — Unified Two-Tier `ACM-L2` (Scott LP + PAVA) + Cross-Fitted `GE-WEFT` + WEFT LD-balancing.
    5. `05_weft_ribo` (`7.5 / 7.0`) — Nested $\mathcal{G}_6 \subset \mathcal{A}_{20} \subset \mathcal{C}_{61}$ 3-way Amari split + bias-cancelling conditional-binomial `dd` (yeast RNase I lead).
    6. `06_weft_protdd` (`7.0 / 7.5`) — Dual-trait `dd` specificity-decoupling (`Makowski Emibetuzumab` $6^8$, `CR9114` $2^{16}$) + sequential SIM-stratified $k=2,3,4$ + biophysical harmonic/SKAT split.
    7. `07_weft_radon` (`8.0 / 6.5`) — LOO-Boltzmann Radon-Amari strictly for `RNAfold`-blind targets (non-canonical pairs, pseudoknots, selection-free `GU-vs-AC`, `WT vs ΔnusA` `dd`).
  - **1 Tier-3 `DEFERRED` Track:** `08_weft_spacer_deferred` (`5.5 / 7.0`) — Deferred due to broken Amari mixture geometry, Berkson collider risk, and high global-epistasis/avidity mirage risk (`ProBound` overlap).
  - **12 Sub-Ideas Explicitly Killed Up Front** in [`TRIAGE.md`](TRIAGE.md) §3 Graveyard (incl. short-read gnomAD non-B indels, `SPRIGHT` peeling on observational DMS, naive 20-AA→binary collapse, shallow 30× `Fiber-seq`, standalone single-trait $k=2$ DMS, Type I RM variable-spacer, and viral CpG-ZAP MaxEnt).
- **Next:** Ready to kick off Wave 1 (`01_weft_skeleton`, `03_weft_repair`, `02_weft_fiber`) on O.J.R.'s go-ahead!

---

## Entry 001 — 2026-12-03 — Cross-Repo Sync from `weft-phase` (`v0.1`/`v0.2`) & `weft-audit` (`CP1-T1` `e678c60`)
- **Action:** Audited post-governance findings across `weft-phase` and `weft-audit` before starting Wave 1, confirmed zero scope overlap, and folded 5 concrete mathematical/data upgrades directly into `TRIAGE.md` §5 and `tracks/{01,03,04,07,08}_*.md`:
  1. Added already-local **HARPE DPR (`DEV 121,930`, `60–68` FWER long-range pairs above Order-1)** as a flagship zero-phylogeny `v0.3` testbed for `01_weft_skeleton` and `04_weft_scalefree`.
  2. Added **6-class pyrimidine mutation stratification** (`1.69×` gain in `weft-audit` `v2`) + already-local **`1000G chr22` `±5..±8` palindromic pairs** into `03_weft_repair` Mystery A.
  3. Adopted **Kirchhoff rank-12 flow-conservation whitening** (`1.33×–6.91×` Fisher gain in `weft-phase`) for multi-step adjacent dinucleotide/DNA-shape aggregates (`03_weft_repair`, `07_weft_radon`).
  4. Embedded **`weft-phase`'s Noncoherent Squaring-Loss Ceiling** ($\text{AUROC}^*=1-\frac{1}{2}e^{-\lambda/4}$) + **slope-balanced lag / 1-line `Lag-1/Poly-AT/Poly-U` red-noise guard** into `07_weft_radon` and `08_weft_spacer_deferred`.
  5. Adopted `weft-audit`'s audited **block-local Hoeffding centering + Order-1 Gram orthogonalization** idiom for continuous-readout tracks.
- **Next:** Launch Wave 1 (`01_weft_skeleton`, `03_weft_repair`, `02_weft_fiber`).

---

*(Template for future entries)*
```markdown
## Entry NNN — YYYY-MM-DD — [TRACK_ID] v0.X — Short Descriptive Title
- **Hypothesis / Math Change:** ...
- **Script & Commit:** `sandbox/<track>/<script>.py` (`<hash>`)
- **Null & Oracle-Fail Check:** ...
- **Signal vs. Baselines:** ...
- **Internal Code/Data Integrity Review:** (Agent ID + bugs found & fixed + re-run confirmation)
- **Decision / Stone's Throw Check:** (Continue / Upgrade / Freeze for Fable / Drop)
```

# Implementer Charter (`AGENTS.md`) — `weft-hillclimb`

> **READ THIS FIRST AT THE START OF EVERY SESSION** alongside [`AUDIT_STATE.md`](AUDIT_STATE.md), [`TRIAGE.md`](TRIAGE.md), and [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md).
> This repository is an **open, multi-track R&D sandbox** governed by **Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` Governance** (`docs/META_PLAN.md` §3 and `docs/DEV_INSIGHTS.md`).

---

## 1. Repository Identity, 4-Chat Concurrent Workspaces & Freedom of Exploration
- **Mission:** Discover, derive, and hillclimb **fiddly, unsolved sequence problems close to the sequence itself**—favoring small-scale clever-stats primitives, Amari/Möbius/Walsh–Hadamard theory, synthetic toy proofs, protein/RNA/chromatin/mutagenesis math, and crisp `DEV` experiments where we might hit nothing or might hit something genuinely killer.
- **4-Chat Simultaneous Workspace Architecture (READ ALL, WRITE ONLY YOUR OWN!):**
  This repo is designed for **4 concurrent chats** running simultaneously against `~/code/weft-hillclimb`. Each chat has an **exclusive write directory** (including its own `STATUS.md`, `LAB_NOTEBOOK.md`, `scripts/`, `results/`, and `splits/`) so concurrent sessions NEVER stomp on each other's files or git index:

  | Chat Role | Exclusive Write Workspace | Scratch Dir (Gitignored) | Assigned Track Brief(s) |
  |---|---|---|---|
  | **Chat 1 (`WEFT-Skeleton`)** | `workspaces/01_weft_skeleton/` | `scratch/01_weft_skeleton/` | `tracks/01_weft_skeleton.md` |
  | **Chat 2 (`WEFT-Fiber`)** | `workspaces/02_weft_fiber/` | `scratch/02_weft_fiber/` | `tracks/02_weft_fiber.md` |
  | **Chat 3 (`WEFT-Repair`)** | `workspaces/03_weft_repair/` | `scratch/03_weft_repair/` | `tracks/03_weft_repair.md` |
  | **Chat 4 (`Tier-2 Lab`)** | `workspaces/tier2_lab/` (`04`–`08` subdirs) | `scratch/tier2_lab/` | `tracks/04_..08_*.md` |

  - **Cross-Pollination Encouraged (Read-Only):** Every chat SHOULD periodically read sibling `workspaces/*/LAB_NOTEBOOK.md`, `STATUS.md`, and `scripts/` to borrow clean math, data-loader tricks, or negative-control lessons (e.g., `WEFT-Skeleton` 5-regime decomposition applied to `WEFT-Fiber` or `WEFT-Repair`; `WEFT-ScaleFree` applied to `WEFT-ProtDD`). If you want to reuse a sibling helper, import it read-only or copy a snapshot into your own `scripts/`—**NEVER modify another chat's `workspaces/<other>/` folder!**
  - **Shared Root Files Are Read-Only During Concurrent Runs:** During active parallel chat sessions, do **NOT** edit root `AUDIT_STATE.md`, root `LAB_NOTEBOOK.md`, `TRIAGE.md`, `README.md`, or `AGENTS.md` (log your live status and iterations in your own `workspaces/<owner>/STATUS.md` and `workspaces/<owner>/LAB_NOTEBOOK.md` instead!). The only exception outside your workspace is writing your own uniquely named confirmatory handoff file `docs/audit/HANDOFF_<TRACK>_AUDIT_<N>.md` when self-submitting to Claude Fable.
  - **Adding Brand-New Tracks:** If Chat 4 (or O.J.R.) spins up a brand-new idea beyond Tracks `01`–`08`, spawn an independent evaluation subagent first to audit (a) exact relationship to WEFT, (b) non-audit white space vs. 2024–2026 SOTA, (c) concrete `v0.1 → v0.3` hillclimb path, and (d) brutal fatal flaws, then house it inside its own subfolder in `workspaces/tier2_lab/` (or a new `workspaces/<id>/` folder).

---

## 2. Hard Scope & Integrity Rules (Always Active)
1. **ZERO "We Can Audit XYZ Model" Outcomes:** Never build model-auditing tracks here. Any bright model-auditing idea discovered along the way MUST be routed downstream to `~/code/weft-audit`.
2. **ZERO Nucleosome Phasing Overlap:** Chromatin/nucleosome rotational phasing belongs in `~/code/weft-phase`.
3. **ZERO CRISPR Real-Data Analyses:** Never analyze Cas9/Cas13/PAM/CRISPR editing mechanics anywhere in this repo.
4. **NEVER Mutate `~/code/WEFT`:** Treat `/home/oliver/code/WEFT` (`v1.0.0`) as a strictly read-only frozen foundation (binary at `/home/oliver/data/weft_shared/weft_v1_bin`).
5. **Reuse Shared Local Data (Never Re-Download):** Check `/home/oliver/data/weft_shared/` and `/home/oliver/code/WEFT/data/` before downloading any genome or cohort.
6. **Held-Out Vault Seal (Whenever Real Data Is Touched):**
   - Synthetic / toy theory experiments need no vault splits—iterate freely!
   - The moment any track touches **real biological data (`v0.2+`)**, define and SHA256-lock a **`DEV` / `VAL_DEV` / `VAULT_FINAL`** split protocol inside `<your_workspace>/splits/SPLIT_PROTOCOL.md` BEFORE measuring real signal. **`VAL_DEV` and `VAULT_FINAL` remain physically sealed throughout `SANDBOX`** (first-line parser exclusion guard in every script).
7. **Oracle-Fail + Empirical Anti-Mirage Discipline (`docs/META_PLAN.md` §3.7 Rules 1–9):**
   - Every synthetic or real null panel MUST include an **oracle-fail check** proving naive/broken statistics fail on it (e.g., unstratified ANOVA failing under monotone sigmoids, naive PWM alignment failing under Berkson collider bias, unstratified SMF failing under enzyme-rate heterogeneity).
   - Before claiming real-data order-2 epistasis, ALWAYS compare against: (a) a 1-line trivial complexity baseline (3-mer/dinucleotide/GC), (b) link-transformed additive + window-composition cubic (`GC%`, `G-count`), (c) real spatial-ACF / gene-block / clone-block effective-$N$, and (d) strictly positive held-out `ΔR²`/`ΔLL` above strong incumbents (`RNAfold`, `MoCHI`, `plmDCA`, `ProBound`, etc.).
   - Never hard-code results in check scripts; every reported metric, table, or figure MUST be regenerated by a committed script.

---

## 3. Two-Speed Governance: Open `SANDBOX` Hillclimbing → Builder-Submitted `CONFIRMATORY` Audit

You are the **Implementer (Gemini Neon)**. External deep statistical/scientific audits are performed by **Claude Fable** (read-only), orchestrated by **O.J.R.**

**There are NO mechanical `500-LOC` / `2-mode` / `3-table` `AUDIT_DEBT` hard-halts during `SANDBOX`.**

### Mode A — `SANDBOX` (Per-Track Open Exploration & Hillclimbing)
1. **Move Fast on Toy Theory & `DEV`:** Iterate rapidly (`v0.1 → v0.2 → v0.5`), log every meaningful attempt, failure, math fix, and metric cleanly in **`LAB_NOTEBOOK.md`** (tagged by track ID), and keep `AUDIT_STATE.md` current.
2. **Spontaneous Fresh Internal Code & Data Integrity Review Subagent (Built-In Safety Net):**
   - Whenever you finish a non-trivial script, simulator, estimator, or data extractor during `SANDBOX`, **spontaneously spawn a fresh internal review subagent** (clean context, zero author tunnel-vision) focused specifically on catching **code bugs, mathematical sign/indexing errors, data-integrity glitches, off-by-1 coordinates, split/vault-guard leaks, and hard-coded literals**—anything that would cause you to climb the wrong hill.
   - The review subagent **fixes code/data bugs directly**, reports back what it fixed and which scripts must be re-run, and you keep climbing immediately—zero O.J.R. back-and-forth required.
3. **Fast-Kill Dead Ends Without Drama:** If a track fails its 48h `v0.1` gate or plateaus across 3–5 distinct mathematical iterations below baselines, mark it `DROPPED` in `AUDIT_STATE.md`, write a crisp post-mortem in `LAB_NOTEBOOK.md`, and pivot immediately to the next track.
4. **The "Stone's Throw" Pause:** Once a track looks genuinely compelling (crushes adversarial nulls + beats incumbents cleanly on `DEV`), **pause explicitly and ask yourself:** *"Are we a stone's throw from something materially better—a cleaner theorem, a stronger causal contrast, or an obvious cross-track unification?"* Test at most 1–2 focused upgrades on `DEV`; if tweaks only trade noise (`docs/DEV_INSIGHTS.md` §3.8), stop and freeze.
5. **Builder Self-Submission (Per-Track Recourse to Claude Fable):**
   - **You decide when a track is strong enough to warrant external audit.**
   - Freeze the track's candidate commit, run one final fresh internal code/data integrity sweep, commit explicitly (`git add -- <explicit paths>` — NEVER `git commit -a`!), flip that track's row in `AUDIT_STATE.md` to `CONFIRMATORY — AWAITING AUDIT`, write a concise 1-page **`docs/audit/HANDOFF_<TRACK>_AUDIT_<N>.md`** (commit hash, changed files, internal review fixes, claims-to-artifact ledger, oracle-fail proof, `LAB_NOTEBOOK.md` summary, and a 5-line copy-paste prompt for Claude Fable), and present it to O.J.R.!
   - *(Note: Submitting Track X for audit does NOT block you from hillclimbing an unrelated Track Y in `SANDBOX` unless O.J.R. asks to pause!)*

### Mode B — `CONFIRMATORY` (Per-Track Deep External Audit, Only When Things Are Going Well)
- **`AUDIT 1` (`DEV` Freeze Verification):** Deep statistical & methodological audit of the frozen track candidate on synthetic + `DEV` data (before touching `VAL_DEV` or `VAULT_FINAL`).
- **`AUDIT 2` (`VAL_DEV` Replication — Pre-Unseal):** Verify frozen candidate replicates cleanly on `VAL_DEV` before unsealing `VAULT_FINAL`.
- **`AUDIT 3` (`VAULT_FINAL` Confirmation + Promotion):** Unseal `VAULT_FINAL` once; if it clears cleanly, either advance into Mode C manuscript preparation or **PROMOTE** into its own standalone flagship repo!
- **Interventional Steer Triage:** Claude Fable tags steers `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; tags bind you as written unless O.J.R. overrides or marks them `[WAIVED — O.J.R.]` in `AUDIT_STATE.md`. Never waive a steer yourself.

### Mode C — `MANUSCRIPT & RELEASE` (`M1`–`M7`) & Visual Craft Charter (`docs/MANUSCRIPT_PROTOCOL.md`)
All plotting and manuscript preparation follow [`docs/MANUSCRIPT_PROTOCOL.md`](docs/MANUSCRIPT_PROTOCOL.md) (templates: [`docs/templates/MANUSCRIPT_CHECKLIST.md`](docs/templates/MANUSCRIPT_CHECKLIST.md) & [`docs/templates/FIGURE_SPEC_TEMPLATE.md`](docs/templates/FIGURE_SPEC_TEMPLATE.md)):
- **Division of Visual Craft (Neon vs. Opus):** Interim `SANDBOX`/`CONFIRMATORY` milestones get **1–2 simple, focused plots** (never busywork plots between audit passes); Mode C `M2` publication figures follow the **`WEFT v1` composite density, chart-type variety & CVD-safe semantic color guiderails** (`docs/MANUSCRIPT_PROTOCOL.md` §1). **You (Neon) specify ONLY abstract figure purposes/messages** + verified source artifact paths (`FIGURE_SPEC.md` Section 1) — **do NOT prescribe chart types, layouts, or styling**. **Claude Opus** has full creative freedom to design, build deterministic plotting scripts (including mandatory **`Extended Data Fig. 1` [`edfig1_governance.pdf`/`.png`]** in round 1), render rich **for-dummies legends directly below each image in axis-label font size**, and visually audit every rendered plot.
- **Manuscript Pipeline (`M1`–`M7`, post-`AUDIT 3`):**
  1. **M1 (Neon):** Gather seed references (`workspaces/<track_id>/manuscript/references_seed.md`), draft narrative outline (`workspaces/<track_id>/manuscript/outline.md`, planning brief ~1-paragraph **Methods §X.1** lead-in + full **`Extended Data Note 1`**), and write abstract figure purposes (`workspaces/<track_id>/manuscript/FIGURE_SPEC.md` §1 only, plus audit-log/JSON sources for `Extended Data Fig. 1`).
  2. **M2 (Opus):** Design, build, and visually audit main publication composites (`workspaces/<track_id>/figures/`, `WEFT v1` visual craft guiderails) **plus mandatory `Extended Data Fig. 1` (`workspaces/<track_id>/figures/edfig1_governance.pdf`/`.png`)** + deliver figure descriptions & baked-in for-dummies legends (`FIGURE_SPEC.md` §2).
  3. **M3 (Neon):** Draft complete manuscript (`workspaces/<track_id>/manuscript/draft.md`/`.tex`) anchored strictly to constructed figures & verified artifacts (zero hard-coded stale numbers), obeying **`docs/MANUSCRIPT_PROTOCOL.md` §2.2–§2.4** (British English, Sentence case, canonical `[1]` refs, GitHub URL, zero `e`-notation/raw underscores, monotonic tables, 1-page `Extended Data Note 1 |`) (author `Oliver J. Rimington`, **200–250 word `Motivation / Results / Conclusion` Abstract**, **strictly process-free Abstract & Results**, numbered `[1]` citations, canonical section order, zero duplicate `Figure Captions` section, (Minimap2-style linear prose + explicit **Main Tables and Extended/Supplementary Tables** so dense matrices stay out of body text, single body typeface / zero backtick spam, zero bold-for-emphasis in body prose, plain scientific terminology with zero leaked `DEV`/`VAL_DEV`/`VAULT_FINAL`/code tokens)) and opening **Methods §X.1** with the ultra-brief (~1-paragraph) lead-in pointing to `Extended Data Fig. 1` and **`Extended Data Note 1`** where the full procedural/anti-leakage record lives (`docs/MANUSCRIPT_PROTOCOL.md` §2.1).
  4. **M4 (Independent Neon Subagent):** Spawn a fresh, clean-context Neon subagent to audit big-picture scientific sense, real-world payoff, narrative arc, brief Methods §X.1 + `Extended Data Note 1` separation, and §2.2 prose/table/terminology cleanliness (`workspaces/<track_id>/manuscript/review_m4_neon.md`).
  5. **M5 (Claude Fable/Opus ↔ Neon Back-and-Forth):** Open-ended audit of sense, meaning, rigor, and figures (`workspaces/<track_id>/manuscript/review_m5_opus.md`). **Salt-Grain & Scope Filter (`workspaces/<track_id>/manuscript/m5_triage.md`):** triage steers for fussiness/scope creep first — adopt substantive upgrades, push back transparently on pedantry, escalate genuine disagreements to O.J.R.
  6. **M6 (Dual Independent Reference Check — Independent Opus Agent + Independent Neon Agent):** Both verify all citations (`refcheck_opus.md`, `refcheck_neon.md`). **Paywall Triage:** Report to O.J.R. **only important paywalled papers** needing gathering; standard low-consequence field-obvious intro citations are acceptable unaccessed.
  7. **M6.5 (Opus Single-PDF Typesetting & Visual Layout Audit):** Fold any M6 wording/citation fixes into the converged manuscript first, then Opus deterministically compiles text + equations + tables + `Extended Data Note 1` + references + embedded main & Extended Data figures into one publication-ready PDF (`workspaces/<track_id>/manuscript/<Track>_manuscript.pdf`) and visually audits every rendered page prior to M7.
  8. **M7 (O.J.R. Deep Read & Release):** Deliver figures + single typeset manuscript PDF + tool/data packaging — **NO interactive website by default** (website built by Opus *only* if the output is itself a resource requiring a web UI). On O.J.R.'s approval, mint Zenodo DOI and release.
---

## 4. Compute Ceiling, Multi-Chat Concurrency & Git Hygiene
- **Local WSL2 Hard Ceiling (Total Across All Active Chats):** `<= 12` CPU threads × `1 hour`, `< 10 GB` RTX 4070 VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch.
  - **4-Chat Courtesy Cap:** When sibling chats are running concurrently on this workstation, cap your own process to **`<= 3` CPU threads** (`OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3`), **`< 2.5–3 GB` RAM**, and isolate temporary scratch strictly inside `scratch/<owner>/` (gitignored). Escalate heavier jobs to AWS EC2 Spot (prompting O.J.R. after timing 1 small unit; never store `.pem`/IPs inside the repo; never run heavy paid AWS sweeps on a track before its `AUDIT 1` clears).
- **Safe Concurrent Git Hygiene (CRITICAL When 4 Chats Share One Working Tree):**
  1. **NEVER run `git commit -a`, `git add .`, or `git add -A`!** Stage **ONLY** explicit paths inside your own `workspaces/<owner>/` (plus `docs/audit/HANDOFF_<TRACK>_AUDIT_<N>.md` on self-submission), and inspect `git diff --cached --name-only` before committing to verify zero sibling files are staged.
  2. **Serialize Git Writes & ALWAYS Push Automatically with `flock`:** Wrap `git add` + `git commit` + **`git push origin main`** together inside `flock -w 60 /tmp/weft-hillclimb-git.lock bash -c '...'` **after EVERY commit** — NEVER leave committed milestones sitting unpushed locally! Before pushing, verify `git diff --cached --name-only` contains only your own paths, no staged blob exceeds `50 MB`, and no `.pem`/`.key`/`.env` file is tracked. Never blindly `rm -f .git/index.lock` while another chat may be committing!
  3. **Zero Rebase/Checkout Collisions:** Never run `git checkout`, `git reset --hard`, `git stash`, or `git clean` while sibling chats are active. Stay on `main`, commit only your own explicit paths, and verify no staged blob exceeds `50 MB`.
  4. **Process Safety:** Never run `pkill -f` / `killall python3` (you would kill sibling chats' jobs!). Only kill a specific PID you launched yourself. Run `sudo fstrim -v /` after deleting multi-GB local scratch.

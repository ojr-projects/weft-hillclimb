# Track 12 — `WEFT-QEC`: Exact Pure Order-3 Hardware Crosstalk & Multi-Round Leakage Cascades in QEC Syndromes

- **Triage Status:** **`STARTER / PENDING TIER-2 PRE-EXEC EVALUATION`** *(Intake: [`IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`](../IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md). Per `AGENTS.md` §1, run a brief pre-exec evaluation check on 2024–2026 QEC noise-characterization SOTA and data schema before running `v0.1`!)*
- **Strict Scope & Seal Discipline:**
  - **Strictly non-audit (`AGENTS.md` §2.1):** **ZERO QEC decoder-failure auditing** (`PyMatching`/`AlphaQubit` logical-flip residuals are both out-of-scope and killed on power because logical errors are rare chip-spanning chains). Scope is strictly **physical hardware noise characterization**: real hardware shots vs. calibrated circuit-level `Stim` Pauli DEM shots (and Run/Chip A vs. B `dd`).
  - Zero CRISPR; zero nucleosome phasing.
  - Lock `DEV` / `VAL_DEV` / `VAULT_FINAL` (by disjoint acquisition runs / time blocks!) in `splits/SPLIT_PROTOCOL.md` BEFORE measuring any real Zenodo hardware signal (`v0.2+`).

---

## 1. Exact Relationship to `WEFT v1.0` & Non-Audit White Space

Superconducting surface-code experiments (Google Sycamore / Willow) record a zero-jitter 3D spacetime tensor of ancilla stabilizer detection events $d_{x,y,t} \in \{0, 1\}$ — and on modern hardware with leakage classification, **ternary/quaternary readouts $A = 3\text{ or }4$** (`0`, `1`, `leaked`, `reset-error`) across $N \sim 10^5\text{–}10^7$ shots.

- **Runs directly on frozen `weft v1.0.0` (Zero new Rust in Stage 1!):** Map `{0, 1, leaked}` onto `{A, C, G}` over local spacetime stencils ($L \approx 20\text{–}50$ neighboring detectors across $\Delta t \in \{0, 1, 2, 3\}$ rounds) and invoke frozen `weft discrete` (`2 × A^k` IPF) and `weft factorial` (`S × 2 × 2 × A^k` `dd`).
- **Why naive 1-sample WEFT fails (and why `Hardware vs. Stim DEM` works):** In QEC, standard single-qubit Pauli errors *already* fire pairs of adjacent detectors ($p_{ij}$ edges), and $Y$-errors fire 4-detector hyperedges. Testing raw hardware against independence just rediscovers the surface-code check graph. Contrasting **real hardware shots ($A$)** against **calibrated `Stim` circuit-level DEM Monte Carlo shots ($B$)** cancels all expected 1-way and 2-way Pauli circuit correlations and isolates **unmodeled physical hardware mechanisms**:
  1. **Pure Order-2 excess (controlling for Order-1):** Non-adjacent crosstalk, multi-round temporal persistence (leakage lasting 2–4+ rounds).
  2. **Pure Order-3 excess (controlling for ALL Order-1 AND Order-2 margins via exact $2 \times 2^3$ or $2 \times 3^3$ IPF):** Genuine 3-body crosstalk, leakage-induced 3-detector cascades, and measurement-induced state transitions that **no pairwise $p_{ij}$ graph can explain**, with exact Westfall–Young FWER across all $\binom{L}{3}$ spacetime triples.
- **Cross-pollination inside `weft-hillclimb`:** Directly connects to **`01_weft_skeleton`** (exact Pythagorean CMI split $I(i;j\mid k) = \Delta^{(2)}_{ij\mid k} + D_3$ distinguishing direct 3-body hyperedges from transitive 2-body chains and global burst mixtures!).
- **Incumbent check (Gate 4):** Standard QEC characterization computes pairwise $p_{ij}$ correlation matrices (Spitz et al. 2018; Google Sycamore 2023 / Willow 2024) and closed-form 3-point cumulant estimators $p_{ijk}$. Must benchmark exact $2 \times A^3$ IPF + Westfall–Young max-$T$ head-to-head against a **30-line 3-point connected cumulant ($p_{ijk}$) baseline** — especially when pairwise $p_{ij}$ is strong/asymmetric or $A = 3$ leakage states are present.

---

## 2. Candidate Public Datasets (`[unverified pre-v0.1]`)

- **Google Quantum AI Sycamore (2023, *Nature*)** & **Willow (2024, *Nature*)** Zenodo releases: millions of real surface-code hardware shots (`.b8` / `.01` binary detection events + soft/leakage readouts) bundled alongside exact matched `Stim` circuit/DEM files.

---

## 3. Concrete `v0.1 → v0.3` Hillclimb Path

- **`v0.1` — Synthetic Surface-Code + Burst/Drift Oracle Gate (`scripts/`):**
  - Generate `Stim` surface-code shots ($d=5$, $N = 2\times 10^5$) for baseline $B$ vs. hardware $A$ with planted: (i) temporal drift across time blocks, (ii) 0.2% global cosmic-ray bursts lighting up 20% of the chip (pure order-3 mirage!), and (iii) planted local 3-body hyperedge / 3-state leakage cascade ($p_3 = 5\times 10^{-4}$).
  - **Oracle-fail check:** Unstratified / unfiltered `Hardware vs. Stim` MUST explode on cosmic-ray bursts ($\text{FWER} \ge 0.80$), AND conditioning on total syndrome weight *inside the same window* MUST expose negative collider bias.
  - **Pass bar:** Time-block stratification + explicit burst-quarantine (or disjoint-chip-half activity stratification) holds $\text{FWER} \le 0.05$ under drift+bursts while recovering planted pure 3-body / leakage hyperedges at $>80\%$ power and beating a 30-line 3-point cumulant $p_{ijk}$ baseline on asymmetric / ternary ($A=3$) cascades.
- **`v0.2` — Real Hardware `DEV` Smoke (Locked Split):**
  - Lock disjoint run/time-block `DEV` / `VAL_DEV` / `VAULT_FINAL` in `splits/SPLIT_PROTOCOL.md`. Run `Hardware vs. Stim DEM` on Sycamore/Willow `DEV` runs; verify whether genuine non-burst pure order-3 / leakage spacetime triples survive time-block stratification and replicate across `DEV` sub-runs.
- **`v0.3` — Mechanism & Cross-Run `dd`:**
  - Contrast hardware runs / X- vs. Z-basis / different surface-code distances (`d=3 vs d=5`) via exact `weft factorial` `dd` and apply `01_weft_skeleton` 5-regime disambiguation to separate 3-body crosstalk from 2-body chains + residual burst mixtures.

---

## 4. Brutal Fatal Flaws to Stress-Test Before Execution

1. **Cosmic-ray / TLS global burst confounding:** A tiny fraction ($0.05\text{–}0.5\%$) of high-energy ionizing bursts lights up the entire chip simultaneously, creating massive spurious $\theta_{ijk}$ across *every* triple. Must never condition on total weight of the tested window (collider bias!); test disjoint-half-of-chip stratification + explicit pre-registered burst trimming + mixture/rank-1 checks (`WEFT-Secant`).
2. **Extreme $(1,1,1)$ sparsity:** At physical error rate $p \approx 0.005$ per detector, independent $(1,1,1)$ rate is $1.25 \times 10^{-7}$ — compute exact `MDE_80%` for real Zenodo shot counts ($N \sim 10^5\text{–}10^6$) before touching real data.
3. **Simulator mismatch triviality:** If the published `Stim` `.dem` is already fit to empirical $p_{ij}$ *plus* heuristic hyperedges, check whether any residual hardware physics remains; conversely, if the `.dem` is too coarse (poor order-1/order-2 fit), verify that exact IPF marginal matching cleanly absorbs order-1/2 mismatch without leaking into order-3.

---

## 5. Seeded `weft-hillclimb` Methods & Anti-Mirage Hooks (Read-Only / Snapshot First!)

- **Binary $A=2$ Drop-In Engine (`workspaces/02_weft_fiber/scripts/bitplane_popcnt.c`, `weft_fiber_core.py`):** For binary QEC shots, skip DNA `A/C/G/T` packing and borrow `02_weft_fiber`'s audited `2.43 ms` `u64` bitplane `AND`+`POPCNT` triplet scanner, exact $2^3$ cubic IPF, exact margin-invariant $2 \times 2^3$ `dd`, and **exact bidirectional-tilted stratified conditional $2^3$ Fisher test** (accurate to $p = 10^{-289}$, directly solving $(1,1,1)$ sparsity!). Reserve frozen `weft v1.0.0` specifically for ternary/quaternary ($A = 3, 4$) leakage readouts.
- **5-Regime Disambiguation + Hidden-Burst Mixture Test (`workspaces/01_weft_skeleton/scripts/weft_skeleton_v2.py`):** Apply `01_weft_skeleton`'s exact Pythagorean CMI split $I(i;j\mid k) = \Delta^{(2)}_{ij\mid k} + D_3$ and `WEFT-Secant` directly to surviving hardware-vs-Stim triples to distinguish **true irreducible 3-body crosstalk ($D_3 > 0$)** from multi-round 2-body leakage hops (chains) and latent quiet/burst subtype mixtures.
- **Bimodal Valley-Straddling & `M_mix2` Guards (`02_weft_fiber` `v0.1`/`v0.2`; `07_weft_radon` `T07-S1`; `11_weft_polbar` `T11-S1`):** Never use equal-quantile bins for disjoint-chip-half activity stratification (straddles the valley between quiet and burst shots and leaks global correlation) — use **`02_weft_fiber`'s fixed-width value-space bins**, and require any 3-body claim to clear a 2-component pairwise-only mixture null (`M_mix2` / `WEFT-Secant`) since mixtures of two pairwise laws inflate $D_3 > 0$.

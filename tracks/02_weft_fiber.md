# Track 02 — `WEFT-Fiber`: Single-Molecule Chromatin Footprinting ($2^k$ Möbius Co-Occupancy)

- **Triage Verdict:** **TIER 1 — `CLIMB NOW`**
- **Scores:** Climbability **8.0 / 10** | Upside **8.5 / 10**
- **Origin:** Fresh Genomics–Physics Realization (Hill 7)
- **Strict Scope:** Strictly non-audit; zero CRISPR; deep targeted single-molecule footprinting (`DAF-seq`, `ONT-SMF`, amplicon SMF).

---

## 1. Core Mathematical Breakthrough (Purest Realization of WEFT in Genomics)

On a single genomic locus (enhancer, promoter, or 1–100 kb multi-CRE domain), each sequenced DNA fiber $r \in \{1,\dots,N\}$ gives a **binary occupancy vector** $z_r \in \{0,1\}^M$ across $M$ footprinting bins/motifs ($q = 2$).

### Why $q = 2$ on a Single Locus Destroys Every Prior WEFT Failure Mode
1. **Zero sequence-background confounding:** Every fiber shares the **exact same DNA sequence**—eliminating GC drift, repeat/mappability saturation (`weft-chimera`), and clonal/phylogenetic covariance (`weft-epidemiology`) identically!
2. **Exact 1-df Biophysical Thermodynamics at Every Order:** Every subset $S$ of size $k = 2, 3, 4$ has **exactly 1 degree of freedom**, and WEFT's log-linear interaction parameter equals the exact multi-body cooperativity free energy:
   $$\theta_S \;\equiv\; -\beta\,\Delta\Delta G_S \quad (\text{in } k_B T).$$
3. **Exact $O(N)$ Microsecond 3-Way Conditional Fisher Test:** A $2 \times 2 \times 2$ table with fixed 2-way marginals has **1 free integer** ($n_{111}$), yielding an **exact non-asymptotic conditional test** in $O(N)$ microseconds! Bitplane `u64` `AND` + `POPCNT` scans all $\binom{50}{3} = 19{,}600$ triplets in **`< 5 ms`**.
4. **Exact Margin-Invariant `dd`:** Comparing allele A vs. allele B (haplotype-resolved fibers) or differentiation Timepoint 1 vs. Timepoint 2 via $2 \times 2^k$ `dd` measures pure cooperativity rewiring $\Delta\theta_S$ invariant to changes in individual TF concentrations / occupancy marginals!

### The Alternating-Sign Nucleosome Theorem (Anti-Confounding Weapon!)
Suppose $k$ completely **non-interacting** TFs compete with a single shared nucleosome of statistical weight $w_N > 0$ (Mirny "collaborative competition"). Marginalizing out the nucleosome state produces exact Möbius interactions of alternating sign:
$$\theta_{ij} = +\log(1+w_N), \qquad \theta_{ijk} = -\log(1+w_N), \qquad \theta_{1\dots k} = (-1)^k \log(1+w_N).$$
- **Corollary 1:** A single competing nucleosome can **NEVER** generate positive 3-way synergy ($\theta_{ijk} > 0$)!
- **Corollary 2:** Conditioning on nucleosome-free fibers (`Nuc = 0` at flanking bins) cancels $w_N$ **identically** ($\theta_S \mid_{\text{Nuc}=0} = 0$ for all $k \ge 2$).
- **Corollary 3:** Across 1–100 kb multi-CRE domains in **`DAF-seq`** (*Nat Biotech* 2025), distant CRE–CRE–Promoter triplets share **zero** common nucleosome, making positive $\theta_{ijk} > 0$ direct evidence of multi-enhancer transcriptional hubs!

---

## 2. Unsolved White Space (Strictly Non-Audit)
Existing `SMF` / `Fiber-seq` / `DAF-seq` pipelines only test pairwise co-occupancy (or rely on heavy prior-PWM HMMs like `HiddenFoot`). Nobody extracts **model-free, FWER-calibrated irreducible 3-way & 4-way cooperativity hubs** ($\mathrm{KL}_3, \mathrm{KL}_4$, exact $2^3$ Fisher + `u64` bitplane scan) or **margin-invariant haplotype/differentiation `dd` ($\Delta\theta_S$)** decoupled from nucleosome competition and per-fiber enzyme heterogeneity.

---

## 3. Hillclimb Trajectory (`v0.1 → v0.3`)

- **`v0.1` — Boltzmann Chromatin Physics Simulator & Confounder Stress-Test (`workspaces/02_weft_fiber/scripts/`):**
  - Simulate $N \in \{1\text{k}, 5\text{k}, 10\text{k}\}$ single-molecule fibers under 4 adversarial nulls:
    1. Independent sites + strong **per-fiber enzyme saturation heterogeneity** $\epsilon_r \sim \text{Beta}(\alpha,\beta)$ (induces global positive pairwise & 3-way correlation!);
    2. Single competing static nucleosome ($w_N = 10$): verify exact Alternating-Sign Theorem ($\theta_{ij} > 0, \theta_{ijk} < 0$) and exact cancellation under `Nuc = 0`;
    3. **Sliding / delocalized nucleosomes** inside a 200 bp enhancer (where static `Nuc=0` is leaky—quantify exact leakage and design sliding-nucleosome flank-conditioning / negative-sign filter!);
    4. Planted true 3-way synergistic hub ($\theta_{ijk} = +1.5\,k_B T$) + haplotype `dd` rewiring.
  - **Hard Gates:** Stratifying by **flanking per-fiber background modification rate $\bar m_r$** crushes enzyme-heterogeneity FWER from $\sim 1.0$ down to $\le 0.05$; exact $2\times 2\times 2$ conditional test recovers planted $\theta_{ijk} > 0$ at $>90\%$ power in `< 5 ms`.
- **`v0.2` — Deep Real `DEV` Footprinting Benchmarks (Strictly Deep Loci, NEVER Shallow 30× Genome-Wide!):**
  1. **Amplicon / Bait-Capture SMF (`Krebs lab GSE155069`, `1k–50k` reads/locus):** Local enhancer TF–TF–TF co-occupancy + Nucleosome-free conditioning + `WEFT-Skeleton` (`Track 01`) triangle-vs-chain-vs-3-body split.
  2. **Targeted Multi-kb `DAF-seq` (*Nat Biotech* 2025, `1k–10k` reads/locus) & Long-Read `ONT-SMF` (Boulanger/Krebs 2025/26):** Long-range 1–100 kb **CRE–CRE–Promoter irreducible 3-way hubs** (zero shared-nucleosome confounding!) + haplotype-resolved `dd` ($\Delta\theta_S$).
- **`v0.3` — Full-Locus Cooperativity Atlas & Fast Rust Bitplane Engine (`u64` `AND`/`POPCNT`):**
  - Scale to full multi-locus panels with locked `VAL_DEV` / `VAULT_FINAL` locus splits before self-submitting to Claude Fable (`AUDIT 1`).

---

## 4. Fatal-Flaw Fences
1. **Shallow Depth Wall:** Genome-wide 30–100× `Fiber-seq` gives $\mathbb{E}[n_{111}] \approx 0.5\text{–}1.6$ reads per locus (zero power for $k \ge 3$). **Mandatory Fence:** Only target deep datasets (`>= 1,000` fibers/locus: targeted `DAF-seq`, `ONT-SMF`, amplicon/bait-capture SMF).
2. **Per-Fiber Enzyme Heterogeneity $\epsilon_r$:** Unstratified pooling across lightly- and heavily-methylated fibers hallucinates global positive $k=2,3$ co-occupancy. **Mandatory Fence:** Stratify strictly by per-fiber flanking background methylation rate $\bar m_r$ computed outside the tested bins.
3. **Sliding Nucleosomes Inside 200 bp Enhancers:** Static `Nuc = 0` conditioning can leak if nucleosomes slide continuously across footprint boundaries. **Mandatory Fence:** Quantify explicitly in `v0.1` simulator and prioritize multi-kb `DAF-seq` CRE–CRE–Promoter distances ($> 1\text{ kb}$) where shared nucleosomes are physically impossible.

# Track 10 — `WEFT-DupGuard`: UMI-Free Sequence-Space Clonal/PCR/RCA Duplicate & Effective-Molecule Estimator

- **Triage Status:** **`PENDING TIER-2 AGENT REVIEW (HOLD BEFORE EXECUTION)`** *(Per `AGENTS.md` §1: Tier-2 agent must critically evaluate relationship to WEFT, literature white space vs. 2024–2026 SOTA, whether a clean general statistical theorem exists vs. just a useful shared utility module, and brutal fatal flaws BEFORE running any code!)*
- **Origin:** Independent convergence of **three real-data anti-mirage discoveries** across `weft-hillclimb`:
  1. **`02_weft_fiber`:** `22%–81%` hidden PCR amplification duplicates in targeted `DAF-seq` (exposed via razor-sharp bimodal `NN-RMSE` valley at `0.10–0.14`, exploding naive $2^k$ co-occupancy FWER);
  2. **`06_weft_protdd`:** `7.67×` clonal-jackpot overdispersion in full-NGS `PSERM` Emibetuzumab Round-3 `Rep 1` (inflating within-`Rep 1` CV `0.840 → 0.979` while killing cross-replicate `Harm-28` transfer `r = -0.025`);
  3. **`05_weft_ribo` & `eccdna_investigation`:** Multi-month library-batch overdispersion (`WT1HS vs WT2HS` `max_T = 117.1`) and rolling-circle amplification (RCA) / PCR duplicates in long-read `eccDNA` (`CReSIL`).
- **Strict Scope:** Strictly non-audit; zero CRISPR; pure statistical inference & anti-mirage methodology.

---

## 1. Core Statistical Question (Is There a Clean Theorem Here?)

Modern sequencing-based epistasis, single-molecule footprinting (`DAF-seq`/`SMF`), combinatorial DMS/FACS (`PSERM`), and amplicon/circle assays frequently lack UMIs (or suffer post-UMI PCR/RCA chimera bursts and clonal bottlenecking). When $N_{\text{obs}}$ observed reads/sequences are actually amplified copies (corrupted by sequencing error $\varepsilon$) of only $N_{\text{true}} \ll N_{\text{obs}}$ independent original molecules — with heavy-tailed clonal amplification weights $w_1, \dots, w_{N_{\text{true}}}$ (Kish effective sample size $N_{\text{eff}} = (\sum w_m)^2 / \sum w_m^2 \ll N_{\text{obs}}$) — **every** naive Möbius / IPF / permutation / bootstrap test assuming exchangeable observations suffers catastrophic FWER blowup!

**Proposed Statistical Primitive (`WEFT-DupGuard`):**
1. **Nearest-Neighbor Distance-Spectrum Deconvolution (UMI-Free $N_{\text{eff}}$ & Clone-Cluster Graph):**
   - Given a continuous or discrete per-molecule profile $z_r$ (binary/methylation vector in `DAF-seq`/`SMF`, or read-error profile / flanking barcode / sequence neighborhood in amplicon assays), the empirical nearest-neighbor distance distribution $f(d_{\text{NN}})$ is a **two-component mixture**:
     - *Intra-clone component:* sequencing-error ball around identical parent molecules (sharp peak at $d \approx \sqrt{2\varepsilon(1-\varepsilon)}$ for binary/continuous or $d_{\text{Ham}} \sim \text{Bin}(L, 2\varepsilon)$);
     - *Inter-molecule background component:* true biological pairwise distance distribution (which depends on sequence diversity / occupancy entropy $H(z)$).
   - Fit a **calibrated 2-component EM / extreme-value deconvolution** on $d_{\text{NN}}$ (and $k$-NN local density) to infer:
     1. Automatic, threshold-free posterior duplicate probability $p_{\text{dup}}(r)$ & connected-component **clonal family weights** $1/\hat{m}_r$,
     2. Calibrated **UMI-free Kish effective molecule count $\hat{N}_{\text{eff}}$** and variance-inflation factor $\widehat{\text{DEFF}} = N_{\text{obs}} / \hat{N}_{\text{eff}}$, AND
     3. **Clone-cluster-aware / inverse-family-weighted WEFT permutation & wild bootstrap** that restores nominal FWER $\le 0.05$ without throwing away usable signal or hand-tuning ad-hoc RMSE cutoffs!
2. **Cross-Assay Replicate-Free Jackpot Diagnostic (Discrete Combinatorial Libraries like `PSERM`):**
   - When sequence space is discrete (`6^8` or `2^16`) so true independent molecules share identical sequences, `NN-RMSE` doesn't separate PCR copies from independent transformants — test whether **tail-index / Good–Turing / singleton-to-doubleton (`f_1 / f_2`) + neighborhood smoothness dispersion** can detect clonal jackpots *even before* a second replicate exists!

---

## 2. Proposed `v0.1 → v0.2` Gate (Subject to Tier-2 Agent Critical Review!)

- **`v0.1` — 24-Hour Theory & Synthetic Falsification Gate (`workspaces/tier2_lab/10_weft_dupguard/scripts/`):**
  - Simulate 3 regimes: (1) single-molecule binary/continuous fibers (`DAF-seq`/`SMF`) with PCR duplication rate $0\% \to 80\%$, heavy-tailed log-normal/Zipf clone sizes, and sequencing error $\varepsilon \in [0.01, 0.08]$; (2) discrete combinatorial FACS libraries (`6^8`) with Round-3 clonal jackpots; (3) long-read amplicon/circle reads with RCA duplicates.
  - **Hard Kill Gate:**
    1. Automatically estimate $\hat{N}_{\text{eff}}$ within $\pm 15\%$ of true Kish $N_{\text{eff}}$ across $0\%\text{–}80\%$ duplication (zero hand-tuned cutoffs!);
    2. Restore $2^2$ and $2^3$ interaction FWER from `~1.00` (naive) down to `<= 0.05` across all duplication levels while beating naive hard-threshold deduplication on power;
    3. Explicitly compare against existing tools (`UMI-tools`, `Picard MarkDuplicates`, `fastp`/`CD-HIT`/`vsearch`, `Quasi-binomial` dispersion, `Good–Turing`/`Preseq` library-complexity estimators) to verify genuine white space!
- **`v0.2` — Real `DEV` Stress Test (Only If `v0.1` Clears AND White Space Is Real):**
  - Benchmark head-to-head on `02_weft_fiber` `DAF-seq` `DEV` (`NAPA`/`WASF1`/`C1`/`C2`) and `06_weft_protdd` `PSERM` `DEV` (`Rep 1` vs `Rep 2`).

---

## 3. Fatal-Flaw & Scope-Triage Questions for Tier-2 Agent to Answer Honestly Before Execution
1. **Standalone Track vs. Shared Utility Module?** Is there a genuine, publishable statistical theorem / white space beyond `Preseq` (Daley & Smith 2013), `CD-HIT`/`MMseqs2` clustering, and standard quasi-binomial / sandwich cluster variance? **Be brutally honest:** if this is really a crisp 150-line shared helper module for `02_weft_fiber` + `06_weft_protdd` rather than a standalone track, recommend **`SHARED UTILITY MODULE (DO NOT SPIN FULL TRACK)`**!
2. **Identifiability Limit in Low-Diversity Discrete Libraries:** In a discrete library without UMIs (like `PSERM` `6^8` or `Ribo-seq`), can *any* single-replicate estimator reliably distinguish a true high-affinity variant (enriched cleanly by FACS) from a PCR clonal jackpot without replicate comparison or read-start/UMI coordinates?
3. **High-Error Collapse in Single-Molecule Footprinting:** When sequencing error $\varepsilon$ is high (`5–10%` ONT) or fiber occupancy is sparse/low-entropy, the intra-clone error peak merges with the inter-molecule background distribution — quantify the exact identifiability boundary!

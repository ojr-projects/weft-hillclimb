# Track 09 — `WEFT-Snapback`: LOO-Radon Variable-Offset ssDNA Fold-Back & Imperfect Snap-Back Hairpin Discovery in DNA Repair

- **Triage Status:** **`PENDING TIER-2 AGENT REVIEW (HOLD BEFORE EXECUTION)`** *(Per `AGENTS.md` §1: Tier-2 agent must critically evaluate relationship to WEFT, non-audit white space vs. 2024–2026 SOTA, `v0.1 → v0.3` hillclimb trajectory, and brutal fatal flaws BEFORE running any code!)*
- **Origin:** Cross-feed between **`07_weft_radon`** (selection-free LOO-Boltzmann Radon-Amari with `markov_buf = 3`, `s = 3`, bulge blur $\Delta c \in \{-1,0,+1\}$) and **`eccdna_investigation` (`juncmech`)** + **`03_weft_repair`** (`SBS2/13` ssDNA hairpins)
- **Strict Scope & Seal Discipline:**
  - Strictly non-audit; zero CRISPR.
  - **Do NOT touch `eccdna_investigation` sealed vaults** (`eccdna_investigation` is closing `AUDIT 3` untouched; any real `svCapture` / `AmpliconRepository` `DEV` checks occur ONLY after O.J.R. authorizes execution and strictly on `DEV`!).

---

## 1. Core Hypothesis & Mathematical Idea

In **`eccdna_investigation` (`juncmech`)**, Pol$\theta$/TMEJ snap-back templated insertions (`TINS`) are detected by searching for **exact or 1-bp-mismatch linear substrings** matching `INSSEQ` within `±100 bp` of a breakend. However, Pol$\theta$ is error-prone (~1–3% error rate) and frequently primes via **short, imperfect, bulged, or multi-mismatch unimolecular ssDNA fold-back hairpins** (including events where the resulting insertion is short, deleted, or carries 2+ mismatches/indels that shatter exact/1-mm substring matching).

Conversely, **`07_weft_radon`** proved that **Centered Leave-One-Rung-Out (LOO) Boltzmann Radon-Amari** (`markov_buf = 3`, bulge blur $\Delta c \in \{-1,0,+1\}$, exact GC-invariant orthogonal $C^{\text{WC-inv}}$, zero `RNAfold`/`Mfold` thermodynamic circularity) rescues variable-offset hairpins (`Z = +18.95`) and extracts unbiased $4\times 4$ contact matrices even down to tight **`s = 3` (`j - i = 3`)** loops!

**Proposed Primitive (`WEFT-Snapback`):**
1. Apply **ssDNA-adapted LOO-Boltzmann anti-diagonal Radon-Amari** directly to anchored DNA breakend flanks (`L[-100..0]`, `R[0..+100]`) across case-vs-control `dd` contrasts (`POLQ`-WT vs `POLQ`-KO; `BRCA`-deficient vs `BRCA`-proficient; `ecDNA` vs `BFB`/linear amplicons; or `SBS2` vs `SBS13` ssDNA hairpins).
2. Unlike ssRNA (`GU > AC`), **ssDNA hairpins have NO `G·U` wobble** (`G·T` mismatches are destabilizing relative to `G·C`/`A·T`, giving an even sharper strand-agnostic Watson–Crick `C^{WC-inv}` contrast — AND testing **`G·T` vs `A·C` asymmetry** acts as a sharp built-in negative control / non-canonical diagnostic!).
3. Test whether **imperfect, bulge-tolerant, multi-mismatch fold-back stems** carry genuine Pol$\theta$/TMEJ (or APOBEC3A) cohort `dd` signal **strictly beyond** exact-MH + exact-`TINS` + `1-mm TINS` + 1-line `Mfold`/`DNAfold` hairpin MFE + `Lag-1 / Poly-AT` red-noise slope controls!

---

## 2. Proposed `v0.1 → v0.3` Trajectory (Subject to Tier-2 Agent Critical Review!)

- **`v0.1` — Synthetic Fold-Back Breakend Gate (`workspaces/tier2_lab/09_weft_snapback/scripts/`):**
  - Simulate `POLQ`-WT vs `POLQ`-KO breakend cohorts planting variable-offset (`±5..60 bp`) unimolecular snap-back hairpins with: (a) 0 mismatches, (b) 2 mismatches + 1-nt bulge, (c) short/zero `INSSEQ` (invisible to `TINS` substring scanners!), against 4 hostile nulls (dinucleotide-shuffled genomic flanks, GC-heterogeneous $\sigma_g=0.12$, microsatellites/simple repeats, and `Lag-1/Poly-AT` red-noise slope).
  - *Hard Kill Gate:* Must hold FWER $\le 0.05$ on all 4 nulls AND beat `exact-TINS`, `1-mm TINS`, and single-sequence `Mfold`/Turner MFE on imperfect/bulged/short-insert fold-back events!
- **`v0.2` — Real `DEV` Smoke (ONLY After Review Approval + O.J.R. Go-Ahead):**
  - Test strictly on `DEV` splits of (i) `svCapture` `POLQ`-WT vs `POLQ`-KO (specifically the **non-`TINS` / short-`INSSEQ` residual subset**!), and/or (ii) cached PCAWG `SBS2` vs `SBS13` ssDNA hairpin windows (testing `s = 3, 4` non-canonical loop closure around `[-4,+1,+2]`).
- **`v0.3` — Integration Decision:** If real `DEV` signal survives strictly beyond `tins_1mm` + `Mfold` + repeat/mappability guards, either promote to a standalone track or feed directly into `juncmech v2` / `chromatin-repair`.

---

## 3. Fatal-Flaw Questions for Tier-2 Agent to Stress-Test Before Execution
1. **Does `Mfold` / `RNAfold --paramFile=dna_mathews2004` + `tins_1mm` already capture >95% of real biological fold-back priming?** (Is there enough *non-TINS*, *imperfect-stem* `POLQ`-WT vs `POLQ`-KO biology left over to beat a 1-line DNA thermodynamic MFE baseline?)
2. **Low Prevalence / SNR Math:** In `svCapture`, `TINS >= 15` is ~7% of breaks. If imperfect fold-back hairpins without detectable `INSSEQ` are only 2–5% of remaining breaks smeared across `±60 bp` ($K_c \approx 120$ anti-diagonals!), does LOO-Radon clear the `weft-phase` noncoherent squaring-loss / Rayleigh threshold at real `svCapture` sample sizes?
3. **Repeat/Palindrome Confounding:** Genomic inverted repeats and AT-rich microsatellites produce massive DNA palindromes — verify whether `umap k50 == 1.0` + RepeatMasker + `POLQ`-WT vs `POLQ`-KO `dd` cleanly cancels them without stripping away the real signal.

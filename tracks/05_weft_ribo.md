# Track 05 — `WEFT-Ribo`: Mixed-Radix Tree-Shrunk Ribosome PTC/Exit-Tunnel Epistasis & Conditional-Binomial `dd`

- **Triage Verdict:** **TIER 2 — `EXPLORE TOY THEORY FIRST` (Strict 48-Hour Synthetic + Yeast RNase I Gate)**
- **Scores:** Climbability **7.5 / 10** | Upside **7.0 / 10**
- **Origin:** Salvaged & surgically narrowed from parked `weft-ribo` (Hill 3)
- **Strict Scope:** Strictly non-audit (`choros`/`iXnos`/`Riboformer` auditing stays in `weft-audit` Habitat #6); zero CRISPR; cuts jittered downstream mRNA hairpins (`+12..+36 nt`) completely and locks strictly to codons `-6..0` (`PTC` + upper exit tunnel).

---

## 1. Core Mathematical Breakthrough (Orthogonal Alphabet Filtration + Bias-Cancelling Conditional-Binomial `dd`)

### A. Exact 3-Way Amari Pythagorean Alphabet Split ($\mathcal{G}_6 \subset \mathcal{A}_{20} \subset \mathcal{C}_{61}$)
**Crucial math fix:** Alphabet marginalization and discrete IPF do **not** commute! Instead of running separate IPF on coarsened tables, define strictly nested canonical interaction subspaces over codon pairs $(c_i, c_j) \in \mathcal{C}_{61}^2$:
$$\mathcal{E}_{\text{marg}} \;\subset\; \mathcal{E}_{\mathcal{G}_6} \;\subset\; \mathcal{E}_{\mathcal{A}_{20}} \;\subset\; \mathcal{E}_{\mathcal{C}_{61}},$$
where $\mathcal{G}_6$ is the 6-class biochemical alphabet (e.g., Acidic, Basic, Pro/Gly, Hydrophobic, Polar, Aromatic), $\mathcal{A}_{20}$ is the 20 amino acids, and $\mathcal{C}_{61}$ is the 61 sense codons. Sequential $e$-projections yield an **exact 3-way Amari Pythagorean decomposition**:
$$\mathrm{KL}_{\text{codon}} = \underbrace{\mathrm{KL}_{\mathcal{G}_6}}_{25\text{ df (class)}} + \underbrace{\mathrm{KL}_{\mathcal{A}_{20} \mid \mathcal{G}_6}}_{336\text{ df (within-class AA)}} + \underbrace{\mathrm{KL}_{\mathcal{C}_{61} \mid \mathcal{A}_{20}}}_{3{,}239\text{ df (pure syn-tRNA)}}.$$

### B. Conditional-Binomial `dd` (Cancels Arbitrary Nonlinear RNase/Ligation Bias Algebraically!)
For paired treatment vs. control Ribo-seq counts $(K^{\text{treat}}_{i,L}, K^{\text{ctrl}}_{i,L})$ at the exact same mRNA site $(i, L)$ with total count $N_{i,L} = K^{\text{treat}}_{i,L} + K^{\text{ctrl}}_{i,L}$, conditioning on $N_{i,L}$ yields:
$$K^{\text{treat}}_{i,L} \;\big|\; N_{i,L} \;\sim\; \mathrm{Binomial}\!\left(N_{i,L},\; \sigma(\alpha_g + \Delta\eta(x_{i-6:i}))\right).$$
**Every** site-specific, arbitrary nonlinear RNase cleavage, ligation, PCR, or mRNA-abundance bias $b_{i,L}$ cancels **identically** on the native log-odds link! Add **quasi-binomial overdispersion-capped weights** to kill Zipf gene dominance (top 50 genes = 30–50% of Ribo-seq reads) and **hierarchical adaptive sparse Empirical Bayes shrinkage** (Laplace / horseshoe / BLOSUM62 graph Laplacian) for Order-2 ($20^2=400$) and Order-3 tripeptides ($\mathcal{G}_6^3 = 216 \to \mathcal{A}_{20}^3 = 8{,}000$).

---

## 2. Unsolved White Space (Strictly Non-Audit)
- Quantitative, held-out out-of-sample prediction & calibrated mapping of **context-specific drug/KO/disome stalling across all covered codons** ($N_{\text{eff}} \approx 12\text{k–}25\text{k}$ post-ACF) within codons `-6..0`.
- Clean mechanistic separation of **decoding-driven (`syn|AA`)** vs. **PTC/peptidyl-transfer-driven (`AA` / `G6`)** interactions across **yeast 21-nt vs. 28-nt footprints (`GSE115162`)**, **yeast `eIF5A` depletion (`GSE89704`)**, **disomes (`GSE145723`)**, and **bacterial antibiotics (`Cam`/`Lzd` `GSE86536`, `Ery`/`Tel` `GSE61619`, `Δefp` `GSE64488`)**.
- **Oracle Lead Choice:** Lead with **yeast RNase I (`GSE89704`, `GSE115162`)** as the 0-nt exact-frame primary oracle because bacterial MNase has `±1–2 nt` frame fuzziness!

---

## 3. 48-Hour `v0.1` Toy & Yeast Gate (`v0.1 → v0.3`)
- **`v0.1` (48h Gate — Fast Python/JAX, Zero Rust Needed):**
  - **Gate A (Synthetic & Calibration):** Simulate Zipf-skewed Ribo-seq genes with massive nonlinear site RNase bias $b_{i,L}$, ACF along transcripts, and planted `G6`, `AA`, `syn|AA`, and Order-3 tripeptide stalls; verify exact 3-way Pythagorean split, algebraic cancellation of $b_{i,L}$, and gene-clustered null FWER $\le 0.05$.
  - **Gate B (Yeast RNase I `DEV` Smoke — `GSE89704` eIF5A + `GSE115162` 21-vs-28 nt):** Verify (1) strictly positive held-out `ΔLL` / `ΔR²` of shrunk Order-2 + Order-3 tripeptides **above Order-1 + adjacent-pair baseline** (gene-split!), AND (2) clean dissociation of `syn|AA` (21-nt decoding) vs. `AA` (28-nt eIF5A PTC)!
- **`v0.2` (Promote Only If Gates A & B Pass):** Expand to yeast disomes (`GSE145723`) + bacterial antibiotics (`Cam`/`Lzd`/`Ery`/`Tel`/`Δefp`) with MNase frame-uncertainty sensitivity checks.
- **`v0.3`:** Cross-species/drug PTC epistasis atlas + locked `VAL_DEV`/`VAULT_FINAL` gene splits before Fable submission.

---

## 4. Fatal-Flaw Fences
1. **Order-1 + Adjacent-Pair Saturation Risk:** `Cam`/`Lzd` stalling alone may be 80–95% Order-1 + adjacent pairs (`-1, 0`). *Fence:* Must test Order-3 tripeptides + macrolides (`Ery`/`Tel`) + yeast `eIF5A`/21-vs-28/disomes and require strictly positive held-out gain over Order-1 + adjacent pairs!
2. **Zipf Gene Dominance:** Top 50 genes dominate raw read counts. *Fence:* Mandatory quasi-binomial overdispersion-capped site weights + gene-clustered CV/permutations.
3. **Bacterial MNase Fuzziness (`±1–2 nt`):** Never use bacterial MNase as the primary calibration oracle; lead with yeast RNase I.

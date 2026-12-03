# Track 07 — `WEFT-Radon`: Leave-One-Rung-Out (LOO) Boltzmann Radon-Amari for Jittered Non-Canonical / Pseudoknot / `dd` RNA Stems

- **Triage Verdict:** **TIER 2 — `EXPLORE TOY THEORY FIRST` (Strict 48-Hour Synthetic + 1-Day `RNAfold`-Blind Real Check)**
- **Scores:** Climbability **8.0 / 10** | Upside **6.5 / 10** *(sharply bimodal: **8.5 / 10** if non-canonical / pseudoknot / `ΔnusA` `dd` hits; **3.5 / 10** if canonical-only where `RNAfold` dominates!)*
- **Origin:** Direct mathematical diagnosis & rescue of `weft-microbe` Gate 3A (`Rend-seq` $p=0.086$) + parked `weft-rna` (Hill 1)
- **Strict Scope:** Strictly non-audit (`RibonanzaNet`/`RiNALMo` auditing stays in `weft-audit` Habitat #6); zero CRISPR; NEVER compete on single-sequence canonical hairpin AUC vs. `RNAfold` (`~0.90`).

---

## 1. Exact Diagnosis of Gate 3A & Core Mathematical Breakthrough

### Why Fixed-Offset WEFT & `T_diag` Failed on *E. coli* `Rend-seq`
For a hairpin with 3'-foot $-d_n$, stem length $m_n$, and loop length $\ell_n$, stem rungs sit on anti-diagonal $c_n = i + j = -2d_n - 2m_n - \ell_n + 1$, giving **$4\times$ variance amplification**:
$$\operatorname{Var}(c_n) = 4\sigma_d^2 + 4\sigma_m^2 + \sigma_\ell^2.$$
Even $\pm 1.5\text{ nt}$ jitter smears hairpins across **$K_c \approx 20\text{–}30$ disjoint anti-diagonals**, crushing fixed-cell WEFT and fixed-`c` `T_diag` ($Z \approx 0.6, p_{\text{adj}} \approx 0.66$).

### Exact GC-Invariant Contrasts in $\mathcal{H}_2$ (Zero Simpson's Leakage!)
- Naive `WC` has $\mathbb{E}[\mathbf{1}_{\text{WC}}] = \frac{1}{4} + \sigma_g^2$ under GC variance $\sigma_g^2$!
- **Exact GC-Invariant Orthogonal WC Contrast ($\in \mathcal{H}_2$):**
  $$C^{\text{WC-inv}} = (\mathbf{1}_{CG}+\mathbf{1}_{GC}-\mathbf{1}_{CC}-\mathbf{1}_{GG}) + (\mathbf{1}_{AU}+\mathbf{1}_{UA}-\mathbf{1}_{AA}-\mathbf{1}_{UU})$$
  Zero row/col sums and exact zero mean for *any* mixture of GC contents!
- **Exact Orthogonal `GU-vs-AC` Contrast ($\in \mathcal{H}_2$):**
  $$C^{\text{GU-AC}} = \tfrac{1}{2}\big[(\mathbf{1}_{GU}+\mathbf{1}_{UG}-\mathbf{1}_{GG}-\mathbf{1}_{UU}) - (\mathbf{1}_{AC}+\mathbf{1}_{CA}-\mathbf{1}_{AA}-\mathbf{1}_{CC})\big]$$
  GC bias cancels identically to 0; **warning:** carries $-\mathbf{1}_{UU} + \mathbf{1}_{AA}$, so bacterial 3' poly-U tails MUST be masked or controlled by dinucleotide-preserving nulls!

### The Real Statistical Lever: Leave-One-Rung-Out (LOO) Boltzmann Radon-Amari
Linear 2D band-pooling (Operator A) rescues `WC+GU` ($Z \approx 5.2\text{–}7.7$) with zero Rayleigh bias, **but** is underpowered on `GU-vs-AC` ($Z \approx 1.4$) and loses to `RNAfold` on AUC. Naive per-sequence $\text{LSE}_\beta$/hard-max Radon (Operator B) suffers variance-driven Rayleigh hallucination and is just a worse McCaskill partition function.

**Operator C — LOO-Boltzmann Radon-Amari (with $\pm 1\text{ nt}$ Markov buffer & $\Delta c \in \{-1,0,+1\}$ bulge blur):**
For each target rung $r$, compute anti-diagonal alignment weights $\tilde{w}_{n,-r}(c)$ using **ONLY the other rungs** $|r' - r| \ge 2$ scored by $C^{\text{WC-inv}}$, then accumulate the **held-out** base pair $(x^{(n)}_{i(c,r)}, x^{(n)}_{j(c,r)})$ weighted by $\tilde{w}_{n,-r}(c)$ into a $4\times 4$ Amari table!
- **Zero Selection Hallucination:** Under the null (even with GC heterogeneity!), $\tilde{w}_{n,-r}(c)$ is conditionally independent of the held-out rung, eliminating Rayleigh hallucination—whereas aligning stems with `RNAfold` massively hallucinates `WC`, `GU > AC`, and `GC > AU` in pure random noise!
- **SNR Breakthrough:** At $N = 1{,}348$ (`Rend-seq`), lifts `WC+GU` to $Z \approx 22\text{–}24$ and rescues selection-free `GU-vs-AC` to **$Z \approx 4.2$ ($p < 3\times 10^{-5}$)**!

---

## 2. The Only 4 Genuinely `RNAfold`-Blind Targets (No Canonical AUC Contests!)
1. **Unbiased Non-Canonical, Bulge & Apical-Loop Closing Epistasis** (`G·A`, `A·A`, `U·U`, Hoogsteen) in variable-register stems (e.g., **Drosha pri-miRNA `Kim 2021`** across $\pm 15\text{ nt}$ apical-loop jitter; bacterial terminator tetraloop closure).
2. **Selection-Free `GU-vs-AC` Strandedness Proof & Empirical *In Vivo* `GC:AU:GU` Log-ORs** without Turner circularity.
3. **Crossing-Stem / H-Type Pseudoknots** (**Mikl PRF MPRA** *Nat Commun* 2020, strictly homology-clustered by viral backbone!): `RNAfold` cannot represent crossing pairs, whereas Stem 2 is simply a second shifted anti-diagonal via residualized LOO-Radon-Amari.
4. **Causal Perturbation `dd` of Variable-Register Stem Grammar** (**Babitzke `WT vs ΔnusA` `Term-seq`**): exact $S\times 2\times 2\times 4^2$ IPF `dd` on LOO-aligned stem chemistry & center-offset shift $p(c)$.

---

## 3. 48-Hour `v0.1` + 1-Day `v0.2` Make-or-Break Gate
- **`v0.1` (2h, Pure NumPy, Zero Downloads):** Plant hairpins ($N=1{,}348, L=45, m\in[6,9]$, 1-nt bulge rate $0\%$ vs $30\%$, $\sigma_d \in \{0,2,4,6\}\text{ nt}$) + planted sheared `G·A` mismatch + `C-G` apical closure against **4 adversarial nulls** (*E. coli* intergenic dinuc-shuffled, GC-heterogeneous $\sigma_g=0.12$, 3'-poly-U tract, dsDNA palindrome `GU==AC`), plus `RNAfold`-aligned table demonstrating `RNAfold`'s null hallucination.
  - *Hard Gate:* FWER $\le 0.05$ on all 4 nulls, power $>0.95$ on `WC+GU` at $\sigma_d=6$, AND recovers planted `GU-vs-AC` + non-canonical `G·A` at $p_{\text{adj}} < 0.01$ with 0 calls on dsDNA palindrome null.
- **`v0.2` (1-Day Real `DEV` Gate):** Rescue `Rend-seq` (`GSE95211`, U-tract masked) AND test whether **at least one genuinely `RNAfold`-blind biological hit** emerges in **`WT vs ΔnusA` `Term-seq`**, **Drosha pri-miRNA (`Kim 2021`)**, or **Mikl PRF Stem-2 pseudoknots**.
  - *Go / No-Go:* Promote to Tier 1 ONLY if at least one `RNAfold`-blind signal lights up cleanly; otherwise **DROP** (avoiding a "clever way to confirm stems `RNAfold` already finds").

---

## 4. Fatal-Flaw Fences (Updated with `weft-phase` `v0.1`/`v0.2` Theorems)
1. **Existential `RNAfold` Cliff & Noncoherent Squaring-Loss Ceiling (`weft-phase` `v0.2`):** Never chase canonical hairpin AUC. `weft-phase` proved that unknown shift/phase imposes exact quadratic squaring loss ($\text{AUROC}^*_{\text{rot}}(\lambda)=1-\frac{1}{2}e^{-\lambda/4} \approx \frac{1}{2}+\frac{\lambda}{8}$ vs. known-phase $\Phi(\sqrt{\lambda/2})$), destroying 72–79% of low-SNR single-sequence AUROC margin — confirming why `WEFT-Radon` must remain **set-wise / LOO-Boltzmann** (accumulating $m-1$ stem rungs to escape low $\lambda$) and should include a **shift-marginalized Markov/Boltzmann LLR** comparator where relevant.
2. **Asymmetric-Lag Red-Noise Trap (`weft-phase` `M_acf` Audit):** Comparing unequal mean lags/spans leaks non-periodic homopolymer/dinucleotide autocorrelation (which drove ~80% of `M_acf`'s apparent MNase win via poly(dA:dT) slope!). **Mandatory Fence:** Enforce strictly **slope-balanced lag/span contrasts** AND always report a **1-line `Lag-1 / Poly-AT / Poly-U` slope negative control** right alongside Radon statistics.
3. **Kirchhoff Rank-12 Whitening for Overlapping Steps (`weft-phase` `v0.1`):** If aggregating overlapping dinucleotide/stacking features across adjacent stem rungs, project onto the exact **rank-12 Kirchhoff flow-conservation eigenspace** rather than rank-deficient 16-channel covariance.
4. **LOO Bootstrap Threshold ($m \ge 6\text{ bp}$):** Fails on short 3–4 bp stems and cannot work for structural *exclusion* (`m6A`, where no stem exists—must fall back to Linear Op A vs. `RNAfold -p` `p_unpaired`).
5. **Bulge Fragmentation:** 1-nt bulges halve alignment purity unless $\Delta c \in \{-1,0,+1\}$ blur is included and verified in `v0.1`.

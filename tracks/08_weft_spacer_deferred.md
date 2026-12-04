# Track 08 — `WEFT-Spacer`: Dual-Anchor Variable-Spacer Grammar (`Lariat-seq eBP × AG` & Global-Epistasis Cross-Tensor)

- **Triage Verdict:** **TIER 3 — `DEFER (LOW-PRIORITY TOY GATE BEHIND TRACKS 01–07)`**
- **Scores:** Climbability **5.5 / 10** | Upside **7.0 / 10**
- **Origin:** Salvaged from `WEFT-TSS` / `RNA` / `Microbe` variable-spacer pain (Hill 5)
- **Strict Scope:** Strictly non-audit; zero CRISPR; do NOT rebuild scalar spacing curves $\omega(d)$ (already solved by `ProBound` / Einav & Phillips 2019).

---

## 1. Why This Track Is Deferred Behind Tracks 01–07

Leaving WEFT's fixed-coordinate exponential family triggers **three lethal mathematical traps**:
1. **Amari Geometry Breaks:** Marginalizing over a latent spacer $z_n \in [d_{\min}, d_{\max}]$ produces a curved mixture family where Amari's Pythagorean identity fails and Simpson's dependence appears even when $A \perp B \mid z$.
2. **Berkson / Order-Statistic Collider Bias:** Any pipeline that scans for a motif PWM (`YTRAY`, `AAUAAA`, `-35`), aligns to the best hit $\hat z_n$, and runs IPF on the aligned window is **mathematically broken** (`DEV_INSIGHTS.md` §0)—even with an oracle PWM and train/test splits!
3. **The Global-Epistasis / Avidity Mirage (~40–50% Null Risk):** In bacterial `-35/-10`, human `BP × PPT × 3'SS`, and polyA (`AAUAAA × DSE`), **75–95% of apparent epistasis** is trivial additive energy + scalar spacing $\omega(d)$ passed through a saturating sigmoid $\sigma(\cdot)$ (already modeled by `ProBound` and `APARENT2`). Once $\hat\sigma(\hat f_1 + \hat f_2 + \hat\omega(d))$ is honestly removed, residual base-pair-specific $\Psi_d(a, b)$ may be tiny outside of RNA secondary structure (which `Track 07 WEFT-Radon` already targets directly!).
4. **Noncoherent Squaring-Loss & Asymmetric-Lag Red-Noise (`weft-phase` `v0.2` Theorems):** `weft-phase` proved that unknown shift/phase imposes exact quadratic squaring loss ($\text{AUROC}^*(\lambda) = 1 - \frac{1}{2}e^{-\lambda/4}$, destroying 72–79% of low-SNR single-window margin), AND that unequal-mean-lag contrasts leak massive non-periodic poly(dA:dT)/homopolymer red noise! Any future re-activation MUST enforce **slope-balanced lag contrasts + a 1-line `Lag-1 / Poly-AT / Poly-U` slope negative control**.

---

## 2. The Only Collider-Free Formulations Worth Testing (If Ever Unparked)

1. **Exogenous Dual-Physical-Anchor Spacer-Conditioned $4^2$ IPF (`2-Anchor Loom`):** Use orthogonal physical assays (NEVER motif scanning!) for both anchors—specifically **human Lariat-seq `eBP` (`Pineda & Bradley 2018`, 59k–130k eBPs) $\times$ physical 3'SS `AG`**, validated causally against late-2025 **`COMPASS` (87.5k double-variant splicing MPRA)** and **`SF3B1-K700E` vs `WT` `dd`**.
2. **Disjoint-Region Global-Epistasis-Controlled Cross-Tensor:** Fit the exact additive+scalar-spacing+monotone-link null $\hat y_0(x_n)$ first, compute posterior shift weights $\gamma_n(z)$ strictly from $x_{n, I_2}$ alone, and test within-$\hat y_0$-quantile residuals for cross-region $I_1 \times B_{\text{soft}}(z)$ interactions (zero within-motif Berkson bias, 100% global-epistasis removal).
3. **Clean `DEV` Benchmark:** `APARENT` fixed-`AATAAA` randomized sub-library (100k dev slice, physically measured 1-nt cleavage offset $d_n$, zero genomic drift).

---

## 3. Re-Activation Condition (48h `v0.1` Synthetic N2 Kill Gate)
Only open `workspaces/tier2_lab/08_weft_spacer/` **after** Tracks 01–07 have been triaged—and start strictly with the **adversarial N2 null oracle** ($y_n = \sigma(E_A + \log\sum_{d=15}^{21}\exp(\omega(d)+E_B)) + \varepsilon_n$ with zero specific $\Psi_d$):
- Naive PWM-aligned IPF MUST fail on N2 (FWER $> 0.80$);
- Our primitive MUST hold N2 FWER $\le 0.05$ AND beat rigid WEFT by $\ge 3\times$ power on planted cross-spacer pair (S1), spacer-reshaped specificity (S2), and distal-spacer RNA stem (S3).
- Otherwise **DROP** permanently and keep only a tiny `--lag-band` utility if ever needed.

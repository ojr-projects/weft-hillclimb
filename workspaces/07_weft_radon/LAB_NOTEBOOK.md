# Lab Notebook — `07_weft_radon` (`WEFT-Radon`, Chat 8 Exclusive Log)

> **Exclusive log for Chat 8 (`workspaces/07_weft_radon/`).** Promoted from `workspaces/tier2_lab/07_weft_radon/` after passing both the `v0.1` 4-null + pseudoknot synthetic gate and the `v0.2` real-data `RNAfold`-blind `DEV` gate at commit `388928b`.

---

## Entry 001 — 2026-12-04 — `v0.2` — Promoted Baseline (`v0.1` Synthetic + `v0.2` Real `RNAfold`-Blind `DEV` Gate PASSED)

- **Origin & Core Mathematical Primitives (Carried Over from `tier2_lab` Entry 003, commit `388928b`):**
  - **Centered LOO-Boltzmann Radon-Amari (Operator C):** Precomputed anti-diagonal geometry with **exact 4-way Markov buffer** (`|i'-i|, |j'-j|, |i'-j|, |j'-i| >= 3` and local stem window `<= 10`), **bulge blur** ($\Delta c \in \{-1, 0, +1\}$, off-center weight `0.35`), **unsupervised 3'-poly-U tail mask**, **cohort-mean weight baseline** $\bar{w}_{c,s}$, **exact 2-term product-rule cohort delta-method influence function** (jackknife influence correlation `0.999998`, verified post-review `7e3b8822`), and **cohort-band residualized Pass-2** (`c > c1_cohort + 10`) for crossing-stem H-type pseudoknots (eliminating per-sequence `argmax` selection truncation).
  - **Key `RNAfold`-Blind Breakthrough:** Evaluating the LOO-aligned 4×4 Amari table at separation **`s = 3` (`j - i = 3`)** (strictly forbidden in ViennaRNA DP, which requires `j - i >= 4`) using stem alignment at `markov_buf = 3` yields **100% selection-free, zero-Turner-prior detection of non-canonical tetraloop base pairs (`G₁·A₄`, `U₁·G₄`)**.
- **Synthetic `v0.1` Gate (`results/v01_radon_gate.json`, `N=1,348, L=45, 40 reps`, post-review `7e3b8822`):**
  - **4 Adversarial Nulls (`alpha=0.05` 1-sided):** `NaiveBoltz = 1.00 (Z = +111..+140)` and **ViennaRNA 2.8.0 `RNAfold`** hallucinates `WC_inv = +135.0, GU>AC = +44.0, GC>AU = +29.1` on pure `N1` noise. `LOO` holds `WC = 0.00–0.03` across `N1–N3` (including `N3` `Lag1=0.542, PolyU=0.725`) and calibrated `GU-AC / G·A / CG_ap` across all 4 nulls (including `N4` dsDNA palindromes).
  - **8-Cell Jitter/Bulge Grid (`bulge 0%/30% × σ_d 0..6`):** `1.00` power on `WC+GU` (`Z = +13.5..+19.0`) and `CG_ap` (`Z = +9.8..+13.5`), `0.87–1.00` on `GU-AC`, `0.93–1.00` on rung-resolved `G·A`.
  - **Crossing-Stem H-Type Pseudoknot (`N=1,348, L=55`):** `LOO Pass-1 Z = +14.1 -> Pass-2 (Crossing Stem 2) Z = +8.7 (p = 1.55e-18)` vs `Stem-1-Only Null Pass-2 Z = +0.6 (p = 0.287)` (`RNAfold` Stem-2 recall = `31.3%`, only by breaking Stem 1).
- **Real `v0.2` `DEV` Smoke (`results/v02_radon_dev_smoke.json`, post-review `7e3b8822`):**
  - ***E. coli* `Rend-seq` `DEV` (`N=1,348`, `NC_000913.2`, exact `weft-microbe` Gate 3A loci where fixed WEFT failed at `p=0.086`):** Rescued to **`Z_wc = +18.95 (p = 2.32e-80)`** (`High-TE >= 0.7: +18.73` vs `Low-TE < 0.3: +5.52`; GC-matched BG `-0.51`).
  - **3 Genuinely `RNAfold`-Blind Real Hits:**
    1. **`s = 3` (`RNAfold`-forbidden) non-canonical tetraloop pairs in *E. coli*:** sheared **`5'-G₁ · A₄-3'` (`GNRA`)** at **`Z = +4.43`** (**`+5.20, p = 1.0e-7`** High-TE vs `-0.35` Low-TE; `GA_vs_CU = +4.22` flipping **exactly to `-4.22`** on antisense; BG `-0.16`), and directional **`5'-U₁ · G₄-3'` (`UNCG`)** at **`Z = +3.39`** (vs reversed `5'-G₁ · U₄-3' = -0.88`, BG `+0.30`).
    2. **Selection-free `s = 5` oriented `5'-C₀ · G₅-3'` apical closure in *E. coli*:** **`Z = +3.51 (p = 2.2e-4)`** (`High-TE = +3.76`, `Low-TE = +0.18`, `BG = -1.76`).
    3. **Selection-free `GU-vs-AC` RNA strandedness in *B. subtilis* `GSE67058` (`DEV` `N=546`, `910` non-DEV/buffer rows guarded):** **`Z = +2.64 (p = 0.0041)`**, flipping **exactly to `-2.64`** on reverse complement.
  - **Honest Negative Logged:** On *B. subtilis* `WT vs ΔnusA` `dd`, `LOO_Radon` features add **`ΔR² = -0.0113`** above `RNAfold MFE + U-tract` (`0.0618 -> 0.0505`). Do NOT chase `ΔnusA` MFE prediction!
- **Next Steps for Chat 8 (`v0.3` Hillclimb on `DEV`):**
  1. Stage **Mikl 2020 PRF MPRA (`GSE145684`, ~12 MB)** strictly homology-clustered by viral backbone (`DEV h < 50`, `VAL_DEV`/`VAULT_FINAL` sealed) and test whether residualized Pass-2 LOO-Boltzmann Radon-Amari recovers **real crossing Stem-2 pseudoknots** where `RNAfold` is blind.
  2. Test **Drosha pri-miRNA (`Kim 2021`)** variable-register apical/basal non-canonical pairs (`s = 3`, internal bulges, basal `UG`/`CNNC` + mismatched `A·A`/`G·A` rungs across `±15 nt` loop jitter) and contrast against `RNAfold` null-hallucination bias.
  3. Upgrade `mask_polyu_3prime_tail` from first-hit truncation to a **contiguous 3'-suffix rule** (P2 note from `7e3b8822`) and add a full `s = 3..11` selection-free non-canonical + stacking (`rank-12 Kirchhoff`) atlas across `DEV` cohorts.

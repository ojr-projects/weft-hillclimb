# Track 09 (`09_weft_snapback`) — `DROPPED` (Pre-Execution Kill, 2026-12-05)

- **Decision (O.J.R., following independent evaluation `b2ccc402`):** **HARD `DROP` as a standalone track** (zero code written or executed; `eccdna_investigation` & `weft-phase` untouched).
- **Scores:** Climbability **2.5 / 10** | Standalone Upside **2.0 / 10**
- **Core Kill Reasons:**
  1. **Zero new math beyond `07_weft_radon`:** `radon_v01_gate.py` already aligns strictly on pure WC `C_WC_INV` (zero `G·U`) and already uses `C_GU_AC_PURE` (`G·T` vs. `A·C`) on dsDNA palindromes (`N4`).
  2. **Catch-22 between `markov_buf = 3` and `DNAfold`:** Polθ snap-back priming stems are `m = 2–4 bp` (at most `5–6 bp`), giving mean helper rungs $\bar{h}(m, 3) = \mathbf{0.00}$ (`m <= 3`) and `0.50` (`m = 4`). At `p = 2–5%` residual prevalence across `±60 bp` ($K_c = 60\text{–}120$), LOO-Radon yields `Z = 0.00–0.34` (`Z <= 0.15` for `6 bp + 2 mm + bulge` even at `N = 20k/arm`), while any random `100 bp` flank already has `66.8` exact `3-bp`, `16.0` exact `4-bp`, and `140.7` `6-bp <= 2-mm` random hairpins. Long perfect stems (`>= 8 bp`) are trivially dominated by `DNAfold` (`RNAfold --paramFile=dna_mathews2004.par`).
  3. **Wrong geometry & biological null:** Polθ snap-back priming is 1D-anchored at the 3'-OH (`j ∈ [-3, 0]`), not an unanchored 2D search; and upstream APOBEC3A hairpins cancel in `SBS2 vs SBS13` (`G² = 8` in `03_weft_repair`).
- **Salvage Routing (Zero Standalone Track):**
  - Imperfect/bulged `TINS` → banded Smith-Waterman of `INSSEQ` vs. `±100 bp` flank + 1D `j ≈ 0` SD-MMEJ scanner inside `juncmech v2` (post-`AUDIT 3`).
  - APOBEC3A `s = 3, 4` loop closure → pinned `c ∈ {-2, -3}` diagnostic on `SBS2+13 vs matched TCW` inside `03_weft_repair` / `07_weft_radon`.

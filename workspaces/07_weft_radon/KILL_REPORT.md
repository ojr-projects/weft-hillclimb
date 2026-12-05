# Kill Report — Track 07 (`07_weft_radon`, `WEFT-Radon`)

- **Final Verdict:** **`DROPPED / PARKED`** (2026-12-05, following Claude Fable `AUDIT 1`, Pass 1 `NO-GO` at frozen commit `d6e856b`)
- **Governance & Vault Seal Status:** `VAL_DEV` and `VAULT_FINAL` remain **100% SEALED** across all four pillars (`splits/SPLIT_PROTOCOL.md`; zero holdout spent).
- **Audit Record:** [`docs/audit/AUDIT_LOG.md`](../../docs/audit/AUDIT_LOG.md#L1993-L2182) (`7 [BLOCKING]` steers `T07-S1..S7`, `7 [WORDING]` steers `T07-S8..S14`).

---

## 1. Why Track 07 Was Killed (Falsification Against `tracks/07_weft_radon.md` §3 Go/No-Go)

Track 07's own Go/No-Go criterion (`tracks/07_weft_radon.md` §3) required **at least one genuinely `RNAfold`-blind biological signal** so the track would not become *"a clever way to confirm stems `RNAfold` already finds."* Across `v0.2`–`v0.3` `DEV` testing and `AUDIT 1`, every candidate `RNAfold`-blind target failed to clear this bar:

1. ***E. coli* `cUUCGg` / `s=3` Tetraloops Are NOT `RNAfold`-Blind (`T07-S2`, `T07-S9`):**
   - An alignment-free 6-mer regex `CU[ACGU]CGG` recovers the exact same *E. coli* `Rend-seq` `DEV` biology more strongly than `LOO-Radon`: `FG 91/1,348` vs `BG 28/1,348` (Fisher `p = 2.7e-9`) and `High-TE 59/529` vs `Low-TE 20/580` (`p = 5.5e-7`) vs `LOO-Radon × WEFT-Skeleton` `p_iut = 0.005–0.045`.
   - Both a 10-line perfect-stem finder (`G²_D3 = 47.7–82.7`) and **`RNAfold`-MFE tetraloops (`50.2–66.4`)** match or beat `LOO-Radon` (`46.56–75.86`) with the exact same top motifs (`UGC`, `UGG`), because ViennaRNA/Turner 2004 tabulates special-hairpin bonuses for tetraloops + closing pairs (and `UUCG` terminator enrichment has been known in bacterial literature since ~1990).
2. ***B. subtilis* `GU-vs-AC` Strandedness Is Fragile to `s_max` (`T07-S8`):**
   - `z_guac_pure = +2.64 (p = 0.00412)` at `s = 4..24` (`v0.2`) collapses to **`+0.95 (p = 0.172)`** at `s = 3..19` (`v0.3` atlas), while *E. coli* is `+0.45` / `+0.87`. The exact antisense sign-flip (`-2.64`) is an algebraic identity under reverse-complement symmetry of `C_WC_INV`, not an independent biological control.
3. **`Mikl 2020` PRF Crossing-Stem Pseudoknots (Pillar C): Clean Negative (`T07-S12`):**
   - Fixed-register oligo variants within each viral backbone (`N_eff ≈ 1` per backbone) cancel in cohort-mean `M_aln - M_bar`. Within-backbone Pass-2 `S2_energy` yields `delta_r2_pass2` positive on `3/8` backbones and negative on `5/8` (`-0.0265` to `+0.0538`), indistinguishable from noise.
4. ***B. subtilis* `WT vs ΔnusA` `dd` (Pillar B): Clean Negative:**
   - `LOO-Radon` features add `delta_r2 = -0.0113` (`0.0618 -> 0.0505`) below `RNAfold MFE + U-tract` in spatial-block 5-fold CV.
5. **No Valid `VAL_DEV` Holdout Exists for an *E. coli*-Only Headline (`T07-S7`):**
   - All `1,348` *E. coli* sites are `DEV` (zero *E. coli* held out); *B. subtilis* `DEV` is already null on triads (`p_d3_pair = 0.4768–0.8543`) and `s=3`; and Pillar A `VAL_DEV` (*B. subtilis* `Rend-seq` blocks `{0,1,2}`) overlaps Pillar B `DEV` (*B. subtilis* blocks `{0,1}`).

---

## 2. Reusable Methodological & Anti-Mirage Lessons Carried Forward

Even though Track 07 is parked, `AUDIT 1` surfaced three crisp mathematical findings that protect sibling tracks (`01_weft_skeleton`, `02_weft_fiber`, `04_weft_scalefree`, etc.):

1. **Partial-Alignment Mixture Mirage (`T07-S1` & `T07-S3`):**
   - Whenever a sequence aligner aligns only a fraction of sequences (e.g., `45–51%` canonical closing pairs vs `37.5%` chance), the resulting aligned table is a **mixture of a registered component and a misregistered background**.
   - **Consequence 1 (`D_3` inflation):** A mixture of two *pairwise-only* laws is **not** pairwise log-linear (`D_3 > 0`), causing `12–73%` false rejections (`5–29/40`) in `D_3` + rank-2 `WEFT-Secant` IUT when loops have pairwise coupling (`T07-S1` E4). Flat-loop nulls (`N1–N4`) cannot detect this failure mode.
   - **Consequence 2 (`H_2` marginal residual):** Independent positional loop preferences (`L1` 45% G, `L4` 45% A, zero pairing) yield `H_2` residual $\pi(1-\pi)(g-u)(a-u)^T \neq 0$, driving `s=3` `ga_cell` to `mean z = +2.33` (`31/40 > 1.645`, `T07-S3` E2).
   - **Rule for any future alignment-then-epistasis track:** Always test structured nulls with **matched alignment purity and matched positional/pairwise loop marginals** (or test alignment-free directly).
2. **Base-Sharing Softmax-Normalizer Offset (`T07-S6`):**
   - In LOO-Boltzmann weighting, competitor rungs on other anti-diagonals `c'` inside the softmax normalizer $Z$ can share base `i` or base `j` with the target rung `(i,j)`. That induces a $\sqrt{N}$ negative population offset on `z_wc` (`−0.41` at `N=1,348`, `−1.06` at `N=6,400`, `−1.40` on `N3`).
   - One-sided WC detection is conservative (so the Gate 3A rescue stands), but exact zero-mean centering and two-sided/negative readings require excluding base-sharing rungs from the normalizer as well as the numerator.
3. **Verified Reusable Utilities Kept Intact:**
   - Conservative LOO-Boltzmann WC rescue of variable-register Gate 3A hairpins (`z_wc = +16.96..+18.95` in *E. coli*, `+10.99..+16.24` in *B. subtilis*, `BG ≈ 0`).
   - Exact 2-term product-rule cohort delta-method influence function (`M_uni = sum_c w_bar * I_bar`) and exact Amari $H_2$ gradient (`C - (C@c)/T - (r@C)/T + (r@C@c)/T^2`).
   - Contiguous 3'-suffix poly-U mask (`mask_polyu_3prime_suffix`).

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

---

## Entry 002 — 2026-12-05 — `v0.3` — LOO-Radon × `WEFT-Skeleton` MSA-Free 3-Body `cUUCGg` Triad Discovery + Pillars C & D (`DEV` Only, Post-Review Clean)

- **Code & Engine Upgrades (`scripts/radon_v03_engine.py`, `radon_v03_terminators_triads.py`, `radon_v03_mirbase_dev.py`, `radon_v03_mikl_prf_dev.py`):**
  1. Upgraded `mask_polyu_3prime_tail` to a **contiguous 3'-suffix rule** (`mask_polyu_3prime_suffix`, `max_gap=1`, fixing P2 from review `7e3b8822`).
  2. Built full separation-resolved `s = 3..11` selection-free non-canonical & oriented-closure atlas (`markov_buf = 3`, bulge blur `Δc ∈ {-1,0,+1}`, exact 2-term cohort delta-method IF).
  3. **Cross-Feed Integration (`docs/CROSS_FEED_NOTES.md` §2):** Built `align_center_loo_disjoint` + `analyze_loo_triad`, aligning hairpin centers `c_hat` strictly using **ONLY outer stem rungs** satisfying `|i'-x|, |j'-x| >= 3` (`markov_buf = 3`) for **ALL 3 triad bases** `x ∈ {i, j, k}`, then feeding the exact integer `4×4×4` table directly into Chat 1's read-only `weft_skeleton.py` + `weft_skeleton_v2.py` (`pythagorean_decompose`, exact within-`k` permutation, and `calibrate_weft_secant_excess` IUT).
- **Spontaneous Fresh Internal Code & Data Integrity Review (`42e70a39`):**
  - Audited all 4 `v0.3` scripts + `SPLIT_PROTOCOL.md` vault guards line-by-line.
  - Passed `radon_v03_engine.py`, `radon_v03_terminators_triads.py`, and `radon_v03_mikl_prf_dev.py` **clean** (exact parity/offset math, strict `markov_buf=3` disjointness, exact delta-method IF, verified 2,755/2,755 1-to-1 `fs_downstrvar`/`pKiss` match & `GSM4331008` column order).
  - Caught & fixed **1 P0 bug** in `extract_mirna_family_root` (`radon_v03_mirbase_dev.py`: regex `(-\d+)+$` had stripped family numbers from non-lettered miRNAs like `hsa-mir-21 -> mir`) + **1 P2 defensive CDF clamp** (`cdf[:, -1] = 1.0`); re-ran `radon_v03_mirbase_dev.py` cleanly.
- **Key `v0.3` Results (All `DEV`-Only, `VAL_DEV`/`VAULT_FINAL` Sealed):**
  1. **Null Calibration (`N1–N4`, 25 reps each, `markov_buf=3`):** Exact $\chi^2_{27}$ null calibration for `L1_L4_L3` and `L1_L4_C3` (`mean G²_D3 = 24.8–27.7`, `FP rate = 0.00–0.04 <= 0.05` across `N1` dinuc, `N2` GC-het, `N3` poly-U red noise, `N4` dsDNA palindrome); planted 3-body tetraloop positive control (`σ_d = 4 nt`) recovered at `G²_D3 = 219.4 (p_IUT = 0.0066)` and `111.8 (p_IUT = 0.0066)` with zero MSA.
  2. **BREAKTHROUGH — MSA-Free, Selection-Free 3-Body `cUUCGg` (`5'-C₀·(U₁·N₂·C₃·G₄)·G₅-3'`) Base Triples in *E. coli* `Rend-seq` `DEV` (`results/v03_terminators_triads.json`, `N = 1,348`, `keep_len = 40`):**
     - All three faces of the canonical `cUUCGg` tetraloop-closure triad pass **BOTH** `D_3` AND **`WEFT-Secant` IUT (`[d3_not_K2_mixture_excess]`)** with a **sharp `High-TE` vs `Low-TE` vs `BG` functional dose-response**:
       - **`(L1, L4, L3)` (`U₁·C₃·G₄`, top motif `UGC +18.5`):** `All G²_D3 = 46.6 (p = 0.015, IUT = 0.015)` | **`High-TE (n=529) = 47.7 (p = 0.015, IUT = 0.015)`** | `Low-TE (n=580) = 25.2 (p = 0.657)` | `BG (n=1,348) = 20.2 (p = 0.851)`.
       - **`(L1, L4, C5)` (`U₁·G₄ × 5'-C₀`, top motif `UGC +14.2`):** `All G²_D3 = 41.4 (p = 0.045, IUT = 0.045)` | **`High-TE = 58.7 (p = 0.005, IUT = 0.005)`** | `Low-TE = 25.9 (p = 0.607)` | `BG = 29.1 (p = 0.373)`.
       - **`(L1, L4, C3)` (`U₁·G₄ × 3'-G₅`, top motif `UGG +17.8`):** `All G²_D3 = 57.5 (p = 0.005, IUT = 0.005)` | **`High-TE = 75.9 (p = 0.005, IUT = 0.005)`** | `Low-TE = 22.8 (p = 0.786)` | `BG = 36.3 (p = 0.149)`.
     - Full `s = 3..11` atlas confirms `s=3` `GA-CU = +4.23` (`G₁·A₄ = +3.81`, `U₁·G₄ = +3.43`), `s=5` oriented `C₀-G₅ = +3.57`, and `s=7` `GU-vs-AC = +2.53` (whereas *B. subtilis* `DEV` `N=548` shows WC stems + pooled `GU-vs-AC` without `E. coli`'s `cUUCGg` tetraloop 3-body spike, `D_3 p = 0.50–0.85`).
  3. **Pillar D Biological Specificity Control — `miRBase v22` Pri-miRNA `DEV` (`results/v03_mirbase_dev.json`, family-clustered `h < 50`, `22,755` vault/val skipped):**
     - **Human `hsa_dev` (`N=586`, `491` families, `±5 nt` jitter):** `Z_wc = +9.63` (`Null = -0.86`); all 5 tetraloop 3-body triads NULL (`p = 0.21–0.98`).
     - **Metazoan `DEV` (`N=6,404`, `4,560` families, `≤3/family`, `±5 nt` jitter):** `Z_wc = +26.13` (`Null = -2.84`), symmetric WC (`AU +20.77, UA +21.98, CG +21.30, GC +21.05`), **ZERO `s=3` tetraloop spike (`G.A = -1.10, U.G = +0.70`)** and **ZERO 3-body tetraloop triads (`p = 0.06–0.56`)** — matching pri-miRNAs' large 10–15 nt apical loops vs bacterial terminator tetraloops!
  4. **Pillar C Honest Negative / Diagnosis — `Mikl 2020` PRF (`results/v03_mikl_prf_dev.json`, `GSE145684` `DEV`, `8` viral backbones, `1,369` vault/val skipped):**
     - Within-backbone variants in `fs_downstrvar.csv` share a **fixed register** (`N_eff = 1` per backbone), so cohort-mean `w_bar` cancels the stem in `M_aln - M_bar`. Within-backbone Pass-2 `S2_energy` adds positive out-of-fold CV `ΔR²` above `RNAfold MFE + GC` on `simian srv1 retrovirus` (`ΔR² = +0.0538`, partial $\rho = +0.209, p = 0.016$) and `west nile virus` (`ΔR² = +0.0427`), but negative on `SARS-CoV` (`-0.0265`) and `HERV-K10` (`-0.0229`). Logged honestly; do not oversell `Mikl PRF` as a multi-locus pseudoknot cohort.
- **Ready for `AUDIT 1` Decision:** Track `07_weft_radon` now has a crystal-clear, `RNAfold`-blind, MSA-free `DEV` package (Gate 3A rescue + `s=3` non-canonical `GNRA`/`UNCG` + `s=5` oriented `C-G` + MSA-free 3-body `cUUCGg` `WEFT-Skeleton`/`WEFT-Secant` triads with `High-TE` vs `Low-TE` vs `BG` vs `miRBase` specificity) ready for `AUDIT 1` handoff whenever O.J.R. gives the nod!

---

## Entry 003 — 2026-12-05 — `AUDIT 1` Freeze (`v0.3` Submitted to Claude Fable)

- **40-Rep `N1–N4` Triad Null Calibration (`scripts/radon_v03_triad_null_cal.py` -> `results/v03_triad_null_calibration.json`, `24.61s`):**
  - Across `40` replicates (`N=1,348, L=45, markov_buf=3, c_parity=1, n_boot=60`):
    - **`L1_L4_L3_tetraloop_core`:** `mean_g2_d3 = 25.64..27.72`, `fpr_boot_d3_alpha05 = 0.000..0.050`, **`fpr_iut_alpha05 = 0.000..0.025`** (`<= 1/40` across all 4 nulls).
    - **`L1_L4_C5_loop_x_C5`:** `mean_g2_d3 = 26.74..28.43`, `fpr_boot_d3_alpha05 = 0.050..0.100`, **`fpr_iut_alpha05 = 0.000..0.075`**.
    - **`L1_L4_C3_loop_x_C3`:** `mean_g2_d3 = 27.71..28.01`, `fpr_boot_d3_alpha05 = 0.025..0.050`, **`fpr_iut_alpha05 = 0.000..0.050`**.
    - **`C5_C3_L1_close_x_L1`:** `mean_g2_d3 = 25.64..29.95`, `fpr_boot_d3_alpha05 = 0.000..0.100`, `fpr_iut_alpha05 = 0.000..0.100` (`4/40` on `N3_polyU_rednoise`; adjacent `C5`/`L1` under `stay=0.35` lag-1 red noise; null in real *E. coli* `p=0.2687`).
- **Pre-Freeze Internal Audit (`af79a24c`) & Automated Parity Verification (`scripts/verify_handoff_parity.py`):**
  - Eliminated double-gating `D_3` bias & non-exchangeable tolerance in `radon_v03_triad_null_cal.py` (re-ran `24.61s`), fixed `markov_buf=3` / `p <= 0.01` / *B. subtilis* `0.4768..0.8543` wording in the handoff, and removed hardcoded literals in `verify_handoff_parity.py`.
  - Verified **`59/59` checks PASSED**: exact byte-for-byte SHA256 locks for `SPLIT_PROTOCOL.md` + all 7 analysis scripts, contextual regex parity against all 6 JSON artifacts, and static/output `VAL_DEV`/`VAULT_FINAL` seal checks across Pillars A–D.
- **Handoff Packet Written:** [`docs/audit/HANDOFF_07_WEFT_RADON_AUDIT_1.md`](../../docs/audit/HANDOFF_07_WEFT_RADON_AUDIT_1.md). Track `07_weft_radon` frozen at `CONFIRMATORY — AWAITING AUDIT (AUDIT 1)`.

---

## Entry 004 — 2026-12-05 — Track `07_weft_radon` Dropped / Parked (`AUDIT 1` Post-Mortem)

- **Claude Fable `AUDIT 1`, Pass 1 Verdict (`docs/audit/AUDIT_LOG.md` lines 1993–2182, audited `d6e856b`):** **`NO-GO` on unsealing `VAL_DEV`** (`7 [BLOCKING]` steers `T07-S1..S7`, `7 [WORDING]` steers `T07-S8..S14`). Zero holdouts were unsealed (`VAL_DEV` & `VAULT_FINAL` remain 100% sealed).
- **Kill Decision (`O.J.R.` 2026-12-05):** Parked cleanly as **`DROPPED`** under `tracks/07_weft_radon.md` §3's Go/No-Go rule:
  1. The *E. coli* `cUUCGg` / `High-TE` signal is real, **but NOT `RNAfold`-blind** (`T07-S2`, `T07-S9`): an alignment-free 6-mer `CU[ACGU]CGG` (`p = 2.7e-9` vs BG; `5.5e-7` High-TE vs Low-TE), a 10-line stem finder (`G²_D3 = 47.7–82.7`), and `RNAfold`-MFE tetraloops (`50.2–66.4`) all match or beat `LOO-Radon`.
  2. `D_3` + IUT under partial alignment (~45–51% canonical closing pair vs 37.5% chance) rejects pairwise-only loop mixtures at `12–73%` (`T07-S1`), and `s=3` `G·A`/`U·G` fires on independent loop positional marginals (`T07-S3`).
  3. Base-sharing rungs in the LOO softmax normalizer induce a $\sqrt{N}$ negative bias on `z_wc` (`−0.41` at `N=1,348`, `−1.06` at `N=6,400`, `T07-S6`); *B. subtilis* `GU-vs-AC` is `s_max`-fragile (`+2.64 -> +0.95`, `T07-S8`); `ΔnusA` and `Mikl PRF` (`T07-S12`) are clean negatives; and no uncontaminated *E. coli* `VAL_DEV` holdout exists (`T07-S7`).
- **Full Post-Mortem & Reusable Lessons:** See [`KILL_REPORT.md`](KILL_REPORT.md). Cleaned up the stray root file flagged in `T07-S14`.

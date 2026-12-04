# Lab Notebook — `02_weft_fiber` (`WEFT-Fiber`)

> **Exclusive log for Chat 2 (`workspaces/02_weft_fiber/`).** Sibling chats may read this freely; only Chat 2 writes here.
> Log every iteration (`v0.1`, `v0.2`, ...), Alternating-Sign Nucleosome Theorem checks, sliding-nucleosome leakage tests, enzyme-rate $\bar m_r$ calibration, fresh internal code-review fixes, and "Stone's Throw" checks.

---

## Entry 000 — 2026-12-04 — Workspace Initialized
- Ready to build `v0.1` Boltzmann chromatin simulator (`workspaces/02_weft_fiber/scripts/v01_fiber_boltzmann.py`) and verify live download/depth for targeted `DAF-seq` (*Nat Biotech* 2025), `ONT-SMF`, and amplicon SMF (`GSE155069`).
- Hard fence: NEVER target shallow 30–100× genome-wide `Fiber-seq` for single-locus $k \ge 3$.

---

## Entry 001 — 2026-12-04 — `v0.1` Boltzmann Chromatin Physics Simulator, Exact $2^3$ Engine, 3 Confounder Traps & Live `v0.2` Data Audit

- **Scripts & Artifacts:**
  - `workspaces/02_weft_fiber/scripts/bitplane_popcnt.c` (C99 `u64` `AND` + `__builtin_popcountll` + cubic IPF screen; auto-compiled to gitignored `scratch/02_weft_fiber/bitplane_popcnt.so`)
  - `workspaces/02_weft_fiber/scripts/weft_fiber_core.py` (exact cubic no-3-way IPF, $q=2$ Pythagorean CMI 5-regime split, exact $O(N)$ conditional $2^3$ Fisher, exact stratified discrete-convolution Fisher with bidirectional exponential tilting, exact margin-invariant $2 \times 2^3$ & $2 \times 2^2$ `dd`, fixed-width $\bar m_r$ stratification)
  - `workspaces/02_weft_fiber/scripts/v01_fiber_boltzmann.py` $\to$ `workspaces/02_weft_fiber/results/v01_boltzmann_results.json`
  - `workspaces/02_weft_fiber/scripts/v01_verify_data_access.py` $\to$ `workspaces/02_weft_fiber/results/v01_data_access_manifest.json`

### 1. Exact Mathematical Verification (`Test 0`)
- **Alternating-Sign Nucleosome Theorem** ($w_N = 10$, $\theta_{1\dots k} = (-1)^k \log(1+w_N)$): max error `8.88e-16` across $k = 2, 3, 4$.
- **Sliding-Nucleosome Leakage Theorem (NEW!):** For a single sliding 147 bp nucleosome with non-overlapping weight $W_0 = 1 + w_0$ and motif-cover weights $(w_1, w_2, w_3, w_{12}, w_{23}, w_{123})$:
  $$\theta_{123} = \log\frac{W_0(W_0+w_2+w_3+w_{23})(W_0+w_1+w_3)(W_0+w_1+w_2+w_{12})}{(W_0+w_3)(W_0+w_2)(W_0+w_1)(W_0+w_1+w_2+w_3+w_{12}+w_{23}+w_{123})}.$$
  Verified to `<= 9.16e-16` across all 3 geometries, proving the exact **negative-to-positive sign flip** as outer motif span widens past a single nucleosome footprint:
  - `compact_50bp` (`-25, 0, +25`): $\theta_{123} = -0.2747$ (`abs_err = 0.0`)
  - `mid_90bp` (`-45, 0, +45`): $\theta_{123} = +0.0417$ (`abs_err = 5.41e-16`)
  - `wide_160bp` (`-80, 0, +80`, $w_{123}=0$): $\theta_{123} = +0.1662$ (`abs_err = 9.16e-16`)
- **`WEFT-Skeleton` $q=2$ Pythagorean CMI Identity** ($I(i;j\mid k) = \Delta_{ij\mid k}^{(2)} + D_3$): max identity error `8.07e-17`, `5/5` regimes (`INDEPENDENT`, `CHAIN`, `POTTS_TRIANGLE`, `SYNERGY_3BODY`, `COMPETITION_3BODY`) classified accurately.
- **C `u64` Bitplane Parity:** `max_count_diff = 0`, `max_z_diff = 2.61e-11` across `M=20, N=3173, S=8`.
- **Deep-Tail Bidirectional Tilting & `exact_dd_2x2`:** Verified exact `p_two / p_pos = 2.000000` at `p_pos = 1.09e-158`, and `exact_dd_2x2` null invariance (`p_two = 0.427`) + recovery at `±1.5 k_B T` (`p = 1.33e-56`, `2.87e-115`).

### 2. Three Novel Confounder Traps Discovered & Defeated (`Tests 1–3`)
1. **Trap 1 — Equal-Quantile Valley-Straddling Trap on Bimodal Enzyme Heterogeneity (`Test 1`, `M=15`, `455` triplets, `R=50`):**
   - On `85% Beta(3,17) + 15% Beta(17,3)` at $N=10\text{k}$ ($\hat\theta_{123}^{\text{unstrat}} = +1.170\,k_B T$):
     - **Oracle-Fail 1A (Unstratified):** `FWER_pos = 1.00`.
     - **Oracle-Fail 1B (Equal-quantile `S=8` on `M_flank=40`):** `FWER_pos = 0.82` (`0.60` at $N=5\text{k}$) because quantile bin `75–87.5%` straddles the empty valley and mixes both modes!
     - **Defense (Fixed-width value-space `B=20`, $\Delta \bar m_r \le 0.05$):** crushes `FWER_pos` to **`0.02 / 0.00 / 0.04`** (`M_flank = 15 / 40 / 100`) at $N=10\text{k}$, and `0.00 / 0.00 / 0.00` at $N=1\text{k}, 5\text{k}$!
   - On skewed `Beta(4,1)` at $N=10\text{k}$: `Unstrat = 1.00` $\to$ `FixedW-B20 = 0.04` (`M_flank=40, 100`).
2. **Trap 2 — Raw Protection Binarization Sign-Flip Trap (`Test 2`, static nucleosome $w_N=10$, `R=100`):**
   - Proper TF-bound encoding ($z_i=1$ iff TF bound): at $N=10\text{k}$, canonical $\hat\theta_{12\mid z_3=0} = +2.396$ (marginal $+1.980$), $\hat\theta_{123} = -2.396$ vs exact $\pm\log(11) = \pm 2.398$; one-sided synergy `FPR_pos = 0.00` (vs Oracle-Fail 2A unsigned two-sided `FPR = 1.00`).
   - **Oracle-Fail 2B (Raw protection binarization $y_i=1$ conflating TF + nucleosome):** flips sign to **$\hat\theta_{123}^{(y)} = +3.427\,k_B T$, `FPR_pos = 1.00`**!
   - Conditioning on `Nuc = 0` cancels $w_N$ identically: $\hat\theta_{12} = -0.0008$, $\hat\theta_{123} = +0.0007$, `FPR_two = 0.02`.
3. **Trap 3 — Outer-Flank Collider Amplification of Sliding Nucleosomes (`Test 3`, 1D Tonks gas, $N=10\text{k}$, `R=100`):**
   - `3A_compact_50bp_neg` (`-25, 0, +25`): Tonks $\theta_{123} = -0.2286$ (`FPR_pos = 0.00`, `FPR_two = 0.72`).
   - `3B_mid_90bp_crossover` (`-45, 0, +45`): Tonks $\theta_{123} = +0.0987$ (`FPR_pos = 0.18`; outer-flank `Nuc=0` amplifies to `+0.5336`, `FPR_pos = 0.24`).
   - `3C_wide_160bp_signflip` (`-80, 0, +80`): unconditioned `FPR_pos = 0.03`, **but Oracle-Fail 3 (`outer_flank_Nuc0` at $\pm 170$ bp) traps a single sliding nucleosome in the cavity and amplifies fake positive synergy to $\hat\theta_{123} = +0.7194\,k_B T$, `FPR_pos = 0.69`!**
   - **WEFT-Fiber Defenses:** `inter_motif_linker_Nuc0` (`FPR_pos = 0.02–0.03`, `FPR_two = 0.01–0.02`) and `runlen_filter_70bp` (`FPR_pos = 0.03–0.04`, `FPR_two = 0.02–0.04`) eliminate sliding leakage across ALL 3 enhancer spans, and `3D_multi_CRE_2kb` (`-2000, 0, +2000`, `DAF-seq`/`ONT-SMF` regime) has zero physical leakage (`mean theta_123 = +0.017`, `FPR_pos = 0.03`, `FPR_two = 0.05`) without any conditioning!

### 3. Signal Recovery, Margin-Invariant `dd`, & `< 5 ms` `u64` Bitplane Speed (`Test 4`)
- **Test 4A (`M=50`, `19,600` triplets, bimodal enzyme het + planted hub `(0,1,2)` $\theta_{012}=+1.5\,k_B T$ + Potts pairwise triangle `(3,4,5)` $\theta_{ij}=+1.2, \theta_{345}=0$, `R=30`, Fixed-Width `B=20`, `M_flank=60`):**
  - Bonferroni power (`alpha = 2.55e-6`): **`50.0%` at $N=1\text{k}$**, **`96.7%` at $N=2\text{k}$**, **`100.0%` at $N=5\text{k}, 10\text{k}$** (`single-test 0.05` power = `100%` at all $N$); unbiased CMLE `+1.477` to `+1.515`.
  - Potts pairwise triangle Bonferroni FPR = **`0.00`** at all $N$ (`theta_cmle = -0.0005` at $N=10\text{k}$); background `19,599`-triplet FWER = **`0.00 / 0.00 / 0.033 / 0.033`** across $N = 1\text{k}/2\text{k}/5\text{k}/10\text{k}$.
  - `WEFT-Skeleton` Pythagorean regime accuracy on dominant stratum at $N=5\text{k}, 10\text{k}$: `100%` hub, `96.7–100%` Potts triangle.
- **Test 4B (Haplotype `dd`, `R=100`):** Under massive marginal ($\Delta\mu=(+1.2,-0.8,+0.8)$) + pairwise ($\Delta\theta_{12}=+0.8$) shifts with shared $\theta_{123}=+1.0$:
  - **Oracle-Fail naive $\Delta P(1,1,1)$:** `FPR = 1.00` at all $N$.
  - **WEFT-Fiber Exact `dd`:** Null FPR = `0.04 / 0.08 / 0.04` ($N=1\text{k}/5\text{k}/10\text{k}$); Alt power ($\Delta\theta_{123} = -1.5$) = **`0.93`** ($N=1\text{k}$) and **`1.00`** ($N=5\text{k}, 10\text{k}$), $\widehat{\Delta\theta}^{\text{CMLE}} = -1.507$.
- **Test 4C (`u64` Bitplane Benchmark, `M=50`, `19,600` triplets, `N=10k`):**
  - `S = 1` full scan: **`2.43 ms` median** (`2.36 ms` min; pack `0.37 ms`) — clears `< 5 ms` gate with `2x` margin!
  - `S = 8` stratified scan: `10.15 ms` median (pack `0.56 ms`).
  - Exact conditional Fisher: **`302.5 us`** (`S=1`), **`1068.7 us`** (`S=8` exact convolution).

### 4. Fresh Internal Code & Math Integrity Review (Subagent `4189159f`)
- **Bugs Caught & Fixed:**
  1. **P0:** Added missing non-overlapping nucleosome weight $W_0 = 1 + w_0$ to `Test 0B` Sliding-Nucleosome formula (error `0.2866 -> 0.00..9.16e-16`) and added `compact_50bp` (`-25,0,+25`) so the full negative $\to$ crossover $\to$ positive progression is proven.
  2. **P1:** Implemented bidirectional exponential tilting in `_exact_fisher_from_active` (eliminated 2× opposite-tail underflow in `p_two` at `1e-158` and fixed `theta_cmle = ±inf` boundary tilting).
  3. **P1:** Added shape guard + `Test 0F` unit verification for `exact_dd_2x2`.
  4. **P2 (5 items):** Raised C `solve_ipf_delta` cap to 40 iterations with relative tol; NULL/empty-stratum C pointer guards; strict binary `Z` and `strata` range checks in `pack_stratified_bitplanes`; empty-input guard in `compute_flank_strata`; exact IPF `-delta` sign in `pythagorean_cmi_2x2x2`.
- **Re-Run Confirmation:** Full `v01_fiber_boltzmann.py` re-run passed cleanly (`55.97 s`), regenerating `results/v01_boltzmann_results.json`.

### 5. Live `v0.2` Data Access Verification (`results/v01_data_access_manifest.json`)
- **Data Correction:** `GSE155069` in the original brief is ChIP-seq (H3K4me1/Otx2), NOT SMF! Verified exact live Krebs SMF accessions: **`E-MTAB-9033`** (Amplicon SMF) and **`E-MTAB-9123`** (Bait-capture SMF) (*Sönmezer et al., Mol Cell 2021*).
- **`DAF-seq` (`PRJNA1203351`, *Nat Biotech* 2025, StergachisLab) + Zenodo `15391983` (`830 MB`):**
  - `SRR33130343`: `GM12878 UBA1 M.SssI + SsDddA processed data` (`184,071` multi-kb reads, `79 MB`!)
  - `SRR33130353` & `SRR33130354`: `GM12878 0.25 uM` (`17,926` reads) & `1 uM` (`25,230` reads) `SsDddA 20 min phased NAPA Reads` — **real experimental enzyme-concentration negative control + phased haplotype `dd`!**
  - `SRR33130352`: `COLO829BLT Targeted DAF-seq with Deamination Calls` (`172,011` reads)
  - `SRR33130898`: `Heart SLC39A4 Targeted DAF-seq` (`1,296,755` reads, `492 MB`)
- **`ONT-SMF` (`E-MTAB-14663`, Boulanger & Krebs *Mol Cell* 2026):** `SMF-ONT in S2 and OSC Drosophila cell lines` — LIVE!

- **Decision:** **`v0.1` CLEARED!** Proceed directly to `v0.2` (first lock `splits/SPLIT_PROTOCOL.md` before touching any real locus data!).

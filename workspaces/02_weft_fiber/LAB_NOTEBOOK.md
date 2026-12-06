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

---

## Entry 002 — 2026-12-04 — `v0.2` Real-Data `DEV` Pilot (`PRJNA1203351` Targeted `DAF-seq`): Vault Seal, PCR-Duplicate Mirage Catch, Nucleosome Phase Waves & Verified Rewiring Signals

- **Locked Split Protocol (Before Any Download):**
  - [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md) & [`splits/split_manifest.json`](splits/split_manifest.json) (SHA256 `318867305996542d950bb61d4f29b4036ffa0c39e6508a8f41d1d0562bc83b4a`), enforced first-line via [`scripts/vault_guard.py`](scripts/vault_guard.py).
  - Disjoint loci: **`DEV`** (`NAPA`, `WASF1`, `C1`, `C2`), **`VAL_DEV`** (`C3`, `C4`, `TCL1A` — physically sealed), **`VAULT_FINAL`** (`C5`, `NDP`, `UBA1`, `SLC39A4` — physically sealed).
- **Scripts & Artifacts:**
  - `scripts/v02_catalog_runs.py` $\to$ `results/v02_run_catalog.json`
  - `scripts/v02_download_and_locate_dev.py` $\to$ `results/v02_dev_loci_coords.json` (`NAPA` `chr19:47,513,991-47,519,477`, `WASF1` `chr6:110,176,394-110,181,935`, `C1` `chr6:52,723,952-52,729,272`, `C2` `chr22:37,029,079-37,034,130`)
  - `scripts/v02_extract_fibers_dev.py` $\to$ `results/v02_extraction_qc.json` (3-letter 4-contig strand-aware alignment + opposite-strand endogenous germline SNP masking; >200:1 `CT`/`GA` strand purity across all 9 `DEV` runs!)
  - `scripts/v02_analyze_dev.py` $\to$ `results/v02_dev_results.json`
  - `scripts/v02_diagnose_c2.py`, `scripts/v02_forensic_c2.py`
  - `scripts/v02_dedup_and_retest.py` $\to$ `results/v02_dedup_dev_results.json`
  - `scripts/v02_inspect_survivors.py` $\to$ `results/v02_survivors_and_mde.json`

### 1. Real-Data Negative Controls & Oracle-Fail Proofs (`results/v02_dev_results.json`)
- **Exp 1 (`SRR33130903`, `GM12878 NAPA Untreated`, `N = 7,864` full-span fibers):** `CT`/`GA` background conversion `0.2–0.3%`, false open-bin rate `0.00096`, **0 false hits**.
- **Exp 2A (Real 50/50 Bimodal Enzyme-Failure Mixture: Real `NAPA` Untreated + Real `NAPA` Treated):**
  - **Oracle-Fail Unstratified:** `250/250` checked top triplets exploded with fake $\theta_{123} < 0$ (matching the `v0.1` Alternating-Sign Theorem for `(0,0,0)` dropout!).
  - **WEFT-Fiber Fixed-Width `(strand × B=20)` Leave-Triplet-Out:** crushed `250 -> 0` positive and `250 -> 1` negative.
- **Exp 2C (Real Split-Rate `dd` Null — identical `GM12878` chromatin split into low vs high external $\bar m_r$ halves):**
  - Oracle-Fail naive $\Delta P(1,1,1)$ Bonferroni FPR = `0.332` (`NAPA`), `0.060` (`WASF1`), `0.520` (`C1`), `0.988` (`C2`) $\to$ **WEFT-Fiber Exact `dd` Bonferroni FPR = `0.000`, `0.000`, `0.000`, `0.008`**!

### 2. Major Anti-Mirage Catch (#4) & Chromatin-Physics Finding (#5)
- **Trap 4 — Massive Un-Deduplicated PCR Duplicates in Targeted `DAF-seq` (`results/v02_dedup_dev_results.json`):**
  - Un-deduplicated `ONT_K562_C2` (`N_raw = 5,027`) initially produced **64 long-range positive 3-way hits (`p = 3.81e-11`, `+44 nats` fake 5-fold CV $\Delta\text{LL}_3$, `20–40` "strand-replicated"!) and 38 fake 3-way `dd` hits**.
  - Forensic `NN-RMSE` clustering across 40 bins revealed a **razor-sharp bimodal valley at `RMSE = 0.10–0.14`** separating PCR copies of the exact same original deaminated molecule (`RMSE 0.02–0.08`) from independent DNA molecules (`RMSE 0.16–0.30`):
    - `ONT_K562_C2`: `5,027` raw $\to$ **`976` unique molecules (`19.4%` unique, mean `5.15` PCR copies, max clone `29`)**
    - `ONT_GM12878_C2`: `2,319` raw $\to$ **`835` unique (`36.0%` unique, max clone `24`)**
    - `ONT_GM12878_NAPA`: `2,510` raw $\to$ **`1,388` unique (`55.3%` unique)**
    - `WASF1` / `C1`: `72%–78%` unique (`567–900` unique molecules).
  - **Result of Molecular-Deamination PCR Deduplication (`RMSE < 0.14`):** ALL **`64`** fake `K562_C2` long-range 3-way hits and ALL **`38`** fake 3-way `dd` hits collapsed straight to **`0`**!
- **Trap 5 — Long-Range 200 bp Nucleosome-Array Translational Phase Waves:**
  - Residual correlation eigenvectors (after regressing out global $\bar m_r$) revealed crystalline 200 bp alternating nucleosome arrays spanning `> 1.4 kb` across all 4 `DEV` loci (`K562_C2` PC1 ACF lags 100..700 bp: `[-0.97, +0.96, -0.94, +0.92, -0.89, +0.86, -0.84]`; `GM12878_C2`: `[-0.96, +0.98, -0.94, +0.94, -0.91, +0.91, -0.88]`; `C1`: `[-0.92, +0.95, -0.91]`; `WASF1`: `[-0.88, +0.88, -0.81]`).
  - Lesson: dense 1D Tonks-gas nucleosome arrays propagate steric phase correlations far beyond `147 bp`; future 3-way discovery should anchor on open CREs/TFBS rather than blind closed-array 100 bp grids.

### 3. Verified Post-Dedup, Strictly External LPO/LTO, Strand-Replicated Real Signals (`results/v02_survivors_and_mde.json`)
- **3-Way `SYNERGY_3BODY` Hub (`ONT_GM12878_NAPA` `[1950, 2750, 3450 bp]`, `min_sep = 700 bp`, `span = 1.5 kb`, anchored on `CTCF/TBX21`):**
  - `RMSE < 0.14` (`N_uniq = 1,388`): $\hat\theta_{123}^{\text{CMLE}} = +1.074\,k_B T$, $z = +4.50$, $p_{\text{two}} = 7.34\times 10^{-6} \le \alpha_{\text{bonf}} = 9.50\times 10^{-6}$ (`CT: +0.852, p=0.023`; `GA: +1.263, p=1.19e-4`; 5-fold CV `oof_delta_ll = +0.69 nats`; `SYNERGY_3BODY`).
  - **Strengthens under stricter `RMSE < 0.18`** (`N_uniq = 1,100`): $\hat\theta_{123} = +1.304\,k_B T$, $z = +4.78$, $p_+ = 1.39\times 10^{-6}$, `cv_dLL = +5.77 nats`! (Still $p_+ = 1.67\times 10^{-4}$ even at over-aggressive `RMSE < 0.20`!)
- **3 Rock-Solid `GM12878 vs K562` 2-Way Margin-Invariant `dd` Rewiring Hits (Strictly External LPO `excl_bp=300`, Both Strands, Surviving `RMSE < 0.14, 0.18, 0.20`):**
  1. **`WASF1 [3150, 3450 bp]`** (`sep = 300 bp`, `MAX/PRDM10/SP2 × CEBPB/ELF1/ELK1/ELK4`): `dtheta = +1.470`, **`p = 3.34e-11`** (`CT +1.44 p=1.7e-7`, `GA +1.54 p=8.7e-5`; `RMSE < 0.18`: `dtheta = +1.633, p = 2.21e-11`; `RMSE < 0.20`: `dtheta = +1.348, p = 4.72e-6`).
  2. **`WASF1 [1450, 4750 bp]`** (**`sep = 3,300 bp` long-range**, uncovered after removing global-rate collider leakage!): `dtheta = -0.963`, **`p = 1.57e-5`** (`CT -0.65 p=0.022`, `GA -1.55 p=3.6e-5`; `RMSE < 0.18`: `dtheta = -1.030, p = 2.23e-5`, `srep=True`).
  3. **`NAPA [3750, 4150 bp]`** (`sep = 400 bp`, `MAFF/MAFK × IRF4/TBX21/TCF12`): `dtheta = +1.402`, **`p = 8.34e-6`** (`CT +1.23 p=4.7e-3`, `GA +1.63 p=8.6e-4`; `RMSE < 0.18`: `p = 3.30e-5`; `RMSE < 0.20`: `dtheta = +1.942, p = 1.12e-5`).
  - *(Note: `C2 [3150, 3750]` had `p = 3.32e-7` at `RMSE < 0.14` but weakened to `p = 6.06e-3` at `RMSE < 0.18` and `p = 0.177` at `0.20` — flagged honestly as dedup-sensitive.)*
- **Post-Dedup Two-Sided `MDE_80%(theta_123)` Certificates (`Rule 1`):**
  - At `N_uniq = 567–1,388`, blind 4,000-triplet grid scans have `MDE_80% = 1.14–1.78 k_B T` (underpowered for moderate `< 1 k_B T` 3-way hubs!), whereas targeted 20-triplet CRE panels (`0.84–1.28 k_B T`) and 2-way `dd` are well-powered.

### 4. Fresh Internal Code & Data Integrity Review (Subagent `e773d542`)
- **Vault Seal:** Verified PASS (`split_manifest.json` SHA256 intact; zero `VAL_DEV`/`VAULT_FINAL` files in `scratch/`).
- **Bugs Caught & Fixed:**
  1. **P1:** Eliminated global-rate self-leakage/collider bias in `exact_dd_2x2` and `exact_dd_2x2x2` by switching to strictly external **LPO/LTO (`excl_bp = 300`)** — immediately uncovering the genuine 3.3 kb `WASF1 [1450, 4750]` `dd` hit!
  2. **P1:** Tightened `scan_locus_triplets` and `mde_80_theta123` to strict combined two-sided Bonferroni FWER `<= 0.05` (`p_two <= alpha_bonf`).
  3. **P1:** Added full stricter-dedup (`0.14/0.18/0.20`) + LPO verification for `WASF1` and `NAPA` `dd` hits.
  4. **P2:** Added `L > 65535` guard, CIGAR `H` handling, and exact `mapped_reads` accounting in `v02_extract_fibers_dev.py`.
- **Re-Run Confirmation:** Re-ran `v02_dedup_and_retest.py`, `v02_inspect_survivors.py`, and `v02_analyze_dev.py` cleanly (exit 0), regenerating all result JSONs.

- **Decision / Next Step (`v0.3`):** `v0.2` proved that `WEFT-Fiber`'s statistical & anti-mirage machinery works sharply on real human single-molecule fibers AND revealed the decisive bottleneck of PCR-amplified `DAF-seq` (`N_uniq <= 1,388` per ONT targeted run). For `v0.3`, test **unamplified** multi-kb single-molecule data (`Boulanger & Krebs ONT-SMF E-MTAB-14663`, zero PCR duplicates!) and/or targeted open-CRE peak anchoring + deeper `N_uniq >= 5k` loci before freezing for `AUDIT 1`.

---

## Entry 003 — 2026-12-06 — Track Parked / On Hold at `v0.2` (Zero Holdout Spent)

- **Decision (O.J.R., 2026-12-06):** **`PARKED / ON HOLD` at `v0.2`** following portfolio-wide review of post-Dec-4 progress across `weft-hillclimb`.
- **Context:** Since `v0.2` (`a69a5be`), `03_weft_repair` reached `AUDIT 3` (`27/27` across `DEV -> VAL_DEV -> VAULT_FINAL`), `01_weft_skeleton` + `04_weft_scalefree` + `06_weft_protdd` all cleared `AUDIT 1` GO for unification into one flagship repo, `05_weft_ribo` reached `v0.3` audit readiness, `10_weft_dupguard` confirmed `DAF-seq` natural-UMI dedup is already published (Stergachis *Nat Biotech* 2025), and `07_weft_radon` (`KILL_REPORT.md`, `T07-S1`) underscored the strict `AUDIT 1` bar against two-component pairwise-only mixture mirages.
- **Why Park Now:**
  - `02_weft_fiber`'s `v0.1` math and chromatin-physics primitives (exact bidirectional-tilted stratified $2^3$ Fisher, margin-invariant `dd`, `2.43 ms` `u64` bitplane scanner, Sliding-Nucleosome Leakage Theorem, outer-flank collider cavity trap, and fixed-width vs. equal-quantile $\bar m_r$ stratification) are clean, audited, and reusable.
  - However, PCR-amplified `DAF-seq` `DEV` yielded `N_uniq = 242–1,388` (only 1 surviving 3-way `NAPA` hub and 3 pairwise `dd` hits), pairwise co-accessibility is already crowded (Krebs 2021/2023/2026, Stergachis 2025), and proving multi-locus irreducible 3-body hubs or shadow-enhancer OR-gate colliders above 200 bp nucleosome-array phase waves and latent 2-state mixtures requires a fresh unamplified `ONT-SMF` (`E-MTAB-14663`) sprint—lower immediate ROI than shipping the already-cleared `03` and `01+04+06` flagships.
- **Vault Status:** `VAL_DEV` (`C3`, `C4`, `TCL1A`) and `VAULT_FINAL` (`C5`, `NDP`, `UBA1`, `SLC39A4`) remain **100% physically sealed** (zero holdout spent; `split_manifest.json` SHA256 intact).
- **Re-Entry Condition (if ever resumed):** Time-boxed `v0.3` Go/No-Go gate on unamplified `E-MTAB-14663` (`chr2L` `DEV` HTTP-Range slice, `S2` & `OSC`), anchored strictly on open CRE peaks with stratified $2^3$ Pythagorean 5-regime (`CHAIN` / `COLLIDER` / `POTTS` / `SYNERGY_3BODY`) + 4th-site/2-state latent-mixture controls.

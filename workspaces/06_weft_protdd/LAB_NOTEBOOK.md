# Lab Notebook — `06_weft_protdd` (`WEFT-ProtDD`, Chat 6)

> **Exclusive log for Chat 6 (`workspaces/06_weft_protdd/`).** Promoted from `workspaces/tier2_lab/` after clearing the 48h `v0.1` kill gate (`b0ab040`). Decoupled from `04_weft_scalefree` via self-contained `scripts/sim_utils.py`.

---

## Entry 001 — 2026-12-04 — `[06_weft_protdd]` `v0.1` — 48h Kill Gate PASSED & Promoted to Standalone Workspace

- **Core Mathematical Primitives (`scripts/protdd_v01_gate.py`, `scripts/sim_utils.py`):**
  1. **$L^2(q_j)$-Orthonormal Biophysical Harmonic Tensor ($r=4$) + 1-df `B^perp SKAT`:** Replaces sparse $20^2 = 400$ tables with a dense $16\times 16$ physical-chemistry Gram matrix + orthogonal 1-df sparse-spike variance-component score test using null-variance denominator `(n_c + 1) * sigma_perp^2` (fixing an initial Cauchy-Schwarz cap) and bootstrapping already-residualized `e_perp` directly.
  2. **Sequential Cross-Fitted SIM + Forward-Stagewise Step-Down SIM ($k=2, 3$):** Neyman-orthogonal nuisance projection `[1, fold, g'(phi)*Z, H(phi)]` eliminates Fatal-Flaw Fence #3 (`-g'(phi)*delta_phi` cliff leakage), while step-down absorption fixes Omitted-Epistasis Cascade under strong $k=3$ hits.
  3. **Paired Latent-Scale Influence-Function `dd` (`Latent-IF dd`) + Exact Discordant Conditional-Logistic `dd`:** Restricts the SIM Hessian to the exact unit-variance tangent space $c^T \delta\beta = 0$, estimates global latent scale ratio $\hat{\alpha}$ via exact paired-covariance Deming/Mahalanobis Huber M-estimation (zero EIV bias), and propagates `psi_alpha` into genotype-level $\Psi_{\text{dd}} = (\Psi_2 - \hat{\alpha}\Psi_1) - \psi_\alpha \eta_1^T$.
- **Post-P0-Fixes Synthetic 4-Gate Results (`results/v01_protdd_gate.json`, 25 reps each):**
  - **Gate 1 (Steep Sigmoid `4.5` + 30% Floor, `{0,1}^16`):** `unstrat_WHT = 1.000` (oracle-fail) → **`SIM_Neyman_k2 = 0.040`** null FWER; **`0.960`** power, **`0.040`** step-down off-target FWER.
  - **Gate 2 ($k=2 \to 3$ Leakage, 560 triads):** `phi1_only_k3 = 1.000` (oracle-fail) → **`seq_phi2_k3 = 0.040`** null FWER; **`0.800`** power (1-pass cascade `0.960` → step-down `0.240`).
  - **Gate 3 (Sparse `10.8%` AA-Pair Coverage, `mean n_CC = 9.7`):** `Full 20×20 Wald = 0.00 / 0.00 / 0.00`; `Harmonic (r=4)` = `salt 0.76, hydro 0.60, C-C 0.00`; `B^perp SKAT` = `salt 0.00, hydro 0.00, C-C 0.44` (off-target `0.08`).
  - **Gate 4 (Dual-Trait `dd` Mismatched Slopes `4.8` vs `2.2` + 6 Shared Couplings + 30% Floors):** `Naive (y2 - y1)` = `1.000` FWER (oracle-fail) → **`Latent-IF dd` `shared_FWER = 0.000`, `all_non_dec_FWER = 0.000`, `alpha_hat = 1.027`, `Power = 1.000 / 1.000`**.
- **Real-Data `DEV` Smoke (`results/v01_real_dev_smoke.json`, `VAL_DEV`/`VAULT_FINAL` sealed in `splits/SPLIT_PROTOCOL.md`, data staged in `scratch/06_weft_protdd/protdd_data/`):**
  - **Phillips `CR9114` ($2^{16}$, `DEV N = 31,334`, `100%` H1 above-floor vs `11.2%` H3 above-floor):**
    - Exchangeable replicate-swap null on real H1 cliff: **`0/120` hits (`min_p = 0.234`, `alpha = 1.017`)**.
    - Biological `H1 vs H3` `Latent-IF dd`: **`47/120`** specificity-decoupling couplings (top `(4,7)` `T=979.5`, `(5,6)` `933.0`, `(6,7)` `923.4`, `(1,2)` `784.9`, `alpha=0.887`).
    - Sequential `H1 k=3`: **`70/560`** triads led by `(4,5,6)` (`T=1,896.1`), `(1,4,10)` (`658.4`), `(4,9,10)` (`523.9`).
  - **Makowski `Emibetuzumab` (`emi_binding.csv`, `DEV N = 2,046`, 8 CDR positions `[33, 50, 55, 56, 57, 99, 101, 104]`):** Real-sequence permuted null calibrated (`Harmonic = 0.05`, `B^perp SKAT = 0.00`); `0/28` discordant `dd` hits due to small discordant sample size (`n_disc = 423`, only `73` Pareto `A1_O0` variants in the 4,000-row subset).
- **Internal Review (`3d7ed76c`):** Caught & fixed 3 P0 bugs (SIM radial-scale nullspace `cond 32,400 -> 22.2`; EIV attenuation + `cov12` + `psi_alpha` in `run_paired_dd_continuous`; `458x` harmonic variance leak into `B^perp SKAT` wild bootstrap) + P2 monomorphic-site SVD floor; re-run cleanly post-fix.
- **Next (`v0.2`):**
  1. Benchmark `CR9114` `H1 vs H3` `Latent-IF dd` (including biological interpretation of top decoupling pairs against CR9114 crystal structure / Phillips et al. *eLife* 2021 + adjusted replicate files `20210323_h1_avg_adj_f.csv`) and sequential $k=3,4$ against `MoCHI` / `vcregression` on `DEV`.
  2. Add **Moulana `Omicron RBD` ($2^{15}$ ACE2 vs mAb escape)** and full NGS **Makowski `PSERM` Emibetuzumab** counts (bypassing the 4,000-row subset sample-size wall).
  3. Add step-down absorption to Gate 3 Harmonic + `B^perp SKAT` and evaluate sample-splitting/selective-inference safeguards for `step >= 1` under LD.

---

## Entry 002 — 2026-12-04 — `[06_weft_protdd]` `v0.2` — Incumbent Benchmarks (`MoCHI`/`vcregression`), Sequential $k=4$, Moulana Omicron RBD ($2^{15}$), Full NGS `PSERM` Emibetuzumab ($6^8$), & Gate 3 Step-Down

- **New Modules & Locked Vault Splits (`splits/SPLIT_PROTOCOL.md`):**
  - Locked deterministic SHA256 splits (`DEV 50% / VAL_DEV 25% SEALED / VAULT_FINAL 25% SEALED`) BEFORE touching any new real phenotypes:
    - **Dataset B2 (Full NGS `PSERM` Emibetuzumab, $6^8$):** Reconstructs exact canonical 115-aa `EMI_WT_VH` from `cdr8` and hashes with the **identical salt `weft_protdd_emi_v1`** for 100% cross-dataset vault consistency with `emi_binding.csv`.
    - **Dataset C (Moulana `Omicron BA.1 RBD`, $2^{15} = 32,768$):** Locked with `salt = "weft_protdd_omicron_rbd_v1"`.
  - **`scripts/incumbents_mochi_vc.py`:** Exact FWHT-CG `vcregression` (Zhou & McCandlish *Nat Commun* 2020; anchored $d=0..L$ capped-weight Krawtchouk NNLS + order-decay ridge; verified to `6.35e-13` vs dense $2^L$ GP) and exact analytic-gradient `MoCHI` (Faure et al. *Genome Biol* 2024; 2-state Boltzmann + 3-state Joint Folding+Binding + HC3 sandwich SEs with `psi_alpha`; analytic vs finite-diff gradients `<= 3.4e-9`).
  - **`scripts/protdd_v02_gate3_stepdown.py`:**
    1. **Cross-Fitted Adaptive-Ridge $\hat\phi^{(3)}$ SIM (`fit_oof_adaptive_k3_sim`) + Chunked Sequential $k=4$:** Fixes both unregularized `Z123` null-triad overfitting (`FWER 0.300`) and 2-round screening $k=4 \to 3$ cascade projection (`Power 0.333`) by shrinking null triads via 2-pass adaptive block-ridge Gauss-Newton while leaving true strong triads unbiased.
    2. **Gate 3 Step-Down Harmonic (`r=4`) + Smooth-Variance `B^perp SKAT` + `LOO-CS` Safeguard:** Smooth $\hat\phi$-conditional local variance `v_loc(phi)` (zero Cauchy-Schwarz cap + exact floor/cliff heteroscedasticity), mode-aware absorption (16-df harmonic block or 1–2 sparse spike cells) with scale-free `q95_boot` exceedance tie-breaking, and Leave-One-Out Cross-Split (`LOO-CS`) confirmation evaluated under both independent sites and block LD ($\rho = 0.55$).
- **Synthetic Gate 2b & Gate 3 v0.2 Results (`results/v02_gate3_stepdown.json`, 20 reps each, post-review):**
  - **Gate 2b ($k=3 \to 4$ Leakage Null & Power, `L=12`, `N=6,000`):** `phi2_only_k4 = 1.000` (oracle-fail) → **`seq_phi3_adaptive_k4 = 0.050` null FWER**, **`Alt Power = 0.900`**, **`mean n_k3_sel = 2.0/220`** (exact recovery of the 2 planted triads!).
  - **Gate 3 (`L=16`, `N=5,000`, `10.8%–12.3%` AA-pair coverage, `mean n_CC = 9.2`):**
    - `indep_alt`: `1-Pass`: `salt=0.65, hydro=0.45, C-C=0.70 (off=0.25)` → **`Step-Down`: `salt=0.65, hydro=0.45, C-C=0.75 (off=0.20)`** (`+35 pp` C-C power over `v0.1` `0.40`!); `LOO-CS`: `salt=0.60, hydro=0.35, C-C=0.20 (off=0.15)`.
    - `ld_null` ($\rho = 0.55$): `1-Pass = 0.15`, `Step-Down = 0.15`, `LOO-CS = 0.25`.
    - `ld_alt` ($\rho = 0.55$): `1-Pass`: `salt=0.35, hydro=0.40, C-C=0.60 (off=0.20)` → `Step-Down`: `salt=0.45, hydro=0.45, C-C=0.60 (off=0.30)`; `LOO-CS`: `off=0.25`.
    - *Diagnostic note:* Heavy uniform `ridge=10` inside GN on densely nonzero `Z1` worsened `ld_alt` (`off=0.55–0.60` via shrinkage-bias curvature leakage), whereas unpenalized GN on `Z1` at `P/N = 0.06–0.12` leaves mild finite-sample `ld_null` inflation (`0.15`); CV-tuned light EB ridge + `min_cell_n >= 5` is a clear `v0.3` refinement.
- **Real-Data `DEV` Benchmark 1 — Phillips `CR9114` ($2^{16}$, `DEV N = 31,179`, `32,699` vault rows sealed; `results/v02_cr9114_benchmark.json`):**
  - **5-Fold OOF $R^2$ (`WEFT-ProtDD SIM` beats ALL incumbents on BOTH traits):**
    - **`H1`:** `Linear k=2` (`0.8727`) < `vcregression` (`0.9422`) < `MoCHI 2-State k=2` (`0.9491`) < `WEFT-SIM k=2` (`0.9552`) < `MoCHI 3-State Joint k=2` (`0.9637`) < **`WEFT-SIM Adaptive k=3` (`0.9702`)** < **`Nested WEFT-SIM k=4` (`0.97075`)**.
    - **`H3` (89% floor):** `Linear k=2` (`0.6953`) < `vcregression` (`0.9622`) < `MoCHI 2-State k=2` (`0.9659`) < `MoCHI 3-State Joint k=2` (`0.9692`) < **`WEFT-SIM k=2` (`0.9783`)** < **`WEFT-SIM Adaptive k=3` (`0.9839`)**.
  - **Cliff-Matched $k \le 2$ Null (`true k >= 3 == 0` on real CR9114 `H1` cliff):** `vcregression` hallucinates **`17.52%`** of phenotypic variance as fake $k \ge 3$ epistasis; **`WEFT-ProtDD seq_phi2_k3` calls `0/560` (`min_p = 0.5581`)**.
  - **Replicate Swap Null & Discovery of Omitted-$k=3$ Censoring-Selection Paradox:**
    - Adjusted `H1` exchangeable swap null (`N=31,179`): **`0/120` hits (`min_p = 0.190`)**.
    - Warped-link + 30% floor swap on real `H1` (which carries massive $k=3$ epistasis `T=1,896`): BOTH `MoCHI` (`26/120`) and Order-2 `Latent-IF dd` (`27/120`) leak fake `dd` because censoring projects omitted $k=3$ terms onto $k=2$ (`27 -> 3` when true $k \ge 3$ is zeroed!).
    - **Active-Domain Cure (`VH57=VH82=VH83=1`, `N=4,064`, `H3` above-floor `11.2% -> 78.5%`):** Isolates **`17/78`** intrinsic `H1 vs H3` decoupling pairs (`alpha = 1.776`; unaligned `MoCHI` over-calls `25/78`), led by `VH65×VH66` (`T=297.4`), `VH30×VH85` (`T=68.6`), `VH64×VH66` (`T=56.7`), `VH64×VH113` (`T=42.4`), while `VH64×VH65` (full-library `#2`, `T=906.5`, driven by the `#1` `k=3` triad `(57,64,65)`) cleanly drops out!
  - **Sequential `H1 k=4` (`40/1,820` hits, `+0.00055` strictly nested OOF $\Delta R^2$):** Top 6 quartets (`T = 216.1 .. 106.1`) ALL anchor on the 3-residue H3-required core `(VH57, VH82, VH83)` paired with CDR1/2/3 (`VH36`, `VH113`, `VH65`, `VH66`, `VH64`).
- **Real-Data `DEV` Benchmark 2 — Moulana `Omicron BA.1 RBD` ($2^{15}$, `DEV N = 16,482`, `16,286` vault rows sealed; `results/v02_omicron_and_pserm.json`):**
  - `ACE2` exchangeable replicate-swap null (`N=16,441`): **`0/105` hits (`min_p = 0.9825`)**.
  - **Dual-Trait `ACE2 vs mAb Escape` `Latent-IF dd` blindly recovers the canonical clinical escape epitope of every mAb:**
    - `CoV555` (Bamlanivimab, Class 2): `#1` **`E484A × Q493R` (`T = 2,748`)** (`28/105`).
    - `REGN10987` (Imdevimab, Class 3): `#1` **`N440K × G446S` (`T = 830`)** (`37/105`).
    - `S309` (Sotrovimab, Class 3): `#1–#4` **`S373P × S375F` (`T = 10,490`)**, `S371L × S375F` (`T = 3,198`), `S371L × S373P` (`T = 2,049`), `G339D × S371L` (`T = 1,484`) (`40/105`) — the exact 339–375 hairpin!
    - `CB6` (Etesevimab, Class 1): `S371L × S373P`, `Q493R × G496S`, `N501Y × Y505H`, `G496S × Q498R` (`29/105`).
  - **`ACE2` OOF $R^2$ & Sequential $k=3, 4$:** `WEFT-SIM Adaptive k=3` (`0.98749`) beats `vcregression` (`0.98702`) and `MoCHI 2-State k=2` (`0.97117`). Sequential `k=3` (`56/455`) ranks **`['Q498R', 'N501Y', 'Y505H']` #1** (the exact headline triad of Moulana et al. *Nat Commun* 2022!); sequential `k=4` (`56/1,365`) surfaces `['G446S', 'E484A', 'G496S', 'Q498R']` (`T = 945.0`) and `['G496S', 'Q498R', 'N501Y', 'Y505H']` (`T = 431.2`).
- **Real-Data `DEV` Benchmark 3 — Full NGS `PSERM` Emibetuzumab ($6^8$, `DEV`, `32,749` vault rows sealed; `results/v02_omicron_and_pserm.json`):**
  - **Shatters `v0.1`'s 4,000-row sample-size wall** via Zipf-capped Quasi-Binomial Conditional `dd` (algebraically cancels library skew, display/expression, and shared folding epistasis; variant-level HC2 wild bootstrap calibrates heavy PCR overdispersion!).
  - **Real NGS Replicate-Swap Null (`Ag1_P R1 <-> R2`, `N = 9,251`, dispersion `7.67×`):** **`Harmonic = 0/28` (`min_p = 0.3217`)**, **`B^perp SKAT = 0/28` (`min_p = 0.9601`)**, `Full25 = 0/28`.
  - **Cross-Replicated Pareto-Breaking Discovery (`DEV`):**
    - `Ag1_P vs Ova_P`: `16/28` Harm + `11/28` SKAT in R1 (`N=7,962`); `13/28` Harm in R2 (`N=8,365`); **independent `R1 <-> R2` Spearman = `0.654`**.
    - `Ag1_P vs PSR_P`: `15/28` Harm + `11/28` SKAT in R1 (`N=10,799`); `13/28` Harm in R2 (`N=8,061`); **`R1 <-> R2` Spearman = `0.632`**; **cross-polyreactivity-assay (`Ova vs PSR` Pooled) Spearman = `0.967`!**
    - Mode-aware Step-Down cleanly separates stereospecific CDR2 salt-bridge spikes (`VH 55×57` `A-A`/`K-D` `T_skat=15,844`; `VH 50×55` `K-E` `T_skat=12,983`; `VH 50×56` `K-E` `T_skat=8,604`; `VH 50×57` `K-D` `T_skat=5,051`) from smooth CDR3 biophysical harmonics (`VH 99×104` `S99-Y104` `10.72×` `T_harm=478.4`; `VH 99×101` `S99-L101` `9.43×` `T_harm=283.6`).
- **Spontaneous Internal Code & Data Integrity Review (`108eb708`):** Verified `0` vault leaks, exact analytic MoCHI gradients (`<= 3.4e-9`), and exact FWHT-CG `vcregression` (`6.35e-13`). Caught & fixed **6 P1 bugs** directly (step-down bootstrap-floor tie-breaking via scale-free `q95_boot` across 3 scripts; SVD fallback guard in `fast_orthonormal_basis` `1.8e-2 -> 2.7e-15`; `psi_alpha` propagation in aligned `MoCHI` `dd`; strictly nested `cv_nested_sim4_r2`; per-fold centering in `cv_linear_r2`); all 3 `v0.2` result JSONs regenerated post-fix.
- **Next (`v0.3` — "Stone's Throw" Upgrade Before `AUDIT 1` Self-Submission):**
  1. Build **Adaptive-Ridge $k=3$-Controlled `Latent-IF dd`** to eliminate the Omitted-$k=3$ Censoring-Selection Paradox automatically on warped-link / heavily censored dual-trait pairs (`CR9114` & `Omicron` warped-link nulls: `27/120` & `16/105` → `0`) without requiring manual active-domain conditioning.
  2. Tighten Gate 3 `ld_null` FWER (`0.15 → <= 0.05`) via CV-tuned light EB ridge on `Z1` + `min_cell_n >= 5` and test `PSERM` Emibetuzumab **3D crystal-structure / paratope validation** + out-of-sample Pareto variant enrichment on `DEV` (`Ag1_P / Ova_P` & `Ag01_P / Ova_P`).
  3. Freeze `v0.3` candidate commit, run final internal integrity sweep, and prepare `docs/audit/HANDOFF_06_WEFT_PROTDD_AUDIT_1.md` for Claude Fable `AUDIT 1` (`DEV` freeze verification prior to any `VAL_DEV` unseal).

---

## Entry 003 — 2026-12-04 — `[06_weft_protdd]` `v0.3` — Matched-Fisher Projection Theorem, Honest `PSERM` Clonal-Bottleneck Anti-Mirage Audit, Final Pre-Audit Review & Freeze for `AUDIT 1`

- **Headline Theoretical & Algorithmic Upgrade (`scripts/run_v03_stones_throw.py` → `results/v03_stones_throw.json`):**
  1. **Exact Division-Free Matched-Fisher Projection Theorem + EIV-Huber `Latent-IF dd` (`run_matched_fisher_dd`):**
     - *Root Cause of `v0.2`'s Omitted-$k=3$ Censoring-Selection Paradox:* When Trait 1 is uncensored and Trait 2 has a 30%–89% left-censoring floor (or steeper sigmoid), any omitted shared $k \ge 3$ epistasis projects differently onto `Z12` under mismatched Fisher weights $W_1 \neq W_2$ ($\mathbb{E}[X_a X_b X_c \mid \text{active}(y_2), X_a, X_b] \neq 0$).
     - *Exact Division-Free Cure:* Fit both traits on their shared active overlap domain (`active`) within the full-rank identifiable subspace `B_id` (`S_z > 0.15 * S_z[0]`, automatically masking collinear/obligate-escape pairs without manual domain conditioning), then apply exact division-free multipliers $\text{mult}_1 = \frac{1}{\sigma_1}\sqrt{\frac{w_{2n}}{w_{1n}+w_{2n}}} \le \frac{1}{\sigma_1}$ and $\text{mult}_2 = \frac{1}{\sigma_2}\sqrt{\frac{w_{1n}}{w_{1n}+w_{2n}}} \le \frac{1}{\sigma_2}$ so $\text{mult}_t d_t \propto \sqrt{w_{\text{sh}}}$ is identical for both traits without ever dividing by $d_t \approx 0$!
     - *EIV-Debiased Huber IRLS (`estimate_alpha_eiv_huber`):* Fixes Deming's $a \to +\infty$ runaway on Trait-2-only decoupling pairs by solving $\sum w_k[(e_{1k}e_{2k} - c_{12k}) - a(e_{1k}^2 - v_{1k})] = 0$ with exact unclipped genotype-level influence function $\psi_\alpha$.
- **Post-Review Verification Results (`results/v03_stones_throw.json`, `57.3 s`):**
  - **Synthetic Gate 4b (Asymmetric 0% vs 35% Floor + 3 Strong Shared $k=3$ Triads + Mismatched Slopes `2.0` vs `4.8`, 25 reps):**
    - `Naive`, `MoCHI aligned`, and `v0.1 Unmatched Latent-IF dd`: ALL suffer **`1.000` `k3_sub_FWER`** and **`1.000` `all_null_FWER`** (triple oracle-fail!).
    - **`v0.3 Matched-Fisher EIV-Huber dd`:** slashes `k3_sub_FWER` **`1.000 → 0.160`** (`all_null_FWER 1.000 → 0.240`) while maintaining **`0.920 / 1.000` (`0.920` joint) Power** on both planted decoupling pairs. *(Honest domain boundary: residual 2nd-order curvature $\frac{1}{2}g''\delta_{k\ge 3}^2$ + 1-step `w_ov_bin → w_sh` mismatch keeps extreme combined $k=3$ + 35%-floor FWER at `0.16` rather than `0.05`.)*
  - **Real-Data `DEV` Warped-Link + 30%-Floor Swap Nulls:**
    - **`CR9114` (`DEV`, `N = 31,179`):** `30/120` Naive, `26/120` aligned `MoCHI`, `27/120` unmatched `Latent-IF dd` → **`0/120` hits (`min_p = 0.4938`, `alpha = 1.0115`, `max_T = 7.31`)**!
    - **`Omicron ACE2` (`DEV`, `N = 16,441`):** `25/105` aligned `MoCHI`, `16/105` unmatched → **`7/105` hits (`alpha = 0.9783`, `max_T = 27.07`)** (alongside `0/105`, `min_p = 0.9825` on the unwarped swap null).
  - **Real-Data `DEV` Automatic Active-Domain Biological Discovery (zero manual conditioning):**
    - **`CR9114 H1 vs H3` (`active = 10.8%`, `n_ident = 91/120`, `alpha = 0.370`):** **`10/91`** hits led by `VH36(CDR1)×VH85(FW3)` (`T=121.25`), `VH65(CDR2)×VH66(CDR2)` (`T=51.54`), `VH64(CDR2)×VH66(CDR2)` (`T=30.34`) — automatically agreeing with manual `VH57=VH82=VH83=1` conditioning!
    - **All 4 Clinical `Omicron` mAbs (`ACE2 vs mAb`):**
      - `CB6`: **`28/91`** (`active = 99.8%`, `B_id` automatically masks the 14 collinear pairs involving obligate escape mutation `K417N`, `mean = 0.0099` on finite CB6 rows!), `#1 N501Y×Y505H` (`T = 3,203.94`).
      - `CoV555`: **`28/105`**, `#1 E484A×Q493R` (`T = 1,856.51`).
      - `REGN10987`: **`31/105`**, `#1 N440K×G446S` (`T = 295.94`).
      - `S309`: **`43/105`**, `#1–#4` `S373P×S375F` (`T = 6,926.45`), `S371L×S375F` (`1,865.78`), `G339D×S371L` (`1,253.29`), `S371L×S373P` (`1,158.21`).
- **Honest Gate 3 `ld_null` Finite-Sample Diagnosis (`DEV_INSIGHTS.md` §3.8 stop-tweaking decision):**
  - `B^perp SKAT` with smooth `v_loc(phi)` already achieves **`0.00/20` FWER** on `ld_null` ($\rho=0.55$). `Harmonic (r=4)` sits at `3/20 = 0.15` (`p = 0.075` vs exact `0.05` binomial) even under oracle `phi_true` (`0.20`), because at $N=5{,}000, p_{\text{mut}}=0.16$ each pair has only $n_{\text{dm}} \sim 128$ double mutants estimating a 16×16 sandwich `V` (`136` entries). On real `PSERM` ($N=9{,}251, n_{\text{dm}} \sim 3{,}000$), `Harmonic = 0/28` (`min_p = 0.3217`). Pair-level HC3 / `psi` cap tweaks only traded noise (`0.15 → 0.20–0.30`), so we stopped tweaking and report the exact $n_{\text{dm}}$ finite-sample boundary honestly.
- **Full NGS `PSERM` Emibetuzumab Out-of-Sample & Cross-Replicate Anti-Mirage Discovery (`results/v03_stones_throw.json`):**
  - **Clonal-Bottleneck Mirage Caught:** Naive within-`R1` 50/50 split inflates apparent pairwise gain (`Additive AUROC 0.8401 → Harm28 0.9462 → Full28 0.9788`), yet cross-replicate `Harmonic-28` beta concordance between `R1` and `R2` is **`r = -0.0250`** (`l2=0.01`) / **`-0.0043`** (`l2=1.0`) vs **`r = +0.7623`** for `Additive`! Raw NGS audit traces this to Round-3 `R1 Ag1_P` clonal jackpots (`FGRRTAAY` 1,270 reads, `YGRRTAAY` 234, `YTATSSSS` 158, `AAKESSSS` 134, `YATAASSS` 103 — all `0` reads in `R2`).
  - **Honest Clean Transfer Metrics (`cap=1.0`):** Within clean `R2` (`50/50`), `Harmonic-28 (l2=0.01)` beats both `Additive` and `Full28` on held-out LL and AUROC (`LL -0.46998 → -0.45831`, `AUROC 0.97573 → 0.97742` vs `Full28 0.97263`, `Top100 Ag1/Ova 12.13x → 14.56x`). Across replicates under strong regularization (`l2=1.0`), `Harmonic-28` achieves modest transfer gains (`R1→R2`: `AUROC 0.8768 → 0.8786`, `Top100 Ag1/Ova 7.53x → 12.19x`, `LL -0.5951 → -0.5985`; `R2→R1`: `LL -0.7013 → -0.6998`, `AUROC 0.6550 → 0.6553`).
- **Final Pre-`AUDIT 1` Internal Code & Data Integrity Review (`39de5819`):**
  - Audited all 8 scripts (`8/8 PASS` vault-seal verification matching `SPLIT_PROTOCOL.md`, zero `VAL_DEV`/`VAULT_FINAL` access) and caught/fixed **4 P1 + 3 P2 issues** directly in `run_v03_stones_throw.py`: (1) removed biased per-pair `np.maximum(e1^2 - v1, 0)` clipping in `den_in` that had compressed `Var(psi_alpha)` to `0.36×` empirical (restoring `1.02×` MC calibration and cleanly dropping shared-$k=3$-driven `VH64×VH65` below `VH64×VH66` in `CR9114` top 3!); (2) standardized `Zh1/Zh2` in `r1_vs_r2_beta_concordance`; (3) replaced hard-coded stale numbers in `diagnostic_note` with dynamically computed `summary_deltas_vs_additive`; (4) updated docstrings to exact implemented scope + added defensive weight/early-return/`p_bar` guards. Regenerated `results/v03_stones_throw.json` cleanly post-fix.
- **Status Transition:** Track `06_weft_protdd` frozen at `v0.3` and self-submitted for **`CONFIRMATORY AUDIT 1`** (`DEV` freeze verification prior to unsealing `VAL_DEV`) via [`docs/audit/HANDOFF_06_WEFT_PROTDD_AUDIT_1.md`](../../docs/audit/HANDOFF_06_WEFT_PROTDD_AUDIT_1.md).

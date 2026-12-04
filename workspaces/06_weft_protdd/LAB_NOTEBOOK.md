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

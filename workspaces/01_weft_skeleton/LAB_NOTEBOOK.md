# Lab Notebook — `01_weft_skeleton` (`WEFT-Skeleton`)

> **Exclusive log for Chat 1 (`workspaces/01_weft_skeleton/`).** Sibling chats may read this freely; only Chat 1 writes here.
> Log every iteration (`v0.1`, `v0.2`, ...), Pythagorean exactness residual, null/oracle-fail result, fresh internal code-review fix, and "Stone's Throw" check.

---

## Entry 000 — 2026-12-04 — Workspace Initialized
- Ready to build `v0.1` 5-regime synthetic gate (`workspaces/01_weft_skeleton/scripts/v01_skeleton_synthetic.py`).
- Flagship zero-phylogeny `v0.3` `DEV` testbeds already identified: local **HARPE DPR** (`DEV 121,930`, `60–68` FWER long-range pairs), Human 5'SS (`[-3..+6]` + `Wong 2018`), and APOBEC3A hairpins (`~/data/weft_shared/pcawg/`).


---

## Entry 001 — 2026-12-04 — `[01_weft_skeleton]` `v0.1` — Synthetic 5-Regime Exactness, Calibration & Baseline Gate (`ALL GATES PASS`)

- **Core Implementation:**
  - [`scripts/weft_skeleton.py`](scripts/weft_skeleton.py): Vectorized $4\times 4\times 4$ exact Pythagorean CMI decomposition ($I(X_i; X_j \mid X_k) = \Delta_{ij\mid k}^{(2)} + D_3(i,j,k)$ and total multi-information identity), exact $e$-flat log-space SQUAREM IPF + Fréchet/LP facial reduction (Fienberg & Rinaldo 2012), $O(1)$-in-$N$ exact Fisher–Yates within-$X_k$ stratified permutation sampler (`sample_4x4_fixed_margins` / `permute_within_k_tables`), parametric $Q_{\text{pair}}$ bootstrap for $H_0: D_3 = 0$, and 5-regime (+ null) classifier.
  - [`scripts/v01_skeleton_synthetic.py`](scripts/v01_skeleton_synthetic.py) $\to$ [`results/v01_gate_summary.json`](results/v01_gate_summary.json) (68.0s total wall time).

- **Two Crucial Algorithmic & Mathematical Discoveries During `v0.1` Hillclimb:**
  1. **Exact $e$-Flat Log-Space Acceleration:** Naive probability-space SQUAREM left the log-linear submanifold $\mathcal{E}_{[ij][jk][ik]}$ and introduced a $5.6 \times 10^{-12}$ 3-body residual. Moving SQUAREM into log-space (with an overflow-safe `u_min > -500` guard) keeps every iterate identically on the affine $e$-flat manifold $\mathcal{E}_{[ij][jk][ik]}$, collapsing worst-case $L=20$ residual to **`6.10e-14`**.
  2. **Polytope Zero-Face Facial Reduction for 95%-Conserved Tables:** Across 500 random 95%-conserved skewed tables at $N=500$, **74% (`371/500`)** fell onto non-trivial zero-faces of the 2-way marginal polytope (all three 2-way marginals $>0$, yet forced to $0$ by marginal conservation), stalling standard IPF at $O(1/t)$ (`pyth_res = 3.55e-4`). Adding vectorized Fréchet bound tightening + exact HiGHS LP facial reduction collapsed worst-case residual across all 2,000 skewed tables to **`2.23e-15`** (11 orders of magnitude improvement!).
  3. **Exact $O(1)$-in-$N$ Within-$X_k$ Permutation:** Sequential vectorized `rng.hypergeometric` draws sample the exact Fisher–Yates fixed-margin distribution identically to length-$N$ array permutation in $O(1)$ independent of $N$ (~1,000× speedup).
  4. **Boltzmann Additive-Logit OR-Gate Collider:** $\text{logit}\,P(X_k \in \text{Pur} \mid a,b) = -\frac{\beta}{2} + \beta\mathbf{1}[a\in\text{Pur}] + \beta\mathbf{1}[b\in\text{Pur}]$ gives exact population $I(i;j)=0$, exact $D_3=0$ (normalization $-\log Z(a,b)$ is purely 2-way!), and strong $\Delta_{ij\mid k}^{(2)} = 0.0589$ nats — cleanly distinguishing additive-logit colliders ($D_3=0$) from hard Boolean OR-gates ($D_3 > 0$).

- **Gate Results (`results/v01_gate_summary.json`, post-review re-run):**
  - **Gate (i) — Exactness & $L=20, N=5{,}000$ Simultaneous Graph Recovery (`3,420` ordered triplets):**
    - `max |CMI - (Delta2 + D3)| = 6.101e-14` (`< 1e-12` PASS); `max |Multi - Sum| = 6.095e-14` (`< 1e-12` PASS).
    - `WEFT-Skeleton` direct edges: **`F1 = 1.0000`** (`TP=12, FP=0, FN=0`), colliders: **`[(9, 10, 11)]`**, synergies: **`[(15, 16, 17)]`** (exact Bonferroni $B=25{,}000$ $Q_{\text{pair}}$ bootstrap).
    - `Marginal WEFT` direct edges: `F1 = 0.7273` (`FP = 9` indirect chain & hairpin diagonal shadows; blind to collider & synergy).
    - `plmDCA` (`reg=0.01`, 19-perm calibrated): `F1 = 0.8276` (`FP = 5`, including `(9,10)` moralized collider & `(16,18)` conserved noise); `plmDCA` (`reg=0.001`, low-reg): calibrated `F1 = 0.9231` (`FP = 2`: `(9,10)` & `(18,19)`), and even **oracle-threshold** `F1 = 0.9600` (`FP = 1`: `(9,10)`) because moralized collider score **`1.1112 > 0.9123`** (weakest true edge)! Blind to synergy `[15,16,17]` (`max score = 0.0698`).
  - **Gate (ii) — Exact Within-$X_k$ FWER Calibration & Oracle-Fail Proofs ($R=200$, $M=5$ family):**
    - `skewed_N500` (95%-conserved, structural zero at `T`): `max_pyth_res = 2.23e-15`; `WY-CMI FWER = 0.055`, `WY-Delta2 FWER = 0.045` vs. Oracle-Fail `Pearson(active-df) = 0.205`, `unstratified perm = 1.000`.
    - `skewed_N5000`: `max_pyth_res = 2.23e-15`; `WY-CMI FWER = 0.050`, `WY-Delta2 FWER = 0.025` vs. Oracle-Fail `Pearson(active-df) = 0.270`, `unstratified perm = 1.000`.
    - `sparse_N100` (Koehler–Larntz sparse $G^2$ regime, $E[n]=1.56$): `WY-CMI FWER = 0.025` vs. Oracle-Fail `G2(active-df) = 0.245`, `G2(df=36) = 0.245` (~10× inflation!).
  - **Gate (iii) — 5-Regime (+ Null) Confusion Matrix ($300$ independent $N=5{,}000$ triplets, randomized coupling strengths):**
    - **`WEFT-Skeleton`:** 5-regime macro-F1 = **`0.9880`**, all-6 macro-F1 = **`0.9900`** (`297/300`, only 3 errors = expected $\alpha=0.01$ type-I errors!).
    - `Marginal WEFT`: unsupervised 5-regime F1 = `0.3000` (supervised RF ceiling = `0.7561`).
    - `plmDCA` (low-$\lambda=10^{-4}$): unsupervised 5-regime F1 = `0.2337` (supervised RF ceiling = `0.7753`).

- **Fresh Internal Code & Math Integrity Review (Subagent `298846e5-750b-4092-8bf6-5863719e283f`):**
  - Analytically & numerically verified Fisher–Yates fixed-margin exactness, `_A_MARG` incidence alignment (`1.39e-17`), and exact analytical population truths of all 7 generators.
  - Found & fixed **5 P1 + 4 P2 issues**: (1) `np.ascontiguousarray` on `permute_within_k_tables` fixing 1-ULP summation-order KS drift (`p=7.3e-145 -> 0.3134`); (2) `| (p_flat > 0.0)` guard on `_frechet_support`; (3) strict exchangeability in `calibrate_triplet` (`obs_ex` matching perm/boot IPF settings); (4) exact Bonferroni $B=25{,}000$ $Q_{\text{pair}}$ bootstrap replacing ad-hoc `3x max` synergy rule; (5) 19-perm FWER `0.05` + low-reg `0.001` `plmDCA` sensitivity; (6) complete LP facial reduction with witness skipping; (7) `u_min > -500` SQUAREM e-flat guard; (8) `sig_ik and sig_jk` requirement in `classify_regime`; (9) exact WY marginal p-value & Bonferroni collider check in Gate 1.
  - Full re-run of `v01_skeleton_synthetic.py` confirmed **`ALL GATES PASS: True`**.

- **Decision:** `v0.1` cleared decisively. Advance immediately to **`v0.2`** (`|S|=2` diamond-graph pruning, Two-Sample $2\times 4^3$ case-vs-control dual, `WEFT-Secant` rank-2 NTF mixture-vs-synergy diagnostic, and `eff_stratum_n` sparsity check).


---

## Entry 002 — 2026-12-04 — `[01_weft_skeleton]` `v0.2` — Order-2 (`|S|=2`) Diamond Pruning, Two-Sample $2\times 4^3$ Dual & `WEFT-Secant` (`ALL GATES PASS`)

- **Core Implementation:**
  - [`scripts/weft_skeleton_v2.py`](scripts/weft_skeleton_v2.py):
    1. Generalized $(4, 4, K)$ exact Pythagorean engine ($|S|=2 \implies K=16$ strata, 256 cells), $O(1)$-in-$N$ exact within-$S$ permutation (`permute_within_s_tables`), and `stratum_diagnostics` (`eff_stratum_n`, `kish_n_strata`, `n_informative_strata`, `n_per_active_df`).
    2. Exact Two-Sample ($2\times 4^3 = 128$-cell) case-control dual: $D_{\text{KL}}(P\|Q_0) = \Delta_{Y;\,ij\mid k}^{(2)} + D_3^Y(i,j,k)$, where $Q_0 = \hat{P}_{[ijk][Yik][Yjk]}$ decouples across $X_k$ into 4 independent $2\times 4^2$ IPF slices (with per-slice normalization + exact Hall-cut LP facial reduction) and $Q_2 = \hat{P}_{[ijk][Yij][Yik][Yjk]}$ uses 4-marginal $e$-flat IPF + LP facial reduction, calibrated via conditional-binomial bootstrap preserving $N_{ijk}$ identically with Jeffreys `0.5` null-generator smoothing.
    3. `WEFT-Secant`: $4\times 16$ mode-$m$ flattening SVD spectra + batched vectorized multi-start exact latent-class EM for Rank-$K$ KL-NTF (`fit_ntf_kl` / `fit_ntf_kl_batch`) + exchangeable $\hat{Q}_{\text{NTF2}}$ parametric bootstrap (`calibrate_weft_secant`).
  - [`scripts/v02_skeleton_gates.py`](scripts/v02_skeleton_gates.py) $\to$ [`results/v02_gate_summary.json`](results/v02_gate_summary.json) (123.6s total wall time).

- **Key Mathematical & Statistical Findings During `v0.2`:**
  1. **Zero-Friction $|S|=2$ Pythagorean Lift:** Treating composite $S=(X_{k_1}, X_{k_2})$ as a 16-state variable keeps the exact 3-marginal Pythagorean theorem $I(i;j\mid S) = \Delta_{ij\mid S}^{(2)} + D_{3+}(i,j;S)$ and $O(1)$-in-$N$ exact Fisher–Yates permutation intact to machine epsilon (`2.23e-15`–`2.89e-15`).
  2. **Sparse-Cell Separation Fix in Two-Sample Bootstrap:** Raw unregularized plug-in conditional-binomial bootstrap from $\hat{Q}_0/\hat{Q}_2$ suffered mild anti-conservative optimism (`FPR = 0.10–0.17`) at small $N$ (`500–2,000`) due to sparse-cell separation locking $\hat p_1 \in \{0, 1\}$. Principled Jeffreys (`0.5` pseudo-count) smoothing strictly on the plug-in bootstrap generator fixed calibration cleanly to `0.02–0.06` across ALL $N \in [500, 50\text{k}]$ with zero power loss (`1.000 -> 1.000`).
  3. **Non-Negative Rank-2 KL-NTF Beats Matrix Flattening SVD on Adversarial Binary XOR:** Binary purine/pyrimidine 3-body XOR has exact algebraic flattening rank `2` (`pop_max_sigma3 = 0.0000`, fooling SVD completely), yet non-negative tensor rank `4 > 2` — so `WEFT-Secant` KL-NTF catches it at `1.000` (`40/40`) while holding `0.025` FPR on both 50/50 and 90/10 (U2/U12-like) hidden $K=2$ PWM mixtures!
  4. **Hidden Hall-Cut Boundary Face in $2\times 4\times 4$ `Q_0` (Caught by Review Subagent):** A $2\times 4\times 4$ slice is a capacitated transportation polytope where 2×2 Hall cuts create non-Fréchet zero-faces; worse, `pyth_res` stayed `< 1e-16` even with unconverged `q0` (masking `g_cond`/`delta2_y` bias). Adding per-slice unit scaling + `_lp_facial_reduce_2x4x4` dropped sparse `max_q0_merr` across 500 adversarial tables from `1.59e-5` to `5.27e-16`.

- **Gate Results (`results/v02_gate_summary.json`, post-review re-run):**
  - **Gate 1 (`|S|=2` Diamond Pruning & 95%-Conserved Sparsity, 4.97s):**
    - `max_pyth_res`: diamond = `2.89e-15`, skewed 95%-conserved = `2.23e-15`.
    - 4-cycle double-stacked RNA hairpin diamond ($R=25, N=5\text{k}$): **`|S|=2` `F1 = 1.000`** (`diag FP = 0/50`) vs. Oracle-Fail **`|S|=1` `F1 = 0.800`** (`diag FP = 50/50`).
    - 95%-conserved diamond (`maj = 0.942`, $R=200$ each): `null_FPR = 0.050–0.075` across $N \in [500, 20\text{k}]$, `true_pwr` rises `0.495 -> 0.905 -> 1.000 -> 1.000` tracking `eff_stratum_n = 138 -> 339 -> 715 -> 2,288` (`kish_n_strata ~ 1.25` vs `16.0` uniform).
  - **Gate 2 (Two-Sample $2\times 4^3$ Dual, 52.72s):**
    - `max_pyth_res = 3.77e-15`.
    - Mediator-Leakage Null ($N=5\text{k}, R=200$): `G_cond FPR = 0.065`, `Delta2_Y FPR = 0.045`, `D3_Y FPR = 0.060` vs. Oracle-Fail unconditioned $2\times 4^2$ WEFT **`FPR = 1.000`**.
    - Power & orthogonality curve ($N = 500 \to 50\text{k}, R=50$): pure 2-body `pwr_D2` rises `0.46 -> 0.80 -> 1.00` (from $N=2\text{k}$) with orthogonal `fpr_D3 = 0.02–0.06`; pure 3-body `pwr_D3` rises `0.82 -> 0.98 -> 1.00` (from $N=2\text{k}$) with orthogonal `fpr_D2 = 0.02–0.10`.
  - **Gate 3 (`WEFT-Secant` Mixture vs. Synergy, 65.88s, $N=5\text{k}, R=40$ each):**
    - `mix2_balanced` (50/50): naive `D_3 = 1.000` $\to$ `WEFT-Secant = 0.025` (`KL = 0.00441`).
    - `mix2_90_10` (90/10 U2/U12 ratio): naive `D_3 = 1.000` $\to$ `WEFT-Secant = 0.025` (`KL = 0.00425`).
    - `synergy_z4`: naive `D_3 = 1.000` $\to$ `WEFT-Secant = 1.000` (`KL = 0.21458`).
    - `synergy_bin_xor` (`pop_s3 = 0.0000`, SVD blind!): naive `D_3 = 1.000` $\to$ `WEFT-Secant = 1.000` (`KL = 0.15247`).
    - Overall **`WEFT-Secant F1 = 0.9877`** (`TP=80, FP=2, FN=0`).

- **Fresh Internal Code & Math Review (Subagent `9bc10f86-14ca-4734-9dad-28ddbca442e6`):**
  - Verified bit-packing, `_get_3way_marginal_matrix(16)` & `_A_TWOSAMPLE_Q2` (`1.39e-17`), `permute_within_s_tables` (`KS p=0.9211`), exact population truths of all diamond/two-sample/mixture generators, and EM monotonicity (`KL = 0.0` exact recovery on asymmetric $K=2$ mixtures).
  - Found & fixed **2 P1 + 2 P2 issues**: (1) `fit_q0_twosample` Hall-cut LP facial reduction + per-slice scale invariance; (2) empty-table `ValueError` in `calibrate_weft_secant` & partial keys in `fit_ntf_kl`; (3) empty-table divide warning in `calibrate_twosample_triplet`; (4) `kish_n_strata` added to `stratum_diagnostics`. Full re-run verified `ALL v0.2 GATES PASS: True`.

- **Decision:** `v0.2` cleared decisively (Python runtime is fast enough — 5s for `|S|=2`, 53s for 900 full two-sample bootstraps — that we should hit real `DEV` biology in `v0.3` first before porting any hot loop to Rust). Next: SHA256-lock `splits/SPLIT_PROTOCOL.md` and run **`v0.3`** on local **HARPE DPR (`DEV 121,930`)**, Human 5'SS (`[-3..+6]` + `Wong 2018`), and `APOBEC3A` hairpins!

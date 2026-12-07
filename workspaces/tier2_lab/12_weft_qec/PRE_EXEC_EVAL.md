# Pre-Execution Evaluation — Track `12_weft_qec` (`WEFT-QEC`)

- **Date:** 2026-12-07
- **Evaluator / Implementer:** Gemini 4 Neon (Track `12_weft_qec`)
- **Governance:** [`AGENTS.md`](../../../AGENTS.md) §§1–3 | [`IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`](../IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md) | [`BRIEF.md`](BRIEF.md)
- **Scope Verification:** Strictly non-audit physical hardware noise characterization (`Hardware vs. Stim DEM` and cross-run `dd`). Zero QEC decoder-failure auditing (`PyMatching`/`AlphaQubit`), zero CRISPR, zero nucleosome phasing.
- **Verdict:** **`GO TO v0.1`** *(with the Primal–Dual Möbius Duality upgrade folded directly into `v0.1`)*

---

## 1. Exact Relationship to `WEFT v1.0`: Primal–Dual Möbius Duality on $\{0, 1\}^3$

A critical mathematical discovery from pre-execution analysis dictates the exact algebraic formulation of `WEFT-QEC`:

1. **Why Primal Log-Linear $\theta_{123}$ Fails on Binary Pauli DEMs:**
   Standard circuit-level QEC Detector Error Models (DEMs) are **$\mathbb{F}_2$ (XOR) convolutions** of independent Bernoulli fault mechanisms $X_e \sim \text{Bernoulli}(p_e)$ over fault hyperedges $S_e \subseteq \{1, \dots, L\}$:
   $$D = \bigoplus_{e} X_e \, \mathbf{1}_{S_e} \pmod 2.$$
   They are **NOT** log-linear Gibbs models in the primal counts $p_b = \mathbb{P}(D = b)$. On any purely pairwise XOR-DEM triangle (e.g., space edge + time edge + diagonal/hook edge, with zero 3-body hyperedge $p_{123} = 0$), the primal 3-way log-linear interaction
   $$\theta_{123} = \log\frac{p_{111} p_{100} p_{010} p_{001}}{p_{110} p_{101} p_{011} p_{000}}$$
   does **NOT** vanish ($\theta_{123} \approx \log(3p^4 / q^2) \approx -9.5$ at $p \approx 0.005$)! Worse, even a two-sample `dd` contrast $\Delta\theta_{123} = \theta_{123}^{(A)} - \theta_{123}^{(B)}$ explodes whenever Hardware $A$ has 20–35% higher 1-body or 2-body error rates than the Stim DEM baseline $B$ (demonstrated explicitly in `v0.1` Gate 1 Oracle-Fail #1).

2. **Dual-WEFT in Walsh–Hadamard Space:**
   Let $H_8$ be the $8 \times 8$ Walsh–Hadamard matrix with entries $(H_8)_{b, a} = (-1)^{\text{pop}(b \,\&\, a)}$ for $a, b \in \{0,\dots,7\}$, and let $C = H_8 p$ be the parity-moment vector:
   $$C_a = \mathbb{E}\!\left[\prod_{r : a_r = 1} (-1)^{D_r}\right] = \prod_{S : |S \cap a| \text{ odd}} (1 - 2 p_S) = \exp\!\left(-2 \sum_{S : |S \cap a| \text{ odd}} w_S\right),$$
   where $w_S = -\frac{1}{2}\log(1 - 2 p_S) \ge 0$ are the nonnegative log-damping weights of the 7 subset mechanisms $S \in \{1, 2, 3, 12, 13, 23, 123\}$.
   Applying the exact same 8-term alternating-sign Möbius log-ratio in **Walsh–Hadamard dual space** gives:
   $$-8\,w_{123} = \sum_{a=0}^7 (-1)^{1 + \text{pop}(a)} \log(H_8 p)_a = \log\frac{C_1 C_2 C_3 C_{123}}{C_{12} C_{13} C_{23}}, \qquad p_{123} = \frac{1}{2}\left(1 - e^{-2 w_{123}}\right).$$
   - Under **any** purely pairwise XOR-DEM ($w_{123} = 0$), $w_{123} \equiv 0$ **identically** regardless of arbitrary 1-body and 2-body rates or miscalibration between Hardware and Stim.
   - Instead of relying on uncalibrated Gaussian delta-method Wald SEs on $\hat{w}_{123}$ (which collapse under Poisson $(1,1,1)$ skew at $p \approx 0.005$), Dual-WEFT fits the **exact 6-parameter constrained XOR-2 profile MLE** $\ell^*(w_{123}) = \max_{u \in \mathbb{R}^6} \sum_{b=0}^7 n_b \log p_b(u, w_{123})$ and evaluates the **exact 1-df stratified `dd-XOR2` profile-likelihood ratio**:
     $$G^2_{\text{dd-XOR2}} = 2\!\left[\max_{\Delta, \{\gamma_s\}} \sum_{s=1}^S \left(\ell_{A,s}^*(\gamma_s + \Delta) + \ell_{B,s}^*(\gamma_s)\right) - \max_{\{\gamma_s\}} \sum_{s=1}^S \left(\ell_{A,s}^*(\gamma_s) + \ell_{B,s}^*(\gamma_s)\right)\right],$$
     paired with signed $Z_{\text{dd-XOR2}} = \text{sign}(\hat\Delta)\sqrt{G^2_{\text{dd-XOR2}}}$.
   - **Matched 4-body $Y$-error cancellation:** Standard circuit $Y$-errors generate 4-detector hyperedges; on any 3-detector marginal, their induced 3-body projection is matched between calibrated Stim $B$ and Hardware $A$, so `dd-XOR2` cancels $Y$-error projections directly in $\Delta = w_{123}^{(A)} - w_{123}^{(B)}$.

3. **Primal-WEFT for Ternary $A = 3$ Leakage Cascades:**
   When hardware readouts separate `{0, 1, leaked}` ($A = 3$), leakage persistence and multi-round leakage-induced correlated faults are non-XOR conditional transitions. Here **Primal-WEFT** (`2 × 3^3` 4-marginal e-flat IPF `[ijk][Yij][Yik][Yjk]` plus the focused 1-df `(2, 1, 1)` leakage-synergy contrast) natively captures excess 3-way leakage cascades that binarized (`leaked -> 1` or `leaked -> 0`) `p_ijk` misses.

---

## 2. Non-Audit White Space vs. 2024–2026 SOTA

- **Key Literature Context:**
  - **Spitz, Tarasinski, Beenakker & O'Brien (2018):** Pairwise $p_{ij}$ correlation-matrix inversion from detection-event logs.
  - **Google Quantum AI (*Nature* 2023; *Nature* 2025):** Sycamore (`zenodo.6804040`) and Willow (`zenodo.13273331`) surface-code and repetition-code datasets with matched Stim circuits/DEMs and leakage measurements.
  - **Arms, McHugh, Nyhan, Reus & Ulrich (arXiv:2512.10814, Dec 2025):** *"Estimating Detector Error Models on Google's Willow"* — formalizes direct syndrome-only DEM learning and moment inversion (`p_ij`, `p_ijk`, `p_ijkl`), identifying long-range correlated measurement anomalies and high-energy/TLS outliers on Willow without a decoder.
- **Concrete White Space for `WEFT-QEC`:**
  1. **Exact Rare-Event Calibration & FWER Across $\binom{L}{3}$ Triples:** SOTA `p_ijk` moment inversion is an uncalibrated point estimator; naive delta-method Wald SEs blow up under rare $(1,1,1)$ Poisson skew ($p \approx 0.005$). `G^2_{dd-XOR2}` + Westfall–Young max-$T$ gives calibrated 1-df FWER $\le 0.05$.
  2. **Collider-Free Burst + Drift Quarantine:** Stratifying jointly by `(time_block × fixed_width_disjoint_half_activity)` eliminates temporal drift and global cosmic-ray bursts without the Berkson negative collider bias of in-window weight conditioning or the valley-straddling leakage of equal-quantile bins.
  3. **4-Detector Witness `M_mix2` Barrier:** Distinguishes a true local 3-body hyperedge on $(i,j,k)$ from an unobserved 2-state local-patch burst mixture using a 4th external witness detector $D_\ell$ (16-cell / 15-df identifiability).
  4. **Native $A = 3$ (`{0, 1, leaked}`) Cascade Discovery:** Exact $2 \times 3^3$ IPF and `(2, 1, 1)` leakage-synergy contrast without lossy binarization.

---

## 3. Candidate Public Data Schemas (`[verified via Zenodo/literature metadata]`)

- **Sycamore 2023 (`10.5281/zenodo.6804040`):** `50,000` shots per experimental run; `detection_events.b8` bit-packed binary syndromes paired with `circuit_noisy.stim`.
- **Willow 2024/2025 (`10.5281/zenodo.13273331`):** `google_105Q_surface_code_d3_d5_d7.zip`, `google_72Q_surface_code_d3_d5_set1.zip`, `google_72Q_repetition_code_d29.zip` containing `.b8` detection events, `.dem` / `.stim` models, `README.md`, and IQ/leakage readouts.
- **Vault Seal Requirement (`AGENTS.md` §2.6):** `v0.1` is strictly synthetic; before touching any real Zenodo files in `v0.2+`, we will define and SHA256-lock disjoint acquisition-run/time-block `DEV` / `VAL_DEV` / `VAULT_FINAL` splits in `splits/SPLIT_PROTOCOL.md` with first-line parser exclusion guards.

---

## 4. Brutal Fatal Flaws & Kill Bars

1. **Primal $\theta_{123}$ pairwise-XOR mirage:** Killed by adopting Dual-WEFT `dd-XOR2` for binary Pauli syndromes while retaining Primal-WEFT for $A=3$ leakage.
2. **Cosmic-ray / TLS bursts & Berkson collider trap:** Killed by disjoint-remote-half `fixed_width` activity bins $\times$ `time_block` stratification (never condition on tested-window weight or use quantile bins).
3. **Extreme $(1,1,1)$ sparsity:** Must compute exact `MDE_80%` across $N \in \{5\times 10^4, 2\times 10^5, 10^6\}$ and $p \in \{0.005, 0.01, 0.02\}$ in Gate 0 before touching real data. If Sycamore's $N=5\times 10^4$ lacks power for subtle 3-body terms, target Willow ($N \sim 10^5\text{–}10^6$) or aggregate across matching spatial motifs only if justified.
4. **3-Detector `M_mix2` overparameterization:** A 3-detector binary table has only 7 df, so a 2-component pairwise mixture has $\ge 7$ parameters and is saturated. Adding a 4th external witness detector $D_\ell$ expands the table to 16 cells (15 df), giving clean parametric separation (`M_local3` 11 params vs. `M_burst2_quad` 12 params) plus conditional $w_{123 \mid D_\ell = 0}$ invariance.
5. **Fast-kill bar for `v0.1` & `v0.2`:** Drop in `v0.1` if `dd-XOR2` cannot hold FWER $\le 0.05$ with $>80\%$ power across all 6 gates; drop in `v0.2` if real Willow/Sycamore `DEV` runs show zero non-burst, `M_mix2`-surviving excess beyond matched Stim DEM.

---

## 5. `v0.1 → v0.3` Hillclimb Path

- **`v0.1` (Current Gate):** 6-gate synthetic surface-code XOR-DEM + leakage + burst/drift oracle harness (`scripts/v01_qec_oracle_gate.py`).
- **`v0.2` (Real Hardware `DEV` Smoke):** Download/stage `DEV` slice of Zenodo `13273331` / `6804040` with locked `splits/SPLIT_PROTOCOL.md`; run `dd-XOR2` + `M_mix2` + $A=3$ leakage test on `DEV` runs.
- **`v0.3` (Mechanism & Cross-Run `dd`):** Contrast `d=3 vs d=5` / `X vs Z` basis / run-to-run `dd` + `01_weft_skeleton` 5-regime disambiguation.

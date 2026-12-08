# Theorem G7b: Vector Gradient-Wedge Antisymmetric Leakage & Double-Robust Remedies

> **Origin:** Surfaced during cross-domain review (`IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md` §3.1, Scout G) and verified/formalized in Track `17_weft_mirages` ([`PRIOR_ART_AUDIT.md`](PRIOR_ART_AUDIT.md) confirmed zero published prior art).
> **Reusable Implementation:** [`scripts/gradient_wedge_guard.py`](scripts/gradient_wedge_guard.py) (verified in [`scripts/test_gradient_wedge_guard.py`](scripts/test_gradient_wedge_guard.py)).

---

## 1. Theorem 1 — Exact Cross-Hessian Wedge & Stein-Lemma Identity

Let $Z = (Z_1, \dots, Z_L)$ be a sequence of $d$-dimensional vector states $Z_k \in \mathbb{R}^d$ with $d \ge 2$ (e.g., 3D Frank VCG cardiac dipoles in `13_weft_ecg`, 2D horizontal wind $(u_k, v_k)$ or 4D primitive states in `15_weft_atmo`, or 3D interplanetary magnetic field vectors in `XG1`).

Consider a **purely additive** latent model passed through a twice-differentiable monotone link $g: \mathbb{R} \to \mathbb{R}$:
$$\mathbb{E}[Y \mid Z] = \mu(Z) = g(\eta(Z)), \qquad \eta(Z) = b_0 + \sum_{k=1}^L f_k(Z_k),$$
with **zero true pairwise or higher-order interactions** between any distinct positions $i \neq j$.

### Result 1A (Pointwise Cross-Hessian Wedge)
For any pair of positions $(i, j)$, the $(d \times d)$ mixed cross-Hessian of $\mu(Z)$ is the rank-1 matrix:
$$H_{ij}(Z) \equiv \nabla_{Z_i} \nabla_{Z_j}^\top \mu(Z) = g''(\eta(Z))\,\nabla f_i(Z_i)\,\nabla f_j(Z_j)^\top.$$
Its antisymmetric part is the exterior wedge product:
$$H_{ij}^{\text{anti}}(Z) = \frac{1}{2}\big(H_{ij}(Z) - H_{ij}(Z)^\top\big) = \frac{1}{2}\,g''(\eta(Z))\,\big(\nabla f_i(Z_i) \wedge \nabla f_j(Z_j)\big),$$
which in $d = 3$ corresponds via Hodge duality to the 3-vector $\frac{1}{2}\,g''(\eta(Z))\,\big(\nabla f_i(Z_i) \times \nabla f_j(Z_j)\big)$, and in $d = 2$ to the scalar helicity $\frac{1}{2}\,g''(\eta(Z))\,\det[\nabla f_i(Z_i), \nabla f_j(Z_j)]$.

Consequently, **antisymmetric bilinear terms vanish under monotone links if and only if $d = 1$ or $\nabla f_i(Z_i) \parallel \nabla f_j(Z_j)$ everywhere.** Whenever 1D effect directions rotate across positions ($\nabla f_i \nparallel \nabla f_j$, e.g., QRS$\to$T dipole rotation or boundary-layer to mid-troposphere wind veering) and $g''(\eta) \neq 0$, a purely additive monotone-link truth induces nonzero antisymmetric coupling.

### Result 1B (Oracle 1D Marginal Spline Failure & Stein's Lemma)
Removing **arbitrary nonlinear 1D marginal functions** $\hat h_i(Z_i) + \hat h_j(Z_j)$ directly on the outcome $Y$ (e.g., 1D additive GAMs/splines on $Y$ without inverting $g$) does **not** remove the wedge. For $Z_i, Z_j \stackrel{\text{ind}}{\sim} \mathcal{N}(0, I_d)$ and linear 1D indices $f_k(Z_k) = u_k^\top Z_k$, Stein's lemma gives the exact population moment of the antisymmetric basis $A_{ab}(Z_i, Z_j) = Z_{i,a} Z_{j,b} - Z_{i,b} Z_{j,a}$:
$$\mathbb{E}\!\big[(Y - h_i^*(Z_i) - h_j^*(Z_j))\,A(Z_i, Z_j)\big] = \mathbb{E}\!\big[g''(\eta(Z))\big]\,(u_i \wedge u_j),$$
because $\mathbb{E}[h_i^*(Z_i) A(Z_i, Z_j)] = \mathbb{E}[h_j^*(Z_j) A(Z_i, Z_j)] = 0$.

---

## 2. Theorem 2 — Double-Robust SIM + 1-df Outer-Product Wedge Guard

### Why Naive Link Fitting Alone Still Leaks
Suppose one fits an additive parametric link $\hat\mu(Z) = \hat g(\hat\eta(Z))$ (for instance, logistic regression) when the true link $g$ differs in curvature (e.g., a floor/ceiling-saturated plateau sigmoid, probit, or exponential gain). Even if the 1D index directions are recovered accurately up to scale ($\hat f_k \approx c f_k$), the residual $r_{\text{SIM}} = Y - \hat g(\hat\eta)$ has expected cross-Hessian:
$$\nabla_{Z_i}\nabla_{Z_j}^\top \mathbb{E}[r_{\text{SIM}} \mid Z] = \big(g''(\eta) - c^2 \hat g''(\hat\eta)\big)\,\nabla f_i(Z_i)\,\nabla f_j(Z_j)^\top \neq 0,$$
which still leaks along $\nabla f_i \wedge \nabla f_j$.

### Double-Robust Remedy (Alternating Joint SIM + 1-df $W_{ij}$ Projection + CR3 Jackknife)
1. **Stage 1 — Alternating Joint Single-Index Fit (`fit_additive_sim_1d`):** Jointly refine the additive 1D polynomial potentials $\hat\eta = \hat f_i(Z_i) + \hat f_j(Z_j)$ and a flexible 1D cubic-spline link $\hat g(\hat\eta)$ (so non-elliptical 1D polynomial features remain unbiased under correlated $(Z_i, Z_j)$ and curved links such as `exp` or plateau sigmoids) to form $r_{\text{SIM}} = Y - \hat g(\hat\eta)$.
2. **Stage 2 — 1-df Outer-Product Guard ($W_{ij} = \hat f_i(Z_i)\,\hat f_j(Z_j)$):** Regress $r_{\text{SIM}}$ on the 1D nuisance basis `X1_poly`, the **single scalar outer-product term** $W_{ij} = \hat f_i(Z_i)\,\hat f_j(Z_j)$ (plus $\hat f_i^2 \hat f_j, \hat f_i \hat f_j^2$ for asymmetric third derivatives), and all $\binom{d}{2}$ antisymmetric components $A_{ab}(Z_i, Z_j)$ with rank-guarded HC3 (or exact leave-one-cluster-out **CR3 jackknife** with effective-cluster $K_{\text{eff}}$ $F(\text{df}, K_{\text{eff}}-1)$ inference when repeated/clustered observations are present).

### Why $W_{ij}$ Preserves ALL $\binom{d}{2}$ Antisymmetric Directions — Including $d = 2$!
- **Under the additive null:** By Taylor expansion of $(g - \hat g)(\eta_0 + \hat f_i + \hat f_j)$ around fixed marginal shapes, every second-order cross-term between $Z_i$ and $Z_j$ is proportional to $\hat f_i(Z_i)\,\hat f_j(Z_j) = W_{ij}$. Including $W_{ij}$ as a nuisance covariate absorbs 100% of any residual link curvature across **any** $d \ge 2$ and even under correlated $(Z_i, Z_j)$.
- **Under genuine antisymmetric interaction ($\gamma A_{ab}$):**
  - For **$d \ge 3$**, $W_{ij}$ overlaps only the 1D rank-1 projection along $\hat u_i \hat u_j^\top$, leaving the remaining $d^2 - 1$ directions (and $\ge \binom{d}{2} - \frac{1}{2}$ antisymmetric df) intact.
  - Critically, for **$d = 2$** (where dropping $\hat u_i \wedge \hat u_j$ would leave **0 df**!), $W_{ij} = \hat f_i \hat f_j$ equals $\frac{1}{2}(\text{sym}) + \frac{1}{2}(\text{anti})$ — it **never spans the pure antisymmetric mode $A_{01}$** because it has an orthogonal symmetric half! Conditionally on $W_{ij}$, $A_{01}$ retains 50% of its signal variance, preserving high detection power for genuine 2D helicity ($u_i v_j - v_i u_j$) while holding null FWER $\le 0.05$.

---

## 3. Domain Checklist & Usage Recipe

Any WEFT track testing antisymmetric/bilinear interactions on $d \ge 2$ vector states (`13_weft_ecg`, `15_weft_atmo`, `XG1` substorms, or multi-feature biophysical tensors) **must**:
1. Never rely on 1D outcome splines (`Y ~ s(Z_i) + s(Z_j)`) alone before testing $Z_i \wedge Z_j$.
2. Never assume $Z_i \wedge Z_j$ is link-invariant when 1D gradients can rotate across positions.
3. Run `gradient_wedge_antisym_test` from [`scripts/gradient_wedge_guard.py`](scripts/gradient_wedge_guard.py) and include a rotating-gradient steep/plateau-sigmoid synthetic oracle-fail in `v0.1`:
   ```python
   from gradient_wedge_guard import gradient_wedge_antisym_test
   res = gradient_wedge_antisym_test(zi, zj, y, family="binary", cluster_ids=patient_or_synoptic_ids)
   ```

---

## 4. Registered Resume Path (Parked Post-Major-Papers)

> **Status (`2026-12-08`):** Parked cleanly at `v0.1b` while flagship biological/physical papers clear confirmatory review; resume after major papers to ship as a short, discoverable methods note for human researchers and literature-searching agents.

- **Target Deliverable:** Lightweight 5–6 page **arXiv `stat.ME` / Zenodo methods note** — working title: *"Monotone Link Curvature Fabricates Antisymmetric Bilinear Interactions in Vector Fields"* (+ public code/benchmark release of [`scripts/gradient_wedge_guard.py`](scripts/gradient_wedge_guard.py) and [`results/g7b_formal_verification.json`](results/g7b_formal_verification.json)).
- **Required Framing & Technical Checklist on Resume:**
  1. **Searchable Prose Hook Up Front:** Lead with the intuitive 2D `east_low + north_high` wind-helicity example explaining why `(east_low * north_high) - (north_low * east_high)` fires under a purely additive risk curve.
  2. **Explicit Theorem 1–2 Hypotheses & Boundaries:** State exact regularity conditions for pointwise cross-Hessian vs. Stein-lemma moments (elliptical/Gaussian $Z$); state the exact $d=2$ correlation bound $\text{Corr}^2(A_{01}, W_{ij}) = \frac{1-\rho^2}{2}\sin^2\theta \le \frac{1}{2}$ proving $\ge 50\%$ retained signal variance; explicitly note the general non-radial nonlinear $f_i(Z_i)$ scope boundary (where $\hat f_i \hat f_j$ acts via Taylor expansion in $(\hat f_i, \hat f_j)$ alongside the cubic-spline link $\hat g$ rather than a single fixed direction $u_i \wedge u_j$).
  3. **Scalar Literature Positioning:** Cite Loftus (1978), Cox (1984), Wagenmakers et al. (2012), and Sailer & Harms (2017) cleanly for $d=1$ scalar link distortion so the $d \ge 2$ antisymmetric extension is crystal clear.
  4. **One 2-Panel Figure (Mode C `MANUSCRIPT_PROTOCOL.md`):** Panel A = geometric intuition (`east_low + north_high` leaking into `u_1 v_2 - v_1 u_2`); Panel B = 4-regime FWER & power summary from `results/g7b_formal_verification.json`.
  5. **Distribution Note:** Submit to arXiv `stat.ME` (if endorsed, else cross-list via `q-bio.QM` / `physics.data-an` or Zenodo/OSF).

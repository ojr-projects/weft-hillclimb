# Track 17 — `WEFT-Mirages` (`P1` + `XJ4`): How Pairwise Truth Fakes Higher-Order Terms

- **Status:** `SANDBOX — ACTIVE (v0.1)` (O.J.R. Priority `P1` from [`IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md`](../IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md), bundling `XJ4` O-information takedown and §3.1 gradient-wedge leakage as Generator 7b).
- **Vault Seal:** `N/A` for `v0.1` (100% synthetic mathematical & simulation suite).

---

## 1. Core Thesis & Scope

Across domains (networks, statistical physics, ecology, pharmacovigilance, materials science, neuroscience, clinical waveforms, atmospheric columns), purely **pairwise** (or **additive**) generative laws repeatedly produce statistically significant **$k \ge 3$ (or bilinear antisymmetric)** interactions when viewed through realistic observation processes.

This track builds an exact, self-contained **7-Generator Mirage Lab** in Amari log-linear ($\theta_S$) and bilinear coordinates:
1. **G1 — Loopy-Graph Marginalization:** Marginalizing out correlated environment/blanket nodes in a strictly pairwise Ising graph induces $\theta_{012}^{\text{marg}} \neq 0$; remedied by full Markov-blanket stratification (broken by partial shell-1 conditioning).
2. **G2 — Latent-State Mixture & Frailty:** Mixing pairwise/independent laws over discrete latent states or continuous frailty induces $\theta_{\ge 3} \neq 0$ with no universal sign rule ($\text{Gamma}(\alpha)$ rare limit gives $(-1)^{|S|}$ for $|S|\ge 2$, resolving Scout A's sign discrepancy; lognormal rare limit gives $\theta_{\ge 3} \to 0$; discrete $K=2,3$ mixtures take either sign); remedied by disjoint flank fixed-width background stratification + `M_mix2` double barrier (broken by equal-quantile valley-straddling or in-window total-weight collider conditioning).
3. **G3 — Markov Lumping / Coarse-Graining:** Coarse-graining a strictly 1st-order Markov chain induces spurious 3-gram ($k=3$) structure; remedied by a full-sequence fitted lumped-chain parametric bootstrap (broken by a naive coarse 1st-order bootstrap).
4. **G4 — Noisy Channel & Thinning:** Symmetric per-site flip $\epsilon_i$ attenuates Walsh moments diagonally by $\prod_{i\in S}(1-2\epsilon_i)$ while fabricating $\theta_{123}(\tilde X) \neq 0$ in log-linear coordinates; asymmetric flips act triangularly in inclusion order; rare-limit thinning leaks $O(\psi(1-p))$; remedied by exact $(\bigotimes C_i^{-1})\hat p$ deconvolution + calibrated bootstrap (broken by miscalibrated $\hat\epsilon$).
5. **G5 — Latent-Gaussian Probit Threshold (HMSC):** Multivariate probit with pairwise correlation only implies $\theta_{123} \neq 0$ whenever threshold $t \neq 0$ ($0, -0.57, -1.47, -2.14$ at $r=0.6, t=0,1,2,2.5$); remedied by parametric bootstrap against the fitted probit-implied $\hat\theta_{123}^{\text{probit}}$ (broken by covariate-stratified testing against $0$).
6. **G6 — Selection / Berkson Collider:** Logistic selection $s = \text{expit}(c + \sum \beta_i x_i)$ induces rare-limit bias $-s_0\prod_{i\in S}(a_i-1) + O(s_0^2)$; remedied by negative-control-outcome conditional-binomial `dd` under event-nondifferential selection (broken by event-differential notoriety selection).
7. **G7 — Monotone-Link & Vector Gradient-Wedge Antisymmetric Leakage:** Even for $d \ge 2$ vector fields, a purely additive rotating-gradient model $y = g(\sum_k f_k(z_k))$ has cross-Hessian $g'' \nabla f_i \nabla f_j^\top$ with nonzero antisymmetric wedge $\frac{1}{2}g''(\nabla f_i \wedge \nabla f_j)$ whenever $\nabla f_i \nparallel \nabla f_j$; remedied by logistic-GAM/SIM residualization + 1-df $\operatorname{span}(\nabla \hat f_i \nabla \hat f_j^\top)$ projection (broken by linear-1D-only removal).
8. **`XJ4` — O-Information vs. Amari $D_3$:** Frustrated pairwise Ising triangles and trivariate Gaussians have $\theta_{123} \equiv 0$, yet O-information ($\Omega_3$) falsely rejects at $\approx 100\%$ while exact Amari $2^3$ IPF $D_3$ ($\text{df}=1$) holds nominal $\le 0.05$.

---

## 2. Gate Bar (`v0.1`)

For every module (G1–G7 + `XJ4`):
1. Ground-truth null has **zero terms above order 2** (or additive for G7) by construction.
2. Closed-form / numerical identities match analytical formulas.
3. Named **incumbent / naive estimator fires** ($\text{FWER} > 0.50$).
4. Named **remedy holds** ($\text{FWER} \le 0.05$, Clopper–Pearson 95% upper bound reported) AND recovers planted genuine higher-order signal at **$> 80\%$ power**.
5. Named **deliberately broken remedy fires** ($\text{FWER} > 0.50$).

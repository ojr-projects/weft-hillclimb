# Lab Notebook — Track `17_weft_mirages` (`P1` + `XJ4`)

> **Scope:** Track-exclusive lab notebook for `17_weft_mirages` (concurrent-safe; root `LAB_NOTEBOOK.md` and `workspaces/tier2_lab/LAB_NOTEBOOK.md` remain untouched).

---

## Entry 001 — 2026-12-07 — `[17_weft_mirages]` Prior-Art Audit + `v0.1` 7-Generator Mirage Gate (`PASS`)

- **Pre-Exec Prior-Art Audit (`PRIOR_ART_AUDIT.md`):**
  - Independent `research` subagent verified all 6 references in `IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md` §1.2 are real (`Caprioglio, Mediano & Berthouze 2026, PRL 136:127401 / 179y-qp6j`; `Gehlen et al. 2024, Entropy 26(10):837`; `Liardi et al. 2026, arXiv:2610.03764`; `Vuffray/Lokhov RISE 2016/2018`; `DuMouchel MGPS/EXCESS2 1999/2001`; `Blanchet 2020 / Stolf & Dunson 2024 JSDM`).
  - **Key positioning findings:**
    - `G5` (probit threshold $\to \theta_{123}$) maps directly to computational neuroscience's **Dichotomized Gaussian (DG)** literature (**Amari et al. 2003**; **Macke, Opper & Bethge 2011, *PRL* 106:208102**; **Yu et al. 2011**); transferring this calibration to ecology's HMSC/JSDMs is valuable cross-field transfer, not new math.
    - `XJ4` builds on **Rosas et al. (2022, *Nat. Phys.*)** and **Caprioglio et al. (2026, *PRL*)**, adding calibrated $e$-flat Amari $D_3$ ($\text{df}=1$) testing head-to-head against $\Omega_3$.
    - **`G7b` (Vector Gradient-Wedge Antisymmetric Leakage)** — proving that $y = g(\sum_k f_k(z_k))$ leaks $\frac{1}{2}g''(\nabla f_i \wedge \nabla f_j) \neq 0$ into antisymmetric bilinear tensors whenever 1D gradients rotate ($\nabla f_i \nparallel \nabla f_j$), plus the 1-df $\operatorname{span}(\nabla \hat f_i \nabla \hat f_j^\top)$ projection fix — has **zero published prior art**.
  - **Positioning Decision:** House `17_weft_mirages` primarily as **`weft-hillclimb`'s standing adversarial $k \ge 3$ anti-mirage stress-test suite** (protecting `12`–`16`, `XA1`, `XH1`, `XJ2`), with potential standalone external publication focused sharply on **G7b + calibrated $D_3$ vs. $\Omega_3$** (or as the Methods suite of a multi-domain rescue paper).

- **Script & Output (`v0.1`):**
  - [`scripts/v01_seven_generators_gate.py`](scripts/v01_seven_generators_gate.py) $\to$ [`results/v01_seven_generators_gate.json`](results/v01_seven_generators_gate.json) (`443.74s`, `seed=20261207`, `all_passed=True`).
  - Zero $>2$-body terms (and strictly additive 1D for G7) in all null generators by construction.

- **Exact Closed-Form & Numerical Identities:**
  1. **G1 (9-node exact Ising):** $\theta_{\text{marg}}^{\text{null}} = +0.3598$, `max|theta| (B1-only)` $= 0.3458$, `max|theta| (full blanket)` $= 4.44 \times 10^{-15} < 10^{-12}$.
  2. **G2 (Mixture & Frailty):** Gamma($\alpha=2$) rare-limit confirms $(-1)^{|S|}$ for $|S|\ge 2$ ($\theta_2 = +0.4055/+0.4056$, $\theta_3 = -0.1178/-0.1178$, $\theta_4 = +0.0532/+0.0532$, resolving Scout A's sign note); lognormal ($\sigma=0.8$) $\theta_3$ shrinks $0.0950 \to 0.00791 \to 0.000357$ as $c = 0.3 \to 0.03 \to 0.003$; discrete $K=2$ mixtures take both signs ($-1.3733$ and $+0.2205$); 4-site `M_mix2` barrier (`6` residual df): $\text{dLL}_{\text{pairmix}} = 6.84 < 8.41$ ($\chi^2_6$ $p > 0.01$) vs. $\text{dLL}_{\text{genuine}} = 86.26$.
  3. **G3 (6-state Lumped Markov):** Kemeny–Snell coarse-block violation $= 0.55$.
  4. **G4 (Noisy Channel & Thinning):** Symmetric Walsh diagonal attenuation max err $= 1.67 \times 10^{-16}$ while $\theta_{012}(\tilde X) = +0.1948$ ($\theta_{012}(X) = -4.44 \times 10^{-16}$); asymmetric inclusion-triangular max non-subset entry $= 5.55 \times 10^{-17}$; rare thinning shrinks $0.1085 \to 0.0893 \to 0.0383$ across $\psi = 0.3 \to 0.03 \to 0.003$.
  5. **G5 (Probit / Dichotomized Gaussian):** Singularity-free trigonometric Plackett 24-pt Gauss–Legendre `_phi2_bvn` matches `scipy.stats.multivariate_normal.cdf` to $5.55 \times 10^{-17}$; probit-implied $\theta_{012}(r=0.6, t)$ = $\{0.0: -7.55\times 10^{-6},\; 1.0: -0.5704,\; 2.0: -1.4679,\; 2.5: -2.1365\}$.
  6. **G6 (Selection / Berkson):** Rare-selection bias residual vs. $-s_0\prod(a_i-1)$ scales $1.41 \times 10^{-5} \to 1.31 \times 10^{-3} \to 7.33 \times 10^{-2}$ for $s_0 = 0.001, 0.01, 0.1$; common selection induces $\theta_3 = +0.2387$.
  7. **G7 (Gradient-Wedge):** Analytical Stein-lemma moment $+0.07421$ vs. MC $+0.07219$ (`abs_diff = 0.00201`).
  8. **XJ4 (O-Information vs. $D_3$):** Frustrated Ising $\theta_3 = 0.0$ ($\Omega_3 = -0.0685$); $t=0$ Gaussian symmetry error $= 1.93 \times 10^{-7}$ ($\Omega_{3,\text{cont}} = -0.9749$).

- **Simulation Gate Summary ($\alpha = 0.05$, Clopper–Pearson 95% CIs):**

| Module | Incumbent Null | Broken Remedy Null | Calibrated Remedy Null (`binom_p_gt_005`) | Planted Signal Power |
|---|---:|---:|---:|---:|
| **G1** (Loopy Graph) | `235/250 = 0.940` | `214/250 = 0.856` *(shell-1 only)* | `13/250 = 0.052` (`[0.028, 0.087]`, `p=0.48`) | `250/250 = 1.000` |
| **G2** (Latent Mixture) | `200/200 = 1.000` | `200/200 = 1.000` *(eq-quant)*; `200/200 = 1.000` *($W_{\text{in}}\ge 1$)* | `7/200 = 0.035` (`[0.014, 0.071]`, `p=0.87`) | `200/200 = 1.000` |
| **G3** (Markov Lumping) | `40/40 = 1.000` | `40/40 = 1.000` *(order-1 boot)* | `0/40 = 0.000` (`[0.000, 0.088]`, `p=1.00`) | `40/40 = 1.000` |
| **G4** (Noisy Channel) | `198/200 = 0.990` | `171/200 = 0.855` *(miscal $\hat\epsilon$)* | `12/200 = 0.060` (`[0.031, 0.102]`, `p=0.30`) | `200/200 = 1.000` |
| **G5** (Probit HMSC) | `188/200 = 0.940` | `174/200 = 0.870` *(strat vs 0)* | `13/200 = 0.065` (`[0.035, 0.109]`, `p=0.20`) | `185/200 = 0.925` |
| **G6** (Selection/Berkson) | `195/200 = 0.975` | `200/200 = 1.000` *(notoriety)* | `13/200 = 0.065` (`[0.035, 0.109]`, `p=0.20`) | `200/200 = 1.000` |
| **G7** (Gradient-Wedge) | `100/100 = 1.000` | `100/100 = 1.000` *(1D poly)*; `88/100 = 0.880` *(no wedge)* | `4/100 = 0.040` (`[0.011, 0.099]`, `p=0.74`) | `100/100 = 1.000` |
| **XJ4** (O-Info vs $D_3$) | `250/250 = 1.000` *(Ising)*; `250/250 = 1.000` *(Gauss)* | — | `16/250 = 0.064` *(Ising, `p=0.19`)*; `12/250 = 0.048` *(Gauss, `p=0.59`)* | — |

- **Internal Code & Math Integrity Review:**
  - Fresh clean-context `self` subagent [`9165e1ba`](conversation://9165e1ba-7bb4-40cb-8b3a-0c0f77e37db3) audited `v01_seven_generators_gate.py`, `v01_seven_generators_gate.json`, `BRIEF.md`, and `PRIOR_ART_AUDIT.md` and returned **`CLEAN`** (zero code/math bugs found; verified all 8 null generator purities, sign conventions, Plackett quadrature, Baum–Welch, forward-channel LRT, and JSON parity).
  - Non-blocking doc notes logged from review: `run_g7` power arm uses `0.02 + 0.63 * expit(2.5*(eta_a - 1.5))` while the null arm uses `0.02 + 0.55 * expit(3.5*(eta - 1.2))` (2.2 slope); `BRIEF.md` updated to reflect full-sequence HMM bootstrap in G3.

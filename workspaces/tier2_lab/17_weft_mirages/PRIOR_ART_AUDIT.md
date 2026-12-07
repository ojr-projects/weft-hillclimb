# Prior-Art Audit — Track 17 (`17_weft_mirages` / `P1` + `XJ4`)

**Target Claim:** *"How pairwise truth fakes higher-order terms: 7 observation-process generators in Amari log-linear coordinates + calibrated remedies + O-information critique."*  
**Audit Date:** 2026-12-07  
**Scope:** Verification of all §1.2 references from [`IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md`](../IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md), cross-domain literature sweep across G1–G7 + `XJ4`, novelty vs. overlap verdict, and recommended strategic positioning.

---

## 1. Verification of §1.2 References

All six §1.2 references in `IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md` are **real, verified publications/preprints** (no hallucinated or garbled IDs). Several directly constrain `P1` and `XJ4`'s novelty claims.

| Intake Cite | Verified Citation (Authors, Title, Venue, Year, DOI/arXiv) | What It Covers | What It Omits Relative to `P1` |
|---|---|---|---|
| **PRL `179y-qp6j`** | Caprioglio, E., Mediano, P. A. M., & Berthouze, L. (2026). *"Synergistic Motifs in Gaussian Systems."* *Physical Review Letters*, 136(12), 127401 (25 Mar 2026). DOI: `10.1103/179y-qp6j` · arXiv: `2505.24686`. | Proves that purely pairwise couplings generate synergy-dominated O-information ($\Omega < 0$) when correlation/coupling structures contain antibalanced (frustrated) motifs (sufficient in static Gaussians; necessary in weak-coupling Ornstein–Uhlenbeck processes; validated numerically on **pairwise Ising models** and oscillatory networks). | Does **not** work in Amari log-linear $\theta_S$ coordinates, does **not** contrast $\Omega$ against the calibrated Amari $D_3$ G-test, does **not** treat G1–G7 observation-process generators, and provides **no** frequentist FWER-controlled remedies. |
| **Gehlen et al. 2024** | Gehlen, J., Li, J., Hourican, C., Tassi, S., Mishra, P. P., Lehtimäki, T., Kähönen, M., Raitakari, O., Bosch, J. A., & Quax, R. (2024). *"Bias in O-Information Estimation."* *Entropy*, 26(10), 837. DOI: `10.3390/e26100837` (PMC11507536). | Documents that naive plug-in discrete O-information is severely biased toward synergy ($\hat\Omega < 0$) on independent variables whenever sample size $N$ is small relative to the joint bin count $K$; derives a Miller–Maddow Taylor bias correction (which only partially removes small-sample bias). | Addresses **finite-sample entropy estimation bias** under independence—not infinite-sample ($N \to \infty$) false synergy on frustrated pairwise Ising/Gaussian systems (`XJ4`), not Amari $\theta_S$, and not G1–G7 observation processes. |
| **`arXiv:2610.03764` ("Statistical Dark Matter")** | Liardi, A., Rosas, F. E., Marinazzo, D., Varley, T. F., Gastpar, M., & Mediano, P. A. M. (2026). *"Statistical Dark Matter: Synergy is everywhere but is hard to capture."* arXiv: `2610.03764` [cs.IT]. | **Real arXiv ID (not hallucinated).** Argues the *converse* side of the higher-order debate: as system size grows, many-body systems become dominated by information-theoretic synergy ("statistical dark matter"), which standard pairwise/factor models (e.g., pairwise Ising, factor analysis) severely underestimate or miss. | Focuses on showing true higher-order behaviors are missed by pairwise models—not on how pairwise generative mechanisms seen through G1–G7 observation filters fabricate spurious $k \ge 3$ log-linear $\theta_S$ parameters, nor on frequentist mechanism-testing remedies. |
| **Vuffray / Lokhov RISE** | Vuffray, M., Misra, S., Lokhov, A. Y., & Chertkov, M. (2016). *"Interaction Screening: Efficient and Sample-Optimal Learning of Ising Models."* *NIPS 2016*, Vol. 29 (arXiv: `1605.07252`). Also Lokhov, A. Y., Vuffray, M., Misra, S., & Chertkov, M. (2018), *"Optimal structure and parameter learning of Ising models"*, *Science Advances*, 4(3), e1700791 (`10.1126/sciadv.1700791`). | Introduces the convex $\ell_1$-regularized Interaction Screening Estimator (RISE) on Markov-blanket conditional laws for sample-optimal ($N \sim \log p$) recovery of pairwise Ising couplings and graph structure. | Targets *pairwise* Ising graph recovery/parameter estimation; does **not** build FWER-controlled hypothesis tests for $k \ge 3$ terms, orbit pooling, or calibrated remedies for G2–G7 observation processes. |
| **DuMouchel MGPS / EXCESS2** | DuMouchel, W. (1999). *"Bayesian Data Mining in Large Frequency Tables, with an Application to the FDA Spontaneous Reporting System."* *The American Statistician* (1999). Extended in DuMouchel, W., & Pregibon, D. (2001), *"Empirical Bayes screening for multi-item associations"*, *KDD '01*, pp. 67–76 (`10.1145/502512.502526`). | Defines Empirical Bayes Gamma–Poisson Shrinker (GPS/MGPS) and the `EXCESS2` metric comparing observed 3-item report counts against an **"all-2-factor" log-linear expected count** ($E2_{ijk}$) in spontaneous reporting tables (FAERS). | Confirms the no-3-way null is standard in pharmacovigilance; however, `EXCESS2` uses Empirical Bayes shrinkage rather than exact/overdispersion-calibrated tests or negative-control-outcome `dd` under Berkson reporting selection (G6). |
| **JSDM / HMSC Probit Literature** | Warton et al. (2015, *TREE*, `10.1016/j.tree.2015.09.007`); Ovaskainen et al. (2017, *Ecol. Lett.*, `10.1111/ele.12757`); Tikhonov et al. (2020, *MEE*, `10.1111/2041-210X.13345`); Blanchet, Cazelles, & Gravel (2020, *Ecol. Lett.*, `10.1111/ele.13525`); Poggiato et al. (2021, *TREE*, `10.1016/j.tree.2021.01.002`); Stolf & Dunson (2024, *"Infinite joint species distribution models"*, arXiv: `2402.13384`, *Biometrika*). | Blanchet et al. (2020) and Poggiato et al. (2021) prove residual JSDM co-occurrence does not identify biotic interactions; Stolf & Dunson (2024) note that latent-Gaussian probit JSDMs induce non-Gaussian/higher-order dependence implicitly through thresholding. | Ecology has **not** quantified the probit-implied Amari $\theta_{123}(t)$ as a function of prevalence threshold $t$. **HOWEVER**, computational neuroscience *has* studied this exact mathematical model under the name **Dichotomized Gaussian (DG)** (see §2, G5). |

---

## 2. Cross-Domain Literature Audit by Generator (G1–G7 + `XJ4`)

No single existing paper or benchmark unifies **all seven** observation-process generators into Amari log-linear ($\theta_S$) coordinates with FWER-calibrated remedies and broken-remedy oracles. However, **each individual generator (except G7b) has substantial prior art in its home literature**:

### G1 — Loopy-Graph Marginalization
- **Prior Art:** Standard graphical-model theory and inverse statistical physics: marginalizing variables out of a Markov random field induces higher-order cliques/potentials; conditioning on the Markov blanket restores exact conditional independence/homogeneity, formalized via Besag's (1974) coding sets (`10.1111/j.2517-6161.1974.tb00999.x`), Zelen's (1971) exact test across $2 \times 2$ strata (`10.1093/biomet/58.1.129`), and Vuffray/Lokhov's RISE (2016/2018).
- **Gap:** While known to graphical-model theorists, naive marginal triplet scans and motif-KL summaries remain common in hypergraph network science and materials short-range-order (`XB1`), and partial-shell conditioning (broken remedy) is rarely demonstrated explicitly in an Amari $D_3$ oracle panel.

### G2 — Latent-State Mixtures & Frailty
- **Prior Art:** Deeply established across statistics and neuroscience:
  - *Neuroscience / Amari coordinates:* Martignon et al. (2000, *Neural Comput.*, `10.1162/089976600300014872`) and Shimazaki, Amari, Brown, & Grün (2012, *PLOS Comput. Biol.*, `10.1371/journal.pcbi.1002385`) explicitly proved that non-stationarity / latent-state rate fluctuations fabricate spurious higher-order $\theta_{\ge 3}$ in Amari log-linear coordinates.
  - *Statistics / survival:* Simpson/Yule marginal collapsing and shared frailty models (gamma/lognormal mixtures) inducing non-zero cross-product / log-odds interactions.
- **Gap:** The non-existence of a universal sign rule across discrete mixtures vs. gamma rare-limit $(-1)^{|S|}$ vs. lognormal rare-limit $\to 0$, paired with WEFT's fixed-width flank stratification + `M_mix2` barrier (and valley-straddling quantile failure), is a clean operational contribution, though the qualitative phenomenon is classic.

### G3 — Markov Lumping / Coarse-Graining
- **Prior Art:** Foundational probability theory: Kemeny & Snell (1960, *Finite Markov Chains*) established strong/weak lumpability conditions showing coarse-grained first-order Markov chains generally lose the Markov property and exhibit apparent higher-order memory; Pfante, Bertschinger, Olbrich, Ay, & Jost (2014, *Adv. Complex Syst.*, `10.1142/S0219525914500076`) formalize coarse-grained closure and level identification.
- **Gap:** Operationalizing the **split-half fitted lumped-chain parametric bootstrap** against a naive coarse 1st-order null in Amari $k=3$ log-linear coordinates is practical engineering rather than new theory.

### G4 — Noisy Channels & Thinning
- **Prior Art:**
  - *Categorical log-linear models:* Chen (1979, *JASA*, `10.1080/01621459.1979.10482542`) analyzed log-linear models under misclassification and double sampling.
  - *Quantum readout & Walsh/tensor inversion:* Bravyi, Sheldon, Kandala, McKay, & Gambetta (2021, *Phys. Rev. A*, `10.1103/PhysRevA.103.042605`) formalized tensor-product confusion-matrix mitigation ($\bigotimes C_i^{-1}$) for multiqubit binary readout channels.
  - *Ecology thinning:* Rota et al. (2016, *Methods Ecol. Evol.*, `10.1111/2041-210X.12587`) modeled species interactions under imperfect detection (`occuMulti`).
- **Gap:** Expressing symmetric flip attenuation ($\prod_{i \in S}(1-2\epsilon_i)$ in the Walsh basis) alongside spurious log-linear $\theta_{123}(\tilde X) \neq 0$ fabrication and rare-limit thinning leakage $O(\psi(1-p))$ in one framework is crisp, but the underlying linear channel inversion is already standard.

### G5 — Latent-Gaussian Probit Threshold (HMSC / Dichotomized Gaussian)
- **Prior Art (CRITICAL OVERLAP):** While ecological JSDM reviews (Blanchet et al. 2020; Poggiato et al. 2021; Stolf & Dunson 2024) only mention higher-order implications qualitatively, **computational neuroscience studied this exact generator extensively as the Dichotomized Gaussian (DG) model**:
  - **Amari, Nakahara, Wu, & Sakai (2003)** (*Neural Comput.*, 15(1), 127–142) proved common Gaussian inputs generate higher-order interactions in Amari coordinates.
  - **Macke, Opper, & Bethge (2011)** (*PRL*, 106(20), 208102) proved analytically that thresholding correlated multivariate Gaussians (pairwise input correlations only) induces substantial higher-order $\theta_{\ge 3}$ correlations, entropy shifts, and heat-capacity signatures.
  - **Yu, Yang, Nakahara, Santos, Nikolić, & Plenz (2011)** (*J. Neurosci.*, `10.1523/JNEUROSCI.3127-11.2011`) demonstrated DG vs. pairwise maximum-entropy behavior on cortical activity.
- **Gap:** Bridging neuroscience's DG/Amari $\theta_S$ results directly to ecology's HMSC/probit JSDMs (where researchers test co-occurrence without comparing against probit-implied $\hat\theta_{123}^{\text{probit}}$) is a valuable cross-field transfer, **but claiming the probit $\to \theta_{123}$ mechanism itself as mathematically new would be immediately rejected by referees citing Macke et al. (2011) and Amari et al. (2003).**

### G6 — Selection / Berkson Collider
- **Prior Art:** Classical epidemiology/causality (Berkson 1946) and pharmacovigilance disproportionality (DuMouchel & Pregibon 2001; Norén et al. 2008, *Stat. Med.*, `10.1002/sim.3247`; `arXiv:2504.00646` using hypergeometric + MCMC + penalized logistic post-treatment for high-order cocktails).
- **Gap:** The explicit rare-selection Möbius bias formula $-s_0 \prod_{i \in S}(a_i - 1) + O(s_0^2)$ and pairing it with a **negative-control-outcome conditional-binomial `dd`** (plus event-differential notoriety failure mode) is a sharp applied contribution.

### G7 — Monotone-Link Distortion (G7a) & Vector Gradient-Wedge Antisymmetric Leakage (G7b)
- **Prior Art on G7a (Scalar):** Extensively known in statistics, psychometrics, and genetics—Loftus (1978, *Mem. Cogn.*, `10.3758/BF03197461`), Cox (1984, *Int. Stat. Rev.*, `10.2307/1403235`), Wagenmakers et al. (2012, *Mem. Cogn.*, `10.3758/s13421-011-0158-0`), and Sailer & Harms (2017, *Genetics*, `10.1534/genetics.116.195214`).
- **Prior Art on G7b (Vector Gradient-Wedge Antisymmetric Leakage):** Web searches across nonparametric statistics, single-index models, and bilinear interaction tests found **no existing published paper** identifying that for $d \ge 2$ vector fields, a purely additive single-index/monotone-link model $y = g(\sum_k f_k(z_k))$ generates cross-Hessian $g'' \nabla f_i \nabla f_j^\top$ with **non-zero antisymmetric wedge** $\frac{1}{2}g''(\nabla f_i \wedge \nabla f_j) \neq 0$ whenever 1D gradients rotate across positions ($\nabla f_i \nparallel \nabla f_j$), nor proposing the 1-df $\operatorname{span}(\nabla \hat f_i \nabla \hat f_j^\top)$ projection remedy. **This is genuinely novel** (and directly corrects an error in the initial bilinear-WEFT assumption).

### `XJ4` — O-Information ($\Omega_3$) vs. Amari $D_3$
- **Prior Art:**
  - Rosas et al. (2019, *PRE*, `10.1103/PhysRevE.100.032305`) introduced O-information; Rosas et al. (2022, *Nat. Phys.*, `10.1038/s41567-022-01548-5`) explicitly warned against conflating **high-order mechanisms** (hypergraphs/Hamiltonians) with **high-order behaviours** (PID/O-information).
  - Varley, Pope, Faskowitz, & Sporns (2023, *Commun. Biol.*, `10.1038/s42003-023-04843-w`, PMC10125999) applied Gaussian O-information to fMRI cortical synergy.
  - Gehlen et al. (2024, *Entropy*, `10.3390/e26100837`) documented finite-sample discrete O-information bias.
  - **Caprioglio, Mediano, & Berthouze (2026, *PRL*, `10.1103/179y-qp6j`)** directly proved that pairwise Gaussian and pairwise Ising frustrated motifs produce negative (synergistic) O-information.
- **Gap / Critique:** Because Rosas et al. (2022) and Caprioglio et al. (2026) **already proved** that pairwise systems generate $\Omega < 0$, `XJ4` cannot be sold as a standalone discovery that "O-information fires on pairwise systems." Its remaining novelty is **operational/statistical**: pairing $\Omega_3$ head-to-head against Amari's $2^3$ IPF $D_3$ G-test ($\text{df}=1$) to show how $e$-flat mechanism testing stays calibrated ($\text{FWER} \le 0.05$) where information-theoretic behavior metrics fire at $\sim 100\%$.

---

## 3. Crisp Verdict & Recommended Positioning

### (a) Piecemeal Prior Art vs. Genuine Novelty
- **Already published piecemeal:** Every qualitative mirage in G1–G6 and G7a—plus the core `XJ4` claim that pairwise Gaussian/Ising systems generate O-information synergy—is already published in separate literatures (often decades apart, using incompatible notations). Missing Amari et al. (2003), Macke et al. (2011), Shimazaki et al. (2012), Chen (1979), Bravyi et al. (2021), Rosas et al. (2022), and Caprioglio et al. (2026) would be fatal in peer review.
- **Genuinely novel:**
  1. **G7b (Vector Gradient-Wedge Antisymmetric Leakage):** $\frac{1}{2}g''(\nabla f_i \wedge \nabla f_j) \neq 0$ from additive rotating-gradient fields and its 1-df $\operatorname{span}(\nabla \hat f_i \nabla \hat f_j^\top)$ projection fix.
  2. **Unified Cross-Field Amari Benchmark + Broken-Remedy Oracles:** Translating all 7 observation filters into one canonical coordinate system (Amari $\theta_S$ + $d \times d$ bilinear blocks) with paired **naive-fires / calibrated-remedy-holds / broken-remedy-fires** unit tests.
  3. **Cross-Field Bridges:** Explicitly importing neuroscience's Dichotomized Gaussian / Amari $\theta_S$ theory into ecological JSDMs (G5), and pairing frequentist Amari $D_3$ calibration directly against $\Omega_3$ post-Caprioglio 2026 (`XJ4`).

### (b) Publication Viability & Positioning Recommendation
1. **Do NOT pitch `P1` as a standalone "we discovered that pairwise truth fakes higher-order terms / O-information" methods paper.** That framing is pre-empted by Rosas et al. (2022 *Nat. Phys.*), Caprioglio et al. (2026 *PRL*), Macke et al. (2011 *PRL*), and Shimazaki et al. (2012 *PLOS Comput. Biol.*). A pure synthetic 7-generator paper without real-data rescues would likely be triaged as a "useful tutorial/review rather than new methodology."
2. **Primary Role (Immediate High ROI):** Keep `17_weft_mirages` (`P1`) as **`weft-hillclimb`'s mandatory internal adversarial stress-test suite and reusable diagnostic library**—every active track (`12_weft_qec` via G1/G4, `13`–`16` via G7b + G2, `XA1` via G5, `XH1` via G6, `XJ2` via G1/G6) must clear the relevant generator's oracle-fail before self-submission.
3. **Viable External Publication Paths (Choose One Only After Real-Data Traction):**
   - **Option A (Sharpest standalone math/methods note):** Publish a focused short paper/note centering on the **truly new math**—**G7b (Vector Gradient-Wedge Antisymmetric Leakage & Projection Remedy)** paired with **Calibrated $e$-Projection ($D_3$) vs. O-Information ($\Omega_3$)**—explicitly building on Caprioglio et al. (2026) rather than claiming to discover their result.
   - **Option B (Benchmark / Perspective with real-data rescues):** If paired with 2–3 real-data reversals/rescues from Tracks `12`–`16` / `XA1` / `XH1` / `XJ2`, the 7-generator Amari panel becomes a strong cross-disciplinary *Benchmark / Perspective* (or the adversarial Methods suite of a flagship `P2` / multi-domain WEFT paper).

---

## 4. Verified Reference Ledger (DOIs / arXiv IDs Checked via Web Search)

1. Amari, S. (2001). Information Geometry on Hierarchy of Probability Distributions. *IEEE Transactions on Information Theory*, 47(5), 1701–1711. DOI: `10.1109/18.930911`.
2. Amari, S., Nakahara, H., Wu, S., & Sakai, Y. (2003). Synchronous Firing and Higher-Order Interactions in Neuron Pool. *Neural Computation*, 15(1), 127–142.
3. Besag, J. (1974). Spatial Interaction and the Statistical Analysis of Lattice Systems. *Journal of the Royal Statistical Society: Series B (Methodological)*, 36(2), 192–225. DOI: `10.1111/j.2517-6161.1974.tb00999.x`.
4. Blanchet, F. G., Cazelles, K., & Gravel, D. (2020). Co-occurrence is not evidence of ecological interactions. *Ecology Letters*. DOI: `10.1111/ele.13525`.
5. Bravyi, S., Sheldon, S., Kandala, A., McKay, D. C., & Gambetta, J. M. (2021). Mitigating measurement errors in multiqubit experiments. *Physical Review A*, 103(4), 042605. DOI: `10.1103/PhysRevA.103.042605`.
6. Caprioglio, E., Mediano, P. A. M., & Berthouze, L. (2026). Synergistic Motifs in Gaussian Systems. *Physical Review Letters*, 136(12), 127401. DOI: `10.1103/179y-qp6j` · arXiv: `2505.24686`.
7. Chen, T. T. (1979). Log-Linear Models for Categorical Data with Misclassification and Double Sampling. *Journal of the American Statistical Association*, 74(366a), 481–488. DOI: `10.1080/01621459.1979.10482542`.
8. Cox, D. R. (1984). Interaction (with discussion). *International Statistical Review*, 52(1), 1–24 (1–31). DOI: `10.2307/1403235`.
9. DuMouchel, W. (1999). Bayesian Data Mining in Large Frequency Tables, with an Application to the FDA Spontaneous Reporting System. *The American Statistician*.
10. DuMouchel, W., & Pregibon, D. (2001). Empirical Bayes screening for multi-item associations. *KDD '01*, 67–76. DOI: `10.1145/502512.502526`.
11. Gehlen, J., Li, J., Hourican, C., Tassi, S., Mishra, P. P., Lehtimäki, T., Kähönen, M., Raitakari, O., Bosch, J. A., & Quax, R. (2024). Bias in O-Information Estimation. *Entropy*, 26(10), 837. DOI: `10.3390/e26100837`.
12. Kemeny, J. G., & Snell, J. L. (1960). *Finite Markov Chains*. Van Nostrand.
13. Liardi, A., Rosas, F. E., Marinazzo, D., Varley, T. F., Gastpar, M., & Mediano, P. A. M. (2026). Statistical Dark Matter: Synergy is everywhere but is hard to capture. arXiv: `2610.03764`.
14. Loftus, G. R. (1978). On interpretation of interactions. *Memory & Cognition*, 6(3), 312–319. DOI: `10.3758/BF03197461`.
15. Lokhov, A. Y., Vuffray, M., Misra, S., & Chertkov, M. (2018). Optimal structure and parameter learning of Ising models. *Science Advances*, 4(3), e1700791. DOI: `10.1126/sciadv.1700791`.
16. Macke, J. H., Opper, M., & Bethge, M. (2011). Common input explains higher-order correlations and entropy in a simple model of neural population activity. *Physical Review Letters*, 106(20), 208102.
17. Martignon, L., Deco, G., Laskey, K., Diamond, M., Freiwald, W., & Vaadia, E. (2000). Neural Coding: Higher-Order Temporal Patterns in the Neurostatistics of Cell Assemblies. *Neural Computation*, 12(11), 2621–2653. DOI: `10.1162/089976600300014872`.
18. Norén, G. N., Sundberg, R., Bate, A., & Edwards, I. R. (2008). A statistical methodology for drug–drug interaction surveillance. *Statistics in Medicine*, 27(16), 3057–3070. DOI: `10.1002/sim.3247`.
19. Ovaskainen, O., Tikhonov, G., Norberg, A., Blanchet, F. G., Duan, L., Dunson, D., Roslin, T., & Abrego, N. (2017). How to make more out of community data? A conceptual framework and its implementation as models and software. *Ecology Letters*. DOI: `10.1111/ele.12757`.
20. Pfante, O., Bertschinger, N., Olbrich, E., Ay, N., & Jost, J. (2014). Comparison between different methods of level identification. *Advances in Complex Systems*, 17(2), 1450007. DOI: `10.1142/S0219525914500076`.
21. Poggiato, G., et al. (2021). On the interpretations of joint modeling in community ecology. *Trends in Ecology & Evolution*. DOI: `10.1016/j.tree.2021.01.002`.
22. Rosas, F. E., Mediano, P. A. M., Gastpar, M., & Jensen, H. J. (2019). Quantifying high-order interdependencies via multivariate extensions of the mutual information. *Physical Review E*, 100(3), 032305. DOI: `10.1103/PhysRevE.100.032305`.
23. Rosas, F. E., Mediano, P. A. M., Luppi, A. I., Varley, T. F., Lizier, J. T., Stramaglia, S., Jensen, H. J., & Marinazzo, D. (2022). Disentangling high-order mechanisms and high-order behaviours in complex systems. *Nature Physics*, 18, 476–477. DOI: `10.1038/s41567-022-01548-5`.
24. Rota, C. T., Ferreira, M. A. R., Kays, R. W., Forrester, T. D., Kalies, E. L., McShea, W. J., Parsons, A. W., & Millspaugh, J. J. (2016). A multispecies occupancy model for two or more interacting species. *Methods in Ecology and Evolution*, 7(10), 1164–1173. DOI: `10.1111/2041-210X.12587`.
25. Sailer, Z. R., & Harms, M. J. (2017). Detecting High-Order Epistasis in Nonlinear Genotype-Phenotype Maps. *Genetics*, 205(3), 1079–1088. DOI: `10.1534/genetics.116.195214`.
26. Shimazaki, H., Amari, S., Brown, E. N., & Grün, S. (2012). State-Space Analysis of Time-Varying Higher-Order Spike Correlation for Multiple Neural Spike Train Data. *PLOS Computational Biology*, 8(3), e1002385. DOI: `10.1371/journal.pcbi.1002385`.
27. Stolf, F., & Dunson, D. B. (2024). Infinite joint species distribution models. arXiv: `2402.13384` (*Biometrika*).
28. Tikhonov, G., Opedal, Ø. H., Abrego, N., Lehikoinen, A., de Jonge, M. M. J., Oksanen, J., & Ovaskainen, O. (2020). Joint species distribution modelling with the r-package Hmsc. *Methods in Ecology and Evolution*. DOI: `10.1111/2041-210X.13345`.
29. Varley, T. F., Pope, M., Faskowitz, J., & Sporns, O. (2023). Multivariate information theory uncovers synergistic subsystems of the human cerebral cortex. *Communications Biology*. DOI: `10.1038/s42003-023-04843-w` (correction `10.1038/s42003-023-04984-y`).
30. Vuffray, M., Misra, S., Lokhov, A. Y., & Chertkov, M. (2016). Interaction Screening: Efficient and Sample-Optimal Learning of Ising Models. *NIPS 2016*, Vol. 29 (arXiv: `1605.07252`).
31. Wagenmakers, E.-J., Krypotos, A.-M., Criss, A. H., & Iverson, G. (2012). On the interpretation of removable interactions: A survey of the field 33 years after Loftus. *Memory & Cognition*. DOI: `10.3758/s13421-011-0158-0`.
32. Warton, D. I., Blanchet, F. G., O'Hara, R. B., Ovaskainen, O., Taskinen, S., Walker, S. C., & Hui, F. K. C. (2015). So Many Variables: Joint Modeling in Community Ecology. *Trends in Ecology & Evolution*, 30(12), 766–779. DOI: `10.1016/j.tree.2015.09.007`.
33. Yu, S., Yang, H., Nakahara, H., Santos, G. S., Nikolić, D., & Plenz, D. (2011). Higher-order interactions characterized in cortical activity. *The Journal of Neuroscience*, 31(48), 17514–17526. DOI: `10.1523/JNEUROSCI.3127-11.2011`.
34. Zelen, M. (1971). The analysis of several $2 \times 2$ contingency tables. *Biometrika*, 58(1), 129–137. DOI: `10.1093/biomet/58.1.129`.
35. *Computo* / `arXiv:2504.00646` (2025). Detecting adverse high-order drug interactions from individual case safety reports using computational statistics on disproportionality measures.

# Lab Notebook — `05_weft_ribo` (`WEFT-Ribo`, Chat 7 Exclusive Log)

> **Exclusive log for Chat 7 (`workspaces/05_weft_ribo/`).** Promoted from `workspaces/tier2_lab/05_weft_ribo/` after clearing both synthetic Gate A and real yeast RNase I `DEV` Gate B at commit `388928b`.

---

## Entry 001 — 2026-12-04 — `v0.1` — Promoted Baseline (Gate A Synthetic & Yeast RNase I `DEV` Gate B PASSED)

- **Origin & Core Mathematical Primitives (Carried Over from `tier2_lab` Entry 004, commit `388928b`):**
  - **Exact 3-Way Amari Pythagorean Alphabet Split ($\mathcal{G}_6 \subset \mathcal{A}_{20} \subset \mathcal{C}_{61}$):** Nested $61\times 61$ block-marginal IPF achieves `pyth_err = 2.08e-17..2.67e-17` across pure `G6`, pure `AA|G6`, pure `syn|AA`, and mixed skewed codon-usage tables, while proving genuine non-commutativity of coarsening vs nested IPF on paired **$2\times 61\times 61$ `dd` tables** (`Exact nested 61x61 dd KL = -7.59e-19` vs `Naive coarsened G6 dd KL = +0.00368` Simpson/IPF hallucination).
  - **Bias-Cancelling Conditional-Binomial `dd` + QB Overdispersion Cap + Adaptive Sparse EB:** Exact Schur-complement per-gene fixed effects $\alpha_g$ (post-review `max(|d_beta|, |d_alpha|) < 1e-5` convergence), Beta-Binomial MoM quasi-binomial overdispersion-capped site weights $w_s = N_s / (1 + \hat{\rho}(N_s - 1))$, gene-clustered Rademacher wild bootstrap, and `O(N)` zero-RAM `bincount` Adaptive Sparse EB screening.
- **Synthetic Gate A (`results/v01_ribo_gate.json`, 25 reps, post-review `7e3b8822`):**
  - Zipf dominance (`67.3%` reads in top 10% genes) + nonlinear site RNase bias + Beta-Binomial OD + AR(1) ACF: `SingleCond (oracle-fail) = 1.00`, `UncappedSite (oracle-fail) = 1.00`, `QB+Site = 0.08` → **`QB+GeneCluster = 0.00`**.
  - Planted power & held-out unseen-gene `ΔLL` (12 splits): `non-adj(-2,0) power = 0.93`, `off-target FWER = 0.07`; Adaptive Sparse EB achieves **`dLL(Full vs O1+Adj) = +19.1` (`100% > 0`)** (`O2_all vs O1+Adj = +17.2`, `100% > 0`; `O3_tri vs O2_all = +1.9`, `58% > 0`; vs dense L2 ridge failure `-28.9`).
- **Real Yeast RNase I `DEV` Gate B (`results/v01_ribo_gateB_yeast_dev.json` & `v01_ribo_gateB_crossbatch.json`, `GSE89704` `eIF5A` depletion, `N = 173,239` `DEV` sites across `1,983` genes; `2,983 / 6,008` nuclear ORFs rejected by first-line vault guard):**
  - Exact integer read recovery from RPM quanta (`WT1=21.3M, WT2=10.6M, d1=26.0M, d2=12.6M`); `89.5%` reading-frame-0 periodicity, START onset cliff `+15 nt`, STOP cliff `+12 nt` (`4.1x` `eIF5A` stop-codon surge -> exact calibrated A-site delta `+12 nt`); top-50 genes carry `52.6%` of reads.
  - Conditional-Binomial `dd` `G6` scan (`-6..0`, `rho_hat = 0.0820`, `17/21` pairs FWER `<= 0.05`): led by **non-adjacent `(-2, 0)` (`T = 604.8`)** ahead of adjacent `(-1, 0)` (`462.8`) and `(-2, -1)` (`390.2`).
  - **5-Fold Unseen-Gene CV `ΔLL` (Inside `DEV`):** **`5/5` folds strictly positive on every tier** — `Adj vs O1 = +5,623.8`, **`O2_all vs O1+Adj = +5,805.5`** (led blind by `G6(-2,0): Acidic-ProGly` `Z = +18.23` and `AA(-2,0): D-P` `Z = +15.21`), **`O3_tri vs O2_all = +1,584.1`**, **`Full vs O1+Adj = +7,389.5`** (`+13,013.4` vs Order-1).
  - **Independent Cross-Batch Unseen-Gene Replication (`B1 <-> B2`):** Rules out `WT1 vs WT2` inter-batch library drift (`max_T = 117.1`): `train_B1 -> test_B2` gets **`ΔLL(Full vs O1+Adj) = +1,868.9`** (`+1,486.7` non-adj + `+382.2` O3), and `train_B2 -> test_B1` gets **`+1,557.9`** (`+1,488.2` non-adj + `+69.7` O3).
  - **$2\times 2$ Mechanistic Double Dissociation (`syn|AA` Decoding vs `AA`/`G6` PTC):** Exact 3-way Amari split (`pyth_err = 0.0`): basal `WT` pausing is `73.1% syn|AA` (`26.9% G6+AA`), whereas `eIF5A` `dd` shifts to `48.4% G6+AA` (`51.5% syn|AA`). Post-420-codon Order-1 landmark motifs: **Gamble 2016 12 synonymous inhibitory pairs (`N=102`)** get `WT = +3.67` → `eIF5A dd = -3.42`, while **`Pro-Pro` (`AA`, `N=1,556`)** gets `WT = -3.18` → **`eIF5A dd = +12.30`**.
- **Next Steps for Chat 7 (`v0.2` Hillclimb on `DEV`):**
  1. Add batch-stratified (`B1`/`B2`) replicate-robust sandwich SEs so biological replicate batch drift is explicitly controlled in formal hypothesis testing (not just cross-batch CV).
  2. Upgrade Adaptive Sparse EB to **hierarchical group/BLOSUM62-informed shrinkage** (`G6 → AA → syn` and `G6^3 → AA^3` Order-3 tripeptides) and benchmark against an explicit `iXnos`-style Order-1 + dense-adjacent-pair comparator on `DEV`.
  3. Expand `DEV` validation to bacterial antibiotics (`GSE86536` `Cam`/`Lzd`, `GSE64488` `Δefp`, `GSE61619` `Ery`/`Tel` — verifying MNase `±1–2 nt` frame-uncertainty sensitivity) and yeast disomes (`GSE145723`), keeping `VAL_DEV` & `VAULT_FINAL` strictly sealed until `AUDIT 1`.

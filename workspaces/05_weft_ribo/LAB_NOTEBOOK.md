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


---

## Entry 002 — 2026-12-05 — `v0.2` — Exit-Tunnel Biophysical Harmonic (`r=4`) $\oplus$ 1-df $\mathcal{B}^\perp$ SKAT, Batch-Stratified Yeast `eIF5A` & 4-Drug *E. coli* `DEV` Expansion

- **Cross-Feed Math Upgrade (`docs/CROSS_FEED_NOTES.md` §2, `06_weft_protdd` → `05_weft_ribo`):**
  - Replaced fixed `G6` classes (`25 df` O2 / `216 df` O3) and unguided `8,000`-cell tripeptides with an exact $L^2(w_{\text{tr}})$-orthonormal **$r = 4$ Exit-Tunnel Biophysical Harmonic Basis** (`Charge`, `Steric Bulk/Volume`, `Pro/Gly Backbone Kink`, `Hydrophobicity`) $\oplus$ **1-df Gene-Clustered $\mathcal{B}^\perp$ SKAT** (`scripts/ribo_v02_harmonic_skat_gate.py`):
    - **Order-2 AA pairs (`21` pairs in `-6..0`):** `16-df` Harmonic Wald + `1-df` $\mathcal{B}^\perp$ SKAT (`400` cells) with exact Schur-complement `NuisanceProjector` and exact analytical post-harmonic wild-bootstrap re-projection (`U_corr = U_raw - M_cell @ cho_solve(cho_h, A_boot)`).
    - **Order-3 tripeptides (`(-2,-1,0)` E–P–A):** compresses `8,000 df` → **`64-df` Harmonic + `1-df` $\mathcal{B}^\perp$ SKAT**, conditioning on Order-1 codons + all 3 pairwise O2 harmonics + screened `B^perp` face spikes.
    - **Key Math Fix Caught on Synthetic Gate:** Replaced uncentered empirical $\sum_g s_{c,g}^2$ SKAT denominator (which self-studentized sharp spikes to $\le m_{\text{eff}}$) with the null QB Fisher variance scaled by median gene-cluster dispersion ratio (preserving exact gene-clustered wild-bootstrap calibration while restoring spike power from `0.35 → 0.95`).
- **Synthetic `v0.2` Gate (`results/v02_ribo_harmonic_skat_gate.json`, `n_reps = 20`, Zipf + nonlinear RNase bias + BB OD + AR(1) ACF):**
  - **Pure Null:** Oracle-fail Uncapped+Site `Harm = 1.00`; QB+GeneCluster `O2_Harm = 0.10`, `O2_SKAT = 0.00`, `O2_Omni = 0.00`, `O3_SKAT1 = 0.00` (note: `O3_Harm64 = 0.25` on small `G=240` Zipf genes — flagged for `n_reps=50` check in `v0.3`).
  - **Order-2 $\to$ Order-3 Leakage Null (strong smooth + sharp O2 planted, 0 O3):** `O3_Harm64 = 0.00`, `O3_SKAT1 = 0.00`, `O3_Omni = 0.00`.
  - **Order-2 Disentanglement:** Smooth `charge(-4) × charge(-1)` → `Harm = 1.00 (SKAT = 0.00)`; sharp spike `C(-3)-C(0)` → `SKAT = 0.95 (Harm = 0.00)`; off-target FWER `0.00 / 0.00`.
  - **Order-3 Smooth Power:** `Harm64 = 1.00 (SKAT1 = 0.10)`.
- **Real Yeast RNase I `DEV` `v0.2` Benchmark (`scripts/ribo_v02_yeast_dev.py`, `results/v02_ribo_yeast_dev.json`, `GSE89704` `eIF5A`, `N = 173,239` `DEV` sites / `1,983` genes; `2,983` sealed ORFs skipped):**
  - **Batch-Stratified Conditional-Binomial `dd` (`B1` + `B2` stacked, `N_obs = 309,792`, separate `gene × batch` FEs, shared gene-level wild bootstrap):**
    - Order-2: `17/21` `Harm16`, `13/21` `SKAT1`, led by non-adjacent `(-2, 0)` (`Harm16 = 526.3, SKAT1 = 177,032`) and `(-1, 0)` (`Harm16 = 446.2, SKAT1 = 387,413`).
    - Order-3 `E-P-A (-2,-1,0)`: **`Harm64 = 408.1 (p = 0.0025)`**, **`SKAT1 = 85,018.1 (p = 0.0025)`** (vs `WT1 vs WT2` replicate null `Harm64 = 88.1, SKAT1 = 2,016.5` — `42×` SKAT / `4.6×` Harmonic separation).
    - **Independent `B1` vs `B2` Replicate Concordance:** **8 / 8 (`100%`)** top `E-P-A` `B^perp` tripeptide spikes (`G-G-S`, `G-D-L`, `V-P-S`, `S-Q-G`, `D-S-K`, `G-S-T`, `D-G-L`, `V-P-T`) replicate with identical sign and `|Z| >= 2.2` in BOTH independent batches!
  - **5-Fold Unseen-Gene CV `ΔLL` Ablation (Inside `DEV` ORFs, `5/5` folds positive on every tier):**
    - `O1 + iXnos-Adj` (dense ridge adj AA + adj syn): **`+8,676.25`**
    - `v0.1` Adaptive Sparse EB (`G6 + AA + G6^3 + AA^3`): **`+13,013.35`** (`+4,337.11` vs `iXnos-Adj`)
    - **`v0.2` Biophysical Harmonic + `B^perp` Sparse Spike EB:** **`+15,376.94`** (**`+2,363.58` over `v0.1`**, **`+6,700.68` over `iXnos-Adj`**, **`5/5` folds**):
      - `Adj (Harm+B^perp) = +6,388.03` → `+NonAdj-Harm (304 df) = +4,367.03` → `+NonAdj-B^perp = +3,069.85` → **`+O3-Harm64 = +565.61` (`5/5`)** → **`+O3-B^perp = +986.40` (`5/5`)** (`+1,552.01` total Order-3 gain above full Order-2!).
- **4-Drug *E. coli* Antibiotic `DEV` Expansion (`scripts/ribo_v02_ecoli_antibiotics_dev.py`, `results/v02_ribo_ecoli_antibiotics_dev.json`, `U00096.2`, `2,098` sealed ORFs skipped by first-line vault guard):**
  - **Reference & Internal Review Integrity Catches (Fixed & Re-Run):**
    1. Metagene check caught `U00096.2` (`4,639,675 bp`) vs `U00096.3` (`4,641,652 bp`) coordinate mismatch; switching to exact `U00096.2` snapped STOP cliffs into place (`delta = -2` on `GSE86536`, `delta = 0` on `GSE61619`).
    2. Fresh internal review subagent caught & fixed **[P1]** 21× read-count inflation on center-weighted `GSE61619` WIGs (`v2/v1 = 1.0500` → exact `q_1read = (v1*v2)/(v2-v1) ≈ 0.090` RPM) and **[P2]** 1-nt off-by-one on `-`-strand periodicity slice (`36.7% → 46.0%`), then re-ran `ribo_v02_ecoli_antibiotics_dev.py` cleanly.
  - **Post-Fix Unseen-Gene 5-Fold CV & Blind Motifs (`25/25` folds `v0.2 > iXnos-Adj` across all 5 yeast + *E. coli* datasets!):**
    - **`GSE86536_CHL` (`N = 40,447`, `738` genes):** `v0.2 = +2,125.1` vs `iXnosAdj = +802.7` (**`+1,322.4`**, `5/5` folds; Non-Adj Harm `+1,237.5`; `O3 = +20.3`, `2/5`). MNase `±2 nt` sensitivity confirms `3-nt` codon summing (`Harm16 = 202.4`) cleanly rescues MNase fuzziness.
    - **`GSE86536_LZD` (`N = 37,379`, `732` genes):** `v0.2 = +1,549.7` vs `iXnosAdj = +935.9` (**`+613.8`**, `5/5` folds; `O3 = -52.8`, `0/5` — honest PTC Order-2-only negative control!).
    - **`GSE61619_ERY` (`N = 70,670`, `859` genes):** `v0.2 = +897.7` vs `iXnosAdj = +599.6` (**`+298.2`**, `5/5` folds; Non-Adj Harm `+607.0`); blindly recovers `(-2,0)` `R-R (+5.1)`, `(-1,0)` `D-K (+8.2)`, and `O3` `Harm64 = 104.3 (p = 0.0033)`, `SKAT1 = 1,932.4 (p = 0.0066)` (`I-D-K +4.66`, `K-D-K +3.73`).
    - **`GSE61619_TEL` (`N = 68,787`, `817` genes):** `v0.2 = +1,457.2` vs `iXnosAdj = +286.2` (**`+1,171.0`**, `5/5` folds; Non-Adj Harm `+1,121.4` + Non-Adj `B^perp` `+192.6`); blindly recovers the `i, i+2` `+x+` exit-tunnel arrest ruler (`(-2,0)` `R-R +8.2`, `(-3,-1)` `R-R +5.7`, `(-4,-2)` `R-R +5.0`) and `O3` `Harm64 = 86.8 (p = 0.0199)` (`K-D-K +3.90`, `P-D-K +3.38`).
- **Next Concrete Step (Stone's Throw Pause before `AUDIT 1` Freeze):**
  - Check `d=64` finite-sample `pure_null_o3` at `n_reps=50` + adaptive O3 harmonic shrinkage (so smaller MNase cohorts don't lose `-30` ΔLL on unshrunk 64-df O3) and optionally add `GSE64488` (`Δefp`, bacterial ortholog of yeast `eIF5A`) before freezing `DEV` for Claude Fable `AUDIT 1`.


---

## Entry 003 — 2026-12-05 — `v0.3` Stone's Throw — Ledoit–Wolf `d=64` Calibration (`n=50`), *E. coli* `Δefp` (`GSE64488`), Cross-Kingdom Transfer & Adaptive EB-O3

- **Script & Results:** `scripts/ribo_v03_stones_throw.py` → `results/v03_ribo_stones_throw.json` (plus Ledoit–Wolf sandwich stabilization in `scripts/ribo_v02_harmonic_skat_gate.py`).
- **Internal Code & Data Integrity Review:** **5 / 5 PASS** (vault-guard compliance, zero CV leakage, exact `NC_000913.2` fixedStep recovery, Ledoit–Wolf `Sig_reg` bootstrap invariance, zero-shot transfer cleanliness; zero P0/P1 bugs).
- **1. Finite-Sample `d = 64` Ledoit–Wolf Diagonal-Target Sandwich Calibration (`n_reps = 50`):**
  - Shrinking `Sig` by `lw_alpha = clip(d / (2 * G_eff), 0, 0.35)` (identical `Sig_reg` in observed & Rademacher bootstrap) completely resolved the `v0.2` small-`G_eff` Wishart inflation (`0.25 → 0.020`):
    - **Pure Null O3 (`n = 50`):** `Harm64 = 0.020 [0.001, 0.106]`, `SKAT1 = 0.040`.
    - **O2 → O3 Leakage Null (`n = 50`):** `Harm64 = 0.060 [0.013, 0.165]`, `SKAT1 = 0.000`.
- **2. *E. coli* `Δefp` (`GSE64488`, MOPS `rep1` & `rep2`, exact `U00096.2` / `NC_000913.2`, exact integer reads `v2/v1 = 2.0`, `N = 115,300` `DEV` sites across `1,304` genes; `2,098` sealed ORFs skipped):**
  - Auto-calibrated exact `delta = +12 nt` (`frame_periodicity = 44.1%`).
  - **O2 & O3 Signals:** `(-2,-1)` `Harm16 = 342.5 (p = 0.0033)`, `(-1,0)` `SKAT1 = 319,856.9` (`P-P +8.2`, plus MOPS-media `I-I +22.8`), and **Order-3 `E-P-A (-2,-1,0)`** `Harm64 = 160.5 (p = 0.0033)`, `SKAT1 = 3,245.2 (p = 0.0033)` led by canonical `X-P-P` / `X-P-G` motifs (`T-P-P -5.18`, `A-P-P +4.52`, `S-P-G +3.62`, `V-P-G -3.48`). *(Caveat logged transparently: `WT1 vs WT2` replicate null in `GSE64488` shows non-zero digestion drift `O2 max_Harm16 = 202.8`, `O3 Harm64 = 102.2`, confirming why yeast RNase I remains our primary 0-nt calibration oracle.)*
  - **5-Fold Unseen-Gene CV (`DEV`):** `O1 + iXnos-Adj = +2,832.2` → **`v0.3` Full = `+4,688.4`** (**`+1,856.2` over `iXnos-Adj`, `5/5` folds**), with **Order-3 strictly positive on `5/5` folds (`+127.3` ΔLL above full O2)**!
  - **Portfolio Total:** **`30 / 30` unseen-gene folds `WEFT-Ribo > O1 + iXnos-Adj`** across **6 / 6 cross-kingdom datasets** (`Yeast eIF5A`, *E. coli* `Δefp`, `CHL`, `LZD`, `ERY`, `TEL`), with **`5/5` strictly positive Order-3 ΔLL** on BOTH evolutionary orthologs (`Yeast eIF5A +1,552.0` & *E. coli* `Δefp +127.3`).
- **3. Cross-Kingdom Biophysical Harmonic Transfer (Yeast `eIF5A` $\leftrightarrow$ *E. coli*, ~3 Billion Years Apart):**
  - Universal 4-axis PTC harmonics (`48` O2 harmonics across `(-2,0), (-1,0), (-2,-1)`) transfer strongly between Yeast `eIF5A` and *E. coli* exit-tunnel macrolides/ketolides (**`TEL`: `r = +0.344, p = 0.0166`, Zero-Shot `Y→E Z = +10.35`, `E→Y Z = +19.44`**; **`ERY`: `Y→E Z = +6.56`, `E→Y Z = +13.03`**) and weakly positive from `Δefp → Yeast` (`E→Y Z = +4.89`, attenuated by MOPS `I-I` starvation confounding in `GSE64488`), while showing **opposite sign** against PTC-only **`CHL`** (`Y→E Z = -8.83`, `E→Y Z = -16.51`).
- **4. Adaptive Empirical-Bayes `O3` Harmonic Shrinkage:**
  - Eliminated the `v0.2` Order-3 bleed on the Order-2-only negative control **`E. coli LZD`** (`-52.8 → -2.0` ΔLL, `mean_tr_z2 = 74.1 < 86.6`, raising `v0.3 vs iXnos` from `+613.8 → +664.6`, `5/5` folds) while preserving 100% of `Δefp`'s `+127.3` (`5/5` folds) Order-3 gain.
- **Readiness:** `v0.3` Stone's Throw is complete and clean — ready to freeze `DEV` and prepare `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1.md` for Claude Fable `AUDIT 1` whenever O.J.R. gives the word!


---

## Entry 004 — 2026-12-06 — `v0.3` Pre-`AUDIT 1` Polish, Black-Box Comparators, `Δefp` LB Check & `DEV` Freeze

- **Script & Results:** `scripts/ribo_v03_audit1_polish.py` → `results/v03_ribo_audit1_polish.json`; parity checker `scripts/verify_handoff_parity.py`; frozen handoff `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1.md`.
- **Part A — Strong Black-Box Nonlinear Comparators on Yeast `GSE89704` (`DEV`, Exact Same 5-Fold Unseen-Gene Split `seed=202605`):**
  - Evaluated on identical unseen-gene QB quasi-log-likelihood (`eval_qll_given_offset`, profiling unseen-gene intercepts `a_te` identically across all models; scalar logit step `gamma` calibrated strictly on `tr`):
    - `O1 + HistGBDT(depth=4)`: **`+13,537.66`**
    - `O1 + HistGBDT(depth=6)`: **`+13,748.07`**
    - **`WEFT-Ribo v0.3`:** **`+15,376.94`** — beats `HistGBDT(d6)` by **`+1,628.87`** (`4/5` folds), captures **`99.09%`** of the `v0.3 + HistGBDT(d6)` nonlinear ceiling (`+15,518.49`, residual GBDT only `+141.55`), and sits within `4.7%` of an unconstrained 2-layer `MLP(128, 64)` (`+16,130.99`, `-754.05`, which has zero calibrated hypothesis tests or motif attribution).
- **Part B — *E. coli* `Δefp` Rich LB-Media Check (`GSE64488`, `wt_lb1/2` vs `efp_lb1/2`, `N = 113,692` `DEV` sites across `1,249` genes; `2,098` sealed ORFs skipped):**
  - Removes MOPS minimal-media `I-I` (`+22.8`) starvation confounding (replaced by the known Woolstenhulme LB Ser-depletion `S-S` `+27.3` signature alongside genuine `(-2,-1) P-P +8.1`, `G-P -6.8`, `P-P-V -4.49`, `E-P-G -3.69`, `G-P-I +3.52`, `T-P-P -3.46`).
  - **5-Fold Unseen-Gene CV:** `O1 + iXnos-Adj = +2,399.14` → **`v0.3 = +4,104.53`** (**`+1,705.39` over `iXnos-Adj`, `5/5` folds**; **`O3 = +37.37`, `4/5` folds**). Portfolio total: **`35 / 35` unseen-gene CV folds `WEFT-Ribo > O1 + iXnos-Adj`** across Yeast + 6 *E. coli* cohorts (`CHL`, `LZD`, `ERY`, `TEL`, `Δefp` MOPS, `Δefp` LB)!
  - **Cross-Kingdom Transfer (`Yeast eIF5A ↔ E. coli Δefp LB`):** `O2_48` transfer improves cleanly over MOPS (`r = +0.0634 -> +0.1491`, `Y→E_LB O2_Z = +1.44 -> +2.69`, `E_LB→Y O2_Z = +4.89 -> +6.93`), while `O3_64` remains uncorrelated (`r = -0.0148`) due to LB `S-S` depletion.
- **Freeze & Submission:** Frozen `v0.3` `DEV` candidate verified via `verify_handoff_parity.py` and submitted in `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1.md` for Claude Fable `AUDIT 1`.


---

## Entry 005 — 2026-12-06 — `v0.4` (Post-Freeze Exploratory `DEV` Hook) — Yeast Disomes & RQC Clearance (`GSE139036`, Meydan & Guydosh 2020)

- **Freeze Integrity:** Zero frozen `v0.1–v0.3` scripts, JSON artifacts, or `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1.md` (`41508d6`) modified (`verify_handoff_parity.py`: **`29/29 PASS`**).
- **Script & Results:** `scripts/ribo_v04_disome_discovery_dev.py` → `results/v04_ribo_disome_discovery_dev.json` (internal code/data integrity review: **CLEAN PASS, 0 P0/P1 bugs**).
- **Vault Seal & Exact Integer Calibration (`DEV` ORFs Only; `2,983 / 6,008` Sealed ORFs Skipped):**
  - Exact integer reads (`v2/v1 = 2.0000`) recovered for `WT_mono` (`6.43M / 8.48M`), `WT_diso` (`2.53M / 0.63M`), `hel2Δ_diso` (`1.32M / 3.13M`), and `slh1Δ_diso` (`1.71M / 1.05M`).
  - Both `WT_Mono` (`85.2%` frame-0) and `WT_Diso` (`86.7%` frame-0) auto-calibrate to exact leading-ribosome **`delta = +12 nt`** (`START` onset `+15 nt`, `STOP` cliff `+12..+13 nt`).
  - **Real Disome Replicate Null (`WT_diso_rep1_vs_rep2`, `N = 18,180`):** **`0 / 21` `O2 Harm16` (`max = 33.71`)**, **`0 / 21` `O2 SKAT1` (`max = 368.84`)**, `O3 Harm64 = 56.77 (p = 0.392)`, `O3 SKAT1 = 24.84 (p = 0.618)`! *(Note: `WT_mono_rep1_vs_rep2` shows `7/21` O2 / `4/21` SKAT drift, `56.2`.)*
- **Contrast 1 — `WT Disome vs WT Monosome` (`N = 68,386` `DEV` sites, `806` genes):**
  - **Batch-Stratified `O2` & `O3`:** `12/21` `Harm16` and `7/21` `SKAT1`, led by `(-2,-1)` `Harm16 = 130.2` (`G-I +7.1`, `W-P +4.2`), **`(-2, 0)` `Harm16 = 117.3, SKAT1 = 1,977.1`** (`R-K +5.3`, `G-T +4.3`), and **`(-3, -1)` `Harm16 = 90.4, SKAT1 = 1,443.0`** (`K-K +4.6`, `L-R +3.9`), with **`7 / 10` top `O2` spikes concordant across independent `B1` & `B2` batches** (`(-2,0): R-K` `B1 = +6.41, B2 = +5.20`; `(-3,-1): K-K` `B1 = +5.15, B2 = +4.09`; `(-2,-1): G-I` `B1 = +5.97, B2 = +3.16`). Both `O3 E-P-A (-2,-1,0)` (`Harm64 = 101.8, p = 0.0033`) and `Exit (-3,-2,-1)` (`Harm64 = 103.0, p = 0.0033`) reach significance on the `64-df` harmonic test while `O3 B^perp SKAT` is non-significant (`p = 0.369`, `0/8` `B1`/`B2` concordant).
  - **Amari 3-Way Split (`pyth_err = 0.0`):** Collision-enriched sites shift toward codon-level decoding (`syn|AA = 0.805` vs monosome `0.681`).
  - **5-Fold Unseen-Gene CV:** `O1 + iXnos-Adj = +294.05` → `v0.3 = +500.94` (**`+206.91` over `iXnos-Adj`, `4/5` folds**).
  - **Honest Sensitivity & Batch Caveats:** (1) In `B1 ↔ B2` cross-batch CV, `B1→B2` is positive (`+50.46` vs `+15.94`), whereas `B2→B1` is negative (`-493.89`) due to `4×` shallower `wt_d2` depth (`631k` reads). (2) In the `Diso(+15) vs Mono(+12)` 1-codon offset sensitivity check, `v0.3` drops to `+7.85` over `iXnos-Adj` (`2/5` folds, `+490.55` vs `O1`) because shifting disomes by 1 codon converts `(-2,0)/(-2,-1)` into adjacent `(-1,0)` (`iXnos-Adj` jumps `+294.1 -> +482.7`).
- **Contrast 2 — RQC-Cleared Collisions (`hel2Δ Disome vs WT Disome` & `slh1Δ Disome vs WT Disome`; Disome-vs-Disome = `0 nt` Relative Footprint Offset!):**
  - **`hel2Δ Disome vs WT Disome` (`N = 36,631`, `647` genes):** `7/21` `Harm16`, `4/21` `SKAT1`, led by **non-adjacent `(-2, 0)`** (`Harm16 = 107.4, p = 0.0033`; `SKAT1 = 2,066.4, p = 0.0033`), `O3 E-P-A` `Harm64 = 97.1 (p = 0.0033)`, `SKAT1 = 1,592.9 (p = 0.0233)`, `6/10` `B1`/`B2` concordant `O2` spikes, and **`5 / 5` unseen-gene CV folds beating `iXnos-Adj`** (`+343.13` vs `+109.60`, **`+233.55`**; `O3 = +9.23`, `3/5` folds).
  - **`slh1Δ Disome vs WT Disome` (`N = 27,732`, `576` genes):** Independently peaks at **non-adjacent `(-2, 0)`** (`Harm16 = 69.7, p = 0.0033`; `SKAT1 = 1,227.4, p = 0.0033`) and beats `iXnos-Adj` on `3/5` CV folds (`+95.96`, negative overall `-68.60` vs `O1` due to shallow `slh1_d2` depth).
  - **Cross-Pathway `hel2Δ ↔ slh1Δ` RQC Convergence:** Universal exit-tunnel harmonics correlate across the two independent RQC knockouts at **`O2_48 r = +0.8127 (p = 2.31e-12)`** and **`O3_64 r = +0.5487 (p = 2.68e-6)`**, converging identically on `(-2, 0): K-K` (`hel2_B1 = -5.24, hel2_B2 = -4.37, slh1 = -4.71`), `(-1, 0): K-K` (`-3.97 / -3.11 / -3.27`), and `(-2, -1): G-I` (`-2.22 / -2.46 / -3.16`), while `hel2Δ` shows shared positive enrichment at `(-2, 0): K-Y` (`+2.80 / +2.64`), `(-3, -1): V-F` (`+2.12 / +3.17`), and `O3: K-K-V` (`+2.37 / +2.06`).
- **Cross-Mechanism Specificity Matrix (`vs Yeast eIF5A`):**
  - Endogenous `WT Disome vs Monosome` correlates **positively** with `eIF5A` (`O2_48 r = +0.3861, p = 6.72e-3`; zero-shot `eIF5A→Diso Z = +8.62`, `Diso→eIF5A Z = +21.02`), whereas **both** RQC knockouts (`hel2Δ` and `slh1Δ`) **invert `O2_48` against `eIF5A`** (`hel2Δ: r = -0.2523, Z = -8.09 / -20.00`; `slh1Δ: r = -0.3483, p = 0.0153, Z = -6.15 / -20.52`), cleanly separating steady-state PTC/eIF5A-axis collisions from RQC-gated exit-tunnel surveillance!

---

## Pass-2 Audit Remediation & `v0.5` Upgrade (2026-12-06 — `T05-S1`–`T05-S13`)

Following Claude Fable's `AUDIT 1` Pass-1 NO-GO (`docs/audit/AUDIT_LOG.md` lines 2330–2494) and O.J.R.'s scope/paralog authorizations (narrowing `AUDIT 2` confirmatory scope strictly to Yeast `GSE89704`; withdrawing plug-in Amari `2×2` dissociation; demoting *E. coli* + cross-kingdom transfer to window-level descriptive/exploratory outside `AUDIT 2`):

1. **Engine Lock + Exact HC2 Leverage & `Z_nuis` SKAT Fix (`ribo_v02_harmonic_skat_gate.py`, `engine_sha256 = 0987c5dc...`):**
   - Initial `n=200` O2 pure-null (`19/200` Harm16, `0/200` SKAT1) and `n=100` Dense-O2 leakage (`13/100` Uncapped Harm64) exposed in-sample hat-matrix residual shrinkage on Zipf genes (`max h_i = 0.418`) and missing `Z_nuis` bootstrap re-projection in `U_corr`.
   - Added exact MacKinnon–White HC2 scaling (`r_boot = r_resid / sqrt(1 - h_i)`), exact analytical `Z_nuis` SKAT bootstrap re-projection (`M_cell_z @ Bz_boot`), and non-self-studentizing median bootstrap-dispersion scaling (`disp_scale = clip(median(v_boot / v_fisher), 0.1, 6.0)`), plus sparse `SparseNuisanceProjector` and uncapped `test_o3_triad_uncapped_o2`.
   - Verified in `v05_ribo_synth_cal_pass2.json` (`O2 Null200: Harm16 = 9/200 [0.0450], SKAT1 = 5/200 [0.0250], Omnibus = 6/200 [0.0300]`; `Naive-SKAT Fisher oracle-fail = 30/30 [1.000]`; `Dense-O2->O3 Leakage100: Uncapped Harm64 = 1/100 [0.0100], SKAT1 = 3/100 [0.0300]`) and `v02_ribo_harmonic_skat_gate.json` (`O2 Smooth Harm16 = 1.00`, `Spike SKAT1 = 0.95`, `Off-target = 0.00`, `O3 Spike SKAT1 = 0.50`). All 7 JSONs (`v02_*`, `v03_*`, `v05_*`) regenerated with matching `engine_sha256`.
2. **Sequence/Annotation-Only Yeast Paralog Clustering (`ribo_v05_yeast_paralogs.py` -> `splits/yeast_paralog_clusters.json`):**
   - Zero footprint counts touched; clustered all `5,577` valid nuclear single-exon ORFs into `140` multi-gene families (`85` `VAL_DEV` ORFs flagged `val_dev_paralog_purged = True`, leaving `1,330` paralog-clean `VAL_DEV` ORFs).
3. **Decisive Yeast `DEV` `v0.5` Benchmark (`ribo_v05_yeast_pass2.py` -> `v05_ribo_yeast_pass2.json`):**
   - **Paralog-grouped 5-fold CV (`N=173,239`, `1,983` genes / `1,937` families, zero family overlap):** `WEFT-v0.3` sparse screening (`+15,278.22`) loses `-3,037.93` vs `Dense_All21_AA_Ridge` (`+18,316.16`, `r = 200.0` interior optimum `5/5`). Combining the 336-df biophysical harmonic prior with Dense21 + AdjSyn + Uncapped O3 (`WEFT-Ribo v0.5 Full`) jumps to **`+19,508.05` (`5/5` folds)**, beating `Dense_All21_AA_Ridge` (**`+1,191.90, 5/5`**), `Dense21+Syn` (**`+1,211.32, 5/5`**), inner-tuned `LogLoss_MLP` (`+18,199.33`, **WEFT wins `+1,308.70, 5/5`**), and inner-tuned `LogLoss_GBDT` (`+12,703.57`, **WEFT wins `+6,804.48, 5/5`**).
   - **Uncapped O3 (`T05-S3`):** Strictly above uncapped all-21-pair O2 (`+AdjSyn`), `O3 Harm64 (+527.32, 5/5) + O3 B^perp (+507.14, 5/5) = +1,034.44 (5/5)`.
   - **Sample Efficiency (`Part A.2`):** At 25% and 50% training families, `WEFT-v0.5 O2 Hybrid` beats `Dense21` by **`+868.26 (5/5)`** and **`+524.92 (5/5)`**.
   - **Replicate/Swapped Nulls (`Part B`):** `v0.5-Full` = `-542.82 (0/5)` (`WT1 vs WT2`), `+1,161.62` (`d1 vs d2`), `+2,870.67` (`Swapped d1+WT2 vs WT1+d2`, `6.8x` below real `+19,508.05`).
   - **Cross-Batch `B1 <-> B2` (`Part D`):** `v0.5-Full` reaches `+10,453.50` (`B1->B2`: `+440.00` over `Dense21`, `+839.27` over `MLP`, `5/5`) and `+8,363.49` (`B2->B1`: `+214.43` over `Dense21`, `+1,906.45` over `MLP`, `5/5`), with `Uncapped O3` positive `5/5` in both directions (`+546.55` / `+338.91`). Out-of-sample `B1<->B2` cell concordance (zero pooled peeking): `O2 r = +0.7619` (`20/20` Top-20 `|Z|>=2` both ways), `O3 post-uncapped-O2 r = +0.6778` (`20/20` `B1->B2`, `18/20` `B2->B1`, `20/20` same sign).
4. **Pre-Registration (`splits/VAL_DEV_PREREGISTRATION.md`):** Claims P1–P3 and S1–S2 locked before any `VAL_DEV` unseal (`T05-S8`).


---

## Pass-3 Audit Remediation & `v0.6` Upgrade (2026-12-07 — `T05-S14`–`T05-S20`)

Following Claude Fable's `AUDIT 1` Pass-2 verdict (`docs/audit/AUDIT_LOG.md` lines 2743–2891) and O.J.R.'s authorizations (`[WAIVED — O.J.R.]` confirmed for `S4`/`S5`/`S6`; Option-A sensitivity purge + `v0.6` `DEV` upgrade):

1. **Non-Circular Candidate Upgrade (`Dense21_Plus_Tri2_min1` `v0.6_Primary`, `T05-S14` & `T05-S19`):**
   - Expanding dense Order-3 from single `E-P-A` `DenseTriEPA15` (`3,205` cols, `+20,458.56`) to contiguous double-triad **`Dense21_Plus_Tri2_min1` (`(-2,-1,0) + (-3,-2,-1) [min_cell_n=1]`, `15,305` cols)** raises unseen-family `DEV` `ΔLL` to **`+21,072.13` (`5/5` folds)** — beating `Dense21` by **`+2,688.54 (5/5)`**, `DenseTriEPA15` by **`+613.57 (5/5)`**, `v05_Full` by **`+1,491.34 (5/5)`**, tuned `GBDT` by **`+5,250.77 (5/5)`**, `MLP_1seed` by **`+1,809.76 (5/5)`**, and `MLP_3seed` by **`+116.99 (4/5)`**. Cross-batch `B1<->B2`: `+11,524.66` (`+1,476.68` vs `Dense21`, `+282.68` vs `EPA15`, `+109.64` vs `MLP_3seed`) and `+9,336.03` (`+1,186.39` vs `Dense21`, `+307.55` vs `EPA15`, `+1,967.95 [5/5]` vs `MLP_3seed`).
   - Adding `Harm128` (`v0.6_Ablation_Harm128_Tri2`, `r_h3 = 128000`) adds `+82.59 (5/5)` in Part A and `+68.33 (5/5)` in `B2->B1`, but only `3/5` folds in `B1->B2` (`+78.42`), so `Tri2_min1` is frozen strictly as **`v0.6_Primary`** and `Harm128+Tri2` is demoted to secondary pre-registered ablation. Over `95%` of post-O2 predictive gain comes directly from dense `Tri2_min1`. `100%` of L-BFGS fits (`max_iter = 2500`) converged (`success = True`).
   - On all 3 `Part B` negative controls, **`Tri2_min1 - Dense21` is strictly negative (`0/5` folds)**: `WT1_vs_WT2 = -1,905.59 (mean rho_hat=0.0241)`, `d1_vs_d2 = -813.20 (mean rho_hat=0.0819)`, `Swapped = -1,506.44 (mean rho_hat=0.0369)`.
2. **Interior PyTorch CUDA MLP & Multi-Round GBDT Benchmarking (`ribo_v06_mlp_gpu_worker.py`, `T05-S15`):**
   - Isolated PyTorch CUDA worker (`spliceai` env, `torch 2.6.0+cu124`, `RTX 4070`) eliminated TensorFlow RAM bloat and evaluated a 20+ Cartesian grid with held-out paralog-family early stopping (`mode: [1024,512], wd=0.001, ep=16` on Part A — interior on all axes across `15/15` folds). Multi-round `GBDT` mode (`[depth=8, l2=12800.0, n_rounds=19]`) is strictly interior on Part A; boundary hits on F2/`B1->B2` F4 (`n_rounds=35`), `3/15` folds (`l2=51200.0`), and `8/15` folds (`2/5` Part A + `6/10` cross-batch, `d=4`) are disclosed transparently (`GBDT` trails `v0.6` by `+3,260..+5,251` ΔLL).
3. **Fresh-Seed `n=100` Dense-O2 -> O3 Leakage Check (`ribo_v06_o3_fresh_seed_check.py`, `T05-S18`):**
   - Disjoint seeds `[950000, 950099]` / `[951000, 951099]` (`n_boot = 250`, `min_cell_n = 20`, `mean_nuis_cols = 1127.1`): **`Harm64 = 0/100 (0.0000)`**, **`SKAT1 = 6/100 (0.0600)`**, **`Omnibus = 3/100 (0.0300)`** (`engine_sha256` unchanged `0987c5dc...`). Also disclosed Pass-2 `partC_uncapped_o3_tests` real-null rejections (`0.0033`/`0.0399`, zero confirmatory weight for single-library O3 p-values, `T05-S17`), `disp_scale` floor `0.5 -> 0.1`, and stripped all exploratory *E. coli* / transfer p-values (`T05-S20`).
4. **Executable `VAL_DEV` Runner, Dry-Run & Option-A Preregistration (`ribo_v06_val_dev_runner.py`, `VAL_DEV_PREREGISTRATION.md`, `T05-S16`):**
   - `--mode dev_dry_run` (`561.6s`, `2,251` Folds 1–4 ORFs -> `555` Fold 0 ORFs; `2,983` non-`DEV` skipped; zero `VAL_DEV` or `VAULT_FINAL` footprint access) calibrated code-defined `S1` cell-Z concordance and `S2` negative controls (`v06 - Dense21 = -312.31 / -175.03 / -323.24`) under Option-A subsets (`primary_multi_mapping_purged` keeping `1,330` `VAL_DEV` ORFs untouched + `sensitivity_aa7mer_homology_purged` `>= 0.20`). Submitted `docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_1_PASS3.md` (`verify_handoff_parity.py`: `58/58 PASS`).
5. **Pre-Unseal Amendment (`2026-12-08`, Post-`AUDIT 1` Pass 3 `GO` at `074cc17`, [`AUDIT_LOG.md`](../../docs/audit/AUDIT_LOG.md#L3281-L3425)):** Per O.J.R.'s authorization under **`T05-S23`**, demoted `P1 LogLoss_MLP_3seed` from a confirmation kill-switch to a reported benchmark comparison (`VAL_DEV_PREREGISTRATION.md` SHA256 updated `a88a96c06de9fc5d93ea3c91d222380a809c6af45011ce9f95b16b142404f5ba` → `edaf453c4993d3464ff7f6efa8b0c5d99b61aaf10be5e1a5c30c27af6af0500d`). Locked runner [`ribo_v06_val_dev_runner.py`](scripts/ribo_v06_val_dev_runner.py) (`c82ac13582624ca2de04655262c491b7fcf2f4cf88b003879d34c0dd60dcdd1b`) is untouched, and `VAL_DEV` / `VAULT_FINAL` remain sealed awaiting O.J.R.'s run authorization (`T05-S21`/`S22` applied at `AUDIT 2` scoring).


---

## `AUDIT 2` — `VAL_DEV` Confirmatory Replication (`2026-12-08`, `T05-S21`–`T05-S25`)

- **Pre-Freeze Fold-0 Scratch Ablation Disclosure (`T05-S25`, `scratch/05_weft_ribo/diag_fold0_o3_vs_mlp.json`):** Prior to Pass-3 CV, six Order-3 parameterizations were screened on fold 0 against `Dense21` (`+3,638.92` vs `O1`): `Dense21_TriEPA_min1 (+425.89)`, `Dense21_Harm64_TriEPA_min1 (+438.95)`, **`Dense21_TriEPA_plus_m3m2m1_min1 (+541.73, r=50)`**, `Dense21_All5ContigTri_min1 (+358.44)`, `Dense21_All35Triads_min15 (+233.13)`, and `Dense21_All5ContigTri_plus_QuadM3to0_min5 (+383.47)` (alongside fold-0 scratch `mlp_winner [1536,768] = +565.44` over `Dense21`, vs Pass-3 CV fold-0 GBDT `[8,12800.0,19]` and MLP `[1024,512], wd=0.001, ep=16` configurations; Pass-3 MLP widths spanned `[512,256]` in `B1->B2` fold 2 up to `[2048,1024]`). Against fold-0 `DenseTriEPA15` (`+397.12` vs `Dense21`), lowering `min_cell_n 15 -> 1` adds `~+29` (`+425.89`) and adding `(-3,-2,-1)` adds `~+116` (`+541.73`).
- **One-Shot `VAL_DEV` Unseal (`e197f70` Committed Pre-Analysis):** Ran [`ribo_v06_val_dev_runner.py`](scripts/ribo_v06_val_dev_runner.py) (`c82ac135...`) `--mode unseal_val_dev --confirm-audit1-pass` once, unchanged (`759.7s`, exit `0`; `vault_final_skipped = 1,465`, `VAULT_FINAL` 100% sealed), saving [`v06_val_dev_confirmatory.json`](results/v06_val_dev_confirmatory.json) (`3abd5652...`) and [`v06_val_dev_confirmatory_stdout.log`](results/v06_val_dev_confirmatory_stdout.log), committed & pushed BEFORE analysis (`e197f701684cae00ea4c1b684065ac7a0d5d90c3`). `33/33` L-BFGS fits converged (`success = True`).
- **Outcome (`32 / 32` Gated Claims CONFIRMED Jointly on `primary` & `aa7mer`; `32 / 32` on `full`):**
  - **`P1` Pooled (`954` primary / `940` AA7 eval genes >= 20 reads):** `v0.6_Primary` beats `O1` (`+10,049.55` / `+9,617.00`), **`Dense21` (`+1,390.07 [+1,222.87, +1,564.07]` / `+1,320.40 [+1,164.60, +1,486.78]`)**, `Dense21+AdjSyn` (`+1,413.51` / `+1,341.92`), **`DenseTriEPA15` (`+345.39 [+259.05, +434.84]` / `+309.75`)**, `v0.5_Full` (`+811.98` / `+753.91`), `GBDT` (`+1,906.21` / `+1,811.73`), and `MLP_1seed` (`+681.23` / `+650.65`). Non-gated benchmarks: `v0.6_Primary` trails the 3-seed GPU MLP on `P1` (`-253.92 [-462.45, -52.39]` / `-239.69`) and `B1->B2` (`-240.66`), while on `B2->B1` (`+872.80`) the frozen MLP drops below `Dense21` (`3,675.79` vs `3,963.80`)—neither `B2->B1` nor `MLP_1seed` is presented as method superiority (`T05-S23`); secondary `Harm128+Tri2` adds `+30.86 [+15.81, +45.16]`.
  - **`P2` Cross-Batch (Treatment vs Library Isolator, `T05-S24`):** `B1 -> B2` `v06_vs_Dense21 = +924.35 [+786.11, +1,074.20]` (`AA7: +875.77`), `v06_vs_DenseTriEPA15 = +200.55 [+119.58, +286.63]` (`AA7: +182.53`); `B2 -> B1` `v06_vs_Dense21 = +584.79 [+494.55, +679.45]` (`AA7: +558.01`), `v06_vs_DenseTriEPA15 = +204.34 [+141.72, +267.83]` (`AA7: +188.37`), all beating `AdjSyn`, `v0.5_Full`, and `GBDT` with `ci_lo > 0`.
  - **`S1` vs `T05-S22` Null Reference (`v06_val_dev_s22_null_concordance.json`, `269.6s`):** All `9/9` `S1` gates pass on both `primary` & `aa7mer` (`O2 r = 0.7020 / 0.5607 / 0.5789`, `O3-EPA r = 0.5760 / 0.4849 / 0.4693`, `O3-Tri2 r = 0.5107 / 0.4272 / 0.4130`), and **18/18** real correlations exceed the maximum `VAL_DEV`-scale null (`Swapped`: `0.4348` O2, `0.2320` O3-EPA, `0.1762` O3-Tri2) by `+0.1208..+0.3536`.
  - **`S2` Negative Controls:** All `3/3` pass (`WT1_vs_WT2`: `v06_vs_O1 = -1,383.03`, `v06_vs_Dense21 = -932.49`; `d1_vs_d2`: `-55.50`, `-347.93`; `Swapped`: `+165.61` [`1.65%` of P1], `-700.88`), excluding transferable Order-3 artefacts above the overfitting cost. Submitted [`docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_2.md`](../../docs/audit/HANDOFF_05_WEFT_RIBO_AUDIT_2.md) (`verify_audit2_parity.py`: 100% PASS).

---

## `AUDIT 3` Pre-Unseal Prep — `VAULT_FINAL` Preregistration & Regression Check (`2026-12-08`, `T05-S26`–`T05-S29`)

- **`AUDIT 2` Verdict (`GO` Subject to `T05-S26`–`T05-S29`, [`AUDIT_LOG.md`](../../docs/audit/AUDIT_LOG.md#L3569-L3711)):** Claude Fable verified `VAL_DEV` replication (`32/32` gated claims passed on `VAL_DEV`—noting that `P1 Pooled v06_vs_MLP_3seed` was **demoted** pre-unseal by O.J.R. under `T05-S23` and would have failed at `-253.92 [-462.45, -52.39]` vs the `-43.30` equivalence margin) and authorized preparation of the `VAULT_FINAL` pre-unseal packet.
- **O.J.R. Authorizations & `T05-S26` Alignment ([`VAULT_FINAL_PREREGISTRATION.md`](splits/VAULT_FINAL_PREREGISTRATION.md), `cc4960ac...`):**
  1. Combined frozen training split: **`DEV + VAL_DEV`** (`2,806 + 1,415 = 4,221` valid single-exon ORFs), frozen `v0.6` hyperparameters.
  2. Sequence-only `VAULT_FINAL` paralog audit ([`ribo_v06_vault_paralog_audit.py`](scripts/ribo_v06_vault_paralog_audit.py) `49cc452d...` -> [`vault_final_paralog_purge.json`](splits/vault_final_paralog_purge.json) `48b4ef3f...`; opens zero `.tar`/`.wig` files): out of `6,008` nuclear SacCer3 ORFs, **`1,465`** lie in the `VAULT_FINAL` hash range (`75 <= h < 100`), leaving **`1,356`** valid single-exon `VAULT_FINAL` ORFs -> **`92`** sequence-only paralogs purged vs `DEV + VAL_DEV` -> **`1,264`** `primary_multi_mapping_purged` retained -> **`1,234`** `sensitivity_aa7mer_homology_purged` retained (`122` dropped at >= 0.20, `157` at >= 0.10 including multi-mapping).
  3. Scoring & transparent reporting rules (`T05-S26`–`T05-S28`): `30` primary gated claims; `S1` gated strictly on in-run Pearson `real_r > max_null_r` across the 4 pooled null contrasts with Spearman `rho` reported side-by-side (`O2 B1->B2` rank margin `+0.0165`, whereas `O3 EPA` and `O3 Tri2` clear both Pearson and Spearman nulls decisively); all `v06_vs_MLP_1seed` / `v06_vs_MLP_3seed` contrasts reported transparently without gating; `Harm128Tri2_vs_Tri2` retained as 3 secondary non-gating ablation rows; `Dense21_vs_O1` reported across all 3 `S2` negative controls (`Swapped` `+866.48` vs `v06 - Dense21 = -700.88`).
- **Zero-Diff `DEV -> VAL_DEV` Regression & Pre-Unseal Seal Verification (`T05-S29`):**
  - Ran [`ribo_v06_vault_final_runner.py`](scripts/ribo_v06_vault_final_runner.py) (`fdc3947e...`) `--mode dev_val_regression` (`1050.2s`, `33/33` L-BFGS converged; `vault_final_skipped = 1,465`, `VAULT_FINAL_valid_single_exon = 0`), writing [`v06_vault_runner_valdev_regression.json`](results/v06_vault_runner_valdev_regression.json) (`93bf68c6...`) with exact zero-diff equality against `v06_val_dev_confirmatory.json` and `v06_val_dev_s22_null_concordance.json` (`30/30` primary + `3/3` secondary `Harm128` PASS).
  - Non-mutating verifier [`verify_audit3_preunseal.py`](scripts/verify_audit3_preunseal.py) (`67d22bee...`) confirmed **`140/140 checks PASSED`** across [`docs/audit/HANDOFF_05_WEFT_RIBO_VAULT_PREUNSEAL.md`](../../docs/audit/HANDOFF_05_WEFT_RIBO_VAULT_PREUNSEAL.md). **`VAULT_FINAL` remains logically sealed** (`results/v06_vault_final_confirmatory.json` absent; `--mode unseal_vault_final` not run).

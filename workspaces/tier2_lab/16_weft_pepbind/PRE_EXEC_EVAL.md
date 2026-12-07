# Pre-Exec Evaluation — Track `16_weft_pepbind` (`WEFT-PepBind`)

- **Evaluation Subagent:** `8fdf4556-04c0-4439-9eb0-e012d2882afa` (2026-12-07)
- **Overall Verdict:**
  - **`v0.1` (Synthetic Oracle Suite):** **CONDITIONAL GO** — Add 3 mandatory nulls beyond the original `BRIEF.md` spec: (i) Variable-weight sub-motif mixture `dd` null (`M_mix2_varPi`, $\Delta\pi$ mirage), (ii) `BA` Berkson pre-selection collider null, and (iii) LC-MS/MS global-charge / GRAVY / Cysteine flyability dropout null.
  - **`v0.2` (Real-Data `DEV` Smoke):** **PIVOT / SHARPEN PRIMARY CONTRAST** — Demote raw `EL vs BA` `dd` to secondary/stress-test. Promote **matched-MS causal `dd`** (Sarkizova 2020 single-residue HLA swaps `HLA-B*44:02 vs B*44:05` + isogenic `WT vs ERAP1-KO / Tapasin-KO` immunopeptidomics) as **Arm A-Primary**, and elevate **uniform-library single-enzyme display/kinetics** (Shah lab $\text{X}_5\text{-Y-X}_5$ bacterial peptide display `Src/Abl/Lck/Zap70` + `qPISA` 2024 DPP4 $>40\text{k}$ peptides) as **Arm B-Primary**, while **hard-killing** low-$N$ cellular kinase perturbation MS cohorts ($N = 100\text{–}500$).

---

## 1. 2023–2026 Literature & Data Landscape Summary

1. **pMHC-I Sub-Motifs (`MixMHCpred 2.2/3.0`, `MixMHCp`, `MoDec`, `PMGen`):**
   - Gfeller & Bassani-Sternberg established that single HLA-I alleles bind multiple distinct additive sub-motifs/registers (`HLA-B*07:02`, `HLA-A*68:01`, `HLA-A*03:01`). Any unconditional pairwise coupling in `EL` is largely explained by $K$-component PWM mixtures unless it clears an explicit $M_{\text{mix}K}$ ($K=2,3$) barrier.
2. **Antigen Processing (`TAP`, `ERAP1`, `Tapasin`) & Public Datasets:**
   - ERAP1 allosterically couples C-terminal anchor to N-terminal trimming; Tapasin edits peptide stability with sharp allotype contrast (`HLA-B*44:02` tapasin-dependent vs. `HLA-B*44:05` tapasin-independent, single residue 116).
   - Mono-allelic B721.221 `EL` (Sarkizova 2020 / Abelin 2017, $N \approx 2{,}000\text{–}15{,}000+$ 9-mers/allele) and isogenic `Tapasin-KO` / `ERAP1-KO` cohorts (`PXD011766`, Bashirova 2020; $N \approx 3{,}400\text{–}5{,}500$/condition) avoid cross-platform/ascertainment confounding.
3. **Critical Confounders in Raw `EL vs BA` `dd`:**
   - **BA Berkson Pre-Selection Collider:** Historical IEDB `BA` peptides were pre-selected by PWM/NetMHC binding predictions. Conditioning on $\hat{S}_{\text{PWM}}(x) > \tau$ induces artificial negative P2–P9 coupling in `BA` that is absent in proteome-drawn `EL`.
   - **MS Detectability / Ionization / Cys Depletion:** LC-MS/MS depletes Cysteine (`C`) and extreme net-charge/GRAVY peptides, fabricating long-range pairwise negative charge correlations in `EL` absent in `BA`.
   - **BA Assay Heterogeneity & Right-Censoring** at $\ge 20{,}000\text{–}50{,}000\text{ nM}$.
4. **Arm B — Single-Enzyme Combinatorial Libraries:**
   - `Johnson et al. 2023` (*Nature*) and `Yaron-Barir et al. 2024` (*Nature*) used strictly order-1 PSPA screens.
   - `Li, Voleti, Lee, Gagoski & Shah 2023` (*eLife* 12:e82345) bacterial $\text{X}_5\text{-Y-X}_5$ display ($10^6\text{–}10^7$ uniform random sequences; Src, Abl, Lck, Zap70) and `qPISA 2024` (*Mol. Syst. Biol.*, DPP4 $>40\text{k}$ peptides) enable FWER-controlled order-2 cooperativity and matched-library `Kinase A vs Kinase B` `dd`.

---

## 2. Four Mandatory Pre-Exec Dimensions

- **(a) Relationship to WEFT:** Discrete $A=20$ uncollapsed-1D removal + $d=5$ biophysical bilinear (`VHSE`/physicochemical) $\oplus$ **1-df $\mathcal{B}^\perp$ SKAT** (`06_weft_protdd` / `05_weft_ribo`), paired with **`M_mixK` / `M_mixK_varPi` double barrier** (`11_weft_polbar` extension) and cluster-aware Westfall–Young wild bootstrap. Matched-MS and bacterial display use discriminative/conditional-binomial efficient-score `dd`; continuous/censored assays use cross-fitted Monotone-SIM + Neyman-orthogonal residualization (`04_weft_scalefree` / `06_weft_protdd`).
- **(b) Non-Audit White Space:** Strictly zero `NetMHCpan`/`MHCflurry`/`MixMHCpred`/`PMGen` residual auditing. Formal FWER-controlled test of within-register epistasis beyond `M_mixK` ($K=1..3$) and causal `dd` beyond `M_mixK_varPi` ($\Delta\pi$ sub-motif weight shifts), plus beyond-PSSM `X5-Y-X5` / `qPISA` cooperativity.
- **(c) `v0.1 -> v0.3` Path:** `v0.1` 7-panel synthetic oracle suite $\to$ `v0.2` SHA256-locked $\le 70\%$ identity + orthogroup-disjoint `DEV` matched-MS pMHC-I + secondary `EL vs BA` stress-test $\to$ `v0.2b/v0.3` Arm B `Shah X5-Y-X5` / `qPISA`.
- **(d) Brutal Fatal Flaws & Kill Gates:**
  1. `BA` Berkson collider + MS Cys/charge bias $\implies$ demote `EL vs BA` to secondary; kill `EL vs BA` if $>80\%$ vanishes under Cys masking + charge/GRAVY control.
  2. `M_mixK` / `M_mixK_varPi` mirage $\implies$ fast-kill Arm A if `dLL(WEFT - M_mixK) <= 0` ($K \le 3$) and `dd` collapses under `M_mixK_varPi`.
  3. Small-$L=9$ (36 pairs) Gate-4 bar: `VHSE ⊕ B^perp SKAT` vs regularized 361-df categorical.
  4. Arm B FACS/Michaelis–Menten saturation mirage $\implies$ require Monotone-SIM / link removal.
  5. Paralog clusters + low-$N$ cohorts $\implies$ $\le 70\%$ ID + orthogroup blocks; hard-kill if $N_{\text{eff}} < 1{,}000$.

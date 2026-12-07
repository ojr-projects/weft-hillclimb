# Track 16 — `WEFT-PepBind`: Anchored Peptide–Protein Recognition (`pMHC-I EL vs BA dd` & Beyond-PSSM Kinome/Protease Cooperativity)

- **Triage Status:** **`STARTER / PENDING TIER-2 PRE-EXEC EVALUATION`** *(Intake: [`IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`](../IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md). Per `AGENTS.md` §1, run a brief pre-exec evaluation check on 2024–2026 pMHC (`MixMHCpred`/sub-motif mixtures) & kinome (`Johnson 2023` / `Yaron-Barir 2024`) SOTA before running `v0.1`!)*
- **Strict Scope & Seal Discipline:**
  - **Strictly non-audit (`AGENTS.md` §2.1):** **ZERO `NetMHCpan`/`MHCflurry` black-box model-residual auditing.** Scope is strictly **biophysical specificity discovery and exact factorial `dd`**: (i) pMHC-I `EL vs BA` `dd` (isolating TAP/antigen-processing epistasis from MHC-groove epistasis) and HLA allele-vs-allele `dd`, and (ii) genuine beyond-additive (order-2) subsite cooperativity in single-kinase / single-protease peptide recognition. (Any `NetMHCpan`/`MHCflurry` residual auditing routes downstream to `weft-audit`.)
  - Zero CRISPR; zero nucleosome phasing.
  - Lock **homology-cluster-disjoint ($\le 70\%$ identity / orthogroup-disjoint)** `DEV` / `VAL_DEV` / `VAULT_FINAL` splits in `splits/SPLIT_PROTOCOL.md` BEFORE measuring any real signal (`v0.2+`).

---

## 1. Exact Relationship to WEFT & Non-Audit White Space

Extends WEFT's discrete $A=20$ uncollapsed-1D + $d=5$ biophysical bilinear primitive to **exact-anchor peptide recognition windows** where massive public data exists:
- **Exact zero-jitter anchors:**
  1. **Arm A — pMHC-I 9-mers** ($L = 9$, $\binom{9}{2} = 36$ groove-position pairs P1..P9; optionally MHC-II 15-mer cores + flanks) across $>500{,}000$ MS-eluted ligands (`EL`) and binding-affinity (`BA`) measurements in IEDB.
  2. **Arm B — Single-Kinase / Single-Protease Cleavage & Phosphorylation Windows** ($L = 12\text{–}16$ around phosphorylated `S/T/Y` or scissile bond `P1|P1'`), testing for genuine beyond-order-1 subsite cooperativity *strictly on single-enzyme datasets* (NEVER pooled multi-enzyme PhosphoSitePlus, which creates catastrophic mixture-of-motifs Simpson's paradox!).
- **Exact uncollapsed 1D removal + $d=5$ VHSE/Atchley bilinear + `SKAT` orthogonal check:**
  - Project out **exact uncollapsed 20-AA 1D main effects** ($38$ df, zero leakage) + monotone-link additive baseline (cross-pollinating with **`04_weft_scalefree`** and **`06_weft_protdd`**).
  - Test the $d=5$ biophysical bilinear block (charge, steric volume, hydrophobicity, polarity/H-bond, Proline/Glycine flexibility $\implies 25$ df vs. $361$ df), explicitly paired with an orthogonal residual `SKAT` / regularized 361-df check ($\mathcal{B}_j \oplus \mathcal{B}_j^\perp$ from `06_weft_protdd`) to guard against lock-and-key single-pair contacts missed by smooth bulk descriptors!
- **Why pMHC-I `EL vs BA` `dd` is the cleanest white-space hook:**
  - Single-allele `EL` vs. background is already heavily studied by `MixMHCpred` (which explicitly models **multiple binding registers / sub-motifs** — a critical confounder because a mixture of two 100%-additive sub-motifs fabricates massive pairwise coupling!).
  - Contrasting **MS-eluted ligands (`EL`) vs. in vitro binding affinity (`BA`)** (or `WT vs. Tapasin-KO` / `HLA-A*02:01 vs. HLA-B*07:02` `dd`) cancels shared proteome composition and tests whether **antigen processing / TAP / ERAP trimming** introduces distinct positional epistasis beyond MHC groove binding itself — *after* explicitly testing a **2-component additive sub-motif mixture null (`M_mix2`, borrowed directly from `11_weft_polbar`!)**.

---

## 2. Candidate Public Datasets (`[unverified pre-v0.1]`)

- **IEDB / NetMHCpan-4.1 / MixMHCpred public training benchmarks** ($>500\text{k}$ single-allele `EL` and `BA` 9-mers across $>100$ HLA alleles).
- **Single-kinase combinatorial peptide libraries / analog-sensitive kinase perturbation MS datasets** & **MEROPS / PICS** single-protease cleavage datasets (paired with **Johnson et al. 2023 *Nature*** order-1 kinome PSSMs as the strictly additive reference baseline).

---

## 3. Concrete `v0.1 → v0.3` Hillclimb Path

- **`v0.1` — Synthetic Groove-Mixture & Homology-Paralog Oracle Gate (`scripts/`):**
  - Simulate single-allele 9-mer datasets with: (i) **2-component additive binding-register / sub-motif mixture** (zero true within-register epistasis — the `MixMHCpred` / `11_weft_polbar` mixture mirage!), (ii) steep $\Delta G \to \text{IC}_{50}$ sigmoid saturation, (iii) paralog/repeat peptide clusters (5–20 near-identical peptides from one gene family), and (iv) planted steric-volume ($v_i v_j$) & electrostatic ($q_i q_j$) groove compensation + `EL vs BA` `dd` shift.
  - **Oracle-fail checks:** (a) Naive pairwise test MUST explode on the 2-component additive sub-motif mixture ($\text{FWER} \ge 0.90$); (b) unclustered peptide permutation MUST fail under paralog clusters; (c) naive linear test MUST fail under IC50 sigmoid saturation.
  - **Pass bar:** Homology-cluster block permutation + monotone-link removal + **explicit $K=2,3$ additive sub-motif mixture barrier (`dLL(WEFT - M_mixK) > 0`, borrowing `11_weft_polbar`'s exact double barrier!)** holds $\text{FWER} \le 0.05$ on all nulls while recovering planted biophysical interactions and `EL vs BA` `dd` shifts at $>80\%$ power.
- **`v0.2` — Real `IEDB` Single-Allele pMHC-I `DEV` Smoke (Homology-Cluster Locked Split):**
  - Lock $\le 70\%$-identity-clustered `DEV` / `VAL_DEV` / `VAULT_FINAL` splits on high-depth alleles (`HLA-A*02:01`, `HLA-B*07:02`, `HLA-A*01:01`, `HLA-B*27:05`).
  - Test (1) which P1..P9 pairwise interactions genuinely survive the `MixMHCpred`-style 2/3-component additive sub-motif mixture barrier, (2) exact `EL vs BA` `dd`, and (3) Gate-4 head-to-head: $d=5$ biophysical bilinear vs. regularized $361$-df categorical.
- **`v0.3` — Single-Enzyme Kinome / Protease Arm (Conditional on `v0.2`):**
  - Only if `v0.2` clears cleanly: test single-kinase perturbation / synthetic combinatorial kinase libraries against Johnson-2023 additive PSSMs + `M_mix2` barrier.

---

## 4. Brutal Fatal Flaws to Stress-Test Before Execution

1. **Sub-motif / multiple-register mixture mirage (`MixMHCpred` trap):** Many HLA alleles bind peptides in 2 distinct sub-motifs (e.g., two alternate anchor conformations). A mixture of two purely additive PWMs creates huge pairwise coupling across every pair of positions! **Mandatory double barrier** against `M_mix2`/`M_mix3` additive mixtures (directly adapting `11_weft_polbar`'s proven `T11-S1` double-barrier idiom).
2. **Small $L=9$ ($\binom{9}{2}=36$ pairs) & Lock-and-Key Blind Spot:** On 9-mers, $36$ pairs is small enough that a regularized $20 \times 20$ (`SKAT`/ridge) test is already very fast — Gate 4 MUST prove whether $d=5$ biophysical compression actually beats regularized $361$-df categorical in power/interpretability, or whether lock-and-key residue-specific contacts dominate.
3. **Single-enzyme kinome/protease sample size & pooled-catalog trap:** Pooling all PhosphoSitePlus sites across 500 kinases is strictly forbidden (500-component mixture!); meanwhile, single-kinase MS perturbation cohorts often have only $N = 100\text{–}500$ direct substrates (may fail `CP0` power floor — check `MDE_80%` strictly before pursuing Arm B!).

---

## 5. Seeded `weft-hillclimb` Methods & Anti-Mirage Hooks (Read-Only / Snapshot First!)

- **Biophysical Harmonic $\oplus$ 1-df $\mathcal{B}^\perp$ SKAT Split (`workspaces/06_weft_protdd/scripts/protdd_v01_gate.py`, `workspaces/05_weft_ribo/scripts/ribo_v02_harmonic_skat_gate.py`):** Resolves Fatal Flaw #2 cleanly — pair the $d=5$ VHSE bilinear block with `06`/`05`'s exact **1-df $\mathcal{B}^\perp$ SKAT** on the orthogonal complement so smooth bulk contacts *and* lock-and-key single-residue pairs are both tested without paying $361$ df.
- **Asymmetric-Scale `EL vs BA` `dd` (`workspaces/06_weft_protdd/scripts/protdd_v02_gate3_stepdown.py`, `workspaces/05_weft_ribo/scripts/ribo_v01_gate.py`):** `EL` (binary MS-elution) and `BA` (continuous IC50 with assay floor/ceiling censoring) live on completely different link/censoring scales! Use `06_weft_protdd`'s **Matched-Fisher EIV-Huber `Latent-IF dd`** (continuous `BA` vs. `EL`) and/or `05_weft_ribo`'s **exact conditional-binomial `dd`** (when contrasting binary `EL` vs. binary-thresholded `BA` counts) alongside `04_weft_scalefree`'s AIPW LD-balancing.
- **Identifiable `M_mix2` Double Barrier (`workspaces/tier2_lab/11_weft_polbar/scripts/`, `T11-S1`):** Directly adopt `11_weft_polbar`'s audited double barrier (`dLL(WEFT - M_add) > 0` AND `dLL(WEFT - M_mix2) > 0`, with synthetic `M_mix2` oracle-fail) to certify that HLA groove or `EL vs BA` couplings are genuine epistasis rather than 2-register `MixMHCpred` sub-motif mixtures.

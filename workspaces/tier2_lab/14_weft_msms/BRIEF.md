# Track 14 — `WEFT-MSMS`: Cleavage-Anchored Synthetic Peptide MS/MS Fragmentation Physics & HCD/CID/ETD `dd`

- **Triage Status:** **`STARTER / PENDING TIER-2 PRE-EXEC EVALUATION`** *(Intake: [`IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`](../IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md). Per `AGENTS.md` §1, run a brief pre-exec evaluation check on 2024–2026 MS/MS fragmentation physics literature & ProteomeTools parquet/MGF access before running `v0.1`!)*
- **Strict Scope & Seal Discipline:**
  - **Strictly non-audit (`AGENTS.md` §2.1):** **ZERO `Prosit`/`MS2PIP`/`AlphaPeptDeep` model-residual auditing.** Scope is strictly **direct discovery of non-local gas-phase fragmentation epistasis (Mobile Proton Model) and exact same-peptide HCD vs. CID vs. ETD / charge-state `dd` interaction maps**. (Any deep-proteomics model auditing routes downstream to `weft-audit`.)
  - Zero CRISPR; zero nucleosome phasing.
  - Lock **unique-peptide-disjoint** `DEV` / `VAL_DEV` / `VAULT_FINAL` splits in `splits/SPLIT_PROTOCOL.md` BEFORE measuring any real `ProteomeTools` signal (`v0.2+`).

---

## 1. Exact Relationship to WEFT & Non-Audit White Space

This is the cleanest discrete $A=20$ protein realization of Bilinear Projection WEFT — solving the two fatal traps that killed DMS and MSA protein tracks:
- **Zero phylogeny / zero homology confounding:** **ProteomeTools** (Zolg et al. 2017, *Nat Methods*) contains $>330{,}000$ **synthetic** tryptic and HLA/non-tryptic peptides measured across $>10^6$ HCD, CID, and ETD spectra!
- **Exact 1-bond physical anchor (zero jitter):** Every fragment ion ($b_k / y_{n-k}$) anchors directly on the **cleaved backbone amide bond $0$** between residue $-1$ and $+1$, giving an exact window $i \in \{-7, \dots, -1, +1, \dots, +7\}$ ($L = 14$, $\binom{14}{2} = 91$ pairs).
- **Exact uncollapsed 1D removal + $d=5$ biophysical bilinear compression:**
  - Step 1: Project out **exact uncollapsed 20-AA 1D main effects** at $i$ and $j$ ($38$ df, **zero main-effect leakage** — completely strips canonical 1D Proline/Aspartic/Basic cleavage rules).
  - Step 2: Test the **$d = 5$ gas-phase biophysical bilinear block** $z_i z_j^\top$ ($25$ df vs. $361$ df full categorical — $>14\times$ df collapse!): **(1) gas-phase proton affinity / basicity, (2) acidity / negative charge, (3) steric volume, (4) Proline rigidity / cyclization indicator, (5) hydrophobicity / helicity**.
  - Explicitly benchmark against regularized full $20 \times 20$ (`SKAT`/ridge, cross-pollinating directly with **`06_weft_protdd`**'s orthogonal split $\mathcal{B}_j \oplus \mathcal{B}_j^\perp$!) to catch any lock-and-key single-residue pair outside the 5D basis.
- **Exact paired factorial `dd`:** Because `ProteomeTools` fragments the **exact same synthetic peptides** under **HCD vs. CID vs. ETD** and across **precursor charge $2+$ vs. $3+$**, taking paired continuous differences $\Delta y = y_{\text{HCD}} - y_{\text{CID}}$ (or $y_{3+} - y_{2+}$) cancels shared peptide ionization/composition identically and isolates pure fragmentation-mechanism epistasis (e.g., mobile-proton vs. radical-driven ETD cleavage)!
- **Incumbent check (Gate 4):** Classical physical-chemistry studies (Paizs & Suhai 2005) examine small hand-picked peptide sets; deep predictors (`Prosit`, `AlphaPeptDeep`, `MS2PIP`) are black boxes that do not output FWER-calibrated position-pair biophysical maps or exact fragmentation-mode `dd` contact tensors. Must beat (a) an uncollapsed 1D additive + monotone-link baseline and (b) compare directly against a 30-line regularized $20 \times 20$ pairwise ridge/ANOVA baseline.

---

## 2. Candidate Public Datasets (`[unverified pre-v0.1]`)

- **ProteomeTools** (PRIDE / MassIVE: synthetic tryptic + HLA/non-tryptic peptides, HCD/CID/ETD multi-collision-energy spectral libraries, $>330\text{k}$ synthetic peptides).
- **MassIVE-KB** ($>2\text{M}$ unique peptides — optional external validation after homology deduplication).

---

## 3. Concrete `v0.1 → v0.3` Hillclimb Path

- **`v0.1` — Synthetic Mobile-Proton + Censoring & Bond-Clustering Oracle Gate (`scripts/`):**
  - Simulate tryptic peptides with: (i) multiple cleavage bonds per peptide sharing total-ion-current normalization, (ii) C-terminal `K/R` truncation bias (distance to C-term correlated with residue composition), (iii) 30% below-noise zero-intensity floor censoring (known phantom-epistasis trap!), (iv) steep monotone dynamic-range saturation, and (v) planted mobile-proton pairwise coupling (`R/K/H` proton sequestration at $i$ modulating `D/E/P` cleavage at $j$).
  - **Oracle-fail checks:** (a) Bond-level (non-peptide-blocked) permutation MUST fail; (b) ignoring distance-to-C-term stratification MUST fail; (c) naive OLS on floor-censored peaks under pure 1D additive truth MUST create fake negative epistasis!
  - **Pass bar:** `(peptide_length × bond_index_from_C_term × charge)`-stratified, **peptide-ID-block** permuted, floor-quarantined/Tobit + monotone-link-controlled bilinear WEFT holds $\text{FWER} \le 0.05$ across all nulls and recovers planted non-local mobile-proton pairs with $>3\times$ power gain over unregularized $361$-df $20\times 20$ ANOVA at moderate $N$.
- **`v0.2` — Real `ProteomeTools` `DEV` Smoke (Peptide-Disjoint Locked Split):**
  - Download a compact charge-$2+$ / $3+$ HCD+CID subset ($N \approx 50\text{k}$ unique synthetic peptides); lock `DEV` / `VAL_DEV` / `VAULT_FINAL`.
  - Positive control: Recover non-local mobile-proton (`R/K/H × D/E/P`) and oxazolone $b$-ion cooperativity at $\text{FWER} \ll 0.01$ strictly beyond uncollapsed 20-AA 1D + monotone link + peptide-composition controls.
  - Same-peptide `dd`: Run paired `HCD vs. CID` and `charge 2+ vs. 3+` interaction `dd` maps; check Gate 4 against regularized $361$-df pairwise regression.
- **`v0.3` — Mechanism Expansion (`ETD` & Non-Tryptic HLA):**
  - Extend `dd` to `ETD vs. HCD` (radical-driven vs. mobile-proton mechanisms) and non-tryptic synthetic HLA peptides (removing C-terminal `K/R` bias completely!).

---

## 4. Brutal Fatal Flaws to Stress-Test Before Execution

1. **Zero-intensity peak floor censoring:** Missing/below-noise fragments create massive fake negative epistasis under pure additive models (exact mathematical twin of MIC censoring in `weft-epidemiology` and floor censoring in `06_weft_protdd`). Must use explicit censoring quarantine / Tobit scores or binary-detection + conditional-positive two-part decomposition!
2. **Multiple bonds per peptide & total-ion-current (TIC) denominator:** Relative intensities sum to 1 across bonds of the same spectrum, inducing negative correlation across adjacent bonds and shared flanking residues. Must test BOTH one-random-bond-per-peptide AND full-peptide-block permutation with log-ratio (`log(I_yk / I_ref)`) outcomes!
3. **Does a simple `b/y` distance-to-basic-residue scalar already explain >90% of mobile-proton epistasis?** Explicitly benchmark against a 1-line scalar covariate ("number of `R/K/H` on N-term vs. C-term side of bond 0") in Gate 4 — WEFT must find genuine **position-specific** $(i, j)$ biophysical couplings beyond global N- vs. C-side proton count!

---

## 5. Seeded `weft-hillclimb` Methods & Anti-Mirage Hooks (Read-Only / Snapshot First!)

- **Biophysical Harmonic $\oplus$ 1-df $\mathcal{B}^\perp$ SKAT Split (`workspaces/06_weft_protdd/scripts/protdd_v01_gate.py`, `workspaces/05_weft_ribo/scripts/ribo_v02_harmonic_skat_gate.py`):** Pair the $d=5$ gas-phase biophysical bilinear block directly with `06`/`05`'s audited **1-df $\mathcal{B}^\perp$ SKAT variance-component score test** on the orthogonal complement so any discrete residue-pair chemistry (`P-D`, `H-E`, `C-C`) outside the 5D basis is captured with zero blind spot and zero 361-df dilution.
- **Asymmetric-Floor `dd` (`workspaces/06_weft_protdd/scripts/protdd_v02_gate3_stepdown.py`, `sim_utils.py`):** Because `HCD`, `CID`, and `ETD` have dramatically different zero-intensity censoring floors and dynamic ranges, use `06_weft_protdd`'s audited **division-free Matched-Fisher EIV-Huber `Latent-IF dd`** + Neyman-orthogonal sequential SIM (instead of naive $\Delta y = y_{\text{HCD}} - y_{\text{ETD}}$) to prevent asymmetric-floor phantom `dd`.
- **Conditional-Binomial Binary Detection `dd` (`workspaces/05_weft_ribo/scripts/ribo_v01_gate.py`) & Scale-Free LD-Balancing (`workspaces/04_weft_scalefree/scripts/scalefree_engine.py`):** For the binary ion-detection part of a two-part decomposition (`detected in HCD | detected in HCD+CID`), `05_weft_ribo`'s conditional-binomial fixed-effects `dd` cancels arbitrary peptide ionization/abundance bias algebraically on the logit link; use `04_weft_scalefree`'s AIPW LD-balancing if tryptic sequence bias creates correlated flanks.

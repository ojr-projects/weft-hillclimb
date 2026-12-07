# Tier-2 Intake: 5 Starter Tracks — QEC Syndromes & Bilinear-Projection WEFT (2026-12-07)

- **Status:** `STARTER / PENDING TIER-2 PRE-EXEC EVALUATION` (Filed at O.J.R.'s request into `workspaces/tier2_lab/` as Tracks `12`–`16`).
- **Governance Compliance (`AGENTS.md` §§1–2):**
  - **Strictly Non-Audit (`AGENTS.md` §2.1):** All 5 starter tracks are scoped **strictly to direct physical, biophysical, or signal-level higher-order interaction discovery and exact factorial `dd` contrasts**. Every black-box ML residual-auditing angle surfaced during brainstorming (auditing `AlphaQubit`/`PyMatching`, deep ECG `1D-ResNet`, `Prosit`/`MS2PIP`, `GraphCast`/IFS, `NetMHCpan`/`MHCflurry`) is **explicitly excluded from `weft-hillclimb`** and routed downstream to `weft-audit` if ever pursued.
  - **Zero CRISPR & Zero Nucleosome Phasing overlap.**
  - **Pre-Exec Gate (`AGENTS.md` §1):** Before running code on any track below, the Tier-2 lab agent should verify (via a fresh independent evaluation subagent if not already audited against live local data availability) (a) exact relationship to WEFT, (b) non-audit white space vs. 2024–2026 SOTA, (c) `v0.1 -> v0.3` hillclimb path, and (d) brutal fatal flaws.
  - **Held-Out Vault Seal (`AGENTS.md` §2.6):** Synthetic/toy `v0.1` gates need no vault splits; before measuring any real-data signal (`v0.2+`), lock a SHA256-hashed `DEV` / `VAL_DEV` / `VAULT_FINAL` split inside `<track>/splits/SPLIT_PROTOCOL.md` with first-line parser exclusion guards.

---

## 1. Core Mathematical Extension Shared by Tracks `13`–`16` (Bilinear Projection WEFT)

Whereas **`12_weft_qec`** runs directly on frozen **`WEFT v1.0.0`**'s native $A \in \{2, 3, 4\}$ discrete IPF kernel, Tracks **`13`–`16`** generalize WEFT's continuous Hoeffding/ANOVA dual to larger alphabets ($A = 20$) and physically low-rank continuous fields ($D_{\text{phys}} = d \in \{3\dots 5\}$) via a **$d \times d$ Bilinear Projection Primitive**:

1. **Avoid Blind High-$D$ PCA:** Compressing opaque high-$D$ vectors ($D = 64\text{–}4096 \to d = 5$) via unsupervised PCA fails twice — it blinds the test to low-variance rare states *and* leaves a huge unprojected orthogonal subspace $u_\perp(x_i)$ whose 1D main effects leak into $z_i z_j^\top$ whenever positions $(i,j)$ are correlated.
2. **Two Clean Regimes:**
   - **Physically low-rank continuous ($D_{\text{phys}} = d \in \{3..5\}$, Tracks `13`, `15`):** Exact domain basis (3D Dower cardiac dipole; 4–5D Navier–Stokes atmospheric primitive state) $\implies$ zero PCA blind spot and near-zero orthogonal leakage.
   - **Discrete $A=20$ with exact uncollapsed 1D removal (Tracks `14`, `16`):** Project out **exact uncollapsed 20-level 1D main effects** at $i$ and $j$ ($38$ df, zero main-effect leakage), then compress the sparse $361$-df pairwise table into a $d \times d$ ($d = 5 \implies 25$ df) **domain-native biophysical bilinear block** $z_i z_j^\top$.
3. **Four Mandatory Pre-Pass-0 Invariants (Shared Across Tracks `13`–`16`):**
   - Exact nonlinear 1D main-effect removal (uncollapsed 20-AA for discrete; full-$d$ splines **including $z_{i,a}^2$ variance terms** for continuous).
   - Global-nonlinearity quarantine (additive + monotone-link baseline residualization, cross-pollinating with **`04_weft_scalefree`**, plus **trace / symmetric / antisymmetric** bilinear decompositions that monotone link distortion cannot fabricate).
   - **HC2/HC3 sandwich Wald** + **block/cluster-aware stratified Westfall–Young max-$T$** (patient / peptide / synoptic-week / orthogroup blocks).
   - Mandatory **naive-permutation toggle-off oracle** proving FWER explodes when stratification or block-permutation is disabled, plus **Gate-4 head-to-head** against a 30-line baseline.

---

## 2. Starter Track Roster (`12`–`16`)

| Track ID | Name | Primitive | Anchor & Window | Alphabet / Rank | Non-Audit Scientific Target | Pre-Screen Score | Brief |
|---|---|---|---|---|---|---:|---|
| **`12_weft_qec`** | **`WEFT-QEC`** | Native `weft v1.0` $2 \times A^k$ IPF ($k=2,3$) | Spacetime stabilizer lattice ($L \approx 20\text{–}50$) | $A=2$ binary or $A=3\text{–}4$ w/ leakage | Hardware vs. calibrated `Stim` DEM excess pure 3-way crosstalk & multi-round leakage cascades (non-decoder!) | **7.8 / 10** | [`12_weft_qec/BRIEF.md`](12_weft_qec/BRIEF.md) |
| **`13_weft_ecg`** | **`WEFT-ECG`** | Bilinear $3 \times 3$ / $5 \times 5$ Dipole WEFT | R-peak / P–QRS–T phase ($L = 32\text{–}50$) | $12 \to d = 3\text{–}5$ (Dower 3D VCG dipole) | Model-free 3D dipole interaction maps (QRS–T trace, loop chirality $\vec{p}_i \times \vec{p}_j$, LBBB discordance) & clinical `dd` | **8.5 / 10** | [`13_weft_ecg/BRIEF.md`](13_weft_ecg/BRIEF.md) |
| **`14_weft_msms`** | **`WEFT-MSMS`** | Uncollapsed-1D + $d=5$ Biophysical Bilinear | Cleaved peptide amide bond ($L = 14$, `[-7..+7]`) | $A=20 \to d=5$ gas-phase chemistry | Mobile Proton non-local fragmentation physics on **synthetic `ProteomeTools`** peptides & same-peptide HCD vs. CID vs. ETD `dd` | **8.4 / 10** | [`14_weft_msms/BRIEF.md`](14_weft_msms/BRIEF.md) |
| **`15_weft_atmo`** | **`WEFT-Atmo`** | Bilinear $4 \times 4$ / $5 \times 5$ Primitive WEFT | Atmospheric pressure levels ($L = 20\text{–}37$) | $D = d = 4\text{–}5$ $(T, q, u, v, \omega)$ | Model-free vertical-column convective & baroclinic invariants (helicity $u_i v_j - v_i u_j$, instability) & regime `dd` (`IGRA v2` / `ERA5`) | **7.9 / 10** | [`15_weft_atmo/BRIEF.md`](15_weft_atmo/BRIEF.md) |
| **`16_weft_pepbind`** | **`WEFT-PepBind`** | Uncollapsed-1D + $d=5$ Biophysical Bilinear | pMHC-I 9-mer / Phospho-site / Scissile bond ($L = 9\text{–}20$) | $A=20 \to d=5$ VHSE/Atchley | pMHC-I `EL vs BA` `dd` (TAP processing vs. groove binding) & beyond-additive kinome/protease subsite cooperativity | **7.8 / 10** | [`16_weft_pepbind/BRIEF.md`](16_weft_pepbind/BRIEF.md) |

*(Note: Scores reflect non-audit discovery/dd value after stripping out ML residual-auditing components, which slightly lowers `13`, `14`, `15`, `16` relative to combined audit+discovery scores while preserving their core physical white space.)*

---

## 3. Explicit Graveyard from This Ideation Pass (Do Not Revive Without New Math)

Documented here so future Tier-2 sessions never re-tread dead ends:
- **QEC Decoder Failure Auditing (`PyMatching`/`AlphaQubit` residuals):** Logical errors are rare ($0.1\text{–}1\%$) chip-spanning chains with tiny per-motif Fisher weight $W$; failed shots can be inspected directly. Also out-of-scope (audit).
- **LLM Token/Layer Interpretability (`3.0 / 10`):** Variable-length token misalignment; $D=4096 \to d=5$ unprojected orthogonal main-effect leakage; dominated by white-box causal Path Patching / EAP.
- **Spatial Omics Radial Shells (`3.5 / 10`):** Cell-level overlap destroys independence (valid patient-block $N_{\text{patients}} = 15\text{–}100$ is dead on power); isotropic ring averaging destroys contact angle.
- **Standard `ProteinGym` DMS & Unsupervised Protein / `3Di` MSAs (`3.8 / 10`):** $>95\%$ of ProteinGym is single-mutant ($n_{11}=0$); multi-mutant DMS is dominated by global $\Delta G$ nonlinearity (`MoCHI`/`MAVE-NN`, already targeted specifically via dual-trait `dd` in Track `06_weft_protdd`); unsupervised MSAs lose to global Potts/DCA (`EVcouplings`/`plmDCA`) on transitive chains.
- **Scalp EEG / MEG / Neuropixels Trials (`4.2 / 10`):** Spatial PCs don't align across heads, $N_{\text{trials}}$/$N_{\text{subjects}}$ cannot power $\binom{40}{2}$ pairs, ERP latency jitter fabricates fake couplings, and `FieldTrip`/`MNE` cluster max-$T$ + CFC saturate the niche.
- **Seismic P/S Waveforms (`7.3/10`, P-pick phase jitter) & LOB Microstructure (`6.9/10`, brutal HFT incumbents + `FI-2010` 10-day trap):** Parked below the top-4 cutoff; do not promote ahead of `12`–`16`.

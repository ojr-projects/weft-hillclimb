# Tier-2 Lab Unified Priority Queue (`PRIORITY_QUEUE_2026-12-07.md`)

> **Generated:** 2026-12-07 | **Sources:** [`IDEATION_INTAKE_2026-12-05_FABLE.md`](IDEATION_INTAKE_2026-12-05_FABLE.md), [`IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`](IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md), [`IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md`](IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md).
> **Note on Scout C:** Intentionally skipped per O.J.R. (2026-12-07) due to safety-flagging risk on combination/mixture terminology.

---

## 1. Currently Active / Confirmatory Tracks (Do Not Duplicate)

| Track | Current Status | Notes |
|---|---|---|
| **`11_weft_polbar`** | `CONFIRMATORY — AWAITING AUDIT (AUDIT 2)` | `VAL_DEV` replication GO (`H1a` 7/7, `H1b` 3/4, `H1c` 5/5, `H2` 4/4, `H4` 5/5; `H3` withdrawn); `VAULT_FINAL` sealed pending `T11-S22`–`T11-S25`. |
| **`12_weft_qec`** | `ACTIVE (Sibling Chat — v0.2/v0.3)` | Passed `v0.1` 6-gate synthetic oracle (`b9b1e3f`); currently probing real Google Willow 105Q `DEV`. See §2 Note #4 on loopy-lattice marginalization. |
| **`16_weft_pepbind`** | `ACTIVE (Sibling Chat — v0.2)` | Passed `v0.1` 7-panel synthetic oracle (`2a42ef8`); currently running real `DEV` smoke (`Sarkizova` / `PXD046825` / `PXD042089`). |
| **`17_weft_mirages` (`P1`)** | `PARKED / FROZEN (v0.1b — Standing Suite + G7b)` | Passed 7-generator + `XJ4` gate (`9165e1ba`), formalized **Theorem G7b** (`gradient_wedge_guard.py`, `ad6c577e`), archived into `docs/CROSS_FEED_NOTES.md` §3 & `docs/DEV_INSIGHTS.md` §9; **registered resume path**: 5–6p arXiv `stat.ME`/Zenodo note post-major-papers (`THEOREM_G7B_GRADIENT_WEDGE.md` §4). |

---

## 2. Meta Decisions & Cross-Track Engineering Fixes

1. **`P1` (+ `XJ4`) → `17_weft_mirages` (`PARKED / FROZEN at v0.1b`):** Built and verified all 7 higher-order mirage generators (G1–G7) + O-information (`XJ4`), formalized novel **Theorem G7b** (`gradient_wedge_guard.py`), and archived into `docs/CROSS_FEED_NOTES.md` §3 & `docs/DEV_INSIGHTS.md` §9 as `weft-hillclimb`'s standing $k \ge 3$ anti-mirage stress-test suite. **Registered resume path (`THEOREM_G7B_GRADIENT_WEDGE.md` §4):** return after major papers to ship a short 5–6p arXiv `stat.ME`/Zenodo methods note on Theorem G7b.
2. **`P2` (Generalised Symmetry Module) → `DEFERRED (Just-in-Time)`:** Do not build an upfront monolithic `weft-core` symmetry framework. Bank `IDEATION_INTAKE_2026-12-07_CROSS_DOMAIN.md` §2.3's `df`-check suite and Scout G's forbidden-sector / mirror-flip negative-control idiom; extract a shared Python helper only once $\ge 2$ surviving tracks share the exact same nontrivial block (e.g., `SO(3)` + gradient-wedge + mirror oracle shared between `13_weft_ecg` and `15_weft_atmo`).
3. **Gradient-Wedge Antisymmetric Leakage (§3.1) → `FIXED IN BRIEFS`:** Corrected the false invariance claim in [`IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`](IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md), [`13_weft_ecg/BRIEF.md`](13_weft_ecg/BRIEF.md), and [`15_weft_atmo/BRIEF.md`](15_weft_atmo/BRIEF.md). Added rotating-gradient steep-sigmoid oracle-fail (d) and mandatory 1-df $\operatorname{span}(\nabla \hat f_i \nabla \hat f_j^\top)$ projection alongside SIM/logistic-GAM residualization.
4. **Loopy-Lattice Marginalization (§3.2) → `FLAG FOR 12_weft_qec`:** `Hardware vs. Stim DEM` cancels loopy-lattice marginalization only when the `Stim` DEM matches hardware pairwise $p_{ij}$. Unmodeled pairwise excess on a loopy stabilizer lattice leaks into marginal order-3 excess unless checked against Markov-blanket homogeneity or an empirically refit pairwise DEM.

---

## 3. Unified Ranked Prioritization Queue (MIGRATED TO `~/code/Multicollis-maximalis`)

> [!IMPORTANT]
> **MIGRATED (2026-12-08) — DO NOT EXECUTE HERE:** Every `UNRUN` (`v0.0`) track and unstarted §3 backlog item below (Ranks 1–15, `META-1`, and `PARK` `F06` / `F07` / `08_weft_spacer`) has been migrated to `~/code/Multicollis-maximalis` (see [`MIGRATED_BACKLOG_TO_MULTICOLLIS.md`](MIGRATED_BACKLOG_TO_MULTICOLLIS.md)). Active/parked `weft-hillclimb` tracks (`11_weft_polbar`, `12_weft_qec`, `16_weft_pepbind`, `17_weft_mirages`) remain here.

Historical queue table (preserved read-only as migration record):

All candidates below are `UNRUN` (`v0.0`) unless noted. Every track requires a pre-exec SOTA/data check (`AGENTS.md` §1), an adversarial `v0.1` oracle-fail gate, and a SHA256-locked `DEV / VAL_DEV / VAULT_FINAL` split before measuring real data (`v0.2+`).

| Priority | Track / ID | Source | Core Primitive & Target | Resource Cost (Disk / CPU / Wrangling) | Key Risk / Gate Bar |
|---:|---|---|---|---|---|
| **META-1** | **`17_weft_mirages` (`P1` + `XJ4`)** | Swarm (`P1`) | **7-Generator Higher-Order Mirage Lab** + O-information takedown + **Theorem G7b** | **Ultra-Low** (synthetic Python) | **`PARKED / FROZEN (v0.1b)`** — standing suite + knowledge banks; **resume post-major-papers** as 5–6p arXiv `stat.ME`/Zenodo note (`THEOREM_G7B_GRADIENT_WEDGE.md` §4) |
| **1** | **`XD1` → `XD2`** | Swarm (`#1`) | **`WEFT-DEL`:** `KinDEL` (81M compounds, DDR1/MAPK14 + bead control + SPR) cond-binomial synthon synergy & **selectivity triple-diff** | **Moderate** (large parquet streaming, ~80% code reuse from `05`/`06`) | Shared-synthon block $N_{\text{eff}}$; differential partial-product truncation |
| **2** | **`XJ2` (+ `XJ4`)** | Swarm (`#3`) | **`WEFT-Hypergraph`:** Pure 3-body coalitions (`congress-bills`, `DBLP`) via size-stratified $2^3$ IPF + `01_weft_skeleton` | **Ultra-Low** (few MBs, minutes of CPU) | Stratification may absorb all triads (still a publishable negative!) |
| **3** | **[`13_weft_ecg`](13_weft_ecg/BRIEF.md)** | Existing (`8.5`) | **Bilinear 3D Dower VCG Dipole** $(t_i,t_j)$ maps & clinical `dd` (`PTB-XL` $\to$ `CODE-15%`) *(gradient-wedge fixed)* | **Moderate → High** (2–3 GB WFDB + R-peak/phase alignment) | RR-compression, 12-lead non-dipolar leakage, beating 1D-GAM + scalar QRS–T angle |
| **4** | **`XA1` (+ `XA3`)** | Swarm (`#4`) | **`WEFT-JSDM-Falsifier`:** Exact $\theta_{123}$ vs. HMSC probit-implied $\theta_{123}$ (`SNAPSHOT USA` / `BBS`) + effort-`dd` thinning | **Low–Moderate** (Dryad CSVs + probit parametric bootstrap) | Unmeasured habitat colliders; behavioural co-detection |
| **5** | **[`14_weft_msms`](14_weft_msms/BRIEF.md)** | Existing (`8.4`) | **Cleavage-Anchored `ProteomeTools`** ($A=20$ uncollapsed 1D + $d=5$ + SKAT) & same-peptide HCD/CID/ETD `dd` | **High** (multi-GB spectral libraries + `b/y` extraction) | Zero-intensity floor censoring; beating 1-line N/C-side `R/K/H` count scalar |
| **6** | **[`15_weft_atmo`](15_weft_atmo/BRIEF.md)** | Existing (`7.9`) | **Bilinear Primitive $(T,q,u,v,\omega)$** pressure-level couplings (`IGRA v2` + `SPC`) *(gradient-wedge fixed)* | **Moderate** (1–2 GB radiosondes + AGL interp + SPC match) | Synoptic $K_{\text{eff}}$ thinning; `CAPE`/`SRH` incumbent saturation |
| **7** | **`XD3`** | Swarm (`#10`) | **Reaction HTE $k=3$ Factorial** (Doyle 4,608-well / ORD) + cond-binomial product/byproduct `dd` | **Ultra-Low** (MBs, 1-day gate; warm-up for `XD1`) | Plate/run-day aliasing; few distinct factor levels |
| **8** | **`XF1`** | Swarm (`#7`) | **$C_8$ Lamb Weather-Type Chirality** (`T_cond(odd\|even)` on 56k daily UK types since 1871) | **Ultra-Low** (`< 1 MB`, 1-day kill-or-gem) | Continuous VAR(1) discretized to 8 sectors may explain all chirality |
| **9** | **`XH1` (+ `XH2`)** | Swarm (`#6`) | **`WEFT-PV3`:** FAERS pure 3-drug term via negative-control-event `dd` + inert-3rd-drug null panel | **Moderate–High** (FAERS deduplication & drug normalization) | Sparsity; MGPS/EXCESS2 crowding; event-specific notoriety |
| **10** | **`XJ1`** | Swarm (`T2`) | **Scottish STV Ranked Ballots** ($S_n/S_{n-k}$ structural-zero IPF, 5.4M ballots, 2017$\to$2022 $\Delta\text{LL}$) | **Low** (clean public ballot files) | Donkey-vote alphabetical bias; moderate scientific upside (`6`) |
| **11** | **`XG1`** | Swarm (`#9`) | **Substorm IMF Lag Bilinear Map** + $SO(3)$ dipole-tilt parity (`OMNI` + `SuperMAG`) | **Low–Moderate** (time-series CSVs) | Response-defined onset anchor collider; $\pm 10$ min lag jitter |
| **12** | **`XB4`** | Swarm (`T2`) | **Heusler Complete-Factorial Möbius** (`OQMD`/`AFLOW` non-monotone `VEC` single-index null) | **Low–Moderate** (tabular DFT energies) | Must stay strictly non-audit (no GNN auditing); crowded by Miedema |
| **13** | **`XE1`** | Swarm (`#8`) | **Sperm-Whale Coda Combinatoriality** (4-way IPF + AR(1)-drift discretisation oracle) | **Ultra-Low** (8.7k codas, if public) | Tiny $N_{\text{eff}} \approx 10$ social units; single-paper rebuttal scope |
| **14** | **`XF2`** | Swarm (`T2`) | **FORCE 2020 Well-Log Facies** (lumpability-corrected embedded-chain Markov order) | **Low** (118 wells on Zenodo) | Interpreter-prior bias; moderate upside (`6`) |
| **15** | **`XI1`** | Swarm (`#5`) | **D-Wave Annealer Gauge-`dd`** 3-body hardware test (+ ancilla-gadget positive control) | **Moderate** (requires D-Wave Leap account & live QPU calls) | External QPU friction; conceptually overlaps running `12_weft_qec` |
| **PARK** | `F06`, `F07`, `08_weft_spacer`, `F02`/`F03`, `F09` | Prior Intakes | Held Fable items (`RNA triples`, `Ettenger ribosomes`, blocked `famfoot`, `chr18 A>C` side-check) & deferred `08` | Varies | Keep parked behind Ranks 1–9 |

---

## 4. Straight-Up Drops Graveyard (32 Cross-Domain IDs Killed on Sight)

Do not spend cycles on these without a fundamentally new mathematical primitive or dataset:

| Kill Reason | Dropped IDs (Count) | Fatal Flaw / Kill Rationale |
|---|---|---|
| **Already killed by scouts / lead** | `XG5`, `XB3`, `XF6`, `XJ5`, `XD4`, `XE4` *(6)* | Zero power on ~150 GWTC-4 binaries (`XG5`); unfixable APT thinning (`XB3`); circular soil nomenclature (`XF6`); Aitchison zero-collapse (`XJ5`); binary-only BELKA disables cond-binomial `dd` (`XD4`); tiny-$N$ duplicate-seal Linear A/Indus (`XE4`). |
| **Scope violation / border overlap (`AGENTS.md` §2.1)** | `XB1`, `XI2` *(2)* | `XB1` real-data headline audits an ML interatomic potential (route to `weft-audit`); `XI2` borders active `12_weft_qec` with lower upside (reuse its E3 readout-deconvolution note in `12`/`17` only). |
| **No public data / credential wall / dead on power** | `XI4`, `XH4`, `XA2`, `XE2`, `XD5`, `XD6`, `XG2`, `XG3`, `XI3` *(9)* | No public Fermi-Hubbard data (`XI4`); MIMIC-IV forbids cloud LLMs + $s \approx 1$ Berkson (`XH4`); ticks $\mathbb{E}[n_{111}] \approx 1.3$ (`XA2`); canary/finch $N_{\text{eff}} = 3\text{–}4$ birds (`XE2`); tiny $N$ on glycans/odours/shocks/ELMs/Rydberg (`XD5`, `XD6`, `XG2`, `XG3`, `XI3`). |
| **Kill-lineage / unfixable confounding / political hazard** | `XH5`, `XH3`, `XA4`, `XA5`, `XF3`, `XG4`, `XJ3` *(7)* | `XH5` repeats `weft-epidemiology` clonal/MIC kill lineage; VAERS high political hazard + stimulated-reporting bias (`XH3`); PBDB taphonomic colliders (`XA4`); `corHMM` owns 3-trait bird evolution (`XA5`); Mindat collector Berkson + non-equilibrium localities (`XF3`); APOGEE $T_{\text{eff}}/\log g$ systematics (`XG4`); baboon headings $N_{\text{eff}} \sim 1\%$ + unchecked novelty (`XJ3`, keep 6-df $\sum m=0$ note). |
| **Low upside / textbook / ML-benchmark saturated** | `XB2`, `XB5`, `XE3`, `XE5`, `XF4`, `XF5`, `XI5`, `XI6` *(8)* | `XB2` unverified 3D-AET coords + severe misclassification/strain (`P=0.15`); 1970s NMR tacticity undefined $N_{\text{eff}}$ (`XB5`); folk music / Tang poetry / crystal space groups / rivers all low scientific upside (`XE3`, `XE5`, `XF4`, `XF5`); Bosch & WM-811K are saturated Kaggle ML benchmarks (`XI5`, `XI6`). |

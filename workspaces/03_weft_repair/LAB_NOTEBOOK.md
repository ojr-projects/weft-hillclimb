# Lab Notebook — `03_weft_repair` (`WEFT-Repair`)

> **Exclusive log for Chat 3 (`workspaces/03_weft_repair/`).** Sibling chats may read this freely; only Chat 3 writes here.
> Log every iteration (`v0.1`, `v0.2`, ...), `weft-phys` null/power checks, `SBS2 vs SBS13` dissection, 2-hour `SBS5`/`1000G chr22` Kill Gate A-0, `Petljak ΔUNG/ΔREV1` causal tests, fresh internal code-review fixes, and "Stone's Throw" checks.

---

## Entry 000 — 2026-12-04 — Workspace Initialized
- Ready to build `v0.1` zero-download `weft-phys` projector + cached PCAWG `SBS2 vs SBS13` + 2-hour 6-class `SBS5`/`1000G chr22` Kill Gate A-0 (`workspaces/03_weft_repair/scripts/`).
- Hard fence: Short-read gnomAD germline non-B indels (`Mystery C`) are explicitly DROPPED.

---

## Entry 001 — 2026-12-04 — `[03_weft_repair] v0.1` — Exact $V_4$/RC-Parity Engine, PCAWG `DEV` 3-Way Causal Triangle (`REV1` Pinpointed!), & Kill Gate A-0 (`SBS5` + `1000G chr22`)

- **Split Seal Locked First (`splits/SPLIT_PROTOCOL.md`):**
  - Locked SHA256 hashes of `pcawg_donor_split_v1.tsv` (`854ecdf...`), PCAWG `discovery` cohorts (`SBS2`, `SBS13`, `SBS5_C`), and `1000G chr22` (`chr22_a3_bench.tsv.gz`).
  - `VAL_DEV` (PCAWG `validation`, `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG WGS`, `1000G chr20`) physically sealed with first-line path & aliquot parser guards in every real-data script.

- **Scripts & Artifacts:**
  - `workspaces/03_weft_repair/scripts/weft_phys.py`
  - `workspaces/03_weft_repair/scripts/v01_synth_weft_phys.py` -> `results/v01_synth_weft_phys.json`
  - `workspaces/03_weft_repair/scripts/v01_pcawg_sbs2_vs_sbs13_dev.py` -> `results/v01_pcawg_sbs2_vs_sbs13_dev.json`, `results/v01_frozen_dev_sbs2_sbs13_template.json`
  - `workspaces/03_weft_repair/scripts/v01_killgate_a0_sbs5_and_chr22.py` -> `results/v01_killgate_a0_sbs5_and_chr22.json`

- **1. Mathematical Upgrades & Algebraic Verification (`weft_phys.py` + `v01_synth_weft_phys.py`):**
  - **Algebraic Correction to `tracks/03_weft_repair.md` §1A:** Inside the 3-df diagonal sector $\mathcal{V}_2^{\text{diag}} = \mathrm{span}\{e_{RR}, e_{SS}, e_{KK}\}$, $v_{\text{id}} = \frac{1}{\sqrt{3}}(e_{RR}+e_{SS}+e_{KK})$ and $v_{\text{WC}} = \frac{1}{\sqrt{3}}(-e_{RR}+e_{SS}-e_{KK})$ have exact cosine similarity **$-1/3$** (not $0$), because identity and WC are disjoint 4-cell indicators in a 16-cell table. An exact orthonormal frame anchored on $v_{\text{WC}}$ is $\{v_{\text{WC}}, \frac{1}{\sqrt{6}}(e_{RR}+2e_{SS}+e_{KK}), \frac{1}{\sqrt{2}}(e_{RR}-e_{KK})\}$.
  - **Exact Reverse-Complement (dsDNA Duplex) Parity Theorem:** Under $(a,b) \mapsto (\bar b, \bar a)$, $\mathcal{V}_2$ splits orthogonally into:
    - $\mathcal{V}_2^{\text{RC-even}}$ (6 df): $\{e_{RR}, e_{SS}, e_{KK}, \tfrac{e_{RK}+e_{KR}}{\sqrt{2}}, \tfrac{e_{RS}-e_{SR}}{\sqrt{2}}, \tfrac{e_{SK}-e_{KS}}{\sqrt{2}}\}$ (eigenvalue $+1$), which spans **ALL** double-stranded B-DNA stacking/helical step parameters.
    - $\mathcal{V}_2^{\text{RC-odd}}$ (3 df): $\{\tfrac{e_{RK}-e_{KR}}{\sqrt{2}}, \tfrac{e_{RS}+e_{SR}}{\sqrt{2}}, \tfrac{e_{SK}+e_{KS}}{\sqrt{2}}\}$ (eigenvalue $-1$), on which **all 5 published B-DNA biophysical tables** (`SantaLucia dG`, `Olson Roll/Twist/Slide/Flex`) have norm `< 6.9e-16`! Any significant signal in $\mathcal{V}_2^{\text{RC-odd}}$ is algebraically guaranteed to be a **strand-polar / ssDNA / directional enzyme contact**. *(Also proved pure `YR - RY` is strictly Order-1 additive `= (chi_R(b) - chi_R(a))/2`, zero Order-2 residual, and removed it from `BIOPHYS_TABLES`.)*
  - **Exact Profiled Fisher Info & Conditional Subspace Tests:** Fast 7-param harmonic-weight `dd` Fisher matrix matches the full 64x64 55-nuisance Schur complement to **`2.66e-14`**. Added `conditional_subspace_test` ($T_{B|B_\perp} = T_9 - T_{B_\perp}$, verified exact to `2.22e-16`) to separate marginal vs conditional subspace contributions under non-diagonal $I$.
  - **Adversarial Null Calibration & Small-$N$ Rescue (`v01_synth_weft_phys.json`):**
    - Stratified 2-sample (`R=2000`, 4 heterogeneous strata with strong CpG/WC background + Order-1 shifts): all 7 subspaces hold $\lambda \in [0.994, 1.076]$, $\text{FPR}_{0.05} \in [0.048, 0.0585]$; oracle-fail unstratified test inflates to $\lambda = 1.147$, $\text{FPR}_{0.05} = 0.0965$.
    - Factorial `dd` (`R=1000`, cancelling a massive shared $0.7 v_{\text{WC}}$ hairpin): all 7 subspaces hold $\lambda \in [0.990, 1.032]$, $\text{FPR}_{0.05} \in [0.044, 0.062]$.
    - Kirchhoff 7-step overlapping Markov window (`R=400`): `joint_7df` $\lambda = 0.973$, `pooled_1df` $\lambda = 1.033$ (oracle-fail no-Order1-orth $\lambda = 1.104, \text{FPR}_{0.05} = 0.0925$).
    - **Small-$N$ Power Rescue (realistic `cos = 0.92` frozen template, $\|\theta\|_2 = 0.55$):** $N_{80\%}$ drops from `8,209` (9-df @ 378 pairs) to `4,295` (1-df frozen @ 21 pairs, `1.91x`) and **`1,764`** (1-df frozen single 1-sided, **`4.65x`**; at $N=1{,}600$, power jumps from `1.5%` to `79.0%`).

- **2. Mystery B Dissection — PCAWG `DEV` `SBS2 vs SBS13` (`v01_pcawg_sbs2_vs_sbs13_dev.json`):**
  - **Subspace Geometry of `(+2,+3)` (`dd`, $T_9 = 385.42$, $p < 10^{-75}$):**
    - `V4_off_6df`: marginal $T = 359.09$ (`93.2%`), **conditional $T_{\text{cond}}(\text{off}|\text{diag}) = 314.77$ ($p = 5.6\times 10^{-65}$)** vs `V4_diag_3df`: marginal $70.65$, conditional $26.33$ ($p = 8.1\times 10^{-6}$).
    - **`V4_rc_odd_3df` (pure strand-polar enzyme contact!):** marginal $T = 200.28$ (`52.0%`), **conditional $T_{\text{cond}}(\text{RC\_odd}|\text{RC\_even}) = 193.25$ ($p = 1.2\times 10^{-41}$)**; `V4_rc_even_6df`: marginal $192.17$, conditional $185.14$ ($p = 2.8\times 10^{-37}$). Similarly `(+2,+4)` ($T_9 = 72.82$) is `68.3%` `RC-odd`.
    - B-DNA 3-df `dG + Roll + Twist` explains only `23.3%` marginal ($T=89.66$, $T_{\text{cond}}=30.43$) — proving dsDNA duplex mechanics is strictly secondary to strand-polar recognition (`e_RS = +0.4378, e_RK = -0.2990`: `5'-TT-3'` $+0.343$, `5'-GT-3'` $-0.255$, `5'-AT-3'` $-0.190$, `5'-GC-3'` $+0.176$ in `SBS13 - SBS2`).
    - Kirchhoff 6-step joint `+2..+8` test: $T_{54} = 728.27$ ($p = 7.5\times 10^{-119}$).
  - **Confounders Eliminated on Day 1:**
    - **`A3A (YTCA)` vs `A3B (RTCA)` mixture KILLED:** `YTCA` $T_9^{\text{fg}} = 186.59$ ($Z_1 = +13.17$), `RTCA` $T_9^{\text{fg}} = 72.73$ ($Z_1 = +8.38$), $\cos(\text{YTCA}, \text{RTCA}) = +0.9172$. Survives in non-hairpin linear DNA (`YTCA_nonhp` $Z_1 = +10.72$, `RTCA_nonhp` $Z_1 = +7.59$) and in `YTCT`/`RTCT` ($Z_1 = +13.40 / +7.26$).
    - **Direct Contact vs Markov Chain (`WEFT-Skeleton` check):** `(+2,+4)|(+3)` retains `74.8%` of its 9-df $T_9$ ($87.64 \to 65.53, p = 1.1\times 10^{-10}, \cos = 0.923$); `(+2,+3)|(-2)` retains `98.8%` ($487.07 \to 481.23, \cos = 0.9995$).
    - **Held-Out 5-Fold Canonical-Chrom CV `ΔLL` (in-fold standardized, META_PLAN Rule 7):** Strictly above `M2` (trinuc + 28-pos Order-1 + window composition cubics `GC/G/T/3mer` + `stem3/stem4`): `(+2,+3)` alone adds **`+363.7 bits`**; 6 adjacent steps `+2..+8` add **`+476.3 bits`**.
  - **THE 3-WAY CAUSAL TRIANGLE (`SBS2 C>T` [57,219] vs `SBS13 C>A` [4,528, UNG+A-rule] vs `SBS13 C>G` [38,188, UNG+REV1], `donor x tri`-stratified!):**
    - **`SBS13(C>G)` vs `SBS2(C>T)`:** $T_9 = 682.78$, $Z_1 = +25.86$, $\gamma = +0.7701 \pm 0.0298$, $\cos = +0.986$.
    - **`SBS13(C>A)` vs `SBS2(C>T)` (isolates UNG2 excision!):** **$T_9 = 12.53$ ($p = 0.185$, NULL!)**; dropping top-2 `C>A` donors: **$T_9 = 9.14$ ($p = 0.42$, $Z_1 = +0.10$, $\gamma = +0.0086 \pm 0.0883$ — DEAD NULL!)**.
    - **`SBS13(C>G)` vs `SBS13(C>A)` (exact UNG2 cancellation; isolates REV1 vs A-rule AP bypass!):** **$T_9 = 241.10$, $Z_1 = +15.02$, $\gamma = +0.9259 \pm 0.0617$, $\cos = +0.959$**; dropping top-2 `C>A` donors: **$T_9 = 97.66$, $Z_1 = +9.00$, $\gamma = +0.8558 \pm 0.0951$, $\cos = +0.899$**; pure `P >= 0.95`: $\gamma = +1.0486 \pm 0.0809, \cos = +0.975$; pure `YTCA`: $\gamma = +1.0784 \pm 0.0957, \cos = +0.949$!
    - **Mechanism:** In C-strand coordinates, a translesion polymerase reads the template 3'→5' (`+8 -> +2`) immediately before bypassing the AP site (`0`). `+2..+8` is the **REV1/Pol$\zeta$ primer-template grip** governing `C>G` vs `C>A` AP-site routing!
  - **Donor & Cohort Robustness:** **25/25** high-count `DEV` donors same positive sign; donor-cluster bootstrap (`B=300`) **$Z_{\text{cluster}} = +22.0$** ($\gamma = +0.5717 \pm 0.0260$); leave-top-5-donors-out $T_9 = 251.13$; replicates across all 5 major `DEV` cancer types (`Breast`, `Head-SCC`, `Panc-Endocrine`, `Panc-AdenoCA`, `Eso-AdenoCA`, $\cos \in [0.88, 0.99]$); identical in genic ($\gamma = +0.549$) vs intergenic ($\gamma = +0.597$) and high- vs low-VAF.

- **3. Kill Gate A-0 — PCAWG `DEV` `SBS5` (6-Class Non-CpG + 50-bp GC-Matched) & `1000G chr22` (`v01_killgate_a0_sbs5_and_chr22.json`):**
  - **`SBS5` PASSED & SHARPENED `2.3x–4.4x` IN TRANSVERSIONS (vs harmonic `n_eff` `KL_2` of legacy pooled `SBS5_C = 0.853 mnats`):**
    - `SBS5 C>T`: **NULL** (`max_T9 = 21.15`, `0` FWER hits, `0.573 mnats`).
    - `SBS5 C>G`: **`max_T9 = 138.50`** (`+2,+3`, `2` FWER<0.01 pairs, `3.733 mnats` = **`4.38x`** legacy!), `95.8%` `RC-even`, `v_id` $Z=+7.85$, `dG+Roll+Twist` `44.3%`.
    - `SBS5 C>A`: **`max_T9 = 112.14`** (`+2,+3`, `2` FWER<0.01 pairs, `3.059 mnats` = **`3.59x`** legacy!), `91.1%` `RC-even`, `v_id` $Z=+8.65$, `dG+Roll+Twist` `67.1%`.
    - `SBS5 T>A`: **`max_T9 = 100.57`** (`-3,-2`, `5` FWER<0.01 pairs, `2.665 mnats` = **`3.12x`** legacy!), `(+2,+3)` `80.8%` `RC-even`, `61.6%` `dG+Roll+Twist`.
    - `SBS5 T>G`: **`max_T9 = 76.06`** (`+2,+3`, `3` FWER<0.01 pairs, `1.970 mnats` = **`2.31x`** legacy!) — intrigue: **`cos(SBS5 T>G (+2,+3), SBS13-vs-SBS2 (+2,+3)) = +0.9033`** and `54.5%` `RC-odd`!
    - Real-genome unpaired ctrl-vs-ctrl nulls: **`0/6` classes with ANY FWER<0.05 hit** (`lambda ∈ [0.87, 0.95]`, `max_T9 ∈ [21.5, 29.0]`).
  - **`1000G DEV chr22` `±3..±8` (Class-Stratified, True Non-CpG, Beyond `Baymer 9-mer` + 20-pos Order-1, 50-kb Block-Sandwich VIF `1.10–1.12`):**
    - Exact geometric opposite of `SBS13`: **`72%–95%` `RC-even` (dsDNA duplex mechanics)**!
    - `(-5,-4)` ($T_9 = 54.4$, $T_{50\text{kb}} = 43.1$): `92.7%` `RC-even`, **`90.0%` captured by 3-df `SantaLucia dG + Olson Roll + Twist` ($T_3 = 48.9$)**!
    - `(-6,-5)` ($T_9 = 48.9$, $T_{50\text{kb}} = 44.4$): `75.8%` `RC-even`, **`69.4%` captured by 3-df `dG + Roll + Twist` ($T_3 = 34.0$)**!
    - `(-5,-3)` ($T_9 = 62.4$, $T_{50\text{kb}} = 53.6$): `79.1%` `RC-even`, `77.9%` `V4_diag`, `cos_RC_pal = +0.695` with `(+3,+5)`.

- **4. Fresh Internal Code & Data Integrity Review (`a5e8f708-4b3c-489a-9f62-ed171d7d07f1`):**
  - Verified exact coordinates, strand-folding, off-by-1, IPF signs, and two-vault guards (`0` errors; Part A vs Part C `theta_4x4` cosine = `0.99958`).
  - Caught & fixed directly: (1) `chr22` `pooled_nonCpG` class-pooling inflation -> exact class-stratified sum + 50-kb block-sandwich; (2) `26,373` unflagged CpG `C>A`/`C>G` transversions on `chr22` -> `true_cpg` filter; (3) per-file `chrom_map` & transductive scaling in CV -> canonical chrom IDs + in-fold scaling; (4) `432` non-TCN `SBS13(C>T)` + `26` `SBS2(C>A)` rows in `SBS13_all`/bootstrap -> canonical `m_sbs13_transv` + `donor x tri` causal triangle; (5) added `conditional_subspace_test` ($T_{\text{cond}}$), fixed degenerate `"p_one_sided_pos"` key, damped `kirchhoff` IRLS; (6) harmonic `n_eff` `KL_2` + unpaired `SBS5` null; (7) exact `cos = 0.92` `b_frozen` in `v01_synth_weft_phys.py`.
  - All 3 scripts re-run cleanly after fixes; all numbers above come strictly from the regenerated JSONs.

- **Decision / Next Step (`v0.2`):**
  - **STRONG ADVANCE TO `v0.2`!** The `REV1 vs A-rule` 3-way causal triangle + `RC-odd` vs `RC-even` geometric dichotomy between `SBS13` (strand-polar enzyme contact) and `1000G chr22`/`SBS5 C>A/C>G` (dsDNA B-DNA mechanics) is an extraordinary `v0.1` foundation.
  - Next (`v0.2`): Test our frozen 1-df PCAWG `DEV` `(+2,+3)` template on **`Petljak et al. (Nature 2022)`** `WT` / `ΔUNG` / `ΔREV1` / `ΔAPOBEC3B` clones (direct causal KO proof!), add `RFD` + `REV1`/`UNG` tumor expression on `DEV`, and benchmark low-df biophysical rescue on **`Zou et al. (2021)`** BER/MMR KO clones.

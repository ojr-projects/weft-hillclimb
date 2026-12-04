# Lab Notebook — `03_weft_repair` (`WEFT-Repair`)

> **Exclusive log for Chat 3 (`workspaces/03_weft_repair/`).** Sibling chats may read this freely; only Chat 3 writes here.
> Log every iteration (`v0.1`, `v0.2`, ...), `weft-phys` null/power checks, `SBS2 vs SBS13` dissection, 2-hour `SBS5`/`1000G chr22` Kill Gate A-0, `Petljak ΔUNG/ΔREV1` causal tests, fresh internal code-review fixes, and "Stone's Throw" checks.

---

## Entry 000 — 2026-12-04 — Workspace Initialized
- Ready to build `v0.1` zero-download `weft-phys` projector + cached PCAWG `SBS2 vs SBS13` + 2-hour 6-class `SBS5`/`1000G chr22` Kill Gate A-0 (`workspaces/03_weft_repair/scripts/`).
- Hard fence: Short-read gnomAD germline non-B indels (`Mystery C`) are explicitly DROPPED.

---

## Entry 001 — 2026-12-04 — `[03_weft_repair] v0.1` — Exact $V_4$/RC-Parity Engine, PCAWG `DEV` 3-Way Causal Triangle, & Kill Gate A-0 (`SBS5` + `1000G chr22`)

> **[HISTORICAL LOG — PARTIALLY SUPERSEDED BY ENTRY 004 (`AUDIT 1`, Pass 2–3)]:** Superseded phrases below include `"REV1/Polζ primer-template grip"` (`T03-S11`), `"DEAD NULL"` -> `"not positive"` (`T03-S6`), `"algebraically guaranteed"` / `"spans ALL B-DNA"` (`T03-S9`), `"4.65×"` unfactored (`T03-S18`), and unclustered `T9`/in-sample `Z_1df` labels (`T03-S6`/`S7`). See Entry 004 and `STATUS.md` for current verified claims.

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

---

## Entry 002 — 2026-12-04 — `[03_weft_repair] v0.2` — Zero-Peeking Causal KO Validation (`Petljak 2022`), Small-$N$ KO Rescue (`Zou 2021`), & PCAWG `DEV` `RFD` Polarity

> **[HISTORICAL LOG — PARTIALLY SUPERSEDED BY ENTRY 004 (`AUDIT 1`, Pass 2–3)]:** Superseded claims & pre-rerun numbers below include `"UNG2 is causally necessary and sufficient"` (`T03-S11`), `"REV1_KO ... 23.8% ... preserve the full (+2,+3) shift"` (`T03-S15`/`S17`), `"dead null"` (`T03-S6`), `"6× / 6.0×"` rescue (`T03-S13`), `"0/11"` `ATP2B4` (`T03-S14`), `"confirms universal polarity"` (`T03-S10`), and pre-rerun `128,761`/`193` counts (`T03-S15`). See Entry 004 and `STATUS.md` for current verified claims.

- **Zero-Peeking & Vault Seal Discipline:**
  - All `Petljak 2022` and `Zou 2021` tests used **exclusively** 1-df templates frozen from PCAWG `discovery` (`DEV`) prior to touching KO data.
  - `VAL_DEV` (PCAWG `validation`, `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG WGS`, `1000G chr20`) remained 100% sealed (verified by independent reviewer `932b6602`, including Xena pre-filtering `dev_samples` before `fetch`).

- **Scripts & Artifacts:**
  - `workspaces/03_weft_repair/scripts/v02_petljak_causal_ko.py` -> `results/v02_petljak_causal_ko.json`
  - `workspaces/03_weft_repair/scripts/v02_zou2021_lowdf_rescue.py` -> `results/v02_zou2021_lowdf_rescue.json`
  - `workspaces/03_weft_repair/scripts/v02_pcawg_dev_rfd_and_expr.py` -> `results/v02_pcawg_dev_rfd_and_expr.json`

- **1. `Petljak et al. (Nature 2022)` Causal KO & Gain-of-Function Validation (`128,761` de novo SNVs across `193` non-red daughter clones, `100.0%` `hg19` Ref match, deduplicated per cell line):**
  - **6/6 frozen PCAWG `DEV` `+2..+7` templates replicate** in REV1-intact clones (`WT + A3B_KO + SMUG_KO`, `90` clones):
    - `(+2,+3)`: $T_9 = 262.37$, $Z_1 = +15.79$, $\gamma = +0.846 \pm 0.054$, $\cos = +0.965$ (within-clone bootstrap $Z_{\text{clone}} = +14.12$).
    - `(+6,+7)`: $Z_1 = +6.93$, $\cos = +0.931$; `(+2,+4)`: $Z_1 = +6.42$, $\cos = +0.891$; `(+4,+5)`: $Z_1 = +3.64$; `(+3,+4)`: $Z_1 = +3.54$; `(+5,+6)`: $Z_1 = +3.35$.
    - `WT` alone (`48` clones): `clone x tri` $Z_1 = +6.41$ ($\gamma = +0.724 \pm 0.113$, $\cos = +0.806$, $Z_{\text{clone}} = +7.62$); replicates in 4/4 UNG-proficient cell lines (`BT-474` $Z = +10.56$, `MDA-MB-453` $Z = +11.62$, `HT-1376` $Z = +3.60$ [9-df blind], `JSC-1` $Z = +3.18$ [9-df blind]).
  - **Pure endogenous `APOBEC3A` (`A3B_KO`) replicates the exact 3-way triangle:**
    - `C>G vs C>T`: $T_9 = 164.94, Z_1 = +12.50, \gamma = +0.819 \pm 0.066, \cos = +0.967$.
    - `C>G vs C>A`: $T_9 = 48.02, Z_1 = +5.52, \gamma = +0.709 \pm 0.129, \cos = +0.653$.
    - `C>A vs C>T`: **dead null** ($Z_1 = +0.35, \gamma = +0.042 \pm 0.121$).
  - **Symmetric Loss-of-Function (`UNG2_KO`) + Gain-of-Function (`UNG-GFP`) Causal Routing Proof:**
    - **`UNG2_KO` (`96.6%` `C>T`):** `UNG2_KO` total `TCN` vs isogenic `WT+A3B_KO C>T`-only gives **$Z_1 = +3.85$ ($p = 5.9\times 10^{-5}$, $\gamma = +0.216 \pm 0.056$, $\cos = +0.621$, cross-arm clone bootstrap $Z_{\text{clone}} = +3.11$)** — 9-df WEFT is blind (`T9 = 30.15`), while `UNG2_KO` total vs `WT+A3B_KO` pooled is cleanly **null** ($Z_1 = -1.15, Z_{\text{clone}} = -0.99$)! Identical in `BT-474 UNG2_KO vs SMUG_KO C>T` ($Z_1 = +3.80, Z_{\text{clone}} = +3.86$) vs `SMUG_KO` pooled ($Z_1 = +0.45$, null), and positive in both `BT-474` ($Z = +3.22$) and `MDA-MB-453` ($Z = +2.06$) individually.
    - **`UNG-GFP` gain-of-function in naturally UNG-deficient `BC-1`:** Restoring `UNG-GFP` turns on `C>G vs C>T` ($Z_1 = +2.37, p = 0.0089$) and `C>G vs C>A` ($Z_1 = +2.49, p = 0.0064$) AND **reciprocally depletes `C>T`** (`UNG-GFP C>T vs WT C>T`: $Z_1 = -2.07, \gamma = -0.308 \pm 0.149$).
    - **`SMUG_KO` specificity control:** Intact `C>G vs C>T` ($Z_1 = +7.76, \gamma = +1.282 \pm 0.165, \cos = +0.881$).
  - **Key Mechanistic Revision from `REV1_KO`:** `REV1_KO` clones in both `BT-474` and `MDA-MB-453` retain `23.8%` `C>G` (`488` dedup SNVs) and preserve the full `(+2,+3)` `C>G vs C>T` shift ($Z_1 = +3.72, p = 1.0\times 10^{-4}, \gamma = +0.836 \pm 0.225, \cos = +0.726$; `BT-474` $Z = +2.40$, `MDA-MB-453` $Z = +2.19$; `dd vs WT` $Z = +0.09, p = 0.54$). Moreover, non-`TCN` (`VCN`) `C>G vs C>T` in `Petljak` clones also shows a positive projection ($Z_1 = +2.83, \cos = +0.608$). Thus **`UNG2` is causally necessary and sufficient** to route deaminated `TCN` into the `+2..+8` `C>G` bypass switch, whereas **`REV1` alone is NOT strictly required** — pointing to a shared AP-site `C>G` bypass/extension polymerase grip (`Polζ`/`REV3L`/`POLD3` or redundant TLS polymerases) downstream of `UNG2`.

- **2. `Zou et al. (Nature Cancer 2021)` Small-$N$ KO Rescue Benchmark (`20,980` repeat-masked SNVs, `100.0%` `hg19` match, 3:1 50-bp GC+tri controls):**
  - Across `35` pan-cancer `DEV` (`SBS18`, `MMR_MSI_C`, `MMR_MSI_T`) template pairs on `N = 512–3,176` KO clones:
    - 9-df whole-window WEFT (`189`-pair FWER): **`2 / 35` hits** (94% blind).
    - Zero-peeking 1-df frozen PCAWG `DEV` projector: **`12 / 35` hits (`10` rescued — `6.0×` more discoveries!)**: `OGG1` (`N=606`: `(+2,+3)` $Z=+3.51, p_{\text{perm}}=2.0\times 10^{-3}$; `(-3,-2)` $Z=+3.06$), `MSH6_T` (`N=1,904`: 4/5 pairs), `MSH6_C` (`N=3,176`: `(-3,-2)` $Z=+2.46$), `MLH1_T` (`N=676`: `(+2,+5)` $Z=+3.98, \cos=+0.88$), `PMS2_T` (`N=1,169`: 3/5 pairs), `EXO1_T` (`N=512`: `(+2,+4)` $Z=+2.51, \cos=+0.79$).
  - Exact within-stratum permutations (`B=500`) confirm textbook `N(0,1)` calibration (`perm_null_sd_Z ∈ [0.94, 1.04]`).
  - `ATP2B4` control: **`0 / 11` false positives** on `MMR_MSI` (`0/6`) and non-`C>A` `SBS18` (`0/5`), while its `72.5%` `C>A` subset genuinely recovers ambient-O2 iPSC culture `SBS18` at $N=305$ (`(+2,+3)` $Z=+3.83, p_{\text{perm}}=2.0\times 10^{-3}$).

- **3. PCAWG `DEV` OK-Seq `RFD` Leading vs. Lagging + Xena Expression (`99,935` canonical `DEV` APOBEC SNVs):**
  - Empirical lagging-strand enrichment verified (`1.489×` lagging/leading at `HeLa |RFD| >= 0.25`).
  - `(+2,+3)` replicates **identically on both lagging (`Z1 = +17.06, gamma = +0.742 ± 0.044, cos = +0.951, RC_odd = 59.3%`) and leading (`Z1 = +11.82, gamma = +0.645 ± 0.055, cos = +0.982, RC_odd = 53.8%`) templates** (lag-vs-lead `dd`: `HeLa` $Z = +1.43, p = 0.154$; `HeLa+GM` masked consensus $Z = +0.98, p = 0.326$; `C>G vs C>A` lagging $\gamma = +0.915$ vs leading $\gamma = +1.085$). Rules out lagging-strand-only Okazaki processing and confirms universal `3'->5'` template-strand bypass polarity!
  - PCAWG `DEV` Xena RNA-seq covers only `n = 11` APOBEC donors (severely underpowered, 5/11 donors missing one class; all $p > 0.05$, reported honestly as inconclusive).

- **4. Fresh Internal Code & Data Integrity Review (`932b6602-9150-4210-9fc0-fc7efce8cf37`):**
  - Caught & fixed 3 P1 bugs directly: (1) `Petljak` `parse_table_s1` sample-swap overwrite (`JSC-1_B.22` restored to `WT` 48/48 clones); (2) `GM06990_RFD.bw` `-2.0` missing-data sentinel (`8.8%` of genome) masked to `NaN`; (3) sparse-table IPF convergence (`max_iter=400, tol=1e-9`) & `rcond=1e-3` in `weft_phys.py` (dropping sparse $n\approx 40$ `T9` blowups from `57/300` to `0/300`, `ATP2B4_T` `null_fp005: 18 -> 0`).
  - Added sibling-clone dedup, exact `within_clone`/`cross_arm` clone bootstraps (`Petljak`), exact within-stratum hypergeometric permutations + `C>A` vs `C>T+C>G` subtype split (`Zou`). All scripts re-run cleanly.

- **Decision / Stone's Throw Pause:**
  - `v0.2` has cleared every major biological and statistical gate (`Petljak` LOF+GOF causal proof, `Zou` `6×` small-$N$ rescue, `RFD` template polarity, `SBS5` + `chr22` `RC-even` vs `RC-odd` geometric dichotomy). Ready for either a brief Stone's Throw check on `DEV` or immediate freeze & self-submission of **`docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_1.md`** to Claude Fable for **`AUDIT 1`** (prior to touching `VAL_DEV`!).

---

## Entry 003 — 2026-12-04 — `[03_weft_repair] v0.2b` — Stone's Throw Generalization Exploration & Initial Freeze for `AUDIT 1`

> **[HISTORICAL LOG — SUPERSEDED BY ENTRY 004 (`AUDIT 1`, Pass 2–3)]:** The `"Universal Human Pyr>G Law"` framing (`T03-S3`), `"exact-0.0-APOBEC"` wording & `D=765/694` specimen-vs-donor labels (`T03-S7`), marginal `Z_odd` (`T03-S4`), and ad-hoc Pass-1 cluster/sandwich numbers (`T03-S2`) below are **SUPERSEDED** by Entry 004 (`v02b` overhaul with committed `donor × tri`, conditional `Z_odd|RC_even6` & `Z_odd|all8`, donor-cluster & 50-kb sandwich SEs, and complete contrast families). See Entry 004 and `STATUS.md` for current verified claims.

- **Hypothesis Tested (Stone's Throw Pause):** Prompted by `Petljak REV1_KO` retaining `23.8%` `C>G` with intact `(+2,+3)` ($\gamma = +0.84$) and `Petljak VCN C>G vs C>T` ($Z = +2.83$), tested whether our frozen PCAWG `DEV` `SBS13-vs-SBS2` `(+2,+3)` strand-polar motif (`b_full` split into orthogonal `b_rc_odd` and `b_rc_even`) generalizes across non-APOBEC somatic `C>G`, shared nascent-dCMP-insertion `T>G` (`Pyr>G`), and human germline `1000G DEV chr22`.
- **Script & Artifact:** `workspaces/03_weft_repair/scripts/v02b_dev_cg_generalization.py` -> `results/v02b_dev_cg_generalization.json` (`N = 5,096,474` unique non-CpG non-repeat PCAWG `DEV` SNVs + `1000G DEV chr22` true non-CpG SNVs).
- **Headline Generalization Findings (all exact-0.0-APOBEC / exact-0.0-SBS17 donors verified by reviewer `1d792053`):**
  - **Zero-APOBEC PCAWG `DEV` `VCN` `C>G vs C>T` (`D = 765` donors, `820k vs 97k`):** $T_9 = 356.4$, $Z_{\text{full}} = +16.35$ (donor-clust `+11.71`, $\cos = +0.83$), `Z_odd | RC_even_6df = +5.82` (donor-clust `+5.62`). Replicates in pure `SBS5 VCN` ($Z_{\text{full}} = +12.29$) and `SBS40 VCN` ($Z_{\text{full}} = +4.75$).
  - **Zero-APOBEC, Zero-SBS17 PCAWG `DEV` `T>G` (`D = 694` donors):**
    - `T>G vs T>A` (`337k vs 177k`): $T_9 = 220.9$, $Z_{\text{full}} = +9.76$ (donor-clust `+4.39`), **`Z_odd | RC_even_6df = +12.06` (donor-clust `+6.52`, `Z_even = +2.10` — dominated by pure `RC-odd`!)**; pure `SBS5 T>G vs T>A` $Z_{\text{odd}} = +4.47$; pure `SBS40 T>G vs T>A` $Z_{\text{odd}} = +4.83$.
    - `T>G vs T>C` (`573k vs 177k`): $T_9 = 456.7$, $Z_{\text{full}} = +17.35$ (donor-clust `+9.64`, $\cos = +0.76$), `Z_odd | RC_even_6df = +6.00` (donor-clust `+4.27`). Including `SBS17b` amplifies this to $Z_{\text{full}} = +42.66, Z_{\text{odd}|\text{even}} = +34.20, \cos = +0.90$!
  - **Human Germline `1000G DEV chr22` (`751–752` 50-kb blocks):**
    - `VCN C>G vs C>T` (`89k vs 28k`): $T_9 = 138.8$, $Z_{\text{full}} = +9.46$ (50-kb sand `+8.75`, $\cos = +0.82$), **`Z_odd | RC_even_6df = +5.98` (50-kb sand `+5.87`)**.
    - `ALL T>G vs T>C` (`84k vs 25k`): $T_9 = 69.2$, $Z_{\text{full}} = +6.81$ (50-kb sand `+6.62`, $\cos = +0.75$), **`Z_odd | RC_even_6df = +3.60` (50-kb sand `+3.59`)**.
- **Pre-Freeze Internal Review (`1d792053-b97c-4cf8-b696-0d5697c8805c`):** **PASS — 0 bugs found.** Independently verified zero held-out access, exact coordinates (`5,000/5,000` MAF `ctx[10]==ref`), exact `b_odd @ b_even = 1.6e-18`, exact conditional `Z_odd | RC_even_6df`, donor-clustered & 50-kb block-sandwich robustness, and exact `0.0` `SBS2+SBS13`/`SBS17` in filtered specimens.
- **Decision:** **FREEZE `v0.2b` CANDIDATE & SELF-SUBMIT FOR CLAUDE FABLE `AUDIT 1`** (`docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_1.md`). Hold `VAL_DEV` (`PCAWG validation` + `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG` + `1000G chr20`) sealed until `AUDIT 1` clears!


---

## Entry 004 — `AUDIT 1`, Pass 2 Remediation (`v0.2b-pass2`, `T03-S1`–`T03-S19`) — 2026-12-04

- **Trigger:** Claude Fable `AUDIT 1`, Pass 1 (`T03-S1`–`T03-S11`, verdict **NO-GO**) + Follow-Up Addendum (`T03-S12`–`T03-S19`, commit `8071914`). O.J.R. authorized Pass-2 remediation on all 19 steers with 4 scoped partial waivers (`T03-S5` somatic `umap k50`/RT/isochore/`ΔLL` since somatic `v02b` stays `DEV`-only exploratory; `T03-S8` new real-data oracle-fail; `T03-S10` Xena snapshot since `n=11` RNA-seq is dropped per `T03-S11`; `T03-S18` re-tuning synthetic oracle-fails to `>0.30`).
- **Engine & Protocol Fixes:**
  1. **`weft_phys.py` (`T03-S12`):** Moved `eigvals[-1] <= MIN_EIG_FLOOR (1e-12)` guard *before* `np.linalg.pinv` in both `score_and_fisher_2sample` and `score_and_fisher_factorial_dd`, and harmonized `PINV_RCOND = 1e-3` across all 4 functions (`score_and_fisher_*`, `project_subspace_test`, `conditional_subspace_test`). Confirmed `2.86 × 10^12` sparse-table explosion is eliminated while preserving exact `< 6.9e-16` / `2.66e-14` / `2.22e-16` algebraic identities.
  2. **`splits/SPLIT_PROTOCOL.md` (`T03-S1`, `S10`, `S19`):** Locked SHA256 checksums + canonical URLs/DOIs for Petljak, Zou, and OK-Seq BigWig inputs; committed the **`WEFT v1` Burned-Claims Ledger** (explicitly marking `SBS2 vs SBS13` unfactored `T9` on PCAWG `validation` and `nonPCAWG` as burned/non-confirmatory) and a **strictly non-burned 6-hypothesis `VAL_DEV` pre-registration plan (H1–H6)**.
- **Script Reruns & Key Corrections (Strictly `DEV` Only; `VAL_DEV` & `VAULT_FINAL` 100% Untouched):**
  - **`v01_synth_weft_phys.py` (`T03-S18`):** Kirchhoff 7-step null bumped to `R = 2,000` (`joint_7df λ = 0.9949, FPR = 0.0535`; `pooled_1df λ = 1.0284, FPR = 0.0550`); exact factorization saved (`4.653× = 1.323× [9→1 df] × 2.771× [378→1 pairs] × 1.270× [2→1 tail]`).
  - **`v01_pcawg_sbs2_vs_sbs13_dev.py` & `v01_killgate_a0_sbs5_and_chr22.py` (`T03-S6`, `S7`, `S8`):** Added causal-triangle donor-cluster bootstraps (`SBS13 C>G vs C>A`: `Z_cluster_insample = +12.60`, `T_cond(RC_odd|even) = 130.36`; drop top-2 `Z_cluster = +11.78`, `T_cond = 42.33`; `C>A vs C>T`: `Z_cluster = -1.37`, `T_cond = 4.84`); saved `SBS5` sharpening ratios (`0.672×` `C>T`, `2.310×–4.376×` transversions) in JSON and labeled `SBS5` ctrl-vs-ctrl as a calibration check.
  - **`v02_petljak_causal_ko.py` (`T03-S15`, `S16`, `S17`, `S19`):** Verified `S1`/`S8` SHA256s; saved `cohort_totals` (`194` clones, `125,930` SNVs); added conditional `T_cond(RC_odd|even)` & `T_cond(RC_even|odd)` to every contrast; added missing clone bootstraps (`REV1_KO Z_clone = +4.21`, `REV1_intact C>A vs C>T Z_clone = +3.12`, `REV1_intact repeat-masked Z_clone = +8.57`, `UNG-GFP C>G vs C>T +2.25 / C>G vs C>A +1.92 / C>T vs WT -3.00 / pooled vs pooled -0.75`, and all 6 `+2..+7` pairs `Z_clone ∈ [+3.23, +14.12]`). Disclosed `REV1_KO` `dd vs WT` 95% CI `[-0.5126, +0.5878]` and `RC-odd` attenuation (`T_cond(RC_odd|even) = 3.18, p = 0.365` vs `WT` `23.45`), `UNG2_KO vs WT`-only `Z_clone = +1.07`, and `NEG_CTRL_VCN` `100% RC-even` (`T_cond(RC_odd|even) = 0.54, p = 0.910`).
  - **`v02_zou2021_lowdf_rescue.py` (`T03-S12`, `S13`, `S14`, `S15`, `S19`):** Verified `ZOU_SUBS` SHA256; interleaved `unpaired_ctrl_null` across chromosomes & thresholded on `p_T9` (`df_eff > 0`) with explicit `N >= 300` asymptotic-9-df reliability flag; withdrew `"6.0×"` in favor of matched-$\alpha$ rescue (`2.00×–2.67×` 1-sided / `1.50×–2.00×` 2-sided across 35 bio pairs); reported pre-specified `ATP2B4` (`2/11`, `SBS18 (+2,+3) Z = +3.999`, `8/8` subclones) and direct `OGG1 vs ATP2B4` null (`Z = -0.239, p = 0.811`) plus subclone LOSO consistency (`OGG1 (+2,+3) loso_min = +2.78`, `MSH6_T (2,4) +3.51`, `PMS2_T (2,4) +2.22`, `MLH1_T (2,5) +2.28`).
  - **`v02_pcawg_dev_rfd_and_expr.py` (`T03-S10`, `S11`):** Verified BigWig SHA256s; saved `lag_sign = +1` & OK-Seq convention verification; added 95% CIs on `Δγ_lag-lead` (`[-0.0376, +0.2388]` HeLa; `[-0.0922, +0.2777]` Consensus) & `T_cond(RC_odd|even)`; removed live Xena call (`n=11` RNA-seq dropped from claims).
  - **`v02b_dev_cg_generalization.py` (`T03-S2`, `S3`, `S4`, `S5`, `S7`):** Full overhaul with `donor × tri` stratification, donor-cluster bootstrap SEs (`B=200`), `tri × GC-quintile`, exact `Z_odd | RC_even6` AND `Z_odd | all8`, 50-kb block sandwich + `tri × 1-Mb` / `tri × GC-quintile` on `chr22`, complete contrast families (`C>A vs C>T`, `T>A vs T>C`), and 2-sided Holm/BH multiplicity control. Withdrew `"universal Pyr>G / dCMP-insertion"` framing; restated honestly as a transition (`C>T`/`T>C`) vs transversion (`C>G`/`C>A`, `T>G`) `RC-odd` separation outside APOBEC, retaining somatic `v02b` as `DEV`-only exploratory and pre-registering only `chr18` germline `VCN C>G` & `C>A vs C>T` for `VAL_DEV`.
- **Parity Verification (`T03-S15`):** Committed `scripts/verify_audit1_pass2_parity.py` (historical note `T03-S27`: Pass-2 verifier was a JSON regression check against typed literals; upgraded in Pass 3 & `AUDIT 2` to also token-check `STATUS.md`, handoffs, and `v03_val_dev_confirmatory.json`).


---

## Entry 005 — `AUDIT 1`, Pass 3 & Pass 4 Protocol Lock (`v03_val_dev_confirmatory.py`, `T03-S20`–`T03-S26`) — 2026-12-04

- **Pass 3 (`e846ccd`) & Claude Fable Verdict:** All Pass-1/Pass-2 steers (`S1`–`S24`) were verified and cleared, all `DEV` JSONs reproduced bit-for-bit from `git archive e846ccd`, and `VAL_DEV` was confirmed physically sealed. Only **one gating steer (`T03-S25`)** remained: upgrading H3's TOST equivalence SE from model SE (`0.0705`) to donor-cluster conservative SE (`max(se_model, se_donor_jackknife_cr1)`), plus optional `T03-S26` one-shot hygiene riders.
- **Pass 4 Diff-Only Fixes (`v03_val_dev_confirmatory.py`, re-locked `SHA256: 1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee`):**
  1. **`T03-S25` (H3 donor-cluster CR1 SE):** Implemented exact delete-1 donor jackknife over all $K = 91$ donors in the `dd` (`se_donor_jackknife_cr1 = 0.0921` vs `se_model = 0.0705`, `se_conservative = 0.0921`). On `DEV`: $\Delta\gamma = +0.1006 \pm 0.0921$, 95% CI `[-0.0799, +0.2811]`, TOST $|\Delta\gamma| < 0.30$ **`p_holm = 0.01519` (PASS)**.
  2. **`T03-S26` (all 7 hygiene riders):** Exact $2^K$ donor sign-flip enumeration when $K_{\text{inf}} \le 20$ (`H1a` exact $2^{14}$ `p = 6.104e-5`), co-reported `K_eff` (`4.9` / `4.76`) & `n_pos_donors` (`14/14` / `6/14`), analytic CR1 docstring fix, one-sided H1b wording (`γ < +0.25`), safe `K_inf < 2` pre-registered FAIL dict, one-shot no-overwrite guard + runtime SHA256 logging of `MAF_GZ`/`PROB_CSV`/`vcf_gz` on execution, and explicit `"unclustered_model_chi2"` tag on H2a/H2b.
  3. **`DEV` Dry-Run (`results/v03_dev_dryrun_confirmatory.json`, `124.04s`):** **9/9 pre-registered tests PASS** (`H1a`, `H1b`, `H2a`, `H2b`, `H3`, `H4a`, `H4b`, `H5a`, `H5b`).
- **Status:** Ready for diff-only `AUDIT 1`, Pass 4 clearance -> one-shot `VAL_DEV` unseal via `v03_val_dev_confirmatory.py --split val_dev --confirm-audit1-go`.


---

## Entry 006 — `VAL_DEV` One-Shot Confirmatory Replication (**9 / 9 PASS**) & `AUDIT 2` Submission — 2026-12-04

- **Authorization:** Claude Fable `AUDIT 1`, Pass 4 (`AUDIT_LOG.md` L1322–1382, verdict **GO** at `9c816cb`, `v03_val_dev_confirmatory.py` `SHA256: 1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee`) + explicit O.J.R. authorization.
- **Execution (One-Shot, Unedited):** Ran `python3 -u workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py --split val_dev --confirm-audit1-go` (`47.8s`). Committed `results/v03_val_dev_confirmatory.json` and `results/v03_val_dev_confirmatory.log` unedited. Runtime SHA256s match `DEV` bit-for-bit (`MAF 64727fff...`, `PROB_CSV 4c4939f0...`); `1000g_30x_chr18.annotated.vcf.gz` recorded as `a7e90d65b28bb1bed82f757458d032126651fe866212e8712f934fe8b0d0fcfb`. **`VAULT_FINAL` (`nonPCAWG`, `chr20`) remains 100% physically sealed.**
- **Results (9 / 9 Pre-Registered Primary Tests PASS at Holm-Bonferroni $\alpha = 0.05$ within each family):**
  - **Family 1 — PCAWG `validation` (`81` disjoint donors, `96,336` canonical APOBEC SNVs) — 5 / 5 PASS:**
    - **H1a (`SBS13 C>G vs SBS13 C>A` `(+2,+3)`):** exact $2^{12}$ donor sign-flip **`p_signflip = 4.883e-4`** (`11/12` donors positive, `K_inf = 12`, `K_eff = 3.40`); $\hat\gamma = +0.8242 \pm 0.0639$ (`t_11 = 12.899`, `p_1s_t = 2.758e-8`, **`p_holm = 8.274e-8`**; unclustered `T9 = 179.79`, `T_cond(RC_odd|even) = 88.23`, `p = 5.254e-19`) — **PASS**.
    - **H1b (`SBS13 C>A vs SBS2 C>T` `(+2,+3)`, one-sided $\gamma < +0.25$):** `K_inf = 12`, `T9 = 9.79`, `T_cond = 2.92`, $\hat\gamma = -0.0055 \pm 0.0638$ (`CI [-0.1460, +0.1350]`, `p_upper_lt_025_t = 1.039e-3`, **`p_holm = 0.002078`**; establishes strictly $\gamma < +0.25$) — **PASS**.
    - **H2a (`T_cond(RC_odd_3df | RC_even_6df)`, unclustered model $\chi^2_3$):** `T = 307.54`, **`p_holm = 9.304e-66`** — **PASS**.
    - **H2b (`T_cond(off_6df | diag_3df)`, unclustered model $\chi^2_6$):** `T = 408.20`, **`p_holm = 2.410e-84`** — **PASS**.
    - **H3 (`OK-Seq HeLa RFD`, fixed `lag_sign = +1`, TOST $|\Delta\gamma| < 0.30$):** `81` donors, `1.437×` lagging enrichment, $\Delta\gamma = -0.1407 \pm 0.0715$ (`se_jack = 0.0673`, 95% CI `[-0.2808, -0.0006]`), lower-margin TOST **`p_tost = p_holm = 0.01293`** — **PASS** *(sign reversed vs `DEV` `+0.1006`, between-split `z ≈ 2.07`, nominal CI excludes 0; claim strictly limited to $|\Delta\gamma| < 0.30$ bounded)*.
  - **Family 2 — 1000G 30x `chr18` (same individuals, independent chromosome; `1,097,437` PASS repeat-masked non-CpG SNVs, `1,496` 50-kb blocks) — 4 / 4 PASS:**
    - **H4a (`(-5,-4)` biophysical `dG+Roll+Twist`):** `T_3_sand = 44.26` (**`p_holm = 1.329e-9`**), `T_cond(RC_even|odd) = 58.59 > T_cond(RC_odd|even) = 3.95` — **PASS**.
    - **H4b (`(-5,-3)` palindromic):** `T9_sand = 103.27` (**`p_holm = 1.028e-17`**), `T_cond(RC_even|odd) = 100.85 > T_cond(RC_odd|even) = 11.91` — **PASS**.
    - **H5a (`VCN C>G vs C>T` `(+2,+3)`):** `Z_odd|RC_even6_sand = +6.72` (**`p_holm = 3.692e-11`**) — **PASS**.
    - **H5b (`VCN C>A vs C>T` `(+2,+3)`):** `Z_odd|RC_even6_sand = +8.84` (**`p_holm = 3.955e-18`**) — **PASS**.
    - *(Secondary non-confirmatory `VCN C>G vs C>A`: `Z_sand = -1.47, p = 0.1415` — not significant, no pre-registered equivalence margin.)*
- **Decision:** Freeze and submit [`docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_2.md`](../../docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_2.md) to Claude Fable for **`AUDIT 2`** -> **`AUDIT 2` VERDICT: GO** (conditional on `VAULT_FINAL` pre-unseal check; `docs/audit/AUDIT_LOG.md` L1505–1610; zero `[BLOCKING]` steers; 3 `[WORDING]` steers `T03-S28`–`S30` resolved above and in `STATUS.md`).


---

## Entry 007 — Post-`AUDIT 2` Exploratory LOO-Radon Hairpin Check (`DEV`) & `VAULT_FINAL` Pre-Registration (`v04_vault_final_confirmatory.py`) — 2026-12-04

- **`AUDIT 2` Clearance:** Claude Fable issued **`AUDIT 2`: GO** (conditional on `VAULT_FINAL` pre-unseal check; `docs/audit/AUDIT_LOG.md` L1505–1610; zero `[BLOCKING]` steers; 3 `[WORDING]` steers `T03-S28`–`S30` resolved in `STATUS.md` and Entry 006 above).
- **Exploratory Post-`AUDIT 2` Cross-Feed Check (`07_weft_radon` LOO-Radon Hairpin Operator, `DEV` ONLY):**
  - Ran `scripts/v03_exp_radon_apobec_hairpins.py` -> `results/v03_exp_radon_apobec_hairpins.json` (`34.04s`, PCAWG `discovery` ONLY; zero `VAL_DEV`/`VAULT_FINAL` I/O).
  - Under `markov_buf = 1`, confirmed selection-free `A3A (YTCA)` ssDNA hairpin closure (`Z_WC = +3.89`, loop centers `c = 28/29`) vs `A3B (RTCA)` (`Z_WC = -2.35`).
  - Crucially for `WEFT-Repair`: `SBS2 vs SBS13` differential hairpin (`dd`) across `s = 3..10` is tiny (`|Z| <= 1.52` at `mb = 1`), confirming that upstream ssDNA hairpin geometry is shared between `SBS2` and `SBS13` and does not confound our `+2..+8` `RC-odd` post-lesion repair asymmetry.
- **Pre-Unseal `nonPCAWG` WGS Schema Bridge Validation (`DEV` & `VAL_DEV` ONLY — Zero `VAULT_FINAL` I/O):**
  - Inspected parent schema `/home/oliver/code/WEFT/benchmarks/a1_nonpcawg_extract.py` (read-only) and ran `scripts/v04_validate_nonpcawg_schema_on_pcawg.py` -> `results/v04_nonpcawg_schema_validation_on_pcawg.json` (`98.68s`).
  - Emulated `nonPCAWG` WGS pipeline (Bayes posterior `P >= 0.70` + `Accuracy >= 0.70` + `sum(SBS43..60) <= 5%` + `hg19` 21-bp uppercase soft-mask + `min_dist >= 10 bp`) matches official PCAWG posteriors at **`recall = 1.000`**, **`precision = 0.9655`** (`DEV`) / **`0.9464`** (`VAL_DEV`), and reproduces `H1a` $\hat\gamma = +0.9177$ vs $+0.9259$ (`DEV`) and $+0.8014$ vs $+0.8242$ (`VAL_DEV`), `K_inf = 14 / 12`, `H1b = -0.0999 / +0.0111`, `H2a = 240.22 / 292.55`, `H2b = 397.06 / 400.41`.
- **Frozen `VAULT_FINAL` Pre-Registration (`v04_vault_final_confirmatory.py`):**
  - Locked `scripts/v04_vault_final_confirmatory.py` (`SHA256: dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6`) in `splits/SPLIT_PROTOCOL.md` §3C & §6 (keeping `v03_val_dev_confirmatory.py` `1eec3f69...` byte-identical).
  - Verified: (1) `--split vault_final` without `--confirm-audit2-preunseal-go` fails immediately with `SEALED`; (2) `--split dev` and `--split val_dev --confirm-audit1-go` reproduce `v03_dev_dryrun_confirmatory.json` and `v03_val_dev_confirmatory.json` with **0 JSON differences** (excluding `runtime_sec`); (3) `verify_audit1_pass2_parity.py` passes **105/105**.
- **Status:** Ready for Claude Fable pre-unseal check (`docs/audit/HANDOFF_03_WEFT_REPAIR_VAULT_PREUNSEAL.md`) prior to one-shot `VAULT_FINAL` execution (`AUDIT 3`).


---

## Entry 008 — `VAULT_FINAL` One-Shot Confirmatory Replication (**9 / 9 PASS**) & `AUDIT 3` Submission — 2026-12-04

- **Authorization:** Claude Fable `VAULT_FINAL` Pre-Unseal Check (`docs/audit/AUDIT_LOG.md` L1699–1743, verdict **GO** at `e5e9b5e`, `v04_vault_final_confirmatory.py` `SHA256: dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6`) + explicit O.J.R. authorization.
- **Execution (One-Shot, Unedited, Zero `--out-path`):** Ran `python3 -u workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py --split vault_final --confirm-audit2-preunseal-go 2>&1 | tee workspaces/03_weft_repair/results/v04_vault_final_confirmatory.log` (`61.97s`). Committed `results/v04_vault_final_confirmatory.json` and `results/v04_vault_final_confirmatory.log` unedited, with zero subsequent reads of `nonPCAWG` or `chr20`. Runtime input SHA256s recorded in JSON: `WGS_Other.20180413.simple.gz` (`38a5bb23...`), `nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv` (`8dcb1f15...`), `sigProfiler_SBS_signatures_2019_05_22.csv` (`511dc55b...`), `1000g_30x_chr20.annotated.vcf.gz` (`60fef2bb...`).
- **Results (9 / 9 Pre-Registered Primary Tests PASS at Holm-Bonferroni $\alpha = 0.05$ within each family — 27 / 27 across `DEV` -> `VAL_DEV` -> `VAULT_FINAL`):**
  - **Family 1 — `nonPCAWG` WGS `hg19` (`307` external samples [cluster unit = sample], `367,933` canonical APOBEC SNVs) — 5 / 5 PASS:**
    - `qc_counts`: `n_excluded_pcawg_overlap = 149`, `n_excluded_low_accuracy_lt070 = 13`, `n_excluded_artifact_sig_gt5pct = 114` *(conservatively includes MMR `SBS44`)*, `n_ref_ok = 1,198,399`, `n_ref_mismatch = 46`.
    - **H1a (`SBS13 C>G vs SBS13 C>A` `(+2,+3)`):** `K_inf = 78` samples (`K_eff = 19.18`, **`71/78` samples positive**), `T9 = 587.48`, `T_cond(RC_odd|even) = 204.07` (`p = 5.56e-44`), $\hat\gamma = +0.6375 \pm 0.0278$ (`t_77 = 22.971`, **`p_holm = 5.058e-36`**, MC sign-flip `B=2000` `p = 4.998e-4`, 95% CI `[+0.5823, +0.6928]`) — **PASS**.
    - **H1b (`SBS13 C>A vs SBS2 C>T` `(+2,+3)`, one-sided $\gamma < +0.25$):** `K_inf = 77` samples (`K_eff = 18.32`, `47/77 > 0`), $\hat\gamma = +0.1052 \pm 0.0259$ (95% CI `[+0.0536, +0.1567]`, **`p_upper_lt_025_t = p_holm = 1.681e-7`**; establishes strictly $\gamma < +0.25$; note modest positive non-zero component `p_2s = 1.177e-4`, ~1/6 of `H1a`, consistent with `Petljak 2022` `REV1_intact C>A vs C>T`) — **PASS**.
    - **H2a (`T_cond(RC_odd_3df | RC_even_6df)`, unclustered model $\chi^2_3$):** `T = 798.25`, **`p_holm = 4.14e-172`** — **PASS**.
    - **H2b (`T_cond(off_6df | diag_3df)`, unclustered model $\chi^2_6$):** `T = 1399.65`, **`p_holm = 1.439e-298`** — **PASS**.
    - **H3 (`OK-Seq HeLa RFD`, fixed `lag_sign = +1`, TOST $|\Delta\gamma| < 0.30$):** `307` samples, `1.54×` lagging enrichment (`137,161` lag vs `89,067` lead), $\Delta\gamma = -0.0356 \pm 0.0366$ (`se_jack = 0.0362`, 95% CI `[-0.1074, +0.0361]` straddling 0), **`p_tost = 2.523e-13`**, **`p_holm = 5.046e-13`**, `secondary_2s_p_zero = 0.3301` — **PASS**.
  - **Family 2 — 1000G 30x `chr20` (third same-individual, independent chromosome; `785,829` PASS repeat-masked non-CpG SNVs, `1,225` 50-kb blocks) — 4 / 4 PASS:**
    - **H4a (`(-5,-4)` biophysical `dG+Roll+Twist`):** `T_3_sand = 22.66` (**`p_holm = 4.765e-5`**), `T_cond(RC_even|odd) = 42.18 > T_cond(RC_odd|even) = 7.51` — **PASS**.
    - **H4b (`(-5,-3)` palindromic):** `T9_sand = 105.98` (**`p_holm = 3.857e-18`**), `T_cond(RC_even|odd) = 89.67 > T_cond(RC_odd|even) = 26.55` — **PASS**.
    - **H5a (`VCN C>G vs C>T` `(+2,+3)`):** `Z_odd|RC_even6_sand = +7.05` (**`p_holm = 5.493e-12`**) — **PASS**.
    - **H5b (`VCN C>A vs C>T` `(+2,+3)`):** `Z_odd|RC_even6_sand = +6.95` (**`p_holm = 7.488e-12`**) — **PASS**.
    - *(Secondary non-confirmatory `VCN C>G vs C>A`: `Z_sand = +0.27, p = 0.7886` — not significant, no pre-registered equivalence margin.)*
- **`T03-S31` Disclosures Completed:** (1) exact one-shot run without `--out-path` + unedited JSON/log committed; (2) `nonPCAWG` cluster unit is **sample** (multi-sample donor multiplicity not separately parsed to avoid re-opening `nonPCAWG`); (3) `ARTIFACT_SIGS = SBS43..60` conservatively includes MMR `SBS44`; (4) pre-unseal bridge used EM-inferred $W$ (`DEV` in-sample `0.9655`, `VAL_DEV` out-of-sample `0.9464`) while `VAULT_FINAL` used real COSMIC v3 CSV (`511dc55b...`), all `qc_counts` reported (Bayes key count not separately serialized by `v04`); (5) `SPLIT_PROTOCOL.md` §6 updated to cite Claude Fable's `scratchpad/smoke_v04.py`.
- **Decision:** Freeze and submit [`docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_3.md`](../../docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_3.md) to Claude Fable for final **`AUDIT 3`** confirmation & promotion clearance!

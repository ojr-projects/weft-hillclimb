# Confirmatory Audit Handoff — Track `03_weft_repair` (`WEFT-Repair`), `AUDIT 1`, Pass 2

- **Track:** `03_weft_repair` (`WEFT-Repair`) — *Low-df Biophysical / Strand-Polarity Epistasis & Repair-Pathway Causal Dissection*
- **Candidate Version:** `v0.2b-pass2` (Remediating `AUDIT 1`, Pass 1 + Addendum steers `T03-S1`–`T03-S19`)
- **Vault Seal Status:** **`VAL_DEV` (`PCAWG validation`, `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG`, `1000G chr20`) remain 100% PHYSICALLY SEALED & UNTOUCHED.**
- **Automated Parity Check:** `workspaces/03_weft_repair/scripts/verify_audit1_pass2_parity.py` (`PASS`, 0 mismatches across all 7 JSONs).

---

## 1. Point-by-Point Disposition of All 19 Pass-1 Steers (`T03-S1`–`T03-S19`)

| Steer | Tag | Pass-2 Disposition | Where Verified |
|---|---|---|---|
| **T03-S1** | `[BLOCKING]` | **FIXED:** Committed `WEFT v1` Burned-Claims Ledger & strictly non-burned 6-hypothesis `VAL_DEV` pre-registration plan (H1–H6; unfactored `SBS2 vs SBS13` `T9` excluded from confirmatory claims). | `splits/SPLIT_PROTOCOL.md` §4–5 |
| **T03-S2** | `[BLOCKING]` | **FIXED:** Committed conditional `Z_odd\|RC_even6` (7-param) AND `Z_odd\|all8` (9-param), donor-cluster bootstrap SEs (`B=200`), and `chr22` 50-kb block sandwich SEs directly in `v02b_dev_cg_generalization.py` and regenerated JSON. | `scripts/v02b_dev_cg_generalization.py`, `results/v02b_dev_cg_generalization.json` |
| **T03-S3** | `[BLOCKING]` | **FIXED:** Withdrew `"universal Pyr>G / dCMP-insertion law"` framing everywhere; added complete contrast families (`C>A vs C>T`, `T>A vs T>C`) showing outside APOBEC the `(+2,+3)` axis separates transitions (`C>T`, `T>C`) from *both* transversions (`C>G` & `C>A`; `T>G`), with `C>G vs C>A` and germline `T>G vs T>A` null. | `results/v02b_dev_cg_generalization.json`, `STATUS.md`, §2 below |
| **T03-S4** | `[BLOCKING]` | **FIXED:** Replaced marginal `Z_odd` and 1-sided post-hoc p-values with committed conditional `Z_odd\|RC_even6` & `Z_odd\|all8`, cluster/50-kb sandwich SEs, and 2-sided p-values. | `results/v02b_dev_cg_generalization.json` |
| **T03-S5** | `[BLOCKING]` | **FIXED + PARTIAL WAIVER `[WAIVED — O.J.R., 2026-12-04]`:** Added `donor × tri` stratification, `tri × GC-quintile` sensitivity, `chr22` `tri × 1-Mb`/`tri × GC-quintile`, and Holm/BH multiplicity control across all contrasts; kept somatic `v02b` as `DEV`-only exploratory (NOT entered into `VAL_DEV`; only `chr18` germline pre-registered). O.J.R. waived somatic `umap k50` / RT / isochore / held-out `ΔLL`. | `scripts/v02b_dev_cg_generalization.py`, `splits/SPLIT_PROTOCOL.md` §5 |
| **T03-S6** | `[WORDING]` | **FIXED:** All in-sample `DEV` template projections explicitly labeled `insample`; template-free `T9` & `T_cond(RC_odd\|even)` headlined; `"C>A vs C>T dead null"` reworded to `"not positive"`. | `STATUS.md`, §2 below |
| **T03-S7** | `[WORDING]` | **FIXED:** Headlined donor-clustered / 50-kb block-sandwich SEs; added causal-triangle donor-cluster bootstraps; corrected `700/629` donors vs `765/694` specimens; clarified `<2%` SigProfiler rule != zero APOBEC mutations; noted top-5 donors = `55.2%` and `chr22 (-5,-4)` 50-kb drop (`54.4 → 43.1`). | `results/v01_pcawg_sbs2_vs_sbs13_dev.json`, `results/v02b_dev_cg_generalization.json` |
| **T03-S8** | `[WORDING]` | **FIXED + PARTIAL WAIVER `[WAIVED — O.J.R., 2026-12-04]`:** Relabeled `SBS5` ctrl-vs-ctrl as calibration check (not oracle-fail), saved `sharpening_ratios_vs_legacy_all_max_kl2_neff` in JSON, noted 51-bp GC window overlap. O.J.R. waived building a brand-new real-data oracle-fail. | `results/v01_killgate_a0_sbs5_and_chr22.json` |
| **T03-S9** | `[WORDING]` | **FIXED:** Softened RC-parity prose (`RC-odd` is orthogonal to any RC-symmetric B-DNA property, not exclusively ssDNA; B-DNA tables are RC-symmetric by construction; Olson Shift/Tilt are RC-odd; marginal Fisher shares are non-additive). | `STATUS.md`, §2 below |
| **T03-S10** | `[WORDING]` | **FIXED + PARTIAL WAIVER `[WAIVED — O.J.R., 2026-12-04]`:** Locked BigWig SHA256s, saved `lag_sign = +1` + OK-Seq convention check, reported 95% CIs on `Δγ_lag-lead`, noted HeLa/GM tissue mismatch. O.J.R. waived Xena snapshotting (live Xena call removed per `T03-S11`). | `results/v02_pcawg_dev_rfd_and_expr.json`, `splits/SPLIT_PROTOCOL.md` §3B |
| **T03-S11** | `[WORDING]` | **FIXED:** Removed `"UNG2 necessary and sufficient"` and `"REV1/Polζ primer-template grip"` claims; omitted `n=11` RNA-seq from all claims; disclosed joint all-PCAWG SigProfiler decomposition. | `STATUS.md`, §2 below |
| **T03-S12** | `[BLOCKING]` | **FIXED:** Guarded `eigvals[-1] <= 1e-12` *before* `pinv` in `weft_phys.py`; harmonized `PINV_RCOND = 1e-3` across all 4 functions; thresholded Zou FWER on `p_T9` (`df_eff > 0`); chromosome-interleaved `unpaired_ctrl_null`; added explicit `asymptotic_9df_reliable_n300` flag (`2.86e12` bug eliminated). | `scripts/weft_phys.py`, `scripts/v02_zou2021_lowdf_rescue.py` |
| **T03-S13** | `[BLOCKING]` | **FIXED:** Withdrew `"6.0× rescue"`; committed exact matched-$\alpha$ rescue table across 35 bio pairs (`2.00×–2.67×` 1-sided / `1.50×–2.00×` 2-sided across `p<0.01`, 35-pair Bonf, 189-pair FWER, and BH-FDR). | `results/v02_zou2021_lowdf_rescue.json` |
| **T03-S14** | `[BLOCKING]` | **FIXED:** Reported pre-specified `ATP2B4` (`2/11`, `SBS18 (+2,+3) Z = +3.999`, `8/8` subclones) and direct 2-sample `OGG1 vs ATP2B4` null (`Z = -0.239, p = 0.811`); withdrew `"0/11"` framing (disclosed `N=86/111` power floor); committed subclone LOSO consistency for all hits. | `results/v02_zou2021_lowdf_rescue.json` |
| **T03-S15** | `[BLOCKING]` | **FIXED:** Purged all stale numbers; saved Petljak (`194` clones, `125,930` SNVs) and Zou (`20,980` ref-matched / `13,318` 3:1 matched) totals in JSONs; committed automated parity verifier `scripts/verify_audit1_pass2_parity.py`. | `scripts/verify_audit1_pass2_parity.py` |
| **T03-S16** | `[BLOCKING]` | **FIXED:** Committed all missing Petljak clone bootstraps (`REV1_KO`, `REV1_intact C>A vs C>T`, `REV1_intact repeat-masked`, `UNG-GFP` all 4 arms, all 6 `+2..+7` multi-pairs) and conditional `T_cond(RC_odd\|even)` for every contrast; reported `WT`/`REV1_intact` `C>A vs C>T`, `WT_CG_vs_CA`, `UNG2_KO vs WT`-only (`Z_clone = +1.07`), and `NEG_CTRL_VCN` (`100% RC-even`) transparently. | `results/v02_petljak_causal_ko.json` |
| **T03-S17** | `[WORDING]` | **FIXED:** Reported `REV1_KO vs WT dd` 95% CI `[-0.5126, +0.5878]` (rules out $\gamma=0$ via `Z_clone = +4.21`, cannot rule out up to ~75% attenuation) and disclosed `RC-odd` attenuation (`T_cond(RC_odd\|even) = 3.18, p = 0.365` vs `WT` `23.45`). | `results/v02_petljak_causal_ko.json`, §2 below |
| **T03-S18** | `[WORDING]` | **FIXED + PARTIAL WAIVER `[WAIVED — O.J.R., 2026-12-04]`:** Committed exact `4.653× = 1.323× (9→1 df) × 2.771× (378→1 pairs) × 1.270× (2→1 tail)` factorization and `R = 2,000` Kirchhoff null (`joint_7df λ = 0.9949, FPR = 0.0535`). O.J.R. waived re-tuning synthetic oracle-fails to `FPR > 0.30`. | `results/v01_synth_weft_phys.json` |
| **T03-S19** | `[WORDING]` | **FIXED:** Locked SHA256 checksums + canonical URLs/DOIs for Petljak, Zou, and OK-Seq BigWig files in `splits/SPLIT_PROTOCOL.md` and enforced verification on load in every `v02_*` script. | `splits/SPLIT_PROTOCOL.md` §3B, `scripts/v02_*.py` |

---

## 2. Verified Claims-to-Artifact Ledger (100% Checked by `verify_audit1_pass2_parity.py`)

### A. Engine & Synthetic Calibration (`results/v01_synth_weft_phys.json`)
- **Algebraic identities:** `err_Q_orthonorm = 0.0`, `err_rc_even_plus_odd = 2.22e-16`, `err_dd_schur64_vs_fast = 2.66e-14`, `err_cond_subspace_identity = 2.22e-16`, `biophys_rc_odd_max_norm = 6.87e-16` *(by construction of RC-symmetric B-DNA tables; Olson Shift/Tilt are RC-odd)*.
- **Null calibration:** 2-sample stratified (`n_rep = 2000`) $\lambda \in [0.994, 1.076]$ (`T9_full λ = 1.013, FPR = 0.0535`; `phys_SantaLucia_1df λ = 1.076, FPR = 0.058`); Kirchhoff 7-step (`n_rep = 2000`): `joint_7df λ = 0.9949, FPR = 0.0535`; `pooled_1df λ = 1.0284, FPR = 0.0550`.
- **Small-$N$ rescue factorization (`cos = 0.92`):** `N80_9df_378pairs = 8208.9` vs `N80_1df_frozen_single_1sided = 1764.1` (`4.65×`), factoring exactly as **`1.3227×` (9→1 df) × `2.7712×` (378→1 pairs) × `1.2695×` (2→1 tail) = `4.6534×`**.

### B. PCAWG `DEV` `SBS2 vs SBS13` & OK-Seq RFD (`results/v01_pcawg_sbs2_vs_sbs13_dev.json`, `results/v02_pcawg_dev_rfd_and_expr.json`)
*(Disclosure: SigProfiler signatures/posteriors derive from joint all-PCAWG decomposition; unfactored `SBS2 vs SBS13` `T9` is burned on `VAL_DEV`/`VAULT_FINAL` by `WEFT v1`. All `DEV` template projections below are explicitly labeled `insample`.)*
- **Template-free `(+2,+3)` (`91` DEV donors, top-5 = `55.2%`):** `dd T9 = 385.42`, `T_cond(off|diag) = 314.77`, `T_cond(RC_odd|RC_even) = 193.25`; 5-fold chrom CV `+363.70 bits` (`(+2,+3)`) / `+476.26 bits` (`+2..+8` adjacent) above Order-1 + composition cubics + hairpins.
- **Within-donor (`donor × tri`) causal triangle (non-burned H1 for `VAL_DEV`):**
  - `SBS13 C>G vs SBS13 C>A`: **`T9 = 241.10`**, **`T_cond(RC_odd|even) = 130.36`** (`p = 4.514e-28`), `donor-cluster Z_insample = +12.60` (`CI95 [0.7795, 1.0544]`); dropping top-2 `C>A` donors: **`T9 = 97.66`**, **`T_cond(RC_odd|even) = 42.33`** (`p = 3.414e-9`), `Z_cluster_insample = +11.78`.
  - `SBS13 C>A vs SBS2 C>T`: **not positive** (`T9 = 12.53`, `T_cond(RC_odd|even) = 4.84, p = 0.1835`, `Z_cluster_insample = -1.37, CI95 [-0.2175, +0.0627]`).
- **OK-Seq RFD (HeLa_S3 & GM06990, tissue mismatch noted):** `lag_sign = +1` (matches physical OK-Seq convention; `1.489×` lagging APOBEC enrichment); lagging vs leading `dd`: HeLa `Δγ = +0.1006`, 95% CI `[-0.0376, +0.2388]` (`p_2s = 0.1538`); Consensus `Δγ = +0.0928`, 95% CI `[-0.0922, +0.2777]` (`p_2s = 0.3256`). `n=11` RNA-seq omitted from claims.

### C. Zero-Peeking `Petljak 2022` Causal KO Validation (`results/v02_petljak_causal_ko.json`)
- **Cohort:** `194` unique non-red daughter clones, `125,930/125,930` (`100.0%`) hg19 Ref-matched SNVs.
- **`REV1_intact` (`WT+A3B_KO+SMUG_KO`, `K=90` clones):** `(+2,+3)` `C>G vs C>T` **`T9 = 262.36`**, **`T_cond(RC_odd|even) = 165.93`** (`p = 9.639e-36`), `Z_1 = +15.784`, **`Z_clone = +14.12`** (`CI [0.719, 0.9565]`, `cos = +0.965`); repeat-masked **`T_cond(RC_odd|even) = 66.17`**, `Z_clone = +8.57`. **6/6** `+2..+7` pairs replicate under within-clone bootstrap (`Z_clone ∈ [+3.23, +14.12]`). `A3B_KO` pure-A3A replicates (`C>G vs C>T Z_1 = +12.50`; `C>G vs C>A Z_1 = +5.52`; `C>A vs C>T Z_1 = +0.35`).
- **Transparent caveats & causal KO nuances:**
  - `REV1_intact` `C>A vs C>T` is positive (`T9 = 43.54`, `Z_clone = +3.12`); `WT C>G vs C>A` `T9 = 9.99, Z_1 = +1.702`; `NEG_CTRL_nonTCN_VCN` (`Z_1 = +3.054`) is **100% `RC-even`** (`T_cond(RC_odd|even) = 0.54, p = 0.910` vs `T_cond(RC_even|odd) = 21.90, p = 1.262e-3`).
  - **`UNG2_KO` LOF & `BC-1 UNG-GFP` GOF:** `UNG2_KO vs WT+A3B C>T` `Z_clone = +3.11` (`CI [0.0837, 0.3342]`), whereas strictly isogenic `UNG2_KO vs WT`-only `Z_clone = +1.07` (`CI [-0.1103, +0.3949]`). `BC-1 UNG-GFP` (`K=9` vs `K=5` WT clones): `C>G vs C>T Z_clone = +2.25`, `C>G vs C>A Z_clone = +1.92` (`CI [-0.0817, +2.1334]`), `C>T vs WT C>T Z_clone = -3.00`, `pooled vs pooled Z_clone = -0.75`. (Supports UNG2-dependent routing without claiming sole necessity/sufficiency.)
  - **`REV1_KO` (`K=13` clones, `23.68%` `C>G`):** Retains positive `(+2,+3)` (`clone_x_tri Z_1 = +2.81`, `Z_clone = +4.21`), ruling out complete abolition ($\gamma = 0$), **but** `REV1_KO vs WT dd` `γ_dd = +0.0376`, 95% CI `[-0.5126, +0.5878]` cannot exclude up to ~75% attenuation, and its retained signal is predominantly **`RC-even`** (`T_cond(RC_even|odd) = 19.93, p = 2.848e-3` vs `T_cond(RC_odd|even) = 3.18, p = 0.365` vs `WT` `23.45`).

### D. Zero-Peeking `Zou 2021` Small-$N$ Rescue (`results/v02_zou2021_lowdf_rescue.json`)
- **Cohort:** `20,980/20,980` (`100.0%`) hg19 Ref-matched; `13,318` 3:1 GC+tri matched SNVs across 8 KOs.
- **Matched-$\alpha$ rescue across 35 biological KO×template pairs:** `p < 0.01`: `6 → 12 (2.00× 1s) / 9 (1.50× 2s)`; 35-pair Bonf: `3 → 8 (2.67× 1s) / 6 (2.00× 2s)`; 189-pair FWER: `2 → 5 (2.50× 1s) / 4 (2.00× 2s)`; BH-FDR `< 0.05`: `6 → 15 (2.50× 1s) / 11 (1.83× 2s)`.
- **Pre-specified `ATP2B4` control & subclone LOSO:** `ATP2B4` hits `2/11` at `p < 0.01` (`SBS18 (+2,+3) Z = +3.999`, `8/8` subclones, `loso_min = +2.58`), matching/exceeding `OGG1` (`Z = +3.506`, `4/4` subclones, `loso_min = +2.78`; direct 2-sample `OGG1 vs ATP2B4` null `Z = -0.239, p = 0.811` all-C / `Z = -0.230, p = 0.818` `C>A` only) due to shared ambient-$\text{O}_2$ iPSC `SBS18` `C>A`. MMR hits replicate across subclones (`MSH6_T (2,4) 8/8, loso_min = +3.51`; `PMS2_T (2,4) 4/4, loso_min = +2.22`; `MLH1_T (2,5) 4/4, loso_min = +2.28`).

### E. `SBS5` Kill-Gate, `1000G chr22`, & Overhauled `v02b` (`results/v01_killgate_a0_sbs5_and_chr22.json`, `results/v02b_dev_cg_generalization.json`)
- **`SBS5` 6-class (`DEV`):** Sharpening vs legacy `max_KL2_neff`: `C>T 0.672×` (`0` FWER hits), transversions `2.310×–4.376×` (`C>G 4.376×`, `C>A 3.586×`, `T>A 3.124×`, `T>G 2.310×`). `1000G DEV chr22` `(-5,-4)` `T9 = 54.4` (`43.1` under 50-kb blocks), `90.0%` marginal `dG+Roll+Twist` share.
- **Overhauled `v02b` (Transition vs Transversion `(+2,+3)` `RC-odd` Axis — NO `"Pyr>G law"`):**
  - **1000G DEV `chr22` (50-kb sandwich SE, 2-sided, pre-registered H6 for `chr18`):**
    - `VCN C>G vs C>T`: `Z_odd|RC_even6 = +5.98 (sand +5.55, q_BH = 1.276e-7)`, `Z_odd|all8 = +5.90 (sand +5.52)`, `1-Mb = +5.42`, `GCq = +5.66`.
    - `VCN C>A vs C>T`: `Z_odd|RC_even6 = +5.13 (sand +4.99, q_BH = 2.14e-6)`, `Z_odd|all8 = +5.18 (sand +5.07)`, `1-Mb = +5.19`, `GCq = +5.25`.
    - `VCN C>G vs C>A`: **null** (`Z_odd|RC_even6_sand = +0.67, q_BH = 0.5925`).
    - `ALL T>G vs T>C`: `Z_odd|RC_even6_sand = +3.43 (q_BH = 1.438e-3)`; `ALL T>G vs T>A`: **null** (`sand = +1.56, q_BH = 0.1893`).
  - **PCAWG `DEV` somatic (`DEV`-only exploratory, `donor × tri` + donor-cluster SE, `700` donors / `765` specimens under `<2%` SigProfiler rule):** `ZERO_APOBEC_DONORS_ALL_VCN`: `C>G vs C>T` `Z_odd|e6_cl = +4.61`, `C>A vs C>T` `Z_odd|e6_cl = +5.91`, `C>G vs C>A` `Z_odd|e6_cl = -0.63`.

---

## 3. Copy-Paste Prompt for Claude Fable (`AUDIT 1`, Pass 2)

```text
Please perform AUDIT 1, Pass 2 (read-only) for Track 03 (`03_weft_repair`) at the frozen Pass-2 commit.
Read `docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_1_PASS2.md`, `docs/audit/AUDIT_LOG.md`, and `workspaces/03_weft_repair/splits/SPLIT_PROTOCOL.md`.
Verify all 19 Pass-1 + Addendum steers (`T03-S1`–`T03-S19`, noting O.J.R.'s 4 scoped partial waivers on S5/S8/S10/S18), run `workspaces/03_weft_repair/scripts/verify_audit1_pass2_parity.py`, confirm the physical `VAL_DEV`/`VAULT_FINAL` vault seal, and render a GO / NO-GO verdict on unsealing `VAL_DEV` strictly for the 6 non-burned pre-registered hypotheses (H1–H6).
```

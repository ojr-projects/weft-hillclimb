# `VAL_DEV` Pre-Registration (`AUDIT 2`) — Track 05 (`WEFT-Ribo` `v0.5`)

- **Status:** **COMMITTED BEFORE `VAL_DEV` UNSEAL** (`T05-S8` compliance; `VAL_DEV` and `VAULT_FINAL` remain logically sealed by first-line parser guard during `AUDIT 1` Pass 2).
- **Locked Engine SHA256:** `0987c5dc831de868964374b574aff3c6320c915d5c4c95a260061fed6e2662c1` ([`ribo_v02_harmonic_skat_gate.py`](../scripts/ribo_v02_harmonic_skat_gate.py))
- **Sequence-Only Paralog Rule Artifact:** [`splits/yeast_paralog_clusters.json`](yeast_paralog_clusters.json) (built strictly from `sacCer3.fna.gz` + `sacCer3.gff.gz` with zero footprint counts opened; authorized by O.J.R. 2026-12-06).

---

## 1. Confirmatory Scope & Explicit Exclusions

- **Primary Confirmatory Cohort:** Strictly ***S. cerevisiae* RNase I `GSE89704` (`eIF5Ad vs WT`)**, pooled across batches (`min_tot_reads = 20`) and batch-split (`B1`: `d1 vs WT1`; `B2`: `d2 vs WT2`; `min_batch_reads = 8`), using frozen `DEV`-calibrated A-site offset **`+12 nt`** (`frame 0`).
- **Explicitly Excluded from `AUDIT 2` Confirmatory Scope (Exploratory / Withdrawn):**
  1. All 6 *E. coli* cohorts (`CHL`, `LZD`, `ERY`, `TEL`, `Δefp` MOPS/LB) and cross-kingdom transfer (`T05-S4`/`S5`/`S12`, `[WAIVED — O.J.R.]` for excluded exploratory cohorts: reported descriptively at window level only with zero p-values and zero position-specific claims).
  2. Plug-in `61×61` Amari `2×2` double dissociation (`T05-S6`: withdrawn; 21-nt vs 28-nt `GSE115162` brief item `[WAIVED — O.J.R.]`, replaced descriptively on `DEV` by held-out `ΔLL` tier partition).
  3. Single-library p-values (`T05-S2`: withdrawn as confirmatory discovery evidence because real `WT1 vs WT2` / `d1 vs d2` replicate nulls show library heterogeneity; all confirmatory inference anchors on strictly held-out paralog-clean `ΔLL` and independent cross-batch `B1 ↔ B2` replication).

---

## 2. Paralog-Purged `VAL_DEV` Evaluation Set (`T05-S8`)

- **Primary Evaluation Set:** All nuclear single-exon ORFs assigned to `VAL_DEV` (`50 <= ribo_gene_split(orf_id) < 75`) with `val_dev_paralog_purged == False` in [`yeast_paralog_clusters.json`](yeast_paralog_clusters.json) (**`1,330`** paralog-clean `VAL_DEV` ORFs; excluding **`85`** of `1,415` `VAL_DEV` ORFs that share annotation `A/B` ohnologs, `>= 5` exact 28-bp sense k-mers, or `>= 0.15` codon-aligned 15-bp min-containment with any `DEV` ORF).
- **Secondary Transparency Check:** Full `1,415`-ORF `VAL_DEV` split reported alongside the primary `1,330`-ORF paralog-purged set.

---

## 3. Frozen Models & Hyperparameters (Fit Strictly on `DEV`, Zero `VAL_DEV` Tuning)

All models are fitted strictly on `DEV` (pooled `DEV` for Claims P1/P2/S1/S2; `DEV B1` and `DEV B2` separately for Claim P3) and evaluated on `VAL_DEV` via identical `eval_qll_given_offset(off_te, y_te, w_te, gid_te, ng_te)` profiling unseen test-gene intercepts identically under `DEV`-estimated `rho_hat`:

| Model | Frozen Hyperparameters (Selected on `DEV` Before Unseal) |
|---|---|
| `O1` | 420 Order-1 sense codon indicators (`cnt >= 5`, `ridge = 40.0`); `rho_hat` estimated on `DEV` `O1` (`np.minimum(nt, 25.0)` initial weights). |
| `Two_Pair_Adj_Ridge` | `O1 (40.0)` + dense active AA pairs at `(-1,0), (-2,-1)` (`cnt >= 15`, drop 1 ref/pair, `ridge = 55.0`) + screened adj syn (`z_thr = 3.3, eb_lam = 30.0, max_cols = 80`). |
| `Dense_All21_AA_Ridge` | `O1 (40.0)` + all active AA pairs across all 21 pairs in `-6..0` (`cnt >= 15`, drop 1 ref cell/pair, frozen **`ridge_o2 = 200.0`** — interior winner on `15/15` `DEV` folds in `{100, 200, 400, 800}`). |
| `Dense_All21_AA_Plus_AdjSyn` | `Dense_All21_AA_Ridge (200.0)` + screened adj syn (`(-1,0), (-2,-1)`, `cnt >= 20, z_thr = 3.3, eb_lam = 30.0, max_cols = 80`). |
| `Uncapped_O2_Plus_O3` | `Dense_All21_AA_Plus_AdjSyn` + dense `O3 Harm64 (-2,-1,0, ridge = 140.0)` + post-O3-harmonic `B^perp` tripeptide spikes (`(-2,-1,0)`, `cnt >= 20, z_thr = 3.3, eb_lam = 30.0, max_cols = 80`). ZERO 40/80-cell face caps on Order-2! |
| `WEFT-Ribo v0.3` | Frozen `v0.3` sparse-EB screening model (`h_adj ridge=60`, `h_na ridge=120`, adj spikes `3.3/30`, nonadj spikes `3.5/35`, EB-gated `O3 Harm64 ridge=140`, `O3 B^perp 3.3/30`). |
| **`WEFT-Ribo v0.5 Full` (Primary Candidate)** | `O1 (40.0)` + `336-df` ZCA-whitened `r=4` exit-tunnel biophysical harmonics across all 21 pairs (`ridge = 60.0` adj, `120.0` nonadj) + `Dense_All21_AA_Ridge (200.0)` + screened `AdjSyn` + `Uncapped O3 (-2,-1,0)` (`Harm64 ridge = 140.0` + post-O3-harmonic `B^perp` spikes `cnt >= 20, z_thr = 3.3, eb_lam = 30.0, max_cols = 80`). |
| `LogLoss_GBDT` | 4-round exact Newton boosting on weighted QB conditional-binomial logistic loss over `[7 AA cat, 7 codon cat, 28 bio]` (`max_depth = 6, l2_regularization = 5.0, trees_per_round = 60, lr = 0.05, min_samples_leaf = 40`, mode winner across `DEV` folds). |
| `LogLoss_MLP` | TensorFlow weighted QB `BinaryCrossentropy` MLP over `[140 one-hot AA + 28 bio]` + `O1` offset + gene-FE embedding (`hidden = (256, 128), wd = 1e-3, Adam lr = 1e-3, epochs = 18, batch_size = 1024`, mode winner on `4/5` `DEV` folds). |

---

## 4. Pre-Registered Pass Thresholds on Paralog-Purged `VAL_DEV`

Every claim MUST clear all specified inequalities simultaneously:

1. **Claim P1 — Full Candidate vs Fair Same-Window Comparators (`DEV -> Paralog-Purged VAL_DEV`):**
   - `ΔLL(WEFT-v0.5 Full vs O1) > +5,000`
   - `ΔLL(WEFT-v0.5 Full vs Dense_All21_AA_Ridge) > +250` with 1,000-replicate paired gene-bootstrap 95% CI strictly `> 0`
   - `ΔLL(WEFT-v0.5 Full vs Dense_All21_AA_Plus_AdjSyn) > +250` with 1,000-replicate paired gene-bootstrap 95% CI strictly `> 0`
   - `ΔLL(WEFT-v0.5 Full vs LogLoss_GBDT) > +1,000`
   - `ΔLL(WEFT-v0.5 Full vs LogLoss_MLP) > +100` with 1,000-replicate paired gene-bootstrap 95% CI strictly `> 0`
2. **Claim P2 — Uncapped Order-3 Above Uncapped All-21-Pair Order-2:**
   - Pooled `ΔLL(Uncapped_O2_Plus_O3 vs Dense_All21_AA_Plus_AdjSyn) > +200` on paralog-purged `VAL_DEV` (gene-bootstrap 95% CI strictly `> 0`)
   - Cross-batch `ΔLL(Uncapped_O2_Plus_O3 vs Dense_All21_AA_Plus_AdjSyn) > +50` in BOTH `DEV B1 -> VAL_DEV B2` AND `DEV B2 -> VAL_DEV B1`.
3. **Claim P3 — Cross-Batch `B1 <-> B2` Replication on Unseen Paralog-Purged `VAL_DEV`:**
   - In **BOTH** `DEV B1 -> VAL_DEV B2` and `DEV B2 -> VAL_DEV B1`:
     - `ΔLL(WEFT-v0.5 Full vs O1) > +2,000`
     - `ΔLL(WEFT-v0.5 Full vs Dense_All21_AA_Ridge) > +50`
     - `ΔLL(WEFT-v0.5 Full vs LogLoss_GBDT) > +500`
     - `ΔLL(WEFT-v0.5 Full vs LogLoss_MLP) > +100`
4. **Claim S1 — Out-of-Sample Cell Discovery & Concordance (`DEV -> Paralog-Purged VAL_DEV`, Zero Pooled Peeking):**
   - **Order-2 (`all 21 pairs` post-O1):** Across all cells with `cnt >= 20` in both `DEV` and `VAL_DEV`, global Pearson `r >= 0.60`, and Top-20 `|z_DEV|` cells achieve `>= 16/20` (`80%`) same-sign replication on `VAL_DEV`.
   - **Order-3 (`(-2,-1,0)` post-uncapped-O2):** Across all tripeptide cells with `cnt >= 15` in both `DEV` and `VAL_DEV`, global Pearson `r >= 0.50`, and Top-20 `|z_DEV|` cells achieve `>= 16/20` (`80%`) same-sign replication on `VAL_DEV`.
5. **Claim S2 — Negative-Control Margins on Paralog-Purged `VAL_DEV`:**
   - Evaluated via `WEFT-v0.5 Full`: `WT1 vs WT2` `ΔLL <= 0`, AND `Swapped (d1+WT2 vs WT1+d2)` `ΔLL < 0.25 * ΔLL(eIF5Ad vs WT vs O1)`.

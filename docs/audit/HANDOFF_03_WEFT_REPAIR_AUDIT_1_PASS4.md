# Confirmatory Audit Handoff — Track `03_weft_repair` (`WEFT-Repair`), `AUDIT 1`, Pass 4 (Diff-Only Check)

- **Track:** `03_weft_repair` (`WEFT-Repair`)
- **Scope:** Diff-only Pass 4 resolving the **sole gating steer `T03-S25`** (H3 donor-cluster SE) plus all 8 optional **`T03-S26`** one-shot hygiene riders, touching **only** `v03_val_dev_confirmatory.py`, `results/v03_dev_dryrun_confirmatory.json`, `splits/SPLIT_PROTOCOL.md` (§3C/§5), `LAB_NOTEBOOK.md` (Entry 005), and `STATUS.md`.
- **Vault Seal Status:** **`VAL_DEV` (`PCAWG validation`, `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG`, `1000G chr20`) remain 100% PHYSICALLY SEALED & UNTOUCHED.**

---

## 1. Resolution of `T03-S25` [BLOCKING] & `T03-S26` [WORDING]

- **`T03-S25` [BLOCKING] — H3 Donor-Cluster Conservative SE:**
  - Replaced SNV-independent model SE (`0.0705`) in H3 TOST & CI with `se_conservative = max(se_model, se_donor_jackknife_cr1)` computed via exact delete-1 donor jackknife over all $K = 91$ donors in the `dd` (`se_donor_jackknife_cr1 = 0.0921`, `1.31×` model SE — slightly more conservative than the auditor's `0.0879` bootstrap).
  - Updated `DEV` dry-run (`results/v03_dev_dryrun_confirmatory.json`): `H3` $\Delta\gamma = +0.1006 \pm 0.0921$, 95% CI `[-0.0799, +0.2811]`, TOST $|\Delta\gamma| < 0.30$ **`p_holm = 0.01519` (PASS)**. **All 9/9 pre-registered tests PASS on `DEV`.**
  - Re-locked `v03_val_dev_confirmatory.py` SHA256 in `splits/SPLIT_PROTOCOL.md` §3C with dated amendment (`19:05 UTC`):
    - `1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee  workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py`
- **`T03-S26` [WORDING] — All 8 Hygiene Riders Folded In:**
  1. Exact $2^K$ sign-flip enumeration when $K_{\text{inf}} \le 20$ (`H1a` exact $2^{14}$ `p = 6.104e-5`).
  2. Co-reported `K_eff_donors` (`4.9` / `4.76`) and `n_pos_donors` (`14/14` / `6/14`).
  3. Fixed docstring (`se_cr1` = analytic CR1 cluster-robust SE).
  4. Worded H1b strictly as one-sided upper bound `γ < +0.25`.
  5. Safe non-crashing pre-registered FAIL dict when `K_inf < 2`.
  6. One-shot no-overwrite guard on `v03_val_dev_confirmatory.json` + runtime SHA256 logging of `MAF_GZ`, `PROB_CSV`, and `chr18`/`chr22` VCF in the output JSON at execution time.
  7. Tagged H2a/H2b explicitly as `"unclustered_model_chi2"`.
  8. Added `LAB_NOTEBOOK.md` Entry 005.

---

## 2. Copy-Paste Prompt for Claude Fable (`AUDIT 1`, Pass 4 — Diff-Only)

```text
Please perform AUDIT 1, Pass 4 (read-only, diff-only check) for Track 03 (`03_weft_repair`) at the frozen Pass-4 commit vs `e846ccd`.
Verify `git diff e846ccd..HEAD -- workspaces/03_weft_repair/` touches only `v03_val_dev_confirmatory.py` (T03-S25 H3 donor-cluster SE + T03-S26 riders), `v03_dev_dryrun_confirmatory.json`, `SPLIT_PROTOCOL.md` (§3C SHA `1eec3f69...` & §5), `LAB_NOTEBOOK.md` Entry 005, and `STATUS.md`; confirm `verify_audit1_pass2_parity.py` passes and `VAL_DEV` remains sealed; and render the GO verdict for `v03_val_dev_confirmatory.py --split val_dev --confirm-audit1-go`.
```

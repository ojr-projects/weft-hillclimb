# Track `16_weft_pepbind` (`WEFT-PepBind`) — Live Status

- **Mode:** `SANDBOX — READY FOR AUDIT 1 FREEZE` (Stone's-Throw Polish + Cross-Modality Generalization Complete & Post-Review Verified)
- **Version:** `v0.4` — [`v01_pepbind_gate.json`](results/v01_pepbind_gate.json), [`v04_qpisa_polish.json`](results/v04_qpisa_polish.json), [`v04_ptyrvar_dev.json`](results/v04_ptyrvar_dev.json).
- **Vaults (`VAL_DEV` / `VAULT_FINAL`):** **SHA256-LOCKED & SEALED** in [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md) and [`splits/split_hashes.json`](splits/split_hashes.json) (`qpisa_pxd042089`, `ptyrvar_kinases`, `ptyrvar_sh2`, `ptyrvar_tyrfree`, plus fast-killed Arm A cohorts). Mandatory first-line `row["split"] != "DEV"` parser guard + fail-closed SHA256 verification enforced in every script. `VAL_DEV` and `VAULT_FINAL` remain untouched.
- **Last Internal Review:** Subagent `0843a110` (2026-12-07) — Audited `pepbind_core.py` (nested-linear + internal 80/20 cluster-holdout `fit_monotone_sim`, `predict_monotone_sim`, `scale_mode="signal_sd"` outer & inner fold isolation), `run_v04_qpisa_polish.py`, `build_v04_ptyrvar_splits.py`, `SPLIT_PROTOCOL.md`, `split_hashes.json`, and `run_v04_ptyrvar_dev.py`. **ZERO bugs found; zero re-runs needed.**

---

### `v0.4` Summary Across Both Validated Biological Systems (`DEV` Only)

1. **Primary Story — `qPISA 2024` (`PXD042089` `Hs_DPP4` vs `Ce_DPF3`, `DEV N = 18,709` / `8mer_ge10 N = 13,085`):** **`AUDIT 1 READY`**
   - **Verbatim Published Mirage Reproduced:** On Gudipati et al.'s `pmin(y, 0)` clamped turnover (`nocov`), 3-position OLS `adj_R2` jumps `0.60663 -> 0.70519` (`+9.86%`, `Hs_DPP4`) and `0.49058 -> 0.63029` (`+13.97%`, `Ce_DPF3`), whereas purely additive `SIM_1D` achieves `0.7113` (`Hs_DPP4`) and `0.6968` (`Ce_DPF3`, `0.7175` `+cov`), crushing `OLS+Pair` (`0.6725` / `0.5940`) and collapsing `Ce_DPF3`'s claimed `+13.97%` epistasis to `+0.090–0.108%`.
   - **Clean Empirical Nulls & Signal-SD Replicate Control:** Removing `log2_noenz` self-conditioning yields null `no_enzyme` controls (`no123_vs_no456_8mer_ge10` `n_sig_u=0`, `min_p=0.2475`, `dR2_u=-0.00126`; `no135_vs_no246` `n_sig_u=0`, `dR2_u=-0.00051`/`-0.00046`). Under `scale_mode="signal_sd"` (dividing residuals by noiseless training-fold `sd(yhat)`), **all 8 within-enzyme biological replicate `dd` tests** (`Hs_DPP4 r1..r3`, `Ce_DPF3 r1..r3`) produce `dR2_unif <= 0` (`-0.00863` to `-0.00059`).
   - **Invariant Evolutionary Pocket Rewiring (`Hs_DPP4` vs `Ce_DPF3` `dd`):** Survives both `signal_sd` and common-pool `no1..6` baseline (`6mer_common_signal_sd` `+0.02860`, `8mer_ge10_matched_signal_sd` `+0.00910` with `4` FWER pairs, `8mer_ge10_common_raw` `+0.01527`, `8mer_ge10_common_signal_sd` **`+0.02947`**, beating `361-Cell` by `+0.02113 [0.00647, 0.03957]`), preserving exact structural drivers (`P2:P1` `KL`/`KV`/`LS`, `P1:P1'` `GS`, `P1:P2'` `GE`, `P2:P6'` `KE`/`QE`).

2. **Second-Modality Cross-Enzyme Generalization — `Li & Shah 2023` (*eLife* `82345` `pTyr-Var` Tyrosine Kinases + SH2 + `4G10`, `DEV N = 3,331`, `C = 883`, `N_eff_rho01 = 1,470.9`, `PASS_CP0`):**
   - **Upgraded `fit_monotone_sim` Eliminates Small-$N$ Overfitting:** Adding nested-linear Ridge + internal 80/20 cluster-holdout early stopping and `p/N_act` kurtosis regularization clears all 7/7 `pepbind_v01_gate.py` synthetic panels (`Panel 5 = 0.000`, `Panel 6b lk = 0.92`) and lifts `SIM_1D` cleanly across `pTyr-Var` (`c-Src 0.4814` vs `OLS 0.4141`; `Fyn 0.4493`; `Hck 0.5507`; `c-Abl 0.3281`; `FGFR1 0.3474`; `SH2/c-Src 0.2606`), with `15-rep` cluster sign-flip calibration nominal (`1/15`).
   - **Cross-Modality Specificity Spectrum:** Close paralogues (`c-Src vs Fyn`, `FGFR1 vs FGFR3`) show null `dd`; diverged kinases (`c-Src vs c-Abl` `+0.00848`, `c-Src vs AncSZ` `+0.00965`, `c-Src vs FGFR1` `min_p=0.01198` `P+2:P+3`) show moderate rewiring; SH2 reader (`c-Src SH2` `dR2_u=+0.01624`, `Grb2` `+0.00932`, `SHP2-C` null `-0.00015`) and pan-pTyr antibody `4G10` (`dR2_u=+0.01394`, `P-1:P+1` electrostatic complementarity) demonstrate enzyme vs non-catalytic reader vs antibody generality.

3. **Fast-Killed Tracks (Unchanged):** Arm A-1 (`Sarkizova 2020`, 0/6 alleles) & Arm A-2 (`PXD046825 B44`, 0 hits) remain `FAST-KILLED`.

- **Next Action:** Track `16_weft_pepbind` is ready for O.J.R. sign-off to freeze commit and submit [`HANDOFF_16_WEFT_PEPBIND_AUDIT_1.md`](../../../docs/audit/HANDOFF_16_WEFT_PEPBIND_AUDIT_1.md) to Claude Fable for `AUDIT 1` (`DEV` verification; `VAL_DEV` and `VAULT_FINAL` remain sealed).

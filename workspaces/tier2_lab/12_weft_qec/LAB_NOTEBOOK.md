# Lab Notebook — Track `12_weft_qec` (`WEFT-QEC`)

> **Scope:** Track-exclusive lab notebook for `12_weft_qec` (concurrent-safe; root `LAB_NOTEBOOK.md` and `workspaces/tier2_lab/LAB_NOTEBOOK.md` remain untouched during parallel sessions).

---

## Entry 001 — 2026-12-07 — `[12_weft_qec]` Pre-Exec Evaluation & Primal–Dual Möbius Duality

- **Pre-Exec SOTA Check:** Verified 2024–2026 QEC syndrome characterization literature (`Arms et al., arXiv:2512.10814` *"Estimating Detector Error Models on Google's Willow"*; Google Quantum AI `zenodo.6804040` Sycamore 2023 and `zenodo.13273331` Willow 2024/2025; Spitz et al. 2018). Confirmed clean non-audit white space: uncalibrated `p_ijk` moment inversion lacks rare-event FWER calibration under $(1,1,1)$ Poisson skew, collider-free cosmic-ray burst + drift quarantine, 4-detector witness `M_mix2` burst separation, and native $A=3$ (`{0,1,leaked}`) cascade testing.
- **Core Mathematical Discovery (Primal–Dual Möbius Duality):**
  - Standard binary Pauli DEMs are $\mathbb{F}_2$ XOR convolutions ($D = \bigoplus_e X_e \mathbf{1}_{S_e}$), **not** log-linear Gibbs tables. Primal log-linear $\theta_{123}$ is nonzero ($\approx -9.5$) on any purely pairwise XOR triangle and explodes in 2-sample `dd` under 1-body/2-body miscalibration.
  - Applying the exact 8-term alternating-sign Möbius log-ratio in **Walsh–Hadamard dual space** $C = H_8 p$ yields:
    $$-8 w_{123} = \log\frac{C_1 C_2 C_3 C_{123}}{C_{12} C_{13} C_{23}}, \qquad p_{123} = \frac{1}{2}(1 - e^{-2 w_{123}}),$$
    which vanishes identically for any pairwise XOR-DEM regardless of arbitrary 1-body/2-body miscalibration, while **Primal-WEFT** ($2 \times 3^3$ IPF) governs non-XOR ternary leakage cascades (`{0, 1, leaked}`).
- **Decision:** **`GO TO v0.1`** *(with the Primal–Dual Möbius upgrade folded directly into `v0.1`)*

---

## Entry 002 — 2026-12-07 — `[12_weft_qec]` `v0.1` 6-Gate Synthetic Oracle Gate & Internal Integrity Review

- **Hypothesis / Math Upgrade:**
  - Implemented Dual-WEFT Walsh–Hadamard XOR-DEM profile-likelihood engine (`dd_xor2_stratified_batch`) with overflow-safe Schur-complement Newton steps, `u64` C99 bitplane scanner (`bitplane_popcnt.c`), collider-free `(time_block x fixed_width_disjoint_half)` stratification, 2-sample 4-detector witness barrier `quad_mix2_barrier_dd` (anchoring Stim `B`'s shared 4-body `Y4` projection `w123_B` so `M_burst2_dd` separates patch-burst decoys even on `Y4` plaquettes), and exact 4-marginal e-flat `2 x 3^3` IPF + Generalized CMH (`8-df` & `1-df` `(2,1,1)` leakage-cascade contrast).
- **Scripts & Output:**
  - [`scripts/bitplane_popcnt.c`](scripts/bitplane_popcnt.c), [`scripts/weft_qec_core.py`](scripts/weft_qec_core.py), [`scripts/v01_qec_oracle_gate.py`](scripts/v01_qec_oracle_gate.py) -> [`results/v01_qec_oracle_gate.json`](results/v01_qec_oracle_gate.json) (`544.1s`, zero warnings, `all_passed: true`).
- **All 6 Gates (`50` MC replicates/gate, `2,024` triples/rep):**
  1. **Gate 0 (Exact Identity, C99 Parity, & `MDE_80%`):** Max Möbius inverse error `1.25e-16`; C99 bitplane vs `np.bincount` max diff `0`; empirical `MDE_80%` (`FWER<=0.05` over `T=2,024`) at `p=0.005`: `3.69e-4` (`N=50k`), `1.22e-4` (`N=200k`), `3.61e-5` (`N=1M`); at `p=0.010`: `4.50e-4` / `1.63e-4` / `5.69e-5`; at `p=0.020`: `6.78e-4` / `2.66e-4` / `1.03e-4`.
  2. **Gate 1 (Oracle-Fail #1 — `1.35x` Pairwise XOR-DEM Miscalibration):** Primal `2x2^3` `dd` explodes (`FWER = 1.000`, median `max|Z| = 6.21`); Dual-WEFT `dd-XOR2` stays calibrated (`FWER = 0.080`, `4/50`, `binom_p = 0.2396`, pooled `q999 = 11.002/10.828`, `q9999 = 14.763/15.137`).
  3. **Gate 2 (Oracle-Fail #2 — Drift + `0.3%` Cosmic-Ray Bursts + Berkson Collider):** Unstratified Dual-WEFT `FWER = 1.000`, unstratified `k_ijk` `FWER = 1.000`; in-window `W_in == 3` conditioning `FWER = 1.000` (`neg_frac = 0.993`); equal-quantile disjoint-half `FWER = 0.940`; `(time_block x fixed_width_disjoint_half)` Dual-WEFT `FWER = 0.020` (`1/50`, `binom_p = 0.9231`, `q999 = 9.420/10.828`, `q9999 = 12.776/15.137`).
  4. **Gate 3 (Oracle-Fail #3 — Rare `(1,1,1)` Poisson Skew at `p=0.005, N=100k`):** SOTA marginal-null `p_ijk` Wald explodes (`FWER = 1.000`, median `max|Z| = 23.29`); Dual-WEFT `dd-XOR2` holds `FWER = 0.000` (`0/50`, `binom_p = 1.000`).
  5. **Gate 4 (Power + Matched `Y4` Cancellation + SOTA Head-to-Head + `M_mix2_dd`):** Dual-WEFT Power `= 0.840` (median `G2 = 28.0`) on `p3 = 5e-4` with `BG+Y4 FWER = 0.000` (`0/50`, `q999 = 6.050/10.828`); connected-cumulant `k_ijk` Bonferroni `BG FWER = 1.000` and FWER-matched power `= 0.280`; `p_ijk` Wald Bonferroni `BG FWER = 1.000`; `quad_mix2_barrier_dd` separates planted `3`-body (`median dLL = +32.42`, `90%` pass) from `4`-detector patch-burst decoy (`median dLL = -111.24`, `100%` reject; `G2 | D_l=0` median `32.30` vs `4.19`).
  6. **Gate 5 (Ternary `A=3` `{0, 1, leaked}` Multi-Round Leakage Cascade):** Null FPR `CMH-8df = 0.000`, `Leak-(2,1,1)-1df = 0.060`; Signal power (`N=120k, p_1=0.080, p_leak=0.008, p_cascade=0.095`): `CMH-8df = 0.960`, `Leak-(2,1,1)-1df = 1.000` vs `Binarized(->1) = 0.600` (`+0.400` power gain) and `Binarized(->0) = 0.000`.
- **Internal Code/Data Integrity Review:**
  - Agent `qec_integrity_reviewer` ([`69619c71`](conversation://69619c71-ff9a-41b5-8103-8452cc3d9fa8)): verified Walsh–Hadamard Möbius identities (`<1e-13`), BLAS gradient/Fisher vs finite differences (`2.76e-9` / `5.53e-8`), Schur-complement `dd-XOR2` vs SciPy BFGS (`68.5449/68.5449`), ternary `rank=46`/`V8` orthogonality (`<1e-12`), C99 bitplane parity (`0` diff), and zero stratification leakage.
  - Applied 4 fixes: (1) `fit_xor2_profile_mle_batch` negative-`w_fix` fallback raised to `max(0.5, |w_fix| + 0.5)` guaranteeing strict interior `q > 0`; (2) `quad_mix2_barrier_dd` `M_local3_dd` initialized cleanly from nested `(w_null_A, w123_B)`; (3) `bitplane_popcnt.c` guarded `base_s + i*W` against C99 `NULL + 0` UB when `W == 0`; (4) fixed docstring/comment accuracy. Re-ran `v01_qec_oracle_gate.py` in full after fixes (`task-341`, `544.1s`, all 6 gates `PASS`).
- **Decision:** **`PROMOTE TO v0.2` (`DEV` Real-Data Smoke)** — next step: lock disjoint acquisition-run `DEV / VAL_DEV / VAULT_FINAL` in `splits/SPLIT_PROTOCOL.md` with first-line parser guards before touching Google Sycamore (`zenodo.6804040`) or Willow (`zenodo.13273331`) data.


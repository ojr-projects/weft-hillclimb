# Status — `02_weft_fiber` (`WEFT-Fiber`)

- **Track Brief:** [`tracks/02_weft_fiber.md`](../../tracks/02_weft_fiber.md)
- **Triage Tier:** **TIER 1 — `CLIMB NOW`** (`Climbability 8.0 / Upside 8.5`)
- **Current Mode:** `SANDBOX — ACTIVE`
- **Current Version:** `v0.1` *(CLEARED ALL HARD GATES + Internal Review Verified)*
- **Held-Out Vaults (`VAL_DEV` / `VAULT_FINAL`):** `N/A for v0.1 toy theory — MUST lock splits/SPLIT_PROTOCOL.md before touching real v0.2 loci`
- **Last Fresh Internal Code/Data Review:** `2026-12-04` (Subagent `4189159f`: caught & fixed 1 P0 formula $W_0$ omission in Test 0B, 2 P1 deep-tail bidirectional tilting & `exact_dd_2x2` validation/test fixes, 5 P2 edge-case guards; full re-run verified in `v01_boltzmann_results.json`)
- **Open Claude Fable Steers:** `NONE`
- **Key `v0.1` Milestones Achieved:**
  - Built reusable `weft_fiber_core.py` + `bitplane_popcnt.c` (`u64` `AND` + `POPCNT` + cubic IPF + exact $2^3$ / stratified convolution Fisher with bidirectional exponential tilting + exact margin-invariant `dd` + $q=2$ Pythagorean CMI 5-regime split).
  - Uncovered & solved **3 novel genomics-physics confounder traps** (Raw-Protection Sign-Flip Trap, Outer-Flank Collider Amplification of Sliding Nucleosomes, and Equal-Quantile Valley-Straddling Trap on bimodal enzyme heterogeneity).
  - Cleared all `v0.1` gates: `2.43 ms` median `u64` bitplane scan across `19,600` triplets at $N=10\text{k}$; bimodal enzyme-het FWER crushed `1.00 -> 0.00–0.04` via fixed-width `B=20` $\bar m_r$ stratification; `100%` Bonferroni power on planted `+1.5 k_B T` hub at $N \ge 5\text{k}$ (`96.7%` at $N=2\text{k}$) with `0.00` Potts triangle FWER and `0.033` background FWER; `93–100%` power on margin-invariant haplotype `dd`.
  - Verified live `v0.2` real data access (`results/v01_data_access_manifest.json`): corrected `GSE155069` (ChIP-seq) $\to$ **`E-MTAB-9033` / `E-MTAB-9123`** (Sönmezer & Krebs *Mol Cell* 2021), plus **`PRJNA1203351`** targeted `DAF-seq` (`SRR33130343` `UBA1` 184k reads / 79 MB; `SRR33130353`/`SRR33130354` `0.25 uM` vs `1 uM` `SsDddA` phased `NAPA` real enzyme-rate control + haplotype `dd`!), and **`E-MTAB-14663`** (`ONT-SMF` Boulanger & Krebs 2026).
- **Next Concrete Action (`v0.2`):** Lock `splits/SPLIT_PROTOCOL.md` (`DEV` / `VAL_DEV` / `VAULT_FINAL` locus & fiber split protocol), then run `v0.2` real `DEV` pilot on `PRJNA1203351` targeted `DAF-seq` (`0.25 uM` vs `1 uM` `NAPA` experimental enzyme-rate null + phased haplotype `dd`, and `UBA1` multi-kb CRE–CRE–Promoter scan) and `E-MTAB-9033` amplicon SMF.

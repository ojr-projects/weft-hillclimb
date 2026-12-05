# Track 10 (`10_weft_dupguard`) — `UTILITY-ONLY` (Do Not Spin Standalone Track; On Hold, 2026-12-05)

- **Decision (O.J.R., following independent evaluation `347bedae`):** **CLOSED AS A STANDALONE TRACK — RECLASSIFIED AS `UTILITY-ONLY` (DEFERRED / DO NOT BUILD RIGHT NOW).**
- **Scores:** Standalone Climbability **5.5 / 10** | Standalone Upside **2.5 / 10** *(Practical Shared Helper Value: `8.0 / 10`)*
- **Core Triage Reasons:**
  1. **Not a WEFT primitive:** Purely upstream library QC / Kish $N_{\text{eff}}$ / cluster-robust variance; conflates three distinct failure modes (`DAF-seq` endogenous-barcode PCR copies, `PSERM` discrete clonal jackpots, `05_weft_ribo` multi-month batch drift).
  2. **Crowded 2024–2026 incumbents:** Stergachis et al. (*Nat Biotech* 2025) already published natural-UMI deamination dedup for `DAF-seq` (and `Fiber-seq` / Boulanger & Krebs `ONT-SMF` 2026 are PCR-free); `DiMSum` (2020) and `Rosace` (2024) already own DMS bottleneck/overdispersion; `Preseq`, `DADA2`, `CD-HIT`/`MMseqs2`, and `CReSIL` own the rest.
  3. **Identifiability limits:**
     - *Single-molecule fibers:* Governed by $L_{\text{eff}} \cdot D_{\text{KL}}(\delta_{\text{intra}} \| \delta_{\text{inter}}) \gtrless \ln N_{\text{true}}$ — either a trivial $9\sigma$ empty chasm in open `DAF-seq` (`33.9 >> 6.91`, where majority-vote consensus strictly beats Kish weighting) or information-theoretic collapse + state-dependent closed-fiber false merges (`2.75 << 7.60` at $p = 0.05$).
     - *Single-replicate UMI-free discrete libraries (`PSERM` $6^8$):* Provably non-identifiable; neighborhood-smoothness filtering deletes true stereospecific epistasis (`B^perp SKAT`) AND is fooled by real `PSERM Rep 1` jackpots (`FGRRTAAY` 1,270 reads & `YGRRTAAY` 234 reads — Hamming distance 1 apart!).
- **Deferred Shared Helper Scope (Only If Requested Later):** ~150-line helper providing automatic 2-component `NN-RMSE` valley + majority-vote consensus + openness-stratified collision risk diagnostic ($L_{\text{eff}} D_{\text{KL}}/\ln N$) for `02_weft_fiber`, and a replicate-discordance/bottleneck QC report for `06_weft_protdd`.

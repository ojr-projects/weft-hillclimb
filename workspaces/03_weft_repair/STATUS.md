# Status — `03_weft_repair` (`WEFT-Repair`)

- **Track Brief:** [`tracks/03_weft_repair.md`](../../tracks/03_weft_repair.md)
- **Triage Tier:** **TIER 1 — `CLIMB NOW`** (`Climbability 8.0 / Upside 8.5`)
- **Current Mode:** `SANDBOX — ACTIVE`
- **Current Version:** `v0.2` *(Experimental KO Causal Validation [`Petljak 2022`], Small-$N$ Rescue [`Zou 2021`], OK-Seq `RFD` + Xena Expr, & Fresh Internal Review COMPLETE)*
- **Held-Out Vaults (`VAL_DEV` / `VAULT_FINAL`):** `SEALED` (`splits/SPLIT_PROTOCOL.md` locked 2026-12-04; PCAWG `validation`, `nonPCAWG`, `1000G chr18`, `1000G chr20` strictly untouched)
- **Last Fresh Internal Code/Data Review:** `2026-12-04` (Subagent `932b6602` — 3 P1 bugs + 3 P2 upgrades fixed directly in `weft_phys.py` & `v02_*.py`, all 4 scripts re-run cleanly)
- **Open Claude Fable Steers:** `NONE`
- **Headline `v0.2` Breakthroughs (Zero-Peeking Frozen PCAWG `DEV` Templates Only):**
  1. **`Petljak et al. (Nature 2022)` Causal Knockout & Gain-of-Function Validation (`v02_petljak_causal_ko.json`):**
     - **6/6 frozen PCAWG `DEV` `+2..+7` templates replicate** in REV1-intact clones (`(+2,+3)` $Z_1 = +15.79, p = 2\times 10^{-56}, \cos = +0.965$, within-clone bootstrap across 90 clones $Z_{\text{clone}} = +14.12$; `(+6,+7)` $Z_1 = +6.93, \cos = +0.931$; `(+2,+4)` $Z_1 = +6.42, \cos = +0.891$).
     - **Pure endogenous `APOBEC3A` (`A3B_KO`) reproduces the exact 3-way triangle:** `C>G vs C>T` $Z_1 = +12.50, \cos = +0.967$; `C>G vs C>A` $Z_1 = +5.52$; `C>A vs C>T` dead null ($Z_1 = +0.35, \gamma = +0.042 \pm 0.121$).
     - **Symmetric Loss-of-Function (`UNG2_KO`) + Gain-of-Function (`UNG-GFP`) Post-Deamination Routing Proof:**
       - Deleting `UNG2` (`96.6%` forced to `C>T`) shifts `UNG2_KO` total `TCN` positively vs isogenic `WT+A3B_KO C>T`-only ($Z_1 = +3.85, p = 5.9\times 10^{-5}, \cos = +0.621$, cross-arm clone bootstrap $Z_{\text{clone}} = +3.11$; `BT-474 UNG2_KO vs SMUG_KO C>T`: $Z_1 = +3.80, Z_{\text{clone}} = +3.86$) while matching pooled `WT+A3B_KO` ($Z_1 = -1.15, Z_{\text{clone}} = -0.99$, null!) — **9-df WEFT is blind (`T9 = 30.15`), 1-df frozen template nails it!**
       - Conversely, restoring **`UNG-GFP`** in naturally UNG-deficient `BC-1` turns on `C>G vs C>T` ($Z_1 = +2.37, p = 0.0089$) and `C>G vs C>A` ($Z_1 = +2.49, p = 0.0064$) while **reciprocally depleting `C>T`** (`UNG-GFP C>T vs WT C>T`: $Z_1 = -2.07, \gamma = -0.308 \pm 0.149$)!
       - `SMUG_KO` specificity control retains intact `C>G vs C>T` ($Z_1 = +7.76, \cos = +0.881$).
     - **Major Mechanistic Discovery in `REV1_KO`:** Both `BT-474` and `MDA-MB-453` `REV1_KO` clones retain `23.8%` `C>G` (`488` SNVs) AND retain the full `(+2,+3)` `C>G vs C>T` shift ($Z_1 = +3.72, p = 1.0\times 10^{-4}, \gamma = +0.836 \pm 0.225, \cos = +0.726$; `BT-474` $Z = +2.40$, `MDA-MB-453` $Z = +2.19$; `dd vs WT` $p = 0.54$). Thus the `+2..+8` post-UNG2 `C>G` bypass switch is **NOT exclusive to `REV1` alone** — pointing to a shared AP-site `C>G` TLS bypass/extension polymerase grip (`Polζ`/`REV3L`/`POLD3` or redundant Y-family bypass).
  2. **`Zou et al. (Nature Cancer 2021)` Small-$N$ KO Rescue Benchmark (`v02_zou2021_lowdf_rescue.json`):**
     - Across `35` pan-cancer `DEV` (`SBS18`, `MMR_MSI_C`, `MMR_MSI_T`) template pairs on `N = 512–3,176` repeat-masked KO clones: 9-df WEFT finds only **`2/35`** hits whereas zero-peeking 1-df frozen templates recover **`12/35` hits (`10` rescued — `6.0×` more discoveries**, verified by exact within-stratum permutations `perm_null_sd_Z ∈ [0.94, 1.04]`).
     - `ATP2B4` control cleanly gives **`0/11` false positives** across `MMR_MSI` (`0/6`) and non-`C>A` `SBS18` (`0/5`), while its `72.5%` `C>A` fraction genuinely recovers ambient-O2 iPSC culture `SBS18` at $N=305$ (`Z = +3.83`)!
  3. **PCAWG `DEV` OK-Seq `RFD` Leading vs. Lagging + Xena Expression (`v02_pcawg_dev_rfd_and_expr.json`):**
     - After empirically confirming APOBEC's `1.49×` lagging-strand bias, `(+2,+3)` `C>G vs C>T` and `C>G vs C>A` replicate **identically on both lagging (`Z1 = +17.06, cos = +0.951`) and leading (`Z1 = +11.82, cos = +0.982`) templates** (`HeLa` lag-vs-lead `dd` $p = 0.154$; `HeLa+GM` consensus $p = 0.326$), ruling out lagging-strand-only Okazaki processing and confirming pure `3'->5'` template-strand bypass polarity.
     - PCAWG `DEV` Xena RNA-seq has only `n = 11` APOBEC donors (severely underpowered, all $p > 0.05$; reported honestly).
- **Next Concrete Action (`v0.3` / Stone's Throw Pause -> Self-Submission for `AUDIT 1`):**
  1. Run a crisp **Stone's Throw check** (`<= 1` focused iteration on `DEV` only): check whether the `(+2,+3)` `C>G` bypass motif also appears in non-APOBEC `C>G` (`SBS5 C>G` / `SBS13 VCN` / `Polζ`/`REV3L` signature) or if we are ready to freeze `v0.2` and write **`docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_1.md`** for Claude Fable **`AUDIT 1`** (before unsealing `VAL_DEV` PCAWG `validation` + `chr18`!).

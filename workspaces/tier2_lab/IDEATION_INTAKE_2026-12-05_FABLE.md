# Tier-2 Intake: 11 candidate hills from the Claude Fable ideation pass (2026-12-05)

**Status:** `INTAKE / UNTRIAGED`. Nothing here has been run. Filed at O.J.R.'s request for the Tier-2 lab to triage, gate or kill.

**Read this first.** The pass ended with a negative overall verdict: every candidate is partly or mostly scooped, and no headline claim was rated above about 15% to survive held-out testing. They are filed anyway because each has a cheap, sharp 48 h falsification gate, and three of them test something nobody else appears to have done. Do not treat any of these as pre-approved; expect most to die at the gate.

## How this list was made

- Seven review agents read `weft-hillclimb`, original `WEFT`, `eccdna_investigation`, `weft-chimera`, `weft-microbe`, `weft-epidemiology`, the older sibling repos (Comsequent, HASTUR, Hassering, sentromap), and `phylogenetic_motif_footprinting` (famfoot, branch `origin/footprinting-expansion`). One agent surveyed 2026 preprints.
- Ideas were written by the lead from those reports, then each was given to an independent agent for prior art, data feasibility, failure modes and scoring.
- **Gaps:** the reviews of `weft-phase` / `weft-scalefree` and of `weft-audit` were lost to model safeguard stops, so nothing below draws on weft-phase's numbers or weft-audit's kill reason. No candidate was tested on data. famfoot's instance windows are not on this machine (Mac / AWS box / S3).
- **Citations are agent-sourced.** Most were read as abstracts or search snippets, some from memory. Read the paper before relying on any of them.

## Scores and recommended triage

Scores follow the lab convention (Climbability / Upside, each out of 10). IDs are provisional; the lab assigns track numbers.

| ID | Candidate | Climb. | Upside | P(headline survives) | Recommended triage |
|---|---|---:|---:|---|---|
| `F01` | Polymerase barcode (strand-polar downstream footprint) | 7.0 | 5.0–7.0 | 12% (narrow claim 40%) | **RUN 48 h GATE** |
| `F02` | Cluster famfoot motifs by dependency structure (O.J.R.'s idea) | 5.0 | 6.0 | 10% | **RUN 48 h GATE** (needs famfoot data) |
| `F03` | Dependency layer / DNA-read vs RNA-read census on famfoot | 5.0 | 5.0 | 10–15% (census 35%) | **RUN 48 h GATE** (needs famfoot data) |
| `F04` | E-site/A-site allostery from Ribo-seq | 6.0 | 7.0 | 10% (non-allosteric term 40%) | **ROUTE** into `05_weft_ribo` audit prep |
| `F05` | Repair as a fossil 3D contact map | 5.0 | 7.0 | 12% | **ROUTE** to `juncmech` as a control |
| `F06` | RNA base-triple atlas from exact three-body covariation | 6.0 | 5.0 | 15% | Gate only if spare capacity |
| `F07` | Discrete ribosome types from single-molecule rRNA modification | 5.0 | 5.0 | 30% for any clear answer | Gate only if spare capacity |
| `F08` | Chromatin timestamp on germline mutations | 5.0 | 6.0 | 10% (weaker claim 25%) | **OUT OF SCOPE** here (nucleosome phasing, `weft-phase`) |
| `F09` | Mechanical law of germline mutation / mutator hunting by parity | 6.0 | 5.0 | 10% / 5% | **DROP**; keep the chr18 afternoon check |
| `F10` | Protein–DNA recognition code from autoregulated families | 5.0 | 3.0 | 10% | **DROP** unless it beats the 2020 TetR benchmark |
| `F11` | Independent-origin contrasts for M. tuberculosis drug susceptibility | 4.0 | 3.0–6.0 | 10% | **DROP** |

---

## `F01` Polymerase barcode

- **Hypothesis.** The reverse-complement-odd part of the downstream `(+2,+3)` pair interaction is a readable footprint of the translesion polymerase that wrote a mutation class. Extends `03_weft_repair`.
- **Prior art.** The headline deliverable is taken: Hwang et al., *NAR* 2025 (427 genomes, about 40 isogenic TK6 knockouts) report the SBS5/SBS40-like background drops in Pol ζ (`REV3L`) knockouts. Spisak, de Manuel & Przeworski (bioRxiv, Aug 2025) argue the same from a different angle. No paper was found that splits downstream context into RC-even and RC-odd parts or uses it as a polymerase readout, so the method is open.
- **What is left to claim.** Telling Pol ζ from Pol η/κ inside human tumours, which knockouts cannot do. This also explains the `03` loose end (`cos = +0.90` between SBS5 T>G and the APOBEC bypass switch) as shared use of one polymerase.
- **Main risk.** Strand-bias and homopolymer filters in variant callers are strand-directional and depend on downstream bases. They could manufacture an odd component, which would also explain the cohort shrinkage (0.93, 0.82, 0.64). Second risk: k-mer opportunity in the callable territory.
- **48 h gate (data on disk).**
  1. Recompute the `(+2,+3)` odd component before and after pentanucleotide opportunity normalisation in the callable mask, with an additive per-position baseline nested inside.
  2. Oracle-fail: odd must be about zero for simulated mutations placed at matched trinucleotide rates in the same mask.
  3. Recompute under two independent call sets or filter strata, and in a second cohort.
  4. If it survives, the odd component must move in TK6 `REV3L` knockout versus wild type.
- **Kill if** the odd component is caller-dependent, cohort-labile, or present in the simulated null.
- **Power note.** About 10^4 mutations of one substitution class per footprint (agent's rule of thumb). Kucab 2019 potent-agent arms qualify; most Zou 2021 knockouts do not.

## `F02` Cluster famfoot motifs by dependency structure

- **Hypothesis.** How positions within a binding site depend on one another is a signature of the recognition mechanism, conserved across motifs with unrelated consensus sequences, so clustering on dependency fingerprints groups elements by mechanism.
- **Prior art.** Narlikar & Hartemink 2006 predicted binding-domain class from site k-mers alone at 87% (six eukaryotic classes); that is the bar. DREAM5 (Weirauch 2013) found weight matrices match dependency models for over 90% of factors. Family-specific shape readout is established on eukaryotic SELEX (Yang 2017; Zhou 2015). "Dependency structure is a fold signature" is open but weakly placed. The RC-odd component is the only clearly new angle.
- **Main risks.** GC differences between phyla create coupling at every separation, so clusters recover taxonomy. Effective N is about the number of genera (median 19). Window selection on dyad density plants coupling at exactly the palindrome gap.
- **Variants.** Run (1) only. (1) Separation-spectrum fingerprint: pool all pairs at separation `d`, project onto WC / identity / mirror / RC-odd. (2) Cluster-then-pool: circular. (3) Supervised family prediction: this is the metric for (1). (4) Fold-level conservation: reduces to (3). (5) Evolutionary co-substitution: near-zero power for protein sites.
- **48 h gate.** On the 1,762 elements with at least 100 sites: compute the separation spectrum residualised against a genus-stratified column shuffle; permute at instance level inside genus strata only. Compare held-out binding-family prediction (held out by orthogroup and clade) with and without the fingerprint, against weight-matrix features plus phylum mix, GC and genus count.
- **Oracle-fail.** On sequences simulated with independent columns along the real genus tree, a naive pooled permutation must flag false significance and the stratified test must not.
- **Kill if** AUC gain is zero or less, or the fingerprint predicts phylum better than family, or the signal vanishes after masking the seed dyad separations.
- **Blocker.** Needs `motifs.pwm.jsonl` member windows plus genus labels from the famfoot run outputs.

## `F03` Dependency layer and read-mode census on famfoot

- **Hypothesis.** Pair interactions per element classify it as structured RNA (Watson–Crick/GU covariation, G-U over A-C asymmetry giving the strand), dimeric protein site, or strand-directional element, yielding a tree-wide census of DNA-read versus RNA-read regulation.
- **Prior art.** Discovery of structured RNAs upstream of homologous gene families is the Breaker/Weinberg method (Weinberg 2010, 2017; NAR 2024), with a phylogenetic null in R-scape. Dinucleotide and BaMM models cover dependency in protein sites. A census at 37,500-species scale was found only in partial form.
- **Main risks.** famfoot's 30 bp windows cannot hold a 70–200 nt riboswitch; the RNA arm needs 150–250 nt re-extraction, which approaches rebuilding CMfinder. With 19–100 genera, a pair test over about 400 pairs needs near-perfect covariation. Per-element scans near the seed are uninterpretable (selection on dyad pairs; 8 invariant seed columns).
- **48 h gate (positive-control benchmark).** Elements overlapping Rfam riboswitch or T-box hits (TPP, FMN, cobalamin, SAM-I, lysine, glycine, T-box; at least 50 genus-independent instances) versus curated palindromic operators (LexA, ArgR, TetR, LacI family). Re-extract about 200 nt. Score the Watson–Crick and G-U/A-C tests against R-scape with tree-based nulls and against a trivial palindrome-score-plus-terminator classifier.
- **Pass:** at least 50% of riboswitch elements called with correct strand, at most 10% of operators called RNA, and at least 10% of elements beyond what R-scape finds. **Kill if** recovery is under 30%.
- **Fallback.** Pooled-class variant on the roughly 4,000 operator candidates with subfamily stratification; this merges into `F02`.

## `F04` E-site/A-site allostery

- **Hypothesis.** The non-adjacent `(−2,0)` coupling in `05_weft_ribo` is in-vivo evidence for the allosteric three-site model.
- **Prior art.** The debate is unresolved in vitro and no in-vivo evidence was found. Gobet et al., *PNAS* 2020 already fitted E:P, P:A and E:A terms in mouse liver. Kasari et al. 2019 depleted eEF3 in yeast and reported no codon-specific E-site stalling. Gapped `(i, i+2)` codon-pair bias was tested across genomes and found absent; drop that extension.
- **Main risks.** Cycloheximide binds the E site with deacylated tRNA and shifts codon enrichment at all three sites. A condition-dependent mix of 21-nt and 28-nt footprints breaks the conditional-binomial cancellation.
- **Why it is routed, not gated here.** These are artefact checks on `05`'s headline blind finding and belong in its `AUDIT 1` preparation:
  1. Refit the E:A synonymous term separately for 21-nt and 28-nt reads, and for cycloheximide versus drug-free datasets.
  2. Shift A-site assignment by ±1 codon and see whether the term follows.
  3. Rerun the eEF3 contrast with the P:A synonymous term as negative control.
- **Kill if** the term collapses in length-pure or drug-free data, tracks the offset, or moves no more than P:A.

## `F05` Repair as a fossil contact map

- **Hypothesis.** Templated-insertion sources are sequence that was physically nearby at repair, so junction-to-template pairs record 3D contacts.
- **Prior art.** Proximity guides partner choice is published (Engreitz, Agarwala & Mirny 2012; Sidiropoulos et al. 2022, about 2,700 genomes). Templated-insertion chains and threads are characterised (Li et al. 2020). Only the narrower template-source claim is open.
- **Main risk.** Copy number: amplified DNA wins the template search and has the highest Hi-C contact with itself. No matched Hi-C exists for the open tumour cohort. The amplicon-ordering test is near-circular with short-read amplicon labels.
- **48 h gate.** Long-range (over 10 kb) templated inserts of 12 bp or more; decoys matched jointly on distance, local copy number, mappability and compartment or replication timing; paired per-sample test with sample-level permutation; an unmatched decoy arm must show a large spurious effect.
- **Routing.** The matched-decoy design is also the missing control on `juncmech`'s confirmed same-amplicon result (OB-P1/P2), which was never copy-number matched.

## `F06` RNA base-triple atlas

- **Hypothesis.** `01_weft_skeleton`'s irreducible `D_3` marks base triples and tertiary contacts across Rfam.
- **Prior art.** Triple covariation: Gautheret, Damberger & Gutell 1995; Akmaev, Kelley & Stormo 2000 (phylogenetic three-way statistic); CaCoFold-R3D (2025) concedes covariation inside 3D motifs is weak. A calibrated exact three-body catalogue with a mixture test appears unclaimed.
- **Main risks.** Many triples do not covary (A-minor adenines are near-invariant). Within-stratum permutation is not a phylogenetic null. Perhaps 20–40 families have both depth and structure (agent's guess), dominated by rRNA.
- **48 h gate.** About 12 families with structures, tRNA excluded. Rank triples by `D_3`; compare AUPRC against a "one strong pair plus best third edge" baseline, CaCoFold triplets and plmDCA. Simulate each family's tree under a fitted pairwise-only Potts model with alignment noise.
- **Kill if** `D_3` does not beat best-edge on held-out families, or simulated false positives exceed about 10% of top calls.

## `F07` Discrete ribosome types

- **Hypothesis.** `WEFT-Secant` (mixture versus synergy) on single-molecule rRNA modification calls decides whether partial modification reflects discrete ribosome subpopulations.
- **Prior art.** Bailey et al., *eLife* 2022: undermodified classes in yeast, only after perturbation. Ettenger & Fleming 2026: local clustering in human cells, which argues against global types. No formal mixture test found.
- **Main risk.** A per-read quality factor is mathematically the same as a two-component mixture of independent sites. No raw signal and no unmodified human rRNA control are public.
- **48 h gate.** Ettenger Zenodo BAMs (7.8 GB): per-read binary vectors over variable sites plus about 50 known-unmodified sentinel positions, full-span reads only; fit rank 1–3; regress class membership on sentinel false-positive rate and read quality.
- **Kill if** rank-2 structure collapses once sentinels or quality are controlled. If it survives, confirm the test detects the known Nop58-depletion class in Bailey's data.

## `F08` Chromatin timestamp on germline mutations

- **Out of scope for this repo** (nucleosome phasing belongs in `weft-phase`). Recorded for completeness.
- Pooled germline 10 bp periodicity is published (Pich et al. 2018). The parent-of-origin split is open but underpowered (about 10–20k maternal phased de novo mutations) and confounded by Alu periodicity. A chrX-versus-autosome contrast on rare variants is the only powered design.

## `F09` Mechanical law / mutator hunting by parity

- **Drop as a track.** Shape models of germline mutability are published (Liu & Samee, *NAR* 2023). The three mechanics terms are probably proxies for strong/weak content and step class. Only about 5–8 species have enough rare variants.
- **Keep one item:** the chr18 A>C excess in GC-poor megabases (original WEFT) against a replication-timing track. Rated a one-afternoon check with about 40% odds of a clean explanation.

## `F10` Recognition code from autoregulated families

- **Drop unless step one beats the published benchmark.** *NAR* 48:12604 (2020) paired 197,000 TetR regulators with their own upstream regions, ran coupling analysis between 14 helix columns and 8 half-site positions, and validated 29 of 30 by footprinting. Effective N is about one per element, and mis-pairing (about 40%) is clade-clustered. This is also famfoot's own deferred Phase 2 item.

## `F11` M. tuberculosis independent-origin contrasts

- **Drop.** Convergence-based association is shipped tooling (phyC, treeWAS, hogwash with a continuous test). The heritability (36–96%) and regulatory hits are published on the same collection (CRyPTIC 2022). Non-catalogue sites with enough independent origins number in the tens.

---

## Checks on existing tracks surfaced by this pass

These came out of the feasibility reviews and bear on work already done. They are observations for O.J.R. and the track owners, not audit steers.

1. **`03_weft_repair` (promoted):** the odd component has not been recomputed under independent variant call sets. See the `F01` gate, step 3.
2. **`03_weft_repair` wording:** a random pair interaction is already 6/9 = 67% RC-even by dimension count. "Germline is 72–95% even" should be read against 67%; the APOBEC result (about half odd against a 33% chance level) is unaffected.
3. **`05_weft_ribo` (unaudited):** the three `F04` checks.
4. **`juncmech` Option B:** copy-number-matched decoys, per `F05`.

## What was deliberately not proposed

Anything in the TRIAGE §3 graveyard; TFBS/enhancer grammar; fixed-offset RNA stems; observational epistasis in clonal cohorts; model audits; CRISPR real data; eccDNA rotational phasing (published: Zabala et al., bioRxiv Oct 2026); Hassering's "unexplained" elements (superseded by famfoot per O.J.R.).

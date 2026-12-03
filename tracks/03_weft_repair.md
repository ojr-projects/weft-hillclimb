# Track 03 — `WEFT-Repair`: Causal `SBS2 vs SBS13` `+2..+8` Downstream Epistasis & Low-df $V_4$/DNA-Shape Small-$N$ KO Rescue

- **Triage Verdict:** **TIER 1 — `CLIMB NOW`** *(Scoped strictly to Mystery B + Low-df Biophysical Projection + 2-hour Diagnostic Kill Gate A-0 on Mystery A; Short-Read gnomAD Mystery C is DROPPED!)*
- **Scores:** Climbability **8.0 / 10** | Upside **8.5 / 10**
- **Origin:** Salvaged & sharpened from `WEFT v1` (`SBS2 vs SBS13`), `weft-forensics` (`Petljak ΔUNG`, `NanoSeq`), and `weft-chimera` ($V_4$ algebra) (Hill 6)
- **Strict Scope:** Strictly non-audit; zero CRISPR; pure mutational biology + low-df Amari subspace math.

---

## 1. Core Mathematical Breakthrough (Exact $V_4$ Split & Low-df Biophysical Subspace Rescue)

For any anchored offset pair $(i, j)$, WEFT's double-centered $4\times 4$ log-linear interaction tensor $\hat\theta_{ij}$ lives in the **9-df zero-marginal subspace** $\mathcal{V}_2 = \mathbb{R}_0^3 \otimes \mathbb{R}_0^3$.

### A. Exact Orthonormal Klein-Four $V_4$ Basis ($\mathcal{V}_2 = \mathcal{V}_2^{\text{diag}}(3\text{ df}) \oplus \mathcal{V}_2^{\text{off}}(6\text{ df})$)
Using $V_4$ characters $\chi_R = (+1,-1,+1,-1)$ (R/Y), $\chi_S = (-1,+1,+1,-1)$ (S/W), $\chi_K = (-1,-1,+1,+1)$ (K/M), the 9 tensor products $e_{\alpha\beta} = \frac{1}{4}\chi_\alpha \otimes \chi_\beta$ split orthogonally into:
- **3-df Diagonal (Symmetric Pairing) Sector** $\mathrm{span}\{e_{RR}, e_{SS}, e_{KK}\}$:
  - *Correction to `weft-chimera`:* `WC`, `Direct/Mirror`, and `R-R/Z-DNA` are **NOT** 4 orthogonal subspaces—they live inside this **3-df** sector! Specifically, $v_{\text{id}} = \frac{1}{\sqrt{3}}(+e_{RR}+e_{SS}+e_{KK})$ and $v_{\text{WC}} = \frac{1}{\sqrt{3}}(-e_{RR}+e_{SS}-e_{KK})$ are strictly orthogonal, while H-DNA R-R vs Z-DNA R-Y are $\pm e_{RR}$ separated by anti-diagonal vs odd-parity geometry.
- **6-df Off-Diagonal (Asymmetric / Strand-Polar) Sector** $\mathrm{span}\{e_{RS}, e_{SR}, e_{RK}, e_{KR}, e_{SK}, e_{KS}\}$:
  - Captures **5'→3' directional step chemistry and strand-specific enzyme contacts** (directly where `SBS2 vs SBS13` `(+2,+3)` lives: `TT` $-0.35$, `GT` $+0.27$, `AT` $+0.19$!).

### B. Double-Centered Biophysical DNA-Shape / Stacking Projection ($4\text{–}6\times$ Small-$N$ Rescue)
Any sequence-determined dinucleotide energy or 3D DNA-shape observable $f(a,b)$ (SantaLucia $\Delta G^\circ$ stacking, Roll, HelT, Slide, MGW, ProT) has an exact Hoeffding interaction residual $f_{ij}^\perp \in \mathcal{V}_2$. Orthonormalizing $d \in \{1,2,3\}$ zero-peeking prior templates into $B \in \mathbb{R}^{9 \times d}$ and projecting $\hat\theta_{ij}$ with its exact null IPF Fisher covariance $\Sigma_{ij}$ yields:
$$T_{\text{phys}}(i, j) = \hat\theta_{ij}^\top \Sigma_{ij}^{-1} B \big(B^\top \Sigma_{ij}^{-1} B\big)^{-1} B^\top \Sigma_{ij}^{-1} \hat\theta_{ij} \sim \chi^2_d \quad (d \ll 9).$$
- Compressing $9\text{ df} \to 1\text{ df}$ cuts the FWER threshold over 378 pairs from $\chi^2_9 \approx 32.5$ to $\chi^2_1 \approx 14.5$ (**$2.4\text{–}3.0\times$ smaller $N$**).
- Evaluating a **pre-registered frozen 1-df PCAWG transfer vector** over the targeted `+2..+8` window (21 pairs) drops the threshold to $\chi^2_1(0.05/21) \approx 9.4$ (**$4\text{–}6\times$ smaller $N$**), turning `N = 1k–5k` experimental repair-KO clones (`Petljak 2022`, `Zou 2021`) from blind ($<15\%$ power) to decisive ($>80\%$ power)!
- **Kirchhoff Rank-12 Flow-Conservation Whitening (from `weft-phase` `v0.1`/`v0.2`):** When pooling or jointly testing overlapping adjacent dinucleotide / DNA-shape steps across `+1..+8`, the 16 dinucleotide indicators satisfy 3 exact flow constraints ($\sum_a I_{ab}(t-1) = \sum_c I_{bc}(t)$), leaving **exact rank 12** (`weft-phase` empirically measured `1.33×–6.91×` Fisher gain with exact `λ = 1.005` calibration!). Use exact rank-12 eigenspace whitening for multi-step biophysical aggregates rather than rank-deficient 16-channel covariance.

---

## 2. Unsolved Biological Mystery (Zero Overlap with Buisson/Langenbucher)
- `WEFT v1.0` discovered a massive **`SBS2 vs SBS13` downstream pairwise divergence at `+2..+8`** (`(+2,+3)` $G^2 = 838.5$, `P >= 0.95` tumors $G^2 = 1{,}010.0$, non-hairpin `TCA` $G^2 = 161.9$, 8/9 pairs replicating in external WGS at $r = 0.89$).
- Upstream deamination hairpins (`(-3,+1)`, `(-4,+2)`) cancel cleanly ($G^2 = 8$). **Zou et al. (*Nat Cancer* 2021)** claimed UNG uracil clearance is "sequence-context-independent" at trinucleotide resolution; **Petljak et al. (*Nature* 2022)** proved UNG + REV1 convert uracil to SBS13, but did **not** discover or explain a `+2..+8` downstream pairwise routing switch!
- In C-strand coordinates, a DNA polymerase traversing the C-template (3'→5') reads `+8 → +2` **immediately before** hitting the uracil/AP site. We can causally pinpoint whether **`UNG2` excision**, **`REV1`/Pol$\zeta$ AP-site bypass**, or **`A3A` vs `A3B` mixture** drives `+2..+8`!

---

## 3. Hillclimb Trajectory (`v0.1 → v0.3`)

- **`v0.1` — Zero-Download Day-1 Dissection on Already-Cached PCAWG/nonPCAWG (`~/data/weft_shared/`):**
  1. **Implement `weft-phys` projector** (`V_4` 3-df diag $\oplus$ 6-df off-diag + SantaLucia/DNA-shape 1–3 df projection); verify null calibration ($\text{FWER} \le 0.05, \lambda \in [0.95, 1.05]$) and $2.5\text{–}5\times$ synthetic power rescue.
  2. **Dissect cached PCAWG `SBS2 vs SBS13` (`+2..+8`):**
     - Project onto `V_4` (diag vs off-diag) & DNA-shape/stacking (`Roll/HelT/MGW/ProT/\Delta G^\circ` at `+1..+4`);
     - Stratify strictly by **`YTCA` (A3A-dominant) vs `RTCA` (A3B-dominant)** to rule out A3A/A3B mixture immediately!
     - Test **replication-fork directionality (`RFD` leading vs lagging strand)**, **transcription strand asymmetry**, and **tumor `UNG` / `REV1` / `SMUG1` / `POLQ` expression** (PCAWG/TCGA).
  3. **2-Hour Kill Gate A-0 on Mystery A (`SBS5` + Already-Local `1000G chr22`, Strictly 6-Class Stratified!):**
     - *Upgrade from `weft-audit` Habitat #2 (`v2`):* On local `1000G chr22` (`25.24M` accessible bases), `weft-audit` already proved **16/32 pairs are FWER-significant strictly beyond 9-mer `Baymer` + GC/CpG** with **palindromic strand symmetry at `±5..±8`** (`[-5,-3]`, `[+3,+5]`, `[-5,-4]`, `[+4,+5]`, `[-7,-6]`, `[+7,+8]`), and splitting by the **6 pyrimidine mutation classes (`C>T`, `C>A`, `C>G`, `T>C`, `T>A`, `T>G`)** boosted OOF signal **`1.69×`** (led by `C>A`, `C>G`, `T>A`)!
     - Therefore: (a) re-run cached PCAWG `SBS5` vs local matched controls **strictly split by the 6 mutation classes AND stratified by all 16 `NCN`/`NTN` trinucleotides (`--strata`)**, non-CpG only, matched on 50-bp GC + `umap k50 == 1.0` + RepeatMasker; AND (b) project local `1000G chr22`'s `±5..±8` palindromic pairs (`C>A`, `C>G`, `T>A`) onto our 1–3 df $V_4$/DNA-shape/stacking subspace to test whether universal B-DNA mechanics explains those `±5..±8` interactions!
     - *Kill Gate:* If 6-class + 16-tri-stratified `SBS5` collapses below FWER $< 0.01$ or loses $> 50\%$ of $\mathrm{KL}_2$, document the `SBS5` pooling artifact and focus Mystery A's biophysical dissection purely on `1000G` germline `±5..±8` (before ever downloading `NanoSeq`).
- **`v0.2` — Causal Experimental KO Validation (`Petljak 2022` `WT` / `ΔUNG` / `ΔREV1` / `ΔA3B` + `Zou 2021` BER/MMR KOs):**
  - **Clever `ΔUNG` Zero-SBS13 Design (Zero Peeking — Frozen PCAWG `Δθ_(+2,+3)` 1-df Template):**
    - *Test B1 (WT Positive Control):* `Petljak WT` `SBS2` vs `SBS13` projected onto frozen PCAWG `Δθ_(+2,+3)` ($p < 0.01$, same sign).
    - *Test B2 (Causal Routing Proof):* Compare **`ΔUNG` total `TCN`** (all forced into C>T) vs **`WT` SBS2-only** AND vs **`WT` pooled (SBS2+SBS13)**. If `+2..+3` is a true post-deamination routing switch, **`WT` SBS2 $\neq$ `ΔUNG` total** with the exact PCAWG sign, while **`ΔUNG` total $\approx$ `WT` pooled**! Compare against **`ΔREV1`** to separate UNG excision from REV1 bypass, and **`ΔAPOBEC3B`** to prove pure A3A drives it!
  - **Low-df Rescue Benchmark on `Zou 2021` KOs (`OGG1`, `UNG`, `MLH1`, `MSH2`, `MSH6`, `PMS2`, `EXO1`, `N = 1k–5k`):** Test whether 1–3 df biophysical projections recover pan-cancer-replicated `SBS18`/MMR interactions missed by 9-df WEFT.
- **`v0.3` — Frozen Held-Out Confirmation:** Lock templates on `DEV` (PCAWG discovery / odd chroms / subset of clones) and confirm once on held-out `TEST` (non-PCAWG / even chroms / held-out cell lines + TCGA expression) before self-submitting to Claude Fable.

---

## 4. Fatal-Flaw Fences & Explicitly Dropped Piece
- **DROPPED (`Mystery C`):** Short-read gnomAD v4 / 1000G germline indel Non-B vs-background is **explicitly dropped** (killed by McGinty & Sunyaev *NSMB* 2023 Illumina polymerase-stalling artifacts + crowded Makova/Georgakopoulos-Soares space).
- **Clone-$N$ Risk in `ΔREV1`:** Mitigated by clone-stratified pooling + 1-df frozen transfer vector (needs only $N \approx 800\text{–}1{,}500$ `TCN` SNVs for 80% power) + high-$N$ PCAWG/TCGA `UNG`/`REV1` expression & `RFD` stratification.
- **A3A vs A3B Mixture Confounder:** Directly ruled out on Day 1 via `YTCA`/`RTCA` stratification and `Petljak ΔAPOBEC3B` clones.

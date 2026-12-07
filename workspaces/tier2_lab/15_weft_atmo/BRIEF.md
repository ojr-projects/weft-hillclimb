# Track 15 — `WEFT-Atmo`: Vertical-Column Primitive-State Bilinear Couplings & Atmospheric Regime `dd`

- **Triage Status:** **`STARTER / PENDING TIER-2 PRE-EXEC EVALUATION`** *(Intake: [`IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md`](../IDEATION_INTAKE_2026-12-07_BILINEAR_QEC.md). Per `AGENTS.md` §1, run a brief pre-exec evaluation check on 2024–2026 severe-convection / vertical-sounding statistical SOTA and `IGRA v2` / `NOAA SPC` download sizes before running `v0.1`!)*
- **Strict Scope & Seal Discipline:**
  - **Strictly non-audit (`AGENTS.md` §2.1):** **ZERO `GraphCast`/`Pangu`/`GenCast`/IFS forecast-residual auditing.** Scope is strictly **model-free atmospheric physics discovery**: calibrated vertical-column $(p_i, p_j)$ primitive-state bilinear interaction maps and exact regime `dd` contrasts (daytime vs. nocturnal, land vs. ocean, El Niño vs. La Niña, severe convection vs. matched non-severe). (Any AI-weather model residual auditing routes downstream to `weft-audit`.)
  - Zero CRISPR; zero nucleosome phasing.
  - Lock **year-block-disjoint** `DEV` / `VAL_DEV` / `VAULT_FINAL` splits in `splits/SPLIT_PROTOCOL.md` BEFORE measuring any real `IGRA v2` / `ERA5` signal (`v0.2+`).

---

## 1. Exact Relationship to WEFT & Non-Audit White Space

This is the second flagship **physically low-rank continuous** realization of Bilinear Projection WEFT — with **zero PCA** and **zero alignment jitter**:
- **Exact anchor & window:** Fixed atmospheric pressure levels $p_i \in \{1000, 975, 950, \dots, 100\text{ hPa}\}$ (or AGL height grid $0.25\text{–}14\text{ km}$), $L = 16\text{–}37$ levels ($\binom{L}{2} = 120\text{–}666$ pairs; zero jitter!).
- **Exact physical rank ($D = d = 4\text{–}5$, zero PCA blind spot):** At every pressure level $p_i$, the complete Navier–Stokes primitive atmospheric state is literally $d = 4\text{–}5$ variables: $(T_i \text{ or } \theta_i,\; q_i,\; u_i,\; v_i,\; [\omega_i])$ ($16\text{–}25$ df/pair, zero unprojected orthogonal subspace!).
- **Direct bilinear fluid-dynamics invariants:** After projecting out full-$d$ nonlinear 1D splines (**including $z_{i,a}^2$ variance terms**) and an additive + monotone-link baseline, the $d \times d$ outer product $z_i z_j^\top$ cleanly separates:
  1. **Antisymmetric wind block $u_i v_j - v_i u_j$:** Model-free recovery of **Storm-Relative Helicity (SRH) / veering wind shear** (e.g., boundary layer $850\text{ hPa}$ $\times$ mid-troposphere $500\text{ hPa}$) *(caveat: when 1D wind-effect directions veer across pressure levels, a monotone link $y = g(\sum_k f_k(z_k))$ leaks $\frac{1}{2}g''(\nabla f_i \wedge \nabla f_j) \neq 0$ into $u_i v_j - v_i u_j$, requiring SIM/monotone-link residualization + 1-df $\operatorname{span}(\nabla \hat f_i \nabla \hat f_j^\top)$ gradient-wedge projection)*.
  2. **Thermodynamic cross-level coupling $(T_i, q_i) \times (T_j, q_j)$:** Elevated mixed layers & conditional instability (low-level warm/moist coupled with mid-level cold/dry intrusion).
  3. **Shear $\times$ stability coupling:** Baroclinic instability and clear-air turbulence (PIREP) couplings across arbitrary separated levels.
- **Incumbent check (Gate 4):** Operational meteorology relies on hand-engineered fixed-level scalar indices (CAPE, CIN, 0–6 km bulk shear, SRH, STP); Functional Quadratic Regression (Yao & Müller 2010) operates on 1D univariate curves rather than $d=4\text{–}5$ vector fields with symmetric/antisymmetric tensor decomposition and synoptic-block FWER max-$T$. Must beat a **30-line 1D-GAM + scalar `{CAPE, CIN, 0–6 km shear, SRH}` baseline** on held-out `ΔLL`/`ΔAUC` or discover non-prespecified regime `dd` shifts (e.g., nocturnal vs. daytime convective coupling; El Niño vs. La Niña vertical teleconnections).

---

## 2. Candidate Public Datasets (`[unverified pre-v0.1]`)

- **IGRA v2** (NOAA Integrated Global Radiosonde Archive, $>40\text{M}$ global vertical soundings; CONUS 20-year subset is compact and fast locally) paired with **NOAA SPC Severe Storm Events** (tornado/hail/wind reports).
- **ERA5** (Copernicus / WeatherBench2 GCS public reanalysis pressure-level columns — optional `v0.3` global/regime expansion).

---

## 3. Concrete `v0.1 → v0.3` Hillclimb Path

- **`v0.1` — Synthetic Synoptic-Autocorrelated Sounding Oracle Gate (`scripts/`):**
  - Simulate 40 years of multi-station 4D vertical soundings $(T, q, u, v)$ with: (i) strong 5–10 day Rossby-wave temporal autocorrelation, (ii) 1,000-km spatial correlation across stations, (iii) strong seasonal + diurnal climatology, (iv) steep logistic-link 1D additive truth (e.g., surface $T, q$ alone), and (v) planted antisymmetric $850 \times 500\text{ hPa}$ helicity ($u_i v_j - v_i u_j$) and thermodynamic instability couplings.
  - **Oracle-fail checks:** (a) Naive sounding-level permutation MUST explode catastrophically ($\text{FWER} \ge 0.90$); (b) unstratified seasonal pooling MUST fabricate fake cross-level interactions; (c) linear-only 1D removal MUST leak $u_i^2 + v_i^2$ (kinetic energy / wind speed!) into cross-terms; (d) **gradient-wedge veering-wind null:** purely additive veering-wind 1D truth + steep logistic sigmoid MUST fabricate spurious naive antisymmetric helicity $u_i v_j - v_i u_j$ ($\text{FWER} \ge 0.80$), while logistic-GAM/SIM + 1-df $\operatorname{span}(\nabla \hat f_i \nabla \hat f_j^\top)$ gradient-wedge projection holds $\text{FWER} \le 0.05$.
  - **Pass bar:** Spatially thinned ($\ge 1{,}000\text{ km}$) + `(month × station × 00Z/12Z)`-stratified + **14-day synoptic-block** permuted HC3 bilinear WEFT (with nonlinear 1D splines including $z_{i,a}^2$ kinetic-energy terms + logistic-GAM/SIM residualization + 1-df gradient-wedge projection) holds $\text{FWER} \le 0.05$ across all nulls while recovering planted helicity & instability blocks at $>80\%$ power.
- **`v0.2` — Real CONUS `IGRA v2` + `NOAA SPC` `DEV` Smoke (Year-Block Locked Split):**
  - Lock disjoint multi-year `DEV` / `VAL_DEV` / `VAULT_FINAL` blocks in `splits/SPLIT_PROTOCOL.md`.
  - Positive control: Severe convection vs. matched non-severe soundings — verify recovery of the $850 \times 500\text{ hPa}$ antisymmetric helicity block ($u_i v_j - v_i u_j$) and thermodynamic instability block at $\text{FWER} < 0.01$.
  - Gate-4 check: Test whether the full $(p_i, p_j)$ bilinear map adds held-out `ΔLL` or discovers new cross-level couplings (e.g., nocturnal elevated-convection `dd` vs. daytime surface-based `dd`) strictly beyond `{1D-GAM + CAPE + CIN + 0–6km shear + SRH}`.
- **`v0.3` — Regime `dd` & Global Extension:**
  - Contrast nocturnal vs. daytime convection, Great Plains vs. Southeast US, or El Niño vs. La Niña vertical-column interactions on `IGRA v2` / `ERA5`.

---

## 4. Brutal Fatal Flaws to Stress-Test Before Execution

1. **Spatiotemporal synoptic autocorrelation:** Adjacent stations and consecutive days sample the exact same weather system. Must verify effective independent synoptic blocks $N_{\text{blocks}} \ge 1{,}000$ *after* $\ge 1{,}000\text{ km}$ spatial thinning and 14-day temporal blocking (check empirical lag-14 autocorrelation in `v0.1`/`v0.2`!).
2. **CAPE / SRH incumbent saturation (Gate 4):** Meteorologists have spent 60 years engineering vertical integrals (`CAPE`, `CIN`, `0–3 km SRH`, `0–6 km bulk shear`). If bilinear WEFT only rediscovers `CAPE` + `SRH` without uncovering genuine new vertical couplings or clean regime `dd` shifts (e.g., nocturnal elevated convection or upper-tropospheric jet-coupling), fast-kill cleanly.
3. **Missing pressure levels & terrain surface elevation:** High-altitude stations (e.g., Denver ~840 hPa) lack `1000–850 hPa` levels! Must either use **AGL height coordinates** (`0.25..14 km` above ground level) or stratify strictly by station elevation band with common-level support (`Proposition 1`).
4. **Gradient-wedge antisymmetric leakage:** Veering vertical wind profiles rotate $\nabla f_i$ across pressure levels ($\nabla f_i \nparallel \nabla f_j$), so any steep monotone link $g$ leaks $\frac{1}{2}g''(\nabla f_i \wedge \nabla f_j)$ into $u_i v_j - v_i u_j$. Must project out $\operatorname{span}(\nabla \hat f_i \nabla \hat f_j^\top)$ alongside SIM/logistic-GAM residualization and enforce oracle-fail (d).

---

## 5. Seeded `weft-hillclimb` Methods & Anti-Mirage Hooks (Read-Only / Snapshot First!)

- **Conditional Antisymmetric-given-Symmetric Test & Few-Cluster $K_{\text{eff}}$ Discipline (`workspaces/03_weft_repair/scripts/weft_phys.py`):** Use `03_weft_repair`'s exact conditional orthogonal decomposition `T_cond(odd | even)` to isolate antisymmetric vertical helicity ($u_i v_j - v_i u_j$) strictly conditional on symmetric wind/shear, enforce `MIN_EIG_FLOOR=1e-12` / `PINV_RCOND=1e-3` rank guards, and report **effective independent synoptic clusters $K_{\text{eff}}$** + conservative `SE = max(se_model, se_cr1)` so correlated weather regimes never masquerade as large $N$.
- **Correlated-Level LD-Balancing & Global-Link Removal (`workspaces/04_weft_scalefree/scripts/scalefree_engine.py`, `workspaces/06_weft_protdd/scripts/sim_utils.py`):** Adjacent pressure levels ($925, 850, 700\text{ hPa}$) are tightly correlated vertically; use `04`'s AIPW LD-balancing + `06`'s Neyman-orthogonal sequential SIM (including $z_{i,a}^2$ kinetic-energy splines) so monotone risk curvature doesn't bleed across correlated levels.
- **2-Regime Additive-Mixture Double Barrier (`workspaces/tier2_lab/11_weft_polbar/scripts/` `T11-S1`):** Severe storms mix distinct physical regimes (e.g., supercell vs. squall-line/MCS); require surviving cross-level interactions to beat a 2-component additive storm-regime mixture (`dLL(WEFT - M_mix2) > 0`).

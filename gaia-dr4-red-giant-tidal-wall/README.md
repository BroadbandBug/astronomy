# Resolving the Red-Giant Circular-Orbit "Cool Island" in <i>Gaia</i> DR4: Post-Mass-Transfer Helium White Dwarfs and the Helium-Flash Tidal Wall

> **Exploratory, unreviewed research note.** Public ESA *Gaia* DR4 and SDSS-IV APOGEE DR17 archive analysis resolving the puzzling red-giant circular-orbit "cool island" reported in *Gaia* DR3 (Dewberry & Wu 2025, arXiv:2501.13929) and the Red Clump short-period engulfment desert (Price-Whelan et al. 2020) into two cleanly separated evolutionary channels.

![Gaia DR4 + APOGEE DR17 resolution of the red-giant circular-orbit cool island](figures/rnaas_figure1.png)

## Key Findings

Using four deterministic, public archive tables—**71,631** *Gaia* DR4 giant `AstroSpectroSB1` (58,172) and `SB1` (13,459) orbits (`flags = 0`, `G < 12.5`, `BP − RP ∈ [0.90, 1.65]`, `ϖ > 0.35 mas`, `ϖ/σ_ϖ > 12`, `sig > 12`, `P ∈ [15, 3500] d`), **8,344** independent zero-RV `Orbital` orbits (1,034 RC), **8,524** clean F/G main-sequence controls (`G < 11.2`, `ϖ > 2.5 mas`, `M_G ∈ [2.5, 5.8]`), and **2,612** 2.5″ cross-matches to APOGEE DR17 (`SNR > 50`), the official `apogee-rc-DR17` Red Clump catalog (Bovy et al. 2014; 320 RC), and `APOGEE_DistMass` (Stone-Martinez et al. 2024) with direct *Kepler* APOKASC asteroseismic masses (Pinsonneault et al. 2025)—we resolve the red-giant circular-orbit "cool island" without invoking exotic convective-tide dissipation:

1. **Channel 1 — Pre-Tip Lower-RGB Evolved Blue Stragglers (`RGB + He WD`):**
   - On the pure pre-tip lower RGB (`log g ∈ [2.75, 3.35]`, `R ≈ 4–6 R_☉`, where equilibrium tidal circularization at `P = 400–1,050 d` exceeds `10¹⁴ yr`), **11.8%** of metallicity-unbiased `SPEC-LRGB` (`170/1,442`) and **14.2%** (`41/289`) of non-RC APOGEE lower-RGB binaries are already circular (`e < 0.08`).
   - Six independent observables prove they are post-Case-B stable mass-transfer evolved blue stragglers orbiting dark helium white dwarfs (He WDs):
     1. *CNO enrichment:* Circular APOGEE lower-RGB stars (`e < 0.08`, `N = 41`) show elevated `[N/Fe] = +0.279` vs. `+0.196` (`N = 168`, `e > 0.25`, `p = 4.4 × 10⁻⁵`) and depleted `[C/N] = −0.326` vs. `−0.212` (`p = 1.4 × 10⁻³`).
     2. *Direct mass rejuvenation:* They sit `+88 K` hotter (`4,986` vs. `4,898 K`, `p = 2.0 × 10⁻³`) with higher DistMass `M_1 = 1.367` vs. `1.204 M_☉` (`p = 6.2 × 10⁻⁴`). Bypassing `[C/N]` completely, direct *Kepler* **APOKASC** asteroseismic masses (`350–1,050 d`) confirm `M_1,AK = 1.655` (`N = 20`) vs. `1.340 M_☉` (`N = 36`, `p = 0.040`), and non-RC APOKASC giants (`250–1,100 d`) give `M_2,AK = 0.472` vs. `0.603 M_☉` (`p = 0.040`).
     3. *Rappaport (1995) `M_WD(P)` track:* With 3D inclinations (`sin i > 0.35`) and exact DistMass `M_1`, circular giants trace the theoretical He-WD core-mass–period relation from `0.407 M_☉` (`180–400 d`) to `0.476 M_☉` (`650–950 d`; predicted `0.461 M_☉`) and `0.532 M_☉` (`950–1,250 d`).
     4. *Dark fixed-mass companions:* Circular low-`M_2` (`0.25–0.52 M_☉`) RC binaries exhibit negligible photocentre dilution (`a_0 / a_1 = 1.069`; only `1.4% < 0.90` vs. `13.9%` in eccentric systems, `p = 2.8 × 10⁻¹⁷`), and `f(M)/sin³ i` anti-correlates with host mass `M_1` (`ρ = −0.293`, `p = 4.2 × 10⁻⁵`), the exact Keplerian signature of a fixed-mass (`~0.44 M_☉`) WD companion.
     5. *Zero AGB s-process enrichment:* Below `1,050 d`, circular giants show no cerium excess (`ap_chem [Ce/Fe]_calib = +0.003` vs. `+0.043`, `p = 0.77`; APOGEE median `[Ce/Fe] = −0.08`, only `1.8% > 0.25`, `N = 55`), confirming RGB-stripped He WDs rather than AGB CO WDs.
     6. *Main-sequence progenitors:* F/G main-sequence controls (`N = 8,524`, zero giant tides) already host this exact circular track (`7.9%` at `720–1,000 d`; `M_2 = 0.507` vs. `0.436 M_☉`, `p = 4.4 × 10⁻¹¹`), linking *Gaia* MS+WD blue stragglers (Shahaf et al. 2024) directly to the lower-RGB circular orbits of Dewberry & Wu (2025).

2. **Channel 2 — RGB-Tip Helium-Flash Engulfment Desert, Two-Channel Budget & 40-Fold `1,050 d` Cliff:**
   - Normalized to wide (`P > 1,200 d`) binaries, crossing from pure APOGEE lower RGB (`N_wide = 179`) to official `apogee-rc-DR17` (`N_wide = 111`) destroys **90.1%** of `P < 380 d` binaries (`1.089 → 0.108` per wide binary; `−81.5%` in unbiased `SPEC-LRGB → SPEC-RC`, `1.218 → 0.225`).
   - Within `380–950 d`, non-circular (`e ≥ 0.08`) binaries drop **−52.7%** (`1.162 → 0.550`; `−47.1%` in `SPEC-RC`) while circular (`e < 0.08`) binaries surge **+175%** (`0.207 → 0.568`; `+146%` in `SPEC-RC`). Thus **`~36%–41%`** of the RC circular trench consists of surviving pre-existing He-WD systems, while **`~59%–64%`** are newly circularized by RGB-tip tides.
   - At `P ≈ 1,050 d`, circularity plunges **40-fold** in official APOGEE-RC: `42/81 (51.9%)` at `650–950 d` to `1/78 (1.3%)` at `1,250–1,750 d` (Fisher `p = 1.2 × 10⁻¹⁴`; `37.2% → 5.6%` in `SPEC-RC`).
   - High-precision (`σ_e < 0.02`, `sig > 30`) RC eccentricities at `500–850 d` are strongly bimodal (Exponential `e_0 = 0.036`, weight `w = 0.394`, plus eccentric Beta mean `0.324`; `ΔBIC = +67.4` CMD RC, `+21.7` `SPEC-RC`, vs. unimodal `−12.7` in pre-tip `SPEC-LRGB`).
   - Independently verified across pure `SB1` (`41.9% → 13.1%`), pure zero-RV `Orbital` RC (`29.1% → 5.4%`), strictly matched `(P, K, sig > 30, σ_e < 0.025, |b| > 25°)` cuts (`55.3%` RC vs. `16.0%` lower RGB), scan-law alias exclusion (`340–390` and `700–760 d` dropped: `33.5% → 6.3%`), isotropic `ω` (`R = 0.0053`, `p = 0.97`), and balanced `(ϖ, G, sig, sin i)` (`p = 0.12–0.55`).

3. **Model-Independent `P ≈ 1,050 d` Companion-Mass Sign Crossover (`He WD` → `CO-WD` Barium Stars):**
   - Right at `P ≈ 1,050 d` (corresponding to the degenerate helium-flash core ceiling `M_core,max ≈ 0.47 M_☉`), model-independent `f(M)/sin³ i` flips sign:
     - *Below `1,050 d`:* circular companions are significantly lighter than eccentric companions (`0.0246` vs. `0.0530 M_☉`, `p = 1.9 × 10⁻³²` CMD RC; `0.0426` vs. `0.1137`, `p = 4.7 × 10⁻¹⁵` at `sig > 50`; `0.0240` vs. `0.0394`, `p = 5.9 × 10⁻¹²` in `SPEC-RC`).
     - *Above `1,150 d`:* circular companions invert to become significantly heavier (`0.0590` vs. `0.0350`, `p = 4.9 × 10⁻¹¹`; `0.0663` vs. `0.0509`, `p = 2.2 × 10⁻⁴` at `sig > 50`; `0.0472` vs. `0.0323`, `p = 0.029` in `SPEC-RC`; zero-RV `Orbital` `M_2,astro = 0.575` vs. `0.440 M_☉`, `p = 0.049`) and become s-process enriched (`ap_chem [Ce/Fe]_calib = +0.032` vs. `−0.063`, `p = 0.025`; APOGEE `14.3%` vs. `1.8%` with `[Ce/Fe] > 0.25`), marking `0.56–0.65 M_☉` AGB CO-WD Barium stars.

4. **Primary (Helium-Flash) vs. Secondary (Non-Degenerate) Red Clump Bifurcation & Honest Metallicity Treatment:**
   - Validating a fixed photometric RC box (`M_G ∈ [0.15, 0.75]`, `BP − RP ∈ [1.10, 1.38]`) against official `apogee-rc-DR17` reveals a `3.7×` metallicity-dependent RGB contamination gradient (`13.2%` RC purity at `[M/H] < −0.35` vs. `48.5%` at `[M/H] > +0.15`), which artificially inflates apparent periastron-period metallicity slopes.
   - Using metallicity-unbiased `SPEC-RC` (`4,958` giants selected purely by `ΔT_eff > +80 K` above the `ap_rvs` RGB ridgeline with no color cut), kinematic splits cleanly separate old degenerate helium-flash primary RC stars (`|W| > 30 km/s` or `[α/Fe] > +0.12`, `N = 632`) from young thin-disk populations rich in non-degenerate `M_1 ≳ 2 M_☉` secondary RC stars (`|W| < 12 km/s`, `|Z| < 180 pc`, `[α/Fe] < +0.06`, `N = 1,160`): old primary RC stars reach **56.9%** circularity across `380–950 d` (`66.7%` at `380–650 d`) with a **91%** short-`P` desert (`0.093`/wide), whereas young thin-disk RC stars remain eccentric (**21.9%**, `p = 1.8 × 10⁻²¹`) with **4.4×** higher short-`P` survival (`0.407`, `p = 8.3 × 10⁻¹²`).
   - Within official `apogee-rc-DR17`, orbital periods rise with metallicity (`ρ = +0.206`, `p = 2.0 × 10⁻⁴`), shifting peak circularity from `350–650 d` (`63.3%` at `[Fe/H] < −0.15` vs. `15.4%` at `≥ −0.15`, `p = 6.8 × 10⁻³`) to `650–950 d` (`58.3%`), consistent with Moe et al. (2019) period scaling combined with larger metal-rich RGB-tip radii.

## Repository Contents

| Path | Description |
| --- | --- |
| [paper/rnaas_note.pdf](paper/rnaas_note.pdf) | Compiled 3-page RNAAS-format research note (148-word abstract, 1,487 total words, 1 figure) |
| [paper/rnaas_note.tex](paper/rnaas_note.tex) | LaTeX source (`aastex631` `rnaas` style) |
| [figures/rnaas_figure1.pdf](figures/rnaas_figure1.pdf) | Publication 4-panel figure (`.pdf` and `.png`) |
| [scripts/01_fetch_gaia_dr4_and_apogee.py](scripts/01_fetch_gaia_dr4_and_apogee.py) | Reproducible ESA *Gaia* DR4 TAP + NOIRLab APOGEE DR17 + SDSS SAS VAC fetcher producing all four deterministic `.csv.gz` tables |
| [scripts/02_analyze_and_make_figure.py](scripts/02_analyze_and_make_figure.py) | 100% offline analysis script generating `data/summary_stats.json` and `figures/rnaas_figure1.{pdf,png}` |
| [data/gaia_dr4_giant_orbits.csv.gz](data/gaia_dr4_giant_orbits.csv.gz) | 71,631 clean *Gaia* DR4 giant `AstroSpectroSB1` + `SB1` orbits joined to `gaia_source`, `ap_rvs`, and `ap_chem` |
| [data/gaia_dr4_pure_orbital.csv.gz](data/gaia_dr4_pure_orbital.csv.gz) | 8,344 independent zero-RV `Orbital` giant orbits (1,034 RC) |
| [data/gaia_dr4_fg_ms_control.csv.gz](data/gaia_dr4_fg_ms_control.csv.gz) | 9,659 F/G main-sequence `AstroSpectroSB1` orbits (8,524 clean controls) |
| [data/apogee_dr17_distmass_xmatch.csv.gz](data/apogee_dr17_distmass_xmatch.csv.gz) | 2,612 APOGEE DR17 × `apogee-rc-DR17` × `APOGEE_DistMass` × APOKASC cross-matched giants |
| [data/summary_stats.json](data/summary_stats.json) | Machine-readable record of all statistical tests, bimodality fits, and red-team controls |

## Offline Reproduction

```bash
pip install -r requirements.txt
python scripts/02_analyze_and_make_figure.py
```

To re-fetch all raw tables directly from the public ESA *Gaia* DR4 TAP, NOIRLab Astro Data Lab TAP, and SDSS DR17 SAS archives before running the offline analysis:

```bash
python scripts/01_fetch_gaia_dr4_and_apogee.py
python scripts/02_analyze_and_make_figure.py
```

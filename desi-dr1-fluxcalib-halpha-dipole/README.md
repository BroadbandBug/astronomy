# A Galactic-Rotation Hα Flux-Calibration Artifact Across DESI DR1

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis built on public DESI Data Release 1 (`iron` spectrophotometric calibration and exposure frames), the DESI DR1 White Dwarf Catalogue (Swan et al. 2026, Zenodo `23453342`), and ESA *Gaia* Data Release 4 (DR4). This note has not been submitted to or peer-reviewed by any journal.

**Surveys:** DESI DR1 (`fluxcalib-r/b`, `cframe-r/b`, `sframe-r`, `STDSTAR_FIBERMAP`, unbiased `BGS/LRG/ELG/QSO` stacks) × DESI DR1 White Dwarf Catalogue (Swan et al. 2026) × ESA *Gaia* DR4 (`all_source_rvs`, El-Badry et al. 2021 `WD+MS` wide binaries)

**Key artifacts:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Figure 1 (PNG)](./figures/rnaas_figure1.png) · [Figure 1 (PDF)](./figures/rnaas_figure1.pdf) · [48-Petal Sky Audit (CSV)](./data/fluxcalib_sky_audit_48petals.csv) · [12-Petal Deep Audit (CSV)](./data/cframe_12petal_stdstar_and_wd_audit.csv) · [Extragalactic Stacks (CSV)](./data/exgal_stack_profiles.csv) · [WD Dipole Sample (CSV.GZ)](./data/desi_wd_rv_dipole_sample.csv.gz) · [Gaia DR4 WD+MS Sample (CSV)](./data/desi_wd_x_gaiadr4_wdms.csv) · [Kinematics Audit (CSV.GZ)](./data/desi_kinematics_vgr_audit.csv.gz) · [Summary Stats (JSON)](./data/summary_stats.json)

## Overview

In the DESI DR1 spectroscopic reduction pipeline (`desispec/fluxcalibration.py`, `compute_flux_calibration`), per-petal flux calibration vectors (`FLUXCALIB`) are solved pixel-by-pixel without smoothing over stellar absorption cores so that narrow atmospheric telluric bands are removed directly. While selected sky lines and `telluric_lines.txt` are masked, Hα (6564.614 Å vacuum) is unmasked. Because real F-type spectrophotometric standard stars have ~10–15% deeper non-LTE Hα cores than 1D-LTE synthetic templates (Przybilla & Butler 2004; Barklem 2007; Amarsi et al. 2018) and lie 1–4 kpc away in the thick disk and halo where they share a coherent Galactic-rotation radial velocity, their shared LTE core deficit averages constructively into `FLUXCALIB` and is divided into every target spectrum on the petal.

## Key Findings

- **100% Prevalence Across DESI DR1 (`48/48` Stratified Main-Survey Petals):** Every audited `fluxcalib-r` petal across all 10 spectrographs (petals 0–9) exhibits an Hα crater deeper than −5%, with median depth **−11.09%** (IQR [−13.21%, −9.58%]; −9.8% to −13.6% across petals 0–9) vs. −3.02% and −2.60% at adjacent control wavelengths (6497 Å, 6630 Å). Dividing target `sframe` spectra by `FLUXCALIB` injects a multiplicative spurious Hα emission feature of median equivalent width **EW = +0.467 Å** (IQR [+0.399, +0.533] Å).
- **Direct Milky Way Rotation Dipole Inside `FLUXCALIB`:** Across the 48 petals, the Hα crater velocity centroid obeys a pure Galactic-rotation dipole ***dV* = −140.1 ± 18.2 km s<sup>−1</sup>** (**−7.7σ**, *p* = 1.2 × 10<sup>−9</sup>, axis (*l*, *b*) = (85.7°, +0.8°)), steeper in deeper `dark` exposures (−157.6 ± 18.4 km s<sup>−1</sup>, *r* = −0.877) than in `bright` exposures (−126.0 ± 21.2 km s<sup>−1</sup>, *r* = −0.784). Across 12 deep `cframe`+`fluxcalib` pairs, *v*<sub>crater</sub> correlates with the exact median radial velocity of each petal's `STDSTAR_FIBERMAP` stars at ***r* = +0.980** (*p* = 2.2 × 10<sup>−8</sup>).
- **Model-Free Extragalactic Smoking Gun:** Unbiased stacks of `BGS`/`LRG`/`ELG`/`QSO` targets (excluding `MWS`) show flat continuum in pre-calibration `sframe` (+1.38 ± 1.76%, EW = −0.012 Å on exposure `00089879`, *N* = 224, *n*<sub>*V*</sub> = +0.74), but a spurious **+11.09 ± 1.95% (+5.7σ, EW = +0.400 Å)** emission line at −101 km s<sup>−1</sup> in DESI DR1 `cframe`, flipping to **+12.80 ± 2.03% (+6.3σ)** at +191 km s<sup>−1</sup> on opposing exposure `00109253` (*N* = 232, *n*<sub>*V*</sub> = −0.70) and reaching **+20.10 ± 3.34% (+6.0σ)** at −247 km s<sup>−1</sup> on halo-standard exposure `00095306` (*N* = 140).
- **21.4σ Dipole in DESI DR1 White Dwarfs, Null in Pure-He DB Stars, Confirmed by *Gaia* DR4:** In Swan et al. (2026), thin-disk DA white dwarfs (*N* = 5,505) show a **+21.4σ** Galactic-rotation dipole in *RV*<sub>*R*</sub> − *RV*<sub>*B*</sub> (***dV* = +14.81 ± 0.69 km s<sup>−1</sup>**, *p* = 4.8 × 10<sup>−98</sup>, bootstrap SE 0.72 km s<sup>−1</sup>, axis (94.9°, +2.4°)), surviving strict gold cuts (+14.99 ± 0.76, 19.7σ), spectroscopic-only fits (+14.99 ± 0.69, 21.6σ), ultra-high S/N ≥ 60 (+14.82 ± 1.45, 10.3σ), NGC/SGC splits, and multi-epoch barycentric null tests (*p* = 0.54). Pure-He DB stars (no Hα, *N* = 822) drop to +3.06 ± 1.56 km s<sup>−1</sup> (2.0σ; DA−DB 6.9σ), while mixed DBA stars (*N* = 174) rebound to +15.54 ± 3.06 km s<sup>−1</sup> (5.1σ). Independent *Gaia* DR4 WD+MS binaries confirm ***dV* = +20.57 ± 2.67 km s<sup>−1</sup> (+7.7σ)** in *RV*<sub>*R*</sub> − *v*<sub>pred</sub> (*N* = 317) and **+12.01 ± 2.14 km s<sup>−1</sup> (+5.6σ)** in published catalog `RV` (*N* = 316), vs. +4.62 ± 2.60 km s<sup>−1</sup> (+1.8σ) in *RV*<sub>*B*</sub> (*N* = 314).
- **Zero-Free-Parameter Forward Model & Direct De-Artifacting:** Dividing a symmetric DA Hα profile by the empirical 48-petal stacked crater predicts ***dV* = +15.23 km s<sup>−1</sup> *n*<sub>*V*</sub>** and monopole bias **+4.32 km s<sup>−1</sup>** for 14–25 kK DA stars (observed +15.19 ± 1.10 km s<sup>−1</sup>, *N* = 1,811) and reproduces the exact antisymmetric P-Cygni dispersion curve across *Gaia* WD+MS binaries (*N* = 396) and direct high-pass de-artifacting (`cframe × FLUXCALIB_hf`) across 12 bright DA white dwarfs (*r* = +0.931, *p* = 1.1 × 10<sup>−5</sup>, slope +18.89 ± 2.35 km s<sup>−1</sup> *n*<sub>*V*</sub>).
- **Companion Catalog Findings:** (1) Controlling for the sky dipole isolates a **12.9σ** cool-DA monopole offset (*c*<sub>0</sub>(*RV*<sub>*R*</sub> − *RV*<sub>*B*</sub>) = +9.77 ± 0.61 km s<sup>−1</sup> at 5.5–9.5 kK vs. −1.34 ± 0.60 km s<sup>−1</sup> at 14–25 kK) persisting in de-artifacted `sframe` pixels; (2) auditing `DESI_DR1_kinematics_1.0.csv.gz` (*N* = 15,481 DA stars) reveals heliocentric (*U*, *V*, *W*) with **zero** gravitational redshift subtracted (median residual +0.014 km s<sup>−1</sup>, IQR 0.50 km s<sup>−1</sup>; slope on *v*<sub>GR</sub> = **0.9988 ± 0.0032**), inflating ultramassive (*M* > 1.0 *M*<sub>☉</sub>) median 3D speeds from **38.7 to 100.8 km s<sup>−1</sup>** (51.2% vs. 5.0% above 100 km s<sup>−1</sup>) and boosting *p*<sub>Halo</sub> > 0.5 from 0.17% to 5.0%.

## Summary Figure

![Figure 1](./figures/rnaas_figure1.png)

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — 3-page RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`data/fluxcalib_sky_audit_48petals.csv`](./data/fluxcalib_sky_audit_48petals.csv) — 48 stratified DESI DR1 main-survey `fluxcalib-r` Hα crater measurements and velocity profiles
- [`data/cframe_12petal_stdstar_and_wd_audit.csv`](./data/cframe_12petal_stdstar_and_wd_audit.csv) — 12 deep `cframe`+`fluxcalib` petals with exact `STDSTAR_FIBERMAP` velocities and high-pass WD de-artifacting shifts
- [`data/exgal_stack_profiles.csv`](./data/exgal_stack_profiles.csv) — unbiased extragalactic (`BGS/LRG/ELG/QSO`) `sframe` vs. `cframe` stacked continuum residuals around Hα
- [`data/desi_wd_rv_dipole_sample.csv.gz`](./data/desi_wd_rv_dipole_sample.csv.gz) — 6,533 clean DESI DR1 DA/DB/DBA white dwarf arm-resolved RVs
- [`data/desi_wd_x_gaiadr4_wdms.csv`](./data/desi_wd_x_gaiadr4_wdms.csv) — 402 DESI DR1 DA white dwarfs in El-Badry et al. (2021) wide binaries enriched with *Gaia* DR4 companion RVs
- [`data/desi_kinematics_vgr_audit.csv.gz`](./data/desi_kinematics_vgr_audit.csv.gz) — 15,481 DA white dwarfs from `DESI_DR1_kinematics_1.0.csv.gz` with published vs. *v*<sub>GR</sub>-corrected 3D speeds
- [`data/summary_stats.json`](./data/summary_stats.json) — machine-readable summary of all regressions, bootstraps, forward-model predictions, and audits
- [`scripts/01_fetch_and_build_tables.py`](./scripts/01_fetch_and_build_tables.py) — end-to-end public-archive download and dataset builder (DESI DR1 HTTP, Zenodo `23453342`, VizieR, ESA *Gaia* DR4 TAP)
- [`scripts/02_analyze_and_make_figure.py`](./scripts/02_analyze_and_make_figure.py) — 100% offline statistical suite, 2,000-draw bootstraps, forward model, and Figure 1 renderer

## Reproduction

```bash
pip install -r requirements.txt

# 1. Offline reproduction of summary_stats.json and figures/rnaas_figure1.{pdf,png}
python scripts/02_analyze_and_make_figure.py

# 2. Optional: rebuild all data tables from public archives (DESI DR1, Zenodo 23453342, Gaia DR4)
python scripts/01_fetch_and_build_tables.py --cache-dir ./raw_cache

# 3. Optional: check RNAAS limits and recompile manuscript PDF
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

MIT License for original code; CC-BY-4.0 for original derived catalogs, manuscripts, and figures. See [`LICENSE`](./LICENSE) and [`../LICENSE-DATA`](../LICENSE-DATA).

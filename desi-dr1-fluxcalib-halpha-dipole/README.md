# A Galactic-Rotation Hα Flux-Calibration Artifact Across DESI DR1

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis built on public DESI Data Release 1 (`iron` spectrophotometric calibration and exposure frames), the DESI DR1 White Dwarf Catalogue (Swan et al. 2026, Zenodo `23453342`), and ESA *Gaia* Data Release 4 (DR4). This note has not been submitted to or peer-reviewed by any journal.

**Surveys:** DESI DR1 (`fluxcalib-r/b`, `cframe-r/b`, genuine pre-calibration `sframe-r`, `STDSTAR_FIBERMAP`, unbiased `BGS/LRG/ELG/QSO` stacks) × DESI DR1 White Dwarf Catalogue (Swan et al. 2026) × ESA *Gaia* DR4 (`gaia_source` RVs, El-Badry et al. 2021 `WD+MS` wide binaries)

**Key artifacts:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Figure 1 (PNG)](./figures/rnaas_figure1.png) · [Figure 1 (PDF)](./figures/rnaas_figure1.pdf) · [Explainer Video (MP4)](./video/explainer.mp4) · [48-Petal Sky Audit (CSV)](./data/fluxcalib_sky_audit_48petals.csv) · [12-Petal Deep Audit (CSV)](./data/cframe_12petal_stdstar_and_wd_audit.csv) · [Extragalactic Stacks (CSV)](./data/exgal_stack_profiles.csv) · [WD Dipole Sample (CSV.GZ)](./data/desi_wd_rv_dipole_sample.csv.gz) · [Multi-Epoch Barycentric Null (CSV.GZ)](./data/desi_wd_multiepoch_bary_audit.csv.gz) · [Gaia DR4 WD+MS Sample (CSV)](./data/desi_wd_x_gaiadr4_wdms.csv) · [Kinematics Audit (CSV.GZ)](./data/desi_kinematics_vgr_audit.csv.gz) · [Summary Stats (JSON)](./data/summary_stats.json)

## Overview

Prior DESI studies noted localized throughput residuals around Balmer lines from F-star template mismatches (Ramírez-Pérez et al. 2024; Karaçaylı et al. 2025). In the DESI DR1 spectroscopic reduction pipeline (`desispec/fluxcalibration.py`), per-petal flux calibration vectors (`FLUXCALIB`) are solved pixel-by-pixel without smoothing over stellar absorption cores so that narrow telluric bands cancel directly. While sky lines and `telluric_lines.txt` are masked and interstellar Ca II H&K and Na I D (5885.6–5903.6 Å) are linearly interpolated across ±6 Å, standard-star Balmer cores are unmasked. Because real F/G stars have ~10–15% deeper non-LTE Hα cores than 1D-LTE models (Przybilla & Butler 2004; Barklem 2007; Amarsi et al. 2018) and lie 1–4 kpc away sharing coherent Galactic rotation, their shared core deficit averages constructively into `FLUXCALIB` and is divided into every target spectrum on the petal.

## Key Findings

- **100% Prevalence Across DESI DR1 (`48/48` Stratified Main-Survey Petals):** Every audited `fluxcalib-r` petal across all 10 spectrographs (`N_std = 2`–`20`, median `9`, median *T*<sub>eff</sub> = 6,172 K) exhibits an Hα crater deeper than −5%, with median depth **−11.09%** (IQR [−13.21%, −9.58%]) and signed spurious emission equivalent width **+0.394 Å** (IQR [+0.328, +0.487] Å), versus null signed EWs at telluric-free control wavelengths 6440 Å (+0.014 Å) and 6630 Å (−0.001 Å). Stacking all 48 petals in the ⟨*v*<sub>std</sub>⟩ rest frame relative to 150 ≤ |*v*| ≤ 260 km s<sup>−1</sup> shoulders reveals **−8.04 ± 0.70%** at Hα and **−3.47 ± 1.02%** at Hβ, with null cores at Hγ (−1.29 ± 0.97%) and Hδ (−0.92 ± 0.57%).
- **Direct Milky Way Rotation Dipole Inside `FLUXCALIB`:** Across the 48 petals, the Hα crater centroid tracks a pure Galactic-rotation dipole ***dV* = −140.1 ± 18.2 km s<sup>−1</sup>** (**−7.7σ**, *p* = 1.2 × 10<sup>−9</sup>, axis (85.7°, +0.8°)) and tightly correlates with each petal's `STDSTAR_FIBERMAP` median velocity ***r* = +0.929** (*p* = 1.6 × 10<sup>−21</sup>; *r* = +0.994 across 12 deep exposures), with statistically consistent `dark` (−157.6 ± 18.4) and `bright` (−126.0 ± 21.2 km s<sup>−1</sup>) slopes (*z* = −1.13). Controlling for *n*<sub>*V*</sub>, residuals show zero dependence on airmass (*r* = +0.109, *p* = 0.46) or *v*<sub>bary</sub> (*r* = −0.134, *p* = 0.36).
- **Genuine Pre-Calibration `sframe` vs. `cframe` Extragalactic Stacks:** Across four opposing main-bright exposures (`00089879`, *N* = 337; `00109253`, *N* = 300; `00113397`, *N* = 214; `00122287`, *N* = 276) of `BGS`/`LRG`/`ELG`/`QSO` targets (`MWS_TARGET = 0`), genuine pre-calibration `sframe` continua are flat over |*v*| ≤ 235 km s<sup>−1</sup> (EW = −0.012 to +0.046 Å), while DESI DR1 `cframe` injects **+0.256 to +0.347 Å** emission spikes matching 1/`FLUXCALIB`<sub>hf</sub> − 1 (+12.11 ± 1.89% at −101 km s<sup>−1</sup> [+6.4σ] on `00089879`, +13.33 ± 1.79% at +191 km s<sup>−1</sup> [+7.4σ] on opposing `00109253`, and +10.63 ± 2.58% [+4.1σ] / +11.68 ± 2.34% [+5.0σ] at the predicted crater peaks of `00113397` / `00122287`).
- **21.4σ Dipole in DESI DR1 DA White Dwarfs Confirmed by *Gaia* DR4:** Across *N* = 5,505 clean DA white dwarfs (unclipped *N* = 5,531: +15.65 ± 0.72), *RV*<sub>*R*</sub> − *RV*<sub>*B*</sub> exhibits a **+21.4σ** dipole (***dV* = +14.81 ± 0.69 km s<sup>−1</sup>**, *p* = 4.8 × 10<sup>−98</sup>, axis (94.9°, +2.4°)), recovering Galactic rotation in *RV*<sub>*B*</sub> (−19.25 ± 1.16) while canceling it in *RV*<sub>*R*</sub> (−3.62 ± 1.26) and halving catalog `RV` (−11.84 ± 1.15). The signal persists under gold cuts (+14.99 ± 0.76), pure-`main` (+14.31 ± 0.83), spectroscopic-only (+14.99 ± 0.69), S/N<sub>*R*</sub> ≥ 60 (+14.82 ± 1.45), NGC/SGC splits, and reproducible multi-epoch KPNO barycentric nulls (437 stars with Δ*v*<sub>bary</sub> ≥ 10 km s<sup>−1</sup> across 1,836 exposures: OLS slope +0.030 ± 0.041, cluster *p* = 0.46), whereas pure-`dark` vs. pure-`bright` (excluding 44.8% mixed-program targets) and latitude splits differ insignificantly (*z* = 1.41, −1.42). Pure-He DB stars (*N* = 822) drop to **+3.06 ± 1.56 km s<sup>−1</sup>** (2.0σ; DA−DB 6.9σ; hot ≥18 kK DB +6.15 ± 3.11 where ISM Na I D interpolation touches He I λ5877 Å), while mixed DBA stars (*N* = 174) rebound to +15.54 ± 3.06 (5.1σ). Independent *Gaia* DR4 WD+MS binaries confirm ***dV* = +20.51 ± 2.75 km s<sup>−1</sup> (+7.5σ)** in *RV*<sub>*R*</sub> − *v*<sub>pred</sub> (*N* = 299; +20.56 ± 2.71 at separation ≥3″) and **+12.74 ± 2.22 (+5.7σ)** in `RV`, vs. +4.64 ± 2.69 (+1.7σ, *N* = 296) in *RV*<sub>*B*</sub>.
- **Empirically Calibrated Dual-Arm Model & Direct De-Artifacting:** Perturbing the 12 fitted `cframe` DA profiles with our 48-petal ⟨*v*<sub>std</sub>⟩-stacked Hα and B-arm (Hβ–Hε) templates yields *dRV*<sub>*R*</sub> = +13.77 km s<sup>−1</sup> (IQR [+12.64, +14.35]), *dRV*<sub>*B*</sub> = +3.80 ([+2.27, +4.08], matching *Gaia* `err_B` within 0.3σ), and net ***dV* = +10.55 km s<sup>−1</sup>** ([+9.78, +11.25]; *c*<sub>0</sub> = −0.59 vs. 14–25 kK observed −1.34 ± 0.60), with stack smoothing (−8.0% vs. −11.1%) and NLTE core weighting explaining the remaining ~25% gap. High-pass de-artifacting (`cframe × FLUXCALIB_hf`) across 12 bright DA stars isolates the P-Cygni shift matching *n*<sub>*V*</sub> (*r* = +0.933, *p* = 9.5 × 10<sup>−6</sup>, slope +18.89 ± 2.30 km s<sup>−1</sup>).
- **Companion Catalog Findings & Mitigation:** (1) Cool DA stars (5.5–9.5 kK, *N* = 1,878) keep a 12.9σ zero-point offset *c*<sub>0</sub>(*RV*<sub>*R*</sub> − *RV*<sub>*B*</sub>) = +9.77 ± 0.61 km s<sup>−1</sup> vs. −1.34 ± 0.60 at 14–25 kK; (2) although Swan et al. (2026 §6.7) describe subtracting *v*<sub>GR</sub> for Galactocentric kinematics, `DESI_DR1_kinematics_1.0.csv.gz` (*N* = 15,481 DA) retains heliocentric radial speeds (`vrad_kin - RV` median +0.014 km s<sup>−1</sup>, IQR 0.50; slope −0.0012 ± 0.0032 on *v*<sub>GR</sub> vs. expected −1.0, *p* = 0.71), inflating ultramassive (*M* > 1.0 *M*<sub>☉</sub>, *N* = 80) median 3D speeds from **38.7 to 100.8 km s<sup>−1</sup>** and placing 4/80 (5.0%, dropping from 170–225 to 16–47 km s<sup>−1</sup>) at *p*<sub>Halo</sub> > 0.5 vs. 0.86% (76/8,824) across all σ<sub>RV</sub> < 30 DA stars (0.17% at 0.8–1.0 *M*<sub>☉</sub>). Future `desispec` reductions should mask each standard star's rest-frame Hα and Hβ cores (shifted by its `stdstars` `REDSHIFT`) before combining `FLUXCALIB`, or adopt non-LTE models.

## Summary Figure

![Figure 1](./figures/rnaas_figure1.png)

## Explainer Video

[![Watch the 1:16 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:16)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project desi_fluxcalib`.*

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — 3-page RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`video/explainer.mp4`](./video/explainer.mp4) · [`video/poster.png`](./video/poster.png) — 1080p silent motion-graphics explainer (1:16) and README preview frame
- [`data/fluxcalib_sky_audit_48petals.csv`](./data/fluxcalib_sky_audit_48petals.csv) — 48 stratified main-survey `fluxcalib-r/b` + `stdstars` Balmer and control-window measurements
- [`data/cframe_12petal_stdstar_and_wd_audit.csv`](./data/cframe_12petal_stdstar_and_wd_audit.csv) — 12 deep `cframe`+`fluxcalib` petals with `STDSTAR_FIBERMAP` velocities and dual-arm Hα/Hβ/Hδ fits
- [`data/exgal_stack_profiles.csv`](./data/exgal_stack_profiles.csv) — genuine pre-calibration `sframe` vs. `cframe` extragalactic (`BGS/LRG/ELG/QSO`) continuum stacks across 4 opposing exposures
- [`data/desi_wd_rv_dipole_sample.csv.gz`](./data/desi_wd_rv_dipole_sample.csv.gz) — 6,533 clean DESI DR1 DA/DB/DBA white dwarf arm-resolved RVs with exact multi-exposure `PROGRAM`/`SURVEY` flags
- [`data/desi_wd_multiepoch_bary_audit.csv.gz`](./data/desi_wd_multiepoch_bary_audit.csv.gz) — 3,834 single-exposure RVs across 1,104 multi-epoch DA white dwarfs with KPNO barycentric velocities
- [`data/desi_wd_x_gaiadr4_wdms.csv`](./data/desi_wd_x_gaiadr4_wdms.csv) — 382 unambiguous DESI DR1 DA white dwarfs in El-Badry et al. (2021) wide binaries enriched with *Gaia* DR4 companion RVs and `sep_arcsec`/`sep_AU`
- [`data/desi_kinematics_vgr_audit.csv.gz`](./data/desi_kinematics_vgr_audit.csv.gz) — 15,481 DA white dwarfs from `DESI_DR1_kinematics_1.0.csv.gz` with published vs. *v*<sub>GR</sub>-corrected 3D speeds
- [`data/summary_stats.json`](./data/summary_stats.json) — machine-readable summary of all regressions, bootstraps, dual-arm forward-model predictions, and audits
- [`scripts/01_fetch_and_build_tables.py`](./scripts/01_fetch_and_build_tables.py) — end-to-end public-archive download and dataset builder (DESI DR1 LBL/PIC mirrors, Zenodo `23453342`, VizieR, ESA *Gaia* DR4 TAP)
- [`scripts/02_analyze_and_make_figure.py`](./scripts/02_analyze_and_make_figure.py) — 100% offline statistical suite, 2,000-draw bootstraps, empirical dual-arm forward model, and Figure 1 renderer

## Reproduction

```bash
pip install -r requirements.txt

# 1. Offline reproduction of summary_stats.json and figures/rnaas_figure1.{pdf,png}
python scripts/02_analyze_and_make_figure.py

# 2. Optional: rebuild all 7 data tables from public archives (DESI DR1, Zenodo 23453342, Gaia DR4)
python scripts/01_fetch_and_build_tables.py --cache-dir ./raw_cache

# 3. Optional: check RNAAS limits and recompile manuscript PDF
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

MIT License for original code; CC-BY-4.0 for original derived catalogs, manuscripts, and figures. See [`LICENSE`](./LICENSE) and [`../LICENSE-DATA`](../LICENSE-DATA).

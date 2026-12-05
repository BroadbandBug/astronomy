# Five All-Sky Isolated White Dwarfs Undergoing Deep, Multi-Month Planetary-Debris Obscurations in *Gaia* DR4

**Author:** BroadbandBug · Independent Researcher *(exploratory, unreviewed draft)*  
**Data Sources:** ESA *Gaia* Data Release 4 (`gaiadr4.vari_summary`, `gaiadr4.all_source_astrometry`, `gaiadr4.all_source_photometry`, `gaiadr4.vari_classifier_feature`, `gaiadr4.vari_classifier_result`) × *Gaia* DR2/DR3 × ZTF DR22 × NASA *GALEX* AIS × `unWISE` × Université de Montréal White Dwarf Cooling Models (Bédard et al. 2020)

---

## Overview

Prior optical searches for white dwarfs transited or obscured by disintegrating planetary debris (e.g., Vanderburg et al. 2015; Vanderbosch et al. 2020, 2021; Guidry et al. 2021; Bhattacharjee et al. 2025) have largely been restricted to Northern/equatorial ground-based footprints (δ > −28°). Using `gaiadr4.vari_summary`'s built-in `(BP_med − RP_med) < 0.68` color pre-filter combined with flat-baseline downward magnitude skewness cuts (`skewness_mag_g_fov > 1.15`, `iqr_mag_g_fov < 0.12`, `(max − median) > 0.19`, `(median − min) < 0.13`, `(max − median) > 2.5 × (median − min)`, `std_dev_over_rms_err_mag_g_fov > 4.5`, `N_fov ≥ 25`), we stream **100% of the entire sky (32,385 blue asymmetric dippers across all 2.7 billion *Gaia* DR4 sources, zero truncation)**.

Cross-matching against single-star white-dwarf astrometry and cooling-track photometry (`M_G > 10.2 + 2.3 × (BP − RP)`, `parallax_over_error > 5`, `ruwe < 1.32`, `ipd_frac_multi_peak == 0`, `ipd_gof_harmonic_amplitude < 0.09`) isolates **11 stars across the entire sky**:

- **4/4 Canonical Benchmarks Blindly Recovered:** `WD 1145+017` (P = 4.5 hr), `ZTF J0139+5245` (P = 107.2 d), `ZTF J0328-1219` (P = 9.93 hr), and long-lived dust dipper `ZTF J0313+5206`.
- **2 Crowded-Field Rejects Eliminated:** Two stars with G = 12.6–14.9 neighbors within 4.8″–5.2″ and white-noise Abbe values (A = 0.92–1.04).
- **5 Newly Identified Isolated White Dwarf Planetary-Debris Candidates** (56% of clean all-sky systems; 4 absent from `gaiadr3.vari_summary` and newly unlocked by *Gaia* DR4's 66-month baseline):
  1. **`WD J055114.61-123030.43` (`2998557775919008384`):** High-mass (0.89 M☉, log g = 8.47), 15,550 K pure-He `DB` white dwarf (d = 215 pc) exhibiting the **highest downward magnitude skewness (+4.84) of any isolated white dwarf on the sky**, a 0.88 mag (55.4% flux drop) *Gaia* DR4 obscuration (IQR = 0.017 mag, Abbe = 0.142), and check-star-verified residual ZTF DR22 dips up to 0.25 ± 0.06 mag (4.1σ).
  2. **`WD J064634.62-710751.69` (`5266565932888683904`):** Deep-Southern (δ = −71.13°) `DA` white dwarf (10,935 K, 0.62 M☉, d = 235 pc) undergoing a **1.36 mag (71.3% flux drop) obscuration** (trimmed range = 0.82 mag, Abbe = 0.150) newly erupted during 2017–2020.
  3. **`WD J095446.75-454036.93` (`5411745104625657344`):** Nearby (d = 170 pc) Deep-Southern (δ = −45.68°) `DA` white dwarf (8,247 K, 0.72 M☉) showing a **0.70 mag (47.5% flux drop) obscuration** (IQR = 0.026 mag, Abbe = 0.264, SDE = 13.61).
  4. **`WD J073852.13-202505.20` (`5715469077082604032`):** Southern (δ = −20.42°, 10,457 K, 0.73 M☉, d = 261 pc) white dwarf with 0.50 mag (36.9%) *Gaia* DR4 dimming (FAP = 1.5 × 10⁻¹², Abbe = 0.129) and **independent recurrent multi-year gray (Δg ≈ Δr) obscurations in ZTF DR22** (2019 dip → 2021–2022 full recovery → 2023–2025 active ongoing gray obscuration of +0.20–0.35 mag).
  5. **`WD J223900.68+665500.58` (`2212797391765189760`):** Northern (δ = +66.92°, 12,239 K, 0.72 M☉, d = 275 pc) white dwarf showing a 0.37 mag (29.1%) obscuration (Abbe = 0.108) and monotonic decade-scale brightening from `G_DR2 = 19.33` to `G_DR4 = 19.20` with a quiescent 2018–2025 ZTF baseline.

### Key Physical Proofs
- **Von Neumann–Abbe Bifurcation:** 500,000 simulated 66-month *Gaia*-cadence light curves separate short periodic transits (`WD 1145+017`, `ZTF J0139+5245`, `ZTF J0328-1219`; Abbe = 0.57–0.73) from coherent 90–260 d circumstellar dust-cloud obscurations (`ZTF J0313+5206` and all 5 new candidates; Abbe = 0.108–0.264, p = 4 × 10⁻⁶ against < 1 hr uncorrelated eclipses).
- **Substellar Companion & Solid-Body Exclusion:** `unWISE` 5σ nondetections (W1 > 17.8, W2 > 16.8 Vega) exclude stellar M dwarfs and warm L dwarfs across all 5 stars, while any dark ≤ 1 R_Jup body at P ≤ 100 d has maximum Keplerian eclipse duration ≤ 1.14 hr—requiring extended silicate dust streams (grain size ≥ 0.5 µm, dust mass ≥ 1.4–3.4 × 10¹⁸ g, parent asteroid diameters ≥ 10–13 km).

---

## Repository Structure & Reproducibility

```text
gaia-dr4-wd-planetary-debris/
├── README.md
├── LICENSE
├── requirements.txt
├── data/
│   ├── allsky_gaia_dr4_wd_debris_census.csv     # Complete 11-object all-sky census (4 benchmarks + 5 new + 2 crowded)
│   ├── five_new_wd_debris_discoveries.csv       # Clean 5-row summary table of new isolated debris WDs
│   ├── ztf_calibrated_wd_j0551_1230.csv         # Dark-sky + bright-check-star calibrated ZTF DR22 light curve
│   ├── ztf_calibrated_wd_j0738_2025.csv         # Dark-sky ZTF DR22 light curve showing 2019 & 2023-2025 gray dips
│   ├── ztf_calibrated_wd_j2239_6655.csv         # Dark-sky ZTF DR22 light curve of WD J2239+6655
│   ├── gpu_abbe_and_sed_summary.json            # GPU Monte Carlo coherence metrics & multi-band SED data
│   └── Montreal_Table_DA.txt                    # Pure-H DA cooling sequences (Bédard et al. 2020)
├── figures/
│   ├── rnaas_figure1.pdf                        # 4-panel publication composite figure
│   └── rnaas_figure1.png                        # 300 DPI PNG preview
├── paper/
│   ├── rnaas_note.tex                           # Exploratory AASTeX 6.3.1 [rnaas] draft (<1500 words)
│   └── rnaas_note.pdf                           # Compiled PDF manuscript
└── scripts/
    ├── 01_allsky_gaia_dr4_wd_debris_sweep.py    # Streams 100% of sky from gaiadr4.vari_summary
    ├── 02_vetting_ztf_and_gpu_debris_physics.py # Runs CUDA Abbe coherence MC & dust-stream mass bounds
    └── 03_make_figures.py                       # Reproduces figures/rnaas_figure1.pdf/.png offline from data/
```

Run offline verification and figure generation:
```bash
pip install -r requirements.txt
python scripts/02_vetting_ztf_and_gpu_debris_physics.py
python scripts/03_make_figures.py
```

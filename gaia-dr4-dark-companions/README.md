# Sub-$6\,M_\odot$ Dark Companions in *Gaia* DR4: Code & Machine-Readable Catalogs

Companion code, machine-readable candidate catalogs, raw epoch radial-velocity verification tables, Montreal DA white-dwarf cooling-grid models, and offline figure reproduction scripts for:

> **A Vetted Catalog of 86 Sub-$6\,M_\odot$ Dark-Companion Binary Candidates in *Gaia* DR4 with Raw Epoch Radial-Velocity Confirmations**  
> BroadbandBug (2026) — *Exploratory, unreviewed draft.*

---

## Overview

In *Gaia* Data Release 4 (DR4; released 2026 December 2), DPAC's `gaiadr4.bh_two_body_orbit` catalog reported 26 high-confidence dormant stellar-mass black holes (`confidence_level = 1`) above a $5\,M_\odot$ search floor ($M_2 \ge 6.03\,M_\odot$). This repository provides an end-to-end search and multi-modal vetting pipeline across **10 *Gaia* DR4 tables** (12 ADQL channel queries covering `nss_two_body_orbit(_supp)`, `nss_masses(_supp)`, `nss_orbital_alternative_validation_criteria_k1_a0` / `_k2_a0`, `rvs_two_body_orbit`, `nss_multiple_orbits(_supp)`, and `vari_compact_companion`) spanning the sub-$6\,M_\odot$ lower-mass-gap ($2.15\text{–}5.0\,M_\odot$) and neutron-star / super-$M_{\mathrm{Ch}}$ ($1.38\text{–}2.15\,M_\odot$) regimes.

Starting from 14,762 high-mass-function unique sources, our pipeline enforces:
1. **Exact $12\times 12$ / $14\times 14$ NSS covariance Monte Carlo companion-mass & luminosity-deficit cuts** ($M_{2,\mathrm{p16}} \ge 1.38\,M_\odot$, $M_{2,\mathrm{med}} \ge 1.48\,M_\odot$, and single-MS contrast $L_{\mathrm{MS}}(M_{2,\mathrm{p16}})/L_{1,\max} \ge 2.0$), plus main-sequence inner-binary contrast classification ($F_{\mathrm{MS+MS}}/F_1 \ge 1.0$ = "MS-triple-proof" Tier-1C).
2. **True `gaiadr4.all_source_astrometry` image-parameter cuts** (`ipd_gof_harmonic_amplitude < 0.08`, `ipd_frac_multi_peak <= 2`), bi-directional Astrometry $\leftrightarrow$ RV consistency, SB1 duty-cycle ($\ge 75\%$) & period-conflict rejection, $5''$ ($\Delta G \ge 4.0$) and $30''$ ($\Delta G \ge 2.5$) sky-isolation cuts, and literature exclusion across `bh_two_body_orbit`, El-Badry et al. (2024), Shahaf et al. (2023, 2024; 10,157 DR3 sources), Nelemans et al. (2026), and 40 SIMBAD compact-object papers via `gaiadr4.dr3_neighbourhood`.
3. **100% raw *Gaia* DR4 epoch RV & transit verification** across all surviving candidates (`gaiadr4.rvs_epoch_parameters_single`, zero entries in `rvs_epoch_parameters_double`, and `gaiadr4.nss_epoch_flags`; 4,571 raw epoch RVs analyzed), testing **2-parameter Keplerian velocity curves locked directly to the astrometric ephemeris $(P_{\mathrm{orb}}, e, T_0, \omega \bmod 180^\circ)$**.
4. **Multi-wavelength archival vetting & Montreal pure-H white-dwarf modeling** across SIMBAD, SDSS DR7 & LAMOST DR7 spectroscopy, GALEX, 2MASS, CatWISE2020, HEASARC X-ray/radio/gamma-ray catalogs, phase-binned ZTF $r$-band light curves, and multi-sector NASA *TESS* photometry.

This yields **86 ironclad compact-object binary candidates** (77 newly resolved in DR4; 80 with $P_{\mathrm{orb}} \le 2010\,\mathrm{d}$), led by **32 Tier-1 flagship systems** (3 Tier-1A `Orbital` solutions independently locked by raw DR4 epoch RVs and 29 Tier-1C MS-triple-proof astrometric binaries, including 4 in the lower mass gap and the 152 pc DA white dwarf `WDJ103912.88+173913.08`) and **54 Tier-2 clean isolated astrometric orbits**.

---

## Repository Layout

```text
gaia_dr4_compact_objects_repo/
├── README.md                                  # Documentation and catalog schema
├── LICENSE                                    # MIT (code) & CC-BY-4.0 (catalogs/figures)
├── pyproject.toml                             # Python package & dependency specification
├── requirements.txt                           # Pip/uv requirements
├── catalogs/
│   ├── gaia_dr4_tier1_32_candidates.csv       # 32 Tier-1 flagship vetted candidates
│   ├── gaia_dr4_all_86_vetted_candidates.csv  # Full 86-system vetted catalog
│   ├── dpac_gaia_dr4_bh26_benchmark.csv       # DPAC's 26 confirmed Gaia DR4 BHs for comparison
│   ├── wdj1039_nss_orbit.json                 # Full Gaia DR4 NSS parameters & 66-element covariance for WDJ1039
│   ├── wd1_sed_mass_model.json                # 10-band Montreal Table_DA + Althaus+2013 He-WD & DWD posteriors
│   ├── wd_sdss_photo.json                     # SDSS DR17 ugriz photometry for WDJ1039
│   └── tess_clean_stats.json                  # Multi-sector NASA TESS vetting metrics
├── data_epochs/
│   ├── flagship_raw_epoch_rvs.csv             # Raw Gaia DR4 epoch RVs for vetted candidates
│   ├── wdj1039_nss_transits.csv               # 73 Gaia DR4 spacecraft AL transits for WDJ1039+1739
│   ├── sdss_spectrum_wdj1039.csv              # Archival SDSS optical spectrum (spec-2593-54175-0120)
│   ├── Montreal_Table_DA.txt                  # Official Montreal pure-hydrogen cooling & photometry grid
│   └── cutout_3985781052856829440_ls-dr10.jpg # DESI Legacy Survey DR10 grz cutout (42" x 42")
├── figures/
│   ├── rnaas_figure1.pdf                      # Main 4-panel composite figure (RNAAS)
│   └── rnaas_figure1.png                      # 300 DPI PNG preview
├── paper/
│   └── rnaas_note.tex                         # AASTeX 6.3.1 [rnaas] manuscript source
└── src/
    ├── archive_clients.py                     # Verified ESA Gaia, CfA SIMBAD, Gaia@AIP, ARI, HEASARC TAP clients
    ├── orbit_physics.py                       # Mass-function, 12x12 covariance MC, MS-triple, Thiele-Innes solvers
    ├── step1_mine_gaiadr4.py                  # Queries 10 Gaia DR4 tables (12 ADQL channels) + BH benchmark
    ├── step2_vet_and_filter.py                # Covariance dark-mass cuts, all_source_astrometry & isolation filters
    ├── step3_verify_raw_epochs.py             # Ephemeris-locked (T0, omega) raw epoch RV & jackknife verifier
    ├── step4_multiwavelength_and_wd_fit.py    # 10-band Montreal Table_DA + He-WD/DWD & Tauris-Savonje (1999) model
    └── step5_reproduce_rnaas_figure.py        # Offline one-command reproduction of rnaas_figure1.pdf/.png
```

---

## Quickstart (100% Offline Verification & Figure Reproduction)

```bash
uv venv
uv pip install -r requirements.txt
python src/step2_vet_and_filter.py
python src/step3_verify_raw_epochs.py
python src/step4_multiwavelength_and_wd_fit.py
python src/step5_reproduce_rnaas_figure.py
```

---

## Column Dictionary (`gaia_dr4_all_86_vetted_candidates.csv` & `gaia_dr4_tier1_32_candidates.csv`)

| Column | Units | Description |
| :--- | :--- | :--- |
| `rank` | — | Priority rank across the 86 vetted candidates |
| `source_id` | — | *Gaia* DR4 unique 64-bit source identifier |
| `verification_class` | — | Vetting tier (`Tier-1A`, `Tier-1C`, or `Tier-2`) |
| `regime` | — | Companion mass regime (`Neutron Star / Super-MCh` or `Mass-Gap / Heavy NS`) |
| `solution_type` | — | *Gaia* DR4 orbital model (`Orbital` or `AstroSpectroSB1`) |
| `ra`, `dec` | deg | ICRS coordinates at epoch J2017.5 |
| `phot_g_mean_mag` | mag | *Gaia* DR4 mean $G$-band magnitude |
| `abs_g0`, `bp_rp0` | mag | Dereddened absolute magnitude $M_{G,0}$ and color $(G_{\mathrm{BP}} - G_{\mathrm{RP}})_0$ |
| `parallax` | mas | *Gaia* DR4 orbital parallax $\varpi$ |
| `period` | d | Orbital period $P_{\mathrm{orb}}$ |
| `eccentricity` | — | Orbital eccentricity $e$ |
| `semi_major_axis` | mas | Photocentric angular semi-major axis $\alpha_0$ |
| `inclination`, `arg_periastron`, `pos_ascending_node` | deg | Orbital inclination $i$, argument of periastron $\omega$, and ascending node $\Omega$ |
| `t_periastron` | d | Periastron epoch $T_0$ relative to J2017.5 (`J2010.0 + 2739.375 d`) |
| `m1_est` | $M_\odot$ | Adopted luminous primary mass $M_1$ (Montreal `Table_DA` + He-WD $0.361\,M_\odot$ for `WDJ1039`) |
| `m2_dark_med`, `m2_dark_p16`, `m2_dark_p84` | $M_\odot$ | Covariance-propagated median, 16th, and 84th percentile bounds on dark companion mass $M_2$ |
| `fr_if_single_ms` | — | Expected $G$-band flux ratio $F_2/F_1$ if $M_{2,\mathrm{p16}}$ were a single main-sequence star |
| `fr_if_inner_ms_bin` | — | Expected $G$-band flux ratio $F_{\mathrm{MS+MS}}/F_1$ if $M_{2,\mathrm{p16}}$ were an equal-mass MS+MS inner binary |
| `tuwe`, `significance` | — | Orbital goodness-of-fit unit weight error and $\alpha_0/\sigma_{\alpha_0}$ significance |
| `ipd_gof_harmonic_amplitude` | — | True single-star IPD scan-angle harmonic amplitude from `gaiadr4.all_source_astrometry` ($<0.08$) |
| `n_astro_transits_good`, `max_astro_phase_gap` | — | Good along-scan FOV transits used in NSS fit and largest orbital phase gap |
| `n_epoch_rvs` | — | Valid single-lined epoch RVs in `gaiadr4.rvs_epoch_parameters_single` |
| `k1_pred_kms`, `k1_epoch_signed_kms` | $\mathrm{km\,s^{-1}}$ | Astrometrically predicted $K_{1,\mathrm{pred}}$ and ephemeris-locked signed $K_1$ fit |
| `rv_redchi2_kepler`, `rv_delta_bic` | — | Reduced $\chi^2_\nu$ and $\Delta\mathrm{BIC}$ of the $(T_0,\omega)$-locked Keplerian RV fit over constant velocity |
| `in_gaiadr3_nss`, `partial_orbit_gt_2010d` | bool | Flags indicating prior preliminary `gaiadr3.nss_two_body_orbit` entry or $P_{\mathrm{orb}} > 2010\,\mathrm{d}$ |
| `simbad_id`, `simbad_otype`, `simbad_nbref` | — | Nearest SIMBAD identifier ($<8''$), object type, and bibliography count |
| `w1_minus_w2` | mag | CatWISE2020 mid-infrared color $W1 - W2$ |
| `ztf_summary` | — | ZTF $r$-band exposure count, standard deviation, and 20-bin orbital-phase-binned max dip (`binned_dip`) |

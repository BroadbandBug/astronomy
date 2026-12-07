# Resolving the Milky Way Keplerian-Decline Debate from 6 to 50 kpc with Multi-Tracer *Gaia* DR4 Astrometry, APOGEE DR17, and DESI DR1

> [!NOTE]
> **Status:** Exploratory, unreviewed research note and reproducible offline pipeline. Nothing in this directory has been peer-reviewed or submitted to a journal.

![Multi-tracer Gaia DR4 Milky Way rotation curve, parallax forensic audit, outer-disk disequilibrium, and SPARC RAR](./figures/rnaas_figure1.png)

## Overview

Pre-DR4 outer-disk Jeans analyses of *Gaia* DR2/DR3 red-giant branch (RGB) spectrophotometric catalogs reported a steepening decline in the Milky Way circular velocity curve beyond *R* ≈ 19 kpc approaching a Keplerian cutoff (*v*<sub>c</sub> ∝ *R*<sup>−1/2</sup>, *M*<sub>tot</sub> ≈ 2.06 × 10<sup>11</sup> *M*<sub>☉</sub>, Jiao et al. 2023; cored Einasto *M*<sub>200</sub> = 1.81 × 10<sup>11</sup> *M*<sub>☉</sub>, Ou et al. 2024; see also Eilers et al. 2019; Wang et al. 2023). As synthesized by Melchiorri & Ruchika (2026, *New Astronomy Reviews* 103, `arXiv:2608.10189`), such a low enclosed mass would simultaneously challenge standard ΛCDM dark-matter halos (*M*<sub>200</sub> ~ 10<sup>12</sup> *M*<sub>☉</sub>) and Modified Newtonian Dynamics (MOND), while outer-disk Jeans inferences remain vulnerable to spectrophotometric distance bias, radial truncation, halo contamination, and non-equilibrium perturbations (Koop et al. 2024; Oman et al. 2024).

Using **66-month *Gaia* DR4** astrometry across **five deterministic, offline-reproducible catalogs (165,436 stars total)** spanning *R* = 6–50 kpc—calibrated directly by 45,000 Magellanic Cloud red giants—we resolve the debate across four independent kinematic tracers:

1. **Direct *Gaia* DR4 Parallax Zero-Point Calibration & Outer-Disk Forensic Audit:**
   - **45,000** clean (`RUWE < 1.25`) Magellanic Cloud RGBs (**30,000** LMC at 49.59 ± 0.09 kpc, Pietrzyński et al. 2019; **15,000** SMC at 62.44 ± 0.47 kpc, Graczyk et al. 2020) establish a uniform *Gaia* DR4 red-giant parallax zero point of **−0.05922 ± 0.00025 mas** (LMC; −0.0626 to −0.0580 mas across *G* = 12.5–17.5) and **−0.05569 ± 0.00036 mas** (SMC).
   - Across **69,403** APOGEE DR17 RGBs relative to Bayesian StarHorse (Queiroz et al. 2023), *Gaia* DR4 varies by only **4.5 µas** across ten magnitudes (*G* = 9–19: −55.2 to −50.7 µas), whereas *Gaia* DR3 swung by **65.6 µas** (+0.8 µas at *G* = 11–13 to −64.8 µas at *G* = 17–19), exposing a large magnitude ramp missed by constant-offset (+0.017 mas) DR3 spectrophotometric training.
   - Auditing our exact Hogg et al. (2019) / Ou et al. (2024) Ridge replication (*N* = 34,149) with calibrated DR4 parallaxes (−0.056 mas) confirms < 4% agreement over 8–16 kpc but directly exposes outer-tail Eddington distance overestimation surging from **+11.1%** (18–20 kpc, +8.6σ) to **+32.4%** (20–22 kpc, *N* = 92, +11.4σ), **+52.6%** (22–25 kpc, *N* = 25, +8.0σ), and **+215.8%** (25–30 kpc, *N* = 8, +18.0σ). Even Bayesian StarHorse reaches +29.1% (20.8 kpc) and +67.8% (22.9 kpc).
   - A forward mock NFW Milky Way (*v*<sub>c</sub> ∝ *R*<sup>−0.07</sup>) with outer-disk truncation (*h*<sub>*R*</sub>: 3.0 → 1.9 kpc past 16 kpc) and 10% scatter (2.5% tail) reproduces Eddington rebound (+7.6%–+14.1%) and induces a spurious −4.7 to −7.0 km s<sup>−1</sup> drop under fixed *h*<sub>*R*</sub> = 3.0 kpc; switching APOGEE's outer scale length to *h*<sub>*R*</sub> = 2.0 kpc lifts *v*<sub>c</sub> by +4.7 to +6.7 km s<sup>−1</sup> (16.8–22.9 kpc).

2. **Real Moderate Inner-to-Mid-Disk Decline vs. Four Outer-Disk Breakdowns:**
   - Red-team causal splitting at 20–25 kpc shows strictly parallax-consistent RGBs (*z*<sub>ϖ</sub> < 1, *N* = 72, ⟨*R*⟩ = 21.0 kpc) still yield *v*<sub>c</sub> = **204.4 km s<sup>−1</sup>** (median *v*<sub>φ</sub> = 188.2 vs. 181.8 km s<sup>−1</sup> for overestimated stars). A moderate **−1.5 km s<sup>−1</sup> kpc<sup>−1</sup>** decline over 8–21 kpc is therefore real and identically reproduced by APOGEE StarHorse (**233.3 → 206.6 km s<sup>−1</sup>**, 7.1 → 20.8 kpc, *N* = 30,167), DESI `SpecDis` disk (**233.4 → 219.8 km s<sup>−1</sup>**, 11.4 → 16.7 kpc, *N* = 4,459), and **1,364** clean 6D DR4 Classical Cepheids (Skowron et al. 2019 mid-IR distances; 209 new DR4 RVs; **3.67×** sharper DR4 proper motions; **235.4 → 222.6 km s<sup>−1</sup>**, 7.1 → 17.0 kpc).
   - Past ~16–22 kpc, equilibrium Jeans assumptions fail simultaneously across four diagnostics: (i) coherent inward radial streaming ⟨*v*<sub>*R*</sub>⟩ plunging from +1 to +4 km s<sup>−1</sup> (11–14 kpc) to **−9.1 to −15.0 km s<sup>−1</sup>** (APOGEE 16–22 kpc), **−8.6 to −14.0 km s<sup>−1</sup>** (DESI `SpecDis`), and **−8.4 km s<sup>−1</sup>** (Cepheids); (ii) a vertical warp bending wave (⟨*v*<sub>*Z*</sub>⟩: +4.7 → −5.0 km s<sup>−1</sup> in APOGEE, +4.8 → −11.5 km s<sup>−1</sup> in Cepheids/DESI); (iii) a **−9.5 km s<sup>−1</sup>** azimuthal dip inside the anticenter wedge (−15° < *φ* < 0°: 212.5 vs. 222.0 km s<sup>−1</sup> at *R* ≈ 17.5 kpc); and (iv) halo interlopers (*v*<sub>φ</sub> < 100 km s<sup>−1</sup>) jumping from 0.4% (12.9 kpc) to **15.4%** uncut (**9.1%** even at [α/M] < 0.12) at 22.9 kpc.

3. ***Gaia* DR4 3D Halo Spherical Jeans & Non-Jeans Escape-Speed Bounds (*r* = 20–55 kpc):**
   - *Gaia* DR4 cuts faint halo tangential velocity noise by **2.87×–2.91×** over DR3 (median *σ*<sub>*vt*</sub> at 50 kpc drops from 61.6 to **21.5 km s<sup>−1</sup>** in DESI BHBs and 60.8 to **20.9 km s<sup>−1</sup>** in `SpecDis` halo giants), eliminating DR3's spurious outer anisotropy collapse (*β*<sub>BHB</sub>: +0.54 → +0.12; *β*<sub>SD</sub>: −0.11 → −1.59) and cleanly recovering *β*<sub>BHB</sub> = **+0.54 ± 0.06** at 50.1 kpc after per-shell 3D LMC reflex subtraction ([−8.9, −19.1, +23.7] km s<sup>−1</sup>).
   - A footprint-free, per-star magnitude-window (16.2 ≤ *g* ≤ 18.8) sightline MLE eliminates DESI's *g* ≥ 16.0 bright cutoff and measures BHB density slope ***α* = 4.30 ± 0.09** (4.55 ± 0.11 for *g* ≥ 16.5; Deason et al. 2011). Adopting *α* = 4.40 ± 0.30 across **3,701** Sgr-masked, LMC-subtracted DESI `MWS_BHB` stars yields ***v*<sub>c</sub> = 199.9 ± 9.3** (22.4 kpc), **191.5 ± 9.4** (27.9 kpc), **209.6 ± 11.0** (36.4 kpc), and **186.0 ± 10.1 km s<sup>−1</sup>** (50.1 kpc, *N* = 253), or ***M*(< 50.1 kpc) = 4.03 × 10<sup>11</sup> *M*<sub>☉</sub>**—nearly double Jiao et al. (2023)'s entire claimed Milky Way mass (2.06 × 10<sup>11</sup> *M*<sub>☉</sub>, 133.0 km s<sup>−1</sup>, which requires an unphysically flat *α*<sub>req</sub> = 2.53–2.78). Independently, **6,500** Sgr-masked, LMC-subtracted DESI `SpecDis` halo giants (*α* = 4.0 ± 0.4) yield **194.9 ± 12.4** (25.0 kpc), **205.9 ± 16.4** (34.6 kpc), and **219.7 ± 20.4 km s<sup>−1</sup>** (48.7 kpc).
   - Completely independent of *α* and Jeans equilibrium, **34** clean (`RUWE < 1.25`) Sgr-masked, LMC-subtracted DESI BHBs (2.1%–3.3% across 20–55 kpc) and **168** `SpecDis` halo giants (4.1%–11.4% across 20–60 kpc) exceed Jiao et al. (2023)'s point-mass escape velocity by **> 3σ**, whereas zero BHBs exceed *v*<sub>esc</sub> for 5.4 × 10<sup>11</sup> *M*<sub>☉</sub>.

4. **Full-Covariance Model Confrontation (*R* = 6–50 kpc) & SPARC RAR:**
   - Under Oman et al. (2024)-style correlated covariance across both McMillan (2017) (M17) and de Salas et al. (2019) B2 baryons:
     - **Jiao et al. (2023) Keplerian cutoff (*R* ≥ 19 kpc):** rejected at **6.5σ** (Δ*χ*<sup>2</sup> = +42.5) by APOGEE+BHB (**4.4σ** even at shallow *α* = 3.8) and **7.9σ** (Δ*χ*<sup>2</sup> = +61.9) including `SpecDis` halo giants.
     - **Ou et al. (2024) cored Einasto (1.81 × 10<sup>11</sup> *M*<sub>☉</sub>):** rejected at **4.9σ** (APOGEE+BHB) and **6.1σ** (with `SpecDis`).
     - **Standard ΛCDM NFW:** fits cleanly (*χ*<sup>2</sup>/dof = **5.03/11** M17, **5.56/11** B2; **8.54/14** all tracers) with a normal cosmological Milky Way halo ***M*<sub>200</sub> = 0.80–0.87 × 10<sup>12</sup> *M*<sub>☉</sub>** (*c*<sub>200</sub> = 13.1–16.2).
     - **Isolated MOND (*a*<sub>0</sub> = 1.2 × 10<sup>−10</sup> m s<sup>−2</sup>, RAR ν):** fits equally well (*χ*<sup>2</sup>/dof = **5.14/12**, *f*<sub>bar</sub> = 1.09 M17; **7.65/15** all tracers; negligible external field *e*<sub>ext</sub> ≤ 0.018 *a*<sub>0</sub>; B2: 7.48/12, *f*<sub>bar</sub> = 1.25).
     - **Universal SPARC Radial Acceleration Relation (*f*<sub>bar</sub> = 1, zero free parameters):** the 6–50 kpc Milky Way lies directly on the SPARC RAR (McGaugh et al. 2016) with **0.031–0.045 dex RMS** (M17; **0.065–0.073 dex** B2), well inside SPARC's 0.13 dex observed scatter.

## Caveats

- Outer-halo spherical Jeans modeling assumes quasi-steady spherical symmetry after Sgr masking and per-shell 3D LMC reflex subtraction; halo triaxiality and non-axisymmetric LMC dark-matter wake perturbations beyond 40 kpc remain systematic error sources.
- Halo circular velocities scale as sqrt(*α* − d ln *σ*<sub>*r*</sub><sup>2</sup>/d ln *r* − 2*β*); we propagate ±0.30–0.40 density-slope systematics and verify that Keplerian rejection holds down to *α* = 3.8 (4.4σ) and independently via 202 > 3σ escape-speed stars.
- Shifting solar azimuthal velocity *V*<sub>tot,☉</sub> from 247.3 to 248.5 km s<sup>−1</sup> shifts inferred *M*<sub>200</sub> by < 2% and leaves all model comparisons unchanged.

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — Compiled 3-page RNAAS-format Research Note draft and LaTeX source.
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel publication figure.
- [`data/gaia_dr4_apogee_rgb_disk.csv.gz`](./data/gaia_dr4_apogee_rgb_disk.csv.gz) — 86,720 APOGEE DR17 RGBs cross-matched to *Gaia* DR4 + DR3 with StarHorse, AstroNN, and ASPCAP flags.
- [`data/gaia_dr4_desi_bhb_halo.csv.gz`](./data/gaia_dr4_desi_bhb_halo.csv.gz) — 5,457 unique DESI DR1 `MWS_BHB` standard candles cross-matched to *Gaia* DR4 + DR3.
- [`data/gaia_dr4_desi_specdis_giants.csv.gz`](./data/gaia_dr4_desi_specdis_giants.csv.gz) — 23,007 DESI DR1 `SpecDis` v2.1 outer-disk and halo giants cross-matched to *Gaia* DR4 + DR3.
- [`data/gaia_dr4_classical_cepheids.csv.gz`](./data/gaia_dr4_classical_cepheids.csv.gz) — 5,252 *Gaia* DR4 Milky Way `DCEP` Classical Cepheids with DR3 astrometry/RVs and Skowron et al. (2019) mid-IR distances.
- [`data/gaia_dr4_lmc_smc_zp_calibration.csv.gz`](./data/gaia_dr4_lmc_smc_zp_calibration.csv.gz) — 45,000 Magellanic Cloud red giants (30,000 LMC + 15,000 SMC) for direct *Gaia* DR4 parallax zero-point calibration.
- [`data/summary_stats.json`](./data/summary_stats.json) — Machine-readable summary of every statistic, mock test, and full-covariance model fit reported in the manuscript.
- [`scripts/01_fetch_gaia_dr4_mw_rc.py`](./scripts/01_fetch_gaia_dr4_mw_rc.py) — Online fetcher rebuilding all five deterministic catalogs from ESA *Gaia* TAP, SDSS SAS, NOIRLab DataLab, DESI DR1 VACs, and VizieR.
- [`scripts/02_analyze_and_make_figure.py`](./scripts/02_analyze_and_make_figure.py) — 100% offline analysis script regenerating `data/summary_stats.json` and `figures/rnaas_figure1.{pdf,png}` in ~5 seconds.

## Offline Reproduction

```bash
pip install -r requirements.txt
python scripts/02_analyze_and_make_figure.py
```

To re-fetch the raw archive catalogs from public ESA *Gaia* DR4/DR3, SDSS-IV APOGEE DR17, DESI DR1, and VizieR endpoints:

```bash
python scripts/01_fetch_gaia_dr4_mw_rc.py
```

## License

Code is released under the [MIT License](./LICENSE). Derived catalogs, figures, and manuscript text are released under CC-BY-4.0.

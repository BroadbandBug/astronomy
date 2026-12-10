# Recovering Obscured and Intermediate-Type Active Galactic Nuclei Missed by *Euclid* DR1 Classification via He I* λ10833 and [Fe II] λ12570 Spectroscopy

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis built on public ESA *Euclid* DR1, NASA *Nancy Grace Roman Space Telescope* WFI commissioning (`r01009`, MAST), *Gaia* DR3/DR4, WISE, X-ray, and radio survey catalogs. This note has not been submitted to or peer-reviewed by any journal.

**Surveys:** ESA *Euclid* DR1 (NISP 1D RGS spectra, `spe_line_features`, `spe_classification`, `mer_catalogue`, `mer_morphology`) × NASA *Roman* WFI commissioning (`r01009`) × *Gaia* DR3/DR4 × AllWISE / CatWISE2020 × Assef et al. (2018) WISE AGN × eRASS1 / 2RXS × ASKAP RACS / NVSS / SUMSS / GLEAM × SIMBAD / NED / Milliquas / Quaia

**Key artifacts:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Figure 1 (PNG)](./figures/rnaas_figure1.png) · [Figure 1 (PDF)](./figures/rnaas_figure1.pdf) · [Explainer Video (MP4)](./video/explainer.mp4) · [33 Vetted AGNs (CSV)](./data/euclid_dr1_vetted_agn.csv) · [101-Target Multiwavelength Table (CSV)](./data/euclid_dr1_vetted_101_multiwave.csv) · [15,257-Galaxy Matched Baseline (CSV)](./data/euclid_dr1_baseline_sample.csv) · [Roman WFI Deblending (JSON)](./data/roman_wfi_agn_1638277490720182193.json)

## Overview

Automated classification in *Euclid* DR1 assigns `spe_qso_prob` ≈ 0 to narrow-line Type 2 and intermediate-type (Type 1.8/1.9) active galactic nuclei (AGNs), and the DR1 `spe_line_features` table omits forbidden [Fe II] λ12570. Pairing near-infrared metastable He I* λ10833 with simultaneous [Fe II] λ12570 + Paβ and He I* + Paγ deblending on red-grism (RGS) spectra isolates obscured and intermediate-type nuclei directly from slitless spectroscopy.

## Key Findings

From a complete, truncation-free *Euclid* DR1 Deep + Wide census of **24,095** [S III] λ9533 + Paβ galaxies at 0.255 ≤ *z* ≤ 0.450:

1. **Matched narrow-line baseline (*N* = 15,257; high-S/N S/N(Paβ) ≥ 8 subset *N* = 8,106):** `spe_line_features` left-censors `HeI10830` below S/N ≈ 5–6, so lower quantiles are censored while extreme ratios (He I* / Paβ ≥ 5) sit well above the detection floor; setting censored entries to zero yields catalog 99th percentiles of 2.87 (*N* = 15,257) and 2.38 (*N* = 8,106; median [S III] λ9533 / λ9071 = 2.25, [S III] / Paβ = 1.91).
2. **Red-grism vetting & simultaneous deblending (59 → 33 clean hosts):** Streaming strictly red-grism (λ<sub>max</sub> > 16,000 Å) 1D NISP spectra for all 59 `spe_qso_prob` < 0.10 catalog outliers (He I* / Paβ ≥ 5.0, S/N(He I*) ≥ 12), applying strict pixel hygiene (`(MASK & 1) == 0`, `MASK < 16`, `NDITH >= 2`, isolated variance-spike rejection, *J*<sub>E</sub>/*H*<sub>E</sub> agreement 0.84–1.17, zero [Fe II] dither-step flag, and *Gaia* DR4 star rejection), and fitting simultaneous two-Gaussian He I* + Paγ and [Fe II] + Paβ profiles (with a broad-wing-safe continuum) yields **33 clean galaxies** (31/33 with `spe_qso_prob` = 0.000, all ≤ 0.0026; 29/33 isolated within 5″):
   - **14 narrow-line extreme Type 2 hosts** (FWHM(He I*) < 1800 km/s, deblended He I* / Paβ = 4.42–12.26, median 7.17; all ≥ 3.0 after a 3 Å stellar Paβ absorption correction; 9/14 also satisfy S/N(Paβ) ≥ 8.0).
   - **14 broad-line Type 1.8/1.9 AGNs** (FWHM(He I*) = 1941–4028 km/s), where 9/14 had catalog He I* / Paβ ≥ 5.0 inflated by Paγ blending and broad-Paβ continuum bias, dropping to median 2.10 after deblending (approaching the 0.84–2.23 range of 12 Type 1 QSO benchmarks).
   - **5 moderate-ratio narrow-line hosts** (deblended He I* / Paβ = 1.61–2.87; 3/5 detected in eRASS1).
3. **External-catalog blind validation & 6 newly identified AGNs:** Despite `spe_qso_prob` ≤ 0.003, **27/33 (82%)** are independently corroborated in external AGN catalogs — **23** in Assef et al. (2018) WISE AGN (`R90`/`C75`), **17** in *Gaia* DR3 QSO candidates, **4** in SIMBAD (`PKS 0349−473`, `[VV2006] J175404.8+661349`, `ACT-S J052046−550823`, `Gaia DR3 4899139628271043072`), and **1** additional NED QSO (`1512028566662839536`). Yet **30/33** (including `PKS 0349−473`) lacked prior SIMBAD/NED redshifts, and **6/33** (4 narrow Type 2, 1 broad Type 1.9, 1 narrow eRASS1 host) have no prior AGN classification in those catalogs; **5/6** already show independent eRASS1 X-rays (2), ASKAP RACS radio continuum (3), or *W*1 − *W*2 ≥ 0.80 (1).
4. **Mid-IR dust, uncataloged [Fe II] λ12570, X-ray obscuration, and radio properties:**
   - **Hot dust vs. 30 unbiased random baseline controls** (30 drawn from S/N(Paβ) ≥ 8: 28 with clean red-grism spectra in the stack, 27 with deblended S/N(Paβ) ≥ 3.5, 25 with WISE matches): 22/33 (67%) overall and 10/14 Type 2 hosts exceed *W*1 − *W*2 ≥ 0.80 mag (medians 0.93 and 1.01 vs. 0.58 in the 30 random controls; Mann–Whitney *p* = 1.1 × 10<sup>−6</sup> overall, *p* = 8.9 × 10<sup>−5</sup> for Type 2).
   - **Uncataloged [Fe II] λ12570 / Paβ:** Narrow Type 2 hosts show median deblended [Fe II] / Paβ = 0.69 (10/14 with ≥ 0.60 and ≥ 4σ, up to 13.6σ in Deep host `-579546263503877545` and 8.5σ with [Fe II] / Paβ = 1.74 in newly identified WISE-bluer host `-621617372500022154`), significantly exceeding 27 clean-fit random controls (median 0.38, *p* = 6.9 × 10<sup>−4</sup>; matched S/N(Paβ) ≥ 8 Type 2 subset *N* = 9 retains median 0.68, *p* = 4.5 × 10<sup>−4</sup>), broad Type 1.8/1.9 hosts (0.15, *p* = 0.023), and Type 1 QSOs (0.06, *p* = 2.4 × 10<sup>−4</sup>). Narrow Type 2 hosts also stay elevated in Paβ-independent He I* / [S III] (0.85 vs. 0.63, *p* = 0.038), whereas [Fe II] / [S III] is lower (0.10 vs. 0.16) because [S III] / Paβ is strongly boosted in AGNs.
   - **X-ray obscuration split (`eRASS1-DE`):** **0/11 (0%)** narrow Type 2 hosts are X-ray detected (0/14 overall) vs. **9/11 (82%)** broad Type 1.8/1.9 hosts (two-sided Fisher's exact *p* = 2.2 × 10<sup>−4</sup>; pooling all 33 strictly by FWHM ≥ 1800 km/s gives 9/11 vs. 3/15, *p* = 0.0043).
   - **Radio continuum (10/33):** Radio-detected hosts show higher [Fe II] / Paβ across all 33 systems (0.76 vs. 0.17, *p* = 0.027), but within the narrow Type 2 subsample alone (5/14), radio-detected (0.68) and undetected (0.70) hosts do not differ (*p* = 0.70).
### Caveats & *Roman* WFI Commissioning Deblending

Key caveats are NISP's *R* ~ 450 resolution, four hosts with companions > 0.5 *F*<sub>*H*</sub> within 5″ (flagged via `brighter_neighbor_5arcsec`), and shallow all-sky X-ray/radio flux limits at *N* = 14. Inspecting five-band *Nancy Grace Roman Space Telescope* WFI commissioning imaging (`r01009`, visit `016`: 4-dither Level-3 coadds in `F106`, `F129`, `F158`, `F184` plus single-exposure Level-2 `wfi06` `F213`; zero saturated pixels on target or neighbor) covering flagged moderate-ratio narrow host `1638277490720182193` (*z* = 0.435, *W*1 − *W*2 = 1.21 mag; 1 of 4 flagged hosts) confirms **zero `< 3″` blends** and a compact red host (*r*<sub>50</sub> = 0.30″–0.37″, ellipticity 0.01–0.10, `F106 − F184 = +0.74 mag`). *Roman* cleanly separates the flagged > 0.5 *F*<sub>*H*</sub> companion at **3.12″** (Roman-to-Roman `3.10″–3.12″`, PA 11.4°), showing it is **0.64–0.81 mag (1.8–2.1×) fainter** in four-band Level-3 Kron photometry (`F106 = 19.45 vs. 20.26`, `F129 = 19.16 vs. 19.80`, `F158 = 18.89 vs. 19.54`, `F184 = 18.71 vs. 19.36 AB`, flux ratio ~0.55 in `F158`/`F184`) and **0.73 mag (2.0×) fainter** in matched *r* = 0.8″ `F213` aperture photometry (`18.95 vs. 19.68 AB`, matching `0.73–0.91 mag` across `F106–F184` in 0.8″ apertures, where `F184 = 18.92` vs. `F213 = 18.95 AB` is flat to 0.03 mag). While sub-3″ nuclear blending is ruled out, AllWISE's ~6″ beam still blends both galaxies (the 3.12″ neighbor has `F106 − F184 = +0.90 mag`). Zero of the 33 vetted AGNs fall in EDF-N commissioning grism frames (`r01033`/`r01042`/`r01048`, 106 baseline overlaps), where single-roll slitless trace crowding and uncalibrated commissioning dispersion currently preclude 1D cross-mission line ratios.

## Summary Figure

![Figure 1](./figures/rnaas_figure1.png)

## Explainer Video

[![Watch the 1:16 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:16)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project euclid_agn`.*

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — 3-page RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`video/explainer.mp4`](./video/explainer.mp4) · [`video/poster.png`](./video/poster.png) — 1080p silent motion-graphics explainer (1:16) and README preview frame
- [`data/euclid_dr1_baseline_summary.json`](./data/euclid_dr1_baseline_summary.json) — census counts, percentiles, and exact test *p*-values
- [`data/euclid_dr1_baseline_sample.csv`](./data/euclid_dr1_baseline_sample.csv) — 15,257-galaxy matched baseline (contains 8,106 S/N(Paβ) ≥ 8 subset)
- [`data/euclid_dr1_vetted_101_multiwave.csv`](./data/euclid_dr1_vetted_101_multiwave.csv) — 59 outliers + 30 random controls + 12 Type 1 QSOs
- [`data/euclid_dr1_vetted_agn.csv`](./data/euclid_dr1_vetted_agn.csv) — 33 clean RGS-vetted AGNs with deblended fits & classes
- [`data/euclid_dr1_featured_spectra.csv`](./data/euclid_dr1_featured_spectra.csv) — spike-cleaned rest-frame NISP 1D spectra + control stack
- [`data/roman_wfi_agn_1638277490720182193.json`](./data/roman_wfi_agn_1638277490720182193.json) — 5-band *Roman* WFI (`r01009`) commissioning deblending & photometry for `1638277490720182193`
- [`scripts/01_euclid_dr1_complete_census.py`](./scripts/01_euclid_dr1_complete_census.py) — truncation-free Deep + Wide TAP census
- [`scripts/02_extract_nisp_and_multiwave.py`](./scripts/02_extract_nisp_and_multiwave.py) — end-to-end RGS extraction, deblending & archive cross-match
- [`scripts/03_make_figure_and_stats.py`](./scripts/03_make_figure_and_stats.py) — offline reproduction of Figure 1 + all note statistics
- [`scripts/04_roman_wfi_deblending.py`](./scripts/04_roman_wfi_deblending.py) — standalone *Roman* WFI (`r01009`) 5-band deblending verification via MAST

## Reproduction

```bash
pip install -r requirements.txt

# 1. Optional: live full DR1 TAP census & RGS spectral extraction + cross-matches
python scripts/01_euclid_dr1_complete_census.py
python scripts/02_extract_nisp_and_multiwave.py

# 2. Offline figure, stats, and Roman WFI deblending verification
python scripts/03_make_figure_and_stats.py
python scripts/04_roman_wfi_deblending.py          # offline verification (--live queries MAST)

# 3. Optional: check RNAAS limits and recompile manuscript PDF
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

MIT License for original code; CC-BY-4.0 for original derived catalogs, manuscripts, figures, and explainer media. See [`LICENSE`](./LICENSE) and [`../LICENSE-DATA`](../LICENSE-DATA).

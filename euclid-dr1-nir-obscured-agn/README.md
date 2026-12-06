# Recovering Obscured and Intermediate-Type Active Galactic Nuclei Missed by *Euclid* DR1 Classification via He I* λ10833 and [Fe II] λ12570 Spectroscopy

> **Status:** Exploratory, unreviewed analysis — not submitted or peer-reviewed.

**Author:** BroadbandBug · **Data:** ESA *Euclid* DR1 (NISP 1D RGS spectra, `spe_line_features`, `spe_classification`, `mer_catalogue`, `mer_morphology`) × *Gaia* DR3/DR4 × AllWISE / CatWISE2020 × Assef et al. (2018) WISE AGN × eRASS1 / 2RXS × ASKAP RACS / NVSS / SUMSS / GLEAM × SIMBAD / NED / Milliquas / Quaia

**Key outputs:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Explainer Video (MP4)](./video/explainer.mp4) · [33 Vetted AGNs (CSV)](./data/euclid_dr1_vetted_agn.csv) · [Full 101-Target Extraction & Control Table (CSV)](./data/euclid_dr1_vetted_101_multiwave.csv) · [15,257-Galaxy Matched Baseline (CSV)](./data/euclid_dr1_baseline_sample.csv)

## Explainer Video

[![Watch the 1:26 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:26)](./video/explainer.mp4)*

## Results

Automated classification in *Euclid* DR1 assigns `spe_qso_prob ≈ 0` to narrow-line Type 2 and intermediate-type (Type 1.8/1.9) active galactic nuclei (AGNs), and the DR1 `spe_line_features` table omits forbidden `[Fe II] λ12570`.

From a complete, truncation-free *Euclid* DR1 Deep + Wide census of **24,095** `[S III] λ9533 + Paβ` galaxies at `0.255 ≤ z ≤ 0.450`:

1. **Matched narrow-line baseline (`N = 15,257`; high-S/N `Paβ ≥ 8` subset `N = 8,106`):** `spe_line_features` left-censors `HeI10830` below `S/N ≈ 5–6`, so lower quantiles are censored while extreme ratios (`He I* / Paβ ≥ 5`) sit well above the detection floor; setting censored entries to zero yields catalog 99th percentiles of `2.87` (`N = 15,257`) and `2.38` (`N = 8,106`; median `[S III] λ9533 / λ9071 = 2.25`, `[S III] / Paβ = 1.91`).
2. **Red-grism vetting & simultaneous deblending (`59 → 33` clean hosts):** Streaming strictly red-grism (`λ_max > 16,000 Å`) 1D NISP spectra for all 59 `spe_qso_prob < 0.10` catalog outliers (`He I* / Paβ ≥ 5.0`, `S/N(He I*) ≥ 12`), applying strict pixel hygiene (`(MASK & 1) == 0`, `MASK < 16`, `NDITH ≥ 2`, isolated variance-spike rejection, `J_E/H_E` agreement `0.84–1.17`, zero `[Fe II]` dither-step flag, and *Gaia* DR4 star rejection), and fitting simultaneous two-Gaussian `He I* + Paγ` and `[Fe II] + Paβ` profiles (with a broad-wing-safe continuum) yields **33 clean galaxies** (`31 / 33` with `spe_qso_prob = 0.000`, all `≤ 0.0026`; `29 / 33` isolated within `5"`):
   - **14 narrow-line extreme Type 2 hosts** (`FWHM(He I*) < 1800 km/s`, deblended `He I* / Paβ = 4.42–12.26`, median `7.17`; all `≥ 3.0` after a 3 Å stellar `Paβ` absorption correction; `9 / 14` also satisfy `S/N(Paβ) ≥ 8.0`).
   - **14 broad-line Type 1.8/1.9 AGNs** (`FWHM(He I*) = 1941–4028 km/s`), where `9 / 14` had catalog `He I* / Paβ ≥ 5.0` inflated by `Paγ` blending and broad-`Paβ` continuum bias, dropping to median `2.10` after deblending (approaching the `0.84–2.23` range of 12 Type 1 QSO benchmarks).
   - **5 moderate-ratio narrow-line hosts** (deblended `He I* / Paβ = 1.61–2.87`; `3 / 5` detected in eRASS1).
3. **External-catalog blind validation & 6 newly identified AGNs:** Despite `spe_qso_prob ≤ 0.003`, **27 / 33 (82%)** are independently corroborated in external AGN catalogs — **23** in Assef et al. (2018) WISE AGN (`R90`/`C75`), **17** in *Gaia* DR3 QSO candidates, **4** in SIMBAD (`PKS 0349−473`, `[VV2006] J175404.8+661349`, `ACT-S J052046−550823`, `Gaia DR3 4899139628271043072`), and **1** additional NED QSO (`1512028566662839536`). Yet **30 / 33** (including `PKS 0349−473`) lacked prior SIMBAD/NED redshifts, and **6 / 33** (`4` narrow Type 2, `1` broad Type 1.9, `1` narrow eRASS1 host) have no prior AGN classification in those catalogs; **5 / 6** already show independent eRASS1 X-rays (`2`), ASKAP RACS radio continuum (`3`), or `W1 − W2 ≥ 0.80` (`1`).
4. **Mid-IR dust, uncataloged `[Fe II] λ12570`, X-ray obscuration, and radio properties:**
   - **Hot dust vs. 30 unbiased random baseline controls** (`30` drawn from `S/N(Paβ) ≥ 8`: `28` with clean red-grism spectra in the stack, `27` with deblended `S/N(Paβ) ≥ 3.5`, `25` with WISE matches): `22 / 33` (`67%`) overall and `10 / 14` Type 2 hosts exceed `W1 − W2 ≥ 0.80` mag (medians `0.93` and `1.01` vs. `0.58` in the 30 random controls; Mann–Whitney `p = 1.1 × 10⁻⁶` overall, `p = 8.9 × 10⁻⁵` for Type 2).
   - **Uncataloged `[Fe II] λ12570 / Paβ`:** Narrow Type 2 hosts show median deblended `[Fe II] / Paβ = 0.69` (`10 / 14` with `≥ 0.60` and `≥ 4σ`, up to `13.6σ` in Deep host `-579546263503877545` and `8.5σ` with `[Fe II] / Paβ = 1.74` in newly identified WISE-bluer host `-621617372500022154`), significantly exceeding 27 clean-fit random controls (median `0.38`, `p = 6.9 × 10⁻⁴`; matched `S/N(Paβ) ≥ 8` Type 2 subset `N = 9` retains median `0.68`, `p = 4.5 × 10⁻⁴`), broad Type 1.8/1.9 hosts (`0.15`, `p = 0.023`), and Type 1 QSOs (`0.06`, `p = 2.4 × 10⁻⁴`). Narrow Type 2 hosts also stay elevated in `Paβ`-independent `He I* / [S III]` (`0.85` vs. `0.63`, `p = 0.038`), whereas `[Fe II] / [S III]` is lower (`0.10` vs. `0.16`) because `[S III] / Paβ` is strongly boosted in AGNs.
   - **X-ray obscuration split (`eRASS1-DE`):** **0 / 11 (0%)** narrow Type 2 hosts are X-ray detected (`0 / 14` overall) versus **9 / 11 (82%)** broad Type 1.8/1.9 hosts (two-sided Fisher's exact `p = 2.2 × 10⁻⁴`; pooling all 33 strictly by `FWHM ≥ 1800 km/s` gives `9 / 11` vs. `3 / 15`, `p = 0.0043`).
   - **Radio continuum (`10 / 33`):** Radio-detected hosts show higher `[Fe II] / Paβ` across all 33 systems (`0.76` vs. `0.17`, `p = 0.027`), but within the narrow Type 2 subsample alone (`5 / 14`), radio-detected (`0.68`) and undetected (`0.70`) hosts do not differ (`p = 0.70`).

**Caveats:** NISP's `R ~ 450` resolution, four hosts with bright companions `>0.5 F_H` within `5"` (flagged via `brighter_neighbor_5arcsec`), and shallow all-sky X-ray/radio flux limits at `N = 14`.

![Figure 1](./figures/rnaas_figure1.png)

## Layout & Reproduction

```text
euclid-dr1-nir-obscured-agn/
├── data/
│   ├── euclid_dr1_baseline_summary.json       # Census counts, percentiles, and exact test p-values
│   ├── euclid_dr1_baseline_sample.csv         # 15,257-galaxy matched baseline (contains 8,106 Paβ>=8 subset)
│   ├── euclid_dr1_vetted_101_multiwave.csv    # 59 outliers + 30 random controls + 12 Type 1 QSOs
│   ├── euclid_dr1_vetted_agn.csv              # 33 clean RGS-vetted AGNs with deblended fits & classes
│   └── euclid_dr1_featured_spectra.csv        # Spike-cleaned rest-frame NISP 1D spectra + control stack
├── figures/rnaas_figure1.{pdf,png}
├── video/{explainer.mp4,poster.png}
├── paper/rnaas_note.{tex,pdf}
└── scripts/
    ├── 01_euclid_dr1_complete_census.py       # Truncation-free Deep + Wide TAP census
    ├── 02_extract_nisp_and_multiwave.py       # End-to-end RGS extraction, deblending & archive cross-match
    └── 03_make_figure_and_stats.py            # Offline reproduction of Figure 1 + all note statistics
```

```bash
pip install -r requirements.txt
python scripts/01_euclid_dr1_complete_census.py   # optional: full DR1 TAP census
python scripts/02_extract_nisp_and_multiwave.py   # optional: live RGS extraction + cross-matches
python scripts/03_make_figure_and_stats.py        # offline figure & stats reproduction
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

Code: MIT. Catalogs, figures, and text: CC-BY-4.0. Uses ESA *Euclid* DR1, ESA *Gaia* DR3/DR4, AllWISE, CatWISE2020, Assef et al. (2018), eRASS1, 2RXS, NVSS, SUMSS, GLEAM, ASKAP RACS, SIMBAD, and NED.

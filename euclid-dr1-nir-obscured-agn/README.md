# X-Ray-Silent Obscured Active Nuclei and Radiative Shocks in *Euclid* DR1 via He I* λ10833 and Uncataloged [Fe II] λ12570 Spectroscopy

> **Status:** Exploratory, unreviewed analysis — not submitted or peer-reviewed.

**Author:** BroadbandBug · **Data:** ESA *Euclid* DR1 (NISP 1D spectra, `spe_line_features`, `spe_classification`, `mer_catalogue`, `mer_morphology`, `phz_physical_parameters`) × *Gaia* DR4 × AllWISE / CatWISE2020 × eRASS1 / 2RXS × ASKAP RACS / NVSS / SUMSS / GLEAM × SIMBAD

**Key outputs:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [27 Vetted Candidates (CSV)](./data/euclid_dr1_27_strictly_vetted.csv) · [Full 95-Target Vetting & Control Table (CSV)](./data/euclid_dr1_vetted_95_multiwave.csv) · [8,106-Galaxy Unbiased Baseline (CSV)](./data/euclid_dr1_baseline_sample.csv)

## Results

Automated spectral classification in *Euclid* DR1 identifies unobscured broad-line quasars reliably, but assigns `spe_qso_prob ≈ 0` to narrow-line obscured Type 2 and intermediate-type active galactic nuclei (AGNs), while the DR1 `spe_line_features` catalog omits forbidden `[Fe II] λ12570`.

From a complete, truncation-free *Euclid* DR1 Deep + Wide census of **24,095** `[S III] λ9533 + Paβ` galaxies at `0.255 ≤ z ≤ 0.450`:

1. **Unbiased narrow-line baseline (`N = 8,106`):** Selecting solely on `S/N(Paβ) ≥ 8.0` and `S/N([S III] λ9533) ≥ 10.0` (`FWHM < 1200 km/s`, `spe_qso_prob < 0.10`) without cutting on `He I* λ10833` yields a median `[S III] λ9533 / λ9071 = 2.25`, median `[S III] λ9533 / Paβ = 1.91`, and a 99th-percentile `He I* λ10833 / Paβ = 2.38`.
2. **27 strictly vetted extreme `He I*` galaxies (`spe_qso_prob < 0.10`):** Extracting raw combined 1D NISP FITS pixels (`(MASK & 1) == 0`, `MASK < 16`, `NDITH ≥ 2`) across all 59 catalog outliers with `He I* / Paβ ≥ 5.0` yields **27 clean systems** passing multi-pixel profile checks, a conservative 3 Å rest-frame stellar `Paβ` absorption correction (`He I* / Paβ_corr ≥ 3.0`), slitless-to-broadband `J_E / H_E` continuum verification (`0.91–1.17`), and *Gaia* DR4 foreground-star rejection.
3. **Blind validation & 23 uncatalogued discoveries:** The selection blindly recovers **4 known AGNs and radio galaxies** that *Euclid* DR1 assigned `spe_qso_prob = 0.000` — including Parkes radio galaxy **PKS 0349−473** (`He I* / Paβ = 13.6`, `[Fe II] / Paβ = 2.37`), Seyfert `[VV2006] J175404.8+661349`, and two eRASS1 *Gaia* AGNs — alongside **23 previously uncatalogued SIMBAD discoveries**.
4. **Uncataloged `[Fe II] λ12570`, WISE hot dust, and X-ray / radio dichotomy:**
   - **23 / 27 (85%)** satisfy the Stern et al. (2012) mid-IR AGN torus criterion `W1 − W2 ≥ 0.80` mag (median `1.04` mag vs. `0.69` mag in luminous `Paβ` controls, `p = 0.0014`), while **4 / 27** (`W1 − W2 = 0.54–0.73` mag) lie below standard mid-IR color cuts.
   - **14 / 27 (52%)** show `>5σ` uncataloged `[Fe II] λ12570` emission (up to `17.5σ` in Deep-field host `-579546263503877545` and `11.6σ` with `[Fe II] / Paβ = 1.83` in WISE-bluer host `-621617372500022154`), compared with `0 / 12` unobscured Type 1 quasars (median `[Fe II] / Paβ = 0.02`).
   - **7 / 14 (50%)** of the `>5σ` `[Fe II]` hosts have radio continuum detections (ASKAP RACS, NVSS, SUMSS, GLEAM) versus **0 / 13 (0%)** of the `<5σ` `[Fe II]` hosts (Fisher's exact `p = 0.0058`), linking `[Fe II] / Paβ = 0.6–2.4` to jet/outflow radiative shocks.
   - Inside the German eROSITA hemisphere (`eRASS1-DE`, `21 / 27` targets), **0 / 10 (0%)** of `[Fe II]`-strong (`≥4.5σ`) narrow-line hosts are X-ray detected versus **5 / 11 (45%)** of low-`[Fe II]` hosts (`p = 0.035`), separating heavily X-ray-obscured Type 2 and radio-shocked nuclei from less attenuated Type 1.8/1.9 broad-`He I*` AGNs (`FWHM = 1840–4466 km/s`).

**Caveats:** NISP's `R ~ 450` slitless resolution blends weak satellite lines near `Paγ`, and two Wide-field candidates (`-803122453362658685` and `-448024396551326668`) have companions `>0.5 F_H` within `5"` (flagged via `brighter_neighbor_5arcsec` in the catalog).

![Figure 1](./figures/rnaas_figure1.png)

## Layout & Reproduction

```text
euclid-dr1-nir-obscured-agn/
├── data/
│   ├── euclid_dr1_baseline_summary.json       # Census counts, percentiles, and exact test p-values
│   ├── euclid_dr1_baseline_sample.csv         # 8,106-galaxy unbiased narrow-line baseline
│   ├── euclid_dr1_vetted_95_multiwave.csv     # 59 extreme candidates + 24 SF controls + 12 Type 1 QSOs
│   ├── euclid_dr1_27_strictly_vetted.csv      # 27 strictly vetted obscured AGNs & shocked hosts
│   └── euclid_dr1_featured_spectra.csv        # Clean rest-frame NISP 1D spectra + SF control stack
├── figures/rnaas_figure1.{pdf,png}
├── paper/rnaas_note.{tex,pdf}
└── scripts/
    ├── 01_euclid_dr1_complete_census.py       # Truncation-free Deep + Wide TAP census
    ├── 02_extract_nisp_and_multiwave.py       # Raw NISP 1D FITS pixel extraction & archive cross-match
    └── 03_make_figure_and_stats.py            # Offline reproduction of Figure 1 + all note statistics
```

```bash
pip install -r requirements.txt
python scripts/03_make_figure_and_stats.py   # offline
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

Code: MIT. Catalogs, figures, and text: CC-BY-4.0. Uses ESA *Euclid* DR1, ESA *Gaia* DR4, AllWISE, CatWISE2020, eRASS1, 2RXS, NVSS, SUMSS, GLEAM, ASKAP RACS, and SIMBAD.

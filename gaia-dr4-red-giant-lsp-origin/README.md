# Antipodal RV Phase-Locking, Astrometric Wobble Absence, and Reversed <i>G</i><sub>BP</sub>–<i>G</i><sub>RP</sub> Color-Hysteresis in <i>Gaia</i> DR4 Red-Giant Long Secondary Periods

> **Exploratory, unreviewed research note.** Public ESA *Gaia* DR4 archive analysis testing binary-companion hypotheses (Soszyński et al. 2021; Goldberg et al. 2024; Iwanek et al. 2026) against intrinsic oscillatory convective modes (Saio et al. 2015; Courtney-Barrer et al. 2026) for red-giant Long Secondary Periods (LSPs; Wood Sequence D).

![Four-pillar Gaia DR4 resolution of red-giant Long Secondary Periods](figures/rnaas_figure1.png)

## Key Findings

Using four deterministic, all-sky *Gaia* DR4 tables—all 4,428 `Pulsation*` orbits in `nss_two_body_orbit`, an untruncated all-sky sample of all 4,993 cool giants (`BP − RP > 2.0`, `P = 250–1,500 d`, `K < 5.0 km/s`) pooling every spectroscopic/combined `solution_type` (with 7 missing `gaia_source` parallaxes recovered from `nss_acceleration_astro` and `0` hits in `nss_two_body_orbit_supp`), 6,738 normal `SB1` controls, and all 36,794 period-matched stars parsed from all 74,674 O-rich (71,992) and C-rich (2,682) LPV–RV stars in `vari_long_period_variable` joined to `all_source_rvs`—we find four independent lines of evidence against a binary/dust-eclipse origin for Galactic Sequence D LSPs:

1. **155° Antipodal RV Phase-Locking (`p = 4.2 × 10⁻⁹⁹`):**
   - Across **1,235** O-rich Sequence D LSPs (`BP − RP ≥ 1.8`, `P = 250–1,500 d`, `K < 3.5 km/s`; median `P = 512 d`, `K = 2.07 km/s`, `e = 0.297`—27× larger than Nicholls et al. 2009), apparent periastra lock sharply at **ω = 237.7° ± 2.4°** (`R = 0.428`, Rayleigh `Z = 226.5`, `p = 4.2 × 10⁻⁹⁹`), tightening to `R = 0.500` (`Z = 141.5`, `ω = 232.6°`) in 566 confirmed multi-periodic Sequence D stars (median `P_LSP / P_prim = 7.85`).
   - Above `K ≈ 3.5 km/s` at identical periods, radial Miras (`N = 169`) flip **155° antipodally** to **ω = 82.9°** (`Z = 68.3`), matching Cepheids/RR Lyrae (`N = 974`, `98.3°`, `Z = 757.8`).
   - Blindly pooling all **1,615** cool giants (`BP − RP > 2.2`, `P = 350–1,200 d`, `K < 3.5 km/s`) across all `solution_type`s yields `ω = 240.4°` (`Z = 198.5`, `p = 6.5 × 10⁻⁸⁷`), driven by 1,205 `Pulsation*` (`Z = 259.8`) and 121 LPV-matched stars (`Z = 19.8`), whereas 112 `SB1*` (`p = 0.95`), 298 cool `AstroSpectroSB1` (`p = 0.47`), all 6,738 `SB1` controls (`Z = 0.23`, `p = 0.80`), and all 1,386 cool `AstroSpectroSB1` (`Z = 0.09`, `p = 0.91`) are strictly isotropic.
   - Under Gaia's receding-`+z` RV sign convention, superior-conjunction behind-star dust (`ν + ω_1 = 270°`, Goldberg et al. 2024; verified in 416 low-`e` O-LSPs with light minima at `256.2°`, `Z = 348.9`) predicts `p(ω) ∝ 1 − e sin ω` peaking at `270°` (`R_max = ē/2`), whereas periastron transits (`ν + ω_1 = 90°`, Soszyński et al. 2021) peak at `90°`. Observed `R` exceeds `ē/2` by **1.7–4.3×** across every eccentricity bin (`0.222` vs. `0.051` at `e < 0.15`; `0.589` vs. `0.205` at `0.35–0.50`; `0.488` vs. `0.286` above `0.50`) and lies `32°` off `270°`: a von Mises fit beats behind-star bias (`ΔBIC = +222.8`) and transit bias (`Δ ln L = +449.2`).

2. **Model-Independent Raw RV Skewness (`p = 8.1 × 10⁻²⁰`):**
   - Bypassing Keplerian orbit fitting, `all_source_rvs.rv_skewness` tracks `cos ω` (`ρ = +0.414` in controls) and is null in `SB1` (`0.000`, `p = 0.91`) and Sequence E ellipsoidal (`+0.010`, `p = 0.95`) binaries.
   - O-rich LSPs are strongly negative (`−0.116`, 61.8% < 0, `p = 8.1 × 10⁻²⁰`; `−0.138` in Sequence D), confirmed independently in **15,078** strict non-NSS O-rich LSPs (`−0.024`, `p = 3.4 × 10⁻¹⁴`; `−0.017` at `500–1,500 d`, `p = 1.3 × 10⁻³`) and **230** C-rich Sequence D LSPs (`−0.140`, `p = 3.8 × 10⁻³`). O-Miras (`−0.438`, `p = 2.2 × 10⁻⁸`) and Cepheids (`−0.110`, `p = 1.6 × 10⁻⁶`) are also negative, whereas C-Miras flip positive (`+0.170` NSS; `+0.208` LPV, `p = 3.3 × 10⁻⁸`).

3. **Direct 3D Astrometric Wobble Guillotine (`p = 5.2 × 10⁻⁵⁰`; `f_bin < 6.4%`–`12.3%`):**
   - A companion (`M_2 sin i ≈ 0.09 M_☉`) driving `K ≈ 2.2 km/s` at `P ≈ 500 d` must produce reflex wobble `α_1 ≥ α_pred = a_1 sin i · ϖ` (stellar radii `θ_* ~ 0.8–1.6 mas` exceed `α_pred`, and forward dust scattering near inferior conjunction does not amplify `α_1`).
   - Across all **1,148** nearby (`ϖ > 0.5 mas`, `ϖ/σ_ϖ > 10`) cool giants (including all 7 recovered `flags = 0` `JerkColour` stars, all period-matched LSPs; `0` hits in `nss_two_body_orbit_supp`), period-locked LSPs (`|ln(P_RV / P_phot)| < 0.15`, `A_G ≥ 0.03 mag`, `K < 4.0 km/s`, `N = 144`) show **0/36 (0.0%)** orbital astrometric wobble (`AstroSpectroSB1` or `RUWE > 1.4`; median `RUWE = 1.04`, up to `α_pred = 0.308 mas`; `1/37` if `A_G ≥ 0.02`) at `α_pred ≥ 0.10 mas`, versus **874/896 (97.5%)** in non-matched binaries (`p = 5.2 × 10⁻⁵⁰`; defined-`RUWE` `0/33` vs. `874/883 = 99.0%`, `p = 1.3 × 10⁻⁵²`). Conservatively counting `flags = 0` `JerkColour` accelerations (excluding 9 `flags = 1` solutions) gives **3/36 (8.3%, `p = 1.4 × 10⁻⁴²`)**.
   - Unsaturated `G ≥ 7.0` stars at `α_pred ≥ 0.06 mas` yield **1/74 (1.4%)** orbital [`4/74 (5.4%)` incl. `JerkColour`] vs. **925/954 (97.0%)** (`p = 1.4 × 10⁻⁸⁶` [`1.7 × 10⁻⁷⁹`]), bounding `f_bin < 6.4%` [`< 12.3%`] at 95% CL conditional on NSS binary completeness. Same-catalog LPV-matched stars (`G ≥ 7, K < 4, α_pred ≥ 0.08 mas`) give **0/40** [`3/40`] vs. **15/20 (75.0%)** (`p = 2.9 × 10⁻¹⁰` [`1.7 × 10⁻⁷`]); simultaneous 4D-matched (`G ∈ [7, 10.5], BP − RP > 2.5, K < 4, α_pred ∈ [0.10, 0.30]`) give **0/24** vs. **33/38 (86.8%)** (`p = 1.2 × 10⁻¹²`); and `α_pred / σ_ϖ ≥ 8` gives **0/24** vs. **245/250 (98.0%)** (`p = 6.5 × 10⁻³⁰`), overturning Iwanek et al. (2026).

4. **Reversed <i>G</i><sub>BP</sub> → <i>G</i> → <i>G</i><sub>RP</sub> Color-Hysteresis Loop & Failure of Dust Saturation (`p < 10⁻³⁰⁰`):**
   - Calibrating `(t_periastron, ω)` against `vari_long_period_variable.model_rv_phase` at J2017.5 (`N = 686`, `R = 0.9636`, residual `−2.6°`) verifies `Δφ(BP − RP) < 0` means `G_RP` leads `G_BP` by `Δt_lag = −(Δφ / 360°) P`.
   - Across **36,794** matched O+C LPV–RV stars, Miras show strictly **positive** color phase lag (`+2.20°` O-rich, `N = 512`, `p = 3.4 × 10⁻²²`; `+7.80°` C-rich, `N = 509`, `p = 2.2 × 10⁻⁷⁹`), whereas LSPs (`A_RV < 3.5`) invert universally **negative** at `500–1,500 d`: **`−7.07°`** (`+12.3 d`, `N = 7,506`, `p < 10⁻³⁰⁰`; `−7.26°` alias-excluded `N = 5,624`) in O-rich and **`−6.80°`** (`+15.8 d`, `N = 303`, `p = 3.2 × 10⁻³²`) in C-rich giants, monotonic across `BP → G → RP` (`−5.76°`, `−1.14°`).
   - Short SRVs give `+0.63°`; Sequence E ellipsoidal binaries (`N = 7,043`) average `−0.73°`, drifting to `−2.72°` at `1,000–1,450 d` (`−1.39°` at `P ≥ 500, A_RV > 8`), still well above Sequence D (`−9.22°`). Matched O-Mira (`G < 13.5, BP − RP ∈ [3.5, 5.0], 300–500 d`: `−5.79°`, `N = 1,609` vs. `+2.94°`, `N = 35`, `p = 6.0 × 10⁻⁵`) and C-Mira (`−7.13°` vs. `+5.95°`) boxes, bright (`G_BP < 11`: `−6.40°`), and high-latitude (`|b| ≥ 35°`: `−4.54°`) controls hold.
   - Uniform thin-screen extinction yields `Δφ ≡ 0°`. While partially covering thick-head + thin-tail cometary dust clouds (Soszyński et al. 2021) yield negative lags via optical-depth saturation (`−7.66°` in a `κ_BP / κ_RP = 2.8` toy), saturation vanishes as `A_G → 0`. Instead, O-LSP `Δφ` remains full-strength at tiny amplitudes (**`−7.02°`** at `A_G < 0.08 mag`, `N = 4,620` vs. `−7.51°` at `0.25–0.50 mag`), scales from `−1.51°` to `−11.19°` with `BP − RP` at fixed `P = 500–650 d`, and follows chemistry in `A_BP / A_RP` (`2.03` O vs. `1.32` C), establishing non-adiabatic oscillatory convective modes.

## Explainer Video

[![Watch the 1:16 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:16)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project red_giant_lsp`.*

## Repository Contents

| Path | Description |
| --- | --- |
| [paper/rnaas_note.pdf](paper/rnaas_note.pdf) | Compiled 3-page RNAAS-format research note (148-word abstract, 1,467 total words, 1 figure) |
| [paper/rnaas_note.tex](paper/rnaas_note.tex) | LaTeX source (`aastex631` `rnaas` style) |
| [figures/rnaas_figure1.pdf](figures/rnaas_figure1.pdf) | Publication 4-panel figure (`.pdf` and `.png`) |
| [video/explainer.mp4](video/explainer.mp4) | 1080p silent motion-graphics explainer (1:16) and README preview frame ([`video/poster.png`](video/poster.png)) |
| [scripts/01_fetch_and_build_tables.py](scripts/01_fetch_and_build_tables.py) | Reproducible ESAC *Gaia* DR4 TAP fetcher producing all four deterministic `.csv.gz` tables (including `nss_acceleration_astro` parallax recovery) |
| [scripts/02_analyze_and_make_figure.py](scripts/02_analyze_and_make_figure.py) | 100% offline analysis script generating `data/summary_stats.json`, benchmark target table, and `figures/rnaas_figure1.{pdf,png}` |
| [data/gaia_dr4_pulsation_catalog.csv.gz](data/gaia_dr4_pulsation_catalog.csv.gz) | All 4,428 `Pulsation*` orbits in *Gaia* DR4 joined to `gaia_source`, `all_source_rvs`, and multiband `vari_long_period_variable` |
| [data/gaia_dr4_allsky_cool_agb_nss.csv.gz](data/gaia_dr4_allsky_cool_agb_nss.csv.gz) | Untruncated all-sky catalog of 4,993 cool-giant NSS orbits across all `solution_type`s with LPV period-match flags and recovered `JerkColour` parallaxes |
| [data/gaia_dr4_control_sb1_rvs.csv.gz](data/gaia_dr4_control_sb1_rvs.csv.gz) | 6,738 normal `SB1` control binaries with `all_source_rvs.rv_skewness` |
| [data/gaia_dr4_lpv_rv_hysteresis.csv.gz](data/gaia_dr4_lpv_rv_hysteresis.csv.gz) | All 36,794 period-matched (`1:1` and `2:1`) O-rich and C-rich LPV–RV stars parsed from all 74,674 O+C LPV–RV sources |
| [data/nearby_astrometric_lsp_targets.csv.gz](data/nearby_astrometric_lsp_targets.csv.gz) | 51 nearby benchmark Sequence D LSP targets (`α_pred ≥ 0.08 mas`; `0` orbital wobble, `5` `acc_flags = 0`, `4` `acc_flags = 1`) |
| [data/summary_stats.json](data/summary_stats.json) | Machine-readable record of all statistical tests and red-team controls |

## Offline Reproduction

```bash
pip install -r requirements.txt
python scripts/02_analyze_and_make_figure.py
```

To re-fetch all raw tables directly from the ESA *Gaia* DR4 TAP archive before running the offline analysis:

```bash
python scripts/01_fetch_and_build_tables.py
python scripts/02_analyze_and_make_figure.py
```

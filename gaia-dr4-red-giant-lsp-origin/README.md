# Antipodal RV Phase-Locking, Astrometric Wobble Absence, and Reversed <i>G</i><sub>BP</sub>–<i>G</i><sub>RP</sub> Color-Hysteresis in <i>Gaia</i> DR4 Red-Giant Long Secondary Periods

> **Exploratory, unreviewed research note.** Public ESA *Gaia* DR4 archive analysis testing binary-companion hypotheses (Soszyński et al. 2021; Goldberg et al. 2024; Iwanek et al. 2026) against intrinsic oscillatory convective modes (Saio et al. 2015; Courtney-Barrer et al. 2026) for the century-old mystery of red-giant Long Secondary Periods (LSPs; Wood Sequence D).

![Four-pillar Gaia DR4 resolution of red-giant Long Secondary Periods](figures/rnaas_figure1.png)

## Key Findings

Using four deterministic, all-sky *Gaia* DR4 tables—all 4,428 `Pulsation*` orbits in `nss_two_body_orbit`, an untruncated all-sky sample of all 4,993 cool giants (`BP − RP > 2.0`, `P = 250–1,500 d`, `K < 5.0 km/s`) pooling every spectroscopic/combined `solution_type` without pipeline cuts, 6,738 normal `SB1` controls, and all 36,794 period-matched stars parsed from all 74,674 O-rich (71,992) and C-rich (2,682) LPV–RV stars in `vari_long_period_variable` joined to `all_source_rvs`—we find four independent lines of evidence against a binary/dust-eclipse origin for the bulk of Galactic Sequence D LSPs:

1. **155° Antipodal RV Phase-Locking (`p = 4.2 × 10⁻⁹⁹`):**
   - Across **1,235** O-rich Sequence D LSPs (`BP − RP ≥ 1.8`, `P = 250–1,500 d`, `K < 3.5 km/s`; median `P = 512 d`, `K = 2.07 km/s`, `e = 0.297`—27× larger than Nicholls et al. 2009), apparent periastra lock sharply at **ω = 237.7° ± 2.4°** (`R = 0.428`, Rayleigh `Z = 226.5`, `p = 4.2 × 10⁻⁹⁹`), tightening to `R = 0.500` (`Z = 141.5`, `ω = 232.6°`) in 566 confirmed multi-periodic Sequence D stars (median `P_LSP / P_prim = 7.85`).
   - Above `K ≈ 3.5 km/s` at identical periods, radial Miras (`N = 169`) flip **155° antipodally** to **ω = 82.9°** (`Z = 68.3`), matching Cepheids/RR Lyrae (`N = 974`, `98.3°`, `Z = 757.8`).
   - Pooling all **1,615** cool AGB stars (`BP − RP > 2.2`, `P = 350–1,200 d`, `K < 3.5 km/s`) blindly across *all* `solution_type`s still yields `ω = 240.4°` (`Z = 198.5`, `p = 6.5 × 10⁻⁸⁷`), whereas 6,738 `SB1` controls (`Z = 0.23`, `p = 0.80`) and 1,386 cool-AGB `AstroSpectroSB1` binaries (`Z = 0.09`, `p = 0.91`) are strictly isotropic.
   - Observed `R` exceeds maximal periastron-transit bias (`1 − e sin ω`, `R_max = e/2` centered at 270°) by **2.6–3.5×** across every eccentricity bin and lies 32° off 270° (`ΔBIC = +222.8`); behind-star bias (`1 + e sin ω` at 90°) sits in the opposite hemisphere (`Δ ln L = +449.2`).

2. **Model-Independent Raw RV Skewness (`p = 8.1 × 10⁻²⁰`):**
   - Bypassing Keplerian orbit fitting, `all_source_rvs.rv_skewness` tracks `cos ω` (`ρ = +0.411` in controls) and is null in `SB1` (`0.000`, `p = 0.91`) and Sequence E ellipsoidal (`+0.010`, `p = 0.95`) binaries.
   - O-rich LSPs are strongly negative (`−0.116`, 61.8% < 0, `p = 8.1 × 10⁻²⁰`; `−0.138` in multi-periodic Sequence D), confirmed independently in 16,224 non-NSS O-rich LSPs (`−0.033`, `p = 7.5 × 10⁻²⁴`) and 230 C-rich Sequence D LSPs (`−0.140`, `p = 3.8 × 10⁻³`), opposite to C-rich Miras (`+0.208`, `p = 3.3 × 10⁻⁸`).

3. **Direct 3D Astrometric Wobble Guillotine (`p = 2.3 × 10⁻⁴⁶`; `f_bin < 6.7%`):**
   - A faint/substellar companion (`M_2 sin i ≈ 0.09 M_☉`, flux ratio `< 10⁻⁵`) driving `K ≈ 2.2 km/s` at `P ≈ 500 d` must produce photocentric wobble `α_1 ≥ α_pred = a_1 sin i · ϖ` (opaque dust shifts the photocentre in the same direction, amplifying `α_1`).
   - Across all 1,141 nearby (`ϖ > 0.5 mas`, `ϖ/σ_ϖ > 10`) cool giants with zero `solution_type` filter, period-locked LSPs (`|ln(P_RV / P_phot)| < 0.15`, `A_G ≥ 0.03 mag`, `K < 4.0 km/s`) exhibit **0/33 (0.0%)** astrometric wobble (`AstroSpectroSB1` or `RUWE > 1.4`; median `RUWE = 1.04`, up to `α_pred = 0.294 mas`) at `α_pred ≥ 0.10 mas`, versus **874/896 (97.5%)** of non-matched cool-AGB binaries in the exact same `(BP − RP, P, K)` box (Fisher `p = 2.3 × 10⁻⁴⁶`).
   - Unsaturated `G ≥ 7.0` stars at `α_pred ≥ 0.06 mas` yield **1/71 (1.4%)** vs. **925/954 (97.0%)** (`p = 1.4 × 10⁻⁸³`), placing a 95% Clopper–Pearson upper bound of **`f_bin < 6.7%`** on Keplerian companions, confirmed in strictly brightness-matched (`G ∈ [7.0, 10.5]`, `0/24` vs. `251/256`, `p = 3.8 × 10⁻³⁰`) and amplitude-matched (`K ∈ [1.5, 4.0] km/s`, `0/35` vs. `451/466`, `p = 2.5 × 10⁻⁴²`) subsets.

4. **Universal Reversed <i>G</i><sub>BP</sub> → <i>G</i> → <i>G</i><sub>RP</sub> Color-Hysteresis Loop (`p < 10⁻³⁰⁰`):**
   - Cross-calibrating `nss_two_body_orbit` `(t_periastron, ω)` against `vari_long_period_variable` `model_rv_phase` at J2017.5 (`N = 686`, `R = 0.9636`, residual `−2.6°`) verifies `y(t) = y_0 + A cos[2π f (t − t_ref) + φ]`, so `Δφ(BP − RP) = φ_BP − φ_RP > 0` means `BP` leads `RP` and `Δφ < 0` means `RP` leads `BP` by `Δt_lag = −(Δφ / 360°) P`.
   - Across all 36,794 matched O+C LPV–RV stars (zero NSS selection), radial Miras show strictly **positive** color phase lag (`+2.20°` O-rich, `p = 3.4 × 10⁻²²`; `+7.80°` C-rich, 97% > 0, `p = 2.2 × 10⁻⁷⁹`, `Δt_lag = −8.1 d`), whereas Sequence D LSPs invert universally **negative** in *both* chemistries at `P = 500–1,500 d`: **`−7.07°`** (`Δt_lag = +12.3 d`, `N = 7,506`, `p < 10⁻³⁰⁰`) in O-rich and **`−6.80°`** (`Δt_lag = +15.8 d`, `N = 303`, `p = 3.2 × 10⁻³²`) in C-rich giants, progressing monotonically across `BP → G → RP` (`−5.76°`, `−1.14°` in O-LSPs; `−4.70°`, `−1.41°` in C-LSPs).
   - Sequence E ellipsoidal binaries (`N = 7,043`, `−0.73°`, `+0.6 d`) and short-period SRVs (`N = 4,988`, `+0.63°`) remain near zero. Within an identical `(G_BP < 14, BP − RP ∈ [3.2, 4.5], P ∈ [350, 650] d)` control box, O-LSPs (`N = 2,403`) give `−7.13°` (`p = 1.5 × 10⁻¹⁹⁷`) vs. `+5.95°` (`p = 1.4 × 10⁻¹¹`) for C-Miras; super-bright (`G_BP < 11`, `−6.40°`, `p = 4.4 × 10⁻²⁹`) and Galactic-pole (`|b| ≥ 35°`, `−4.54°`, `p = 7.4 × 10⁻⁵`) controls rule out instrumental or extinction bias.
   - Because optical-depth dust extinction is linear in magnitude (`Δm_λ = 1.086 τ_λ`), constant-law dust eclipses force `Δφ ≡ 0°`. Combined with chemistry-matched `A_BP / A_RP` ratios (`2.03` O-LSP vs. `2.25` O-Mira; `1.32` C-LSP vs. `1.57` C-Mira) and `Δt_lag` rising steeply from `0 d` to `+21 d` with envelope coolness `BP − RP`, these results establish that Galactic Sequence D LSPs arise predominantly from intrinsic non-adiabatic oscillatory convective modes.

## Repository Contents

| Path | Description |
| --- | --- |
| [paper/rnaas_note.pdf](paper/rnaas_note.pdf) | Compiled 3-page RNAAS-format research note (146-word abstract, 1,500 total words, 1 figure) |
| [paper/rnaas_note.tex](paper/rnaas_note.tex) | LaTeX source (`aastex631` `rnaas` style) |
| [figures/rnaas_figure1.pdf](figures/rnaas_figure1.pdf) | Publication 4-panel figure (`.pdf` and `.png`) |
| [scripts/01_fetch_and_build_tables.py](scripts/01_fetch_and_build_tables.py) | Reproducible ESAC *Gaia* DR4 TAP fetcher producing all four deterministic `.csv.gz` tables |
| [scripts/02_analyze_and_make_figure.py](scripts/02_analyze_and_make_figure.py) | 100% offline analysis script generating `data/summary_stats.json`, benchmark target table, and `figures/rnaas_figure1.{pdf,png}` |
| [data/gaia_dr4_pulsation_catalog.csv.gz](data/gaia_dr4_pulsation_catalog.csv.gz) | All 4,428 `Pulsation*` orbits in *Gaia* DR4 joined to `gaia_source`, `all_source_rvs`, and multiband `vari_long_period_variable` |
| [data/gaia_dr4_allsky_cool_agb_nss.csv.gz](data/gaia_dr4_allsky_cool_agb_nss.csv.gz) | Untruncated all-sky catalog of 4,993 cool-giant NSS orbits across all `solution_type`s with LPV period-match flags |
| [data/gaia_dr4_control_sb1_rvs.csv.gz](data/gaia_dr4_control_sb1_rvs.csv.gz) | 6,738 normal `SB1` control binaries with `all_source_rvs.rv_skewness` |
| [data/gaia_dr4_lpv_rv_hysteresis.csv.gz](data/gaia_dr4_lpv_rv_hysteresis.csv.gz) | All 36,794 period-matched (`1:1` and `2:1`) O-rich and C-rich LPV–RV stars parsed from all 74,674 O+C LPV–RV sources |
| [data/nearby_astrometric_lsp_targets.csv.gz](data/nearby_astrometric_lsp_targets.csv.gz) | 46 nearby benchmark Sequence D LSP targets (`α_pred ≥ 0.08 mas`) showing zero astrometric wobble |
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

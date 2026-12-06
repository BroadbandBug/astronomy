# Direct 3D Spectroscopic and Asteroseismic Spin–Orbit Obliquity Tomography Above the Kraft Break in <i>Gaia</i> DR4

> **Exploratory, unreviewed research note.** Public ESA *Gaia* DR4, SDSS/APOGEE DR17, LAMOST MRS, and high-resolution echelle archive analysis testing primordial spin–orbit obliquity above the 6,500 K Kraft break in wide non-eclipsing astrometric binaries (`a ≈ 0.3–5 AU`, zero tidal realignment) and non-radial g-mode Slowly Pulsating B (`SPB`) stars.

![Gaia DR4 3D spectroscopic and asteroseismic spin-orbit obliquity tomography above the Kraft break](figures/rnaas_figure1.png)

## Key Findings

Combining four deterministic, public archive tables—**38,190** across-Kraft-break *Gaia* DR4 `Orbital` + `AstroSpectroSB1` binaries (`flags = 0`, `sig > 12`, `G_BP − G_RP < 0.75`, `vbroad > 5 km/s`, `ϖ > 0.3 mas`, `ϖ/σ_ϖ > 10`; **653** `vari_eclipsing_binary` matches vetoed → **34,554** non-EB main-sequence binaries with `P = 30–2,600 d`, **26,742** above `6,500 K`: **20,563** pure `Orbital` + **6,179** `AstroSpectroSB1`, including **4,140** ultra-clean single-transit `Orbital` binaries with `N_tr ≥ 5, σ_v < 8 km/s, sig > 20, T_eff = 6.5–11 kK`), **6,871** bright slow-rotating red-giant controls (**844** pure `Orbital`), **1,135** strictly deduplicated non-EB pulsators/controls (`SPB` **44**, `BCEP` **20**, `CEP` **22**, `DSCT|SXPHE` **831**, `ELL` **128**, `BE|GCAS` **90**), and **1,204** unique external high-resolution `v sin i` matches (**799** pure `Orbital`: APOGEE DR17 **787**, LAMOST MRS Sun et al. 2021 **425**, Zorec & Royer 2012 **21**)—yields four main findings:

1. **Strong Primordial Alignment Above the Kraft Break & Sharp `e ≈ 0.50` Isotropy Collapse:**
   - In `4,140` clean single-transit `Orbital` binaries (`med σ_v = 1.7–2.4 km/s`, zero tidal realignment at `a ≈ 1–4 AU`), low-eccentricity (`e < 0.15`, `N = 938`) radiative-envelope primaries follow `v sin i ∝ sin i_orb`, rising **2.50×** from **27.9 km/s** (pole-on `sin i_orb < 0.55`) to **69.6 km/s** (edge-on `> 0.90`; `ρ = +0.358`, `p = 9.7 × 10⁻³⁰`).
   - Exact 3D spherical forward-modeling (`cos i_* = cos i_orb cos ψ + sin i_orb sin ψ cos φ`, `ψ ~ Rayleigh(σ_ψ)`, `T_eff`-detrended log-normal `v_eq`) yields **σ_ψ = 8°** (`68%` CI **2°–12°**, `v_eq = 65.5 km/s`, **ΔBIC = +138.2** over 3D isotropy), refuting universal primordial or internal-gravity-wave (IGW) spin-flipping above `6,500 K`.
   - As orbital eccentricity rises, alignment decays monotonically and collapses to 3D isotropy above `e ≈ 0.50`: `σ_ψ` opens from **8°** (`ΔBIC = +138.2`, `2.50×`) at `e < 0.15`, to **25°** (`+61.7`, `1.68×`, `p = 7.8 × 10⁻¹³`) at `0.15–0.30`, **85°** (`+4.7`, `1.64×`) at `0.30–0.50`, and flips isotropic at `0.50–0.70` (**ΔBIC = −2.9**, `ρ = +0.035`, `p = 0.38`) and `0.70–0.95` (`ρ = +0.043`, `p = 0.43`, edge/pole **58.8 / 57.9 km/s = 1.02×**), with edge-on medians dropping and pole-on medians rising toward isotropic `(π/4) v_eq`.
   - Across all `20,563` pure `Orbital` binaries, edge/pole falls smoothly across seven eccentricity bins (**2.20× → 1.92× → 1.72× → 1.51× → 1.37× → 1.20× → 1.11×**, `p = 3.2 × 10⁻⁶⁶ → 0.41`) at constant `σ_i = 2.4°–2.6°` and `gof = 2.0–2.2`. Tightening astrometric precision (`sig > 12 → 25 → 40 → 60`, `σ_i < 2.5°`, `gof < 1.5`) monotonically sharpens `e < 0.15` edge/pole (**2.17× → 2.38× → 2.37× → 2.81×**, `N = 279`, `p = 8.0 × 10⁻⁶`) while keeping `e > 0.55` null (`p = 0.99` at `sig > 40`, `p = 0.20` at `sig > 60`).

2. **Multivariate HC3 Interaction Law, Dual Physical Channels, and Kraft-Break Continuity:**
   - In HC3 OLS of `log10(vbroad)` controlling simultaneously for `T_eff`, `M_G,0`, ZAMS brightness excess `ΔM_G,0`, `log P`, `log a_0`, `G`, `log sig`, `gof`, `σ_v`, and `σ_RV`, all hot pure `Orbital` binaries (`N = 12,287`) yield **β(log sin i_orb) = +0.704 ± 0.037** (`t = +19.2`, `p = 6.3 × 10⁻⁸²`) and **e × log sin i_orb = −0.859 ± 0.094** (`t = −9.2`, `p = 4.0 × 10⁻²⁰`). Clean single-transit binaries (`N = 4,140`) confirm **+0.587 ± 0.052** (`p = 1.4 × 10⁻²⁹`) and **−0.716 ± 0.123** (`t = −5.8`, `p = 5.5 × 10⁻⁹`), with null direct `e` (`p = 0.67`) and null `σ_RV` (`p = 0.18`).
   - Across the `6,500 K` Kraft break (`6.5–10.5 kK`), low-`e` slopes remain **+0.59 to +0.76** (`p ≤ 8.1 × 10⁻¹⁴`; **+0.32** at `10.5–14.5 kK`) vs. flat high-`e` (**+0.06 to +0.14** across `7.0–14.5 kK`) and a **7.5× weaker** slow-rotating red-giant pure-`Orbital` control (**β = +0.093 ± 0.024**, `N = 844`).
   - Photometric ZAMS offsets cleanly resolve two distinct aligned channels:
     - *Definite primordial MS+MS binaries* (`ΔM_G,0 > 0.45`, zero WDs; `N = 5,270`): **β_sini = +0.674** (`p = 3.6 × 10⁻²⁸`), **e × log sin i = −0.664** (`p = 2.0 × 10⁻⁵`), **σ_ψ = 20°** (`ΔBIC = +54.5`, edge/pole `2.31×`) at `e < 0.20`, independently confirmed in kinematically young thin-disk stars (`v_tan < 20 km/s`: `ρ = +0.180`, `p = 2.5 × 10⁻⁵`).
     - *Single-star-brightness / post-mass-transfer WD+AF channel* (`ΔM_G,0 < 0.15`, zero SB2 light; `N = 4,583`): even tighter low-`e` alignment (**β_sini = +0.726**, `p = 4.8 × 10⁻³⁹`; **e × log sin i = −0.957**, `p = 4.3 × 10⁻¹²`; **σ_ψ = 2°**, `ΔBIC = +89.0`, `2.60×` → `ΔBIC = −2.7`, `1.05×` at `e > 0.45`), elevated circularity (`29.3%` vs. `20.9%` in the dark-WD mass-function window `0.025–0.12 M_☉`), and stronger alignment in kinematically older (`v_tan > 40 km/s`) stars (`ρ = +0.451`, `p = 2.2 × 10⁻²⁶`).
   - Zero-WD, zero-SB2 `AF + faint M-dwarf` binaries (`M_2 < 0.45 M_☉`, flux ratio `< 0.01`, `N = 271`) independently replicate **+0.312** (`p = 2.8 × 10⁻⁴`) at `e < 0.25` vs. **−0.045** (`p = 0.76`) at `e > 0.55`. Wide `nss_resolved_pair` tertiaries surge **1.52×** at `e > 0.35` (`6.93%` vs. `4.57%`, `p = 8.3 × 10⁻¹⁰`), yet isolated binaries (`N = 8,593 / 2,790`) preserve the full transition (`+0.274 → +0.042`).

3. **Independent Asteroseismic 3D Mode Tomography in Slowly Pulsating B (`SPB`) Stars:**
   - Completely independent of spectroscopy, **44** strictly deduplicated non-EB `SPB` astrometric binaries (`med T_eff = 14.0 kK`, `0%` EBs, isotropic `med |cos i_orb| = 0.427`) exhibit photometric pulsation amplitude `σ_G` anti-correlated with `|cos i_orb|` (**ρ = −0.444**, `p = 2.5 × 10⁻³`; `IQR_G`: **−0.358**, `p = 0.017`; edge/pole **15.2 / 10.1 mmag**), sharpening to **ρ = −0.621** (`p = 1.6 × 10⁻³`) in symmetric light curves (`|skew| < 0.3`, `N = 23`), accompanied by aligned `vbroad` (`ρ = +0.327`, `p = 0.048`, `N = 37`).
   - This provides direct 3D observational confirmation of aligned prograde sectoral dipole (`l = 1, m = ±1 ∝ sin i`) gravity modes in hot B stars, contrasted cleanly against null `BCEP` (`+0.011`, `p = 0.96`), radial `CEP` (`−0.081`, `p = 0.72`), `DSCT|SXPHE` (`N = 831`, `−0.012`, `p = 0.73`), and opposite-sign ellipsoidal `ELL` (`N = 128`, `+0.092`, `p = 0.30`).

4. **External High-Resolution Spectroscopy & Red-Team Pipeline Audits:**
   - *External high-res `v sin i` (`N = 1,204` unique hot matches; `799` pure `Orbital`):* APOGEE DR17 (`787`, `e < 0.25`: `+0.238`, `p = 5.8 × 10⁻⁶` vs. `e > 0.50`: `p = 0.36`), LAMOST MRS (`425`, `cal = +0.874`), and Zorec & Royer 2012 (`21`, `cal = +0.917`) show zero differential `(vbroad − v sin i_ext)` bias vs. `sin i_orb` (`ρ = +0.025`, `p = 0.39`), and external `v sin i_ext` independently reproduces **2.06×** (`61.9 / 30.1 km/s`, `p = 4.6 × 10⁻⁶`) collapsing to **0.89×** (`p = 0.79`) at `e > 0.50` (**2.18× → 1.05×**, `ρ = +0.175`, `p = 6.2 × 10⁻⁷` in pure `Orbital`).
   - *Sky symmetry & crowding:* Prograde (`i < 90°`: `+0.273`, `p = 6.7 × 10⁻⁷⁹`) and retrograde (`i > 90°`: `+0.275`, `p = 5.2 × 10⁻⁸⁰`; `f(< 90°) = 50.0%`, `p = 0.92`) match identically; uncrowded `|b| > 20°` yields **+0.390** (`p = 1.5 × 10⁻⁵¹`) vs. **+0.019** (`p = 0.73`).
   - *Pipeline systematics exposed & neutralized:*
     1. Faint `vbroad_nb_transits = 0` fallback broadening inflates `σ_v` (`30–38 km/s`); neutralized by our primary clean single-transit sample (`N_tr ≥ 5, σ_v < 8 km/s`, `N = 4,140`, `med σ_v = 1.7–2.4 km/s`).
     2. In `AstroSpectroSB1`, high-`K_1` (`12–25 km/s`) SB2 periastron line-splitting inflates high-`e` `vbroad` (`+0.168`), whereas clean low-`K_1` (`1–6 km/s`) replicates `+0.293 → −0.081`; `Orbital` and `AstroSpectroSB1` are therefore never pooled.
     3. `vari_classifier_result` contains multiple classifier rows per `source_id`; strict deduplication is enforced throughout (`80` rows → `44` unique `SPB` stars).
     4. `BE|GCAS` (`N = 90`, `med |cos i| = 0.739`) fails its `vbroad` cross-check (`192.7 km/s` at `|cos i| > 0.7` vs. `175.4 km/s` at `< 0.5`) and is excluded from physical disk-alignment claims.

## Repository Contents

| Path | Description |
| --- | --- |
| [paper/rnaas_note.pdf](paper/rnaas_note.pdf) | Compiled 3-page RNAAS-format research note (141-word abstract, 1,428 total words, 1 figure) |
| [paper/rnaas_note.tex](paper/rnaas_note.tex) | LaTeX source (`aastex631` `rnaas` style) |
| [figures/rnaas_figure1.pdf](figures/rnaas_figure1.pdf) | Publication 4-panel figure (`.pdf` and [`.png`](figures/rnaas_figure1.png)) |
| [scripts/01_fetch_gaia_dr4_hot_obliquity.py](scripts/01_fetch_gaia_dr4_hot_obliquity.py) | Reproducible ESA *Gaia* DR4 TAP + CfA VizieR (APOGEE DR17, LAMOST MRS, Zorec & Royer 2012) fetcher producing all four deterministic `.csv.gz` tables |
| [scripts/02_analyze_and_make_figure.py](scripts/02_analyze_and_make_figure.py) | 100% offline analysis script generating `data/summary_stats.json` and `figures/rnaas_figure1.{pdf,png}` |
| [data/gaia_dr4_hot_obliquity_orbits.csv.gz](data/gaia_dr4_hot_obliquity_orbits.csv.gz) | 38,190 clean *Gaia* DR4 across-Kraft-break `Orbital` + `AstroSpectroSB1` binaries (`flags = 0`, `sig > 12`) with `nss_masses`, `ap_xp`, `ap_rvs`, `vari_eclipsing_binary` veto, and `nss_resolved_pair` flags |
| [data/gaia_dr4_red_giant_vbroad_control.csv.gz](data/gaia_dr4_red_giant_vbroad_control.csv.gz) | 6,871 bright slow-rotating red-giant astrometric controls (`844` pure `Orbital` + `6,027` `AstroSpectroSB1`) |
| [data/gaia_dr4_pulsator_3d_tomography.csv.gz](data/gaia_dr4_pulsator_3d_tomography.csv.gz) | 1,135 strictly deduplicated non-EB pulsators and ellipsoidal controls (`SPB`, `BCEP`, `CEP`, `DSCT|SXPHE`, `ELL`, `BE|GCAS`) with `vari_summary` photometry and `i_orb` |
| [data/external_highres_vsini_xmatch.csv.gz](data/external_highres_vsini_xmatch.csv.gz) | 1,204 unique external high-resolution `v sin i` matches (`799` pure `Orbital`: APOGEE DR17, LAMOST MRS Sun et al. 2021, Zorec & Royer 2012) |
| [data/summary_stats.json](data/summary_stats.json) | Machine-readable record of all 3D Rayleigh obliquity deconvolutions, HC3 interaction OLS models, Kraft-break profiles, SPB mode tomography, and red-team controls |

## Offline Reproduction

```bash
pip install -r requirements.txt
python scripts/02_analyze_and_make_figure.py
```

To re-fetch all raw tables directly from the public ESA *Gaia* DR4 TAP and CfA VizieR archives before running the offline analysis:

```bash
python scripts/01_fetch_gaia_dr4_hot_obliquity.py
python scripts/02_analyze_and_make_figure.py
```

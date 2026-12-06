# Photometric Starspot Spin–Orbit Tomography of 286,199 *Gaia* DR4 Astrometric Binaries (Confirmed with *Kepler*) and Post-Mass-Transfer White-Dwarf Binaries

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis built on public ESA *Gaia* Data Release 4 (DR4) and the NASA *Kepler* rotation catalog of Santos et al. (2021, ApJS, 255, 17). This note has not been submitted to or peer-reviewed by any journal.

**Surveys:** ESA *Gaia* DR4 (`nss_two_body_orbit`, `vari_rotation_modulation`, `vari_eclipsing_binary`, `nss_orbital_alternative_validation_criteria_k1_a0`) × NASA *Kepler* (Santos et al. 2021)

**Key artifacts:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Figure 1 (PNG)](./figures/rnaas_figure1.png) · [Figure 1 (PDF)](./figures/rnaas_figure1.pdf) · [Explainer Video (MP4)](./video/explainer.mp4) · [WD+MS Catalog (CSV)](./data/wd_ms_post_mt_spin_orbit.csv) · [Kepler Cross-Match (CSV)](./data/kepler_gaia_dr4_spin_orbit.csv) · [Summary Stats (JSON)](./data/spin_orbit_summary_stats.json)

## Overview

Measuring the stellar obliquity $\psi$ between a star's spin axis and its companion's orbital angular momentum has historically been limited to $\sim 10^2$ bright stars via Rossiter–McLaughlin or spectroscopic $v\sin i$ measurements, which hit rotational-broadening noise floors ($v_{\mathrm{eq}} \lesssim 5\,\mathrm{km\,s^{-1}}$) in old cool dwarfs. Rotational starspot modulation provides an orthogonal geometric probe: foreshortening and limb darkening modulate the observed photometric spot amplitude monotonically with stellar inclination $\sin i_\star$, with no velocity floor (Mazeh et al. 2015).

Combining *Gaia* DR4 astrometric orbital inclinations $\sin i_{\mathrm{orb}}$ with all-sky *Gaia* DR4 rotational modulation amplitudes (`max_activity_index_g`, $A_G$) across **286,199** strictly eclipse-vetted main-sequence binaries ($P > 50\,\mathrm{d}$; `279,373` `Orbital` + `6,826` `AstroSpectroSB1`) — and independently cross-validating on **2,298** NASA *Kepler* rotators ($S_{\mathrm{ph}}$, Santos et al. 2021) — establishes population-scale cool-star spin–orbit alignment, maps a $7.0\sigma$ eccentricity–obliquity law, and audits magnetic rejuvenation, spin–orbit alignment, and orbital circularization across **2,604** post-mass-transfer white-dwarf + main-sequence (WD+MS) binaries.

## Key Findings

### 1. Multi-Spacecraft Detection & Systematic Controls ($\beta \equiv \partial\log_{10} A / \partial\sin i_{\mathrm{orb}}$, HC3 SEs)

Because $\sigma_i < 12^\circ$ depletes face-on orbits (`7.4%` with $\sin i < 0.50$ vs. `13.4%` isotropic) and couples $\sin i_{\mathrm{orb}}$ to $G$ ($r = +0.093$), we supplement linear OLS controls ($G_{\mathrm{BP}} - G_{\mathrm{RP}}$, $M_G$, $G$, $\log_{10} P_{\mathrm{orb}}$) with **nonparametric 4D fixed effects** across `6,091` $(G, G_{\mathrm{BP}} - G_{\mathrm{RP}}, M_G, \log_{10} P_{\mathrm{orb}})$ cells. We avoid conditioning primary fits on astrometric `significance` or $\sigma_i$, which act as colliders jointly affected by $\sin i_{\mathrm{orb}}$ and photometric variability.

| Sample / Control | $N$ | $\beta$ (HC3 / 4D FE) | $t$-stat | Two-sided $p$ |
| :--- | :---: | :---: | :---: | :---: |
| ***Gaia* DR4 All MS+MS (4D nonlinear FE, 6,091 cells)** | 284,525 | **$+0.0713 \pm 0.0030$** | **$+24.04$** | **$1.5 \times 10^{-127}$** |
| *Gaia* DR4 All MS+MS (linear HC3 OLS) | 286,199 | $+0.0863 \pm 0.0031$ | $+28.27$ | $1.5 \times 10^{-175}$ |
| *Gaia* `Orbital` MS+MS (4D nonlinear FE) | 277,729 | $+0.0752 \pm 0.0030$ | $+25.13$ | $3.4 \times 10^{-139}$ |
| *Gaia* `AstroSpectroSB1` (all / $50\text{--}300\,\mathrm{d}$) | 6,826 / 2,925 | $+0.0978$ / **$+0.1881$** | $+3.89$ / **$+4.66$** | $1.0 \times 10^{-4}$ / $3.3 \times 10^{-6}$ |
| Control: Exclude edge-on ($i < 74^\circ$, $\sin i < 0.96$, 4D FE) | 195,289 | $+0.0746 \pm 0.0037$ | $+20.00$ | $7.2 \times 10^{-89}$ |
| Control: Small astrometric wobble ($a_0 = 0.1\text{--}1.5\,\mathrm{mas}$) | 236,220 | $+0.0739 \pm 0.0033$ | $+22.32$ | $3.2 \times 10^{-110}$ |
| Control: Oscillating red-giant branch (null) | 2,166 | $+0.0278 \pm 0.0369$ | $+0.75$ | $0.45$ |
| **NASA *Kepler* $S_{\mathrm{ph}}$ ($P > 50\,\mathrm{d}$, with $P_{\mathrm{rot}}$)** | 2,298 | **$+0.2524 \pm 0.0521$** | **$+4.84$** | **$1.4 \times 10^{-6}$** |
| NASA *Kepler* $S_{\mathrm{ph}}$ (exclude edge-on $\sin i < 0.96$) | 1,619 | $+0.3202 \pm 0.0646$ | $+4.96$ | $7.9 \times 10^{-7}$ |
| **NASA *Kepler* $S_{\mathrm{ph}}$ ($P = 50\text{--}400\,\mathrm{d}$, all / $\sin i \ge 0.50$)** | 504 / 476 | **$+0.489$** / **$+0.540$** | $+4.47$ / $+3.58$ | $9.5 \times 10^{-6}$ / $3.8 \times 10^{-4}$ |
| NASA *Kepler* $S_{\mathrm{ph}}$ ($P > 400\,\mathrm{d}$, with $P_{\mathrm{rot}}$) | 1,794 | $+0.2037 \pm 0.0592$ | $+3.44$ | $6.0 \times 10^{-4}$ |

- **Direct *Kepler*–*Gaia* amplitude validation:** Across 82 overlapping stars (61 clean MS), *Gaia* `max_activity_index_g` tracks *Kepler* $S_{\mathrm{ph}}$ tightly (Spearman $\rho = +0.70$, $p = 3.6 \times 10^{-13}$; clean MS $\rho = +0.75$, $p = 3.5 \times 10^{-12}$), even while sparse *Gaia* cadence aliases raw $P_{\mathrm{rot}}$ (3.7% exact/harmonic match). At $P = 50\text{--}400\,\mathrm{d}$, edge-on ($\sin i \ge 0.85$) *Kepler* binaries show **$3.09\times$ higher median $S_{\mathrm{ph}}$** than face-on ($\sin i < 0.50$) binaries (526.9 vs. 170.4 ppm, one-sided Mann–Whitney $p = 5.9 \times 10^{-4}$).
- Because multi-spot latitudes, noise floors, and `vari_rotation_modulation` detection truncation are degenerate with $\psi$, we treat $\beta$ as a comparative alignment metric rather than inverting an exact $\psi$.

### 2. Eccentricity–Obliquity Law ($7.0\sigma$), Period Structure, & Companion Mass

- **Eccentricity–Obliquity Law (279,373 `Orbital` binaries):** 4D fixed-effects $\beta_{\mathrm{FE}}$ declines monotonically across five eccentricity bins from **$+0.1097 \pm 0.0106$** ($e < 0.10$, $N = 22{,}761$) to **$+0.0244 \pm 0.0099$** ($e \ge 0.65$, $N = 28{,}528$; $z = 5.88$, $p = 4.2 \times 10^{-9}$), echoed in *Kepler* ($+0.349 \pm 0.094$ at $e < 0.25$ vs. $+0.189 \pm 0.083$ at $e \ge 0.45$).
- **Eccentricity vs. Period:** In a joint interaction regression, $\sin i_{\mathrm{orb}} \times e$ stays highly significant (**$-0.1058 \pm 0.0152$, $t = -6.98$, $p = 2.9 \times 10^{-12}$**), whereas continuous $\sin i_{\mathrm{orb}} \times \log_{10} P$ is null ($-0.0068 \pm 0.0095$, $t = -0.72$, $p = 0.47$): `Orbital` $\beta_{\mathrm{FE}}$ is elevated at $50\text{--}200\,\mathrm{d}$ ($+0.153 \pm 0.015$) and flat across $200\text{--}3500\,\mathrm{d}$ ($+0.084, +0.069, +0.071$).
- **Substellar & VLM companions (23,945 unique `strict_sample` $<350\,M_{\mathrm{Jup}}$ rotators):** VLM stars ($80\text{--}350\,M_{\mathrm{Jup}}$, $N = 10{,}309$) align clearly ($+0.110 \pm 0.014$, $t = +7.99$), brown dwarfs ($23.1\text{--}80\,M_{\mathrm{Jup}}$, $N = 314$) are marginal ($+0.171 \pm 0.096$, $p = 0.076$), and cold giant planets ($<23.1\,M_{\mathrm{Jup}}$, $p_{\mathrm{dark}} \ge 0.80$, $N = 141$; only 2 stars with $\sin i < 0.50$) are non-significant ($+0.310 \pm 0.243$, $t = +1.28$, $p = 0.20$).

### 3. Post-Mass-Transfer WD+MS Binaries: Magnetic Rejuvenation, Alignment Audit, & Mass–Eccentricity Law

Across **2,604** unique `strict_sample` `white_dwarf_candidate` binaries (0/2,604 eclipsers; 1,917 `Orbital` + `AstroSpectroSB1`; median photometric dilution $c_{\mathrm{bright}} = 0.00$, max $0.10$):

| Post-Mass-Transfer WD+MS / Sensitivity Cut | $N$ | Median $A_G$ | $\beta$ (HC3 OLS) | $t$-stat ($p$) |
| :--- | :---: | :---: | :---: | :---: |
| Matched MS+MS ($G < 13.5$, $200\text{--}2500\,\mathrm{d}$) | 43,916 | 0.0052 | $+0.074 \pm 0.008$ | $+9.47$ ($3.0 \times 10^{-21}$) |
| **WD+MS all-$G$, all-$e$ rotators ($P > 200\,\mathrm{d}$)** | 562 | **0.0118** | **$+0.244 \pm 0.060$** | **$+4.10$ ($4.7 \times 10^{-5}$)** |
| **Selection-free raw epoch $\sigma_{G,\mathrm{epoch}}$ (all-$e$ WD+MS)** | 1,622 | — | **$+0.114 \pm 0.032$** | **$+3.61$ ($3.2 \times 10^{-4}$)** |
| WD+MS all-$G$ circular ($e < 0.08$) / eccentric ($e > 0.15$) | 218 / 170 | 0.0120 / 0.0104 | $+0.346 \pm 0.104$ / $+0.143 \pm 0.113$ | $+3.31$ / $+1.26$ (diff $z = 1.32$, $p = 0.19$) |
| Selection-free raw $\sigma_{G,\mathrm{epoch}}$ circ. / ecc. | 603 / 548 | — | $+0.144 \pm 0.050$ / $+0.084 \pm 0.056$ | $+2.86$ / $+1.50$ (diff $z = 0.81$, $p = 0.42$) |
| Leverage check: $G < 13.5$ circ. all / drop 2 $\sin i < 0.10$ / $\sin i \ge 0.50$ | 107 / 105 / 97 | 0.0134 | $+0.535$ / $+0.401$ / $+0.031$ | $+3.20$ / $+2.27$ / $+0.13$ |
| Leverage check: $0.45\text{--}0.56\,M_\odot$ circ. all / drop 2 $\sin i < 0.10$ | 65 / 63 | 0.0150 | $+0.671 \pm 0.287$ / $+0.317 \pm 0.347$ | $+2.34$ / $+0.91$ ($p = 0.37$) |
| Faint complement: $G \ge 13.5$ circ. ($200\text{--}2500\,\mathrm{d}$) | 96 | 0.0111 | $+0.133 \pm 0.111$ | $+1.20$ ($p = 0.23$) |

- **Magnetic rejuvenation is robust:** At matched $G < 13.5$ and $200\text{--}2500\,\mathrm{d}$, WD+MS hosts show **$2.59\times$** higher median $A_G$ in circular pairs ($p = 8.0 \times 10^{-20}$) and **$1.96\times$** in eccentric pairs ($p = 5.8 \times 10^{-9}$) relative to MS+MS controls.
- **Differential circular-vs.-eccentric WD+MS realignment is NOT confirmed:** Net WD+MS alignment is significant across both rotators ($t = +4.10$) and selection-free raw epoch RMS ($t = +3.61$), but the circular-versus-eccentric difference is non-significant across all $G$ ($z = 1.32$, $p = 0.19$) and in raw epoch RMS ($z = 0.81$, $p = 0.42$). Bright $G < 13.5$ and $0.45\text{--}0.56\,M_\odot$ circular steepening depend heavily on two $\sin i < 0.10$ stars; RVS `vbroad` ($N = 436$) hits its cool-star floor (null, $t = +0.69$).
- **Mass–Eccentricity Law is robust:** At $P = 1100\text{--}2600\,\mathrm{d}$, WD+MS eccentricity drops sharply with $M_{\mathrm{WD}}$ across solar hosts ($M_G = 4.0\text{--}6.2$, $N = 372$: **$\rho = -0.383$, $p = 1.9 \times 10^{-14}$**) and K-dwarfs ($N = 176$: $\rho = -0.272$, $p = 2.6 \times 10^{-4}$), persisting for $\mathrm{sig} > 50$ ($\rho = -0.381$), $a_0 > 3\,\mathrm{mas}$ ($-0.365$), and sub-baseline $1100\text{--}1800\,\mathrm{d}$ ($-0.360$), while remaining flat at $450\text{--}1000\,\mathrm{d}$ ($N = 481$: $\rho = +0.024$, $p = 0.60$).

## Summary Figure

![Figure 1](./figures/rnaas_figure1.png)

## Explainer Video

[![Watch the 1:26 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:26)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project spin_orbit`.*

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`video/explainer.mp4`](./video/explainer.mp4) · [`video/poster.png`](./video/poster.png) — 1080p silent motion-graphics explainer (1:26) and README preview frame
- [`data/gaia_dr4_ms_spin_orbit.csv.gz`](./data/gaia_dr4_ms_spin_orbit.csv.gz) — 383,432 unique *Gaia* DR4 `Orbital` + `AstroSpectroSB1` rotators (`is_eb` vetted)
- [`data/kepler_gaia_dr4_spin_orbit.csv`](./data/kepler_gaia_dr4_spin_orbit.csv) — 2,851 cross-matched NASA *Kepler* (Santos et al. 2021) × *Gaia* DR4 astrometric binaries
- [`data/wd_ms_post_mt_spin_orbit.csv`](./data/wd_ms_post_mt_spin_orbit.csv) — 2,604 unique `strict_sample` `white_dwarf_candidate` WD+MS binaries with rotation, raw $G$/$G_{\mathrm{BP}}$/$G_{\mathrm{RP}}$ epoch RMS, and RVS parameters
- [`data/substellar_vlm_spin_orbit.csv`](./data/substellar_vlm_spin_orbit.csv) — 23,945 unique `strict_sample` $<350\,M_{\mathrm{Jup}}$ companions in `vari_rotation_modulation`
- [`data/spin_orbit_summary_stats.json`](./data/spin_orbit_summary_stats.json) — complete serialized statistical summary, 4D FE, HC3, and systematic/leverage control suite
- [`scripts/01_build_spin_orbit_catalogs.py`](./scripts/01_build_spin_orbit_catalogs.py) — end-to-end ESA *Gaia* DR4 async TAP + CfA VizieR (`J/ApJS/255/17/table1`) catalog builder
- [`scripts/02_make_figure_and_stats.py`](./scripts/02_make_figure_and_stats.py) — offline statistical analysis, 4D fixed effects, HC3 regressions, and 4-panel figure builder

## Reproduction

```bash
pip install -r requirements.txt

# 1. Query ESA Gaia DR4 TAP + CfA VizieR (Santos et al. 2021) and build all four catalogs (~4 min)
python scripts/01_build_spin_orbit_catalogs.py

# 2. Run offline statistical suite and regenerate figures/rnaas_figure1.{pdf,png} (~15 s)
python scripts/02_make_figure_and_stats.py

# 3. Optional: check RNAAS limits and recompile manuscript PDF
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

MIT License for original code; CC-BY-4.0 for original derived catalogs, manuscripts, figures, and explainer media. See [`LICENSE`](./LICENSE) and [`../LICENSE-DATA`](../LICENSE-DATA).

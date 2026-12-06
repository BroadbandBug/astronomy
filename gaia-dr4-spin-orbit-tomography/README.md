# Photometric Starspot Spin–Orbit Tomography of 286,199 *Gaia* DR4 Astrometric Binaries (Confirmed with *Kepler*) and Accretion-Driven Realignment in White-Dwarf Binaries

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis built on public ESA *Gaia* Data Release 4 (DR4) and the NASA *Kepler* rotation catalog of Santos et al. (2021, ApJS, 255, 17). This note has not been submitted to or peer-reviewed by any journal.

**Surveys:** ESA *Gaia* DR4 (`nss_two_body_orbit`, `vari_rotation_modulation`, `vari_eclipsing_binary`, `nss_orbital_alternative_validation_criteria_k1_a0`) × NASA *Kepler* (Santos et al. 2021)

**Key artifacts:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Figure 1 (PNG)](./figures/rnaas_figure1.png) · [Figure 1 (PDF)](./figures/rnaas_figure1.pdf) · [WD+MS Catalog (CSV)](./data/wd_ms_post_mt_spin_orbit.csv) · [Kepler Cross-Match (CSV)](./data/kepler_gaia_dr4_spin_orbit.csv) · [Summary Stats (JSON)](./data/spin_orbit_summary_stats.json)

## Overview

Measuring the stellar obliquity $\psi$ between a star's spin axis and its companion's orbital angular momentum has historically been limited to $\sim 10^2$ bright stars via Rossiter–McLaughlin or spectroscopic $v\sin i$ measurements, which hit rotational-broadening noise floors ($v_{\mathrm{eq}} \lesssim 5\,\mathrm{km\,s^{-1}}$) in old cool dwarfs. Rotational starspot modulation provides an orthogonal geometric probe: foreshortening and limb darkening modulate the observed photometric spot amplitude monotonically with stellar inclination $\sin i_\star$, with no velocity floor (Mazeh et al. 2015).

Combining *Gaia* DR4 astrometric orbital inclinations $\sin i_{\mathrm{orb}}$ with all-sky *Gaia* DR4 rotational modulation amplitudes (`max_activity_index_g`, $A_G$) across **286,199** strictly eclipse-vetted main-sequence binaries ($P > 50\,\mathrm{d}$; `279,373` `Orbital` + `6,826` `AstroSpectroSB1`) — and independently cross-validating on **2,298** NASA *Kepler* rotators ($S_{\mathrm{ph}}$, Santos et al. 2021) — expands cool-star spin–orbit measurements by three orders of magnitude and directly reveals accretion-driven spin realignment and magnetic rejuvenation in post-mass-transfer white-dwarf + main-sequence (WD+MS) binaries.

## Key Findings

### 1. Multi-Spacecraft Detection & Systematic Controls ($\beta \equiv \partial\log_{10} A / \partial\sin i_{\mathrm{orb}}$)

All primary regressions control for color ($G_{\mathrm{BP}} - G_{\mathrm{RP}}$), absolute magnitude ($M_G$), apparent magnitude ($G$), and $\log_{10} P_{\mathrm{orb}}$ (with sensitivity checks adding $\log_{10} P_{\mathrm{rot}}$, $\log_{10} a_0$, and orbital significance).

| Sample / Control | $N$ | $\beta$ (ASTRO OLS) | $t$-stat | Two-sided $p$ |
| :--- | :---: | :---: | :---: | :---: |
| ***Gaia* DR4 All MS+MS ($P > 50\,\mathrm{d}$, 0 EBs)** | 286,199 | **$+0.0863 \pm 0.0030$** | **$+28.45$** | **$8.0 \times 10^{-178}$** |
| $\quad$ Adding $\log_{10} P_{\mathrm{rot}}$ / $+\log_{10} a_0, \log_{10}\mathrm{sig}$ | 286,199 | $+0.0851$ / $+0.0929$ | $+28.23$ / $+30.58$ | $4.8 \times 10^{-175}$ / $4.9 \times 10^{-205}$ |
| *Gaia* `Orbital` MS+MS | 279,373 | $+0.0854 \pm 0.0030$ | $+28.02$ | $1.7 \times 10^{-172}$ |
| *Gaia* `AstroSpectroSB1` (all / $50\text{--}300\,\mathrm{d}$) | 6,826 / 2,925 | $+0.0978$ / **$+0.1881$** | $+3.84$ / **$+4.60$** | $1.2 \times 10^{-4}$ / $4.5 \times 10^{-6}$ |
| Control: Exclude edge-on ($i < 74^\circ$, $\sin i < 0.96$) | 196,918 | $+0.0874 \pm 0.0038$ | $+23.26$ | $1.6 \times 10^{-119}$ |
| Control: Small astrometric wobble ($a_0 = 0.1\text{--}1.5\,\mathrm{mas}$) | 236,220 | $+0.0739 \pm 0.0033$ | $+22.31$ | $3.7 \times 10^{-110}$ |
| Control: Oscillating red-giant branch (null) | 2,166 | $+0.0278 \pm 0.0364$ | $+0.76$ | $0.45$ |
| **NASA *Kepler* $S_{\mathrm{ph}}$ ($P > 50\,\mathrm{d}$, with $P_{\mathrm{rot}}$)** | 2,298 | **$+0.2524 \pm 0.0528$** | **$+4.78$** | **$1.8 \times 10^{-6}$** |
| **NASA *Kepler* $S_{\mathrm{ph}}$ ($P = 50\text{--}400\,\mathrm{d}$, with / no $P_{\mathrm{rot}}$)** | 504 | **$+0.489$** / **$+0.534$** | $+4.17$ / $+3.95$ | $3.6 \times 10^{-5}$ / $9.0 \times 10^{-5}$ |
| NASA *Kepler* $S_{\mathrm{ph}}$ ($P > 400\,\mathrm{d}$, with $P_{\mathrm{rot}}$) | 1,794 | $+0.2037 \pm 0.0593$ | $+3.43$ | $6.1 \times 10^{-4}$ |

- **Direct *Kepler*–*Gaia* amplitude validation:** Across 82 overlapping stars (61 clean MS), *Gaia* `max_activity_index_g` tracks *Kepler* $S_{\mathrm{ph}}$ tightly (Spearman $\rho = +0.70$, $p = 3.6 \times 10^{-13}$; clean MS $\rho = +0.75$, $p = 3.5 \times 10^{-12}$), even while sparse *Gaia* cadence aliases raw $P_{\mathrm{rot}}$ (3.7% exact/harmonic match). At $P = 50\text{--}400\,\mathrm{d}$, edge-on ($\sin i \ge 0.85$) *Kepler* binaries show **$3.09\times$ higher median $S_{\mathrm{ph}}$** than face-on ($\sin i < 0.50$) binaries (526.9 vs. 170.4 ppm, one-sided Mann–Whitney $p = 5.9 \times 10^{-4}$), matching a limb-darkened active-belt forward model ($u = 0.65$, $\lambda = 20^\circ$) for $\psi \lesssim 15^\circ$ ($\beta = +0.46\text{--}0.54$).
- Alignment persists across every apparent magnitude bin ($G = 7\text{--}12$: $t = +5.95$; $12\text{--}14$: $+13.98$; $14\text{--}16$: $+18.43$; $16\text{--}18.5$: $+5.64$) and every cool spectral class (F/early-G $t = +12.10$, G $+17.72$, K $+16.79$, M $+7.84$), as well as in both bright ($G < 14$, $t = +4.33$) and faint ($G \ge 14$, $t = +2.25$) *Kepler* binaries.

### 2. Period Decay, Universal Eccentricity–Obliquity Law ($7.8\sigma$), & Companion Mass

- **Period decay (`Orbital`):** $\beta$ declines from $+0.1645 \pm 0.0146$ ($50\text{--}200\,\mathrm{d}$, $N = 17{,}039$, $t = +11.27$) to $+0.0923 \pm 0.0068$ ($200\text{--}600\,\mathrm{d}$, $N = 59{,}183$) and $+0.0746\text{--}0.0856$ ($600\text{--}3500\,\mathrm{d}$).
- **Universal Eccentricity–Obliquity Law (279,373 `Orbital` binaries):** Continuous $\sin i_{\mathrm{orb}} \times e$ interaction gives $\beta_{\sin i \times e} = -0.1132 \pm 0.0145$ (**$t = -7.83$, $p = 5.0 \times 10^{-15}$**; with $P_{\mathrm{rot}}$: $t = -7.58$), declining monotonically across five eccentricity bins from **$+0.1163 \pm 0.0102$** ($e < 0.10$, $N = 24{,}036$) to **$+0.0446 \pm 0.0095$** ($e \ge 0.65$, $N = 29{,}863$; $z = 5.15$, $p = 2.6 \times 10^{-7}$), echoed in *Kepler* ($+0.349 \pm 0.090$ at $e < 0.25$ vs. $+0.189 \pm 0.086$ at $e \ge 0.45$).
- **Substellar & VLM architecture (23,945 unique `strict_sample` $<350\,M_{\mathrm{Jup}}$ rotators):** Cold giant planets ($<23.1\,M_{\mathrm{Jup}}$, $p_{\mathrm{dark}} \ge 0.80$, $N = 141$) hint at alignment ($+0.310 \pm 0.180$, $t = +1.72$; $+0.418 \pm 0.192$, $p = 0.031$ with $P_{\mathrm{rot}}$), while brown dwarfs ($23.1\text{--}80\,M_{\mathrm{Jup}}$, $N = 314$: $+0.171 \pm 0.091$) and VLM stars ($80\text{--}350\,M_{\mathrm{Jup}}$, $N = 10{,}309$: $+0.110 \pm 0.014$, $t = +8.07$) remain modestly aligned.

### 3. Accretion-Driven Realignment, Magnetic Rejuvenation, & Mass–Eccentricity Law in Post-Mass-Transfer WD+MS Binaries

Across **2,604** unique `strict_sample` `white_dwarf_candidate` binaries (0/2,604 eclipsers; 1,917 `Orbital` + `AstroSpectroSB1`; median photometric dilution $c_{\mathrm{bright}} = 0.00$, max $0.10$):

| Post-Mass-Transfer / Matched Control Cut | $N$ | Median $A_G$ | $\beta$ (ASTRO OLS) | $t$-stat ($p$) |
| :--- | :---: | :---: | :---: | :---: |
| Matched MS+MS all ($G < 13.5$, $200\text{--}2500\,\mathrm{d}$) | 43,916 | 0.0052 | $+0.074 \pm 0.008$ | $+9.26$ ($2.1 \times 10^{-20}$) |
| Matched MS+MS fast circular ($P_{\mathrm{rot}} < 10\,\mathrm{d}$, $e < 0.08$) | 2,177 | 0.0057 | $+0.189 \pm 0.038$ | $+5.04$ ($5.0 \times 10^{-7}$) |
| **Matched WD+MS circular ($G < 13.5$, $e < 0.08$)** | 107 | **0.0134** ($2.59\times$) | **$+0.535 \pm 0.161$** | **$+3.33$ ($1.2 \times 10^{-3}$)** |
| Matched WD+MS eccentric ($G < 13.5$, $e > 0.15$) | 95 | **0.0102** ($1.96\times$) | $-0.016 \pm 0.165$ | $-0.10$ ($0.92$) |
| **WD+MS circular all-$G$ ($P > 200\,\mathrm{d}$, $e < 0.06$ / $< 0.08$)** | 170 / 218 | 0.0128 / 0.0120 | **$+0.406$** / **$+0.346$** | $+3.55$ / $+3.48$ |
| **WD+MS circular low-$M$ RLOF ($0.45\text{--}0.56\,M_\odot$, $e < 0.08$)** | 65 | **0.0150** | **$+0.671 \pm 0.217$** | **$+3.09$ ($3.1 \times 10^{-3}$)** |
| WD+MS circular CO ($>0.56\,M_\odot$, $e < 0.08$) | 148 | 0.0106 | $+0.244 \pm 0.107$ | $+2.28$ ($0.024$) |
| Selection-free raw epoch $\sigma_{G,\mathrm{epoch}}$ WD+MS circ. / ecc. | 603 / 548 | — | $+0.144$ / $+0.084$ | $+2.88$ ($4.2 \times 10^{-3}$) / $+1.50$ ($0.13$) |

- Matched bright circular WD+MS binaries exceed matched MS+MS ($z = 2.87$, $p = 4.1 \times 10^{-3}$), fast-rotating circular MS+MS ($z = 2.09$, $p = 0.036$), and equally active eccentric WD+MS pairs ($z = 2.39$, $p = 0.017$), supporting genuine accretion-driven spin realignment alongside $2.59\times$ magnetic rejuvenation ($p = 8.0 \times 10^{-20}$).
- **Mass–Eccentricity Law:** At $P = 1100\text{--}2600\,\mathrm{d}$, WD+MS eccentricity drops sharply with $M_{\mathrm{WD}}$ across solar hosts ($M_G = 4.0\text{--}6.2$, $N = 372$: $\rho = -0.383$, $p = 1.9 \times 10^{-14}$; K-dwarfs $N = 176$: $\rho = -0.272$, $p = 2.6 \times 10^{-4}$; all $N = 617$: $\rho = -0.220$, $p = 3.4 \times 10^{-8}$, with an upturn above $0.75\,M_\odot$), while remaining flat at $P = 450\text{--}1000\,\mathrm{d}$ ($N = 481$: $\rho = +0.024$, $p = 0.60$).
- **Caveats:** Spot-latitude and noise-floor degeneracies in mapping $\beta$ to $\psi$, sparse *Gaia* rotation-period aliasing, and flux dilution in bright MS+MS twins (absent in WD+MS, $c_{\mathrm{bright}} \approx 0$).

## Summary Figure

![Figure 1](./figures/rnaas_figure1.png)

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — 3-page RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`data/gaia_dr4_ms_spin_orbit.csv.gz`](./data/gaia_dr4_ms_spin_orbit.csv.gz) — 383,432 unique *Gaia* DR4 `Orbital` + `AstroSpectroSB1` rotators (`is_eb` vetted)
- [`data/kepler_gaia_dr4_spin_orbit.csv`](./data/kepler_gaia_dr4_spin_orbit.csv) — 2,851 cross-matched NASA *Kepler* (Santos et al. 2021) × *Gaia* DR4 astrometric binaries
- [`data/wd_ms_post_mt_spin_orbit.csv`](./data/wd_ms_post_mt_spin_orbit.csv) — 2,604 unique `strict_sample` `white_dwarf_candidate` WD+MS binaries with rotation, raw $G$/$G_{\mathrm{BP}}$/$G_{\mathrm{RP}}$ epoch RMS, and RVS parameters
- [`data/substellar_vlm_spin_orbit.csv`](./data/substellar_vlm_spin_orbit.csv) — 23,945 unique `strict_sample` $<350\,M_{\mathrm{Jup}}$ companions in `vari_rotation_modulation`
- [`data/spin_orbit_summary_stats.json`](./data/spin_orbit_summary_stats.json) — complete serialized statistical summary, systematic and null control suite, and forward spot-model table
- [`scripts/01_build_spin_orbit_catalogs.py`](./scripts/01_build_spin_orbit_catalogs.py) — end-to-end ESA *Gaia* DR4 async TAP + CfA VizieR (`J/ApJS/255/17/table1`) catalog builder
- [`scripts/02_make_figure_and_stats.py`](./scripts/02_make_figure_and_stats.py) — offline statistical suite, limb-darkened active-belt spot forward model, and 4-panel figure builder

## Reproduction

```bash
pip install -r requirements.txt

# 1. Query ESA Gaia DR4 TAP + CfA VizieR (Santos et al. 2021) and build all four catalogs (~4 min)
python scripts/01_build_spin_orbit_catalogs.py

# 2. Run offline statistical suite, forward spot model, and regenerate figures/rnaas_figure1.{pdf,png} (~15 s)
python scripts/02_make_figure_and_stats.py

# 3. Optional: check RNAAS limits and recompile manuscript PDF
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

MIT License for original code; CC-BY-4.0 for original derived catalogs, manuscripts, and figures. See [`LICENSE`](./LICENSE) and [`../LICENSE-DATA`](../LICENSE-DATA).

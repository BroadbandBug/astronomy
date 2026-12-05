# Testing Low-Acceleration Gravity Down to $0.2\,a_0$ and Unmasking Hidden Inner Triples in Wide Binaries with *Gaia* DR4

> **Status:** Exploratory, unreviewed analysis built on public ESA *Gaia* Data Release 4 (DR4) and El-Badry, Rix & Heintz (2021) wide-binary catalogs. This note has not been submitted to or peer-reviewed by any journal.

## Overview

Wide stellar binaries at separations $s \gtrsim 5\,\mathrm{kAU}$ probe internal Newtonian accelerations $g_N = G M_{\mathrm{tot}}/s^2$ below Milgrom's acceleration scale $a_0 \simeq 1.2 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ in the dark-matter-free solar neighborhood. Modified Newtonian Dynamics (MOND) including the Milky Way external field effect ($g_{\mathrm{ext}} \approx 1.8\,a_0$) predicts an asymptotic effective-gravity boost $\gamma \equiv G_{\mathrm{eff}}/G_N \approx 1.30\text{--}1.38$. *Gaia* DR3 studies divided sharply over whether such a boost exists or whether unresolved $P_{\mathrm{in}} \sim 3\text{--}30\,\mathrm{yr}$ inner hierarchical triples manufacture the excess velocity tail.

*Gaia* DR4 doubles the astrometric baseline to 66 months, shrinks wide-binary velocity errors by $3.4\times$ (median $\sigma_{\tilde{v}}$ dropping from `0.0422` to `0.0123` at $2\text{--}30\,\mathrm{kAU}$), and expands the non-single-star (NSS) acceleration, two-body orbit, resolved-pair, and RVS radial-velocity variability catalogs by more than an order of magnitude. We run a direct DR3-to-DR4 forensic audit across all 52,769 strictly isolated El-Badry, Rix & Heintz (2021) main-sequence wide binaries ($d \le 200\,\mathrm{pc}$, $\varpi/\sigma_\varpi \ge 50$, $R_{\mathrm{chance}} < 0.01$, $200\text{--}30{,}000\,\mathrm{AU}$), calibrate $M(M_G)$ independently on 239 Keplerian visual binaries in `gaiadr4.resolved_pair_orbit` (median $M_{\mathrm{dyn}}/M_{\mathrm{base}} = 1.051$, IQR $0.904\text{--}1.209$), and test low-acceleration gravity down to $g_N = 0.21\,a_0$.

Perspective effects from systemic 3D space motion $\mathbf{v}_{\mathrm{sys}}$ are subtracted exactly using ICRS orthonormal spherical triads $(\hat{\mathbf{p}}, \hat{\mathbf{q}}, \hat{\mathbf{r}})$ at the pair midpoint and each component:

$$\Delta\mu_{\alpha^*,\mathrm{persp}} = \frac{\mathbf{v}_{\mathrm{sys}} \cdot (\hat{\mathbf{p}}_2 - \hat{\mathbf{p}}_1)}{k\,d_{\mathrm{sys}}}, \qquad \Delta\mu_{\delta,\mathrm{persp}} = \frac{\mathbf{v}_{\mathrm{sys}} \cdot (\hat{\mathbf{q}}_2 - \hat{\mathbf{q}}_1)}{k\,d_{\mathrm{sys}}},$$

with $k = 4.74047\,\mathrm{km\,s^{-1}\,mas^{-1}\,yr\,kpc^{-1}}$, common inverse-variance-weighted system parallax $\varpi_{\mathrm{sys}}$, and DR4 RVS radial velocities.

## Key Findings

### 1. Direct DR4 Forensic Unmasking of Hidden DR3 Inner Triples ($2\text{--}30\,\mathrm{kAU}$, $\mathrm{RUWE}_{\mathrm{DR3}} < 1.2$, $\sigma_{\tilde{v}} < 0.10$)

| $\tilde{v}_{\mathrm{DR3}}$ Regime | $N$ | Unmasked by DR4 Catalogs ($k/N$) | Catalog OR $>3\sigma$ Epoch Shift $\|\Delta\boldsymbol{\mu}_4 - \Delta\boldsymbol{\mu}_3\|$ |
| :--- | :---: | :---: | :---: |
| **All DR3-clean pairs ($2\text{--}30\,\mathrm{kAU}$)** | 3,963 | **19.4%** (767/3,963) | **35.1%** (1,390/3,963) |
| **Keplerian Core ($\tilde{v}_{\mathrm{DR3}} < 0.85$)** | 3,118 | **15.4%** (479/3,118) | **31.2%** (973/3,118) |
| $\quad$ Sub-bin: $<0.50$ / $0.50\text{--}0.85$ | 1,684 / 1,434 | 14.4% / 16.5% | 29.6% / 33.1% |
| **MOND Wing ($0.85 \le \tilde{v}_{\mathrm{DR3}} < \sqrt{2}$)** | 738 | **29.9%** (221/738) | **45.4%** (335/738) |
| $\quad$ Sub-bin: $0.85\text{--}1.15$ / $1.15\text{--}\sqrt{2}$ | 603 / 135 | 24.7% / **53.3%** | 40.8% / **65.9%** |
| **Super-Keplerian Tail ($\tilde{v}_{\mathrm{DR3}} \ge \sqrt{2}$)** | 107 | **62.6%** (67/107; Fisher vs. Core $p = 3.7 \times 10^{-27}$) | **76.6%** (82/107) |

- In a distance- and magnitude-matched check ($d \le 100\,\mathrm{pc}$, $G < 13.5$), the DR4-unmasked fraction is flat across separation (**27.0%**, 172/636 at $0.2\text{--}2\,\mathrm{kAU}$ vs. **27.8%**, 58/209 at $2\text{--}30\,\mathrm{kAU}$), proving that fixed inner orbital kicks inflate $\tilde{v} = \Delta v_\perp / v_c \propto \sqrt{s}$ preferentially at wide separations.
- Above the $\sqrt{2}$ ceiling ($N = 107$), DR4 exposes **35** `nss_acceleration_astro` systems, **16** IPD multi-peak detections, **10** `RUWE_DR4 >= 1.25` stars, **8** `nss_two_body_orbit` solutions, **8** third-star `nss_resolved_pair` triples, **6** RVS RV-variable stars, and **1** DR3$\to$DR4 split star (with overlap).

### 2. Effective Gravity Boost $\gamma \equiv G_{\mathrm{eff}}/G_N$ Across Four Decades of Acceleration

| Separation Zone | Median $g_N/a_0$ | Unpurged DR3 $E_1$ ($N$) | DR4 Gold Truncated $E_2$ ($\alpha = 1.3$, $N$) | DR4 Gold Joint Mixture $E_3$ ($\alpha = 1.3$ / $\alpha = 1.0$) | MOND+EFE Exclusion ($\gamma = 1.38$ / $1.30$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Validation ($0.2\text{--}2\,\mathrm{kAU}$)** | 89.0 | $1.141\,[1.124, 1.158]$ (10,058) | **$1.000\,[0.975, 1.022]$** (4,384) | **$1.012$** / **$1.011$** ($f_{\mathrm{res}} = 4.5\%\text{--}4.8\%$, $N=4{,}396$) | $20.2\text{--}21.8\sigma$ / $16.3\text{--}17.8\sigma$ |
| **All Low-$g$ ($2\text{--}30\,\mathrm{kAU}$)** | 3.83 | — | — | **$0.978\,[0.965, 1.005]$** / **$0.969\,[0.947, 0.992]$** ($N=2{,}350$) | **$14.0\text{--}15.2\sigma$** / $11.5\text{--}12.6\sigma$ |
| **Sub-$a_0$ MOND ($5\text{--}30\,\mathrm{kAU}$)** | 0.83 | — | — | **$0.987\,[0.930, 1.023]$** / **$0.965\,[0.925, 0.996]$** ($N=922$) | **$8.7\text{--}9.5\sigma$** / $7.0\text{--}7.8\sigma$ |
| **Dual-RVS Sub-$a_0$ ($\|\Delta\mathrm{RV}\|<3.5\,\mathrm{km\,s^{-1}}$)** | 0.83 | — | — | **$0.985\,[0.958, 1.043]$** / **$0.972\,[0.928, 1.030]$** ($N=765$) | **$7.7\text{--}8.3\sigma$** / $6.2\text{--}6.8\sigma$ |
| **Deep MOND ($7\text{--}30\,\mathrm{kAU}$)** | 0.57 | — | — | **$0.938\,[0.916, 1.000]$** / **$0.944\,[0.909, 0.984]$** ($N=643$) | **$7.3\text{--}8.0\sigma$** / $5.9\text{--}6.6\sigma$ |
| **Ultra-Wide Bin ($13\text{--}30\,\mathrm{kAU}$)** | **0.21** | $1.321\,[1.257, 1.461]$ (269) | **$1.022\,[0.920, 1.153]$** (209; $\alpha=1.0$: $0.976$) | — | — |

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — 3-page RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`data/rpo_mass_calibration.csv`](./data/rpo_mass_calibration.csv) — 239 `gaiadr4.resolved_pair_orbit` main-sequence visual binaries used for independent Keplerian $M(M_G)$ calibration
- [`data/dr3_low_accel_forensic_audit.csv`](./data/dr3_low_accel_forensic_audit.csv) — 14,021 DR3-clean pairs (`3,963` in $2\text{--}30\,\mathrm{kAU}$) with full DR4 multiplicity unmasking channels and differential epoch-shift S/N
- [`data/dr4_gold_wide_binaries.csv`](./data/dr4_gold_wide_binaries.csv) — 6,746 *Gaia* DR4 Gold pure wide binaries (`5,156` with concordant dual RVS radial velocities $|\Delta\mathrm{RV}| < 3.5\,\mathrm{km\,s^{-1}}$)
- [`data/dr4_unmasked_triple_template.csv`](./data/dr4_unmasked_triple_template.csv) — 846 empirical DR4-unmasked inner triples in $2\text{--}30\,\mathrm{kAU}$ used as the mixture template in $E_3$
- [`data/gravity_summary_stats.json`](./data/gravity_summary_stats.json) — complete serialized statistical summary table
- [`scripts/01_build_wide_binary_gravity_catalogs.py`](./scripts/01_build_wide_binary_gravity_catalogs.py) — end-to-end VizieR (El-Badry+2021) + ESA *Gaia* DR4 async TAP pipeline
- [`scripts/02_make_figure_and_stats.py`](./scripts/02_make_figure_and_stats.py) — offline Monte Carlo forward modeling, $E_1$/$E_2$/$E_3$ profile likelihood, and 4-panel figure builder

## Reproduction

```bash
pip install -r requirements.txt

# 1. Query El-Badry+2021 via CfA VizieR + ESA Gaia DR4 TAP and build all four CSVs (~3 min)
python scripts/01_build_wide_binary_gravity_catalogs.py

# 2. Run forward-modeled statistics and regenerate figures/rnaas_figure1.{pdf,png} (offline, ~10 s)
python scripts/02_make_figure_and_stats.py
```

## License

MIT License for original code; CC-BY-4.0 for original derived catalogs, text, and figures. See [`LICENSE`](./LICENSE).

# Testing Low-Acceleration Gravity Down to 0.2 a₀ and Unmasking Hidden Inner Triples in Wide Binaries with *Gaia* DR4

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis built on public ESA *Gaia* Data Release 4 (DR4) and El-Badry, Rix & Heintz (2021) wide-binary catalogs. This note has not been submitted to or peer-reviewed by any journal.

**Surveys:** ESA *Gaia* DR3 & DR4 (`gaia_source`, `nss_two_body_orbit`, `nss_acceleration_astro`, `resolved_pair_orbit`, `all_source_rvs`, `dr3_neighbourhood`) × El-Badry, Rix & Heintz (2021)

**Key artifacts:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Figure 1 (PNG)](./figures/rnaas_figure1.png) · [Figure 1 (PDF)](./figures/rnaas_figure1.pdf) · [Explainer Video (MP4)](./video/explainer.mp4) · [DR4 Gold Catalog (CSV)](./data/dr4_gold_wide_binaries.csv) · [DR3 Forensic Audit (CSV)](./data/dr3_low_accel_forensic_audit.csv) · [Summary Stats (JSON)](./data/gravity_summary_stats.json)

## Overview

Wide stellar binaries at separations $s \gtrsim 5\,\mathrm{kAU}$ probe internal Newtonian accelerations $g_N = G M_{\mathrm{tot}}/s^2$ below Milgrom's acceleration scale $a_0 \simeq 1.2 \times 10^{-10}\,\mathrm{m\,s^{-2}}$ in the dark-matter-free solar neighborhood. Modified Newtonian Dynamics (MOND) including the Milky Way external field effect ($g_{\mathrm{ext}} \approx 1.8\,a_0$, solving $x_e\nu(x_e) = 1.8$) predicts an asymptotic effective-gravity boost $\gamma \equiv G_{\mathrm{eff}}/G_N \to 1.365$ (MLS/RAR $\nu$) or $1.419$ (simple $\nu$). *Gaia* DR3 studies divided sharply over whether such a boost exists or whether unresolved $P_{\mathrm{in}} \sim 3\text{--}30\,\mathrm{yr}$ inner hierarchical triples manufacture the excess velocity tail.

*Gaia* DR4 doubles the astrometric baseline to 66 months, shrinks matched wide-binary velocity errors by $3.03\times$ across 3,655 matched $2\text{--}30\,\mathrm{kAU}$ pairs (median $\sigma_{\tilde{v}}$ dropping from 0.0427 to 0.0141; 0.0123 in DR4 Gold, $3.12\times$ on 1,912 matched Gold pairs), and expands the non-single-star (NSS) acceleration, two-body orbit, resolved-pair, and RVS radial-velocity variability catalogs by more than an order of magnitude. We run a direct DR3-to-DR4 forensic audit across all 52,769 strictly isolated El-Badry, Rix & Heintz (2021) main-sequence wide binaries ($d \le 200\,\mathrm{pc}$, $\varpi/\sigma_\varpi \ge 50$, $R_{\mathrm{chance}} < 0.01$, $200\text{--}30{,}000\,\mathrm{AU}$), calibrate $M(M_G)$ independently on 239 Keplerian visual binaries in `gaiadr4.resolved_pair_orbit` (median $M_{\mathrm{dyn}}/M_{\mathrm{base}} = 1.051 \pm 0.017$, IQR $0.904\text{--}1.209$; $\pm 1.62\%$ global zero-point uncertainty), and test low-acceleration gravity down to $g_N = 0.21\,a_0$.

Perspective effects from systemic 3D space motion $\mathbf{v}_{\mathrm{sys}}$ are subtracted exactly using ICRS orthonormal spherical triads $(\hat{\mathbf{p}}, \hat{\mathbf{q}}, \hat{\mathbf{r}})$ at the pair midpoint and each component:

$$\Delta\mu_{\alpha^*,\mathrm{persp}} = \frac{\mathbf{v}_{\mathrm{sys}} \cdot (\hat{\mathbf{p}}_2 - \hat{\mathbf{p}}_1)}{k\,d_{\mathrm{sys}}}, \qquad \Delta\mu_{\delta,\mathrm{persp}} = \frac{\mathbf{v}_{\mathrm{sys}} \cdot (\hat{\mathbf{q}}_2 - \hat{\mathbf{q}}_1)}{k\,d_{\mathrm{sys}}},$$

with $k = 4.74047\,\mathrm{km\,s^{-1}\,mas^{-1}\,yr\,kpc^{-1}}$, common inverse-variance-weighted system parallax $\varpi_{\mathrm{sys}}$, and DR4 RVS radial velocities.

## Key Findings

### 1. Direct DR4 Forensic Unmasking of Hidden DR3 Inner Triples ($2\text{--}30\,\mathrm{kAU}$, $\mathrm{RUWE}_{\mathrm{DR3}} < 1.2$, $\sigma_{\tilde{v}} < 0.10$)

| $\tilde{v}_{\mathrm{DR3}}$ Regime | $N_{\mathrm{all}}$ | Unmasked by DR4 Catalogs ($k/N$) | Same-WC $N$ | Same-WC Catalog OR $>3\sigma$ Epoch Shift |
| :--- | :---: | :---: | :---: | :---: |
| **All DR3-clean pairs ($2\text{--}30\,\mathrm{kAU}$)** | 3,963 | **19.4%** (767/3,963) | 2,128 | **23.4%** (497/2,128) |
| **Keplerian Core ($\tilde{v}_{\mathrm{DR3}} < 0.85$)** | 3,118 | **15.4%** (479/3,118) | 1,705 | **19.7%** (336/1,705) |
| $\quad$ Sub-bin: $<0.50$ / $0.50\text{--}0.85$ | 1,684 / 1,434 | 14.4% / 16.5% | 918 / 787 | 19.2% / 20.3% |
| **MOND Wing ($0.85 \le \tilde{v}_{\mathrm{DR3}} < \sqrt{2}$)** | 738 | **29.9%** (221/738) | 379 | **34.8%** (132/379) |
| $\quad$ Sub-bin: $0.85\text{--}1.15$ / $1.15\text{--}\sqrt{2}$ | 603 / 135 | 24.7% / **53.3%** | 314 / 65 | 30.6% / **55.4%** |
| **Super-Keplerian Tail ($\tilde{v}_{\mathrm{DR3}} \ge \sqrt{2}$)** | 107 | **62.6%** (67/107; Fisher vs. Core $p = 3.7 \times 10^{-27}$) | 44 | **65.9%** (29/44; cat. 59.1%) |

- **EDR3 $G = 13$ window-class spin artifact removed:** Differential epoch shifts $\lvert \Delta\boldsymbol{\mu}_{\mathrm{DR4}} - \Delta\boldsymbol{\mu}_{\mathrm{EDR3}}\rvert / \sigma_{\Delta\Delta\mu} > 3$ trigger in **34.9%** (505/1,447) of DR4-clean pairs whose components straddle $G = 13$ (reflecting EDR3's bright-star WC0/WC1 frame spin, Cantat-Gaudin & Brandt 2021) vs. **6.7%** in same-window-class pairs (**3.5%** when both $G \ge 13.2$). Restricting epoch-shift diagnostics to same-window-class pairs ($N = 2{,}128$) eliminates this spin artifact cleanly.
- In a distance- and magnitude-matched check ($d \le 100\,\mathrm{pc}$, $G < 13.5$), the DR4-unmasked fraction is flat across separation (**27.0%**, 172/636 at $0.2\text{--}2\,\mathrm{kAU}$ vs. **27.8%**, 58/209 at $2\text{--}30\,\mathrm{kAU}$), showing that fixed inner orbital kicks inflate $\tilde{v} = \Delta v_\perp / v_c \propto \sqrt{s}$ preferentially at wide separations.
- Above the $\sqrt{2}$ ceiling ($N = 107$), DR4 exposes **35** `nss_acceleration_astro` systems, **16** IPD multi-peak detections, **10** `RUWE_DR4 >= 1.25` stars, **8** `nss_two_body_orbit` solutions, **8** third-star `nss_resolved_pair` triples, **6** RVS RV-variable stars, and **1** DR3$\to$DR4 split star (with overlap).

### 2. Effective Gravity Boost $\gamma \equiv G_{\mathrm{eff}}/G_N$ & Star-by-Star QUMOND+EFE Tests ($\alpha_{\mathrm{grav}}$)

All mixture exclusions propagate BOTH the free residual triple fraction $f_{\mathrm{res}}$ AND the $\pm 1.62\%$ RPO mass-calibration zero-point uncertainty against exact star-by-star MLS/RAR QUMOND+EFE ($\alpha_{\mathrm{grav}} = 1$, vs. $\alpha_{\mathrm{grav}} = 0$ Newton/GR):

| Separation Zone | Median $g_N/a_0$ (MLS $\gamma$) | Unpurged DR3 $E_1$ ($N$) | Anchored DR4 Gold $E_2$ ($\alpha_e = 1.3$, $N$) | DR4 Gold Mixture $E_3$ $\gamma$ incl. mass cal. ($\alpha_e=1.3$ / $1.0$) | Star-by-Star $\alpha_{\mathrm{grav}}$ ($\alpha_e=1.3$) & QUMOND+EFE Exclusion |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Validation ($0.2\text{--}2\,\mathrm{kAU}$)** | 89.0 (1.000) | $1.143\,[1.125, 1.159]$ (10,058) | **$1.001\,[0.979, 1.025]$** (4,384) | **$1.027\,[1.007, 1.046]$** / **$1.001\,[0.982, 1.027]$** ($N=4{,}396$) | Degenerate ($0.4\sigma$ / $0.3\sigma$) |
| **All Low-$g$ ($2\text{--}30\,\mathrm{kAU}$)** | 3.83 (1.151) | — | — | **$0.994\,[0.959, 1.016]$** / **$0.966\,[0.944, 0.995]$** ($N=2{,}350$) | $-0.10\,[-0.23, +0.08]$ (**$5.8\sigma$** sys / $7.1\sigma$ stat; $\alpha_e=1.0$: $6.6\sigma$) |
| **Sub-$a_0$ MOND ($5\text{--}30\,\mathrm{kAU}$)** | 0.83 (1.344) | — | — | **$0.972\,[0.934, 1.029]$** / **$0.965\,[0.922, 1.003]$** ($N=922$) | $-0.08\,[-0.20, +0.08]$ (**$6.8\sigma$** sys / $7.5\sigma$ stat; $\alpha_e=1.0$: **$7.5\sigma$**) |
| **Dual-RVS Sub-$a_0$ ($\lvert\Delta\mathrm{RV}\rvert<3.5\,\mathrm{km\,s^{-1}}$)** | 0.83 (1.344) | — | — | **$0.980\,[0.950, 1.047]$** / **$0.973\,[0.930, 1.020]$** ($N=765$) | $-0.05\,[-0.15, +0.18]$ (**$6.0\sigma$** sys / $6.5\sigma$ stat; $\alpha_e=1.0$: $6.6\sigma$) |
| **Deep MOND ($7\text{--}30\,\mathrm{kAU}$)** | 0.57 (1.357) | — | — | **$0.968\,[0.915, 1.016]$** / **$0.945\,[0.888, 0.983]$** ($N=643$) | $-0.10\,[-0.23, +0.05]$ (**$6.3\sigma$** sys / $6.8\sigma$ stat; $\alpha_e=1.0$: $6.9\sigma$) |
| **Ultra-Wide Bin ($13\text{--}30\,\mathrm{kAU}$)** | **0.21** (1.364) | $1.320\,[1.257, 1.459]$ (269) | **$1.022\,[0.920, 1.150]$** (209; $\alpha_e=1.0$ abs: $0.975$) | — | — |

- **Sub-$a_0$ (`5–30 kAU`) sensitivity checks:** Under a hyperthermal $\alpha_e = 1.5$ eccentricity prior, $\gamma = 0.993\,[0.959, 1.051]$ ($6.2\sigma$ systematic-inclusive exclusion); restricting the empirical triple template strictly to $5\text{--}30\,\mathrm{kAU}$ triples ($N = 334$) gives $\gamma = 1.030\,[1.004, 1.064]$ ($f_{\mathrm{res}} = 8.9\%$, $6.6\sigma$); and testing a $0.78\times$ slower undetected-triple template (Shepherd et al. 2026) yields $\gamma = 1.049\,[1.001, 1.088]$ ($f_{\mathrm{res}} = 26.1\%$, $5.1\sigma$).
- **Caveats:** Long-period ($P \gtrsim 15\,\mathrm{yr}$) unresolved inner triples remaining below *Gaia* DR4 astrometric/RV thresholds are absorbed empirically via the free mixture parameter $f_{\mathrm{res}}$.

## Summary Figure

![Figure 1](./figures/rnaas_figure1.png)

## Explainer Video

[![Watch the 1:26 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:26)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project gravity`.*

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — 3-page RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`video/explainer.mp4`](./video/explainer.mp4) · [`video/poster.png`](./video/poster.png) — 1080p silent motion-graphics explainer (1:26) and README preview frame
- [`data/rpo_mass_calibration.csv`](./data/rpo_mass_calibration.csv) — 239 `gaiadr4.resolved_pair_orbit` main-sequence visual binaries used for independent Keplerian $M(M_G)$ calibration
- [`data/dr3_low_accel_forensic_audit.csv`](./data/dr3_low_accel_forensic_audit.csv) — 14,021 DR3-clean pairs (3,963 in $2\text{--}30\,\mathrm{kAU}$) with full DR4 multiplicity unmasking channels and differential epoch-shift S/N
- [`data/dr4_gold_wide_binaries.csv`](./data/dr4_gold_wide_binaries.csv) — 6,746 *Gaia* DR4 Gold pure wide binaries (5,156 with concordant dual RVS radial velocities $\lvert\Delta\mathrm{RV}\rvert < 3.5\,\mathrm{km\,s^{-1}}$)
- [`data/dr4_unmasked_triple_template.csv`](./data/dr4_unmasked_triple_template.csv) — 846 empirical DR4-unmasked inner triples in $2\text{--}30\,\mathrm{kAU}$ used as the mixture template in $E_3$
- [`data/gravity_summary_stats.json`](./data/gravity_summary_stats.json) — complete serialized statistical summary table
- [`scripts/01_build_wide_binary_gravity_catalogs.py`](./scripts/01_build_wide_binary_gravity_catalogs.py) — end-to-end VizieR (El-Badry+2021) + ESA *Gaia* DR4 async TAP pipeline
- [`scripts/02_make_figure_and_stats.py`](./scripts/02_make_figure_and_stats.py) — offline Monte Carlo forward modeling, $E_1$/$E_2$/$E_3$ profile likelihood, and 4-panel figure builder

## Reproduction

```bash
pip install -r requirements.txt

# 1. Query El-Badry+2021 via CfA VizieR + ESA Gaia DR4 TAP and build all four CSVs (~3 min)
python scripts/01_build_wide_binary_gravity_catalogs.py

# 2. Run forward-modeled statistics and regenerate figures/rnaas_figure1.{pdf,png} (offline, ~3 min)
python scripts/02_make_figure_and_stats.py

# 3. Optional: check RNAAS limits and recompile manuscript PDF
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

MIT License for original code; CC-BY-4.0 for original derived catalogs, manuscripts, figures, and explainer media. See [`LICENSE`](./LICENSE) and [`../LICENSE-DATA`](../LICENSE-DATA).

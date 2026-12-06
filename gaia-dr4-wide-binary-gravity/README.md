# Multi-Dataset Confirmation of Newtonian Gravity to 0.2 a₀ and Hidden-Triple Unmasking in Wide Binaries with *Gaia* DR4

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis built on public ESA *Gaia* Data Release 4 (DR4), El-Badry, Rix & Heintz (2021), 25-year *Hipparcos*–*Gaia* Catalog of Accelerations (HGCA; Brandt 2021 / Kervella et al. 2022), and public ground-based echelle 3D benchmarks (C3PO, Saad & Ting 2026; Chae 2026). This note has not been submitted to or peer-reviewed by any journal.

**Surveys:** ESA *Gaia* DR3 & DR4 (`gaia_source`, `nss_two_body_orbit`, `nss_acceleration_astro`, `resolved_pair_orbit`, `nss_resolved_pair`, `ap_rvs`, `dr3_neighbourhood`) × El-Badry, Rix & Heintz (2021) × *Hipparcos*–*Gaia* HGCA × C3PO / Chae (2026) Echelle 3D Benchmarks

**Key artifacts:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Figure 1 (PNG)](./figures/rnaas_figure1.png) · [Figure 1 (PDF)](./figures/rnaas_figure1.pdf) · [Explainer Video (MP4)](./video/explainer.mp4) · [DR4 Gold ≤200 pc (CSV)](./data/dr4_gold_wide_binaries.csv) · [Disjoint 200–400 pc Gold (CSV)](./data/disjoint_200_400pc_dr4_gold.csv) · [25-yr HGCA Audit (CSV)](./data/hgca_25yr_decoupled_dr4_audit.csv) · [Echelle 3D Audit (CSV)](./data/spectroscopic_c3po_chae2026_dr4_audit.csv) · [Summary Stats (JSON)](./data/gravity_summary_stats.json)

## Overview

### Newton vs. MOND: Why Wide Binaries?

Standard gravity (Newton / General Relativity) explains flat galaxy rotation curves by invoking unseen **dark matter** halos, whereas **Modified Newtonian Dynamics (MOND; Milgrom 1983)** replaces dark matter by strengthening gravity whenever acceleration falls below $a_0 \simeq 1.2 \times 10^{-10}\,\mathrm{m\,s^{-2}}$. On galactic scales both models can match the same flat curves, but inside a solar-neighborhood wide binary ($s \gtrsim 5\,\mathrm{kAU}$, where $g_N = G M_{\mathrm{tot}}/s^2 < a_0$), the enclosed dark-matter mass is negligible ($< 10^{-6}\,M_\odot$). Standard MOND formulations including the Milky Way external field effect ($g_{\mathrm{ext}} \approx 1.8\,a_0$, solving $x_e\nu(x_e) = 1.8$) therefore predict an unambiguous asymptotic gravity boost $\gamma \equiv G_{\mathrm{eff}}/G_N \to 1.365$ (MLS/RAR $\nu$) or $1.419$ (simple $\nu$, and $\approx 1.28$ for conservative AQUAL) plus a directional Galactic-Center quadrupole, whereas Newton/GR predicts $\gamma = 1.00$ and isotropic orbits.

*Gaia* DR3 studies divided sharply over whether such a boost exists or whether unresolved $P_{\mathrm{in}} \sim 3\text{--}30\,\mathrm{yr}$ inner hierarchical triples manufacture the excess velocity tail — as **Pittordis, Sutherland & Shepherd (2025, [arXiv:2504.07569](https://arxiv.org/abs/2504.07569))** demonstrated in their *Gaia* DR3 wide-binary test of GR vs. MOND, separating true binary orbits from hidden triples with realistic triple modeling is decisive.

*Gaia* DR4 doubles the astrometric baseline to 66 months, shrinks matched wide-binary velocity errors by $3.03\times$ across 3,655 matched $2\text{--}30\,\mathrm{kAU}$ pairs (median $\sigma_{\tilde{v}}$ dropping from 0.0427 to 0.0141; 0.0123 in DR4 Gold), and expands non-single-star (NSS) acceleration, orbit, resolved-pair, and RVS radial-velocity variability catalogs by more than an order of magnitude. We combine our primary $d \le 200\,\mathrm{pc}$ audit (52,769 isolated El-Badry, Rix & Heintz 2021 pairs; 6,746 DR4 Gold) with **five independent validation suites**:

1. **Zero-overlap $200\text{--}400\,\mathrm{pc}$ replication shell** (66,180 MSMS pairs $\to$ 10,520 DR4 Gold, 1,654 at $5\text{--}30\,\mathrm{kAU}$, 6,925 DR3-clean audit pairs; strictly 0 shared stars with $d \le 200\,\mathrm{pc}$), combined via a shared-mass-calibration joint likelihood across all **17,266** vetted binaries (**2,576** in $5\text{--}30\,\mathrm{kAU}$).
2. **Decoupled 25-year *Hipparcos*–*Gaia* acceleration audit (HGCA × Kervella+2022)** across 147 MS wide pairs ($2\text{--}30\,\mathrm{kAU}$), binned strictly on pure *Gaia* DR4 velocity $\tilde{v}_{\mathrm{DR4}}$ (zero shared Hipparcos noise), including a direct measurement of the residual $P \gtrsim 15\,\mathrm{yr}$ triple rate inside strictly DR4-clean pairs.
3. **Ground-based high-resolution echelle 3D benchmarks (C3PO & Chae 2026)** audited against *Gaia* DR4 multiplicity catalogs and sign-agnostic multi-epoch RV cross-checks.
4. **Spectroscopic metallicity (`ap_rvs` $[\mathrm{Fe/H}]$), mass-slope, quality-cut, AQUAL / $g_{\mathrm{ext}}$, and prior-free Joint 2D $(\tilde{v}, \gamma_{rv})$ robustness** profiling freely over the eccentricity power law $\alpha_e \in [0.6, 1.8]$, residual triple fraction $f_{\mathrm{res}}$, and $\pm 1.62\%$ RPO mass calibration $\delta_m$.
5. **Mass-independent QUMOND+EFE Galactic-Center quadrupole test** comparing the sky-plane velocity ratio $\gamma_\parallel / \gamma_\perp$ (separation parallel vs. perpendicular to the projected Galactic-Center vector $\hat{\mathbf{g}}_{\mathrm{GC}}$) directly against an exact 3D symplectic orbital simulation of $\Phi_{\mathrm{QUMOND}}(r, \theta)$.

Perspective effects from systemic 3D space motion $\mathbf{v}_{\mathrm{sys}}$ are subtracted exactly using ICRS orthonormal spherical triads $(\hat{\mathbf{p}}, \hat{\mathbf{q}}, \hat{\mathbf{r}})$:

$$\Delta\mu_{\alpha^*,\mathrm{persp}} = \frac{\mathbf{v}_{\mathrm{sys}} \cdot (\hat{\mathbf{p}}_2 - \hat{\mathbf{p}}_1)}{k\,d_{\mathrm{sys}}}, \qquad \Delta\mu_{\delta,\mathrm{persp}} = \frac{\mathbf{v}_{\mathrm{sys}} \cdot (\hat{\mathbf{q}}_2 - \hat{\mathbf{q}}_1)}{k\,d_{\mathrm{sys}}},$$

with $k = 4.74047\,\mathrm{km\,s^{-1}\,mas^{-1}\,yr\,kpc^{-1}}$, common inverse-variance-weighted system parallax $\varpi_{\mathrm{sys}}$, DR4 RVS radial velocities, and an independent $M(M_G)$ zero-point calibrated on 239 Keplerian visual binaries in `gaiadr4.resolved_pair_orbit` (median $M_{\mathrm{dyn}}/M_{\mathrm{base}} = 1.051 \pm 0.017$, $\pm 1.62\%$ global error, IQR $0.904\text{--}1.209$).

## Key Findings

### 1. Hidden-Triple Unmasking Across Three Independent Baselines ($2\text{--}30\,\mathrm{kAU}$)

| Independent Sample / Baseline | Core ($\tilde{v} < 0.85$) | Wing ($0.85\text{--}\sqrt{2}$) | Tail ($\ge \sqrt{2}$ or $\ge 1.15$) | Exact Fisher $p$ |
| :--- | :---: | :---: | :---: | :---: |
| **Primary $d \le 200\,\mathrm{pc}$ DR3$\to$DR4** ($N=3{,}963$) | **15.4%** (479/3,118) | **29.9%** (221/738; 53.3% in $1.15\text{--}\sqrt{2}$) | **62.6%** (67/107; **65.9%** w/ same-WC shifts) | **$3.7 \times 10^{-27}$** |
| **Disjoint $200\text{--}400\,\mathrm{pc}$ DR3$\to$DR4** ($N=6{,}925$) | **13.8%** (724/5,250) | **25.4%** (355/1,397; 36.6% in $1.15\text{--}\sqrt{2}$) | **65.1%** (181/278) | **$1.9 \times 10^{-79}$** |
| **Decoupled 25-yr HGCA on pure $\tilde{v}_{\mathrm{DR4}}$** ($N=147$) | **20.7%** (18/87) | — | **71.4%** (25/35 at $\ge 1.15$; **75.0%** at $\ge \sqrt{2}$) | **$2.2 \times 10^{-7}$** |
| **25-yr HGCA inside strictly DR4-CLEAN** ($N=67$) | **14.0%** (7/50; matches $f_{\mathrm{res}}$) | — | **55.6%** (5/9 at $\ge 1.15$; **50.0%** at $\ge \sqrt{2}$) | **$0.0125$** |

- **Direct proof of residual $P \gtrsim 15\,\mathrm{yr}$ triples:** Inside strictly DR4-clean *Hipparcos* pairs ($N = 67$), the 25-year HGCA baseline flags **14.0%** (`7/50`) in the Keplerian core — directly matching our mixture model's blind $f_{\mathrm{res}} \simeq 13\text{--}14\%$ — surging to **55.6%** (`5/9`, $p = 0.0125$) at $\tilde{v}_{\mathrm{DR4}} \ge 1.15$.
- **EDR3 $G = 13$ window-class spin artifact removed:** Differential epoch shifts $|\Delta\boldsymbol{\mu}_{\mathrm{DR4}} - \Delta\boldsymbol{\mu}_{\mathrm{EDR3}}| / \sigma_{\Delta\Delta\mu} > 3$ trigger in **34.9%** (505/1,447) of DR4-clean cross-$G=13$ pairs (Cantat-Gaudin & Brandt 2021) vs. **6.7%** in same-window-class pairs (**3.5%** when both $G \ge 13.2$). Epoch-shift diagnostics restrict strictly to same-window-class pairs ($N = 2{,}128$).
- **Separation invariance:** In a distance- and magnitude-matched check ($d \le 100\,\mathrm{pc}$, $G < 13.5$), the DR4-unmasked fraction is flat with separation (**27.0%**, 172/636 at $0.2\text{--}2\,\mathrm{kAU}$ vs. **27.8%**, 58/209 at $2\text{--}30\,\mathrm{kAU}$), confirming that fixed inner kicks scale as $\Delta\tilde{v} \propto \sqrt{s}$.

### 2. Combined Effective Gravity $\gamma \equiv G_{\mathrm{eff}}/G_N$ & Shared-Calibration Exclusions

All $E_3$ exclusions propagate BOTH per-shell free residual triple fractions $f_{\mathrm{res},k}$ AND the shared $\pm 1.62\%$ RPO mass-calibration zero-point uncertainty $\delta_m$ against star-by-star MLS/RAR QUMOND+EFE ($g_{\mathrm{ext}} = 1.8\,a_0$, unless otherwise stated):

| Sample / Zone | Median $g_N/a_0$ (MLS $\gamma$) | $N$ | Mixture $E_3$ $\gamma$ incl. mass cal. ($\alpha_e=1.3$ / $1.0$) | Star-by-Star $\alpha_{\mathrm{grav}}$ ($\alpha_e=1.3$ / $1.0$) & Exclusion |
| :--- | :---: | :---: | :---: | :---: |
| **Primary Validation ($0.2\text{--}2\,\mathrm{kAU}$, $\le 200\,\mathrm{pc}$)** | 89.0 (1.000) | 4,396 | **$1.027\,[1.007, 1.046]$** / **$1.001\,[0.982, 1.027]$** ($E_2$: **$1.001$**) | Degenerate ($0.4\sigma$ / $0.3\sigma$) |
| **Primary Sub-$a_0$ ($5\text{--}30\,\mathrm{kAU}$, $\le 200\,\mathrm{pc}$)** | 0.83 (1.344) | 922 | **$0.972\,[0.934, 1.029]$** / **$0.965\,[0.922, 1.003]$** | $-0.08$ / $-0.15$ (**$6.8\sigma$** / **$7.5\sigma$**; dual-RVS: $6.0\sigma$/$6.6\sigma$) |
| **Primary Deep MOND ($7\text{--}30\,\mathrm{kAU}$, $\le 200\,\mathrm{pc}$)** | 0.57 (1.357) | 643 | **$0.968\,[0.915, 1.016]$** / **$0.945\,[0.888, 0.983]$** | $-0.10$ / $-0.18$ (**$6.3\sigma$** / **$6.9\sigma$**) |
| **Primary Ultra-Wide ($13\text{--}30\,\mathrm{kAU}$, $E_2$)** | **0.21** (1.364) | 209 | DR3 $E_1$: $1.320$ $\to$ DR4 Gold $E_2$: **$1.022\,[0.920, 1.150]$** | Collapses DR3 surge to Newton |
| **Disjoint Validation ($0.2\text{--}2\,\mathrm{kAU}$, $200\text{--}400\,\mathrm{pc}$, slab)** | 46.8 (1.001) | 5,599 | **$1.040\,[1.021, 1.066]$** / **$1.016\,[0.996, 1.038]$** | Conservative slab ($A_{G,\mathrm{med}} = 0.047\,\mathrm{mag}$) |
| **Disjoint Sub-$a_0$ ($5\text{--}30\,\mathrm{kAU}$, $200\text{--}400\,\mathrm{pc}$, raw)** | 1.23 (1.315) | 1,654 | **$1.079\,[1.044, 1.109]$** / **$1.049\,[1.010, 1.083]$** | $+0.25$ / $+0.18$ (**$5.0\sigma$** / **$5.9\sigma$**) |
| **Disjoint Sub-$a_0$ ($5\text{--}30\,\mathrm{kAU}$, $200\text{--}400\,\mathrm{pc}$, slab)** | 1.24 (1.315) | 1,654 | **$1.051\,[1.025, 1.095]$** / **$1.040\,[1.001, 1.074]$** (rel. $1.011$) | $+0.23$ / $+0.13$ (**$5.3\sigma$** / **$6.1\sigma$**; dual-RVS: $4.9\sigma$/$5.7\sigma$) |
| **Combined Shared-Cal. ($5\text{--}30\,\mathrm{kAU}$, $d \le 400\,\mathrm{pc}$)** | 1.08 (1.327) | **2,576** | Shared $\pm 1.62\%$ $\delta_m$, free $f_{\mathrm{res},1}, f_{\mathrm{res},2}$ | $+0.15\,[+0.03, +0.20]$ (**$7.8\sigma$**) / **$0.00\,[-0.08, +0.10]$** (**$9.0\sigma$**) |

### 3. Theory Variants, Systematic Splits, Echelle 3D Audits, Prior-Free 2D & EFE Quadrupole

- **AQUAL & $g_{\mathrm{ext}}$ sweep (shared-calibration combined $d \le 400\,\mathrm{pc}$, $\alpha_e = 1.3$):**
  - QUMOND+EFE MLS across $g_{\mathrm{ext}} = 1.6, 1.8, 2.0, 2.2\,a_0$: excluded at **$8.8\sigma, 7.8\sigma, 7.0\sigma, 6.3\sigma$** ($d \le 200\,\mathrm{pc}$ alone: $7.5\sigma, 6.8\sigma, 6.2\sigma, 5.7\sigma$).
  - Conservative AQUAL ($0.82\times$ QUMOND excess): excluded at **$6.3\sigma$** ($g_{\mathrm{ext}} = 1.8\,a_0$; $5.8\sigma$ inner) and **$5.0\sigma$** ($g_{\mathrm{ext}} = 2.2\,a_0$; $4.8\sigma$ inner).
- **Ground-based high-resolution echelle 3D audits:**
  - **C3PO bound ($N = 57$, Saad & Ting 2026):** DR4 directly unmasks **35.1%** (`20/57`), whose published median $\tilde{v} = 0.678$ is $34\%$ higher than the 37 DR4-clean pairs ($0.506$; DR4-clean 1D/2D/3D medians $0.308/0.497/0.697$ match Newton).
  - **Chae (2026, arXiv:2601.21728, $N = 36$):** DR4 unmasks **19.4%** (`7/36`: IDs `16, 39, 50, 58, 59, 60, 66`, including high-$\Gamma$ HARPS pairs `59` and `39`). Sign-agnostic multi-epoch RV cross-checks across the 5 C3PO$\times$Chae overlaps expose **2 further DR4-clean spectroscopic binaries** (`id 26` / `DY_Binary_21_Star_B`: $\ge 2.62\,\mathrm{km\,s^{-1}}$, $32\sigma$; `id 34` / `Star54b`: $\ge 0.80\,\mathrm{km\,s^{-1}}$).
- **Spectroscopic metallicity, mass-slope, and strict quality cuts ($d \le 200\,\mathrm{pc}$, $5\text{--}30\,\mathrm{kAU}$, $\alpha_e = 1.3$):**
  - `ap_rvs` $[\mathrm{Fe/H}]$ splits (`N = 6,540` with RVS $[\mathrm{Fe/H}]$): Metal-poor ($-0.41\,\mathrm{dex}$, $N=458$): $\gamma = 1.008\,[0.940, 1.099]$ (**$4.2\sigma$**); Metal-rich ($+0.04\,\mathrm{dex}$, $N=459$): $\gamma = 0.952\,[0.900, 0.986]$ (**$5.9\sigma$**).
  - Mass splits: $M_{\mathrm{tot}} < 1.15\,M_\odot$ ($N=275$): $\gamma = 0.967$ (**$4.0\sigma$**); $M_{\mathrm{tot}} \ge 1.35\,M_\odot$ ($N=426$): $\gamma = 1.049$ (**$4.4\sigma$**).
  - Quality cuts: $\mathrm{RUWE}_{\mathrm{DR4}} < 1.08$ ($N=881$): $\gamma = 0.955$ (**$7.2\sigma$**); $\sigma_{\tilde{v}} < 0.025$ ($N=664$): $\gamma = 0.960$ (**$5.6\sigma$**); tight CMD $|\Delta M_G| < 0.25$ ($N=726$): $\gamma = 1.033$ (**$6.5\sigma$**); $0.78\times$ slower undetected triples (Shepherd et al. 2026): $\gamma = 1.049$ (**$5.1\sigma$**).
- **Prior-free Joint 2D $(\tilde{v}, \gamma_{rv})$ likelihood (profiling freely over $\alpha_e \in [0.6, 1.8]$, $f_{\mathrm{res}}$, and $\delta_m$):** Using the isotropic empirical 2D triple template ($\mathrm{med}\,\gamma_{rv} = 44.8^\circ$, $N = 2{,}019$), the data independently select $\alpha_e = 1.0$ and exclude QUMOND+EFE at **$6.7\sigma$** ($d \le 200\,\mathrm{pc}$), **$4.9\sigma$** (disjoint $200\text{--}400\,\mathrm{pc}$ slab), and **$7.7\sigma$** (combined $N = 2{,}576$, $\Delta\ln\mathcal{L} = +29.5$).
- **Mass-independent EFE Galactic-Center quadrupole ($\hat{\mathbf{s}}$ vs. $\hat{\mathbf{g}}_{\mathrm{GC}}$, $|\mathbf{g}_\perp| \ge 0.65$):** Exact 3D symplectic orbital integration of $\Phi_{\mathrm{QUMOND}}(r, \theta) = -(GM\nu_e/r)(1 + \frac{1}{2}L_e\sin^2\theta)$ predicts $\gamma_\parallel/\gamma_\perp = \mathbf{1.129}$ ($\tilde{v} < \sqrt{2}$). Combined DR4 Gold recovers Newtonian isotropy at $0.2\text{--}2\,\mathrm{kAU}$ ($N = 7{,}769$): **$1.017 \pm 0.032$**, vs. **$0.936 \pm 0.053$** at $5\text{--}30\,\mathrm{kAU}$ ($N = 2{,}063$, **$3.7\sigma$ below QUMOND**) and **$0.930 \pm 0.063$** at $7\text{--}30\,\mathrm{kAU}$ ($N = 1{,}331$, **$3.1\sigma$ below QUMOND**).
- **Caveats:** Unresolved $P \gtrsim 15\,\mathrm{yr}$ triples (directly measured at $14\%$ via 25-yr HGCA and absorbed via $f_{\mathrm{res}}$); small-$N$ $f_{\mathrm{res}} \to 0$ boundary sensitivity in low-tail subsets ($d \le 125\,\mathrm{pc}$ or equal-mass twins); residual extinction beyond the conservative $0.047\,\mathrm{mag}$ dust slab in $200\text{--}400\,\mathrm{pc}$ (explaining its uniform $+4\%$ offset in both $0.2\text{--}2$ and $5\text{--}30\,\mathrm{kAU}$); and 2D sky-plane projection.

## Summary Figure

![Figure 1](./figures/rnaas_figure1.png)

## Explainer Video

[![Watch the 1:16 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:16)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project gravity`.*

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — RNAAS-formatted exploratory note ($\le 150$-word abstract, $\le 1500$-word total, 1 figure float)
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 6-panel summary figure
- [`video/explainer.mp4`](./video/explainer.mp4) · [`video/poster.png`](./video/poster.png) — 1080p silent motion-graphics explainer (1:16) and README preview frame
- [`data/rpo_mass_calibration.csv`](./data/rpo_mass_calibration.csv) — 239 `gaiadr4.resolved_pair_orbit` main-sequence visual binaries for independent Keplerian $M(M_G)$ calibration
- [`data/dr3_low_accel_forensic_audit.csv`](./data/dr3_low_accel_forensic_audit.csv) — 14,021 primary ($d \le 200\,\mathrm{pc}$) DR3-clean pairs (3,963 in $2\text{--}30\,\mathrm{kAU}$) with DR4 unmasking channels and epoch shifts
- [`data/dr4_gold_wide_binaries.csv`](./data/dr4_gold_wide_binaries.csv) — 6,746 primary ($d \le 200\,\mathrm{pc}$) *Gaia* DR4 Gold wide binaries (including ICRS coordinates, Galactic latitude, and `ap_rvs` $[\mathrm{Fe/H}]$)
- [`data/dr4_unmasked_triple_template.csv`](./data/dr4_unmasked_triple_template.csv) — 846 empirical primary DR4-unmasked triples ($2\text{--}30\,\mathrm{kAU}$)
- [`data/disjoint_200_400pc_dr4_gold.csv`](./data/disjoint_200_400pc_dr4_gold.csv) — 10,520 zero-overlap $200\text{--}400\,\mathrm{pc}$ *Gaia* DR4 Gold wide binaries (1,654 in $5\text{--}30\,\mathrm{kAU}$)
- [`data/disjoint_200_400pc_dr3_audit_2_30kau.csv`](./data/disjoint_200_400pc_dr3_audit_2_30kau.csv) — 6,925 disjoint $200\text{--}400\,\mathrm{pc}$ DR3-clean audit pairs ($2\text{--}30\,\mathrm{kAU}$)
- [`data/disjoint_200_400pc_triple_template.csv`](./data/disjoint_200_400pc_triple_template.csv) — 2,019 empirical $200\text{--}400\,\mathrm{pc}$ DR4-unmasked triples (with 2D $(\tilde{v}, \gamma_{rv})$ angles)
- [`data/hgca_25yr_decoupled_dr4_audit.csv`](./data/hgca_25yr_decoupled_dr4_audit.csv) — 147 MS *Hipparcos*–*Gaia* wide binaries ($2\text{--}30\,\mathrm{kAU}$) pairing 25-year HGCA/PMa flags with pure DR4 velocities
- [`data/spectroscopic_c3po_chae2026_dr4_audit.csv`](./data/spectroscopic_c3po_chae2026_dr4_audit.csv) — 136 ground-based echelle 3D benchmark pairs (100 C3PO + 36 Chae 2026) audited against *Gaia* DR4
- [`data/gravity_summary_stats.json`](./data/gravity_summary_stats.json) — complete serialized statistical summary table
- [`scripts/01_build_wide_binary_gravity_catalogs.py`](./scripts/01_build_wide_binary_gravity_catalogs.py) — primary ($d \le 200\,\mathrm{pc}$) VizieR + ESA *Gaia* DR4 TAP builder
- [`scripts/01b_build_independent_validation_catalogs.py`](./scripts/01b_build_independent_validation_catalogs.py) — disjoint $200\text{--}400\,\mathrm{pc}$, 25-yr HGCA, C3PO/Chae 2026, and `ap_rvs` $[\mathrm{Fe/H}]$ validation catalog builder
- [`scripts/02_make_figure_and_stats.py`](./scripts/02_make_figure_and_stats.py) — 100% offline unified statistics, shared-calibration & prior-free 2D likelihoods, exact 3D EFE quadrupole simulation, and 6-panel figure builder

## Reproduction

```bash
pip install -r requirements.txt

# 1. Build primary d <= 200 pc catalogs from CfA VizieR + ESA Gaia DR4 TAP (~3 min)
python scripts/01_build_wide_binary_gravity_catalogs.py

# 2. Build disjoint 200-400 pc, 25-yr HGCA, C3PO/Chae 2026, and [Fe/H] validation catalogs (~4 min)
python scripts/01b_build_independent_validation_catalogs.py

# 3. Run full offline statistics, 3D QUMOND simulation, and regenerate figures/rnaas_figure1.{pdf,png} (~4 min)
python scripts/02_make_figure_and_stats.py

# 4. Optional: check RNAAS limits and recompile manuscript PDF
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

MIT License for original code; CC-BY-4.0 for original derived catalogs, manuscripts, figures, and explainer media. See [`LICENSE`](./LICENSE) and [`../LICENSE-DATA`](../LICENSE-DATA).

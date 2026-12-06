# Sky-Plane Co-Revolution and Mutual Inclinations of Cold Giant Planets and Wide Stellar Companions Out to 20,000 AU in *Gaia* DR4

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis built on public ESA *Gaia* Data Release 4 (DR4) data. This note has not been submitted to or peer-reviewed by any journal.

**Surveys:** ESA *Gaia* DR4 (`nss_two_body_orbit`, `nss_resolved_pair`, `nss_resolved_pair_supp`, `resolved_pair_orbit`, `all_source_astrometry`, `nss_orbital_alternative_validation_criteria_k1_a0`)

**Key artifacts:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Figure 1 (PNG)](./figures/rnaas_figure1.png) · [Figure 1 (PDF)](./figures/rnaas_figure1.pdf) · [Explainer Video (MP4)](./video/explainer.mp4) · [Wide-Binary Catalog (CSV)](./data/allsky_substellar_wide_binaries.csv) · [Triples Catalog (CSV)](./data/nss_resolved_pair_bound_triples.csv) · [Summary Stats (JSON)](./data/chirality_summary_stats.json)

## Overview

Transit surveys showed that close-in planets in wide binaries align with their stellar companion's sky-plane separation inside $s \lesssim 700\,\mathrm{AU}$, but appear isotropic beyond $700\,\mathrm{AU}$ (Christian et al. 2022; Dupuy et al. 2022). Because transits ($i \approx 90^\circ$) and Doppler velocities suffer a $\pm i$ mirror degeneracy, they cannot tell whether an inner planet and outer star revolve in the same sense on the sky (prograde) or opposite sense (retrograde).

Full *Gaia* DR4 astrometric orbits (`gaiadr4.nss_two_body_orbit`) break this degeneracy via $\operatorname{sign}(\cos i_{\mathrm{in}})$. Comparing against the strictly phase-invariant line-of-sight orbital angular-momentum sign of bound wide companions,

$$\operatorname{sign}(L_{\mathrm{bin},z}) = \operatorname{sign}(\Delta\delta\,\Delta\mu_{\alpha^*} - \Delta\alpha^*\,\Delta\mu_\delta),$$

tests per-system sky-plane revolution-sense agreement, whose prograde fraction obeys $f_+ = 1 - \langle\psi\rangle / 180^\circ$ over isotropic viewing angles to constrain the ensemble 3D mutual inclination $\langle\psi\rangle \in [0^\circ, 180^\circ]$. Because excluding near-edge-on orbits preferentially removes narrow retrograde viewing lunes around $\cos i = 0$, we report both **unfiltered** $f_+$ (yielding selection-unbiased $\langle\psi\rangle$ where $\lvert\cos i_{\mathrm{in}}\rvert$ is isotropic) and **quality-cut** $f_+$ ($\lvert L_{\mathrm{bin},z}\rvert/\sigma_{L_z} \ge 3$, $\lvert i_{\mathrm{in}} - 90^\circ\rvert > 2\sigma_i$) calibrated with forward Monte Carlo simulations.

## Key Findings

| Sample / Control | $N_{\mathrm{total}}$ | Unfiltered $f_+$ ($k/N$, unbiased $\langle\psi\rangle$) | Quality-Cut $f_+$ ($k/N$) | Cut Two-Sided $p$ | Median $\lvert\Delta\mathrm{PA}\rvert$ (KS $p$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Visual-orbit calibration (`resolved_pair_orbit`, $\lvert i-90^\circ\rvert>10^\circ$, $\lvert i-270^\circ\rvert>10^\circ$)** | 472 | — | **99.7%** (394/395) | $1.5 \times 10^{-116}$ | — |
| **Cold giant planets ($<23\,M_{\mathrm{Jup}}$, $p_{\mathrm{dark}} \ge 0.80$, all bound)** | 147 | **68.0%** (100/147; **$58^\circ \pm 7^\circ$**) | **72.7%** (72/99) | **$6.9 \times 10^{-6}$** | $38.2^\circ$ ($0.12$) |
| **Cold giant planets ($<23\,M_{\mathrm{Jup}}$, unblended $>2.5''$, $\mathrm{RUWE}_{\mathrm{comp}}<1.4$)** | 115 | **67.8%** (78/115; $58^\circ \pm 8^\circ$) | **74.7%** (59/79) | **$1.3 \times 10^{-5}$** | $39.4^\circ$ ($0.15$) |
| **Classical cold Jupiters ($<13\,M_{\mathrm{Jup}}$, all / unblended)** | 121 / 95 | **70.2%** (85/121) / **70.5%** (67/95) | **73.2%** (60/82) / **74.6%** (50/67) | $3.2\times 10^{-5}$ / $6.7\times 10^{-5}$ | $36.9^\circ$ ($0.055$) |
| **DPAC `gold_sample` planets ($<23\,M_{\mathrm{Jup}}$)** | 101 | **66.3%** (67/101; $61^\circ \pm 8^\circ$) | **68.1%** (47/69) | $3.5 \times 10^{-3}$ | **$31.6^\circ$ ($8.5 \times 10^{-3}$)** |
| **Planets ($<23\,M_{\mathrm{Jup}}$), close binaries ($s < 700\,\mathrm{AU}$)** | 54 | **70.4%** (38/54; $53^\circ \pm 11^\circ$) | **75.0%** (27/36) | $3.9 \times 10^{-3}$ | **$27.1^\circ$ ($9.8 \times 10^{-3}$)** |
| **Planets ($<23\,M_{\mathrm{Jup}}$), wide binaries ($700 \le s \le 20{,}000\,\mathrm{AU}$)** | 93 | **66.7%** (62/93; $60^\circ \pm 9^\circ$) | **71.4%** (45/63) | **$9.0 \times 10^{-4}$** | **$46.0^\circ$ ($1.00$)** |
| **Brown dwarfs ($23\text{--}80\,M_{\mathrm{Jup}}$, $p_{\mathrm{dark}} \ge 0.80$)** | 210 | **52.9%** (111/210; $85^\circ \pm 6^\circ$) | **56.3%** (85/151) | $0.14$ | $43.5^\circ$ ($0.44$) |
| **Very-low-mass stars ($80\text{--}140\,M_{\mathrm{Jup}}$, $p_{\mathrm{dark}} \ge 0.80$)** | 410 | **58.5%** (240/410; $75^\circ \pm 4^\circ$) | **61.2%** (189/309) | $1.0 \times 10^{-4}$ | $41.5^\circ$ ($0.24$) |
| **Bound `nss_resolved_pair` hierarchical triples (`strict_sample`, $\rho \le 4.00''$)** | 4,197 | **57.8%** (2,426/4,197; $76^\circ \pm 1^\circ$) | **59.8%** (1,770/2,959) | $1.1 \times 10^{-26}$ | $44.2^\circ$ ($2.2 \times 10^{-3}$) |
| **Unbound chance-alignment field-pair control (same $240''$ cones)** | 4,607 | **49.6%** (2,285/4,607; $91^\circ \pm 1^\circ$) | **49.4%** (2,017/4,081) | $0.47$ ($z = -0.74\sigma$) | $45.7^\circ$ ($0.51$) |
| **10,000-trial host–companion permutation null ($<23\,M_{\mathrm{Jup}}$)** | 99 | — | **50.0% $\pm$ 5.0%** (0/10,000 $\ge 72.7\%$) | $<10^{-4}$ | — |

- **Unbiased 3D mutual inclination & geometry checks:** Across all 147 bound $<23\,M_{\mathrm{Jup}}$ binaries, $\lvert\cos i_{\mathrm{in}}\rvert$ is isotropic (mean 0.508, KS $p = 0.13$), so the unfiltered prograde fraction 68.0% (100/147, $p = 1.5 \times 10^{-5}$) directly yields $\langle\psi\rangle = 58^\circ \pm 7^\circ$. Forward Monte Carlo modeling of the empirical $\sigma_i$ and $L_z$ S/N cuts recovers $\langle\psi\rangle \approx 61^\circ\text{--}63^\circ$ for the quality-cut 72.7% (72/99). Exact 3D spherical meridian parallel transport gives 0/147 planet sign flips (1/787 overall; 72/98 = 73.5% cut), and restricting to completed inner orbits ($P \le 2010\,\mathrm{d}$) preserves 67.4% unfiltered (95/141) and 72.3% cut (68/94).
- **Resolving the $700\,\mathrm{AU}$ paradox:** Inside $700\,\mathrm{AU}$, cold giant planets show both sky co-revolution (75.0% cut, 70.4% unfiltered) and tight ascending-node alignment (median $\lvert\Delta\mathrm{PA}\rvert = 27.1^\circ$, KS $p = 9.8 \times 10^{-3}$; $24.1^\circ$, KS $p = 0.024$ unblended), tracing disk torquing (Batygin 2012; Lai 2014). Beyond $700\,\mathrm{AU}$, sky-plane nodes phase-mix completely ($\lvert\Delta\mathrm{PA}\rvert = 46.0^\circ$, KS $p = 1.00$; Mann–Whitney vs. $<700\,\mathrm{AU}$ $p = 0.022$; $41.9^\circ$ unblended), yet prograde co-revolution persists at 71.4% (45/63, $p = 9.0 \times 10^{-4}$; 66.7%, 62/93 unfiltered; 75.0%, 42/56 unblended; 71.4%, 35/49 under strict $\Delta v_\perp < 0.5\,v_{\mathrm{esc}}$). Across finer bins beyond $700\,\mathrm{AU}$, the excess peaks at $700\text{--}2{,}000\,\mathrm{AU}$ (72.7%, 24/33) and $6{,}000\text{--}20{,}000\,\mathrm{AU}$ (90.0%, 9/10) with a flatter $2{,}000\text{--}6{,}000\,\mathrm{AU}$ interval (60.0%, 12/20).
- **Dynamical counterpart to the $23\,M_{\mathrm{Jup}}$ boundary & caveats:** Across DPAC's $23.1 \pm 1.2\,M_{\mathrm{Jup}}$ metallicity transition (Ségransan et al. 2026), prograde co-revolution drops sharply in $23\text{--}80\,M_{\mathrm{Jup}}$ brown dwarfs (52.9% unfiltered, 56.3% cut). The planet–brown-dwarf step holds under unfiltered Fisher ($p = 0.0045$), cut Fisher ($p = 0.011$; $p = 0.028$ unblended), matched fixed-inclination cuts without $\sigma_i$ selection ($\lvert i_{\mathrm{in}} - 90^\circ\rvert > 20^\circ$: 75.3% vs. 51.8%, $p = 0.0011$), and multivariable logistic regression controlling for host $M_G$, $\log s$, $\lvert\cos i_{\mathrm{in}}\rvert$, and $\log P$ ($\beta = +0.88 \pm 0.30$, $z = +2.93$, $p = 0.0034$; unfiltered $p = 0.0044$). Above $80\,M_{\mathrm{Jup}}$, very-low-mass stars (61.2% cut) and `nss_resolved_pair` triples (59.8% cut; 59.9% across 4,127 unique outer pairs; 57.7% at $\rho \ge 2.5''$; 57.6% for $>140\,M_{\mathrm{Jup}}$) recover moderate stellar chirality.
- **Caveats:** Single-epoch projected separations, fixed $2.5\,M_\odot$ escape-velocity bounds, smaller counts in $13\text{--}23\,M_{\mathrm{Jup}}$ (12/17 cut, 57.7% unfiltered) and beyond $2{,}000\,\mathrm{AU}$, and softer statistics at $\rho \ge 10''$ (32/51 = 62.7% cut), so the planet signal is driven primarily by $<13\,M_{\mathrm{Jup}}$ cold Jupiters inside $2{,}000\,\mathrm{AU}$.

## Summary Figure

![Figure 1](./figures/rnaas_figure1.png)

## Explainer Video

[![Watch the 1:26 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:26)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project chirality`.*

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — 3-page RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`video/explainer.mp4`](./video/explainer.mp4) · [`video/poster.png`](./video/poster.png) — 1080p silent motion-graphics explainer (1:26) and README preview frame
- [`data/allsky_substellar_wide_binaries.csv`](./data/allsky_substellar_wide_binaries.csv) — 787 boundary-complete all-sky bound wide binaries ($s \le 20{,}000\,\mathrm{AU}$) around `strict_sample` $<140\,M_{\mathrm{Jup}}$ hosts with astrometric inclinations
- [`data/rpo_sign_calibration.csv`](./data/rpo_sign_calibration.csv) — 472 `resolved_pair_orbit` visual binaries used for ground-truth sign calibration (394/395 = 99.75%)
- [`data/nss_resolved_pair_bound_triples.csv`](./data/nss_resolved_pair_bound_triples.csv) — 4,197 bound `strict_sample` hierarchical triples in `nss_resolved_pair` (+ `supp`) with astrometric inclinations and exact on-sky offsets
- [`data/unbound_field_control_pairs.csv`](./data/unbound_field_control_pairs.csv) — 4,607 unbound chance-alignment field pairs in the same $240''$ cones
- [`data/chirality_summary_stats.json`](./data/chirality_summary_stats.json) — full serialized statistical verification table (including unfiltered, matched-cut, logistic-regression, and forward-MC checks)
- [`scripts/01_build_wide_binary_chirality_catalogs.py`](./scripts/01_build_wide_binary_chirality_catalogs.py) — end-to-end ESA *Gaia* DR4 async TAP HEALPix-8 B-tree pipeline
- [`scripts/02_make_figure_and_stats.py`](./scripts/02_make_figure_and_stats.py) — offline statistical suite, forward MC calibration, and 4-panel figure builder

## Reproduction

```bash
pip install -r requirements.txt

# 1. Query ESA Gaia DR4 TAP and build all four catalogs under data/ (~2.5 min)
python scripts/01_build_wide_binary_chirality_catalogs.py

# 2. Run all statistical tests and regenerate figures/rnaas_figure1.{pdf,png} (offline, ~3 s)
python scripts/02_make_figure_and_stats.py

# 3. Optional: check RNAAS limits and recompile manuscript PDF
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

MIT License for original code; CC-BY-4.0 for original derived catalogs, manuscripts, figures, and explainer media. See [`LICENSE`](./LICENSE) and [`../LICENSE-DATA`](../LICENSE-DATA).

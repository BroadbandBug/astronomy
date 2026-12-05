# Three-Dimensional Co-Revolution of Cold Giant Planets and Wide Stellar Companions Out to 20,000 AU in *Gaia* DR4

> **Status:** Exploratory, unreviewed analysis built on public ESA *Gaia* Data Release 4 (DR4) data. This note has not been submitted to or peer-reviewed by any journal.

## Overview

Transit surveys showed that close-in planets in wide binaries align with their stellar companion's sky-plane separation inside $s \lesssim 700\,\mathrm{AU}$, but appear isotropic beyond $700\,\mathrm{AU}$ (Christian et al. 2022; Dupuy et al. 2022). Because transits ($i \approx 90^\circ$) and Doppler velocities suffer a $\pm i$ mirror degeneracy, they cannot tell whether an inner planet and outer star revolve in the same 3D sense (prograde) or opposite sense (retrograde).

Full *Gaia* DR4 astrometric orbits (`gaiadr4.nss_two_body_orbit`) break this degeneracy via $\operatorname{sign}(\cos i_{\mathrm{in}})$. Comparing against the strictly phase-invariant line-of-sight orbital angular-momentum sign of bound wide companions,

$$\operatorname{sign}(L_{\mathrm{bin},z}) = \operatorname{sign}(\Delta\delta\,\Delta\mu_{\alpha^*} - \Delta\alpha^*\,\Delta\mu_\delta),$$

gives a parameter-free 3D chirality observable whose prograde fraction obeys $f_+ = 1 - \langle\psi\rangle / 180^\circ$ over isotropic viewing angles for 3D mutual inclination $\psi \in [0^\circ, 180^\circ]$.

## Key Findings

| Sample / Control | $N_{\mathrm{total}}$ | Prograde $f_+$ ($k/N$) | Two-Sided $p$ | Implied $\langle\psi\rangle$ | Median $|\Delta\mathrm{PA}|$ (KS $p$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Ground-truth visual orbits (`resolved_pair_orbit`, $\|i-90^\circ\|>10^\circ$)** | 472 | **98.6%** (421/427) | $4.8 \times 10^{-116}$ | — | — |
| **Cold giant planets ($<23\,M_{\mathrm{Jup}}$, $p_{\mathrm{dark}} \ge 0.80$, all bound)** | 147 | **72.7%** (72/99) | **$6.9 \times 10^{-6}$** | $49^\circ \pm 8^\circ$ | $38.2^\circ$ ($0.12$) |
| **Cold giant planets ($<23\,M_{\mathrm{Jup}}$, unblended $>2.5''$, $\mathrm{RUWE}_{\mathrm{comp}}<1.4$)** | 115 | **74.7%** (59/79) | **$1.3 \times 10^{-5}$** | $46^\circ \pm 9^\circ$ | $39.4^\circ$ ($0.15$) |
| **Classical cold Jupiters ($<13\,M_{\mathrm{Jup}}$, all / unblended)** | 121 / 95 | **73.2%** (60/82) / **74.6%** (50/67) | $3.2\times 10^{-5}$ / $6.7\times 10^{-5}$ | $48^\circ$ / $46^\circ$ | $36.9^\circ$ ($0.055$) |
| **DPAC `gold_sample` planets ($<23\,M_{\mathrm{Jup}}$)** | 101 | **68.1%** (47/69) | $3.5 \times 10^{-3}$ | $57^\circ \pm 10^\circ$ | **$31.6^\circ$ ($8.5 \times 10^{-3}$)** |
| **Planets ($<23\,M_{\mathrm{Jup}}$), close binaries ($s < 700\,\mathrm{AU}$)** | 54 | **75.0%** (27/36) | $3.9 \times 10^{-3}$ | $45^\circ \pm 13^\circ$ | **$27.1^\circ$ ($9.8 \times 10^{-3}$)** |
| **Planets ($<23\,M_{\mathrm{Jup}}$), very wide binaries ($700 \le s \le 20{,}000\,\mathrm{AU}$)** | 93 | **71.4%** (45/63) | **$9.0 \times 10^{-4}$** | $51^\circ \pm 10^\circ$ | **$46.0^\circ$ ($1.00$)** |
| **Brown dwarfs ($23\text{--}80\,M_{\mathrm{Jup}}$, $p_{\mathrm{dark}} \ge 0.80$)** | 210 | **56.3%** (85/151) | $0.14$ | $79^\circ \pm 7^\circ$ | $43.5^\circ$ ($0.44$) |
| **Very-low-mass stars ($80\text{--}140\,M_{\mathrm{Jup}}$, $p_{\mathrm{dark}} \ge 0.80$)** | 411 | **61.2%** (189/309) | $1.0 \times 10^{-4}$ | $70^\circ \pm 5^\circ$ | $41.5^\circ$ ($0.24$) |
| **Bound `nss_resolved_pair` hierarchical triples (`strict_sample`)** | 4,205 | **59.7%** (1,672/2,801) | $9.3 \times 10^{-25}$ | $73^\circ \pm 2^\circ$ | $43.9^\circ$ ($0.022$) |
| **Unbound chance-alignment field-pair control (same $240''$ cones)** | 4,610 | **49.4%** (2,017/4,081) | $0.47$ ($z = -0.74\sigma$) | $91^\circ \pm 1^\circ$ | $45.7^\circ$ ($0.51$) |
| **10,000-trial host–companion permutation null ($<23\,M_{\mathrm{Jup}}$)** | 99 | **50.0% $\pm$ 5.0%** (0/10,000 $\ge 72.7\%$) | $<10^{-4}$ | — | — |

- **Resolving the $700\,\mathrm{AU}$ paradox:** Inside $700\,\mathrm{AU}$, cold giant planets exhibit both 3D prograde chirality ($75.0\%$) and strong sky-plane ascending-node alignment (median $|\Delta\mathrm{PA}| = 27.1^\circ$, KS $p = 9.8 \times 10^{-3}$), tracing gravitational disk torquing (Batygin 2012; Lai 2014). Beyond $700\,\mathrm{AU}$, ascending nodes completely phase-mix (median $|\Delta\mathrm{PA}| = 46.0^\circ$, KS $p = 1.00$; Mann–Whitney vs. $<700\,\mathrm{AU}$ $p = 0.022$), explaining why transit surveys inferred isotropy, **yet 3D prograde co-revolution persists at $71.4\%$ out to $20{,}000\,\mathrm{AU}$**, pointing to shared primordial angular-momentum chirality from rotating molecular cloud cores.
- **Dynamical counterpart to the $23\,M_{\mathrm{Jup}}$ transition:** Across DPAC's $23.1 \pm 1.2\,M_{\mathrm{Jup}}$ metallicity transition (Ségransan et al. 2026), co-revolution drops sharply from $72.7\%$ ($<23\,M_{\mathrm{Jup}}$) to $56.3\%$ in $23\text{--}80\,M_{\mathrm{Jup}}$ brown dwarfs (two-sided Fisher's exact $p = 0.011$ overall; $p = 0.028$ unblended), before recovering to $61.2\%$ in $80\text{--}140\,M_{\mathrm{Jup}}$ very-low-mass stars.

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — 3-page RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`data/allsky_substellar_wide_binaries.csv`](./data/allsky_substellar_wide_binaries.csv) — 788 boundary-complete all-sky bound wide binaries ($s \le 20{,}000\,\mathrm{AU}$) around `strict_sample` $<140\,M_{\mathrm{Jup}}$ hosts
- [`data/rpo_sign_calibration.csv`](./data/rpo_sign_calibration.csv) — 472 `resolved_pair_orbit` visual binaries used for ground-truth sign calibration
- [`data/nss_resolved_pair_bound_triples.csv`](./data/nss_resolved_pair_bound_triples.csv) — 4,205 bound `strict_sample` hierarchical triples in `nss_resolved_pair` (+ `supp`)
- [`data/unbound_field_control_pairs.csv`](./data/unbound_field_control_pairs.csv) — 4,610 unbound chance-alignment field pairs in the same $240''$ cones
- [`data/chirality_summary_stats.json`](./data/chirality_summary_stats.json) — full serialized statistical verification table
- [`scripts/01_build_wide_binary_chirality_catalogs.py`](./scripts/01_build_wide_binary_chirality_catalogs.py) — end-to-end ESA *Gaia* DR4 async TAP HEALPix-8 B-tree pipeline
- [`scripts/02_make_figure_and_stats.py`](./scripts/02_make_figure_and_stats.py) — offline statistical suite and 4-panel figure builder

## Reproduction

```bash
pip install -r requirements.txt

# 1. Query ESA Gaia DR4 TAP and build all four catalogs under data/ (~2.5 min)
python scripts/01_build_wide_binary_chirality_catalogs.py

# 2. Run all statistical tests and regenerate figures/rnaas_figure1.{pdf,png} (offline, ~3 s)
python scripts/02_make_figure_and_stats.py
```

## License

MIT License for original code; CC-BY-4.0 for original derived catalogs, text, and figures. See [`LICENSE`](./LICENSE).

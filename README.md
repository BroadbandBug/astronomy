# Astronomy

> **Status:** Exploratory, AI-assisted data-mining pipelines and unreviewed draft writeups. Nothing here has been peer-reviewed or submitted to a journal.

This repo holds reproducible pipelines, vetted CSV catalogs, figures, and draft papers built on top of public 2026 astronomy data releases (primarily *Gaia* DR4, plus *GALEX*, ZTF, and NEOWISE). Each project lives in its own self-contained folder with the scripts, cached data, and compiled PDF needed to audit or reproduce the result end-to-end.

## Projects

| Project | Paper | Code | Data | Bottom Line |
| :--- | :--- | :--- | :--- | :--- |
| **[gaia-dr4-dark-companions](./gaia-dr4-dark-companions/)** | [PDF](./gaia-dr4-dark-companions/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-dark-companions/paper/rnaas_note.tex) | [`src/`](./gaia-dr4-dark-companions/src/) | [All 86](./gaia-dr4-dark-companions/catalogs/gaia_dr4_all_86_vetted_candidates.csv) · [Top 32](./gaia-dr4-dark-companions/catalogs/gaia_dr4_tier1_32_candidates.csv) | 86 vetted sub-6 M☉ dark-companion binary candidates (77 new in DR4), including 32 Tier-1 flagships. |
| **[gaia-dr4-wd-accretion-spin-orbit](./gaia-dr4-wd-accretion-spin-orbit/)** | [PDF](./gaia-dr4-wd-accretion-spin-orbit/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-wd-accretion-spin-orbit/paper/rnaas_note.tex) | [Scripts](./gaia-dr4-wd-accretion-spin-orbit/) | [337 Binaries](./gaia-dr4-wd-accretion-spin-orbit/catalog_fuv_confirmed_wd_ms_binaries.csv) | 7.0σ spin–orbit alignment signal in 337 UV-confirmed white-dwarf wide binaries, with a sharp cutoff at the Kraft break. |
| **[gaia-dr4-wd-planetary-debris](./gaia-dr4-wd-planetary-debris/)** | [PDF](./gaia-dr4-wd-planetary-debris/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-wd-planetary-debris/paper/rnaas_note.tex) | [`scripts/`](./gaia-dr4-wd-planetary-debris/scripts/) | [All-Sky Census](./gaia-dr4-wd-planetary-debris/data/allsky_gaia_dr4_wd_debris_census.csv) · [5 New WDs](./gaia-dr4-wd-planetary-debris/data/five_new_wd_debris_discoveries.csv) | Complete all-sky *Gaia* DR4 search recovering 4/4 debris-WD benchmarks and uncovering 5 isolated WDs with 29%–71% multi-month dust obscurations across both hemispheres. |
| **[gaia-dr4-dusty-dimming-star](./gaia-dr4-dusty-dimming-star/)** | [PDF](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.tex) | [`scripts/`](./gaia-dr4-dusty-dimming-star/scripts/) | [Candidates](./gaia-dr4-dusty-dimming-star/data/three_obscuration_stars_gaia_dr4.csv) | Uncatalogued star at b = −30° with 3.4 mag Gaia fades, a second 1.4–2.3 mag ZTF event in 2022, and a 0.21 mag NEOWISE W2 brightening (5.9σ vs. field stars). |

---

## Project Summaries

### 1. Sub-6 M☉ Dark Companions in *Gaia* DR4 ([`gaia-dr4-dark-companions/`](./gaia-dr4-dark-companions/))
- **Goal:** Find dormant neutron stars and lower-mass-gap black holes (1.38–6 M☉) orbiting normal stars—the mass range below Gaia DPAC's official ≥ 6 M☉ black-hole catalog.
- **Pipeline:** Mines 10 *Gaia* DR4 tables via 12 ADQL queries (14,762 initial suspects), runs a 12,000-sample covariance-aware Monte Carlo mass solver, filters out blended/crowded/variable false positives, and cross-checks raw epoch radial velocities and multi-wavelength archives (SIMBAD, SDSS, ZTF, TESS).
- **Output:** **86 vetted candidates** (80 neutron-star regime, 6 mass-gap regime), led by **32 Tier-1 systems** (3 independently confirmed by raw epoch RVs and 29 where even a hidden twin-star inner binary is ruled out).
- **Key links:** [Draft PDF](./gaia-dr4-dark-companions/paper/rnaas_note.pdf) · [Main Figure](./gaia-dr4-dark-companions/figures/rnaas_figure1.png) · [Pipeline Code](./gaia-dr4-dark-companions/src/) · [Project README](./gaia-dr4-dark-companions/README.md)

### 2. White-Dwarf Accretion & 3D Spin–Orbit Alignment ([`gaia-dr4-wd-accretion-spin-orbit/`](./gaia-dr4-wd-accretion-spin-orbit/))
- **Goal:** Test whether mass transfer from a dying giant star spins up its wide-binary companion and aligns the companion's spin axis with the orbit.
- **Pipeline:** Cross-matches *Gaia* DR4 wide binaries with *GALEX* far-UV data to isolate hot white-dwarf companions, runs four red-team control tests + Montreal white-dwarf cooling-grid SED fits, and fits a hierarchical 3D Fisher-obliquity model on GPU (`CuPy`).
- **Output:** Across **337 UV-confirmed WD + main-sequence binaries**, hot F/A stars above the Kraft break show strong spin–orbit alignment (mean 3D obliquity ~17°, 7.0σ) and fast rotation (~54 km/s), while cooler G/K stars below the Kraft break show none—consistent with magnetic braking erasing the spin-up.
- **Key links:** [Draft PDF](./gaia-dr4-wd-accretion-spin-orbit/paper/rnaas_note.pdf) · [Figures](./gaia-dr4-wd-accretion-spin-orbit/figures/) · [Catalog CSV](./gaia-dr4-wd-accretion-spin-orbit/catalog_fuv_confirmed_wd_ms_binaries.csv) · [Project README](./gaia-dr4-wd-accretion-spin-orbit/README.md)

### 3. All-Sky *Gaia* DR4 White Dwarfs Obscured by Planetary Debris ([`gaia-dr4-wd-planetary-debris/`](./gaia-dr4-wd-planetary-debris/))
- **Goal:** Extend optical searches for white dwarfs transited or obscured by disintegrating rocky planetesimals across 100% of the sky—including the deep southern hemisphere (δ < −28°) beyond northern ground-based surveys.
- **Pipeline:** Streams all 32,385 blue downward-skewed flat-baseline dippers across *Gaia* DR4 (`gaiadr4.vari_summary`), filters onto unblended single-white-dwarf astrometry and cooling tracks, runs a 500,000-realization *Gaia*-cadence von Neumann–Abbe coherence simulation, calibrates 8-year ZTF DR22 dark-sky + check-star light curves, and evaluates `unWISE` infrared companion limits.
- **Output:** **9 isolated white dwarf dippers across the entire sky**—blindly recovering **4/4 canonical benchmarks** (`WD 1145+017`, `ZTF J0139+5245`, `ZTF J0328-1219`, `ZTF J0313+5206`) alongside **5 previously unreported candidates** (29%–71% flux drops, led by 0.89 M☉ pure-He DB `WD J0551-1230`, deep-southern 71% dipper `WD J0646-7107` at δ = −71°, and recurrent ongoing gray dipper `WD J0738-2025`), all requiring multi-month dust streams (≥ 10¹⁸ g).
- **Key links:** [Draft PDF](./gaia-dr4-wd-planetary-debris/paper/rnaas_note.pdf) · [Main Figure](./gaia-dr4-wd-planetary-debris/figures/rnaas_figure1.png) · [Pipeline Code](./gaia-dr4-wd-planetary-debris/scripts/) · [Project README](./gaia-dr4-wd-planetary-debris/README.md)

### 4. A High-Latitude Star with Recurrent Deep Dimming ([`gaia-dr4-dusty-dimming-star/`](./gaia-dr4-dusty-dimming-star/))
- **Goal:** Find stars that fade by several magnitudes in all three *Gaia* bands (like Boyajian's star, VVV-WIT-08, or ASASSN-21qj), then check other surveys to rule out artifacts.
- **Pipeline:** All-sky `gaiadr4.vari_summary` search (> 65% drop in G, BP and RP, coherent between BP and RP). The results are then checked against SIMBAD, ZTF and NEOWISE, including a same-field control-star test for the infrared trend.
- **Output:** `Gaia DR4 6847340813826419200` (d ≈ 4 kpc, 2 kpc below the plane): 3.4 mag dust-reddened fades in *Gaia*, a second 1.4–2.3 mag event in ZTF 2022, and a steady 0.21 mag W2 brightening with flat W1. Two weaker candidates are listed.
- **Key links:** [Draft PDF](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.pdf) · [Main Figure](./gaia-dr4-dusty-dimming-star/figures/rnaas_figure1.png) · [Project README](./gaia-dr4-dusty-dimming-star/README.md)

---

## Layout & Reproducibility

Every project directory follows the same pattern:
- `paper/` — AASTeX 6.3.1 source (`rnaas_note.tex`) and compiled `rnaas_note.pdf`
- `figures/` — publication-ready PNG/PDF plots
- `catalogs/` or `data/` — vetted CSVs and summary JSON posteriors
- `src/` or numbered `01_...py`–`05_...py` scripts — end-to-end query, vetting, modeling, and figure generation

See each project's own `README.md` for exact dependencies and run commands.

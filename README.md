# Astronomy

> **Status:** Exploratory, unreviewed analyses and reproducible pipelines built on public *Euclid* DR1, *Gaia* DR4, ZTF, WISE/NEOWISE, X-ray, and radio survey data. Nothing here has been peer-reviewed or submitted to a journal.

## Results

| Project | Paper | Figure | Catalog / Data | Code | Summary |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **[euclid-dr1-nir-obscured-agn](./euclid-dr1-nir-obscured-agn/)** | [PDF](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.pdf) · [TeX](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.tex) | [PNG](./euclid-dr1-nir-obscured-agn/figures/rnaas_figure1.png) | [33 Vetted AGNs](./euclid-dr1-nir-obscured-agn/data/euclid_dr1_vetted_agn.csv) | [`scripts/`](./euclid-dr1-nir-obscured-agn/scripts/) | 33 red-grism-vetted `spe_qso_prob ≤ 0.003` AGNs from 24,095 *Euclid* DR1 `[S III] + Paβ` galaxies via deblended `He I* λ10833` and `[Fe II] λ12570` (27/33 corroborated by external AGN catalogs including PKS 0349−473; 6 newly identified; 0/11 Type 2 vs. 9/11 Type 1.8/1.9 X-ray split, `p = 2.2 × 10⁻⁴`). |
| **[gaia-dr4-dark-companions](./gaia-dr4-dark-companions/)** | [PDF](./gaia-dr4-dark-companions/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-dark-companions/paper/rnaas_note.tex) | [PNG](./gaia-dr4-dark-companions/figures/rnaas_figure1.png) | [Vetted candidates](./gaia-dr4-dark-companions/catalogs/gaia_dr4_vetted_candidates.csv) | [`src/`](./gaia-dr4-dark-companions/src/) | 108 Tier-1 dark-companion candidates from 9,227 *Gaia* DR4 astrometric orbits (blindly recovers 12 DPAC black holes and 5 known neutron-star binaries; 91 uncatalogued candidates). |
| **[gaia-dr4-dusty-dimming-star](./gaia-dr4-dusty-dimming-star/)** | [PDF](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.tex) | [PNG](./gaia-dr4-dusty-dimming-star/figures/rnaas_figure1.png) | [Candidates](./gaia-dr4-dusty-dimming-star/data/three_obscuration_stars_gaia_dr4.csv) | [`scripts/`](./gaia-dr4-dusty-dimming-star/scripts/) | Uncatalogued high-latitude star `Gaia DR4 6847340813826419200` (b = −30°, d ≈ 4.3 kpc) with 3.4 mag dust-reddened *Gaia* fades, a 1.4–2.3 mag ZTF event in 2022, and a 0.21 mag NEOWISE W2 brightening (5.9σ vs. field stars). |

---

### 1. Obscured and Intermediate-Type AGNs Missed by *Euclid* DR1 Classification ([`euclid-dr1-nir-obscured-agn/`](./euclid-dr1-nir-obscured-agn/))
- **Result:** Truncation-free *Euclid* DR1 Deep + Wide census of 24,095 `[S III] λ9533 + Paβ` galaxies (`0.255 ≤ z ≤ 0.450`) establishes a 15,257-galaxy matched narrow-line baseline (99th-percentile `He I* λ10833 / Paβ = 2.87`; `2.38` for the `N = 8,106` `Paβ ≥ 8` subset). Red-grism vetting and simultaneous `He I* + Paγ` and `[Fe II] + Paβ` deblending of all 59 outliers yields **33 clean `spe_qso_prob ≤ 0.003` galaxies**.
- **Validation & physics:** **27 / 33 (82%)** are independently corroborated in external AGN catalogs (23 Assef+2018 WISE AGN, 17 *Gaia* DR3 QSO, 4 SIMBAD including **PKS 0349−473**, 1 NED QSO), while **30 / 33** lack prior SIMBAD/NED redshifts and **6 / 33** have no prior AGN classification (5 sitting below `W1 − W2 = 0.80`). Deblending separates **14 X-ray-silent narrow-line Type 2 hosts** (`0 / 11` in eRASS1-DE; median `[Fe II] / Paβ = 0.69` vs. `0.38` in 27 random controls, `p = 6.9 × 10⁻⁴`) from **14 broad-line Type 1.8/1.9 AGNs** (`9 / 11` in eRASS1-DE, Fisher `p = 2.2 × 10⁻⁴`; median `[Fe II] / Paβ = 0.15`).
- **Links:** [Paper PDF](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.pdf) · [Figure 1](./euclid-dr1-nir-obscured-agn/figures/rnaas_figure1.png) · [Candidate Catalog](./euclid-dr1-nir-obscured-agn/data/euclid_dr1_vetted_agn.csv) · [Project README](./euclid-dr1-nir-obscured-agn/README.md)

### 2. Sub-6 M☉ Dark Companions in *Gaia* DR4 ([`gaia-dr4-dark-companions/`](./gaia-dr4-dark-companions/))
- **Result:** End-to-end search of 9,227 high-mass-function *Gaia* DR4 `Orbital` and `AstroSpectroSB1` orbits yields 1,170 systems passing mass, quality, luminous-companion, and sky-isolation cuts (1,029 evolved hosts) and **108 Tier-1 systems** (main-sequence or white-dwarf host, full orbit coverage, inner main-sequence twin excluded).
- **Validation & highlights:** Tier 1 blindly recovers **12 DPAC DR4 black holes** and **5 El-Badry et al. (2024) neutron-star binaries**, leaving **91 uncatalogued candidates** (median M₂ = 1.68 M☉; one system above M₂,₁₆% = 2.15 M☉). Highlights include epoch-RV-supported `6129796948571405824` (ΔBIC = 18) and white-dwarf host `WDJ1039+1739` (M₂ = 1.58 M☉).
- **Links:** [Paper PDF](./gaia-dr4-dark-companions/paper/rnaas_note.pdf) · [Figure 1](./gaia-dr4-dark-companions/figures/rnaas_figure1.png) · [Candidate Catalog](./gaia-dr4-dark-companions/catalogs/gaia_dr4_vetted_candidates.csv) · [Project README](./gaia-dr4-dark-companions/README.md)

### 3. A High-Latitude Star with Recurrent Deep Dimming ([`gaia-dr4-dusty-dimming-star/`](./gaia-dr4-dusty-dimming-star/))
- **Result:** All-sky `gaiadr4.vari_summary` search (>65% coherent drops in G, BP, and RP) identifies **`Gaia DR4 6847340813826419200`** (d ≈ 4.3 kpc, ~2 kpc below the Galactic plane): 3.36 / 3.18 / 1.73 mag fades in *Gaia* (G / BP / RP), an independent 1.4–2.3 mag event in ZTF (Aug–Sep 2022), and a steady 0.21 mag NEOWISE W2 brightening over 2014–2024 with flat W1 (5.9σ relative to 12 same-field control stars). Two lower-confidence candidates are also cataloged.
- **Links:** [Paper PDF](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.pdf) · [Figure 1](./gaia-dr4-dusty-dimming-star/figures/rnaas_figure1.png) · [Candidate Catalog](./gaia-dr4-dusty-dimming-star/data/three_obscuration_stars_gaia_dr4.csv) · [Project README](./gaia-dr4-dusty-dimming-star/README.md)

---

## Repository Structure

Each project folder is self-contained:
- `paper/` — AASTeX 6.3.1 source (`rnaas_note.tex`) and compiled `rnaas_note.pdf`
- `figures/` — publication figures (`rnaas_figure1.png` and `rnaas_figure1.pdf`)
- `catalogs/` or `data/` — vetted CSV catalogs, spectra/light curves, and model summaries
- `src/` or `scripts/` — end-to-end query, vetting, modeling, and figure scripts

See each project's `README.md` for dependencies and run instructions.

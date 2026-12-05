# Astronomy

> **Status:** Exploratory, unreviewed analyses and reproducible pipelines built on public *Euclid* DR1, *Gaia* DR4, ZTF, WISE/NEOWISE, X-ray, and radio survey data. Nothing here has been peer-reviewed or submitted to a journal.

## Results

| Project | Paper | Figure | Catalog / Data | Code | Summary |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **[euclid-dr1-nir-obscured-agn](./euclid-dr1-nir-obscured-agn/)** | [PDF](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.pdf) · [TeX](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.tex) | [PNG](./euclid-dr1-nir-obscured-agn/figures/rnaas_figure1.png) | [27 Vetted AGNs](./euclid-dr1-nir-obscured-agn/data/euclid_dr1_27_strictly_vetted.csv) | [`scripts/`](./euclid-dr1-nir-obscured-agn/scripts/) | 27 strictly vetted obscured AGNs and radiative-shocked hosts (`spe_qso_prob < 0.10`) from 24,095 *Euclid* DR1 `[S III] + Paβ` galaxies via `He I* λ10833` and uncataloged `[Fe II] λ12570` (up to 17.5σ; 4 known benchmarks including PKS 0349−473 + 23 uncatalogued discoveries). |
| **[gaia-dr4-dark-companions](./gaia-dr4-dark-companions/)** | [PDF](./gaia-dr4-dark-companions/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-dark-companions/paper/rnaas_note.tex) | [PNG](./gaia-dr4-dark-companions/figures/rnaas_figure1.png) | [Vetted candidates](./gaia-dr4-dark-companions/catalogs/gaia_dr4_vetted_candidates.csv) | [`src/`](./gaia-dr4-dark-companions/src/) | 108 Tier-1 dark-companion candidates from 9,227 *Gaia* DR4 astrometric orbits (blindly recovers 12 DPAC black holes and 5 known neutron-star binaries; 91 uncatalogued candidates). |
| **[gaia-dr4-dusty-dimming-star](./gaia-dr4-dusty-dimming-star/)** | [PDF](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.tex) | [PNG](./gaia-dr4-dusty-dimming-star/figures/rnaas_figure1.png) | [Candidates](./gaia-dr4-dusty-dimming-star/data/three_obscuration_stars_gaia_dr4.csv) | [`scripts/`](./gaia-dr4-dusty-dimming-star/scripts/) | Uncatalogued high-latitude star `Gaia DR4 6847340813826419200` (b = −30°, d ≈ 4.3 kpc) with 3.4 mag dust-reddened *Gaia* fades, a 1.4–2.3 mag ZTF event in 2022, and a 0.21 mag NEOWISE W2 brightening (5.9σ vs. field stars). |

---

### 1. X-Ray-Silent Obscured AGNs and Radiative Shocks in *Euclid* DR1 ([`euclid-dr1-nir-obscured-agn/`](./euclid-dr1-nir-obscured-agn/))
- **Result:** Truncation-free *Euclid* DR1 Deep + Wide census of 24,095 `[S III] λ9533 + Paβ` galaxies (`0.255 ≤ z ≤ 0.450`) establishes an 8,106-galaxy unbiased narrow-line baseline (99th-percentile `He I* λ10833 / Paβ = 2.38`) and isolates **27 strictly vetted `spe_qso_prob < 0.10` systems** from raw NISP 1D FITS pixels, 14 with `>5σ` uncataloged `[Fe II] λ12570` emission (up to 17.5σ).
- **Validation & physics:** Blindly recovers 4 known AGNs/radio galaxies assigned `spe_qso_prob = 0.000` (including **PKS 0349−473**) alongside **23 uncatalogued discoveries**. While 23/27 satisfy `W1 − W2 ≥ 0.80` mag, 0/10 `[Fe II]`-strong (`≥4.5σ`) hosts in eRASS1-DE are X-ray detected vs. 5/11 low-`[Fe II]` Type 1.8/1.9 hosts (`p = 0.035`), whereas 7/14 `>5σ` `[Fe II]` hosts are radio-detected vs. 0/13 `<5σ` hosts (`p = 0.0058`).
- **Links:** [Paper PDF](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.pdf) · [Figure 1](./euclid-dr1-nir-obscured-agn/figures/rnaas_figure1.png) · [Candidate Catalog](./euclid-dr1-nir-obscured-agn/data/euclid_dr1_27_strictly_vetted.csv) · [Project README](./euclid-dr1-nir-obscured-agn/README.md)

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

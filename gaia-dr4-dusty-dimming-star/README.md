# A Distant High-Latitude Star with Recurrent Deep Dimming and a Decade-Long 4.6 µm Brightening in *Gaia* DR4

> **Status:** Exploratory, unreviewed analysis — not submitted or peer-reviewed.

**Author:** BroadbandBug · **Data:** ESA *Gaia* DR4 (`gaiadr4.gaia_source`, `gaiadr4.vari_summary`) × ZTF (SNAD mirror) × NEOWISE-R × AllWISE × 2MASS × SIMBAD

**Key outputs:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Candidate Catalog (CSV)](./data/three_obscuration_stars_gaia_dr4.csv) · [NEOWISE Control Test (CSV)](./data/neowise_control_stars.csv)

## Results

**`Gaia DR4 6847340813826419200`** (G = 16.3, BP−RP = 1.20, b = −30°, d ≈ 4.3 kpc) has no SIMBAD entry. It shows:

1. **Gaia DR4 (2014–2020):** a flat baseline (G interquartile range 0.011 mag), but its faintest points are **3.36 / 3.18 / 1.73 mag** below median in G / BP / RP. That is a 95.5% flux drop in G, reddened like interstellar dust (BP/RP depth ratio 1.8, compared with ~1.7 for interstellar dust).
2. **ZTF (Aug–Sep 2022):** an independent second event, with the star **1.4–2.3 mag fainter** in r than its *Gaia*-predicted brightness and changing by ~0.9 mag within a month.
3. **NEOWISE (2014–2024):** W1 is flat (−3 ± 3 mmag/yr), while **W2 brightened 0.21 mag** (−36 ± 5 mmag/yr), placing it 5.9σ away from 12 same-field control stars and arguing against a survey drift.

AllWISE/2MASS show no infrared excess in 2010. The star is likely an old subgiant ~2 kpc below the Galactic plane, so a primordial disk is unlikely. Taken together, the data point to episodic obscuration by second-generation circumstellar dust, possibly with growing warm-dust emission (ASASSN-21qj is a qualitative comparison).

**Caveats:** The *Gaia* depths are single extrema of unknown multiplicity because DR4 epoch photometry could not be retrieved. ZTF covers only 33 days. The parallax is measured at 5σ.

Two lower-confidence candidates are also listed:

- **`5974113725632645504`:** sits in a crowded Galactic-plane field and has no ZTF coverage.
- **`4296045268408315264`:** dimmed by a gray 1.2 mag in *Gaia* but stayed flat across ZTF 2018–2025, so an instrumental cause cannot be ruled out.

![Figure 1](./figures/rnaas_figure1.png)

## Selection

All-sky `gaiadr4.vari_summary` search: median G ≤ 17.5; faintest G, BP, and RP each > 1.14 mag (>65% flux drop) below median; `pearson_mag_bp_rp` > 0.85. Thirteen sources passed. Discarded:

- known variables, including a UX Ori star and a VY Scl cataclysmic variable;
- a 59.35 d eclipsing binary identified in ZTF;
- a G-only focal-plane artifact.

## Layout & Reproduction

```text
gaia-dr4-dusty-dimming-star/
├── data/
│   ├── three_obscuration_stars_gaia_dr4.csv   # Gaia DR4 astrometry + vari_summary + neighbours + SIMBAD
│   ├── ztf_6847340813826419200.csv            # ZTF r, 2022 event
│   ├── ztf_4296045268408315264.csv            # ZTF g/r/i, 2018-2025 (flat)
│   ├── neowise_6847340813826419200_qual.csv   # NEOWISE-R single exposures
│   └── neowise_control_stars.csv              # 12 same-field control stars
├── figures/rnaas_figure1.{pdf,png}
├── paper/rnaas_note.{tex,pdf}
└── scripts/
    ├── 01_gather_gaia_ztf.py      # Gaia + SIMBAD + ZTF queries
    ├── 02_neowise_controls.py     # NEOWISE light curve + control-star test
    └── 03_make_figure.py          # Figure + every number quoted in the note (offline, from data/)
```

```bash
pip install -r requirements.txt
python scripts/03_make_figure.py   # offline
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

Code: MIT. Catalogs, figures, and text: CC-BY-4.0. Uses ESA *Gaia* DR4, ZTF (SNAD mirror), NEOWISE-R, AllWISE, 2MASS, and SIMBAD.

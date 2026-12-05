# Sub-6 M☉ Dark-Companion Candidates in *Gaia* DR4 Astrometric Orbits

> **Status:** Exploratory, unreviewed analysis — not submitted or peer-reviewed.

**Author:** BroadbandBug · **Data:** ESA *Gaia* DR4 (`nss_two_body_orbit`, `all_source_astrometry`, `all_source_photometry`, `gaia_source`, `all_source_rvs`, `nss_masses`, `dr3_neighbourhood`, `bh_two_body_orbit`)

**Key outputs:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Candidate Catalog (CSV)](./catalogs/gaia_dr4_vetted_candidates.csv) · [Epoch RV Verification (CSV)](./catalogs/epoch_rv_verification.csv)

## Results

- **Search:** 9,227 *Gaia* DR4 `Orbital` and `AstroSpectroSB1` orbits with astrometric mass function ≥ 0.45 M☉ were searched using empirically verified correlation-matrix ordering, parallax zero-point corrections, continuous Pecaut & Mamajek host masses, and a self-consistent photocentre test for luminous single and twin companions.
- **Vetted catalog:** **1,170** systems pass the mass, astrometric quality, single-luminous-companion, and 5″ sky-isolation cuts (including **1,029 evolved hosts**, whose masses carry larger systematic uncertainty, and 55 partial orbits with P > 2,010 d).
- **Tier 1 (108 systems):** Main-sequence or white-dwarf host, dereddened photometry, full orbit coverage, and inner main-sequence twin excluded. As blind validation, Tier 1 recovers **12 DPAC DR4 black holes** and **5 El-Badry et al. (2024) neutron-star binaries**, leaving **91 uncatalogued candidates** (median M₂,₅₀% = 1.68 M☉; one system, `5221921779370136192`, has M₂,₁₆% = 2.23 M☉).
- **Notable targets:**
  - **`6129796948571405824`** (Tier 1, P = 1,958 d, e = 0.77, M₂,₁₆% = 1.49 M☉): 33 *Gaia* epoch RVs locked to the astrometric ephemeris give |K₁| = 16.5 ± 3.6 km/s vs. 19.3 km/s predicted (ΔBIC = 18 after χ²_ν = 2.4 scaling).
  - **`WDJ1039+1739`** (`3985781052856829440`, Tier 1 white-dwarf host, P = 719 d): 10-band Montreal DA SED fit + parallax-coupled He-core WD mass yields M₂ = 1.58 (+0.20/−0.17) M☉ (P(>1.38 M☉) = 0.89), or 2.39 M☉ for an inner double white dwarf.
- **Caveats:** Inner compact binaries (WD+WD, NS+WD) are not excluded by astrometry alone, and only a small subset of candidates have *Gaia* epoch RVs. Spectroscopic RV follow-up is required to confirm any individual system.

![Figure 1](./figures/rnaas_figure1.png)

## Pipeline (`src/`)

| Script | What it does |
| :--- | :--- |
| `verify_correlation_order.py` | Empirically verifies the `correlations` vector parameter order (ω–T₀, ω–Ω, and a₀–P degeneracies) |
| `orbit_physics.py` | Verified correlation layout, correlated (ϖ, P, a₀) mass Monte Carlo, Pecaut & Mamajek G-band relation, photocentre-consistent luminous-companion test, `transit_id` → TCB |
| `step1_mine_gaiadr4.py` | Raw archive query (orbit table, then batched uploads for astrometry, photometry, RVS, masses, DR3 counterparts) → `data/step1_orbits.parquet` (gitignored) |
| `step2_vet_and_filter.py` | Masses, strict quality cuts (missing values fail), luminous-companion exclusion, 5″/30″ isolation, tiers → `catalogs/gaia_dr4_vetted_candidates.csv`, `catalogs/step2_funnel.json` |
| `step2b_literature_flags.py` | Flags DR3 NSS solutions, El-Badry et al. (2024) neutron stars, and DPAC black holes |
| `step3_verify_raw_epochs.py` | Ephemeris-locked RV fits with χ²-scaled ΔBIC, short-timescale RV-jump checks, WDJ1039 transit times → `catalogs/epoch_rv_verification.csv` |
| `step4_multiwavelength_and_wd_fit.py` | WDJ1039+1739 10-band Montreal DA SED fit and parallax-coupled He-WD mass model (offline) |
| `step5_reproduce_rnaas_figure.py` | Builds `figures/rnaas_figure1.pdf` and `figures/rnaas_figure1.png` (offline) |

```bash
pip install -r requirements.txt
# Offline reproduction of epoch checks, WD SED model, figure, and PDF:
python src/step3_verify_raw_epochs.py
python src/step4_multiwavelength_and_wd_fit.py
python src/step5_reproduce_rnaas_figure.py
python ../tools/rnaas_check_and_compile.py paper
```

To rebuild the catalog from scratch via ESA *Gaia* DR4 TAP, run `step1_mine_gaiadr4.py`, `step2_vet_and_filter.py`, and `step2b_literature_flags.py` first.

## License & Attribution

Code: MIT. Catalogs, figures, and text: CC-BY-4.0. Uses ESA *Gaia* DR4 (DPAC) and the Montreal White Dwarf cooling models (Bédard et al. 2020).

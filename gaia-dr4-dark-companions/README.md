# Sub-6 M☉ Dark-Companion Candidates in Gaia DR4 Astrometric Orbits (corrected search)

> **Status:** Exploratory, unreviewed analysis, not submitted or peer-reviewed. The first draft (Dec 4, 2026) listed 86 "vetted" neutron-star and mass-gap candidates. An external red-team audit found that it read the Gaia orbital correlation vector in the wrong parameter order, overstated its epoch-RV coverage, and ran vetting code that was never wired up. This version fixes those problems and reruns the search end to end. See [AUDIT_REMEDIATION.md](./AUDIT_REMEDIATION.md).

**Author:** BroadbandBug · **Data:** ESA Gaia DR4 (`nss_two_body_orbit`, `all_source_astrometry`, `all_source_photometry`, `gaia_source`, `all_source_rvs`, `nss_masses`, `dr3_neighbourhood`, `bh_two_body_orbit`)

## Bottom line

- **Search:** 9,227 DR4 `Orbital`/`AstroSpectroSB1` orbits with astrometric mass function ≥ 0.45 M☉ were searched. **1,170** pass the mass, quality, luminous-companion and isolation cuts, but **1,029 of them have evolved hosts**, whose masses are unreliable.
- **Tier 1:** 108 systems with a main-sequence or white-dwarf host, a fully covered orbit, and an inner MS+MS twin pair excluded. As blind checks, it includes **12 DPAC DR4 black holes** and **5 El-Badry et al. (2024) neutron-star binaries**. That leaves **91** uncatalogued candidates; only **one** has M₂,16% > 2.15 M☉.
- **Draft's 86:** 50 now fall below M₂,16% = 1.38 M☉, 35 survive (31 in Tier 1), and none of the six "mass-gap" systems stays above 2.15 M☉.
- **Status:** all candidates are photometric/astrometric candidates. Inner white-dwarf pairs are not excluded, and only a handful have usable epoch RVs.

![Figure 1](./paper/rnaas_figure1.png)

## Pipeline (`src/`)

| Script | What it does |
|---|---|
| `verify_correlation_order.py` | Empirically identifies the `correlations` parameter order (ω–T₀, ω–Ω and a₀–P degeneracies) |
| `orbit_physics.py` | Verified correlation layout, correlated (ϖ, P, a₀) mass Monte Carlo, Pecaut & Mamajek G-band relation, photocentre-consistent luminous-companion test, transit_id → TCB |
| `step1_mine_gaiadr4.py` | Raw archive mining (orbit table, then batched uploads for astrometry, photometry, RVS, masses, DR3 counterparts) |
| `step2_vet_and_filter.py` | Masses, quality cuts with no fills, luminous-companion exclusion, 5″/30″ isolation, tiers → `catalogs/gaia_dr4_vetted_candidates.csv`, `catalogs/step2_funnel.json` |
| `step2b_literature_flags.py` | Flags DR3 NSS solutions, El-Badry+2024 neutron stars and DPAC black holes |
| `step3_verify_raw_epochs.py` | Ephemeris-locked RV fits with χ²-scaled ΔBIC, RV-jump checks, fixed transit times → `catalogs/epoch_rv_verification.csv` |
| `step3b_tess_audit.py` | TESS product and contamination audit for 6902164937487256192 |
| `step4_multiwavelength_and_wd_fit.py` | WDJ1039+1739 Montreal SED fit and He-WD mass coupled to parallax |
| `step5_reproduce_rnaas_figure.py` | `paper/rnaas_figure1.pdf/png` |

Run in order from this folder (`python src/step1_mine_gaiadr4.py`, …), then `python ../tools/rnaas_check_and_compile.py paper`.

`catalogs/draft_v1_86_candidates.csv` and `catalogs/draft_v1_tess_clean_stats.json` are kept only as a record of the retracted first draft.

## License & Attribution

Code: MIT. Catalogs, figures and text: CC-BY-4.0. Uses ESA Gaia DR4 (DPAC) and the Montreal White Dwarf cooling models (Bédard et al. 2020).

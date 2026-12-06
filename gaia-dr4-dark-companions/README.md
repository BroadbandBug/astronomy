# Dark-Companion Candidates in *Gaia* DR4 Astrometric Orbits

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis built on public ESA *Gaia* Data Release 4 (DR4), SDSS, CatWISE2020, and the Montreal White Dwarf cooling models. This note has not been submitted to or peer-reviewed by any journal.

**Surveys:** ESA *Gaia* DR3 & DR4 (`nss_two_body_orbit`, `all_source_astrometry`, `all_source_photometry`, `gaia_source`, `all_source_rvs`, `nss_masses`, `dr3_neighbourhood`, `bh_two_body_orbit`) × SDSS × CatWISE2020

**Key artifacts:** [Paper PDF](./paper/rnaas_note.pdf) · [Paper TeX](./paper/rnaas_note.tex) · [Figure 1 (PNG)](./figures/rnaas_figure1.png) · [Figure 1 (PDF)](./figures/rnaas_figure1.pdf) · [Explainer Video (MP4)](./video/explainer.mp4) · [Candidate Catalog (CSV)](./data/gaia_dr4_vetted_candidates.csv) · [Epoch RV Verification (CSV)](./data/epoch_rv_verification.csv) · [Selection Funnel (JSON)](./data/step2_funnel.json)

## Overview

We search all 9,227 *Gaia* DR4 `Orbital` and `AstroSpectroSB1` astrometric orbits with astrometric mass function $f(M) \ge 0.45\,M_\odot$ for dark compact companions. Using empirically verified correlation-vector parameter ordering, DR4 parallax zero-point corrections (`tentative_parallax_bias`), continuous Pecaut & Mamajek host masses, a self-consistent photocentre dilution test for single and equal-mass twin main-sequence companions (Shahaf et al. 2019), and $5''$ sky-isolation cuts, we construct a tiered candidate sample and test notable targets with raw *Gaia* epoch radial velocities and multiwavelength spectral energy distributions.

## Key Findings

- **Vetted catalog (`1,170` systems):** Passing all mass ($M_{2,16\%} \ge 1.38\,M_\odot$, $M_{2,50\%} \ge 1.48\,M_\odot$), astrometric/photometric quality, single-luminous-companion, and $5''$ isolation ($\Delta G \ge 4\,\mathrm{mag}$) cuts retains **1,170** systems, including **1,029 evolved hosts** with uncertain masses, 55 partial orbits ($P > 2{,}010\,\mathrm{d}$), and 5 subluminous hot-subdwarf/stripped-star candidates ($>1.4\,\mathrm{mag}$ below the main sequence, where a 1D $M_G$ relation overestimates $M_1$).
- **Tier 1 (`103` systems):** Main-sequence or white-dwarf hosts inside the dereddened CMD band with full orbit coverage and excluded inner main-sequence twins. As blind validation, Tier 1 recovers **12 DPAC DR4 black holes** (`gaiadr4.bh_two_body_orbit`; 13 across both tiers) and **5 El-Badry et al. (2024) neutron-star binaries**, leaving **86 uncatalogued candidates** (median $M_{2,50\%} = 1.67\,M_\odot$, maximum $M_{2,16\%} = 2.04\,M_\odot$; none securely above $2.15\,M_\odot$).
- **Epoch-RV and SED vetting case studies:**
  - **`6129796948571405824`** (Tier 1, $P = 1{,}958\,\mathrm{d}$, $e = 0.77$, $M_{2,16\%} = 1.49\,M_\odot$): 33 *Gaia* epoch RVs show ephemeris-locked modulation matching the astrometric amplitude ($\lvert K_1\rvert = 16.5 \pm 3.6\,\mathrm{km\,s^{-1}}$ vs. $19.3\,\mathrm{km\,s^{-1}}$ predicted, $\Delta\mathrm{BIC} = 18$ after $\chi^2_\nu = 2.4$ rescaling), **but** consecutive transits $1.8\,\mathrm{hr}$ apart jump by $53.7\,\mathrm{km\,s^{-1}}$ ($3.8\sigma$), pointing to a probable short-period inner binary (hierarchical triple) rather than confirming a single compact remnant.
  - **`WDJ1039+1739`** (`3985781052856829440`, Tier 1 white-dwarf host, $P = 719\,\mathrm{d}$): 10-band Montreal DA SED fit ($T_{\mathrm{eff}} = 6{,}293 \pm 60\,\mathrm{K}$) + parallax-coupled He-core WD mass gives $M_2 = 1.58^{+0.20}_{-0.17}\,M_\odot$ ($P(M_2 > 1.38\,M_\odot) = 0.89$), or $2.39\,M_\odot$ if the visible component is an inner double white dwarf (see also concurrent independent analysis of `SDSS J103912.92+173913.4`, Zenodo `10.5281/zenodo.24807017`).
- **Caveats:** Inner compact binaries (WD+WD, NS+WD) and hierarchical triples are not excluded by astrometry alone, and only a small subset of candidates currently have *Gaia* epoch RVs. Spectroscopic RV follow-up is required to confirm any individual system.

## Summary Figure

![Figure 1](./figures/rnaas_figure1.png)

## Explainer Video

[![Watch the 1:26 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:26)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project dark_companions`.*

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — 3-page RNAAS-formatted exploratory note
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`video/explainer.mp4`](./video/explainer.mp4) · [`video/poster.png`](./video/poster.png) — 1080p silent motion-graphics explainer (1:26) and README preview frame
- [`data/gaia_dr4_vetted_candidates.csv`](./data/gaia_dr4_vetted_candidates.csv) — 1,170 vetted dark-companion candidates with Tier 1/2 flags and literature cross-matches
- [`data/dpac_gaia_dr4_bh26_benchmark.csv`](./data/dpac_gaia_dr4_bh26_benchmark.csv) — 26 DPAC DR4 black-hole benchmark systems
- [`data/epoch_rv_verification.csv`](./data/epoch_rv_verification.csv) — ephemeris-locked RV fits and $<1\,\mathrm{d}$ jump checks
- [`data/raw_epoch_rvs.csv`](./data/raw_epoch_rvs.csv) — 100 raw *Gaia* DR4 epoch RVs across 8 systems
- [`data/step2_funnel.json`](./data/step2_funnel.json) — selection counts at every pipeline stage
- [`data/wdj1039_nss_orbit.json`](./data/wdj1039_nss_orbit.json), [`data/wdj1039_nss_transits.csv`](./data/wdj1039_nss_transits.csv), [`data/wd_sdss_photo.json`](./data/wd_sdss_photo.json), [`data/wd1_sed_mass_model.json`](./data/wd1_sed_mass_model.json), [`data/Montreal_Table_DA.txt`](./data/Montreal_Table_DA.txt) — `WDJ1039+1739` orbit, transits, 10-band photometry, SED mass model, and Montreal cooling grid
- [`data/literature_elbadry2024_dr3_ids.json`](./data/literature_elbadry2024_dr3_ids.json) — DR3 identifiers from El-Badry et al. (2024)
- [`scripts/orbit_physics.py`](./scripts/orbit_physics.py) — verified correlation layout, correlated $(\varpi, P, a_0)$ Monte Carlo solver, Pecaut & Mamajek relation, photocentre test, and `transit_id` → TCB conversion
- [`scripts/00_verify_correlation_order.py`](./scripts/00_verify_correlation_order.py) — empirical verification of DR4 `correlations` vector indexing
- [`scripts/01_mine_gaiadr4.py`](./scripts/01_mine_gaiadr4.py) — ESA *Gaia* DR4 TAP orbit query and batched metadata joins → `data/step1_orbits.parquet` (gitignored)
- [`scripts/02_vet_and_filter.py`](./scripts/02_vet_and_filter.py) — Monte Carlo masses, quality cuts, luminous-companion exclusion, $5''$/$30''$ isolation, and tier assignment
- [`scripts/02b_literature_flags.py`](./scripts/02b_literature_flags.py) — flags DR3 NSS, El-Badry et al. (2024), and DPAC BH matches
- [`scripts/03_verify_raw_epochs.py`](./scripts/03_verify_raw_epochs.py) — ephemeris-locked RV fits and short-timescale RV-jump vetting (offline)
- [`scripts/04_multiwavelength_and_wd_fit.py`](./scripts/04_multiwavelength_and_wd_fit.py) — `WDJ1039+1739` 10-band Montreal DA SED fit and parallax-coupled He-WD mass model (offline)
- [`scripts/05_reproduce_rnaas_figure.py`](./scripts/05_reproduce_rnaas_figure.py) — regenerates `figures/rnaas_figure1.{pdf,png}` (offline)

## Reproduction

```bash
pip install -r requirements.txt

# 1. Optional: rebuild catalog from scratch via ESA Gaia DR4 TAP
python scripts/00_verify_correlation_order.py
python scripts/01_mine_gaiadr4.py
python scripts/02_vet_and_filter.py
python scripts/02b_literature_flags.py

# 2. Offline reproduction of epoch checks, WD SED model, and summary figure
python scripts/03_verify_raw_epochs.py
python scripts/04_multiwavelength_and_wd_fit.py
python scripts/05_reproduce_rnaas_figure.py

# 3. Optional: check RNAAS limits and recompile manuscript PDF
python ../tools/rnaas_check_and_compile.py paper
```

## License & Attribution

MIT License for original code; CC-BY-4.0 for original derived catalogs, manuscripts, figures, and explainer media. See [`LICENSE`](./LICENSE) and [`../LICENSE-DATA`](../LICENSE-DATA).

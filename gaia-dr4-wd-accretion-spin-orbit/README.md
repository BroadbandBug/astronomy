# Spin–Orbit Alignment in Wide Gaia DR4 + GALEX White-Dwarf Binaries: Corrected Analysis (null result)

> **Status:** Exploratory, unreviewed analysis, not submitted or peer-reviewed. The first draft (Dec 4, 2026) claimed a 7σ white-dwarf-specific spin–orbit alignment. After an external red-team audit, that claim is **retracted**. See [AUDIT_REMEDIATION.md](./AUDIT_REMEDIATION.md).

**Author:** BroadbandBug · **Data:** ESA Gaia DR4 (`nss_two_body_orbit`, `all_source_rvs`, `all_source_astrometry`, `all_source_photometry`, `nss_masses`) × GALEX AIS (`external.galex_ais`) × Montreal DA cooling models (Bédard et al. 2020)

## Bottom line

- **Parent sample:** all 107,393 Gaia DR4 `Orbital`/`AstroSpectroSB1` binaries with P > 250 d and RVS `vbroad`. Of these, 33,499 pass the quality cuts and lie inside the GALEX footprint.
- **Selection:** 684 have a white-dwarf-like FUV excess. Another 182 are brighter in the FUV than the hottest DA model, so they are hot-subdwarf or hot-star candidates and are excluded. 165 are "pure" candidates: WD-like dynamical companion mass, single-star luminosity, cooling age ≥ 5 Myr, no SB2 flags.
- **Pure samples:** there is **no correlation** between orbital sin *i* and `vbroad` (hot hosts ρ = −0.01, N = 54; cool hosts ρ = −0.03, N = 65). The marginalised obliquity model has no preference over isotropy.
- **Where the old signal came from:** the draft's correlation is reproduced (ρ = +0.37) but comes from companions too light to be typical white dwarfs. Ordinary circular F binaries are aligned whether or not a WD is present (N = 3,060, ρ = +0.26), as already known (Marcussen et al. 2024).
- **Surviving observation:** pure FUV-excess hosts rotate faster than matched controls (median `vbroad` 46 vs 18 km/s). The cause is not yet determined.

![Figure 1](./paper/rnaas_figure1.png)

## Pipeline

| Step | Script | Output |
|---|---|---|
| 0 | `00_query_gaia_dr4_wide_binaries.py`: raw archive query in three batched stages | `data/gaia_dr4_wide_binaries_parent.csv` (not committed, ~44 MB) |
| 1 | `01_build_complete_54k_galex_dataset.py`: proper-motion-propagated, nearest-match GALEX crossmatch | `data/gaia_dr4_wide_binaries_galex_master.csv` (not committed) |
| 2 | `02_redteam_controls_and_wd_sed.py`: continuous FUV locus, WD fits without clamping, purity cuts, statistics with bootstrap CIs and matched controls | `catalog_fuv_confirmed_wd_ms_binaries.csv`, `data/redteam_summary_stats.json` |
| 3 | `03_gpu_fisher_obliquity_inference.py`: marginalised hierarchical obliquity model (NumPy) | `data/gpu_fisher_obliquity_posteriors.json` |
| 4 | `04_render_discovery_figures.py` | `paper/rnaas_figure1.pdf/png` |
| — | `../tools/rnaas_check_and_compile.py paper` | `paper/rnaas_note.pdf` |

The catalog CSV holds all 684 WD-like FUV-excess systems. The `is_pure_wd` column marks the 165 that pass every purity cut.

Requirements: Python 3.11+, `numpy`, `pandas`, `scipy`, `matplotlib`, `astropy`, `pyvo`.

## License & Attribution

Code: MIT. Catalogs, figures and text: CC-BY-4.0. Uses ESA Gaia DR4 (DPAC), NASA GALEX AIS, and the Montreal White Dwarf cooling models (Bédard et al. 2020, ApJ, 901, 93).

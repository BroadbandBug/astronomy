# Five White Dwarfs with Deep Dips in Gaia DR4 Summary Statistics: Candidates, Not Detections

> **Status:** Exploratory, unreviewed analysis, not submitted or peer-reviewed. The first draft (Dec 5, 2026) claimed five new white dwarfs undergoing multi-month planetary-debris obscurations, ZTF transits of WD J0551−1230, and ≥10¹⁸ g dust streams. After an external red-team audit, **those claims are withdrawn**; the five objects are kept as unconfirmed dipper candidates. See [AUDIT_REMEDIATION.md](./AUDIT_REMEDIATION.md).

**Author:** BroadbandBug · **Data:** ESA Gaia DR4 (`vari_summary`, `all_source_astrometry`, `all_source_photometry`, `commanded_scan_law`) × ZTF (IRSA; SNAD mirror as fallback) × unWISE

## Bottom line

- **Selection:** a `vari_summary` cut selects 32,385 blue, flat-baseline, downward-skewed dippers, 11 of which sit on the isolated white-dwarf locus. Two of the 11 are crowded, four are known debris white dwarfs, and **five are candidates**.
- **Completeness:** the selection is **not complete**. Known dipping WDs WD 1054−226 and SBSS 1232+563 fail it, and ZTF J0923+4236 passes only a looser version. WD J0738−2025 and WD J2239+6655 drop out when single thresholds move by 10%.
- **Gaia cadence:** reconstructed from the commanded scan law, 64–92% of each target's transits fall within 2 days of another. On those real time stamps, the low Abbe values rule out independent short eclipses. A **single CV-like low state reproduces four of the five**, so "multi-month dust" is not established.
- **WD J0551−1230's ZTF "transits":** these are shallow-exposure outliers (16 of 17 |σ| > 3 points in exposures with limitmag ≤ 20, p = 2×10⁻¹⁰). **Retracted.**
- **WD J0738−2025:** ZTF r has been **0.21 ± 0.04 mag fainter since 2023**. The earlier "2019 gray dip" is not detected. It is the best target for spectroscopy.
- **Other per-target findings:** WD J2239+6655 is flat over 1,360 ZTF epochs. Every BP/RP transit of WD J0646−7107 is flagged blended. unWISE excludes L5 companions for only 2 of the 5.

![Figure 1](./paper/rnaas_figure1.png)

## Pipeline (`scripts/`)

| Script | What it does | Outputs |
|---|---|---|
| `01_allsky_gaia_dr4_wd_debris_sweep.py` | Loose `vari_summary` query (65,961 rows) plus batched astrometry/photometry. Applies the nominal cuts (missing values fail) and a ±10% cut-sensitivity audit. | `data/wd_dipper_candidates_nominal.csv`, `data/cut_sensitivity.csv` |
| `02_vetting_ztf_and_gpu_debris_physics.py` | Archive quality flags; scan-law transit times; Abbe nulls on real times with the N/[2(N−1)] prefactor; ZTF check-star calibration with median baseline and depth cut; per-target unWISE limits; known-debris recovery test | `data/remediation_summary.json`, `data/scanlaw_times_*.csv`, `data/ztf_remediated_*.csv` |
| `03_make_figures.py` | Figure 1 | `paper/rnaas_figure1.pdf/png` |

Then run `python ../tools/rnaas_check_and_compile.py paper`.

`data/allsky_gaia_dr4_wd_debris_census.csv` and `data/five_new_wd_debris_discoveries.csv` carry object names and literature spectral types / XP parameters for the nine census objects. The unbacked `min_60d_dust_mass_g` column has been removed from both.

## License & Attribution

Code: MIT. Catalogs, figures and text: CC-BY-4.0. Uses ESA Gaia DR4, ZTF (via IRSA and the SNAD ZTF database), unWISE, and the Montreal White Dwarf cooling models (Bédard et al. 2020).

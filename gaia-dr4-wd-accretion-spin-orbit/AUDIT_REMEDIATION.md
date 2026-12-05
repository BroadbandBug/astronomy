# Red-team audit and remediation: `gaia-dr4-wd-accretion-spin-orbit`

> Exploratory, unreviewed analysis. This file lists each finding from the external red-team brief (2026-12-05), what we checked, what we changed, and what happened to each claim.

## Outcome

| Draft claim | Status | Why |
|---|---|---|
| 7.0σ spin–orbit alignment in 281 WD+F/A binaries (partial r = +0.399) | **Retracted** | On the complete parent sample, the trend comes from low-mass luminous companions. In the 54 pure hot candidates ρ = −0.01 [−0.29, +0.29]. |
| Mean obliquity ⟨ψ⟩ = 17° (ΔlnL = +19) | **Retracted** | The corrected, marginalised inference gives ln B = −0.3 against isotropy for the pure sample. |
| Kraft-break gyrochronological dichotomy | **Retracted** | There is no signal on either side of the break once contaminants are removed (hot −0.01, cool −0.03). |
| ~30–50% of circular wide F binaries are post-mass-transfer | **Retracted** | It assumed complete FUV detection and an age model that were never validated. GALEX completeness with distance was not modelled. |
| "Two-channel" primordial (12 km/s) vs. WD-accretion (54 km/s) decomposition | **Retracted** | The WD-free F+M control is no longer significant (ρ = +0.11, p = 0.23), and the WD channel shows no alignment. |
| `[Ce/Fe] = −0.10` chemical stealth | **Removed** | No script or data in the repository produced it. |
| FUV-excess hosts rotate faster than matched non-WD binaries | **Kept, downgraded** | Median v_broad is 46 vs 18 km/s (p = 2e−13). The cause is unresolved: WD spin-up, chromospheric FUV, or hot-star contamination. |
| Circular F binaries are aligned; eccentric ones are isotropic | **Kept (not new)** | Reproduced (ln B = +14 vs −0.9). It matches Marcussen et al. (2024), and no WD is required. |

## Item-by-item

| Brief item | Verified? | Action |
|---|---|---|
| Global 1, no `.fillna` on quality flags | Yes (`fillna` on IPD, E(B−V) and b) | Missing values now fail the cut (`02`). The new parent sample has no missing IPD/RUWE values. |
| Global 2, reproducibility | Yes. `01` read two scratch CSVs made by `TOP 25000` queries with no `ORDER BY` | New `00_query_gaia_dr4_wide_binaries.py` queries the full archive (107,393 systems vs 56,390 before). Every number in the note is printed by `02` or `03`. |
| Global 3, multiple testing | Yes | `02` counts its 15 correlation tests and reports the Bonferroni threshold (3.3e−3). |
| C1, MS+MS/SB2 contaminants drive the signal | **Confirmed.** Old catalogue: ρ = +0.79 / +0.42 / +0.135 / −0.18 across the m2_lower bands. New parent: +0.63 / +0.48 / +0.27 / +0.36 | Purity cuts added: 0.42 < m2_lower ≤ 1.2, m2_upper ≤ 1.4, ΔM_G0 > −0.6, no SB2 flags. The signal disappears. |
| C2, quantised template-Teff FUV calibration and sdB contamination | **Confirmed** (old catalogue: 50 with age < 5 Myr, 15 brighter than the 150 kK model; Spearman(age, vbroad) = −0.43) | Continuous cubic locus in (BP−RP)_0; 206/711 template-based selections fail it. 182 out-of-grid sources flagged. Age ≥ 5 Myr required. Spearman(age, vbroad) = −0.48 on the new sample is now reported. |
| C3, clamping in Montreal interpolation | Confirmed (`left=60000`, `left=1.0`) | `left=NaN`; out-of-grid flag. |
| C4, obliquity inference | Confirmed (κ ≤ 110, profile likelihood, Teff-agnostic, ad-hoc KDE, `.head(1500)` on a sorted table) | `03` rewritten: κ to 1e4, nuisance parameters (a, b, s, v0) marginalised, ln v_eq depends on Teff, deterministic quadrature likelihood, seeded random subsamples. Censoring of stars without vbroad is stated as a caveat, not modelled. |
| M1, chromospheric control unmatched | Confirmed | The "falsifies chromospheric FUV" claim is withdrawn. The matched comparison now keeps chromospheric FUV as a live explanation for the faster rotation. |
| M2, eccentric WD binaries show no alignment | Confirmed (draft ρ = +0.065, N = 57; now +0.135, p = 0.21, N = 88) | Reported. Consistent with there being no WD-specific alignment. |
| M3, cool sample contaminated by quantised 6000 K templates | Confirmed | Kraft-break groups now use continuous Teff from (BP−RP)_0 (Mucciarelli & Bellazzini 2020), with a gap (cool < 6000 K, hot ≥ 6250 K). |
| M4, GALEX AIS flux limit ignored in "Proof 3" | Confirmed | Proof 3 and the 30–50% claim are retracted rather than patched. |
| M5, GALEX crossmatch: no proper-motion propagation, dedup by fuvexp | Confirmed | `01` propagates to epoch 2007.0 and keeps the nearest match (137 sources had more than one detection). |
| M6, provenance and minor statistics | Confirmed | The inclination comes directly from the DR4 `nss_two_body_orbit.inclination` column, so no Thiele–Innes conversion is needed. `[Ce/Fe]` removed. Partial Spearman uses N−2−k degrees of freedom. The high-e WD-free M-dwarf control is reported (ρ = +0.159, p = 0.066). Face-on/edge-on cuts unified at 0.65/0.90. Medians have bootstrap CIs. |

## Reproduce

```
python 00_query_gaia_dr4_wide_binaries.py   # ~5 min, ESAC TAP
python 01_build_complete_54k_galex_dataset.py
python 02_redteam_controls_and_wd_sed.py
python 03_gpu_fisher_obliquity_inference.py # CPU, ~1-2 min
python 04_render_discovery_figures.py
python ../tools/rnaas_check_and_compile.py paper
```

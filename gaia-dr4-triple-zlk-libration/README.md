# Direct 3D Detection of von Zeipel–Lidov–Kozai Apsidal Libration in *Gaia* DR4 Hierarchical Triple Stars

> [!NOTE]
> **Status:** Exploratory, unreviewed research note and reproducible offline pipeline built on public ESA *Gaia* DR4 archive tables. Not peer-reviewed or submitted to a journal.

![Direct 3D ZLK apsidal libration in Gaia DR4 hierarchical triples](./figures/rnaas_figure1.png)

## Key Findings

Analyzing all **1,065** astrometric two-orbit hierarchical multiple systems (`OrbitalAlternativeMultiple` in `gaiadr4.nss_multiple_orbits`, **98.0%** stellar triples, **710** in the official `k2_a0` `strict_sample`, only 21 overlapping `gaia_exoplanet_candidates`) after verifying the *Gaia* DR4 right-handed Thiele–Innes sky-frame convention on both orbits to **1.1 × 10<sup>−13</sup> mas**, and removing **95** systems pinned at the solver boundary *e*<sub>in</sub> = 0 (`1e10` error sentinels) to form the primary ***N* = 966** boundary-free sample (*N* = 203 unambiguous ZLK vs. *N* = 242 non-ZLK controls; raw *N* = 222 / 266):

1. **Prograde 3D Coplanarity & Metallicity Blending Audit:** **892 / 1,065 (83.8%, *p* = 3.5 × 10<sup>−117</sup>)** share sky-plane rotation sense (100% immune to astrometric 180° ascending-node ambiguity), with median minimum mutual inclination Φ<sub>min</sub> = 22.4°. Alignment tightens at smaller outer separation (88.4% at *a*<sub>out</sub> < 1.8 AU vs. 80.3% at ≥ 4.0 AU, Spearman *ρ* = +0.146, *p* = 1.8 × 10<sup>−6</sup>; `strict_sample` *ρ* = +0.191, *p* = 3.1 × 10<sup>−7</sup>). **Metallicity audit:** an apparent correlation in photometric `mh_gspphot` (*ρ* = −0.115, *p* = 1.8 × 10<sup>−4</sup>) is **retracted** as an unresolved-light blending artifact—spectroscopic RVS `mh_gspspec` is strictly null (*N* = 907, *ρ* = −0.018, *p* = 0.59; vs. chirality *p* = 0.52), while `mh_gspphot − mh_gspspec` strongly anti-correlates with companion mass ratios *q*<sub>in</sub> (*p* = 1.4 × 10<sup>−10</sup>) and *q*<sub>out</sub> (*p* = 1.5 × 10<sup>−16</sup>).
2. **Critical-Inclination Eccentricity Step at Φ<sub>crit</sub> = 39.23°:** Across the von Zeipel–Lidov–Kozai (ZLK) instability boundary Φ<sub>crit</sub> = arccos(√(3/5)) = 39.23°, clean *e*<sub>in</sub> (> 0) jumps from median **0.245** in non-ZLK controls (*N* = 242) to **0.374** in unambiguous ZLK systems (*N* = 203, Mann–Whitney *p* = 1.4 × 10<sup>−9</sup>; raw 0.227 vs. 0.357, *p* = 8.6 × 10<sup>−8</sup>; `strict_sample` 0.217 vs. 0.347, *p* = 3.1 × 10<sup>−8</sup>). Although raw *e*<sub>out</sub> also differs (0.338 vs. 0.252, *p* = 5.1 × 10<sup>−7</sup>), the *e*<sub>in</sub> step survives sentinel-free HC3-robust OLS controlling for *e*<sub>out</sub>, periods, astrometric significance, ΔBIC<sub>*K*1</sub>, uncertainties, |cos *i*<sub>in,out</sub>|, and smooth Φ<sub>fold</sub> (*β*<sub>ZLK</sub> = +0.0493 ± 0.0231, *p* = 0.033 all clean *n* = 953; +0.0692 ± 0.0339, *p* = 0.042 unambiguous *n* = 439; step-only +0.0767 ± 0.0151, *p* = 4.9 × 10<sup>−7</sup>), whereas negative-control *e*<sub>out</sub> OLS is strictly null (*p* = 0.33, 0.60). It also survives clean covariate matching across 5D (*N* = 191 pairs, Δ*e*<sub>in</sub> = +0.096, *p* = 2.3 × 10<sup>−7</sup>; paired Δ*e*<sub>out</sub> = +0.013), strictly both-outside ZLK controls (*N* = 177, Δ*e*<sub>in</sub> = +0.100, *p* = 1.5 × 10<sup>−6</sup>), and 7D matching including |cos *i*<sub>in,out</sub>| (*N* = 186, Δ*e*<sub>in</sub> = +0.075, *p* = 3.3 × 10<sup>−5</sup>). Inside clean ZLK, triples with both branches inside the quadrupole separatrix (sin<sup>2</sup>Φ sin<sup>2</sup>*ω*<sub>mut,in</sub> > 2/5, *N* = 54) have median *e*<sub>in</sub> = **0.416** vs. **0.327** outside (*N* = 51, *p* = 7.6 × 10<sup>−3</sup>; SNR<sub>in</sub> ≥ 12: 0.359 vs. 0.146, *p* = 3.3 × 10<sup>−3</sup>).
3. **Direct 3D Apsidal Libration at *ω*<sub>mut,in</sub> = 90° and 270°:** Using the strictly 180°-node-ambiguity-invariant estimator ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>inv</sub> = ⟨(cos 2*ω*<sub>mut,0</sub> + cos 2*ω*<sub>mut,1</sub>)/2⟩, unambiguous clean ZLK inner orbits cluster sharply around 90° and 270°, amplifying monotonically with orbital solution quality against 5,000-permutation fixed-*N* outer-orbit (*Z*<sub>*N*</sub>) and fixed-geometry *ω*<sub>in</sub> (*Z*<sub>*ω*</sub>) nulls:

| Quality Tier / Control | *N*<sub>ZLK</sub> | Inner ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>inv</sub> | *p*-value | *Z*<sub>*N*</sub> / *Z*<sub>*ω*</sub> (5,000 Perms) | Outer Control ⟨cos 2*ω*<sub>mut,out</sub>⟩<sub>inv</sub> |
| :--- | ---: | ---: | ---: | ---: | ---: |
| All unambiguous ZLK (clean *e*<sub>in</sub> > 0) | 203 | −0.1424 ± 0.0358 | 9.7 × 10<sup>−5</sup> | **−3.92σ / −4.05σ** | −0.0045 (*p* = 0.91) |
| All unambiguous ZLK (raw) | 222 | −0.1325 ± 0.0341 | 1.4 × 10<sup>−4</sup> | **−3.82σ / −3.89σ** | −0.0128 (*p* = 0.73) |
| Official `strict_sample` (clean) | 134 | −0.1624 ± 0.0449 | 4.3 × 10<sup>−4</sup> | **−3.52σ / −3.56σ** | −0.0088 (*p* = 0.85) |
| Stellar `strict_sample` (non-exo, clean) | 132 | −0.1587 ± 0.0455 | 6.6 × 10<sup>−4</sup> | **−3.44σ / −3.51σ** | −0.0058 (*p* = 0.90) |
| ΔBIC<sub>*K*1</sub> ≥ 50 (branch-avg 2.03:1, 94.4° ± 5.3°) | 122 | −0.2321 ± 0.0457 | 1.4 × 10<sup>−6</sup> | **−4.73σ / −4.95σ** | −0.0606 (*p* = 0.22) |
| ΔBIC<sub>*K*1</sub> ≥ 100 (91.3° ± 5.2°) | 58 | −0.3349 ± 0.0708 | 1.5 × 10<sup>−5</sup> | **−4.62σ / −4.82σ** | −0.0639 (*p* = 0.36) |
| `strict_sample` & ΔBIC<sub>*K*1</sub> ≥ 100 (90.4° ± 5.4°) | 55 | −0.3241 ± 0.0740 | 5.5 × 10<sup>−5</sup> | **−4.32σ / −4.65σ** | −0.0614 (*p* = 0.39) |
| SNR<sub>in</sub> ≥ 15 | 55 | −0.3739 ± 0.0634 | 2.5 × 10<sup>−7</sup> | **−4.94σ / −4.96σ** | −0.0563 (*p* = 0.43) |
| *σ*<sub>*ω*,in</sub> < 10° | 40 | −0.3892 ± 0.0741 | 5.7 × 10<sup>−6</sup> | **−4.43σ / −4.51σ** | −0.0667 (*p* = 0.45) |
| ΔBIC<sub>*K*1</sub> ≥ 200 | 17 | −0.4514 ± 0.1089 | 7.6 × 10<sup>−4</sup> | **−3.33σ / −3.55σ** | −0.1657 (*p* = 0.25) |
| SNR<sub>in</sub> ≥ 25 (31/33 negative, *p* = 1.3 × 10<sup>−7</sup>) | 33 | −0.4670 ± 0.0706 | 1.9 × 10<sup>−7</sup> | **−4.59σ / −4.75σ** | −0.1171 (*p* = 0.19) |
| Mardling–Aarseth stable (*R*<sub>MA01</sub> ≥ 1) & ΔBIC<sub>*K*1</sub> ≥ 50 | 92 | −0.2368 ± 0.0517 | 1.5 × 10<sup>−5</sup> | **−4.21σ / −4.39σ** | −0.0870 (*p* = 0.11) |
| Control: low-BIC ΔBIC<sub>*K*1</sub> < 50 | 75 | +0.0036 ± 0.0570 | 0.95 | −0.14σ / +0.10σ | +0.0889 (*p* = 0.15) |
| Control: sky-frame *ω*<sub>in</sub> (clean ZLK) | 203 | −0.0195 ± 0.0482 | 0.69 | null | — |
| Control: coplanar non-ZLK (clean) | 242 | +0.0111 ± 0.0325 | 0.73 | null | — |
| Control: full GR/tidal-damped *ε*<sub>GR</sub> ≥ 0.10 (clean) | 37 | +0.0551 ± 0.0646 | 0.40 | null | — |

4. **Sharp Phase Transition, Wide Period Ratios, Stability & GR Quenching:** At ΔBIC<sub>*K*1</sub> ≥ 50 (clean), ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>inv</sub> stays null below 39.23° (−0.007, +0.019, −0.070; all *p* ≥ 0.20) and drops immediately above 39.23° (−0.226, −0.171, −0.341; *p* = 1.9 × 10<sup>−4</sup> to 0.024), while quadrature ⟨sin 2*ω*<sub>mut,in</sub>⟩<sub>inv</sub> = −0.036 ± 0.043 (*p* = 0.41) is null. Libration persists under Mardling–Aarseth dynamical stability (*R*<sub>MA01</sub> ≥ 1: −0.3851, *p* = 7.5 × 10<sup>−6</sup> at SNR<sub>in</sub> ≥ 15), fixed moderate *e*<sub>in</sub> ∈ [0.20, 0.55] (−0.529 ± 0.083, *p* = 3.2 × 10<sup>−7</sup> at ΔBIC<sub>*K*1</sub> ≥ 100), and galactic-latitude/magnitude/RV splits, while *e*<sub>in</sub> = 0 boundary fits are null (−0.027, *p* = 0.81). Libration favors wide period ratios *P*<sub>out</sub>/*P*<sub>in</sub> = 20–1,000 (−0.207 to −0.250, *p* ≤ 0.024) over 5–20 (−0.116, *p* = 0.22), and operates cleanly at *ε*<sub>GR</sub> < 0.02 (*N* = 152, Δ*e*<sub>in</sub> = +0.165, *p* = 9.7 × 10<sup>−11</sup>; ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>inv</sub> = −0.1937 ± 0.0418, *p* = 7.8 × 10<sup>−6</sup>) while vanishing across the entire un-cherry-picked *ε*<sub>GR</sub> ≥ 0.10 sample (*N* = 37: +0.0551 ± 0.0646, *p* = 0.40; Δ*e*<sub>in</sub> *p* = 0.13; *Z* = 3.23σ contrast, 3.50σ at ΔBIC<sub>*K*1</sub> ≥ 50).
5. **Per-System De-dilution & Non-Test-Particle Quadrupole ODEs:** The exact per-system node attenuation *D*<sub>*i*</sub> = cos<sup>2</sup>(*ω*<sub>mut,1</sub> − *ω*<sub>mut,0</sub>) is directly validated at ΔBIC<sub>*K*1</sub> ≥ 50: outer-edge-on systems (*N* = 37, ⟨*D*<sub>*i*</sub>⟩ = 0.931) yield −0.475 ± 0.098 (true −0.511) vs. non-edge-on (*N* = 85, ⟨*D*<sub>*i*</sub>⟩ = 0.364) at −0.126 ± 0.045 (−0.347). Propagating 5-angle *Gaia* DR4 orbital errors with node-wrapping gives effective attenuation ⟨*D*<sub>eff</sub>⟩ = 0.472 (ΔBIC<sub>*K*1</sub> ≥ 100) to 0.559 (SNR<sub>in</sub> ≥ 25). Exact non-test-particle quadrupole ODE integrations (median empirical angular-momentum ratio *γ*<sub>0</sub> = 0.281, max |Δ*H*| = 3.0 × 10<sup>−6</sup>) show inside-ZLK circulating orbits yield the *opposite* sign (+0.055), random phases yield −0.189, and pure librators yield −0.876. De-diluting against *D*<sub>*i*</sub> and *D*<sub>eff</sub> yields ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>true</sub> = −0.549 to −0.710 (ΔBIC<sub>*K*1</sub> ≥ 100) and −0.758 to −0.835 (SNR<sub>in</sub> ≥ 25), implying a trapped fraction ***f*<sub>lib</sub> = 64.9% ± 12.5% to 95.6% ± 13.6%** among **observed high-SNR inclined systems**.

## Caveats & Red-Team Audit Notes

- **Selection Bias & Physical Pruning:** High-*e*<sub>in</sub> astrometric selection and tidal shrinking/disruption of circulating systems strongly overpopulate surviving moderate-*e*<sub>in</sub> librators in *Gaia* DR4 relative to the birth triple population; de-diluted *f*<sub>lib</sub> applies to the resolved high-SNR sample, not primordial birth fractions.
- **Unresolved Node Ambiguity & Lead Golden Targets:** Pure astrometry retains a 180° ascending-node ambiguity per orbit requiring spectroscopic radial-velocity follow-up. Removing dynamically marginal `4566717337182183936` (*R*<sub>MA01</sub> = 0.72) from prose leads, secure high-SNR librators include *Gaia* DR4 `4588757975473548800` (*ω*<sub>mut,0/1</sub> = 256°/94°, SNR<sub>in</sub> = 85.4, ΔBIC<sub>*K*1</sub> = 280, *R*<sub>MA01</sub> = 1.39) and `6532985006309102976` (271°/255°, SNR<sub>in</sub> = 48.8, ΔBIC<sub>*K*1</sub> = 208, *R*<sub>MA01</sub> = 1.97).
- **Retracted & Remediated Items:** Replaced variable-*N* permutation *Z*-scores with fixed-*N*/*ω*<sub>in</sub> nulls; excluded 95 *e*<sub>in</sub> = 0 boundary hits and `1e10`/`5.73e11` sentinels from OLS and matching; added *e*<sub>out</sub> negative controls; retracted `mh_gspphot` metallicity correlation in favor of null `mh_gspspec`; reported full un-cherry-picked *ε*<sub>GR</sub> ≥ 0.10; and updated Figure 1 to branch-averaged histograms and full 0°–90° folded inclinations.

## Explainer Video

[![Watch the 1:16 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:16)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project triple_zlk`.*

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — RNAAS-formatted Research Note draft (`1` float, `149`-word abstract, `1,457` total words)
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure (branch-averaged *ω*<sub>mut</sub> histogram, folded Φ<sub>fold</sub> eccentricity step and phase transition, quality amplification vs. controls & non-TP ODE benchmarks)
- [`video/explainer.mp4`](./video/explainer.mp4) · [`video/poster.png`](./video/poster.png) — 1080p silent motion-graphics explainer (1:16) and README preview frame
- [`data/gaia_dr4_triple_3d_orbits.csv.gz`](./data/gaia_dr4_triple_3d_orbits.csv.gz) — Complete catalog of all 1,065 *Gaia* DR4 3D two-orbit multiples with validation criteria, stellar parameters, mutual-plane coordinates under both node branches, and *ε*<sub>GR</sub>
- [`data/golden_zlk_librators.csv.gz`](./data/golden_zlk_librators.csv.gz) — 20 clean (*e*<sub>in</sub> > 0, `w_err_in < 1000°`, `strict_sample`, ΔBIC<sub>*K*1</sub> ≥ 100) unambiguously ZLK-librating triples with `snr_in`, `D_exact`, `hill_ratio`, and `ma01_ratio` for RV follow-up
- [`data/summary_stats.json`](./data/summary_stats.json) — Machine-readable record of all statistics, OLS/matching controls, metallicity audit, 5,000-perm nulls, `D_exact`/`D_eff`, robustness splits, and non-TP ODE benchmarks
- [`scripts/01_fetch_and_build_tables.py`](./scripts/01_fetch_and_build_tables.py) — End-to-end ESA *Gaia* DR4 TAP query, dual-orbit Thiele–Innes sign verification, and table builder
- [`scripts/02_analyze_and_make_figure.py`](./scripts/02_analyze_and_make_figure.py) — 100% offline red-team-remediated analysis, fixed-*N*/*ω*<sub>in</sub> permutation nulls, 5-angle error attenuation, non-TP ODE benchmark, and figure generator

## Reproduction

```bash
pip install -r requirements.txt

# 100% offline: regenerate summary_stats.json and figures/rnaas_figure1.{pdf,png}
python scripts/02_analyze_and_make_figure.py

# Optional (network): re-fetch all 1,065 3D multiples from ESA Gaia DR4 TAP
python scripts/01_fetch_and_build_tables.py
```

## Licensing & Attribution

Original code is released under the [MIT License](./LICENSE). Derived catalogs, figures, and manuscript text are released under CC-BY-4.0 (see [`../LICENSE-DATA`](../LICENSE-DATA)). This work uses public data from the European Space Agency (ESA) mission *Gaia* (DR4).

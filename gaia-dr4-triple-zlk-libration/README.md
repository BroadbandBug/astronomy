# Direct 3D Detection of von Zeipel–Lidov–Kozai Apsidal Libration in *Gaia* DR4 Hierarchical Triple Stars

> [!NOTE]
> **Status:** Exploratory, unreviewed research note and reproducible offline pipeline built on public ESA *Gaia* DR4 archive tables. Not peer-reviewed or submitted to a journal.

![Direct 3D ZLK apsidal libration in Gaia DR4 hierarchical triples](./figures/rnaas_figure1.png)

## Key Findings

Analyzing all **1,065** astrometric two-orbit hierarchical multiple systems (`OrbitalAlternativeMultiple` in `gaiadr4.nss_multiple_orbits`, **98.0%** stellar triples, **710** in the official `k2_a0` `strict_sample`, only 21 overlapping `gaia_exoplanet_candidates`) after verifying the *Gaia* DR4 right-handed Thiele–Innes sky-frame convention to **1.1 × 10<sup>−13</sup> mas**:

1. **Prograde 3D Coplanarity & Sky-Plane Chirality:** **892 / 1,065 (83.8%, *p* = 3.5 × 10<sup>−117</sup>)** share the same sky-plane rotation sense (100% immune to astrometric 180° ascending-node ambiguity), with median minimum mutual inclination Φ<sub>min</sub> = 22.4°. Alignment tightens at smaller outer separation (88.4% at *a*<sub>out</sub> < 1.8 AU vs. 80.3% at ≥ 4.0 AU, *p* = 1.8 × 10<sup>−6</sup>) and higher metallicity (*p* = 1.8 × 10<sup>−4</sup>).
2. **Critical-Inclination Eccentricity Step at Φ<sub>crit</sub> = 39.23°:** Across the exact theoretical von Zeipel–Lidov–Kozai (ZLK) instability boundary Φ<sub>crit</sub> = arccos(√(3/5)) = 39.23°, inner eccentricity jumps from median **0.227** in non-ZLK controls (*N* = 266) to **0.357** in unambiguous ZLK systems (*N* = 222, Mann–Whitney *p* = 8.7 × 10<sup>−8</sup>; `strict_sample` 0.347 vs. 0.217, *p* = 3.1 × 10<sup>−8</sup>). The jump survives HC3-robust multivariate OLS (*β*<sub>ZLK</sub> = +0.0688 ± 0.0141, *p* = 1.2 × 10<sup>−6</sup>) and 5D nearest-neighbor covariate matching (*N* = 309 pairs, Δ*e*<sub>in</sub> = +0.054, Wilcoxon *p* = 1.7 × 10<sup>−4</sup>). Inside the ZLK window, triples with both node branches inside the quadrupole separatrix (sin<sup>2</sup>Φ sin<sup>2</sup>*ω*<sub>mut,in</sub> > 2/5, *N* = 58) have median *e*<sub>in</sub> = **0.410** vs. **0.309** outside (*p* = 5.4 × 10<sup>−3</sup>).
3. **Direct 3D Apsidal Libration at *ω*<sub>mut,in</sub> = 90° and 270°:** Using the strictly 180°-node-ambiguity-invariant estimator ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>inv</sub> = ⟨(cos 2*ω*<sub>mut,0</sub> + cos 2*ω*<sub>mut,1</sub>)/2⟩, unambiguous ZLK inner orbits cluster sharply around the twin ZLK libration fixed points 90° and 270°, amplifying monotonically as astrometric quality improves:

| Quality Tier / Control | *N*<sub>ZLK</sub> | Inner ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>inv</sub> | *p*-value | *Z* vs. 1,000 Shuffled Nulls | Outer Control ⟨cos 2*ω*<sub>mut,out</sub>⟩<sub>inv</sub> |
| :--- | ---: | ---: | ---: | ---: | ---: |
| All unambiguous ZLK | 222 | −0.1325 ± 0.0341 | 1.4 × 10<sup>−4</sup> | **−6.90σ** | −0.0128 (*p* = 0.73) |
| Official `strict_sample` | 135 | −0.1610 ± 0.0446 | 4.3 × 10<sup>−4</sup> | **−6.10σ** | −0.0072 (*p* = 0.88) |
| Stellar `strict_sample` (non-exo) | 133 | −0.1573 ± 0.0452 | 6.7 × 10<sup>−4</sup> | **−6.02σ** | −0.0043 (*p* = 0.93) |
| ΔBIC<sub>*K*1</sub> ≥ 50 (twin peaks 2.33:1) | 132 | −0.2226 ± 0.0438 | 1.2 × 10<sup>−6</sup> | **−9.44σ** | −0.0533 (*p* = 0.27) |
| ΔBIC<sub>*K*1</sub> ≥ 100 | 64 | −0.3185 ± 0.0676 | 1.4 × 10<sup>−5</sup> | **−9.95σ** | −0.0658 (*p* = 0.34) |
| `strict_sample` & ΔBIC<sub>*K*1</sub> ≥ 100 | 55 | −0.3241 ± 0.0740 | 5.5 × 10<sup>−5</sup> | **−8.95σ** | −0.0614 (*p* = 0.39) |
| *σ*<sub>*ω*,in</sub> < 10° | 41 | −0.3791 ± 0.0730 | 6.4 × 10<sup>−6</sup> | **−6.37σ** | −0.0602 (*p* = 0.48) |
| ΔBIC<sub>*K*1</sub> ≥ 200 | 18 | −0.4603 ± 0.1031 | 3.4 × 10<sup>−4</sup> | **−8.19σ** | −0.2059 (*p* = 0.15) |
| Control: sky-frame *ω*<sub>in</sub> | 222 | +0.0089 ± 0.0457 | 0.85 | null | — |
| Control: coplanar non-ZLK | 266 | +0.0136 ± 0.0309 | 0.66 | null | — |
| Control: GR-damped *ε*<sub>GR</sub> ∈ [0.1, 0.5] | 13 | +0.0752 ± 0.1169 | 0.53 | null | — |

4. **Sharp Phase Transition, Wide Period Ratios & General Relativistic Quenching:** At ΔBIC<sub>*K*1</sub> ≥ 50, ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>inv</sub> stays null below 39.23° (−0.011, +0.014, −0.076; all *p* ≥ 0.16) and drops immediately above 39.23° (−0.207, *p* = 4.3 × 10<sup>−4</sup>). Libration is strongest at wide, Fourier-orthogonal period ratios *P*<sub>out</sub>/*P*<sub>in</sub> = 20–1,000 (−0.20 to −0.24) and operates cleanly at low GR-to-ZLK precession ratio *ε*<sub>GR</sub> < 0.02 (Δ*e*<sub>in</sub> = +0.158, *p* = 5.1 × 10<sup>−9</sup>; ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>inv</sub> = −0.181, *p* = 1.1 × 10<sup>−5</sup>), disappearing in the GR-damped regime *ε*<sub>GR</sub> ∈ [0.1, 0.5].
5. **Majority Trapping Inside the ZLK Libration Islands:** Forward Monte Carlo calibration (25,000 isotropic triples wrapped to Ω ∈ [0°, 180°)) yields a constant astrometric dilution factor *D* = **0.6164 ± 0.0035**. Exact quadrupole ZLK ODE integrations show purely circulating orbits produce the *opposite* sign (⟨cos 2*ω*⟩<sub>true</sub> = +0.106, diluted +0.065), random-phase initializations give −0.208 (−0.128 diluted), and pure librators give −0.876 (−0.540 diluted). De-diluting well-measured tiers gives ⟨cos 2*ω*<sub>mut,in</sub>⟩<sub>true</sub> = −0.517 ± 0.110 (ΔBIC<sub>*K*1</sub> ≥ 100) to −0.615 ± 0.118 (*σ*<sub>*ω*,in</sub> < 10°), implying a trapped librating fraction ***f*<sub>lib</sub> = 63.4% ± 11.2% to 73.4% ± 12.1%**.

## Repository Contents

- [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) — RNAAS-formatted Research Note draft (`1` float, `148`-word abstract, `1,500` total words)
- [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) — 4-panel summary figure
- [`data/gaia_dr4_triple_3d_orbits.csv.gz`](./data/gaia_dr4_triple_3d_orbits.csv.gz) — Complete vetted catalog of all 1,065 *Gaia* DR4 3D two-orbit multiples with validation criteria, stellar parameters, mutual-plane coordinates under both node branches, and *ε*<sub>GR</sub>
- [`data/golden_zlk_librators.csv.gz`](./data/golden_zlk_librators.csv.gz) — 20 high-BIC (`strict_sample`, ΔBIC<sub>*K*1</sub> ≥ 100) unambiguously ZLK-librating triples (both branches near 90°/270°) for radial-velocity follow-up
- [`data/summary_stats.json`](./data/summary_stats.json) — Machine-readable record of all statistics, controls, shuffled nulls, Monte Carlo dilution factors, and quadrupole ODE benchmarks
- [`scripts/01_fetch_and_build_tables.py`](./scripts/01_fetch_and_build_tables.py) — End-to-end ESA *Gaia* DR4 TAP query, Thiele–Innes sign verification, and offline table builder
- [`scripts/02_analyze_and_make_figure.py`](./scripts/02_analyze_and_make_figure.py) — 100% offline analysis, shuffled nulls, Monte Carlo calibration, ODE benchmark, and figure generator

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

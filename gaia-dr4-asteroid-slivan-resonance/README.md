# Belt-Wide Detection of Saturn's *s*<sub>6</sub> Secular Spin–Orbit Resonance (Cassini State 2) in *Gaia* DR4

**Author:** BroadbandBug  
**Paper:** [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) ([TeX source](./paper/rnaas_note.tex))  
**Main Figure:** [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) ([PDF](./figures/rnaas_figure1.pdf))  
**Explainer Video:** [`video/explainer.mp4`](./video/explainer.mp4) (76 s, 1080p silent H.264) · [`video/poster.png`](./video/poster.png)

## Overview

We analyze **28,749** clean (`phot_inversion_flags = 0`, alias-free, 2.0 ≤ *a* ≤ 3.5 AU) and **16,162** secondary (`flags = 8`) *Gaia* DR4 main-belt asteroid spin inversions alongside **8,513** external convex spin models (7,303 *Gaia* DR3 convex inversions from Ďurech & Hanuš 2023; 1,210 Lowell/WISE and ATLAS inversions from Ďurech et al. 2018, 2020) and a 4-planet linear Laplace–Lagrange secular model.

Across the **middle and outer main belt (*a* ≥ 2.5 AU)**, Saturn's nodal eigenmode *s*<sub>6</sub> ≈ −26.35″ yr<sup>−1</sup> (predicted zero-free-parameter Cassini State 2 longitude *λ*<sub>C2</sub> = 37.31° ± ~2°) traps prograde rotators across both dynamical families and strict non-family backgrounds, passes fixed-(*P*, *H<sub>G</sub>*) radial Keplerian scaling, forms a sharp 7.6σ resonance line in *Q* = *P* *a*<sup>−3</sup>(1 − *e*<sup>2</sup>)<sup>−3/2</sup>, breaks 180° mirror symmetry in inclination (unambiguously selecting Cassini State 2 over State 1), peaks across the 3–11 km YORP window, and replicates in DR4 `flags = 8` (+4.71σ) and corrected *Gaia* DR3 convex solutions (+6.46σ H1 / +6.45σ both-pole H2). We also document important DR4 systematics: an inner-belt (*a* < 2.5 AU) `flags = 0` chiral null driven by a faint retrograde longitude bias, a −7° to −10° DR4 retrograde-induced phase offset, *c*/*a*–|*β*| inversion degeneracy causing *Q* to outperform *X* in ablation tests, and null chiral H2 replication in sparse ground/WISE/ATLAS catalogs.

## Key Results

| Test / Quantity | Result |
|---|---|
| Primary DR4 clean sample (`flags = 0`, alias-free) | **28,749** bodies (`14,913` Pro 51.87% / `13,836` Ret) |
| Combined DR4 sample (`flags = 0 + 8`) | **44,911** bodies (`22,245` Pro 49.53% / `22,666` Ret) |
| Obliquity asymmetry (`flags = 0` vs. `0 + 8`) | *Med* \|*β*\|: **59.69° vs. 70.95°** (*p* = 4.4 × 10<sup>−155</sup>, *f*<sub>trap</sub> = 19.7–27.0%) · **61.52° vs. 71.26°** (*p* = 6.7 × 10<sup>−190</sup>, ***f*<sub>trap</sub> = 16.5%–23.4%**) |
| Background obliquity asymmetry | `BG-Box` (*N* = 15,516, *p* = 3.3 × 10<sup>−73</sup>), `BG-kNN50` (*N* = 14,375, *p* = 1.1 × 10<sup>−71</sup>), `BG-kNN25` (*N* = 7,188, *p* = 4.0 × 10<sup>−30</sup>) |
| Radial Keplerian slope *d*\|*β*\|/*da* | Unconditioned Pro **+6.31 ± 0.60° AU<sup>−1</sup>** (*p* = 2.0 × 10<sup>−30</sup>) vs. Ret +1.53° AU<sup>−1</sup> (*p* = 0.22); fixed (*P* ∈ [6, 12] h, *H<sub>G</sub>* ∈ [13.5, 15.0]): Pro **+18.55 ± 1.44°** vs. Ret **−0.98 ± 1.74° AU<sup>−1</sup>** (**+8.66σ** chiral diff; `BG-Box` +6.62σ; *a* ≥ 2.5 AU +6.68σ) |
| Theoretical Cassini State 2 longitude (2018.0) | *s*<sub>6</sub> = −25.99″ yr<sup>−1</sup>, *γ*<sub>6</sub> = 127.31°, Ω<sub>6,MB</sub> = 307.31°, ***λ*<sub>C2</sub> = 37.31°** (mirror 217.31°) |
| Resonance line *Q* vs. *X* (*a* ≥ 2.5 AU) | ***Q*<sub>peak</sub> = 0.489 ± 0.021 h AU<sup>−3</sup>** (Δ*χ*<sup>2</sup><sub>zero</sub> = 106.0, 9.65σ; **Δ*χ*<sup>2</sup><sub>flat</sub> = 66.5, 7.62σ**, *p* = 2.4 × 10<sup>−14</sup>); 20-bin ablation *χ*<sup>2</sup><sub>vs flat</sub>: *Q* 95.6 > *Q* sin<sup>0.5</sup>\|*β*\| 83.8 > *X* 71.5 |
| Chiral phase locking (*a* ≥ 2.5 AU, mid-\|*β*\|, exact 2 × 2 cov.) | *X* ∈ [0.20, 0.55] (*N* = 2,589/1,245): H1 **+6.60σ**, H2 **+9.55σ** (*χ*<sup>2</sup> = 96.6, *p* = 1.1 × 10<sup>−21</sup>, 30.7° ± 2.7°); *Q* ∈ [0.30, 0.75] (*N* = 2,316/1,104): H1 +8.12σ, H2 **+9.92σ** (*χ*<sup>2</sup> = 104.0); off-res (*X* > 0.75) **−1.18σ / +0.07σ** |
| Strict non-family chiral H2 (*s*<sub>6</sub> mid-\|*β*\|) | `BG-Box` (*a* ≥ 2.5) **+6.91σ**, `BG-kNN50` **+5.89σ**, `BG-kNN25` **+3.95σ**, `BG-Box ∩ BG-kNN25` **+4.01σ**, `BG-Box ∩ BG-kNN10 (i < 15°)` **+3.87σ** |
| Belt-zone chiral H2 stratification | Middle (2.50–2.82 AU) **+5.41σ** · Koronis (2.82–2.96 AU) **+3.32σ** · Outer (>2.96 AU) **+7.46σ** (34.6° ± 3.6°) · **Inner (<2.50 AU) null +0.02σ** (`flags = 0` faint Ret bias *Z* = 15.13) |
| 3D mirror breaking (*a* ≥ 2.5 AU) | Chiral Δ*C*<sub>1</sub>: −0.45σ (0°–3°) → +3.19σ (3°–6°) → +4.63σ (6°–10°) → **+5.28σ** (10°–15°; Δ*C*<sub>2</sub> +6.79σ) → +0.39σ (>15°); selects State 2 over State 1 |
| YORP size window (*a* ≥ 2.5 AU) | Null at *H<sub>G</sub>* < 12.5 (+0.77σ, +1.41σ); peaks across *H<sub>G</sub>* = 12.5–15.5 (+5.11σ, +5.53σ, +4.66σ; *D* ≈ 3–11 km); **persists at +2.42σ** in *H<sub>G</sub>* = 15.5–17.5 |
| Independent replications | **DR4 `flags = 8`** (16,162): **+4.71σ** (35.95° ± 6.09°; *a* ≥ 2.5 +3.52σ, *a* < 2.5 +3.15σ) · **DR3 Convex (D23)** (7,303): unique north H1 **+6.46σ** (34.9°), both-pole H2 **+6.45σ** (36.89° ± 4.52°; *a* ≥ 2.5 mid-lat +5.33σ; off-res −0.02σ) · **Lowell/WISE + ATLAS** (1,210): periods/spin >93% agree; **both-pole H2 null (+0.62σ)** |

## Repository Structure

- [`scripts/01_fetch_and_build_tables.py`](./scripts/01_fetch_and_build_tables.py) — Queries ESA *Gaia* DR4 TAP, cross-matches `gaia_universe` / external CDS catalogs (Ďurech & Hanuš 2023; Ďurech et al. 2018, 2020), and writes the compressed analysis tables in `data/`.
- [`scripts/02_analyze_and_make_figure.py`](./scripts/02_analyze_and_make_figure.py) — Runs the Laplace–Lagrange secular model, exact 2 × 2 covariance harmonic/chiral tests, fixed-(*P*, *H<sub>G</sub>*) scaling, *Q*-vs-*X* ablation, DR4 systematics audit, corrected D23/Non-Gaia replications, saves [`data/summary_stats.json`](./data/summary_stats.json), and generates [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf) and [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png).
- [`data/`](./data/) — Compressed tables (`gaia_dr4_mainbelt_spins.csv.gz`, `gaia_dr4_flags8_spins.csv.gz`, `external_spin_crossval.csv.gz`) and `summary_stats.json`.
- [`paper/rnaas_note.tex`](./paper/rnaas_note.tex) / [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) — Revised 4-page RNAAS-style LaTeX manuscript and compiled PDF.
- [`video/explainer.mp4`](./video/explainer.mp4) / [`video/poster.png`](./video/poster.png) — 76 s, 1080p silent H.264 explainer video and README poster thumbnail.

## Reproducibility

Regenerate all statistics and Figure 1 offline from the packaged tables:

```bash
python3 scripts/02_analyze_and_make_figure.py
```

To rebuild [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) cleanly (Requires `aastex631` / `pdflatex`):

```bash
pdflatex -interaction=nonstopmode rnaas_note.tex && pdflatex -interaction=nonstopmode rnaas_note.tex
```

## Methodological & Survey Caveats

- **Inner-Belt Chiral Null & Faint `flags = 0` Retrograde Artifact:** In `flags = 0` at *a* < 2.5 AU, faint retrograde poles (*H<sub>G</sub>* ≥ 15.5, \|*β*\| ∈ [20°, 45°), *N* = 128) exhibit a strong spurious concentration near 36.2° (*Z* = 15.13, *p* = 2.7 × 10<sup>−7</sup>), canceling any chiral excess at *a* < 2.5 AU (+0.02σ). Conversely, DR4 `flags = 8` recovers the inner-belt chiral signal (+3.15σ), confirming the issue is a `flags = 0` selection/inversion artifact.
- **Global DR4 Retrograde Offset & Spin-Sense Flips:** All 13,836 DR4 `flags = 0` retrograde rotators show non-uniform longitudes (H1 *Z* = 30.7 at 11.0°; H2 *Z* = 16.6 at 48.1°), shifting DR4 chiral H2 phases by −10.1° all-*a* (−6.7° at *a* ≥ 2.5 AU). DR4 also exhibits low-\|*β*\| spin-sense flips against DR3 (23.0% at \|*β*\| < 20° falling to 0.5% at ≥ 75°).
- **Shape–Latitude Degeneracy & *Q* vs. *X* Ablation:** DR4 triaxial/convex axial ratios strongly correlate with \|*β*\| (*r*(log *H<sub>d</sub>*, \|*β*\|) = +0.342 Pro / +0.388 Ret; median *c*/*a* drops from 0.560 at \|*β*\| < 25° to 0.334 at \|*β*\| ≥ 80°). Together with intrinsic *H<sub>d</sub>* scatter, this degrades sin\|*β*\| scaling in 2D latitude slices, so *Q* outperforms *X* in ablation tests and neither *X*<sub>peak</sub> nor *Q*<sub>peak</sub> yields a model-independent ⟨*H<sub>d</sub>*⟩ measurement.
- **Magnitude, Taxonomy, Family, & Selection Proxies:** `H` is *Gaia*'s `extrapolated_mag` (*H<sub>G</sub>* proxy), not MPC *H<sub>V</sub>*; `taxonomic_class` stores unmapped integers (no S/C/X inference is claimed); DPAC's `asteroid_family_proper_elements` populates only four families (20, 158, 221, 460; 8.04% of `flags = 0`); `flags = 0` alone inflates belt-wide *f*<sub>trap</sub> relative to `flags = 0 + 8`; external `external_spin_crossval.csv.gz` is inner-joined to DR4 `flags = 0/8`; and 35.9% (DR3) / 74.6% (Non-*Gaia*) ambiguous mirror solutions require equal both-pole weighting for unbiased H2 tests (unique-only for H1).
- **Period Floor & Background Masking:** *Gaia* DR4 imposes a 3.0 h spin-period floor, and `BG-Box` family masking uses osculating elements (`BG-kNN50` retains 8.17% of DPAC-tagged family members, `BG-kNN25` reduces leakage to 1.60%).

## Data & License

- *Gaia* DR4 and *Gaia* DR3 data are public ESA Mission Archive products. External ground/WISE/ATLAS and DR3 convex models follow Ďurech et al. (2018, 2020) and Ďurech & Hanuš (2023) via CDS/DAMIT.
- Code in [`scripts/`](./scripts/) and documentation are licensed under MIT (see [`LICENSE`](../LICENSE)).

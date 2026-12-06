# Resolving the Red-Giant Circular-Orbit "Cool Island" in <i>Gaia</i> DR4: Post-Mass-Transfer Helium White Dwarfs and the Helium-Flash Tidal Wall

> **Exploratory, unreviewed research note.** Public ESA *Gaia* DR4 and SDSS-IV APOGEE DR17 archive analysis resolving the red-giant circular-orbit "cool island" reported in *Gaia* DR3 (Dewberry & Wu 2025, arXiv:2501.13929) and the Red Clump short-period engulfment desert (Price-Whelan et al. 2020) into two evolutionary channels.

![Gaia DR4 + APOGEE DR17 resolution of the red-giant circular-orbit cool island](figures/rnaas_figure1.png)

## Key Findings

Using four deterministic, public archive tables—**71,631** *Gaia* DR4 giant `AstroSpectroSB1` (58,172) and `SB1` (13,459) orbits (`flags = 0`, `G < 12.5`, `BP − RP ∈ [0.90, 1.65]`, `ϖ > 0.35 mas`, `ϖ/σ_ϖ > 12`, `sig > 12`, `P ∈ [15, 3500] d`), **8,344** independent zero-RV `Orbital` orbits (1,034 RC), **9,659** F/G main-sequence orbits (**8,524** clean controls, `G < 11.2`, `ϖ > 2.5 mas`, `M_G ∈ [2.5, 5.8]`), and **2,612** cross-matches to APOGEE DR17 (`SNR > 50`, median `|ΔT_eff| = 85.2 K`, `0.6% > 500 K`), `apogee-rc-DR17` (Bovy et al. 2014; 320 RC), `APOGEE_DistMass` (Stone-Martinez et al. 2024), and APOKASC (Pinsonneault et al. 2025)—we resolve the "cool island" without exotic convective tides:

1. **Channel 1 — Pre-Tip Lower-RGB Evolved Blue Stragglers (`RGB + He WD`) & Clump-Leak Audit:**
   - Auditing unfiltered APOGEE non-RC lower-RGB stars (`log g ∈ [2.75, 3.35]`, `380–1,050 d`, `41/289`) reveals that **58.5% (`24/41`)** of circular binaries vs. **17.9% (`30/168`)** of eccentric binaries have `M_G ≤ 1.3`, leaking bright evolved RC/2RC contaminants into naive `log g`-only CNO/APOKASC statistics.
   - Imposing strictly `M_G > 1.3` (`N = 545`; `17/212 = 8.0%` circular) renders pooled APOGEE `[N/Fe]` (`p = 0.074`), `[C/N]` (`p = 0.53`), DistMass `M_1` (`p = 0.18`), and APOKASC (`N_circ = 1`) inconclusive (old pooled claims retired). Isolating luminosity-matched (`M_G = 1.93` vs. `1.98`, `p = 0.75`) old α-rich (`[Mg/Fe] > 0.12`, `N = 207`; `10` circ vs. `55` ecc) lower-RGB stars recovers clean evolved blue stragglers orbiting He WDs:
     1. *Gaia `SPEC-LRGB` (`M_G ∈ [1.3, 2.6]`):* Across **149/1,504 (`9.9%`)** circular vs. 942 eccentric binaries (`380–1,050 d`, where equilibrium tides exceed `10¹⁴ yr`), circular companions are markedly lighter (`M_2 = 0.396` vs. `0.540 M_☉`, `p = 2.1 × 10⁻⁷`; `f(M)/sin³ i = 0.0243` vs. `0.0521`, `p = 1.7 × 10⁻⁷`) and sit `+37 K` hotter off the ridgeline (`ΔT_eff = −45.3` vs. `−82.0 K`, `p = 1.8 × 10⁻⁷`).
     2. *Matched α-rich CNO & mass rejuvenation:* Circular α-rich `M_G > 1.3` giants show elevated `[N/Fe] = +0.268` vs. `+0.082` (`p = 4.0 × 10⁻³`), depleted `[C/N] = −0.135` vs. `−0.017` (`p = 0.041`), and higher DistMass `M_1 = 1.189` vs. `1.019 M_☉` (`p = 8.2 × 10⁻³`).
     3. *Rappaport (1995) `M_WD(P)` & dark-companion checks:* Using 3D `sin i > 0.35`, circular giants trace Rappaport (1995) `M_WD(P)`, and `f(M)/sin³ i` anti-correlates with `M_1` (`ρ = −0.293`, `p = 4.2 × 10⁻⁵`, `N = 189`). At matched `M_2 ∈ [0.25, 0.52] M_☉`, `a_0 / a_1` is identically dark in circular and eccentric pairs (`1.069` vs. `1.071`, `p = 0.42`), while above `0.52 M_☉` circular pairs remain darker than eccentric MS companions (`1.037` vs. `1.005`; `9.3%` vs. `24.2% < 0.90`, `p = 1.2 × 10⁻⁵`).
     4. *Zero trench s-process enrichment:* Removing `ap_chem` rows where raw `cefe_gspspec` is `NULL`, trench circular giants (`450–1,000 d`, `M_2 ≤ 0.52 M_☉`) lack cerium excess (`[Ce/Fe]_calib = −0.182`, `N = 89` vs. `−0.198`, `N = 126`, `p = 0.81`; zero-flag 13 `p = 0.92`; APOGEE `1/55 > 0.25`).
     5. *Main-sequence progenitors:* Clean F/G dwarfs (`N = 8,524`, zero giant tides) host the same circular track (`7.9%` at `720–1,000 d`; `M_2 = 0.507` vs. `0.436 M_☉`, `p = 4.4 × 10⁻¹¹`), linking MS+WD blue stragglers (Shahaf et al. 2024) to Dewberry & Wu (2025).

2. **Channel 2 — Unified RGB-Tip Engulfment Budget (`30–380 / 380–950 / 1,250–3,000 d`) & `1,050 d` Cliff:**
   - Using identical period windows across all samples, evolving from clean `M_G > 1.3` APOGEE LRGB (`N_wide = 122`) to 1RC `apogee-rc-DR17` (`N_wide = 111`) destroys **92.0%** of `30–380 d` binaries (`1.344 → 0.108`/wide), reduces `380–950 d` non-circular (`e ≥ 0.08`) binaries **−58.9%** (`1.336 → 0.550`), and surges `380–950 d` circular (`e < 0.08`) binaries **+394.6%** (`0.115 → 0.568`), implying **`~20.2%`** surviving pre-existing He WDs and **`~79.8%`** newly tidally circularized 1RC binaries.
   - Unbiased `SPEC-LRGB` (`N_wide = 882`) → all-`SPEC-RC` (`N_wide = 1,644`, mixing 1RC+2RC) gives **−81.9%** engulfment (`1.418 → 0.257`), **−45.3%** non-circular drop, and **+181.1%** circular surge (`0.156 → 0.440`; **`35.6%`** He-WD share), verified at fixed `ϖ ∈ [0.8, 1.5] mas` (`−80.2%`, `38.0%`), pure `SB1` (`−78.1%`, `33.1%`), and pure 1RC `SPEC-RC OLD` (`−91.9%`, `+479.4%`, `17.3%` He-WD share).
   - Across `P ≈ 1,050 d` (`650–950` vs. `1,250–1,750 d`), circularity plunges **40-fold** in `apogee-rc-DR17` (`42/81 = 51.9%` → `1/78 = 1.3%`, `p = 1.2 × 10⁻¹⁴`), `89/176 (50.6%) → 13/132 (9.8%)` in `SPEC-RC OLD` (`p = 6.8 × 10⁻¹⁵`), and `377/1,088 (34.7%) → 58/1,142 (5.1%)` in `SPEC-RC` (`p = 3.6 × 10⁻⁷⁵`).
   - High-precision (`σ_e < 0.02`, `sig > 30`) trench eccentricities favor a two-component circular-excess (`Exp`, `e_0 = 0.036`, `w = 0.394`) plus eccentric continuum (`Beta`, mean `0.324`) mixture (`ΔBIC = +67.4` CMD RC, `+21.7` `SPEC-RC`, vs. `−12.6` in `SPEC-LRGB`), replicated across pure `Orbital` RC (`29.1% → 5.4%`), pure `SB1` (`41.9% → 13.1%`), matched `(P, K, sig > 30, σ_e < 0.025, |b| > 25°)` (`55.3%` vs. `17.3%`), alias removal (`33.5% → 6.3%`), isotropic `ω` (`R = 0.0053`, `p = 0.97`), and balanced `(ϖ, G, sig, sin i)` (`p = 0.12–0.55`).

3. **`P ≈ 1,050 d` Companion-Mass Sign Crossover (`He WD → CO-WD` Barium Stars) & Nuances:**
   - Across CMD RC and all-`SPEC-RC`, `f(M)/sin³ i` flips sign at `1,050 d`: below `1,050 d`, circular companions are lighter (`0.0246` vs. `0.0530 M_☉`, `p = 1.9 × 10⁻³²` CMD RC; `0.0240` vs. `0.0394`, `p = 5.9 × 10⁻¹²` `SPEC-RC`; note pure 1RC `SPEC-RC OLD` is flat at `p = 0.59` because eccentric CMD/`SPEC-RC` includes heavier 2RC/MS companions); above `1,150 d`, circular companions invert heavier (`0.0590` vs. `0.0350`, `p = 4.9 × 10⁻¹¹` CMD RC; `0.0472` vs. `0.0323`, `p = 0.029` `SPEC-RC`; `Orbital` `0.575` vs. `0.440 M_☉`, `p = 0.049`) and show **`+0.19 dex` s-process cerium enrichment** in raw-non-null DR4 `[Ce/Fe]_calib` (`−0.018`, `N = 44` vs. `−0.206`, `N = 206`, **`p = 5.5 × 10⁻⁴`**; zero-flag 13 `−0.074`, `N = 38` vs. `−0.206`, `p = 7.5 × 10⁻³`; APOGEE `3/21` vs. `1/55 > 0.25`, Fisher `p = 0.062`), marking `0.56–0.65 M_☉` AGB CO-WD Barium stars.

4. **Primary vs. Secondary Red Clump Bifurcation & Fixed-`[M/H]` Controls:**
   - Photometric RC boxes (`M_G ∈ [0.15, 0.75]`, `BP − RP ∈ [1.10, 1.38]`) suffer a `3.7×` metallicity-driven RGB contamination gradient (`13.2%` purity at `[M/H] < −0.35` vs. `48.5%` at `> +0.15`; `54.1%` circ vs. `8.5%` ecc APOGEE-RC purity).
   - In metallicity-unbiased `SPEC-RC` (`4,958`), old primary RC (`|W| > 30 km/s` or `[α/Fe] > +0.12`, `N = 632`) reaches **56.9%** circularity (`66.7%` at `380–650 d`, `0.093` short/wide) vs. **21.9%** (`p = 1.8 × 10⁻²¹`, `0.407` short/wide, `p = 8.3 × 10⁻¹²`) in young thin-disk 2RC-rich stars (`|W| < 12`, `|Z| < 180 pc`, `[α/Fe] < +0.06`, `N = 1,160`). This split holds cleanly at **fixed `[M/H]`** (`[−0.25, +0.05]`: `52.3%` vs. `23.3%`, `p = 1.8 × 10⁻⁸`; `[−0.15, +0.15]`: `46.8%` vs. `17.7%`, `p = 1.4 × 10⁻⁸`) and **`|b| > 20°`** (`60.1%` vs. `31.2%`, `p = 0.034`), with DistMass `M_1` directionally consistent (`53.3%` at `< 1.8 M_☉` vs. `33.3%` at `> 2.0 M_☉`, `p = 0.23`, `N_2RC = 12`). In `apogee-rc-DR17`, periods rise with `[Fe/H]` (`ρ = +0.206`, `p = 2.0 × 10⁻⁴`), shifting circularity from `350–650 d` (`63.3%` vs. `15.4%`, `p = 6.8 × 10⁻³`) to `650–950 d` (`58.3%`).

## Explainer Video

[![Watch the 1:16 silent explainer video](./video/poster.png)](./video/explainer.mp4)

*[Watch / download 1080p silent explainer MP4 (`video/explainer.mp4`, 1:16)](./video/explainer.mp4) · Rendered reproducibly via `python ../tools/explainers/render_explainers.py --project red_giant_tidal_wall`.*

## Repository Contents

| Path | Description |
| --- | --- |
| [paper/rnaas_note.pdf](paper/rnaas_note.pdf) | Compiled 3-page RNAAS-format research note (145-word abstract, 1,479 total words, 1 figure) |
| [paper/rnaas_note.tex](paper/rnaas_note.tex) | LaTeX source (`aastex631` `rnaas` style) |
| [figures/rnaas_figure1.pdf](figures/rnaas_figure1.pdf) | Publication 4-panel figure (`.pdf` and `.png`) |
| [video/explainer.mp4](video/explainer.mp4) | 1080p silent motion-graphics explainer (1:16) and README preview frame ([`video/poster.png`](video/poster.png)) |
| [scripts/01_fetch_gaia_dr4_and_apogee.py](scripts/01_fetch_gaia_dr4_and_apogee.py) | Reproducible ESA *Gaia* DR4 TAP + NOIRLab APOGEE DR17 (with J2017.5→J2000 PM propagation and `aspcapflag`) + SDSS SAS VAC fetcher producing all four deterministic `.csv.gz` tables |
| [scripts/02_analyze_and_make_figure.py](scripts/02_analyze_and_make_figure.py) | 100% offline analysis script generating `data/summary_stats.json` and `figures/rnaas_figure1.{pdf,png}` |
| [data/gaia_dr4_giant_orbits.csv.gz](data/gaia_dr4_giant_orbits.csv.gz) | 71,631 clean *Gaia* DR4 giant `AstroSpectroSB1` + `SB1` orbits joined to `gaia_source`, `ap_rvs`, and `ap_chem` (`cefe_gspspec_calib` masked where raw `cefe_gspspec` is null; `flags_gspspec` preserved) |
| [data/gaia_dr4_pure_orbital.csv.gz](data/gaia_dr4_pure_orbital.csv.gz) | 8,344 independent zero-RV `Orbital` giant orbits (1,034 RC) |
| [data/gaia_dr4_fg_ms_control.csv.gz](data/gaia_dr4_fg_ms_control.csv.gz) | 9,659 F/G main-sequence `AstroSpectroSB1` orbits (8,524 clean controls) |
| [data/apogee_dr17_distmass_xmatch.csv.gz](data/apogee_dr17_distmass_xmatch.csv.gz) | 2,612 APOGEE DR17 × `apogee-rc-DR17` × `APOGEE_DistMass` × APOKASC cross-matched giants enriched with DR4 `flags_gspspec` and cleaned `cefe_gspspec` (online fetcher adds `ap_aspcapflag` filtering when NOIRLab/SDSS SAS is reachable) |
| [data/summary_stats.json](data/summary_stats.json) | Machine-readable record of all statistical tests, two-component mixture fits, and red-team controls |

## Offline Reproduction

```bash
pip install -r requirements.txt
python scripts/02_analyze_and_make_figure.py
```

To re-fetch all raw tables directly from the public ESA *Gaia* DR4 TAP, NOIRLab Astro Data Lab TAP, and SDSS DR17 SAS archives before running the offline analysis:

```bash
python scripts/01_fetch_gaia_dr4_and_apogee.py
python scripts/02_analyze_and_make_figure.py
```

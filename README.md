# Astronomy

Reproducible astronomical catalogs, statistical pipelines, and Research Note drafts built on public *Gaia* DR4, DESI DR1, *Euclid* DR1, NASA *Kepler*, WISE, X-ray, and radio survey data.

> [!NOTE]
> **Status:** All analyses in this repository are exploratory, unreviewed studies created for open scientific exploration and reproducibility. Nothing here has been peer-reviewed or submitted to a journal.

## Projects

*Ordered from highest to lowest overall scientific significance and community impact.*

| Project | Paper | Figure | Video | Data | Scripts | Key Result |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **[gaia-dr4-wide-binary-gravity](./gaia-dr4-wide-binary-gravity/)** | [PDF](./gaia-dr4-wide-binary-gravity/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-wide-binary-gravity/paper/rnaas_note.tex) | [PNG](./gaia-dr4-wide-binary-gravity/figures/rnaas_figure1.png) · [PDF](./gaia-dr4-wide-binary-gravity/figures/rnaas_figure1.pdf) | [MP4](./gaia-dr4-wide-binary-gravity/video/explainer.mp4) | [`data/`](./gaia-dr4-wide-binary-gravity/data/) | [`scripts/`](./gaia-dr4-wide-binary-gravity/scripts/) | DR4 unmasks 62.6%–65.1% of DR3 super-*v*<sub>c</sub> tails (*p* = 1.9 × 10<sup>−79</sup>); 25-yr HGCA flags 55.6% of DR4-clean tails (*p* = 0.013); 17,266 Gold pairs (*d* ≤ 400 pc) exclude QUMOND+EFE at 7.8–9.0σ (7.7σ prior-free 2D; 5.0–6.3σ AQUAL; 3.7σ mass-free quadrupole). |
| **[desi-dr1-fluxcalib-halpha-dipole](./desi-dr1-fluxcalib-halpha-dipole/)** | [PDF](./desi-dr1-fluxcalib-halpha-dipole/paper/rnaas_note.pdf) · [TeX](./desi-dr1-fluxcalib-halpha-dipole/paper/rnaas_note.tex) | [PNG](./desi-dr1-fluxcalib-halpha-dipole/figures/rnaas_figure1.png) · [PDF](./desi-dr1-fluxcalib-halpha-dipole/figures/rnaas_figure1.pdf) | — | [`data/`](./desi-dr1-fluxcalib-halpha-dipole/data/) | [`scripts/`](./desi-dr1-fluxcalib-halpha-dipole/scripts/) | Unmasked 1D-LTE F-star Hα cores carve a −11.1% crater in 48/48 DESI DR1 `FLUXCALIB` petals (*dV* = −140 km s<sup>−1</sup>, *r* = +0.980 with standard-star RV), imprinting a +0.47 Å spurious line on extragalactic spectra (+5.7–6.3σ) and a 21.4σ dipole in DA white dwarfs (+7.7σ via *Gaia* DR4 binaries; null in DB), plus unsubtracted *v*<sub>GR</sub> in published kinematics. |
| **[gaia-dr4-asteroid-slivan-resonance](./gaia-dr4-asteroid-slivan-resonance/)** | [PDF](./gaia-dr4-asteroid-slivan-resonance/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-asteroid-slivan-resonance/paper/rnaas_note.tex) | [PNG](./gaia-dr4-asteroid-slivan-resonance/figures/rnaas_figure1.png) · [PDF](./gaia-dr4-asteroid-slivan-resonance/figures/rnaas_figure1.pdf) | — | [`data/`](./gaia-dr4-asteroid-slivan-resonance/data/) | [`scripts/`](./gaia-dr4-asteroid-slivan-resonance/scripts/) | Detection of Saturn's *s*<sub>6</sub> secular spin–orbit resonance (Cassini State 2) across the middle and outer main belt (*a* ≥ 2.5 AU) in *Gaia* DR4 (28,749 `flags = 0` + 16,162 `flags = 8`): prograde obliquity trapping (*p* = 4.4 × 10<sup>−155</sup>; *f*<sub>trap</sub> = 16.5%–23.4% in `0+8`), fixed-(*P*, *H<sub>G</sub>*) radial rise (+18.55 vs. −0.98° AU<sup>−1</sup>, +8.7σ), 7.6σ resonance line in *Q* (*Q*<sub>peak</sub> = 0.489 ± 0.021 h AU<sup>−3</sup>), +9.55σ/+9.92σ exact 2 × 2 chiral locking at *λ*<sub>C2</sub> = 37.3° (strict BG +6.91σ to +3.87σ; off-res null), 3D mirror breaking (+5.28σ at 10°–15°), 3–11 km YORP window continuing at +2.42σ in *H<sub>G</sub>* = 15.5–17.5, and DR4 `flags = 8` (+4.71σ) / DR3 convex (+6.46σ H1, +6.45σ both-pole H2) replications alongside inner-belt *a* < 2.5 AU `flags = 0` Ret bias & ground/ATLAS null audit. |
| **[gaia-dr4-spin-orbit-tomography](./gaia-dr4-spin-orbit-tomography/)** | [PDF](./gaia-dr4-spin-orbit-tomography/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-spin-orbit-tomography/paper/rnaas_note.tex) | [PNG](./gaia-dr4-spin-orbit-tomography/figures/rnaas_figure1.png) · [PDF](./gaia-dr4-spin-orbit-tomography/figures/rnaas_figure1.pdf) | [MP4](./gaia-dr4-spin-orbit-tomography/video/explainer.mp4) | [`data/`](./gaia-dr4-spin-orbit-tomography/data/) | [`scripts/`](./gaia-dr4-spin-orbit-tomography/scripts/) | 24.0σ 4D-FE starspot spin–orbit alignment across 286,199 *Gaia* MS binaries (4.8σ in 2,298 *Kepler* rotators), 7.0σ eccentricity–obliquity decay, and WD+MS rejuvenation & mass–eccentricity law. |
| **[gaia-dr4-wide-binary-planet-chirality](./gaia-dr4-wide-binary-planet-chirality/)** | [PDF](./gaia-dr4-wide-binary-planet-chirality/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-wide-binary-planet-chirality/paper/rnaas_note.tex) | [PNG](./gaia-dr4-wide-binary-planet-chirality/figures/rnaas_figure1.png) · [PDF](./gaia-dr4-wide-binary-planet-chirality/figures/rnaas_figure1.pdf) | [MP4](./gaia-dr4-wide-binary-planet-chirality/video/explainer.mp4) | [`data/`](./gaia-dr4-wide-binary-planet-chirality/data/) | [`scripts/`](./gaia-dr4-wide-binary-planet-chirality/scripts/) | Cold giant planets (< 23 *M*<sub>Jup</sub>) in 787 bound wide binaries co-revolve prograde at 68.0% unfiltered (72.7% cut, *p* = 6.9 × 10<sup>−6</sup>) past 700 AU before dropping to isotropy in brown dwarfs. |
| **[euclid-dr1-nir-obscured-agn](./euclid-dr1-nir-obscured-agn/)** | [PDF](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.pdf) · [TeX](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.tex) | [PNG](./euclid-dr1-nir-obscured-agn/figures/rnaas_figure1.png) · [PDF](./euclid-dr1-nir-obscured-agn/figures/rnaas_figure1.pdf) | [MP4](./euclid-dr1-nir-obscured-agn/video/explainer.mp4) | [`data/`](./euclid-dr1-nir-obscured-agn/data/) | [`scripts/`](./euclid-dr1-nir-obscured-agn/scripts/) | Red-grism deblending of He I* λ10833 and [Fe II] λ12570 recovers 33 `spe_qso_prob` ≤ 0.003 AGNs (82% externally corroborated) and a 0/11 vs. 9/11 eRASS1 X-ray split (*p* = 2.2 × 10<sup>−4</sup>). |
| **[gaia-dr4-dark-companions](./gaia-dr4-dark-companions/)** | [PDF](./gaia-dr4-dark-companions/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-dark-companions/paper/rnaas_note.tex) | [PNG](./gaia-dr4-dark-companions/figures/rnaas_figure1.png) · [PDF](./gaia-dr4-dark-companions/figures/rnaas_figure1.pdf) | [MP4](./gaia-dr4-dark-companions/video/explainer.mp4) | [`data/`](./gaia-dr4-dark-companions/data/) | [`scripts/`](./gaia-dr4-dark-companions/scripts/) | 103 Tier-1 dark-companion candidates from 9,227 *Gaia* DR4 orbits (blindly recovers 12 DPAC BHs and 5 known NS binaries, leaving 86 uncatalogued candidates). |

## Explainer Videos

Click any preview frame to view or download its 1080p silent H.264 explainer video, rendered directly from the repository catalogs via [`tools/explainers/`](./tools/explainers/):

| Wide-Binary Gravity (*Gaia* DR4) | Starspot Spin–Orbit Tomography (*Gaia* DR4 × *Kepler*) |
| :---: | :---: |
| [![Wide-Binary Gravity Explainer](./gaia-dr4-wide-binary-gravity/video/poster.png)](./gaia-dr4-wide-binary-gravity/video/explainer.mp4) | [![Starspot Spin–Orbit Tomography Explainer](./gaia-dr4-spin-orbit-tomography/video/poster.png)](./gaia-dr4-spin-orbit-tomography/video/explainer.mp4) |
| **Planet Orbital Chirality (*Gaia* DR4)** | **Obscured AGNs (*Euclid* DR1)** |
| [![Planet Chirality Explainer](./gaia-dr4-wide-binary-planet-chirality/video/poster.png)](./gaia-dr4-wide-binary-planet-chirality/video/explainer.mp4) | [![Euclid Obscured AGN Explainer](./euclid-dr1-nir-obscured-agn/video/poster.png)](./euclid-dr1-nir-obscured-agn/video/explainer.mp4) |
| **Dark Companions (*Gaia* DR4)** | |
| [![Dark Companions Explainer](./gaia-dr4-dark-companions/video/poster.png)](./gaia-dr4-dark-companions/video/explainer.mp4) | |

---

## Project Summaries

### 1. Multi-Dataset Low-Acceleration Gravity Test & Hidden-Triple Audit with *Gaia* DR4 ([`gaia-dr4-wide-binary-gravity/`](./gaia-dr4-wide-binary-gravity/))

- **Sample & Method:** Combines all 52,769 isolated El-Badry, Rix & Heintz (2021) main-sequence pairs (*d* ≤ 200 pc) with a zero-overlap 200–400 pc shell (66,180 pairs; **17,266** total DR4 Gold binaries, **2,576** at 5–30 kAU), 239 `resolved_pair_orbit` visual binaries for Keplerian mass calibration (*M*<sub>dyn</sub>/*M*<sub>base</sub> = 1.051 ± 0.017, ±1.62% error), decoupled 25-year *Hipparcos*–*Gaia* accelerations (HGCA, *N* = 147), and ground-based echelle 3D benchmarks (C3PO & Chae 2026).
- **Key Findings:**
  - Across DR3-clean 2–30 kAU pairs, DR4 unmasking surges from core to super-Keplerian tail: **15.4% → 62.6%** (67/107, *p* = 3.7 × 10<sup>−27</sup>; **65.9%** with same-window-class shifts) at *d* ≤ 200 pc, and independently **13.8% → 65.1%** (181/278, *p* = 1.9 × 10<sup>−79</sup>) in 200–400 pc. On pure DR4 velocities, 25-yr HGCA flags climb from **20.7% → 71.4%** (*p* = 2.2 × 10<sup>−7</sup>), and inside strictly DR4-clean pairs (*N* = 67) from **14.0% → 55.6%** (*p* = 0.013), directly measuring the residual *P* ≳ 15 yr triple rate; DR4 also unmasks **35.1%** of C3PO bound pairs and **19.4%** of Chae (2026) (+2 DR4-clean multi-epoch RV binaries).
  - Primary DR4 Gold (*N* = 6,746) recovers *γ* = **1.001 [0.979, 1.025]** at 0.2–2 kAU, collapses the DR3 13–30 kAU (0.21 *a*<sub>0</sub>) surge (1.320) to **1.022 [0.920, 1.150]**, and yields *E*<sub>3</sub> *γ* = **0.972 [0.934, 1.029]** at 5–30 kAU (6.8–7.5σ); disjoint 200–400 pc independently confirms Newton (5.0–6.1σ).
  - Shared-calibration fits across all **2,576** sub-*a*<sub>0</sub> pairs exclude QUMOND+EFE at **7.8–9.0σ** (6.3–8.8σ across *g*<sub>ext</sub> = 1.6–2.2 *a*<sub>0</sub>; **5.0–6.3σ** for conservative AQUAL), confirmed across `[Fe/H]`, mass, and `RUWE < 1.08` splits, prior-free Joint 2D (*ṽ*, *γ*<sub>rv</sub>) fits (**7.7σ**, selecting *α*<sub>e</sub> = 1.0), and a mass-independent Galactic-Center quadrupole test (**0.936 ± 0.053** vs. exact 3D QUMOND 1.129; **3.7σ**).
- **Caveats:** Unresolved *P* ≳ 15 yr triples (directly measured at 14% via HGCA), small-*N* *f*<sub>res</sub> → 0 boundary sensitivity in low-tail subsets, residual 200–400 pc extinction beyond the conservative 0.047 mag slab, and projection.
- **Artifacts:** [Paper PDF](./gaia-dr4-wide-binary-gravity/paper/rnaas_note.pdf) · [Paper TeX](./gaia-dr4-wide-binary-gravity/paper/rnaas_note.tex) · [Figure 1](./gaia-dr4-wide-binary-gravity/figures/rnaas_figure1.png) · [Explainer Video](./gaia-dr4-wide-binary-gravity/video/explainer.mp4) · [DR4 Gold Catalog](./gaia-dr4-wide-binary-gravity/data/dr4_gold_wide_binaries.csv) · [Disjoint 200–400 pc Catalog](./gaia-dr4-wide-binary-gravity/data/disjoint_200_400pc_dr4_gold.csv) · [Project README](./gaia-dr4-wide-binary-gravity/README.md)

### 2. A Galactic-Rotation Hα Flux-Calibration Artifact Across DESI DR1 ([`desi-dr1-fluxcalib-halpha-dipole/`](./desi-dr1-fluxcalib-halpha-dipole/))

- **Sample & Method:** Audits **48** stratified DESI DR1 main-survey `fluxcalib-r` petals across all 10 spectrographs, **12** deep `cframe`+`fluxcalib` exposures with exact `STDSTAR_FIBERMAP` velocities, unbiased extragalactic (`BGS`/`LRG`/`ELG`/`QSO`) `sframe` vs. `cframe` stacks (*N* = 596 across 3 petals), **6,533** clean DA/DB/DBA white dwarfs from Swan et al. (2026), **396** *Gaia* DR4 WD+MS wide binaries, and **15,481** DA white dwarfs in `DESI_DR1_kinematics_1.0.csv.gz`.
- **Key Findings:**
  - Because `desispec/fluxcalibration.py` computes unsmoothed per-pixel throughput without masking Balmer cores, the ~10% non-LTE Hα core deficit of 1D-LTE F-star templates carves a **−11.09%** crater (IQR [−13.21%, −9.58%]) in **48/48 (100%)** petals, tracking petal standard-star velocity (*r* = **+0.980**, *p* = 2.2 × 10<sup>−8</sup>) and Galactic rotation (***dV* = −140.1 ± 18.2 km s<sup>−1</sup>**, −7.7σ; steeper in `dark` −157.6 vs. `bright` −126.0 km s<sup>−1</sup>) and injecting a spurious **+0.467 Å** emission line into DESI DR1 spectra.
  - Unbiased extragalactic stacks prove the artifact directly: flat pre-calibration `sframe` (−0.012 Å) turns into a **+11.09 ± 1.95% (+5.7σ, +0.400 Å)** emission line at −101 km s<sup>−1</sup> (*n*<sub>*V*</sub> = +0.74, *N* = 224), flipping to **+12.80 ± 2.03% (+6.3σ)** at +191 km s<sup>−1</sup> on an opposing petal (*n*<sub>*V*</sub> = −0.70, *N* = 232).
  - In DESI DR1 DA white dwarfs (*N* = 5,505), this drives a **+21.4σ** Galactic-rotation dipole in *RV*<sub>*R*</sub> − *RV*<sub>*B*</sub> (***dV* = +14.81 ± 0.69 km s<sup>−1</sup>**, *p* = 4.8 × 10<sup>−98</sup>; null in pure-He DB *N* = 822 at +3.06 ± 1.56, DA−DB 6.9σ; confirmed at **+7.7σ**, +20.57 ± 2.67 km s<sup>−1</sup> in *Gaia* DR4 WD+MS *RV*<sub>*R*</sub> − *v*<sub>pred</sub>, and **+5.6σ** in published catalog `RV`), matched with zero free parameters by a forward model (+15.23 km s<sup>−1</sup> *n*<sub>*V*</sub>) and removed via high-pass `cframe × FLUXCALIB_hf` (*r* = +0.931).
  - Companion findings: a **12.9σ** cool-DA (< 9.5 kK) Balmer asymmetry persisting in de-artifacted `sframe` pixels, and **zero** *v*<sub>GR</sub> subtraction in `DESI_DR1_kinematics_1.0.csv.gz` (slope **0.9988 ± 0.0032** across *N* = 15,481 DA stars), inflating ultramassive (*M* > 1.0 *M*<sub>☉</sub>) median 3D speeds from **38.7 to 100.8 km s<sup>−1</sup>** and *p*<sub>Halo</sub> > 0.5 from 0.17% to 5.0%.
- **Caveats:** Forward modeling adopts symmetric double-Gaussian Hα approximations; subtle Hβ residuals (−3% to −6%) also exist in `fluxcalib-b` and warrant simultaneous Balmer-core masking in future `desispec` runs.
- **Artifacts:** [Paper PDF](./desi-dr1-fluxcalib-halpha-dipole/paper/rnaas_note.pdf) · [Paper TeX](./desi-dr1-fluxcalib-halpha-dipole/paper/rnaas_note.tex) · [Figure 1](./desi-dr1-fluxcalib-halpha-dipole/figures/rnaas_figure1.png) · [48-Petal Sky Audit](./desi-dr1-fluxcalib-halpha-dipole/data/fluxcalib_sky_audit_48petals.csv) · [Gaia WD+MS Catalog](./desi-dr1-fluxcalib-halpha-dipole/data/desi_wd_x_gaiadr4_wdms.csv) · [Summary Stats](./desi-dr1-fluxcalib-halpha-dipole/data/summary_stats.json) · [Project README](./desi-dr1-fluxcalib-halpha-dipole/README.md)

### 3. Middle and Outer Main-Belt Detection of the *s*<sub>6</sub> Secular Spin–Orbit Resonance (Cassini State 2) in *Gaia* DR4 ([`gaia-dr4-asteroid-slivan-resonance/`](./gaia-dr4-asteroid-slivan-resonance/))

- **Sample & Method:** Analyzes **28,749** clean (`phot_inversion_flags = 0`, alias-free, 2.0 ≤ *a* ≤ 3.5 AU) and **16,162** secondary (`flags = 8`) *Gaia* DR4 main-belt spin inversions (**44,911** combined), strict non-family backgrounds (`BG-Box`, *N* = 15,516; `BG-kNN50`/`25`, *N* = 14,375 / 7,188; plus box ∩ kNN intersections), a four-giant-planet Laplace–Lagrange secular model (*λ*<sub>C2</sub> = 37.31°), and **8,513** external convex models (7,303 *Gaia* DR3 from Ďurech & Hanuš 2023; 1,210 Lowell/WISE and ATLAS from Ďurech et al. 2018, 2020) evaluated with exact 2 × 2 chiral covariance and unbiased mirror-pole weighting.
- **Key Findings:**
  - Prograde spin poles occupy substantially lower ecliptic latitudes than retrograde poles (**59.69° vs. 70.95°**, *p* = 4.4 × 10<sup>−155</sup> in `flags = 0`), implying ***f*<sub>trap</sub> = 16.5%–23.4%** (3,668–5,206 prograde bodies across combined `flags = 0 + 8`, 61.52° vs. 71.26°, *p* = 6.7 × 10<sup>−190</sup>), persisting across all non-family backgrounds (*p* = 3.3 × 10<sup>−73</sup> to 4.0 × 10<sup>−30</sup>).
  - Controlling jointly for *P* ∈ [6, 12] h and *H<sub>G</sub>* ∈ [13.5, 15.0] removes Malmquist/period confounding and isolates a steep prograde radial obliquity rise (**+18.55 ± 1.44° AU<sup>−1</sup>**, *p* = 1.9 × 10<sup>−43</sup>) against flat retrograde slopes (**−0.98 ± 1.74° AU<sup>−1</sup>**, *p* = 0.069; **+8.66σ** chiral difference; `BG-Box` +6.62σ; *a* ≥ 2.5 AU +6.68σ).
  - Across the middle and outer belt (*a* ≥ 2.5 AU), chiral alignment Δ*C*<sub>2</sub> forms a sharp resonance line in *Q* = *P* *a*<sup>−3</sup>(1 − *e*<sup>2</sup>)<sup>−3/2</sup> peaking at ***Q*<sub>peak</sub> = 0.489 ± 0.021 h AU<sup>−3</sup>** (**Δ*χ*<sup>2</sup><sub>flat</sub> = 66.5**, **7.62σ**, *p* = 2.4 × 10<sup>−14</sup>), where *Q* outperforms *X* = *Q* sin\|*β*\| in ablations because wide *H<sub>d</sub>* scatter and DR4 *c*/*a*–\|*β*\| degeneracy wash out sin\|*β*\| scaling across latitude slices.
  - Within *a* ≥ 2.5 AU resonant zones, exact 2 × 2 chiral phase locking reaches **+9.55σ** in *X* ∈ [0.20, 0.55] (*χ*<sup>2</sup> = 96.6, *p* = 1.1 × 10<sup>−21</sup>, 30.7° ± 2.7°) and **+9.92σ** in *Q* ∈ [0.30, 0.75] (*p* = 2.6 × 10<sup>−23</sup>), persists across strict backgrounds (+6.91σ `BG-Box` to +3.87σ `BG-Box ∩ BG-kNN10, i < 15°`), stays null off-resonance (−1.18σ/+0.07σ), breaks 180° mirror symmetry at *i*<sub>ecl</sub> = 10°–15° (**+5.28σ**, selecting State 2 over State 1), spans the 3–11 km YORP window into *H<sub>G</sub>* = 15.5–17.5 (**+2.42σ**), and replicates in DR4 `flags = 8` (**+4.71σ**) and corrected DR3 convex inversions (**+6.46σ** unique H1; **+6.45σ** both-pole H2 at 36.89° ± 4.52°).
- **Caveats:** *Gaia* DR4 `flags = 0` exhibits an inner-belt (*a* < 2.5 AU) chiral null (+0.02σ) driven by a faint retrograde longitude bias (*Z* = 15.13 at 36.2°; recovered in `flags = 8` at +3.15σ), a −7° to −10° DR4 retrograde-induced phase offset, low-\|*β*\| spin-sense flips (23.0% below 20°), and *c*/*a*–\|*β*\| shape degeneracy (*r* = +0.342/+0.388); sparse ground/WISE/ATLAS H2 tests show null phase locking (+0.62σ); and the tables use `extrapolated_mag` (*H<sub>G</sub>*), unmapped integer taxonomy codes, 4-family DPAC proper-element tags, and a 3.0 h period floor.
- **Artifacts:** [Paper PDF](./gaia-dr4-asteroid-slivan-resonance/paper/rnaas_note.pdf) · [Paper TeX](./gaia-dr4-asteroid-slivan-resonance/paper/rnaas_note.tex) · [Figure 1](./gaia-dr4-asteroid-slivan-resonance/figures/rnaas_figure1.png) · [DR4 Main-Belt Spins](./gaia-dr4-asteroid-slivan-resonance/data/gaia_dr4_mainbelt_spins.csv.gz) · [External Cross-Val](./gaia-dr4-asteroid-slivan-resonance/data/external_spin_crossval.csv.gz) · [Summary Stats](./gaia-dr4-asteroid-slivan-resonance/data/summary_stats.json) · [Project README](./gaia-dr4-asteroid-slivan-resonance/README.md)

### 4. Photometric Starspot Spin–Orbit Tomography in *Gaia* DR4 & *Kepler* ([`gaia-dr4-spin-orbit-tomography/`](./gaia-dr4-spin-orbit-tomography/))

- **Sample & Method:** Combines *Gaia* DR4 astrometric inclinations (sin *i*<sub>orb</sub>) with starspot modulation amplitudes (`max_activity_index_g`, *A*<sub>*G*</sub>) across **286,199** eclipse-vetted main-sequence binaries (*P* > 50 d; 1,171 eclipsers removed) using nonparametric 4D fixed effects (6,091 *G* × color × *M*<sub>*G*</sub> × log *P* cells) and HC3 SEs, cross-validated against **2,298** NASA *Kepler* rotators (*S*<sub>ph</sub>, Santos et al. 2021) and **2,604** `strict_sample` post-mass-transfer WD+MS binaries.
- **Key Findings:**
  - *Gaia* spot amplitude scales with sin *i*<sub>orb</sub> at **24.0σ** under 4D fixed effects (*β*<sub>FE</sub> = +0.0713 ± 0.0030, *p* = 1.5 × 10<sup>−127</sup>; linear HC3 +0.0863 ± 0.0031), passing edge-on exclusion (*i* < 74°, *t* = +20.00), combined tiny-wobble (*a*<sub>0</sub> ≤ 1.0 mas) + sin *i* < 0.90 (*t* = +9.53), and null red-giant (*p* = 0.45) controls; *Kepler* *S*<sub>ph</sub> confirms alignment at **4.8σ** (*β* = +0.252 ± 0.052; **3.09×** edge-on enhancement at 50–400 d, *p* = 5.9 × 10<sup>−4</sup>), with overlap Spearman *ρ*(*S*<sub>ph</sub>, *A*<sub>*G*</sub>) = +0.70.
  - Across 279,373 `Orbital` binaries, 4D fixed-effects alignment obeys a **7.0σ eccentricity–obliquity law** (joint sin *i*<sub>orb</sub> × *e* interaction *t* = −6.98, *p* = 2.9 × 10<sup>−12</sup>; +0.110 at *e* < 0.10 → +0.024 at *e* ≥ 0.65, *z* = 5.88), while continuous sin *i*<sub>orb</sub> × log<sub>10</sub> *P* is null (*t* = −0.72) once eccentricity is controlled.
  - WD+MS hosts show **2.59×** magnetic rejuvenation (*p* = 8.0 × 10<sup>−20</sup> circular; 1.96× eccentric), clear net alignment (*N* = 562 rotators: *t* = +4.10; selection-free epoch RMS *N* = 1,622: *t* = +3.61), and a robust 1100–2600 d *M*<sub>WD</sub>–eccentricity anticorrelation (*ρ* = −0.383 in solar hosts, *p* = 1.9 × 10<sup>−14</sup>), whereas differential circular-vs.-eccentric WD+MS realignment is not confirmed across all *G* (*z* = 1.32, *p* = 0.19) or raw epoch RMS (*z* = 0.81, *p* = 0.42).
- **Caveats:** Spot-latitude, noise-floor, and catalog-truncation degeneracies prevent exact *ψ* inversion; bright *G* < 13.5 / 0.45–0.56 *M*<sub>☉</sub> circular WD+MS slopes depend heavily on two sin *i* < 0.10 stars.
- **Artifacts:** [Paper PDF](./gaia-dr4-spin-orbit-tomography/paper/rnaas_note.pdf) · [Paper TeX](./gaia-dr4-spin-orbit-tomography/paper/rnaas_note.tex) · [Figure 1](./gaia-dr4-spin-orbit-tomography/figures/rnaas_figure1.png) · [Explainer Video](./gaia-dr4-spin-orbit-tomography/video/explainer.mp4) · [WD+MS Catalog](./gaia-dr4-spin-orbit-tomography/data/wd_ms_post_mt_spin_orbit.csv) · [Summary Stats](./gaia-dr4-spin-orbit-tomography/data/spin_orbit_summary_stats.json) · [Project README](./gaia-dr4-spin-orbit-tomography/README.md)

### 5. Sky-Plane Co-Revolution of Cold Giant Planets & Wide Stellar Companions ([`gaia-dr4-wide-binary-planet-chirality/`](./gaia-dr4-wide-binary-planet-chirality/))

- **Sample & Method:** Boundary-complete all-sky 240″ search around 5,775 *Gaia* DR4 `strict_sample` substellar/VLM hosts yielding **787** bound wide binaries (*s* ≤ 20,000 AU) and **4,197** bound `nss_resolved_pair` hierarchical triples, using `resolved_pair_orbit` sign calibration (**99.75%**, 394/395) to compare sign(cos *i*<sub>in</sub>) with sky-plane wide-companion revolution sign(*L*<sub>bin,*z*</sub>).
- **Key Findings:**
  - Cold giant planets (< 23 *M*<sub>Jup</sub>, *p*<sub>dark</sub> ≥ 0.80) co-revolve prograde in **68.0%** unfiltered (100/147, *p* = 1.5 × 10<sup>−5</sup>; unbiased ⟨*ψ*⟩ = 58° ± 7°) and **72.7%** after quality cuts (72/99, *p* = 6.9 × 10<sup>−6</sup>; **74.7%** unblended at *ρ* > 2.5″), vs. **49.4%** (2,017/4,081, *p* = 0.47) in unbound field controls and 0/10,000 in host–companion shuffles.
  - Inside 700 AU, planets show both co-revolution (**75.0%** cut) and nodal alignment (|ΔPA| = 27.1°, KS *p* = 9.8 × 10<sup>−3</sup>); beyond 700 AU, nodes phase-mix (46.0°, KS *p* = 1.00) while prograde co-revolution persists at **71.4%** (45/63, *p* = 9.0 × 10<sup>−4</sup>).
  - Across DPAC's 23.1 *M*<sub>Jup</sub> transition, 23–80 *M*<sub>Jup</sub> brown dwarfs drop to isotropy (**52.9%** unfiltered, **56.3%** cut; unfiltered Fisher *p* = 0.0045; multivariable logit *p* = 0.0034) before 80–140 *M*<sub>Jup</sub> stars (**61.2%** cut) and triples (**59.8%** cut) recover modest stellar chirality.
- **Caveats:** Single-epoch projected separations, fixed 2.5 *M*<sub>☉</sub> escape-velocity cuts, smaller counts in 13–23 *M*<sub>Jup</sub> (12/17 cut, 57.7% unfiltered), and softer statistics at *ρ* ≥ 10″ (32/51 = 62.7% cut).
- **Artifacts:** [Paper PDF](./gaia-dr4-wide-binary-planet-chirality/paper/rnaas_note.pdf) · [Paper TeX](./gaia-dr4-wide-binary-planet-chirality/paper/rnaas_note.tex) · [Figure 1](./gaia-dr4-wide-binary-planet-chirality/figures/rnaas_figure1.png) · [Explainer Video](./gaia-dr4-wide-binary-planet-chirality/video/explainer.mp4) · [Wide-Binary Catalog](./gaia-dr4-wide-binary-planet-chirality/data/allsky_substellar_wide_binaries.csv) · [Project README](./gaia-dr4-wide-binary-planet-chirality/README.md)

### 6. Obscured & Intermediate-Type AGNs Missed by *Euclid* DR1 Classification ([`euclid-dr1-nir-obscured-agn/`](./euclid-dr1-nir-obscured-agn/))

- **Sample & Method:** Truncation-free *Euclid* DR1 Deep + Wide census of 24,095 [S III] λ9533 + Paβ galaxies (0.255 ≤ *z* ≤ 0.450) establishing a 15,257-galaxy narrow-line baseline, followed by red-grism pixel vetting and simultaneous He I* + Paγ and [Fe II] λ12570 + Paβ deblending of all 59 `spe_qso_prob` < 0.10 outliers alongside 30 random controls and 12 Type 1 QSOs.
- **Key Findings:**
  - Yields **33 clean `spe_qso_prob` ≤ 0.003 galaxies**: 14 narrow-line Type 2 hosts (deblended He I* / Paβ = 4.42–12.26, median 7.17), 14 broad Type 1.8/1.9 AGNs (median dropping to 2.10 after deblending), and 5 moderate-ratio narrow hosts.
  - **27/33 (82%)** match external AGN catalogs (23 Assef+2018 WISE AGN, 17 *Gaia* DR3 QSO, 4 SIMBAD including PKS 0349−473, 1 NED QSO), **30/33** lacked prior SIMBAD/NED redshifts, and **6/33** are newly identified AGNs (5/6 already supported by eRASS1 X-rays, ASKAP RACS radio, or *W*1 − *W*2 ≥ 0.80).
  - Narrow Type 2 hosts are X-ray silent in eRASS1-DE (**0/11** vs. **9/11** Type 1.8/1.9 AGNs, *p* = 2.2 × 10<sup>−4</sup>) and show elevated deblended [Fe II] / Paβ (median **0.69** vs. 0.38 in 27 clean-fit controls, *p* = 6.9 × 10<sup>−4</sup>; 0.68 in the S/N(Paβ) ≥ 8 subset).
- **Caveats:** NISP *R* ~ 450 spectral resolution, four hosts with bright companions within 5″, and shallow all-sky X-ray/radio sensitivity limits.
- **Artifacts:** [Paper PDF](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.pdf) · [Paper TeX](./euclid-dr1-nir-obscured-agn/paper/rnaas_note.tex) · [Figure 1](./euclid-dr1-nir-obscured-agn/figures/rnaas_figure1.png) · [Explainer Video](./euclid-dr1-nir-obscured-agn/video/explainer.mp4) · [Candidate Catalog](./euclid-dr1-nir-obscured-agn/data/euclid_dr1_vetted_agn.csv) · [Project README](./euclid-dr1-nir-obscured-agn/README.md)

### 7. Dark-Companion Candidates in *Gaia* DR4 Astrometric Orbits ([`gaia-dr4-dark-companions/`](./gaia-dr4-dark-companions/))

- **Sample & Method:** Searches 9,227 high-mass-function *Gaia* DR4 `Orbital` and `AstroSpectroSB1` orbits using empirically verified correlation-vector indexing, parallax zero-point corrections, continuous Pecaut & Mamajek host masses, self-consistent single/twin photocentre dilution checks, and 5″ sky isolation.
- **Key Findings:**
  - **1,170 systems** pass base cuts (1,029 evolved hosts, 55 partial orbits, 5 subluminous hot-subdwarf/stripped-star candidates); **103 Tier-1 systems** remain after CMD, full-orbit, and twin-exclusion cuts.
  - Blindly recovers **12 DPAC DR4 black holes** and **5 El-Badry et al. (2024) neutron-star binaries**, leaving **86 uncatalogued Tier-1 candidates** (median *M*<sub>2</sub> = 1.67 *M*<sub>☉</sub>, max *M*<sub>2,16%</sub> = 2.04 *M*<sub>☉</sub>; none securely above 2.15 *M*<sub>☉</sub>).
  - Epoch-RV and SED diagnostics flag `6129796948571405824` (ΔBIC = 18 ephemeris match **but** a 53.7 km/s RV jump in 1.8 hr indicating a probable inner triple) and model white-dwarf host `WDJ1039+1739` (*M*<sub>2</sub> = 1.58 *M*<sub>☉</sub>, or 2.39 *M*<sub>☉</sub> for an inner double WD; see also Zenodo `10.5281/zenodo.24807017`).
- **Caveats:** Astrometric photocentre tests alone cannot rule out inner compact binaries (WD+WD, NS+WD) or hierarchical triples; all 86 uncatalogued Tier-1 systems require spectroscopic RV follow-up.
- **Artifacts:** [Paper PDF](./gaia-dr4-dark-companions/paper/rnaas_note.pdf) · [Paper TeX](./gaia-dr4-dark-companions/paper/rnaas_note.tex) · [Figure 1](./gaia-dr4-dark-companions/figures/rnaas_figure1.png) · [Explainer Video](./gaia-dr4-dark-companions/video/explainer.mp4) · [Candidate Catalog](./gaia-dr4-dark-companions/data/gaia_dr4_vetted_candidates.csv) · [Project README](./gaia-dr4-dark-companions/README.md)

---

## Repository Layout & Quick Start

Every project directory follows a uniform structure:

```text
<project>/
├── data/             # Vetted CSV/gzipped catalogs, 1D spectra, epoch RVs, JSON summaries
├── figures/          # Summary figures (rnaas_figure1.png, rnaas_figure1.pdf)
├── paper/            # AASTeX 6.3.1 source (rnaas_note.tex) and compiled rnaas_note.pdf
├── scripts/          # End-to-end archive query, modeling, stats, and figure scripts
├── video/            # 1080p silent explainer MP4 and poster.png
├── LICENSE           # Project license and survey attribution notice
├── README.md         # Detailed findings, data dictionary, and reproduction commands
└── requirements.txt  # Python dependencies
```

Shared utilities live under `tools/`:
- [`tools/rnaas_check_and_compile.py`](./tools/rnaas_check_and_compile.py) — RNAAS float/word-count checker and Tectonic TeX compiler
- [`tools/explainers/`](./tools/explainers/) — offline HTML5 Canvas + Playwright + FFmpeg explainer renderer (`render_explainers.py`)

To install dependencies and run offline verification/figure reproduction for any project:

```bash
pip install -r requirements.txt

# Example: regenerate figures and summary stats offline
python gaia-dr4-wide-binary-gravity/scripts/02_make_figure_and_stats.py
python desi-dr1-fluxcalib-halpha-dipole/scripts/02_analyze_and_make_figure.py
python gaia-dr4-asteroid-slivan-resonance/scripts/02_analyze_and_make_figure.py
python gaia-dr4-spin-orbit-tomography/scripts/02_make_figure_and_stats.py
python gaia-dr4-wide-binary-planet-chirality/scripts/02_make_figure_and_stats.py
python euclid-dr1-nir-obscured-agn/scripts/03_make_figure_and_stats.py
python gaia-dr4-dark-companions/scripts/05_reproduce_rnaas_figure.py
```

## Licensing & Citation

- **Software & Scripts:** [MIT License](./LICENSE)
- **Derived Catalogs, Manuscripts, Figures & Videos:** Creative Commons Attribution 4.0 International ([CC-BY-4.0](./LICENSE-DATA)); see [`LICENSE-DATA`](./LICENSE-DATA) for full survey and third-party model attributions.
- **Citation:** See [`CITATION.cff`](./CITATION.cff) or GitHub's *Cite this repository* panel.

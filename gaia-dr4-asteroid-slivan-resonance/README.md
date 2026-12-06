# Belt-Wide Detection of the *s*<sub>6</sub> Secular Spin–Orbit Resonance (Cassini State 2) Across 28,749 Main-Belt Asteroids in *Gaia* DR4

> [!NOTE]
> **Status:** Exploratory, unreviewed analysis created for open scientific exploration and reproducibility. This note has not been peer-reviewed or submitted to a journal.

## Overview

Thermal YORP torques drive small main-belt asteroid spin poles toward asymptotic obliquities (*ε* → 0° or 180°). For oblate **prograde** rotators, solar gravitational torque induces retrograde spin-axis precession at *ψ̇* = −*α* cos *ε* < 0, allowing YORP-decelerated bodies to capture into **Cassini State 2** ("Slivan states") when |*ψ̇*| matches Saturn's fundamental nodal secular frequency |*s*<sub>6</sub>| = 26.345″ yr<sup>−1</sup>. Retrograde rotators (*ψ̇* > 0) cannot resonate with *s*<sub>6</sub> < 0 and evolve unimpeded toward *ε* → 180°. Previously documented primarily in tens of Koronis family members and small inner-belt family samples, this phenomenon is now detected across the entire main asteroid belt using **28,749** clean *Gaia* DR4 spin inversions (`phot_inversion_flags = 0`, 2.0 ≤ *a* ≤ 3.5 AU, excluding ±0.08 h around 3, 6, and 12 h spin aliases).

![Belt-Wide s6 Cassini State 2 Resonance in Gaia DR4](./figures/rnaas_figure1.png)

## Key Quantitative Findings

| Diagnostic | Sample / Slice | Measurement | Significance |
| :--- | :--- | :--- | :--- |
| **Belt-wide obliquity split** | All DR4 clean (*N* = 28,749: 14,913 Pro / 13,836 Ret) | Med \|*β*\| = **59.69°** vs. **70.95°** (Δ = −11.26°; 28.1% vs. 42.6% at ≥ 75°) | *p* = **4.4 × 10<sup>−155</sup>** |
| **Trapped prograde fraction** | Excess at \|*β*\| < 65° / resonance box | *f*<sub>trap</sub> = **19.7%–27.0%** (~2,940–4,020 prograde asteroids) | — |
| **Strict non-family background** | 16 family boxes masked (*N* = 15,516) / k-NN 50% (*N* = 14,375) / k-NN 25% (*N* = 7,188) | Med \|*β*\| = 60.19° vs. 70.47° (BG-Box) | *p* = **3.3 × 10<sup>−73</sup>** / **1.1 × 10<sup>−71</sup>** / **4.0 × 10<sup>−30</sup>** |
| **Prograde-only Keplerian radial law** | \|*β*\| vs. semi-major axis *a* (2.0–3.5 AU) | Pro: **+6.31 ± 0.60° AU<sup>−1</sup>** (*ρ* = +0.0937) vs. Ret: flat (*ρ* = +0.0104) | Pro *p* = **2.0 × 10<sup>−30</sup>**; Ret *p* = **0.22** (null) |
| **Keplerian *P*<sub>res</sub> ∝ *a*<sup>3</sup> scaling** | Cassini-2 prograde across Inner / Mid / Outer belt | Med *P* = **7.40 h** → **11.44 h** → **15.93 h** (2.15×; *X* ≈ 0.37–0.44) | — |
| **Triaxial precession-rate peak** | \|*ψ̇*\| = *K*<sub>*α*</sub> *H*<sub>*d*</sub> *X* vs. \|*s*<sub>6</sub>\| = 26.345″ yr<sup>−1</sup> | Pro/Ret = **1.362** in [24, 32)″ yr<sup>−1</sup> → **0.668** across 100–300″ yr<sup>−1</sup> | — |
| **Shape-free resonance line (*X*)** | Log-Gaussian fit to chiral Δ*C*<sub>2</sub> across *X* ∈ [0.08, 2.50] h AU<sup>−3</sup> | *X*<sub>peak</sub> = **0.3602 ± 0.0155** h AU<sup>−3</sup> → **⟨*H*<sub>*d*</sub>⟩ = 0.330 ± 0.014** (DR4 shape med: 0.338) | Δ*χ*<sup>2</sup> = **115.5** (**10.7σ**; *χ*<sup>2</sup>/dof = 12.0/17) |
| **Zero-free-parameter Cassini State 2** | Theory *λ*<sub>C2</sub> = **37.31°** (4-planet Laplace–Lagrange, J2018); *X* ∈ [0.20, 0.55] | Chiral *H*<sub>2</sub> *χ*<sup>2</sup> = **125.9** (+10.4σ); *H*<sub>1</sub> *χ*<sup>2</sup> = **80.4** (+8.8σ); BG-Box *H*<sub>2</sub> **+6.2σ** | *p* = **4.7 × 10<sup>−28</sup>** (*H*<sub>2</sub>); **1.9 × 10<sup>−9</sup>** (BG-Box) |
| **Off-resonance null control** | *X* > 0.75 h AU<sup>−3</sup> (*N* = 8,560: 3,928 Pro / 4,632 Ret) | Chiral Δ*C*<sub>1</sub> = +0.001 (+0.1σ), Δ*C*<sub>2</sub> = +0.012 (+0.8σ) | *p* = **0.54** / **0.09** (strict null) |
| **3D mirror breaking vs. *i*<sub>ecl</sub>** | *i*<sub>ecl</sub> = 0°–3° → 10°–15° → >15° (*X* ∈ [0.20, 0.55], \|*β*\| = 20°–65°) | Pro *H*<sub>1</sub>: 0.130 → **0.284** (matching *H*<sub>2</sub> = 0.290; chiral *H*<sub>1</sub> = **37.3 ± 10.2°**, +5.5σ) → 0.017; own-node *λ* − Ω null (*Z* = 0.004) | Proves State 2 (37.3°) over State 1 (217.3°) |
| **YORP timescale size window** | Chiral Δ*C*<sub>2</sub> vs. *H* (*τ*<sub>YORP</sub> ∝ *D*<sup>2</sup>) | *H* < 11.5: +0.087 (+0.9σ) → *H* = 12.5–15.5 (3–10 km): **+0.379, +0.222, +0.168** (+4.7–5.2σ) → *H* > 15.5: +0.008 (+0.2σ) | — |
| **Replication 1: DR4 `flags = 8`** | Separate *Gaia* DR4 split (*N* = 16,162) | Obliquity split *p* = **8.5 × 10<sup>−34</sup>**; *s*<sub>6</sub> chiral *H*<sub>2</sub> at **36.0 ± 6.1°** (+4.7σ; off-res +0.9σ) | *p* = **1.5 × 10<sup>−5</sup>** |
| **Replication 2: DR3 convex models** | Ďurech & Hanuš (2023, *N* = 7,303; 97.7% period & 97.3% spin-sense match) | Obliquity split *p* = **1.0 × 10<sup>−81</sup>**; chiral *H*<sub>1</sub> **38.2 ± 4.7°** (+11.6σ), *H*<sub>2</sub> **37.5 ± 4.5°** (+6.5σ); off-res +0.2σ | *p* = **3.0 × 10<sup>−30</sup>** (*H*<sub>1</sub>); **8.6 × 10<sup>−10</sup>** (*H*<sub>2</sub>) |
| **Replication 3: Non-*Gaia* ground/WISE/ATLAS** | Ďurech et al. (2018, 2020; *N* = 1,210; 94.4% period & 93.2% spin-sense match) | Obliquity split *p* = **2.0 × 10<sup>−3</sup>**; *H* ≥ 12 chiral Δ*C*<sub>1</sub> = +0.133 ± 0.069 (+1.9σ) | Consistent amplitude |

## Artifacts & Data Dictionary

- **Manuscript:** [`paper/rnaas_note.pdf`](./paper/rnaas_note.pdf) · [`paper/rnaas_note.tex`](./paper/rnaas_note.tex)
- **Figure:** [`figures/rnaas_figure1.png`](./figures/rnaas_figure1.png) · [`figures/rnaas_figure1.pdf`](./figures/rnaas_figure1.pdf)
- **Offline Data (`data/`):**
  - [`gaia_dr4_mainbelt_spins.csv.gz`](./data/gaia_dr4_mainbelt_spins.csv.gz) — 28,749 clean (`phot_inversion_flags = 0`, alias-filtered) *Gaia* DR4 main-belt asteroids with J2000 ecliptic osculating elements `(a_osc, e_osc, i_ecl, om_ecl)` transformed from ICRS `h_state_vector`, triaxial ratios `(ba_ratio, ca_ratio)`, taxonomic class, signed `spin_period`, and ecliptic `(pole_long, pole_lat)`.
  - [`gaia_dr4_flags8_replication.csv.gz`](./data/gaia_dr4_flags8_replication.csv.gz) — 16,162 separate `phot_inversion_flags = 8` *Gaia* DR4 main-belt asteroids for internal replication.
  - [`external_spin_crossval.csv.gz`](./data/external_spin_crossval.csv.gz) — 8,513 cross-matched external spin models from Ďurech & Hanuš (2023, VizieR `J/A+A/675/A24`), Ďurech et al. (2018, `J/A+A/617/A57`), and Ďurech et al. (2020, `J/A+A/643/A59`).
  - [`summary_stats.json`](./data/summary_stats.json) — machine-readable dump of all statistics, Laplace–Lagrange predictions, log-Gaussian resonance fits, bootstrap uncertainties, and external cross-validation metrics.

## Reproduction

```bash
pip install -r requirements.txt

# 1. Offline reproduction of all statistics, summary_stats.json, and Figure 1 (no network required)
python scripts/02_analyze_and_make_figure.py

# 2. Optional: re-fetch raw tables from ESA Gaia DR4 TAP and VizieR
python scripts/01_fetch_and_build_tables.py
```

## Caveats

- *Gaia* DR4's genetic-algorithm photometric inversion imposes a 3.0 h lower period search floor (`min |P| = 3.0003 h`), excludes fast rubble-pile spin-barrier rotators below 3 h, and exhibits ~3–7% prograde/retrograde sign flips relative to convex inversions that mildly dilute measured chiral amplitudes.
- Osculating ecliptic orbital elements (`|a_osc − a_p| ≈ 0.001 AU`, `|sin i_ecl − sin i_p| ≈ 0.014`) are used for belt-wide family masking across all 28,749 bodies because DPAC's `asteroid_family_proper_elements` covers only a subset of numbered asteroids; generous family bounding boxes and nonparametric 3D k-NN density stripping confirm complete invariance to family membership.
- Code is licensed under the [MIT License](./LICENSE); derived catalogs, manuscript, and figures are released under CC-BY-4.0 (see top-level `LICENSE-DATA`).

# Astronomy

> **Status:** Exploratory, AI-assisted data-mining pipelines and unreviewed draft writeups. Nothing here has been peer-reviewed or submitted to a journal.

This repo holds reproducible pipelines, vetted CSV catalogs, figures, and draft papers built on top of public 2026 astronomy data releases (primarily *Gaia* DR4, plus *GALEX*, ZTF, and NEOWISE). Each project lives in its own self-contained folder with the scripts, cached data, and compiled PDF needed to audit or reproduce the result end-to-end.

## Projects

| Project | Paper | Code | Data | Bottom Line |
| :--- | :--- | :--- | :--- | :--- |
| **[gaia-dr4-dark-companions](./gaia-dr4-dark-companions/)** | [PDF](./gaia-dr4-dark-companions/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-dark-companions/paper/rnaas_note.tex) | [`src/`](./gaia-dr4-dark-companions/src/) | [Candidates](./gaia-dr4-dark-companions/catalogs/gaia_dr4_vetted_candidates.csv) · [Audit](./gaia-dr4-dark-companions/AUDIT_REMEDIATION.md) | **Corrected after audit.** Draft's 86 retracted (wrong correlation-matrix order). Rerun: 108 Tier-1 candidates, including 12 known DPAC black holes and 5 known neutron-star binaries; 91 uncatalogued, 1 above 2.15 M☉. |
| **[gaia-dr4-wd-accretion-spin-orbit](./gaia-dr4-wd-accretion-spin-orbit/)** | [PDF](./gaia-dr4-wd-accretion-spin-orbit/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-wd-accretion-spin-orbit/paper/rnaas_note.tex) | [Scripts](./gaia-dr4-wd-accretion-spin-orbit/) | [FUV-excess binaries](./gaia-dr4-wd-accretion-spin-orbit/catalog_fuv_confirmed_wd_ms_binaries.csv) · [Audit](./gaia-dr4-wd-accretion-spin-orbit/AUDIT_REMEDIATION.md) | **Null result after audit.** The 7σ WD spin–orbit alignment is retracted; it came from luminous companions. FUV-excess hosts do rotate faster than matched controls (cause open). |
| **[gaia-dr4-wd-planetary-debris](./gaia-dr4-wd-planetary-debris/)** | [PDF](./gaia-dr4-wd-planetary-debris/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-wd-planetary-debris/paper/rnaas_note.tex) | [`scripts/`](./gaia-dr4-wd-planetary-debris/scripts/) | [Candidates](./gaia-dr4-wd-planetary-debris/data/wd_dipper_candidates_nominal.csv) · [Audit](./gaia-dr4-wd-planetary-debris/AUDIT_REMEDIATION.md) | **Downgraded after audit.** 5 WD dipper candidates; debris interpretation, ZTF transits and dust masses withdrawn. WD J0738−2025 has faded 0.21 mag since 2023. |
| **[gaia-dr4-dusty-dimming-star](./gaia-dr4-dusty-dimming-star/)** | [PDF](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.pdf) · [TeX](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.tex) | [`scripts/`](./gaia-dr4-dusty-dimming-star/scripts/) | [Candidates](./gaia-dr4-dusty-dimming-star/data/three_obscuration_stars_gaia_dr4.csv) | Uncatalogued star at b = −30° with 3.4 mag Gaia fades, a second 1.4–2.3 mag ZTF event in 2022, and a 0.21 mag NEOWISE W2 brightening (5.9σ vs. field stars). |

---

## Project Summaries

### Red-team audit (2026-12-05)

An external red-team audit of projects 1–3 found coding, statistical and reproducibility errors. Each of those projects now has an `AUDIT_REMEDIATION.md` that lists every finding, what was checked, and whether each claim was kept, downgraded or retracted. All three pipelines now rerun from raw archive queries.

### 1. Sub-6 M☉ Dark Companions in *Gaia* DR4 ([`gaia-dr4-dark-companions/`](./gaia-dr4-dark-companions/))
- **What went wrong:** the draft read DR4's orbital correlation vector in the wrong parameter order. The verified `Orbital` layout is `ra, dec, ϖ, μα, μδ, a₀, ω, Ω, i, e, P, T₀`. With that fixed, plus the parallax zero point and continuous host masses, 50 of the draft's 86 candidates drop below 1.38 M☉. The draft also claimed RV coverage that didn't exist (8/86 have RVs, not 96) and listed mass-gap objects that no longer qualify.
- **Now:** an end-to-end search of 9,227 orbits gives 108 Tier-1 candidates. Blind checks recover 12 DPAC black holes and 5 El-Badry et al. (2024) neutron stars.

### 2. White-Dwarf Spin–Orbit Alignment ([`gaia-dr4-wd-accretion-spin-orbit/`](./gaia-dr4-wd-accretion-spin-orbit/))
- **What went wrong:** the sample was an arbitrary `TOP 25000` subset, the UV calibration was quantised, and luminous double-lined companions contaminated it.
- **Now:** on the complete 107,393-orbit parent sample, the 54 cleanest WD+F/A candidates show ρ = −0.01. Ordinary circular F binaries are aligned whether or not a WD is present (already known).

### 3. White Dwarfs with Deep Gaia Dips ([`gaia-dr4-wd-planetary-debris/`](./gaia-dr4-wd-planetary-debris/))
- **What went wrong:** the Abbe null assumed even 44 d spacing, the ZTF transits were shallow-exposure noise, and the brown-dwarf limits were overstated.
- **Now:** using Gaia's real scan-law times, a single CV-like low state explains most of the candidates. They remain candidates needing spectroscopy.

### 4. A High-Latitude Star with Recurrent Deep Dimming ([`gaia-dr4-dusty-dimming-star/`](./gaia-dr4-dusty-dimming-star/))
- **Goal:** Find stars that fade by several magnitudes in all three *Gaia* bands (like Boyajian's star, VVV-WIT-08, or ASASSN-21qj), then check other surveys to rule out artifacts.
- **Pipeline:** All-sky `gaiadr4.vari_summary` search (> 65% drop in G, BP and RP, coherent between BP and RP). The results are then checked against SIMBAD, ZTF and NEOWISE, including a same-field control-star test for the infrared trend.
- **Output:** `Gaia DR4 6847340813826419200` (d ≈ 4 kpc, 2 kpc below the plane): 3.4 mag dust-reddened fades in *Gaia*, a second 1.4–2.3 mag event in ZTF 2022, and a steady 0.21 mag W2 brightening with flat W1. Two weaker candidates are listed.
- **Key links:** [Draft PDF](./gaia-dr4-dusty-dimming-star/paper/rnaas_note.pdf) · [Main Figure](./gaia-dr4-dusty-dimming-star/figures/rnaas_figure1.png) · [Project README](./gaia-dr4-dusty-dimming-star/README.md)

---

## Layout & Reproducibility

Every project directory follows the same pattern:
- `paper/` — AASTeX 6.3.1 source (`rnaas_note.tex`) and compiled `rnaas_note.pdf`
- `figures/` — publication-ready PNG/PDF plots
- `catalogs/` or `data/` — vetted CSVs and summary JSON posteriors
- `src/` or numbered `01_...py`–`05_...py` scripts — end-to-end query, vetting, modeling, and figure generation

See each project's own `README.md` for exact dependencies and run commands.

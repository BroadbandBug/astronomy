# Astronomy Research & Reproducibility Packages

> **Note:** This repository contains exploratory, unreviewed, AI-assisted archival astrophysics analyses and draft manuscripts. Nothing here has been peer-reviewed or submitted to a journal.

Code, vetted machine-readable catalogs, raw epoch verification datasets, and manuscript sources for archival astrophysics studies.

## Contents

- **[`gaia-dr4-dark-companions/`](./gaia-dr4-dark-companions/)** — Companion repository for *"A Vetted Catalog of 86 Sub-$6\,M_\odot$ Dark-Companion Binary Candidates in Gaia DR4 with Raw Epoch Radial-Velocity Confirmations"* (*RNAAS*, 2026). Includes end-to-end ADQL mining & covariance vetting code (`src/`), the 86-system and 32-system Tier-1 catalogs (`catalogs/`), raw *Gaia* DR4 epoch RVs & Montreal DA white-dwarf cooling grids (`data_epochs/`), offline figure reproduction (`figures/`), and AASTeX 6.3.1 source (`paper/`).
- **[`gaia-dr4-wd-accretion-spin-orbit/`](./gaia-dr4-wd-accretion-spin-orbit/)** — Reproducibility package and catalog ($N = 337$ FUV-confirmed WD + MS wide binaries) for *"Accretion-Torqued 3D Spin–Orbit Alignment and a Kraft-Break Gyrochronological Dichotomy in Wide Gaia DR4 + GALEX White-Dwarf Binaries"*. Includes ESAC TAP + *GALEX* AIS dataset construction, Red-Team control suite & Montreal DA cooling-track SED fits, CUDA GPU hierarchical 3D Fisher-obliquity inference (`CuPy`), summary posteriors (`data/`), publication figures (`figures/`), and compiled AASTeX 6.3.1 *RNAAS* manuscript (`paper/`).

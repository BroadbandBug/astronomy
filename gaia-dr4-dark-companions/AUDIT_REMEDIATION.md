# Red-team audit and remediation: `gaia-dr4-dark-companions`

> Exploratory, unreviewed analysis. This file lists each finding from the external red-team brief (2026-12-05), what we checked, what we changed, and what happened to each claim.

## Outcome

| Draft claim | Status | Why |
|---|---|---|
| 86 vetted sub-6 M☉ dark companions (77 new) | **Retracted / replaced** | With the correct correlation order, the parallax zero point and a continuous host-mass relation, 50/86 fall below M₂,16% = 1.38. 35 survive the rebuilt vetting. |
| 32 Tier-1 flagships (3 RV-locked, 29 "MS-triple-proof") | **Replaced** | The new Tier 1 has 108 systems: 12 DPAC BHs, 5 El-Badry+2024 NSs and 91 others. 31 of the draft's systems are in it. |
| 6 lower-mass-gap candidates (2.15–5 M☉) | **Retracted** | Corrected M₂,16% for all six is 1.52–1.92. Only one new Tier-1 system has M₂,16% > 2.15. |
| "4,571 RVs across 96 targets", "100% epoch RV verification" | **Retracted** | 8/86 have any RVs (100 in total). |
| Flagship 6902164937487256192, M₂ = 1.63, ΔBIC = +219 | **Retracted as flagship** | Corrected M₂,16% = 1.377 (fails the cut). There is an 89 km/s RV jump within one day. The TESS data are only two QLP sectors, which cannot test 72 d variability. |
| 5592239632074614528 RV-locked (ΔBIC = +25) | **Retracted** | Corrected M₂,16% = 1.354 (fails). |
| 6129796948571405824 RV-locked | **Kept, downgraded** | Tier 1 (M₂,16% = 1.49). Locked K₁ = 16.5 ± 3.6 vs 19.3 predicted; ΔBIC = 17.7 after χ²_ν = 2.4 scaling. One 54 km/s RV pair within a day lies inside 5σ. |
| WDJ1039+1739, M₂ = 1.60 (+0.23/−0.19) | **Kept, borderline** | Correct indices, zero point and coupled m₁–ϖ give 1.58 (+0.20/−0.17), P(>1.38) = 0.89. An inner DA+DA pair would give 2.39. |
| 5556237944880786816 Tier-2 | **Flagged** | Still passes the astrometric cuts (Tier 1 now), but its 11 RVs give K₁ = 15 ± 18 km/s. Not RV-confirmed. |

## Item-by-item

| Brief item | Verified? | Action |
|---|---|---|
| C1, scrambled correlation indexing | **Confirmed that the draft was wrong. The brief's proposed fix (a₀ = index 7) is also wrong.** Over 1,500 DR4 `Orbital` solutions: corr(6,11) = +1.00 for e < 0.08 (ω–T₀); corr(6,7) = −0.93/+0.93 for face-on prograde/retrograde (ω–Ω); corr(5,8) flips sign the same way (a₀–i); corr(5,10) = +0.69 for P > 1500 d (a₀–P). Layout: `ra, dec, ϖ, μα, μδ, a₀, ω, Ω, i, e, P, T₀`. `AstroSpectroSB1` (14×14): a₀ = 5, ω = 6, Ω = 7, i = 8, e = 11, P = 12, T₀ = 13. `OrbitalAlternative` (18×18) is unverified and excluded. | `src/verify_correlation_order.py` added. `orbit_physics.CORR_INDEX` used everywhere. Figure 1C draws use the correct mapping. All masses recomputed. |
| C2, false RV coverage | Confirmed (8/86, 100 RVs) | Text corrected. Coverage is reported per system. |
| C3, omitted TESS variability on 6902164937487256192 | Partly confirmed. There are only two QLP sectors and no SPOC product, so there is no CROWDSAP. Sector 54 QLP flux is unusable (rms ≈ 960%); sector 92 has 33 ppt phase-binned p2p within a single 27 d window. Gaia neighbours within 63″ add 19% of the target's G flux. | `step3b_tess_audit.py`. The system is no longer described as photometrically quiet. It fails the mass cut anyway. |
| C4, unreproducible / bypassed vetting | Confirmed (`step2.main()` only printed the packaged CSV; `.fillna(0)` on IPD/RUWE; two queried tables don't exist in DR4) | `step1` mines from the archive. `step2.main()` runs every cut, with no fills, plus real 5″/30″ neighbour queries and `dr3_neighbourhood` counterparts. |
| M1, discontinuous m^4.5 G-band law; mixing G-band and bolometric | Confirmed | Continuous Pecaut & Mamajek M_G(M). Luminous companions are excluded with a photocentre-consistent (AMRF-style) solve for a single companion and for an inner twin. None of the four named Tier-1C systems survives. |
| M2, "mass-gap" with M₂,16% < 2.15 | Confirmed | Regimes now use M₂,16%. "Heavy NS / overlap" is used when only the median exceeds 2.15. |
| M3, unscaled ΔBIC, RV jumps, contradictory Tier-2 | Confirmed | `step3`: ΔBIC and σ(K₁) scaled by √χ²_ν. Short-timescale jumps reported. 5556237944880786816 flagged as not confirmed. |
| M4, transit_id → time | Confirmed (formula gave ~4e12 d) | `transit_id_to_tcb`: OBMT = (id >> 5) × 50 ns, mapped to TCB with `gaiadr4.commanded_scan_law`. WDJ1039 file regenerated (stored times were already within 83 s). |
| M5, partial orbits, M-dwarf masses, evolved hosts | Confirmed | P > 2010 d flagged `partial_orbit` and kept out of Tier 1 (55 systems). Hosts > 1 mag above the MS are flagged `evolved` (1,029) and kept out of Tier 1. M-dwarf masses come from the continuous relation (2820326936759269760: 0.38 M☉). 5449026524561550464 and 3200647944384063616 no longer pass. |
| M6, minor | Confirmed | β is now F₂/(F₁+F₂) in the photocentre test. Dead `M2_val` code removed. WD MC couples m₁ to ϖ. MC sample count is 12,000 throughout (30,000 for the coupled WD run). "AstroSpectroSB1" catalog claim removed. Spelling corrected from "Savonje" to "Savonije". |
| Global 1, no `.fillna` on quality flags | Confirmed | Missing values fail (`step2`). |
| Global 2, reproducibility | Confirmed | Every number in the note is printed by `step2`, `step2b`, `step3`, `step4` or `step5`. |

## Caveats that remain

- Raw epoch RVs come from an earlier Gaia@AIP download (the AIP TAP returned HTTP 502 during remediation). They are not re-queried here.
- Inner compact pairs (WD+WD, NS+WD) are not excluded by any test here. Every candidate needs spectroscopic RV follow-up.
- The Shahaf et al. (2023, 2024) and Nelemans et al. (2026) literature cross-matches from the draft are not reproduced, because their source lists are not in this repository.

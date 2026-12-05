# Red-team audit and remediation: `gaia-dr4-wd-planetary-debris`

> Exploratory, unreviewed analysis. This file lists each finding from the external red-team brief (2026-12-05), what we checked, what we changed, and what happened to each claim.

## Outcome

| Draft claim | Status | Why |
|---|---|---|
| Five new WDs with multi-month planetary-debris obscurations | **Downgraded to "dipper candidates"** | No epoch photometry could be inspected. A CV or polar low state is not excluded for any of them (single-low-state null p = 0.11–0.81 for four; 3×10⁻⁴ for WD J0738−2025). |
| ZTF transits of WD J0551−1230 (4.1σ) | **Retracted** | 16/17 \|σ\| > 3 outliers are in shallow exposures (hypergeometric p = 1.9×10⁻¹⁰). 16 are brightenings. No fading outlier remains in deep exposures. |
| Abbe p = 4×10⁻⁶ / 1.9×10⁻⁴ vs eclipses | **Replaced** | On real scan-law times, independent short eclipses are still excluded (p < 2×10⁻⁵ each). Day-timescale dips (p ≤ 0.007) are not significant after 32,385 trials. A single low state is not excluded. |
| "4/4 canonical benchmarks blindly recovered", "100% sky-complete" | **Retracted** | 4 of 7 resolvable known debris WDs are recovered. WD 1054−226 and SBSS 1232+563 fail the cuts; ZTF J0923+4236 passes only a looser version. |
| unWISE excludes L5 companions for all five | **Retracted** | Excluded only for WD J0551−1230 and WD J0954−4540. Types up to L3 are excluded for the other three. Survey-typical depths, not per-position limits. |
| WD J0738−2025: 2019 gray dip + ongoing 2023–25 obscuration | **2019 dip retracted; 2023+ fading kept** | Check-star-calibrated ZTF r: 2019 = +0.03 ± 0.08; 2023 = +0.215 ± 0.042, 2024 = +0.214 ± 0.038 (vs 2018 −0.056 ± 0.021). |
| WD J2239+6655 "decade-scale clearing" (DR2→DR3→DR4 means) | **Retracted** | These are nested cumulative means. The ZTF light curve is flat over 1,360 epochs. |
| M_dust ≳ (1.4–3.4)×10¹⁸ g | **Withdrawn** | No script produced it; it used f instead of τ and assumed a 60 d non-repeating stream. Gaia gives no episode durations without epoch data. The column is removed from the CSVs. |
| WD J0954−4540 SDE = 13.61; WD J0738−2025 FAP = 1.5×10⁻¹² | **Withdrawn** | No script in the repository produced them. |

## Item-by-item

| Brief item | Verified? | Action |
|---|---|---|
| C1, WD J0551−1230 shallow-exposure transits; 35th-percentile baseline | **Confirmed** on a fresh IRSA download (549 check-star-calibrated epochs). | Median baseline, limitmag split, and symmetric outlier counts in `02`. Claim retracted. |
| C2, strawman Abbe null; polar scan bursts; CV low states; single-trial p | **Confirmed.** Real times: 64–92% of transits within 2 d of another (WD J0646−7107 at β = −83.8°: 91 transits in FOV-pair bursts about 30 d apart). | Times reconstructed from `gaiadr4.commanded_scan_law`. Three nulls, N/[2(N−1)] prefactor, ×32,385 trial correction (`02`, Fig. 1A,B). |
| C3, no epoch light curves; missing blend/excess checks; `.fillna(0)` | Confirmed. DR4 epoch photometry is **still unobtainable**: the ESAC data server resets every DataLink/EPOCH_PHOTOMETRY request, and neither the ARI nor the AIP mirror hosts it. DR4 does not publish `phot_bp_rp_excess_factor`. | Flags re-queried with no fills: RUWE 0.97–1.03 and astrometric_excess_noise 0 for all five. BP/RP blended-transit fractions: **WD J0646−7107 has every BP/RP transit blended**; the others have 0. All five are called candidates, and CV/polar low states are explicitly not excluded. |
| C4, unWISE L5 exclusion false for 3/5 | **Confirmed** | Per-target exclusion computed from distance (`02`). Text corrected. The draft's Figure 1D (with its Vega/AB offset) is replaced. |
| M1, unbacked dust mass | Confirmed | Withdrawn (see above). |
| M2, benchmark cherry-picking and cut tuning | **Confirmed** | `01` writes `cut_sensitivity.csv`. WD J0738−2025 drops at iqr < 0.108, std/err > 4.95 or G ≤ 19.6; WD J2239+6655 drops at std/err > 4.95. The known-debris recovery test is in `02`. WD J1013−0427 and ZTF J0347−1802 could not be resolved by name and are reported as such. |
| M3, WD J0738−2025 uncalibrated ZTF; 2019 dip unsupported | **Confirmed** | IRSA timed out, so the SNAD mirror was used: 4 check stars, per-epoch zero points, bootstrap seasonal errors. Only r had enough calibrated epochs. |
| M4, reproducibility / figure-text discrepancies | Confirmed | `01` and `02` run every reported step. `astrometric_matched_transits ≥ 25` is now in the note. `gpu_abbe_and_sed_summary.json` (empty `ps1_ab`/`vhs_vega`) is removed. J2239 "clearing" withdrawn. |
| Global 1–3 | Confirmed | No fills on quality columns, every number comes from a script, and trial counts are stated. |

## Remaining limitations

- Without Gaia DR4 epoch photometry, the dip depths and durations come only from `vari_summary` order statistics.
- The ZTF light curves for WD J0738−2025 and WD J2239+6655 come from the SNAD mirror. It has no `limitmag`, so "shallow" is approximated as magerr > 1.5× the median.
- unWISE limits are survey-typical 5σ depths, not measured at each position.

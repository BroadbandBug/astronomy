# 3D Orbital Architecture and Outer-Separation Bifurcation of Compact Eclipsing-Binary Triples in <i>Gaia</i> DR4

> **Exploratory, unreviewed research note.** Public ESA *Gaia* DR4, NASA TESS, and *Kepler* archive analysis mapping the 3D outer-orbit inclinations and outer-separation architecture of compact eclipsing-binary (EB) hierarchical triples across 0.4–5 AU, 5–400 AU, and > 500 AU.

![Gaia DR4 3D orbital architecture and separation bifurcation of compact eclipsing-binary triples](figures/rnaas_figure1.png)

## Key Findings

Combining five deterministic, public archive tables—**11,363** *Gaia* DR4 `vari_eclipsing_binary × nss_two_body_orbit` matches (`flags = 0`, `Orbital` + `AstroSpectroSB1`, including **5,034** with physical `NSS EclipsingBinary` inner inclination `i_in` and **6,338** with `ap_rvs` spectroscopy; **4,503** clean pure-`Orbital` triples with `P_out / P_in > 10`, non-harmonic, `sig > 12`, `P_out ∈ [60, 2,600] d`, **1,912** dual-`i_in`, plus **168** clean `AstroSpectroSB1` triples), **28,219** volume- and color-controlled bright parent EBs (`d = 200–1,000 pc`, `G < 14.5`, `BP − RP ∈ [0.55, 1.45]`, `global_ranking > 0.5`), **55,884** unbiased field astrometric controls (**38,468** `Orbital` + **17,416** `AstroSpectroSB1` at `sig > 12`), and external NASA TESS (`Prša et al. 2022`, 4,584 EBs) + *Kepler* ETV (`Borkovits et al. 2016`, 230 triples) catalogs—yields four main findings:

1. **Monotonic 2D (`P_in × P_out`) Coplanarity Map & Sharp `P_in ≈ 4 d` Transition:**
   - Because inner eclipsing binaries lie nearly edge-on (`i_in ≈ 90°`), coplanar outer orbits pile up at small `|cos i_out|`, whereas misaligned or isotropic outer orbits follow the flat *Gaia* DR4 field `Orbital` baseline (`med |cos i| = 0.525`, flat at `0.514–0.529` across `P_out = 60–2,600 d`; `f(|cos i| < 0.20) = 18.4%`).
   - Across all 19 populated cells of the 2D `(P_in, P_out)` grid (`N = 4,503` pure `Orbital` triples), `f(|cos i_out| < 0.20)` is strictly monotonic along every row and every column, falling from **86.7%** (`med = 0.06`, `N = 15`) at `P_in = 4–12 d, P_out = 60–350 d` down to **19.4%** (`med = 0.47`, `N = 526`) at `P_in = 0.22–0.55 d, P_out = 1,300–2,600 d`.
   - Accounting for the wider eclipse-inclination cone of contact binaries (`med i_in = 62.9°` at `0.22–0.55 d` vs. `87.0°` at `12–100 d`) and the empirical field efficiency `S(|cos i_out|)` at fixed `P_out = 400–1,800 d`, a 3D deconvolved coplanar Rayleigh (`σ = 10°`) + isotropic mixture stays flat below 4 d—**34.8% ± 5.1%** (`0.22–0.55 d`, `ΔBIC = +34.6`), **30.8% ± 4.6%** (`0.55–1.5 d`, `+36.6`), and **34.9% ± 2.9%** (`1.5–4.0 d`, `+125.7`)—before doubling abruptly across `P_in ≈ 4 d` to **70.8% ± 4.9%** (`4–12 d`, `ΔBIC = +158.8`) and **68.1% ± 7.3%** (`12–100 d`, `+70.8`). A narrow single-angle `40°` KCTF spike does not outperform the broad coplanar+isotropic mixture in `ΔBIC`, pointing to broad (`30°–70°`) mutual-inclination scatter among misaligned triples.

2. **Disk-Scale Coplanarity Decay with Outer Separation & Dual-`i_in` Controls:**
   - Across `P_out = 60–350 → 350–750 → 750–1,300 → 1,300–2,600 d` (`a_out ≈ 0.4–5 AU`), deconvolved `f_cop` decays monotonically in every inner-period class: **100% → 80.6% → 63.7% → 43.3%** in detached EBs (`3–25 d`), **71.7% → 41.0% → 30.3% → 22.6%** in close EBs (`1.5–3.0 d`), and **63.5% → 42.1% → 32.1% → 21.9%** in contact + ultra-close EBs (`< 1.5 d`).
   - In exact-`i_in` HC3 OLS (`N = 1,912`, controlling simultaneously for `|cos i_in|`, `e_out`, `Δφ_LTTE`, `G`, `BP − RP`, `M_G`, `a_0`, `sig`, and `global_ranking`), `|cos i_out|` scales as **−0.210 ± 0.031 / dex** in `P_in` (`p = 2.1 × 10⁻¹¹`) and **+0.296 ± 0.034 / dex** in `P_out` (`p = 4.8 × 10⁻¹⁸`), while the exact geometric lower bound `Φ_min = ||90° − i_out| − |90° − i_in||` scales as **−11.1° ± 1.8° / dex** in `P_in` (`p = 9.8 × 10⁻¹⁰`) and **+12.5° ± 2.0° / dex** in `P_out` (`p = 2.5 × 10⁻¹⁰`), tracking the hierarchy ratio `P_out / P_in` (`α = 0.76 ± 0.10`). Outer eccentricity `e_out` correlates positively with `|cos i_out|` in close EBs (`ρ = +0.077`, `p = 1.6 × 10⁻⁴`) while remaining strictly null in field `Orbital` orbits (`ρ = −0.001`, `p = 0.81`).

3. **3D Inclination Decomposition of Tokovinin's Tertiary Surge & W UMa Separation Bifurcation (`N = 28,219`):**
   - Across `28,219` volume- and color-controlled parent EBs, the misaligned (`|cos i_out| > 0.35`) to coplanar (`< 0.20`) tertiary ratio flips **17-fold** (`0.17×` at `20–100 d` → `2.90×` at `0.20–0.35 d`), with raw misaligned rates surging **5.4×** to `3.32%` at `1–2 d` (`0.62%` at `4–8 d`).
   - Under strict **5D nearest-neighbor matching** on `(G, M_G, BP − RP, ϖ, dep1)` against `P_in > 4 d` controls (eliminating Malmquist and third-light brightness bias): in ultra-close EBs (`0.55–1.0 d`, `3,063` pairs), misaligned `0.4–5 AU` tertiaries surge **3.50×** (`2.29%` vs. `0.65%`, `p = 9.2 × 10⁻⁸`) while coplanar tertiaries stay completely flat (`1.01%` vs. `1.21%`, `p = 0.54`); in close EBs (`1.0–2.5 d`, `3,242` pairs), misaligned surge **3.24×** (`2.10%` vs. `0.65%`, `p = 5.0 × 10⁻⁷`; coplanar `1.61×`, `p = 0.019`).
   - Crossing into **contact W UMa binaries (`0.22–0.55 d`)**, outer separations bifurcate cleanly: against 5D-matched `P_in > 4 d` EBs (`2,957` pairs), coplanar `0.4–5 AU` tertiaries fall **2.50×** (`0.47%` vs. `1.18%`, `p = 3.7 × 10⁻³`). Directly 4D-matching W UMa (`0.22–0.55 d`) to close detached EBs (`0.55–2.5 d`; `7,437` pairs), `0.4–5 AU` `Orbital` tertiaries drop **2.0×** (`2.76%` vs. `5.42%`, `p = 1.9 × 10⁻¹⁶`), whereas unresolved `5–400 AU` `RUWE > 1.4` companions surge **2.54×** (`26.9%` vs. `10.6%`, `p = 2.4 × 10⁻¹⁴⁷`) and `> 500 AU` resolved pairs (`nss_resolved_pair`) rise **1.48×** (`8.69%` vs. `5.88%`, `p = 3.9 × 10⁻⁵`). Proving the `RUWE` excess is physical unresolved third light rather than photometric variability noise, `RUWE > 1.4` rises **3.14×** in shallow third-light-diluted contact EBs (`32.5%` at `dep1 < 0.15` vs. `10.3%` at `dep1 > 0.50`).

4. **Adversarial Red-Team Verification, Pipeline Caveats & External Catalogs:**
   - *Rømer LTTE ranking bias (identified & neutralized):* Large light-travel-time phase smears degrade *Gaia*'s `vari_eclipsing_binary.global_ranking` in wide contact EBs (`ρ = −0.340`, `p = 3.2 × 10⁻²⁴`); omitting ranking cuts and bounding `Δφ_LTTE` completely removes an artificial high-`|cos i_out|` overshoot.
   - *Intermediate `10–500 AU` `nss_resolved_pair` parallax caveat:* Raw apparent contact excess in `10–500 AU` `nss_resolved_pair` companions shrinks to marginal (`p = 0.072`) after 4D parallax/distance matching and is therefore not claimed; the robust W UMa wider-companion shift sits cleanly in `5–400 AU` unresolved `RUWE > 1.4` (`2.54×`, `p = 2.4 × 10⁻¹⁴⁷`) and `> 500 AU` resolved pairs (`1.48×`, `p = 3.9 × 10⁻⁵`).
   - *Triple-locked zero-bias subset (`N = 570`):* Requiring simultaneously `i_in > 78°`, negligible 5-yr nodal precession (`Δi_5yr < 0.2 × cone`), and `Δφ_LTTE < 0.015` preserves a **3.3×** drop in `med Φ_min` (`18.1° / 17.5°` below 4 d → `5.5°` at `4–20 d`; `f(< 0.20) = 26.0% → 50.8%`, `p = 2.1 × 10⁻⁴`), and direct DR3-vs-DR4 depth checks (`N = 2,778`) rule out precession turn-off bias.
   - *Symmetry, crowding, precision & spectroscopy:* Prograde/retrograde inclinations are symmetric (`2,251/4,503 = 49.99%`, `p = 1.00`), ascending nodes `2Ω_out` are isotropic (`R = 0.020`, `p = 0.17`), uncrowded `|b| > 20°` (`p = 2.7 × 10⁻⁸`) and ultra-high-precision (`σ(i_out) < 3°`, `gof < 3`, `sig > 25`, `N = 830`: `med 0.342 → 0.131`, `66.7% < 0.20`) subsets agree identically, and independent `AstroSpectroSB1` triples (`168` vs. `17,416` field) reach **78.1% `< 0.20`** for detached EBs (`p = 1.1 × 10⁻¹¹`).
   - *External NASA TESS & Kepler catalogs:* `20/20` (**100%**) *Kepler* ETV triples (Borkovits et al. 2016) and `96/104` (**92.3%**) NASA TESS EBs (Prša et al. 2022) match periods identically. TESS `Morph` reproduces `med |cos i_out| = 0.304` (detached `< 0.5`) vs. `0.578` (contact `> 0.7`, `N = 93` `Orbital`), and **0.215 vs. 0.558** (`ρ = +0.325`, `p = 0.053`) in `N = 36` *Gaia*-variability-free TESS EBs (**16** completely absent from *Gaia* `vari_eclipsing_binary`).

## Repository Contents

| Path | Description |
| --- | --- |
| [paper/rnaas_note.pdf](paper/rnaas_note.pdf) | Compiled 3-page RNAAS-format research note (142-word abstract, 1,437 total words, 1 figure) |
| [paper/rnaas_note.tex](paper/rnaas_note.tex) | LaTeX source (`aastex631` `rnaas` style) |
| [figures/rnaas_figure1.pdf](figures/rnaas_figure1.pdf) | Publication 4-panel figure (`.pdf` and [`.png`](figures/rnaas_figure1.png)) |
| [scripts/01_fetch_gaia_dr4_eb_triples.py](scripts/01_fetch_gaia_dr4_eb_triples.py) | Reproducible ESA *Gaia* DR4 TAP + VizieR (TESS / *Kepler*) + NASA MAST TIC fetcher producing all five deterministic `.csv.gz` tables |
| [scripts/02_analyze_and_make_figure.py](scripts/02_analyze_and_make_figure.py) | 100% offline analysis script generating `data/summary_stats.json` and `figures/rnaas_figure1.{pdf,png}` |
| [data/gaia_dr4_eb_outer_orbits.csv.gz](data/gaia_dr4_eb_outer_orbits.csv.gz) | 11,363 clean *Gaia* DR4 `vari_eclipsing_binary × nss_two_body_orbit` matches (`Orbital` + `AstroSpectroSB1`, `flags = 0`) joined to `gaia_source`, physical `NSS EclipsingBinary` `i_in`, and `ap_rvs` |
| [data/gaia_dr4_eb_volume_parent.csv.gz](data/gaia_dr4_eb_volume_parent.csv.gz) | 28,219 volume- and color-controlled bright parent EBs (`200–1,000 pc`, `G < 14.5`) with outer `Orbital`, `nss_acceleration_astro`, `nss_resolved_pair`, and `RUWE` flags |
| [data/gaia_dr4_field_orbital_control.csv.gz](data/gaia_dr4_field_orbital_control.csv.gz) | 68,578 unbiased *Gaia* DR4 field astrometric controls (38,468 `Orbital` + 17,416 `AstroSpectroSB1` at `sig > 12`) |
| [data/external_tess_kepler_ebs.csv.gz](data/external_tess_kepler_ebs.csv.gz) | External NASA TESS EB catalog (Prša et al. 2022, 4,584 EBs) and *Kepler* ETV triple catalog (Borkovits et al. 2016, 230 triples) |
| [data/tess_direct_gaia_dr4_nss.csv.gz](data/tess_direct_gaia_dr4_nss.csv.gz) | Direct *Gaia*-variability-free NASA TESS → MAST TIC → *Gaia* DR4 `nss_two_body_orbit` cross-match (`N = 36` pure `Orbital`, 16 absent from `vari_eclipsing_binary`) |
| [data/summary_stats.json](data/summary_stats.json) | Machine-readable record of all 2D maps, 3D deconvolutions, HC3 OLS models, 5D/4D matched tests, and external checks |

## Offline Reproduction

```bash
pip install -r requirements.txt
python scripts/02_analyze_and_make_figure.py
```

To re-fetch all raw tables directly from the public ESA *Gaia* DR4 TAP, CDS VizieR, and NASA MAST TIC archives before running the offline analysis:

```bash
python scripts/01_fetch_gaia_dr4_eb_triples.py
python scripts/02_analyze_and_make_figure.py
```

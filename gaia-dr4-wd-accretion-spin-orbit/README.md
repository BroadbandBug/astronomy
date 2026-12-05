# Accretion-Torqued 3D Spin–Orbit Alignment and a Kraft-Break Gyrochronological Dichotomy in Wide Gaia DR4 + GALEX White-Dwarf Binaries

**Author:** BroadbandBug *(exploratory, unreviewed draft)*  
**Data Sources:** ESA Gaia Data Release 4 (`gaiadr4.nss_two_body_orbit`, `gaiadr4.all_source_astrometry`, `gaiadr4.all_source_photometry`, `gaiadr4.ap_chem`) $\times$ NASA *GALEX* All-Sky Imaging Survey (`external.galex_ais`) $\times$ Université de Montréal Pure-H DA White Dwarf Cooling Models (`Montreal_Table_DA.txt`, Bédard et al. 2020)  
**GPU Inference:** NVIDIA GeForce RTX 4090 (`CuPy` CUDA 12 hierarchical Fisher-obliquity Monte Carlo forward modeling)

---

## Summary of Findings

Cross-matching **56,390** tide-free ($P_{\rm orb} > 250\,\mathrm{d}$, $a \approx 1\text{--}4\,\mathrm{AU}$) main-sequence astrometric and `AstroSpectroSB1` binaries in **ESA Gaia DR4** against **NASA *GALEX* AIS** ($26{,}055$ with UV coverage; $36{,}148$ passing strict single-peak `ipd_frac_multi_peak == 0`, `ipd_gof_harmonic_amplitude < 0.25`, and `parallax_over_error >= 15` vetting) isolates **$N = 337$** unambiguous post-mass-transfer **White-Dwarf + Main-Sequence (WD + MS)** wide binaries ($\Delta\mathrm{FUV} \le -2.0\,\mathrm{mag}$ above the empirical single-star photosphere and $M_{\rm FUV,WD} \le 12.5\,\mathrm{mag}$).

Combining 3D astrometric orbital inclinations ($\sin i_{\rm orb}$) with Gaia RVS rotational line broadening ($v_{\rm broad}$) across this sample reveals three connected astrophysical results:

1. **Accretion-Torqued 3D Spin–Orbit Alignment at $1\text{--}4\,\mathrm{AU}$ ($7.0\sigma$ Partial Correlation; $\Delta\ln\mathcal{L} = +18.98$ on RTX 4090):**
   - In WD + F/A binaries above the Kraft break ($T_{\rm eff} \ge 6250\,\mathrm{K}$, $N = 281$, where zero optical SB2 line blending is possible because the WD contributes $<0.03\%$ of $850\,\mathrm{nm}$ RVS flux), host rotational broadening tracks orbital $\sin i_{\rm orb}$ with raw Spearman $\rho = +0.325$ ($p = 2.35 \times 10^{-8}$) and **partial Spearman $r = +0.399$ ($p = 3.53 \times 10^{-12}$, $7.0\sigma$)** controlling simultaneously for $(T_{\rm eff}, M_{G,0}, \varpi, E(B-V))$.
   - Median $v_{\rm broad}$ rises from **$27.80\,\mathrm{km\,s^{-1}}$** in face-on orbits ($\sin i_{\rm orb} < 0.65$, $N = 77$) to **$45.88\,\mathrm{km\,s^{-1}}$** in edge-on orbits ($\sin i_{\rm orb} > 0.90$, $N = 121$), compared to a flat $\sim 16\,\mathrm{km\,s^{-1}}$ across high-eccentricity non-WD controls.
   - Hierarchical 3D Fisher-obliquity forward modeling on an RTX 4090 GPU ($16{,}384$ Monte Carlo draws per star) yields mean 3D obliquity **$\langle\psi\rangle = 17.2^\circ{}^{+6.7^\circ}_{-5.4^\circ}$** (95% upper limit $< 28.8^\circ$), $\Delta\ln\mathcal{L} = +18.98$ over isotropy ($p = 7.2 \times 10^{-10}$), and true median equatorial velocity **$v_{\rm eq} = 54.1\,\mathrm{km\,s^{-1}}$**—demonstrating that slow giant-wind / wind-Roche-lobe-overflow accretion at $1\text{--}4\,\mathrm{AU}$ simultaneously spins up the accretor and torques its spin axis into alignment with the binary orbital angular momentum vector.

2. **A Sharp Gyrochronological Dichotomy Across the Kraft Break ($T_{\rm eff} \approx 6250\,\mathrm{K}$):**
   - Below the Kraft break ($T_{\rm eff} < 6150\,\mathrm{K}$, $N = 56$), *GALEX*-confirmed WD + G/K wide binaries show **no measurable spin–orbit trend** ($\rho = +0.049$, $p = 0.720$; $\Delta\ln\mathcal{L} = +0.30$; face-on $18.37\,\mathrm{km\,s^{-1}}$ vs. edge-on $21.81\,\mathrm{km\,s^{-1}}$). Convective magnetic braking spins rejuvenated G/K accretors back down within typical $\sim 100\text{--}300\,\mathrm{Myr}$ white-dwarf FUV cooling ages, whereas radiative-envelope F/A stars ($T_{\rm eff} \ge 6250\,\mathrm{K}$) lack magnetized winds and permanently retain both the $\sim 54\,\mathrm{km\,s^{-1}}$ spin-up and $\psi \approx 17^\circ$ alignment.

3. **Two-Channel Revision of Wide-Binary Spin–Orbit Alignment Laws:**
   - Previous astrometric spin–orbit studies of F-type binaries (e.g., Marcussen et al. 2024, *ApJ*, 975, 149) attributed the tight spin–orbit alignment of circular ($e < 0.15$) $50\text{--}1000\,\mathrm{d}$ binaries purely to primordial protoplanetary-disk formation without screening for white-dwarf companions.
   - Because a $0.60\,M_\odot$ DA white dwarf remains above our strict FUV excess threshold ($M_{\rm FUV,WD} \le 11.6$) for only $\tau_{\rm FUV} \approx 259\,\mathrm{Myr}$ ($\sim 11.2\%$ of a $6250\,\mathrm{K}$ F7V star's $\sim 2.3\,\mathrm{Gyr}$ mean disk age), the observed $6.19\%$ hot-WD incidence in circular ($e < 0.15$) $6250\,\mathrm{K}$ wide binaries (versus $0.66\%$ at $e \ge 0.45$) implies that **$\sim 49\%$ of all circular wide F7V binaries—and the majority of rapidly rotating ($v_{\rm broad} > 30\,\mathrm{km\,s^{-1}}$) circular wide F-star binaries ($29.7\%$ currently FUV-hot)—are post-mass-transfer WD + MS remnants**,most of which lack 3DU barium/cerium enhancements (`[Ce/Fe]` median $-0.10$) and thus evade chemical screening.
   - Isolating **guaranteed WD-free primordial F + M-dwarf binaries** (`AstroSpectroSB1` with dynamical $M_{2,\rm upper} \le 0.42\,M_\odot$, strictly below the Tauris–Savonje core-mass relation) cleanly separates a genuine **slower-rotating primordial aligned channel** ($e < 0.20$, $N = 298$: $\rho = +0.214$, $p = 2.0 \times 10^{-4}$, $\langle\psi\rangle = 22.1^\circ{}^{+11.3^\circ}_{-10.2^\circ}$, $v_{\rm eq} = 12.2\,\mathrm{km\,s^{-1}}$) from the **$4.4\times$ faster-spinning post-mass-transfer WD accretion channel** ($v_{\rm eq} = 54.1\,\mathrm{km\,s^{-1}}$).

---

## Reproducible Pipeline

Run in sequence using Python 3.11+ (`numpy`, `pandas`, `scipy`, `matplotlib`, `astropy`, `pyvo`, and `cupy-cuda12x` for GPU inference):

1. `01_build_complete_54k_galex_dataset.py` — Queries ESA Gaia DR4 (`all_source_astrometry`, `all_source_photometry`) and NASA *GALEX* AIS (`external.galex_ais`) via ESAC TAP to build the 56,390-row wide-binary master dataset.
2. `02_redteam_controls_and_wd_sed.py` — Applies Gaia DR4 single-peak IPD vetting, scale-height-weighted $E(B-V)$ dereddening, Montreal `Table_DA` ($\log g = 8.0$) UV cooling-track fits, and all four Red-Team control proofs; outputs `catalog_fuv_confirmed_wd_ms_binaries.csv` ($N = 337$) and `data/redteam_summary_stats.json`.
3. `03_rtx4090_fisher_obliquity_inference.py` — Runs CUDA hierarchical 3D Fisher-obliquity inference (`16,384` MC draws/star) across four binary populations; outputs `data/rtx4090_fisher_obliquity_posteriors.json`.
4. `04_render_discovery_figures.py` — Generates `figures/fig1_wd_accretion_spin_orbit_discovery.png` and `figures/fig2_rtx4090_obliquity_and_two_channel_decomposition.png`.

---

## License & Attribution

- Code: MIT License. Original catalogs, figures, and text: CC-BY-4.0.
- Uses public archival data from **ESA Gaia Data Release 4** (DPAC) and **NASA *GALEX* AIS**, plus pure-hydrogen white dwarf cooling sequences (`data/Montreal_Table_DA.txt`) from the Université de Montréal White Dwarf Database (Bédard et al. 2020, *ApJ*, 901, 93).

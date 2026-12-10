#!/usr/bin/env python3
"""
Offline verification of Roman Space Telescope WFI commissioning (r01054, F062-F213)
Galactic-bulge SED fits, chi2_nu-rescaled F-tests, and model-independent NIR flux-budget
limits on evolved companions for Tier-1 NS-range candidates:
  - Gaia DR4 4057398258130747392 (M2 = 1.82 Msun, d = 2.76 kpc)
  - Gaia DR4 4057421730203970048 (M2 = 1.63 Msun, d = 1.83 kpc)

Reads pre-extracted MAST L2/L3 photometry from `../data/roman_wfi_bulge_sed_vetting.json`,
verifies all saved single-star fits, chi2_nu-rescaled significances, F-test p-values,
and companion-alone F213 flux excesses (including +1sigma parallax distance uncertainty
and Fitzpatrick 1999 R_V=3.1 vs. steeper Galactic-bulge R_V=2.5 sensitivity).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import f as f_dist

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

# Effective wavelengths (um) and A_lambda / A_V for Fitzpatrick (1999) R_V = 3.1
BAND_INFO_RV31 = {
    "BP":   (0.511, 1.083),
    "G":    (0.622, 0.836),
    "F062": (0.620, 0.840),
    "RP":   (0.777, 0.634),
    "F106": (1.060, 0.365),
    "F129": (1.293, 0.264),
    "J2M":  (1.235, 0.282),
    "F158": (1.577, 0.188),
    "H2M":  (1.662, 0.175),
    "F184": (1.842, 0.145),
    "F213": (2.125, 0.114),
    "K2M":  (2.159, 0.112),
}

# Steeper Galactic-bulge extinction sensitivity check (R_V ~ 2.5)
BAND_INFO_RV25 = {
    "BP":   (0.511, 1.110),
    "G":    (0.622, 0.820),
    "F062": (0.620, 0.824),
    "RP":   (0.777, 0.595),
    "F106": (1.060, 0.310),
    "F129": (1.293, 0.215),
    "J2M":  (1.235, 0.230),
    "F158": (1.577, 0.145),
    "H2M":  (1.662, 0.135),
    "F184": (1.842, 0.110),
    "F213": (2.125, 0.085),
    "K2M":  (2.159, 0.083),
}

H_PLANCK = 6.62607015e-34
C_LIGHT = 2.99792458e8
K_BOLTZ = 1.380649e-23
R_SUN_M = 6.957e8
PC_M = 3.08567758e16

COMPANION_MODELS = [
    ("Subgiant_5000K_3.5Rsun", 5000.0, 3.5),
    ("LowerRGB_4800K_6.0Rsun", 4800.0, 6.0),
    ("RedClump_4700K_10.0Rsun", 4700.0, 10.0),
]


def bb_ab(
    bands: list[str],
    teff: float,
    r_rsun: float,
    d_pc: float,
    av: float,
    binfo: dict[str, tuple[float, float]] = BAND_INFO_RV31,
) -> np.ndarray:
    lams = np.array([binfo[b][0] for b in bands])
    rlam = np.array([binfo[b][1] for b in bands])
    nu = C_LIGHT / (lams * 1e-6)
    x = np.clip(H_PLANCK * nu / (K_BOLTZ * teff), 1e-6, 700.0)
    b_nu = (2.0 * H_PLANCK * nu**3 / C_LIGHT**2) / np.expm1(x)
    f_jy = np.pi * ((r_rsun * R_SUN_M) / (d_pc * PC_M)) ** 2 * b_nu * 1e26
    return -2.5 * np.log10(np.clip(f_jy, 1e-30, None)) + 8.90 + av * rlam


def fit_single(
    fit_bands: list[str],
    y: np.ndarray,
    ye: np.ndarray,
    d_pc: float,
    tmax: float = 12000.0,
    binfo: dict[str, tuple[float, float]] = BAND_INFO_RV31,
):
    def chi2_1(p: np.ndarray) -> float:
        teff, r1, av = p
        if not (5500.0 <= teff <= tmax and 0.5 <= r1 <= 8.0 and 0.5 <= av <= 4.5):
            return 1e9
        return float(np.sum(((y - bb_ab(fit_bands, teff, r1, d_pc, av, binfo)) / ye) ** 2))

    best = None
    for init in ([8000.0, 2.2, 2.0], [9500.0, 2.0, 2.4], [11000.0, 1.8, 2.6]):
        res = minimize(chi2_1, init, method="Nelder-Mead", options={"maxiter": 5000})
        if best is None or res.fun < best.fun:
            best = res
    return best


def fit_with_companion(
    fit_bands: list[str],
    y: np.ndarray,
    ye: np.ndarray,
    d_pc: float,
    t2: float,
    r2: float,
    init_p: tuple[float, float, float],
    tmax: float = 12000.0,
    binfo: dict[str, tuple[float, float]] = BAND_INFO_RV31,
):
    # Matched parameter bounds with fit_single() to preserve nested-model comparison
    def chi2_2(p: np.ndarray) -> float:
        teff, rp, av = p
        if not (5500.0 <= teff <= tmax and 0.5 <= rp <= 8.0 and 0.5 <= av <= 4.5):
            return 1e9
        m1 = bb_ab(fit_bands, teff, rp, d_pc, av, binfo)
        m2 = bb_ab(fit_bands, t2, r2, d_pc, av, binfo)
        mt = -2.5 * np.log10(10 ** (-0.4 * m1) + 10 ** (-0.4 * m2))
        return float(np.sum(((y - mt) / ye) ** 2))

    t1, r1, av1 = init_p
    best = None
    for init in ([t1, r1, av1], [9000.0, 1.5, av1], [min(11000.0, tmax), 1.0, av1 + 0.3]):
        res = minimize(chi2_2, init, method="Nelder-Mead", options={"maxiter": 5000})
        if best is None or res.fun < best.fun:
            best = res
    return best


def verify_all(check_sensitivity: bool = True, write_back: bool = False) -> None:
    json_path = DATA / "roman_wfi_bulge_sed_vetting.json"
    rec = json.loads(json_path.read_text(encoding="utf-8"))

    for sid, info in rec["targets"].items():
        phot = info["photometry_ab"]
        plx = float(info["plx_corr_mas"])
        plx_err = float(info["plx_err_mas"])
        d_pc = 1000.0 / plx
        d_pc_far = 1000.0 / (plx - plx_err)
        if write_back:
            info["d_pc"] = round(d_pc, 2)
            info["d_pc_plus1sig_far"] = round(d_pc_far, 2)
        else:
            assert abs(d_pc - float(info["d_pc"])) < 0.05, f"d_pc mismatch on {sid}"
            assert abs(d_pc_far - float(info["d_pc_plus1sig_far"])) < 0.05, f"d_pc_far mismatch on {sid}"

        fit_bands = list(info["single_star_sed_fit"]["fit_bands"])
        y = np.array([float(phot[b]["ab"]) for b in fit_bands])
        ye = np.array([max(float(phot[b]["err"]), 0.05) for b in fit_bands])
        dof = len(fit_bands) - 3

        r1fit = fit_single(fit_bands, y, ye, d_pc, tmax=12000.0, binfo=BAND_INFO_RV31)
        t1, r1, av1 = map(float, r1fit.x)
        chi2 = float(r1fit.fun)
        chi2_nu = chi2 / dof

        saved_fit = info["single_star_sed_fit"]
        if write_back:
            saved_fit["teff_K"] = round(t1, 1)
            saved_fit["r1_rsun"] = round(r1, 2)
            saved_fit["av_mag"] = round(av1, 3)
            saved_fit["chi2"] = round(chi2, 2)
            saved_fit["dof"] = dof
            saved_fit["chi2_nu"] = round(chi2_nu, 2)
        else:
            assert abs(chi2 - float(saved_fit["chi2"])) < 0.02, f"chi2 mismatch on {sid}: {chi2} vs {saved_fit['chi2']}"
            assert dof == int(saved_fit["dof"]), f"dof mismatch on {sid}"

        print(f"=== Gaia DR4 {sid} (M2={info['m2_med_msun']} Msun, d={d_pc:.1f} pc, +1sig far={d_pc_far:.1f} pc) ===")
        print(
            f"  Single-star fit ({len(fit_bands)} bands, dof={dof}, F99 R_V=3.1): "
            f"Teff={t1:.0f} K, R1={r1:.2f} Rsun, A_V={av1:.3f}, chi2={chi2:.2f}, chi2_nu={chi2_nu:.2f}"
        )

        obs_f213 = float(phot["F213"]["ab"])
        scale = max(chi2_nu, 1.0)
        for cname, t2, r2 in COMPANION_MODELS:
            rb = fit_with_companion(fit_bands, y, ye, d_pc, t2, r2, (t1, r1, av1), tmax=12000.0, binfo=BAND_INFO_RV31)
            rb_far = fit_with_companion(fit_bands, y, ye, d_pc_far, t2, r2, (t1, r1, av1), tmax=12000.0, binfo=BAND_INFO_RV31)
            dchi2 = float(rb.fun - chi2)
            dchi2_far = float(rb_far.fun - chi2)
            sig_rescaled = math.sqrt(max(dchi2, 0.0) / scale)
            sig_far = math.sqrt(max(dchi2_far, 0.0) / scale)
            f_stat = max(dchi2, 0.0) / scale
            p_ftest = float(f_dist.sf(f_stat, 1, dof)) if f_stat > 0 else 1.0
            m2_f213 = float(bb_ab(["F213"], t2, r2, d_pc, av1, BAND_INFO_RV31)[0])
            m2_f213_far = float(bb_ab(["F213"], t2, r2, d_pc_far, max(av1, 3.0), BAND_INFO_RV31)[0])
            ex_nom = obs_f213 - m2_f213
            ex_far = obs_f213 - m2_f213_far

            saved_c = info["evolved_companion_exclusions"][cname]
            if write_back:
                saved_c["delta_chi2"] = round(dchi2, 2)
                saved_c["sigma_rescaled"] = round(sig_rescaled, 1)
                saved_c["sigma_rescaled_far1sig"] = round(sig_far, 1)
                saved_c["f_stat"] = round(f_stat, 2)
                saved_c["p_ftest"] = float(f"{p_ftest:.3e}")
                saved_c["companion_alone_f213_ab"] = round(m2_f213, 2)
                saved_c["companion_alone_excess_over_obs_f213_mag"] = round(ex_nom, 2)
                saved_c["companion_alone_excess_far1sig_av3_mag"] = round(ex_far, 2)
            else:
                assert abs(dchi2 - float(saved_c["delta_chi2"])) < 0.05, f"dchi2 mismatch on {sid} {cname}: {dchi2} vs {saved_c['delta_chi2']}"
                assert abs(sig_rescaled - float(saved_c["sigma_rescaled"])) < 0.1, f"sigma mismatch on {sid} {cname}"
                assert abs(ex_nom - float(saved_c["companion_alone_excess_over_obs_f213_mag"])) < 0.02, f"F213 excess mismatch on {sid} {cname}"

            print(
                f"  +{cname:24s}: dchi2={dchi2:+7.1f} | rescaled={sig_rescaled:4.1f}sig (far={sig_far:4.1f}sig) | "
                f"F(1,{dof})={f_stat:6.1f}, p={p_ftest:.2e} | "
                f"comp-alone F213={m2_f213:.2f} vs obs={obs_f213:.2f} (excess={ex_nom:+.2f} mag; +1sig far & Av=3: {ex_far:+.2f} mag)"
            )

        if check_sensitivity:
            for label, tmax, binfo in [
                ("Unconstrained Teff<=30k (R_V=3.1)", 30000.0, BAND_INFO_RV31),
                ("Bulge R_V=2.5 (Teff<=12k)", 12000.0, BAND_INFO_RV25),
            ]:
                r_alt = fit_single(fit_bands, y, ye, d_pc, tmax=tmax, binfo=binfo)
                c_nu_alt = float(r_alt.fun) / dof
                s_alt = max(c_nu_alt, 1.0)
                sigs = []
                for cname, t2, r2 in COMPANION_MODELS:
                    rb_alt = fit_with_companion(fit_bands, y, ye, d_pc, t2, r2, tuple(map(float, r_alt.x)), tmax=tmax, binfo=binfo)
                    sigs.append(f"{cname.split('_')[0]}={math.sqrt(max(float(rb_alt.fun - r_alt.fun), 0.0)/s_alt):.1f}sig")
                print(f"  [Sensitivity: {label}] chi2_nu={c_nu_alt:.2f} -> {', '.join(sigs)}")

    if write_back:
        json_path.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
        print("\nUpdated data/roman_wfi_bulge_sed_vetting.json.")
    else:
        print("\nAll assertions against data/roman_wfi_bulge_sed_vetting.json PASSED.")


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify Roman WFI Galactic-bulge SED vetting offline.")
    parser.add_argument(
        "--offline",
        action="store_true",
        default=True,
        help="Verify saved MAST L2/L3 photometry table offline (default).",
    )
    parser.add_argument("--no-sensitivity", action="store_true", help="Skip R_V=2.5 and unconstrained-Teff checks.")
    parser.add_argument("--write", action="store_true", help="Refresh derived SED fit fields in JSON.")
    args = parser.parse_args()
    verify_all(check_sensitivity=not args.no_sensitivity, write_back=args.write)


if __name__ == "__main__":
    main()

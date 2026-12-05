"""Step 4: Official Montreal pure-hydrogen (`Table_DA`; Bedard et al. 2020) 10-band synthetic-photometry
and Althaus et al. (2013) He-WD / inner-DWD mass modeling for WDJ103912.88+173913.08 (`3985781052856829440`),
with Gaia DR4 NSS covariance propagation using the verified (parallax, P, a0) = (2, 10, 5) layout,
the parallax zero-point correction, and a host mass coupled to each parallax draw.

Run directly from repository root (100% offline):
    python src/step4_multiwavelength_and_wd_fit.py
"""
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator, interp1d
from scipy.optimize import least_squares

from orbit_physics import corr_subset, mc_dark_mass, solve_m2_from_mass_function

REPO_ROOT = Path(__file__).resolve().parent.parent
CAT_DIR = REPO_ROOT / "catalogs"
EPOCH_DIR = REPO_ROOT / "data_epochs"


def tauris_savonije_1999_he_wd_mass(p_orb_days: float) -> tuple[float, float]:
    """Post-RGB Roche-lobe overflow M_WD(P_orb) prediction (Tauris & Savonije 1999, A&A, 350, 928, Eq. 20-21)."""
    m_pop1 = ((p_orb_days / 1.2e5) ** (1.0 / 4.50)) + 0.120
    m_pop2 = ((p_orb_days / 1.0e5) ** (1.0 / 5.00)) + 0.100
    return float(m_pop1), float(m_pop2)


def fit_wdj1039_montreal_da() -> dict:
    """Fit 10 dereddened bands (SDSS ugriz, Gaia G/BP/RP, CatWISE W1/W2) + DR4 orbital parallax
    on the Montreal pure-hydrogen cooling grid (`Montreal_Table_DA.txt`).
    """
    lines = (EPOCH_DIR / "Montreal_Table_DA.txt").read_text(encoding="utf-8").splitlines()
    rows_da = []
    for ln in lines:
        s = ln.strip()
        if not s or "Pure-hydrogen" in s or s.startswith("Teff"):
            continue
        parts = s.split()
        if len(parts) >= 44:
            try:
                rows_da.append([float(x) for x in parts])
            except ValueError:
                pass
    arr_da = np.array(rows_da)
    teffs_u = np.sort(np.unique(arr_da[:, 0]))
    loggs_u = np.sort(np.unique(arr_da[:, 1]))

    grid_dict = {}
    for col_i, cname in [
        (2, "mass_co"),
        (17, "W1"), (18, "W2"),
        (25, "u_sdss"), (26, "g_sdss"), (27, "r_sdss"), (28, "i_sdss"), (29, "z_sdss"),
        (38, "G3"), (39, "BP3"), (40, "RP3"),
    ]:
        mat = np.full((len(teffs_u), len(loggs_u)), np.nan)
        for r in arr_da:
            ti = np.searchsorted(teffs_u, r[0])
            gi = np.searchsorted(loggs_u, r[1])
            mat[ti, gi] = r[col_i]
        grid_dict[cname] = RegularGridInterpolator((teffs_u, loggs_u), mat, bounds_error=False, fill_value=None)

    sdss_p = json.loads((CAT_DIR / "wd_sdss_photo.json").read_text(encoding="utf-8"))[0]["Rows"][0]
    orb_meta = json.loads((CAT_DIR / "wdj1039_nss_orbit.json").read_text(encoding="utf-8"))

    ebv = 0.018
    phot_obs = [
        ("u_sdss", sdss_p["u"] - 0.04 - 4.239 * ebv, float(np.hypot(sdss_p["err_u"], 0.03))),
        ("g_sdss", sdss_p["g"] - 3.303 * ebv, float(np.hypot(sdss_p["err_g"], 0.02))),
        ("r_sdss", sdss_p["r"] - 2.285 * ebv, float(np.hypot(sdss_p["err_r"], 0.02))),
        ("i_sdss", sdss_p["i"] - 1.698 * ebv, float(np.hypot(sdss_p["err_i"], 0.02))),
        ("z_sdss", sdss_p["z"] + 0.02 - 1.263 * ebv, float(np.hypot(sdss_p["err_z"], 0.03))),
        ("G3", orb_meta["phot_g_mean_mag"] - 2.74 * ebv, 0.02),
        ("BP3", orb_meta["phot_bp_mean_mag"] - 3.37 * ebv, 0.03),
        ("RP3", orb_meta["phot_rp_mean_mag"] - 2.04 * ebv, 0.03),
        ("W1", orb_meta["catwise_w1"] - 0.18 * ebv, 0.08),
        ("W2", orb_meta["catwise_w2"] - 0.16 * ebv, 0.15),
    ]

    plx_raw = float(orb_meta["parallax"])
    plx_err = float(orb_meta["parallax_error"])
    plx_zp_corr = plx_raw - float(orb_meta["tentative_parallax_bias"])

    def resid(p):
        teff, lg, plx = p
        dm = 10.0 - 5.0 * np.log10(plx)
        out = [(plx - plx_raw) / plx_err]
        for bname, m_obs, m_err in phot_obs:
            m_mod = float(grid_dict[bname]([[teff, lg]])[0]) + dm
            out.append((m_obs - m_mod) / m_err)
        return np.array(out)

    lsq = least_squares(resid, x0=[6290.0, 7.48, plx_raw], bounds=([4500.0, 7.0, 3.5], [9500.0, 9.0, 11.0]))
    cov_p = np.linalg.inv(lsq.jac.T @ lsq.jac)
    err_p = np.sqrt(np.diag(cov_p))
    teff_fit, logg_fit, _ = [float(x) for x in lsq.x]
    teff_err, logg_err, _ = [float(x) for x in err_p]

    m1_co = float(grid_dict["mass_co"]([[teff_fit, logg_fit]])[0])
    m1_co_lo = float(grid_dict["mass_co"]([[teff_fit, max(7.0, logg_fit - logg_err)]])[0])
    m1_co_hi = float(grid_dict["mass_co"]([[teff_fit, min(9.0, logg_fit + logg_err)]])[0])
    r1_rsun = float(np.sqrt(m1_co * (10.0 ** (4.43807 - logg_fit))))
    r1_hi = float(np.sqrt(m1_co_lo * (10.0 ** (4.43807 - (logg_fit - logg_err)))))
    r1_lo = float(np.sqrt(m1_co_hi * (10.0 ** (4.43807 - (logg_fit + logg_err)))))
    r1_err = 0.5 * abs(r1_hi - r1_lo)

    # Althaus et al. (2013) finite-temperature (Teff ~ 6300 K) thick-H He-core WD R(M) merged with Bedard+2020 C/O:
    m_he_grid = np.array([0.18, 0.20, 0.25, 0.30, 0.35, 0.40, 0.435, 0.48, 0.55, 0.65, 0.80, 1.00])
    r_he_grid = np.array([0.0280, 0.0258, 0.0219, 0.0195, 0.0178, 0.0164, 0.0155, 0.0147, 0.0135, 0.0119, 0.0102, 0.0080])
    inv_r_to_m_he = interp1d(r_he_grid[::-1], m_he_grid[::-1], kind="linear", bounds_error=False, fill_value=(1.0, 0.18))

    m1_he = float(inv_r_to_m_he(r1_rsun))
    m1_he_lo = float(inv_r_to_m_he(r1_rsun + r1_err))
    m1_he_hi = float(inv_r_to_m_he(max(0.008, r1_rsun - r1_err)))
    m1_he_err = max(0.045, 0.5 * (m1_he_hi - m1_he_lo))

    per_w = float(orb_meta["period"])
    m_ts1, m_ts2 = tauris_savonije_1999_he_wd_mass(per_w)

    # Inner equal-luminosity DA+DA binary comparison (R_each = R1 / sqrt(2))
    lg_dense = np.linspace(7.0, 9.0, 400)
    m_dense = np.array([float(grid_dict["mass_co"]([[teff_fit, lg]])[0]) for lg in lg_dense])
    r_dense = np.sqrt(m_dense * (10.0 ** (4.43807 - lg_dense)))
    idx_dwd = int(np.argmin(np.abs(r_dense - r1_rsun / np.sqrt(2.0))))
    m1_tot_dwd = float(2.0 * m_dense[idx_dwd])

    c3_wd = corr_subset(orb_meta["correlations"], "Orbital")
    per_err, a0, a0_err = float(orb_meta["period_error"]), float(orb_meta["semi_major_axis"]), float(orb_meta["semi_major_axis_error"])

    # Coupled He-WD mass: the SED fixes the angular radius, so R1 scales as 1 / parallax in every draw.
    rng = np.random.default_rng(777)
    sig = np.array([plx_err, per_err, a0_err])
    draws = rng.multivariate_normal([plx_zp_corr, per_w, a0], np.outer(sig, sig) * c3_wd, size=30000)
    pd_, Pd, ad = draws.T
    r_draw = r1_rsun * (lsq.x[2] / pd_) * (1 + rng.normal(0, r1_err / r1_rsun, len(pd_)))
    m1_draw = inv_r_to_m_he(r_draw)
    f = (ad / pd_) ** 3 / (Pd / 365.25) ** 2
    m2_draw = np.array([solve_m2_from_mass_function(fi, mi) for fi, mi in zip(f, m1_draw)])
    q = np.percentile(m2_draw, [16, 50, 84])
    mc_he_coupled = {"m2_p16": float(q[0]), "m2_med": float(q[1]), "m2_p84": float(q[2]),
                     "p_gt_1p38": float(np.mean(m2_draw >= 1.38)), "m1_med": float(np.median(m1_draw)),
                     "f_astro_med": float(np.median(f))}
    mc_he = mc_dark_mass(plx_raw, plx_err, per_w, per_err, a0, a0_err, c3_wd, m1_he, m1_he_err, seed=777)
    mc_zp = mc_dark_mass(plx_zp_corr, plx_err, per_w, per_err, a0, a0_err, c3_wd, m1_he, m1_he_err, seed=780)
    mc_dwd = mc_dark_mass(plx_zp_corr, plx_err, per_w, per_err, a0, a0_err, c3_wd, m1_tot_dwd, 0.12, seed=779)

    return {
        "teff_k": round(teff_fit, 1),
        "teff_err_k": round(teff_err, 1),
        "logg_phot": round(logg_fit, 3),
        "logg_phot_err": round(logg_err, 3),
        "r1_rsun": round(r1_rsun, 5),
        "r1_err_rsun": round(r1_err, 5),
        "m1_wd_msun": round(m1_he, 3),
        "m1_wd_lo": round(m1_he_lo, 3),
        "m1_wd_hi": round(m1_he_hi, 3),
        "m_tauris_savonije_pop1": round(m_ts1, 3),
        "m_tauris_savonije_pop2": round(m_ts2, 3),
        "inner_dwd_tot_msun": round(m1_tot_dwd, 3),
        "mc_m2_he_wd": mc_he,
        "mc_m2_he_wd_zp_corrected": mc_zp,
        "mc_m2_he_wd_zp_corrected_coupled_m1_plx": mc_he_coupled,
        "mc_m2_inner_dwd": mc_dwd,
        "m2_at_elm_0p25": round(solve_m2_from_mass_function(mc_he["f_astro_med"], 0.25), 3),
    }


if __name__ == "__main__":
    res = fit_wdj1039_montreal_da()
    print(json.dumps(res, indent=2))

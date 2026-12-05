"""Step 3: ephemeris-locked fits of raw Gaia DR4 epoch RVs.

Input RVs: data_epochs/flagship_raw_epoch_rvs.csv, downloaded from Gaia@AIP
`gaiadr4.rvs_epoch_parameters_single` (asynchronous TAP; 100 RVs across 8 sources).

Diagnostics:
  * Delta BIC and K1 uncertainty are rescaled by sqrt(chi2_nu) whenever chi2_nu > 1.
  * Pairs of RVs separated by < 1 d that differ by > 5 sigma (and > 3 sigma) are reported; any > 3 sigma
    < 1 d jump disqualifies confirmation as probable inner-binary / triple motion.
  * RVs flagged rv_outlier_probability > 0.5 are reported, and both fits (with/without) are printed.
  * K1_locked is compared with the astrometric prediction (z-score), and Delta BIC < 10 is "not confirmed".
  * Gaia transit_id -> TCB conversion via orbit_physics.transit_id_to_tcb updates WDJ1039 transit times.
Output: catalogs/epoch_rv_verification.csv, data_epochs/wdj1039_nss_transits.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

from orbit_physics import kepler_E, transit_id_to_tcb

ROOT = Path(__file__).resolve().parent.parent
CAT, EPOCH = ROOT / "catalogs", ROOT / "data_epochs"


def locked_fit(t, v, e, P, ecc, T0, omega):
    """(gamma, K1) linear fit with (P, e, T0, omega) fixed to the astrometric solution.
    obs_time_rv is days since J2010.0; NSS t_periastron is relative to J2017.5 (= J2010.0 + 2739.375 d)."""
    e = np.maximum(e, 0.35)
    M = np.mod(2 * np.pi * ((t - 2739.375) - T0) / P, 2 * np.pi)
    E = kepler_E(M, ecc)
    nu = np.arctan2(np.sqrt(1 - ecc ** 2) * np.sin(E), np.cos(E) - ecc)
    w = np.deg2rad(omega)
    X = np.column_stack([np.ones_like(t), np.cos(nu + w) + ecc * np.cos(w)])
    beta, *_ = np.linalg.lstsq(X / e[:, None], v / e, rcond=None)
    cov = np.linalg.inv((X / e[:, None]).T @ (X / e[:, None]))
    chi2 = float(np.sum(((v - X @ beta) / e) ** 2))
    g0 = np.sum(v / e ** 2) / np.sum(1 / e ** 2)
    chi2_0 = float(np.sum(((v - g0) / e) ** 2))
    n = len(v)
    chi2_nu = chi2 / max(1, n - 2)
    s = max(1.0, chi2_nu)
    return {"n": n, "gamma": float(beta[0]), "k1": float(beta[1]), "k1_err_scaled": float(np.sqrt(cov[1, 1] * s)),
            "chi2_nu": chi2_nu, "dbic_raw": (chi2_0 - chi2) - np.log(n),
            "dbic_scaled": (chi2_0 - chi2) / s - np.log(n)}


def main():
    cat = pd.read_csv(CAT / "gaia_dr4_vetted_candidates.csv")
    rv = pd.read_csv(EPOCH / "flagship_raw_epoch_rvs.csv")
    rows = []
    for sid, g in rv.groupby("source_id"):
        c = cat[cat["source_id"] == sid]
        status = "in catalog" if len(c) else "not in catalog"
        g = g.sort_values("obs_time_rv")
        t, v, e = g["obs_time_rv"].values, g["radial_velocity"].values, g["radial_velocity_error"].values
        dt, dv = np.diff(t), np.abs(np.diff(v))
        jumps = int(np.sum((dt < 1.0) & (dv > 5 * np.hypot(e[1:], e[:-1]))))
        jumps3 = int(np.sum((dt < 1.0) & (dv > 3.0 * np.hypot(e[1:], e[:-1]))))
        max_jump = float(dv[dt < 1.0].max()) if np.any(dt < 1.0) else np.nan
        rec = {"source_id": sid, "catalog_status": status, "n_rv": len(g), "n_jumps_lt1d_gt5sig": jumps,
               "n_jumps_lt1d_gt3sig": jumps3,
               "max_rv_jump_lt1d_kms": max_jump, "n_outlier_prob_gt0p5": int((g["rv_outlier_probability"] > 0.5).sum())}
        if len(c) and len(g) >= 5:
            c = c.iloc[0]
            a_au = c["semi_major_axis"] / c["plx_corr"]
            k1_pred = 29.785 * a_au * abs(np.sin(np.radians(c["inclination"]))) / ((c["period"] / 365.25) * np.sqrt(1 - c["eccentricity"] ** 2))
            for lab, m in [("all", np.ones(len(g), bool)), ("clean", g["rv_outlier_probability"].values <= 0.5)]:
                if m.sum() >= 5:
                    f = locked_fit(t[m], v[m], e[m], c["period"], c["eccentricity"], c["t_periastron"], c["arg_periastron"])
                    rec.update({f"{lab}_{k}": val for k, val in f.items()})
            rec["k1_pred"] = float(k1_pred)
            if "clean_k1" in rec:
                rec["z_k1_vs_pred"] = (abs(rec["clean_k1"]) - k1_pred) / rec["clean_k1_err_scaled"]
                rec["confirmed"] = bool(
                    rec["clean_dbic_scaled"] > 10
                    and abs(rec["z_k1_vs_pred"]) < 3
                    and rec["clean_k1"] != 0
                    and jumps3 == 0
                )
        rows.append(rec)
    out = pd.DataFrame(rows)
    out.to_csv(CAT / "epoch_rv_verification.csv", index=False)
    pd.set_option("display.width", 250)
    print(out.to_string(index=False, float_format=lambda x: f"{x:.2f}"))

    tr = pd.read_csv(EPOCH / "wdj1039_nss_transits.csv")
    old = tr["t_gaia_days"].copy()
    tr["t_gaia_days"] = transit_id_to_tcb(tr["transit_id"].values)
    tr.to_csv(EPOCH / "wdj1039_nss_transits.csv", index=False)
    print(f"\nWDJ1039 transit times regenerated from transit_id (max |change| vs stored file = {np.max(np.abs(tr['t_gaia_days'] - old)) * 86400:.0f} s)")


if __name__ == "__main__":
    main()

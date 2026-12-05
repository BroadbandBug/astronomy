"""Orbit/mass helpers for the dark-companion search (rewritten during the red-team remediation).

Correlation-vector layout (verified empirically on Gaia DR4 `nss_two_body_orbit`, see
`src/verify_correlation_order.py`): the vector is the column-major upper triangle (no diagonal) of
  Orbital          (bit_index 8191,  12x12): ra, dec, parallax, pmra, pmdec, a0, omega, Omega, i, e, P, T0
  AstroSpectroSB1  (bit_index 32767, 14x14): ra, dec, parallax, pmra, pmdec, a0, omega, Omega, i, ., ., e, P, T0
The first draft assumed (parallax=2, period=5, a0=11), i.e. it used a0 as the period and T0 as a0.
"""
import json

import numpy as np
from scipy.optimize import brentq

CORR_INDEX = {  # solution_type -> (n_params, {name: index})
    "Orbital": (12, {"parallax": 2, "semi_major_axis": 5, "arg_periastron": 6, "pos_ascending_node": 7,
                     "inclination": 8, "eccentricity": 9, "period": 10, "t_periastron": 11}),
    "AstroSpectroSB1": (14, {"parallax": 2, "semi_major_axis": 5, "arg_periastron": 6, "pos_ascending_node": 7,
                             "inclination": 8, "eccentricity": 11, "period": 12, "t_periastron": 13}),
}

# Main-sequence dwarfs, rounded from the Pecaut & Mamajek (2013; 2022 update) table:
# mass [Msun], absolute Gaia G, (BP-RP)
PM_TABLE = np.array([
    [0.090, 16.0, 4.40], [0.100, 14.6, 3.95], [0.160, 12.6, 3.25], [0.230, 11.4, 2.85], [0.370, 10.1, 2.45],
    [0.440, 9.4, 2.20], [0.500, 8.8, 2.00], [0.570, 8.2, 1.84], [0.640, 7.5, 1.60], [0.690, 6.85, 1.43],
    [0.780, 6.2, 1.15], [0.880, 5.6, 0.98], [0.980, 4.95, 0.89], [1.000, 4.67, 0.82], [1.080, 4.25, 0.76],
    [1.180, 3.85, 0.68], [1.330, 3.30, 0.58], [1.470, 2.85, 0.50], [1.610, 2.45, 0.43], [1.860, 1.92, 0.25],
    [2.180, 1.40, 0.10], [2.340, 1.10, 0.00], [2.750, 0.40, -0.08], [3.380, -0.40, -0.15],
])
M_G_SUN = 4.67


def ms_abs_g(mass):
    """Absolute G of a main-sequence dwarf of the given mass (log-mass interpolation)."""
    return np.interp(np.log10(np.clip(mass, 0.09, 3.38)), np.log10(PM_TABLE[:, 0]), PM_TABLE[:, 1])


def ms_lum_g(mass):
    """G-band luminosity relative to the Sun, continuous in mass (replaces the old m**4.5 law)."""
    return 10.0 ** (-0.4 * (ms_abs_g(mass) - M_G_SUN))


def ms_mass_from_abs_g(abs_g):
    order = np.argsort(PM_TABLE[:, 1])
    return 10.0 ** np.interp(abs_g, PM_TABLE[order, 1], np.log10(PM_TABLE[order, 0]))


def ms_abs_g_at_colour(bp_rp0):
    order = np.argsort(PM_TABLE[:, 2])
    return np.interp(bp_rp0, PM_TABLE[order, 2], PM_TABLE[order, 1])


def solve_m2_from_mass_function(f_m: float, m1: float) -> float:
    """Solve M2^3 / (M1 + M2)^2 = f_m for a dark companion."""
    if not np.isfinite(f_m) or f_m <= 0 or not np.isfinite(m1) or m1 <= 0:
        return np.nan
    return float(brentq(lambda m2: m2 ** 3 / (m1 + m2) ** 2 - f_m, 1e-6, 1e4))


def corr_subset(corr_vec, solution_type: str, names=("parallax", "period", "semi_major_axis")) -> np.ndarray | None:
    """Correlation sub-matrix for the named parameters, or None if the layout is not verified."""
    if solution_type not in CORR_INDEX or corr_vec is None:
        return None
    vec = json.loads(corr_vec) if isinstance(corr_vec, str) else list(corr_vec)
    n, idx = CORR_INDEX[solution_type]
    if len(vec) != n * (n - 1) // 2:
        return None
    full = unpack_corr(vec, n)
    k = [idx[nm] for nm in names]
    sub = full[np.ix_(k, k)]
    if np.linalg.eigvalsh(sub).min() <= 1e-8:
        return None
    return sub


def unpack_corr(vec, n: int) -> np.ndarray:
    """Unpack a column-major upper-triangle vector (no diagonal) into an n x n correlation matrix."""
    c = np.eye(n)
    k = 0
    for j in range(1, n):
        for i in range(j):
            c[i, j] = c[j, i] = float(vec[k])
            k += 1
    return c


def mc_dark_mass(plx, plx_err, per, per_err, a0, a0_err, corr3, m1, m1_err, n_samples=12000, seed=42) -> dict:
    """Monte Carlo M2 posterior for a dark companion (photocentre = primary), with correlated
    (parallax, period, a0) draws. `plx` should already include the parallax zero-point correction."""
    rng = np.random.default_rng(seed)
    c = corr3 if corr3 is not None else np.eye(3)
    sig = np.array([plx_err, per_err, a0_err])
    draws = rng.multivariate_normal([plx, per, a0], np.outer(sig, sig) * c, size=n_samples)
    p, P, a = draws.T
    m1s = np.clip(rng.normal(m1, m1_err, n_samples), 0.08, None)
    ok = (p > 0) & (P > 0) & (a > 0)
    f = (a[ok] / p[ok]) ** 3 / (P[ok] / 365.25) ** 2
    m1v = m1s[ok]
    m2 = np.maximum(f, (f * m1v ** 2) ** (1 / 3)) + 0.5 * f
    for _ in range(30):  # Newton on m2^3 - f (m1 + m2)^2 = 0
        g = m2 ** 3 - f * (m1v + m2) ** 2
        gp = 3 * m2 ** 2 - 2 * f * (m1v + m2)
        m2 = np.maximum(1e-5, m2 - g / gp)
    q = np.percentile(m2, [5, 16, 50, 84, 95])
    return {"m2_p05": q[0], "m2_p16": q[1], "m2_med": q[2], "m2_p84": q[3], "m2_p95": q[4],
            "f_astro_med": float(np.median(f)), "p_gt_1p38": float(np.mean(m2 >= 1.38)),
            "p_gt_2p15": float(np.mean(m2 >= 2.15)), "n_used": int(ok.sum())}


def luminous_companion_ratio(abs_g_sys, plx, per, a0, config="single") -> float:
    """Self-consistent photocentre test (AMRF-style, Shahaf et al. 2019).

    For a luminous companion of total mass Mc ("single" MS star or "twin" MS+MS pair of Mc/2 each),
    the primary must supply the rest of the observed system light, which fixes M1(Mc). The photocentre
    semi-major axis is then a0 = a_rel * |Mc/(M1+Mc) - beta|, with beta = L2 / (L1 + L2).
    Returns a0_obs / max_Mc(a0_pred): values > 1 mean NO luminous configuration of that kind can
    produce the observed orbit.
    """
    L_tot = 10.0 ** (-0.4 * (abs_g_sys - M_G_SUN))
    best = 0.0
    for mc in np.geomspace(0.08, 8.0, 400):
        L2 = ms_lum_g(mc) if config == "single" else 2.0 * ms_lum_g(mc / 2.0)
        L1 = L_tot - L2
        if L1 <= 0:
            break
        m1 = float(ms_mass_from_abs_g(M_G_SUN - 2.5 * np.log10(L1)))
        a_rel_mas = plx * ((m1 + mc) * (per / 365.25) ** 2) ** (1 / 3)
        a0_pred = a_rel_mas * abs(mc / (m1 + mc) - L2 / (L1 + L2))
        best = max(best, a0_pred)
    return float(a0 / best) if best > 0 else np.inf


def campbell_to_thiele_innes(a0, inc_deg, w_deg, om_deg):
    inc, w, Om = np.deg2rad(inc_deg), np.deg2rad(w_deg), np.deg2rad(om_deg)
    A = a0 * (np.cos(w) * np.cos(Om) - np.sin(w) * np.sin(Om) * np.cos(inc))
    B = a0 * (np.cos(w) * np.sin(Om) + np.sin(w) * np.cos(Om) * np.cos(inc))
    F = a0 * (-np.sin(w) * np.cos(Om) - np.cos(w) * np.sin(Om) * np.cos(inc))
    G = a0 * (-np.sin(w) * np.sin(Om) + np.cos(w) * np.cos(Om) * np.cos(inc))
    return A, B, F, G


def kepler_E(M, e):
    E = M.copy() if e < 0.8 else np.full_like(M, np.pi)
    for _ in range(50):
        dE = -(E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E += dE
        if np.max(np.abs(dE)) < 1e-12:
            break
    return E


def thiele_innes_orbit_xy(t, period, t_peri, ecc, A, B, F, G):
    """Photocentre offsets (Delta alpha*, Delta delta) in mas."""
    E = kepler_E(np.mod(2 * np.pi * (t - t_peri) / period, 2 * np.pi), ecc)
    X, Y = np.cos(E) - ecc, np.sqrt(1 - ecc ** 2) * np.sin(E)
    return B * X + G * Y, A * X + F * Y


def transit_id_to_tcb(transit_id):
    """Gaia transit_id -> TCB (JD - 2455197.5). OBMT[ns] = (transit_id >> 5) * 50; the OBMT->TCB map is
    linear to <1e-3 d over DR4 (calibrated on gaiadr4.commanded_scan_law: OBMT 2.3293e16 ns = 1666.4385 d,
    4.7495e16 ns = 1946.5543 d)."""
    obmt_ns = (np.asarray(transit_id, dtype=np.int64) >> 5).astype(float) * 50.0
    return 1666.43849 + (obmt_ns - 2.3292998211926112e16) * (1.0 / 86400e9)

"""Astrophysical mass-function solvers, covariance-aware posteriors, MS-triple luminosity tests, and Thiele-Innes orbits."""
import json
import numpy as np
from scipy.optimize import brentq


def solve_m2_from_mass_function(f_m: float, m1: float, sin_i: float = 1.0, beta: float = 0.0) -> float:
    """Solve (M2 - beta*(M1 + M2))^3 / (M1 + M2)^2 = f_m (or (M2*sin_i)^3 / (M1 + M2)^2 = f_m) for M2 [Msun]."""
    if not np.isfinite(f_m) or f_m <= 0 or not np.isfinite(m1) or m1 < 0:
        return np.nan

    def eq(m2: float) -> float:
        if beta > 0:
            eff = m2 - beta * (m1 + M2_val) if False else m2 - beta * (m1 + m2)
            if eff <= 0:
                return -f_m
            return (eff ** 3) / ((m1 + m2) ** 2) - f_m
        return ((m2 * sin_i) ** 3) / ((m1 + m2) ** 2) - f_m

    lo = 1e-5
    hi = max(50.0, 4.0 * f_m + 4.0 * m1 + 10.0)
    while eq(hi) < 0 and hi < 1e5:
        hi *= 4.0
    if eq(hi) < 0:
        return np.nan
    return float(brentq(eq, lo, hi, xtol=1e-8))


def extract_plx_per_a0_corr(corr_vec: str | list | None) -> np.ndarray:
    """Extract the 3x3 correlation submatrix for (parallax=2, period=5, semi_major_axis=11)
    from Gaia DR4's upper-triangle column-major 66-element (12x12) or 91-element (14x14) vector.
    """
    if corr_vec is None or (isinstance(corr_vec, float) and np.isnan(corr_vec)):
        return np.eye(3)
    vec = json.loads(corr_vec) if isinstance(corr_vec, str) else list(corr_vec)
    if len(vec) not in (66, 91):
        return np.eye(3)
    c_pp = float(vec[5 * 4 // 2 + 2])
    c_pa = float(vec[11 * 10 // 2 + 2])
    c_qa = float(vec[11 * 10 // 2 + 5])
    c3 = np.array([[1.0, c_pp, c_pa], [c_pp, 1.0, c_qa], [c_pa, c_qa, 1.0]], dtype=float)
    if np.linalg.eigvalsh(c3).min() <= 1e-6:
        return np.eye(3)
    return c3


def unpack_12x12_corr(corr_vec: str | list) -> np.ndarray:
    """Unpack the full 12x12 NSS orbital correlation matrix from its 66-element upper-triangle vector."""
    vec = json.loads(corr_vec) if isinstance(corr_vec, str) else list(corr_vec)
    c12 = np.eye(12, dtype=float)
    idx = 0
    for j in range(1, 12):
        for i in range(j):
            c12[i, j] = c12[j, i] = float(vec[idx])
            idx += 1
    return c12


def mc_m2_cov_posterior(
    plx_mas: float,
    plx_err: float,
    period_days: float,
    period_err: float,
    a0_mas: float,
    a0_err: float,
    corr_3x3: np.ndarray | None,
    m1_msun: float,
    m1_err: float,
    n_samples: int = 12000,
    seed: int = 42,
) -> dict:
    """Covariance-aware Monte Carlo propagation for dark-companion mass M2 (F2/F1 = 0)."""
    rng = np.random.default_rng(seed)
    c3 = corr_3x3 if corr_3x3 is not None else np.eye(3)
    means = np.array([plx_mas, period_days, a0_mas], dtype=float)
    sigs = np.array([max(plx_err, 1e-6), max(period_err, 1e-6), max(a0_err, 1e-6)], dtype=float)
    cov = np.outer(sigs, sigs) * c3
    draws = rng.multivariate_normal(means, cov, size=n_samples)
    plx, per, a0 = draws[:, 0], draws[:, 1], draws[:, 2]
    m1 = np.clip(rng.normal(m1_msun, max(m1_err, 0.025), n_samples), 0.08, 50.0)

    valid = (a0 > 0) & (plx > 0.05) & (per > 0.1)
    f_v = ((a0[valid] / plx[valid]) ** 3) / ((per[valid] / 365.25) ** 2)
    m1_v = m1[valid]

    m2_v = np.maximum(f_v, (f_v * (m1_v ** 2)) ** (1.0 / 3.0)) + 0.5 * f_v
    for _ in range(18):
        g = (m2_v ** 3) - f_v * ((m1_v + m2_v) ** 2)
        gp = 3.0 * (m2_v ** 2) - 2.0 * f_v * (m1_v + m2_v)
        m2_v = np.maximum(1e-5, m2_v - g / gp)

    if len(m2_v) < 100:
        return {"m2_med": np.nan, "m2_p16": np.nan, "m2_p84": np.nan, "m2_p05": np.nan, "f_med": np.nan}

    p05, p16, p50, p84, p95 = np.percentile(m2_v, [5, 16, 50, 84, 95])
    fp16, fp50, fp84 = np.percentile(f_v, [16, 50, 84])
    return {
        "m2_med": float(p50),
        "m2_p16": float(p16),
        "m2_p84": float(p84),
        "m2_p05": float(p05),
        "m2_p95": float(p95),
        "f_med": float(fp50),
        "f_p16": float(fp16),
        "f_p84": float(fp84),
        "p_gt_1p38": float(np.mean(m2_v >= 1.38)),
        "p_gt_1p4": float(np.mean(m2_v >= 1.40)),
        "p_gt_2p15": float(np.mean(m2_v >= 2.15)),
    }


def ms_g_band_luminosity_solar(mass_msun: float) -> float:
    """Empirical main-sequence G-band luminosity L_G / L_G,sun (Pecaut & Mamajek / Eker et al. 2018)."""
    m = max(float(mass_msun), 0.08)
    if m < 0.43:
        return 0.12 * (m ** 2.8)
    if m < 1.05:
        return m ** 4.5
    if m < 2.0:
        return m ** 4.0
    return 1.4 * (m ** 3.5)


def luminous_companion_flux_ratios(m1_msun: float, lum1_lsun: float, m2_msun: float) -> dict:
    """Expected G-band flux ratio F2/F1 if M2 were a single MS star or an equal-mass MS+MS inner pair."""
    l1 = lum1_lsun if (np.isfinite(lum1_lsun) and lum1_lsun > 0) else ms_g_band_luminosity_solar(m1_msun)
    return {
        "flux_ratio_if_single_ms": ms_g_band_luminosity_solar(m2_msun) / l1,
        "flux_ratio_if_inner_ms_binary": (2.0 * ms_g_band_luminosity_solar(0.5 * m2_msun)) / l1,
        "flux_ratio_if_inner_ms_triple": (3.0 * ms_g_band_luminosity_solar(m2_msun / 3.0)) / l1,
    }


def kepler_solve_eccentric_anomaly(mean_anom: np.ndarray, ecc: float) -> np.ndarray:
    """Solve M = E - e*sin(E) for eccentric anomaly E."""
    E = mean_anom.copy() if ecc < 0.8 else np.full_like(mean_anom, np.pi)
    for _ in range(25):
        f = E - ecc * np.sin(E) - mean_anom
        fp = 1.0 - ecc * np.cos(E)
        dE = -f / fp
        E = E + dE
        if np.max(np.abs(dE)) < 1e-11:
            break
    return E


def campbell_to_thiele_innes(a0: float, inc_deg: float, w_deg: float, om_deg: float) -> tuple[float, float, float, float]:
    """Convert Campbell orbital elements (a0 [mas], i, omega, Omega [deg]) to Thiele-Innes (A, B, F, G) [mas]."""
    inc = np.deg2rad(inc_deg)
    w = np.deg2rad(w_deg)
    Om = np.deg2rad(om_deg)
    A = a0 * (np.cos(w) * np.cos(Om) - np.sin(w) * np.sin(Om) * np.cos(inc))
    B = a0 * (np.cos(w) * np.sin(Om) + np.sin(w) * np.cos(Om) * np.cos(inc))
    F = a0 * (-np.sin(w) * np.cos(Om) - np.cos(w) * np.sin(Om) * np.cos(inc))
    G = a0 * (-np.sin(w) * np.sin(Om) + np.cos(w) * np.cos(Om) * np.cos(inc))
    return float(A), float(B), float(F), float(G)


def thiele_innes_orbit_xy(
    t_days: np.ndarray,
    period: float,
    t_periastron: float,
    ecc: float,
    A: float,
    B: float,
    F: float,
    G: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute sky-plane photocentric orbital offset (Delta_alpha*, Delta_delta) in mas."""
    M = np.mod(2.0 * np.pi * ((t_days - t_periastron) / period), 2.0 * np.pi)
    E = kepler_solve_eccentric_anomaly(M, float(ecc))
    X = np.cos(E) - ecc
    Y = np.sqrt(max(0.0, 1.0 - ecc * ecc)) * np.sin(E)
    return B * X + G * Y, A * X + F * Y

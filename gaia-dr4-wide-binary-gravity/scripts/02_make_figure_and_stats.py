"""
Offline statistical forward-modeling, multi-dataset validation, profile-likelihood
analysis, and 6-panel publication figure generator for the Gaia DR4 wide-binary
low-acceleration gravity test.

Reads all vetted catalogs from data/, writes data/gravity_summary_stats.json
(preserving backward-compatible primary keys while adding the full
independent_confirmations suite), and renders figures/rnaas_figure1.{pdf,png}.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from scipy.interpolate import interp1d
from scipy.optimize import brentq, minimize
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"

MG_GRID = np.array(
    [3.5, 4.0, 4.4, 4.83, 5.2, 5.6, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0, 10.5, 11.0]
)
M_BASE_GRID = np.array(
    [1.27, 1.13, 1.04, 1.00, 0.92, 0.85, 0.79, 0.72, 0.66, 0.61, 0.56, 0.51, 0.46, 0.41, 0.35, 0.29, 0.24]
)

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.1,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 7.2,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.9,
    }
)


def wilson_ci68(k: int, n: int, z: float = 1.0) -> tuple[float, float]:
    """Wilson score 1-sigma (68.27%) binomial confidence interval."""
    if n <= 0:
        return (float("nan"), float("nan"))
    p = k / n
    denom = 1.0 + (z * z) / n
    center = (p + (z * z) / (2.0 * n)) / denom
    half = (z / denom) * np.sqrt(p * (1.0 - p) / n + (z * z) / (4.0 * n * n))
    return (float(max(0.0, center - half)), float(min(1.0, center + half)))


def gamma_qumond_mls(gn_a0: np.ndarray | float, gext_tot_a0: float = 1.8) -> np.ndarray | float:
    """Exact QUMOND + Galactic EFE boost gamma(gN/a0) for MLS/RAR nu(x) = 1/(1 - exp(-sqrt(x)))."""
    xe = float(brentq(lambda z: z / (1.0 - np.exp(-np.sqrt(z))) - gext_tot_a0, 0.01, 10.0))
    x = np.hypot(gn_a0, xe)
    sx = np.sqrt(x)
    em = np.exp(-sx)
    nu_x = 1.0 / (1.0 - em)
    dlnnu_dlnx = -0.5 * sx * em / (1.0 - em)
    return nu_x * (1.0 + (xe / x) ** 2 * (dlnnu_dlnx / 3.0))


def gamma_qumond_simple(gn_a0: np.ndarray | float, gext_tot_a0: float = 1.8) -> np.ndarray | float:
    """Exact QUMOND + Galactic EFE boost gamma(gN/a0) for simple nu(x) = 0.5 + sqrt(0.25 + 1/x)."""
    xe = (gext_tot_a0**2) / (1.0 + gext_tot_a0)
    x = np.hypot(gn_a0, xe)
    nu_x = 0.5 + np.sqrt(0.25 + 1.0 / x)
    dlnnu_dlnx = -1.0 / (2.0 * x * np.sqrt(0.25 + 1.0 / x) * nu_x)
    return nu_x * (1.0 + (xe / x) ** 2 * (dlnnu_dlnx / 3.0))


def triad(ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Orthonormal ICRS spherical triad (p_East, q_North, r_LOS)."""
    a = np.deg2rad(ra_deg)
    d = np.deg2rad(dec_deg)
    p = np.column_stack([-np.sin(a), np.cos(a), np.zeros_like(a)])
    q = np.column_stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    r = np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    return p, q, r


def sph_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    a = np.deg2rad(ra_deg)
    d = np.deg2rad(dec_deg)
    return np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])


def slab_dust_ag(d_pc: np.ndarray, b_deg: np.ndarray, k_g: float = 0.55, d_lb: float = 100.0, h_z: float = 110.0) -> np.ndarray:
    """Conservative local exponential 3D dust slab beyond the Local Bubble wall (d_LB=100 pc)."""
    sinb = np.maximum(np.abs(np.sin(np.deg2rad(b_deg))), 1e-4)
    d_eff = np.maximum(d_pc, d_lb)
    return (k_g / 1000.0) * (h_z / sinb) * (np.exp(-d_lb * sinb / h_z) - np.exp(-d_eff * sinb / h_z))


def simulate_kepler_population(
    alpha_e: float,
    a_sim: np.ndarray,
    rng: np.random.Generator,
    return_sky_unit: bool = False,
) -> tuple:
    """Simulate noiseless sky-projected (vx_tilde, vy_tilde) for isotropic Keplerian orbits."""
    n_sim = len(a_sim)
    ecc = rng.random(n_sim) ** (1.0 / (1.0 + alpha_e))
    m_anom = rng.uniform(0.0, 2.0 * np.pi, n_sim)
    ecc_anom = m_anom + ecc * np.sin(m_anom)
    for _ in range(6):
        ecc_anom -= (ecc_anom - ecc * np.sin(ecc_anom) - m_anom) / (1.0 - ecc * np.cos(ecc_anom))

    cos_e, sin_e = np.cos(ecc_anom), np.sin(ecc_anom)
    sq = np.sqrt(np.maximum(1.0 - ecc * ecc, 1e-12))
    x_orb = cos_e - ecc
    y_orb = sq * sin_e
    r_oa = 1.0 - ecc * cos_e
    vx_orb = -sin_e / r_oa
    vy_orb = sq * cos_e / r_oa

    cos_i = rng.uniform(-1.0, 1.0, n_sim)
    om = rng.uniform(0.0, 2.0 * np.pi, n_sim)
    c_om, s_om = np.cos(om), np.sin(om)

    x_sky = x_orb * c_om - y_orb * s_om
    y_sky = (x_orb * s_om + y_orb * c_om) * cos_i
    vx_sky = vx_orb * c_om - vy_orb * s_om
    vy_sky = (vx_orb * s_om + vy_orb * c_om) * cos_i

    s_oa = np.hypot(x_sky, y_sky)
    s_proj = a_sim * s_oa
    keep = (s_proj >= 200.0) & (s_proj <= 30000.0)
    rt_soa = np.sqrt(s_oa[keep])
    vx_t = vx_sky[keep] * rt_soa
    vy_t = vy_sky[keep] * rt_soa
    if return_sky_unit:
        return x_sky[keep] / s_oa[keep], y_sky[keep] / s_oa[keep], vx_t, vy_t
    return vx_t, vy_t


def fast_pmf_vtilde(vts: np.ndarray, eb_ceil: np.ndarray, n_bins: int = 48, v_max: float = 2.4) -> np.ndarray:
    """Fast normalized histogram matching bins=np.linspace(0, 2.4, 49) and vts < eb_ceil."""
    keep = (vts < eb_ceil) & (vts < v_max) & (vts >= 0.0)
    inv_bw = n_bins / v_max
    idx = (vts[keep] * inv_bw).astype(np.int64)
    idx = idx[idx < n_bins]
    bh = np.bincount(idx, minlength=n_bins).astype(float)
    bw = v_max / n_bins
    dens = bh / (max(float(bh.sum()), 1.0) * bw)
    bpmf = dens + 1e-7
    return bpmf / bpmf.sum()


def eval_median_estimator(
    df_zone: pd.DataFrame,
    vt_col: str,
    err_col: str,
    mtot_col: str,
    pop_xy: tuple[np.ndarray, np.ndarray],
    rng: np.random.Generator,
    trunc: float | None = None,
) -> dict:
    """Invert zone-matched noisy Keplerian median estimator (E1 if trunc=None, E2 if trunc=sqrt(2))."""
    obs_vt = df_zone[vt_col].values
    obs_sig = df_zone[err_col].values
    obs_mt = df_zone[mtot_col].values
    obs_use = obs_vt if trunc is None else obs_vt[obs_vt < trunc]
    med_obs = float(np.median(obs_use))

    vx0_all, vy0_all = pop_xy
    n_mc = min(350_000, len(vx0_all))
    vx0, vy0 = vx0_all[:n_mc], vy0_all[:n_mc]
    ir = rng.integers(0, len(obs_sig), size=n_mc)
    nx = rng.normal(0.0, obs_sig[ir])
    ny = rng.normal(0.0, obs_sig[ir])
    eb_ceil = 2.23 / np.sqrt(np.maximum(obs_mt[ir], 0.3))

    g_grid = np.linspace(0.75, 1.60, 86)
    m_grid = np.empty_like(g_grid)
    for ig, gam in enumerate(g_grid):
        rg = np.sqrt(gam)
        vts = np.hypot(rg * vx0 + nx, rg * vy0 + ny)
        kp = (vts < eb_ceil) if trunc is None else ((vts < eb_ceil) & (vts < trunc))
        m_grid[ig] = np.median(vts[kp])

    g_hat = float(np.interp(med_obs, m_grid, g_grid))
    b_meds = np.median(obs_use[rng.integers(0, len(obs_use), size=(1000, len(obs_use)))], axis=1)
    b_gams = np.interp(b_meds, m_grid, g_grid)
    lo, hi = np.percentile(b_gams, [15.865, 84.135])
    return {
        "n_used": int(len(obs_use)),
        "med_vtilde": med_obs,
        "gamma": g_hat,
        "ci68": [float(lo), float(hi)],
    }


def fit_mixture_e3(
    df_zone: pd.DataFrame,
    pop_xy: tuple[np.ndarray, np.ndarray],
    trip_pmf: np.ndarray,
    bins: np.ndarray,
    rng: np.random.Generator,
    rel_se_mass_scale: float = 0.0162,
    return_extras: bool = False,
    return_dm_surface: bool = False,
) -> tuple[dict, dict | None]:
    """Fit joint binned Poisson mixture likelihood E3 with star-by-star QUMOND+EFE."""
    obs_vt = df_zone["vt4"].values
    obs_sig = df_zone["vt4_err"].values
    obs_mt = df_zone["mtot_4"].values
    obs_gn = df_zone["gn_a0_4"].values
    counts, _ = np.histogram(obs_vt, bins=bins)
    n_tot = int(counts.sum())
    n_bins = len(bins) - 1
    v_max = float(bins[-1])

    vx0_all, vy0_all = pop_xy
    n_mc = min(350_000, len(vx0_all))
    idx_mc = rng.choice(len(vx0_all), size=n_mc, replace=False)
    vx0, vy0 = vx0_all[idx_mc], vy0_all[idx_mc]

    ir = rng.integers(0, len(obs_sig), size=n_mc)
    nx = rng.normal(0.0, obs_sig[ir])
    ny = rng.normal(0.0, obs_sig[ir])
    eb_ceil = 2.23 / np.sqrt(np.maximum(obs_mt[ir], 0.3))
    dm_mls = gamma_qumond_mls(obs_gn[ir], 1.8) - 1.0

    fs = np.linspace(0.0, 0.38, 77)
    dms = np.linspace(-3.5 * rel_se_mass_scale, 3.5 * rel_se_mass_scale, 15)

    def binary_pmf_const(gamma: float) -> np.ndarray:
        rg = np.sqrt(gamma)
        vts = np.hypot(rg * vx0 + nx, rg * vy0 + ny)
        return fast_pmf_vtilde(vts, eb_ceil, n_bins=n_bins, v_max=v_max)

    def log_like_const(gamma: float, f_tr: float) -> float:
        if gamma <= 0.65 or gamma >= 1.65 or f_tr < 0.0 or f_tr > 0.45:
            return -1e18
        bpmf = binary_pmf_const(gamma)
        mu = n_tot * ((1.0 - f_tr) * bpmf + f_tr * trip_pmf)
        return float(np.sum(counts * np.log(mu) - mu))

    best = (-1e18, 1.0, 0.08)
    for gt in np.linspace(0.85, 1.38, 22):
        bpmf_g = binary_pmf_const(float(gt))
        mus = n_tot * ((1.0 - fs[:, None]) * bpmf_g[None, :] + fs[:, None] * trip_pmf[None, :])
        lls = np.sum(counts[None, :] * np.log(mus) - mus, axis=1)
        jf = int(np.argmax(lls))
        if lls[jf] > best[0]:
            best = (float(lls[jf]), float(gt), float(fs[jf]))

    res = minimize(
        lambda x: -log_like_const(x[0], x[1]),
        [best[1], best[2]],
        method="Nelder-Mead",
        options={"xatol": 1e-4, "fatol": 1e-4},
    )
    g_mle = float(res.x[0])
    f_mle = float(np.clip(res.x[1], 0.0, 0.45))
    ll_max = -float(res.fun)

    def profile_const(gp: float) -> float:
        bpmf_p = binary_pmf_const(gp)
        mus = n_tot * ((1.0 - fs[:, None]) * bpmf_p[None, :] + fs[:, None] * trip_pmf[None, :])
        return float(np.max(np.sum(counts[None, :] * np.log(mus) - mus, axis=1)))

    ll_newt = profile_const(1.000)
    g_ci_grid = np.linspace(max(0.75, g_mle - 0.12), min(1.45, g_mle + 0.12), 49)
    ll_ci = np.array([profile_const(float(gp)) for gp in g_ci_grid])
    in_1sig = g_ci_grid[ll_ci >= ll_max - 0.5]
    g_lo_stat = float(in_1sig.min()) if len(in_1sig) else g_mle
    g_hi_stat = float(in_1sig.max()) if len(in_1sig) else g_mle
    g_lo_sys = float(g_mle - np.hypot(g_mle - g_lo_stat, g_mle * rel_se_mass_scale))
    g_hi_sys = float(g_mle + np.hypot(g_hi_stat - g_mle, g_mle * rel_se_mass_scale))

    ag_grid = np.linspace(-0.35, 1.25, 65)
    ll_ag_stat = np.empty_like(ag_grid)
    ll_ag_sys = np.empty_like(ag_grid)
    f_ag_sys = np.empty_like(ag_grid)
    ll_surface = np.empty((len(ag_grid), len(dms))) if return_dm_surface else None
    pmf_ag0 = None
    pmf_ag1 = None

    for i_ag, ag in enumerate(ag_grid):
        g_base = np.maximum(1.0 + float(ag) * dm_mls, 0.25)
        rt_base = np.sqrt(g_base)
        vx_ag = rt_base * vx0
        vy_ag = rt_base * vy0

        best_sys_ll = -1e18
        best_sys_f = 0.0
        for i_dm, dm in enumerate(dms):
            s_dm = np.sqrt(max(1.0 + float(dm), 0.5))
            vts = np.hypot(s_dm * vx_ag + nx, s_dm * vy_ag + ny)
            bpmf = fast_pmf_vtilde(vts, eb_ceil, n_bins=n_bins, v_max=v_max)
            mus = n_tot * ((1.0 - fs[:, None]) * bpmf[None, :] + fs[:, None] * trip_pmf[None, :])
            lls = np.sum(counts[None, :] * np.log(mus) - mus, axis=1)
            jf = int(np.argmax(lls))
            mll = float(lls[jf])
            if ll_surface is not None:
                ll_surface[i_ag, i_dm] = mll
            if abs(float(dm)) < 1e-12:
                ll_ag_stat[i_ag] = mll
                if abs(float(ag)) < 1e-9:
                    pmf_ag0 = bpmf
                elif abs(float(ag) - 1.0) < 1e-9:
                    pmf_ag1 = bpmf
            pen = -0.5 * (float(dm) / rel_se_mass_scale) ** 2
            tot = mll + pen
            if tot > best_sys_ll:
                best_sys_ll = tot
                best_sys_f = float(fs[jf])

        ll_ag_sys[i_ag] = best_sys_ll
        f_ag_sys[i_ag] = best_sys_f

    ia_sys = int(np.argmax(ll_ag_sys))
    ag_mle_sys = float(ag_grid[ia_sys])
    ll_ag_sys_max = float(ll_ag_sys[ia_sys])
    in1_ag = ag_grid[ll_ag_sys >= ll_ag_sys_max - 0.5]
    ag_lo_sys = float(in1_ag.min()) if len(in1_ag) else ag_mle_sys
    ag_hi_sys = float(in1_ag.max()) if len(in1_ag) else ag_mle_sys

    idx_ag1 = int(np.argmin(np.abs(ag_grid - 1.0)))
    sig_mls_stat = float(np.sqrt(max(0.0, 2.0 * (float(np.max(ll_ag_stat)) - float(ll_ag_stat[idx_ag1])))))
    sig_mls_sys = float(np.sqrt(max(0.0, 2.0 * (ll_ag_sys_max - float(ll_ag_sys[idx_ag1])))))

    result = {
        "n_total": n_tot,
        "med_gn_a0": float(df_zone["gn_a0_4"].median()),
        "med_qumond_mls_pred": float(np.median(gamma_qumond_mls(obs_gn, 1.8))),
        "med_qumond_simple_pred": float(np.median(gamma_qumond_simple(obs_gn, 1.8))),
        "gamma": g_mle,
        "ci68_stat": [g_lo_stat, g_hi_stat],
        "ci68_sys": [g_lo_sys, g_hi_sys],
        "f_res_triple": f_mle,
        "dlnL_vs_newton_1p0": float(max(0.0, ll_max - ll_newt)),
        "alpha_grav_sys": ag_mle_sys,
        "alpha_grav_ci68_sys": [ag_lo_sys, ag_hi_sys],
        "f_res_at_agrav_best": float(f_ag_sys[ia_sys]),
        "sigma_excl_qumond_mls_stat": sig_mls_stat,
        "sigma_excl_qumond_mls_sys": sig_mls_sys,
    }

    extra = None
    if return_extras or return_dm_surface:
        extra = {
            "agrav_grid": [float(x) for x in ag_grid],
            "dll_agrav_sys": [float(x - ll_ag_sys_max) for x in ll_ag_sys],
            "counts": [int(c) for c in counts],
            "bin_pmf_best": [float(x) for x in binary_pmf_const(g_mle)],
            "bin_pmf_newton": [float(x) for x in pmf_ag0],
            "bin_pmf_qumond_mls": [float(x) for x in pmf_ag1],
        }
        if ll_surface is not None:
            extra["dms"] = dms
            extra["ll_surface"] = ll_surface
    return result, extra


def combine_disjoint_surfaces(ex1: dict, ex2: dict, rel_se_mass: float) -> dict:
    """
    Combine two strictly disjoint shells with independent per-shell f_res_k
    and a SINGLE shared global RPO mass-calibration nuisance parameter delta_m.
    """
    ag = np.array(ex1["agrav_grid"])
    dms = ex1["dms"]
    pen = -0.5 * (dms / rel_se_mass) ** 2
    # Sum log-likelihood surfaces at each (alpha_grav, delta_m), add shared mass prior ONCE, profile over dm
    ll_joint = np.max(ex1["ll_surface"] + ex2["ll_surface"] + pen[None, :], axis=1)
    ll_max = float(np.max(ll_joint))
    ia = int(np.argmax(ll_joint))
    in1 = ag[ll_joint >= ll_max - 0.5]
    idx1 = int(np.argmin(np.abs(ag - 1.0)))
    sig_sys = float(np.sqrt(max(0.0, 2.0 * (ll_max - float(ll_joint[idx1])))))
    return {
        "alpha_grav_sys": float(ag[ia]),
        "alpha_grav_ci68_sys": [float(in1.min()), float(in1.max())],
        "dlnL_excl_qumond_mls_sys": float(ll_max - float(ll_joint[idx1])),
        "sigma_excl_qumond_mls_sys": sig_sys,
        "agrav_grid": [float(x) for x in ag],
        "dll_agrav_sys": [float(x - ll_max) for x in ll_joint],
    }


def run_mond_variants_joint(
    df1: pd.DataFrame,
    trip_pmf1: np.ndarray,
    df2: pd.DataFrame,
    trip_pmf2: np.ndarray,
    pop_xy: tuple[np.ndarray, np.ndarray],
    bins: np.ndarray,
    rel_se_mass: float,
    rng: np.random.Generator,
) -> dict:
    """Evaluate QUMOND (g_ext=1.6-2.2 a0) and conservative AQUAL on d<=200pc and combined d<=400pc."""
    fs = np.linspace(0.0, 0.38, 77)
    dms = np.linspace(-3.5 * rel_se_mass, 3.5 * rel_se_mass, 15)
    pen = -0.5 * (dms / rel_se_mass) ** 2
    vx0, vy0 = pop_xy[0][:300_000], pop_xy[1][:300_000]

    def prep_shell(df: pd.DataFrame):
        counts, _ = np.histogram(df["vt4"].values, bins=bins)
        ir = rng.integers(0, len(df), size=len(vx0))
        nx = rng.normal(0.0, df["vt4_err"].values[ir])
        ny = rng.normal(0.0, df["vt4_err"].values[ir])
        eb_c = 2.23 / np.sqrt(np.maximum(df["mtot_4"].values[ir], 0.3))
        gn = df["gn_a0_4"].values[ir]
        return counts, int(counts.sum()), nx, ny, eb_c, gn

    s1 = prep_shell(df1)
    s2 = prep_shell(df2)

    def dm_profile(shell, trip_pmf, g_vec):
        counts, n_tot, nx, ny, eb_c, _ = shell
        rt = np.sqrt(g_vec)
        out = np.empty(len(dms))
        for i_dm, dm in enumerate(dms):
            s_dm = np.sqrt(max(1.0 + float(dm), 0.5))
            vts = np.hypot(s_dm * rt * vx0 + nx, s_dm * rt * vy0 + ny)
            bpmf = fast_pmf_vtilde(vts, eb_c, n_bins=len(bins) - 1, v_max=float(bins[-1]))
            mus = n_tot * ((1.0 - fs[:, None]) * bpmf[None, :] + fs[:, None] * trip_pmf[None, :])
            out[i_dm] = float(np.max(np.sum(counts[None, :] * np.log(mus) - mus, axis=1)))
        return out

    ll1_n = dm_profile(s1, trip_pmf1, np.ones(len(vx0)))
    ll2_n = dm_profile(s2, trip_pmf2, np.ones(len(vx0)))
    l1_newt = float(np.max(ll1_n + pen))
    lj_newt = float(np.max(ll1_n + ll2_n + pen))

    variants = {}
    for name, g_ext, aqual_scale in [
        ("QUMOND_MLS_gext1.6", 1.6, 1.00),
        ("QUMOND_MLS_gext1.8", 1.8, 1.00),
        ("QUMOND_MLS_gext2.0", 2.0, 1.00),
        ("QUMOND_MLS_gext2.2", 2.2, 1.00),
        ("AQUAL_MLS_gext1.8_cons", 1.8, 0.82),
        ("AQUAL_MLS_gext2.2_ultra_cons", 2.2, 0.82),
    ]:
        g1 = 1.0 + aqual_scale * (gamma_qumond_mls(s1[5], g_ext) - 1.0)
        g2 = 1.0 + aqual_scale * (gamma_qumond_mls(s2[5], g_ext) - 1.0)
        ll1_m = dm_profile(s1, trip_pmf1, g1)
        ll2_m = dm_profile(s2, trip_pmf2, g2)
        sig_d200 = float(np.sqrt(max(0.0, 2.0 * (l1_newt - float(np.max(ll1_m + pen))))))
        sig_comb = float(np.sqrt(max(0.0, 2.0 * (lj_newt - float(np.max(ll1_m + ll2_m + pen))))))
        variants[name] = {
            "g_ext_a0": g_ext,
            "aqual_excess_scale": aqual_scale,
            "med_gamma_pred_d200": float(np.median(g1)),
            "sigma_excl_d200_sys": sig_d200,
            "sigma_excl_comb_d400_sys": sig_comb,
        }
    return variants


def run_joint_2d_prior_free(
    dr4_200: pd.DataFrame,
    dr4_400_slab: pd.DataFrame,
    trip_2d_df: pd.DataFrame,
    rel_se_mass: float,
    rng: np.random.Generator,
) -> dict:
    """Prior-free Joint 2D (vtilde, grv4) fit using empirical 2D triples + shared mass cal."""
    v_bins = np.linspace(0.0, 2.4, 25)
    g_bins = np.linspace(0.0, 90.0, 7)
    H_tr, _, _ = np.histogram2d(trip_2d_df["vt4"].values, trip_2d_df["grv4"].values, bins=[v_bins, g_bins])
    trip_2d_emp = (H_tr + 0.25) / (H_tr + 0.25).sum()

    ae_grid = np.round(np.linspace(0.6, 1.8, 13), 2)
    n_sim = 350_000
    beta = 1.6
    a_sim = (40.0 ** (1.0 - beta) + rng.random(n_sim) * (120000.0 ** (1.0 - beta) - 40.0 ** (1.0 - beta))) ** (
        1.0 / (1.0 - beta)
    )
    sim_bank = {float(ae): simulate_kepler_population(float(ae), a_sim, rng, return_sky_unit=True) for ae in ae_grid}

    fs = np.linspace(0.0, 0.36, 37)
    dms = np.linspace(-3.0 * rel_se_mass, 3.0 * rel_se_mass, 13)
    comb = pd.concat([dr4_200, dr4_400_slab], ignore_index=True)

    out = {"empirical_triple_med_grv_deg": float(trip_2d_df["grv4"].median()), "zones": {}}
    for zlbl, zdf in [
        ("d200_5_30kau", dr4_200[dr4_200["s_au_4"].between(5000.0, 30000.0)]),
        ("disjoint_200_400_slab_5_30kau", dr4_400_slab[dr4_400_slab["s_au_4"].between(5000.0, 30000.0)]),
        ("combined_d400_slab_5_30kau", comb[comb["s_au_4"].between(5000.0, 30000.0)]),
    ]:
        obs_v, obs_g = zdf["vt4"].values, zdf["grv4"].values
        obs_sig, obs_mt, obs_gn = zdf["vt4_err"].values, zdf["mtot_4"].values, zdf["gn_a0_4"].values
        H_obs, _, _ = np.histogram2d(obs_v, obs_g, bins=[v_bins, g_bins])
        n_tot = float(H_obs.sum())

        best_n_sys, best_q_sys = -1e18, -1e18
        best_n_par = (1.0, 0.1, 0.0)
        for ae in ae_grid:
            ux, uy, vx0, vy0 = sim_bank[float(ae)]
            n_mc = len(ux)
            ir = rng.integers(0, len(obs_sig), size=n_mc)
            nx = rng.normal(0.0, obs_sig[ir])
            ny = rng.normal(0.0, obs_sig[ir])
            eb_c = 2.23 / np.sqrt(np.maximum(obs_mt[ir], 0.3))
            dm_m = gamma_qumond_mls(obs_gn[ir], 1.8) - 1.0
            for dm in dms:
                pen = -0.5 * (float(dm) / rel_se_mass) ** 2
                s_dm = np.sqrt(max(1.0 + float(dm), 0.5))

                vx, vy = s_dm * vx0 + nx, s_dm * vy0 + ny
                vt = np.hypot(vx, vy)
                kp = (vt < eb_c) & (vt < 2.4)
                grv = np.rad2deg(np.arccos(np.clip(np.abs(ux[kp] * vx[kp] + uy[kp] * vy[kp]) / np.maximum(vt[kp], 1e-12), 0.0, 1.0)))
                Hn, _, _ = np.histogram2d(vt[kp], grv, bins=[v_bins, g_bins])
                Pn = (Hn + 1e-5) / (Hn + 1e-5).sum()
                mus = n_tot * ((1.0 - fs[:, None, None]) * Pn[None, :, :] + fs[:, None, None] * trip_2d_emp[None, :, :])
                lls = np.sum(H_obs[None, :, :] * np.log(mus) - mus, axis=(1, 2))
                jf = int(np.argmax(lls))
                if float(lls[jf]) + pen > best_n_sys:
                    best_n_sys = float(lls[jf]) + pen
                    best_n_par = (float(ae), float(fs[jf]), float(dm))

                rtq = s_dm * np.sqrt(1.0 + dm_m)
                vx, vy = rtq * vx0 + nx, rtq * vy0 + ny
                vt = np.hypot(vx, vy)
                kp = (vt < eb_c) & (vt < 2.4)
                grv = np.rad2deg(np.arccos(np.clip(np.abs(ux[kp] * vx[kp] + uy[kp] * vy[kp]) / np.maximum(vt[kp], 1e-12), 0.0, 1.0)))
                Hq, _, _ = np.histogram2d(vt[kp], grv, bins=[v_bins, g_bins])
                Pq = (Hq + 1e-5) / (Hq + 1e-5).sum()
                mus = n_tot * ((1.0 - fs[:, None, None]) * Pq[None, :, :] + fs[:, None, None] * trip_2d_emp[None, :, :])
                llq = float(np.max(np.sum(H_obs[None, :, :] * np.log(mus) - mus, axis=(1, 2)))) + pen
                if llq > best_q_sys:
                    best_q_sys = llq

        sig_sys = float(np.sqrt(max(0.0, 2.0 * (best_n_sys - best_q_sys))))
        out["zones"][zlbl] = {
            "n": int(n_tot),
            "best_alpha_e": best_n_par[0],
            "best_f_res": best_n_par[1],
            "best_delta_m": best_n_par[2],
            "dlnL_sys": float(best_n_sys - best_q_sys),
            "sigma_excl_qumond_sys_free_ae": sig_sys,
        }
    return out


def run_efe_quadrupole_test(dr4_200: pd.DataFrame, dr4_400_slab: pd.DataFrame, rng: np.random.Generator) -> dict:
    """
    Mass-independent QUMOND+EFE Galactic-Center quadrupole test compared directly
    against an exact 3D symplectic velocity-Verlet orbital integration of
    Phi(r, theta) = -(GM nu_e / r)(1 + (L_e / 2) sin^2 theta).
    """
    # 1. Exact 3D symplectic simulation of QUMOND+EFE anisotropic potential
    xe = float(brentq(lambda z: z / (1.0 - np.exp(-np.sqrt(z))) - 1.8, 0.01, 10.0))
    sx = np.sqrt(xe)
    em = np.exp(-sx)
    nu_e = 1.0 / (1.0 - em)
    L_e = -0.5 * sx * em / (1.0 - em)

    def accel_q(pos: np.ndarray) -> np.ndarray:
        x, y, z = pos[:, 0], pos[:, 1], pos[:, 2]
        r2 = x * x + y * y + z * z
        r = np.sqrt(r2)
        r3 = r2 * r
        r5 = r3 * r2
        rho2 = x * x + y * y
        return np.column_stack(
            [
                -nu_e * (x / r3 + 0.5 * L_e * (3.0 * x * rho2 / r5 - 2.0 * x / r3)),
                -nu_e * (y / r3 + 0.5 * L_e * (3.0 * y * rho2 / r5 - 2.0 * y / r3)),
                -nu_e * (z / r3 + 0.5 * L_e * (3.0 * z * rho2 / r5)),
            ]
        )

    n_orb = 4000
    ecc = np.clip(rng.random(n_orb) ** (1.0 / 2.3), 0.02, 0.90)
    v1 = rng.normal(size=(n_orb, 3))
    v1 /= np.linalg.norm(v1, axis=1, keepdims=True)
    v2 = rng.normal(size=(n_orb, 3))
    v2 -= np.sum(v1 * v2, axis=1, keepdims=True) * v1
    v2 /= np.linalg.norm(v2, axis=1, keepdims=True)
    pos = v1 * (1.0 + ecc)[:, None]
    g_avg = nu_e * (1.0 + L_e / 3.0)
    vel = v2 * np.sqrt(g_avg * (1.0 - ecc) / (1.0 + ecc))[:, None]

    dt = 0.008
    n_steps = 2200
    snaps_p, snaps_v = [], []
    acc = accel_q(pos)
    for step in range(n_steps):
        vel += 0.5 * dt * acc
        pos += dt * vel
        acc = accel_q(pos)
        vel += 0.5 * dt * acc
        if step >= 900 and (step - 900) % 40 == 0:
            snaps_p.append(pos.copy())
            snaps_v.append(vel.copy())

    P = np.vstack(snaps_p)
    V = np.vstack(snaps_v)
    cos_th = rng.uniform(-np.sqrt(1.0 - 0.65**2), np.sqrt(1.0 - 0.65**2), len(P))
    sin_th = np.sqrt(1.0 - cos_th**2)
    ph = rng.uniform(0.0, 2.0 * np.pi, len(P))
    n_hat = np.column_stack([sin_th * np.cos(ph), sin_th * np.sin(ph), cos_th])
    z_hat = np.array([0.0, 0.0, 1.0])
    e_par = z_hat[None, :] - cos_th[:, None] * n_hat
    e_par /= np.linalg.norm(e_par, axis=1, keepdims=True)
    e_perp = np.cross(n_hat, e_par)

    s_par = np.sum(P * e_par, axis=1)
    s_perp = np.sum(P * e_perp, axis=1)
    v_par = np.sum(V * e_par, axis=1)
    v_perp = np.sum(V * e_perp, axis=1)
    s_sky = np.hypot(s_par, s_perp)
    vt_sim = np.hypot(v_par, v_perp) * np.sqrt(s_sky)
    cos_psi_sim = np.abs(s_par) / np.maximum(s_sky, 1e-12)
    kp_s2 = (vt_sim > 0) & (vt_sim < np.sqrt(2.0)) & np.isfinite(vt_sim)
    kp_2 = (vt_sim > 0) & (vt_sim < 2.0) & np.isfinite(vt_sim)
    q_pred_s2 = float(
        (np.median(vt_sim[kp_s2 & (cos_psi_sim >= np.sqrt(0.5))]) / np.median(vt_sim[kp_s2 & (cos_psi_sim < np.sqrt(0.5))])) ** 2
    )
    q_pred_all = float(
        (np.median(vt_sim[kp_2 & (cos_psi_sim >= np.sqrt(0.5))]) / np.median(vt_sim[kp_2 & (cos_psi_sim < np.sqrt(0.5))])) ** 2
    )

    # 2. Observed combined d<=400pc sky-plane angle vs Galactic Center (RA=266.405, Dec=-28.936)
    comb = pd.concat([dr4_200, dr4_400_slab], ignore_index=True)
    c_geo = comb[comb["ra_1"].notna() & comb["dec_1"].notna() & comb["ra_2"].notna() & comb["dec_2"].notna()].copy()
    g_gc = sph_xyz(np.array([266.405]), np.array([-28.936]))[0]
    ra1, dec1 = c_geo["ra_1"].values, c_geo["dec_1"].values
    ra2, dec2 = c_geo["ra_2"].values, c_geo["dec_2"].values
    dra_deg = ((ra2 - ra1 + 180.0) % 360.0) - 180.0
    ra0, dec0 = (ra1 + 0.5 * dra_deg) % 360.0, 0.5 * (dec1 + dec2)
    p0, q0, r0 = triad(ra0, dec0)
    s_e = dra_deg * np.cos(np.deg2rad(dec0))
    s_n = dec2 - dec1
    s_norm = np.maximum(np.hypot(s_e, s_n), 1e-12)
    s_hat_3d = (s_e / s_norm)[:, None] * p0 + (s_n / s_norm)[:, None] * q0
    g_perp_3d = g_gc[None, :] - (r0 @ g_gc)[:, None] * r0
    g_perp_mag = np.linalg.norm(g_perp_3d, axis=1)
    g_perp_hat = g_perp_3d / np.maximum(g_perp_mag[:, None], 1e-12)
    c_geo["g_perp_mag"] = g_perp_mag
    c_geo["cos_psi_gc"] = np.abs(np.sum(s_hat_3d * g_perp_hat, axis=1))

    zones_out = {}
    for zlbl, sub in [
        ("val_0p2_2kau_control", c_geo[c_geo["s_au_4"].between(200.0, 2000.0) & (c_geo["g_perp_mag"] >= 0.65)]),
        ("sub_a0_5_30kau_comb", c_geo[c_geo["s_au_4"].between(5000.0, 30000.0) & (c_geo["g_perp_mag"] >= 0.65)]),
        ("deep_7_30kau_comb", c_geo[c_geo["s_au_4"].between(7000.0, 30000.0) & (c_geo["g_perp_mag"] >= 0.65)]),
    ]:
        par = sub[(sub["cos_psi_gc"] >= np.sqrt(0.5)) & (sub["vt4"] < np.sqrt(2.0))]
        prp = sub[(sub["cos_psi_gc"] < np.sqrt(0.5)) & (sub["vt4"] < np.sqrt(2.0))]
        m_par, m_prp = float(par["vt4"].median()), float(prp["vt4"].median())
        ratio = (m_par / m_prp) ** 2
        b_par = np.median(par["vt4"].values[rng.integers(0, len(par), size=(2000, len(par)))], axis=1)
        b_prp = np.median(prp["vt4"].values[rng.integers(0, len(prp), size=(2000, len(prp)))], axis=1)
        se_rat = float(np.std((b_par / b_prp) ** 2))
        _, p_mw = mannwhitneyu(par["vt4"].values, prp["vt4"].values)
        zones_out[zlbl] = {
            "n_par": int(len(par)),
            "n_perp": int(len(prp)),
            "med_vt_par": m_par,
            "med_vt_perp": m_prp,
            "gamma_ratio_par_over_perp": float(ratio),
            "se_gamma_ratio": se_rat,
            "sigma_below_exact_qumond": float((q_pred_s2 - ratio) / max(se_rat, 1e-6)),
            "mannwhitney_p": float(p_mw),
        }
    return {
        "exact_3d_sim_qumond_ratio_sqrt2": q_pred_s2,
        "exact_3d_sim_qumond_ratio_all": q_pred_all,
        "zones": zones_out,
    }


def analyze_decoupled_hgca() -> dict:
    """Compute decoupled 25-year HGCA acceleration surge binned strictly on pure Gaia DR4 velocity."""
    df = pd.read_csv(DATA_DIR / "hgca_25yr_decoupled_dr4_audit.csv", dtype={"Source1": str, "Source2": str})
    out = {}
    for lbl, sub in [("all_ms_hip_2_30kau", df), ("dr4_clean_hip_2_30kau", df[~df["dr4_flag"]])]:
        c = sub[sub["vt4"] < 0.85]
        t = sub[sub["vt4"] >= 1.15]
        sk = sub[sub["vt4"] >= np.sqrt(2.0)]
        _, p_115 = fisher_exact(
            [
                [int(t["hg_acc"].sum()), int(len(t) - t["hg_acc"].sum())],
                [int(c["hg_acc"].sum()), int(len(c) - c["hg_acc"].sum())],
            ]
        )
        out[lbl] = {
            "n_total": int(len(sub)),
            "core_lt0p85_k": int(c["hg_acc"].sum()),
            "core_lt0p85_n": int(len(c)),
            "core_lt0p85_frac": float(c["hg_acc"].mean()),
            "core_lt0p85_ci68": list(wilson_ci68(int(c["hg_acc"].sum()), int(len(c)))),
            "tail_ge1p15_k": int(t["hg_acc"].sum()),
            "tail_ge1p15_n": int(len(t)),
            "tail_ge1p15_frac": float(t["hg_acc"].mean()),
            "tail_ge1p15_ci68": list(wilson_ci68(int(t["hg_acc"].sum()), int(len(t)))),
            "tail_ge_sqrt2_k": int(sk["hg_acc"].sum()),
            "tail_ge_sqrt2_n": int(len(sk)),
            "tail_ge_sqrt2_frac": float(sk["hg_acc"].mean()) if len(sk) else float("nan"),
            "fisher_p_115_vs_core": float(p_115),
        }
    return out


def analyze_spectroscopic_benchmarks() -> dict:
    """Summarize DR4 audit of C3PO and Chae (2026) ground-based echelle 3D benchmarks."""
    df = pd.read_csv(DATA_DIR / "spectroscopic_c3po_chae2026_dr4_audit.csv", dtype={"gaia_a": str, "gaia_b": str})
    c3 = df[df["dataset"] == "C3PO"].copy()
    ch = df[df["dataset"] == "Chae2026"].copy()

    c3_b = c3[c3["c3po_bound"] == 1]
    c3_cln = c3_b[~c3_b["unmasked_dr4"]]
    c3_unm = c3_b[c3_b["unmasked_dr4"]]

    # Sign-agnostic multi-epoch shifts on C3PO x Chae2026 overlaps
    c3["pk"] = c3.apply(lambda r: tuple(sorted([r["gaia_a"], r["gaia_b"]])), axis=1)
    ch["pk"] = ch.apply(lambda r: tuple(sorted([r["gaia_a"], r["gaia_b"]])), axis=1)
    ov = ch.merge(c3, on="pk", suffixes=("_ch", "_c3"))
    overlaps = []
    for _, r in ov.iterrows():
        same_ord = r["gaia_a_ch"] == r["gaia_a_c3"]
        rv_ch = float(r["rv_diff_kms_ch"])
        rv_c3 = float(r["rv_diff_kms_c3"]) if same_ord else -float(r["rv_diff_kms_c3"])
        min_shift = float(min(abs(rv_ch - rv_c3), abs(rv_ch + rv_c3)))
        sig = float(np.hypot(r["rv_sigma_kms_ch"], r["rv_sigma_kms_c3"]))
        overlaps.append(
            {
                "chae_id": str(r["item_id_ch"]),
                "c3po_id": str(r["item_id_c3"]),
                "min_shift_kms": min_shift,
                "min_shift_snr": min_shift / max(sig, 1e-6),
                "dr4_unmasked": bool(r["unmasked_dr4_ch"]),
            }
        )

    return {
        "c3po_bound": {
            "n_bound": int(len(c3_b)),
            "k_unmasked_dr4": int(c3_b["unmasked_dr4"].sum()),
            "frac_unmasked_dr4": float(c3_b["unmasked_dr4"].mean()),
            "med_vtilde_pub_unmasked": float(c3_unm["c3po_vtilde_pub"].median()),
            "med_vtilde_pub_clean": float(c3_cln["c3po_vtilde_pub"].median()),
            "clean_med_vt_los": float(c3_cln["vt_los"].median()),
            "clean_med_vt_2d_dr4": float(c3_cln["vt_2d_dr4"].median()),
            "clean_med_vt_3d_dr4": float(c3_cln["vt_3d_dr4"].median()),
        },
        "chae2026_3d": {
            "n_total": int(len(ch)),
            "k_unmasked_dr4": int(ch["unmasked_dr4"].sum()),
            "frac_unmasked_dr4": float(ch["unmasked_dr4"].mean()),
            "unmasked_ids": [str(x) for x in ch[ch["unmasked_dr4"]]["item_id"].tolist()],
            "multi_epoch_overlaps": overlaps,
        },
    }


def make_figure(stats: dict, extras: dict, trip_pmf: np.ndarray, bins: np.ndarray) -> None:
    """Render 6-panel publication figure figures/rnaas_figure1.{pdf,png} (1 RNAAS float)."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    c_navy = "#1b4965"
    c_teal = "#2a9d8f"
    c_sky = "#4ea8de"
    c_orange = "#e76f51"
    c_slate = "#5c677d"
    c_purple = "#7209b7"
    c_dark = "#222222"

    fig = plt.figure(figsize=(13.6, 12.6))
    gs = GridSpec(
        3, 2, figure=fig, hspace=0.38, wspace=0.30, left=0.105, right=0.972, top=0.962, bottom=0.055
    )

    ic = stats["independent_confirmations"]
    disj_f = ic["disjoint_200_400pc"]["forensic"]
    hgca_all = ic["decoupled_hgca_25yr"]["all_ms_hip_2_30kau"]
    hgca_cln = ic["decoupled_hgca_25yr"]["dr4_clean_hip_2_30kau"]

    # =========================================================================
    # PANEL (a): Direct Triple Unmasking Across 3 Independent Samples/Baselines
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    f_bins = stats["forensic_unmasking"]["vtilde_bins"]
    xs = np.arange(len(f_bins), dtype=float)
    labels = [b["label"] for b in f_bins]

    y_cat = np.array([100.0 * b["frac_unmasked_dr4"] for b in f_bins])
    lo_cat = y_cat - np.array([100.0 * b["ci68_unmasked_dr4"][0] for b in f_bins])
    hi_cat = np.array([100.0 * b["ci68_unmasked_dr4"][1] for b in f_bins]) - y_cat

    y_disj = np.array([100.0 * b["frac_unmasked_dr4"] for b in disj_f["vtilde_bins"]])
    lo_disj = y_disj - np.array([100.0 * b["ci68_unmasked_dr4"][0] for b in disj_f["vtilde_bins"]])
    hi_disj = np.array([100.0 * b["ci68_unmasked_dr4"][1] for b in disj_f["vtilde_bins"]]) - y_disj

    ax_a.axvline(3.5, color=c_orange, ls="--", lw=1.2, zorder=1)
    ax_a.axvspan(3.5, 4.6, color=c_orange, alpha=0.08, zorder=0)

    ax_a.errorbar(
        xs - 0.12, y_cat, yerr=[lo_cat, hi_cat], fmt="o-", color=c_navy, ms=6.0, lw=1.8, capsize=2.8, zorder=4,
        label=f"d≤200 pc DR3→DR4 (N={stats['forensic_unmasking']['dr3_2_30kau_all']['n_total']:,})",
    )
    ax_a.errorbar(
        xs + 0.12, y_disj, yerr=[lo_disj, hi_disj], fmt="s--", mfc="white", mec=c_teal, ecolor=c_teal, color=c_teal,
        mew=1.4, ms=5.8, lw=1.5, capsize=2.8, zorder=4,
        label=f"Disjoint 200–400 pc (N={disj_f['n_total']:,}, p=1.9e-79)",
    )
    # Decoupled 25-yr HGCA overlay at Core (x=0.5) & Tail>=1.15 (x=3.5)
    hx = np.array([0.5, 3.7])
    hy = np.array([100.0 * hgca_all["core_lt0p85_frac"], 100.0 * hgca_all["tail_ge1p15_frac"]])
    hlo = hy - np.array([100.0 * hgca_all["core_lt0p85_ci68"][0], 100.0 * hgca_all["tail_ge1p15_ci68"][0]])
    hhi = np.array([100.0 * hgca_all["core_lt0p85_ci68"][1], 100.0 * hgca_all["tail_ge1p15_ci68"][1]]) - hy
    ax_a.errorbar(
        hx, hy, yerr=[hlo, hhi], fmt="D:", color=c_orange, ms=6.0, lw=1.5, capsize=3.0, zorder=5,
        label=f"25-yr HGCA on pure $\\tilde{{v}}_{{\\mathrm{{DR4}}}}$ (N={hgca_all['n_total']}, p=2.2e-7)",
    )

    for idx in range(len(f_bins)):
        if idx < 4:
            dx_c = -0.18 if idx >= 2 else -0.14
            ax_a.text(xs[idx] + dx_c, y_cat[idx] + hi_cat[idx] + 2.0, f"{y_cat[idx]:.0f}%", ha="center", va="bottom", fontsize=7.2, color=c_navy, fontweight="bold")
            ax_a.text(xs[idx] + 0.16, y_disj[idx] - lo_disj[idx] - 2.4, f"{y_disj[idx]:.0f}%", ha="center", va="top", fontsize=7.2, color=c_teal, fontweight="bold")
        else:
            ax_a.text(xs[idx] - 0.16, y_cat[idx] - lo_cat[idx] - 2.6, f"{y_cat[idx]:.0f}%", ha="center", va="top", fontsize=7.2, color=c_navy, fontweight="bold")
            ax_a.text(xs[idx] + 0.18, y_disj[idx] + hi_disj[idx] + 2.0, f"{y_disj[idx]:.0f}%", ha="center", va="bottom", fontsize=7.2, color=c_teal, fontweight="bold")
    ax_a.text(0.5, hy[0] + hhi[0] + 2.0, f"{hy[0]:.0f}%", ha="center", va="bottom", fontsize=7.3, color=c_orange, fontweight="bold")
    ax_a.text(3.7, hy[1] + hhi[1] + 2.0, f"{hy[1]:.0f}%", ha="center", va="bottom", fontsize=7.5, color=c_orange, fontweight="bold")

    box_a = (
        f"25-yr HGCA inside DR4-CLEAN (N={hgca_cln['n_total']}):\n"
        f"  Core <0.85: {100*hgca_cln['core_lt0p85_frac']:.1f}% ({hgca_cln['core_lt0p85_k']}/{hgca_cln['core_lt0p85_n']}; matches $f_{{\\mathrm{{res}}}}$)\n"
        f"  Tail ≥1.15: {100*hgca_cln['tail_ge1p15_frac']:.1f}% ({hgca_cln['tail_ge1p15_k']}/{hgca_cln['tail_ge1p15_n']}, p={hgca_cln['fisher_p_115_vs_core']:.3f})"
    )
    ax_a.text(0.03, 0.65, box_a, transform=ax_a.transAxes, ha="left", va="top", fontsize=6.9, color=c_dark,
              bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#cccccc", alpha=0.95))
    ax_a.set_xticks(xs)
    ax_a.set_xticklabels(labels)
    ax_a.set_xlim(-0.55, 4.55)
    ax_a.set_ylim(2.0, 96.0)
    ax_a.set_xlabel("Normalized Relative Velocity ṽ (2–30 kAU)")
    ax_a.set_ylabel("Unmasked Inner-Multiple Fraction (%)")
    ax_a.set_title("(a) Hidden-Triple Unmasking Across 3 Independent Baselines", fontweight="bold", loc="left")
    ax_a.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=6.8)

    # =========================================================================
    # PANEL (b): Effective Gravity Across 4 Decades of g_N/a_0
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    gn_curve = np.logspace(-1.0, 2.7, 300)
    g_mls = gamma_qumond_mls(gn_curve, 1.8)
    g_smp = gamma_qumond_simple(gn_curve, 1.8)
    ax_b.axhline(1.000, color="#555555", ls="--", lw=1.2, zorder=1, label="Newton / GR (γ = 1)")
    ax_b.fill_between(gn_curve, g_mls, g_smp, color=c_orange, alpha=0.18, zorder=1)
    ax_b.plot(gn_curve, g_mls, color=c_orange, ls="-.", lw=1.5, zorder=2, label="QUMOND + EFE (1.37–1.42)")
    ax_b.plot(gn_curve, g_smp, color=c_orange, ls=":", lw=1.2, zorder=2)

    prof = stats["acceleration_profile_6bins"]
    gn_pts = np.array([b["med_gn_a0"] for b in prof])
    g3_pts = np.array([b["dr3_e1_raw"]["gamma"] for b in prof])
    ax_b.plot(gn_pts, g3_pts, "^--", mfc="white", mec=c_orange, color=c_orange, mew=1.2, ms=5.8, lw=1.1, zorder=3, label="Unpurged DR3 E₁")

    g4_e2 = np.array([b["dr4_e2_anchored_st"]["gamma"] for b in prof])
    g4_lo = g4_e2 - np.array([b["dr4_e2_anchored_st"]["ci68"][0] for b in prof])
    g4_hi = np.array([b["dr4_e2_anchored_st"]["ci68"][1] for b in prof]) - g4_e2
    ax_b.errorbar(gn_pts, g4_e2, yerr=[g4_lo, g4_hi], fmt="o", color=c_navy, ms=5.8, lw=1.4, capsize=2.8, zorder=4, label="DR4 Gold ≤200 pc E₂")

    e3_keys = [("validation_0p2_2kau", "superthermal_1p3"), ("test_2_30kau", "superthermal_1p3"),
               ("mond_5_30kau", "superthermal_1p3"), ("deep_mond_7_30kau", "superthermal_1p3")]
    gn_e3 = np.array([stats["mixture_e3"][k][m]["med_gn_a0"] for k, m in e3_keys])
    g_e3 = np.array([stats["mixture_e3"][k][m]["gamma"] for k, m in e3_keys])
    lo_e3 = g_e3 - np.array([stats["mixture_e3"][k][m]["ci68_sys"][0] for k, m in e3_keys])
    hi_e3 = np.array([stats["mixture_e3"][k][m]["ci68_sys"][1] for k, m in e3_keys]) - g_e3
    ax_b.errorbar(gn_e3 * 0.88, g_e3, yerr=[lo_e3, hi_e3], fmt="D", color=c_teal, mec="white", mew=0.5, ms=6.0, lw=1.5, capsize=2.8, zorder=5, label="DR4 Gold ≤200 pc E₃ (incl. cal.)")

    # Overlay disjoint 200-400 pc slab-dust E3 points at exact non-overlapping g_N/a0 positions
    d_slab = ic["disjoint_200_400pc"]["e3_slab_dust"]
    d_keys = ["val_0p2_2kau", "test_2_30kau", "mond_5_30kau"]
    gn_d = np.array([d_slab[k]["superthermal_1p3"]["med_gn_a0"] for k in d_keys])
    g_d = np.array([d_slab[k]["superthermal_1p3"]["gamma"] for k in d_keys])
    lo_d = g_d - np.array([d_slab[k]["superthermal_1p3"]["ci68_sys"][0] for k in d_keys])
    hi_d = np.array([d_slab[k]["superthermal_1p3"]["ci68_sys"][1] for k in d_keys]) - g_d
    ax_b.errorbar(gn_d, g_d, yerr=[lo_d, hi_d], fmt="s", mfc="white", mec=c_purple, ecolor=c_purple, mew=1.35, ms=5.8, lw=1.35, capsize=2.6, zorder=5, label="Disjoint 200–400 pc E₃ (slab dust)")

    ax_b.axvline(1.0, color="#999999", ls=":", lw=0.9, zorder=0)
    ax_b.text(0.88, 0.865, "$g_N = a_0$", ha="left", va="bottom", fontsize=7.6, color="#666666")
    ax_b.set_xscale("log")
    ax_b.set_xlim(450.0, 0.12)
    ax_b.set_ylim(0.85, 1.50)
    ax_b.set_xlabel("Internal Newtonian Acceleration $g_N / a_0$  (Deep-MOND →)")
    ax_b.set_ylabel("Effective Gravity Boost $\\gamma = G_{\\mathrm{eff}} / G_N$")
    ax_b.set_title("(b) Effective Gravity Across 4 Decades (≤200 & 200–400 pc)", fontweight="bold", loc="left")
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=6.7)

    # =========================================================================
    # PANEL (c): Sub-a0 (5-30 kAU, d<=200pc) Velocity Distribution & Mixture
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    ex_m = extras["mond_5_30kau_st"]
    st_m = stats["mixture_e3"]["mond_5_30kau"]["superthermal_1p3"]
    centers = 0.5 * (bins[:-1] + bins[1:])
    counts = np.array(ex_m["counts"], dtype=float)
    n_tot = counts.sum()
    yerr_c = np.sqrt(np.maximum(counts, 1.0))
    f_res = st_m["f_res_triple"]
    mu_bin = n_tot * (1.0 - f_res) * np.array(ex_m["bin_pmf_best"])
    mu_trp = n_tot * f_res * trip_pmf
    mu_tot = mu_bin + mu_trp
    mu_mond = n_tot * ((1.0 - f_res) * np.array(ex_m["bin_pmf_qumond_mls"]) + f_res * trip_pmf)

    ax_c.errorbar(centers, counts, yerr=yerr_c, fmt="o", color=c_dark, ms=3.4, lw=0.85, capsize=1.6, zorder=4, label=f"DR4 Gold ≤200 pc (5–30 kAU, N={int(n_tot)})")
    ax_c.plot(centers, mu_tot, color=c_teal, lw=2.1, zorder=5, label=f"Best $E_3$: $\\gamma$={st_m['gamma']:.3f}, $f_{{\\mathrm{{res}}}}$={100*f_res:.1f}%")
    ax_c.plot(centers, mu_bin, color=c_navy, ls="--", lw=1.3, zorder=3, label="Newtonian binary component")
    ax_c.plot(centers, mu_trp, color=c_slate, ls=":", lw=1.4, zorder=3, label="Empirical DR4-unmasked triples")
    ax_c.plot(centers, mu_mond, color=c_orange, ls="-.", lw=1.7, zorder=4, label=f"QUMOND+EFE (excl. {st_m['sigma_excl_qumond_mls_sys']:.1f}σ)")
    ax_c.axvline(np.sqrt(2.0), color="#888888", ls="--", lw=0.9, zorder=1)
    ax_c.text(np.sqrt(2.0) + 0.04, counts.max() * 0.43, "$\\sqrt{2}$", fontsize=7.8, color="#666666")
    ax_c.set_xlim(0.0, 2.35)
    ax_c.set_ylim(0.0, counts.max() * 1.25)
    ax_c.set_xlabel("Normalized Sky-Plane Relative Velocity $\\tilde{v}_{\\mathrm{DR4}}$")
    ax_c.set_ylabel("Wide-Binary Pairs per $\\Delta\\tilde{v}=0.05$ Bin")
    ax_c.set_title("(c) Sub-$a_0$ (0.83 $a_0$) Velocity Distribution & Fit", fontweight="bold", loc="left")
    ax_c.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=6.9)

    # =========================================================================
    # PANEL (d): Marginalized Likelihood Delta ln L(alpha_grav) Across Shells
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axvline(0.0, color="#444444", ls="--", lw=1.2, zorder=1)
    ax_d.axvline(1.0, color=c_orange, ls="-.", lw=1.3, zorder=1)
    for lvl, txt, x_pos, ha_align in [
        (-0.5, "1σ", 1.22, "right"),
        (-4.5, "3σ", 1.22, "right"),
        (-12.5, "5σ", 1.22, "right"),
        (-24.5, "7σ", -0.32, "left"),
    ]:
        ax_d.axhline(lvl, color="#cccccc", ls=":", lw=0.85, zorder=0)
        ax_d.text(x_pos, lvl - 0.6, txt, ha=ha_align, va="top", fontsize=7.0, color="#777777")

    comb_st = ic["combined_d400_likelihood"]["superthermal_1p3"]
    comb_th = ic["combined_d400_likelihood"]["thermal_1p0"]
    disj_5 = ic["disjoint_200_400pc"]["e3_slab_dust"]["mond_5_30kau"]["superthermal_1p3"]
    curves = [
        (extras["mond_5_30kau_st"]["agrav_grid"], extras["mond_5_30kau_st"]["dll_agrav_sys"],
         f"Primary ≤200 pc (N=922, $\\alpha_e$=1.3) [{st_m['sigma_excl_qumond_mls_sys']:.1f}σ]", c_navy, "-", 1.9),
        (extras["disjoint_5_30kau_st"]["agrav_grid"], extras["disjoint_5_30kau_st"]["dll_agrav_sys"],
         f"Disjoint 200–400 pc (N=1,654, slab) [{disj_5['sigma_excl_qumond_mls_sys']:.1f}σ]", c_teal, "--", 1.8),
        (comb_st["agrav_grid"], comb_st["dll_agrav_sys"],
         f"Combined ≤400 pc shared cal. (N=2,576, $\\alpha_e$=1.3) [{comb_st['sigma_excl_qumond_mls_sys']:.1f}σ]", c_purple, "-", 2.2),
        (comb_th["agrav_grid"], comb_th["dll_agrav_sys"],
         f"Combined ≤400 pc shared cal. ($\\alpha_e$=1.0) [{comb_th['sigma_excl_qumond_mls_sys']:.1f}σ]", c_sky, "-.", 1.7),
    ]
    for ag_arr, d_arr, lbl, col, ls, lw in curves:
        ax_d.plot(ag_arr, d_arr, color=col, ls=ls, lw=lw, label=lbl, zorder=4)

    ax_d.text(0.03, -29.0, "Newton / GR\n($\\alpha_{\\mathrm{grav}}$ = 0)", ha="left", va="center", fontsize=7.3, color="#333333", fontweight="bold")
    ax_d.text(0.97, -1.2, "QUMOND+EFE\n($\\alpha_{\\mathrm{grav}}$ = 1)", ha="right", va="top", fontsize=7.3, color=c_orange, fontweight="bold")
    ax_d.set_xlim(-0.35, 1.25)
    ax_d.set_ylim(-50.0, 2.5)
    ax_d.set_xlabel("Gravity Interpolation Parameter $\\alpha_{\\mathrm{grav}}$ (0=Newton, 1=QUMOND+EFE)")
    ax_d.set_ylabel("Marginalized $\\Delta\\ln\\mathcal{L}(\\alpha_{\\mathrm{grav}})$")
    ax_d.set_title(f"(d) Combined Shared-Calibration Likelihood ({comb_st['sigma_excl_qumond_mls_sys']:.1f}–{comb_th['sigma_excl_qumond_mls_sys']:.1f}σ)", fontweight="bold", loc="left")
    ax_d.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=6.6)

    # =========================================================================
    # PANEL (e): Multi-Dataset & Systematic Forest Plot (5-30 kAU)
    # =========================================================================
    ax_e = fig.add_subplot(gs[2, 0])
    rob = ic["metallicity_and_robustness"]
    j2d_200 = ic["joint_2d_prior_free"]["zones"]["d200_5_30kau"]
    j2d = ic["joint_2d_prior_free"]["zones"]["combined_d400_slab_5_30kau"]
    mv = ic["combined_d400_likelihood"]["mond_variants"]
    f_rows = [
        ("≤200 pc\n(N=922)", st_m["gamma"], st_m["ci68_sys"][0], st_m["ci68_sys"][1], f"{st_m['sigma_excl_qumond_mls_sys']:.1f}σ", c_navy),
        ("200–400 pc\n(N=1,654)", disj_5["gamma"], disj_5["ci68_sys"][0], disj_5["ci68_sys"][1], f"{disj_5['sigma_excl_qumond_mls_sys']:.1f}σ", c_teal),
        ("[Fe/H] −0.41\n(N=458)", rob["feh_splits"]["5_30kau_metal_poor"]["gamma"], rob["feh_splits"]["5_30kau_metal_poor"]["ci68_sys"][0], rob["feh_splits"]["5_30kau_metal_poor"]["ci68_sys"][1], f"{rob['feh_splits']['5_30kau_metal_poor']['sigma_excl_qumond_mls_sys']:.1f}σ", c_slate),
        ("[Fe/H] +0.04\n(N=459)", rob["feh_splits"]["5_30kau_metal_rich"]["gamma"], rob["feh_splits"]["5_30kau_metal_rich"]["ci68_sys"][0], rob["feh_splits"]["5_30kau_metal_rich"]["ci68_sys"][1], f"{rob['feh_splits']['5_30kau_metal_rich']['sigma_excl_qumond_mls_sys']:.1f}σ", c_slate),
        ("M < 1.15 M☉\n(N=275)", rob["subsamples"]["Low-mass M_tot<1.15"]["gamma"], rob["subsamples"]["Low-mass M_tot<1.15"]["ci68_sys"][0], rob["subsamples"]["Low-mass M_tot<1.15"]["ci68_sys"][1], f"{rob['subsamples']['Low-mass M_tot<1.15']['sigma_excl_qumond_mls_sys']:.1f}σ", c_sky),
        ("M ≥ 1.35 M☉\n(N=426)", rob["subsamples"]["High-mass M_tot>=1.35"]["gamma"], rob["subsamples"]["High-mass M_tot>=1.35"]["ci68_sys"][0], rob["subsamples"]["High-mass M_tot>=1.35"]["ci68_sys"][1], f"{rob['subsamples']['High-mass M_tot>=1.35']['sigma_excl_qumond_mls_sys']:.1f}σ", c_sky),
        ("RUWE < 1.08\n(N=881)", rob["subsamples"]["Ultra-clean RUWE<1.08"]["gamma"], rob["subsamples"]["Ultra-clean RUWE<1.08"]["ci68_sys"][0], rob["subsamples"]["Ultra-clean RUWE<1.08"]["ci68_sys"][1], f"{rob['subsamples']['Ultra-clean RUWE<1.08']['sigma_excl_qumond_mls_sys']:.1f}σ", c_purple),
        ("$\\sigma_{\\tilde{v}} < 0.025$\n(N=664)", rob["subsamples"]["Ultra-sharp err<0.025"]["gamma"], rob["subsamples"]["Ultra-sharp err<0.025"]["ci68_sys"][0], rob["subsamples"]["Ultra-sharp err<0.025"]["ci68_sys"][1], f"{rob['subsamples']['Ultra-sharp err<0.025']['sigma_excl_qumond_mls_sys']:.1f}σ", c_purple),
    ]
    ax_e.axvline(1.00, color="#444444", ls="--", lw=1.2, zorder=1)
    ax_e.axvspan(1.28, 1.42, color=c_orange, alpha=0.18, zorder=0)
    ys = np.arange(len(f_rows))[::-1]
    for y, (lbl, g, lo, hi, sig, col) in zip(ys, f_rows):
        ax_e.errorbar(g, y, xerr=[[max(0.0, g - lo)], [max(0.0, hi - g)]], fmt="o", color=col, ms=5.5, lw=1.6, capsize=2.6, zorder=4)
        ax_e.text(1.43, y, f"excl {sig}", va="center", ha="left", fontsize=7.3, fontweight="bold", color=col)
    ax_e.text(1.35, len(f_rows) + 0.15, "AQUAL–QUMOND\n+EFE (1.28–1.42)", ha="center", va="top", fontsize=6.5, fontweight="bold", color="#b84a2d")
    ax_e.set_yticks(ys)
    ax_e.set_yticklabels([r[0] for r in f_rows], fontsize=7.1, linespacing=0.95)
    ax_e.set_xlim(0.84, 1.60)
    ax_e.set_ylim(-2.25, len(f_rows) + 0.40)
    box_e = (
        f"Prior-free Joint 2D ($\\tilde{{v}}, \\gamma_{{rv}}$, free $\\alpha_e$): excl. {j2d_200['sigma_excl_qumond_sys_free_ae']:.1f}σ (≤200 pc) | {j2d['sigma_excl_qumond_sys_free_ae']:.1f}σ (≤400 pc)\n"
        f"AQUAL+EFE ($g_{{\\mathrm{{ext}}}}$ = 1.8–2.2 $a_0$): excl. {mv['AQUAL_MLS_gext2.2_ultra_cons']['sigma_excl_comb_d400_sys']:.1f}–{mv['AQUAL_MLS_gext1.8_cons']['sigma_excl_comb_d400_sys']:.1f}σ (≤400 pc)"
    )
    ax_e.text(
        0.02, 0.03, box_e, transform=ax_e.transAxes, ha="left", va="bottom", fontsize=6.7, color=c_dark,
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#cccccc", alpha=0.96),
    )
    ax_e.set_xlabel("Effective Gravity Boost $\\gamma$ (5–30 kAU, incl. mass cal.)")
    ax_e.set_title("(e) Systematic Splits, Prior-Free 2D & AQUAL (5–30 kAU)", fontweight="bold", loc="left")

    # =========================================================================
    # PANEL (f): Mass-Independent QUMOND+EFE Galactic-Center Quadrupole Test
    # =========================================================================
    ax_f = fig.add_subplot(gs[2, 1])
    efe = ic["efe_galactic_center_quadrupole"]
    q_exact = efe["exact_3d_sim_qumond_ratio_sqrt2"]
    ekeys = ["val_0p2_2kau_control", "sub_a0_5_30kau_comb", "deep_7_30kau_comb"]
    elbls = [
        f"Newton Control\n0.2–2 kAU\n(N={efe['zones'][ekeys[0]]['n_par']+efe['zones'][ekeys[0]]['n_perp']:,})",
        f"Sub-$a_0$ Comb.\n5–30 kAU\n(N={efe['zones'][ekeys[1]]['n_par']+efe['zones'][ekeys[1]]['n_perp']:,})",
        f"Deep MOND Comb.\n7–30 kAU\n(N={efe['zones'][ekeys[2]]['n_par']+efe['zones'][ekeys[2]]['n_perp']:,})",
    ]
    vals = [efe["zones"][k]["gamma_ratio_par_over_perp"] for k in ekeys]
    errs = [efe["zones"][k]["se_gamma_ratio"] for k in ekeys]
    sigs = [efe["zones"][k]["sigma_below_exact_qumond"] for k in ekeys]

    ax_f.axhline(1.000, color="#444444", ls="--", lw=1.2, label="Newton / GR Isotropic (1.000)")
    ax_f.axhline(q_exact, color=c_orange, ls="-.", lw=1.7, label=f"Exact 3D QUMOND+EFE Sim ({q_exact:.3f})")
    ax_f.axhspan(q_exact - 0.012, q_exact + 0.012, color=c_orange, alpha=0.14)
    ax_f.errorbar(np.arange(3), vals, yerr=errs, fmt="D", color=c_navy, ms=6.5, lw=1.8, capsize=3.5, zorder=4)
    for xi, (v, e, sg) in enumerate(zip(vals, errs, sigs)):
        txt = f"{v:.3f}±{e:.3f}" + (f"\n({sg:.1f}σ vs QUMOND)" if xi > 0 else "")
        ax_f.text(xi + 0.09, v, txt, va="center", ha="left", fontsize=7.4, fontweight="bold", color=c_navy)
    ax_f.set_xticks(range(3))
    ax_f.set_xticklabels(elbls)
    ax_f.set_xlim(-0.35, 2.82)
    ax_f.set_ylim(0.82, 1.18)
    ax_f.set_ylabel("Effective Gravity Ratio $\\gamma_\\parallel / \\gamma_\\perp$ (vs. Galactic Center)")
    ax_f.set_title("(f) Mass-Independent EFE Galactic-Center Quadrupole", fontweight="bold", loc="left")
    ax_f.legend(loc="lower left", fontsize=7.0, framealpha=0.95)

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf", dpi=300, bbox_inches="tight", pad_inches=0.10)
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=300, bbox_inches="tight", pad_inches=0.10)
    plt.close(fig)
    print(f"Saved 6-panel figures to {FIG_DIR / 'rnaas_figure1.pdf'} and .png", flush=True)


def main() -> None:
    t0 = time.time()
    rpo = pd.read_csv(DATA_DIR / "rpo_mass_calibration.csv", dtype={"source_id": str, "source_id_secondary": str})
    dr3 = pd.read_csv(DATA_DIR / "dr3_low_accel_forensic_audit.csv", dtype={"Source1": str, "Source2": str})
    dr4 = pd.read_csv(DATA_DIR / "dr4_gold_wide_binaries.csv", dtype={"Source1": str, "Source2": str})
    trip = pd.read_csv(DATA_DIR / "dr4_unmasked_triple_template.csv", dtype={"Source1": str, "Source2": str})

    rng = np.random.default_rng(20261205)

    # 1. RPO mass calibration stats + bootstrap uncertainty
    rpo_ratios = rpo["mass_ratio_dyn_to_base"].values
    rpo_med = float(np.median(rpo_ratios))
    rpo_boots = np.median(rpo_ratios[rng.integers(0, len(rpo_ratios), size=(4000, len(rpo_ratios)))], axis=1)
    rpo_se = float(np.std(rpo_boots))
    rel_se_mass = rpo_se / rpo_med
    rpo_stats = {
        "n_visual_binaries": int(len(rpo)),
        "median_m_dyn_over_m_base": rpo_med,
        "se_median_m_dyn_over_m_base": rpo_se,
        "rel_se_mass_scale": rel_se_mass,
        "iqr_m_dyn_over_m_base": [float(np.percentile(rpo_ratios, 25)), float(np.percentile(rpo_ratios, 75))],
    }

    # 2. Primary d<=200pc forensic DR3 -> DR4 unmasking audit
    lowg3 = dr3[dr3["s_au_3"].between(2000.0, 30000.0)].copy()
    lowg3["same_wc"] = (lowg3["Gmag1"] >= 13.0) == (lowg3["Gmag2"] >= 13.0)
    v_edges = [
        ("Core\n<0.50", 0.0, 0.50),
        ("Core\n0.50–0.85", 0.50, 0.85),
        ("Wing\n0.85–1.15", 0.85, 1.15),
        ("High Wing\n1.15–1.41", 1.15, np.sqrt(2.0)),
        ("Tail\n$\\geq\\sqrt{2}$", np.sqrt(2.0), 2.51),
    ]

    def build_vtilde_bins(df_in: pd.DataFrame, with_swc: bool = True) -> list[dict]:
        out_b = []
        for lbl, lo, hi in v_edges:
            sub = df_in[(df_in["vt3"] >= lo) & (df_in["vt3"] < hi)]
            n_s = int(len(sub))
            k_u = int(sub["unmasked_dr4"].sum())
            rec = {
                "label": lbl,
                "bounds": [float(lo), float(hi)],
                "n_total": n_s,
                "k_unmasked_dr4": k_u,
                "frac_unmasked_dr4": float(k_u / max(n_s, 1)),
                "ci68_unmasked_dr4": list(wilson_ci68(k_u, n_s)),
            }
            if with_swc and "same_wc" in sub.columns:
                swc = sub[sub["same_wc"]]
                n_swc = int(len(swc))
                k_swc_u = int(swc["unmasked_dr4"].sum())
                k_swc_any = int((swc["unmasked_dr4"] | (swc["diff_pma_snr"] > 3.0)).sum())
                rec.update(
                    {
                        "n_same_wc": n_swc,
                        "k_same_wc_unmasked_dr4": k_swc_u,
                        "frac_same_wc_unmasked_dr4": float(k_swc_u / max(n_swc, 1)),
                        "k_same_wc_unmasked_or_pma3": k_swc_any,
                        "frac_same_wc_unmasked_or_pma3": float(k_swc_any / max(n_swc, 1)),
                        "ci68_same_wc_unmasked_or_pma3": list(wilson_ci68(k_swc_any, n_swc)),
                    }
                )
            out_b.append(rec)
        return out_b

    vtilde_bins = build_vtilde_bins(lowg3, with_swc=True)
    c_sub = lowg3[lowg3["vt3"] < 0.85]
    w_sub = lowg3[(lowg3["vt3"] >= 0.85) & (lowg3["vt3"] < np.sqrt(2.0))]
    t_sub = lowg3[lowg3["vt3"] >= np.sqrt(2.0)]
    _, p_fish_sk = fisher_exact(
        [
            [int(t_sub["unmasked_dr4"].sum()), int(len(t_sub) - t_sub["unmasked_dr4"].sum())],
            [int(c_sub["unmasked_dr4"].sum()), int(len(c_sub) - c_sub["unmasked_dr4"].sum())],
        ]
    )

    def regime_summary(sub: pd.DataFrame) -> dict:
        n_s = int(len(sub))
        k_u = int(sub["unmasked_dr4"].sum())
        res = {"n_total": n_s, "k_unmasked_dr4": k_u, "frac_unmasked_dr4": float(k_u / max(n_s, 1))}
        if "same_wc" in sub.columns:
            swc = sub[sub["same_wc"]]
            n_swc = int(len(swc))
            k_swc_u = int(swc["unmasked_dr4"].sum())
            k_swc_any = int((swc["unmasked_dr4"] | (swc["diff_pma_snr"] > 3.0)).sum())
            res.update(
                {
                    "n_same_wc": n_swc,
                    "k_same_wc_unmasked_dr4": k_swc_u,
                    "frac_same_wc_unmasked_dr4": float(k_swc_u / max(n_swc, 1)),
                    "k_same_wc_unmasked_or_pma3": k_swc_any,
                    "frac_same_wc_unmasked_or_pma3": float(k_swc_any / max(n_swc, 1)),
                }
            )
        return res

    clean4_230 = lowg3[~lowg3["unmasked_dr4"]]
    c_cross = clean4_230[~clean4_230["same_wc"]]
    c_swc = clean4_230[clean4_230["same_wc"]]
    c_faint = clean4_230[(clean4_230["Gmag1"] >= 13.2) & (clean4_230["Gmag2"] >= 13.2)]
    wc_diag = {
        "n_clean_cross_g13": int(len(c_cross)),
        "pma_gt3_clean_cross_g13": float((c_cross["diff_pma_snr"] > 3.0).mean()),
        "n_clean_same_wc": int(len(c_swc)),
        "pma_gt3_clean_same_wc": float((c_swc["diff_pma_snr"] > 3.0).mean()),
        "n_clean_both_ge13p2": int(len(c_faint)),
        "pma_gt3_clean_both_ge13p2": float((c_faint["diff_pma_snr"] > 3.0).mean()),
    }
    ch_cols = ["in_acc_pair", "in_tbo_pair", "dr4_rv_var", "dr4_ipd_mult", "dr4_ruwe_gt125", "in_rp_triple", "split_dr4", "in_nls_pair"]
    sk_channels = {col: int(t_sub[col].sum()) for col in ch_cols}
    all_channels_2_30 = {col: int(lowg3[col].sum()) for col in ch_cols}

    d100 = dr3[(1000.0 / dr3["Plx1"] <= 100.0) & (dr3["Gmag1"] < 13.5) & (dr3["Gmag2"] < 13.5)]
    valid4 = lowg3[lowg3["vt4_err"].notna() & (lowg3["vt4_err"] > 0)]
    gold_matched = dr4[dr4["s_au_4"] >= 2000.0].merge(dr3[["Source1", "Source2", "vt3_err"]], on=["Source1", "Source2"], how="inner")
    prec_leap = {
        "n_matched_audit": int(len(valid4)),
        "median_sigma_vtilde_dr3_matched": float(valid4["vt3_err"].median()),
        "median_sigma_vtilde_dr4_matched": float(valid4["vt4_err"].median()),
        "median_pair_improvement_factor": float((valid4["vt3_err"] / valid4["vt4_err"]).median()),
        "n_matched_gold": int(len(gold_matched)),
        "median_sigma_vtilde_dr3_gold_matched": float(gold_matched["vt3_err"].median()),
        "median_sigma_vtilde_dr4_gold_matched": float(gold_matched["vt4_err"].median()),
        "median_pair_gold_improvement_factor": float((gold_matched["vt3_err"] / gold_matched["vt4_err"]).median()),
        "median_sigma_vtilde_dr4_gold_all": float(dr4[dr4["s_au_4"] >= 2000.0]["vt4_err"].median()),
    }
    forensic = {
        "dr3_2_30kau_all": regime_summary(lowg3),
        "core_lt_0p85": regime_summary(c_sub),
        "wing_0p85_sqrt2": regime_summary(w_sub),
        "superkepler_ge_sqrt2": regime_summary(t_sub),
        "fisher_superkepler_vs_core_p": float(p_fish_sk),
        "wc0_wc1_clean_diagnostic": wc_diag,
        "superkepler_channels": sk_channels,
        "all_2_30kau_channels": all_channels_2_30,
        "vtilde_bins": vtilde_bins,
        "distance_mag_matched_d100_G13p5": {
            "val_0p2_2kau": regime_summary(d100[d100["s_au_3"].between(200.0, 2000.0)]),
            "test_2_30kau": regime_summary(d100[d100["s_au_3"].between(2000.0, 30000.0)]),
        },
        "precision_leap_2_30kau": prec_leap,
    }

    # 3. Synthetic Keplerian populations (1.2M orbits)
    n_sim = 1_200_000
    beta = 1.6
    a_sim = (40.0 ** (1.0 - beta) + rng.random(n_sim) * (120000.0 ** (1.0 - beta) - 40.0 ** (1.0 - beta))) ** (
        1.0 / (1.0 - beta)
    )
    pop_th = simulate_kepler_population(1.0, a_sim, rng)
    pop_st = simulate_kepler_population(1.3, a_sim, rng)
    pop_ht = simulate_kepler_population(1.5, a_sim, rng)

    # 4. Primary E1 & E2 validation anchor + 6 acceleration bins
    val3 = dr3[dr3["s_au_3"].between(200.0, 2000.0)]
    val4 = dr4[dr4["s_au_4"].between(200.0, 2000.0)]
    e1_val3 = eval_median_estimator(val3, "vt3", "vt3_err", "mtot_3", pop_st, rng, trunc=None)
    e2_val4_th = eval_median_estimator(val4, "vt4", "vt4_err", "mtot_4", pop_th, rng, trunc=np.sqrt(2.0))
    e2_val4_st = eval_median_estimator(val4, "vt4", "vt4_err", "mtot_4", pop_st, rng, trunc=np.sqrt(2.0))

    sep_bins_6 = [(200, 600), (600, 2000), (2000, 4000), (4000, 7000), (7000, 13000), (13000, 30000)]
    accel_prof = []
    for slo, shi in sep_bins_6:
        b3 = dr3[dr3["s_au_3"].between(slo, shi)]
        b4 = dr4[dr4["s_au_4"].between(slo, shi)]
        r3 = eval_median_estimator(b3, "vt3", "vt3_err", "mtot_3", pop_st, rng, trunc=None)
        r4_th = eval_median_estimator(b4, "vt4", "vt4_err", "mtot_4", pop_th, rng, trunc=np.sqrt(2.0))
        r4_st = eval_median_estimator(b4, "vt4", "vt4_err", "mtot_4", pop_st, rng, trunc=np.sqrt(2.0))
        gn_med = float(b4["gn_a0_4"].median())
        accel_prof.append(
            {
                "sep_au_bounds": [slo, shi],
                "med_gn_a0": gn_med,
                "qumond_mls_pred": float(gamma_qumond_mls(gn_med, 1.8)),
                "qumond_simple_pred": float(gamma_qumond_simple(gn_med, 1.8)),
                "dr3_e1_raw": r3,
                "dr4_e2_abs_th": r4_th,
                "dr4_e2_abs_st": r4_st,
                "dr4_e2_anchored_th": {
                    "n_used": r4_th["n_used"],
                    "gamma": float(r4_th["gamma"] / e2_val4_th["gamma"]),
                    "ci68": [float(r4_th["ci68"][0] / e2_val4_th["gamma"]), float(r4_th["ci68"][1] / e2_val4_th["gamma"])],
                },
                "dr4_e2_anchored_st": {
                    "n_used": r4_st["n_used"],
                    "gamma": float(r4_st["gamma"] / e2_val4_st["gamma"]),
                    "ci68": [float(r4_st["ci68"][0] / e2_val4_st["gamma"]), float(r4_st["ci68"][1] / e2_val4_st["gamma"])],
                },
            }
        )

    # 5. Primary d<=200pc E3 Mixture Likelihood
    bins = np.linspace(0.0, 2.4, 49)
    thist, _ = np.histogram(trip["vt4"].values, bins=bins, density=True)
    trip_pmf = (thist + 1e-6) / (thist + 1e-6).sum()

    dr4_both_rv = dr4[dr4["both_rv_3p5"] == True]  # noqa: E712
    e3_zones = {
        "validation_0p2_2kau": dr4[dr4["s_au_4"].between(200.0, 2000.0)],
        "test_2_30kau": dr4[dr4["s_au_4"].between(2000.0, 30000.0)],
        "mond_5_30kau": dr4[dr4["s_au_4"].between(5000.0, 30000.0)],
        "deep_mond_7_30kau": dr4[dr4["s_au_4"].between(7000.0, 30000.0)],
        "both_rvs_mond_5_30kau": dr4_both_rv[dr4_both_rv["s_au_4"].between(5000.0, 30000.0)],
    }
    mixture_e3: dict[str, dict] = {}
    extras: dict[str, dict] = {}
    for zname, zdf in e3_zones.items():
        want_ex = zname in ("mond_5_30kau", "both_rvs_mond_5_30kau", "deep_mond_7_30kau")
        want_surf = zname == "mond_5_30kau"
        res_th, ex_th = fit_mixture_e3(zdf, pop_th, trip_pmf, bins, rng, rel_se_mass, return_extras=(zname == "mond_5_30kau"), return_dm_surface=want_surf)
        res_st, ex_st = fit_mixture_e3(zdf, pop_st, trip_pmf, bins, rng, rel_se_mass, return_extras=want_ex, return_dm_surface=want_surf)
        mixture_e3[zname] = {"thermal_1p0": res_th, "superthermal_1p3": res_st}
        if ex_th is not None:
            extras["mond_5_30kau_th"] = ex_th
        if ex_st is not None:
            key_map = {"mond_5_30kau": "mond_5_30kau_st", "both_rvs_mond_5_30kau": "both_rvs_5_30kau_st", "deep_mond_7_30kau": "deep_7_30kau_st"}
            extras[key_map[zname]] = ex_st

    # 6. Primary sensitivity checks
    z5 = e3_zones["mond_5_30kau"]
    res_ht, _ = fit_mixture_e3(z5, pop_ht, trip_pmf, bins, rng, rel_se_mass)
    trip_530 = trip[trip["s_au_4"] >= 5000.0]
    th_530, _ = np.histogram(trip_530["vt4"].values, bins=bins, density=True)
    pmf_530 = (th_530 + 1e-6) / (th_530 + 1e-6).sum()
    res_z5_tpl, _ = fit_mixture_e3(z5, pop_st, pmf_530, bins, rng, rel_se_mass)
    res_z5_tpl["n_template_pairs"] = int(len(trip_530))
    vt_slow = 0.78 * trip["vt4"].values
    th_sl, _ = np.histogram(vt_slow[(vt_slow >= 0.0) & (vt_slow <= 2.4)], bins=bins, density=True)
    pmf_sl = (th_sl + 1e-6) / (th_sl + 1e-6).sum()
    res_slow_tpl, _ = fit_mixture_e3(z5, pop_st, pmf_sl, bins, rng, rel_se_mass)
    sensitivity_checks = {
        "hyperthermal_alpha1p5_5_30kau": res_ht,
        "zone_matched_5_30kau_triple_template": res_z5_tpl,
        "slower_0p78x_triple_template": res_slow_tpl,
    }

    # =========================================================================
    # 7. INDEPENDENT CONFIRMATION SUITE (Disjoint 200-400pc, Combined d<=400pc,
    #    Decoupled 25-yr HGCA, C3PO/Chae2026 DR4 Audit, [Fe/H] & Mass-Slope
    #    Robustness, Prior-Free Joint 2D, Exact 3D QUMOND+EFE Quadrupole)
    # =========================================================================
    print("Running independent confirmation suite offline...", flush=True)
    rng_ic = np.random.default_rng(20261215)

    # 7A. Disjoint 200-400 pc out-of-sample replication (0 star overlap)
    d2_gold = pd.read_csv(DATA_DIR / "disjoint_200_400pc_dr4_gold.csv", dtype={"Source1": str, "Source2": str})
    d2_audit = pd.read_csv(DATA_DIR / "disjoint_200_400pc_dr3_audit_2_30kau.csv", dtype={"Source1": str, "Source2": str})
    d2_trip = pd.read_csv(DATA_DIR / "disjoint_200_400pc_triple_template.csv", dtype={"Source1": str, "Source2": str})

    # Assert strictly 0 star overlap!
    assert len((set(dr4["Source1"]) | set(dr4["Source2"])) & (set(d2_gold["Source1"]) | set(d2_gold["Source2"]))) == 0

    d2_c = d2_audit[d2_audit["vt3"] < 0.85]
    d2_w = d2_audit[(d2_audit["vt3"] >= 0.85) & (d2_audit["vt3"] < np.sqrt(2.0))]
    d2_t = d2_audit[d2_audit["vt3"] >= np.sqrt(2.0)]
    _, p_d2_fish = fisher_exact(
        [
            [int(d2_t["unmasked_dr4"].sum()), int(len(d2_t) - d2_t["unmasked_dr4"].sum())],
            [int(d2_c["unmasked_dr4"].sum()), int(len(d2_c) - d2_c["unmasked_dr4"].sum())],
        ]
    )
    d2_forensic = {
        "n_total": int(len(d2_audit)),
        "k_unmasked": int(d2_audit["unmasked_dr4"].sum()),
        "frac_unmasked": float(d2_audit["unmasked_dr4"].mean()),
        "core_k": int(d2_c["unmasked_dr4"].sum()),
        "core_n": int(len(d2_c)),
        "wing_k": int(d2_w["unmasked_dr4"].sum()),
        "wing_n": int(len(d2_w)),
        "tail_k": int(d2_t["unmasked_dr4"].sum()),
        "tail_n": int(len(d2_t)),
        "fisher_p": float(p_d2_fish),
        "vtilde_bins": build_vtilde_bins(d2_audit, with_swc=False),
    }

    # Physical 3D local exponential dust slab (d_LB=100 pc, k_G=0.55 mag/kpc, h_z=110 pc)
    m_fn = interp1d(MG_GRID, rpo_med * M_BASE_GRID, kind="cubic", bounds_error=False, fill_value="extrapolate")
    ag_slab = slab_dust_ag(1000.0 / d2_gold["parallax_1"].values, d2_gold["b_1"].values)
    d2_slab = d2_gold.copy()
    mt_s = m_fn(d2_slab["mg_dr4_1"].values - ag_slab) + m_fn(d2_slab["mg_dr4_2"].values - ag_slab)
    sc_s = mt_s / d2_slab["mtot_4"].values
    d2_slab["mtot_4"] = mt_s
    d2_slab["vt4"] = d2_slab["vt4"].values / np.sqrt(sc_s)
    d2_slab["vt4_err"] = d2_slab["vt4_err"].values / np.sqrt(sc_s)
    d2_slab["gn_a0_4"] = d2_slab["gn_a0_4"].values * sc_s

    th2, _ = np.histogram(d2_trip["vt4"].values, bins=bins, density=True)
    trip_pmf2 = (th2 + 1e-6) / (th2 + 1e-6).sum()

    # Raw 5-30 kAU check + full slab-dust E3 suite
    d2_raw_5_st, _ = fit_mixture_e3(d2_gold[d2_gold["s_au_4"].between(5000.0, 30000.0)], pop_st, trip_pmf2, bins, rng_ic, rel_se_mass)
    d2_raw_5_th, _ = fit_mixture_e3(d2_gold[d2_gold["s_au_4"].between(5000.0, 30000.0)], pop_th, trip_pmf2, bins, rng_ic, rel_se_mass)

    d2_slab_zones = {
        "val_0p2_2kau": d2_slab[d2_slab["s_au_4"].between(200.0, 2000.0)],
        "test_2_30kau": d2_slab[d2_slab["s_au_4"].between(2000.0, 30000.0)],
        "mond_5_30kau": d2_slab[d2_slab["s_au_4"].between(5000.0, 30000.0)],
        "both_rvs_5_30kau": d2_slab[(d2_slab["both_rv_3p5"] == True) & d2_slab["s_au_4"].between(5000.0, 30000.0)],  # noqa: E712
        "deep_mond_7_30kau": d2_slab[d2_slab["s_au_4"].between(7000.0, 30000.0)],
    }
    d2_e3_slab = {}
    for zname, zdf in d2_slab_zones.items():
        ws = zname == "mond_5_30kau"
        r_th, ex_d_th = fit_mixture_e3(zdf, pop_th, trip_pmf2, bins, rng_ic, rel_se_mass, return_dm_surface=ws)
        r_st, ex_d_st = fit_mixture_e3(zdf, pop_st, trip_pmf2, bins, rng_ic, rel_se_mass, return_dm_surface=ws)
        d2_e3_slab[zname] = {"thermal_1p0": r_th, "superthermal_1p3": r_st}
        if ws:
            extras["disjoint_5_30kau_th"] = ex_d_th
            extras["disjoint_5_30kau_st"] = ex_d_st

    # 7B. Combined d<=400pc joint profile likelihood (independent f_res per shell, SINGLE shared mass cal!)
    comb_st = combine_disjoint_surfaces(extras["mond_5_30kau_st"], extras["disjoint_5_30kau_st"], rel_se_mass)
    comb_th = combine_disjoint_surfaces(extras["mond_5_30kau_th"], extras["disjoint_5_30kau_th"], rel_se_mass)
    mond_variants = run_mond_variants_joint(
        z5, trip_pmf, d2_slab_zones["mond_5_30kau"], trip_pmf2, pop_st, bins, rel_se_mass, rng_ic
    )

    # 7C. Decoupled 25-yr HGCA & Ground-Based Echelle Benchmarks
    hgca_res = analyze_decoupled_hgca()
    spec_res = analyze_spectroscopic_benchmarks()

    # 7D. Metallicity [Fe/H] split & ultra-strict / mass-slope robustness matrix on d<=200pc
    has_feh = dr4[dr4["feh_pair"].notna()].copy()
    rho_feh, p_feh = spearmanr(has_feh["s_au_4"], has_feh["feh_pair"])
    feh_splits = {}
    for zn, slo in [("2_30kau", 2000.0), ("5_30kau", 5000.0)]:
        zz = has_feh[has_feh["s_au_4"] >= slo]
        mcut = float(zz["feh_pair"].median())
        for slbl, msk in [("metal_poor", zz["feh_pair"] < mcut), ("metal_rich", zz["feh_pair"] >= mcut)]:
            sub = zz[msk]
            r_s, _ = fit_mixture_e3(sub, pop_st, trip_pmf, bins, rng_ic, rel_se_mass)
            feh_splits[f"{zn}_{slbl}"] = {"med_feh": float(sub["feh_pair"].median()), **r_s}

    z5_r = dr4[dr4["s_au_4"].between(5000.0, 30000.0)].copy()
    subsamples = {}
    for lbl, sub in [
        ("Ultra-clean RUWE<1.08", z5_r[(z5_r["ruwe_1"] < 1.08) & (z5_r["ruwe_2"] < 1.08)]),
        ("Ultra-sharp err<0.025", z5_r[z5_r["vt4_err"] < 0.025]),
        ("Tight CMD |dMG|<0.25", z5_r[(z5_r["dmg1"].abs() < 0.25) & (z5_r["dmg2"].abs() < 0.25)]),
        ("Low-mass M_tot<1.15", z5_r[z5_r["mtot_4"] < 1.15]),
        ("High-mass M_tot>=1.35", z5_r[z5_r["mtot_4"] >= 1.35]),
    ]:
        r_s, _ = fit_mixture_e3(sub, pop_st, trip_pmf, bins, rng_ic, rel_se_mass)
        subsamples[lbl] = r_s

    rob_res = {
        "n_with_feh": int(len(has_feh)),
        "med_feh_0p2_2kau": float(has_feh[has_feh["s_au_4"].between(200.0, 2000.0)]["feh_pair"].median()),
        "med_feh_5_30kau": float(has_feh[has_feh["s_au_4"].between(5000.0, 30000.0)]["feh_pair"].median()),
        "spearman_s_feh_rho": float(rho_feh),
        "spearman_s_feh_p": float(p_feh),
        "feh_splits": feh_splits,
        "subsamples": subsamples,
    }

    # 7E. Rigorous Prior-Free Joint 2D (vtilde, grv4) with empirical 2D triples & +-1.62% mass cal
    j2d_res = run_joint_2d_prior_free(dr4, d2_slab, d2_trip, rel_se_mass, rng_ic)

    # 7F. Mass-Independent QUMOND+EFE Galactic-Center Quadrupole + Exact 3D Symplectic Simulation
    efe_res = run_efe_quadrupole_test(dr4, d2_slab, rng_ic)

    stats = {
        "catalog_counts": {
            "rpo_visual_binaries": int(len(rpo)),
            "dr3_forensic_audit_total": int(len(dr3)),
            "dr3_forensic_audit_2_30kau": int(len(lowg3)),
            "dr4_gold_total": int(len(dr4)),
            "dr4_gold_both_rvs": int(len(dr4_both_rv)),
            "dr4_unmasked_triple_template": int(len(trip)),
            "disjoint_200_400pc_dr4_gold_total": int(len(d2_gold)),
            "disjoint_200_400pc_dr4_gold_5_30kau": int(len(d2_slab_zones["mond_5_30kau"])),
            "disjoint_200_400pc_dr3_audit_2_30kau": int(len(d2_audit)),
            "combined_d400_dr4_gold_total": int(len(dr4) + len(d2_gold)),
            "combined_d400_dr4_gold_5_30kau": int(len(z5) + len(d2_slab_zones["mond_5_30kau"])),
        },
        "rpo_mass_calibration": rpo_stats,
        "forensic_unmasking": forensic,
        "validation_anchor_0p2_2kau": {"dr3_e1_raw": e1_val3, "dr4_e2_abs_th": e2_val4_th, "dr4_e2_abs_st": e2_val4_st},
        "acceleration_profile_6bins": accel_prof,
        "mixture_e3": mixture_e3,
        "sensitivity_checks_5_30kau": sensitivity_checks,
        "independent_confirmations": {
            "disjoint_200_400pc": {
                "med_ag_slab_mag": float(np.median(ag_slab)),
                "forensic": d2_forensic,
                "e3_raw_5_30kau": {"thermal_1p0": d2_raw_5_th, "superthermal_1p3": d2_raw_5_st},
                "e3_slab_dust": d2_e3_slab,
            },
            "combined_d400_likelihood": {
                "n_sub_a0_total": int(len(z5) + len(d2_slab_zones["mond_5_30kau"])),
                "superthermal_1p3": {k: v for k, v in comb_st.items() if k not in ("agrav_grid", "dll_agrav_sys")},
                "thermal_1p0": {k: v for k, v in comb_th.items() if k not in ("agrav_grid", "dll_agrav_sys")},
                "mond_variants": mond_variants,
            },
            "decoupled_hgca_25yr": hgca_res,
            "spectroscopic_echelle_audit": spec_res,
            "metallicity_and_robustness": rob_res,
            "joint_2d_prior_free": j2d_res,
            "efe_galactic_center_quadrupole": efe_res,
        },
    }

    # Keep plotting curves in memory for make_figure while writing clean compact JSON
    plot_stats = json.loads(json.dumps(stats))
    plot_stats["independent_confirmations"]["combined_d400_likelihood"]["superthermal_1p3"] = comb_st
    plot_stats["independent_confirmations"]["combined_d400_likelihood"]["thermal_1p0"] = comb_th

    out_json = DATA_DIR / "gravity_summary_stats.json"
    out_json.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    print(f"Wrote {out_json} in {time.time() - t0:.1f}s", flush=True)

    # Compact verified console summary
    print("\n=== VERIFIED COMBINED SUMMARY ===", flush=True)
    print(f"Primary <=200pc 5-30kAU (N=922): gamma={mixture_e3['mond_5_30kau']['superthermal_1p3']['gamma']:.3f} "
          f"excl MLS={mixture_e3['mond_5_30kau']['superthermal_1p3']['sigma_excl_qumond_mls_sys']:.1f}sig (th1.0: {mixture_e3['mond_5_30kau']['thermal_1p0']['sigma_excl_qumond_mls_sys']:.1f}sig)")
    print(f"Disjoint 200-400pc Forensic (N={d2_forensic['n_total']}): core={100*d2_forensic['core_k']/d2_forensic['core_n']:.1f}% -> tail={100*d2_forensic['tail_k']/d2_forensic['tail_n']:.1f}% (p={d2_forensic['fisher_p']:.2e})")
    print(f"Disjoint 200-400pc 5-30kAU (N=1654): raw excl={d2_raw_5_st['sigma_excl_qumond_mls_sys']:.1f}sig/{d2_raw_5_th['sigma_excl_qumond_mls_sys']:.1f}sig | "
          f"slab gamma={d2_e3_slab['mond_5_30kau']['superthermal_1p3']['gamma']:.3f} excl={d2_e3_slab['mond_5_30kau']['superthermal_1p3']['sigma_excl_qumond_mls_sys']:.1f}sig/{d2_e3_slab['mond_5_30kau']['thermal_1p0']['sigma_excl_qumond_mls_sys']:.1f}sig")
    print(f"Combined <=400pc (N=2576, shared mass cal): alpha_grav={comb_st['alpha_grav_sys']:+.3f} {comb_st['alpha_grav_ci68_sys']} | "
          f"excl MLS={comb_st['sigma_excl_qumond_mls_sys']:.1f}sig (th1.0: {comb_th['sigma_excl_qumond_mls_sys']:.1f}sig)")
    for mn, mv in mond_variants.items():
        print(f"  Variant {mn:28s}: d<=200pc={mv['sigma_excl_d200_sys']:.1f}sig | combined d<=400pc={mv['sigma_excl_comb_d400_sys']:.1f}sig")
    print(f"Decoupled 25-yr HGCA: ALL core={100*hgca_res['all_ms_hip_2_30kau']['core_lt0p85_frac']:.1f}% -> tail={100*hgca_res['all_ms_hip_2_30kau']['tail_ge1p15_frac']:.1f}% (p={hgca_res['all_ms_hip_2_30kau']['fisher_p_115_vs_core']:.2e}) | "
          f"DR4-CLEAN core={100*hgca_res['dr4_clean_hip_2_30kau']['core_lt0p85_frac']:.1f}% -> tail={100*hgca_res['dr4_clean_hip_2_30kau']['tail_ge1p15_frac']:.1f}% (p={hgca_res['dr4_clean_hip_2_30kau']['fisher_p_115_vs_core']:.4f})")
    print(f"Prior-Free Joint 2D: d<=200pc={j2d_res['zones']['d200_5_30kau']['sigma_excl_qumond_sys_free_ae']:.1f}sig | "
          f"disjoint={j2d_res['zones']['disjoint_200_400_slab_5_30kau']['sigma_excl_qumond_sys_free_ae']:.1f}sig | "
          f"combined={j2d_res['zones']['combined_d400_slab_5_30kau']['sigma_excl_qumond_sys_free_ae']:.1f}sig")
    e5 = efe_res["zones"]["sub_a0_5_30kau_comb"]
    e7 = efe_res["zones"]["deep_7_30kau_comb"]
    print(f"EFE Quadrupole (exact 3D QUMOND={efe_res['exact_3d_sim_qumond_ratio_sqrt2']:.3f}): "
          f"5-30kAU={e5['gamma_ratio_par_over_perp']:.3f}+/-{e5['se_gamma_ratio']:.3f} ({e5['sigma_below_exact_qumond']:.1f}sig below QUMOND) | "
          f"7-30kAU={e7['gamma_ratio_par_over_perp']:.3f}+/-{e7['se_gamma_ratio']:.3f} ({e7['sigma_below_exact_qumond']:.1f}sig below QUMOND)")

    make_figure(plot_stats, extras, trip_pmf, bins)


if __name__ == "__main__":
    main()

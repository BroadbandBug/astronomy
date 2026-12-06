"""
Offline statistical forward-modeling, profile-likelihood analysis, and 4-panel
publication figure generator for the Gaia DR4 wide-binary gravity test.

Reads CSV catalogs from data/, writes data/gravity_summary_stats.json, and
renders figures/rnaas_figure1.pdf and figures/rnaas_figure1.png.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from scipy.optimize import brentq, minimize
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 7.5,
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


def simulate_kepler_population(
    alpha_e: float,
    a_sim: np.ndarray,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray]:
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
    return vx_sky[keep] * rt_soa, vy_sky[keep] * rt_soa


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
) -> tuple[dict, dict | None]:
    """
    Fit joint binned Poisson mixture likelihood E3:
      1) Constant-gamma fit (with statistical CI and mass-scale systematic CI)
      2) Star-by-star acceleration-dependent MLS/RAR QUMOND+EFE parameter alpha_grav
         marginalized over both residual triple fraction f_res and RPO mass-calibration error delta_m.
    """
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
    # Propagate global RPO mass-calibration relative uncertainty in quadrature
    g_lo_sys = float(g_mle - np.hypot(g_mle - g_lo_stat, g_mle * rel_se_mass_scale))
    g_hi_sys = float(g_mle + np.hypot(g_hi_stat - g_mle, g_mle * rel_se_mass_scale))

    # Star-by-star QUMOND+EFE interpolation parameter alpha_grav in [-0.35, 1.25] (65 points, step 0.025)
    ag_grid = np.linspace(-0.35, 1.25, 65)
    ll_ag_stat = np.empty_like(ag_grid)
    ll_ag_sys = np.empty_like(ag_grid)
    f_ag_sys = np.empty_like(ag_grid)
    pmf_ag0 = None
    pmf_ag1 = None

    for i_ag, ag in enumerate(ag_grid):
        g_base = np.maximum(1.0 + float(ag) * dm_mls, 0.25)
        rt_base = np.sqrt(g_base)
        vx_ag = rt_base * vx0
        vy_ag = rt_base * vy0

        best_sys_ll = -1e18
        best_sys_f = 0.0
        for dm in dms:
            s_dm = np.sqrt(max(1.0 + float(dm), 0.5))
            vts = np.hypot(s_dm * vx_ag + nx, s_dm * vy_ag + ny)
            bpmf = fast_pmf_vtilde(vts, eb_ceil, n_bins=n_bins, v_max=v_max)
            mus = n_tot * ((1.0 - fs[:, None]) * bpmf[None, :] + fs[:, None] * trip_pmf[None, :])
            lls = np.sum(counts[None, :] * np.log(mus) - mus, axis=1)
            jf = int(np.argmax(lls))
            mll = float(lls[jf])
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
    if return_extras:
        dll_agrav_sys = [float(x - ll_ag_sys_max) for x in ll_ag_sys]
        extra = {
            "agrav_grid": [float(x) for x in ag_grid],
            "dll_agrav_sys": dll_agrav_sys,
            "counts": [int(c) for c in counts],
            "bin_pmf_best": [float(x) for x in binary_pmf_const(g_mle)],
            "bin_pmf_newton": [float(x) for x in pmf_ag0],
            "bin_pmf_qumond_mls": [float(x) for x in pmf_ag1],
        }
    return result, extra


def make_figure(stats: dict, extras: dict, trip_pmf: np.ndarray, bins: np.ndarray) -> None:
    """Render 4-panel publication figure figures/rnaas_figure1.{pdf,png}."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    c_navy = "#1b4965"
    c_teal = "#2a9d8f"
    c_sky = "#4ea8de"
    c_orange = "#e76f51"
    c_slate = "#5c677d"
    c_dark = "#222222"

    fig = plt.figure(figsize=(13.2, 9.4))
    gs = GridSpec(
        2, 2, figure=fig, hspace=0.36, wspace=0.34, left=0.068, right=0.965, top=0.945, bottom=0.075
    )

    # =========================================================================
    # PANEL (a): Direct Gaia DR4 unmasking (catalog + same-WC epoch shifts)
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    f_bins = stats["forensic_unmasking"]["vtilde_bins"]
    xs = np.arange(len(f_bins), dtype=float)
    labels = [b["label"] for b in f_bins]

    y_cat = np.array([100.0 * b["frac_unmasked_dr4"] for b in f_bins])
    lo_cat = y_cat - np.array([100.0 * b["ci68_unmasked_dr4"][0] for b in f_bins])
    hi_cat = np.array([100.0 * b["ci68_unmasked_dr4"][1] for b in f_bins]) - y_cat

    y_any = np.array([100.0 * b["frac_same_wc_unmasked_or_pma3"] for b in f_bins])
    lo_any = y_any - np.array([100.0 * b["ci68_same_wc_unmasked_or_pma3"][0] for b in f_bins])
    hi_any = np.array([100.0 * b["ci68_same_wc_unmasked_or_pma3"][1] for b in f_bins]) - y_any

    ax_a.axvline(3.5, color=c_orange, ls="--", lw=1.2, zorder=1)
    ax_a.axvspan(3.5, 4.6, color=c_orange, alpha=0.08, zorder=0)

    n_all_230 = stats["forensic_unmasking"]["dr3_2_30kau_all"]["n_total"]
    n_swc_230 = stats["forensic_unmasking"]["dr3_2_30kau_all"]["n_same_wc"]
    ax_a.errorbar(
        xs - 0.12,
        y_cat,
        yerr=[lo_cat, hi_cat],
        fmt="o-",
        color=c_navy,
        ms=6.5,
        lw=1.8,
        capsize=3.0,
        zorder=4,
        label=f"DR4 catalog multiplicity (all $N={n_all_230:,}$)",
    )
    ax_a.errorbar(
        xs + 0.12,
        y_any,
        yerr=[lo_any, hi_any],
        fmt="s--",
        mfc="white",
        mec=c_teal,
        ecolor=c_teal,
        color=c_teal,
        mew=1.5,
        ms=6.0,
        lw=1.5,
        capsize=3.0,
        zorder=4,
        label=f"Catalog OR $>3\\sigma$ epoch shift (same-WC $N={n_swc_230:,}$)",
    )

    for idx in range(len(f_bins)):
        ax_a.text(
            xs[idx] - 0.16,
            y_cat[idx] - lo_cat[idx] - 3.8,
            f"{y_cat[idx]:.0f}%",
            ha="center",
            va="top",
            fontsize=7.7,
            color=c_navy,
            fontweight="bold",
        )
        ax_a.text(
            xs[idx] + 0.14,
            y_any[idx] + hi_any[idx] + 2.2,
            f"{y_any[idx]:.0f}%",
            ha="center",
            va="bottom",
            fontsize=7.7,
            color=c_teal,
            fontweight="bold",
        )

    p_fish = stats["forensic_unmasking"]["fisher_superkepler_vs_core_p"]
    exp_f = int(np.floor(np.log10(p_fish)))
    mant_f = p_fish / (10.0**exp_f)
    ch = stats["forensic_unmasking"]["superkepler_channels"]
    n_sk = stats["forensic_unmasking"]["superkepler_ge_sqrt2"]["n_total"]
    n_sk_swc = stats["forensic_unmasking"]["superkepler_ge_sqrt2"]["n_same_wc"]
    f_sk_cat = 100.0 * stats["forensic_unmasking"]["superkepler_ge_sqrt2"]["frac_unmasked_dr4"]
    f_sk_swc = 100.0 * stats["forensic_unmasking"]["superkepler_ge_sqrt2"]["frac_same_wc_unmasked_or_pma3"]
    box_txt = (
        f"Above $\\sqrt{{2}}$ ceiling ($N={n_sk}$; same-WC ${n_sk_swc}$):\n"
        f"  DR4 catalog: {f_sk_cat:.1f}% (Fisher $p={mant_f:.1f}\\times 10^{{{exp_f}}}$)\n"
        f"  Same-WC cat OR $>3\\sigma$ shift: {f_sk_swc:.1f}%\n"
        f"  ACC:{ch['in_acc_pair']}  IPD:{ch['dr4_ipd_mult']}  RUWE:{ch['dr4_ruwe_gt125']}  TBO/3rd/RVS:{ch['in_tbo_pair']+ch['in_rp_triple']+ch['dr4_rv_var']}"
    )
    ax_a.text(
        0.03,
        0.74,
        box_txt,
        transform=ax_a.transAxes,
        ha="left",
        va="top",
        fontsize=7.3,
        color="#222222",
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#cccccc", alpha=0.95),
    )
    ax_a.text(3.55, 6.0, "Keplerian\nceiling $\\sqrt{2}$", ha="left", va="bottom", fontsize=7.5, color=c_orange, fontweight="bold")

    ax_a.set_xticks(xs)
    ax_a.set_xticklabels(labels)
    ax_a.set_xlim(-0.55, 4.55)
    ax_a.set_ylim(2.0, 92.0)
    ax_a.set_xlabel("DR3 Normalized Relative Velocity $\\tilde{v}_{\\mathrm{DR3}}$ (2–30 kAU, $\\mathrm{RUWE}_{\\mathrm{DR3}}<1.2$)")
    ax_a.set_ylabel("Unmasked Inner-Multiple Fraction (%)")
    ax_a.set_title("(a) Gaia DR4 Unmasks Hidden Inner Triples in DR3 Tail", fontweight="bold", loc="left")
    ax_a.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.2)

    # =========================================================================
    # PANEL (b): Effective gravity boost gamma = Geff/GN across 4 decades of gN
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])

    gn_curve = np.logspace(-1.0, 2.7, 300)
    g_mls = gamma_qumond_mls(gn_curve, 1.8)
    g_smp = gamma_qumond_simple(gn_curve, 1.8)

    ax_b.axhline(1.000, color="#555555", ls="--", lw=1.2, zorder=1, label="Newton / General Relativity ($\\gamma = 1$)")
    ax_b.fill_between(gn_curve, g_mls, g_smp, color=c_orange, alpha=0.18, zorder=1)
    ax_b.plot(gn_curve, g_mls, color=c_orange, ls="-.", lw=1.5, zorder=2, label="MOND + EFE (QUMOND, $\\gamma \\to 1.37$–$1.42$)")
    ax_b.plot(gn_curve, g_smp, color=c_orange, ls=":", lw=1.2, zorder=2)

    prof = stats["acceleration_profile_6bins"]
    gn_pts = np.array([b["med_gn_a0"] for b in prof])
    g3_pts = np.array([b["dr3_e1_raw"]["gamma"] for b in prof])
    ax_b.plot(
        gn_pts,
        g3_pts,
        "^--",
        mfc="white",
        mec=c_orange,
        color=c_orange,
        mew=1.3,
        ms=6.2,
        lw=1.2,
        zorder=3,
        label="Unpurged DR3 full-median $E_1$",
    )

    g4_e2 = np.array([b["dr4_e2_anchored_st"]["gamma"] for b in prof])
    g4_e2_lo = g4_e2 - np.array([b["dr4_e2_anchored_st"]["ci68"][0] for b in prof])
    g4_e2_hi = np.array([b["dr4_e2_anchored_st"]["ci68"][1] for b in prof]) - g4_e2
    ax_b.errorbar(
        gn_pts,
        g4_e2,
        yerr=[g4_e2_lo, g4_e2_hi],
        fmt="o",
        color=c_navy,
        ms=6.2,
        lw=1.5,
        capsize=3.0,
        zorder=4,
        label="Gaia DR4 Gold anchored $E_2$ ($\\tilde{v}<\\sqrt{2}$)",
    )

    e3_keys = [
        ("validation_0p2_2kau", "superthermal_1p3"),
        ("test_2_30kau", "superthermal_1p3"),
        ("mond_5_30kau", "superthermal_1p3"),
        ("deep_mond_7_30kau", "superthermal_1p3"),
    ]
    gn_e3 = np.array([stats["mixture_e3"][k][m]["med_gn_a0"] for k, m in e3_keys])
    g_e3 = np.array([stats["mixture_e3"][k][m]["gamma"] for k, m in e3_keys])
    lo_e3 = g_e3 - np.array([stats["mixture_e3"][k][m]["ci68_sys"][0] for k, m in e3_keys])
    hi_e3 = np.array([stats["mixture_e3"][k][m]["ci68_sys"][1] for k, m in e3_keys]) - g_e3
    ax_b.errorbar(
        gn_e3 * 0.88,
        g_e3,
        yerr=[lo_e3, hi_e3],
        fmt="D",
        color=c_teal,
        mec="white",
        mew=0.6,
        ms=6.3,
        lw=1.6,
        capsize=3.0,
        zorder=5,
        label="Gaia DR4 Gold mixture $E_3$ (incl. mass cal.)",
    )

    ax_b.axvline(1.0, color="#999999", ls=":", lw=0.9, zorder=0)
    ax_b.text(0.88, 0.865, "$g_N = a_0$", ha="left", va="bottom", fontsize=7.8, color="#666666")
    ax_b.set_xscale("log")
    ax_b.set_xlim(450.0, 0.12)
    ax_b.set_ylim(0.85, 1.50)
    ax_b.set_xlabel("Internal Newtonian Acceleration $g_N / a_0$  (Deep-MOND Regime $\\rightarrow$)")
    ax_b.set_ylabel("Effective Gravity Boost $\\gamma = G_{\\mathrm{eff}} / G_N$")
    ax_b.set_title("(b) Effective Gravity Across Four Decades of Acceleration", fontweight="bold", loc="left")
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.2)

    # =========================================================================
    # PANEL (c): Sub-a0 (5-30 kAU) vtilde histogram & E3 mixture decomposition
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    ex_m = extras["mond_5_30kau_st"]
    st_m = stats["mixture_e3"]["mond_5_30kau"]["superthermal_1p3"]
    centers = 0.5 * (bins[:-1] + bins[1:])
    counts = np.array(ex_m["counts"], dtype=float)
    n_tot = counts.sum()
    yerr_c = np.sqrt(np.maximum(counts, 1.0))

    bpmf_best = np.array(ex_m["bin_pmf_best"])
    bpmf_mond = np.array(ex_m["bin_pmf_qumond_mls"])
    f_res = st_m["f_res_triple"]

    mu_bin = n_tot * (1.0 - f_res) * bpmf_best
    mu_trp = n_tot * f_res * trip_pmf
    mu_tot = mu_bin + mu_trp
    mu_mond = n_tot * ((1.0 - f_res) * bpmf_mond + f_res * trip_pmf)

    ax_c.errorbar(
        centers,
        counts,
        yerr=yerr_c,
        fmt="o",
        color=c_dark,
        ms=3.6,
        lw=0.9,
        capsize=1.8,
        zorder=4,
        label=f"Gaia DR4 Gold (5–30 kAU, $N={int(n_tot)}$)",
    )
    ax_c.plot(
        centers,
        mu_tot,
        color=c_teal,
        lw=2.2,
        zorder=5,
        label=f"Best fit $E_3$: $\\gamma={st_m['gamma']:.3f}$, $f_{{\\mathrm{{res}}}}={100*f_res:.1f}\\%$",
    )
    ax_c.plot(centers, mu_bin, color=c_navy, ls="--", lw=1.4, zorder=3, label="Newtonian binaries component")
    ax_c.plot(centers, mu_trp, color=c_slate, ls=":", lw=1.5, zorder=3, label="Empirical DR4-unmasked triple template")
    ax_c.plot(
        centers,
        mu_mond,
        color=c_orange,
        ls="-.",
        lw=1.8,
        zorder=4,
        label=f"Star-by-star QUMOND+EFE ($\\alpha_{{\\mathrm{{grav}}}}=1$, excl. ${st_m['sigma_excl_qumond_mls_sys']:.1f}\\sigma$)",
    )

    ax_c.axvline(np.sqrt(2.0), color="#888888", ls="--", lw=0.9, zorder=1)
    ax_c.text(np.sqrt(2.0) + 0.04, counts.max() * 0.45, "$\\sqrt{2}$", fontsize=8.0, color="#666666")
    ax_c.set_xlim(0.0, 2.35)
    ax_c.set_ylim(0.0, counts.max() * 1.24)
    ax_c.set_xlabel("Normalized Sky-Plane Relative Velocity $\\tilde{v}_{\\mathrm{DR4}}$")
    ax_c.set_ylabel("Wide-Binary Pairs per $\\Delta\\tilde{v}=0.05$ Bin")
    ax_c.set_title("(c) Sub-$a_0$ ($g_N = 0.83\\,a_0$) Velocity Distribution & Fit", fontweight="bold", loc="left")
    ax_c.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.2)

    # =========================================================================
    # PANEL (d): Systematic-inclusive profile log-likelihood Delta ln L(alpha_grav)
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])

    ax_d.axvline(0.0, color="#444444", ls="--", lw=1.2, zorder=1)
    ax_d.axvline(1.0, color=c_orange, ls="-.", lw=1.3, zorder=1)
    for lvl, txt in [(-0.5, "1$\\sigma$"), (-4.5, "3$\\sigma$"), (-12.5, "5$\\sigma$")]:
        ax_d.axhline(lvl, color="#cccccc", ls=":", lw=0.9, zorder=0)
        ax_d.text(-0.33, lvl - 0.5, txt, ha="left", va="top", fontsize=7.2, color="#777777")

    curves = [
        (
            "mond_5_30kau_st",
            stats["mixture_e3"]["mond_5_30kau"]["superthermal_1p3"],
            f"Sub-$a_0$ 5–30 kAU ($\\alpha_e=1.3$, $N=922$)",
            c_navy,
            "-",
            2.1,
        ),
        (
            "mond_5_30kau_th",
            stats["mixture_e3"]["mond_5_30kau"]["thermal_1p0"],
            f"Sub-$a_0$ 5–30 kAU ($\\alpha_e=1.0$, thermal)",
            c_sky,
            "--",
            1.6,
        ),
        (
            "both_rvs_5_30kau_st",
            stats["mixture_e3"]["both_rvs_mond_5_30kau"]["superthermal_1p3"],
            f"Dual-RVS $|\\Delta\\mathrm{{RV}}|<3.5\\,\\mathrm{{km\\,s^{{-1}}}}$ ($N=765$, $\\alpha_e=1.3$)",
            c_teal,
            "-",
            1.9,
        ),
        (
            "deep_7_30kau_st",
            stats["mixture_e3"]["deep_mond_7_30kau"]["superthermal_1p3"],
            f"Deep MOND 7–30 kAU ($g_N=0.57\\,a_0$, $N=643$)",
            c_slate,
            "-.",
            1.7,
        ),
    ]
    y_min_plot = -38.0
    for ex_key, st_c, lbl, col, ls, lw in curves:
        ag_arr = np.array(extras[ex_key]["agrav_grid"])
        d_arr = np.array(extras[ex_key]["dll_agrav_sys"])
        ax_d.plot(ag_arr, d_arr, color=col, ls=ls, lw=lw, label=f"{lbl} [{st_c['sigma_excl_qumond_mls_sys']:.1f}$\\sigma$]", zorder=4)
        y_min_plot = min(y_min_plot, float(np.min(d_arr)))

    ax_d.text(0.03, -18.0, "Newton / GR\n($\\alpha_{\\mathrm{grav}}=0$)", ha="left", va="center", fontsize=7.5, color="#333333", fontweight="bold")
    ax_d.text(1.02, -3.0, "QUMOND+EFE\n($\\alpha_{\\mathrm{grav}}=1$)", ha="left", va="top", fontsize=7.4, color=c_orange, fontweight="bold")
    ax_d.set_xlim(-0.35, 1.25)
    ax_d.set_ylim(-37.5, 2.0)
    ax_d.set_xlabel("Gravity Interpolation Parameter $\\alpha_{\\mathrm{grav}}$  ($0=\\mathrm{Newton}$, $1=\\mathrm{QUMOND+EFE}$)")
    ax_d.set_ylabel("Marginalized Log-Likelihood $\\Delta\\ln\\mathcal{L}(\\alpha_{\\mathrm{grav}})$")
    sig_vals = [st["sigma_excl_qumond_mls_sys"] for _, st, *_ in curves]
    ax_d.set_title(
        f"(d) Marginalized Likelihood Excludes QUMOND+EFE at {min(sig_vals):.1f}–{max(sig_vals):.1f}$\\sigma$",
        fontweight="bold",
        loc="left",
    )
    ax_d.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=6.9)

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf", dpi=300)
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=300)
    plt.close(fig)
    print(f"Saved figures to {FIG_DIR / 'rnaas_figure1.pdf'} and .png", flush=True)


def main() -> None:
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

    # 2. Forensic DR3 -> DR4 unmasking audit in 2-30 kAU
    lowg3 = dr3[dr3["s_au_3"].between(2000.0, 30000.0)].copy()
    lowg3["same_wc"] = (lowg3["Gmag1"] >= 13.0) == (lowg3["Gmag2"] >= 13.0)

    v_edges = [
        ("Core\n<0.50", 0.0, 0.50),
        ("Core\n0.50–0.85", 0.50, 0.85),
        ("Wing\n0.85–1.15", 0.85, 1.15),
        ("High Wing\n1.15–1.41", 1.15, np.sqrt(2.0)),
        ("Tail\n$\\geq\\sqrt{2}$", np.sqrt(2.0), 2.51),
    ]
    vtilde_bins = []
    for lbl, lo, hi in v_edges:
        sub = lowg3[(lowg3["vt3"] >= lo) & (lowg3["vt3"] < hi)]
        swc = sub[sub["same_wc"]]
        n_s = int(len(sub))
        k_u = int(sub["unmasked_dr4"].sum())
        n_swc = int(len(swc))
        k_swc_u = int(swc["unmasked_dr4"].sum())
        k_swc_any = int((swc["unmasked_dr4"] | (swc["diff_pma_snr"] > 3.0)).sum())
        vtilde_bins.append(
            {
                "label": lbl,
                "bounds": [float(lo), float(hi)],
                "n_total": n_s,
                "k_unmasked_dr4": k_u,
                "frac_unmasked_dr4": float(k_u / max(n_s, 1)),
                "ci68_unmasked_dr4": list(wilson_ci68(k_u, n_s)),
                "n_same_wc": n_swc,
                "k_same_wc_unmasked_dr4": k_swc_u,
                "frac_same_wc_unmasked_dr4": float(k_swc_u / max(n_swc, 1)),
                "k_same_wc_unmasked_or_pma3": k_swc_any,
                "frac_same_wc_unmasked_or_pma3": float(k_swc_any / max(n_swc, 1)),
                "ci68_same_wc_unmasked_or_pma3": list(wilson_ci68(k_swc_any, n_swc)),
            }
        )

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
        res = {
            "n_total": n_s,
            "k_unmasked_dr4": k_u,
            "frac_unmasked_dr4": float(k_u / max(n_s, 1)),
        }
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

    # WC0/WC1 G=13 EDR3 frame-spin diagnostic on DR4-clean 2-30 kAU pairs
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

    sk_channels = {
        col: int(t_sub[col].sum())
        for col in [
            "in_acc_pair",
            "in_tbo_pair",
            "dr4_rv_var",
            "dr4_ipd_mult",
            "dr4_ruwe_gt125",
            "in_rp_triple",
            "split_dr4",
            "in_nls_pair",
        ]
    }
    all_channels_2_30 = {
        col: int(lowg3[col].sum())
        for col in [
            "in_acc_pair",
            "in_tbo_pair",
            "dr4_rv_var",
            "dr4_ipd_mult",
            "dr4_ruwe_gt125",
            "in_rp_triple",
            "split_dr4",
            "in_nls_pair",
        ]
    }

    # Distance- and magnitude-matched check (d<=100 pc, G<13.5)
    d100 = dr3[(1000.0 / dr3["Plx1"] <= 100.0) & (dr3["Gmag1"] < 13.5) & (dr3["Gmag2"] < 13.5)]
    d100_val = d100[d100["s_au_3"].between(200.0, 2000.0)]
    d100_tst = d100[d100["s_au_3"].between(2000.0, 30000.0)]

    # Matched-pair precision leap in 2-30 kAU
    valid4 = lowg3[lowg3["vt4_err"].notna() & (lowg3["vt4_err"] > 0)]
    gold_matched = dr4[dr4["s_au_4"] >= 2000.0].merge(
        dr3[["Source1", "Source2", "vt3_err"]], on=["Source1", "Source2"], how="inner"
    )
    med3_m = float(valid4["vt3_err"].median())
    med4_m = float(valid4["vt4_err"].median())
    prec_leap = {
        "n_matched_audit": int(len(valid4)),
        "median_sigma_vtilde_dr3_matched": med3_m,
        "median_sigma_vtilde_dr4_matched": med4_m,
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
            "val_0p2_2kau": regime_summary(d100_val),
            "test_2_30kau": regime_summary(d100_tst),
        },
        "precision_leap_2_30kau": prec_leap,
    }

    # 3. Synthetic Keplerian populations (1.2M orbits, dN/da ~ a^-1.6)
    n_sim = 1200000
    beta = 1.6
    a_sim = (
        40.0 ** (1.0 - beta) + rng.random(n_sim) * (120000.0 ** (1.0 - beta) - 40.0 ** (1.0 - beta))
    ) ** (1.0 / (1.0 - beta))
    pop_th = simulate_kepler_population(1.0, a_sim, rng)
    pop_st = simulate_kepler_population(1.3, a_sim, rng)
    pop_ht = simulate_kepler_population(1.5, a_sim, rng)

    # 4. E1 & E2 validation anchor + 6 acceleration bins
    val3 = dr3[dr3["s_au_3"].between(200.0, 2000.0)]
    val4 = dr4[dr4["s_au_4"].between(200.0, 2000.0)]

    e1_val3 = eval_median_estimator(val3, "vt3", "vt3_err", "mtot_3", pop_st, rng, trunc=None)
    e2_val4_th = eval_median_estimator(val4, "vt4", "vt4_err", "mtot_4", pop_th, rng, trunc=np.sqrt(2.0))
    e2_val4_st = eval_median_estimator(val4, "vt4", "vt4_err", "mtot_4", pop_st, rng, trunc=np.sqrt(2.0))

    sep_bins_6 = [
        (200, 600),
        (600, 2000),
        (2000, 4000),
        (4000, 7000),
        (7000, 13000),
        (13000, 30000),
    ]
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
                    "ci68": [
                        float(r4_th["ci68"][0] / e2_val4_th["gamma"]),
                        float(r4_th["ci68"][1] / e2_val4_th["gamma"]),
                    ],
                },
                "dr4_e2_anchored_st": {
                    "n_used": r4_st["n_used"],
                    "gamma": float(r4_st["gamma"] / e2_val4_st["gamma"]),
                    "ci68": [
                        float(r4_st["ci68"][0] / e2_val4_st["gamma"]),
                        float(r4_st["ci68"][1] / e2_val4_st["gamma"]),
                    ],
                },
            }
        )

    # 5. Joint E3 Mixture Likelihood + star-by-star QUMOND+EFE & mass-cal systematic marginalization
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
        res_th, ex_th = fit_mixture_e3(zdf, pop_th, trip_pmf, bins, rng, rel_se_mass, return_extras=(zname == "mond_5_30kau"))
        res_st, ex_st = fit_mixture_e3(zdf, pop_st, trip_pmf, bins, rng, rel_se_mass, return_extras=want_ex)
        mixture_e3[zname] = {
            "thermal_1p0": res_th,
            "superthermal_1p3": res_st,
        }
        if ex_th is not None:
            extras["mond_5_30kau_th"] = ex_th
        if ex_st is not None:
            key_map = {
                "mond_5_30kau": "mond_5_30kau_st",
                "both_rvs_mond_5_30kau": "both_rvs_5_30kau_st",
                "deep_mond_7_30kau": "deep_7_30kau_st",
            }
            extras[key_map[zname]] = ex_st

    # 6. Additional 5-30 kAU sensitivity checks (hyperthermal alpha_e=1.5, zone-matched template, 0.78x slower triples)
    z5 = e3_zones["mond_5_30kau"]
    res_ht, _ = fit_mixture_e3(z5, pop_ht, trip_pmf, bins, rng, rel_se_mass, return_extras=False)

    trip_530 = trip[trip["s_au_4"] >= 5000.0]
    th_530, _ = np.histogram(trip_530["vt4"].values, bins=bins, density=True)
    pmf_530 = (th_530 + 1e-6) / (th_530 + 1e-6).sum()
    res_z5_tpl, _ = fit_mixture_e3(z5, pop_st, pmf_530, bins, rng, rel_se_mass, return_extras=False)
    res_z5_tpl["n_template_pairs"] = int(len(trip_530))

    vt_slow = 0.78 * trip["vt4"].values
    th_sl, _ = np.histogram(vt_slow[(vt_slow >= 0.0) & (vt_slow <= 2.4)], bins=bins, density=True)
    pmf_sl = (th_sl + 1e-6) / (th_sl + 1e-6).sum()
    res_slow_tpl, _ = fit_mixture_e3(z5, pop_st, pmf_sl, bins, rng, rel_se_mass, return_extras=False)

    sensitivity_checks = {
        "hyperthermal_alpha1p5_5_30kau": res_ht,
        "zone_matched_5_30kau_triple_template": res_z5_tpl,
        "slower_0p78x_triple_template": res_slow_tpl,
    }

    stats = {
        "catalog_counts": {
            "rpo_visual_binaries": int(len(rpo)),
            "dr3_forensic_audit_total": int(len(dr3)),
            "dr3_forensic_audit_2_30kau": int(len(lowg3)),
            "dr4_gold_total": int(len(dr4)),
            "dr4_gold_both_rvs": int(len(dr4_both_rv)),
            "dr4_unmasked_triple_template": int(len(trip)),
        },
        "rpo_mass_calibration": rpo_stats,
        "forensic_unmasking": forensic,
        "validation_anchor_0p2_2kau": {
            "dr3_e1_raw": e1_val3,
            "dr4_e2_abs_th": e2_val4_th,
            "dr4_e2_abs_st": e2_val4_st,
        },
        "acceleration_profile_6bins": accel_prof,
        "mixture_e3": mixture_e3,
        "sensitivity_checks_5_30kau": sensitivity_checks,
    }

    out_json = DATA_DIR / "gravity_summary_stats.json"
    out_json.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    print(f"Wrote {out_json}", flush=True)

    # Compact console verification
    print("\n=== VERIFIED SUMMARY ===")
    print(
        f"RPO calibration (N={rpo_stats['n_visual_binaries']}): M_dyn/M_base = "
        f"{rpo_med:.4f} +/- {rpo_se:.4f} (rel={100*rel_se_mass:.2f}%)"
    )
    f2 = forensic["dr3_2_30kau_all"]
    fc = forensic["core_lt_0p85"]
    fw = forensic["wing_0p85_sqrt2"]
    ft = forensic["superkepler_ge_sqrt2"]
    print(
        f"DR3->DR4 Catalog Unmasking (2-30 kAU, N={f2['n_total']}): total={100*f2['frac_unmasked_dr4']:.1f}% | "
        f"core={100*fc['frac_unmasked_dr4']:.1f}% | wing={100*fw['frac_unmasked_dr4']:.1f}% | "
        f"tail>=sqrt2={100*ft['frac_unmasked_dr4']:.1f}% (Fisher p={forensic['fisher_superkepler_vs_core_p']:.2e})"
    )
    print(
        f"Same-WC Catalog OR >3sig Epoch Shift (N={f2['n_same_wc']}): "
        f"core={100*fc['frac_same_wc_unmasked_or_pma3']:.1f}% -> wing={100*fw['frac_same_wc_unmasked_or_pma3']:.1f}% -> "
        f"tail={100*ft['frac_same_wc_unmasked_or_pma3']:.1f}% | "
        f"Clean >3sig rate: cross-G13={100*wc_diag['pma_gt3_clean_cross_g13']:.1f}% vs "
        f"same-WC={100*wc_diag['pma_gt3_clean_same_wc']:.1f}% (faint G>=13.2={100*wc_diag['pma_gt3_clean_both_ge13p2']:.1f}%)"
    )
    print(
        f"Matched-pair precision leap (N={prec_leap['n_matched_audit']}): "
        f"{prec_leap['median_sigma_vtilde_dr3_matched']:.4f} -> {prec_leap['median_sigma_vtilde_dr4_matched']:.4f} "
        f"({prec_leap['median_pair_improvement_factor']:.2f}x; Gold matched={prec_leap['median_pair_gold_improvement_factor']:.2f}x, "
        f"Gold 2-30k med={prec_leap['median_sigma_vtilde_dr4_gold_all']:.4f})"
    )
    for b in accel_prof:
        print(
            f"  s={b['sep_au_bounds']} AU (gN/a0={b['med_gn_a0']:6.2f}, MLS={b['qumond_mls_pred']:.3f}): "
            f"DR3_E1={b['dr3_e1_raw']['gamma']:.3f} | "
            f"DR4_E2_anch(st)={b['dr4_e2_anchored_st']['gamma']:.3f} {b['dr4_e2_anchored_st']['ci68']}"
        )
    for zname, vals in mixture_e3.items():
        for mkey in ("thermal_1p0", "superthermal_1p3"):
            v = vals[mkey]
            print(
                f"  E3 {zname:22s} [{mkey:16s}]: gamma={v['gamma']:.3f} sys={v['ci68_sys']} "
                f"f_res={100*v['f_res_triple']:.1f}% | agrav={v['alpha_grav_sys']:+.3f} {v['alpha_grav_ci68_sys']} | "
                f"excl MLS: stat={v['sigma_excl_qumond_mls_stat']:.1f}sig, sys={v['sigma_excl_qumond_mls_sys']:.1f}sig"
            )
    for sname, sv in sensitivity_checks.items():
        print(
            f"  SENS {sname:38s}: gamma={sv['gamma']:.3f} sys={sv['ci68_sys']} f_res={100*sv['f_res_triple']:.1f}% | "
            f"excl MLS sys={sv['sigma_excl_qumond_mls_sys']:.1f}sig"
        )

    make_figure(stats, extras, trip_pmf, bins)


if __name__ == "__main__":
    main()

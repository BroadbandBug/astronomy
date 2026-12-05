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
from scipy.optimize import minimize
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.3,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 7.8,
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


def gamma_qumond_efe(gn_a0: np.ndarray | float, gext_a0: float = 1.8) -> np.ndarray | float:
    """Analytical QUMOND + Galactic external field effect boost gamma(gN/a0)."""
    y = np.hypot(gn_a0, gext_a0)
    nu_y = 0.5 + np.sqrt(0.25 + 1.0 / y)
    dlnnu_dlny = -1.0 / (2.0 * y * np.sqrt(0.25 + 1.0 / y) * nu_y)
    return nu_y * (1.0 + (gext_a0 / y) ** 2 * (dlnnu_dlny / 3.0))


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

    vx0, vy0 = pop_xy
    ir = rng.integers(0, len(obs_sig), size=len(vx0))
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
    profile_grid: np.ndarray | None = None,
) -> tuple[dict, dict | None]:
    """Fit joint (gamma, f_res) binned Poisson mixture likelihood E3."""
    obs_vt = df_zone["vt4"].values
    obs_sig = df_zone["vt4_err"].values
    obs_mt = df_zone["mtot_4"].values
    counts, _ = np.histogram(obs_vt, bins=bins)
    n_tot = int(counts.sum())

    vx0, vy0 = pop_xy
    ir = rng.integers(0, len(obs_sig), size=len(vx0))
    nx = rng.normal(0.0, obs_sig[ir])
    ny = rng.normal(0.0, obs_sig[ir])
    eb_ceil = 2.23 / np.sqrt(np.maximum(obs_mt[ir], 0.3))

    def binary_pmf(gamma: float) -> np.ndarray:
        rg = np.sqrt(gamma)
        vts = np.hypot(rg * vx0 + nx, rg * vy0 + ny)
        vts = vts[(vts < eb_ceil) & (vts < bins[-1])]
        bh, _ = np.histogram(vts, bins=bins, density=True)
        bpmf = bh + 1e-7
        return bpmf / bpmf.sum()

    def log_like(gamma: float, f_tr: float) -> float:
        if gamma <= 0.65 or gamma >= 1.65 or f_tr < 0.0 or f_tr > 0.45:
            return -1e18
        bpmf = binary_pmf(gamma)
        mu = n_tot * ((1.0 - f_tr) * bpmf + f_tr * trip_pmf)
        return float(np.sum(counts * np.log(mu) - mu))

    # Coarse grid search followed by Nelder-Mead refinement
    best = (-1e18, 1.0, 0.08)
    for gt in np.linspace(0.85, 1.38, 24):
        bpmf_g = binary_pmf(float(gt))
        for ft in np.linspace(0.0, 0.20, 21):
            mu = n_tot * ((1.0 - ft) * bpmf_g + ft * trip_pmf)
            ll = float(np.sum(counts * np.log(mu) - mu))
            if ll > best[0]:
                best = (ll, float(gt), float(ft))

    res = minimize(
        lambda x: -log_like(x[0], x[1]),
        [best[1], best[2]],
        method="Nelder-Mead",
        options={"xatol": 1e-4, "fatol": 1e-4},
    )
    g_mle = float(res.x[0])
    f_mle = float(np.clip(res.x[1], 0.0, 0.45))
    ll_max = -float(res.fun)

    def profile_at(gp: float) -> float:
        bpmf_p = binary_pmf(gp)
        def neg_ll_f(f_arr: np.ndarray) -> float:
            ft = float(f_arr[0])
            if ft < 0.0 or ft > 0.45:
                return 1e18
            mu = n_tot * ((1.0 - ft) * bpmf_p + ft * trip_pmf)
            return -float(np.sum(counts * np.log(mu) - mu))
        rp = minimize(neg_ll_f, [f_mle], method="Nelder-Mead", options={"xatol": 1e-4})
        return -float(rp.fun)

    ll_newt = profile_at(1.000)
    ll_m130 = profile_at(1.300)
    ll_m138 = profile_at(1.380)

    g_ci_grid = np.linspace(max(0.75, g_mle - 0.12), min(1.45, g_mle + 0.12), 55)
    ll_ci = np.array([profile_at(float(gp)) for gp in g_ci_grid])
    in_1sig = g_ci_grid[ll_ci >= ll_max - 0.5]
    g_lo = float(in_1sig.min()) if len(in_1sig) else g_mle
    g_hi = float(in_1sig.max()) if len(in_1sig) else g_mle

    result = {
        "n_total": n_tot,
        "med_gn_a0": float(df_zone["gn_a0_4"].median()),
        "gamma": g_mle,
        "ci68": [g_lo, g_hi],
        "f_res_triple": f_mle,
        "dlnL_vs_newton_1p0": float(max(0.0, ll_max - ll_newt)),
        "dlnL_vs_mond_1p30": float(max(0.0, ll_max - ll_m130)),
        "sigma_excl_mond_1p30": float(np.sqrt(max(0.0, 2.0 * (ll_max - ll_m130)))),
        "dlnL_vs_mond_1p38": float(max(0.0, ll_max - ll_m138)),
        "sigma_excl_mond_1p38": float(np.sqrt(max(0.0, 2.0 * (ll_max - ll_m138)))),
    }

    extra = None
    if profile_grid is not None:
        dll_curve = [float(profile_at(float(gp)) - ll_max) for gp in profile_grid]
        extra = {
            "gamma_grid": [float(x) for x in profile_grid],
            "dll_curve": dll_curve,
            "counts": [int(c) for c in counts],
            "bin_pmf_best": [float(x) for x in binary_pmf(g_mle)],
            "bin_pmf_mond138": [float(x) for x in binary_pmf(1.380)],
        }
    return result, extra


def make_figure(stats: dict, extras: dict, dr3: pd.DataFrame, trip_pmf: np.ndarray, bins: np.ndarray) -> None:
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
    # PANEL (a): Direct Gaia DR4 unmasking of hidden triples in DR3-clean pairs
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    f_bins = stats["forensic_unmasking"]["vtilde_bins"]
    xs = np.arange(len(f_bins), dtype=float)
    labels = [b["label"] for b in f_bins]

    y_cat = np.array([100.0 * b["frac_unmasked_dr4"] for b in f_bins])
    lo_cat = y_cat - np.array([100.0 * b["ci68_unmasked_dr4"][0] for b in f_bins])
    hi_cat = np.array([100.0 * b["ci68_unmasked_dr4"][1] for b in f_bins]) - y_cat

    y_any = np.array([100.0 * b["frac_unmasked_or_pma3"] for b in f_bins])
    lo_any = y_any - np.array([100.0 * b["ci68_unmasked_or_pma3"][0] for b in f_bins])
    hi_any = np.array([100.0 * b["ci68_unmasked_or_pma3"][1] for b in f_bins]) - y_any

    ax_a.axvline(3.5, color=c_orange, ls="--", lw=1.2, zorder=1)
    ax_a.axvspan(3.5, 4.6, color=c_orange, alpha=0.08, zorder=0)

    ax_a.errorbar(
        xs - 0.11,
        y_cat,
        yerr=[lo_cat, hi_cat],
        fmt="o-",
        color=c_navy,
        ms=6.5,
        lw=1.8,
        capsize=3.0,
        zorder=4,
        label="DR4 catalog multiplicity (NSS / RUWE / RVS / IPD / split)",
    )
    ax_a.errorbar(
        xs + 0.11,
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
        label="Catalog multiplicity OR $>3\\sigma$ epoch shift $|\\Delta\\boldsymbol{\\mu}_{4}-\\Delta\\boldsymbol{\\mu}_{3}|$",
    )

    for idx, b in enumerate(f_bins):
        ax_a.text(
            xs[idx] - 0.12,
            y_cat[idx] - lo_cat[idx] - 3.2,
            f"{y_cat[idx]:.0f}%",
            ha="center",
            va="top",
            fontsize=7.8,
            color=c_navy,
            fontweight="bold",
        )
        ax_a.text(
            xs[idx] + 0.12,
            y_any[idx] + hi_any[idx] + 2.2,
            f"{y_any[idx]:.0f}%",
            ha="center",
            va="bottom",
            fontsize=7.8,
            color=c_teal,
            fontweight="bold",
        )

    p_fish = stats["forensic_unmasking"]["fisher_superkepler_vs_core_p"]
    exp_f = int(np.floor(np.log10(p_fish)))
    mant_f = p_fish / (10.0**exp_f)
    ch = stats["forensic_unmasking"]["superkepler_channels"]
    n_sk = stats["forensic_unmasking"]["superkepler_ge_sqrt2"]["n_total"]
    box_txt = (
        f"Above $\\sqrt{{2}}$ ceiling ($N={n_sk}$):\n"
        f"  DR4 unmasked: {100*stats['forensic_unmasking']['superkepler_ge_sqrt2']['frac_unmasked_dr4']:.1f}% "
        f"(Fisher $p={mant_f:.1f}\\times 10^{{{exp_f}}}$)\n"
        f"  ACC: {ch['in_acc_pair']}  TBO: {ch['in_tbo_pair']}  RVS: {ch['dr4_rv_var']}  IPD/3rd: {ch['dr4_ipd_mult'] + ch['in_rp_triple']}"
    )
    ax_a.text(
        0.03,
        0.65,
        box_txt,
        transform=ax_a.transAxes,
        ha="left",
        va="top",
        fontsize=7.6,
        color="#222222",
        bbox=dict(boxstyle="round,pad=0.32", fc="white", ec="#cccccc", alpha=0.94),
    )
    ax_a.text(3.55, 8.0, "Keplerian\nceiling $\\sqrt{2}$", ha="left", va="bottom", fontsize=7.6, color=c_orange, fontweight="bold")

    ax_a.set_xticks(xs)
    ax_a.set_xticklabels(labels)
    ax_a.set_xlim(-0.5, 4.55)
    ax_a.set_ylim(2.0, 96.0)
    ax_a.set_xlabel("DR3 Normalized Relative Velocity $\\tilde{v}_{\\mathrm{DR3}}$ (2–30 kAU, $\\mathrm{RUWE}_{\\mathrm{DR3}}<1.2$)")
    ax_a.set_ylabel("Unmasked Inner-Multiple Fraction (%)")
    ax_a.set_title("(a) Gaia DR4 Unmasks Hidden Inner Triples in DR3 Tail", fontweight="bold", loc="left")
    ax_a.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.4)

    # =========================================================================
    # PANEL (b): Effective gravity boost gamma = Geff/GN across 4 decades of gN
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])

    gn_curve = np.logspace(-1.0, 2.7, 300)
    g_qum = gamma_qumond_efe(gn_curve, 1.8)
    # Asymptotic AQUAL-EFE upper curve (saturating around 1.38 vs QUMOND 1.30)
    g_aq = 1.0 + (g_qum - 1.0) * (0.38 / (gamma_qumond_efe(1e-3, 1.8) - 1.0))

    ax_b.axhline(1.000, color="#555555", ls="--", lw=1.2, zorder=1, label="Newton / General Relativity ($\\gamma = 1$)")
    ax_b.fill_between(gn_curve, g_qum, g_aq, color=c_orange, alpha=0.18, zorder=1)
    ax_b.plot(gn_curve, g_aq, color=c_orange, ls="-.", lw=1.5, zorder=2, label="MOND + EFE ($\\gamma \\to 1.30$–$1.38$)")
    ax_b.plot(gn_curve, g_qum, color=c_orange, ls=":", lw=1.1, zorder=2)

    # DR3 unpurged full-median E1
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

    # DR4 Gold validation-anchored E2 (superthermal a=1.3)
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
        label="Gaia DR4 Gold truncated $E_2$ ($\\tilde{v}<\\sqrt{2}$)",
    )

    # DR4 Gold joint mixture E3 (superthermal a=1.3) in key zones
    e3_keys = [
        ("validation_0p2_2kau", "superthermal_1p3"),
        ("test_2_30kau", "superthermal_1p3"),
        ("mond_5_30kau", "superthermal_1p3"),
        ("deep_mond_7_30kau", "superthermal_1p3"),
    ]
    gn_e3 = np.array([stats["mixture_e3"][k][m]["med_gn_a0"] for k, m in e3_keys])
    g_e3 = np.array([stats["mixture_e3"][k][m]["gamma"] for k, m in e3_keys])
    lo_e3 = g_e3 - np.array([stats["mixture_e3"][k][m]["ci68"][0] for k, m in e3_keys])
    hi_e3 = np.array([stats["mixture_e3"][k][m]["ci68"][1] for k, m in e3_keys]) - g_e3
    ax_b.errorbar(
        gn_e3 * 0.90,
        g_e3,
        yerr=[lo_e3, hi_e3],
        fmt="D",
        color=c_teal,
        mec="white",
        mew=0.6,
        ms=6.4,
        lw=1.6,
        capsize=3.0,
        zorder=5,
        label="Gaia DR4 Gold joint mixture $E_3$",
    )

    ax_b.axvline(1.0, color="#999999", ls=":", lw=0.9, zorder=0)
    ax_b.text(0.88, 0.87, "$g_N = a_0$", ha="left", va="bottom", fontsize=7.8, color="#666666")
    ax_b.set_xscale("log")
    ax_b.set_xlim(450.0, 0.12)  # Inverted: high acceleration left -> deep MOND right
    ax_b.set_ylim(0.85, 1.48)
    ax_b.set_xlabel("Internal Newtonian Acceleration $g_N / a_0$  (Deep-MOND Regime $\\rightarrow$)")
    ax_b.set_ylabel("Effective Gravity Boost $\\gamma = G_{\\mathrm{eff}} / G_N$")
    ax_b.set_title("(b) Effective Gravity Across Four Decades of Acceleration", fontweight="bold", loc="left")
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.3)

    # =========================================================================
    # PANEL (c): Sub-a0 (5-30 kAU) vtilde histogram & E3 mixture decomposition
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    ex_m = extras["mond_5_30kau_st"]
    st_m = stats["mixture_e3"]["mond_5_30kau"]["superthermal_1p3"]
    centers = 0.5 * (bins[:-1] + bins[1:])
    width = bins[1] - bins[0]
    counts = np.array(ex_m["counts"], dtype=float)
    n_tot = counts.sum()
    yerr_c = np.sqrt(np.maximum(counts, 1.0))

    bpmf_best = np.array(ex_m["bin_pmf_best"])
    bpmf_mond = np.array(ex_m["bin_pmf_mond138"])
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
        label=f"MOND+EFE ($\\gamma=1.38$, excl. ${st_m['sigma_excl_mond_1p38']:.1f}\\sigma$)",
    )

    ax_c.axvline(np.sqrt(2.0), color="#888888", ls="--", lw=0.9, zorder=1)
    ax_c.text(np.sqrt(2.0) + 0.04, counts.max() * 0.45, "$\\sqrt{2}$", fontsize=8.0, color="#666666")
    ax_c.set_xlim(0.0, 2.35)
    ax_c.set_ylim(0.0, counts.max() * 1.24)
    ax_c.set_xlabel("Normalized Sky-Plane Relative Velocity $\\tilde{v}_{\\mathrm{DR4}}$")
    ax_c.set_ylabel("Wide-Binary Pairs per $\\Delta\\tilde{v}=0.05$ Bin")
    ax_c.set_title("(c) Sub-$a_0$ ($g_N = 0.83\\,a_0$) Velocity Distribution & Fit", fontweight="bold", loc="left")
    ax_c.legend(loc="upper right", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.4)

    # =========================================================================
    # PANEL (d): Profile log-likelihood Delta ln L(gamma)
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])

    ax_d.axvline(1.000, color="#444444", ls="--", lw=1.2, zorder=1)
    ax_d.axvspan(1.30, 1.40, color=c_orange, alpha=0.18, zorder=0)
    ax_d.axvline(1.38, color=c_orange, ls="-.", lw=1.1, zorder=1)
    for lvl, txt in [(-0.5, "1$\\sigma$"), (-4.5, "3$\\sigma$"), (-12.5, "5$\\sigma$")]:
        ax_d.axhline(lvl, color="#cccccc", ls=":", lw=0.9, zorder=0)
        ax_d.text(0.858, lvl - 0.6, txt, ha="left", va="top", fontsize=7.2, color="#777777")

    curves = [
        (
            "mond_5_30kau_st",
            stats["mixture_e3"]["mond_5_30kau"]["superthermal_1p3"],
            f"Sub-$a_0$ 5–30 kAU ($\\alpha=1.3$, $N=922$)",
            c_navy,
            "-",
            2.1,
        ),
        (
            "mond_5_30kau_th",
            stats["mixture_e3"]["mond_5_30kau"]["thermal_1p0"],
            f"Sub-$a_0$ 5–30 kAU ($\\alpha=1.0$, thermal)",
            c_sky,
            "--",
            1.6,
        ),
        (
            "both_rvs_5_30kau_th",
            stats["mixture_e3"]["both_rvs_mond_5_30kau"]["thermal_1p0"],
            f"Both-RVS $|\\Delta\\mathrm{{RV}}|<3.5\\,\\mathrm{{km\\,s^{{-1}}}}$ ($N=765$)",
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
    for ex_key, _, lbl, col, ls, lw in curves:
        g_arr = np.array(extras[ex_key]["gamma_grid"])
        d_arr = np.array(extras[ex_key]["dll_curve"])
        ax_d.plot(g_arr, d_arr, color=col, ls=ls, lw=lw, label=lbl, zorder=4)

    ax_d.text(1.01, -46.5, "Newton / GR\n($\\gamma=1.00$)", ha="left", va="bottom", fontsize=7.6, color="#333333", fontweight="bold")
    ax_d.text(1.35, -3.5, "MOND+EFE\n(1.30–1.40)", ha="center", va="top", fontsize=7.4, color=c_orange, fontweight="bold")
    ax_d.set_xlim(0.85, 1.44)
    ax_d.set_ylim(-48.0, 2.0)
    ax_d.set_xlabel("Effective Gravity Parameter $\\gamma = G_{\\mathrm{eff}} / G_N$")
    ax_d.set_ylabel("Profile Log-Likelihood $\\Delta\\ln\\mathcal{L}(\\gamma)$")
    sig_vals = [st["sigma_excl_mond_1p38"] for _, st, *_ in curves]
    ax_d.set_title(
        f"(d) Profile Likelihood Excludes MOND+EFE at {min(sig_vals):.1f}–{max(sig_vals):.1f}$\\sigma$",
        fontweight="bold",
        loc="left",
    )
    ax_d.legend(loc="lower left", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.3)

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

    # 1. RPO mass calibration stats
    rpo_ratios = rpo["mass_ratio_dyn_to_base"].values
    rpo_stats = {
        "n_visual_binaries": int(len(rpo)),
        "median_m_dyn_over_m_base": float(np.median(rpo_ratios)),
        "iqr_m_dyn_over_m_base": [float(np.percentile(rpo_ratios, 25)), float(np.percentile(rpo_ratios, 75))],
    }

    # 2. Forensic DR3 -> DR4 unmasking audit in 2-30 kAU
    lowg3 = dr3[dr3["s_au_3"].between(2000.0, 30000.0)].copy()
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
        n_s = int(len(sub))
        k_u = int(sub["unmasked_dr4"].sum())
        k_any = int((sub["unmasked_dr4"] | (sub["diff_pma_snr"] > 3.0)).sum())
        vtilde_bins.append(
            {
                "label": lbl,
                "bounds": [float(lo), float(hi)],
                "n_total": n_s,
                "k_unmasked_dr4": k_u,
                "frac_unmasked_dr4": float(k_u / max(n_s, 1)),
                "ci68_unmasked_dr4": list(wilson_ci68(k_u, n_s)),
                "k_unmasked_or_pma3": k_any,
                "frac_unmasked_or_pma3": float(k_any / max(n_s, 1)),
                "ci68_unmasked_or_pma3": list(wilson_ci68(k_any, n_s)),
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
        k_p = int((sub["diff_pma_snr"] > 3.0).sum())
        k_any = int((sub["unmasked_dr4"] | (sub["diff_pma_snr"] > 3.0)).sum())
        return {
            "n_total": n_s,
            "k_unmasked_dr4": k_u,
            "frac_unmasked_dr4": float(k_u / max(n_s, 1)),
            "k_pma_gt3": k_p,
            "frac_pma_gt3": float(k_p / max(n_s, 1)),
            "k_unmasked_or_pma3": k_any,
            "frac_unmasked_or_pma3": float(k_any / max(n_s, 1)),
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

    forensic = {
        "dr3_2_30kau_all": regime_summary(lowg3),
        "core_lt_0p85": regime_summary(c_sub),
        "wing_0p85_sqrt2": regime_summary(w_sub),
        "superkepler_ge_sqrt2": regime_summary(t_sub),
        "fisher_superkepler_vs_core_p": float(p_fish_sk),
        "superkepler_channels": sk_channels,
        "all_2_30kau_channels": all_channels_2_30,
        "vtilde_bins": vtilde_bins,
        "distance_mag_matched_d100_G13p5": {
            "val_0p2_2kau": regime_summary(d100_val),
            "test_2_30kau": regime_summary(d100_tst),
        },
        "precision_leap_2_30kau": {
            "median_sigma_vtilde_dr3": float(lowg3["vt3_err"].median()),
            "median_sigma_vtilde_dr4_gold": float(dr4[dr4["s_au_4"] >= 2000.0]["vt4_err"].median()),
        },
    }

    # 3. Synthetic Keplerian populations (1.2M orbits, dN/da ~ a^-1.6)
    n_sim = 1200000
    beta = 1.6
    a_sim = (
        40.0 ** (1.0 - beta) + rng.random(n_sim) * (120000.0 ** (1.0 - beta) - 40.0 ** (1.0 - beta))
    ) ** (1.0 / (1.0 - beta))
    pop_th = simulate_kepler_population(1.0, a_sim, rng)
    pop_st = simulate_kepler_population(1.3, a_sim, rng)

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
                "qumond_efe_pred": float(gamma_qumond_efe(gn_med, 1.8)),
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

    # 5. Joint (gamma, f_res) Poisson Mixture Likelihood E3 using empirical DR4-unmasked triples
    bins = np.linspace(0.0, 2.4, 49)
    thist, _ = np.histogram(trip["vt4"].values, bins=bins, density=True)
    trip_pmf = (thist + 1e-6) / (thist + 1e-6).sum()
    prof_grid = np.linspace(0.85, 1.44, 60)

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
        pg_th = prof_grid if zname in ("mond_5_30kau", "both_rvs_mond_5_30kau") else None
        pg_st = prof_grid if zname in ("mond_5_30kau", "deep_mond_7_30kau") else None
        res_th, ex_th = fit_mixture_e3(zdf, pop_th, trip_pmf, bins, rng, profile_grid=pg_th)
        res_st, ex_st = fit_mixture_e3(zdf, pop_st, trip_pmf, bins, rng, profile_grid=pg_st)
        mixture_e3[zname] = {
            "thermal_1p0": res_th,
            "superthermal_1p3": res_st,
        }
        if ex_th is not None:
            key = "mond_5_30kau_th" if zname == "mond_5_30kau" else "both_rvs_5_30kau_th"
            extras[key] = ex_th
        if ex_st is not None:
            key = "mond_5_30kau_st" if zname == "mond_5_30kau" else "deep_7_30kau_st"
            extras[key] = ex_st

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
    }

    out_json = DATA_DIR / "gravity_summary_stats.json"
    out_json.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    print(f"Wrote {out_json}", flush=True)

    # Compact console verification
    print("\n=== VERIFIED SUMMARY ===")
    print(f"RPO calibration (N={rpo_stats['n_visual_binaries']}): M_dyn/M_base = {rpo_stats['median_m_dyn_over_m_base']:.4f}")
    f2 = forensic["dr3_2_30kau_all"]
    fc = forensic["core_lt_0p85"]
    fw = forensic["wing_0p85_sqrt2"]
    ft = forensic["superkepler_ge_sqrt2"]
    print(
        f"DR3->DR4 Unmasking (2-30 kAU, N={f2['n_total']}): total={100*f2['frac_unmasked_dr4']:.1f}% | "
        f"core={100*fc['frac_unmasked_dr4']:.1f}% | wing={100*fw['frac_unmasked_dr4']:.1f}% | "
        f"tail>=sqrt2={100*ft['frac_unmasked_dr4']:.1f}% (OR>3sig PMA={100*ft['frac_unmasked_or_pma3']:.1f}%, Fisher p={forensic['fisher_superkepler_vs_core_p']:.2e})"
    )
    print(
        f"Precision leap (2-30 kAU): sigma_vt DR3={forensic['precision_leap_2_30kau']['median_sigma_vtilde_dr3']:.4f} "
        f"-> DR4 Gold={forensic['precision_leap_2_30kau']['median_sigma_vtilde_dr4_gold']:.4f}"
    )
    print(
        f"Validation (0.2-2 kAU): DR4 E2(st)={e2_val4_st['gamma']:.3f} {e2_val4_st['ci68']} | "
        f"DR4 E2(th)={e2_val4_th['gamma']:.3f} | DR3 E1={e1_val3['gamma']:.3f}"
    )
    for b in accel_prof:
        print(
            f"  s={b['sep_au_bounds']} AU (gN/a0={b['med_gn_a0']:6.2f}): "
            f"DR3_E1={b['dr3_e1_raw']['gamma']:.3f} | "
            f"DR4_E2_anch(st)={b['dr4_e2_anchored_st']['gamma']:.3f} {b['dr4_e2_anchored_st']['ci68']} (N={b['dr4_e2_anchored_st']['n_used']})"
        )
    for zname, vals in mixture_e3.items():
        for mkey in ("thermal_1p0", "superthermal_1p3"):
            v = vals[mkey]
            print(
                f"  E3 {zname:22s} [{mkey:16s}]: gamma={v['gamma']:.3f} {v['ci68']} "
                f"f_res={100*v['f_res_triple']:.1f}% | dlnL(1.0)={v['dlnL_vs_newton_1p0']:.2f} | "
                f"excl(1.38)={v['sigma_excl_mond_1p38']:.1f}sig | excl(1.30)={v['sigma_excl_mond_1p30']:.1f}sig"
            )

    make_figure(stats, extras, dr3, trip_pmf, bins)


if __name__ == "__main__":
    main()

"""
Offline statistical verification and 4-panel publication figure generator for
Gaia DR4 wide-binary / cold-planet 3D co-revolution chirality.

Reads CSV catalogs from data/, writes data/chirality_summary_stats.json, and
renders figures/rnaas_figure1.pdf and figures/rnaas_figure1.png.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from scipy.stats import binomtest, fisher_exact, ks_1samp, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.linewidth": 0.9,
    }
)


def wilson_ci68(k: int, n: int, z: float = 1.0) -> tuple[float, float]:
    """Wilson score confidence interval (default 1-sigma, 68.27%)."""
    if n <= 0:
        return (float("nan"), float("nan"))
    p = k / n
    denom = 1.0 + (z * z) / n
    center = (p + (z * z) / (2.0 * n)) / denom
    half = (z / denom) * np.sqrt(p * (1.0 - p) / n + (z * z) / (4.0 * n * n))
    return (float(max(0.0, center - half)), float(min(1.0, center + half)))


def summarize_subset(
    df: pd.DataFrame,
    snr_col: str = "lz_orb_snr",
    same_col: str = "same_orb",
    pa_err_max: float = 25.0,
) -> dict:
    """Compute chirality and sky-plane nodal alignment statistics for a subset."""
    n_total = int(len(df))
    s_lz = df[
        (df[snr_col] >= 3.0)
        & (np.abs(df["inclination"] - 90.0) > 2.0 * df["inclination_error"])
    ]
    n_lz = int(len(s_lz))
    k_pro = int(s_lz[same_col].sum())
    frac = float(k_pro / n_lz) if n_lz > 0 else float("nan")
    ci_lo, ci_hi = wilson_ci68(k_pro, n_lz)
    p_binom = float(binomtest(k_pro, n_lz, 0.5).pvalue) if n_lz > 0 else 1.0
    psi_deg = float(180.0 * (1.0 - frac)) if n_lz > 0 else float("nan")
    psi_err_deg = float(180.0 * 0.5 * (ci_hi - ci_lo)) if n_lz > 0 else float("nan")

    s_pa = df[
        (df["pos_ascending_node_error"] < pa_err_max)
        & (np.sin(np.deg2rad(df["inclination"])) > 0.4)
    ]
    n_pa = int(len(s_pa))
    med_dpa = float(s_pa["dpa_90"].median()) if n_pa > 0 else float("nan")
    q25_dpa = float(s_pa["dpa_90"].quantile(0.25)) if n_pa > 0 else float("nan")
    q75_dpa = float(s_pa["dpa_90"].quantile(0.75)) if n_pa > 0 else float("nan")
    p_ks = (
        float(ks_1samp(s_pa["dpa_90"].values / 90.0, lambda x: x).pvalue)
        if n_pa >= 5
        else 1.0
    )

    return {
        "n_total": n_total,
        "k_prograde": k_pro,
        "n_chirality": n_lz,
        "f_plus": frac,
        "f_plus_ci68": [ci_lo, ci_hi],
        "p_binom": p_binom,
        "psi_mean_deg": psi_deg,
        "psi_err_deg": psi_err_deg,
        "n_pa": n_pa,
        "median_dpa_deg": med_dpa,
        "iqr_dpa_deg": [q25_dpa, q75_dpa],
        "p_ks_dpa": p_ks,
    }


def bootstrap_median_ci68(values: np.ndarray, rng: np.random.Generator, n_boot: int = 4000) -> tuple[float, float]:
    """68% bootstrap confidence interval for a median."""
    if len(values) < 3:
        return (float("nan"), float("nan"))
    idx = rng.integers(0, len(values), size=(n_boot, len(values)))
    meds = np.median(values[idx], axis=1)
    lo, hi = np.percentile(meds, [15.865, 84.135])
    return (float(lo), float(hi))


def fmt_p(p: float) -> str:
    if p < 1e-4:
        exp = int(np.floor(np.log10(p)))
        mant = p / (10.0**exp)
        return f"p = {mant:.1f}e{exp}"
    if p < 0.01:
        return f"p = {p:.4f}"
    return f"p = {p:.2f}"


def compute_all_stats(
    rpo: pd.DataFrame,
    rp: pd.DataFrame,
    bw: pd.DataFrame,
    ub: pd.DataFrame,
) -> dict:
    """Compute full statistical verification table."""
    rng = np.random.default_rng(20261205)

    # 1. Ground-truth sign calibration
    rpo_v = rpo[rpo["valid_incl"] == True]  # noqa: E712
    rpo_n = int(len(rpo_v))
    rpo_k = int(rpo_v["sign_agree"].sum())
    rpo_ci = wilson_ci68(rpo_k, rpo_n)
    rpo_stats = {
        "n_total": int(len(rpo)),
        "n_valid_incl": rpo_n,
        "k_agree": rpo_k,
        "f_agree": float(rpo_k / rpo_n),
        "f_agree_ci68": [rpo_ci[0], rpo_ci[1]],
        "p_binom": float(binomtest(rpo_k, rpo_n, 0.5).pvalue),
    }

    # Common masks on all-sky bound wide binaries
    dark80 = bw["p_dark"] >= 0.80
    unblended = (bw["sep_arcsec"] > 2.5) & (bw["comp_ruwe"] < 1.4)
    gold = bw["gold_sample"] == True  # noqa: E712

    m_lt13 = dark80 & (bw["m2_dark"] < 13.0)
    m_13_23 = dark80 & (bw["m2_dark"] >= 13.0) & (bw["m2_dark"] < 23.0)
    m_lt23 = dark80 & (bw["m2_dark"] < 23.0)
    m_bd = dark80 & (bw["m2_dark"] >= 23.0) & (bw["m2_dark"] <= 80.0)
    m_vlm = dark80 & (bw["m2_dark"] > 80.0) & (bw["m2_dark"] < 140.0)

    subsets = {
        "planets_lt13_all": summarize_subset(bw[m_lt13]),
        "planets_lt13_unblended": summarize_subset(bw[m_lt13 & unblended]),
        "planets_lt13_gold": summarize_subset(bw[gold & (bw["m2_dark"] < 13.0)]),
        "superjupiters_13_23_all": summarize_subset(bw[m_13_23]),
        "superjupiters_13_23_unblended": summarize_subset(bw[m_13_23 & unblended]),
        "planets_lt23_all": summarize_subset(bw[m_lt23]),
        "planets_lt23_unblended": summarize_subset(bw[m_lt23 & unblended]),
        "planets_lt23_gold": summarize_subset(bw[gold & (bw["m2_dark"] < 23.0)]),
        "planets_lt23_sep_lt700": summarize_subset(bw[m_lt23 & (bw["sep_au"] < 700.0)]),
        "planets_lt23_sep_ge700": summarize_subset(bw[m_lt23 & (bw["sep_au"] >= 700.0)]),
        "planets_lt23_ecc_lt025": summarize_subset(bw[m_lt23 & (bw["eccentricity"] < 0.25)]),
        "planets_lt23_ecc_ge025": summarize_subset(bw[m_lt23 & (bw["eccentricity"] >= 0.25)]),
        "brown_dwarfs_23_80_all": summarize_subset(bw[m_bd]),
        "brown_dwarfs_23_80_unblended": summarize_subset(bw[m_bd & unblended]),
        "brown_dwarfs_23_80_gold": summarize_subset(bw[gold & (bw["m2_dark"] >= 23.0) & (bw["m2_dark"] <= 80.0)]),
        "vlm_stars_80_140_all": summarize_subset(bw[m_vlm]),
        "vlm_stars_80_140_unblended": summarize_subset(bw[m_vlm & unblended]),
    }

    # Fine separation bins for <23 MJup planets
    sep_bins = [
        ("sep_lt300", 0.0, 300.0),
        ("sep_300_700", 300.0, 700.0),
        ("sep_700_2500", 700.0, 2500.0),
        ("sep_2500_20000", 2500.0, 20001.0),
    ]
    fine_sep = {}
    for name, lo, hi in sep_bins:
        sub = bw[m_lt23 & (bw["sep_au"] >= lo) & (bw["sep_au"] < hi)]
        st = summarize_subset(sub)
        s_pa = sub[
            (sub["pos_ascending_node_error"] < 25.0)
            & (np.sin(np.deg2rad(sub["inclination"])) > 0.4)
        ]
        lo_m, hi_m = bootstrap_median_ci68(s_pa["dpa_90"].values, rng)
        st["median_dpa_ci68"] = [lo_m, hi_m]
        st["median_sep_au"] = float(sub["sep_au"].median()) if len(sub) else float("nan")
        st["sep_bounds_au"] = [lo, hi]
        fine_sep[name] = st

    # Also add bootstrap 68% CI on the two main <700 vs >=700 AU regimes
    for key, mask in [
        ("planets_lt23_sep_lt700", m_lt23 & (bw["sep_au"] < 700.0)),
        ("planets_lt23_sep_ge700", m_lt23 & (bw["sep_au"] >= 700.0)),
    ]:
        sub = bw[mask]
        s_pa = sub[
            (sub["pos_ascending_node_error"] < 25.0)
            & (np.sin(np.deg2rad(sub["inclination"])) > 0.4)
        ]
        lo_m, hi_m = bootstrap_median_ci68(s_pa["dpa_90"].values, rng)
        subsets[key]["median_dpa_ci68"] = [lo_m, hi_m]

    # nss_resolved_pair hierarchical triples
    rp_subsets = {
        "rp_all_strict_bound": summarize_subset(rp, snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
        "rp_sep_lt2p5": summarize_subset(rp[rp["sep_arcsec"] < 2.5], snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
        "rp_sep_ge2p5": summarize_subset(rp[rp["sep_arcsec"] >= 2.5], snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
        "rp_sep_ge4p0": summarize_subset(rp[rp["sep_arcsec"] >= 4.0], snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
        "rp_stars_gt140_all": summarize_subset(rp[rp["m2_dark"] > 140.0], snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
        "rp_stars_gt140_unblended": summarize_subset(rp[(rp["m2_dark"] > 140.0) & (rp["sep_arcsec"] >= 2.5)], snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
    }

    # Exact hypothesis tests
    pl_all = subsets["planets_lt23_all"]
    bd_all = subsets["brown_dwarfs_23_80_all"]
    _, p_fisher_all = fisher_exact(
        [
            [pl_all["k_prograde"], pl_all["n_chirality"] - pl_all["k_prograde"]],
            [bd_all["k_prograde"], bd_all["n_chirality"] - bd_all["k_prograde"]],
        ]
    )
    pl_u = subsets["planets_lt23_unblended"]
    bd_u = subsets["brown_dwarfs_23_80_unblended"]
    _, p_fisher_unblended = fisher_exact(
        [
            [pl_u["k_prograde"], pl_u["n_chirality"] - pl_u["k_prograde"]],
            [bd_u["k_prograde"], bd_u["n_chirality"] - bd_u["k_prograde"]],
        ]
    )

    pa_lt700 = bw[
        m_lt23
        & (bw["sep_au"] < 700.0)
        & (bw["pos_ascending_node_error"] < 25.0)
        & (np.sin(np.deg2rad(bw["inclination"])) > 0.4)
    ]["dpa_90"].values
    pa_ge700 = bw[
        m_lt23
        & (bw["sep_au"] >= 700.0)
        & (bw["pos_ascending_node_error"] < 25.0)
        & (np.sin(np.deg2rad(bw["inclination"])) > 0.4)
    ]["dpa_90"].values
    _, p_mwu_dpa_700 = mannwhitneyu(pa_lt700, pa_ge700, alternative="two-sided")

    # 10,000-trial permutation shuffle on <23 MJup planets
    pl_chir = bw[
        m_lt23
        & (bw["lz_orb_snr"] >= 3.0)
        & (np.abs(bw["inclination"] - 90.0) > 2.0 * bw["inclination_error"])
    ]
    lz_sign = np.sign(pl_chir["lz_orb"].values)
    cos_sign = np.sign(pl_chir["cos_i_in"].values)
    obs_k = int(np.sum((lz_sign * cos_sign) > 0))
    n_perm = 10000
    perm_fracs = np.empty(n_perm, dtype=float)
    for idx in range(n_perm):
        shuf = rng.permutation(cos_sign)
        perm_fracs[idx] = np.mean((lz_sign * shuf) > 0)
    n_ge_obs = int(np.sum(perm_fracs >= (obs_k / len(lz_sign)) - 1e-12))

    # Unbound chance-alignment field-pair null control
    ub_all = summarize_subset(ub)
    ub_dark80 = summarize_subset(ub[ub["p_dark"] >= 0.80])
    ub_lt23 = summarize_subset(ub[(ub["p_dark"] >= 0.80) & (ub["m2_dark"] < 23.0)])
    ub_z = (ub_all["f_plus"] - 0.5) / np.sqrt(0.25 / max(ub_all["n_chirality"], 1))

    # Barycentric vs gaia_source proper motion check
    same_orb_g_agree = float(np.mean(pl_chir["same_orb"].values == pl_chir["same_g"].values))
    med_dpm_pl = float(
        np.nanmedian(np.abs(bw[m_lt23]["orb_pmra"].values - bw[m_lt23]["g_pmra"].values))
    )
    med_dpm_bd = float(
        np.nanmedian(np.abs(bw[m_bd]["orb_pmra"].values - bw[m_bd]["g_pmra"].values))
    )

    stats = {
        "catalog_counts": {
            "rpo_sign_calibration": int(len(rpo)),
            "nss_resolved_pair_bound_triples": int(len(rp)),
            "allsky_substellar_wide_binaries": int(len(bw)),
            "unbound_field_control_pairs": int(len(ub)),
        },
        "rpo_sign_calibration": rpo_stats,
        "allsky_subsets": subsets,
        "planets_lt23_fine_sep_bins": fine_sep,
        "nss_resolved_pair_subsets": rp_subsets,
        "hypothesis_tests": {
            "fisher_planets_lt23_vs_bd_23_80_all": float(p_fisher_all),
            "fisher_planets_lt23_vs_bd_23_80_unblended": float(p_fisher_unblended),
            "mwu_dpa_lt700_vs_ge700_planets_lt23": float(p_mwu_dpa_700),
        },
        "null_controls": {
            "permutation_10k_planets_lt23": {
                "n_trials": n_perm,
                "n_systems": int(len(lz_sign)),
                "obs_k": obs_k,
                "obs_frac": float(obs_k / len(lz_sign)),
                "null_mean": float(np.mean(perm_fracs)),
                "null_std": float(np.std(perm_fracs)),
                "null_max": float(np.max(perm_fracs)),
                "n_ge_obs": n_ge_obs,
            },
            "unbound_field_all": ub_all,
            "unbound_field_pdark80": ub_dark80,
            "unbound_field_planets_lt23": ub_lt23,
            "unbound_field_all_z_from_50pct": float(ub_z),
        },
        "diagnostics": {
            "planets_lt23_barycentric_vs_gaia_source_sign_agreement": same_orb_g_agree,
            "median_abs_orb_minus_g_pmra_masyr_planets_lt23": med_dpm_pl,
            "median_abs_orb_minus_g_pmra_masyr_bd_23_80": med_dpm_bd,
        },
    }
    return stats


def make_figure(
    stats: dict,
    bw: pd.DataFrame,
) -> None:
    """Render 4-panel publication figure figures/rnaas_figure1.{pdf,png}."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    c_navy = "#1b4965"
    c_teal = "#2a9d8f"
    c_sky = "#4ea8de"
    c_orange = "#e76f51"
    c_slate = "#5c677d"
    c_dark = "#222222"

    fig = plt.figure(figsize=(13.0, 9.2))
    gs = GridSpec(2, 2, figure=fig, hspace=0.36, wspace=0.44, left=0.065, right=0.96, top=0.95, bottom=0.07)

    # =========================================================================
    # PANEL (a): Prograde chirality f_+ and implied <psi> across companion mass
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    sub_all = stats["allsky_subsets"]
    sub_rp = stats["nss_resolved_pair_subsets"]

    regimes = [
        ("<13\nCold\nJupiters", sub_all["planets_lt13_all"], sub_all["planets_lt13_unblended"], c_navy),
        ("13–23\nSuper-\nJupiters", sub_all["superjupiters_13_23_all"], sub_all["superjupiters_13_23_unblended"], c_teal),
        ("23–80\nBrown\nDwarfs", sub_all["brown_dwarfs_23_80_all"], sub_all["brown_dwarfs_23_80_unblended"], c_orange),
        ("80–140\nVLM\nStars", sub_all["vlm_stars_80_140_all"], sub_all["vlm_stars_80_140_unblended"], c_slate),
        (">140\nStellar\nTriples", sub_rp["rp_stars_gt140_all"], sub_rp["rp_stars_gt140_unblended"], c_dark),
    ]
    xs = np.arange(len(regimes), dtype=float)

    ax_a.axhline(50.0, color="#777777", ls="--", lw=1.0, zorder=1)
    ax_a.axvspan(1.42, 1.58, color="#d9d9d9", alpha=0.55, zorder=0)
    ax_a.axvline(1.5, color="#888888", ls=":", lw=1.1, zorder=1)

    for idx, (_, st_a, st_u, col) in enumerate(regimes):
        fa = 100.0 * st_a["f_plus"]
        lo_a = fa - 100.0 * st_a["f_plus_ci68"][0]
        hi_a = 100.0 * st_a["f_plus_ci68"][1] - fa
        ax_a.errorbar(
            xs[idx] - 0.12,
            fa,
            yerr=[[lo_a], [hi_a]],
            fmt="o",
            color=col,
            ms=6.5,
            lw=1.6,
            capsize=3.0,
            zorder=4,
            label="All bound" if idx == 0 else None,
        )

        fu = 100.0 * st_u["f_plus"]
        lo_u = fu - 100.0 * st_u["f_plus_ci68"][0]
        hi_u = 100.0 * st_u["f_plus_ci68"][1] - fu
        ax_a.errorbar(
            xs[idx] + 0.12,
            fu,
            yerr=[[lo_u], [hi_u]],
            fmt="s",
            mfc="white",
            mec=col,
            ecolor=col,
            mew=1.4,
            ms=6.0,
            lw=1.3,
            capsize=3.0,
            zorder=4,
            label="Unblended (>2.5\", RUWE<1.4)" if idx == 0 else None,
        )

        top_y = max(fa + hi_a, fu + hi_u)
        ax_a.text(
            xs[idx],
            top_y + 1.8,
            f"{st_a['k_prograde']}/{st_a['n_chirality']}",
            ha="center",
            va="bottom",
            fontsize=7.8,
            color=col,
            fontweight="bold",
        )

    p_fisher_all = stats["hypothesis_tests"]["fisher_planets_lt23_vs_bd_23_80_all"]
    ax_a.text(
        1.58,
        89.0,
        f"$23\\,M_{{\\mathrm{{Jup}}}}$ transition\n(Fisher {fmt_p(p_fisher_all)})",
        ha="left",
        va="top",
        fontsize=7.9,
        color="#333333",
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#cccccc", alpha=0.94),
    )
    ax_a.text(4.38, 50.8, "Isotropic (50%)", ha="right", va="bottom", fontsize=7.6, color="#666666")

    ax_a.set_xticks(xs)
    ax_a.set_xticklabels([r[0] for r in regimes])
    ax_a.set_xlim(-0.55, 4.55)
    ax_a.set_ylim(38.0, 93.0)
    ax_a.set_xlabel("Inner Companion Mass Regime ($M_{\\mathrm{Jup}}$)")
    ax_a.set_ylabel("3D Prograde Co-Revolution $f_+$ (%)")
    ax_a.set_title("(a) 3D Chirality Across the Planet / Brown-Dwarf Boundary", fontweight="bold", loc="left")
    ax_a.legend(loc="lower right", frameon=True, framealpha=0.94, edgecolor="#cccccc")

    # Twin right y-axis for implied mean 3D mutual inclination <psi> = 180*(1 - f_+)
    ax_a_r = ax_a.twinx()
    ax_a_r.set_ylim(180.0 * (1.0 - 0.38), 180.0 * (1.0 - 0.93))
    ax_a_r.set_ylabel("Implied Mean 3D Inclination $\\langle\\psi\\rangle$ (deg)")
    ax_a_r.set_yticks([100, 90, 70, 50, 30, 20])

    # =========================================================================
    # PANEL (b): Resolving the 700 AU Alignment Paradox (2-row subgrid)
    # =========================================================================
    gs_b = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], hspace=0.14, height_ratios=[1.05, 1.0])
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[1, 0], sharex=ax_b1)

    fine = stats["planets_lt23_fine_sep_bins"]
    st_lt700 = sub_all["planets_lt23_sep_lt700"]
    st_ge700 = sub_all["planets_lt23_sep_ge700"]

    # Top sub-axis: f_+ vs separation s
    ax_b1.axhline(50.0, color="#777777", ls="--", lw=1.0, zorder=1)
    ax_b1.axvline(700.0, color=c_orange, ls="--", lw=1.2, zorder=2)

    # Shaded regime bands for <700 AU and >=700 AU
    for x0, x1, st_reg, col, lbl_y in [
        (35.0, 680.0, st_lt700, c_navy, 102.5),
        (720.0, 20000.0, st_ge700, c_teal, 102.5),
    ]:
        f_val = 100.0 * st_reg["f_plus"]
        lo_v = 100.0 * st_reg["f_plus_ci68"][0]
        hi_v = 100.0 * st_reg["f_plus_ci68"][1]
        ax_b1.fill_between([x0, x1], lo_v, hi_v, color=col, alpha=0.16, zorder=1)
        ax_b1.hlines(f_val, x0, x1, color=col, lw=2.0, zorder=3)
        x_mid = np.sqrt(x0 * x1)
        ax_b1.text(
            x_mid,
            lbl_y,
            f"{f_val:.1f}% ({st_reg['k_prograde']}/{st_reg['n_chirality']}, {fmt_p(st_reg['p_binom'])})",
            ha="center",
            va="top",
            fontsize=7.6,
            color=col,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85),
        )

    for bname, col in [
        ("sep_lt300", c_navy),
        ("sep_300_700", c_navy),
        ("sep_700_2500", c_teal),
        ("sep_2500_20000", c_teal),
    ]:
        st = fine[bname]
        fv = 100.0 * st["f_plus"]
        lo = fv - 100.0 * st["f_plus_ci68"][0]
        hi = 100.0 * st["f_plus_ci68"][1] - fv
        ax_b1.errorbar(
            st["median_sep_au"],
            fv,
            yerr=[[lo], [hi]],
            fmt="o",
            color=col,
            mec="white",
            mew=0.7,
            ms=6.0,
            lw=1.3,
            capsize=2.5,
            zorder=5,
        )

    ax_b1.set_xscale("log")
    ax_b1.set_xlim(30.0, 24000.0)
    ax_b1.set_ylim(37.0, 106.0)
    ax_b1.set_yticks([40, 50, 60, 70, 80, 90, 100])
    ax_b1.set_ylabel("$f_+$ (%)")
    ax_b1.set_title("(b) Cold Planets ($<23\\,M_{\\mathrm{Jup}}$): Chirality Persists Beyond 700 AU", fontweight="bold", loc="left")
    plt.setp(ax_b1.get_xticklabels(), visible=False)
    ax_b1.text(35.0, 40.5, "3D co-revolution stays >71% out to 20,000 AU", fontsize=7.6, color="#333333")

    # Bottom sub-axis: median |dPA| vs separation s
    ax_b2.axhline(45.0, color="#777777", ls="--", lw=1.0, zorder=1)
    ax_b2.axvline(700.0, color=c_orange, ls="--", lw=1.2, zorder=2)

    for x0, x1, st_reg, col, x_txt, y_txt, ha_txt in [
        (35.0, 680.0, st_lt700, c_navy, 38.0, 59.0, "left"),
        (720.0, 20000.0, st_ge700, c_teal, 3800.0, 59.0, "center"),
    ]:
        mv = st_reg["median_dpa_deg"]
        lo_m, hi_m = st_reg["median_dpa_ci68"]
        ax_b2.fill_between([x0, x1], lo_m, hi_m, color=col, alpha=0.16, zorder=1)
        ax_b2.hlines(mv, x0, x1, color=col, lw=2.0, zorder=3)
        ax_b2.text(
            x_txt,
            y_txt,
            f"med = {mv:.1f}° (KS {fmt_p(st_reg['p_ks_dpa'])})",
            ha=ha_txt,
            va="center",
            fontsize=7.6,
            color=col,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85),
        )

    for bname, col in [
        ("sep_lt300", c_navy),
        ("sep_300_700", c_navy),
        ("sep_700_2500", c_teal),
        ("sep_2500_20000", c_teal),
    ]:
        st = fine[bname]
        mv = st["median_dpa_deg"]
        lo = mv - st["median_dpa_ci68"][0]
        hi = st["median_dpa_ci68"][1] - mv
        ax_b2.errorbar(
            st["median_sep_au"],
            mv,
            yerr=[[lo], [hi]],
            fmt="D",
            color=col,
            mec="white",
            mew=0.7,
            ms=5.5,
            lw=1.3,
            capsize=2.5,
            zorder=5,
        )

    ax_b2.text(780.0, 12.0, "700 AU", color=c_orange, fontsize=8.0, fontweight="bold")
    ax_b2.set_ylim(5.0, 66.0)
    ax_b2.set_ylabel("Med. $|\\Delta\\mathrm{PA}|$ (°)")
    ax_b2.set_xlabel("Projected Wide-Binary Separation $s$ (AU)")

    # =========================================================================
    # PANEL (c): Empirical CDF of sky-plane ascending-node offset |dPA|
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    pa_cut = (bw["pos_ascending_node_error"] < 25.0) & (np.sin(np.deg2rad(bw["inclination"])) > 0.4)
    dark80 = bw["p_dark"] >= 0.80
    gold = bw["gold_sample"] == True  # noqa: E712

    cdf_groups = [
        (
            bw[dark80 & (bw["m2_dark"] < 23.0) & (bw["sep_au"] < 700.0) & pa_cut]["dpa_90"].values,
            f"Planets <23 $M_{{\\rm Jup}}$, $s<700$ AU (med {sub_all['planets_lt23_sep_lt700']['median_dpa_deg']:.1f}°, KS {fmt_p(sub_all['planets_lt23_sep_lt700']['p_ks_dpa'])})",
            c_navy,
            "-",
            2.2,
        ),
        (
            bw[gold & (bw["m2_dark"] < 23.0) & pa_cut]["dpa_90"].values,
            f"Planets <23 $M_{{\\rm Jup}}$, DPAC gold (med {sub_all['planets_lt23_gold']['median_dpa_deg']:.1f}°, KS {fmt_p(sub_all['planets_lt23_gold']['p_ks_dpa'])})",
            c_sky,
            "-",
            1.7,
        ),
        (
            bw[dark80 & (bw["m2_dark"] < 23.0) & (bw["sep_au"] >= 700.0) & pa_cut]["dpa_90"].values,
            f"Planets <23 $M_{{\\rm Jup}}$, $s\\geq 700$ AU (med {sub_all['planets_lt23_sep_ge700']['median_dpa_deg']:.1f}°, KS {fmt_p(sub_all['planets_lt23_sep_ge700']['p_ks_dpa'])})",
            c_teal,
            "--",
            1.9,
        ),
        (
            bw[dark80 & (bw["m2_dark"] >= 23.0) & (bw["m2_dark"] <= 80.0) & pa_cut]["dpa_90"].values,
            f"Brown Dwarfs 23–80 $M_{{\\rm Jup}}$ (med {sub_all['brown_dwarfs_23_80_all']['median_dpa_deg']:.1f}°, KS {fmt_p(sub_all['brown_dwarfs_23_80_all']['p_ks_dpa'])})",
            c_orange,
            "-.",
            1.7,
        ),
    ]

    ax_c.plot([0.0, 90.0], [0.0, 1.0], color="#777777", ls=":", lw=1.2, label="Isotropic uniform (med 45.0°)")
    for vals, lbl, col, ls, lw in cdf_groups:
        svals = np.sort(vals)
        y = np.arange(1, len(svals) + 1) / len(svals)
        ax_c.step(
            np.concatenate([[0.0], svals, [90.0]]),
            np.concatenate([[0.0], y, [1.0]]),
            where="post",
            color=col,
            ls=ls,
            lw=lw,
            label=lbl,
        )

    ax_c.set_xlim(0.0, 90.0)
    ax_c.set_ylim(0.0, 1.03)
    ax_c.set_xlabel("Sky-Plane Nodal Offset $|\\Delta\\mathrm{PA}| = |\\theta_{\\mathrm{bin}} - \\Omega_{\\mathrm{in}}|$ (deg)")
    ax_c.set_ylabel("Cumulative Fraction")
    ax_c.set_title("(c) Sky-Plane Nodal Alignment Only Inside 700 AU", fontweight="bold", loc="left")
    ax_c.legend(loc="lower right", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.4)

    # =========================================================================
    # PANEL (d): Ground-truth calibration & empirical null controls
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])

    rpo_st = stats["rpo_sign_calibration"]
    ub_st = stats["null_controls"]["unbound_field_all"]
    perm_st = stats["null_controls"]["permutation_10k_planets_lt23"]

    rows = [
        (
            "Keplerian visual orbits\n(resolved_pair_orbit)",
            100.0 * rpo_st["f_agree"],
            100.0 * rpo_st["f_agree_ci68"][0],
            100.0 * rpo_st["f_agree_ci68"][1],
            f"{100.0 * rpo_st['f_agree']:.1f}% ({rpo_st['k_agree']}/{rpo_st['n_valid_incl']})",
            c_dark,
        ),
        (
            "Planets $<23\\,M_{\\mathrm{Jup}}$\n(>2.5\", RUWE < 1.4)",
            100.0 * sub_all["planets_lt23_unblended"]["f_plus"],
            100.0 * sub_all["planets_lt23_unblended"]["f_plus_ci68"][0],
            100.0 * sub_all["planets_lt23_unblended"]["f_plus_ci68"][1],
            f"{100.0 * sub_all['planets_lt23_unblended']['f_plus']:.1f}% ({sub_all['planets_lt23_unblended']['k_prograde']}/{sub_all['planets_lt23_unblended']['n_chirality']})",
            c_navy,
        ),
        (
            "Planets $<23\\,M_{\\mathrm{Jup}}$\n(all bound $\\leq 20$ kAU)",
            100.0 * sub_all["planets_lt23_all"]["f_plus"],
            100.0 * sub_all["planets_lt23_all"]["f_plus_ci68"][0],
            100.0 * sub_all["planets_lt23_all"]["f_plus_ci68"][1],
            f"{100.0 * sub_all['planets_lt23_all']['f_plus']:.1f}% ({sub_all['planets_lt23_all']['k_prograde']}/{sub_all['planets_lt23_all']['n_chirality']})",
            c_teal,
        ),
        (
            "VLM Stars 80–140 $M_{\\mathrm{Jup}}$\n(all bound)",
            100.0 * sub_all["vlm_stars_80_140_all"]["f_plus"],
            100.0 * sub_all["vlm_stars_80_140_all"]["f_plus_ci68"][0],
            100.0 * sub_all["vlm_stars_80_140_all"]["f_plus_ci68"][1],
            f"{100.0 * sub_all['vlm_stars_80_140_all']['f_plus']:.1f}% ({sub_all['vlm_stars_80_140_all']['k_prograde']}/{sub_all['vlm_stars_80_140_all']['n_chirality']})",
            c_slate,
        ),
        (
            "Brown Dwarfs 23–80 $M_{\\mathrm{Jup}}$\n(all bound)",
            100.0 * sub_all["brown_dwarfs_23_80_all"]["f_plus"],
            100.0 * sub_all["brown_dwarfs_23_80_all"]["f_plus_ci68"][0],
            100.0 * sub_all["brown_dwarfs_23_80_all"]["f_plus_ci68"][1],
            f"{100.0 * sub_all['brown_dwarfs_23_80_all']['f_plus']:.1f}% ({sub_all['brown_dwarfs_23_80_all']['k_prograde']}/{sub_all['brown_dwarfs_23_80_all']['n_chirality']})",
            c_orange,
        ),
        (
            "Unbound field-pair null\n(same 240\" cones)",
            100.0 * ub_st["f_plus"],
            100.0 * ub_st["f_plus_ci68"][0],
            100.0 * ub_st["f_plus_ci68"][1],
            f"{100.0 * ub_st['f_plus']:.1f}% ({ub_st['k_prograde']}/{ub_st['n_chirality']})",
            "#7f8c8d",
        ),
        (
            "10,000-shuffle null\n(host–companion)",
            100.0 * perm_st["null_mean"],
            100.0 * (perm_st["null_mean"] - perm_st["null_std"]),
            100.0 * (perm_st["null_mean"] + perm_st["null_std"]),
            f"{100.0 * perm_st['null_mean']:.1f}% ± {100.0 * perm_st['null_std']:.1f}% ({perm_st['n_ge_obs']}/10k)",
            "#95a5a6",
        ),
    ]

    ys = np.arange(len(rows))[::-1]
    ax_d.axvline(50.0, color="#777777", ls="--", lw=1.0, zorder=1)
    ax_d.axvspan(
        100.0 * (perm_st["null_mean"] - perm_st["null_std"]),
        100.0 * (perm_st["null_mean"] + perm_st["null_std"]),
        color="#e0e0e0",
        alpha=0.45,
        zorder=0,
    )

    for y, (_, val, lo, hi, txt, col) in zip(ys, rows):
        ax_d.errorbar(
            val,
            y,
            xerr=[[val - lo], [hi - val]],
            fmt="o",
            color=col,
            ms=6.5,
            lw=1.8,
            capsize=3.0,
            zorder=4,
        )
        # Put label cleanly to the right unless near 100%, where it goes left
        if val > 90.0:
            ax_d.text(lo - 2.0, y, txt, ha="right", va="center", fontsize=7.8, color=col, fontweight="bold")
        else:
            ax_d.text(hi + 1.8, y, txt, ha="left", va="center", fontsize=7.8, color=col, fontweight="bold")

    ax_d.set_yticks(ys)
    ax_d.set_yticklabels([r[0] for r in rows], fontsize=8.0)
    ax_d.set_xlim(38.0, 106.0)
    ax_d.set_ylim(-0.7, len(rows) - 0.3)
    ax_d.set_xlabel("Sign Agreement / 3D Prograde Co-Revolution $f_+$ (%)")
    ax_d.set_title("(d) Ground-Truth Sign Calibration & Null Controls", fontweight="bold", loc="left")

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf", dpi=300)
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=300)
    plt.close(fig)
    print(f"Saved figures to {FIG_DIR / 'rnaas_figure1.pdf'} and .png", flush=True)


def main() -> None:
    rpo = pd.read_csv(DATA_DIR / "rpo_sign_calibration.csv", dtype={"source_id": str, "source_id_secondary": str})
    rp = pd.read_csv(DATA_DIR / "nss_resolved_pair_bound_triples.csv", dtype={"source_id": str, "comp_id": str})
    bw = pd.read_csv(DATA_DIR / "allsky_substellar_wide_binaries.csv", dtype={"source_id": str, "comp_id": str})
    ub = pd.read_csv(DATA_DIR / "unbound_field_control_pairs.csv", dtype={"source_id": str, "comp_id": str})

    stats = compute_all_stats(rpo, rp, bw, ub)
    out_json = DATA_DIR / "chirality_summary_stats.json"
    out_json.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    print(f"Wrote {out_json}", flush=True)

    # Print compact verification summary
    s = stats["allsky_subsets"]
    r = stats["rpo_sign_calibration"]
    rp_s = stats["nss_resolved_pair_subsets"]
    nc = stats["null_controls"]
    ht = stats["hypothesis_tests"]

    print("\n=== VERIFIED SUMMARY ===")
    print(f"RPO sign calibration: {r['k_agree']}/{r['n_valid_incl']} ({100*r['f_agree']:.2f}%)")
    for k in [
        "planets_lt13_all",
        "planets_lt13_unblended",
        "planets_lt13_gold",
        "superjupiters_13_23_all",
        "planets_lt23_all",
        "planets_lt23_unblended",
        "planets_lt23_gold",
        "planets_lt23_sep_lt700",
        "planets_lt23_sep_ge700",
        "planets_lt23_ecc_lt025",
        "planets_lt23_ecc_ge025",
        "brown_dwarfs_23_80_all",
        "brown_dwarfs_23_80_unblended",
        "brown_dwarfs_23_80_gold",
        "vlm_stars_80_140_all",
        "vlm_stars_80_140_unblended",
    ]:
        v = s[k]
        print(
            f"  {k:28s}: N={v['n_total']:4d} | f+={v['k_prograde']:3d}/{v['n_chirality']:3d} "
            f"({100*v['f_plus']:5.1f}%, p={v['p_binom']:.2e}, <psi>={v['psi_mean_deg']:.1f}+/-{v['psi_err_deg']:.1f} deg) | "
            f"med_dPA={v['median_dpa_deg']:4.1f} deg (N={v['n_pa']:3d}, KS p={v['p_ks_dpa']:.2e})"
        )
    for k, v in rp_s.items():
        print(
            f"  {k:28s}: N={v['n_total']:4d} | f+={v['k_prograde']:4d}/{v['n_chirality']:4d} "
            f"({100*v['f_plus']:5.1f}%, p={v['p_binom']:.2e})"
        )
    print(f"Fisher <23 vs 23-80 (all):       p = {ht['fisher_planets_lt23_vs_bd_23_80_all']:.4e}")
    print(f"Fisher <23 vs 23-80 (unblended): p = {ht['fisher_planets_lt23_vs_bd_23_80_unblended']:.4e}")
    print(f"MWU |dPA| <700 vs >=700 AU:      p = {ht['mwu_dpa_lt700_vs_ge700_planets_lt23']:.4e}")
    p10k = nc["permutation_10k_planets_lt23"]
    print(f"10k shuffle null (<23):          {100*p10k['null_mean']:.2f}% +/- {100*p10k['null_std']:.2f}%, >=obs: {p10k['n_ge_obs']}/{p10k['n_trials']}")
    ub_a = nc["unbound_field_all"]
    print(
        f"Unbound field control (all):     {ub_a['k_prograde']}/{ub_a['n_chirality']} "
        f"({100*ub_a['f_plus']:.2f}%, p={ub_a['p_binom']:.3f}, z={nc['unbound_field_all_z_from_50pct']:+.2f})"
    )

    make_figure(stats, bw)


if __name__ == "__main__":
    main()

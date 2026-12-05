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
from scipy.optimize import minimize
from scipy.stats import binomtest, fisher_exact, ks_1samp, mannwhitneyu, norm

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.3,
        "axes.labelsize": 9.3,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "legend.fontsize": 7.6,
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
    """Compute unfiltered, quality-cut chirality, and nodal-alignment statistics."""
    valid = df[df["inclination"].notna() & df[snr_col].notna()]
    n_total = int(len(valid))

    # Unfiltered (no edge-on or L_z S/N cuts): selection-unbiased f_+ and <psi>
    k_unfilt = int(valid[same_col].sum())
    f_unfilt = float(k_unfilt / n_total) if n_total > 0 else float("nan")
    ci_u_lo, ci_u_hi = wilson_ci68(k_unfilt, n_total)
    p_unfilt = float(binomtest(k_unfilt, n_total, 0.5).pvalue) if n_total > 0 else 1.0
    psi_unbiased = float(180.0 * (1.0 - f_unfilt)) if n_total > 0 else float("nan")
    psi_unbiased_err = float(180.0 * 0.5 * (ci_u_hi - ci_u_lo)) if n_total > 0 else float("nan")

    # High-confidence chirality cut (removes ambiguous edge-on / low-S/N signs)
    s_lz = valid[
        (valid[snr_col] >= 3.0)
        & (np.abs(valid["inclination"] - 90.0) > 2.0 * valid["inclination_error"])
    ]
    n_lz = int(len(s_lz))
    k_pro = int(s_lz[same_col].sum())
    frac = float(k_pro / n_lz) if n_lz > 0 else float("nan")
    ci_lo, ci_hi = wilson_ci68(k_pro, n_lz)
    p_binom = float(binomtest(k_pro, n_lz, 0.5).pvalue) if n_lz > 0 else 1.0
    # Note: edge-on cuts preferentially exclude narrow retrograde viewing lunes near
    # cos i = 0, inflating cut f_+ relative to isotropic 1 - <psi>/180; therefore
    # 180*(1 - f_+_cut) is a lower bound on <psi>, whereas psi_unbiased_deg uses
    # the unfiltered sample with isotropic |cos i|.
    psi_lb_deg = float(180.0 * (1.0 - frac)) if n_lz > 0 else float("nan")

    s_pa = valid[
        (valid["pos_ascending_node_error"] < pa_err_max)
        & (np.sin(np.deg2rad(valid["inclination"])) > 0.4)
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
        "k_prograde_unfiltered": k_unfilt,
        "f_plus_unfiltered": f_unfilt,
        "f_plus_unfiltered_ci68": [ci_u_lo, ci_u_hi],
        "p_binom_unfiltered": p_unfilt,
        "psi_unbiased_deg": psi_unbiased,
        "psi_unbiased_err_deg": psi_unbiased_err,
        "k_prograde": k_pro,
        "n_chirality": n_lz,
        "f_plus": frac,
        "f_plus_ci68": [ci_lo, ci_hi],
        "p_binom": p_binom,
        "psi_naive_lower_bound_deg": psi_lb_deg,
        "n_pa": n_pa,
        "median_dpa_deg": med_dpa,
        "iqr_dpa_deg": [q25_dpa, q75_dpa],
        "p_ks_dpa": p_ks,
    }


def bootstrap_median_ci68(
    values: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = 4000,
) -> tuple[float, float]:
    """68% bootstrap confidence interval for a median."""
    if len(values) < 3:
        return (float("nan"), float("nan"))
    idx = rng.integers(0, len(values), size=(n_boot, len(values)))
    meds = np.median(values[idx], axis=1)
    lo, hi = np.percentile(meds, [15.865, 84.135])
    return (float(lo), float(hi))


def fit_logistic_planet_step(df_sub: pd.DataFrame) -> dict:
    """
    Pure-SciPy MLE logistic regression testing whether M2 < 23 MJup predicts
    prograde co-revolution after controlling for host M_G, log10(sep_au),
    |cos i_in|, and log10(period).
    """
    d = df_sub.copy()
    d["M_G"] = d["phot_g_mean_mag"] + 5.0 * np.log10(d["g_plx"] / 100.0)
    d["is_planet"] = (d["m2_dark"] < 23.0).astype(float)
    d["log10_sep_au"] = np.log10(d["sep_au"])
    d["abs_cos_i"] = np.abs(d["cos_i_in"])
    d["log10_period"] = np.log10(d["period"])
    cols = ["is_planet", "M_G", "log10_sep_au", "abs_cos_i", "log10_period"]
    d = d.dropna(subset=cols + ["same_orb"])

    X = np.column_stack([np.ones(len(d)), d[cols].values])
    y = d["same_orb"].astype(float).values

    def nll(beta: np.ndarray) -> float:
        z = np.clip(X @ beta, -30.0, 30.0)
        return float(np.sum(np.logaddexp(0.0, z) - y * z))

    def grad(beta: np.ndarray) -> np.ndarray:
        z = np.clip(X @ beta, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        return X.T @ (p - y)

    res = minimize(nll, np.zeros(X.shape[1]), jac=grad, method="BFGS")
    b = res.x
    p = 1.0 / (1.0 + np.exp(-np.clip(X @ b, -30.0, 30.0)))
    w = p * (1.0 - p)
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    se = np.sqrt(np.diag(cov))
    zvals = b / se
    pvals = 2.0 * (1.0 - norm.cdf(np.abs(zvals)))

    names = ["intercept"] + cols
    return {
        "n_systems": int(len(d)),
        "converged": bool(res.success),
        "coefficients": {
            name: {
                "beta": float(b[i]),
                "se": float(se[i]),
                "z": float(zvals[i]),
                "p": float(pvals[i]),
            }
            for i, name in enumerate(names)
        },
    }


def forward_mc_psi_calibration(
    pl_df: pd.DataFrame,
    rng: np.random.Generator,
    n_mc: int = 250000,
) -> dict:
    """
    Forward Monte Carlo model mapping true 3D mutual inclination <psi> through
    the empirical inclination uncertainty distribution and edge-on / L_z S/N
    selection cuts (|i - 90 deg| > 2 sigma_i and |L_z|/sigma_Lz >= 3).
    """
    obs_f_cut = float(
        pl_df[
            (pl_df["lz_orb_snr"] >= 3.0)
            & (np.abs(pl_df["inclination"] - 90.0) > 2.0 * pl_df["inclination_error"])
        ]["same_orb"].mean()
    )
    obs_f_unfilt = float(pl_df["same_orb"].mean())
    emp_sig_i = pl_df["inclination_error"].values
    emp_lz_pass = float(np.mean(pl_df["lz_orb_snr"].values >= 3.0))
    snr_face = 3.0 / max(1.0 - emp_lz_pass, 0.02)

    u1 = rng.uniform(-1.0, 1.0, n_mc)
    s1 = np.sqrt(1.0 - u1 * u1)
    i1_deg = np.rad2deg(np.arccos(u1))
    sig_i = rng.choice(emp_sig_i, size=n_mc)
    i1_obs = i1_deg + rng.normal(0.0, sig_i)
    cos_i1_obs = np.cos(np.deg2rad(i1_obs))
    alpha = rng.uniform(0.0, 2.0 * np.pi, n_mc)
    eps_lz = rng.normal(0.0, 1.0, n_mc)
    rayleigh_unit = rng.rayleigh(1.0 / np.sqrt(np.pi / 2.0), n_mc)

    grid = np.arange(35.0, 81.0, 1.0)
    fixed_cut = []
    rayleigh_cut = []
    rayleigh_unfilt = []
    for psi_target in grid:
        # Fixed mutual inclination psi_target
        psi_f = np.deg2rad(psi_target)
        u2_f = u1 * np.cos(psi_f) + s1 * np.sin(psi_f) * np.cos(alpha)
        lz_f = snr_face * u2_f + eps_lz
        m_f = (np.abs(i1_obs - 90.0) > 2.0 * sig_i) & (np.abs(lz_f) >= 3.0)
        fixed_cut.append(float(np.mean((cos_i1_obs[m_f] * lz_f[m_f]) > 0)))

        # Rayleigh-distributed mutual inclination with mean ~ psi_target
        psi_r = np.deg2rad(np.clip(psi_target * rayleigh_unit, 0.0, 180.0))
        u2_r = u1 * np.cos(psi_r) + s1 * np.sin(psi_r) * np.cos(alpha)
        lz_r = snr_face * u2_r + eps_lz
        m_r = (np.abs(i1_obs - 90.0) > 2.0 * sig_i) & (np.abs(lz_r) >= 3.0)
        rayleigh_cut.append(float(np.mean((cos_i1_obs[m_r] * lz_r[m_r]) > 0)))
        rayleigh_unfilt.append(float(np.mean((cos_i1_obs * lz_r) > 0)))

    # Interpolate <psi> matching observed cut f_+ (curves decrease monotonically with psi)
    psi_fixed_match = float(np.interp(obs_f_cut, fixed_cut[::-1], grid[::-1]))
    psi_rayleigh_match = float(np.interp(obs_f_cut, rayleigh_cut[::-1], grid[::-1]))
    f_unfilt_at_rayleigh = float(np.interp(psi_rayleigh_match, grid, rayleigh_unfilt))

    return {
        "obs_f_plus_unfiltered": obs_f_unfilt,
        "obs_f_plus_cut": obs_f_cut,
        "psi_unbiased_from_unfiltered_deg": float(180.0 * (1.0 - obs_f_unfilt)),
        "psi_mc_rayleigh_matching_cut_deg": psi_rayleigh_match,
        "psi_mc_fixed_matching_cut_deg": psi_fixed_match,
        "predicted_unfiltered_f_plus_at_rayleigh_psi": f_unfilt_at_rayleigh,
    }


def fmt_p(p: float) -> str:
    if p < 1e-4:
        exp = int(np.floor(np.log10(p)))
        mant = p / (10.0**exp)
        return f"p = {mant:.1f}e{exp}"
    if p < 0.01:
        return f"p = {p:.4f}"
    if p < 0.05:
        return f"p = {p:.3f}"
    return f"p = {p:.2f}"


def compute_all_stats(
    rpo: pd.DataFrame,
    rp: pd.DataFrame,
    bw: pd.DataFrame,
    ub: pd.DataFrame,
) -> dict:
    """Compute full statistical verification table."""
    rng = np.random.default_rng(20261205)

    # 1. Ground-truth sign calibration (excluding both i ~ 90 deg and i ~ 270 deg)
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
    bw = bw.copy()
    bw["M_G"] = bw["phot_g_mean_mag"] + 5.0 * np.log10(bw["g_plx"] / 100.0)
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
        "planets_lt23_unblended_sep_lt700": summarize_subset(bw[m_lt23 & unblended & (bw["sep_au"] < 700.0)]),
        "planets_lt23_unblended_sep_ge700": summarize_subset(bw[m_lt23 & unblended & (bw["sep_au"] >= 700.0)]),
        "planets_lt23_sep_ge700_strict_bound": summarize_subset(
            bw[m_lt23 & (bw["sep_au"] >= 700.0) & (bw["dv_tan_kms"] < 0.50 * bw["v_esc_kms"])]
        ),
        "planets_lt23_ecc_lt025": summarize_subset(bw[m_lt23 & (bw["eccentricity"] < 0.25)]),
        "planets_lt23_ecc_ge025": summarize_subset(bw[m_lt23 & (bw["eccentricity"] >= 0.25)]),
        "planets_lt23_mg_ge6p5": summarize_subset(bw[m_lt23 & (bw["M_G"] >= 6.5)]),
        "planets_lt23_mg_lt6p5": summarize_subset(bw[m_lt23 & (bw["M_G"] < 6.5)]),
        "brown_dwarfs_23_80_all": summarize_subset(bw[m_bd]),
        "brown_dwarfs_23_80_unblended": summarize_subset(bw[m_bd & unblended]),
        "brown_dwarfs_23_80_gold": summarize_subset(bw[gold & (bw["m2_dark"] >= 23.0) & (bw["m2_dark"] <= 80.0)]),
        "vlm_stars_80_140_all": summarize_subset(bw[m_vlm]),
        "vlm_stars_80_140_unblended": summarize_subset(bw[m_vlm & unblended]),
    }

    # Neutral ~0.4-dex log-spaced separation bins for <23 MJup planets (plotted in Panel b)
    sep_bins = [
        ("sep_lt300", 0.0, 300.0),
        ("sep_300_700", 300.0, 700.0),
        ("sep_700_2000", 700.0, 2000.0),
        ("sep_2000_6000", 2000.0, 6000.0),
        ("sep_6000_20000", 6000.0, 20001.0),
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

    # Additional diagnostic wide sub-bins beyond 700 AU for transparency
    wide_subbins = {}
    for name, lo, hi in [
        ("sep_700_1500", 700.0, 1500.0),
        ("sep_1500_7000", 1500.0, 7000.0),
        ("sep_7000_20000", 7000.0, 20001.0),
        ("sep_2500_20000", 2500.0, 20001.0),
    ]:
        sub = bw[m_lt23 & (bw["sep_au"] >= lo) & (bw["sep_au"] < hi)]
        wide_subbins[name] = summarize_subset(sub)

    # Bootstrap 68% CI on the two main <700 vs >=700 AU regimes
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

    # nss_resolved_pair hierarchical triples (exact on-sky separation <= 4.002")
    rp_subsets = {
        "rp_all_strict_bound": summarize_subset(rp, snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
        "rp_sep_lt2p5": summarize_subset(rp[rp["sep_arcsec"] < 2.5], snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
        "rp_sep_ge2p5": summarize_subset(rp[rp["sep_arcsec"] >= 2.5], snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
        "rp_stars_gt140_all": summarize_subset(rp[rp["m2_dark"] > 140.0], snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
        "rp_stars_gt140_unblended": summarize_subset(rp[(rp["m2_dark"] > 140.0) & (rp["sep_arcsec"] >= 2.5)], snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0),
    }

    # Exact hypothesis tests across the 23 MJup boundary
    pl_all = subsets["planets_lt23_all"]
    bd_all = subsets["brown_dwarfs_23_80_all"]
    _, p_fisher_all = fisher_exact(
        [
            [pl_all["k_prograde"], pl_all["n_chirality"] - pl_all["k_prograde"]],
            [bd_all["k_prograde"], bd_all["n_chirality"] - bd_all["k_prograde"]],
        ]
    )
    _, p_fisher_unfiltered = fisher_exact(
        [
            [pl_all["k_prograde_unfiltered"], pl_all["n_total"] - pl_all["k_prograde_unfiltered"]],
            [bd_all["k_prograde_unfiltered"], bd_all["n_total"] - bd_all["k_prograde_unfiltered"]],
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

    # Matched fixed-inclination cuts (no sigma_i cut, eliminating differential sigma_i selection)
    def matched_cut_test(incl_mask: pd.Series, snr_min: float) -> dict:
        p_s = bw[m_lt23 & incl_mask & (bw["lz_orb_snr"] >= snr_min)]
        b_s = bw[m_bd & incl_mask & (bw["lz_orb_snr"] >= snr_min)]
        kp, np_ = int(p_s["same_orb"].sum()), int(len(p_s))
        kb, nb_ = int(b_s["same_orb"].sum()), int(len(b_s))
        _, pf = fisher_exact([[kp, np_ - kp], [kb, nb_ - kb]])
        return {
            "planets_k": kp,
            "planets_n": np_,
            "planets_f_plus": float(kp / max(np_, 1)),
            "planets_p_binom": float(binomtest(kp, np_, 0.5).pvalue),
            "bd_k": kb,
            "bd_n": nb_,
            "bd_f_plus": float(kb / max(nb_, 1)),
            "fisher_p": float(pf),
        }

    matched_i20 = matched_cut_test(np.abs(bw["inclination"] - 90.0) > 20.0, 3.0)
    matched_cos03_snr5 = matched_cut_test(np.abs(bw["cos_i_in"]) >= 0.3, 5.0)

    # Multivariable logistic regression controlling for M_G, sep_au, |cos i|, period
    pl_bd_all = bw[m_lt23 | m_bd]
    pl_bd_cut = pl_bd_all[
        (pl_bd_all["lz_orb_snr"] >= 3.0)
        & (np.abs(pl_bd_all["inclination"] - 90.0) > 2.0 * pl_bd_all["inclination_error"])
    ]
    logit_cut = fit_logistic_planet_step(pl_bd_cut)
    logit_unfilt = fit_logistic_planet_step(pl_bd_all)

    # Exploratory host luminosity split (cool K/M M_G >= 6.5 vs solar-type M_G < 6.5)
    mg_hi = subsets["planets_lt23_mg_ge6p5"]
    mg_lo = subsets["planets_lt23_mg_lt6p5"]
    _, p_fisher_mg_cut = fisher_exact(
        [
            [mg_hi["k_prograde"], mg_hi["n_chirality"] - mg_hi["k_prograde"]],
            [mg_lo["k_prograde"], mg_lo["n_chirality"] - mg_lo["k_prograde"]],
        ]
    )
    _, p_fisher_mg_unfilt = fisher_exact(
        [
            [mg_hi["k_prograde_unfiltered"], mg_hi["n_total"] - mg_hi["k_prograde_unfiltered"]],
            [mg_lo["k_prograde_unfiltered"], mg_lo["n_total"] - mg_lo["k_prograde_unfiltered"]],
        ]
    )

    # Sky-plane nodal offset |dPA| shift across 700 AU
    pa_cut = (bw["pos_ascending_node_error"] < 25.0) & (np.sin(np.deg2rad(bw["inclination"])) > 0.4)
    pa_lt700 = bw[m_lt23 & (bw["sep_au"] < 700.0) & pa_cut]["dpa_90"].values
    pa_ge700 = bw[m_lt23 & (bw["sep_au"] >= 700.0) & pa_cut]["dpa_90"].values
    _, p_mwu_dpa_700 = mannwhitneyu(pa_lt700, pa_ge700, alternative="two-sided")

    pa_u_lt700 = bw[m_lt23 & unblended & (bw["sep_au"] < 700.0) & pa_cut]["dpa_90"].values
    pa_u_ge700 = bw[m_lt23 & unblended & (bw["sep_au"] >= 700.0) & pa_cut]["dpa_90"].values
    _, p_mwu_dpa_700_u = mannwhitneyu(pa_u_lt700, pa_u_ge700, alternative="two-sided")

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

    # Honest, non-circular diagnostics
    pl_all_df = bw[m_lt23]
    abs_cos_i = np.abs(pl_all_df["cos_i_in"].values)
    ov = bw.merge(rp, on=["source_id", "comp_id"], suffixes=("_bw", "_rp"))
    ov_hi = ov[(ov["lz_orb_snr"] >= 3.0) & (ov["lz_snr"] >= 3.0)]
    mc_psi = forward_mc_psi_calibration(pl_all_df, rng)

    # Exact 3D spherical meridian parallel-transport check across all 787 bound pairs
    ra1, dec1 = np.deg2rad(bw["ra"].values), np.deg2rad(bw["dec"].values)
    ra2, dec2 = np.deg2rad(bw["comp_ra"].values), np.deg2rad(bw["comp_dec"].values)
    e1 = np.column_stack([-np.sin(ra1), np.cos(ra1), np.zeros_like(ra1)])
    n1 = np.column_stack([-np.sin(dec1) * np.cos(ra1), -np.sin(dec1) * np.sin(ra1), np.cos(dec1)])
    e2 = np.column_stack([-np.sin(ra2), np.cos(ra2), np.zeros_like(ra2)])
    n2 = np.column_stack([-np.sin(dec2) * np.cos(ra2), -np.sin(dec2) * np.sin(ra2), np.cos(dec2)])
    r2 = np.column_stack([np.cos(dec2) * np.cos(ra2), np.cos(dec2) * np.sin(ra2), np.sin(dec2)])
    rad2as = 3600.0 * 180.0 / np.pi
    dra_sph = np.sum(r2 * e1, axis=1) * rad2as
    ddec_sph = np.sum(r2 * n1, axis=1) * rad2as
    h_pmra = np.where(bw["orb_pmra"].notna(), bw["orb_pmra"], bw["g_pmra"])
    h_pmdec = np.where(bw["orb_pmdec"].notna(), bw["orb_pmdec"], bw["g_pmdec"])
    v2_3d = bw["comp_pmra"].values[:, None] * e2 + bw["comp_pmdec"].values[:, None] * n2
    lz_sph = ddec_sph * (np.sum(v2_3d * e1, axis=1) - h_pmra) - dra_sph * (np.sum(v2_3d * n1, axis=1) - h_pmdec)
    h_pmrae = np.where(bw["orb_pmra_err"].notna(), bw["orb_pmra_err"], bw["g_pmra_err"])
    h_pmdece = np.where(bw["orb_pmdec_err"].notna(), bw["orb_pmdec_err"], bw["g_pmdec_err"])
    epm_ra = np.hypot(h_pmrae, bw["comp_pmra_err"])
    epm_dec = np.hypot(h_pmdece, bw["comp_pmdec_err"])
    lz_sph_snr = np.abs(lz_sph) / np.maximum(np.hypot(ddec_sph * epm_ra, dra_sph * epm_dec), 1e-9)
    same_sph = (lz_sph * bw["cos_i_in"].values) > 0
    bw_sph = bw.copy()
    bw_sph["same_sph"] = same_sph
    bw_sph["lz_sph_snr"] = lz_sph_snr
    pl_sph_summary = summarize_subset(bw_sph[m_lt23], snr_col="lz_sph_snr", same_col="same_sph")

    # Deduplicated outer pairs in nss_resolved_pair (drops 70 quadruple second entries)
    rp_pair_keys = [tuple(sorted([a, b])) for a, b in zip(rp["source_id"], rp["comp_id"])]
    rp_dedup = rp.loc[~pd.Series(rp_pair_keys, index=rp.index).duplicated()].copy()
    rp_dedup_summary = summarize_subset(rp_dedup, snr_col="lz_snr", same_col="same_sense", pa_err_max=20.0)

    # Wide angular separation (>=10") and completed inner-orbit (P <= 2010 d) robustness
    pl_rho_ge10 = summarize_subset(bw[m_lt23 & (bw["sep_arcsec"] >= 10.0)])
    pl_p_le2010 = summarize_subset(bw[m_lt23 & (bw["period"] <= 2010.0)])

    stats = {
        "catalog_counts": {
            "rpo_sign_calibration": int(len(rpo)),
            "nss_resolved_pair_bound_triples": int(len(rp)),
            "nss_resolved_pair_unique_outer_pairs": int(len(rp_dedup)),
            "allsky_substellar_wide_binaries": int(len(bw)),
            "unbound_field_control_pairs": int(len(ub)),
        },
        "rpo_sign_calibration": rpo_stats,
        "allsky_subsets": subsets,
        "planets_lt23_fine_sep_bins": fine_sep,
        "planets_lt23_wide_subbins": wide_subbins,
        "nss_resolved_pair_subsets": rp_subsets,
        "hypothesis_tests": {
            "fisher_planets_lt23_vs_bd_23_80_all": float(p_fisher_all),
            "fisher_planets_lt23_vs_bd_23_80_unblended": float(p_fisher_unblended),
            "fisher_planets_lt23_vs_bd_23_80_unfiltered": float(p_fisher_unfiltered),
            "matched_cut_i_gt20_lz_ge3": matched_i20,
            "matched_cut_cos_ge03_lz_ge5": matched_cos03_snr5,
            "logit_planets_vs_bd_cut": logit_cut,
            "logit_planets_vs_bd_unfiltered": logit_unfilt,
            "fisher_planets_mg_ge6p5_vs_lt6p5_cut": float(p_fisher_mg_cut),
            "fisher_planets_mg_ge6p5_vs_lt6p5_unfiltered": float(p_fisher_mg_unfilt),
            "mwu_dpa_lt700_vs_ge700_planets_lt23": float(p_mwu_dpa_700),
            "mwu_dpa_lt700_vs_ge700_planets_lt23_unblended": float(p_mwu_dpa_700_u),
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
            "planets_lt23_abs_cos_i_mean": float(np.mean(abs_cos_i)),
            "planets_lt23_abs_cos_i_ks_uniform_p": float(ks_1samp(abs_cos_i, lambda x: x).pvalue),
            "planets_lt23_cut_frac_cos_i_pos": float(np.mean(pl_chir["cos_i_in"].values > 0)),
            "planets_lt23_cut_frac_lz_pos": float(np.mean(pl_chir["lz_orb"].values > 0)),
            "planets_lt23_frac_orb_pm_identical_to_gaia_source": float(
                np.mean(pl_all_df["orb_pmra"].values == pl_all_df["g_pmra"].values)
            ),
            "spherical_transport_total_flips": int(np.sum(same_sph != bw["same_orb"].values)),
            "spherical_transport_planet_flips": int(np.sum(same_sph[m_lt23] != bw.loc[m_lt23, "same_orb"].values)),
            "spherical_transport_planets_lt23": pl_sph_summary,
            "rp_dedup_unique_outer_pairs": rp_dedup_summary,
            "planets_lt23_sep_ge10arcsec": pl_rho_ge10,
            "planets_lt23_period_le2010d": pl_p_le2010,
            "bw_rp_overlap_n_total": int(len(ov)),
            "bw_rp_overlap_max_sep_diff_arcsec": float(
                np.max(np.abs(ov["sep_arcsec_bw"].values - ov["sep_arcsec_rp"].values))
            ),
            "bw_rp_high_snr_overlap_k": int((ov_hi["same_orb"] == ov_hi["same_sense"]).sum()),
            "bw_rp_high_snr_overlap_n": int(len(ov_hi)),
            "bw_rp_high_snr_overlap_frac": float(np.mean(ov_hi["same_orb"] == ov_hi["same_sense"])),
            "forward_mc_psi_planets_lt23": mc_psi,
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

    fig = plt.figure(figsize=(13.2, 9.4))
    gs = GridSpec(
        2,
        2,
        figure=fig,
        hspace=0.36,
        wspace=0.30,
        left=0.065,
        right=0.975,
        top=0.95,
        bottom=0.07,
    )

    # =========================================================================
    # PANEL (a): Prograde chirality f_+ across companion mass (cut, unblended,
    #            and unfiltered/unbiased — no biased twin y-axis!)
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
        # 1. Quality-cut (all bound)
        fa = 100.0 * st_a["f_plus"]
        lo_a = fa - 100.0 * st_a["f_plus_ci68"][0]
        hi_a = 100.0 * st_a["f_plus_ci68"][1] - fa
        ax_a.errorbar(
            xs[idx] - 0.16,
            fa,
            yerr=[[lo_a], [hi_a]],
            fmt="o",
            color=col,
            ms=6.2,
            lw=1.6,
            capsize=2.8,
            zorder=5,
            label="Quality-cut ($L_z$ S/N $\\geq 3$, $|i-90^\\circ|>2\\sigma_i$)" if idx == 0 else None,
        )

        # 2. Unblended (>2.5", RUWE < 1.4) quality-cut
        fu = 100.0 * st_u["f_plus"]
        lo_u = fu - 100.0 * st_u["f_plus_ci68"][0]
        hi_u = 100.0 * st_u["f_plus_ci68"][1] - fu
        ax_a.errorbar(
            xs[idx],
            fu,
            yerr=[[lo_u], [hi_u]],
            fmt="s",
            mfc="white",
            mec=col,
            ecolor=col,
            mew=1.35,
            ms=5.8,
            lw=1.3,
            capsize=2.8,
            zorder=4,
            label="Unblended ($\\rho>2.5''$, RUWE $<1.4$)" if idx == 0 else None,
        )

        # 3. Unfiltered (no edge-on cut; selection-unbiased <psi>)
        f0 = 100.0 * st_a["f_plus_unfiltered"]
        lo_0 = f0 - 100.0 * st_a["f_plus_unfiltered_ci68"][0]
        hi_0 = 100.0 * st_a["f_plus_unfiltered_ci68"][1] - f0
        ax_a.errorbar(
            xs[idx] + 0.16,
            f0,
            yerr=[[lo_0], [hi_0]],
            fmt="^",
            mfc=col,
            mec="white",
            ecolor=col,
            mew=0.6,
            ms=6.2,
            lw=1.15,
            alpha=0.72,
            capsize=2.5,
            zorder=3,
            label="Unfiltered (no edge-on cut; unbiased $\\langle\\psi\\rangle$)" if idx == 0 else None,
        )

        top_y = max(fa + hi_a, fu + hi_u, f0 + hi_0)
        ax_a.text(
            xs[idx],
            top_y + 1.5,
            f"{st_a['k_prograde']}/{st_a['n_chirality']}",
            ha="center",
            va="bottom",
            fontsize=7.6,
            color=col,
            fontweight="bold",
        )

    ht = stats["hypothesis_tests"]
    p_f_cut = ht["fisher_planets_lt23_vs_bd_23_80_all"]
    p_f_unfilt = ht["fisher_planets_lt23_vs_bd_23_80_unfiltered"]
    p_logit = ht["logit_planets_vs_bd_cut"]["coefficients"]["is_planet"]["p"]
    ax_a.text(
        1.60,
        92.5,
        f"$23\\,M_{{\\mathrm{{Jup}}}}$ transition\n"
        f"Fisher {fmt_p(p_f_cut)} (cut), {fmt_p(p_f_unfilt)} (unfilt.)\n"
        f"Logit ctrl. $M_G, s, |\\cos i|, P$: {fmt_p(p_logit)}",
        ha="left",
        va="top",
        fontsize=7.4,
        color="#222222",
        bbox=dict(boxstyle="round,pad=0.30", fc="white", ec="#cccccc", alpha=0.95),
    )
    ax_a.text(4.42, 50.7, "Isotropic (50%)", ha="right", va="bottom", fontsize=7.5, color="#666666")

    ax_a.set_xticks(xs)
    ax_a.set_xticklabels([r[0] for r in regimes])
    ax_a.set_xlim(-0.55, 4.55)
    ax_a.set_ylim(37.0, 95.5)
    ax_a.set_xlabel("Inner Companion Mass Regime ($M_{\\mathrm{Jup}}$)")
    ax_a.set_ylabel("Prograde Sky Co-Revolution $f_+$ (%)")
    ax_a.set_title("(a) Sky-Revolution Chirality Across the Planet / Brown-Dwarf Boundary", fontweight="bold", loc="left")
    ax_a.legend(loc="lower right", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.2)

    # =========================================================================
    # PANEL (b): Resolving the 700 AU Alignment Paradox (2-row subgrid, 5 bins)
    # =========================================================================
    gs_b = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], hspace=0.14, height_ratios=[1.05, 1.0])
    ax_b1 = fig.add_subplot(gs_b[0, 0])
    ax_b2 = fig.add_subplot(gs_b[1, 0], sharex=ax_b1)

    fine = stats["planets_lt23_fine_sep_bins"]
    st_lt700 = sub_all["planets_lt23_sep_lt700"]
    st_ge700 = sub_all["planets_lt23_sep_ge700"]

    ax_b1.axhline(50.0, color="#777777", ls="--", lw=1.0, zorder=1)
    ax_b1.axvline(700.0, color=c_orange, ls="--", lw=1.2, zorder=2)

    for x0, x1, st_reg, col in [
        (35.0, 680.0, st_lt700, c_navy),
        (720.0, 20000.0, st_ge700, c_teal),
    ]:
        f_val = 100.0 * st_reg["f_plus"]
        lo_v = 100.0 * st_reg["f_plus_ci68"][0]
        hi_v = 100.0 * st_reg["f_plus_ci68"][1]
        ax_b1.fill_between([x0, x1], lo_v, hi_v, color=col, alpha=0.15, zorder=1)
        ax_b1.hlines(f_val, x0, x1, color=col, lw=2.0, zorder=3)
        x_mid = np.sqrt(x0 * x1)
        ax_b1.text(
            x_mid,
            106.5,
            f"{f_val:.1f}% ({st_reg['k_prograde']}/{st_reg['n_chirality']}, {fmt_p(st_reg['p_binom'])})",
            ha="center",
            va="top",
            fontsize=7.4,
            color=col,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.88),
        )

    bin_specs = [
        ("sep_lt300", c_navy),
        ("sep_300_700", c_navy),
        ("sep_700_2000", c_teal),
        ("sep_2000_6000", c_teal),
        ("sep_6000_20000", c_teal),
    ]
    for bname, col in bin_specs:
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
            ms=5.8,
            lw=1.3,
            capsize=2.5,
            zorder=5,
        )

    ax_b1.set_xscale("log")
    ax_b1.set_xlim(30.0, 24000.0)
    ax_b1.set_ylim(37.0, 109.5)
    ax_b1.set_yticks([40, 50, 60, 70, 80, 90, 100])
    ax_b1.set_ylabel("$f_+$ (%)")
    ax_b1.set_title("(b) Cold Planets ($<23\\,M_{\\mathrm{Jup}}$): Chirality Persists Beyond 700 AU", fontweight="bold", loc="left")
    plt.setp(ax_b1.get_xticklabels(), visible=False)
    ax_b1.text(800.0, 40.5, "Unfiltered: $f_+ = 66.7\\%$ (62/93, $p = 0.0017$)", fontsize=7.4, color="#333333")

    # Bottom sub-axis: median |dPA| vs separation s
    ax_b2.axhline(45.0, color="#777777", ls="--", lw=1.0, zorder=1)
    ax_b2.axvline(700.0, color=c_orange, ls="--", lw=1.2, zorder=2)

    for x0, x1, st_reg, col, x_txt, y_txt, ha_txt in [
        (35.0, 680.0, st_lt700, c_navy, 38.0, 60.5, "left"),
        (720.0, 20000.0, st_ge700, c_teal, 3800.0, 60.5, "center"),
    ]:
        mv = st_reg["median_dpa_deg"]
        lo_m, hi_m = st_reg["median_dpa_ci68"]
        ax_b2.fill_between([x0, x1], lo_m, hi_m, color=col, alpha=0.15, zorder=1)
        ax_b2.hlines(mv, x0, x1, color=col, lw=2.0, zorder=3)
        ax_b2.text(
            x_txt,
            y_txt,
            f"med = {mv:.1f}° (KS {fmt_p(st_reg['p_ks_dpa'])})",
            ha=ha_txt,
            va="center",
            fontsize=7.4,
            color=col,
            fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.88),
        )

    for bname, col in bin_specs:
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
            ms=5.2,
            lw=1.3,
            capsize=2.5,
            zorder=5,
        )

    ax_b2.text(780.0, 11.5, "700 AU", color=c_orange, fontsize=8.0, fontweight="bold")
    ax_b2.set_ylim(5.0, 67.5)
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
    ax_c.legend(loc="lower right", frameon=True, framealpha=0.95, edgecolor="#cccccc", fontsize=7.2)

    # =========================================================================
    # PANEL (d): Ground-truth calibration, unbiased check & empirical nulls
    # =========================================================================
    ax_d = fig.add_subplot(gs[1, 1])

    rpo_st = stats["rpo_sign_calibration"]
    ub_st = stats["null_controls"]["unbound_field_all"]
    perm_st = stats["null_controls"]["permutation_10k_planets_lt23"]
    pl_st = sub_all["planets_lt23_all"]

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
            "Planets $<23\\,M_{\\mathrm{Jup}}$\n(quality-cut bound)",
            100.0 * pl_st["f_plus"],
            100.0 * pl_st["f_plus_ci68"][0],
            100.0 * pl_st["f_plus_ci68"][1],
            f"{100.0 * pl_st['f_plus']:.1f}% ({pl_st['k_prograde']}/{pl_st['n_chirality']})",
            c_teal,
        ),
        (
            "Planets $<23\\,M_{\\mathrm{Jup}}$\n(unfiltered; $\\langle\\psi\\rangle = 58^\\circ$)",
            100.0 * pl_st["f_plus_unfiltered"],
            100.0 * pl_st["f_plus_unfiltered_ci68"][0],
            100.0 * pl_st["f_plus_unfiltered_ci68"][1],
            f"{100.0 * pl_st['f_plus_unfiltered']:.1f}% ({pl_st['k_prograde_unfiltered']}/{pl_st['n_total']})",
            c_sky,
        ),
        (
            "VLM Stars 80–140 $M_{\\mathrm{Jup}}$\n(quality-cut bound)",
            100.0 * sub_all["vlm_stars_80_140_all"]["f_plus"],
            100.0 * sub_all["vlm_stars_80_140_all"]["f_plus_ci68"][0],
            100.0 * sub_all["vlm_stars_80_140_all"]["f_plus_ci68"][1],
            f"{100.0 * sub_all['vlm_stars_80_140_all']['f_plus']:.1f}% ({sub_all['vlm_stars_80_140_all']['k_prograde']}/{sub_all['vlm_stars_80_140_all']['n_chirality']})",
            c_slate,
        ),
        (
            "Brown Dwarfs 23–80 $M_{\\mathrm{Jup}}$\n(quality-cut bound)",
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
            ms=6.0,
            lw=1.7,
            capsize=2.8,
            zorder=4,
        )
        if val > 90.0:
            ax_d.text(lo - 2.0, y, txt, ha="right", va="center", fontsize=7.6, color=col, fontweight="bold")
        else:
            ax_d.text(hi + 1.8, y, txt, ha="left", va="center", fontsize=7.6, color=col, fontweight="bold")

    ax_d.set_yticks(ys)
    ax_d.set_yticklabels([r[0] for r in rows], fontsize=7.8)
    ax_d.set_xlim(38.0, 106.0)
    ax_d.set_ylim(-0.7, len(rows) - 0.3)
    ax_d.set_xlabel("Sign Agreement / Prograde Co-Revolution $f_+$ (%)")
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

    s = stats["allsky_subsets"]
    r = stats["rpo_sign_calibration"]
    rp_s = stats["nss_resolved_pair_subsets"]
    nc = stats["null_controls"]
    ht = stats["hypothesis_tests"]
    dg = stats["diagnostics"]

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
        "planets_lt23_unblended_sep_lt700",
        "planets_lt23_unblended_sep_ge700",
        "planets_lt23_sep_ge700_strict_bound",
        "planets_lt23_ecc_lt025",
        "planets_lt23_ecc_ge025",
        "planets_lt23_mg_ge6p5",
        "planets_lt23_mg_lt6p5",
        "brown_dwarfs_23_80_all",
        "brown_dwarfs_23_80_unblended",
        "brown_dwarfs_23_80_gold",
        "vlm_stars_80_140_all",
        "vlm_stars_80_140_unblended",
    ]:
        v = s[k]
        print(
            f"  {k:36s}: unfilt={v['k_prograde_unfiltered']:3d}/{v['n_total']:3d} "
            f"({100*v['f_plus_unfiltered']:5.1f}%, <psi>={v['psi_unbiased_deg']:4.1f}+/-{v['psi_unbiased_err_deg']:3.1f}) | "
            f"cut={v['k_prograde']:3d}/{v['n_chirality']:3d} ({100*v['f_plus']:5.1f}%, p={v['p_binom']:.2e}) | "
            f"med_dPA={v['median_dpa_deg']:4.1f} (N={v['n_pa']:3d}, KS p={v['p_ks_dpa']:.2e})"
        )
    for k, v in rp_s.items():
        print(
            f"  {k:36s}: unfilt={v['k_prograde_unfiltered']:4d}/{v['n_total']:4d} ({100*v['f_plus_unfiltered']:5.1f}%) | "
            f"cut={v['k_prograde']:4d}/{v['n_chirality']:4d} ({100*v['f_plus']:5.1f}%, p={v['p_binom']:.2e})"
        )
    print(f"Fisher <23 vs 23-80 (cut / unblended / unfilt): {ht['fisher_planets_lt23_vs_bd_23_80_all']:.4e} / {ht['fisher_planets_lt23_vs_bd_23_80_unblended']:.4e} / {ht['fisher_planets_lt23_vs_bd_23_80_unfiltered']:.4e}")
    m20 = ht["matched_cut_i_gt20_lz_ge3"]
    print(f"Matched |i-90|>20, Lz>=3: Planets {m20['planets_k']}/{m20['planets_n']} ({100*m20['planets_f_plus']:.1f}%) vs BD {m20['bd_k']}/{m20['bd_n']} ({100*m20['bd_f_plus']:.1f}%), Fisher p={m20['fisher_p']:.4f}")
    lc = ht["logit_planets_vs_bd_cut"]["coefficients"]["is_planet"]
    lu = ht["logit_planets_vs_bd_unfiltered"]["coefficients"]["is_planet"]
    print(f"Logit is_planet (cut N={ht['logit_planets_vs_bd_cut']['n_systems']}): beta={lc['beta']:+.3f}+/-{lc['se']:.3f}, z={lc['z']:+.2f}, p={lc['p']:.4f}")
    print(f"Logit is_planet (unfilt N={ht['logit_planets_vs_bd_unfiltered']['n_systems']}): beta={lu['beta']:+.3f}+/-{lu['se']:.3f}, z={lu['z']:+.2f}, p={lu['p']:.4f}")
    mc = dg["forward_mc_psi_planets_lt23"]
    print(f"Forward MC <psi> (<23): unbiased={mc['psi_unbiased_from_unfiltered_deg']:.1f} deg | Rayleigh MC={mc['psi_mc_rayleigh_matching_cut_deg']:.1f} deg | Fixed MC={mc['psi_mc_fixed_matching_cut_deg']:.1f} deg")
    print(f"MWU |dPA| <700 vs >=700 AU (all / unblended): p = {ht['mwu_dpa_lt700_vs_ge700_planets_lt23']:.4f} / {ht['mwu_dpa_lt700_vs_ge700_planets_lt23_unblended']:.4f}")
    p10k = nc["permutation_10k_planets_lt23"]
    print(f"10k shuffle null (<23): {100*p10k['null_mean']:.2f}% +/- {100*p10k['null_std']:.2f}%, >=obs: {p10k['n_ge_obs']}/{p10k['n_trials']}")
    ub_a = nc["unbound_field_all"]
    ub_p = nc["unbound_field_planets_lt23"]
    print(f"Unbound field control (all): {ub_a['k_prograde']}/{ub_a['n_chirality']} ({100*ub_a['f_plus']:.2f}%, p={ub_a['p_binom']:.3f}, z={nc['unbound_field_all_z_from_50pct']:+.2f})")
    print(f"Unbound field control (<23): {ub_p['k_prograde']}/{ub_p['n_chirality']} ({100*ub_p['f_plus']:.2f}%, p={ub_p['p_binom']:.3f})")
    print(f"BW x RP high-SNR overlap: {dg['bw_rp_high_snr_overlap_k']}/{dg['bw_rp_high_snr_overlap_n']} ({100*dg['bw_rp_high_snr_overlap_frac']:.2f}%), max |dsep|={dg['bw_rp_overlap_max_sep_diff_arcsec']:.4f}\"")
    sph = dg["spherical_transport_planets_lt23"]
    rp_dd = dg["rp_dedup_unique_outer_pairs"]
    rho10 = dg["planets_lt23_sep_ge10arcsec"]
    ple = dg["planets_lt23_period_le2010d"]
    print(f"Spherical transport (<23): flips={dg['spherical_transport_planet_flips']}/{sph['n_total']} (all {dg['spherical_transport_total_flips']}/{len(bw)}), unfilt={100*sph['f_plus_unfiltered']:.1f}%, cut={sph['k_prograde']}/{sph['n_chirality']} ({100*sph['f_plus']:.1f}%)")
    print(f"RP unique outer pairs ({rp_dd['n_total']}): cut={rp_dd['k_prograde']}/{rp_dd['n_chirality']} ({100*rp_dd['f_plus']:.1f}%)")
    print(f"Planets <23, P <= 2010 d: unfilt={ple['k_prograde_unfiltered']}/{ple['n_total']} ({100*ple['f_plus_unfiltered']:.1f}%), cut={ple['k_prograde']}/{ple['n_chirality']} ({100*ple['f_plus']:.1f}%)")
    print(f"Planets <23, rho >= 10\": unfilt={rho10['k_prograde_unfiltered']}/{rho10['n_total']} ({100*rho10['f_plus_unfiltered']:.1f}%), cut={rho10['k_prograde']}/{rho10['n_chirality']} ({100*rho10['f_plus']:.1f}%)")

    make_figure(stats, bw)


if __name__ == "__main__":
    main()

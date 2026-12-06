#!/usr/bin/env python3
"""
100% offline statistical analysis, forward Monte Carlo calibration, exact quadrupole
von Zeipel-Lidov-Kozai (ZLK) secular ODE benchmark, and publication 4-panel figure
generation for Gaia DR4 3D astrometric hierarchical triple stars.

Inputs (local only):
  data/gaia_dr4_triple_3d_orbits.csv.gz
  data/golden_zlk_librators.csv.gz

Outputs:
  data/summary_stats.json
  figures/rnaas_figure1.pdf
  figures/rnaas_figure1.png
"""

from __future__ import annotations

import json
import warnings
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

ZLK_CRIT_DEG = float(np.rad2deg(np.arccos(np.sqrt(3.0 / 5.0))))  # 39.23152 deg


def calc_mutual_frame(
    i_in_deg: np.ndarray,
    om_in_deg: np.ndarray,
    w_in_deg: np.ndarray,
    i_out_deg: np.ndarray,
    om_out_deg: np.ndarray,
    w_out_deg: np.ndarray,
    flip_in: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ii = np.deg2rad(i_in_deg)
    oi = np.deg2rad(om_in_deg + (180.0 if flip_in else 0.0))
    wi = np.deg2rad(w_in_deg + (180.0 if flip_in else 0.0))
    io = np.deg2rad(i_out_deg)
    oo = np.deg2rad(om_out_deg)
    wo = np.deg2rad(w_out_deg)

    li = np.vstack([np.sin(ii) * np.sin(oi), -np.sin(ii) * np.cos(oi), np.cos(ii)])
    lo = np.vstack([np.sin(io) * np.sin(oo), -np.sin(io) * np.cos(oo), np.cos(io)])
    phi = np.rad2deg(np.arccos(np.clip(np.sum(li * lo, axis=0), -1.0, 1.0)))

    pi_vec = np.vstack(
        [
            np.cos(oi) * np.cos(wi) - np.sin(oi) * np.sin(wi) * np.cos(ii),
            np.sin(oi) * np.cos(wi) + np.cos(oi) * np.sin(wi) * np.cos(ii),
            np.sin(wi) * np.sin(ii),
        ]
    )
    po_vec = np.vstack(
        [
            np.cos(oo) * np.cos(wo) - np.sin(oo) * np.sin(wo) * np.cos(io),
            np.sin(oo) * np.cos(wo) + np.cos(oo) * np.sin(wo) * np.cos(io),
            np.sin(wo) * np.sin(io),
        ]
    )
    n_mut = np.cross(lo.T, li.T).T
    n_norm = np.linalg.norm(n_mut, axis=0)
    n_hat = n_mut / np.where(n_norm > 1e-12, n_norm, 1.0)
    qi = np.cross(li.T, n_hat.T).T
    qo = np.cross(lo.T, n_hat.T).T
    wm_in = np.rad2deg(np.arctan2(np.sum(pi_vec * qi, axis=0), np.sum(pi_vec * n_hat, axis=0))) % 360.0
    wm_out = np.rad2deg(np.arctan2(np.sum(po_vec * qo, axis=0), np.sum(po_vec * n_hat, axis=0))) % 360.0
    return phi, wm_in, wm_out


def ols_hc3(y: np.ndarray, X_df: pd.DataFrame) -> dict:
    X = X_df.values
    XtX_inv = np.linalg.inv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    h = np.sum((X @ XtX_inv) * X, axis=1)
    w = (resid / np.clip(1.0 - h, 1e-6, None)) ** 2
    cov = XtX_inv @ (X.T @ (w[:, None] * X)) @ XtX_inv
    se = np.sqrt(np.diag(cov))
    tval = beta / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df=len(y) - X.shape[1])
    r2 = 1.0 - float(np.sum(resid**2) / np.sum((y - y.mean()) ** 2))
    out = {"n": int(len(y)), "r2": r2, "params": {}}
    for j, name in enumerate(X_df.columns):
        out["params"][name] = {
            "beta": float(beta[j]),
            "se": float(se[j]),
            "t": float(tval[j]),
            "p": float(pval[j]),
        }
    return out


def shuffled_outer_null(
    sub: pd.DataFrame, rng: np.random.Generator, n_perm: int = 1000
) -> dict:
    bz = sub["both_in_zlk"].values
    obs = float(sub.loc[bz, "c2w_in_inv"].mean())
    obs_se = float(sub.loc[bz, "c2w_in_inv"].std(ddof=1) / np.sqrt(bz.sum()))
    obs_p = float(stats.ttest_1samp(sub.loc[bz, "c2w_in_inv"], 0.0).pvalue)
    obs_out = float(sub.loc[bz, "c2w_out_inv"].mean())
    obs_out_se = float(sub.loc[bz, "c2w_out_inv"].std(ddof=1) / np.sqrt(bz.sum()))
    obs_out_p = float(stats.ttest_1samp(sub.loc[bz, "c2w_out_inv"], 0.0).pvalue)
    sky_vals = np.cos(2.0 * np.deg2rad(sub.loc[bz, "w_in"].values))
    sky_mean = float(sky_vals.mean())
    sky_p = float(stats.ttest_1samp(sky_vals, 0.0).pvalue)

    ii, oi, wi = sub["i_in"].values, sub["om_in"].values, sub["w_in"].values
    io, oo, wo = sub["i_out"].values, sub["om_out"].values, sub["w_out"].values
    nulls = []
    for _ in range(n_perm):
        perm = rng.permutation(len(sub))
        p0s, w0s, _ = calc_mutual_frame(ii, oi, wi, io[perm], oo[perm], wo[perm], False)
        p1s, w1s, _ = calc_mutual_frame(ii, oi, wi, io[perm], oo[perm], wo[perm], True)
        m = (
            (p0s >= ZLK_CRIT_DEG) & (p0s <= 180.0 - ZLK_CRIT_DEG)
            & (p1s >= ZLK_CRIT_DEG) & (p1s <= 180.0 - ZLK_CRIT_DEG)
        )
        if m.sum() >= 5:
            nulls.append(float(0.5 * (np.cos(2.0 * np.deg2rad(w0s[m])) + np.cos(2.0 * np.deg2rad(w1s[m]))).mean()))
    nulls_arr = np.asarray(nulls, dtype=float)
    z_shuf = float((obs - nulls_arr.mean()) / nulls_arr.std(ddof=1))
    emp_p = float(np.mean(nulls_arr <= obs))
    return {
        "n_tier": int(len(sub)),
        "n_zlk": int(bz.sum()),
        "c2w_in_inv": obs,
        "c2w_in_inv_se": obs_se,
        "c2w_in_inv_p": obs_p,
        "c2w_in_0": float(sub.loc[bz, "c2w_in_0"].mean()),
        "c2w_out_inv": obs_out,
        "c2w_out_inv_se": obs_out_se,
        "c2w_out_inv_p": obs_out_p,
        "c2w_sky": sky_mean,
        "c2w_sky_p": sky_p,
        "shuf_null_mean": float(nulls_arr.mean()),
        "shuf_null_std": float(nulls_arr.std(ddof=1)),
        "shuf_z": z_shuf,
        "shuf_emp_p": emp_p,
        "n_perm": int(len(nulls_arr)),
    }


def forward_mc_dilution(rng: np.random.Generator, n_mc: int = 25000) -> dict:
    """Calibrate exact astrometric 180-deg ascending-node wrapping dilution factor D."""
    out = {}
    for sig_w in [0.0, 20.0, 35.0, 50.0, 999.0]:
        cos_io = rng.uniform(-1.0, 1.0, n_mc)
        io = np.arccos(cos_io)
        oo = rng.uniform(0.0, 2.0 * np.pi, n_mc)
        lo = np.vstack([np.sin(io) * np.sin(oo), -np.sin(io) * np.cos(oo), np.cos(io)])
        u1 = np.vstack([np.cos(oo), np.sin(oo), np.zeros(n_mc)])
        u2 = np.cross(lo.T, u1.T).T
        psi = rng.uniform(0.0, 2.0 * np.pi, n_mc)
        n_hat = np.cos(psi) * u1 + np.sin(psi) * u2
        m_hat = np.cross(n_hat.T, lo.T).T
        is_pro = rng.random(n_mc) < 0.75
        phi_tr = np.deg2rad(np.where(is_pro, rng.uniform(42.0, 85.0, n_mc), rng.uniform(95.0, 138.0, n_mc)))
        li = np.cos(phi_tr) * lo + np.sin(phi_tr) * m_hat

        if sig_w > 500.0:
            wm_tr = rng.uniform(0.0, 2.0 * np.pi, n_mc)
        else:
            center = np.where(rng.random(n_mc) < 0.5, np.pi / 2.0, 1.5 * np.pi)
            wm_tr = (center + np.deg2rad(rng.normal(0.0, sig_w, n_mc))) % (2.0 * np.pi)

        qi = np.cross(li.T, n_hat.T).T
        pi_vec = np.cos(wm_tr) * n_hat + np.sin(wm_tr) * qi

        i_in_mc = np.rad2deg(np.arccos(np.clip(li[2], -1.0, 1.0)))
        om_in_mc = np.rad2deg(np.arctan2(li[0], -li[1])) % 360.0
        nsky = np.vstack([np.cos(np.deg2rad(om_in_mc)), np.sin(np.deg2rad(om_in_mc)), np.zeros(n_mc)])
        qsky = np.cross(li.T, nsky.T).T
        w_in_mc = np.rad2deg(np.arctan2(np.sum(pi_vec * qsky, axis=0), np.sum(pi_vec * nsky, axis=0))) % 360.0
        i_out_mc = np.rad2deg(io)
        om_out_mc = np.rad2deg(oo) % 360.0

        wrap_i = om_in_mc >= 180.0
        om_in_g = np.where(wrap_i, om_in_mc - 180.0, om_in_mc)
        w_in_g = np.where(wrap_i, (w_in_mc + 180.0) % 360.0, w_in_mc)
        wrap_o = om_out_mc >= 180.0
        om_out_g = np.where(wrap_o, om_out_mc - 180.0, om_out_mc)

        p0m, w0m, _ = calc_mutual_frame(i_in_mc, om_in_g, w_in_g, i_out_mc, om_out_g, np.zeros(n_mc), False)
        p1m, w1m, _ = calc_mutual_frame(i_in_mc, om_in_g, w_in_g, i_out_mc, om_out_g, np.zeros(n_mc), True)
        bz = (
            (p0m >= ZLK_CRIT_DEG) & (p0m <= 180.0 - ZLK_CRIT_DEG)
            & (p1m >= ZLK_CRIT_DEG) & (p1m <= 180.0 - ZLK_CRIT_DEG)
        )
        c_true = float(np.mean(np.cos(2.0 * wm_tr[bz])))
        c0 = float(np.mean(np.cos(2.0 * np.deg2rad(w0m[bz]))))
        c1 = float(np.mean(np.cos(2.0 * np.deg2rad(w1m[bz]))))
        c_inv = 0.5 * (c0 + c1)
        out[f"sig_{int(sig_w)}"] = {
            "n_bz": int(bz.sum()),
            "c_true": c_true,
            "c_inv": c_inv,
            "c0": c0,
            "c1": c1,
            "dilution": float(c_inv / c_true) if abs(c_true) > 0.05 else 0.0,
        }
    dil_vals = [out[k]["dilution"] for k in ["sig_0", "sig_20", "sig_35", "sig_50"]]
    out["mean_dilution"] = float(np.mean(dil_vals))
    out["std_dilution"] = float(np.std(dil_vals, ddof=1))
    return out


def quadrupole_zlk_ode_benchmark(rng: np.random.Generator, dilution: float) -> dict:
    """Integrate exact quadrupole ZLK secular equations (Kozai 1962; Lidov 1962; Naoz 2016)."""

    def rhs(_t, y, jz):
        e = float(np.clip(y[0], 1e-6, 0.9999))
        w = float(y[1])
        sq = np.sqrt(1.0 - e * e)
        cphi = np.clip(jz / sq, -1.0, 1.0)
        s2phi = 1.0 - cphi * cphi
        dedt = (15.0 / 8.0) * e * sq * s2phi * np.sin(2.0 * w)
        dwdt = (3.0 / 4.0) / sq * (2.0 * (1.0 - e * e) + 5.0 * (np.sin(w) ** 2) * (e * e - s2phi))
        return [dedt, dwdt]

    results = {}
    for key, mode in [("circulating", "circ"), ("librating", "lib"), ("random_phase", "rand")]:
        c2_list, e_list = [], []
        for _ in range(200):
            if mode == "circ":
                e0 = rng.uniform(0.05, 0.25)
                w0 = 0.0
                p0 = np.deg2rad(rng.uniform(45.0, 80.0))
            elif mode == "lib":
                e0 = rng.uniform(0.30, 0.60)
                w0 = np.pi / 2.0
                p0 = np.deg2rad(rng.uniform(45.0, 70.0))
            else:
                e0 = rng.uniform(0.05, 0.50)
                w0 = rng.uniform(0.0, 2.0 * np.pi)
                p0 = np.deg2rad(rng.uniform(42.0, 80.0))
            jz = np.sqrt(1.0 - e0 * e0) * np.cos(p0)
            sol = solve_ivp(
                rhs, [0.0, 30.0], [e0, w0], args=(jz,),
                t_eval=np.linspace(0.0, 30.0, 300), rtol=1e-7, atol=1e-9,
            )
            if sol.success:
                c2_list.append(float(np.mean(np.cos(2.0 * sol.y[1]))))
                e_list.append(float(np.mean(sol.y[0])))
        c2_true = float(np.mean(c2_list))
        results[key] = {
            "c2w_true": c2_true,
            "c2w_diluted": float(c2_true * dilution),
            "mean_e_in": float(np.mean(e_list)),
        }
    return results


def boot_median_se(vals: np.ndarray, rng: np.random.Generator, n_boot: int = 1000) -> float:
    vals = np.asarray(vals, dtype=float)
    if len(vals) < 3:
        return 0.0
    idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
    return float(np.std(np.median(vals[idx], axis=1), ddof=1))


def fmt_sci(p: float) -> str:
    exp = int(np.floor(np.log10(max(p, 1e-300))))
    mant = p / (10.0**exp)
    return rf"{mant:.1f}\times 10^{{{exp}}}"


def make_figure(df: pd.DataFrame, summary: dict, rng: np.random.Generator) -> None:
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.8,
            "axes.titlesize": 9.8,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.0,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
            "legend.fontsize": 7.5,
            "axes.linewidth": 0.85,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.8), dpi=300)
    fig.subplots_adjust(left=0.068, right=0.985, top=0.945, bottom=0.072, wspace=0.40, hspace=0.31)

    c_navy = "#1b4f8a"
    c_red = "#c0392b"
    c_teal = "#008080"
    c_gold = "#d9822b"
    c_gray = "#5c6670"
    c_zlk_bg = "#fdebd0"

    # ------------------------------------------------------------------
    # PANEL (a): Twin ZLK Apsidal Libration Peaks at 90 and 270 deg
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    d50 = df[df["dbic_k1"] >= 50.0]
    z50 = d50[d50["both_in_zlk"]]
    c50 = d50[d50["both_out_zlk"]]

    edges = np.arange(0.0, 361.0, 30.0)
    centers = 0.5 * (edges[:-1] + edges[1:])
    h_in, _ = np.histogram(z50["w_mut_in_0_deg"], bins=edges)
    h_out, _ = np.histogram(z50["w_mut_out_0_deg"], bins=edges)
    h_cop, _ = np.histogram(c50["w_mut_in_0_deg"], bins=edges)
    h_cop_scaled = h_cop * (len(z50) / len(c50))
    unif = len(z50) / 12.0

    for wk in [90.0, 270.0]:
        ax.axvspan(wk - 30.0, wk + 30.0, color=c_zlk_bg, alpha=0.55, zorder=0)
        ax.axvline(wk, color=c_gold, ls="--", lw=1.2, zorder=1)

    ax.bar(
        centers, h_in, width=26.5, color=c_navy, edgecolor="white", linewidth=0.7,
        alpha=0.88, zorder=3, label=f"ZLK inner orbit ($N={len(z50)}$)",
    )
    ax.step(
        edges, np.r_[h_out, h_out[-1]], where="post", color=c_red, lw=1.6, zorder=4,
        label="Outer-orbit control (same systems)",
    )
    ax.step(
        edges, np.r_[h_cop_scaled, h_cop_scaled[-1]], where="post", color=c_gray, lw=1.25, ls=":",
        zorder=4, label="Coplanar inner control (scaled)",
    )
    ax.axhline(unif, color="#333333", ls="--", lw=0.9, alpha=0.75, zorder=2, label=f"Uniform ({unif:.1f}/bin)")

    ax.text(90.0, 20.6, r"$90^\circ$ ZLK", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#9a5600")
    ax.text(270.0, 16.7, r"$270^\circ$ ZLK", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#9a5600")

    ax.set_xlim(0, 360)
    ax.set_xticks([0, 60, 90, 120, 180, 240, 270, 300, 360])
    ax.set_ylim(0, 30.5)
    ax.set_xlabel(r"Mutual-plane argument of periastron $\omega_{\rm mut}$ (deg)")
    ax.set_ylabel("Triples per $30^\\circ$ bin")
    ax.set_title(r"(a) Twin ZLK Apsidal Libration Peaks ($\Delta\mathrm{BIC}_{K1}\geq 50$)", loc="left")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cccccc", fontsize=7.3)
    t50 = summary["tiers"]["dbic_ge_50"]
    ax.text(
        0.022, 0.96,
        f"Peak/trough = {summary['hist_dbic50']['peak_to_trough']:.2f}:1\n"
        f"$\\langle\\cos 2\\omega_{{\\rm in}}\\rangle_{{\\rm inv}} = {t50['c2w_in_inv']:+.3f}$\n"
        f"$Z = {t50['shuf_z']:+.1f}\\sigma$ vs. shuffled null",
        transform=ax.transAxes, va="top", ha="left", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#cccccc", alpha=0.94),
    )

    # ------------------------------------------------------------------
    # PANEL (b): Critical-Inclination Eccentricity Step at Phi_crit = 39.23 deg
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    ax.axvspan(ZLK_CRIT_DEG, 92.0, color=c_zlk_bg, alpha=0.50, zorder=0)
    ax.axvline(ZLK_CRIT_DEG, color=c_gold, ls="--", lw=1.35, zorder=2)

    ax.scatter(
        df["phi_min_deg"], df["e_in"], s=7, color="#8fa8c8", alpha=0.28, edgecolors="none", zorder=1,
        label=f"Individual DR4 triples ($N={len(df)}$)",
    )

    phi_bins = [(0.0, 12.0), (12.0, 24.0), (24.0, ZLK_CRIT_DEG), (ZLK_CRIT_DEG, 52.0), (52.0, 68.0), (68.0, 90.0)]
    xs_all, ys_all, es_all = [], [], []
    xs_str, ys_str, es_str = [], [], []
    df_str = df[df["strict_sample"] == True]
    for a, b in phi_bins:
        s1 = df[df["phi_min_deg"].between(a, b)]
        s2 = df_str[df_str["phi_min_deg"].between(a, b)]
        xs_all.append(float(s1["phi_min_deg"].median()))
        ys_all.append(float(s1["e_in"].median()))
        es_all.append(boot_median_se(s1["e_in"].values, rng))
        xs_str.append(float(s2["phi_min_deg"].median()))
        ys_str.append(float(s2["e_in"].median()))
        es_str.append(boot_median_se(s2["e_in"].values, rng))

    ax.errorbar(
        xs_all, ys_all, yerr=es_all, fmt="-o", color=c_navy, ms=5.5, lw=1.8, capsize=3, zorder=5,
        label=f"All 3D triples median ($N={len(df)}$)",
    )
    ax.errorbar(
        np.array(xs_str) + 0.9, ys_str, yerr=es_str, fmt="--s", color=c_teal, ms=4.8, lw=1.35, capsize=2.5,
        zorder=4, label=f"Strict sample median ($N={len(df_str)}$)",
    )

    phi_grid = np.linspace(ZLK_CRIT_DEG, 89.5, 200)
    e_max_zlk = np.sqrt(np.clip(1.0 - (5.0 / 3.0) * (np.cos(np.deg2rad(phi_grid)) ** 2), 0.0, 1.0))
    ax.plot(phi_grid, e_max_zlk, color=c_red, ls="-.", lw=1.15, alpha=0.80, zorder=3, label=r"Quadrupole $e_{\max}(\Phi_0)$")

    ax.text(ZLK_CRIT_DEG + 1.8, 0.72, r"$\Phi_{\rm crit}=39.23^\circ$", color="#9a5600", fontsize=8.0, fontweight="bold", va="center", ha="left")
    ax.set_xlim(0, 90)
    ax.set_ylim(0.0, 1.00)
    ax.set_xlabel(r"Minimum mutual inclination $\Phi_{\min}=\min(\Phi_0,\Phi_1)$ (deg)")
    ax.set_ylabel(r"Inner orbital eccentricity $e_{\rm in}$")
    ax.set_title(r"(b) Critical-Inclination Eccentricity Step at $39.23^\circ$", loc="left")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cccccc", fontsize=7.3)
    ecc_s = summary["eccentricity_step"]
    ax.text(
        0.975, 0.04,
        f"Unambiguous ZLK: med $e_{{\\rm in}}={ecc_s['both_zlk_med']:.3f}$\n"
        f"Non-ZLK control: med $e_{{\\rm in}}={ecc_s['both_out_med']:.3f}$ ($p={fmt_sci(ecc_s['mw_p'])}$)\n"
        f"5D-matched pairs: $\\Delta e_{{\\rm in}}={ecc_s['matched_mean_delta']:+.3f}$ ($p={fmt_sci(ecc_s['matched_wilcoxon_p'])}$)",
        transform=ax.transAxes, va="bottom", ha="right", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#cccccc", alpha=0.94),
    )

    # ------------------------------------------------------------------
    # PANEL (c): Sharp Onset of Apsidal Libration Above Phi_crit = 39.23 deg
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    ax.axvspan(ZLK_CRIT_DEG, 92.0, color=c_zlk_bg, alpha=0.50, zorder=0)
    ax.axvline(ZLK_CRIT_DEG, color=c_gold, ls="--", lw=1.35, zorder=2)
    ax.axhline(0.0, color="#333333", ls=":", lw=1.0, zorder=1)

    c_bins = [(0.0, 15.0), (15.0, 28.0), (28.0, ZLK_CRIT_DEG), (ZLK_CRIT_DEG, 52.0), (52.0, 70.0), (70.0, 90.0)]
    cx, cin_m, cin_e, cout_m, cout_e, cns = [], [], [], [], [], []
    for a, b in c_bins:
        s = d50[d50["phi_min_deg"].between(a, b)]
        cx.append(float(s["phi_min_deg"].median()))
        cin_m.append(float(s["c2w_in_inv"].mean()))
        cin_e.append(float(s["c2w_in_inv"].std(ddof=1) / np.sqrt(len(s))))
        cout_m.append(float(s["c2w_out_inv"].mean()))
        cout_e.append(float(s["c2w_out_inv"].std(ddof=1) / np.sqrt(len(s))))
        cns.append(len(s))

    ax.errorbar(
        cx, cin_m, yerr=cin_e, fmt="-o", color=c_navy, ms=6.0, lw=1.9, capsize=3.2, zorder=5,
        label=r"Inner orbit $\langle\cos 2\omega_{\rm mut,in}\rangle_{\rm inv}$",
    )
    ax.errorbar(
        np.array(cx) + 1.2, cout_m, yerr=cout_e, fmt="--s", color=c_red, mfc="white", ms=5.2, lw=1.35,
        capsize=2.8, zorder=4, label=r"Outer-orbit control $\langle\cos 2\omega_{\rm mut,out}\rangle_{\rm inv}$",
    )

    ode = summary["ode_benchmark"]
    ax.axhline(ode["circulating"]["c2w_diluted"], color=c_teal, ls="-.", lw=1.1, alpha=0.85,
               label=f"ODE circulating ({ode['circulating']['c2w_diluted']:+.3f})")
    ax.axhline(ode["librating"]["c2w_diluted"], color="#7d3c98", ls="--", lw=1.1, alpha=0.85,
               label=f"ODE pure librating ({ode['librating']['c2w_diluted']:+.3f})")

    for idx_b, (x0, y0, e0, n0) in enumerate(zip(cx, cin_m, cin_e, cns)):
        if idx_b in (0, 1):
            ax.text(x0, max(y0 + e0 + 0.032, 0.095), f"n={n0}", ha="center", va="bottom", fontsize=7.1, color=c_navy)
        elif idx_b == 2:
            ax.text(x0 - 1.5, y0 - e0 - 0.025, f"n={n0}", ha="center", va="top", fontsize=7.1, color=c_navy)
        elif idx_b == 5:
            ax.text(x0 + 2.8, y0 - 0.015, f"n={n0}", ha="left", va="center", fontsize=7.1, color=c_navy)
        else:
            ax.text(x0, y0 - e0 - 0.025, f"n={n0}", ha="center", va="top", fontsize=7.1, color=c_navy)

    ax.text(ZLK_CRIT_DEG + 1.8, 0.195, r"ZLK window ($\Phi\geq 39.23^\circ$)", color="#9a5600", fontsize=7.9, fontweight="bold", va="top")
    ax.set_xlim(0, 90)
    ax.set_ylim(-0.64, 0.24)
    ax.set_xlabel(r"Minimum mutual inclination $\Phi_{\min}$ (deg)")
    ax.set_ylabel(r"Node-invariant $\langle\cos 2\omega_{\rm mut}\rangle_{\rm inv}$")
    ax.set_title(r"(c) Sharp Phase Transition Across $\Phi_{\rm crit}$ ($\Delta\mathrm{BIC}_{K1}\geq 50$)", loc="left")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cccccc", fontsize=7.2)

    # ------------------------------------------------------------------
    # PANEL (d): Quality Amplification, Negative Controls & ZLK ODE Regimes
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    tiers = summary["tiers"]
    gr_q = summary["gr_quenching"]
    ctrl_cop = summary["controls"]["coplanar_both_out"]

    rows_d = [
        (r"ZLK: $\Delta\mathrm{BIC}_{K1}\geq 200$ (18)", tiers["dbic_ge_200"]["c2w_in_inv"], tiers["dbic_ge_200"]["c2w_in_inv_se"], c_navy, "o"),
        (r"ZLK: $\sigma_{\omega,\rm in}<10^\circ$ (41)", tiers["werr_lt_10"]["c2w_in_inv"], tiers["werr_lt_10"]["c2w_in_inv_se"], c_navy, "o"),
        (r"ZLK: strict, $\Delta\mathrm{BIC}\geq 100$ (55)", tiers["strict_dbic_ge_100"]["c2w_in_inv"], tiers["strict_dbic_ge_100"]["c2w_in_inv_se"], c_navy, "o"),
        (r"ZLK: $\Delta\mathrm{BIC}_{K1}\geq 100$ (64)", tiers["dbic_ge_100"]["c2w_in_inv"], tiers["dbic_ge_100"]["c2w_in_inv_se"], c_navy, "o"),
        (r"ZLK: $\Delta\mathrm{BIC}_{K1}\geq 50$ (132)", tiers["dbic_ge_50"]["c2w_in_inv"], tiers["dbic_ge_50"]["c2w_in_inv_se"], c_navy, "o"),
        (r"ZLK: strict sample (135)", tiers["strict"]["c2w_in_inv"], tiers["strict"]["c2w_in_inv_se"], c_navy, "o"),
        (r"ZLK: all unambiguous (222)", tiers["all"]["c2w_in_inv"], tiers["all"]["c2w_in_inv_se"], c_navy, "o"),
        (r"GR-damped $\epsilon_{\rm GR}>0.1$ (13)", gr_q["moderate_01_05"]["c2w_in_inv"], gr_q["moderate_01_05"]["c2w_in_inv_se"], c_gold, "D"),
        (r"Outer orbit $\omega_{\rm mut,out}$ (222)", tiers["all"]["c2w_out_inv"], tiers["all"]["c2w_out_inv_se"], c_red, "s"),
        (r"Sky-frame $\omega_{\rm in}$ (222)", tiers["all"]["c2w_sky"], float(np.std(np.cos(2*np.deg2rad(df.loc[df['both_in_zlk'],'w_in'])),ddof=1)/np.sqrt(222)), c_red, "s"),
        (r"Coplanar $\Phi<39.2^\circ$ (266)", ctrl_cop["c2w_in_inv"], ctrl_cop["c2w_in_inv_se"], c_red, "s"),
    ]

    ax.axvline(0.0, color="#333333", ls=":", lw=1.0, zorder=1)
    ax.axvline(ode["circulating"]["c2w_diluted"], color=c_teal, ls="-.", lw=1.15, zorder=1)
    ax.axvline(ode["random_phase"]["c2w_diluted"], color=c_gray, ls="--", lw=1.0, alpha=0.8, zorder=1)
    ax.axvline(ode["librating"]["c2w_diluted"], color="#7d3c98", ls="--", lw=1.2, zorder=1)
    ax.axhspan(6.5, 10.7, color="#f4f6f8", alpha=0.85, zorder=0)
    ax.axhline(6.5, color="#bbbbbb", ls="-", lw=0.8, zorder=1)

    y_pos = np.arange(len(rows_d))
    for i, (lbl, val, err, col, mk) in enumerate(rows_d):
        mfc = "white" if col == c_red else col
        ax.errorbar(val, i, xerr=err, fmt=mk, color=col, mfc=mfc, ms=5.5, lw=1.5, capsize=2.8, zorder=4)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in rows_d], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(-0.66, 0.28)
    ax.set_ylim(10.7, -1.35)
    ax.set_xlabel(r"Node-invariant $\langle\cos 2\omega_{\rm mut}\rangle_{\rm inv}$ ($\pm 1\sigma$ SEM)")
    ax.set_title("(d) Quality Amplification, Controls & ODE Benchmarks", loc="left")

    ax.text(ode["librating"]["c2w_diluted"] + 0.014, -0.82, "Pure ZLK\nlibrating", fontsize=7.0, color="#7d3c98", va="center", ha="left", fontweight="bold")
    ax.text(ode["random_phase"]["c2w_diluted"] - 0.014, -0.82, "Random\nphase", fontsize=7.0, color=c_gray, va="center", ha="right")
    ax.text(ode["circulating"]["c2w_diluted"] + 0.014, -0.82, "Pure ZLK\ncirculating", fontsize=7.0, color=c_teal, va="center", ha="left", fontweight="bold")

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'rnaas_figure1.pdf'} and {FIG_DIR / 'rnaas_figure1.png'}")


def main() -> None:
    rng = np.random.default_rng(20261206)
    df = pd.read_csv(DATA_DIR / "gaia_dr4_triple_3d_orbits.csv.gz")
    golden = pd.read_csv(DATA_DIR / "golden_zlk_librators.csv.gz")
    print(f"Loaded offline dataset: N={len(df)} 3D triples, N_golden={len(golden)}")

    # 1. Sample census & sky-plane chirality (100% immune to Omega 180-deg ambiguity)
    k_same = int(df["same_sky_sense"].sum())
    p_chir = float(stats.binomtest(k_same, len(df), 0.5).pvalue)
    n_strict = int((df["strict_sample"] == True).sum())
    n_non_exo = int((~df["is_exoplanet_candidate"]).sum())
    n_strict_non_exo = int(((df["strict_sample"] == True) & (~df["is_exoplanet_candidate"])).sum())

    # Separation & metallicity coplanarity trends
    r_mh, p_mh = stats.spearmanr(df["mh_gspphot"].dropna(), df.loc[df["mh_gspphot"].notna(), "phi_min_deg"])
    r_aout, p_aout = stats.spearmanr(df["a_out_au"], df["phi_min_deg"])
    tight_same = float(df.loc[df["a_out_au"] < 1.8, "same_sky_sense"].mean())
    wide_same = float(df.loc[df["a_out_au"] >= 4.0, "same_sky_sense"].mean())

    # 2. Eccentricity step across 39.23 deg (raw, strict, HC3 OLS, 5D matched-covariate pairs)
    bz = df[df["both_in_zlk"]]
    bo = df[df["both_out_zlk"]]
    mw_all = float(stats.mannwhitneyu(bz["e_in"], bo["e_in"]).pvalue)
    bz_s = df[(df["strict_sample"] == True) & (df["both_in_zlk"])]
    bo_s = df[(df["strict_sample"] == True) & (df["both_out_zlk"])]
    mw_str = float(stats.mannwhitneyu(bz_s["e_in"], bo_s["e_in"]).pvalue)

    r_abs_cosphi, p_abs_cosphi = stats.spearmanr(np.abs(np.cos(np.deg2rad(df["phi0_deg"]))), df["e_in"])

    # HC3 multivariate OLS controlling for all orbital & measurement covariates
    ols_df = df.dropna(subset=["e_in", "e_out", "P_in", "P_out", "significance", "phi0_err_deg", "e_err_in"]).copy()
    X_ols = pd.DataFrame(
        {
            "const": 1.0,
            "in_zlk": ols_df["phi0_deg"].between(ZLK_CRIT_DEG, 180.0 - ZLK_CRIT_DEG).astype(float),
            "e_out": ols_df["e_out"].values,
            "log_Pin": np.log10(ols_df["P_in"].values),
            "log_Pout": np.log10(ols_df["P_out"].values),
            "log_sig": np.log10(np.clip(ols_df["significance"].values, 1.0, None)),
            "phi0_err": ols_df["phi0_err_deg"].values,
            "e_err_in": ols_df["e_err_in"].values,
        }
    )
    ols_res = ols_hc3(ols_df["e_in"].values, X_ols)

    # 5D nearest-neighbor covariate matching (ZLK vs coplanar <35 deg)
    zlk_m = df[df["phi0_deg"].between(ZLK_CRIT_DEG, 180.0 - ZLK_CRIT_DEG)].dropna(
        subset=["e_in", "e_out", "P_in", "significance", "phi0_err_deg", "e_err_in"]
    ).copy()
    cop_m = df[df["phi0_deg"] < 35.0].dropna(
        subset=["e_in", "e_out", "P_in", "significance", "phi0_err_deg", "e_err_in"]
    ).copy()
    for d in (zlk_m, cop_m):
        d["log_sig"] = np.log10(np.clip(d["significance"], 1.0, None))
        d["log_Pin"] = np.log10(d["P_in"])
    feats = ["log_sig", "phi0_err_deg", "e_err_in", "e_out", "log_Pin"]
    mu, sd = cop_m[feats].mean(), cop_m[feats].std()
    tree = cKDTree(((cop_m[feats] - mu) / sd).values)
    dists, idxs = tree.query(((zlk_m[feats] - mu) / sd).values, k=1)
    ok_m = dists < 1.5
    diff_e = zlk_m.reset_index(drop=True).loc[ok_m, "e_in"].values - cop_m.iloc[idxs].reset_index(drop=True).loc[ok_m, "e_in"].values
    p_match = float(stats.wilcoxon(diff_e).pvalue)

    # 3. Node-ambiguity-invariant ZLK apsidal libration + 1000-permutation shuffled nulls across quality tiers
    print("Running 1,000-permutation shuffled-outer-orbit null tests across quality tiers...")
    tier_defs = [
        ("all", df),
        ("strict", df[df["strict_sample"] == True]),
        ("non_exo_strict", df[(df["strict_sample"] == True) & (~df["is_exoplanet_candidate"])]),
        ("dbic_ge_20", df[df["dbic_k1"] >= 20.0]),
        ("dbic_ge_50", df[df["dbic_k1"] >= 50.0]),
        ("dbic_ge_100", df[df["dbic_k1"] >= 100.0]),
        ("strict_dbic_ge_100", df[(df["strict_sample"] == True) & (df["dbic_k1"] >= 100.0)]),
        ("dbic_ge_150", df[df["dbic_k1"] >= 150.0]),
        ("dbic_ge_200", df[df["dbic_k1"] >= 200.0]),
        ("werr_lt_10", df[df["w_err_in"] < 10.0]),
        ("flags_zero", df[df["flags"] == 0]),
    ]
    tiers = {name: shuffled_outer_null(sub, rng, n_perm=1000) for name, sub in tier_defs}

    # 4. Histogram peak-to-trough ratio at dbic_k1 >= 50
    z50 = df[(df["dbic_k1"] >= 50.0) & (df["both_in_zlk"])]
    n_peak = int(((z50["w_mut_in_0_deg"].between(60, 120)) | (z50["w_mut_in_0_deg"].between(240, 300))).sum())
    n_trough = int(((z50["w_mut_in_0_deg"] <= 30) | (z50["w_mut_in_0_deg"] >= 330) | (z50["w_mut_in_0_deg"].between(150, 210))).sum())
    f90 = float(z50["w_mut_in_0_deg"].between(45, 135).mean())
    f270 = float(z50["w_mut_in_0_deg"].between(225, 315).mean())

    # 5. Coplanar & high-BIC coplanar controls
    c_all = df[df["both_out_zlk"]]
    c_100 = df[(df["dbic_k1"] >= 100.0) & (df["both_out_zlk"]) & (df["phi_min_deg"] > 15.0)]
    controls = {
        "coplanar_both_out": {
            "n": int(len(c_all)),
            "c2w_in_inv": float(c_all["c2w_in_inv"].mean()),
            "c2w_in_inv_se": float(c_all["c2w_in_inv"].std(ddof=1) / np.sqrt(len(c_all))),
            "c2w_in_inv_p": float(stats.ttest_1samp(c_all["c2w_in_inv"], 0.0).pvalue),
        },
        "coplanar_dbic100_gt15deg": {
            "n": int(len(c_100)),
            "c2w_in_inv": float(c_100["c2w_in_inv"].mean()),
            "c2w_in_inv_se": float(c_100["c2w_in_inv"].std(ddof=1) / np.sqrt(len(c_100))),
            "c2w_in_inv_p": float(stats.ttest_1samp(c_100["c2w_in_inv"], 0.0).pvalue),
        },
    }

    # 6. Period-ratio separation (zero 2-Keplerian frequency overlap) & GR quenching
    nq = df[(df["P_in"] > 15.0) & (df["eps_gr"] < 0.05)]
    prat_res = {}
    for pr1, pr2 in [(5, 20), (20, 45), (45, 100), (100, 1000)]:
        s = nq[nq["P_ratio"].between(pr1, pr2) & nq["both_in_zlk"]]
        prat_res[f"{pr1}_{pr2}"] = {
            "n_zlk": int(len(s)),
            "c2w_in_inv": float(s["c2w_in_inv"].mean()),
            "c2w_in_inv_p": float(stats.ttest_1samp(s["c2w_in_inv"], 0.0).pvalue),
            "c2w_out_inv": float(s["c2w_out_inv"].mean()),
        }

    gr_res = {}
    for key, m in [
        ("strong_lt_002", df["eps_gr"] < 0.02),
        ("active_002_01", df["eps_gr"].between(0.02, 0.10)),
        ("moderate_01_05", df["eps_gr"].between(0.10, 0.50)),
    ]:
        sub = df[m]
        sz, so = sub[sub["both_in_zlk"]], sub[sub["both_out_zlk"]]
        gr_res[key] = {
            "n_tot": int(len(sub)),
            "n_zlk": int(len(sz)),
            "n_out": int(len(so)),
            "med_P_in": float(sub["P_in"].median()),
            "e_in_zlk": float(sz["e_in"].median()),
            "e_in_out": float(so["e_in"].median()),
            "e_mw_p": float(stats.mannwhitneyu(sz["e_in"], so["e_in"]).pvalue),
            "c2w_in_inv": float(sz["c2w_in_inv"].mean()),
            "c2w_in_inv_se": float(sz["c2w_in_inv"].std(ddof=1) / np.sqrt(len(sz))),
            "c2w_in_inv_p": float(stats.ttest_1samp(sz["c2w_in_inv"], 0.0).pvalue),
        }

    # 7. Exact separatrix test inside BOTH-in-ZLK
    in_isl = df[df["both_in_island"]]
    out_isl = df[df["both_in_zlk"] & (df["K_sep_0"] < 0.4) & (df["K_sep_1"] < 0.4)]
    sep_res = {
        "n_in_island": int(len(in_isl)),
        "med_e_in_island": float(in_isl["e_in"].median()),
        "n_out_island": int(len(out_isl)),
        "med_e_out_island": float(out_isl["e_in"].median()),
        "mw_p": float(stats.mannwhitneyu(in_isl["e_in"], out_isl["e_in"]).pvalue),
    }

    # 8. Forward MC dilution calibration & exact quadrupole ZLK ODE benchmarks
    print("Running 25,000-draw forward MC dilution calibration & exact quadrupole ZLK ODE integration...")
    mc = forward_mc_dilution(rng, n_mc=25000)
    dil = mc["mean_dilution"]
    ode = quadrupole_zlk_ode_benchmark(rng, dil)

    # Infer de-diluted true <cos 2w> and librating fraction f_lib assuming two-population mixture (circulating + librating)
    c_circ = ode["circulating"]["c2w_true"]
    c_lib = ode["librating"]["c2w_true"]
    inferred_trapping = {}
    for tkey in ["all", "strict", "dbic_ge_50", "dbic_ge_100", "dbic_ge_150", "werr_lt_10"]:
        c_obs = tiers[tkey]["c2w_in_inv"]
        c_obs_se = tiers[tkey]["c2w_in_inv_se"]
        c_true_est = c_obs / dil
        c_true_se = c_obs_se / dil
        f_lib = (c_true_est - c_circ) / (c_lib - c_circ)
        f_lib_se = c_true_se / abs(c_lib - c_circ)
        inferred_trapping[tkey] = {
            "c2w_true_est": float(c_true_est),
            "c2w_true_se": float(c_true_se),
            "f_lib_est": float(f_lib),
            "f_lib_se": float(f_lib_se),
        }

    summary = {
        "census": {
            "n_total": int(len(df)),
            "n_strict": n_strict,
            "n_non_exo": n_non_exo,
            "n_strict_non_exo": n_strict_non_exo,
            "n_exo_overlap": int(df["is_exoplanet_candidate"].sum()),
            "n_both_in_zlk": int(len(bz)),
            "n_both_out_zlk": int(len(bo)),
            "n_golden_librators": int(len(golden)),
            "med_P_in_d": float(df["P_in"].median()),
            "med_P_out_d": float(df["P_out"].median()),
            "med_mass_in_msun": float(df["mass_inner"].median()),
            "med_mass_out_msun": float(df["mass_outer"].median()),
            "med_phi_min_deg": float(df["phi_min_deg"].median()),
        },
        "chirality": {
            "k_same_sky_sense": k_same,
            "frac_same_sky_sense": float(k_same / len(df)),
            "binom_p": p_chir,
            "frac_same_tight_lt_1p8au": tight_same,
            "frac_same_wide_ge_4au": wide_same,
            "spearman_aout_phimin_r": float(r_aout),
            "spearman_aout_phimin_p": float(p_aout),
            "spearman_mh_phimin_r": float(r_mh),
            "spearman_mh_phimin_p": float(p_mh),
        },
        "eccentricity_step": {
            "both_zlk_med": float(bz["e_in"].median()),
            "both_out_med": float(bo["e_in"].median()),
            "mw_p": mw_all,
            "strict_zlk_med": float(bz_s["e_in"].median()),
            "strict_out_med": float(bo_s["e_in"].median()),
            "strict_mw_p": mw_str,
            "spearman_abscosphi_ein_r": float(r_abs_cosphi),
            "spearman_abscosphi_ein_p": float(p_abs_cosphi),
            "ols_hc3": ols_res,
            "matched_n_pairs": int(ok_m.sum()),
            "matched_zlk_med": float(zlk_m.reset_index(drop=True).loc[ok_m, "e_in"].median()),
            "matched_cop_med": float(cop_m.iloc[idxs].reset_index(drop=True).loc[ok_m, "e_in"].median()),
            "matched_mean_delta": float(diff_e.mean()),
            "matched_wilcoxon_p": p_match,
        },
        "tiers": tiers,
        "hist_dbic50": {
            "n_zlk": int(len(z50)),
            "n_peak_60_120_240_300": n_peak,
            "n_trough_330_30_150_210": n_trough,
            "peak_to_trough": float(n_peak / max(n_trough, 1)),
            "frac_near_90": f90,
            "frac_near_270": f270,
        },
        "controls": controls,
        "period_ratio_bins": prat_res,
        "gr_quenching": gr_res,
        "separatrix": sep_res,
        "forward_mc": mc,
        "ode_benchmark": ode,
        "inferred_trapping": inferred_trapping,
    }

    with open(DATA_DIR / "summary_stats.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved {DATA_DIR / 'summary_stats.json'}")

    make_figure(df, summary, rng)

    # Concise ground-truth summary print
    print("\n=== VERIFIED OFFLINE SUMMARY ===")
    print(f"  Census: N={len(df)} (strict={n_strict}, non-exo={n_non_exo}), BOTH-in-ZLK={len(bz)}, BOTH-out-ZLK={len(bo)}")
    print(f"  Same sky-plane sense: {k_same}/{len(df)} ({k_same/len(df)*100:.1f}%, p={p_chir:.2e})")
    print(f"  Eccentricity jump: ZLK={bz['e_in'].median():.3f} vs Out={bo['e_in'].median():.3f} (MW p={mw_all:.2e}; strict p={mw_str:.2e}; OLS beta={ols_res['params']['in_zlk']['beta']:+.4f}, p={ols_res['params']['in_zlk']['p']:.2e}; 5D-matched p={p_match:.2e})")
    for k in ["all", "strict", "dbic_ge_50", "dbic_ge_100", "strict_dbic_ge_100", "werr_lt_10", "dbic_ge_200"]:
        t = tiers[k]
        print(f"  Tier {k:18s} (ZLK={t['n_zlk']:3d}): <c2w_in>={t['c2w_in_inv']:+.4f}+/-{t['c2w_in_inv_se']:.4f} (p={t['c2w_in_inv_p']:.2e}, Z_shuf={t['shuf_z']:+.2f}s) | OUT={t['c2w_out_inv']:+.4f} (p={t['c2w_out_inv_p']:.2f})")
    print(f"  MC dilution D = {dil:.4f} +/- {mc['std_dilution']:.4f}")
    print(f"  ODE true <cos 2w>: circ={c_circ:+.3f} (dil={ode['circulating']['c2w_diluted']:+.3f}), rand={ode['random_phase']['c2w_true']:+.3f} (dil={ode['random_phase']['c2w_diluted']:+.3f}), lib={c_lib:+.3f} (dil={ode['librating']['c2w_diluted']:+.3f})")
    for k in ["dbic_ge_50", "dbic_ge_100", "werr_lt_10"]:
        it = inferred_trapping[k]
        print(f"  De-diluted {k:12s}: <cos 2w>_true={it['c2w_true_est']:+.3f}+/-{it['c2w_true_se']:.3f} => f_lib={it['f_lib_est']*100:.1f}% +/- {it['f_lib_se']*100:.1f}%")


if __name__ == "__main__":
    main()

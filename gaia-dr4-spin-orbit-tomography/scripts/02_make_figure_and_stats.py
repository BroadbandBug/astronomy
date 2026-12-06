#!/usr/bin/env python3
"""
Offline statistical analysis, red-team diagnostics, illustrative limb-darkened
spot model, and 4-panel publication figure generator for Gaia DR4 + NASA Kepler
photometric starspot spin-orbit tomography.

Reads only the four CSV catalogs in ../data/ produced by
01_build_spin_orbit_catalogs.py, writes ../data/spin_orbit_summary_stats.json,
and renders ../figures/rnaas_figure1.{pdf,png}.
"""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def ols_fit(df: pd.DataFrame, y_col: str, x_cols: list[str]) -> dict:
    """
    Multivariable OLS regression returning slope, HC3 heteroscedasticity-robust
    SE/t/p (primary), and classical OLS SE for x_cols[0].
    """
    sub = df[[y_col] + x_cols].replace([np.inf, -np.inf], np.nan).dropna()
    n = len(sub)
    p = len(x_cols) + 1
    if n <= p + 2:
        return {"n": int(n), "beta": None, "se": None, "se_ols": None, "t": None, "p": None}
    y = sub[y_col].to_numpy(dtype=float)
    X = np.column_stack([np.ones(n)] + [sub[c].to_numpy(dtype=float) for c in x_cols])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = n - p
    xtx_inv = np.linalg.inv(X.T @ X)
    # Classical homoscedastic SE
    s2 = float(np.sum(resid ** 2)) / dof
    se_ols = float(np.sqrt(max(s2 * xtx_inv[1, 1], 1e-30)))
    # HC3 heteroscedasticity-robust SE: (X^T X)^-1 X^T diag(e_i^2 / (1 - h_ii)^2) X (X^T X)^-1
    h_ii = np.einsum("ij,jk,ik->i", X, xtx_inv, X)
    scale = (resid / np.clip(1.0 - h_ii, 1e-6, None)) ** 2
    meat = (X * scale[:, None]).T @ X
    cov_hc3 = xtx_inv @ meat @ xtx_inv
    se_hc3 = float(np.sqrt(max(cov_hc3[1, 1], 1e-30)))
    t_val = float(beta[1] / se_hc3)
    p_val = float(2.0 * stats.t.sf(abs(t_val), dof))
    return {
        "n": int(n),
        "beta": float(beta[1]),
        "se": se_hc3,
        "se_ols": se_ols,
        "t": t_val,
        "p": p_val,
    }


def fe_4d_fit(df: pd.DataFrame, y_col: str = "log_act", x_col: str = "sini") -> dict:
    """
    Nonparametric 4D fixed-effects regression controlling for arbitrary nonlinear
    interactions across (G, BP-RP, M_G, log10 P_orb) via within-cell demeaning
    (0.5 mag G x 0.15 mag BP-RP x 0.5 mag M_G x 0.25 dex log P) with HC1 SE.
    """
    sub = df[[y_col, x_col, "phot_g_mean_mag", "bp_rp", "mg", "log_p"]].replace([np.inf, -np.inf], np.nan).dropna().copy()
    kg = np.clip(np.floor((sub["phot_g_mean_mag"].to_numpy() - 7.0) / 0.5).astype(int), 0, 23)
    kb = np.clip(np.floor((sub["bp_rp"].to_numpy() - 0.5) / 0.15).astype(int), 0, 16)
    km = np.clip(np.floor((sub["mg"].to_numpy() - 2.0) / 0.5).astype(int), 0, 22)
    kp = np.clip(np.floor((sub["log_p"].to_numpy() - 1.7) / 0.25).astype(int), 0, 7)
    sub["_cell"] = ((kg * 20 + kb) * 25 + km) * 10 + kp

    counts = sub.groupby("_cell")[x_col].transform("count")
    sub = sub[counts >= 2].copy()
    n_eff = len(sub)
    k_cells = int(sub["_cell"].nunique())
    dx = sub[x_col].to_numpy(dtype=float) - sub.groupby("_cell")[x_col].transform("mean").to_numpy(dtype=float)
    dy = sub[y_col].to_numpy(dtype=float) - sub.groupby("_cell")[y_col].transform("mean").to_numpy(dtype=float)

    den = float(np.sum(dx * dx))
    beta = float(np.sum(dx * dy) / den)
    resid = dy - beta * dx
    dof = n_eff - k_cells - 1
    se_ols = float(np.sqrt((np.sum(resid ** 2) / dof) / den))
    se_hc1 = float(np.sqrt((n_eff / dof) * np.sum((dx * resid) ** 2) / (den ** 2)))
    t_val = float(beta / se_hc1)
    p_val = float(2.0 * stats.t.sf(abs(t_val), dof))
    return {
        "n": int(n_eff),
        "n_cells": k_cells,
        "beta": beta,
        "se": se_hc1,
        "se_ols": se_ols,
        "t": t_val,
        "p": p_val,
    }


def z_diff(r1: dict, r2: dict) -> dict:
    """Two-sample normal z-test comparing OLS slopes r1 and r2."""
    if r1["beta"] is None or r2["beta"] is None:
        return {"diff": None, "se": None, "z": None, "p": None}
    diff = r1["beta"] - r2["beta"]
    se = float(np.hypot(r1["se"], r2["se"]))
    z = float(diff / se)
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {"diff": float(diff), "se": se, "z": z, "p": p}


def apply_ms_cmd_cut(df: pd.DataFrame) -> pd.Series:
    """Unified main-sequence color-magnitude selection excluding the red-giant branch."""
    return (
        df["bp_rp"].between(0.50, 3.00)
        & (df["mg"] > 2.8 * df["bp_rp"] + 0.5)
        & (df["mg"] < 13.5)
        & (df["parallax"] > 0.2)
    )


def bootstrap_median_ci(vals: np.ndarray, rng: np.random.Generator, n_boot: int = 2000) -> tuple[float, float, float]:
    """Return (median, p16, p84) via bootstrap resampling."""
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return (np.nan, np.nan, np.nan)
    med = float(np.median(v))
    if len(v) < 5:
        return (med, med, med)
    idx = rng.integers(0, len(v), size=(n_boot, len(v)))
    meds = np.median(v[idx], axis=1)
    lo, hi = np.percentile(meds, [16.0, 84.0])
    return (med, float(lo), float(hi))


def binned_rel_amp(
    df: pd.DataFrame,
    amp_col: str,
    edges: np.ndarray,
    rng: np.random.Generator,
) -> dict:
    """Compute binned median spot amplitude normalized to the overall sample median."""
    ref_med = float(df[amp_col].median())
    xs, ys, los, his, ns = [], [], [], [], []
    for lo_e, hi_e in zip(edges[:-1], edges[1:]):
        sub = df[(df["sini"] >= lo_e) & (df["sini"] < hi_e)]
        if len(sub) < 6:
            continue
        m, m16, m84 = bootstrap_median_ci(sub[amp_col].to_numpy() / ref_med, rng)
        xs.append(float(sub["sini"].median()))
        ys.append(m)
        los.append(m - m16)
        his.append(m84 - m)
        ns.append(int(len(sub)))
    return {"x": xs, "y": ys, "err_lo": los, "err_hi": his, "n": ns, "ref_median": ref_med}


def illustrative_spot_curve() -> dict:
    """
    Illustrative limb-darkened single-spot reference curve (u = 0.65, lambda = 20 deg,
    psi = 0 deg) for qualitative visual guidance in Panel (a) only. Not used for
    quantitative obliquity inversion because multi-spot latitudes, noise floors,
    and catalog detection truncation are degenerate with psi.
    """
    phis = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)[None, :]

    def geom_amp(i_star: np.ndarray, lam_deg: float = 20.0, u_ld: float = 0.65) -> np.ndarray:
        lam = np.radians(lam_deg)
        si = np.sin(i_star)[:, None]
        ci = np.cos(i_star)[:, None]
        mu = si * np.cos(lam) * np.cos(phis) + ci * np.sin(lam)
        vis = np.clip(mu, 0.0, None)
        drop = vis * (1.0 - u_ld * (1.0 - vis))
        return drop.max(axis=1) - drop.min(axis=1)

    sini_grid = np.linspace(0.20, 0.995, 80)
    i_grid = np.arcsin(sini_grid)
    g_grid = geom_amp(i_grid, lam_deg=20.0)
    g_ref = float(geom_amp(np.array([np.arcsin(np.sqrt(3.0) / 2.0)]), lam_deg=20.0)[0])
    return {
        "note": "Qualitative single-spot reference (u=0.65, lambda=20 deg, psi=0 deg); not an obliquity inversion.",
        "sini": [round(float(x), 4) for x in sini_grid],
        "rel_amp": [round(float(np.sqrt(g ** 2 + 0.03 ** 2) / np.sqrt(g_ref ** 2 + 0.03 ** 2)), 4) for g in g_grid],
    }


def main() -> None:
    rng = np.random.default_rng(2026)

    # ------------------------------------------------------------------
    # 1. Load catalogs
    # ------------------------------------------------------------------
    ms_raw = pd.read_csv(DATA_DIR / "gaia_dr4_ms_spin_orbit.csv.gz", low_memory=False)
    kep_raw = pd.read_csv(DATA_DIR / "kepler_gaia_dr4_spin_orbit.csv", low_memory=False)
    wdc_raw = pd.read_csv(DATA_DIR / "wd_ms_post_mt_spin_orbit.csv", low_memory=False)
    sub_raw = pd.read_csv(DATA_DIR / "substellar_vlm_spin_orbit.csv", low_memory=False)

    for d in (ms_raw, kep_raw, wdc_raw, sub_raw):
        d["sini"] = np.sin(np.radians(pd.to_numeric(d["inclination"], errors="coerce")))
        d["mg"] = (
            pd.to_numeric(d["phot_g_mean_mag"], errors="coerce")
            + 5.0 * np.log10(pd.to_numeric(d["parallax"], errors="coerce").clip(lower=1e-6))
            - 10.0
        )
        d["log_p"] = np.log10(pd.to_numeric(d["period"], errors="coerce").clip(lower=1e-3))
        d["log_a0"] = np.log10(pd.to_numeric(d["semi_major_axis"], errors="coerce").clip(lower=1e-4))
        d["log_sig"] = np.log10(pd.to_numeric(d["significance"], errors="coerce").clip(lower=1.0))
        d["is_eb"] = d["is_eb"].astype(bool) if "is_eb" in d.columns else False

    for d in (ms_raw, wdc_raw, sub_raw):
        d["log_act"] = np.log10(pd.to_numeric(d["max_activity_index_g"], errors="coerce").clip(lower=1e-6))
        d["log_prot"] = np.log10(pd.to_numeric(d["best_rotation_period"], errors="coerce").clip(lower=1e-3))

    kep_raw["log_sph"] = np.log10(pd.to_numeric(kep_raw["Sph"], errors="coerce").clip(lower=1.0))
    kep_raw["log_prot"] = np.log10(pd.to_numeric(kep_raw["Prot"], errors="coerce").clip(lower=0.05))

    for band in ("g", "bp", "rp"):
        wdc_raw[f"log_sig_{band}"] = np.log10(
            pd.to_numeric(wdc_raw[f"sigma_{band}_epoch"], errors="coerce").clip(lower=1e-6)
        )
    wdc_raw["log_vbroad"] = np.log10(pd.to_numeric(wdc_raw["vbroad"], errors="coerce").clip(lower=1e-3))

    c_raw = ["sini"]
    c_astro = ["sini", "bp_rp", "mg", "phot_g_mean_mag", "log_p"]
    c_astro_ie = ["sini", "bp_rp", "mg", "phot_g_mean_mag", "log_p", "inclination_error"]
    c_astro_wp = ["sini", "bp_rp", "mg", "phot_g_mean_mag", "log_p", "log_prot"]
    c_full = ["sini", "bp_rp", "mg", "phot_g_mean_mag", "log_p", "inclination_error", "log_a0", "log_sig"]

    summary = {"counts": {}, "gaia_ms": {}, "kepler": {}, "wd_ms": {}, "substellar_vlm": {}}

    # ------------------------------------------------------------------
    # 2. Gaia DR4 MS+MS Primary Analysis & Red-Team Suite
    # ------------------------------------------------------------------
    ms_clean_mask = (
        ms_raw["solution_type"].isin(["Orbital", "AstroSpectroSB1"])
        & (~ms_raw["is_eb"])
        & (ms_raw["period"] > 50.0)
        & (ms_raw["inclination_error"] < 12.0)
        & apply_ms_cmd_cut(ms_raw)
        & (ms_raw["max_activity_index_g"] > 0)
        & (ms_raw["best_rotation_period"] > 0)
    )
    ms = ms_raw[ms_clean_mask].copy()
    orb = ms[ms["solution_type"] == "Orbital"].copy()
    asb = ms[ms["solution_type"] == "AstroSpectroSB1"].copy()

    n_eb_removed_ms = int(
        (
            ms_raw["solution_type"].isin(["Orbital", "AstroSpectroSB1"])
            & ms_raw["is_eb"]
            & (ms_raw["period"] > 50.0)
            & (ms_raw["inclination_error"] < 12.0)
            & apply_ms_cmd_cut(ms_raw)
        ).sum()
    )

    summary["counts"] = {
        "gaia_rot_x_nss_unique_total": int(len(ms_raw)),
        "gaia_ms_clean_eb_removed": n_eb_removed_ms,
        "gaia_ms_clean_total": int(len(ms)),
        "gaia_ms_clean_orbital": int(len(orb)),
        "gaia_ms_clean_asb": int(len(asb)),
        "kepler_matched_total": int(len(kep_raw)),
        "wd_ms_unique_strict_total": int(len(wdc_raw)),
        "wd_ms_eb_flagged": int(wdc_raw["is_eb"].sum()),
        "substellar_vlm_unique_total": int(len(sub_raw)),
    }

    for lbl, d in [
        ("all_ms", ms),
        ("orbital", orb),
        ("asb", asb),
        ("asb_50_300d", asb[asb["period"] <= 300.0]),
    ]:
        entry = {
            "raw": ols_fit(d, "log_act", c_raw),
            "astro": ols_fit(d, "log_act", c_astro),
            "astro_with_ie": ols_fit(d, "log_act", c_astro_ie),
            "astro_with_prot": ols_fit(d, "log_act", c_astro_wp),
            "full_with_ie_a0_sig": ols_fit(d, "log_act", c_full),
        }
        if lbl in ("all_ms", "orbital"):
            entry["fe_4d_nonlinear"] = fe_4d_fit(d, "log_act", "sini")
        summary["gaia_ms"][lbl] = entry

    # Astrometric inclination selection diagnostics
    summary["gaia_ms"]["selection_diagnostics"] = {
        "frac_sini_lt_0p50": float((ms["sini"] < 0.50).mean()),
        "isotropic_frac_sini_lt_0p50": float(1.0 - np.sqrt(1.0 - 0.50 ** 2)),
        "corr_sini_ie": float(ms["sini"].corr(ms["inclination_error"])),
        "corr_sini_g": float(ms["sini"].corr(ms["phot_g_mean_mag"])),
        "corr_sini_log_a0": float(ms["sini"].corr(ms["log_a0"])),
        "corr_sini_log_sig": float(ms["sini"].corr(ms["log_sig"])),
        "corr_ecc_log_p": float(orb["eccentricity"].corr(orb["log_p"])),
    }

    # Period bins (Orbital)
    p_bins = [(50, 200), (200, 600), (600, 1400), (1400, 3500)]
    summary["gaia_ms"]["orbital_period_bins"] = []
    for lo, hi in p_bins:
        sub = orb[(orb["period"] >= lo) & (orb["period"] < hi)]
        summary["gaia_ms"]["orbital_period_bins"].append({
            "p_lo": lo,
            "p_hi": hi,
            "astro": ols_fit(sub, "log_act", c_astro),
            "fe_4d": fe_4d_fit(sub, "log_act", "sini"),
        })

    # Eccentricity bins + joint continuous sin(i)*e + sin(i)*log(P) + ie interaction
    e_bins = [(0.00, 0.10), (0.10, 0.25), (0.25, 0.45), (0.45, 0.65), (0.65, 1.00)]
    summary["gaia_ms"]["orbital_ecc_bins"] = []
    for lo, hi in e_bins:
        sub = orb[(orb["eccentricity"] >= lo) & (orb["eccentricity"] < hi)]
        summary["gaia_ms"]["orbital_ecc_bins"].append({
            "e_lo": lo,
            "e_hi": hi,
            "e_med": float(sub["eccentricity"].median()),
            "astro": ols_fit(sub, "log_act", c_astro),
            "fe_4d": fe_4d_fit(sub, "log_act", "sini"),
        })

    orb_int = orb.copy()
    orb_int["sini_x_e"] = orb_int["sini"] * orb_int["eccentricity"]
    orb_int["sini_x_logp"] = orb_int["sini"] * orb_int["log_p"]
    summary["gaia_ms"]["orbital_interactions"] = {
        "sini_x_e_astro": ols_fit(
            orb_int, "log_act", ["sini_x_e", "sini", "eccentricity", "bp_rp", "mg", "phot_g_mean_mag", "log_p"]
        ),
        "sini_x_e_joint_with_logp_ie": ols_fit(
            orb_int,
            "log_act",
            ["sini_x_e", "sini_x_logp", "sini", "eccentricity", "bp_rp", "mg", "phot_g_mean_mag", "log_p", "inclination_error"],
        ),
        "sini_x_logp_joint_with_e_ie": ols_fit(
            orb_int,
            "log_act",
            ["sini_x_logp", "sini_x_e", "sini", "eccentricity", "bp_rp", "mg", "phot_g_mean_mag", "log_p", "inclination_error"],
        ),
        "low_vs_high_e_z": z_diff(
            summary["gaia_ms"]["orbital_ecc_bins"][0]["astro"],
            summary["gaia_ms"]["orbital_ecc_bins"][-1]["astro"],
        ),
        "low_vs_high_e_fe_z": z_diff(
            summary["gaia_ms"]["orbital_ecc_bins"][0]["fe_4d"],
            summary["gaia_ms"]["orbital_ecc_bins"][-1]["fe_4d"],
        ),
    }

    # Red-team controls on Gaia MS+MS
    giants = ms_raw[
        ms_raw["solution_type"].isin(["Orbital", "AstroSpectroSB1"])
        & (~ms_raw["is_eb"])
        & (ms_raw["period"] > 50.0)
        & (ms_raw["inclination_error"] < 12.0)
        & (ms_raw["bp_rp"].between(0.80, 2.20))
        & (ms_raw["mg"] < 2.8 * ms_raw["bp_rp"] + 0.0)
        & (ms_raw["mg"] > -3.0)
        & (ms_raw["max_activity_index_g"] > 0)
    ]
    summary["gaia_ms"]["red_team"] = {
        "exclude_edge_on_i_lt_74": ols_fit(orb[orb["sini"] < 0.96], "log_act", c_astro),
        "exclude_edge_on_i_lt_74_fe": fe_4d_fit(orb[orb["sini"] < 0.96], "log_act", "sini"),
        "small_wobble_a0_0p1_1p5_mas": ols_fit(orb[orb["semi_major_axis"].between(0.1, 1.5)], "log_act", c_astro),
        "giants_control": ols_fit(giants, "log_act", c_astro),
        "g_mag_bins": [
            {
                "g_lo": lo,
                "g_hi": hi,
                "astro": ols_fit(orb[(orb["phot_g_mean_mag"] >= lo) & (orb["phot_g_mean_mag"] < hi)], "log_act", c_astro),
            }
            for lo, hi in [(7.0, 12.0), (12.0, 14.0), (14.0, 16.0), (16.0, 18.5)]
        ],
        "color_bins": [
            {
                "label": lbl,
                "c_lo": lo,
                "c_hi": hi,
                "astro": ols_fit(orb[(orb["bp_rp"] >= lo) & (orb["bp_rp"] < hi)], "log_act", c_astro),
            }
            for lbl, lo, hi in [("F/early-G", 0.50, 0.85), ("G", 0.85, 1.15), ("K", 1.15, 1.80), ("M", 1.80, 3.00)]
        ],
    }

    # ------------------------------------------------------------------
    # 3. Independent Multi-Spacecraft Confirmation: NASA Kepler (Santos+2021)
    # ------------------------------------------------------------------
    kc = kep_raw[
        kep_raw["solution_type"].isin(["Orbital", "AstroSpectroSB1"])
        & (~kep_raw["is_eb"])
        & (kep_raw["period"] > 50.0)
        & (kep_raw["inclination_error"] < 12.0)
        & apply_ms_cmd_cut(kep_raw)
        & (kep_raw["Sph"] > 0)
        & (kep_raw["Prot"] > 0)
    ].copy()
    summary["counts"]["kepler_ms_clean"] = int(len(kc))

    for lbl, sub in [
        ("all_p_gt_50", kc),
        ("all_sini_lt_0p96", kc[kc["sini"] < 0.96]),
        ("all_sini_lt_0p90", kc[kc["sini"] < 0.90]),
        ("p_50_400", kc[kc["period"] <= 400.0]),
        ("p_50_400_sini_lt_0p96", kc[(kc["period"] <= 400.0) & (kc["sini"] < 0.96)]),
        ("p_50_400_sini_ge_0p50", kc[(kc["period"] <= 400.0) & (kc["sini"] >= 0.50)]),
        ("p_gt_400", kc[kc["period"] > 400.0]),
        ("e_lt_0p25", kc[kc["eccentricity"] < 0.25]),
        ("e_ge_0p45", kc[kc["eccentricity"] >= 0.45]),
        ("g_lt_14", kc[kc["phot_g_mean_mag"] < 14.0]),
        ("g_ge_14", kc[kc["phot_g_mean_mag"] >= 14.0]),
    ]:
        summary["kepler"][lbl] = {
            "raw": ols_fit(sub, "log_sph", c_raw),
            "astro": ols_fit(sub, "log_sph", c_astro),
            "astro_with_prot": ols_fit(sub, "log_sph", c_astro_wp),
            "e_med": float(sub["eccentricity"].median()) if len(sub) else None,
        }

    for lbl, sub in [("p_50_400", kc[kc["period"] <= 400.0]), ("all", kc)]:
        edge = sub[sub["sini"] >= 0.85]["Sph"].to_numpy()
        face = sub[sub["sini"] < 0.50]["Sph"].to_numpy()
        mw = stats.mannwhitneyu(edge, face, alternative="greater")
        summary["kepler"][f"edge_vs_face_{lbl}"] = {
            "n_edge": int(len(edge)),
            "n_face": int(len(face)),
            "med_sph_edge_ppm": float(np.median(edge)),
            "med_sph_face_ppm": float(np.median(face)),
            "ratio": float(np.median(edge) / np.median(face)),
            "mw_p_one_sided": float(mw.pvalue),
        }

    ov = kep_raw[
        kep_raw["gaia_max_act_g"].notna()
        & (kep_raw["gaia_max_act_g"] > 0)
        & (kep_raw["Sph"] > 0)
        & (kep_raw["Prot"] > 0)
        & (~kep_raw["is_eb"])
    ].copy()
    ov_clean = ov[ov["source_id"].isin(set(kc["source_id"]))].copy()
    sp_ov_all = stats.spearmanr(ov["Sph"], ov["gaia_max_act_g"])
    sp_ov_clean = stats.spearmanr(ov_clean["Sph"], ov_clean["gaia_max_act_g"])
    ratio_p = ov["gaia_prot"] / ov["Prot"]
    p_match = (
        np.abs(ratio_p - 1.0) < 0.10
    ) | (np.abs(ratio_p - 2.0) < 0.20) | (np.abs(ratio_p - 0.5) < 0.05)
    summary["kepler"]["gaia_overlap_validation"] = {
        "n_all_overlap": int(len(ov)),
        "spearman_rho_all": float(sp_ov_all.statistic),
        "spearman_p_all": float(sp_ov_all.pvalue),
        "n_clean_ms_overlap": int(len(ov_clean)),
        "spearman_rho_clean": float(sp_ov_clean.statistic),
        "spearman_p_clean": float(sp_ov_clean.pvalue),
        "prot_harmonic_match_frac": float(p_match.mean()),
    }

    # ------------------------------------------------------------------
    # 4. Post-Mass-Transfer WD+MS Binaries (with full leverage & null checks)
    # ------------------------------------------------------------------
    wdc_ast = wdc_raw[
        wdc_raw["solution_type"].isin(["Orbital", "AstroSpectroSB1"]) & (~wdc_raw["is_eb"])
    ].copy()
    wdc_all_ast = wdc_raw[
        wdc_raw["solution_type"].isin(["Orbital", "AstroSpectroSB1", "OrbitalAlternative"])
        & (~wdc_raw["is_eb"])
    ].copy()
    wd_ids_all = set(wdc_raw["source_id"])

    wd_rot = wdc_ast[
        wdc_ast["max_activity_index_g"].notna()
        & (wdc_ast["max_activity_index_g"] > 0)
        & (wdc_ast["period"] > 200.0)
        & (wdc_ast["inclination_error"] < 12.0)
        & apply_ms_cmd_cut(wdc_ast)
    ].copy()

    ms_m = ms[
        (~ms["source_id"].isin(wd_ids_all))
        & (ms["phot_g_mean_mag"] < 13.5)
        & (ms["period"].between(200.0, 2500.0))
    ].copy()
    ms_m_fast_c = ms_m[(ms_m["best_rotation_period"] < 10.0) & (ms_m["eccentricity"] < 0.08)].copy()
    wd_m_c = wd_rot[(wd_rot["phot_g_mean_mag"] < 13.5) & (wd_rot["period"].between(200.0, 2500.0)) & (wd_rot["eccentricity"] < 0.08)]
    wd_m_e = wd_rot[(wd_rot["phot_g_mean_mag"] < 13.5) & (wd_rot["period"].between(200.0, 2500.0)) & (wd_rot["eccentricity"] > 0.15)]
    wd_faint_c = wd_rot[(wd_rot["phot_g_mean_mag"] >= 13.5) & (wd_rot["period"].between(200.0, 2500.0)) & (wd_rot["eccentricity"] < 0.08)]

    summary["wd_ms"]["sample_meta"] = {
        "unique_strict_total": int(len(wdc_raw)),
        "unique_orbital_asb": int(len(wdc_ast)),
        "unique_all_astrometric": int(len(wdc_all_ast)),
        "eb_count": int(wdc_raw["is_eb"].sum()),
        "c_bright_max": float(wdc_raw["c_bright"].max()),
        "c_bright_median": float(wdc_raw["c_bright"].median()),
        "rot_clean_p_gt_200": int(len(wd_rot)),
    }

    # Activity rejuvenation & matched G<13.5 comparison (including leave-2-out & sini>=0.50 sensitivity)
    matched_dict = {}
    for lbl, sub in [
        ("ms_all", ms_m),
        ("ms_fast_circ_e_lt_0p08", ms_m_fast_c),
        ("wd_circ_e_lt_0p08", wd_m_c),
        ("wd_circ_e_lt_0p08_drop2_sini_ge_0p10", wd_m_c[wd_m_c["sini"] >= 0.10]),
        ("wd_circ_e_lt_0p08_sini_ge_0p50", wd_m_c[wd_m_c["sini"] >= 0.50]),
        ("wd_faint_g_ge_13p5_circ_e_lt_0p08", wd_faint_c),
        ("wd_ecc_e_gt_0p15", wd_m_e),
    ]:
        matched_dict[lbl] = {
            "median_act": float(sub["max_activity_index_g"].median()),
            "n_sini_lt_0p50": int((sub["sini"] < 0.50).sum()),
            "astro": ols_fit(sub, "log_act", c_astro),
        }
    mw_act_rejuv = stats.mannwhitneyu(
        wd_m_c["max_activity_index_g"], ms_m["max_activity_index_g"], alternative="greater"
    )
    mw_act_rejuv_ecc = stats.mannwhitneyu(
        wd_m_e["max_activity_index_g"], ms_m["max_activity_index_g"], alternative="greater"
    )
    matched_dict["comparisons"] = {
        "wd_circ_vs_ms_all": z_diff(matched_dict["wd_circ_e_lt_0p08"]["astro"], matched_dict["ms_all"]["astro"]),
        "wd_circ_vs_wd_ecc": z_diff(matched_dict["wd_circ_e_lt_0p08"]["astro"], matched_dict["wd_ecc_e_gt_0p15"]["astro"]),
        "wd_circ_drop2_vs_wd_ecc": z_diff(
            matched_dict["wd_circ_e_lt_0p08_drop2_sini_ge_0p10"]["astro"], matched_dict["wd_ecc_e_gt_0p15"]["astro"]
        ),
        "wd_circ_drop2_vs_ms_fast_circ": z_diff(
            matched_dict["wd_circ_e_lt_0p08_drop2_sini_ge_0p10"]["astro"], matched_dict["ms_fast_circ_e_lt_0p08"]["astro"]
        ),
        "activity_rejuv_ratio_circ": float(matched_dict["wd_circ_e_lt_0p08"]["median_act"] / matched_dict["ms_all"]["median_act"]),
        "activity_rejuv_mw_p_circ": float(mw_act_rejuv.pvalue),
        "activity_rejuv_ratio_ecc": float(matched_dict["wd_ecc_e_gt_0p15"]["median_act"] / matched_dict["ms_all"]["median_act"]),
        "activity_rejuv_mw_p_ecc": float(mw_act_rejuv_ecc.pvalue),
    }
    summary["wd_ms"]["matched_g_lt_13p5_p_200_2500"] = matched_dict

    # All-G WD+MS (P > 200 d) + leverage sensitivity
    allg_dict = {}
    for lbl, sub in [
        ("all_e", wd_rot),
        ("circ_e_lt_0p08", wd_rot[wd_rot["eccentricity"] < 0.08]),
        ("ecc_e_gt_0p15", wd_rot[wd_rot["eccentricity"] > 0.15]),
        ("low_mass_0p45_0p56_circ", wd_rot[(wd_rot["m2_msun"].between(0.45, 0.56)) & (wd_rot["eccentricity"] < 0.08)]),
        (
            "low_mass_0p45_0p56_circ_drop2",
            wd_rot[(wd_rot["m2_msun"].between(0.45, 0.56)) & (wd_rot["eccentricity"] < 0.08) & (wd_rot["sini"] >= 0.10)],
        ),
        ("co_gt_0p56_circ", wd_rot[(wd_rot["m2_msun"] > 0.56) & (wd_rot["eccentricity"] < 0.08)]),
    ]:
        sp = stats.spearmanr(sub["sini"], sub["max_activity_index_g"])
        allg_dict[lbl] = {
            "median_act": float(sub["max_activity_index_g"].median()),
            "n_sini_lt_0p50": int((sub["sini"] < 0.50).sum()),
            "astro": ols_fit(sub, "log_act", c_astro),
            "spearman_rho": float(sp.statistic),
            "spearman_p": float(sp.pvalue),
        }
    allg_dict["circ_vs_ecc_all_g_z"] = z_diff(
        allg_dict["circ_e_lt_0p08"]["astro"], allg_dict["ecc_e_gt_0p15"]["astro"]
    )
    allg_dict["low_mass_vs_co_z"] = z_diff(
        allg_dict["low_mass_0p45_0p56_circ"]["astro"], allg_dict["co_gt_0p56_circ"]["astro"]
    )
    summary["wd_ms"]["all_g_p_gt_200"] = allg_dict

    # Selection-free raw Gaia epoch photometric RMS (G, BP, RP) across ALL WD+MS
    wd_rms = wdc_ast[
        (wdc_ast["period"] > 200.0)
        & (wdc_ast["inclination_error"] < 12.0)
        & apply_ms_cmd_cut(wdc_ast)
        & (wdc_ast["sigma_g_epoch"] > 0)
    ].copy()
    rms_circ_g = ols_fit(wd_rms[wd_rms["eccentricity"] < 0.08], "log_sig_g", c_astro)
    rms_ecc_g = ols_fit(wd_rms[wd_rms["eccentricity"] > 0.15], "log_sig_g", c_astro)
    summary["wd_ms"]["raw_epoch_rms_all_wd"] = {
        "n_total": int(len(wd_rms)),
        "all_e_G": ols_fit(wd_rms, "log_sig_g", c_astro),
        "circ_e_lt_0p08": {
            "G": rms_circ_g,
            "BP": ols_fit(wd_rms[wd_rms["eccentricity"] < 0.08], "log_sig_bp", c_astro),
            "RP": ols_fit(wd_rms[wd_rms["eccentricity"] < 0.08], "log_sig_rp", c_astro),
        },
        "ecc_e_gt_0p15": {
            "G": rms_ecc_g,
            "BP": ols_fit(wd_rms[wd_rms["eccentricity"] > 0.15], "log_sig_bp", c_astro),
            "RP": ols_fit(wd_rms[wd_rms["eccentricity"] > 0.15], "log_sig_rp", c_astro),
        },
        "circ_vs_ecc_G_z": z_diff(rms_circ_g, rms_ecc_g),
    }

    # Independent RVS vbroad check inside WD+MS catalog (cool-star broadening floor control)
    wd_vb = wdc_ast[
        wdc_ast["vbroad"].notna()
        & (wdc_ast["vbroad"] > 0)
        & (wdc_ast["period"] > 200.0)
        & (wdc_ast["inclination_error"] < 12.0)
        & apply_ms_cmd_cut(wdc_ast)
    ].copy()
    summary["wd_ms"]["rvs_vbroad_check"] = {
        "all_p_gt_200": ols_fit(wd_vb, "log_vbroad", c_astro),
        "circ_e_lt_0p08": ols_fit(wd_vb[wd_vb["eccentricity"] < 0.08], "log_vbroad", c_astro),
        "ecc_e_gt_0p15": ols_fit(wd_vb[wd_vb["eccentricity"] > 0.15], "log_vbroad", c_astro),
    }

    # WD+MS Mass-Eccentricity Law (P=1100-2600 d vs P=450-1000 d) + astrometric selection checks
    me_dict = {}
    for lbl, pl, ph in [("p_450_1000", 450.0, 1000.0), ("p_1100_2600", 1100.0, 2600.0)]:
        sub = wdc_ast[wdc_ast["period"].between(pl, ph) & wdc_ast["m2_msun"].between(0.35, 1.30)]
        s_sol = sub[sub["mg"].between(4.0, 6.2)]
        s_k = sub[sub["mg"].between(6.2, 8.5)]
        sp_all = stats.spearmanr(sub["m2_msun"], sub["eccentricity"])
        sp_sol = stats.spearmanr(s_sol["m2_msun"], s_sol["eccentricity"])
        sp_k = stats.spearmanr(s_k["m2_msun"], s_k["eccentricity"])
        me_dict[lbl] = {
            "all": {"n": int(len(sub)), "rho": float(sp_all.statistic), "p": float(sp_all.pvalue), "med_e": float(sub["eccentricity"].median())},
            "solar_mg_4_6p2": {"n": int(len(s_sol)), "rho": float(sp_sol.statistic), "p": float(sp_sol.pvalue)},
            "kdwarf_mg_6p2_8p5": {"n": int(len(s_k)), "rho": float(sp_k.statistic), "p": float(sp_k.pvalue)},
        }
    sub_sol_long = wdc_ast[
        wdc_ast["period"].between(1100.0, 2600.0) & wdc_ast["m2_msun"].between(0.35, 1.30) & wdc_ast["mg"].between(4.0, 6.2)
    ]
    me_robust = {}
    for lbl, s_chk in [
        ("sig_gt_50", sub_sol_long[sub_sol_long["significance"] > 50.0]),
        ("a0_gt_3mas", sub_sol_long[sub_sol_long["semi_major_axis"] > 3.0]),
        ("sub_baseline_1100_1800d", sub_sol_long[sub_sol_long["period"] <= 1800.0]),
        ("m2_0p45_0p75", sub_sol_long[sub_sol_long["m2_msun"].between(0.45, 0.75)]),
    ]:
        sp_c = stats.spearmanr(s_chk["m2_msun"], s_chk["eccentricity"])
        me_robust[lbl] = {"n": int(len(s_chk)), "rho": float(sp_c.statistic), "p": float(sp_c.pvalue)}
    me_dict["solar_selection_robustness"] = me_robust
    summary["wd_ms"]["mass_eccentricity_law"] = me_dict

    # ------------------------------------------------------------------
    # 5. Substellar & VLM Companion Architecture (< 350 M_Jup)
    # ------------------------------------------------------------------
    sub_c = sub_raw[
        sub_raw["solution_type"].isin(["Orbital", "AstroSpectroSB1"])
        & (~sub_raw["is_eb"])
        & (sub_raw["period"] > 50.0)
        & (sub_raw["inclination_error"] < 12.0)
        & apply_ms_cmd_cut(sub_raw)
        & (sub_raw["max_activity_index_g"] > 0)
    ].copy()
    for lbl, lo, hi, pdk in [
        ("planets_lt_23p1_mjup", 0.0, 23.1, 0.80),
        ("brown_dwarfs_23p1_80_mjup", 23.1, 80.0, 0.80),
        ("vlm_stars_80_350_mjup", 80.0, 350.0, 0.0),
    ]:
        s = sub_c[(sub_c["m2_dark"] >= lo) & (sub_c["m2_dark"] < hi) & (sub_c["p_dark"] >= pdk)]
        summary["substellar_vlm"][lbl] = {
            "n_sini_lt_0p50": int((s["sini"] < 0.50).sum()),
            "raw": ols_fit(s, "log_act", c_raw),
            "astro": ols_fit(s, "log_act", c_astro),
        }

    # ------------------------------------------------------------------
    # 6. Illustrative Limb-Darkened Reference Curve
    # ------------------------------------------------------------------
    spot_ref = illustrative_spot_curve()
    summary["illustrative_spot_curve"] = spot_ref

    json_path = DATA_DIR / "spin_orbit_summary_stats.json"
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"Saved summary statistics to {json_path}")

    # ------------------------------------------------------------------
    # 7. Render Publication-Grade 4-Panel Figure (rnaas_figure1.{pdf,png})
    # ------------------------------------------------------------------
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 9.5,
        "axes.labelsize": 10.5,
        "axes.titlesize": 11.0,
        "axes.titleweight": "bold",
        "xtick.labelsize": 9.0,
        "ytick.labelsize": 9.0,
        "legend.fontsize": 8.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    C_NAVY = "#1B3B6F"
    C_TEAL = "#008080"
    C_CRIMSON = "#C02942"
    C_AMBER = "#D97706"
    C_SLATE = "#64748B"
    C_PURPLE = "#6D28D9"

    fig, axes = plt.subplots(2, 2, figsize=(14.4, 9.6), dpi=300)
    fig.subplots_adjust(left=0.185, right=0.975, top=0.945, bottom=0.072, wspace=0.28, hspace=0.31)

    # ---- Panel (a): Multi-Spacecraft Geometric Validation ----
    ax = axes[0, 0]
    edges_fine = np.array([0.0, 0.45, 0.65, 0.80, 0.90, 0.96, 1.001])
    edges_coarse = np.array([0.0, 0.55, 0.78, 0.91, 1.001])

    b_orb = binned_rel_amp(orb, "max_activity_index_g", edges_fine, rng)
    b_kep = binned_rel_amp(kc[kc["period"] <= 400.0], "Sph", edges_coarse, rng)
    b_wd_all = binned_rel_amp(wd_rot, "max_activity_index_g", edges_coarse, rng)

    ax.axhline(1.0, color="#CBD5E1", ls=":", lw=1.1, zorder=0)
    ax.plot(
        spot_ref["sini"],
        spot_ref["rel_amp"],
        color="#334155",
        ls="--",
        lw=1.35,
        alpha=0.75,
        label=r"Illustrative single spot ($\psi=0^\circ, \lambda=20^\circ$)",
        zorder=1,
    )
    ax.errorbar(
        b_kep["x"], b_kep["y"], yerr=[b_kep["err_lo"], b_kep["err_hi"]],
        fmt="s-", color=C_TEAL, ms=6.2, lw=1.8, capsize=3, zorder=5,
        label=f"Kepler $S_{{\\mathrm{{ph}}}}$ ($50$–$400$ d, $N={len(kc[kc['period']<=400]):,}$)",
    )
    ax.errorbar(
        b_wd_all["x"], b_wd_all["y"], yerr=[b_wd_all["err_lo"], b_wd_all["err_hi"]],
        fmt="D-", color=C_CRIMSON, ms=6.0, lw=1.8, capsize=3, zorder=6,
        label=f"Gaia WD+MS all-$e$ ($P>200$ d, $N={len(wd_rot):,}$)",
    )
    ax.errorbar(
        b_orb["x"], b_orb["y"], yerr=[b_orb["err_lo"], b_orb["err_hi"]],
        fmt="o-", color=C_NAVY, ms=5.5, lw=1.8, capsize=2.5, zorder=4,
        label=f"Gaia Orbital MS+MS ($N={len(orb):,}$)",
    )

    ax.set_xlim(0.22, 1.02)
    ax.set_ylim(0.34, 1.72)
    ax.set_xlabel(r"Astrometric orbital inclination $\sin i_{\mathrm{orb}}$")
    ax.set_ylabel(r"Relative median spot amplitude $A / \mathrm{med}(A)$")
    ax.set_title("(a) Multi-Spacecraft Photometric Spin–Orbit Tomography", loc="left", pad=8)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#E2E8F0", fontsize=8.0)
    ax.text(
        0.97, 0.06,
        f"Overlap ($N={summary['kepler']['gaia_overlap_validation']['n_all_overlap']}$): "
        f"$\\rho(S_{{\\mathrm{{ph}}}}, A_G) = +{summary['kepler']['gaia_overlap_validation']['spearman_rho_all']:.2f}$",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=8.4,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8FAFC", ec="#CBD5E1"),
    )

    # ---- Panel (b): Universal Eccentricity-Obliquity Law ----
    ax = axes[0, 1]
    ax.axhline(0.0, color="#94A3B8", ls=":", lw=1.1, zorder=0)

    ex = [b["e_med"] for b in summary["gaia_ms"]["orbital_ecc_bins"]]
    ey = [b["fe_4d"]["beta"] for b in summary["gaia_ms"]["orbital_ecc_bins"]]
    ese = [b["fe_4d"]["se"] for b in summary["gaia_ms"]["orbital_ecc_bins"]]

    ax.errorbar(
        ex, ey, yerr=ese, fmt="o-", color=C_NAVY, ms=6.8, lw=2.0, capsize=3.5, zorder=5,
        label=f"Gaia Orbital MS+MS (4D FE, $N={len(orb):,}$)",
    )
    k_lo = summary["kepler"]["e_lt_0p25"]
    k_hi = summary["kepler"]["e_ge_0p45"]
    ax.errorbar(
        [k_lo["e_med"], k_hi["e_med"]],
        [k_lo["astro_with_prot"]["beta"], k_hi["astro_with_prot"]["beta"]],
        yerr=[k_lo["astro_with_prot"]["se"], k_hi["astro_with_prot"]["se"]],
        fmt="s--", color=C_TEAL, ms=6.2, lw=1.5, capsize=3.5, zorder=4,
        label=f"Kepler $S_{{\\mathrm{{ph}}}}$ ($N={len(kc):,}$)",
    )
    wdc_all = allg_dict["circ_e_lt_0p08"]["astro"]
    wde_all = allg_dict["ecc_e_gt_0p15"]["astro"]
    ax.errorbar(
        [float(wd_rot[wd_rot["eccentricity"] < 0.08]["eccentricity"].median()),
         float(wd_rot[wd_rot["eccentricity"] > 0.15]["eccentricity"].median())],
        [wdc_all["beta"], wde_all["beta"]],
        yerr=[wdc_all["se"], wde_all["se"]],
        fmt="D-", color=C_CRIMSON, ms=6.4, lw=1.6, capsize=3.5, zorder=6,
        label=f"Gaia WD+MS all-$G$ ($P>200$ d; $z={allg_dict['circ_vs_ecc_all_g_z']['z']:.2f}$)",
    )

    int_j = summary["gaia_ms"]["orbital_interactions"]["sini_x_e_joint_with_logp_ie"]
    int_p = summary["gaia_ms"]["orbital_interactions"]["sini_x_logp_joint_with_e_ie"]
    ax.text(
        0.97, 0.95,
        f"Joint MS+MS interactions:\n"
        f"$\\sin i \\times e$: $t = {int_j['t']:.2f}$ ($p = {int_j['p']:.1e}$)\n"
        f"$\\sin i \\times \\log P$: $t = {int_p['t']:.2f}$ (null)",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.3,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F8FAFC", ec="#CBD5E1"),
    )
    ax.set_xlim(-0.02, 0.82)
    ax.set_ylim(-0.08, 0.56)
    ax.set_xlabel("Orbital eccentricity $e$")
    ax.set_ylabel(r"Alignment slope $\beta = \partial\log_{10} A / \partial\sin i_{\mathrm{orb}}$")
    ax.set_title("(b) Eccentricity–Obliquity Law (Controlling for $\\sin i \\times \\log P$)", loc="left", pad=8)
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#E2E8F0")

    # ---- Panel (c): Architecture & Red-Team Controls (Forest Plot) ----
    ax = axes[1, 0]
    p_bins_orb = summary["gaia_ms"]["orbital_period_bins"]
    rows = [
        ("Kepler MS ($50$–$400$ d, $S_{\\mathrm{ph}}$)", summary["kepler"]["p_50_400"]["astro_with_prot"], C_TEAL, "s"),
        ("Kepler MS ($>400$ d, $S_{\\mathrm{ph}}$)", summary["kepler"]["p_gt_400"]["astro_with_prot"], "#2FA4A4", "s"),
        ("Gaia MS+MS (4D nonlinear FE)", summary["gaia_ms"]["all_ms"]["fe_4d_nonlinear"], C_NAVY, "o"),
        ("Gaia Orb. MS ($50$–$200$ d)", p_bins_orb[0]["fe_4d"], "#3B6998", "o"),
        ("Gaia Orb. MS ($600$–$1400$ d)", p_bins_orb[2]["fe_4d"], "#5B84B1", "o"),
        ("Gaia Red Giants (null control)", summary["gaia_ms"]["red_team"]["giants_control"], C_SLATE, "^"),
        ("WD+MS all-$G$ circ. ($e<0.08$)", allg_dict["circ_e_lt_0p08"]["astro"], C_CRIMSON, "D"),
        ("WD+MS all-$G$ ecc. ($e>0.15$)", allg_dict["ecc_e_gt_0p15"]["astro"], "#E05A6D", "D"),
        ("WD+MS $G<13.5$ circ. (drop 2 $\\sin i<0.1$)", matched_dict["wd_circ_e_lt_0p08_drop2_sini_ge_0p10"]["astro"], C_AMBER, "d"),
        ("VLM stars ($80$–$350\\,M_{\\mathrm{Jup}}$)", summary["substellar_vlm"]["vlm_stars_80_350_mjup"]["astro"], "#4B5563", "o"),
        ("Brown dwarfs ($23$–$80\\,M_{\\mathrm{Jup}}$)", summary["substellar_vlm"]["brown_dwarfs_23p1_80_mjup"]["astro"], C_PURPLE, "X"),
        ("Cold planets ($<23\\,M_{\\mathrm{Jup}}$, $2$ face-on)", summary["substellar_vlm"]["planets_lt_23p1_mjup"]["astro"], C_AMBER, "P"),
    ]

    ax.axvline(0.0, color="#64748B", ls="--", lw=1.1, zorder=0)
    y_pos = np.arange(len(rows))[::-1]
    for y, (lbl, stat, col, mk) in zip(y_pos, rows):
        ax.errorbar(
            stat["beta"], y, xerr=stat["se"], fmt=mk, color=col, ms=6.2, lw=1.7, capsize=3, zorder=4
        )
        ax.text(0.83, y, f"N={stat['n']:,}", ha="right", va="center", fontsize=8.0, color="#475569")

    ax.axhline(5.5, color="#E2E8F0", lw=0.9)
    ax.axhline(2.5, color="#E2E8F0", lw=0.9)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.3)
    ax.set_xlim(-0.18, 0.86)
    ax.set_ylim(-0.6, 11.7)
    ax.set_xlabel(r"Alignment slope $\beta = \partial\log_{10} A / \partial\sin i_{\mathrm{orb}}$ (HC3 $\pm 1\sigma$)")
    ax.set_title("(c) Spin–Orbit Architecture & Sensitivity Checks", loc="left", pad=8)

    # ---- Panel (d): Post-Mass-Transfer WD+MS Mass-Eccentricity Law ----
    ax = axes[1, 1]
    m_edges = np.array([0.42, 0.50, 0.55, 0.60, 0.66, 0.75, 0.95])

    def plot_me_track(df_in: pd.DataFrame, col: str, mk: str, ls: str, label: str, mfc=None):
        xs, ys, lo_e, hi_e = [], [], [], []
        for lo, hi in zip(m_edges[:-1], m_edges[1:]):
            s = df_in[(df_in["m2_msun"] >= lo) & (df_in["m2_msun"] < hi)]
            if len(s) < 8:
                continue
            med, p16, p84 = bootstrap_median_ci(s["eccentricity"].to_numpy(), rng)
            xs.append(float(s["m2_msun"].median()))
            ys.append(med)
            lo_e.append(med - p16)
            hi_e.append(p84 - med)
        ax.errorbar(
            xs, ys, yerr=[lo_e, hi_e], fmt=f"{mk}{ls}", color=col,
            mfc=mfc if mfc else col, ms=6.2, lw=1.8, capsize=3, label=label, zorder=5,
        )

    wd_long = wdc_ast[wdc_ast["period"].between(1100.0, 2600.0) & wdc_ast["m2_msun"].between(0.35, 1.30)]
    wd_short = wdc_ast[wdc_ast["period"].between(450.0, 1000.0) & wdc_ast["m2_msun"].between(0.35, 1.30)]
    wd_long_sol = wd_long[wd_long["mg"].between(4.0, 6.2)]
    wd_long_k = wd_long[wd_long["mg"].between(6.2, 8.5)]

    ms_p_band = orb[orb["period"].between(1100.0, 2600.0)]["eccentricity"]
    ax.axhline(
        float(ms_p_band.median()), color=C_SLATE, ls=":", lw=1.4,
        label=f"MS+MS median ($1100$–$2600$ d: $e={ms_p_band.median():.2f}$)", zorder=1,
    )

    plot_me_track(
        wd_long_sol, C_CRIMSON, "D", "-",
        f"WD+MS solar ($1100$–$2600$ d, $N={len(wd_long_sol)}$; $\\rho={me_dict['p_1100_2600']['solar_mg_4_6p2']['rho']:+.2f}$)",
    )
    plot_me_track(
        wd_long_k, C_AMBER, "s", "-",
        f"WD+MS K-dwarf ($1100$–$2600$ d, $N={len(wd_long_k)}$; $\\rho={me_dict['p_1100_2600']['kdwarf_mg_6p2_8p5']['rho']:+.2f}$)",
    )
    plot_me_track(
        wd_short, C_NAVY, "o", "--",
        f"WD+MS short ($450$–$1000$ d, $N={len(wd_short)}$; $\\rho={me_dict['p_450_1000']['all']['rho']:+.2f}$)",
        mfc="white",
    )

    ax.set_xlim(0.43, 0.90)
    ax.set_ylim(0.0, 0.44)
    ax.set_xlabel(r"White-dwarf companion mass $M_{\mathrm{WD}}$ ($M_\odot$)")
    ax.set_ylabel(r"Median orbital eccentricity $e$")
    ax.set_title(r"(d) Post-Mass-Transfer WD+MS Mass–Eccentricity Law", loc="left", pad=8)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#E2E8F0", fontsize=7.7)

    pdf_out = FIG_DIR / "rnaas_figure1.pdf"
    png_out = FIG_DIR / "rnaas_figure1.png"
    fig.savefig(pdf_out)
    fig.savefig(png_out, dpi=300)
    plt.close(fig)
    print(f"Rendered {pdf_out} and {png_out}")


if __name__ == "__main__":
    main()

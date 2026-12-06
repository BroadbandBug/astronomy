#!/usr/bin/env python3
"""
Offline statistical analysis, systematic and null control diagnostics, limb-darkened
spot forward model, and 4-panel publication figure generator for Gaia DR4 + NASA Kepler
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
    """Exact OLS regression returning slope, SE, t-stat, and two-sided p-value for x_cols[0]."""
    sub = df[[y_col] + x_cols].replace([np.inf, -np.inf], np.nan).dropna()
    n = len(sub)
    if n <= len(x_cols) + 2:
        return {"n": int(n), "beta": None, "se": None, "t": None, "p": None}
    y = sub[y_col].to_numpy(dtype=float)
    X = np.column_stack([np.ones(n)] + [sub[c].to_numpy(dtype=float) for c in x_cols])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = n - X.shape[1]
    s2 = float(np.sum(resid ** 2)) / dof
    cov = s2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    t_val = float(beta[1] / se[1])
    p_val = float(2.0 * stats.t.sf(abs(t_val), dof))
    return {
        "n": int(n),
        "beta": float(beta[1]),
        "se": float(se[1]),
        "t": t_val,
        "p": p_val,
    }


def z_diff(r1: dict, r2: dict) -> dict:
    """Two-sample normal z-test comparing OLS slopes r1 and r2."""
    if r1["beta"] is None or r2["beta"] is None:
        return {"diff": None, "z": None, "p": None}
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


def forward_spot_model(seed: int = 42, n_mc: int = 50000) -> dict:
    """
    Limb-darkened active-belt starspot modulation forward model.
    Computes d(log10 A)/d(sin i_orb) vs. obliquity psi and relative amplitude
    curve A(sin i_orb)/median(A) for aligned (psi = 0 deg) stars.
    """
    rng = np.random.default_rng(seed)
    cos_io = rng.uniform(0.0, 1.0, n_mc)
    sin_io = np.sqrt(1.0 - cos_io ** 2)
    phis = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)[None, :]

    def geom_amp(i_star: np.ndarray, lam_deg: float = 20.0, u_ld: float = 0.65) -> np.ndarray:
        lam = np.radians(lam_deg)
        si = np.sin(i_star)[:, None]
        ci = np.cos(i_star)[:, None]
        mu = si * np.cos(lam) * np.cos(phis) + ci * np.sin(lam)
        vis = np.clip(mu, 0.0, None)
        drop = vis * (1.0 - u_ld * (1.0 - vis))
        return drop.max(axis=1) - drop.min(axis=1)

    out = {"regimes": {}}
    regimes = [
        ("kepler_low_noise", 0.03, 20.0),
        ("gaia_active_low_noise", 0.08, 20.0),
        ("gaia_quiet_noise_floor", 0.35, 20.0),
    ]
    for name, noise_frac, lam_deg in regimes:
        slopes = {}
        for psi_deg in [0, 15, 30, 45, 60, "isotropic"]:
            if psi_deg == "isotropic":
                i_star = np.arccos(rng.uniform(0.0, 1.0, n_mc))
            else:
                psi = np.radians(float(psi_deg))
                az = rng.uniform(0.0, 2.0 * np.pi, n_mc)
                cos_is = np.clip(cos_io * np.cos(psi) + sin_io * np.sin(psi) * np.cos(az), -1.0, 1.0)
                i_star = np.arccos(np.abs(cos_is))
            g = geom_amp(i_star, lam_deg=lam_deg)
            intr = 10.0 ** rng.normal(0.0, 0.40, n_mc)
            obs = np.sqrt((g * intr) ** 2 + noise_frac ** 2)
            y = np.log10(obs)
            slope = float(np.cov(sin_io, y)[0, 1] / np.var(sin_io))
            slopes[str(psi_deg)] = round(slope, 4)
        out["regimes"][name] = {
            "noise_frac": noise_frac,
            "spot_lat_deg": lam_deg,
            "limb_darkening_u": 0.65,
            "beta_by_psi": slopes,
        }

    # Exact aligned (psi=0) relative-amplitude curve across sin(i_orb) for Panel (a)
    sini_grid = np.linspace(0.20, 0.995, 80)
    i_grid = np.arcsin(sini_grid)
    g_grid = geom_amp(i_grid, lam_deg=20.0)
    # Reference median for isotropic orbital orientations (median sin i_orb = sqrt(3)/2 = 0.866)
    g_ref = float(geom_amp(np.array([np.arcsin(np.sqrt(3.0) / 2.0)]), lam_deg=20.0)[0])
    out["aligned_curve_low_noise"] = {
        "sini": [round(float(x), 4) for x in sini_grid],
        "rel_amp": [round(float(np.sqrt(g ** 2 + 0.03 ** 2) / np.sqrt(g_ref ** 2 + 0.03 ** 2)), 4) for g in g_grid],
    }
    return out


def main() -> None:
    rng = np.random.default_rng(2026)

    # ------------------------------------------------------------------
    # 1. Load catalogs
    # ------------------------------------------------------------------
    ms_raw = pd.read_csv(DATA_DIR / "gaia_dr4_ms_spin_orbit.csv.gz", low_memory=False)
    kep_raw = pd.read_csv(DATA_DIR / "kepler_gaia_dr4_spin_orbit.csv", low_memory=False)
    wdc_raw = pd.read_csv(DATA_DIR / "wd_ms_post_mt_spin_orbit.csv", low_memory=False)
    sub_raw = pd.read_csv(DATA_DIR / "substellar_vlm_spin_orbit.csv", low_memory=False)

    # Add common derived columns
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
        if "is_eb" in d.columns:
            d["is_eb"] = d["is_eb"].astype(bool)
        else:
            d["is_eb"] = False

    for d in (ms_raw, wdc_raw, sub_raw):
        d["log_act"] = np.log10(pd.to_numeric(d["max_activity_index_g"], errors="coerce").clip(lower=1e-6))
        d["log_prot"] = np.log10(pd.to_numeric(d["best_rotation_period"], errors="coerce").clip(lower=1e-3))

    kep_raw["log_sph"] = np.log10(pd.to_numeric(kep_raw["Sph"], errors="coerce").clip(lower=1.0))
    kep_raw["log_prot"] = np.log10(pd.to_numeric(kep_raw["Prot"], errors="coerce").clip(lower=0.05))

    for band in ("g", "bp", "rp"):
        wdc_raw[f"log_sig_{band}"] = np.log10(
            pd.to_numeric(wdc_raw[f"sigma_{band}_epoch"], errors="coerce").clip(lower=1e-6)
        )

    c_raw = ["sini"]
    c_astro = ["sini", "bp_rp", "mg", "phot_g_mean_mag", "log_p"]
    c_astro_wp = ["sini", "bp_rp", "mg", "phot_g_mean_mag", "log_p", "log_prot"]
    c_full = ["sini", "bp_rp", "mg", "phot_g_mean_mag", "log_p", "log_prot", "log_a0", "log_sig"]

    summary = {"counts": {}, "gaia_ms": {}, "kepler": {}, "wd_ms": {}, "substellar_vlm": {}}

    # ------------------------------------------------------------------
    # 2. Gaia DR4 MS+MS Primary Analysis & Systematic Control Suite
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

    # Count how many EBs existed in P>50 MS before ~is_eb cut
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
        summary["gaia_ms"][lbl] = {
            "raw": ols_fit(d, "log_act", c_raw),
            "astro": ols_fit(d, "log_act", c_astro),
            "astro_with_prot": ols_fit(d, "log_act", c_astro_wp),
            "full_with_a0_sig": ols_fit(d, "log_act", c_full),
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
            "astro_with_prot": ols_fit(sub, "log_act", c_astro_wp),
        })

    # Eccentricity bins + continuous sin(i)*e interaction (Orbital)
    e_bins = [(0.00, 0.10), (0.10, 0.25), (0.25, 0.45), (0.45, 0.65), (0.65, 1.00)]
    summary["gaia_ms"]["orbital_ecc_bins"] = []
    for lo, hi in e_bins:
        sub = orb[(orb["eccentricity"] >= lo) & (orb["eccentricity"] < hi)]
        summary["gaia_ms"]["orbital_ecc_bins"].append({
            "e_lo": lo,
            "e_hi": hi,
            "e_med": float(sub["eccentricity"].median()),
            "astro": ols_fit(sub, "log_act", c_astro),
            "astro_with_prot": ols_fit(sub, "log_act", c_astro_wp),
        })
    orb_int = orb.copy()
    orb_int["sini_x_e"] = orb_int["sini"] * orb_int["eccentricity"]
    summary["gaia_ms"]["orbital_sini_x_e_interaction"] = {
        "astro": ols_fit(orb_int, "log_act", ["sini_x_e", "sini", "eccentricity", "bp_rp", "mg", "phot_g_mean_mag", "log_p"]),
        "astro_with_prot": ols_fit(orb_int, "log_act", ["sini_x_e", "sini", "eccentricity", "bp_rp", "mg", "phot_g_mean_mag", "log_p", "log_prot"]),
        "low_vs_high_e_z": z_diff(
            summary["gaia_ms"]["orbital_ecc_bins"][0]["astro"],
            summary["gaia_ms"]["orbital_ecc_bins"][-1]["astro"],
        ),
    }

    # Systematic and null controls on Gaia MS+MS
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
        ("p_50_400", kc[kc["period"] <= 400.0]),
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

    # Edge-on vs face-on Kepler S_ph ratio (P=50-400 d and ALL)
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

    # Direct Kepler S_ph vs Gaia max_activity_index_g validation on overlap stars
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
    # Period match fraction within 10% or 2x/0.5x harmonic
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
    # 4. Post-Mass-Transfer WD+MS Binaries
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

    # Matched G < 13.5, P = 200-2500 d comparison (excluding WDCs from MS+MS)
    ms_m = ms[
        (~ms["source_id"].isin(wd_ids_all))
        & (ms["phot_g_mean_mag"] < 13.5)
        & (ms["period"].between(200.0, 2500.0))
    ].copy()
    ms_m_fast = ms_m[ms_m["best_rotation_period"] < 10.0].copy()
    ms_m_fast_c = ms_m_fast[ms_m_fast["eccentricity"] < 0.08].copy()
    wd_m_c = wd_rot[(wd_rot["phot_g_mean_mag"] < 13.5) & (wd_rot["period"].between(200.0, 2500.0)) & (wd_rot["eccentricity"] < 0.08)]
    wd_m_e = wd_rot[(wd_rot["phot_g_mean_mag"] < 13.5) & (wd_rot["period"].between(200.0, 2500.0)) & (wd_rot["eccentricity"] > 0.15)]

    summary["wd_ms"]["sample_meta"] = {
        "unique_strict_total": int(len(wdc_raw)),
        "unique_orbital_asb": int(len(wdc_ast)),
        "unique_all_astrometric": int(len(wdc_all_ast)),
        "eb_count": int(wdc_raw["is_eb"].sum()),
        "c_bright_max": float(wdc_raw["c_bright"].max()),
        "c_bright_median": float(wdc_raw["c_bright"].median()),
        "rot_clean_p_gt_200": int(len(wd_rot)),
    }

    matched_dict = {}
    for lbl, sub in [
        ("ms_all", ms_m),
        ("ms_fast_prot_lt_10", ms_m_fast),
        ("ms_fast_circ_e_lt_0p08", ms_m_fast_c),
        ("wd_circ_e_lt_0p08", wd_m_c),
        ("wd_ecc_e_gt_0p15", wd_m_e),
    ]:
        matched_dict[lbl] = {
            "median_act": float(sub["max_activity_index_g"].median()),
            "median_prot": float(sub["best_rotation_period"].median()),
            "astro": ols_fit(sub, "log_act", c_astro),
            "astro_with_prot": ols_fit(sub, "log_act", c_astro_wp),
        }
    mw_act_rejuv = stats.mannwhitneyu(
        wd_m_c["max_activity_index_g"], ms_m["max_activity_index_g"], alternative="greater"
    )
    matched_dict["comparisons"] = {
        "wd_circ_vs_ms_all": z_diff(matched_dict["wd_circ_e_lt_0p08"]["astro"], matched_dict["ms_all"]["astro"]),
        "wd_circ_vs_ms_fast_circ": z_diff(matched_dict["wd_circ_e_lt_0p08"]["astro"], matched_dict["ms_fast_circ_e_lt_0p08"]["astro"]),
        "wd_circ_vs_wd_ecc": z_diff(matched_dict["wd_circ_e_lt_0p08"]["astro"], matched_dict["wd_ecc_e_gt_0p15"]["astro"]),
        "activity_rejuv_ratio": float(matched_dict["wd_circ_e_lt_0p08"]["median_act"] / matched_dict["ms_all"]["median_act"]),
        "activity_rejuv_mw_p": float(mw_act_rejuv.pvalue),
    }
    summary["wd_ms"]["matched_g_lt_13p5_p_200_2500"] = matched_dict

    # All-G WD+MS (P > 200 d) + mass channel split (low-mass stable RLOF vs CO)
    allg_dict = {}
    for lbl, sub in [
        ("circ_e_lt_0p06", wd_rot[wd_rot["eccentricity"] < 0.06]),
        ("circ_e_lt_0p08", wd_rot[wd_rot["eccentricity"] < 0.08]),
        ("ecc_e_gt_0p15", wd_rot[wd_rot["eccentricity"] > 0.15]),
        ("low_mass_0p45_0p56_circ", wd_rot[(wd_rot["m2_msun"].between(0.45, 0.56)) & (wd_rot["eccentricity"] < 0.08)]),
        ("co_gt_0p56_circ", wd_rot[(wd_rot["m2_msun"] > 0.56) & (wd_rot["eccentricity"] < 0.08)]),
    ]:
        sp = stats.spearmanr(sub["sini"], sub["max_activity_index_g"])
        allg_dict[lbl] = {
            "median_act": float(sub["max_activity_index_g"].median()),
            "raw": ols_fit(sub, "log_act", c_raw),
            "astro": ols_fit(sub, "log_act", c_astro),
            "astro_with_prot": ols_fit(sub, "log_act", c_astro_wp),
            "spearman_rho": float(sp.statistic),
            "spearman_p": float(sp.pvalue),
        }
    allg_dict["low_mass_vs_co_z"] = z_diff(
        allg_dict["low_mass_0p45_0p56_circ"]["astro"], allg_dict["co_gt_0p56_circ"]["astro"]
    )
    ms_all_p200 = ms[(~ms["source_id"].isin(wd_ids_all)) & (ms["period"] > 200.0)]
    allg_dict["wd_circ_vs_ms_all_p200_z"] = z_diff(
        allg_dict["circ_e_lt_0p08"]["astro"], ols_fit(ms_all_p200, "log_act", c_astro)
    )
    summary["wd_ms"]["all_g_p_gt_200"] = allg_dict

    # Selection-independent raw Gaia epoch photometric RMS (G, BP, RP) across ALL WD+MS
    wd_rms = wdc_ast[
        (wdc_ast["period"] > 200.0)
        & (wdc_ast["inclination_error"] < 12.0)
        & apply_ms_cmd_cut(wdc_ast)
        & (wdc_ast["sigma_g_epoch"] > 0)
    ].copy()
    summary["wd_ms"]["raw_epoch_rms_all_wd"] = {
        "n_total": int(len(wd_rms)),
        "circ_e_lt_0p08": {
            "G": ols_fit(wd_rms[wd_rms["eccentricity"] < 0.08], "log_sig_g", c_astro),
            "BP": ols_fit(wd_rms[wd_rms["eccentricity"] < 0.08], "log_sig_bp", c_astro),
            "RP": ols_fit(wd_rms[wd_rms["eccentricity"] < 0.08], "log_sig_rp", c_astro),
        },
        "ecc_e_gt_0p15": {
            "G": ols_fit(wd_rms[wd_rms["eccentricity"] > 0.15], "log_sig_g", c_astro),
            "BP": ols_fit(wd_rms[wd_rms["eccentricity"] > 0.15], "log_sig_bp", c_astro),
            "RP": ols_fit(wd_rms[wd_rms["eccentricity"] > 0.15], "log_sig_rp", c_astro),
        },
    }

    # WD+MS Mass-Eccentricity Law (P=1100-2600 d vs P=450-1000 d)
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
    # Also check all-astrometric sensitivity for P=1100-2600
    sub_aa = wdc_all_ast[wdc_all_ast["period"].between(1100.0, 2600.0) & wdc_all_ast["m2_msun"].between(0.35, 1.30)]
    sp_aa = stats.spearmanr(sub_aa["m2_msun"], sub_aa["eccentricity"])
    sp_aa_sol = stats.spearmanr(sub_aa[sub_aa["mg"].between(4.0, 6.2)]["m2_msun"], sub_aa[sub_aa["mg"].between(4.0, 6.2)]["eccentricity"])
    me_dict["p_1100_2600_all_astrometric"] = {
        "n_all": int(len(sub_aa)),
        "rho_all": float(sp_aa.statistic),
        "p_all": float(sp_aa.pvalue),
        "n_sol": int(len(sub_aa[sub_aa["mg"].between(4.0, 6.2)])),
        "rho_sol": float(sp_aa_sol.statistic),
        "p_sol": float(sp_aa_sol.pvalue),
    }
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
            "raw": ols_fit(s, "log_act", c_raw),
            "astro": ols_fit(s, "log_act", c_astro),
            "astro_with_prot": ols_fit(s, "log_act", c_astro_wp),
        }

    # ------------------------------------------------------------------
    # 6. Limb-Darkened Forward Spot Model
    # ------------------------------------------------------------------
    fwd = forward_spot_model(seed=42, n_mc=50000)
    summary["forward_spot_model"] = fwd

    # Save summary JSON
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
        "legend.fontsize": 8.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    # Colorblind-safe palette
    C_NAVY = "#1B3B6F"
    C_TEAL = "#008080"
    C_CRIMSON = "#C02942"
    C_AMBER = "#D97706"
    C_SLATE = "#64748B"
    C_PURPLE = "#6D28D9"

    fig, axes = plt.subplots(2, 2, figsize=(14.4, 9.6), dpi=300)
    fig.subplots_adjust(left=0.175, right=0.975, top=0.945, bottom=0.072, wspace=0.28, hspace=0.31)

    # ---- Panel (a): Multi-Spacecraft Geometric Validation ----
    ax = axes[0, 0]
    edges_fine = np.array([0.0, 0.45, 0.65, 0.80, 0.90, 0.96, 1.001])
    edges_coarse = np.array([0.0, 0.55, 0.78, 0.91, 1.001])

    b_orb = binned_rel_amp(orb, "max_activity_index_g", edges_fine, rng)
    b_kep = binned_rel_amp(kc[kc["period"] <= 400.0], "Sph", edges_coarse, rng)
    b_wdc = binned_rel_amp(wd_rot[wd_rot["eccentricity"] < 0.08], "max_activity_index_g", edges_coarse, rng)
    b_wde = binned_rel_amp(wd_rot[wd_rot["eccentricity"] > 0.15], "max_activity_index_g", edges_coarse, rng)

    ax.axhline(1.0, color="#CBD5E1", ls=":", lw=1.1, zorder=0)
    # Aligned limb-darkened forward model curve
    ax.plot(
        fwd["aligned_curve_low_noise"]["sini"],
        fwd["aligned_curve_low_noise"]["rel_amp"],
        color="#334155",
        ls="--",
        lw=1.35,
        alpha=0.75,
        label=r"Spot model ($\psi=0^\circ, \lambda=20^\circ$)",
        zorder=1,
    )
    ax.errorbar(
        b_kep["x"], b_kep["y"], yerr=[b_kep["err_lo"], b_kep["err_hi"]],
        fmt="s-", color=C_TEAL, ms=6.2, lw=1.8, capsize=3, zorder=5,
        label=f"Kepler $S_{{\\mathrm{{ph}}}}$ ($50$–$400$ d, $N={len(kc[kc['period']<=400]):,}$)",
    )
    ax.errorbar(
        b_wdc["x"], b_wdc["y"], yerr=[b_wdc["err_lo"], b_wdc["err_hi"]],
        fmt="D-", color=C_CRIMSON, ms=6.0, lw=1.8, capsize=3, zorder=6,
        label=f"Gaia WD+MS circ. ($e<0.08$, $N={len(wd_rot[wd_rot['eccentricity']<0.08]):,}$)",
    )
    ax.errorbar(
        b_orb["x"], b_orb["y"], yerr=[b_orb["err_lo"], b_orb["err_hi"]],
        fmt="o-", color=C_NAVY, ms=5.5, lw=1.8, capsize=2.5, zorder=4,
        label=f"Gaia Orbital MS+MS ($N={len(orb):,}$)",
    )
    ax.errorbar(
        b_wde["x"], b_wde["y"], yerr=[b_wde["err_lo"], b_wde["err_hi"]],
        fmt="^--", color=C_SLATE, mfc="white", ms=5.8, lw=1.2, capsize=2.5, alpha=0.85, zorder=3,
        label=f"Gaia WD+MS ecc. ($e>0.15$, $N={len(wd_rot[wd_rot['eccentricity']>0.15]):,}$)",
    )

    ax.set_xlim(0.22, 1.02)
    ax.set_ylim(0.34, 1.74)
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
    ey = [b["astro"]["beta"] for b in summary["gaia_ms"]["orbital_ecc_bins"]]
    ese = [b["astro"]["se"] for b in summary["gaia_ms"]["orbital_ecc_bins"]]

    ax.errorbar(
        ex, ey, yerr=ese, fmt="o-", color=C_NAVY, ms=6.8, lw=2.0, capsize=3.5, zorder=5,
        label=f"Gaia Orbital MS+MS ($N={len(orb):,}$)",
    )
    # Kepler low-e vs high-e
    k_lo = summary["kepler"]["e_lt_0p25"]
    k_hi = summary["kepler"]["e_ge_0p45"]
    ax.errorbar(
        [k_lo["e_med"], k_hi["e_med"]],
        [k_lo["astro_with_prot"]["beta"], k_hi["astro_with_prot"]["beta"]],
        yerr=[k_lo["astro_with_prot"]["se"], k_hi["astro_with_prot"]["se"]],
        fmt="s--", color=C_TEAL, ms=6.2, lw=1.5, capsize=3.5, zorder=4,
        label=f"Kepler $S_{{\\mathrm{{ph}}}}$ ($N={len(kc):,}$)",
    )
    # Bright matched WD+MS circ vs ecc
    wdc_b = matched_dict["wd_circ_e_lt_0p08"]["astro"]
    wde_b = matched_dict["wd_ecc_e_gt_0p15"]["astro"]
    ax.errorbar(
        [float(wd_m_c["eccentricity"].median()), float(wd_m_e["eccentricity"].median())],
        [wdc_b["beta"], wde_b["beta"]],
        yerr=[wdc_b["se"], wde_b["se"]],
        fmt="D-", color=C_CRIMSON, ms=6.6, lw=1.7, capsize=3.5, zorder=6,
        label="Gaia WD+MS ($G<13.5$, $200$–$2500$ d)",
    )

    int_stat = summary["gaia_ms"]["orbital_sini_x_e_interaction"]["astro"]
    ax.text(
        0.97, 0.95,
        f"MS+MS $\\sin i \\times e$ interaction:\n"
        f"$t = {int_stat['t']:.2f}$ ($p = {int_stat['p']:.1e}$)",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.35", fc="#F8FAFC", ec="#CBD5E1"),
    )
    ax.set_xlim(-0.02, 0.82)
    ax.set_ylim(-0.34, 0.80)
    ax.set_xlabel("Orbital eccentricity $e$")
    ax.set_ylabel(r"Alignment slope $\beta = \partial\log_{10} A / \partial\sin i_{\mathrm{orb}}$")
    ax.set_title("(b) Universal Eccentricity–Obliquity Law", loc="left", pad=8)
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#E2E8F0")

    # ---- Panel (c): Companion-Mass & Evolutionary Architecture (Forest Plot) ----
    ax = axes[1, 0]
    p_bins_orb = summary["gaia_ms"]["orbital_period_bins"]
    rows = [
        ("WD+MS circ. ($0.45$–$0.56\\,M_\\odot$)", allg_dict["low_mass_0p45_0p56_circ"]["astro"], C_CRIMSON, "D"),
        ("WD+MS circ. ($G<13.5, e<0.08$)", matched_dict["wd_circ_e_lt_0p08"]["astro"], C_CRIMSON, "D"),
        ("WD+MS circ. CO ($>0.56\\,M_\\odot$)", allg_dict["co_gt_0p56_circ"]["astro"], "#E05A6D", "D"),
        ("WD+MS ecc. ($G<13.5, e>0.15$)", matched_dict["wd_ecc_e_gt_0p15"]["astro"], C_SLATE, "^"),
        ("Kepler MS ($50$–$400$ d)", summary["kepler"]["p_50_400"]["astro_with_prot"], C_TEAL, "s"),
        ("Kepler MS ($>400$ d)", summary["kepler"]["p_gt_400"]["astro_with_prot"], "#2FA4A4", "s"),
        ("Gaia Orb. MS ($50$–$200$ d)", p_bins_orb[0]["astro"], C_NAVY, "o"),
        ("Gaia ASB MS ($50$–$300$ d)", summary["gaia_ms"]["asb_50_300d"]["astro"], "#3B6998", "o"),
        ("Gaia Orb. MS ($600$–$1400$ d)", p_bins_orb[2]["astro"], "#5B84B1", "o"),
        ("Cold planets ($<23\\,M_{\\mathrm{Jup}}$)", summary["substellar_vlm"]["planets_lt_23p1_mjup"]["astro"], C_AMBER, "P"),
        ("Brown dwarfs ($23$–$80\\,M_{\\mathrm{Jup}}$)", summary["substellar_vlm"]["brown_dwarfs_23p1_80_mjup"]["astro"], C_PURPLE, "X"),
        ("VLM stars ($80$–$350\\,M_{\\mathrm{Jup}}$)", summary["substellar_vlm"]["vlm_stars_80_350_mjup"]["astro"], "#4B5563", "o"),
    ]

    ax.axvline(0.0, color="#64748B", ls="--", lw=1.1, zorder=0)
    # Shaded aligned low-noise forward-model band (psi=0-15 deg)
    b_psi15 = fwd["regimes"]["kepler_low_noise"]["beta_by_psi"]["15"]
    b_psi0 = fwd["regimes"]["kepler_low_noise"]["beta_by_psi"]["0"]
    ax.axvspan(b_psi15, b_psi0, color="#FEF3C7", alpha=0.55, zorder=0)
    ax.text(
        0.5 * (b_psi15 + b_psi0), 11.48, r"$\psi \lesssim 15^\circ$",
        ha="center", va="bottom", fontsize=8.0, color="#92400E",
    )

    y_pos = np.arange(len(rows))[::-1]
    for y, (lbl, stat, col, mk) in zip(y_pos, rows):
        ax.errorbar(
            stat["beta"], y, xerr=stat["se"], fmt=mk, color=col, ms=6.2, lw=1.7, capsize=3, zorder=4
        )
        n_txt = f"N={stat['n']:,}"
        ax.text(1.13, y, n_txt, ha="right", va="center", fontsize=8.0, color="#475569")

    # Subtle group dividers
    ax.axhline(7.5, color="#E2E8F0", lw=0.9)
    ax.axhline(5.5, color="#E2E8F0", lw=0.9)
    ax.axhline(2.5, color="#E2E8F0", lw=0.9)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.5)
    ax.set_xlim(-0.42, 1.16)
    ax.set_ylim(-0.6, 12.1)
    ax.set_xlabel(r"Alignment slope $\beta = \partial\log_{10} A / \partial\sin i_{\mathrm{orb}}$")
    ax.set_title("(c) Spin–Orbit Architecture Across Companion Mass & RLOF", loc="left", pad=8)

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

    # Period-matched MS+MS baseline band (P=1100-2600 d)
    ms_p_band = orb[orb["period"].between(1100.0, 2600.0)]["eccentricity"]
    ax.axhline(float(ms_p_band.median()), color=C_SLATE, ls=":", lw=1.4, label=f"MS+MS median ($1100$–$2600$ d: $e={ms_p_band.median():.2f}$)", zorder=1)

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

    ax.axvspan(0.45, 0.56, color="#FEE2E2", alpha=0.45, zorder=0)
    ax.text(0.505, 0.335, "Low-$M$ RLOF\npeak alignment", ha="center", va="top", fontsize=7.9, color="#991B1B")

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

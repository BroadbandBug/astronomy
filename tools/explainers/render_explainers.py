"""
Reproducible 1080p silent motion-graphics explainer video renderer.

Reads the real verified catalogs, JSON summaries, spectra, and epoch data
directly from the repository, injects them into deterministic HTML5 Canvas
storyboards (tools/explainers/scene_*.html), captures frames via headless
Chromium (Playwright), and encodes compact git-friendly 1080p H.264 MP4s
plus static README poster PNGs via FFmpeg.

Usage:
    python tools/explainers/render_explainers.py --all
    python tools/explainers/render_explainers.py --project gravity
    python tools/explainers/render_explainers.py --project gravity --keyframes-only --keyframe-dir ./preview_frames
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np
import pandas as pd
from scipy.optimize import brentq

REPO_ROOT = Path(__file__).resolve().parents[2]
ENGINE_DIR = Path(__file__).resolve().parent

PROJECTS = {
    "gravity": {
        "dir": REPO_ROOT / "gaia-dr4-wide-binary-gravity",
        "html": ENGINE_DIR / "scene_gravity.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
    "desi_fluxcalib": {
        "dir": REPO_ROOT / "desi-dr1-fluxcalib-halpha-dipole",
        "html": ENGINE_DIR / "scene_desi_fluxcalib.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
    "slivan_resonance": {
        "dir": REPO_ROOT / "gaia-dr4-asteroid-slivan-resonance",
        "html": ENGINE_DIR / "scene_slivan_resonance.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
    "spin_orbit": {
        "dir": REPO_ROOT / "gaia-dr4-spin-orbit-tomography",
        "html": ENGINE_DIR / "scene_spin_orbit.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
    "chirality": {
        "dir": REPO_ROOT / "gaia-dr4-wide-binary-planet-chirality",
        "html": ENGINE_DIR / "scene_chirality.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
    "euclid_agn": {
        "dir": REPO_ROOT / "euclid-dr1-nir-obscured-agn",
        "html": ENGINE_DIR / "scene_euclid_agn.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
    "dark_companions": {
        "dir": REPO_ROOT / "gaia-dr4-dark-companions",
        "html": ENGINE_DIR / "scene_dark_companions.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
    "triple_zlk": {
        "dir": REPO_ROOT / "gaia-dr4-triple-zlk-libration",
        "html": ENGINE_DIR / "scene_triple_zlk.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
    "red_giant_lsp": {
        "dir": REPO_ROOT / "gaia-dr4-red-giant-lsp-origin",
        "html": ENGINE_DIR / "scene_red_giant_lsp.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
    "red_giant_tidal_wall": {
        "dir": REPO_ROOT / "gaia-dr4-red-giant-tidal-wall",
        "html": ENGINE_DIR / "scene_red_giant_tidal_wall.html",
        "duration": 76.0,
        "poster_time": 4.0,
        "keyframes": [4.0, 17.5, 31.5, 45.0, 58.0, 71.0],
    },
}


# ---------------------------------------------------------------------------
# Data preparation (100% real data from repo catalogs/JSONs)
# ---------------------------------------------------------------------------

def _gamma_qumond_mls(gn_a0: np.ndarray | float, gext_tot_a0: float = 1.8) -> np.ndarray | float:
    xe = float(brentq(lambda z: z / (1.0 - np.exp(-np.sqrt(z))) - gext_tot_a0, 0.01, 10.0))
    x = np.hypot(gn_a0, xe)
    sx = np.sqrt(x)
    em = np.exp(-sx)
    nu_x = 1.0 / (1.0 - em)
    dlnnu_dlnx = -0.5 * sx * em / (1.0 - em)
    return nu_x * (1.0 + (xe / x) ** 2 * (dlnnu_dlnx / 3.0))


def _gamma_qumond_simple(gn_a0: np.ndarray | float, gext_tot_a0: float = 1.8) -> np.ndarray | float:
    xe = (gext_tot_a0 ** 2) / (1.0 + gext_tot_a0)
    x = np.hypot(gn_a0, xe)
    nu_x = 0.5 + np.sqrt(0.25 + 1.0 / x)
    dlnnu_dlnx = -1.0 / (2.0 * x * np.sqrt(0.25 + 1.0 / x) * nu_x)
    return nu_x * (1.0 + (xe / x) ** 2 * (dlnnu_dlnx / 3.0))


def _simulate_kepler_pmf(
    df_zone: pd.DataFrame,
    bins: np.ndarray,
    gamma: float | None = 1.0,
    star_by_star_qumond: bool = False,
    alpha_e: float = 1.3,
    n_sim: int = 240_000,
    seed: int = 2026,
) -> list[float]:
    rng = np.random.default_rng(seed)
    a_min, a_max = 180.0, 45000.0
    u = rng.random(n_sim)
    a_sim = (a_min ** -0.6 + u * (a_max ** -0.6 - a_min ** -0.6)) ** (-1.0 / 0.6)
    ecc = rng.random(n_sim) ** (1.0 / (1.0 + alpha_e))
    m_anom = rng.uniform(0.0, 2.0 * np.pi, n_sim)
    e_anom = m_anom + ecc * np.sin(m_anom)
    for _ in range(6):
        e_anom -= (e_anom - ecc * np.sin(e_anom) - m_anom) / (1.0 - ecc * np.cos(e_anom))
    cos_e, sin_e = np.cos(e_anom), np.sin(e_anom)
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
    vx0 = vx_sky[keep] * rt_soa
    vy0 = vy_sky[keep] * rt_soa

    obs_sig = df_zone["vt4_err"].values
    obs_mt = df_zone["mtot_4"].values
    obs_gn = df_zone["gn_a0_4"].values
    ir = rng.integers(0, len(obs_sig), size=len(vx0))
    nx = rng.normal(0.0, obs_sig[ir])
    ny = rng.normal(0.0, obs_sig[ir])
    eb_ceil = 2.23 / np.sqrt(np.maximum(obs_mt[ir], 0.3))
    if star_by_star_qumond:
        rg = np.sqrt(_gamma_qumond_mls(obs_gn[ir], 1.8))
    else:
        rg = math.sqrt(float(gamma))
    vts = np.hypot(rg * vx0 + nx, rg * vy0 + ny)
    vts = vts[(vts < eb_ceil) & (vts < bins[-1])]
    hist, _ = np.histogram(vts, bins=bins)
    pmf = (hist + 1e-6) / float(hist.sum() + 1e-6 * len(hist))
    return [round(float(x), 6) for x in pmf]


def prepare_gravity_data() -> dict:
    pdir = PROJECTS["gravity"]["dir"] / "data"
    stats = json.loads((pdir / "gravity_summary_stats.json").read_text(encoding="utf-8"))
    gold = pd.read_csv(pdir / "dr4_gold_wide_binaries.csv")
    triples = pd.read_csv(pdir / "dr4_unmasked_triple_template.csv")

    # Exact QUMOND + Galactic EFE curves (MLS/RAR & simple interpolating functions)
    gn_grid = np.logspace(-0.9, 2.65, 120)
    g_mls = _gamma_qumond_mls(gn_grid, 1.8)
    g_simple = _gamma_qumond_simple(gn_grid, 1.8)

    # Sub-a0 (5-30 kAU) real velocity distribution & mixture decomposition
    sub = gold[(gold["s_au_4"] >= 5000.0) & (gold["s_au_4"] <= 30000.0)]
    bins = np.arange(0.0, 2.4001, 0.05)
    centers = 0.5 * (bins[:-1] + bins[1:])
    counts, _ = np.histogram(sub["vt4"].values, bins=bins)
    n_tot = int(counts.sum())

    t_counts, _ = np.histogram(triples["vt4"].values, bins=bins)
    t_pmf = (t_counts + 1e-6) / float(t_counts.sum() + 1e-6 * len(t_counts))

    e3_sub = stats["mixture_e3"]["mond_5_30kau"]["superthermal_1p3"]
    f_res = float(e3_sub["f_res_triple"])
    g_best = float(e3_sub["gamma"])

    pmf_best = np.array(_simulate_kepler_pmf(sub, bins, gamma=g_best, alpha_e=1.3, seed=2026))
    pmf_mond = np.array(_simulate_kepler_pmf(sub, bins, star_by_star_qumond=True, alpha_e=1.3, seed=2026))
    y_best_bin = n_tot * (1.0 - f_res) * pmf_best
    y_best_trip = n_tot * f_res * t_pmf
    y_best_tot = y_best_bin + y_best_trip
    y_mond_tot = n_tot * ((1.0 - f_res) * pmf_mond + f_res * t_pmf)

    return {
        "stats": stats,
        "mond_curve": {
            "gn": [round(float(x), 4) for x in gn_grid],
            "mls": [round(float(x), 4) for x in g_mls],
            "simple": [round(float(x), 4) for x in g_simple],
        },
        "sub_a0_hist": {
            "n_total": n_tot,
            "centers": [round(float(x), 3) for x in centers],
            "counts": [int(c) for c in counts],
            "y_best_tot": [round(float(x), 2) for x in y_best_tot],
            "y_best_bin": [round(float(x), 2) for x in y_best_bin],
            "y_best_trip": [round(float(x), 2) for x in y_best_trip],
            "y_mond_tot": [round(float(x), 2) for x in y_mond_tot],
            "gamma_best": round(g_best, 3),
            "f_res_pct": round(100.0 * f_res, 1),
        },
    }


def prepare_chirality_data() -> dict:
    pdir = PROJECTS["chirality"]["dir"] / "data"
    stats = json.loads((pdir / "chirality_summary_stats.json").read_text(encoding="utf-8"))
    bw = pd.read_csv(pdir / "allsky_substellar_wide_binaries.csv")

    # Exact PA quality cut matching paper/02_make_figure_and_stats.py
    pa_mask = (
        bw["dpa_90"].notna()
        & (bw["pos_ascending_node_error"] < 25.0)
        & (np.sin(np.radians(bw["inclination"])) > 0.4)
    )
    pl = bw[(bw["m2_dark"] < 23.0) & (bw["p_dark"] >= 0.80) & pa_mask]
    bd = bw[(bw["m2_dark"] >= 23.0) & (bw["m2_dark"] < 80.0) & (bw["p_dark"] >= 0.80) & pa_mask]

    def sorted_vals(series: pd.Series) -> list[float]:
        return [round(float(v), 2) for v in np.sort(series.dropna().values)]

    return {
        "stats": stats,
        "cdfs": {
            "pl_lt700": sorted_vals(pl[pl["sep_au"] < 700.0]["dpa_90"]),
            "pl_ge700": sorted_vals(pl[pl["sep_au"] >= 700.0]["dpa_90"]),
            "pl_gold": sorted_vals(pl[pl["gold_sample"] == True]["dpa_90"]),  # noqa: E712
            "bd": sorted_vals(bd["dpa_90"]),
        },
    }


def prepare_euclid_agn_data() -> dict:
    pdir = PROJECTS["euclid_agn"]["dir"] / "data"
    summary = json.loads((pdir / "euclid_dr1_baseline_summary.json").read_text(encoding="utf-8"))
    df_101 = pd.read_csv(pdir / "euclid_dr1_vetted_101_multiwave.csv", dtype={"object_id": str})
    df_vet = pd.read_csv(pdir / "euclid_dr1_vetted_agn.csv", dtype={"object_id": str})
    df_spec = pd.read_csv(pdir / "euclid_dr1_featured_spectra.csv", dtype={"spectrum_id": str})

    # Exact rest-frame continuum subtraction & PaB=1 normalization
    featured_ids = [
        ("Baseline_Control_Stack", "28-Galaxy Control Stack", "N = 28 median", "ctrl"),
        ("-370102364355864864", "-370102364355864864", "z = 0.30 · Broad Type 1.9 (eRASS1)", "broad"),
        ("-621617372500022154", "-621617372500022154", "z = 0.42 · Uncataloged Type 2 (8.5σ [Fe II])", "new_t2"),
        ("-579546263503877545", "-579546263503877545", "z = 0.34 · Type 2 (13.6σ [Fe II])", "t2"),
        ("-577141623472307175", "PKS 0349−473", "z = 0.28 · Type 2 Radio AGN", "pks"),
    ]
    spectra = []
    for sid, label, sublabel, kind in featured_ids:
        sub_s = df_spec[df_spec["spectrum_id"] == sid].sort_values("rest_wl_A")
        rw = sub_s["rest_wl_A"].values
        fl = sub_s["flux"].values
        if sid == "Baseline_Control_Stack":
            norm_fl = fl
        else:
            cw = ((rw >= 9150) & (rw <= 9420)) | ((rw >= 9680) & (rw <= 10220)) | ((rw >= 11120) & (rw <= 12420))
            p = np.polyfit(rw[cw], fl[cw], 1)
            net = fl - np.polyval(p, rw)
            pb_pk = float(np.max(net[(rw >= 12770) & (rw <= 12875)]))
            norm_fl = net / pb_pk
        keep = (rw >= 9000) & (rw <= 13100) & np.isfinite(norm_fl)
        spectra.append({
            "id": sid,
            "label": label,
            "sublabel": sublabel,
            "kind": kind,
            "wl": [round(float(x), 1) for x in rw[keep]],
            "fl": [round(float(np.clip(x, -0.4, 4.1)), 3) for x in norm_fl[keep]],
        })

    def pack_points(df: pd.DataFrame) -> list[dict]:
        out = []
        for _, r in df.iterrows():
            he = r.get("fit_HeI_PaB", np.nan)
            fe = r.get("fit_FeII_PaB", np.nan)
            w12 = r.get("wise_w1w2", np.nan)
            out.append({
                "id": str(r["object_id"]),
                "cls": str(r.get("spectral_class", r.get("sample_class", ""))),
                "he": None if pd.isna(he) else round(float(he), 3),
                "he_err": None if pd.isna(r.get("fit_HeI_PaB_err", np.nan)) else round(float(r["fit_HeI_PaB_err"]), 3),
                "fe": None if pd.isna(fe) else round(float(fe), 3),
                "fe_err": None if pd.isna(r.get("fit_FeII_PaB_err", np.nan)) else round(float(r["fit_FeII_PaB_err"]), 3),
                "w12": None if pd.isna(w12) else round(float(w12), 3),
                "radio": str(r.get("radio_all", "none")) != "none",
                "xray": str(r.get("xray_all", "none")) != "none",
                "in_erass1": bool(r.get("in_erass1_footprint", False)),
                "prior_agn": bool(r.get("in_prior_agn_catalog", False)),
            })
        return out

    ctrl_all = df_101[df_101["sample_class"] == "Baseline_Control"]
    ctrl_fit = ctrl_all[ctrl_all["fit_pb_snr"] >= 3.5]
    qso = df_101[df_101["sample_class"] == "BroadLine_QSO"]

    return {
        "summary": summary,
        "spectra": spectra,
        "vetted": pack_points(df_vet),
        "controls_fit": pack_points(ctrl_fit),
        "controls_all": pack_points(ctrl_all),
        "qsos": pack_points(qso),
    }


def prepare_dark_companions_data() -> dict:
    pdir = PROJECTS["dark_companions"]["dir"]
    sys.path.insert(0, str(pdir / "scripts"))
    from orbit_physics import (  # type: ignore
        CORR_INDEX,
        PM_TABLE,
        campbell_to_thiele_innes,
        kepler_E,
        thiele_innes_orbit_xy,
        unpack_corr,
    )

    funnel = json.loads((pdir / "data" / "step2_funnel.json").read_text(encoding="utf-8"))
    cat = pd.read_csv(pdir / "data" / "gaia_dr4_vetted_candidates.csv")
    bh = pd.read_csv(pdir / "data" / "dpac_gaia_dr4_bh26_benchmark.csv")

    t2 = cat[cat["tier"] == "Tier-2"]
    t1 = cat[cat["tier"].str.startswith("Tier-1")]
    t1_new = t1[~t1["in_dpac_bh_catalog"] & ~t1["in_elbadry2024"]]
    t1_eb = t1[t1["in_elbadry2024"]]
    t1_bh = t1[t1["in_dpac_bh_catalog"]]

    def pack_pm(df: pd.DataFrame) -> list[list[float]]:
        return [
            [
                round(float(r["period"]), 2),
                round(float(r["m2_med"]), 3),
                round(float(r["m2_p16"]), 3),
                round(float(r["m2_p84"]), 3),
            ]
            for _, r in df.iterrows()
        ]

    # CMD points
    evolved = cat[cat["evolved"]]
    t2_other = cat[(cat["tier"] == "Tier-2") & ~cat["evolved"]]
    pm_order = np.argsort(PM_TABLE[:, 2])
    pm_curve = [
        [round(float(PM_TABLE[i, 2]), 3), round(float(PM_TABLE[i, 1]), 3)]
        for i in pm_order
    ]

    wd_row = cat[cat["source_id"] == 3985781052856829440].iloc[0]
    rv_row = cat[cat["source_id"] == 6129796948571405824].iloc[0]

    # WDJ1039+1739 orbit + 50 covariance draws + 73 transits
    o = json.loads((pdir / "data" / "wdj1039_nss_orbit.json").read_text(encoding="utf-8"))
    n_p, idx = CORR_INDEX["Orbital"]
    names = [None] * n_p
    for k, v in idx.items():
        names[v] = k
    names[:5] = ["ra", "dec", "parallax", "pmra", "pmdec"]
    corr_m = unpack_corr(o["correlations"], n_p)
    mu = np.array([o[k] for k in names])
    sd = np.array([o[k + "_error"] for k in names])
    rng = np.random.default_rng(2026)
    draws = rng.multivariate_normal(mu, np.outer(sd, sd) * corr_m, size=48)
    ph = np.linspace(0, 1, 140)
    cov_orbits = []
    for d_row in draws:
        per = d_row[idx["period"]]
        t0 = d_row[idx["t_periastron"]]
        ecc = float(np.clip(d_row[idx["eccentricity"]], 0, 0.9))
        A, B, F, G = campbell_to_thiele_innes(
            d_row[idx["semi_major_axis"]],
            d_row[idx["inclination"]],
            d_row[idx["arg_periastron"]],
            d_row[idx["pos_ascending_node"]],
        )
        ox, oy = thiele_innes_orbit_xy(t0 + ph * per, per, t0, ecc, A, B, F, G)
        cov_orbits.append([[round(float(x), 3), round(float(y), 3)] for x, y in zip(ox[::2], oy[::2])])

    A, B, F, G = campbell_to_thiele_innes(
        o["semi_major_axis"], o["inclination"], o["arg_periastron"], o["pos_ascending_node"]
    )
    bx, by = thiele_innes_orbit_xy(o["t_periastron"] + ph * o["period"], o["period"], o["t_periastron"], o["eccentricity"], A, B, F, G)
    tr = pd.read_csv(pdir / "data" / "wdj1039_nss_transits.csv")
    tx, ty = thiele_innes_orbit_xy(
        tr["t_gaia_days"].values - 2739.375, o["period"], o["t_periastron"], o["eccentricity"], A, B, F, G
    )

    # 6129796948571405824 epoch RVs + locked Keplerian curve + exact 1.8h jump pair
    rv_df = pd.read_csv(pdir / "data" / "raw_epoch_rvs.csv")
    sid = 6129796948571405824
    g = rv_df[rv_df["source_id"] == sid].sort_values("obs_time_rv").reset_index(drop=True)
    ver = pd.read_csv(pdir / "data" / "epoch_rv_verification.csv").set_index("source_id").loc[sid]
    phase = np.mod(((g["obs_time_rv"].values - 2739.375) - rv_row["t_periastron"]) / rv_row["period"], 1.0)

    # Identify exact consecutive pair with max |dRV| within < 1 day
    dt_days = np.diff(g["obs_time_rv"].values)
    drv = np.abs(np.diff(g["radial_velocity"].values))
    short_mask = dt_days < 1.0
    jump_idx = int(np.argmax(np.where(short_mask, drv, -1.0)))

    phf = np.linspace(0, 1, 240)
    E = kepler_E(2.0 * np.pi * phf, rv_row["eccentricity"])
    nu = np.arctan2(np.sqrt(1.0 - rv_row["eccentricity"] ** 2) * np.sin(E), np.cos(E) - rv_row["eccentricity"])
    w = math.radians(rv_row["arg_periastron"])
    rv_curve = ver["clean_gamma"] + ver["clean_k1"] * (np.cos(nu + w) + rv_row["eccentricity"] * math.cos(w))

    return {
        "funnel": funnel,
        "pm_data": {
            "t2": pack_pm(t2),
            "t1_new": pack_pm(t1_new),
            "t1_eb": pack_pm(t1_eb),
            "t1_bh": pack_pm(t1_bh),
            "bh_bench": [
                [round(float(r["period"]), 2), round(float(r["m2"]), 3), round(float(r["m2_lower"]), 3), round(float(r["m2_upper"]), 3)]
                for _, r in bh.iterrows()
            ],
        },
        "cmd": {
            "evolved": [[round(float(r["bp_rp0"]), 3), round(float(r["abs_g0"]), 3)] for _, r in evolved.dropna(subset=["bp_rp0", "abs_g0"]).iterrows()],
            "t2_other": [[round(float(r["bp_rp0"]), 3), round(float(r["abs_g0"]), 3)] for _, r in t2_other.dropna(subset=["bp_rp0", "abs_g0"]).iterrows()],
            "t1": [[round(float(r["bp_rp0"]), 3), round(float(r["abs_g0"]), 3)] for _, r in t1.dropna(subset=["bp_rp0", "abs_g0"]).iterrows()],
            "pm_curve": pm_curve,
            "wd": [round(float(wd_row["bp_rp0"]), 3), round(float(wd_row["abs_g0"]), 3)],
            "rv_host": [round(float(rv_row["bp_rp0"]), 3), round(float(rv_row["abs_g0"]), 3)],
        },
        "wd_orbit": {
            "cov": cov_orbits,
            "best": [[round(float(x), 3), round(float(y), 3)] for x, y in zip(bx, by)],
            "transits": [[round(float(x), 3), round(float(y), 3)] for x, y in zip(tx, ty)],
        },
        "rv_case": {
            "points": [
                [round(float(phase[i]), 4), round(float(g["radial_velocity"].iloc[i]), 2), round(float(g["radial_velocity_error"].iloc[i]), 2)]
                for i in range(len(g))
            ],
            "jump_pair": [jump_idx, jump_idx + 1],
            "jump_dt_hr": round(float(dt_days[jump_idx] * 24.0), 2),
            "jump_drv_kms": round(float(drv[jump_idx]), 1),
            "curve": [[round(float(phf[i]), 4), round(float(rv_curve[i]), 2)] for i in range(len(phf))],
        },
    }


def prepare_spin_orbit_data() -> dict:
    pdir = PROJECTS["spin_orbit"]["dir"] / "data"
    stats = json.loads((pdir / "spin_orbit_summary_stats.json").read_text(encoding="utf-8"))

    ms_raw = pd.read_csv(pdir / "gaia_dr4_ms_spin_orbit.csv.gz", low_memory=False)
    kep_raw = pd.read_csv(pdir / "kepler_gaia_dr4_spin_orbit.csv", low_memory=False)
    wdc_raw = pd.read_csv(pdir / "wd_ms_post_mt_spin_orbit.csv", low_memory=False)

    for d in (ms_raw, kep_raw, wdc_raw):
        d["sini"] = np.sin(np.radians(pd.to_numeric(d["inclination"], errors="coerce")))
        d["mg"] = (
            pd.to_numeric(d["phot_g_mean_mag"], errors="coerce")
            + 5.0 * np.log10(pd.to_numeric(d["parallax"], errors="coerce").clip(lower=1e-6))
            - 10.0
        )
        d["is_eb"] = d["is_eb"].astype(bool) if "is_eb" in d.columns else False

    def ms_cmd_cut(df: pd.DataFrame) -> pd.Series:
        return (
            df["bp_rp"].between(0.50, 3.00)
            & (df["mg"] > 2.8 * df["bp_rp"] + 0.5)
            & (df["mg"] < 13.5)
            & (df["parallax"] > 0.2)
        )

    orb = ms_raw[
        (ms_raw["solution_type"] == "Orbital")
        & (~ms_raw["is_eb"])
        & (ms_raw["period"] > 50.0)
        & (ms_raw["inclination_error"] < 12.0)
        & ms_cmd_cut(ms_raw)
        & (ms_raw["max_activity_index_g"] > 0)
        & (ms_raw["best_rotation_period"] > 0)
    ]
    kc = kep_raw[
        kep_raw["solution_type"].isin(["Orbital", "AstroSpectroSB1"])
        & (~kep_raw["is_eb"])
        & (kep_raw["period"] > 50.0)
        & (kep_raw["inclination_error"] < 12.0)
        & ms_cmd_cut(kep_raw)
        & (kep_raw["Sph"] > 0)
        & (kep_raw["Prot"] > 0)
    ]
    wdc_ast = wdc_raw[
        wdc_raw["solution_type"].isin(["Orbital", "AstroSpectroSB1"]) & (~wdc_raw["is_eb"])
    ]
    wd_rot = wdc_ast[
        wdc_ast["max_activity_index_g"].notna()
        & (wdc_ast["max_activity_index_g"] > 0)
        & (wdc_ast["period"] > 200.0)
        & (wdc_ast["inclination_error"] < 12.0)
        & ms_cmd_cut(wdc_ast)
    ]

    rng = np.random.default_rng(2026)

    def boot_med_ci(vals: np.ndarray, n_boot: int = 1200) -> tuple[float, float, float]:
        v = np.asarray(vals, dtype=float)
        v = v[np.isfinite(v)]
        med = float(np.median(v))
        idx = rng.integers(0, len(v), size=(n_boot, len(v)))
        meds = np.median(v[idx], axis=1)
        lo, hi = np.percentile(meds, [16.0, 84.0])
        return med, float(lo), float(hi)

    def bin_rel_amp(df: pd.DataFrame, col: str, edges: list[float]) -> dict:
        ref = float(df[col].median())
        xs, ys, los, his = [], [], [], []
        for lo_e, hi_e in zip(edges[:-1], edges[1:]):
            s = df[(df["sini"] >= lo_e) & (df["sini"] < hi_e)]
            if len(s) < 6:
                continue
            m, p16, p84 = boot_med_ci(s[col].to_numpy() / ref)
            xs.append(round(float(s["sini"].median()), 4))
            ys.append(round(m, 4))
            los.append(round(p16, 4))
            his.append(round(p84, 4))
        return {"x": xs, "y": ys, "lo": los, "hi": his}

    edges_fine = [0.0, 0.45, 0.65, 0.80, 0.90, 0.96, 1.001]
    edges_coarse = [0.0, 0.55, 0.78, 0.91, 1.001]
    tomo = {
        "gaia_orb": bin_rel_amp(orb, "max_activity_index_g", edges_fine),
        "kepler_50_400": bin_rel_amp(kc[kc["period"] <= 400.0], "Sph", edges_coarse),
        "wd_all": bin_rel_amp(wd_rot, "max_activity_index_g", edges_coarse),
        "spot_curve": stats["illustrative_spot_curve"],
    }

    wd_e_circ_med = round(float(wd_rot[wd_rot["eccentricity"] < 0.08]["eccentricity"].median()), 4)
    wd_e_ecc_med = round(float(wd_rot[wd_rot["eccentricity"] > 0.15]["eccentricity"].median()), 4)

    m_edges = [0.42, 0.50, 0.55, 0.60, 0.66, 0.75, 0.95]

    def bin_me(df_in: pd.DataFrame) -> dict:
        xs, ys, los, his = [], [], [], []
        for lo_m, hi_m in zip(m_edges[:-1], m_edges[1:]):
            s = df_in[(df_in["m2_msun"] >= lo_m) & (df_in["m2_msun"] < hi_m)]
            if len(s) < 8:
                continue
            m, p16, p84 = boot_med_ci(s["eccentricity"].to_numpy())
            xs.append(round(float(s["m2_msun"].median()), 4))
            ys.append(round(m, 4))
            los.append(round(p16, 4))
            his.append(round(p84, 4))
        return {"x": xs, "y": ys, "lo": los, "hi": his}

    wd_long = wdc_ast[wdc_ast["period"].between(1100.0, 2600.0) & wdc_ast["m2_msun"].between(0.35, 1.30)]
    wd_short = wdc_ast[wdc_ast["period"].between(450.0, 1000.0) & wdc_ast["m2_msun"].between(0.35, 1.30)]
    ms_e_med_long = round(float(orb[orb["period"].between(1100.0, 2600.0)]["eccentricity"].median()), 4)

    return {
        "stats": stats,
        "tomography": tomo,
        "wd_ecc_meds": {"circ": wd_e_circ_med, "ecc": wd_e_ecc_med},
        "wd_me": {
            "ms_median_e": ms_e_med_long,
            "solar": bin_me(wd_long[wd_long["mg"].between(4.0, 6.2)]),
            "kdwarf": bin_me(wd_long[wd_long["mg"].between(6.2, 8.5)]),
            "short": bin_me(wd_short),
        },
    }


def prepare_slivan_resonance_data() -> dict:
    from scipy.optimize import curve_fit

    pdir = PROJECTS["slivan_resonance"]["dir"] / "data"
    stats = json.loads((pdir / "summary_stats.json").read_text(encoding="utf-8"))
    g4 = pd.read_csv(pdir / "gaia_dr4_mainbelt_spins.csv.gz")
    ext = pd.read_csv(pdir / "external_spin_crossval.csv.gz")

    lam_c2_deg = float(stats["theory_laplace_lagrange_s6"]["lambda_C2_deg"])
    lam_c2 = math.radians(lam_c2_deg)

    g4["sin_i_ecl"] = np.sin(np.deg2rad(g4["i_ecl"]))
    g4["sin_beta"] = np.sin(np.deg2rad(g4["pole_lat"]))
    g4["Q"] = g4["abs_P"] * (g4["a_osc"] ** (-3.0)) * ((1.0 - g4["e_osc"] ** 2) ** (-1.5))
    g4["X"] = g4["Q"] * g4["sin_beta"]

    # Exact 16 major AstDyS/Nesvorny family bounding boxes from 02_analyze_and_make_figure.py
    major_boxes = [
        (2.15, 2.34, 0.04, 0.14, 0.08, 0.22),
        (2.25, 2.49, 0.09, 0.15, 0.06, 0.15),
        (2.28, 2.49, 0.01, 0.08, 0.10, 0.23),
        (2.33, 2.48, 0.00, 0.05, 0.12, 0.20),
        (2.52, 2.75, 0.18, 0.26, 0.10, 0.20),
        (2.50, 2.68, 0.23, 0.29, 0.05, 0.15),
        (2.60, 2.72, 0.18, 0.23, 0.13, 0.22),
        (2.70, 2.82, 0.14, 0.19, 0.10, 0.17),
        (2.74, 2.82, 0.12, 0.16, 0.17, 0.24),
        (2.82, 2.96, 0.01, 0.07, 0.01, 0.11),
        (2.95, 3.09, 0.14, 0.21, 0.03, 0.13),
        (3.05, 3.25, 0.00, 0.06, 0.09, 0.23),
        (3.06, 3.25, 0.06, 0.12, 0.08, 0.19),
        (3.14, 3.20, 0.14, 0.18, 0.04, 0.10),
        (1.80, 2.02, 0.30, 0.45, 0.00, 0.15),
        (2.25, 2.45, 0.34, 0.46, 0.15, 0.35),
    ]
    in_fam = np.zeros(len(g4), dtype=bool)
    for a0, a1, si0, si1, e0, e1 in major_boxes:
        in_fam |= (
            (g4["a_osc"] >= a0) & (g4["a_osc"] <= a1)
            & (g4["sin_i_ecl"] >= si0) & (g4["sin_i_ecl"] <= si1)
            & (g4["e_osc"] >= e0) & (g4["e_osc"] <= e1)
        )
    g4["is_bg_box"] = (~in_fam) & (g4["fam"] == -1)

    pro = g4[g4["prograde"] == 1]
    ret = g4[g4["prograde"] == 0]
    g4_mo = g4[g4["a_osc"] >= 2.5].copy()
    pro_mo = g4_mo[g4_mo["prograde"] == 1]
    ret_mo = g4_mo[g4_mo["prograde"] == 0]

    # 1. Obliquity |beta| step histogram (flags=0, 18 bins, 0..90 deg)
    b_edges = np.linspace(0.0, 90.0, 19)
    h_pro, _ = np.histogram(pro["pole_lat"], bins=b_edges, density=True)
    h_ret, _ = np.histogram(ret["pole_lat"], bins=b_edges, density=True)
    beta_hist = {
        "edges": [round(float(x), 1) for x in b_edges],
        "pro_pct_deg": [round(float(y * 100.0), 4) for y in h_pro],
        "ret_pct_deg": [round(float(y * 100.0), 4) for y in h_ret],
    }

    # 2. Fixed-(P in [6,12]h, H_G in [13.5,15.0]) controlled radial Keplerian trend
    ph_all = g4[(g4["abs_P"] >= 6.0) & (g4["abs_P"] <= 12.0) & (g4["H"] >= 13.5) & (g4["H"] <= 15.0)]
    ph_p, ph_r = ph_all[ph_all["prograde"] == 1], ph_all[ph_all["prograde"] == 0]
    a_edges = np.array([2.10, 2.35, 2.50, 2.68, 2.825, 2.958, 3.12, 3.30])
    rad_ph_rows = []
    for i in range(len(a_edges) - 1):
        gp = ph_p[(ph_p["a_osc"] >= a_edges[i]) & (ph_p["a_osc"] < a_edges[i + 1])]
        gr = ph_r[(ph_r["a_osc"] >= a_edges[i]) & (ph_r["a_osc"] < a_edges[i + 1])]
        if len(gp) >= 20 and len(gr) >= 20:
            rad_ph_rows.append({
                "a_mid": round(float(0.5 * (a_edges[i] + a_edges[i + 1])), 4),
                "pro_med": round(float(gp["pole_lat"].median()), 2),
                "pro_se": round(float(1.253 * gp["pole_lat"].std() / np.sqrt(len(gp))), 2),
                "ret_med": round(float(gr["pole_lat"].median()), 2),
                "ret_se": round(float(1.253 * gr["pole_lat"].std() / np.sqrt(len(gr))), 2),
            })

    # 3. Middle/Outer (a >= 2.5 AU) Q resonance spectrum + log-Gaussian fit + DR3 both-pole H2
    log_edges = np.linspace(np.log10(0.08), np.log10(3.50), 22)
    q_edges = 10.0 ** log_edges
    dr4_q_mo = []
    for i in range(len(q_edges) - 1):
        gp = pro_mo[(pro_mo["Q"] >= q_edges[i]) & (pro_mo["Q"] < q_edges[i + 1])]
        gr = ret_mo[(ret_mo["Q"] >= q_edges[i]) & (ret_mo["Q"] < q_edges[i + 1])]
        if len(gp) >= 30 and len(gr) >= 30:
            qm = float(np.sqrt(q_edges[i] * q_edges[i + 1]))
            c2p = np.cos(2.0 * (np.deg2rad(gp["pole_long"]) - lam_c2))
            c2r = np.cos(2.0 * (np.deg2rad(gr["pole_long"]) - lam_c2))
            c1p = np.cos(np.deg2rad(gp["pole_long"]) - lam_c2)
            c1r = np.cos(np.deg2rad(gr["pole_long"]) - lam_c2)
            dr4_q_mo.append({
                "q": round(qm, 5),
                "dC2": round(float(c2p.mean() - c2r.mean()), 4),
                "se2": round(float(np.sqrt(c2p.var(ddof=1) / len(gp) + c2r.var(ddof=1) / len(gr))), 4),
                "dC1": round(float(c1p.mean() - c1r.mean()), 4),
                "se1": round(float(np.sqrt(c1p.var(ddof=1) / len(gp) + c1r.var(ddof=1) / len(gr))), 4),
            })

    def gauss_log(logx, amp, mu, sig, c0):
        return c0 + amp * np.exp(-0.5 * ((logx - mu) / sig) ** 2)

    lq_arr = np.log10([r["q"] for r in dr4_q_mo])
    y2_arr = np.array([r["dC2"] for r in dr4_q_mo])
    se2_arr = np.array([r["se2"] for r in dr4_q_mo])
    popt_q, _ = curve_fit(
        gauss_log, lq_arr, y2_arr,
        p0=[0.20, np.log10(0.43), 0.14, 0.0],
        sigma=se2_arr, absolute_sigma=True,
    )
    lq_grid = np.linspace(np.log10(0.08), np.log10(3.50), 140)
    fit_curve_q = [
        [round(float(10.0 ** lv), 5), round(float(gauss_log(lv, *popt_q)), 4)]
        for lv in lq_grid
    ]

    # Corrected DR3 convex unbiased both-pole H2 spectrum vs Q (a >= 2.5 AU)
    d23 = ext[ext["catalog"] == "DR3_convex_D23"].copy()
    d23["pro"] = (d23["beta1"] > 0).astype(int)
    d23["Q"] = d23["P"] * (d23["a_osc"] ** -3) * ((1.0 - d23["e_osc"] ** 2) ** -1.5)
    d23_mo = d23[d23["a_osc"] >= 2.5].copy()
    d23_edges = np.array([0.08, 0.16, 0.24, 0.34, 0.45, 0.58, 0.78, 1.15, 2.20, 3.50])
    dr3_q_mo = []
    for i in range(len(d23_edges) - 1):
        sub_b = d23_mo[(d23_mo["Q"] >= d23_edges[i]) & (d23_mo["Q"] < d23_edges[i + 1])]
        is_p = sub_b["pro"].to_numpy() == 1
        if is_p.sum() >= 25 and (~is_p).sum() >= 25:
            l1 = np.deg2rad(sub_b["lambda1"].to_numpy()) * 2.0
            has2 = np.isfinite(sub_b["lambda2"].to_numpy())
            l2 = np.deg2rad(np.where(has2, sub_b["lambda2"].to_numpy(), 0.0)) * 2.0
            c = np.where(has2, 0.5 * (np.cos(l1) + np.cos(l2)), np.cos(l1))
            s = np.where(has2, 0.5 * (np.sin(l1) + np.sin(l2)), np.sin(l1))
            cp, sp_v = c[is_p], s[is_p]
            cr, sr_v = c[~is_p], s[~is_p]
            dc, ds = float(cp.mean() - cr.mean()), float(sp_v.mean() - sr_v.mean())
            S = np.cov(cp, sp_v, ddof=1) / len(cp) + np.cov(cr, sr_v, ddof=1) / len(cr)
            ct, st = math.cos(2.0 * lam_c2), math.sin(2.0 * lam_c2)
            proj = dc * ct + ds * st
            se = math.sqrt(max(ct * ct * S[0, 0] + st * st * S[1, 1] + 2.0 * ct * st * S[0, 1], 0.0))
            dr3_q_mo.append({
                "q": round(float(np.sqrt(d23_edges[i] * d23_edges[i + 1])), 5),
                "dC2": round(float(proj), 4),
                "se2": round(float(se), 4),
            })

    # 4. Middle/Outer (a >= 2.5 AU) ecliptic longitude 30-deg histograms
    s6_mid_mo = g4_mo[
        (g4_mo["X"] >= 0.20) & (g4_mo["X"] <= 0.55)
        & (g4_mo["pole_lat"] >= 20.0) & (g4_mo["pole_lat"] <= 65.0)
    ]
    s6_bg_mo = s6_mid_mo[s6_mid_mo["is_bg_box"]]
    out_s6_mo = g4_mo[g4_mo["X"] > 0.75]
    lam_edges = np.linspace(0.0, 360.0, 13)
    lam_mids = [round(float(m), 1) for m in 0.5 * (lam_edges[:-1] + lam_edges[1:])]

    def pct_hist(vals: np.ndarray) -> dict:
        h, _ = np.histogram(vals, bins=lam_edges)
        n = len(vals)
        p = h / n * 100.0
        se = np.sqrt(h * (1.0 - h / n)) / n * 100.0
        return {
            "n": int(n),
            "pct": [round(float(v), 3) for v in p],
            "se": [round(float(v), 3) for v in se],
        }

    lambda_hist_mo = {
        "mids": lam_mids,
        "pro_s6": pct_hist(s6_mid_mo[s6_mid_mo["prograde"] == 1]["pole_long"].to_numpy()),
        "bg_s6": pct_hist(s6_bg_mo[s6_bg_mo["prograde"] == 1]["pole_long"].to_numpy()),
        "ret_s6": pct_hist(s6_mid_mo[s6_mid_mo["prograde"] == 0]["pole_long"].to_numpy()),
        "out_s6": pct_hist(out_s6_mo[out_s6_mo["prograde"] == 1]["pole_long"].to_numpy()),
    }

    return {
        "stats": stats,
        "beta_hist": beta_hist,
        "radial_ph_bins": rad_ph_rows,
        "q_spectrum": {
            "dr4_mo": dr4_q_mo,
            "dr3_mo": dr3_q_mo,
            "fit_curve": fit_curve_q,
            "ablation": stats["resonance_line_Q_vs_X"]["sin_beta_ablation_20bin"],
        },
        "lambda_hist_mo": lambda_hist_mo,
        "inc_mo_bins": stats["inclination_mirror_breaking_mid_outer_ecl"],
        "yorp_mo_bins": stats["yorp_size_window"]["middle_outer_a_ge_2.5"],
        "yorp_in_bins": stats["yorp_size_window"]["inner_lt_2.5"],
    }


def prepare_desi_fluxcalib_data() -> dict:
    from scipy import stats as sp_stats
    from scipy.optimize import minimize_scalar

    pdir = PROJECTS["desi_fluxcalib"]["dir"] / "data"
    summary = json.loads((pdir / "summary_stats.json").read_text(encoding="utf-8"))
    fc48 = pd.read_csv(pdir / "fluxcalib_sky_audit_48petals.csv")
    df12 = pd.read_csv(pdir / "cframe_12petal_stdstar_and_wd_audit.csv")
    exgal = pd.read_csv(pdir / "exgal_stack_profiles.csv")
    wdrv = pd.read_csv(pdir / "desi_wd_rv_dipole_sample.csv.gz")
    wdms = pd.read_csv(pdir / "desi_wd_x_gaiadr4_wdms.csv")
    kin = pd.read_csv(pdir / "desi_kinematics_vgr_audit.csv.gz")

    c_kms = 299792.458
    w_ha, w_hb, w_hg, w_hd, w_he = 6564.614, 4862.683, 4341.684, 4102.892, 3971.202

    # 1. 48-petal FLUXCALIB scatter + dipole fit ribbon
    fc_dip = summary["fluxcalib_48petals"]["dipole"]
    nv_line = np.linspace(-0.88, 0.88, 60)
    y_line = fc_dip["c0"] + fc_dip["dV"] * nv_line
    y_se = np.sqrt(
        np.maximum(
            0.0,
            fc_dip["se_c0"] ** 2
            + (fc_dip["se_dV"] * nv_line) ** 2
            + 2.0 * fc_dip["cov_c0_dV"] * nv_line,
        )
    )
    petals48 = [
        {
            "nv": round(float(r["nV"]), 4),
            "vc": round(float(r["v_cent"]), 2),
            "vs": round(float(r["v_std_med"]), 2),
            "prog": str(r["PROGRAM"]),
            "dip": round(float(r["dip_pct"]), 2),
        }
        for _, r in fc48.iterrows()
    ]

    # Rest-frame v_std_med stacks across H-alpha..H-delta (exact match to 02_analyze_and_make_figure.py)
    v_rel = np.arange(-300.0, 301.0, 10.0)

    def stack_48(prefix: str, norm_shoulders: bool) -> np.ndarray:
        v_cols = sorted(
            [c for c in fc48.columns if c.startswith(prefix)],
            key=lambda s: int(s.split("_")[-1]),
        )
        v_orig = np.array([int(c.split("_")[-1]) for c in v_cols], dtype=float)
        rows = []
        for _, row in fc48.dropna(subset=["v_std_med"]).iterrows():
            prof = row[v_cols].values.astype(float)
            rows.append(
                np.interp(v_rel, v_orig - float(row["v_std_med"]), prof, left=np.nan, right=np.nan)
            )
        med = np.nanmedian(np.asarray(rows, dtype=float), axis=0)
        if norm_shoulders:
            m_sh = (np.abs(v_rel) >= 150.0) & (np.abs(v_rel) <= 260.0)
            med = med / float(np.nanmedian(med[m_sh]))
        return np.nan_to_num(med, nan=1.0)

    cr_ha = stack_48("hf_", False)
    cr_hb = stack_48("hb_hf_", True)
    cr_hg = stack_48("hg_hf_", True)
    cr_hd = stack_48("hd_hf_", True)

    # 2. Extragalactic genuine pre-calib sframe vs DESI DR1 cframe profiles
    def pack_exgal(label: str) -> dict:
        g = exgal[(exgal["label"] == label) & (exgal["v_kms"].abs() <= 235.0)].sort_values("v_kms")
        return {
            "v": [round(float(x), 1) for x in g["v_kms"].values],
            "sframe": [round(float(x), 2) for x in g["sframe_med_pct"].values],
            "sframe_se": [round(float(x), 2) for x in g["sframe_se_pct"].values],
            "cframe": [round(float(x), 2) for x in g["cframe_med_pct"].values],
            "cframe_se": [round(float(x), 2) for x in g["cframe_se_pct"].values],
            "pred": [round(float(x), 2) for x in g["fluxcalib_pred_pct"].values],
            "meta": summary["exgal_stacks"][label],
        }

    # 3. White dwarf binned dipole series + Gaia DR4 WD+MS
    wdrv["dRB"] = wdrv["RV_R"] - wdrv["RV_B"]
    da = wdrv[wdrv["specType"] == "DA"].copy()
    db = wdrv[wdrv["specType"] == "DB"].copy()
    w_clean = wdms[
        (wdms["RV_B_error"] > 0)
        & (wdms["RV_B_error"] < 30)
        & (wdms["RV_R_error"] < 30)
        & (wdms["err_B"].abs() < 100)
        & (wdms["err_R"].abs() < 100)
    ].copy()

    def bin_nv(df_in: pd.DataFrame, ycol: str, edges: np.ndarray, xshift: float = 0.0) -> dict:
        xs, ys, es = [], [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = df_in[(df_in["nV"] >= lo) & (df_in["nV"] < hi)].dropna(subset=[ycol, "nV"])
            if len(b) >= 8:
                vals = b[ycol].values
                med = np.median(vals)
                mad = 1.4826 * np.median(np.abs(vals - med))
                keep = np.abs(vals - med) < 4.0 * max(mad, 5.0)
                if keep.sum() >= 5:
                    xs.append(round(float(b["nV"].values[keep].mean()) + xshift, 4))
                    ys.append(round(float(vals[keep].mean()), 2))
                    es.append(round(float(vals[keep].std() / np.sqrt(keep.sum())), 2))
        return {"x": xs, "y": ys, "se": es}

    edges_da = np.array([-0.85, -0.55, -0.30, -0.10, 0.10, 0.30, 0.55, 0.88])
    edges_db = np.array([-0.85, -0.35, 0.0, 0.35, 0.88])
    edges_wm = np.array([-0.85, -0.25, 0.10, 0.40, 0.88])

    # 4. Exact empirical dual-arm forward model (matches 02_analyze_and_make_figure.py)
    def da_prof(w, w0, v_wd, A1, s1, A2, s2):
        wc = w0 * (1.0 + v_wd / c_kms)
        return 1.0 - A1 * np.exp(-0.5 * ((w - wc) / s1) ** 2) - A2 * np.exp(-0.5 * ((w - wc) / s2) ** 2)

    def fit_huber_1(w, f_obs, w0, params, delta=0.05):
        def loss(v):
            r = f_obs - da_prof(w, w0, v, *params)
            ar = np.abs(r)
            return float(np.sum(np.where(ar <= delta, 0.5 * r * r, delta * (ar - 0.5 * delta))))
        return float(minimize_scalar(loss, bounds=(-350.0, 350.0), method="bounded").x)

    def fit_huber_b(w_list, f_list, w0_list, params, delta=0.05):
        def loss(v):
            r = np.concatenate([f - da_prof(w, w0, v, *params) for w, f, w0 in zip(w_list, f_list, w0_list)])
            ar = np.abs(r)
            return float(np.sum(np.where(ar <= delta, 0.5 * r * r, delta * (ar - 0.5 * delta))))
        return float(minimize_scalar(loss, bounds=(-350.0, 350.0), method="bounded").x)

    m_da = np.abs(da["RV_B"] - da["RV_B"].median()) < 4.0 * max(
        1.4826 * np.abs(da["RV_B"] - da["RV_B"].median()).median(), 5.0
    )
    sl_vw = sp_stats.linregress(da.loc[m_da, "nV"], da.loc[m_da, "RV_B"])
    sl_fc = sp_stats.linregress(fc48["nV"], fc48["v_std_med"])

    w_a = np.arange(w_ha - 20.0, w_ha + 20.1, 0.8)
    w_b_list = [
        np.arange(w_hb - 20.0, w_hb + 20.1, 0.8),
        np.arange(w_hg - 20.0, w_hg + 20.1, 0.8),
        np.arange(w_hd - 20.0, w_hd + 20.1, 0.8),
        np.arange(w_he - 20.0, w_he + 20.1, 0.8),
    ]
    w0_b_list = [w_hb, w_hg, w_hd, w_he]
    vpix_a = c_kms * (w_a - w_ha) / w_ha
    vpix_b = [c_kms * (w - w0) / w0 for w, w0 in zip(w_b_list, w0_b_list)]

    nv_grid = np.linspace(-0.85, 0.85, 35)
    dv_grid = np.linspace(-260.0, 280.0, 55)
    ca_0 = np.interp(vpix_a, v_rel, cr_ha, left=1.0, right=1.0)

    disp_runs, net_runs = [], []
    for _, row in df12.iterrows():
        pa = (float(row["ha_A1"]), float(row["ha_s1"]), float(row["ha_A2"]), float(row["ha_s2"]))
        pb = (float(row["hb_A1"]), float(row["hb_s1"]), float(row["hb_A2"]), float(row["hb_s2"]))
        disp_runs.append([fit_huber_1(w_a, da_prof(w_a, w_ha, dv, *pa) / ca_0, w_ha, pa) - dv for dv in dv_grid])
        d_net = []
        for nv in nv_grid:
            v_wd = sl_vw.intercept + sl_vw.slope * nv
            v_cr = sl_fc.intercept + sl_fc.slope * nv
            ca = np.interp(vpix_a - v_cr, v_rel, cr_ha, left=1.0, right=1.0)
            cb = np.interp(vpix_b[0] - v_cr, v_rel, cr_hb, left=1.0, right=1.0)
            cg = np.interp(vpix_b[1] - v_cr, v_rel, cr_hg, left=1.0, right=1.0)
            cd = np.interp(vpix_b[2] - v_cr, v_rel, cr_hd, left=1.0, right=1.0)
            dR = fit_huber_1(w_a, da_prof(w_a, w_ha, v_wd, *pa) / ca, w_ha, pa) - v_wd
            f_b = [
                da_prof(w_b_list[0], w_hb, v_wd, *pb) / cb,
                da_prof(w_b_list[1], w_hg, v_wd, *pb) / cg,
                da_prof(w_b_list[2], w_hd, v_wd, *pb) / cd,
                da_prof(w_b_list[3], w_he, v_wd, *pb),
            ]
            dB = fit_huber_b(w_b_list, f_b, w0_b_list, pb) - v_wd
            d_net.append(dR - dB)
        net_runs.append(d_net)

    disp_mat = np.asarray(disp_runs, dtype=float)
    net_mat = np.asarray(net_runs, dtype=float)

    # 5. Dispersion Gaia bins & direct 12-WD de-artifacting points
    w_disp = wdms[wdms["err_R"].abs() < 80].copy()
    w_disp["v_true"] = w_disp["ms_rv"] + w_disp["v_GR"]
    w_disp["dv_true"] = w_disp["v_true"] - (fc_dip["c0"] + fc_dip["dV"] * w_disp["nV"])
    dv_edges = np.array([-220, -60, -10, 40, 100, 170, 260])
    dxs, dys, des = [], [], []
    for lo, hi in zip(dv_edges[:-1], dv_edges[1:]):
        s = w_disp[(w_disp["dv_true"] >= lo) & (w_disp["dv_true"] < hi)].dropna(subset=["dv_true", "err_R"])
        if len(s) >= 8:
            dxs.append(round(float(s["dv_true"].mean()), 1))
            dys.append(round(float(s["err_R"].mean()), 2))
            des.append(round(float(s["err_R"].std() / np.sqrt(len(s))), 2))

    # 6. Kinematics v_GR audit bins (vrad_kin - RV vs true v_GR)
    diff_rad = kin["vrad_kin"] - kin["RV"]
    vgr_edges = np.array([12, 22, 30, 40, 55, 75, 110, 175])
    kx, ky, ke = [], [], []
    for lo, hi in zip(vgr_edges[:-1], vgr_edges[1:]):
        m_ = (kin["v_GR"] >= lo) & (kin["v_GR"] < hi)
        if m_.sum() >= 10:
            kx.append(round(float(kin.loc[m_, "v_GR"].median()), 1))
            ky.append(round(float(diff_rad.loc[m_].median()), 2))
            ke.append(round(float(1.253 * diff_rad.loc[m_].std() / np.sqrt(m_.sum())), 2))

    return {
        "stats": summary,
        "petals48": {
            "points": petals48,
            "line_nv": [round(float(x), 4) for x in nv_line],
            "line_y": [round(float(x), 2) for x in y_line],
            "line_lo": [round(float(x), 2) for x in (y_line - y_se)],
            "line_hi": [round(float(x), 2) for x in (y_line + y_se)],
        },
        "crater_stack": {
            "v_rel": [round(float(x), 1) for x in v_rel],
            "ha_pct": [round(float((x - 1.0) * 100.0), 2) for x in cr_ha],
            "hb_pct": [round(float((x - 1.0) * 100.0), 2) for x in cr_hb],
        },
        "exgal": {
            "rot": pack_exgal("EXP089879_rot"),
            "anti": pack_exgal("EXP109253_antirot"),
            "all4": [
                summary["exgal_stacks"]["EXP089879_rot"],
                summary["exgal_stacks"]["EXP109253_antirot"],
                summary["exgal_stacks"]["EXP113397_rot"],
                summary["exgal_stacks"]["EXP122287_antirot"],
            ],
        },
        "wd_dipole": {
            "da": bin_nv(da, "dRB", edges_da),
            "db": bin_nv(db, "dRB", edges_db),
            "gaia_r": bin_nv(w_clean, "err_R", edges_wm, xshift=0.015),
            "gaia_b": bin_nv(w_clean, "err_B", edges_wm, xshift=-0.015),
            "fm_nv": [round(float(x), 4) for x in nv_grid],
            "fm_med": [round(float(x), 2) for x in np.median(net_mat, axis=0)],
            "fm_q25": [round(float(x), 2) for x in np.percentile(net_mat, 25, axis=0)],
            "fm_q75": [round(float(x), 2) for x in np.percentile(net_mat, 75, axis=0)],
        },
        "dispersion": {
            "fm_dv": [round(float(x), 1) for x in dv_grid],
            "fm_med": [round(float(x), 2) for x in np.median(disp_mat, axis=0)],
            "fm_q25": [round(float(x), 2) for x in np.percentile(disp_mat, 25, axis=0)],
            "fm_q75": [round(float(x), 2) for x in np.percentile(disp_mat, 75, axis=0)],
            "gaia_n": int(len(w_disp)),
            "gaia_bins": {"x": dxs, "y": dys, "se": des},
            "direct12": [
                [round(float(r["dv_clean"]), 1), round(float(r["dHa_cal"]), 2), round(float(r["nV"]), 3)]
                for _, r in df12.iterrows()
            ],
        },
        "kinematics": {
            "vgr_bins": {"x": kx, "y": ky, "se": ke},
        },
    }


def prepare_triple_zlk_data() -> dict:
    pdir = PROJECTS["triple_zlk"]["dir"] / "data"
    stats = json.loads((pdir / "summary_stats.json").read_text(encoding="utf-8"))
    df = pd.read_csv(pdir / "gaia_dr4_triple_3d_orbits.csv.gz")

    zlk_crit = math.degrees(math.acos(math.sqrt(3.0 / 5.0)))
    # Derive phi_fold_deg, clean_e_in, both_in_zlk, both_out_zlk, c2w_in_inv, c2w_out_inv if not already columns
    if "phi_fold_deg" not in df.columns:
        df["phi_fold_deg"] = np.minimum(df["phi_min_deg"], 180.0 - df["phi_min_deg"])
    if "clean_e_in" not in df.columns:
        df["clean_e_in"] = (df["e_in"] > 1e-6) & (df["w_err_in_deg"] < 1e4) if "w_err_in_deg" in df.columns else (df["e_in"] > 1e-6)
    if "both_in_zlk" not in df.columns:
        p0 = np.minimum(df["phi_mut_0_deg"], 180.0 - df["phi_mut_0_deg"])
        p1 = np.minimum(df["phi_mut_1_deg"], 180.0 - df["phi_mut_1_deg"])
        df["both_in_zlk"] = (p0 >= zlk_crit) & (p1 >= zlk_crit)
        df["both_out_zlk"] = (p0 < zlk_crit) & (p1 < zlk_crit)
    if "c2w_in_inv" not in df.columns:
        df["c2w_in_inv"] = 0.5 * (np.cos(2.0 * np.deg2rad(df["w_mut_in_0_deg"])) + np.cos(2.0 * np.deg2rad(df["w_mut_in_1_deg"])))
        df["c2w_out_inv"] = 0.5 * (np.cos(2.0 * np.deg2rad(df["w_mut_out_0_deg"])) + np.cos(2.0 * np.deg2rad(df["w_mut_out_1_deg"])))

    rng = np.random.default_rng(2026)

    def boot_med_se(arr: np.ndarray) -> float:
        v = np.asarray(arr, dtype=float)
        v = v[np.isfinite(v)]
        if len(v) < 3:
            return 0.0
        idx = rng.integers(0, len(v), size=(600, len(v)))
        return float(np.std(np.median(v[idx], axis=1)))

    # Act 3: Eccentricity step vs folded mutual inclination
    phi_bins = [(0.0, 12.0), (12.0, 24.0), (24.0, zlk_crit), (zlk_crit, 52.0), (52.0, 68.0), (68.0, 90.01)]
    df_str = df[df["strict_sample"] == True]
    ecc_all, ecc_str = [], []
    for a, b in phi_bins:
        s1 = df[(df["phi_fold_deg"] >= a) & (df["phi_fold_deg"] < b)]
        s2 = df_str[(df_str["phi_fold_deg"] >= a) & (df_str["phi_fold_deg"] < b)]
        ecc_all.append({
            "x": round(float(s1["phi_fold_deg"].median()), 2),
            "y": round(float(s1["e_in"].median()), 4),
            "se": round(boot_med_se(s1["e_in"].values), 4),
            "n": int(len(s1)),
        })
        ecc_str.append({
            "x": round(float(s2["phi_fold_deg"].median()), 2),
            "y": round(float(s2["e_in"].median()), 4),
            "se": round(boot_med_se(s2["e_in"].values), 4),
            "n": int(len(s2)),
        })
    scatter_pts = [
        [round(float(r["phi_fold_deg"]), 2), round(float(r["e_in"]), 3)]
        for _, r in df.dropna(subset=["phi_fold_deg", "e_in"]).iterrows()
    ]
    phi_grid = np.linspace(zlk_crit, 89.5, 80)
    emax_curve = {
        "phi": [round(float(x), 2) for x in phi_grid],
        "emax": [round(float(math.sqrt(max(0.0, 1.0 - (5.0 / 3.0) * (math.cos(math.radians(x)) ** 2)))), 4) for x in phi_grid],
    }

    # Act 4: Branch-averaged twin peaks histogram (dbic_k1 >= 50, clean e_in > 0)
    d50_c = df[(df["dbic_k1"] >= 50.0) & (df["clean_e_in"] == True)]
    z50 = d50_c[d50_c["both_in_zlk"] == True]
    c50 = d50_c[d50_c["both_out_zlk"] == True]
    edges = np.arange(0.0, 361.0, 30.0)
    centers = 0.5 * (edges[:-1] + edges[1:])
    w_in_both = np.r_[z50["w_mut_in_0_deg"].values, z50["w_mut_in_1_deg"].values]
    w_out_both = np.r_[z50["w_mut_out_0_deg"].values, z50["w_mut_out_1_deg"].values]
    h_in, _ = np.histogram(w_in_both, bins=edges, weights=np.full(len(w_in_both), 0.5))
    h_out, _ = np.histogram(w_out_both, bins=edges, weights=np.full(len(w_out_both), 0.5))

    # Act 5: Sharp phase transition across Phi_crit (dbic_k1 >= 50, clean e_in > 0)
    c_bins = [(0.0, 15.0), (15.0, 28.0), (28.0, zlk_crit), (zlk_crit, 52.0), (52.0, 70.0), (70.0, 90.01)]
    phase_bins = []
    for a, b in c_bins:
        s = d50_c[(d50_c["phi_fold_deg"] >= a) & (d50_c["phi_fold_deg"] < b)]
        phase_bins.append({
            "x": round(float(s["phi_fold_deg"].median()), 2),
            "in_y": round(float(s["c2w_in_inv"].mean()), 4),
            "in_se": round(float(s["c2w_in_inv"].std(ddof=1) / math.sqrt(len(s))), 4),
            "out_y": round(float(s["c2w_out_inv"].mean()), 4),
            "out_se": round(float(s["c2w_out_inv"].std(ddof=1) / math.sqrt(len(s))), 4),
            "n": int(len(s)),
        })
    t50 = stats["tiers"]["dbic_ge_50"]
    ode = stats["ode_benchmark"]["non_tp"]
    d50_geom = float(t50["mean_D_exact"])

    return {
        "zlk_crit": round(zlk_crit, 2),
        "ecc_step": {
            "scatter": scatter_pts,
            "all_bins": ecc_all,
            "strict_bins": ecc_str,
            "emax_curve": emax_curve,
        },
        "twin_peaks": {
            "centers": [float(c) for c in centers],
            "h_in": [round(float(v), 2) for v in h_in],
            "h_out": [round(float(v), 2) for v in h_out],
            "uniform": round(float(len(z50) / 12.0), 2),
            "n_zlk": int(len(z50)),
            "peak_to_trough": round(float(stats["hist_dbic50"]["peak_to_trough"]), 2),
        },
        "phase_transition": {
            "bins": phase_bins,
            "ode_circ": round(float(ode["circulating"]["c2w_in_zlk"] * d50_geom), 4),
            "ode_lib": round(float(ode["librating"]["c2w_in_zlk"] * d50_geom), 4),
            "gr_quench": round(float(stats["gr_quenching_clean"]["ge_010_all"]["c2w_in_inv"]), 4),
            "gr_quench_n": int(stats["gr_quenching_clean"]["ge_010_all"]["n_zlk"]),
        },
    }


def prepare_red_giant_lsp_data() -> dict:
    pdir = PROJECTS["red_giant_lsp"]["dir"] / "data"
    stats = json.loads((pdir / "summary_stats.json").read_text(encoding="utf-8"))
    df_p = pd.read_csv(pdir / "gaia_dr4_pulsation_catalog.csv.gz")
    df_ctrl = pd.read_csv(pdir / "gaia_dr4_control_sb1_rvs.csv.gz")
    df_lpv = pd.read_csv(pdir / "gaia_dr4_lpv_rv_hysteresis.csv.gz")

    # Act 3: Direct 3D Astrometric Wobble Guillotine (from summary_stats pillar3 bins)
    p3 = stats["pillar3_astrometric_wobble"]
    wob_bins = []
    for b in p3["bins"]:
        wob_bins.append({
            "a_mid": round(float(b["a_mid"]), 4),
            "lsp_pct": round(100.0 * float(b["lsp_frac"]), 2),
            "lsp_lo": round(100.0 * float(b["lsp_ci"][0]), 2),
            "lsp_hi": round(100.0 * float(b["lsp_ci"][1]), 2),
            "lsp_lbl": f"{b['lsp_k']}/{b['lsp_n']}",
            "acc_pct": round(100.0 * float(b["lsp_frac_incl_acc0"]), 2),
            "acc_lo": round(100.0 * float(b["lsp_ci_incl_acc0"][0]), 2),
            "acc_hi": round(100.0 * float(b["lsp_ci_incl_acc0"][1]), 2),
            "acc_lbl": f"{b['lsp_k_incl_acc0']}",
            "bin_pct": round(100.0 * float(b["bin_frac"]), 2),
            "bin_lo": round(100.0 * float(b["bin_ci"][0]), 2),
            "bin_hi": round(100.0 * float(b["bin_ci"][1]), 2),
            "bin_lbl": f"{b['bin_k']}/{b['bin_n']}",
        })

    # Act 4: 155 deg Antipodal Omega Phase-Locking Histogram
    rg_p = df_p[(df_p["bp_rp"] >= 1.8) & (df_p["period"].between(250.0, 1500.0))]
    o_lsp = rg_p[(rg_p["chemical_type"] == "O") & (rg_p["semi_amplitude_primary"] < 3.5)]
    mira_all = rg_p[rg_p["semi_amplitude_primary"] >= 6.0]
    bins_w = np.linspace(0.0, 360.0, 25)
    centers_w = 0.5 * (bins_w[:-1] + bins_w[1:])
    bw = float(bins_w[1] - bins_w[0])

    def norm_h(series: pd.Series) -> list[float]:
        v = pd.to_numeric(series, errors="coerce").dropna().values % 360.0
        h, _ = np.histogram(v, bins=bins_w)
        return [round(float(x / (len(v) * bw / 360.0)), 3) for x in h]

    e_med = float(o_lsp["eccentricity"].median())
    w_grid = np.linspace(0.0, 360.0, 73)
    ecl_curve = [round(float(1.0 - e_med * math.sin(math.radians(w))), 3) for w in w_grid]

    # Act 5: Universal Reversed BP-RP Color-Hysteresis vs Period
    p4 = stats["pillar4_color_hysteresis"]

    def pack_prof(lst: list[dict]) -> list[dict]:
        return [
            {
                "p": round(float(d["p_med"]), 1),
                "y": round(float(d["median"]), 3),
                "se": round(max(float(d["median_se"]), 0.15), 3),
            }
            for d in lst
        ]

    # Recompute Mira period bins cleanly from df_lpv (same bins as 02_analyze_and_make_figure.py)
    df_lpv["dphi_bp_rp"] = ((np.rad2deg((df_lpv["bp_ph"] - df_lpv["rp_ph"]) % (2.0 * np.pi)) + 180.0) % 360.0) - 180.0
    m1 = df_lpv[df_lpv["match_type"] == "1:1"]
    o1_mira = m1[(m1["chemical_type"] == "O") & (m1["p_rv"].between(200.0, 650.0)) & (m1["rv_amp"] >= 5.0) & (m1["g_amp"] > 0.30)]
    c1_mira = m1[(m1["chemical_type"] == "C") & (m1["p_rv"].between(250.0, 650.0)) & (m1["rv_amp"] >= 5.0) & (m1["g_amp"] > 0.30)]
    rng = np.random.default_rng(20261206)

    def bin_mira(src: pd.DataFrame) -> list[dict]:
        out_m = []
        for plo, phi in [(200, 340), (340, 460), (460, 650)]:
            s = src[src["p_rv"].between(plo, phi)]
            if len(s) >= 12:
                vals = s["dphi_bp_rp"].dropna().values
                meds = np.median(rng.choice(vals, size=(500, len(vals)), replace=True), axis=1)
                out_m.append({
                    "p": round(float(s["p_rv"].median()), 1),
                    "y": round(float(np.median(vals)), 3),
                    "se": round(float(np.std(meds)), 3),
                })
        return out_m

    return {
        "wobble": {
            "bins": wob_bins,
            "n_all": int(p3["n_near_all"]),
            "n_lsp": int(p3["n_near_lsp"]),
            "n_bin": int(p3["n_near_bin"]),
        },
        "omega": {
            "centers": [float(c) for c in centers_w],
            "h_lsp": norm_h(o_lsp["arg_periastron"]),
            "h_mira": norm_h(mira_all["arg_periastron"]),
            "h_ctrl": norm_h(df_ctrl["arg_periastron"]),
            "w_grid": [float(w) for w in w_grid],
            "ecl_curve": ecl_curve,
            "lsp_mean": round(float(stats["pillar1_omega"]["o_lsp"]["mean_deg"]), 1),
            "mira_mean": round(float(stats["pillar1_omega"]["mira_all"]["mean_deg"]), 1),
        },
        "hysteresis": {
            "o_lsp": pack_prof(p4["o_lsp_period_profile"]),
            "c_lsp": pack_prof(p4["c_lsp_period_profile"]),
            "seq_e": pack_prof(p4["seqe_period_profile"]),
            "c_mira": bin_mira(c1_mira),
            "o_mira": bin_mira(o1_mira),
        },
    }


def prepare_red_giant_tidal_wall_data() -> dict:
    pdir = PROJECTS["red_giant_tidal_wall"]["dir"] / "data"
    stats = json.loads((pdir / "summary_stats.json").read_text(encoding="utf-8"))
    df = pd.read_csv(pdir / "gaia_dr4_giant_orbits.csv.gz")
    ms = pd.read_csv(pdir / "gaia_dr4_fg_ms_control.csv.gz")
    xap = pd.read_csv(pdir / "apogee_dr17_distmass_xmatch.csv.gz")

    def solve_m2(fm: float, sini: float, m1: float = 1.2) -> float:
        if not (np.isfinite(fm) and np.isfinite(sini) and np.isfinite(m1) and sini > 0.35 and fm > 0 and m1 > 0.4):
            return float("nan")
        rhs = fm / (sini ** 3)
        m2 = max(0.05, (rhs * (m1 ** 2)) ** (1.0 / 3.0))
        for _ in range(15):
            f = m2 ** 3 - rhs * ((m1 + m2) ** 2)
            fp = 3.0 * (m2 ** 2) - 2.0 * rhs * (m1 + m2)
            if abs(fp) < 1e-12:
                break
            m2 = max(0.01, m2 - f / fp)
        return float(m2)

    def wilson_1sig(k: int, n: int) -> tuple[float, float, float]:
        p = k / n
        den = 1.0 + 1.0 / n
        ctr = (p + 0.5 / n) / den
        hlf = math.sqrt((p * (1.0 - p) + 0.25 / n) / n) / den
        return p, max(0.0, ctr - hlf), min(1.0, ctr + hlf)

    df["sini"] = np.sin(np.deg2rad(df["inclination"].values))
    df["fm_calc"] = 1.0361e-7 * ((1.0 - df["eccentricity"] ** 2) ** 1.5) * (df["semi_amplitude_primary"] ** 3) * df["period"]
    df["m2_dyn"] = [solve_m2(f, s, 1.2) for f, s in zip(df["fm_calc"].values, df["sini"].values)]

    xap["sini"] = np.sin(np.deg2rad(xap["inclination"].values))
    xap["fm_calc"] = 1.0361e-7 * ((1.0 - xap["eccentricity"] ** 2) ** 1.5) * (xap["semi_amplitude_primary"] ** 3) * xap["period"]
    xap["m2_true"] = [solve_m2(f, s, m1) for f, s, m1 in zip(xap["fm_calc"].values, xap["sini"].values, xap["m1_exact"].values)]

    asb = df[(df["solution_type"] == "AstroSpectroSB1") & (df["sini"] > 0.35) & df["m2_dyn"].notna()].copy()
    gsp = asb[asb["teff_gspspec"].notna() & asb["logg_gspspec"].notna() & asb["mh_gspspec"].notna()].copy()
    rc_coef = stats["gsp_rgb_ridgeline"]
    gsp["dteff_gsp"] = gsp["teff_gspspec"] - (
        rc_coef["intercept"] + rc_coef["slope_logg"] * (gsp["logg_gspspec"] - 2.45) + rc_coef["slope_mh"] * gsp["mh_gspspec"]
    )
    spec_rc = gsp[gsp["logg_gspspec"].between(2.20, 2.75) & (gsp["dteff_gsp"] > 80.0) & gsp["mg"].between(-0.1, 0.95)]
    spec_lr = gsp[gsp["logg_gspspec"].between(2.75, 3.35) & (gsp["dteff_gsp"] < 30.0) & gsp["mg"].between(1.3, 2.6)]
    spec_rc_old = spec_rc[(spec_rc["w_vel"].abs() > 30.0) | (spec_rc["alphafe_gspspec"] > 0.12)]
    spec_rc_yng = spec_rc[(spec_rc["w_vel"].abs() < 12.0) & (spec_rc["z_gal"].abs() < 180.0) & (spec_rc["alphafe_gspspec"] < 0.06)]
    rc_cmd = asb[asb["mg"].between(0.15, 0.75) & asb["bp_rp"].between(1.10, 1.38)]

    asb_ap = xap[(xap["solution_type"] == "AstroSpectroSB1") & (xap["sini"] > 0.35)]
    off_rc = asb_ap[asb_ap["in_apogee_rc"]]

    # Act 3: Circular fraction f(e < 0.08) vs Period
    p_edges = np.array([150, 300, 420, 560, 720, 900, 1080, 1320, 1680, 2400])

    def pack_fcirc(sub: pd.DataFrame, edges: np.ndarray) -> list[dict]:
        rows = []
        for a, b in zip(edges[:-1], edges[1:]):
            s = sub[sub["period"].between(a, b)]
            if len(s) >= 12:
                k = int((s["eccentricity"] < 0.08).sum())
                p, lo, hi = wilson_1sig(k, len(s))
                rows.append({
                    "p": round(float(math.sqrt(a * b)), 1),
                    "y": round(100.0 * p, 2),
                    "lo": round(100.0 * lo, 2),
                    "hi": round(100.0 * hi, 2),
                })
        return rows

    # Act 4: Two-channel survival & circularization budget
    p2 = stats["pillar2_tidal_wall_and_budget"]

    def pack_budget(b: dict) -> list[dict]:
        def rerr(k: int, nw: int) -> float:
            return (k / nw) * math.sqrt(1.0 / max(1, k) + 1.0 / max(1, nw))
        return [
            {"v": round(float(b["short_per_wide"]), 3), "se": round(rerr(b["N_short"], b["N_wide"]), 3)},
            {"v": round(float(b["tr_circ_per_wide"]), 3), "se": round(rerr(b["N_tr_circ"], b["N_wide"]), 3)},
            {"v": round(float(b["tr_noncirc_per_wide"]), 3), "se": round(rerr(b["N_tr_noncirc"], b["N_wide"]), 3)},
        ]

    # Act 5: Companion mass vs period & Rappaport (1995) He-WD track
    rng = np.random.default_rng(7)

    def pack_m2(sub: pd.DataFrame, col: str, edges: np.ndarray, e_lo: float | None = None, e_hi: float | None = None, min_n: int = 12) -> list[dict]:
        rows = []
        for a, b in zip(edges[:-1], edges[1:]):
            s = sub[sub["period"].between(a, b)]
            if e_lo is not None:
                s = s[s["eccentricity"] >= e_lo]
            if e_hi is not None:
                s = s[s["eccentricity"] < e_hi]
            v = s[col].dropna().values
            if len(v) >= min_n:
                med = float(np.median(v))
                se = float(np.std(np.median(rng.choice(v, size=(300, len(v)), replace=True), axis=1)))
                rows.append({"p": round(float(math.sqrt(a * b)), 1), "m": round(med, 4), "se": round(se, 4)})
        return rows

    ms_grid = np.linspace(0.16, 0.52, 6000)
    ps_grid = 1.3e5 * (ms_grid ** 6.25) / ((1.0 + 4.0 * (ms_grid ** 4)) ** 1.5)
    p_rap = np.geomspace(180.0, 1450.0, 80)
    m_rap = np.interp(p_rap, ps_grid, ms_grid)

    rc_hs = rc_cmd[(rc_cmd["significance"] > 50) & (rc_cmd["eccentricity_error"] < 0.025)]

    return {
        "cliff": {
            "old_rc": pack_fcirc(spec_rc_old, p_edges),
            "apogee_rc": pack_fcirc(off_rc, np.array([180, 380, 650, 950, 1250, 1750, 2800])),
            "young_rc": pack_fcirc(spec_rc_yng, p_edges),
            "lower_rgb": pack_fcirc(spec_lr, p_edges),
        },
        "budget": {
            "ap_lrgb": pack_budget(p2["apogee_lrgb_budget"]),
            "ap_rc": pack_budget(p2["apogee_rc_budget"]),
            "sp_lrgb": pack_budget(p2["spec_lrgb_budget"]),
            "sp_rc": pack_budget(p2["spec_rc_budget"]),
        },
        "mass_track": {
            "rappaport_p": [round(float(x), 1) for x in p_rap],
            "rappaport_m": [round(float(y), 4) for y in m_rap],
            "lrgb_circ": pack_m2(spec_lr, "m2_dyn", np.array([180, 400, 650, 950, 1300, 2200]), e_hi=0.08, min_n=10),
            "rc_circ": pack_m2(rc_hs, "m2_dyn", np.array([320, 560, 820, 1080, 1450, 2400]), e_hi=0.06, min_n=15),
            "rc_ecc": pack_m2(rc_hs, "m2_dyn", np.array([320, 560, 820, 1080, 1450, 2400]), e_lo=0.25, min_n=15),
        },
    }


DATA_BUILDERS = {
    "gravity": prepare_gravity_data,
    "desi_fluxcalib": prepare_desi_fluxcalib_data,
    "slivan_resonance": prepare_slivan_resonance_data,
    "spin_orbit": prepare_spin_orbit_data,
    "chirality": prepare_chirality_data,
    "euclid_agn": prepare_euclid_agn_data,
    "dark_companions": prepare_dark_companions_data,
    "triple_zlk": prepare_triple_zlk_data,
    "red_giant_lsp": prepare_red_giant_lsp_data,
    "red_giant_tidal_wall": prepare_red_giant_tidal_wall_data,
}


# ---------------------------------------------------------------------------
# Chromium Playwright parallel frame renderer + FFmpeg encoder
# ---------------------------------------------------------------------------

def _launch_browser(p):
    args = ["--hide-scrollbars", "--mute-audio"]
    for ch in ("chrome", "msedge", None):
        try:
            if ch is None:
                return p.chromium.launch(headless=True, args=args)
            return p.chromium.launch(channel=ch, headless=True, args=args)
        except Exception:
            continue
    raise RuntimeError("Could not launch Chrome, Edge, or Playwright Chromium.")


def _render_chunk_worker(task: tuple) -> str:
    html_uri, data_json, frame_start, frame_end, fps, chunk_mp4 = task
    from playwright.sync_api import sync_playwright

    ff_cmd = [
        "ffmpeg", "-y", "-loglevel", "error",
        "-f", "image2pipe", "-vcodec", "png", "-r", str(fps), "-i", "-",
        "-c:v", "libx264", "-crf", "10", "-preset", "ultrafast",
        "-pix_fmt", "yuv420p", chunk_mp4,
    ]
    proc = subprocess.Popen(ff_cmd, stdin=subprocess.PIPE)
    assert proc.stdin is not None

    with sync_playwright() as p:
        browser = _launch_browser(p)
        page = browser.new_page(viewport={"width": 1920, "height": 1080}, device_scale_factor=1)
        page.goto(html_uri, wait_until="load")
        page.evaluate("(d) => { window.EXPLAINER_DATA = d; window.POSTER_MODE = false; }", json.loads(data_json))

        for f in range(frame_start, frame_end):
            t = f / float(fps)
            page.evaluate("(t) => window.renderAt(t)", t)
            png_bytes = page.screenshot(type="png")
            proc.stdin.write(png_bytes)

        browser.close()

    proc.stdin.close()
    ret = proc.wait()
    if ret != 0:
        raise RuntimeError(f"FFmpeg chunk encode failed (exit {ret}) for frames {frame_start}..{frame_end}")
    return chunk_mp4


def render_keyframes_and_poster(project: str, payload: dict, keyframe_dir: Path | None, save_poster: bool) -> None:
    from playwright.sync_api import sync_playwright

    cfg = PROJECTS[project]
    html_uri = cfg["html"].resolve().as_uri()
    out_video_dir = cfg["dir"] / "video"
    out_video_dir.mkdir(parents=True, exist_ok=True)
    if keyframe_dir is not None:
        keyframe_dir.mkdir(parents=True, exist_ok=True)

    with sync_playwright() as p:
        browser = _launch_browser(p)
        page = browser.new_page(viewport={"width": 1920, "height": 1080}, device_scale_factor=1)
        page.goto(html_uri, wait_until="load")
        page.evaluate("(d) => { window.EXPLAINER_DATA = d; }", payload)

        if keyframe_dir is not None:
            page.evaluate("() => { window.POSTER_MODE = false; }")
            for idx, kt in enumerate(cfg["keyframes"], start=1):
                page.evaluate("(t) => window.renderAt(t)", kt)
                kp = keyframe_dir / f"{project}_act{idx}_t{kt:.1f}s.png"
                page.screenshot(path=str(kp), type="png")
            print(f"[{project}] saved {len(cfg['keyframes'])} QA keyframes to {keyframe_dir}")

        if save_poster:
            page.evaluate("() => { window.POSTER_MODE = true; }")
            page.evaluate("(t) => window.renderAt(t)", cfg["poster_time"])
            poster_path = out_video_dir / "poster.png"
            page.screenshot(path=str(poster_path), type="png")
            # Optimize PNG size cleanly via ffmpeg palette/compression? Keep crisp 24-bit RGB PNG via ffmpeg zlevel 9
            tmp_png = out_video_dir / "poster_opt.png"
            subprocess.run(
                [
                    "ffmpeg", "-y", "-loglevel", "error",
                    "-i", str(poster_path), "-compression_level", "9",
                    "-map_metadata", "-1", str(tmp_png),
                ],
                check=True,
            )
            if tmp_png.exists() and tmp_png.stat().st_size < poster_path.stat().st_size:
                shutil.move(str(tmp_png), str(poster_path))
            elif tmp_png.exists():
                tmp_png.unlink()
            print(f"[{project}] saved poster.png ({poster_path.stat().st_size / 1024:.0f} KB)")

        browser.close()


def render_full_video(project: str, payload: dict, fps: int = 30, workers: int = 6, crf: int = 21) -> Path:
    cfg = PROJECTS[project]
    total_frames = int(round(cfg["duration"] * fps))
    html_uri = cfg["html"].resolve().as_uri()
    data_json = json.dumps(payload, separators=(",", ":"))
    out_video_dir = cfg["dir"] / "video"
    out_video_dir.mkdir(parents=True, exist_ok=True)
    final_mp4 = out_video_dir / "explainer.mp4"

    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix=f"explainer_{project}_") as tmp:
        tmp_path = Path(tmp)
        n_workers = max(1, min(workers, total_frames // 30))
        chunk_size = math.ceil(total_frames / n_workers)
        tasks = []
        for wi in range(n_workers):
            fs = wi * chunk_size
            fe = min(total_frames, (wi + 1) * chunk_size)
            if fs >= fe:
                continue
            chunk_mp4 = str(tmp_path / f"chunk_{wi:02d}.mp4")
            tasks.append((html_uri, data_json, fs, fe, fps, chunk_mp4))

        with concurrent.futures.ProcessPoolExecutor(max_workers=len(tasks)) as ex:
            chunk_files = list(ex.map(_render_chunk_worker, tasks))

        concat_list = tmp_path / "concat.txt"
        concat_list.write_text(
            "\n".join(f"file '{Path(cf).as_posix()}'" for cf in chunk_files) + "\n",
            encoding="utf-8",
        )

        # Single final high-efficiency H.264 encode with zero metadata leaks
        def encode_with_crf(use_crf: int) -> None:
            subprocess.run(
                [
                    "ffmpeg", "-y", "-loglevel", "error",
                    "-f", "concat", "-safe", "0", "-i", str(concat_list),
                    "-an",
                    "-c:v", "libx264", "-profile:v", "high", "-level", "4.1",
                    "-crf", str(use_crf), "-preset", "slow",
                    "-pix_fmt", "yuv420p",
                    "-movflags", "+faststart",
                    "-map_metadata", "-1", "-fflags", "+bitexact",
                    str(final_mp4),
                ],
                check=True,
            )

        encode_with_crf(crf)
        size_mb = final_mp4.stat().st_size / (1024 * 1024)
        # Keep git footprint comfortably compact (<6.5 MB) while preserving crisp 1080p quality
        if size_mb > 6.5 and crf < 26:
            encode_with_crf(crf + 3)
            size_mb = final_mp4.stat().st_size / (1024 * 1024)

    dt = time.time() - t0
    print(f"[{project}] rendered {total_frames} frames -> {final_mp4.name} ({size_mb:.2f} MB) in {dt:.1f}s")
    return final_mp4


def main() -> None:
    ap = argparse.ArgumentParser(description="Render 1080p silent explainer videos for astronomy projects.")
    ap.add_argument("--project", choices=list(PROJECTS.keys()), help="Single project to render")
    ap.add_argument("--all", action="store_true", help="Render all explainer videos")
    ap.add_argument("--keyframes-only", action="store_true", help="Only render act keyframes + poster for fast QA")
    ap.add_argument("--keyframe-dir", type=Path, default=None, help="Directory to write QA keyframe PNGs")
    ap.add_argument("--fps", type=int, default=30, help="Frame rate (default 30)")
    ap.add_argument("--workers", type=int, default=6, help="Parallel Chromium worker processes (default 6)")
    ap.add_argument("--crf", type=int, default=21, help="Final H.264 CRF quality (default 21)")
    args = ap.parse_args()

    if not args.project and not args.all:
        ap.error("Specify --project <name> or --all")

    targets = list(PROJECTS.keys()) if args.all else [args.project]
    for proj in targets:
        print(f"=== Preparing real data for {proj} ===")
        payload = DATA_BUILDERS[proj]()
        render_keyframes_and_poster(proj, payload, args.keyframe_dir, save_poster=True)
        if not args.keyframes_only:
            render_full_video(proj, payload, fps=args.fps, workers=args.workers, crf=args.crf)


if __name__ == "__main__":
    main()

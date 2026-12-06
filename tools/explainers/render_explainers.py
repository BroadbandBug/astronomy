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
        "duration": 97.0,
        "poster_time": 4.2,
        "keyframes": [4.5, 19.0, 31.0, 48.5, 65.5, 80.5, 92.5],
    },
    "spin_orbit": {
        "dir": REPO_ROOT / "gaia-dr4-spin-orbit-tomography",
        "html": ENGINE_DIR / "scene_spin_orbit.html",
        "duration": 86.0,
        "poster_time": 4.2,
        "keyframes": [4.5, 19.0, 36.5, 53.0, 68.5, 81.5],
    },
    "chirality": {
        "dir": REPO_ROOT / "gaia-dr4-wide-binary-planet-chirality",
        "html": ENGINE_DIR / "scene_chirality.html",
        "duration": 86.0,
        "poster_time": 4.2,
        "keyframes": [4.5, 20.0, 36.5, 53.5, 68.5, 81.5],
    },
    "euclid_agn": {
        "dir": REPO_ROOT / "euclid-dr1-nir-obscured-agn",
        "html": ENGINE_DIR / "scene_euclid_agn.html",
        "duration": 86.0,
        "poster_time": 4.2,
        "keyframes": [4.5, 19.5, 36.5, 53.0, 68.5, 81.5],
    },
    "dark_companions": {
        "dir": REPO_ROOT / "gaia-dr4-dark-companions",
        "html": ENGINE_DIR / "scene_dark_companions.html",
        "duration": 86.0,
        "poster_time": 4.2,
        "keyframes": [4.5, 19.5, 36.5, 52.5, 67.5, 81.5],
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


DATA_BUILDERS = {
    "gravity": prepare_gravity_data,
    "spin_orbit": prepare_spin_orbit_data,
    "chirality": prepare_chirality_data,
    "euclid_agn": prepare_euclid_agn_data,
    "dark_companions": prepare_dark_companions_data,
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
    ap.add_argument("--all", action="store_true", help="Render all five explainer videos")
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

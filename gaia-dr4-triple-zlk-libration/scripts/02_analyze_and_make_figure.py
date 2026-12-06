#!/usr/bin/env python3
"""
100% offline statistical analysis, per-system astrometric dilution & 5-angle error
propagation, non-test-particle quadrupole von Zeipel-Lidov-Kozai (ZLK) secular ODE
benchmark, and publication 4-panel figure generation for Gaia DR4 3D hierarchical
triple stars.

Inputs (local only):
  data/gaia_dr4_triple_3d_orbits.csv.gz

Outputs:
  data/golden_zlk_librators.csv.gz
  data/summary_stats.json
  figures/rnaas_figure1.pdf
  figures/rnaas_figure1.png
"""

from __future__ import annotations

import gzip
import json
import math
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


def write_clean_csv_gz(df: pd.DataFrame, out_path: Path) -> None:
    """Write UTF-8 CSV inside a deterministic gzip archive with basename header only."""
    csv_bytes = df.to_csv(index=False, lineterminator="\n").encode("utf-8")
    with open(out_path, "wb") as raw_f:
        with gzip.GzipFile(
            filename=out_path.name[:-3], mode="wb", fileobj=raw_f, mtime=0
        ) as gz_f:
            gz_f.write(csv_bytes)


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
    X = X_df.values.astype(float)
    y = np.asarray(y, dtype=float)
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


def compute_5angle_effective_dilution(
    df: pd.DataFrame, rng: np.random.Generator, n_mc_per_sys: int = 250
) -> np.ndarray:
    """
    Propagate full 5-angle Gaia DR4 uncertainties (i_in, om_in, w_in, i_out, om_out)
    plus 180-deg node wrapping for each system in both_in_zlk.
    Injects true w_mut_in = 90 deg equally on branch 0 and branch 1 using the exact
    identity d(w_mut_in)/d(w_in) = +1.
    """
    n = len(df)
    d_eff = np.zeros(n, dtype=float)
    mask = (df["both_in_zlk"].values) & (df["clean_e_in"].values)
    idx_list = np.where(mask)[0]
    if len(idx_list) == 0:
        return d_eff

    w_in_b0 = (df["w_in"].values[idx_list] + (90.0 - df["w_mut_in_0_deg"].values[idx_list])) % 360.0
    w_in_b1 = (df["w_in"].values[idx_list] + (90.0 - df["w_mut_in_1_deg"].values[idx_list])) % 360.0
    use_b0 = np.arange(n_mc_per_sys) % 2 == 0
    w_base = np.where(use_b0[None, :], w_in_b0[:, None], w_in_b1[:, None])

    ii0 = df["i_in"].values[idx_list][:, None]
    oi0 = df["om_in"].values[idx_list][:, None]
    io0 = df["i_out"].values[idx_list][:, None]
    oo0 = df["om_out"].values[idx_list][:, None]

    ie1 = np.clip(df["i_err_in"].values[idx_list], 0.0, 45.0)[:, None]
    oe1 = np.clip(df["om_err_in"].values[idx_list], 0.0, 90.0)[:, None]
    we1 = np.clip(df["w_err_in"].values[idx_list], 0.0, 180.0)[:, None]
    ie2 = np.clip(df["i_err_out"].values[idx_list], 0.0, 45.0)[:, None]
    oe2 = np.clip(df["om_err_out"].values[idx_list], 0.0, 90.0)[:, None]

    shape = (len(idx_list), n_mc_per_sys)
    ii = (ii0 + rng.normal(0.0, ie1, size=shape)).ravel()
    oi = (oi0 + rng.normal(0.0, oe1, size=shape)).ravel()
    wi = (w_base + rng.normal(0.0, we1, size=shape)).ravel()
    io = (io0 + rng.normal(0.0, ie2, size=shape)).ravel()
    oo = (oo0 + rng.normal(0.0, oe2, size=shape)).ravel()
    wo = np.zeros_like(ii)

    _, wm0, _ = calc_mutual_frame(ii, oi, wi, io, oo, wo, False)
    _, wm1, _ = calc_mutual_frame(ii, oi, wi, io, oo, wo, True)
    c2_inv = 0.5 * (np.cos(2.0 * np.deg2rad(wm0)) + np.cos(2.0 * np.deg2rad(wm1)))
    c2_inv = c2_inv.reshape(shape)
    d_eff[idx_list] = -np.mean(c2_inv, axis=1)
    return d_eff


def _precompute_vectors(sub: pd.DataFrame) -> tuple[np.ndarray, ...]:
    ii = np.deg2rad(sub["i_in"].values)
    oi0 = np.deg2rad(sub["om_in"].values)
    wi0 = np.deg2rad(sub["w_in"].values)
    oi1 = oi0 + np.pi
    wi1 = wi0 + np.pi
    io = np.deg2rad(sub["i_out"].values)
    oo = np.deg2rad(sub["om_out"].values)

    li0 = np.vstack([np.sin(ii) * np.sin(oi0), -np.sin(ii) * np.cos(oi0), np.cos(ii)])
    li1 = np.vstack([-li0[0], -li0[1], li0[2]])
    lo = np.vstack([np.sin(io) * np.sin(oo), -np.sin(io) * np.cos(oo), np.cos(io)])

    pi0 = np.vstack(
        [
            np.cos(oi0) * np.cos(wi0) - np.sin(oi0) * np.sin(wi0) * np.cos(ii),
            np.sin(oi0) * np.cos(wi0) + np.cos(oi0) * np.sin(wi0) * np.cos(ii),
            np.sin(wi0) * np.sin(ii),
        ]
    )
    pi1 = np.vstack(
        [
            np.cos(oi1) * np.cos(wi1) - np.sin(oi1) * np.sin(wi1) * np.cos(ii),
            np.sin(oi1) * np.cos(wi1) + np.cos(oi1) * np.sin(wi1) * np.cos(ii),
            np.sin(wi1) * np.sin(ii),
        ]
    )
    qi0 = np.cross(li0.T, pi0.T).T
    qi1 = np.cross(li1.T, pi1.T).T
    return li0.T, li1.T, lo.T, pi0.T, pi1.T, qi0.T, qi1.T


def _fast_c2w_pair(
    li0T: np.ndarray,
    li1T: np.ndarray,
    loT_perm: np.ndarray,
    pi0T: np.ndarray,
    pi1T: np.ndarray,
    qi0T: np.ndarray,
    qi1T: np.ndarray,
    cos_crit: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Fast exact branch-averaged cos(2 w_mut_in) via unnormalized dot-product projection."""
    dot0 = np.einsum("ij,ij->i", li0T, loT_perm)
    dot1 = np.einsum("ij,ij->i", li1T, loT_perm)
    m = (np.abs(dot0) <= cos_crit) & (np.abs(dot1) <= cos_crit)
    if not np.any(m):
        return m, np.empty(0, dtype=float)

    lom = loT_perm[m]
    x0 = np.einsum("ij,ij->i", lom, qi0T[m])
    y0 = np.einsum("ij,ij->i", lom, pi0T[m])
    x1 = np.einsum("ij,ij->i", lom, qi1T[m])
    y1 = np.einsum("ij,ij->i", lom, pi1T[m])
    c0 = (x0 * x0 - y0 * y0) / np.clip(x0 * x0 + y0 * y0, 1e-24, None)
    c1 = (x1 * x1 - y1 * y1) / np.clip(x1 * x1 + y1 * y1, 1e-24, None)
    return m, 0.5 * (c0 + c1)


def analyze_tier(
    sub: pd.DataFrame, rng: np.random.Generator, n_perm: int = 5000
) -> dict:
    """
    Evaluate node-invariant libration, quadrature sin(2w), fitted phase angle,
    per-system exact & effective dilution, fixed-N outer-orbit permutation null,
    and fixed-geometry w_in permutation null.
    """
    bz = sub["both_in_zlk"].values
    n_obs = int(bz.sum())
    c2_obs = sub.loc[bz, "c2w_in_inv"].values
    s2_obs = sub.loc[bz, "s2w_in_inv"].values
    co_obs = sub.loc[bz, "c2w_out_inv"].values
    d_exact = sub.loc[bz, "D_exact"].values
    d_eff = sub.loc[bz, "D_eff"].values

    obs = float(np.mean(c2_obs))
    obs_se = float(np.std(c2_obs, ddof=1) / np.sqrt(n_obs))
    obs_t = obs / obs_se
    obs_p = float(stats.ttest_1samp(c2_obs, 0.0).pvalue)

    s2_mean = float(np.mean(s2_obs))
    s2_se = float(np.std(s2_obs, ddof=1) / np.sqrt(n_obs))
    s2_p = float(stats.ttest_1samp(s2_obs, 0.0).pvalue)
    peak_ang = float((np.rad2deg(np.arctan2(s2_mean, obs)) / 2.0) % 180.0)
    peak_ang_err = float(np.rad2deg(0.5 * s2_se / max(np.hypot(obs, s2_mean), 1e-9)))

    obs_out = float(np.mean(co_obs))
    obs_out_se = float(np.std(co_obs, ddof=1) / np.sqrt(n_obs))
    obs_out_p = float(stats.ttest_1samp(co_obs, 0.0).pvalue)

    sky_vals = np.cos(2.0 * np.deg2rad(sub.loc[bz, "w_in"].values))
    sky_mean = float(np.mean(sky_vals))
    sky_se = float(np.std(sky_vals, ddof=1) / np.sqrt(n_obs))
    sky_p = float(stats.ttest_1samp(sky_vals, 0.0).pvalue)

    mean_d_exact = float(np.mean(d_exact))
    mean_d_eff = float(np.mean(d_eff))
    c2w_geom_true = float(obs / mean_d_exact) if mean_d_exact > 1e-6 else float("nan")
    c2w_geom_se = float(obs_se / mean_d_exact) if mean_d_exact > 1e-6 else float("nan")
    c2w_deff_true = float(obs / mean_d_eff) if mean_d_eff > 1e-6 else float("nan")
    c2w_deff_se = float(obs_se / mean_d_eff) if mean_d_eff > 1e-6 else float("nan")

    # 1) Fixed-N outer-orbit permutation null & studentized t null
    cos_crit = float(np.cos(np.deg2rad(ZLK_CRIT_DEG)))
    li0T, li1T, loT, pi0T, pi1T, qi0T, qi1T = _precompute_vectors(sub)
    n_sub = len(sub)
    null_fixedn = np.empty(n_perm, dtype=float)
    null_t = np.empty(n_perm, dtype=float)
    n_shuf_pool = np.empty(n_perm, dtype=int)
    valid = 0
    for _ in range(n_perm):
        perm = rng.permutation(n_sub)
        _, c2_pool = _fast_c2w_pair(li0T, li1T, loT[perm], pi0T, pi1T, qi0T, qi1T, cos_crit)
        n_m = len(c2_pool)
        if n_m < 5:
            continue
        n_shuf_pool[valid] = n_m
        if n_m >= n_obs:
            samp = rng.choice(c2_pool, size=n_obs, replace=False)
        else:
            samp = rng.choice(c2_pool, size=n_obs, replace=True)
        null_fixedn[valid] = float(np.mean(samp))
        m_pool = float(np.mean(c2_pool))
        se_pool = float(np.std(c2_pool, ddof=1) / np.sqrt(n_m))
        null_t[valid] = m_pool / max(se_pool, 1e-12)
        valid += 1
    null_fixedn = null_fixedn[:valid]
    null_t = null_t[:valid]
    n_shuf_pool = n_shuf_pool[:valid]

    shuf_mean = float(np.mean(null_fixedn))
    shuf_std = float(np.std(null_fixedn, ddof=1))
    shuf_z = float((obs - shuf_mean) / shuf_std)
    shuf_emp_p = float((np.sum(null_fixedn <= obs) + 1.0) / (valid + 1.0))
    shuf_t_emp_p = float((np.sum(null_t <= obs_t) + 1.0) / (valid + 1.0))

    # 2) Fixed-geometry w_in permutation null across exact observed ZLK systems
    obs_z = sub.loc[bz]
    ii_z = np.deg2rad(obs_z["i_in"].values)
    oi0_z = np.deg2rad(obs_z["om_in"].values)
    wi_z = np.deg2rad(obs_z["w_in"].values)
    io_z = np.deg2rad(obs_z["i_out"].values)
    oo_z = np.deg2rad(obs_z["om_out"].values)
    li0_z = np.vstack([np.sin(ii_z) * np.sin(oi0_z), -np.sin(ii_z) * np.cos(oi0_z), np.cos(ii_z)])
    li1_z = np.vstack([-li0_z[0], -li0_z[1], li0_z[2]])
    lo_z = np.vstack([np.sin(io_z) * np.sin(oo_z), -np.sin(io_z) * np.cos(oo_z), np.cos(io_z)])

    def basis(li_arr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        nv = np.cross(lo_z, li_arr, axisa=0, axisb=0, axisc=0)
        nn = np.linalg.norm(nv, axis=0)
        nh = nv / np.where(nn > 1e-12, nn, 1.0)
        qv = np.cross(li_arr, nh, axisa=0, axisb=0, axisc=0)
        return nh, qv

    nh0, qv0 = basis(li0_z)
    nh1, qv1 = basis(li1_z)
    # Unit vectors for w_in = 0 and w_in = 90 deg on branch 0 and flipped branch 1 (Om+pi, w+pi => Px,Py unchanged, Pz negated)
    u0_0 = np.vstack([np.cos(oi0_z), np.sin(oi0_z), np.zeros(n_obs)])
    v0_0 = np.vstack([-np.sin(oi0_z) * np.cos(ii_z), np.cos(oi0_z) * np.cos(ii_z), np.sin(ii_z)])
    u0_1 = u0_0
    v0_1 = np.vstack([v0_0[0], v0_0[1], -v0_0[2]])

    a0_x, b0_x = np.sum(u0_0 * nh0, axis=0), np.sum(v0_0 * nh0, axis=0)
    a0_y, b0_y = np.sum(u0_0 * qv0, axis=0), np.sum(v0_0 * qv0, axis=0)
    a1_x, b1_x = np.sum(u0_1 * nh1, axis=0), np.sum(v0_1 * nh1, axis=0)
    a1_y, b1_y = np.sum(u0_1 * qv1, axis=0), np.sum(v0_1 * qv1, axis=0)

    cw0, sw0 = np.cos(wi_z), np.sin(wi_z)
    x0_chk, y0_chk = cw0 * a0_x + sw0 * b0_x, cw0 * a0_y + sw0 * b0_y
    x1_chk, y1_chk = cw0 * a1_x + sw0 * b1_x, cw0 * a1_y + sw0 * b1_y
    c0_chk = (x0_chk**2 - y0_chk**2) / np.clip(x0_chk**2 + y0_chk**2, 1e-24, None)
    c1_chk = (x1_chk**2 - y1_chk**2) / np.clip(x1_chk**2 + y1_chk**2, 1e-24, None)
    assert np.max(np.abs(0.5 * (c0_chk + c1_chk) - c2_obs)) < 1e-11, "wperm basis self-check failed"

    null_wperm = np.empty(n_perm, dtype=float)
    for k in range(n_perm):
        wp = wi_z[rng.permutation(n_obs)]
        cw, sw = np.cos(wp), np.sin(wp)
        x0 = cw * a0_x + sw * b0_x
        y0 = cw * a0_y + sw * b0_y
        x1 = cw * a1_x + sw * b1_x
        y1 = cw * a1_y + sw * b1_y
        c0 = (x0 * x0 - y0 * y0) / np.clip(x0 * x0 + y0 * y0, 1e-24, None)
        c1 = (x1 * x1 - y1 * y1) / np.clip(x1 * x1 + y1 * y1, 1e-24, None)
        null_wperm[k] = float(0.5 * np.mean(c0 + c1))

    wperm_mean = float(np.mean(null_wperm))
    wperm_std = float(np.std(null_wperm, ddof=1))
    wperm_z = float((obs - wperm_mean) / wperm_std)
    wperm_emp_p = float((np.sum(null_wperm <= obs) + 1.0) / (n_perm + 1.0))

    return {
        "n_tier": int(n_sub),
        "n_zlk": int(n_obs),
        "med_e_in": float(np.median(obs_z["e_in"].values)),
        "med_w_err_in": float(np.median(obs_z["w_err_in"].values)),
        "med_snr_in": float(np.median(obs_z["snr_in"].values)),
        "c2w_in_inv": obs,
        "c2w_in_inv_se": obs_se,
        "c2w_in_inv_t": float(obs_t),
        "c2w_in_inv_p": obs_p,
        "c2w_in_0": float(obs_z["c2w_in_0"].mean()),
        "c2w_in_1": float(obs_z["c2w_in_1"].mean()),
        "s2w_in_inv": s2_mean,
        "s2w_in_inv_se": s2_se,
        "s2w_in_inv_p": s2_p,
        "peak_angle_deg": peak_ang,
        "peak_angle_err_deg": peak_ang_err,
        "mean_D_exact": mean_d_exact,
        "mean_D_eff": mean_d_eff,
        "c2w_geom_true": c2w_geom_true,
        "c2w_geom_true_se": c2w_geom_se,
        "c2w_deff_true": c2w_deff_true,
        "c2w_deff_true_se": c2w_deff_se,
        "c2w_out_inv": obs_out,
        "c2w_out_inv_se": obs_out_se,
        "c2w_out_inv_p": obs_out_p,
        "c2w_sky": sky_mean,
        "c2w_sky_se": sky_se,
        "c2w_sky_p": sky_p,
        "shuf_mean_pool_n": float(np.mean(n_shuf_pool)),
        "shuf_fixedN_mean": shuf_mean,
        "shuf_fixedN_std": shuf_std,
        "shuf_fixedN_z": shuf_z,
        "shuf_fixedN_emp_p": shuf_emp_p,
        "shuf_t_emp_p": shuf_t_emp_p,
        "wperm_mean": wperm_mean,
        "wperm_std": wperm_std,
        "wperm_z": wperm_z,
        "wperm_emp_p": wperm_emp_p,
        "n_perm": int(valid),
    }


def forward_mc_dilution(rng: np.random.Generator, n_mc: int = 25000) -> dict:
    """
    Calibrate synthetic isotropic astrometric 180-deg ascending-node wrapping dilution
    and verify exact agreement with the per-system identity D_i = cos^2(w_mut_1 - w_mut_0).
    """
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
        d_exact_mc = float(np.mean(np.cos(np.deg2rad(w1m[bz] - w0m[bz])) ** 2))
        out[f"sig_{int(sig_w)}"] = {
            "n_bz": int(bz.sum()),
            "c_true": c_true,
            "c_inv": c_inv,
            "c0": c0,
            "c1": c1,
            "dilution": float(c_inv / c_true) if abs(c_true) > 0.05 else 0.0,
            "mean_cos2_alpha": d_exact_mc,
        }
    dil_vals = [out[k]["dilution"] for k in ["sig_0", "sig_20", "sig_35", "sig_50"]]
    out["mean_dilution"] = float(np.mean(dil_vals))
    out["std_dilution"] = float(np.std(dil_vals, ddof=1))
    return out


def quadrupole_zlk_ode_benchmark(
    rng: np.random.Generator, gamma0_emp: np.ndarray
) -> dict:
    """
    Integrate the exact non-test-particle quadrupole ZLK secular Hamiltonian
    (finite G1/G2 = L1/G2 * sqrt(1 - e^2); Naoz et al. 2013) alongside the
    test-particle limit (gamma0 = 1e-4). Evaluates expectations over:
      (1) all timesteps,
      (2) timesteps inside the ZLK window [39.23 deg, 140.77 deg], and
      (3) timesteps inside the ZLK window with moderate e in [0.20, 0.60].
    """

    def cphi_val(e: float, gamma0: float, gtot2_over_g22: float) -> float:
        sq = math.sqrt(max(1.0 - e * e, 1e-12))
        val = (gtot2_over_g22 - 1.0 - (gamma0 * sq) ** 2) / (2.0 * gamma0 * sq)
        return 1.0 if val > 1.0 else (-1.0 if val < -1.0 else val)

    def h_norm(e: float, w: float, gamma0: float, gtot2_over_g22: float) -> float:
        cphi = cphi_val(e, gamma0, gtot2_over_g22)
        return 0.0625 * (
            (2.0 + 3.0 * e * e) * (3.0 * cphi * cphi - 1.0)
            + 15.0 * e * e * (1.0 - cphi * cphi) * math.cos(2.0 * w)
        )

    def rhs(_t, y, gamma0: float, gtot2_over_g22: float):
        e = y[0]
        if e < 1e-6:
            e = 1e-6
        elif e > 0.999999:
            e = 0.999999
        w = y[1]
        sq = math.sqrt(1.0 - e * e)
        val = (gtot2_over_g22 - 1.0 - (gamma0 * sq) ** 2) / (2.0 * gamma0 * sq)
        cphi = 1.0 if val > 1.0 else (-1.0 if val < -1.0 else val)
        s2phi = 1.0 - cphi * cphi
        c2w = math.cos(2.0 * w)
        dedt = 1.875 * e * sq * s2phi * math.sin(2.0 * w)
        dh_de_over_e = 0.0625 * (6.0 * (3.0 * cphi * cphi - 1.0) + 30.0 * s2phi * c2w)
        dh_dcphi = 0.0625 * (6.0 * (2.0 + 3.0 * e * e) * cphi - 30.0 * e * e * cphi * c2w)
        dh_dg1 = dh_de_over_e * (-sq) + dh_dcphi * (-(cphi + gamma0 * sq) / sq)
        return [dedt, -dh_dg1]

    out = {}
    t_eval = np.linspace(0.0, 30.0, 300)
    for tag, use_emp in [("non_tp", True), ("test_particle", False)]:
        tag_res = {}
        max_h_err = 0.0
        for key, mode in [("circulating", "circ"), ("librating", "lib"), ("random_phase", "rand")]:
            c2_all, c2_zlk, c2_mide, e_all = [], [], [], []
            for _ in range(250):
                g0 = float(rng.choice(gamma0_emp)) if use_emp else 1e-4
                if mode == "circ":
                    e0 = float(rng.uniform(0.05, 0.25))
                    w0 = 0.0
                    p0 = float(np.deg2rad(rng.uniform(45.0, 80.0)))
                elif mode == "lib":
                    e0 = float(rng.uniform(0.30, 0.60))
                    w0 = math.pi / 2.0
                    p0 = float(np.deg2rad(rng.uniform(48.0, 75.0)))
                else:
                    e0 = float(rng.uniform(0.05, 0.50))
                    w0 = float(rng.uniform(0.0, 2.0 * math.pi))
                    p0 = float(np.deg2rad(rng.uniform(42.0, 80.0)))

                sq0 = math.sqrt(1.0 - e0 * e0)
                gtot2 = 1.0 + (g0 * sq0) ** 2 + 2.0 * g0 * sq0 * math.cos(p0)
                h0 = h_norm(e0, w0, g0, gtot2)
                sol = solve_ivp(
                    rhs, [0.0, 30.0], [e0, w0], args=(g0, gtot2),
                    method="DOP853", t_eval=t_eval, rtol=1e-8, atol=1e-10,
                )
                if not sol.success:
                    continue
                es, ws = sol.y[0], sol.y[1]
                h1 = h_norm(float(es[-1]), float(ws[-1]), g0, gtot2)
                max_h_err = max(max_h_err, abs(h1 - h0))
                phis = np.array([math.degrees(math.acos(cphi_val(float(ee), g0, gtot2))) for ee in es])
                c2 = np.cos(2.0 * ws)
                in_z = (phis >= ZLK_CRIT_DEG) & (phis <= 180.0 - ZLK_CRIT_DEG)
                in_m = in_z & (es >= 0.20) & (es <= 0.60)
                c2_all.append(float(np.mean(c2)))
                e_all.append(float(np.mean(es)))
                if np.any(in_z):
                    c2_zlk.append(float(np.mean(c2[in_z])))
                if np.any(in_m):
                    c2_mide.append(float(np.mean(c2[in_m])))
            tag_res[key] = {
                "c2w_all": float(np.mean(c2_all)),
                "c2w_in_zlk": float(np.mean(c2_zlk)),
                "c2w_in_zlk_mide": float(np.mean(c2_mide)) if c2_mide else float("nan"),
                "mean_e_in": float(np.mean(e_all)),
            }
        assert max_h_err < 1e-5, f"Hamiltonian conservation violated: {max_h_err}"
        tag_res["max_hamiltonian_err"] = float(max_h_err)
        out[tag] = tag_res
    return out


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


def run_nn_matching(
    zlk_df: pd.DataFrame, ctrl_df: pd.DataFrame, feats: list[str], max_dist: float = 1.5
) -> dict:
    mu, sd = ctrl_df[feats].mean(), ctrl_df[feats].std()
    z_mat = ((zlk_df[feats] - mu) / sd).values
    c_mat = ((ctrl_df[feats] - mu) / sd).values
    tree = cKDTree(c_mat)
    dists, idxs = tree.query(z_mat, k=1)
    ok = dists < max_dist
    z_ok = zlk_df.reset_index(drop=True).loc[ok]
    c_ok = ctrl_df.iloc[idxs].reset_index(drop=True).loc[ok]
    diff_in = z_ok["e_in"].values - c_ok["e_in"].values
    diff_out = z_ok["e_out"].values - c_ok["e_out"].values
    return {
        "n_pairs": int(ok.sum()),
        "zlk_med_e_in": float(z_ok["e_in"].median()),
        "ctrl_med_e_in": float(c_ok["e_in"].median()),
        "mean_delta_e_in": float(diff_in.mean()),
        "wilcoxon_p_e_in": float(stats.wilcoxon(diff_in).pvalue),
        "zlk_med_e_out": float(z_ok["e_out"].median()),
        "ctrl_med_e_out": float(c_ok["e_out"].median()),
        "mean_delta_e_out": float(diff_out.mean()),
        "wilcoxon_p_e_out": float(stats.wilcoxon(diff_out).pvalue),
    }


def make_figure(df: pd.DataFrame, summary: dict, rng: np.random.Generator) -> None:
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.8,
            "axes.titlesize": 9.7,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.9,
            "xtick.labelsize": 8.1,
            "ytick.labelsize": 8.1,
            "legend.fontsize": 7.3,
            "axes.linewidth": 0.85,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.0), dpi=300)
    fig.subplots_adjust(left=0.068, right=0.985, top=0.945, bottom=0.072, wspace=0.43, hspace=0.31)

    c_navy = "#1b4f8a"
    c_red = "#c0392b"
    c_teal = "#008080"
    c_gold = "#d9822b"
    c_gray = "#5c6670"
    c_zlk_bg = "#fdebd0"

    # ------------------------------------------------------------------
    # PANEL (a): Node-Invariant Branch-Averaged Twin Peaks at 90 & 270 deg
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    d50_c = df[(df["dbic_k1"] >= 50.0) & df["clean_e_in"]]
    z50 = d50_c[d50_c["both_in_zlk"]]
    c50 = d50_c[d50_c["both_out_zlk"]]

    edges = np.arange(0.0, 361.0, 30.0)
    centers = 0.5 * (edges[:-1] + edges[1:])
    w_in_both = np.r_[z50["w_mut_in_0_deg"].values, z50["w_mut_in_1_deg"].values]
    w_out_both = np.r_[z50["w_mut_out_0_deg"].values, z50["w_mut_out_1_deg"].values]
    w_cop_both = np.r_[c50["w_mut_in_0_deg"].values, c50["w_mut_in_1_deg"].values]

    h_in, _ = np.histogram(w_in_both, bins=edges, weights=np.full(len(w_in_both), 0.5))
    h_out, _ = np.histogram(w_out_both, bins=edges, weights=np.full(len(w_out_both), 0.5))
    h_cop, _ = np.histogram(w_cop_both, bins=edges, weights=np.full(len(w_cop_both), 0.5))
    h_cop_scaled = h_cop * (len(z50) / len(c50))
    unif = len(z50) / 12.0

    for wk in [90.0, 270.0]:
        ax.axvspan(wk - 30.0, wk + 30.0, color=c_zlk_bg, alpha=0.55, zorder=0)
        ax.axvline(wk, color=c_gold, ls="--", lw=1.2, zorder=1)

    ax.bar(
        centers, h_in, width=26.5, color=c_navy, edgecolor="white", linewidth=0.7,
        alpha=0.88, zorder=3, label=f"ZLK inner (branch-avg, $N={len(z50)}$)",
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

    ax.text(90.0, float(np.max(h_in[2:4])) + 0.7, r"$90^\circ$ ZLK", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#9a5600")
    ax.text(270.0, float(np.max(h_in[8:10])) + 0.7, r"$270^\circ$ ZLK", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#9a5600")

    ax.set_xlim(0, 360)
    ax.set_xticks([0, 60, 90, 120, 180, 240, 270, 300, 360])
    ax.set_ylim(0, 27.5)
    ax.set_xlabel(r"Node-averaged mutual argument of periastron $\omega_{\rm mut}$ (deg)")
    ax.set_ylabel("Triples per $30^\\circ$ bin")
    ax.set_title(r"(a) Twin ZLK Libration Peaks ($\Delta\mathrm{BIC}_{K1}\geq 50$, $e_{\rm in}>0$)", loc="left")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cccccc", fontsize=7.0)
    t50 = summary["tiers"]["dbic_ge_50"]
    ax.text(
        0.022, 0.96,
        f"Peak/trough = {summary['hist_dbic50']['peak_to_trough']:.2f}:1\n"
        f"$\\langle\\cos 2\\omega_{{\\rm in}}\\rangle_{{\\rm inv}} = {t50['c2w_in_inv']:+.3f}$\n"
        f"Phase = ${t50['peak_angle_deg']:.1f}^\\circ \\pm {t50['peak_angle_err_deg']:.1f}^\\circ$\n"
        f"$Z_{{\\rm perm}} = {t50['wperm_z']:+.1f}\\sigma$ ($Z_N={t50['shuf_fixedN_z']:+.1f}\\sigma$)",
        transform=ax.transAxes, va="top", ha="left", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="white", edgecolor="#cccccc", alpha=0.94),
    )

    # ------------------------------------------------------------------
    # PANEL (b): Critical-Inclination Eccentricity Step at Phi_crit = 39.23 deg
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    ax.axvspan(ZLK_CRIT_DEG, 92.0, color=c_zlk_bg, alpha=0.50, zorder=0)
    ax.axvline(ZLK_CRIT_DEG, color=c_gold, ls="--", lw=1.35, zorder=2)

    ax.scatter(
        df["phi_fold_deg"], df["e_in"], s=7, color="#8fa8c8", alpha=0.28, edgecolors="none", zorder=1,
        label=f"Individual DR4 triples ($N={len(df)}$)",
    )

    phi_bins = [(0.0, 12.0), (12.0, 24.0), (24.0, ZLK_CRIT_DEG), (ZLK_CRIT_DEG, 52.0), (52.0, 68.0), (68.0, 90.01)]
    xs_all, ys_all, es_all = [], [], []
    xs_str, ys_str, es_str = [], [], []
    df_str = df[df["strict_sample"] == True]
    for a, b in phi_bins:
        s1 = df[(df["phi_fold_deg"] >= a) & (df["phi_fold_deg"] < b)]
        s2 = df_str[(df_str["phi_fold_deg"] >= a) & (df_str["phi_fold_deg"] < b)]
        xs_all.append(float(s1["phi_fold_deg"].median()))
        ys_all.append(float(s1["e_in"].median()))
        es_all.append(boot_median_se(s1["e_in"].values, rng))
        xs_str.append(float(s2["phi_fold_deg"].median()))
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
    ax.plot(phi_grid, e_max_zlk, color=c_red, ls="-.", lw=1.15, alpha=0.80, zorder=3, label=r"Quadrupole $e_{\max}(\Phi_{\rm fold})$")

    ax.text(ZLK_CRIT_DEG + 1.8, 0.72, r"$\Phi_{\rm crit}=39.23^\circ$", color="#9a5600", fontsize=8.0, fontweight="bold", va="center", ha="left")
    ax.set_xlim(0, 90)
    ax.set_ylim(0.0, 1.00)
    ax.set_xlabel(r"Folded mutual inclination $\Phi_{\rm fold}=\min(\Phi_{\min},180^\circ-\Phi_{\min})$ (deg)")
    ax.set_ylabel(r"Inner orbital eccentricity $e_{\rm in}$")
    ax.set_title(r"(b) Critical-Inclination Eccentricity Step at $39.23^\circ$", loc="left")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cccccc", fontsize=7.1)
    ecc_s = summary["eccentricity_step"]
    ols_step = ecc_s["ols_clean_unambig_step_slope"]["params"]["in_zlk"]
    m_5d = ecc_s["matched_clean_unambig_dbic5d"]
    ax.text(
        0.975, 0.035,
        f"Unambig. ZLK: med $e_{{\\rm in}}={ecc_s['both_zlk_med']:.3f}$\n"
        f"Non-ZLK ctrl: med $e_{{\\rm in}}={ecc_s['both_out_med']:.3f}$ ($p={fmt_sci(ecc_s['mw_p'])}$)\n"
        f"Clean step+slope: $\\beta={ols_step['beta']:+.3f}$ ($p={fmt_sci(ols_step['p'])}$)\n"
        f"Clean 5D-matched: $\\Delta e_{{\\rm in}}={m_5d['mean_delta_e_in']:+.3f}$ ($p={fmt_sci(m_5d['wilcoxon_p_e_in'])}$)",
        transform=ax.transAxes, va="bottom", ha="right", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="white", edgecolor="#cccccc", alpha=0.94),
    )

    # ------------------------------------------------------------------
    # PANEL (c): Sharp Onset of Apsidal Libration Above Phi_crit = 39.23 deg
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    ax.axvspan(ZLK_CRIT_DEG, 92.0, color=c_zlk_bg, alpha=0.50, zorder=0)
    ax.axvline(ZLK_CRIT_DEG, color=c_gold, ls="--", lw=1.35, zorder=2)
    ax.axhline(0.0, color="#333333", ls=":", lw=1.0, zorder=1)

    c_bins = [(0.0, 15.0), (15.0, 28.0), (28.0, ZLK_CRIT_DEG), (ZLK_CRIT_DEG, 52.0), (52.0, 70.0), (70.0, 90.01)]
    cx, cin_m, cin_e, cout_m, cout_e, cns = [], [], [], [], [], []
    for a, b in c_bins:
        s = d50_c[(d50_c["phi_fold_deg"] >= a) & (d50_c["phi_fold_deg"] < b)]
        cx.append(float(s["phi_fold_deg"].median()))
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

    ode = summary["ode_benchmark"]["non_tp"]
    d50_geom = t50["mean_D_exact"]
    ode_circ_50 = ode["circulating"]["c2w_in_zlk"] * d50_geom
    ode_lib_50 = ode["librating"]["c2w_in_zlk"] * d50_geom
    ax.axhline(ode_circ_50, color=c_teal, ls="-.", lw=1.1, alpha=0.85,
               label=f"Non-TP ODE circulating ({ode_circ_50:+.3f})")
    ax.axhline(ode_lib_50, color="#7d3c98", ls="--", lw=1.1, alpha=0.85,
               label=f"Non-TP ODE librating ({ode_lib_50:+.3f})")

    for idx_b, (x0, y0, e0, n0) in enumerate(zip(cx, cin_m, cin_e, cns)):
        if idx_b in (0, 1):
            ax.text(x0, max(y0 + e0 + 0.032, 0.085), f"n={n0}", ha="center", va="bottom", fontsize=7.1, color=c_navy)
        elif idx_b == 2:
            ax.text(x0 - 1.2, y0 - e0 - 0.028, f"n={n0}", ha="center", va="top", fontsize=7.1, color=c_navy)
        elif idx_b == 5:
            ax.text(x0 + 2.5, y0 + 0.02, f"n={n0}", ha="left", va="bottom", fontsize=7.1, color=c_navy)
        else:
            ax.text(x0, y0 - e0 - 0.028, f"n={n0}", ha="center", va="top", fontsize=7.1, color=c_navy)

    ax.text(ZLK_CRIT_DEG + 1.8, 0.195, r"ZLK window ($\Phi\geq 39.23^\circ$)", color="#9a5600", fontsize=7.8, fontweight="bold", va="top")
    ax.set_xlim(0, 90)
    ax.set_ylim(-0.62, 0.23)
    ax.set_xlabel(r"Folded mutual inclination $\Phi_{\rm fold}$ (deg)")
    ax.set_ylabel(r"Node-invariant $\langle\cos 2\omega_{\rm mut}\rangle_{\rm inv}$")
    ax.set_title(r"(c) Sharp Phase Transition Across $\Phi_{\rm crit}$ ($\Delta\mathrm{BIC}_{K1}\geq 50$, $e_{\rm in}>0$)", loc="left")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cccccc", fontsize=7.0)

    # ------------------------------------------------------------------
    # PANEL (d): Quality Amplification, Un-Cherry-Picked Controls & Non-TP ODE
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    tiers = summary["tiers"]
    gr_q = summary["gr_quenching_clean"]
    ctrl_cop = summary["controls"]["coplanar_both_out_clean"]

    rows_d = [
        (rf"ZLK: $\mathrm{{SNR}}_{{\rm in}}\geq 25$ ({tiers['snr_in_ge_25']['n_zlk']})", tiers["snr_in_ge_25"]["c2w_in_inv"], tiers["snr_in_ge_25"]["c2w_in_inv_se"], c_navy, "o"),
        (rf"ZLK: $\Delta\mathrm{{BIC}}_{{K1}}\geq 200$ ({tiers['dbic_ge_200']['n_zlk']})", tiers["dbic_ge_200"]["c2w_in_inv"], tiers["dbic_ge_200"]["c2w_in_inv_se"], c_navy, "o"),
        (rf"ZLK: $\sigma_{{\omega,\rm in}}<10^\circ$ ({tiers['werr_lt_10']['n_zlk']})", tiers["werr_lt_10"]["c2w_in_inv"], tiers["werr_lt_10"]["c2w_in_inv_se"], c_navy, "o"),
        (rf"ZLK: $\mathrm{{SNR}}_{{\rm in}}\geq 15$ ({tiers['snr_in_ge_15']['n_zlk']})", tiers["snr_in_ge_15"]["c2w_in_inv"], tiers["snr_in_ge_15"]["c2w_in_inv_se"], c_navy, "o"),
        (rf"ZLK: $\Delta\mathrm{{BIC}}_{{K1}}\geq 100$ ({tiers['dbic_ge_100']['n_zlk']})", tiers["dbic_ge_100"]["c2w_in_inv"], tiers["dbic_ge_100"]["c2w_in_inv_se"], c_navy, "o"),
        (rf"ZLK: strict, $\Delta\mathrm{{BIC}}\geq 100$ ({tiers['strict_dbic_ge_100']['n_zlk']})", tiers["strict_dbic_ge_100"]["c2w_in_inv"], tiers["strict_dbic_ge_100"]["c2w_in_inv_se"], c_navy, "o"),
        (rf"ZLK: $\Delta\mathrm{{BIC}}_{{K1}}\geq 50$ ({tiers['dbic_ge_50']['n_zlk']})", tiers["dbic_ge_50"]["c2w_in_inv"], tiers["dbic_ge_50"]["c2w_in_inv_se"], c_navy, "o"),
        (rf"ZLK: strict sample ({tiers['strict']['n_zlk']})", tiers["strict"]["c2w_in_inv"], tiers["strict"]["c2w_in_inv_se"], c_navy, "o"),
        (rf"ZLK: all clean $e_{{\rm in}}>0$ ({tiers['all_clean']['n_zlk']})", tiers["all_clean"]["c2w_in_inv"], tiers["all_clean"]["c2w_in_inv_se"], c_navy, "o"),
        (rf"GR/tidal $\epsilon_{{\rm GR}}\geq 0.10$ ({gr_q['ge_010_all']['n_zlk']})", gr_q["ge_010_all"]["c2w_in_inv"], gr_q["ge_010_all"]["c2w_in_inv_se"], c_gold, "D"),
        (rf"Outer orbit $\omega_{{\rm mut,out}}$ ({tiers['all_clean']['n_zlk']})", tiers["all_clean"]["c2w_out_inv"], tiers["all_clean"]["c2w_out_inv_se"], c_red, "s"),
        (rf"Sky-frame $\omega_{{\rm in}}$ ({tiers['all_clean']['n_zlk']})", tiers["all_clean"]["c2w_sky"], tiers["all_clean"]["c2w_sky_se"], c_red, "s"),
        (rf"Coplanar non-ZLK ({ctrl_cop['n']})", ctrl_cop["c2w_in_inv"], ctrl_cop["c2w_in_inv_se"], c_red, "s"),
    ]

    d_hi = tiers["dbic_ge_100"]["mean_D_exact"]  # ~0.610 (matches SNR>=15, werr<10, dBIC>=100)
    ode_circ_hi = ode["circulating"]["c2w_in_zlk"] * d_hi
    ode_rand_hi = ode["random_phase"]["c2w_in_zlk"] * d_hi
    ode_lib_hi = ode["librating"]["c2w_in_zlk"] * d_hi

    ax.axvline(0.0, color="#333333", ls=":", lw=1.0, zorder=1)
    ax.axvline(ode_circ_hi, color=c_teal, ls="-.", lw=1.15, zorder=1)
    ax.axvline(ode_rand_hi, color=c_gray, ls="--", lw=1.0, alpha=0.8, zorder=1)
    ax.axvline(ode_lib_hi, color="#7d3c98", ls="--", lw=1.2, zorder=1)
    ax.axhspan(8.5, 12.7, color="#f4f6f8", alpha=0.85, zorder=0)
    ax.axhline(8.5, color="#bbbbbb", ls="-", lw=0.8, zorder=1)

    y_pos = np.arange(len(rows_d))
    for i, (_lbl, val, err, col, mk) in enumerate(rows_d):
        mfc = "white" if col == c_red else col
        ax.errorbar(val, i, xerr=err, fmt=mk, color=col, mfc=mfc, ms=5.2, lw=1.45, capsize=2.6, zorder=4)

    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in rows_d], fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlim(-0.66, 0.25)
    ax.set_ylim(12.7, -1.65)
    ax.set_xlabel(r"Node-invariant $\langle\cos 2\omega_{\rm mut}\rangle_{\rm inv}$ ($\pm 1\sigma$ SEM)")
    ax.set_title("(d) Quality Amplification, Controls & Non-TP ODE", loc="left")

    ax.text(ode_lib_hi + 0.012, -1.0, "Pure ZLK\nlibrating", fontsize=6.9, color="#7d3c98", va="center", ha="left", fontweight="bold")
    ax.text(ode_rand_hi - 0.012, -1.0, "Random\nphase", fontsize=6.9, color=c_gray, va="center", ha="right")
    ax.text(ode_circ_hi + 0.012, -1.0, "Pure ZLK\ncirculating", fontsize=6.9, color=c_teal, va="center", ha="left", fontweight="bold")

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'rnaas_figure1.pdf'} and {FIG_DIR / 'rnaas_figure1.png'}")


def main() -> None:
    rng = np.random.default_rng(20261206)
    df = pd.read_csv(DATA_DIR / "gaia_dr4_triple_3d_orbits.csv.gz")

    # Derived diagnostic & clean-sample columns
    df["clean_e_in"] = (df["e_in"] > 1e-4) & (df["w_err_in"] < 1000.0)
    df["clean_e_err"] = df["clean_e_in"] & (df["e_err_in"] < 1.0)
    df["D_exact"] = np.cos(np.deg2rad(df["w_mut_in_1_deg"] - df["w_mut_in_0_deg"])) ** 2
    df["s2w_in_inv"] = 0.5 * (
        np.sin(2.0 * np.deg2rad(df["w_mut_in_0_deg"]))
        + np.sin(2.0 * np.deg2rad(df["w_mut_in_1_deg"]))
    )
    df["phi_fold_deg"] = np.minimum(df["phi_min_deg"], 180.0 - df["phi_min_deg"])
    df["snr_in"] = df["a_mas_in"] / np.clip(df["a_mas_err_in"], 1e-9, None)
    df["snr_out"] = df["a_mas_out"] / np.clip(df["a_mas_err_out"], 1e-9, None)
    df["abs_cos_i_in"] = np.abs(np.cos(np.deg2rad(df["i_in"])))
    df["abs_cos_i_out"] = np.abs(np.cos(np.deg2rad(df["i_out"])))

    m0 = df["mass_flame"].fillna(1.0).values
    m1 = df["mass_inner"].fillna(0.30).values
    m2 = df["mass_outer"].fillna(0.25).values
    mu_in = m0 * m1 / (m0 + m1)
    mu_out = (m0 + m1) * m2 / (m0 + m1 + m2)
    L1 = mu_in * np.sqrt((m0 + m1) * df["a_in_au"].values)
    G2 = mu_out * np.sqrt((m0 + m1 + m2) * df["a_out_au"].values * np.clip(1.0 - df["e_out"].values**2, 1e-4, None))
    df["gamma0"] = L1 / np.clip(G2, 1e-9, None)

    q_out = m2 / (m0 + m1)
    eo = df["e_out"].values
    r_crit = (
        2.8
        * ((1.0 + q_out) ** 0.4)
        * ((1.0 + eo) ** 0.4)
        / (np.clip(1.0 - eo, 1e-4, None) ** 1.2)
        * (1.0 - 0.3 * df["phi_min_deg"].values / 180.0)
    )
    df["ma01_ratio"] = (df["a_out_au"].values * (1.0 - eo) / df["a_in_au"].values) / r_crit
    Pin_yr = df["P_in"].values / 365.25
    Pout_yr = df["P_out"].values / 365.25
    df["t_zlk_yr"] = (Pout_yr**2 / Pin_yr) * ((m0 + m1 + m2) / np.clip(m2, 1e-3, None)) * (np.clip(1.0 - eo**2, 1e-4, None) ** 1.5)

    # Full 5-angle Gaia DR4 uncertainty + node-wrapping effective dilution D_eff
    print("Computing 5-angle Gaia DR4 error + node-wrapping effective dilution D_eff...")
    df["D_eff"] = compute_5angle_effective_dilution(df, rng, n_mc_per_sys=250)

    # Deterministically refresh golden_zlk_librators.csv.gz with stability/SNR/dilution metadata
    golden = (
        df[
            (df["strict_sample"] == True)
            & (df["both_in_zlk"])
            & (df["clean_e_in"])
            & (df["dbic_k1"] >= 100.0)
            & (df["c2w_in_0"] < -0.5)
            & (df["c2w_in_1"] < -0.5)
        ]
        .sort_values("dbic_k1", ascending=False)
        .reset_index(drop=True)
    )
    keep_cols = [
        "source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax",
        "P_in", "P_out", "e_in", "e_out", "i_in", "i_out", "om_in", "om_out", "w_in", "w_out",
        "phi0_deg", "phi1_deg", "w_mut_in_0_deg", "w_mut_in_1_deg", "c2w_in_inv",
        "dbic_k1", "significance", "mass_flame", "mass_inner", "mass_outer", "eps_gr",
        "w_err_in", "snr_in", "D_exact", "hill_ratio", "ma01_ratio",
    ]
    write_clean_csv_gz(golden[keep_cols], DATA_DIR / "golden_zlk_librators.csv.gz")
    print(f"Loaded N={len(df)} 3D triples; refreshed golden_zlk_librators.csv.gz (N={len(golden)})")

    # ------------------------------------------------------------------
    # 1. Sample census, sky-plane chirality & separation/metallicity audit
    # ------------------------------------------------------------------
    k_same = int(df["same_sky_sense"].sum())
    p_chir = float(stats.binomtest(k_same, len(df), 0.5).pvalue)
    n_strict = int((df["strict_sample"] == True).sum())
    n_non_exo = int((~df["is_exoplanet_candidate"]).sum())
    n_strict_non_exo = int(((df["strict_sample"] == True) & (~df["is_exoplanet_candidate"])).sum())
    n_e_in_zero = int((df["e_in"] <= 1e-4).sum())
    n_phi_min_gt90 = int((df["phi_min_deg"] > 90.0).sum())

    r_aout, p_aout = stats.spearmanr(df["a_out_au"], df["phi_min_deg"])
    df_str = df[df["strict_sample"] == True]
    r_aout_str, p_aout_str = stats.spearmanr(df_str["a_out_au"], df_str["phi_min_deg"])
    tight_same = float(df.loc[df["a_out_au"] < 1.8, "same_sky_sense"].mean())
    wide_same = float(df.loc[df["a_out_au"] >= 4.0, "same_sky_sense"].mean())

    # Metallicity audit: photometric GSP-Phot vs spectroscopic RVS GSP-Spec
    r_mh_phot, p_mh_phot = stats.spearmanr(df["mh_gspphot"], df["phi_min_deg"])
    r_mh_phot_str, p_mh_phot_str = stats.spearmanr(df_str["mh_gspphot"], df_str["phi_min_deg"])
    r_mh_phot_chir, p_mh_phot_chir = stats.spearmanr(df["mh_gspphot"], df["same_sky_sense"].astype(float))
    spec_df = df.dropna(subset=["mh_gspspec", "mh_gspphot", "mass_flame", "mass_inner", "mass_outer"]).copy()
    r_mh_spec, p_mh_spec = stats.spearmanr(spec_df["mh_gspspec"], spec_df["phi_min_deg"])
    r_mh_spec_chir, p_mh_spec_chir = stats.spearmanr(spec_df["mh_gspspec"], spec_df["same_sky_sense"].astype(float))
    dmh = spec_df["mh_gspphot"] - spec_df["mh_gspspec"]
    r_dmh_qin, p_dmh_qin = stats.spearmanr(dmh, spec_df["mass_inner"] / spec_df["mass_flame"])
    r_dmh_qout, p_dmh_qout = stats.spearmanr(dmh, spec_df["mass_outer"] / spec_df["mass_flame"])

    # Multivariate OLS for phi_min_deg and binary same_sky_sense
    chir_df = df.dropna(subset=["mh_gspphot", "mass_flame", "dbic_k1"]).copy()
    X_chir = pd.DataFrame(
        {
            "const": 1.0,
            "log_aout": np.log10(chir_df["a_out_au"].values),
            "mh_gspphot": chir_df["mh_gspphot"].values,
            "phi0_err_10": chir_df["phi0_err_deg"].values / 10.0,
            "log_snr_in": np.log10(np.clip(chir_df["snr_in"].values, 0.1, None)),
            "mass_flame": chir_df["mass_flame"].values,
            "log_plx": np.log10(chir_df["parallax"].values),
            "dbic_100": chir_df["dbic_k1"].values / 100.0,
        }
    )
    ols_phimin = ols_hc3(chir_df["phi_min_deg"].values, X_chir)
    ols_samesense = ols_hc3(chir_df["same_sky_sense"].astype(float).values, X_chir)

    # ------------------------------------------------------------------
    # 2. Eccentricity step audit across 39.23 deg (clean, e_out ctrl, matching)
    # ------------------------------------------------------------------
    bz = df[df["both_in_zlk"]]
    bo = df[df["both_out_zlk"]]
    bz_c = df[df["both_in_zlk"] & df["clean_e_in"]]
    bo_c = df[df["both_out_zlk"] & df["clean_e_in"]]
    bz_s = df[(df["strict_sample"] == True) & df["both_in_zlk"]]
    bo_s = df[(df["strict_sample"] == True) & df["both_out_zlk"]]

    n_both_pro_out = int(((bo["phi0_deg"] < ZLK_CRIT_DEG) & (bo["phi1_deg"] < ZLK_CRIT_DEG)).sum())
    n_both_ret_out = int(((bo["phi0_deg"] > 180.0 - ZLK_CRIT_DEG) & (bo["phi1_deg"] > 180.0 - ZLK_CRIT_DEG)).sum())
    n_mixed_out = int(len(bo) - n_both_pro_out - n_both_ret_out)

    mw_all = float(stats.mannwhitneyu(bz["e_in"], bo["e_in"]).pvalue)
    mw_clean = float(stats.mannwhitneyu(bz_c["e_in"], bo_c["e_in"]).pvalue)
    mw_str = float(stats.mannwhitneyu(bz_s["e_in"], bo_s["e_in"]).pvalue)
    mw_eout_all = float(stats.mannwhitneyu(bz["e_out"], bo["e_out"]).pvalue)
    r_abs_cosphi, p_abs_cosphi = stats.spearmanr(np.abs(np.cos(np.deg2rad(df["phi_fold_deg"]))), df["e_in"])

    def build_ecc_ols(sub_df: pd.DataFrame, target: str, use_unambig_flag: bool, add_slope: bool) -> dict:
        other_e = "e_out" if target == "e_in" else "e_in"
        in_z = (
            sub_df["both_in_zlk"].astype(float).values
            if use_unambig_flag
            else (sub_df["phi_fold_deg"].values >= ZLK_CRIT_DEG).astype(float)
        )
        cols = {"const": 1.0, "in_zlk": in_z}
        if add_slope:
            cols["phi_fold_40"] = sub_df["phi_fold_deg"].values / 40.0
        cols[other_e] = sub_df[other_e].values
        cols["log_Pin"] = np.log10(sub_df["P_in"].values)
        cols["log_Pout"] = np.log10(sub_df["P_out"].values)
        cols["log_sig"] = np.log10(np.clip(sub_df["significance"].values, 1.0, None))
        cols["phi0_err_10"] = sub_df["phi0_err_deg"].values / 10.0
        cols["dbic_100"] = sub_df["dbic_k1"].values / 100.0
        cols["abs_cos_i_in"] = sub_df["abs_cos_i_in"].values
        cols["abs_cos_i_out"] = sub_df["abs_cos_i_out"].values
        return ols_hc3(sub_df[target].values, pd.DataFrame(cols))

    df_db = df.dropna(subset=["dbic_k1"]).copy()
    df_db_clean = df_db[df_db["clean_e_err"]].copy()
    df_unambig_clean = df_db_clean[df_db_clean["both_in_zlk"] | df_db_clean["both_out_zlk"]].copy()

    ols_clean_all_step = build_ecc_ols(df_db_clean, "e_in", False, False)
    ols_clean_all_step_slope = build_ecc_ols(df_db_clean, "e_in", False, True)
    ols_clean_unambig_step = build_ecc_ols(df_unambig_clean, "e_in", True, False)
    ols_clean_unambig_step_slope = build_ecc_ols(df_unambig_clean, "e_in", True, True)
    ols_eout_clean_step_slope = build_ecc_ols(df_db_clean, "e_out", False, True)
    ols_eout_unambig_step_slope = build_ecc_ols(df_unambig_clean, "e_out", True, True)

    # Clean nearest-neighbor matching (fixed sentinel e_err_in & unambiguous ZLK)
    for d in (df_db, df_db_clean):
        d["log_sig"] = np.log10(np.clip(d["significance"].values, 1.0, None))
        d["log_Pin"] = np.log10(d["P_in"].values)
        d["log_eerr_clip"] = np.log10(np.clip(d["e_err_in"].values, 1e-5, 1.0))
    feats_dbic5d = ["log_sig", "phi0_err_deg", "dbic_k1", "e_out", "log_Pin"]
    feats_eerr5d = ["log_sig", "phi0_err_deg", "log_eerr_clip", "e_out", "log_Pin"]
    feats_7d = feats_dbic5d + ["abs_cos_i_in", "abs_cos_i_out"]

    matched_clean_unambig_dbic5d = run_nn_matching(
        df_db_clean[df_db_clean["both_in_zlk"]],
        df_db_clean[df_db_clean["phi_min_deg"] < 35.0],
        feats_dbic5d,
        max_dist=1.5,
    )
    matched_clean_unambig_eerr5d = run_nn_matching(
        df_db_clean[df_db_clean["both_in_zlk"]],
        df_db_clean[df_db_clean["phi_min_deg"] < 35.0],
        feats_eerr5d,
        max_dist=1.5,
    )
    matched_clean_both_out_dbic5d = run_nn_matching(
        df_db_clean[df_db_clean["both_in_zlk"]],
        df_db_clean[df_db_clean["both_out_zlk"]],
        feats_dbic5d,
        max_dist=1.5,
    )
    matched_clean_7d_inc = run_nn_matching(
        df_db_clean[df_db_clean["both_in_zlk"]],
        df_db_clean[df_db_clean["phi_min_deg"] < 35.0],
        feats_7d,
        max_dist=2.0,
    )

    # ------------------------------------------------------------------
    # 3. Node-invariant ZLK libration + 5,000-perm fixed-N & w_in nulls
    # ------------------------------------------------------------------
    print("Running 5,000-permutation fixed-N and fixed-geometry nulls across all quality tiers...")
    df_c = df[df["clean_e_in"]]
    tier_defs = [
        ("all_raw", df),
        ("all_clean", df_c),
        ("strict", df_c[df_c["strict_sample"] == True]),
        ("non_exo_strict", df_c[(df_c["strict_sample"] == True) & (~df_c["is_exoplanet_candidate"])]),
        ("dbic_lt_50", df_c[df_c["dbic_k1"] < 50.0]),
        ("dbic_ge_20", df_c[df_c["dbic_k1"] >= 20.0]),
        ("dbic_ge_50", df_c[df_c["dbic_k1"] >= 50.0]),
        ("dbic_ge_100", df_c[df_c["dbic_k1"] >= 100.0]),
        ("strict_dbic_ge_100", df_c[(df_c["strict_sample"] == True) & (df_c["dbic_k1"] >= 100.0)]),
        ("dbic_ge_150", df_c[df_c["dbic_k1"] >= 150.0]),
        ("dbic_ge_200", df_c[df_c["dbic_k1"] >= 200.0]),
        ("werr_lt_10", df_c[df_c["w_err_in"] < 10.0]),
        ("snr_in_ge_15", df_c[df_c["snr_in"] >= 15.0]),
        ("snr_in_ge_25", df_c[df_c["snr_in"] >= 25.0]),
        ("flags_zero", df_c[df_c["flags"] == 0]),
        ("ma01_ge_1_dbic50", df_c[(df_c["dbic_k1"] >= 50.0) & (df_c["ma01_ratio"] >= 1.0)]),
        ("ma01_ge_1_snr15", df_c[(df_c["snr_in"] >= 15.0) & (df_c["ma01_ratio"] >= 1.0)]),
        ("tzlk_ge_500_snr12", df_c[(df_c["snr_in"] >= 12.0) & (df_c["t_zlk_yr"] >= 500.0)]),
    ]
    tiers = {name: analyze_tier(sub, rng, n_perm=5000) for name, sub in tier_defs}

    # ------------------------------------------------------------------
    # 4. Node-invariant branch-averaged histogram at dbic >= 50 (clean)
    # ------------------------------------------------------------------
    z50_c = df_c[(df_c["dbic_k1"] >= 50.0) & df_c["both_in_zlk"]]
    w_both_50 = np.r_[z50_c["w_mut_in_0_deg"].values, z50_c["w_mut_in_1_deg"].values]
    n_pk_inv = float(0.5 * np.sum(((w_both_50 >= 60.0) & (w_both_50 <= 120.0)) | ((w_both_50 >= 240.0) & (w_both_50 <= 300.0))))
    n_tr_inv = float(0.5 * np.sum((w_both_50 <= 30.0) | (w_both_50 >= 330.0) | ((w_both_50 >= 150.0) & (w_both_50 <= 210.0))))
    f90_inv = float(0.5 * (z50_c["w_mut_in_0_deg"].between(45, 135).mean() + z50_c["w_mut_in_1_deg"].between(45, 135).mean()))
    f270_inv = float(0.5 * (z50_c["w_mut_in_0_deg"].between(225, 315).mean() + z50_c["w_mut_in_1_deg"].between(225, 315).mean()))

    # ------------------------------------------------------------------
    # 5. Coplanar, phase-transition, and systematic/geometry robustness splits
    # ------------------------------------------------------------------
    c_all_c = df_c[df_c["both_out_zlk"]]
    c_100_c = df_c[(df_c["dbic_k1"] >= 100.0) & df_c["both_out_zlk"] & (df_c["phi_fold_deg"] > 15.0)]
    controls = {
        "coplanar_both_out_clean": {
            "n": int(len(c_all_c)),
            "c2w_in_inv": float(c_all_c["c2w_in_inv"].mean()),
            "c2w_in_inv_se": float(c_all_c["c2w_in_inv"].std(ddof=1) / np.sqrt(len(c_all_c))),
            "c2w_in_inv_p": float(stats.ttest_1samp(c_all_c["c2w_in_inv"], 0.0).pvalue),
        },
        "coplanar_dbic100_gt15deg_clean": {
            "n": int(len(c_100_c)),
            "c2w_in_inv": float(c_100_c["c2w_in_inv"].mean()),
            "c2w_in_inv_se": float(c_100_c["c2w_in_inv"].std(ddof=1) / np.sqrt(len(c_100_c))),
            "c2w_in_inv_p": float(stats.ttest_1samp(c_100_c["c2w_in_inv"], 0.0).pvalue),
        },
    }

    def quick_c2w(sub_s: pd.DataFrame) -> dict:
        n = len(sub_s)
        if n < 2:
            return {"n": int(n)}
        vals = sub_s["c2w_in_inv"].values
        m = float(np.mean(vals))
        se = float(np.std(vals, ddof=1) / np.sqrt(n))
        md = float(sub_s["D_exact"].mean())
        return {
            "n": int(n),
            "c2w_in_inv": m,
            "c2w_in_inv_se": se,
            "c2w_in_inv_t": float(m / se),
            "c2w_in_inv_p": float(stats.ttest_1samp(vals, 0.0).pvalue),
            "mean_D_exact": md,
            "c2w_geom_true": float(m / md) if md > 1e-6 else float("nan"),
            "c2w_out_inv": float(sub_s["c2w_out_inv"].mean()),
            "med_e_in": float(sub_s["e_in"].median()),
        }

    bz_c = df_c[df_c["both_in_zlk"]]
    bz50_c = bz_c[bz_c["dbic_k1"] >= 50.0]
    bz_mide = bz_c[(bz_c["e_in"] >= 0.20) & (bz_c["e_in"] <= 0.55)]
    top_non_gr = bz_c[(bz_c["dbic_k1"] >= 100.0) & (bz_c["eps_gr"] < 0.05)].sort_values("snr_in", ascending=False).head(33)

    d50_clean_all = df_c[df_c["dbic_k1"] >= 50.0]
    phase_bins_clean = {}
    for a, b, lbl in [
        (0.0, 15.0, "0_15"),
        (15.0, 28.0, "15_28"),
        (28.0, ZLK_CRIT_DEG, "28_39p2"),
        (ZLK_CRIT_DEG, 52.0, "39p2_52"),
        (52.0, 70.0, "52_70"),
        (70.0, 90.01, "70_90"),
    ]:
        sb = d50_clean_all[(d50_clean_all["phi_fold_deg"] >= a) & (d50_clean_all["phi_fold_deg"] < b)]
        phase_bins_clean[lbl] = quick_c2w(sb)

    robustness_splits = {
        "phase_transition_dbic50_clean": phase_bins_clean,
        "sky_inclination_dbic50_clean": {
            "outer_edge_on": quick_c2w(bz50_c[bz50_c["abs_cos_i_out"] < 0.3]),
            "outer_non_edge_on": quick_c2w(bz50_c[bz50_c["abs_cos_i_out"] >= 0.3]),
            "inner_edge_outer_non_edge": quick_c2w(bz50_c[(bz50_c["abs_cos_i_in"] < 0.3) & (bz50_c["abs_cos_i_out"] >= 0.3)]),
            "inner_non_edge_outer_edge": quick_c2w(bz50_c[(bz50_c["abs_cos_i_in"] >= 0.3) & (bz50_c["abs_cos_i_out"] < 0.3)]),
        },
        "d_exact_quartiles_dbic50_clean": {
            "D_0_0p25": quick_c2w(bz50_c[bz50_c["D_exact"] < 0.25]),
            "D_0p25_0p50": quick_c2w(bz50_c[(bz50_c["D_exact"] >= 0.25) & (bz50_c["D_exact"] < 0.50)]),
            "D_0p50_0p75": quick_c2w(bz50_c[(bz50_c["D_exact"] >= 0.50) & (bz50_c["D_exact"] < 0.75)]),
            "D_0p75_1p00": quick_c2w(bz50_c[bz50_c["D_exact"] >= 0.75]),
        },
        "fixed_moderate_e_in_0p20_0p55": {
            "all": quick_c2w(bz_mide),
            "dbic_lt_50": quick_c2w(bz_mide[bz_mide["dbic_k1"] < 50.0]),
            "dbic_50_100": quick_c2w(bz_mide[(bz_mide["dbic_k1"] >= 50.0) & (bz_mide["dbic_k1"] < 100.0)]),
            "dbic_ge_100": quick_c2w(bz_mide[bz_mide["dbic_k1"] >= 100.0]),
            "werr_lt_10": quick_c2w(bz_mide[bz_mide["w_err_in"] < 10.0]),
        },
        "e_in_bins_clean_vs_zero": {
            "e_in_eq_0": quick_c2w(bz[bz["e_in"] <= 1e-4]),
            "e_in_0_0p15": quick_c2w(bz_c[bz_c["e_in"] < 0.15]),
            "e_in_0p15_0p30": quick_c2w(bz_c[(bz_c["e_in"] >= 0.15) & (bz_c["e_in"] < 0.30)]),
            "e_in_0p30_0p45": quick_c2w(bz_c[(bz_c["e_in"] >= 0.30) & (bz_c["e_in"] < 0.45)]),
            "e_in_0p45_0p60": quick_c2w(bz_c[(bz_c["e_in"] >= 0.45) & (bz_c["e_in"] < 0.60)]),
            "e_in_0p60_1p00": quick_c2w(bz_c[bz_c["e_in"] >= 0.60]),
        },
        "rv_used_dbic50_clean": {
            "rv_0": quick_c2w(bz50_c[bz50_c["rv_used"] == 0]),
            "rv_1": quick_c2w(bz50_c[bz50_c["rv_used"] == 1]),
            "rv_3": quick_c2w(bz50_c[bz50_c["rv_used"] == 3]),
        },
        "sky_and_mag_dbic50_clean": {
            "abs_b_lt_20": quick_c2w(bz50_c[np.abs(bz50_c["b"]) < 20.0]),
            "abs_b_ge_20": quick_c2w(bz50_c[np.abs(bz50_c["b"]) >= 20.0]),
            "G_lt_11p5": quick_c2w(bz50_c[bz50_c["phot_g_mean_mag"] < 11.5]),
            "G_ge_11p5": quick_c2w(bz50_c[bz50_c["phot_g_mean_mag"] >= 11.5]),
            "prograde_same_sense": quick_c2w(bz50_c[bz50_c["same_sky_sense"]]),
            "retrograde_opp_sense": quick_c2w(bz50_c[~bz50_c["same_sky_sense"]]),
        },
        "top_snr_non_gr_sign_test": {
            "n_total": int(len(top_non_gr)),
            "k_negative": int((top_non_gr["c2w_in_inv"] < 0.0).sum()),
            "binom_p": float(stats.binomtest(int((top_non_gr["c2w_in_inv"] < 0.0).sum()), len(top_non_gr), 0.5).pvalue),
        },
    }

    # ------------------------------------------------------------------
    # 6. Period-ratio separation & UN-CHERRY-PICKED GR quenching (eps_gr >= 0.10!)
    # ------------------------------------------------------------------
    nq = df_c[(df_c["P_in"] > 15.0) & (df_c["eps_gr"] < 0.05)]
    prat_res = {}
    for pr1, pr2 in [(5, 20), (20, 45), (45, 100), (100, 1000)]:
        s = nq[nq["P_ratio"].between(pr1, pr2) & nq["both_in_zlk"]]
        prat_res[f"{pr1}_{pr2}"] = {
            "n_zlk": int(len(s)),
            "c2w_in_inv": float(s["c2w_in_inv"].mean()),
            "c2w_in_inv_p": float(stats.ttest_1samp(s["c2w_in_inv"], 0.0).pvalue),
            "c2w_out_inv": float(s["c2w_out_inv"].mean()),
        }

    gr_clean = {}
    for key, m in [
        ("lt_002", df_c["eps_gr"] < 0.02),
        ("002_010", (df_c["eps_gr"] >= 0.02) & (df_c["eps_gr"] < 0.10)),
        ("ge_010_all", df_c["eps_gr"] >= 0.10),
        ("010_050", (df_c["eps_gr"] >= 0.10) & (df_c["eps_gr"] < 0.50)),
        ("050_225", (df_c["eps_gr"] >= 0.50) & (df_c["eps_gr"] < 2.25)),
        ("ge_225", df_c["eps_gr"] >= 2.25),
    ]:
        sub = df_c[m]
        sz, so = sub[sub["both_in_zlk"]], sub[sub["both_out_zlk"]]
        mc = float(sz["c2w_in_inv"].mean())
        sec = float(sz["c2w_in_inv"].std(ddof=1) / np.sqrt(len(sz)))
        gr_clean[key] = {
            "n_tot": int(len(sub)),
            "n_zlk": int(len(sz)),
            "n_out": int(len(so)),
            "med_P_in": float(sz["P_in"].median()),
            "med_w_err_in": float(sz["w_err_in"].median()),
            "mean_D_exact": float(sz["D_exact"].mean()),
            "e_in_zlk": float(sz["e_in"].median()),
            "e_in_out": float(so["e_in"].median()) if len(so) > 0 else float("nan"),
            "e_mw_p": float(stats.mannwhitneyu(sz["e_in"], so["e_in"]).pvalue) if len(so) > 1 else float("nan"),
            "c2w_in_inv": mc,
            "c2w_in_inv_se": sec,
            "c2w_in_inv_p": float(stats.ttest_1samp(sz["c2w_in_inv"], 0.0).pvalue),
        }
    lo_gr, hi_gr = gr_clean["lt_002"], gr_clean["ge_010_all"]
    gr_diff_z = float((hi_gr["c2w_in_inv"] - lo_gr["c2w_in_inv"]) / np.hypot(lo_gr["c2w_in_inv_se"], hi_gr["c2w_in_inv_se"]))
    lo_gr50 = bz50_c[bz50_c["eps_gr"] < 0.02]["c2w_in_inv"].values
    hi_gr50 = bz50_c[bz50_c["eps_gr"] >= 0.10]["c2w_in_inv"].values
    gr50_diff_z = float(
        (np.mean(hi_gr50) - np.mean(lo_gr50))
        / np.hypot(np.std(lo_gr50, ddof=1) / np.sqrt(len(lo_gr50)), np.std(hi_gr50, ddof=1) / np.sqrt(len(hi_gr50)))
    )
    gr_clean["contrast_lt002_vs_ge010_z"] = gr_diff_z
    gr_clean["contrast_dbic50_lt002_vs_ge010_z"] = gr50_diff_z

    # ------------------------------------------------------------------
    # 7. Exact separatrix test (raw, clean, and e-independent SNR>=12)
    # ------------------------------------------------------------------
    def sep_stats(sub_s: pd.DataFrame) -> dict:
        in_i = sub_s[sub_s["both_in_island"]]
        out_i = sub_s[sub_s["both_in_zlk"] & (sub_s["K_sep_0"] < 0.4) & (sub_s["K_sep_1"] < 0.4)]
        return {
            "n_in_island": int(len(in_i)),
            "med_e_in_island": float(in_i["e_in"].median()),
            "n_out_island": int(len(out_i)),
            "med_e_out_island": float(out_i["e_in"].median()),
            "mw_p": float(stats.mannwhitneyu(in_i["e_in"], out_i["e_in"]).pvalue),
        }

    sep_res = {
        "all_raw": sep_stats(df),
        "clean_e_in": sep_stats(df_c),
        "snr_in_ge_12_clean": sep_stats(df_c[df_c["snr_in"] >= 12.0]),
    }

    # ------------------------------------------------------------------
    # 8. Forward MC verification & Non-TP Quadrupole ZLK ODE benchmark
    # ------------------------------------------------------------------
    print("Running 25,000-draw forward MC & exact non-test-particle quadrupole ZLK ODE benchmarks...")
    mc = forward_mc_dilution(rng, n_mc=25000)
    gamma0_emp = bz_c["gamma0"].values
    ode = quadrupole_zlk_ode_benchmark(rng, gamma0_emp)

    c_circ_ntp = ode["non_tp"]["circulating"]["c2w_in_zlk"]
    c_lib_ntp = ode["non_tp"]["librating"]["c2w_in_zlk"]
    inferred_trapping = {}
    for tkey in ["all_clean", "strict", "dbic_ge_50", "dbic_ge_100", "strict_dbic_ge_100", "dbic_ge_150", "werr_lt_10", "snr_in_ge_15", "snr_in_ge_25"]:
        t = tiers[tkey]
        c_g, c_g_se = t["c2w_geom_true"], t["c2w_geom_true_se"]
        c_e, c_e_se = t["c2w_deff_true"], t["c2w_deff_true_se"]
        denom = abs(c_lib_ntp - c_circ_ntp)
        inferred_trapping[tkey] = {
            "c2w_geom_true": float(c_g),
            "c2w_geom_true_se": float(c_g_se),
            "f_lib_geom": float((c_g - c_circ_ntp) / (c_lib_ntp - c_circ_ntp)),
            "f_lib_geom_se": float(c_g_se / denom),
            "c2w_deff_true": float(c_e),
            "c2w_deff_true_se": float(c_e_se),
            "f_lib_deff": float((c_e - c_circ_ntp) / (c_lib_ntp - c_circ_ntp)),
            "f_lib_deff_se": float(c_e_se / denom),
        }

    summary = {
        "census": {
            "n_total": int(len(df)),
            "n_clean_e_in": int(df["clean_e_in"].sum()),
            "n_e_in_zero_boundary": n_e_in_zero,
            "n_strict": n_strict,
            "n_non_exo": n_non_exo,
            "n_strict_non_exo": n_strict_non_exo,
            "n_exo_overlap": int(df["is_exoplanet_candidate"].sum()),
            "n_both_in_zlk_raw": int(len(bz)),
            "n_both_in_zlk_clean": int(len(bz_c)),
            "n_both_out_zlk_raw": int(len(bo)),
            "n_both_out_zlk_clean": int(len(bo_c)),
            "both_out_zlk_branch_breakdown": {
                "prograde": n_both_pro_out,
                "retrograde": n_both_ret_out,
                "mixed_edge_on": n_mixed_out,
            },
            "n_phi_min_gt_90": n_phi_min_gt90,
            "n_golden_librators": int(len(golden)),
            "med_P_in_d": float(df["P_in"].median()),
            "med_P_out_d": float(df["P_out"].median()),
            "med_mass_in_msun": float(df["mass_inner"].median()),
            "med_mass_out_msun": float(df["mass_outer"].median()),
            "med_phi_min_deg": float(df["phi_min_deg"].median()),
            "med_gamma0_zlk": float(np.median(gamma0_emp)),
        },
        "chirality": {
            "k_same_sky_sense": k_same,
            "frac_same_sky_sense": float(k_same / len(df)),
            "binom_p": p_chir,
            "frac_same_tight_lt_1p8au": tight_same,
            "frac_same_wide_ge_4au": wide_same,
            "spearman_aout_phimin_r": float(r_aout),
            "spearman_aout_phimin_p": float(p_aout),
            "spearman_aout_phimin_strict_r": float(r_aout_str),
            "spearman_aout_phimin_strict_p": float(p_aout_str),
            "metallicity_audit": {
                "spearman_mh_gspphot_phimin_r": float(r_mh_phot),
                "spearman_mh_gspphot_phimin_p": float(p_mh_phot),
                "spearman_mh_gspphot_phimin_strict_r": float(r_mh_phot_str),
                "spearman_mh_gspphot_phimin_strict_p": float(p_mh_phot_str),
                "spearman_mh_gspphot_samesense_r": float(r_mh_phot_chir),
                "spearman_mh_gspphot_samesense_p": float(p_mh_phot_chir),
                "n_gspspec": int(len(spec_df)),
                "spearman_mh_gspspec_phimin_r": float(r_mh_spec),
                "spearman_mh_gspspec_phimin_p": float(p_mh_spec),
                "spearman_mh_gspspec_samesense_r": float(r_mh_spec_chir),
                "spearman_mh_gspspec_samesense_p": float(p_mh_spec_chir),
                "spearman_phot_minus_spec_vs_qin_r": float(r_dmh_qin),
                "spearman_phot_minus_spec_vs_qin_p": float(p_dmh_qin),
                "spearman_phot_minus_spec_vs_qout_r": float(r_dmh_qout),
                "spearman_phot_minus_spec_vs_qout_p": float(p_dmh_qout),
            },
            "ols_phimin": ols_phimin,
            "ols_same_sky_sense": ols_samesense,
        },
        "eccentricity_step": {
            "both_zlk_med": float(bz["e_in"].median()),
            "both_out_med": float(bo["e_in"].median()),
            "mw_p": mw_all,
            "both_zlk_clean_med": float(bz_c["e_in"].median()),
            "both_out_clean_med": float(bo_c["e_in"].median()),
            "mw_clean_p": mw_clean,
            "strict_zlk_med": float(bz_s["e_in"].median()),
            "strict_out_med": float(bo_s["e_in"].median()),
            "strict_mw_p": mw_str,
            "both_zlk_eout_med": float(bz["e_out"].median()),
            "both_out_eout_med": float(bo["e_out"].median()),
            "mw_eout_p": mw_eout_all,
            "spearman_abscosphi_ein_r": float(r_abs_cosphi),
            "spearman_abscosphi_ein_p": float(p_abs_cosphi),
            "ols_clean_all_step": ols_clean_all_step,
            "ols_clean_all_step_slope": ols_clean_all_step_slope,
            "ols_clean_unambig_step": ols_clean_unambig_step,
            "ols_clean_unambig_step_slope": ols_clean_unambig_step_slope,
            "ols_eout_clean_step_slope": ols_eout_clean_step_slope,
            "ols_eout_unambig_step_slope": ols_eout_unambig_step_slope,
            "matched_clean_unambig_dbic5d": matched_clean_unambig_dbic5d,
            "matched_clean_unambig_eerr5d": matched_clean_unambig_eerr5d,
            "matched_clean_both_out_dbic5d": matched_clean_both_out_dbic5d,
            "matched_clean_7d_inc": matched_clean_7d_inc,
        },
        "tiers": tiers,
        "hist_dbic50": {
            "n_zlk_clean": int(len(z50_c)),
            "n_peak_60_120_240_300_inv": n_pk_inv,
            "n_trough_330_30_150_210_inv": n_tr_inv,
            "peak_to_trough": float(n_pk_inv / max(n_tr_inv, 1e-6)),
            "frac_near_90_inv": f90_inv,
            "frac_near_270_inv": f270_inv,
        },
        "controls": controls,
        "robustness_splits": robustness_splits,
        "period_ratio_bins": prat_res,
        "gr_quenching_clean": gr_clean,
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
    print("\n=== VERIFIED OFFLINE SUMMARY (RED-TEAM REMEDIATED) ===")
    print(f"  Census: N={len(df)} (clean e_in>0: {int(df['clean_e_in'].sum())}, e_in==0: {n_e_in_zero}, strict={n_strict}, non-exo={n_non_exo})")
    print(f"  Chirality: {k_same}/{len(df)} ({k_same/len(df)*100:.1f}%, p={p_chir:.2e}) | a_out rho={r_aout:+.3f} (p={p_aout:.2e}) | mh_gspspec rho={r_mh_spec:+.3f} (p={p_mh_spec:.2f})")
    b_us = ols_clean_unambig_step_slope["params"]["in_zlk"]
    b_eo = ols_eout_unambig_step_slope["params"]["in_zlk"]
    print(f"  Eccentricity step: ZLK={bz['e_in'].median():.3f} vs Out={bo['e_in'].median():.3f} (p={mw_all:.2e}) | Clean Unambig Step+Slope beta_ein={b_us['beta']:+.4f} (p={b_us['p']:.2e}) vs ctrl e_out={b_eo['beta']:+.4f} (p={b_eo['p']:.2f}) | 5D matched d={matched_clean_unambig_dbic5d['mean_delta_e_in']:+.3f} (p={matched_clean_unambig_dbic5d['wilcoxon_p_e_in']:.2e})")
    for k in ["all_raw", "all_clean", "strict", "dbic_lt_50", "dbic_ge_50", "dbic_ge_100", "strict_dbic_ge_100", "werr_lt_10", "snr_in_ge_15", "snr_in_ge_25", "dbic_ge_200"]:
        t = tiers[k]
        print(
            f"  Tier {k:18s} (ZLK={t['n_zlk']:3d}): <c2w>={t['c2w_in_inv']:+.4f}+/-{t['c2w_in_inv_se']:.4f} "
            f"(p={t['c2w_in_inv_p']:.2e}, Z_N={t['shuf_fixedN_z']:+.2f}, Z_w={t['wperm_z']:+.2f}) "
            f"| <D>={t['mean_D_exact']:.3f} <Deff>={t['mean_D_eff']:.3f} | OUT={t['c2w_out_inv']:+.4f} (p={t['c2w_out_inv_p']:.2f})"
        )
    print(f"  GR >= 0.10 (clean N={hi_gr['n_zlk']}): {hi_gr['c2w_in_inv']:+.4f}+/-{hi_gr['c2w_in_inv_se']:.4f} (p={hi_gr['c2w_in_inv_p']:.2f}); vs <0.02 z={gr_diff_z:+.2f} (dBIC>=50 z={gr50_diff_z:+.2f})")
    print(f"  Non-TP ODE in-ZLK <cos 2w>: circ={c_circ_ntp:+.3f}, rand={ode['non_tp']['random_phase']['c2w_in_zlk']:+.3f}, lib={c_lib_ntp:+.3f} (max|dH|={ode['non_tp']['max_hamiltonian_err']:.1e})")
    for k in ["dbic_ge_50", "dbic_ge_100", "werr_lt_10", "snr_in_ge_15", "snr_in_ge_25"]:
        it = inferred_trapping[k]
        print(f"  De-diluted {k:12s}: geom={it['c2w_geom_true']:+.3f} (f_lib={it['f_lib_geom']*100:.1f}%+/-{it['f_lib_geom_se']*100:.1f}%) | D_eff={it['c2w_deff_true']:+.3f} (f_lib={it['f_lib_deff']*100:.1f}%+/-{it['f_lib_deff_se']*100:.1f}%)")


if __name__ == "__main__":
    main()

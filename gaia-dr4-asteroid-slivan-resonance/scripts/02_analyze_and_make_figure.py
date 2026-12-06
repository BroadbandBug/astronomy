#!/usr/bin/env python3
"""
100% offline analysis and four-panel RNAAS figure generator for detection of the
s_6 secular spin-orbit resonance (Cassini State 2 / Slivan states) across the
middle and outer main asteroid belt in Gaia DR4.

Reads only vetted local datasets in data/:
  - gaia_dr4_mainbelt_spins.csv.gz     (primary flags=0, N=28,749)
  - gaia_dr4_flags8_replication.csv.gz (replication flags=8, N=16,162)
  - external_spin_crossval.csv.gz      (Durech+2023 DR3 convex; Durech+2018/2020 non-Gaia)

Outputs:
  - data/summary_stats.json
  - figures/rnaas_figure1.pdf
  - figures/rnaas_figure1.png
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
import numpy as np
import pandas as pd
from scipy import stats
from scipy.integrate import quad
from scipy.optimize import curve_fit
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Exact precession constant K_alpha = (3/2) * (2*pi / 8765.81277 h) * 206264.806247 ''/rad
K_ALPHA = 1.5 * (2.0 * np.pi / 8765.81277) * 206264.806247  # 221.7707 ''/yr * AU^3 / h
S6_LASKAR = 26.345  # |s_6| in arcsec/yr (Laskar 1988, A&A 198, 341)

# Generous AstDyS/Nesvorny ecliptic bounding boxes for 16 major asteroid families:
# (name, a_min, a_max, sin_i_min, sin_i_max, e_min, e_max)
MAJOR_FAMILY_BOXES = [
    ("Flora", 2.15, 2.34, 0.04, 0.14, 0.08, 0.22),
    ("Vesta", 2.25, 2.49, 0.09, 0.15, 0.06, 0.15),
    ("NysaPolana", 2.28, 2.49, 0.01, 0.08, 0.10, 0.23),
    ("Massalia", 2.33, 2.48, 0.00, 0.05, 0.12, 0.20),
    ("Eunomia", 2.52, 2.75, 0.18, 0.26, 0.10, 0.20),
    ("Maria", 2.50, 2.68, 0.23, 0.29, 0.05, 0.15),
    ("Adeona", 2.60, 2.72, 0.18, 0.23, 0.13, 0.22),
    ("Gefion", 2.70, 2.82, 0.14, 0.19, 0.10, 0.17),
    ("Dora", 2.74, 2.82, 0.12, 0.16, 0.17, 0.24),
    ("Koronis", 2.82, 2.96, 0.01, 0.07, 0.01, 0.11),
    ("Eos", 2.95, 3.09, 0.14, 0.21, 0.03, 0.13),
    ("Themis", 3.05, 3.25, 0.00, 0.06, 0.09, 0.23),
    ("Hygiea", 3.06, 3.25, 0.06, 0.12, 0.08, 0.19),
    ("Veritas", 3.14, 3.20, 0.14, 0.18, 0.04, 0.10),
    ("Hungaria", 1.80, 2.02, 0.30, 0.45, 0.00, 0.15),
    ("Phocaea", 2.25, 2.45, 0.34, 0.46, 0.15, 0.35),
]


def compute_laplace_lagrange_s6(epoch_yr: float = 2018.0) -> dict:
    """First-principles 4-giant-planet Laplace-Lagrange nodal eigenmode solution (J2000 -> epoch)."""
    planets = [
        ("Jupiter", 1.0 / 1047.3486, 5.203363, 1.30530, 100.55615),
        ("Saturn", 1.0 / 3497.898, 9.537070, 2.48446, 113.71504),
        ("Uranus", 1.0 / 22902.98, 19.191264, 0.76986, 74.22988),
        ("Neptune", 1.0 / 19412.24, 30.068963, 1.76917, 131.72169),
    ]

    def b32_1(alpha: float) -> float:
        val, _ = quad(
            lambda psi: np.cos(psi) / (1.0 - 2.0 * alpha * np.cos(psi) + alpha**2) ** 1.5,
            0.0,
            2.0 * np.pi,
        )
        return val / np.pi

    n_pl = len(planets)
    B = np.zeros((n_pl, n_pl))
    n_as = [1296000.0 * p[2] ** (-1.5) for p in planets]
    for j in range(n_pl):
        for k in range(n_pl):
            if j == k:
                continue
            aj, ak, mk = planets[j][2], planets[k][2], planets[k][1]
            alpha = min(aj, ak) / max(aj, ak)
            abar = alpha if aj < ak else 1.0
            term = 0.25 * n_as[j] * mk * alpha * abar * b32_1(alpha)
            B[j, k] = term
            B[j, j] -= term

    eigvals, eigvecs = np.linalg.eig(B)
    zeta0 = np.array(
        [np.sin(np.deg2rad(p[3])) * np.exp(1j * np.deg2rad(p[4])) for p in planets]
    )
    coeffs = np.linalg.solve(eigvecs, zeta0)

    i_s6 = int(np.argmin(np.abs(np.real(eigvals) - (-26.0))))
    s6_lin = float(np.real(eigvals[i_s6]))
    v6 = np.real(eigvecs[:, i_s6])
    dom = int(np.argmax(np.abs(v6)))
    sgn = 1.0 if v6[dom] > 0 else -1.0
    c6 = coeffs[i_s6] * sgn
    gamma6_j2000 = float(np.rad2deg(np.angle(c6)) % 360.0)
    dt = epoch_yr - 2000.0
    gamma6_ep = float((gamma6_j2000 + s6_lin * dt / 3600.0) % 360.0)

    # Forced main-belt s_6 node (for a in [2.1, 3.3] AU):
    # Denominator (s_6 - s_free) > 0 since s_free < s_6 < 0; the 180-deg anti-alignment
    # relative to Saturn's gamma_6 phase comes from the numerator because Jupiter's s_6
    # eigenvector component has opposite sign to Saturn's and Jupiter's forcing dominates.
    I_k6 = eigvecs[:, i_s6] * coeffs[i_s6]
    forced_by_a = {}
    for a_ast in [2.20, 2.65, 3.10]:
        n_ast = 1296000.0 * a_ast ** (-1.5)
        b_ast = 0.0
        num = 0.0j
        for k, p in enumerate(planets):
            alpha = a_ast / p[2]
            b_ak = 0.25 * n_ast * p[1] * (alpha**2) * b32_1(alpha)
            b_ast -= b_ak
            num += b_ak * I_k6[k]
        mu6 = (num / (s6_lin - b_ast)) * np.exp(1j * np.deg2rad(s6_lin * dt / 3600.0))
        om_f = float(np.rad2deg(np.angle(mu6)) % 360.0)
        lam_n6 = float((om_f - 90.0) % 360.0)
        lam_c2 = float((lam_n6 + 180.0) % 360.0)
        forced_by_a[f"{a_ast:.2f}_AU"] = {
            "s_free_as_yr": round(float(b_ast), 2),
            "I6_deg": round(float(np.rad2deg(np.abs(mu6))), 3),
            "Omega_forced_deg": round(om_f, 2),
            "lambda_n6_deg": round(lam_n6, 2),
            "lambda_C2_deg": round(lam_c2, 2),
        }

    om_mb = float((gamma6_ep + 180.0) % 360.0)
    lam_c2_deg = float((om_mb + 90.0) % 360.0)
    return {
        "epoch_yr": epoch_yr,
        "s6_linear_as_yr": round(s6_lin, 3),
        "s6_laskar_as_yr": -S6_LASKAR,
        "gamma6_j2000_deg": round(gamma6_j2000, 2),
        "gamma6_epoch_deg": round(gamma6_ep, 2),
        "Omega_forced_MB_deg": round(om_mb, 2),
        "lambda_C2_deg": round(lam_c2_deg, 2),
        "lambda_mirror_deg": round((lam_c2_deg + 180.0) % 360.0, 2),
        "phase_uncertainty_note": (
            "4-planet linear Laplace-Lagrange from J2000 osculating elements gives "
            "s6 = -25.989 ''/yr (vs nonlinear -26.345 ''/yr) and has ~2 deg sensitivity "
            "to short-period Jupiter-Saturn perturbations."
        ),
        "forced_by_a": forced_by_a,
    }


def rayleigh_stats(angles_deg: np.ndarray, harm: int = 1) -> dict:
    n = int(len(angles_deg))
    if n == 0:
        return {"N": 0, "R": 0.0, "Z": 0.0, "phi_deg": 0.0, "p": 1.0}
    a = np.deg2rad(angles_deg) * harm
    c, s = float(np.cos(a).mean()), float(np.sin(a).mean())
    R = float(np.hypot(c, s))
    Z = float(n * R**2)
    phi = float((np.rad2deg(np.arctan2(s, c)) / harm) % (360.0 / harm))
    p = float(np.exp(-Z)) if Z < 700 else 0.0
    return {"N": n, "R": R, "Z": Z, "phi_deg": phi, "p": p}


def _chiral_from_cs(
    cp: np.ndarray,
    sp: np.ndarray,
    cr: np.ndarray,
    sr: np.ndarray,
    ref_deg: float,
    harm: int,
    n_boot: int,
    seed: int,
) -> dict:
    """Exact 2x2 covariance Wald chi2, projection onto ref_deg, and quadrature phase test."""
    n_p, n_r = int(len(cp)), int(len(cr))
    if n_p < 5 or n_r < 5:
        return {
            "N_pro": n_p,
            "N_ret": n_r,
            "amp": 0.0,
            "angle_deg": 0.0,
            "angle_err_deg": 0.0,
            "chi2": 0.0,
            "p_chi2": 1.0,
            "proj": 0.0,
            "se_proj": 0.0,
            "z_proj": 0.0,
            "quad": 0.0,
            "se_quad": 0.0,
            "z_quad": 0.0,
        }
    dc, ds = float(cp.mean() - cr.mean()), float(sp.mean() - sr.mean())
    cov_p = np.cov(cp, sp, ddof=1) / n_p
    cov_r = np.cov(cr, sr, ddof=1) / n_r
    S = cov_p + cov_r
    sxx, syy, sxy = float(S[0, 0]), float(S[1, 1]), float(S[0, 1])
    det = sxx * syy - sxy * sxy
    if det > 0.0:
        chi2 = float((syy * dc**2 - 2.0 * sxy * dc * ds + sxx * ds**2) / det)
    else:
        chi2 = 0.0
    p_chi2 = float(stats.chi2.sf(chi2, df=2))
    amp = float(np.hypot(dc, ds))
    ang = float((np.rad2deg(np.arctan2(ds, dc)) / harm) % (360.0 / harm))

    th = np.deg2rad(ref_deg) * harm
    ct, st = float(np.cos(th)), float(np.sin(th))
    proj = float(dc * ct + ds * st)
    se_proj = float(np.sqrt(max(ct * ct * sxx + st * st * syy + 2.0 * ct * st * sxy, 0.0)))
    z_proj = float(proj / se_proj) if se_proj > 0.0 else 0.0

    quad_val = float(-dc * st + ds * ct)
    se_quad = float(np.sqrt(max(st * st * sxx + ct * ct * syy - 2.0 * ct * st * sxy, 0.0)))
    z_quad = float(quad_val / se_quad) if se_quad > 0.0 else 0.0

    rng = np.random.default_rng(seed)
    per = 360.0 / harm
    diffs = np.empty(n_boot)
    for k in range(n_boot):
        ip = rng.integers(0, n_p, n_p)
        ir = rng.integers(0, n_r, n_r)
        bdc = cp[ip].mean() - cr[ir].mean()
        bds = sp[ip].mean() - sr[ir].mean()
        ba = (np.rad2deg(np.arctan2(bds, bdc)) / harm) % per
        diffs[k] = ((ba - ang + per / 2.0) % per) - per / 2.0

    return {
        "N_pro": n_p,
        "N_ret": n_r,
        "amp": round(amp, 4),
        "angle_deg": round(ang, 2),
        "angle_err_deg": round(float(np.std(diffs)), 2),
        "chi2": round(chi2, 2),
        "p_chi2": p_chi2,
        "proj": round(proj, 4),
        "se_proj": round(se_proj, 4),
        "z_proj": round(z_proj, 2),
        "quad": round(quad_val, 4),
        "se_quad": round(se_quad, 4),
        "z_quad": round(z_quad, 2),
    }


def chiral_vector_stats(
    lam_p: np.ndarray,
    lam_r: np.ndarray,
    ref_deg: float,
    harm: int = 2,
    n_boot: int = 1000,
    seed: int = 2026,
) -> dict:
    ap = np.deg2rad(lam_p) * harm
    ar = np.deg2rad(lam_r) * harm
    return _chiral_from_cs(
        np.cos(ap), np.sin(ap), np.cos(ar), np.sin(ar), ref_deg, harm, n_boot, seed
    )


def chiral_both_pole_h2_stats(
    df_sub: pd.DataFrame,
    ref_deg: float,
    pro_col: str = "pro",
    n_boot: int = 500,
    seed: int = 2026,
) -> dict:
    """
    Statistically unbiased H2 chiral test for external catalogs with mirror poles
    (lambda1 < lambda2 sorting symmetry). Averages cos(2*lam) and sin(2*lam) equally
    across {lambda1, lambda2} when lambda2 is finite, eliminating sorting bias.
    """
    l1 = np.deg2rad(df_sub["lambda1"].values) * 2.0
    c = np.cos(l1)
    s = np.sin(l1)
    has2 = np.isfinite(df_sub["lambda2"].values)
    l2 = np.deg2rad(np.where(has2, df_sub["lambda2"].values, 0.0)) * 2.0
    c = np.where(has2, 0.5 * (c + np.cos(l2)), c)
    s = np.where(has2, 0.5 * (s + np.sin(l2)), s)
    is_p = df_sub[pro_col].values == 1
    return _chiral_from_cs(
        c[is_p], s[is_p], c[~is_p], s[~is_p], ref_deg, 2, n_boot, seed
    )


def chiral_bundle(
    sub: pd.DataFrame,
    ref_deg: float,
    pro_col: str = "prograde",
    lon_col: str = "pole_long",
    n_boot: int = 1000,
) -> dict:
    lp = sub[sub[pro_col] == 1][lon_col].values
    lr = sub[sub[pro_col] == 0][lon_col].values
    return {
        "H1": chiral_vector_stats(lp, lr, ref_deg, harm=1, n_boot=n_boot, seed=101),
        "H2": chiral_vector_stats(lp, lr, ref_deg, harm=2, n_boot=n_boot, seed=202),
        "Pro_raw_H1": rayleigh_stats(lp, harm=1),
        "Pro_raw_H2": rayleigh_stats(lp, harm=2),
        "Ret_raw_H1": rayleigh_stats(lr, harm=1),
        "Ret_raw_H2": rayleigh_stats(lr, harm=2),
    }


def add_derived_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["sin_i_ecl"] = np.sin(np.deg2rad(out["i_ecl"]))
    out["sin_beta"] = np.sin(np.deg2rad(out["pole_lat"]))
    out["H_d"] = (1.0 + out["ba_ratio"] ** 2 - 2.0 * out["ca_ratio"] ** 2) / (
        2.0 * (1.0 + out["ba_ratio"] ** 2)
    )
    out["Q"] = out["abs_P"] * (out["a_osc"] ** (-3.0)) * ((1.0 - out["e_osc"] ** 2) ** (-1.5))
    out["X"] = out["Q"] * out["sin_beta"]
    out["psi_dot"] = K_ALPHA * out["H_d"] * out["X"]
    out["dlam_om"] = (out["pole_long"] - out["om_ecl"]) % 360.0

    # True 3D obliquity relative to instantaneous orbit normal n = (sin i sin Om, -sin i cos Om, cos i)
    b_rad = np.deg2rad(out["pole_lat"])
    l_rad = np.deg2rad(out["pole_long"])
    i_rad = np.deg2rad(out["i_ecl"])
    om_rad = np.deg2rad(out["om_ecl"])
    sx = np.cos(b_rad) * np.cos(l_rad)
    sy = np.cos(b_rad) * np.sin(l_rad)
    sz = np.sin(b_rad)
    nx = np.sin(i_rad) * np.sin(om_rad)
    ny = -np.sin(i_rad) * np.cos(om_rad)
    nz = np.cos(i_rad)
    cos_eps = np.clip(sx * nx + sy * ny + sz * nz, -1.0, 1.0)
    out["abs_cos_eps"] = np.abs(cos_eps)
    out["eps_deg"] = np.rad2deg(np.arccos(out["abs_cos_eps"]))
    out["X_true"] = out["Q"] * out["abs_cos_eps"]

    in_fam = np.zeros(len(out), dtype=bool)
    for _, a0, a1, si0, si1, e0, e1 in MAJOR_FAMILY_BOXES:
        in_fam |= (
            (out["a_osc"] >= a0)
            & (out["a_osc"] <= a1)
            & (out["sin_i_ecl"] >= si0)
            & (out["sin_i_ecl"] <= si1)
            & (out["e_osc"] >= e0)
            & (out["e_osc"] <= e1)
        )
    out["is_bg_box"] = (~in_fam) & (out["fam"] == -1)

    pts = np.column_stack(
        [out["a_osc"] / 0.05, out["e_osc"] / 0.02, out["sin_i_ecl"] / 0.02]
    )
    dists, _ = cKDTree(pts).query(pts, k=16)
    out["knn15"] = dists[:, -1]
    out["is_bg_knn50"] = out["knn15"] >= out["knn15"].median()
    out["is_bg_knn25"] = out["knn15"] >= out["knn15"].quantile(0.75)
    out["is_bg_knn10"] = out["knn15"] >= out["knn15"].quantile(0.90)
    return out


def gauss_log(logx: np.ndarray, amp: float, mu: float, sig: float, c0: float) -> np.ndarray:
    return c0 + amp * np.exp(-0.5 * ((logx - mu) / sig) ** 2)


def build_spectrum(df: pd.DataFrame, col: str, lo: float, hi: float, n_bins: int, lam_c2: float, min_n: int = 30) -> pd.DataFrame:
    edges = 10.0 ** np.linspace(np.log10(lo), np.log10(hi), n_bins + 1)
    pro = df[df["prograde"] == 1]
    ret = df[df["prograde"] == 0]
    rows = []
    for i in range(n_bins):
        gp = pro[(pro[col] >= edges[i]) & (pro[col] < edges[i + 1])]
        gr = ret[(ret[col] >= edges[i]) & (ret[col] < edges[i + 1])]
        if len(gp) >= min_n and len(gr) >= min_n:
            xm = float(np.sqrt(edges[i] * edges[i + 1]))
            c2p = np.cos(2.0 * (np.deg2rad(gp["pole_long"]) - lam_c2))
            c2r = np.cos(2.0 * (np.deg2rad(gr["pole_long"]) - lam_c2))
            c1p = np.cos(np.deg2rad(gp["pole_long"]) - lam_c2)
            c1r = np.cos(np.deg2rad(gr["pole_long"]) - lam_c2)
            dc2 = float(c2p.mean() - c2r.mean())
            se2 = float(np.sqrt(c2p.var(ddof=1) / len(gp) + c2r.var(ddof=1) / len(gr)))
            dc1 = float(c1p.mean() - c1r.mean())
            se1 = float(np.sqrt(c1p.var(ddof=1) / len(gp) + c1r.var(ddof=1) / len(gr)))
            pr = float((len(gp) / len(pro)) / (len(gr) / len(ret)))
            rows.append(
                {
                    "X_mid": xm,
                    "N_pro": int(len(gp)),
                    "N_ret": int(len(gr)),
                    "dC2": dc2,
                    "se_dC2": se2,
                    "dC1": dc1,
                    "se_dC1": se1,
                    "P_over_R": pr,
                }
            )
    return pd.DataFrame(rows)


def fit_resonance_line(spec_df: pd.DataFrame, val_col: str, se_col: str, p0_peak: float = 0.42) -> tuple[dict, np.ndarray]:
    lx = np.log10(spec_df["X_mid"].values)
    y = spec_df[val_col].values
    se = spec_df[se_col].values
    popt, pcov = curve_fit(
        gauss_log,
        lx,
        y,
        p0=[0.18, np.log10(p0_peak), 0.16, 0.02],
        bounds=([0.0, np.log10(0.10), 0.03, -0.3], [0.8, np.log10(1.50), 0.80, 0.3]),
        sigma=se,
        absolute_sigma=True,
        maxfev=10000,
    )
    perr = np.sqrt(np.diag(pcov))
    pk = float(10.0 ** popt[1])
    pk_err = float(pk * np.log(10.0) * perr[1])
    chi2_fit = float(np.sum(((y - gauss_log(lx, *popt)) / se) ** 2))
    chi2_zero = float(np.sum((y / se) ** 2))
    w = 1.0 / (se**2)
    flat_mu = float(np.sum(w * y) / np.sum(w))
    chi2_flat = float(np.sum(((y - flat_mu) / se) ** 2))
    dchi2_zero = float(chi2_zero - chi2_fit)
    dchi2_flat = float(chi2_flat - chi2_fit)
    p_zero = float(stats.chi2.sf(dchi2_zero, df=4))
    p_flat = float(stats.chi2.sf(dchi2_flat, df=3))
    sig_zero = float(stats.norm.isf(p_zero / 2.0)) if p_zero > 0 else float("inf")
    sig_flat = float(stats.norm.isf(p_flat / 2.0)) if p_flat > 0 else float("inf")
    return (
        {
            "n_bins": int(len(lx)),
            "peak": round(pk, 4),
            "peak_err": round(pk_err, 4),
            "amp": round(float(popt[0]), 4),
            "sigma_log_dex": round(float(abs(popt[2])), 3),
            "c0_baseline": round(float(popt[3]), 4),
            "chi2_fit": round(chi2_fit, 2),
            "dof_fit": int(len(lx) - 4),
            "chi2_null_zero": round(chi2_zero, 2),
            "delta_chi2_vs_zero": round(dchi2_zero, 2),
            "p_vs_zero_4dof": p_zero,
            "sigma_vs_zero_4dof": round(sig_zero, 2),
            "flat_weighted_mean": round(flat_mu, 4),
            "chi2_flat": round(chi2_flat, 2),
            "delta_chi2_vs_flat": round(dchi2_flat, 2),
            "p_vs_flat_3dof": p_flat,
            "sigma_vs_flat_3dof": round(sig_flat, 2),
        },
        popt,
    )


def compute_ftrap_metrics(df_in: pd.DataFrame) -> dict:
    pro = df_in[df_in["prograde"] == 1]
    ret = df_in[df_in["prograde"] == 0]
    fp65 = float((pro["pole_lat"] < 65.0).mean())
    fr65 = float((ret["pole_lat"] < 65.0).mean())
    ft_o = (fp65 - fr65) / (1.0 - fr65)
    fbp = float(
        ((pro["pole_lat"] >= 15.0) & (pro["pole_lat"] <= 65.0) & (pro["X"] >= 0.15) & (pro["X"] <= 0.70)).mean()
    )
    fbr = float(
        ((ret["pole_lat"] >= 15.0) & (ret["pole_lat"] <= 65.0) & (ret["X"] >= 0.15) & (ret["X"] <= 0.70)).mean()
    )
    ft_b = (fbp - fbr) / (1.0 - fbr)
    return {
        "N_total": int(len(df_in)),
        "N_prograde": int(len(pro)),
        "N_retrograde": int(len(ret)),
        "f_prograde": round(float(len(pro) / len(df_in)), 4),
        "med_abs_beta_pro_deg": round(float(pro["pole_lat"].median()), 2),
        "med_abs_beta_ret_deg": round(float(ret["pole_lat"].median()), 2),
        "delta_med_beta_deg": round(float(pro["pole_lat"].median() - ret["pole_lat"].median()), 2),
        "frac_gt75_pro": round(float((pro["pole_lat"] >= 75.0).mean()), 4),
        "frac_gt75_ret": round(float((ret["pole_lat"] >= 75.0).mean()), 4),
        "mann_whitney_p": float(stats.mannwhitneyu(pro["pole_lat"], ret["pole_lat"])[1]),
        "f_trap_obliquity": round(float(ft_o), 4),
        "f_trap_resonance_box": round(float(ft_b), 4),
        "n_trapped_est_box": int(round(ft_b * len(pro))),
        "n_trapped_est_obliq": int(round(ft_o * len(pro))),
    }


def radial_slope_pair(df_in: pd.DataFrame) -> dict:
    p = df_in[df_in["prograde"] == 1]
    r = df_in[df_in["prograde"] == 0]
    sl_p, _, _, _, se_p = stats.linregress(p["a_osc"], p["pole_lat"])
    sl_r, _, _, _, se_r = stats.linregress(r["a_osc"], r["pole_lat"])
    rho_p, pp_p = stats.spearmanr(p["a_osc"], p["pole_lat"])
    rho_r, pp_r = stats.spearmanr(r["a_osc"], r["pole_lat"])
    z_diff = float((sl_p - sl_r) / np.hypot(se_p, se_r))
    return {
        "N_pro": int(len(p)),
        "N_ret": int(len(r)),
        "pro_slope_deg_AU": round(float(sl_p), 2),
        "pro_se": round(float(se_p), 2),
        "pro_spearman_rho": round(float(rho_p), 4),
        "pro_spearman_p": float(pp_p),
        "ret_slope_deg_AU": round(float(sl_r), 2),
        "ret_se": round(float(se_r), 2),
        "ret_spearman_rho": round(float(rho_r), 4),
        "ret_spearman_p": float(pp_r),
        "chiral_slope_diff_deg_AU": round(float(sl_p - sl_r), 2),
        "chiral_slope_diff_z": round(z_diff, 2),
    }


def main() -> None:
    theory = compute_laplace_lagrange_s6(epoch_yr=2018.0)
    lam_c2_deg = theory["lambda_C2_deg"]
    lam_c2 = np.deg2rad(lam_c2_deg)

    g4 = add_derived_columns(pd.read_csv(DATA_DIR / "gaia_dr4_mainbelt_spins.csv.gz"))
    f8 = add_derived_columns(pd.read_csv(DATA_DIR / "gaia_dr4_flags8_replication.csv.gz"))
    ext = pd.read_csv(DATA_DIR / "external_spin_crossval.csv.gz")
    comb = pd.concat([g4, f8], ignore_index=True)

    pro = g4[g4["prograde"] == 1]
    ret = g4[g4["prograde"] == 0]
    bg_box = g4[g4["is_bg_box"]]
    bg_k50 = g4[g4["is_bg_knn50"]]
    bg_k25 = g4[g4["is_bg_knn25"]]
    bg_k10 = g4[g4["is_bg_knn10"]]

    # 1. Sample stats (flags=0, flags=8, combined) & background obliquity splits
    f0_stats = compute_ftrap_metrics(g4)
    f8_stats = compute_ftrap_metrics(f8)
    comb_stats = compute_ftrap_metrics(comb)

    bg_box_p, bg_box_r = bg_box[bg_box["prograde"] == 1], bg_box[bg_box["prograde"] == 0]
    bg_k50_p, bg_k50_r = bg_k50[bg_k50["prograde"] == 1], bg_k50[bg_k50["prograde"] == 0]
    bg_k25_p, bg_k25_r = bg_k25[bg_k25["prograde"] == 1], bg_k25[bg_k25["prograde"] == 0]

    # fPro(P) period wave across combined flags=0+8 (N=44,911)
    p_bins = [(3, 5), (5, 7), (7, 10), (10, 16), (16, 25), (25, 50), (50, 100), (100, 10000)]
    fpro_wave = []
    for p0, p1 in p_bins:
        sub = comb[(comb["abs_P"] >= p0) & (comb["abs_P"] < p1)]
        n = int(len(sub))
        fp = float(sub["prograde"].mean())
        se = float(np.sqrt(fp * (1.0 - fp) / n))
        fpro_wave.append(
            {
                "P_lo": p0,
                "P_hi": p1,
                "N": n,
                "f_pro": round(fp, 4),
                "se_f_pro": round(se, 4),
            }
        )

    # 2. Radial law: unconditioned vs fixed-(P, H) controlled
    ph_all = g4[(g4["abs_P"] >= 6.0) & (g4["abs_P"] <= 12.0) & (g4["H"] >= 13.5) & (g4["H"] <= 15.0)]
    ph_bg = ph_all[ph_all["is_bg_box"]]
    ph_mo = ph_all[ph_all["a_osc"] >= 2.5]
    ph_wide = g4[(g4["abs_P"] >= 6.0) & (g4["abs_P"] <= 12.0) & (g4["H"] >= 13.0) & (g4["H"] <= 15.5)]

    # 3. Precession frequency |psi_dot| ratio & resonance spectra (Q vs X, all a vs a >= 2.5)
    in_s6_freq_p = float(((pro["psi_dot"] >= 24.0) & (pro["psi_dot"] < 32.0)).mean())
    in_s6_freq_r = float(((ret["psi_dot"] >= 24.0) & (ret["psi_dot"] < 32.0)).mean())
    hi_freq_p = float(((pro["psi_dot"] >= 100.0) & (pro["psi_dot"] < 300.0)).mean())
    hi_freq_r = float(((ret["psi_dot"] >= 100.0) & (ret["psi_dot"] < 300.0)).mean())

    g4_mo = g4[g4["a_osc"] >= 2.5].copy()
    spec_x_all = build_spectrum(g4, "X", 0.08, 2.50, 21, lam_c2)
    spec_q_all = build_spectrum(g4, "Q", 0.08, 3.50, 21, lam_c2)
    spec_x_mo = build_spectrum(g4_mo, "X", 0.08, 2.50, 21, lam_c2)
    spec_q_mo = build_spectrum(g4_mo, "Q", 0.08, 3.50, 21, lam_c2)

    fit_q_mo, popt_q_mo = fit_resonance_line(spec_q_mo, "dC2", "se_dC2", p0_peak=0.43)
    fit_q_mo_h1, _ = fit_resonance_line(spec_q_mo, "dC1", "se_dC1", p0_peak=0.40)
    fit_x_mo, _ = fit_resonance_line(spec_x_mo, "dC2", "se_dC2", p0_peak=0.36)
    fit_q_all, _ = fit_resonance_line(spec_q_all, "dC2", "se_dC2", p0_peak=0.44)
    fit_x_all, popt_x_all = fit_resonance_line(spec_x_all, "dC2", "se_dC2", p0_peak=0.36)
    fit_x_all_h1, _ = fit_resonance_line(spec_x_all, "dC1", "se_dC1", p0_peak=0.30)

    # 3b. Direct sin|beta| ablation across matched 20-log-bin grid [0.08, 3.50]
    ablation = {}
    for label, vals in [
        ("Q_sinb0_no_sin_beta", g4["Q"]),
        ("Q_sinb0.5", g4["Q"] * (g4["sin_beta"] ** 0.5)),
        ("X_sinb1", g4["X"]),
        ("no_P_a_inv3_sinb", (g4["a_osc"] ** (-3.0)) * ((1.0 - g4["e_osc"] ** 2) ** (-1.5)) * g4["sin_beta"]),
        ("no_a_P_sinb", g4["abs_P"] * g4["sin_beta"]),
    ]:
        tmp = g4[["prograde", "pole_long"]].copy()
        tmp["V"] = vals
        lo_v, hi_v = float(vals.quantile(0.01)), float(vals.quantile(0.99))
        sp_df = build_spectrum(tmp, "V", max(lo_v, 1e-4), hi_v, 20, lam_c2, min_n=30)
        y, se = sp_df["dC2"].values, sp_df["se_dC2"].values
        w = 1.0 / (se**2)
        mu = float(np.sum(w * y) / np.sum(w))
        ablation[label] = {
            "n_bins": int(len(y)),
            "chi2_vs_zero": round(float(np.sum((y / se) ** 2)), 2),
            "chi2_vs_flat": round(float(np.sum(((y - mu) / se) ** 2)), 2),
        }

    # 3c. 2D latitude-slice test of Q vs X = Q * sin|beta|
    lat_slices = []
    x_fit_peak_ref = float(fit_x_all["peak"])
    for b0, b1 in [(15, 30), (30, 45), (45, 60), (60, 75), (75, 90)]:
        sb = g4[(g4["pole_lat"] >= b0) & (g4["pole_lat"] < b1)]
        q_edges = 10.0 ** np.linspace(np.log10(0.15), np.log10(1.15), 9)
        qs, dcs, ses = [], [], []
        sbp, sbr = sb[sb["prograde"] == 1], sb[sb["prograde"] == 0]
        for k in range(len(q_edges) - 1):
            gp = sbp[(sbp["Q"] >= q_edges[k]) & (sbp["Q"] < q_edges[k + 1])]
            gr = sbr[(sbr["Q"] >= q_edges[k]) & (sbr["Q"] < q_edges[k + 1])]
            if len(gp) >= 20 and len(gr) >= 20:
                c2p = np.cos(2.0 * (np.deg2rad(gp["pole_long"]) - lam_c2))
                c2r = np.cos(2.0 * (np.deg2rad(gr["pole_long"]) - lam_c2))
                dc = float(c2p.mean() - c2r.mean())
                se = float(np.sqrt(c2p.var(ddof=1) / len(gp) + c2r.var(ddof=1) / len(gr)))
                qs.append(float(np.sqrt(q_edges[k] * q_edges[k + 1])))
                dcs.append(dc)
                ses.append(se)
        med_sinb = float(np.sin(np.deg2rad(sb["pole_lat"].median())))
        pos_w = np.array([max(dc, 0.0) / (se**2) for dc, se in zip(dcs, ses)])
        q_cent = float(np.sum(np.array(qs) * pos_w) / np.sum(pos_w)) if pos_w.sum() > 0 else np.nan
        q_pred_x = float(x_fit_peak_ref / med_sinb)
        at_pred = sb[(sb["Q"] >= q_pred_x / 1.35) & (sb["Q"] <= q_pred_x * 1.35)]
        at_fixed_q = sb[(sb["Q"] >= 0.47 / 1.35) & (sb["Q"] <= 0.47 * 1.35)]
        st_pred = chiral_bundle(at_pred, lam_c2_deg, n_boot=200)["H2"]
        st_fixed = chiral_bundle(at_fixed_q, lam_c2_deg, n_boot=200)["H2"]
        lat_slices.append(
            {
                "beta_lo": b0,
                "beta_hi": b1,
                "Q_cent_pos_weighted": round(q_cent, 3),
                "implied_X_cent": round(float(q_cent * med_sinb), 3),
                "Q_predicted_if_X_const": round(q_pred_x, 3),
                "dC2_at_predicted_Q": st_pred["proj"],
                "z_at_predicted_Q": st_pred["z_proj"],
                "dC2_near_fixed_Q047": st_fixed["proj"],
                "z_near_fixed_Q047": st_fixed["z_proj"],
            }
        )

    # 3d. DR4 triaxial shape ca_ratio - |beta| degeneracy audit
    trapped_cand = g4_mo[
        (g4_mo["prograde"] == 1)
        & (g4_mo["X"] >= 0.20)
        & (g4_mo["X"] <= 0.55)
        & (g4_mo["pole_lat"] >= 20.0)
        & (g4_mo["pole_lat"] <= 65.0)
        & (((g4_mo["pole_long"] >= 10) & (g4_mo["pole_long"] <= 70)) | ((g4_mo["pole_long"] >= 190) & (g4_mo["pole_long"] <= 250)))
    ]
    dr4_shape_audit = {
        "corr_logHd_pole_lat_pro": round(float(np.corrcoef(np.log10(pro["H_d"].clip(1e-3)), pro["pole_lat"])[0, 1]), 3),
        "corr_logHd_pole_lat_ret": round(float(np.corrcoef(np.log10(ret["H_d"].clip(1e-3)), ret["pole_lat"])[0, 1]), 3),
        "med_ca_ratio_lt25": round(float(g4[g4["pole_lat"] < 25]["ca_ratio"].median()), 3),
        "med_ca_ratio_ge80": round(float(g4[g4["pole_lat"] >= 80]["ca_ratio"].median()), 3),
        "med_Hd_lt25": round(float(g4[g4["pole_lat"] < 25]["H_d"].median()), 3),
        "med_Hd_ge80": round(float(g4[g4["pole_lat"] >= 80]["H_d"].median()), 3),
        "frac_ca_le_030": round(float((g4["ca_ratio"] <= 0.30).mean()), 4),
        "corr_logHd_logX_trapped_mo": round(
            float(np.corrcoef(np.log10(trapped_cand["H_d"].clip(1e-3)), np.log10(trapped_cand["X"]))[0, 1]), 3
        ),
        "direct_med_Hd_all": round(float(g4["H_d"].median()), 3),
        "direct_med_Hd_midlat": round(float(g4[(g4["pole_lat"] >= 20) & (g4["pole_lat"] <= 65)]["H_d"].median()), 3),
    }

    # 4. Chiral phase-locking measurements across slices & zones
    s6_all_b = g4[(g4["X"] >= 0.20) & (g4["X"] <= 0.55)]
    s6_mid_b = s6_all_b[(s6_all_b["pole_lat"] >= 20.0) & (s6_all_b["pole_lat"] <= 65.0)]
    s6_all_b_mo = s6_all_b[s6_all_b["a_osc"] >= 2.5]
    s6_mid_b_mo = s6_mid_b[s6_mid_b["a_osc"] >= 2.5]
    s6_mid_b_in = s6_mid_b[s6_mid_b["a_osc"] < 2.5]
    q_mo_all_b = g4_mo[(g4_mo["Q"] >= 0.30) & (g4_mo["Q"] <= 0.75)]
    q_mo_mid_b = q_mo_all_b[(q_mo_all_b["pole_lat"] >= 20.0) & (q_mo_all_b["pole_lat"] <= 65.0)]

    s6_bgbox = s6_mid_b[s6_mid_b["is_bg_box"]]
    s6_bgbox_mo = s6_mid_b_mo[s6_mid_b_mo["is_bg_box"]]
    s6_bgk50 = s6_mid_b[s6_mid_b["is_bg_knn50"]]
    s6_bgk25 = s6_mid_b[s6_mid_b["is_bg_knn25"]]
    s6_bg_strict25 = s6_mid_b[s6_mid_b["is_bg_box"] & s6_mid_b["is_bg_knn25"]]
    s6_bg_strict10_i15 = s6_mid_b[s6_mid_b["is_bg_box"] & s6_mid_b["is_bg_knn10"] & (s6_mid_b["i_ecl"] < 15.0)]
    s6_i10_15 = s6_mid_b[(s6_mid_b["i_ecl"] >= 10.0) & (s6_mid_b["i_ecl"] < 15.0)]
    s6_i10_15_mo = s6_mid_b_mo[(s6_mid_b_mo["i_ecl"] >= 10.0) & (s6_mid_b_mo["i_ecl"] < 15.0)]
    out_s6 = g4[g4["X"] > 0.75]
    out_s6_mo = g4_mo[g4_mo["X"] > 0.75]

    chiral_summary = {}
    for key, sub in [
        ("DR4_s6_all_beta", s6_all_b),
        ("DR4_s6_mid_beta", s6_mid_b),
        ("DR4_s6_all_beta_mid_outer", s6_all_b_mo),
        ("DR4_s6_mid_beta_mid_outer", s6_mid_b_mo),
        ("DR4_s6_mid_beta_inner_lt2.5", s6_mid_b_in),
        ("DR4_Q_0.30_0.75_all_beta_mid_outer", q_mo_all_b),
        ("DR4_Q_0.30_0.75_mid_beta_mid_outer", q_mo_mid_b),
        ("DR4_s6_bg_box", s6_bgbox),
        ("DR4_s6_bg_box_mid_outer", s6_bgbox_mo),
        ("DR4_s6_bg_knn50", s6_bgk50),
        ("DR4_s6_bg_knn25", s6_bgk25),
        ("DR4_s6_bg_box_and_knn25", s6_bg_strict25),
        ("DR4_s6_bg_box_and_knn10_ilt15", s6_bg_strict10_i15),
        ("DR4_s6_i10_15", s6_i10_15),
        ("DR4_s6_i10_15_mid_outer", s6_i10_15_mo),
        ("DR4_out_s6", out_s6),
        ("DR4_out_s6_mid_outer", out_s6_mo),
    ]:
        chiral_summary[key] = chiral_bundle(sub, lam_c2_deg, n_boot=1000)

    # Belt-zone breakdown (Inner < 2.5, Middle 2.5-2.82, Koronis 2.82-2.96, Outer > 2.96)
    zone_defs = [
        ("Inner_lt_2.50", 2.00, 2.50),
        ("Middle_2.50_2.82", 2.50, 2.82),
        ("Koronis_2.82_2.96", 2.82, 2.96),
        ("Outer_gt_2.96", 2.96, 3.51),
    ]
    belt_zone_chiral = {}
    for zname, a0, a1 in zone_defs:
        zsub = s6_mid_b[(s6_mid_b["a_osc"] >= a0) & (s6_mid_b["a_osc"] < a1)]
        zbg = zsub[zsub["is_bg_box"]]
        belt_zone_chiral[zname] = {
            "all": chiral_bundle(zsub, lam_c2_deg, n_boot=500),
            "bg_box": chiral_bundle(zbg, lam_c2_deg, n_boot=500),
        }

    # DPAC 4-family leakage check in kNN
    dpac_fams = g4[g4["fam"] != -1]
    dpac_leakage = {
        "N_dpac_tagged": int(len(dpac_fams)),
        "frac_of_g4": round(float(len(dpac_fams) / len(g4)), 4),
        "families_present": sorted(int(x) for x in dpac_fams["fam"].unique()),
        "leakage_in_BG_knn50": round(float(dpac_fams["is_bg_knn50"].mean()), 4),
        "leakage_in_BG_knn25": round(float(dpac_fams["is_bg_knn25"].mean()), 4),
        "by_family": {
            str(int(fid)): {
                "N": int(len(grp)),
                "frac_in_knn50": round(float(grp["is_bg_knn50"].mean()), 4),
                "frac_in_knn25": round(float(grp["is_bg_knn25"].mean()), 4),
            }
            for fid, grp in dpac_fams.groupby("fam")
        },
    }

    # 5. Controlled Keplerian P_res ~ a^3 check (showing C2_lon vs OFF_lon vs ALL_lon vs Ret controls)
    zone_stats = {}
    for zkey, a0, a1 in [
        ("Inner_2.1_2.5", 2.1, 2.5),
        ("Middle_2.5_2.82", 2.5, 2.82),
        ("Outer_2.96_3.3", 2.96, 3.3),
    ]:
        zp = pro[(pro["a_osc"] >= a0) & (pro["a_osc"] < a1) & (pro["pole_lat"] >= 25.0) & (pro["pole_lat"] <= 65.0)]
        zr = ret[(ret["a_osc"] >= a0) & (ret["a_osc"] < a1) & (ret["pole_lat"] >= 25.0) & (ret["pole_lat"] <= 65.0)]
        in_c2_p = ((zp["pole_long"] >= 10) & (zp["pole_long"] <= 70)) | ((zp["pole_long"] >= 190) & (zp["pole_long"] <= 250))
        off_lon_p = ((zp["pole_long"] >= 100) & (zp["pole_long"] <= 160)) | ((zp["pole_long"] >= 280) & (zp["pole_long"] <= 340))
        in_c2_r = ((zr["pole_long"] >= 10) & (zr["pole_long"] <= 70)) | ((zr["pole_long"] >= 190) & (zr["pole_long"] <= 250))
        zone_stats[zkey] = {
            "N_c2_pro": int(in_c2_p.sum()),
            "med_P_c2_pro_hr": round(float(zp.loc[in_c2_p, "abs_P"].median()), 2),
            "med_X_c2_pro": round(float(zp.loc[in_c2_p, "X"].median()), 3),
            "N_off_lon_pro": int(off_lon_p.sum()),
            "med_P_off_lon_pro_hr": round(float(zp.loc[off_lon_p, "abs_P"].median()), 2),
            "N_all_lon_pro": int(len(zp)),
            "med_P_all_lon_pro_hr": round(float(zp["abs_P"].median()), 2),
            "N_c2_ret": int(in_c2_r.sum()),
            "med_P_c2_ret_hr": round(float(zr.loc[in_c2_r, "abs_P"].median()), 2),
        }

    # 6. Inclination 3D mirror-breaking & own-node audit on Middle+Outer belt (a >= 2.5 AU)
    inc_bins = [(0, 3), (3, 6), (6, 10), (10, 15), (15, 30)]

    def build_inc_table(use_true_eps: bool = False) -> list[dict]:
        rows = []
        base = s6_all_b_mo if not use_true_eps else g4_mo[(g4_mo["X_true"] >= 0.20) & (g4_mo["X_true"] <= 0.55)]
        lat_ok = (base["pole_lat"] >= 20.0) & (base["pole_lat"] <= 65.0) if not use_true_eps else (base["eps_deg"] >= 25.0) & (base["eps_deg"] <= 70.0)
        sub_base = base[lat_ok]
        for i0, i1 in inc_bins:
            sl = sub_base[(sub_base["i_ecl"] >= i0) & (sub_base["i_ecl"] < i1)]
            sp = sl[sl["prograde"] == 1]
            sr = sl[sl["prograde"] == 0]
            r1p = rayleigh_stats(sp["pole_long"].values, 1)
            r2p = rayleigh_stats(sp["pole_long"].values, 2)
            r2r = rayleigh_stats(sr["pole_long"].values, 2)
            r2_node = rayleigh_stats(sp["dlam_om"].values, 2)
            ch = chiral_bundle(sl, lam_c2_deg, n_boot=500)
            rows.append(
                {
                    "i_lo": i0,
                    "i_hi": i1,
                    "i_mid": 0.5 * (i0 + i1),
                    "N_pro": int(len(sp)),
                    "N_ret": int(len(sr)),
                    "Pro_H1_R": round(r1p["R"], 4),
                    "Pro_H1_Z": round(r1p["Z"], 2),
                    "Pro_H1_phi": round(r1p["phi_deg"], 2),
                    "Pro_H2_R": round(r2p["R"], 4),
                    "Pro_H2_Z": round(r2p["Z"], 2),
                    "Pro_H2_phi": round(r2p["phi_deg"], 2),
                    "Ret_H2_R": round(r2r["R"], 4),
                    "Ret_H2_Z": round(r2r["Z"], 2),
                    "Node_H2_R": round(r2_node["R"], 4),
                    "Node_H2_Z": round(r2_node["Z"], 2),
                    "dC1": ch["H1"]["proj"],
                    "se_dC1": ch["H1"]["se_proj"],
                    "z_dC1": ch["H1"]["z_proj"],
                    "dC2": ch["H2"]["proj"],
                    "se_dC2": ch["H2"]["se_proj"],
                    "z_dC2": ch["H2"]["z_proj"],
                }
            )
        return rows

    inc_ecl_mo_df = pd.DataFrame(build_inc_table(use_true_eps=False))
    inc_3d_mo_df = pd.DataFrame(build_inc_table(use_true_eps=True))

    # 7. Magnitude H window stratified by zone (a >= 2.5 vs inner a < 2.5 vs all a)
    def build_h_table(base_df: pd.DataFrame, bins: list[tuple[float, float]]) -> list[dict]:
        rows = []
        for h0, h1 in bins:
            sub = base_df[(base_df["H"] >= h0) & (base_df["H"] < h1)]
            sp = sub[sub["prograde"] == 1]
            sr = sub[sub["prograde"] == 0]
            ch2 = chiral_vector_stats(sp["pole_long"].values, sr["pole_long"].values, lam_c2_deg, harm=2, n_boot=300, seed=77)
            r2p = rayleigh_stats(sp["pole_long"].values, 2)
            r2r = rayleigh_stats(sr["pole_long"].values, 2)
            rows.append(
                {
                    "H_lo": h0,
                    "H_hi": h1,
                    "H_mid": round(float(sub["H"].median()), 3) if len(sub) > 0 else 0.5 * (h0 + h1),
                    "N_pro": int(len(sp)),
                    "N_ret": int(len(sr)),
                    "dC2": ch2["proj"],
                    "se_dC2": ch2["se_proj"],
                    "z_dC2": ch2["z_proj"],
                    "Pro_H2_R": round(r2p["R"], 4),
                    "Pro_H2_Z": round(r2p["Z"], 2),
                    "Ret_H2_R": round(r2r["R"], 4),
                    "Ret_H2_Z": round(r2r["Z"], 2),
                }
            )
        return rows

    h_bins_6 = [(6.0, 11.5), (11.5, 12.5), (12.5, 13.5), (13.5, 14.5), (14.5, 15.5), (15.5, 17.5)]
    h_bins_in = [(6.0, 14.5), (14.5, 15.5), (15.5, 18.0)]
    h_mo_df = pd.DataFrame(build_h_table(s6_mid_b_mo, h_bins_6))
    h_in_df = pd.DataFrame(build_h_table(s6_mid_b_in, h_bins_in))
    h_all_df = pd.DataFrame(build_h_table(s6_mid_b, h_bins_6))

    # 8. Forensic DR4 systematics & taxonomy audit
    d23 = ext[ext["catalog"] == "DR3_convex_D23"].copy()
    d23["pro"] = (d23["beta1"] > 0).astype(int)
    d23["abs_b"] = d23["beta1"].abs()
    d23["Q"] = d23["P"] * (d23["a_osc"] ** -3) * ((1 - d23["e_osc"] ** 2) ** -1.5)
    d23["X"] = d23["Q"] * np.sin(np.deg2rad(d23["abs_b"]))
    d23["is_unique"] = d23["lambda2"].isna()
    d23["lam1_north"] = np.where(d23["pro"] == 1, d23["lambda1"], (d23["lambda1"] + 180.0) % 360.0)

    # Matched DR4 vs D23 overlap in s6_mid_b (vs unmatched DR4)
    d23_ids = set(d23["number_mp"].astype(int))
    s6_mid_matched = s6_mid_b[s6_mid_b["number_mp"].isin(d23_ids)]
    s6_mid_unmatched = s6_mid_b[~s6_mid_b["number_mp"].isin(d23_ids)]

    # Global DR4 Ret bias & inner-belt faint low-|beta| Ret anomaly
    in_lowb_faint_ret = g4[
        (g4["prograde"] == 0)
        & (g4["a_osc"] < 2.5)
        & (g4["pole_lat"] >= 20.0)
        & (g4["pole_lat"] < 45.0)
        & (g4["H"] >= 15.5)
        & (g4["X"] >= 0.20)
        & (g4["X"] <= 0.55)
    ]
    in_lowb_faint_p6_8_ret = g4[
        (g4["prograde"] == 0)
        & (g4["a_osc"] < 2.5)
        & (g4["pole_lat"] >= 20.0)
        & (g4["pole_lat"] < 45.0)
        & (g4["H"] >= 15.5)
        & (g4["abs_P"] >= 6.0)
        & (g4["abs_P"] < 8.0)
    ]
    in_lowb_faint_p6_8_pro = g4[
        (g4["prograde"] == 1)
        & (g4["a_osc"] < 2.5)
        & (g4["pole_lat"] >= 20.0)
        & (g4["pole_lat"] < 45.0)
        & (g4["H"] >= 15.5)
        & (g4["abs_P"] >= 6.0)
        & (g4["abs_P"] < 8.0)
    ]
    p30_ret = g4[(g4["prograde"] == 0) & (g4["abs_P"] > 30.0)]

    m23 = pd.merge(g4, d23, on="number_mp", how="inner", suffixes=("", "_ext"))
    pm23 = m23[(m23["abs_P"] - m23["P"]).abs() / m23["P"] < 0.01].copy()
    d1 = np.abs(((pm23["pole_long"] - pm23["lambda1"] + 90) % 180) - 90)
    d2 = np.abs(((pm23["pole_long"] - pm23["lambda2"] + 90) % 180) - 90)
    dmin23 = np.minimum(d1, np.where(np.isfinite(d2), d2, d1))

    flip_by_lat = []
    for b0, b1 in [(0, 20), (20, 35), (35, 50), (50, 65), (65, 75), (75, 90)]:
        sub_pm = pm23[(pm23["pole_lat"] >= b0) & (pm23["pole_lat"] < b1)]
        flip_by_lat.append(
            {
                "beta_lo": b0,
                "beta_hi": b1,
                "N_pmatched": int(len(sub_pm)),
                "flip_rate": round(float((sub_pm["prograde"] != sub_pm["pro"]).mean()), 4),
            }
        )

    dr4_systematics = {
        "global_ret_all_H1": rayleigh_stats(ret["pole_long"].values, 1),
        "global_ret_all_H2": rayleigh_stats(ret["pole_long"].values, 2),
        "slow_Pgt30_ret_H2": rayleigh_stats(p30_ret["pole_long"].values, 2),
        "s6_mid_matched_D23": chiral_bundle(s6_mid_matched, lam_c2_deg, n_boot=500),
        "s6_mid_unmatched_D23": chiral_bundle(s6_mid_unmatched, lam_c2_deg, n_boot=500),
        "inner_lt2.5_faint_Hge15.5_b20_45_s6_Ret_H2": rayleigh_stats(in_lowb_faint_ret["pole_long"].values, 2),
        "inner_lt2.5_faint_Hge15.5_b20_45_P6_8_Ret_H2": rayleigh_stats(in_lowb_faint_p6_8_ret["pole_long"].values, 2),
        "inner_lt2.5_faint_Hge15.5_b20_45_P6_8_Pro_H2": rayleigh_stats(in_lowb_faint_p6_8_pro["pole_long"].values, 2),
        "spin_sense_flip_rate_vs_D23_by_lat": flip_by_lat,
    }

    # Taxonomy audit (raw DPAC integer codes, reporting all a vs a >= 2.5 honestly)
    tax_rows = []
    for tx_val, grp in s6_mid_b.groupby("tax"):
        if len(grp) < 100:
            continue
        grp_mo = grp[grp["a_osc"] >= 2.5]
        b_all = chiral_bundle(grp, lam_c2_deg, n_boot=200)["H2"]
        b_mo = chiral_bundle(grp_mo, lam_c2_deg, n_boot=200)["H2"]
        tax_rows.append(
            {
                "tax_code": int(tx_val),
                "med_a_AU": round(float(grp["a_osc"].median()), 2),
                "all_N_pro": b_all["N_pro"],
                "all_N_ret": b_all["N_ret"],
                "all_dC2": b_all["proj"],
                "all_z_dC2": b_all["z_proj"],
                "mo_N_pro": b_mo["N_pro"],
                "mo_N_ret": b_mo["N_ret"],
                "mo_dC2": b_mo["proj"],
                "mo_z_dC2": b_mo["z_proj"],
            }
        )
    tax_rows.sort(key=lambda r: -(r["all_N_pro"] + r["all_N_ret"]))

    # 9. External & internal replications
    f8_s6 = f8[(f8["X"] >= 0.20) & (f8["X"] <= 0.55)]
    f8_s6_mo = f8_s6[f8_s6["a_osc"] >= 2.5]
    f8_s6_in = f8_s6[f8_s6["a_osc"] < 2.5]
    f8_out = f8[f8["X"] > 0.75]

    _, p_mw_d23 = stats.mannwhitneyu(d23[d23["pro"] == 1]["abs_b"], d23[d23["pro"] == 0]["abs_b"])
    d23_s6 = d23[(d23["X"] >= 0.20) & (d23["X"] <= 0.55)]
    d23_s6_mid = d23_s6[(d23_s6["abs_b"] >= 20.0) & (d23_s6["abs_b"] <= 65.0)]
    d23_s6_mid_mo = d23_s6_mid[d23_s6_mid["a_osc"] >= 2.5]
    d23_s6_mid_in = d23_s6_mid[d23_s6_mid["a_osc"] < 2.5]
    d23_out = d23[d23["X"] > 0.75]

    d23_u = d23[d23["is_unique"]]
    d23_u_s6 = d23_s6[d23_s6["is_unique"]]
    d23_u_s6_mid = d23_s6_mid[d23_s6_mid["is_unique"]]
    d23_u_s6_mid_mo = d23_s6_mid_mo[d23_s6_mid_mo["is_unique"]]
    d23_u_out = d23_out[d23_out["is_unique"]]
    d23_ambig = d23[~d23["is_unique"]]

    # Non-Gaia D18 + D20
    ng = ext[ext["catalog"].isin(["NonGaia_LowellWISE_D18", "NonGaia_ATLAS_D20"])].drop_duplicates("number_mp").copy()
    ng["pro"] = (ng["beta1"] > 0).astype(int)
    ng["abs_b"] = ng["beta1"].abs()
    ng["Q"] = ng["P"] * (ng["a_osc"] ** -3) * ((1 - ng["e_osc"] ** 2) ** -1.5)
    ng["X"] = ng["Q"] * np.sin(np.deg2rad(ng["abs_b"]))
    ng["is_unique"] = ng["lambda2"].isna()
    ng["lam1_north"] = np.where(ng["pro"] == 1, ng["lambda1"], (ng["lambda1"] + 180.0) % 360.0)
    ng_ambig = ng[~ng["is_unique"]]
    _, p_mw_ng = stats.mannwhitneyu(ng[ng["pro"] == 1]["abs_b"], ng[ng["pro"] == 0]["abs_b"])
    ng_s6 = ng[(ng["X"] >= 0.20) & (ng["X"] <= 0.55)]
    ng_s6_mid = ng_s6[(ng_s6["abs_b"] >= 20.0) & (ng_s6["abs_b"] <= 65.0)]
    ng_s6_mid_h12 = ng_s6_mid[ng_s6_mid["H"] >= 12.0]
    ng_out = ng[ng["X"] > 0.75]

    m_at = pd.merge(g4, ext[ext["catalog"] == "NonGaia_ATLAS_D20"], on="number_mp", how="inner", suffixes=("", "_ext"))
    m_at["pro_ext"] = (m_at["beta1"] > 0).astype(int)
    pm_at = m_at[(m_at["abs_P"] - m_at["P"]).abs() / m_at["P"] < 0.01]

    # Binned DR3 convex both-pole H2 spectrum vs Q for a >= 2.5 AU (Panel b overlay)
    d23_mo = d23[d23["a_osc"] >= 2.5].copy()
    d23_edges = np.array([0.08, 0.16, 0.24, 0.34, 0.45, 0.58, 0.78, 1.15, 2.20, 3.50])
    d23_spec = []
    for i in range(len(d23_edges) - 1):
        sub_b = d23_mo[(d23_mo["Q"] >= d23_edges[i]) & (d23_mo["Q"] < d23_edges[i + 1])]
        if (sub_b["pro"] == 1).sum() >= 25 and (sub_b["pro"] == 0).sum() >= 25:
            st = chiral_both_pole_h2_stats(sub_b, lam_c2_deg, pro_col="pro", n_boot=100)
            d23_spec.append(
                {
                    "X_mid": float(np.sqrt(d23_edges[i] * d23_edges[i + 1])),
                    "dC2": st["proj"],
                    "se_dC2": st["se_proj"],
                    "N_pro": st["N_pro"],
                    "N_ret": st["N_ret"],
                }
            )
    d23_spec_df = pd.DataFrame(d23_spec)

    # Save complete summary JSON
    summary = {
        "sample_primary": f0_stats,
        "sample_flags8": f8_stats,
        "sample_combined_f0_f8": comb_stats,
        "f_prograde_period_wave_f0_f8": fpro_wave,
        "background_controls": {
            "BG_box_N": int(len(bg_box)),
            "BG_box_med_pro": round(float(bg_box_p["pole_lat"].median()), 2),
            "BG_box_med_ret": round(float(bg_box_r["pole_lat"].median()), 2),
            "BG_box_mw_p": float(stats.mannwhitneyu(bg_box_p["pole_lat"], bg_box_r["pole_lat"])[1]),
            "BG_knn50_N": int(len(bg_k50)),
            "BG_knn50_mw_p": float(stats.mannwhitneyu(bg_k50_p["pole_lat"], bg_k50_r["pole_lat"])[1]),
            "BG_knn25_N": int(len(bg_k25)),
            "BG_knn25_mw_p": float(stats.mannwhitneyu(bg_k25_p["pole_lat"], bg_k25_r["pole_lat"])[1]),
            "dpac_family_leakage": dpac_leakage,
        },
        "radial_keplerian_law": {
            "unconditioned_all": radial_slope_pair(g4),
            "unconditioned_bg_box": radial_slope_pair(bg_box),
            "fixed_P6_12h_H13.5_15.0_all": radial_slope_pair(ph_all),
            "fixed_P6_12h_H13.5_15.0_bg_box": radial_slope_pair(ph_bg),
            "fixed_P6_12h_H13.5_15.0_mid_outer": radial_slope_pair(ph_mo),
            "fixed_P6_12h_H13.0_15.5_all": radial_slope_pair(ph_wide),
        },
        "theory_laplace_lagrange_s6": theory,
        "precession_frequency_peak": {
            "Pro_over_Ret_24_32_as_yr": round(in_s6_freq_p / in_s6_freq_r, 3),
            "Pro_over_Ret_100_300_as_yr": round(hi_freq_p / hi_freq_r, 3),
        },
        "resonance_line_Q_vs_X": {
            "Q_mid_outer_a_ge_2.5_dC2": fit_q_mo,
            "Q_mid_outer_a_ge_2.5_dC1": fit_q_mo_h1,
            "X_mid_outer_a_ge_2.5_dC2": fit_x_mo,
            "Q_all_a_dC2": fit_q_all,
            "X_all_a_dC2": fit_x_all,
            "X_all_a_dC1": fit_x_all_h1,
            "sin_beta_ablation_20bin": ablation,
            "latitude_slice_2d_test": lat_slices,
            "dr4_ca_ratio_degeneracy": dr4_shape_audit,
        },
        "chiral_phase_locking": chiral_summary,
        "belt_zone_chiral": belt_zone_chiral,
        "zone_keplerian_P": zone_stats,
        "inclination_mirror_breaking_mid_outer_ecl": inc_ecl_mo_df.round(4).to_dict(orient="records"),
        "inclination_mirror_breaking_mid_outer_3d_eps": inc_3d_mo_df.round(4).to_dict(orient="records"),
        "yorp_size_window": {
            "middle_outer_a_ge_2.5": h_mo_df.round(4).to_dict(orient="records"),
            "inner_lt_2.5": h_in_df.round(4).to_dict(orient="records"),
            "all_a_unstratified": h_all_df.round(4).to_dict(orient="records"),
        },
        "dr4_systematics_audit": dr4_systematics,
        "taxonomy_audit_s6_mid": tax_rows,
        "independent_replications": {
            "DR4_flags8": {
                "N_total": f8_stats["N_total"],
                "f_prograde": f8_stats["f_prograde"],
                "med_pro_deg": f8_stats["med_abs_beta_pro_deg"],
                "med_ret_deg": f8_stats["med_abs_beta_ret_deg"],
                "mw_p": f8_stats["mann_whitney_p"],
                "s6_all_a_H2": chiral_vector_stats(
                    f8_s6[f8_s6["prograde"] == 1]["pole_long"].values,
                    f8_s6[f8_s6["prograde"] == 0]["pole_long"].values,
                    lam_c2_deg, harm=2, n_boot=500,
                ),
                "s6_a_ge_2.5_H2": chiral_vector_stats(
                    f8_s6_mo[f8_s6_mo["prograde"] == 1]["pole_long"].values,
                    f8_s6_mo[f8_s6_mo["prograde"] == 0]["pole_long"].values,
                    lam_c2_deg, harm=2, n_boot=500,
                ),
                "s6_a_lt_2.5_H2": chiral_vector_stats(
                    f8_s6_in[f8_s6_in["prograde"] == 1]["pole_long"].values,
                    f8_s6_in[f8_s6_in["prograde"] == 0]["pole_long"].values,
                    lam_c2_deg, harm=2, n_boot=500,
                ),
                "out_H2": chiral_vector_stats(
                    f8_out[f8_out["prograde"] == 1]["pole_long"].values,
                    f8_out[f8_out["prograde"] == 0]["pole_long"].values,
                    lam_c2_deg, harm=2, n_boot=500,
                ),
            },
            "DR3_convex_Durech2023": {
                "N_total": int(len(d23)),
                "N_unique": int(len(d23_u)),
                "N_ambig": int(len(d23_ambig)),
                "frac_ambig": round(float(len(d23_ambig) / len(d23)), 4),
                "frac_ambig_lam1_lt_lam2": round(float((d23_ambig["lambda1"] < d23_ambig["lambda2"]).mean()), 4),
                "N_matched_DR4": int(len(m23)),
                "period_agree_1pct": round(float(len(pm23) / len(m23)), 4),
                "spin_sense_agree_all": round(float((m23["prograde"] == m23["pro"]).mean()), 4),
                "spin_sense_agree_pmatched": round(float((pm23["prograde"] == pm23["pro"]).mean()), 4),
                "med_d_abs_beta_deg": round(float((pm23["pole_lat"] - pm23["abs_b"]).abs().median()), 2),
                "med_d_lam_mod180_deg": round(float(dmin23.median()), 2),
                "med_pro_deg": round(float(d23[d23["pro"] == 1]["abs_b"].median()), 2),
                "med_ret_deg": round(float(d23[d23["pro"] == 0]["abs_b"].median()), 2),
                "mw_p": float(p_mw_d23),
                "s6_unique_H1_north": chiral_vector_stats(
                    d23_u_s6[d23_u_s6["pro"] == 1]["lam1_north"].values,
                    d23_u_s6[d23_u_s6["pro"] == 0]["lam1_north"].values,
                    lam_c2_deg, harm=1, n_boot=500,
                ),
                "s6_unique_H2": chiral_vector_stats(
                    d23_u_s6[d23_u_s6["pro"] == 1]["lambda1"].values,
                    d23_u_s6[d23_u_s6["pro"] == 0]["lambda1"].values,
                    lam_c2_deg, harm=2, n_boot=500,
                ),
                "s6_mid_unique_H1_north": chiral_vector_stats(
                    d23_u_s6_mid[d23_u_s6_mid["pro"] == 1]["lam1_north"].values,
                    d23_u_s6_mid[d23_u_s6_mid["pro"] == 0]["lam1_north"].values,
                    lam_c2_deg, harm=1, n_boot=500,
                ),
                "s6_mid_unique_H2": chiral_vector_stats(
                    d23_u_s6_mid[d23_u_s6_mid["pro"] == 1]["lambda1"].values,
                    d23_u_s6_mid[d23_u_s6_mid["pro"] == 0]["lambda1"].values,
                    lam_c2_deg, harm=2, n_boot=500,
                ),
                "s6_mid_mo_unique_H1_north": chiral_vector_stats(
                    d23_u_s6_mid_mo[d23_u_s6_mid_mo["pro"] == 1]["lam1_north"].values,
                    d23_u_s6_mid_mo[d23_u_s6_mid_mo["pro"] == 0]["lam1_north"].values,
                    lam_c2_deg, harm=1, n_boot=500,
                ),
                "out_unique_H1_north": chiral_vector_stats(
                    d23_u_out[d23_u_out["pro"] == 1]["lam1_north"].values,
                    d23_u_out[d23_u_out["pro"] == 0]["lam1_north"].values,
                    lam_c2_deg, harm=1, n_boot=500,
                ),
                "out_unique_H2": chiral_vector_stats(
                    d23_u_out[d23_u_out["pro"] == 1]["lambda1"].values,
                    d23_u_out[d23_u_out["pro"] == 0]["lambda1"].values,
                    lam_c2_deg, harm=2, n_boot=500,
                ),
                "s6_all_bothpole_H2": chiral_both_pole_h2_stats(d23_s6, lam_c2_deg),
                "s6_mid_bothpole_H2": chiral_both_pole_h2_stats(d23_s6_mid, lam_c2_deg),
                "s6_mid_a_ge_2.5_bothpole_H2": chiral_both_pole_h2_stats(d23_s6_mid_mo, lam_c2_deg),
                "s6_mid_a_lt_2.5_bothpole_H2": chiral_both_pole_h2_stats(d23_s6_mid_in, lam_c2_deg),
                "out_bothpole_H2": chiral_both_pole_h2_stats(d23_out, lam_c2_deg),
            },
            "NonGaia_Ground_WISE_ATLAS": {
                "N_total": int(len(ng)),
                "frac_ambig": round(float(len(ng_ambig) / len(ng)), 4),
                "frac_ambig_lam1_lt_lam2": round(float((ng_ambig["lambda1"] < ng_ambig["lambda2"]).mean()), 4),
                "N_matched_ATLAS_DR4": int(len(m_at)),
                "ATLAS_period_agree_1pct": round(float(len(pm_at) / len(m_at)), 4),
                "ATLAS_spin_sense_agree_pmatched": round(float((pm_at["prograde"] == pm_at["pro_ext"]).mean()), 4),
                "med_pro_deg": round(float(ng[ng["pro"] == 1]["abs_b"].median()), 2),
                "med_ret_deg": round(float(ng[ng["pro"] == 0]["abs_b"].median()), 2),
                "mw_p": float(p_mw_ng),
                "s6_all_bothpole_H2": chiral_both_pole_h2_stats(ng_s6, lam_c2_deg),
                "s6_mid_bothpole_H2": chiral_both_pole_h2_stats(ng_s6_mid, lam_c2_deg),
                "s6_mid_Hge12_bothpole_H2": chiral_both_pole_h2_stats(ng_s6_mid_h12, lam_c2_deg),
                "D18_LowellWISE_s6_mid_Hge12_bothpole_H2": chiral_both_pole_h2_stats(
                    ng_s6_mid_h12[ng_s6_mid_h12["catalog"] == "NonGaia_LowellWISE_D18"], lam_c2_deg
                ),
                "D20_ATLAS_s6_mid_Hge12_bothpole_H2": chiral_both_pole_h2_stats(
                    ng_s6_mid_h12[ng_s6_mid_h12["catalog"] == "NonGaia_ATLAS_D20"], lam_c2_deg
                ),
                "unique_only_s6_mid_H1_north": chiral_vector_stats(
                    ng_s6_mid[ng_s6_mid["is_unique"] & (ng_s6_mid["pro"] == 1)]["lam1_north"].values,
                    ng_s6_mid[ng_s6_mid["is_unique"] & (ng_s6_mid["pro"] == 0)]["lam1_north"].values,
                    lam_c2_deg, harm=1, n_boot=300,
                ),
                "unique_only_s6_mid_H2": chiral_vector_stats(
                    ng_s6_mid[ng_s6_mid["is_unique"] & (ng_s6_mid["pro"] == 1)]["lambda1"].values,
                    ng_s6_mid[ng_s6_mid["is_unique"] & (ng_s6_mid["pro"] == 0)]["lambda1"].values,
                    lam_c2_deg, harm=2, n_boot=300,
                ),
                "out_bothpole_H2": chiral_both_pole_h2_stats(ng_out, lam_c2_deg),
            },
        },
    }

    with open(DATA_DIR / "summary_stats.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(summary, f, indent=2)
    print("Wrote data/summary_stats.json")

    # =========================================================================
    # GENERATE FOUR-PANEL PUBLICATION FIGURE (figures/rnaas_figure1.{pdf,png})
    # =========================================================================
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 9.3,
            "axes.labelsize": 9.8,
            "axes.titlesize": 10.2,
            "axes.titleweight": "bold",
            "xtick.labelsize": 8.6,
            "ytick.labelsize": 8.6,
            "legend.fontsize": 7.6,
            "axes.linewidth": 0.9,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
        }
    )

    COL_PRO = "#0072B2"
    COL_RET = "#D55E00"
    COL_TEAL = "#009E73"
    COL_GOLD = "#E69F00"
    COL_GRAY = "#555555"

    fig = plt.figure(figsize=(12.8, 9.8))
    gs = GridSpec(2, 2, figure=fig, hspace=0.40, wspace=0.25, left=0.065, right=0.975, top=0.925, bottom=0.065)

    # -------------------------------------------------------------------------
    # PANEL (a): Pole-latitude asymmetry & inset fixed-(P,H) radial scaling
    # -------------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    b_edges = np.linspace(0, 90, 19)
    h_pro, _ = np.histogram(pro["pole_lat"], bins=b_edges, density=True)
    h_ret, _ = np.histogram(ret["pole_lat"], bins=b_edges, density=True)
    x_step = b_edges
    y_pro = np.append(h_pro, h_pro[-1]) * 100.0
    y_ret = np.append(h_ret, h_ret[-1]) * 100.0
    ax_a.step(x_step, y_pro, where="post", color=COL_PRO, lw=2.0, label=f"Prograde (N={len(pro):,}, med {pro['pole_lat'].median():.1f}°)")
    ax_a.fill_between(x_step, 0, y_pro, step="post", color=COL_PRO, alpha=0.14)
    ax_a.step(x_step, y_ret, where="post", color=COL_RET, lw=2.0, ls="--", label=f"Retrograde (N={len(ret):,}, med {ret['pole_lat'].median():.1f}°)")
    ax_a.fill_between(x_step, 0, y_ret, step="post", color=COL_RET, alpha=0.10)

    ax_a.axvspan(20, 60, color=COL_PRO, alpha=0.06, zorder=0)
    ft_lo = comb_stats["f_trap_resonance_box"] * 100.0
    ft_hi = comb_stats["f_trap_obliquity"] * 100.0
    ax_a.annotate(
        r"$s_6$ Slivan trapping" + "\n" + f"($f_{{\\mathrm{{trap}}}}\\approx{ft_lo:.0f}$–${ft_hi:.0f}\\%$, $f0$+$f8$)",
        xy=(44, 1.32),
        xytext=(48.0, 2.02),
        fontsize=7.9,
        color=COL_PRO,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=COL_PRO, lw=1.0),
    )
    ax_a.annotate(
        "Unimpeded YORP\npolar pile-up",
        xy=(82.5, 3.05),
        xytext=(56.5, 3.22),
        fontsize=7.9,
        color=COL_RET,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=COL_RET, lw=1.0),
    )
    ax_a.set_xlim(0, 90)
    ax_a.set_ylim(0, 3.88)
    ax_a.set_xlabel(r"Ecliptic Spin-Pole Latitude $|\beta|$ (deg)")
    ax_a.set_ylabel("Probability Density (% per deg)")
    ax_a.set_title(r"(a) Obliquity Asymmetry ($p = 4.4 \times 10^{-155}$)", pad=10)
    ax_a.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC")

    # Inset: fixed-(P, H) controlled radial |beta| vs a (eliminates Malmquist/P bias)
    ins = ax_a.inset_axes([0.085, 0.48, 0.44, 0.31])
    a_edges = np.array([2.10, 2.35, 2.50, 2.68, 2.825, 2.958, 3.12, 3.30])
    am, mp, ep, mr, er = [], [], [], [], []
    ph_p = ph_all[ph_all["prograde"] == 1]
    ph_r = ph_all[ph_all["prograde"] == 0]
    for i in range(len(a_edges) - 1):
        gp = ph_p[(ph_p["a_osc"] >= a_edges[i]) & (ph_p["a_osc"] < a_edges[i + 1])]
        gr = ph_r[(ph_r["a_osc"] >= a_edges[i]) & (ph_r["a_osc"] < a_edges[i + 1])]
        if len(gp) >= 20 and len(gr) >= 20:
            am.append(0.5 * (a_edges[i] + a_edges[i + 1]))
            mp.append(gp["pole_lat"].median())
            ep.append(1.253 * gp["pole_lat"].std() / np.sqrt(len(gp)))
            mr.append(gr["pole_lat"].median())
            er.append(1.253 * gr["pole_lat"].std() / np.sqrt(len(gr)))
    ins.errorbar(am, mp, yerr=ep, fmt="o-", color=COL_PRO, ms=3.5, lw=1.3, capsize=2)
    ins.errorbar(am, mr, yerr=er, fmt="s--", color=COL_RET, ms=3.5, lw=1.3, capsize=2)
    ins.set_xlim(2.05, 3.35)
    ins.set_ylim(36.5, 88.5)
    ins.set_xlabel(r"$a$ (AU), fixed $P\in[6,12]$h, $H\in[13.5,15]$", fontsize=7.0, labelpad=1.5)
    ins.set_ylabel(r"Med $|\beta|$ (°)", fontsize=7.4, labelpad=1.5)
    ins.tick_params(labelsize=7.0)
    ph_s = summary["radial_keplerian_law"]["fixed_P6_12h_H13.5_15.0_all"]
    ins.text(2.10, 39.0, f"Pro: {ph_s['pro_slope_deg_AU']:+.1f}°/AU", fontsize=6.8, color=COL_PRO, fontweight="bold")
    ins.text(2.10, 82.0, f"Ret: {ph_s['ret_slope_deg_AU']:+.1f}°/AU (+{ph_s['chiral_slope_diff_z']:.1f}σ diff)", fontsize=6.7, color=COL_RET, fontweight="bold")
    ins.set_facecolor("white")

    # -------------------------------------------------------------------------
    # PANEL (b): Resonance Line in Q = P a^-3 (1-e^2)^-3/2 (a >= 2.5 AU)
    # -------------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.axvspan(0.30, 0.75, color=COL_GOLD, alpha=0.11, zorder=0, label=r"$s_6$ band ($Q\in[0.30,0.75]$)")
    ax_b.axhline(0.0, color="#888888", lw=0.9, ls=":")
    ax_b.axvline(fit_q_mo["peak"], color=COL_PRO, lw=1.2, ls="--", alpha=0.8)

    ax_b.errorbar(
        spec_q_mo["X_mid"],
        spec_q_mo["dC2"],
        yerr=spec_q_mo["se_dC2"],
        fmt="o",
        color=COL_PRO,
        ms=4.8,
        lw=1.2,
        capsize=2.2,
        label=r"DR4 $a\geq 2.5$ AU $\Delta\langle\cos 2(\lambda-\lambda_{\mathrm{C2}})\rangle$ (H2)",
        zorder=4,
    )
    lx_grid = np.linspace(np.log10(0.08), np.log10(3.50), 300)
    ax_b.plot(10.0**lx_grid, gauss_log(lx_grid, *popt_q_mo), color=COL_PRO, lw=1.9, zorder=3)

    ax_b.errorbar(
        spec_q_mo["X_mid"],
        spec_q_mo["dC1"],
        yerr=spec_q_mo["se_dC1"],
        fmt="s",
        color=COL_TEAL,
        ms=3.8,
        lw=1.0,
        alpha=0.85,
        capsize=1.8,
        label=r"DR4 $a\geq 2.5$ AU (H1)",
        zorder=3,
    )
    ax_b.errorbar(
        d23_spec_df["X_mid"],
        d23_spec_df["dC2"],
        yerr=d23_spec_df["se_dC2"],
        fmt="D",
        mfc="white",
        mec=COL_RET,
        ecolor=COL_RET,
        ms=4.6,
        mew=1.3,
        lw=1.1,
        capsize=2.0,
        label=r"DR3 Convex (both-pole H2, $a\geq 2.5$ AU)",
        zorder=5,
    )

    ax_b.set_xscale("log")
    ax_b.set_xlim(0.075, 3.8)
    ax_b.set_ylim(-0.15, 0.39)
    ax_b.set_xlabel(r"Precession Frequency Proxy $Q = P\,a^{-3}(1-e^2)^{-3/2}$ ($\mathrm{h\,AU}^{-3}$)")
    ax_b.set_ylabel(r"Chiral Alignment $(\mathrm{Pro} - \mathrm{Ret})$ at $\lambda_{\mathrm{C2}} = 37.3^\circ$")
    ax_b.set_title(
        f"(b) Mid/Outer-Belt $s_6$ Line ($\\Delta\\chi^2_{{\\mathrm{{flat}}}} = {fit_q_mo['delta_chi2_vs_flat']:.1f}$, {fit_q_mo['sigma_vs_flat_3dof']:.1f}$\\sigma$)",
        pad=10,
    )
    ax_b.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.1)

    ax_b.text(
        0.082,
        0.278,
        f"$Q_{{\\mathrm{{peak}}}} = {fit_q_mo['peak']:.3f}\\pm{fit_q_mo['peak_err']:.3f}$\n"
        f"3-dof $\\Delta\\chi^2_{{\\mathrm{{flat}}}} = {fit_q_mo['delta_chi2_vs_flat']:.1f}$ ({fit_q_mo['sigma_vs_flat_3dof']:.1f}$\\sigma$)\n"
        f"(vs 0: $\\Delta\\chi^2 = {fit_q_mo['delta_chi2_vs_zero']:.1f}$; abl. $Q>X$)",
        fontsize=7.3,
        color=COL_PRO,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#BBBBBB", alpha=0.94),
    )

    # -------------------------------------------------------------------------
    # PANEL (c): Middle & Outer Belt (a >= 2.5 AU) Pole Longitude Locking
    # -------------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 0])
    lam_edges = np.linspace(0, 360, 13)
    lam_mids = 0.5 * (lam_edges[:-1] + lam_edges[1:])

    def pct_hist(vals):
        h, _ = np.histogram(vals, bins=lam_edges)
        n = len(vals)
        p = h / n * 100.0
        se = np.sqrt(h * (1.0 - h / n)) / n * 100.0
        return p, se

    p_pro, se_pro = pct_hist(s6_mid_b_mo[s6_mid_b_mo["prograde"] == 1]["pole_long"].values)
    p_bg, se_bg = pct_hist(s6_bgbox_mo[s6_bgbox_mo["prograde"] == 1]["pole_long"].values)
    p_ret, se_ret = pct_hist(s6_mid_b_mo[s6_mid_b_mo["prograde"] == 0]["pole_long"].values)
    p_out, se_out = pct_hist(out_s6_mo[out_s6_mo["prograde"] == 1]["pole_long"].values)

    ax_c.axhline(100.0 / 12.0, color="#999999", lw=1.0, ls=":", label="Isotropic uniform (8.33%)")
    ax_c.axvline(lam_c2_deg, color="#B2182B", lw=1.6, ls="--", zorder=2)
    ax_c.axvline((lam_c2_deg + 180.0) % 360.0, color="#B2182B", lw=1.2, ls=":", zorder=2)

    ax_c.bar(lam_mids, p_pro, width=26.0, color=COL_PRO, alpha=0.22, edgecolor=COL_PRO, lw=1.3, label=f"Pro $a\\geq 2.5$ in $s_6$ (N={len(s6_mid_b_mo[s6_mid_b_mo['prograde']==1]):,})")
    ax_c.errorbar(lam_mids, p_pro, yerr=se_pro, fmt="o", color=COL_PRO, ms=4.2, lw=1.2, capsize=2, zorder=5)
    ax_c.errorbar(lam_mids, p_bg, yerr=se_bg, fmt="^--", color=COL_TEAL, ms=4.5, lw=1.5, capsize=2, label=f"Strict BG Pro (N={len(s6_bgbox_mo[s6_bgbox_mo['prograde']==1]):,})", zorder=4)
    ax_c.errorbar(lam_mids, p_ret, yerr=se_ret, fmt="s-", color=COL_RET, ms=4.2, lw=1.5, capsize=2, label=f"Matched Ret (N={len(s6_mid_b_mo[s6_mid_b_mo['prograde']==0]):,})", zorder=4)
    ax_c.plot(lam_mids, p_out, color=COL_GRAY, lw=1.3, ls="-.", label=f"Off-res Pro ($X>0.75$, N={len(out_s6_mo[out_s6_mo['prograde']==1]):,})", zorder=3)

    c_mo = chiral_summary["DR4_s6_mid_beta_mid_outer"]["H2"]
    ax_c.annotate(
        f"Cassini State 2\n$\\lambda_{{\\mathrm{{C2}}}}=37.3^\\circ$\n(DR4 $\\phi={c_mo['angle_deg']:.1f}^\\circ$)",
        xy=(lam_c2_deg, max(p_pro) * 0.96),
        xytext=(68, 21.0),
        fontsize=7.6,
        color="#B2182B",
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#B2182B", lw=1.0),
    )
    ax_c.text(224, 15.2, r"180° mirror" + "\n" + r"$217.3^\circ$", fontsize=7.6, color="#B2182B")
    ax_c.set_xlim(0, 360)
    ax_c.set_xticks(np.arange(0, 361, 60))
    ax_c.set_ylim(2.5, 25.8)
    ax_c.set_xlabel(r"Ecliptic Spin-Pole Longitude $\lambda$ (deg)")
    ax_c.set_ylabel("Fraction per 30° Bin (%)")
    ax_c.set_title(r"(c) Middle/Outer-Belt Cassini State 2 ($a\geq 2.5$ AU, $X\in[0.20,0.55]$)", pad=10)
    ax_c.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.2)

    # -------------------------------------------------------------------------
    # PANEL (d): (d1) Chiral 3D Mirror Breaking & (d2) Zone-Stratified H Window
    # -------------------------------------------------------------------------
    gs_d = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], wspace=0.36)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])

    # (d1) Inclination dependence on a >= 2.5 AU: chiral dC2, chiral dC1, and Pro lambda-Om node R
    x_i = inc_ecl_mo_df["i_mid"].values
    ax_d1.axhline(0.0, color="#888888", lw=0.8, ls=":")
    ax_d1.errorbar(x_i, inc_ecl_mo_df["dC2"], yerr=inc_ecl_mo_df["se_dC2"], fmt="o-", color=COL_PRO, ms=4.5, lw=1.6, capsize=2, label=r"Chiral $\Delta C_2$")
    ax_d1.errorbar(x_i, inc_ecl_mo_df["dC1"], yerr=inc_ecl_mo_df["se_dC1"], fmt="^-", color=COL_TEAL, ms=4.6, lw=1.6, capsize=2, label=r"Chiral $\Delta C_1$ (State 2)")
    ax_d1.plot(x_i, inc_ecl_mo_df["Node_H2_R"], "x:", color=COL_GRAY, ms=5.0, lw=1.3, label=r"Pro $\lambda-\Omega$ ($R_2$)")
    ax_d1.set_xlim(0, 26)
    ax_d1.set_ylim(-0.15, 0.46)
    ax_d1.set_xlabel(r"Ecliptic Inclination $i_{\mathrm{ecl}}$ (deg)")
    ax_d1.set_ylabel(r"Chiral $\Delta C$ / Node $R_2$")
    ax_d1.set_title(r"(d1) 3D Breaking ($a\geq 2.5$)", fontsize=9.6, fontweight="bold", pad=10)
    ax_d1.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=6.9)
    ax_d1.annotate(
        "Mirror broken\n($10^\\circ$–$15^\\circ$)",
        xy=(12.5, inc_ecl_mo_df.loc[3, "dC1"]),
        xytext=(12.0, -0.115),
        fontsize=7.0,
        color=COL_TEAL,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=COL_TEAL, lw=0.9),
    )

    # (d2) Zone-stratified H window (Mid+Outer >= 2.5 AU vs Inner < 2.5 AU artifact)
    ax_d2.axhline(0.0, color="#888888", lw=0.9, ls=":")
    ax_d2.axvspan(12.5, 15.5, color=COL_PRO, alpha=0.07, zorder=0)
    ax_d2.errorbar(
        h_mo_df["H_mid"],
        h_mo_df["dC2"],
        yerr=h_mo_df["se_dC2"],
        fmt="o-",
        color=COL_PRO,
        ms=4.8,
        lw=1.7,
        capsize=2.3,
        label=r"Mid/Outer ($a\geq 2.5$ AU)",
        zorder=4,
    )
    ax_d2.errorbar(
        h_in_df["H_mid"],
        h_in_df["dC2"],
        yerr=h_in_df["se_dC2"],
        fmt="s--",
        color=COL_RET,
        ms=4.4,
        lw=1.5,
        capsize=2.3,
        label=r"Inner ($a<2.5$ AU: Ret bias)",
        zorder=3,
    )
    ax_d2.set_xlim(9.8, 16.9)
    ax_d2.set_ylim(-0.22, 0.62)
    ax_d2.set_xlabel(r"Gaia Proxy $H_G$ (mag)")
    ax_d2.set_ylabel(r"Chiral $\Delta C_2$ in $s_6$ Band")
    ax_d2.set_title("(d2) Magnitude & Zone Audit", fontsize=9.6, fontweight="bold", pad=28)
    ax_d2.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=6.5)
    ax_d2.annotate(
        r"$a\geq 2.5$: $+2.4\sigma$",
        xy=(h_mo_df.loc[5, "H_mid"], h_mo_df.loc[5, "dC2"]),
        xytext=(14.0, 0.37),
        fontsize=6.9,
        color=COL_PRO,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=COL_PRO, lw=0.8),
    )

    ax_d2.tick_params(axis="x", top=False)
    ax_d2_top = ax_d2.twiny()
    ax_d2_top.set_xlim(ax_d2.get_xlim())
    d_ticks = [30, 15, 7, 3, 1.5]
    h_for_d = [5.0 * np.log10(3552.0 / d) for d in d_ticks]
    ax_d2_top.set_xticks(h_for_d)
    ax_d2_top.set_xticklabels([f"{d:g}" for d in d_ticks], fontsize=7.6)
    ax_d2_top.set_xlabel(r"Approx. $D$ (km, $p_V=0.14$)", fontsize=7.9, labelpad=3)
    ax_d2_top.tick_params(direction="in")

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf", dpi=300)
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=300)
    plt.close(fig)
    print("Wrote figures/rnaas_figure1.pdf and figures/rnaas_figure1.png")


if __name__ == "__main__":
    main()

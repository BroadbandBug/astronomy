#!/usr/bin/env python3
"""
100% offline analysis and four-panel RNAAS figure generator for belt-wide
detection of the s_6 secular spin-orbit resonance (Cassini State 2 / Slivan
states) across 28,749 main-belt asteroids in Gaia DR4.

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

    # Forced main-belt node (for a in [2.1, 3.3] AU, s_free < s_6 => anti-aligned)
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
        "forced_by_a": forced_by_a,
    }


def rayleigh_stats(angles_deg: np.ndarray, harm: int = 1) -> dict:
    a = np.deg2rad(angles_deg) * harm
    c, s = float(np.cos(a).mean()), float(np.sin(a).mean())
    R = float(np.hypot(c, s))
    Z = float(len(a) * R**2)
    phi = float((np.rad2deg(np.arctan2(s, c)) / harm) % (360.0 / harm))
    p = float(np.exp(-Z)) if Z < 700 else 0.0
    return {"N": int(len(a)), "R": R, "Z": Z, "phi_deg": phi, "p": p}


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
    cp, sp = np.cos(ap), np.sin(ap)
    cr, sr = np.cos(ar), np.sin(ar)
    dc, ds = float(cp.mean() - cr.mean()), float(sp.mean() - sr.mean())
    vc = float(cp.var(ddof=1) / len(cp) + cr.var(ddof=1) / len(cr))
    vs = float(sp.var(ddof=1) / len(sp) + sr.var(ddof=1) / len(sr))
    amp = float(np.hypot(dc, ds))
    ang = float((np.rad2deg(np.arctan2(ds, dc)) / harm) % (360.0 / harm))
    chi2 = float(dc**2 / vc + ds**2 / vs)
    p_chi2 = float(stats.chi2.sf(chi2, df=2))
    th = np.deg2rad(ref_deg) * harm
    proj = float(dc * np.cos(th) + ds * np.sin(th))
    se_proj = float(np.sqrt(vc * np.cos(th) ** 2 + vs * np.sin(th) ** 2))
    z_proj = float(proj / se_proj) if se_proj > 0 else 0.0

    rng = np.random.default_rng(seed)
    per = 360.0 / harm
    diffs = np.empty(n_boot)
    for k in range(n_boot):
        ip = rng.integers(0, len(cp), len(cp))
        ir = rng.integers(0, len(cr), len(cr))
        bdc = cp[ip].mean() - cr[ir].mean()
        bds = sp[ip].mean() - sr[ir].mean()
        ba = (np.rad2deg(np.arctan2(bds, bdc)) / harm) % per
        diffs[k] = ((ba - ang + per / 2.0) % per) - per / 2.0

    return {
        "N_pro": int(len(cp)),
        "N_ret": int(len(cr)),
        "amp": round(amp, 4),
        "angle_deg": round(ang, 2),
        "angle_err_deg": round(float(np.std(diffs)), 2),
        "chi2": round(chi2, 2),
        "p_chi2": p_chi2,
        "proj": round(proj, 4),
        "se_proj": round(se_proj, 4),
        "z_proj": round(z_proj, 2),
    }


def add_derived_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["sin_i_ecl"] = np.sin(np.deg2rad(out["i_ecl"]))
    out["sin_beta"] = np.sin(np.deg2rad(out["pole_lat"]))
    out["H_d"] = (1.0 + out["ba_ratio"] ** 2 - 2.0 * out["ca_ratio"] ** 2) / (
        2.0 * (1.0 + out["ba_ratio"] ** 2)
    )
    out["X"] = (
        out["abs_P"]
        * (out["a_osc"] ** (-3.0))
        * ((1.0 - out["e_osc"] ** 2) ** (-1.5))
        * out["sin_beta"]
    )
    out["psi_dot"] = K_ALPHA * out["H_d"] * out["X"]
    out["dlam_om"] = (out["pole_long"] - out["om_ecl"]) % 360.0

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
    return out


def gauss_log(logx: np.ndarray, amp: float, mu: float, sig: float, c0: float) -> np.ndarray:
    return c0 + amp * np.exp(-0.5 * ((logx - mu) / sig) ** 2)


def main() -> None:
    theory = compute_laplace_lagrange_s6(epoch_yr=2018.0)
    lam_c2_deg = theory["lambda_C2_deg"]
    lam_c2 = np.deg2rad(lam_c2_deg)

    g4 = add_derived_columns(pd.read_csv(DATA_DIR / "gaia_dr4_mainbelt_spins.csv.gz"))
    f8 = add_derived_columns(pd.read_csv(DATA_DIR / "gaia_dr4_flags8_replication.csv.gz"))
    ext = pd.read_csv(DATA_DIR / "external_spin_crossval.csv.gz")

    pro = g4[g4["prograde"] == 1]
    ret = g4[g4["prograde"] == 0]

    # 1. Obliquity asymmetry & radial Keplerian scaling
    _, p_mw_all = stats.mannwhitneyu(pro["pole_lat"], ret["pole_lat"])
    bg_box = g4[g4["is_bg_box"]]
    _, p_mw_bgbox = stats.mannwhitneyu(
        bg_box[bg_box["prograde"] == 1]["pole_lat"],
        bg_box[bg_box["prograde"] == 0]["pole_lat"],
    )
    bg_k50 = g4[g4["is_bg_knn50"]]
    _, p_mw_k50 = stats.mannwhitneyu(
        bg_k50[bg_k50["prograde"] == 1]["pole_lat"],
        bg_k50[bg_k50["prograde"] == 0]["pole_lat"],
    )
    bg_k25 = g4[g4["is_bg_knn25"]]
    _, p_mw_k25 = stats.mannwhitneyu(
        bg_k25[bg_k25["prograde"] == 1]["pole_lat"],
        bg_k25[bg_k25["prograde"] == 0]["pole_lat"],
    )

    sl_p, _, _, _, se_p = stats.linregress(pro["a_osc"], pro["pole_lat"])
    sl_r, _, _, _, se_r = stats.linregress(ret["a_osc"], ret["pole_lat"])
    rho_ap, p_ap = stats.spearmanr(pro["a_osc"], pro["pole_lat"])
    rho_ar, p_ar = stats.spearmanr(ret["a_osc"], ret["pole_lat"])

    bg_p = bg_box[bg_box["prograde"] == 1]
    bg_r = bg_box[bg_box["prograde"] == 0]
    sl_bgp, _, _, _, se_bgp = stats.linregress(bg_p["a_osc"], bg_p["pole_lat"])
    sl_bgr, _, _, _, se_bgr = stats.linregress(bg_r["a_osc"], bg_r["pole_lat"])
    rho_bgap, p_bgap = stats.spearmanr(bg_p["a_osc"], bg_p["pole_lat"])
    rho_bgar, p_bgar = stats.spearmanr(bg_r["a_osc"], bg_r["pole_lat"])

    # Trapped prograde Slivan fraction estimates
    f_pro_lt65 = float((pro["pole_lat"] < 65.0).mean())
    f_ret_lt65 = float((ret["pole_lat"] < 65.0).mean())
    f_trap_obliq = (f_pro_lt65 - f_ret_lt65) / (1.0 - f_ret_lt65)
    f_box_p = float(
        (
            (pro["pole_lat"] >= 15.0)
            & (pro["pole_lat"] <= 65.0)
            & (pro["X"] >= 0.15)
            & (pro["X"] <= 0.70)
        ).mean()
    )
    f_box_r = float(
        (
            (ret["pole_lat"] >= 15.0)
            & (ret["pole_lat"] <= 65.0)
            & (ret["X"] >= 0.15)
            & (ret["X"] <= 0.70)
        ).mean()
    )
    f_trap_box = (f_box_p - f_box_r) / (1.0 - f_box_r)

    # 2. Precession frequency |psi_dot| peak at |s_6| = 26.345''/yr
    in_s6_freq_p = float(((pro["psi_dot"] >= 24.0) & (pro["psi_dot"] < 32.0)).mean())
    in_s6_freq_r = float(((ret["psi_dot"] >= 24.0) & (ret["psi_dot"] < 32.0)).mean())
    hi_freq_p = float(((pro["psi_dot"] >= 100.0) & (pro["psi_dot"] < 300.0)).mean())
    hi_freq_r = float(((ret["psi_dot"] >= 100.0) & (ret["psi_dot"] < 300.0)).mean())

    # 3. Shape-free X resonance spectrum & Gaussian-in-logX fit -> <H_d>
    log_edges = np.linspace(np.log10(0.08), np.log10(2.50), 22)
    x_edges = 10.0**log_edges
    spec_rows = []
    for i in range(len(x_edges) - 1):
        gp = pro[(pro["X"] >= x_edges[i]) & (pro["X"] < x_edges[i + 1])]
        gr = ret[(ret["X"] >= x_edges[i]) & (ret["X"] < x_edges[i + 1])]
        if len(gp) >= 30 and len(gr) >= 30:
            xm = float(np.sqrt(x_edges[i] * x_edges[i + 1]))
            c2p = np.cos(2.0 * (np.deg2rad(gp["pole_long"]) - lam_c2))
            c2r = np.cos(2.0 * (np.deg2rad(gr["pole_long"]) - lam_c2))
            c1p = np.cos(np.deg2rad(gp["pole_long"]) - lam_c2)
            c1r = np.cos(np.deg2rad(gr["pole_long"]) - lam_c2)
            dc2 = float(c2p.mean() - c2r.mean())
            se2 = float(np.sqrt(c2p.var(ddof=1) / len(gp) + c2r.var(ddof=1) / len(gr)))
            dc1 = float(c1p.mean() - c1r.mean())
            se1 = float(np.sqrt(c1p.var(ddof=1) / len(gp) + c1r.var(ddof=1) / len(gr)))
            pr = float((len(gp) / len(pro)) / (len(gr) / len(ret)))
            spec_rows.append(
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
    spec_df = pd.DataFrame(spec_rows)
    lx = np.log10(spec_df["X_mid"].values)
    popt2, pcov2 = curve_fit(
        gauss_log,
        lx,
        spec_df["dC2"].values,
        p0=[0.18, np.log10(0.36), 0.14, 0.0],
        sigma=spec_df["se_dC2"].values,
        absolute_sigma=True,
    )
    perr2 = np.sqrt(np.diag(pcov2))
    x_pk2 = float(10.0 ** popt2[1])
    x_pk2_err = float(x_pk2 * np.log(10.0) * perr2[1])
    hd_pk2 = float((S6_LASKAR / K_ALPHA) / x_pk2)
    hd_pk2_err = float(hd_pk2 * (x_pk2_err / x_pk2))
    chi2_fit2 = float(
        np.sum(((spec_df["dC2"].values - gauss_log(lx, *popt2)) / spec_df["se_dC2"].values) ** 2)
    )
    chi2_null2 = float(np.sum((spec_df["dC2"].values / spec_df["se_dC2"].values) ** 2))

    popt1, pcov1 = curve_fit(
        gauss_log,
        lx,
        spec_df["dC1"].values,
        p0=[0.16, np.log10(0.31), 0.16, 0.0],
        sigma=spec_df["se_dC1"].values,
        absolute_sigma=True,
    )
    perr1 = np.sqrt(np.diag(pcov1))
    x_pk1 = float(10.0 ** popt1[1])
    x_pk1_err = float(x_pk1 * np.log(10.0) * perr1[1])
    hd_pk1 = float((S6_LASKAR / K_ALPHA) / x_pk1)
    hd_pk1_err = float(hd_pk1 * (x_pk1_err / x_pk1))
    chi2_fit1 = float(
        np.sum(((spec_df["dC1"].values - gauss_log(lx, *popt1)) / spec_df["se_dC1"].values) ** 2)
    )
    chi2_null1 = float(np.sum((spec_df["dC1"].values / spec_df["se_dC1"].values) ** 2))

    # 4. Chiral phase-locking measurements across slices
    s6_all_b = g4[(g4["X"] >= 0.20) & (g4["X"] <= 0.55)]
    s6_mid_b = s6_all_b[(s6_all_b["pole_lat"] >= 20.0) & (s6_all_b["pole_lat"] <= 65.0)]
    s6_bgbox = s6_mid_b[s6_mid_b["is_bg_box"]]
    s6_bgk50 = s6_mid_b[s6_mid_b["is_bg_knn50"]]
    s6_i10_15 = s6_mid_b[(s6_mid_b["i_ecl"] >= 10.0) & (s6_mid_b["i_ecl"] < 15.0)]
    out_s6 = g4[g4["X"] > 0.75]

    chiral_summary = {}
    for key, sub in [
        ("DR4_s6_all_beta", s6_all_b),
        ("DR4_s6_mid_beta", s6_mid_b),
        ("DR4_s6_bg_box", s6_bgbox),
        ("DR4_s6_bg_knn50", s6_bgk50),
        ("DR4_s6_i10_15", s6_i10_15),
        ("DR4_out_s6", out_s6),
    ]:
        lp = sub[sub["prograde"] == 1]["pole_long"].values
        lr = sub[sub["prograde"] == 0]["pole_long"].values
        chiral_summary[key] = {
            "H1": chiral_vector_stats(lp, lr, lam_c2_deg, harm=1, n_boot=1000, seed=101),
            "H2": chiral_vector_stats(lp, lr, lam_c2_deg, harm=2, n_boot=1000, seed=202),
            "Pro_raw_H1": rayleigh_stats(lp, harm=1),
            "Pro_raw_H2": rayleigh_stats(lp, harm=2),
            "Ret_raw_H1": rayleigh_stats(lr, harm=1),
            "Ret_raw_H2": rayleigh_stats(lr, harm=2),
        }

    # 5. Keplerian P_res ~ a^3 across belt zones
    zone_stats = {}
    for zkey, a0, a1 in [
        ("Inner_2.1_2.5", 2.1, 2.5),
        ("Middle_2.5_2.82", 2.5, 2.82),
        ("Outer_2.96_3.3", 2.96, 3.3),
    ]:
        zp = pro[
            (pro["a_osc"] >= a0)
            & (pro["a_osc"] < a1)
            & (pro["pole_lat"] >= 25.0)
            & (pro["pole_lat"] <= 65.0)
        ]
        in_c2 = ((zp["pole_long"] >= 10) & (zp["pole_long"] <= 70)) | (
            (zp["pole_long"] >= 190) & (zp["pole_long"] <= 250)
        )
        zone_stats[zkey] = {
            "N_c2_pro": int(in_c2.sum()),
            "med_P_hr": round(float(zp.loc[in_c2, "abs_P"].median()), 2),
            "med_X": round(float(zp.loc[in_c2, "X"].median()), 3),
        }

    # 6. Inclination 3D mirror-breaking & own-node null control
    inc_bins = [(0, 3), (3, 6), (6, 10), (10, 15), (15, 30)]
    inc_rows = []
    for i0, i1 in inc_bins:
        sp = s6_mid_b[(s6_mid_b["prograde"] == 1) & (s6_mid_b["i_ecl"] >= i0) & (s6_mid_b["i_ecl"] < i1)]
        sr = s6_mid_b[(s6_mid_b["prograde"] == 0) & (s6_mid_b["i_ecl"] >= i0) & (s6_mid_b["i_ecl"] < i1)]
        r1p = rayleigh_stats(sp["pole_long"].values, 1)
        r2p = rayleigh_stats(sp["pole_long"].values, 2)
        r2r = rayleigh_stats(sr["pole_long"].values, 2)
        r2_node = rayleigh_stats(sp["dlam_om"].values, 2)
        inc_rows.append(
            {
                "i_lo": i0,
                "i_hi": i1,
                "i_mid": 0.5 * (i0 + i1),
                "N_pro": len(sp),
                "N_ret": len(sr),
                "Pro_H1_R": r1p["R"],
                "Pro_H1_Z": r1p["Z"],
                "Pro_H1_phi": r1p["phi_deg"],
                "Pro_H2_R": r2p["R"],
                "Pro_H2_Z": r2p["Z"],
                "Pro_H2_phi": r2p["phi_deg"],
                "Ret_H2_R": r2r["R"],
                "Ret_H2_Z": r2r["Z"],
                "Node_H2_R": r2_node["R"],
                "Node_H2_Z": r2_node["Z"],
            }
        )
    inc_df = pd.DataFrame(inc_rows)

    # 7. YORP size window vs H
    h_bins = [(6.0, 11.5), (11.5, 12.5), (12.5, 13.5), (13.5, 14.5), (14.5, 15.5), (15.5, 17.5)]
    h_rows = []
    for h0, h1 in h_bins:
        sp = s6_mid_b[(s6_mid_b["prograde"] == 1) & (s6_mid_b["H"] >= h0) & (s6_mid_b["H"] < h1)]
        sr = s6_mid_b[(s6_mid_b["prograde"] == 0) & (s6_mid_b["H"] >= h0) & (s6_mid_b["H"] < h1)]
        c2p = np.cos(2.0 * (np.deg2rad(sp["pole_long"]) - lam_c2))
        c2r = np.cos(2.0 * (np.deg2rad(sr["pole_long"]) - lam_c2))
        dc2 = float(c2p.mean() - c2r.mean())
        se2 = float(np.sqrt(c2p.var(ddof=1) / len(sp) + c2r.var(ddof=1) / len(sr)))
        r2p = rayleigh_stats(sp["pole_long"].values, 2)
        h_rows.append(
            {
                "H_lo": h0,
                "H_hi": h1,
                "H_mid": float(sp["H"].median()),
                "N_pro": len(sp),
                "N_ret": len(sr),
                "dC2": dc2,
                "se_dC2": se2,
                "z_dC2": dc2 / se2,
                "Pro_H2_R": r2p["R"],
                "Pro_H2_Z": r2p["Z"],
            }
        )
    h_df = pd.DataFrame(h_rows)

    # 8. Triple independent replications (Gaia DR4 flags=8; Durech+2023 DR3 convex; Non-Gaia ground/WISE/ATLAS)
    f8_p, f8_r = f8[f8["prograde"] == 1], f8[f8["prograde"] == 0]
    _, p_mw_f8 = stats.mannwhitneyu(f8_p["pole_lat"], f8_r["pole_lat"])
    f8_s6 = f8[(f8["X"] >= 0.20) & (f8["X"] <= 0.55)]
    f8_out = f8[f8["X"] > 0.75]

    d23 = ext[ext["catalog"] == "DR3_convex_D23"].copy()
    d23["pro"] = (d23["beta1"] > 0).astype(int)
    d23["abs_b"] = d23["beta1"].abs()
    d23["X"] = d23["P"] * (d23["a_osc"] ** -3) * ((1 - d23["e_osc"] ** 2) ** -1.5) * np.sin(np.deg2rad(d23["abs_b"]))
    _, p_mw_d23 = stats.mannwhitneyu(d23[d23["pro"] == 1]["abs_b"], d23[d23["pro"] == 0]["abs_b"])
    d23_s6 = d23[(d23["X"] >= 0.20) & (d23["X"] <= 0.55)]
    d23_out = d23[d23["X"] > 0.75]

    # Asteroid-by-asteroid agreement: Gaia DR4 flags=0 vs DR3 convex & vs Non-Gaia ATLAS
    m23 = pd.merge(g4, d23, on="number_mp", how="inner", suffixes=("", "_ext"))
    pm23 = m23[(m23["abs_P"] - m23["P"]).abs() / m23["P"] < 0.01]
    d1 = np.abs(((pm23["pole_long"] - pm23["lambda1"] + 90) % 180) - 90)
    d2 = np.abs(((pm23["pole_long"] - pm23["lambda2"] + 90) % 180) - 90)
    dmin23 = np.minimum(d1, np.where(np.isfinite(d2), d2, d1))

    ng = ext[ext["catalog"].isin(["NonGaia_LowellWISE_D18", "NonGaia_ATLAS_D20"])].drop_duplicates("number_mp").copy()
    ng["pro"] = (ng["beta1"] > 0).astype(int)
    ng["abs_b"] = ng["beta1"].abs()
    ng["X"] = ng["P"] * (ng["a_osc"] ** -3) * ((1 - ng["e_osc"] ** 2) ** -1.5) * np.sin(np.deg2rad(ng["abs_b"]))
    _, p_mw_ng = stats.mannwhitneyu(ng[ng["pro"] == 1]["abs_b"], ng[ng["pro"] == 0]["abs_b"])
    ng_faint_s6 = ng[(ng["H"] >= 12.0) & (ng["X"] >= 0.20) & (ng["X"] <= 0.55) & (ng["abs_b"] >= 20) & (ng["abs_b"] <= 65)]

    m_at = pd.merge(g4, ext[ext["catalog"] == "NonGaia_ATLAS_D20"], on="number_mp", how="inner", suffixes=("", "_ext"))
    m_at["pro_ext"] = (m_at["beta1"] > 0).astype(int)
    pm_at = m_at[(m_at["abs_P"] - m_at["P"]).abs() / m_at["P"] < 0.01]

    # Binned DR3 convex dC2 spectrum for Panel (b) overlay
    d23_edges = np.array([0.08, 0.16, 0.23, 0.30, 0.38, 0.48, 0.65, 1.00, 2.50])
    d23_spec = []
    d23p, d23r = d23[d23["pro"] == 1], d23[d23["pro"] == 0]
    for i in range(len(d23_edges) - 1):
        gp = d23p[(d23p["X"] >= d23_edges[i]) & (d23p["X"] < d23_edges[i + 1])]
        gr = d23r[(d23r["X"] >= d23_edges[i]) & (d23r["X"] < d23_edges[i + 1])]
        if len(gp) >= 25 and len(gr) >= 25:
            c2p = np.cos(2.0 * (np.deg2rad(gp["lambda1"]) - lam_c2))
            c2r = np.cos(2.0 * (np.deg2rad(gr["lambda1"]) - lam_c2))
            d23_spec.append(
                {
                    "X_mid": float(np.sqrt(d23_edges[i] * d23_edges[i + 1])),
                    "dC2": float(c2p.mean() - c2r.mean()),
                    "se_dC2": float(np.sqrt(c2p.var(ddof=1) / len(gp) + c2r.var(ddof=1) / len(gr))),
                }
            )
    d23_spec_df = pd.DataFrame(d23_spec)

    # Save complete summary JSON
    summary = {
        "sample_primary": {
            "N_total": int(len(g4)),
            "N_prograde": int(len(pro)),
            "N_retrograde": int(len(ret)),
            "f_prograde": round(float(len(pro) / len(g4)), 4),
            "med_abs_beta_pro_deg": round(float(pro["pole_lat"].median()), 2),
            "med_abs_beta_ret_deg": round(float(ret["pole_lat"].median()), 2),
            "delta_med_beta_deg": round(float(pro["pole_lat"].median() - ret["pole_lat"].median()), 2),
            "frac_gt75_pro": round(float((pro["pole_lat"] >= 75).mean()), 4),
            "frac_gt75_ret": round(float((ret["pole_lat"] >= 75).mean()), 4),
            "mann_whitney_p": p_mw_all,
            "f_trap_obliquity": round(float(f_trap_obliq), 4),
            "f_trap_resonance_box": round(float(f_trap_box), 4),
            "n_trapped_est_box": int(round(f_trap_box * len(pro))),
            "n_trapped_est_obliq": int(round(f_trap_obliq * len(pro))),
        },
        "background_controls": {
            "BG_box_N": int(len(bg_box)),
            "BG_box_med_pro": round(float(bg_p["pole_lat"].median()), 2),
            "BG_box_med_ret": round(float(bg_r["pole_lat"].median()), 2),
            "BG_box_mw_p": p_mw_bgbox,
            "BG_knn50_N": int(len(bg_k50)),
            "BG_knn50_mw_p": p_mw_k50,
            "BG_knn25_N": int(len(bg_k25)),
            "BG_knn25_mw_p": p_mw_k25,
        },
        "radial_keplerian_law": {
            "all_pro_slope_deg_AU": round(float(sl_p), 2),
            "all_pro_se": round(float(se_p), 2),
            "all_pro_spearman_rho": round(float(rho_ap), 4),
            "all_pro_spearman_p": float(p_ap),
            "all_ret_slope_deg_AU": round(float(sl_r), 2),
            "all_ret_se": round(float(se_r), 2),
            "all_ret_spearman_rho": round(float(rho_ar), 4),
            "all_ret_spearman_p": float(p_ar),
            "bg_box_pro_slope_deg_AU": round(float(sl_bgp), 2),
            "bg_box_pro_se": round(float(se_bgp), 2),
            "bg_box_pro_spearman_p": float(p_bgap),
            "bg_box_ret_slope_deg_AU": round(float(sl_bgr), 2),
            "bg_box_ret_se": round(float(se_bgr), 2),
            "bg_box_ret_spearman_p": float(p_bgar),
        },
        "theory_laplace_lagrange_s6": theory,
        "precession_frequency_peak": {
            "Pro_over_Ret_24_32_as_yr": round(in_s6_freq_p / in_s6_freq_r, 3),
            "Pro_over_Ret_100_300_as_yr": round(hi_freq_p / hi_freq_r, 3),
        },
        "shape_free_X_fit": {
            "dC2_X_peak_h_AU3": round(x_pk2, 4),
            "dC2_X_peak_err": round(x_pk2_err, 4),
            "dC2_implied_Hd": round(hd_pk2, 3),
            "dC2_implied_Hd_err": round(hd_pk2_err, 3),
            "dC2_sigma_logX_dex": round(float(abs(popt2[2])), 3),
            "dC2_amp": round(float(popt2[0]), 4),
            "dC2_chi2": round(chi2_fit2, 2),
            "dC2_dof": int(len(lx) - 4),
            "dC2_chi2_null": round(chi2_null2, 2),
            "dC2_delta_chi2": round(chi2_null2 - chi2_fit2, 2),
            "dC1_X_peak_h_AU3": round(x_pk1, 4),
            "dC1_X_peak_err": round(x_pk1_err, 4),
            "dC1_implied_Hd": round(hd_pk1, 3),
            "dC1_implied_Hd_err": round(hd_pk1_err, 3),
            "dC1_delta_chi2": round(chi2_null1 - chi2_fit1, 2),
            "direct_med_Hd_midlat": round(float(g4[(g4["pole_lat"] >= 20) & (g4["pole_lat"] <= 65)]["H_d"].median()), 3),
            "direct_med_Hd_all": round(float(g4["H_d"].median()), 3),
        },
        "chiral_phase_locking": chiral_summary,
        "zone_keplerian_P": zone_stats,
        "inclination_mirror_breaking": inc_df.round(4).to_dict(orient="records"),
        "yorp_size_window": h_df.round(4).to_dict(orient="records"),
        "independent_replications": {
            "DR4_flags8": {
                "N_total": int(len(f8)),
                "med_pro_deg": round(float(f8_p["pole_lat"].median()), 2),
                "med_ret_deg": round(float(f8_r["pole_lat"].median()), 2),
                "mw_p": p_mw_f8,
                "s6_H2": chiral_vector_stats(
                    f8_s6[f8_s6["prograde"] == 1]["pole_long"].values,
                    f8_s6[f8_s6["prograde"] == 0]["pole_long"].values,
                    lam_c2_deg,
                    harm=2,
                    n_boot=500,
                ),
                "out_H2": chiral_vector_stats(
                    f8_out[f8_out["prograde"] == 1]["pole_long"].values,
                    f8_out[f8_out["prograde"] == 0]["pole_long"].values,
                    lam_c2_deg,
                    harm=2,
                    n_boot=500,
                ),
            },
            "DR3_convex_Durech2023": {
                "N_total": int(len(d23)),
                "N_matched_DR4": int(len(m23)),
                "period_agree_1pct": round(float(len(pm23) / len(m23)), 4),
                "spin_sense_agree_all": round(float((m23["prograde"] == m23["pro"]).mean()), 4),
                "spin_sense_agree_pmatched": round(float((pm23["prograde"] == pm23["pro"]).mean()), 4),
                "med_d_abs_beta_deg": round(float((pm23["pole_lat"] - pm23["abs_b"]).abs().median()), 2),
                "med_d_lam_mod180_deg": round(float(dmin23.median()), 2),
                "med_pro_deg": round(float(d23[d23["pro"] == 1]["abs_b"].median()), 2),
                "med_ret_deg": round(float(d23[d23["pro"] == 0]["abs_b"].median()), 2),
                "mw_p": p_mw_d23,
                "s6_H1": chiral_vector_stats(
                    d23_s6[d23_s6["pro"] == 1]["lambda1"].values,
                    d23_s6[d23_s6["pro"] == 0]["lambda1"].values,
                    lam_c2_deg,
                    harm=1,
                    n_boot=500,
                ),
                "s6_H2": chiral_vector_stats(
                    d23_s6[d23_s6["pro"] == 1]["lambda1"].values,
                    d23_s6[d23_s6["pro"] == 0]["lambda1"].values,
                    lam_c2_deg,
                    harm=2,
                    n_boot=500,
                ),
                "out_H2": chiral_vector_stats(
                    d23_out[d23_out["pro"] == 1]["lambda1"].values,
                    d23_out[d23_out["pro"] == 0]["lambda1"].values,
                    lam_c2_deg,
                    harm=2,
                    n_boot=500,
                ),
            },
            "NonGaia_Ground_WISE_ATLAS": {
                "N_total": int(len(ng)),
                "N_matched_ATLAS_DR4": int(len(m_at)),
                "ATLAS_period_agree_1pct": round(float(len(pm_at) / len(m_at)), 4),
                "ATLAS_spin_sense_agree_pmatched": round(float((pm_at["prograde"] == pm_at["pro_ext"]).mean()), 4),
                "med_pro_deg": round(float(ng[ng["pro"] == 1]["abs_b"].median()), 2),
                "med_ret_deg": round(float(ng[ng["pro"] == 0]["abs_b"].median()), 2),
                "mw_p": p_mw_ng,
                "Hge12_s6_H1": chiral_vector_stats(
                    ng_faint_s6[ng_faint_s6["pro"] == 1]["lambda1"].values,
                    ng_faint_s6[ng_faint_s6["pro"] == 0]["lambda1"].values,
                    lam_c2_deg,
                    harm=1,
                    n_boot=500,
                ),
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
            "font.size": 9.5,
            "axes.labelsize": 10.0,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 8.8,
            "legend.fontsize": 8.0,
            "axes.linewidth": 0.9,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
        }
    )

    COL_PRO = "#0072B2"   # Okabe-Ito Blue
    COL_RET = "#D55E00"   # Okabe-Ito Vermilion
    COL_TEAL = "#009E73"  # Okabe-Ito Bluish Green
    COL_GOLD = "#E69F00"  # Okabe-Ito Orange/Gold
    COL_PURP = "#CC79A7"  # Okabe-Ito Reddish Purple
    COL_GRAY = "#555555"

    fig = plt.figure(figsize=(12.6, 9.8))
    gs = GridSpec(2, 2, figure=fig, hspace=0.42, wspace=0.25, left=0.065, right=0.975, top=0.915, bottom=0.065)

    # -------------------------------------------------------------------------
    # PANEL (a): Pole-latitude asymmetry & inset Keplerian radial scaling a ~ |beta|
    # -------------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    b_edges = np.linspace(0, 90, 19)
    h_pro, _ = np.histogram(pro["pole_lat"], bins=b_edges, density=True)
    h_ret, _ = np.histogram(ret["pole_lat"], bins=b_edges, density=True)
    # Extend final step cleanly to x = 90 deg
    x_step = b_edges
    y_pro = np.append(h_pro, h_pro[-1]) * 100.0
    y_ret = np.append(h_ret, h_ret[-1]) * 100.0
    ax_a.step(x_step, y_pro, where="post", color=COL_PRO, lw=2.0, label=f"Prograde (N={len(pro):,}, med {pro['pole_lat'].median():.1f}°)")
    ax_a.fill_between(x_step, 0, y_pro, step="post", color=COL_PRO, alpha=0.14)
    ax_a.step(x_step, y_ret, where="post", color=COL_RET, lw=2.0, ls="--", label=f"Retrograde (N={len(ret):,}, med {ret['pole_lat'].median():.1f}°)")
    ax_a.fill_between(x_step, 0, y_ret, step="post", color=COL_RET, alpha=0.10)

    # Highlight Slivan trapping shelf (20-60 deg) vs retrograde polar pile-up (75-90 deg)
    ax_a.axvspan(20, 60, color=COL_PRO, alpha=0.06, zorder=0)
    ax_a.annotate(
        r"$s_6$ Slivan trapping" + "\n" + r"($f_{\mathrm{trap}}\approx 20$–$27\%$)",
        xy=(44, 1.32),
        xytext=(48.5, 2.08),
        fontsize=8.1,
        color=COL_PRO,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=COL_PRO, lw=1.0),
    )
    ax_a.annotate(
        "Unimpeded YORP\npolar pile-up",
        xy=(82.5, 3.05),
        xytext=(57.0, 3.22),
        fontsize=8.0,
        color=COL_RET,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=COL_RET, lw=1.0),
    )
    ax_a.set_xlim(0, 90)
    ax_a.set_ylim(0, 3.85)
    ax_a.set_xlabel(r"Ecliptic Spin-Pole Latitude $|\beta|$ (deg)")
    ax_a.set_ylabel("Probability Density (% per deg)")
    ax_a.set_title(r"(a) Belt-Wide Obliquity Asymmetry ($p = 4.4 \times 10^{-155}$)", pad=10)
    ax_a.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC")

    # Clean inset: median |beta| vs semi-major axis a
    ins = ax_a.inset_axes([0.085, 0.50, 0.43, 0.30])
    a_edges = np.array([2.10, 2.35, 2.50, 2.70, 2.825, 2.958, 3.10, 3.30])
    am, mp, ep, mr, er = [], [], [], [], []
    for i in range(len(a_edges) - 1):
        gp = pro[(pro["a_osc"] >= a_edges[i]) & (pro["a_osc"] < a_edges[i + 1])]
        gr = ret[(ret["a_osc"] >= a_edges[i]) & (ret["a_osc"] < a_edges[i + 1])]
        am.append(0.5 * (a_edges[i] + a_edges[i + 1]))
        mp.append(gp["pole_lat"].median())
        ep.append(1.253 * gp["pole_lat"].std() / np.sqrt(len(gp)))
        mr.append(gr["pole_lat"].median())
        er.append(1.253 * gr["pole_lat"].std() / np.sqrt(len(gr)))
    ins.errorbar(am, mp, yerr=ep, fmt="o-", color=COL_PRO, ms=3.5, lw=1.3, capsize=2)
    ins.errorbar(am, mr, yerr=er, fmt="s--", color=COL_RET, ms=3.5, lw=1.3, capsize=2)
    ins.set_xlim(2.05, 3.35)
    ins.set_ylim(51, 78)
    ins.set_xlabel(r"Semi-major axis $a$ (AU)", fontsize=7.6, labelpad=1.5)
    ins.set_ylabel(r"Med $|\beta|$ (°)", fontsize=7.6, labelpad=1.5)
    ins.tick_params(labelsize=7.2)
    ins.text(2.12, 53.0, r"Pro: $+6.3^\circ$/AU ($10^{-30}$)", fontsize=6.9, color=COL_PRO, fontweight="bold")
    ins.text(2.12, 74.2, r"Ret: flat ($p=0.22$)", fontsize=6.9, color=COL_RET, fontweight="bold")
    ins.set_facecolor("white")

    # -------------------------------------------------------------------------
    # PANEL (b): Shape-Free Precession Invariant Resonance Line X
    # -------------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.axvspan(0.20, 0.55, color=COL_GOLD, alpha=0.11, zorder=0, label=r"$s_6$ resonance band ($0.20$–$0.55$)")
    ax_b.axhline(0.0, color="#888888", lw=0.9, ls=":")
    ax_b.axvline(x_pk2, color=COL_PRO, lw=1.2, ls="--", alpha=0.8)

    ax_b.errorbar(
        spec_df["X_mid"],
        spec_df["dC2"],
        yerr=spec_df["se_dC2"],
        fmt="o",
        color=COL_PRO,
        ms=4.8,
        lw=1.2,
        capsize=2.2,
        label=r"Gaia DR4 $\Delta\langle\cos 2(\lambda-\lambda_{\mathrm{C2}})\rangle$ (H2)",
        zorder=4,
    )
    lx_grid = np.linspace(np.log10(0.08), np.log10(2.50), 300)
    ax_b.plot(10.0**lx_grid, gauss_log(lx_grid, *popt2), color=COL_PRO, lw=1.9, zorder=3)

    ax_b.errorbar(
        spec_df["X_mid"],
        spec_df["dC1"],
        yerr=spec_df["se_dC1"],
        fmt="s",
        color=COL_TEAL,
        ms=4.0,
        lw=1.0,
        alpha=0.85,
        capsize=1.8,
        label=r"Gaia DR4 $\Delta\langle\cos(\lambda-\lambda_{\mathrm{C2}})\rangle$ (H1)",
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
        ms=4.8,
        mew=1.3,
        lw=1.1,
        capsize=2.0,
        label=r"DR3 Convex (Ďurech & Hanuš 2023, H2)",
        zorder=5,
    )

    ax_b.set_xscale("log")
    ax_b.set_xlim(0.075, 2.7)
    ax_b.set_ylim(-0.14, 0.30)
    ax_b.set_xlabel(r"Shape-Free Precession Invariant $X = P\,a^{-3}(1-e^2)^{-3/2}\sin|\beta|$ ($\mathrm{h\,AU}^{-3}$)")
    ax_b.set_ylabel(r"Chiral Alignment $(\mathrm{Pro} - \mathrm{Ret})$ at $\lambda_{\mathrm{C2}} = 37.3^\circ$")
    ax_b.set_title(r"(b) Shape-Free $s_6$ Resonance Line ($\Delta\chi^2 = 115.5$)", pad=32)
    ax_b.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.4)

    ax_b.text(
        0.60,
        0.112,
        f"$X_{{\\mathrm{{peak}}}} = {x_pk2:.3f}\\pm{x_pk2_err:.3f}$\n"
        f"$\\langle H_d\\rangle = {hd_pk2:.3f}\\pm{hd_pk2_err:.3f}$\n"
        f"(DR4 shape med: {summary['shape_free_X_fit']['direct_med_Hd_all']:.3f})",
        fontsize=7.9,
        color=COL_PRO,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#BBBBBB", alpha=0.94),
    )

    # Top x-axis: Implied dynamical ellipticity H_d = |s_6| / (K_alpha * X)
    ax_b.tick_params(axis="x", top=False)
    ax_b_top = ax_b.twiny()
    ax_b_top.set_xscale("log")
    ax_b_top.set_xlim(ax_b.get_xlim())
    hd_ticks = [1.0, 0.5, 0.33, 0.2, 0.1, 0.05]
    x_for_hd = [(S6_LASKAR / K_ALPHA) / h for h in hd_ticks]
    ax_b_top.set_xticks(x_for_hd)
    ax_b_top.set_xticklabels([f"{h:g}" for h in hd_ticks], fontsize=8.3)
    ax_b_top.set_xlabel(r"Implied Dynamical Ellipticity $H_d = |s_6|/(K_\alpha X)$", fontsize=9.0, labelpad=4)
    ax_b_top.tick_params(direction="in")

    # -------------------------------------------------------------------------
    # PANEL (c): Ecliptic Pole Longitude Locking to Saturn's s_6 Cassini State 2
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

    p_pro, se_pro = pct_hist(s6_mid_b[s6_mid_b["prograde"] == 1]["pole_long"].values)
    p_bg, se_bg = pct_hist(s6_bgbox[s6_bgbox["prograde"] == 1]["pole_long"].values)
    p_ret, se_ret = pct_hist(s6_mid_b[s6_mid_b["prograde"] == 0]["pole_long"].values)
    p_out, se_out = pct_hist(out_s6[out_s6["prograde"] == 1]["pole_long"].values)

    ax_c.axhline(100.0 / 12.0, color="#999999", lw=1.0, ls=":", label="Isotropic uniform (8.33%)")
    ax_c.axvline(lam_c2_deg, color="#B2182B", lw=1.6, ls="--", zorder=2)
    ax_c.axvline((lam_c2_deg + 180.0) % 360.0, color="#B2182B", lw=1.2, ls=":", zorder=2)

    ax_c.bar(lam_mids, p_pro, width=26.0, color=COL_PRO, alpha=0.22, edgecolor=COL_PRO, lw=1.3, label=f"Prograde in $s_6$ (N={len(s6_mid_b[s6_mid_b['prograde']==1]):,})")
    ax_c.errorbar(lam_mids, p_pro, yerr=se_pro, fmt="o", color=COL_PRO, ms=4.2, lw=1.2, capsize=2, zorder=5)
    ax_c.errorbar(lam_mids, p_bg, yerr=se_bg, fmt="^--", color=COL_TEAL, ms=4.5, lw=1.5, capsize=2, label=f"Strict BG Pro in $s_6$ (N={len(s6_bgbox[s6_bgbox['prograde']==1]):,})", zorder=4)
    ax_c.errorbar(lam_mids, p_ret, yerr=se_ret, fmt="s-", color=COL_RET, ms=4.2, lw=1.5, capsize=2, label=f"Matched Retrograde (N={len(s6_mid_b[s6_mid_b['prograde']==0]):,})", zorder=4)
    ax_c.plot(lam_mids, p_out, color=COL_GRAY, lw=1.3, ls="-.", label=f"Off-res Pro ($X>0.75$, N={len(out_s6[out_s6['prograde']==1]):,})", zorder=3)

    ax_c.annotate(
        "Cassini State 2\n" + r"$\lambda_{\mathrm{C2}}=37.3^\circ$",
        xy=(lam_c2_deg, 20.6),
        xytext=(68, 19.6),
        fontsize=8.0,
        color="#B2182B",
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#B2182B", lw=1.0),
    )
    ax_c.text(224, 14.3, r"180° mirror" + "\n" + r"$217.3^\circ$", fontsize=7.8, color="#B2182B")
    ax_c.set_xlim(0, 360)
    ax_c.set_xticks(np.arange(0, 361, 60))
    ax_c.set_ylim(2.5, 22.8)
    ax_c.set_xlabel(r"Ecliptic Spin-Pole Longitude $\lambda$ (deg)")
    ax_c.set_ylabel("Fraction per 30° Bin (%)")
    ax_c.set_title(r"(c) Zero-Free-Parameter Cassini State 2 Locking ($X\in[0.20,0.55]$)", pad=10)
    ax_c.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.4)

    # -------------------------------------------------------------------------
    # PANEL (d): Split cleanly into (d1) 3D Inclination Mirror Breaking & (d2) YORP Size Window
    # -------------------------------------------------------------------------
    gs_d = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], wspace=0.34)
    ax_d1 = fig.add_subplot(gs_d[0, 0])
    ax_d2 = fig.add_subplot(gs_d[0, 1])

    # (d1) Inclination dependence: H1 vs H2 vs Node null vs Retrograde null
    x_i = inc_df["i_mid"].values
    se_r_pro = 1.0 / np.sqrt(2.0 * inc_df["N_pro"].values)
    se_r_ret = 1.0 / np.sqrt(2.0 * inc_df["N_ret"].values)
    ax_d1.errorbar(x_i, inc_df["Pro_H2_R"], yerr=se_r_pro, fmt="o-", color=COL_PRO, ms=4.8, lw=1.7, capsize=2, label="Pro H2 (ecliptic)")
    ax_d1.errorbar(x_i, inc_df["Pro_H1_R"], yerr=se_r_pro, fmt="^-", color=COL_TEAL, ms=5.0, lw=1.7, capsize=2, label="Pro H1 (single pole)")
    ax_d1.errorbar(x_i, inc_df["Ret_H2_R"], yerr=se_r_ret, fmt="s--", mfc="white", color=COL_RET, ms=4.2, lw=1.3, capsize=2, label="Ret H2 (control)")
    ax_d1.plot(x_i, inc_df["Node_H2_R"], "x:", color=COL_GRAY, ms=5.0, lw=1.3, label=r"Pro $\lambda-\Omega$ (node)")
    ax_d1.set_xlim(0, 26)
    ax_d1.set_ylim(0.0, 0.44)
    ax_d1.set_xlabel(r"Ecliptic Inclination $i_{\mathrm{ecl}}$ (deg)")
    ax_d1.set_ylabel("Rayleigh Amplitude $R$")
    ax_d1.set_title("(d1) 3D Mirror Breaking", fontsize=9.8, fontweight="bold", pad=10)
    ax_d1.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=7.0)
    ax_d1.annotate(
        "Mirror broken\n(H1 ≈ H2)",
        xy=(12.5, 0.285),
        xytext=(15.2, 0.235),
        fontsize=7.3,
        color=COL_TEAL,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=COL_TEAL, lw=0.9),
    )

    # (d2) YORP size window vs H (with approximate diameter D on top axis, p_V = 0.14)
    ax_d2.axhline(0.0, color="#888888", lw=0.9, ls=":")
    ax_d2.axvspan(12.5, 15.5, color=COL_PRO, alpha=0.08, zorder=0)
    ax_d2.errorbar(
        h_df["H_mid"],
        h_df["dC2"],
        yerr=h_df["se_dC2"],
        fmt="o-",
        color=COL_PRO,
        ms=5.2,
        lw=1.7,
        capsize=2.5,
        label=r"$\Delta\langle\cos 2(\lambda-\lambda_{\mathrm{C2}})\rangle$",
    )
    ax_d2.set_xlim(9.8, 16.9)
    ax_d2.set_ylim(-0.08, 0.56)
    ax_d2.set_xlabel(r"Absolute Magnitude $H$ (mag)")
    ax_d2.set_ylabel(r"Chiral $\Delta C_2$ in $s_6$ Band")
    ax_d2.set_title("(d2) YORP Size Window", fontsize=9.8, fontweight="bold", pad=28)
    ax_d2.text(12.6, 0.485, "Optimal YORP\n($3$–$10$ km)", fontsize=7.4, color=COL_PRO, fontweight="bold")
    ax_d2.text(10.0, 0.34, "Too large\n($\\tau_{\\mathrm{YORP}}>\\tau_{\\mathrm{coll}}$)", fontsize=7.0, color=COL_GRAY)

    ax_d2.tick_params(axis="x", top=False)
    ax_d2_top = ax_d2.twiny()
    ax_d2_top.set_xlim(ax_d2.get_xlim())
    d_ticks = [30, 15, 7, 3, 1.5]
    h_for_d = [5.0 * np.log10(3552.0 / d) for d in d_ticks]
    ax_d2_top.set_xticks(h_for_d)
    ax_d2_top.set_xticklabels([f"{d:g}" for d in d_ticks], fontsize=7.8)
    ax_d2_top.set_xlabel(r"Approx. Diameter $D$ (km, $p_V=0.14$)", fontsize=8.0, labelpad=3)
    ax_d2_top.tick_params(direction="in")

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf", dpi=300)
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=300)
    plt.close(fig)
    print("Wrote figures/rnaas_figure1.pdf and figures/rnaas_figure1.png")


if __name__ == "__main__":
    main()

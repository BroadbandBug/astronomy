#!/usr/bin/env python3
"""
02_analyze_and_make_figure.py
-----------------------------
100% offline statistical verification, bootstrap red-team suite, empirically calibrated
dual-arm forward model, multi-epoch barycentric null test, kinematics v_GR audit,
and 4-panel publication figure generator for desi-dr1-fluxcalib-halpha-dipole.

Reads only the 7 vetted files in ./data/, writes ./data/summary_stats.json, and
renders ./figures/rnaas_figure1.{pdf,png}.
"""

import json
import os
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

C_KMS = 299792.458
W_HA = 6564.614
W_HB = 4862.683
W_HG = 4341.684
W_HD = 4102.892
W_HE = 3971.202

PROJ_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(PROJ_DIR, "data")
FIG_DIR = os.path.join(PROJ_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def fit_dipole_boot(df, ycol, n_boot=2000, seed=42, clip_sigma=4.0):
    sub = df.dropna(subset=[ycol, "nU", "nV", "nW"]).copy()
    if clip_sigma is not None:
        med = np.median(sub[ycol].values)
        mad = 1.4826 * np.median(np.abs(sub[ycol].values - med))
        sub = sub[np.abs(sub[ycol].values - med) < clip_sigma * max(mad, 5.0)]
    X = np.column_stack([np.ones(len(sub)), sub["nU"].values, sub["nV"].values, sub["nW"].values])
    y = sub[ycol].values
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n = len(sub)
    s2 = np.sum(resid ** 2) / (n - 4)
    cov = s2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    rng = np.random.default_rng(seed)
    b_boot = np.empty((n_boot, 4))
    for k in range(n_boot):
        ii = rng.integers(0, n, size=n)
        b_boot[k] = np.linalg.lstsq(X[ii], y[ii], rcond=None)[0]
    se_boot = b_boot.std(axis=0)
    vp = beta[1:]
    amp = float(np.linalg.norm(vp))
    l_pos = float(np.rad2deg(np.arctan2(vp[1], vp[0])) % 360.0)
    b_pos = float(np.rad2deg(np.arcsin(np.clip(vp[2] / max(amp, 1e-12), -1.0, 1.0))))
    t_dv = float(beta[2] / se[2])
    p_dv = float(2.0 * stats.t.sf(abs(t_dv), df=n - 4))
    return {
        "N": int(n),
        "c0": float(beta[0]),
        "se_c0": float(se[0]),
        "se_c0_boot": float(se_boot[0]),
        "cov_c0_dV": float(cov[0, 2]),
        "dU": float(beta[1]),
        "se_dU": float(se[1]),
        "dV": float(beta[2]),
        "se_dV": float(se[2]),
        "se_dV_boot": float(se_boot[2]),
        "z_dV": t_dv,
        "p_dV": p_dv,
        "dW": float(beta[3]),
        "se_dW": float(se[3]),
        "amp": amp,
        "l_pos_deg": l_pos,
        "b_pos_deg": b_pos,
    }


def stack_48_in_frame(fc48: pd.DataFrame, prefix: str, frame_col: str = "v_std_med", norm_shoulders: bool = False):
    v_cols = sorted([c for c in fc48.columns if c.startswith(prefix)], key=lambda s: int(s.split("_")[-1]))
    v_orig = np.array([int(c.split("_")[-1]) for c in v_cols], dtype=float)
    v_rel = np.arange(-300.0, 301.0, 10.0)
    rows = []
    for _, r in fc48.dropna(subset=[frame_col]).iterrows():
        prof = r[v_cols].values.astype(float)
        rows.append(np.interp(v_rel, v_orig - float(r[frame_col]), prof, left=np.nan, right=np.nan))
    stk = np.asarray(rows, dtype=float)
    med = np.nanmedian(stk, axis=0)
    if norm_shoulders:
        m_sh = (np.abs(v_rel) >= 150.0) & (np.abs(v_rel) <= 260.0)
        sh_val = float(np.nanmedian(med[m_sh]))
        med = med / sh_val
        stk_rel = stk / np.nanmedian(stk[:, m_sh], axis=1, keepdims=True)
    else:
        stk_rel = stk
    m_core = np.abs(v_rel) <= 30.0
    m_shld = (np.abs(v_rel) >= 150.0) & (np.abs(v_rel) <= 260.0)
    core_pct = float((med[v_rel == 0.0][0] / np.median(med[m_shld]) - 1.0) * 100.0)
    core_min_pct = float((np.min(med[m_core]) / np.median(med[m_shld]) - 1.0) * 100.0)

    rng = np.random.default_rng(42)
    b_dips = []
    n_p = len(stk_rel)
    for _ in range(1000):
        idx = rng.integers(0, n_p, size=n_p)
        bm = np.nanmedian(stk_rel[idx], axis=0)
        b_dips.append((bm[v_rel == 0.0][0] / np.median(bm[m_shld]) - 1.0) * 100.0)
    core_se = float(np.std(b_dips))
    return v_rel, np.nan_to_num(med, nan=1.0), core_pct, core_min_pct, core_se


def da_line_profile(w, w0, v_wd, A1, s1, A2, s2):
    w_c = w0 * (1.0 + v_wd / C_KMS)
    return 1.0 - A1 * np.exp(-0.5 * ((w - w_c) / s1) ** 2) - A2 * np.exp(-0.5 * ((w - w_c) / s2) ** 2)


def fit_huber_single(w, flux_obs, w0, params, delta=0.05):
    def loss(v):
        r = flux_obs - da_line_profile(w, w0, v, *params)
        ar = np.abs(r)
        return np.sum(np.where(ar <= delta, 0.5 * r ** 2, delta * (ar - 0.5 * delta)))
    return float(minimize_scalar(loss, bounds=(-350.0, 350.0), method="bounded").x)


def fit_huber_b_arm(w_list, f_list, w0_list, params, delta=0.05):
    def loss(v):
        res_all = np.concatenate([f - da_line_profile(w, w0, v, *params) for w, f, w0 in zip(w_list, f_list, w0_list)])
        ar = np.abs(res_all)
        return np.sum(np.where(ar <= delta, 0.5 * res_all ** 2, delta * (ar - 0.5 * delta)))
    return float(minimize_scalar(loss, bounds=(-350.0, 350.0), method="bounded").x)


def run_empirical_dual_arm_forward_model(v_rel, cr_ha, cr_hb, cr_hg, cr_hd, df12, da_df, fc48):
    """
    Empirically calibrated dual-arm (H-alpha vs B-arm H-beta..H-epsilon) forward model.
    Uses empirical double-Gaussian shapes from all 12 cframe WDs in df12 and empirical
    48-petal v_std-stacked craters, plus median shape + ha_A1 IQR sensitivity bracket.
    """
    m_da = np.abs(da_df["RV_B"] - da_df["RV_B"].median()) < 4.0 * max(
        1.4826 * np.abs(da_df["RV_B"] - da_df["RV_B"].median()).median(), 5.0
    )
    sl_vw = stats.linregress(da_df.loc[m_da, "nV"], da_df.loc[m_da, "RV_B"])
    sl_fc = stats.linregress(fc48["nV"], fc48["v_std_med"])

    w_ha = np.arange(W_HA - 20.0, W_HA + 20.0 + 0.1, 0.8)
    w_hb = np.arange(W_HB - 20.0, W_HB + 20.0 + 0.1, 0.8)
    w_hg = np.arange(W_HG - 20.0, W_HG + 20.0 + 0.1, 0.8)
    w_hd = np.arange(W_HD - 20.0, W_HD + 20.0 + 0.1, 0.8)
    w_he = np.arange(W_HE - 20.0, W_HE + 20.0 + 0.1, 0.8)
    w_b_list = [w_hb, w_hg, w_hd, w_he]
    w0_b_list = [W_HB, W_HG, W_HD, W_HE]

    vpix_a = C_KMS * (w_ha - W_HA) / W_HA
    vpix_b = [C_KMS * (w - w0) / w0 for w, w0 in zip(w_b_list, w0_b_list)]

    nv_grid = np.linspace(-0.85, 0.85, 35)
    dv_grid = np.linspace(-260.0, 280.0, 55)

    def eval_shape(pa, pb):
        # Dispersion curve vs dv = v_WD - v_crater (for R-arm H-alpha)
        ca_0 = np.interp(vpix_a, v_rel, cr_ha, left=1.0, right=1.0)
        disp_curve = []
        for dv in dv_grid:
            fa0 = da_line_profile(w_ha, W_HA, dv, *pa) / ca_0
            disp_curve.append(fit_huber_single(w_ha, fa0, W_HA, pa) - dv)

        # Sky-dipole curve vs nV
        dR, dB = [], []
        for nv in nv_grid:
            v_wd = sl_vw.intercept + sl_vw.slope * nv
            v_cr = sl_fc.intercept + sl_fc.slope * nv
            ca = np.interp(vpix_a - v_cr, v_rel, cr_ha, left=1.0, right=1.0)
            cb = np.interp(vpix_b[0] - v_cr, v_rel, cr_hb, left=1.0, right=1.0)
            cg = np.interp(vpix_b[1] - v_cr, v_rel, cr_hg, left=1.0, right=1.0)
            cd = np.interp(vpix_b[2] - v_cr, v_rel, cr_hd, left=1.0, right=1.0)

            fa = da_line_profile(w_ha, W_HA, v_wd, *pa) / ca
            dR.append(fit_huber_single(w_ha, fa, W_HA, pa) - v_wd)

            f_b_list = [
                da_line_profile(w_hb, W_HB, v_wd, *pb) / cb,
                da_line_profile(w_hg, W_HG, v_wd, *pb) / cg,
                da_line_profile(w_hd, W_HD, v_wd, *pb) / cd,
                da_line_profile(w_he, W_HE, v_wd, *pb),
            ]
            dB.append(fit_huber_b_arm(w_b_list, f_b_list, w0_b_list, pb) - v_wd)

        dR = np.asarray(dR, dtype=float)
        dB = np.asarray(dB, dtype=float)
        dNet = dR - dB
        sr = stats.linregress(nv_grid, dR)
        sb = stats.linregress(nv_grid, dB)
        sn = stats.linregress(nv_grid, dNet)
        return {
            "disp": np.asarray(disp_curve, dtype=float),
            "dR": dR,
            "dB": dB,
            "dNet": dNet,
            "R_c0": float(sr.intercept),
            "R_dV": float(sr.slope),
            "B_c0": float(sb.intercept),
            "B_dV": float(sb.slope),
            "net_c0": float(sn.intercept),
            "net_dV": float(sn.slope),
        }

    # Evaluate across all 12 empirically measured DESI WDs in df12
    ind_runs = []
    for _, row in df12.iterrows():
        pa = (float(row["ha_A1"]), float(row["ha_s1"]), float(row["ha_A2"]), float(row["ha_s2"]))
        pb = (float(row["hb_A1"]), float(row["hb_s1"]), float(row["hb_A2"]), float(row["hb_s2"]))
        ind_runs.append(eval_shape(pa, pb))

    disp_mat = np.array([r["disp"] for r in ind_runs])
    net_mat = np.array([r["dNet"] for r in ind_runs])
    r_mat = np.array([r["dR"] for r in ind_runs])
    b_mat = np.array([r["dB"] for r in ind_runs])

    # Median-parameter model + A_core IQR sensitivity bracket
    pa_med = (float(df12["ha_A1"].median()), float(df12["ha_s1"].median()), float(df12["ha_A2"].median()), float(df12["ha_s2"].median()))
    pb_med = (float(df12["hb_A1"].median()), float(df12["hb_s1"].median()), float(df12["hb_A2"].median()), float(df12["hb_s2"].median()))
    pa_q25 = (float(df12["ha_A1"].quantile(0.25)), pa_med[1], pa_med[2], pa_med[3])
    pa_q75 = (float(df12["ha_A1"].quantile(0.75)), pa_med[1], pa_med[2], pa_med[3])

    med_shape = eval_shape(pa_med, pb_med)
    q25_shape = eval_shape(pa_q25, pb_med)
    q75_shape = eval_shape(pa_q75, pb_med)

    return {
        "dv_grid": dv_grid,
        "nv_grid": nv_grid,
        "v_wd_trend_c0": float(sl_vw.intercept),
        "v_wd_trend_dV": float(sl_vw.slope),
        "v_std_trend_c0": float(sl_fc.intercept),
        "v_std_trend_dV": float(sl_fc.slope),
        "disp_med12": np.median(disp_mat, axis=0),
        "disp_q25_12": np.percentile(disp_mat, 25, axis=0),
        "disp_q75_12": np.percentile(disp_mat, 75, axis=0),
        "net_med12": np.median(net_mat, axis=0),
        "net_q25_12": np.percentile(net_mat, 25, axis=0),
        "net_q75_12": np.percentile(net_mat, 75, axis=0),
        "dR_med12": np.median(r_mat, axis=0),
        "dB_med12": np.median(b_mat, axis=0),
        "R_dV_med12": float(np.median([r["R_dV"] for r in ind_runs])),
        "R_dV_iqr12": [float(np.percentile([r["R_dV"] for r in ind_runs], 25)), float(np.percentile([r["R_dV"] for r in ind_runs], 75))],
        "R_c0_med12": float(np.median([r["R_c0"] for r in ind_runs])),
        "B_dV_med12": float(np.median([r["B_dV"] for r in ind_runs])),
        "B_dV_iqr12": [float(np.percentile([r["B_dV"] for r in ind_runs], 25)), float(np.percentile([r["B_dV"] for r in ind_runs], 75))],
        "B_c0_med12": float(np.median([r["B_c0"] for r in ind_runs])),
        "net_dV_med12": float(np.median([r["net_dV"] for r in ind_runs])),
        "net_dV_iqr12": [float(np.percentile([r["net_dV"] for r in ind_runs], 25)), float(np.percentile([r["net_dV"] for r in ind_runs], 75))],
        "net_c0_med12": float(np.median([r["net_c0"] for r in ind_runs])),
        "net_c0_iqr12": [float(np.percentile([r["net_c0"] for r in ind_runs], 25)), float(np.percentile([r["net_c0"] for r in ind_runs], 75))],
        "med_param_R_dV": med_shape["R_dV"],
        "med_param_B_dV": med_shape["B_dV"],
        "med_param_net_dV": med_shape["net_dV"],
        "med_param_net_c0": med_shape["net_c0"],
        "A1_iqr_net_dV": [q75_shape["net_dV"], q25_shape["net_dV"]],
        "A1_iqr_R_dV": [q75_shape["R_dV"], q25_shape["R_dV"]],
    }


def main():
    # Load all 7 vetted offline tables
    fc48 = pd.read_csv(os.path.join(DATA_DIR, "fluxcalib_sky_audit_48petals.csv"))
    df12 = pd.read_csv(os.path.join(DATA_DIR, "cframe_12petal_stdstar_and_wd_audit.csv"))
    exgal = pd.read_csv(os.path.join(DATA_DIR, "exgal_stack_profiles.csv"))
    wdrv = pd.read_csv(os.path.join(DATA_DIR, "desi_wd_rv_dipole_sample.csv.gz"))
    multi = pd.read_csv(os.path.join(DATA_DIR, "desi_wd_multiepoch_bary_audit.csv.gz"))
    wdms = pd.read_csv(os.path.join(DATA_DIR, "desi_wd_x_gaiadr4_wdms.csv"))
    kin = pd.read_csv(os.path.join(DATA_DIR, "desi_kinematics_vgr_audit.csv.gz"))

    assert exgal["actual_sframe"].all(), "Expected 100% genuine pre-calibration sframe profiles!"
    assert wdms["sep_arcsec"].notna().all() and wdms["sep_AU"].notna().all(), "Unexpected NaNs in sep_arcsec/sep_AU!"

    summary = {}

    # 1. All-sky 48-petal FLUXCALIB-r & FLUXCALIB-b audit
    fc_dip = fit_dipole_boot(fc48, "v_cent", n_boot=2000, clip_sigma=None)
    vp_fc = -np.array([fc_dip["dU"], fc_dip["dV"], fc_dip["dW"]])
    fc_l = float(np.rad2deg(np.arctan2(vp_fc[1], vp_fc[0])) % 360.0)
    fc_b = float(np.rad2deg(np.arcsin(vp_fc[2] / np.linalg.norm(vp_fc))))

    sl_bright = stats.linregress(fc48[fc48["PROGRAM"] == "bright"]["nV"], fc48[fc48["PROGRAM"] == "bright"]["v_cent"])
    sl_dark = stats.linregress(fc48[fc48["PROGRAM"] == "dark"]["nV"], fc48[fc48["PROGRAM"] == "dark"]["v_cent"])
    z_bd_fc = (sl_dark.slope - sl_bright.slope) / np.sqrt(sl_dark.stderr ** 2 + sl_bright.stderr ** 2)
    p_bd_fc = 2.0 * stats.norm.sf(abs(z_bd_fc))

    r_sv48, p_sv48 = stats.pearsonr(fc48["v_std_med"], fc48["v_cent"])
    sl_sv48 = stats.linregress(fc48["v_std_med"], fc48["v_cent"])
    v_diff48 = fc48["v_cent"] - fc48["v_std_med"]

    # Air-mass & barycentric checks (raw and controlling for nV)
    sl_vc_nv = stats.linregress(fc48["nV"], fc48["v_cent"])
    res_vc_nv = fc48["v_cent"] - (sl_vc_nv.intercept + sl_vc_nv.slope * fc48["nV"])
    sl_dp_nv = stats.linregress(fc48["nV"], fc48["dip_pct"])
    res_dp_nv = fc48["dip_pct"] - (sl_dp_nv.intercept + sl_dp_nv.slope * fc48["nV"])
    r_air_vc_res, p_air_vc_res = stats.pearsonr(res_vc_nv, fc48["airmass"])
    r_vb_vc_res, p_vb_vc_res = stats.pearsonr(res_vc_nv, fc48["v_bary"])
    r_air_dp_res, p_air_dp_res = stats.pearsonr(res_dp_nv, fc48["airmass"])
    r_vb_dp_res, p_vb_dp_res = stats.pearsonr(res_dp_nv, fc48["v_bary"])

    # Stack all 48 petals in v_std_med rest frame across Ha, Hb, Hg, Hd
    v_rel, cr_ha_vstd, ha_vstd_core, ha_vstd_min, ha_vstd_se = stack_48_in_frame(fc48, "hf_", "v_std_med", norm_shoulders=False)
    _, cr_hb_vstd, hb_vstd_core, hb_vstd_min, hb_vstd_se = stack_48_in_frame(fc48, "hb_hf_", "v_std_med", norm_shoulders=True)
    _, cr_hg_vstd, hg_vstd_core, hg_vstd_min, hg_vstd_se = stack_48_in_frame(fc48, "hg_hf_", "v_std_med", norm_shoulders=True)
    _, cr_hd_vstd, hd_vstd_core, hd_vstd_min, hd_vstd_se = stack_48_in_frame(fc48, "hd_hf_", "v_std_med", norm_shoulders=True)

    summary["fluxcalib_48petals"] = {
        "N_petals": int(len(fc48)),
        "N_std_min": int(fc48["N_std"].min()),
        "N_std_med": float(fc48["N_std"].median()),
        "N_std_iqr": [float(fc48["N_std"].quantile(0.25)), float(fc48["N_std"].quantile(0.75))],
        "N_std_max": int(fc48["N_std"].max()),
        "std_teff_med": float(fc48["std_teff_med"].median()),
        "n_below_minus5pct": int((fc48["dip_pct"] < -5.0).sum()),
        "med_dip_pct": float(fc48["dip_pct"].median()),
        "iqr_dip_pct": [float(fc48["dip_pct"].quantile(0.25)), float(fc48["dip_pct"].quantile(0.75))],
        "med_ew_fake_A": float(fc48["ew_fake_A"].median()),
        "iqr_ew_fake_A": [float(fc48["ew_fake_A"].quantile(0.25)), float(fc48["ew_fake_A"].quantile(0.75))],
        "med_ctrl_6440_pct": float(fc48["ctrl_6440_pct"].median()),
        "med_ctrl_6440_ew_A": float(fc48["ctrl_6440_ew_A"].median()),
        "med_ctrl_6630_pct": float(fc48["ctrl_6630_pct"].median()),
        "med_ctrl_6630_ew_A": float(fc48["ctrl_6630_ew_A"].median()),
        "med_hei5876_pct": float(fc48["hei5876_dip_pct"].median()),
        "med_hei5876_ew_A": float(fc48["hei5876_ew_A"].median()),
        "r_vstd_vcent_48": float(r_sv48),
        "p_vstd_vcent_48": float(p_sv48),
        "slope_vcent_vstd_48": float(sl_sv48.slope),
        "med_vcent_minus_vstd": float(v_diff48.median()),
        "mean_vcent_minus_vstd": float(v_diff48.mean()),
        "dipole": fc_dip,
        "rot_axis_l_deg": fc_l,
        "rot_axis_b_deg": fc_b,
        "bright_slope": float(sl_bright.slope),
        "bright_se": float(sl_bright.stderr),
        "bright_r": float(sl_bright.rvalue),
        "bright_p": float(sl_bright.pvalue),
        "dark_slope": float(sl_dark.slope),
        "dark_se": float(sl_dark.stderr),
        "dark_r": float(sl_dark.rvalue),
        "dark_p": float(sl_dark.pvalue),
        "dark_vs_bright_z": float(z_bd_fc),
        "dark_vs_bright_p": float(p_bd_fc),
        "r_airmass_vcent_resid": float(r_air_vc_res),
        "p_airmass_vcent_resid": float(p_air_vc_res),
        "r_vbary_vcent_resid": float(r_vb_vc_res),
        "p_vbary_vcent_resid": float(p_vb_vc_res),
        "r_airmass_dip_resid": float(r_air_dp_res),
        "p_airmass_dip_resid": float(p_air_dp_res),
        "r_vbary_dip_resid": float(r_vb_dp_res),
        "p_vbary_dip_resid": float(p_vb_dp_res),
        "vstd_stack_ha_core_pct": ha_vstd_core,
        "vstd_stack_ha_min_pct": ha_vstd_min,
        "vstd_stack_ha_se_pct": ha_vstd_se,
        "vstd_stack_hb_core_pct": hb_vstd_core,
        "vstd_stack_hb_min_pct": hb_vstd_min,
        "vstd_stack_hb_se_pct": hb_vstd_se,
        "vstd_stack_hg_core_pct": hg_vstd_core,
        "vstd_stack_hg_se_pct": hg_vstd_se,
        "vstd_stack_hd_core_pct": hd_vstd_core,
        "vstd_stack_hd_se_pct": hd_vstd_se,
    }

    # 2. 12-petal deep STDSTAR + dual-arm cframe de-artifacting audit
    r_sv12, p_sv12 = stats.pearsonr(df12["v_std"], df12["v_crater"])
    r_nv12, p_nv12 = stats.pearsonr(df12["nV"], df12["v_crater"])
    sl_dha = stats.linregress(df12["nV"], df12["dHa_cal"])
    sl_dhb = stats.linregress(df12["nV"], df12["dHb_cal"])
    emp_shapes = {}
    for c in ["ha_A1", "ha_s1", "ha_A2", "ha_s2", "hb_A1", "hb_s1", "hb_A2", "hb_s2"]:
        emp_shapes[c] = {
            "med": float(df12[c].median()),
            "q25": float(df12[c].quantile(0.25)),
            "q75": float(df12[c].quantile(0.75)),
        }
    summary["deep_12petals"] = {
        "N": int(len(df12)),
        "mean_dip_pct": float(df12["dip_pct"].mean()),
        "mean_ew_fake_A": float(df12["ew_fake_A"].mean()),
        "r_vstd_vcrater": float(r_sv12),
        "p_vstd_vcrater": float(p_sv12),
        "r_nV_vcrater": float(r_nv12),
        "p_nV_vcrater": float(p_nv12),
        "dHa_slope_nV": float(sl_dha.slope),
        "dHa_se_nV": float(sl_dha.stderr),
        "dHa_r_nV": float(sl_dha.rvalue),
        "dHa_p_nV": float(sl_dha.pvalue),
        "dHb_mean": float(df12["dHb_cal"].mean()),
        "dHb_med": float(df12["dHb_cal"].median()),
        "dHb_slope_nV": float(sl_dhb.slope),
        "dHb_se_nV": float(sl_dhb.stderr),
        "dHb_r_nV": float(sl_dhb.rvalue),
        "dHb_p_nV": float(sl_dhb.pvalue),
        "empirical_wd_shapes": emp_shapes,
    }

    # 3. Extragalactic stacks (matched to |v_kms| <= 235 km/s display window)
    ex_sum = {}
    for lbl, g in exgal.groupby("label"):
        gw = g[g["v_kms"].abs() <= 235.0].sort_values("v_kms").reset_index(drop=True)
        ew_s = float(np.trapezoid(gw["sframe_med_pct"].values / 100.0, gw["wave_A"].values))
        ew_c = float(np.trapezoid(gw["cframe_med_pct"].values / 100.0, gw["wave_A"].values))
        ew_p = float(np.trapezoid(gw["fluxcalib_pred_pct"].values / 100.0, gw["wave_A"].values))
        imax = int(np.argmax(gw["cframe_med_pct"].values))
        ipred = int(np.argmax(gw["fluxcalib_pred_pct"].values))
        pk_c = float(gw["cframe_med_pct"].iloc[imax])
        se_c = float(gw["cframe_se_pct"].iloc[imax])
        pk_s = float(gw["sframe_med_pct"].iloc[imax])
        se_s = float(gw["sframe_se_pct"].iloc[imax])
        c_pr = float(gw["cframe_med_pct"].iloc[ipred])
        c_pr_se = float(gw["cframe_se_pct"].iloc[ipred])
        s_pr = float(gw["sframe_med_pct"].iloc[ipred])
        s_pr_se = float(gw["sframe_se_pct"].iloc[ipred])
        ex_sum[lbl] = {
            "EXPOSURE": int(gw["EXPOSURE"].iloc[0]),
            "petal": int(gw["petal"].iloc[0]),
            "nV": float(gw["nV"].iloc[0]),
            "N_std": int(gw["N_std"].iloc[0]),
            "N_exgal": int(gw["N_exgal"].iloc[0]),
            "actual_sframe": bool(gw["actual_sframe"].iloc[0]),
            "pk_v_kms": float(gw["v_kms"].iloc[imax]),
            "cframe_pk_pct": pk_c,
            "cframe_pk_se_pct": se_c,
            "cframe_pk_z": float(pk_c / se_c),
            "sframe_at_pk_pct": pk_s,
            "sframe_at_pk_se_pct": se_s,
            "sframe_at_pk_z": float(pk_s / se_s),
            "pred_pk_v_kms": float(gw["v_kms"].iloc[ipred]),
            "fluxcalib_pred_pk_pct": float(gw["fluxcalib_pred_pct"].iloc[ipred]),
            "cframe_at_pred_pk_pct": c_pr,
            "cframe_at_pred_pk_se_pct": c_pr_se,
            "cframe_at_pred_pk_z": float(c_pr / c_pr_se),
            "sframe_at_pred_pk_pct": s_pr,
            "sframe_at_pred_pk_se_pct": s_pr_se,
            "delta_cframe_minus_sframe_at_pred_pk_pct": float(c_pr - s_pr),
            "sframe_EW_A": ew_s,
            "cframe_EW_A": ew_c,
            "delta_EW_A": float(ew_c - ew_s),
            "fluxcalib_pred_EW_A": ew_p,
        }
    summary["exgal_stacks"] = ex_sum

    # 4. DESI DR1 WD dipole & clean red-team splits
    wdrv["dRB"] = wdrv["RV_R"] - wdrv["RV_B"]
    wdrv["dRB_spec"] = wdrv["RV_R_spec"] - wdrv["RV_B_spec"]
    da = wdrv[wdrv["specType"] == "DA"].copy()
    db = wdrv[wdrv["specType"] == "DB"].copy()
    dba = wdrv[wdrv["specType"] == "DBA"].copy()
    da_gold = da[
        (da["primary"] == True)
        & (da["specType_confidence"] > 0.8)
        & (da["fluxContamination_DESI"] < 0.01)
        & (da["pwd_DESI"] > 0.9)
    ].copy()

    wd_tests = {
        "frac_DA_mixed_program": float((da["PROGRAM"] == "mixed").mean()),
        "n_DA_mixed_program": int((da["PROGRAM"] == "mixed").sum()),
        "frac_DA_mixed_survey": float((da["SURVEY"] == "mixed").mean()),
        "n_DA_mixed_survey": int((da["SURVEY"] == "mixed").sum()),
        "DA_full": fit_dipole_boot(da, "dRB"),
        "DA_full_unclipped": fit_dipole_boot(da, "dRB", clip_sigma=None),
        "DA_gold": fit_dipole_boot(da_gold, "dRB"),
        "DA_main_pure": fit_dipole_boot(da[da["SURVEY"] == "main"], "dRB"),
        "DA_spec_only": fit_dipole_boot(da, "dRB_spec"),
        "DA_high_SN60": fit_dipole_boot(da[da["SN_R"] >= 60], "dRB"),
        "DA_NGC": fit_dipole_boot(da[da["b_deg"] > 20], "dRB"),
        "DA_SGC": fit_dipole_boot(da[da["b_deg"] < -20], "dRB"),
        "DA_high_lat45": fit_dipole_boot(da[da["b_deg"].abs() > 45], "dRB"),
        "DA_low_lat25": fit_dipole_boot(da[da["b_deg"].abs() <= 25], "dRB"),
        "DA_bright_pure": fit_dipole_boot(da[da["PROGRAM"] == "bright"], "dRB"),
        "DA_dark_pure": fit_dipole_boot(da[da["PROGRAM"] == "dark"], "dRB"),
        "DA_mixed_program": fit_dipole_boot(da[da["PROGRAM"] == "mixed"], "dRB"),
        "DA_hot_14_25kK": fit_dipole_boot(da[da["TEFF"].between(14000, 25000)], "dRB"),
        "DA_vhot_25_45kK": fit_dipole_boot(da[da["TEFF"].between(25000, 45000)], "dRB"),
        "DA_cool_5p5_9p5kK": fit_dipole_boot(da[da["TEFF"].between(5500, 9500)], "dRB"),
        "DB_pure_He": fit_dipole_boot(db, "dRB"),
        "DB_pure_He_unclipped": fit_dipole_boot(db, "dRB", clip_sigma=None),
        "DB_hot_18kK": fit_dipole_boot(db[db["TEFF"] >= 18000], "dRB"),
        "DBA_mixed_HeH": fit_dipole_boot(dba, "dRB"),
        "DA_RV_B": fit_dipole_boot(da, "RV_B"),
        "DA_RV_R": fit_dipole_boot(da, "RV_R"),
        "DA_RV_cat": fit_dipole_boot(da, "RV"),
    }

    def diff_zp(k1, k2, field="dV"):
        a, b = wd_tests[k1], wd_tests[k2]
        se_k = "se_" + field
        z = float((a[field] - b[field]) / np.sqrt(a[se_k] ** 2 + b[se_k] ** 2))
        p = float(2.0 * stats.norm.sf(abs(z)))
        return z, p

    wd_tests["DA_vs_DB_dV_z"], wd_tests["DA_vs_DB_dV_p"] = diff_zp("DA_full", "DB_pure_He")
    wd_tests["dark_vs_bright_dV_z"], wd_tests["dark_vs_bright_dV_p"] = diff_zp("DA_dark_pure", "DA_bright_pure")
    wd_tests["low_vs_high_lat_dV_z"], wd_tests["low_vs_high_lat_dV_p"] = diff_zp("DA_low_lat25", "DA_high_lat45")
    wd_tests["NGC_vs_SGC_dV_z"], wd_tests["NGC_vs_SGC_dV_p"] = diff_zp("DA_NGC", "DA_SGC")
    wd_tests["cool_vs_hot_c0_delta"] = float(wd_tests["DA_cool_5p5_9p5kK"]["c0"] - wd_tests["DA_hot_14_25kK"]["c0"])
    wd_tests["cool_vs_hot_c0_z"], wd_tests["cool_vs_hot_c0_p"] = diff_zp("DA_cool_5p5_9p5kK", "DA_hot_14_25kK", field="c0")
    summary["wd_dipole_tests"] = wd_tests

    # 5. Reproducible multi-epoch barycentric null test (with star-clustered bootstrap)
    multi["dRB"] = multi["RV_R"] - multi["RV_B"]

    def run_bary_null(df_m, ptp_min=0.0, seed=42):
        ptp = df_m.groupby("WDJname")["v_bary"].transform(lambda s: s.max() - s.min())
        sub = df_m[ptp >= ptp_min].copy()
        sub["dv_b"] = sub["v_bary"] - sub.groupby("WDJname")["v_bary"].transform("mean")
        sub["dd_rb"] = sub["dRB"] - sub.groupby("WDJname")["dRB"].transform("mean")
        sl_raw = stats.linregress(sub["dv_b"], sub["dd_rb"])

        # Star-clustered bootstrap on raw within-star demeaned data
        stars = sub["WDJname"].unique()
        grouped = [g[["dv_b", "dd_rb"]].values for _, g in sub.groupby("WDJname")]
        rng = np.random.default_rng(seed)
        boots = []
        n_st = len(grouped)
        for _ in range(1000):
            ii = rng.integers(0, n_st, size=n_st)
            arr = np.vstack([grouped[idx] for idx in ii])
            dx = arr[:, 0]
            dy = arr[:, 1]
            boots.append(np.dot(dx, dy) / np.dot(dx, dx))
        se_clust = float(np.std(boots))
        z_clust = float(sl_raw.slope / se_clust)
        p_clust = float(2.0 * stats.norm.sf(abs(z_clust)))

        mad = 1.4826 * np.median(np.abs(sub["dd_rb"] - sub["dd_rb"].median()))
        sub_c = sub[np.abs(sub["dd_rb"]) < 4.0 * max(mad, 5.0)]
        sl_clip = stats.linregress(sub_c["dv_b"], sub_c["dd_rb"])
        return {
            "N_stars": int(len(stars)),
            "N_exp": int(len(sub)),
            "slope_ols": float(sl_raw.slope),
            "se_ols": float(sl_raw.stderr),
            "p_ols": float(sl_raw.pvalue),
            "se_cluster_boot": se_clust,
            "z_cluster": z_clust,
            "p_cluster": p_clust,
            "slope_4sig_clipped": float(sl_clip.slope),
            "se_4sig_clipped": float(sl_clip.stderr),
            "p_4sig_clipped": float(sl_clip.pvalue),
        }

    summary["multiepoch_bary_null"] = {
        "all_nexp_ge2": run_bary_null(multi, 0.0),
        "ptp_vbary_ge10": run_bary_null(multi, 10.0),
    }

    # 6. Independent Gaia DR4 WD+MS ground truth
    w_clean = wdms[
        (wdms["RV_B_error"] > 0)
        & (wdms["RV_B_error"] < 30)
        & (wdms["RV_R_error"] < 30)
        & (wdms["err_B"].abs() < 100)
        & (wdms["err_R"].abs() < 100)
    ].copy()
    w_clean["dRB"] = w_clean["RV_R"] - w_clean["RV_B"]
    w_sep3 = w_clean[w_clean["sep_arcsec"] >= 3.0].copy()
    w_rc = w_clean[w_clean["Rchance"] < 0.01].copy()
    w_cool = w_clean[w_clean["TEFF"] < 9500].copy()
    w_warm = w_clean[w_clean["TEFF"] >= 9500].copy()

    summary["gaia_dr4_wdms"] = {
        "N_total_table": int(len(wdms)),
        "N_w_clean": int(len(w_clean)),
        "N_sep_ge3": int(len(w_sep3)),
        "err_B": fit_dipole_boot(w_clean, "err_B"),
        "err_R": fit_dipole_boot(w_clean, "err_R"),
        "err_cat": fit_dipole_boot(w_clean, "err_cat"),
        "dRB": fit_dipole_boot(w_clean, "dRB"),
        "sep_ge3_err_R": fit_dipole_boot(w_sep3, "err_R"),
        "sep_ge3_err_B": fit_dipole_boot(w_sep3, "err_B"),
        "sep_ge3_err_cat": fit_dipole_boot(w_sep3, "err_cat"),
        "Rchance_lt0p01_err_R": fit_dipole_boot(w_rc, "err_R"),
        "cool_lt9p5kK_err_R": fit_dipole_boot(w_cool, "err_R"),
        "cool_lt9p5kK_err_B": fit_dipole_boot(w_cool, "err_B"),
        "warm_ge9p5kK_err_R": fit_dipole_boot(w_warm, "err_R"),
        "warm_ge9p5kK_err_B": fit_dipole_boot(w_warm, "err_B"),
    }

    w_disp = wdms[wdms["err_R"].abs() < 80].copy()
    w_disp["v_true"] = w_disp["ms_rv"] + w_disp["v_GR"]
    w_disp["dv_true"] = w_disp["v_true"] - (fc_dip["c0"] + fc_dip["dV"] * w_disp["nV"])

    # 7. Empirically calibrated dual-arm (H-alpha + B-arm) forward model
    fm = run_empirical_dual_arm_forward_model(v_rel, cr_ha_vstd, cr_hb_vstd, cr_hg_vstd, cr_hd_vstd, df12, da, fc48)
    summary["forward_model"] = {
        "v_wd_trend_c0": fm["v_wd_trend_c0"],
        "v_wd_trend_dV": fm["v_wd_trend_dV"],
        "R_dV_med12": fm["R_dV_med12"],
        "R_dV_iqr12": fm["R_dV_iqr12"],
        "R_c0_med12": fm["R_c0_med12"],
        "B_dV_med12": fm["B_dV_med12"],
        "B_dV_iqr12": fm["B_dV_iqr12"],
        "B_c0_med12": fm["B_c0_med12"],
        "net_dV_med12": fm["net_dV_med12"],
        "net_dV_iqr12": fm["net_dV_iqr12"],
        "net_c0_med12": fm["net_c0_med12"],
        "net_c0_iqr12": fm["net_c0_iqr12"],
        "med_param_R_dV": fm["med_param_R_dV"],
        "med_param_B_dV": fm["med_param_B_dV"],
        "med_param_net_dV": fm["med_param_net_dV"],
        "med_param_net_c0": fm["med_param_net_c0"],
        "A1_iqr_net_dV": fm["A1_iqr_net_dV"],
        "A1_iqr_R_dV": fm["A1_iqr_R_dV"],
    }

    # 8. DESI_DR1_kinematics v_GR audit (non-tautological vrad_kin - RV vs v_GR)
    diff_rad = kin["vrad_kin"] - kin["RV"]
    sl_diff = stats.linregress(kin["v_GR"], diff_rad)
    um = kin[(kin["mass"] > 1.0) & (kin["RV_error"] < 30)].copy()
    norm_m = kin[(kin["mass"].between(0.8, 1.0)) & (kin["RV_error"] < 30)].copy()
    all30 = kin[kin["RV_error"] < 30].copy()
    um_ph = um[um["pHalo"] > 0.5]
    summary["kinematics_vgr_audit"] = {
        "N_DA": int(len(kin)),
        "med_vrad_minus_RV": float(diff_rad.median()),
        "iqr_vrad_minus_RV": float(diff_rad.quantile(0.75) - diff_rad.quantile(0.25)),
        "slope_diff_on_vGR": float(sl_diff.slope),
        "se_slope_diff_on_vGR": float(sl_diff.stderr),
        "p_slope_diff_on_vGR": float(sl_diff.pvalue),
        "unsubtracted_frac": float(1.0 + sl_diff.slope),
        "expected_slope_if_subtracted": -1.0,
        "N_ultramassive_Mgt1": int(len(um)),
        "um_med_speed_pub": float(um["speed_pub"].median()),
        "um_med_speed_corr": float(um["speed_corr"].median()),
        "um_frac_gt100_pub": float((um["speed_pub"] > 100).mean()),
        "um_frac_gt100_corr": float((um["speed_corr"] > 100).mean()),
        "um_n_pHalo_gt0p5": int(len(um_ph)),
        "um_frac_pHalo_gt0p5": float((um["pHalo"] > 0.5).mean()),
        "um_pHalo_speed_pub_range": [float(um_ph["speed_pub"].min()), float(um_ph["speed_pub"].max())],
        "um_pHalo_speed_corr_range": [float(um_ph["speed_corr"].min()), float(um_ph["speed_corr"].max())],
        "m0p8_1p0_n": int(len(norm_m)),
        "m0p8_1p0_n_pHalo_gt0p5": int((norm_m["pHalo"] > 0.5).sum()),
        "m0p8_1p0_frac_pHalo_gt0p5": float((norm_m["pHalo"] > 0.5).mean()),
        "all_DA_rv30_n": int(len(all30)),
        "all_DA_rv30_n_pHalo_gt0p5": int((all30["pHalo"] > 0.5).sum()),
        "all_DA_rv30_frac_pHalo_gt0p5": float((all30["pHalo"] > 0.5).mean()),
    }

    with open(os.path.join(DATA_DIR, "summary_stats.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print("Wrote data/summary_stats.json successfully.")
    print(f"  48-petal Ha: {summary['fluxcalib_48petals']['n_below_minus5pct']}/48 < -5%, med={summary['fluxcalib_48petals']['med_dip_pct']:.2f}%, signed EW=+{summary['fluxcalib_48petals']['med_ew_fake_A']:.3f}A, dV={fc_dip['dV']:+.1f}±{fc_dip['se_dV']:.1f} ({fc_dip['z_dV']:+.1f}s)")
    print(f"  48-petal v_std stacks: Ha={ha_vstd_core:+.2f}%, Hb={hb_vstd_core:+.2f}%, Hg={hg_vstd_core:+.2f}%, Hd={hd_vstd_core:+.2f}%")
    print(f"  DA full (N={wd_tests['DA_full']['N']}): dV={wd_tests['DA_full']['dV']:+.2f}±{wd_tests['DA_full']['se_dV']:.2f} ({wd_tests['DA_full']['z_dV']:+.1f}s) | DB: {wd_tests['DB_pure_He']['dV']:+.2f}±{wd_tests['DB_pure_He']['se_dV']:.2f} ({wd_tests['DB_pure_He']['z_dV']:+.1f}s) | DA-DB: {wd_tests['DA_vs_DB_dV_z']:+.1f}s")
    print(f"  Multi-epoch null (ptp>=10): {summary['multiepoch_bary_null']['ptp_vbary_ge10']['slope_ols']:+.4f}±{summary['multiepoch_bary_null']['ptp_vbary_ge10']['se_cluster_boot']:.4f} (p={summary['multiepoch_bary_null']['ptp_vbary_ge10']['p_cluster']:.2f})")
    print(f"  Gaia WD+MS (N={len(w_clean)}, sep>=3: {len(w_sep3)}): err_R dV={summary['gaia_dr4_wdms']['err_R']['dV']:+.2f}±{summary['gaia_dr4_wdms']['err_R']['se_dV']:.2f} | err_B dV={summary['gaia_dr4_wdms']['err_B']['dV']:+.2f}±{summary['gaia_dr4_wdms']['err_B']['se_dV']:.2f}")
    print(f"  Emp dual-arm FM (12 WDs): dRV_R={fm['R_dV_med12']:+.2f} | dRV_B={fm['B_dV_med12']:+.2f} | net(R-B)={fm['net_dV_med12']:+.2f} (IQR {fm['net_dV_iqr12'][0]:+.2f}..{fm['net_dV_iqr12'][1]:+.2f}), c0={fm['net_c0_med12']:+.2f}")
    print(f"  Kinematics diff slope on v_GR = {sl_diff.slope:+.5f}±{sl_diff.stderr:.5f} (expected -1.0), UM speed {um['speed_pub'].median():.1f} -> {um['speed_corr'].median():.1f} km/s")

    # ==========================================================================
    # RENDER 4-PANEL PUBLICATION FIGURE 1 (rnaas_figure1.pdf & .png)
    # ==========================================================================
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.labelsize": 9.0,
        "axes.titlesize": 9.5,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.2,
        "axes.linewidth": 0.9,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    C_BLUE = "#0072B2"
    C_ORG = "#D55E00"
    C_TEAL = "#009E73"
    C_PURP = "#CC79A7"
    C_GRAY = "#6E7681"
    C_DARK = "#1F2328"

    fig = plt.figure(figsize=(11.2, 8.6), facecolor="white")
    gs = GridSpec(2, 2, figure=fig, hspace=0.31, wspace=0.25, left=0.075, right=0.975, top=0.945, bottom=0.075)

    def add_badge(ax, letter, title):
        ax.set_title(title, fontsize=9.4, fontweight="bold", loc="left", pad=6, color=C_DARK)
        ax.text(
            0.025, 0.955, f"({letter})", transform=ax.transAxes,
            fontsize=10.5, fontweight="bold", va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C_DARK, lw=0.8, alpha=0.92),
        )

    def fmt_p(p):
        if p == 0:
            return "<10^{-99}"
        ex = int(np.floor(np.log10(p)))
        mn = p / (10.0 ** ex)
        return f"{mn:.1f}\\times 10^{{{ex}}}"

    # --- PANEL A: All-Sky 48-Petal FLUXCALIB-r Crater Dipole + 48-Petal STDSTAR Inset ---
    axA = fig.add_subplot(gs[0, 0])
    br = fc48[fc48["PROGRAM"] == "bright"]
    dk = fc48[fc48["PROGRAM"] == "dark"]
    axA.axhline(0, color="#CCCCCC", lw=0.8, ls=":")
    axA.axvline(0, color="#CCCCCC", lw=0.8, ls=":")
    axA.scatter(
        br["nV"], br["v_cent"], s=36, color=C_BLUE, edgecolors="white", lw=0.5, alpha=0.9,
        label=f"Bright program (N={len(br)}, slope {sl_bright.slope:.0f} km s$^{{-1}}$)", zorder=3,
    )
    axA.scatter(
        dk["nV"], dk["v_cent"], s=36, marker="s", color=C_ORG, edgecolors="white", lw=0.5, alpha=0.9,
        label=f"Dark program (N={len(dk)}, slope {sl_dark.slope:.0f} km s$^{{-1}}$)", zorder=3,
    )
    nv_line = np.linspace(-0.88, 0.88, 100)
    y_line = fc_dip["c0"] + fc_dip["dV"] * nv_line
    y_var = np.maximum(0.0, fc_dip["se_c0"] ** 2 + (fc_dip["se_dV"] * nv_line) ** 2 + 2.0 * fc_dip["cov_c0_dV"] * nv_line)
    y_se = np.sqrt(y_var)
    axA.fill_between(nv_line, y_line - y_se, y_line + y_se, color=C_DARK, alpha=0.12, zorder=1)
    axA.plot(
        nv_line, y_line, color=C_DARK, lw=1.8, zorder=2,
        label=f"All {len(fc48)} petals: $dV = {fc_dip['dV']:.0f} \\pm {fc_dip['se_dV']:.0f}$ km s$^{{-1}}$ ({fc_dip['z_dV']:.1f}$\\sigma$)",
    )
    axA.set_xlim(-0.92, 0.94)
    axA.set_ylim(-225, 240)
    axA.set_xlabel(r"Galactic rotation projection $n_V = \cos b\,\sin l$")
    axA.set_ylabel(r"$\mathtt{FLUXCALIB}$ H$\alpha$ crater centroid $v_{\rm crater}$ (km s$^{-1}$)")
    add_badge(axA, "A", r"DESI DR1 $\mathtt{FLUXCALIB}$ H$\alpha$ Crater Tracks Galactic Rotation")
    axA.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#DDDDDD")

    # Inset in Panel A: v_crater vs exact petal STDSTAR median RV across all 48 petals
    insA = axA.inset_axes([0.58, 0.57, 0.39, 0.38])
    insA.plot([-230, 210], [-230, 210], color=C_GRAY, ls="--", lw=0.9, zorder=1)
    insA.scatter(fc48["v_std_med"], fc48["v_cent"], s=20, color=C_TEAL, edgecolors="white", lw=0.35, zorder=3)
    insA.set_xlim(-230, 210)
    insA.set_ylim(-215, 230)
    insA.set_xlabel(r"48-petal $\langle v_{\rm std}\rangle$ (km s$^{-1}$)", fontsize=7.0, labelpad=1.5)
    insA.set_ylabel(r"$v_{\rm crater}$ (km s$^{-1}$)", fontsize=7.0, labelpad=1.5)
    insA.tick_params(labelsize=6.5)
    insA.text(
        0.05, 0.91, f"$N=48$\n$r = +{r_sv48:.3f}$\n$p = {fmt_p(p_sv48)}$",
        transform=insA.transAxes, fontsize=6.5, va="top", fontweight="bold", color=C_DARK,
    )

    # --- PANEL B: Genuine Unbiased Extragalactic sframe vs DESI DR1 cframe Stacks ---
    axB = fig.add_subplot(gs[0, 1])
    g_rot = exgal[(exgal["label"] == "EXP089879_rot") & (exgal["v_kms"].abs() <= 235)].sort_values("v_kms")
    g_anti = exgal[(exgal["label"] == "EXP109253_antirot") & (exgal["v_kms"].abs() <= 235)].sort_values("v_kms")
    off = -23.0

    axB.axhline(0, color="#CCCCCC", lw=0.8, ls=":")
    axB.axhline(off, color="#CCCCCC", lw=0.8, ls=":")
    axB.axvline(0, color="#DDDDDD", lw=0.8, ls="--")

    s_rot = ex_sum["EXP089879_rot"]
    s_anti = ex_sum["EXP109253_antirot"]

    axB.errorbar(
        g_rot["v_kms"], g_rot["sframe_med_pct"], yerr=g_rot["sframe_se_pct"],
        fmt="o-", ms=3.1, lw=1.0, color=C_GRAY, alpha=0.85, capsize=1.5,
        label=r"Genuine pre-calib $\mathtt{sframe}$",
    )
    axB.errorbar(
        g_rot["v_kms"], g_rot["cframe_med_pct"], yerr=g_rot["cframe_se_pct"],
        fmt="s-", ms=3.5, lw=1.5, color=C_BLUE, capsize=1.5,
        label=f"DESI DR1 $\\mathtt{{cframe}}$ ($n_V={s_rot['nV']:+.2f}$, $N={s_rot['N_exgal']}$)",
    )
    axB.plot(
        g_rot["v_kms"], g_rot["fluxcalib_pred_pct"], ls="--", lw=1.2, color=C_DARK,
        label=r"Predicted $1/\mathtt{FLUXCALIB}_{\rm hf} - 1$",
    )

    axB.errorbar(
        g_anti["v_kms"], g_anti["sframe_med_pct"] + off, yerr=g_anti["sframe_se_pct"],
        fmt="o-", ms=3.1, lw=1.0, color=C_GRAY, alpha=0.85, capsize=1.5,
    )
    axB.errorbar(
        g_anti["v_kms"], g_anti["cframe_med_pct"] + off, yerr=g_anti["cframe_se_pct"],
        fmt="s-", ms=3.5, lw=1.5, color=C_ORG, capsize=1.5,
        label=f"DESI DR1 $\\mathtt{{cframe}}$ ($n_V={s_anti['nV']:+.2f}$, $N={s_anti['N_exgal']}$; $-23\\%$)",
    )
    axB.plot(g_anti["v_kms"], g_anti["fluxcalib_pred_pct"] + off, ls="--", lw=1.2, color=C_DARK)

    axB.annotate(
        f"$+{s_rot['cframe_pk_pct']:.1f}\\%$ ($+{s_rot['cframe_pk_z']:.1f}\\sigma$)\nEW $= +{s_rot['cframe_EW_A']:.3f}\\,\\mathrm{{\\AA}}$",
        xy=(s_rot["pk_v_kms"], s_rot["cframe_pk_pct"] + 0.6), xytext=(48, 13.0),
        fontsize=7.1, fontweight="bold", color=C_BLUE,
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85),
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.95, connectionstyle="arc3,rad=0.15"),
    )
    axB.annotate(
        f"$+{s_anti['cframe_pk_pct']:.1f}\\%$ ($+{s_anti['cframe_pk_z']:.1f}\\sigma$) at $+{s_anti['pk_v_kms']:.0f}$ km s$^{{-1}}$",
        xy=(s_anti["pk_v_kms"] - 3, s_anti["cframe_pk_pct"] + off + 0.5), xytext=(-175, -10.0),
        fontsize=7.1, fontweight="bold", color=C_ORG,
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85),
        arrowprops=dict(arrowstyle="->", color=C_ORG, lw=0.95, connectionstyle="arc3,rad=-0.12"),
    )

    axB.set_xlim(-245, 245)
    axB.set_ylim(-39.5, 23.5)
    axB.set_xlabel(r"Barycentric velocity relative to H$\alpha$ 6564.614 $\mathrm{\AA}$ (km s$^{-1}$)")
    axB.set_ylabel("Stacked galaxy/QSO continuum residual (%)")
    add_badge(axB, "B", r"Spurious H$\alpha$ Emission Imprinted on Extragalactic Spectra")
    axB.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#DDDDDD", fontsize=6.8)

    # --- PANEL C: White Dwarf RV_R - RV_B Dipole, DB Control, Gaia DR4 & Empirical Model ---
    axC = fig.add_subplot(gs[1, 0])
    axC.axhline(0, color="#CCCCCC", lw=0.8, ls=":")
    axC.axvline(0, color="#CCCCCC", lw=0.8, ls=":")

    def plot_binned(ax, df_in, ycol, edges, fmt, color, label, ms=5.0, mfc=None, zorder=3, xshift=0.0):
        xs, ys, es = [], [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            bin_df = df_in[(df_in["nV"] >= lo) & (df_in["nV"] < hi)].dropna(subset=[ycol, "nV"])
            if len(bin_df) >= 8:
                vals = bin_df[ycol].values
                med = np.median(vals)
                mad = 1.4826 * np.median(np.abs(vals - med))
                m_keep = np.abs(vals - med) < 4.0 * max(mad, 5.0)
                if m_keep.sum() >= 5:
                    xs.append(float(bin_df["nV"].values[m_keep].mean()) + xshift)
                    ys.append(float(vals[m_keep].mean()))
                    es.append(float(vals[m_keep].std() / np.sqrt(m_keep.sum())))
        ax.errorbar(
            xs, ys, yerr=es, fmt=fmt, ms=ms, color=color,
            mfc=color if mfc is None else mfc, lw=1.3, capsize=2.2, label=label, zorder=zorder,
        )

    edges_da = np.array([-0.85, -0.55, -0.30, -0.10, 0.10, 0.30, 0.55, 0.88])
    edges_db = np.array([-0.85, -0.35, 0.0, 0.35, 0.88])
    edges_wm = np.array([-0.85, -0.25, 0.10, 0.40, 0.88])

    t_da = wd_tests["DA_full"]
    t_db = wd_tests["DB_pure_He"]
    g_er = summary["gaia_dr4_wdms"]["err_R"]
    g_eb = summary["gaia_dr4_wdms"]["err_B"]

    plot_binned(
        axC, da, "dRB", edges_da, "o-", C_BLUE,
        f"DA $RV_R - RV_B$ ($N={t_da['N']}$; ${t_da['dV']:+.1f}\\pm{t_da['se_dV']:.1f}$, ${t_da['z_dV']:.1f}\\sigma$)",
        ms=5.0, zorder=4,
    )
    plot_binned(
        axC, db, "dRB", edges_db, "s--", C_GRAY,
        f"Pure-He DB ($N={t_db['N']}$; ${t_db['dV']:+.1f}\\pm{t_db['se_dV']:.1f}$, ${t_db['z_dV']:.1f}\\sigma$)",
        ms=4.8, mfc="white", zorder=3,
    )
    plot_binned(
        axC, w_clean, "err_R", edges_wm, "D", C_ORG,
        f"$Gaia$ WD+MS $RV_R-v_{{\\rm pred}}$ ($N={g_er['N']}$; ${g_er['dV']:+.1f}\\pm{g_er['se_dV']:.1f}$, ${g_er['z_dV']:.1f}\\sigma$)",
        ms=5.2, zorder=5, xshift=0.015,
    )
    plot_binned(
        axC, w_clean, "err_B", edges_wm, "^", C_PURP,
        f"$Gaia$ WD+MS $RV_B-v_{{\\rm pred}}$ ($N={g_eb['N']}$; ${g_eb['dV']:+.1f}\\pm{g_eb['se_dV']:.1f}$, ${g_eb['z_dV']:.1f}\\sigma$)",
        ms=5.0, mfc="white", zorder=3, xshift=-0.015,
    )

    axC.fill_between(fm["nv_grid"], fm["net_q25_12"], fm["net_q75_12"], color=C_DARK, alpha=0.14, zorder=1)
    axC.plot(
        fm["nv_grid"], fm["net_med12"], color=C_DARK, lw=2.0, ls="-", zorder=2,
        label=f"Emp. dual-arm model (H$\\alpha-$H$\\beta\\epsilon$; $+{fm['net_dV_med12']:.1f}\\,n_V$)",
    )

    axC.set_xlim(-0.85, 0.88)
    axC.set_ylim(-17.5, 31.5)
    axC.set_xlabel(r"Galactic rotation projection $n_V = \cos b\,\sin l$")
    axC.set_ylabel(r"Velocity bias $\Delta RV$ (km s$^{-1}$)")
    add_badge(axC, "C", f"${t_da['z_dV']:.1f}\\sigma$ Dipole in DA $RV_R$, Contrast vs DB, Confirmed by $Gaia$")
    axC.legend(loc="upper left", bbox_to_anchor=(0.01, 0.87), frameon=True, framealpha=0.94, edgecolor="#DDDDDD", fontsize=6.5)

    # --- PANEL D: Empirical Dispersion Curve + Direct De-Artifacting + Non-Tautological Kinematics Inset ---
    axD = fig.add_subplot(gs[1, 1])
    axD.axhline(0, color="#CCCCCC", lw=0.8, ls=":")
    axD.axvline(0, color="#CCCCCC", lw=0.8, ls=":")

    axD.fill_between(fm["dv_grid"], fm["disp_q25_12"], fm["disp_q75_12"], color=C_DARK, alpha=0.14, zorder=1)
    axD.plot(
        fm["dv_grid"], fm["disp_med12"], color=C_DARK, lw=2.0, zorder=2,
        label="Emp. H$\\alpha$ dispersion curve (median & IQR)",
    )

    dv_edges = np.array([-220, -60, -10, 40, 100, 170, 260])
    dxs, dys, des = [], [], []
    for lo, hi in zip(dv_edges[:-1], dv_edges[1:]):
        s = w_disp[(w_disp["dv_true"] >= lo) & (w_disp["dv_true"] < hi)].dropna(subset=["dv_true", "err_R"])
        if len(s) >= 8:
            dxs.append(float(s["dv_true"].mean()))
            dys.append(float(s["err_R"].mean()))
            des.append(float(s["err_R"].std() / np.sqrt(len(s))))
    axD.errorbar(
        dxs, dys, yerr=des, fmt="s", ms=5.5, color=C_ORG, lw=1.4, capsize=2.5, zorder=4,
        label=f"$Gaia$ WD+MS $RV_R - v_{{\\rm pred}}$ ($N={len(w_disp)}$)",
    )

    axD.scatter(
        df12["dv_clean"], df12["dHa_cal"], s=42, color=C_BLUE, edgecolors="white", lw=0.6, zorder=5,
        label=f"Direct {len(df12)}-WD " + r"$\Delta v_{{\rm H}\alpha} = v_{\rm cframe} - v_{\rm clean}$",
    )

    axD.set_xlim(-225, 255)
    axD.set_ylim(-24.5, 28.5)
    axD.set_xlabel(r"WD offset from crater $\Delta v = v_{\rm WD} - v_{\rm crater}$ (km s$^{-1}$)")
    axD.set_ylabel(r"H$\alpha$ radial-velocity bias $\Delta v_{{\rm H}\alpha}$ (km s$^{-1}$)")
    add_badge(axD, "D", r"P-Cygni Dispersion Curve & Direct De-Artifacting")
    axD.legend(loc="upper left", bbox_to_anchor=(0.01, 0.87), frameon=True, framealpha=0.94, edgecolor="#DDDDDD", fontsize=6.7)

    # Non-tautological lower-right inset: (vrad_kin - RV) vs v_GR (expected -v_GR if subtracted)
    insD = axD.inset_axes([0.60, 0.125, 0.38, 0.35])
    vg_line = np.linspace(10, 170, 50)
    insD.axhline(0, color="#CCCCCC", lw=0.8, ls=":")
    insD.plot(vg_line, -vg_line, color=C_ORG, ls="--", lw=1.1, zorder=1)
    vgr_edges = np.array([12, 22, 30, 40, 55, 75, 110, 175])
    kx, ky, ke = [], [], []
    for lo, hi in zip(vgr_edges[:-1], vgr_edges[1:]):
        m_ = (kin["v_GR"] >= lo) & (kin["v_GR"] < hi)
        if m_.sum() >= 10:
            kx.append(float(kin.loc[m_, "v_GR"].median()))
            ky.append(float(diff_rad.loc[m_].median()))
            ke.append(float(1.253 * diff_rad.loc[m_].std() / np.sqrt(m_.sum())))
    insD.errorbar(kx, ky, yerr=ke, fmt="o", ms=3.5, color=C_TEAL, capsize=1.5, lw=1.0, zorder=3)
    insD.set_xlim(10, 170)
    insD.set_ylim(-175, 42)
    insD.set_xlabel(r"True $v_{\rm GR}$ (km s$^{-1}$)", fontsize=6.6, labelpad=1.5)
    insD.set_ylabel(r"$v_{\rm rad,kin} - \mathtt{RV}$ (km s$^{-1}$)", fontsize=6.2, labelpad=1.0)
    insD.tick_params(labelsize=6.2)
    insD.text(
        0.04, 0.29, f"slope $= {sl_diff.slope:+.4f}$\n($N={len(kin):,}$, exp. $-1$)",
        transform=insD.transAxes, fontsize=5.9, va="top", fontweight="bold", color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85),
    )
    insD.text(0.50, 0.48, r"Exp. $-v_{\rm GR}$", transform=insD.transAxes, fontsize=6.0, color=C_ORG, fontweight="bold", rotation=-32)

    pdf_path = os.path.join(FIG_DIR, "rnaas_figure1.pdf")
    png_path = os.path.join(FIG_DIR, "rnaas_figure1.png")
    fig.savefig(pdf_path, dpi=300)
    fig.savefig(png_path, dpi=300)
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}.")


if __name__ == "__main__":
    main()

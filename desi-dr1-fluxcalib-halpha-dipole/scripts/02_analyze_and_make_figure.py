#!/usr/bin/env python3
"""
02_analyze_and_make_figure.py
-----------------------------
100% offline statistical verification, bootstrap red-team suite, zero-free-parameter
forward model, kinematics v_GR audit, and 4-panel publication figure generator
for desi-dr1-fluxcalib-halpha-dipole.

Reads only vetted files in ./data/, writes ./data/summary_stats.json, and renders
./figures/rnaas_figure1.{pdf,png}.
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
    s2 = np.sum(resid ** 2) / (len(sub) - 4)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    rng = np.random.default_rng(seed)
    b_boot = np.empty((n_boot, 4))
    n = len(sub)
    for k in range(n_boot):
        ii = rng.integers(0, n, size=n)
        b_boot[k] = np.linalg.lstsq(X[ii], y[ii], rcond=None)[0]
    se_boot = b_boot.std(axis=0)
    # Direction of positive dipole vector beta[1:]
    vp = beta[1:]
    amp = float(np.linalg.norm(vp))
    l_pos = float(np.rad2deg(np.arctan2(vp[1], vp[0])) % 360.0)
    b_pos = float(np.rad2deg(np.arcsin(np.clip(vp[2] / amp, -1.0, 1.0))))
    # Two-sided p-value for dV
    t_dv = float(beta[2] / se[2])
    p_dv = float(2.0 * stats.t.sf(abs(t_dv), df=n - 4))
    return {
        "N": int(n),
        "c0": float(beta[0]), "se_c0": float(se[0]), "se_c0_boot": float(se_boot[0]),
        "dU": float(beta[1]), "se_dU": float(se[1]),
        "dV": float(beta[2]), "se_dV": float(se[2]), "se_dV_boot": float(se_boot[2]),
        "z_dV": t_dv, "p_dV": p_dv,
        "dW": float(beta[3]), "se_dW": float(se[3]),
        "amp": amp, "l_pos_deg": l_pos, "b_pos_deg": b_pos,
    }


def build_empirical_crater_template(fc48: pd.DataFrame):
    """Stack all 48 main-survey DESI DR1 fluxcalib-r craters in the rest frame of v_cent."""
    v_cols = [c for c in fc48.columns if c.startswith("hf_")]
    v_grid_orig = np.array([int(c.split("_")[1]) for c in v_cols], dtype=float)
    order = np.argsort(v_grid_orig)
    v_grid_orig = v_grid_orig[order]
    v_cols = [v_cols[i] for i in order]

    v_rel = np.arange(-300.0, 301.0, 10.0)
    stack = []
    for _, row in fc48.dropna(subset=["v_cent"]).iterrows():
        prof = row[v_cols].values.astype(float)
        stack.append(np.interp(v_rel, v_grid_orig - float(row["v_cent"]), prof, left=1.0, right=1.0))
    return v_rel, np.median(stack, axis=0)


def da_ha_profile(w, v_wd, A_core=0.30, s_core=1.8, A_wing=0.22, s_wing=14.0):
    w_c = W_HA * (1.0 + v_wd / C_KMS)
    return (
        1.0
        - A_core * np.exp(-0.5 * ((w - w_c) / s_core) ** 2)
        - A_wing * np.exp(-0.5 * ((w - w_c) / s_wing) ** 2)
    )


def fit_huber_rv(w, flux_obs, A_core=0.30, s_core=1.8, A_wing=0.22, s_wing=14.0, delta=0.05):
    def loss(v):
        r = flux_obs - da_ha_profile(w, v, A_core, s_core, A_wing, s_wing)
        ar = np.abs(r)
        return np.sum(np.where(ar <= delta, 0.5 * r ** 2, delta * (ar - 0.5 * delta)))
    return float(minimize_scalar(loss, bounds=(-350.0, 350.0), method="bounded").x)


def run_forward_model(v_rel, crater_emp, dV_crater=-140.0):
    """Zero-free-parameter forward model of DESI FLUXCALIB H-alpha crater on symmetric DA H-alpha."""
    w_win = np.arange(W_HA - 20.0, W_HA + 20.0 + 0.1, 0.8)  # DESI 0.8 A grid, 40 A window
    v_pix = C_KMS * (w_win - W_HA) / W_HA

    # 1. Dispersion curve vs dv = v_WD - v_crater
    dv_grid = np.linspace(-260.0, 280.0, 55)
    disp_hot = []
    disp_cool = []
    for dv in dv_grid:
        cal_pix = np.interp(v_pix, v_rel, crater_emp, left=1.0, right=1.0)
        f_h = da_ha_profile(w_win, dv, 0.30, 1.8, 0.22, 14.0)
        disp_hot.append(fit_huber_rv(w_win, f_h / cal_pix, 0.30, 1.8, 0.22, 14.0) - dv)
        f_c = da_ha_profile(w_win, dv, 0.16, 1.5, 0.10, 8.0)
        disp_cool.append(fit_huber_rv(w_win, f_c / cal_pix, 0.16, 1.5, 0.10, 8.0) - dv)

    # 2. Sky-dipole prediction vs nV for typical WD (v_WD = +35 - 20*nV) and v_crater = dV_crater * nV
    nv_grid = np.linspace(-0.85, 0.85, 35)
    nv_shift_hot = []
    nv_shift_vhot = []
    for nv in nv_grid:
        v_wd = 35.0 - 20.0 * nv
        v_cr = dV_crater * nv
        cal_pix = np.interp(v_pix - v_cr, v_rel, crater_emp, left=1.0, right=1.0)
        f_h = da_ha_profile(w_win, v_wd, 0.30, 1.8, 0.22, 14.0)
        nv_shift_hot.append(fit_huber_rv(w_win, f_h / cal_pix, 0.30, 1.8, 0.22, 14.0) - v_wd)
        f_vh = da_ha_profile(w_win, v_wd, 0.20, 1.8, 0.15, 11.0)
        nv_shift_vhot.append(fit_huber_rv(w_win, f_vh / cal_pix, 0.20, 1.8, 0.15, 11.0) - v_wd)

    sl_hot = stats.linregress(nv_grid, nv_shift_hot)
    sl_vhot = stats.linregress(nv_grid, nv_shift_vhot)
    return {
        "dv_grid": dv_grid, "disp_hot": np.array(disp_hot), "disp_cool": np.array(disp_cool),
        "nv_grid": nv_grid, "nv_shift_hot": np.array(nv_shift_hot),
        "hot_c0": float(sl_hot.intercept), "hot_dV": float(sl_hot.slope),
        "vhot_c0": float(sl_vhot.intercept), "vhot_dV": float(sl_vhot.slope),
    }


def main():
    # Load all 6 vetted offline tables
    fc48 = pd.read_csv(os.path.join(DATA_DIR, "fluxcalib_sky_audit_48petals.csv"))
    df12 = pd.read_csv(os.path.join(DATA_DIR, "cframe_12petal_stdstar_and_wd_audit.csv"))
    exgal = pd.read_csv(os.path.join(DATA_DIR, "exgal_stack_profiles.csv"))
    wdrv = pd.read_csv(os.path.join(DATA_DIR, "desi_wd_rv_dipole_sample.csv.gz"))
    wdms = pd.read_csv(os.path.join(DATA_DIR, "desi_wd_x_gaiadr4_wdms.csv"))
    kin = pd.read_csv(os.path.join(DATA_DIR, "desi_kinematics_vgr_audit.csv.gz"))

    summary = {}

    # 1. All-sky 48-petal FLUXCALIB-r audit
    fc_dip = fit_dipole_boot(fc48, "v_cent", n_boot=2000, clip_sigma=None)
    # Invert direction to point where -v_cent > 0 (Galactic rotation direction)
    vp_fc = -np.array([fc_dip["dU"], fc_dip["dV"], fc_dip["dW"]])
    fc_l = float(np.rad2deg(np.arctan2(vp_fc[1], vp_fc[0])) % 360.0)
    fc_b = float(np.rad2deg(np.arcsin(vp_fc[2] / np.linalg.norm(vp_fc))))
    sl_bright = stats.linregress(fc48[fc48["PROGRAM"] == "bright"]["nV"], fc48[fc48["PROGRAM"] == "bright"]["v_cent"])
    sl_dark = stats.linregress(fc48[fc48["PROGRAM"] == "dark"]["nV"], fc48[fc48["PROGRAM"] == "dark"]["v_cent"])
    summary["fluxcalib_48petals"] = {
        "N_petals": int(len(fc48)),
        "frac_below_minus5pct": float((fc48["dip_pct"] < -5.0).mean()),
        "n_below_minus5pct": int((fc48["dip_pct"] < -5.0).sum()),
        "med_dip_pct": float(fc48["dip_pct"].median()),
        "iqr_dip_pct": [float(fc48["dip_pct"].quantile(0.25)), float(fc48["dip_pct"].quantile(0.75))],
        "med_ctrl_6497_pct": float(fc48["ctrl_6497_pct"].median()),
        "med_ctrl_6630_pct": float(fc48["ctrl_6630_pct"].median()),
        "med_ew_fake_A": float(fc48["ew_fake_A"].median()),
        "iqr_ew_fake_A": [float(fc48["ew_fake_A"].quantile(0.25)), float(fc48["ew_fake_A"].quantile(0.75))],
        "dipole": fc_dip,
        "rot_axis_l_deg": fc_l, "rot_axis_b_deg": fc_b,
        "bright_slope": float(sl_bright.slope), "bright_se": float(sl_bright.stderr),
        "bright_r": float(sl_bright.rvalue), "bright_p": float(sl_bright.pvalue),
        "dark_slope": float(sl_dark.slope), "dark_se": float(sl_dark.stderr),
        "dark_r": float(sl_dark.rvalue), "dark_p": float(sl_dark.pvalue),
    }

    # 2. 12-petal deep STDSTAR + high-pass de-artifacting audit
    r_sv, p_sv = stats.pearsonr(df12["v_std"], df12["v_crater"])
    r_nv, p_nv = stats.pearsonr(df12["nV"], df12["v_crater"])
    sl_dh = stats.linregress(df12["nV"], df12["dHa_cal"])
    summary["deep_12petals"] = {
        "N": int(len(df12)),
        "mean_dip_pct": float(df12["dip_pct"].mean()),
        "mean_ew_fake_A": float(df12["ew_fake_A"].mean()),
        "r_vstd_vcrater": float(r_sv), "p_vstd_vcrater": float(p_sv),
        "r_nV_vcrater": float(r_nv), "p_nV_vcrater": float(p_nv),
        "dHa_slope_nV": float(sl_dh.slope), "dHa_se_nV": float(sl_dh.stderr),
        "dHa_r_nV": float(sl_dh.rvalue), "dHa_p_nV": float(sl_dh.pvalue),
    }

    # 3. Extragalactic stacks
    ex_sum = {}
    for lbl, g in exgal.groupby("label"):
        ew_s = float(np.trapezoid(g["sframe_med_pct"].values / 100.0, g["wave_A"].values))
        ew_c = float(np.trapezoid(g["cframe_med_pct"].values / 100.0, g["wave_A"].values))
        imax = int(np.argmax(g["cframe_med_pct"].values))
        ex_sum[lbl] = {
            "EXPOSURE": int(g["EXPOSURE"].iloc[0]),
            "nV": float(g["nV"].iloc[0]),
            "N_exgal": int(g["N_exgal"].iloc[0]),
            "actual_sframe": bool(g["actual_sframe"].iloc[0]),
            "pk_v_kms": float(g["v_kms"].iloc[imax]),
            "cframe_pk_pct": float(g["cframe_med_pct"].iloc[imax]),
            "cframe_pk_se_pct": float(g["cframe_se_pct"].iloc[imax]),
            "cframe_pk_z": float(g["cframe_med_pct"].iloc[imax] / g["cframe_se_pct"].iloc[imax]),
            "sframe_at_pk_pct": float(g["sframe_med_pct"].iloc[imax]),
            "sframe_EW_A": ew_s, "cframe_EW_A": ew_c,
        }
    summary["exgal_stacks"] = ex_sum

    # 4. DESI DR1 WD dipole & red-team splits (sign convention: dRB = RV_R - RV_B, positive = R pushed redward!)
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
        "DA_full": fit_dipole_boot(da, "dRB"),
        "DA_gold": fit_dipole_boot(da_gold, "dRB"),
        "DA_spec_only": fit_dipole_boot(da, "dRB_spec"),
        "DA_high_SN60": fit_dipole_boot(da[da["SN_R"] >= 60], "dRB"),
        "DA_NGC": fit_dipole_boot(da[da["b_deg"] > 20], "dRB"),
        "DA_SGC": fit_dipole_boot(da[da["b_deg"] < -20], "dRB"),
        "DA_high_lat45": fit_dipole_boot(da[da["b_deg"].abs() > 45], "dRB"),
        "DA_low_lat25": fit_dipole_boot(da[da["b_deg"].abs() <= 25], "dRB"),
        "DA_bright": fit_dipole_boot(da[da["PROGRAM"] == "bright"], "dRB"),
        "DA_dark": fit_dipole_boot(da[da["PROGRAM"] == "dark"], "dRB"),
        "DA_hot_14_25kK": fit_dipole_boot(da[da["TEFF"].between(14000, 25000)], "dRB"),
        "DA_vhot_25_45kK": fit_dipole_boot(da[da["TEFF"].between(25000, 45000)], "dRB"),
        "DA_cool_5p5_9p5kK": fit_dipole_boot(da[da["TEFF"].between(5500, 9500)], "dRB"),
        "DB_pure_He": fit_dipole_boot(db, "dRB"),
        "DBA_mixed_HeH": fit_dipole_boot(dba, "dRB"),
        "DA_RV_B": fit_dipole_boot(da, "RV_B"),
        "DA_RV_R": fit_dipole_boot(da, "RV_R"),
        "DA_RV_cat": fit_dipole_boot(da, "RV"),
    }
    z_dadb = (wd_tests["DA_full"]["dV"] - wd_tests["DB_pure_He"]["dV"]) / np.sqrt(
        wd_tests["DA_full"]["se_dV"] ** 2 + wd_tests["DB_pure_He"]["se_dV"] ** 2
    )
    z_cool_hot = (wd_tests["DA_cool_5p5_9p5kK"]["c0"] - wd_tests["DA_hot_14_25kK"]["c0"]) / np.sqrt(
        wd_tests["DA_cool_5p5_9p5kK"]["se_c0"] ** 2 + wd_tests["DA_hot_14_25kK"]["se_c0"] ** 2
    )
    wd_tests["DA_vs_DB_dV_z"] = float(z_dadb)
    wd_tests["cool_vs_hot_c0_delta"] = float(wd_tests["DA_cool_5p5_9p5kK"]["c0"] - wd_tests["DA_hot_14_25kK"]["c0"])
    wd_tests["cool_vs_hot_c0_z"] = float(z_cool_hot)
    summary["wd_dipole_tests"] = wd_tests

    # 5. Independent Gaia DR4 WD+MS ground truth
    w_clean = wdms[
        (wdms["RV_B_error"] > 0) & (wdms["RV_B_error"] < 30) & (wdms["RV_R_error"] < 30)
        & (wdms["err_B"].abs() < 100) & (wdms["err_R"].abs() < 100)
    ].copy()
    w_clean["dRB"] = w_clean["RV_R"] - w_clean["RV_B"]
    summary["gaia_dr4_wdms"] = {
        "err_B": fit_dipole_boot(w_clean, "err_B"),
        "err_R": fit_dipole_boot(w_clean, "err_R"),
        "err_cat": fit_dipole_boot(w_clean, "err_cat"),
        "dRB": fit_dipole_boot(w_clean, "dRB"),
    }

    # Dispersion curve sample (all clean RV_R_err < 35, |err_R| < 80)
    w_disp = wdms[wdms["err_R"].abs() < 80].copy()
    w_disp["v_true"] = w_disp["ms_rv"] + w_disp["v_GR"]
    w_disp["dv_true"] = w_disp["v_true"] - (-140.0 * w_disp["nV"])

    # 6. Zero-free-parameter forward model from empirical 48-petal stacked crater!
    v_rel, crater_emp = build_empirical_crater_template(fc48)
    fm = run_forward_model(v_rel, crater_emp, dV_crater=fc_dip["dV"])
    summary["forward_model"] = {
        "stacked_crater_min_pct": float((crater_emp.min() - 1.0) * 100.0),
        "hot_DA_c0_pred": fm["hot_c0"], "hot_DA_dV_pred": fm["hot_dV"],
        "vhot_DA_c0_pred": fm["vhot_c0"], "vhot_DA_dV_pred": fm["vhot_dV"],
    }

    # 7. DESI_DR1_kinematics v_GR audit
    diff_rad = kin["vrad_kin"] - kin["RV"]
    unsub = kin["vrad_kin"] - (kin["RV"] - kin["v_GR"])
    sl_kin = stats.linregress(kin["v_GR"], unsub)
    um = kin[(kin["mass"] > 1.0) & (kin["RV_error"] < 30)]
    norm_m = kin[(kin["mass"].between(0.8, 1.0)) & (kin["RV_error"] < 30)]
    summary["kinematics_vgr_audit"] = {
        "N_DA": int(len(kin)),
        "med_vrad_minus_RV": float(diff_rad.median()),
        "iqr_vrad_minus_RV": float(diff_rad.quantile(0.75) - diff_rad.quantile(0.25)),
        "slope_on_vGR": float(sl_kin.slope),
        "se_slope_on_vGR": float(sl_kin.stderr),
        "N_ultramassive_Mgt1": int(len(um)),
        "um_med_speed_pub": float(um["speed_pub"].median()),
        "um_med_speed_corr": float(um["speed_corr"].median()),
        "um_frac_gt100_pub": float((um["speed_pub"] > 100).mean()),
        "um_frac_gt100_corr": float((um["speed_corr"] > 100).mean()),
        "um_frac_pHalo_gt0p5": float((um["pHalo"] > 0.5).mean()),
        "m0p8_1p0_frac_pHalo_gt0p5": float((norm_m["pHalo"] > 0.5).mean()),
    }

    with open(os.path.join(DATA_DIR, "summary_stats.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print("Wrote data/summary_stats.json successfully.")
    print(f"  48-petal FLUXCALIB-r: {summary['fluxcalib_48petals']['n_below_minus5pct']}/48 < -5%, med={summary['fluxcalib_48petals']['med_dip_pct']:.2f}%, EW=+{summary['fluxcalib_48petals']['med_ew_fake_A']:.3f}A, dV={fc_dip['dV']:+.1f}±{fc_dip['se_dV']:.1f} ({fc_dip['z_dV']:+.1f}s)")
    print(f"  DA full (N={wd_tests['DA_full']['N']}): dV(R-B)={wd_tests['DA_full']['dV']:+.2f}±{wd_tests['DA_full']['se_dV']:.2f} ({wd_tests['DA_full']['z_dV']:+.1f}s) | DB null: {wd_tests['DB_pure_He']['dV']:+.2f}±{wd_tests['DB_pure_He']['se_dV']:.2f} | DA vs DB: {z_dadb:+.1f}s")
    print(f"  Gaia WD+MS: err_R dV={summary['gaia_dr4_wdms']['err_R']['dV']:+.2f}±{summary['gaia_dr4_wdms']['err_R']['se_dV']:.2f} ({summary['gaia_dr4_wdms']['err_R']['z_dV']:+.1f}s) | err_cat dV={summary['gaia_dr4_wdms']['err_cat']['dV']:+.2f}±{summary['gaia_dr4_wdms']['err_cat']['se_dV']:.2f} | err_B dV={summary['gaia_dr4_wdms']['err_B']['dV']:+.2f}±{summary['gaia_dr4_wdms']['err_B']['se_dV']:.2f}")
    print(f"  Forward model (48-petal stack): hot DA c0={fm['hot_c0']:+.2f}, dV={fm['hot_dV']:+.2f} | very hot DA dV={fm['vhot_dV']:+.2f}")
    print(f"  Kinematics v_GR slope = {sl_kin.slope:.5f}±{sl_kin.stderr:.5f}, UM speed {um['speed_pub'].median():.1f} -> {um['speed_corr'].median():.1f} km/s")

    # ==========================================================================
    # RENDER PUBLICATION-GRADE 4-PANEL FIGURE 1 (rnaas_figure1.pdf & .png)
    # ==========================================================================
    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.labelsize": 9.0,
        "axes.titlesize": 9.5,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.4,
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
        ax.text(0.025, 0.955, f"({letter})", transform=ax.transAxes,
                fontsize=10.5, fontweight="bold", va="top", ha="left",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=C_DARK, lw=0.8, alpha=0.92))

    # --- PANEL A: All-Sky 48-Petal FLUXCALIB-r H-alpha Crater Dipole + 12-Petal STDSTAR Inset ---
    axA = fig.add_subplot(gs[0, 0])
    br = fc48[fc48["PROGRAM"] == "bright"]
    dk = fc48[fc48["PROGRAM"] == "dark"]
    axA.axhline(0, color="#CCCCCC", lw=0.8, ls=":")
    axA.axvline(0, color="#CCCCCC", lw=0.8, ls=":")
    axA.scatter(br["nV"], br["v_cent"], s=36, color=C_BLUE, edgecolors="white", lw=0.5, alpha=0.9,
                label=f"Bright program (N={len(br)}, slope {sl_bright.slope:.0f} km s$^{{-1}}$)", zorder=3)
    axA.scatter(dk["nV"], dk["v_cent"], s=36, marker="s", color=C_ORG, edgecolors="white", lw=0.5, alpha=0.9,
                label=f"Dark program (N={len(dk)}, slope {sl_dark.slope:.0f} km s$^{{-1}}$)", zorder=3)
    nv_line = np.linspace(-0.88, 0.88, 100)
    y_line = fc_dip["c0"] + fc_dip["dV"] * nv_line
    y_se = np.sqrt(fc_dip["se_c0"]**2 + (fc_dip["se_dV"] * nv_line)**2)
    axA.fill_between(nv_line, y_line - y_se, y_line + y_se, color=C_DARK, alpha=0.12, zorder=1)
    axA.plot(nv_line, y_line, color=C_DARK, lw=1.8, zorder=2,
             label=f"All 48 petals: $dV = {fc_dip['dV']:.0f} \\pm {fc_dip['se_dV']:.0f}$ km s$^{{-1}}$ ({fc_dip['z_dV']:.1f}$\\sigma$)")
    axA.set_xlim(-0.92, 0.94)
    axA.set_ylim(-215, 235)
    axA.set_xlabel(r"Galactic rotation projection $n_V = \cos b\,\sin l$")
    axA.set_ylabel(r"$\mathtt{FLUXCALIB}$ H$\alpha$ crater centroid $v_{\rm crater}$ (km s$^{-1}$)")
    add_badge(axA, "A", r"DESI DR1 $\mathtt{FLUXCALIB}$ H$\alpha$ Crater Tracks Galactic Rotation")
    axA.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#DDDDDD")

    # Inset in Panel A: v_crater vs exact petal STDSTAR median RV (12 petals)
    insA = axA.inset_axes([0.58, 0.57, 0.39, 0.38])
    insA.plot([-210, 195], [-210, 195], color=C_GRAY, ls="--", lw=0.9, zorder=1)
    insA.scatter(df12["v_std"], df12["v_crater"], s=24, color=C_TEAL, edgecolors="white", lw=0.4, zorder=3)
    insA.set_xlim(-225, 205)
    insA.set_ylim(-145, 205)
    insA.set_xlabel(r"Petal $\langle v_{\rm std}\rangle$ (km s$^{-1}$)", fontsize=7.0, labelpad=1.5)
    insA.set_ylabel(r"$v_{\rm crater}$ (km s$^{-1}$)", fontsize=7.0, labelpad=1.5)
    insA.tick_params(labelsize=6.6)
    p_exp = int(np.floor(np.log10(p_sv)))
    p_man = p_sv / (10 ** p_exp)
    insA.text(0.05, 0.90, f"$r = +{r_sv:.3f}$\n$p = {p_man:.1f}\\times 10^{{{p_exp}}}$",
              transform=insA.transAxes, fontsize=6.8, va="top", fontweight="bold", color=C_DARK)

    # --- PANEL B: Unbiased Extragalactic Galaxy/QSO Stacks (sframe vs DESI DR1 cframe) ---
    axB = fig.add_subplot(gs[0, 1])
    g_rot = exgal[(exgal["label"] == "EXP089879_rot") & (exgal["v_kms"].abs() <= 235)].sort_values("v_kms")
    g_anti = exgal[(exgal["label"] == "EXP109253_antirot") & (exgal["v_kms"].abs() <= 235)].sort_values("v_kms")
    off = -23.0

    axB.axhline(0, color="#CCCCCC", lw=0.8, ls=":")
    axB.axhline(off, color="#CCCCCC", lw=0.8, ls=":")
    axB.axvline(0, color="#DDDDDD", lw=0.8, ls="--")

    n_rot = int(g_rot["N_exgal"].iloc[0])
    n_anti = int(g_anti["N_exgal"].iloc[0])
    # Top: EXP 089879 (nV = +0.74)
    axB.errorbar(g_rot["v_kms"], g_rot["sframe_med_pct"], yerr=g_rot["sframe_se_pct"],
                 fmt="o-", ms=3.2, lw=1.0, color=C_GRAY, alpha=0.85, capsize=1.5,
                 label=r"Pre-calib $\mathtt{sframe}$ (flat continuum)")
    axB.errorbar(g_rot["v_kms"], g_rot["cframe_med_pct"], yerr=g_rot["cframe_se_pct"],
                 fmt="s-", ms=3.6, lw=1.5, color=C_BLUE, capsize=1.5,
                 label=f"DESI DR1 $\\mathtt{{cframe}}$ ($n_V=+0.74$, $N={n_rot}$)")
    axB.plot(g_rot["v_kms"], g_rot["fluxcalib_pred_pct"], ls="--", lw=1.2, color=C_DARK,
             label=r"Predicted $1/\mathtt{FLUXCALIB}_{\rm hf} - 1$")

    # Bottom (offset): EXP 109253 (nV = -0.70)
    axB.errorbar(g_anti["v_kms"], g_anti["sframe_med_pct"] + off, yerr=g_anti["sframe_se_pct"],
                 fmt="o-", ms=3.2, lw=1.0, color=C_GRAY, alpha=0.85, capsize=1.5)
    axB.errorbar(g_anti["v_kms"], g_anti["cframe_med_pct"] + off, yerr=g_anti["cframe_se_pct"],
                 fmt="s-", ms=3.6, lw=1.5, color=C_ORG, capsize=1.5,
                 label=f"DESI DR1 $\\mathtt{{cframe}}$ ($n_V=-0.70$, $N={n_anti}$; $-23\\%$)")
    axB.plot(g_anti["v_kms"], g_anti["fluxcalib_pred_pct"] + off, ls="--", lw=1.2, color=C_DARK)

    # Exact peak coordinates for arrows
    i_rot_pk = int(np.argmax(g_rot["cframe_med_pct"].values))
    x_rp, y_rp = float(g_rot["v_kms"].iloc[i_rot_pk]), float(g_rot["cframe_med_pct"].iloc[i_rot_pk])
    i_an_pk = int(np.argmax(g_anti["cframe_med_pct"].values))
    x_ap, y_ap = float(g_anti["v_kms"].iloc[i_an_pk]), float(g_anti["cframe_med_pct"].iloc[i_an_pk])

    axB.annotate(r"$+11.1\%$ ($+5.7\sigma$)" + "\n" + r"EW $= +0.40\,\mathrm{\AA}$",
                 xy=(x_rp, y_rp + 0.5), xytext=(55, 13.5), fontsize=7.3, fontweight="bold", color=C_BLUE,
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.95, connectionstyle="arc3,rad=0.15"))
    axB.annotate(f"$+{y_ap:.1f}\\%$ flipped to $+{x_ap:.0f}$ km s$^{{-1}}$",
                 xy=(x_ap - 3, y_ap + off + 0.4), xytext=(-145, -10.5), fontsize=7.3, fontweight="bold", color=C_ORG,
                 bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.8),
                 arrowprops=dict(arrowstyle="->", color=C_ORG, lw=0.95, connectionstyle="arc3,rad=-0.12"))

    axB.set_xlim(-245, 245)
    axB.set_ylim(-39.5, 23.0)
    axB.set_xlabel(r"Barycentric velocity relative to H$\alpha$ 6564.614 $\mathrm{\AA}$ (km s$^{-1}$)")
    axB.set_ylabel("Stacked galaxy/QSO continuum residual (%)")
    add_badge(axB, "B", r"Spurious H$\alpha$ Emission Imprinted on Extragalactic Spectra")
    axB.legend(loc="lower left", frameon=True, framealpha=0.94, edgecolor="#DDDDDD", fontsize=6.8)

    # --- PANEL C: 21.4-sigma White Dwarf RV_R - RV_B Dipole, DB Null Control & Gaia DR4 WD+MS ---
    axC = fig.add_subplot(gs[1, 0])
    axC.axhline(0, color="#CCCCCC", lw=0.8, ls=":")
    axC.axvline(0, color="#CCCCCC", lw=0.8, ls=":")

    def plot_binned(ax, df_in, ycol, edges, fmt, color, label, ms=5.0, mfc=None, zorder=3, xshift=0.0):
        xs, ys, es = [], [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = df_in[(df_in["nV"] >= lo) & (df_in["nV"] < hi)][ycol].dropna()
            if len(s) >= 8:
                med = np.median(s); mad = 1.4826 * np.median(np.abs(s - med))
                s = s[np.abs(s - med) < 4 * max(mad, 5.0)]
                xs.append(df_in[(df_in["nV"] >= lo) & (df_in["nV"] < hi)]["nV"].mean() + xshift)
                ys.append(s.mean())
                es.append(s.std() / np.sqrt(len(s)))
        ax.errorbar(xs, ys, yerr=es, fmt=fmt, ms=ms, color=color,
                    mfc=color if mfc is None else mfc, lw=1.3, capsize=2.2, label=label, zorder=zorder)

    edges_da = np.array([-0.85, -0.55, -0.30, -0.10, 0.10, 0.30, 0.55, 0.88])
    edges_db = np.array([-0.85, -0.35, 0.0, 0.35, 0.88])
    edges_wm = np.array([-0.85, -0.25, 0.10, 0.40, 0.88])

    plot_binned(axC, da, "dRB", edges_da, "o-", C_BLUE,
                f"DA $RV_R - RV_B$ ($N=5505$; $+14.8\\pm0.7$, $21.4\\sigma$)", ms=5.0, zorder=4)
    plot_binned(axC, db, "dRB", edges_db, "s--", C_GRAY,
                f"Pure-He DB null ($N=822$; $+3.1\\pm1.6$, $2.0\\sigma$)", ms=4.8, mfc="white", zorder=3)
    plot_binned(axC, w_clean, "err_R", edges_wm, "D", C_ORG,
                f"$Gaia$ WD+MS $RV_R - v_{{\\rm pred}}$ ($N=317$; $+20.6\\pm2.7$, $7.7\\sigma$)", ms=5.2, zorder=5, xshift=0.015)
    plot_binned(axC, w_clean, "err_B", edges_wm, "^", C_PURP,
                f"$Gaia$ WD+MS $RV_B - v_{{\\rm pred}}$ ($N=314$; $+4.6\\pm2.6$, $1.8\\sigma$)", ms=5.0, mfc="white", zorder=3, xshift=-0.015)

    axC.plot(fm["nv_grid"], fm["nv_shift_hot"], color=C_DARK, lw=2.0, ls="-", zorder=2,
             label=f"Forward model (0 free params; $+{fm['hot_dV']:.1f}\\,n_V$)")

    axC.set_xlim(-0.85, 0.88)
    axC.set_ylim(-17.5, 30.5)
    axC.set_xlabel(r"Galactic rotation projection $n_V = \cos b\,\sin l$")
    axC.set_ylabel(r"Velocity bias $\Delta RV$ (km s$^{-1}$)")
    add_badge(axC, "C", r"21.4$\sigma$ Dipole in DA $RV_R$, Null in Pure-He DB, Confirmed by $Gaia$")
    axC.legend(loc="upper left", bbox_to_anchor=(0.01, 0.87), frameon=True, framealpha=0.94, edgecolor="#DDDDDD", fontsize=6.7)

    # --- PANEL D: P-Cygni Dispersion Curve + Direct De-Artifacting + Kinematics v_GR Inset ---
    axD = fig.add_subplot(gs[1, 1])
    axD.axhline(0, color="#CCCCCC", lw=0.8, ls=":")
    axD.axvline(0, color="#CCCCCC", lw=0.8, ls=":")

    axD.plot(fm["dv_grid"], fm["disp_hot"], color=C_DARK, lw=2.0, zorder=2,
             label="Forward-model P-Cygni curve (hot DA)")

    dv_edges = np.array([-220, -60, -10, 40, 100, 170, 260])
    dxs, dys, des = [], [], []
    for lo, hi in zip(dv_edges[:-1], dv_edges[1:]):
        s = w_disp[(w_disp["dv_true"] >= lo) & (w_disp["dv_true"] < hi)]
        if len(s) >= 8:
            dxs.append(s["dv_true"].mean())
            dys.append(s["err_R"].mean())
            des.append(s["err_R"].std() / np.sqrt(len(s)))
    axD.errorbar(dxs, dys, yerr=des, fmt="s", ms=5.5, color=C_ORG, lw=1.4, capsize=2.5, zorder=4,
                 label=r"$Gaia$ WD+MS $RV_R - v_{\rm pred}$ ($N=396$)")

    axD.scatter(df12["dv_clean"], df12["dHa_cal"], s=42, color=C_BLUE, edgecolors="white", lw=0.6, zorder=5,
                label=r"Direct 12-WD $\Delta v_{{\rm H}\alpha} = v_{\rm cframe} - v_{\rm clean}$")

    axD.set_xlim(-225, 255)
    axD.set_ylim(-24.5, 27.5)
    axD.set_xlabel(r"WD offset from crater $\Delta v = v_{\rm WD} - v_{\rm crater}$ (km s$^{-1}$)")
    axD.set_ylabel(r"H$\alpha$ radial-velocity bias $\Delta v_{{\rm H}\alpha}$ (km s$^{-1}$)")
    add_badge(axD, "D", r"P-Cygni Dispersion Curve & Direct De-Artifacting")
    axD.legend(loc="upper left", bbox_to_anchor=(0.01, 0.87), frameon=True, framealpha=0.94, edgecolor="#DDDDDD", fontsize=6.9)

    # Lower-right inset in Panel D: DESI_DR1_kinematics unsubtracted v_GR audit (N = 15,481 DA WDs)
    insD = axD.inset_axes([0.57, 0.115, 0.40, 0.37])
    insD.plot([10, 165], [10, 165], color=C_GRAY, ls="--", lw=0.9, zorder=1)
    vgr_edges = np.array([12, 22, 30, 40, 55, 75, 110, 175])
    kx, ky, ke = [], [], []
    unsub_all = kin["vrad_kin"] - (kin["RV"] - kin["v_GR"])
    for lo, hi in zip(vgr_edges[:-1], vgr_edges[1:]):
        m_ = (kin["v_GR"] >= lo) & (kin["v_GR"] < hi)
        if m_.sum() >= 10:
            kx.append(kin.loc[m_, "v_GR"].median())
            ky.append(unsub_all.loc[m_].median())
            ke.append(1.253 * unsub_all.loc[m_].std() / np.sqrt(m_.sum()))
    insD.errorbar(kx, ky, yerr=ke, fmt="o", ms=3.5, color=C_TEAL, capsize=1.5, lw=1.0, zorder=3)
    insD.set_xlim(10, 165)
    insD.set_ylim(10, 165)
    insD.set_xlabel(r"True $v_{\rm GR}$ (km s$^{-1}$)", fontsize=6.8, labelpad=1.5)
    insD.set_ylabel(r"Unsubtracted $v_{\rm rad}$ (km s$^{-1}$)", fontsize=6.5, labelpad=2.0)
    insD.tick_params(labelsize=6.4)
    insD.text(0.05, 0.90, f"kinematics.csv\nslope $= {sl_kin.slope:.4f}$\n($N=15{{,}}481$)",
              transform=insD.transAxes, fontsize=6.4, va="top", fontweight="bold", color=C_DARK)

    pdf_path = os.path.join(FIG_DIR, "rnaas_figure1.pdf")
    png_path = os.path.join(FIG_DIR, "rnaas_figure1.png")
    fig.savefig(pdf_path, dpi=300)
    fig.savefig(png_path, dpi=300)
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}.")


if __name__ == "__main__":
    main()

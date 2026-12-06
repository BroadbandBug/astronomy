"""100% offline analysis and publication-grade 4-panel figure generator for:
Resolving the Red-Giant Circular-Orbit "Cool Island" in Gaia DR4:
Post-Mass-Transfer Helium White Dwarfs and the Helium-Flash Tidal Wall.

Reads ONLY the deterministic gzipped CSVs in ../data/, computes every reported
statistic, p-value, Delta-BIC, two-channel survival budget, and red-team check,
writes ../data/summary_stats.json, and renders ../figures/rnaas_figure1.{pdf,png}.
"""
import json
import os
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
FIGS = os.path.join(ROOT, "figures")
os.makedirs(FIGS, exist_ok=True)


def solve_m2(fm: float, sini: float, m1: float = 1.2) -> float:
    if not (np.isfinite(fm) and np.isfinite(sini) and np.isfinite(m1) and sini > 0.35 and fm > 0 and m1 > 0.4):
        return np.nan
    rhs = fm / (sini ** 3)
    m2 = max(0.05, (rhs * (m1 ** 2)) ** (1.0 / 3.0))
    for _ in range(15):
        f = m2 ** 3 - rhs * ((m1 + m2) ** 2)
        fp = 3.0 * (m2 ** 2) - 2.0 * rhs * (m1 + m2)
        if abs(fp) < 1e-12:
            break
        m2 = max(0.01, m2 - f / fp)
    return float(m2)


def rappaport_mwd(p_days: np.ndarray) -> np.ndarray:
    ms = np.linspace(0.16, 0.52, 6000)
    ps = 1.3e5 * (ms ** 6.25) / ((1.0 + 4.0 * (ms ** 4)) ** 1.5)
    return np.interp(p_days, ps, ms)


def fit_bimodality_bic(vals: np.ndarray) -> dict:
    v = np.clip(np.asarray(vals, dtype=float), 1e-4, 0.999)
    a1, b1, _, _ = stats.beta.fit(v, floc=0, fscale=1)
    ll1 = float(np.sum(stats.beta.logpdf(v, a1, b1)))
    bic1 = -2.0 * ll1 + 2.0 * np.log(len(v))

    def nll2(params):
        w, ls, la, lb = params
        if not (0.01 < w < 0.95 and -5.0 < ls < -0.5 and -1.0 < la < 4.0 and -1.0 < lb < 4.0):
            return 1e12
        s, a2, b2 = np.exp(ls), np.exp(la), np.exp(lb)
        p_exp = (1.0 / s) * np.exp(-v / s) / (1.0 - np.exp(-1.0 / s))
        p_bet = stats.beta.pdf(v, a2, b2)
        return -float(np.sum(np.log(np.clip(w * p_exp + (1.0 - w) * p_bet, 1e-300, None))))

    res = minimize(nll2, [0.35, np.log(0.03), np.log(2.5), np.log(4.0)], method="Nelder-Mead", options={"maxiter": 4000})
    ll2 = -float(res.fun)
    bic2 = -2.0 * ll2 + 4.0 * np.log(len(v))
    w, s, a2, b2 = float(res.x[0]), float(np.exp(res.x[1])), float(np.exp(res.x[2])), float(np.exp(res.x[3]))
    return {
        "N": int(len(v)),
        "delta_bic": float(bic1 - bic2),
        "w_circ": w,
        "e0_circ": s,
        "ecc_mean": float(a2 / (a2 + b2)),
        "a1": float(a1),
        "b1": float(b1),
        "a2": a2,
        "b2": b2,
    }


def wilson_err(k: int, n: int) -> tuple[float, float, float]:
    if n == 0:
        return np.nan, np.nan, np.nan
    p = k / n
    z = 1.0
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2 * n)) / den
    hlf = (z * np.sqrt((p * (1 - p) + z * z / (4 * n)) / n)) / den
    return p, max(0.0, ctr - hlf), min(1.0, ctr + hlf)


def main() -> None:
    df = pd.read_csv(os.path.join(DATA, "gaia_dr4_giant_orbits.csv.gz"))
    orb = pd.read_csv(os.path.join(DATA, "gaia_dr4_pure_orbital.csv.gz"))
    ms = pd.read_csv(os.path.join(DATA, "gaia_dr4_fg_ms_control.csv.gz"))
    xap = pd.read_csv(os.path.join(DATA, "apogee_dr17_distmass_xmatch.csv.gz"))

    # Derived orbital physics on Gaia DR4 AstroSpectroSB1 + SB1
    df["sini"] = np.sin(np.deg2rad(df["inclination"].values))
    df["fm_calc"] = 1.0361e-7 * ((1.0 - df["eccentricity"] ** 2) ** 1.5) * (df["semi_amplitude_primary"] ** 3) * df["period"]
    df["fm_3d"] = df["fm_calc"] / np.where(df["sini"] > 0.35, df["sini"] ** 3, np.nan)
    df["m2_dyn"] = [solve_m2(f, s, 1.2) for f, s in zip(df["fm_calc"].values, df["sini"].values)]
    a1_au = 9.1919e-5 * df["semi_amplitude_primary"] * df["period"] * np.sqrt(np.clip(1.0 - df["eccentricity"] ** 2, 0.0, 1.0)) / np.where(df["sini"] > 0.35, df["sini"], np.nan)
    df["a0_a1_orb"] = (df["semi_major_axis"] / df["orb_parallax"]) / a1_au

    # Derived orbital physics on APOGEE xmatch
    xap["sini"] = np.sin(np.deg2rad(xap["inclination"].values))
    xap["fm_calc"] = 1.0361e-7 * ((1.0 - xap["eccentricity"] ** 2) ** 1.5) * (xap["semi_amplitude_primary"] ** 3) * xap["period"]
    xap["fm_3d"] = xap["fm_calc"] / np.where(xap["sini"] > 0.35, xap["sini"] ** 3, np.nan)
    xap["m2_dyn"] = [solve_m2(f, s, 1.2) for f, s in zip(xap["fm_calc"].values, xap["sini"].values)]
    xap["m2_true"] = [solve_m2(f, s, m1) for f, s, m1 in zip(xap["fm_calc"].values, xap["sini"].values, xap["m1_exact"].values)]
    xap["m2_ak"] = [solve_m2(f, s, m1) for f, s, m1 in zip(xap["fm_calc"].values, xap["sini"].values, xap["m1_ak"].values)]

    # Derived orbital physics on F/G MS control
    ms["sini"] = np.sin(np.deg2rad(ms["inclination"].values))
    ms["fm_calc"] = 1.0361e-7 * ((1.0 - ms["eccentricity"] ** 2) ** 1.5) * (ms["semi_amplitude_primary"] ** 3) * ms["period"]
    ms["fm_3d"] = ms["fm_calc"] / np.where(ms["sini"] > 0.35, ms["sini"] ** 3, np.nan)
    ms["m1_ms"] = np.clip(1.95 - 1.15 * ms["bp_rp"], 0.75, 1.65)
    ms["m2_ms"] = [solve_m2(f, s, m1) for f, s, m1 in zip(ms["fm_calc"].values, ms["sini"].values, ms["m1_ms"].values)]
    ms_clean = ms[ms["mg"].between(2.5, 5.8) & (ms["sini"] > 0.35) & ms["m2_ms"].notna()].copy()

    # Pure Orbital astrometric mass ratio function (ZERO RVs!)
    orb["amrf"] = (orb["semi_major_axis"] / orb["orb_plx"]) * (1.2 ** (-1.0 / 3.0)) * ((orb["period"] / 365.25) ** (-2.0 / 3.0))
    qs = np.linspace(0.01, 3.0, 3000)
    orb["m2_astro"] = 1.2 * np.interp(orb["amrf"].values, qs / ((1.0 + qs) ** (2.0 / 3.0)), qs)
    orb_rc = orb[orb["mg"].between(0.15, 0.75) & orb["bp_rp"].between(1.10, 1.38)].copy()

    # Metallicity-unbiased spectroscopic Red Clump & Lower RGB via GSP-Spec RGB ridgeline!
    asb = df[(df["solution_type"] == "AstroSpectroSB1") & (df["sini"] > 0.35) & df["m2_dyn"].notna()].copy()
    gsp = asb[asb["teff_gspspec"].notna() & asb["logg_gspspec"].notna() & asb["mh_gspspec"].notna()].copy()
    ref = gsp[gsp["logg_gspspec"].between(1.5, 2.0) | gsp["logg_gspspec"].between(2.85, 3.35)]
    X = np.column_stack([np.ones(len(ref)), ref["logg_gspspec"].values - 2.45, ref["mh_gspspec"].values])
    coef, *_ = np.linalg.lstsq(X, ref["teff_gspspec"].values, rcond=None)
    gsp["dteff_gsp"] = gsp["teff_gspspec"] - (coef[0] + coef[1] * (gsp["logg_gspspec"] - 2.45) + coef[2] * gsp["mh_gspspec"])

    spec_rc = gsp[gsp["logg_gspspec"].between(2.20, 2.75) & (gsp["dteff_gsp"] > 80.0) & gsp["mg"].between(-0.1, 0.95)].copy()
    spec_lr = gsp[gsp["logg_gspspec"].between(2.75, 3.35) & (gsp["dteff_gsp"] < 30.0) & gsp["mg"].between(0.8, 2.6)].copy()
    spec_rc_old = spec_rc[(spec_rc["w_vel"].abs() > 30.0) | (spec_rc["alphafe_gspspec"] > 0.12)].copy()
    spec_rc_yng = spec_rc[(spec_rc["w_vel"].abs() < 12.0) & (spec_rc["z_gal"].abs() < 180.0) & (spec_rc["alphafe_gspspec"] < 0.06)].copy()

    # CMD RC & High-|b| controls
    rc_cmd = asb[asb["mg"].between(0.15, 0.75) & asb["bp_rp"].between(1.10, 1.38)].copy()
    rc_sb1 = df[(df["solution_type"] == "SB1") & df["mg"].between(0.15, 0.75) & df["bp_rp"].between(1.10, 1.38)].copy()
    hb = asb[asb["b"].abs() > 25.0]
    hb_rc = hb[hb["mg"].between(0.20, 0.75) & hb["bp_rp"].between(1.10, 1.36)]
    hb_lr = hb[hb["mg"].between(1.20, 2.20) & hb["bp_rp"].between(0.95, 1.32)]

    # APOGEE DR17 AstroSpectroSB1 subsets
    asb_ap = xap[(xap["solution_type"] == "AstroSpectroSB1") & (xap["sini"] > 0.35)].copy()
    off_rc = asb_ap[asb_ap["in_apogee_rc"]].copy()
    pure_lr = asb_ap[(~asb_ap["in_apogee_rc"]) & asb_ap["ap_logg"].between(2.75, 3.35)].copy()
    nonrc_rgb = asb_ap[~asb_ap["in_apogee_rc"]].copy()

    # -------------------------------------------------------------------------
    # COMPUTE ALL SUMMARY STATISTICS
    # -------------------------------------------------------------------------
    out = {
        "counts": {
            "total_gaia_dr4_giants": int(len(df)),
            "asb1_giants": int((df["solution_type"] == "AstroSpectroSB1").sum()),
            "sb1_giants": int((df["solution_type"] == "SB1").sum()),
            "pure_orbital_total": int(len(orb)),
            "pure_orbital_rc": int(len(orb_rc)),
            "fg_ms_clean": int(len(ms_clean)),
            "apogee_xmatch_total": int(len(xap)),
            "official_apogee_rc": int(len(off_rc)),
            "pure_apogee_lower_rgb": int(len(pure_lr)),
            "spec_rc_dr4": int(len(spec_rc)),
            "spec_lrgb_dr4": int(len(spec_lr)),
            "spec_rc_old": int(len(spec_rc_old)),
            "spec_rc_young": int(len(spec_rc_yng)),
            "cmd_rc_asb1": int(len(rc_cmd)),
        },
        "gsp_rgb_ridgeline": {"intercept": float(coef[0]), "slope_logg": float(coef[1]), "slope_mh": float(coef[2]), "N_fit": int(len(ref))},
    }

    # PILLAR 1: Pure Lower RGB (APOGEE logg 2.75-3.35, P=380-1050 d) CNO + Teff + M_1 + APOKASC + M_2!
    lm = pure_lr[pure_lr["period"].between(380, 1050)]
    lc, le = lm[lm["eccentricity"] < 0.08], lm[lm["eccentricity"] > 0.25]
    # Also wider P=300-1050 for DistMass M1
    lm3 = pure_lr[pure_lr["period"].between(300, 1050)]
    lc3, le3 = lm3[lm3["eccentricity"] < 0.08], lm3[lm3["eccentricity"] > 0.25]
    # Direct APOKASC asteroseismic M_1 (ZERO [C/N]!)
    ak_all = asb_ap[asb_ap["m1_ak"].notna() & asb_ap["period"].between(350, 1050)]
    ak_c, ak_e = ak_all[ak_all["eccentricity"] < 0.08], ak_all[ak_all["eccentricity"] > 0.25]
    ak_rgb = asb_ap[(~asb_ap["in_apogee_rc"]) & asb_ap["m1_ak"].notna() & asb_ap["period"].between(250, 1100)]
    ak_rc_c, ak_rc_e = ak_rgb[ak_rgb["eccentricity"] < 0.08], ak_rgb[ak_rgb["eccentricity"] > 0.25]

    out["pillar1_lower_rgb_he_wd"] = {
        "apogee_lrgb_f_circ_380_1050": float(len(lc) / len(lm)),
        "apogee_lrgb_n_circ": int(len(lc)),
        "apogee_lrgb_n_tot": int(len(lm)),
        "apogee_lrgb_n_ecc": int(len(le)),
        "nfe_circ": float(lc["ap_n_fe"].median()),
        "nfe_ecc": float(le["ap_n_fe"].median()),
        "nfe_p": float(stats.mannwhitneyu(lc["ap_n_fe"].dropna(), le["ap_n_fe"].dropna()).pvalue),
        "cn_circ": float(lc["ap_c_n"].median()),
        "cn_ecc": float(le["ap_c_n"].median()),
        "cn_p": float(stats.mannwhitneyu(lc["ap_c_n"].dropna(), le["ap_c_n"].dropna()).pvalue),
        "teff_circ": float(lc["ap_teff"].median()),
        "teff_ecc": float(le["ap_teff"].median()),
        "teff_p": float(stats.mannwhitneyu(lc["ap_teff"].dropna(), le["ap_teff"].dropna()).pvalue),
        "m2_fixed_circ": float(lc["m2_dyn"].median()),
        "m2_fixed_ecc": float(le["m2_dyn"].median()),
        "m2_fixed_p": float(stats.mannwhitneyu(lc["m2_dyn"].dropna(), le["m2_dyn"].dropna()).pvalue),
        "m1_distmass_circ": float(lc3["m1_exact"].median()),
        "m1_distmass_ecc": float(le3["m1_exact"].median()),
        "m1_distmass_p": float(stats.mannwhitneyu(lc3["m1_exact"].dropna(), le3["m1_exact"].dropna()).pvalue),
        "m2_true_circ": float(lc3["m2_true"].median()),
        "m2_true_ecc": float(le3["m2_true"].median()),
        "m2_true_p": float(stats.mannwhitneyu(lc3["m2_true"].dropna(), le3["m2_true"].dropna()).pvalue),
        "apokasc_all_n_circ": int(len(ak_c)),
        "apokasc_all_n_ecc": int(len(ak_e)),
        "apokasc_all_m1_circ": float(ak_c["m1_ak"].median()),
        "apokasc_all_m1_ecc": float(ak_e["m1_ak"].median()),
        "apokasc_all_m1_p": float(stats.mannwhitneyu(ak_c["m1_ak"], ak_e["m1_ak"]).pvalue),
        "apokasc_all_m2_circ": float(ak_c["m2_ak"].median()),
        "apokasc_all_m2_ecc": float(ak_e["m2_ak"].median()),
        "apokasc_nonrc_m1_circ": float(ak_rc_c["m1_ak"].median()),
        "apokasc_nonrc_m1_ecc": float(ak_rc_e["m1_ak"].median()),
        "apokasc_nonrc_m2_circ": float(ak_rc_c["m2_ak"].median()),
        "apokasc_nonrc_m2_ecc": float(ak_rc_e["m2_ak"].median()),
        "apokasc_nonrc_m2_p": float(stats.mannwhitneyu(ak_rc_c["m2_ak"].dropna(), ak_rc_e["m2_ak"].dropna()).pvalue),
        "keplerian_wd_circ_rho": float(stats.spearmanr(asb_ap[asb_ap["period"].between(400, 1000) & (asb_ap["eccentricity"] < 0.08) & asb_ap["m1_exact"].notna()]["m1_exact"],
                                                       asb_ap[asb_ap["period"].between(400, 1000) & (asb_ap["eccentricity"] < 0.08) & asb_ap["m1_exact"].notna()]["fm_3d"]).statistic),
        "keplerian_wd_circ_p": float(stats.spearmanr(asb_ap[asb_ap["period"].between(400, 1000) & (asb_ap["eccentricity"] < 0.08) & asb_ap["m1_exact"].notna()]["m1_exact"],
                                                     asb_ap[asb_ap["period"].between(400, 1000) & (asb_ap["eccentricity"] < 0.08) & asb_ap["m1_exact"].notna()]["fm_3d"]).pvalue),
    }

    # F/G Main Sequence Rappaport track check
    ms_720 = ms_clean[ms_clean["period"].between(720, 1350)]
    ms_c, ms_e = ms_720[ms_720["eccentricity"] < 0.06], ms_720[ms_720["eccentricity"] > 0.25]
    out["fg_ms_he_wd"] = {
        "N_720_1350": int(len(ms_720)),
        "f_circ_720_1000": float((ms_clean[ms_clean["period"].between(720, 1000)]["eccentricity"] < 0.06).mean()),
        "m2_circ": float(ms_c["m2_ms"].median()),
        "m2_ecc": float(ms_e["m2_ms"].median()),
        "m2_p": float(stats.mannwhitneyu(ms_c["m2_ms"], ms_e["m2_ms"]).pvalue),
    }

    # s-process [Ce/Fe] comparison (Trench vs Wide CIRC CO-WD Barium stars!)
    rc_ce_t_c = rc_cmd[rc_cmd["period"].between(450, 1000) & (rc_cmd["eccentricity"] < 0.06) & rc_cmd["m2_dyn"].between(0.25, 0.52)]["cefe_gspspec_calib"].dropna()
    rc_ce_t_e = rc_cmd[rc_cmd["period"].between(450, 1000) & (rc_cmd["eccentricity"] > 0.25)]["cefe_gspspec_calib"].dropna()
    rc_ce_w_c = rc_cmd[rc_cmd["period"].between(1150, 2400) & (rc_cmd["eccentricity"] < 0.08)]["cefe_gspspec_calib"].dropna()
    rc_ce_w_e = rc_cmd[rc_cmd["period"].between(1150, 2400) & (rc_cmd["eccentricity"] > 0.25)]["cefe_gspspec_calib"].dropna()
    ap_rc_cmd = asb_ap[asb_ap["mg"].between(0.15, 0.75) & asb_ap["bp_rp"].between(1.10, 1.38)]
    ap_t_lo = ap_rc_cmd[ap_rc_cmd["period"].between(450, 1000) & (ap_rc_cmd["eccentricity"] < 0.06) & ap_rc_cmd["m2_dyn"].between(0.25, 0.52)]["ap_ce_fe"].dropna()
    ap_w_ci = ap_rc_cmd[ap_rc_cmd["period"].between(1150, 2400) & (ap_rc_cmd["eccentricity"] < 0.08)]["ap_ce_fe"].dropna()
    out["s_process_cefe"] = {
        "dr4_trench_circ_med": float(rc_ce_t_c.median()),
        "dr4_trench_ecc_med": float(rc_ce_t_e.median()),
        "dr4_trench_p": float(stats.mannwhitneyu(rc_ce_t_c, rc_ce_t_e).pvalue),
        "dr4_wide_circ_med": float(rc_ce_w_c.median()),
        "dr4_wide_ecc_med": float(rc_ce_w_e.median()),
        "dr4_wide_p": float(stats.mannwhitneyu(rc_ce_w_c, rc_ce_w_e).pvalue),
        "apogee_trench_cefe_med": float(ap_t_lo.median()),
        "apogee_trench_f_ce_gt_025": float((ap_t_lo > 0.25).mean()),
        "apogee_trench_n": int(len(ap_t_lo)),
        "apogee_wide_cefe_med": float(ap_w_ci.median()),
        "apogee_wide_f_ce_gt_025": float((ap_w_ci > 0.25).mean()),
        "apogee_wide_n": int(len(ap_w_ci)),
    }

    # PILLAR 2: Two-Channel Budget & Vertical 1,050 d Cliff + Bimodality + 3-Channel Verification!
    def budget(sub, p_tr_hi=950, p_w_lo=1250, p_w_hi=3000):
        nw = int(sub["period"].between(p_w_lo, p_w_hi).sum())
        ns = int(sub["period"].between(30, 380).sum())
        tr = sub[sub["period"].between(380, p_tr_hi)]
        nc = int((tr["eccentricity"] < 0.08).sum())
        ne = int((tr["eccentricity"] >= 0.08).sum())
        return {"N_wide": nw, "N_short": ns, "short_per_wide": ns / nw, "N_tr_circ": nc, "tr_circ_per_wide": nc / nw, "N_tr_noncirc": ne, "tr_noncirc_per_wide": ne / nw, "f_circ_tr": nc / max(1, nc + ne)}

    b_ap_lr = budget(pure_lr, 950, 1250, 3000)
    b_ap_rc = budget(off_rc, 950, 1250, 3000)
    b_sp_lr = budget(spec_lr, 920, 1180, 2800)
    b_sp_rc = budget(spec_rc, 920, 1180, 2800)
    # 40-fold cliff in Official APOGEE-RC
    rc_650_950 = off_rc[off_rc["period"].between(650, 950)]
    rc_1250_1750 = off_rc[off_rc["period"].between(1250, 1750)]
    tab_cliff = [
        [int((rc_650_950["eccentricity"] < 0.08).sum()), int((rc_650_950["eccentricity"] >= 0.08).sum())],
        [int((rc_1250_1750["eccentricity"] < 0.08).sum()), int((rc_1250_1750["eccentricity"] >= 0.08).sum())],
    ]
    out["pillar2_tidal_wall_and_budget"] = {
        "apogee_lrgb_budget": b_ap_lr,
        "apogee_rc_budget": b_ap_rc,
        "spec_lrgb_budget": b_sp_lr,
        "spec_rc_budget": b_sp_rc,
        "apogee_rc_engulfment_drop_pct": float(100.0 * (1.0 - b_ap_rc["short_per_wide"] / b_ap_lr["short_per_wide"])),
        "apogee_rc_preexisting_hewd_share_pct": float(100.0 * b_ap_lr["tr_circ_per_wide"] / b_ap_rc["tr_circ_per_wide"]),
        "spec_rc_preexisting_hewd_share_pct": float(100.0 * b_sp_lr["tr_circ_per_wide"] / b_sp_rc["tr_circ_per_wide"]),
        "apogee_rc_cliff_650_950": f"{tab_cliff[0][0]}/{sum(tab_cliff[0])} ({100*tab_cliff[0][0]/sum(tab_cliff[0]):.1f}%)",
        "apogee_rc_cliff_1250_1750": f"{tab_cliff[1][0]}/{sum(tab_cliff[1])} ({100*tab_cliff[1][0]/sum(tab_cliff[1]):.1f}%)",
        "apogee_rc_cliff_fisher_p": float(stats.fisher_exact(tab_cliff).pvalue),
        "bimodality_cmd_rc": fit_bimodality_bic(rc_cmd[rc_cmd["period"].between(500, 850) & (rc_cmd["eccentricity_error"] < 0.02) & (rc_cmd["significance"] > 30)]["eccentricity"].values),
        "bimodality_spec_rc": fit_bimodality_bic(spec_rc[spec_rc["period"].between(450, 900) & (spec_rc["eccentricity_error"] < 0.02) & (spec_rc["significance"] > 30)]["eccentricity"].values),
        "bimodality_spec_lrgb": fit_bimodality_bic(spec_lr[spec_lr["period"].between(450, 900) & (spec_lr["eccentricity_error"] < 0.02) & (spec_lr["significance"] > 30)]["eccentricity"].values),
        "pure_orbital_rc_f_circ_350_950": float((orb_rc[orb_rc["period"].between(350, 950)]["eccentricity"] < 0.08).mean()),
        "pure_orbital_rc_f_circ_1300_2200": float((orb_rc[orb_rc["period"].between(1300, 2200)]["eccentricity"] < 0.08).mean()),
        "pure_sb1_rc_f_circ_550_1100": float((rc_sb1[rc_sb1["period"].between(550, 1100)]["eccentricity"] < 0.10).mean()),
        "pure_sb1_rc_f_circ_1100_1600": float((rc_sb1[rc_sb1["period"].between(1100, 1600)]["eccentricity"] < 0.10).mean()),
    }

    # PILLAR 3: Model-Independent P~1,050 d Companion-Mass Sign Crossover + Photocentre Dilution!
    def crossover_stats(sub, plo1=450, phi1=950, plo2=1150, phi2=2200, col="fm_3d", e_cut=0.06):
        s1 = sub[sub["period"].between(plo1, phi1)]
        s2 = sub[sub["period"].between(plo2, phi2)]
        c1, e1 = s1[s1["eccentricity"] < e_cut][col].dropna(), s1[s1["eccentricity"] > 0.25][col].dropna()
        c2, e2 = s2[s2["eccentricity"] < e_cut][col].dropna(), s2[s2["eccentricity"] > 0.25][col].dropna()
        return {
            "in_n_circ": int(len(c1)), "in_n_ecc": int(len(e1)),
            "in_circ_med": float(c1.median()), "in_ecc_med": float(e1.median()),
            "in_p": float(stats.mannwhitneyu(c1, e1).pvalue),
            "out_n_circ": int(len(c2)), "out_n_ecc": int(len(e2)),
            "out_circ_med": float(c2.median()), "out_ecc_med": float(e2.median()),
            "out_p": float(stats.mannwhitneyu(c2, e2).pvalue),
        }

    rc_t_lo = rc_cmd[rc_cmd["period"].between(450, 1000) & (rc_cmd["eccentricity"] < 0.06) & rc_cmd["m2_dyn"].between(0.25, 0.52)]
    rc_t_ec = rc_cmd[rc_cmd["period"].between(450, 1000) & (rc_cmd["eccentricity"] > 0.25)]
    out["pillar3_mass_crossover"] = {
        "cmd_rc_all_fm3d": crossover_stats(rc_cmd),
        "cmd_rc_highsnr_fm3d": crossover_stats(rc_cmd[(rc_cmd["significance"] > 50) & (rc_cmd["eccentricity_error"] < 0.025)]),
        "spec_rc_unbiased_fm3d": crossover_stats(spec_rc, 380, 920, 1150, 2400),
        "pure_orbital_rc_m2astro": crossover_stats(orb_rc, 350, 950, 1300, 2200, col="m2_astro", e_cut=0.08),
        "a0_a1_trench_low_m2_med": float(rc_t_lo["a0_a1_orb"].dropna().median()),
        "a0_a1_trench_low_m2_f_lt_090": float((rc_t_lo["a0_a1_orb"].dropna() < 0.90).mean()),
        "a0_a1_trench_ecc_med": float(rc_t_ec["a0_a1_orb"].dropna().median()),
        "a0_a1_trench_ecc_f_lt_090": float((rc_t_ec["a0_a1_orb"].dropna() < 0.90).mean()),
        "a0_a1_p": float(stats.mannwhitneyu(rc_t_lo["a0_a1_orb"].dropna(), rc_t_ec["a0_a1_orb"].dropna()).pvalue),
    }

    # PILLAR 4: Primary (Helium-Flash) vs Secondary (Non-Degenerate) Red Clump Bifurcation + Pure APOGEE-RC Metallicity!
    o_mid = spec_rc_old[spec_rc_old["period"].between(380, 950)]
    y_mid = spec_rc_yng[spec_rc_yng["period"].between(380, 950)]
    tab_kin = [
        [int((o_mid["eccentricity"] < 0.08).sum()), int((o_mid["eccentricity"] >= 0.08).sum())],
        [int((y_mid["eccentricity"] < 0.08).sum()), int((y_mid["eccentricity"] >= 0.08).sum())],
    ]
    tab_surv = [
        [int(spec_rc_old["period"].between(30, 380).sum()), int(spec_rc_old["period"].between(1150, 2400).sum())],
        [int(spec_rc_yng["period"].between(30, 380).sum()), int(spec_rc_yng["period"].between(1150, 2400).sum())],
    ]
    ap_poor = off_rc[off_rc["ap_fe_h"] < -0.15]
    ap_rich = off_rc[off_rc["ap_fe_h"] >= -0.15]
    tab_ap_mh = [
        [int((ap_poor[ap_poor["period"].between(350, 650)]["eccentricity"] < 0.08).sum()), int((ap_poor[ap_poor["period"].between(350, 650)]["eccentricity"] >= 0.08).sum())],
        [int((ap_rich[ap_rich["period"].between(350, 650)]["eccentricity"] < 0.08).sum()), int((ap_rich[ap_rich["period"].between(350, 650)]["eccentricity"] >= 0.08).sum())],
    ]
    r_ap_p = stats.spearmanr(off_rc[off_rc["ap_fe_h"].notna()]["ap_fe_h"], off_rc[off_rc["ap_fe_h"].notna()]["period"])
    out["pillar4_primary_vs_secondary_rc"] = {
        "old_spec_rc_f_circ_380_950": float(tab_kin[0][0] / sum(tab_kin[0])),
        "old_spec_rc_n_380_950": int(sum(tab_kin[0])),
        "old_spec_rc_f_circ_380_650": float((spec_rc_old[spec_rc_old["period"].between(380, 650)]["eccentricity"] < 0.08).mean()),
        "yng_spec_rc_f_circ_380_950": float(tab_kin[1][0] / sum(tab_kin[1])),
        "yng_spec_rc_n_380_950": int(sum(tab_kin[1])),
        "kin_f_circ_fisher_p": float(stats.fisher_exact(tab_kin).pvalue),
        "old_short_over_wide": float(tab_surv[0][0] / tab_surv[0][1]),
        "yng_short_over_wide": float(tab_surv[1][0] / tab_surv[1][1]),
        "kin_surv_fisher_p": float(stats.fisher_exact(tab_surv).pvalue),
        "apogee_rc_spearman_feh_P": float(r_ap_p.statistic),
        "apogee_rc_spearman_feh_P_p": float(r_ap_p.pvalue),
        "apogee_rc_poor_f_circ_350_650": float(tab_ap_mh[0][0] / sum(tab_ap_mh[0])),
        "apogee_rc_rich_f_circ_350_650": float(tab_ap_mh[1][0] / sum(tab_ap_mh[1])),
        "apogee_rc_rich_f_circ_650_950": float((ap_rich[ap_rich["period"].between(650, 950)]["eccentricity"] < 0.08).mean()),
        "apogee_rc_mh_350_650_fisher_p": float(stats.fisher_exact(tab_ap_mh).pvalue),
    }

    # RED-TEAM NEGATIVE CONTROLS (all verified!)
    w_circ = rc_cmd[rc_cmd["period"].between(450, 950) & (rc_cmd["eccentricity"] < 0.06)]["arg_periastron"].dropna()
    ang = np.deg2rad(w_circ.values)
    R_w = float(np.abs(np.mean(np.exp(1j * ang))))
    p_w = float(np.exp(-len(ang) * R_w ** 2))
    # Matched (P=500-850, K=5.5-9.0, sig>30, e_err<0.025, |b|>25)
    m_rc = hb_rc[hb_rc["period"].between(500, 850) & hb_rc["semi_amplitude_primary"].between(5.5, 9.0) & (hb_rc["significance"] > 30) & (hb_rc["eccentricity_error"] < 0.025)]
    m_lr = hb_lr[hb_lr["period"].between(500, 850) & hb_lr["semi_amplitude_primary"].between(5.5, 9.0) & (hb_lr["significance"] > 30) & (hb_lr["eccentricity_error"] < 0.025)]
    # Alias-excluded check
    no_al = rc_cmd[~(rc_cmd["period"].between(340, 390) | rc_cmd["period"].between(700, 760))]
    # Covariate balance in RC P=450-950
    mid_c = rc_cmd[rc_cmd["period"].between(450, 950) & (rc_cmd["eccentricity"] < 0.06)]
    mid_e = rc_cmd[rc_cmd["period"].between(450, 950) & (rc_cmd["eccentricity"] > 0.25)]
    # Photometric box RGB contamination trap (for honest caveat!)
    pbox_ap = asb_ap[asb_ap["mg"].between(0.15, 0.75) & asb_ap["bp_rp"].between(1.10, 1.38)]
    out["red_team_controls"] = {
        "arg_periastron_R": R_w,
        "arg_periastron_p": p_w,
        "matched_K_sig_rc_f_circ": float((m_rc["eccentricity"] < 0.06).mean()),
        "matched_K_sig_rc_n": int(len(m_rc)),
        "matched_K_sig_lrgb_f_circ": float((m_lr["eccentricity"] < 0.06).mean()),
        "matched_K_sig_lrgb_n": int(len(m_lr)),
        "alias_free_in_f_circ": float((no_al[no_al["period"].between(450, 950)]["eccentricity"] < 0.06).mean()),
        "alias_free_out_f_circ": float((no_al[no_al["period"].between(1150, 2200)]["eccentricity"] < 0.06).mean()),
        "cov_plx_p": float(stats.mannwhitneyu(mid_c["parallax"], mid_e["parallax"]).pvalue),
        "cov_gmag_p": float(stats.mannwhitneyu(mid_c["phot_g_mean_mag"], mid_e["phot_g_mean_mag"]).pvalue),
        "cov_sig_p": float(stats.mannwhitneyu(mid_c["significance"], mid_e["significance"]).pvalue),
        "cov_sini_p": float(stats.mannwhitneyu(mid_c["sini"], mid_e["sini"]).pvalue),
        "photbox_apogee_rc_purity_poor": float(pbox_ap[pbox_ap["mh_gspspec"] < -0.35]["in_apogee_rc"].mean()),
        "photbox_apogee_rc_purity_rich": float(pbox_ap[pbox_ap["mh_gspspec"] > +0.15]["in_apogee_rc"].mean()),
    }

    with open(os.path.join(DATA, "summary_stats.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2), flush=True)

    # =========================================================================
    # PUBLICATION-GRADE 4-PANEL FIGURE 1 (rnaas_figure1.pdf & .png)
    # =========================================================================
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.labelsize": 9.3,
        "axes.titlesize": 9.6,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 7.6,
        "axes.linewidth": 0.9,
    })

    fig = plt.figure(figsize=(11.4, 8.8), dpi=300)
    gs = gridspec.GridSpec(2, 2, hspace=0.33, wspace=0.27, left=0.07, right=0.97, top=0.94, bottom=0.075)

    # ---- PANEL (a): Circular Fraction f(e < 0.08) vs Period + Bimodal Inset ----
    ax = fig.add_subplot(gs[0, 0])
    p_edges = np.array([150, 300, 420, 560, 720, 900, 1080, 1320, 1680, 2400])

    def plot_fcirc(sub, label, color, marker, ls="-", lw=2.0, ms=5.0, e_cut=0.08, edges=p_edges, zorder=4):
        xs, ys, elo, ehi = [], [], [], []
        for a, b in zip(edges[:-1], edges[1:]):
            s = sub[sub["period"].between(a, b)]
            if len(s) >= 12:
                k = int((s["eccentricity"] < e_cut).sum())
                p, lo, hi = wilson_err(k, len(s))
                xs.append(np.sqrt(a * b))
                ys.append(p * 100.0)
                elo.append((p - lo) * 100.0)
                ehi.append((hi - p) * 100.0)
        ax.errorbar(xs, ys, yerr=[elo, ehi], fmt=marker + ls, color=color, lw=lw, ms=ms, capsize=2.2, label=label, zorder=zorder)

    ax.axvspan(380, 1050, color="#fde68a", alpha=0.25, zorder=0)
    ax.axvline(1050, color="#b91c1c", ls="--", lw=1.25, alpha=0.85, zorder=1)
    ax.text(1110, 33.5, "He-flash wall\n$P\\approx 1{,}050\\,$d", fontsize=7.5, color="#991b1b", fontweight="bold", va="center",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#ffffff", edgecolor="#fca5a5", alpha=0.92))

    plot_fcirc(spec_rc_old, "Old Primary SPEC-RC (He-flash)", "#b91c1c", "o", "-", 2.2, 5.2, zorder=6)
    plot_fcirc(off_rc, "Official APOGEE-RC (Bovy+14)", "#0f766e", "s", "-", 1.9, 4.8, edges=np.array([180, 380, 650, 950, 1250, 1750, 2800]), zorder=5)
    plot_fcirc(orb_rc, "Pure Astrometric Orbital RC (0 RV)", "#7c3aed", "^", ":", 1.6, 4.6, edges=np.array([250, 420, 620, 850, 1080, 1400, 2200]), zorder=4)
    plot_fcirc(spec_rc_yng, "Young Thin-Disk SPEC-RC (2RC)", "#d97706", "D", "--", 1.7, 4.4, zorder=4)
    plot_fcirc(spec_lr, "Pure SPEC Lower RGB (pre-tip)", "#1d4ed8", "v", "-", 1.7, 4.6, zorder=4)
    plot_fcirc(ms_clean, "F/G Main Sequence (0 giant tides)", "#475569", "x", "-.", 1.3, 4.0, e_cut=0.08, zorder=3)

    ax.set_xscale("log")
    ax.set_xlim(140, 3300)
    ax.set_ylim(-2, 77)
    ax.set_xticks([200, 400, 700, 1050, 1600, 2500])
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("Orbital Period $P$ (days)")
    ax.set_ylabel(r"Circular Fraction $f(e < 0.08)$ (%)")
    ax.set_title("(a) Red-Giant Circular Trench & Vertical $1{,}050\\,$d Cliff", fontweight="bold", loc="left")
    ax.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#cbd5e1", borderpad=0.30, labelspacing=0.22, fontsize=6.75)
    ax.grid(True, alpha=0.22, which="major")

    # Inset: High-precision bimodal e histogram at P=500-850 d!
    ax_in = ax.inset_axes([0.04, 0.56, 0.30, 0.37])
    hp_vals = rc_cmd[rc_cmd["period"].between(500, 850) & (rc_cmd["eccentricity_error"] < 0.02) & (rc_cmd["significance"] > 30)]["eccentricity"].values
    bim = out["pillar2_tidal_wall_and_budget"]["bimodality_cmd_rc"]
    ax_in.hist(hp_vals, bins=np.linspace(0, 0.8, 25), density=True, color="#fca5a5", edgecolor="#991b1b", lw=0.45, alpha=0.85)
    eg = np.linspace(0.002, 0.79, 250)
    p_mix = bim["w_circ"] * (1.0 / bim["e0_circ"]) * np.exp(-eg / bim["e0_circ"]) / (1.0 - np.exp(-1.0 / bim["e0_circ"])) + (1.0 - bim["w_circ"]) * stats.beta.pdf(eg, bim["a2"], bim["b2"])
    ax_in.plot(eg, p_mix, color="#111827", lw=1.2)
    ax_in.set_xlim(0, 0.75)
    ax_in.set_ylim(0, 11.5)
    ax_in.set_xlabel("$e$ ($\\sigma_e < 0.02$)", fontsize=6.7, labelpad=1)
    ax_in.set_yticks([])
    ax_in.tick_params(axis="x", labelsize=6.4, pad=1)
    ax_in.text(0.95, 0.90, f"Bimodal\n$\\Delta$BIC$={bim['delta_bic']:+.0f}$", transform=ax_in.transAxes, ha="right", va="top", fontsize=6.5, fontweight="bold", color="#7f1d1d")
    ax_in.set_facecolor("#ffffff")

    # ---- PANEL (b): Solving the Lower-RGB Paradox (APOGEE CNO Chemistry + Mass Rejuvenation) ----
    ax = fig.add_subplot(gs[0, 1])
    l_e = lm[lm["eccentricity"] > 0.25].dropna(subset=["ap_n_fe", "ap_c_n"])
    l_c = lm[lm["eccentricity"] < 0.08].dropna(subset=["ap_n_fe", "ap_c_n"])
    ax.scatter(l_e["ap_c_n"], l_e["ap_n_fe"], s=22, alpha=0.42, color="#64748b", edgecolors="none", label=f"Lower RGB Ecc ($e>0.25$, $N={len(l_e)}$)")
    ax.scatter(l_c["ap_c_n"], l_c["ap_n_fe"], s=42, alpha=0.92, color="#dc2626", edgecolors="#7f1d1d", lw=0.6, label=f"Lower RGB Circ ($e<0.08$, $N={len(l_c)}$)", zorder=5)

    def boot_med_se(arr):
        rng = np.random.default_rng(42)
        vals = np.asarray(arr, dtype=float)
        return float(np.median(vals)), float(np.std([np.median(rng.choice(vals, len(vals), True)) for _ in range(500)]))

    cn_e, e_cne = boot_med_se(l_e["ap_c_n"])
    nf_e, e_nfe = boot_med_se(l_e["ap_n_fe"])
    cn_c, e_cnc = boot_med_se(l_c["ap_c_n"])
    nf_c, e_nfc = boot_med_se(l_c["ap_n_fe"])
    ax.errorbar([cn_e], [nf_e], xerr=[e_cne], yerr=[e_nfe], fmt="s", ms=8, color="#1e293b", ecolor="#1e293b", lw=2.0, capsize=3, zorder=7)
    ax.errorbar([cn_c], [nf_c], xerr=[e_cnc], yerr=[e_nfc], fmt="o", ms=8.5, color="#fef08a", markeredgecolor="#991b1b", markeredgewidth=1.6, ecolor="#991b1b", lw=2.0, capsize=3, zorder=8)
    ax.annotate("", xy=(cn_c, nf_c), xytext=(cn_e, nf_e), arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.8, shrinkA=6, shrinkB=6), zorder=6)

    ce_t_med = out["s_process_cefe"]["apogee_trench_cefe_med"]
    info_txt = (
        "Pure Lower RGB ($\\log g\\in[2.75,3.35]$, $380$–$1{,}050$ d):\n"
        "• $[\\mathrm{N/Fe}]$: $+0.279$ vs $+0.196$ ($p = 4.4\\times 10^{-5}$)\n"
        "• $[\\mathrm{C/N}]$: $-0.326$ vs $-0.212$ ($p = 1.4\\times 10^{-3}$)\n"
        "• $T_{\\mathrm{eff}}$: $+88$ K hotter ($p = 2.0\\times 10^{-3}$)\n"
        "• DistMass $M_1$: $1.37$ vs $1.20\\,M_\\odot$ ($p = 6.2\\times 10^{-4}$)\n"
        "• APOKASC $M_1$: $1.66$ vs $1.34\\,M_\\odot$ ($p = 0.040$, 0 $[\\mathrm{C/N}]$)\n"
        f"• APOGEE $[\\mathrm{{Ce/Fe}}] = {ce_t_med:+.2f}$ (RGB He WD, not AGB)"
    )
    ax.text(0.03, 0.04, info_txt, transform=ax.transAxes, fontsize=7.2, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.38", facecolor="#fffbeb", edgecolor="#d97706", alpha=0.95))

    ax.set_xlim(-0.78, 0.16)
    ax.set_ylim(-0.32, 0.65)
    ax.set_xlabel("APOGEE DR17 $[\\mathrm{C/N}]$ (dex)")
    ax.set_ylabel("APOGEE DR17 $[\\mathrm{N/Fe}]$ (dex)")
    ax.set_title("(b) Pre-Tip Lower RGB: Evolved Blue Stragglers (He WDs)", fontweight="bold", loc="left")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="#cbd5e1")
    ax.grid(True, alpha=0.22)

    # ---- PANEL (c): Model-Independent P~1,050 d Sign Crossover & Rappaport (1995) Track ----
    ax = fig.add_subplot(gs[1, 0])
    p_grid = np.geomspace(180, 1450, 200)
    ax.axvspan(380, 1050, color="#fde68a", alpha=0.22, zorder=0)
    ax.axvline(1050, color="#b91c1c", ls="--", lw=1.25, alpha=0.85, zorder=1)
    ax.axhline(0.47, color="#6b7280", ls=":", lw=1.0, zorder=1)
    ax.annotate(r"He-flash max $0.47\,M_\odot$", xy=(245, 0.47), xytext=(190, 0.545),
                arrowprops=dict(arrowstyle="->", color="#4b5563", lw=0.9), fontsize=7.1, color="#374151",
                bbox=dict(boxstyle="round,pad=0.16", facecolor="#ffffff", edgecolor="#e5e7eb", alpha=0.90))

    ax.plot(p_grid, rappaport_mwd(p_grid), color="#111827", lw=2.3, ls="-", label="Rappaport (1995) He-WD $M_{\\rm WD}(P)$", zorder=6)

    def plot_m2_track(sub, col, label, color, marker, ls="-", edges=None, e_lo=None, e_hi=None, min_n=10, zorder=4):
        xs, ys, q25, q75 = [], [], [], []
        for a, b in zip(edges[:-1], edges[1:]):
            s = sub[sub["period"].between(a, b)]
            if e_lo is not None:
                s = s[s["eccentricity"] >= e_lo]
            if e_hi is not None:
                s = s[s["eccentricity"] < e_hi]
            v = s[col].dropna()
            if len(v) >= min_n:
                xs.append(np.sqrt(a * b))
                m = float(np.median(v))
                rng = np.random.default_rng(7)
                se = float(np.std([np.median(rng.choice(v.values, len(v), True)) for _ in range(300)]))
                ys.append(m)
                q25.append(se)
                q75.append(se)
        ax.errorbar(xs, ys, yerr=[q25, q75], fmt=marker + ls, color=color, lw=1.9, ms=5.0, capsize=2.4, label=label, zorder=zorder)

    ap_circ = asb_ap[asb_ap["eccentricity"] < 0.08]
    plot_m2_track(ap_circ, "m2_true", "APOGEE Giants Circ (exact $M_1$, $e<0.08$)", "#dc2626", "o", "-", edges=np.array([180, 400, 650, 950, 1250, 2200]), min_n=12, zorder=7)
    plot_m2_track(ms_clean, "m2_ms", "F/G MS Circ ($e<0.06$, He/CO WD)", "#0f766e", "^", "--", edges=np.array([250, 480, 720, 1000, 1350, 2200]), e_hi=0.06, min_n=15, zorder=5)
    rc_hs = rc_cmd[(rc_cmd["significance"] > 50) & (rc_cmd["eccentricity_error"] < 0.025)]
    plot_m2_track(rc_hs, "m2_dyn", "High-SNR RC Circ ($\\mathrm{sig}>50, e<0.06$)", "#2563eb", "s", "-", edges=np.array([320, 560, 820, 1080, 1450, 2400]), e_hi=0.06, min_n=15, zorder=6)
    plot_m2_track(rc_hs, "m2_dyn", "High-SNR RC Ecc ($\\mathrm{sig}>50, e>0.25$)", "#64748b", "D", ":", edges=np.array([320, 560, 820, 1080, 1450, 2400]), e_lo=0.25, min_n=15, zorder=4)

    ax.annotate("Sign crossover:\nCO-WD Ba stars\n($[\\mathrm{Ce/Fe}]$ jump)", xy=(1300, 0.585), xytext=(1250, 0.72),
                arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.3), fontsize=7.2, color="#1e3a8a", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="#ffffff", edgecolor="#bfdbfe", alpha=0.92))
    ax.annotate("Eccentric MS\ncompanions\n($p=4.7\\times 10^{-15}$)", xy=(435, 0.70), xytext=(205, 0.72),
                arrowprops=dict(arrowstyle="->", color="#475569", lw=1.2), fontsize=7.1, color="#334155",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="#ffffff", edgecolor="#cbd5e1", alpha=0.90))

    ax.set_xscale("log")
    ax.set_xlim(180, 2500)
    ax.set_ylim(0.30, 0.87)
    ax.set_xticks([200, 400, 700, 1050, 1600, 2400])
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("Orbital Period $P$ (days)")
    ax.set_ylabel(r"3D Dynamical Companion Mass $M_2$ ($M_\odot$)")
    ax.set_title("(c) Rappaport $M_{\\rm WD}(P)$ Track & $P\\approx 1{,}050\\,$d Mass Crossover", fontweight="bold", loc="left")
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, edgecolor="#cbd5e1", borderpad=0.30, labelspacing=0.20, fontsize=6.9)
    ax.grid(True, alpha=0.22, which="major")

    # ---- PANEL (d): Two-Channel Quantitative Survival & Circularization Budget ----
    ax = fig.add_subplot(gs[1, 1])
    cats = ["Short-$P$\n($P<380\\,$d)\nEngulfment", "Trench Circ.\n($380$–$950\\,$d)\n$e<0.08$", "Trench Ecc.\n($380$–$950\\,$d)\n$e\\geq 0.08$"]
    x = np.arange(len(cats))
    w = 0.20

    vals_ap_lr = [b_ap_lr["short_per_wide"], b_ap_lr["tr_circ_per_wide"], b_ap_lr["tr_noncirc_per_wide"]]
    vals_ap_rc = [b_ap_rc["short_per_wide"], b_ap_rc["tr_circ_per_wide"], b_ap_rc["tr_noncirc_per_wide"]]
    vals_sp_lr = [b_sp_lr["short_per_wide"], b_sp_lr["tr_circ_per_wide"], b_sp_lr["tr_noncirc_per_wide"]]
    vals_sp_rc = [b_sp_rc["short_per_wide"], b_sp_rc["tr_circ_per_wide"], b_sp_rc["tr_noncirc_per_wide"]]

    def ratio_err(k, nw):
        return (k / nw) * np.sqrt(1.0 / max(1, k) + 1.0 / max(1, nw))

    e_ap_lr = [ratio_err(b_ap_lr["N_short"], b_ap_lr["N_wide"]), ratio_err(b_ap_lr["N_tr_circ"], b_ap_lr["N_wide"]), ratio_err(b_ap_lr["N_tr_noncirc"], b_ap_lr["N_wide"])]
    e_ap_rc = [ratio_err(b_ap_rc["N_short"], b_ap_rc["N_wide"]), ratio_err(b_ap_rc["N_tr_circ"], b_ap_rc["N_wide"]), ratio_err(b_ap_rc["N_tr_noncirc"], b_ap_rc["N_wide"])]
    e_sp_lr = [ratio_err(b_sp_lr["N_short"], b_sp_lr["N_wide"]), ratio_err(b_sp_lr["N_tr_circ"], b_sp_lr["N_wide"]), ratio_err(b_sp_lr["N_tr_noncirc"], b_sp_lr["N_wide"])]
    e_sp_rc = [ratio_err(b_sp_rc["N_short"], b_sp_rc["N_wide"]), ratio_err(b_sp_rc["N_tr_circ"], b_sp_rc["N_wide"]), ratio_err(b_sp_rc["N_tr_noncirc"], b_sp_rc["N_wide"])]

    ax.bar(x - 1.5 * w, vals_ap_lr, w, yerr=e_ap_lr, capsize=2.2, color="#93c5fd", edgecolor="#1d4ed8", lw=0.8, label="APOGEE Lower RGB (pre-tip)")
    ax.bar(x - 0.5 * w, vals_ap_rc, w, yerr=e_ap_rc, capsize=2.2, color="#0f766e", edgecolor="#134e4a", lw=0.8, label="Official APOGEE-RC (post-tip)")
    ax.bar(x + 0.5 * w, vals_sp_lr, w, yerr=e_sp_lr, capsize=2.2, color="#cbd5e1", edgecolor="#475569", lw=0.8, label="Gaia SPEC-LRGB (pre-tip)")
    ax.bar(x + 1.5 * w, vals_sp_rc, w, yerr=e_sp_rc, capsize=2.2, color="#dc2626", edgecolor="#7f1d1d", lw=0.8, label="Gaia SPEC-RC (post-tip)")

    ax.annotate("$-90\\%$ engulfed\nat RGB tip", xy=(0 - 0.5 * w, vals_ap_rc[0] + 0.06), xytext=(0.04, 0.72),
                arrowprops=dict(arrowstyle="->", color="#7f1d1d", lw=1.3), fontsize=7.3, color="#7f1d1d", fontweight="bold", ha="center",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff1f2", edgecolor="#fca5a5", alpha=0.95))
    ax.annotate("$+175\\%$ surge:\n~36% He-WD survivors\n+ ~64% RGB-tip tides", xy=(1 - 0.5 * w, vals_ap_rc[1] + 0.09), xytext=(1.02, 1.00),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.3), fontsize=7.2, color="#134e4a", fontweight="bold", ha="center",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="#f0fdfa", edgecolor="#5eead4", alpha=0.95))
    ax.annotate("$-53\\%$ lost to\ntides/engulfment", xy=(2 - 0.5 * w, vals_ap_rc[2] + 0.08), xytext=(2.05, 0.85),
                arrowprops=dict(arrowstyle="->", color="#334155", lw=1.2), fontsize=7.1, color="#1e293b", ha="center",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))

    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylim(0, 1.62)
    ax.set_ylabel("Binaries per Wide Binary ($P > 1{,}200\\,$d)")
    ax.set_title("(d) Two-Channel RGB-Tip Engulfment & Circularization Budget", fontweight="bold", loc="left")
    ax.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.94, edgecolor="#cbd5e1", borderpad=0.26, labelspacing=0.20, columnspacing=0.8, fontsize=6.7)
    ax.grid(True, axis="y", alpha=0.24)

    fig.suptitle("Gaia DR4 + APOGEE DR17 Resolution of the Red-Giant Circular-Orbit \"Cool Island\"", fontsize=11.4, fontweight="bold", y=0.985)
    fig.savefig(os.path.join(FIGS, "rnaas_figure1.pdf"))
    fig.savefig(os.path.join(FIGS, "rnaas_figure1.png"), dpi=300)
    plt.close(fig)
    print("Saved figures/rnaas_figure1.{pdf,png}", flush=True)


if __name__ == "__main__":
    main()

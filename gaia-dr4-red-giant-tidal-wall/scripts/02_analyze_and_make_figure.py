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


def fit_ecc_mixture_bic(vals: np.ndarray) -> dict:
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
    df = pd.read_csv(os.path.join(DATA, "gaia_dr4_giant_orbits.csv.gz"), dtype={"flags_gspspec": str})
    orb = pd.read_csv(os.path.join(DATA, "gaia_dr4_pure_orbital.csv.gz"))
    ms = pd.read_csv(os.path.join(DATA, "gaia_dr4_fg_ms_control.csv.gz"))
    xap = pd.read_csv(os.path.join(DATA, "apogee_dr17_distmass_xmatch.csv.gz"), dtype={"flags_gspspec": str})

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
    spec_lr = gsp[gsp["logg_gspspec"].between(2.75, 3.35) & (gsp["dteff_gsp"] < 30.0) & gsp["mg"].between(1.3, 2.6)].copy()
    spec_rc_old = spec_rc[(spec_rc["w_vel"].abs() > 30.0) | (spec_rc["alphafe_gspspec"] > 0.12)].copy()
    spec_rc_yng = spec_rc[(spec_rc["w_vel"].abs() < 12.0) & (spec_rc["z_gal"].abs() < 180.0) & (spec_rc["alphafe_gspspec"] < 0.06)].copy()

    # Pure SB1 GSP-Spec samples on the exact same ridgeline & luminosity bounds
    sb1_g = df[(df["solution_type"] == "SB1") & df["teff_gspspec"].notna() & df["logg_gspspec"].notna() & df["mh_gspspec"].notna()].copy()
    sb1_g["dteff_gsp"] = sb1_g["teff_gspspec"] - (coef[0] + coef[1] * (sb1_g["logg_gspspec"] - 2.45) + coef[2] * sb1_g["mh_gspspec"])
    sb1_spec_rc = sb1_g[sb1_g["logg_gspspec"].between(2.20, 2.75) & (sb1_g["dteff_gsp"] > 80.0) & sb1_g["mg"].between(-0.1, 0.95)].copy()
    sb1_spec_lr = sb1_g[sb1_g["logg_gspspec"].between(2.75, 3.35) & (sb1_g["dteff_gsp"] < 30.0) & sb1_g["mg"].between(1.3, 2.6)].copy()

    # CMD RC & High-|b| controls
    rc_cmd = asb[asb["mg"].between(0.15, 0.75) & asb["bp_rp"].between(1.10, 1.38)].copy()
    rc_sb1 = df[(df["solution_type"] == "SB1") & df["mg"].between(0.15, 0.75) & df["bp_rp"].between(1.10, 1.38)].copy()
    hb = asb[asb["b"].abs() > 25.0]
    hb_rc = hb[hb["mg"].between(0.20, 0.75) & hb["bp_rp"].between(1.10, 1.36)]
    hb_lr = hb[hb["mg"].between(1.30, 2.20) & hb["bp_rp"].between(0.95, 1.32)]

    # APOGEE DR17 AstroSpectroSB1 subsets (clean M_G > 1.3 lower RGB + alpha-rich split)
    asb_ap = xap[(xap["solution_type"] == "AstroSpectroSB1") & (xap["sini"] > 0.35)].copy()
    has_aspcapflag = "ap_aspcapflag" in asb_ap.columns
    if has_aspcapflag:
        asb_ap = asb_ap[(asb_ap["ap_aspcapflag"].fillna(0).astype(np.int64) & (1 << 23)) == 0].copy()
    off_rc = asb_ap[asb_ap["in_apogee_rc"]].copy()
    pure_lr_unfiltered = asb_ap[(~asb_ap["in_apogee_rc"]) & asb_ap["ap_logg"].between(2.75, 3.35)].copy()
    pure_lr = pure_lr_unfiltered[pure_lr_unfiltered["mg"] > 1.3].copy()
    pure_lr_alpha = pure_lr[pure_lr["ap_mg_fe"] > 0.12].copy()
    pure_lr_lowalpha = pure_lr[pure_lr["ap_mg_fe"] <= 0.12].copy()

    # -------------------------------------------------------------------------
    # COMPUTE ALL SUMMARY STATISTICS
    # -------------------------------------------------------------------------
    def mw_cmp(c_df: pd.DataFrame, e_df: pd.DataFrame, col: str) -> dict:
        a = c_df[col].dropna()
        b = e_df[col].dropna()
        p = float(stats.mannwhitneyu(a, b).pvalue) if (len(a) >= 3 and len(b) >= 3) else np.nan
        return {
            "circ_n": int(len(a)),
            "ecc_n": int(len(b)),
            "circ_med": float(a.median()) if len(a) else np.nan,
            "ecc_med": float(b.median()) if len(b) else np.nan,
            "p": p,
        }

    out = {
        "counts": {
            "total_gaia_dr4_giants": int(len(df)),
            "asb1_giants": int((df["solution_type"] == "AstroSpectroSB1").sum()),
            "sb1_giants": int((df["solution_type"] == "SB1").sum()),
            "pure_orbital_total": int(len(orb)),
            "pure_orbital_rc": int(len(orb_rc)),
            "fg_ms_clean": int(len(ms_clean)),
            "apogee_xmatch_total": int(len(xap)),
            "apogee_aspcapflag_filtered": bool(has_aspcapflag),
            "official_apogee_rc": int(len(off_rc)),
            "pure_apogee_lower_rgb_unfiltered": int(len(pure_lr_unfiltered)),
            "pure_apogee_lower_rgb": int(len(pure_lr)),
            "pure_apogee_lower_rgb_alpha_rich": int(len(pure_lr_alpha)),
            "pure_apogee_lower_rgb_alpha_poor": int(len(pure_lr_lowalpha)),
            "spec_rc_dr4": int(len(spec_rc)),
            "spec_lrgb_dr4": int(len(spec_lr)),
            "spec_rc_old": int(len(spec_rc_old)),
            "spec_rc_young": int(len(spec_rc_yng)),
            "cmd_rc_asb1": int(len(rc_cmd)),
        },
        "gsp_rgb_ridgeline": {"intercept": float(coef[0]), "slope_logg": float(coef[1]), "slope_mh": float(coef[2]), "N_fit": int(len(ref))},
    }

    # PILLAR 1: Channel 1 Pre-Tip Lower RGB (Audit of MG<=1.3 clump leak + Clean MG>1.3 Gaia & APOGEE alpha-rich splits)
    lm_u = pure_lr_unfiltered[pure_lr_unfiltered["period"].between(380, 1050)]
    lc_u, le_u = lm_u[lm_u["eccentricity"] < 0.08], lm_u[lm_u["eccentricity"] > 0.25]

    lm = pure_lr[pure_lr["period"].between(380, 1050)]
    lc, le = lm[lm["eccentricity"] < 0.08], lm[lm["eccentricity"] > 0.25]

    lm_al = pure_lr_alpha[pure_lr_alpha["period"].between(380, 1050)]
    lc_al, le_al = lm_al[lm_al["eccentricity"] < 0.08], lm_al[lm_al["eccentricity"] > 0.25]

    lm_lo = pure_lr_lowalpha[pure_lr_lowalpha["period"].between(380, 1050)]
    lc_lo, le_lo = lm_lo[lm_lo["eccentricity"] < 0.08], lm_lo[lm_lo["eccentricity"] > 0.25]

    slm = spec_lr[spec_lr["period"].between(380, 1050)]
    slc, sle = slm[slm["eccentricity"] < 0.08], slm[slm["eccentricity"] > 0.25]

    kep_sub = asb_ap[asb_ap["period"].between(400, 1000) & (asb_ap["eccentricity"] < 0.08) & asb_ap["m1_exact"].notna()]
    kep_rho = stats.spearmanr(kep_sub["m1_exact"], kep_sub["fm_3d"])

    ak_clean = lm[lm["m1_ak"].notna()]
    ak_clean_c = int((ak_clean["eccentricity"] < 0.08).sum())
    ak_clean_e = int((ak_clean["eccentricity"] > 0.25).sum())

    out["pillar1_lower_rgb_he_wd"] = {
        "unfiltered_380_1050": {
            "n_tot": int(len(lm_u)),
            "n_circ": int(len(lc_u)),
            "n_ecc": int(len(le_u)),
            "mg_le_13_circ_count": int((lc_u["mg"] <= 1.3).sum()),
            "mg_le_13_circ_frac": float((lc_u["mg"] <= 1.3).mean()),
            "mg_le_13_ecc_count": int((le_u["mg"] <= 1.3).sum()),
            "mg_le_13_ecc_frac": float((le_u["mg"] <= 1.3).mean()),
        },
        "clean_pooled_380_1050": {
            "n_tot": int(len(lm)),
            "n_circ": int(len(lc)),
            "n_ecc": int(len(le)),
            "f_circ": float(len(lc) / max(1, len(lm))),
            "mg": mw_cmp(lc, le, "mg"),
            "ap_n_fe": mw_cmp(lc, le, "ap_n_fe"),
            "ap_c_n": mw_cmp(lc, le, "ap_c_n"),
            "ap_teff": mw_cmp(lc, le, "ap_teff"),
            "m1_exact": mw_cmp(lc, le, "m1_exact"),
            "m2_dyn": mw_cmp(lc, le, "m2_dyn"),
            "m2_true": mw_cmp(lc, le, "m2_true"),
            "apokasc_n_circ": ak_clean_c,
            "apokasc_n_ecc": ak_clean_e,
        },
        "clean_alpha_rich_380_1050": {
            "n_tot": int(len(lm_al)),
            "n_circ": int(len(lc_al)),
            "n_ecc": int(len(le_al)),
            "f_circ": float(len(lc_al) / max(1, len(lm_al))),
            "mg": mw_cmp(lc_al, le_al, "mg"),
            "ap_n_fe": mw_cmp(lc_al, le_al, "ap_n_fe"),
            "ap_c_n": mw_cmp(lc_al, le_al, "ap_c_n"),
            "ap_teff": mw_cmp(lc_al, le_al, "ap_teff"),
            "m1_exact": mw_cmp(lc_al, le_al, "m1_exact"),
            "m2_dyn": mw_cmp(lc_al, le_al, "m2_dyn"),
            "m2_true": mw_cmp(lc_al, le_al, "m2_true"),
        },
        "clean_alpha_poor_380_1050": {
            "n_tot": int(len(lm_lo)),
            "n_circ": int(len(lc_lo)),
            "n_ecc": int(len(le_lo)),
            "f_circ": float(len(lc_lo) / max(1, len(lm_lo))),
            "mg": mw_cmp(lc_lo, le_lo, "mg"),
            "ap_n_fe": mw_cmp(lc_lo, le_lo, "ap_n_fe"),
            "ap_c_n": mw_cmp(lc_lo, le_lo, "ap_c_n"),
            "m1_exact": mw_cmp(lc_lo, le_lo, "m1_exact"),
            "m2_dyn": mw_cmp(lc_lo, le_lo, "m2_dyn"),
        },
        "gaia_spec_lrgb_380_1050": {
            "n_tot": int(len(slm)),
            "n_circ": int(len(slc)),
            "n_ecc": int(len(sle)),
            "f_circ": float(len(slc) / max(1, len(slm))),
            "m2_dyn": mw_cmp(slc, sle, "m2_dyn"),
            "fm_3d": mw_cmp(slc, sle, "fm_3d"),
            "dteff_gsp": mw_cmp(slc, sle, "dteff_gsp"),
            "teff_gspspec": mw_cmp(slc, sle, "teff_gspspec"),
            "mg": mw_cmp(slc, sle, "mg"),
        },
        "keplerian_wd_circ_n": int(len(kep_sub)),
        "keplerian_wd_circ_rho": float(kep_rho.statistic),
        "keplerian_wd_circ_p": float(kep_rho.pvalue),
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

    # s-process [Ce/Fe] comparison (raw-non-null calibrated GSP-Spec + zero-flag13 + exact APOGEE Fisher test!)
    rc_ce = rc_cmd[rc_cmd["cefe_gspspec"].notna() & rc_cmd["cefe_gspspec_calib"].notna()].copy()
    rc_ce_fl = rc_ce[rc_ce["flags_gspspec"].fillna("").str.slice(0, 13) == ("0" * 13)].copy()

    def ce_cmp(sub: pd.DataFrame) -> dict:
        tc = sub[sub["period"].between(450, 1000) & (sub["eccentricity"] < 0.06) & sub["m2_dyn"].between(0.25, 0.52)]["cefe_gspspec_calib"].dropna()
        te = sub[sub["period"].between(450, 1000) & (sub["eccentricity"] > 0.25)]["cefe_gspspec_calib"].dropna()
        wc = sub[sub["period"].between(1150, 2400) & (sub["eccentricity"] < 0.08)]["cefe_gspspec_calib"].dropna()
        we = sub[sub["period"].between(1150, 2400) & (sub["eccentricity"] > 0.25)]["cefe_gspspec_calib"].dropna()
        return {
            "trench_circ_med": float(tc.median()),
            "trench_ecc_med": float(te.median()),
            "trench_circ_n": int(len(tc)),
            "trench_ecc_n": int(len(te)),
            "trench_p": float(stats.mannwhitneyu(tc, te).pvalue),
            "wide_circ_med": float(wc.median()),
            "wide_ecc_med": float(we.median()),
            "wide_circ_n": int(len(wc)),
            "wide_ecc_n": int(len(we)),
            "wide_p": float(stats.mannwhitneyu(wc, we).pvalue),
        }

    ce_raw = ce_cmp(rc_ce)
    ce_f13 = ce_cmp(rc_ce_fl)
    ap_rc_cmd = asb_ap[asb_ap["mg"].between(0.15, 0.75) & asb_ap["bp_rp"].between(1.10, 1.38)].copy()
    ap_t_lo = ap_rc_cmd[ap_rc_cmd["period"].between(450, 1000) & (ap_rc_cmd["eccentricity"] < 0.06) & ap_rc_cmd["m2_dyn"].between(0.25, 0.52)]["ap_ce_fe"].dropna()
    ap_w_ci = ap_rc_cmd[ap_rc_cmd["period"].between(1150, 2400) & (ap_rc_cmd["eccentricity"] < 0.08)]["ap_ce_fe"].dropna()
    ap_t_k = int((ap_t_lo > 0.25).sum())
    ap_w_k = int((ap_w_ci > 0.25).sum())
    ap_ce_tab = [[ap_t_k, int(len(ap_t_lo) - ap_t_k)], [ap_w_k, int(len(ap_w_ci) - ap_w_k)]]
    out["s_process_cefe"] = {
        "dr4_trench_circ_med": ce_raw["trench_circ_med"],
        "dr4_trench_ecc_med": ce_raw["trench_ecc_med"],
        "dr4_trench_circ_n": ce_raw["trench_circ_n"],
        "dr4_trench_ecc_n": ce_raw["trench_ecc_n"],
        "dr4_trench_p": ce_raw["trench_p"],
        "dr4_wide_circ_med": ce_raw["wide_circ_med"],
        "dr4_wide_ecc_med": ce_raw["wide_ecc_med"],
        "dr4_wide_circ_n": ce_raw["wide_circ_n"],
        "dr4_wide_ecc_n": ce_raw["wide_ecc_n"],
        "dr4_wide_p": ce_raw["wide_p"],
        "dr4_trench_circ_clean13_med": ce_f13["trench_circ_med"],
        "dr4_trench_ecc_clean13_med": ce_f13["trench_ecc_med"],
        "dr4_trench_clean13_n": ce_f13["trench_circ_n"],
        "dr4_trench_clean13_p": ce_f13["trench_p"],
        "dr4_wide_circ_clean13_med": ce_f13["wide_circ_med"],
        "dr4_wide_ecc_clean13_med": ce_f13["wide_ecc_med"],
        "dr4_wide_circ_clean13_n": ce_f13["wide_circ_n"],
        "dr4_wide_ecc_clean13_n": ce_f13["wide_ecc_n"],
        "dr4_wide_clean13_p": ce_f13["wide_p"],
        "apogee_trench_cefe_med": float(ap_t_lo.median()),
        "apogee_trench_gt_025_k": ap_t_k,
        "apogee_trench_n": int(len(ap_t_lo)),
        "apogee_trench_f_ce_gt_025": float((ap_t_lo > 0.25).mean()),
        "apogee_wide_cefe_med": float(ap_w_ci.median()),
        "apogee_wide_gt_025_k": ap_w_k,
        "apogee_wide_n": int(len(ap_w_ci)),
        "apogee_wide_f_ce_gt_025": float((ap_w_ci > 0.25).mean()),
        "apogee_mw_p": float(stats.mannwhitneyu(ap_t_lo, ap_w_ci).pvalue),
        "apogee_gt_025_fisher_p": float(stats.fisher_exact(ap_ce_tab).pvalue),
    }

    # PILLAR 2: Unified Two-Channel Budget (30-380 / 380-950 / 1250-3000 d) & Vertical 1,050 d Cliff
    def budget(sub: pd.DataFrame, p_tr_hi: float = 950, p_w_lo: float = 1250, p_w_hi: float = 3000) -> dict:
        nw = int(sub["period"].between(p_w_lo, p_w_hi).sum())
        ns = int(sub["period"].between(30, 380).sum())
        tr = sub[sub["period"].between(380, p_tr_hi)]
        nc = int((tr["eccentricity"] < 0.08).sum())
        ne = int((tr["eccentricity"] >= 0.08).sum())
        return {
            "N_wide": nw,
            "N_short": ns,
            "short_per_wide": ns / max(1, nw),
            "N_tr_circ": nc,
            "tr_circ_per_wide": nc / max(1, nw),
            "N_tr_noncirc": ne,
            "tr_noncirc_per_wide": ne / max(1, nw),
            "f_circ_tr": nc / max(1, nc + ne),
        }

    def cliff_stats(sub: pd.DataFrame, lo1: float = 650, hi1: float = 950, lo2: float = 1250, hi2: float = 1750) -> dict:
        s1 = sub[sub["period"].between(lo1, hi1)]
        s2 = sub[sub["period"].between(lo2, hi2)]
        tab = [
            [int((s1["eccentricity"] < 0.08).sum()), int((s1["eccentricity"] >= 0.08).sum())],
            [int((s2["eccentricity"] < 0.08).sum()), int((s2["eccentricity"] >= 0.08).sum())],
        ]
        n1, n2 = sum(tab[0]), sum(tab[1])
        return {
            "in_str": f"{tab[0][0]}/{n1} ({100.0 * tab[0][0] / max(1, n1):.1f}%)",
            "out_str": f"{tab[1][0]}/{n2} ({100.0 * tab[1][0] / max(1, n2):.1f}%)",
            "in_k": tab[0][0], "in_n": n1,
            "out_k": tab[1][0], "out_n": n2,
            "fisher_p": float(stats.fisher_exact(tab).pvalue),
        }

    b_ap_lr = budget(pure_lr)
    b_ap_rc = budget(off_rc)
    b_sp_lr = budget(spec_lr)
    b_sp_rc = budget(spec_rc)
    b_sp_old = budget(spec_rc_old)
    b_sp_lr_plx = budget(spec_lr[spec_lr["parallax"].between(0.8, 1.5)])
    b_sp_rc_plx = budget(spec_rc[spec_rc["parallax"].between(0.8, 1.5)])
    b_sb1_lr = budget(sb1_spec_lr)
    b_sb1_rc = budget(sb1_spec_rc)

    c_ap_rc = cliff_stats(off_rc, 650, 950, 1250, 1750)
    c_sp_rc = cliff_stats(spec_rc, 650, 950, 1250, 1750)
    c_sp_old = cliff_stats(spec_rc_old, 650, 950, 1250, 1750)
    c_sp_rc_wide = cliff_stats(spec_rc, 380, 950, 1250, 3000)

    out["pillar2_tidal_wall_and_budget"] = {
        "apogee_lrgb_budget": b_ap_lr,
        "apogee_rc_budget": b_ap_rc,
        "spec_lrgb_budget": b_sp_lr,
        "spec_rc_budget": b_sp_rc,
        "spec_rc_old_budget": b_sp_old,
        "spec_lrgb_plx08_15_budget": b_sp_lr_plx,
        "spec_rc_plx08_15_budget": b_sp_rc_plx,
        "sb1_spec_lrgb_budget": b_sb1_lr,
        "sb1_spec_rc_budget": b_sb1_rc,
        "apogee_rc_engulfment_drop_pct": float(100.0 * (1.0 - b_ap_rc["short_per_wide"] / b_ap_lr["short_per_wide"])),
        "apogee_rc_circ_surge_pct": float(100.0 * (b_ap_rc["tr_circ_per_wide"] / b_ap_lr["tr_circ_per_wide"] - 1.0)),
        "apogee_rc_noncirc_drop_pct": float(100.0 * (1.0 - b_ap_rc["tr_noncirc_per_wide"] / b_ap_lr["tr_noncirc_per_wide"])),
        "apogee_rc_preexisting_hewd_share_pct": float(100.0 * b_ap_lr["tr_circ_per_wide"] / b_ap_rc["tr_circ_per_wide"]),
        "spec_rc_engulfment_drop_pct": float(100.0 * (1.0 - b_sp_rc["short_per_wide"] / b_sp_lr["short_per_wide"])),
        "spec_rc_circ_surge_pct": float(100.0 * (b_sp_rc["tr_circ_per_wide"] / b_sp_lr["tr_circ_per_wide"] - 1.0)),
        "spec_rc_noncirc_drop_pct": float(100.0 * (1.0 - b_sp_rc["tr_noncirc_per_wide"] / b_sp_lr["tr_noncirc_per_wide"])),
        "spec_rc_preexisting_hewd_share_pct": float(100.0 * b_sp_lr["tr_circ_per_wide"] / b_sp_rc["tr_circ_per_wide"]),
        "spec_rc_old_engulfment_drop_pct": float(100.0 * (1.0 - b_sp_old["short_per_wide"] / b_sp_lr["short_per_wide"])),
        "spec_rc_old_circ_surge_pct": float(100.0 * (b_sp_old["tr_circ_per_wide"] / b_sp_lr["tr_circ_per_wide"] - 1.0)),
        "spec_rc_old_preexisting_hewd_share_pct": float(100.0 * b_sp_lr["tr_circ_per_wide"] / b_sp_old["tr_circ_per_wide"]),
        "spec_rc_plx08_15_engulfment_drop_pct": float(100.0 * (1.0 - b_sp_rc_plx["short_per_wide"] / b_sp_lr_plx["short_per_wide"])),
        "spec_rc_plx08_15_preexisting_hewd_share_pct": float(100.0 * b_sp_lr_plx["tr_circ_per_wide"] / b_sp_rc_plx["tr_circ_per_wide"]),
        "sb1_spec_rc_engulfment_drop_pct": float(100.0 * (1.0 - b_sb1_rc["short_per_wide"] / b_sb1_lr["short_per_wide"])),
        "sb1_spec_rc_preexisting_hewd_share_pct": float(100.0 * b_sb1_lr["tr_circ_per_wide"] / b_sb1_rc["tr_circ_per_wide"]),
        "apogee_rc_cliff_650_950": c_ap_rc["in_str"],
        "apogee_rc_cliff_1250_1750": c_ap_rc["out_str"],
        "apogee_rc_cliff_fisher_p": c_ap_rc["fisher_p"],
        "spec_rc_cliff_650_950": c_sp_rc["in_str"],
        "spec_rc_cliff_1250_1750": c_sp_rc["out_str"],
        "spec_rc_cliff_fisher_p": c_sp_rc["fisher_p"],
        "spec_rc_cliff_380_950_vs_1250_3000_p": c_sp_rc_wide["fisher_p"],
        "spec_rc_old_cliff_650_950": c_sp_old["in_str"],
        "spec_rc_old_cliff_1250_1750": c_sp_old["out_str"],
        "spec_rc_old_cliff_fisher_p": c_sp_old["fisher_p"],
        "ecc_mixture_cmd_rc": fit_ecc_mixture_bic(rc_cmd[rc_cmd["period"].between(500, 850) & (rc_cmd["eccentricity_error"] < 0.02) & (rc_cmd["significance"] > 30)]["eccentricity"].values),
        "ecc_mixture_spec_rc": fit_ecc_mixture_bic(spec_rc[spec_rc["period"].between(450, 900) & (spec_rc["eccentricity_error"] < 0.02) & (spec_rc["significance"] > 30)]["eccentricity"].values),
        "ecc_mixture_spec_lrgb": fit_ecc_mixture_bic(spec_lr[spec_lr["period"].between(450, 900) & (spec_lr["eccentricity_error"] < 0.02) & (spec_lr["significance"] > 30)]["eccentricity"].values),
        "pure_orbital_rc_f_circ_350_950": float((orb_rc[orb_rc["period"].between(350, 950)]["eccentricity"] < 0.08).mean()),
        "pure_orbital_rc_f_circ_1300_2200": float((orb_rc[orb_rc["period"].between(1300, 2200)]["eccentricity"] < 0.08).mean()),
        "pure_sb1_rc_f_circ_550_1100": float((rc_sb1[rc_sb1["period"].between(550, 1100)]["eccentricity"] < 0.10).mean()),
        "pure_sb1_rc_f_circ_1100_1600": float((rc_sb1[rc_sb1["period"].between(1100, 1600)]["eccentricity"] < 0.10).mean()),
    }

    # PILLAR 3: Model-Independent P~1,050 d Companion-Mass Sign Crossover + Matched a0/a1 Check!
    def crossover_stats(sub: pd.DataFrame, plo1=450, phi1=950, plo2=1150, phi2=2200, col="fm_3d", e_cut=0.06) -> dict:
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

    rc_t_lo_c = rc_cmd[rc_cmd["period"].between(450, 1000) & (rc_cmd["eccentricity"] < 0.06) & rc_cmd["m2_dyn"].between(0.25, 0.52)]["a0_a1_orb"].dropna()
    rc_t_lo_e = rc_cmd[rc_cmd["period"].between(450, 1000) & (rc_cmd["eccentricity"] > 0.25) & rc_cmd["m2_dyn"].between(0.25, 0.52)]["a0_a1_orb"].dropna()
    rc_t_hi_c = rc_cmd[rc_cmd["period"].between(450, 1000) & (rc_cmd["eccentricity"] < 0.06) & (rc_cmd["m2_dyn"] > 0.52)]["a0_a1_orb"].dropna()
    rc_t_hi_e = rc_cmd[rc_cmd["period"].between(450, 1000) & (rc_cmd["eccentricity"] > 0.25) & (rc_cmd["m2_dyn"] > 0.52)]["a0_a1_orb"].dropna()
    cmd_tr_c = ap_rc_cmd[ap_rc_cmd["period"].between(450, 950) & (ap_rc_cmd["eccentricity"] < 0.06)]
    cmd_tr_e = ap_rc_cmd[ap_rc_cmd["period"].between(450, 950) & (ap_rc_cmd["eccentricity"] > 0.25)]
    out["pillar3_mass_crossover"] = {
        "cmd_rc_all_fm3d": crossover_stats(rc_cmd),
        "cmd_rc_highsnr_fm3d": crossover_stats(rc_cmd[(rc_cmd["significance"] > 50) & (rc_cmd["eccentricity_error"] < 0.025)]),
        "spec_rc_unbiased_fm3d": crossover_stats(spec_rc, 380, 920, 1150, 2400),
        "spec_rc_old_fm3d": crossover_stats(spec_rc_old, 380, 920, 1150, 2400),
        "pure_orbital_rc_m2astro": crossover_stats(orb_rc, 350, 950, 1300, 2200, col="m2_astro", e_cut=0.08),
        "cmd_rc_apogee_rc_purity_circ": float(cmd_tr_c["in_apogee_rc"].mean()),
        "cmd_rc_apogee_rc_purity_circ_n": int(len(cmd_tr_c)),
        "cmd_rc_apogee_rc_purity_ecc": float(cmd_tr_e["in_apogee_rc"].mean()),
        "cmd_rc_apogee_rc_purity_ecc_n": int(len(cmd_tr_e)),
        "a0_a1_matched_low_m2": {
            "n_circ": int(len(rc_t_lo_c)), "n_ecc": int(len(rc_t_lo_e)),
            "circ_med": float(rc_t_lo_c.median()), "ecc_med": float(rc_t_lo_e.median()),
            "circ_f_lt_090": float((rc_t_lo_c < 0.90).mean()), "ecc_f_lt_090": float((rc_t_lo_e < 0.90).mean()),
            "p": float(stats.mannwhitneyu(rc_t_lo_c, rc_t_lo_e).pvalue),
        },
        "a0_a1_matched_high_m2": {
            "n_circ": int(len(rc_t_hi_c)), "n_ecc": int(len(rc_t_hi_e)),
            "circ_med": float(rc_t_hi_c.median()), "ecc_med": float(rc_t_hi_e.median()),
            "circ_f_lt_090": float((rc_t_hi_c < 0.90).mean()), "ecc_f_lt_090": float((rc_t_hi_e < 0.90).mean()),
            "p": float(stats.mannwhitneyu(rc_t_hi_c, rc_t_hi_e).pvalue),
        },
    }

    # PILLAR 4: Primary (Helium-Flash) vs Secondary (Non-Degenerate) Red Clump Bifurcation + Controls!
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

    def mh_slice(lo: float, hi: float) -> dict:
        o = spec_rc_old[spec_rc_old["mh_gspspec"].between(lo, hi) & spec_rc_old["period"].between(380, 950)]
        y = spec_rc_yng[spec_rc_yng["mh_gspspec"].between(lo, hi) & spec_rc_yng["period"].between(380, 950)]
        t = [[int((o["eccentricity"] < 0.08).sum()), int((o["eccentricity"] >= 0.08).sum())],
             [int((y["eccentricity"] < 0.08).sum()), int((y["eccentricity"] >= 0.08).sum())]]
        return {
            "old_k": t[0][0], "old_n": sum(t[0]), "old_f_circ": float(t[0][0] / max(1, sum(t[0]))),
            "yng_k": t[1][0], "yng_n": sum(t[1]), "yng_f_circ": float(t[1][0] / max(1, sum(t[1]))),
            "fisher_p": float(stats.fisher_exact(t).pvalue),
        }

    o20 = spec_rc_old[(spec_rc_old["b"].abs() > 20.0) & spec_rc_old["period"].between(380, 950)]
    y20 = spec_rc_yng[(spec_rc_yng["b"].abs() > 20.0) & spec_rc_yng["period"].between(380, 950)]
    t20 = [[int((o20["eccentricity"] < 0.08).sum()), int((o20["eccentricity"] >= 0.08).sum())],
           [int((y20["eccentricity"] < 0.08).sum()), int((y20["eccentricity"] >= 0.08).sum())]]

    dm_1 = off_rc[off_rc["m1_exact"].between(0.7, 1.8) & off_rc["period"].between(380, 950)]
    dm_2 = off_rc[(off_rc["m1_exact"] > 2.0) & off_rc["period"].between(380, 950)]
    tdm_off = [[int((dm_1["eccentricity"] < 0.08).sum()), int((dm_1["eccentricity"] >= 0.08).sum())],
               [int((dm_2["eccentricity"] < 0.08).sum()), int((dm_2["eccentricity"] >= 0.08).sum())]]

    rcm1 = ap_rc_cmd[ap_rc_cmd["m1_exact"].between(0.7, 1.8) & ap_rc_cmd["period"].between(380, 950)]
    rcm2 = ap_rc_cmd[(ap_rc_cmd["m1_exact"] > 2.0) & ap_rc_cmd["period"].between(380, 950)]
    tdm_cmd = [[int((rcm1["eccentricity"] < 0.08).sum()), int((rcm1["eccentricity"] >= 0.08).sum())],
               [int((rcm2["eccentricity"] < 0.08).sum()), int((rcm2["eccentricity"] >= 0.08).sum())]]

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
        "fixed_mh_m025_p005": mh_slice(-0.25, 0.05),
        "fixed_mh_m015_p015": mh_slice(-0.15, 0.15),
        "high_lat_b_gt_20": {
            "old_k": t20[0][0], "old_n": sum(t20[0]), "old_f_circ": float(t20[0][0] / max(1, sum(t20[0]))),
            "yng_k": t20[1][0], "yng_n": sum(t20[1]), "yng_f_circ": float(t20[1][0] / max(1, sum(t20[1]))),
            "fisher_p": float(stats.fisher_exact(t20).pvalue),
        },
        "distmass_m1_apogee_rc": {
            "1rc_k": tdm_off[0][0], "1rc_n": sum(tdm_off[0]), "1rc_f_circ": float(tdm_off[0][0] / max(1, sum(tdm_off[0]))),
            "2rc_k": tdm_off[1][0], "2rc_n": sum(tdm_off[1]), "2rc_f_circ": float(tdm_off[1][0] / max(1, sum(tdm_off[1]))),
            "fisher_p": float(stats.fisher_exact(tdm_off).pvalue),
        },
        "distmass_m1_cmd_rc": {
            "1rc_k": tdm_cmd[0][0], "1rc_n": sum(tdm_cmd[0]), "1rc_f_circ": float(tdm_cmd[0][0] / max(1, sum(tdm_cmd[0]))),
            "2rc_k": tdm_cmd[1][0], "2rc_n": sum(tdm_cmd[1]), "2rc_f_circ": float(tdm_cmd[1][0] / max(1, sum(tdm_cmd[1]))),
            "fisher_p": float(stats.fisher_exact(tdm_cmd).pvalue),
        },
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
    # Photometric box RGB contamination trap & APOGEE-GSP-Spec Teff consistency check
    pbox_ap = asb_ap[asb_ap["mg"].between(0.15, 0.75) & asb_ap["bp_rp"].between(1.10, 1.38)]
    dt_xap = (xap["ap_teff"] - xap["teff_gspspec"]).abs().dropna()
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
        "apogee_gspspec_abs_dteff_med_k": float(dt_xap.median()),
        "apogee_gspspec_abs_dteff_p99_k": float(dt_xap.quantile(0.99)),
        "apogee_gspspec_abs_dteff_gt500_count": int((dt_xap > 500.0).sum()),
        "apogee_gspspec_abs_dteff_n": int(len(dt_xap)),
        "apogee_gspspec_abs_dteff_gt500_frac": float((dt_xap > 500.0).mean()),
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
    plot_fcirc(spec_lr, "Pure SPEC Lower RGB ($M_G>1.3$)", "#1d4ed8", "v", "-", 1.7, 4.6, zorder=4)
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

    # Inset: High-precision two-component e mixture at P=500-850 d!
    ax_in = ax.inset_axes([0.04, 0.56, 0.30, 0.37])
    hp_vals = rc_cmd[rc_cmd["period"].between(500, 850) & (rc_cmd["eccentricity_error"] < 0.02) & (rc_cmd["significance"] > 30)]["eccentricity"].values
    bim = out["pillar2_tidal_wall_and_budget"]["ecc_mixture_cmd_rc"]
    ax_in.hist(hp_vals, bins=np.linspace(0, 0.8, 25), density=True, color="#fca5a5", edgecolor="#991b1b", lw=0.45, alpha=0.85)
    eg = np.linspace(0.002, 0.79, 250)
    p_mix = bim["w_circ"] * (1.0 / bim["e0_circ"]) * np.exp(-eg / bim["e0_circ"]) / (1.0 - np.exp(-1.0 / bim["e0_circ"])) + (1.0 - bim["w_circ"]) * stats.beta.pdf(eg, bim["a2"], bim["b2"])
    ax_in.plot(eg, p_mix, color="#111827", lw=1.2)
    ax_in.set_xlim(0, 0.75)
    ax_in.set_ylim(0, 11.5)
    ax_in.set_xlabel("$e$ ($\\sigma_e < 0.02$)", fontsize=6.7, labelpad=1)
    ax_in.set_yticks([])
    ax_in.tick_params(axis="x", labelsize=6.4, pad=1)
    ax_in.text(0.95, 0.90, f"2-comp. mix\n$\\Delta$BIC$={bim['delta_bic']:+.0f}$", transform=ax_in.transAxes, ha="right", va="top", fontsize=6.4, fontweight="bold", color="#7f1d1d")
    ax_in.set_facecolor("#ffffff")

    def fmt_p_tex(p: float) -> str:
        if not np.isfinite(p):
            return "\\mathrm{n/a}"
        if p >= 0.01:
            return f"{p:.3f}"
        exp = int(np.floor(np.log10(p)))
        mant = p / (10.0 ** exp)
        return f"{mant:.1f}\\times 10^{{{exp}}}"

    # ---- PANEL (b): Clean Pre-Tip Lower RGB (M_G > 1.3): alpha-rich APOGEE + Gaia SPEC-LRGB ----
    ax = fig.add_subplot(gs[0, 1])
    l_bg = lm_lo[lm_lo["eccentricity"].notna()].dropna(subset=["ap_n_fe", "ap_c_n"])
    l_e = lc_al_e = le_al.dropna(subset=["ap_n_fe", "ap_c_n"])
    l_c = lc_al.dropna(subset=["ap_n_fe", "ap_c_n"])
    ax.scatter(l_bg["ap_c_n"], l_bg["ap_n_fe"], s=16, alpha=0.35, color="#cbd5e1", edgecolors="none",
               label=f"$\\alpha$-poor LRGB ($M_G>1.3$, $N={len(l_bg)}$)", zorder=2)
    ax.scatter(l_e["ap_c_n"], l_e["ap_n_fe"], s=28, alpha=0.68, color="#475569", edgecolors="none",
               label=f"$\\alpha$-rich LRGB Ecc ($N={len(l_e)}$)", zorder=4)
    ax.scatter(l_c["ap_c_n"], l_c["ap_n_fe"], s=54, alpha=0.95, color="#dc2626", edgecolors="#7f1d1d", lw=0.7,
               label=f"$\\alpha$-rich LRGB Circ ($N={len(l_c)}$)", zorder=6)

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
    ax.annotate("", xy=(cn_c, nf_c), xytext=(cn_e, nf_e), arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.8, shrinkA=6, shrinkB=6), zorder=7)

    p1_al = out["pillar1_lower_rgb_he_wd"]["clean_alpha_rich_380_1050"]
    p1_gsp = out["pillar1_lower_rgb_he_wd"]["gaia_spec_lrgb_380_1050"]
    ce_st = out["s_process_cefe"]
    info_txt = (
        f"Clean Lower RGB ($M_G>1.3$, $380$–$1{{,}}050$ d):\n"
        f"• $\\alpha$-rich $[\\mathrm{{N/Fe}}]$: ${p1_al['ap_n_fe']['circ_med']:+.3f}$ vs ${p1_al['ap_n_fe']['ecc_med']:+.3f}$ ($p={fmt_p_tex(p1_al['ap_n_fe']['p'])}$)\n"
        f"• $\\alpha$-rich $[\\mathrm{{C/N}}]$: ${p1_al['ap_c_n']['circ_med']:+.3f}$ vs ${p1_al['ap_c_n']['ecc_med']:+.3f}$ ($p={fmt_p_tex(p1_al['ap_c_n']['p'])}$)\n"
        f"• $\\alpha$-rich $M_1$: ${p1_al['m1_exact']['circ_med']:.2f}$ vs ${p1_al['m1_exact']['ecc_med']:.2f}\\,M_\\odot$ ($p={fmt_p_tex(p1_al['m1_exact']['p'])}$)\n"
        f"• Gaia LRGB $M_2$: ${p1_gsp['m2_dyn']['circ_med']:.2f}$ vs ${p1_gsp['m2_dyn']['ecc_med']:.2f}\\,M_\\odot$ ($p={fmt_p_tex(p1_gsp['m2_dyn']['p'])}$)\n"
        f"• Gaia LRGB $\\Delta T_{{\\rm eff}}$: $+{p1_gsp['dteff_gsp']['circ_med'] - p1_gsp['dteff_gsp']['ecc_med']:.0f}\\,$K ($p={fmt_p_tex(p1_gsp['dteff_gsp']['p'])}$)\n"
        f"• DR4 $[\\mathrm{{Ce/Fe}}]$: Trench null vs Wide ${ce_st['dr4_wide_circ_med']:+.2f}$ ($p={fmt_p_tex(ce_st['dr4_wide_p'])}$)"
    )
    ax.text(0.03, 0.04, info_txt, transform=ax.transAxes, fontsize=6.7, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.34", facecolor="#fffbeb", edgecolor="#d97706", alpha=0.95), zorder=9)

    ax.set_xlim(-0.78, 0.18)
    ax.set_ylim(-0.34, 0.66)
    ax.set_xlabel("APOGEE DR17 $[\\mathrm{C/N}]$ (dex)")
    ax.set_ylabel("APOGEE DR17 $[\\mathrm{N/Fe}]$ (dex)")
    ax.set_title("(b) Pre-Tip Lower RGB ($M_G>1.3$): Evolved Blue Stragglers", fontweight="bold", loc="left")
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#cbd5e1", fontsize=6.9, borderpad=0.28, labelspacing=0.22)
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

    plot_m2_track(spec_lr, "m2_dyn", "SPEC-LRGB ($M_G>1.3$) Circ ($e<0.08$)", "#dc2626", "o", "-", edges=np.array([180, 400, 650, 950, 1300, 2200]), e_hi=0.08, min_n=10, zorder=7)
    plot_m2_track(ms_clean, "m2_ms", "F/G MS Circ ($e<0.06$, He/CO WD)", "#0f766e", "^", "--", edges=np.array([250, 480, 720, 1000, 1350, 2200]), e_hi=0.06, min_n=15, zorder=5)
    rc_hs = rc_cmd[(rc_cmd["significance"] > 50) & (rc_cmd["eccentricity_error"] < 0.025)]
    plot_m2_track(rc_hs, "m2_dyn", "High-SNR CMD-RC Circ ($\\mathrm{sig}>50, e<0.06$)", "#2563eb", "s", "-", edges=np.array([320, 560, 820, 1080, 1450, 2400]), e_hi=0.06, min_n=15, zorder=6)
    plot_m2_track(rc_hs, "m2_dyn", "High-SNR CMD-RC Ecc ($\\mathrm{sig}>50, e>0.25$)", "#64748b", "D", ":", edges=np.array([320, 560, 820, 1080, 1450, 2400]), e_lo=0.25, min_n=15, zorder=4)

    cr_hs = out["pillar3_mass_crossover"]["cmd_rc_highsnr_fm3d"]
    ax.annotate(f"Sign crossover:\nCO-WD Ba stars\n($p={fmt_p_tex(cr_hs['out_p'])}$)", xy=(1300, 0.585), xytext=(1250, 0.72),
                arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.3), fontsize=7.0, color="#1e3a8a", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="#ffffff", edgecolor="#bfdbfe", alpha=0.92))
    ax.annotate(f"Eccentric 2RC/MS\ncompanions\n($p={fmt_p_tex(cr_hs['in_p'])}$)", xy=(435, 0.70), xytext=(205, 0.72),
                arrowprops=dict(arrowstyle="->", color="#475569", lw=1.2), fontsize=7.0, color="#334155",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="#ffffff", edgecolor="#cbd5e1", alpha=0.90))

    ax.set_xscale("log")
    ax.set_xlim(180, 2500)
    ax.set_ylim(0.20, 0.88)
    ax.set_xticks([200, 400, 700, 1050, 1600, 2400])
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("Orbital Period $P$ (days)")
    ax.set_ylabel(r"3D Dynamical Companion Mass $M_2$ ($M_\odot$)")
    ax.set_title("(c) Rappaport $M_{\\rm WD}(P)$ Track & $P\\approx 1{,}050\\,$d Mass Crossover", fontweight="bold", loc="left")
    ax.legend(loc="lower right", frameon=True, framealpha=0.95, edgecolor="#cbd5e1", borderpad=0.25, labelspacing=0.18, fontsize=6.35)
    ax.grid(True, alpha=0.22, which="major")

    # ---- PANEL (d): Unified Two-Channel Survival & Circularization Budget (30-380 / 380-950 / 1250-3000 d) ----
    ax = fig.add_subplot(gs[1, 1])
    cats = ["Short-$P$\n($30$–$380\\,$d)\nEngulfment", "Trench Circ.\n($380$–$950\\,$d)\n$e<0.08$", "Trench Ecc.\n($380$–$950\\,$d)\n$e\\geq 0.08$"]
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

    ax.bar(x - 1.5 * w, vals_ap_lr, w, yerr=e_ap_lr, capsize=2.2, color="#93c5fd", edgecolor="#1d4ed8", lw=0.8, label="APOGEE LRGB ($M_G>1.3$)")
    ax.bar(x - 0.5 * w, vals_ap_rc, w, yerr=e_ap_rc, capsize=2.2, color="#0f766e", edgecolor="#134e4a", lw=0.8, label="Official APOGEE-RC (1RC)")
    ax.bar(x + 0.5 * w, vals_sp_lr, w, yerr=e_sp_lr, capsize=2.2, color="#cbd5e1", edgecolor="#475569", lw=0.8, label="Gaia SPEC-LRGB ($M_G>1.3$)")
    ax.bar(x + 1.5 * w, vals_sp_rc, w, yerr=e_sp_rc, capsize=2.2, color="#dc2626", edgecolor="#7f1d1d", lw=0.8, label="Gaia SPEC-RC (all RC)")

    p2 = out["pillar2_tidal_wall_and_budget"]
    ax.annotate(f"$-{p2['apogee_rc_engulfment_drop_pct']:.0f}\\%$ (1RC) / $-{p2['spec_rc_engulfment_drop_pct']:.0f}\\%$ (RC)\nengulfed at RGB tip",
                xy=(0 - 0.5 * w, vals_ap_rc[0] + 0.06), xytext=(0.06, 0.68),
                arrowprops=dict(arrowstyle="->", color="#7f1d1d", lw=1.3), fontsize=6.6, color="#7f1d1d", fontweight="bold", ha="center",
                bbox=dict(boxstyle="round,pad=0.22", facecolor="#fff1f2", edgecolor="#fca5a5", alpha=0.95))
    ax.annotate(f"$+{p2['apogee_rc_circ_surge_pct']:.0f}\\%$ (1RC) / $+{p2['spec_rc_circ_surge_pct']:.0f}\\%$ (RC):\n~{p2['apogee_rc_preexisting_hewd_share_pct']:.0f}% (1RC) / ~{p2['spec_rc_preexisting_hewd_share_pct']:.0f}% (RC) He WD\n+ RGB-tip tides",
                xy=(1 - 0.5 * w, vals_ap_rc[1] + 0.08), xytext=(0.93, 0.99),
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.3), fontsize=6.4, color="#134e4a", fontweight="bold", ha="center",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="#f0fdfa", edgecolor="#5eead4", alpha=0.95))
    ax.annotate(f"$-{p2['apogee_rc_noncirc_drop_pct']:.0f}\\%$ (1RC) / $-{p2['spec_rc_noncirc_drop_pct']:.0f}\\%$ (RC)\nlost to tides/engulfment",
                xy=(2 - 0.5 * w, vals_ap_rc[2] + 0.07), xytext=(2.02, 0.89),
                arrowprops=dict(arrowstyle="->", color="#334155", lw=1.2), fontsize=6.5, color="#1e293b", ha="center",
                bbox=dict(boxstyle="round,pad=0.20", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.95))

    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylim(0, 1.88)
    ax.set_ylabel("Binaries per Wide Binary ($1{,}250$–$3{,}000\\,$d)")
    ax.set_title("(d) Two-Channel RGB-Tip Engulfment & Circularization Budget", fontweight="bold", loc="left")
    ax.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.94, edgecolor="#cbd5e1", borderpad=0.26, labelspacing=0.20, columnspacing=0.8, fontsize=6.6)
    ax.grid(True, axis="y", alpha=0.24)

    fig.suptitle("Gaia DR4 + APOGEE DR17 Resolution of the Red-Giant Circular-Orbit \"Cool Island\"", fontsize=11.4, fontweight="bold", y=0.985)
    fig.savefig(os.path.join(FIGS, "rnaas_figure1.pdf"))
    fig.savefig(os.path.join(FIGS, "rnaas_figure1.png"), dpi=300)
    plt.close(fig)
    print("Saved figures/rnaas_figure1.{pdf,png}", flush=True)


if __name__ == "__main__":
    main()

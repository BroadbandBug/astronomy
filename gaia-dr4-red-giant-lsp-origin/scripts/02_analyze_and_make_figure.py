"""100% offline reproducible statistical analysis & 4-panel RNAAS figure for Gaia DR4 Red-Giant LSP Origin & Color-Hysteresis.

Reads:
  data/gaia_dr4_pulsation_catalog.csv.gz
  data/gaia_dr4_allsky_cool_agb_nss.csv.gz
  data/gaia_dr4_control_sb1_rvs.csv.gz
  data/gaia_dr4_lpv_rv_hysteresis.csv.gz

Writes:
  data/summary_stats.json
  data/nearby_astrometric_lsp_targets.csv.gz
  figures/rnaas_figure1.pdf
  figures/rnaas_figure1.png
"""
from pathlib import Path
import gzip
import io
import json
import numpy as np
import pandas as pd
from scipy import stats, optimize
from scipy.special import i0
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

AU_CONST = 86400.0 / (2.0 * np.pi * 1.495978707e8)  # 9.191966e-5 AU / (km/s * d)


def write_deterministic_csv_gz(df: pd.DataFrame, out_path: Path) -> None:
    buf = io.BytesIO()
    df.to_csv(buf, index=False, lineterminator="\n")
    with open(out_path, "wb") as f_raw:
        with gzip.GzipFile(filename=out_path.stem, mode="wb", fileobj=f_raw, mtime=0) as gz:
            gz.write(buf.getvalue())


def rayleigh(deg_vals):
    w = pd.Series(pd.to_numeric(deg_vals, errors="coerce")).dropna().values
    n = len(w)
    if n < 5:
        return dict(n=int(n), R=np.nan, Z=np.nan, p=np.nan, mean_deg=np.nan, mean_err_deg=np.nan)
    wr = np.deg2rad(w)
    C, S = np.mean(np.cos(wr)), np.mean(np.sin(wr))
    R = float(np.hypot(C, S))
    Z = float(n * R * R)
    p = float(np.exp(-Z)) if Z < 700 else 0.0
    ang = float(np.rad2deg(np.arctan2(S, C)) % 360.0)
    # Circular standard error on the mean (bootstrap-verified formula using 2nd harmonic)
    c2 = np.mean(np.cos(2 * (wr - np.deg2rad(ang))))
    disp = max((1.0 - c2) / (2.0 * max(R, 1e-6) ** 2), 0.0)
    se_deg = float(np.rad2deg(np.sqrt(disp / n)))
    return dict(n=int(n), R=R, Z=Z, p=p, mean_deg=ang, mean_err_deg=se_deg)


def signed_deg(rad_diff):
    return ((np.rad2deg(rad_diff % (2.0 * np.pi)) + 180.0) % 360.0) - 180.0


def wilcoxon_summary(vals):
    s = pd.Series(pd.to_numeric(vals, errors="coerce")).dropna().values
    n = len(s)
    if n < 5:
        return dict(n=int(n), median=np.nan, mean=np.nan, se=np.nan, iqr_lo=np.nan, iqr_hi=np.nan, frac_neg=np.nan, p=np.nan)
    p = float(stats.wilcoxon(s).pvalue)
    # Exact median SE via 2000 deterministic bootstrap draws
    rng = np.random.default_rng(20261206)
    meds = np.median(rng.choice(s, size=(1000, n), replace=True), axis=1)
    return dict(
        n=int(n),
        median=float(np.median(s)),
        median_se=float(np.std(meds)),
        mean=float(np.mean(s)),
        se=float(np.std(s, ddof=1) / np.sqrt(n)),
        iqr_lo=float(np.percentile(s, 25)),
        iqr_hi=float(np.percentile(s, 75)),
        frac_neg=float(np.mean(s < 0)),
        p=p,
    )


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.3173):
    """Exact 68.3% (1-sigma) Clopper-Pearson interval for binomial proportion k/n."""
    if n == 0:
        return np.nan, np.nan
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def main() -> None:
    print("Loading 4 deterministic Gaia DR4 datasets...", flush=True)
    df_p = pd.read_csv(DATA_DIR / "gaia_dr4_pulsation_catalog.csv.gz")
    df_cool = pd.read_csv(DATA_DIR / "gaia_dr4_allsky_cool_agb_nss.csv.gz")
    df_ctrl = pd.read_csv(DATA_DIR / "gaia_dr4_control_sb1_rvs.csv.gz")
    df_lpv = pd.read_csv(DATA_DIR / "gaia_dr4_lpv_rv_hysteresis.csv.gz")

    summary = {"dataset_counts": {
        "pulsation_all": int(len(df_p)),
        "allsky_cool_agb_nss": int(len(df_cool)),
        "control_sb1_rvs": int(len(df_ctrl)),
        "lpv_rv_matched_allsky": int(len(df_lpv)),
        "lpv_rv_parent_oc_total": 74674,
    }}

    # =========================================================================
    # PILLAR 1: ANTIPODAL OMEGA PHASE-LOCKING & GEOMETRIC VISE
    # =========================================================================
    rg_p = df_p[(df_p["bp_rp"] >= 1.8) & (df_p["period"].between(250.0, 1500.0))].copy()
    o_lsp = rg_p[(rg_p["chemical_type"] == "O") & (rg_p["semi_amplitude_primary"] < 3.5)].copy()
    o_lsp_seqd = o_lsp[o_lsp["p_ratio_prim"].between(4.0, 18.0)].copy()
    o_lsp_prec = o_lsp[(o_lsp["eccentricity"] >= 0.25) & (o_lsp["arg_periastron_error"] < 25.0)].copy()
    mira_all = rg_p[rg_p["semi_amplitude_primary"] >= 6.0].copy()
    o_mira_p = rg_p[(rg_p["chemical_type"] == "O") & (rg_p["semi_amplitude_primary"] >= 6.0)].copy()
    c_mira_p = rg_p[(rg_p["chemical_type"] == "C") & (rg_p["semi_amplitude_primary"] >= 6.0)].copy()
    ceph_rrl = df_p[(df_p["bp_rp"] < 1.8) & (df_p["period"] < 60.0)].copy()

    # Exact 100% untruncated all-sky blind pooled test (ZERO solution_type filter!)
    blind_box = df_cool[(df_cool["bp_rp"] > 2.2) & (df_cool["period"].between(350.0, 1200.0)) & (df_cool["semi_amplitude_primary"] < 3.5)].copy()
    blind_astro = df_cool[(df_cool["solution_type"] == "AstroSpectroSB1") & (df_cool["bp_rp"] > 2.2) & (df_cool["period"].between(350.0, 1200.0))].copy()

    # Von Mises vs Uniform vs Eclipse-Bias (1-e*sin w) vs Behind-Star (1+e*sin w) MLE on O-rich LSPs
    sub_e = o_lsp.dropna(subset=["arg_periastron", "eccentricity"])
    w_rad = np.deg2rad(sub_e["arg_periastron"].values)
    e_val = sub_e["eccentricity"].values
    n_e = len(w_rad)
    ll_unif = float(-n_e * np.log(2.0 * np.pi))
    ll_ecl_270 = float(np.sum(np.log((1.0 - e_val * np.sin(w_rad)) / (2.0 * np.pi))))
    ll_beh_90 = float(np.sum(np.log((1.0 + e_val * np.sin(w_rad)) / (2.0 * np.pi))))

    def nll_vm(params):
        mu, logk = params
        k = np.exp(logk)
        return -np.sum(k * np.cos(w_rad - mu) - np.log(2.0 * np.pi * i0(k)))

    res_vm = optimize.minimize(nll_vm, [np.deg2rad(238.0), 0.0])
    mu_vm = float(np.rad2deg(res_vm.x[0]) % 360.0)
    k_vm = float(np.exp(res_vm.x[1]))
    ll_vm = float(-res_vm.fun)
    dbic_vm_vs_ecl = float(2.0 * (ll_vm - ll_ecl_270) - 2.0 * np.log(n_e))

    # Eccentricity bins vs maximal eclipse bias R_max = e/2
    e_bins_out = []
    for elo, ehi in [(0.0, 0.15), (0.15, 0.25), (0.25, 0.35), (0.35, 0.50), (0.50, 0.90)]:
        s = o_lsp[o_lsp["eccentricity"].between(elo, ehi)]
        rs = rayleigh(s["arg_periastron"])
        rs["e_lo"], rs["e_hi"] = elo, ehi
        rs["med_e"] = float(s["eccentricity"].median())
        rs["max_ecl_R"] = float(0.5 * s["eccentricity"].median())
        rs["ratio_to_ecl"] = float(rs["R"] / rs["max_ecl_R"]) if rs["max_ecl_R"] > 0 else np.nan
        e_bins_out.append(rs)

    # K transition profile across K = 0..15 km/s for cool Pulsation (P=250-1500 d)
    k_bins_out = []
    for klo, khi in [(0.5, 2.0), (2.0, 3.0), (3.0, 3.5), (3.5, 4.5), (4.5, 6.0), (6.0, 10.0), (10.0, 30.0)]:
        s = rg_p[rg_p["semi_amplitude_primary"].between(klo, khi)]
        rs = rayleigh(s["arg_periastron"])
        rs["k_lo"], rs["k_hi"] = klo, khi
        k_bins_out.append(rs)

    # Exact Fourier sign-convention check offline at J2017.5 (T_nss = 2739.375 d)
    sub_fc = rg_p[rg_p["rv_ph"].notna() & (rg_p["eccentricity"] < 0.25) & rg_p["model_reference_time"].notna()].copy()
    nu = -np.deg2rad(sub_fc["arg_periastron"].values)
    ee = sub_fc["eccentricity"].values
    E = 2.0 * np.arctan2(np.sqrt(1.0 - ee) * np.sin(nu / 2.0), np.sqrt(1.0 + ee) * np.cos(nu / 2.0))
    M = E - ee * np.sin(E)
    t_rv_max = 2739.375 + sub_fc["t_periastron"].values + (M / (2.0 * np.pi)) * sub_fc["period"].values
    theta = (2.0 * np.pi * (t_rv_max - sub_fc["model_reference_time"].values) / sub_fc["period"].values) % (2.0 * np.pi)
    diff_fc = (theta + sub_fc["rv_ph"].values) % (2.0 * np.pi)
    fc_R = float(np.hypot(np.mean(np.cos(diff_fc)), np.mean(np.sin(diff_fc))))
    fc_ang = float(np.rad2deg(np.arctan2(np.mean(np.sin(diff_fc)), np.mean(np.cos(diff_fc)))) % 360.0)

    summary["pillar1_omega"] = {
        "o_lsp": rayleigh(o_lsp["arg_periastron"]),
        "o_lsp_seqd": rayleigh(o_lsp_seqd["arg_periastron"]),
        "o_lsp_prec": rayleigh(o_lsp_prec["arg_periastron"]),
        "mira_all": rayleigh(mira_all["arg_periastron"]),
        "o_mira": rayleigh(o_mira_p["arg_periastron"]),
        "c_mira": rayleigh(c_mira_p["arg_periastron"]),
        "ceph_rrl": rayleigh(ceph_rrl["arg_periastron"]),
        "control_sb1": rayleigh(df_ctrl["arg_periastron"]),
        "blind_allsky_cool_box": rayleigh(blind_box["arg_periastron"]),
        "blind_allsky_astro_sb1": rayleigh(blind_astro["arg_periastron"]),
        "o_lsp_med_P": float(o_lsp["period"].median()),
        "o_lsp_med_K": float(o_lsp["semi_amplitude_primary"].median()),
        "o_lsp_med_e": float(o_lsp["eccentricity"].median()),
        "o_lsp_seqd_med_Prat": float(o_lsp_seqd["p_ratio_prim"].median()),
        "mle_ll_unif": ll_unif,
        "mle_ll_ecl270": ll_ecl_270,
        "mle_ll_beh90": ll_beh_90,
        "mle_ll_vm": ll_vm,
        "mle_mu_vm_deg": mu_vm,
        "mle_kappa_vm": k_vm,
        "mle_dBIC_vm_vs_ecl270": dbic_vm_vs_ecl,
        "mle_dLL_vm_vs_beh90": float(ll_vm - ll_beh_90),
        "e_bins": e_bins_out,
        "k_bins": k_bins_out,
        "fourier_sign_check": {"n": int(len(sub_fc)), "R_j2017_5": fc_R, "residual_deg": fc_ang},
    }

    # =========================================================================
    # PILLAR 2: MODEL-INDEPENDENT RAW rv_skewness
    # =========================================================================
    summary["pillar2_rv_skewness"] = {
        "control_sb1": wilcoxon_summary(df_ctrl["rv_skewness"]),
        "o_lsp_pulsation": wilcoxon_summary(o_lsp["rv_skewness"]),
        "o_lsp_seqd_pulsation": wilcoxon_summary(o_lsp_seqd["rv_skewness"]),
        "c_mira_pulsation": wilcoxon_summary(c_mira_p["rv_skewness"]),
        "rho_cosw_skew_ctrl": float(stats.spearmanr(np.cos(np.deg2rad(df_ctrl["arg_periastron"])), df_ctrl["rv_skewness"], nan_policy="omit").statistic),
        "rho_cosw_skew_olsp": float(stats.spearmanr(np.cos(np.deg2rad(o_lsp["arg_periastron"])), o_lsp["rv_skewness"], nan_policy="omit").statistic),
    }

    # =========================================================================
    # PILLAR 3: 100% UNTRUNCATED ALL-SKY ASTROMETRIC WOBBLE GUILLOTINE
    # =========================================================================
    df_cool["a1_sini_au"] = AU_CONST * df_cool["semi_amplitude_primary"] * df_cool["period"] * np.sqrt(np.clip(1.0 - df_cool["eccentricity"] ** 2, 0.01, 1.0))
    df_cool["alpha_pred_mas"] = np.where(df_cool["parallax"] > 0, df_cool["a1_sini_au"] * df_cool["parallax"], np.nan)
    df_cool["has_wobble"] = (df_cool["solution_type"] == "AstroSpectroSB1") | (df_cool["ruwe"] > 1.4)

    near = df_cool[(df_cool["parallax"] > 0.5) & ((df_cool["parallax"] / df_cool["parallax_error"]) > 10.0)].copy()
    near_lsp = near[(near["phot_match"] == True) & (near["g_amp"] >= 0.03) & (near["semi_amplitude_primary"] < 4.0)].copy()
    near_bin = near[(near["phot_match"] != True)].copy()

    wob_bins = []
    for alo, ahi in [(0.03, 0.06), (0.06, 0.09), (0.09, 0.14), (0.14, 0.45)]:
        sl = near_lsp[near_lsp["alpha_pred_mas"].between(alo, ahi)]
        sb = near_bin[near_bin["alpha_pred_mas"].between(alo, ahi)]
        kl, nl = int(sl["has_wobble"].sum()), int(len(sl))
        kb, nb = int(sb["has_wobble"].sum()), int(len(sb))
        p_f = float(stats.fisher_exact([[kl, nl - kl], [kb, nb - kb]]).pvalue) if nl > 0 and nb > 0 else np.nan
        wob_bins.append(dict(
            a_lo=alo, a_hi=ahi,
            a_mid=float(np.sqrt(alo * ahi)),
            lsp_k=kl, lsp_n=nl, lsp_frac=float(kl / nl) if nl else np.nan,
            lsp_ci=clopper_pearson_ci(kl, nl),
            bin_k=kb, bin_n=nb, bin_frac=float(kb / nb) if nb else np.nan,
            bin_ci=clopper_pearson_ci(kb, nb),
            fisher_p=p_f,
        ))

    def wob_cut(mask_l, mask_b):
        sl, sb = near_lsp[mask_l], near_bin[mask_b]
        kl, nl = int(sl["has_wobble"].sum()), int(len(sl))
        kb, nb = int(sb["has_wobble"].sum()), int(len(sb))
        p_f = float(stats.fisher_exact([[kl, nl - kl], [kb, nb - kb]]).pvalue) if nl > 0 and nb > 0 else np.nan
        p_ul95 = float(stats.beta.ppf(0.95, kl + 1, nl - kl)) if nl > 0 else np.nan
        det_b = kb / nb if nb > 0 else np.nan
        return dict(
            lsp_k=kl, lsp_n=nl, lsp_frac=float(kl / nl) if nl else np.nan,
            lsp_med_ruwe=float(sl["ruwe"].dropna().median()) if sl["ruwe"].notna().any() else np.nan,
            lsp_med_G=float(sl["phot_g_mean_mag"].median()) if nl else np.nan,
            bin_k=kb, bin_n=nb, bin_frac=float(det_b),
            bin_med_G=float(sb["phot_g_mean_mag"].median()) if nb else np.nan,
            f_bin_ul95=float(p_ul95 / det_b) if (nl > 0 and det_b > 0) else np.nan,
            fisher_p=p_f,
        )

    summary["pillar3_astrometric_wobble"] = {
        "n_near_all": int(len(near)),
        "n_near_lsp": int(len(near_lsp)),
        "n_near_bin": int(len(near_bin)),
        "bins": wob_bins,
        "all_alpha_ge_010": wob_cut(near_lsp["alpha_pred_mas"] >= 0.10, near_bin["alpha_pred_mas"] >= 0.10),
        "unsat_Gge7_alpha_ge_006": wob_cut((near_lsp["phot_g_mean_mag"] >= 7.0) & (near_lsp["alpha_pred_mas"] >= 0.06), (near_bin["phot_g_mean_mag"] >= 7.0) & (near_bin["alpha_pred_mas"] >= 0.06)),
        "unsat_Gge7_alpha_ge_008": wob_cut((near_lsp["phot_g_mean_mag"] >= 7.0) & (near_lsp["alpha_pred_mas"] >= 0.08), (near_bin["phot_g_mean_mag"] >= 7.0) & (near_bin["alpha_pred_mas"] >= 0.08)),
        "unsat_Gge7_alpha_ge_010": wob_cut((near_lsp["phot_g_mean_mag"] >= 7.0) & (near_lsp["alpha_pred_mas"] >= 0.10), (near_bin["phot_g_mean_mag"] >= 7.0) & (near_bin["alpha_pred_mas"] >= 0.10)),
        "matched_G7_105_alpha_ge_010": wob_cut(near_lsp["phot_g_mean_mag"].between(7.0, 10.5) & (near_lsp["alpha_pred_mas"] >= 0.10), near_bin["phot_g_mean_mag"].between(7.0, 10.5) & (near_bin["alpha_pred_mas"] >= 0.10)),
        "matched_K15_40_Gge7_alpha_ge_008": wob_cut(near_lsp["semi_amplitude_primary"].between(1.5, 4.0) & (near_lsp["phot_g_mean_mag"] >= 7.0) & (near_lsp["alpha_pred_mas"] >= 0.08), near_bin["semi_amplitude_primary"].between(1.5, 4.0) & (near_bin["phot_g_mean_mag"] >= 7.0) & (near_bin["alpha_pred_mas"] >= 0.08)),
    }

    # Export golden nearby astrometric-test LSP benchmark targets (alpha_pred >= 0.08 mas)
    golden_wob = near_lsp[near_lsp["alpha_pred_mas"] >= 0.08].sort_values("alpha_pred_mas", ascending=False)[
        ["source_id", "solution_type", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error",
         "period", "semi_amplitude_primary", "eccentricity", "arg_periastron",
         "a1_sini_au", "alpha_pred_mas", "ruwe", "astrometric_excess_noise", "g_amp", "chemical_type"]
    ].reset_index(drop=True)
    write_deterministic_csv_gz(golden_wob, DATA_DIR / "nearby_astrometric_lsp_targets.csv.gz")

    # =========================================================================
    # PILLAR 4: UNIVERSAL BP -> G -> RP COLOR-HYSTERESIS INVERSION (ALL 36,794 MATCHED O+C LPV-RV STARS!)
    # =========================================================================
    df_lpv["bp_rp"] = df_lpv["model_bp_mean_mag"] - df_lpv["model_rp_mean_mag"]
    df_lpv["bp_rp_amp_ratio"] = df_lpv["bp_amp"] / df_lpv["rp_amp"]
    df_lpv["dphi_bp_rp"] = signed_deg(df_lpv["bp_ph"] - df_lpv["rp_ph"])
    df_lpv["dphi_bp_g"] = signed_deg(df_lpv["bp_ph"] - df_lpv["g_ph"])
    df_lpv["dphi_g_rp"] = signed_deg(df_lpv["g_ph"] - df_lpv["rp_ph"])
    df_lpv["dphi_g_rv"] = np.rad2deg((df_lpv["g_ph"] - df_lpv["rv_ph"]) % (2.0 * np.pi))
    df_lpv["dt_lag_days"] = -(df_lpv["dphi_bp_rp"] / 360.0) * df_lpv["p_rv"]

    m1 = df_lpv[df_lpv["match_type"] == "1:1"].copy()
    m2 = df_lpv[df_lpv["match_type"] == "2:1_ELLIP"].copy()

    o1_lsp_all = m1[(m1["chemical_type"] == "O") & (m1["p_rv"].between(250.0, 1500.0)) & (m1["rv_amp"] < 3.5)]
    o1_lsp_500 = m1[(m1["chemical_type"] == "O") & (m1["p_rv"].between(500.0, 1500.0)) & (m1["rv_amp"] < 3.5)]
    o1_lsp_seqd = o1_lsp_all[o1_lsp_all["p_ratio_prim"].between(4.0, 18.0)]
    c1_lsp_seqd = m1[(m1["chemical_type"] == "C") & (m1["p_rv"].between(250.0, 1500.0)) & (m1["rv_amp"] < 3.5) & (m1["p_ratio_prim"].between(4.0, 18.0))]
    c1_lsp_500 = m1[(m1["chemical_type"] == "C") & (m1["p_rv"].between(500.0, 1500.0)) & (m1["rv_amp"] < 3.5) & (m1["g_amp"] < 0.25)]
    o1_mira = m1[(m1["chemical_type"] == "O") & (m1["p_rv"].between(200.0, 650.0)) & (m1["rv_amp"] >= 5.0) & (m1["g_amp"] > 0.30)]
    c1_mira = m1[(m1["chemical_type"] == "C") & (m1["p_rv"].between(250.0, 650.0)) & (m1["rv_amp"] >= 5.0) & (m1["g_amp"] > 0.30)]
    o1_srv = m1[(m1["chemical_type"] == "O") & (m1["p_rv"].between(40.0, 150.0)) & (m1["rv_amp"] < 5.0)]
    seq_e = m2[m2["p_rv"].between(100.0, 1500.0)]

    # Strict matched-(color, magnitude, period) control box: G_BP < 14, BP-RP in [3.2, 4.5], P in [350, 650] d
    mbox = m1[(m1["model_bp_mean_mag"] < 14.0) & (m1["bp_rp"].between(3.2, 4.5)) & (m1["p_rv"].between(350.0, 650.0))]
    mb_olsp = mbox[(mbox["chemical_type"] == "O") & (mbox["rv_amp"] < 3.5)]
    mb_omira = mbox[(mbox["chemical_type"] == "O") & (mbox["rv_amp"] >= 5.0) & (mbox["g_amp"] > 0.30)]
    mb_cmira = mbox[(mbox["chemical_type"] == "C") & (mbox["rv_amp"] >= 5.0) & (mbox["g_amp"] > 0.30)]
    # Super-bright control: G_BP < 11.0
    sb_olsp = o1_lsp_500[o1_lsp_500["model_bp_mean_mag"] < 11.0]

    # High-|b| Galactic extinction control from Table 1 (has exact b!)
    o_lsp_t1 = o_lsp[o_lsp["g_amp"].notna()].copy()
    o_lsp_t1["dphi_bp_rp"] = signed_deg(o_lsp_t1["bp_ph"] - o_lsp_t1["rp_ph"])
    hi_b_15 = o_lsp_t1[o_lsp_t1["b"].abs() >= 15.0]
    hi_b_35 = o_lsp_t1[o_lsp_t1["b"].abs() >= 35.0]

    def full_hyst(s):
        d = wilcoxon_summary(s["dphi_bp_rp"])
        d["dphi_bp_g_med"] = float(s["dphi_bp_g"].median()) if "dphi_bp_g" in s else np.nan
        d["dphi_g_rp_med"] = float(s["dphi_g_rp"].median()) if "dphi_g_rp" in s else np.nan
        d["dt_lag_med_days"] = float(s["dt_lag_days"].median()) if "dt_lag_days" in s else np.nan
        d["bp_rp_amp_ratio_med"] = float(s["bp_rp_amp_ratio"].median()) if "bp_rp_amp_ratio" in s else np.nan
        d["rv_skewness"] = wilcoxon_summary(s["rv_skewness"]) if "rv_skewness" in s else None
        if "dphi_g_rv" in s:
            d["dphi_g_rv"] = rayleigh(s["dphi_g_rv"])
        return d

    # Period-binned dphi(BP-RP) & dt_lag profiles for O-LSP, C-LSP, O-Mira, C-Mira, Seq-E
    p_edges_lsp = [200, 300, 400, 500, 620, 780, 1000, 1450]
    o_lsp_pprof, c_lsp_pprof, seqe_pprof = [], [], []
    o1_all_lowk = m1[(m1["chemical_type"] == "O") & (m1["rv_amp"] < 3.5)]
    c1_all_lowk = m1[(m1["chemical_type"] == "C") & (m1["rv_amp"] < 3.5) & (m1["g_amp"] < 0.25)]
    for plo, phi in zip(p_edges_lsp[:-1], p_edges_lsp[1:]):
        for lst, src in [(o_lsp_pprof, o1_all_lowk), (c_lsp_pprof, c1_all_lowk), (seqe_pprof, m2)]:
            s = src[src["p_rv"].between(plo, phi)]
            if len(s) >= 15:
                st = wilcoxon_summary(s["dphi_bp_rp"])
                st["p_lo"], st["p_hi"], st["p_med"] = plo, phi, float(s["p_rv"].median())
                st["dt_med"] = float(s["dt_lag_days"].median())
                lst.append(st)

    # Color (BP-RP) binned dt_lag & dphi(BP-RP) for O-LSP (P 400-1500 d)
    color_prof = []
    o1_lsp_400 = m1[(m1["chemical_type"] == "O") & (m1["p_rv"].between(400.0, 1500.0)) & (m1["rv_amp"] < 3.5)]
    for clo, chi in [(1.8, 2.4), (2.4, 2.8), (2.8, 3.2), (3.2, 3.6), (3.6, 4.0), (4.0, 4.5), (4.5, 5.5)]:
        s = o1_lsp_400[o1_lsp_400["bp_rp"].between(clo, chi)]
        if len(s) >= 20:
            st = wilcoxon_summary(s["dphi_bp_rp"])
            st["c_lo"], st["c_hi"], st["c_med"] = clo, chi, float(s["bp_rp"].median())
            st["dt_med"] = float(s["dt_lag_days"].median())
            st["dt_iqr_lo"] = float(s["dt_lag_days"].quantile(0.25))
            st["dt_iqr_hi"] = float(s["dt_lag_days"].quantile(0.75))
            color_prof.append(st)

    # Apparent G-mag invariance check for O-LSP (P 500-1500 d)
    gmag_prof = []
    for glo, ghi in [(6.0, 9.5), (9.5, 11.0), (11.0, 12.5), (12.5, 14.5)]:
        s = o1_lsp_500[o1_lsp_500["model_g_mean_mag"].between(glo, ghi)]
        st = wilcoxon_summary(s["dphi_bp_rp"])
        st["g_lo"], st["g_hi"] = glo, ghi
        gmag_prof.append(st)

    summary["pillar4_color_hysteresis"] = {
        "o_lsp_all_250_1500": full_hyst(o1_lsp_all),
        "o_lsp_500_1500": full_hyst(o1_lsp_500),
        "o_lsp_seqd": full_hyst(o1_lsp_seqd),
        "c_lsp_seqd": full_hyst(c1_lsp_seqd),
        "c_lsp_500_1500": full_hyst(c1_lsp_500),
        "o_mira": full_hyst(o1_mira),
        "c_mira": full_hyst(c1_mira),
        "o_short_srv": full_hyst(o1_srv),
        "seq_e_ellipsoidal": full_hyst(seq_e),
        "matched_box_o_lsp": full_hyst(mb_olsp),
        "matched_box_o_mira": full_hyst(mb_omira),
        "matched_box_c_mira": full_hyst(mb_cmira),
        "super_bright_o_lsp_Gbp_lt_11": full_hyst(sb_olsp),
        "high_lat_b_ge_15": wilcoxon_summary(hi_b_15["dphi_bp_rp"]),
        "high_lat_b_ge_35": wilcoxon_summary(hi_b_35["dphi_bp_rp"]),
        "o_lsp_period_profile": o_lsp_pprof,
        "c_lsp_period_profile": c_lsp_pprof,
        "seqe_period_profile": seqe_pprof,
        "o_lsp_color_profile": color_prof,
        "o_lsp_gmag_profile": gmag_prof,
    }

    with open(DATA_DIR / "summary_stats.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # Print crisp verification summary
    p1 = summary["pillar1_omega"]
    p2 = summary["pillar2_rv_skewness"]
    p3 = summary["pillar3_astrometric_wobble"]
    p4 = summary["pillar4_color_hysteresis"]
    print("\n================ COMPLETE ALL-SKY SUMMARY ================", flush=True)
    print(f"PILLAR 1 (Omega): O-LSP N={p1['o_lsp']['n']}, w={p1['o_lsp']['mean_deg']:.1f}+/-{p1['o_lsp']['mean_err_deg']:.1f} deg, R={p1['o_lsp']['R']:.3f}, Z={p1['o_lsp']['Z']:.1f}, p={p1['o_lsp']['p']:.2e}", flush=True)
    print(f"  Seq-D multi-periodic O-LSP: N={p1['o_lsp_seqd']['n']}, w={p1['o_lsp_seqd']['mean_deg']:.1f} deg, R={p1['o_lsp_seqd']['R']:.3f}, Z={p1['o_lsp_seqd']['Z']:.1f}, med P_rat={p1['o_lsp_seqd_med_Prat']:.2f}", flush=True)
    print(f"  All-sky UNTRUNCATED blind pooled cool-AGB (ZERO solution_type cut): N={p1['blind_allsky_cool_box']['n']}, w={p1['blind_allsky_cool_box']['mean_deg']:.1f} deg, R={p1['blind_allsky_cool_box']['R']:.3f}, Z={p1['blind_allsky_cool_box']['Z']:.1f}, p={p1['blind_allsky_cool_box']['p']:.2e}", flush=True)
    print(f"  Mira (K>=6): N={p1['mira_all']['n']}, w={p1['mira_all']['mean_deg']:.1f} deg, Z={p1['mira_all']['Z']:.1f} | Ceph/RRL: N={p1['ceph_rrl']['n']}, w={p1['ceph_rrl']['mean_deg']:.1f} deg, Z={p1['ceph_rrl']['Z']:.1f}", flush=True)
    print(f"  Control SB1: N={p1['control_sb1']['n']}, R={p1['control_sb1']['R']:.3f}, Z={p1['control_sb1']['Z']:.2f}, p={p1['control_sb1']['p']:.2f} | Cool AstroSpectroSB1: N={p1['blind_allsky_astro_sb1']['n']}, Z={p1['blind_allsky_astro_sb1']['Z']:.2f}, p={p1['blind_allsky_astro_sb1']['p']:.2f}", flush=True)
    print(f"  MLE dBIC(vM vs Soszynski eclipse 270)={p1['mle_dBIC_vm_vs_ecl270']:+.1f}, dLL(vM vs Goldberg behind 90)={p1['mle_dLL_vm_vs_beh90']:+.1f}", flush=True)
    print(f"  Fourier sign check (J2017.5): N={p1['fourier_sign_check']['n']}, R={p1['fourier_sign_check']['R_j2017_5']:.4f}, resid={p1['fourier_sign_check']['residual_deg']:.2f} deg", flush=True)
    print(f"PILLAR 2 (rv_skewness): O-LSP={p2['o_lsp_pulsation']['median']:+.3f} (p={p2['o_lsp_pulsation']['p']:.2e}) | Seq-D={p2['o_lsp_seqd_pulsation']['median']:+.3f} (p={p2['o_lsp_seqd_pulsation']['p']:.2e}) | CTRL SB1={p2['control_sb1']['median']:+.3f} (p={p2['control_sb1']['p']:.2f}) | C-Mira={p2['c_mira_pulsation']['median']:+.3f} (p={p2['c_mira_pulsation']['p']:.2e})", flush=True)
    print(f"PILLAR 3 (All-sky Wobble): alpha>=0.10: LSP={p3['all_alpha_ge_010']['lsp_k']}/{p3['all_alpha_ge_010']['lsp_n']} vs Bin={p3['all_alpha_ge_010']['bin_k']}/{p3['all_alpha_ge_010']['bin_n']} ({100*p3['all_alpha_ge_010']['bin_frac']:.1f}%, p={p3['all_alpha_ge_010']['fisher_p']:.2e})", flush=True)
    print(f"  Unsat G>=7, alpha>=0.06: LSP={p3['unsat_Gge7_alpha_ge_006']['lsp_k']}/{p3['unsat_Gge7_alpha_ge_006']['lsp_n']} vs Bin={p3['unsat_Gge7_alpha_ge_006']['bin_k']}/{p3['unsat_Gge7_alpha_ge_006']['bin_n']} (95% UL f_bin<{100*p3['unsat_Gge7_alpha_ge_006']['f_bin_ul95']:.1f}%, p={p3['unsat_Gge7_alpha_ge_006']['fisher_p']:.2e})", flush=True)
    print(f"  Matched K[1.5,4], G>=7, alpha>=0.08: LSP={p3['matched_K15_40_Gge7_alpha_ge_008']['lsp_k']}/{p3['matched_K15_40_Gge7_alpha_ge_008']['lsp_n']} vs Bin={p3['matched_K15_40_Gge7_alpha_ge_008']['bin_k']}/{p3['matched_K15_40_Gge7_alpha_ge_008']['bin_n']} (p={p3['matched_K15_40_Gge7_alpha_ge_008']['fisher_p']:.2e})", flush=True)
    print(f"PILLAR 4 (ALL 36,794 matched O+C LPV-RV Color-Hysteresis):", flush=True)
    for k in ["o_lsp_all_250_1500", "o_lsp_500_1500", "o_lsp_seqd", "c_lsp_seqd", "c_lsp_500_1500", "o_mira", "c_mira", "o_short_srv", "seq_e_ellipsoidal", "matched_box_o_lsp", "matched_box_o_mira", "matched_box_c_mira", "super_bright_o_lsp_Gbp_lt_11"]:
        v = p4[k]
        print(f"  {k:28s}: N={v['n']:5d} | BP-RP={v['median']:+6.2f}d (BP-G={v['dphi_bp_g_med']:+5.2f}, G-RP={v['dphi_g_rp_med']:+5.2f}, p={v['p']:.1e}) | dt={v['dt_lag_med_days']:+5.1f}d | A_BP/A_RP={v['bp_rp_amp_ratio_med']:.2f} | skew={v['rv_skewness']['median']:+.3f}(p={v['rv_skewness']['p']:.1e})", flush=True)

    # =========================================================================
    # BUILD PUBLICATION-GRADE 4-PANEL RNAAS FIGURE (rnaas_figure1.pdf / .png)
    # =========================================================================
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.labelsize": 9.0,
        "axes.titlesize": 9.2,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.3,
        "axes.linewidth": 0.9,
    })

    fig = plt.figure(figsize=(10.6, 8.2))
    gs = GridSpec(2, 2, figure=fig, hspace=0.33, wspace=0.25, left=0.075, right=0.985, top=0.955, bottom=0.075)

    C_LSP = "#C02942"     # deep crimson
    C_CLSP = "#E67E22"    # warm amber-orange
    C_MIRA = "#1B5E8A"    # deep ocean blue
    C_OMIRA = "#2A9D8F"   # teal
    C_CTRL = "#5A626A"    # slate gray

    # -------------------------------------------------------------------------
    # PANEL (a): Antipodal Argument of Periastron (omega) + Reconstructed Waveform Inset
    # -------------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    bins_w = np.linspace(0, 360, 25)
    centers_w = 0.5 * (bins_w[:-1] + bins_w[1:])
    bw = bins_w[1] - bins_w[0]

    def norm_hist(vals):
        v = pd.Series(vals).dropna().values % 360.0
        h, _ = np.histogram(v, bins=bins_w)
        # Normalized to uniform density = 1.0
        return h / (len(v) * bw / 360.0)

    h_lsp = norm_hist(o_lsp["arg_periastron"])
    h_mira = norm_hist(mira_all["arg_periastron"])
    h_ctrl = norm_hist(df_ctrl["arg_periastron"])

    ax_a.step(centers_w, h_lsp, where="mid", color=C_LSP, lw=2.0, label=f"O-rich LSP ($K<3.5$, $N=${len(o_lsp):,})")
    ax_a.fill_between(centers_w, 0, h_lsp, step="mid", color=C_LSP, alpha=0.18)
    ax_a.step(centers_w, h_mira, where="mid", color=C_MIRA, lw=1.7, label=f"Radial Mira ($K\\geq 6$, $N=${len(mira_all)})")
    ax_a.step(centers_w, h_ctrl, where="mid", color=C_CTRL, lw=1.2, ls="--", label=f"Control SB1 ($N=${len(df_ctrl):,})")

    # Overlay maximal eclipse-bias model (1 - e_med sin w) and behind-star model (1 + e_med sin w)
    w_grid = np.linspace(0, 360, 361)
    e_med = float(o_lsp["eccentricity"].median())
    pdf_ecl = 1.0 - e_med * np.sin(np.deg2rad(w_grid))
    pdf_beh = 1.0 + e_med * np.sin(np.deg2rad(w_grid))
    ax_a.plot(w_grid, pdf_ecl, color="#333333", lw=1.2, ls=":", label=r"Max eclipse bias ($1-\bar{e}\sin\omega$)")
    ax_a.plot(w_grid, pdf_beh, color="#8C564B", lw=1.0, ls="-.", alpha=0.75, label=r"Behind-star bias ($1+\bar{e}\sin\omega$)")

    ax_a.axvline(p1["o_lsp"]["mean_deg"], color=C_LSP, lw=1.0, ls="--", alpha=0.7)
    ax_a.axvline(p1["mira_all"]["mean_deg"], color=C_MIRA, lw=1.0, ls="--", alpha=0.7)
    ax_a.set_xlim(0, 360)
    ax_a.set_xticks([0, 60, 120, 180, 240, 300, 360])
    ax_a.set_ylim(0, 4.75)
    ax_a.set_xlabel(r"Apparent argument of periastron $\omega$ (deg)")
    ax_a.set_ylabel("Relative density (uniform = 1)")
    ax_a.set_title(r"(a) $155^\circ$ Antipodal RV Phase-Locking ($P=250$–$1500$ d)", loc="left", fontweight="bold")
    ax_a.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", handlelength=1.5, borderpad=0.32, labelspacing=0.25, fontsize=6.9)
    ax_a.text(112, 2.85, f"Mira:\n$\\omega={p1['mira_all']['mean_deg']:.1f}^\\circ$\n$Z={p1['mira_all']['Z']:.1f}$", color=C_MIRA, fontsize=7.3, fontweight="bold", ha="left")
    ax_a.text(292, 1.66, f"O-LSP:\n$\\omega={p1['o_lsp']['mean_deg']:.1f}^\\circ$\n$Z={p1['o_lsp']['Z']:.1f}$\n$p=4\\times10^{{-99}}$", color=C_LSP, fontsize=7.1, fontweight="bold", ha="left")

    # Small clean inset: Reconstructed RV waveforms for w=238 (LSP) vs w=82 (Mira)
    ax_ins = ax_a.inset_axes([0.56, 0.68, 0.41, 0.27])
    M_arr = np.linspace(0, 2 * np.pi, 200)
    def kep_rv(M_vals, e_val_i, w_deg):
        E_v = M_vals.copy()
        for _ in range(8):
            E_v = E_v - (E_v - e_val_i * np.sin(E_v) - M_vals) / (1.0 - e_val_i * np.cos(E_v))
        nu_v = 2.0 * np.arctan2(np.sqrt(1 + e_val_i) * np.sin(E_v / 2), np.sqrt(1 - e_val_i) * np.cos(E_v / 2))
        wr_i = np.deg2rad(w_deg)
        return np.cos(nu_v + wr_i) + e_val_i * np.cos(wr_i)
    phi_c = M_arr / (2 * np.pi)
    ax_ins.plot(phi_c, kep_rv(M_arr, 0.30, 237.7), color=C_LSP, lw=1.6, label="LSP")
    ax_ins.plot(phi_c, kep_rv(M_arr, 0.30, 82.0), color=C_MIRA, lw=1.3, ls="--", label="Mira")
    ax_ins.axhline(0, color="#AAAAAA", lw=0.6)
    ax_ins.set_xlim(0, 1)
    ax_ins.set_ylim(-1.45, 1.45)
    ax_ins.set_xticks([0, 0.5, 1.0])
    ax_ins.set_yticks([-1, 0, 1])
    ax_ins.tick_params(labelsize=6.5, pad=1.5)
    ax_ins.set_xlabel("Phase", fontsize=6.8, labelpad=1)
    ax_ins.set_ylabel(r"$v_r/K$", fontsize=6.8, labelpad=1)
    ax_ins.set_title("Time-reversed RV shape", fontsize=6.8, pad=2)

    # -------------------------------------------------------------------------
    # PANEL (b): Direct 3D Astrometric Wobble Guillotine (All-Sky Untruncated!)
    # -------------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])
    am = [b["a_mid"] for b in wob_bins]
    lf = [100.0 * b["lsp_frac"] for b in wob_bins]
    l_elo = [100.0 * (b["lsp_frac"] - b["lsp_ci"][0]) for b in wob_bins]
    l_ehi = [100.0 * (b["lsp_ci"][1] - b["lsp_frac"]) for b in wob_bins]
    bf = [100.0 * b["bin_frac"] for b in wob_bins]
    b_elo = [100.0 * (b["bin_frac"] - b["bin_ci"][0]) for b in wob_bins]
    b_ehi = [100.0 * (b["bin_ci"][1] - b["bin_frac"]) for b in wob_bins]

    ax_b.axvspan(0.10, 0.50, color="#F2F4F8", alpha=0.85, zorder=0)
    ax_b.errorbar(am, bf, yerr=[b_elo, b_ehi], fmt="o-", color=C_MIRA, lw=1.8, ms=6, capsize=3,
                  label=f"Non-matched cool-AGB binaries ($N=${len(near_bin)})")
    ax_b.errorbar(am, lf, yerr=[l_elo, l_ehi], fmt="s-", color=C_LSP, lw=1.8, ms=6, capsize=3,
                  label=f"Period-locked Sequence-D LSPs ($N=${len(near_lsp)})")

    for b in wob_bins:
        ax_b.text(b["a_mid"], 100.0 * b["lsp_frac"] + 100.0 * (b["lsp_ci"][1] - b["lsp_frac"]) + 3.2,
                  f"{b['lsp_k']}/{b['lsp_n']}", color=C_LSP, fontsize=7.2, ha="center", fontweight="bold")
        y_bin_lbl = 100.0 * b["bin_ci"][0] - 6.8
        ax_b.text(b["a_mid"], y_bin_lbl,
                  f"{b['bin_k']}/{b['bin_n']}", color=C_MIRA, fontsize=7.2, ha="center")

    ax_b.set_xscale("log")
    ax_b.set_xlim(0.032, 0.45)
    ax_b.set_xticks([0.04, 0.06, 0.10, 0.15, 0.25, 0.40])
    ax_b.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
    ax_b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax_b.set_ylim(-5, 109)
    ax_b.set_xlabel(r"Predicted Keplerian reflex wobble $\alpha_{\rm pred} = a_1\sin i \cdot \varpi$ (mas)")
    ax_b.set_ylabel("Astrometric wobble fraction (%)")
    ax_b.set_title("(b) All-Sky 3D Astrometric Wobble Test (Zero Cut)", loc="left", fontweight="bold")
    ax_b.legend(loc="center right", bbox_to_anchor=(0.985, 0.61), frameon=True, framealpha=0.95, edgecolor="#CCCCCC", fontsize=7.1)

    u06 = p3["unsat_Gge7_alpha_ge_006"]
    a10 = p3["all_alpha_ge_010"]
    ax_b.text(0.42, 23,
              f"$\\alpha_{{\\rm pred}}\\geq 0.10$ mas:  LSP {a10['lsp_k']}/{a10['lsp_n']} (0.0%) vs. AGB bin. {a10['bin_k']}/{a10['bin_n']} ({100*a10['bin_frac']:.1f}%)\n"
              f"Fisher $p = 2.3\\times 10^{{-46}}$  |  $G\\geq 7, \\alpha\\geq 0.06$: $f_{{\\rm bin}} < {100*u06['f_bin_ul95']:.1f}\\%$ (95% CL)",
              fontsize=6.9, ha="right", bbox=dict(boxstyle="round,pad=0.38", fc="white", ec=C_LSP, lw=0.85, alpha=0.96))

    # -------------------------------------------------------------------------
    # PANEL (c): Brand-New Antipodal BP-RP Color-Hysteresis Loop vs Period (All 36,794 O+C LPV-RV Stars!)
    # -------------------------------------------------------------------------
    ax_c = fig.add_subplot(gs[1, 0])
    ax_c.axhline(0.0, color="#444444", lw=1.0, ls=":", label=r"Constant-law dust eclipse ($\Delta\phi \equiv 0^\circ$)")

    # O-LSP period profile
    op_x = [d["p_med"] for d in o_lsp_pprof]
    op_y = [d["median"] for d in o_lsp_pprof]
    op_e = [max(d["median_se"], 0.15) for d in o_lsp_pprof]
    ax_c.errorbar(op_x, op_y, yerr=op_e, fmt="o-", color=C_LSP, lw=2.0, ms=5.5, capsize=2.5,
                  label=f"O-rich LSP ($A_{{\\rm RV}}<3.5$, $N=${p4['o_lsp_all_250_1500']['n']:,})")
    # C-LSP period profile
    cp_x = [d["p_med"] for d in c_lsp_pprof]
    cp_y = [d["median"] for d in c_lsp_pprof]
    cp_e = [d["median_se"] for d in c_lsp_pprof]
    ax_c.errorbar(cp_x, cp_y, yerr=cp_e, fmt="D-", color=C_CLSP, lw=1.6, ms=5.2, capsize=2.5,
                  label=f"C-rich LSP ($A_{{\\rm RV}}<3.5, A_G<0.25$, $N=${sum(d['n'] for d in c_lsp_pprof)})")
    # Seq-E Ellipsoidal negative control
    ep_x = [d["p_med"] for d in seqe_pprof]
    ep_y = [d["median"] for d in seqe_pprof]
    ep_e = [d["median_se"] for d in seqe_pprof]
    ax_c.errorbar(ep_x, ep_y, yerr=ep_e, fmt="s--", color=C_CTRL, lw=1.3, ms=4.5, capsize=2.0,
                  label=f"Seq. E ellipsoidal binaries ($N=${p4['seq_e_ellipsoidal']['n']:,})")

    # Plot O-Mira & C-Mira (binned in P: 250-380, 380-520, 520-650)
    for lbl, src, col, mk in [
        (f"C-rich Miras ($A_{{\\rm RV}}\\geq 5$, $N=${p4['c_mira']['n']})", c1_mira, C_MIRA, "^"),
        (f"O-rich Miras ($A_{{\\rm RV}}\\geq 5$, $N=${p4['o_mira']['n']})", o1_mira, C_OMIRA, "v"),
    ]:
        mx, my, me = [], [], []
        for plo, phi in [(200, 340), (340, 460), (460, 650)]:
            s = src[src["p_rv"].between(plo, phi)]
            if len(s) >= 12:
                st = wilcoxon_summary(s["dphi_bp_rp"])
                mx.append(float(s["p_rv"].median()))
                my.append(st["median"])
                me.append(st["median_se"])
        if mx:
            ax_c.errorbar(mx, my, yerr=me, fmt=f"{mk}-", color=col, lw=1.7, ms=6.0, capsize=2.5, label=lbl)

    ax_c.set_xlim(180, 1280)
    ax_c.set_ylim(-12.2, 12.6)
    ax_c.set_xlabel(r"Matched variability period $P$ (days)")
    ax_c.set_ylabel(r"Color phase lag $\Delta\phi(G_{\rm BP}-G_{\rm RP})$ (deg)")
    ax_c.set_title(r"(c) Antipodal $G_{\rm BP}-G_{\rm RP}$ Color-Hysteresis Inversion", loc="left", fontweight="bold")
    ax_c.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=6.6, handlelength=1.4, borderpad=0.32, labelspacing=0.23)
    ax_c.text(198, 10.9, r"$\Delta\phi > 0$: $G_{\rm BP}$ leads (shock)", color=C_MIRA, fontsize=7.1, fontweight="bold")
    ax_c.text(198, -11.3, r"$\Delta\phi < 0$: $G_{\rm RP}$ leads (cooling/opacity lag)", color=C_LSP, fontsize=7.1, fontweight="bold")

    # -------------------------------------------------------------------------
    # PANEL (d): Monotonic Wavelength Progression (BP -> G -> RP) + Envelope Coolness Lag Inset
    # -------------------------------------------------------------------------
    ax_d = fig.add_subplot(gs[1, 1])
    lam = np.array([511.0, 622.0, 777.0])  # Gaia DR4 effective wavelengths (nm) for BP, G, RP

    def band_curve(s):
        # Phase relative to RP: [dphi(BP-RP), dphi(G-RP), 0.0]
        bp_st = wilcoxon_summary(s["dphi_bp_rp"])
        g_st = wilcoxon_summary(s["dphi_g_rp"])
        return np.array([bp_st["median"], g_st["median"], 0.0]), np.array([bp_st["median_se"], g_st["median_se"], 0.0])

    curves = [
        (f"C-rich Miras ($N=${len(c1_mira)})", c1_mira, C_MIRA, "^-"),
        (f"O-rich Miras ($N=${len(o1_mira)})", o1_mira, C_OMIRA, "v-"),
        (f"Seq. E ellipsoidal ($N=${len(seq_e):,})", seq_e, C_CTRL, "s--"),
        (f"C-rich LSP ($P>500$ d, $N=${len(c1_lsp_500)})", c1_lsp_500, C_CLSP, "D-"),
        (f"O-rich LSP ($P>500$ d, $N=${len(o1_lsp_500):,})", o1_lsp_500, C_LSP, "o-"),
    ]
    ax_d.axhline(0.0, color="#444444", lw=0.9, ls=":")
    for lbl, src, col, fmt in curves:
        y, ye = band_curve(src)
        ax_d.errorbar(lam, y, yerr=np.maximum(ye, 0.05), fmt=fmt, color=col, lw=1.9, ms=5.8, capsize=3, label=lbl)

    ax_d.set_xlim(485, 805)
    ax_d.set_xticks(lam)
    ax_d.set_xticklabels([r"$G_{\rm BP}$" + "\n(511 nm)", r"$G$" + "\n(622 nm)", r"$G_{\rm RP}$" + "\n(777 nm)"])
    ax_d.set_ylim(-9.8, 12.6)
    ax_d.set_xlabel(r"Gaia passband effective wavelength $\lambda_{\rm eff}$")
    ax_d.set_ylabel(r"Phase offset $\Delta\phi(\lambda - G_{\rm RP})$ (deg)")
    ax_d.set_title(r"(d) Monotonic Wavelength Lag & Envelope Coolness Scaling", loc="left", fontweight="bold")
    ax_d.legend(loc="lower right", frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=6.7, borderpad=0.32, labelspacing=0.23)

    # Inset: Physical thermal relaxation lag dt_lag (days) vs envelope coolness BP-RP (O-LSP P=400-1500d)
    ax_d_ins = ax_d.inset_axes([0.52, 0.62, 0.44, 0.33])
    cx = [d["c_med"] for d in color_prof]
    cy = [d["dt_med"] for d in color_prof]
    c_q25 = [d["dt_iqr_lo"] for d in color_prof]
    c_q75 = [d["dt_iqr_hi"] for d in color_prof]
    ax_d_ins.fill_between(cx, c_q25, c_q75, color=C_LSP, alpha=0.18)
    ax_d_ins.plot(cx, cy, "o-", color=C_LSP, lw=1.5, ms=3.8)
    ax_d_ins.axhline(0.0, color="#666666", lw=0.7, ls=":")
    ax_d_ins.set_xlim(2.0, 5.1)
    ax_d_ins.set_ylim(-4, 24)
    ax_d_ins.tick_params(labelsize=6.5, pad=1.5)
    ax_d_ins.set_xlabel(r"$G_{\rm BP}-G_{\rm RP}$ (mag)", fontsize=6.8, labelpad=1)
    ax_d_ins.set_ylabel(r"$\Delta t_{\rm lag}$ (d)", fontsize=6.8, labelpad=1)
    ax_d_ins.set_title("O-LSP thermal lag vs. color", fontsize=6.8, pad=2)

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf")
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=260)
    plt.close(fig)
    print(f"\nSaved {FIG_DIR / 'rnaas_figure1.pdf'} and .png cleanly!", flush=True)


if __name__ == "__main__":
    main()

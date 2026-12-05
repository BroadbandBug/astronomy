"""Step 5: Standalone offline reproduction of Figure 1 (`figures/rnaas_figure1.pdf` and `.png`)
from the packaged catalogs, Montreal DA grid fit, 12x12 NSS covariance matrix, and raw epoch RVs.

Run directly from the repository root:
    python src/step5_reproduce_rnaas_figure.py
"""
import json
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from orbit_physics import (
    campbell_to_thiele_innes,
    kepler_solve_eccentric_anomaly,
    solve_m2_from_mass_function,
    thiele_innes_orbit_xy,
    unpack_12x12_corr,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
CAT_DIR = REPO_ROOT / "catalogs"
EPOCH_DIR = REPO_ROOT / "data_epochs"
FIG_DIR = REPO_ROOT / "figures"


def fit_locked_rv_curve(t_rv: np.ndarray, v_rv: np.ndarray, e_rv: np.ndarray, per: float, ecc: float, t_peri: float, w_deg: float):
    """Fit 2-parameter (gamma, signed_K1) Keplerian curve locked to astrometric (P, e, T0, omega)."""
    e_c = np.maximum(e_rv, 0.35)
    M_ep = np.mod(2.0 * np.pi * (((t_rv - 2739.375) - t_peri) / per), 2.0 * np.pi)
    E_ep = kepler_solve_eccentric_anomaly(M_ep, ecc)
    nu_ep = np.arctan2(np.sqrt(max(0.0, 1.0 - ecc * ecc)) * np.sin(E_ep), np.cos(E_ep) - ecc)
    wr = np.deg2rad(w_deg)
    X = np.column_stack([np.ones_like(t_rv), np.cos(nu_ep + wr) + ecc * np.cos(wr)])
    b, _, _, _ = np.linalg.lstsq(X / e_c[:, None], v_rv / e_c, rcond=None)
    ph_obs = np.mod(((t_rv - 2739.375) - t_peri) / per, 1.0)
    return ph_obs, float(b[0]), float(b[1])


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.4,
        "axes.titlesize": 10.4,
        "axes.labelsize": 9.6,
        "figure.facecolor": "white",
        "axes.facecolor": "#fbfcfe",
        "axes.grid": True,
        "grid.alpha": 0.24,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    gold = pd.read_csv(CAT_DIR / "gaia_dr4_all_86_vetted_candidates.csv")
    df_bh1 = pd.read_csv(CAT_DIR / "dpac_gaia_dr4_bh26_benchmark.csv")
    wd_mod = json.loads((CAT_DIR / "wd1_sed_mass_model.json").read_text(encoding="utf-8"))
    orb_wd = json.loads((CAT_DIR / "wdj1039_nss_orbit.json").read_text(encoding="utf-8"))

    tier1 = gold[gold["verification_class"].str.startswith("Tier-1")].copy()
    tier2 = gold[~gold["verification_class"].str.startswith("Tier-1")].copy()

    fig = plt.figure(figsize=(13.9, 10.1), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.08, 1.0], height_ratios=[1.0, 1.0], wspace=0.25, hspace=0.29, figure=fig)

    # =========================================================================
    # PANEL A: Period vs. Dark Companion Mass Landscape
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axhspan(1.38, 2.15, color="#dbeafe", alpha=0.48, label="NS / Super-$M_{\\mathrm{Ch}}$ ($1.38\\text{–}2.15\\,M_\\odot$)")
    ax_a.axhspan(2.15, 5.0, color="#fef3c7", alpha=0.55, label="Lower Mass Gap ($2.15\\text{–}5.0\\,M_\\odot$)")
    ax_a.axhline(1.38, color="#1d4ed8", ls="--", lw=1.0)
    ax_a.axhline(5.0, color="#475569", ls=":", lw=1.1)
    ax_a.text(9.0, 5.30, "DPAC DR4 BH search floor ($5\\,M_\\odot$)", fontsize=7.8, color="#334155")
    ax_a.text(9.0, 1.43, "$M_{\\mathrm{Ch}} = 1.38\\,M_\\odot$", fontsize=7.8, color="#1d4ed8", fontweight="bold")

    bh_lo = (df_bh1["m2"] - df_bh1["m2_lower"]).clip(lower=0.05)
    bh_hi = (df_bh1["m2_upper"] - df_bh1["m2"]).clip(lower=0.05)
    ax_a.errorbar(
        df_bh1["period"], df_bh1["m2"], yerr=[bh_lo, bh_hi],
        fmt="D", ms=5.0, mfc="white", mec="#475569", ecolor="#94a3b8", elinewidth=0.9,
        label="DPAC Gaia BH1–BH26 (26)", zorder=4,
    )
    ax_a.scatter(
        tier2["period"], tier2["m2_dark_med"],
        s=24, c="#93c5fd", edgecolors="#2563eb", lw=0.45, alpha=0.74,
        label=f"Tier-2 Clean Astrometric ({len(tier2)})", zorder=5,
    )
    t1_lo = (tier1["m2_dark_med"] - tier1["m2_dark_p16"]).clip(lower=0.05)
    t1_hi = (tier1["m2_dark_p84"] - tier1["m2_dark_med"]).clip(lower=0.05)
    ax_a.errorbar(tier1["period"], tier1["m2_dark_med"], yerr=[t1_lo, t1_hi], fmt="none", ecolor="#334155", elinewidth=0.9, alpha=0.72, zorder=5)
    sc_a = ax_a.scatter(
        tier1["period"], tier1["m2_dark_med"],
        s=66, c=tier1["m2_dark_med"], cmap="plasma", vmin=1.45, vmax=2.70,
        edgecolors="black", linewidths=0.8, label=f"Tier-1 Flagship Candidates ({len(tier1)})", zorder=6,
    )
    cbar_a = fig.colorbar(sc_a, ax=ax_a, pad=0.018, fraction=0.045)
    cbar_a.set_label("Tier-1 $M_2$ [$M_\\odot$]", fontsize=8.8)

    for sid_c, txt_c, (tx_abs, ty_abs) in [
        (1319279645410447744, "1319279645410447744 ($2.57\\,M_\\odot$)", (260.0, 3.65)),
        (2244790053399892608, "2244790053399892608\n($P=67.4$ d, $2.16\\,M_\\odot$)", (10.5, 3.15)),
        (5400670862165771008, "5400670862165771008 ($2.18\\,M_\\odot$)", (46.0, 2.62)),
        (6902164937487256192, "6902164937487256192 ($1.63\\,M_\\odot$)", (9.2, 1.03)),
        (3985781052856829440, "WDJ1039+1739 (152 pc, $1.60\\,M_\\odot$)", (215.0, 1.03)),
    ]:
        sub_c = gold[gold["source_id"] == sid_c]
        if not sub_c.empty:
            ax_a.annotate(
                txt_c, xy=(float(sub_c["period"].iloc[0]), float(sub_c["m2_dark_med"].iloc[0])), xytext=(tx_abs, ty_abs),
                fontsize=7.2, fontweight="bold", color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#64748b", alpha=0.93),
                arrowprops=dict(arrowstyle="->", color="#334155", lw=0.85), zorder=10,
            )

    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(7.5, 6800.0)
    ax_a.set_ylim(0.90, 52.0)
    ax_a.set_xlabel("Orbital Period $P_{\\mathrm{orb}}$ [days]")
    ax_a.set_ylabel("Dark Companion Mass $M_2$ [$M_\\odot$]")
    ax_a.set_title("A. Gaia DR4 Sub-$6\\,M_\\odot$ Compact-Object Landscape", fontweight="bold")
    ax_a.legend(loc="upper left", fontsize=7.2, framealpha=0.92)

    # =========================================================================
    # PANEL B: Sky Orbit + 80 Covariance Posterior Draws of WDJ1039+1739
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    tr_w = pd.read_csv(EPOCH_DIR / "wdj1039_nss_transits.csv")
    per_w = float(orb_wd["period"])
    ecc_w = float(orb_wd["eccentricity"])
    t_peri_w = float(orb_wd["t_periastron"])
    inc_w = float(orb_wd["inclination"])
    w_w = float(orb_wd["arg_periastron"])
    om_w = float(orb_wd["pos_ascending_node"])
    a0_w = float(orb_wd["semi_major_axis"])

    # Draw 80 sky-orbit realizations from the exact 12x12 NSS covariance matrix
    c12 = unpack_12x12_corr(orb_wd["correlations"])
    p12_names = [
        "ra", "dec", "parallax", "pmra", "pmdec",
        "period", "t_periastron", "eccentricity",
        "inclination", "arg_periastron", "pos_ascending_node", "semi_major_axis",
    ]
    means12 = np.array([float(orb_wd[k]) for k in p12_names])
    errs12 = np.array([float(orb_wd[k + "_error"]) for k in p12_names])
    cov12 = np.outer(errs12, errs12) * c12
    rng = np.random.default_rng(2026)
    draws12 = rng.multivariate_normal(means12, cov12, size=80)
    ph_fine = np.linspace(0.0, 1.0, 360)
    for idx_dr, dr in enumerate(draws12):
        per_d = max(50.0, dr[5])
        tp_d = dr[6]
        ec_d = float(np.clip(dr[7], 0.0, 0.92))
        Ad, Bd, Fd, Gd = campbell_to_thiele_innes(max(0.5, dr[11]), dr[8], dr[9], dr[10])
        dx_d, dy_d = thiele_innes_orbit_xy(tp_d + ph_fine * per_d, per_d, tp_d, ec_d, Ad, Bd, Fd, Gd)
        ax_b.plot(
            dx_d, dy_d, color="#93c5fd", lw=0.55, alpha=0.28, zorder=3,
            label="$12\\times 12$ covariance draws (80)" if idx_dr == 0 else None,
        )

    A_w, B_w, F_w, G_w = campbell_to_thiele_innes(a0_w, inc_w, w_w, om_w)
    t_curve = t_peri_w + np.linspace(0.0, 1.0, 500) * per_w
    dra, ddec = thiele_innes_orbit_xy(t_curve, per_w, t_peri_w, ecc_w, A_w, B_w, F_w, G_w)
    ax_b.plot(dra, ddec, color="#0f172a", lw=2.0, label="Best-fit Keplerian sky orbit", zorder=5)
    ax_b.scatter([0.0], [0.0], marker="+", s=105, color="#dc2626", lw=1.9, zorder=6, label="Barycenter")

    t_tr_rel = tr_w["t_gaia_days"].astype(float).values - 2739.375
    tx, ty = thiele_innes_orbit_xy(t_tr_rel, per_w, t_peri_w, ecc_w, A_w, B_w, F_w, G_w)
    yr_obs = 2010.0 + tr_w["t_gaia_days"].astype(float).values / 365.25
    sc_b = ax_b.scatter(
        tx, ty, c=yr_obs, cmap="viridis", s=30, edgecolors="white", linewidths=0.45,
        zorder=7, label=f"Model phases of AL transits ($N={len(tr_w)}$)",
    )
    cbar_b = fig.colorbar(sc_b, ax=ax_b, pad=0.018, fraction=0.045)
    cbar_b.set_label("Spacecraft Transit Epoch [yr]", fontsize=8.8)

    ax_b.set_xlim(14.5, -14.5)
    ax_b.set_ylim(-14.5, 14.5)
    ax_b.set_aspect("equal", adjustable="box")
    ax_b.set_xlabel("$\\Delta \\alpha^*$ [mas]")
    ax_b.set_ylabel("$\\Delta \\delta$ [mas]")
    ax_b.set_title("B. Sky Orbit of WDJ103912.88+173913.08 (152 pc)", fontweight="bold")
    ax_b.legend(loc="upper right", fontsize=7.0, framealpha=0.92)
    ax_b.text(
        0.03, 0.03,
        f"$P = {per_w:.1f} \\pm 6.9$ d, $e = {ecc_w:.2f} \\pm 0.08$\n"
        f"$\\alpha_0 = {a0_w:.2f} \\pm 0.28$ mas ($37.3\\sigma$, $\\mathrm{{tuwe}}=0.89$)\n"
        f"He-WD $M_1 = 0.36\\,M_\\odot \\Rightarrow M_2 = 1.60^{{+0.23}}_{{-0.19}}\\,M_\\odot$\n"
        f"(Inner DA+DA $1.23\\,M_\\odot \\Rightarrow M_2 = 2.42^{{+0.28}}_{{-0.25}}\\,M_\\odot$)",
        transform=ax_b.transAxes, fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#94a3b8", alpha=0.93), zorder=9,
    )

    img_p = EPOCH_DIR / "cutout_3985781052856829440_ls-dr10.jpg"
    if img_p.exists():
        ax_ins_b = ax_b.inset_axes([0.03, 0.64, 0.31, 0.31])
        im = mpimg.imread(img_p)
        ax_ins_b.imshow(im)
        h, w = im.shape[:2]
        for x1, x2, y1, y2 in [
            (w / 2, w / 2, h / 2 - 22, h / 2 - 8),
            (w / 2, w / 2, h / 2 + 8, h / 2 + 22),
            (w / 2 - 22, w / 2 - 8, h / 2, h / 2),
            (w / 2 + 8, w / 2 + 22, h / 2, h / 2),
        ]:
            ax_ins_b.plot([x1, x2], [y1, y2], color="#22c55e", lw=1.3)
        ax_ins_b.set_xticks([])
        ax_ins_b.set_yticks([])
        ax_ins_b.text(
            0.06, 0.07, "LS DR10 $grz$ (42\")", transform=ax_ins_b.transAxes, color="white", fontsize=6.4,
            bbox=dict(boxstyle="round,pad=0.14", fc="black", alpha=0.65),
        )

    # =========================================================================
    # PANEL C: SDSS Spectrum + Montreal DA M2(M1) Inset
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 0])
    sp_df = pd.read_csv(EPOCH_DIR / "sdss_spectrum_wdj1039.csv")
    wl_g = sp_df["wavelength_angstrom"].values
    fl_g = sp_df["flux_1e17"].values
    ax_c.plot(wl_g, fl_g, color="#cbd5e1", lw=0.5, label="Raw SDSS spectrum")
    ax_c.plot(
        wl_g, gaussian_filter1d(fl_g, sigma=3.5), color="#1e3a8a", lw=1.35,
        label=f"Montreal DA ($T_{{\\mathrm{{eff}}}}={wd_mod['teff_k']:.0f}\\pm{wd_mod['teff_err_k']:.0f}$ K)",
    )
    for b_name, b_wl, y_lbl in [("H$\\delta$", 4101.7, 13.8), ("H$\\gamma$", 4340.5, 13.8), ("H$\\beta$", 4861.3, 13.0), ("H$\\alpha$", 6562.8, 2.3)]:
        ax_c.axvline(b_wl, color="#dc2626", ls="--", lw=0.85, alpha=0.75)
        ax_c.text(b_wl + 28, y_lbl, b_name, color="#b91c1c", fontsize=8.0, fontweight="bold")
    ax_c.axvspan(7050, 7250, color="#fef3c7", alpha=0.50, label="TiO region (no M-dwarf)")
    ax_c.set_xlim(3820, 8850)
    ax_c.set_ylim(1.5, 15.6)
    ax_c.set_xlabel("Observed Wavelength [$\\mathrm{\\AA}$]")
    ax_c.set_ylabel("$F_\\lambda$ [$10^{-17}$ erg s$^{-1}$ cm$^{-2}$ $\\mathrm{\\AA}^{-1}$]")
    ax_c.set_title("C. Pure-H DA White Dwarf Spectrum & Companion Mass $M_2(M_1)$", fontweight="bold")
    ax_c.legend(loc="lower left", fontsize=7.2, framealpha=0.92)

    ax_ins_c = ax_c.inset_axes([0.45, 0.50, 0.52, 0.46])
    ax_ins_c.set_facecolor("white")
    m_grid = np.linspace(0.20, 1.35, 250)
    f_med = wd_mod["mc_m2_he_wd"]["f_med"]
    f_p16 = wd_mod["mc_m2_he_wd"]["f_p16"]
    f_p84 = wd_mod["mc_m2_he_wd"]["f_p84"]
    ax_ins_c.fill_between(
        m_grid,
        [solve_m2_from_mass_function(f_p16, m) for m in m_grid],
        [solve_m2_from_mass_function(f_p84, m) for m in m_grid],
        color="#c084fc", alpha=0.30,
    )
    ax_ins_c.plot(m_grid, [solve_m2_from_mass_function(f_med, m) for m in m_grid], color="#6b21a8", lw=1.8, label="$M_2(M_1)$")
    ax_ins_c.axhline(1.38, color="#dc2626", ls="--", lw=1.0, label="$M_{\\mathrm{Ch}}=1.38\\,M_\\odot$")
    ax_ins_c.axvspan(wd_mod["m_tauris_savonje_pop1"], wd_mod["m_tauris_savonje_pop2"], color="#f59e0b", alpha=0.34, label="T&S99 RLOF")
    ax_ins_c.errorbar(
        [wd_mod["m1_wd_msun"]], [wd_mod["mc_m2_he_wd"]["m2_med"]],
        xerr=[[wd_mod["m1_wd_msun"] - wd_mod["m1_wd_lo"]], [wd_mod["m1_wd_hi"] - wd_mod["m1_wd_msun"]]],
        yerr=[[wd_mod["mc_m2_he_wd"]["m2_med"] - wd_mod["mc_m2_he_wd"]["m2_p16"]], [wd_mod["mc_m2_he_wd"]["m2_p84"] - wd_mod["mc_m2_he_wd"]["m2_med"]]],
        fmt="o", ms=5.2, color="#dc2626", mec="black", ecolor="#334155", lw=1.0, zorder=8, label="He-WD",
    )
    ax_ins_c.errorbar(
        [wd_mod["inner_dwd_tot_msun"]], [wd_mod["mc_m2_inner_dwd"]["m2_med"]],
        xerr=[[0.12]], yerr=[[wd_mod["mc_m2_inner_dwd"]["m2_med"] - wd_mod["mc_m2_inner_dwd"]["m2_p16"]], [wd_mod["mc_m2_inner_dwd"]["m2_p84"] - wd_mod["mc_m2_inner_dwd"]["m2_med"]]],
        fmt="s", ms=4.8, color="#0284c7", mec="black", ecolor="#334155", lw=0.9, zorder=8, label="DA+DA",
    )
    ax_ins_c.set_xlim(0.18, 1.38)
    ax_ins_c.set_ylim(1.18, 2.82)
    ax_ins_c.set_xlabel("$M_1$ [$M_\\odot$]", fontsize=7.5, labelpad=1.0)
    ax_ins_c.set_ylabel("$M_2$ [$M_\\odot$]", fontsize=7.5, labelpad=1.0)
    ax_ins_c.tick_params(labelsize=6.9)
    ax_ins_c.legend(loc="upper left", fontsize=6.1, ncol=2, framealpha=0.92, columnspacing=0.6)

    # =========================================================================
    # PANEL D: Ephemeris-Locked Raw DR4 Epoch RVs (2 Purely Astrometric Orbits!)
    # =========================================================================
    gs_d = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[1, 1], hspace=0.36)
    df_ep_rv = pd.read_csv(EPOCH_DIR / "flagship_raw_epoch_rvs.csv")
    ph_g = np.linspace(0.0, 1.0, 400)

    for idx_d, (sid_d, fmt_d, col_d, ylim_d, txt_d) in enumerate([
        (
            6902164937487256192, "o", "#2563eb", (-132.0, 14.0),
            "Locked $(T_0,\\omega)$: $K_{1,\\mathrm{pred}}=34.8$ vs $|K_1|=33.0$ km/s ($\\Delta\\mathrm{BIC}=+219$)",
        ),
        (
            6129796948571405824, "s", "#059669", (-28.0, 72.0),
            "Locked $(T_0,\\omega+\\pi)$: $K_{1,\\mathrm{pred}}=20.2$ vs $|K_1|=16.5$ km/s ($\\chi^2_\\nu=2.42$, $\\Delta\\mathrm{BIC}=+48$)",
        ),
    ]):
        ax_d = fig.add_subplot(gs_d[idx_d, 0])
        r_d = gold[gold["source_id"] == sid_d].iloc[0]
        per_d = float(r_d["period"])
        ecc_d = float(r_d["eccentricity"])
        tp_d = float(r_d["t_periastron"])
        w_d = float(r_d["arg_periastron"])
        sub_d = df_ep_rv[df_ep_rv["source_id"] == sid_d]
        t_v = sub_d["obs_time_rv"].values
        v_v = sub_d["radial_velocity"].values
        e_v = np.maximum(sub_d["radial_velocity_error"].fillna(1.5).values, 0.35)

        ph_v, gamma_d, k1_sgn = fit_locked_rv_curve(t_v, v_v, e_v, per_d, ecc_d, tp_d, w_d)
        E_d = kepler_solve_eccentric_anomaly(2.0 * np.pi * ph_g, ecc_d)
        nu_d = np.arctan2(np.sqrt(max(0.0, 1.0 - ecc_d ** 2)) * np.sin(E_d), np.cos(E_d) - ecc_d)
        wr_d = np.deg2rad(w_d)
        v_mod = gamma_d + k1_sgn * (np.cos(nu_d + wr_d) + ecc_d * np.cos(wr_d))

        w_lbl = "\\omega+\\pi" if k1_sgn < 0 else "\\omega"
        ax_d.plot(ph_g, v_mod, color="#0f172a", lw=1.8, label=f"Astrometric $(T_0,{w_lbl})$ lock ($|K_1|={abs(k1_sgn):.1f}$ km/s)")
        ax_d.errorbar(ph_v, v_v, yerr=e_v, fmt=fmt_d, ms=4.6, mfc=col_d, mec="black", mew=0.55, ecolor="#64748b", label=f"Raw DR4 RVS ($N={len(t_v)}$)")
        ax_d.axhline(gamma_d, color="#94a3b8", ls="--", lw=0.8)
        ax_d.set_xlim(0.0, 1.0)
        ax_d.set_ylim(*ylim_d)
        ax_d.set_ylabel("RV [km s$^{-1}$]", fontsize=8.8)
        if idx_d == 0:
            ax_d.set_title(
                "D. Ephemeris-Locked Raw DR4 Epoch RVs: 6902164937487256192 ($P=72.1$ d)\n& 6129796948571405824 (Bottom, $P=1957.9$ d, $e=0.77$, $1.70\\,M_\\odot$)",
                fontweight="bold", fontsize=9.5,
            )
        else:
            ax_d.set_xlabel("Astrometric Orbital Phase $\\phi = (t - T_0) / P_{\\mathrm{orb}}$", fontsize=9.3)
        ax_d.text(0.025, 0.08, txt_d, transform=ax_d.transAxes, fontsize=7.0, bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#94a3b8", alpha=0.92))
        ax_d.legend(loc="upper right", fontsize=6.9, framealpha=0.92)
        ax_d.tick_params(labelsize=8.2)

    pdf_out = FIG_DIR / "rnaas_figure1.pdf"
    png_out = FIG_DIR / "rnaas_figure1.png"
    fig.savefig(pdf_out, bbox_inches="tight")
    fig.savefig(png_out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Successfully reproduced {pdf_out} and {png_out}")


if __name__ == "__main__":
    main()

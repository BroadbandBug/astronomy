"""
03_make_figure_and_stats.py

100% offline reproduction of Figure 1 (figures/rnaas_figure1.{pdf,png}) and every
numerical statistic reported in paper/rnaas_note.tex from the vetted CSV/JSON data
in data/.
"""
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.labelsize": 9.0,
    "axes.titlesize": 9.4,
    "xtick.labelsize": 7.9,
    "ytick.labelsize": 7.9,
    "legend.fontsize": 6.8,
    "axes.linewidth": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    summary = json.loads((DATA_DIR / "euclid_dr1_baseline_summary.json").read_text(encoding="utf-8"))
    df_base = pd.read_csv(DATA_DIR / "euclid_dr1_baseline_sample.csv", dtype={"object_id": str})
    df_101 = pd.read_csv(DATA_DIR / "euclid_dr1_vetted_101_multiwave.csv", dtype={"object_id": str})
    df_vet = pd.read_csv(DATA_DIR / "euclid_dr1_vetted_agn.csv", dtype={"object_id": str})
    df_spec = pd.read_csv(DATA_DIR / "euclid_dr1_featured_spectra.csv", dtype={"spectrum_id": str})

    ctrl_all = df_101[df_101["sample_class"] == "Baseline_Control"].copy()
    ctrl_fit = ctrl_all[ctrl_all["fit_pb_snr"] >= 3.5].copy()
    qso = df_101[df_101["sample_class"] == "BroadLine_QSO"].copy()

    t2 = df_vet[df_vet["spectral_class"] == "Narrow_Extreme_Type2"].copy()
    bl = df_vet[df_vet["spectral_class"] == "Broad_Intermediate_Type18_19"].copy()
    rem = df_vet[df_vet["spectral_class"] == "Narrow_Deblended_Below35"].copy()

    base_pb8 = df_base[df_base["pb_snr"] >= 8.0]
    assert len(df_base) == 15257
    assert len(base_pb8) == 8106
    assert len(df_vet) == 33
    assert len(t2) == 14 and len(bl) == 14 and len(rem) == 5

    # Exact offline statistical verification
    er_t2 = t2[t2["in_erass1_footprint"]]
    er_bl = bl[bl["in_erass1_footprint"]]
    tab_er = [
        [int((er_bl["xray_all"] != "none").sum()), int((er_bl["xray_all"] == "none").sum())],
        [int((er_t2["xray_all"] != "none").sum()), int((er_t2["xray_all"] == "none").sum())],
    ]
    _, p_er_t2_bl = fisher_exact(tab_er)

    er_all = df_vet[df_vet["in_erass1_footprint"]]
    er_a_bl = er_all["fit_he_fwhm_kms"] >= 1800.0
    er_a_x = er_all["xray_all"] != "none"
    tab_er_all = [
        [int((er_a_bl & er_a_x).sum()), int((er_a_bl & (~er_a_x)).sum())],
        [int(((~er_a_bl) & er_a_x).sum()), int(((~er_a_bl) & (~er_a_x)).sum())],
    ]
    _, p_er_all = fisher_exact(tab_er_all)

    _, p_wise_all = mannwhitneyu(df_vet["wise_w1w2"].dropna(), ctrl_all["wise_w1w2"].dropna(), alternative="two-sided")
    _, p_wise_t2 = mannwhitneyu(t2["wise_w1w2"].dropna(), ctrl_all["wise_w1w2"].dropna(), alternative="two-sided")
    _, p_fe_ctrl = mannwhitneyu(t2["fit_FeII_PaB"].dropna(), ctrl_fit["fit_FeII_PaB"].dropna(), alternative="two-sided")
    t2_pb8 = t2[t2["pb_snr"] >= 8.0]
    _, p_fe_ctrl_pb8 = mannwhitneyu(t2_pb8["fit_FeII_PaB"].dropna(), ctrl_fit["fit_FeII_PaB"].dropna(), alternative="two-sided")
    _, p_fe_bl = mannwhitneyu(t2["fit_FeII_PaB"].dropna(), bl["fit_FeII_PaB"].dropna(), alternative="two-sided")
    _, p_fe_qso = mannwhitneyu(t2["fit_FeII_PaB"].dropna(), qso["fit_FeII_PaB"].dropna(), alternative="two-sided")
    _, p_he_s3 = mannwhitneyu(t2["fit_HeI_SIII"].dropna(), ctrl_fit["fit_HeI_SIII"].dropna(), alternative="two-sided")
    _, p_fe_s3 = mannwhitneyu(t2["fit_FeII_SIII"].dropna(), ctrl_fit["fit_FeII_SIII"].dropna(), alternative="two-sided")
    new6 = df_vet[~df_vet["in_prior_agn_catalog"]]
    new6_multi = new6[(new6["xray_all"] != "none") | (new6["radio_all"] != "none") | (new6["wise_w1w2"] >= 0.80)]
    rad_all = df_vet["radio_all"] != "none"
    rad_t2 = t2["radio_all"] != "none"
    _, p_rad_all = mannwhitneyu(df_vet.loc[rad_all, "fit_FeII_PaB"].dropna(), df_vet.loc[~rad_all, "fit_FeII_PaB"].dropna(), alternative="two-sided")
    _, p_rad_t2 = mannwhitneyu(t2.loc[rad_t2, "fit_FeII_PaB"].dropna(), t2.loc[~rad_t2, "fit_FeII_PaB"].dropna(), alternative="two-sided")

    print("=== VERIFIED PAPER NUMBERS ===")
    print(f"Matched narrow-line baseline (PaB S/N>=4.3): N={len(df_base)} (P99={df_base['hei_pab_unbiased'].quantile(0.99):.2f})")
    print(f"High-S/N baseline (PaB S/N>=8.0): N={len(base_pb8)} (Deep={(base_pb8['survey']=='DEEP').sum()}, Wide={(base_pb8['survey']=='WIDE').sum()}); P95/P99/P99.5={base_pb8['hei_pab_unbiased'].quantile(0.95):.2f}/{base_pb8['hei_pab_unbiased'].quantile(0.99):.2f}/{base_pb8['hei_pab_unbiased'].quantile(0.995):.2f}")
    print(f"Clean RGS-vetted AGNs: N={len(df_vet)} (T2={len(t2)}, BL={len(bl)}, Deblended<3.5={len(rem)}; isolated 5\"={int((df_vet['brighter_neighbor_5arcsec']==0).sum())})")
    print(f"Prior AGN catalog overlap: {int(df_vet['in_prior_agn_catalog'].sum())}/{len(df_vet)} ({100*df_vet['in_prior_agn_catalog'].mean():.1f}%); newly identified={len(new6)} (T2={int((~t2['in_prior_agn_catalog']).sum())}; multiwave corroborated={len(new6_multi)}/{len(new6)}); no prior z={int((~df_vet['has_prior_z_simbad_ned']).sum())}/{len(df_vet)}")
    print(f"WISE W1-W2: vetted med={df_vet['wise_w1w2'].median():.2f} (T2={t2['wise_w1w2'].median():.2f}) vs random controls med={ctrl_all['wise_w1w2'].median():.2f} (p={p_wise_all:.2e}; T2 p={p_wise_t2:.2e})")
    print(f"Deblended [Fe II]/PaB: T2 med={t2['fit_FeII_PaB'].median():.2f} vs Ctrl={ctrl_fit['fit_FeII_PaB'].median():.2f} (p={p_fe_ctrl:.4f}; matched cat PaB S/N>=8 N={len(t2_pb8)} med={t2_pb8['fit_FeII_PaB'].median():.2f} p={p_fe_ctrl_pb8:.5f}), BL={bl['fit_FeII_PaB'].median():.2f} (p={p_fe_bl:.4f}), QSO={qso['fit_FeII_PaB'].median():.2f} (p={p_fe_qso:.4f})")
    print(f"PaB-independent ratios: He I*/[S III] T2 med={t2['fit_HeI_SIII'].median():.2f} vs Ctrl={ctrl_fit['fit_HeI_SIII'].median():.2f} (p={p_he_s3:.4f}); [Fe II]/[S III] T2 med={t2['fit_FeII_SIII'].median():.2f} vs Ctrl={ctrl_fit['fit_FeII_SIII'].median():.2f} (p={p_fe_s3:.4f})")
    print(f"eRASS1-DE X-ray: BL {tab_er[0][0]}/{sum(tab_er[0])} vs T2 {tab_er[1][0]}/{sum(tab_er[1])} (p={p_er_t2_bl:.5f}); All by FWHM>=1800: {tab_er_all[0][0]}/{sum(tab_er_all[0])} vs {tab_er_all[1][0]}/{sum(tab_er_all[1])} (p={p_er_all:.4f})")
    print(f"Radio vs [Fe II]/PaB: All 33 ({int(rad_all.sum())}/33) p={p_rad_all:.4f}; T2 alone ({int(rad_t2.sum())}/14) p={p_rad_t2:.4f}")

    # Build 2x2 publication Figure 1
    fig = plt.figure(figsize=(11.0, 8.5), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.06], height_ratios=[1.0, 1.08], hspace=0.32, wspace=0.28)

    # ---------------- PANEL A: Apples-to-Apples Catalog Baseline vs Vetted Outliers ----------------
    ax_a = fig.add_subplot(gs[0, 0])
    b_det = df_base[df_base["hei_pab_unbiased"] > 0.05]
    n_cens = len(df_base) - len(b_det)
    ax_a.scatter(
        b_det["hei_pab_unbiased"], b_det["siii_pab"],
        s=6, c="#94a3b8", alpha=0.35, edgecolors="none", rasterized=True,
        label=f"DR1 narrow baseline ($N={len(df_base):,}$; {n_cens:,} cens.)",
    )
    p99_43 = df_base["hei_pab_unbiased"].quantile(0.99)
    ax_a.axvline(p99_43, color="#475569", ls="--", lw=0.95, zorder=3)
    ax_a.axvline(5.0, color="#b91c1c", ls=":", lw=0.95, zorder=3)
    ax_a.text(p99_43 * 0.88, 23.0, f"99th pct ({p99_43:.2f})", fontsize=6.9, color="#334155", rotation=90, va="top", ha="right")
    ax_a.text(4.65, 23.0, "Selection cut (5.0)", fontsize=6.8, color="#991b1b", rotation=90, va="top", ha="right")

    # Plot CATALOG ratios for the 33 vetted systems so Panel (a) is strictly apples-to-apples!
    ax_a.scatter(
        t2["hei_pab_unbiased"], t2["siii_pab"],
        s=44, c="#d9480f", edgecolors="black", lw=0.6, zorder=5,
        label=f"Narrow Type 2 ($N={len(t2)}$)",
    )
    ax_a.scatter(
        bl["hei_pab_unbiased"], bl["siii_pab"],
        s=46, marker="D", c="#1d4ed8", edgecolors="black", lw=0.6, zorder=5,
        label=f"Broad Type 1.8/1.9 ($N={len(bl)}$)",
    )
    ax_a.scatter(
        rem["hei_pab_unbiased"], rem["siii_pab"],
        s=36, marker="s", c="#64748b", edgecolors="black", lw=0.55, zorder=4,
        label=f"Narrow deblended $<3.5$ ($N={len(rem)}$)",
    )
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(0.20, 32.0)
    ax_a.set_ylim(0.18, 28.0)
    ax_a.set_xlabel(r"Catalog $\mathrm{He\,I^*}\,\lambda 10833\ /\ \mathrm{Pa}\beta$")
    ax_a.set_ylabel(r"Catalog $[\mathrm{S\,III}]\,\lambda 9533\ /\ \mathrm{Pa}\beta$")
    ax_a.set_title("(a) DR1 Matched Catalog Baseline vs. Vetted Tail", loc="left", fontweight="bold")
    ax_a.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cbd5e1", fontsize=6.5)
    ax_a.grid(True, which="major", ls=":", lw=0.5, alpha=0.5)

    # ---------------- PANEL B: Deblended Raw NISP [Fe II]/PaB vs He I*/PaB Plane ----------------
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.axhspan(-0.35, 0.60, color="#ecfdf5", alpha=0.50, zorder=0)
    ax_b.axhspan(0.60, 2.40, color="#fff7ed", alpha=0.55, zorder=0)
    ax_b.axhline(0.60, color="#9a3412", ls="--", lw=0.9, alpha=0.8)
    ax_b.axvline(3.50, color="#475569", ls=":", lw=0.85, alpha=0.75)
    ax_b.text(0.40, -0.27, "Star-forming / broad-line BLR (<0.6)", fontsize=6.7, color="#065f46")
    ax_b.text(0.40, 2.22, "AGN partially ionized zone / shocks (>0.6)", fontsize=6.7, color="#9a3412")

    ax_b.errorbar(
        ctrl_fit["fit_HeI_PaB"].clip(lower=0.35), ctrl_fit["fit_FeII_PaB"].clip(lower=-0.28),
        xerr=ctrl_fit["fit_HeI_PaB_err"].clip(upper=1.5), yerr=ctrl_fit["fit_FeII_PaB_err"].clip(upper=0.5),
        fmt="o", ms=4.0, color="#16a34a", alpha=0.72, elinewidth=0.55, capsize=0,
        label=f"Random controls ($N={len(ctrl_fit)}$)", zorder=3,
    )
    ax_b.errorbar(
        qso["fit_HeI_PaB"], qso["fit_FeII_PaB"],
        xerr=qso["fit_HeI_PaB_err"].clip(upper=1.0), yerr=qso["fit_FeII_PaB_err"].clip(upper=0.2),
        fmt="^", ms=5.0, color="#7c3aed", alpha=0.85, elinewidth=0.55, capsize=0,
        label=f"Type 1 QSOs ($N={len(qso)}$)", zorder=4,
    )
    ax_b.errorbar(
        rem["fit_HeI_PaB"], rem["fit_FeII_PaB"],
        xerr=rem["fit_HeI_PaB_err"].clip(upper=1.5), yerr=rem["fit_FeII_PaB_err"].clip(upper=0.5),
        fmt="s", ms=4.8, color="#64748b", mec="black", mew=0.5, elinewidth=0.6, capsize=0,
        label=f"Narrow deblended $<3.5$ ($N={len(rem)}$)", zorder=4,
    )
    ax_b.errorbar(
        bl["fit_HeI_PaB"], bl["fit_FeII_PaB"],
        xerr=bl["fit_HeI_PaB_err"].clip(upper=2.0), yerr=bl["fit_FeII_PaB_err"].clip(upper=0.5),
        fmt="D", ms=5.6, color="#1d4ed8", mec="black", mew=0.55, elinewidth=0.7, ecolor="#1e40af", capsize=0,
        label=f"Broad Type 1.8/1.9 ($N={len(bl)}$)", zorder=5,
    )
    ax_b.errorbar(
        t2["fit_HeI_PaB"], t2["fit_FeII_PaB"],
        xerr=t2["fit_HeI_PaB_err"].clip(upper=3.0), yerr=t2["fit_FeII_PaB_err"].clip(upper=0.5),
        fmt="o", ms=6.0, color="#d9480f", mec="black", mew=0.6, elinewidth=0.75, ecolor="#9a3412", capsize=0,
        label=f"Narrow Type 2 ($N={len(t2)}$)", zorder=6,
    )
    rad_sub = df_vet[df_vet["radio_all"] != "none"]
    ax_b.scatter(
        rad_sub["fit_HeI_PaB"], rad_sub["fit_FeII_PaB"],
        s=110, facecolors="none", edgecolors="#111827", lw=1.15, zorder=7,
        label=f"Radio-detected ($N={len(rad_sub)}$)",
    )

    ann_b = [
        ("-577141623472307175", "PKS 0349-473", (6, -24), "left"),
        ("-621617372500022154", "-621617372500022154\n(new, 8.5$\\sigma$ [Fe II])", (12, 12), "left"),
        ("-686818817532357661", "-686818817532357661\n(eRASS1+RACS)", (-16, 26), "center"),
        ("-579546263503877545", "-579546263503877545\n(13.6$\\sigma$ [Fe II])", (14, -28), "left"),
    ]
    for oid_a, lbl_a, off_a, ha_a in ann_b:
        ra_row = df_vet[df_vet["object_id"] == oid_a].iloc[0]
        ax_b.annotate(
            lbl_a,
            xy=(ra_row["fit_HeI_PaB"], ra_row["fit_FeII_PaB"]),
            xytext=off_a, textcoords="offset points",
            fontsize=5.8, color="#111827", ha=ha_a,
            arrowprops=dict(arrowstyle="-", lw=0.5, color="#475569"),
            zorder=8,
        )

    ax_b.set_xscale("log")
    ax_b.set_xlim(0.35, 50.0)
    ax_b.set_ylim(-0.34, 2.45)
    ax_b.set_xlabel(r"Deblended NISP $\mathrm{He\,I^*}\,\lambda 10833\ /\ \mathrm{Pa}\beta$")
    ax_b.set_ylabel(r"Deblended $[\mathrm{Fe\,II}]\,\lambda 12570\ /\ \mathrm{Pa}\beta$")
    ax_b.set_title("(b) Deblended Near-IR AGN Diagnostic Plane", loc="left", fontweight="bold")
    ax_b.legend(loc="upper left", bbox_to_anchor=(0.01, 0.90), frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cbd5e1", fontsize=6.1)
    ax_b.grid(True, which="major", ls=":", lw=0.5, alpha=0.45)

    # ---------------- PANEL C: Spike-Cleaned Rest-Frame Euclid NISP 1D Spectra ----------------
    ax_c = fig.add_subplot(gs[1, 0])
    n_stack = int(summary["n_baseline_controls_in_stack"])
    spec_order = [
        ("Baseline_Control_Stack", "Random Control Stack", f"$N={n_stack}$ median", "#15803d", 0.0),
        ("-370102364355864864", "-370102364355864864", "$z=0.30$, eRASS1 Type 1.9", "#1d4ed8", 2.1),
        ("-788293812468688761", "-788293812468688761", "$z=0.28$, new, 6.1$\\sigma$ [Fe II]", "#b45309", 4.5),
        ("-621617372500022154", "-621617372500022154", "$z=0.42$, new, 8.5$\\sigma$ [Fe II]", "#c2410c", 7.1),
        ("-579546263503877545", "-579546263503877545", "$z=0.34$, 13.6$\\sigma$ [Fe II]", "#dc2626", 9.9),
        ("-577141623472307175", "PKS 0349-473", "$z=0.28$, 4.4$\\sigma$ [Fe II]", "#7f1d1d", 12.9),
    ]
    line_marks = [
        (9071.1, "[S III]"),
        (9533.2, "[S III]"),
        (10833.3, "He I*"),
        (12570.2, "[Fe II]"),
        (12821.6, r"Pa$\beta$"),
    ]
    for lw_m, _ in line_marks:
        ax_c.axvline(lw_m, color="#94a3b8", ls="--", lw=0.75, zorder=1)

    for sid, id_lbl, info_lbl, col_s, y_off in spec_order:
        sub_s = df_spec[df_spec["spectrum_id"] == sid].sort_values("rest_wl_A")
        rw = sub_s["rest_wl_A"].values
        fl = sub_s["flux"].values
        if sid == "Baseline_Control_Stack":
            norm_fl = fl
        else:
            cw = ((rw >= 9150) & (rw <= 9420)) | ((rw >= 9680) & (rw <= 10220)) | ((rw >= 11120) & (rw <= 12420))
            p = np.polyfit(rw[cw], fl[cw], 1)
            net = fl - np.polyval(p, rw)
            pb_pk = np.max(net[(rw >= 12770) & (rw <= 12875)])
            norm_fl = np.clip(net / pb_pk, -0.5, 4.1)
        ax_c.plot(rw, norm_fl + y_off, color=col_s, lw=1.0, zorder=4)
        dy_lbl = 0.85 if sid == "-577141623472307175" else 0.48
        ax_c.text(
            11780, y_off + dy_lbl, f"{id_lbl}\n({info_lbl})",
            fontsize=6.1, color=col_s, fontweight="bold", ha="center", va="bottom",
            linespacing=1.05, zorder=6,
            bbox=dict(boxstyle="round,pad=0.10", facecolor="white", alpha=0.86, edgecolor="none"),
        )

    for lw_m, ltxt in line_marks:
        x_adj = -105 if lw_m == 12570.2 else (65 if lw_m == 12821.6 else (75 if lw_m == 9071.1 else 0))
        ax_c.text(lw_m + x_adj, 17.45, ltxt, fontsize=6.8, ha="center", va="bottom", color="#1e293b", fontweight="bold")

    ax_c.set_xlim(8950, 13120)
    ax_c.set_ylim(-0.7, 18.55)
    ax_c.set_xlabel(r"Rest-Frame Wavelength ($\mathrm{\AA}$)")
    ax_c.set_ylabel(r"Continuum-Subtracted Flux ($\mathrm{Pa}\beta = 1$, offset; clipped at 4.1)")
    ax_c.set_title("(c) Spike-Cleaned Euclid NISP 1D Spectra", loc="left", fontweight="bold")
    ax_c.grid(True, axis="x", ls=":", lw=0.4, alpha=0.4)

    # ---------------- PANEL D: Mid-IR Torus Color vs Deblended [Fe II]/PaB & X-Ray Dichotomy ----------------
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axhline(0.80, color="#475569", ls="--", lw=0.95, zorder=2)
    ax_d.axvline(0.60, color="#9a3412", ls=":", lw=0.85, alpha=0.8, zorder=2)
    ax_d.text(1.94, 0.77, "Stern+2012 ($W1-W2 = 0.80$)", fontsize=6.5, color="#334155", ha="right", va="top")

    ctrl_w = ctrl_fit[ctrl_fit["wise_w1w2"].notna()]
    ax_d.scatter(
        ctrl_w["fit_FeII_PaB"], ctrl_w["wise_w1w2"],
        s=24, c="#16a34a", alpha=0.68, label=f"Random controls ($N={len(ctrl_w)}$)", zorder=3,
    )
    qso_w = qso[qso["wise_w1w2"].notna()]
    ax_d.scatter(
        qso_w["fit_FeII_PaB"], qso_w["wise_w1w2"],
        s=30, marker="^", c="#7c3aed", alpha=0.80, label="Type 1 QSOs", zorder=3,
    )

    # Plot 33 vetted hosts by X-ray detection and spectral class
    t2_in = t2[t2["in_erass1_footprint"]]
    t2_out = t2[~t2["in_erass1_footprint"]]
    bl_x = df_vet[(df_vet["xray_all"] != "none") & (df_vet["spectral_class"] == "Broad_Intermediate_Type18_19")]
    bl_nx = df_vet[(df_vet["xray_all"] == "none") & (df_vet["spectral_class"] == "Broad_Intermediate_Type18_19")]
    rem_x = rem[rem["xray_all"] != "none"]
    rem_nx = rem[rem["xray_all"] == "none"]

    ax_d.scatter(
        t2_in["fit_FeII_PaB"], t2_in["wise_w1w2"],
        s=50, c="#d9480f", edgecolors="black", lw=0.6, zorder=5,
        label=f"Narrow Type 2, eRASS1-silent ($N={len(t2_in)}$)",
    )
    ax_d.scatter(
        t2_out["fit_FeII_PaB"], t2_out["wise_w1w2"],
        s=46, c="#fb923c", edgecolors="black", lw=0.6, zorder=5,
        label=f"Narrow Type 2, outside eRASS1 ($N={len(t2_out)}$)",
    )
    ax_d.scatter(
        bl_x["fit_FeII_PaB"], bl_x["wise_w1w2"],
        s=85, marker="*", c="#1d4ed8", edgecolors="black", lw=0.55, zorder=6,
        label=f"Broad Type 1.8/1.9, X-ray det. ($N={len(bl_x)}$)",
    )
    ax_d.scatter(
        bl_nx["fit_FeII_PaB"], bl_nx["wise_w1w2"],
        s=42, marker="D", c="#93c5fd", edgecolors="black", lw=0.55, zorder=5,
        label=f"Broad Type 1.8/1.9, X-ray undet. ($N={len(bl_nx)}$)",
    )
    ax_d.scatter(
        rem_x["fit_FeII_PaB"], rem_x["wise_w1w2"],
        s=75, marker="*", c="#64748b", edgecolors="black", lw=0.5, zorder=5,
        label=f"Deblended $<3.5$ (star = X-ray, $N={len(rem)}$)",
    )
    ax_d.scatter(
        rem_nx["fit_FeII_PaB"], rem_nx["wise_w1w2"],
        s=32, marker="s", c="#94a3b8", edgecolors="black", lw=0.5, zorder=4,
    )

    rad_d = df_vet[df_vet["radio_all"] != "none"]
    ax_d.scatter(
        rad_d["fit_FeII_PaB"], rad_d["wise_w1w2"],
        s=115, facecolors="none", edgecolors="#111827", lw=1.1, zorder=7,
    )

    # Non-overlapping callouts in clean whitespace
    row_621 = df_vet[df_vet["object_id"] == "-621617372500022154"].iloc[0]
    ax_d.annotate(
        "-621617372500022154\n(new, $W1-W2=0.54$)",
        xy=(row_621["fit_FeII_PaB"], row_621["wise_w1w2"]),
        xytext=(-105, -24), textcoords="offset points",
        fontsize=6.2, color="#111827",
        arrowprops=dict(arrowstyle="-", lw=0.55, color="#475569"),
        zorder=8,
    )
    row_686 = df_vet[df_vet["object_id"] == "-686818817532357661"].iloc[0]
    ax_d.annotate(
        "-686818817532357661\n(eRASS1+RACS)",
        xy=(row_686["fit_FeII_PaB"], row_686["wise_w1w2"]),
        xytext=(-78, 22), textcoords="offset points",
        fontsize=6.1, color="#111827",
        arrowprops=dict(arrowstyle="-", lw=0.55, color="#475569"),
        zorder=8,
    )

    ax_d.set_xlim(-0.28, 1.98)
    ax_d.set_ylim(-0.78, 1.82)
    ax_d.set_xlabel(r"Deblended $[\mathrm{Fe\,II}]\,\lambda 12570\ /\ \mathrm{Pa}\beta$")
    ax_d.set_ylabel(r"WISE $W1 - W2$ (Vega mag)")
    ax_d.set_title("(d) Mid-IR Torus Color & X-Ray Obscuration Split", loc="left", fontweight="bold")
    ax_d.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cbd5e1", fontsize=5.9)
    ax_d.grid(True, ls=":", lw=0.5, alpha=0.45)

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'rnaas_figure1.pdf'} and {FIG_DIR / 'rnaas_figure1.png'}")


if __name__ == "__main__":
    main()

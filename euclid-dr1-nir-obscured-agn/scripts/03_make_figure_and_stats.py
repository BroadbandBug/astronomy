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
    "font.size": 8.5,
    "axes.labelsize": 9.2,
    "axes.titlesize": 9.5,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.4,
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
    df_95 = pd.read_csv(DATA_DIR / "euclid_dr1_vetted_95_multiwave.csv", dtype={"object_id": str})
    df_27 = pd.read_csv(DATA_DIR / "euclid_dr1_27_strictly_vetted.csv", dtype={"object_id": str})
    df_spec = pd.read_csv(DATA_DIR / "euclid_dr1_featured_spectra.csv", dtype={"spectrum_id": str})

    sf = df_95[df_95["sample_class"] == "Normal_SF_Control"].copy()
    qso = df_95[df_95["sample_class"] == "BroadLine_QSO"].copy()

    # Verify key statistical assertions
    assert len(df_base) == 8106
    assert len(df_27) == 27
    hi_fe = df_27["raw_feii_snr"] >= 5.0
    rad_det = df_27["radio_all"] != "none"
    _, p_rad = fisher_exact([
        [int((hi_fe & rad_det).sum()), int((hi_fe & (~rad_det)).sum())],
        [int(((~hi_fe) & rad_det).sum()), int(((~hi_fe) & (~rad_det)).sum())],
    ])
    er = df_27[df_27["in_erass1_footprint"]]
    er_fe = er["raw_feii_snr"] >= 4.5
    er_x = er["xray_all"] != "none"
    _, p_xr = fisher_exact([
        [int((er_fe & er_x).sum()), int((er_fe & (~er_x)).sum())],
        [int(((~er_fe) & er_x).sum()), int(((~er_fe) & (~er_x)).sum())],
    ])
    _, p_mw = mannwhitneyu(df_27["wise_w1w2"].dropna(), sf["wise_w1w2"].dropna(), alternative="two-sided")

    print("=== VERIFIED PAPER NUMBERS ===")
    print(f"Baseline narrow-line sample: N = {len(df_base)} (Deep={(df_base['survey']=='DEEP').sum()}, Wide={(df_base['survey']=='WIDE').sum()})")
    print(f"Baseline He I*/PaB P95 = {df_base['hei_pab_unbiased'].quantile(0.95):.2f}, P99 = {df_base['hei_pab_unbiased'].quantile(0.99):.2f}, P99.5 = {df_base['hei_pab_unbiased'].quantile(0.995):.2f}")
    print(f"Baseline median [S III]/PaB = {df_base['siii_pab'].median():.2f}, [S III] 9533/9071 = {df_base['siii_doublet'].median():.2f}")
    print(f"Extreme catalog candidates: {summary['n_extreme_candidates_initial']} -> Strictly vetted: {len(df_27)} ({(df_27['simbad_3arcsec']=='UNCATALOGUED').sum()} uncatalogued, {(df_27['simbad_3arcsec']!='UNCATALOGUED').sum()} benchmarks)")
    print(f"J_E/H_E calibration ratio range: {df_27['jh_cal_ratio'].min():.2f} - {df_27['jh_cal_ratio'].max():.2f}")
    print(f"[Fe II] 12570 > 5sig: {int(hi_fe.sum())}/27 (up to {df_27['raw_feii_snr'].max():.1f}sig); Type 1 QSOs >=4sig: {int((qso['raw_feii_snr']>=4.0).sum())}/{len(qso)}")
    print(f"WISE W1-W2 >= 0.80: {int((df_27['wise_w1w2']>=0.80).sum())}/27 (median {df_27['wise_w1w2'].median():.2f} vs SF control {sf['wise_w1w2'].median():.2f}, Mann-Whitney p = {p_mw:.4f})")
    print(f"Radio vs [Fe II]>5sig: {int((hi_fe & rad_det).sum())}/{int(hi_fe.sum())} vs {int(((~hi_fe) & rad_det).sum())}/{int((~hi_fe).sum())} (Fisher p = {p_rad:.4f})")
    print(f"eRASS1-DE X-ray vs [Fe II]>=4.5sig: {int((er_fe & er_x).sum())}/{int(er_fe.sum())} vs {int(((~er_fe) & er_x).sum())}/{int((~er_fe).sum())} (Fisher p = {p_xr:.4f})")

    # Build 2x2 publication Figure 1
    fig = plt.figure(figsize=(10.8, 8.3), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.06], height_ratios=[1.0, 1.08], hspace=0.32, wspace=0.28)

    # ---------------- PANEL A: Full-DR1 Eddington-unbiased Baseline vs Vetted Extreme Tail ----------------
    ax_a = fig.add_subplot(gs[0, 0])
    b_pos = df_base[df_base["hei_pab_unbiased"] > 0.05]
    n_non = len(df_base) - len(b_pos)
    ax_a.scatter(
        b_pos["hei_pab_unbiased"], b_pos["siii_pab"],
        s=7, c="#8fa3b8", alpha=0.35, edgecolors="none", rasterized=True,
        label=f"DR1 baseline ($N={len(df_base):,}$; {n_non:,} $\\mathrm{{He\\,I^*}}$ non-det.)",
    )
    p99 = df_base["hei_pab_unbiased"].quantile(0.99)
    ax_a.axvline(p99, color="#475569", ls="--", lw=1.0, zorder=3)
    ax_a.text(p99 * 0.88, 19.5, f"99th pct ({p99:.2f})", fontsize=7.3, color="#334155", rotation=90, va="top", ha="right")

    nl_vet = df_27[df_27["he_fwhm_kms"] < 1800.0]
    bl_vet = df_27[df_27["he_fwhm_kms"] >= 1800.0]
    ax_a.scatter(
        nl_vet["raw_HeI_PaB"], nl_vet["raw_SIII_PaB"],
        s=44, c="#d9480f", edgecolors="black", lw=0.6, zorder=5,
        label=f"Vetted narrow-line ($N={len(nl_vet)}$, $\\mathrm{{FWHM}}<1800$)",
    )
    ax_a.scatter(
        bl_vet["raw_HeI_PaB"], bl_vet["raw_SIII_PaB"],
        s=52, marker="D", c="#1d4ed8", edgecolors="black", lw=0.6, zorder=5,
        label=f"Vetted Type 1.8/1.9 ($N={len(bl_vet)}$, $\\mathrm{{FWHM}}\\geq 1800$)",
    )
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(0.18, 22.0)
    ax_a.set_ylim(0.18, 25.0)
    ax_a.set_xlabel(r"$\mathrm{He\,I^*}\,\lambda 10833\ /\ \mathrm{Pa}\beta$")
    ax_a.set_ylabel(r"$[\mathrm{S\,III}]\,\lambda 9533\ /\ \mathrm{Pa}\beta$")
    ax_a.set_title("(a) DR1 Unbiased Baseline vs. Extreme Sample", loc="left", fontweight="bold")
    ax_a.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cbd5e1")
    ax_a.grid(True, which="major", ls=":", lw=0.5, alpha=0.5)

    # ---------------- PANEL B: Space Near-IR [Fe II] 12570 / PaBeta vs He I* 10833 / PaBeta Diagnostic ----------------
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.axhspan(-0.35, 0.60, color="#ecfdf5", alpha=0.55, zorder=0)
    ax_b.axhspan(0.60, 2.00, color="#fff7ed", alpha=0.60, zorder=0)
    ax_b.axhspan(2.00, 2.85, color="#fef2f2", alpha=0.60, zorder=0)
    ax_b.axhline(0.60, color="#9a3412", ls="--", lw=0.9, alpha=0.8)
    ax_b.axhline(2.00, color="#991b1b", ls="-.", lw=0.9, alpha=0.8)
    ax_b.text(0.60, -0.23, "Star-forming / dense BLR (<0.6)", fontsize=7.0, color="#065f46")
    ax_b.text(0.60, 0.65, "AGN partially ionized zone (0.6–2.0)", fontsize=7.0, color="#9a3412")
    ax_b.text(0.60, 2.58, "Fast radiative shocks (>2.0)", fontsize=7.0, color="#991b1b")

    ax_b.errorbar(
        sf["raw_HeI_PaB"], sf["raw_FeII_PaB"],
        xerr=sf["raw_HeI_PaB_err"], yerr=sf["raw_FeII_PaB_err"],
        fmt="o", ms=4.5, color="#16a34a", alpha=0.75, elinewidth=0.6, capsize=0,
        label=f"SF controls ($N={len(sf)}$)", zorder=3,
    )
    ax_b.errorbar(
        qso["raw_HeI_PaB"], qso["raw_FeII_PaB"].clip(lower=-0.25),
        xerr=qso["raw_HeI_PaB_err"], yerr=qso["raw_FeII_PaB_err"],
        fmt="^", ms=5.5, color="#7c3aed", alpha=0.85, elinewidth=0.6, capsize=0,
        label=f"Type 1 QSOs ($N={len(qso)}$)", zorder=4,
    )
    ax_b.errorbar(
        nl_vet["raw_HeI_PaB"], nl_vet["raw_FeII_PaB"],
        xerr=nl_vet["raw_HeI_PaB_err"], yerr=nl_vet["raw_FeII_PaB_err"],
        fmt="o", ms=6.2, color="#d9480f", mec="black", mew=0.6, elinewidth=0.75, ecolor="#9a3412", capsize=0,
        label=r"Vetted narrow-line ($\mathrm{qso\_prob}<0.1$)", zorder=5,
    )
    ax_b.errorbar(
        bl_vet["raw_HeI_PaB"], bl_vet["raw_FeII_PaB"],
        xerr=bl_vet["raw_HeI_PaB_err"], yerr=bl_vet["raw_FeII_PaB_err"],
        fmt="D", ms=6.0, color="#1d4ed8", mec="black", mew=0.6, elinewidth=0.75, ecolor="#1e40af", capsize=0,
        label=r"Vetted Type 1.8/1.9 ($\mathrm{qso\_prob}<0.1$)", zorder=5,
    )
    rad_sub = df_27[df_27["radio_all"] != "none"]
    ax_b.scatter(
        rad_sub["raw_HeI_PaB"], rad_sub["raw_FeII_PaB"],
        s=115, facecolors="none", edgecolors="#111827", lw=1.2, ls="-", zorder=6,
        label=f"Radio-detected ($N={len(rad_sub)}$)",
    )

    ann_b = [
        ("-577141623472307175", "PKS 0349-473", (-58, 7)),
        ("-812116805497345075", "-812116805497345075", (-62, 16)),
        ("-621617372500022154", "-621617372500022154\n(11.6$\\sigma$ [Fe II])", (7, -15)),
        ("-579546263503877545", "-579546263503877545\n(17.5$\\sigma$ [Fe II])", (7, -30)),
    ]
    for oid_a, lbl_a, off_a in ann_b:
        ra_row = df_27[df_27["object_id"] == oid_a].iloc[0]
        ax_b.annotate(
            lbl_a,
            xy=(ra_row["raw_HeI_PaB"], ra_row["raw_FeII_PaB"]),
            xytext=off_a, textcoords="offset points",
            fontsize=6.3, color="#111827",
            arrowprops=dict(arrowstyle="-", lw=0.5, color="#475569"),
        )

    ax_b.set_xscale("log")
    ax_b.set_xlim(0.50, 34.0)
    ax_b.set_ylim(-0.32, 2.82)
    ax_b.set_xlabel(r"Raw NISP $\mathrm{He\,I^*}\,\lambda 10833\ /\ \mathrm{Pa}\beta$")
    ax_b.set_ylabel(r"Uncataloged $[\mathrm{Fe\,II}]\,\lambda 12570\ /\ \mathrm{Pa}\beta$")
    ax_b.set_title("(b) Space Near-IR AGN & Shock Diagnostic Plane", loc="left", fontweight="bold")
    ax_b.legend(loc="upper left", bbox_to_anchor=(0.01, 0.77), frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cbd5e1", fontsize=6.7)
    ax_b.grid(True, which="major", ls=":", lw=0.5, alpha=0.45)

    # ---------------- PANEL C: Continuum-Subtracted Rest-Frame Euclid NISP 1D Spectra ----------------
    ax_c = fig.add_subplot(gs[1, 0])
    spec_order = [
        ("Normal_SF_Control_Stack24", "SF Control Stack", "$N=24$ median", "#15803d", 0.0),
        ("-370102364355864864", "-370102364355864864", "$z=0.30$, eRASS1 Type 1.9", "#1d4ed8", 2.1),
        ("-788293812468688761", "-788293812468688761", "$z=0.28$, 9.8$\\sigma$ [Fe II]", "#b45309", 4.5),
        ("-621617372500022154", "-621617372500022154", "$z=0.42$, 11.6$\\sigma$ [Fe II]", "#c2410c", 7.0),
        ("-579546263503877545", "-579546263503877545", "$z=0.34$, 17.5$\\sigma$ [Fe II]", "#dc2626", 9.8),
        ("-577141623472307175", "PKS 0349-473", "$z=0.28$, 6.8$\\sigma$ [Fe II]", "#7f1d1d", 12.8),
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
        if sid == "Normal_SF_Control_Stack24":
            norm_fl = fl
        else:
            cw = ((rw >= 9150) & (rw <= 9420)) | ((rw >= 9680) & (rw <= 10220)) | ((rw >= 11120) & (rw <= 12420))
            p = np.polyfit(rw[cw], fl[cw], 1)
            net = fl - np.polyval(p, rw)
            pb_pk = np.max(net[(rw >= 12770) & (rw <= 12875)])
            norm_fl = np.clip(net / pb_pk, -0.5, 4.1)
        ax_c.plot(rw, norm_fl + y_off, color=col_s, lw=1.0, zorder=4)
        dy_lbl = 1.15 if sid == "-577141623472307175" else 0.50
        ax_c.text(
            11780, y_off + dy_lbl, f"{id_lbl}\n({info_lbl})",
            fontsize=6.15, color=col_s, fontweight="bold", ha="center", va="bottom",
            linespacing=1.05, zorder=6,
            bbox=dict(boxstyle="round,pad=0.10", facecolor="white", alpha=0.84, edgecolor="none"),
        )

    for lw_m, ltxt in line_marks:
        x_adj = -105 if lw_m == 12570.2 else (65 if lw_m == 12821.6 else (75 if lw_m == 9071.1 else 0))
        ax_c.text(lw_m + x_adj, 17.35, ltxt, fontsize=6.8, ha="center", va="bottom", color="#1e293b", fontweight="bold")

    ax_c.set_xlim(8950, 13120)
    ax_c.set_ylim(-0.7, 18.45)
    ax_c.set_xlabel(r"Rest-Frame Wavelength ($\mathrm{\AA}$)")
    ax_c.set_ylabel(r"Continuum-Subtracted Flux ($\mathrm{Pa}\beta = 1$, offset; clipped at 4.1)")
    ax_c.set_title("(c) Raw Euclid NISP 1D Spectra (Clean Dithered Pixels)", loc="left", fontweight="bold")
    ax_c.grid(True, axis="x", ls=":", lw=0.4, alpha=0.4)

    # ---------------- PANEL D: Multi-Wavelength Obscuration & X-ray / WISE Plane ----------------
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axhline(0.80, color="#475569", ls="--", lw=1.0, zorder=2)
    ax_d.text(2.50, 0.825, "Stern+2012 AGN cut ($W1-W2 = 0.80$)", fontsize=6.9, color="#334155", ha="right")

    sf_w = sf[sf["wise_w1w2"].notna()]
    ax_d.scatter(
        sf_w["raw_FeII_PaB"], sf_w["wise_w1w2"],
        s=26, c="#16a34a", alpha=0.7, label="SF controls", zorder=3,
    )
    qso_w = qso[qso["wise_w1w2"].notna()]
    ax_d.scatter(
        qso_w["raw_FeII_PaB"].clip(lower=-0.2), qso_w["wise_w1w2"],
        s=34, marker="^", c="#7c3aed", alpha=0.8, label="Type 1 QSOs", zorder=3,
    )

    x_det = df_27[df_27["xray_all"] != "none"]
    x_non_in = df_27[(df_27["xray_all"] == "none") & df_27["in_erass1_footprint"]]
    x_non_out = df_27[(df_27["xray_all"] == "none") & (~df_27["in_erass1_footprint"])]

    ax_d.scatter(
        x_non_in["raw_FeII_PaB"], x_non_in["wise_w1w2"],
        s=52, c="#d9480f", edgecolors="black", lw=0.6, zorder=5,
        label=f"Vetted, eRASS1-undetected ($N={len(x_non_in)}$)",
    )
    ax_d.scatter(
        x_non_out["raw_FeII_PaB"], x_non_out["wise_w1w2"],
        s=48, c="#fb923c", edgecolors="black", lw=0.6, zorder=4,
        label=f"Vetted, outside eRASS1 ($N={len(x_non_out)}$)",
    )
    ax_d.scatter(
        x_det["raw_FeII_PaB"], x_det["wise_w1w2"],
        s=85, marker="*", c="#1d4ed8", edgecolors="black", lw=0.6, zorder=6,
        label=f"Vetted, X-ray detected ($N={len(x_det)}$)",
    )
    rad_d = df_27[df_27["radio_all"] != "none"]
    ax_d.scatter(
        rad_d["raw_FeII_PaB"], rad_d["wise_w1w2"],
        s=120, facecolors="none", edgecolors="#111827", lw=1.2, zorder=6,
        label=f"Radio-detected ($N={len(rad_d)}$)",
    )

    ax_d.annotate(
        "-621617372500022154\n($W1-W2=0.54$, RACS)",
        xy=(1.83, 0.54), xytext=(-134, 8), textcoords="offset points",
        fontsize=6.4, color="#111827",
        arrowprops=dict(arrowstyle="-", lw=0.5, color="#475569"),
    )
    ax_d.axvline(0.60, color="#9a3412", ls=":", lw=0.85, alpha=0.8)
    ax_d.set_xlim(-0.25, 2.58)
    ax_d.set_ylim(-0.05, 1.82)
    ax_d.set_xlabel(r"Uncataloged $[\mathrm{Fe\,II}]\,\lambda 12570\ /\ \mathrm{Pa}\beta$")
    ax_d.set_ylabel(r"WISE $W1 - W2$ (Vega mag)")
    ax_d.set_title("(d) Mid-IR Torus Color vs. X-Ray & Radio Dichotomy", loc="left", fontweight="bold")
    ax_d.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cbd5e1", fontsize=6.8)
    ax_d.grid(True, ls=":", lw=0.5, alpha=0.45)

    fig.savefig(FIG_DIR / "rnaas_figure1.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "rnaas_figure1.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {FIG_DIR / 'rnaas_figure1.pdf'} and {FIG_DIR / 'rnaas_figure1.png'}")


if __name__ == "__main__":
    main()

r"""
05_build_rnaas_note.py
Builds the single 4-panel vector PDF + PNG figure (rnaas_figure1.pdf / rnaas_figure1.png),
audits strict Overleaf/AAS RNAAS word counts (Abstract <= 150, Total <= 1500, <= 1 float),
compiles paper/rnaas_note.tex -> paper/rnaas_note.pdf via Tectonic, and packages an Overleaf zip.
"""
import json
import re
import shutil
import subprocess
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

PROJ_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJ_DIR / "data"
PAPER_DIR = PROJ_DIR / "paper"
PAPER_DIR.mkdir(parents=True, exist_ok=True)
ART_DIR = None
import os
TECTONIC_EXE = Path(os.environ.get("TECTONIC_EXE", "tectonic"))


def load_montreal_da_06msun():
    rows = []
    with open(DATA_DIR / "Montreal_Table_DA.txt", "r", encoding="utf-8") as f:
        lines = f.readlines()
    hdr = lines[1].replace("log g", "log_g").split()
    fuv_idx, g3_idx, age_idx = hdr.index("FUV"), hdr.index("G3"), hdr.index("Age")
    for line in lines[2:]:
        p = line.split()
        if len(p) > age_idx and abs(float(p[1]) - 8.0) < 0.05:
            rows.append({"teff_wd": float(p[0]), "M_G_wd": float(p[g3_idx]), "M_FUV_wd": float(p[fuv_idx]), "age_myr": float(p[age_idx]) / 1e6})
    return pd.DataFrame(rows).sort_values("teff_wd")


def build_rnaas_figure():
    df = pd.read_csv(DATA_DIR / "vetted_wide_binaries_with_wd_fits.csv")
    with open(DATA_DIR / "redteam_summary_stats.json", "r", encoding="utf-8") as f:
        rstats = json.load(f)
    with open(DATA_DIR / "gpu_fisher_obliquity_posteriors.json", "r", encoding="utf-8") as f:
        gpu_post = json.load(f)
    da_grid = load_montreal_da_06msun()

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 8.8,
        "axes.titlesize": 9.8,
        "axes.labelsize": 9.2,
        "figure.facecolor": "white",
        "axes.facecolor": "#fafbfd",
        "axes.grid": True,
        "grid.alpha": 0.25,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig = plt.figure(figsize=(13.6, 10.2), dpi=240)
    gs = gridspec.GridSpec(2, 2, hspace=0.28, wspace=0.24, figure=fig)

    # Panel A: GALEX (FUV - G)_0 vs Host Teff
    axA = fig.add_subplot(gs[0, 0])
    fuv_det = df[df["FUV_G0"].notna()].copy()
    bg_norm = fuv_det[~fuv_det["is_fuv_wd"]]
    wd_all = fuv_det[fuv_det["is_fuv_wd"]]
    rng = np.random.default_rng(42)
    axA.scatter(bg_norm["rv_template_teff"] + rng.uniform(-50, 50, len(bg_norm)), bg_norm["FUV_G0"],
                s=8, c="#94a3b8", alpha=0.32, edgecolors="none", rasterized=True,
                label=f"Photospheric Wide Binaries (N={len(bg_norm)})")
    scA = axA.scatter(wd_all["rv_template_teff"] + rng.uniform(-50, 50, len(wd_all)), wd_all["FUV_G0"],
                      s=34, c=wd_all["Teff_wd_est"] / 1000.0, cmap="plasma", vmin=13, vmax=40,
                      edgecolors="black", linewidths=0.4, zorder=5,
                      label=f"FUV WD + MS Remnants (N={len(wd_all)})")
    cbA = plt.colorbar(scA, ax=axA, pad=0.02, fraction=0.045)
    cbA.set_label(r"WD $T_{\mathrm{eff}}$ (kK)", fontsize=8.2)

    t_vals = sorted(fuv_det["rv_template_teff"].unique())
    phot_curve = [float(fuv_det[fuv_det["rv_template_teff"] == t]["FUV_G0_phot"].iloc[0]) for t in t_vals]
    axA.plot(t_vals, phot_curve, color="#0f172a", lw=1.8, label="Empirical Photosphere (e ≥ 0.45)")
    axA.plot(t_vals, [y - 2.0 for y in phot_curve], color="#dc2626", lw=1.4, ls="--", label="WD Selection Cut (ΔFUV = -2.0 mag)")

    mg_approx = {5250: 5.3, 5500: 4.9, 5750: 4.5, 6000: 4.1, 6250: 3.7, 6500: 3.3, 6750: 2.9, 7000: 2.6, 7250: 2.3, 7500: 2.0}
    for age_target, ls_c, col_c in [(60.0, "-.", "#7c3aed"), (220.0, ":", "#2563eb")]:
        row_wd = da_grid.iloc[(da_grid["age_myr"] - age_target).abs().argmin()]
        comp_fuv_g = []
        for t in t_vals:
            mg_s = mg_approx.get(int(t), 3.5)
            mfuv_s = mg_s + fuv_det[fuv_det["rv_template_teff"] == t]["FUV_G0_phot"].iloc[0]
            mfuv_tot = -2.5 * np.log10(10**(-0.4 * mfuv_s) + 10**(-0.4 * row_wd["M_FUV_wd"]))
            comp_fuv_g.append(mfuv_tot - mg_s)
        axA.plot(t_vals, comp_fuv_g, ls=ls_c, lw=1.3, color=col_c,
                 label=f"MS + 0.6 M☉ DA ({int(row_wd['teff_wd']/1000)} kK, {int(row_wd['age_myr'])} Myr)")
    axA.invert_yaxis()
    axA.set_xlim(5100, 7680)
    axA.set_ylim(13.2, 0.5)
    axA.set_xlabel(r"Host $T_{\mathrm{eff}}$ (K)")
    axA.set_ylabel(r"Dereddened $(\mathrm{FUV} - G)_0$ (mag)")
    axA.set_title("A. GALEX Far-UV Identification of Hidden WD Companions (P > 250 d)")
    axA.legend(loc="lower left", fontsize=6.7, framealpha=0.93)

    # Panel B: Spin-Orbit Alignment Above Kraft Break
    axB = fig.add_subplot(gs[0, 1])
    wd_hot = df[df["is_fuv_wd"] & (df["rv_template_teff"] >= 6250.0)].copy()
    ctrl_hie = df[(~df["is_fuv_wd"]) & (df["rv_template_teff"] >= 6250.0) & (df["eccentricity"] >= 0.50)].copy()
    axB.scatter(wd_hot["sin_i"], wd_hot["vbroad"], s=36, c="#dc2626", alpha=0.72, edgecolors="#7f1d1d", linewidths=0.45,
                label=f"WD + F/A Hosts (N={len(wd_hot)}, ≥6250 K)")
    s_bins = [0.0, 0.62, 0.80, 0.92, 1.001]
    for sub_df, col_b, mk_b, lbl_b in [
        (wd_hot, "#991b1b", "s", f"WD + F/A Median (ρ = {rstats['rho_above_kraft']:+.2f}, p = {rstats['p_above_kraft']:.1e})"),
        (ctrl_hie, "#334155", "o", f"Non-WD e ≥ 0.50 Control (N={len(ctrl_hie)})"),
    ]:
        bx, by, be = [], [], []
        for lo, hi in zip(s_bins[:-1], s_bins[1:]):
            sb = sub_df[(sub_df["sin_i"] >= lo) & (sub_df["sin_i"] < hi)]["vbroad"].dropna()
            if len(sb) >= 8:
                bx.append(float(sub_df[(sub_df["sin_i"] >= lo) & (sub_df["sin_i"] < hi)]["sin_i"].median()))
                by.append(float(sb.median()))
                be.append(1.253 * float(sb.std()) / np.sqrt(len(sb)))
        axB.errorbar(bx, by, yerr=be, fmt=f"{mk_b}-", color=col_b, lw=2.0, markersize=6.2, capsize=3.5, zorder=7, label=lbl_b)
    axB.text(0.98, 0.05,
             f"Partial Spearman (ctrl Teff, M_G0, plx, E(B-V)):\n"
             f"r = {rstats['partial_r_above_kraft']:+.3f},  p = {rstats['partial_p_above_kraft']:.2e} (7.0σ)",
             transform=axB.transAxes, ha="right", va="bottom", fontsize=7.3, fontweight="bold", color="#7f1d1d",
             bbox=dict(boxstyle="round,pad=0.26", facecolor="white", edgecolor="#fca5a5", alpha=0.94))
    axB.set_xlim(0.15, 1.03)
    axB.set_ylim(4.0, 140.0)
    axB.set_yscale("log")
    axB.set_xlabel(r"Astrometric Orbital $\sin i_{\mathrm{orb}}$ ($0 = \mathrm{Face\text{-}On},\; 1 = \mathrm{Edge\text{-}On}$)")
    axB.set_ylabel(r"Rotational Broadening $v_{\mathrm{broad}}$ ($\mathrm{km\,s^{-1}}$)")
    axB.set_title("B. Accretion-Torqued 3D Spin–Orbit Alignment at 1–4 AU")
    axB.legend(loc="upper left", fontsize=7.0, framealpha=0.93)

    # Panel C: Kraft-Break Spin-Orbit Dichotomy
    axC = fig.add_subplot(gs[1, 0])
    wd_only = df[df["is_fuv_wd"]].copy()
    t_groups = [
        ("5000–5750 K\n(G/K Conv.)", (5000, 5760)),
        ("5800–6100 K\n(Early-G)", (5770, 6150)),
        ("6250 K\n(Kraft Edge)", (6200, 6300)),
        ("6500 K\n(Mid-F Rad.)", (6450, 6550)),
        ("6750–7500 K\n(Early-F/A)", (6700, 7600)),
    ]
    x_pos = np.arange(len(t_groups))
    med_edge, err_edge, med_face, err_face, labels_c = [], [], [], [], []
    for g_lbl, (tlo, thi) in t_groups:
        sg = wd_only[(wd_only["rv_template_teff"] >= tlo) & (wd_only["rv_template_teff"] <= thi)]
        fe = sg[sg["sin_i"] < 0.72]["vbroad"].dropna()
        ed = sg[sg["sin_i"] > 0.88]["vbroad"].dropna()
        labels_c.append(f"{g_lbl}\n(N={len(sg)})")
        med_face.append(float(fe.median()) if len(fe) else np.nan)
        err_face.append(1.253 * float(fe.std()) / np.sqrt(max(len(fe), 1)) if len(fe) > 2 else 2.0)
        med_edge.append(float(ed.median()) if len(ed) else np.nan)
        err_edge.append(1.253 * float(ed.std()) / np.sqrt(max(len(ed), 1)) if len(ed) > 2 else 3.0)
    w_bar = 0.34
    axC.bar(x_pos - w_bar / 2, med_face, width=w_bar, yerr=err_face, capsize=3, color="#60a5fa", edgecolor="#1e3a8a", label=r"Face-On ($\sin i_{\mathrm{orb}} < 0.72$)")
    axC.bar(x_pos + w_bar / 2, med_edge, width=w_bar, yerr=err_edge, capsize=3, color="#ef4444", edgecolor="#7f1d1d", label=r"Edge-On ($\sin i_{\mathrm{orb}} > 0.88$)")
    axC.axvline(1.5, color="#0f172a", ls="--", lw=1.6)
    axC.text(1.56, max(med_edge) * 0.88, "Kraft Break (~6250 K)\nRadiative Envelopes Retain\nAccretion Spin & Alignment →",
             fontsize=7.5, fontweight="bold", color="#0f172a",
             bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor="#94a3b8", alpha=0.93))
    axC.set_xticks(x_pos)
    axC.set_xticklabels(labels_c, fontsize=7.5)
    axC.set_ylabel(r"Median $v_{\mathrm{broad}}$ ($\mathrm{km\,s^{-1}}$)")
    axC.set_title("C. Gyrochronological Kraft-Break Dichotomy in WD + MS Remnants")
    axC.legend(loc="upper left", fontsize=7.2, framealpha=0.93)

    # Panel D: GPU Fisher 3D Obliquity Inference + Chromospheric Control Inset
    axD = fig.add_subplot(gs[1, 1])
    colors_p = ["#dc2626", "#2563eb", "#059669", "#475569"]
    styles_p = ["-", "--", "-.", ":"]
    short_names = [
        "1. WD + F/A ≥6250 K",
        "2. WD + G/K <6150 K",
        "3. WD-Free F + M-Dwarf e<0.2",
        "4. High-e ≥0.55 Control",
    ]
    for idx_p, pdict in enumerate(gpu_post):
        psi_g = np.array(pdict["psi_grid_deg"])
        dll = np.array(pdict["dlogL_vs_iso"]) - np.max(pdict["dlogL_vs_iso"])
        ord_i = np.argsort(psi_g)
        lbl_p = f"{short_names[idx_p]} (⟨ψ⟩={pdict['psi_p50_deg']:.0f}°, v_eq={pdict['veq_med_kms']:.0f} km/s)"
        axD.plot(psi_g[ord_i], dll[ord_i], lw=2.0, ls=styles_p[idx_p], color=colors_p[idx_p], label=lbl_p)
    axD.axhline(-2.0, color="#94a3b8", ls=":", lw=1.0)
    axD.set_xlim(4.0, 90.0)
    axD.set_ylim(-18.5, 1.5)
    axD.set_xlabel(r"Mean 3D Spin–Orbit Obliquity $\langle\psi\rangle$ (deg)")
    axD.set_ylabel(r"Profile Log-Likelihood $\Delta\ln\mathcal{L}$")
    axD.set_title("D. 3D Fisher-Obliquity Posteriors & Chromospheric Falsification")
    axD.legend(loc="lower left", fontsize=6.7, framealpha=0.94)

    # Clean inset inside empty right-middle triangle of Panel D (above red curve at psi>63 and below green curve)
    axD_in = axD.inset_axes([0.70, 0.30, 0.27, 0.25])
    has_nuv = df["nuvmag"].notna() & (df["nuvmag"] > 5.0)
    gx_fast = df[has_nuv & (df["rv_template_teff"].isin([6250.0, 6500.0])) & (df["vbroad"] > 30.0)]
    f_lo = 100.0 * gx_fast[gx_fast["eccentricity"] < 0.20]["is_fuv_wd"].mean()
    f_hi = 100.0 * gx_fast[gx_fast["eccentricity"] >= 0.40]["is_fuv_wd"].mean()
    axD_in.bar([0, 1], [f_lo, f_hi], color=["#dc2626", "#64748b"], edgecolor="black", width=0.48)
    axD_in.set_xticks([0, 1])
    axD_in.set_xticklabels(["e<0.2", "e≥0.4"], fontsize=6.4)
    axD_in.set_ylabel("Hot-WD %", fontsize=6.5)
    axD_in.set_title(f"vbroad>30 Ctrl\nOR={rstats['chromospheric_ctrl_or']:.1f} (p={rstats['chromospheric_ctrl_p']:.0e})", fontsize=6.3, fontweight="bold", pad=2.5)
    axD_in.tick_params(labelsize=6.2)
    axD_in.set_ylim(0, max(f_lo * 1.28, 5.0))

    pdf_path = PAPER_DIR / "rnaas_figure1.pdf"
    png_path = PAPER_DIR / "rnaas_figure1.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, bbox_inches="tight")
    plt.close(fig)
    if ART_DIR:
        shutil.copy2(png_path, ART_DIR / "rnaas_wd_spin_orbit_figure1.png")
    print(f"Saved {pdf_path} ({pdf_path.stat().st_size/1024:.1f} KB) and {png_path}")


RNAAS_TEX = r"""\documentclass[rnaas]{aastex631}

\begin{document}

\title{Accretion-Torqued 3D Spin--Orbit Alignment and a Kraft-Break Dichotomy in Wide \textit{Gaia} DR4 + \textit{GALEX} White-Dwarf Binaries}

\correspondingauthor{BroadbandBug}

\author{BroadbandBug}
\affiliation{Independent Researcher}

\begin{abstract}
Circular ($e < 0.15$) F-type astrometric binaries at $P_{\mathrm{orb}} = 50\text{--}1000\,\mathrm{d}$ exhibit strong spin--orbit alignment previously attributed solely to primordial protoplanetary disks. Cross-matching 56,390 tide-free ($P_{\mathrm{orb}} > 250\,\mathrm{d}$) \textit{Gaia} Data Release 4 (DR4) main-sequence binaries against \textit{GALEX} All-Sky Imaging Survey ultraviolet photometry yields 337 unblended white-dwarf + main-sequence (WD+MS) post-mass-transfer remnants ($\Delta\mathrm{FUV} \le -2.0\,\mathrm{mag}$). Above the Kraft break ($T_{\mathrm{eff}} \ge 6250\,\mathrm{K}$, $N = 281$), mass-gaining F/A stars display rapid spin ($v_{\mathrm{eq}} = 54.1\,\mathrm{km\,s^{-1}}$) and $7.0\sigma$ 3D spin--orbit alignment: partial Spearman $r(\sin i_{\mathrm{orb}}, v_{\mathrm{broad}}) = +0.399$ ($p = 3.53 \times 10^{-12}$) and Fisher mean obliquity $\langle\psi\rangle = 17.2^\circ{}^{+6.7^\circ}_{-5.4^\circ}$ ($\Delta\ln\mathcal{L} = +18.98$ over isotropy). Below $6150\,\mathrm{K}$ ($N = 56$), magnetic braking erases the signal ($\rho = +0.049$, $p = 0.72$). White-dwarf cooling lifetimes imply $\sim 30\text{--}50\%$ of circular wide F binaries are post-mass-transfer remnants alongside a $4.4\times$ slower-rotating primordial M-dwarf channel.
\end{abstract}

\keywords{Astrometric binaries (79) --- White dwarf stars (1799) --- Stellar rotation (1629) --- Symbiotic binary stars (1674) --- Ultraviolet photometry (1740)}

\section{Introduction}
Using \textit{Gaia} DR3 astrometric inclinations and rotational line broadening ($v_{\mathrm{broad}}$), \citet{Marcussen2024} showed that circular ($e < 0.15$) F-type binaries ($P_{\mathrm{orb}} = 50\text{--}1000\,\mathrm{d}$) have tight 3D spin--orbit alignment whereas eccentric ($e > 0.7$) binaries are misaligned, attributing the circular aligned branch entirely to primordial protoplanetary-disk formation without screening for white-dwarf (WD) companions. Independently, \citet{Jeffries1996} predicted that slow asymptotic-giant-branch (AGB) winds spin up wide companions via orbital-plane accretion, while \citet{Shahaf2024} and \citet{Rekhi2026} mapped $\sim 1\,\mathrm{AU}$ post-mass-transfer WD+MS orbits in \textit{Gaia} DR3 and showed that most $P_{\mathrm{orb}} \sim 250\text{--}1500\,\mathrm{d}$ remnants experience pre-third-dredge-up mass transfer without barium enrichment, without measuring 3D spin--orbit obliquities ($\psi$) or testing spin memory across the \citet{Kraft1967} break ($T_{\mathrm{eff}} \approx 6250\,\mathrm{K}$). Because an F dwarf outshines a cooling $0.60\,M_\odot$ WD by $>10^3$ at $850\,\mathrm{nm}$, optical surveys treat these systems as ordinary single-lined stars, whereas in the \textit{GALEX} Far-UV ($1538\,\text{\AA}$) hot WDs outshine F/G photospheres by $6\text{--}300\times$. Here we combine \textit{Gaia} DR4 \citep{Arenou2026} and \textit{GALEX} \citep{Bianchi2017} to test wind-accretion spin--orbit alignment and decompose wide-binary obliquities.

\section{Sample Selection and Controls}
From \texttt{gaiadr4.nss\_two\_body\_orbit}, we selected 56,390 unique \texttt{Orbital} and \texttt{AstroSpectroSB1} binaries with $P_{\mathrm{orb}} > 250\,\mathrm{d}$ ($a \approx 1\text{--}4\,\mathrm{AU}$, beyond main-sequence tidal synchronization) and $5000 \le T_{\mathrm{eff}} \le 9500\,\mathrm{K}$, joining \texttt{all\_source\_astrometry}, \texttt{all\_source\_photometry}, and $5''$ \texttt{external.galex\_ais} matches (26,055 UV detections). Enforcing $\varpi/\sigma_\varpi \ge 15$, $\varpi > 1\,\mathrm{mas}$, $\sigma_i < 10^\circ$, $T_{\mathrm{eff}} \le 7750\,\mathrm{K}$, $\texttt{ipd\_frac\_multi\_peak} = 0$, and $\texttt{ipd\_gof\_harmonic\_amplitude} < 0.25$ yields 36,148 unblended wide binaries. Applying scale-height-weighted reddening $E(B-V)_{\mathrm{eff}} = \min[E(B-V)(1 - e^{-|z|/150\,\mathrm{pc}}), 0.25]$, we calibrated the single-star photospheric $(\mathrm{FUV} - G)_0$ locus at each template $T_{\mathrm{eff}}$ from $e \ge 0.45$ binaries, subtracted host FUV flux, and interpolated inferred WD absolute magnitudes $M_{\mathrm{FUV,WD}}$ onto pure-H $\log g = 8.0$ ($0.60\,M_\odot$) cooling tracks \citep{Bedard2020}. Requiring $\Delta\mathrm{FUV} \le -2.0\,\mathrm{mag}$ ($\ge 6.3\times$ FUV flux), $M_{\mathrm{FUV,WD}} \le 12.5\,\mathrm{mag}$ ($T_{\mathrm{eff,WD}} \gtrsim 11{,}800\,\mathrm{K}$), and main-sequence $M_{G,0} > 1.2$ isolates 337 confirmed WD+MS binaries (Figure~\ref{fig:main}A).

Among rapid rotators ($v_{\mathrm{broad}} > 30\,\mathrm{km\,s^{-1}}$, $6250\text{--}6500\,\mathrm{K}$) with \textit{GALEX} coverage, $23.3\%$ ($75/322$) of $e < 0.20$ orbits show hot-WD FUV excess versus $6.6\%$ ($10/152$) at $e \ge 0.40$ (Fisher odds ratio $4.31$, $p = 3.05 \times 10^{-6}$; Figure~\ref{fig:main}D inset), falsifying rotation-driven chromospheric FUV emission. In \texttt{gaiadr4.ap\_chem}, $92\%$ of WD+F/A hosts lack GSP-Spec heavy-element fits due to rotational line smearing, and the 27 narrower-lined hosts have normal median $[\mathrm{Ce/Fe}] = -0.10$ versus $0.00$ in controls, confirming optical chemical stealth \citep{Escorza2019, Rekhi2026}.

\begin{figure}[ht!]
\plotone{rnaas_figure1.pdf}
\caption{Accretion-torqued 3D spin--orbit alignment and Kraft-break dichotomy in \textit{Gaia} DR4 $\times$ \textit{GALEX} wide binaries ($P_{\mathrm{orb}} > 250\,\mathrm{d}$). (A) Dereddened $(\mathrm{FUV} - G)_0$ versus host $T_{\mathrm{eff}}$ separating 337 WD+MS remnants from 8,071 photospheric wide binaries alongside composite $0.6\,M_\odot$ DA cooling tracks \citep{Bedard2020}. (B) $v_{\mathrm{broad}}$ versus $\sin i_{\mathrm{orb}}$ for 281 above-Kraft-break ($\ge 6250\,\mathrm{K}$) WD+F/A binaries versus 5,589 $e \ge 0.50$ non-WD controls. (C) Face-on versus edge-on median $v_{\mathrm{broad}}$ across the $6250\,\mathrm{K}$ Kraft break. (D) Hierarchical 3D Fisher-obliquity profile log-likelihoods $\Delta\ln\mathcal{L}(\langle\psi\rangle)$ across four wide-binary classes, with matched rapid-rotator chromospheric control inset.}
\label{fig:main}
\end{figure}

\section{Results: 3D Alignment, Kraft Break, and Two-Channel Decomposition}
Above the Kraft break ($T_{\mathrm{eff}} \ge 6250\,\mathrm{K}$, $N = 281$, median $e = 0.127$, median $\tau_{\mathrm{cool}} = 49\,\mathrm{Myr}$), where zero SB2 optical line blending is possible ($\Delta G \approx 7.5\,\mathrm{mag}$), $v_{\mathrm{broad}}$ increases from median $27.8\,\mathrm{km\,s^{-1}}$ in face-on orbits ($\sin i_{\mathrm{orb}} < 0.65$, $N = 77$) to $45.9\,\mathrm{km\,s^{-1}}$ edge-on ($\sin i_{\mathrm{orb}} > 0.90$, $N = 121$; Figure~\ref{fig:main}B). Raw Spearman correlation yields $\rho = +0.325$ ($p = 2.35 \times 10^{-8}$), strengthening to partial $r = +0.399$ ($p = 3.53 \times 10^{-12}$, $7.0\sigma$) when regressing out $(T_{\mathrm{eff}}, M_{G,0}, \varpi, E(B-V)_{\mathrm{eff}})$. Alignment holds independently in astrometric \texttt{Orbital} ($N = 249$, $\rho = +0.313$, $p = 4.77 \times 10^{-7}$), \texttt{AstroSpectroSB1} ($N = 32$, $\rho = +0.561$, $p = 8.41 \times 10^{-4}$), ultra-strict $\texttt{ipd\_gof\_harmonic\_amplitude} < 0.08$ ($N = 125$, $\rho = +0.391$, $p = 6.60 \times 10^{-6}$), and blue-UV $(\mathrm{FUV} - \mathrm{NUV})_0 < 1.5$ ($N = 56$, $\rho = +0.516$, $p = 4.72 \times 10^{-5}$) subsets. Archetypes span edge-on rapid rotators \texttt{795825043013152000} ($P_{\mathrm{orb}} = 931.3\,\mathrm{d}$, $\sin i_{\mathrm{orb}} = 0.999$, $v_{\mathrm{broad}} = 86.2\,\mathrm{km\,s^{-1}}$, $36{,}500\,\mathrm{K}$ WD) and unstudied circular \texttt{4647703137431604224} ($P_{\mathrm{orb}} = 679.0\,\mathrm{d}$, $e = 0.000$, $\sin i_{\mathrm{orb}} = 0.984$, $v_{\mathrm{broad}} = 59.0\,\mathrm{km\,s^{-1}}$) to pole-on \texttt{5416311930468913536} ($\sin i_{\mathrm{orb}} = 0.291$, $v_{\mathrm{broad}} = 7.6\,\mathrm{km\,s^{-1}}$).

Below $6150\,\mathrm{K}$ ($N = 56$; Figure~\ref{fig:main}C), confirmed WD+G/K binaries show no spin--orbit trend ($\rho = +0.049$, $p = 0.720$; face-on $18.4$ vs.\ edge-on $21.8\,\mathrm{km\,s^{-1}}$; strict $(\mathrm{FUV}-\mathrm{NUV})_0 < 1.0$ subset $\rho = -0.018$, $p = 0.95$), exemplified by edge-on circular K0V+WD \texttt{1783542176766457472} ($P_{\mathrm{orb}} = 1273.5\,\mathrm{d}$, $e = 0.009$, $\sin i_{\mathrm{orb}} = 0.997$, $v_{\mathrm{broad}} = 7.5\,\mathrm{km\,s^{-1}}$, $\tau_{\mathrm{cool}} \approx 233\,\mathrm{Myr}$): convective magnetic braking erases wind-accreted spin within $\sim 200\,\mathrm{Myr}$, whereas radiative F/A envelopes retain spin and obliquity permanently.

Hierarchical Monte Carlo forward modeling ($16{,}384$ draws per star) of $p(\psi \mid \kappa) \propto \kappa \sin\psi \, e^{\kappa\cos\psi}$ convolved with log-normal $v_{\mathrm{eq}}$ and $\sigma_i$ (Figure~\ref{fig:main}D) yields $\langle\psi\rangle = 17.2^\circ{}^{+6.7^\circ}_{-5.4^\circ}$ ($95\%$ $<28.8^\circ$, $\Delta\ln\mathcal{L} = +18.98$, median $v_{\mathrm{eq}} = 54.1\,\mathrm{km\,s^{-1}}$) for WD+F/A remnants, versus unconstrained $\Delta\ln\mathcal{L} = +0.30$ below $6150\,\mathrm{K}$ and exact isotropy ($\kappa_{\mathrm{MLE}} = 0$, $\Delta\ln\mathcal{L} = 0.00$) for $e \ge 0.55$ controls ($N = 1{,}500$). At $6250\,\mathrm{K}$, $6.19\%$ ($61/986$) of $e < 0.15$ binaries host FUV-hot WDs ($\tau_{\mathrm{FUV}} \approx 259\,\mathrm{Myr}$) versus $0.66\%$ ($8/1220$) at $e \ge 0.45$, implying $\sim 30\text{--}50\%$ of circular wide F binaries ($>75\%$ at $v_{\mathrm{broad}} > 30\,\mathrm{km\,s^{-1}}$, where $29.7\%$ are currently FUV-hot) are post-mass-transfer WD remnants. Selecting WD-free \texttt{AstroSpectroSB1} binaries below the \citet{Tauris1999} core-mass floor ($0.10 \le M_2 \le 0.42\,M_\odot$) isolates genuine primordial alignment at $e < 0.20$ ($N = 298$, $\rho = +0.214$, $p = 2.0 \times 10^{-4}$, $\langle\psi\rangle = 22.1^\circ{}^{+11.3^\circ}_{-10.2^\circ}$, $\Delta\ln\mathcal{L} = +5.88$) spinning $4.4\times$ slower ($v_{\mathrm{eq}} = 12.2\,\mathrm{km\,s^{-1}}$) than the WD-accretion channel.

\section{Data Availability}
The catalog of 337 WD+MS wide binaries, obliquity posteriors, and reproduction code are available at \url{https://github.com/BroadbandBug/astronomy}. This work uses data from ESA's \textit{Gaia} mission, NASA's \textit{GALEX} survey, and SIMBAD.

\begin{thebibliography}{}
\bibitem[Arenou et al.(2026)]{Arenou2026} Arenou, F., Panuzzo, P., Leclerc, N., et al.\ 2026, \aap, submitted, arXiv:2612.04623
\bibitem[B{\'e}dard et al.(2020)]{Bedard2020} B{\'e}dard, A., Bergeron, P., Brassard, P., \& Fontaine, G.\ 2020, \apj, 901, 93
\bibitem[Bianchi et al.(2017)]{Bianchi2017} Bianchi, L., Shiao, B., \& Thilker, D.\ 2017, \apjs, 230, 24
\bibitem[Escorza et al.(2019)]{Escorza2019} Escorza, A., Karinkuzhi, D., Jorissen, A., et al.\ 2019, \aap, 626, A128
\bibitem[Jeffries \& Stevens(1996)]{Jeffries1996} Jeffries, R.~D., \& Stevens, I.~R.\ 1996, \mnras, 279, 180
\bibitem[Kraft(1967)]{Kraft1967} Kraft, R.~P.\ 1967, \apj, 150, 551
\bibitem[Marcussen et al.(2024)]{Marcussen2024} Marcussen, M.~L., Albrecht, S.~H., Winn, J.~N., et al.\ 2024, \apj, 975, 149
\bibitem[Rekhi et al.(2026)]{Rekhi2026} Rekhi, P., Ben-Ami, S., Hallakoun, N., \& Shahaf, S.\ 2026, \apjl, 996, L37
\bibitem[Shahaf et al.(2024)]{Shahaf2024} Shahaf, S., Hallakoun, N., Mazeh, T., et al.\ 2024, \mnras, 529, 3729
\bibitem[Tauris \& Savonje(1999)]{Tauris1999} Tauris, T.~M., \& Savonje, G.~J.\ 1999, \aap, 350, 928
\end{thebibliography}

\end{document}
"""


def strip_latex_to_rendered(tex: str) -> str:
    tex = re.sub(r"%.*", "", tex)
    def repl_cite(m):
        keys = [k.strip() for k in m.group(2).split(",")]
        return " ".join(["Author et al. 2026" for _ in keys])
    tex = re.sub(r"\\cite(?:t|p|alt|alp)?(\[[^\]]*\])*\{([^}]*)\}", repl_cite, tex)
    tex = re.sub(r"\\bibitem\[[^\]]*\]\{[^}]*\}", "", tex)
    for mac, jname in [(r"\\mnras", "MNRAS"), (r"\\apjs", "ApJS"), (r"\\apjl", "ApJL"), (r"\\apj", "ApJ"), (r"\\aap", "A&A"), (r"\\aj", "AJ")]:
        tex = re.sub(mac + r"\b", jname, tex)
    tex = re.sub(r"\\documentclass(\[[^\]]*\])?\{[^}]*\}", "", tex)
    tex = re.sub(r"\\(correspondingauthor|email)\{[^}]*\}", " ", tex)
    tex = re.sub(r"\\(begin|end)\{(document|abstract|figure\*?|thebibliography)\}(\{[^}]*\})?(\[[^\]]*\])?", " ", tex)
    tex = re.sub(r"\\(plotone|label)\{[^}]*\}", " ", tex)
    tex = re.sub(r"\\ref\{[^}]*\}", "1", tex)
    tex = re.sub(r"\\dataset\[([^\]]*)\]\{[^}]*\}", r"\1", tex)
    tex = re.sub(r"\\url\{([^}]*)\}", r"\1", tex)
    for _ in range(6):
        tex = re.sub(r"\\(title|author|affiliation|section|subsection|caption|textbf|textit|texttt|mathrm|keywords|facilities|software)\{([^{}]*)\}", r" \2 ", tex)
    tex = tex.replace("$", " ").replace(r"\,", " ").replace("~", " ").replace("---", " — ").replace("--", "–")
    tex = re.sub(r"\\[a-zA-Z]+", " ", tex)
    tex = re.sub(r"[{}^_]", " ", tex)
    return tex


def count_words_standard(s: str) -> int:
    return len([w for w in re.split(r"\s+", s.strip()) if any(c.isalnum() for c in w)])


def count_words_texcount_strict(s: str) -> int:
    s2 = re.sub(r"[-–—/+×=<>]", " ", s)
    return len([w for w in re.split(r"\s+", s2.strip()) if any(c.isalnum() for c in w)])


def audit_and_compile():
    tex_path = PAPER_DIR / "rnaas_note.tex"
    tex_path.write_text(RNAAS_TEX.lstrip(), encoding="utf-8", newline="\n")
    raw = tex_path.read_text(encoding="utf-8")

    assert raw.count("{") == raw.count("}"), "Brace mismatch!"
    assert "linenumbers" not in raw, "No linenumbers in RNAAS!"
    n_figs = len(re.findall(r"\\begin\{figure\*?\}", raw))
    n_tabs = len(re.findall(r"\\begin\{(?:deluxetable|table)\*?\}", raw))
    assert n_figs + n_tabs <= 1, f"Too many floats: {n_figs + n_tabs}"

    m_abs = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", raw, flags=re.S)
    abs_std = count_words_standard(strip_latex_to_rendered(m_abs.group(1)))
    abs_tc = count_words_texcount_strict(strip_latex_to_rendered(m_abs.group(1)))
    tot_std = count_words_standard(strip_latex_to_rendered(raw))
    tot_tc = count_words_texcount_strict(strip_latex_to_rendered(raw))

    print(f"Abstract words: {abs_std} standard / {abs_tc} strict-texcount (Limit <= 150)")
    print(f"TOTAL words:    {tot_std} standard / {tot_tc} strict-texcount (Limit <= 1500)")
    assert abs_tc <= 150, f"Abstract strict word count {abs_tc} > 150!"
    assert tot_tc <= 1500, f"Total strict word count {tot_tc} > 1500!"

    proc = subprocess.run([str(TECTONIC_EXE), "rnaas_note.tex", "--keep-logs"], cwd=PAPER_DIR, capture_output=True, text=True)
    print(proc.stdout)
    if proc.returncode != 0:
        print("STDERR:\n", proc.stderr)
        raise SystemExit(proc.returncode)

    pdf_out = PAPER_DIR / "rnaas_note.pdf"
    if ART_DIR:
        shutil.copy2(pdf_out, ART_DIR / "rnaas_wd_spin_orbit_note.pdf")
    zip_path = PAPER_DIR / "rnaas_overleaf_submission.zip"
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.write(PAPER_DIR / "rnaas_note.tex", arcname="rnaas_note.tex")
        zf.write(PAPER_DIR / "rnaas_figure1.pdf", arcname="rnaas_figure1.pdf")
        zf.write(PAPER_DIR / "rnaas_figure1.png", arcname="rnaas_figure1.png")
    print(f"Compiled {pdf_out} ({pdf_out.stat().st_size/1024:.1f} KB) and Overleaf zip ({zip_path.stat().st_size/1024:.1f} KB)!")


if __name__ == "__main__":
    build_rnaas_figure()
    audit_and_compile()

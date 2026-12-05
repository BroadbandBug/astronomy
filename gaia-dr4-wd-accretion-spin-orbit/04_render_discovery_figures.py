"""
04_render_discovery_figures.py
Renders the single RNAAS figure (paper/rnaas_figure1.pdf/png) for the remediated analysis.
  (A) (FUV-G)_0 vs (BP-RP)_0 with the continuous photospheric locus and the selected samples.
  (B) Spearman rho(sin i_orb, vbroad) with bootstrap 95% CIs for each sample definition.
  (C) vbroad vs sin i_orb: pure WD+MS (hot hosts) vs matched non-WD controls.
  (D) Marginal log-evidence relative to isotropy vs mean obliquity <psi>.
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJ = Path(__file__).resolve().parent
DATA = PROJ / "data"
PAPER = PROJ / "paper"
BLUE, ORANGE, AQUA, YELLOW, GRAY, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#9a9993", "#0b0b0b", "#52514e"


def main():
    df = pd.read_csv(DATA / "vetted_wide_binaries_with_wd_fits.csv")
    st = json.load(open(DATA / "redteam_summary_stats.json", encoding="utf-8"))
    post = json.load(open(DATA / "gpu_fisher_obliquity_posteriors.json", encoding="utf-8"))
    plt.rcParams.update({"font.size": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                         "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": "#e6e5e0", "grid.linewidth": 0.6})
    fig, ax = plt.subplots(2, 2, figsize=(9.0, 7.2))
    hot = df["teff_phot"] >= 6250

    # (A)
    a = ax[0, 0]
    ph = df[df["FUV_G0"].notna()]
    a.scatter(ph["bprp0"], ph["FUV_G0"], s=2, c=GRAY, alpha=0.35, lw=0, label="GALEX-FUV-detected binaries", rasterized=True)
    xs = np.linspace(0.2, 1.0, 100)
    a.plot(xs, np.polyval(st["fuv_locus"]["coef_cubic_bprp0"], xs), c=INK, lw=1.5, label="photospheric locus (e ≥ 0.45 fit)")
    a.plot(xs, np.polyval(st["fuv_locus"]["coef_cubic_bprp0"], xs) - 2, c=INK, lw=1, ls="--", label="ΔFUV = −2 mag")
    oog = df[(df["out_of_grid"] == True) & (df["delta_FUV"] <= -2.0) & (df["M_G0"] > 1.2)]  # noqa: E712
    wd = df[df["is_fuv_wd"] & ~df["is_pure_wd"]]
    pure = df[df["is_pure_wd"]]
    a.scatter(oog["bprp0"], oog["FUV_G0"], s=9, c=YELLOW, lw=0, label=f"brighter than hottest DA model ({len(oog)})")
    a.scatter(wd["bprp0"], wd["FUV_G0"], s=9, c=ORANGE, lw=0, label=f"WD-like, fails purity cuts ({len(wd)})")
    a.scatter(pure["bprp0"], pure["FUV_G0"], s=12, c=BLUE, lw=0.4, edgecolor="white", label=f"pure WD+MS candidates ({len(pure)})")
    a.set(xlim=(0.15, 1.15), ylim=(0, 16), xlabel="(BP − RP)$_0$", ylabel="(FUV − G)$_0$", title="(A) FUV-excess selection")
    a.legend(fontsize=6.3, loc="upper left", frameon=False)

    # (B)
    b = ax[0, 1]
    rows = [("draft_like_hot", "WD-like, hot (draft-like)"), ("hot_dyn", "+ WD mass band"), ("hot_dyn_single", "+ single-star luminosity"),
            ("pure_hot", "pure WD+MS, hot"), ("pure_cool", "pure WD+MS, cool"), ("pure_hot_matched_control", "matched non-WD control"),
            ("all_hot_low_e_nonwd", "all non-WD hot, e < 0.15")]
    for k, (key, lab) in enumerate(rows):
        r = st["tests"][key]
        col = BLUE if key.startswith("pure") else (GRAY if "non" in lab else ORANGE)
        b.errorbar(r["rho"], k, xerr=[[r["rho"] - r["rho_ci95"][0]], [r["rho_ci95"][1] - r["rho"]]], fmt="o", ms=5, c=col, capsize=2, lw=1.2)
        b.text(0.62, k, f"N={r['n']}", va="center", fontsize=7, color=MUTED)
    b.axvline(0, c=MUTED, lw=0.8)
    b.set_yticks(range(len(rows)), [lab for _, lab in rows])
    b.invert_yaxis()
    b.set(xlim=(-0.45, 0.75), xlabel="Spearman ρ(sin i$_{orb}$, v$_{broad}$)  [95% bootstrap CI]", title="(B) Correlation by sample")

    # (C)
    c = ax[1, 0]
    pool_ids = set()
    dyn = (df["m2_lower"] > 0.42) & (df["m2_lower"] <= 1.2) & (df["m2_upper"] <= 1.4)
    ctrl = df[hot & (df["delta_FUV"] > -0.5) & dyn & (df["dM_G0"] > -0.6)]
    c.scatter(ctrl["sin_i"], ctrl["vbroad"], s=4, c=GRAY, alpha=0.4, lw=0, label="non-WD hot binaries, same cuts", rasterized=True)
    ph_ = df[df["is_pure_wd"] & hot]
    c.scatter(ph_["sin_i"], ph_["vbroad"], s=14, c=BLUE, lw=0.4, edgecolor="white", label=f"pure WD+MS, hot (N={len(ph_)})")
    c.set(yscale="log", ylim=(3, 300), xlabel="sin i$_{orb}$", ylabel="v$_{broad}$ (km s$^{-1}$)", title="(C) No inclination trend in the pure sample")
    c.legend(fontsize=6.5, frameon=False, loc="lower left")

    # (D)
    d = ax[1, 1]
    cols = [BLUE, AQUA, ORANGE, GRAY, INK, YELLOW]
    for p, col in zip(post, cols):
        psi, dz = np.array(p["mean_psi_deg"]), np.array(p["dlogZ_vs_iso"])
        o = np.argsort(psi)
        short = {0: "pure WD+MS, hot", 1: "pure WD+MS, cool", 2: "WD-like, hot (draft-like)", 3: "non-WD hot, same cuts, e<0.15",
                 4: "all non-WD hot, e<0.15", 5: "all non-WD hot, e≥0.55"}[post.index(p)]
        d.plot(psi[o], dz[o], c=col, lw=1.5, label=f"{short} (N={p['n']})")
    d.axhline(0, c=MUTED, lw=0.8)
    d.set(xscale="log", xlabel="mean 3D obliquity ⟨ψ⟩ (deg)", ylabel="Δ ln Z vs. isotropy", ylim=(-40, 32), title="(D) Marginalised obliquity evidence")
    d.legend(fontsize=6.3, frameon=False, loc="lower right")
    fig.tight_layout()
    PAPER.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(PAPER / f"rnaas_figure1.{ext}", dpi=200, bbox_inches="tight")
    print("Saved paper/rnaas_figure1.pdf/png")


if __name__ == "__main__":
    main()

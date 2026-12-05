"""Step 5: single 4-panel RNAAS figure (100% offline from catalogs/ and data_epochs/).
  (A) Period vs M2 (16-84% bars) for Tier-1 and Tier-2 candidates, with DPAC's 26 DR4 black holes
      and blind recoveries of El-Badry et al. (2024) neutron-star binaries.
  (B) Dereddened Gaia color-magnitude diagram separating Tier-1 main-sequence/white-dwarf hosts
      from evolved Tier-2 hosts, with the Pecaut & Mamajek main sequence and evolved threshold.
  (C) Sky photocentre orbit of WDJ1039+1739 with 80 draws from the 12x12 covariance and model
      positions at its 73 Gaia transits.
  (D) Raw Gaia epoch RVs of 6129796948571405824 against the ephemeris-locked Keplerian fit.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orbit_physics import (CORR_INDEX, PM_TABLE, campbell_to_thiele_innes, kepler_E,
                           thiele_innes_orbit_xy, unpack_corr)  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CAT, EPOCH, FIG = ROOT / "catalogs", ROOT / "data_epochs", ROOT / "figures"
BLUE, ORANGE, GRAY, INK, MUTED, AQUA = "#2a78d6", "#eb6834", "#9a9993", "#0b0b0b", "#52514e", "#1baf7a"


def main():
    plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                         "grid.color": "#e6e5e0", "grid.linewidth": 0.6, "axes.edgecolor": MUTED})
    cat = pd.read_csv(CAT / "gaia_dr4_vetted_candidates.csv")
    bh = pd.read_csv(CAT / "dpac_gaia_dr4_bh26_benchmark.csv")
    fig, ax = plt.subplots(2, 2, figsize=(9.2, 7.3))

    # (A) Period vs M2 landscape
    a = ax[0, 0]
    t2 = cat[cat["tier"] == "Tier-2"]
    t1 = cat[cat["tier"].str.startswith("Tier-1")]
    t1_new = t1[~t1["in_dpac_bh_catalog"] & ~t1["in_elbadry2024"]]
    t1_eb = t1[t1["in_elbadry2024"]]
    t1_bh = t1[t1["in_dpac_bh_catalog"]]

    a.errorbar(t2["period"], t2["m2_med"], yerr=[t2["m2_med"] - t2["m2_p16"], t2["m2_p84"] - t2["m2_med"]],
               fmt="o", ms=2.2, c=GRAY, lw=0.5, alpha=0.5, label=f"Tier 2 ({len(t2)})")
    a.errorbar(t1_new["period"], t1_new["m2_med"],
               yerr=[t1_new["m2_med"] - t1_new["m2_p16"], t1_new["m2_p84"] - t1_new["m2_med"]],
               fmt="o", ms=2.8, c=BLUE, lw=0.6, alpha=0.9, label=f"Tier 1 uncatalogued ({len(t1_new)})")
    a.errorbar(t1_eb["period"], t1_eb["m2_med"],
               yerr=[t1_eb["m2_med"] - t1_eb["m2_p16"], t1_eb["m2_p84"] - t1_eb["m2_med"]],
               fmt="^", ms=4.2, c=AQUA, lw=0.7, zorder=4, label=f"Tier 1 El-Badry+24 NS ({len(t1_eb)})")
    a.errorbar(bh["period"], bh["m2"], yerr=[bh["m2"] - bh["m2_lower"], bh["m2_upper"] - bh["m2"]],
               fmt="s", ms=3.2, c=INK, mfc="none", lw=0.6, zorder=4,
               label=f"DPAC DR4 BH benchmark ({len(bh)})")
    a.errorbar(t1_bh["period"], t1_bh["m2_med"],
               yerr=[t1_bh["m2_med"] - t1_bh["m2_p16"], t1_bh["m2_p84"] - t1_bh["m2_med"]],
               fmt="D", ms=3.5, c=ORANGE, lw=0.7, zorder=5,
               label=f"Tier 1 DPAC BH recoveries ({len(t1_bh)})")
    for y, lbl in [(1.38, "1.38 M$_\\odot$"), (2.15, "2.15 M$_\\odot$")]:
        a.axhline(y, c=MUTED, lw=0.7, ls="--")
        a.text(2.1, y * 1.04, lbl, fontsize=6.5, color=MUTED, va="bottom")
    a.set(xscale="log", yscale="log", xlabel="P$_{\\rm orb}$ (d)", ylabel="M$_2$ (M$_\\odot$), dark-companion solution",
          title="(A) Period–mass distribution", xlim=(1.8, 7000), ylim=(1.0, 45))
    a.legend(fontsize=6.0, frameon=False, loc="upper left")

    # (B) Host color-magnitude diagram
    b = ax[0, 1]
    evolved = cat[cat["evolved"]]
    t2_other = cat[(cat["tier"] == "Tier-2") & ~cat["evolved"]]
    b.scatter(evolved["bp_rp0"], evolved["abs_g0"], s=7, c=GRAY, alpha=0.45, lw=0,
              label=f"Evolved Tier-2 hosts ({len(evolved)})")
    if len(t2_other):
        b.scatter(t2_other["bp_rp0"], t2_other["abs_g0"], s=9, c="#c5c3bc", alpha=0.8, lw=0,
                  label=f"Other Tier-2 ({len(t2_other)})")
    b.scatter(t1["bp_rp0"], t1["abs_g0"], s=14, c=BLUE, alpha=0.9, lw=0, zorder=4,
              label=f"Tier-1 MS / WD hosts ({len(t1)})")
    pm_col = PM_TABLE[:, 2]
    pm_mg = PM_TABLE[:, 1]
    order = np.argsort(pm_col)
    b.plot(pm_col[order], pm_mg[order], c=INK, lw=1.1, label="Pecaut & Mamajek MS")
    b.plot(pm_col[order], pm_mg[order] - 1.0, c=MUTED, lw=0.9, ls="--", label="Evolved cut (MS − 1 mag)")
    b.plot(pm_col[order], pm_mg[order] + 1.4, c=MUTED, lw=0.9, ls=":", label="Subluminous cut (MS + 1.4 mag)")

    wd_row = cat[cat["source_id"] == 3985781052856829440].iloc[0]
    b.scatter([wd_row["bp_rp0"]], [wd_row["abs_g0"]], s=34, c=ORANGE, edgecolors=INK, lw=0.6, zorder=6)
    b.annotate("WDJ1039+1739", xy=(wd_row["bp_rp0"], wd_row["abs_g0"]),
               xytext=(-0.48, 12.95),
               fontsize=6.8, color=INK, arrowprops={"arrowstyle": "-", "color": MUTED, "lw": 0.6})
    rv_row = cat[cat["source_id"] == 6129796948571405824].iloc[0]
    b.scatter([rv_row["bp_rp0"]], [rv_row["abs_g0"]], s=32, c=AQUA, edgecolors=INK, lw=0.6, zorder=6)
    b.annotate("6129796948571405824", xy=(rv_row["bp_rp0"], rv_row["abs_g0"]),
               xytext=(1.18, 3.8),
               fontsize=6.6, color=INK, arrowprops={"arrowstyle": "-", "color": MUTED, "lw": 0.6})

    b.set(xlim=(-0.6, 2.35), ylim=(14.2, -2.5), xlabel="$(G_{\\rm BP} - G_{\\rm RP})_0$ (mag)",
          ylabel="$M_{G,0}$ (mag)", title="(B) Host color–magnitude diagram")
    b.legend(fontsize=6.1, frameon=False, loc="lower right")

    # (C) WDJ1039+1739 photocentre orbit
    c = ax[1, 0]
    o = json.load(open(CAT / "wdj1039_nss_orbit.json", encoding="utf-8"))
    n, idx = CORR_INDEX["Orbital"]
    names = [None] * n
    for k, v in idx.items():
        names[v] = k
    names[:5] = ["ra", "dec", "parallax", "pmra", "pmdec"]
    C = unpack_corr(o["correlations"], n)
    mu = np.array([o[k] for k in names])
    sd = np.array([o[k + "_error"] for k in names])
    rng = np.random.default_rng(2026)
    D = rng.multivariate_normal(mu, np.outer(sd, sd) * C, size=80)
    ph = np.linspace(0, 1, 300)
    for i, d_row in enumerate(D):
        P, T0, e = d_row[idx["period"]], d_row[idx["t_periastron"]], float(np.clip(d_row[idx["eccentricity"]], 0, 0.9))
        A, B, F, G = campbell_to_thiele_innes(d_row[idx["semi_major_axis"]], d_row[idx["inclination"]],
                                              d_row[idx["arg_periastron"]], d_row[idx["pos_ascending_node"]])
        x, y = thiele_innes_orbit_xy(T0 + ph * P, P, T0, e, A, B, F, G)
        c.plot(x, y, c="#a9c9f0", lw=0.5, alpha=0.4, label="covariance draws (80)" if i == 0 else None)
    A, B, F, G = campbell_to_thiele_innes(o["semi_major_axis"], o["inclination"], o["arg_periastron"], o["pos_ascending_node"])
    x, y = thiele_innes_orbit_xy(o["t_periastron"] + ph * o["period"], o["period"], o["t_periastron"], o["eccentricity"], A, B, F, G)
    c.plot(x, y, c=INK, lw=1.5, label="best fit")
    tr = pd.read_csv(EPOCH / "wdj1039_nss_transits.csv")
    tx, ty = thiele_innes_orbit_xy(tr["t_gaia_days"].values - 2739.375, o["period"], o["t_periastron"], o["eccentricity"], A, B, F, G)
    c.scatter(tx, ty, s=10, c=ORANGE, zorder=5, label=f"model position at {len(tr)} transits")
    c.set(aspect="equal", xlabel="$\\Delta\\alpha^*$ (mas)", ylabel="$\\Delta\\delta$ (mas)",
          title="(C) WDJ1039+1739 photocentre orbit")
    c.legend(fontsize=6.3, frameon=False, loc="lower right")

    # (D) 6129796948571405824 epoch RVs
    d = ax[1, 1]
    rv = pd.read_csv(EPOCH / "flagship_raw_epoch_rvs.csv")
    sid = 6129796948571405824
    r = cat[cat["source_id"] == sid].iloc[0]
    g = rv[rv["source_id"] == sid]
    ver = pd.read_csv(CAT / "epoch_rv_verification.csv").set_index("source_id").loc[sid]
    phase = np.mod(((g["obs_time_rv"] - 2739.375) - r["t_periastron"]) / r["period"], 1)
    d.errorbar(phase, g["radial_velocity"], yerr=g["radial_velocity_error"], fmt="o", ms=3.5, c=BLUE, lw=0.8,
               label=f"Gaia epoch RVs ({len(g)})")
    phf = np.linspace(0, 1, 400)
    E = kepler_E(2 * np.pi * phf, r["eccentricity"])
    nu = np.arctan2(np.sqrt(1 - r["eccentricity"] ** 2) * np.sin(E), np.cos(E) - r["eccentricity"])
    w = np.radians(r["arg_periastron"])
    d.plot(phf, ver["clean_gamma"] + ver["clean_k1"] * (np.cos(nu + w) + r["eccentricity"] * np.cos(w)), c=INK, lw=1.4,
           label=f"locked fit ($\\Delta$BIC$_{{\\rm scaled}}$={ver['clean_dbic_scaled']:.0f}; 54 km/s 1.8h jump)")
    d.set(xlabel="orbital phase from T$_0$", ylabel="RV (km s$^{-1}$)", title="(D) 6129796948571405824 epoch RVs")
    d.legend(fontsize=6.5, frameon=False)

    fig.tight_layout()
    FIG.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"rnaas_figure1.{ext}", dpi=200, bbox_inches="tight")
    print("saved figures/rnaas_figure1.pdf/png")


if __name__ == "__main__":
    main()

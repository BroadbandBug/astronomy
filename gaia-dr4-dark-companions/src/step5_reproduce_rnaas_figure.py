"""Step 5 (remediated): single RNAAS figure.
  (A) Period vs M2 (16-84% bars) for Tier-1 and Tier-2 candidates, with DPAC's 26 DR4 black holes.
  (B) Draft vs remediated M2_p16 for the draft's 86 candidates (effect of the correlation-index fix,
      parallax zero point and continuous host-mass relation).
  (C) Sky orbit of WDJ1039+1739 with 80 draws from the correctly ordered 12x12 covariance and the
      model positions at the 73 transits (times from the fixed transit_id conversion).
  (D) Raw Gaia epoch RVs of 6129796948571405824 against the ephemeris-locked Keplerian.
"""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orbit_physics import CORR_INDEX, campbell_to_thiele_innes, kepler_E, thiele_innes_orbit_xy, unpack_corr  # noqa: E402
from step2_vet_and_filter import DATA  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CAT, EPOCH, PAPER = ROOT / "catalogs", ROOT / "data_epochs", ROOT / "paper"
BLUE, ORANGE, GRAY, INK, MUTED, AQUA = "#2a78d6", "#eb6834", "#9a9993", "#0b0b0b", "#52514e", "#1baf7a"


def main():
    plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                         "grid.color": "#e6e5e0", "grid.linewidth": 0.6, "axes.edgecolor": MUTED})
    cat = pd.read_csv(CAT / "gaia_dr4_vetted_candidates.csv")
    bh = pd.read_csv(CAT / "dpac_gaia_dr4_bh26_benchmark.csv")
    old = pd.read_csv(CAT / "draft_v1_86_candidates.csv")
    s1 = pd.read_parquet(DATA / "step2_pre_isolation.parquet", columns=["source_id", "m2_p16"]) if (DATA / "step2_pre_isolation.parquet").exists() else None
    fig, ax = plt.subplots(2, 2, figsize=(9.0, 7.2))

    a = ax[0, 0]
    for tier, col, lab in [("Tier-2", GRAY, "Tier 2"), ("Tier-1", BLUE, "Tier 1 (MS host, full orbit, MS twin excluded)")]:
        s = cat[cat["tier"].str.startswith(tier)]
        a.errorbar(s["period"], s["m2_med"], yerr=[s["m2_med"] - s["m2_p16"], s["m2_p84"] - s["m2_med"]], fmt="o", ms=2.5,
                   c=col, lw=0.6, alpha=0.6 if tier == "Tier-2" else 0.9, label=f"{lab} ({len(s)})")
    a.errorbar(bh["period"], bh["m2"], yerr=[bh["m2"] - bh["m2_lower"], bh["m2_upper"] - bh["m2"]], fmt="s", ms=3, c=INK, lw=0.6,
               label=f"DPAC DR4 black holes ({len(bh)})")
    for y, t in [(1.38, "1.38"), (2.15, "2.15")]:
        a.axhline(y, c=MUTED, lw=0.7, ls="--")
    a.set(xscale="log", yscale="log", xlabel="P$_{orb}$ (d)", ylabel="M$_2$ (M$_\odot$), dark-companion solution",
          title="(A) Remediated candidates", ylim=(1.0, 40))
    a.legend(fontsize=6.3, frameon=False, loc="upper left")

    b = ax[0, 1]
    # Remediated M2_p16 for all 86 draft systems, recomputed exactly as in step 2 (whether or not they pass)
    from orbit_physics import corr_subset, mc_dark_mass, ms_mass_from_abs_g
    s1 = pd.read_parquet(DATA / "step1_orbits.parquet")
    s1 = s1[s1["source_id"].isin(old["source_id"])]
    new_p16 = {}
    for r in s1.itertuples(index=False):
        plx = r.nss_parallax - r.tentative_parallax_bias
        absg = r.phot_g_mean_mag - (r.ag if pd.notna(r.ag) else 0.0) + 5 * np.log10(plx / 100)
        m1 = 0.6 if (absg > 9.5 and r.bp_rp < 0.9) else float(ms_mass_from_abs_g(absg))
        mc = mc_dark_mass(plx, r.nss_parallax_error, r.period, r.period_error, r.semi_major_axis, r.semi_major_axis_error,
                          corr_subset(r.correlations, r.solution_type), m1, 0.1 * m1 if m1 != 0.6 else 0.1)
        new_p16[r.source_id] = mc["m2_p16"]
    m = old.assign(m2_p16_new=old["source_id"].map(new_p16))
    rec = json.load(open(CAT / "step2_funnel.json"))
    b.scatter(m["m2_dark_p16"], m["m2_p16_new"], s=12, c=np.where(m["source_id"].isin(cat["source_id"]), BLUE, ORANGE), lw=0)
    lim = [1.2, 3.5]
    b.plot(lim, lim, c=MUTED, lw=0.8)
    b.axhline(1.38, c=MUTED, lw=0.7, ls="--")
    b.set(xlim=lim, ylim=(0.9, 3.5), xlabel="draft M$_{2,16\%}$ (M$_\odot$)", ylabel="remediated M$_{2,16\%}$ (M$_\odot$)",
          title=f"(B) Draft's 86: {rec['draft_86_recovered']} survive")
    b.scatter([], [], c=BLUE, s=12, label="in remediated catalog")
    b.scatter([], [], c=ORANGE, s=12, label="dropped")
    b.legend(fontsize=6.5, frameon=False, loc="upper left")

    c = ax[1, 0]
    o = json.load(open(CAT / "wdj1039_nss_orbit.json"))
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
    for i, d in enumerate(D):
        P, T0, e = d[idx["period"]], d[idx["t_periastron"]], float(np.clip(d[idx["eccentricity"]], 0, 0.9))
        A, B, F, G = campbell_to_thiele_innes(d[idx["semi_major_axis"]], d[idx["inclination"]], d[idx["arg_periastron"]], d[idx["pos_ascending_node"]])
        x, y = thiele_innes_orbit_xy(T0 + ph * P, P, T0, e, A, B, F, G)
        c.plot(x, y, c="#a9c9f0", lw=0.5, alpha=0.4, label="covariance draws (80)" if i == 0 else None)
    A, B, F, G = campbell_to_thiele_innes(o["semi_major_axis"], o["inclination"], o["arg_periastron"], o["pos_ascending_node"])
    x, y = thiele_innes_orbit_xy(o["t_periastron"] + ph * o["period"], o["period"], o["t_periastron"], o["eccentricity"], A, B, F, G)
    c.plot(x, y, c=INK, lw=1.5, label="best fit")
    tr = pd.read_csv(EPOCH / "wdj1039_nss_transits.csv")
    tx, ty = thiele_innes_orbit_xy(tr["t_gaia_days"].values - 2739.375, o["period"], o["t_periastron"], o["eccentricity"], A, B, F, G)
    c.scatter(tx, ty, s=10, c=ORANGE, zorder=5, label=f"model position at {len(tr)} transits")
    c.set(aspect="equal", xlabel="Δα* (mas)", ylabel="Δδ (mas)", title="(C) WDJ1039+1739 photocentre orbit")
    c.legend(fontsize=6.3, frameon=False, loc="lower right")

    d = ax[1, 1]
    rv = pd.read_csv(EPOCH / "flagship_raw_epoch_rvs.csv")
    sid = 6129796948571405824
    r = cat[cat["source_id"] == sid].iloc[0]
    g = rv[rv["source_id"] == sid]
    ver = pd.read_csv(CAT / "epoch_rv_verification.csv").set_index("source_id").loc[sid]
    phase = np.mod(((g["obs_time_rv"] - 2739.375) - r["t_periastron"]) / r["period"], 1)
    d.errorbar(phase, g["radial_velocity"], yerr=g["radial_velocity_error"], fmt="o", ms=3.5, c=BLUE, lw=0.8, label=f"Gaia epoch RVs ({len(g)})")
    phf = np.linspace(0, 1, 400)
    E = kepler_E(2 * np.pi * phf, r["eccentricity"])
    nu = np.arctan2(np.sqrt(1 - r["eccentricity"] ** 2) * np.sin(E), np.cos(E) - r["eccentricity"])
    w = np.radians(r["arg_periastron"])
    d.plot(phf, ver["clean_gamma"] + ver["clean_k1"] * (np.cos(nu + w) + r["eccentricity"] * np.cos(w)), c=INK, lw=1.4,
           label=f"locked fit, ΔBIC$_{{scaled}}$={ver['clean_dbic_scaled']:.0f}")
    d.set(xlabel="orbital phase from T$_0$", ylabel="RV (km s$^{-1}$)", title="(D) 6129796948571405824 epoch RVs")
    d.legend(fontsize=6.5, frameon=False)
    fig.tight_layout()
    PAPER.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(PAPER / f"rnaas_figure1.{ext}", dpi=200, bbox_inches="tight")
    print("saved paper/rnaas_figure1.pdf/png")


if __name__ == "__main__":
    main()

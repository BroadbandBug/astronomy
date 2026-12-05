"""Make the single RNAAS figure and print every number quoted in the note.

Inputs (data/):
  three_obscuration_stars_gaia_dr4.csv   Gaia DR4 gaia_source + vari_summary for the three candidates
  ztf_6847340813826419200.csv            ZTF DR (SNAD mirror) photometry of the lead target
  neowise_6847340813826419200_qual.csv   NEOWISE-R single exposures (qual_frame > 0)
  neowise_control_stars.csv              NEOWISE trends of 12 AllWISE field stars of similar W2
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
D, F = ROOT / "data", ROOT / "figures"
F.mkdir(exist_ok=True)
SID = "6847340813826419200"

g = pd.read_csv(D / "three_obscuration_stars_gaia_dr4.csv", dtype={"source_id": str})
t = g[g.source_id == SID].iloc[0]
z = pd.read_csv(D / f"ztf_{SID}.csv")
z = z[(z.catflags == 0) & (z["filter"] == "zr")]
nw = pd.read_csv(D / f"neowise_{SID}_qual.csv")
ctrl = pd.read_csv(D / "neowise_control_stars.csv")

# Gaia-to-SDSS r transformation (Gaia DR3 documentation, Riello et al. 2021 style polynomial)
x = t.bp_rp
G_minus_r = -0.09837 + 0.08592 * x + 0.1907 * x**2 - 0.1701 * x**3 + 0.02263 * x**4
r_base = t.median_mag_g_fov - G_minus_r
z["dr"] = z.mag - r_base

nw["season"] = (nw.mjd // 150).astype(int)
a = nw.groupby("season").agg(mjd=("mjd", "mean"), w1=("w1mpro", "median"), w2=("w2mpro", "median"),
                              w1s=("w1mpro", lambda v: 1.253 * v.std() / np.sqrt(len(v))),
                              w2s=("w2mpro", lambda v: 1.253 * v.std() / np.sqrt(len(v))), n=("mjd", "size"))
a = a[a.n >= 5]
yr = (a.mjd - 57000) / 365.25
(p1, c1), (p2, c2) = [np.polyfit(yr, a[c], 1, cov=True) for c in ("w1", "w2")]
early, late = a[a.mjd < 57900], a[a.mjd > 59300]
dW2 = late.w2.median() - early.w2.median()
dc = np.median(late.w1 - late.w2) - np.median(early.w1 - early.w2)
vis = nw[(nw.mjd > 59850) & (nw.mjd < 59855)]
base_w1 = a[(a.mjd < 59700) & (a.mjd > 58800)].w1.median()

print(f"r_base (from Gaia G, BP-RP) = {r_base:.2f}")
print(f"Gaia depths: dG={t.depth_g:.2f} dBP={t.depth_bp:.2f} dRP={t.depth_rp:.2f}; dBP/dRP={t.depth_bp/t.depth_rp:.2f}; flux drop G={100*(1-10**(-0.4*t.depth_g)):.1f}%")
print(f"ZTF 2022: MJD {z.mjd.min():.1f}-{z.mjd.max():.1f}, dr = {z.dr.min():.2f}..{z.dr.max():.2f}")
print(f"NEOWISE W1 slope {1e3*p1[0]:+.1f}+-{1e3*np.sqrt(c1[0,0]):.1f} mmag/yr; W2 slope {1e3*p2[0]:+.1f}+-{1e3*np.sqrt(c2[0,0]):.1f} mmag/yr")
print(f"dW2(late-early)={dW2:+.3f}; d(W1-W2)={dc:+.3f}; controls dW2 {ctrl.dW2.median():+.3f}+-{ctrl.dW2.std():.3f}, d(W1-W2) {ctrl.dW1W2.median():+.3f}+-{ctrl.dW1W2.std():.3f}")
print(f"  target offset from controls: dW2 {(dW2-ctrl.dW2.median())/ctrl.dW2.std():.1f} sigma; colour {(dc-ctrl.dW1W2.median())/ctrl.dW1W2.std():.1f} sigma")
print(f"NEOWISE visit MJD {vis.mjd.min():.2f}-{vis.mjd.max():.2f}: W1={vis.w1mpro.mean():.3f}+-{vis.w1mpro.std()/np.sqrt(len(vis)):.3f} vs 2020-22 baseline {base_w1:.3f}")
d_kpc = 1 / t.parallax
print(f"parallax {t.parallax:.3f}+-{t.parallax_error:.3f} mas -> d~{d_kpc:.1f} kpc, z~{d_kpc*np.sin(np.deg2rad(t.b)):.1f} kpc; M_G={t.M_G:.2f}")

fig, ax = plt.subplots(1, 3, figsize=(12, 3.6), gridspec_kw={"width_ratios": [0.8, 1.1, 1.4]})
bands = ["G", "BP", "RP"]; dep = [t.depth_g, t.depth_bp, t.depth_rp]
ax[0].bar(bands, dep, color=["0.4", "tab:blue", "tab:red"])
ax[0].set_ylabel("Faintest minus median (mag)")
ax[0].set_title("(a) Gaia DR4, 2014-2020")
ax[0].invert_yaxis()
for i, v in enumerate(dep):
    ax[0].text(i, v - 0.15, f"{v:.2f}", ha="center", va="bottom", color="white", fontweight="bold")
ax[0].set_ylim(4.0, 0)

ax[1].errorbar(z.mjd - 59800, z.dr, yerr=z.magerr, fmt="o", color="tab:red", label="ZTF r (2022)")
ax[1].axhline(0, color="k", lw=0.8, ls="--", label="Gaia-predicted r")
ax[1].axvline(vis.mjd.mean() - 59800, color="tab:purple", lw=1.0, ls=":", label="NEOWISE visit")
ax[1].set_xlabel("MJD - 59800")
ax[1].set_ylabel(r"$\Delta r$ (mag)")
ax[1].invert_yaxis()
ax[1].set_title("(b) Second deep event")
ax[1].legend(fontsize=7, loc="center left")

yrs = 2000.0 + (a.mjd - 51544.5) / 365.25
ax[2].errorbar(yrs, a.w1 - early.w1.median(), yerr=a.w1s, fmt="s", ms=4, color="tab:green", label="W1 (3.4 µm)")
ax[2].errorbar(yrs, a.w2 - early.w2.median(), yerr=a.w2s, fmt="o", ms=4, color="tab:orange", label="W2 (4.6 µm)")
xx = np.linspace(yr.min(), yr.max(), 10)
ax[2].plot(2014.95 + xx, np.polyval(p2, xx) - early.w2.median(), color="tab:orange", lw=1)
ax[2].axvspan(2000.0 + (z.mjd.min() - 51544.5) / 365.25, 2000.0 + (z.mjd.max() - 51544.5) / 365.25, color="tab:red", alpha=0.25, label="ZTF event")
ax[2].invert_yaxis()
ax[2].set_xlabel("Year")
ax[2].set_ylabel("Change from 2014-2017 (mag)")
ax[2].set_title("(c) NEOWISE: W2 brightens, W1 flat")
ax[2].legend(fontsize=7, loc="lower left")
fig.suptitle(f"Gaia DR4 {SID}", fontsize=10)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(F / f"rnaas_figure1.{ext}", dpi=200)
print("figure written")

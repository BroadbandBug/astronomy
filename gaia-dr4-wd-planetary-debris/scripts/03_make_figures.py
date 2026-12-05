"""
03_make_figures.py
Single RNAAS figure for the remediated white-dwarf dipper analysis (paper/rnaas_figure1.pdf/png,
copied to figures/).
  (A) Gaps between real Gaia DR4 transits of the polar candidate WD J0646-7107 (commanded scan law):
      transits arrive in bursts, not every ~44 d.
  (B) Observed Abbe value vs the distribution under three nulls evaluated on those times.
  (C) WD J0551-1230 ZTF: normalised residual vs exposure limiting magnitude. All >3 sigma outliers sit
      in shallow exposures (limitmag <= 20).
  (D) WD J0738-2025 ZTF r seasonal medians (check-star calibrated, bootstrap errors).
"""
import json
import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parent.parent
DATA, PAPER, FIG = ROOT / "data", ROOT / "paper", ROOT / "figures"
BLUE, ORANGE, AQUA, GRAY, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#9a9993", "#0b0b0b", "#52514e"


def main():
    import importlib
    vet = importlib.import_module("02_vetting_ztf_and_gpu_debris_physics")
    plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                         "grid.color": "#e6e5e0", "grid.linewidth": 0.6, "axes.edgecolor": MUTED})
    summ = json.load(open(DATA / "remediation_summary.json"))
    cand = pd.read_csv(DATA / "wd_dipper_candidates_nominal.csv").set_index("source_id")
    sid = 5266565932888683904
    t = pd.read_csv(DATA / f"scanlaw_times_{sid}.csv")["bjd"].values
    fig, ax = plt.subplots(2, 2, figsize=(9.0, 6.8))

    a = ax[0, 0]
    gaps = np.diff(t)
    a.hist(np.log10(gaps), bins=np.linspace(-2, 2.5, 46), color=BLUE, rwidth=0.85)
    a.axvline(np.log10(44.0), c=MUTED, ls="--", lw=0.8)
    a.text(np.log10(44.0) + 0.05, a.get_ylim()[1] * 0.9, "44 d spacing\nassumed in draft", fontsize=7, color=MUTED)
    a.set(xlabel="log$_{10}$ gap between consecutive transits (d)", ylabel="number of gaps",
          title=f"(A) WD J0646−7107 (β = −84°): {len(t)} transits, scan-law times")
    a.text(0.30, 0.9, f"{100 * np.mean(np.r_[gaps < 2, False] | np.r_[False, gaps < 2]):.0f}% of transits\nwithin 2 d of another",
           transform=a.transAxes, fontsize=7.5, color=MUTED, va="top")

    b = ax[0, 1]
    r = cand.loc[sid]
    nulls = vet.abbe_nulls(t, max(r["iqr_mag_g_fov"] / 1.349, 0.005), r["max_mag_g_fov"] - r["median_mag_g_fov"], n_mc=20000)
    bins = np.linspace(0, 1.4, 60)
    for k, col, lab in [("short_eclipses", GRAY, "independent <1 h eclipses"), ("day_dips", ORANGE, "0.3–3 d dips"),
                        ("cv_low_state", AQUA, "single low state (CV / VY Scl)")]:
        b.hist(nulls[k], bins=bins, histtype="step", lw=1.4, color=col, density=True, label=lab)
    b.axvline(r["abbe_mag_g_fov"], c=INK, lw=1.5)
    b.text(r["abbe_mag_g_fov"] + 0.02, b.get_ylim()[1] * 0.85, f"observed\n{r['abbe_mag_g_fov']:.3f}", fontsize=7)
    b.set(xlabel="von Neumann–Abbe value on the real time stamps", ylabel="density", title="(B) Abbe nulls, WD J0646−7107")
    b.legend(fontsize=6.5, frameon=False, loc="upper right")

    c = ax[1, 0]
    z = pd.read_csv(DATA / "ztf_remediated_WD_J0551-1230.csv")
    out = z["sigma"].abs() > 3
    c.scatter(z["limitmag"][~out], z["sigma"][~out], s=5, c=GRAY, lw=0, label="|σ| ≤ 3")
    c.scatter(z["limitmag"][out], z["sigma"][out], s=14, c=ORANGE, lw=0, label=f"|σ| > 3 ({out.sum()})")
    c.axvline(20.0, c=MUTED, ls="--", lw=0.8)
    c.set(xlabel="ZTF exposure limiting magnitude", ylabel="normalised residual σ (positive = fainter)",
          title="(C) WD J0551−1230: outliers are shallow exposures")
    c.legend(fontsize=6.5, frameon=False, loc="lower right")

    d = ax[1, 1]
    s = pd.DataFrame(summ["targets"]["5715469077082604032"]["ztf"]["seasonal_medians_deep"])
    for flt, col in [("zr", ORANGE), ("zg", BLUE)]:
        q = s[s["filter"] == flt]
        if len(q):
            d.errorbar(q["season"] + 0.5, q["median_dmag"], yerr=q["err"], fmt="o", ms=4, c=col, capsize=2, label=f"ZTF {flt[1]} (N per season ≥ 3)")
    d.axhline(0, c=MUTED, lw=0.8)
    d.invert_yaxis()
    d.set(xlabel="year", ylabel="Δmag vs. light-curve median (fainter ↓)", title="(D) WD J0738−2025 seasonal medians")
    d.legend(fontsize=6.5, frameon=False)
    fig.tight_layout()
    PAPER.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(PAPER / f"rnaas_figure1.{ext}", dpi=200, bbox_inches="tight")
        shutil.copy2(PAPER / f"rnaas_figure1.{ext}", FIG / f"rnaas_figure1.{ext}")
    print("saved paper/rnaas_figure1.pdf/png")


if __name__ == "__main__":
    main()

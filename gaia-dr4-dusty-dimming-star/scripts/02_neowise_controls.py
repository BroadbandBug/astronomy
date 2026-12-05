"""NEOWISE-R light curve of the lead target and a same-field control test.

Writes to data/:
  neowise_6847340813826419200_qual.csv  (single exposures, 3" cone, qual_frame > 0)
  neowise_control_stars.csv             (12 AllWISE field stars within 6', 13.7 < W2 < 14.6, clean flags)

The control stars test whether the target's W2 brightening could be a survey-wide drift.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import requests

D = Path(__file__).resolve().parent.parent / "data"
GATOR = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
SID, RA, DEC = "6847340813826419200", 304.728528, -26.146431


def gator(params):
    t = requests.get(GATOR, params={**params, "outfmt": "1"}, timeout=120).text
    lines = [l for l in t.splitlines() if l.strip() and not l.startswith("\\")]
    hdr = [h.strip() for h in lines[0].strip().strip("|").split("|")]
    rows = [l.split() for l in lines[4:]]
    return pd.DataFrame([r[:len(hdr)] for r in rows if len(r) >= len(hdr)], columns=hdr)


def neowise(ra, dec):
    d = gator({"catalog": "neowiser_p1bs_psd", "spatial": "cone", "objstr": f"{ra} {dec}", "radius": "3",
               "radunits": "arcsec", "selcols": "mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,cc_flags"})
    for c in ["mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "qual_frame"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[(d.qual_frame > 0) & d.w1sigmpro.notna() & d.w2sigmpro.notna()].copy()
    d["season"] = (d.mjd // 150).astype(int)
    a = d.groupby("season").agg(mjd=("mjd", "mean"), w1=("w1mpro", "median"), w2=("w2mpro", "median"), n=("mjd", "size"))
    return d, a[a.n >= 5]


def summary(a):
    yr = (a.mjd - 57000) / 365.25
    e, l = a[a.mjd < 57900], a[a.mjd > 59300]
    return {"w1_slope": 1e3 * np.polyfit(yr, a.w1, 1)[0], "w2_slope": 1e3 * np.polyfit(yr, a.w2, 1)[0],
            "dW2": l.w2.median() - e.w2.median(), "dW1W2": np.median(l.w1 - l.w2) - np.median(e.w1 - e.w2)}


d0, a0 = neowise(RA, DEC)
d0.to_csv(D / f"neowise_{SID}_qual.csv", index=False)
print("target", summary(a0))

c = gator({"catalog": "allwise_p3as_psd", "spatial": "cone", "objstr": f"{RA} {DEC}", "radius": "360",
           "radunits": "arcsec", "selcols": "ra,dec,w1mpro,w2mpro,ph_qual,cc_flags,ext_flg"})
for k in ["ra", "dec", "w1mpro", "w2mpro"]:
    c[k] = pd.to_numeric(c[k], errors="coerce")
c = c[c.w2mpro.between(13.7, 14.6) & (c.cc_flags == "0000") & (c.ext_flg == "0") & c.ph_qual.str[:2].eq("AA")]
c["sep"] = np.hypot((c.ra - RA) * np.cos(np.deg2rad(DEC)), c.dec - DEC) * 3600
rows = []
for _, r in c[c.sep > 10].sort_values("sep").head(12).iterrows():
    _, a = neowise(r.ra, r.dec)
    if len(a) >= 15:
        rows.append({"ra": r.ra, "dec": r.dec, "w2": r.w2mpro, **summary(a)})
ctrl = pd.DataFrame(rows)
ctrl.to_csv(D / "neowise_control_stars.csv", index=False)
print(ctrl.describe())

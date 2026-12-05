"""Collect the inputs for the three Gaia DR4 deep-dimming candidates.

Writes to data/:
  three_obscuration_stars_gaia_dr4.csv  (Gaia DR4 gaia_source + vari_summary, 5" neighbours, SIMBAD)
  ztf_<source_id>.csv                   (ZTF photometry via the SNAD ClickHouse mirror, 2" cone)

The three source_ids come from an all-sky gaiadr4.vari_summary search for stars with
G_med <= 17.5, a drop of > 65% in G, BP and RP, and a BP/RP magnitude correlation > 0.85
(see README for the full selection).
"""
from pathlib import Path
import io
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u

D = Path(__file__).resolve().parent.parent / "data"
D.mkdir(exist_ok=True)
IDS = ["6847340813826419200", "5974113725632645504", "4296045268408315264"]
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"


def tap(url, q, timeout=90):
    r = requests.post(url, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=timeout)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})


cs = ",".join(IDS)
gs = tap(GAIA, f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, "
               f"ipd_frac_multi_peak, ipd_gof_harmonic_amplitude FROM gaiadr4.gaia_source WHERE source_id IN ({cs})")
c = SkyCoord(gs.ra.values * u.deg, gs.dec.values * u.deg).galactic
gs["l"], gs["b"] = c.l.deg, c.b.deg
VS_COLS = ("source_id, num_selected_g_fov, median_mag_g_fov, min_mag_g_fov, max_mag_g_fov, mad_mag_g_fov, iqr_mag_g_fov, "
           "abbe_mag_g_fov, time_duration_g_fov, mean_obs_time_g_fov, num_selected_bp, median_mag_bp, min_mag_bp, max_mag_bp, "
           "num_selected_rp, median_mag_rp, min_mag_rp, max_mag_rp, pearson_mag_bp_rp")
vs = tap(GAIA, f"SELECT {VS_COLS} FROM gaiadr4.vari_summary WHERE source_id IN ({cs})", timeout=300)
m = gs.merge(vs, on="source_id")
m["M_G"] = m.phot_g_mean_mag + 5 * np.log10(m.parallax / 100.0)
for b, col in [("g", "g_fov"), ("bp", "bp"), ("rp", "rp")]:
    m[f"depth_{b}"] = m[f"max_mag_{col}"] - m[f"median_mag_{col}"]

extra = []
for _, r in m.iterrows():
    n = tap(GAIA, f"SELECT source_id, phot_g_mean_mag, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{r.ra},{r.dec}))*3600 AS sep "
                  f"FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{5/3600}))")
    n = n[n.source_id != r.source_id]
    s = tap(SIMBAD, f"SELECT TOP 3 main_id, otype FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{10/3600}))")
    extra.append({"source_id": r.source_id, "n_nb_5as": len(n),
                  "brightest_nb_G": n.phot_g_mean_mag.min() if len(n) else np.nan,
                  "nb_min_sep": n.sep.min() if len(n) else np.nan,
                  "simbad": "; ".join(s.main_id) if len(s) else "none"})
    z = requests.get(f"https://db.ztf.snad.space/api/v3/data/latest/circle/full/json?ra={r.ra}&dec={r.dec}&radius_arcsec=2.0", timeout=60).json()
    rows = [{"oid": oid, "filter": o["meta"].get("filter"), "mjd": p["mjd"], "mag": p["mag"], "magerr": p["magerr"],
             "catflags": p.get("catflags", 0)} for oid, o in z.items() for p in o.get("lc", [])]
    pd.DataFrame(rows).to_csv(D / f"ztf_{r.source_id}.csv", index=False)

m = m.merge(pd.DataFrame(extra), on="source_id")
m.to_csv(D / "three_obscuration_stars_gaia_dr4.csv", index=False)
print(m[["source_id", "phot_g_mean_mag", "bp_rp", "parallax", "depth_g", "depth_bp", "depth_rp", "n_nb_5as", "simbad"]])

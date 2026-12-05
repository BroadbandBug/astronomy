"""
01_build_complete_54k_galex_dataset.py
Cross-matches the raw Gaia DR4 wide-binary parent sample (00_query_gaia_dr4_wide_binaries.py)
with the GALEX All-Sky Imaging Survey (`external.galex_ais`).

Changes made during the red-team remediation:
  * Input is the complete parent sample from step 00 (previously two unreproducible scratch CSVs).
  * Gaia positions are propagated with their proper motions from the Gaia reference epoch to the
    mean GALEX AIS epoch (2007.0) before the 5" cone match.
  * When several GALEX detections fall inside the cone, the NEAREST one is kept (previously the one
    with the longest FUV exposure, which could pick an unrelated neighbour).

Output: data/gaia_dr4_wide_binaries_galex_master.csv
"""
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

PROJ_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJ_DIR / "data"
GALEX_EPOCH = 2007.0
CONE_DEG = 5.0 / 3600.0

svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")

Q_GALEX = f"""
SELECT u.source_id, u.ra_gx, u.dec_gx, g.raj2000, g.dej2000, g.fuvmag, g.e_fuvmag, g.nuvmag, g.e_nuvmag,
       g.e_b_v, g.fuvexp, g.nuvexp
FROM TAP_UPLOAD.u AS u
JOIN external.galex_ais AS g
  ON 1 = CONTAINS(POINT('ICRS', u.ra_gx, u.dec_gx), CIRCLE('ICRS', g.raj2000, g.dej2000, {CONE_DEG:.6f}))
"""


def run_async(query, uploads=None):
    for attempt in range(4):
        try:
            job = svc.submit_job(query, uploads=uploads, maxrec=2_000_000)
            job.run()
            while job.phase in ("QUEUED", "EXECUTING", "PENDING"):
                time.sleep(2)
            job.raise_if_error()
            out = job.fetch_result().to_table().to_pandas()
            job.delete()
            return out
        except Exception as exc:
            print(f"    retry {attempt + 1}: {str(exc)[-160:]}", flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError("TAP query failed")


def main():
    base = pd.read_csv(DATA_DIR / "gaia_dr4_wide_binaries_parent.csv")
    dt = GALEX_EPOCH - base["ref_epoch"]
    cosd = np.cos(np.radians(base["dec"]))
    base["ra_gx"] = base["ra"] + base["pmra"].fillna(0.0) * dt / 3.6e6 / cosd
    base["dec_gx"] = base["dec"] + base["pmdec"].fillna(0.0) * dt / 3.6e6
    print(f"Parent sample: {len(base)}; Gaia ref_epoch = {base['ref_epoch'].median()}; "
          f"median |PM shift| to {GALEX_EPOCH} = {np.median(np.hypot(base['pmra'], base['pmdec']) * np.abs(dt)) / 1000:.2f} arcsec")

    up = base[["source_id", "ra_gx", "dec_gx"]]
    chunks = [up.iloc[i:i + 4000] for i in range(0, len(up), 4000)]
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=6) as ex:
        parts = list(ex.map(lambda c: run_async(Q_GALEX, uploads={"u": Table.from_pandas(c)}), chunks))
    gx = pd.concat(parts, ignore_index=True)
    cd = np.cos(np.radians(gx["dec_gx"]))
    gx["sep_galex_arcsec"] = 3600.0 * np.hypot((gx["raj2000"] - gx["ra_gx"]) * cd, gx["dej2000"] - gx["dec_gx"])
    n_multi = (gx.groupby("source_id").size() > 1).sum()
    gx = gx.sort_values("sep_galex_arcsec").drop_duplicates("source_id").drop(columns=["ra_gx", "dec_gx"])
    print(f"GALEX AIS matches within 5\": {len(gx)} sources ({n_multi} with >1 detection; nearest kept) in {time.time() - t0:.0f}s")

    full = base.drop(columns=["ra_gx", "dec_gx"]).merge(gx, on="source_id", how="left")
    full["sin_i"] = np.sin(np.radians(full["inclination"]))
    full.to_csv(DATA_DIR / "gaia_dr4_wide_binaries_galex_master.csv", index=False)
    print(f"Saved master: {len(full)} rows; with NUV: {full['nuvmag'].notna().sum()}; with FUV: {full['fuvmag'].notna().sum()}")


if __name__ == "__main__":
    main()

"""
00_query_gaia_dr4_wide_binaries.py
Builds the parent sample from raw Gaia DR4 tables (no cached inputs).

Earlier versions of this project started from two scratch CSVs that were produced by
`SELECT TOP 25000 ...` queries without an ORDER BY clause, i.e. an arbitrary, unreproducible
subset of the archive. This script replaces them with the complete population:

  gaiadr4.nss_two_body_orbit  (Orbital / AstroSpectroSB1, P > 250 d, significance > 35,
                               inclination_error < 10 deg)
  x gaiadr4.all_source_rvs    (vbroad measured, 5000 <= rv_template_teff <= 9500 K, logg >= 4.0)
  x gaiadr4.all_source_astrometry, gaiadr4.all_source_photometry
  x gaiadr4.nss_masses        (LEFT JOIN: m1, m2 16th/84th percentiles)

Quality columns are fetched explicitly and are never filled with "clean" defaults downstream.
The ESAC TAP service cancels statements after ~60 s, so the orbit table is scanned on its own and the
other tables are joined through batched TAP uploads.

Output: data/gaia_dr4_wide_binaries_parent.csv
"""
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import pyvo
from astropy.table import Table

PROJ_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJ_DIR / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
BATCH = 5000

# Stage 1: every wide astrometric orbit (single-table scan, completes well inside the ~60 s TAP limit).
Q_ORBITS = """
SELECT o.source_id, o.solution_type, o.period, o.eccentricity, o.eccentricity_error,
       o.inclination, o.inclination_error, o.significance, o.gof
FROM gaiadr4.nss_two_body_orbit AS o
WHERE o.solution_type IN ('Orbital', 'AstroSpectroSB1')
  AND o.period > 250.0 AND o.significance > 35.0
  AND o.inclination IS NOT NULL AND o.inclination_error < 10.0
"""

# Stage 2: RVS line broadening and template parameters (uploaded in batches; joins over the full
# tables in one statement are cancelled by the server after ~60 s).
Q_RVS = """
SELECT u.source_id, r.vbroad, r.vbroad_error, r.vbroad_nb_transits, r.rv_template_teff,
       r.rv_template_logg, r.rv_template_fe_h, r.fraction_double_lined, r.rv_assumed_sb2
FROM TAP_UPLOAD.u AS u
JOIN gaiadr4.all_source_rvs AS r ON u.source_id = r.source_id
WHERE r.vbroad IS NOT NULL AND r.rv_template_teff >= 5000 AND r.rv_template_teff <= 9500
  AND r.rv_template_logg >= 4.0
"""

# Stage 3: astrometric quality, photometry and NSS masses for the RVS survivors.
Q_META = """
SELECT u.source_id, a.ra, a.dec, a.b AS gal_b, a.pmra, a.pmdec, a.ref_epoch, a.parallax,
       a.parallax_over_error, a.ruwe, a.ipd_gof_harmonic_amplitude, a.ipd_frac_multi_peak,
       a.astrometric_excess_noise,
       p.phot_g_mean_mag, p.phot_bp_mean_mag, p.phot_rp_mean_mag, p.bp_rp,
       m.m1, m.m2_lower, m.m2_upper
FROM TAP_UPLOAD.u AS u
JOIN gaiadr4.all_source_astrometry AS a ON u.source_id = a.source_id
JOIN gaiadr4.all_source_photometry AS p ON u.source_id = p.source_id
LEFT JOIN gaiadr4.nss_masses AS m ON u.source_id = m.source_id
"""


def run_async(query, uploads=None):
    for attempt in range(4):
        try:
            job = svc.submit_job(query, uploads=uploads, maxrec=5_000_000)
            job.run()
            while job.phase in ("QUEUED", "EXECUTING", "PENDING"):
                time.sleep(2)
            job.raise_if_error()
            out = job.fetch_result().to_table().to_pandas()
            job.delete()
            return out
        except Exception as exc:  # transient archive errors: retry with backoff
            print(f"    retry {attempt + 1}: {str(exc)[-160:]}", flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError("TAP query failed after 4 attempts")


def batched(ids, query):
    chunks = [ids[i:i + BATCH] for i in range(0, len(ids), BATCH)]

    def one(chunk):
        return run_async(query, uploads={"u": Table({"source_id": chunk})})

    with ThreadPoolExecutor(max_workers=6) as ex:
        parts = list(ex.map(one, chunks))
    return pd.concat(parts, ignore_index=True)


def main():
    t0 = time.time()
    orb = run_async(Q_ORBITS).drop_duplicates("source_id")
    print(f"Stage 1: {len(orb)} wide orbits ({time.time() - t0:.0f}s)", flush=True)
    rvs = batched(orb["source_id"].values, Q_RVS).drop_duplicates("source_id")
    print(f"Stage 2: {len(rvs)} with RVS vbroad, 5000-9500 K, logg >= 4 ({time.time() - t0:.0f}s)", flush=True)
    meta = batched(rvs["source_id"].values, Q_META).drop_duplicates("source_id")
    print(f"Stage 3: {len(meta)} with astrometry + photometry ({time.time() - t0:.0f}s)", flush=True)

    full = orb.merge(rvs, on="source_id").merge(meta, on="source_id")
    full = full.sort_values("source_id").reset_index(drop=True)
    out = DATA_DIR / "gaia_dr4_wide_binaries_parent.csv"
    full.to_csv(out, index=False)
    print(f"Saved {len(full)} wide binaries -> {out}")
    print(full.solution_type.value_counts().to_string())
    for c in ["ruwe", "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak", "astrometric_excess_noise",
              "m2_lower", "m2_upper", "fraction_double_lined"]:
        print(f"  missing {c}: {full[c].isna().sum()}")


if __name__ == "__main__":
    main()

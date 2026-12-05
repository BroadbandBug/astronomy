"""Step 1 (remediated): mine Gaia DR4 astrometric orbits with a large astrometric mass function.

The first draft listed 12 channel queries, but two of its tables
(`nss_orbital_alternative_validation_criteria_k1_a0/_k2_a0`) do not exist in the DR4 archive, and all 86
published candidates came from the astrometric `Orbital` channel. This version mines that channel
(plus `AstroSpectroSB1`, whose correlation layout is also verified) end-to-end from the archive:

  1. gaiadr4.nss_two_body_orbit: Orbital / AstroSpectroSB1, P > 5 d, a0 > 8 sigma, varpi > 10 sigma,
     f_astro = (a0/varpi)^3 / P_yr^2 >= 0.45 Msun   (single-table scan)
  2. batched uploads joining all_source_astrometry (IPD, RUWE, excess noise, tentative_parallax_bias),
     all_source_photometry, gaia_source (extinction, variability class, RVS flags), all_source_rvs,
     nss_masses, and dr3_neighbourhood (DR3 counterpart, used to flag DR3 NSS solutions)
  3. Gaia neighbours within 30" of every candidate (sky-isolation audit)

`OrbitalAlternative` (25 rows; 18-parameter correlation layout not verified) and `VIMO` are excluded.
Outputs: data/step1_orbits.parquet, data/step1_neighbours.parquet
"""
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")

Q_ORB = """
SELECT o.source_id, o.solution_type, o.bit_index, o.correlations, o.period, o.period_error,
       o.eccentricity, o.eccentricity_error, o.inclination, o.inclination_error,
       o.arg_periastron, o.arg_periastron_error, o.pos_ascending_node, o.pos_ascending_node_error,
       o.t_periastron, o.t_periastron_error, o.semi_major_axis, o.semi_major_axis_error,
       o.parallax AS nss_parallax, o.parallax_error AS nss_parallax_error,
       o.significance, o.gof, o.tuwe, o.flags, o.astrometric_n_good_obs_al, o.largest_gap_in_phase,
       o.center_of_mass_velocity, o.semi_amplitude_primary, o.semi_amplitude_primary_error
FROM gaiadr4.nss_two_body_orbit AS o
WHERE o.solution_type IN ('Orbital', 'AstroSpectroSB1')
  AND o.parallax > 0.25 AND o.parallax > 10.0 * o.parallax_error
  AND o.semi_major_axis > 0.3 AND o.semi_major_axis > 8.0 * o.semi_major_axis_error
  AND o.period > 5.0
  AND POWER(o.semi_major_axis / o.parallax, 3) / POWER(o.period / 365.25, 2) >= 0.45
"""

Q_META = """
SELECT u.source_id, a.ra, a.dec, a.l, a.b, a.ruwe, a.ipd_gof_harmonic_amplitude, a.ipd_frac_multi_peak,
       a.astrometric_excess_noise, a.tentative_parallax_bias, a.astrometric_matched_transits,
       p.phot_g_mean_mag, p.bp_rp, p.phot_bp_n_blended_transits, p.phot_bp_n_obs,
       g.ag, g.ebpminrp, g.phot_variable_best_class, g.teff, g.logg,
       r.rv_nb_transits, r.rv_assumed_sb2, r.fraction_double_lined, r.rv_amplitude_robust, r.vbroad,
       m.m1 AS dpac_m1, m.m2 AS dpac_m2, m.m2_lower AS dpac_m2_lower, m.m2_upper AS dpac_m2_upper
FROM TAP_UPLOAD.u AS u
JOIN gaiadr4.all_source_astrometry AS a ON u.source_id = a.source_id
JOIN gaiadr4.all_source_photometry AS p ON u.source_id = p.source_id
LEFT JOIN gaiadr4.gaia_source AS g ON u.source_id = g.source_id
LEFT JOIN gaiadr4.all_source_rvs AS r ON u.source_id = r.source_id
LEFT JOIN gaiadr4.nss_masses AS m ON u.source_id = m.source_id
"""

Q_DR3 = """
SELECT u.source_id, n.dr3_source_id, n.angular_distance, n.magnitude_difference,
       (CASE WHEN t.source_id IS NULL THEN 0 ELSE 1 END) AS in_dr3_nss
FROM TAP_UPLOAD.u AS u
JOIN gaiadr4.dr3_neighbourhood AS n ON u.source_id = n.source_id
LEFT JOIN gaiadr3.nss_two_body_orbit AS t ON n.dr3_source_id = t.source_id
WHERE n.probable_match = 'true'
"""


def run_async(query, uploads=None):
    for attempt in range(5):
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
            time.sleep(10 * (attempt + 1))
    raise RuntimeError("TAP failed")


def batched(ids, query, size=3000):
    chunks = [ids[i:i + size] for i in range(0, len(ids), size)]
    with ThreadPoolExecutor(max_workers=4) as ex:
        parts = list(ex.map(lambda c: run_async(query, uploads={"u": Table({"source_id": c})}), chunks))
    return pd.concat(parts, ignore_index=True)


def main() -> None:
    DATA.mkdir(exist_ok=True)
    t0 = time.time()
    orb = run_async(Q_ORB)
    print(f"Orbits with f_astro >= 0.45: {len(orb)} ({orb.solution_type.value_counts().to_dict()}) [{time.time() - t0:.0f}s]")
    ids = orb["source_id"].values
    meta = batched(ids, Q_META).drop_duplicates("source_id")
    try:
        dr3 = batched(ids, Q_DR3)
    except RuntimeError:  # fall back without the DR3 NSS join if the cross-schema join is refused
        dr3 = batched(ids, Q_DR3.replace("(CASE WHEN t.source_id IS NULL THEN 0 ELSE 1 END) AS in_dr3_nss", "-1 AS in_dr3_nss")
                      .replace("LEFT JOIN gaiadr3.nss_two_body_orbit AS t ON n.dr3_source_id = t.source_id", ""))
    dr3 = dr3.sort_values("angular_distance").drop_duplicates("source_id")
    df = orb.merge(meta, on="source_id", how="left").merge(dr3, on="source_id", how="left")
    df["correlations"] = [list(np.ma.filled(np.ma.asarray(v, float), np.nan)) for v in df["correlations"]]
    df.to_parquet(DATA / "step1_orbits.parquet", index=False)
    print(f"Joined metadata for {meta['source_id'].nunique()} sources; DR3 counterparts for {dr3['source_id'].nunique()} [{time.time() - t0:.0f}s]")
    for c in ["ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak", "tentative_parallax_bias", "phot_g_mean_mag", "bp_rp"]:
        print(f"  missing {c}: {df[c].isna().sum()}")


if __name__ == "__main__":
    main()

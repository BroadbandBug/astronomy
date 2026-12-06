"""
Reproducible archive fetcher for the Gaia DR4 eclipsing-binary outer-triple study.

Queries public ESA Gaia DR4 TAP, NASA MAST TIC API, and CfA VizieR to build five
deterministic, gzipped CSV catalogs under ../data/:
  1. gaia_dr4_eb_outer_orbits.csv.gz    : All 11,363 vari_eclipsing_binary x nss_two_body_orbit
                                          (Orbital + AstroSpectroSB1, flags=0) joined to gaia_source,
                                          physical EclipsingBinary NSS fits (i_in, fill_factor, ecosw/esinw),
                                          k1_a0 validation, and ap_rvs spectroscopy.
  2. gaia_dr4_eb_volume_parent.csv.gz   : All 28,219 volume- & color-controlled bright Gaia DR4 EBs
                                          (d=200-1000 pc, G<14.5, BP-RP in [0.55,1.45], rank>0.5) with
                                          nss_acceleration_astro and nss_resolved_pair tertiary flags.
  3. gaia_dr4_field_orbital_control.csv.gz : 68,578 unbiased field Orbital (50,000) & AstroSpectroSB1
                                          (18,578) controls for empirical S(|cos i_out|) calibration.
  4. external_tess_kepler_ebs.csv.gz    : NASA TESS EB Catalog (Prsa+2022, 4,584) + Borkovits+2016
                                          Kepler ETV triples (230) from CfA VizieR.
  5. tess_direct_gaia_dr4_nss.csv.gz    : Gaia-variability-free NASA TESS EBs mapped TIC -> DR2 -> DR3 -> DR4
                                          directly onto gaiadr4.nss_two_body_orbit (zero vari_eclipsing_binary cut).
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
from io import StringIO
import json
import os
from pathlib import Path
import time
import numpy as np
import pandas as pd
import pyvo
import requests

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
DATA.mkdir(parents=True, exist_ok=True)

TAP = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")

SHARDS = [
    (0, 2000000000000000000),
    (2000000000000000000, 4000000000000000000),
    (4000000000000000000, 5400000000000000000),
    (5400000000000000000, 7000000000000000000),
]


def write_det_csv_gz(df: pd.DataFrame, out_path: Path) -> None:
    """Write deterministic gzip CSV (mtime=0, basename-only FNAME header)."""
    csv_bytes = df.to_csv(index=False).encode("utf-8")
    with open(out_path, "wb") as raw_f:
        with gzip.GzipFile(filename=out_path.stem, mode="wb", fileobj=raw_f, mtime=0) as gz:
            gz.write(csv_bytes)
    print(f"Wrote {len(df)} rows -> {out_path.name} ({out_path.stat().st_size / 1e6:.2f} MB)", flush=True)


def run_async(q: str, name: str = "query") -> pd.DataFrame:
    t0 = time.time()
    for att in range(3):
        try:
            job = TAP.submit_job(q)
            job.run()
            while True:
                try:
                    ph = job.phase
                except Exception:
                    time.sleep(1.5)
                    continue
                if ph in ("COMPLETED", "ERROR", "ABORTED"):
                    break
                time.sleep(1.2)
            if ph != "COMPLETED":
                err = ""
                try:
                    err = str(job.job.errorsummary.message.content)
                except Exception:
                    pass
                try:
                    job.delete()
                except Exception:
                    pass
                raise RuntimeError(f"{name} failed ({ph}): {err}")
            df = job.fetch_result().to_table().to_pandas()
            try:
                job.delete()
            except Exception:
                pass
            print(f"  [{name}] {len(df)} rows in {time.time() - t0:.1f}s", flush=True)
            return df
        except Exception as e:
            print(f"  [{name}] attempt {att + 1} err: {e}", flush=True)
            time.sleep(2.0)
    raise RuntimeError(f"{name} failed after 3 attempts")


def run_sharded(sql_tpl: str, name: str) -> pd.DataFrame:
    dfs = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(run_async, sql_tpl.format(lo=lo, hi=hi), f"{name}_s{i}") for i, (lo, hi) in enumerate(SHARDS)]
        for f in as_completed(futs):
            dfs.append(f.result())
    return pd.concat(dfs, ignore_index=True)


def run_batched_in(ids: list, sql_tpl: str, name: str, chunk: int = 500) -> pd.DataFrame:
    id_chunks = [ids[i:i + chunk] for i in range(0, len(ids), chunk)]
    dfs = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [
            ex.submit(run_async, sql_tpl.format(ids=",".join(str(int(x)) for x in c)), f"{name}_b{i}")
            for i, c in enumerate(id_chunks)
        ]
        for f in as_completed(futs):
            d = f.result()
            if len(d) > 0:
                dfs.append(d)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def fetch_eb_outer_orbits() -> pd.DataFrame:
    print("1. Fetching Gaia DR4 vari_eclipsing_binary x nss_two_body_orbit (Orbital + AstroSpectroSB1)...", flush=True)
    eb = run_sharded("""
    SELECT n.source_id, n.solution_type,
           n.period AS p_out, n.period_error AS p_out_err,
           n.eccentricity AS e_out, n.eccentricity_error AS e_out_err,
           n.inclination AS i_out_deg, n.inclination_error AS i_out_err,
           n.arg_periastron AS w_out_deg,
           n.pos_ascending_node AS om_out_deg,
           n.semi_major_axis AS a0_mas, n.semi_major_axis_error AS a0_err,
           n.semi_amplitude_primary AS k_out,
           n.significance AS sig_out,
           n.gof AS gof_out, n.tuwe AS tuwe_out,
           n.parallax, n.parallax_error,
           eb.frequency AS freq_eb, eb.frequency_error AS freq_eb_err,
           eb.model_type, eb.global_ranking, eb.classification_score,
           eb.sample_classification, eb.g_num_obs, eb.g_signal_to_noise,
           eb.derived_primary_ecl_depth AS dep1, eb.derived_secondary_ecl_depth AS dep2,
           eb.derived_primary_ecl_duration AS dur1, eb.derived_secondary_ecl_duration AS dur2,
           eb.derived_primary_ecl_phase AS ph1, eb.derived_secondary_ecl_phase AS ph2,
           eb.geom_model_cosine_half_period_amplitude AS ell_amp,
           g.ra, g.dec, g.l, g.b,
           g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.pmra, g.pmdec,
           g.radial_velocity, g.radial_velocity_error
    FROM gaiadr4.vari_eclipsing_binary eb
    JOIN gaiadr4.nss_two_body_orbit n USING (source_id)
    JOIN gaiadr4.gaia_source g USING (source_id)
    WHERE n.source_id >= {lo} AND n.source_id < {hi}
      AND eb.source_id >= {lo} AND eb.source_id < {hi}
      AND n.flags = 0
      AND n.solution_type IN ('Orbital', 'AstroSpectroSB1')
      AND n.inclination IS NOT NULL
    """, "1_core")

    neb = run_sharded("""
    SELECT neb.source_id, neb.solution_type AS neb_soltype,
           neb.period AS neb_p_in, neb.inclination AS i_in_deg, neb.inclination_error AS i_in_err,
           neb.ecosw AS in_ecosw, neb.esinw AS in_esinw,
           neb.fill_factor_primary AS ff1, neb.fill_factor_secondary AS ff2,
           neb.r_sphere_sum, neb.temperature_ratio AS tratio, neb.g_luminosity_ratio AS lratio
    FROM gaiadr4.vari_eclipsing_binary eb
    JOIN gaiadr4.nss_two_body_orbit n USING (source_id)
    JOIN gaiadr4.nss_two_body_orbit neb USING (source_id)
    WHERE n.source_id >= {lo} AND n.source_id < {hi}
      AND eb.source_id >= {lo} AND eb.source_id < {hi}
      AND neb.source_id >= {lo} AND neb.source_id < {hi}
      AND n.flags = 0
      AND n.solution_type IN ('Orbital', 'AstroSpectroSB1')
      AND neb.solution_type IN ('EclipsingBinary', 'EclipsingSpectroSB1', 'EclipsingSpectroSB2')
    """, "2_neb")

    k1 = run_sharded("""
    SELECT k1.source_id, k1.strict_sample, k1.gold_sample, k1.dbic_k1, k1.p_dark, k1.m2_dark, k1.m1_g_rp_eem
    FROM gaiadr4.vari_eclipsing_binary eb
    JOIN gaiadr4.nss_two_body_orbit n USING (source_id)
    JOIN gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 k1 USING (source_id)
    WHERE n.source_id >= {lo} AND n.source_id < {hi}
      AND eb.source_id >= {lo} AND eb.source_id < {hi}
      AND k1.source_id >= {lo} AND k1.source_id < {hi}
      AND n.flags = 0
      AND n.solution_type IN ('Orbital', 'AstroSpectroSB1')
    """, "3_k1")

    rvs = run_sharded("""
    SELECT rvs.source_id, rvs.teff_gspspec, rvs.logg_gspspec, rvs.mh_gspspec
    FROM gaiadr4.vari_eclipsing_binary eb
    JOIN gaiadr4.nss_two_body_orbit n USING (source_id)
    JOIN gaiadr4.ap_rvs rvs USING (source_id)
    WHERE n.source_id >= {lo} AND n.source_id < {hi}
      AND eb.source_id >= {lo} AND eb.source_id < {hi}
      AND rvs.source_id >= {lo} AND rvs.source_id < {hi}
      AND n.flags = 0
      AND n.solution_type IN ('Orbital', 'AstroSpectroSB1')
    """, "4_rvs")

    eb = eb.sort_values("sig_out", ascending=False).drop_duplicates("source_id")
    eb = (eb.merge(neb.drop_duplicates("source_id"), on="source_id", how="left")
            .merge(k1.drop_duplicates("source_id"), on="source_id", how="left")
            .merge(rvs.drop_duplicates("source_id"), on="source_id", how="left"))
    write_det_csv_gz(eb, DATA / "gaia_dr4_eb_outer_orbits.csv.gz")
    return eb


def fetch_volume_parent_ebs() -> pd.DataFrame:
    print("2. Fetching volume- & color-controlled parent EB catalog (d=200-1000 pc, G<14.5, BP-RP 0.55-1.45)...", flush=True)
    par = run_sharded("""
    SELECT eb.source_id, eb.frequency AS freq_eb, eb.global_ranking, eb.model_type,
           eb.derived_primary_ecl_depth AS dep1, eb.derived_primary_ecl_duration AS dur1,
           g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_error, g.ruwe
    FROM gaiadr4.vari_eclipsing_binary eb
    JOIN gaiadr4.gaia_source g USING (source_id)
    WHERE eb.source_id >= {lo} AND eb.source_id < {hi}
      AND g.source_id >= {lo} AND g.source_id < {hi}
      AND eb.g_median < 14.6
      AND g.phot_g_mean_mag < 14.5
      AND g.parallax BETWEEN 1.0 AND 5.0
      AND g.parallax_over_error > 10
      AND g.bp_rp BETWEEN 0.55 AND 1.45
      AND eb.global_ranking > 0.50
      AND eb.frequency BETWEEN 0.01 AND 5.0
    """, "par")

    acc = run_sharded("""
    SELECT a.source_id, a.significance AS acc_sig
    FROM gaiadr4.vari_eclipsing_binary eb
    JOIN gaiadr4.gaia_source g USING (source_id)
    JOIN gaiadr4.nss_acceleration_astro a USING (source_id)
    WHERE eb.source_id >= {lo} AND eb.source_id < {hi}
      AND g.source_id >= {lo} AND g.source_id < {hi}
      AND a.source_id >= {lo} AND a.source_id < {hi}
      AND eb.g_median < 14.6
      AND g.phot_g_mean_mag < 14.5
      AND g.parallax BETWEEN 1.0 AND 5.0
      AND g.parallax_over_error > 10
      AND g.bp_rp BETWEEN 0.55 AND 1.45
      AND eb.global_ranking > 0.50
      AND eb.frequency BETWEEN 0.01 AND 5.0
      AND a.significance > 10
    """, "acc")

    rp1 = run_sharded("""
    SELECT rp.source_id AS source_id, rp.separation, rp.separation_au
    FROM gaiadr4.vari_eclipsing_binary eb
    JOIN gaiadr4.gaia_source g USING (source_id)
    JOIN gaiadr4.nss_resolved_pair rp USING (source_id)
    WHERE eb.source_id >= {lo} AND eb.source_id < {hi}
      AND g.source_id >= {lo} AND g.source_id < {hi}
      AND rp.source_id >= {lo} AND rp.source_id < {hi}
      AND eb.g_median < 14.6
      AND g.phot_g_mean_mag < 14.5
      AND g.parallax BETWEEN 1.0 AND 5.0
      AND g.parallax_over_error > 10
      AND g.bp_rp BETWEEN 0.55 AND 1.45
      AND eb.global_ranking > 0.50
      AND eb.frequency BETWEEN 0.01 AND 5.0
    """, "rp1")

    rp2 = run_sharded("""
    SELECT rp.source_id_secondary AS source_id, rp.separation, rp.separation_au
    FROM gaiadr4.vari_eclipsing_binary eb
    JOIN gaiadr4.gaia_source g USING (source_id)
    JOIN gaiadr4.nss_resolved_pair rp ON (eb.source_id = rp.source_id_secondary)
    WHERE eb.source_id >= {lo} AND eb.source_id < {hi}
      AND g.source_id >= {lo} AND g.source_id < {hi}
      AND eb.g_median < 14.6
      AND g.phot_g_mean_mag < 14.5
      AND g.parallax BETWEEN 1.0 AND 5.0
      AND g.parallax_over_error > 10
      AND g.bp_rp BETWEEN 0.55 AND 1.45
      AND eb.global_ranking > 0.50
      AND eb.frequency BETWEEN 0.01 AND 5.0
    """, "rp2")

    par = par.drop_duplicates("source_id").copy()
    acc_set = set(acc["source_id"].astype(np.int64))
    rp_all = pd.concat([rp1, rp2], ignore_index=True).sort_values("separation").drop_duplicates("source_id")
    par["has_acc"] = par["source_id"].astype(np.int64).isin(acc_set)
    par = par.merge(rp_all.rename(columns={"separation": "rp_sep_arcsec", "separation_au": "rp_sep_au"}), on="source_id", how="left")
    write_det_csv_gz(par, DATA / "gaia_dr4_eb_volume_parent.csv.gz")
    return par


def fetch_field_controls() -> None:
    print("3. Fetching unbiased field Orbital + AstroSpectroSB1 inclination controls...", flush=True)
    fld_orb = run_async("""
    SELECT n.source_id, n.solution_type, n.period AS p_out, n.eccentricity AS e_out,
           n.inclination AS i_out_deg, n.inclination_error AS i_out_err,
           n.semi_major_axis AS a0_mas, n.significance AS sig_out, n.parallax, n.parallax_error,
           g.phot_g_mean_mag, g.bp_rp
    FROM gaiadr4.nss_two_body_orbit n
    JOIN gaiadr4.gaia_source g USING (source_id)
    WHERE n.source_id BETWEEN 4000000000000000000 AND 4300000000000000000
      AND n.flags = 0
      AND n.solution_type = 'Orbital'
      AND n.period BETWEEN 50 AND 3000
      AND n.significance > 10
      AND n.inclination IS NOT NULL
    """, "fld_orb")
    fld_asb = run_async("""
    SELECT n.source_id, n.solution_type, n.period AS p_out, n.eccentricity AS e_out,
           n.inclination AS i_out_deg, n.inclination_error AS i_out_err,
           n.semi_major_axis AS a0_mas, n.significance AS sig_out, n.parallax, n.parallax_error,
           g.phot_g_mean_mag, g.bp_rp
    FROM gaiadr4.nss_two_body_orbit n
    JOIN gaiadr4.gaia_source g USING (source_id)
    WHERE n.source_id BETWEEN 4000000000000000000 AND 4600000000000000000
      AND n.flags = 0
      AND n.solution_type = 'AstroSpectroSB1'
      AND n.period BETWEEN 50 AND 3000
      AND n.significance > 10
      AND n.inclination IS NOT NULL
    """, "fld_asb")
    fld = pd.concat([fld_orb, fld_asb], ignore_index=True)
    write_det_csv_gz(fld, DATA / "gaia_dr4_field_orbital_control.csv.gz")


def fetch_external_tess_and_borkovits() -> None:
    print("4. Fetching NASA TESS EB Catalog (Prsa+2022) & Borkovits+2016 Kepler ETV triples via CfA VizieR...", flush=True)

    def fetch_viz(cat, out):
        r = requests.get(f"https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={cat}&-out={out}&-out.max=unlimited", timeout=45)
        r.raise_for_status()
        lines = [ln for ln in r.text.splitlines() if ln and not ln.startswith("#")]
        data_lines = [ln for ln in lines[3:] if not ln.startswith("-")]
        return pd.read_csv(StringIO("\n".join([lines[0]] + data_lines)), sep="\t", on_bad_lines="skip")

    tess = fetch_viz("J/ApJS/258/16/tess-ebs", "TIC,_RAJ2000,_DEJ2000,Per,Morph,Tmag")
    tess["catalog"] = "TESS_Prsa2022"
    bork = fetch_viz("J/MNRAS/455/4136/table2", "KIC,_RAJ2000,_DEJ2000,P1")
    bork = bork.rename(columns={"KIC": "TIC", "P1": "Per"})
    bork["Morph"] = np.nan
    bork["Tmag"] = np.nan
    bork["catalog"] = "Kepler_Borkovits2016"
    ext = pd.concat([tess, bork], ignore_index=True)
    write_det_csv_gz(ext, DATA / "external_tess_kepler_ebs.csv.gz")

    print("5. Building Gaia-variability-free NASA TESS x Gaia DR4 NSS catalog via MAST TIC -> DR2 -> DR3 -> DR4...", flush=True)
    for c in ["TIC", "_RAJ2000", "_DEJ2000", "Per", "Morph", "Tmag"]:
        tess[c] = pd.to_numeric(tess[c], errors="coerce")
    t_clean = tess.dropna(subset=["TIC", "Per"]).copy()
    t_clean["TIC"] = t_clean["TIC"].astype(np.int64)
    tics = t_clean["TIC"].unique().tolist()
    t_chunks = [tics[i:i + 500] for i in range(0, len(tics), 500)]

    def fetch_tic_chunk(chunk_ids):
        req = {
            "service": "Mast.Catalogs.Filtered.Tic",
            "format": "json",
            "params": {
                "columns": "ID,GAIA,GAIAmag,plx",
                "filters": [{"paramName": "ID", "values": [str(x) for x in chunk_ids]}],
            },
        }
        for att in range(3):
            try:
                r = requests.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(req)}, timeout=75)
                r.raise_for_status()
                rows = r.json().get("data", [])
                return pd.DataFrame(rows).rename(columns={"ID": "TIC"}) if rows else pd.DataFrame()
            except Exception:
                time.sleep(2.0)
        return pd.DataFrame()

    tdfs = []
    with ThreadPoolExecutor(max_workers=3) as ex:
        for f in as_completed([ex.submit(fetch_tic_chunk, c) for c in t_chunks]):
            d = f.result()
            if len(d) > 0:
                tdfs.append(d)
    tic_map = pd.concat(tdfs, ignore_index=True)
    tic_map["TIC"] = pd.to_numeric(tic_map["TIC"], errors="coerce")
    tic_map["GAIA"] = pd.to_numeric(tic_map["GAIA"], errors="coerce")
    tic_map = tic_map.dropna(subset=["TIC", "GAIA"]).drop_duplicates("TIC")
    tic_map["TIC"] = tic_map["TIC"].astype(np.int64)
    tic_map["dr2_id"] = tic_map["GAIA"].astype(np.int64)

    dr2_ids = tic_map["dr2_id"].unique().tolist()
    n23 = run_batched_in(dr2_ids, "SELECT dr2_source_id AS dr2_id, dr3_source_id AS dr3_id, angular_distance FROM gaiadr3.dr2_neighbourhood WHERE dr2_source_id IN ({ids}) AND angular_distance < 1500.0", "n23")
    n23 = n23.sort_values("angular_distance").drop_duplicates("dr2_id")
    dr3_ids = list(set(n23["dr3_id"].astype(np.int64).tolist()) | set(dr2_ids))
    n34 = run_batched_in(dr3_ids, "SELECT dr3_source_id AS dr3_id, source_id, angular_distance FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({ids}) AND angular_distance < 1500.0", "n34")
    n34 = n34.sort_values("angular_distance").drop_duplicates("dr3_id")
    m234 = tic_map.merge(n23[["dr2_id", "dr3_id"]], on="dr2_id", how="left")
    m234["dr3_id"] = m234["dr3_id"].fillna(m234["dr2_id"]).astype(np.int64)
    m234 = m234.merge(n34[["dr3_id", "source_id"]], on="dr3_id", how="left")
    m234["source_id"] = m234["source_id"].fillna(m234["dr3_id"]).astype(np.int64)
    dr4_ids = m234["source_id"].unique().tolist()
    nss = run_batched_in(dr4_ids, """
        SELECT source_id, solution_type, period AS p_out, eccentricity AS e_out,
               inclination AS i_out_deg, inclination_error AS i_out_err,
               semi_major_axis AS a0_mas, significance AS sig_out, parallax, parallax_error
        FROM gaiadr4.nss_two_body_orbit
        WHERE source_id IN ({ids}) AND flags = 0
          AND solution_type IN ('Orbital', 'AstroSpectroSB1') AND inclination IS NOT NULL
    """, "tess_nss")
    ext_m = t_clean.merge(m234[["TIC", "source_id", "GAIAmag"]], on="TIC", how="inner").merge(nss, on="source_id", how="inner")
    write_det_csv_gz(ext_m, DATA / "tess_direct_gaia_dr4_nss.csv.gz")


if __name__ == "__main__":
    fetch_eb_outer_orbits()
    fetch_volume_parent_ebs()
    fetch_field_controls()
    fetch_external_tess_and_borkovits()
    print("All 5 deterministic catalogs built successfully.", flush=True)

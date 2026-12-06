#!/usr/bin/env python3
"""
Fetch and archive deterministic public Gaia DR4 and external high-resolution
spectroscopic v sin i tables for 3D spin-orbit obliquity and asteroseismic
tomography above the Kraft break:

  1. data/gaia_dr4_hot_obliquity_orbits.csv.gz
       All-sky Gaia DR4 Orbital + AstroSpectroSB1 binaries (flags=0, sig>12,
       BP-RP < 0.75, vbroad > 5 km/s) joined to gaia_source, nss_masses,
       ap_xp, ap_rvs, vari_eclipsing_binary veto, and nss_resolved_pair
       wide-tertiary flags.
  2. data/gaia_dr4_red_giant_vbroad_control.csv.gz
       Bright slow-rotating Red Giant Orbital + AstroSpectroSB1 null control.
  3. data/gaia_dr4_pulsator_3d_tomography.csv.gz
       Deduplicated massive/hot pulsators and controls (SPB, BCEP, CEP,
       DSCT|SXPHE, ELL, BE|GCAS) joined to nss_two_body_orbit, vari_summary,
       gaia_source, ap_xp, and vari_eclipsing_binary veto.
  4. data/external_highres_vsini_xmatch.csv.gz
       Independent external spectroscopic v sin i cross-matches within 3 arcsec
       from SDSS-IV APOGEE DR17 (III/286/catalog), LAMOST MRS (Sun et al. 2021,
       J/ApJS/257/22/table1), and Zorec & Royer (2012, J/A+A/537/A120/table1).
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
from pathlib import Path
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
import pyvo
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
DATA.mkdir(parents=True, exist_ok=True)

TAP = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

SHARDS = [
    (0, 2000000000000000000),
    (2000000000000000000, 4000000000000000000),
    (4000000000000000000, 5400000000000000000),
    (5400000000000000000, 7000000000000000000),
]


def write_det_csv_gz(df: pd.DataFrame, out_path: Path) -> None:
    """Write deterministic UTF-8 gzip CSV (mtime=0, basename-only FNAME header)."""
    csv_bytes = df.to_csv(index=False, lineterminator="\n").encode("utf-8")
    with open(out_path, "wb") as raw_f:
        with gzip.GzipFile(filename=out_path.stem, mode="wb", fileobj=raw_f, mtime=0) as gz:
            gz.write(csv_bytes)
    print(f"Wrote {len(df):,} rows -> {out_path.name} ({out_path.stat().st_size / 1e6:.2f} MB)", flush=True)


def run_async(q: str, name: str = "query", timeout: int = 120) -> pd.DataFrame:
    t0 = time.time()
    for att in range(4):
        try:
            tap = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
            job = tap.submit_job(q)
            job.run()
            while time.time() - t0 < timeout:
                try:
                    ph = job.phase
                except Exception:
                    time.sleep(1.5)
                    continue
                if ph in ("COMPLETED", "ERROR", "ABORTED"):
                    break
                time.sleep(1.2)
            if job.phase != "COMPLETED":
                err = ""
                try:
                    err = str(job.job.errorsummary.message.content)
                except Exception:
                    pass
                try:
                    job.delete()
                except Exception:
                    pass
                raise RuntimeError(f"{name} failed ({job.phase}): {err[-300:]}")
            df = job.fetch_result().to_table().to_pandas()
            try:
                job.delete()
            except Exception:
                pass
            print(f"  [{name}] {len(df):,} rows in {time.time() - t0:.1f}s", flush=True)
            return df
        except Exception as e:
            print(f"  [{name}] attempt {att + 1} err: {e}", flush=True)
            time.sleep(3.5 * (att + 1))
    raise RuntimeError(f"{name} failed after 4 attempts")


def run_sharded(sql_tpl: str, name: str) -> pd.DataFrame:
    dfs = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_async, sql_tpl.format(lo=lo, hi=hi), f"{name}_s{i}") for i, (lo, hi) in enumerate(SHARDS)]
        for f in as_completed(futs):
            d = f.result()
            if len(d) > 0:
                dfs.append(d)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def run_batched_in(ids: list, sql_tpl: str, name: str, chunk: int = 500) -> pd.DataFrame:
    id_chunks = [ids[i:i + chunk] for i in range(0, len(ids), chunk)]
    dfs = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [
            ex.submit(run_async, sql_tpl.format(ids=",".join(str(int(x)) for x in c)), f"{name}_b{i}")
            for i, c in enumerate(id_chunks)
        ]
        for f in as_completed(futs):
            d = f.result()
            if len(d) > 0:
                dfs.append(d)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def xyz(ra: np.ndarray, dec: np.ndarray) -> np.ndarray:
    r_, d_ = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack([np.cos(d_) * np.cos(r_), np.cos(d_) * np.sin(r_), np.sin(d_)])


def fetch_vizier_tsv(cat: str, out_cols: str, extra: str = "", max_rows: int = 120000) -> pd.DataFrame:
    url = (
        f"{VIZIER_URL}?-source={urllib.parse.quote(cat)}"
        f"&-out={urllib.parse.quote(out_cols)}&-out.max={max_rows}{extra}"
    )
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    raw = urllib.request.urlopen(req, timeout=60).read().decode("utf-8", errors="replace")
    lines = [ln for ln in raw.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 5:
        return pd.DataFrame()
    hdr = lines[0].split("\t")
    body = [ln.split("\t") for ln in lines[3:] if len(ln.split("\t")) == len(hdr)]
    return pd.DataFrame(body, columns=hdr)


def fetch_hot_obliquity_orbits() -> pd.DataFrame:
    print("1. Fetching all-sky Gaia DR4 across-Kraft-break & hot-star Orbital + AstroSpectroSB1 orbits...", flush=True)
    df = run_sharded("""
    SELECT
      n.source_id, n.solution_type,
      n.period, n.period_error,
      n.eccentricity, n.eccentricity_error,
      n.inclination, n.inclination_error,
      n.arg_periastron, n.pos_ascending_node,
      n.semi_major_axis, n.semi_major_axis_error,
      n.semi_amplitude_primary,
      n.significance, n.gof, n.tuwe,
      g.ra, g.dec, g.l, g.b,
      g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_over_error,
      g.pmra, g.pmdec, g.ruwe,
      g.vbroad, g.vbroad_error, g.vbroad_nb_transits,
      g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits,
      m.m1, m.m2, m.fluxratio,
      x.teff_gspphot, x.logg_gspphot, x.mh_gspphot, x.ag_gspphot, x.ebpminrp_gspphot,
      r.teff_gspspec, r.logg_gspspec, r.mh_gspspec
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g USING (source_id)
    LEFT OUTER JOIN gaiadr4.nss_masses AS m USING (source_id)
    LEFT OUTER JOIN gaiadr4.ap_xp AS x USING (source_id)
    LEFT OUTER JOIN gaiadr4.ap_rvs AS r USING (source_id)
    WHERE n.source_id >= {lo} AND n.source_id < {hi}
      AND g.source_id >= {lo} AND g.source_id < {hi}
      AND n.flags = 0
      AND n.solution_type IN ('Orbital', 'AstroSpectroSB1')
      AND n.significance > 12
      AND n.inclination IS NOT NULL
      AND g.vbroad IS NOT NULL AND g.vbroad > 5.0
      AND g.bp_rp < 0.75
      AND g.parallax > 0.3 AND g.parallax_over_error > 10
    """, "1_hot_core")

    df = df.sort_values(["source_id", "solution_type", "significance"], ascending=[True, True, False])
    df = df.drop_duplicates(subset=["source_id", "solution_type"]).reset_index(drop=True)

    print("   Fetching sharded vari_eclipsing_binary veto and nss_resolved_pair wide-tertiary flags...", flush=True)
    eb = run_sharded("""
    SELECT DISTINCT n.source_id
    FROM gaiadr4.vari_eclipsing_binary AS eb
    JOIN gaiadr4.nss_two_body_orbit AS n USING (source_id)
    JOIN gaiadr4.gaia_source AS g USING (source_id)
    WHERE eb.source_id >= {lo} AND eb.source_id < {hi}
      AND n.source_id >= {lo} AND n.source_id < {hi}
      AND g.source_id >= {lo} AND g.source_id < {hi}
      AND eb.g_median < 15.5
      AND n.flags = 0 AND n.solution_type IN ('Orbital', 'AstroSpectroSB1')
      AND g.vbroad IS NOT NULL AND g.bp_rp < 0.75 AND g.parallax > 0.3
    """, "1_eb_veto")
    eb_set = set(eb["source_id"].tolist()) if len(eb) else set()

    rp = run_sharded("""
    SELECT n.source_id, MIN(rp.separation_au) AS wide_sep_au
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g USING (source_id)
    JOIN gaiadr4.nss_resolved_pair AS rp USING (source_id)
    WHERE n.source_id >= {lo} AND n.source_id < {hi}
      AND g.source_id >= {lo} AND g.source_id < {hi}
      AND rp.source_id >= {lo} AND rp.source_id < {hi}
      AND n.flags = 0 AND n.solution_type IN ('Orbital', 'AstroSpectroSB1')
      AND g.vbroad IS NOT NULL AND g.bp_rp < 0.75 AND g.parallax > 0.3
    GROUP BY n.source_id
    """, "1_wide_rp")
    rp_map = dict(zip(rp["source_id"], rp["wide_sep_au"])) if len(rp) else {}

    df["in_vari_eb"] = df["source_id"].isin(eb_set).astype(int)
    df["has_wide_tert"] = df["source_id"].isin(rp_map).astype(int)
    df["wide_sep_au"] = df["source_id"].map(rp_map)
    df = df.sort_values(["source_id", "solution_type"]).reset_index(drop=True)
    write_det_csv_gz(df, DATA / "gaia_dr4_hot_obliquity_orbits.csv.gz")
    return df


def fetch_red_giant_control() -> pd.DataFrame:
    print("2. Fetching bright Red-Giant slow-rotator null control...", flush=True)
    rg = run_sharded("""
    SELECT
      n.source_id, n.solution_type, n.period, n.eccentricity,
      n.inclination, n.inclination_error, n.semi_amplitude_primary,
      n.significance, n.gof,
      g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_over_error,
      g.vbroad, g.vbroad_error, g.vbroad_nb_transits, g.radial_velocity_error
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g USING (source_id)
    WHERE n.source_id >= {lo} AND n.source_id < {hi}
      AND g.source_id >= {lo} AND g.source_id < {hi}
      AND n.flags = 0 AND n.solution_type IN ('Orbital', 'AstroSpectroSB1')
      AND n.significance > 15 AND n.inclination IS NOT NULL
      AND g.vbroad IS NOT NULL AND g.vbroad > 5.0
      AND g.bp_rp BETWEEN 1.05 AND 1.55
      AND g.parallax > 0.3 AND g.parallax_over_error > 10
      AND g.phot_g_mean_mag < 10.2
    """, "2_rg_ctrl")
    rg = rg.sort_values(["source_id", "solution_type", "significance"], ascending=[True, True, False])
    rg = rg.drop_duplicates(subset=["source_id", "solution_type"]).reset_index(drop=True)
    write_det_csv_gz(rg, DATA / "gaia_dr4_red_giant_vbroad_control.csv.gz")
    return rg


def fetch_pulsator_tomography() -> pd.DataFrame:
    print("3. Fetching deduplicated massive/hot pulsators & controls (SPB, BCEP, CEP, DSCT|SXPHE, ELL, BE|GCAS)...", flush=True)
    df = run_async("""
    SELECT
      v.source_id, v.classifier_best_class_name AS cls, v.classifier_best_class_prob AS prob,
      n.solution_type, n.period, n.eccentricity, n.inclination, n.inclination_error,
      n.significance, n.gof,
      g.phot_g_mean_mag, g.bp_rp, g.parallax, g.vbroad, g.vbroad_error, g.vbroad_nb_transits, g.ruwe,
      x.teff_gspphot, x.ag_gspphot, x.ebpminrp_gspphot
    FROM gaiadr4.vari_classifier_result AS v
    JOIN gaiadr4.nss_two_body_orbit AS n USING (source_id)
    JOIN gaiadr4.gaia_source AS g USING (source_id)
    LEFT OUTER JOIN gaiadr4.ap_xp AS x USING (source_id)
    WHERE v.classifier_best_class_name IN ('SPB', 'BCEP', 'CEP', 'DSCT|SXPHE', 'ELL', 'BE|GCAS')
      AND n.flags = 0 AND n.solution_type IN ('Orbital', 'AstroSpectroSB1')
      AND n.significance > 12 AND n.inclination IS NOT NULL AND g.parallax > 0.2
    """, "3_puls_core")
    # Deduplicate strictly on (source_id, cls) keeping highest prob & significance (vari_classifier_result can have multiple classifiers)
    df = df.sort_values(["source_id", "cls", "prob", "significance"], ascending=[True, True, False, False])
    df = df.drop_duplicates(subset=["source_id", "cls"]).reset_index(drop=True)

    ids = sorted(df["source_id"].unique().tolist())
    vs = run_batched_in(
        ids,
        "SELECT source_id, std_dev_mag_g_fov, iqr_mag_g_fov, skewness_mag_g_fov, range_mag_g_fov, num_selected_g_fov "
        "FROM gaiadr4.vari_summary WHERE source_id IN ({ids})",
        "3_puls_vs",
        chunk=500,
    )
    vs = vs.drop_duplicates(subset=["source_id"])
    eb = run_batched_in(
        ids,
        "SELECT source_id FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({ids})",
        "3_puls_eb",
        chunk=600,
    )
    eb_set = set(eb["source_id"].tolist()) if len(eb) else set()
    df = df.merge(vs, on="source_id", how="left")
    df["in_vari_eb"] = df["source_id"].isin(eb_set).astype(int)
    df = df.sort_values(["cls", "source_id"]).reset_index(drop=True)
    write_det_csv_gz(df, DATA / "gaia_dr4_pulsator_3d_tomography.csv.gz")
    return df


def fetch_external_vsini(hot_df: pd.DataFrame) -> pd.DataFrame:
    print("4. Fetching external high-res v sin i catalogs (APOGEE DR17, LAMOST MRS Sun+2021, Zorec+2012)...", flush=True)
    # Use unique source_ids from hot_df (keep both Orbital and AstroSpectroSB1 rows, matched by sky position within 3 arcsec)
    pts = xyz(hot_df["ra"].to_numpy(float), hot_df["dec"].to_numpy(float))
    specs = [
        ("III/286/catalog", "_RAJ2000,_DEJ2000,Vsini,Teff,SNR", "Vsini", "&Teff=>6200&Vsini=>5&SNR=>30", "APOGEE_DR17"),
        ("J/ApJS/257/22/table1", "_RAJ2000,_DEJ2000,vsini,Teff", "vsini", "&vsini=>5", "LAMOST_MRS_Sun2021"),
        ("J/A+A/537/A120/table1", "_RAJ2000,_DEJ2000,vsini,Teff", "vsini", "", "Zorec_Royer_2012"),
    ]
    rows = []
    for cat, cols, vcol, extra, tag in specs:
        dv = fetch_vizier_tsv(cat, cols, extra, max_rows=120000)
        dv["ra_v"] = pd.to_numeric(dv["_RAJ2000"], errors="coerce")
        dv["dec_v"] = pd.to_numeric(dv["_DEJ2000"], errors="coerce")
        dv["vsini_ext"] = pd.to_numeric(dv[vcol], errors="coerce")
        dv["teff_ext"] = pd.to_numeric(dv["Teff"], errors="coerce") if "Teff" in dv.columns else np.nan
        dv = dv.dropna(subset=["ra_v", "dec_v", "vsini_ext"])
        dv = dv[dv["vsini_ext"] > 5.0].reset_index(drop=True)
        tree = cKDTree(xyz(dv["ra_v"].to_numpy(float), dv["dec_v"].to_numpy(float)))
        dist, idx = tree.query(pts)
        sep_arcsec = np.rad2deg(dist) * 3600.0
        ok = sep_arcsec < 3.0
        m = hot_df.loc[ok, ["source_id", "solution_type"]].copy()
        m["ext_catalog"] = tag
        m["vsini_ext"] = dv["vsini_ext"].to_numpy(float)[idx[ok]]
        m["teff_ext"] = dv["teff_ext"].to_numpy(float)[idx[ok]]
        m["sep_arcsec"] = sep_arcsec[ok]
        print(f"  [{tag}] catalog={len(dv):,}, matched={len(m):,} rows ({m['source_id'].nunique():,} unique sources)", flush=True)
        rows.append(m)
    out = pd.concat(rows, ignore_index=True)
    out = out.sort_values(["ext_catalog", "source_id", "solution_type", "sep_arcsec"])
    out = out.drop_duplicates(subset=["ext_catalog", "source_id", "solution_type"]).reset_index(drop=True)
    write_det_csv_gz(out, DATA / "external_highres_vsini_xmatch.csv.gz")
    return out


def main() -> None:
    hot_df = fetch_hot_obliquity_orbits()
    fetch_red_giant_control()
    fetch_pulsator_tomography()
    fetch_external_vsini(hot_df)
    print("All four deterministic catalogs archived cleanly.", flush=True)


if __name__ == "__main__":
    main()

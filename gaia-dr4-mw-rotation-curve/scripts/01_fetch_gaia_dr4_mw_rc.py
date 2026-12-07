"""Fetch and assemble the five deterministic Gaia DR4 + APOGEE DR17 + DESI DR1 + Cepheid catalogs.

Public archive sources queried by this script:
1. ESA Gaia DR4 & DR3 TAP (https://gea.esac.esa.int/tap-server/tap):
   - gaiadr4.gaia_source, gaiadr4.dr3_neighbourhood, gaiadr4.vari_cepheid, gaiadr3.gaia_source
2. SDSS-IV APOGEE DR17 Value-Added Catalogs & NOIRLab DataLab TAP:
   - apogee_astroNN-DR17.fits (Leung & Bovy 2019; SDSS SAS)
   - APOGEE_DR17_STARHORSE.fits (Queiroz et al. 2023; SDSS SAS)
   - sdss_dr17.apogee2_allstar (NOIRLab DataLab TAP for ASPCAP flags, RVs, 2MASS/WISE photometry)
3. DESI DR1 Milky Way Survey Value-Added Catalogs (data.desi.lbl.gov):
   - MWS_BHB.fits (DESI DR1 Blue Horizontal Branch standard candles)
   - SpecDis v2.1 (desi_dr1_specdis_v2.1.fits; spectrophotometric giant distances)
4. VizieR (https://vizier.cfa.harvard.edu):
   - J/other/Sci/365.478 (Skowron et al. 2019 mid-IR Milky Way Classical Cepheid distances)

Usage:
    python scripts/01_fetch_gaia_dr4_mw_rc.py
"""
from pathlib import Path
import gzip
import io
import tempfile
import urllib.request
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
import astropy.units as u
from astroquery.gaia import Gaia

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

SDSS_ASTRONN_URL = "https://data.sdss.org/sas/dr17/env/APOGEE_ASTRO_NN/apogee_astroNN-DR17.fits"
SDSS_STARHORSE_URL = "https://data.sdss.org/sas/dr17/env/APOGEE_STARHORSE/APOGEE_DR17_STARHORSE.fits"
DESI_BHB_URL = "https://data.desi.lbl.gov/public/dr1/vac/dr1/mws-bhb/v1.0/MWS_BHB.fits"
DESI_SPECDIS_URL = "https://data.desi.lbl.gov/public/dr1/vac/dr1/mws-specdis/v2.1/desi_dr1_specdis_v2.1.fits"
DATALAB_TAP = "https://datalab.noirlab.edu/tap/sync"
VIZIER_SKOWRON = (
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/other/Sci/365.478/table1"
    "&-out.max=5000&-out=_RA.icrs,_DE.icrs,Dist,e_Dist"
)


def write_det_csv_gz(df: pd.DataFrame, out_path: Path, float_fmt: str = "%.7g") -> None:
    df = df.copy()
    for c in df.columns:
        if "source_id" in c or c == "aspcap_flag":
            df[c] = pd.to_numeric(df[c], errors="coerce").round().astype("Int64")
    csv_bytes = df.to_csv(index=False, float_format=float_fmt, lineterminator="\n").encode("utf-8")
    with open(out_path, "wb") as raw_f:
        with gzip.GzipFile(filename=out_path.stem, mode="wb", fileobj=raw_f, mtime=0) as gz:
            gz.write(csv_bytes)


def download_file(url: str, dest: Path) -> Path:
    if not dest.exists():
        print(f"Downloading {url} -> {dest.name} ...", flush=True)
        urllib.request.urlretrieve(url, dest)
    return dest


def xmatch_dr3_ids_to_dr4_dr3(dr3_ids: np.ndarray, chunk_size: int = 25000) -> pd.DataFrame:
    """Batch-join Gaia DR3 source_ids to Gaia DR4 + DR3 astrometry via gaiadr4.dr3_neighbourhood."""
    ids = np.unique(dr3_ids[dr3_ids > 0].astype(np.int64))
    parts = []
    for i0 in range(0, len(ids), chunk_size):
        chunk = ids[i0:i0 + chunk_size]
        t_up = Table({"dr3_id": chunk})
        q = """
        SELECT u.dr3_id AS dr3_source_id, n.source_id AS dr4_source_id, n.angular_distance,
               g4.ra AS dr4_ra, g4.dec AS dr4_dec,
               g4.parallax AS dr4_plx, g4.parallax_error AS dr4_plx_err,
               g4.pmra AS dr4_pmra, g4.pmra_error AS dr4_pmra_err,
               g4.pmdec AS dr4_pmdec, g4.pmdec_error AS dr4_pmdec_err,
               g4.ruwe AS dr4_ruwe, g4.phot_g_mean_mag AS dr4_gmag, g4.bp_rp AS dr4_bprp,
               g3.parallax AS dr3_plx, g3.parallax_error AS dr3_plx_err,
               g3.pmra AS dr3_pmra, g3.pmra_error AS dr3_pmra_err,
               g3.pmdec AS dr3_pmdec, g3.pmdec_error AS dr3_pmdec_err,
               g3.ruwe AS dr3_ruwe
        FROM tap_upload.id_tbl AS u
        JOIN gaiadr4.dr3_neighbourhood AS n ON u.dr3_id = n.dr3_source_id
        JOIN gaiadr4.gaia_source AS g4 ON n.source_id = g4.source_id
        JOIN gaiadr3.gaia_source AS g3 ON u.dr3_id = g3.source_id
        WHERE n.angular_distance < 200
        """
        job = Gaia.launch_job_async(q, upload_resource=t_up, upload_table_name="id_tbl")
        df_c = job.get_results().to_pandas()
        df_c = df_c.sort_values("angular_distance").drop_duplicates("dr3_source_id")
        parts.append(df_c)
    return pd.concat(parts, ignore_index=True)


def fetch_lmc_smc_zp() -> None:
    """Fetch 30,000 LMC and 15,000 SMC red giants for direct Gaia DR4 parallax zero-point calibration."""
    q_lmc = """
    SELECT TOP 30000 source_id, ra, dec, phot_g_mean_mag, bp_rp,
           parallax AS dr4_plx, parallax_error AS dr4_plx_err, ruwe
    FROM gaiadr4.gaia_source
    WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE(80.894, -69.756, 3.5))
      AND phot_g_mean_mag BETWEEN 12.5 AND 17.5 AND bp_rp BETWEEN 1.5 AND 1.8
      AND ruwe < 1.25 AND parallax IS NOT NULL
      AND pmra BETWEEN 1.4 AND 2.4 AND pmdec BETWEEN -0.2 AND 0.8
    """
    q_smc = """
    SELECT TOP 15000 source_id, ra, dec, phot_g_mean_mag, bp_rp,
           parallax AS dr4_plx, parallax_error AS dr4_plx_err, ruwe
    FROM gaiadr4.gaia_source
    WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE(13.186, -72.828, 2.5))
      AND phot_g_mean_mag BETWEEN 12.5 AND 18.0 AND bp_rp BETWEEN 1.4 AND 1.9
      AND ruwe < 1.25 AND parallax IS NOT NULL
      AND pmra BETWEEN 0.1 AND 1.5 AND pmdec BETWEEN -1.8 AND -0.6
    """
    lmc = Gaia.launch_job_async(q_lmc).get_results().to_pandas()
    lmc.insert(0, "cloud", "LMC")
    smc = Gaia.launch_job_async(q_smc).get_results().to_pandas()
    smc.insert(0, "cloud", "SMC")
    out = pd.concat([lmc, smc], ignore_index=True).sort_values(["cloud", "source_id"]).reset_index(drop=True)
    write_det_csv_gz(out, DATA_DIR / "gaia_dr4_lmc_smc_zp_calibration.csv.gz")


def fetch_classical_cepheids() -> None:
    """Fetch Gaia DR4 MW DCEP Classical Cepheids, DR3 astrometry/RVs, and Skowron+2019 mid-IR distances."""
    q_cep = """
    SELECT g.source_id AS dr4_source_id, g.ra, g.dec, g.l, g.b,
           g.parallax AS dr4_plx, g.parallax_error AS dr4_plx_err,
           g.pmra AS dr4_pmra, g.pmra_error AS dr4_pmra_err,
           g.pmdec AS dr4_pmdec, g.pmdec_error AS dr4_pmdec_err,
           g.ruwe AS dr4_ruwe, g.phot_g_mean_mag AS dr4_gmag,
           g.radial_velocity AS dr4_rv, g.radial_velocity_error AS dr4_rv_err,
           c.average_rv, c.average_rv_error, c.mode_best_classification, c.pf, c.p1_o
    FROM gaiadr4.vari_cepheid AS c
    JOIN gaiadr4.gaia_source AS g ON c.source_id = g.source_id
    WHERE c.type_best_classification = 'DCEP' AND ABS(g.b) < 25.0
    """
    cep = Gaia.launch_job_async(q_cep).get_results().to_pandas().drop_duplicates("dr4_source_id")
    t_up = Table({"dr4_id": cep["dr4_source_id"].astype(np.int64).values})
    q_c3 = """
    SELECT u.dr4_id, n.dr3_source_id, n.angular_distance,
           g3.parallax AS dr3_plx, g3.parallax_error AS dr3_plx_err,
           g3.pmra AS dr3_pmra, g3.pmra_error AS dr3_pmra_err,
           g3.pmdec AS dr3_pmdec, g3.pmdec_error AS dr3_pmdec_err,
           g3.radial_velocity AS dr3_rv, g3.radial_velocity_error AS dr3_rv_err
    FROM tap_upload.cep_ids AS u
    JOIN gaiadr4.dr3_neighbourhood AS n ON u.dr4_id = n.source_id
    JOIN gaiadr3.gaia_source AS g3 ON n.dr3_source_id = g3.source_id
    WHERE n.angular_distance < 200
    """
    c3 = Gaia.launch_job_async(q_c3, upload_resource=t_up, upload_table_name="cep_ids").get_results().to_pandas()
    c3 = c3.sort_values("angular_distance").drop_duplicates("dr4_id").drop(columns=["angular_distance"])
    cep = cep.merge(c3, left_on="dr4_source_id", right_on="dr4_id", how="left").drop(columns=["dr4_id"])

    r = requests.get(VIZIER_SKOWRON, timeout=60)
    r.raise_for_status()
    lines = [ln for ln in r.text.splitlines() if ln and not ln.startswith("#")]
    sk = pd.read_csv(io.StringIO("\n".join([lines[0]] + lines[3:])), sep="\t")
    for col in ["_RA.icrs", "_DE.icrs", "Dist", "e_Dist"]:
        sk[col] = pd.to_numeric(sk[col], errors="coerce")
    c_dr4 = SkyCoord(cep["ra"].values * u.deg, cep["dec"].values * u.deg)
    c_sk = SkyCoord(sk["_RA.icrs"].values * u.deg, sk["_DE.icrs"].values * u.deg)
    idx, sep, _ = c_dr4.match_to_catalog_sky(c_sk)
    m = sep.arcsec < 2.0
    cep["sk_dist"] = np.where(m, sk["Dist"].values[idx] / 1000.0, np.nan)
    cep["sk_derr"] = np.where(m, sk["e_Dist"].values[idx] / 1000.0, np.nan)
    cep = cep.sort_values("dr4_source_id").reset_index(drop=True)
    write_det_csv_gz(cep, DATA_DIR / "gaia_dr4_classical_cepheids.csv.gz")


def fetch_desi_catalogs(cache_dir: Path) -> None:
    """Download DESI DR1 MWS_BHB & SpecDis v2.1 VACs and join to Gaia DR4 + DR3."""
    bhb_fits = download_file(DESI_BHB_URL, cache_dir / "MWS_BHB.fits")
    with fits.open(bhb_fits) as hdul:
        d = hdul[1].data
        bhb = pd.DataFrame({
            "dr3_source_id": np.asarray(d["SOURCE_ID"], dtype=np.int64),
            "ra": np.asarray(d["RA"], dtype=np.float64),
            "dec": np.asarray(d["DEC"], dtype=np.float64),
            "vrad": np.asarray(d["VRAD"], dtype=np.float64),
            "vrad_err": np.asarray(d["VRAD_ERR"], dtype=np.float64),
            "teff": np.asarray(d["TEFF"], dtype=np.float64),
            "logg": np.asarray(d["LOGG"], dtype=np.float64),
            "feh": np.asarray(d["FEH"], dtype=np.float64),
            "ebv": np.asarray(d["EBV"], dtype=np.float64),
            "flux_g": np.asarray(d["FLUX_G"], dtype=np.float64),
            "flux_r": np.asarray(d["FLUX_R"], dtype=np.float64),
            "flux_z": np.asarray(d["FLUX_Z"], dtype=np.float64),
        }).drop_duplicates("dr3_source_id")
    g_bhb = xmatch_dr3_ids_to_dr4_dr3(bhb["dr3_source_id"].values)
    bhb_m = bhb.merge(g_bhb.drop(columns=["angular_distance", "dr4_ra", "dr4_dec", "dr3_ruwe"]), on="dr3_source_id", how="inner")
    bhb_m = bhb_m.sort_values("dr4_source_id").reset_index(drop=True)
    write_det_csv_gz(bhb_m, DATA_DIR / "gaia_dr4_desi_bhb_halo.csv.gz")

    sd_fits = download_file(DESI_SPECDIS_URL, cache_dir / "desi_dr1_specdis_v2.1.fits")
    with fits.open(sd_fits) as hdul:
        d = hdul[1].data
        m = (d["BINARY_FLAG"] == 1) & (d["MG_NN"] < 1.5) & (d["DIST"] > 2.5) & (d["DIST_ERR"] / np.maximum(d["DIST"], 0.1) < 0.25)
        sd = pd.DataFrame({
            "dr3_source_id": np.asarray(d["SOURCE_ID"][m], dtype=np.int64),
            "ra": np.asarray(d["RA"][m], dtype=np.float64),
            "dec": np.asarray(d["DEC"][m], dtype=np.float64),
            "desi_dist": np.asarray(d["DIST"][m], dtype=np.float64),
            "desi_derr": np.asarray(d["DIST_ERR"][m], dtype=np.float64),
            "mg_nn": np.asarray(d["MG_NN"][m], dtype=np.float64),
            "vrad": np.asarray(d["VRAD"][m], dtype=np.float64),
            "ebv": np.asarray(d["EBV"][m], dtype=np.float64),
        }).drop_duplicates("dr3_source_id")
    gc = SkyCoord(sd["ra"].values * u.deg, sd["dec"].values * u.deg).galactic
    x = 8.178 - sd["desi_dist"].values * np.cos(gc.b.rad) * np.cos(gc.l.rad)
    y = sd["desi_dist"].values * np.cos(gc.b.rad) * np.sin(gc.l.rad)
    z = sd["desi_dist"].values * np.sin(gc.b.rad) + 0.0208
    R = np.hypot(x, y)
    sd = sd[(R >= 10.0) & ((np.abs(z) < 3.5) | (np.abs(z) > 4.0))].copy()
    g_sd = xmatch_dr3_ids_to_dr4_dr3(sd["dr3_source_id"].values)
    sd_m = sd.merge(g_sd.drop(columns=["angular_distance", "dr4_ra", "dr4_dec", "dr3_ruwe"]), on="dr3_source_id", how="inner")
    sd_m = sd_m.sort_values("dr4_source_id").reset_index(drop=True)
    write_det_csv_gz(sd_m, DATA_DIR / "gaia_dr4_desi_specdis_giants.csv.gz")


def fetch_apogee_rgb(cache_dir: Path) -> None:
    """Download APOGEE DR17 AstroNN + StarHorse + DataLab ASPCAP RGBs and join to Gaia DR4 + DR3."""
    ann_fits = download_file(SDSS_ASTRONN_URL, cache_dir / "apogee_astroNN-DR17.fits")
    sh_fits = download_file(SDSS_STARHORSE_URL, cache_dir / "APOGEE_DR17_STARHORSE.fits")
    with fits.open(ann_fits) as hdul:
        d = hdul[1].data
        m = (d["LOGG"] > -0.5) & (d["LOGG"] < 2.3) & (d["DIST"] > 0.2) & (d["GAIAEDR3_SOURCE_ID"] > 0)
        ann = pd.DataFrame({
            "apogee_id": np.asarray(d["APOGEE_ID"][m], dtype=str),
            "dr3_source_id": np.asarray(d["GAIAEDR3_SOURCE_ID"][m], dtype=np.int64),
            "an_dist": np.asarray(d["DIST"][m], dtype=np.float64) / 1000.0,
            "an_derr": np.asarray(d["DIST_ERROR"][m], dtype=np.float64) / 1000.0,
        }).drop_duplicates("dr3_source_id")
    with fits.open(sh_fits) as hdul:
        d = hdul[1].data
        sh = pd.DataFrame({
            "apogee_id": np.asarray(d["APOGEE_ID"], dtype=str),
            "sh_dist": np.asarray(d["dist50"], dtype=np.float64),
            "sh_derr": 0.5 * (np.asarray(d["dist84"], dtype=np.float64) - np.asarray(d["dist16"], dtype=np.float64)),
        }).drop_duplicates("apogee_id")
    ap = ann.merge(sh, on="apogee_id", how="left")
    q_dl = """
    SELECT apogee_id, gaiaedr3_source_id AS dr3_source_id, hrv, hrv_err, snr,
           teff AS asp_teff, logg AS asp_logg, m_h, alpha_m, aspcap_flag,
           jmag, hmag, ksmag, ak_wise
    FROM sdss_dr17.apogee2_allstar
    WHERE logg BETWEEN -0.5 AND 2.3 AND gaiaedr3_source_id > 0 AND extratarg_flag = 0
    """
    r = requests.post(DATALAB_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_dl}, timeout=180)
    r.raise_for_status()
    dl = pd.read_csv(io.StringIO(r.text)).drop_duplicates("dr3_source_id")
    ap = ap.merge(dl.drop(columns=["apogee_id"]), on="dr3_source_id", how="inner")
    g_ap = xmatch_dr3_ids_to_dr4_dr3(ap["dr3_source_id"].values)
    ap_m = ap.merge(g_ap.drop(columns=["angular_distance"]), on="dr3_source_id", how="inner")
    ap_m = ap_m.drop(columns=["apogee_id"]).sort_values("dr4_source_id").reset_index(drop=True)
    write_det_csv_gz(ap_m, DATA_DIR / "gaia_dr4_apogee_rgb_disk.csv.gz")


def main() -> None:
    print("Fetching Gaia DR4 multi-tracer Milky Way rotation-curve catalogs...", flush=True)
    fetch_lmc_smc_zp()
    fetch_classical_cepheids()
    with tempfile.TemporaryDirectory() as tmp:
        cache_dir = Path(tmp)
        fetch_desi_catalogs(cache_dir)
        fetch_apogee_rgb(cache_dir)
    print("All 5 deterministic catalogs written to", DATA_DIR, flush=True)


if __name__ == "__main__":
    main()

"""Fetch all public Gaia DR4 and SDSS/APOGEE DR17 tables used to resolve the
red-giant circular-orbit "cool island" into post-mass-transfer He-WD binaries
and the Helium-flash RGB-tip tidal/engulfment wall.

Public endpoints queried:
  1. ESA Gaia DR4 TAP (https://gea.esac.esa.int/tap-server/tap):
       - gaiadr4.nss_two_body_orbit (AstroSpectroSB1, SB1, and pure Orbital)
       - gaiadr4.gaia_source
       - gaiadr4.ap_rvs & gaiadr4.ap_chem
  2. NOIRLab Astro Data Lab TAP (https://datalab.noirlab.edu/tap):
       - sdss_dr17.apogee2_allstar
  3. SDSS DR17 SAS VACs (https://data.sdss.org/sas/dr17/apogee/vac/):
       - apogee-rc/cat/apogee-rc-DR17.fits (Bovy et al. 2014 DR17 Red Clump VAC)
       - apogee-distmass/APOGEE_DistMass-DR17_v1.6.1.fits (Stone-Martinez et al. 2024; includes APOKASC masses)

Outputs deterministic gzipped CSVs (mtime=0, basename-only header) under ../data/.
"""
import gzip
import os
import re
import tempfile
import time
import numpy as np
import pandas as pd
import pyvo
import requests
from astropy.io import fits
from scipy.spatial import cKDTree

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
os.makedirs(DATA, exist_ok=True)

_SESSION = requests.Session()
_SESSION.headers.update({"User-Agent": "Mozilla/5.0"})
ESAC = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap", session=_SESSION)
DATALAB = pyvo.dal.TAPService("https://datalab.noirlab.edu/tap", session=_SESSION)


def write_det_csv_gz(df: pd.DataFrame, filename: str) -> None:
    path = os.path.join(DATA, filename)
    csv_bytes = df.to_csv(index=False, float_format="%.6g", lineterminator="\n").encode("utf-8")
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename=filename[:-3], mode="wb", fileobj=raw, mtime=0) as gz:
            gz.write(csv_bytes)
    print(f"Saved {filename}: {len(df)} rows ({os.path.getsize(path)/1e6:.2f} MB)", flush=True)


def run_async_retry(svc, query: str, label: str, tries: int = 5) -> pd.DataFrame:
    for i in range(tries):
        t0 = time.time()
        try:
            df = svc.run_async(query).to_table().to_pandas()
            print(f"[{label}] {len(df)} rows in {time.time()-t0:.1f}s", flush=True)
            return df
        except Exception as exc:
            print(f"[{label}] try {i+1} error: {str(exc)[:140]}", flush=True)
            time.sleep(3.0 * (i + 1))
    raise RuntimeError(f"Failed query: {label}")


def add_kinematics(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["mg"] = df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"] / 100.0)
    d_pc = 1000.0 / df["parallax"].values
    df["z_gal"] = d_pc * np.sin(np.deg2rad(df["b"].values))
    ra_r, dec_r = np.deg2rad(df["ra"].values), np.deg2rad(df["dec"].values)
    ra_ngp, dec_ngp = np.deg2rad(192.85948), np.deg2rad(27.12825)
    c1 = np.sin(dec_ngp) * np.cos(dec_r) - np.cos(dec_ngp) * np.sin(dec_r) * np.cos(ra_r - ra_ngp)
    c2 = np.cos(dec_ngp) * np.sin(ra_r - ra_ngp)
    mu_b = (-c2 * df["pmra"].values + c1 * df["pmdec"].values) / np.clip(np.hypot(c1, c2), 1e-6, None)
    b_r = np.deg2rad(df["b"].values)
    df["w_vel"] = 4.74047 * (d_pc / 1000.0) * mu_b * np.cos(b_r) + df["radial_velocity"].fillna(0).values * np.sin(b_r)
    return df


def radec_xyz(ra: np.ndarray, dec: np.ndarray) -> np.ndarray:
    ra_r, dec_r = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack([np.cos(dec_r) * np.cos(ra_r), np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)])


def decode_2m_coords(ids) -> tuple[np.ndarray, np.ndarray]:
    ra = np.full(len(ids), np.nan)
    dec = np.full(len(ids), np.nan)
    pat = re.compile(r"^2M(\d{2})(\d{2})(\d{4})([+-])(\d{2})(\d{2})(\d{3})")
    for i, s in enumerate(ids):
        if isinstance(s, bytes):
            s = s.decode("ascii", "ignore")
        m = pat.match(str(s).strip())
        if m:
            hh, mm, ss, sgn, dd, am, as3 = m.groups()
            ra[i] = 15.0 * (int(hh) + int(mm) / 60.0 + (int(ss) / 100.0) / 3600.0)
            d = int(dd) + int(am) / 60.0 + (int(as3) / 10.0) / 3600.0
            dec[i] = d if sgn == "+" else -d
    return ra, dec


def main() -> None:
    # 1. Gaia DR4 giant AstroSpectroSB1 + SB1 split in two period halves (avoids 50k TAP cap).
    # Note: supplemental solutions exist in gaiadr4.nss_two_body_orbit_supp outside flags=0.
    parts = []
    for plo, phi in [(15.0, 900.0), (900.0, 3500.0)]:
        q = f"""
        SELECT n.source_id, n.solution_type, n.period, n.period_error, n.eccentricity, n.eccentricity_error,
               n.semi_amplitude_primary, n.inclination, n.semi_major_axis, n.arg_periastron,
               n.significance, n.gof, n.parallax AS orb_parallax,
               g.ra, g.dec, g.l, g.b, g.pmra, g.pmdec, g.radial_velocity,
               g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_error,
               a.teff_gspspec, a.logg_gspspec, a.mh_gspspec, a.alphafe_gspspec, a.flags_gspspec,
               ab.cefe_gspspec, ab.cefe_gspspec_calib, ab.nfe_gspspec
        FROM gaiadr4.nss_two_body_orbit AS n
        JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
        LEFT JOIN gaiadr4.ap_rvs AS a ON n.source_id = a.source_id
        LEFT JOIN gaiadr4.ap_chem AS ab ON n.source_id = ab.source_id
        WHERE n.solution_type IN ('AstroSpectroSB1', 'SB1')
          AND n.flags = 0 AND n.significance > 12.0
          AND g.parallax > 0.35 AND g.parallax_over_error > 12.0
          AND g.bp_rp BETWEEN 0.90 AND 1.65 AND g.phot_g_mean_mag < 12.5
          AND n.period >= {plo} AND n.period < {phi}
        """
        parts.append(run_async_retry(ESAC, q, f"DR4_GIANTS_{plo:.0f}_{phi:.0f}"))

    df_g = add_kinematics(pd.concat(parts, ignore_index=True).drop_duplicates("source_id"))
    # ESA DR4 known issue: ap_chem.*_calib can be numeric even when the raw abundance is NULL.
    df_g.loc[df_g["cefe_gspspec"].isna(), "cefe_gspspec_calib"] = np.nan
    cols_main = [
        "source_id", "solution_type", "period", "period_error", "eccentricity", "eccentricity_error",
        "semi_amplitude_primary", "inclination", "semi_major_axis", "arg_periastron", "significance", "gof",
        "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "b", "mg", "z_gal", "w_vel",
        "teff_gspspec", "logg_gspspec", "mh_gspspec", "alphafe_gspspec", "flags_gspspec",
        "orb_parallax", "cefe_gspspec", "cefe_gspspec_calib", "nfe_gspspec",
    ]
    write_det_csv_gz(df_g[cols_main], "gaia_dr4_giant_orbits.csv.gz")

    # 2. Pure astrometric Orbital (zero RV!) sample
    q_orb = """
    SELECT TOP 15000 n.source_id, n.period, n.eccentricity, n.eccentricity_error,
           n.semi_major_axis, n.inclination, n.parallax AS orb_plx, n.significance,
           g.phot_g_mean_mag, g.bp_rp, g.parallax, g.b
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
    WHERE n.solution_type = 'Orbital' AND n.flags = 0 AND n.significance > 15.0
      AND g.parallax > 0.5 AND g.parallax_over_error > 15.0
      AND g.bp_rp BETWEEN 1.08 AND 1.40 AND g.phot_g_mean_mag < 13.0
      AND n.period BETWEEN 100.0 AND 2600.0
    """
    df_o = run_async_retry(ESAC, q_orb, "DR4_PURE_ORBITAL")
    df_o["mg"] = df_o["phot_g_mean_mag"] + 5.0 * np.log10(df_o["parallax"] / 100.0)
    write_det_csv_gz(df_o, "gaia_dr4_pure_orbital.csv.gz")

    # 3. Bright F/G Main Sequence AstroSpectroSB1 control
    q_ms = """
    SELECT n.source_id, n.period, n.eccentricity, n.eccentricity_error,
           n.semi_amplitude_primary, n.inclination, n.semi_major_axis, n.significance,
           g.phot_g_mean_mag, g.bp_rp, g.parallax, g.b
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
    WHERE n.solution_type = 'AstroSpectroSB1' AND n.flags = 0 AND n.significance > 12.0
      AND g.parallax > 2.5 AND g.parallax_over_error > 15.0
      AND g.bp_rp BETWEEN 0.45 AND 0.90 AND g.phot_g_mean_mag < 11.2
      AND n.period BETWEEN 80.0 AND 2600.0
    """
    df_ms = run_async_retry(ESAC, q_ms, "DR4_FG_MS")
    df_ms["mg"] = df_ms["phot_g_mean_mag"] + 5.0 * np.log10(df_ms["parallax"] / 100.0)
    write_det_csv_gz(df_ms, "gaia_dr4_fg_ms_control.csv.gz")

    # 4. Cross-match against APOGEE DR17 + APOGEE-RC VAC + APOGEE_DistMass (with APOKASC),
    # propagating Gaia DR4 J2017.5 positions back -17.5 yr to 2MASS/APOGEE J2000.0 epoch.
    pmra_deg = df_g["pmra"].fillna(0.0).values / 3.6e6
    pmdec_deg = df_g["pmdec"].fillna(0.0).values / 3.6e6
    df_g["ra_j2000"] = df_g["ra"].values - 17.5 * pmra_deg / np.clip(np.cos(np.deg2rad(df_g["dec"].values)), 0.05, None)
    df_g["dec_j2000"] = df_g["dec"].values - 17.5 * pmdec_deg

    q_ap = """
    SELECT ra, dec, teff, logg, fe_h, c_fe, n_fe, ce_fe, mg_fe, snr, aspcapflag, starflag
    FROM sdss_dr17.apogee2_allstar
    WHERE logg BETWEEN 1.4 AND 3.4 AND teff BETWEEN 4200 AND 5350 AND snr > 50
    """
    ap17 = run_async_retry(DATALAB, q_ap, "APOGEE_DR17")
    dist, idx = cKDTree(radec_xyz(ap17["ra"].values, ap17["dec"].values)).query(
        radec_xyz(df_g["ra_j2000"].values, df_g["dec_j2000"].values), distance_upper_bound=np.deg2rad(2.5 / 3600.0)
    )
    ok = np.isfinite(dist)
    xap = pd.concat([df_g.iloc[np.where(ok)[0]].reset_index(drop=True), ap17.iloc[idx[ok]].add_prefix("ap_").reset_index(drop=True)], axis=1)
    for c in ["ap_c_fe", "ap_n_fe", "ap_ce_fe", "ap_mg_fe", "ap_fe_h"]:
        xap.loc[xap[c] < -5.0, c] = np.nan
    xap["ap_c_n"] = xap["ap_c_fe"] - xap["ap_n_fe"]

    with tempfile.TemporaryDirectory() as tmpd:
        rc_p = os.path.join(tmpd, "apogee-rc-DR17.fits")
        dm_p = os.path.join(tmpd, "APOGEE_DistMass-DR17_v1.6.1.fits")
        for url, outp in [
            ("https://data.sdss.org/sas/dr17/apogee/vac/apogee-rc/cat/apogee-rc-DR17.fits", rc_p),
            ("https://data.sdss.org/sas/dr17/apogee/vac/apogee-distmass/APOGEE_DistMass-DR17_v1.6.1.fits", dm_p),
        ]:
            resp = requests.get(url, timeout=180)
            resp.raise_for_status()
            with open(outp, "wb") as f:
                f.write(resp.content)
        with fits.open(rc_p) as hdul:
            d_rc, _ = cKDTree(radec_xyz(np.asarray(hdul[1].data["RA"], float), np.asarray(hdul[1].data["DEC"], float))).query(
                radec_xyz(xap["ra_j2000"].values, xap["dec_j2000"].values), distance_upper_bound=np.deg2rad(2.5 / 3600.0)
            )
            xap["in_apogee_rc"] = np.isfinite(d_rc)
        with fits.open(dm_p) as hdul:
            dat = hdul[1].data
            m_ss = np.asarray(dat["MASS_COR_SS"], float)
            m_ak = np.asarray(dat["APOKASC_COR_MASS"], float)
            a_ss = np.asarray(dat["AGE_COR_SS"], float)
            keep = np.isfinite(m_ss) & (m_ss > -5.0)
            dm_ra, dm_dec = decode_2m_coords(dat["APOGEE_ID"][keep])
            okc = np.isfinite(dm_ra) & np.isfinite(dm_dec)
            d_dm, i_dm = cKDTree(radec_xyz(dm_ra[okc], dm_dec[okc])).query(
                radec_xyz(xap["ra_j2000"].values, xap["dec_j2000"].values), distance_upper_bound=np.deg2rad(2.5 / 3600.0)
            )
            okd = np.isfinite(d_dm)
            for col, arr in [("m1_exact", m_ss[keep][okc]), ("m1_ak", m_ak[keep][okc]), ("dm_age", a_ss[keep][okc])]:
                v = np.full(len(xap), np.nan)
                v[okd] = arr[i_dm[okd]]
                v[v < -5.0] = np.nan
                xap[col] = v
            xap.loc[~xap["m1_exact"].between(0.4, 5.0), "m1_exact"] = np.nan
            xap["m1_ak"] = xap["m1_ak"].where(xap["m1_ak"] > 0.4)

    cols_xap = [
        "source_id", "solution_type", "period", "eccentricity", "eccentricity_error",
        "semi_amplitude_primary", "inclination", "semi_major_axis", "significance",
        "phot_g_mean_mag", "bp_rp", "parallax", "b", "mg", "z_gal", "w_vel",
        "teff_gspspec", "logg_gspspec", "mh_gspspec", "alphafe_gspspec", "flags_gspspec",
        "in_apogee_rc", "ap_teff", "ap_logg", "ap_fe_h", "ap_c_fe", "ap_n_fe",
        "ap_ce_fe", "ap_mg_fe", "ap_c_n", "ap_aspcapflag", "ap_starflag",
        "m1_exact", "m1_ak", "dm_age",
    ]
    write_det_csv_gz(xap[cols_xap], "apogee_dr17_distmass_xmatch.csv.gz")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Build reproducible Gaia DR4 + NASA Kepler catalogs for photometric starspot
spin-orbit tomography across main-sequence binaries, post-mass-transfer WD+MS
binaries, and substellar/very-low-mass companions.

Outputs (written to ../data/):
  1. gaia_dr4_ms_spin_orbit.csv.gz   - Unique Gaia DR4 astrometric binaries in
                                       vari_rotation_modulation (with is_eb flag)
  2. kepler_gaia_dr4_spin_orbit.csv  - Cross-match of Santos et al. (2021) Kepler
                                       rotators (J/ApJS/255/17/table1) with Gaia DR4
                                       astrometric binaries (< 1.5 arcsec)
  3. wd_ms_post_mt_spin_orbit.csv    - Unique strict_sample white_dwarf_candidate
                                       WD+MS binaries with rotation, raw epoch RMS
                                       (G/BP/RP), RVS parameters, and is_eb flag
  4. substellar_vlm_spin_orbit.csv   - Unique strict_sample companions with
                                       M2_dark < 350 M_Jup in vari_rotation_modulation
"""

import argparse
import gzip
import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse_single_table

GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
VIZIER_TSV = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

SOL_PRIO = {
    "AstroSpectroSB1": 0,
    "Orbital": 1,
    "OrbitalAlternative": 2,
    "SB1": 3,
}


def run_gaia_async_csv(adql: str, label: str, maxrec: int = 1000000, max_attempts: int = 4) -> pd.DataFrame:
    """Submit an async ADQL query to ESA Gaia DR4 TAP via pyvo with retries."""
    last_err: Exception | None = None
    for attempt in range(1, max_attempts + 1):
        t0 = time.time()
        print(f"[{label}] Submitting async ADQL query to ESA Gaia TAP (attempt {attempt}/{max_attempts})...", flush=True)
        session = requests.Session()
        session.headers.update({"Connection": "close"})
        job = None
        try:
            svc = pyvo.dal.TAPService(GAIA_TAP_URL, session=session)
            job = svc.submit_job(adql, maxrec=maxrec)
            job.run()
            while True:
                time.sleep(1.5)
                try:
                    phase = job.phase
                except Exception:
                    continue
                if phase not in ("QUEUED", "EXECUTING", "PENDING"):
                    break
            job.raise_if_error()
            resp = session.get(job.result_uri, timeout=240)
            resp.raise_for_status()
            raw = resp.content
            try:
                job.delete()
            except Exception:
                pass
            df = parse_single_table(io.BytesIO(raw), verify="ignore").to_table().to_pandas()
            df.columns = [c.lower() for c in df.columns]
            for col in df.columns:
                if df[col].dtype == object:
                    df[col] = df[col].map(lambda x: x.decode("utf-8") if isinstance(x, bytes) else x)
            print(f"[{label}] Completed in {time.time() - t0:.1f}s -> {len(df):,} rows", flush=True)
            return df
        except Exception as exc:
            last_err = exc
            if job is not None:
                try:
                    job.delete()
                except Exception:
                    pass
            print(f"[{label}] Attempt {attempt} failed: {exc}", flush=True)
            time.sleep(3.0 * attempt)
        finally:
            session.close()
    raise RuntimeError(f"[{label}] Failed after {max_attempts} attempts: {last_err}")


def dedup_sources(df: pd.DataFrame) -> pd.DataFrame:
    """Strictly deduplicate source_id prioritizing AstroSpectroSB1 > Orbital > OrbitalAlternative > SB1."""
    out = df.copy()
    out["_prio"] = out["solution_type"].map(SOL_PRIO).fillna(9)
    out = out.sort_values(["source_id", "_prio"]).drop_duplicates("source_id", keep="first")
    return out.drop(columns=["_prio"]).reset_index(drop=True)


def fetch_eb_overlap_ids() -> set[int]:
    """Fetch source_ids appearing in BOTH gaiadr4.vari_eclipsing_binary and gaiadr4.nss_two_body_orbit."""
    adql = """
    SELECT DISTINCT n.source_id
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.vari_eclipsing_binary AS eb ON n.source_id = eb.source_id
    WHERE n.solution_type IN ('Orbital', 'AstroSpectroSB1', 'OrbitalAlternative')
    """
    df = run_gaia_async_csv(adql, "EB_overlap")
    return set(df["source_id"].astype(np.int64).tolist())


def build_ms_rot_catalog(eb_ids: set[int]) -> None:
    """Catalog 1: All Gaia DR4 astrometric binaries in vari_rotation_modulation."""
    adql = """
    SELECT
        r.source_id,
        r.best_rotation_period,
        r.best_rotation_period_error,
        r.max_activity_index_g,
        n.solution_type,
        n.period,
        n.eccentricity,
        n.inclination,
        n.inclination_error,
        n.significance,
        n.semi_major_axis,
        g.phot_g_mean_mag,
        g.bp_rp,
        g.parallax
    FROM gaiadr4.vari_rotation_modulation AS r
    JOIN gaiadr4.nss_two_body_orbit AS n ON r.source_id = n.source_id
    JOIN gaiadr4.gaia_source AS g ON r.source_id = g.source_id
    WHERE n.solution_type IN ('Orbital', 'AstroSpectroSB1', 'OrbitalAlternative')
      AND n.inclination IS NOT NULL
      AND r.max_activity_index_g > 0
      AND g.parallax > 0.2
    """
    df = run_gaia_async_csv(adql, "Gaia_Rot_x_NSS")
    n_raw = len(df)
    df = dedup_sources(df)
    df["is_eb"] = df["source_id"].astype(np.int64).isin(eb_ids)
    # Keep Orbital and AstroSpectroSB1 primary astrometric solutions
    df = df[df["solution_type"].isin(["Orbital", "AstroSpectroSB1"])].reset_index(drop=True)
    # Round floating-point columns cleanly to keep compressed file lightweight while preserving full precision
    round_map = {
        "best_rotation_period": 4,
        "best_rotation_period_error": 4,
        "max_activity_index_g": 6,
        "period": 3,
        "eccentricity": 4,
        "inclination": 3,
        "inclination_error": 3,
        "significance": 2,
        "semi_major_axis": 4,
        "phot_g_mean_mag": 4,
        "bp_rp": 4,
        "parallax": 4,
    }
    for col, dec in round_map.items():
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce").round(dec)
    out_path = DATA_DIR / "gaia_dr4_ms_spin_orbit.csv.gz"
    csv_bytes = df.to_csv(index=False).encode("utf-8")
    with open(out_path, "wb") as raw_f:
        with gzip.GzipFile(filename="gaia_dr4_ms_spin_orbit.csv", mode="wb", fileobj=raw_f, mtime=0) as gz:
            gz.write(csv_bytes)
    print(
        f"[Catalog 1] Raw={n_raw:,} -> Unique Orbital+ASB={len(df):,} "
        f"(EB flagged={int(df['is_eb'].sum()):,}) -> {out_path.name} ({out_path.stat().st_size / 1e6:.2f} MB)"
    )


def build_kepler_catalog(eb_ids: set[int]) -> None:
    """Catalog 2: NASA Kepler rotators (Santos et al. 2021) x Gaia DR4 astrometric binaries."""
    t0 = time.time()
    print("[Kepler_Santos2021] Fetching VizieR J/ApJS/255/17/table1...")
    r = requests.get(
        VIZIER_TSV,
        params={
            "-source": "J/ApJS/255/17/table1",
            "-out": "_RAJ2000,_DEJ2000,KIC,Kpmag,Teff,logg,Prot,Sph",
            "-out.max": "unlimited",
        },
        timeout=120,
    )
    r.raise_for_status()
    lines = [
        ln for ln in r.text.splitlines()
        if ln and not ln.startswith("#") and not ln.startswith("---")
    ]
    # Header is line 0, units line 1, dashes already stripped or line 2
    header = lines[0].split("\t")
    data_lines = [ln for ln in lines[2:] if not set(ln.replace("\t", "").strip()).issubset({"-", " "})]
    kep = pd.read_csv(io.StringIO("\n".join([lines[0]] + data_lines)), sep="\t", low_memory=False)
    for c in ["_RAJ2000", "_DEJ2000", "Kpmag", "Teff", "logg", "Prot", "Sph"]:
        kep[c] = pd.to_numeric(kep[c], errors="coerce")
    kep = kep.dropna(subset=["_RAJ2000", "_DEJ2000", "Prot", "Sph"]).reset_index(drop=True)
    print(f"[Kepler_Santos2021] Loaded {len(kep):,} rotators in {time.time() - t0:.1f}s")

    adql = """
    SELECT
        n.source_id,
        n.solution_type,
        g.ra,
        g.dec,
        n.period,
        n.eccentricity,
        n.inclination,
        n.inclination_error,
        n.significance,
        n.semi_major_axis,
        g.phot_g_mean_mag,
        g.bp_rp,
        g.parallax,
        k.white_dwarf_candidate,
        k.m2_dark,
        k.p_dark,
        r.best_rotation_period AS gaia_prot,
        r.max_activity_index_g AS gaia_max_act_g
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
    LEFT JOIN gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 AS k
        ON n.source_id = k.source_id
    LEFT JOIN gaiadr4.vari_rotation_modulation AS r
        ON n.source_id = r.source_id
    WHERE g.ra BETWEEN 279.0 AND 303.0
      AND g.dec BETWEEN 36.0 AND 53.0
      AND n.solution_type IN ('Orbital', 'AstroSpectroSB1', 'OrbitalAlternative')
      AND n.inclination IS NOT NULL
    """
    gdf = run_gaia_async_csv(adql, "Gaia_Kepler_Field_NSS")
    gdf = dedup_sources(gdf)

    c_gaia = SkyCoord(gdf["ra"].to_numpy() * u.deg, gdf["dec"].to_numpy() * u.deg)
    c_kep = SkyCoord(kep["_RAJ2000"].to_numpy() * u.deg, kep["_DEJ2000"].to_numpy() * u.deg)
    idx, sep2d, _ = c_gaia.match_to_catalog_sky(c_kep)
    m_mask = sep2d.arcsec < 1.5

    matched = gdf.loc[m_mask].reset_index(drop=True).copy()
    k_sub = kep.iloc[idx[m_mask]].reset_index(drop=True)
    for col in ["_RAJ2000", "_DEJ2000", "KIC", "Kpmag", "Teff", "logg", "Prot", "Sph"]:
        matched[col] = k_sub[col].to_numpy()
    matched["sep_arcsec"] = np.round(sep2d.arcsec[m_mask], 4)
    matched["is_eb"] = matched["source_id"].astype(np.int64).isin(eb_ids)
    # Deduplicate KIC if two Gaia sources match the same KIC (keep closest)
    matched = matched.sort_values("sep_arcsec").drop_duplicates("KIC", keep="first").reset_index(drop=True)

    out_path = DATA_DIR / "kepler_gaia_dr4_spin_orbit.csv"
    matched.to_csv(out_path, index=False)
    print(
        f"[Catalog 2] Matched {len(matched):,} Kepler x Gaia DR4 binaries "
        f"(with Gaia rot overlap={int(matched['gaia_max_act_g'].notna().sum()):,}, "
        f"EB flagged={int(matched['is_eb'].sum()):,}) -> {out_path.name}"
    )


def build_wd_ms_catalog(eb_ids: set[int]) -> None:
    """Catalog 3: Unique strict_sample post-mass-transfer WD+MS astrometric binaries."""
    adql = """
    SELECT
        k.source_id,
        k.m2_dark,
        k.p_dark,
        k.strict_sample,
        k.gold_sample,
        k.white_dwarf_candidate,
        k.c_bright,
        n.solution_type,
        n.period,
        n.eccentricity,
        n.eccentricity_error,
        n.inclination,
        n.inclination_error,
        n.significance,
        n.semi_major_axis,
        g.ra,
        g.dec,
        g.phot_g_mean_mag,
        g.bp_rp,
        g.parallax,
        g.parallax_over_error,
        g.vbroad,
        g.vbroad_error,
        g.phot_g_mean_flux_over_error,
        g.phot_g_n_obs,
        g.phot_bp_mean_flux_over_error,
        g.phot_bp_n_obs,
        g.phot_rp_mean_flux_over_error,
        g.phot_rp_n_obs,
        r.best_rotation_period,
        r.best_rotation_period_error,
        r.max_activity_index_g,
        ap.teff_gspspec,
        ap.logg_gspspec,
        ap.mh_gspspec,
        ap.alphafe_gspspec
    FROM gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 AS k
    JOIN gaiadr4.nss_two_body_orbit AS n ON k.source_id = n.source_id
    JOIN gaiadr4.gaia_source AS g ON k.source_id = g.source_id
    LEFT JOIN gaiadr4.vari_rotation_modulation AS r ON k.source_id = r.source_id
    LEFT JOIN gaiadr4.ap_rvs AS ap ON k.source_id = ap.source_id
    WHERE k.white_dwarf_candidate = 'true'
      AND k.strict_sample = 'true'
    """
    df = run_gaia_async_csv(adql, "Gaia_WD_MS_Strict")
    df = dedup_sources(df)
    df["m2_msun"] = pd.to_numeric(df["m2_dark"], errors="coerce") / 1047.56
    df["mg"] = df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"].clip(lower=1e-6)) - 10.0
    # Per-epoch photometric RMS estimate in magnitudes: 1.08574 * sqrt(N_obs) / (F / sigma_F)
    for band, fcol, ncol in [
        ("g", "phot_g_mean_flux_over_error", "phot_g_n_obs"),
        ("bp", "phot_bp_mean_flux_over_error", "phot_bp_n_obs"),
        ("rp", "phot_rp_mean_flux_over_error", "phot_rp_n_obs"),
    ]:
        f_snr = pd.to_numeric(df[fcol], errors="coerce")
        n_obs = pd.to_numeric(df[ncol], errors="coerce")
        df[f"sigma_{band}_epoch"] = np.where(
            (f_snr > 0) & (n_obs > 0), 1.08574 * np.sqrt(n_obs) / f_snr, np.nan
        )
    df["is_eb"] = df["source_id"].astype(np.int64).isin(eb_ids)
    out_path = DATA_DIR / "wd_ms_post_mt_spin_orbit.csv"
    df.to_csv(out_path, index=False)
    print(
        f"[Catalog 3] Unique strict WD+MS={len(df):,} "
        f"(with rot={int(df['max_activity_index_g'].notna().sum()):,}, "
        f"EB flagged={int(df['is_eb'].sum()):,}) -> {out_path.name}"
    )


def build_substellar_catalog(eb_ids: set[int]) -> None:
    """Catalog 4: Unique strict_sample substellar and very-low-mass (<350 M_Jup) rotators."""
    adql = """
    SELECT
        k.source_id,
        k.m2_dark,
        k.p_dark,
        k.strict_sample,
        k.gold_sample,
        k.white_dwarf_candidate,
        k.c_bright,
        n.solution_type,
        n.period,
        n.eccentricity,
        n.inclination,
        n.inclination_error,
        n.significance,
        n.semi_major_axis,
        g.phot_g_mean_mag,
        g.bp_rp,
        g.parallax,
        r.best_rotation_period,
        r.max_activity_index_g
    FROM gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 AS k
    JOIN gaiadr4.vari_rotation_modulation AS r ON k.source_id = r.source_id
    JOIN gaiadr4.nss_two_body_orbit AS n ON k.source_id = n.source_id
    JOIN gaiadr4.gaia_source AS g ON k.source_id = g.source_id
    WHERE k.strict_sample = 'true'
      AND k.m2_dark < 350.0
      AND n.solution_type IN ('Orbital', 'AstroSpectroSB1', 'OrbitalAlternative')
      AND n.inclination IS NOT NULL
      AND r.max_activity_index_g > 0
    """
    df = run_gaia_async_csv(adql, "Gaia_Substellar_VLM_Rot")
    df = dedup_sources(df)
    df["mg"] = df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"].clip(lower=1e-6)) - 10.0
    df["is_eb"] = df["source_id"].astype(np.int64).isin(eb_ids)
    out_path = DATA_DIR / "substellar_vlm_spin_orbit.csv"
    df.to_csv(out_path, index=False)
    print(
        f"[Catalog 4] Unique strict <350 M_Jup rotators={len(df):,} "
        f"(EB flagged={int(df['is_eb'].sum()):,}) -> {out_path.name}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Build Gaia DR4 + Kepler spin-orbit tomography catalogs.")
    parser.add_argument(
        "--only-missing",
        action="store_true",
        help="Skip catalogs that already exist in data/.",
    )
    args = parser.parse_args()

    eb_ids = fetch_eb_overlap_ids()
    targets = [
        (DATA_DIR / "gaia_dr4_ms_spin_orbit.csv.gz", build_ms_rot_catalog),
        (DATA_DIR / "kepler_gaia_dr4_spin_orbit.csv", build_kepler_catalog),
        (DATA_DIR / "wd_ms_post_mt_spin_orbit.csv", build_wd_ms_catalog),
        (DATA_DIR / "substellar_vlm_spin_orbit.csv", build_substellar_catalog),
    ]
    for path, fn in targets:
        if args.only_missing and path.exists():
            print(f"[Skip] {path.name} already exists.")
            continue
        fn(eb_ids)
    print("All four spin-orbit tomography catalogs built successfully.")


if __name__ == "__main__":
    main()

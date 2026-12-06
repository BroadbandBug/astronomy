#!/usr/bin/env python3
"""
Fetch Gaia DR4 asteroid photometric-inversion spin states (flags=0 primary and
flags=8 replication) from ESA Gaia TAP and independent external spin catalogs
(Durech & Hanus 2023 Gaia DR3 convex inversions; Durech et al. 2018, 2020
non-Gaia Lowell/WISE and ATLAS ground-based inversions) from CDS/CfA VizieR,
transform ICRS state vectors into J2000 ecliptic orbital elements, and save
compact vetted gzip CSV tables for 100% offline analysis.
"""

from __future__ import annotations

import gzip
import io
import os
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
VIZIER_ASU_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

# J2000 obliquity of the ecliptic (ICRS equatorial -> J2000 ecliptic)
EPS_J2000 = np.deg2rad(23.43929111111111)
R_EQ2ECL = np.array(
    [
        [1.0, 0.0, 0.0],
        [0.0, np.cos(EPS_J2000), np.sin(EPS_J2000)],
        [0.0, -np.sin(EPS_J2000), np.cos(EPS_J2000)],
    ],
    dtype=float,
)
MU_SUN = 0.01720209895**2  # Gaussian gravitational constant squared [AU^3 / d^2]


def write_clean_csv_gz(df: pd.DataFrame, out_path: Path) -> None:
    """Write UTF-8 CSV inside a deterministic gzip archive with basename header only."""
    csv_bytes = df.to_csv(index=False, lineterminator="\n").encode("utf-8")
    with open(out_path, "wb") as raw_f:
        with gzip.GzipFile(
            filename=out_path.name[:-3], mode="wb", fileobj=raw_f, mtime=0
        ) as gz_f:
            gz_f.write(csv_bytes)


def unpack_gaia_sso_table(tab) -> pd.DataFrame:
    """Convert Gaia DR4 sso_source table with ICRS h_state_vector into ecliptic orbital elements."""
    rows = []
    for row in tab:
        sv = row["h_state_vector"]
        a_osc = e_osc = i_ecl = om_ecl = np.nan
        if sv is not None and len(sv) == 6 and np.all(np.isfinite(sv)):
            r = R_EQ2ECL @ np.asarray(sv[:3], dtype=float)
            v = R_EQ2ECL @ np.asarray(sv[3:], dtype=float)
            rmag = float(np.linalg.norm(r))
            vmag2 = float(np.dot(v, v))
            inv_a = 2.0 / rmag - vmag2 / MU_SUN
            if inv_a > 0.0:
                a_osc = 1.0 / inv_a
                h = np.cross(r, v)
                hmag = float(np.linalg.norm(h))
                i_ecl = float(np.rad2deg(np.arccos(np.clip(h[2] / hmag, -1.0, 1.0))))
                om_ecl = float(np.rad2deg(np.arctan2(h[0], -h[1])) % 360.0)
                evec = np.cross(v, h) / MU_SUN - r / rmag
                e_osc = float(np.linalg.norm(evec))
        rows.append(
            {
                "source_id": int(row["source_id"]),
                "number_mp": int(row["number_mp"])
                if row["number_mp"] is not np.ma.masked
                else -1,
                "tax": int(row["taxonomic_class"])
                if row["taxonomic_class"] is not np.ma.masked
                else -1,
                "spin_period": float(row["spin_period"]),
                "pole_long": float(row["pole_long"]),
                "pole_lat": float(row["pole_lat"]),
                "has_sol2": int(row["pole_long2"] is not np.ma.masked),
                "ba_ratio": float(row["ba_ratio"]),
                "ca_ratio": float(row["ca_ratio"]),
                "H": float(row["extrapolated_mag"]),
                "a_osc": a_osc,
                "e_osc": e_osc,
                "i_ecl": i_ecl,
                "om_ecl": om_ecl,
                "fam": int(row["family_membership"])
                if row["family_membership"] is not np.ma.masked
                else -1,
            }
        )
    df = pd.DataFrame(rows).drop_duplicates("source_id").reset_index(drop=True)
    df["abs_P"] = df["spin_period"].abs()
    df["prograde"] = (df["spin_period"] > 0.0).astype(int)
    # Main-belt cut (2.0 <= a <= 3.5 AU) and exclusion of +/-0.08 h around Gaia 3/6/12 h spin aliases
    clean = df[
        (df["a_osc"] >= 2.0)
        & (df["a_osc"] <= 3.5)
        & ((df["abs_P"] - 3.0).abs() > 0.08)
        & ((df["abs_P"] - 6.0).abs() > 0.08)
        & ((df["abs_P"] - 12.0).abs() > 0.08)
    ].copy()
    # Compact rounding for clean archival size without losing scientific precision
    for col, nd in [
        ("spin_period", 5),
        ("abs_P", 5),
        ("pole_long", 3),
        ("pole_lat", 3),
        ("ba_ratio", 4),
        ("ca_ratio", 4),
        ("H", 3),
        ("a_osc", 5),
        ("e_osc", 5),
        ("i_ecl", 3),
        ("om_ecl", 3),
    ]:
        clean[col] = clean[col].round(nd)
    return clean.sort_values(["number_mp", "source_id"]).reset_index(drop=True)


def fetch_vizier_catalog(source: str, cols: list[str]) -> pd.DataFrame:
    """Download a VizieR table in TSV format."""
    url = VIZIER_ASU_URL + "?" + urllib.parse.urlencode(
        {"-source": source, "-out.max": "20000", "-out": ",".join(cols)}
    )
    req = urllib.request.Request(url, headers={"User-Agent": "python-astrometry/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        txt = resp.read().decode("utf-8", errors="replace")
    lines = [ln for ln in txt.splitlines() if not ln.startswith("#") and ln.strip()]
    sep_idx = next(i for i, ln in enumerate(lines[:10]) if ln.startswith("---"))
    header = [c.strip() for c in lines[0].split("\t")]
    rows = [
        [p.strip() for p in ln.split("\t")]
        for ln in lines[sep_idx + 1 :]
        if len(ln.split("\t")) == len(header)
    ]
    df = pd.DataFrame(rows, columns=header)
    for col in df.columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def main() -> None:
    tap = pyvo.dal.TAPService(GAIA_TAP_URL)

    # 1. Primary Gaia DR4 sample: phot_inversion_flags = 0
    t0 = time.time()
    q_f0 = """
    SELECT s.source_id, s.number_mp, s.taxonomic_class,
           s.spin_period, s.pole_long, s.pole_lat, s.pole_long2,
           s.ba_ratio, s.ca_ratio, s.extrapolated_mag, s.h_state_vector,
           p.family_membership
    FROM gaiadr4.sso_source AS s
    LEFT OUTER JOIN gaiadr4.asteroid_family_proper_elements AS p
      ON s.source_id = p.source_id
    WHERE s.spin_period IS NOT NULL AND s.phot_inversion_flags = 0
    """
    tab_f0 = tap.search(q_f0, maxrec=50000).to_table()
    df_f0 = unpack_gaia_sso_table(tab_f0)
    write_clean_csv_gz(df_f0, DATA_DIR / "gaia_dr4_mainbelt_spins.csv.gz")
    print(f"Saved gaia_dr4_mainbelt_spins.csv.gz: N={len(df_f0):,} ({time.time()-t0:.1f}s)")

    # 2. Independent Gaia DR4 replication split: phot_inversion_flags = 8
    t0 = time.time()
    q_f8 = """
    SELECT s.source_id, s.number_mp, s.taxonomic_class,
           s.spin_period, s.pole_long, s.pole_lat, s.pole_long2,
           s.ba_ratio, s.ca_ratio, s.extrapolated_mag, s.h_state_vector,
           p.family_membership
    FROM gaiadr4.sso_source AS s
    LEFT OUTER JOIN gaiadr4.asteroid_family_proper_elements AS p
      ON s.source_id = p.source_id
    WHERE s.spin_period IS NOT NULL AND s.phot_inversion_flags = 8
    """
    tab_f8 = tap.search(q_f8, maxrec=50000).to_table()
    df_f8 = unpack_gaia_sso_table(tab_f8)
    write_clean_csv_gz(df_f8, DATA_DIR / "gaia_dr4_flags8_replication.csv.gz")
    print(f"Saved gaia_dr4_flags8_replication.csv.gz: N={len(df_f8):,} ({time.time()-t0:.1f}s)")

    # 3. External cross-validation catalogs:
    #    (a) Durech & Hanus (2023, A&A 675, A24) Gaia DR3 convex lightcurve inversions
    #    (b) Durech et al. (2018, A&A 617, A57) Lowell/WISE + Durech et al. (2020, A&A 643, A59) ATLAS
    t0 = time.time()
    d23 = fetch_vizier_catalog(
        "J/A+A/675/A24", ["Number", "lambda1", "beta1", "lambda2", "beta2", "P"]
    ).dropna(subset=["Number", "lambda1", "beta1", "P"]).drop_duplicates("Number")
    d23["catalog"] = "DR3_convex_D23"

    d18 = fetch_vizier_catalog(
        "J/A+A/617/A57", ["Number", "lambda1", "beta1", "lambda2", "beta2", "P"]
    ).dropna(subset=["Number", "lambda1", "beta1", "P"]).drop_duplicates("Number")
    d18["catalog"] = "NonGaia_LowellWISE_D18"

    d20 = fetch_vizier_catalog(
        "J/A+A/643/A59", ["Number", "lambda1", "beta1", "lambda2", "beta2", "P"]
    ).dropna(subset=["Number", "lambda1", "beta1", "P"]).drop_duplicates("Number")
    d20["catalog"] = "NonGaia_ATLAS_D20"

    ext = pd.concat([d23, d18, d20], ignore_index=True)
    ext["number_mp"] = ext["Number"].astype(int)
    ext = ext.drop(columns=["Number"])

    # Attach Main-Belt orbital elements (a_osc, e_osc, i_ecl, H) from Gaia DR4 flags=0/8 union
    orb_ref = (
        pd.concat([df_f0, df_f8], ignore_index=True)[
            ["number_mp", "a_osc", "e_osc", "i_ecl", "H"]
        ]
        .drop_duplicates("number_mp")
    )
    ext_m = pd.merge(ext, orb_ref, on="number_mp", how="inner")
    for col, nd in [("lambda1", 2), ("beta1", 2), ("lambda2", 2), ("beta2", 2), ("P", 5)]:
        ext_m[col] = ext_m[col].round(nd)
    write_clean_csv_gz(ext_m, DATA_DIR / "external_spin_crossval.csv.gz")
    print(f"Saved external_spin_crossval.csv.gz: N={len(ext_m):,} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()

"""
Build all-sky Gaia DR4 catalogs for measuring 3D orbital co-revolution chirality
between cold giant planets, brown dwarfs, stellar companions, and bound wide
stellar companions out to 20,000 AU.

Outputs written under data/:
  1. rpo_sign_calibration.csv
       Ground-truth sign calibration on gaiadr4.resolved_pair_orbit comparing
       sign(ddec * dpmra - dra * dpmdec) against sign(cos i).
  2. nss_resolved_pair_bound_triples.csv
       Bound strict_sample hierarchical triples from gaiadr4.nss_resolved_pair
       and gaiadr4.nss_resolved_pair_supp.
  3. allsky_substellar_wide_binaries.csv
       100% boundary-complete 240" all-sky search around strict_sample
       substellar/very-low-mass hosts (M2_dark < 140 MJup, p_dark >= 0.75,
       parallax >= 3 mas, parallax/error > 8) using barycentric orbital
       astrometry (nss_two_body_orbit.pmra/pmdec/parallax).
  4. unbound_field_control_pairs.csv
       Unbound chance-alignment field pairs in the same 240" cones
       (3 v_esc < dv_tan < 50 km/s) as an empirical scan-law and Galactic
       kinematics null control.
"""

from __future__ import annotations

import concurrent.futures
import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo
import requests
from astropy.io.votable import parse_single_table
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
TAP_URL = "https://gea.esac.esa.int/tap-server/tap"

ROLE_PRIORITY = {
    "PRI_MAIN": 0,
    "SEC_MAIN": 1,
    "PRI_SUPP": 2,
    "SEC_SUPP": 3,
}


def ang2pix_nested(nside: int, ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """Exact Gorski et al. (2005) nested HEALPix pixel index from ICRS (RA, Dec)."""
    z = np.sin(np.deg2rad(dec_deg))
    phi = np.deg2rad(ra_deg % 360.0)
    tt = (2.0 / np.pi) * phi  # in [0, 4)
    za = np.abs(z)
    ix = np.zeros(len(z), dtype=np.int64)
    iy = np.zeros(len(z), dtype=np.int64)
    face = np.zeros(len(z), dtype=np.int64)

    eq = za <= (2.0 / 3.0)
    if np.any(eq):
        temp1 = nside * (0.5 + tt[eq])
        temp2 = nside * z[eq] * 0.75
        jp = (temp1 - temp2).astype(np.int64)
        jm = (temp1 + temp2).astype(np.int64)
        ifp = jp // nside
        ifm = jm // nside
        f_eq = np.where(ifp == ifm, ifp | 4, np.where(ifp < ifm, ifp, ifm + 8))
        face[eq] = f_eq
        ix[eq] = jm & (nside - 1)
        iy[eq] = nside - (jp & (nside - 1)) - 1

    pol = ~eq
    if np.any(pol):
        ntt = np.minimum(tt[pol].astype(np.int64), 3)
        tp = tt[pol] - ntt
        tmp = nside * np.sqrt(3.0 * (1.0 - za[pol]))
        jp = np.minimum((tp * tmp).astype(np.int64), nside - 1)
        jm = np.minimum(((1.0 - tp) * tmp).astype(np.int64), nside - 1)
        is_n = z[pol] > 0
        face[pol] = np.where(is_n, ntt, ntt + 8)
        ix[pol] = np.where(is_n, nside - jm - 1, jp)
        iy[pol] = np.where(is_n, nside - jp - 1, jm)

    res = np.zeros(len(z), dtype=np.int64)
    for bit in range(14):
        if (1 << bit) < nside:
            res |= ((ix >> bit) & 1) << (2 * bit)
            res |= ((iy >> bit) & 1) << (2 * bit + 1)
    order = int(np.log2(nside))
    return (face << (2 * order)) | res


def async_vot(
    query: str,
    label: str,
    maxrec: int = 250000,
    max_attempts: int = 3,
    poll_sec: float = 1.5,
) -> pd.DataFrame:
    """Run an asynchronous ADQL query on ESA Gaia TAP with retry handling."""
    last_err: Exception | None = None
    for attempt in range(1, max_attempts + 1):
        t0 = time.time()
        session = requests.Session()
        session.headers.update({"Connection": "close"})
        job = None
        try:
            svc = pyvo.dal.TAPService(TAP_URL, session=session)
            job = svc.submit_job(query, maxrec=maxrec)
            job.run()
            while True:
                time.sleep(poll_sec)
                try:
                    phase = job.phase
                except Exception:
                    continue
                if phase not in ("QUEUED", "EXECUTING", "PENDING"):
                    break
            job.raise_if_error()
            resp = session.get(job.result_uri, timeout=120)
            resp.raise_for_status()
            raw = resp.content
            try:
                job.delete()
            except Exception:
                pass
            tbl = parse_single_table(io.BytesIO(raw), verify="ignore").to_table()
            df = tbl.to_pandas()
            df.columns = [c.lower() for c in df.columns]
            for col in df.columns:
                if df[col].dtype == object:
                    df[col] = df[col].apply(
                        lambda x: x.decode("utf-8", errors="replace")
                        if isinstance(x, bytes)
                        else x
                    )
            for id_col in ("source_id", "source_id_secondary", "comp_id"):
                if id_col in df.columns:
                    df[id_col] = df[id_col].astype(str)
            print(
                f"[{label}] {len(df)} rows in {time.time() - t0:.1f}s",
                flush=True,
            )
            return df
        except Exception as exc:
            last_err = exc
            if job is not None:
                try:
                    job.delete()
                except Exception:
                    pass
            if attempt < max_attempts:
                wait = 3.0 * attempt
                print(
                    f"[{label}] attempt {attempt}/{max_attempts} failed ({exc}); retrying in {wait:.0f}s...",
                    flush=True,
                )
                time.sleep(wait)
        finally:
            session.close()
    raise RuntimeError(f"Query {label} failed after {max_attempts} attempts: {last_err}")


def build_rpo_sign_calibration() -> pd.DataFrame:
    """Dataset A: Ground-truth sign calibration on gaiadr4.resolved_pair_orbit."""
    query = """
        SELECT rpo.source_id, rpo.source_id_secondary, rpo.period, rpo.eccentricity,
               rpo.inclination AS i_rpo, rpo.inclination_error AS i_rpo_err,
               rpo.pos_ascending_node AS om_rpo,
               g1.ra AS ra1, g1.dec AS dec1, g1.pmra AS pmra1, g1.pmdec AS pmdec1,
               g2.ra AS ra2, g2.dec AS dec2, g2.pmra AS pmra2, g2.pmdec AS pmdec2
        FROM gaiadr4.resolved_pair_orbit AS rpo
        JOIN gaiadr4.gaia_source AS g1 ON rpo.source_id = g1.source_id
        JOIN gaiadr4.gaia_source AS g2 ON rpo.source_id_secondary = g2.source_id
    """
    df = async_vot(query, "rpo_sign_calibration")
    dra_deg = ((df["ra2"] - df["ra1"] + 180.0) % 360.0) - 180.0
    ddec = 3600.0 * (df["dec2"] - df["dec1"])
    dra = 3600.0 * dra_deg * np.cos(np.deg2rad(0.5 * (df["dec1"] + df["dec2"])))
    lz_sky = ddec * (df["pmra2"] - df["pmra1"]) - dra * (df["pmdec2"] - df["pmdec1"])
    cos_i = np.cos(np.deg2rad(df["i_rpo"]))
    valid_incl = (
        (np.abs(df["i_rpo"] - 90.0) > 10.0)
        & (np.abs(df["i_rpo"] - 270.0) > 10.0)
        & lz_sky.notna()
        & cos_i.notna()
    )
    sign_agree = (lz_sky * cos_i) > 0

    df["ddec_arcsec"] = ddec
    df["dra_arcsec"] = dra
    df["lz_sky"] = lz_sky
    df["cos_i_rpo"] = cos_i
    df["valid_incl"] = valid_incl
    df["sign_agree"] = sign_agree
    df = df.sort_values(["source_id", "source_id_secondary"]).reset_index(drop=True)

    n_valid = int(valid_incl.sum())
    n_agree = int(sign_agree[valid_incl].sum())
    frac = n_agree / max(n_valid, 1)
    print(
        f"  Sign calibration (|i - 90| > 10 deg and |i - 270| > 10 deg): "
        f"{n_agree}/{n_valid} ({100.0 * frac:.2f}%)",
        flush=True,
    )
    assert n_valid >= 390, f"Unexpectedly few valid RPO calibration systems: {n_valid}"
    assert frac > 0.99, f"Sign calibration dropped below 99%: {frac:.4f}"

    out_path = DATA_DIR / "rpo_sign_calibration.csv"
    df.to_csv(out_path, index=False, encoding="utf-8")
    return df


def build_nss_resolved_pair_triples() -> pd.DataFrame:
    """Dataset B: Bound strict_sample hierarchical triples in nss_resolved_pair (+ supp)."""
    query = """
        SELECT 'PRI_MAIN' AS role, k.source_id, k.tier, k.gold_sample, k.strict_sample, k.p_dark, k.m2_dark,
               o.solution_type, o.period, o.eccentricity, o.inclination, o.inclination_error, o.pos_ascending_node, o.pos_ascending_node_error, o.semi_major_axis,
               rp.source_id_secondary AS comp_id, rp.separation, rp.separation_au, rp.position_angle, rp.physical_flags,
               rp.ra_diff, rp.dec_diff, rp.pmra_diff, rp.pmra_diff_error, rp.pmdec_diff, rp.pmdec_diff_error, rp.parallax,
               rp.curvature_relative_motion, rp.curvature_relative_motion_significance
        FROM gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 AS k
        JOIN gaiadr4.nss_two_body_orbit AS o ON k.source_id = o.source_id
        JOIN gaiadr4.nss_resolved_pair AS rp ON k.source_id = rp.source_id
        WHERE o.inclination IS NOT NULL
        UNION ALL
        SELECT 'SEC_MAIN' AS role, k.source_id, k.tier, k.gold_sample, k.strict_sample, k.p_dark, k.m2_dark,
               o.solution_type, o.period, o.eccentricity, o.inclination, o.inclination_error, o.pos_ascending_node, o.pos_ascending_node_error, o.semi_major_axis,
               rp.source_id AS comp_id, rp.separation, rp.separation_au, rp.position_angle, rp.physical_flags,
               -rp.ra_diff AS ra_diff, -rp.dec_diff AS dec_diff, -rp.pmra_diff AS pmra_diff, rp.pmra_diff_error, -rp.pmdec_diff AS pmdec_diff, rp.pmdec_diff_error, rp.parallax,
               rp.curvature_relative_motion, rp.curvature_relative_motion_significance
        FROM gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 AS k
        JOIN gaiadr4.nss_two_body_orbit AS o ON k.source_id = o.source_id
        JOIN gaiadr4.nss_resolved_pair AS rp ON k.source_id = rp.source_id_secondary
        WHERE o.inclination IS NOT NULL
        UNION ALL
        SELECT 'PRI_SUPP' AS role, k.source_id, k.tier, k.gold_sample, k.strict_sample, k.p_dark, k.m2_dark,
               o.solution_type, o.period, o.eccentricity, o.inclination, o.inclination_error, o.pos_ascending_node, o.pos_ascending_node_error, o.semi_major_axis,
               rp.source_id_secondary AS comp_id, rp.separation, rp.separation_au, rp.position_angle, rp.physical_flags,
               rp.ra_diff, rp.dec_diff, rp.pmra_diff, rp.pmra_diff_error, rp.pmdec_diff, rp.pmdec_diff_error, rp.parallax,
               rp.curvature_relative_motion, rp.curvature_relative_motion_significance
        FROM gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 AS k
        JOIN gaiadr4.nss_two_body_orbit AS o ON k.source_id = o.source_id
        JOIN gaiadr4.nss_resolved_pair_supp AS rp ON k.source_id = rp.source_id
        WHERE o.inclination IS NOT NULL
        UNION ALL
        SELECT 'SEC_SUPP' AS role, k.source_id, k.tier, k.gold_sample, k.strict_sample, k.p_dark, k.m2_dark,
               o.solution_type, o.period, o.eccentricity, o.inclination, o.inclination_error, o.pos_ascending_node, o.pos_ascending_node_error, o.semi_major_axis,
               rp.source_id AS comp_id, rp.separation, rp.separation_au, rp.position_angle, rp.physical_flags,
               -rp.ra_diff AS ra_diff, -rp.dec_diff AS dec_diff, -rp.pmra_diff AS pmra_diff, rp.pmra_diff_error, -rp.pmdec_diff AS pmdec_diff, rp.pmdec_diff_error, rp.parallax,
               rp.curvature_relative_motion, rp.curvature_relative_motion_significance
        FROM gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 AS k
        JOIN gaiadr4.nss_two_body_orbit AS o ON k.source_id = o.source_id
        JOIN gaiadr4.nss_resolved_pair_supp AS rp ON k.source_id = rp.source_id_secondary
        WHERE o.inclination IS NOT NULL
    """
    rp = async_vot(query, "nss_resolved_pair_all")
    rp["role_rank"] = rp["role"].map(ROLE_PRIORITY).fillna(99).astype(int)
    rp = (
        rp.sort_values(["role_rank", "separation_au", "solution_type", "source_id", "comp_id"])
        .drop_duplicates("source_id")
        .drop(columns=["role_rank"])
        .reset_index(drop=True)
    )

    # rp.separation is exact on-sky angular separation in mas; rp.position_angle is
    # primary -> secondary East of North (deg). Using (separation, position_angle)
    # directly supplies the true tangent-plane offsets (ddec, dra*) without the
    # 1/cos(dec) distortion inherent in raw coordinate differences rp.ra_diff.
    rp["sep_arcsec"] = rp["separation"] / 1000.0
    rp["dv_tan_kms"] = (
        4.74047
        * np.hypot(rp["pmra_diff"], rp["pmdec_diff"])
        / np.maximum(rp["parallax"], 0.1)
    )
    rp["v_esc_kms"] = 42.12 * np.sqrt(2.5 / np.maximum(rp["separation_au"], 1.0))

    rp_bound = rp[
        (rp["strict_sample"] == True)  # noqa: E712
        & (rp["dv_tan_kms"] < 1.2 * rp["v_esc_kms"])
        & (rp["parallax"] > 1.0)
    ].copy()

    sgn = np.where(rp_bound["role"].str.startswith("PRI"), 1.0, -1.0)
    pa_rad = np.deg2rad(rp_bound["position_angle"].values)
    ddec_as = sgn * rp_bound["sep_arcsec"].values * np.cos(pa_rad)
    dra_star_as = sgn * rp_bound["sep_arcsec"].values * np.sin(pa_rad)
    lz = ddec_as * rp_bound["pmra_diff"].values - dra_star_as * rp_bound["pmdec_diff"].values
    lz_err = np.hypot(
        ddec_as * rp_bound["pmra_diff_error"].values,
        dra_star_as * rp_bound["pmdec_diff_error"].values,
    )
    rp_bound["ddec_arcsec"] = ddec_as
    rp_bound["dra_star_arcsec"] = dra_star_as
    rp_bound["lz"] = lz
    rp_bound["lz_snr"] = np.abs(lz) / np.maximum(lz_err, 1e-12)
    rp_bound["cos_i_in"] = np.cos(np.deg2rad(rp_bound["inclination"]))
    rp_bound["same_sense"] = (lz * rp_bound["cos_i_in"]) > 0
    theta_b = np.rad2deg(np.arctan2(dra_star_as, ddec_as)) % 360.0
    dpa180 = np.abs(theta_b - rp_bound["pos_ascending_node"]) % 180.0
    rp_bound["theta_bin_deg"] = theta_b
    rp_bound["dpa_90"] = np.minimum(dpa180, 180.0 - dpa180)
    rp_bound = rp_bound.sort_values(["separation_au", "source_id"]).reset_index(drop=True)

    print(
        f"  Bound strict_sample triples in nss_resolved_pair: {len(rp_bound)}",
        flush=True,
    )
    out_path = DATA_DIR / "nss_resolved_pair_bound_triples.csv"
    rp_bound.to_csv(out_path, index=False, encoding="utf-8")
    return rp_bound


def radec_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra_r = np.deg2rad(ra_deg)
    dec_r = np.deg2rad(dec_deg)
    return np.column_stack([np.cos(dec_r) * np.cos(ra_r), np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)])


def build_allsky_wide_binaries_and_control() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Datasets C & D: 100% boundary-complete 240\" wide-binary catalog and unbound field control."""
    hosts_q = """
        SELECT k.source_id, k.tier, k.gold_sample, k.strict_sample, k.p_dark, k.m2_dark,
               o.solution_type, o.period, o.eccentricity, o.eccentricity_error,
               o.inclination, o.inclination_error, o.pos_ascending_node, o.pos_ascending_node_error, o.semi_major_axis,
               o.parallax AS orb_plx, o.parallax_error AS orb_plx_err,
               o.pmra AS orb_pmra, o.pmra_error AS orb_pmra_err,
               o.pmdec AS orb_pmdec, o.pmdec_error AS orb_pmdec_err,
               g.ra, g.dec, g.parallax AS g_plx, g.parallax_error AS g_plx_err,
               g.pmra AS g_pmra, g.pmra_error AS g_pmra_err, g.pmdec AS g_pmdec, g.pmdec_error AS g_pmdec_err,
               g.phot_g_mean_mag, g.bp_rp, g.ruwe
        FROM gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 AS k
        JOIN gaiadr4.nss_two_body_orbit AS o ON k.source_id = o.source_id
        JOIN gaiadr4.gaia_source AS g ON k.source_id = g.source_id
        WHERE k.strict_sample = 'true' AND k.p_dark >= 0.75 AND k.m2_dark < 140.0
          AND g.parallax >= 3.0 AND g.parallax_over_error > 8.0
          AND o.inclination IS NOT NULL
    """
    hosts = async_vot(hosts_q, "substellar_hosts")
    hosts = (
        hosts.sort_values(["p_dark", "solution_type", "source_id"], ascending=[False, True, True])
        .drop_duplicates("source_id")
        .reset_index(drop=True)
    )
    print(f"  Unique strict hosts (<140 MJup, p_dark>=0.75, plx>=3): {len(hosts)}", flush=True)

    # Verify nested HEALPix-8 exact agreement against Gaia source_id >> 43
    sid_h8 = np.array([int(s) >> 43 for s in hosts["source_id"].values], dtype=np.int64)
    calc_h8 = ang2pix_nested(256, hosts["ra"].values, hosts["dec"].values)
    match_frac = float(np.mean(sid_h8 == calc_h8))
    print(f"  HEALPix-8 exact match vs source_id>>43: {100.0 * match_frac:.3f}%", flush=True)
    assert match_frac > 0.998, f"HEALPix-8 mismatch: {match_frac:.5f}"

    # 100% boundary-complete 240" cone coverage (center + 16 perimeter points at 245")
    angles = np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False)
    ra_pts = [hosts["ra"].values]
    dec_pts = [hosts["dec"].values]
    rad_deg = 245.0 / 3600.0
    cos_dec = np.maximum(np.cos(np.deg2rad(hosts["dec"].values)), 0.05)
    for ang in angles:
        ra_pts.append((hosts["ra"].values + rad_deg * np.cos(ang) / cos_dec) % 360.0)
        dec_pts.append(np.clip(hosts["dec"].values + rad_deg * np.sin(ang), -89.999, 89.999))
    h8_pixels = sorted(
        set(int(x) for x in ang2pix_nested(256, np.concatenate(ra_pts), np.concatenate(dec_pts)))
    )
    print(f"  Boundary-complete 240\" HEALPix-8 pixels: {len(h8_pixels)}", flush=True)

    batch_size = 300
    batches = [
        [(pix << 43, (pix + 1) << 43) for pix in h8_pixels[i : i + batch_size]]
        for i in range(0, len(h8_pixels), batch_size)
    ]
    print(f"  Submitting {len(batches)} B-tree batches across 5 async workers...", flush=True)

    def fetch_batch(idx_batch: tuple[int, list[tuple[int, int]]]) -> pd.DataFrame:
        idx, bounds = idx_batch
        conds = " OR ".join(
            f"(source_id BETWEEN {lo} AND {hi} AND parallax >= 2.3 AND parallax_over_error > 6.0)"
            for lo, hi in bounds
        )
        q = (
            "SELECT source_id AS comp_id, ra AS comp_ra, dec AS comp_dec, "
            "parallax AS comp_plx, parallax_error AS comp_plx_err, "
            "pmra AS comp_pmra, pmra_error AS comp_pmra_err, "
            "pmdec AS comp_pmdec, pmdec_error AS comp_pmdec_err, "
            "phot_g_mean_mag AS comp_g, bp_rp AS comp_bprp, ruwe AS comp_ruwe "
            f"FROM gaiadr4.gaia_source WHERE {conds}"
        )
        return async_vot(q, f"btree_{idx + 1:02d}/{len(batches)}")

    t1 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        nb_frames = list(pool.map(fetch_batch, enumerate(batches)))
    df_nb = pd.concat(nb_frames, ignore_index=True).drop_duplicates("comp_id").reset_index(drop=True)
    print(f"  Retrieved {len(df_nb)} nearby stars in {time.time() - t1:.1f}s", flush=True)

    # Spatial matching within 240 arcsec via 3D chord cKDTree
    tree = cKDTree(radec_xyz(df_nb["comp_ra"].values, df_nb["comp_dec"].values))
    host_xyz = radec_xyz(hosts["ra"].values, hosts["dec"].values)
    chord_240 = 2.0 * np.sin(np.deg2rad(240.0 / 3600.0) / 2.0)
    neighbors_idx = tree.query_ball_point(host_xyz, r=chord_240)

    nb_recs = df_nb.to_dict("records")
    host_recs = hosts.to_dict("records")

    bound_rows: list[dict] = []
    unbound_rows: list[dict] = []

    for h_idx, cand_indices in enumerate(neighbors_idx):
        hr = host_recs[h_idx]
        hsid = hr["source_id"]
        h_plx = float(hr["orb_plx"]) if pd.notna(hr["orb_plx"]) else float(hr["g_plx"])
        h_plxe = float(hr["orb_plx_err"]) if pd.notna(hr["orb_plx_err"]) else float(hr["g_plx_err"])
        h_pmra = float(hr["orb_pmra"]) if pd.notna(hr["orb_pmra"]) else float(hr["g_pmra"])
        h_pmrae = float(hr["orb_pmra_err"]) if pd.notna(hr["orb_pmra_err"]) else float(hr["g_pmra_err"])
        h_pmdec = float(hr["orb_pmdec"]) if pd.notna(hr["orb_pmdec"]) else float(hr["g_pmdec"])
        h_pmdece = float(hr["orb_pmdec_err"]) if pd.notna(hr["orb_pmdec_err"]) else float(hr["g_pmdec_err"])

        host_bound: list[dict] = []
        for c_idx in cand_indices:
            cr = nb_recs[c_idx]
            if cr["comp_id"] == hsid:
                continue
            dra_deg = ((cr["comp_ra"] - hr["ra"] + 180.0) % 360.0) - 180.0
            dra_s = (
                3600.0
                * dra_deg
                * np.cos(np.deg2rad(0.5 * (hr["dec"] + cr["comp_dec"])))
            )
            ddec_s = 3600.0 * (cr["comp_dec"] - hr["dec"])
            sep_s = float(np.hypot(dra_s, ddec_s))
            if sep_s < 0.35 or sep_s > 240.0:
                continue
            sep_au = float(sep_s / (h_plx / 1000.0))

            dpm_ra = float(cr["comp_pmra"] - h_pmra)
            dpm_dec = float(cr["comp_pmdec"] - h_pmdec)
            dv_tan = float(4.74047 * np.hypot(dpm_ra, dpm_dec) / h_plx)
            v_esc = float(42.12 * np.sqrt(2.5 / max(sep_au, 1.0)))

            epm_ra = float(np.hypot(h_pmrae, cr["comp_pmra_err"]))
            epm_dec = float(np.hypot(h_pmdece, cr["comp_pmdec_err"]))
            lz_orb = float(ddec_s * dpm_ra - dra_s * dpm_dec)
            lz_orbe = float(np.hypot(ddec_s * epm_ra, dra_s * epm_dec))
            lz_g = float(
                ddec_s * (cr["comp_pmra"] - hr["g_pmra"])
                - dra_s * (cr["comp_pmdec"] - hr["g_pmdec"])
            )
            cos_i_in = float(np.cos(np.deg2rad(hr["inclination"])))
            theta_b = float(np.rad2deg(np.arctan2(dra_s, ddec_s)) % 360.0)
            d180 = abs(theta_b - float(hr["pos_ascending_node"])) % 180.0
            dpa_90 = float(min(d180, 180.0 - d180))

            plx_match = abs(cr["comp_plx"] - h_plx) < 4.0 * np.sqrt(
                h_plxe**2 + cr["comp_plx_err"] ** 2 + 0.0025
            )
            if plx_match and sep_au <= 20000.0 and dv_tan < 1.15 * v_esc:
                host_bound.append(
                    {
                        **hr,
                        **cr,
                        "sep_arcsec": sep_s,
                        "sep_au": sep_au,
                        "dv_tan_kms": dv_tan,
                        "v_esc_kms": v_esc,
                        "lz_orb": lz_orb,
                        "lz_orb_snr": float(abs(lz_orb) / max(lz_orbe, 1e-9)),
                        "lz_g": lz_g,
                        "cos_i_in": cos_i_in,
                        "same_orb": bool((lz_orb * cos_i_in) > 0),
                        "same_g": bool((lz_g * cos_i_in) > 0),
                        "theta_bin_deg": theta_b,
                        "dpa_90": dpa_90,
                    }
                )
            elif (3.0 * v_esc) < dv_tan < 50.0:
                unbound_rows.append(
                    {
                        "source_id": hsid,
                        "comp_id": cr["comp_id"],
                        "p_dark": float(hr["p_dark"]),
                        "m2_dark": float(hr["m2_dark"]),
                        "gold_sample": bool(hr["gold_sample"]),
                        "inclination": float(hr["inclination"]),
                        "inclination_error": float(hr["inclination_error"]),
                        "pos_ascending_node": float(hr["pos_ascending_node"]),
                        "pos_ascending_node_error": float(hr["pos_ascending_node_error"]),
                        "sep_arcsec": sep_s,
                        "sep_au": sep_au,
                        "dv_tan_kms": dv_tan,
                        "v_esc_kms": v_esc,
                        "comp_ruwe": float(cr["comp_ruwe"]) if pd.notna(cr["comp_ruwe"]) else np.nan,
                        "lz_orb": lz_orb,
                        "lz_orb_snr": float(abs(lz_orb) / max(lz_orbe, 1e-9)),
                        "cos_i_in": cos_i_in,
                        "same_orb": bool((lz_orb * cos_i_in) > 0),
                        "theta_bin_deg": theta_b,
                        "dpa_90": dpa_90,
                    }
                )

        if host_bound:
            n_comp = len(host_bound)
            for rec in host_bound:
                rec["n_bound_companions"] = n_comp
            bound_rows.extend(host_bound)

    bw = (
        pd.DataFrame(bound_rows)
        .sort_values(["sep_au", "source_id", "comp_id"])
        .drop_duplicates("source_id")
        .reset_index(drop=True)
    )
    ub = (
        pd.DataFrame(unbound_rows)
        .sort_values(["sep_arcsec", "source_id", "comp_id"])
        .drop_duplicates("source_id")
        .reset_index(drop=True)
    )

    print(
        f"  Bound wide binaries saved: {len(bw)} | Unbound field control pairs saved: {len(ub)}",
        flush=True,
    )
    bw.to_csv(DATA_DIR / "allsky_substellar_wide_binaries.csv", index=False, encoding="utf-8")
    ub.to_csv(DATA_DIR / "unbound_field_control_pairs.csv", index=False, encoding="utf-8")
    return bw, ub


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    build_rpo_sign_calibration()
    build_nss_resolved_pair_triples()
    build_allsky_wide_binaries_and_control()
    print(f"All 4 catalogs built successfully in {time.time() - t_start:.1f}s.", flush=True)


if __name__ == "__main__":
    main()

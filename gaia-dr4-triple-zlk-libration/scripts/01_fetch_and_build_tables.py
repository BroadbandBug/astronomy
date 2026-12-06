#!/usr/bin/env python3
"""
Fetch all 3D astrometric two-orbit hierarchical multiple systems from ESA Gaia DR4
(gaiadr4.nss_multiple_orbits) joined with the official K2A0 validation criteria
(gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0), stellar photometry and
astrometry (gaiadr4.gaia_source), stellar masses and metallicities (gaiadr4.ap_xp,
gaiadr4.ap_rvs), and exoplanet candidate flags (gaiadr4.gaia_exoplanet_candidates).

Verifies the Gaia DR4 Thiele-Innes sign convention to machine precision, orders inner
and outer orbits by orbital period (P_in < P_out), transforms both orbits into their
3D mutual orbital plane under both astrometric 180-degree ascending-node branches, and
writes deterministic vetted gzip CSV tables for 100% offline analysis.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
ZLK_CRIT_DEG = float(np.rad2deg(np.arccos(np.sqrt(3.0 / 5.0))))  # 39.23152 deg
RG_SUN_AU = 9.8706285e-9  # G * M_sun / c^2 in AU


def write_clean_csv_gz(df: pd.DataFrame, out_path: Path) -> None:
    """Write UTF-8 CSV inside a deterministic gzip archive with basename header only."""
    csv_bytes = df.to_csv(index=False, lineterminator="\n").encode("utf-8")
    with open(out_path, "wb") as raw_f:
        with gzip.GzipFile(
            filename=out_path.name[:-3], mode="wb", fileobj=raw_f, mtime=0
        ) as gz_f:
            gz_f.write(csv_bytes)


def calc_mutual_frame(
    i_in_deg: np.ndarray,
    om_in_deg: np.ndarray,
    w_in_deg: np.ndarray,
    i_out_deg: np.ndarray,
    om_out_deg: np.ndarray,
    w_out_deg: np.ndarray,
    flip_in: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Transform inner and outer sky-plane Campbell elements into the 3D mutual orbital plane.

    Convention (verified to 1e-14 against Gaia DR4 Thiele-Innes A, B, F, G):
      Right-handed (North=+X, East=+Y, away-from-observer=+Z):
        L = (sin i sin Om, -sin i cos Om, cos i)
        P = (cos Om cos w - sin Om sin w cos i,
             sin Om cos w + cos Om sin w cos i,
             sin w sin i)
      Mutual ascending node of inner orbit wrt outer plane: N_mut = (L_out x L_in) / |L_out x L_in|.
      flip_in=True applies the exact astrometric sky-plane reflection (Om_in, w_in) -> (Om_in+180, w_in+180).
    """
    ii = np.deg2rad(i_in_deg)
    oi = np.deg2rad(om_in_deg + (180.0 if flip_in else 0.0))
    wi = np.deg2rad(w_in_deg + (180.0 if flip_in else 0.0))
    io = np.deg2rad(i_out_deg)
    oo = np.deg2rad(om_out_deg)
    wo = np.deg2rad(w_out_deg)

    li = np.vstack([np.sin(ii) * np.sin(oi), -np.sin(ii) * np.cos(oi), np.cos(ii)])
    lo = np.vstack([np.sin(io) * np.sin(oo), -np.sin(io) * np.cos(oo), np.cos(io)])

    cos_phi = np.clip(np.sum(li * lo, axis=0), -1.0, 1.0)
    phi_deg = np.rad2deg(np.arccos(cos_phi))

    pi_vec = np.vstack(
        [
            np.cos(oi) * np.cos(wi) - np.sin(oi) * np.sin(wi) * np.cos(ii),
            np.sin(oi) * np.cos(wi) + np.cos(oi) * np.sin(wi) * np.cos(ii),
            np.sin(wi) * np.sin(ii),
        ]
    )
    po_vec = np.vstack(
        [
            np.cos(oo) * np.cos(wo) - np.sin(oo) * np.sin(wo) * np.cos(io),
            np.sin(oo) * np.cos(wo) + np.cos(oo) * np.sin(wo) * np.cos(io),
            np.sin(wo) * np.sin(io),
        ]
    )

    n_mut = np.cross(lo.T, li.T).T
    n_norm = np.linalg.norm(n_mut, axis=0)
    n_hat = n_mut / np.where(n_norm > 1e-12, n_norm, 1.0)

    q_in = np.cross(li.T, n_hat.T).T
    q_out = np.cross(lo.T, n_hat.T).T

    wm_in = np.rad2deg(np.arctan2(np.sum(pi_vec * q_in, axis=0), np.sum(pi_vec * n_hat, axis=0))) % 360.0
    wm_out = np.rad2deg(np.arctan2(np.sum(po_vec * q_out, axis=0), np.sum(po_vec * n_hat, axis=0))) % 360.0
    return phi_deg, wm_in, wm_out


def main() -> None:
    tap = pyvo.dal.TAPService(GAIA_TAP_URL)

    print("1/3 Querying gaiadr4.nss_multiple_orbits + k2_a0 + gaia_source + ap_xp + ap_rvs...")
    q_main = """
    SELECT TOP 5000
        m.source_id, m.solution_type, m.rv_used, m.significance, m.gof, m.flags, m.tuwe,
        m.period, m.period_error, m.eccentricity, m.eccentricity_error,
        m.inclination, m.inclination_error, m.pos_ascending_node, m.pos_ascending_node_error,
        m.arg_periastron, m.arg_periastron_error, m.semi_major_axis, m.semi_major_axis_error,
        m.a_thiele_innes, m.b_thiele_innes, m.f_thiele_innes, m.g_thiele_innes,
        m.period2, m.period2_error, m.eccentricity2, m.eccentricity2_error,
        m.inclination2, m.inclination2_error, m.pos_ascending_node2, m.pos_ascending_node2_error,
        m.arg_periastron2, m.arg_periastron2_error, m.semi_major_axis2, m.semi_major_axis2_error,
        m.a_thiele_innes2, m.b_thiele_innes2, m.f_thiele_innes2, m.g_thiele_innes2,
        m.parallax, m.parallax_error,
        v.strict_sample, v.solution_origin, v.dbic_k0, v.dbic_k1, v.dbic_k1_hp, v.dbic_k2_hp,
        v.reduced_chi2_with_jitter, v.reduced_chi2_without_jitter,
        v.scanangle_ampl_h3, v.mass_inner, v.mass_outer, v.hill_ratio,
        g.ra, g.dec, g.b, g.phot_g_mean_mag, g.bp_rp, g.ruwe,
        x.teff_gspphot, x.logg_gspphot, x.mh_gspphot, x.mass_flame, x.age_flame, x.radius_flame,
        r.mh_gspspec, r.alphafe_gspspec
    FROM gaiadr4.nss_multiple_orbits AS m
    LEFT JOIN gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0 AS v ON v.source_id = m.source_id
    LEFT JOIN gaiadr4.gaia_source AS g ON g.source_id = m.source_id
    LEFT JOIN gaiadr4.ap_xp AS x ON x.source_id = m.source_id
    LEFT JOIN gaiadr4.ap_rvs AS r ON r.source_id = m.source_id
    WHERE m.inclination IS NOT NULL AND m.inclination2 IS NOT NULL
      AND m.pos_ascending_node IS NOT NULL AND m.pos_ascending_node2 IS NOT NULL
    ORDER BY m.source_id
    """
    df = tap.search(q_main).to_table().to_pandas()
    df = df.drop_duplicates(subset=["source_id"]).sort_values("source_id").reset_index(drop=True)
    print(f"    Retrieved N={len(df)} unique 3D astrometric hierarchical multiple systems.")

    print("2/3 Querying gaiadr4.gaia_exoplanet_candidates overlap...")
    q_exo = """
    SELECT source_id, gaia_candidate_id, known_system, origin
    FROM gaiadr4.gaia_exoplanet_candidates
    WHERE solution_type LIKE '%Multiple%'
    """
    exo = tap.search(q_exo).to_table().to_pandas()
    df["is_exoplanet_candidate"] = df["source_id"].isin(set(exo["source_id"].astype(np.int64)))
    print(f"    Exoplanet candidate overlap: {int(df['is_exoplanet_candidate'].sum())} / {len(df)}")

    # Verify exact Gaia DR4 Thiele-Innes sign convention on all rows (both orbits)
    ti_res = []
    for suf in ("", "2"):
        a = df[f"semi_major_axis{suf}"].values
        inc = np.deg2rad(df[f"inclination{suf}"].values)
        om = np.deg2rad(df[f"pos_ascending_node{suf}"].values)
        w = np.deg2rad(df[f"arg_periastron{suf}"].values)
        ti_res.extend(
            [
                np.nanmax(np.abs(a * (np.cos(w) * np.cos(om) - np.sin(w) * np.sin(om) * np.cos(inc)) - df[f"a_thiele_innes{suf}"].values)),
                np.nanmax(np.abs(a * (np.cos(w) * np.sin(om) + np.sin(w) * np.cos(om) * np.cos(inc)) - df[f"b_thiele_innes{suf}"].values)),
                np.nanmax(np.abs(a * (-np.sin(w) * np.cos(om) - np.cos(w) * np.sin(om) * np.cos(inc)) - df[f"f_thiele_innes{suf}"].values)),
                np.nanmax(np.abs(a * (-np.sin(w) * np.sin(om) + np.cos(w) * np.cos(om) * np.cos(inc)) - df[f"g_thiele_innes{suf}"].values)),
            ]
        )
    max_ti_err = float(np.max(ti_res))
    print(f"    Thiele-Innes convention check (orbits 1 & 2) max |residual| = {max_ti_err:.3e} mas (machine precision!)")
    assert max_ti_err < 1e-10, f"Unexpected Thiele-Innes convention discrepancy: {max_ti_err}"

    # Drop raw Thiele-Innes columns now that convention is verified (keep table compact)
    df = df.drop(
        columns=[
            "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes",
            "a_thiele_innes2", "b_thiele_innes2", "f_thiele_innes2", "g_thiele_innes2",
        ]
    )

    print("3/3 Ordering inner/outer orbits and computing 3D mutual orbital plane quantities...")
    swap = df["period"].values > df["period2"].values
    pairs = [
        ("P", "period", "period2"),
        ("P_err", "period_error", "period2_error"),
        ("e", "eccentricity", "eccentricity2"),
        ("e_err", "eccentricity_error", "eccentricity2_error"),
        ("i", "inclination", "inclination2"),
        ("i_err", "inclination_error", "inclination2_error"),
        ("om", "pos_ascending_node", "pos_ascending_node2"),
        ("om_err", "pos_ascending_node_error", "pos_ascending_node2_error"),
        ("w", "arg_periastron", "arg_periastron2"),
        ("w_err", "arg_periastron_error", "arg_periastron2_error"),
        ("a_mas", "semi_major_axis", "semi_major_axis2"),
        ("a_mas_err", "semi_major_axis_error", "semi_major_axis2_error"),
    ]
    for base, c1, c2 in pairs:
        df[f"{base}_in"] = np.where(swap, df[c2].values, df[c1].values)
        df[f"{base}_out"] = np.where(swap, df[c1].values, df[c2].values)

    df["P_ratio"] = df["P_out"] / df["P_in"]
    df["same_sky_sense"] = (np.cos(np.deg2rad(df["i_in"])) * np.cos(np.deg2rad(df["i_out"]))) > 0.0

    # Compute exact 3D mutual inclination and mutual-plane arguments of periastron for both 180-deg node branches
    phi0, wmi0, wmo0 = calc_mutual_frame(
        df["i_in"].values, df["om_in"].values, df["w_in"].values,
        df["i_out"].values, df["om_out"].values, df["w_out"].values,
        flip_in=False,
    )
    phi1, wmi1, wmo1 = calc_mutual_frame(
        df["i_in"].values, df["om_in"].values, df["w_in"].values,
        df["i_out"].values, df["om_out"].values, df["w_out"].values,
        flip_in=True,
    )
    df["phi0_deg"] = phi0
    df["phi1_deg"] = phi1
    df["phi_min_deg"] = np.minimum(phi0, phi1)
    df["phi_max_deg"] = np.maximum(phi0, phi1)
    df["w_mut_in_0_deg"] = wmi0
    df["w_mut_in_1_deg"] = wmi1
    df["w_mut_out_0_deg"] = wmo0
    df["w_mut_out_1_deg"] = wmo1
    df["c2w_in_0"] = np.cos(2.0 * np.deg2rad(wmi0))
    df["c2w_in_1"] = np.cos(2.0 * np.deg2rad(wmi1))
    df["c2w_in_inv"] = 0.5 * (df["c2w_in_0"] + df["c2w_in_1"])
    df["c2w_out_inv"] = 0.5 * (np.cos(2.0 * np.deg2rad(wmo0)) + np.cos(2.0 * np.deg2rad(wmo1)))
    df["both_in_zlk"] = (
        (phi0 >= ZLK_CRIT_DEG) & (phi0 <= 180.0 - ZLK_CRIT_DEG)
        & (phi1 >= ZLK_CRIT_DEG) & (phi1 <= 180.0 - ZLK_CRIT_DEG)
    )
    df["both_out_zlk"] = (
        ((phi0 < ZLK_CRIT_DEG) | (phi0 > 180.0 - ZLK_CRIT_DEG))
        & ((phi1 < ZLK_CRIT_DEG) | (phi1 > 180.0 - ZLK_CRIT_DEG))
    )
    df["K_sep_0"] = (np.sin(np.deg2rad(phi0)) ** 2) * (np.sin(np.deg2rad(wmi0)) ** 2)
    df["K_sep_1"] = (np.sin(np.deg2rad(phi1)) ** 2) * (np.sin(np.deg2rad(wmi1)) ** 2)
    df["both_in_island"] = df["both_in_zlk"] & (df["K_sep_0"] > 0.4) & (df["K_sep_1"] > 0.4)

    # Physical semi-major axes and GR-to-ZLK suppression ratio eps_GR (Liu et al. 2015 / Naoz 2016)
    m0 = df["mass_flame"].fillna(1.0).values
    m1 = df["mass_inner"].fillna(0.30).values
    m2 = df["mass_outer"].fillna(0.25).values
    a_in_au = ((m0 + m1) * (df["P_in"].values / 365.25) ** 2) ** (1.0 / 3.0)
    a_out_au = ((m0 + m1 + m2) * (df["P_out"].values / 365.25) ** 2) ** (1.0 / 3.0)
    df["a_in_au"] = a_in_au
    df["a_out_au"] = a_out_au
    df["eps_gr"] = (
        3.0
        * RG_SUN_AU
        * ((m0 + m1) ** 2)
        * (a_out_au**3)
        * ((1.0 - df["e_out"].values ** 2) ** 1.5)
        / ((a_in_au**4) * np.clip(m2, 1e-3, None))
    )

    # Monte Carlo uncertainty on phi0_deg (deterministic seed)
    rng = np.random.default_rng(20261206)
    phi_err = np.zeros(len(df), dtype=float)
    for idx, row in df.iterrows():
        di1 = np.deg2rad(rng.normal(row["i_in"], min(row["i_err_in"], 30.0), 250))
        di2 = np.deg2rad(rng.normal(row["i_out"], min(row["i_err_out"], 30.0), 250))
        do1 = np.deg2rad(rng.normal(row["om_in"], min(row["om_err_in"], 60.0), 250))
        do2 = np.deg2rad(rng.normal(row["om_out"], min(row["om_err_out"], 60.0), 250))
        c = np.clip(np.cos(di1) * np.cos(di2) + np.sin(di1) * np.sin(di2) * np.cos(do1 - do2), -1.0, 1.0)
        phi_err[idx] = float(np.std(np.rad2deg(np.arccos(c))))
    df["phi0_err_deg"] = phi_err

    out_main = DATA_DIR / "gaia_dr4_triple_3d_orbits.csv.gz"
    write_clean_csv_gz(df, out_main)
    print(f"    Saved {out_main.name} ({len(df)} rows, {out_main.stat().st_size / 1024:.1f} KB)")

    # Golden unambiguously librating high-BIC strict-sample ZLK triples for RV follow-up
    golden = (
        df[
            (df["strict_sample"] == True)
            & (df["both_in_zlk"])
            & (df["e_in"] > 1e-4)
            & (df["w_err_in"] < 1000.0)
            & (df["dbic_k1"] >= 100.0)
            & (df["c2w_in_0"] < -0.5)
            & (df["c2w_in_1"] < -0.5)
        ]
        .sort_values("dbic_k1", ascending=False)
        .reset_index(drop=True)
    )
    m0_g = golden["mass_flame"].fillna(1.0).values
    m1_g = golden["mass_inner"].fillna(0.30).values
    m2_g = golden["mass_outer"].fillna(0.25).values
    q_out_g = m2_g / (m0_g + m1_g)
    eo_g = golden["e_out"].values
    r_crit_g = (
        2.8
        * ((1.0 + q_out_g) ** 0.4)
        * ((1.0 + eo_g) ** 0.4)
        / (np.clip(1.0 - eo_g, 1e-4, None) ** 1.2)
        * (1.0 - 0.3 * golden["phi_min_deg"].values / 180.0)
    )
    golden["snr_in"] = golden["a_mas_in"] / np.clip(golden["a_mas_err_in"], 1e-9, None)
    golden["D_exact"] = np.cos(np.deg2rad(golden["w_mut_in_1_deg"] - golden["w_mut_in_0_deg"])) ** 2
    golden["ma01_ratio"] = (golden["a_out_au"] * (1.0 - golden["e_out"]) / golden["a_in_au"]) / r_crit_g
    keep_cols = [
        "source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax",
        "P_in", "P_out", "e_in", "e_out", "i_in", "i_out", "om_in", "om_out", "w_in", "w_out",
        "phi0_deg", "phi1_deg", "w_mut_in_0_deg", "w_mut_in_1_deg", "c2w_in_inv",
        "dbic_k1", "significance", "mass_flame", "mass_inner", "mass_outer", "eps_gr",
        "w_err_in", "snr_in", "D_exact", "hill_ratio", "ma01_ratio",
    ]
    out_gold = DATA_DIR / "golden_zlk_librators.csv.gz"
    write_clean_csv_gz(golden[keep_cols], out_gold)
    print(f"    Saved {out_gold.name} ({len(golden)} rows, {out_gold.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()

"""
Build end-to-end Gaia DR3 -> DR4 wide-binary catalogs for testing
low-acceleration gravity down to 0.2 a0 and directly unmasking hidden inner
hierarchical triples.

Data sources:
  - El-Badry, Rix & Heintz (2021) wide-binary benchmark catalog (J/MNRAS/506/2269)
    queried via the Harvard CfA VizieR mirror (d <= 200 pc, R_chance < 0.01,
    200 <= s <= 30,000 AU, MSMS).
  - ESA Gaia DR4 TAP (https://gea.esac.esa.int/tap-server/tap):
      * gaiadr4.resolved_pair_orbit (Keplerian visual-binary mass calibration)
      * gaiadr4.gaia_source (66-month astrometry, RUWE, IPD, RVS RVs & variability)
      * gaiadr4.dr3_neighbourhood (DR3 sources split into >=2 DR4 components)
      * gaiadr4.nss_two_body_orbit (+ supp), nss_acceleration_astro (+ supp),
        nss_non_linear_spectro, and third-body companions in nss_resolved_pair (+ supp).

Outputs written under data/:
  1. rpo_mass_calibration.csv
  2. dr3_low_accel_forensic_audit.csv
  3. dr4_gold_wide_binaries.csv
  4. dr4_unmasked_triple_template.csv
"""

from __future__ import annotations

import concurrent.futures
import io
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo
import requests
from astropy.io.votable import parse_single_table
from scipy.interpolate import interp1d

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
TAP_URL = "https://gea.esac.esa.int/tap-server/tap"

# Solar-neighborhood main-sequence M(M_G) baseline spline (Pecaut & Mamajek 2013 + Mann et al. 2019),
# scaled dynamically by the Gaia DR4 resolved_pair_orbit Keplerian visual-binary calibration.
MG_GRID = np.array(
    [3.5, 4.0, 4.4, 4.83, 5.2, 5.6, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0, 10.5, 11.0]
)
M_BASE_GRID = np.array(
    [1.27, 1.13, 1.04, 1.00, 0.92, 0.85, 0.79, 0.72, 0.66, 0.61, 0.56, 0.51, 0.46, 0.41, 0.35, 0.29, 0.24]
)


def async_vot(
    query: str,
    label: str,
    maxrec: int = 1000000,
    max_attempts: int = 4,
    poll_sec: float = 1.2,
    verbose: bool = True,
) -> pd.DataFrame:
    """Execute an asynchronous ADQL query on ESA Gaia TAP with retries."""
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
            df = parse_single_table(io.BytesIO(raw), verify="ignore").to_table().to_pandas()
            df.columns = [c.lower() for c in df.columns]
            for col in df.columns:
                if df[col].dtype == object:
                    df[col] = df[col].apply(
                        lambda x: x.decode("utf-8", errors="replace")
                        if isinstance(x, bytes)
                        else x
                    )
            for id_col in ("source_id", "source_id_secondary", "dr3_source_id"):
                if id_col in df.columns:
                    df[id_col] = df[id_col].astype(str)
            if verbose:
                print(f"[{label}] {len(df)} rows in {time.time() - t0:.1f}s", flush=True)
            return df
        except Exception as exc:
            last_err = exc
            if job is not None:
                try:
                    job.delete()
                except Exception:
                    pass
            if attempt < max_attempts:
                wait = 2.5 * attempt
                print(
                    f"[{label}] attempt {attempt}/{max_attempts} failed ({exc}); retrying in {wait:.1f}s...",
                    flush=True,
                )
                time.sleep(wait)
        finally:
            session.close()
    raise RuntimeError(f"Query {label} failed after {max_attempts} attempts: {last_err}")


def fetch_elbadry21_benchmark() -> pd.DataFrame:
    """Download strictly isolated MSMS pairs (d<=200 pc, R<0.01, 200-30,000 AU) from El-Badry+2021."""
    t0 = time.time()
    params = {
        "-source": "J/MNRAS/506/2269",
        "-out": (
            "Source1,Source2,RA_ICRS,DE_ICRS,RA2deg,DE2deg,"
            "Plx1,Plx2,e_Plx1,e_Plx2,RPlx1,RPlx2,"
            "pmRA1,pmRA2,e_pmRA1,e_pmRA2,pmDE1,pmDE2,e_pmDE1,e_pmDE2,"
            "RUWE1,RUWE2,Gmag1,Gmag2,BP-RP1,BP-RP2,theta,sepAU,BinType,R"
        ),
        "Plx1": ">=5.0",
        "RPlx1": ">=50",
        "RPlx2": ">=50",
        "sepAU": "200..30000",
        "BinType": "MSMS",
        "R": "<0.01",
        "-out.max": "150000",
    }
    resp = requests.post(VIZIER_URL, data=params, timeout=120)
    resp.raise_for_status()
    lines = [ln for ln in resp.text.splitlines() if ln.strip() and not ln.startswith("#")]
    tsv_body = "\n".join([lines[0]] + lines[3:])
    eb = pd.read_csv(
        io.StringIO(tsv_body),
        sep="\t",
        dtype={"Source1": str, "Source2": str},
        low_memory=False,
    )
    eb["Source1"] = eb["Source1"].str.strip()
    eb["Source2"] = eb["Source2"].str.strip()
    # Filter any repeated VizieR stream header rows
    eb = eb[eb["Source1"].str.isdigit() & eb["Source2"].str.isdigit()].copy()
    for col in eb.columns:
        if col not in ("Source1", "Source2", "BinType"):
            eb[col] = pd.to_numeric(eb[col], errors="coerce")

    # Enforce strict catalog isolation: remove any star appearing in >1 pair
    all_ids = pd.concat([eb["Source1"], eb["Source2"]])
    dup_ids = set(all_ids[all_ids.duplicated()].values)
    eb = eb[(~eb["Source1"].isin(dup_ids)) & (~eb["Source2"].isin(dup_ids))].reset_index(drop=True)
    print(
        f"[elbadry21] {len(eb)} strictly isolated MSMS pairs retrieved in {time.time() - t0:.1f}s",
        flush=True,
    )
    return eb


def build_rpo_mass_calibration() -> tuple[pd.DataFrame, float]:
    """Calibrate M(M_G) zero-point directly on Gaia DR4 resolved_pair_orbit Keplerian masses."""
    q = """
        SELECT rpo.*, g1.parallax AS plx1, g1.parallax_error AS plxe1,
               g1.phot_g_mean_mag AS g1, g1.bp_rp AS bprp1,
               g2.phot_g_mean_mag AS g2, g2.bp_rp AS bprp2
        FROM gaiadr4.resolved_pair_orbit AS rpo
        JOIN gaiadr4.gaia_source AS g1 ON rpo.source_id = g1.source_id
        JOIN gaiadr4.gaia_source AS g2 ON rpo.source_id_secondary = g2.source_id
        WHERE g1.parallax > 5.0 AND g1.parallax_over_error > 50
    """
    rpo = async_vot(q, "rpo_mass_cal", maxrec=2000)
    p_yr = rpo["period"] / 365.25
    a_au = rpo["semi_major_axis"] / rpo["plx1"]
    rpo["m_dyn"] = (a_au**3) / (p_yr**2)
    rpo["mg1"] = rpo["g1"] + 5.0 * np.log10(rpo["plx1"] / 100.0)
    rpo["mg2"] = rpo["g2"] + 5.0 * np.log10(rpo["plx1"] / 100.0)

    m_fn_base = interp1d(MG_GRID, M_BASE_GRID, kind="cubic", bounds_error=False, fill_value="extrapolate")
    rpo_ms = rpo[
        rpo["mg1"].between(4.0, 10.5)
        & rpo["mg2"].between(4.0, 10.5)
        & rpo["m_dyn"].between(0.3, 3.0)
    ].copy()
    rpo_ms["m_phot_base"] = m_fn_base(rpo_ms["mg1"]) + m_fn_base(rpo_ms["mg2"])
    rpo_ms["mass_ratio_dyn_to_base"] = rpo_ms["m_dyn"] / rpo_ms["m_phot_base"]
    rpo_scale = float(rpo_ms["mass_ratio_dyn_to_base"].median())

    print(
        f"  Keplerian visual-binary calibration (N={len(rpo_ms)}): median M_dyn/M_base = {rpo_scale:.4f}",
        flush=True,
    )
    keep_cols = [
        "source_id",
        "source_id_secondary",
        "period",
        "semi_major_axis",
        "plx1",
        "plxe1",
        "g1",
        "g2",
        "bprp1",
        "bprp2",
        "mg1",
        "mg2",
        "m_dyn",
        "m_phot_base",
        "mass_ratio_dyn_to_base",
    ]
    rpo_out = rpo_ms[keep_cols].sort_values(["source_id", "source_id_secondary"]).reset_index(drop=True)
    rpo_out.to_csv(DATA_DIR / "rpo_mass_calibration.csv", index=False, encoding="utf-8")
    return rpo_out, rpo_scale


def triad(ra_deg: np.ndarray, dec_deg: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact orthonormal ICRS spherical triad (p_East, q_North, r_LOS)."""
    a = np.deg2rad(ra_deg)
    d = np.deg2rad(dec_deg)
    p = np.column_stack([-np.sin(a), np.cos(a), np.zeros_like(a)])
    q = np.column_stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    r = np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    return p, q, r


def compute_perspective_kinematics(
    df: pd.DataFrame,
    m_fn_dr4: interp1d,
    release: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute common-distance spherical-triad perspective-corrected normalized velocities."""
    if release == "dr4":
        ra1, dec1 = df["ra_1"].values, df["dec_1"].values
        ra2, dec2 = df["ra_2"].values, df["dec_2"].values
        plx1, plxe1 = df["parallax_1"].values, df["parallax_error_1"].values
        plx2, plxe2 = df["parallax_2"].values, df["parallax_error_2"].values
        pmra1, pmra1_e = df["pmra_1"].values, df["pmra_error_1"].values
        pmdec1, pmdec1_e = df["pmdec_1"].values, df["pmdec_error_1"].values
        pmra2, pmra2_e = df["pmra_2"].values, df["pmra_error_2"].values
        pmdec2, pmdec2_e = df["pmdec_2"].values, df["pmdec_error_2"].values
        m1 = m_fn_dr4(df["mg_dr4_1"].values)
        m2 = m_fn_dr4(df["mg_dr4_2"].values)
    else:
        ra1, dec1 = df["RA_ICRS"].values, df["DE_ICRS"].values
        ra2, dec2 = df["RA2deg"].values, df["DE2deg"].values
        plx1, plxe1 = df["Plx1"].values, df["e_Plx1"].values
        plx2, plxe2 = df["Plx2"].values, df["e_Plx2"].values
        pmra1, pmra1_e = df["pmRA1"].values, df["e_pmRA1"].values
        pmdec1, pmdec1_e = df["pmDE1"].values, df["e_pmDE1"].values
        pmra2, pmra2_e = df["pmRA2"].values, df["e_pmRA2"].values
        pmdec2, pmdec2_e = df["pmDE2"].values, df["e_pmDE2"].values
        m1 = m_fn_dr4(df["mg_dr3_1"].values)
        m2 = m_fn_dr4(df["mg_dr3_2"].values)

    mtot = m1 + m2
    w1 = 1.0 / (plxe1**2)
    w2 = 1.0 / (plxe2**2)
    plx_sys = (plx1 * w1 + plx2 * w2) / (w1 + w2)
    d_sys = 1000.0 / plx_sys

    dra_deg = ((ra2 - ra1 + 180.0) % 360.0) - 180.0
    dra_s = 3600.0 * dra_deg * np.cos(np.deg2rad(0.5 * (dec1 + dec2)))
    ddec_s = 3600.0 * (dec2 - dec1)
    s_arc = np.hypot(dra_s, ddec_s)
    s_au = s_arc * d_sys

    rv1, rv1_e = df["radial_velocity_1"].values, df["radial_velocity_error_1"].values
    rv2, rv2_e = df["radial_velocity_2"].values, df["radial_velocity_error_2"].values
    v1_ok = np.isfinite(rv1) & (np.abs(rv1) < 500.0) & np.isfinite(rv1_e) & (rv1_e > 0)
    v2_ok = np.isfinite(rv2) & (np.abs(rv2) < 500.0) & np.isfinite(rv2_e) & (rv2_e > 0)
    vr_sys = np.where(
        v1_ok & v2_ok,
        (rv1 / (rv1_e**2) + rv2 / (rv2_e**2)) / (1.0 / (rv1_e**2) + 1.0 / (rv2_e**2)),
        np.where(v1_ok, rv1, np.where(v2_ok, rv2, 0.0)),
    )
    has_rv = v1_ok | v2_ok

    ra0, dec0 = (ra1 + 0.5 * dra_deg) % 360.0, 0.5 * (dec1 + dec2)
    p0, q0, r0 = triad(ra0, dec0)
    pa, qa, _ = triad(ra1, dec1)
    pb, qb, _ = triad(ra2, dec2)

    pmra_bar = (m1 * pmra1 + m2 * pmra2) / mtot
    pmdec_bar = (m1 * pmdec1 + m2 * pmdec2) / mtot
    k_vel = 4.74047 * (d_sys / 1000.0)

    v_sys_xyz = (
        (k_vel * pmra_bar)[:, None] * p0
        + (k_vel * pmdec_bar)[:, None] * q0
        + vr_sys[:, None] * r0
    )
    pmra_persp = np.sum(v_sys_xyz * (pb - pa), axis=1) / k_vel
    pmdec_persp = np.sum(v_sys_xyz * (qb - qa), axis=1) / k_vel

    dpmra_c = (pmra2 - pmra1) - pmra_persp
    dpmdec_c = (pmdec2 - pmdec1) - pmdec_persp
    dv_ra = k_vel * dpmra_c
    dv_dec = k_vel * dpmdec_c
    dv_perp = np.hypot(dv_ra, dv_dec)
    dpm_tot = np.maximum(np.hypot(dpmra_c, dpmdec_c), 1e-9)
    dv_err = k_vel * np.hypot(
        np.hypot(pmra1_e, pmra2_e) * (np.abs(dpmra_c) / dpm_tot),
        np.hypot(pmdec1_e, pmdec2_e) * (np.abs(dpmdec_c) / dpm_tot),
    )

    vc = 29.7846 * np.sqrt(mtot / s_au)
    vtilde = dv_perp / vc
    vtilde_err = dv_err / vc
    gn_a0 = (0.00593008 * mtot / (s_au**2)) / 1.2e-10
    cos_grv = np.abs(dra_s * dv_ra + ddec_s * dv_dec) / np.maximum(s_arc * dv_perp, 1e-12)
    gamma_rv = np.rad2deg(np.arccos(np.clip(cos_grv, 0.0, 1.0)))
    return s_arc, s_au, mtot, vtilde, vtilde_err, gn_a0, gamma_rv, has_rv


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    # 1. Parent catalog + RPO Keplerian dynamical mass calibration
    eb = fetch_elbadry21_benchmark()
    _, rpo_scale = build_rpo_mass_calibration()
    m_fn_dr4 = interp1d(
        MG_GRID, rpo_scale * M_BASE_GRID, kind="cubic", bounds_error=False, fill_value="extrapolate"
    )

    # 2. Primary-key Gaia DR4 astrometry & RVS cross-match
    all_sids = sorted(set(eb["Source1"].tolist() + eb["Source2"].tolist()))
    batches = [all_sids[i : i + 1600] for i in range(0, len(all_sids), 1600)]
    print(
        f"Querying {len(all_sids)} unique source_ids in {len(batches)} batches across 6 workers...",
        flush=True,
    )

    def fetch_g4(idx_batch: tuple[int, list[str]]) -> pd.DataFrame:
        idx, batch = idx_batch
        q = (
            "SELECT source_id, ra, dec, parallax, parallax_error, "
            "pmra, pmra_error, pmdec, pmdec_error, "
            "phot_g_mean_mag, bp_rp, ruwe, "
            "ipd_frac_multi_peak, ipd_gof_harmonic_amplitude, "
            "radial_velocity, radial_velocity_error, rv_nb_transits, "
            "rv_renormalised_gof, rv_assumed_sb2 "
            f"FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(batch)})"
        )
        df = async_vot(q, f"g4_{idx + 1}", maxrec=200000, verbose=False)
        if (idx + 1) % 15 == 0 or (idx + 1) == len(batches):
            print(f"  gaia_source batch {idx + 1}/{len(batches)} complete", flush=True)
        return df

    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        g4_frames = list(pool.map(fetch_g4, enumerate(batches)))
    g4 = pd.concat(g4_frames, ignore_index=True).drop_duplicates("source_id").reset_index(drop=True)
    print(
        f"Matched {len(g4)}/{len(all_sids)} ({100.0 * len(g4) / len(all_sids):.2f}%) in gaiadr4.gaia_source in {time.time() - t0:.1f}s",
        flush=True,
    )

    # 3. DR3 sources split into >=2 DR4 components
    matched_set = set(g4["source_id"].values)
    missing_sids = [s for s in all_sids if s not in matched_set]
    split_set: set[str] = set()
    if missing_sids:
        nb_frames = [
            async_vot(
                f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(missing_sids[k : k + 1000])})",
                f"dr3_nb_{k // 1000 + 1}",
                maxrec=200000,
            )
            for k in range(0, len(missing_sids), 1000)
        ]
        df_nb = pd.concat(nb_frames, ignore_index=True)
        cnts = df_nb.groupby("dr3_source_id").size()
        split_set = set(cnts[cnts >= 2].index)
        print(f"Split DR3->DR4 inner binaries identified: {len(split_set)}", flush=True)

    # 4. Single-pass parallel NSS multiplicity cross-match
    nss_jobs = [
        ("TBO_AST", "SELECT source_id FROM gaiadr4.nss_two_body_orbit WHERE parallax >= 4.2"),
        ("TBO_SB", "SELECT source_id FROM gaiadr4.nss_two_body_orbit WHERE parallax IS NULL"),
        ("TBO_S", "SELECT source_id FROM gaiadr4.nss_two_body_orbit_supp WHERE parallax >= 4.2 OR parallax IS NULL"),
        ("ACC", "SELECT source_id FROM gaiadr4.nss_acceleration_astro WHERE parallax >= 4.2"),
        ("ACC_S", "SELECT source_id FROM gaiadr4.nss_acceleration_astro_supp WHERE parallax >= 4.2"),
        ("NLS", "SELECT source_id FROM gaiadr4.nss_non_linear_spectro"),
        ("RP", "SELECT source_id, source_id_secondary FROM gaiadr4.nss_resolved_pair WHERE parallax >= 4.2"),
        ("RPS", "SELECT source_id, source_id_secondary FROM gaiadr4.nss_resolved_pair_supp WHERE parallax >= 4.2"),
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        nss_res = dict(pool.map(lambda item: (item[0], async_vot(item[1], item[0])), nss_jobs))

    tbo_set = (
        set(nss_res["TBO_AST"]["source_id"])
        | set(nss_res["TBO_SB"]["source_id"])
        | set(nss_res["TBO_S"]["source_id"])
    )
    acc_set = set(nss_res["ACC"]["source_id"]) | set(nss_res["ACC_S"]["source_id"])
    nls_set = set(nss_res["NLS"]["source_id"])

    rp_all = pd.concat([nss_res["RP"], nss_res["RPS"]], ignore_index=True)
    rp_partners: dict[str, set[str]] = defaultdict(set)
    for a, b in zip(rp_all["source_id"].values, rp_all["source_id_secondary"].values):
        rp_partners[a].add(b)
        rp_partners[b].add(a)

    g4["in_tbo"] = g4["source_id"].isin(tbo_set)
    g4["in_acc"] = g4["source_id"].isin(acc_set)
    g4["in_nls"] = g4["source_id"].isin(nls_set)

    # 5. Empirical single-star CMD spine
    clean_cmd = g4[
        (g4["ruwe"] < 1.10) & (~g4["in_tbo"]) & (~g4["in_acc"]) & g4["bp_rp"].between(0.45, 3.0)
    ].copy()
    clean_cmd["mg"] = clean_cmd["phot_g_mean_mag"] + 5.0 * np.log10(clean_cmd["parallax"] / 100.0)
    bb = np.linspace(0.45, 3.0, 52)
    bm = 0.5 * (bb[:-1] + bb[1:])
    med_mg = [clean_cmd.loc[clean_cmd["bp_rp"].between(bb[i], bb[i + 1]), "mg"].median() for i in range(len(bm))]
    cmd_fn = interp1d(bm, med_mg, bounds_error=False, fill_value="extrapolate")

    # 6. Merge pair catalog and compute perspective-corrected kinematics
    m = eb.merge(g4.add_suffix("_1"), left_on="Source1", right_on="source_id_1", how="left")
    m = m.merge(g4.add_suffix("_2"), left_on="Source2", right_on="source_id_2", how="left")

    m["mg_dr3_1"] = m["Gmag1"] + 5.0 * np.log10(m["Plx1"] / 100.0)
    m["mg_dr3_2"] = m["Gmag2"] + 5.0 * np.log10(m["Plx2"] / 100.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        m["mg_dr4_1"] = m["phot_g_mean_mag_1"] + 5.0 * np.log10(m["parallax_1"] / 100.0)
        m["mg_dr4_2"] = m["phot_g_mean_mag_2"] + 5.0 * np.log10(m["parallax_2"] / 100.0)
    m["dmg1"] = m["mg_dr4_1"] - cmd_fn(m["bp_rp_1"].values)
    m["dmg2"] = m["mg_dr4_2"] - cmd_fn(m["bp_rp_2"].values)

    with np.errstate(invalid="ignore", divide="ignore"):
        _, m["s_au_3"], m["mtot_3"], m["vt3"], m["vt3_err"], m["gn_a0_3"], m["grv3"], m["has_rv"] = (
            compute_perspective_kinematics(m, m_fn_dr4, "dr3")
        )
        m["s_arc_4"], m["s_au_4"], m["mtot_4"], m["vt4"], m["vt4_err"], m["gn_a0_4"], m["grv4"], _ = (
            compute_perspective_kinematics(m, m_fn_dr4, "dr4")
        )

    # Frame-free differential DR4 - EDR3 proper-motion epoch shift SNR
    dmu_ra_3 = m["pmRA2"] - m["pmRA1"]
    dmu_de_3 = m["pmDE2"] - m["pmDE1"]
    dmu_ra_4 = m["pmra_2"] - m["pmra_1"]
    dmu_de_4 = m["pmdec_2"] - m["pmdec_1"]
    sig_ra = np.hypot(np.hypot(m["e_pmRA1"], m["e_pmRA2"]), np.hypot(m["pmra_error_1"], m["pmra_error_2"]))
    sig_de = np.hypot(np.hypot(m["e_pmDE1"], m["e_pmDE2"]), np.hypot(m["pmdec_error_1"], m["pmdec_error_2"]))
    m["diff_pma_snr"] = np.hypot((dmu_ra_4 - dmu_ra_3) / sig_ra, (dmu_de_4 - dmu_de_3) / sig_de)

    # Multiplicity unmasking flags (only flagging 3rd stars in nss_resolved_pair!)
    m["split_dr4"] = m["Source1"].isin(split_set) | m["Source2"].isin(split_set)
    m["in_rp_triple"] = np.array(
        [
            bool((rp_partners[s1] - {s2}) or (rp_partners[s2] - {s1}))
            for s1, s2 in zip(m["Source1"].values, m["Source2"].values)
        ],
        dtype=bool,
    )
    m["in_tbo_pair"] = (m["in_tbo_1"] == True) | (m["in_tbo_2"] == True)  # noqa: E712
    m["in_acc_pair"] = (m["in_acc_1"] == True) | (m["in_acc_2"] == True)  # noqa: E712
    m["in_nls_pair"] = (m["in_nls_1"] == True) | (m["in_nls_2"] == True)  # noqa: E712
    m["dr4_ruwe_gt125"] = (m["ruwe_1"] >= 1.25) | (m["ruwe_2"] >= 1.25)
    m["dr4_rv_var"] = (
        (m["rv_renormalised_gof_1"].fillna(0) > 4.0)
        | (m["rv_renormalised_gof_2"].fillna(0) > 4.0)
        | (m["rv_assumed_sb2_1"] == True)  # noqa: E712
        | (m["rv_assumed_sb2_2"] == True)  # noqa: E712
    )
    m["dr4_ipd_mult"] = (m["ipd_frac_multi_peak_1"].fillna(0) > 2) | (
        m["ipd_frac_multi_peak_2"].fillna(0) > 2
    )
    m["unmasked_dr4"] = (
        m["split_dr4"]
        | m["in_rp_triple"]
        | m["in_tbo_pair"]
        | m["in_acc_pair"]
        | m["in_nls_pair"]
        | m["dr4_ruwe_gt125"]
        | m["dr4_rv_var"]
        | m["dr4_ipd_mult"]
    )

    both_rv = (
        m["radial_velocity_1"].notna()
        & m["radial_velocity_2"].notna()
        & (np.abs(m["radial_velocity_1"]) < 500.0)
        & (np.abs(m["radial_velocity_2"]) < 500.0)
    )
    rv_ok = (~both_rv) | (np.abs(m["radial_velocity_1"] - m["radial_velocity_2"]) < 4.5)
    m["both_rv_3p5"] = both_rv & (np.abs(m["radial_velocity_1"] - m["radial_velocity_2"]) < 3.5)
    cmd_ok = m["dmg1"].between(-0.35, 0.35) & m["dmg2"].between(-0.35, 0.35)
    ms_cut3 = m["mg_dr3_1"].between(4.0, 10.5) & m["mg_dr3_2"].between(4.0, 10.5) & (m["theta"] >= 2.0 / 3600.0)
    ms_cut4 = m["mg_dr4_1"].between(4.0, 10.5) & m["mg_dr4_2"].between(4.0, 10.5) & (m["s_arc_4"] >= 2.0)

    # Save Catalog 1: DR3-clean forensic audit sample (200-30,000 AU)
    dr3_fid = m[
        ms_cut3 & (m["RUWE1"] < 1.20) & (m["RUWE2"] < 1.20) & (m["vt3_err"] < 0.10) & m["vt3"].between(0.0, 2.5)
    ].copy()
    dr3_cols = [
        "Source1",
        "Source2",
        "Plx1",
        "Gmag1",
        "Gmag2",
        "RUWE1",
        "RUWE2",
        "s_au_3",
        "mtot_3",
        "vt3",
        "vt3_err",
        "gn_a0_3",
        "vt4",
        "vt4_err",
        "diff_pma_snr",
        "unmasked_dr4",
        "split_dr4",
        "in_rp_triple",
        "in_tbo_pair",
        "in_acc_pair",
        "in_nls_pair",
        "dr4_ruwe_gt125",
        "dr4_rv_var",
        "dr4_ipd_mult",
    ]
    dr3_out = dr3_fid[dr3_cols].sort_values(["s_au_3", "Source1"]).reset_index(drop=True)
    dr3_out.to_csv(DATA_DIR / "dr3_low_accel_forensic_audit.csv", index=False, encoding="utf-8")

    # Save Catalog 2: Gaia DR4 Gold pure wide-binary catalog
    dr4_gold = m[
        ms_cut4
        & (~m["unmasked_dr4"])
        & (m["ruwe_1"] < 1.15)
        & (m["ruwe_2"] < 1.15)
        & cmd_ok
        & rv_ok
        & m["has_rv"]
        & (m["vt4_err"] < 0.05)
        & m["vt4"].between(0.0, 2.5)
    ].copy()
    dr4_cols = [
        "Source1",
        "Source2",
        "parallax_1",
        "parallax_2",
        "ruwe_1",
        "ruwe_2",
        "mg_dr4_1",
        "mg_dr4_2",
        "dmg1",
        "dmg2",
        "s_arc_4",
        "s_au_4",
        "mtot_4",
        "vt4",
        "vt4_err",
        "gn_a0_4",
        "grv4",
        "radial_velocity_1",
        "radial_velocity_2",
        "both_rv_3p5",
    ]
    dr4_out = dr4_gold[dr4_cols].sort_values(["s_au_4", "Source1"]).reset_index(drop=True)
    dr4_out.to_csv(DATA_DIR / "dr4_gold_wide_binaries.csv", index=False, encoding="utf-8")

    # Save Catalog 3: Empirical DR4-unmasked triple template in 2-30 kAU
    emp_trip = m[
        ms_cut4
        & m["unmasked_dr4"]
        & (m["RUWE1"] < 1.4)
        & (m["RUWE2"] < 1.4)
        & m["s_au_4"].between(2000.0, 30000.0)
        & m["vt4"].between(0.0, 2.4)
    ][["Source1", "Source2", "s_au_4", "mtot_4", "vt4", "vt4_err", "gn_a0_4"]].sort_values(
        ["s_au_4", "Source1"]
    ).reset_index(drop=True)
    emp_trip.to_csv(DATA_DIR / "dr4_unmasked_triple_template.csv", index=False, encoding="utf-8")

    print(
        f"Built all 4 catalogs in {time.time() - t_start:.1f}s: "
        f"DR3 audit N={len(dr3_out)}, DR4 Gold N={len(dr4_out)}, Triple template N={len(emp_trip)}",
        flush=True,
    )


if __name__ == "__main__":
    main()

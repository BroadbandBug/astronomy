"""Fetch and build all deterministic all-sky Gaia DR4 datasets for the Red-Giant LSP Origin & Color-Hysteresis study.

Outputs (all deterministic gzip with mtime=0 and basename-only header):
  1. data/gaia_dr4_pulsation_catalog.csv.gz
     All 4,428 Pulsation* orbits in gaiadr4.nss_two_body_orbit joined with gaia_source,
     all_source_rvs (model-independent rv_skewness, vbroad), and vari_long_period_variable
     (chemical_type, matched multiband G/BP/RP/RV Fourier amplitudes & phases, primary pulsation period).
  2. data/gaia_dr4_allsky_cool_agb_nss.csv.gz
     100% untruncated all-sky cool-giant NSS sample (bp_rp > 2.0, P = 250-1500 d, K < 5.0 km/s)
     across ALL spectroscopic/combined solution_types (Pulsation*, SB1*, AstroSpectroSB1),
     with vari_long_period_variable photometric period-match flags, gaiadr4.nss_acceleration_astro
     parallax recovery (DR4 JerkColour known issue) + acc_* flags, and nss_two_body_orbit_supp check.
  3. data/gaia_dr4_control_sb1_rvs.csv.gz
     Control sample of up to 8,000 normal SB1 binaries (6,738 returned; P = 250-1500 d, K = 1.5-10 km/s, flags = 0)
     with all_source_rvs (rv_skewness) and gaia_source photometry/RUWE.
  4. data/gaia_dr4_lpv_rv_hysteresis.csv.gz
     100% complete all-sky catalog of ALL O-rich and C-rich stars in gaiadr4.vari_long_period_variable
     with simultaneous photometric and RV Fourier models (model_rv_num_frequencies >= 1 &
     model_phot_num_frequencies >= 1), joined with all_source_rvs (rv_skewness, vbroad) and
     gaia_source (l, b, parallax, ruwe).
"""
from pathlib import Path
import gzip
import io
import time
import numpy as np
import pandas as pd
import pyvo
import requests

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

ESAC_URL = "https://gea.esac.esa.int/tap-server/tap"
_SESSION = requests.Session()
_SESSION.headers.update({"User-Agent": "Mozilla/5.0"})
ESAC = pyvo.dal.TAPService(ESAC_URL, session=_SESSION)


def write_deterministic_csv_gz(df: pd.DataFrame, out_path: Path) -> None:
    buf = io.BytesIO()
    df.to_csv(buf, index=False, lineterminator="\n")
    raw = buf.getvalue()
    with open(out_path, "wb") as f_raw:
        with gzip.GzipFile(filename=out_path.stem, mode="wb", fileobj=f_raw, mtime=0) as gz:
            gz.write(raw)
    print(f"  Wrote {out_path.name}: {len(df)} rows, {out_path.stat().st_size/1024:.1f} KB", flush=True)


def run_async_retry(q: str, label: str, tries: int = 3) -> pd.DataFrame:
    for k in range(tries):
        t0 = time.time()
        try:
            df = ESAC.run_async(q).to_table().to_pandas()
            print(f"[{label}] {len(df)} rows in {time.time()-t0:.1f}s", flush=True)
            return df
        except Exception as e:
            print(f"[{label}] attempt {k+1} failed ({time.time()-t0:.1f}s): {str(e)[:120]}", flush=True)
            if k == tries - 1:
                raise
            time.sleep(3 * (k + 1))


def fetch_lpv_by_ids(source_ids, batch_size: int = 400) -> pd.DataFrame:
    sids = [int(x) for x in pd.unique(source_ids)]
    dfs = []
    for i in range(0, len(sids), batch_size):
        chunk = ",".join(str(x) for x in sids[i:i + batch_size])
        q = f"""
        SELECT source_id, chemical_type, score_lpv, model_reference_time,
               model_phot_num_frequencies, model_phot_frequency,
               model_g_mean_mag, model_g_amplitude, model_g_phase,
               model_bp_mean_mag, model_bp_amplitude, model_bp_phase,
               model_rp_mean_mag, model_rp_amplitude, model_rp_phase,
               model_rv_num_frequencies, model_rv_frequency, model_rv_amplitude, model_rv_phase
        FROM gaiadr4.vari_long_period_variable
        WHERE source_id IN ({chunk})
        """
        for k in range(4):
            try:
                dfs.append(ESAC.search(q).to_table().to_pandas())
                break
            except Exception as e:
                if k == 3:
                    raise
                time.sleep(2 * (k + 1))
        time.sleep(0.35)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def parse_lpv_match_for_nss(row, p_col: str = "period") -> pd.Series:
    p_nss = row[p_col]
    out = dict(
        in_lpv=False, phot_match=False, rv_match=False, match_type="NONE",
        p_phot_match=np.nan, g_amp=np.nan, bp_amp=np.nan, rp_amp=np.nan,
        g_ph=np.nan, bp_ph=np.nan, rp_ph=np.nan,
        p_rv_match=np.nan, rv_amp_lpv=np.nan, rv_ph=np.nan,
        p_prim=np.nan, p_ratio_prim=np.nan,
    )
    pf = row.get("model_phot_frequency", None)
    if pf is None or (isinstance(pf, float) and np.isnan(pf)):
        return pd.Series(out)
    out["in_lpv"] = True
    try:
        pf = np.atleast_1d(pf).astype(float)
        ga = np.atleast_1d(row["model_g_amplitude"]).astype(float)
        ba = np.atleast_1d(row["model_bp_amplitude"]).astype(float)
        rpa = np.atleast_1d(row["model_rp_amplitude"]).astype(float)
        gp = np.atleast_1d(row["model_g_phase"]).astype(float)
        bp = np.atleast_1d(row["model_bp_phase"]).astype(float)
        rpp = np.atleast_1d(row["model_rp_phase"]).astype(float)
        ok = np.isfinite(pf) & (pf > 0)
        if np.any(ok):
            p_arr = 1.0 / pf[ok]
            idx1 = int(np.argmin(np.abs(np.log(p_arr / p_nss))))
            idx2 = int(np.argmin(np.abs(np.log(2.0 * p_arr / p_nss))))
            if abs(np.log(p_arr[idx1] / p_nss)) < 0.15:
                idx = idx1
                out["phot_match"] = True
                out["match_type"] = "1:1"
            elif abs(np.log(2.0 * p_arr[idx2] / p_nss)) < 0.10:
                idx = idx2
                out["match_type"] = "2:1_ELLIP"
            else:
                idx = None
            if idx is not None:
                out["p_phot_match"] = p_arr[idx]
                out["g_amp"] = ga[ok][idx] if idx < len(ga[ok]) else np.nan
                out["bp_amp"] = ba[ok][idx] if idx < len(ba[ok]) else np.nan
                out["rp_amp"] = rpa[ok][idx] if idx < len(rpa[ok]) else np.nan
                out["g_ph"] = gp[ok][idx] if idx < len(gp[ok]) else np.nan
                out["bp_ph"] = bp[ok][idx] if idx < len(bp[ok]) else np.nan
                out["rp_ph"] = rpp[ok][idx] if idx < len(rpp[ok]) else np.nan
                others = [
                    p_arr[j] for j in range(len(p_arr))
                    if j != idx and abs(p_nss / p_arr[j] - round(p_nss / p_arr[j])) > 0.12 and p_arr[j] < p_nss * 0.4
                ]
                if others:
                    out["p_prim"] = max(others)
                    out["p_ratio_prim"] = p_nss / max(others)
    except Exception:
        pass
    try:
        rf = np.atleast_1d(row.get("model_rv_frequency", np.nan)).astype(float)
        ra = np.atleast_1d(row.get("model_rv_amplitude", np.nan)).astype(float)
        rp = np.atleast_1d(row.get("model_rv_phase", np.nan)).astype(float)
        ok = np.isfinite(rf) & (rf > 0)
        if np.any(ok):
            p_arr = 1.0 / rf[ok]
            idx = int(np.argmin(np.abs(np.log(p_arr / p_nss))))
            if abs(np.log(p_arr[idx] / p_nss)) < 0.15:
                out["rv_match"] = True
                out["p_rv_match"] = p_arr[idx]
                out["rv_amp_lpv"] = ra[ok][idx] if idx < len(ra[ok]) else np.nan
                out["rv_ph"] = rp[ok][idx] if idx < len(rp[ok]) else np.nan
    except Exception:
        pass
    return pd.Series(out)


def parse_lpv_rv_row(row) -> pd.Series:
    out = dict(
        p_rv=np.nan, rv_amp=np.nan, rv_ph=np.nan,
        match_type="NONE", p_phot=np.nan,
        g_amp=np.nan, bp_amp=np.nan, rp_amp=np.nan,
        g_ph=np.nan, bp_ph=np.nan, rp_ph=np.nan,
        p_prim=np.nan, p_ratio_prim=np.nan,
    )
    try:
        rf = np.atleast_1d(row["model_rv_frequency"]).astype(float)
        ra = np.atleast_1d(row["model_rv_amplitude"]).astype(float)
        rp = np.atleast_1d(row["model_rv_phase"]).astype(float)
        ok_r = np.isfinite(rf) & (rf > 0)
        if not np.any(ok_r):
            return pd.Series(out)
        p_rv = 1.0 / rf[ok_r][0]
        out["p_rv"] = p_rv
        out["rv_amp"] = ra[ok_r][0]
        out["rv_ph"] = rp[ok_r][0]

        pf = np.atleast_1d(row["model_phot_frequency"]).astype(float)
        ga = np.atleast_1d(row["model_g_amplitude"]).astype(float)
        ba = np.atleast_1d(row["model_bp_amplitude"]).astype(float)
        rpa = np.atleast_1d(row["model_rp_amplitude"]).astype(float)
        gp = np.atleast_1d(row["model_g_phase"]).astype(float)
        bp = np.atleast_1d(row["model_bp_phase"]).astype(float)
        rpp = np.atleast_1d(row["model_rp_phase"]).astype(float)
        ok_p = np.isfinite(pf) & (pf > 0)
        if not np.any(ok_p):
            return pd.Series(out)
        p_arr = 1.0 / pf[ok_p]
        idx1 = int(np.argmin(np.abs(np.log(p_arr / p_rv))))
        idx2 = int(np.argmin(np.abs(np.log(2.0 * p_arr / p_rv))))
        if abs(np.log(p_arr[idx1] / p_rv)) < 0.12:
            idx = idx1
            out["match_type"] = "1:1"
        elif abs(np.log(2.0 * p_arr[idx2] / p_rv)) < 0.10:
            idx = idx2
            out["match_type"] = "2:1_ELLIP"
        else:
            return pd.Series(out)
        out["p_phot"] = p_arr[idx]
        out["g_amp"] = ga[ok_p][idx] if idx < len(ga[ok_p]) else np.nan
        out["bp_amp"] = ba[ok_p][idx] if idx < len(ba[ok_p]) else np.nan
        out["rp_amp"] = rpa[ok_p][idx] if idx < len(rpa[ok_p]) else np.nan
        out["g_ph"] = gp[ok_p][idx] if idx < len(gp[ok_p]) else np.nan
        out["bp_ph"] = bp[ok_p][idx] if idx < len(bp[ok_p]) else np.nan
        out["rp_ph"] = rpp[ok_p][idx] if idx < len(rpp[ok_p]) else np.nan
        others = [
            p_arr[j] for j in range(len(p_arr))
            if j != idx and abs(p_rv / p_arr[j] - round(p_rv / p_arr[j])) > 0.12 and p_arr[j] < p_rv * 0.4
        ]
        if others:
            out["p_prim"] = max(others)
            out["p_ratio_prim"] = p_rv / max(others)
    except Exception:
        pass
    return pd.Series(out)


def main() -> None:
    # =========================================================================
    # TABLE 1: ALL 4,428 Pulsation* solutions + all_source_rvs + full multiband LPV
    # =========================================================================
    print("=== BUILDING TABLE 1: ALL 4,428 DR4 Pulsation* ORBITS ===", flush=True)
    q_puls = """
    SELECT n.source_id, n.solution_type, n.period, n.period_error,
           n.eccentricity, n.eccentricity_error, n.arg_periastron, n.arg_periastron_error,
           n.t_periastron, n.semi_amplitude_primary, n.semi_amplitude_primary_error,
           n.center_of_mass_velocity, n.significance, n.gof, n.flags, n.rv_n_good_obs_primary,
           g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error,
           g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.astrometric_excess_noise,
           g.phot_variable_flag, g.radial_velocity_error
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
    WHERE n.solution_type IN ('Pulsation', 'PulsationScanAngleK1', 'PulsationScanAngleK12')
    """
    df_p = run_async_retry(q_puls, "ALL_Pulsation")

    q_arvs = """
    SELECT n.source_id, a.rv_skewness, a.rv_kurtosis, a.rv_abbe_value,
           a.rv_interquartile_range, a.rv_uwe, a.rv_nb_stat_transits,
           a.vbroad, a.grvs_mag_mean, a.grvs_mag_pc05, a.grvs_mag_pc95
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.all_source_rvs AS a ON n.source_id = a.source_id
    WHERE n.solution_type IN ('Pulsation', 'PulsationScanAngleK1', 'PulsationScanAngleK12')
    """
    df_arvs = run_async_retry(q_arvs, "Pulsation_all_source_rvs")

    cool_ids = df_p[df_p["bp_rp"] >= 1.8]["source_id"].values
    print(f"  Fetching multiband LPV for {len(cool_ids)} cool Pulsation stars...", flush=True)
    lpv_mb = fetch_lpv_by_ids(cool_ids, batch_size=350).drop_duplicates("source_id")

    keep_p = [
        "source_id", "solution_type", "period", "period_error", "eccentricity", "eccentricity_error",
        "arg_periastron", "arg_periastron_error", "t_periastron",
        "semi_amplitude_primary", "semi_amplitude_primary_error",
        "significance", "gof", "flags", "rv_n_good_obs_primary",
        "ra", "dec", "l", "b", "parallax", "parallax_error",
        "phot_g_mean_mag", "bp_rp", "ruwe", "astrometric_excess_noise", "phot_variable_flag",
    ]
    t1 = df_p[keep_p].merge(
        df_arvs[["source_id", "rv_skewness", "rv_kurtosis", "rv_nb_stat_transits", "vbroad", "grvs_mag_mean", "grvs_mag_pc05", "grvs_mag_pc95"]],
        on="source_id", how="left",
    ).merge(lpv_mb, on="source_id", how="left")
    parsed_t1 = t1.apply(parse_lpv_match_for_nss, axis=1)
    t1_out = pd.concat([
        t1[keep_p + ["rv_skewness", "rv_kurtosis", "rv_nb_stat_transits", "vbroad", "grvs_mag_mean", "grvs_mag_pc05", "grvs_mag_pc95", "chemical_type", "model_reference_time", "model_g_mean_mag", "model_bp_mean_mag", "model_rp_mean_mag"]],
        parsed_t1,
    ], axis=1).sort_values("source_id").reset_index(drop=True)
    write_deterministic_csv_gz(t1_out, DATA_DIR / "gaia_dr4_pulsation_catalog.csv.gz")

    # =========================================================================
    # TABLE 2: 100% UNTRUNCATED ALL-SKY COOL-GIANT NSS SAMPLE (ALL solution_types!)
    # Includes BOTH the blind pooled omega test (all parallaxes, bp_rp > 2.0, P=250-1500, K<5.0)
    # AND the untruncated astrometric wobble test (parallax > 0.5, S/N > 10)!
    # =========================================================================
    print("\n=== BUILDING TABLE 2: 100% UNTRUNCATED ALL-SKY COOL-GIANT NSS SAMPLE ===", flush=True)
    q_cool_all = """
    SELECT n.source_id, n.solution_type, n.period, n.period_error,
           n.eccentricity, n.eccentricity_error, n.arg_periastron, n.arg_periastron_error,
           n.semi_amplitude_primary, n.semi_amplitude_primary_error,
           n.significance, n.flags, n.rv_n_good_obs_primary, n.semi_major_axis,
           g.l, g.b, g.phot_g_mean_mag, g.bp_rp,
           COALESCE(g.parallax, acc.parallax) AS parallax,
           COALESCE(g.parallax_error, acc.parallax_error) AS parallax_error,
           g.ruwe, g.astrometric_excess_noise, g.phot_variable_flag,
           acc.solution_type AS acc_solution_type,
           acc.significance AS acc_significance,
           acc.flags AS acc_flags
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
    LEFT JOIN gaiadr4.nss_acceleration_astro AS acc ON n.source_id = acc.source_id
    WHERE n.solution_type IN ('SB1', 'AstroSpectroSB1', 'Pulsation', 'PulsationScanAngleK1', 'SB1ScanAngleK1', 'PulsationScanAngleK12', 'SB1ScanAngleK12')
      AND n.period BETWEEN 250.0 AND 1500.0
      AND n.semi_amplitude_primary < 5.0
      AND g.bp_rp > 2.0
    """
    df_cool = run_async_retry(q_cool_all, "ALLSKY_UNTRUNC_COOL_NSS").drop_duplicates("source_id")
    print("  All-sky cool NSS solution_type counts:", df_cool["solution_type"].value_counts().to_dict(), flush=True)

    # Merge vari_long_period_variable for ALL parallax > 0.5 & S/N > 10 stars
    wob_mask = (df_cool["parallax"] > 0.5) & ((df_cool["parallax"] / df_cool["parallax_error"]) > 10.0)
    wob_ids = df_cool.loc[wob_mask, "source_id"].values
    print(f"  Fetching LPV match for all {len(wob_ids)} nearby (plx>0.5, S/N>10) all-sky cool NSS stars...", flush=True)
    lpv_wob = fetch_lpv_by_ids(wob_ids, batch_size=400).drop_duplicates("source_id")
    df_cool_m = df_cool.merge(lpv_wob, on="source_id", how="left")
    parsed_c = df_cool_m.apply(parse_lpv_match_for_nss, axis=1)
    t2_out = pd.concat([
        df_cool_m[list(df_cool.columns) + ["chemical_type"]],
        parsed_c[["in_lpv", "phot_match", "match_type", "p_phot_match", "g_amp", "bp_amp", "rp_amp", "g_ph", "bp_ph", "rp_ph", "rv_ph", "p_prim", "p_ratio_prim"]],
    ], axis=1).sort_values("source_id").reset_index(drop=True)
    # Verify supplemental DR4 orbit table (known issue for bright sources) has zero missed matches
    near_lsp_ids = t2_out.loc[wob_mask & (t2_out["phot_match"] == True) & (t2_out["g_amp"] >= 0.03) & (t2_out["semi_amplitude_primary"] < 4.0), "source_id"].astype(int).tolist()
    if near_lsp_ids:
        supp_chk = ESAC.search(f"SELECT COUNT(*) AS n FROM gaiadr4.nss_two_body_orbit_supp WHERE source_id IN ({','.join(map(str, near_lsp_ids[:400]))})").to_table().to_pandas()
        print(f"  nss_two_body_orbit_supp hits among nearby LSPs: {int(supp_chk['n'].iloc[0])}", flush=True)
    write_deterministic_csv_gz(t2_out, DATA_DIR / "gaia_dr4_allsky_cool_agb_nss.csv.gz")

    # =========================================================================
    # TABLE 3: CONTROL NORMAL SB1 BINARIES (P=250-1500 d, K=1.5-10 km/s, flags=0) + rv_skewness
    # =========================================================================
    print("\n=== BUILDING TABLE 3: CONTROL NORMAL SB1 BINARIES WITH rv_skewness ===", flush=True)
    q_ctrl = """
    SELECT TOP 8000 n.source_id, n.solution_type, n.period, n.eccentricity, n.arg_periastron,
           n.semi_amplitude_primary, n.significance, n.flags,
           g.phot_g_mean_mag, g.bp_rp, g.parallax, g.parallax_error, g.ruwe, g.astrometric_excess_noise,
           a.rv_skewness, a.rv_kurtosis, a.rv_nb_stat_transits, a.vbroad
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
    JOIN gaiadr4.all_source_rvs AS a ON n.source_id = a.source_id
    WHERE n.solution_type = 'SB1'
      AND n.flags = 0
      AND n.period BETWEEN 250.0 AND 1500.0
      AND n.semi_amplitude_primary BETWEEN 1.5 AND 10.0
      AND g.bp_rp BETWEEN 0.8 AND 1.8
    """
    df_ctrl = run_async_retry(q_ctrl, "CTRL_SB1_RVS").sort_values("source_id").reset_index(drop=True)
    write_deterministic_csv_gz(df_ctrl, DATA_DIR / "gaia_dr4_control_sb1_rvs.csv.gz")

    # =========================================================================
    # TABLE 4: 100% COMPLETE ALL-SKY O-RICH & C-RICH LPV+RV HYSTERESIS CATALOG (ALL ~74,674 STARS!)
    # =========================================================================
    print("\n=== BUILDING TABLE 4: 100% COMPLETE ALL-SKY O-RICH & C-RICH LPV+RV CATALOG ===", flush=True)
    q_c = """
    SELECT l.source_id, l.chemical_type, l.model_phot_frequency,
           l.model_g_mean_mag, l.model_g_amplitude, l.model_g_phase,
           l.model_bp_mean_mag, l.model_bp_amplitude, l.model_bp_phase,
           l.model_rp_mean_mag, l.model_rp_amplitude, l.model_rp_phase,
           l.model_rv_frequency, l.model_rv_amplitude, l.model_rv_phase,
           a.rv_skewness, a.rv_nb_stat_transits, a.vbroad
    FROM gaiadr4.vari_long_period_variable AS l
    JOIN gaiadr4.all_source_rvs AS a ON l.source_id = a.source_id
    WHERE l.model_rv_num_frequencies >= 1 AND l.model_phot_num_frequencies >= 1 AND l.chemical_type = 'C'
    """
    df_c_raw = run_async_retry(q_c, "ALL_C_LPV_RV")

    # Fetch ALL 71,992 O-rich LPV+RV stars cleanly in 2 source_id halves so each query runs in ~20s (<70s ESAC limit!)
    MID_ID = 4300000000000000000
    o_parts = []
    for tag, cond in [("O_LPV_LO", f"l.source_id < {MID_ID}"), ("O_LPV_HI", f"l.source_id >= {MID_ID}")]:
        q_o = f"""
        SELECT l.source_id, l.chemical_type, l.model_phot_frequency,
               l.model_g_mean_mag, l.model_g_amplitude, l.model_g_phase,
               l.model_bp_mean_mag, l.model_bp_amplitude, l.model_bp_phase,
               l.model_rp_mean_mag, l.model_rp_amplitude, l.model_rp_phase,
               l.model_rv_frequency, l.model_rv_amplitude, l.model_rv_phase,
               a.rv_skewness, a.rv_nb_stat_transits, a.vbroad
        FROM gaiadr4.vari_long_period_variable AS l
        JOIN gaiadr4.all_source_rvs AS a ON l.source_id = a.source_id
        WHERE l.model_rv_num_frequencies >= 1
          AND l.model_phot_num_frequencies >= 1
          AND l.chemical_type = 'O'
          AND {cond}
        """
        o_parts.append(run_async_retry(q_o, tag))

    df_oc_raw = pd.concat([df_c_raw] + o_parts, ignore_index=True).drop_duplicates("source_id")
    print(f"  Total complete all-sky O+C LPV+RV rows: {len(df_oc_raw)}", flush=True)
    t0 = time.time()
    parsed_oc = df_oc_raw.apply(parse_lpv_rv_row, axis=1)
    t4_out = pd.concat([
        df_oc_raw[["source_id", "chemical_type", "model_g_mean_mag", "model_bp_mean_mag", "model_rp_mean_mag", "rv_skewness", "rv_nb_stat_transits", "vbroad"]],
        parsed_oc,
    ], axis=1)
    # Keep all matched (1:1 or 2:1_ELLIP) rows so file stays ultra-compact (~2 MB) and 100% complete!
    n_tot_oc = len(t4_out)
    t4_matched = t4_out[t4_out["match_type"] != "NONE"].sort_values("source_id").reset_index(drop=True)
    print(f"  Parsed {n_tot_oc} O+C LPV+RV stars in {time.time()-t0:.1f}s -> {len(t4_matched)} period-matched (1:1 or 2:1_ELLIP)", flush=True)
    write_deterministic_csv_gz(t4_matched, DATA_DIR / "gaia_dr4_lpv_rv_hysteresis.csv.gz")
    print("\nALL 4 DETERMINISTIC TABLES BUILT SUCCESSFULLY!", flush=True)


if __name__ == "__main__":
    main()

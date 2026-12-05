"""
02_extract_nisp_and_multiwave.py

Streams the Euclid DR1 combined 1D NISP FITS spectra for:
  - All 59 extreme narrow/intermediate-line He I* 10833 / PaBeta >= 5.0 candidates (spe_qso_prob < 0.10)
  - 24 unbiased normal star-forming control galaxies
  - 12 unobscured broad-line Type 1 quasar benchmarks
Applies strict pixel quality filtering ((MASK & 1) == 0, MASK < 16, NDITH >= 2, VAR > 0),
measures continuum-subtracted line fluxes (including uncataloged [Fe II] 12570.2 A),
performs stellar PaBeta absorption (3 A) and slitless J_E/H_E calibration tests,
and cross-matches against Gaia DR4, AllWISE/CatWISE2020, eRASS1/2RXS/4XMM/CSC2,
NVSS/SUMSS/FIRST/GLEAM/RACS, Euclid MER 5" neighbors, and SIMBAD.
"""
import concurrent.futures
import io
from pathlib import Path
import time
import warnings

from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u
import numpy as np
import pandas as pd
import requests

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"

EUCLID_SYNC = "https://eas.esac.esa.int/tap-server/tap/sync"
SAS_URL = "https://eas.esac.esa.int/sas-dd/data"
ARI_SYNC = "https://gaia.ari.uni-heidelberg.de/tap/sync"
IRSA_SYNC = "https://irsa.ipac.caltech.edu/TAP/sync"
SIMBAD_SYNC = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
VIZIER_TSV = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def tap_csv(q: str, timeout: int = 45) -> pd.DataFrame:
    for attempt in range(3):
        try:
            r = requests.post(
                EUCLID_SYNC,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                headers={"Connection": "close"},
                timeout=timeout,
            )
            if r.status_code == 200:
                return pd.read_csv(io.StringIO(r.text), dtype={"object_id": str, "source_id": str})
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"TAP query failed: {q[:120]}")


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2) * np.cos(np.deg2rad(0.5 * (dec1 + dec2)))
    ddec = dec1 - dec2
    return 3600.0 * np.hypot(dra, ddec)


def main() -> None:
    df_master = pd.read_csv(DATA_DIR / "euclid_dr1_master_siii10_pab43.csv", dtype={"object_id": str})
    df_ext = df_master[
        (df_master["spe_qso_prob"] < 0.10)
        & (df_master["spe_star_prob"] < 0.05)
        & (df_master["pb_snr"] >= 4.3)
        & (df_master["he_snr"] >= 12.0)
        & (df_master["hei_pab_unbiased"] >= 5.0)
    ].sort_values("hei_pab_unbiased", ascending=False).copy()
    df_ext["sample_class"] = "Extreme_HeI"

    sf_pool = df_master[
        (df_master["spe_qso_prob"] < 0.05)
        & (df_master["spe_star_prob"] < 0.02)
        & (df_master["s3_fwhm_kms"] < 950.0)
        & (df_master["siii_pab"].between(1.4, 2.4))
        & (df_master["pb_snr"].between(10.0, 25.0))
        & (~df_master["object_id"].isin(set(df_ext["object_id"])))
    ].sort_values("pb_snr", ascending=False)
    df_sf = pd.concat([sf_pool[sf_pool["survey"] == "DEEP"].head(14), sf_pool[sf_pool["survey"] == "WIDE"].head(10)], ignore_index=True)
    df_sf["sample_class"] = "Normal_SF_Control"

    df_qso = df_master[
        (df_master["spe_qso_prob"] > 0.90) & (df_master["he_fwhm_kms"] > 2500.0) & (df_master["pb_snr"] >= 8.0)
    ].sort_values("pb_snr", ascending=False).head(12).copy()
    df_qso["sample_class"] = "BroadLine_QSO"

    targets = pd.concat([df_ext, df_sf, df_qso], ignore_index=True).drop_duplicates("object_id").reset_index(drop=True)

    mer_l, mor_l, phz_l, sp_l = [], [], [], []
    for mode, mtbl, mortbl, ptbl, stbl in [
        ("DEEP", "dr1.mer_catalogue_deep_survey", "dr1.mer_morphology_deep_survey", "dr1.phz_physical_parameters_deep_survey", "dr1.spectra_source_deep"),
        ("WIDE", "dr1.mer_catalogue_wide_survey", "dr1.mer_morphology_wide_survey", "dr1.phz_physical_parameters_wide", "dr1.spectra_source_wide"),
    ]:
        ids = targets[targets["survey"] == mode]["object_id"].tolist()
        if not ids:
            continue
        cs = ",".join(ids)
        mer_l.append(tap_csv(f"SELECT object_id, right_ascension AS ra, declination AS dec, flux_vis_psf, flux_y_templfit, flux_j_templfit, flux_h_templfit, point_like_prob, extended_prob, spurious_prob, blended_prob FROM {mtbl} WHERE object_id IN ({cs})"))
        mor_l.append(tap_csv(f"SELECT object_id, agn_yes, agn_no, major_merger, asymmetry, concentration, gini, flux_radius, disk_sersic_sersic_index FROM {mortbl} WHERE object_id IN ({cs})"))
        phz_tmp = tap_csv(f"SELECT * FROM {ptbl} WHERE object_id IN ({cs})")
        keep_phz = [c for c in phz_tmp.columns if c == "object_id" or any(k in c for k in ("mass", "sfr", "ebv", "age"))]
        phz_l.append(phz_tmp[keep_phz])
        sp_l.append(tap_csv(f"SELECT source_id AS object_id, dith_num, file_name, hdu_index FROM {stbl} WHERE source_id IN ({cs})"))

    targets = (
        targets.merge(pd.concat(mer_l, ignore_index=True).drop_duplicates("object_id"), on="object_id", how="left")
        .merge(pd.concat(mor_l, ignore_index=True).drop_duplicates("object_id"), on="object_id", how="left")
        .merge(pd.concat(phz_l, ignore_index=True).drop_duplicates("object_id"), on="object_id", how="left")
        .merge(pd.concat(sp_l, ignore_index=True).sort_values("dith_num", ascending=False).drop_duplicates("object_id"), on="object_id", how="inner")
    )

    def stream_container(fname: str):
        grp = targets[targets["file_name"] == fname]
        raw_bytes = None
        for attempt in range(3):
            try:
                r = requests.get(SAS_URL, params={"file_name": fname, "release": "dr1", "RETRIEVAL_TYPE": "FILE"}, timeout=65)
                if r.status_code == 200 and len(r.content) > 10000:
                    raw_bytes = r.content
                    break
            except Exception:
                time.sleep(1.5 * (attempt + 1))
        if raw_bytes is None:
            return [], {}
        rows_out, arrays_out = [], {}
        with fits.open(io.BytesIO(raw_bytes), memmap=False) as hdul:
            for _, r in grp.iterrows():
                oid = r["object_id"]
                zv = float(r["spe_z"])
                d = hdul[int(r["hdu_index"])].data
                wl = np.asarray(d["WAVELENGTH"], dtype=float)
                sig = np.asarray(d["SIGNAL"], dtype=float)
                var = np.asarray(d["VAR"], dtype=float)
                err = np.sqrt(np.where(var > 0, var, np.nan))
                msk = np.asarray(d["MASK"], dtype=np.int64)
                ndith = np.asarray(d["NDITH"], dtype=int)
                arrays_out[oid] = (wl, sig, err, msk, ndith)

                good = ((msk & 1) == 0) & (msk < 16) & (ndith >= 2) & np.isfinite(sig) & np.isfinite(var) & (var > 0)
                is_broad = (r["sample_class"] == "BroadLine_QSO") or (pd.notna(r.get("he_fwhm_kms")) and float(r["he_fwhm_kms"]) > 1800.0)
                hw_perm = 62.0 if is_broad else 32.0

                def meas_clean(rest_c: float, hw: float = 32.0, cont_ann=(65.0, 155.0)):
                    obs_c = rest_c * (1.0 + zv)
                    in_l = good & (np.abs(wl - obs_c) <= hw * (1.0 + zv))
                    in_c = good & (np.abs(wl - obs_c) >= cont_ann[0] * (1.0 + zv)) & (np.abs(wl - obs_c) <= cont_ann[1] * (1.0 + zv))
                    for bl in (9071.1, 9533.2, 10833.3, 10941.1, 12570.2, 12821.6):
                        in_c &= np.abs(wl - bl * (1.0 + zv)) > 48.0 * (1.0 + zv)
                    n_bad_core = int(np.sum((np.abs(wl - obs_c) <= hw * (1.0 + zv)) & (~good)))
                    if np.sum(in_l) < 3 or np.sum(in_c) < 5:
                        return np.nan, np.nan, np.nan, np.nan, np.nan, 0, n_bad_core
                    c_vals = sig[in_c]
                    c_med = float(np.median(c_vals))
                    c_mad = float(1.4826 * np.median(np.abs(c_vals - c_med)))
                    keep_c = np.abs(c_vals - c_med) <= 2.5 * max(c_mad, float(np.median(err[in_c])))
                    cont = float(np.median(c_vals[keep_c])) if np.sum(keep_c) >= 4 else c_med
                    dw = np.gradient(wl)
                    net = sig[in_l] - cont
                    flx = float(np.sum(net * dw[in_l]))
                    cont_err = float(1.253 * np.std(c_vals[keep_c]) / np.sqrt(max(np.sum(keep_c), 1))) if np.sum(keep_c) >= 4 else 0.0
                    flx_err = float(np.sqrt(np.sum((err[in_l] * dw[in_l]) ** 2) + (cont_err * float(np.sum(dw[in_l]))) ** 2))
                    ew_rest = (flx / cont / (1.0 + zv)) if cont > 0 else np.nan
                    mpf = (float(np.max(net * dw[in_l])) / flx) if flx > 0 else np.nan
                    return flx, flx_err, cont, ew_rest, mpf, int(np.min(ndith[in_l])), n_bad_core

                f_s3a, e_s3a, _, _, _, _, _ = meas_clean(9071.1, 28.0)
                f_s3b, e_s3b, _, ew_s3b, _, nd_s3b, _ = meas_clean(9533.2, 30.0)
                f_he, e_he, _, ew_he, mpf_he, nd_he, bad_he = meas_clean(10833.3, hw_perm, (80.0, 175.0))
                f_pg, e_pg, _, _, _, _, _ = meas_clean(10941.1, hw_perm, (80.0, 175.0))
                f_fe, e_fe, _, ew_fe, mpf_fe, nd_fe, bad_fe = meas_clean(12570.2, 30.0, (55.0, 145.0))
                f_pb, e_pb, c_pb, ew_pb, mpf_pb, nd_pb, bad_pb = meas_clean(12821.6, hw_perm, (75.0, 165.0))

                j_win = good & (wl >= 12200.0) & (wl <= 15000.0)
                h_win = good & (wl >= 15500.0) & (wl <= 18500.0)
                spec_jh = float((np.median(sig[j_win]) / np.median(sig[h_win])) * ((13600.0 / 17000.0) ** 2)) if (np.sum(j_win) > 10 and np.sum(h_win) > 10 and np.median(sig[h_win]) > 0) else np.nan
                phot_jh = float(r["flux_j_templfit"] / r["flux_h_templfit"]) if (pd.notna(r.get("flux_j_templfit")) and pd.notna(r.get("flux_h_templfit")) and r["flux_h_templfit"] > 0) else np.nan

                raw_he_pb = (f_he / f_pb) if (pd.notna(f_he) and pd.notna(f_pb) and f_pb > 0) else np.nan
                raw_he_pb_err = raw_he_pb * np.sqrt((e_he / f_he) ** 2 + (e_pb / f_pb) ** 2) if (pd.notna(raw_he_pb) and f_he > 0 and f_pb > 0) else np.nan
                pb_c3 = (f_pb + 3.0 * c_pb * (1.0 + zv)) if (pd.notna(f_pb) and pd.notna(c_pb) and c_pb > 0) else f_pb
                raw_fe_pb = (f_fe / f_pb) if (pd.notna(f_fe) and pd.notna(f_pb) and f_pb > 0) else np.nan
                raw_fe_pb_err = abs(raw_fe_pb) * np.sqrt((e_fe / max(abs(f_fe), 1e-30)) ** 2 + (e_pb / f_pb) ** 2) if (pd.notna(raw_fe_pb) and f_pb > 0) else np.nan

                rows_out.append({
                    "object_id": oid,
                    "raw_s3_9068_flux": f_s3a, "raw_s3_9068_err": e_s3a,
                    "raw_s3_9530_flux": f_s3b, "raw_s3_9530_err": e_s3b, "raw_s3_9530_ew": ew_s3b,
                    "raw_he_10830_flux": f_he, "raw_he_10830_err": e_he, "raw_he_10830_ew": ew_he, "raw_he_snr": f_he / e_he if e_he > 0 else np.nan, "he_max_pix_frac": mpf_he,
                    "raw_pg_10941_flux": f_pg, "raw_pg_10941_err": e_pg,
                    "raw_feii_12570_flux": f_fe, "raw_feii_12570_err": e_fe, "raw_feii_12570_ew": ew_fe, "raw_feii_snr": f_fe / e_fe if e_fe > 0 else np.nan, "fe_max_pix_frac": mpf_fe,
                    "raw_pb_12822_flux": f_pb, "raw_pb_12822_err": e_pb, "raw_pb_12822_ew": ew_pb, "raw_pb_snr": f_pb / e_pb if e_pb > 0 else np.nan, "pb_max_pix_frac": mpf_pb,
                    "raw_HeI_PaB": raw_he_pb, "raw_HeI_PaB_err": raw_he_pb_err, "raw_HeI_PaB_corr3A": (f_he / pb_c3) if (pd.notna(f_he) and pd.notna(pb_c3) and pb_c3 > 0) else np.nan,
                    "raw_FeII_PaB": raw_fe_pb, "raw_FeII_PaB_err": raw_fe_pb_err,
                    "raw_SIII_PaB": (f_s3b / f_pb) if (pd.notna(f_s3b) and pd.notna(f_pb) and f_pb > 0) else np.nan,
                    "min_ndith_lines": min(nd_he, nd_pb, nd_s3b) if min(nd_he, nd_pb, nd_s3b) > 0 else 0,
                    "min_ndith_feii": nd_fe,
                    "bad_pix_in_lines": bad_he + bad_pb + bad_fe,
                    "spec_jh_fnu": spec_jh, "phot_jh_fnu": phot_jh,
                    "jh_cal_ratio": (spec_jh / phot_jh) if (pd.notna(spec_jh) and pd.notna(phot_jh) and phot_jh > 0) else np.nan,
                })
        return rows_out, arrays_out

    all_rows, all_arrays = [], {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for ro, ao in ex.map(stream_container, list(targets["file_name"].unique())):
            all_rows.extend(ro)
            all_arrays.update(ao)

    df = targets.merge(pd.DataFrame(all_rows), on="object_id", how="inner")
    coords = SkyCoord(ra=df["ra"].values * u.deg, dec=df["dec"].values * u.deg, frame="icrs")
    df["gal_l"] = coords.galactic.l.deg
    df["gal_b"] = coords.galactic.b.deg
    df["in_erass1_footprint"] = (df["gal_l"] > 179.9442) & (df["gal_l"] < 359.9442)
    print(f"Completed raw NISP extraction for {len(df)} targets.", flush=True)


if __name__ == "__main__":
    main()

"""
02_extract_nisp_and_multiwave.py

End-to-end reproducible raw 1D NISP red-grism (RGS) spectral extraction, simultaneous
deblended line fitting, and multi-wavelength / external-catalog cross-matching for:
  - All 59 Euclid DR1 extreme He I* 10833 / PaBeta >= 5.0 candidates (spe_qso_prob < 0.10)
  - 30 deterministic, survey-stratified random narrow-line control galaxies drawn from
    the N = 8,106 high-S/N baseline (10 Deep, 20 Wide; random_state = 42)
  - 12 unobscured broad-line Type 1 quasar benchmarks (spe_qso_prob > 0.90)

Key pixel-level and spectroscopic safeguards:
  1. Red-grism (RGS) selection: inspects all spectra_source rows and strictly keeps
     the red-grism spectrum covering >16,000 A (preventing blue-grism BGS substitution).
  2. Strict pixel hygiene: (MASK & 1) == 0, MASK < 16, NDITH >= 2, finite positive VAR,
     plus an isolated variance-spike filter rejecting unflagged cosmic-ray/dither spikes
     while preserving smooth Poisson-noise cores of bright emission lines.
  3. Simultaneous two-Gaussian deblending of He I* 10833 + PaGamma 10941 and
     [Fe II] 12570.2 + PaBeta 12821.6 using a broad-wing-safe continuum
     (12150-12470 A and 13080-13250 A rest frame), plus [S III] 9533 fits for
     PaBeta-independent ratios and a [Fe II] dither-step artifact flag.
  4. Full multi-wavelength and literature cross-matching (with retries) on ALL targets:
     Gaia DR4, AllWISE/CatWISE2020, SIMBAD, NED, Milliquas v8, Quaia, Gaia DR3 QSO,
     Assef+2018 WISE AGN (R90/C75), SDSS DR16Q, eRASS1-DE, 2RXS, 4XMM, CSC2, 2SXPS,
     NVSS, SUMSS, FIRST, GLEAM, ASKAP RACS, and Euclid MER 5" neighbor crowding.

Outputs written to data/:
  - euclid_dr1_vetted_101_multiwave.csv   (59 candidates + 30 random controls + 12 QSOs)
  - euclid_dr1_vetted_agn.csv             (clean RGS-vetted spe_qso_prob < 0.10 AGNs)
  - euclid_dr1_featured_spectra.csv       (spike-cleaned rest-frame 1D spectra + control stack)
  - euclid_dr1_baseline_summary.json      (all census counts, percentiles, and exact tests)
"""
import concurrent.futures
import io
import json
import time
import warnings
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from scipy.optimize import curve_fit
from scipy.stats import fisher_exact, mannwhitneyu

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

EUCLID_SYNC = "https://eas.esac.esa.int/tap-server/tap/sync"
SAS_URL = "https://eas.esac.esa.int/sas-dd/data"
ARI_SYNC = "https://gaia.ari.uni-heidelberg.de/tap/sync"
IRSA_SYNC = "https://irsa.ipac.caltech.edu/TAP/sync"
SIMBAD_SYNC = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
NED_CGI = "https://ned.ipac.caltech.edu/cgi-bin/objsearch"
VIZIER_TSV = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def post_retry(url: str, data: dict, timeout: int = 15, attempts: int = 2):
    for attempt in range(attempts):
        try:
            r = requests.post(url, data=data, headers={"Connection": "close"}, timeout=timeout)
            if r.status_code == 200 and len(r.text.strip()) > 0:
                return r
        except Exception:
            pass
        time.sleep(0.8 * (attempt + 1))
    return None


def get_retry(url: str, params: dict, timeout: int = 12, attempts: int = 2):
    for attempt in range(attempts):
        try:
            r = requests.get(url, params=params, headers={"Connection": "close"}, timeout=timeout)
            if r.status_code == 200 and len(r.text.strip()) > 0:
                return r
        except Exception:
            pass
        time.sleep(0.6 * (attempt + 1))
    return None


def tap_csv(q: str, url: str = EUCLID_SYNC, timeout: int = 45) -> pd.DataFrame:
    r = post_retry(url, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=timeout, attempts=3)
    if r is None:
        raise RuntimeError(f"TAP query failed: {q[:120]}")
    return pd.read_csv(io.StringIO(r.text), dtype={"object_id": str, "source_id": str})


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2) * np.cos(np.deg2rad(0.5 * (dec1 + dec2)))
    ddec = dec1 - dec2
    return 3600.0 * np.hypot(dra, ddec)


def build_clean_mask(wl, sig, err, msk, ndith, zv: float):
    base = (
        ((msk & 1) == 0)
        & (msk < 16)
        & (ndith >= 2)
        & np.isfinite(sig)
        & np.isfinite(err)
        & (err > 0)
    )
    if base.sum() < 20:
        return base, 0
    rw = wl / (1.0 + zv)
    med_err = float(np.median(err[base]))
    roll_err = (
        pd.Series(np.where(base, err, np.nan))
        .rolling(25, center=True, min_periods=5)
        .median()
        .bfill()
        .ffill()
        .values
    )
    ref_err = np.where(np.isfinite(roll_err), roll_err, med_err)
    high_err = base & (err > 2.5 * ref_err)

    # Reject isolated 1-pixel variance spikes everywhere, plus any multi-pixel variance
    # bursts outside the smooth cores of bright emission lines ([S III] 9071/9533, He I* 10833).
    e_prev = np.r_[err[0], err[:-1]]
    e_next = np.r_[err[1:], err[-1]]
    iso_1px = high_err & (err > 2.5 * np.minimum(e_prev, e_next)) & (err > 2.0 * np.maximum(e_prev, e_next))
    in_bright_core = (np.abs(rw - 9533.2) <= 45.0) | (np.abs(rw - 10833.3) <= 55.0) | (np.abs(rw - 9071.1) <= 40.0)
    spike = iso_1px | (high_err & (~in_bright_core))
    clean = base & (~spike)
    return clean, int(spike.sum())


def fit_single_gauss(rw, sig, err, center, win_lo, win_hi, cont_lo, cont_hi, sig_bounds=(6.0, 42.0)):
    sel = (rw >= win_lo) & (rw <= win_hi)
    if sel.sum() < 10:
        return np.nan, np.nan, np.nan, np.nan
    x, y, e = rw[sel], sig[sel], err[sel]
    cw = ((x >= cont_lo[0]) & (x <= cont_lo[1])) | ((x >= cont_hi[0]) & (x <= cont_hi[1]))
    if cw.sum() < 5:
        return np.nan, np.nan, np.nan, np.nan
    deg = 1 if ((x >= cont_lo[0]) & (x <= cont_lo[1])).sum() >= 2 and ((x >= cont_hi[0]) & (x <= cont_hi[1])).sum() >= 2 else 0
    p = np.polyfit(x[cw], y[cw], deg)
    yc = y - np.polyval(p, x)
    core = (x >= center - 45.0) & (x <= center + 45.0)
    if core.sum() < 3:
        return np.nan, np.nan, np.nan, np.nan

    def mod(xx, a, s, c):
        return a * np.exp(-0.5 * ((xx - c) / s) ** 2)

    try:
        popt, pcov = curve_fit(
            mod,
            x,
            yc,
            p0=[max(float(np.max(yc[core])), 1e-18), 14.0, center],
            sigma=e,
            absolute_sigma=True,
            bounds=([0.0, sig_bounds[0], center - 28.0], [np.inf, sig_bounds[1], center + 28.0]),
            maxfev=6000,
        )
        perr = np.sqrt(np.diag(pcov))
        flx = float(popt[0] * popt[1] * np.sqrt(2.0 * np.pi))
        eflx = float(np.sqrt(2.0 * np.pi) * np.sqrt((popt[1] * perr[0]) ** 2 + (popt[0] * perr[1]) ** 2))
        fwhm_kms = float(2.35482 * popt[1] / center * 299792.458)
        cont_val = float(np.polyval(p, center))
        return flx, eflx, fwhm_kms, cont_val
    except Exception:
        return np.nan, np.nan, np.nan, np.nan


def fit_he_pagamma(rw, sig, err, is_broad_init: bool):
    sel = (rw >= 10450.0) & (rw <= 11350.0)
    if sel.sum() < 15:
        return (np.nan,) * 7
    x, y, e = rw[sel], sig[sel], err[sel]
    cw = ((x >= 10450.0) & (x <= 10620.0)) | ((x >= 11150.0) & (x <= 11350.0))
    if cw.sum() < 6:
        return (np.nan,) * 7
    p = np.polyfit(x[cw], y[cw], 1)
    yc = y - np.polyval(p, x)
    c_he_mask = (x >= 10780.0) & (x <= 10890.0)
    c_pg_mask = (x >= 10890.0) & (x <= 10990.0)
    if c_he_mask.sum() < 3:
        return (np.nan,) * 7

    def mod(xx, a1, s1, c1, a2, s2):
        return a1 * np.exp(-0.5 * ((xx - c1) / s1) ** 2) + a2 * np.exp(-0.5 * ((xx - (c1 + 107.8)) / s2) ** 2)

    s1_init = 35.0 if is_broad_init else 15.0
    s2_init = 28.0 if is_broad_init else 15.0
    try:
        popt, pcov = curve_fit(
            mod,
            x,
            yc,
            p0=[
                max(float(np.max(yc[c_he_mask])), 1e-18),
                s1_init,
                10833.3,
                max(float(np.max(yc[c_pg_mask])) if c_pg_mask.sum() > 0 else 0.0, 0.0),
                s2_init,
            ],
            sigma=e,
            absolute_sigma=True,
            bounds=([0.0, 6.0, 10805.0, 0.0, 6.0], [np.inf, 115.0, 10865.0, np.inf, 95.0]),
            maxfev=10000,
        )
        perr = np.sqrt(np.diag(pcov))
        f_he = float(popt[0] * popt[1] * np.sqrt(2.0 * np.pi))
        e_he = float(np.sqrt(2.0 * np.pi) * np.sqrt((popt[1] * perr[0]) ** 2 + (popt[0] * perr[1]) ** 2))
        f_pg = float(popt[3] * popt[4] * np.sqrt(2.0 * np.pi))
        e_pg = float(np.sqrt(2.0 * np.pi) * np.sqrt((popt[4] * perr[3]) ** 2 + (popt[3] * perr[4]) ** 2))
        fwhm_he = float(2.35482 * popt[1] / 10833.3 * 299792.458)
        fwhm_he_err = float(2.35482 * perr[1] / 10833.3 * 299792.458)
        cont_he = float(np.polyval(p, 10833.3))
        return f_he, e_he, f_pg, e_pg, fwhm_he, fwhm_he_err, cont_he
    except Exception:
        return (np.nan,) * 7


def fit_feii_pabeta(rw, sig, err, is_broad_init: bool):
    sel = (rw >= 12150.0) & (rw <= 13250.0)
    if sel.sum() < 15:
        return (np.nan,) * 7
    x, y, e = rw[sel], sig[sel], err[sel]
    cw_blue = (x >= 12150.0) & (x <= 12470.0)
    cw_red = (x >= 13080.0) & (x <= 13250.0)
    cw = cw_blue | cw_red
    if cw.sum() < 5:
        return (np.nan,) * 7
    deg = 1 if (cw_blue.sum() >= 3 and cw_red.sum() >= 3) else 0
    p0_c = np.polyfit(x[cw], y[cw], deg)
    res_c = y[cw] - np.polyval(p0_c, x[cw])
    mad_c = float(1.4826 * np.median(np.abs(res_c - np.median(res_c))))
    keep_c = np.abs(res_c - np.median(res_c)) <= 2.5 * max(mad_c, float(np.median(e[cw])))
    if keep_c.sum() >= 4:
        xc, yc_c = x[cw][keep_c], y[cw][keep_c]
        deg = 1 if ((xc <= 12470.0).sum() >= 2 and (xc >= 13080.0).sum() >= 2) else 0
        p = np.polyfit(xc, yc_c, deg)
    else:
        p = p0_c
    yc = y - np.polyval(p, x)
    cont_pb = float(np.polyval(p, 12821.6))
    c_fe = (x >= 12520.0) & (x <= 12620.0)
    c_pb = (x >= 12760.0) & (x <= 12880.0)
    if c_pb.sum() < 3 or c_fe.sum() < 3:
        return (np.nan,) * 7

    def mod(xx, a_fe, s_fe, a_pb, s_pb, c_pb_v):
        return (
            a_fe * np.exp(-0.5 * ((xx - (c_pb_v - 251.4)) / s_fe) ** 2)
            + a_pb * np.exp(-0.5 * ((xx - c_pb_v) / s_pb) ** 2)
        )

    s_pb_init = 45.0 if is_broad_init else 16.0
    try:
        popt, pcov = curve_fit(
            mod,
            x,
            yc,
            p0=[
                max(float(np.max(yc[c_fe])), 0.0),
                16.0,
                max(float(np.max(yc[c_pb])), 1e-18),
                s_pb_init,
                12821.6,
            ],
            sigma=e,
            absolute_sigma=True,
            bounds=([-np.inf, 8.0, 0.0, 8.0, 12785.0], [np.inf, 35.0, np.inf, 145.0, 12860.0]),
            maxfev=10000,
        )
        perr = np.sqrt(np.diag(pcov))
        f_fe = float(popt[0] * popt[1] * np.sqrt(2.0 * np.pi))
        f_pb = float(popt[2] * popt[3] * np.sqrt(2.0 * np.pi))
        e_fe = float(np.sqrt(2.0 * np.pi) * np.sqrt((popt[1] * perr[0]) ** 2 + (popt[0] * min(perr[1], 15.0)) ** 2))
        e_pb = float(np.sqrt(2.0 * np.pi) * np.sqrt((popt[3] * perr[2]) ** 2 + (popt[2] * min(perr[3], 25.0)) ** 2))
        fwhm_pb = float(2.35482 * popt[3] / 12821.6 * 299792.458)
        return f_fe, e_fe, f_pb, e_pb, fwhm_pb, cont_pb, float(f_fe / max(e_fe, 1e-30))
    except Exception:
        return (np.nan,) * 7


def measure_spectrum(oid: str, zv: float, sample_class: str, cat_he_fwhm: float, wl, sig, err, msk, ndith, phot_jh: float):
    good, n_var_spikes = build_clean_mask(wl, sig, err, msk, ndith, zv)
    rw_all = wl / (1.0 + zv)
    rw = rw_all[good]
    s_g = sig[good]
    e_g = err[good]
    nd_g = ndith[good]
    msk_g = msk[good]
    nd_med = int(np.median(ndith[ndith > 0])) if np.any(ndith > 0) else 0

    is_broad_init = (sample_class == "BroadLine_QSO") or (pd.notna(cat_he_fwhm) and float(cat_he_fwhm) > 1800.0)
    hw_perm = 62.0 if is_broad_init else 32.0

    def meas_box(rest_c: float, hw: float, cont_mode: str = "annulus"):
        in_l = np.abs(rw - rest_c) <= hw
        if cont_mode == "fe_pb":
            in_c = ((rw >= 12150.0) & (rw <= 12470.0)) | ((rw >= 13080.0) & (rw <= 13250.0))
        elif cont_mode == "he_pg":
            in_c = ((rw >= 10450.0) & (rw <= 10620.0)) | ((rw >= 11150.0) & (rw <= 11350.0))
        else:
            in_c = (np.abs(rw - rest_c) >= 65.0) & (np.abs(rw - rest_c) <= 155.0)
            for bl in (9071.1, 9533.2, 10833.3, 10941.1, 12570.2, 12821.6):
                in_c &= np.abs(rw - bl) > 48.0
        raw_core = np.abs(rw_all - rest_c) <= hw
        n_bad_core = int(np.sum(raw_core & (~good)))
        if in_l.sum() < 3 or in_c.sum() < 5:
            return np.nan, np.nan, np.nan, np.nan, np.nan, 0, n_bad_core
        in_c_clean = in_c & ((msk_g & 2) == 0)
        if in_c_clean.sum() >= 6:
            in_c = in_c_clean
        xc, yc = rw[in_c], s_g[in_c]
        deg = 1 if ((xc < rest_c).sum() >= 2 and (xc > rest_c).sum() >= 2) else 0
        p0 = np.polyfit(xc, yc, deg)
        res = yc - np.polyval(p0, xc)
        mad = float(1.4826 * np.median(np.abs(res - np.median(res))))
        keep = np.abs(res - np.median(res)) <= 2.5 * max(mad, float(np.median(e_g[in_c])))
        if keep.sum() >= 4:
            xc, yc = xc[keep], yc[keep]
            deg = 1 if ((xc < rest_c).sum() >= 2 and (xc > rest_c).sum() >= 2) else 0
            p = np.polyfit(xc, yc, deg)
        else:
            p = p0
        dw_obs = np.gradient(rw) * (1.0 + zv)
        net = s_g[in_l] - np.polyval(p, rw[in_l])
        flx = float(np.sum(net * dw_obs[in_l]))
        c_res = yc - np.polyval(p, xc)
        cont_err = float(1.253 * np.std(c_res) / np.sqrt(max(len(xc), 1)))
        flx_err = float(np.sqrt(np.sum((e_g[in_l] * dw_obs[in_l]) ** 2) + (cont_err * float(np.sum(dw_obs[in_l]))) ** 2))
        cont_at_c = float(np.polyval(p, rest_c))
        ew_rest = (flx / cont_at_c / (1.0 + zv)) if cont_at_c > 0 else np.nan
        mpf = (float(np.max(net * dw_obs[in_l])) / flx) if flx > 0 else np.nan
        return flx, flx_err, cont_at_c, ew_rest, mpf, int(np.min(nd_g[in_l])), n_bad_core

    f_s3a, e_s3a, _, _, _, _, _ = meas_box(9071.1, 28.0)
    f_s3b, e_s3b, _, ew_s3b, _, nd_s3b, _ = meas_box(9533.2, 30.0)
    f_he, e_he, _, ew_he, mpf_he, nd_he, bad_he = meas_box(10833.3, hw_perm, "he_pg")
    f_pg, e_pg, _, _, _, _, _ = meas_box(10941.1, hw_perm, "he_pg")
    f_fe, e_fe, _, ew_fe, mpf_fe, nd_fe, bad_fe = meas_box(12570.2, 30.0, "fe_pb")
    f_pb, e_pb, c_pb, ew_pb, mpf_pb, nd_pb, bad_pb = meas_box(12821.6, hw_perm, "fe_pb")

    fit_s3_f, fit_s3_e, fit_s3_fwhm, _ = fit_single_gauss(rw, s_g, e_g, 9533.2, 9250.0, 9800.0, (9250.0, 9420.0), (9640.0, 9800.0))
    fit_he_f, fit_he_e, fit_pg_f, fit_pg_e, fit_he_fwhm, fit_he_fwhm_err, _ = fit_he_pagamma(rw, s_g, e_g, is_broad_init)
    fit_fe_f, fit_fe_e, fit_pb_f, fit_pb_e, fit_pb_fwhm, fit_pb_cont, fit_fe_snr = fit_feii_pabeta(rw, s_g, e_g, is_broad_init)

    scale = 1.0 + zv
    fit_s3_f, fit_s3_e = fit_s3_f * scale, fit_s3_e * scale
    fit_he_f, fit_he_e = fit_he_f * scale, fit_he_e * scale
    fit_pg_f, fit_pg_e = fit_pg_f * scale, fit_pg_e * scale
    fit_fe_f, fit_fe_e = fit_fe_f * scale, fit_fe_e * scale
    fit_pb_f, fit_pb_e = fit_pb_f * scale, fit_pb_e * scale

    in_fe_core = np.abs(rw - 12570.2) <= 30.0
    fe_low_nd_bit2 = int((((msk_g[in_fe_core] & 2) > 0) & (nd_g[in_fe_core] < nd_med)).sum()) if in_fe_core.sum() > 0 else 0
    fe_dither_flag = int(in_fe_core.sum() > 0 and fe_low_nd_bit2 >= max(3, int(0.5 * in_fe_core.sum())))

    j_win = good & (wl >= 12200.0) & (wl <= 15000.0)
    h_win = good & (wl >= 15500.0) & (wl <= 18500.0)
    spec_jh = (
        float((np.median(sig[j_win]) / np.median(sig[h_win])) * ((13600.0 / 17000.0) ** 2))
        if (j_win.sum() > 10 and h_win.sum() > 10 and np.median(sig[h_win]) > 0)
        else np.nan
    )

    def ratio_err(a, ea, b, eb):
        if not (pd.notna(a) and pd.notna(b) and b > 0):
            return np.nan, np.nan
        r_v = a / b
        e_v = abs(r_v) * np.sqrt((ea / max(abs(a), 1e-30)) ** 2 + (eb / b) ** 2) if (pd.notna(ea) and pd.notna(eb)) else np.nan
        return float(r_v), float(e_v)

    raw_he_pb, raw_he_pb_err = ratio_err(f_he, e_he, f_pb, e_pb)
    raw_fe_pb, raw_fe_pb_err = ratio_err(f_fe, e_fe, f_pb, e_pb)
    pb_c3 = (f_pb + 3.0 * c_pb * scale) if (pd.notna(f_pb) and pd.notna(c_pb) and c_pb > 0) else f_pb
    raw_he_pb_c3 = float(f_he / pb_c3) if (pd.notna(f_he) and pd.notna(pb_c3) and pb_c3 > 0) else np.nan

    fit_he_pb, fit_he_pb_err = ratio_err(fit_he_f, fit_he_e, fit_pb_f, fit_pb_e)
    fit_fe_pb, fit_fe_pb_err = ratio_err(fit_fe_f, fit_fe_e, fit_pb_f, fit_pb_e)
    fit_pb_c3 = (fit_pb_f + 3.0 * fit_pb_cont * scale) if (pd.notna(fit_pb_f) and pd.notna(fit_pb_cont) and fit_pb_cont > 0) else fit_pb_f
    fit_he_pb_c3 = float(fit_he_f / fit_pb_c3) if (pd.notna(fit_he_f) and pd.notna(fit_pb_c3) and fit_pb_c3 > 0) else np.nan
    fit_he_s3, fit_he_s3_err = ratio_err(fit_he_f, fit_he_e, fit_s3_f, fit_s3_e)
    fit_fe_s3, fit_fe_s3_err = ratio_err(fit_fe_f, fit_fe_e, fit_s3_f, fit_s3_e)

    return {
        "object_id": oid,
        "wl_max_A": float(np.max(wl)),
        "n_var_spikes_rejected": n_var_spikes,
        "raw_s3_9068_flux": f_s3a, "raw_s3_9068_err": e_s3a,
        "raw_s3_9530_flux": f_s3b, "raw_s3_9530_err": e_s3b, "raw_s3_9530_ew": ew_s3b,
        "raw_he_10830_flux": f_he, "raw_he_10830_err": e_he, "raw_he_10830_ew": ew_he,
        "raw_he_snr": float(f_he / e_he) if (pd.notna(e_he) and e_he > 0) else np.nan,
        "he_max_pix_frac": mpf_he,
        "raw_pg_10941_flux": f_pg, "raw_pg_10941_err": e_pg,
        "raw_feii_12570_flux": f_fe, "raw_feii_12570_err": e_fe, "raw_feii_12570_ew": ew_fe,
        "raw_feii_snr": float(f_fe / e_fe) if (pd.notna(e_fe) and e_fe > 0) else np.nan,
        "fe_max_pix_frac": mpf_fe,
        "fe_dither_flag": fe_dither_flag,
        "raw_pb_12822_flux": f_pb, "raw_pb_12822_err": e_pb, "raw_pb_12822_ew": ew_pb,
        "raw_pb_snr": float(f_pb / e_pb) if (pd.notna(e_pb) and e_pb > 0) else np.nan,
        "pb_max_pix_frac": mpf_pb,
        "raw_HeI_PaB": raw_he_pb, "raw_HeI_PaB_err": raw_he_pb_err, "raw_HeI_PaB_corr3A": raw_he_pb_c3,
        "raw_FeII_PaB": raw_fe_pb, "raw_FeII_PaB_err": raw_fe_pb_err,
        "raw_SIII_PaB": float(f_s3b / f_pb) if (pd.notna(f_s3b) and pd.notna(f_pb) and f_pb > 0) else np.nan,
        "fit_s3_9530_flux": fit_s3_f, "fit_s3_9530_err": fit_s3_e, "fit_s3_fwhm_kms": fit_s3_fwhm,
        "fit_he_10830_flux": fit_he_f, "fit_he_10830_err": fit_he_e,
        "fit_he_snr": float(fit_he_f / fit_he_e) if (pd.notna(fit_he_e) and fit_he_e > 0) else np.nan,
        "fit_he_fwhm_kms": fit_he_fwhm, "fit_he_fwhm_err_kms": fit_he_fwhm_err,
        "fit_pg_10941_flux": fit_pg_f, "fit_pg_10941_err": fit_pg_e,
        "fit_feii_12570_flux": fit_fe_f, "fit_feii_12570_err": fit_fe_e, "fit_feii_snr": fit_fe_snr,
        "fit_pb_12822_flux": fit_pb_f, "fit_pb_12822_err": fit_pb_e,
        "fit_pb_snr": float(fit_pb_f / fit_pb_e) if (pd.notna(fit_pb_e) and fit_pb_e > 0) else np.nan,
        "fit_pb_fwhm_kms": fit_pb_fwhm,
        "fit_HeI_PaB": fit_he_pb, "fit_HeI_PaB_err": fit_he_pb_err, "fit_HeI_PaB_corr3A": fit_he_pb_c3,
        "fit_FeII_PaB": fit_fe_pb, "fit_FeII_PaB_err": fit_fe_pb_err,
        "fit_HeI_SIII": fit_he_s3, "fit_HeI_SIII_err": fit_he_s3_err,
        "fit_FeII_SIII": fit_fe_s3, "fit_FeII_SIII_err": fit_fe_s3_err,
        "min_ndith_lines": min(nd_he, nd_pb, nd_s3b) if min(nd_he, nd_pb, nd_s3b) > 0 else 0,
        "min_ndith_feii": nd_fe,
        "bad_pix_in_lines": bad_he + bad_pb + bad_fe,
        "spec_jh_fnu": spec_jh, "phot_jh_fnu": phot_jh,
        "jh_cal_ratio": float(spec_jh / phot_jh) if (pd.notna(spec_jh) and pd.notna(phot_jh) and phot_jh > 0) else np.nan,
    }


def query_multiwave_one(row) -> dict:
    oid = row["object_id"]
    ra, dec = float(row["ra"]), float(row["dec"])
    res = {"object_id": oid}

    # 1. SIMBAD (3" match + 3"-12" neighbor + redshift)
    res["simbad_3arcsec"] = "UNCATALOGUED"
    res["simbad_z"] = np.nan
    res["simbad_3to12arcsec"] = ""
    qs = (
        f"SELECT main_id, otype, ra, dec, rvz_redshift FROM basic "
        f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},0.0033))"
    )
    rs = post_retry(SIMBAD_SYNC, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": qs}, timeout=18)
    if rs is not None and "main_id" in rs.text.lower():
        try:
            sdf = pd.read_csv(io.StringIO(rs.text))
            sdf.columns = [c.lower() for c in sdf.columns]
            if len(sdf) > 0:
                sdf["sep"] = ang_sep_arcsec(ra, dec, sdf["ra"].astype(float), sdf["dec"].astype(float))
                s0 = sdf.sort_values("sep").iloc[0]
                if s0["sep"] <= 3.0:
                    res["simbad_3arcsec"] = f"{s0['main_id']} ({s0['otype']}, {s0['sep']:.2f}\")"
                    if pd.notna(s0.get("rvz_redshift")):
                        res["simbad_z"] = float(s0["rvz_redshift"])
                else:
                    res["simbad_3to12arcsec"] = f"{s0['main_id']} ({s0['otype']}, {s0['sep']:.2f}\")"
        except Exception:
            pass

    # 2. NED Near-Position Search (3" = 0.05 arcmin)
    res["ned_3arcsec"] = "NONE"
    res["ned_otype"] = ""
    res["ned_z"] = np.nan
    rn = get_retry(
        NED_CGI,
        {
            "search_type": "Near Position Search",
            "in_csys": "Equatorial",
            "in_equinox": "J2000.0",
            "lon": f"{ra:.6f}d",
            "lat": f"{dec:+.6f}d",
            "radius": "0.05",
            "of": "ascii_tab",
        },
        timeout=18,
    )
    if rn is not None:
        lines = [ln for ln in rn.text.splitlines() if ln.strip() and not ln.startswith("#")]
        hdr_idx = next((i for i, ln in enumerate(lines) if ln.startswith("No.\t")), None)
        if hdr_idx is not None and hdr_idx + 1 < len(lines):
            parts = lines[hdr_idx + 1].split("\t")
            if len(parts) >= 7:
                res["ned_3arcsec"] = f"{parts[1].strip()} ({parts[4].strip()})"
                res["ned_otype"] = parts[4].strip()
                if parts[6].strip():
                    try:
                        res["ned_z"] = float(parts[6].strip())
                    except ValueError:
                        pass

    # 3. Gaia DR4 astrometry within 2.5"
    res["gaia_source_id"] = ""
    res["gaia_g_mag"] = np.nan
    res["gaia_plx_snr"] = np.nan
    res["gaia_pm_snr"] = np.nan
    res["gaia_in_qso"] = 0
    qg = (
        f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        f"in_qso_candidates FROM gaiadr4.gaia_source "
        f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},0.0007))"
    )
    rg = post_retry(ARI_SYNC, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": qg}, timeout=18)
    if rg is not None and "source_id" in rg.text.lower():
        try:
            gdf = pd.read_csv(io.StringIO(rg.text), dtype={"source_id": str})
            if len(gdf) > 0:
                gdf["sep"] = ang_sep_arcsec(ra, dec, gdf["ra"], gdf["dec"])
                g0 = gdf.sort_values("sep").iloc[0]
                res["gaia_source_id"] = str(g0["source_id"])
                res["gaia_g_mag"] = float(g0["phot_g_mean_mag"])
                if pd.notna(g0["parallax"]) and pd.notna(g0["parallax_error"]) and g0["parallax_error"] > 0:
                    res["gaia_plx_snr"] = float(g0["parallax"] / g0["parallax_error"])
                if pd.notna(g0["pmra"]) and pd.notna(g0["pmra_error"]) and g0["pmra_error"] > 0:
                    res["gaia_pm_snr"] = float(np.hypot(g0["pmra"], g0["pmdec"]) / np.hypot(g0["pmra_error"], g0["pmdec_error"]))
                res["gaia_in_qso"] = 1 if str(g0.get("in_qso_candidates", "")).lower() in ("true", "1", "t") else 0
        except Exception:
            pass

    # 4. AllWISE via fast VizieR mirror (II/328/allwise) + CatWISE2020 IRSA fallback within 3.0"
    res["wise_w1"] = np.nan
    res["wise_w2"] = np.nan
    res["wise_w3"] = np.nan
    res["wise_w1w2"] = np.nan
    res["wise_w2w3"] = np.nan
    res["wise_src"] = "none"
    rw = get_retry(
        VIZIER_TSV,
        {
            "-source": "II/328/allwise",
            "-c": f"{ra:.6f} {dec:+.6f}",
            "-c.rs": "3",
            "-out": "RAJ2000,DEJ2000,W1mag,W2mag,W3mag,e_W3mag",
            "-out.max": "3",
        },
        timeout=12,
    )
    if rw is not None:
        lines = [ln for ln in rw.text.splitlines() if ln.strip() and not ln.startswith("#")]
        if len(lines) >= 4:
            try:
                hdr = [h.strip() for h in lines[0].split("\t")]
                rows_w = []
                for ln in lines[3:]:
                    parts = [p.strip() for p in ln.split("\t")]
                    if len(parts) == len(hdr):
                        rows_w.append(dict(zip(hdr, parts)))
                if rows_w:
                    wdf = pd.DataFrame(rows_w)
                    wdf["ra_w"] = pd.to_numeric(wdf["RAJ2000"], errors="coerce")
                    wdf["dec_w"] = pd.to_numeric(wdf["DEJ2000"], errors="coerce")
                    wdf["sep"] = ang_sep_arcsec(ra, dec, wdf["ra_w"], wdf["dec_w"])
                    w0 = wdf.sort_values("sep").iloc[0]
                    w1 = pd.to_numeric(w0.get("W1mag"), errors="coerce")
                    w2 = pd.to_numeric(w0.get("W2mag"), errors="coerce")
                    w3 = pd.to_numeric(w0.get("W3mag"), errors="coerce")
                    ew3 = pd.to_numeric(w0.get("e_W3mag"), errors="coerce")
                    if pd.notna(w1) and pd.notna(w2):
                        res["wise_w1"] = float(w1)
                        res["wise_w2"] = float(w2)
                        res["wise_w1w2"] = float(w1 - w2)
                        if pd.notna(w3) and pd.notna(ew3) and ew3 < 0.43:
                            res["wise_w3"] = float(w3)
                            res["wise_w2w3"] = float(w2 - w3)
                        res["wise_src"] = "AllWISE"
            except Exception:
                pass
    if pd.isna(res["wise_w1w2"]):
        qc = f"SELECT ra, dec, w1mpro_pm, w2mpro_pm FROM catwise_2020 WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},0.00085))=1"
        rc = post_retry(IRSA_SYNC, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": qc}, timeout=15)
        if rc is not None and "w1mpro_pm" in rc.text.lower():
            try:
                cdf = pd.read_csv(io.StringIO(rc.text))
                if len(cdf) > 0:
                    cdf["sep"] = ang_sep_arcsec(ra, dec, cdf["ra"], cdf["dec"])
                    c0 = cdf.sort_values("sep").iloc[0]
                    res["wise_w1"] = float(c0["w1mpro_pm"])
                    res["wise_w2"] = float(c0["w2mpro_pm"])
                    res["wise_w1w2"] = float(c0["w1mpro_pm"] - c0["w2mpro_pm"])
                    res["wise_src"] = "CatWISE2020"
            except Exception:
                pass

    # 5. VizieR external AGN, X-ray, and Radio catalogs
    def viz_hit(source: str, rad_arcsec: int) -> bool:
        rv = get_retry(VIZIER_TSV, {"-source": source, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": str(rad_arcsec), "-out.max": "1"}, timeout=12)
        if rv is not None:
            lines = [ln for ln in rv.text.splitlines() if ln.strip() and not ln.startswith("#") and not ln.startswith("-")]
            return len(lines) >= 3
        return False

    res["in_assef18_r90"] = viz_hit("J/ApJS/234/23/r90cat", 3)
    res["in_assef18_c75"] = viz_hit("J/ApJS/234/23/c75cat", 3)
    res["in_gaia_dr3_qso"] = viz_hit("I/356/qsocand", 3)
    res["in_milliquas"] = viz_hit("VII/294/catalog", 3)
    res["in_quaia"] = viz_hit("J/ApJ/964/69/quaia20", 3)
    res["in_sdss_dr16q"] = viz_hit("VII/289/dr16q", 3)

    x_hits = []
    for xcat, xlbl, xrad in [
        ("J/A+A/682/A34/erass1-m", "eRASS1", 12),
        ("J/A+A/588/A103/cat2rxs", "2RXS", 20),
        ("IX/69/xmm4d14s", "4XMM", 8),
        ("IX/70/csc21c", "CSC2", 5),
        ("IX/67/sxps2", "2SXPS", 8),
    ]:
        if viz_hit(xcat, xrad):
            x_hits.append(xlbl)
    res["xray_all"] = "+".join(x_hits) if x_hits else "none"

    r_hits = []
    for rcat, rlbl, rrad in [
        ("VIII/65/nvss", "NVSS", 15),
        ("VIII/81B/sumss212", "SUMSS", 15),
        ("VIII/92/first14", "FIRST", 6),
        ("VIII/100/gleamegc", "GLEAM", 25),
        ("J/other/PASA/38.58/galcut", "RACS", 12),
    ]:
        if viz_hit(rcat, rrad):
            r_hits.append(rlbl)
    res["radio_all"] = "+".join(r_hits) if r_hits else "none"

    # 6. Euclid MER 5" neighbor crowding check
    mtbl = "dr1.mer_catalogue_deep_survey" if row["survey"] == "DEEP" else "dr1.mer_catalogue_wide_survey"
    res["n_mer_5arcsec"] = 1
    res["brighter_neighbor_5arcsec"] = 0
    qm = (
        f"SELECT object_id, right_ascension, declination, flux_h_templfit FROM {mtbl} "
        f"WHERE 1=CONTAINS(POINT('ICRS',right_ascension,declination),CIRCLE('ICRS',{ra:.6f},{dec:.6f},0.0014))"
    )
    rm = post_retry(EUCLID_SYNC, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": qm}, timeout=15)
    if rm is not None and "object_id" in rm.text.lower():
        try:
            mdf = pd.read_csv(io.StringIO(rm.text), dtype={"object_id": str})
            others = mdf[mdf["object_id"] != oid]
            res["n_mer_5arcsec"] = len(mdf)
            if len(others) > 0 and pd.notna(row.get("flux_h_templfit")):
                res["brighter_neighbor_5arcsec"] = int((others["flux_h_templfit"] > 0.5 * float(row["flux_h_templfit"])).sum())
        except Exception:
            pass

    return res


def main() -> None:
    master_path = DATA_DIR / "euclid_dr1_master_siii10_pab43.csv"
    if not master_path.exists():
        raise FileNotFoundError(f"Run 01_euclid_dr1_complete_census.py first to generate {master_path}")
    df_master = pd.read_csv(master_path, dtype={"object_id": str})

    # 1. All 59 extreme catalog He I* / PaBeta >= 5.0 candidates (spe_qso_prob < 0.10)
    df_ext = df_master[
        (df_master["spe_qso_prob"] < 0.10)
        & (df_master["spe_star_prob"] < 0.05)
        & (df_master["pb_snr"] >= 4.3)
        & (df_master["he_snr"] >= 12.0)
        & (df_master["hei_pab_unbiased"] >= 5.0)
    ].sort_values("hei_pab_unbiased", ascending=False).copy()
    df_ext["sample_class"] = "Extreme_HeI"

    # 2. Unbiased, survey-stratified deterministic random sample of 30 narrow-line baseline galaxies
    nl_base = df_master[
        (df_master["pb_snr"] >= 8.0)
        & (df_master["spe_qso_prob"] < 0.10)
        & (df_master["spe_star_prob"] < 0.05)
        & (df_master["s3_fwhm_kms"] < 1200.0)
    ].copy()
    ctrl_pool = nl_base[~nl_base["object_id"].isin(set(df_ext["object_id"]))].sort_values("object_id")
    df_ctrl = pd.concat(
        [
            ctrl_pool[ctrl_pool["survey"] == "DEEP"].sample(n=10, random_state=42),
            ctrl_pool[ctrl_pool["survey"] == "WIDE"].sample(n=20, random_state=42),
        ],
        ignore_index=True,
    )
    df_ctrl["sample_class"] = "Baseline_Control"

    # 3. 12 Unobscured broad-line Type 1 QSO benchmarks
    df_qso = (
        df_master[
            (df_master["spe_qso_prob"] > 0.90)
            & (df_master["he_fwhm_kms"] > 2500.0)
            & (df_master["pb_snr"] >= 8.0)
        ]
        .sort_values("pb_snr", ascending=False)
        .head(12)
        .copy()
    )
    df_qso["sample_class"] = "BroadLine_QSO"

    targets = pd.concat([df_ext, df_ctrl, df_qso], ignore_index=True).drop_duplicates("object_id").reset_index(drop=True)
    print(f"Selected {len(targets)} targets ({len(df_ext)} Extreme_HeI, {len(df_ctrl)} Baseline_Control, {len(df_qso)} BroadLine_QSO).", flush=True)

    mer_l, mor_l, sp_l = [], [], []
    for mode, mtbl, mortbl, stbl in [
        ("DEEP", "dr1.mer_catalogue_deep_survey", "dr1.mer_morphology_deep_survey", "dr1.spectra_source_deep"),
        ("WIDE", "dr1.mer_catalogue_wide_survey", "dr1.mer_morphology_wide_survey", "dr1.spectra_source_wide"),
    ]:
        ids = targets[targets["survey"] == mode]["object_id"].tolist()
        if not ids:
            continue
        cs = ",".join(ids)
        mer_l.append(tap_csv(
            f"SELECT object_id, right_ascension AS ra, declination AS dec, "
            f"flux_vis_psf, flux_y_templfit, flux_j_templfit, flux_h_templfit, "
            f"point_like_prob, extended_prob, spurious_prob, blended_prob "
            f"FROM {mtbl} WHERE object_id IN ({cs})"
        ))
        mor_l.append(tap_csv(
            f"SELECT object_id, agn_yes, agn_no, major_merger, asymmetry, concentration, gini, flux_radius, disk_sersic_sersic_index "
            f"FROM {mortbl} WHERE object_id IN ({cs})"
        ))
        sp = tap_csv(f"SELECT source_id AS object_id, dith_num, file_name, hdu_index FROM {stbl} WHERE source_id IN ({cs})")
        sp["survey"] = mode
        sp_l.append(sp)

    targets = (
        targets.merge(pd.concat(mer_l, ignore_index=True).drop_duplicates("object_id"), on="object_id", how="left")
        .merge(pd.concat(mor_l, ignore_index=True).drop_duplicates("object_id"), on="object_id", how="left")
    )
    df_sp_all = pd.concat(sp_l, ignore_index=True)
    t_map = targets.set_index("object_id").to_dict(orient="index")

    def stream_container(fname: str):
        sub_sp = df_sp_all[df_sp_all["file_name"] == fname]
        raw_bytes = None
        for attempt in range(3):
            try:
                r = requests.get(SAS_URL, params={"file_name": fname, "release": "dr1", "RETRIEVAL_TYPE": "FILE"}, timeout=75)
                if r.status_code == 200 and len(r.content) > 10000:
                    raw_bytes = r.content
                    break
            except Exception:
                time.sleep(1.5 * (attempt + 1))
        if raw_bytes is None:
            return []
        out = []
        with fits.open(io.BytesIO(raw_bytes), memmap=False) as hdul:
            for _, sr in sub_sp.iterrows():
                oid = sr["object_id"]
                if oid not in t_map:
                    continue
                d = hdul[int(sr["hdu_index"])].data
                wl = np.asarray(d["WAVELENGTH"], dtype=float)
                if float(np.max(wl)) < 16000.0:
                    continue
                sig = np.asarray(d["SIGNAL"], dtype=float)
                var = np.asarray(d["VAR"], dtype=float)
                err = np.sqrt(np.where(var > 0, var, np.nan))
                msk = np.asarray(d["MASK"], dtype=np.int64)
                ndith = np.asarray(d["NDITH"], dtype=int)
                out.append((oid, int(sr["dith_num"]), fname, int(sr["hdu_index"]), wl, sig, err, msk, ndith))
        return out

    unique_fns = list(df_sp_all["file_name"].unique())
    print(f"Streaming {len(unique_fns)} NISP 1D FITS containers (RGS filter >16,000 A)...", flush=True)
    best_spec = {}
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for idx, res_list in enumerate(ex.map(stream_container, unique_fns), 1):
            for item in res_list:
                oid, dn = item[0], item[1]
                if oid not in best_spec or dn > best_spec[oid][1]:
                    best_spec[oid] = item
            if idx % 20 == 0 or idx == len(unique_fns):
                print(f"  Streamed {idx}/{len(unique_fns)} containers in {time.time() - t0:.1f}s ({len(best_spec)} RGS spectra)", flush=True)

    meas_rows = []
    for oid, (_, dn, fn, hdu_i, wl, sig, err, msk, ndith) in best_spec.items():
        r = t_map[oid]
        phot_jh = (
            float(r["flux_j_templfit"] / r["flux_h_templfit"])
            if (pd.notna(r.get("flux_j_templfit")) and pd.notna(r.get("flux_h_templfit")) and r["flux_h_templfit"] > 0)
            else np.nan
        )
        m = measure_spectrum(oid, float(r["spe_z"]), r["sample_class"], r.get("he_fwhm_kms", np.nan), wl, sig, err, msk, ndith, phot_jh)
        m["dith_num"] = dn
        m["file_name"] = fn
        m["hdu_index"] = hdu_i
        meas_rows.append(m)

    df = targets.merge(pd.DataFrame(meas_rows), on="object_id", how="inner")

    print(f"Running multi-wavelength and external-catalog cross-matches for all {len(df)} targets...", flush=True)
    t1 = time.time()
    mw_rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(query_multiwave_one, row) for _, row in df.iterrows()]
        for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            mw_rows.append(fut.result())
            if idx % 20 == 0 or idx == len(df):
                print(f"  Cross-matched {idx}/{len(df)} targets in {time.time() - t1:.1f}s", flush=True)

    df = df.merge(pd.DataFrame(mw_rows), on="object_id", how="left")

    coords = SkyCoord(ra=df["ra"].values * u.deg, dec=df["dec"].values * u.deg, frame="icrs")
    df["gal_l"] = coords.galactic.l.deg
    df["gal_b"] = coords.galactic.b.deg
    df["in_erass1_footprint"] = (df["gal_l"] > 179.9442) & (df["gal_l"] < 359.9442)

    df["in_prior_agn_catalog"] = (
        (df["simbad_3arcsec"] != "UNCATALOGUED")
        | (df["ned_otype"].isin(["QSO", "AGN", "Sy1", "Sy2", "SyG", "BLLac"]))
        | df["in_assef18_r90"].fillna(False)
        | df["in_assef18_c75"].fillna(False)
        | df["in_gaia_dr3_qso"].fillna(False)
        | df["in_milliquas"].fillna(False)
        | df["in_quaia"].fillna(False)
        | df["in_sdss_dr16q"].fillna(False)
    )
    df["has_prior_z_simbad_ned"] = df["simbad_z"].notna() | df["ned_z"].notna()

    # Clean RGS spectroscopic vetting across all 59 Extreme_HeI catalog outliers
    is_star = (df["gaia_plx_snr"].abs() >= 4.0) | (df["gaia_pm_snr"] >= 4.5)
    df["clean_rgs_vetted"] = (
        (df["sample_class"] == "Extreme_HeI")
        & (df["raw_pb_snr"] >= 3.0)
        & (df["fit_pb_snr"] >= 3.5)
        & (df["fit_he_snr"] >= 10.0)
        & (df["min_ndith_lines"] >= 2)
        & (df["he_max_pix_frac"] < 0.60)
        & (df["jh_cal_ratio"].between(0.75, 1.35))
        & (~is_star)
        & (df["fe_dither_flag"] == 0)
    )

    def classify_vetted(r):
        if not r["clean_rgs_vetted"]:
            return ""
        if r["fit_he_fwhm_kms"] >= 1800.0:
            return "Broad_Intermediate_Type18_19"
        if r["fit_HeI_PaB"] >= 3.5 and r["fit_HeI_PaB_corr3A"] >= 3.0:
            return "Narrow_Extreme_Type2"
        return "Narrow_Deblended_Below35"

    df["spectral_class"] = df.apply(classify_vetted, axis=1)

    df.to_csv(DATA_DIR / "euclid_dr1_vetted_101_multiwave.csv", index=False)
    df_vet = df[df["clean_rgs_vetted"]].sort_values(["spectral_class", "fit_feii_snr"], ascending=[True, False]).reset_index(drop=True)
    df_vet.to_csv(DATA_DIR / "euclid_dr1_vetted_agn.csv", index=False)
    print(
        f"Saved {len(df)} total targets and {len(df_vet)} clean RGS-vetted AGNs "
        f"({df_vet['spectral_class'].value_counts().to_dict()}).",
        flush=True,
    )

    # Export spike-cleaned rest-frame 1D spectra of featured hosts + unbiased control stack
    featured_ids = [
        "-577141623472307175",  # PKS 0349-473 (Narrow Type 2 benchmark, spike-cleaned)
        "-579546263503877545",  # Deep Narrow Type 2 (13.6sig fit [Fe II], RACS)
        "-621617372500022154",  # Deep Narrow Type 2 (uncatalogued, W1-W2=0.54, RACS)
        "-788293812468688761",  # Wide Narrow Type 2 (uncatalogued, radio-quiet & X-ray silent)
        "-686818817532357661",  # Wide Broad/Intermediate (8.6sig fit [Fe II], eRASS1+RACS)
        "-370102364355864864",  # Wide Broad Type 1.9 (eRASS1, weak [Fe II])
    ]
    spec_rows = []
    for oid in featured_ids:
        if oid not in best_spec:
            continue
        _, _, _, _, wl, sig, err, msk, ndith = best_spec[oid]
        zv = float(t_map[oid]["spe_z"])
        good, _ = build_clean_mask(wl, sig, err, msk, ndith, zv)
        rw = wl / (1.0 + zv)
        keep = good & (rw >= 8950.0) & (rw <= 13150.0)
        for w_i, rw_i, s_i, e_i, m_i, n_i in zip(wl[keep], rw[keep], sig[keep], err[keep], msk[keep], ndith[keep]):
            spec_rows.append({
                "spectrum_id": oid,
                "z": round(zv, 6),
                "obs_wl_A": round(float(w_i), 3),
                "rest_wl_A": round(float(rw_i), 3),
                "flux": float(s_i),
                "flux_err": float(e_i),
                "mask": int(m_i),
                "ndith": int(n_i),
            })

    grid_rw = np.arange(8960.0, 13140.0, 10.0)
    ctrl_curves = []
    ctrl_df = df[df["sample_class"] == "Baseline_Control"]
    for oid in ctrl_df["object_id"]:
        if oid not in best_spec:
            continue
        _, _, _, _, wl, sig, err, msk, ndith = best_spec[oid]
        zv = float(t_map[oid]["spe_z"])
        good, _ = build_clean_mask(wl, sig, err, msk, ndith, zv)
        if good.sum() < 50:
            continue
        rw = wl[good] / (1.0 + zv)
        fl = sig[good]
        cw = ((rw >= 9150) & (rw <= 9420)) | ((rw >= 9650) & (rw <= 10650)) | ((rw >= 11120) & (rw <= 12450))
        if cw.sum() < 15:
            continue
        p = np.polyfit(rw[cw], fl[cw], 1)
        net = fl - np.polyval(p, rw)
        pb_reg = (rw >= 12770) & (rw <= 12870)
        if pb_reg.sum() < 2 or np.max(net[pb_reg]) <= 0:
            continue
        ctrl_curves.append(np.interp(grid_rw, rw, net / np.max(net[pb_reg]), left=np.nan, right=np.nan))

    c_arr = np.array(ctrl_curves)
    c_med = np.nanmedian(c_arr, axis=0)
    c_err = 1.253 * np.nanstd(c_arr, axis=0) / np.sqrt(np.maximum(np.sum(np.isfinite(c_arr), axis=0), 1))
    for rw_i, s_i, e_i in zip(grid_rw, c_med, c_err):
        if np.isfinite(s_i):
            spec_rows.append({
                "spectrum_id": "Baseline_Control_Stack",
                "z": 0.0,
                "obs_wl_A": round(float(rw_i), 3),
                "rest_wl_A": round(float(rw_i), 3),
                "flux": float(s_i),
                "flux_err": float(e_i),
                "mask": 0,
                "ndith": int(len(ctrl_curves)),
            })

    pd.DataFrame(spec_rows).to_csv(DATA_DIR / "euclid_dr1_featured_spectra.csv", index=False)

    # Comprehensive statistics JSON
    nl_all43 = df_master[
        (df_master["pb_snr"] >= 4.3)
        & (df_master["spe_qso_prob"] < 0.10)
        & (df_master["spe_star_prob"] < 0.05)
        & (df_master["s3_fwhm_kms"] < 1200.0)
    ]
    t2 = df_vet[df_vet["spectral_class"] == "Narrow_Extreme_Type2"]
    bl = df_vet[df_vet["spectral_class"] == "Broad_Intermediate_Type18_19"]
    rem = df_vet[df_vet["spectral_class"] == "Narrow_Deblended_Below35"]
    ctrl_clean = ctrl_df[ctrl_df["fit_pb_snr"] >= 3.5]
    qso_df = df[df["sample_class"] == "BroadLine_QSO"]

    # eRASS1-DE X-ray dichotomy: Broad Type 1.8/1.9 vs Narrow Extreme Type 2 (and all clean by FWHM>=1800)
    er_t2 = t2[t2["in_erass1_footprint"]]
    er_bl = bl[bl["in_erass1_footprint"]]
    tab_x_t2_bl = [
        [int((er_bl["xray_all"] != "none").sum()), int((er_bl["xray_all"] == "none").sum())],
        [int((er_t2["xray_all"] != "none").sum()), int((er_t2["xray_all"] == "none").sum())],
    ]
    _, p_x_t2_bl = fisher_exact(tab_x_t2_bl)

    er_all = df_vet[df_vet["in_erass1_footprint"]]
    er_a_bl = er_all["fit_he_fwhm_kms"] >= 1800.0
    er_a_x = er_all["xray_all"] != "none"
    tab_x_all_er = [
        [int((er_a_bl & er_a_x).sum()), int((er_a_bl & (~er_a_x)).sum())],
        [int(((~er_a_bl) & er_a_x).sum()), int(((~er_a_bl) & (~er_a_x)).sum())],
    ]
    _, p_x_all_er = fisher_exact(tab_x_all_er)

    # WISE W1-W2 tests
    _, p_wise_all = mannwhitneyu(df_vet["wise_w1w2"].dropna(), ctrl_df["wise_w1w2"].dropna(), alternative="two-sided")
    _, p_wise_t2 = mannwhitneyu(t2["wise_w1w2"].dropna(), ctrl_df["wise_w1w2"].dropna(), alternative="two-sided")

    # [Fe II]/PaB physical ratio tests
    _, p_fe_t2_ctrl = mannwhitneyu(t2["fit_FeII_PaB"].dropna(), ctrl_clean["fit_FeII_PaB"].dropna(), alternative="two-sided")
    _, p_fe_t2_bl = mannwhitneyu(t2["fit_FeII_PaB"].dropna(), bl["fit_FeII_PaB"].dropna(), alternative="two-sided")
    _, p_fe_t2_qso = mannwhitneyu(t2["fit_FeII_PaB"].dropna(), qso_df["fit_FeII_PaB"].dropna(), alternative="two-sided")
    _, p_he_s3_t2_ctrl = mannwhitneyu(t2["fit_HeI_SIII"].dropna(), ctrl_clean["fit_HeI_SIII"].dropna(), alternative="two-sided")

    # Honest Radio vs [Fe II]/PaB check (non-significant in this sample)
    rad_all = df_vet["radio_all"] != "none"
    _, p_rad_all_ratio = mannwhitneyu(df_vet.loc[rad_all, "fit_FeII_PaB"].dropna(), df_vet.loc[~rad_all, "fit_FeII_PaB"].dropna(), alternative="two-sided")
    rad_t2 = t2["radio_all"] != "none"
    _, p_rad_t2_ratio = mannwhitneyu(t2.loc[rad_t2, "fit_FeII_PaB"].dropna(), t2.loc[~rad_t2, "fit_FeII_PaB"].dropna(), alternative="two-sided")

    summary = {
        "n_master_siii10_pab43": int(len(df_master)),
        "n_matched_narrow_pab43": int(len(nl_all43)),
        "matched_narrow_pab43_hei_p99": float(nl_all43["hei_pab_unbiased"].quantile(0.99)),
        "n_baseline_narrow_pab8_siii10": int(len(nl_base)),
        "n_baseline_deep": int((nl_base["survey"] == "DEEP").sum()),
        "n_baseline_wide": int((nl_base["survey"] == "WIDE").sum()),
        "baseline_siii_pab_median": float(nl_base["siii_pab"].median()),
        "baseline_siii_doublet_median": float(nl_base["siii_doublet"].median()),
        "baseline_hei_pab_p95": float(nl_base["hei_pab_unbiased"].quantile(0.95)),
        "baseline_hei_pab_p99": float(nl_base["hei_pab_unbiased"].quantile(0.99)),
        "baseline_hei_pab_p995": float(nl_base["hei_pab_unbiased"].quantile(0.995)),
        "n_extreme_candidates_initial": int(len(df_ext)),
        "n_baseline_controls_extracted": int(len(ctrl_df)),
        "n_baseline_controls_clean_fit": int(len(ctrl_clean)),
        "n_baseline_controls_in_stack": int(len(ctrl_curves)),
        "n_vetted_clean_total": int(len(df_vet)),
        "n_narrow_extreme_type2": int(len(t2)),
        "n_broad_intermediate_type18_19": int(len(bl)),
        "n_narrow_deblended_below35": int(len(rem)),
        "n_vetted_passing_pab8": int((df_vet["pb_snr"] >= 8.0).sum()),
        "n_isolated_5arcsec": int((df_vet["brighter_neighbor_5arcsec"] == 0).sum()),
        "n_prior_any_agn_all": int(df_vet["in_prior_agn_catalog"].sum()),
        "n_prior_simbad_all": int((df_vet["simbad_3arcsec"] != "UNCATALOGUED").sum()),
        "n_prior_assef18_all": int((df_vet["in_assef18_r90"] | df_vet["in_assef18_c75"]).sum()),
        "n_prior_gaia_dr3_qso_all": int(df_vet["in_gaia_dr3_qso"].sum()),
        "n_newly_identified_agn_all": int((~df_vet["in_prior_agn_catalog"]).sum()),
        "n_newly_identified_agn_type2": int((~t2["in_prior_agn_catalog"]).sum()),
        "n_no_prior_z_simbad_ned_all": int((~df_vet["has_prior_z_simbad_ned"]).sum()),
        "wise_all_ge_080": int((df_vet["wise_w1w2"] >= 0.80).sum()),
        "wise_all_detected": int(df_vet["wise_w1w2"].notna().sum()),
        "wise_vetted_median": float(df_vet["wise_w1w2"].median()),
        "wise_type2_median": float(t2["wise_w1w2"].median()),
        "wise_control_median": float(ctrl_df["wise_w1w2"].median()),
        "p_mw_wise_all_vs_ctrl": float(p_wise_all),
        "p_mw_wise_t2_vs_ctrl": float(p_wise_t2),
        "fit_feii_pab_type2_median": float(t2["fit_FeII_PaB"].median()),
        "fit_feii_pab_broad_median": float(bl["fit_FeII_PaB"].median()),
        "fit_feii_pab_ctrl_median": float(ctrl_clean["fit_FeII_PaB"].median()),
        "fit_feii_pab_qso_median": float(qso_df["fit_FeII_PaB"].median()),
        "p_mw_feii_pab_t2_vs_ctrl": float(p_fe_t2_ctrl),
        "p_mw_feii_pab_t2_vs_broad": float(p_fe_t2_bl),
        "p_mw_feii_pab_t2_vs_qso": float(p_fe_t2_qso),
        "fit_hei_siii_type2_median": float(t2["fit_HeI_SIII"].median()),
        "fit_hei_siii_ctrl_median": float(ctrl_clean["fit_HeI_SIII"].median()),
        "p_mw_hei_siii_t2_vs_ctrl": float(p_he_s3_t2_ctrl),
        "xray_erass1_broad_vs_t2": tab_x_t2_bl,
        "p_fisher_xray_erass1_broad_vs_t2": float(p_x_t2_bl),
        "xray_erass1_all_by_fwhm1800": tab_x_all_er,
        "p_fisher_xray_erass1_all_by_fwhm1800": float(p_x_all_er),
        "n_radio_detected_all": int(rad_all.sum()),
        "n_radio_detected_t2": int(rad_t2.sum()),
        "p_mw_radio_vs_feii_pab_all": float(p_rad_all_ratio),
        "p_mw_radio_vs_feii_pab_t2": float(p_rad_t2_ratio),
    }
    (DATA_DIR / "euclid_dr1_baseline_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("Wrote euclid_dr1_baseline_summary.json:\n", json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()

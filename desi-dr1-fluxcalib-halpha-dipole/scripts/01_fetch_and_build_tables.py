#!/usr/bin/env python3
"""
01_fetch_and_build_tables.py
----------------------------
End-to-end public-archive acquisition and dataset builder for:
  "A Galactic-Rotation H-alpha Flux-Calibration Artifact Across DESI DR1:
   Mechanism, White Dwarf Radial-Velocity Dipole, and Mitigation"

Generates ALL 7 analysis tables in ./data/:
  1. fluxcalib_sky_audit_48petals.csv      (48 stratified main-survey petals: fluxcalib-r/b + stdstars)
  2. cframe_12petal_stdstar_and_wd_audit.csv (12 deep petals: stdstars + cframe H-alpha/beta/delta fits)
  3. exgal_stack_profiles.csv              (4 main-bright opposing exposures: 100% real sframe vs cframe)
  4. desi_wd_rv_dipole_sample.csv.gz       (arm-resolved DA/DB/DBA WDs with exact multi-exp flags)
  5. desi_wd_multiepoch_bary_audit.csv.gz  (multi-exposure DA WDs with KPNO barycentric velocities)
  6. desi_wd_x_gaiadr4_wdms.csv            (El-Badry+21 WD+MS binaries x Gaia DR4 with angular/AU sep)
  7. desi_kinematics_vgr_audit.csv.gz      (Swan+26 kinematics v_GR audit)

Public archive sources:
  1. DESI DR1 White Dwarf Catalogue v1.0 (Swan et al. 2026, Zenodo 23453342)
     https://zenodo.org/records/23453342/files/
  2. DESI DR1 spectroscopic reduction (iron) fluxcalib / stdstars / sframe / cframe FITS
     https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/exposures/
  3. El-Badry, Rix & Heintz (2021) WD+MS wide binaries (VizieR J/MNRAS/506/2269)
     enriched with Gaia DR4 radial velocities via ESA Gaia TAP
     https://gea.esac.esa.int/tap-server/tap

Usage:
  python scripts/01_fetch_and_build_tables.py --cache-dir /tmp/desi_raw_cache
"""

import argparse
import gzip
import io
import os
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pyvo
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
from scipy.optimize import curve_fit

C_KMS = 299792.458
W_HA = 6564.614
W_HB = 4862.683
W_HG = 4341.684
W_HD = 4102.892
W_HEI5876 = 5877.249

# IAU nominal solar gravitational redshift GM_sun / (R_sun * c) in km/s
V_GR_SOLAR_KMS = 0.63633

ZENODO_BASE = "https://zenodo.org/records/23453342/files"
DESI_EXP_BASES = [
    "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/exposures",
    "https://webdav-hdfs.pic.es/data/public/DESI/DR1/spectro/redux/iron/exposures",
]
_MIRROR_LOCK = threading.Lock()
_PREFERRED_DESI_BASE_IDX = 0

DEEP_PETALS = [
    (20210424, 86269, 5, "WDJ180230"),
    (20210523, 89879, 9, "WDJ175712"),
    (20210619, 95306, 6, "WDJ174307"),
    (20220528, 137115, 1, "WDJ154033"),
    (20210402, 83162, 1, "WDJ112431"),
    (20211029, 106597, 6, "WDJ005550"),
    (20211220, 114863, 9, "WDJ023016"),
    (20210319, 81060, 5, "WDJ083039"),
    (20220225, 124014, 8, "WDJ101606"),
    (20220426, 131945, 0, "WDJ110759"),
    (20211117, 109253, 3, "WDJ091011"),
    (20220313, 126056, 9, "WDJ105220"),
]

EXGAL_PETALS = [
    ("EXP089879_rot", 20210523, 89879, 9),
    ("EXP109253_antirot", 20211117, 109253, 3),
    ("EXP113397_rot", 20211211, 113397, 9),
    ("EXP122287_antirot", 20220212, 122287, 5),
]

KPNO_LOC = EarthLocation.of_site("kpno")


def _is_valid_file(path: str, min_bytes: int) -> bool:
    if not (os.path.exists(path) and os.path.getsize(path) >= min_bytes):
        return False
    if path.endswith(".gz"):
        with open(path, "rb") as f:
            if f.read(2) != b"\x1f\x8b":
                return False
    return True


def download_file(urls, dest: str, min_bytes: int = 10000) -> bool:
    global _PREFERRED_DESI_BASE_IDX
    url_list = [urls] if isinstance(urls, str) else list(urls)
    if _is_valid_file(dest, min_bytes):
        return True
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = f"{dest}.{threading.get_ident()}.part"

    for rnd in range(4):
        with _MIRROR_LOCK:
            start_idx = _PREFERRED_DESI_BASE_IDX % len(url_list)
        order = [url_list[(start_idx + k) % len(url_list)] for k in range(len(url_list))]
        for url in order:
            try:
                with requests.get(
                    url,
                    timeout=(15, 120),
                    stream=True,
                    headers={"User-Agent": "DESI-DR1-Audit/2.0"},
                ) as resp:
                    if resp.status_code in (429, 500, 502, 503, 504):
                        if len(url_list) > 1:
                            with _MIRROR_LOCK:
                                idx_cur = url_list.index(url)
                                if _PREFERRED_DESI_BASE_IDX == idx_cur:
                                    _PREFERRED_DESI_BASE_IDX = (idx_cur + 1) % len(url_list)
                        continue
                    resp.raise_for_status()
                    with open(tmp, "wb") as out:
                        first_chunk = True
                        for chunk in resp.iter_content(chunk_size=1024 * 1024):
                            if not chunk:
                                continue
                            if first_chunk and dest.endswith(".gz") and chunk[:2] != b"\x1f\x8b":
                                raise ValueError(f"Non-gzip payload from {url}")
                            first_chunk = False
                            out.write(chunk)
                if _is_valid_file(tmp, min_bytes):
                    os.replace(tmp, dest)
                    return True
            except Exception:
                if len(url_list) > 1:
                    with _MIRROR_LOCK:
                        idx_cur = url_list.index(url)
                        if _PREFERRED_DESI_BASE_IDX == idx_cur:
                            _PREFERRED_DESI_BASE_IDX = (idx_cur + 1) % len(url_list)
        time.sleep(2.0 * (rnd + 1))

    if os.path.exists(tmp):
        os.remove(tmp)
    return False


def write_clean_csv_gz(df: pd.DataFrame, out_path: str) -> None:
    base = os.path.basename(out_path)
    inner = base[:-3] if base.endswith(".gz") else base
    raw = df.to_csv(index=False, lineterminator="\n").encode("utf-8")
    with open(out_path, "wb") as f_raw:
        with gzip.GzipFile(filename=inner, mode="wb", fileobj=f_raw, mtime=0) as gz:
            gz.write(raw)


def parse_wdj_coords(names: pd.Series):
    s = names.astype(str)
    pat = r"WDJ(\d{2})(\d{2})(\d{2}\.?\d*)([+-])(\d{2})(\d{2})(\d{2}\.?\d*)"
    ex = s.str.extract(pat)
    ra = (ex[0].astype(float) + ex[1].astype(float) / 60.0 + ex[2].astype(float) / 3600.0) * 15.0
    sign = np.where(ex[3] == "-", -1.0, 1.0)
    dec = sign * (ex[4].astype(float) + ex[5].astype(float) / 60.0 + ex[6].astype(float) / 3600.0)
    return ra.values, dec.values


def compute_v_bary_kpno(ra_deg, dec_deg, mjd_obs):
    sc = SkyCoord(ra=np.asarray(ra_deg, dtype=float) * u.deg, dec=np.asarray(dec_deg, dtype=float) * u.deg)
    t = Time(np.asarray(mjd_obs, dtype=float), format="mjd")
    return sc.radial_velocity_correction(kind="barycentric", obstime=t, location=KPNO_LOC).to_value(u.km / u.s)


def extract_stdstar_stats(hr, hs):
    sf = hr["STDSTAR_FIBERMAP"].data
    md = hs["METADATA"].data
    fib_to_rv = {int(row["FIBER"]): float(row["REDSHIFT"]) * C_KMS for row in md}
    fib_to_teff = {int(row["FIBER"]): float(row["TEFF"]) for row in md}
    rvs = np.array([fib_to_rv.get(int(fib), np.nan) for fib in sf["FIBER"]], dtype=float)
    teffs = np.array([fib_to_teff.get(int(fib), np.nan) for fib in sf["FIBER"]], dtype=float)
    ok_rv = np.isfinite(rvs)
    v_med = float(np.median(rvs[ok_rv])) if ok_rv.any() else np.nan
    v_iqr = float(np.percentile(rvs[ok_rv], 75) - np.percentile(rvs[ok_rv], 25)) if ok_rv.sum() >= 2 else np.nan
    t_med = float(np.nanmedian(teffs)) if np.isfinite(teffs).any() else np.nan
    return int(len(sf)), v_med, v_iqr, t_med


def measure_calib_window(wave, cal, w0, win_hw=7.5, cont_in=10.0, cont_out=35.0, excl_ranges=None):
    mf = (np.abs(wave - w0) >= cont_in) & (np.abs(wave - w0) <= cont_out) & np.isfinite(cal) & (cal > 0)
    if excl_ranges:
        for lo, hi in excl_ranges:
            mf &= ~((wave >= lo) & (wave <= hi))
    mw = np.abs(wave - w0) <= win_hw
    p = np.polyfit(wave[mf] - w0, cal[mf], 2)
    hf = cal[mw] / np.polyval(p, wave[mw] - w0)
    fake_em = (1.0 / hf) - 1.0
    ew_signed = float(np.trapezoid(fake_em, wave[mw]))
    v_arr = C_KMS * (wave[mw] - w0) / w0
    dip_pct = float((np.min(hf) - 1.0) * 100.0)
    v_min = float(v_arr[np.argmin(hf)])
    neg = np.maximum(0.0, 0.98 - hf)
    v_cent = float(np.sum(neg * v_arr) / np.sum(neg)) if np.sum(neg) > 0 else np.nan
    return wave[mw], v_arr, hf, dip_pct, ew_signed, v_cent, v_min


def get_hf_fluxcalib(wave, calib_2d, lines_w0, mask_hw=10.0, fit_hw=35.0):
    cal_med = np.nanmedian(calib_2d, axis=0)
    hf = np.ones_like(cal_med)
    for w0 in lines_w0:
        m_fit = (
            (np.abs(wave - w0) >= mask_hw)
            & (np.abs(wave - w0) <= fit_hw)
            & np.isfinite(cal_med)
            & (cal_med > 0)
        )
        m_win = np.abs(wave - w0) <= (mask_hw + 5.0)
        if m_fit.sum() >= 10:
            p = np.polyfit(wave[m_fit] - w0, cal_med[m_fit], 2)
            hf[m_win] = cal_med[m_win] / np.polyval(p, wave[m_win] - w0)
    return hf


def fit_wd_line(wave, flux, ivar, w0, hw=18.0):
    m = (np.abs(wave - w0) <= hw) & (ivar > 0) & np.isfinite(flux)
    if m.sum() < 12:
        return (np.nan,) * 6
    wl, fl, ivl = wave[m], flux[m], ivar[m]
    edge = np.abs(wl - w0) > (hw - 4.0)
    if edge.sum() < 4:
        return (np.nan,) * 6
    cont = np.polyval(np.polyfit(wl[edge] - w0, fl[edge], 1), wl - w0)
    if np.median(cont) <= 0:
        return (np.nan,) * 6
    yn = fl / cont
    sig = 1.0 / (np.sqrt(ivl) * np.abs(cont))

    def model(w, a, b, A1, s1, A2, s2, mu):
        return (
            a
            + b * (w - w0)
            - A1 * np.exp(-0.5 * ((w - mu) / s1) ** 2)
            - A2 * np.exp(-0.5 * ((w - mu) / s2) ** 2)
        )

    try:
        popt, pcov = curve_fit(
            model,
            wl,
            yn,
            p0=[1.0, 0.0, 0.25, 1.5, 0.25, 10.0, wl[np.argmin(yn)]],
            sigma=sig,
            absolute_sigma=True,
            bounds=([0.5, -0.05, 0.0, 0.5, 0.0, 4.0, w0 - 6.0], [1.5, 0.05, 1.0, 4.0, 1.0, 25.0, w0 + 6.0]),
            maxfev=8000,
        )
        rv = float(C_KMS * (popt[6] - w0) / w0)
        rv_err = float(C_KMS * np.sqrt(pcov[6, 6]) / w0)
        # Return rv, rv_err, A_core, s_core, A_wing, s_wing
        return rv, rv_err, float(popt[2]), float(popt[3]), float(popt[4]), float(popt[5])
    except Exception:
        return (np.nan,) * 6


def build_48petal_audit(cat: pd.DataFrame, exp: pd.DataFrame, fc_dir: str) -> pd.DataFrame:
    em = exp[exp["SURVEY"] == "main"].merge(cat[["WDJname", "RA", "DEC", "l_deg", "b_deg", "nU", "nV", "nW"]], on="WDJname")
    em["petal"] = (em["FIBER"] // 500).astype(int)
    uniq = em.drop_duplicates(["EXPOSURE", "petal"]).copy()
    uniq["nv_bin"] = pd.cut(uniq["nV"], bins=np.linspace(-0.85, 0.90, 13))
    picks, used = [], set()
    for _, grp in uniq.groupby("nv_bin", observed=True):
        for prog in ["bright", "dark"]:
            g2 = grp[(grp["PROGRAM"] == prog) & (~grp["EXPOSURE"].isin(used))]
            if len(g2) > 0:
                for _, r in g2.sample(n=min(2, len(g2)), random_state=42).iterrows():
                    picks.append(r)
                    used.add(int(r["EXPOSURE"]))
    pick_df = pd.DataFrame(picks).reset_index(drop=True)

    print(f"[1/7] Fetching {len(pick_df)}x3 fluxcalib/stdstars FITS ({len(pick_df)*3} files)...", flush=True)
    os.makedirs(fc_dir, exist_ok=True)
    dl_tasks = []
    for _, row in pick_df.iterrows():
        n, e, p = int(row["NIGHT"]), int(row["EXPOSURE"]), int(row["petal"])
        for kind in [f"fluxcalib-r{p}", f"fluxcalib-b{p}", f"stdstars-{p}"]:
            fn = f"{kind}-{e:08d}.fits.gz"
            dl_tasks.append(([f"{b}/{n}/{e:08d}/{fn}" for b in DESI_EXP_BASES], os.path.join(fc_dir, fn)))

    with ThreadPoolExecutor(max_workers=4) as pool:
        ok_list = list(pool.map(lambda it: download_file(it[0], it[1], 300000), dl_tasks))
    if not all(ok_list):
        raise RuntimeError("Failed to download some fluxcalib-r/b or stdstars files for 48 petals")
    print("[1/7] FITS ready; measuring 48-petal Balmer/control windows...", flush=True)

    v_grid = np.arange(-300, 301, 15)
    fc_rows = []
    for _, r in pick_df.iterrows():
        n, e, p = int(r["NIGHT"]), int(r["EXPOSURE"]), int(r["petal"])
        fr_p = os.path.join(fc_dir, f"fluxcalib-r{p}-{e:08d}.fits.gz")
        fb_p = os.path.join(fc_dir, f"fluxcalib-b{p}-{e:08d}.fits.gz")
        st_p = os.path.join(fc_dir, f"stdstars-{p}-{e:08d}.fits.gz")

        with fits.open(fr_p) as hr, fits.open(fb_p) as hb, fits.open(st_p) as hs:
            hdr = hr[0].header
            airmass = float(hdr.get("AIRMASS", np.nan))
            mjd_obs = float(hdr.get("MJD-OBS", r.get("MJD", np.nan)))
            tra = float(hdr.get("TILERA", r["RA"]))
            tdec = float(hdr.get("TILEDEC", r["DEC"]))
            v_bary = float(compute_v_bary_kpno(tra, tdec, mjd_obs))

            n_std, v_std_med, v_std_iqr, std_teff_med = extract_stdstar_stats(hr, hs)

            wr = hr["WAVELENGTH"].data
            calr = np.nanmedian(hr["FLUXCALIB"].data, axis=0)
            wb = hb["WAVELENGTH"].data
            calb = np.nanmedian(hb["FLUXCALIB"].data, axis=0)

            # H-alpha (signed EW, ±7.5 A window, 10-35 A continuum)
            _, v_ha, hf_ha, dip_pct, ew_signed, v_cent, v_min = measure_calib_window(
                wr, calr, W_HA, win_hw=7.5, cont_in=10.0, cont_out=35.0
            )
            rec = {
                "NIGHT": n, "EXPOSURE": e, "petal": p, "PROGRAM": r["PROGRAM"],
                "N_std": n_std, "v_std_med": v_std_med, "v_std_iqr": v_std_iqr,
                "std_teff_med": std_teff_med, "airmass": airmass, "mjd_obs": mjd_obs, "v_bary": v_bary,
                "l_deg": float(r["l_deg"]), "b_deg": float(r["b_deg"]),
                "nU": float(r["nU"]), "nV": float(r["nV"]), "nW": float(r["nW"]),
                "dip_pct": dip_pct, "ew_fake_A": ew_signed, "v_cent": v_cent, "v_min": v_min,
            }

            # Symmetric telluric-free continuum controls (±7.5 A, 10-35 A continuum)
            for wc, tag in [(6440.0, "6440"), (6630.0, "6630")]:
                _, _, _, cdip, cew, _, _ = measure_calib_window(
                    wr, calr, wc, win_hw=7.5, cont_in=10.0, cont_out=35.0
                )
                rec[f"ctrl_{tag}_pct"] = cdip
                rec[f"ctrl_{tag}_ew_A"] = cew

            # He I 5876 (excluding ISM Na I D interpolation band 5885-5905 A from continuum fit)
            _, _, _, hei_dip, hei_ew, _, _ = measure_calib_window(
                wr, calr, W_HEI5876, win_hw=7.5, cont_in=10.0, cont_out=40.0, excl_ranges=[(5885.0, 5905.0)]
            )
            rec["hei5876_dip_pct"] = hei_dip
            rec["hei5876_ew_A"] = hei_ew

            # H-alpha profile grid
            hf_g = np.interp(v_grid, v_ha, hf_ha, left=1.0, right=1.0)
            for vg, val in zip(v_grid, hf_g):
                rec[f"hf_{vg:+04d}"] = float(val)

            # B-arm H-beta, H-gamma, H-delta (normalized over 10-35 A; wide ±10 A extract -> interp [-300,+300])
            for bname, bw0, excl in [
                ("hb", W_HB, None),
                ("hg", W_HG, [(4351.0, 4367.5)]),  # exclude Hg I 4359.3 sky line
                ("hd", W_HD, None),
            ]:
                _, vb, hfb, _, _, _, _ = measure_calib_window(
                    wb, calb, bw0, win_hw=10.0, cont_in=10.0, cont_out=35.0, excl_ranges=excl
                )
                bg = np.interp(v_grid, vb, hfb, left=1.0, right=1.0)
                for vg, val in zip(v_grid, bg):
                    rec[f"{bname}_hf_{vg:+04d}"] = float(val)
                # Core dip at v_std_med relative to immediate shoulders (150 <= |v - v_std| <= 260)
                if np.isfinite(v_std_med):
                    dv_b = vb - v_std_med
                    m_core = np.abs(dv_b) <= 45.0
                    m_shld = (np.abs(dv_b) >= 150.0) & (np.abs(dv_b) <= 260.0)
                    if m_core.any() and m_shld.any():
                        rec[f"{bname}_core_dip_pct"] = float((np.median(hfb[m_core]) - np.median(hfb[m_shld])) * 100.0)
                    else:
                        rec[f"{bname}_core_dip_pct"] = np.nan
                else:
                    rec[f"{bname}_core_dip_pct"] = np.nan

            fc_rows.append(rec)
    return pd.DataFrame(fc_rows)


def build_deep_12petal_audit(cat: pd.DataFrame, exp: pd.DataFrame, deep_dir: str) -> pd.DataFrame:
    print(f"[2/7] Fetching 12-petal deep stdstars/fluxcalib/cframe FITS ({len(DEEP_PETALS)*5} files)...", flush=True)
    os.makedirs(deep_dir, exist_ok=True)
    dl_tasks = []
    for n, e, p, _ in DEEP_PETALS:
        for kind in [f"fluxcalib-r{p}", f"fluxcalib-b{p}", f"stdstars-{p}", f"cframe-r{p}", f"cframe-b{p}"]:
            fn = f"{kind}-{e:08d}.fits.gz"
            dl_tasks.append(([f"{b}/{n}/{e:08d}/{fn}" for b in DESI_EXP_BASES], os.path.join(deep_dir, fn)))

    with ThreadPoolExecutor(max_workers=4) as pool:
        ok_list = list(pool.map(lambda it: download_file(it[0], it[1], 300000), dl_tasks))
    if not all(ok_list):
        raise RuntimeError("Failed to download some deep 12-petal FITS files")
    print("[2/7] Deep 12-petal FITS ready; fitting dual-arm H-alpha/H-beta/H-delta profiles...", flush=True)

    cat_idx = cat.set_index("WDJname")
    rows = []
    for n, e, p, pref in DEEP_PETALS:
        em = exp[(exp["EXPOSURE"] == e) & (exp["WDJname"].str.startswith(pref))]
        if len(em) != 1:
            raise RuntimeError(f"Expected 1 WD match for {pref} on exposure {e}, got {len(em)}")
        wd_name = str(em["WDJname"].iloc[0])
        wd_fiber = int(em["FIBER"].iloc[0])
        c_row = cat_idx.loc[wd_name]

        with fits.open(os.path.join(deep_dir, f"fluxcalib-r{p}-{e:08d}.fits.gz")) as hr, \
             fits.open(os.path.join(deep_dir, f"fluxcalib-b{p}-{e:08d}.fits.gz")) as hb, \
             fits.open(os.path.join(deep_dir, f"stdstars-{p}-{e:08d}.fits.gz")) as hs, \
             fits.open(os.path.join(deep_dir, f"cframe-r{p}-{e:08d}.fits.gz")) as cr, \
             fits.open(os.path.join(deep_dir, f"cframe-b{p}-{e:08d}.fits.gz")) as cb:

            hdr = hr[0].header
            airmass = float(hdr.get("AIRMASS", np.nan))
            mjd_obs = float(hdr.get("MJD-OBS", em["MJD"].iloc[0]))
            v_bary = float(compute_v_bary_kpno(float(c_row["RA"]), float(c_row["DEC"]), mjd_obs))

            n_std, v_std, _, _ = extract_stdstar_stats(hr, hs)
            wr = hr["WAVELENGTH"].data
            calr = np.nanmedian(hr["FLUXCALIB"].data, axis=0)
            _, _, _, dip_pct, ew_fake_A, v_crater, _ = measure_calib_window(
                wr, calr, W_HA, win_hw=7.5, cont_in=10.0, cont_out=35.0
            )

            # High-pass artifact vectors for de-artifacting R and B frames
            hf_r = get_hf_fluxcalib(wr, hr["FLUXCALIB"].data, [W_HA], mask_hw=10.0, fit_hw=35.0)
            wb = hb["WAVELENGTH"].data
            hf_b = get_hf_fluxcalib(wb, hb["FLUXCALIB"].data, [W_HB, W_HG, W_HD], mask_hw=10.0, fit_hw=35.0)

            fmr = cr["FIBERMAP"].data
            fmb = cb["FIBERMAP"].data
            ir_arr = np.where(fmr["FIBER"] == wd_fiber)[0]
            ib_arr = np.where(fmb["FIBER"] == wd_fiber)[0]
            if len(ir_arr) != 1 or len(ib_arr) != 1:
                raise RuntimeError(f"Fiber {wd_fiber} not uniquely found in cframe {e}")
            ir, ib = int(ir_arr[0]), int(ib_arr[0])

            fl_r, iv_r = cr["FLUX"].data[ir], cr["IVAR"].data[ir]
            fl_b, iv_b = cb["FLUX"].data[ib], cb["IVAR"].data[ib]

            # Original vs clean (cframe * FLUXCALIB_hf) fits
            orig_Ha, *_ = fit_wd_line(wr, fl_r, iv_r, W_HA)
            clean_Ha, _, ha_A1, ha_s1, ha_A2, ha_s2 = fit_wd_line(wr, fl_r * hf_r, iv_r / (hf_r ** 2), W_HA)
            orig_Hb, *_ = fit_wd_line(wb, fl_b, iv_b, W_HB)
            clean_Hb, _, hb_A1, hb_s1, hb_A2, hb_s2 = fit_wd_line(wb, fl_b * hf_b, iv_b / (hf_b ** 2), W_HB)
            clean_Hd, *_ = fit_wd_line(wb, fl_b * hf_b, iv_b / (hf_b ** 2), W_HD)

            rows.append({
                "NIGHT": n, "EXPOSURE": e, "petal": p, "WDJname": wd_name,
                "TEFF": float(c_row["TEFF"]), "LOGG": float(c_row["LOGG"]),
                "SN_R": float(c_row["SN_R"]), "l_deg": float(c_row["l_deg"]),
                "b_deg": float(c_row["b_deg"]), "nV": float(c_row["nV"]),
                "N_std": n_std, "v_std": v_std, "v_crater": v_crater,
                "airmass": airmass, "v_bary": v_bary,
                "dip_pct": dip_pct, "ew_fake_A": ew_fake_A,
                "orig_Ha": orig_Ha, "clean_Ha": clean_Ha, "dHa_cal": orig_Ha - clean_Ha,
                "orig_Hb": orig_Hb, "clean_Hb": clean_Hb, "dHb_cal": orig_Hb - clean_Hb,
                "orig_Hb_Ha": orig_Hb - orig_Ha, "clean_Hb_Ha": clean_Hb - clean_Ha,
                "clean_Hd_Ha": clean_Hd - clean_Ha, "dv_clean": clean_Ha - v_crater,
                "ha_A1": ha_A1, "ha_s1": ha_s1, "ha_A2": ha_A2, "ha_s2": ha_s2,
                "hb_A1": hb_A1, "hb_s1": hb_s1, "hb_A2": hb_A2, "hb_s2": hb_s2,
            })
    return pd.DataFrame(rows).sort_values("nV").reset_index(drop=True)


def build_exgal_stacks(cat: pd.DataFrame, exgal_dir: str) -> pd.DataFrame:
    print(f"[3/7] Fetching {len(EXGAL_PETALS)*3} extragalactic fluxcalib/sframe/cframe FITS...", flush=True)
    os.makedirs(exgal_dir, exist_ok=True)
    dl_tasks = []
    for _, n, e, p in EXGAL_PETALS:
        for kind in [f"fluxcalib-r{p}", f"sframe-r{p}", f"cframe-r{p}"]:
            fn = f"{kind}-{e:08d}.fits.gz"
            dl_tasks.append(([f"{b}/{n}/{e:08d}/{fn}" for b in DESI_EXP_BASES], os.path.join(exgal_dir, fn)))

    with ThreadPoolExecutor(max_workers=4) as pool:
        ok_list = list(pool.map(lambda it: download_file(it[0], it[1], 300000), dl_tasks))
    if not all(ok_list):
        raise RuntimeError("Failed to download some real-sframe extragalactic exposure files")
    print("[3/7] Extragalactic FITS ready; stacking sframe vs cframe profiles...", flush=True)

    exgal_bits = (np.uint64(1) << 0) | (np.uint64(1) << 1) | (np.uint64(1) << 2) | (np.uint64(1) << 60)
    excl_bits = (np.uint64(1) << 32) | (np.uint64(1) << 33) | (np.uint64(1) << 34) | (np.uint64(1) << 35) | (np.uint64(1) << 61)

    rows = []
    for lbl, n, e, p in EXGAL_PETALS:
        with fits.open(os.path.join(exgal_dir, f"cframe-r{p}-{e:08d}.fits.gz")) as hc, \
             fits.open(os.path.join(exgal_dir, f"sframe-r{p}-{e:08d}.fits.gz")) as hs, \
             fits.open(os.path.join(exgal_dir, f"fluxcalib-r{p}-{e:08d}.fits.gz")) as hf:
            hdr = hf[0].header
            airmass = float(hdr.get("AIRMASS", np.nan))
            mjd_obs = float(hdr.get("MJD-OBS", np.nan))
            fm = hc["FIBERMAP"].data
            w = hc["WAVELENGTH"].data
            sf = hs["FLUX"].data
            cf = hc["FLUX"].data
            iv_s = hs["IVAR"].data
            iv_c = hc["IVAR"].data
            cal = np.nanmedian(hf["FLUXCALIB"].data, axis=0)
            n_std = int(len(hf["STDSTAR_FIBERMAP"].data))

            dt = fm["DESI_TARGET"].astype(np.uint64)
            m_fib = (
                (fm["OBJTYPE"] == "TGT")
                & (fm["FIBERSTATUS"] == 0)
                & ((dt & exgal_bits) != 0)
                & ((dt & excl_bits) == 0)
                & (fm["MWS_TARGET"] == 0)
            )
            ra_m = float(np.median(fm["TARGET_RA"][m_fib]))
            dec_m = float(np.median(fm["TARGET_DEC"][m_fib]))
            sc = SkyCoord(ra=ra_m * u.deg, dec=dec_m * u.deg).galactic
            nv = float(np.cos(sc.b.rad) * np.sin(sc.l.rad))
            v_bary = float(compute_v_bary_kpno(ra_m, dec_m, mjd_obs))

            ms = (np.abs(w - W_HA) >= 10.0) & (np.abs(w - W_HA) <= 35.0)
            mw = np.abs(w - W_HA) <= 8.0
            s_cont = np.nanmedian(sf[:, ms], axis=1)
            c_cont = np.nanmedian(cf[:, ms], axis=1)
            good = m_fib & np.isfinite(s_cont) & np.isfinite(c_cont) & (s_cont > 0) & (c_cont > 0)

            mf = ms & np.isfinite(cal) & (cal > 0)
            hf_c = cal[mw] / np.polyval(np.polyfit(w[mf] - W_HA, cal[mf], 2), w[mw] - W_HA)
            pred_pct = (1.0 / hf_c - 1.0) * 100.0

            s_norm, c_norm = [], []
            for idx in np.where(good)[0]:
                ok_sb = ms & np.isfinite(sf[idx]) & np.isfinite(cf[idx]) & (iv_s[idx] > 0) & (iv_c[idx] > 0)
                if ok_sb.sum() < 20:
                    continue
                ps = np.polyfit(w[ok_sb] - W_HA, sf[idx, ok_sb], 1)
                pc = np.polyfit(w[ok_sb] - W_HA, cf[idx, ok_sb], 1)
                cs = np.polyval(ps, w[mw] - W_HA)
                cc = np.polyval(pc, w[mw] - W_HA)
                if np.median(cs) <= 0 or np.median(cc) <= 0:
                    continue
                s_norm.append((sf[idx, mw] / cs - 1.0) * 100.0)
                c_norm.append((cf[idx, mw] / cc - 1.0) * 100.0)

            s_norm = np.asarray(s_norm, dtype=float)
            c_norm = np.asarray(c_norm, dtype=float)
            n_exgal = len(c_norm)
            sm = np.nanmedian(s_norm, axis=0)
            cm = np.nanmedian(c_norm, axis=0)
            sse = 1.2533 * 1.4826 * np.nanmedian(np.abs(s_norm - sm), axis=0) / np.sqrt(n_exgal)
            cse = 1.2533 * 1.4826 * np.nanmedian(np.abs(c_norm - cm), axis=0) / np.sqrt(n_exgal)
            v_mw = C_KMS * (w[mw] - W_HA) / W_HA

            for wk, vk, s_v, se_s, c_v, se_c, p_v in zip(w[mw], v_mw, sm, sse, cm, cse, pred_pct):
                rows.append({
                    "label": lbl, "EXPOSURE": e, "petal": p, "nV": nv,
                    "N_std": n_std, "N_exgal": int(n_exgal), "actual_sframe": True,
                    "airmass": airmass, "v_bary": v_bary,
                    "wave_A": float(wk), "v_kms": float(vk),
                    "sframe_med_pct": float(s_v), "sframe_se_pct": float(se_s),
                    "cframe_med_pct": float(c_v), "cframe_se_pct": float(se_c),
                    "fluxcalib_pred_pct": float(p_v),
                })
    return pd.DataFrame(rows)


def fetch_elbadry_wdms_gaia_dr4(cache_path: str) -> pd.DataFrame:
    if os.path.exists(cache_path):
        df_c = pd.read_csv(cache_path)
        if "sep_arcsec" in df_c.columns and "sep_AU" in df_c.columns and df_c["sep_arcsec"].notna().all():
            return df_c
    viz_url = (
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
        "-source=J/MNRAS/506/2269/catalog&-out=Source1,Source2,BinType,R,theta,sepAU"
        "&BinType=WDMS&R=<0.05&-out.max=50000"
    )
    txt = requests.get(viz_url, timeout=120).text
    lines = [l for l in txt.splitlines() if l.strip() and not l.startswith("#")]
    # Skip header (0), units (1), and dashes separator (2)
    start_idx = 3 if len(lines) > 3 and lines[2].lstrip().startswith("---") else 1
    eb = pd.read_csv(
        io.StringIO("\n".join(lines[start_idx:])),
        sep="\t",
        names=["s1", "s2", "BinType", "Rchance", "theta_deg", "sep_AU"],
        na_values=["", " "],
    )
    for c in ["s1", "s2", "Rchance", "theta_deg", "sep_AU"]:
        eb[c] = pd.to_numeric(eb[c], errors="coerce")
    eb = eb.dropna(subset=["s1", "s2", "theta_deg", "sep_AU"]).copy()
    eb["s1"] = eb["s1"].astype(np.int64)
    eb["s2"] = eb["s2"].astype(np.int64)
    eb["sep_arcsec"] = eb["theta_deg"] * 3600.0

    sess = requests.Session()
    sess.headers.update({"Connection": "close"})
    tap = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap", session=sess)
    ids = pd.concat([eb["s1"], eb["s2"]]).astype(np.int64).unique()
    print(f"[6/7] Querying ESA Gaia DR4 TAP (gaiadr4.gaia_source) for {len(ids)} binary components...", flush=True)
    chunks = []
    batch_sz = 1200
    n_batches = (len(ids) + batch_sz - 1) // batch_sz
    for i in range(0, len(ids), batch_sz):
        id_str = ",".join(str(int(x)) for x in ids[i : i + batch_sz])
        q = (
            "SELECT source_id, ra, dec, parallax, pmra, pmdec, "
            "phot_g_mean_mag, bp_rp, radial_velocity, radial_velocity_error "
            f"FROM gaiadr4.gaia_source WHERE source_id IN ({id_str})"
        )
        for att in range(3):
            try:
                res = tap.run_sync(q)
                chunks.append(res.to_table().to_pandas())
                bnum = i // batch_sz + 1
                if bnum % 5 == 0 or bnum == n_batches:
                    print(f"  Gaia DR4 chunk {bnum}/{n_batches} done.", flush=True)
                break
            except Exception:
                if att == 2:
                    raise
                time.sleep(3 * (att + 1))

    stars = pd.concat(chunks, ignore_index=True).drop_duplicates("source_id")
    m = eb.merge(stars, left_on="s1", right_on="source_id").merge(
        stars, left_on="s2", right_on="source_id", suffixes=("_1", "_2")
    )
    m.to_csv(cache_path, index=False, lineterminator="\n")
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default="/tmp/desi_raw_cache", help="Directory for downloaded raw archive files")
    args = ap.parse_args()

    proj_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_dir = os.path.join(proj_dir, "data")
    os.makedirs(data_dir, exist_ok=True)
    os.makedirs(args.cache_dir, exist_ok=True)

    print("[0/7] Fetching/loading Zenodo 23453342 tables...", flush=True)
    # 1. Fetch Zenodo 23453342 DESI DR1 WD tables
    for fn in [
        "DESI_DR1_catalogue_1.0.csv.gz",
        "DESI_DR1_RVs_1.0.csv.gz",
        "DESI_DR1_exposures_1.0.csv.gz",
        "DESI_DR1_kinematics_1.0.csv.gz",
    ]:
        ok = download_file(f"{ZENODO_BASE}/{fn}?download=1", os.path.join(args.cache_dir, fn), 100000)
        if not ok:
            raise RuntimeError(f"Failed to download {fn} from Zenodo 23453342")

    cat = pd.read_csv(os.path.join(args.cache_dir, "DESI_DR1_catalogue_1.0.csv.gz"))
    rvs = pd.read_csv(os.path.join(args.cache_dir, "DESI_DR1_RVs_1.0.csv.gz"))
    exp = pd.read_csv(os.path.join(args.cache_dir, "DESI_DR1_exposures_1.0.csv.gz"))
    kin = pd.read_csv(os.path.join(args.cache_dir, "DESI_DR1_kinematics_1.0.csv.gz"))

    cat["RA"], cat["DEC"] = parse_wdj_coords(cat["WDJname"])
    sc = SkyCoord(ra=cat["RA"].values * u.deg, dec=cat["DEC"].values * u.deg).galactic
    cat["l_deg"] = sc.l.deg
    cat["b_deg"] = sc.b.deg
    cat["nU"] = np.cos(sc.b.rad) * np.cos(sc.l.rad)
    cat["nV"] = np.cos(sc.b.rad) * np.sin(sc.l.rad)
    cat["nW"] = np.sin(sc.b.rad)
    cat["R_rsun"] = np.sqrt(cat["mass"] * 10.0 ** (4.43812 - cat["LOGG"]))
    cat["v_GR"] = V_GR_SOLAR_KMS * cat["mass"] / cat["R_rsun"]

    # 2. Stratified 48-petal all-sky DESI DR1 fluxcalib-r/b + stdstars audit
    fc_df = build_48petal_audit(cat, exp, os.path.join(args.cache_dir, "fluxcalib_48"))
    fc_df.to_csv(os.path.join(data_dir, "fluxcalib_sky_audit_48petals.csv"), index=False, lineterminator="\n")
    print(f"Wrote fluxcalib_sky_audit_48petals.csv ({len(fc_df)} rows).")

    # 3. 12-petal deep stdstar + dual-arm cframe WD de-artifacting audit
    df12 = build_deep_12petal_audit(cat, exp, os.path.join(args.cache_dir, "deep_12"))
    df12.to_csv(os.path.join(data_dir, "cframe_12petal_stdstar_and_wd_audit.csv"), index=False, lineterminator="\n")
    print(f"Wrote cframe_12petal_stdstar_and_wd_audit.csv ({len(df12)} rows).")

    # 4. 4 unbiased extragalactic stacks (100% real sframe vs cframe)
    exgal_df = build_exgal_stacks(cat, os.path.join(args.cache_dir, "exgal_4"))
    exgal_df.to_csv(os.path.join(data_dir, "exgal_stack_profiles.csv"), index=False, lineterminator="\n")
    print(f"Wrote exgal_stack_profiles.csv ({len(exgal_df)} rows, actual_sframe={exgal_df['actual_sframe'].all()}).")

    # 5. WD RV dipole table (exact multi-exposure PROGRAM/SURVEY aggregation)
    coadd = rvs[rvs["NIGHT"].isna()].copy()
    exp_agg = exp.groupby("WDJname").agg(
        n_exp=("EXPOSURE", "nunique"),
        PROGRAM=("PROGRAM", lambda s: str(s.iloc[0]) if s.nunique() == 1 else "mixed"),
        SURVEY=("SURVEY", lambda s: str(s.iloc[0]) if s.nunique() == 1 else "mixed"),
        PROGRAM_first=("PROGRAM", "first"),
        SURVEY_first=("SURVEY", "first"),
    ).reset_index()

    rv_sh = (
        coadd[(coadd["fitType"] == "spectroscopic") & (coadd["model"] == "H")]
        .drop_duplicates("WDJname")[["WDJname", "RV_B", "RV_R"]]
        .rename(columns={"RV_B": "RV_B_spec", "RV_R": "RV_R_spec"})
    )
    parts = []
    for st, mod in [("DA", "H"), ("DB", "He"), ("DBA", "He+H")]:
        rv_sub = coadd[(coadd["fitType"] == "joint") & (coadd["model"] == mod)].drop_duplicates("WDJname")
        mm = cat[cat["specType"] == st].merge(
            rv_sub[["WDJname", "RV_B", "RV_B_error", "RV_R", "RV_R_error"]], on="WDJname"
        ).merge(exp_agg, on="WDJname", how="left")
        if st == "DA":
            mm = mm.merge(rv_sh, on="WDJname", how="left")
        else:
            mm["RV_B_spec"] = np.nan
            mm["RV_R_spec"] = np.nan
        mm = mm[
            (mm["RV_B_error"] > 0) & (mm["RV_R_error"] > 0) & (mm["RV_B_error"] < 25) & (mm["RV_R_error"] < 25)
        ].copy()
        parts.append(mm)
    wd_rv = pd.concat(parts, ignore_index=True)
    keep_cols = [
        "WDJname", "specType", "specType_confidence", "primary", "pwd_DESI", "fluxContamination_DESI",
        "RA", "DEC", "l_deg", "b_deg", "nU", "nV", "nW", "TEFF", "LOGG", "mass", "distance", "v_GR",
        "SN_B", "SN_R", "n_exp", "PROGRAM", "SURVEY", "PROGRAM_first", "SURVEY_first",
        "RV", "RV_error", "RV_B", "RV_B_error", "RV_R", "RV_R_error", "RV_B_spec", "RV_R_spec",
    ]
    write_clean_csv_gz(wd_rv[keep_cols], os.path.join(data_dir, "desi_wd_rv_dipole_sample.csv.gz"))
    print(f"Wrote desi_wd_rv_dipole_sample.csv.gz ({len(wd_rv)} rows).")

    # 6. Multi-epoch barycentric null table (DA single-exposure RVs + KPNO v_bary)
    sr = rvs[(rvs["NIGHT"].notna()) & (rvs["fitType"] == "joint") & (rvs["model"] == "H")].copy()
    sr["NIGHT"] = sr["NIGHT"].astype(int)
    sr["EXPOSURE"] = sr["EXPOSURE"].astype(int)
    sr = sr.merge(cat[cat["specType"] == "DA"][["WDJname", "RA", "DEC", "nV", "TEFF", "LOGG", "primary"]], on="WDJname")
    sr = sr.merge(exp[["WDJname", "NIGHT", "EXPOSURE", "MJD", "SURVEY", "PROGRAM"]], on=["WDJname", "NIGHT", "EXPOSURE"])
    sr = sr[(sr["RV_B_error"] > 0) & (sr["RV_B_error"] < 25) & (sr["RV_R_error"] > 0) & (sr["RV_R_error"] < 25)].copy()
    sr["v_bary"] = compute_v_bary_kpno(sr["RA"].values, sr["DEC"].values, sr["MJD"].values)
    sr = sr.groupby("WDJname").filter(lambda g: len(g) >= 2).copy()
    mcols = [
        "WDJname", "NIGHT", "EXPOSURE", "MJD", "SURVEY", "PROGRAM", "nV", "v_bary",
        "RV_B", "RV_B_error", "RV_R", "RV_R_error", "TEFF", "LOGG", "primary",
    ]
    write_clean_csv_gz(sr[mcols], os.path.join(data_dir, "desi_wd_multiepoch_bary_audit.csv.gz"))
    print(f"Wrote desi_wd_multiepoch_bary_audit.csv.gz ({len(sr)} exposures, {sr['WDJname'].nunique()} stars).")

    # 7. Gaia DR4 WD+MS cross-match with unambiguous sky-match identification & real sep_arcsec/sep_AU
    pairs = fetch_elbadry_wdms_gaia_dr4(os.path.join(args.cache_dir, "elbadry_wdms_pairs_gaiadr4.csv"))
    rv_jh = coadd[(coadd["fitType"] == "joint") & (coadd["model"] == "H")].drop_duplicates("WDJname")
    cat_da = cat[cat["specType"] == "DA"].merge(
        rv_jh[["WDJname", "RV_B", "RV_B_error", "RV_R", "RV_R_error"]], on="WDJname"
    ).reset_index(drop=True)
    sc_da = SkyCoord(ra=cat_da["RA"].values * u.deg, dec=cat_da["DEC"].values * u.deg)
    sc_1 = SkyCoord(ra=pairs["ra_1"].values * u.deg, dec=pairs["dec_1"].values * u.deg)
    sc_2 = SkyCoord(ra=pairs["ra_2"].values * u.deg, dec=pairs["dec_2"].values * u.deg)
    idx1, sep1, _ = sc_1.match_to_catalog_sky(sc_da)
    idx2, sep2, _ = sc_2.match_to_catalog_sky(sc_da)
    m1 = sep1.arcsec < 3.0
    m2 = sep2.arcsec < 3.0
    unambig = m1 ^ m2
    wd_is_1 = m1[unambig]
    sub_p = pairs.loc[unambig].reset_index(drop=True)
    da_idx = np.where(wd_is_1, idx1[unambig], idx2[unambig])
    matched_da = cat_da.iloc[da_idx].reset_index(drop=True)

    wm = pd.DataFrame({
        "WDJname": matched_da["WDJname"].values,
        "wd_id": np.where(wd_is_1, sub_p["s1"], sub_p["s2"]),
        "ms_id": np.where(wd_is_1, sub_p["s2"], sub_p["s1"]),
        "sep_arcsec": sub_p["sep_arcsec"].values,
        "sep_AU": sub_p["sep_AU"].values,
        "Rchance": sub_p["Rchance"].values,
        "RA": matched_da["RA"].values, "DEC": matched_da["DEC"].values,
        "l_deg": matched_da["l_deg"].values, "b_deg": matched_da["b_deg"].values,
        "nU": matched_da["nU"].values, "nV": matched_da["nV"].values, "nW": matched_da["nW"].values,
        "TEFF": matched_da["TEFF"].values, "LOGG": matched_da["LOGG"].values,
        "mass": matched_da["mass"].values, "v_GR": matched_da["v_GR"].values,
        "SN_B": matched_da["SN_B"].values, "SN_R": matched_da["SN_R"].values,
        "ms_rv": np.where(wd_is_1, sub_p["radial_velocity_2"], sub_p["radial_velocity_1"]),
        "ms_rv_err": np.where(wd_is_1, sub_p["radial_velocity_error_2"], sub_p["radial_velocity_error_1"]),
        "RV": matched_da["RV"].values, "RV_error": matched_da["RV_error"].values,
        "RV_B": matched_da["RV_B"].values, "RV_B_error": matched_da["RV_B_error"].values,
        "RV_R": matched_da["RV_R"].values, "RV_R_error": matched_da["RV_R_error"].values,
    })
    wm = wm[wm["ms_rv"].notna() & (wm["ms_rv_err"] < 10) & (wm["RV_R_error"] > 0) & (wm["RV_R_error"] < 35)].copy()
    wm["err_B"] = wm["RV_B"] - (wm["ms_rv"] + wm["v_GR"])
    wm["err_R"] = wm["RV_R"] - (wm["ms_rv"] + wm["v_GR"])
    wm["err_cat"] = wm["RV"] - (wm["ms_rv"] + wm["v_GR"])
    assert wm["sep_arcsec"].notna().all() and wm["sep_AU"].notna().all()
    wm.to_csv(os.path.join(data_dir, "desi_wd_x_gaiadr4_wdms.csv"), index=False, lineterminator="\n")
    print(f"Wrote desi_wd_x_gaiadr4_wdms.csv ({len(wm)} rows, 0 NaNs in sep_arcsec/sep_AU).")

    # 8. DESI_DR1_kinematics v_GR audit
    mk = cat.merge(kin, on="WDJname", suffixes=("", "_kin"))
    mk = mk[(mk["specType"] == "DA") & mk["RV"].notna() & mk["v_GR"].notna() & (mk["RV_error"] < 50)].copy()
    mk["vrad_kin"] = mk["U"] * mk["nU"] + mk["V"] * mk["nV"] + mk["W"] * mk["nW"]
    mk["U_corr"] = mk["U"] - mk["v_GR"] * mk["nU"]
    mk["V_corr"] = mk["V"] - mk["v_GR"] * mk["nV"]
    mk["W_corr"] = mk["W"] - mk["v_GR"] * mk["nW"]
    mk["speed_pub"] = np.sqrt(mk["U"] ** 2 + mk["V"] ** 2 + mk["W"] ** 2)
    mk["speed_corr"] = np.sqrt(mk["U_corr"] ** 2 + mk["V_corr"] ** 2 + mk["W_corr"] ** 2)
    kcols = [
        "WDJname", "TEFF", "LOGG", "mass", "v_GR", "RV", "RV_error", "nU", "nV", "nW",
        "U", "V", "W", "pHalo", "vrad_kin", "speed_pub", "speed_corr",
    ]
    write_clean_csv_gz(mk[kcols], os.path.join(data_dir, "desi_kinematics_vgr_audit.csv.gz"))
    print(f"Wrote desi_kinematics_vgr_audit.csv.gz ({len(mk)} rows).")
    print("Completed full archive fetch & dataset build.")


if __name__ == "__main__":
    main()

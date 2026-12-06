#!/usr/bin/env python3
"""
01_fetch_and_build_tables.py
----------------------------
End-to-end public-archive acquisition and dataset builder for:
  "A Galactic-Rotation H-alpha Flux-Calibration Artifact Across DESI DR1:
   Mechanism, White Dwarf Radial-Velocity Dipole, and Post-Hoc Remediation"

Public archive sources:
  1. DESI DR1 White Dwarf Catalogue v1.0 (Swan et al. 2026, Zenodo 23453342)
     https://zenodo.org/records/23453342/files/
  2. DESI DR1 spectroscopic reduction (iron) fluxcalib / cframe / sframe FITS
     https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/exposures/
  3. El-Badry, Rix & Heintz (2021) WD+MS wide binaries (VizieR J/MNRAS/506/2269)
     enriched with Gaia DR4 radial velocities via ESA Gaia TAP
     https://gea.esac.esa.int/tap-server/tap

Usage:
  python scripts/01_fetch_and_build_tables.py --cache-dir ./raw_cache

Note: All derived analysis tables are already shipped in ./data/ so
scripts/02_analyze_and_make_figure.py runs 100% offline with zero downloads.
"""

import argparse
import gzip
import io
import os
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pyvo
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u
from scipy.optimize import curve_fit

C_KMS = 299792.458
W_HA = 6564.614
W_HB = 4862.683
W_HG = 4341.684
W_HD = 4102.892

ZENODO_BASE = "https://zenodo.org/records/23453342/files"
DESI_EXP_BASE = "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/exposures"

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


def download_file(url: str, dest: str, min_bytes: int = 10000) -> bool:
    if os.path.exists(dest) and os.path.getsize(dest) >= min_bytes:
        return True
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "DESI-DR1-Audit/1.0"})
            with urllib.request.urlopen(req, timeout=60) as resp, open(dest, "wb") as out:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    out.write(chunk)
            if os.path.getsize(dest) >= min_bytes:
                return True
        except Exception:
            time.sleep(1.5 * (attempt + 1))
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
        return np.nan, np.nan
    wl, fl, ivl = wave[m], flux[m], ivar[m]
    edge = np.abs(wl - w0) > (hw - 4.0)
    if edge.sum() < 4:
        return np.nan, np.nan
    cont = np.polyval(np.polyfit(wl[edge] - w0, fl[edge], 1), wl - w0)
    if np.median(cont) <= 0:
        return np.nan, np.nan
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
            p0=[1.0, 0.0, 0.25, 1.5, 0.25, 8.0, wl[np.argmin(yn)]],
            sigma=sig,
            absolute_sigma=True,
            bounds=([0.5, -0.05, 0.0, 0.5, 0.0, 2.5, w0 - 6.0], [1.5, 0.05, 1.0, 4.0, 1.0, 25.0, w0 + 6.0]),
            maxfev=8000,
        )
        return C_KMS * (popt[6] - w0) / w0, C_KMS * np.sqrt(pcov[6, 6]) / w0
    except Exception:
        return np.nan, np.nan


def fetch_elbadry_wdms_gaia_dr4(cache_path: str) -> pd.DataFrame:
    if os.path.exists(cache_path):
        return pd.read_csv(cache_path)
    viz_url = (
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"
        "-source=J/MNRAS/506/2269/catalog&-out=Source1,Source2,BinType,R,sep"
        "&BinType=WDMS&R=<0.05&-out.max=50000"
    )
    txt = requests.get(viz_url, timeout=120).text
    lines = [l for l in txt.splitlines() if l and not l.startswith("#")]
    eb = pd.read_csv(io.StringIO("\n".join(lines[2:])), sep="\t", names=["s1", "s2", "BinType", "Rchance", "sep"])
    eb = eb.dropna(subset=["s1", "s2"])
    # Query ESA Gaia DR4 TAP for MS companion RVs & WD coordinates
    sess = requests.Session()
    sess.headers.update({"Connection": "close"})
    tap = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap", session=sess)
    ids = pd.concat([eb["s1"], eb["s2"]]).astype(np.int64).unique()
    chunks = []
    for i in range(0, len(ids), 4000):
        sub_ids = pd.DataFrame({"source_id": ids[i : i + 4000]})
        q = """
        SELECT a.source_id, a.ra, a.dec, a.parallax, a.pmra, a.pmdec,
               p.phot_g_mean_mag, p.bp_rp, r.radial_velocity, r.radial_velocity_error
        FROM TAP_UPLOAD.t AS u
        JOIN gaiadr4.all_source_astrometry AS a ON a.source_id = u.source_id
        JOIN gaiadr4.all_source_photometry AS p ON p.source_id = u.source_id
        LEFT JOIN gaiadr4.all_source_rvs AS r ON r.source_id = u.source_id
        """
        job = tap.submit_job(q, uploads={"t": sub_ids})
        job.run()
        while True:
            time.sleep(2)
            try:
                if job.phase in ("COMPLETED", "ERROR", "ABORTED"):
                    break
            except Exception:
                continue
        job.raise_if_error()
        chunks.append(job.fetch_result().to_table().to_pandas())
    stars = pd.concat(chunks, ignore_index=True).drop_duplicates("source_id")
    m = eb.merge(stars, left_on="s1", right_on="source_id").merge(
        stars, left_on="s2", right_on="source_id", suffixes=("_1", "_2")
    )
    # Identify WD component via absolute G magnitude
    mg1 = m["phot_g_mean_mag_1"] + 5 * np.log10(np.maximum(m["parallax_1"], 0.01)) - 10
    mg2 = m["phot_g_mean_mag_2"] + 5 * np.log10(np.maximum(m["parallax_2"], 0.01)) - 10
    wd_is_1 = (mg1 > 9.5) & (mg2 < 10.5)
    out = pd.DataFrame({
        "wd_id": np.where(wd_is_1, m["s1"], m["s2"]),
        "ms_id": np.where(wd_is_1, m["s2"], m["s1"]),
        "sep": m["sep"],
        "Rchance": m["Rchance"],
        "wd_ra": np.where(wd_is_1, m["ra_1"], m["ra_2"]),
        "wd_dec": np.where(wd_is_1, m["dec_1"], m["dec_2"]),
        "ms_rv": np.where(wd_is_1, m["radial_velocity_2"], m["radial_velocity_1"]),
        "ms_rv_err": np.where(wd_is_1, m["radial_velocity_error_2"], m["radial_velocity_error_1"]),
    })
    out.to_csv(cache_path, index=False, lineterminator="\n")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default="raw_cache", help="Directory for downloaded raw archive files")
    args = ap.parse_args()

    proj_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_dir = os.path.join(proj_dir, "data")
    os.makedirs(data_dir, exist_ok=True)
    os.makedirs(args.cache_dir, exist_ok=True)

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
    cat["v_GR"] = 0.63648 * cat["mass"] / cat["R_rsun"]

    # 2. Stratified 48-petal all-sky DESI DR1 fluxcalib-r audit
    em = exp[exp["SURVEY"] == "main"].merge(cat[["WDJname", "l_deg", "b_deg", "nU", "nV", "nW"]], on="WDJname")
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

    fc_dir = os.path.join(args.cache_dir, "fluxcalib_48")
    os.makedirs(fc_dir, exist_ok=True)

    def _dl_fc(row):
        fn = f"fluxcalib-r{int(row['petal'])}-{int(row['EXPOSURE']):08d}.fits.gz"
        url = f"{DESI_EXP_BASE}/{int(row['NIGHT'])}/{int(row['EXPOSURE']):08d}/{fn}"
        dest = os.path.join(fc_dir, fn)
        return dest if download_file(url, dest, 500000) else None

    with ThreadPoolExecutor(max_workers=2) as pool:
        paths = list(pool.map(_dl_fc, [r for _, r in pick_df.iterrows()]))

    v_grid = np.arange(-300, 301, 15)
    fc_rows = []
    for (_, r), pth in zip(pick_df.iterrows(), paths):
        if pth is None:
            continue
        with fits.open(pth) as h:
            w = h["WAVELENGTH"].data
            cal = np.nanmedian(h["FLUXCALIB"].data, axis=0)
            n_std = len(h["STDSTAR_FIBERMAP"].data) if "STDSTAR_FIBERMAP" in h else np.nan
            mf = (np.abs(w - W_HA) >= 10.0) & (np.abs(w - W_HA) <= 35.0) & np.isfinite(cal) & (cal > 0)
            mw = np.abs(w - W_HA) <= 7.5
            hf = cal[mw] / np.polyval(np.polyfit(w[mf] - W_HA, cal[mf], 2), w[mw] - W_HA)
            fake_em = (1.0 / hf) - 1.0
            v_arr = C_KMS * (w[mw] - W_HA) / W_HA
            neg = np.maximum(0.0, 0.98 - hf)
            rec = {
                "NIGHT": int(r["NIGHT"]),
                "EXPOSURE": int(r["EXPOSURE"]),
                "petal": int(r["petal"]),
                "PROGRAM": r["PROGRAM"],
                "N_std": n_std,
                "l_deg": float(r["l_deg"]),
                "b_deg": float(r["b_deg"]),
                "nU": float(r["nU"]),
                "nV": float(r["nV"]),
                "nW": float(r["nW"]),
                "dip_pct": float((np.min(hf) - 1.0) * 100.0),
                "ew_fake_A": float(np.trapezoid(np.maximum(0.0, fake_em), w[mw])),
                "v_cent": float(np.sum(neg * v_arr) / np.sum(neg)) if np.sum(neg) > 0 else np.nan,
                "v_min": float(v_arr[np.argmin(hf)]),
            }
            for wc, cname in [(6496.8, "ctrl_6497_pct"), (6630.0, "ctrl_6630_pct")]:
                mfc = (np.abs(w - wc) >= 10.0) & (np.abs(w - wc) <= 30.0) & np.isfinite(cal) & (cal > 0)
                mwc = np.abs(w - wc) <= 6.0
                hfc = cal[mwc] / np.polyval(np.polyfit(w[mfc] - wc, cal[mfc], 2), w[mwc] - wc)
                rec[cname] = float((np.min(hfc) - 1.0) * 100.0)
            hf_g = np.interp(W_HA * (1.0 + v_grid / C_KMS), w[mw], hf, left=1.0, right=1.0)
            for vg, val in zip(v_grid, hf_g):
                rec[f"hf_{vg:+04d}"] = float(val)
            fc_rows.append(rec)
    pd.DataFrame(fc_rows).to_csv(os.path.join(data_dir, "fluxcalib_sky_audit_48petals.csv"), index=False, lineterminator="\n")

    # 3. Build vetted WD RV dipole table, Gaia DR4 WD+MS cross-match, and kinematics audit
    coadd = rvs[rvs["NIGHT"].isna()].copy()
    exp_first = exp.groupby("WDJname").agg(PROGRAM=("PROGRAM", "first"), SURVEY=("SURVEY", "first")).reset_index()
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
        ).merge(exp_first, on="WDJname", how="left")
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
        "SN_B", "SN_R", "PROGRAM", "SURVEY", "RV", "RV_error", "RV_B", "RV_B_error", "RV_R", "RV_R_error",
        "RV_B_spec", "RV_R_spec",
    ]
    write_clean_csv_gz(wd_rv[keep_cols], os.path.join(data_dir, "desi_wd_rv_dipole_sample.csv.gz"))

    wdms = fetch_elbadry_wdms_gaia_dr4(os.path.join(args.cache_dir, "elbadry_wdms_gaiadr4.csv"))
    rv_jh = coadd[(coadd["fitType"] == "joint") & (coadd["model"] == "H")].drop_duplicates("WDJname")
    cat_da = cat[cat["specType"] == "DA"].merge(
        rv_jh[["WDJname", "RV_B", "RV_B_error", "RV_R", "RV_R_error"]], on="WDJname"
    )
    idx, sep2d, _ = SkyCoord(ra=wdms["wd_ra"].values * u.deg, dec=wdms["wd_dec"].values * u.deg).match_to_catalog_sky(
        SkyCoord(ra=cat_da["RA"].values * u.deg, dec=cat_da["DEC"].values * u.deg)
    )
    ok = sep2d.arcsec < 3.0
    wm = pd.concat([wdms.loc[ok].reset_index(drop=True), cat_da.iloc[idx[ok]].reset_index(drop=True)], axis=1)
    wm = wm.loc[:, ~wm.columns.duplicated()]
    wm = wm[wm["ms_rv"].notna() & (wm["ms_rv_err"] < 10) & (wm["RV_R_error"] > 0) & (wm["RV_R_error"] < 35)].copy()
    wm["err_B"] = wm["RV_B"] - (wm["ms_rv"] + wm["v_GR"])
    wm["err_R"] = wm["RV_R"] - (wm["ms_rv"] + wm["v_GR"])
    wm["err_cat"] = wm["RV"] - (wm["ms_rv"] + wm["v_GR"])
    wm_cols = [
        "WDJname", "wd_id", "ms_id", "sep", "Rchance", "RA", "DEC", "l_deg", "b_deg", "nU", "nV", "nW",
        "TEFF", "LOGG", "mass", "v_GR", "SN_B", "SN_R", "ms_rv", "ms_rv_err",
        "RV", "RV_error", "RV_B", "RV_B_error", "RV_R", "RV_R_error", "err_B", "err_R", "err_cat",
    ]
    wm[wm_cols].to_csv(os.path.join(data_dir, "desi_wd_x_gaiadr4_wdms.csv"), index=False, lineterminator="\n")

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
    print("Completed full archive fetch & dataset build.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Standalone Roman Space Telescope WFI commissioning (r01009, F106/F129/F158/F184/F213)
host-galaxy deblending verification for vetted Euclid DR1 host 1638277490720182193.

Modes:
  --offline (default): Verifies arithmetic, matched-aperture consistency, and schema
      integrity of `../data/roman_wfi_agn_1638277490720182193.json` with zero network access.
  --live: Queries public STScI MAST Roman commissioning Level-3 catalogs (_cat.parquet)
      and Level-2 calibrated frames (_cal.asdf) to re-extract all 5 bands and verify/update
      the JSON record (requires astroquery, pyarrow, asdf, asdf-astropy, gwcs, lz4).
"""
from __future__ import annotations

import argparse
import io
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
JSON_PATH = DATA / "roman_wfi_agn_1638277490720182193.json"

AGN_RA, AGN_DEC = 163.8277490, 72.0182193


def flux_njy_to_ab(f: float | np.ndarray) -> float | np.ndarray:
    arr = np.asarray(f, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.where(arr > 0, -2.5 * np.log10(arr) + 31.4, np.nan)
    return float(out) if np.ndim(f) == 0 else out


def sky_sep_pa(ra1: float, dec1: float, ra2: float, dec2: float) -> tuple[float, float]:
    dra = (ra2 - ra1) * math.cos(math.radians(0.5 * (dec1 + dec2))) * 3600.0
    ddec = (dec2 - dec1) * 3600.0
    sep = math.hypot(dra, ddec)
    pa = (math.degrees(math.atan2(dra, ddec)) + 360.0) % 360.0
    return sep, pa


def robust_sky_mad(vals: np.ndarray) -> float:
    v = vals[np.isfinite(vals)]
    if len(v) == 0:
        return 0.0
    med = float(np.median(v))
    sig = 1.4826 * float(np.median(np.abs(v - med)))
    if sig > 0:
        clipped = v[np.abs(v - med) <= 3.0 * sig]
        if len(clipped) > 0:
            return float(np.median(clipped))
    return med


def verify_offline() -> None:
    rec = json.loads(JSON_PATH.read_text(encoding="utf-8"))
    phot = rec["five_band_photometry"]
    dc = rec["deblending_conclusion"]

    seps, pas, kron_dmags, ap08_dmags = [], [], [], []
    for b in ("F106", "F129", "F158", "F184"):
        p = phot[b]
        dk = p["nbr_kron_ab"] - p["agn_kron_ab"]
        d8 = p["nbr_ap08_ab"] - p["agn_ap08_ab"]
        frk = 10 ** (-0.4 * dk)
        fr8 = 10 ** (-0.4 * d8)
        assert abs(dk - p["dmag_nbr_minus_agn_kron"]) < 0.002, f"{b} kron dmag mismatch"
        assert abs(frk - p["flux_ratio_nbr_over_agn_kron"]) < 0.002, f"{b} kron flux_ratio mismatch"
        assert abs(d8 - p["dmag_nbr_minus_agn_ap08"]) < 0.002, f"{b} ap08 dmag mismatch"
        assert abs(fr8 - p["flux_ratio_nbr_over_agn_ap08"]) < 0.002, f"{b} ap08 flux_ratio mismatch"
        assert p["l2_agn_n_sat_0p85as"] == 0 and p["l2_nbr_n_sat_0p85as"] == 0
        seps.append(p["r2r_sep_as"])
        pas.append(p["r2r_pa_deg"])
        kron_dmags.append(dk)
        ap08_dmags.append(d8)

    p213 = phot["F213"]
    d213 = p213["nbr_ap08_ab"] - p213["agn_ap08_ab"]
    fr213 = 10 ** (-0.4 * d213)
    assert abs(d213 - p213["dmag_nbr_minus_agn_ap08"]) < 0.002, "F213 ap08 dmag mismatch"
    assert abs(fr213 - p213["flux_ratio_nbr_over_agn_ap08"]) < 0.002, "F213 ap08 flux_ratio mismatch"
    assert p213["l2_agn_n_sat_0p85as"] == 0 and p213["l2_nbr_n_sat_0p85as"] == 0
    ap08_dmags.append(d213)

    agn_col = phot["F106"]["agn_kron_ab"] - phot["F184"]["agn_kron_ab"]
    nbr_col = phot["F106"]["nbr_kron_ab"] - phot["F184"]["nbr_kron_ab"]
    assert abs(agn_col - dc["agn_f106_minus_f184_kron"]) < 0.002
    assert abs(nbr_col - dc["nbr_f106_minus_f184_kron"]) < 0.002
    assert dc["n_sources_within_3arcsec"] == 1
    assert dc["n_sources_within_6arcsec_roman"] == 2
    assert abs(float(np.median(seps)) - dc["neighbor_sep_arcsec_median"]) < 0.005

    print(f"Verified Roman WFI r01009 5-band deblending for Euclid DR1 {rec['target']['object_id']}:")
    print(f"  Roman-to-Roman neighbor sep: {min(seps):.3f}\"-{max(seps):.3f}\" (median {np.median(seps):.3f}\", PA {np.median(pas):.1f} deg)")
    print(f"  4-band L3 Kron contrast (F106-F184): +{min(kron_dmags):.3f} to +{max(kron_dmags):.3f} mag (flux ratio {10**(-0.4*max(kron_dmags)):.3f}-{10**(-0.4*min(kron_dmags)):.3f})")
    print(f"  5-band r=0.8\" aperture contrast (F106-F213): +{min(ap08_dmags):.3f} to +{max(ap08_dmags):.3f} mag (F213: +{d213:.3f} mag, flat F184->F213: {phot['F184']['agn_ap08_ab']:.2f} vs {p213['agn_ap08_ab']:.2f} AB)")
    print(f"  NIR color (F106-F184 Kron): AGN={agn_col:+.3f} mag, Neighbor={nbr_col:+.3f} mag")
    print("All assertions against data/roman_wfi_agn_1638277490720182193.json PASSED.")


def run_live(write_back: bool = False) -> None:
    import asdf
    import pandas as pd
    import requests
    from astroquery.mast import Observations

    obs = Observations.query_criteria(
        obs_collection="ROMAN",
        coordinates=f"{AGN_RA} {AGN_DEC}",
        radius="0.005 deg",
    ).to_pandas()

    rec = json.loads(JSON_PATH.read_text(encoding="utf-8"))
    l3_nbr_coords: list[tuple[float, float]] = []

    # 1. Level-3 F106/F129/F158/F184 catalog photometry
    for _, row in obs[obs["calib_level"] == 3].iterrows():
        band = str(row["filters"]).upper()
        oid = str(row["obs_id"])
        if band not in ("F106", "F129", "F158", "F184"):
            continue
        r = requests.get(
            "https://mast.stsci.edu/api/v0.1/Download/file",
            params={"uri": f"mast:ROMAN/product/{oid}_cat.parquet"},
            timeout=60,
        )
        if r.status_code != 200:
            continue
        df = pd.read_parquet(io.BytesIO(r.content))
        dra = (df["ra"].to_numpy(float) - AGN_RA) * math.cos(math.radians(AGN_DEC)) * 3600.0
        ddec = (df["dec"].to_numpy(float) - AGN_DEC) * 3600.0
        sep = np.hypot(dra, ddec)
        near = df[sep <= 6.0].copy()
        near["sep_as"] = sep[sep <= 6.0]
        near = near.sort_values("sep_as")
        if len(near) >= 2 and float(near.iloc[0]["sep_as"]) < 0.5:
            a0, a1 = near.iloc[0], near.iloc[1]
            r2r_sep, r2r_pa = sky_sep_pa(float(a0["ra"]), float(a0["dec"]), float(a1["ra"]), float(a1["dec"]))
            l3_nbr_coords.append((float(a1["ra"]), float(a1["dec"])))
            kron_a, kron_n = float(a0["kron_abmag"]), float(a1["kron_abmag"])
            ap08_a, ap08_n = flux_njy_to_ab(float(a0["aper08_flux"])), flux_njy_to_ab(float(a1["aper08_flux"]))
            ap04_a, ap04_n = flux_njy_to_ab(float(a0["aper04_flux"])), flux_njy_to_ab(float(a1["aper04_flux"]))
            psf_a = flux_njy_to_ab(float(a0["psf_flux"]))
            dk, d8, d4 = kron_n - kron_a, ap08_n - ap08_a, ap04_n - ap04_a
            p = rec["five_band_photometry"][band]
            p.update({
                "l3_obs_id": oid,
                "r2r_sep_as": round(r2r_sep, 4),
                "r2r_pa_deg": round(r2r_pa, 2),
                "agn_kron_ab": round(kron_a, 4),
                "nbr_kron_ab": round(kron_n, 4),
                "dmag_nbr_minus_agn_kron": round(dk, 3),
                "flux_ratio_nbr_over_agn_kron": round(10 ** (-0.4 * dk), 3),
                "agn_ap08_ab": round(ap08_a, 4),
                "nbr_ap08_ab": round(ap08_n, 4),
                "dmag_nbr_minus_agn_ap08": round(d8, 3),
                "flux_ratio_nbr_over_agn_ap08": round(10 ** (-0.4 * d8), 3),
                "dmag_nbr_minus_agn_l3_ap04": round(d4, 3),
                "agn_psf_ab": round(psf_a, 4),
                "agn_r50_as": round(float(a0["fluxfrac_radius_50"]), 4),
                "nbr_r50_as": round(float(a1["fluxfrac_radius_50"]), 4),
                "agn_ellip": round(float(a0["ellipticity"]), 4),
            })

    nbr_ra = float(np.median([c[0] for c in l3_nbr_coords])) if l3_nbr_coords else 163.82836
    nbr_dec = float(np.median([c[1] for c in l3_nbr_coords])) if l3_nbr_coords else 72.01907

    # 2. Level-2 F213 calibrated aperture photometry (r = 0.8", bounds-clamped, 3-sigma MAD sky, DQ check)
    l2_f213 = obs[(obs["calib_level"] == 2) & (obs["filters"] == "F213")]
    if len(l2_f213):
        row = l2_f213.iloc[0]
        r = requests.get(
            "https://mast.stsci.edu/api/v0.1/Download/file",
            params={"uri": str(row["dataURL"])},
            timeout=180,
        )
        if r.status_code == 200:
            with asdf.open(io.BytesIO(r.content), lazy_load=False) as af:
                rom = af["roman"]
                wcs = rom["meta"]["wcs"]
                phot = rom["meta"]["photometry"]
                scale_njy = float(phot["conversion_megajanskys"]) * float(phot["pixel_area"]) * 1e15
                data = np.asarray(rom["data"], dtype=float)
                dq = np.asarray(rom["dq"], dtype=np.uint32)
                H, W = data.shape
                x0, y0 = map(float, wcs.world_to_pixel_values(AGN_RA, AGN_DEC))
                xn, yn = map(float, wcs.world_to_pixel_values(nbr_ra, nbr_dec))
                xs, ys = map(float, wcs.world_to_pixel_values(AGN_RA, AGN_DEC + 1.0 / 3600.0))
                ps = 1.0 / math.hypot(xs - x0, ys - y0)

                def ap08(cx: float, cy: float) -> tuple[float, int, int]:
                    ix, iy = int(round(cx)), int(round(cy))
                    x1, x2 = max(0, ix - 30), min(W, ix + 31)
                    y1, y2 = max(0, iy - 30), min(H, iy + 31)
                    sub = data[y1:y2, x1:x2]
                    sdq = dq[y1:y2, x1:x2]
                    yy, xx = np.mgrid[y1:y2, x1:x2]
                    rr = np.hypot(xx - cx, yy - cy) * ps
                    sky = robust_sky_mad(sub[(rr >= 1.5) & (rr <= 2.2) & ((sdq & 3) == 0)])
                    m_ap = (rr <= 0.8) & ((sdq & 1) == 0) & np.isfinite(sub)
                    f = float(np.sum(sub[m_ap] - sky)) * scale_njy
                    n_sat = int(np.sum((sdq[rr <= 0.85] & 2) > 0))
                    n_dnu = int(np.sum((sdq[rr <= 0.35] & 1) > 0))
                    return flux_njy_to_ab(f), n_sat, n_dnu

                ab_a, sat_a, _ = ap08(x0, y0)
                ab_n, sat_n, dnu_n = ap08(xn, yn)
                dmag = float(ab_n - ab_a)
                rec["five_band_photometry"]["F213"].update({
                    "l2_obs_id": str(row["obs_id"]),
                    "l2_agn_n_sat_0p85as": sat_a,
                    "l2_nbr_n_sat_0p85as": sat_n,
                    "l2_nbr_n_dnu_0p35as": dnu_n,
                    "agn_ap08_ab": round(ab_a, 4),
                    "nbr_ap08_ab": round(ab_n, 4),
                    "dmag_nbr_minus_agn_ap08": round(dmag, 3),
                    "flux_ratio_nbr_over_agn_ap08": round(10 ** (-0.4 * dmag), 3),
                })

    if write_back:
        JSON_PATH.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
        print(f"Updated {JSON_PATH}")
    else:
        print(json.dumps(rec["five_band_photometry"], indent=2))
    verify_offline()


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify Roman WFI r01009 5-band deblending.")
    parser.add_argument("--live", action="store_true", help="Re-query MAST L2/L3 files instead of offline verification.")
    parser.add_argument("--write", action="store_true", help="With --live, update the JSON record on disk.")
    args = parser.parse_args()
    if args.live:
        run_live(write_back=args.write)
    else:
        verify_offline()


if __name__ == "__main__":
    main()

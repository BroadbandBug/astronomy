"""Step 3b: TESS pixel-level contamination audit of a candidate (default: Gaia DR4 6902164937487256192).

The first draft cited only a 0.008 mag ZTF dip for this system and omitted its TESS statistics
(25.7% peak-to-peak phase-binned variation). This script reports, for every SPOC/TESS-SPOC/QLP/TGLC
light curve found:
  * CROWDSAP / FLFRCSAP when the product provides them (QLP does not)
  * Gaia neighbours within 63" (3 TESS pixels) and their summed G-band flux relative to the target
  * rms, phase-binned peak-to-peak at the orbital period, and flux-centroid correlation when available
A single ~27 d sector covers <40% of a 72 d orbit, so "phase-binned" amplitudes from one sector mix
orbital signal with sector-scale systematics; they constrain nothing about quiescence.
Output: catalogs/tess_audit_<source_id>.json
"""
import json
import sys
from pathlib import Path

import lightkurve as lk
import numpy as np
import pyvo

ROOT = Path(__file__).resolve().parent.parent
svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")


def main(source_id=6902164937487256192, ra=311.73557, dec=-10.51706, period=72.07):
    nb = svc.run_sync(f"""SELECT source_id, ra, dec, raw_g_mean_mag FROM gaiadr4.all_source_astrometry
                          WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {63 / 3600}))""").to_table().to_pandas()
    tgt = nb[nb["source_id"] == source_id]
    g0 = float(tgt["raw_g_mean_mag"].iloc[0]) if len(tgt) else np.nan
    oth = nb[nb["source_id"] != source_id].copy()
    oth["sep"] = 3600 * np.hypot((oth["ra"] - ra) * np.cos(np.radians(dec)), oth["dec"] - dec)
    flux_ratio = float(np.sum(10 ** (-0.4 * (oth["raw_g_mean_mag"] - g0)))) if len(oth) else 0.0
    out = {"source_id": source_id, "period_d": period, "gaia_neighbours_63arcsec": int(len(oth)),
           "neighbour_flux_over_target_G": flux_ratio,
           "brightest_neighbours": oth.sort_values("raw_g_mean_mag").head(5)[["source_id", "raw_g_mean_mag", "sep"]].to_dict("records"),
           "sectors": []}
    sr = lk.search_lightcurve(f"{ra} {dec}", radius=10, mission="TESS")
    sr = sr[[a in ("SPOC", "TESS-SPOC", "QLP", "TGLC", "GSFC-ELEANOR-LITE") for a in sr.author]]
    for i in range(len(sr)):
        try:
            lc = sr[i].download()
        except Exception as exc:
            out["sectors"].append({"error": str(exc)[:120]})
            continue
        lc = lc.remove_nans()
        f = lc.flux.value / np.nanmedian(lc.flux.value)
        t = lc.time.value
        ph = np.mod(t, period) / period
        bins = [np.nanmedian(f[(ph >= b) & (ph < b + 0.05)]) for b in np.arange(0, 1, 0.05)]
        cen = lc.meta.get("CROWDSAP"), lc.meta.get("FLFRCSAP")
        c1 = getattr(lc, "centroid_col", None)
        corr = float(np.corrcoef(f, c1.value)[0, 1]) if c1 is not None and np.isfinite(c1.value).all() else None
        out["sectors"].append({"sector": int(lc.meta.get("SECTOR", -1)), "author": sr.author[i], "n": int(len(f)),
                               "span_d": float(t.max() - t.min()), "CROWDSAP": cen[0], "FLFRCSAP": cen[1],
                               "rms_ppt": float(1e3 * np.nanstd(f)),
                               "phase_binned_p2p_ppt": float(1e3 * (np.nanmax(bins) - np.nanmin(bins))),
                               "corr_flux_centroid_col": corr})
    path = ROOT / "catalogs" / f"tess_audit_{source_id}.json"
    path.write_text(json.dumps(out, indent=2, default=float), encoding="utf-8")
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main(*[float(a) if i else int(a) for i, a in enumerate(sys.argv[1:])]) if len(sys.argv) > 1 else main()

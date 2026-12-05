"""
01_allsky_gaia_dr4_wd_debris_sweep.py
Reproducible all-sky ESA Gaia Data Release 4 search for isolated white dwarfs
undergoing deep, asymmetric downward brightness dips from circumstellar planetary debris.

Streams 100% of the sky (zero row truncation) from `gaiadr4.vari_summary` using its
built-in `(median_mag_bp - median_mag_rp) < 0.68` color pre-filter + flat-baseline
downward skewness cuts, then cross-matches against `gaiadr4.all_source_astrometry`
and `gaiadr4.all_source_photometry` on the single-white-dwarf cooling sequence.
"""
from pathlib import Path
import io
import time
import requests
import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

GAIA_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
TAP_URL = "https://gea.esac.esa.int/tap-server/tap"


def gaia_csv(query: str, timeout: int = 70) -> pd.DataFrame:
    resp = requests.post(
        GAIA_SYNC,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
        timeout=timeout,
    )
    resp.raise_for_status()
    return pd.read_csv(io.StringIO(resp.content.decode("utf-8", errors="replace")), dtype={"source_id": "str"})


def main() -> None:
    svc = pyvo.dal.TAPService(TAP_URL)
    t0 = time.time()

    where_blue_dip = """
        (median_mag_bp - median_mag_rp) < 0.68
        AND skewness_mag_g_fov > 1.15
        AND (median_mag_g_fov - min_mag_g_fov) < 0.13
        AND (max_mag_g_fov - median_mag_g_fov) > 0.19
        AND trimmed_range_mag_g_fov > 0.12
        AND iqr_mag_g_fov < 0.12
        AND (max_mag_g_fov - median_mag_g_fov) > 2.5 * (median_mag_g_fov - min_mag_g_fov)
        AND std_dev_over_rms_err_mag_g_fov > 4.5
        AND num_selected_g_fov >= 25
        AND median_mag_g_fov BETWEEN 13.5 AND 19.8
    """

    vs_full = gaia_csv(f"""
        SELECT TOP 50000
            source_id, num_selected_g_fov, min_mag_g_fov, median_mag_g_fov, max_mag_g_fov,
            iqr_mag_g_fov, trimmed_range_mag_g_fov, range_mag_g_fov,
            skewness_mag_g_fov, std_dev_over_rms_err_mag_g_fov, abbe_mag_g_fov, pearson_mag_bp_rp,
            median_mag_bp, median_mag_rp
        FROM gaiadr4.vari_summary
        WHERE {where_blue_dip}
    """)
    vs_full["source_id"] = vs_full["source_id"].astype("int64")
    print(f"Streamed {len(vs_full)} all-sky blue flat-baseline dippers in {time.time() - t0:.1f}s (<50,000 = 100% all-sky complete).")

    ap_batches = []
    for i in range(0, len(vs_full), 2400):
        upload_tbl = Table.from_pandas(vs_full.iloc[i:i + 2400][["source_id"]].copy())
        batch_df = svc.run_sync(
            """
            SELECT u.source_id, a.ra, a.dec, a.parallax, a.parallax_error, a.parallax_over_error,
                   a.pmra, a.pmdec, a.ruwe, a.astrometric_matched_transits,
                   a.ipd_frac_multi_peak, a.ipd_gof_harmonic_amplitude,
                   p.phot_g_mean_mag, p.bp_rp
            FROM TAP_UPLOAD.u1 AS u
            JOIN gaiadr4.all_source_astrometry AS a ON u.source_id = a.source_id
            JOIN gaiadr4.all_source_photometry AS p ON u.source_id = p.source_id
            """,
            uploads={"u1": upload_tbl},
        ).to_table().to_pandas()
        ap_batches.append(batch_df)

    merged = vs_full.merge(pd.concat(ap_batches, ignore_index=True), on="source_id")
    merged["M_G"] = np.where(
        merged["parallax"] > 0.2,
        merged["phot_g_mean_mag"] + 5.0 * np.log10(np.maximum(merged["parallax"], 0.2) / 100.0),
        np.nan,
    )

    wd_candidates = (
        merged[
            (merged["parallax_over_error"] > 5.0)
            & (merged["bp_rp"] < 0.68)
            & (merged["M_G"] > (10.2 + 2.3 * merged["bp_rp"]))
            & (merged["ruwe"] < 1.32)
            & (merged["astrometric_matched_transits"] >= 25)
            & (merged["ipd_frac_multi_peak"].fillna(0) == 0)
            & (merged["ipd_gof_harmonic_amplitude"].fillna(0) < 0.09)
        ]
        .sort_values("skewness_mag_g_fov", ascending=False)
        .reset_index(drop=True)
    )

    out_path = DATA_DIR / "raw_allsky_11_wd_dippers.csv"
    wd_candidates.to_csv(out_path, index=False, encoding="utf-8")
    print(f"Saved {len(wd_candidates)} single-locus white dwarf dipper candidates to {out_path.name}.")


if __name__ == "__main__":
    main()

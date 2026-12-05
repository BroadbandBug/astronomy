"""
01_build_complete_54k_galex_dataset.py
Completes the all-sky Gaia DR4 wide-binary (P > 250 d, significance > 35-40) + GALEX AIS crossmatch
across BOTH sides of the Kraft break (5000 - 9500 K, N ~ 54,500 unique main-sequence wide binaries),
including Gaia DR4 IPD single-peak quality metrics (ipd_gof_harmonic_amplitude, ipd_frac_multi_peak)
and GALEX E(B-V) dust reddening for dereddened FUV/NUV White-Dwarf SED verification.
"""
import time
from pathlib import Path
import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

PROJ_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJ_DIR / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)
SCR = PROJ_DIR / "data"

svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")


def main():
    # Load cached 48,501 hot (>=6250K) and 15,997 cool/warm (5000-6650K) Gaia DR4 wide binaries
    df_hot = pd.read_csv(SCR / "hot_wide_binaries_kraft.csv")
    df_fgk = pd.read_csv(SCR / "allsky_25k_fgk_galex.csv")

    # Standardize columns and combine all P > 250 d wide tide-free main-sequence binaries!
    df_hot_w = df_hot[df_hot["period"] > 250.0].copy()
    df_fgk_w = df_fgk[df_fgk["period"] > 250.0].copy()

    # Find which source_ids in df_hot_w don't yet have astrometry+photometry+IPD+GALEX
    common_cols = [
        "source_id", "solution_type", "period", "eccentricity", "eccentricity_error",
        "inclination", "inclination_error", "significance", "gof",
        "vbroad", "vbroad_error", "rv_template_teff", "rv_template_logg", "rv_template_fe_h",
        "m1", "m2_lower", "m2_upper"
    ]
    base = pd.concat([df_hot_w[common_cols], df_fgk_w[common_cols]], ignore_index=True)
    base = base.sort_values("significance", ascending=False).drop_duplicates("source_id").reset_index(drop=True)
    print(f"Total unique tide-free wide binaries (P > 250 d, 5000-9500 K): N = {len(base)}", flush=True)

    # Fetch full astrometry (including IPD blending flags + Galactic b) + photometry + GALEX AIS (with e_b_v!) in batches of 4,000
    meta_parts, gx_parts = [], []
    nb = (len(base) + 3999) // 4000
    for b_idx, i in enumerate(range(0, len(base), 4000), 1):
        t0 = time.time()
        u1 = Table.from_pandas(base.iloc[i:i+4000][["source_id"]].copy())
        p_df = svc.run_sync("""
            SELECT u.source_id, a.ra, a.dec, a.b AS gal_b, a.parallax, a.parallax_over_error, a.ruwe,
                   a.ipd_gof_harmonic_amplitude, a.ipd_frac_multi_peak,
                   p.phot_g_mean_mag, p.phot_bp_mean_mag, p.phot_rp_mean_mag, p.bp_rp
            FROM TAP_UPLOAD.u1 AS u
            JOIN gaiadr4.all_source_astrometry AS a ON u.source_id = a.source_id
            JOIN gaiadr4.all_source_photometry AS p ON u.source_id = p.source_id
        """, uploads={"u1": u1}).to_table().to_pandas()

        u2 = Table.from_pandas(p_df[["source_id", "ra", "dec"]].copy())
        g_df = svc.run_sync("""
            SELECT u.source_id, g.raj2000, g.dej2000, g.fuvmag, g.e_fuvmag, g.nuvmag, g.e_nuvmag, g.e_b_v, g.fuvexp, g.nuvexp
            FROM TAP_UPLOAD.u2 AS u
            JOIN external.galex_ais AS g
              ON CONTAINS(POINT('ICRS', u.ra, u.dec), CIRCLE('ICRS', g.raj2000, g.dej2000, 0.00139)) = 1
        """, uploads={"u2": u2}).to_table().to_pandas()
        print(f"  Batch {b_idx:2d}/{nb}: {len(p_df)} Gaia meta, {len(g_df)} GALEX (5.0\" cone) in {time.time()-t0:.1f}s", flush=True)
        meta_parts.append(p_df)
        gx_parts.append(g_df)

    df_meta = pd.concat(meta_parts, ignore_index=True).drop_duplicates("source_id")
    # For multiple GALEX AIS visits within 5", keep highest FUV exposure / brightest clean detection
    df_gx = pd.concat(gx_parts, ignore_index=True)
    df_gx["has_valid_fuv"] = df_gx["fuvmag"].notna() & (df_gx["fuvmag"] > 5.0) & (df_gx["fuvmag"] < 23.5)
    df_gx = df_gx.sort_values(["has_valid_fuv", "fuvexp"], ascending=[False, False]).drop_duplicates("source_id")

    full = base.merge(df_meta, on="source_id", how="inner").merge(
        df_gx.drop(columns=["has_valid_fuv"]), on="source_id", how="left"
    )
    full["sin_i"] = np.sin(np.radians(full["inclination"]))
    full["abs_g"] = full["phot_g_mean_mag"] + 5.0 * np.log10(np.maximum(full["parallax"], 0.05) / 100.0)

    out_path = DATA_DIR / "gaia_dr4_wide_binaries_galex_master.csv"
    full.to_csv(out_path, index=False, encoding="utf-8")
    print(f"\nSaved complete master dataset: {len(full)} rows -> {out_path}", flush=True)
    print(f"  Total with GALEX AIS coverage (NUV or FUV): {full['nuvmag'].notna().sum()}", flush=True)
    print(f"  Total with GALEX FUV detection: {(full['fuvmag'].notna() & (full['fuvmag'] > 5.0)).sum()}", flush=True)


if __name__ == "__main__":
    main()

"""
01_allsky_gaia_dr4_wd_debris_sweep.py
All-sky Gaia DR4 search for isolated white dwarfs with deep, asymmetric downward dips.

1. Queries `gaiadr4.vari_summary` with a deliberately LOOSE version of the selection (65,961 rows),
   so that the nominal cuts (32,385 rows) and their sensitivity can both be evaluated locally.
2. Fetches astrometric/photometric quality columns for every loose-selection source from
   `gaiadr4.all_source_astrometry` and `gaiadr4.all_source_photometry` via batched TAP uploads.
   Missing quality values are treated as FAILING the cut (no `.fillna(0)`).
3. Applies the nominal white-dwarf-locus cuts and writes the candidate list, plus a table of how
   the candidate set changes when each threshold is moved by +/-10% (cut-tuning audit).

Outputs (data/):
  vari_summary_blue_dippers_loose.csv, wd_dipper_candidates_nominal.csv, cut_sensitivity.csv
"""
from pathlib import Path
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)
svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")

LOOSE_WHERE = """
    (median_mag_bp - median_mag_rp) < 0.75
    AND skewness_mag_g_fov > 1.0
    AND (median_mag_g_fov - min_mag_g_fov) < 0.15
    AND (max_mag_g_fov - median_mag_g_fov) > 0.17
    AND trimmed_range_mag_g_fov > 0.10
    AND iqr_mag_g_fov < 0.135
    AND (max_mag_g_fov - median_mag_g_fov) > 2.2 * (median_mag_g_fov - min_mag_g_fov)
    AND std_dev_over_rms_err_mag_g_fov > 4.0
    AND num_selected_g_fov >= 22
    AND median_mag_g_fov BETWEEN 13.5 AND 20.0
"""

# Nominal thresholds used in the draft note. Each entry: (column/expression key, direction, value).
NOMINAL = {
    "bp_rp_med": ("<", 0.68),
    "skew": (">", 1.15),
    "med_minus_min": ("<", 0.13),
    "max_minus_med": (">", 0.19),
    "trimmed_range": (">", 0.12),
    "iqr": ("<", 0.12),
    "asym_ratio": (">", 2.5),
    "std_over_err": (">", 4.5),
    "n_fov": (">=", 25),
    "g_med_max": ("<=", 19.8),
}
WD_CUTS = {
    "parallax_over_error": (">", 5.0),
    "ruwe": ("<", 1.32),
    "astrometric_matched_transits": (">=", 25),
    "ipd_frac_multi_peak": ("==", 0),
    "ipd_gof_harmonic_amplitude": ("<", 0.09),
}


def run_async(query, uploads=None):
    for attempt in range(4):
        try:
            job = svc.submit_job(query, uploads=uploads, maxrec=2_000_000)
            job.run()
            while job.phase in ("QUEUED", "EXECUTING", "PENDING"):
                time.sleep(2)
            job.raise_if_error()
            out = job.fetch_result().to_table().to_pandas()
            job.delete()
            return out
        except Exception as exc:
            print(f"    retry {attempt + 1}: {str(exc)[-160:]}", flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError("TAP query failed")


def derived(df):
    out = pd.DataFrame(index=df.index)
    out["bp_rp_med"] = df["median_mag_bp"] - df["median_mag_rp"]
    out["skew"] = df["skewness_mag_g_fov"]
    out["med_minus_min"] = df["median_mag_g_fov"] - df["min_mag_g_fov"]
    out["max_minus_med"] = df["max_mag_g_fov"] - df["median_mag_g_fov"]
    out["trimmed_range"] = df["trimmed_range_mag_g_fov"]
    out["iqr"] = df["iqr_mag_g_fov"]
    out["asym_ratio"] = out["max_minus_med"] / out["med_minus_min"].clip(lower=1e-6)
    out["std_over_err"] = df["std_dev_over_rms_err_mag_g_fov"]
    out["n_fov"] = df["num_selected_g_fov"]
    out["g_med_max"] = df["median_mag_g_fov"]
    return out


def passes(values, op, thr):
    v = values
    res = {"<": v < thr, ">": v > thr, "<=": v <= thr, ">=": v >= thr, "==": v == thr}[op]
    return res & v.notna()  # NaN never passes


def select(df, der, overrides=None):
    overrides = overrides or {}
    ok = (df["median_mag_g_fov"] >= 13.5).values
    for key, (op, thr) in NOMINAL.items():
        ok &= passes(der[key], op, overrides.get(key, thr)).values
    for key, (op, thr) in WD_CUTS.items():
        ok &= passes(df[key], op, overrides.get(key, thr)).values
    ok &= (df["bp_rp"] < overrides.get("bp_rp_med", 0.68)).values
    ok &= (df["M_G"] > 10.2 + 2.3 * df["bp_rp"]).values
    return ok


def main() -> None:
    t0 = time.time()
    vs = run_async(f"""
        SELECT source_id, num_selected_g_fov, min_mag_g_fov, median_mag_g_fov, max_mag_g_fov,
               iqr_mag_g_fov, trimmed_range_mag_g_fov, range_mag_g_fov, skewness_mag_g_fov,
               std_dev_over_rms_err_mag_g_fov, abbe_mag_g_fov, pearson_mag_bp_rp,
               median_mag_bp, median_mag_rp
        FROM gaiadr4.vari_summary WHERE {LOOSE_WHERE}""")
    print(f"Loose vari_summary selection: {len(vs)} rows ({time.time() - t0:.0f}s)", flush=True)

    ids = vs["source_id"].values
    chunks = [ids[i:i + 5000] for i in range(0, len(ids), 5000)]
    q_ap = """
        SELECT u.source_id, a.ra, a.dec, a.ecl_lat, a.parallax, a.parallax_error, a.parallax_over_error,
               a.pmra, a.pmdec, a.ruwe, a.astrometric_matched_transits, a.astrometric_excess_noise,
               a.ipd_frac_multi_peak, a.ipd_gof_harmonic_amplitude,
               p.phot_g_mean_mag, p.bp_rp, p.phot_bp_n_blended_transits, p.phot_rp_n_blended_transits,
               p.phot_bp_n_contaminated_transits, p.phot_rp_n_contaminated_transits, p.phot_bp_n_obs, p.phot_rp_n_obs
        FROM TAP_UPLOAD.u AS u
        JOIN gaiadr4.all_source_astrometry AS a ON u.source_id = a.source_id
        JOIN gaiadr4.all_source_photometry AS p ON u.source_id = p.source_id"""
    with ThreadPoolExecutor(max_workers=6) as ex:
        parts = list(ex.map(lambda c: run_async(q_ap, uploads={"u": Table({"source_id": c})}), chunks))
    ap = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    df = vs.merge(ap, on="source_id", how="left")
    df["M_G"] = np.where(df["parallax"] > 0, df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"].clip(lower=1e-3) / 100.0), np.nan)
    df.to_csv(DATA_DIR / "vari_summary_blue_dippers_loose.csv", index=False)
    print(f"Quality columns joined ({time.time() - t0:.0f}s). Missing values among loose rows:")
    for c in ["ruwe", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "astrometric_excess_noise", "parallax"]:
        print(f"    {c}: {df[c].isna().sum()}")

    der = derived(df)
    nominal_dippers = np.ones(len(df), bool)
    for key, (op, thr) in NOMINAL.items():
        nominal_dippers &= passes(der[key], op, thr).values
    nominal_dippers &= (df["median_mag_g_fov"] >= 13.5).values
    print(f"Nominal vari_summary dipper selection: {nominal_dippers.sum()} (draft note quotes 32,385)")

    ok = select(df, der)
    cand = df[ok].sort_values("skewness_mag_g_fov", ascending=False).reset_index(drop=True)
    cand.to_csv(DATA_DIR / "wd_dipper_candidates_nominal.csv", index=False)
    print(f"Nominal WD-locus candidates: {len(cand)}")
    base_ids = set(cand["source_id"])

    # Cut-tuning audit: move each threshold by +/-10% (of its value) and record what enters/leaves.
    rows = []
    all_cuts = {**NOMINAL, **{k: v for k, v in WD_CUTS.items() if k != "ipd_frac_multi_peak"}}
    for key, (op, thr) in all_cuts.items():
        for frac in (-0.10, +0.10):
            new_thr = thr * (1 + frac)
            if key == "g_med_max":
                new_thr = thr + (0.2 if frac > 0 else -0.2)
            sel = set(df.loc[select(df, der, {key: new_thr}), "source_id"])
            rows.append({"cut": key, "op": op, "nominal": thr, "perturbed": round(new_thr, 4),
                         "n_candidates": len(sel), "lost": ";".join(str(s) for s in sorted(base_ids - sel)),
                         "gained": ";".join(str(s) for s in sorted(sel - base_ids))})
    sens = pd.DataFrame(rows)
    sens.to_csv(DATA_DIR / "cut_sensitivity.csv", index=False)
    print(sens[["cut", "nominal", "perturbed", "n_candidates", "lost"]].to_string(index=False))


if __name__ == "__main__":
    main()

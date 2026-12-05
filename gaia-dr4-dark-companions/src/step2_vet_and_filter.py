"""Step 2: dark-companion masses and vetting, run end-to-end on step-1 output.

Selection and vetting steps:
  * Correlated (parallax, period, a0) Monte Carlo draws using verified correlation indices (orbit_physics.CORR_INDEX).
  * Parallax corrected with the DR4 `tentative_parallax_bias` before the mass solution.
  * Host mass from a continuous Pecaut & Mamajek G-band main-sequence relation; hosts more than 1 mag
    above the main sequence at their colour are flagged EVOLVED (mass unreliable, excluded from Tier 1),
    and non-WD hosts more than 1.4 mag fainter than the main sequence at their colour (below the metal-poor
    halo locus, catching hot subdwarfs / stripped stars where 1D M_G overestimates M1) are flagged
    SUBLUMINOUS and excluded from Tier 1.
  * Luminous-companion test solved self-consistently for photocentre dilution (AMRF-style): a single
    luminous MS companion and an inner MS+MS twin pair are each tested against the observed a0.
  * Quality flags are never filled: missing values fail.
  * Sky isolation from a 5"/30" Gaia neighbour query; DR3 counterparts from dr3_neighbourhood.
  * Orbits with P longer than the DR4 baseline (~2010 d) are flagged PARTIAL and excluded from Tier 1.
  * "Mass gap" requires M2_p16 > 2.15 Msun; otherwise the label is heavy-NS / overlap.
Output: catalogs/gaia_dr4_vetted_candidates.csv, catalogs/step2_funnel.json
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

from orbit_physics import (corr_subset, luminous_companion_ratio, mc_dark_mass, ms_abs_g_at_colour,
                           ms_mass_from_abs_g)

ROOT = Path(__file__).resolve().parent.parent
DATA, CAT = ROOT / "data", ROOT / "catalogs"
BAD_VAR = {"ECL", "LPV", "MIRA_SR", "CEP", "RR", "YSO", "BE_GCAS", "DSCT_GDOR_SXPHE", "RS", "SOLAR_LIKE"}
DR4_BASELINE_D = 2010.0
svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")


def _cone_batch(sub):
    """One query per 15 sources (OR of cones on all_source_astrometry, which is spatially indexed;
    upload-joins against gaia_source exceed the 60 s TAP limit)."""
    ors = " OR ".join(f"1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r.ra:.7f}, {r.dec:.7f}, 0.00834))"
                      for r in sub.itertuples())
    q = f"SELECT source_id, ra, dec, raw_g_mean_mag AS phot_g_mean_mag FROM gaiadr4.all_source_astrometry WHERE {ors}"
    for attempt in range(5):
        try:
            res = svc.run_sync(q).to_table().to_pandas()
            break
        except Exception as exc:
            print(f"    retry {attempt + 1}: {str(exc)[-120:]}")
            time.sleep(10)
    else:
        raise RuntimeError("neighbour query failed")
    out = []
    for r in sub.itertuples():
        d = 3600 * np.hypot((res["ra"] - r.ra) * np.cos(np.radians(r.dec)), res["dec"] - r.dec)
        m = res[d <= 30.5].assign(sid=r.source_id, ra0=r.ra, dec0=r.dec)
        out.append(m)
    return pd.concat(out, ignore_index=True)


def neighbours(df):
    """Brightest-relative Gaia neighbour within 5" and 30" of each source."""
    from concurrent.futures import ThreadPoolExecutor
    batches = [df.iloc[i:i + 15] for i in range(0, len(df), 15)]
    with ThreadPoolExecutor(max_workers=6) as ex:
        nb = pd.concat(list(ex.map(_cone_batch, batches)), ignore_index=True)
    nb = nb[nb["sid"] != nb["source_id"]]
    sep = 3600 * np.hypot((nb["ra"] - nb["ra0"]) * np.cos(np.radians(nb["dec0"])), nb["dec"] - nb["dec0"])
    nb = nb.assign(sep=sep).merge(df[["source_id", "phot_g_mean_mag"]].rename(columns={"source_id": "sid", "phot_g_mean_mag": "g0"}), on="sid")
    nb["dg"] = nb["phot_g_mean_mag"] - nb["g0"]
    out = pd.DataFrame({"source_id": df["source_id"]})
    out["min_dg_5arcsec"] = out["source_id"].map(nb[nb["sep"] <= 5].groupby("sid")["dg"].min()).fillna(99.0)
    out["min_dg_30arcsec"] = out["source_id"].map(nb[nb["sep"] <= 30].groupby("sid")["dg"].min()).fillna(99.0)
    return out


def main() -> None:
    df = pd.read_parquet(DATA / "step1_orbits.parquet")
    funnel = {"step1_orbits": len(df)}
    # Dereddened photometry (GSP-Phot A_G / E(BP-RP) where available; missing -> no correction, flagged)
    df["has_extinction"] = df["ag"].notna()
    df["plx_corr"] = df["nss_parallax"] - df["tentative_parallax_bias"]
    df["abs_g0"] = df["phot_g_mean_mag"] - df["ag"].fillna(0.0) + 5 * np.log10(df["plx_corr"].clip(lower=1e-3) / 100.0)
    df["bp_rp0"] = df["bp_rp"] - df["ebpminrp"].fillna(0.0)
    df["is_wd_host"] = (df["abs_g0"] > 9.5) & (df["bp_rp0"] < 0.9)
    df["evolved"] = (df["abs_g0"] < ms_abs_g_at_colour(df["bp_rp0"]) - 1.0) & ~df["is_wd_host"]
    df["subluminous"] = (df["abs_g0"] > ms_abs_g_at_colour(df["bp_rp0"]) + 1.4) & ~df["is_wd_host"]
    df["m1_est"] = np.where(df["is_wd_host"], 0.6, ms_mass_from_abs_g(df["abs_g0"]))
    df["m1_err"] = np.where(df["is_wd_host"], 0.1, 0.1 * df["m1_est"])

    rows = []
    for r in df.itertuples(index=False):
        c3 = corr_subset(r.correlations, r.solution_type)
        mc = mc_dark_mass(r.plx_corr, r.nss_parallax_error, r.period, r.period_error, r.semi_major_axis,
                          r.semi_major_axis_error, c3, r.m1_est, r.m1_err)
        rows.append({**mc, "corr_verified": c3 is not None})
    df = pd.concat([df.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    mass_ok = (df["m2_p16"] >= 1.38) & (df["m2_med"] >= 1.48) & df["corr_verified"]
    funnel["m2_p16>=1.38_and_med>=1.48"] = int(mass_ok.sum())

    q = (
        (df["plx_corr"] / df["nss_parallax_error"] >= 12)
        & (df["semi_major_axis"] / df["semi_major_axis_error"] >= 10)
        & (df["significance"] >= 15) & (df["eccentricity"] < 0.85)
        & (df["ipd_gof_harmonic_amplitude"] < 0.08) & (df["ipd_frac_multi_peak"] <= 2)
        & ~(df["rv_assumed_sb2"] == True) & ~(df["fraction_double_lined"] > 0)  # noqa: E712
        & ~df["phot_variable_best_class"].isin(BAD_VAR)
        & df["bp_rp"].notna()
    )
    df["tuwe_ok"] = df["tuwe"] <= 1.20
    q &= df["tuwe_ok"]
    funnel["+quality"] = int((mass_ok & q).sum())
    cand = df[mass_ok & q].copy()

    # Luminous-companion exclusion (photocentre-consistent), evaluated at the 1-sigma low a0
    cand["a0_lo"] = cand["semi_major_axis"] - cand["semi_major_axis_error"]
    cand["ratio_single_ms"] = [luminous_companion_ratio(g, p, P, a) for g, p, P, a in
                               zip(cand["abs_g0"], cand["plx_corr"], cand["period"], cand["a0_lo"])]
    cand["ratio_twin_ms"] = [luminous_companion_ratio(g, p, P, a, config="twin") for g, p, P, a in
                             zip(cand["abs_g0"], cand["plx_corr"], cand["period"], cand["a0_lo"])]
    lum_ok = (cand["ratio_single_ms"] > 1.0) | cand["is_wd_host"]
    funnel["+single_luminous_companion_excluded"] = int(lum_ok.sum())
    cand = cand[lum_ok].copy()

    cand.to_parquet(DATA / "step2_pre_isolation.parquet", index=False)
    print(f"Pre-isolation candidates: {len(cand)}", flush=True)
    iso = neighbours(cand)
    cand = cand.merge(iso, on="source_id")
    iso_ok = cand["min_dg_5arcsec"] >= 4.0
    funnel["+isolated_5arcsec_dG>=4"] = int(iso_ok.sum())
    cand = cand[iso_ok].copy()

    cand["partial_orbit"] = cand["period"] > DR4_BASELINE_D
    cand["twin_ms_excluded"] = (cand["ratio_twin_ms"] > 1.0) | cand["is_wd_host"]
    cand["regime"] = np.where(cand["m2_p16"] > 2.15, "mass gap (M2_p16 > 2.15)",
                              np.where(cand["m2_med"] > 2.15, "heavy NS / gap overlap", "NS range"))
    tier1 = cand["twin_ms_excluded"] & ~cand["partial_orbit"] & ~cand["evolved"] & ~cand["subluminous"] & cand["has_extinction"]
    cand["tier"] = np.where(tier1, "Tier-1 (MS twin excluded)", "Tier-2")
    cand = cand.sort_values(["tier", "m2_p16"], ascending=[True, False])
    keep = ["source_id", "solution_type", "tier", "regime", "ra", "dec", "phot_g_mean_mag", "abs_g0", "bp_rp0",
            "plx_corr", "nss_parallax_error", "tentative_parallax_bias", "period", "period_error", "eccentricity",
            "inclination", "arg_periastron", "pos_ascending_node", "t_periastron", "semi_major_axis", "semi_major_axis_error",
            "m1_est", "m2_p16", "m2_med", "m2_p84", "p_gt_1p38", "p_gt_2p15", "ratio_single_ms", "ratio_twin_ms",
            "is_wd_host", "evolved", "subluminous", "partial_orbit", "has_extinction", "tuwe", "significance", "ipd_gof_harmonic_amplitude",
            "ipd_frac_multi_peak", "min_dg_5arcsec", "min_dg_30arcsec", "rv_nb_transits", "dr3_source_id", "in_dr3_nss",
            "dpac_m2", "dpac_m2_lower", "dpac_m2_upper"]
    cand[keep].to_csv(CAT / "gaia_dr4_vetted_candidates.csv", index=False)

    funnel["final"] = int(len(cand))
    funnel["tier1"] = int(tier1[cand.index].sum()) if len(cand) else 0
    funnel["tier1_subluminous_sdb_excluded"] = int(
        (cand["twin_ms_excluded"] & ~cand["partial_orbit"] & ~cand["evolved"] & cand["subluminous"] & cand["has_extinction"]).sum()
    )
    funnel["regimes"] = cand["regime"].value_counts().to_dict()
    with open(CAT / "step2_funnel.json", "w", encoding="utf-8") as f:
        json.dump(funnel, f, indent=2)
    print(json.dumps(funnel, indent=2))


if __name__ == "__main__":
    main()

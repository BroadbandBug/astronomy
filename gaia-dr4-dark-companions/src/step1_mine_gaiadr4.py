"""Step 1: Systematic ADQL mining across 10 Gaia DR4 non-single-star, RVS, mass, validation,
and variability tables (12 channel queries total) plus DPAC's `bh_two_body_orbit` benchmark.

All ADQL 2.0 queries avoid division-by-zero in PostgreSQL WHERE clauses and avoid non-ADQL
functions (`COALESCE`), ensuring clean execution against `https://gea.esac.esa.int/tap-server/tap/sync`.
"""
from pathlib import Path

from archive_clients import tap_df

DATA_DIR = Path("data")
MJUP_PER_MSUN = 1047.5655

GS_COLS = """
    g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.parallax_over_error,
    g.pmra, g.pmdec, g.phot_g_mean_mag, g.bp_rp,
    g.blended, g.unreliable_astrometry, g.unreliable_g_photometry,
    g.ruwe, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude,
    g.radial_velocity, g.radial_velocity_error, g.rv_nb_transits,
    g.rv_assumed_sb2, g.fraction_double_lined, g.fraction_emission_lines,
    g.vbroad, g.phot_variable_flag, g.phot_variable_best_class,
    g.teff, g.logg, g.mh, g.ag, g.ebpminrp
"""


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    cache = DATA_DIR / "cache"

    # 1. Benchmark DPAC Gaia DR4 BH catalog (26 confidence_level=1 BHs, all M2 >= 6.03 Msun)
    df_bh = tap_df("SELECT * FROM gaiadr4.bh_two_body_orbit", cache_dir=cache)
    df_bh.to_parquet(DATA_DIR / "raw_bh_two_body_orbit.parquet", index=False)
    print(f"Benchmark gaiadr4.bh_two_body_orbit: {len(df_bh)} rows")

    # 2. Alternative validation dark-companion tables (_k1_a0 uses m2_dark [M_Jup]; _k2_a0 uses mass_inner/mass_outer)
    q_k1 = f"""
    SELECT v.*, {GS_COLS}
    FROM gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0 AS v
    JOIN gaiadr4.gaia_source AS g ON v.source_id = g.source_id
    WHERE v.m2_dark >= 1415.0 AND v.p_dark >= 0.50
    """
    df_k1 = tap_df(q_k1, cache_dir=cache, timeout=180)
    df_k1["m2_dark_msun"] = df_k1["m2_dark"] / MJUP_PER_MSUN
    df_k1.to_parquet(DATA_DIR / "raw_val_k1a0.parquet", index=False)
    print(f"validation_criteria_k1_a0: {len(df_k1)} rows")

    q_k2 = f"""
    SELECT v.*, {GS_COLS}
    FROM gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0 AS v
    JOIN gaiadr4.gaia_source AS g ON v.source_id = g.source_id
    WHERE v.mass_inner >= 1400.0 OR v.mass_outer >= 1400.0 OR v.mass_inner >= 1.35 OR v.mass_outer >= 1.35
    """
    df_k2 = tap_df(q_k2, cache_dir=cache, timeout=180)
    df_k2.to_parquet(DATA_DIR / "raw_val_k2a0.parquet", index=False)
    print(f"validation_criteria_k2_a0: {len(df_k2)} rows")

    # 3. Binary mass tables (nss_masses and nss_masses_supp)
    for tbl in ["nss_masses", "nss_masses_supp"]:
        q_mass = f"""
        SELECT m.source_id, m.solution_id, m.m1, m.m1_lower, m.m1_upper,
               m.m2, m.m2_lower, m.m2_upper,
               m.fluxratio, m.fluxratio_lower, m.fluxratio_upper,
               m.combination_method, m.m1_ref, m.flag,
               {GS_COLS}
        FROM gaiadr4.{tbl} AS m
        JOIN gaiadr4.gaia_source AS g ON m.source_id = g.source_id
        WHERE m.m2 >= 1.40
          AND m.m2_lower >= 1.25
          AND (m.fluxratio_upper < 0.10 OR (m.fluxratio IS NULL AND m.m2 > 1.3 * m.m1))
          AND g.parallax > 0.2
          AND g.parallax_over_error > 8.0
        """
        df_m = tap_df(q_mass, cache_dir=cache, timeout=180)
        df_m.to_parquet(DATA_DIR / f"raw_{tbl}.parquet", index=False)
        print(f"{tbl}: {len(df_m)} rows")

    # 4. Astrometric & single-lined spectroscopic two-body orbits (main + _supp; 4 channel queries)
    for tbl in ["nss_two_body_orbit", "nss_two_body_orbit_supp"]:
        q_orb = f"""
        SELECT o.source_id, o.solution_type, o.subtype, o.period, o.period_error,
               o.eccentricity, o.eccentricity_error, o.inclination, o.inclination_error,
               o.arg_periastron, o.pos_ascending_node, o.t_periastron,
               o.semi_major_axis, o.semi_major_axis_error,
               o.a_thiele_innes, o.b_thiele_innes, o.f_thiele_innes, o.g_thiele_innes,
               o.significance, o.gof, o.tuwe, o.astrometric_n_good_obs_al,
               o.bootstrap_probability, o.flags, o.correlations,
               o.center_of_mass_velocity, o.semi_amplitude_primary, o.semi_amplitude_primary_error,
               o.rv_n_obs_primary, o.rv_n_good_obs_primary,
               o.parallax AS nss_parallax, o.parallax_error AS nss_parallax_error,
               POWER(o.semi_major_axis / o.parallax, 3) / POWER(o.period / 365.25, 2) AS f_astro,
               {GS_COLS}
        FROM gaiadr4.{tbl} AS o
        JOIN gaiadr4.gaia_source AS g ON o.source_id = g.source_id
        WHERE o.parallax > 0.25
          AND o.parallax_error > 0
          AND o.parallax > 10.0 * o.parallax_error
          AND o.semi_major_axis > 0.3
          AND o.semi_major_axis_error > 0
          AND o.semi_major_axis > 8.0 * o.semi_major_axis_error
          AND o.period > 5.0
          AND POWER(o.semi_major_axis / o.parallax, 3) / POWER(o.period / 365.25, 2) >= 0.45
        """
        df_orb = tap_df(q_orb, cache_dir=cache, timeout=180)
        df_orb.to_parquet(DATA_DIR / f"raw_{tbl}_astro.parquet", index=False)
        print(f"{tbl} (astrometric f_astro >= 0.45 Msun): {len(df_orb)} rows")

        q_sb1 = f"""
        SELECT source_id, solution_type, subtype, period, period_error,
               eccentricity, eccentricity_error, arg_periastron, t_periastron,
               semi_major_axis, semi_major_axis_error,
               significance, gof, tuwe, flags, bootstrap_probability,
               center_of_mass_velocity, center_of_mass_velocity_error,
               semi_amplitude_primary, semi_amplitude_primary_error,
               rv_n_obs_primary, rv_n_good_obs_primary, conf_spectro_period,
               largest_gap_in_phase, parallax AS nss_parallax, parallax_error AS nss_parallax_error
        FROM gaiadr4.{tbl}
        WHERE semi_amplitude_primary_error > 0
          AND semi_amplitude_primary > 10.0 * semi_amplitude_primary_error
          AND rv_n_good_obs_primary >= 12
          AND semi_amplitude_secondary IS NULL
          AND (
              (eccentricity >= 0.0 AND eccentricity < 0.95
               AND 1.0361e-7 * POWER(semi_amplitude_primary, 3) * period * POWER(1.0 - eccentricity * eccentricity, 1.5) >= 0.80)
              OR
              (eccentricity IS NULL
               AND 1.0361e-7 * POWER(semi_amplitude_primary, 3) * period >= 0.80)
          )
        """
        df_sb1 = tap_df(q_sb1, cache_dir=cache, timeout=180)
        df_sb1.to_parquet(DATA_DIR / f"raw_{tbl}_sb1.parquet", index=False)
        print(f"{tbl} (spectroscopic f_spec >= 0.80 Msun): {len(df_sb1)} rows")

    # 5. Line-Integral-Analysis RVS orbits (rvs_two_body_orbit)
    q_rvs = f"""
    SELECT r.source_id, r.rv_nb_combined_transits, r.rv_nb_deblended_transits,
           r.center_of_mass_velocity, r.semi_amplitude_primary, r.semi_amplitude_primary_error,
           r.period, r.period_error, r.eccentricity, r.eccentricity_error,
           1.0361e-7 * POWER(r.semi_amplitude_primary, 3) * r.period * POWER(1.0 - r.eccentricity * r.eccentricity, 1.5) AS f_spec,
           {GS_COLS}
    FROM gaiadr4.rvs_two_body_orbit AS r
    JOIN gaiadr4.gaia_source AS g ON r.source_id = g.source_id
    WHERE r.eccentricity >= 0.0
      AND r.eccentricity < 0.95
      AND r.semi_amplitude_primary_error > 0
      AND r.semi_amplitude_primary > 10.0 * r.semi_amplitude_primary_error
      AND r.rv_nb_combined_transits >= 12
      AND 1.0361e-7 * POWER(r.semi_amplitude_primary, 3) * r.period * POWER(1.0 - r.eccentricity * r.eccentricity, 1.5) >= 0.80
      AND g.parallax > 0.2
      AND g.parallax_over_error > 8.0
    """
    df_rvs = tap_df(q_rvs, cache_dir=cache, timeout=180)
    df_rvs.to_parquet(DATA_DIR / "raw_rvs_two_body_orbit.parquet", index=False)
    print(f"rvs_two_body_orbit: {len(df_rvs)} rows")

    # 6. Multiple-orbit solutions (main + _supp) & photometric compact-companion candidates
    for tbl in ["nss_multiple_orbits", "nss_multiple_orbits_supp"]:
        q_mult = f"""
        SELECT source_id, solution_type, subtype, significance, tuwe,
               astrometric_n_good_obs_al, rv_n_good_obs_primary, flags,
               parallax AS nss_parallax, parallax_error AS nss_parallax_error,
               period, period_error, t_periastron, eccentricity, semi_major_axis, semi_major_axis_error,
               semi_amplitude_primary, semi_amplitude_primary_error, bootstrap_probability,
               period2, period2_error, t_periastron2, eccentricity2, semi_major_axis2, semi_major_axis2_error,
               semi_amplitude_primary2, semi_amplitude_primary2_error, bootstrap_probability2
        FROM gaiadr4.{tbl}
        WHERE (
            (parallax > 0.25 AND parallax_error > 0 AND parallax > 8.0 * parallax_error
             AND semi_major_axis > 0.3 AND semi_major_axis_error > 0 AND semi_major_axis > 6.0 * semi_major_axis_error
             AND period > 2.0 AND POWER(semi_major_axis / parallax, 3) / POWER(period / 365.25, 2) >= 0.40)
            OR
            (parallax > 0.25 AND parallax_error > 0 AND parallax > 8.0 * parallax_error
             AND semi_major_axis2 > 0.3 AND semi_major_axis2_error > 0 AND semi_major_axis2 > 6.0 * semi_major_axis2_error
             AND period2 > 2.0 AND POWER(semi_major_axis2 / parallax, 3) / POWER(period2 / 365.25, 2) >= 0.40)
            OR
            (semi_amplitude_primary_error > 0 AND semi_amplitude_primary > 8.0 * semi_amplitude_primary_error
             AND eccentricity >= 0.0 AND eccentricity < 0.95
             AND 1.0361e-7 * POWER(semi_amplitude_primary, 3) * period * POWER(1.0 - eccentricity * eccentricity, 1.5) >= 0.80)
        )
        """
        df_mult = tap_df(q_mult, cache_dir=cache, timeout=180)
        df_mult.to_parquet(DATA_DIR / f"raw_{tbl}.parquet", index=False)
        print(f"{tbl}: {len(df_mult)} rows")

    q_vcc = f"""
    SELECT v.*, {GS_COLS}
    FROM gaiadr4.vari_compact_companion AS v
    JOIN gaiadr4.gaia_source AS g ON v.source_id = g.source_id
    WHERE g.parallax > 0.2 AND g.parallax_over_error > 5.0
    """
    df_vcc = tap_df(q_vcc, cache_dir=cache, timeout=180)
    df_vcc.to_parquet(DATA_DIR / "raw_vari_compact_companion.parquet", index=False)
    print(f"vari_compact_companion: {len(df_vcc)} rows")


if __name__ == "__main__":
    main()

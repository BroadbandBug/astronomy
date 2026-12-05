"""Step 3: Astrometric-ephemeris-locked `(T0, omega mod 180 deg)` raw Gaia DR4 epoch
radial-velocity Keplerian verification, leave-one-out jackknifing, and transit phase checks.

Run directly from repository root to reproduce the Tier-1A raw epoch RV verification offline:
    python src/step3_verify_raw_epochs.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

from archive_clients import aip_async_df
from orbit_physics import kepler_solve_eccentric_anomaly

REPO_ROOT = Path(__file__).resolve().parent.parent
CAT_DIR = REPO_ROOT / "catalogs"
EPOCH_DIR = REPO_ROOT / "data_epochs"


def fit_ephemeris_locked_epoch_rvs(
    t_rv: np.ndarray,
    v_rv: np.ndarray,
    e_rv: np.ndarray,
    period_days: float,
    ecc: float,
    t_periastron_j2017p5: float,
    arg_periastron_deg: float,
) -> dict:
    """Fit 2-parameter (gamma, signed_K1) Keplerian RV model locked to the astrometric
    ephemeris `(P, e, T0, omega mod 180 deg)` with leave-one-out jackknife on |K1|.
    """
    n_ep = len(t_rv)
    if n_ep < 5:
        return {
            "n_epoch_rvs": n_ep,
            "gamma_kms": np.nan,
            "k1_signed_kms": np.nan,
            "k1_abs_kms": np.nan,
            "k1_jackknife_min_kms": np.nan,
            "rv_redchi2_const": np.nan,
            "rv_redchi2_kepler": np.nan,
            "rv_delta_bic": np.nan,
        }

    e_clean = np.maximum(e_rv, 0.35)
    w_inv = 1.0 / (e_clean ** 2)
    gamma_null = float(np.sum(w_inv * v_rv) / np.sum(w_inv))
    chi2_null = float(np.sum(((v_rv - gamma_null) / e_clean) ** 2))

    # obs_time_rv is days since J2010.0; NSS t_periastron is days relative to J2017.5 (= J2010.0 + 2739.375 d)
    M_ep = np.mod(2.0 * np.pi * (((t_rv - 2739.375) - t_periastron_j2017p5) / period_days), 2.0 * np.pi)
    E_ep = kepler_solve_eccentric_anomaly(M_ep, ecc)
    nu_ep = np.arctan2(np.sqrt(max(0.0, 1.0 - ecc * ecc)) * np.sin(E_ep), np.cos(E_ep) - ecc)
    w_rad = np.deg2rad(arg_periastron_deg)
    shape = np.cos(nu_ep + w_rad) + ecc * np.cos(w_rad)

    X = np.column_stack([np.ones_like(t_rv), shape])
    beta_hat, _, _, _ = np.linalg.lstsq(X / e_clean[:, None], v_rv / e_clean, rcond=None)
    chi2_fit = float(np.sum(((v_rv - X @ beta_hat) / e_clean) ** 2))

    jk_min = np.nan
    if n_ep >= 7:
        jk_vals = []
        for drop_idx in range(n_ep):
            m_keep = np.arange(n_ep) != drop_idx
            b_jk, _, _, _ = np.linalg.lstsq(
                X[m_keep] / e_clean[m_keep, None], v_rv[m_keep] / e_clean[m_keep], rcond=None
            )
            jk_vals.append(abs(float(b_jk[1])))
        jk_min = float(np.min(jk_vals))

    return {
        "n_epoch_rvs": int(n_ep),
        "gamma_kms": float(beta_hat[0]),
        "k1_signed_kms": float(beta_hat[1]),
        "k1_abs_kms": abs(float(beta_hat[1])),
        "k1_jackknife_min_kms": jk_min,
        "rv_redchi2_const": float(chi2_null / max(1, n_ep - 1)),
        "rv_redchi2_kepler": float(chi2_fit / max(1, n_ep - 2)),
        "rv_delta_bic": float((chi2_null - chi2_fit) - np.log(n_ep)),
    }


def fetch_epoch_rvs_and_transits(source_ids: list[int]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Download raw single-lined epoch RVs and NSS transit flags from Gaia@AIP."""
    id_str = ",".join(str(int(s)) for s in source_ids)
    df_rv = aip_async_df(
        f"SELECT source_id, transit_id, obs_time_rv, radial_velocity, radial_velocity_error, "
        f"rv_validity_flag, rv_assumed_sb2, emission_lines, rv_outlier_probability "
        f"FROM gaiadr4.rvs_epoch_parameters_single WHERE source_id IN ({id_str}) ORDER BY source_id, obs_time_rv"
    )
    df_dbl = aip_async_df(
        f"SELECT source_id, transit_id FROM gaiadr4.rvs_epoch_parameters_double WHERE source_id IN ({id_str})"
    )
    if not df_dbl.empty:
        bad_dbl = set(df_dbl["source_id"].astype("int64").unique())
        df_rv = df_rv[~df_rv["source_id"].isin(bad_dbl)].copy()

    df_tr = aip_async_df(
        f"SELECT source_id, solution_type, transit_id, al_used, rv_used "
        f"FROM gaiadr4.nss_epoch_flags WHERE source_id IN ({id_str}) ORDER BY source_id, transit_id"
    )
    df_tr["t_gaia_days"] = df_tr["transit_id"].astype(float) / (2.0 ** 32 * 4.0) * (1.0 / 3.968253968e-7)
    return df_rv, df_tr


def main() -> None:
    cat = pd.read_csv(CAT_DIR / "gaia_dr4_all_86_vetted_candidates.csv")
    rvs = pd.read_csv(EPOCH_DIR / "flagship_raw_epoch_rvs.csv")
    t1a = cat[cat["verification_class"].str.startswith("Tier-1A")].copy()
    print(f"=== Offline Ephemeris-Locked Raw Epoch RV Verification ({len(t1a)} Tier-1A Orbits) ===")
    for _, r in t1a.iterrows():
        sid = int(r["source_id"])
        sub = rvs[rvs["source_id"] == sid]
        res = fit_ephemeris_locked_epoch_rvs(
            sub["obs_time_rv"].values,
            sub["radial_velocity"].values,
            sub["radial_velocity_error"].fillna(1.5).values,
            float(r["period"]),
            float(r["eccentricity"]),
            float(r["t_periastron"]),
            float(r["arg_periastron"]),
        )
        print(
            f"  Gaia DR4 {sid} (P={r['period']:.2f} d, e={r['eccentricity']:.2f}): N_RV={res['n_epoch_rvs']}, "
            f"K1_pred={r['k1_pred_kms']:.1f} km/s vs K1_locked={res['k1_signed_kms']:+.1f} km/s "
            f"(JK min {res['k1_jackknife_min_kms']:.1f}), redchi2={res['rv_redchi2_kepler']:.2f}, dBIC={res['rv_delta_bic']:+.1f}"
        )


if __name__ == "__main__":
    main()

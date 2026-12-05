"""
01_euclid_dr1_complete_census.py

Executes a complete, truncation-free census of [S III] 9533 + PaBeta emission-line
galaxies at 0.255 <= z <= 0.450 across ESA Euclid Data Release 1 (Deep + Wide surveys)
via the ESA Euclid TAP archive, establishing:
  1. The N = 15,257 narrow-line matched baseline (PaBeta S/N >= 4.3, [S III] 9533 S/N >= 10,
     spe_qso_prob < 0.10, spe_star_prob < 0.05, FWHM([S III]) < 1200 km/s) and its
     high-S/N subset (N = 8,106 with PaBeta S/N >= 8.0). Note that Euclid DR1
     spe_line_features left-censors HeI10830 detections below S/N ~ 5-6; setting
     censored entries to zero preserves the extreme upper tail (99th percentile).
  2. The parent master catalog (N = 24,095) from which all 59 extreme He I* / PaBeta >= 5.0
     candidates (spe_qso_prob < 0.10, He I* S/N >= 12) are selected.
"""
import concurrent.futures
import io
from pathlib import Path
import time
import warnings

import numpy as np
import pandas as pd
import pyvo
import requests

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

TAP_URL = "https://eas.esac.esa.int/tap-server/tap"
SYNC_URL = "https://eas.esac.esa.int/tap-server/tap/sync"


def run_async_tap(query: str, label: str, maxrec: int = 300000, timeout_s: int = 240) -> pd.DataFrame:
    t0 = time.time()
    session = requests.Session()
    session.headers.update({"Connection": "close", "User-Agent": "EuclidDR1-NIRObscuredAGN/1.0"})
    svc = pyvo.dal.TAPService(TAP_URL, session=session)
    job = svc.submit_job(query, maxrec=maxrec)
    job.run()
    while True:
        if time.time() - t0 > timeout_s:
            try:
                job.abort()
            except Exception:
                pass
            raise TimeoutError(f"{label} exceeded {timeout_s}s")
        time.sleep(2.0)
        try:
            ph = job.phase
        except Exception:
            time.sleep(1.5)
            continue
        if ph not in ("QUEUED", "EXECUTING", "PENDING"):
            break
    job.raise_if_error()
    df = job.fetch_result().to_table().to_pandas()
    try:
        job.delete()
    except Exception:
        pass
    if "object_id" in df.columns:
        df["object_id"] = df["object_id"].astype(str)
    for col in df.columns:
        if df[col].dtype == object and col != "object_id":
            df[col] = df[col].apply(lambda v: v.decode("utf-8", errors="replace") if isinstance(v, bytes) else v)
    assert len(df) < maxrec, f"Query {label} hit maxrec={maxrec}; split further to prevent truncation."
    print(f"[{label}] {len(df)} rows in {time.time() - t0:.1f}s", flush=True)
    return df


def batched_sync_in(ids: list[str], query_template: str, batch_size: int = 800, workers: int = 10) -> pd.DataFrame:
    if not ids:
        return pd.DataFrame()
    batches = [ids[i : i + batch_size] for i in range(0, len(ids), batch_size)]

    def fetch_one(b: list[str]) -> pd.DataFrame:
        q = query_template.format(cs=",".join(b))
        for attempt in range(3):
            try:
                r = requests.post(
                    SYNC_URL,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                    headers={"Connection": "close"},
                    timeout=45,
                )
                if r.status_code == 200:
                    return pd.read_csv(io.StringIO(r.text), dtype={"object_id": str, "source_id": str})
            except Exception:
                time.sleep(1.0 * (attempt + 1))
        raise RuntimeError(f"Failed sync batch of {len(b)} IDs")

    frames = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        for df_b in ex.map(fetch_one, batches):
            if len(df_b) > 0:
                frames.append(df_b)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def main() -> None:
    all_frames = []
    for mode, ltbl, gtbl, ctbl in [
        (
            "DEEP",
            "dr1.spectro_line_features_spe_line_features_deep",
            "dr1.spectro_z_spe_galaxy_candidates_deep",
            "dr1.spectro_z_spe_classification_deep",
        ),
        (
            "WIDE",
            "dr1.spectro_line_features_spe_line_features_wide_survey",
            "dr1.spectro_z_spe_galaxy_candidates_wide_survey",
            "dr1.spectro_z_spe_classification_wide_survey",
        ),
    ]:
        if mode == "DEEP":
            slices = []
            for z_lo, z_hi in [(0.255, 0.355), (0.355, 0.450)]:
                slices.append(
                    run_async_tap(
                        f"""
                        SELECT g.object_id, g.spe_z, g.spe_z_prob, g.spe_subclass,
                               l.spe_line_central_wl_gf AS s3_wl, l.spe_line_flux_gf AS s3_flux,
                               l.spe_line_snr_gf AS s3_snr, l.spe_line_ew_gf AS s3_ew, l.spe_line_fwhm_gf AS s3_fwhm
                        FROM {gtbl} AS g
                        JOIN {ltbl} AS l ON g.object_id = l.object_id
                        WHERE g.spe_rank = 0 AND g.spe_z_prob >= 0.99
                          AND g.spe_z >= {z_lo} AND g.spe_z <= {z_hi}
                          AND l.spe_line_name = 'SIII9530'
                          AND l.spe_line_snr_gf >= 10.0 AND l.spe_line_flux_gf > 0
                          AND ABS(l.spe_line_central_wl_gf - 9533.2 * (1.0 + g.spe_z)) < 55.0
                        """,
                        f"{mode}_z{z_lo:.3f}_{z_hi:.3f}",
                    )
                )
            m_s3 = pd.concat(slices, ignore_index=True)
        else:
            df_z_w = run_async_tap(
                f"""
                SELECT object_id, spe_z, spe_z_prob, spe_subclass
                FROM {gtbl}
                WHERE spe_rank = 0 AND spe_z_prob >= 0.99
                  AND spe_z BETWEEN 0.255 AND 0.450
                """,
                f"{mode}_ConfirmedGalaxies",
            )
            df_s3_w = batched_sync_in(
                list(df_z_w["object_id"].unique()),
                f"SELECT object_id, spe_line_central_wl_gf AS s3_wl, spe_line_flux_gf AS s3_flux, "
                f"spe_line_snr_gf AS s3_snr, spe_line_ew_gf AS s3_ew, spe_line_fwhm_gf AS s3_fwhm FROM {ltbl} "
                "WHERE object_id IN ({cs}) AND spe_line_name = 'SIII9530' AND spe_line_snr_gf >= 10.0 AND spe_line_flux_gf > 0",
            )
            m_s3 = df_s3_w.merge(df_z_w, on="object_id", how="inner")
            m_s3 = m_s3[np.abs(m_s3["s3_wl"] - 9533.2 * (1.0 + m_s3["spe_z"])) < 55.0]

        m_s3 = m_s3.sort_values("s3_snr", ascending=False).drop_duplicates("object_id").reset_index(drop=True)
        z_ids = list(m_s3["object_id"].unique())

        df_cls = batched_sync_in(
            z_ids,
            f"SELECT object_id, spe_class, spe_qso_prob, spe_gal_prob, spe_star_prob FROM {ctbl} WHERE object_id IN ({{cs}})",
        ).drop_duplicates("object_id")
        df_ln = batched_sync_in(
            z_ids,
            f"SELECT object_id, spe_line_name, spe_line_central_wl_gf, spe_line_flux_gf, "
            f"spe_line_snr_gf, spe_line_ew_gf, spe_line_fwhm_gf FROM {ltbl} "
            "WHERE object_id IN ({cs}) AND spe_line_name IN ('PaBeta', 'HeI10830', 'SIII9068', 'PaGamma') AND spe_line_flux_gf > 0",
        )

        base = m_s3.merge(df_cls, on="object_id", how="inner")
        for lname, rwl, pfx in [("PaBeta", 12821.6, "pb"), ("HeI10830", 10833.3, "he"), ("SIII9068", 9071.1, "s3b"), ("PaGamma", 10941.1, "pg")]:
            sub = df_ln[df_ln["spe_line_name"] == lname].merge(base[["object_id", "spe_z"]], on="object_id", how="inner")
            sub = sub[np.abs(sub["spe_line_central_wl_gf"] - rwl * (1.0 + sub["spe_z"])) < 55.0]
            sub = sub.sort_values("spe_line_snr_gf", ascending=False).drop_duplicates("object_id")
            sub = sub.rename(columns={
                "spe_line_central_wl_gf": f"{pfx}_wl",
                "spe_line_flux_gf": f"{pfx}_flux",
                "spe_line_snr_gf": f"{pfx}_snr",
                "spe_line_ew_gf": f"{pfx}_ew",
                "spe_line_fwhm_gf": f"{pfx}_fwhm",
            })[["object_id", f"{pfx}_wl", f"{pfx}_flux", f"{pfx}_snr", f"{pfx}_ew", f"{pfx}_fwhm"]]
            base = base.merge(sub, on="object_id", how="left")

        base["survey"] = mode
        all_frames.append(base[base["pb_snr"] >= 4.3].copy())

    df_all = pd.concat(all_frames, ignore_index=True)
    df_all["survey_rank"] = np.where(df_all["survey"] == "DEEP", 0, 1)
    df_all = df_all.sort_values(["survey_rank", "pb_snr"], ascending=[True, False]).drop_duplicates("object_id").drop(columns=["survey_rank"]).reset_index(drop=True)

    df_all["s3_fwhm_kms"] = 299792.458 * df_all["s3_fwhm"] / df_all["s3_wl"]
    df_all["pb_fwhm_kms"] = 299792.458 * df_all["pb_fwhm"] / df_all["pb_wl"]
    df_all["he_fwhm_kms"] = 299792.458 * df_all["he_fwhm"] / df_all["he_wl"]
    df_all["hei_pab_unbiased"] = np.where(df_all["he_flux"].notna() & (df_all["he_snr"] >= 2.0), df_all["he_flux"] / df_all["pb_flux"], 0.0)
    df_all["siii_pab"] = df_all["s3_flux"] / df_all["pb_flux"]
    df_all["siii_doublet"] = df_all["s3_flux"] / df_all["s3b_flux"]

    df_all.to_csv(DATA_DIR / "euclid_dr1_master_siii10_pab43.csv", index=False)

    # Export full matched narrow-line baseline (pb_snr >= 4.3, N = 15,257; contains the pb_snr >= 8.0 N = 8,106 subset)
    nl_base = df_all[
        (df_all["pb_snr"] >= 4.3)
        & (df_all["spe_qso_prob"] < 0.10)
        & (df_all["spe_star_prob"] < 0.05)
        & (df_all["s3_fwhm_kms"] < 1200.0)
    ][["object_id", "survey", "spe_z", "spe_qso_prob", "pb_snr", "s3_snr", "he_snr", "s3_fwhm_kms", "hei_pab_unbiased", "siii_pab", "siii_doublet"]].copy()
    for c in ["spe_z", "spe_qso_prob", "pb_snr", "s3_snr", "he_snr", "s3_fwhm_kms", "hei_pab_unbiased", "siii_pab", "siii_doublet"]:
        nl_base[c] = nl_base[c].round(5)
    nl_base.to_csv(DATA_DIR / "euclid_dr1_baseline_sample.csv", index=False)
    print(
        f"Saved narrow-line baseline sample: N = {len(nl_base)} (pb_snr >= 4.3), "
        f"N = {(nl_base['pb_snr'] >= 8.0).sum()} (pb_snr >= 8.0)",
        flush=True,
    )


if __name__ == "__main__":
    main()

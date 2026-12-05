"""Verified TAP and VO archive clients with local SHA-256 disk caching.

Configured exclusively against verified reliable endpoints:
  - ESA Gaia Archive TAP:      https://gea.esac.esa.int/tap-server/tap/sync
  - Harvard CfA SIMBAD TAP:    https://simbad.cfa.harvard.edu/simbad/sim-tap/sync
  - Gaia@AIP Async TAP:        https://gaia.aip.de/tap
  - ARI Heidelberg Gaia TAP:   https://gaia.ari.uni-heidelberg.de/tap
  - NASA HEASARC Xamin TAP:    https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync
"""
import hashlib
import json
import time
from pathlib import Path

import pandas as pd
import pyvo
import requests

GAIA_TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_CFA_TAP_SYNC = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
HEASARC_TAP_SYNC = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
GAIA_AIP_TAP = "https://gaia.aip.de/tap"
GAIA_ARI_TAP = "https://gaia.ari.uni-heidelberg.de/tap"


def tap_df(
    adql: str,
    endpoint: str = GAIA_TAP_SYNC,
    cache_dir: Path | None = Path("data/cache"),
    timeout: int = 150,
    use_cache: bool = True,
    retries: int = 3,
) -> pd.DataFrame:
    """Execute a synchronous ADQL query returning JSON and parse into a DataFrame."""
    cache_file = None
    if use_cache and cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        key = hashlib.sha256(f"{endpoint}::{adql}".encode("utf-8")).hexdigest()[:20]
        cache_file = cache_dir / f"tap_{key}.json"
        if cache_file.exists():
            raw = json.loads(cache_file.read_text(encoding="utf-8"))
            cols = [m["name"] for m in raw["metadata"]]
            return pd.DataFrame(raw["data"], columns=cols)

    last_err = None
    for attempt in range(retries):
        try:
            resp = requests.post(
                endpoint,
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "json",
                    "QUERY": adql,
                },
                headers={"User-Agent": "GaiaDR4-Sub6Msun-CompactObjects/1.0"},
                timeout=timeout,
            )
            if resp.status_code != 200:
                raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:500]}")
            body = resp.text
            raw = json.loads(body)
            if cache_file is not None:
                cache_file.write_text(body, encoding="utf-8")
            cols = [m["name"] for m in raw["metadata"]]
            return pd.DataFrame(raw["data"], columns=cols)
        except Exception as exc:
            last_err = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"TAP query failed after {retries} attempts: {last_err}") from last_err


def aip_async_df(adql: str, timeout: int = 180) -> pd.DataFrame:
    """Submit an asynchronous ADQL job to Gaia@AIP for epoch-level RVS / transit tables."""
    svc = pyvo.dal.TAPService(GAIA_AIP_TAP)
    job = svc.submit_job(adql)
    job.run()
    job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=timeout)
    if job.phase != "COMPLETED":
        raise RuntimeError(f"Gaia@AIP async job ended in phase {job.phase}: {adql[:200]}")
    df = job.fetch_result().to_table().to_pandas()
    for col in df.columns:
        if df[col].dtype == object:
            df[col] = df[col].apply(
                lambda x: x.decode("utf-8", errors="replace") if isinstance(x, bytes) else x
            )
    return df

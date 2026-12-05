"""Step 2b: flag candidates already known from Gaia DR3.

  * in_dr3_nss: the DR3 counterpart (gaiadr4.dr3_neighbourhood, probable_match) has a DR3
    nss_two_body_orbit solution (queried separately; cross-schema joins are refused by the archive).
  * in_elbadry2024: DR3 id listed in El-Badry et al. (2024, arXiv:2405.00089), extracted from the
    manuscript source (catalogs/literature_elbadry2024_dr3_ids.json).
  * in_dpac_bh_catalog: listed in gaiadr4.bh_two_body_orbit.
Updates catalogs/gaia_dr4_vetted_candidates.csv in place.
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

ROOT = Path(__file__).resolve().parent.parent
CAT = ROOT / "catalogs"
svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")


def main():
    c = pd.read_csv(CAT / "gaia_dr4_vetted_candidates.csv")
    ids = c["dr3_source_id"].dropna().astype("int64").unique()
    job = svc.submit_job("SELECT u.source_id FROM TAP_UPLOAD.u AS u JOIN gaiadr3.nss_two_body_orbit AS t ON u.source_id = t.source_id",
                         uploads={"u": Table({"source_id": ids})})
    job.run()
    while job.phase in ("QUEUED", "EXECUTING", "PENDING"):
        time.sleep(2)
    job.raise_if_error()
    in_nss = set(job.fetch_result().to_table().to_pandas()["source_id"])
    eb = set(json.load(open(CAT / "literature_elbadry2024_dr3_ids.json")))
    dr3 = c["dr3_source_id"].astype("Int64")
    c["in_dr3_nss"] = dr3.isin(in_nss).fillna(False).astype(bool)
    c["in_elbadry2024"] = dr3.isin(eb).fillna(False).astype(bool)
    bh = svc.run_sync("SELECT source_id FROM gaiadr4.bh_two_body_orbit").to_table().to_pandas()
    c["in_dpac_bh_catalog"] = c["source_id"].isin(set(bh["source_id"]))
    c.to_csv(CAT / "gaia_dr4_vetted_candidates.csv", index=False)
    t1 = c["tier"].str.startswith("Tier-1")
    print(f"in DR3 NSS: {c['in_dr3_nss'].sum()} (Tier-1: {(c['in_dr3_nss'] & t1).sum()}); "
          f"in El-Badry+2024: {c['in_elbadry2024'].sum()} (Tier-1: {(c['in_elbadry2024'] & t1).sum()}); "
          f"DPAC DR4 black holes recovered: {c['in_dpac_bh_catalog'].sum()} (Tier-1: {(c['in_dpac_bh_catalog'] & t1).sum()}) of {len(bh)}")
    new_t1 = t1 & ~c["in_dpac_bh_catalog"] & ~c["in_elbadry2024"]
    print(f"Tier-1 not in DPAC BH list or El-Badry+2024: {new_t1.sum()} "
          f"({(new_t1 & (c['m2_p16'] > 2.15)).sum()} with M2_p16 > 2.15; {(new_t1 & c['in_dr3_nss']).sum()} already had a DR3 NSS orbit)")


if __name__ == "__main__":
    main()

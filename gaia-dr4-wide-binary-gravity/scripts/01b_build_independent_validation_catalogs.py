"""
Build independent validation catalogs complementing the primary d <= 200 pc
Gaia DR4 wide-binary gravity dataset (01_build_wide_binary_gravity_catalogs.py):

  1. Disjoint 200 < d <= 400 pc out-of-sample MSMS shell (El-Badry+2021
     J/MNRAS/506/2269 with Plx1 in [2.5, 5.0), RPlx >= 50, R_chance < 0.01,
     strictly 0 star overlap with d <= 200 pc) cross-matched against Gaia DR4
     gaia_source, dr3_neighbourhood, and all 8 NSS multiplicity tables:
       - data/disjoint_200_400pc_dr4_gold.csv
       - data/disjoint_200_400pc_dr3_audit_2_30kau.csv
       - data/disjoint_200_400pc_triple_template.csv
  2. Decoupled 25-year Hipparcos-Gaia Catalog of Accelerations (Brandt 2021
     J/ApJS/254/42 x Kervella+2022 J/A+A/657/A7) from-scratch wide binaries
     cross-matched against Gaia DR4 astrometry and NSS flags:
       - data/hgca_25yr_decoupled_dr4_audit.csv
  3. Ground-based high-resolution echelle spectroscopic 3D benchmarks —
     C3PO (VLT/Magellan, Saad & Ting 2025/2026) and Chae (2026) 36-system
     HARPS/APOGEE/LCO/MAROON-X catalog — audited against Gaia DR4 NSS and
     checked for sign-verified multi-epoch RV shifts:
       - data/spectroscopic_c3po_chae2026_dr4_audit.csv
  4. Enriches primary data/dr4_gold_wide_binaries.csv with Gaia DR4 sky
     coordinates (ra, dec, b) and gaiadr4.ap_rvs [Fe/H] metallicities needed
     for the metallicity-split, prior-free Joint 2D, and EFE quadrupole tests.
"""

from __future__ import annotations

import concurrent.futures
import importlib.util
import io
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.interpolate import interp1d
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

spec1 = importlib.util.spec_from_file_location(
    "build_primary", str(ROOT / "scripts" / "01_build_wide_binary_gravity_catalogs.py")
)
mod1 = importlib.util.module_from_spec(spec1)
spec1.loader.exec_module(mod1)


def load_frozen_rpo_scale() -> float:
    rpo = pd.read_csv(DATA_DIR / "rpo_mass_calibration.csv")
    return float(rpo["mass_ratio_dyn_to_base"].median())


def enrich_primary_gold_with_coords_and_feh() -> None:
    """Add ra_1, dec_1, ra_2, dec_2, b_1, feh_pair to data/dr4_gold_wide_binaries.csv."""
    gold_path = DATA_DIR / "dr4_gold_wide_binaries.csv"
    dr4 = pd.read_csv(gold_path, dtype={"Source1": str, "Source2": str})
    needed = {"ra_1", "dec_1", "ra_2", "dec_2", "b_1", "feh_pair"}
    if needed.issubset(dr4.columns):
        print("[enrich_primary] dr4_gold_wide_binaries.csv already enriched", flush=True)
        return

    sids = sorted(set(dr4["Source1"]) | set(dr4["Source2"]))
    batches = [sids[i : i + 1500] for i in range(0, len(sids), 1500)]
    print(f"[enrich_primary] Fetching DR4 coords & ap_rvs [Fe/H] for {len(sids)} stars...", flush=True)

    def fetch_b(ib: tuple[int, list[str]]) -> pd.DataFrame:
        idx, batch = ib
        ids = ",".join(batch)
        df1 = mod1.async_vot(
            f"SELECT source_id, ra, dec, b FROM gaiadr4.gaia_source WHERE source_id IN ({ids})",
            f"enr_c_{idx + 1}",
            maxrec=10000,
            verbose=False,
        )
        df2 = mod1.async_vot(
            f"SELECT source_id, mh_gspspec, mh_gspspec_calib FROM gaiadr4.ap_rvs WHERE source_id IN ({ids})",
            f"enr_f_{idx + 1}",
            maxrec=10000,
            verbose=False,
        )
        return df1.merge(df2, on="source_id", how="left")

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        g_all = pd.concat(list(pool.map(fetch_b, enumerate(batches))), ignore_index=True).drop_duplicates("source_id")

    m = dr4.merge(
        g_all[["source_id", "ra", "dec", "b", "mh_gspspec", "mh_gspspec_calib"]].add_suffix("_1"),
        left_on="Source1",
        right_on="source_id_1",
        how="left",
    ).merge(
        g_all[["source_id", "ra", "dec", "mh_gspspec", "mh_gspspec_calib"]].add_suffix("_2"),
        left_on="Source2",
        right_on="source_id_2",
        how="left",
    )
    f1 = m["mh_gspspec_calib_1"].fillna(m["mh_gspspec_1"])
    f2 = m["mh_gspspec_calib_2"].fillna(m["mh_gspspec_2"])
    m["feh_pair"] = np.where(f1.notna() & f2.notna(), 0.5 * (f1 + f2), f1.fillna(f2))

    keep = [c for c in dr4.columns if c not in needed] + ["ra_1", "dec_1", "ra_2", "dec_2", "b_1", "feh_pair"]
    m[keep].to_csv(gold_path, index=False, encoding="utf-8")
    print(f"[enrich_primary] Updated {gold_path} (N={len(m)}, [Fe/H] coverage={m['feh_pair'].notna().sum()})", flush=True)


def build_disjoint_200_400pc(rpo_scale: float) -> None:
    """Build 100% disjoint 200 < d <= 400 pc Gaia DR4 replication catalogs."""
    t0 = time.time()
    m_fn_dr4 = interp1d(
        mod1.MG_GRID, rpo_scale * mod1.M_BASE_GRID, kind="cubic", bounds_error=False, fill_value="extrapolate"
    )
    params = {
        "-source": "J/MNRAS/506/2269",
        "-out": (
            "Source1,Source2,RA_ICRS,DE_ICRS,RA2deg,DE2deg,"
            "Plx1,Plx2,e_Plx1,e_Plx2,RPlx1,RPlx2,"
            "pmRA1,pmRA2,e_pmRA1,e_pmRA2,pmDE1,pmDE2,e_pmDE1,e_pmDE2,"
            "RUWE1,RUWE2,Gmag1,Gmag2,BP-RP1,BP-RP2,theta,sepAU,BinType,R"
        ),
        "Plx1": "2.5..4.999999",
        "RPlx1": ">=50",
        "RPlx2": ">=50",
        "sepAU": "200..30000",
        "BinType": "MSMS",
        "R": "<0.01",
        "-out.max": "200000",
    }
    resp = requests.post(VIZIER_URL, data=params, timeout=180)
    resp.raise_for_status()
    lines = [ln for ln in resp.text.splitlines() if ln.strip() and not ln.startswith("#")]
    eb = pd.read_csv(
        io.StringIO("\n".join([lines[0]] + lines[3:])),
        sep="\t",
        dtype={"Source1": str, "Source2": str},
        low_memory=False,
    )
    eb["Source1"] = eb["Source1"].str.strip()
    eb["Source2"] = eb["Source2"].str.strip()
    eb = eb[eb["Source1"].str.isdigit() & eb["Source2"].str.isdigit()].copy()
    for col in eb.columns:
        if col not in ("Source1", "Source2", "BinType"):
            eb[col] = pd.to_numeric(eb[col], errors="coerce")
    eb = eb[eb["Plx1"] < 5.0].copy()
    all_ids = pd.concat([eb["Source1"], eb["Source2"]])
    dup_ids = set(all_ids[all_ids.duplicated()].values)
    eb = eb[(~eb["Source1"].isin(dup_ids)) & (~eb["Source2"].isin(dup_ids))].reset_index(drop=True)

    # Guarantee strictly 0 star overlap with primary d <= 200 pc catalogs
    orig_gold = pd.read_csv(DATA_DIR / "dr4_gold_wide_binaries.csv", dtype=str)
    orig_audit = pd.read_csv(DATA_DIR / "dr3_low_accel_forensic_audit.csv", dtype=str)
    orig_ids = set(orig_gold["Source1"]) | set(orig_gold["Source2"]) | set(orig_audit["Source1"]) | set(orig_audit["Source2"])
    eb = eb[(~eb["Source1"].isin(orig_ids)) & (~eb["Source2"].isin(orig_ids))].reset_index(drop=True)
    print(f"[disjoint_200_400pc] {len(eb)} strictly disjoint isolated MSMS pairs", flush=True)

    all_sids = sorted(set(eb["Source1"]) | set(eb["Source2"]))
    batches = [all_sids[i : i + 1600] for i in range(0, len(all_sids), 1600)]

    def fetch_g4(ib: tuple[int, list[str]]) -> pd.DataFrame:
        idx, batch = ib
        q = (
            "SELECT source_id, ra, dec, l, b, parallax, parallax_error, "
            "pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp, ruwe, "
            "ipd_frac_multi_peak, radial_velocity, radial_velocity_error, "
            "rv_renormalised_gof, rv_assumed_sb2 "
            f"FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(batch)})"
        )
        return mod1.async_vot(q, f"d2_g4_{idx + 1}", maxrec=200000, verbose=False)

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        g4 = pd.concat(list(pool.map(fetch_g4, enumerate(batches))), ignore_index=True).drop_duplicates("source_id")

    matched_set = set(g4["source_id"])
    missing = [s for s in all_sids if s not in matched_set]
    split_set: set[str] = set()
    if missing:
        nb_frames = [
            mod1.async_vot(
                f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({','.join(missing[k : k + 1200])})",
                f"d2_nb_{k // 1200 + 1}",
                maxrec=200000,
                verbose=False,
            )
            for k in range(0, len(missing), 1200)
        ]
        cnts = pd.concat(nb_frames, ignore_index=True).groupby("dr3_source_id").size()
        split_set = set(cnts[cnts >= 2].index)

    all_set = set(all_sids)
    nss_jobs = [
        ("TBO_AST", "SELECT source_id FROM gaiadr4.nss_two_body_orbit WHERE parallax BETWEEN 1.8 AND 6.0"),
        ("TBO_SB", "SELECT source_id FROM gaiadr4.nss_two_body_orbit WHERE parallax IS NULL"),
        ("TBO_S", "SELECT source_id FROM gaiadr4.nss_two_body_orbit_supp WHERE parallax BETWEEN 1.8 AND 6.0 OR parallax IS NULL"),
        ("ACC", "SELECT source_id FROM gaiadr4.nss_acceleration_astro WHERE parallax BETWEEN 1.8 AND 6.0"),
        ("ACC_S", "SELECT source_id FROM gaiadr4.nss_acceleration_astro_supp WHERE parallax BETWEEN 1.8 AND 6.0"),
        ("NLS", "SELECT source_id FROM gaiadr4.nss_non_linear_spectro"),
        ("RP", "SELECT source_id, source_id_secondary FROM gaiadr4.nss_resolved_pair WHERE parallax BETWEEN 1.8 AND 6.0"),
        ("RPS", "SELECT source_id, source_id_secondary FROM gaiadr4.nss_resolved_pair_supp WHERE parallax BETWEEN 1.8 AND 6.0"),
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        nss_res = dict(pool.map(lambda it: (it[0], mod1.async_vot(it[1], it[0], maxrec=2000000, verbose=False)), nss_jobs))

    tbo_set = (set(nss_res["TBO_AST"]["source_id"]) | set(nss_res["TBO_SB"]["source_id"]) | set(nss_res["TBO_S"]["source_id"])) & all_set
    acc_set = (set(nss_res["ACC"]["source_id"]) | set(nss_res["ACC_S"]["source_id"])) & all_set
    nls_set = set(nss_res["NLS"]["source_id"]) & all_set
    rp_partners: dict[str, set[str]] = defaultdict(set)
    for a, b in zip(
        pd.concat([nss_res["RP"], nss_res["RPS"]])["source_id"].values,
        pd.concat([nss_res["RP"], nss_res["RPS"]])["source_id_secondary"].values,
    ):
        if a in all_set or b in all_set:
            rp_partners[a].add(b)
            rp_partners[b].add(a)

    g4["in_tbo"] = g4["source_id"].isin(tbo_set)
    g4["in_acc"] = g4["source_id"].isin(acc_set)
    g4["in_nls"] = g4["source_id"].isin(nls_set)

    clean_cmd = g4[(g4["ruwe"] < 1.10) & (~g4["in_tbo"]) & (~g4["in_acc"]) & g4["bp_rp"].between(0.45, 3.0)].copy()
    clean_cmd["mg"] = clean_cmd["phot_g_mean_mag"] + 5.0 * np.log10(clean_cmd["parallax"] / 100.0)
    bb = np.linspace(0.45, 3.0, 52)
    bm = 0.5 * (bb[:-1] + bb[1:])
    cmd_fn = interp1d(
        bm,
        [clean_cmd.loc[clean_cmd["bp_rp"].between(bb[i], bb[i + 1]), "mg"].median() for i in range(len(bm))],
        bounds_error=False,
        fill_value="extrapolate",
    )

    m = eb.merge(g4.add_suffix("_1"), left_on="Source1", right_on="source_id_1", how="left")
    m = m.merge(g4.add_suffix("_2"), left_on="Source2", right_on="source_id_2", how="left")
    m["mg_dr3_1"] = m["Gmag1"] + 5.0 * np.log10(m["Plx1"] / 100.0)
    m["mg_dr3_2"] = m["Gmag2"] + 5.0 * np.log10(m["Plx2"] / 100.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        m["mg_dr4_1"] = m["phot_g_mean_mag_1"] + 5.0 * np.log10(m["parallax_1"] / 100.0)
        m["mg_dr4_2"] = m["phot_g_mean_mag_2"] + 5.0 * np.log10(m["parallax_2"] / 100.0)
    m["dmg1"] = m["mg_dr4_1"] - cmd_fn(m["bp_rp_1"].values)
    m["dmg2"] = m["mg_dr4_2"] - cmd_fn(m["bp_rp_2"].values)

    with np.errstate(invalid="ignore", divide="ignore"):
        _, m["s_au_3"], m["mtot_3"], m["vt3"], m["vt3_err"], m["gn_a0_3"], m["grv3"], m["has_rv"] = (
            mod1.compute_perspective_kinematics(m, m_fn_dr4, "dr3")
        )
        m["s_arc_4"], m["s_au_4"], m["mtot_4"], m["vt4"], m["vt4_err"], m["gn_a0_4"], m["grv4"], _ = (
            mod1.compute_perspective_kinematics(m, m_fn_dr4, "dr4")
        )

    m["split_dr4"] = m["Source1"].isin(split_set) | m["Source2"].isin(split_set)
    m["in_rp_triple"] = np.array(
        [bool((rp_partners[s1] - {s2}) or (rp_partners[s2] - {s1})) for s1, s2 in zip(m["Source1"], m["Source2"])],
        dtype=bool,
    )
    m["in_tbo_pair"] = (m["in_tbo_1"] == True) | (m["in_tbo_2"] == True)  # noqa: E712
    m["in_acc_pair"] = (m["in_acc_1"] == True) | (m["in_acc_2"] == True)  # noqa: E712
    m["in_nls_pair"] = (m["in_nls_1"] == True) | (m["in_nls_2"] == True)  # noqa: E712
    m["dr4_ruwe_gt125"] = (m["ruwe_1"] >= 1.25) | (m["ruwe_2"] >= 1.25)
    m["dr4_rv_var"] = (
        (m["rv_renormalised_gof_1"].fillna(0) > 4.0)
        | (m["rv_renormalised_gof_2"].fillna(0) > 4.0)
        | (m["rv_assumed_sb2_1"] == True)  # noqa: E712
        | (m["rv_assumed_sb2_2"] == True)  # noqa: E712
    )
    m["dr4_ipd_mult"] = (m["ipd_frac_multi_peak_1"].fillna(0) > 2) | (m["ipd_frac_multi_peak_2"].fillna(0) > 2)
    m["unmasked_dr4"] = (
        m["split_dr4"] | m["in_rp_triple"] | m["in_tbo_pair"] | m["in_acc_pair"]
        | m["in_nls_pair"] | m["dr4_ruwe_gt125"] | m["dr4_rv_var"] | m["dr4_ipd_mult"]
    )

    both_rv = (
        m["radial_velocity_1"].notna() & m["radial_velocity_2"].notna()
        & (np.abs(m["radial_velocity_1"]) < 500.0) & (np.abs(m["radial_velocity_2"]) < 500.0)
    )
    rv_ok = (~both_rv) | (np.abs(m["radial_velocity_1"] - m["radial_velocity_2"]) < 4.5)
    m["both_rv_3p5"] = both_rv & (np.abs(m["radial_velocity_1"] - m["radial_velocity_2"]) < 3.5)
    cmd_ok = m["dmg1"].between(-0.35, 0.35) & m["dmg2"].between(-0.35, 0.35)
    ms_cut3 = m["mg_dr3_1"].between(4.0, 10.5) & m["mg_dr3_2"].between(4.0, 10.5) & (m["theta"] >= 2.0 / 3600.0)
    ms_cut4 = m["mg_dr4_1"].between(4.0, 10.5) & m["mg_dr4_2"].between(4.0, 10.5) & (m["s_arc_4"] >= 2.0)

    dr3_230 = m[
        ms_cut3 & (m["RUWE1"] < 1.20) & (m["RUWE2"] < 1.20) & (m["vt3_err"] < 0.10)
        & m["vt3"].between(0.0, 2.5) & m["s_au_3"].between(2000.0, 30000.0)
    ][["Source1", "Source2", "Plx1", "Gmag1", "Gmag2", "s_au_3", "vt3", "vt3_err", "vt4", "vt4_err", "unmasked_dr4"]].sort_values(["s_au_3", "Source1"])
    dr3_230.to_csv(DATA_DIR / "disjoint_200_400pc_dr3_audit_2_30kau.csv", index=False, encoding="utf-8")

    gold = m[
        ms_cut4 & (~m["unmasked_dr4"]) & (m["ruwe_1"] < 1.15) & (m["ruwe_2"] < 1.15)
        & cmd_ok & rv_ok & m["has_rv"] & (m["vt4_err"] < 0.05) & m["vt4"].between(0.0, 2.5)
    ][[
        "Source1", "Source2", "ra_1", "dec_1", "ra_2", "dec_2", "b_1",
        "parallax_1", "parallax_2", "ruwe_1", "ruwe_2", "mg_dr4_1", "mg_dr4_2",
        "dmg1", "dmg2", "s_arc_4", "s_au_4", "mtot_4", "vt4", "vt4_err",
        "gn_a0_4", "grv4", "both_rv_3p5", "R",
    ]].sort_values(["s_au_4", "Source1"])
    gold.to_csv(DATA_DIR / "disjoint_200_400pc_dr4_gold.csv", index=False, encoding="utf-8")

    trip = m[
        ms_cut4 & m["unmasked_dr4"] & (m["RUWE1"] < 1.4) & (m["RUWE2"] < 1.4)
        & m["s_au_4"].between(2000.0, 30000.0) & m["vt4"].between(0.0, 2.4)
    ][["Source1", "Source2", "s_au_4", "mtot_4", "vt4", "vt4_err", "gn_a0_4", "grv4"]].sort_values(["s_au_4", "Source1"])
    trip.to_csv(DATA_DIR / "disjoint_200_400pc_triple_template.csv", index=False, encoding="utf-8")
    print(f"[disjoint_200_400pc] Saved Gold N={len(gold)}, Audit 2-30kAU N={len(dr3_230)}, Triples N={len(trip)} in {time.time()-t0:.1f}s", flush=True)


def build_hgca_25yr_decoupled_audit(rpo_scale: float) -> None:
    """Build from-scratch 25-yr Hipparcos-Gaia HGCA wide binaries cross-matched with Gaia DR4."""
    def pull_viz(src: str, cols: str) -> pd.DataFrame:
        r = requests.post(VIZIER_URL, data={"-source": src, "-out": cols, "-out.max": "200000"}, timeout=120)
        r.raise_for_status()
        lines = [l for l in r.text.splitlines() if l.strip() and not l.startswith("#")]
        df = pd.read_csv(io.StringIO("\n".join([lines[0]] + lines[3:])), sep="\t", dtype=str, low_memory=False)
        df.columns = [c.strip() for c in df.columns]
        return df[df["HIP"].str.strip().str.isdigit()].copy()

    hgca = pull_viz("J/ApJS/254/42/catalog", "HIP,Gaia,chi2,pmRAhg,pmDEhg,e_pmRAhg,e_pmDEhg")
    kv = pull_viz("J/A+A/657/A7/tablea1", "HIP,RAdeg,DEdeg,Gmag,PlxG3,e_PlxG3,RUWE,RV,snrPMaH2EG3a")
    for c in ["chi2", "pmRAhg", "pmDEhg", "e_pmRAhg", "e_pmDEhg"]:
        hgca[c] = pd.to_numeric(hgca[c], errors="coerce")
    for c in ["RAdeg", "DEdeg", "Gmag", "PlxG3", "e_PlxG3", "RUWE", "RV", "snrPMaH2EG3a"]:
        kv[c] = pd.to_numeric(kv[c], errors="coerce")
    hgca["HIP"] = hgca["HIP"].str.strip()
    hgca["Gaia"] = hgca["Gaia"].str.strip()
    kv["HIP"] = kv["HIP"].str.strip()

    df = hgca.merge(kv, on="HIP", how="inner")
    df = df[
        df["RAdeg"].notna() & df["DEdeg"].notna() & df["PlxG3"].notna() & df["e_PlxG3"].notna()
        & (df["PlxG3"] >= 4.0) & (df["PlxG3"] / df["e_PlxG3"] >= 30)
        & df["pmRAhg"].notna() & df["pmDEhg"].notna() & df["Gmag"].notna()
    ].reset_index(drop=True)

    a, d = np.deg2rad(df["RAdeg"].values), np.deg2rad(df["DEdeg"].values)
    u = np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    pairs = cKDTree(u * (1000.0 / df["PlxG3"].values)[:, None]).query_pairs(r=2.5, output_type="ndarray")
    i1, i2 = pairs[:, 0], pairs[:, 1]
    p1, pe1 = df["PlxG3"].values[i1], df["e_PlxG3"].values[i1]
    p2, pe2 = df["PlxG3"].values[i2], df["e_PlxG3"].values[i2]
    sig_p = np.sqrt(pe1**2 + pe2**2 + ((0.5 * (p1 + p2)) ** 2 * 0.0003) ** 2)
    s_arc = np.rad2deg(np.arccos(np.clip(np.sum(u[i1] * u[i2], axis=1), -1, 1))) * 3600.0
    plx_sys = (p1 / pe1**2 + p2 / pe2**2) / (1 / pe1**2 + 1 / pe2**2)
    d_sys = 1000.0 / plx_sys
    s_au = s_arc * d_sys
    k_vel = 4.74047 * (d_sys / 1000.0)
    dv_raw = k_vel * np.hypot(df["pmRAhg"].values[i2] - df["pmRAhg"].values[i1], df["pmDEhg"].values[i2] - df["pmDEhg"].values[i1])
    ok = (np.abs(p1 - p2) <= 3.0 * sig_p) & (s_arc >= 2.0) & (s_au >= 2000.0) & (s_au <= 30000.0) & (dv_raw < 6.0)
    i1, i2 = i1[ok], i2[ok]
    cnt = np.bincount(np.concatenate([i1, i2]), minlength=len(df))
    iso = (cnt[i1] == 1) & (cnt[i2] == 1)
    i1, i2 = i1[iso], i2[iso]

    sids = sorted({s for s in np.concatenate([df["Gaia"].values[i1], df["Gaia"].values[i2]]) if str(s).isdigit()})
    id_str = ",".join(sids)
    g4 = mod1.async_vot(
        f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        f"phot_g_mean_mag, ruwe, ipd_frac_multi_peak, radial_velocity, radial_velocity_error, "
        f"rv_renormalised_gof, rv_assumed_sb2 FROM gaiadr4.gaia_source WHERE source_id IN ({id_str})",
        "hg_g4",
        verbose=False,
    )
    nss_bad: set[str] = set()
    for tbl in (
        "gaiadr4.nss_two_body_orbit",
        "gaiadr4.nss_two_body_orbit_supp",
        "gaiadr4.nss_acceleration_astro",
        "gaiadr4.nss_acceleration_astro_supp",
    ):
        nss_bad |= set(mod1.async_vot(f"SELECT source_id FROM {tbl} WHERE source_id IN ({id_str})", "hg_nss", verbose=False)["source_id"])

    p_df = pd.DataFrame({
        "HIP1": df["HIP"].values[i1],
        "HIP2": df["HIP"].values[i2],
        "Source1": df["Gaia"].values[i1],
        "Source2": df["Gaia"].values[i2],
        "chi2_1": df["chi2"].values[i1],
        "chi2_2": df["chi2"].values[i2],
        "snr_pma_1": df["snrPMaH2EG3a"].values[i1],
        "snr_pma_2": df["snrPMaH2EG3a"].values[i2],
    })
    p_df = p_df.merge(g4.add_suffix("_1"), left_on="Source1", right_on="source_id_1", how="inner")
    p_df = p_df.merge(g4.add_suffix("_2"), left_on="Source2", right_on="source_id_2", how="inner")
    p_df = p_df[p_df["parallax_1"].notna() & p_df["parallax_2"].notna() & p_df["pmra_1"].notna() & p_df["pmra_2"].notna()].copy()

    mg_ext = np.array([1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.4, 4.83, 5.2, 5.6, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0, 10.5, 11.0])
    m_ext = np.array([2.25, 1.95, 1.72, 1.55, 1.40, 1.27, 1.13, 1.04, 1.00, 0.92, 0.85, 0.79, 0.72, 0.66, 0.61, 0.56, 0.51, 0.46, 0.41, 0.35, 0.29, 0.24]) * rpo_scale
    m_fn = interp1d(mg_ext, m_ext, kind="cubic", bounds_error=False, fill_value="extrapolate")
    p_df["mg_dr4_1"] = p_df["phot_g_mean_mag_1"] + 5.0 * np.log10(p_df["parallax_1"] / 100.0)
    p_df["mg_dr4_2"] = p_df["phot_g_mean_mag_2"] + 5.0 * np.log10(p_df["parallax_2"] / 100.0)
    _, p_df["s_au_4"], p_df["mtot_4"], p_df["vt4"], p_df["vt4_err"], p_df["gn_a0_4"], _, _ = (
        mod1.compute_perspective_kinematics(p_df, m_fn, "dr4")
    )
    p_df["hg_acc"] = (p_df["chi2_1"] > 11.83) | (p_df["chi2_2"] > 11.83) | (p_df["snr_pma_1"] > 3.0) | (p_df["snr_pma_2"] > 3.0)
    p_df["dr4_flag"] = (
        p_df["Source1"].isin(nss_bad) | p_df["Source2"].isin(nss_bad)
        | (p_df["ruwe_1"] >= 1.25) | (p_df["ruwe_2"] >= 1.25)
        | (p_df["ipd_frac_multi_peak_1"].fillna(0) > 2) | (p_df["ipd_frac_multi_peak_2"].fillna(0) > 2)
        | (p_df["rv_renormalised_gof_1"].fillna(0) > 4.0) | (p_df["rv_renormalised_gof_2"].fillna(0) > 4.0)
        | (p_df["rv_assumed_sb2_1"] == True) | (p_df["rv_assumed_sb2_2"] == True)  # noqa: E712
    )
    out = p_df[
        p_df["mg_dr4_1"].between(1.5, 10.5) & p_df["mg_dr4_2"].between(1.5, 10.5)
        & p_df["s_au_4"].between(2000.0, 30000.0) & p_df["vt4"].between(0.0, 3.0)
    ][["HIP1", "HIP2", "Source1", "Source2", "s_au_4", "mtot_4", "gn_a0_4", "vt4", "vt4_err", "chi2_1", "chi2_2", "snr_pma_1", "snr_pma_2", "hg_acc", "dr4_flag"]].sort_values(["s_au_4", "Source1"])
    out.to_csv(DATA_DIR / "hgca_25yr_decoupled_dr4_audit.csv", index=False, encoding="utf-8")
    print(f"[hgca_25yr] Saved {len(out)} decoupled Hipparcos-Gaia DR4 wide binaries (DR4-clean N={(~out['dr4_flag']).sum()})", flush=True)


def build_spectroscopic_c3po_chae_audit() -> None:
    """Download public C3PO (Saad & Ting 2026) and Chae (2026) benchmarks and audit against Gaia DR4."""
    c3po = pd.read_csv(
        "https://raw.githubusercontent.com/seratsaad/wb3d-mond/main/data/c3po_wide_binaries.csv",
        dtype={"gaia_a": str, "gaia_b": str},
    )
    c3po_b = pd.read_csv(
        "https://raw.githubusercontent.com/seratsaad/wb3d-mond/main/data/bound_sample_vtilde.csv",
        dtype={"gaia_a": str, "gaia_b": str},
    )
    chae_g = pd.read_csv(
        "https://raw.githubusercontent.com/seratsaad/wb3d-gamma/main/data/chae_2026_gaia.csv",
        dtype={"gaia_a": str, "gaia_b": str},
    )
    chae_d = pd.read_csv(
        "https://raw.githubusercontent.com/seratsaad/wb3d-gamma/main/data/chae_2026_data.csv",
        dtype={"gaia_a": str, "gaia_b": str},
    )
    c3po = c3po.merge(c3po_b[["gaia_a", "gaia_b", "vtilde", "bound"]], on=["gaia_a", "gaia_b"], how="left")
    chae = chae_g.merge(chae_d[["chae_id", "mass_a", "mass_b"]], on="chae_id", how="left")
    chae["mass_total_pub"] = chae["mass_a"] + chae["mass_b"]

    all_sids = sorted(set(c3po["gaia_a"]) | set(c3po["gaia_b"]) | set(chae["gaia_a"]) | set(chae["gaia_b"]))
    id_str = ",".join(all_sids)
    g4 = mod1.async_vot(
        f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, "
        f"ruwe, ipd_frac_multi_peak, radial_velocity, radial_velocity_error, rv_renormalised_gof, rv_assumed_sb2 "
        f"FROM gaiadr4.gaia_source WHERE source_id IN ({id_str})",
        "spec_g4",
        verbose=False,
    )
    nss_details: dict[str, list[str]] = defaultdict(list)
    for tag, q in [
        ("TBO", f"SELECT source_id, period FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({id_str})"),
        ("TBO_S", f"SELECT source_id, period FROM gaiadr4.nss_two_body_orbit_supp WHERE source_id IN ({id_str})"),
        ("ACC", f"SELECT source_id FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({id_str})"),
        ("ACC_S", f"SELECT source_id FROM gaiadr4.nss_acceleration_astro_supp WHERE source_id IN ({id_str})"),
        ("NLS", f"SELECT source_id FROM gaiadr4.nss_non_linear_spectro WHERE source_id IN ({id_str})"),
    ]:
        df_n = mod1.async_vot(q, f"spec_{tag}", verbose=False)
        for _, row in df_n.iterrows():
            per = row.get("period", np.nan)
            nss_details[str(row["source_id"])].append(tag + (f"(P={float(per):.0f}d)" if pd.notna(per) else ""))

    rp_partners: dict[str, set[str]] = defaultdict(set)
    for tbl in ("gaiadr4.nss_resolved_pair", "gaiadr4.nss_resolved_pair_supp"):
        df_rp = mod1.async_vot(
            f"SELECT source_id, source_id_secondary FROM {tbl} WHERE source_id IN ({id_str}) OR source_id_secondary IN ({id_str})",
            "spec_rp",
            verbose=False,
        )
        for a, b in zip(df_rp["source_id"].values, df_rp["source_id_secondary"].values):
            rp_partners[a].add(b)
            rp_partners[b].add(a)

    rows = []
    for ds_name, df_src, mass_col in [("C3PO", c3po, "mass_total_flame"), ("Chae2026", chae, "mass_total_pub")]:
        m = df_src.merge(g4.add_suffix("_1"), left_on="gaia_a", right_on="source_id_1", how="left")
        m = m.merge(g4.add_suffix("_2"), left_on="gaia_b", right_on="source_id_2", how="left")
        for _, r in m.iterrows():
            s1, s2 = r["gaia_a"], r["gaia_b"]
            fl = []
            if s1 in nss_details: fl.append("A:" + ";".join(nss_details[s1]))
            if s2 in nss_details: fl.append("B:" + ";".join(nss_details[s2]))
            if rp_partners[s1] - {s2}: fl.append("RP3_A")
            if rp_partners[s2] - {s1}: fl.append("RP3_B")
            if pd.notna(r["ruwe_1"]) and r["ruwe_1"] >= 1.25: fl.append(f"RUWE_A={r['ruwe_1']:.2f}")
            if pd.notna(r["ruwe_2"]) and r["ruwe_2"] >= 1.25: fl.append(f"RUWE_B={r['ruwe_2']:.2f}")
            if pd.notna(r["rv_renormalised_gof_1"]) and r["rv_renormalised_gof_1"] > 4.0: fl.append("RVVAR_A")
            if pd.notna(r["rv_renormalised_gof_2"]) and r["rv_renormalised_gof_2"] > 4.0: fl.append("RVVAR_B")
            if r.get("rv_assumed_sb2_1") == True: fl.append("SB2_A")  # noqa: E712
            if r.get("rv_assumed_sb2_2") == True: fl.append("SB2_B")  # noqa: E712
            if pd.notna(r["ipd_frac_multi_peak_1"]) and r["ipd_frac_multi_peak_1"] > 2: fl.append("IPD_A")
            if pd.notna(r["ipd_frac_multi_peak_2"]) and r["ipd_frac_multi_peak_2"] > 2: fl.append("IPD_B")

            # Compute DR4 perspective-corrected 2D & 3D normalized velocities if DR4 astrometry present
            s_au = vt2 = vtl = vt3 = np.nan
            if pd.notna(r["parallax_1"]) and pd.notna(r["parallax_2"]) and pd.notna(r["pmra_1"]) and pd.notna(r["pmra_2"]):
                w1, w2 = 1.0 / (r["parallax_error_1"] ** 2), 1.0 / (r["parallax_error_2"] ** 2)
                plx_sys = (r["parallax_1"] * w1 + r["parallax_2"] * w2) / (w1 + w2)
                d_sys = 1000.0 / plx_sys
                dra_deg = ((r["ra_2"] - r["ra_1"] + 180.0) % 360.0) - 180.0
                dra_s = 3600.0 * dra_deg * np.cos(np.deg2rad(0.5 * (r["dec_1"] + r["dec_2"])))
                ddec_s = 3600.0 * (r["dec_2"] - r["dec_1"])
                s_au = float(np.hypot(dra_s, ddec_s) * d_sys)
                k_vel = 4.74047 * (d_sys / 1000.0)
                dv_sky = float(k_vel * np.hypot(r["pmra_2"] - r["pmra_1"], r["pmdec_2"] - r["pmdec_1"]))
                mtot = float(r[mass_col]) if pd.notna(r[mass_col]) else np.nan
                if np.isfinite(mtot) and mtot > 0 and s_au > 0:
                    vc = 29.7846 * np.sqrt(mtot / s_au)
                    vt2 = dv_sky / vc
                    vtl = abs(float(r["rv_diff"])) / vc
                    vt3 = np.hypot(dv_sky, float(r["rv_diff"])) / vc

            rows.append({
                "dataset": ds_name,
                "item_id": str(r["chae_id"]) if ds_name == "Chae2026" else str(r["obj_a"]),
                "instrument": str(r["rv_source"]) if ds_name == "Chae2026" else str(r["instrument"]),
                "gaia_a": s1,
                "gaia_b": s2,
                "rv_diff_kms": float(r["rv_diff"]),
                "rv_sigma_kms": float(r["rv_sigma"]),
                "gaia_dr4_rv_a": float(r["radial_velocity_1"]) if pd.notna(r["radial_velocity_1"]) else np.nan,
                "gaia_dr4_rv_b": float(r["radial_velocity_2"]) if pd.notna(r["radial_velocity_2"]) else np.nan,
                "c3po_bound": int(r["bound"]) if pd.notna(r.get("bound", np.nan)) else -1,
                "c3po_vtilde_pub": float(r["vtilde"]) if pd.notna(r.get("vtilde", np.nan)) else np.nan,
                "chae_gamma_pub": float(r["Gamma"]) if pd.notna(r.get("Gamma", np.nan)) else np.nan,
                "chae_vobs_vesc": float(r["v_obs_over_vesc"]) if pd.notna(r.get("v_obs_over_vesc", np.nan)) else np.nan,
                "s_au_dr4": s_au,
                "vt_2d_dr4": vt2,
                "vt_los": vtl,
                "vt_3d_dr4": vt3,
                "unmasked_dr4": len(fl) > 0,
                "dr4_flags": " | ".join(fl),
            })
    out = pd.DataFrame(rows)
    out.to_csv(DATA_DIR / "spectroscopic_c3po_chae2026_dr4_audit.csv", index=False, encoding="utf-8")
    print(f"[spec_audit] Saved {len(out)} rows across C3PO + Chae2026", flush=True)


def main() -> None:
    rpo_scale = load_frozen_rpo_scale()
    enrich_primary_gold_with_coords_and_feh()
    build_disjoint_200_400pc(rpo_scale)
    build_hgca_25yr_decoupled_audit(rpo_scale)
    build_spectroscopic_c3po_chae_audit()


if __name__ == "__main__":
    main()

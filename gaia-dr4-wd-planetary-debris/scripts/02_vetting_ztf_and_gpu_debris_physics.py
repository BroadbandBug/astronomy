"""
02_vetting_ztf_and_gpu_debris_physics.py  (file name kept for history; CPU/NumPy only)
Red-team remediation of the white-dwarf dipper candidates from 01_allsky_gaia_dr4_wd_debris_sweep.py.

1. Quality flags re-queried from the archive without fills (RUWE, IPD, astrometric_excess_noise,
   BP/RP blended/contaminated transit counts, ecliptic latitude).
2. Actual Gaia DR4 observation times for each target, reconstructed from `gaiadr4.commanded_scan_law`
   (FOV centre passes within 0.35 deg across-scan). Gaia DR4 epoch photometry itself is not retrievable
   from the ESAC data server (connection resets), so no epoch light curve is shown.
3. Von Neumann-Abbe nulls evaluated on those real time stamps (Gaia prefactor N / [2(N-1)]):
   uncorrelated short eclipses, day-timescale stochastic dips (which become "coherent" when the scan
   law delivers transits in bursts), and a single CV/VY Scl-like low state. Trials are corrected for the
   32,385 screened dippers.
4. ZTF DR light curves re-fetched from IRSA for the five new candidates and same-field check stars;
   per-exposure check-star zero-point correction, MEDIAN baseline, limitmag quality cut, symmetric
   (fading and brightening) outlier counts, seasonal medians with bootstrap errors.
5. Per-target unWISE substellar limits from each star's distance.
6. Recovery of known dipping/transiting debris white dwarfs (names resolved with CDS Sesame).

Output: data/remediation_summary.json, data/ztf_remediated_<name>.csv, data/scanlaw_times_<sid>.csv
"""
from pathlib import Path
import io
import json
import re
import time

import numpy as np
import pandas as pd
import pyvo
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
RNG = np.random.default_rng(7)
N_SCREENED = 32385
AC_HALF_WIDTH_DEG = 0.35

NEW = {  # Gaia DR4 source_id -> name used in the draft
    2998557775919008384: "WD J0551-1230", 5266565932888683904: "WD J0646-7107",
    5411745104625657344: "WD J0954-4540", 5715469077082604032: "WD J0738-2025",
    2212797391765189760: "WD J2239+6655",
}
BENCH = {3796414192429498880: "WD 1145+017", 407197396840413696: "ZTF J0139+5245",
         5161807767825277184: "ZTF J0328-1219", 445943327607739520: "ZTF J0313+5206"}
KNOWN_DEBRIS = ["WD 1145+017", "ZTF J0139+5245", "ZTF J0328-1219", "ZTF J0313+5206", "WD 1054-226",
                "ZTF J0923+4236", "SBSS 1232+563", "WD J1013-0427", "ZTF J0347-1802"]
# Approximate absolute WISE magnitudes (Vega) of late-M/L/T dwarfs (after Dupuy & Liu 2012)
BD_ABS = [("M8", 9.6, 9.3), ("L0", 10.1, 9.8), ("L3", 10.6, 10.3), ("L5", 11.1, 10.8), ("L8", 11.9, 11.4),
          ("T2", 12.4, 11.8), ("T5", 13.9, 12.6), ("T8", 16.0, 13.4)]
UNWISE_5SIG = {"W1": 17.8, "W2": 16.8}  # survey-typical 5-sigma depths used in the draft (not per-position)


def run_async(query, uploads=None):
    for attempt in range(4):
        try:
            job = svc.submit_job(query, uploads=uploads, maxrec=500_000)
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
    raise RuntimeError("TAP failed")


def abbe(x):
    x = np.asarray(x, float)
    n = x.shape[-1]
    num = np.sum(np.diff(x, axis=-1) ** 2, axis=-1)
    den = np.sum((x - x.mean(axis=-1, keepdims=True)) ** 2, axis=-1)
    return n / (2.0 * (n - 1)) * num / np.maximum(den, 1e-12)


# ---------------------------------------------------------------------------------------------
def scan_law_times(ra, dec):
    q = f"""SELECT jd_time, bjd_fov1, bjd_fov2, ra_fov1, dec_fov1, ra_fov2, dec_fov2
            FROM gaiadr4.commanded_scan_law
            WHERE 1 = CONTAINS(POINT('ICRS', ra_fov1, dec_fov1), CIRCLE('ICRS', {ra}, {dec}, 0.6))
               OR 1 = CONTAINS(POINT('ICRS', ra_fov2, dec_fov2), CIRCLE('ICRS', {ra}, {dec}, 0.6))"""
    sl = run_async(q).sort_values("jd_time")
    out = []
    for fov in (1, 2):
        r = np.radians
        cos_sep = (np.sin(r(dec)) * np.sin(r(sl[f"dec_fov{fov}"])) +
                   np.cos(r(dec)) * np.cos(r(sl[f"dec_fov{fov}"])) * np.cos(r(sl[f"ra_fov{fov}"] - ra)))
        sl[f"sep{fov}"] = np.degrees(np.arccos(np.clip(cos_sep, -1, 1)))
        s = sl[sl[f"sep{fov}"] < 0.6].copy()
        if s.empty:
            continue
        grp = (s["jd_time"].diff() > 0.02).cumsum()  # one pass = consecutive 10 s samples
        for _, g in s.groupby(grp):
            k = g[f"sep{fov}"].idxmin()
            if g.loc[k, f"sep{fov}"] < AC_HALF_WIDTH_DEG:  # minimum separation ~ across-scan offset
                out.append({"fov": fov, "bjd": g.loc[k, f"bjd_fov{fov}"], "ac_offset_deg": g.loc[k, f"sep{fov}"]})
    return pd.DataFrame(out).sort_values("bjd").reset_index(drop=True)


def abbe_nulls(t, sigma, depth, n_mc=100_000):
    """P(Abbe <= A) curves under three nulls, evaluated on real transit times t [d]."""
    n = len(t)
    noise = sigma * RNG.standard_normal((n_mc, n)).astype(np.float32)
    res = {}
    # (a) independent short eclipses (<1 h): each transit independently in eclipse with duty 8%
    ecl = (RNG.random((n_mc, n)) < 0.08) * RNG.uniform(0.3, 1.0, (n_mc, n)) * depth
    res["short_eclipses"] = abbe(noise + ecl)
    # (b) day-timescale stochastic dips: Poisson events (rate chosen for ~10% in-dip coverage),
    #     duration 0.3-3 d, one depth per event, applied to every transit inside it
    span = t.max() - t.min()
    mags = noise.copy()
    n_ev = RNG.poisson(0.10 * span / 1.65, n_mc)
    for i in range(n_mc):
        if n_ev[i] == 0:
            continue
        t0 = RNG.uniform(t.min(), t.max(), n_ev[i])
        dur = RNG.uniform(0.3, 3.0, n_ev[i])
        amp = RNG.uniform(0.3, 1.0, n_ev[i]) * depth
        inside = (t[None, :] >= t0[:, None]) & (t[None, :] <= (t0 + dur)[:, None])
        mags[i] += (inside * amp[:, None]).max(axis=0)
    res["day_dips"] = abbe(mags)
    # (c) single CV / VY Scl low state of 20-400 d
    t0 = RNG.uniform(t.min() - 100, t.max(), n_mc)
    dur = RNG.uniform(20, 400, n_mc)
    low = ((t[None, :] >= t0[:, None]) & (t[None, :] <= (t0 + dur)[:, None])) * RNG.uniform(0.3, 1.0, (n_mc, 1)) * depth
    res["cv_low_state"] = abbe(noise + low)
    return res


# ---------------------------------------------------------------------------------------------
def irsa_ztf(ra, dec, radius_deg):
    r = requests.get("https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
                     params={"POS": f"CIRCLE {ra} {dec} {radius_deg}", "FORMAT": "CSV", "BAD_CATFLAGS_MASK": 32768},
                     timeout=150)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))


def snad_ztf(ra, dec, radius_arcsec):
    """Fallback when IRSA times out: SNAD ZTF mirror. No expid/limitmag, so exposures are matched by
    MJD and 'shallow' is approximated by magerr > 1.5 x the light curve's median magerr."""
    r = requests.get("https://db.ztf.snad.space/api/v3/data/latest/circle/full/json",
                     params={"ra": ra, "dec": dec, "radius_arcsec": radius_arcsec}, timeout=300)
    r.raise_for_status()
    rows = []
    for oid, v in r.json().items():
        for p in v["lc"]:
            rows.append({"oid": int(oid), "filtercode": v["meta"]["filter"], "mjd": p["mjd"], "mag": p["mag"],
                         "magerr": p["magerr"], "catflags": 0, "expid": round(p["mjd"], 5)})
    d = pd.DataFrame(rows)
    d["limitmag"] = np.where(d["magerr"] > 1.5 * d.groupby("oid")["magerr"].transform("median"), 19.0, 21.0)
    return d


def ztf_remediate(name, ra, dec, g_mag):
    try:
        tgt = irsa_ztf(ra, dec, 1.5 / 3600)
        field = irsa_ztf(ra, dec, 0.025)
        source = "IRSA"
    except Exception as exc:
        print(f"    IRSA failed ({str(exc)[:60]}); using SNAD mirror")
        tgt = snad_ztf(ra, dec, 1.5)
        field = snad_ztf(ra, dec, 59.0)  # SNAD API limit is < 60"
        source = "SNAD (no limitmag; shallow = magerr > 1.5x median)"
    tgt_oids = set(tgt["oid"])
    chk = field[~field["oid"].isin(tgt_oids) & (field["catflags"] == 0)]
    # Check stars: comparable brightness, well sampled, photometrically quiet
    st = chk.groupby("oid").agg(n=("mag", "size"), med=("mag", "median"), mad=("mag", lambda m: 1.4826 * np.median(np.abs(m - np.median(m)))))
    good = st[(st["n"] >= 100) & st["med"].between(g_mag - 2.0, g_mag + 1.0) & (st["mad"] < 0.05)].index
    chk = chk[chk["oid"].isin(good)].copy()
    chk["d"] = chk["mag"] - chk.groupby("oid")["mag"].transform("median")
    zp = chk.groupby("expid").agg(zp_shift=("d", "median"), n_chk=("d", "size"))
    t = tgt.merge(zp, on="expid", how="left")
    t["n_chk"] = t["n_chk"].fillna(0).astype(int)
    t = t[(t["catflags"] == 0) & (t["n_chk"] >= 2)].copy()  # no calibration -> not used
    t["mag_corr"] = t["mag"] - t["zp_shift"]
    t["dmag"] = t["mag_corr"] - t.groupby(["oid", "filtercode"])["mag_corr"].transform("median")
    # Empirical error scaling: robust scatter of normalised residuals per light curve
    z = t["dmag"] / t["magerr"]
    t["err_scale"] = z.groupby([t["oid"], t["filtercode"]]).transform(lambda v: max(1.0, 1.4826 * np.median(np.abs(v))))
    t["sigma"] = t["dmag"] / (t["magerr"] * t["err_scale"])
    t["shallow"] = t["limitmag"] <= 20.0
    t["season"] = (2018 + (t["mjd"] - 58119) / 365.25).astype(int)
    t.to_csv(DATA / f"ztf_remediated_{name.replace(' ', '_')}.csv", index=False)

    out = {"source": source, "n_epochs": int(len(t)), "n_check_stars": int(len(good)), "n_shallow": int(t["shallow"].sum())}
    for lab, sub in [("all", t), ("deep_only", t[~t["shallow"]])]:
        out[lab] = {"n": int(len(sub)), "n_fade_gt3": int((sub["sigma"] > 3).sum()), "n_bright_lt_m3": int((sub["sigma"] < -3).sum()),
                    "max_sigma": float(sub["sigma"].max()) if len(sub) else None, "min_sigma": float(sub["sigma"].min()) if len(sub) else None}
    k = int((t["sigma"].abs() > 3).sum())
    k_sh = int(((t["sigma"].abs() > 3) & t["shallow"]).sum())
    out["outliers_in_shallow"] = [k_sh, k]
    out["hypergeom_p_outliers_in_shallow"] = float(stats.hypergeom.sf(k_sh - 1, len(t), int(t["shallow"].sum()), k)) if k else None
    seas = []
    for (flt, yr), s in t[~t["shallow"]].groupby(["filtercode", "season"]):
        if len(s) < 3:
            continue
        boots = [np.median(RNG.choice(s["dmag"].values, len(s))) for _ in range(2000)]
        seas.append({"filter": flt, "season": int(yr), "n": int(len(s)), "median_dmag": float(np.median(s["dmag"])),
                     "err": float(np.std(boots))})
    out["seasonal_medians_deep"] = seas
    return out


def sesame(name):
    r = requests.get("https://cds.unistra.fr/cgi-bin/nph-sesame/-oI/SNV?" + requests.utils.quote(name), timeout=30)
    m = re.search(r"%J\s+([\d.+-]+)\s+([\d.+-]+)", r.text)
    pm = re.search(r"%P\s+([\d.+-]+)\s+([\d.+-]+)", r.text)
    if not m:
        return None
    return float(m.group(1)), float(m.group(2)), (float(pm.group(1)), float(pm.group(2))) if pm else (0.0, 0.0)


# ---------------------------------------------------------------------------------------------
def main():
    cand = pd.read_csv(DATA / "wd_dipper_candidates_nominal.csv")
    ids = list(NEW) + list(BENCH)
    missing = [s for s in ids if s not in set(cand["source_id"])]
    print(f"Nominal candidates from step 01: {len(cand)}; draft census members missing: {missing}")
    summary = {"targets": {}}

    # 1. Quality flags straight from the archive, no fills
    from astropy.table import Table
    q = run_async("""SELECT u.source_id, a.ruwe, a.astrometric_excess_noise, a.ipd_frac_multi_peak, a.ipd_gof_harmonic_amplitude,
                            a.astrometric_matched_transits, a.ecl_lat, a.b, p.phot_bp_n_blended_transits, p.phot_rp_n_blended_transits,
                            p.phot_bp_n_contaminated_transits, p.phot_rp_n_contaminated_transits, p.phot_bp_n_obs, p.phot_rp_n_obs
                     FROM TAP_UPLOAD.u AS u JOIN gaiadr4.all_source_astrometry AS a ON u.source_id = a.source_id
                     JOIN gaiadr4.all_source_photometry AS p ON u.source_id = p.source_id""",
                  uploads={"u": Table({"source_id": np.array(ids, dtype=np.int64)})})
    qcols = ["ecl_lat", "b", "phot_bp_n_blended_transits", "phot_rp_n_blended_transits",
             "phot_bp_n_contaminated_transits", "phot_rp_n_contaminated_transits", "phot_bp_n_obs", "phot_rp_n_obs"]
    df = cand[cand["source_id"].isin(ids)].drop(columns=[c for c in qcols if c in cand]).merge(
        q[["source_id"] + qcols], on="source_id")

    # 2-3. Scan-law times and Abbe nulls
    print("\n=== Scan-law time stamps and Abbe nulls ===")
    for sid, r in df.set_index("source_id").iterrows():  # index keeps exact int64 ids
        sid = int(sid)
        name = NEW.get(sid, BENCH.get(sid))
        tt = scan_law_times(r["ra"], r["dec"])
        tt.to_csv(DATA / f"scanlaw_times_{sid}.csv", index=False)
        t = tt["bjd"].values
        gaps = np.diff(t)
        n_burst = int((gaps < 2.0).sum())
        sigma = max(r["iqr_mag_g_fov"] / 1.349, 0.005)
        depth = r["max_mag_g_fov"] - r["median_mag_g_fov"]
        a_obs = r["abbe_mag_g_fov"]
        nulls = abbe_nulls(t, sigma, depth, n_mc=20_000 if len(t) > 150 else 50_000)
        p = {k: float(np.mean(v <= a_obs)) for k, v in nulls.items()}
        p_trials = {k: float(min(1.0, v * N_SCREENED)) for k, v in p.items()}
        frac_within_2d = float(np.mean(np.r_[gaps < 2.0, False] | np.r_[False, gaps < 2.0]))
        rec = {"name": name, "ecl_lat": float(r["ecl_lat"]), "gal_b": float(r["b"]),
               "n_scanlaw_transits": int(len(t)), "num_selected_g_fov": int(r["num_selected_g_fov"]),
               "frac_transits_with_neighbour_within_2d": frac_within_2d, "abbe_obs": float(a_obs),
               "p_abbe_le_obs": p, "p_abbe_le_obs_x_32385_trials": p_trials,
               "ruwe": float(r["ruwe"]), "astrometric_excess_noise": float(r["astrometric_excess_noise"]),
               "ipd_gof_harmonic_amplitude": float(r["ipd_gof_harmonic_amplitude"]), "ipd_frac_multi_peak": int(r["ipd_frac_multi_peak"]),
               "bp_blended_frac": float(r["phot_bp_n_blended_transits"] / max(r["phot_bp_n_obs"], 1)),
               "rp_blended_frac": float(r["phot_rp_n_blended_transits"] / max(r["phot_rp_n_obs"], 1)),
               "pearson_mag_bp_rp": float(r["pearson_mag_bp_rp"])}
        summary["targets"][str(sid)] = rec
        print(f"  {name:16s} beta={r['ecl_lat']:+6.1f}  N_scan={len(t):3d} (vari_summary N={int(r['num_selected_g_fov'])})  "
              f"{100*frac_within_2d:4.0f}% in <2 d bursts  A={a_obs:.3f}  P(A<=obs): eclipses={p['short_eclipses']:.1e} "
              f"day-dips={p['day_dips']:.3f} CV-low={p['cv_low_state']:.3f}")

    # 4. ZTF re-analysis for the five new candidates
    print("\n=== ZTF (IRSA) re-analysis: check-star zero points, median baseline, limitmag > 20 ===")
    for sid, name in NEW.items():
        r = df[df["source_id"] == sid].iloc[0]
        if r["dec"] < -31:
            summary["targets"][str(sid)]["ztf"] = "outside ZTF footprint"
            print(f"  {name}: outside ZTF footprint")
            continue
        try:
            z = ztf_remediate(name, r["ra"], r["dec"], r["phot_g_mean_mag"])
        except Exception as exc:
            z = {"error": str(exc)[:200]}
        summary["targets"][str(sid)]["ztf"] = z
        if "error" in z:
            print(f"  {name}: ZTF error {z['error']}")
            continue
        print(f"  {name}: {z['n_epochs']} calibrated epochs ({z['n_check_stars']} check stars, {z['n_shallow']} shallow). "
              f"All: {z['all']['n_fade_gt3']} fades >3sig / {z['all']['n_bright_lt_m3']} brightenings <-3sig "
              f"(max {z['all']['max_sigma']:+.2f}, min {z['all']['min_sigma']:+.2f}); outliers in shallow: {z['outliers_in_shallow']} "
              f"(hypergeom p={z['hypergeom_p_outliers_in_shallow']}). Deep only: {z['deep_only']['n_fade_gt3']} / {z['deep_only']['n_bright_lt_m3']}")
        for s in z["seasonal_medians_deep"]:
            if abs(s["median_dmag"]) > 2.5 * s["err"] and s["n"] >= 5:
                print(f"      season {s['season']} {s['filter']}: dmag = {s['median_dmag']:+.3f} +/- {s['err']:.3f} (N={s['n']})")

    # 5. Per-target unWISE substellar limits
    print("\n=== unWISE substellar companion limits (survey-typical 5-sigma depth) ===")
    for sid, name in NEW.items():
        r = df[df["source_id"] == sid].iloc[0]
        dm = 5 * np.log10(1000.0 / r["parallax"]) - 5
        excl = [spt for spt, w1, w2 in BD_ABS if (w1 + dm < UNWISE_5SIG["W1"]) or (w2 + dm < UNWISE_5SIG["W2"])]
        latest = excl[-1] if excl else "none"
        summary["targets"][str(sid)]["unwise_excluded_spt"] = excl
        print(f"  {name}: d={1000/r['parallax']:.0f} pc  excluded types: {', '.join(excl) if excl else 'none'} (latest excluded: {latest})")

    # 6. Recovery of known debris white dwarfs
    print("\n=== Known dipping/transiting debris WDs: do they pass the nominal selection? ===")
    loose = pd.read_csv(DATA / "vari_summary_blue_dippers_loose.csv")
    rec = []
    bench_ids = {v: k for k, v in BENCH.items()}
    for nm in KNOWN_DEBRIS:
        if nm in bench_ids:  # draft benchmarks: Gaia ids already established
            sid = bench_ids[nm]
            status = "selected" if sid in set(cand["source_id"]) else "not selected"
            rec.append({"name": nm, "source_id": sid, "status": status})
            print(f"  {nm:16s} {sid}  {status}")
            continue
        s = sesame(nm)
        if s is None:
            rec.append({"name": nm, "status": "not resolved"})
            print(f"  {nm:16s} not resolved by Sesame")
            continue
        ra0, de0, (pmra, pmde) = s
        ra_g = ra0 + pmra * 17.5 / 3.6e6 / np.cos(np.radians(de0))
        de_g = de0 + pmde * 17.5 / 3.6e6
        g = run_async(f"""SELECT a.source_id, p.phot_g_mean_mag FROM gaiadr4.all_source_astrometry AS a
                          JOIN gaiadr4.all_source_photometry AS p ON a.source_id = p.source_id
                          WHERE 1 = CONTAINS(POINT('ICRS', a.ra, a.dec), CIRCLE('ICRS', {ra_g}, {de_g}, 0.0008))""")
        if g.empty:
            rec.append({"name": nm, "status": "no Gaia DR4 match"})
            print(f"  {nm:16s} no Gaia DR4 source within 3 arcsec")
            continue
        sid = int(g.sort_values("phot_g_mean_mag")["source_id"].iloc[0])
        vs = run_async(f"SELECT source_id, skewness_mag_g_fov, iqr_mag_g_fov, std_dev_over_rms_err_mag_g_fov, median_mag_g_fov, num_selected_g_fov FROM gaiadr4.vari_summary WHERE source_id = {sid}")
        status = ("selected" if sid in set(cand["source_id"]) else
                  "in loose superset only" if sid in set(loose["source_id"]) else
                  "in vari_summary, fails dipper cuts" if len(vs) else "not in vari_summary")
        rec.append({"name": nm, "source_id": sid, "status": status})
        print(f"  {nm:16s} {sid}  {status}")
    summary["known_debris_recovery"] = rec
    n_sel = sum(1 for x in rec if x.get("status") == "selected")
    print(f"  Recovered {n_sel}/{len(rec)} known debris WDs")

    with open(DATA / "remediation_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print("\nSaved data/remediation_summary.json")


if __name__ == "__main__":
    main()

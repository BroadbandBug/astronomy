"""
02_redteam_controls_and_wd_sed.py
Selects FUV-excess (candidate white dwarf) wide binaries and tests for a sin(i_orb)-vbroad
correlation, after the red-team audit of the first draft.

Changes relative to the first draft (see AUDIT_REMEDIATION.md):
  * Quality cuts treat missing values as failures (no .fillna on IPD/RUWE/E(B-V)/b).
  * The photospheric (FUV - G)_0 locus is a smooth, sigma-clipped cubic in dereddened (BP-RP)_0,
    not a lookup on the 250 K-quantised RVS template temperature.
  * Host temperatures come from (BP-RP)_0 via the Mucciarelli & Bellazzini (2020) dwarf relation,
    so the Kraft break is drawn on a continuous scale.
  * Inferred WD absolute FUV magnitudes brighter than the hottest Montreal DA model (M_FUV = 5.43,
    150,000 K) are flagged OUT_OF_GRID (hot subdwarf / hot-star candidates) instead of being clamped.
  * Purity cuts applied before any correlation test: dynamical WD-like companion mass
    (0.42 < m2_lower <= 1.2, m2_upper <= 1.4), single-star luminosity (Delta M_G0 > -0.6 relative to
    the empirical main sequence), WD cooling age >= 5 Myr, no RVS SB2 flags.
  * Statistics: bootstrap CIs, partial Spearman with N-2-k degrees of freedom, a matched non-WD
    control sample, and an explicit count of the tests performed.

Outputs: data/vetted_wide_binaries_with_wd_fits.csv, catalog_fuv_confirmed_wd_ms_binaries.csv,
         data/redteam_summary_stats.json
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJ_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJ_DIR / "data"
MONTREAL_PATH = DATA_DIR / "Montreal_Table_DA.txt"
RNG = np.random.default_rng(20261205)
FACE_ON, EDGE_ON = 0.65, 0.90
N_BOOT = 4000
TESTS = []  # (label, p) of every correlation test run, for the multiple-testing count


def load_montreal_da_06msun():
    """log g = 8.0 (~0.60 Msun) pure-H DA cooling track (Bedard et al. 2020)."""
    with open(MONTREAL_PATH, "r", encoding="utf-8") as f:
        lines = f.readlines()
    hdr = lines[1].replace("log g", "log_g").split()
    fuv_idx, g3_idx, age_idx = hdr.index("FUV"), hdr.index("G3"), hdr.index("Age")
    rows = []
    for line in lines[2:]:
        p = line.split()
        if len(p) > age_idx and abs(float(p[1]) - 8.0) < 0.05:
            rows.append({"teff_wd": float(p[0]), "M_FUV_wd": float(p[fuv_idx]), "M_G_wd": float(p[g3_idx]),
                         "age_myr": float(p[age_idx]) / 1e6})
    return pd.DataFrame(rows).sort_values("M_FUV_wd").reset_index(drop=True)


def teff_from_bprp0(c, feh):
    """Mucciarelli & Bellazzini (2020) dwarf colour-Teff relation for (BP-RP)_0, valid ~0.39-1.5."""
    feh = np.nan_to_num(feh, nan=0.0)
    theta = 0.4929 + 0.5092 * c - 0.0353 * c ** 2 + 0.0192 * c ** 3 - 0.0020 * feh - 0.0395 * feh * c
    return 5040.0 / theta


def robust_poly(x, y, deg=3, n_iter=8, clip=3.0):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    m = np.ones(len(x), bool)
    for _ in range(n_iter):
        c = np.polyfit(x[m], y[m], deg)
        r = y - np.polyval(c, x)
        s = 1.4826 * np.median(np.abs(r[m]))
        m = np.abs(r) < clip * s
    return c, s, int(m.sum())


def partial_spearman(x, y, covariates):
    """Rank partial correlation; p-value from a t test with N - 2 - k degrees of freedom."""
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    Z = np.column_stack([np.ones(len(x))] + [stats.rankdata(c) for c in covariates])
    res_x = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    res_y = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    r = np.corrcoef(res_x, res_y)[0, 1]
    dof = len(x) - 2 - len(covariates)
    t = r * np.sqrt(dof / max(1e-12, 1 - r * r))
    return float(r), float(2 * stats.t.sf(abs(t), dof)), int(dof)


def boot_ci(fn, *arrays, n=N_BOOT):
    n_obj = len(arrays[0])
    vals = []
    for _ in range(n):
        idx = RNG.integers(0, n_obj, n_obj)
        vals.append(fn(*[a[idx] for a in arrays]))
    return [float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))]


def describe(sub, label, covs=True):
    sub = sub.dropna(subset=["sin_i", "vbroad"])
    n = len(sub)
    out = {"label": label, "n": int(n)}
    if n < 8:
        print(f"  {label:58s} N={n:4d}  (too few)")
        return out
    s, v = sub["sin_i"].values, sub["vbroad"].values
    rho, p = stats.spearmanr(s, v)
    TESTS.append((label, p))
    out.update({"rho": float(rho), "p": float(p),
                "rho_ci95": boot_ci(lambda a, b: stats.spearmanr(a, b)[0], s, v)})
    face, edge = v[s < FACE_ON], v[s > EDGE_ON]
    if len(face) >= 3 and len(edge) >= 3:
        out.update({"n_face": int(len(face)), "n_edge": int(len(edge)),
                    "med_face": float(np.median(face)), "med_edge": float(np.median(edge)),
                    "med_face_ci95": boot_ci(np.median, face), "med_edge_ci95": boot_ci(np.median, edge)})
    if covs and n > 12:
        r_p, p_p, dof = partial_spearman(s, v, [sub["teff_phot"].values, sub["M_G0"].values,
                                               sub["parallax"].values, sub["ebv_eff"].values])
        out.update({"partial_r": r_p, "partial_p": p_p, "partial_dof": dof})
    msg = f"  {label:58s} N={n:4d}  rho={rho:+.3f} [{out['rho_ci95'][0]:+.2f},{out['rho_ci95'][1]:+.2f}] p={p:.2e}"
    if "med_face" in out:
        msg += f"  face/edge vbroad={out['med_face']:.1f}/{out['med_edge']:.1f}"
    if "partial_r" in out:
        msg += f"  partial r={out['partial_r']:+.3f} (p={out['partial_p']:.1e})"
    print(msg)
    return out


def matched_controls(targets, pool, k=5):
    """Nearest-neighbour controls matched in (BP-RP)_0, G0, distance and eccentricity."""
    feats = ["bprp0", "G0", "log_dist", "eccentricity"]
    scale = np.array([0.03, 0.4, 0.08, 0.10])
    P = pool[feats].values / scale
    chosen = []
    used = np.zeros(len(pool), bool)
    for _, row in targets.iterrows():
        d = np.sqrt((((P - row[feats].values.astype(float) / scale)) ** 2).sum(axis=1))
        d[used] = np.inf
        idx = np.argsort(d)[:k]
        idx = idx[d[idx] < 3.0]
        used[idx] = True
        chosen.extend(idx.tolist())
    return pool.iloc[chosen]


def main():
    df = pd.read_csv(DATA_DIR / "gaia_dr4_wide_binaries_galex_master.csv")
    da = load_montreal_da_06msun()
    m_fuv_hottest = float(da["M_FUV_wd"].min())
    print(f"Master: {len(df)} wide binaries; hottest Montreal DA model M_FUV = {m_fuv_hottest:.2f}")

    # ---- 1. Quality cuts: a missing value fails the cut -------------------------------------------
    q = (
        (df["parallax_over_error"] >= 15.0) & (df["parallax"] > 1.0)
        & (df["ipd_gof_harmonic_amplitude"] < 0.25) & (df["ipd_frac_multi_peak"] == 0)
        & (df["inclination_error"] < 10.0) & df["gal_b"].notna()
        & df["nuvmag"].notna() & df["e_b_v"].notna()  # inside the GALEX AIS footprint
    )
    clean = df[q].copy()
    print(f"Quality + GALEX-footprint cuts: N = {len(clean)}")

    # ---- 2. Dereddening (SFD E(B-V) scaled by the dust column to the star) ------------------------
    dist = 1000.0 / clean["parallax"]
    z = np.abs(dist * np.sin(np.radians(clean["gal_b"])))
    clean["ebv_eff"] = np.minimum(clean["e_b_v"] * (1.0 - np.exp(-z / 150.0)), 0.25)
    clean["G0"] = clean["phot_g_mean_mag"] - 2.74 * clean["ebv_eff"]
    clean["bprp0"] = clean["bp_rp"] - 1.31 * clean["ebv_eff"]
    clean["M_G0"] = clean["G0"] + 5.0 * np.log10(clean["parallax"] / 100.0)
    clean["log_dist"] = np.log10(dist)
    clean["teff_phot"] = teff_from_bprp0(clean["bprp0"].values, clean["rv_template_fe_h"].values)
    has_fuv = clean["fuvmag"].between(5.0, 23.0)
    clean["FUV0"] = np.where(has_fuv, clean["fuvmag"] - 8.24 * clean["ebv_eff"], np.nan)
    clean["FUV_G0"] = clean["FUV0"] - clean["G0"]
    clean["M_FUV0"] = clean["FUV0"] + 5.0 * np.log10(clean["parallax"] / 100.0)

    # ---- 3. Continuous photospheric (FUV-G)_0 locus ----------------------------------------------
    ref = clean[has_fuv & (clean["eccentricity"] >= 0.45) & clean["bprp0"].between(0.2, 1.1)]
    coef, scat, n_ref = robust_poly(ref["bprp0"].values, ref["FUV_G0"].values)
    slope = float(np.polyval(np.polyder(coef), 0.55))
    print(f"(FUV-G)_0 locus: cubic in (BP-RP)_0 from {n_ref} e>=0.45 references, robust scatter {scat:.2f} mag, "
          f"slope at 0.55 = {slope:.1f} mag/mag")
    clean["FUV_G0_phot"] = np.polyval(coef, clean["bprp0"])
    clean["delta_FUV"] = clean["FUV_G0"] - clean["FUV_G0_phot"]

    # Old (template-Teff lookup) calibration kept only to quantify how many draft selections change.
    tmpl = ref.groupby("rv_template_teff")["FUV_G0"].median()
    clean["delta_FUV_template"] = clean["FUV_G0"] - clean["rv_template_teff"].map(tmpl)

    # ---- 4. WD FUV magnitude, Montreal interpolation without clamping -------------------------------
    M_FUV_phot = clean["M_G0"] + clean["FUV_G0_phot"]
    excess = 10.0 ** (-0.4 * (clean["M_FUV0"] - M_FUV_phot)) - 1.0
    clean["M_FUV_wd"] = np.where(has_fuv & (clean["delta_FUV"] < -1.0) & (excess > 0),
                                 M_FUV_phot - 2.5 * np.log10(np.clip(excess, 1e-9, None)), np.nan)
    clean["out_of_grid"] = clean["M_FUV_wd"] < m_fuv_hottest
    clean["Teff_wd_est"] = np.interp(clean["M_FUV_wd"], da["M_FUV_wd"], da["teff_wd"], left=np.nan, right=np.nan)
    clean["age_wd_myr"] = np.interp(clean["M_FUV_wd"], da["M_FUV_wd"], da["age_myr"], left=np.nan, right=np.nan)

    # ---- 5. Empirical single-star main sequence ---------------------------------------------------
    ms_ref = clean[(clean["m2_upper"] < 0.45) & ~(clean["delta_FUV"] < -1.0)]
    bins = np.arange(0.15, 1.30, 0.05)
    mids, locus = [], []
    for lo in bins:
        s = ms_ref[ms_ref["bprp0"].between(lo, lo + 0.05)]
        if len(s) >= 30:
            mids.append(lo + 0.025)
            locus.append(np.percentile(s["M_G0"], 60))  # slightly faint of median: unevolved MS ridge
    clean["dM_G0"] = clean["M_G0"] - np.interp(clean["bprp0"], mids, locus)

    # ---- 6. Sample definitions --------------------------------------------------------------------
    fuv_draft_like = has_fuv & (clean["delta_FUV"] <= -2.0) & (clean["M_FUV_wd"] <= 12.5) & (clean["M_G0"] > 1.2)
    clean["is_fuv_wd"] = fuv_draft_like & ~clean["out_of_grid"]
    dyn = (clean["m2_lower"] > 0.42) & (clean["m2_lower"] <= 1.2) & (clean["m2_upper"] <= 1.4)
    single = clean["dM_G0"] > -0.6
    young_ok = clean["age_wd_myr"] >= 5.0
    no_sb2 = (clean["rv_assumed_sb2"] == False) & (clean["fraction_double_lined"] == 0)  # noqa: E712
    clean["is_pure_wd"] = clean["is_fuv_wd"] & dyn & single & young_ok & no_sb2
    hot = clean["teff_phot"] >= 6250
    cool = clean["teff_phot"] < 6000

    clean.to_csv(DATA_DIR / "vetted_wide_binaries_with_wd_fits.csv", index=False)
    cat = clean[clean["is_fuv_wd"]].sort_values("delta_FUV")
    cat.to_csv(PROJ_DIR / "catalog_fuv_confirmed_wd_ms_binaries.csv", index=False)

    fuv_ex = clean[fuv_draft_like]
    print("\n=== FUV-excess selection ===")
    print(f"  dFUV<=-2 & M_FUV,wd<=12.5 & M_G0>1.2 (draft definition, continuous locus): {len(fuv_ex)}")
    print(f"    of which OUT_OF_GRID (brighter than 150 kK DA; sdB/hot star): {int(fuv_ex['out_of_grid'].sum())}")
    print(f"    WD-like FUV excess (in grid): {int(clean['is_fuv_wd'].sum())}")
    tmpl_sel = has_fuv & (clean["delta_FUV_template"] <= -2.0)
    print(f"  Draft template-Teff calibration would select {int(tmpl_sel.sum())}; "
          f"{int((tmpl_sel & ~(clean['delta_FUV'] <= -2.0)).sum())} of those fail the continuous calibration")
    w = clean[clean["is_fuv_wd"]]
    print(f"  Among WD-like: age < 5 Myr: {int((w['age_wd_myr'] < 5).sum())}; "
          f"m2_lower<=0.42: {int((w['m2_lower'] <= 0.42).sum())}; m2_upper>1.4: {int((w['m2_upper'] > 1.4).sum())}; "
          f"dM_G0<=-0.6 (overluminous): {int((w['dM_G0'] <= -0.6).sum())}; SB2-flagged: {int((~no_sb2[w.index]).sum())}")
    print(f"  PURE WD+MS candidates (all purity cuts): {int(clean['is_pure_wd'].sum())} "
          f"(hot {int((clean['is_pure_wd'] & hot).sum())}, cool {int((clean['is_pure_wd'] & cool).sum())})")
    r_age = stats.spearmanr(w["age_wd_myr"], w["vbroad"], nan_policy="omit")
    print(f"  Spearman(WD cooling age, vbroad) among WD-like: {r_age[0]:+.3f} (p={r_age[1]:.1e})")

    # ---- 7. Correlation tests -----------------------------------------------------------------------
    print("\n=== sin(i_orb) vs vbroad ===")
    res = {}
    res["draft_like_hot"] = describe(clean[clean["is_fuv_wd"] & hot], "WD-like FUV excess, Teff_phot>=6250 (draft-like)")
    res["draft_like_cool"] = describe(clean[clean["is_fuv_wd"] & cool], "WD-like FUV excess, Teff_phot<6000")
    for lo, hi in [(0, 0.25), (0.25, 0.42), (0.42, 0.85), (0.85, 9)]:
        s = clean[clean["is_fuv_wd"] & hot & (clean["m2_lower"] > lo) & (clean["m2_lower"] <= hi)]
        res[f"hot_m2lower_{lo}_{hi}"] = describe(s, f"  ... hot, {lo} < m2_lower <= {hi}", covs=False)
    res["hot_dyn"] = describe(clean[clean["is_fuv_wd"] & hot & dyn], "hot + dynamical WD mass band")
    res["hot_dyn_single"] = describe(clean[clean["is_fuv_wd"] & hot & dyn & single], "hot + dyn + single-star luminosity")
    res["pure_hot"] = describe(clean[clean["is_pure_wd"] & hot], "PURE hot (dyn + single + age>=5 Myr + no SB2)")
    res["pure_cool"] = describe(clean[clean["is_pure_wd"] & cool], "PURE cool")
    res["wd_like_hot_ecc"] = describe(clean[clean["is_fuv_wd"] & hot & (clean["eccentricity"] >= 0.25)], "WD-like hot, e>=0.25", covs=False)

    # Matched non-WD controls for the pure hot sample (photospheric FUV, same mass band and purity cuts)
    pool = clean[hot & has_fuv & (clean["delta_FUV"] > -0.5) & dyn & single & no_sb2].dropna(subset=["bprp0", "G0", "log_dist", "eccentricity"])
    tgt = clean[clean["is_pure_wd"] & hot]
    ctrl = matched_controls(tgt, pool) if len(tgt) else pool.iloc[:0]
    res["pure_hot_matched_control"] = describe(ctrl, "matched non-WD control for PURE hot (k<=5 each)")
    # Primordial comparison: AstroSpectroSB1 with M2 firmly below the WD core-mass floor
    prim = clean[(clean["solution_type"] == "AstroSpectroSB1") & hot & (clean["m2_lower"] >= 0.10)
                 & (clean["m2_upper"] <= 0.42) & ~clean["is_fuv_wd"]]
    res["primordial_low_e"] = describe(prim[prim["eccentricity"] < 0.20], "WD-free F+M AstroSpectroSB1, e<0.20")
    res["primordial_high_e"] = describe(prim[prim["eccentricity"] >= 0.45], "WD-free F+M AstroSpectroSB1, e>=0.45")
    res["all_hot_low_e_nonwd"] = describe(clean[hot & ~clean["is_fuv_wd"] & (clean["eccentricity"] < 0.15) & no_sb2],
                                          "all non-WD hot binaries, e<0.15, no SB2 flag")

    # Difference between pure WD sample and its matched controls (bootstrap)
    if len(tgt) >= 8 and len(ctrl) >= 8:
        def drho(a_s, a_v, b_s, b_v):
            return stats.spearmanr(a_s, a_v)[0] - stats.spearmanr(b_s, b_v)[0]
        diffs = []
        ts, tv, cs, cv = tgt["sin_i"].values, tgt["vbroad"].values, ctrl["sin_i"].values, ctrl["vbroad"].values
        for _ in range(N_BOOT):
            i, j = RNG.integers(0, len(ts), len(ts)), RNG.integers(0, len(cs), len(cs))
            diffs.append(drho(ts[i], tv[i], cs[j], cv[j]))
        res["pure_minus_control_drho_ci95"] = [float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))]
        print(f"  rho(PURE hot) - rho(matched control): 95% CI {res['pure_minus_control_drho_ci95']}")
        # Rotation level (independent of inclination): FUV-excess hosts vs matched controls
        res["vbroad_median_pure_hot"] = [float(np.median(tv)), boot_ci(np.median, tv)]
        res["vbroad_median_control"] = [float(np.median(cv)), boot_ci(np.median, cv)]
        mw = stats.mannwhitneyu(tv, cv)
        res["vbroad_mannwhitney_p"] = float(mw.pvalue)
        print(f"  median vbroad PURE hot {res['vbroad_median_pure_hot']} vs control {res['vbroad_median_control']} "
              f"(Mann-Whitney p={mw.pvalue:.1e})")

    n_tests = len(TESTS)
    min_p = min(p for _, p in TESTS)
    print(f"\n{n_tests} correlation tests run in this script; Bonferroni threshold for 0.05 = {0.05 / n_tests:.1e}; "
          f"smallest p = {min_p:.1e}")

    summary = {
        "n_parent": int(len(df)), "n_clean": int(len(clean)),
        "fuv_locus": {"coef_cubic_bprp0": coef.tolist(), "robust_scatter_mag": float(scat), "n_ref": n_ref,
                      "slope_at_0p55": slope},
        "n_fuv_excess_draft_definition": int(len(fuv_ex)),
        "n_out_of_grid": int(fuv_ex["out_of_grid"].sum()),
        "n_wd_like": int(clean["is_fuv_wd"].sum()),
        "n_pure": int(clean["is_pure_wd"].sum()),
        "n_template_calibration_selected": int(tmpl_sel.sum()),
        "n_template_selected_failing_continuous": int((tmpl_sel & ~(clean["delta_FUV"] <= -2.0)).sum()),
        "spearman_age_vbroad": [float(r_age[0]), float(r_age[1])],
        "tests": res, "n_tests": n_tests,
        "ms_locus": {"bprp0": mids, "M_G0": locus},
    }
    with open(DATA_DIR / "redteam_summary_stats.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print("Saved data/redteam_summary_stats.json")


if __name__ == "__main__":
    main()

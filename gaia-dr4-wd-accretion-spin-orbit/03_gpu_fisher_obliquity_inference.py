"""
03_gpu_fisher_obliquity_inference.py  (file name kept for history; runs on CPU with NumPy)
Hierarchical 3D spin-orbit obliquity inference from orbital inclinations and RVS vbroad.

Model
  psi ~ Fisher(kappa) on the sphere; cos(i_star) = cos(i_orb) cos(psi) + sin(i_orb) sin(psi) cos(phi)
  ln v_eq ~ Normal(a + b * (Teff_phot - 6500 K) / 500 K, s)      (temperature-dependent spin)
  vbroad_obs ~ Normal( sqrt((v_eq sin i_star)^2 + v0^2), sigma ),  sigma^2 = vbroad_error^2 + (0.15 vbroad)^2

Fixes relative to the first draft (AUDIT_REMEDIATION.md, item C4):
  * kappa grid extends to 1e4 (<psi> down to ~0.7 deg) instead of stopping at 110 (<psi> = 6.85 deg).
  * Nuisance parameters (a, b, s, v0) are MARGINALISED over flat priors on a grid, not profiled.
  * v_eq depends on Teff_phot (from (BP-RP)_0), instead of one Teff-agnostic log-normal.
  * The per-star likelihood is an explicit numerical integral (deterministic quadrature over psi,
    phi, i_orb and ln v_eq); there is no ad-hoc KDE bandwidth.
  * The large comparison sample is a seeded RANDOM subsample, not the head of a sorted table.
Censoring caveat: stars without a published vbroad are not in the parent sample; the model does not
correct for that selection.
Output: data/gpu_fisher_obliquity_posteriors.json
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

PROJ_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJ_DIR / "data"

KAPPAS = np.concatenate([[0.0], np.logspace(-1, 4, 31)])
A_GRID = np.linspace(np.log(5.0), np.log(150.0), 18)
B_GRID = np.linspace(-0.6, 1.2, 7)
S_GRID = np.array([0.3, 0.5, 0.7, 0.9, 1.1])
V0_GRID = np.array([5.0, 8.0, 11.0])
N_PSI, N_PHI, N_U = 48, 24, 40
GH_X, GH_W = np.polynomial.hermite_e.hermegauss(20)
GH_W = GH_W / GH_W.sum()
I_X, I_W = np.polynomial.hermite_e.hermegauss(5)
I_W = I_W / I_W.sum()


def mean_psi_deg(kappa):
    if kappa < 1e-6:
        return 90.0
    u = np.linspace(0, np.pi, 20000)
    w = np.sin(u) * np.exp(kappa * (np.cos(u) - 1.0))
    return float(np.degrees(np.trapezoid(u * w, u) / np.trapezoid(w, u)))


def fisher_cos_psi_nodes(kappa):
    """Equal-probability (midpoint-quantile) nodes of cos(psi) under Fisher(kappa)."""
    q = (np.arange(N_PSI) + 0.5) / N_PSI
    if kappa < 1e-6:
        return 1.0 - 2.0 * q
    return 1.0 + np.log(1.0 - q * (1.0 - np.exp(-2.0 * kappa))) / kappa


def sin_istar_histograms(inc_deg, inc_err_deg):
    """For each star and kappa: weights of sin(i_star) on N_U bins (quadrature over psi, phi, i_orb)."""
    edges = np.linspace(0, 1, N_U + 1)
    centers = 0.5 * (edges[1:] + edges[:-1])
    phi = (np.arange(N_PHI) + 0.5) / N_PHI * 2 * np.pi
    H = np.zeros((len(KAPPAS), len(inc_deg), N_U))
    for ik, kap in enumerate(KAPPAS):
        cpsi = fisher_cos_psi_nodes(kap)
        spsi = np.sqrt(np.clip(1 - cpsi ** 2, 0, None))
        for n in range(len(inc_deg)):
            acc = np.zeros(N_U)
            for x, w in zip(I_X, I_W):
                i = np.radians(np.clip(inc_deg[n] + inc_err_deg[n] * x, 0, 180))
                ci = np.cos(i) * cpsi[:, None] + np.sin(i) * spsi[:, None] * np.cos(phi)[None, :]
                si = np.sqrt(np.clip(1 - ci ** 2, 0, 1)).ravel()
                acc += w * np.histogram(si, bins=edges)[0] / si.size
            H[ik, n] = acc
    return H, centers


def per_star_lik(vb, sig, tnorm, u):
    """L[n, j, a, b, s, v0]: likelihood of star n given sin(i_star)=u_j and hyper-parameters."""
    N = len(vb)
    L = np.zeros((N, len(u), len(A_GRID), len(B_GRID), len(S_GRID), len(V0_GRID)))
    for ia, a in enumerate(A_GRID):
        for ib, b in enumerate(B_GRID):
            mu = a + b * tnorm  # (N,)
            for i_s, s in enumerate(S_GRID):
                v = np.exp(mu[:, None] + s * GH_X[None, :])  # (N, GH)
                for iv, v0 in enumerate(V0_GRID):
                    vmod = np.sqrt((v[:, None, :] * u[None, :, None]) ** 2 + v0 ** 2)  # (N, U, GH)
                    pdf = np.exp(-0.5 * ((vb[:, None, None] - vmod) / sig[:, None, None]) ** 2) / sig[:, None, None]
                    L[:, :, ia, ib, i_s, iv] = (pdf * GH_W[None, None, :]).sum(axis=2)
    return L


def infer(df, label):
    vb = df["vbroad"].values.astype(float)
    sig = np.sqrt(df["vbroad_error"].fillna(0.15 * df["vbroad"]).values.astype(float) ** 2 + (0.15 * vb) ** 2)
    sig = np.maximum(sig, 1.5)
    tnorm = (df["teff_phot"].values - 6500.0) / 500.0
    H, u = sin_istar_histograms(df["inclination"].values, df["inclination_error"].values)
    L = per_star_lik(vb, sig, tnorm, u)                     # (N, U, a, b, s, v0)
    logZ = np.zeros(len(KAPPAS))
    for ik in range(len(KAPPAS)):
        ls = np.log(np.einsum("nj,nj...->n...", H[ik], L) + 1e-300).sum(axis=0)   # (a, b, s, v0)
        m = ls.max()
        logZ[ik] = m + np.log(np.mean(np.exp(ls - m)))       # flat prior over the nuisance grid
    psi = np.array([mean_psi_deg(k) for k in KAPPAS])
    # Prior uniform in <psi> over [0.7, 90] deg: weight each kappa node by its <psi> interval
    order = np.argsort(psi)
    p_s, z_s = psi[order], logZ[order]
    dpsi = np.gradient(p_s)
    post = np.exp(z_s - z_s.max()) * dpsi
    post /= post.sum()
    cdf = np.cumsum(post)
    q = {k: float(np.interp(v, cdf, p_s)) for k, v in [("p05", 0.05), ("p16", 0.16), ("p50", 0.5), ("p84", 0.84), ("p95", 0.95)]}
    # Evidence ratio: aligned-or-isotropic family (uniform <psi> prior) vs pure isotropy
    log_bf = float(np.log(np.sum(np.exp(z_s - z_s.max()) * dpsi) / np.sum(dpsi)) + z_s.max() - logZ[0])
    out = {"label": label, "n": int(len(df)), "kappa": KAPPAS.tolist(), "mean_psi_deg": psi.tolist(),
           "dlogZ_vs_iso": (logZ - logZ[0]).tolist(), "psi_quantiles_deg": q, "log_bayes_factor_vs_iso": log_bf}
    print(f"[{label}] N={len(df)}  <psi> 5/50/95% = {q['p05']:.1f}/{q['p50']:.1f}/{q['p95']:.1f} deg  "
          f"max dlogZ = {np.max(logZ - logZ[0]):+.2f}  ln BF(uniform <psi> vs iso) = {log_bf:+.2f}", flush=True)
    return out


def main():
    df = pd.read_csv(DATA_DIR / "vetted_wide_binaries_with_wd_fits.csv")
    hot = df["teff_phot"] >= 6250
    rng = np.random.default_rng(42)
    dyn = (df["m2_lower"] > 0.42) & (df["m2_lower"] <= 1.2) & (df["m2_upper"] <= 1.4)
    single = df["dM_G0"] > -0.6
    no_sb2 = (df["rv_assumed_sb2"] == False) & (df["fraction_double_lined"] == 0)  # noqa: E712
    low_e_nonwd = df[hot & ~df["is_fuv_wd"] & (df["eccentricity"] < 0.15) & no_sb2]
    pops = [
        ("PURE WD+MS, Teff_phot >= 6250 K", df[df["is_pure_wd"] & hot]),
        ("PURE WD+MS, Teff_phot < 6000 K", df[df["is_pure_wd"] & (df["teff_phot"] < 6000)]),
        ("Draft-like WD-like FUV excess, >= 6250 K (no purity cuts)", df[df["is_fuv_wd"] & hot]),
        ("Non-WD hot, dyn + single + no SB2, e < 0.15 (random 300)",
         df[hot & ~df["is_fuv_wd"] & dyn & single & no_sb2 & (df["eccentricity"] < 0.15)].sample(n=300, random_state=1)),
        ("All non-WD hot, e < 0.15, no SB2 (random 300)", low_e_nonwd.sample(n=300, random_state=2)),
        ("All non-WD hot, e >= 0.55 (random 300)", df[hot & ~df["is_fuv_wd"] & (df["eccentricity"] >= 0.55)].sample(n=300, random_state=3)),
    ]
    results = [infer(sub.dropna(subset=["vbroad", "inclination", "teff_phot"]), lbl) for lbl, sub in pops]
    with open(DATA_DIR / "gpu_fisher_obliquity_posteriors.json", "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print("Saved data/gpu_fisher_obliquity_posteriors.json")


if __name__ == "__main__":
    main()

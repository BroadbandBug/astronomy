"""Empirically identify the parameter order of the DR4 nss_two_body_orbit `correlations` vector.

Diagnostics (median correlation over many solutions in each subset):
  * near-circular orbits (e < 0.08): omega and T0 are degenerate      -> |corr| ~ 1
  * face-on orbits: omega and Omega are degenerate; the sign flips between prograde (i < 25 deg, ~ -1)
    and retrograde (i > 155 deg, ~ +1)
  * face-on orbits: a0 and i correlate with a sign that flips the same way
  * long periods (P > 1500 d, beyond full phase coverage): a0 correlates with P and with e
"""
import numpy as np
import pyvo

from orbit_physics import CORR_INDEX, unpack_corr

svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")


def main():
    for st, (n, idx) in CORR_INDEX.items():
        t = svc.run_sync(f"""SELECT TOP 1500 correlations, eccentricity, inclination, period FROM gaiadr4.nss_two_body_orbit
                             WHERE solution_type = '{st}' AND significance > 20""").to_table().to_pandas()
        t = t[[len(v) == n * (n - 1) // 2 for v in t["correlations"]]]
        C = np.array([unpack_corr(np.ma.filled(np.ma.asarray(v, float), np.nan), n) for v in t["correlations"]])

        def med(mask, a, b):
            return float(np.nanmedian(C[mask.values][:, idx[a], idx[b]]))

        lowe, pro, ret, longp = t.eccentricity < 0.08, t.inclination < 25, t.inclination > 155, t.period > 1500
        print(f"{st} (N={len(t)}):")
        print(f"  corr(omega, T0)  e<0.08      = {med(lowe, 'arg_periastron', 't_periastron'):+.2f}   (expect ~ +1)")
        print(f"  corr(omega, Omega) prograde  = {med(pro, 'arg_periastron', 'pos_ascending_node'):+.2f}   (expect ~ -1)")
        print(f"  corr(omega, Omega) retrograde= {med(ret, 'arg_periastron', 'pos_ascending_node'):+.2f}   (expect ~ +1)")
        print(f"  corr(a0, i) prograde/retro   = {med(pro, 'semi_major_axis', 'inclination'):+.2f} / {med(ret, 'semi_major_axis', 'inclination'):+.2f}  (opposite signs)")
        print(f"  corr(a0, P) P>1500 d         = {med(longp, 'semi_major_axis', 'period'):+.2f}   (expect > 0.5)")
        print(f"  corr(a0, e) P>1500 d         = {med(longp, 'semi_major_axis', 'eccentricity'):+.2f}")
        if st == "Orbital":
            print(f"  draft code a0 slot (index 11) vs omega, e<0.08 = {float(np.nanmedian(C[lowe.values][:, 11, 6])):+.2f}  (it is T0)")


if __name__ == "__main__":
    main()

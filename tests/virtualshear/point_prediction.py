# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
#
# Author: Sia Zamani
"""Plane-strain prediction of a direct shear test for the virtual shear box (WP CAL.5a,
decision 0220): simple shear at constant normal stress at one material point.

Until the point driver celPointTest (WP CAL.1) is in, the Python driver of
prototype/constitutive (the same models as the C++ kernel, to 1e-14 in
tests/test_constitutive_cpp.sh) gives the curve; the closed form of Davis (1968)
for the ultimate state is printed beside it.

    python3 tests/virtualshear/point_prediction.py PHI PSI C SIGMA_N [E NU] [--model mc|dp]

Prints the ultimate tau/sigma of the point and of the closed form, one line of JSON.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "prototype", "constitutive"))
import driver  # noqa: E402
import models  # noqa: E402


def davis(phi, psi, c, sn):
    """tau/sigma on the zero-extension (horizontal) plane in plane strain."""
    p, s = math.radians(phi), math.radians(psi)
    k = math.cos(s) / (1 - math.sin(p) * math.sin(s))
    return math.sin(p) * k + c * math.cos(p) * k / sn


def point(phi, psi, c, sn, E=1e7, nu=0.3, model="mc", gamma=0.1, n=400):
    par = dict(E=E, nu=nu, phi=phi, psi=psi, c=c)
    if model == "dp":
        par["fit"] = "plane_strain"
        law = models.drucker_prager
    else:
        law = models.mohr_coulomb
    r = driver.simple_shear(law, par, sn, gamma, n)
    s = r["sigma"]
    ratio = s[:, 3] / -s[:, 1]
    return dict(point=float(abs(ratio[-1])), peak=float(abs(ratio).max()))


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("--")]
    model = "dp" if "--model" in sys.argv and sys.argv[sys.argv.index("--model") + 1] == "dp" \
        else "mc"
    a = [x for x in a if x not in ("mc", "dp")]
    phi, psi, c, sn = (float(x) for x in a[:4])
    E = float(a[4]) if len(a) > 4 else 1e7
    nu = float(a[5]) if len(a) > 5 else 0.3
    out = point(phi, psi, c, sn, E, nu, model)
    out["davis"] = davis(phi, psi, c, sn)
    print(json.dumps(out))

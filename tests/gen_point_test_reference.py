# Author: Sia Zamani, first version 2026-12-31, celFoam 2.4.0 of 2026-12-31
"""WP CAL.1: reference curves of the Python single-point driver for the C++ point driver.

prototype/constitutive/driver.py drives the WP 1.4 Python models along oedometer,
triaxial and simple shear paths with mixed strain and stress control. This script writes
the curves it finds; tests/constitutive/pointTestCheck.C runs the same tests through the
C++ point driver (celPointDriver) and the C++ kernel and compares them. Both drivers
iterate to a relative tolerance of 1e-12 here.

Usage: python3 gen_point_test_reference.py <output file>

File format, one record per line, numbers with 17 significant digits:

    case <name> <model> <n> <key> <value> ...   (n parameter pairs, C++ names)
    option <key> <word>                         (zero or more)
    path oedometer <eps_zz> <steps>
    path triaxial <p_conf> <eps_axial> <steps>  (drained, radial stress held)
    path simpleShear <sigma_n> <gamma> <steps>  (drained, sigma_yy held)
    row <eps 6> <sigma 6>                       (steps + 1 rows, the first is the start)
    end
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "prototype", "constitutive"))

import driver  # noqa: E402
import models  # noqa: E402

PY_MODELS = {
    "linearElastic": models.linear_elastic,
    "vonMises": models.von_mises,
    "druckerPrager": models.drucker_prager,
    "mohrCoulomb": models.mohr_coulomb,
}
CPP_PARAM = {"sigma_t": "sigmaT"}
TOL = 1e-12

DP = dict(E=20e6, nu=0.3, phi=30.0, c=10e3, psi=5.0)
DP0 = dict(E=10e6, nu=0.25, phi=35.0, c=0.0, psi=0.0)
MC = dict(E=20e6, nu=0.3, phi=30.0, c=10e3, psi=10.0)
MC0 = dict(E=10e6, nu=0.25, phi=35.0, c=0.0, psi=2.0)

# name, model, params, path, path arguments
CASES = [
    ("elastic_oedometer", "linearElastic", dict(E=10e6, nu=0.3), "oedometer", (-0.01, 20)),
    ("vonMises_triaxial", "vonMises", dict(E=200e9, nu=0.3, sigma_y=250e6, H=1e9),
     "triaxial", (50e6, -0.01, 50)),
    ("dp_comp_triaxial", "druckerPrager", dict(DP, fit="compression"),
     "triaxial", (100e3, -0.05, 100)),
    ("dp_ext_triaxial_ext", "druckerPrager", dict(DP, fit="extension"),
     "triaxial", (200e3, 0.03, 100)),
    ("dp0_comp_oedometer", "druckerPrager", dict(DP0, fit="compression"),
     "oedometer", (-0.02, 50)),
    ("dp_ps_simple_shear", "druckerPrager", dict(DP, fit="plane_strain"),
     "simpleShear", (100e3, 0.05, 100)),
    ("mc_triaxial", "mohrCoulomb", MC, "triaxial", (100e3, -0.05, 100)),
    ("mc_triaxial_ext", "mohrCoulomb", MC, "triaxial", (100e3, 0.03, 100)),
    ("mc0_triaxial", "mohrCoulomb", MC0, "triaxial", (50e3, -0.05, 100)),
    ("mc0_simple_shear", "mohrCoulomb", MC0, "simpleShear", (100e3, 0.05, 100)),
    ("mc_tension_triaxial_ext", "mohrCoulomb", dict(MC, sigma_t=5e3),
     "triaxial", (10e3, 0.02, 100)),
]


def fmt(x):
    return "%.17g" % x


def main(out):
    with open(out, "w") as f:
        for name, model, params, path, args in CASES:
            num = {CPP_PARAM.get(k, k): v for k, v in params.items() if not isinstance(v, str)}
            words = {k: v for k, v in params.items() if isinstance(v, str)}
            f.write("case %s %s %d %s\n" % (name, model, len(num), " ".join(
                "%s %s" % (k, fmt(v)) for k, v in num.items())))
            for k, v in words.items():
                f.write("option %s %s\n" % (k, v))
            m = PY_MODELS[model]
            if path == "oedometer":
                eps, n = args
                r = driver.uniaxial_strain(m, params, eps, n, tol=TOL)
                f.write("path oedometer %s %d\n" % (fmt(eps), n))
            elif path == "triaxial":
                p, eps, n = args
                r = driver.triaxial(m, params, p, eps, n, extension=eps > 0, tol=TOL)
                f.write("path triaxial %s %s %d\n" % (fmt(p), fmt(eps), n))
            else:
                sn, g, n = args
                r = driver.simple_shear(m, params, sn, g, n, tol=TOL)
                f.write("path simpleShear %s %s %d\n" % (fmt(sn), fmt(g), n))
            for e, s in zip(r["eps"], r["sigma"]):
                f.write("row %s %s\n" % (" ".join(map(fmt, e)), " ".join(map(fmt, s))))
            f.write("end\n")
    print("wrote %d reference curves to %s" % (len(CASES), out))


if __name__ == "__main__":
    main(sys.argv[1])

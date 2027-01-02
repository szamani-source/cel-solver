#!/usr/bin/env python3
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""Read a virtual shear box or wall-shear test (setup-tool templates shearBox and
wallShear, WP CAL.5a, decision 0220) and compare it with the closed form.

    python3 tools/virtual_shear.py CASE [--json] [--csv FILE]

The force that shears the sample is the force of the material on the frame
plates and the loading platen (postProcessing/bodyForces.dat, written every
step), with its sign turned; the normal force is the dead load on the platen
(normalStress x width x depth), plus, with gravity, the platen's weight and the
weight above the shear plane (shear box) or of the whole block (wall shear). Their ratio is tau/sigma; travel is the frame's
movement from shearStart.

Reported values:
  peak      largest tau/sigma
  residual  mean tau/sigma over the last third of the travel (the plateau)
  expected  closed form:
            shear box: a horizontal shear band in plane strain (Davis 1968):
              tau/sigma = sin(phi) cos(psi) / (1 - sin(phi) sin(psi))
                          + c cos(phi) cos(psi) / (1 - sin(phi) sin(psi)) / sigma
              (Mohr-Coulomb; Drucker-Prager with fit plane_strain has the same
              plane-strain strength); with psi = phi it is tan(phi) + c/sigma,
              with psi = 0 it is sin(phi) + c cos(phi)/sigma.
            wall shear: tan(wall friction), or the material's own value above
              if that is lower (the block then shears just above the wall).
"""
import json
import math
import os
import sys


def closed_form(lt):
    """tau/sigma the material law gives on a horizontal band in plane strain."""
    phi, psi = math.radians(lt["phi"]), math.radians(lt["psi"])
    den = 1 - math.sin(phi) * math.sin(psi)
    k = math.cos(psi) / den
    return math.sin(phi) * k + lt["c"] * math.cos(phi) * k / normal_stress(lt)


def normal_stress(lt):
    """Mean normal stress on the shear plane (Pa)."""
    above = lt["height"] - lt.get("splitHeight", 0.0)
    area = lt["width"] * lt["depth"]
    return (lt["normalStress"] + lt["gravity"] * lt["rho"] * above
            + lt["gravity"] * lt.get("platenMass", 0.0) / area)


def expected(lt):
    mat = closed_form(lt)
    if lt["test"] == "wallShear":
        wall = math.tan(math.radians(lt["wallFriction"]))
        return min(wall, mat), ("wall" if wall <= mat else "material")
    return mat, "material"


def frame_travel(lt, t):
    """Frame movement (m) at time t: zero to shearStart, ramp, then speed."""
    t0, tr, v = lt["shearStart"], lt["shearRamp"], lt["shearSpeed"]
    if t <= t0:
        return 0.0
    if tr > 0 and t < t0 + tr:
        return 0.5 * v * (t - t0) ** 2 / tr
    return v * (t - t0 - 0.5 * tr)


def read(case):
    meta = json.load(open(os.path.join(case, "system", "celSetup.json")))
    lt = meta.get("labTest")
    if not lt:
        raise SystemExit(f"{case}: not a shearBox or wallShear case (no labTest in "
                         "system/celSetup.json)")
    f = os.path.join(case, "postProcessing", "bodyForces.dat")
    head, rows = None, []
    for line in open(f):
        if line.startswith("#"):
            head = line[1:].split("(")[0].split()
            continue
        p = line.split()
        if len(p) == len(head):
            rows.append([float(x) for x in p])
    cols = [head.index(b + "_Fx") for b in lt["bodies"]]
    area = lt["width"] * lt["depth"]
    fn = normal_stress(lt) * area
    out = []
    for r in rows:
        t = r[0]
        fx = -sum(r[c] for c in cols)
        out.append((t, frame_travel(lt, t), fx / area, fx / fn))
    return lt, out


def summarise(lt, data):
    sh = [d for d in data if d[1] > 0]
    exp, gov = expected(lt)
    if not sh:
        return dict(expected=exp, governs=gov, travel=0.0)
    dmax = sh[-1][1]
    tail = [d[3] for d in sh if d[1] >= 2 * dmax / 3]
    res = sum(tail) / len(tail)
    peak = max(sh, key=lambda d: d[3])
    return dict(test=lt["test"], normalStress=normal_stress(lt), travel=dmax,
                peak=peak[3], peakTravel=peak[1], residual=res,
                residualSpread=max(tail) - min(tail), expected=exp, governs=gov,
                error=res / exp - 1,
                phiMobilised=math.degrees(math.atan(res)))


def main(argv):
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    case = argv[0]
    lt, data = read(case)
    s = summarise(lt, data)
    if "--csv" in argv:
        with open(argv[argv.index("--csv") + 1], "w") as f:
            f.write("t,travel,tau,ratio\n")
            for d in data:
                f.write(",".join(repr(x) for x in d) + "\n")
    if "--json" in argv:
        print(json.dumps(s))
        return 0
    print(f"{lt['test']}: normal stress {s.get('normalStress', 0) / 1e3:.4g} kPa, "
          f"travel {s['travel'] * 1e3:.3g} mm")
    if "residual" in s:
        print(f"  tau/sigma peak {s['peak']:.4f} at {s['peakTravel'] * 1e3:.3g} mm, "
              f"residual {s['residual']:.4f} (spread {s['residualSpread']:.4f}, last third)")
        print(f"  closed form ({s['governs']}) {s['expected']:.4f}: residual off by "
              f"{100 * s['error']:+.2f} %")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

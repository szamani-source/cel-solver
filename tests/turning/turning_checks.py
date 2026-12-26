# Author: Sia Zamani, first version 2026-12-22, celFoam 2.3.0 of 2026-12-26
"""Material turning along a rounded silo wall (decision 0158).

The rounded transition of the Couto silo (radius 50 mm) on the axisymmetric
wedge, filled with a weightless elastic material on frictionless walls. The
velocity is a rigid turning in the plane about the centre of the rounding, so
the material slides exactly along the wall and has no strain rate in the
plane; only the hoop rate u_r/r is not zero. One tiny step then gives the
strain rate the scheme computes in every cell. Before the correction the wall
cells read a third of the turning rate as a false squeeze and shear.
"""
import glob
import math
import os
import re
import shutil
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "../hopper"), os.path.join(here, "../void")]
os.environ["CEL_DP_FIT"] = "plane_strain"
import buffered_case as bc  # noqa: E402
import void_checks as vc  # noqa: E402

OMEGA = 3.0  # 1/s: 150 mm/s on the 50 mm radius, as in the discharging silo
DT = 1e-7
FINE = dict(h_top=0.012, head_rows=6, ncols=58, wall_ratio=0.25,
            h_hop=0.004, outlet_wall_ratio=1.0)


def build(work, name, wall, fine):
    """wall: 'stl' (cut cells) or 'patch' (the same wall as a mesh patch)."""
    keep = bc.offset_path
    if wall == "patch":
        bc.offset_path = lambda p, d: keep(
            p, 0.0 if abs(d - 0.5*bc.TS) < 1e-12 else d)
    check = dict(tEnd=DT, maxCo=0.4, writeTimes=[DT], tOpen=0.5)
    try:
        p, c = bc.aligned_buffered_case(
            work, name, "dp", check, nProcs=1,
            n_buf=6 if wall == "patch" else 4, **(FINE if fine else {}))
    finally:
        bc.offset_path = keep
    mat = f"{p}/constant/materialProperties"
    if wall == "patch":
        os.remove(f"{p}/constant/rigidBodies")
        shutil.rmtree(f"{p}/constant/triSurface")
        f = f"{p}/system/blockMeshDict"
        t = open(f).read()
        t = "\n".join(
            line for line in t.split("\n")
            if not re.match(r"\s*hex \((3 6 7 4|4 7 8 5) ", line)
            and not re.match(r"\s*polyLine (6 7|12 13) ", line))
        t = t[:t.index("boundary\n(")] + """boundary
(
    outlet { type patch; faces ((0 3 9 0)); }
    hopperWall { type patch; faces ((3 4 10 9)); }
    right { type patch; faces ((4 5 11 10)); }
    top { type patch; faces ((2 5 11 2)); }
    front { type wedge; faces ((0 1 4 3) (1 2 5 4)); }
    back { type wedge; faces ((0 9 10 1) (1 10 11 2)); }
    axis { type empty; faces ((0 1 1 0) (1 2 2 1)); }
);
"""
        open(f, "w").write(t)
        t = open(mat).read()
        t = t[:t.index("walls\n{")] + (
            "walls\n{\n    right { friction 0; }\n"
            "    hopperWall { friction 0; }\n    top { friction 0; }\n}\n"
        ) + t[t.index("outlets"):]
        open(mat, "w").write(t)
    open(mat, "a").write("linearWalls yes;\n")
    for f in (mat, f"{p}/constant/rigidBodies"):
        if os.path.exists(f):
            t = open(f).read()
            t = re.sub(r"^c 0;", "c 1e12;", t, flags=re.M)
            t = re.sub(r"friction [0-9.e+-]+;", "friction 0;", t)
            open(f, "w").write(t)
    f = f"{p}/constant/g"
    t = re.sub(r"^value.*", "value (0 0 0);", open(f).read(), flags=re.M)
    open(f, "w").write(t)
    centre = turning_centre(c)
    open(f"{p}/system/voidCheckDict", "a").write(
        f"turning ({OMEGA} {centre[0]!r} {centre[1]!r});\n")
    vc.run(p, 1)
    return p, centre


def turning_centre(c):
    """Centre of the rounding (buffered_case.outer_path) in the cell plane."""
    b = math.radians(c["beta"])
    s = 1/math.cos(b)
    yt = (c["R"] - bc.R_TRANS - c["Rout"] + bc.R_TRANS*s)/math.tan(b)
    return (c["R"] - bc.R_TRANS)*math.cos(math.radians(2.5)), yt


def rates(p, centre):
    """Angle [deg], distance from the wall [m] and in-plane strain rates
    (normal, along, shear) and the largest of the three, of cells filled and
    within 25 mm of the rounded wall."""
    a = np.loadtxt(glob.glob(f"{p}/cells_*.dat")[0])
    x, y = a[:, 0], a[:, 1]
    op = a[:, 10] if a.shape[1] > 10 else np.ones(len(a))
    E, nu = 10.674e6, 0.3
    G, K = E/(2*(1 + nu)), E/(3*(1 - 2*nu))
    s = a[:, 6:10]/DT
    pr = (s[:, 0] + s[:, 1] + s[:, 3])/3
    Dxx = (s[:, 0] - pr)/(2*G) + pr/(3*K)
    Dyy = (s[:, 1] - pr)/(2*G) + pr/(3*K)
    Dxy = s[:, 2]/(2*G)
    r = np.hypot(x - centre[0], y - centre[1])
    th = np.arctan2(y - centre[1], x - centre[0])
    c, sn = np.cos(th), np.sin(th)
    nn = Dxx*c*c + Dyy*sn*sn + 2*Dxy*c*sn
    tt = Dxx*sn*sn + Dyy*c*c - 2*Dxy*c*sn
    nt = (Dyy - Dxx)*c*sn + Dxy*(c*c - sn*sn)
    # The ends of the arc belong to the straight walls
    deg = np.degrees(th)
    m = (op > 0) & (a[:, 2] > 0.5) & (deg > -31) & (deg < -4) \
        & (bc.R_TRANS - r < 0.025)
    out = np.c_[deg, bc.R_TRANS - r, nn, tt, nt][m]
    return out, np.abs(out[:, 2:]).max()


def main():
    work = sys.argv[1]
    # Limits as fractions of the turning rate; before the correction the
    # error was 0.37 to 0.40 on every mesh
    cases = [("patch12", "patch", False, 0.10), ("stl12", "stl", False, 0.10),
             ("patch4", "patch", True, 0.02), ("stl4", "stl", True, 0.04)]
    ok = True
    for name, wall, fine, limit in cases:
        p, centre = build(work, name, wall, fine)
        out, worst = rates(p, centre)
        w = out[np.argmax(np.abs(out[:, 2:]).max(axis=1))]
        good = len(out) > 3 and worst <= limit*OMEGA
        ok = ok and good
        print(f"{name:8s} {len(out):3d} cells  largest false strain rate "
              f"{worst:.3f} 1/s = {worst/OMEGA:.3f} of the turning rate "
              f"(limit {limit}) at {w[0]:.0f} deg, {1e3*w[1]:.1f} mm from "
              f"the wall  {'ok' if good else 'FAIL'}")
    print("PASS: material turning along a rounded wall has no false strain"
          if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

"""Decision 0142 done-when: a flat-bottom cylindrical silo at rest on the
axisymmetric wedge gives the same wall stress with STL walls as with mesh-patch
walls, wherever the STL wall cuts the mesh.

Silo R = 0.1 m, filled to 0.6 m, outlet closed, Couto material, wall friction
0.2, 6.25 mm columns, 5 mm rows; gravity ramp 0.1 s, damping 100 1/s, 0.3 s.
Four runs side by side (one core each):

  patch    mesh-patch wall and floor (the reference, decision 0061)
  line     STL wall on a mesh line (R = 0.1)
  quarter  STL wall a quarter cell into a column (R = 0.1015625): the wall
           cell is a small cell mixed with its neighbour
  off      as line with wallStressExtrapolation no (the old behaviour)

Checks, in the wall column of cells:
1. At rest: mean downward speed between 0.2 and 0.5 m below 0.01 mm/s in
   patch, line and quarter (0.002 to 0.005; 0.042 without the extrapolation).
2. Wall normal stress from 5 to 45 mm above the floor within 6 % of the patch
   run for line and quarter (about 9 % above it without the extrapolation).
   The row the floor cuts is left out: with the wall a quarter cell in, the
   corner cell is a group of several small cells that gets no slope
   (decision 0142) and reads 48 % high in that one cell.
3. The off run still creeps (above 0.03 mm/s): the test sees the defect.

    python3 stl_rest_checks.py WORKDIR
"""
import glob
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
THETA = math.radians(2.5)
T_END = 0.3
RUNS = {
    "patch": dict(FLAT_R="0.1", FLAT_WALL="patch"),
    "line": dict(FLAT_R="0.1"),
    "quarter": dict(FLAT_R="0.1015625"),
    "off": dict(FLAT_R="0.1", FLAT_RULES_EXTRA="wallStressExtrapolation no;\\n"),
}


def wall_column(case, R):
    files = glob.glob(f"{case}/cells_{T_END}.dat*")
    a = np.vstack([np.loadtxt(f) for f in files])
    r, y = a[:, 0]/math.cos(THETA), a[:, 1]
    inside = (a[:, 2] > 0.5) & (r < R)
    rw = r[inside].max()
    col = inside & (np.abs(r - rw) < 1e-4)
    mid = col & (y > 0.2) & (y < 0.5)
    low = col & (y > 0.005) & (y < 0.045)
    return -a[mid, 5].mean()*1e3, -a[low, 6].mean()/1e3


def main(work):
    procs = {}
    for name, env in RUNS.items():
        e = dict(os.environ, FLAT_H="0.6", FLAT_Y0="-0.0225", FLAT_INSET="0.008", **env)
        procs[name] = subprocess.Popen(
            [sys.executable, os.path.join(HERE, "flat_silo.py"), f"{work}/{name}",
             "run", f"tend={T_END}", "topen=9"],
            env=e, stdout=open(f"{work}/log.{name}", "w"), stderr=subprocess.STDOUT)
    fail = False
    for name, p in procs.items():
        if p.wait() != 0:
            print(f"FAIL: run {name} stopped, see {work}/log.{name}")
            fail = True
    if fail:
        return 1
    res = {n: wall_column(f"{work}/{n}/flat_mc", float(RUNS[n]["FLAT_R"])) for n in RUNS}
    ref = res["patch"][1]
    for n, (creep, sn) in res.items():
        print(f"{n:8s} creep {creep:7.4f} mm/s   wall stress at the floor {sn:6.3f} kPa"
              f"   ({100*(sn/ref - 1):+5.1f} % of patch)")
    for n in ("patch", "line", "quarter"):
        if abs(res[n][0]) > 0.01:
            print(f"FAIL: {n} wall column creeps at {res[n][0]:.4f} mm/s (limit 0.01)")
            fail = True
    for n in ("line", "quarter"):
        if abs(res[n][1]/ref - 1) > 0.06:
            print(f"FAIL: {n} wall stress at the floor {res[n][1]:.3f} kPa, patch {ref:.3f} (limit 6 %)")
            fail = True
    if res["off"][0] < 0.03:
        print(f"FAIL: the run without extrapolation is at rest ({res['off'][0]:.4f} mm/s): "
              "the test no longer sees the defect")
        fail = True
    print("FAIL" if fail else "PASS: STL walls at rest match mesh-patch walls on the wedge")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))

# Author: Sia Zamani, first version 2026-12-30, celFoam 2.4.0 of 2026-12-31
"""Stress peak at the hopper corner of a silo at rest stays where it is (decision 0206).

A silo of 6 m with a sharp corner between cylinder and cone settles with its outlet closed. The
stress normal to the wall jumps down at the corner. Up to version 2.3.0 the damping of the stress
waves also acted on that steady jump: the peak below the corner sank and moved down the cone, and
the stress just above the corner rose, a little further in every step ("fish hooks" in the wall
stress, longer the longer the run).

Two runs of the same case on 0.15 m cells, 1.5 s each: the default with `rules: recommended`, and
with `stressJumpVelocity 1` (as version 2.3.0). The reference is the finite element model of
tests/validation/silo/rest_fe.py for the same silo, which shares no code with the solver. Compared
is the stress normal to the wall in the wall cells, mean over 1 to 3 cells below and above the
corner.

Gravity comes on over 0.5 s, a little more than one period of the bed, 4 H/c = 0.39 s (decision
0229). Until 2.4.0 the test took 0.1 s: the bed then overshot and kept 10 % too much stress on all
of the wall, which hid that the scheme smeared 10 % away below the corner.

1. The default does not change by more than 2 % between 0.75 and 1.5 s after the start;
2. it lies within 5 % of the finite element model below the corner and within 10 % above it, where
   the stress has its dip (decision 0228; version 2.4.0: 16 %); above the corner it is at most 60 % as far above
   that model as version 2.3.0;
3. the case with `stressJumpVelocity 1` does change by more (so the check sees the fault);
4. 3 to 4 m above the corner both runs agree within 3 %;
5. at the end every cell of the default run is as dense as its pressure says, within 0.05 %
   (decision 0210; without it 0.11 % after 1.5 s and 0.4 % after 6 s).

About 5 minutes on two processors.

    corner_creep_checks.py WORK
"""
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "../..")
sys.path.insert(0, os.path.join(HERE, "../validation/silo"))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import density_check  # noqa: E402
import rest_fe as fe  # noqa: E402

R, R_OUT, ANGLE, H_CYL = 3.0, 1.5, math.radians(25), 6.0
RHO, MU, PHI, E = 1500.0, 0.35, 35.0, 10e6
Y_CORNER = (R - R_OUT) / math.tan(ANGLE)
CELL = 0.15
EARLY, LATE = "0.75", "1.5"

CASE = f"""case: case
template: conicalHopper
geometry:
  diameter: {2 * R}
  cylinderHeight: {H_CYL}
  hopperAngle: {math.degrees(ANGLE)}
  outletDiameter: {2 * R_OUT}
  fillHeight: top
walls:
  thickness: {2 * CELL}
  filletTransition: 0.002
  filletOutlet: 0.05
  spout: {CELL}
  frictionCoefficient: {MU}
mesh:
  columns: {round(R / CELL)}
  outletCell: {CELL}
  hopperTopCell: {CELL}
  topCell: {CELL}
  bufferCell: {CELL}
material:
  model: druckerPrager
  fit: plane_strain
  rho: {RHO}
  E: {E}
  nu: 0.3
  phi: {PHI}
  psi: 1.0
  c: 0
  d: 0.004
  rules: recommended
run:
  openTime: 10
  endTime: {LATE}
  writeInterval: 0.25
  damping: 20
  gravityRamp: 0.5
  nProcs: 1
"""


def run(path, extra):
    """Set the case up with the setup tool, add `extra` to its material and run it."""
    os.makedirs(path)
    with open(f"{path}/case.yaml", "w") as f:
        f.write(CASE)
    subprocess.run([sys.executable, f"{ROOT}/tools/celSetup", "case.yaml", "case"], cwd=path,
                   check=True, stdout=subprocess.DEVNULL)
    case = f"{path}/case"
    with open(f"{case}/constant/materialProperties", "a") as f:
        f.write(extra)
    for cmd, log in ((["postProcess", "-time", "0", "-func", "writeCellCentres"], "log.centres"),
                     (["celFoam"], "log.celFoam")):
        with open(f"{case}/{log}", "w") as f:
            if subprocess.run(cmd, cwd=case, stdout=f, stderr=subprocess.STDOUT).returncode:
                raise RuntimeError(f"{cmd[0]} failed, see {case}/{log}")
    return case


def field(path):
    """Values of a non-uniform field file of OpenFOAM in ascii, one row per cell."""
    with open(path) as f:
        text = f.read()
    m = re.search(r"internalField\s+nonuniform[^\n]*\n(\d+)\s*\n\(\n(.*?)\n\)", text, re.S)
    return np.array(m.group(2).replace("(", "").replace(")", "").split(), float).reshape(
        int(m.group(1)), -1)


def normal(rr, zz, rz, y):
    """Pressure on the wall at the heights y [kPa] from stresses positive in tension [Pa]."""
    c, s = math.cos(ANGLE), math.sin(ANGLE)
    return -np.where(y < Y_CORNER, rr * c * c + zz * s * s - 2 * rz * c * s, rr) / 1e3


def bands(y, p):
    """Mean pressure 1 to 3 cells below the corner, 1 to 3 above, and 3 to 4 m above."""
    z = y - Y_CORNER
    return np.array([p[(z > a) & (z < b)].mean()
                     for a, b in ((-3 * CELL, -CELL), (CELL, 3 * CELL), (3.0, 4.0))])


def solver(case, time):
    c, s = field(f"{case}/0/C"), field(f"{case}/{time}/sigma")
    alpha = field(f"{case}/{time}/alpha")[:, 0]
    r, y = np.hypot(c[:, 0], c[:, 2]), c[:, 1]
    wall = np.where(y < Y_CORNER, R_OUT + y * math.tan(ANGLE), R)
    k = (alpha > 0.5) & (wall - r < CELL) & (wall - r > -0.2 * CELL)
    return bands(y[k], normal(s[k, 0], s[k, 3], s[k, 1], y[k]))


def reference():
    """The same silo in the finite element model, half the cell size."""
    fe.R, fe.R_OUT, fe.ANGLE, fe.H_CYL, fe.Y_CORNER = R, R_OUT, ANGLE, H_CYL, Y_CORNER
    fe.RHO, fe.E, fe.PHI = RHO, E, math.radians(PHI)
    n = round(2 * R / CELL)
    y, dist, _, s = fe.solve(n, 9000, 1, MU)
    k = dist < CELL
    return bands(y[k], normal(s[k, 0], s[k, 1], s[k, 3], y[k]))


def report(name, ok, detail):
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {detail}", flush=True)
    return ok


def main():
    work = os.path.abspath(sys.argv[1])
    with ThreadPoolExecutor(3) as ex:
        ref = ex.submit(reference)
        new = ex.submit(run, f"{work}/default", "")
        old = ex.submit(run, f"{work}/old", "\nstressJumpVelocity 1;\n")
        ref, new, old = ref.result(), new.result(), old.result()
    a, b = solver(new, EARLY), solver(new, LATE)
    c, d = solver(old, EARLY), solver(old, LATE)
    print("pressure on the wall [kPa]    below the corner   above it   3 to 4 m above")
    for name, v in (("finite elements", ref), (f"default, {EARLY} s", a), (f"default, {LATE} s", b),
                    (f"as 2.3.0, {EARLY} s", c), (f"as 2.3.0, {LATE} s", d)):
        print(f"{name:28s} {v[0]:14.1f} {v[1]:12.1f} {v[2]:14.1f}")
    drift, drift_old = abs(b / a - 1)[:2].max(), abs(d / c - 1)[:2].max()
    ok = report("stress at the corner stays", drift < 0.02,
                f"largest change from {EARLY} to {LATE} s {100 * drift:.1f} % (limit 2 %)")
    ok &= report("below the corner as the finite elements", abs(b[0] / ref[0] - 1) < 0.05,
                 f"{b[0]:.1f} against {ref[0]:.1f} kPa ({100 * (b[0] / ref[0] - 1):+.1f} %, limit 5 %)")
    ok &= report("above the corner as the finite elements", abs(b[1] / ref[1] - 1) < 0.1,
                 f"{b[1]:.1f} against {ref[1]:.1f} kPa ({100 * (b[1] / ref[1] - 1):+.1f} %, limit 10 %)")
    ok &= report("above the corner less false stress", b[1] - ref[1] < 0.6 * (d[1] - ref[1]),
                 f"{b[1] - ref[1]:+.1f} kPa, version 2.3.0 {d[1] - ref[1]:+.1f} (limit 60 % of it)")
    ok &= report("the check sees the fault", drift_old > 0.04,
                 f"with stressJumpVelocity 1 the stress changes by {100 * drift_old:.1f} % (more than 4 %)")
    ok &= report("far from the corner no change", abs(b[2] / d[2] - 1) < 0.03,
                 f"{b[2]:.1f} against {d[2]:.1f} kPa (limit 3 %)")
    e = np.abs(density_check.error(new, LATE, RHO, E / (3 * (1 - 2 * 0.3)))).max()
    ok &= report("density as the pressure says", e < 5e-4,
                 f"largest difference {100 * e:.3f} % (limit 0.05 %)")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

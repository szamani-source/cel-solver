# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""WP SC.21 done-when check (decision 0222): next to the axis of an axisymmetric wedge mesh the
stress along the faces is exchanged as in the rest of the mesh.

A cylinder of 12 x 6 cells of 10 mm (a wedge of 5 degrees, the axis cells are prisms), full of
linear elastic material at rest. Gravity is 1e-12 m/s2: it tells which cells are side by side
and does nothing else. The columns start with their own vertical stress, which does not act on
the faces between them and is uniform along each column: without the exchange nothing changes.

1. The axis column starts with 1 kPa more than all others. After 400 steps it is less than a
   tenth of that apart from its neighbour. All columns agree within 1 % of the excess with the
   exchange written out here ring by ring.
2. The sum of the stress over the volume is kept to 1e-9, and the material stays at rest.
3. A parabola about the axis, the smooth shape there, is left alone to 1e-9: in all columns but
   the two at the wall, which have a neighbour on one side only.
4. Run 1 with 4 columns on four processors, one column each: the serial result to 1e-9.

    python3 axis_checks.py WORKDIR
"""

import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "void"))
sys.path.insert(0, os.path.join(HERE, "..", "wedge"))
import void_checks as vc  # noqa: E402
import wedge_checks as wc  # noqa: E402

NX, NY = 12, 6
A = 0.05                                    # stressExchange
MEAN, EXCESS, CURVE = -1.0e4, -1.0e3, -1.0e5     # Pa, Pa, Pa/m2
STEPS = 400
T, UMAX, SYY = 1, 9, 7
TINY = 1e-9


def case(work, name, nx=NX, n=1, column=None, curve=0.0, steps=STEPS):
    """runs it; start and end stress of each column and the history"""
    p = vc.make_case(f"{work}/{name}", nx, NY, vc.ELASTIC + f"stressExchange {A!r};\n",
                     {"fill": [0, -1, 1, 1], "U0": [0, 0, 0], "nSteps": steps}, nProcs=n)
    wc.wedge_mesh(p, 0.0, nx * vc.CELL, NY * vc.CELL, vc.CELL)
    mat = f"{p}/constant/materialProperties"            # the axis is no patch: no left wall
    with open(mat) as f:
        m = f.read()
    with open(mat, "w") as f:
        f.write(re.sub(r"\n *left .*", "", m))
    with open(f"{p}/constant/g") as f:
        g = f.read()
    with open(f"{p}/constant/g", "w") as f:
        f.write(re.sub(r"value.*", "value (0 -1e-12 0);", g))
    i = np.arange(nx)
    start = MEAN + curve * vc.CELL ** 2 * (i ** 2 + (i + 1) ** 2) / 2
    d = (f"stressColumns {{ width {vc.CELL!r}; slope 0; amplitude 0; outOfPlane no; "
         f"curve {curve!r}; ")
    if column == 0:         # all others less the excess, seen from a mean with it
        d += f"mean {MEAN + EXCESS!r}; step {-EXCESS!r}; stepAt {vc.CELL!r}; }}\n"
        start[0] += EXCESS
    else:
        d += f"mean {MEAN!r}; }}\n"
    with open(f"{p}/system/voidCheckDict", "a") as f:
        f.write(d)
    vc.run(p, n)
    s = vc.cells(p, n)[:, SYY].reshape(NY, nx)
    return start, s, vc.history(p)


def exchanged(s, dt, steps):
    """the exchange of decision 0168 on rings, written out: areas and volumes per radian and
    height, second differences with the areas of the faces, no stress through the axis"""
    n = len(s)
    h = vc.CELL
    face = h * np.arange(1, n)                          # radius of the faces between columns
    mid = h * (np.arange(n) + 0.5)
    c = math.sqrt(vc.E * (1 - vc.NU) / ((1 + vc.NU) * (1 - 2 * vc.NU)) / vc.RHO)
    s = s.copy()
    for _ in range(steps):
        q = face * np.diff(s) / h
        L = (np.append(q, 0) - np.append(0, q)) * h / mid
        L[-1] = 0                                       # the wall: one neighbour only
        x = dt * A * c * face * 0.25 * (L[:-1] - L[1:])
        s += (np.append(x, 0) - np.append(0, x)) / (mid * h)
    return s


def main():
    work = os.path.abspath(sys.argv[1])
    ok = True
    start, s, h = case(work, "axis", column=0)
    dt = h[-1, T] / STEPS
    want = exchanged(start, dt, STEPS)
    err = np.abs(s - want).max() / abs(EXCESS)
    left = np.abs(s[:, 0] - s[:, 1]).max() / abs(EXCESS)
    ok &= vc.report("axis column", err < 0.01 and abs(left) < 0.1,
                    f"1 axis column and its neighbour after {STEPS} steps: {100 * left:.1f} % of "
                    f"the excess apart (limit 10 %); columns against the sum written out: "
                    f"{100 * err:.3f} % (limit 1 %)")
    w = np.arange(NX) + 0.5
    ds = abs((s * w).sum() / ((start * w).sum() * NY) - 1)
    ok &= vc.report("sum", ds < TINY and h[:, UMAX].max() < 1e-9,
                    f"2 sum over the volume kept to {ds:.0e}, largest speed "
                    f"{h[:, UMAX].max():.0e} m/s (limits 1e-9)")
    start, s, _ = case(work, "parabola", curve=CURVE, steps=1)
    d = np.abs(s - start)[:, :-2].max() / abs(MEAN)
    ok &= vc.report("parabola", d < TINY, f"3 parabola unchanged to {d:.0e} (limit 1e-9)")
    _, a, _ = case(work, "serial", nx=4, column=0)
    _, b, _ = case(work, "parallel", nx=4, n=4, column=0)
    d = np.abs(a - b).max() / abs(EXCESS)
    ok &= vc.report("parallel", d < TINY, f"4 four processors as one to {d:.0e} (limit 1e-9)")
    print(f"Axis checks: {'ALL PASS' if ok else 'FAILED'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

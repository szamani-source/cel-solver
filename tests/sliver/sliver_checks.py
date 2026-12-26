# Author: Sia Zamani, first version 2026-12-13, celFoam 2.3.0 of 2026-12-26
"""WP L.10 done-when check (decision 0152): an isolated sliver that cannot
move stays inert.

A 10 x 10 box of 10 mm cells, T0 Mohr-Coulomb, gravity, and a single cell
in the middle filled to alpha 5e-9: nothing around it. Its fluxes are below
the remap's floor (1e-9 of a cell) at any speed it can reach in the run, so
it can never leave its cell. Before decision 0152 it kept its velocity and
gravity drove it to about g t in place (1.5 m/s by 0.15 s); the last bit of
the maths library decided whether such a sliver existed in test_inlet
(7.08 m/s with glibc 2.34's hypot).

Checks, to t = 0.15 s:
1. The sliver stays at rest: largest speed in the box at most 1e-6 m/s.
2. Its mass is kept: mass in the box constant to 1e-12.

    python3 sliver_checks.py WORKDIR
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "void"))
sys.path.insert(0, os.path.join(HERE, "..", "lagrange"))
import void_checks as vc  # noqa: E402

ALPHA = 5e-9
UMAX, MASS = 9, 2


def main():
    work = os.path.abspath(sys.argv[1])
    c = vc.CELL
    x0, y0 = 5 * c, 5 * c
    p = vc.make_case(f"{work}/sliver", 10, 10, vc.MC,
                     {"fill": [x0, y0, x0 + c, y0 + ALPHA * c], "U0": [0, 0, 0],
                      "tEnd": 0.15, "maxCo": 0.4})
    sec = vc.run(p)
    h = np.loadtxt(f"{p}/history.dat")
    m0 = h[0, MASS]
    umax = h[:, UMAX].max()
    dm = np.abs(h[:, MASS] / m0 - 1).max()
    ok1 = umax <= 1e-6
    ok2 = m0 > 0 and dm <= 1e-12
    print(f"Isolated sliver alpha {ALPHA:g} in a 10 x 10 box, gravity, to t = 0.15 s "
          f"({len(h) - 1} steps, {sec:.0f} s)")
    print(f"  1 at rest: largest speed {umax:.2e} m/s (<= 1e-6): {'PASS' if ok1 else 'FAIL'}")
    print(f"  2 mass kept: {dm:.0e} (<= 1e-12), mass {m0:.3e} kg: {'PASS' if ok2 else 'FAIL'}")
    ok = ok1 and ok2
    print(f"Sliver checks: {'ALL PASS' if ok else 'FAILED'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

# Author: Sia Zamani, first version 2026-12-25, celFoam 2.4.0 of 2026-12-31
"""WP SC.15 done-when check (decision 0168): the exchange of the stress along
the faces removes an alternation from cell column to cell column at the rate
of its formula and leaves everything else alone.

A closed box of 24 x 6 cells of 10 mm, full of linear elastic material at
rest. Gravity is 1e-12 m/s2: it tells which cells are side by side and does
nothing else. The columns start with their own vertical and out-of-plane
stress. These components do not act on the vertical faces and are uniform
along each column, so without the exchange nothing changes.

1. Alternation, stressExchange 0.05: the amplitude of the inner columns falls
   by the factor (1 - 4 a c dt/h) per step (c: pressure wave speed, h: cell
   width), within 1 %.
2. The sum of the stress over the box is kept, and the material stays at rest.
3. Straight profile, stressExchange 0.05: every column keeps its stress.
   A step up and the same step down in the middle: mirror images. The exchange is
   linear; one that works more in one direction pumps stress from cell to cell as
   the pressure waves pass.
4. The same alternation with stressExchange 0: unchanged; without the setting:
   as with 0.05 (the default on every mesh with the second-order step since
   decision 0203; in 2.3.0 only on axisymmetric wedge meshes).
5. Run 1 on two processors, cut between two columns: the serial result.
6. Run 1: material goes with the stress (decision 0210). The density of every
   column has changed as its mean stress says, rho = rho0 exp(p/K), within 1 %
   of the largest change; the total mass is kept to 1e-12.
7. Gravity 9.81 m/s2 and the momentum equation off, so the material stands
   still for good (decision 0227). The alternation of run 1 is still exchanged,
   as with `quietSpeed 0` (version 2.4.0) within 2 %. A step in the stress
   lasts and is no error: it changes a tenth as fast, in 40 steps as much as
   with `quietSpeed 0` in 4, within 5 % of that change.

    python3 exchange_checks.py WORKDIR
"""

import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "void"))
sys.path.insert(0, os.path.join(HERE, "..", "lagrange"))
import void_checks as vc  # noqa: E402

NX, NY = 24, 6
A = 0.05                                    # stressExchange
MEAN, AMP, SLOPE = -1.0e4, 1.0e3, 2.0e4     # Pa, Pa, Pa/m
STEPS = 40
T, MASS, UMAX = 1, 2, 9
RHO, SXX, SYY, SZZ = 3, 6, 7, 9
TINY = 1e-9                                 # relative


def case(work, name, extra, amplitude, slope, n=1, step=0.0, g9=1e-12, control="", steps=STEPS):
    p = vc.make_case(f"{work}/{name}", NX, NY, vc.ELASTIC + extra,
                     {"fill": [0, 0, NX * vc.CELL, NY * vc.CELL], "U0": [0, 0, 0],
                      "nSteps": steps}, nProcs=n)
    with open(f"{p}/system/controlDict", "a") as f:
        f.write(control)
    with open(f"{p}/constant/g") as f:
        g = f.read()
    with open(f"{p}/constant/g", "w") as f:
        f.write(re.sub(r"value.*", f"value (0 {-g9!r} 0);", g))
    with open(f"{p}/system/voidCheckDict", "a") as f:
        f.write(f"stressColumns {{ width {vc.CELL!r}; mean {MEAN!r}; slope {slope!r}; "
                f"amplitude {amplitude!r}; step {step!r}; stepAt {NX // 2 * vc.CELL!r}; }}\n")
    vc.run(p, n)
    s = vc.cells(p, n)[:, SYY].reshape(NY, NX)
    return vc.history(p), s


def density(work, name, amplitude):
    """ln(rho/rho0) of the inner columns and what their change of the mean stress says"""
    q = vc.cells(f"{work}/{name}").reshape(NY, NX, -1)[:, slice(9, 15), :]
    x = np.floor(q[:, :, 0] / vc.CELL)
    start = MEAN + np.where(x % 2, -1, 1) * amplitude       # syy and szz, sxx starts at 0
    dm = (q[:, :, SXX] + q[:, :, SYY] + q[:, :, SZZ] - 2 * start) / 3
    return np.log(q[:, :, RHO] / vc.RHO), -dm / (vc.E / (3 * (1 - 2 * vc.NU)))


def main():
    work = os.path.abspath(sys.argv[1])
    on = f"stressExchange {A!r};\n"
    x = (np.arange(NX) + 0.5) * vc.CELL
    sign = np.where(np.arange(NX) % 2, -1, 1)
    inner = slice(9, 15)
    ok = True

    h, s = case(work, "alternation", on, AMP, 0.0)
    c = math.sqrt(vc.E * (1 - vc.NU) / ((1 + vc.NU) * (1 - 2 * vc.NU)) / vc.RHO)
    dt = h[-1, T] / STEPS
    want = want_left = (1 - 4 * A * c * dt / vc.CELL) ** STEPS
    got = ((s - MEAN) * sign)[:, inner] / AMP
    err = np.abs(got / want - 1).max()
    ok &= vc.report("decay", err < 0.01,
                    f"1 alternation after {STEPS} steps: {got.mean():.4f} of the start, "
                    f"formula {want:.4f} (largest difference {100 * err:.2f} %, limit 1 %)")
    ds = abs(s.sum() / (MEAN * NX * NY) - 1)
    ok &= vc.report("sum", ds < TINY and h[:, UMAX].max() < 1e-9,
                    f"2 sum of the stress kept to {ds:.0e}, largest speed "
                    f"{h[:, UMAX].max():.0e} m/s (limits 1e-9)")
    _, sl = case(work, "straight", on, 0.0, SLOPE)
    d = np.abs(sl - (MEAN + SLOPE * x)).max() / abs(MEAN)
    ok &= vc.report("straight", d < TINY, f"3 straight profile unchanged to {d:.0e} (limit 1e-9)")
    (_, up), (_, down) = (case(work, n, on, 0.0, 0.0, step=st)
                          for n, st in (("up", AMP), ("down", -AMP)))
    d = np.abs(up + down - 2 * MEAN).max() / AMP
    moved = np.abs(up - MEAN - np.where(x > NX // 2 * vc.CELL, AMP, 0)).max() / AMP
    ok &= vc.report("both ways", d < TINY and moved > 0.01,
                    f"3 step up and step down are mirror images to {d:.0e} (limit 1e-9), "
                    f"with a change of {100 * moved:.0f} % of the step")
    _, s0 = case(work, "off", "stressExchange 0;\n", AMP, 0.0)
    d = np.abs(s0 - MEAN - sign * AMP).max() / AMP
    ok &= vc.report("off", d < TINY, f"4 with stressExchange 0 unchanged to {d:.0e} (limit 1e-9)")
    _, sd = case(work, "default", "", AMP, 0.0)
    d = np.abs(sd - s).max() / AMP
    ok &= vc.report("default", d < TINY, f"4 without the setting as with {A} to {d:.0e} (limit 1e-9)")
    _, s2 = case(work, "parallel", on, AMP, 0.0, 2)
    d = np.abs(s2 - s).max() / AMP
    ok &= vc.report("parallel", d < TINY, f"5 two processors as one to {d:.0e} (limit 1e-9)")
    got, want = density(work, "alternation", AMP)
    d = np.abs(got - want).max() / np.abs(want).max()
    dm = abs(h[-1, MASS] / h[0, MASS] - 1)
    ok &= vc.report("density", d < 0.01 and dm < 1e-12,
                    f"6 density follows the stress: change of up to {100 * np.abs(got).max():.4f} %, "
                    f"formula {100 * np.abs(want).max():.4f} % (largest difference {100 * d:.2f} %, "
                    f"limit 1 %); mass kept to {dm:.0e} (limit 1e-12)")
    rest = dict(g9=9.81, control="solveMomentum no;\n")
    (_, still), (_, moved) = (case(work, n, on + e, AMP, 0.0, **rest)
                              for n, e in (("still", ""), ("still240", "quietSpeed 0;\n")))
    left, left0 = ((((q - MEAN) * sign)[:, inner] / AMP).mean() for q in (still, moved))
    (_, step), (_, step0) = (case(work, n, on + e, 0.0, 0.0, step=AMP, steps=k, **rest)
                             for n, e, k in (("step", "", STEPS),
                                             ("step240", "quietSpeed 0;\n", STEPS // 10)))
    first = MEAN + np.where(x > NX // 2 * vc.CELL, AMP, 0)
    d = np.abs(step - step0).max() / np.abs(step0 - first).max()
    ok &= vc.report("rest", abs(left / left0 - 1) < 0.02 and d < 0.05,
                    f"7 at rest under gravity {left:.4f} of the alternation is left, with quietSpeed 0 "
                    f"{left0:.4f} (limit 2 %); a step changes by {np.abs(step - first).max():.1f} Pa in {STEPS} "
                    f"steps, with quietSpeed 0 by {np.abs(step0 - first).max():.1f} Pa in {STEPS // 10} "
                    f"(largest difference {100 * d:.1f} % of it, limit 5 %)")
    print(f"Stress exchange checks: {'ALL PASS' if ok else 'FAILED'}")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

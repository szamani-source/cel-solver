# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-28
"""WP 3.7i done-when checks: cells with a little void (decision 0187).

1. A cell has one void, not one per axis, in the strain step too. An elastic
   block of 10 x 10 cells flies into the corner of a frictionless box, so its
   cells are squeezed along x and y at once. At every write the density of each
   full cell must be the one its pressure explains, within 0.1 %. Before, each
   axis closed the whole void and the cell took in material without pressure.
2. Material that a gap separates from something that slides past it is not
   sheared by it. Elastic blocks, no gravity, 2 m/s, 20 ms (90 cells of the
   shear wave): no stress (<= 1e-6 Pa) and no change of speed (1e-10):
   a. two blocks that slide past each other, gap of 0.7 cells across a face
      (on one processor and on two, split in the gap); 1 ms, before the ends
      of the blocks lose their shape in the remap (0181) and really touch,
   b. a block that slides along a mesh wall, half a cell away,
   c. a block at rest beside an STL body that slides past, half a cell away.
   Before, the face in the gap moved with the wall or with the mean of the two
   blocks, and that speed sheared the cells beside it.
3. Material feels the room a moving body takes (decision 0188). A box, half
   buried in sand, rocks. The density of each full cell must be the one its
   pressure explains, within 0.5 %. Before, what a corner of the body took from
   a cell between two steps compressed the sand without pressure. Without the
   wall rules of decision 0203: the stress lines replace the stress of the cut
   cells at the body, and the stress exchange moves stress between columns,
   both without a change of density (up to 1.7 % and 0.8 % here), so with them
   this check no longer sees decision 0188 alone.

Run by tests/test_gap.sh after celVoidCheck is built:

    python3 gap_checks.py WORKDIR [corner] [blocks] [wall] [body] [rock]
"""

import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "lagrange"))
sys.path.insert(0, os.path.join(HERE, "..", "stlwalls"))
import cases as cs  # noqa: E402
import stl_wall_checks as sw  # noqa: E402
import void_checks as vc  # noqa: E402

BULK = vc.E / 3 / (1 - 2 * vc.NU)
V = 2.0             # m/s, sliding speed
T_SLIDE = 0.02      # s
T_BLOCKS = 0.001    # s, 22 steps, 5 cells of the shear wave

# columns of cells*.dat
X, Y, AL, RHO, UX, UY, SXX, SYY, SXY, SZZ, OPEN = range(11)


def density_error(p, times):
    """Largest density error of a full cell against the one its pressure explains, when, and the
    largest pressure"""
    worst, at, peak = 0.0, 0.0, 0.0
    for tw in times:
        c = np.loadtxt(f"{p}/cells_{tw:g}.dat")
        c = c[(c[:, AL] > 0.999) & (c[:, OPEN] > 0)]
        if not len(c):
            continue
        pr = -(c[:, SXX] + c[:, SYY] + c[:, SZZ]) / 3
        d = np.abs(c[:, RHO] / c[:, AL] / vc.RHO / np.exp(pr / BULK) - 1).max()
        peak = max(peak, pr.max())
        if d > worst:
            worst, at = d, tw
    return worst, at, peak


def check_corner(work):
    print("[1] Elastic block (10 x 10 cells) flies into the corner of a box at (-2, -3) m/s")
    times = [round(0.002 * k, 3) for k in range(1, 26)]
    p = vc.make_case(f"{work}/corner", 25, 25, vc.ELASTIC,
                     {"fill": [0.0231, 0.0372, 0.1231, 0.1372], "U0": [-2.0, -3.0, 0],
                      "tEnd": 0.05, "maxCo": 0.4, "writeTimes": times}, gravity=False)
    t = vc.run(p)
    h = vc.history(p)
    worst, at, peak = density_error(p, times)
    dm = abs(h[-1, vc.MASS] / h[0, vc.MASS] - 1)
    ok = worst <= 1e-3 and dm <= 1e-10 and peak > 1e5
    return vc.report("corner", ok,
                     f"density of a full cell against the one its pressure explains: at most "
                     f"{100 * worst:.3f} % off, at {at:g} s (<= 0.1 %); largest pressure "
                     f"{peak / 1e3:.0f} kPa (the block lands: > 100); mass change {dm:.0e}; {t:.0f} s")


def slide_result(p, u, nProcs=1):
    """Largest stress over the run and change of speed at its end; u(cells) is the start velocity"""
    h = vc.history(p)
    c = vc.cells(p, nProcs)
    c = c[c[:, AL] > 1e-6]
    dv = np.abs(c[:, UY] - u(c)).max() / V
    return h[:, vc.SMAX].max(), dv, c


def blocks(work, name, nProcs=1):
    """Left block up, right block down; empty from 0.297 to 0.304 m: 0.3 and 0.4 of a cell on the
    two sides of the face at 0.3 m"""
    p = vc.make_case(f"{work}/{name}", 60, 40, vc.ELASTIC,
                     {"fill": [0.2, 0.15, 0.4, 0.25], "emptyBand": [0.297, 0.304],
                      "U0": [0, -V, 0], "xSplit": 0.3, "Uleft": [0, V, 0], "tEnd": T_BLOCKS},
                     gravity=False, nProcs=nProcs)
    vc.run(p, nProcs)
    return slide_result(p, lambda c: np.where(c[:, X] < 0.3, V, -V), nProcs)


def judge(name, s, dv, more=""):
    return vc.report(name, s <= 1e-6 and dv <= 1e-10,
                     f"largest |stress| {s:.1e} Pa (<= 1e-6); change of speed {dv:.0e} (<= 1e-10){more}")


def check_blocks(work):
    print("\n[2a] Two blocks slide past each other at +-2 m/s, 0.7 of a cell apart")
    s, dv, a = blocks(work, "blocks")
    ok = judge("blocks", s, dv)
    s2, dv2, b = blocks(work, "blocksPar", 2)
    same = a.shape == b.shape and np.abs(a[:, AL] - b[:, AL]).max() <= 1e-10
    return judge("two processors", s2, dv2, f"; same fill as on one: {same}") and same and ok


def check_wall(work):
    print("\n[2b] A block slides along a mesh wall at 2 m/s, half a cell away")
    p = vc.make_case(f"{work}/wall", 15, 40, vc.ELASTIC,
                     {"fill": [0.005, 0.15, 0.105, 0.25], "U0": [0, -V, 0], "tEnd": T_SLIDE},
                     gravity=False)
    vc.run(p)
    s, dv, _ = slide_result(p, lambda c: -V)
    return judge("wall", s, dv)


def check_body(work):
    print("\n[2c] An STL body slides past a block at rest at 2 m/s, half a cell away")
    p = vc.make_case(f"{work}/body", 30, 40, vc.ELASTIC,
                     {"fill": [0.0575, 0.15, 0.1575, 0.25], "U0": [0, 0, 0], "tEnd": T_SLIDE},
                     gravity=False)
    cs.write(f"{p}/constant/triSurface/plate.stl",
             sw.box_stl((0.0125, 0.1, -0.01), (0.0525, 0.35, 0.02)))
    cs.write(f"{p}/constant/rigidBodies", cs.HEADER.format(cls="dictionary", obj="rigidBodies")
             + "bodies\n{\n    plate\n    {\n        surface plate.stl;\n        friction 20;\n"
             + f"        velocity constant (0 {-V!r} 0);\n    }}\n}}\n")
    vc.run(p)
    s, dv, _ = slide_result(p, lambda c: 0.0)
    return judge("body", s, dv)


def check_rock(work):
    print("\n[3] A box, half buried in sand, rocks by 23 degrees each way")
    times = [round(0.02 * k, 3) for k in range(1, 16)]
    p = vc.make_case(f"{work}/rock", 40, 30, vc.MC,
                     {"fill": [-1.0, -1.0, 1.0, 0.15], "U0": [0, 0, 0],
                      "initK0": vc.NU / (1 - vc.NU), "tEnd": 0.3, "maxCo": 0.4,
                      "writeTimes": times})
    with open(f"{p}/constant/materialProperties", "a") as f:
        f.write("\nwallLines no;\nstressExchange 0;\n")
    cs.write(f"{p}/constant/triSurface/box.stl",
             sw.box_stl((0.1525, 0.1025, -0.01), (0.2475, 0.1975, 0.02)))
    turn = "(0 (0 0 0)) (0.02 (0 0 5)) (0.1 (0 0 5)) (0.14 (0 0 -5)) (0.28 (0 0 -5)) (1 (0 0 -5))"
    cs.write(f"{p}/constant/rigidBodies", cs.HEADER.format(cls="dictionary", obj="rigidBodies")
             + "bodies\n{\n    box\n    {\n        surface box.stl;\n        friction 20;\n"
             + f"        omega table ({turn});\n    }}\n}}\n")
    t = vc.run(p)
    h = vc.history(p)
    worst, at, peak = density_error(p, times)
    dm = abs(h[-1, vc.MASS] / h[0, vc.MASS] - 1)
    return vc.report("rock", worst <= 5e-3 and dm <= 1e-10,
                     f"density of a full cell against the one its pressure explains: at most "
                     f"{100 * worst:.2f} % off, at {at:g} s (<= 0.5 %); largest pressure "
                     f"{peak / 1e3:.0f} kPa; mass change {dm:.0e}; {t:.0f} s")


def main():
    work = sys.argv[1]
    checks = {"corner": check_corner, "blocks": check_blocks, "wall": check_wall, "body": check_body,
              "rock": check_rock}
    t0 = time.perf_counter()
    ok = True
    for k in sys.argv[2:] or checks:
        ok &= checks[k](work)
    print(f"\nWP 3.7i checks: {'ALL PASS' if ok else 'FAILED'} ({time.perf_counter() - t0:.0f} s)")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

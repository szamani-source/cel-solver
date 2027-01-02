# Author: Sia Zamani, first version 2026-12-25, celFoam 2.4.0 of 2026-12-31
"""Wall stress of an immersed (STL) wall does not depend on where the wall
cuts the mesh (decisions 0167, 0168).

A small silo (radius 0.2 m, outlet radius 0.08 m, Couto material, sharp
cylinder-hopper corner, 4 mm cells at the wall) settles with the outlet
closed and discharges for 0.1 s, four times:

- `patch`: the wall is a mesh boundary of a mesh fitted to it (no STL, no cut
  cells), the reference;
- `line`: STL wall exactly on a mesh line (full wall cells, covered cells
  beside them);
- `half`: STL wall 2 mm inside the last mesh line, so the wall cells of the
  cylinder are 48 % open, below the limit of 50 % under which a cut cell is
  merged with its neighbour;
- `usual`: STL wall 10 mm inside, the distance the tutorials and the setup
  tool use; the wall cells are 52 % open and not merged.

The runs have the rules that the setup tool writes into every silo case. Without
them (decision 0185) flowing sand is damped as if it were solid, and the STL walls
let out 3 % less than the mesh boundary in the first 0.1 s.

In version 2.2.3 the merged pair of the `half` case carried up to 24 % more
vertical stress than the columns beside it, and the stress alternated from
column to column in every case, also with the mesh-boundary wall.

Stress waves run through the silo after the opening and move the stress by a
third up and down with a period of 15 ms, not in step between the cases. The
stresses 0.1 s after the opening are therefore the mean of 20 outputs over the
last 20 ms; that mean repeats within 1 % with another Courant number. The
discharged mass scatters by up to 0.7 % at 0.05 s and 1.2 % from 0.09 s on
between runs that differ only in the Courant number.

1. in every case the vertical stress of the first and second column at the
   wall is within 5 % of the mean of the third to fifth, at two heights of
   the cylinder, 0.05 s after the opening and in the mean before 0.1 s;
2. in the last 20 mm above the corner the vertical stress in the first 6 mm
   at the wall is within 15 % of the reference, relative to the cylinder
   above it (what is left is one column of cells over about five rows, at
   the start of the slip surface that rises from the corner; decision 0168);
3. the mass discharged by the STL cases is within 1.5 % of the reference at
   0.05 s and within 3 % at 0.1 s;
4. mass is conserved.

About 40 minutes on four processors.

    cut_wall_checks.py WORK [cell size at the wall, default 0.004]
"""
import glob
import math
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "../hopper"), os.path.join(here, "../void")]
os.environ["CEL_DP_FIT"] = "plane_strain"
os.environ["CEL_HOPPER_RULES"] = ("shearCap yes;\nspreadLayers yes;\nnormalCap yes;\n"
                                  "fullBlend yes;\n")
# for this check alone (main): other checks import this file and keep the rules above
SILO_RULES = "fullBlendVoid (0.02 0.2);\nyieldShearJump no;\nslowFlowJump yes;\n"
os.environ["CEL_R_TRANS"] = "0.002"     # sharp corner (read when buffered_case loads)
import buffered_case as bc  # noqa: E402
import void_checks as vc  # noqa: E402

SIZE = dict(R=0.2, Rout=0.08, Hc=0.45)
T_OPEN = 0.1          # settling time [s]
T_FLOW = 0.1          # discharge time [s]
# outputs of the checks after the opening [s]: one moment, and the mean over
# more than one period of the stress waves
T_CHECK = {"at 0.05 s": (0.05,),
           "mean of 0.081 to 0.1 s": tuple(round(0.081 + 0.001 * i, 3) for i in range(20))}
HEIGHTS = (0.26, 0.34)
LIM_COLUMNS, LIM_CORNER = 0.05, 0.15
LIM_OUT = {0.05: 0.015, 0.1: 0.03}  # discharged mass, by time after the opening
# wall of the cases: None is the mesh-boundary wall, else the distance of the
# STL wall inside the last mesh line of the inner blocks [m]
CASES = {"patch": None, "line": 0.0, "half": 0.002, "usual": 0.010}
# columns of cells.dat: x y alpha rho Ux Uy sxx syy sxy szz open
X, Y, ALPHA, SYY, OPEN = 0, 1, 2, 7, 10
# columns of history.dat
H_T, H_MASS, H_OUT = 1, 2, 14


def build(work, name, h, offset):
    """Case with cells of size h along the wall and around the corner, 10 mm
    elsewhere; `offset` as in CASES."""
    old_g = bc.graded
    calls = []

    def graded(length, segs):
        calls.append(length)
        if len(calls) == 1:      # rows of the cone: fine towards the corner
            s = [bc.seg(0.13, 0.006, h), bc.seg(length - 0.13, h, h)]
        else:                    # rows of the cylinder: fine near the corner
            s = [bc.seg(0.10, h, 0.010), bc.seg(length - 0.10, 0.010, 0.010)]
        return old_g(length, s)

    width = SIZE["R"] + (offset or 0.0)
    a, c = bc.seg(0.75 * width, 0.010, h), bc.seg(0.25 * width, h, h)
    n = a[1] + c[1]

    class Columns(float):        # blockMesh grading of the columns, fine at the wall
        def __repr__(self):
            return f"((0.75 {a[1] / n!r} {a[2]!r}) (0.25 {c[1] / n!r} 1))"

    t_end = T_OPEN + T_FLOW
    check = dict(tEnd=t_end, maxCo=0.4, tOpen=T_OPEN, checkpointEvery=0.02,
                 writeTimes=[T_OPEN] + [round(T_OPEN + t, 6) for ts in T_CHECK.values() for t in ts])
    wall = dict(patch_wall=True) if offset is None else dict(wall_offset=offset)
    try:
        bc.graded = graded
        p, _ = bc.aligned_buffered_case(work, name, "dp", check, c=SIZE, ncols=n,
                                        wall_ratio=Columns(1), y_t=0.25, h_top=0.010,
                                        n_buf=max(4, int(round(0.031 / h / 1.5))), **wall)
    finally:
        bc.graded = old_g
    with open(f"{p}/system/controlDict", "a") as f:
        f.write("gravityRamp 0.05;\ndamping 100;\n")
    return p


def open_cells(path, times):
    """Cells with material, mean over the outputs at `times` after the opening."""
    a = []
    for t in times:
        files = sorted(glob.glob(f"{path}/cells_{T_OPEN + t:g}.dat*"))
        if not files:
            raise RuntimeError(f"no cells_{T_OPEN + t:g}.dat in {path}")
        a.append(np.vstack([np.loadtxt(f, ndmin=2) for f in files]))
    a = np.mean(a, axis=0)
    a = a[(a[:, ALPHA] > 0.5) & (a[:, OPEN] > 1e-3)]
    return a, a[:, X] / math.cos(math.radians(bc.hc.THETA))


def columns(path, times, y):
    """Vertical stress [kPa, compression positive] of the columns of cells at
    the cylinder wall, from the wall inward, in the row nearest to height y."""
    a, r = open_cells(path, times)
    rows = np.unique(np.round(a[r > SIZE["R"] - 0.03, Y], 5))
    y0 = rows[np.argmin(abs(rows - y))]
    k = (abs(a[:, Y] - y0) < 2e-5) & (r > SIZE["R"] - 0.03)
    order = np.argsort(-r[k])
    return -a[k][order, SYY] / 1e3


def overlap(centres, low, high, end=math.inf):
    """Length of each cell that lies between `low` and `high`, from the sorted centres of a line of
    cells; the last cell ends at `end` at the latest (an STL wall cuts it)."""
    c = np.asarray(centres)
    half = np.diff(c) / 2
    first, last = c - np.r_[half[0], half], c + np.r_[half, half[-1]]
    return np.clip(np.minimum(np.minimum(last, end), high) - np.maximum(first, low), 0, None)


def corner(path, times):
    """Vertical stress just above the corner (4 to 20 mm) in the first 6 mm
    at the wall, over that of the cylinder at the first of HEIGHTS. Each cell
    counts with its part of that strip, so that every wall is judged on the
    same width, wherever its columns lie (decision 0226)."""
    a, r = open_cells(path, times)
    y_c = bc.hc.hopper_geometry(dict(bc.hc.COUTO, **SIZE))[1]
    near = (a[:, Y] > y_c) & (a[:, Y] < y_c + 0.035) & (r > SIZE["R"] - 0.02)
    a, r = a[near], r[near]
    order = np.argsort(r)
    gaps = np.diff(r[order])
    lines = np.split(order, np.flatnonzero(gaps > 0.4 * gaps.max()) + 1)    # columns of cells
    total = area = 0.0
    for k, width in zip(lines, overlap([r[k].mean() for k in lines],
                                       SIZE["R"] - 0.006, SIZE["R"], SIZE["R"])):
        k = k[np.argsort(a[k, Y])]
        part = width * overlap(a[k, Y], y_c + 0.004, y_c + 0.020)
        total, area = total - (part * a[k, SYY]).sum(), area + part.sum()
    return total / area / 1e3 / columns(path, times, HEIGHTS[0])[2:5].mean()


def history(path):
    """Mass at the start and at the end, and the discharged mass at the times of LIM_OUT."""
    h = np.loadtxt(f"{path}/history.dat", ndmin=2)
    return h[0, H_MASS], h[-1, H_MASS], {t: np.interp(T_OPEN + t, h[:, H_T], h[:, H_OUT])
                                         for t in LIM_OUT}


def main():
    os.environ["CEL_HOPPER_RULES"] += SILO_RULES
    work = sys.argv[1]
    h = float(sys.argv[2]) if len(sys.argv) > 2 else 0.004
    paths = {n: build(work, n, h, off) for n, off in CASES.items()}
    with ThreadPoolExecutor(len(paths)) as ex:
        secs = list(ex.map(vc.run, paths.values()))
    print("runs: " + ", ".join("%s %.0f s" % (n, t) for n, t in zip(paths, secs)), flush=True)
    ok = True
    out = {}
    for name, p in paths.items():
        m0, m1, out[name] = history(p)
        ok &= vc.report(f"{name}: mass conserved", abs(m1 + out[name][T_FLOW] - m0) < 1e-6 * m0,
                        "balance %+.1e kg of %.3f kg" % (m1 + out[name][T_FLOW] - m0, m0))
        for when, times in T_CHECK.items():
            for y in HEIGHTS:
                c = columns(p, times, y)
                ref = c[2:5].mean()
                d1, d2 = c[0] / ref - 1, c[1] / ref - 1
                ok &= vc.report(f"{name}: wall columns as the interior",
                                max(abs(d1), abs(d2)) < LIM_COLUMNS,
                                "%s %s and %.2f m: columns 1 and 2 %.2f and %.2f kPa "
                                "against %.2f (%+.0f %% and %+.0f %%, limit %.0f %%)"
                                % (name, when, y, c[0], c[1], ref, 100 * d1, 100 * d2,
                                   100 * LIM_COLUMNS))
    for name in list(CASES)[1:]:
        for when, times in T_CHECK.items():
            c, c0 = (corner(paths[n], times) for n in (name, "patch"))
            ok &= vc.report(f"{name}: wall above the corner as the reference",
                            abs(c / c0 - 1) < LIM_CORNER,
                            "%s %s: stress above the corner over that of the cylinder "
                            "%.3f against %.3f (%+.0f %%, limit %.0f %%)"
                            % (name, when, c, c0, 100 * (c / c0 - 1), 100 * LIM_CORNER))
        for t, limit in LIM_OUT.items():
            m, m0 = out[name][t], out["patch"][t]
            ok &= vc.report(f"{name}: discharge as the mesh-boundary wall",
                            abs(m / m0 - 1) < limit,
                            "%s discharged %.3f g against %.3f g at %.2f s (%+.1f %%, limit %.1f %%)"
                            % (name, 1e3 * m, 1e3 * m0, t, 100 * (m / m0 - 1), 100 * limit))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

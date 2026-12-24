"""A cell at an STL wall with a trace of void must fill up again (decision 0166).

A small silo (radius 0.2 m, outlet radius 0.08 m) with the Couto material, an
STL wall and 1 mm cells along the wall, outlet closed. Gravity comes on over
0.05 s; the run covers the first 6 ms.

While the load comes on, cut cells at the wall open a trace of void (one part
in a million). Such a cell builds no stress until the void is closed. Before
the fix the stress slope to the wall was still taken from the loaded cell
beside it: it put tension into the outer cells of the mixing group and at the
wall face, the wall face separated, and four cells on the cone just above the
outlet kept losing material until they were half empty, with no stress beside
cells at 6 to 9 kPa. The discharge from that state became unstable.

Checks at 6 ms:

1. no cell below the free surface holds a void above 1e-4;
2. every cut cell on the lower cone carries at least half the pressure of the
   nearest full cell in its row.

About 4 minutes on 4 processors.

    wall_void_checks.py WORK
"""
import glob
import os
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(here, "../hopper"), os.path.join(here, "../void")]
os.environ["CEL_DP_FIT"] = "plane_strain"
os.environ["CEL_HOPPER_RULES"] = ("shearCap yes;\nspreadLayers yes;\nnormalCap yes;\n"
                                  "fullBlend yes;\n")
import buffered_case as bc  # noqa: E402
import void_checks as vc  # noqa: E402

SIZE = dict(R=0.2, Rout=0.08, Hc=0.45)
H = 0.001             # cell size along the wall [m]
OFFSET = 0.0025       # distance of the wall-following mesh line from the wall [m]
T_END = 0.006
NPROCS = 4
# columns of the cell table: x y alpha rho Ux Uy sxx syy sxy szz open
Y, ALPHA, SXX, SYY, SZZ, OPEN = 1, 2, 6, 7, 9, 10


def build(work, name):
    """Cells of size H in the last 8 % of the radius and along the lower 0.15 m
    of the cone rows, 10 mm elsewhere; the mesh line that follows the wall lies
    OFFSET outside it; the settling settings of the Couto checks. The mesh on
    which the cells lost their material."""
    old_g, old_o = bc.graded, bc.offset_path
    calls = []

    def graded(length, segs):
        calls.append(length)
        if len(calls) == 1:      # rows of the cone
            s = [bc.seg(0.15, 0.006, H), bc.seg(length - 0.15, H, H)]
        else:                    # rows of the cylinder
            s = [bc.seg(0.10, H, 0.010), bc.seg(length - 0.10, 0.010, 0.010)]
        return old_g(length, s)

    def offset_path(path, d):    # the mesh line beside the wall, not half a shell out
        return old_o(path, OFFSET if abs(d - 0.5 * bc.TS) < 1e-12 else d)

    width, fine = SIZE["R"] + OFFSET, 0.08
    a, c = bc.seg((1 - fine) * width, 0.010, H), bc.seg(fine * width, H, H)
    n = a[1] + c[1]

    class Columns(float):        # blockMesh grading of the columns, fine at the wall
        def __repr__(self):
            return f"(({1 - fine!r} {a[1] / n!r} {a[2]!r}) ({fine!r} {c[1] / n!r} 1))"

    check = dict(tEnd=T_END, maxCo=0.4, writeTimes=[T_END], tOpen=1.0)
    try:
        bc.graded, bc.offset_path = graded, offset_path
        p, _ = bc.aligned_buffered_case(work, name, "dp", check, c=SIZE, nProcs=NPROCS,
                                        ncols=n, wall_ratio=Columns(1), y_t=0.25,
                                        h_top=0.010, n_buf=max(4, int(round(0.031 / H / 1.5))))
    finally:
        bc.graded, bc.offset_path = old_g, old_o
    with open(f"{p}/system/controlDict", "a") as f:
        f.write("gravityRamp 0.05;\ndamping 100;\n")
    return p


def measures(path):
    files = sorted(glob.glob(f"{path}/cells_{T_END:g}.dat*"))
    a = np.vstack([np.loadtxt(f) for f in files])
    filled = a[:, ALPHA] > 0.5
    top = a[filled, Y].max()
    below = filled & (a[:, Y] < top - 0.03) & (a[:, OPEN] > 1e-6)
    void = float((1 - a[below, ALPHA]).max())
    p = -(a[:, SXX] + a[:, SYY] + a[:, SZZ]) / 3
    cut = below & (a[:, OPEN] < 1) & (a[:, Y] > 0.002) & (a[:, Y] < 0.15)
    full = below & (a[:, OPEN] >= 1)
    ratios = []
    for i in np.where(cut)[0]:
        row = np.where(full & (abs(a[:, Y] - a[i, Y]) < 0.5 * H))[0]
        if len(row):
            j = row[np.argmin(abs(a[row, 0] - a[i, 0]))]
            ratios.append(p[i] / max(p[j], 1e-9))
    return void, min(ratios), len(ratios)


def main():
    work = sys.argv[1]
    case = build(work, "loading")
    print("run %.0f s" % vc.run(case, NPROCS), flush=True)
    void, ratio, n = measures(case)
    ok = True
    ok &= vc.report("no void left in the cells below the free surface", void < 1e-4,
                    "largest void %.1e (limit 1e-4)" % void)
    ok &= vc.report("cut cells on the lower cone carry the load", ratio > 0.5,
                    "lowest pressure of %d cut cells %.2f of the full cell beside it "
                    "(limit 0.5)" % (n, ratio))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

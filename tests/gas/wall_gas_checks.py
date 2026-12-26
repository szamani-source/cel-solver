# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""WP F.10 done-when: pore gas beside walls inside the mesh (decision 0175).

A cell that lies wholly inside a wall holds no gas. Its pressure is a ghost:
it must mirror the gas beside the wall, or the pressure gradient of the wall
cells, and with it the flow correction on skewed cells and the inertial part of
the drag, sees a jump that is not there. The solid is frozen, so only the gas
moves; the drag law is ergunWenYu.

A  A packed channel (d 1 mm, gas fraction 0.40) between two vertical STL walls
   that cut through cells, 0.2 m tall, 5 mm cells, eight across the channel.
   The flow is one-dimensional, so Ergun's law integrated for a compressible gas
   is exact. Compared are the speed (0.5 m/s) and the cross flow in every cell
   that is wholly in the channel and the pressure in all.
   1. Straight cells, the inlet pressure given: within 0.01 %.
   2. Leaning cells (22 deg, top edge shifted), the same: within 1.5 %.
   3. Leaning cells, the inflow given (0.5 m/s in the open part of the bottom):
      within 1.5 %.
   1.5 % is the error of cut faces on leaning cells at this size; with 10, 5 and
   2.5 mm cells the pressure of check 3 is 1.3, 0.6 and 0.4 % off.
   (Before: speed 7, 56 and 46 % off, cross flow 3, 47 and 89 %.)
B  Still air at 1000 Pa in a closed box of empty space around an STL block that
   starts at 0 Pa inside (model gasFlow).
   4. It stays still: |Ug| < 1e-6 m/s for 0.02 s. (It did before; a guard.)
C  5. Checks 2 and 4 on 2 processors, cut through the wall: as on one to 1e-9.

    python3 wall_gas_checks.py WORKDIR
"""

import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flow_cases as fc  # noqa: E402
import pore_cases as pc  # noqa: E402
import pore_pressure_checks as pp  # noqa: E402

U, E_G, D = 0.5, 0.4, 1e-3
LX, LY, NX, NY = 0.2, 0.2, 40, 40
X0, X1 = 0.1033, 0.1433             # the channel between the walls
SKEW = 0.08                         # shift of the top edge: cells lean by 22 deg

res = []


def report(name, good, detail):
    res.append(bool(good))
    print(f"  {name}: {detail}: {'PASS' if good else 'FAIL'}", flush=True)


def box_stl(path, lo, hi):
    """Closed box as an ascii STL, normals outward."""
    (a, b, c), (d, e, f) = lo, hi
    v = [(a, b, c), (d, b, c), (d, e, c), (a, e, c), (a, b, f), (d, b, f), (d, e, f), (a, e, f)]
    quads = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as out:
        out.write("solid box\n")
        for q in quads:
            for t in ((q[0], q[1], q[2]), (q[0], q[2], q[3])):
                p = [np.array(v[i]) for i in t]
                n = np.cross(p[1] - p[0], p[2] - p[0])
                n = n / np.linalg.norm(n)
                out.write("facet normal %g %g %g\n outer loop\n" % tuple(n))
                for x in p:
                    out.write("  vertex %.9g %.9g %.9g\n" % tuple(x))
                out.write(" endloop\nendfacet\n")
        out.write("endsolid box\n")


def bodies(path, boxes):
    txt = pc.HEADER.format(cls="dictionary", obj="rigidBodies") + "bodies\n{\n"
    for name, (lo, hi) in boxes.items():
        box_stl(f"{path}/constant/triSurface/{name}.stl", lo, hi)
        txt += f"    {name} {{ surface {name}.stl; friction 0; }}\n"
    pc.write(f"{path}/constant/rigidBodies", txt + "}\n")


def channel(path, skew, inflow=False, nprocs=1):
    """Packed channel between two STL walls; returns the last state."""
    pin = pp.ergun_inlet(U, E_G, D, LY)
    pc.make_case(path, size=(LX, LY), cells=(NX, NY), e=E_G, d=D, end=0.02, write_interval=0.02,
                 skew=skew, decomp=(nprocs, 1, 1),
                 p_patches={"top": "type fixedValue; value uniform 0;",
                            "bottom": "type fixedGradient; gradient uniform 0;" if inflow
                            else f"type fixedValue; value uniform {pin!r};"},
                 inflow={"bottom": U} if inflow else None)
    bodies(path, {"left": ((-0.1, -0.05, -0.05), (X0, LY + 0.05, 0.05)),
                  "right": ((X1, -0.05, -0.05), (0.4, LY + 0.05, 0.05))})
    return state(path, nprocs)


def state(path, nprocs, *more):
    pc.run(path, nprocs)
    pc.sh(path, ["postProcess", "-func", "writeCellCentres", "-latestTime"], "centres")
    t = pc.times(path)[-1]
    C = pc.field(path, t, "C")
    n = len(C)
    out = {k: pc.field(path, t, k, n) for k in ("p", "qGas", "alphaBody") + more}
    out["C"] = C
    return out


def still_air(path, nprocs=1):
    """Closed box of empty space at 1000 Pa around an STL block."""
    pc.make_case(path, size=(0.1, 0.1), cells=(10, 10), e=E_G, d=D, end=0.02,
                 write_interval=0.02, p_patches={}, decomp=(nprocs, 1, 1))
    fc._void(path, "gasFlow", "")
    txt = open(f"{path}/0/p").read()
    pc.write(f"{path}/0/p", txt.replace("internalField uniform 0;", "internalField uniform 1000;"))
    # inside the block the pressure a run starts with, 0
    pc.write(f"{path}/system/setFieldsDict", pc.HEADER.format(cls="dictionary", obj="setFieldsDict")
             + """
defaultFieldValues ();
regions ( boxToCell { box (0.03 0.03 -1) (0.07 0.07 1);
    fieldValues (volScalarFieldValue p 0); } );
""")
    bodies(path, {"block": ((0.0283, 0.0283, -0.05), (0.0717, 0.0717, 0.05))})
    pc.sh(path, ["blockMesh"], "blockMesh")
    pc.run(path, nprocs, set_fields=True)
    t = pc.times(path)[-1]
    return pc.field(path, t, "Ug"), pc.field(path, t, "p", 100), pc.field(path, t, "alphaBody", 100)


def main():
    work = sys.argv[1]
    t0 = time.perf_counter()
    print("A. Packed channel between two STL walls, air at 0.5 m/s")
    skewed = None
    for k, (name, skew, inflow, lim) in enumerate((
            ("1 straight cells", 0.0, False, 1e-4), ("2 leaning cells", SKEW, False, 0.015),
            ("3 leaning cells, inflow given", SKEW, True, 0.015))):
        s = channel(f"{work}/A{k + 1}", skew, inflow)
        full = s["alphaBody"] < 1e-9
        # superficial speed at p0: the mass flux over rho_g0
        q = s["qGas"][:, :2] * ((pc.P0 + s["p"]) / pc.P0)[:, None]
        along = np.abs(q[full, 1] / U - 1).max()
        cross = np.abs(q[full, 0] / U).max()
        y = s["C"][:, 1]
        exact = np.array([pp.ergun_inlet(U, E_G, D, LY - v) for v in y])
        dp = np.abs(s["p"] / exact[y < LY / NY].max() - exact / exact[y < LY / NY].max())[
            s["alphaBody"] < 0.999].max()
        report(name, max(along, cross, dp) <= lim,
               f"speed off by at most {100 * along:.2f} % in {full.sum()} cells, across "
               f"{100 * cross:.2f} %, pressure {100 * dp:.2f} % (each <= {100 * lim:g} %)")
        if k == 1:
            skewed = s

    print("B. Still air at 1000 Pa around an STL block (gasFlow)")
    ug, p, ab = still_air(f"{work}/B")
    opened = ab < 0.999
    v = np.abs(ug[opened]).max()
    dp = np.abs(p[opened] - 1000).max()
    report("4 stays still", v < 1e-6 and dp < 1e-3,
           f"largest |Ug| {v:.1e} m/s (< 1e-6), pressure within {dp:.1e} Pa of 1000")

    print("C. On 2 processors")
    s = channel(f"{work}/A2_2", SKEW, False, 2)
    a = np.abs(s["p"] - skewed["p"]).max() / skewed["p"].max()
    b = np.abs(s["qGas"] - skewed["qGas"]).max() / U
    ug2, p2, _ = still_air(f"{work}/B_2", 2)
    c = np.abs(p2 - p).max() / 1000
    report("5 as on one", max(a, b, c) < 1e-9 and np.abs(ug2[opened]).max() < 1e-6,
           f"channel: pressure {a:.0e}, flux {b:.0e}; box: pressure {c:.0e} (< 1e-9)")
    ok = all(res)
    print(f"\nWall gas checks: {'ALL PASS' if ok else 'FAILED'} ({time.perf_counter() - t0:.0f} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

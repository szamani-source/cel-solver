# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Two wall faces in an STL wall cell only at steep corners (decision 0170).

A cell with a corner of the STL surface in it gets two wall faces where the
surface turns by more than 60 degrees. A few time steps of two silos on meshes
aligned with their walls, and the number of such cells the solver reports:

1. cylinder and conical hopper (cut_wall_checks.py, the surface turns by 34
   degrees at the transition), wall on a mesh line and 2 mm inside it: none.
   Up to version 2.2.3 there were 1 to 3, and they pumped stress into the wall
   cells above the corner;
2. cylinder with a flat floor (90 degrees; stlrest/flat_silo.py): at least one.

    hopper_corner_checks.py WORK
"""
import os
import re
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "../stlrest")]
# flat silo with the wall a quarter cell into a column and the floor mid-cell
os.environ.update(FLAT_R="0.1015625", FLAT_H="0.6", FLAT_Y0="-0.0225", FLAT_INSET="0.008")
import cut_wall_checks as cw  # noqa: E402
import flat_silo  # noqa: E402

T_END = 2e-5


def corner_cells(path):
    """Number of cells with two wall faces in the solver's report."""
    cw.vc.run(path)
    for f in sorted(os.listdir(path)):
        if f.startswith("log"):
            with open(f"{path}/{f}") as log:
                n = re.search(r"corner wall cells \(two wall faces.*?\): (\d+)", log.read())
            if n:
                return int(n.group(1))
    raise RuntimeError(f"no report of the corner wall cells in {path}")


def main():
    work = sys.argv[1]
    cw.T_OPEN, cw.T_CHECK, cw.T_FLOW = T_END / 2, {"at the end": (T_END / 2,)}, T_END / 2
    ok = True
    for name in ("line", "half"):
        n = corner_cells(cw.build(work, name, 0.004, cw.CASES[name]))
        ok &= cw.vc.report("hopper corner", n == 0,
                           f"34 degree hopper corner, wall {1e3 * cw.CASES[name]:g} mm inside the "
                           f"mesh line: {n} cells with two wall faces (none expected)")
    n = corner_cells(flat_silo.build(work, dict(tEnd=T_END))[0])
    ok &= cw.vc.report("floor corner", n >= 1,
                       f"wall and flat floor: {n} cells with two wall faces (at least 1 expected)")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()

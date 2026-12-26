# Author: Sia Zamani, first version 2026-12-23, celFoam 2.3.0 of 2026-12-26
"""Decision 0161: a plane column in a slice 20 cells thick must settle without blowing up.

argv: work directory
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", d) for d in ("hopper", "void")]
import hopper_case as hc  # noqa: E402
import void_checks as vc  # noqa: E402

THICK = 20


def main():
    work = os.path.abspath(sys.argv[1])
    nx, ny = 6, 20
    depth = 0.75*ny*vc.CELL
    check = dict(tEnd=0.1, maxCo=0.4, writeTimes=[0.1],
                 fill=[-1.0, -1.0, nx*vc.CELL + 1, depth], U0=[0.0, 0.0, 0.0])
    p = vc.make_case(os.path.join(work, "thick"), nx, ny, hc.material(hc.COUTO, "dp"), check)
    path = f"{p}/system/blockMeshDict"
    text = open(path).read()
    new = re.sub(r"(\(\S+ \S+ )%s\)" % re.escape(str(vc.CELL)),
                 r"\g<1>%r)" % (THICK*vc.CELL), text)
    assert new != text
    open(path, "w").write(new)
    with open(f"{p}/system/controlDict", "a") as f:
        f.write("gravityRamp 0.05;\ndamping 100;\n")
    try:
        vc.run(p, 1)
    except RuntimeError as e:
        print("FAIL run stopped:", str(e)[-300:])
        return 1
    lines = open(f"{p}/history.dat").readlines()
    head = lines[0].lstrip("# ").split()
    last = dict(zip(head, map(float, lines[-1].split()[:len(head)])))
    ok = last["Umax"] < 0.05 and last["maxRhoRatio"] < 1.05
    print(f"{'PASS' if ok else 'FAIL'} slice {THICK} cells thick: t {last['t']:.3f} s, "
          f"Umax {last['Umax']:.2e} m/s (limit 0.05), density ratio {last['maxRhoRatio']:.4f} (limit 1.05)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

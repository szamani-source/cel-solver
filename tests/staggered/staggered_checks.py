# Author: Sia Zamani, first version 2026-12-22, celFoam 2.3.0 of 2026-12-26
"""WP SC.3a done-when: the staggered Lagrange step (lagrangeScheme staggered,
decision 0156) on its own.

1. Plane P- and S-waves (strain 1e-6) in a periodic 2D box, Lagrange steps
   only (driver celLagrangeStepCheck): along x, second order (>= 1.9) and
   speed within 0.5 % on 25, 50, 100 cells, without the linear bulk viscosity
   (it damps P-waves at first order by design); at 45 degrees speed within
   1.5 % on 25 cells and 0.2 % on 100. With the default bulk viscosity the
   P-wave keeps its speed within 0.5 %. Momentum conserved to 1e-12.
2. The 45 degree step wave on 2 and 4 processors matches serial to 1e-12.
3. Flat-bottom silo at rest on the wedge with mesh-patch walls (the patch
   run of tests/test_stl_wall_rest.sh, 0.3 s) against the cell-centred
   scheme: wall column creep below 0.01 mm/s, wall normal stress near the
   floor within 6 %, stress ratio of the floor row within 0.03.

    python3 staggered_checks.py WORKDIR
"""
import math
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "lagrange"))
sys.path.insert(0, os.path.join(HERE, "..", "stlrest"))
STAG = "lagrangeScheme staggered;\n"
os.environ["CEL_LAGRANGE_EXTRA"] = STAG
import cases as cs  # noqa: E402
import run_checks as rc  # noqa: E402

fail = []


def report(name, ok, detail):
    print(("PASS: " if ok else "FAIL: ") + name + ": " + detail, flush=True)
    if not ok:
        fail.append(name)


def waves(work):
    drift = 0.0
    os.environ["CEL_LAGRANGE_EXTRA"] = STAG + "bulkViscosityLinear 0;\n"
    for mode, k in [("P", (1, 0, 0)), ("S", (1, 0, 0)), ("P", (1, 1, 0)), ("S", (1, 1, 0))]:
        errs, speeds = [], []
        for n in (25, 50, 100):
            p = rc.wave_case(work, f"wave{mode}{k[1]}_{n}", n, mode, k)
            e, s = rc.sine_error(p, mode, k)
            errs.append(e)
            speeds.append(abs(s))
            drift = max(drift, rc.momentum_drift(p))
        orders = [math.log2(errs[0]/errs[1]), math.log2(errs[1]/errs[2])]
        txt = ("L1 errors " + " ".join(f"{e:.2e}" for e in errs)
               + f", orders {orders[0]:.2f} {orders[1]:.2f}, speed errors "
               + " ".join(f"{100*s:.3f} %" for s in speeds))
        if k[1] == 0:
            report(f"{mode}-wave along x", min(orders) >= 1.9 and max(speeds) <= 0.005,
                   txt + " (order >= 1.9, speed <= 0.5 %)")
        else:
            report(f"{mode}-wave at 45 degrees", speeds[0] <= 0.015 and speeds[2] <= 0.002
                   and errs[2] < errs[1] < errs[0],
                   txt + " (speed <= 1.5 % on 25 cells, <= 0.2 % on 100)")
    os.environ["CEL_LAGRANGE_EXTRA"] = STAG
    p = rc.wave_case(work, "waveP_bulk", 50, "P", (1, 0, 0))
    e, s = rc.sine_error(p, "P", (1, 0, 0))
    drift = max(drift, rc.momentum_drift(p))
    report("P-wave with the default bulk viscosity", abs(s) <= 0.005 and e < 0.05,
           f"speed error {100*s:+.3f} % (<= 0.5 %), L1 error {e:.2e} (< 5e-2)")
    report("momentum conserved", drift <= 1e-12, f"largest drift {drift:.1e} (<= 1e-12)")


def rest(work):
    import stl_rest_checks as sr
    procs = {}
    for name, extra in (("cellCentred", ""), ("staggered", "lagrangeScheme staggered;\\n")):
        e = dict(os.environ, FLAT_H="0.6", FLAT_Y0="-0.0225", FLAT_INSET="0.008",
                 FLAT_R="0.1", FLAT_WALL="patch", FLAT_RULES_EXTRA=extra)
        e.pop("CEL_LAGRANGE_EXTRA", None)
        procs[name] = subprocess.Popen(
            [sys.executable, os.path.join(HERE, "..", "stlrest", "flat_silo.py"),
             f"{work}/{name}", "run", f"tend={sr.T_END}", "topen=9"],
            env=e, stdout=open(f"{work}/log.{name}", "w"), stderr=subprocess.STDOUT)
    for name, p in procs.items():
        if p.wait() != 0:
            report(f"silo at rest, {name}", False, f"run stopped, see {work}/log.{name}")
            return
    res = {n: sr.wall_column(f"{work}/{n}/flat_mc", 0.1) for n in procs}
    for n, (creep, sn, k) in res.items():
        print(f"{n:12s} creep {creep:7.4f} mm/s   wall stress at the floor {sn:6.3f} kPa"
              f"   floor row stress ratio {k:.3f}")
    c, s, k = res["staggered"]
    c0, s0, k0 = res["cellCentred"]
    report("silo at rest: wall column creep", abs(c) <= 0.01, f"{c:.4f} mm/s (<= 0.01)")
    report("silo at rest: wall stress near the floor", abs(s/s0 - 1) <= 0.06,
           f"{s:.3f} kPa against {s0:.3f} kPa ({100*(s/s0 - 1):+.1f} %, limit 6 %)")
    report("silo at rest: floor row stress ratio", abs(k - k0) <= 0.03,
           f"{k:.3f} against {k0:.3f} (within 0.03)")


def main(work):
    only = sys.argv[2:] or ["waves", "parallel", "rest"]
    if "waves" in only:
        waves(work)
    if "parallel" in only:
        os.environ["CEL_LAGRANGE_EXTRA"] = STAG
        n0 = len(rc.failures)
        rc.check_parallel(work)
        if len(rc.failures) > n0:
            fail.append("parallel")
    if "rest" in only:
        rest(work)
    print("FAIL: " + ", ".join(fail) if fail else "PASS: staggered Lagrange step")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))

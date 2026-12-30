# Author: Sia Zamani, first version 2026-11-16, celFoam 2.4.0 of 2026-12-31
"""WP 3.4: the T0 tank discharge rate in celFoam's cycle at E = 0.1, 1 and
10 MPa, and a parallel run against serial (decision 0034).

Same tank, outlet and settings as WP 3.3 (tests/outlet/outlet_checks.py,
decision 0033): 10 mm cells, W 0.4 m, H 0.6 m, D 0.06 m, Mohr-Coulomb c = 0,
phi 35, walls and floor 20 deg, shear cap and rule 9 on (the collapse code,
decision 0032), neither rule 12 nor 13 (decision 0029). Only E changes.

Checks (1, 3 and 4 by default, as tests/test_discharge.sh in CI; 2 with --sweep):
1. Mass balance (tank plus discharged constant to 1e-10) and no stress in
   empty cells, every run.
2. Rate at E = 1 and 10 MPa within 10 percent of the rate at 0.1 MPa (one code
   for collapse and discharge, decision 0029). NOT MET (decision 0034):
   10 mm gives 74.1 / 65.7 / 70.9 kg/s/m (1 MPa -11.3 %), 5 mm on four
   processors 78.0 / 55.0 at 0.1 / 1 MPa (-29 %). This check is the done-when
   of the follow-up package and runs only by hand (tests/manual/).
3. Two processors (split at x = 0.2 m, through the middle of the outlet) at
   E = 0.1 MPa: mass at opening equal to serial to 1e-10, rate within 2 percent
   of serial (a plastic flow parts by round-off growth, decision 0032, so the
   flow is compared by its rate, not cell by cell).
4. The sand has no cohesion, so no cell may hold a pull: the mean stress of
   every cell at most 1e-6 Pa while the top layers begin to fall
   (decision 0210; a pull of 0.1 to 0.4 Pa was left there, and differences in
   the last digit grew through it).

Run after celVoidCheck is built:

    python3 discharge_checks.py WORKDIR                 # checks 1, 3, 4 (CI, ~50 s)
    python3 discharge_checks.py WORKDIR --sweep [--cell 0.005] [--procs 4] [E_MPa ...]

WP 3.6d: --mui adds the T0 mu(I) law (placeholders of decision 0037) and
flowImpedance yes (decisions 0040, 0044, 0045) to the material; --write
t1,t2,... also writes cells_<t>.dat snapshots (for plots). The done-when of
WP 3.6d is check 2 with --mui at 10 mm and at 5 mm
(tests/manual/test_discharge_stiffness.sh).
"""

import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "outlet"))
import outlet_checks as oc  # noqa: E402  (setup, steady_rate, history columns)

E_LIST = [0.1, 1.0, 10.0]          # MPa
T_DIS = 1.0                        # as WP 3.3; at 5 mm and 1 MPa the window ends at 0.9 s
TOL_E = 0.10
TOL_PAR = 0.02
FALL = [0.365, 0.367, 0.369, 0.371, 0.373]     # s, the top layers begin to fall
TOL_PULL = 1e-6                                # Pa
# prototype without rules 12 and 13 (decision 0027, 10 mm): 81 / 73 / 54 kg/s/m
PROTO = {0.1: 81.35, 1.0: 73.0, 10.0: 54.0}
# T0 mu(I) (decision 0037 placeholders) with the flow impedance (WP 3.6c, 3.6c2)
MUI = "mu2 0.961813;\nI0 0.279;\nd 0.001;\nrhoS 2650.0;\nflowImpedance yes;\n"


def case(work, E_mpa, nProcs=1):
    oc.E = E_mpa * 1e6
    oc.T_DIS = T_DIS
    name = f"E{E_mpa:g}" + (f"p{nProcs}" if nProcs > 1 else "")
    path = oc.setup(work, name)
    if nProcs > 1:
        oc.cs.write(f"{path}/system/decomposeParDict",
                    oc.cs.HEADER.format(cls="dictionary", obj="decomposeParDict")
                    + f"numberOfSubdomains {nProcs};\nmethod simple;\n"
                    f"coeffs {{ n ({nProcs} 1 1); }}\n")
    sec = oc.vc.run(path, nProcs)
    h = np.loadtxt(f"{path}/history.dat")
    t, m, out = h[:, oc.T], h[:, oc.MASS] / oc.CELL, h[:, oc.OUT] / oc.CELL
    i_open = int(np.where(t <= oc.T_OPEN + 1e-12)[0][-1])
    m_open = m[i_open]
    rate, win = oc.steady_rate(t[i_open:] - oc.T_OPEN, m[i_open:], m_open)
    C = rate / (oc.RHO * math.sqrt(oc.G_ACC) * oc.D ** 1.5)
    return dict(E=E_mpa, rate=rate, C=C, win=win, m_open=m_open,
                cons=np.abs((m + out) / m[0] - 1.0).max(), s_empty=h[:, oc.SEMPTY].max(),
                steps=int(h[-1, oc.STEP]), sec=sec, m_end=m[-1] / m_open)


def largest_pull(path, times):
    """Largest mean stress of all cells at the times"""
    cells = [np.loadtxt(f"{path}/cells_{t:g}.dat") for t in times]
    return max(c[:, [6, 7, 9]].mean(axis=1).max() for c in cells)


def main():
    work = sys.argv[1]
    args = sys.argv[2:]
    sweep = "--sweep" in args
    procs, cell = 1, oc.CELL
    if "--procs" in args:
        procs = int(args[args.index("--procs") + 1])
    if "--cell" in args:
        cell = float(args[args.index("--cell") + 1])
        oc.CELL = oc.vc.CELL = cell
    mui = "--mui" in args
    if mui:
        os.environ["CEL_EXTRA_MATERIAL"] = MUI + os.environ.get("CEL_EXTRA_MATERIAL", "")
    if "--write" in args:
        oc.WRITE_TIMES = [float(x) for x in args[args.index("--write") + 1].split(",")]
    elif not sweep:
        oc.WRITE_TIMES = FALL
    nums = [a for i, a in enumerate(args) if not a.startswith("--")
            and (i == 0 or args[i - 1] not in ("--procs", "--cell", "--write"))]
    elist = ([float(a) for a in nums] or E_LIST) if sweep else [0.1]
    t_all = time.perf_counter()
    print(f"T0 tank W = {oc.W} m, H = {oc.H} m, outlet D = {oc.D} m, "
          f"{1000 * cell:g} mm cells, Mohr-Coulomb c = 0, phi {oc.PHI:g}; walls {oc.DELTA_W:g} deg; opens at "
          f"{oc.T_OPEN} s;\nshear cap and rule 9 on, neither rule 12 nor 13"
          + ("; mu(I) and flow impedance (WP 3.6d)" if mui else "") + "\n")
    res, runs = [], {}

    def report(name, good, detail):
        res.append(good)
        print(f"  {name}: {detail}: {'PASS' if good else 'FAIL'}")

    for E_mpa in elist:
        r = case(work, E_mpa, procs)
        runs[E_mpa] = r
        print(f"  E = {E_mpa:g} MPa: {r['rate']:.1f} kg/s/m, C = {r['C']:.3f} over t = "
              f"{r['win'][0]:.3f} to {r['win'][1]:.3f} s after opening (prototype "
              f"{PROTO.get(E_mpa, float('nan')):g}); {r['steps']} steps, {r['sec']:.0f} s"
              + (f" on {procs} processors" if procs > 1 else ""))
        sys.stdout.flush()
    print()
    report("1 mass and void", all(r["cons"] <= 1e-10 and r["s_empty"] == 0.0
                                  for r in runs.values()),
           "tank plus discharged to " + ", ".join(f"{r['cons']:.0e}" for r in runs.values())
           + "; stress in empty cells " + ", ".join(f"{r['s_empty']:.0e}"
                                                   for r in runs.values()))
    if len(runs) > 1:
        r0 = runs[elist[0]]["rate"]
        dev = {e: r["rate"] / r0 - 1.0 for e, r in runs.items()}
        report("2 rate against E", all(np.isfinite(d) and abs(d) <= TOL_E for d in dev.values()),
               ", ".join(f"{e:g} MPa {100 * d:+.1f} %" for e, d in dev.items())
               + f" of the {elist[0]:g} MPa rate (within {100 * TOL_E:g} %)")
    if not sweep:
        p = case(work, 0.1, 2)
        s = runs[0.1]
        dmo = abs(p["m_open"] / s["m_open"] - 1.0)
        dr = p["rate"] / s["rate"] - 1.0
        report("3 parallel", dmo <= 1e-10 and abs(dr) <= TOL_PAR and p["cons"] <= 1e-10,
               f"2 processors: mass at opening {dmo:.0e} from serial (<= 1e-10), rate "
               f"{p['rate']:.2f} against {s['rate']:.2f} kg/s/m ({100 * dr:+.2f} %, within "
               f"{100 * TOL_PAR:g} %), mass balance {p['cons']:.0e}; {p['sec']:.0f} s")
        if oc.WRITE_TIMES == FALL:
            pull = largest_pull(f"{work}/E0.1", FALL)
            report("4 no pull", pull <= TOL_PULL,
                   f"largest mean stress {pull:.0e} Pa while the top layers begin to "
                   f"fall (<= {TOL_PULL:g})")
    ok = all(res)
    print(f"\nDischarge (C++) checks: {'ALL PASS' if ok else 'FAILED'} "
          f"({time.perf_counter() - t_all:.0f} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# Author: Sia Zamani, first version 2026-11-18, celFoam 2.4.0 of 2026-12-31
"""WP 3.7b done-when: the T0 tank discharges while an inlet in its lid feeds
it (inlets, decision 0060).

Set-up as the outlet test (tests/outlet/outlet_checks.py, decision 0033) with
the T0 rule set (decision 0050): tank W = 0.4 m, filled to H = 0.6 m, 10 mm
cells, T0 Mohr-Coulomb with the mu(I) placeholders at E = 0.1 MPa (fast; the
rate at T0's E is the tutorial's), walls and floor 20 deg, outlet D = 0.06 m
in the middle of the floor. The lid is 0.1 m above the fill; an inlet of
the outlet's width sits in the middle of the lid. Stress-free fill, gravity
ramp 0.1 s, damping 250 1/s; at t = 0.3 s the outlet opens and the inlet
starts feeding (stress free, rho 1800) at a fixed speed.

Three runs: no feed (reference rate R), feed F = R/2, feed F = R (speed
F / (rho D)), each to 1.3 s.

Checks:
1. Mass balance, every run: tank mass = initial + fed - discharged to 1e-10
   of the initial mass, and nothing fed or discharged before the opening.
2. The discharge rate does not depend on the feed (Beverloo: the rate is set
   at the outlet, not by the head): the rate out with F = R/2 and F = R
   within 10 % of R (steady window 0.35 to 1.0 s after opening).
3. Matched feed: the tank mass stays within 3 % of its mass at the opening
   over the window (the level holds).
4. No stress in empty cells, every run.
5. No bursts, at every step after the opening: the largest stress in any cell stays below
   6 weights of the column, and nothing moves faster than a fall from the lid to the
   floor, sqrt(2 g (H + headroom)) = 3.7 m/s. At 10 MPa without contact across a closing
   gap (decision 0180): 12 to 124 weights and up to 10 m/s with the feed; with it 2 to 4
   weights and 1.5 m/s.

CEL_FED_E sets another stiffness: tests/manual/test_fed_silo_stiff.sh runs 10 MPa, where
a wrong pressure in the flowing material shows (decision 0173). There the runs last 3 s and
the window is 1 to 3 s after the opening, because stiff material takes 0.5 to 1 s to reach
its steady flow (decision 0226). From 1 MPa on (decision 0237):
- the runs have the rules of every silo case of the setup tool (`fullBlend yes`,
  `fullBlendVoid (0.02 0.2)`, `yieldShearJump no`, `slowFlowJump yes`). The rules of the soft runs damp flowing
  material as if it were elastic, and the outflow of a stiff tank rises as it empties.
  One more run, "plain", keeps the rules of the soft runs; checks 1, 4 and 5 hold for it too;
- R is the outflow at the depth of the fed tank: the run without a feed starts 0.75 m deep,
  and R is its mean outflow while it passes 0.63 to 0.57 m;
6. the outflow does not depend on the depth: in that run the mean at 0.5 m and at 0.3 m
   differ by at most 10 %. Without `slowFlowJump` they differ by 23 %.

Run by tests/test_fed_silo.sh after celVoidCheck is built:

    python3 fed_silo_checks.py WORKDIR
"""

import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "void"))
sys.path.insert(0, os.path.join(HERE, "..", "lagrange"))
import void_checks as vc  # noqa: E402  (make_case, run)
import cases as cs  # noqa: E402  (HEADER, write)

RHO, NU, PHI, E = 1800.0, 0.3, 35.0, float(os.environ.get("CEL_FED_E", 1.0e5))
CELL = vc.CELL
W, H, D = 0.40, 0.60, 0.06
HEADROOM = 10                      # cells of void between fill and lid
DELTA_W = 20.0
T_RAMP, DAMPING, T_OPEN = 0.1, 250.0, 0.3
# At 1 MPa and more the flow builds up for 0.5 to 1 s, at a different moment in every run
T_DIS = 1.0 if E < 1e6 else 3.0
WINDOW = (0.35, 1.0) if E < 1e6 else (1.0, 3.0)     # after opening
PEAK_LIMIT = 6.0                   # column weights, check 5
FALL = math.sqrt(2 * vc.G_ACC * (H + HEADROOM * CELL))
MAXCO = 0.4
RULES = ("mu2 0.961813;\nI0 0.279;\nd 0.001;\nrhoS 2650;\nshearCap yes;\n"
         "spreadLayers yes;\nflowImpedance yes;\nnormalCap yes;\n")
STIFF = E >= 1e6
# rules of every silo case of the setup tool (decisions 0185, 0237)
SILO_RULES = ("fullBlend yes;\nfullBlendVoid (0.02 0.2);\nyieldShearJump no;\nslowFlowJump yes;\n"
              if STIFF else "")
DEEP = dict(H=0.75, t_dis=5.6)     # run without a feed: fill [m], time after the opening [s]
# depths of the material between which its outflow is taken [m]: of the fed tank, 0.5 m, 0.3 m
LEVELS = dict(full=(0.63, 0.57), high=(0.53, 0.47), low=(0.33, 0.27))
DEPTH_LIMIT = 0.10                 # change of the outflow from 0.5 to 0.3 m, check 6
# history columns (voidCheck)
STEP, T, MASS, SMAX, SEMPTY, UMAX, OUT, FED = 0, 1, 2, 7, 8, 9, 14, 22


def block_mesh(path, nx, ny):
    """Three blocks along x: the outlet is the middle block's floor, the
    inlet the middle block's lid."""
    n_mid = int(round(D / CELL))
    n_side = (nx - n_mid) // 2
    xs = [0.0, n_side * CELL, (n_side + n_mid) * CELL, W]
    Hd = ny * CELL
    verts = ([f"({x!r} 0 0)" for x in xs] + [f"({x!r} {Hd!r} 0)" for x in xs]
             + [f"({x!r} 0 {CELL!r})" for x in xs] + [f"({x!r} {Hd!r} {CELL!r})" for x in xs])
    ncell = [n_side, n_mid, n_side]
    blocks = [f"    hex ({b} {b + 1} {5 + b} {4 + b} {8 + b} {9 + b} {13 + b} {12 + b}) "
              f"({ncell[b]} {ny} 1) simpleGrading (1 1 1)" for b in range(3)]

    def ymin(b):
        return f"({b} {b + 1} {9 + b} {8 + b})"

    def ymax(b):
        return f"({4 + b} {12 + b} {13 + b} {5 + b})"

    patches = {
        "left": "(0 8 12 4)",
        "right": "(3 7 15 11)",
        "bottom": ymin(0) + " " + ymin(2),
        "outlet": ymin(1),
        "top": ymax(0) + " " + ymax(2),
        "inlet": ymax(1),
    }
    pt = [f"    {n}\n    {{\n        type patch;\n        faces ({f});\n    }}"
          for n, f in patches.items()]
    empty = " ".join(f"({b} {4 + b} {5 + b} {b + 1}) ({8 + b} {9 + b} {13 + b} {12 + b})"
                     for b in range(3))
    pt.append(f"    frontAndBack\n    {{\n        type empty;\n        faces ({empty});\n    }}")
    cs.write(f"{path}/system/blockMeshDict",
             cs.HEADER.format(cls="dictionary", obj="blockMeshDict")
             + "scale 1;\nvertices\n(\n    " + "\n    ".join(verts) + "\n);\nblocks\n(\n"
             + "\n".join(blocks) + "\n);\nboundary\n(\n" + "\n".join(pt) + "\n);\n")


def setup(work, name, feed, H=H, t_dis=T_DIS, rules=RULES + SILO_RULES):
    """feed: mass rate per metre of depth [kg/s/m] (0: inlet never opens)."""
    nx = int(round(W / CELL))
    ny = int(math.ceil(H / CELL - 1e-9)) + HEADROOM
    path = f"{work}/{name}"
    material = (f"type mohrCoulomb;\nE {E!r};\nnu {NU!r};\nphi {PHI!r};\nc 0;\npsi 0;\n"
                "sigmaT 0;\n" + rules)
    check = dict(fill=[0.0, 0.0, W, H], U0=[0.0, 0.0, 0.0], tEnd=T_OPEN + t_dis,
                 maxCo=MAXCO, writeTimes=[T_OPEN])
    vc.make_case(path, nx, ny, material, check)
    block_mesh(path, nx, ny)
    mp = f"{path}/constant/materialProperties"
    txt = open(mp).read()
    txt = txt.replace(f"rho {vc.RHO};", f"rho {RHO};")
    for w in ("left", "right", "bottom"):
        txt = txt.replace(f"    {w} {{ friction 0; }}", f"    {w} {{ friction {DELTA_W!r}; }}")
    txt += f"outlets\n{{\n    outlet {{ friction {DELTA_W!r}; openTime {T_OPEN!r}; }}\n}}\n"
    speed = float(feed) / (RHO * D)
    start = T_OPEN if feed > 0 else 1e30
    txt += (f"inlets\n{{\n    inlet\n    {{\n        speed {speed!r};\n"
            f"        startTime {start!r};\n        density {RHO!r};\n    }}\n}}\n")
    open(mp, "w").write(txt)
    open(f"{path}/system/controlDict", "a").write(
        f"gravityRamp {T_RAMP!r};\ndamping {DAMPING!r};\n")
    return path


def rate(t, y):
    """Least-squares slope of y over the steady window after opening."""
    sel = (t >= T_OPEN + WINDOW[0]) & (t <= T_OPEN + WINDOW[1])
    return np.polyfit(t[sel], y[sel], 1)[0]


def rate_between(r, levels):
    """Mean outflow of run r while the depth of its material falls through `levels`."""
    depth = r["m"] / (RHO * W)
    i, j = (int(np.searchsorted(-depth, -y)) for y in levels)
    return (r["out"][j] - r["out"][i]) / (r["t"][j] - r["t"][i])


def run_case(work, name, feed, **deep):
    path = setup(work, name, feed, **deep)
    sec = vc.run(path)
    h = np.loadtxt(f"{path}/history.dat")
    # per metre of depth (the mesh is one cell, CELL, thick)
    t, m, out, fed = h[:, T], h[:, MASS] / CELL, h[:, OUT] / CELL, h[:, FED] / CELL
    m0 = m[0]
    closed = t <= T_OPEN + 1e-12
    before = max(np.abs(out[closed]).max(), np.abs(fed[closed]).max())
    bal = np.abs((m - fed + out) / m0 - 1.0).max()
    i_open = int(np.where(closed)[0][-1])
    sel = (t >= T_OPEN + WINDOW[0]) & (t <= T_OPEN + WINDOW[1])
    return dict(name=name, feed=feed, sec=sec, steps=int(h[-1, STEP]), t=t, m=m, out=out,
                before=before, bal=bal, r_out=rate(t, out), r_tank=rate(t, m),
                m_open=m[i_open], dm_win=np.abs(m[sel] / m[i_open] - 1.0).max(),
                peak=h[~closed, SMAX].max() / (RHO * vc.G_ACC * H),
                fast=h[~closed, UMAX].max(),
                s_empty=h[:, SEMPTY].max(), fed_end=fed[-1], out_end=out[-1])


def main():
    work = sys.argv[1]
    t_all = time.perf_counter()
    ref = run_case(work, "unfed", 0.0, **(DEEP if STIFF else {}))
    R = float(rate_between(ref, LEVELS["full"]) if STIFF else ref["r_out"])
    cases = [("half", 0.5 * R, {}), ("matched", R, {})]
    if STIFF:
        cases.append(("plain", R, dict(rules=RULES)))
    with ThreadPoolExecutor(2) as pool:
        half, full, *plain = pool.map(lambda c: run_case(work, c[0], c[1], **c[2]), cases)
    runs = (ref, half, full, *plain)

    print(f"T0 tank W = {W} m, H = {H} m, outlet D = {D} m, 10 mm cells, Mohr-Coulomb "
          f"phi {PHI:g}, E = {E / 1e6:g} MPa, T0 rule set;")
    print(f"lid {HEADROOM * CELL:g} m above the fill, inlet D wide in its middle; outlet "
          f"opens and feed starts at {T_OPEN} s; rates over {WINDOW[0]} to {WINDOW[1]} s "
          "after opening (kg/s/m)" + (f"; the run without a feed starts {DEEP['H']} m deep, and the "
                                      f"feed is its rate at {H} m, {R:.1f}" if STIFF else ""))
    for r in runs:
        print(f"  {r['name']:8s} feed {r['feed']:6.2f}: out {r['r_out']:6.2f}, tank "
              f"{r['r_tank']:+7.2f}; fed {r['fed_end']:.2f}, discharged {r['out_end']:.2f} "
              f"kg/m; {r['steps']} steps ({r['sec']:.0f} s)")
    print()
    res = []

    def report(name, good, detail):
        res.append(good)
        print(f"  {name}: {detail}: {'PASS' if good else 'FAIL'}")

    bal = max(r["bal"] for r in runs)
    before = max(r["before"] for r in runs)
    report("1 mass balance", bal <= 1e-10 and before == 0.0,
           f"tank = initial + fed - discharged to {bal:.0e} (<= 1e-10); fed or discharged "
           f"before opening {before:.0e} (0)")
    dev = [r["r_out"] / R - 1.0 for r in (half, full)]
    report("2 rate independent of the feed", max(abs(d) for d in dev) <= 0.10,
           f"rate out {100 * dev[0]:+.1f} % (half feed), {100 * dev[1]:+.1f} % (matched) "
           f"of the unfed {R:.1f} kg/s/m (within 10 %)")
    report("3 matched feed", full["dm_win"] <= 0.03,
           f"tank mass within {100 * full['dm_win']:.2f} % of its mass at opening (<= 3 %)")
    se = max(r["s_empty"] for r in runs)
    report("4 empty cells", se == 0.0, f"largest stress in empty cells {se:.0e} Pa (0)")
    peak, fast = max(r["peak"] for r in runs), max(r["fast"] for r in runs)
    report("5 no bursts", peak <= PEAK_LIMIT and fast <= FALL,
           f"largest stress {peak:.1f} weights of the column (<= {PEAK_LIMIT:g}), largest "
           f"speed {fast:.2f} m/s (<= {FALL:.1f})")
    if STIFF:
        hi, lo = (rate_between(ref, LEVELS[k]) for k in ("high", "low"))
        report("6 rate independent of the depth", abs(lo / hi - 1.0) <= DEPTH_LIMIT,
               f"{hi:.1f} kg/s/m at 50 cm and {lo:.1f} at 30 cm, {100 * (lo / hi - 1):+.1f} % "
               f"(within {100 * DEPTH_LIMIT:.0f} %)")
    ok = all(res)
    print(f"\nFed silo checks: {'ALL PASS' if ok else 'FAILED'} "
          f"({time.perf_counter() - t_all:.0f} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

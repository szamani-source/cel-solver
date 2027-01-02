# Author: Sia Zamani, first version 2027-01-02, celFoam 2.4.0 of 2026-12-31
"""Swings of the stress in the hopper of a tall silo while it empties, with and
without `loosening 0.01; slowFlowMin 0.1;` (WP SC.26, decision 0236).

A round silo of radius 2 m and 12 m height on a cone of 25 degrees, outlet
radius 0.2 m, dry sand (friction 40 degrees, Drucker-Prager, E 10 MPa), coarse
cells (8 across the radius, 984 in all). The outlet opens at 1 s. From 1.5 to
2.2 s the cells are written every 0.05 s, 15 moments. Swing of a row: standard
deviation in time of its mean vertical stress, a straight trend removed, over its
mean in time. Two runs of each kind that differ in the time step (maxCo 0.4 and
0.35), because one run scatters.

1. the median swing of the rows of the hopper falls to less than 0.7 of its
   value without the two entries (0.53 measured);
2. the outflow stays within 5 % (0 % measured).

It prints the mean of the lowest rows beside Walters' theory.

    python3 hopper_swings.py WORKDIR
"""

import glob
import math
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "tools")]
import conical_silo_theory as theory  # noqa: E402
import cut_wall_checks as cw  # noqa: E402

os.environ["CEL_DP_FIT"] = "plane_strain"
bc = cw.bc
R, ROUT, HC, BETA, RHO, MU, PHI = 2.0, 0.2, 8.0, 25.0, 1500.0, 0.35, 40.0
HT = (R - ROUT) / math.tan(math.radians(BETA))
H0, H1, HU = 0.025, 0.08, 0.20                    # cell heights: outlet, top of the cone, cylinder
OPEN, START, END, NC = 1.0, 1.5, 2.2, 8
SILO = "yieldShearJump no;\nslowFlowJump yes;\nfullBlendVoid (0.02 0.2);\n"
RUNS = {"usual_0.4": "", "usual_0.35": "",
        "loose_0.4": "loosening 0.01;\nslowFlowMin 0.1;\n", "loose_0.35": "loosening 0.01;\nslowFlowMin 0.1;\n"}
SLICES = math.pi / (math.sin(math.radians(2.5)) * math.cos(math.radians(2.5)))      # wedge of 5 degrees to full circle
HEIGHTS = (0.5, 1.0, 1.5, 2.0)


def make(work, name):
    """Mesh fitted to the wall, no STL; gravity over 0.5 s, then at rest until the outlet opens."""
    old, calls = bc.graded, []

    def graded(length, _):
        calls.append(length)
        return old(length, [bc.seg(1.5, H0, 0.05), bc.seg(length - 1.5, 0.05, H1)] if len(calls) == 1 else
                   [bc.seg(1.5, H1, HU), bc.seg(length - 1.5, HU, HU)])

    times = [round(float(t), 3) for t in np.arange(START, END + 1e-9, 0.05)]
    bc.graded = graded
    try:
        p, _ = bc.aligned_buffered_case(
            work, name, "dp", dict(tEnd=END, maxCo=float(name.split("_")[1]), tOpen=OPEN, writeTimes=times),
            c=dict(R=R, Rout=ROUT, Hc=HC, beta=BETA, rho=RHO, E=10e6, nu=0.3, phi=PHI, psi=1.0, mu=MU),
            ncols=NC, wall_ratio=0.5, outlet_wall_ratio=1.0, y_t=HT, h_top=HU, patch_wall=True)
    finally:
        bc.graded = old
    f = f"{p}/system/voidCheckDict"
    s = open(f).read()
    t = re.sub(r"fill \(-1\.0 (\S+) 1\.0 ", r"fill (-10.0 \1 10.0 ", s)        # the silo is wider than 1 m
    assert t != s
    open(f, "w").write(t)
    with open(f"{p}/system/controlDict", "a") as h:
        h.write("gravityRamp 0.5;\ndamping 25;\n")
    with open(f"{p}/constant/materialProperties", "a") as h:
        h.write(SILO + RUNS[name])
    return p


def read(p):
    """Row heights, mean vertical stress [time, row] in kPa (pressure positive), outflow in kg/s."""
    files = sorted(glob.glob(f"{p}/cells_*.dat"), key=lambda f: float(os.path.basename(f)[6:-4]))
    a = np.array([np.loadtxt(f) for f in files if float(os.path.basename(f)[6:-4]) >= START - 1e-9])
    a = a.reshape(len(a), -1, NC, a.shape[2])
    x, y = a[0, :, :, 0], a[0, :, :, 1].mean(1)
    edge = np.zeros((len(y), NC + 1))
    for i in range(NC):
        edge[:, i + 1] = 2 * x[:, i] - edge[:, i]
    w = np.maximum(edge[:, 1:]**2 - edge[:, :-1]**2, 1e-9)
    v = -(a[..., 7] * (w / w.sum(1)[:, None])).sum(2) / 1e3
    with open(f"{p}/history.dat") as h:
        rows = [line.split()[:15] for line in h if line[:1].isdigit()]
    h = np.array([r for r in rows if len(r) == 15], float)
    q = np.interp([START, END], h[:, 1], h[:, 14])
    return y, v, (q[1] - q[0]) / (END - START) * SLICES


def swing(y, v):
    k = np.arange(len(v))
    res = v - np.array([np.polyval(np.polyfit(k, c, 1), k) for c in v.T]).T
    hop = y < HT
    return float(np.median(res.std(0)[hop] / v.mean(0)[hop]))


def main(work):
    with ThreadPoolExecutor(min(4, os.cpu_count() or 1)) as ex:
        list(ex.map(cw.vc.run, [make(work, n) for n in RUNS]))
    out = {n: read(f"{work}/{n}") for n in RUNS}
    s = {n: swing(y, v) for n, (y, v, _) in out.items()}
    near = {n: [int(np.argmin(abs(out[n][0] - z))) for z in HEIGHTS] for n in RUNS}
    print("Vertical stress in the hopper, mean over the row (kPa), 0.5 to 1.2 s after the opening")
    print("  run          " + "".join(f"{z:>14.1f} m" for z in HEIGHTS) + "   swing   outflow kg/s")
    for n, (_, v, q) in out.items():
        print(f"  {n:<13}" + "".join(f"{v[:, i].mean():9.1f} +-{v[:, i].std():4.1f}" for i in near[n])
              + f"   {100 * s[n]:4.0f} %  {q:6.0f}")
    silo = theory.ConicalSilo(R, ROUT, BETA, HC, RHO, MU, PHI, "dp")
    mean = {k: np.mean([out[n][2] for n in RUNS if n.startswith(k)]) for k in ("usual", "loose")}
    y, sec, _, _ = silo.stresses(mean["usual"], 0.0)
    print("  Walters      " + "".join(f"{np.interp(z, y, sec) / 1e3:9.1f}       " for z in HEIGHTS)
          + f"          {silo.beverloo():6.0f} (Beverloo, C 0.58)")
    part = np.mean([s[n] for n in RUNS if n.startswith("loose")]) / np.mean([s[n] for n in RUNS if n.startswith("usual")])
    dq = mean["loose"] / mean["usual"] - 1
    ok = [part < 0.7, abs(dq) <= 0.05]
    print(f"{'PASS' if ok[0] else 'FAIL'}  the swing falls to {part:.2f} of its value (limit 0.7)")
    print(f"{'PASS' if ok[1] else 'FAIL'}  the outflow changes by {100 * dq:+.1f} % (limit 5 %)")
    print("ALL PASS" if all(ok) else "FAILED")
    return 0 if all(ok) else 1


if __name__ == "__main__":
    os.makedirs(sys.argv[1], exist_ok=True)
    sys.exit(main(sys.argv[1]))

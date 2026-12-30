# Author: Sia Zamani, first version 2026-12-25, celFoam 2.4.0 of 2026-12-31
"""WP 3.7c done-when: filling a silo through a solid inlet while the outlet is
closed (decision 0172).

A. Falling and heaping with the settling damping on. The box of
   inlet_checks.py (0.2 x 0.3 m, 10 mm cells, inlet 0.04 m in the lid,
   0.5 m/s, here from t = 0 to 0.2 s) with `damping 100`, `damping 0`, and
   material placed at the start on the floor.
   1. The first of the feed falls freely: the lower end of the stream at
      t = 0.1 s (the last cell with half the fraction v/U of a free fall) is
      within a cell and a half of h = v t + g t^2/2, damping on.
      (Before 0172 it sank at g/damping = 0.1 m/s.)
   2. The heap at the end has the column heights of the run without damping,
      to 1 mm.
   3. A `dampingStart` damps everything from that time on: 0.1 s later nothing
      moves faster than the speed at which damped material falls, g/damping.
B. A full, closed box with the inlet pushing at 0.1 m/s.
   4. With maxPressure 1000 the pressure under the inlet stays below
      1.1 times that, and the inlet stops taking material in; on 5 mm cells
      too, also after 0.3 s, and no part of the inlet carries more
      than 1.1 times the limit there (decision 0208: a face that could only
      move in was pumped up to 1.25 times by the pressure waves).
   5. Without it the pressure passes the weight of a full column, and the log
      says so and names maxPressure.
C. A stream falling from the inlet through a tall, empty box (1 m).
   Free fall: U^2 = v^2 + 2 g h at depth h, and the stream thins out so that
   alpha U = v (no material gathers on the way).
   6. Rows 0.05 to 0.6 m below the inlet at t = 0.38 s: speed within 6 % of
      free fall, flux within 5 % of the inlet's (rms over the rows).
   7. The centre of mass of the stream has fallen v t/2 + g t^2/6, within
      3 %.
   (Before 0173 it fell in solid clumps with gaps between them, 30 % off.)
D. The same stream, E 10 MPa, lands on the floor 0.8 m below at 4 m/s.
   8. Up to 0.15 s after that the material on the floor has the density of
      the feed: on average within 1 %, in no cell more than 3 % above it.
      (Its weight and the impact compress it by 0.05 %. Before 0173 it was
      3 % too dense on average, up to 18 % in single cells, without any
      pressure. Cause: a cell with a hair of void was not in contact with
      the material that closed in on it from above, which went on filling
      it, decision 0180.)
E. A small silo written by the setup tool, STL walls (celFoam).
   9. inletDiameter 0.2, inletRate 10: the patch inlet exists, the log's fed
      mass is the rate times the time (wedge part) to 1e-6, no warning.
   10. The whole top as the inlet: the log warns that part of it feeds behind
      the wall, and gives the share of the area (from the geometry, within one
      percentage point).
   11. Wrong input is refused: an inlet wider than the silo, and maxPressure
      below pressure.
   12. The same silo hot (70 C, empty cells 20 C), with the pore gas, on wider
      cells (one cell of wall between the bed and the empty cells behind it):
      the feed comes in at 70 C and shares its heat with the 20 C air of the
      cells it falls into: every fed cell has the temperature of that heat
      balance within 0.2 K (0.6 % grains: 63.8 C). No cell shows a
      temperature outside 20 to 70 C or a gas pressure above 1 kPa. (Before,
      cells inside the wall showed -102 C, the mean of the bed and an empty
      cell, and -42 or +17 kPa; before 0176 the air took no heat, 6 K off.)

    python3 silo_inlet_checks.py WORKDIR
"""

import math
import os
import re
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import inlet_checks as ic  # noqa: E402

vc = ic.vc
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
G = 9.81
MASS = 2              # column of history.dat
SILO = """case: small
template: conicalHopper
geometry:
  diameter: 0.4
  cylinderHeight: 0.35
  hopperAngle: 34.3
  outletDiameter: 0.14
  fillHeight: 0.42
{inlet}walls:
  filletTransition: 0.002
  filletOutlet: 0.01
  frictionCoefficient: 0.2
mesh:
  outletCell: 0.006
  hopperTopCell: 0.010
  topCell: 0.012
  columns: {columns}
  headroom: 0.15
material:
  model: mohrCoulomb
  rho: 856
  E: 1.0e5
  nu: 0.3
  phi: 30.17
  psi: 1.0
  c: 0
  d: 0.004
  rhoS: 1380
  mu2: 0.8412
run:
  openTime: 0.3
  endTime: {end}
  writeInterval: {end}
  nProcs: 1
"""
HOT = """gas:
  model: poreGas
  rhoP: 1380
  d: 0.004
thermal:
  model: equilibrium
  c: 1620
  conductivity: constant
  k: 0.16
  T0: 343.15
  voidT: 293.15
  variableGas: yes
"""
results = []


def report(name, ok, detail):
    results.append(bool(ok))
    print(f"  {name}: {detail}: {'PASS' if ok else 'FAIL'}")


def edit(path, old, new):
    s = open(path).read()
    if old not in s:
        raise SystemExit(f"{path}: '{old}' not found")
    open(path, "w").write(s.replace(old, new))


def box(work, name, tEnd, stop, control="", inlet="", speed=None, fill=None, height=0.3,
        times=(), young=None, refine=1):
    """The box of inlet_checks.py with other times and entries."""
    keep = ic.T_START, ic.T_STOP, ic.T_END, ic.H, ic.S_IN
    ic.T_START, ic.T_STOP, ic.T_END, ic.H = 0.0, stop, tEnd, height
    ic.S_IN = speed or ic.S_IN
    path = ic.setup(work, name, refine=refine)
    ic.T_START, ic.T_STOP, ic.T_END, ic.H, ic.S_IN = keep
    with open(f"{path}/system/controlDict", "a") as f:
        f.write(control)
    if inlet:
        edit(f"{path}/constant/materialProperties", "        friction 0;\n    }\n",
             f"        friction 0;\n        {inlet}\n    }}\n")
    if young:
        m = f"{path}/constant/materialProperties"
        text = re.sub(r"\bE [^;]*;", f"E {young!r};", open(m).read())
        open(m, "w").write(text)
    d = f"{path}/system/voidCheckDict"
    s = open(d).read()
    s = re.sub(r"writeTimes[^;]*;", "writeTimes (" + " ".join(map(repr, times)) + ");", s)
    if fill:
        s = re.sub(r"\bfill[^;]*;", "fill (" + " ".join(map(repr, fill)) + ");", s)
    open(d, "w").write(s)
    vc.run(path)
    return path


def heights(cells):
    """Height of material in each cell column [m]."""
    xs = np.unique(cells[:, 0].round(4))
    return np.array([cells[abs(cells[:, 0] - x) < 1e-3, 2].sum() * ic.CELL for x in xs])


def check_heap(work):
    print("A. Feed into a box while the settling damping is on (100 1/s)")
    stop, tEnd, look = 0.2, 0.6, 0.1
    on = box(work, "heapOn", tEnd, stop, "damping 100;\n", times=(look,))
    off = box(work, "heapOff", tEnd, stop, "damping 0;\n", times=(look,))
    c = np.loadtxt(f"{on}/cells_{look!r}.dat")
    thin = ic.S_IN / np.sqrt(ic.S_IN ** 2 + 2 * G * (ic.H - c[:, 1]))
    low = ic.H - (c[c[:, 2] > 0.5 * thin, 1].min() - 0.5 * ic.CELL)
    want = ic.S_IN * look + 0.5 * G * look ** 2
    report("1 the feed falls freely", abs(low - want) <= 1.5 * ic.CELL,
           f"stream {100 * low:.1f} cm long after {look} s, free fall {100 * want:.1f} cm "
           f"(within {150 * ic.CELL:.1f}; damped it would be "
           f"{100 * (G / 100 * look):.1f} to {100 * ic.S_IN * look:.1f})")
    a, b = (heights(np.loadtxt(f"{p}/cells.dat")) for p in (on, off))
    d = np.abs(a - b).max()
    report("2 same heap as without damping", d <= 1e-3 and b.max() > 0.03,
           f"heights {' '.join(f'{100 * v:.1f}' for v in a[:len(a) // 2])} cm (half), "
           f"largest difference {1000 * d:.2g} mm (<= 1)")
    st = box(work, "heapStart", 0.4, stop, "damping 100;\ndampingStart 0.3;\n")
    def speed(p):
        h = np.loadtxt(f"{p}/history.dat")
        return h[np.argmin(abs(h[:, ic.T] - 0.4)), ic.UMAX]

    slow, free = speed(st), speed(on)
    report("3 dampingStart damps the heap too", slow <= 1.05 * G / 100 < free,
           f"largest speed at 0.4 s {slow:.3f} m/s with dampingStart 0.3, {free:.3f} without "
           f"(damped material falls at g/damping = {G / 100:.3f})")


def check_choke(work):
    print("B. A full, closed box with an inlet that pushes at 0.1 m/s")
    H, limit, tEnd, late = 0.1, 1000.0, 0.08, 0.3
    kw = dict(speed=0.1, height=H, fill=(-1.0, -1.0, 1.0, 1.0))
    a = box(work, "choke", tEnd, 1.0, "damping 100;\n", f"maxPressure {limit!r};", **kw)
    b = box(work, "push", tEnd, 1.0, "damping 100;\n", **kw)
    fine = box(work, "chokeFine", late, 1.0, "damping 100;\n", f"maxPressure {limit!r};", refine=2,
               **kw)

    def below(p):
        c = vc.cells(p)
        return c[(c[:, 1] > H - ic.CELL) & (abs(c[:, 0] - 0.5 * ic.W) < 0.5 * ic.WIN)]

    def under(p):
        return -below(p)[:, 7].mean()

    def face(p):
        """Largest pressure at the inlet itself, from its two rows of cells."""
        c = below(p)
        y = np.unique(c[:, 1].round(6))
        first, second = (c[abs(c[:, 1] - v) < 1e-6] for v in (y[-1], y[-2]))
        first, second = (r[np.argsort(r[:, 0]), 7] for r in (first, second))
        return -(1.5 * first - 0.5 * second).min()

    ha, hf = (np.loadtxt(f"{p}/history.dat") for p in (a, fine))

    def taken(h, tEnd):
        k = h[:, ic.T] > 0.75 * tEnd
        return np.ptp(h[k, ic.CHARGED]) / (ic.RHO * 0.1 * ic.WIN * ic.CELL * np.ptp(h[k, ic.T]))

    report("4 choke feed", under(a) <= 1.1 * limit and taken(ha, tEnd) <= 0.05,
           f"pressure under the inlet {under(a):.0f} Pa (<= {1.1 * limit:.0f}), takes in "
           f"{100 * taken(ha, tEnd):.1f} % of its rate at the end (<= 5)")
    # Mass in the box against the mass fed; what goes back into the feed counts as not fed
    off = max(abs(h[-1, MASS] - h[0, MASS] - h[-1, ic.CHARGED]) / h[0, MASS] for h in (ha, hf))
    report("4 the same on 5 mm cells",
           max(under(fine), face(fine)) <= 1.1 * limit and taken(hf, late) <= 0.05 and off < 1e-12,
           f"pressure under the inlet {under(fine):.0f} Pa, largest at a face of it {face(fine):.0f} "
           f"(<= {1.1 * limit:.0f}), takes in {100 * taken(hf, late):.1f} % of its rate (<= 5), "
           f"mass off by {off:.0e} (< 1e-12)")
    column = ic.RHO * G * H
    log = "".join(open(os.path.join(b, f), errors="replace").read()
                  for f in os.listdir(b) if f.startswith("log"))
    said = "presses on a full silo" in log and "maxPressure" in log
    report("5 warning without a limit", said and under(b) > column,
           f"pressure {under(b):.0f} Pa, a full column weighs {column:.0f} Pa, "
           f"{'said in the log' if said else 'NOT said in the log'}")
    return a


def check_stream(work):
    print("C. A stream falling through a tall, empty box")
    H, v, t = 1.0, 0.4, 0.38
    path = box(work, "stream", t, 1.0, "damping 100;\n", speed=v, height=H)
    c = vc.cells(path)
    c = c[c[:, 2] > 1e-9]
    m, h = c[:, 3], H - c[:, 1]
    du, df = [], []
    for d in np.unique(h.round(4)):
        if 0.05 < d < 0.6:
            row = abs(h - d) < 1e-3
            free = math.sqrt(v * v + 2 * G * d)
            du.append(-(m[row] * c[row, 5]).sum() / m[row].sum() / free - 1)
            df.append(-(m[row] * c[row, 5]).sum() * ic.CELL / (ic.RHO * v * ic.WIN) - 1)
    du, df = (np.sqrt(np.mean(np.square(e))) if e else 1.0 for e in (du, df))
    report("6 free fall and thinning", du <= 0.06 and df <= 0.05,
           f"off by {100 * du:.1f} % in speed (<= 6) and {100 * df:.1f} % in flux (<= 5)")
    mid, want = (m * h).sum() / m.sum(), v * t / 2 + G * t ** 2 / 6
    report("7 centre of mass", abs(mid / want - 1) <= 0.03,
           f"fallen {100 * mid:.1f} cm, by hand {100 * want:.1f} ({100 * (mid / want - 1):+.1f} %, "
           "within 3)")


def check_landing(work):
    print("D. The stream lands on the floor")
    rho = 1800.0
    times = (0.45, 0.5, 0.55)
    path = box(work, "landing", times[-1], times[-1], speed=0.5, height=0.8, times=times,
               young=1e7)
    mean, worst = 0.0, 0.0
    for t in times:
        a = np.loadtxt(f"{path}/cells_{t!r}.dat")
        a = a[(a[:, 2] > 0.5) & (a[:, 1] < 0.2)]
        excess = a[:, 3] / a[:, 2] / rho - 1        # a[:, 3]: mass per volume of the cell
        mean = max(mean, abs(np.average(excess, weights=a[:, 3])))
        worst = max(worst, excess.max())
    report("8 density where it lands", mean <= 0.01 and worst <= 0.03,
           f"mean {100 * mean:.2f} % off the feed (<= 1), densest cell {100 * worst:+.1f} % (<= 3)")


def silo(work, name, end, change=None, more="", columns=20, **inlet):
    """Write a silo with the setup tool, run it, return (path, log)."""
    path = os.path.join(work, name)
    with open(f"{path}.yaml", "w") as f:
        f.write(SILO.format(end=end, inlet="".join(
            f"  {k}: {v}\n" for k, v in inlet.items()), columns=columns) + more)
    r = subprocess.run([sys.executable, f"{ROOT}/tools/celSetup", f"{path}.yaml", path],
                       capture_output=True, text=True)
    if r.returncode != 0:
        print("  setup tool: " + (r.stdout + r.stderr).strip().splitlines()[-1][:150])
        return None, r.stdout + r.stderr
    if change:
        change(path)
    r = subprocess.run(["celFoam"], cwd=path, capture_output=True, text=True,
                       env=dict(os.environ, PWD=path))
    return path, r.stdout + r.stderr


def check_silo(work):
    print("E. A small silo from the setup tool, STL walls")
    end = 0.01
    path, log = silo(work, "silo", end, inletDiameter=0.2, inletRate=10)
    fed = [float(v) for v in re.findall(r"^Fed mass\s+= (\S+)", log, re.M)]
    part = 0.0
    if path:
        # the wedge's share of the circle; its faces are flat
        s = open(f"{path}/system/celSetup.json").read()
        part = math.sin(2 * float(re.search(r'"theta": ([0-9.e-]+)', s).group(1))) / (2 * math.pi)
        s = open(f"{path}/constant/polyMesh/boundary").read()
    want = 10 * end * part
    err = abs(fed[-1] / want - 1) if fed else 1.0
    report("9 inlet by diameter and kg/s", path and "inlet" in s and err <= 1e-6
           and "past a wall" not in log,
           f"fed {fed[-1] if fed else float('nan'):.6g} kg in {end} s, off by {err:.0e} (<= 1e-6), "
           f"warning behind the wall: {'yes' if 'past a wall' in log else 'no'}")

    def whole(p):
        mp = f"{p}/constant/materialProperties"
        edit(mp, "    top       { friction 0.0; }\n", "")
        with open(mp, "a") as f:
            f.write("inlets { top { speed 0.05; } }\n")

    path, log = silo(work, "whole", 0.001, whole)
    m = re.search(r"reaches past a wall: (\S+) % of its open area", log)
    share = float(m.group(1)) if m else float("nan")
    x = max(float(v) for v in re.findall(r"^\s*\((\S+) \S+ \S+\)", open(
        f"{path}/constant/polyMesh/points").read(), re.M)) if path else 1.0
    out = 0.22                                   # outer radius of the 20 mm shell
    geo = 100 * (x * x - out * out) / (x * x - out * out + 0.2 ** 2)
    report("10 whole top as the inlet", m and abs(share - geo) <= 1.0,
           f"warned: {share:.1f} % feeds behind the wall (geometry {geo:.1f})")

    _, log = silo(work, "wide", end, inletDiameter=0.5, inletRate=10)
    refused = "at most the silo's" in log

    def low(p):
        edit(f"{p}/constant/materialProperties", "pressure    0.0;", "pressure    100;")

    _, log2 = silo(work, "low", end, low, inletDiameter=0.2, inletSpeed=0.3, inletMaxPressure=50)
    refused2 = "must be above its pressure" in log2
    report("11 wrong input refused", refused and refused2,
           f"inlet wider than the silo: {'refused' if refused else 'ACCEPTED'}, "
           f"maxPressure below pressure: {'refused' if refused2 else 'ACCEPTED'}")


    path, log = silo(work, "hot", 0.004, more=HOT, columns=14, inletDiameter=0.2, inletRate=10)
    last = max((d for d in os.listdir(path) if re.fullmatch(r"0\.\d+", d)), key=float) if path else ""

    def field(name):
        s = open(f"{path}/{last}/{name}").read()
        return np.array(s[s.index("(") + 1:s.index("\n)")].split(), float)

    T, p, fed, rho = ((field(k) for k in ("T", "p", "fed", "rho")) if last
                      else (np.zeros(1),) * 4)
    new = T[fed > 0.5]
    # heat of the grains (c 1620) and of the air at 293.15 K in the voids between them
    grains = 1620 * rho[fed > 0.5]
    air = 1006 * 101325 / (287.05 * 293.15) * (1 - rho[fed > 0.5] / 1380)
    mix = (grains * 343.15 + air * 293.15) / (grains + air)
    off = np.abs(new - mix).max() if len(new) else 1e30
    report("12 with gas and heat", len(new) > 0 and off < 0.2
           and T.min() > 293.14 and T.max() < 343.16 and np.abs(p).max() < 1000,
           f"fed material {new.min() if len(new) else 0:.2f} to {new.max() if len(new) else 0:.2f} K "
           f"(within {off:.2f} of the heat balance, <= 0.2), all cells {T.min():.1f} to {T.max():.1f} K, gas pressure up to {np.abs(p).max():.0f} Pa")


def main():
    work = sys.argv[1]
    only = sys.argv[2:]
    t0 = time.perf_counter()
    for name, f in (("heap", check_heap), ("choke", check_choke),
                    ("stream", check_stream), ("landing", check_landing),
                    ("silo", check_silo)):
        if not only or name in only:
            f(work)
    ok = all(results)
    print(f"\nSilo inlet checks: {'ALL PASS' if ok else 'FAILED'} "
          f"({time.perf_counter() - t0:.0f} s)")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

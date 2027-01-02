# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""Done-when checks of WP CAL.5a (decision 0220): virtual direct shear box and wall shear.

    python3 tests/virtualshear/virtual_shear_checks.py WORKDIR

1. The setup tool writes both templates: platen 52 % up a cell row, damping off when
   shearing starts, platen a guided free body with the normal force.
2. A coarse shear box (2 mm cells, 60 x 20 mm, Mohr-Coulomb phi 30, psi 0, c 0) at three
   normal loads (25, 50, 100 kPa) gives a friction (slope of the tau-sigma line, as a lab
   reports it) within 5 % of the point driver's plane-strain prediction; the apparent
   cohesion of that line stays small and every load lies within 8 % of the prediction.
3. The wall shear test returns the input wall friction (15 deg) within 2 %.
4. No mass is gained or lost in any run.
The four runs go side by side (about 3 minutes on one core each).
"""
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "tools"))
import point_prediction  # noqa: E402
import virtual_shear  # noqa: E402

PHI, PSI, C, E, NU = 30.0, 0.0, 0.0, 5e7, 0.3
LOADS = (25000, 50000, 100000)
WALL_FRICTION = 15.0

CASE = """case: {name}
template: {template}
geometry:
  width: 0.06
  height: 0.02
  normalStress: {sn}
  shearSpeed: 0.01
  shearStart: 0.02
{walls}material:
  model: mohrCoulomb
  rho: 1600
  E: {E}
  nu: {nu}
  phi: {phi}
  c: {c}
  psi: {psi}
  rules: none
run:
  endTime: 0.18
  writeInterval: 0.02
  gravity: 0
  gravityRamp: 0
  damping: 200
"""

fails = []


def check(ok, text):
    print(("PASS  " if ok else "FAIL  ") + text)
    if not ok:
        fails.append(text)


def write(work, name, template, sn, walls=""):
    y = os.path.join(work, name + ".yaml")
    with open(y, "w") as f:
        f.write(CASE.format(name=name, template=template, sn=sn, walls=walls, E=E, nu=NU,
                            phi=PHI, c=C, psi=PSI))
    case = os.path.join(work, name)
    r = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "celSetup"), y, case],
                       capture_output=True, text=True)
    if r.returncode:
        print(r.stdout[-2000:], r.stderr[-2000:])
        raise SystemExit("FAIL  celSetup " + name)
    return case


def foam_entry(path, key):
    m = re.search(r"^\s*%s\s+([^;]+);" % key, open(path).read(), re.M)
    return m.group(1).strip() if m else None


def template_checks(case):
    lt = json.load(open(os.path.join(case, "system", "celSetup.json")))["labTest"]
    name = os.path.basename(case)
    end = foam_entry(os.path.join(case, "system", "controlDict"), "dampingEnd")
    check(end is not None and abs(float(end) - lt["shearStart"]) < 1e-12,
          "%s: damping stops when shearing starts (dampingEnd %s)" % (name, end))
    bodies = open(os.path.join(case, "constant", "rigidBodies")).read()
    check("platen" in bodies and "(1 0 1)" in bodies,
          "%s: platen is a free body guided sideways with the frame" % name)
    check(abs(lt["normalForce"] - lt["normalStress"] * lt["width"] * lt["depth"]) < 1e-9,
          "%s: platen force = normal stress x area (%.3g N)" % (name, lt["normalForce"]))
    # the sample top (platen face) sits 52 % up a cell row: a wall face on a mesh line
    # pumps stress (tutorials/LESSONS.md)
    txt = open(os.path.join(case, "constant", "polyMesh", "points")).read()
    ys = sorted({round(float(m.group(1)), 12) for m in
                 re.finditer(r"\(\S+ (\S+) \S+\)", txt[txt.index("}"):])})
    top = lt["height"]
    lo = max(y for y in ys if y < top)
    hi = min(y for y in ys if y > top)
    f = (top - lo) / (hi - lo)
    check(abs(f - 0.52) < 0.01, "%s: sample top %.0f %% up its cell row" % (name, 100 * f))
    return lt


def mass_ok(case):
    log = open(os.path.join(case, "log.celFoam")).read()
    m = [float(x) for x in re.findall(r"^Total mass\s*=\s*(\S+)", log, re.M)]
    d = [float(x) for x in re.findall(r"^Discharged mass\s*=\s*(\S+)", log, re.M)]
    f = [float(x) for x in re.findall(r"^Fed mass\s*=\s*(\S+)", log, re.M)]
    return (len(m) > 1 and abs(m[-1] - m[0]) <= 1e-9 * m[0]
            and max(map(abs, d + f + [0.0])) == 0.0), m


def main(work):
    cases = {}
    for sn in LOADS:
        cases["sb%d" % (sn // 1000)] = write(work, "sb%d" % (sn // 1000), "shearBox", sn)
    cases["ws15"] = write(work, "ws15", "wallShear", 50000,
                          "walls:\n  friction: %g\n" % WALL_FRICTION)
    for c in cases.values():
        template_checks(c)

    procs = {k: subprocess.Popen("celFoam > log.celFoam 2>&1", shell=True, cwd=c)
             for k, c in cases.items()}
    for k, p in procs.items():
        p.wait()
        check(p.returncode == 0, "%s: celFoam ran to the end" % k)
    if fails:
        return

    res = {}
    for k, c in cases.items():
        lt, data = virtual_shear.read(c)
        res[k] = virtual_shear.summarise(lt, data)
        ok, m = mass_ok(c)
        check(ok, "%s: mass kept (%.9g -> %.9g kg), none discharged or fed"
              % (k, m[0], m[-1]))

    # 2. shear box against the point driver
    print("normal stress  tau/sigma  point driver  Davis   off")
    sig, tau, pred = [], [], []
    for sn in LOADS:
        k = "sb%d" % (sn // 1000)
        r = res[k]
        pp = point_prediction.point(PHI, PSI, C, sn, E, NU)
        p = pp["point"]
        d = point_prediction.davis(PHI, PSI, C, sn)
        s = r["normalStress"]
        sig.append(s)
        tau.append(r["residual"] * s)
        pred.append(p)
        off = r["residual"] / p - 1
        print("  %6.1f kPa    %.4f     %.4f     %.4f  %+.2f %%"
              % (s / 1e3, r["residual"], p, d, 100 * off))
        check(abs(off) < 0.08, "%s: tau/sigma %.4f within 8 %% of the point driver %.4f"
              % (k, r["residual"], p))
    n = len(sig)
    ms, mt = sum(sig) / n, sum(tau) / n
    slope = sum((a - ms) * (b - mt) for a, b in zip(sig, tau)) / \
        sum((a - ms) ** 2 for a in sig)
    coh = mt - slope * ms
    p = sum(pred) / n
    print("tau-sigma line: friction %.4f (%.2f deg), apparent cohesion %.0f Pa"
          % (slope, math.degrees(math.atan(slope)), coh))
    check(abs(slope / p - 1) < 0.05,
          "shear box friction %.4f within 5 %% of the point driver's %.4f (%+.2f %%)"
          % (slope, p, 100 * (slope / p - 1)))
    check(abs(coh) < 0.03 * ms, "apparent cohesion %.0f Pa below 3 %% of the mean normal "
          "stress (input c = 0)" % coh)

    # 3. wall shear
    r = res["ws15"]
    want = math.tan(math.radians(WALL_FRICTION))
    off = r["residual"] / want - 1
    check(abs(off) < 0.02, "wall shear tau/sigma %.4f returns tan(15 deg) = %.4f within 2 %% "
          "(%+.2f %%)" % (r["residual"], want, 100 * off))

    print("RESULT shear box friction %+.2f %%, wall shear %+.2f %%"
          % (100 * (slope / p - 1), 100 * off))


if __name__ == "__main__":
    main(os.path.abspath(sys.argv[1]))
    print("ALL PASS" if not fails else "%d FAILED" % len(fails))
    sys.exit(1 if fails else 0)

#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
"""The same case on a mesh turned by 30 degrees must give the same result.

Mesh, gravity, walls and moving bodies are turned together about z, so
nothing physical changes: every cell has the same neighbours, sizes and
slopes. A difference means that some rule of the solver looks at the x, y, z
axes instead of at the material (decision 0190).

  [1] sand running out of a tank: walls, free surface, outlet, slow flow
  [2] the same between STL walls and on an STL floor
  [3] a gas-filled column that collapses: pore pressure, open sides
  [4] a punch driven into metal: moving body, contact, heat of plastic work

First order: the slope limiter works on single components of velocity and
stress, whose values depend on the frame by construction. With second order
the first run differs by about 1 %.

Rounding is the only difference allowed. Yield, contact and closing gaps
amplify it by many orders of magnitude within a few hundred steps, so the
runs are short. What rounding alone does is measured with a third run, not
turned, with gravity and speeds larger by one part in 1e12, and printed
beside the result.

Usage: turned_mesh_checks.py WORKDIR
"""
import math
import os
import re
import shutil
import subprocess
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
from density_check import field                                  # noqa: E402

ANGLE = 30.0
LIMIT = 1e-4


def rotation(deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


def set_entry(path, key, value):
    """Replaces 'key value;' (the first match), or adds it at the end."""
    with open(path) as f:
        text = f.read()
    new, n = re.subn(r"(?m)^(\s*)%s\s+[^;]*;" % key,
                     lambda m: "%s%s %s;" % (m[1], key, value), text, count=1)
    with open(path, "w") as f:
        f.write(new if n else text + "\n%s %s;\n" % (key, value))


def numbers(text):
    return np.array([float(x) for x in text.split()])


def turn_entry(path, key, R, factor=1.0):
    """Turns the vector of the line 'key ... (x y z);'."""
    with open(path) as f:
        text = f.read()
    text = re.sub(
        r"(?m)^(\s*%s\b[^(;]*)\(([^()]*)\)" % key,
        lambda m: m[1] + "(%.17g %.17g %.17g)" % tuple(
            factor * (R @ numbers(m[2]))), text)
    with open(path, "w") as f:
        f.write(text)


def write_obj(case, R=np.eye(3), shift=np.zeros(3)):
    """Every STL file of the case as an OBJ file, moved and then turned.

    OpenFOAM reads STL coordinates in single precision: 1e-9 m on these
    cases, enough to change when a wall touches. OBJ keeps every digit."""
    folder = os.path.join(case, "constant", "triSurface")
    for name in os.listdir(folder) if os.path.isdir(folder) else []:
        if not name.endswith(".stl"):
            continue
        with open(os.path.join(folder, name)) as f:
            points = [[float(x) for x in line.split()[1:]]
                      for line in f if line.split()[:1] == ["vertex"]]
        unique = sorted(set(map(tuple, points)))
        number = {p: k for k, p in enumerate(unique, 1)}
        with open(os.path.join(folder, name[:-3] + "obj"), "w") as f:
            f.write("g body\n")
            for p in unique:
                f.write("v %.17g %.17g %.17g\n" % tuple(R @ (p + shift)))
            for k in range(0, len(points), 3):
                f.write("f %d %d %d\n" % tuple(
                    number[tuple(q)] for q in points[k:k + 3]))


def run(case, *cmd):
    with open(os.path.join(case, "log." + os.path.basename(cmd[0])),
              "w") as log:
        subprocess.run(cmd, cwd=case, stdout=log, stderr=log, check=True)


def silo(source, case):
    """A tutorial with 0.orig, blockMesh and setFields."""
    for d in ("constant", "system"):
        shutil.copytree(os.path.join(source, d), os.path.join(case, d))
    shutil.copytree(os.path.join(source, "0.orig"), os.path.join(case, "0"))
    # the outlet opens at once, and gravity acts from the start
    set_entry(os.path.join(case, "constant", "materialProperties"),
              "openTime", "0")
    set_entry(os.path.join(case, "system", "controlDict"), "gravityRamp", "0")
    run(case, "blockMesh")
    run(case, "setFields")


def column(source, case):
    """The dam break: gas in the pores, initial stress and pressure."""
    for d in ("constant", "system"):
        shutil.copytree(os.path.join(source, d), os.path.join(case, d))
    shutil.copy(os.path.join(source, "makeColumn.py"), case)
    run(case, "blockMesh")
    run(case, "topoSet")
    run(case, "createPatch", "-overwrite")
    run(case, "python3", "makeColumn.py", "10")


def punch(source, case):
    """The heated punch: a case of the setup tool, one moving body."""
    os.rmdir(case)
    run(os.path.dirname(case), sys.executable,
        os.path.join(ROOT, "tools", "celSetup"),
        os.path.join(source, "celSetup.yaml"), case)


#        tutorial, how to prepare it, end [s], writes, what must happen
CASES = [
    ("solid/siloDischarge", silo, 0.005, 5, ("U", 0.05)),
    ("solid/stlSilo", silo, 0.005, 5, ("U", 0.05)),
    ("solidFluid/fluidisedDamBreak", column, 0.004, 8, ("U", 0.05)),
    ("solidFluidThermal/heatedMetalPunch", punch, 0.00008, 4, ("T", 1.0)),
]


# The punch starts 0.1 mm above the block: its face then lies on no mesh line,
# where rounding would decide which cells it cuts
SHIFT = {"solidFluidThermal/heatedMetalPunch": np.array([0, 1e-4, 0])}


def prepare(work, tutorial, how, end, writes):
    """The case as it is, turned, and with slightly more gravity."""
    base = os.path.join(work, os.path.basename(tutorial))
    for tail in ("", "_turned", "_rounding"):
        shutil.rmtree(base + tail, ignore_errors=True)
    os.makedirs(base)
    how(os.path.join(ROOT, "tutorials", tutorial), base)
    control = os.path.join(base, "system", "controlDict")
    for key, value in (("endTime", "%g" % end), ("secondOrder", "no"),
                       ("writeInterval", "%g" % (end / writes)),
                       ("writePrecision", "17"), ("timePrecision", "8")):
        set_entry(control, key, value)
    bodies = os.path.join("constant", "rigidBodies")
    moving = os.path.exists(os.path.join(base, bodies))
    if moving:
        with open(os.path.join(base, bodies)) as f:
            text = f.read()
        with open(os.path.join(base, bodies), "w") as f:
            f.write(text.replace(".stl", ".obj"))
    write_obj(base, shift=SHIFT.get(tutorial, np.zeros(3)))
    shutil.copytree(base, base + "_turned")
    shutil.copytree(base, base + "_rounding")

    turn_entry(os.path.join(base + "_rounding", "constant", "g"), "value",
               np.eye(3), 1 + 1e-12)
    if moving:
        turn_entry(os.path.join(base + "_rounding", bodies), "velocity",
                   np.eye(3), 1 + 1e-12)
    R, case = rotation(ANGLE), base + "_turned"
    run(case, "transformPoints", "-rotate-z", "%g" % ANGLE)
    turn_entry(os.path.join(case, "constant", "g"), "value", R)
    write_obj(case, R, SHIFT.get(tutorial, np.zeros(3)))
    if moving:
        turn_entry(os.path.join(case, bodies), "velocity", R)
    return base


def full(v):
    s = np.zeros((len(v), 3, 3))
    s[:, 0, 0], s[:, 0, 1], s[:, 0, 2] = v[:, 0], v[:, 1], v[:, 2]
    s[:, 1, 1], s[:, 1, 2], s[:, 2, 2] = v[:, 3], v[:, 4], v[:, 5]
    s[:, 1, 0], s[:, 2, 0], s[:, 2, 1] = v[:, 1], v[:, 2], v[:, 4]
    return s


def spread(a, n):
    """A field of one value for all cells is written once."""
    return a if len(a) == n else np.repeat(a, n, axis=0)


def difference(case, other, turned, end, writes):
    """Largest difference of every field over all writes, each as a share of
    the largest value (temperature: largest rise) of that write."""
    R = rotation(ANGLE) if turned else np.eye(3)
    worst, reached = {}, {}
    for k in range(1, writes + 1):
        t = "%.8g" % (k * end / writes)

        def load(name):
            both = [field(os.path.join(c, t, name)) for c in (case, other)]
            return [spread(x, count) for x in both]

        count = 1
        count = max(len(x) for x in load("alpha"))
        a = load("alpha")
        has = a[0][:, 0] > 1e-6
        U = load("U")
        s = [full(x) for x in load("sigma")]
        data = {
            "alpha": a,
            "U": [U[0], U[1] @ R],
            "sigma": [s[0], np.einsum("ji,njk,kl->nil", R, s[1], R)],
        }
        if os.path.exists(os.path.join(case, t, "p")):
            data["p"] = load("p")
        if os.path.exists(os.path.join(case, t, "T")):
            T = load("T")
            data["T"] = [x - T[0].min() for x in T]
        for name, (x, y) in data.items():
            top = np.abs(x[has]).max()
            reached[name] = max(reached.get(name, 0), top)
            worst[name] = max(worst.get(name, 0),
                              np.abs(x - y)[has].max() / max(top, 1e-300))
    return worst, reached


NAMES = {"alpha": "fill", "U": "velocity", "sigma": "stress",
         "p": "gas pressure", "T": "temperature"}


def main():
    work, ok = os.path.abspath(sys.argv[1]), True
    for number, (tutorial, how, end, writes, moves) in enumerate(CASES, 1):
        base = prepare(work, tutorial, how, end, writes)
        jobs = [subprocess.Popen(
            ["celFoam"], cwd=base + tail,
            stdout=open(os.path.join(base + tail, "log.celFoam"), "w"),
            stderr=subprocess.STDOUT) for tail in ("", "_turned", "_rounding")]
        if any([j.wait() for j in jobs]):
            print("FAIL: celFoam stopped, see %s*/log.celFoam" % base)
            return 1
        d, top = difference(base, base + "_turned", True, end, writes)
        r, _ = difference(base, base + "_rounding", False, end, writes)
        good = max(d.values()) < LIMIT and top[moves[0]] > moves[1]
        ok = ok and good
        print("[%d] %s turned by %g deg, %g s: %s reaches %.3g" % (
            number, tutorial, ANGLE, end, NAMES[moves[0]], top[moves[0]]))
        for key in d:
            print("    %-12s differs by %.1e (limit %.0e; rounding alone "
                  "%.1e)" % (NAMES[key], d[key], LIMIT, r[key]))
        print("    " + ("PASS" if good else "FAIL"))
    print("ALL PASS" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

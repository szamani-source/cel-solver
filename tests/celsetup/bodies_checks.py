# Author: Sia Zamani, first version 2026-12-03, celFoam 2.3.0 of 2026-12-26
"""WP GT.4 done-when checks: the rigid and deformable body settings
(decision 0148).

- The footing example writes constant/rigidBodies as before (prescribed
  motion, no new entries).
- footingAdhesion, footingMotion free (mass, inertia, omega) and deformable
  (density, E, nu, cells, hourglass, hourglassType, damping, drive, plane
  strain) are written as constant/rigidBodies spells them; the conical
  hopper's wall adhesion goes to its shell.
- celFoam reads the free and the deformable footing and runs 20 steps to End.
- Wrong inputs are refused with a readable message.

    python3 tests/celsetup/bodies_checks.py WORKDIR
"""
import copy
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, HERE)
from celsetup import case, miniyaml  # noqa: E402
import foamdict  # noqa: E402
from runcheck import run_steps, steps  # noqa: E402

EX = os.path.join(ROOT, "tools", "celsetup", "examples")
fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def write(cfg, name):
    c = os.path.join(WORK, name)
    case.write_case(case.resolve(cfg), c)
    return c, foamdict.read(f"{c}/constant/rigidBodies")["bodies"]


def runs(c, what):
    ok, msg = case.run_mesh_and_fill(c)
    rc, log = run_steps(c, 20)
    check(ok and rc == 0 and steps(log) >= 20 and re.search(r"^End", log, re.M) is not None,
          f"celFoam runs the {what}: {steps(log)} steps to End")
    return log


def raises(cfg, words, what):
    try:
        case.write_case(case.resolve(cfg), os.path.join(WORK, "bad"))
    except ValueError as e:
        check(all(w in str(e) for w in words), f"refused: {what} ({e})")
        return
    check(False, f"refused: {what} (accepted)")


def main():
    base = miniyaml.load(os.path.join(EX, "footing.yaml"))

    # 1. default: as before
    _, b = write(base, "prescribed")
    check(b["footing"] == {"surface": "footing.stl", "friction": "0.0",
                           "velocity": "constant (0 -0.025 0)"},
          f"prescribed footing as before {b['footing']}")

    # 2. adhesion and a free footing
    cfg = copy.deepcopy(base)
    cfg["geometry"].update(footingAdhesion=5000, footingMotion="free", footingMass=2.0,
                           footingInertia="(1e-3 0 0 1e-3 0 1e-3)", footingOmega="0 0 0.1")
    c, b = write(cfg, "free")
    f = b["footing"]
    check(f.get("adhesion") == "5000.0" and f.get("mass") == "2.0"
          and f.get("velocity") == "(0 -0.025 0)"
          and f.get("inertia") == "(0.001 0.0 0.0 0.001 0.0 0.001)"
          and f.get("omega") == "(0.0 0.0 0.1)", f"free footing with adhesion {f}")
    runs(c, "free footing")

    # 3. deformable footing driven at its top
    cfg = copy.deepcopy(base)
    cfg["geometry"].update(footingMotion="deformable", footingDensity=2500, footingE=3e9,
                           footingNu=0.25, footingCells="10 5", footingHourglass=0.3,
                           footingHourglassType="viscous", footingDamping=0.1)
    c, b = write(cfg, "deformable")
    f = b["footing"]
    d = f.get("deformable", {})
    check("surface" not in f and d.get("cells") == "(10 5 1)" and d.get("density") == "2500.0"
          and d.get("planeStrain") == "yes" and d.get("hourglass") == "0.3"
          and d.get("hourglassType") == "viscous" and d.get("damping") == "0.1"
          and d.get("material") == {"type": "linearElastic", "E": "3000000000.0",
                                    "nu": "0.25"}
          and "min" in d and "max" in d and "drive" in d
          and f.get("velocity") == "constant (0 -0.025 0)", f"deformable footing {f}")
    log = runs(c, "deformable footing")
    check("body footing: 260 triangles" in log,
          "celFoam builds the deformable footing from 10 x 5 elements (260 surface triangles)")
    cfg["geometry"]["footingDrive"] = "none"
    _, b = write(cfg, "deformableFree")
    check("drive" not in b["footing"]["deformable"], "footingDrive none: no drive box")

    # 4. conical hopper wall adhesion
    hop = miniyaml.load(os.path.join(EX, "coutoHopper.yaml")) \
        if os.path.isfile(os.path.join(EX, "coutoHopper.yaml")) else None
    if hop is None:
        hop = miniyaml.load(os.path.join(ROOT, "tutorials", "solid", "coutoHopper",
                                         "celSetup.yaml"))
    hop = copy.deepcopy(hop)
    hop.setdefault("walls", {})["adhesion"] = 1000
    _, b = write(hop, "hopper")
    check(b["shell"].get("adhesion") == "1000.0", f"hopper wall adhesion {b['shell']}")

    # 5. refusals
    bad = copy.deepcopy(base)
    bad["geometry"]["footingMotion"] = "free"
    raises(bad, ["free", "footingMass"], "a free footing without a mass")
    bad = copy.deepcopy(base)
    bad["geometry"]["footingMass"] = 2
    raises(bad, ["footingMass", "free"], "a mass on a prescribed footing")
    bad = copy.deepcopy(base)
    bad["geometry"].update(footingMotion="deformable", footingCells="10")
    raises(bad, ["footingCells", "two"], "one number for footingCells")
    bad = copy.deepcopy(base)
    bad["geometry"].update(footingMotion="free", footingMass=1, footingInertia="1 2")
    raises(bad, ["footingInertia", "6"], "an inertia of two numbers")

    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    WORK = os.path.abspath(sys.argv[1])
    os.makedirs(WORK, exist_ok=True)
    sys.exit(main())

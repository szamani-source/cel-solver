# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
"""WP UI.1 done-when checks: the gas section of celSetup (decision 0147).

- A version 1 input (no gas section) writes no gasProperties and no 0/p.
- The airTank example writes constant/gasProperties with the manual's
  keywords (rhoP and d from the material) and 0/p with the top and the
  outlet open (fixedValue 0), the rest sealed; celFoam reads both, solves
  the pore pressure and runs 50 steps keeping the mass.
- Inflow with a ramp, explicit open patches with a gauge pressure, gasFlow
  and the advanced entries are written as the manual spells them; each
  template (conicalHopper, flatBottom, userMesh) takes the section.
- Wrong inputs are refused with a readable message.

    python3 tests/celsetup/gas_checks.py WORKDIR
"""
import copy
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
from celsetup import case, miniyaml, schema  # noqa: E402

EX = os.path.join(ROOT, "tools", "celsetup", "examples")
fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def entries(path):
    """{keyword: value} of the top level of an OpenFOAM dictionary file."""
    txt = re.sub(r"//.*", "", open(path).read())
    txt = txt.split("\\*---", 1)[-1] if "\\*---" in txt else txt
    txt = re.sub(r"FoamFile\s*\{[^}]*\}", "", txt)
    return dict(re.findall(r"^(\w+)\s+([^;{]+);", txt, flags=re.M))


def raises(cfg, words, what):
    try:
        case.write_case(case.resolve(cfg), os.path.join(WORK, "bad"))
    except ValueError as e:
        check(all(w in str(e) for w in words), f"refused: {what} ({e})")
        return
    check(False, f"refused: {what} (accepted)")


def main():
    # 1. version 1 input: no gas files
    tank = miniyaml.load(os.path.join(EX, "planeTank.yaml"))
    c = os.path.join(WORK, "v1")
    case.write_case(case.resolve(tank), c)
    check(not os.path.exists(f"{c}/constant/gasProperties") and not os.path.exists(f"{c}/0.orig/p"),
          "version 1 input: no gasProperties, no 0/p")

    # 2. the airTank example
    air = miniyaml.load(os.path.join(EX, "airTank.yaml"))
    c = os.path.join(WORK, "airTank")
    case.write_case(case.resolve(air), c)
    g = entries(f"{c}/constant/gasProperties")
    want = {"model": "poreGas", "rhoP": "2650.0", "d": "0.0005", "T": "293.15",
            "p0": "101325.0", "drag": "ergunWenYu", "coupled": "yes"}
    check(all(g.get(k) == v for k, v in want.items()) and set(g) == set(want),
          f"airTank gasProperties {g}")
    p = open(f"{c}/0.orig/p").read()
    check(re.search(r"top\s*\{\s*type fixedValue; value uniform 0", p) is not None
          and re.search(r"outlet\s*\{\s*type fixedValue; value uniform 0", p) is not None
          and '".*" { type zeroGradient; }' in p, "airTank 0/p: top and outlet open, rest sealed")
    ok, msg = case.run_mesh_and_fill(c)
    check(ok and os.path.exists(f"{c}/0/p"), f"airTank meshed and filled, 0/p in place ({msg})")
    out = subprocess.run([sys.executable, os.path.join(ROOT, "tools", "celCheck"), c, "--json",
                          c + ".json"], capture_output=True, text=True)
    import json
    dt = json.load(open(c + ".json"))["dt"]
    for k in ("endTime", "writeInterval"):
        subprocess.run(["foamDictionary", "-entry", k, "-set", repr(50.5 * dt),
                        "system/controlDict"], cwd=c, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
    rc = subprocess.run(["./Allrun"], cwd=c, env=dict(os.environ, PWD=c)).returncode
    log = open(os.path.join(c, "log.celFoam")).read()
    mass = [float(x) for x in re.findall(r"Total mass\s+=\s+(\S+)", log)]
    steps = len(re.findall(r"^Time = ", log, flags=re.M))
    check(rc == 0 and "Pore gas: reading p from 0" in log and "Pore gas (WP F.1, F.2)" in log
          and "ergunWenYu" in log, "celFoam reads gasProperties and 0/p")
    check(rc == 0 and "End" in log and steps >= 45 and len(mass) >= 2
          and abs(mass[-1] / mass[0] - 1) < 1e-9 and "Pore gas:" in re.split(r"^Time = ", log, flags=re.M)[-1],
          f"airTank: celFoam runs {steps} steps with the gas, mass kept (rc {rc}, "
          f"masses {mass[:1] + mass[-1:]})")
    if out.returncode != 0 and not mass:
        print(out.stdout, out.stderr)

    # 3. inflow ramp, explicit open patches, gasFlow, advanced entries
    bed = copy.deepcopy(air)
    bed["gas"].update(model="gasFlow", inflow="outlet=0.05", inflowRamp=0.28,
                      openPatches="top=1.5", pTolerance=1e-9, nAnderson=0, liftCheck="no",
                      poreInertia="no", drag="beetstra")
    c = os.path.join(WORK, "bed")
    case.write_case(case.resolve(bed), c)
    g = open(f"{c}/constant/gasProperties").read()
    e = entries(f"{c}/constant/gasProperties")
    check(re.search(r"inflow\s*\{\s*outlet\s+table \(\(0 0\) \(0\.28 0\.05\)\);\s*\}", g) is not None,
          "inflow ramp written as a table")
    check(e.get("model") == "gasFlow" and e.get("pTolerance") == "1e-09" and e.get("nAnderson") == "0"
          and e.get("liftCheck") == "no" and e.get("poreInertia") == "no" and e.get("drag") == "beetstra"
          and "nOuter" not in e and "eMin" not in e,
          "advanced entries written only when changed, as the manual spells them")
    p = open(f"{c}/0.orig/p").read()
    check("top { type fixedValue; value uniform 1.5; }" in p
          and "outlet { type fixedGradient; gradient uniform 0; }" in p,
          "0/p: open patch at its gauge pressure, inflow patch fixedGradient")

    # route B
    rb = copy.deepcopy(air)
    rb["gas"].update(diffusivity=0.11, frictionOnly="yes", surfaceCarry="no")
    c = os.path.join(WORK, "routeB")
    case.write_case(case.resolve(rb), c)
    e = entries(f"{c}/constant/gasProperties")
    check(e.get("diffusivity") == "0.11" and e.get("frictionOnly") == "yes"
          and e.get("surfaceCarry") == "no", "route B entries written")

    # every template takes the section
    hop = miniyaml.load(os.path.join(EX, "coutoHopper.yaml"))
    hop["gas"] = {"model": "poreGas"}
    c = os.path.join(WORK, "hopper")
    case.write_case(case.resolve(hop), c)
    e = entries(f"{c}/constant/gasProperties")
    p = open(f"{c}/0.orig/p").read()
    check(e.get("rhoP") == "1380.0" and e.get("d") == "0.004" and "top {" in p and "outlet {" in p,
          "conicalHopper: gas from the material (rhoS 1380, d 4 mm), top and outlet open")
    um = miniyaml.load(os.path.join(EX, "userTank.yaml"))
    um["gas"] = {"model": "poreGas", "rhoP": 2650}
    free = [k for k, v in (um.get("boundaries") or {}).items()
            if (v.get("type") if isinstance(v, dict) else v) == "free"]
    outs = [k for k, v in (um.get("boundaries") or {}).items()
            if (v.get("type") if isinstance(v, dict) else v) == "outlet"]
    c = os.path.join(WORK, "user")
    um["mesh"]["file"] = os.path.join(EX, str(um["mesh"]["file"]))
    case.write_case(case.resolve(um), c)
    p = open(f"{c}/0.orig/p").read()
    check(all(f"{k} {{ type fixedValue" in p for k in free + outs) and (free or outs),
          f"userMesh: free {free} and outlet {outs} patches open")

    # the template file and --describe list the section
    txt = schema.template_yaml("flatBottom", case.TEMPLATES["flatBottom"].SCHEMA)
    check("gas:" in txt and "drag:" in txt and "ergunWenYu" in txt, "template file lists gas:")

    # refused inputs
    bad = copy.deepcopy(air)
    bad["gas"]["drag"] = "stokes"
    raises(bad, ["drag", "ergunWenYu"], "unknown drag law")
    bad = copy.deepcopy(air)
    bad["gas"]["frictionOnly"] = "yes"
    raises(bad, ["frictionOnly", "diffusivity"], "frictionOnly without diffusivity")
    bad = copy.deepcopy(air)
    bad["material"].pop("d")
    bad["material"]["rules"] = "none"
    raises(bad, ["d"], "no grain diameter for the drag")
    bad = copy.deepcopy(air)
    bad["gas"].update(inflow="top=0.1", openPatches="top, outlet")
    raises(bad, ["top", "open", "inflow"], "a patch both open and an inflow")
    bad = copy.deepcopy(air)
    bad["gas"]["wrongKey"] = 1
    raises(bad, ["wrongKey"], "unknown gas entry")

    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    WORK = os.path.abspath(sys.argv[1])
    os.makedirs(WORK, exist_ok=True)
    sys.exit(main())

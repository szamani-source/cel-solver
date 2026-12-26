# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
"""WP UI.3 done-when checks: a case type for every tutorial (decision 0147).

The box template:

For the examples packedBed (tutorial ergunPackedBed), damBreak
(fluidisedDamBreak), movingBed (movingBedHeatedWall) and footing
(stripFooting):
- the case is written and meshed, checkMesh reports Mesh OK, the fill
  places the geometry's mass within 0.5 %;
- the dictionaries carry what the tutorial's do (inflow, route B, walls,
  inlet and outlet, wall heat);
- celFoam runs 50 steps (mass kept where nothing goes in or out, energy
  balance at round-off with temperature).
The hotWheatSilo example (tutorials */cylindricalSilo) in its three modes:
solid only, with gas, with gas and temperature, 50 steps each. The other
tutorials are conicalHopper and flatBottom cases (test_celsetup_templates).
Plus: the material models linearElastic and vonMises, the default sides,
refused inputs.

    python3 tests/celsetup/casetype_checks.py WORKDIR
"""
import copy
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, HERE)
from celsetup import case, miniyaml  # noqa: E402
from runcheck import run_steps, steps, values  # noqa: E402

EX = os.path.join(ROOT, "tools", "celsetup", "examples")
fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def flat(path):
    return re.sub(r"\s+", " ", re.sub(r"//.*", "", open(path).read()))


def raises(cfg, words, what):
    try:
        case.write_case(case.resolve(cfg), os.path.join(WORK, "bad"))
    except ValueError as e:
        check(all(w in str(e) for w in words), f"refused: {what} ({e})")
        return
    check(False, f"refused: {what} (accepted)")


def build(name, raw=None):
    raw = raw or miniyaml.load(os.path.join(EX, name + ".yaml"))
    c = os.path.join(WORK, name)
    b = case.write_case(case.resolve(raw), c)
    ok, msg = case.run_mesh_and_fill(c)
    res = case.fill(c)
    subprocess.run(["checkMesh"], cwd=c, stdout=open(f"{c}/log.checkMesh", "w"),
                   stderr=subprocess.STDOUT)
    check(ok and "Mesh OK." in open(f"{c}/log.checkMesh").read()
          and abs(res["mass"] / res["target"] - 1) < 5e-3,
          f"{name}: {b['summary']}; Mesh OK; {msg}")
    return c


def main():
    c = build("packedBed")
    g = flat(f"{c}/constant/gasProperties")
    check("inflow { bottom 0.1; }" in g and "coupled no;" in g and "d 0.0005;" in g,
          "packedBed: inflow { bottom 0.1; }, coupled no, as ergunPackedBed")
    m = flat(f"{c}/constant/materialProperties")
    check("type linearElastic;" in m and "phi" not in m, "packedBed: linearElastic, no phi")
    rc, log = run_steps(c)
    mass = values(log, "Total mass")
    check(rc == 0 and "End" in log and steps(log) >= 45 and "Pore gas inflow on bottom" in log
          and abs(mass[-1] / mass[0] - 1) < 1e-9, f"packedBed: {steps(log)} steps with air "
          "blown in, mass kept")

    c = build("damBreak")
    g = flat(f"{c}/constant/gasProperties")
    m = flat(f"{c}/constant/materialProperties")
    check("diffusivity 0.015;" in g and "frictionOnly yes;" in g
          and "inflow { bottomLeft 0.006478660196634505; }" in g,
          "damBreak: route B and air in under the reservoir, as fluidisedDamBreak")
    check("bottomLeft { friction 19.0; }" in m and "bottomRight { friction 19.0; }" in m
          and "left { friction 0.0; }" in m and "overfillStress yes;" in m
          and "slowFlowJump yes;" in m, "damBreak: floor 19 deg, sides frictionless, "
          "expert switches passed on")
    rc, log = run_steps(c)
    mass = values(log, "Total mass")
    check(rc == 0 and "End" in log and steps(log) >= 45 and abs(mass[-1] / mass[0] - 1) < 1e-9,
          f"damBreak: {steps(log)} steps, mass kept")

    c = build("movingBed")
    m = flat(f"{c}/constant/materialProperties")
    t = flat(f"{c}/constant/thermalProperties")
    check("inlets { left { speed 1.0;" in m and "outlets { right { friction 0.0; openTime 0.0; } }" in m
          and "walls { bottom { q 5000.0; } }" in t, "movingBed: inlet, outlet, wall heat flux, "
          "as movingBedHeatedWall")
    rc, log = run_steps(c)
    bal, en = values(log, "Energy balance"), values(log, "Thermal energy at start")
    fed = values(log, "Fed mass")
    check(rc == 0 and "End" in log and steps(log) >= 45 and fed and fed[-1] > 0
          and abs(bal[-1]) < 1e-9 * en[0], f"movingBed: {steps(log)} steps, fed "
          f"{fed[-1:]} kg/m, energy balance {bal[-1:]} J of {en[:1]} J")

    c = build("footing")
    rb = flat(f"{c}/constant/rigidBodies")
    m = flat(f"{c}/constant/materialProperties")
    check("footing { surface footing.stl; friction 0.0; velocity constant (0 -0.025 0); }" in rb
          and os.path.exists(f"{c}/constant/triSurface/footing.stl") and "sigmaT" not in m,
          "footing: STL body moving down at 0.025 m/s, Tresca clay (no sigmaT)")
    rc, log = run_steps(c)
    mass = values(log, "Total mass")
    check(rc == 0 and "End" in log and steps(log) >= 45 and "footing" in log
          and abs(mass[-1] / mass[0] - 1) < 1e-9, f"footing: {steps(log)} steps, mass kept")

    # the cylindrical silo in three modes
    full = miniyaml.load(os.path.join(EX, "hotWheatSilo.yaml"))
    for mode in ("solid", "solidFluid", "solidFluidThermal"):
        raw = copy.deepcopy(full)
        if mode != "solidFluidThermal":
            raw.pop("thermal")
        if mode == "solid":
            raw.pop("gas")
        c = build("silo_" + mode, raw)
        rc, log = run_steps(c)
        mass = values(log, "Total mass")
        gas = "Pore gas:" in log
        th = values(log, "Energy balance")
        en = values(log, "Thermal energy at start")
        check(rc == 0 and "End" in log and steps(log) >= 45 and abs(mass[-1] / mass[0] - 1) < 1e-9
              and gas == (mode != "solid") and bool(th) == (mode == "solidFluidThermal")
              and (not th or abs(th[-1]) < 1e-9 * en[0]),
              f"cylindrical silo, {mode}: {steps(log)} steps, gas {gas}, energy balance "
              f"{th[-1:]} J")

    # vonMises, default sides
    vm = {"case": "vm", "template": "box", "geometry": {"width": 0.2, "height": 0.1, "fillYMax": 0.05},
          "material": {"model": "vonMises", "rho": 7800, "E": 2e11, "nu": 0.3, "sigmaY": 2.5e8,
                       "rules": "none"}}
    c = build("vm", vm)
    m = flat(f"{c}/constant/materialProperties")
    check("type vonMises;" in m and "sigma_y 250000000.0;" in m and "H 0.0;" in m
          and "left { friction 0.0; }" in m and "top {" not in m.split("walls")[1],
          "vonMises written; default sides walls, the top free")
    rc, log = run_steps(c)
    check(rc == 0 and "End" in log and steps(log) >= 45, f"vonMises box: {steps(log)} steps")

    bad = copy.deepcopy(vm)
    bad["boundaries"] = {"floor": {"type": "wall", "friction": 10}}
    raises(bad, ["floor", "left", "bottom"], "unknown side")
    bad = copy.deepcopy(vm)
    bad["material"].pop("sigmaY")
    raises(bad, ["sigmaY"], "vonMises without a yield stress")
    bad = copy.deepcopy(vm)
    bad["material"]["model"] = "mohrCoulomb"
    raises(bad, ["phi"], "Mohr-Coulomb without phi")
    bad = copy.deepcopy(vm)
    bad["geometry"]["splitX"] = 0.3
    raises(bad, ["splitX"], "split outside the box")
    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    WORK = os.path.abspath(sys.argv[1])
    os.makedirs(WORK, exist_ok=True)
    sys.exit(main())

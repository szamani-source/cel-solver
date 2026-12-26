# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
"""WP UI.2 done-when checks: the temperature section of celSetup
(decision 0147).

- A version 1 input writes no thermalProperties and no 0/T.
- The hotTank example writes thermalProperties with the manual's keywords
  (zehnerSchlunder, rhoP from the material, the convective wall) and 0/T:
  the hot layer at 353.15 K in the bottom 0.1 m of sand, the rest at T0,
  empty cells at voidT. celFoam runs 50 steps with the temperature; the
  energy balance stays at round-off and the mass is kept.
- twoTemperature with the gas: 0/Tg with the gas inlet temperature, cGas,
  variableGas, plastic heating; fixedT on a patch; refused inputs.

    python3 tests/celsetup/thermal_checks.py WORKDIR
"""
import copy
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
from celsetup import case, foam, miniyaml, schema  # noqa: E402

EX = os.path.join(ROOT, "tools", "celsetup", "examples")
fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def entries(path):
    txt = re.sub(r"//.*", "", open(path).read())
    txt = re.sub(r"FoamFile\s*\{[^}]*\}", "", txt)
    return dict(re.findall(r"^(\w+)\s+([^;{]+);", txt, flags=re.M))


def field(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s*\d+\s*\(([^)]*)\)", txt)
    return [float(x) for x in m.group(1).split()]


def raises(cfg, words, what):
    try:
        case.write_case(case.resolve(cfg), os.path.join(WORK, "bad"))
    except ValueError as e:
        check(all(w in str(e) for w in words), f"refused: {what} ({e})")
        return
    check(False, f"refused: {what} (accepted)")


def main():
    tank = miniyaml.load(os.path.join(EX, "planeTank.yaml"))
    c = os.path.join(WORK, "v1")
    case.write_case(case.resolve(tank), c)
    check(not os.path.exists(f"{c}/constant/thermalProperties") and not os.path.exists(f"{c}/0.orig/T"),
          "version 1 input: no thermalProperties, no 0/T")

    hot = miniyaml.load(os.path.join(EX, "hotTank.yaml"))
    c = os.path.join(WORK, "hotTank")
    case.write_case(case.resolve(hot), c)
    e = entries(f"{c}/constant/thermalProperties")
    want = {"model": "equilibrium", "c": "800.0", "conductivity": "zehnerSchlunder",
            "kParticle": "3.0", "rhoP": "2650.0", "kGas": "0.02569", "limiter": "MC",
            "voidT": "293.15"}
    check(e == want, f"hotTank thermalProperties {e}")
    txt = open(f"{c}/constant/thermalProperties").read()
    check(re.search(r"walls\s*\{\s*wall\s+\{ h 10\.0; Tinf 293\.15; \}\s*\}", txt) is not None,
          "convective wall written in walls { }")
    ok, msg = case.run_mesh_and_fill(c)
    T, alpha = field(f"{c}/0/T"), field(f"{c}/0/alpha")
    mesh = foam.PolyMesh(c)
    cells, polys, _ = mesh.front_polygons()
    yc = {int(k): sum(q[:, 1]) / len(q) for k, q in zip(cells, polys)}
    hotc = [i for i in range(len(T)) if alpha[i] > 0 and yc[i] <= 0.1]
    cold = [i for i in range(len(T)) if alpha[i] > 0 and yc[i] > 0.1]
    void = [i for i in range(len(T)) if alpha[i] == 0]
    check(ok and hotc and cold and void and all(T[i] == 353.15 for i in hotc)
          and all(T[i] == 293.15 for i in cold + void),
          f"0/T: {len(hotc)} hot cells at 353.15 K below 0.1 m, {len(cold)} at T0, "
          f"{len(void)} empty at voidT")
    subprocess.run([sys.executable, os.path.join(ROOT, "tools", "celCheck"), c, "--json",
                    c + ".json"], capture_output=True, text=True)
    dt = json.load(open(c + ".json"))["dt"]
    for k in ("endTime", "writeInterval"):
        subprocess.run(["foamDictionary", "-entry", k, "-set", repr(50.5 * dt),
                        "system/controlDict"], cwd=c, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
    rc = subprocess.run(["./Allrun"], cwd=c, env=dict(os.environ, PWD=c)).returncode
    log = open(os.path.join(c, "log.celFoam")).read()
    mass = [float(x) for x in re.findall(r"Total mass\s+=\s+(\S+)", log)]
    energy = [float(x) for x in re.findall(r"Thermal energy(?: at start)?\s+=\s+(\S+)", log)]
    bal = [float(x) for x in re.findall(r"Energy balance\s+=\s+(\S+)", log)]
    heat = [float(x) for x in re.findall(r"Heat in\s+=\s+(\S+)", log)]
    steps = len(re.findall(r"^Time = ", log, flags=re.M))
    check(rc == 0 and "Temperature (WP T.1-T.3): model equilibrium" in log,
          "celFoam reads thermalProperties and 0/T")
    check(rc == 0 and "End" in log and steps >= 45 and len(mass) >= 2 and len(energy) >= 2
          and abs(mass[-1] / mass[0] - 1) < 1e-9 and abs(bal[-1]) < 1e-9 * energy[0],
          f"hotTank: {steps} steps, energy {energy[:1] + energy[-1:]} J, heat in "
          f"{heat[-1:]} J, balance {bal[-1:]} J")

    # twoTemperature with the gas, inflow of hot air, fixedT, variableGas, plastic heat
    two = copy.deepcopy(hot)
    two["gas"] = {"model": "poreGas", "inflow": "outlet=0.01"}
    two["thermal"].update(model="twoTemperature", gasFixedT="outlet=393.15", fixedT="bottom=330",
                          variableGas="yes", plasticHeating=0.9, conductivity="constant", k=0.25,
                          wallHeat="wall: q=500; top: h=5 Tinf=300")
    c = os.path.join(WORK, "two")
    case.write_case(case.resolve(two), c)
    e = entries(f"{c}/constant/thermalProperties")
    check(e.get("model") == "twoTemperature" and e.get("k") == "0.25" and e.get("cGas") == "1006.0"
          and e.get("variableGas") == "yes" and e.get("plasticHeating") == "0.9"
          and "kParticle" not in e, f"twoTemperature thermalProperties {e}")
    txt = open(f"{c}/constant/thermalProperties").read()
    check("wall      { q 500.0; }" in txt and "top       { h 5.0; Tinf 300.0; }" in txt,
          "heat flux and convective walls written")
    tg = open(f"{c}/0.orig/Tg").read()
    t = open(f"{c}/0.orig/T").read()
    check("outlet { type fixedValue; value uniform 393.15; }" in tg
          and "bottom { type fixedValue; value uniform 330.0; }" in t,
          "0/Tg: hot air in at the outlet; 0/T: bottom held at 330 K")

    # fed material: an inlet brings it at T0, or at the temperature fixedT gives
    fed = miniyaml.load(os.path.join(ROOT, "tutorials", "solid", "coutoHopperFed", "celSetup.yaml"))
    fed["gas"] = {"model": "poreGas"}
    fed["thermal"] = dict(model="twoTemperature", c=1620, conductivity="constant", k=0.16,
                          T0=343.15, voidT=293.15)
    for fixed, want in ((None, 343.15), ("inlet=360", 360.0)):
        if fixed:
            fed["thermal"]["fixedT"] = fixed
        c = os.path.join(WORK, "fed")
        case.write_case(case.resolve(fed), c)
        t, tg = (open(f"{c}/0.orig/{f}").read() for f in ("T", "Tg"))
        check(f"inlet {{ type fixedValue; value uniform {want!r}; }}" in t
              and "inlet { type fixedValue; value uniform 343.15; }" in tg,
              f"a silo fed through an inlet: the feed comes in at {want:g} K "
              f"({'given with fixedT' if fixed else 'T0, nothing given'})")
    bad = copy.deepcopy(fed)
    bad["thermal"]["wallHeat"] = "wall: h=10 Tinf=293.15"
    raises(bad, ["wallHeat", "wall", "STL"], "heat through a wall that is an STL shell, not a side of the mesh")

    # refused
    bad = copy.deepcopy(hot)
    bad["thermal"].pop("c")
    raises(bad, ["c", "specific heat"], "no specific heat")
    bad = copy.deepcopy(hot)
    bad["thermal"]["model"] = "twoTemperature"
    raises(bad, ["twoTemperature", "gas"], "twoTemperature without the gas")
    bad = copy.deepcopy(hot)
    bad["thermal"]["conductivity"] = "constant"
    raises(bad, ["k", "conductivity"], "constant conductivity without k")
    bad = copy.deepcopy(hot)
    bad["thermal"]["wallHeat"] = "wall: h=10"
    raises(bad, ["wall", "h and Tinf"], "convective wall without Tinf")
    bad = copy.deepcopy(hot)
    bad["thermal"]["variableGas"] = "yes"
    raises(bad, ["variableGas", "gas"], "variableGas without the gas")
    txt = schema.template_yaml("flatBottom", case.TEMPLATES["flatBottom"].SCHEMA)
    check("thermal:" in txt and "zehnerSchlunder" in txt and "wallHeat" in txt,
          "template file lists thermal:")
    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    WORK = os.path.abspath(sys.argv[1])
    os.makedirs(WORK, exist_ok=True)
    sys.exit(main())

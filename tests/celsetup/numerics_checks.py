# Author: Sia Zamani, first version 2026-12-03, celFoam 2.4.0 of 2026-12-31
"""WP GT.2 done-when checks: the Numerics tab entries (decision 0148).

- Left at their defaults, the new entries write nothing new into
  materialProperties and gasProperties (the solver's defaults stand), and
  fvSchemes and fvSolution are as before.
- Edited, each one is written where celFoam reads it: material switches,
  remap limiters, rest relaxation, Princeton law, mu(I) dilatancy; gas
  schemes, PISO corrections, linear solvers, parallel check; controlDict
  secondOrder and solveMomentum; fvSchemes and fvSolution.
- The saved input file holds the edits and opens to the same settings.
- GT.3: controlDict output entries and the decomposition method.
- celFoam reads the edited case and runs 20 steps to End.
- Wrong inputs are refused with a readable message.

    python3 tests/celsetup/numerics_checks.py WORKDIR
"""
import copy
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, HERE)
from celsetup import case, miniyaml, schema  # noqa: E402
import foamdict  # noqa: E402
from runcheck import run_steps, steps  # noqa: E402

EX = os.path.join(ROOT, "tools", "celsetup", "examples")
fails = []
NEW_MAT = (schema.MATERIAL_NUMERICS + schema.DILATANCY + ["remapLimiters", "restRelax"])
NEW_GAS = ["liftRatio", "nCorr", "inertiaForce", "laplacian", "divUg", "parallelCheck",
           "parallelCheckEvery", "solver", "USolver"]


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def raises(cfg, words, what):
    try:
        case.write_case(case.resolve(cfg), os.path.join(WORK, "bad"))
    except ValueError as e:
        check(all(w in str(e) for w in words), f"refused: {what} ({e})")
        return
    check(False, f"refused: {what} (accepted)")


def main():
    air = miniyaml.load(os.path.join(EX, "airTank.yaml"))

    # 1. defaults: of the new entries only the slow-flow face solver, which is
    # part of rules: recommended (decision 0185); none of it with rules: none
    # or without fullBlend
    c = os.path.join(WORK, "default")
    case.write_case(case.resolve(air), c)
    m = foamdict.read(f"{c}/constant/materialProperties")
    g = foamdict.read(f"{c}/constant/gasProperties")
    got = {k: m[k] for k in NEW_MAT if k in m}
    check(got == schema.SLOW_FLOW and not set(NEW_GAS) & set(g),
          f"defaults: the slow-flow face solver, no other new entry in materialProperties or "
          f"gasProperties {got}")
    for what, change in (("rules: none", {"rules": "none"}), ("fullBlend: no", {"fullBlend": "no"})):
        off = copy.deepcopy(air)
        off["material"].update(change)
        c0 = os.path.join(WORK, "off")
        case.write_case(case.resolve(off), c0)
        m0 = foamdict.read(f"{c0}/constant/materialProperties")
        check(not set(NEW_MAT) & set(m0), f"{what}: no slow-flow entry in materialProperties")
    s = foamdict.read(f"{c}/system/fvSchemes")
    want = {"ddtSchemes": "Euler", "gradSchemes": "Gauss linear", "divSchemes": "none",
            "laplacianSchemes": "none", "interpolationSchemes": "linear",
            "snGradSchemes": "corrected"}
    check(all(s.get(k, {}).get("default") == v for k, v in want.items()),
          f"defaults: fvSchemes as before {s}")
    check(foamdict.read(f"{c}/system/fvSolution") == {}, "defaults: fvSolution empty")
    cd = foamdict.read(f"{c}/system/controlDict")
    check(cd.get("secondOrder") == "yes" and cd.get("solveMomentum") == "yes",
          "defaults: controlDict secondOrder yes, solveMomentum yes")
    want = {"startFrom": "latestTime", "startTime": "0", "stopAt": "endTime", "deltaT": "1e-6",
            "writeFormat": "ascii", "writePrecision": "10", "writeCompression": "no",
            "timeFormat": "general", "timePrecision": "8", "runTimeModifiable": "no"}
    bad = {k: cd.get(k) for k, v in want.items() if not foamdict.same(cd.get(k), v)}
    check(not bad, f"defaults: controlDict output entries as before (GT.3) {bad or ''}")
    dp = foamdict.read(f"{c}/system/decomposeParDict")
    check(dp.get("method") == "simple" and dp.get("coeffs", {}).get("n") == "(1 1 1)",
          f"defaults: decomposeParDict simple {dp}")

    # 2. edited
    ed = copy.deepcopy(air)
    ed["material"].update(yieldShearJump="no", slowFlowJump="yes", slowFlowMin=0.05,
                          loosening=0.01, fullBlendVoid="(0.02 0.2)",
                          overfillStress="yes", wallCornerFaces="no", limiterU="superbee",
                          limiterEpsP="minmod", restRelaxTime=0.05, restRelaxSpeed=0.02,
                          princetonFr=50.0, princetonR=3, princetonMax=0.62,
                          phi0=0.6, phiC=0.58, bPhi=0.1, KDil=1.0)
    ed["gas"].update(laplacian="Gauss linear limited 0.5", liftRatio=2, parallelCheck="yes",
                     parallelCheckEvery=10, pSolver="PBiCGStab", pPreconditioner="FDIC",
                     pRelTol=1e-4)
    ed["run"] = dict(ed.get("run") or {}, secondOrder="no", writePrecision=12,
                     writeCompression="yes", timePrecision=10, deltaT=1e-7,
                     runTimeModifiable="yes", nProcs=2, decomposeMethod="scotch")
    ed["schemes"] = {"divSchemes": "default none; div(phi,U) Gauss linear",
                     "solvers": "p { solver PCG; preconditioner DIC; tolerance 1e-6; relTol 0; }"}
    c = os.path.join(WORK, "edited")
    case.write_case(case.resolve(ed), c)
    m = foamdict.read(f"{c}/constant/materialProperties")
    wm = {"yieldShearJump": "no", "slowFlowJump": "yes", "slowFlowMin": "0.05",
          "loosening": "0.01", "fullBlendVoid": "(0.02 0.2)",
          "overfillStress": "yes", "wallCornerFaces": "no", "princetonFr": "50.0",
          "princetonR": "3.0", "princetonMax": "0.62", "phi0": "0.6", "phiC": "0.58",
          "bPhi": "0.1", "KDil": "1.0"}
    bad = {k: m.get(k) for k, v in wm.items() if not foamdict.same(m.get(k), v)}
    check(not bad and "princetonS" not in m, f"edited material entries written {bad or ''}")
    check(m.get("remapLimiters") == {"U": "superbee", "epsP": "minmod"},
          f"remapLimiters: only the changed fields {m.get('remapLimiters')}")
    check(m.get("restRelax") == {"time": "0.05", "speed": "0.02"},
          f"restRelax sub-dictionary, K0 auto left out {m.get('restRelax')}")
    g = foamdict.read(f"{c}/constant/gasProperties")
    check(g.get("laplacian") == '"Gauss linear limited 0.5"' and g.get("liftRatio") == "2.0"
          and g.get("parallelCheck") == "yes" and g.get("parallelCheckEvery") == "10"
          and "nCorr" not in g, f"edited gas entries written {g}")
    check(g.get("solver") == {"solver": "PBiCGStab", "preconditioner": "FDIC",
                              "relTol": "0.0001"} and "USolver" not in g,
          f"gas linear solver: only the changed entries {g.get('solver')}")
    cd = foamdict.read(f"{c}/system/controlDict")
    check(cd.get("secondOrder") == "no", "controlDict secondOrder no")
    want = {"writePrecision": "12", "writeCompression": "yes", "timePrecision": "10",
            "deltaT": "1e-7", "runTimeModifiable": "yes"}
    bad = {k: cd.get(k) for k, v in want.items() if not foamdict.same(cd.get(k), v)}
    check(not bad, f"controlDict output entries written (GT.3) {bad or ''}")
    dp = foamdict.read(f"{c}/system/decomposeParDict")
    check(dp.get("method") == "scotch" and "coeffs" not in dp
          and dp.get("numberOfSubdomains") == "2", f"decomposeParDict scotch, 2 cores {dp}")
    h = copy.deepcopy(air)
    h["run"] = dict(h.get("run") or {}, nProcs=2, decomposeMethod="hierarchical")
    case.write_case(case.resolve(h), os.path.join(WORK, "hier"))
    dp = foamdict.read(os.path.join(WORK, "hier", "system", "decomposeParDict"))
    check(dp.get("method") == "hierarchical" and dp.get("coeffs") == {"n": "(1 2 1)",
                                                                       "order": "xyz"},
          f"decomposeParDict hierarchical with its coefficients {dp}")
    s = foamdict.read(f"{c}/system/fvSchemes")
    check(s["divSchemes"] == {"default": "none", "div(phi,U)": "Gauss linear"}
          and s["ddtSchemes"] == {"default": "Euler"}, f"fvSchemes divSchemes {s['divSchemes']}")
    fs = foamdict.read(f"{c}/system/fvSolution")
    check(fs.get("solvers", {}).get("p", {}).get("solver") == "PCG",
          f"fvSolution solvers {fs}")

    # 3. saved input file: holds the edits, reopens to the same settings
    mod = case.TEMPLATES[ed["template"]]
    txt = schema.template_yaml(ed["template"], mod.SCHEMA, case.resolve(ed),
                               boundary_types=None)
    y = os.path.join(WORK, "edited.yaml")
    open(y, "w").write(txt)
    back = miniyaml.load(y)
    check(case.resolve(back) == case.resolve(ed) and "limiterU: superbee" in txt
          and "divSchemes: default none; div(phi,U) Gauss linear" in txt,
          "saved input file holds the edits and reopens to the same settings")

    # 4. celFoam reads the edited case and runs
    ok, msg = case.run_mesh_and_fill(c)
    check(ok, f"edited case meshed and filled ({msg})")
    rc, log = run_steps(c, 20)
    check(rc == 0 and steps(log) >= 20 and re.search(r"^End", log, re.M) is not None,
          f"celFoam runs the edited case: {steps(log)} steps to End")
    check("Rest relaxation" in log, "celFoam reports the rest relaxation it read")

    # 5. refusals
    bad = copy.deepcopy(air)
    bad["material"]["phi0"] = 0.6
    raises(bad, ["dilatancy", "phi0", "KDil"], "phi0 without phiC, bPhi, KDil")
    bad = copy.deepcopy(air)
    bad["schemes"] = {"divSchemes": "default none; div(phi,U) { Gauss linear"}
    raises(bad, ["divSchemes", "braces"], "unbalanced braces in a scheme")
    bad = copy.deepcopy(air)
    bad["material"]["limiterU"] = "vanLeer"
    try:
        case.resolve(bad)
        check(False, "refused: unknown limiter (accepted)")
    except ValueError as e:
        check("limiterU" in str(e), f"refused: unknown limiter ({e})")
    bad = copy.deepcopy(air)
    bad["gas"]["nCorr"] = "two"
    raises(bad, ["two", "number"], "a word for a number")
    bad = copy.deepcopy(air)
    bad["gas"]["nCorr"] = 2.5
    raises(bad, ["2.5", "whole number"], "a fraction for a whole number (not cut to 2)")

    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    WORK = os.path.abspath(sys.argv[1])
    os.makedirs(WORK, exist_ok=True)
    sys.exit(main())

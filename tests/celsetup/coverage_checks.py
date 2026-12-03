"""WP GT.0 done-when check (decision 0148): every input key celFoam reads can
be set from the setup tool and its GUI.

The keys are found in the solver's source, so a key added to the solver
later shows up here: calls get/getOrDefault/found/subDict/findDict/lookup
with a literal name, the constitutive models' parameter lists, and
controlDict() reads. They are attributed to the dictionary their library
reads (celEulerian and celConstitutive: materialProperties; celFluid:
gasProperties; celThermal: thermalProperties; celLagrangian: rigidBodies).

A key is covered when a setup-tool schema entry writes it (E.foam, else
E.key), a boundary condition entry writes it, or the template writes it
itself (WRITTEN). Keys that are not inputs (restart state celFoam writes
and reads back, OpenFOAM's own) are listed in STATE with the reason.

Until GT.4 the keys still to come are listed in PENDING: the check fails on
any other missing key, and on a PENDING key that is settable already.

    python3 tests/celsetup/coverage_checks.py [--list]
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
from celsetup import case, schema, usermesh  # noqa: E402

LIBS = {"celEulerian": "materialProperties", "celConstitutive": "materialProperties",
        "celFluid": "gasProperties", "celThermal": "thermalProperties",
        "celLagrangian": "rigidBodies"}
READ = re.compile(r'\b(?:get|getOrDefault|lookupOrDefault|found|subDict|optionalSubDict|'
                  r'findDict|lookup|readIfPresent|parameter|count)(?:<[A-Za-z:]+>)?\(\s*'
                  r'(?:p,\s*)?"([A-Za-z0-9_]+)"')
CONTROL = re.compile(r'controlDict\(\)\s*\.\s*(?:get|getOrDefault|found|lookupOrDefault)'
                     r'(?:<[A-Za-z:]+>)?\(\s*"([A-Za-z0-9_]+)"')
LIST = re.compile(r'wordList\(\{([^}]*)\}\)')

# Not inputs: written by celFoam into <time>/uniform and read back on a restart,
# or entries of OpenFOAM's own files.
STATE = {
    "materialProperties": {
        "charged", "discharged", "lostMass", "bodyMassIn", "nHandOver", "vStar", "time",
        "density",   # inlets: written by the template (inlet density)
    },
    "gasProperties": {"Pprev", "dtOld", "pOldOld", "netIn", "voidIn", "liftSince",
                      "liftWarned"},
    "thermalProperties": {"energy0", "heatIn", "carriedIn", "plasticHeat"},
    "rigidBodies": {"time", "x", "v", "rotation", "surfU", "surfacePoints", "tHex", "sigma",
                    "sigmaV", "elements", "workExt", "workInt"},
    "controlDict": set(),
}
# keys the templates write themselves (geometry, walls and patches), by dictionary
WRITTEN = {
    "materialProperties": {"rho", "freeSurface", "type", "walls", "outlets", "inlets", "loads",
                           "friction", "openTime", "speed", "startTime", "endTime",
                           "pressure", "sigma_y"},
    "gasProperties": {"inflow"},
    "thermalProperties": {"walls", "h", "Tinf", "q"},
    "rigidBodies": {"bodies", "surface", "velocity", "friction", "centre"},
    "controlDict": {"writeControl", "writeInterval", "endTime"},
    "decomposeParDict": {"numberOfSubdomains"},
}

# OpenFOAM's own entries in the case files: Sia (2026-12-03) wants every setting
# of the OpenFOAM case editable, so these count as input keys too.
FOAM_KEYS = {
    "controlDict": {"startFrom", "startTime", "stopAt", "endTime", "deltaT", "writeControl",
                    "writeInterval", "purgeWrite", "writeFormat", "writePrecision",
                    "writeCompression", "timeFormat", "timePrecision", "runTimeModifiable"},
    "fvSchemes": {"ddtSchemes", "gradSchemes", "divSchemes", "laplacianSchemes",
                  "interpolationSchemes", "snGradSchemes"},
    "fvSolution": {"solvers"},
    "decomposeParDict": {"numberOfSubdomains", "method"},
}

# Keys still to be added by GT.2-GT.4 (decision 0148). Each package removes its
# keys from here; GT.4 is done when this is empty. Any other missing key fails.
PENDING = {
    "materialProperties": {"KDil", "bPhi", "overfillStress", "phi0", "phiC", "princetonFr",
                           "princetonMax", "princetonMin", "princetonR", "princetonS",
                           "remapLimiters", "restRelax", "slowFlowJump", "slowFlowMin",
                           "wallCornerFaces", "yieldShearJump"},
    "gasProperties": {"USolver", "divUg", "inertiaForce", "laplacian", "liftRatio", "nCorr",
                      "parallelCheck", "parallelCheckEvery", "solver"},
    "rigidBodies": {"adhesion", "damping", "deformable", "density", "drive", "hourglass",
                    "hourglassType", "inertia", "mass", "material", "max", "min", "omega",
                    "planeStrain"},
    "controlDict": {"deltaT", "purgeWrite", "runTimeModifiable", "secondOrder",
                    "solveMomentum", "startFrom", "startTime", "stopAt", "timeFormat",
                    "timePrecision", "writeCompression", "writeFormat", "writePrecision"},
    "fvSchemes": {"ddtSchemes", "gradSchemes", "divSchemes", "laplacianSchemes",
                  "interpolationSchemes", "snGradSchemes"},
    "fvSolution": {"solvers"},
    "decomposeParDict": {"method"},
}


def read_keys():
    keys = {d: set() for d in list(LIBS.values()) + ["controlDict"]}
    for top in ("src", "applications"):
        for dirpath, _, files in os.walk(os.path.join(ROOT, top)):
            if "Make" in dirpath.split(os.sep) or "lnInclude" in dirpath:
                continue
            lib = next((l for l in LIBS if os.sep + l + os.sep in dirpath + os.sep), None)
            for f in files:
                if not f.endswith((".C", ".H")):
                    continue
                txt = open(os.path.join(dirpath, f), errors="replace").read()
                txt = re.sub(r"//[^\n]*", "", txt)
                ctrl = set(CONTROL.findall(txt))
                keys["controlDict"] |= ctrl
                if lib is None:
                    continue
                found = set(READ.findall(txt)) - ctrl
                for m in LIST.findall(txt):
                    found |= set(re.findall(r'"([A-Za-z0-9_]+)"', m))
                keys[LIBS[lib]] |= found
    for d, ks in FOAM_KEYS.items():
        keys.setdefault(d, set()).update(ks)
    return keys


def schema_keys():
    """Keys the schema writes, by dictionary."""
    out = {d: set() for d in WRITTEN}
    secmap = {"material": "materialProperties", "gas": "gasProperties",
              "thermal": "thermalProperties", "run": "controlDict"}
    for sec, entries in (("material", schema.MATERIAL), ("gas", schema.GAS),
                         ("thermal", schema.THERMAL), ("run", schema.RUN)):
        for e in entries:
            foam = getattr(e, "foam", None) or e.key
            d = getattr(e, "dict", None) or secmap[sec]
            out.setdefault(d, set()).update(foam if isinstance(foam, (list, tuple)) else [foam])
    for extra in getattr(schema, "EXTRA_SECTIONS", {}).values():
        for e in extra:
            foam = getattr(e, "foam", None) or e.key
            d = getattr(e, "dict", None)
            if d:
                out.setdefault(d, set()).update(foam if isinstance(foam, (list, tuple)) else [foam])
    for t, (_, entries) in usermesh.BTYPES.items():
        for e in entries:
            out["materialProperties"].add(e.key)
    return out


def main(argv):
    keys = read_keys()
    have = schema_keys()
    missing = {}
    for d, ks in keys.items():
        miss = sorted(ks - STATE.get(d, set()) - WRITTEN.get(d, set()) - have.get(d, set()))
        if miss:
            missing[d] = miss
    total = sum(len(ks - STATE.get(d, set())) for d, ks in keys.items())
    nmiss = sum(len(v) for v in missing.values())
    if "--list" in argv:
        for d, ks in keys.items():
            print(f"{d}: {' '.join(sorted(ks - STATE.get(d, set())))}")
    bad = {}
    for d, m in missing.items():
        new = [k for k in m if k not in PENDING.get(d, set())]
        if new:
            bad[d] = new
            print(f"FAIL  {d}: not settable from the setup tool: {' '.join(new)}")
        if len(new) < len(m):
            print(f"TODO  {d}: pending (GT.2-GT.4): "
                  f"{' '.join(k for k in m if k not in new)}")
    done = [f"{d}.{k}" for d, ks in PENDING.items() for k in ks
            if k not in missing.get(d, [])]
    for k in done:
        print(f"FAIL  {k} is settable now: take it off PENDING")
    print(f"{total - nmiss} of {total} input keys settable from the setup tool")
    ok = not bad and not done
    print(("ALL PASS" if not missing else f"PASS with {nmiss} keys pending") if ok
          else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

# Author: Sia Zamani, first version 2026-12-02, celFoam 2.4.0 of 2026-12-31
"""WP UI.8 done-when checks: every tutorial rebuilt from the setup GUI
(decision 0147).

Each tutorial folder holds celSetup.yaml (setupPlaneTank: planeTank.yaml),
the tutorial as a setup-tool input. For each one, through the GUI server:
- Open the file and Save it (input file with every entry, the case, mesh
  and material fill): the save reports the mesh and fill as done;
- open the saved file again: it resolves to the same settings (round trip);
- the case's material, gas and temperature dictionaries carry every entry
  of the tutorial's own (numbers to 1e-6); entries the setup tool adds must
  be the solver's defaults, or are listed below with the reason;
- every number of its material block stands in the case as it was given;
- checkMesh: Mesh OK; celFoam runs 20 stable steps to End.
Four tutorials are not setup-tool cases (EXCEPTIONS, with the reason);
every other folder under tutorials/ must have its input file, so a new
tutorial cannot be missed.

    python3 tests/celsetup/tutorial_checks.py WORKDIR [name ...]
"""
import json
import os
import re
import socket
import subprocess
import sys
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, HERE)
from celsetup import case  # noqa: E402
import foamdict  # noqa: E402
from runcheck import run_steps, steps  # noqa: E402

TUT = os.path.join(ROOT, "tutorials")
EXCEPTIONS = {
    "solid/smokeBox": "the install smoke test: a 3D cube without gravity, half of it "
                      "started at 1 m/s by setFields",
    "solid/squareSilo3D": "a quarter of a square silo in 3D with a mesh of its own, written "
                          "by hand as the template for that",
    "solid/rigidBodyMotion": "a demonstration of the constant/rigidBodies dictionary: "
                             "three STL bodies in a 3D cube",
    "solidFluidThermal/heatedAirChannel": "air alone (no material) started from a "
                                          "developed Poiseuille profile by initFields.py",
}
# Generated patch name -> the tutorial's
RENAME = {
    "solidFluid/fluidisedDamBreak": {"bottomLeft": "floorRes", "bottomRight": "bottom"},
    "solidFluidThermal/movingBedHeatedWall": {"bottom": "wall", "top": "mid",
                                              "right": "outlet", "left": "inlet"},
    "solid/flatBottomedBin": {"bottom": "floor", "wall": "right"},
}
STL_WALLS = ("the tutorial's walls are STL bodies (constant/rigidBodies) or its own "
             "patches; the setup tool builds body-fitted walls")
HELD_BED = ("the box sides are written as walls; the tutorial lists none and its bed "
            "is held (coupled no)")
# tutorial: (allowed paths: entries that may differ or be added, reason)
ALLOWED = {
    "solid/stlSilo": (["walls"], STL_WALLS),
    "solid/stlHopper": (["walls"], STL_WALLS),
    "solid/wedgeHopper": (["walls"], STL_WALLS),
    "solid/flatBottomedBin": (["walls.left"], "the tutorial's symmetry plane is a frictionless "
                              "wall; the setup tool writes a symmetryPlane patch"),
    "solidFluid/airImpededHopper": (["walls"], STL_WALLS),
    "solidFluid/ergunPackedBed": (["walls"], HELD_BED),
    "solidFluidThermal/hotAirPackedBed": (["walls"], HELD_BED),
}
# entries the setup tool writes that equal the solver's default when absent
DEFAULTS = {"shearCap": "no", "normalCap": "no", "spreadLayers": "no",
            "flowImpedance": "no", "fullBlend": "no", "voidPlasticFlow": "no",
            "limiter": "MC", "voidT": "293.15", "kGas": "0.02569", "cGas": "1006"}
FILES = ("materialProperties", "gasProperties", "thermalProperties")
fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def tutorials():
    out = []
    for cat in ("solid", "solidFluid", "solidFluidThermal"):
        for n in sorted(os.listdir(os.path.join(TUT, cat))):
            if os.path.isdir(os.path.join(TUT, cat, n)):
                out.append(f"{cat}/{n}")
    return out


def input_file(t):
    for n in ("celSetup.yaml", "planeTank.yaml"):
        p = os.path.join(TUT, t, n)
        if os.path.isfile(p):
            return p
    return None


def renamed(path, names):
    txt = open(path).read()
    if names:
        txt = re.sub(r"\b(" + "|".join(map(re.escape, names)) + r")\b",
                     lambda m: names[m.group(1)], txt)
    return foamdict.parse(txt)


def compare(t, c):
    """Tutorial dictionaries against the generated ones; returns a note."""
    if not os.path.isdir(os.path.join(TUT, t, "constant")):
        return True, ("no stored dictionaries: the tutorial writes its case from this input "
                      "or a script of its own")
    allowed, why = ALLOWED.get(t, ([], ""))
    names = RENAME.get(t, {})
    ok_all, notes, n = True, [], 0
    for f in FILES:
        ref, got = os.path.join(TUT, t, "constant", f), os.path.join(c, "constant", f)
        if not os.path.isfile(ref):
            if os.path.isfile(got) and f != "materialProperties":
                model = foamdict.read(got).get("model", "")
                if model not in ("", "none"):
                    ok_all = False
                    notes.append(f"{f} written (model {model}), the tutorial has none")
            continue
        if not os.path.isfile(got):
            ok_all = False
            notes.append(f"{f} missing")
            continue
        r, g = foamdict.read(ref), renamed(got, names)
        bad = [d for d in foamdict.diff(r, g)
               if not any(d[0] == a or d[0].startswith(a + ".") for a in allowed)]
        extra = [k for k in g if k not in r and k not in allowed
                 and not (k in DEFAULTS and foamdict.same(DEFAULTS[k], g[k])
                          or str(g[k]) in ("no", "false", "off") and k in DEFAULTS)]
        n += len(r)
        if bad or extra:
            ok_all = False
            notes.append(f"{f}: differs {bad}, added {extra}")
    used = [a for a in allowed]
    return ok_all, (f"{n} entries match" + (f"; {', '.join(used)} differ: {why}" if used else "")
                    if ok_all else "; ".join(notes))


def as_given(config, c):
    """Numbers of the input file's material that are not in the case as they were given."""
    m = foamdict.read(os.path.join(c, "constant", "materialProperties"))
    num = {k: v for k, v in config["material"].items()
           if isinstance(v, (int, float)) and not isinstance(v, bool) and k in m}
    return len(num), {k: (v, m[k]) for k, v in num.items() if not foamdict.same(str(v), m[k])}


def main(work, only):
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    port = s.getsockname()[1]
    s.close()
    srv = subprocess.Popen([sys.executable, os.path.join(ROOT, "tools", "celSetup"), "--gui",
                            "--no-browser", "--port", str(port)], cwd=work,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    base = f"http://127.0.0.1:{port}"

    def post(path, body):
        req = urllib.request.Request(base + path, json.dumps(body).encode(),
                                     {"Content-Type": "application/json"})
        return json.loads(urllib.request.urlopen(req, timeout=600).read())
    try:
        for _ in range(50):
            try:
                urllib.request.urlopen(base + "/api/init", timeout=5).read()
                break
            except OSError:
                time.sleep(0.2)
        all_t = tutorials()
        missing = [t for t in all_t if t not in EXCEPTIONS and input_file(t) is None]
        check(not missing, f"{len(all_t) - len(EXCEPTIONS)} of {len(all_t)} tutorials have a "
              f"setup-tool input; {len(EXCEPTIONS)} are not setup-tool cases"
              + (f"; missing: {', '.join(missing)}" if missing else ""))
        for t, why in EXCEPTIONS.items():
            print(f"NOTE  {t}: not a setup-tool case: {why}")
        for t in all_t:
            if t in EXCEPTIONS or (only and not any(o in t for o in only)):
                continue
            src = input_file(t)
            if src is None:
                continue
            name = t.replace("/", "_")
            o = post("/api/open", {"path": src})
            if "error" in o:
                check(False, f"{t}: open: {o['error']}")
                continue
            y, c = os.path.join(work, name + ".yaml"), os.path.join(work, name)
            r = post("/api/save", {"config": o["config"], "yamlPath": y, "caseDir": c})
            if "error" in r or not r.get("ok"):
                check(False, f"{t}: save: {r.get('error') or r.get('mesh')}")
                continue
            o2 = post("/api/open", {"path": y})
            same = "error" not in o2 and case.resolve(o2["config"]) == case.resolve(o["config"])
            check(same, f"{t}: saved and reopened, same settings; {r['summary']}")
            ok, note = compare(t, c)
            check(ok, f"{t}: dictionaries: {note}")
            n, bad = as_given(o["config"], c)
            check(not bad, f"{t}: {n} numbers of its material written as given {bad or ''}")
            subprocess.run(["checkMesh"], cwd=c, stdout=open(f"{c}/log.checkMesh", "w"),
                           stderr=subprocess.STDOUT)
            rc, log = run_steps(c, 20)
            check("Mesh OK." in open(f"{c}/log.checkMesh").read() and rc == 0
                  and steps(log) >= 20 and re.search(r"^End", log, re.M) is not None,
                  f"{t}: Mesh OK, {steps(log)} steps to End")
    finally:
        srv.terminate()
    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    w = os.path.abspath(sys.argv[1])
    os.makedirs(w, exist_ok=True)
    sys.exit(main(w, sys.argv[2:]))

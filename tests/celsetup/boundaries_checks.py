# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
"""WP UI.6 done-when checks: gas and heat conditions per patch (decision 0147).

Server side (always): the entries the panel writes (openPatches none and a
list, inflow, wallHeat with both kinds, fixedT) give the expected 0/p,
gasProperties, 0/T and thermalProperties on the silo example.
Browser side (Node with Playwright; skipped otherwise): the panel lists the
patches with their gas and heat conditions, edits write the entries, the
page saves a case whose files carry them, a box side made an outlet is open.

    python3 tests/celsetup/boundaries_checks.py WORKDIR
"""
import copy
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
from celsetup import case, miniyaml  # noqa: E402
from wizard_checks import playwright_node  # noqa: E402

EX = os.path.join(ROOT, "tools", "celsetup", "examples")
fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def flat(path):
    return re.sub(r"\s+", " ", re.sub(r"//.*", "", open(path).read()))


def files_ok(c, label):
    p, g = flat(f"{c}/0.orig/p"), flat(f"{c}/constant/gasProperties")
    t, th = flat(f"{c}/0.orig/T"), flat(f"{c}/constant/thermalProperties")
    check("outlet { type fixedValue; value uniform 0.0; }" in p
          and "bottom { type fixedGradient; gradient uniform 0; }" in p and "top { type fixedValue" not in p
          and "inflow { bottom 0.05; }" in g
          and "wall { h 10.0; Tinf 293.15; }" in th and "bottom { q 500.0; }" in th
          and "top { type fixedValue; value uniform 300.0; }" in t,
          f"{label}: floor blows air in, top sealed, outlet open; wall convective, floor heated, top at 300 K")


def main(work):
    silo = miniyaml.load(os.path.join(EX, "hotWheatSilo.yaml"))
    s = copy.deepcopy(silo)
    s["gas"].update(openPatches="outlet", inflow="bottom=0.05")
    s["thermal"].update(wallHeat="wall: h=10 Tinf=293.15; bottom: q=500", fixedT="top=300")
    c = os.path.join(work, "direct")
    case.write_case(case.resolve(s), c)
    files_ok(c, "entries as the panel writes them")
    s["gas"]["openPatches"] = "none"
    case.write_case(case.resolve(s), c)
    p = flat(f"{c}/0.orig/p")
    check("fixedValue" not in p, "openPatches none: every patch sealed")

    node, root = playwright_node()
    if node is None:
        print("SKIPPED: Node with Playwright not found, the panel is not driven here")
    else:
        sk = socket.socket()
        sk.bind(("127.0.0.1", 0))
        port = sk.getsockname()[1]
        sk.close()
        srv = subprocess.Popen([sys.executable, os.path.join(ROOT, "tools", "celSetup"), "--gui",
                                "--no-browser", "--port", str(port)], cwd=work,
                               stdout=subprocess.DEVNULL)
        base = f"http://127.0.0.1:{port}"
        try:
            for _ in range(50):
                try:
                    urllib.request.urlopen(base + "/api/init", timeout=5).read()
                    break
                except OSError:
                    time.sleep(0.2)
            out = subprocess.run([node, os.path.join(HERE, "boundaries_browser.js"), base + "/", work],
                                 capture_output=True, text=True, env=dict(os.environ, NODE_PATH=root),
                                 timeout=600)
            print(out.stdout.strip())
            if out.returncode != 0:
                fails.append("browser: " + (out.stderr.strip()[-400:] or "see above"))
            elif os.path.isdir(os.path.join(work, "silo")):
                files_ok(os.path.join(work, "silo"), "case saved from the page")
                y = miniyaml.load(os.path.join(work, "silo.yaml"))
                check(y["gas"]["inflow"] == "bottom=0.05" and y["thermal"]["fixedT"] == "top=300",
                      "saved input file reads back with the panel's entries")
        finally:
            srv.terminate()
    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    w = os.path.abspath(sys.argv[1])
    os.makedirs(w, exist_ok=True)
    sys.exit(main(w))

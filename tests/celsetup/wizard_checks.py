# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
"""WP UI.5 done-when checks: the setup GUI as a step-by-step wizard
(decision 0147).

Server side (always): the review step's input file (/api/yaml) for a case
with gas and temperature, a solid-only file keeps gas and thermal to one
line each, the box template's mesh preview carries its sides for drawing.
Browser side (when Node and Playwright are installed; skipped otherwise, as
in CI): tests/celsetup/wizard_browser.js walks every step, switches the
physics, checks the conditional entries, the step error marker, the review
file and the box sides.

    python3 tests/celsetup/wizard_checks.py WORKDIR
"""
import json
import os
import shutil
import socket
import subprocess
import sys
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
from celsetup import miniyaml  # noqa: E402

EX = os.path.join(ROOT, "tools", "celsetup", "examples")
fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def playwright_node():
    node = shutil.which("node")
    if not node:
        return None, None
    root = subprocess.run(["npm", "root", "-g"], capture_output=True, text=True).stdout.strip() \
        if shutil.which("npm") else ""
    if root and os.path.isdir(os.path.join(root, "playwright")):
        return node, root
    return None, None


def main(work):
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    port = s.getsockname()[1]
    s.close()
    srv = subprocess.Popen([sys.executable, os.path.join(ROOT, "tools", "celSetup"), "--gui",
                            "--no-browser", "--port", str(port)], cwd=work)
    base = f"http://127.0.0.1:{port}"

    def post(path, body):
        req = urllib.request.Request(base + path, json.dumps(body).encode(),
                                     {"Content-Type": "application/json"})
        return json.loads(urllib.request.urlopen(req, timeout=120).read())
    try:
        for _ in range(50):
            try:
                urllib.request.urlopen(base + "/api/init", timeout=5).read()
                break
            except OSError:
                time.sleep(0.2)
        hot = miniyaml.load(os.path.join(EX, "hotTank.yaml"))
        hot["gas"] = {"model": "poreGas"}
        y = post("/api/yaml", {"config": hot}).get("yaml", "")
        check("model: poreGas" in y and "model: equilibrium" in y and "zoneT: 353.15" in y,
              "review file: gas and thermal sections with the given values")
        tank = miniyaml.load(os.path.join(EX, "planeTank.yaml"))
        y = post("/api/yaml", {"config": tank}).get("yaml", "")
        g = y.split("gas:", 1)[1].split("\n\n", 1)[0] if "gas:" in y else ""
        check(g.count("\n") == 1 and "model: none" in g and "thermal:" in y,
              "solid-only file: gas and thermal one line each (model: none)")
        bad = dict(hot, thermal=dict(hot["thermal"], model="twoTemperature"))
        bad["gas"] = {"model": "none"}
        r = post("/api/mesh", {"config": bad})
        check(r.get("error", "").startswith("thermal:"), f"an error names its section: {r.get('error')}")
        box = miniyaml.load(os.path.join(EX, "damBreak.yaml"))
        box["mesh"]["cellSize"] = 0.05
        r = post("/api/mesh", {"config": box})
        check(sorted((r.get("patches") or {})) == ["bottomLeft", "bottomRight", "left", "right", "top"],
              f"box mesh preview carries its sides: {sorted(r.get('patches') or {})} "
              f"{r.get('error', '')}")
        node, root = playwright_node()
        if node is None:
            print("SKIPPED: Node with Playwright not found, the browser walk-through is not run here")
        else:
            shots = os.path.join(work, "shots")
            os.makedirs(shots, exist_ok=True)
            out = subprocess.run([node, os.path.join(HERE, "wizard_browser.js"), base + "/", shots],
                                 capture_output=True, text=True, env=dict(os.environ, NODE_PATH=root),
                                 timeout=600)
            print(out.stdout.strip())
            if out.returncode != 0:
                fails.append("browser walk-through: " + (out.stderr.strip()[-400:] or "see above"))
    finally:
        srv.terminate()
    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    w = os.path.abspath(sys.argv[1])
    os.makedirs(w, exist_ok=True)
    sys.exit(main(w))

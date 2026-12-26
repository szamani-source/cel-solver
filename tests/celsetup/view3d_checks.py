# Author: Sia Zamani, first version 2026-12-03, celFoam 2.3.0 of 2026-12-26
"""WP GT (Sia 2026-12-03): every tutorial and example opens in the setup GUI
and its 3D view has the shape of its geometry.

Server side (always): the outline the GUI draws from (gui.geometry) for every
tutorial and example: the material lies inside the container, axisymmetric
cases are flagged for revolving, an STL-walled hopper has its shell.
Browser side (when Node and Playwright are installed; skipped otherwise, as
in CI): tests/celsetup/view3d_browser.js opens every file, moves off the mesh
tab and measures the 3D model against the geometry's diameter and height.

    python3 tests/celsetup/view3d_checks.py WORKDIR
"""
import glob
import os
import socket
import subprocess
import sys
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
sys.path.insert(0, HERE)
from celsetup import case, gui, miniyaml  # noqa: E402
from wizard_checks import playwright_node  # noqa: E402

fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def files():
    out = sorted(glob.glob(os.path.join(ROOT, "tutorials", "*", "*", "celSetup.yaml")))
    out += sorted(glob.glob(os.path.join(ROOT, "tutorials", "*", "*", "planeTank.yaml")))
    out += sorted(glob.glob(os.path.join(ROOT, "tools", "celsetup", "examples", "*.yaml")))
    return [os.path.relpath(f, ROOT) for f in out]


def outline(f):
    cfg = miniyaml.load(os.path.join(ROOT, f))
    c = case.resolve(cfg)
    if c["template"] == "userMesh":
        return c, None
    return c, gui.geometry(cfg)


def server_side(fs):
    for f in fs:
        try:
            c, g = outline(f)
        except Exception as e:  # noqa: BLE001
            check(False, f"{f}: outline ({e})")
            continue
        t = c["template"]
        if g is None:
            check(True, f"{f} ({t}): own mesh, drawn once loaded")
            continue
        fill = g["fill"]
        pts = [p for s in g["solids"] or [] for p in s] + (g["wall"] or [])
        ok = bool(fill) and bool(pts)
        if ok:
            fx = [p[0] for p in fill]
            fy = [p[1] for p in fill]
            cx = [p[0] for p in pts]
            cy = [p[1] for p in pts]
            eps = 1e-6
            # the outline is the outer wall only (the axis or symmetry plane is x = 0)
            ok = max(fx) <= max(cx) + eps and min(fy) >= min(cy) - eps
            if g["wedge"]:
                ok = ok and min(fx) >= -eps
        if t == "conicalHopper":
            ok = ok and len(g["solids"] or []) > 0
        check(ok, f"{f} ({t}): material inside the container"
              f"{', revolved' if g['wedge'] else ''}")


def main(work):
    fs = files()
    server_side(fs)
    node, root = playwright_node()
    if node is None:
        print("SKIPPED: Node with Playwright not found, the browser check is not run here")
    else:
        s = socket.socket()
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
        s.close()
        srv = subprocess.Popen([sys.executable, os.path.join(ROOT, "tools", "celSetup"), "--gui",
                                "--no-browser", "--port", str(port)], cwd=work)
        base = f"http://127.0.0.1:{port}"
        try:
            for _ in range(50):
                try:
                    urllib.request.urlopen(base + "/api/init", timeout=5).read()
                    break
                except OSError:
                    time.sleep(0.2)
            out = subprocess.run([node, os.path.join(HERE, "view3d_browser.js"), base + "/", ROOT]
                                 + fs, capture_output=True, text=True,
                                 env=dict(os.environ, NODE_PATH=root), timeout=1800)
            print(out.stdout.strip())
            if out.returncode != 0:
                fails.append("browser check: " + (out.stderr.strip()[-400:] or "see above"))
        finally:
            srv.terminate()
    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    w = os.path.abspath(sys.argv[1])
    os.makedirs(w, exist_ok=True)
    sys.exit(main(w))

# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
"""WP UI.7 done-when checks: the run monitor of the setup GUI (decision 0147).

On the hotTank example (about 6000 stable steps, a write every 500):
- /api/run starts ./Allrun --background; /api/status reports running, the
  time growing, the masses at each write, an estimate of the time left;
- /api/stop stops it (run.status "stopped", not running);
- /api/run again continues from the last write and the run finishes
  (status "finished", time at the end time, writes from both parts);
- with Node and Playwright, the page's Run panel shows the state, the plot
  and the log, and its Stop button stops a run.

    python3 tests/celsetup/monitor_checks.py WORKDIR
"""
import json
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
from celsetup import case, miniyaml  # noqa: E402
from run_checks import set_times  # noqa: E402
from wizard_checks import playwright_node  # noqa: E402

EX = os.path.join(ROOT, "tools", "celsetup", "examples")
fails = []


def check(ok, msg):
    print(("PASS  " if ok else "FAIL  ") + msg, flush=True)
    if not ok:
        fails.append(msg)


def wait(cond, timeout=300):
    t0 = time.time()
    while time.time() - t0 < timeout:
        v = cond()
        if v:
            return v
        time.sleep(0.5)
    return None


def make(work, name, steps=6000, every=500):
    raw = miniyaml.load(os.path.join(EX, "hotTank.yaml"))
    raw["case"] = name
    c = os.path.join(work, name)
    case.write_case(case.resolve(raw), c)
    case.run_mesh_and_fill(c)
    subprocess.run([sys.executable, os.path.join(ROOT, "tools", "celCheck"), c, "--json",
                    c + ".json"], capture_output=True)
    dt = json.load(open(c + ".json"))["dt"]
    set_times(c, steps * dt, every * dt)
    return c, steps * dt


def main(work):
    c, end = make(work, "mon")
    sk = socket.socket()
    sk.bind(("127.0.0.1", 0))
    port = sk.getsockname()[1]
    sk.close()
    srv = subprocess.Popen([sys.executable, os.path.join(ROOT, "tools", "celSetup"), "--gui",
                            "--no-browser", "--port", str(port)], cwd=work, stdout=subprocess.DEVNULL)
    base = f"http://127.0.0.1:{port}"

    def post(path, body):
        req = urllib.request.Request(base + path, json.dumps(body).encode(),
                                     {"Content-Type": "application/json"})
        return json.loads(urllib.request.urlopen(req, timeout=120).read())

    def status(d=c):
        return json.loads(urllib.request.urlopen(base + "/api/status?case=" + d, timeout=60).read())
    try:
        for _ in range(50):
            try:
                urllib.request.urlopen(base + "/api/init", timeout=5).read()
                break
            except OSError:
                time.sleep(0.2)
        r = post("/api/run", {"caseDir": c})
        check(r.get("started") == c, f"start: {r}")
        s1 = wait(lambda: (lambda s: s if s.get("running") and len(s["writes"]) >= 2 else None)(status()))
        time.sleep(4)
        s2 = status()
        check(bool(s1) and s2["running"] and s2["time"] > s1["time"] and all("mass" in w for w in s2["writes"]),
              f"status while running: t {s1 and s1['time']:.4g} -> {s2['time']:.4g} s of "
              f"{s2['endTime']:.4g}, {len(s2['writes'])} writes, '{s2.get('status')}'")
        check(s2.get("eta") is not None and s2["eta"] > 0, f"time left estimated: {s2.get('eta')}")
        r = post("/api/run", {"caseDir": c})
        check("already running" in r.get("error", ""), "a second start is refused while it runs")
        post("/api/stop", {"caseDir": c})
        s3 = wait(lambda: (lambda s: s if not s["running"] and s.get("status", "").startswith("stopped") else None)(status()), 60)
        check(bool(s3) and s3["time"] < end, f"stop: '{s3 and s3.get('status')}'")
        post("/api/run", {"caseDir": c})
        s4 = wait(lambda: (lambda s: s if not s["running"] and s.get("status", "").startswith("finished") else None)(status()), 600)
        n3 = len(s3["writes"]) if s3 else 0
        check(bool(s4) and abs(s4["time"] / end - 1) < 1e-4 and len(s4["writes"]) > n3,
              f"continue: '{s4 and s4.get('status')}', t {s4 and s4['time']:.4g} s, "
              f"{s4 and len(s4['writes'])} writes")
        node, root = playwright_node()
        if node is None:
            print("SKIPPED: Node with Playwright not found, the Run panel is not driven here")
        else:
            c2, _ = make(work, "mon2", steps=20000, every=1000)
            out = subprocess.run([node, os.path.join(HERE, "monitor_browser.js"), base + "/", c2],
                                 capture_output=True, text=True, env=dict(os.environ, NODE_PATH=root),
                                 timeout=600)
            print(out.stdout.strip())
            if out.returncode != 0:
                fails.append("browser: " + (out.stderr.strip()[-400:] or "see above"))
            subprocess.run(["./Allstop"], cwd=c2, capture_output=True)
    finally:
        srv.terminate()
    print("FAILED: " + "; ".join(fails) if fails else "ALL PASS")
    return 1 if fails else 0


if __name__ == "__main__":
    w = os.path.abspath(sys.argv[1])
    os.makedirs(w, exist_ok=True)
    sys.exit(main(w))

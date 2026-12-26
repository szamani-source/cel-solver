# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
"""Shared helpers for the celSetup tests: run a written case for about 50
stable steps and read its log."""
import json
import os
import re
import subprocess
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))


def run_steps(c, n=50):
    """Set endTime and writeInterval to n stable steps (celCheck's step),
    run Allrun on one core, return (rc, log text)."""
    subprocess.run([sys.executable, os.path.join(ROOT, "tools", "celCheck"), c, "--json",
                    c + ".json"], capture_output=True, text=True)
    dt = json.load(open(c + ".json"))["dt"]
    for k in ("endTime", "writeInterval"):
        subprocess.run(["foamDictionary", "-entry", k, "-set", repr((n + 0.5) * dt),
                        "system/controlDict"], cwd=c, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
    txt = re.sub(r"^NP=\d+", "NP=1", open(f"{c}/Allrun").read(), flags=re.M)
    open(f"{c}/Allrun", "w").write(txt)
    rc = subprocess.run(["./Allrun"], cwd=c, env=dict(os.environ, PWD=c)).returncode
    log = open(os.path.join(c, "log.celFoam")).read()
    return rc, log


def values(log, name):
    return [float(x) for x in re.findall(name + r"\s+=\s+(\S+)", log)]


def steps(log):
    return len(re.findall(r"^Time = ", log, flags=re.M))

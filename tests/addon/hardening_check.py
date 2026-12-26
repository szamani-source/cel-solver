# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""A layer sheared uniformly by its lid, with cohesion c k(e) growing with the plastic strain:
its shear stress must be the strength xi c k + eta p at the strain the strength follows.

    python3 hardening_check.py WORKDIR own|doubled

own: celFoam alone, k at the cell's strain e. doubled: with the add-on, k at 2 e.
"""
import math
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
case, mode = os.path.join(sys.argv[1], sys.argv[2]), sys.argv[2]
shutil.copytree(os.path.join(HERE, "tutorials", "hardeningLayer"), case)
if mode == "own":
    p = f"{case}/constant/materialProperties"
    s = open(p).read()
    open(p, "w").write(re.sub(r"^strengthVariable\n\{.*?^\}\n", "", s, flags=re.M | re.S))
    p = f"{case}/system/controlDict"
    s = open(p).read()
    open(p, "w").write(re.sub(r"^libs .*\n", "", s, flags=re.M))
for cmd in ("blockMesh", "celFoam"):
    r = subprocess.run([cmd], cwd=case, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"{cmd} failed:\n{r.stdout[-1500:]}{r.stderr[-1500:]}")


def field(name):
    """Internal field, one row per cell; ten rows also if celFoam wrote it as uniform."""
    s = open(f"{case}/1/{name}").read()
    s = s[s.index("internalField"):s.index("boundaryField")]
    values = s[s.index("uniform") + 7:].replace("List<scalar>", "").replace("List<symmTensor>", "")
    rows = re.findall(r"\(([^()]+)\)", values) if "(" in values else [values.strip(" ;\n")]
    if "nonuniform" in s and name == "epsPEq":
        rows = rows[0].split()
    return [[float(x) for x in row.split()] for row in (rows if "nonuniform" in s else rows * 10)]


t = math.tan(math.radians(20))
eta, xi = 3 * t / math.sqrt(9 + 12 * t * t), 3 / math.sqrt(9 + 12 * t * t)
e = [row[0] for row in field("epsPEq")]
tau = [row[1] for row in field("sigma")]
times = 2 if mode == "doubled" else 1
theory = [xi * 2000 * (1 + 5 * times * x) + eta * 1000 for x in e]
worst = max(abs(a / b - 1) for a, b in zip(tau, theory))
ok = len(tau) == 10 and min(e) > 0.1 and worst < 0.01
print(f"  {mode} strain: {'PASS' if ok else 'FAIL'} (plastic strain {min(e):.4f} to {max(e):.4f}, "
      f"shear stress {tau[5]:.0f} Pa, theory {theory[5]:.0f} Pa, largest difference {worst * 100:.2f} % (< 1 %))")
sys.exit(not ok)

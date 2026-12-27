#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
#
# WP 3.7i: tools/density_check.py, the look for material packed in without pressure
# (decisions 0187, 0188), on made-up fields, written as text and in binary. No OpenFOAM needed.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

python3 - "$work" "$root" <<'PY'
import math
import os
import struct
import subprocess
import sys

work, root = sys.argv[1:]
K = 1e6 / 3 / (1 - 2 * 0.3)


def case(name, cells, binary):
    """cells: rows of alpha, density over rho0, pressure, tr epsP"""
    c = f"{work}/{name}"
    os.makedirs(f"{c}/constant"); os.makedirs(f"{c}/0.1")
    open(f"{c}/constant/materialProperties", "w").write("rho 1000;\nE 1e6;\nnu 0.3;\n")
    n = len(cells)
    def put(field, kind, rows):
        if binary:
            v = [float(x) for r in rows for x in r.strip("()").split()]
            head = 'FoamFile { version 2.0;\n format binary;\n arch "LSB;label=32;scalar=64"; }\n' \
                f"dimensions [];\ninternalField nonuniform List<{kind}> \n{n}\n("
            open(f"{c}/0.1/{field}", "wb").write(
                head.encode() + struct.pack(f"<{len(v)}d", *v) + b")\n;\nboundaryField {}\n")
            return
        open(f"{c}/0.1/{field}", "w").write(
            f"dimensions [];\ninternalField nonuniform List<{kind}>\n{n}\n(\n" + "\n".join(rows) + "\n)\n;\n")
    put("alpha", "scalar", [f"{a}" for a, *_ in cells])
    put("rho", "scalar", [f"{1000 * a * r!r}" for a, r, *_ in cells])
    put("sigma", "symmTensor", [f"({-p!r} 5 0 {-p!r} 0 {-p!r})" for *_, p, _ in cells])
    put("epsP", "symmTensor", [f"({e / 3!r} 0 0 {e / 3!r} 0 {e / 3!r})" for *_, e in cells])
    r = subprocess.run([sys.executable, f"{root}/tools/density_check.py", c], capture_output=True, text=True)
    return r.returncode, (r.stdout.strip() or r.stderr.strip()).splitlines()[-1]


squeezed = (1.0, math.exp(5e4 / K), 5e4, 0.0)      # dense because it is under pressure
compacted = (1.0, math.exp(0.05), 0.0, -0.05)      # compacted for good
loosened = (1.0, 0.97, 0.0, 0.031)                 # dilated
half = (0.5, 1.3, 0.0, 0.0)                        # partly filled: not judged
packed = (1.0, 1.08, 0.0, 0.0)                     # 8 % too much, no pressure

ok = True
for name, cells, code, text in (("good", [squeezed, compacted, loosened, half], 0, "0.00 %: fine"),
                                ("bad", [squeezed, packed, half], 1, "8.00 %: look closer")):
    for binary in (False, True):
        rc, last = case(name + ("-binary" if binary else ""), cells, binary)
        good = rc == code and last.endswith(text)
        ok &= good
        print(f"  {name}, {'binary' if binary else 'text'}: {last} (exit {rc}): {'PASS' if good else 'FAIL'}")
print("Density check:", "ALL PASS" if ok else "FAILED")
sys.exit(0 if ok else 1)
PY

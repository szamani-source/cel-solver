#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
"""Is every cell as dense as its pressure says? A quick look for hidden faults in a finished run.

    python3 tools/density_check.py CASE [LIMIT]        LIMIT in per cent, default 1

In a cell full of material the density follows from the mean stress: rho = rho0 exp(p/K), less what the material has
loosened and more what it has compacted plastically (tr epsP). Material that is denser than that was packed in without
pressure. For each write the script prints the largest surplus, the largest lack, and how many full cells have a
surplus beyond LIMIT. A lack of a few per cent at a loose surface is normal; a surplus above 1 % is a reason to look
closer (decisions 0180, 0181, 0187, 0188). Reads the fields (ASCII or binary) of a serial or reconstructed case;
thermal expansion is not taken into account."""
import os
import re
import sys

import numpy as np


def field(path):
    """internalField of an ASCII or binary field as an array (a single row if uniform)"""
    raw = open(path, "rb").read()
    s = raw.decode("latin-1")               # one character per byte, so positions are the same in both
    m = re.search(r"internalField\s+uniform\s+\(?([^;)]*)", s)
    if m:
        return np.array(m.group(1).split(), float).reshape(1, -1)
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", s)
    if not m:
        sys.exit(f"{path}: no internalField that this script can read (compressed? writeCompression off)")
    if re.search(r"^\s*format\s+binary\s*;", s[:s.index("internalField")], re.M):
        width = {"scalar": 1, "vector": 3, "symmTensor": 6, "tensor": 9}[m.group(1)]
        single = "scalar=32" in s[:m.start()]
        return np.frombuffer(raw, "<f4" if single else "<f8", int(m.group(2)) * width, m.end()) \
            .reshape(-1, width).astype(float)
    body = s[m.end():s.index("\n)", m.end())]
    return np.array(re.sub(r"[()]", " ", body).split(), float).reshape(int(m.group(2)), -1)


def number(text, key, default=None):
    m = re.search(rf"^\s*{key}\s+([-+0-9.eE]+)\s*;", text, re.M)
    return float(m.group(1)) if m else default


def error(case, t, rho0, K):
    """Density of the full cells of write t beyond the range their stress and plastic strain explain (0 inside)"""
    f = {k: field(f"{case}/{t}/{k}") for k in ("rho", "sigma", "epsP")}
    # a case without a free surface has no alpha: every cell is full
    f["alpha"] = field(f"{case}/{t}/alpha") if os.path.exists(f"{case}/{t}/alpha") else np.ones((1, 1))
    n = max(len(v) for v in f.values())
    f = {k: np.broadcast_to(v, (n, v.shape[1])) for k, v in f.items()}
    tr = {k: f[k][:, 0] + f[k][:, 3] + f[k][:, 5] for k in ("sigma", "epsP")}
    r = f["rho"][:, 0] / rho0 / np.exp(-tr["sigma"] / 3 / K)
    d = np.maximum(r / np.exp(-np.minimum(tr["epsP"], 0)) - 1, 0) \
        + np.minimum(r / np.exp(-np.maximum(tr["epsP"], 0)) - 1, 0)
    return np.where(f["alpha"][:, 0] > 0.999, d, 0.0)


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    case, limit = sys.argv[1], float(sys.argv[2]) / 100 if len(sys.argv) > 2 else 0.01
    text = open(f"{case}/constant/materialProperties").read()
    rho0, E, nu = number(text, "rho"), number(text, "E"), number(text, "nu", 0.3)
    K = E / 3 / (1 - 2 * nu)
    times = sorted((d for d in os.listdir(case) if re.fullmatch(r"[0-9][0-9.eE+-]*", d) and float(d) > 0
                    and os.path.exists(f"{case}/{d}/epsP")), key=float)
    if not times:
        sys.exit(f"{case}: no writes with epsP (a run on several processors: reconstructPar first)")
    worst = 0.0
    print("   time   surplus %      lack %   full cells beyond the limit")
    for t in times:
        d = error(case, t, rho0, K)
        worst = max(worst, d.max())
        print(f"{t:>7} {100 * d.max():10.2f} {100 * min(d.min(), 0):11.2f} {int((d > limit).sum()):8d}")
    print(f"largest surplus {100 * worst:.2f} %: " + ("fine" if worst <= limit else "look closer"))
    sys.exit(0 if worst <= limit else 1)


if __name__ == "__main__":
    main()

# Author: Sia Zamani, first version 2026-11-30, celFoam 2.3.0 of 2026-12-26
"""WP TU.2: checks of the short runs of the validation-pack gas tutorials
(tests/test_gas_tutorials.sh [3]). Usage: python3 tutorial_checks.py WORK
"""
import math
import re
import sys

import numpy as np

R, P0, T = 287.05, 101325.0, 293.15
MU = 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)
RG = P0 / (R * T)


def internal(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", txt)
    if not m:
        return np.array([float(re.search(r"internalField\s+uniform\s+([^;]+);", txt).group(1))])
    return np.array(txt[m.end():].split(")")[0].split(), float)


def grad(path, patch):
    txt = open(path).read()
    blk = txt[txt.index(patch, txt.index("boundaryField")):]
    m = re.search(r"gradient\s+(?:uniform\s+([-+0-9.eE]+)|nonuniform\s+List<scalar>\s*\d+\s*\(([^)]*)\))", blk)
    return float(m.group(1)) if m.group(1) else float(np.mean(np.array(m.group(2).split(), float)))


def ergun_inlet(U, d, e, L):
    m = RG * U
    a = 150 * MU * (1 - e) ** 2 / (e ** 3 * d * d)
    b = 1.75 * (1 - e) / (e ** 3 * d)
    return math.sqrt(P0 ** 2 + 2 * R * T * (a * m + b * m * m) * L) - P0


def main(work):
    ok = True
    # Ergun bed: 10 x 60 cells, 0.3 m, 0.1 m/s
    c = f"{work}/ergunPackedBed/0.1"
    pin = float(np.mean(internal(f"{c}/p")[:10])) + grad(f"{c}/p", "bottom") * 0.005 / 2
    ref = ergun_inlet(0.1, 0.5e-3, 0.4, 0.3)
    e = pin / ref - 1
    ok &= abs(e) <= 0.01
    print(f"  ergunPackedBed: inlet {pin:.2f} Pa, Ergun {ref:.2f} Pa, {100 * e:+.3f} %")
    # Terzaghi column: 80 cells, degree at T = c t / H^2
    k = 0.4 ** 3 * 1e-8 / (150 * 0.36)
    M = 1e6 * 0.7 / (1.3 * 0.4)
    cv = k / (MU * (0.4 / P0 + 1 / M))
    p_i = 2000.0 * (1 / M) / (0.4 / P0 + 1 / M)
    Tn = cv * 0.72
    U = 1 - float(np.mean(internal(f"{work}/consolidatingColumn/0.72/p"))) / p_i
    Ut = 1 - sum(2 / ((2 * m + 1) * math.pi / 2) ** 2
                 * math.exp(-((2 * m + 1) * math.pi / 2) ** 2 * Tn) for m in range(200))
    e = U / Ut - 1
    ok &= abs(e) <= 0.03
    print(f"  consolidatingColumn: T = {Tn:.4f}, U {U:.4f}, Terzaghi {Ut:.4f}, {100 * e:+.2f} %")
    # Onset at 0.1 s: 8 x 40 cells of 2.5 mm, bed 20 rows, ramp to 0.048249 m/s over 0.28 s
    c = f"{work}/fluidisationOnset/0.1"
    pb = float(np.mean(internal(f"{c}/p")[:8])) + grad(f"{c}/p", "bottom") * 2.5e-3 / 2
    u = 0.048249359136650245 * 0.1 / 0.28
    em, d = 0.38, 2e-4
    ref = (150 * MU * (1 - em) ** 2 / (em ** 3 * d * d) * u
           + 1.75 * RG * (1 - em) / (em ** 3 * d) * u * u) * 0.05
    W = 1643 * 9.81 * 0.05
    e = pb / ref - 1
    ok &= abs(e) <= 0.05 and pb < W
    print(f"  fluidisationOnset at 0.1 s: floor {pb:.1f} Pa, Ergun {ref:.1f} Pa "
          f"({100 * e:+.2f} %), bed weight {W:.1f} Pa")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))

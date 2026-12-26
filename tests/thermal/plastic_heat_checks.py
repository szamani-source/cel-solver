#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
"""Heat of plastic work where the metal turns while it flows (decision 0189).

The tutorial heatedMetalPunch: a rigid punch is driven into a von Mises block.
Beside the punch edge the metal shears and turns. Whatever path a piece of
metal took, its plastic work per volume follows from its equivalent plastic
strain e alone, W = sigma_y e without hardening, so the temperature of every
cell can be checked by hand:

    rho c (T - T0) = beta sigma_y e

without conduction (k is set to nearly zero here), in every full cell and for
the whole block. The tutorial's hardening is left out because the term
H e^2/2 is not linear in e: where the remap mixes two pieces of metal, their
mean heat is then not the heat of their mean strain. Temperature is carried
with the slope limiter of the plastic strain (superbee), so both spread alike. The heat used to be taken from the change of the stored
plastic strain tensor over the whole step. That tensor is also turned with
the metal, so turning alone counted as work, often negative: the hottest
cell beside the punch edge stayed almost cold.

Usage: plastic_heat_checks.py WORKDIR
"""
import os
import shutil
import subprocess
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "tools"))
from density_check import field                                  # noqa: E402

SIGMA_Y, RHO, C, BETA, T0 = 1e8, 2700.0, 900.0, 0.9, 293.15
END = 0.0004
TOTAL, CELL = 0.005, 0.01       # limits: whole block, each strained cell


def main():
    work = os.path.abspath(sys.argv[1])
    case = os.path.join(work, "punch")
    shutil.rmtree(case, ignore_errors=True)
    source = os.path.join(ROOT, "tutorials", "solidFluidThermal",
                          "heatedMetalPunch", "celSetup.yaml")
    with open(source) as f:
        text = f.read()
    for old, new in (("  k: 200 ", "  k: 1e-6 "), ("  H: 1e8 ", "  H: 0 "),
                     ("  endTime: 0.00075 ", "  endTime: %g " % END),
                     ("  writeInterval: 0.00005 ",
                      "  writeInterval: %g " % END)):
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    with open(os.path.join(work, "punch.yaml"), "w") as f:
        f.write(text)
    subprocess.run([sys.executable, os.path.join(ROOT, "tools", "celSetup"),
                    "punch.yaml", case], cwd=work, check=True,
                   stdout=subprocess.DEVNULL)
    thermal = os.path.join(case, "constant", "thermalProperties")
    with open(thermal) as f:
        text = f.read()
    assert text.count(" MC;") == 1
    with open(thermal, "w") as f:
        f.write(text.replace(" MC;", " superbee;"))
    with open(os.path.join(case, "log.celFoam"), "w") as log:
        subprocess.run(["celFoam"], cwd=case, stdout=log, stderr=log,
                       check=True)

    a, T, e = (field(os.path.join(case, "%g" % END, k))[:, 0]
               for k in ("alpha", "T", "epsPEq"))
    heat = T - T0
    hand = BETA * SIGMA_Y * e / (RHO * C)
    total = (heat * a).sum() / (hand * a).sum() - 1
    strained = (a > 0.999) & (e > 0.1)
    off = np.where(strained, np.abs(heat / np.maximum(hand, 1e-30) - 1), 0)
    worst, hot = off.argmax(), np.where(a > 0.999, e, 0).argmax()
    print("%d cells strained by more than 0.1; most strained: %.2f, %.2f K "
          "(by hand %.2f K)" % (strained.sum(), e[hot], heat[hot], hand[hot]))
    checks = (
        ("heat of the whole block", abs(total), TOTAL),
        ("worst strained cell (%.2f K, by hand %.2f K)"
         % (heat[worst], hand[worst]), off[worst], CELL),
    )
    ok = strained.sum() >= 20
    for name, value, limit in checks:
        good = value < limit
        ok = ok and good
        print("  %-48s off by %.3f %% (limit %g %%)  %s"
              % (name, 100 * value, 100 * limit, "PASS" if good else "FAIL"))
    print("ALL PASS" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""WP SC.24, decision 0234: the last bit of void in a cell decides nothing.

A bed of dry sand in a hopper with leaning cells (that of tests/test_air_impeded.sh,
without gas) gets its weight at once. Four runs, equal but for the void that every cell
of the bed has at the start: none, 1e-11, 1e-10 and 5e-10 of the cell. While the bed
settles the cells close it.

1. The stress of the bed changes by no more than the void asks for: 1e8 Pa times the
   void at every time written (the void times the P-wave modulus is 1.3e6 Pa times the void).
   Up to 2.4.0 it changed by 0.15 to 0.25 Pa for each of the three: a cell with any void
   above 1e-12 strained by other rules than a full one, and the last digit of the fill
   decided when a cell went from one to the other.
2. The mass stays as it is to 1e-12.

    python3 last_void_checks.py WORKDIR
"""
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "gas"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import hopper_gas_cases as hc  # noqa: E402
import pore_cases as pc  # noqa: E402

VOIDS = (0.0, 1e-11, 1e-10, 5e-10)
END, WRITE = 0.004, 0.001
PER_VOID = 1e8          # [Pa]


def main(work):
    runs, n = [], 0
    for v in VOIDS:
        p = f"{work}/void{v:g}"
        n = hc.make_hopper(p, d=1e-3, end=END, write_interval=WRITE, gas=False, rules=False)
        f = f"{p}/system/setFieldsDict"
        with open(f) as h:
            txt = h.read()
        if "alpha 1 " not in txt:
            sys.exit("FAIL  setFieldsDict has no fill to change")
        with open(f, "w") as h:
            h.write(txt.replace("alpha 1 ", f"alpha {1 - v!r} "))
        runs.append(p)
    with ThreadPoolExecutor(min(4, os.cpu_count() or 1)) as ex:
        list(ex.map(lambda p: pc.run(p, set_fields=True), runs))
    ok = True
    times = pc.times(runs[0])
    full = {t: pc.field(runs[0], t, "sigma", n) for t in times}
    load = np.abs(full[times[-1]]).max()
    for v, p in zip(VOIDS[1:], runs[1:]):
        most = max(np.abs(pc.field(p, t, "sigma", n) - full[t]).max() for t in times)
        good = len(times) == 4 and load > 1000 and most <= PER_VOID * v
        ok = ok and good
        print(f"{'PASS' if good else 'FAIL'}  void {v:g} of each cell: the stress changes by "
              f"{most:.1e} Pa of {load:.0f} (limit {PER_VOID * v:.0e})")
    for v, p in zip(VOIDS, runs):
        with open(f"{p}/log.celFoam") as h:
            m = [float(x) for x in re.findall(r"^Total mass\s*=\s*(\S+)", h.read(), re.M)]
        drift = max(abs(x / m[0] - 1) for x in m)
        good = drift <= 1e-12
        ok = ok and good
        print(f"{'PASS' if good else 'FAIL'}  void {v:g}: the mass changes by {drift:.1e} (limit 1e-12)")
    print("PASS: the last void of a cell decides nothing" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))

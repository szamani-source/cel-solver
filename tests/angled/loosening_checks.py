# Author: Sia Zamani, first version 2027-01-02, celFoam 2.4.0 of 2026-12-31
"""WP SC.26, decision 0236: granular material gets a little looser before it separates (loosening).

The bed of tests/angled/last_void_checks.py, dry sand in a hopper with leaning cells, gets its weight at once
and settles for 4 ms. At the start every cell of the bed holds the same void.

1. 0.5 % of void, loosening 0.01: the bed carries its weight like a full one. The largest stress at each time
   written is within 2 % of that of a bed without void.
2. The same bed without the setting carries less than half of that after 1 ms: every cell first closes its gap.
   This shows that check 1 can fail.
3. 3 % of void is more than the setting covers: as long as no cell has closed its void to 1 %, here for 3 ms,
   loosening 0.01 changes no stress by more than rounding, 1e-9 of the load.
4. The mass stays as it is to 1e-12, and no full cell is looser than 1 % below the density as placed.
5. Two processors give the stress of one to 1e-9 of the load.

    python3 loosening_checks.py WORKDIR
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

END, WRITE = 0.004, 0.001
LOOSE = 0.01


def make(path, void, loose, procs=1):
    n = hc.make_hopper(path, d=1e-3, end=END, write_interval=WRITE, gas=False, rules=False,
                       decomp=(procs, 1, 1))
    f = f"{path}/system/setFieldsDict"
    with open(f) as h:
        txt = h.read()
    if "alpha 1 " not in txt:
        sys.exit("FAIL  setFieldsDict has no fill to change")
    with open(f, "w") as h:
        h.write(txt.replace("alpha 1 ", f"alpha {1 - void!r} "))
    if loose:
        with open(f"{path}/constant/materialProperties", "a") as h:
            h.write(f"\nloosening {loose};\n")
    return n


def main(work):
    cases = {"full": (0.0, 0), "loosened": (0.005, LOOSE), "gaps": (0.005, 0),
             "wide": (0.03, 0), "wideSet": (0.03, LOOSE), "loosened2": (0.005, LOOSE, 2)}
    n = {k: make(f"{work}/{k}", *v) for k, v in cases.items()}["full"]
    with ThreadPoolExecutor(min(4, os.cpu_count() or 1)) as ex:
        list(ex.map(lambda k: pc.run(f"{work}/{k}", cases[k][2] if len(cases[k]) > 2 else 1,
                                     set_fields=True), cases))
    times = pc.times(f"{work}/full")
    sig = {k: [pc.field(f"{work}/{k}", t, "sigma", n) for t in times] for k in cases}
    top = {k: np.array([np.abs(s).max() for s in sig[k]]) for k in cases}
    load = top["full"][-1]
    ok = []

    def report(good, text):
        ok.append(bool(good))
        print(f"{'PASS' if good else 'FAIL'}  {text}")

    dev = np.abs(top["loosened"] / top["full"] - 1).max()
    report(len(times) == 4 and load > 1000 and dev <= 0.02,
           f"0.5 % of void, loosening {LOOSE:g}: largest stress within {100 * dev:.2f} % of the full bed's, "
           f"{load:.0f} Pa (limit 2 %)")
    part = top["gaps"][0] / top["full"][0]
    report(part < 0.5, f"without the setting {100 * part:.0f} % of it after {times[0]} s (less than 50 %)")
    wide = []
    for t, a, b in zip(times, sig["wide"], sig["wideSet"]):
        fill = pc.field(f"{work}/wide", t, "alpha", n)
        if fill[fill > 0.5].max() < 1 - LOOSE:
            wide.append(np.abs(a - b).max())
    report(len(wide) >= 3 and max(wide) <= 1e-9 * load,
           f"3 % of void, {len(wide)} times with more than {100 * LOOSE:g} % left in every cell: the setting changes "
           f"the stress by {max(wide, default=np.nan):.1e} Pa (limit {1e-9 * load:.0e})")
    for k in cases:
        with open(f"{work}/{k}/log.celFoam") as h:
            m = [float(x) for x in re.findall(r"^Total mass\s*=\s*(\S+)", h.read(), re.M)]
        drift = max(abs(x / m[0] - 1) for x in m)
        report(drift <= 1e-12, f"{k}: the mass changes by {drift:.1e} (limit 1e-12)")
    a, rho = (pc.field(f"{work}/loosened", times[-1], f, n) for f in ("alpha", "rho"))
    low = rho[a >= 1].min() / pc.field(f"{work}/full", times[-1], "rho", n)[a >= 1].max()
    report((a >= 1).any() and low >= 1 - LOOSE - 1e-6,
           f"the loosest full cell has {100 * low:.2f} % of the density as placed (at least {100 - 100 * LOOSE:g} %)")
    pair = max(np.abs(a - b).max() for a, b in zip(sig["loosened"], sig["loosened2"]))
    report(pair <= 1e-9 * load, f"1 against 2 processors: {pair:.1e} Pa (limit {1e-9 * load:.0e})")
    print("PASS: material loosens before it separates" if all(ok) else "FAILED")
    return 0 if all(ok) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))

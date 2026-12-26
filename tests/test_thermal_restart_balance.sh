#!/bin/bash
# Author: Sia Zamani, first version 2026-11-30, celFoam 2.3.0 of 2026-12-26
#
# WP CS.1 (decision 0146): a stopped and continued temperature run keeps its
# energy bookkeeping. tutorials/solidFluidThermal/hotSiloDischarge (E 0.1 MPa,
# convective side walls, outlet open from 0.3 s) runs to 0.6 s in one go, and
# again to 0.4 s then continued to 0.6 s. Before the fix the continued run
# counted "Heat in" and "Heat carried in" from the restart and reported the
# restart's energy as the start. Checks at 0.6 s: Heat in, Heat carried in and
# the thermal energy of the two runs agree to 1e-13 relative, the start energy
# printed by the continued run is the first start's, and the energy balance
# of the continued run within 1e-12 of the thermal energy. The limits were 1e-9
# while the fields were written with the tutorial's 8 digits. About 1 minute.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

for c in one two
do
    cp -r "$root/tutorials/solidFluidThermal/hotSiloDischarge" "$work/$c"
    foamDictionary -entry writeInterval -set 0.1 "$work/$c/system/controlDict" > /dev/null
    # all digits: a restart continues exactly. With the tutorial's 8 digits the
    # rounding of the written fields grows in the flowing sand
    foamDictionary -entry writePrecision -set 17 "$work/$c/system/controlDict" > /dev/null
done
cd "$work/one"
foamDictionary -entry endTime -set 0.6 system/controlDict > /dev/null
./Allrun 0.1 > /dev/null 2>&1 || { tail -20 log.celFoam; echo "FAIL: Allrun (one go)"; exit 1; }
cd "$work/two"
foamDictionary -entry endTime -set 0.4 system/controlDict > /dev/null
./Allrun 0.1 > /dev/null 2>&1 || { tail -20 log.celFoam; echo "FAIL: Allrun (to 0.4 s)"; exit 1; }
foamDictionary -entry endTime -set 0.6 system/controlDict > /dev/null
foamDictionary -entry startFrom -set latestTime system/controlDict > /dev/null
celFoam > log.celFoam.continued 2>&1 || { tail -20 log.celFoam.continued; echo "FAIL: continued run"; exit 1; }

python3 - "$work" <<'PY'
import re, sys
w = sys.argv[1]
def last(log, key):
    return float(re.findall(rf"^{key}\s*=\s*(\S+)", log, re.M)[-1])
a = open(f"{w}/one/log.celFoam").read()
b = open(f"{w}/two/log.celFoam.continued").read()
first = open(f"{w}/two/log.celFoam").read()
ok = True
E = last(a, "Thermal energy")
for key in ("Heat in", "Heat carried in", "Thermal energy"):
    x, y = last(a, key), last(b, key)
    err = abs(x - y) / E
    print(f"{key:16s} one go {x:.12e}  continued {y:.12e}  ({err:.1e} of E)")
    ok &= err < 1e-13
s0 = float(re.search(r"^Thermal energy at start\s*=\s*(\S+)", first, re.M).group(1))
s1 = float(re.search(r"^Thermal energy at start\s*=\s*(\S+)", b, re.M).group(1))
print(f"start energy: first run {s0:.12e}, continued run {s1:.12e}")
print("start energy rel. diff", abs(s0 - s1) / s0, "; restart state read:", "restart state read from" in b)
ok &= abs(s0 - s1) <= 1e-14 * s0
ok &= "restart state read from" in b
bal = abs(last(b, "Energy balance")) / E
print(f"energy balance of the continued run {bal:.1e} of E (limit 1e-12)")
ok &= bal < 1e-12
print("test_thermal_restart_balance: " + ("PASS" if ok else "FAIL"))
sys.exit(0 if ok else 1)
PY

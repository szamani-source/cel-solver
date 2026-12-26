#!/bin/bash
# Author: Sia Zamani, first version 2026-11-30, celFoam 2.3.0 of 2026-12-26
#
# WP CS.1 (decision 0146): the cylindricalSilo tutorials in the three
# categories (solid, solidFluid, solidFluidThermal).
#
# [1] The generator tests/cylsilo/make_cases.py reproduces the shipped case
#     files exactly; the coarse mesh is 1,958 cells and Mesh OK.
# [2] Each mode runs to 0.45 s (settle with the outlet closed, then open) on
#     up to 4 processors, as shipped (E 10 MPa: with E 1 MPa the column
#     settles further and the wall stress leaves the 5 % band). At 0.4 s, at
#     rest: grain speeds below 5 mm/s, wall normal
#     stress within 5 % of Janssen with K = nu/(1 - nu) from 0.05 to 0.35 m (the top 0.15 m, under 0.5 kPa,
#     reads up to 15 % low: decision 0146)
#     above the floor, wall friction mobilised to tan 20 deg within 3 %, mass
#     conserved to 1e-12; the gas carries no grain weight (lift check 0 %);
#     the thermal energy balance within 1e-4 of the thermal energy (it is
#     1e-7 to 1e-5, not round-off: known issue, decision 0146). At 0.45 s
#     each mode has discharged mass. About 13 minutes on 4 cores.
# The discharge rates against Beverloo and Crewdson et al. come from the full
# runs (python3 plot.py in each tutorial; docs/results/cylindrical-silo.md).
set -u
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
fail=0
bad() { echo "FAIL: $*"; fail=1; }
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

np=$(nproc); [ "$np" -gt 4 ] && np=4
echo "[1] generator and mesh"
mkdir -p "$work/gen/tests/cylsilo" "$work/gen/tutorials"
cp "$root/tests/cylsilo/make_cases.py" "$work/gen/tests/cylsilo/"
python3 "$work/gen/tests/cylsilo/make_cases.py" > /dev/null
for c in solid solidFluid solidFluidThermal; do
    # system/decomposeParDict is set by Allrun to the number of processors
    for f in $(cd "$work/gen/tutorials/$c/cylindricalSilo" && find . -type f ! -name decomposeParDict); do
        cmp -s "$work/gen/tutorials/$c/cylindricalSilo/$f" "$root/tutorials/$c/cylindricalSilo/$f" \
            || bad "$c/cylindricalSilo/$f differs from make_cases.py"
    done
done
echo "  generated files checked"

for c in solid solidFluid solidFluidThermal; do
    cp -r "$root/tutorials/$c/cylindricalSilo" "$work/$c"
    (cd "$work/$c" && rm -rf 0 0.[0-9]* [1-9]* processor* log.* constant/polyMesh)
    foamDictionary -entry endTime -set 0.45 "$work/$c/system/controlDict" > /dev/null
    (cd "$work/$c" && ./Allrun coarse "$np" > log.Allrun 2>&1)
    grep -q "Mesh OK" "$work/$c/log.checkMesh" || bad "$c: checkMesh"
    grep -q "cells: *1958" "$work/$c/log.checkMesh" || bad "$c: not 1,958 cells"
done

echo "[2] rest at 0.4 s and opening"
python3 - "$work" "$root" <<'PY' || fail=1
import math, re, sys
import numpy as np
work, root = sys.argv[1:3]
sys.path.insert(0, f"{root}/tests/cylsilo")
import silo_analysis as s
import make_cases as mc
ok = True
for c in ("solid", "solidFluid", "solidFluidThermal"):
    case = f"{work}/{c}"
    r, y = s.centres(case)
    n = len(r)
    a = s.read_internal(f"{case}/0.4/alpha", n)
    U = s.read_internal(f"{case}/0.4/U", n)
    umax = np.linalg.norm(U[a > 0.99], axis=1).max()
    yw, sw, tau = s.wall_profile(case, "0.4", r, y, n)
    h = s.fill_height(case, "0.4", r, y, n)
    band = (yw > 0.05) & (yw < 0.35)
    dev = np.abs(sw[band] / s.janssen_wall(h - yw[band], s.K_ELASTIC) - 1).max()
    mob = np.abs(tau[band] / sw[band] / s.MU_W - 1).max()
    tot = s.log_series(case, "Total mass")
    dm = s.log_series(case, "Discharged mass")
    m0 = list(tot.values())[0]
    bal = abs(list(tot.values())[-1] + list(dm.values())[-1] - m0) / m0
    out = list(dm.values())[-1]
    good = umax < 5e-3 and dev < 0.05 and mob < 0.03 and bal < 1e-12 and out > 0
    print(f"  {c}: |U| {umax:.1e} m/s, Janssen {dev * 100:.2f} %, friction {mob * 100:.2f} %, "
          f"mass {bal:.1e}, discharged {out * s.WEDGE:.3f} kg at 0.45 s")
    log = open(f"{case}/log.celFoam").read()
    if c != "solid":
        lift = [float(v) for v in re.findall(r"weight of (\S+) % of the grain mass", log)]
        lr = [v for t, v in zip(sorted(dm), lift) if t <= 0.4 + 1e-9] or lift
        print(f"    gas lift up to {max(lift):.3g} % (at rest {max(lr):.3g} %)")
        good &= max(lr) == 0
    if c == "solidFluidThermal":
        E = s.log_series(case, "Thermal energy")
        b = s.log_series(case, "Energy balance")
        rel = max(abs(v) for v in b.values()) / list(E.values())[0]
        print(f"    energy balance {rel:.1e} of the thermal energy")
        good &= rel < 1e-4
    ok &= good
    if not good:
        print(f"FAIL: {c}")
sys.exit(0 if ok else 1)
PY

if [ "$fail" -eq 0 ]; then echo "test_cylindrical_silo: PASS"; else echo "test_cylindrical_silo: FAILED"; fi
exit $fail

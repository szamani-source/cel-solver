#!/bin/bash
# Author: Sia Zamani, first version 2026-12-30, celFoam 2.4.0 of 2026-12-31
#
# WP SC.20 (decision 0211): beside a sloping STL wall every cell is as dense as
# its pressure says while the material flows. tutorials/solid/stlHopper with
# soft material (0.1 MPa, where a fault shows best) to 0.5 s, 0.2 s after the
# outlet opens: density of every full cell within 0.5 % of its pressure and
# plastic strain (0.2 % found; 1.0 % too dense and 1.8 % too light before).
# Serial and on two processors. About 40 seconds.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

rm -rf "$work/one" "$work/two"
cp -r "$root/tutorials/solid/stlHopper" "$work/one"
foamDictionary -entry endTime -set 0.5 "$work/one/system/controlDict" > /dev/null 2>&1
cp -r "$work/one" "$work/two"
(cd "$work/one" && ./Allrun 0.1 > log.all 2>&1) &
(
    cd "$work/two"
    cat > system/decomposeParDict <<'D'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
coeffs { n (2 1 1); }
D
    cp -r 0.orig 0
    sed -i "s/^\(E  *\)[^;]*;/\10.1e6;/" constant/materialProperties
    { blockMesh; setFields; decomposePar; mpirun -np 2 --oversubscribe celFoam -parallel; reconstructPar; } > log.all 2>&1
) &
wait

python3 - "$root/tools" "$work/one" "$work/two" <<'PY'
import os
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import density_check as dc  # noqa: E402

LIMIT = 0.5     # per cent
text = open(f"{sys.argv[2]}/constant/materialProperties").read()
rho0, E, nu = (dc.number(text, k) for k in ("rho", "E", "nu"))
K = E / (3 * (1 - 2 * nu))
ok, last = True, []
for case, name in zip(sys.argv[2:], ("one processor", "two processors")):
    times = sorted((t for t in os.listdir(case) if t.replace(".", "", 1).isdigit()
                    and float(t) > 0 and os.path.exists(f"{case}/{t}/epsP")), key=float)
    if not times or float(times[-1]) < 0.5:
        sys.exit(f"FAIL: {case} did not reach 0.5 s, see log.all there")
    e = 100 * np.array([[f(dc.error(case, t, rho0, K)) for f in (np.max, np.min)] for t in times])
    good = e[:, 0].max() < LIMIT and -e[:, 1].min() < LIMIT
    ok &= good
    print(f"  {name}: at most {e[:, 0].max():.2f} % too dense and {-e[:, 1].min():.2f} % too light in "
          f"{len(times)} writes (limit {LIMIT} %): {'PASS' if good else 'FAIL'}")
print("test_wall_density: " + ("PASS" if ok else "FAIL"))
sys.exit(0 if ok else 1)
PY

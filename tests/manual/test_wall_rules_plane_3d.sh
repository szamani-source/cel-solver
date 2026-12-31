#!/bin/bash
# Author: Sia Zamani, first version 2026-12-28, celFoam 2.4.0 of 2026-12-31
#
#
# WP SC.18 (manual): the wall rules of decisions 0167 and 0168 hold in flowing
# plane and 3D hoppers (decision 0203). The small silo of
# test_cut_wall_alignment.sh settles and discharges for 0.1 s
#   plane:   with four walls (mesh boundary, STL on a mesh line, 2 mm and 10 mm
#            inside) on a plane mesh, the checks of test_cut_wall_alignment.sh;
#   quarter: as a 3D quarter on cubic cells cut by an STL cylinder, against the
#            axisymmetric wedge on the same cells.
# About 40 minutes (plane) and 1 to 2 hours (quarter) on four processors.
#   tests/manual/test_wall_rules_plane_3d.sh [plane|quarter|all] [cell size]
#   CEL_WORK=/tmp/sc18 tests/manual/test_wall_rules_plane_3d.sh    # keep the cases, resume
set -eu
root="$(cd "$(dirname "$0")/../.." && pwd)"
which="${1:-all}"
shift || true
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }
wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }
for w in plane quarter; do
    [ "$which" = all ] || [ "$which" = "$w" ] || continue
    python3 "$root/tests/alignment/plane_3d_checks.py" "$work/$w" "$w" "$@"
done
echo "PASS: the wall rules hold in flowing plane and 3D hoppers"

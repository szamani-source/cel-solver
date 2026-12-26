#!/bin/bash
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
#
# WP SC.14 (manual): the wall stress of an STL wall does not depend on where the
# wall cuts the mesh (decisions 0167, 0168). A small silo settles and discharges for
# 0.1 s with the wall as a mesh boundary and as an STL wall on a mesh line, 2 mm and
# 10 mm inside it. About 40 minutes on four processors.
#   tests/manual/test_cut_wall_alignment.sh
#   CEL_WORK=/tmp/alignment tests/manual/test_cut_wall_alignment.sh     # keep the cases
set -eu
root="$(cd "$(dirname "$0")/../.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }
wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }
python3 "$root/tests/alignment/cut_wall_checks.py" "$work" "$@"
echo "PASS: wall stress of an STL wall is the same wherever it cuts the mesh"

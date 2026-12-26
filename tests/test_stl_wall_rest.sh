#!/bin/bash
# Author: Sia Zamani, first version 2026-11-29, celFoam 2.3.0 of 2026-12-26
#
# Decision 0142: STL walls on the axisymmetric wedge take the stress at the
# wall, like mesh-patch walls. A flat-bottom cylindrical silo at rest with STL
# walls (on a mesh line and a quarter cell off it) against the same silo with
# mesh-patch walls. Decision 0143: one wall face per surface direction in a
# corner cell (floor row stress ratio). About 15 minutes on 4 cores.
#
# Builds the test driver celVoidCheck and runs tests/stlrest/stl_rest_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/stlrest/stl_rest_checks.py" "$work" "$@"

#!/bin/bash
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
#
#
# WP SC.21 (decision 0222): the stress along the faces is exchanged next to the axis of a wedge
# mesh as in the rest of the mesh, so that the axis column does not drift away from its neighbour.
#
# Builds the test driver tests/void/voidCheck (celVoidCheck) and runs
# tests/axis/axis_checks.py (a few seconds).
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/axis/axis_checks.py" "$work" "$@"

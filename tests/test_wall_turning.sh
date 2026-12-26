#!/bin/bash
# Author: Sia Zamani, first version 2026-12-22, celFoam 2.3.0 of 2026-12-26
#
# Decision 0158: material that slides along a rounded or inclined wall, as a
# rigid turning, gets no false strain in the wall cells (mesh-patch and STL
# walls, 12 mm and 4 mm silo mesh). Seconds per case.
#
# Builds the test driver celVoidCheck and runs tests/turning/turning_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/turning/turning_checks.py" "$work" "$@"

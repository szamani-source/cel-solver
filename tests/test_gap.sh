#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
#
# WP 3.7i: cells with a little void (decision 0187). A cell squeezed along two
# axes closes its one void once, so its density stays the one its pressure
# explains; and material is not sheared by a wall or another block that slides
# past it across a gap.
#
# Builds the test driver tests/void/voidCheck (celVoidCheck) and runs
# tests/void/gap_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/void/gap_checks.py" "$work" "$@"

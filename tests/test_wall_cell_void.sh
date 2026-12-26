#!/bin/bash
# Author: Sia Zamani, first version 2026-12-24, celFoam 2.3.0 of 2026-12-26
#
# WP SC.13, decision 0166: cut cells at an STL cone wall that are much taller than
# wide carry their load. The wall stress extrapolation took a wrong width for such
# cells; four of them on the cone of a 1 mm silo mesh lost half their material at
# rest, and a first remedy left them at nine times the pressure of their neighbours.
# About 4 minutes on 4 processors.
#
# Builds the test driver celVoidCheck and runs tests/wallvoid/wall_void_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/wallvoid/wall_void_checks.py" "$work" "$@"

#!/bin/bash
# Author: Sia Zamani, first version 2026-11-18, celFoam 2.3.0 of 2026-12-26
#
# WP 3.7a: a solid inlet (materialProperties inlets, decision 0060) feeds
# fresh material into an empty box: closed before its start time, exact mass
# rate while open, the material lands at the inlet density and comes to rest as a heap.
#
# Builds the test driver tests/void/voidCheck (celVoidCheck) and runs
# tests/inlet/inlet_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/inlet/inlet_checks.py" "$work" "$@"

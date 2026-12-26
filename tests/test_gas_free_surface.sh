#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
#
# WP F.11: pore gas at a free surface (decision 0176).
# tests/gas/free_surface_checks.py: a bed whose surface row is partly filled
# against Ergun's law, the weight its grains carry, sand falling freely out of a
# tube without suction, two layers on graded cells, 2 processors, gas mass.
# About 10 seconds.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/gas/free_surface_checks.py" "$work"
echo "test_gas_free_surface: PASS"

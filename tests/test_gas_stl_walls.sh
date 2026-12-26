#!/bin/bash
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
#
# WP F.10: pore gas beside STL walls (decision 0175).
# tests/gas/wall_gas_checks.py: a packed channel between two STL walls on
# straight and leaning cells against Ergun's law, still air around an STL
# block, and both on 2 processors. About 15 seconds.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/gas/wall_gas_checks.py" "$work"
echo "test_gas_stl_walls: PASS"

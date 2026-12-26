#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
#
# Decision 0190: the same case on a mesh turned by 30 degrees gives the same
# result: a discharging tank, STL walls, gas in the pores, a moving body with
# heat. About half a minute.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/angled/turned_mesh_checks.py" "$work"

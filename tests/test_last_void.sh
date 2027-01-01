#!/bin/bash
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
#
#
# WP SC.24: the last void of a cell decides nothing (decision 0234).
#
# A bed in a hopper with leaning cells settles, once full and three times with 1e-11 to 5e-10 of void in every
# cell: the stress changes by no more than the void asks for. Up to 2.4.0 it jumped by 0.15 to 0.25 Pa however
# small the void was, and runs on one and two processors could drift apart. tests/angled/last_void_checks.py.
# A few seconds.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/angled/last_void_checks.py" "$work"

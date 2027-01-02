#!/bin/bash
# Author: Sia Zamani, first version 2027-01-02, celFoam 2.4.0 of 2026-12-31
#
#
# WP SC.26: the stress in the hopper of a tall silo swings half as much with `loosening 0.01; slowFlowMin 0.1;`
# (decision 0236). Two pairs of runs of a round silo 12 m high on 984 cells. tests/alignment/hopper_swings.py.
# About 12 minutes on 4 cores.
set -eu
root="$(cd "$(dirname "$0")/../.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/alignment/hopper_swings.py" "$work"

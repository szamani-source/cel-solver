#!/bin/bash
# Author: Sia Zamani, first version 2026-12-24, celFoam 2.3.0 of 2026-12-26
#
# WP SC.12 (manual): the wall layer at a rounded cylinder-hopper transition follows
# from the force balance and from the wall friction (decision 0165). A small silo
# with the 50 mm rounding settles and discharges for 0.03 s with wall friction 0.2
# and 0.45. About 25 minutes on two processors.
#   tests/manual/test_rounding_layer.sh
#   CEL_WORK=/tmp/rounding tests/manual/test_rounding_layer.sh     # keep the cases
set -eu
root="$(cd "$(dirname "$0")/../.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }
wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }
python3 "$root/tests/rounding/rounding_layer_checks.py" "$work" "$@"

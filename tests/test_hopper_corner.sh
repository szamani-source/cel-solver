#!/bin/bash
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
#
# WP SC.17: an STL wall cell gets two wall faces at a corner of a wall and a floor, not
# where a cylinder meets a hopper (decision 0170). Under a minute.
#   tests/test_hopper_corner.sh
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }
wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }
python3 "$root/tests/alignment/hopper_corner_checks.py" "$work"
echo "PASS: two wall faces only at steep corners of an STL wall"

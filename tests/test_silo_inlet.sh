#!/bin/bash
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
#
# WP 3.7c, 3.7d (decisions 0172, 0173): filling a silo through a solid inlet
# while the outlet is closed. A thin stream falls freely and lands at the
# density of the feed. Fed material falls freely and heaps up as without the
# settling damping, a choke feed (maxPressure) stops on a full silo, the log
# warns of an inlet that presses on a full silo or reaches past an STL wall,
# and the setup tool writes an inlet by diameter and kg/s.
#
# Needs celFoam and the test driver tests/void/voidCheck (celVoidCheck);
# runs tests/inlet/silo_inlet_checks.py (about 90 s).
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }
command -v celFoam > /dev/null || { echo "FAIL: celFoam not built (run ./Allwmake)"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/inlet/silo_inlet_checks.py" "$work" "$@"

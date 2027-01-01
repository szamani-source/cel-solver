#!/bin/bash
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
#
#
# WP SC.22: the share of a shear jump that a face may take (shearCap, decision 0225).
#
# Builds tests/eulerian/shearShareCheck and runs it, with the trap for divisions by zero set:
#   1. the share is the largest that keeps the shear of the face within its limit (100,000 random faces)
#   2. a face that yields and carries next to no shear (down to 5e-324 Pa) takes nothing of the jump.
#      Up to 2.4.0 this was 0/0 and stopped the solver ("sigFpe", found on the Couto silo with
#      Drucker-Prager and flowImpedance)
#   3. the share found by iteration (normal jump, and shear in 3D) is the one of 60 halvings, in fewer than 10 calls
#      on average. Up to 2.4.0 it took 20 halvings
#   4. a face that lies on its limit with the whole jump, but for the last digit, keeps it to 1e-13 (decision 0230).
#      Up to 2.4.0 it lost 1e-6 of it
# Takes a few seconds after the build.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

log="$(mktemp)"
trap 'rm -f "$log"' EXIT
wmake "$root/tests/eulerian/shearShareCheck" > "$log" 2>&1 \
    || { tail -n 40 "$log"; exit 1; }
FOAM_SIGFPE=1 celShearShareCheck

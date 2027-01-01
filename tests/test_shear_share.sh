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
# Takes a few seconds after the build.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

log="$(mktemp)"
trap 'rm -f "$log"' EXIT
wmake "$root/tests/eulerian/shearShareCheck" > "$log" 2>&1 \
    || { tail -n 40 "$log"; exit 1; }
FOAM_SIGFPE=1 celShearShareCheck

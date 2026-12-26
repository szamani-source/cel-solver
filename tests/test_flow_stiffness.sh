#!/bin/bash
# Author: Sia Zamani, first version 2026-12-23, celFoam 2.3.0 of 2026-12-26
#
# Decision 0160: the discharge rate of a Drucker-Prager hopper hardly depends on
# the elastic stiffness with the slow-flow face solver (it fell by half before).
#
# Builds the test driver celVoidCheck and runs tests/flow/flow_stiffness_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/flow/flow_stiffness_checks.py" "$work" "$@"

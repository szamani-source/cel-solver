#!/bin/bash
# Author: Sia Zamani, first version 2026-12-23, celFoam 2.3.0 of 2026-12-26
#
# Decision 0163: with stressJumpVelocity 0.02 and stressJumpTime 100 only the lasting part of
# the stress-difference velocity is kept out of the strain, so elastic waves stay as stable and
# as accurate as in the default scheme: every check of test_lagrange_step.sh with the option on
# (without stressJumpTime four of them fail). The run must say that the option is on.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/lagrange/lagrangeStepCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

maxCo=$(sed -n 's/.*getOrDefault<scalar>("maxCo", \([0-9.]*\)).*/\1/p' \
    "$root/src/celEulerian/eulerianSolid/eulerianSolid.C")
[ -n "$maxCo" ] || { echo "FAIL: default maxCo not found in eulerianSolid.C"; exit 1; }

export CEL_LAGRANGE_EXTRA="
stressJumpVelocity 0.02;
stressJumpTime 100;
"
python3 "$root/tests/lagrange/run_checks.py" "$work" "$maxCo"
grep -q "Lasting stress-jump velocity cut to 0.02" "$work"/waveP0_100/log.driver \
    || { echo "FAIL: the option was not on"; exit 1; }

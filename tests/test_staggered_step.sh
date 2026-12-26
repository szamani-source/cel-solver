#!/bin/bash
# Author: Sia Zamani, first version 2026-12-22, celFoam 2.3.0 of 2026-12-26
#
# WP SC.3a (decision 0156): the staggered Lagrange step, lagrangeScheme staggered:
# node velocities and masses on the mesh points, one stress per cell, hourglass
# control, bulk viscosity, wall and wedge conditions on the nodes.
#
# Builds the drivers celLagrangeStepCheck and celVoidCheck and runs
# tests/staggered/staggered_checks.py: plane waves (order, speed, momentum),
# 2 and 4 processors against serial, and a wedge silo at rest with mesh-patch
# walls against the cell-centred scheme. About 12 minutes on 4 cores.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

for d in tests/lagrange/lagrangeStepCheck tests/void/voidCheck; do
    wmake "$root/$d" > "$work/log.wmake" 2>&1 || { tail -n 40 "$work/log.wmake"; exit 1; }
done

python3 "$root/tests/staggered/staggered_checks.py" "$work" "$@"

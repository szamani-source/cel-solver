#!/bin/bash
# Author: Sia Zamani, first version 2026-12-21, celFoam 2.4.0 of 2026-12-31
#
# WP SC.1 (decision 0155): face states on graded meshes sit where the face
# lies between the two cell centres. A column at rest in a wedge annulus
# graded 0.5 towards its frictional wall: the one-cell s_yy jump in the wall
# column falls below 14 Pa (about 20 Pa before), both without the stress
# exchange of decision 0168 and with the step of version 2.3.0
# (stressJumpVelocity 1): each of these later changes removes most of the jump
# by itself (decision 0206: 3 Pa are left without the option). With
# the default settings it stays below 5 Pa. A uniform mesh is bit-identical
# with the option on and off. About 4 minutes on 4 cores.
# Runs tests/gradedwall/graded_wall_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/gradedwall/graded_wall_checks.py" "$work" "$@"

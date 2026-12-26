#!/bin/bash
# Author: Sia Zamani, first version 2026-12-21, celFoam 2.3.0 of 2026-12-26
#
# WP SC.1 (decision 0155): face states on graded meshes sit where the face
# lies between the two cell centres. A column at rest in a wedge annulus
# graded 0.5 towards its frictional wall: the one-cell s_yy jump in the wall
# column falls below 14 Pa (about 20 Pa before), both without the stress
# exchange of decision 0168, which removes most of the jump by itself. With
# the default settings it stays below 5 Pa. A uniform mesh is bit-identical
# with the option on and off. About 4 minutes on 4 cores.
# Runs tests/gradedwall/graded_wall_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/gradedwall/graded_wall_checks.py" "$work" "$@"

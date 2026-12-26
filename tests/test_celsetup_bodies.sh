#!/bin/bash
# Author: Sia Zamani, first version 2026-12-03, celFoam 2.3.0 of 2026-12-26
#
# WP GT.4 (decision 0148): the footing body (adhesion, free with mass and
# inertia, deformable hex8) and the hopper wall adhesion are written to
# constant/rigidBodies; the free and deformable footings run (about 1 min).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/bodies_checks.py" "$work"

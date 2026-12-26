#!/bin/bash
# Author: Sia Zamani, first version 2026-11-23, celFoam 2.3.0 of 2026-12-26
#
# WP G.3: celSetup takes a user-provided mesh (.msh, polyMesh, a wedge),
# assigns boundary conditions to its patches, fills and runs it (about 40 s).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/usermesh_checks.py" "$work"

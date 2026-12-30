#!/bin/bash
# Author: Sia Zamani, first version 2026-12-30, celFoam 2.3.0 of 2026-12-28
#
# Decision 0206: the stress peak at the corner between cylinder and cone stays where it is
# while the silo is at rest, and agrees with an independent finite element model. About
# 5 minutes on two processors.
#   tests/test_corner_creep.sh
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"
[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }
command -v celFoam > /dev/null || { echo "FAIL: celFoam not built"; exit 1; }
python3 "$root/tests/alignment/corner_creep_checks.py" "$work"
echo "PASS: the stress at a hopper corner does not creep"

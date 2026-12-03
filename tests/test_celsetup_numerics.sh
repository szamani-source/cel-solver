#!/bin/bash
# WP GT.2 (decision 0148): the Numerics tab entries (solver switches, remap
# limiters, gas schemes and linear solvers, fvSchemes, fvSolution) are written
# where celFoam reads them, only when changed; an edited case runs (about 30 s).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/numerics_checks.py" "$work"

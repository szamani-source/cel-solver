#!/bin/bash
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
#
#
# WP CAL.5a (decision 0220): virtual direct shear box and wall shear test. A coarse shear
# box at three normal loads gives the friction of the point driver's plane-strain
# prediction within 5 %; the wall shear test returns the input wall friction within 2 %;
# the setup-tool templates shearBox and wallShear write the cases.
# Runs tests/virtualshear/virtual_shear_checks.py (four runs side by side, about 3 min).
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/virtualshear/virtual_shear_checks.py" "$work"

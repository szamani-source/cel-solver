#!/bin/bash
# Author: Sia Zamani, first version 2026-12-03, celFoam 2.3.0 of 2026-12-26
#
# WP GT (Sia 2026-12-03): every tutorial and example opens in the setup GUI
# and its 3D view has the shape of its geometry (browser part when Node and
# Playwright are installed).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/view3d_checks.py" "$work"

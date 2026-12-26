#!/bin/bash
# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
#
# WP UI.3: a case type for every tutorial: the box template (packed beds,
# columns, channels, dam break, moving bed, footing) and the three-mode
# cylindrical silo: examples write, mesh, fill and run 50 steps (about 1 min).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/casetype_checks.py" "$work"

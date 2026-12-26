#!/bin/bash
# Author: Sia Zamani, first version 2026-11-17, celFoam 2.3.0 of 2026-12-26
#
# WP 4.0: cut-cell moving-wall Riemann coupling against penalty coupling in the 2D
# prototype (prototype/contact2d.py, decision 0042). About 30 s.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
python3 "$root/tests/contact/check_schemes.py"

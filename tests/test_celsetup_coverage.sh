#!/bin/bash
# Author: Sia Zamani, first version 2026-12-03, celFoam 2.3.0 of 2026-12-26
#
# WP GT.0 (decision 0148): every input key celFoam reads, and OpenFOAM's own case
# entries, can be set from the setup tool (seconds, no OpenFOAM needed).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
python3 "$root/tests/celsetup/coverage_checks.py" "$@"

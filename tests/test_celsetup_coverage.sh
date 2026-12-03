#!/bin/bash
# WP GT.0 (decision 0148): every input key celFoam reads, and OpenFOAM's own case
# entries, can be set from the setup tool (seconds, no OpenFOAM needed).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
python3 "$root/tests/celsetup/coverage_checks.py" "$@"

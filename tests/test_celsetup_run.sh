#!/bin/bash
# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
#
# WP UI.4: the run scripts celSetup writes: a killed run restarts from its last
# write, Allstop and Allrun continue, a cut-short write is set aside, two
# processors are reconstructed (about 1.5 min).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rc=$?; set +e; pkill -f "$work/" 2>/dev/null; sleep 1; rm -rf "$work" 2>/dev/null; exit $rc' EXIT
python3 "$root/tests/celsetup/run_checks.py" "$work"

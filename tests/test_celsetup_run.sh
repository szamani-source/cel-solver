#!/bin/bash
# WP UI.4: the run scripts celSetup writes: a killed run restarts from its last
# write, Allstop and Allrun continue, a cut-short write is set aside, two
# processors are reconstructed (about 1.5 min).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'pkill -f "$work" 2>/dev/null; rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/run_checks.py" "$work"

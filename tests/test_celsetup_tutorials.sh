#!/bin/bash
# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
#
# WP UI.8: every tutorial rebuilt from the setup GUI: open its input file,
# save the case, reopen (same settings), the tutorial's dictionaries match,
# Mesh OK and 20 steps (about 5 min).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rc=$?; set +e; rm -rf "$work"; exit $rc' EXIT
python3 "$root/tests/celsetup/tutorial_checks.py" "$work" "$@"

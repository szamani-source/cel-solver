#!/bin/bash
# WP UI.8: every tutorial rebuilt from the setup GUI: open its input file,
# save the case, reopen (same settings), the tutorial's dictionaries match,
# Mesh OK and 20 steps (about 5 min).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rc=$?; set +e; rm -rf "$work"; exit $rc' EXIT
python3 "$root/tests/celsetup/tutorial_checks.py" "$work" "$@"

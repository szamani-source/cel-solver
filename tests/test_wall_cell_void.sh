#!/bin/bash
# WP SC.13, decision 0166: a cell at an STL wall that opens a trace of void while
# the load comes on fills up again and carries the load. Before the fix four cut
# cells on the cone of a 1 mm silo mesh lost half their material at rest.
# About 4 minutes on 4 processors.
#
# Builds the test driver celVoidCheck and runs tests/wallvoid/wall_void_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/wallvoid/wall_void_checks.py" "$work" "$@"

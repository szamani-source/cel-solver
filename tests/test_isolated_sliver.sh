#!/bin/bash
# Author: Sia Zamani, first version 2026-12-13, celFoam 2.3.0 of 2026-12-26
#
# WP L.10 (decision 0152): an isolated sliver whose fluxes are below the
# remap's floor stays at rest instead of being accelerated in place by gravity.
#
# Builds the test driver tests/void/voidCheck (celVoidCheck) and runs
# tests/sliver/sliver_checks.py (a few seconds).
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/sliver/sliver_checks.py" "$work" "$@"

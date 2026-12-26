#!/bin/bash
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
#
# WP SC.15 (decision 0168): the exchange of the stress along the faces between
# neighbour cells removes an alternation from cell column to cell column at the
# rate of its formula and leaves straight profiles, sums and forces alone.
#
# Builds the test driver tests/void/voidCheck (celVoidCheck) and runs
# tests/exchange/exchange_checks.py (a few seconds).
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/exchange/exchange_checks.py" "$work" "$@"

#!/bin/bash
# Author: Sia Zamani, first version 2026-11-20, celFoam 2.4.0 of 2026-12-31
#
# WP G.3: walls and free surface on angled faces (decision 0106): an elastic
# layer sliding down, or resting on, a 30 degree frictional slope on a
# Cartesian, a turned and a sheared mesh. About 2 minutes.
# It was in tests/manual until 2.3.0, whose rules for thin layers and yielding cells
# cured the layer that lifted off on turned and sheared cells (decision 0106).
#
# Builds the test driver celVoidCheck and runs tests/angled/slope_checks.py.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

wmake "$root/tests/void/voidCheck" > "$work/log.wmake" 2>&1 \
    || { tail -n 40 "$work/log.wmake"; exit 1; }

python3 "$root/tests/angled/slope_checks.py" "$work" "$@"

#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
#
# Decision 0189: the heat of plastic work in metal that turns while it flows
# equals the work by hand, in every cell. About half a minute.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT
mkdir -p "$work"

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/thermal/plastic_heat_checks.py" "$work"

#!/bin/bash
# Author: Sia Zamani, first version 2027-01-02, celFoam 2.4.0 of 2026-12-31
#
#
# WP SC.26: granular material gets a little looser before it separates (loosening, decision 0236).
#
# A bed in a hopper whose cells hold 0.5 % of void carries its weight at once with loosening 0.01, like a full
# bed; without it each cell closes its gap first. Void above the setting stays void. Mass, density, two
# processors. tests/angled/loosening_checks.py. A few seconds.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/angled/loosening_checks.py" "$work"

#!/bin/bash
# Author: Sia Zamani, first version 2026-12-30, celFoam 2.4.0 of 2026-12-31
#
# Decision 0207: beside a band one cell wide that slides through a layer, the shear
# stress of the rigid blocks is even, does not grow while the band slides, and the
# band stays one cell wide; the same on 1 and 2 processors.
# tests/layer/slip_band.py; about 20 s.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/layer/slip_band.py" "$work"

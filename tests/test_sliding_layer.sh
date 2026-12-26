#!/bin/bash
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
#
# Decision 0191: a flat layer slides on a floor. On a floor smoother than the
# material it slows at g tan(delta), whatever its thickness, stiffness and
# cells; on a rougher one the material shears inside and it slows at
# g sin(phi_m). tests/layer/sliding_layer.py; about 20 s.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="${CEL_WORK:-$(mktemp -d)}"
[ -n "${CEL_WORK:-}" ] || trap 'rm -rf "$work"' EXIT

[ -n "${WM_PROJECT_DIR:-}" ] || { echo "FAIL: OpenFOAM environment not loaded"; exit 1; }

python3 "$root/tests/layer/sliding_layer.py" "$work"

#!/bin/bash
# WP 3.7d (decision 0173): tests/test_fed_silo.sh at the stiffness of the tutorial, E = 10 MPa.
# The feed must not change the discharge. With `overfillStress yes` it does: overfilled cells
# add stress and underfilled ones do not, which pumps pressure into the flowing silo and
# costs a quarter of the rate; `landing`, the default with inlets, acts only where the feed
# lands (decision 0178; check 5 looks for pressure peaks above the outlet).
# About 15 minutes on 2 processors.
set -eu
CEL_FED_E=1e7 exec "$(cd "$(dirname "$0")/.." && pwd)/test_fed_silo.sh" "$@"

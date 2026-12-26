#!/bin/bash
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
#
# WP 3.7d (decision 0173): tests/test_fed_silo.sh at the stiffness of the tutorial, E = 10 MPa.
# A stiff material shows what a soft one hides: check 5 looks at every step for bursts, single
# cells with many times the weight of the column that shoot out (decision 0180).
# About 15 minutes on 2 processors.
set -eu
CEL_FED_E=1e7 exec "$(cd "$(dirname "$0")/.." && pwd)/test_fed_silo.sh" "$@"

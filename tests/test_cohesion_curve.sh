#!/bin/bash
# Author: Sia Zamani, first version 2026-12-23, celFoam 2.3.0 of 2026-12-26
#
# WP SC.7: Drucker-Prager cohesion that follows the plastic strain (cohesionCurve,
# decision 0159), as in Ngo et al. (2027), CMAME 464, 119610, Fig. 15b.
# Plain C++ kernel, g++ only, a few seconds:
#  - uniaxial and triaxial compression: the deviator stress follows the curve through
#    hardening, peak and residual, within 0.5 %;
#  - a flat curve of 1 gives the constant-cohesion model bit for bit;
#  - bad curves are refused.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
kernel="$root/src/celConstitutive/kernel"
g++ -std=c++17 -O2 -Wall -Wextra -Werror -I"$kernel" \
    "$root/tests/constitutive/cohesionCurveCheck.C" "$kernel"/*.C -o "$work/check"
"$work/check"

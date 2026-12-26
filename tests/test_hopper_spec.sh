#!/bin/bash
# Author: Sia Zamani, first version 2026-11-19, celFoam 2.3.0 of 2026-12-26
#
# WP H.1: the conical hopper validation case spec is self-consistent
# (docs/spec/conical-hopper.md, decision 0100). No OpenFOAM needed; under a second.
set -eu
root="$(cd "$(dirname "$0")/.." && pwd)"
python3 "$root/tests/hopper/spec_checks.py"

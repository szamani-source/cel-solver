#!/bin/bash
# Author: Sia Zamani, first version 2026-12-02, celFoam 2.3.0 of 2026-12-26
#
# WP UI.1: the gas section of celSetup writes gasProperties and 0/p for every
# template, and a written case runs 50 steps with the gas (about 30 s).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/gas_checks.py" "$work"

#!/bin/bash
# Author: Sia Zamani, first version 2026-12-02, celFoam 2.4.0 of 2026-12-31
#
# WP UI.6: gas and heat conditions per patch in the setup GUI's boundaries
# panel (about 30 s; the browser part needs Node with Playwright).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/boundaries_checks.py" "$work"

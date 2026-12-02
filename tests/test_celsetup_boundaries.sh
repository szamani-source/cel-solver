#!/bin/bash
# WP UI.6: gas and heat conditions per patch in the setup GUI's boundaries
# panel (about 30 s; the browser part needs Node with Playwright).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/boundaries_checks.py" "$work"

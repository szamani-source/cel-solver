#!/bin/bash
# WP UI.5: the setup GUI as a step-by-step wizard: server checks, and a
# headless-browser walk through every step when Node and Playwright are
# installed (about 30 s).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/wizard_checks.py" "$work"

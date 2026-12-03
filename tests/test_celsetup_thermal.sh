#!/bin/bash
# WP UI.2: the temperature section of celSetup writes thermalProperties, 0/T and
# 0/Tg; a hot layer is placed and a written case runs 50 steps (about 30 s).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
python3 "$root/tests/celsetup/thermal_checks.py" "$work"

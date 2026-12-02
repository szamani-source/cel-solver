#!/bin/bash
# WP UI.7: the setup GUI's run monitor: start, status with the time left,
# stop, continue to the end (about 1.5 min; the browser part needs Node with
# Playwright).
set -e
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rc=$?; set +e; pkill -f "$work/" 2>/dev/null; sleep 1; rm -rf "$work" 2>/dev/null; exit $rc' EXIT
python3 "$root/tests/celsetup/monitor_checks.py" "$work"

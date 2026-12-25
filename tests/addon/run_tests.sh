#!/bin/bash
# After Allwmake: a uniformly sheared, hardening layer has the strength at twice its strain
cd "${0%/*}" || exit 1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 hardening_check.py "$work" doubled

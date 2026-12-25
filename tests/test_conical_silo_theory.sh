#!/bin/bash
# WP SC.16: the closed-form silo stresses used as reference curves (tools/conical_silo_theory.py)
# reproduce the published values and their own force balance.
cd "${0%/*}/.." || exit 1
python3 tools/conical_silo_theory.py --check

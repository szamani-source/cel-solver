# Author: Sia Zamani, first version 2026-12-01, celFoam 2.3.0 of 2026-12-26
"""Plots and comparisons for the cylindricalSilo tutorial (WP CS.1, decision 0146).

    python3 plot.py          # after ./Allrun: wall pressure, discharge, snapshots
    python3 plot.py mesh     # mesh.png only

The work is done by tests/cylsilo/silo_analysis.py in the celFoam source tree.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("CELFOAM_DIR", os.path.normpath(os.path.join(HERE, "../../..")))
sys.path.insert(0, os.path.join(ROOT, "tests", "cylsilo"))
import silo_analysis  # noqa: E402

silo_analysis.main(HERE, sys.argv[1:])

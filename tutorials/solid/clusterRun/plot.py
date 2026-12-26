# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Figure of the clusterRun tutorial (numpy, matplotlib, OpenFOAM loaded).

restart.png   discharged mass of the run that was stopped and continued (./case) against the
              run without a stop on one processor (./whole), and the difference
Needs both: ./job.sh ... until it is finished, then ./Allrun 1.0 1 whole
"""

import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.environ.get("CELFOAM_DIR", os.path.join(TUT, "../../..")),
                                "tools"))

from case_plot import Case, axes, INK, MUTED, SERIES, SECOND, SURFACE  # noqa: E402

DEPTH, T_OPEN = 0.01, 0.2


def starts(log):
    """Times at which celFoam started: the log holds all runs of a case, one after the other"""
    out, new = [], False
    for line in open(log):
        if line.startswith("Create time"):
            new = True
        elif new and line.startswith("Time = "):
            out.append(float(line.split()[2]))
            new = False
    return np.array(out[1:])


def main():
    for name, how in (("case", "./job.sh or ./Allrun"), ("whole", "./Allrun 1.0 1 whole")):
        if not os.path.isdir(os.path.join(TUT, name)):
            sys.exit(f"The run in ./{name} is missing: run {how} first (README.md)")
    a, b = (Case(os.path.join(TUT, n)) for n in ("case", "whole"))
    m, w = (c.log("Discharged mass") / [1, DEPTH] for c in (a, b))
    t = np.linspace(T_OPEN, min(m[-1, 0], w[-1, 0]), 200)
    d = np.interp(t, m[:, 0], m[:, 1]) - np.interp(t, w[:, 0], w[:, 1])
    s = starts(f"{a.path}/log.celFoam")
    n = re.search(r"NP=(\d+)", open(f"{a.path}/Allrun").read())[1]
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4), facecolor=SURFACE, layout="constrained")
    ax[0].plot(w[:, 0], w[:, 1], color=SECOND, lw=5, alpha=0.45,
               label="one processor, no stop")
    ax[0].plot(m[:, 0], m[:, 1], color=SERIES, lw=1.6, label=f"{n} processors, {len(s)} stops")
    ax[0].plot(s, np.interp(s, m[:, 0], m[:, 1]), "o", color=INK, ms=5, label="a job starts here")
    ax[0].legend(frameon=False, fontsize=9)
    axes(ax[0], "Discharged mass", "time [s]", "kg per metre of depth")
    ax[1].plot(t, 1e3 * d, color=SERIES, lw=1.6)
    ax[1].axhline(0, color=MUTED, lw=0.8)
    axes(ax[1], "Difference between the two runs", "time [s]", "g per metre of depth")
    fig.savefig(f"{TUT}/restart.png", dpi=120)
    print(f"{len(s)} stops; discharged {m[-1, 1]:.3f} against {w[-1, 1]:.3f} kg per metre: "
          f"{100 * (m[-1, 1] / w[-1, 1] - 1):+.2f} %")


if __name__ == "__main__":
    main()

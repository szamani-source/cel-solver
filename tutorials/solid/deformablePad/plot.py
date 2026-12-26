# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Figures of the deformablePad tutorial (after ./Allrun; numpy, matplotlib, OpenFOAM loaded).

snapshots.png   the pressed pad on the sand, coloured by the vertical stress
shortening.png  force on the pad, and its shortening against the elastic column
"""

import re
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.environ.get("CELFOAM_DIR", os.path.join(TUT, "../../..")),
                                "tools"))

from case_plot import (Case, axes, running_mean, INK, SECOND, SERIES,  # noqa: E402
                       SURFACE)

E_PAD, NU, WIDTH, HEIGHT, DEPTH = 1e6, 0.3, 0.1, 0.1, 0.01     # pad [Pa, -, m, m, m]


def height(c, time):
    """Mean height of the pad [m] from its written surface"""
    s = open(f"{c.path}/postProcessing/rigidBodies/{time}/footing.stl").read()
    v = np.unique(np.array(re.findall(r"vertex (\S+) (\S+) (\S+)", s), float).round(9), axis=0)
    top = v[:, 1].max()
    low = v[v[:, 1] < top - 0.8 * HEIGHT]
    foot = [low[np.abs(low[:, 0] - x) < 0.4 * WIDTH / 10, 1].min()
            for x in np.linspace(low[:, 0].min(), low[:, 0].max(), 11)]
    return top - np.mean(foot)


def main():
    c = Case(os.path.join(TUT, "case"))
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.6), facecolor=SURFACE, layout="constrained")
    for ax, t in zip(axs, (0.02, 0.18, 0.3)):
        d = c.near(t)
        s, a = c.read("sigma", d), c.read("alpha", d)
        pc = c.draw(ax, -s[:, 3] / 1e3, show=a > 0.5, cmap="Blues", vmin=0, vmax=60)
        ax.add_patch(plt.Polygon(c.outline("footing", d), fc="#d9d9d6", ec=INK, lw=0.9))
        ax.set(xlim=(0.03, 0.37), ylim=(0.0, 0.26), xticks=[], yticks=[])
        ax.set_title(f"top moved {100 * float(d):.0f} mm", loc="left", fontsize=10, color=INK)
    fig.colorbar(pc, ax=axs, label="vertical pressure in the sand [kPa]", shrink=0.8)
    fig.savefig(f"{TUT}/snapshots.png", dpi=120)

    t, F = c.forces("footing")
    f = running_mean(t, F[:, 1], 0.008)
    tw = np.array([float(d) for d in c.times if float(d) > 0.01])
    dh = np.array([HEIGHT - height(c, d) for d in c.times if float(d) > 0.01])
    # plane strain: E/(1 - nu^2) instead of E
    formula = f * HEIGHT * (1 - NU ** 2) / (E_PAD * WIDTH * DEPTH)
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4), facecolor=SURFACE, layout="constrained")
    ax[0].plot(100 * t, f, color=SERIES, lw=1.5)
    axes(ax[0], "Force of the sand on the pad", "movement of the top [mm]", "N")
    ax[1].plot(100 * t, 1000 * formula, color=SECOND, lw=1.5,
               label="elastic column: F h (1 - nu\u00b2) / (E A)")
    ax[1].plot(100 * tw, 1000 * dh, "o", color=SERIES, ms=5, label="celFoam")
    ax[1].legend(frameon=False, fontsize=9)
    axes(ax[1], "Shortening of the pad", "movement of the top [mm]", "mm")
    fig.savefig(f"{TUT}/shortening.png", dpi=120)
    r = dh / np.interp(tw, t, formula)
    print(f"shortening / elastic column: {r[2:].mean():.3f} (from {r[2:].min():.2f} to "
          f"{r[2:].max():.2f}); largest {1000 * dh.max():.2f} mm at {f.max():.0f} N")


if __name__ == "__main__":
    main()

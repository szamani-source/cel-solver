# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Figures of the adhesivePile tutorial (after ./Allrun; numpy, matplotlib, OpenFOAM loaded).

force.png      force on the sticky and the smooth pile, and what the adhesion adds
snapshots.png  the clay dragged down beside the sticky pile and sliding along the smooth one
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.environ.get("CELFOAM_DIR", os.path.join(TUT, "../../..")),
                                "tools"))

from case_plot import (Case, axes, running_mean, INK, MUTED, SECOND, SERIES,  # noqa: E402
                       SURFACE)

CU, B, DEPTH, SPEED = 1e4, 0.05, 0.01, 0.1      # Pa, m, m (thickness of the mesh), m/s


def main():
    case = {n: Case(os.path.join(TUT, n)) for n in ("case", "smooth")}
    name = {"case": "sticky (adhesion cu)", "smooth": "smooth (adhesion 0)"}
    colour = {"case": SERIES, "smooth": SECOND}
    d = np.linspace(0.005, 0.098, 200)
    f = {}
    for n, c in case.items():
        t, F = c.forces("footing")
        f[n] = np.interp(d, SPEED * t, running_mean(t, F[:, 1], 0.05)) / DEPTH / 1e3
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), facecolor=SURFACE, layout="constrained")
    for n in case:
        ax[0].plot(100 * d, f[n], color=colour[n], lw=2, label=name[n])
    ax[0].legend(frameon=False, fontsize=9, loc="lower right")
    axes(ax[0], "Force on the pile", "depth [cm]", "kN per m of width")
    ax[0].set_ylim(0, None)
    ax[1].plot(100 * d, f["case"] - f["smooth"], color=SERIES, lw=2, label="celFoam")
    ax[1].plot(100 * d, 2 * CU * d / 1e3, color=MUTED, lw=1.2, ls="--",
               label="shaft: 2 x adhesion x depth")
    ax[1].legend(frameon=False, fontsize=9, loc="lower right")
    axes(ax[1], "What the adhesion adds", "depth [cm]", "kN per m of width")
    fig.savefig(f"{TUT}/force.png", dpi=120)

    fig, axs = plt.subplots(1, 2, figsize=(9, 3.9), facecolor=SURFACE, layout="constrained")
    for ax, n in zip(axs, case):
        c = case[n]
        last = c.near(0.98)
        U, a = c.read("U", last), c.read("alpha", last)
        pc = c.draw(ax, -U[:, 1], show=a > 0.5, cmap="RdBu", vmin=-0.1, vmax=0.1)
        ax.add_patch(plt.Polygon(c.outline("footing", last), fc="#d9d9d6", ec=INK, lw=0.9))
        ax.set(xlim=(0.15, 0.45), ylim=(0.18, 0.44), xticks=[], yticks=[])
        ax.set_title(name[n], loc="left", fontsize=10, color=INK)
    fig.colorbar(pc, ax=axs, label="speed of the clay, down positive [m/s]", shrink=0.8)
    fig.savefig(f"{TUT}/snapshots.png", dpi=120)
    # the clay heaves beside the pile, so it touches more of the shaft than the depth pushed
    c = case["case"]
    x, a, y = c.centres[:, 0], c.read("alpha", c.times[-1]), c.centres[:, 1]
    beside = np.abs(x - 0.2675) < 0.004
    heave = a[beside].sum() * 0.01 - 0.4
    late = d > 0.05
    gain = (f["case"] - f["smooth"])[late] / (2 * CU * d[late] / 1e3)
    print(f"adhesion adds {gain.mean():.2f} of 2 x adhesion x depth (depth 5 to 10 cm, from "
          f"{gain.min():.2f} to {gain.max():.2f})")
    print(f"the clay stands {1000 * heave:.0f} mm above its first level beside the pile")
    for n in case:
        print(f"{name[n]}: {f[n][-1]:.2f} kN/m at 9.8 cm, {1e3 * f[n][-1] / (CU * B):.1f} cu B")


if __name__ == "__main__":
    main()

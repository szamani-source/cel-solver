"""Figures of the importedMesh tutorial (after ./Allrun; numpy, matplotlib, OpenFOAM loaded).

snapshots.png   the mesh made in Gmsh, and the speed of the material while it discharges
rate.png        discharged mass and rate against Beverloo's formula for a slot at a wall
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402

TUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.environ.get("CELFOAM_DIR", os.path.join(TUT, "../../..")),
                                "tools"))

from case_plot import Case, axes, INK, MUTED, SECOND, SERIES, SURFACE  # noqa: E402

RHO, G, B, D, DEPTH, T_OPEN = 1500.0, 9.81, 0.06, 0.004, 0.01, 0.4
W, HC, H = 0.30, 0.42, 0.75


def beverloo():
    """kg/s per metre: a slot at an upright wall is half of a free slot twice as wide"""
    return 0.5 * 1.03 * RHO * G ** 0.5 * (2 * B - 1.4 * D) ** 1.5


def main():
    c = Case(os.path.join(TUT, "case"))
    fig, axs = plt.subplots(1, 4, figsize=(11, 5.4), facecolor=SURFACE, layout="constrained")
    x = c.centres
    pc = c.draw(axs[0], np.zeros(len(x)), show=np.ones(len(x), bool), cmap="Greys", vmin=0,
                vmax=1)
    pc.set(edgecolor=MUTED, linewidth=0.35)
    axs[0].set_title("the mesh (992 cells)", loc="left", fontsize=10, color=INK)
    for ax, t in zip(axs[1:], (0.4, 0.8, 1.2)):
        d = c.near(t)
        U, a = c.read("U", d), c.read("alpha", d)
        pc = c.draw(ax, np.hypot(U[:, 0], U[:, 1]), show=a > 0.5, cmap="Blues", vmin=0, vmax=1)
        ax.set_title("before the outlet opens" if t <= T_OPEN
                     else f"{t - T_OPEN:.1f} s after opening", loc="left", fontsize=10, color=INK)
    for ax in axs:
        ax.add_collection(LineCollection([[(W - B, 0), (0, HC)], [(0, HC), (0, H)],
                                          [(W, 0), (W, H)]], colors=INK, linewidths=1.1))
        ax.set(xlim=(-0.01, W + 0.01), ylim=(-0.01, H + 0.01), xticks=[], yticks=[])
    fig.colorbar(pc, ax=axs, label="speed [m/s]", shrink=0.7)
    fig.savefig(f"{TUT}/snapshots.png", dpi=120)

    m = c.log("Discharged mass")
    t, m = m[:, 0], m[:, 1] / DEPTH
    tg = np.arange(T_OPEN, t[-1] - 0.05, 0.05)
    rate = np.diff(np.interp(np.r_[tg, tg[-1] + 0.05], t, m)) / 0.05
    steady = (t > T_OPEN + 0.2) & (t < T_OPEN + 0.8)
    r = np.polyfit(t[steady], m[steady], 1)[0]
    bev = beverloo()
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4), facecolor=SURFACE, layout="constrained")
    ax[0].plot(t, m, color=SERIES, lw=1.8)
    axes(ax[0], "Discharged mass", "time [s]", "kg per metre of depth")
    ax[1].step(np.r_[tg, tg[-1] + 0.05], np.r_[rate, rate[-1]], where="post", color=SERIES, lw=1.8)
    ax[1].axhline(bev, color=SECOND, lw=1.5)
    ax[1].text(t[-1], bev, "Beverloo ", color=INK, fontsize=9, ha="right", va="bottom")
    ax[1].set_ylim(0, None)
    axes(ax[1], "Rate, means over 0.05 s", "time [s]", "kg/s per metre of depth")
    fig.savefig(f"{TUT}/rate.png", dpi=120)
    print(f"steady rate {r:.1f} kg/s per metre, Beverloo {bev:.1f}: {r / bev:.2f}")


if __name__ == "__main__":
    main()

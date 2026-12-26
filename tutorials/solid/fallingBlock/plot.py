# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Figures of the fallingBlock tutorial (after ./Allrun; numpy, matplotlib, OpenFOAM loaded).

snapshots.png  the sand, coloured by its speed, and the block at six times
motion.png     tilt of the block, and the force of the sand on it against its weight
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

from case_plot import Case, axes, running_mean, INK, MUTED, SERIES, SURFACE  # noqa: E402

M, G, W, H = 0.7536, 9.81, 0.06, 0.16      # block: mass [kg], gravity, width and height [m]


def main():
    c = Case(os.path.join(TUT, "case"))
    fig, axs = plt.subplots(2, 3, figsize=(10, 7), facecolor=SURFACE, layout="constrained")
    for ax, t in zip(axs.flat, (0.02, 0.1, 0.2, 0.26, 0.32, 0.5)):
        d = c.near(t)
        U, a = c.read("U", d), c.read("alpha", d)
        pc = c.draw(ax, np.hypot(U[:, 0], U[:, 1]), show=a > 0.5, cmap="Blues", vmin=0, vmax=0.5)
        ax.add_patch(plt.Polygon(c.outline("footing", d), fc="#d9d9d6", ec=INK, lw=0.9))
        ax.set(xlim=(0.02, 0.38), ylim=(0.02, 0.33), xticks=[], yticks=[])
        ax.set_title(f"{float(d):g} s", loc="left", fontsize=10, color=INK)
    fig.colorbar(pc, ax=axs, label="speed of the sand [m/s]", shrink=0.6)
    fig.savefig(f"{TUT}/snapshots.png", dpi=120)

    b = c.motion("footing")
    tilt = -np.degrees(np.unwrap(np.arctan2(b[:, 7], b[:, 4])))
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.4), facecolor=SURFACE, layout="constrained")
    ax[0].plot(np.r_[0, b[:, 0]], np.r_[0, tilt], color=SERIES, lw=2)
    tip = np.degrees(np.arctan(W / H))
    ax[0].axhline(tip, color=MUTED, lw=1, ls="--")
    ax[0].text(0.5, tip + 1.5, f"tips over past {tip:.0f} deg", ha="right", color=MUTED,
               fontsize=9)
    axes(ax[0], "Tilt of the block", "time [s]", "deg")
    t, F = c.forces("footing")
    f = running_mean(t, F[:, 1], 0.01)
    ax[1].plot(t, f, color=SERIES, lw=1.5)
    ax[1].axhline(M * G, color=MUTED, lw=1, ls="--")
    ax[1].text(0.5, M * G + 1, f"weight {M * G:.2f} N", ha="right", color=MUTED, fontsize=9)
    axes(ax[1], "Upward force of the sand on the block (mean over 10 ms)", "time [s]", "N")
    fig.savefig(f"{TUT}/motion.png", dpi=120)

    late = t > t[-1] - 0.05
    print(f"at rest: force {F[late, 1].mean():.3f} N against a weight of {M * G:.3f} N, "
          f"tilt {tilt[-1]:.1f} deg, speed {1000 * np.hypot(*b[-1, 13:15]):.2f} mm/s")
    drop = t < 0.02
    integral = getattr(np, "trapezoid", None) or np.trapz      # numpy 2 renamed it
    print(f"impact: {integral(F[drop, 1], t[drop]):.3f} N s in the first 20 ms, momentum "
          f"at the start {M * 1.0:.3f} N s")


if __name__ == "__main__":
    main()

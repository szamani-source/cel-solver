# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Figures of the heatedMetalPunch tutorial (after ./Allrun; numpy, matplotlib, OpenFOAM loaded).

snapshots.png  temperature of the metal under the punch
punch.png      punch pressure against Prandtl, and the heat against the work of the punch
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

from case_plot import Case, axes, running_mean, INK, MUTED, SECOND, SERIES, SURFACE  # noqa: E402

SY, B, DEPTH, SPEED, BETA, T0 = 1e8, 0.01, 0.001, 4.0, 0.9, 293.15


def main():
    c = Case(os.path.join(TUT, "case"))
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.3), facecolor=SURFACE, layout="constrained")
    for ax, depth in zip(axs, (1.0, 2.0, 3.0)):
        d = c.near(1e-3 * depth / SPEED)
        T, a = c.read("T", d), c.read("alpha", d)
        pc = c.draw(ax, T - T0, show=a > 0.5, cmap="Reds", vmin=0, vmax=30)
        ax.add_patch(plt.Polygon(c.outline("footing", d), fc="#d9d9d6", ec=INK, lw=0.9))
        ax.set(xlim=(0.012, 0.048), ylim=(0.008, 0.034), xticks=[], yticks=[])
        ax.set_title(f"{depth:g} mm deep", loc="left", fontsize=10, color=INK)
    fig.colorbar(pc, ax=axs, label="temperature rise [K]", shrink=0.8)
    fig.savefig(f"{TUT}/snapshots.png", dpi=120)

    t, F = c.forces("footing")
    q = running_mean(t, F[:, 1], 1e-5) / (B * DEPTH) / SY
    limit = (2 + np.pi) / np.sqrt(3)
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.5), facecolor=SURFACE, layout="constrained")
    ax[0].plot(1e3 * SPEED * t, q, color=SERIES, lw=2)
    ax[0].axhline(limit, color=MUTED, lw=1, ls="--")
    ax[0].text(3, limit - 0.22, "Prandtl, no hardening: (2 + \u03c0)/\u221a3", ha="right",
               color=MUTED, fontsize=9)
    ax[0].set_ylim(0, None)
    axes(ax[0], "Pressure under the punch / yield stress", "depth [mm]")
    work = np.cumsum(F[:, 1] * SPEED * np.diff(np.r_[0, t]))
    heat = c.log("Plastic heat")
    ax[1].plot(1e3 * SPEED * t, work, color=SECOND, lw=2, label="work of the punch")
    ax[1].plot(1e3 * SPEED * heat[:, 0], heat[:, 1], color=SERIES, lw=2,
               label="heat in the metal")
    ax[1].legend(frameon=False, fontsize=9)
    axes(ax[1], "Work and heat (1 mm thick slice)", "depth [mm]", "J")
    fig.savefig(f"{TUT}/punch.png", dpi=120)

    early = (SPEED * t > 0.2e-3) & (SPEED * t < 0.6e-3)
    a, T, e = (c.read(n, c.times[-1]) for n in ("alpha", "T", "epsPEq"))
    k = np.argmax(np.where(a > 0.5, T, 0))
    # all plastic work of a cell turned into heat, by hand from its plastic strain
    byHand = BETA * (SY * e[k] + 0.5 * SY * e[k] ** 2) / (2700 * 900)
    print(f"pressure {q[early].mean():.2f} yield stresses at 0.2 to 0.6 mm (Prandtl {limit:.2f}), "
          f"{q[-1]:.2f} at the end")
    print(f"work {work[-1]:.2f} J, heat {heat[-1, 1]:.2f} J = {heat[-1, 1] / work[-1]:.2f} of it")
    print(f"hottest cell +{T[k] - T0:.1f} K at a plastic strain of {e[k]:.2f}; "
          f"by hand from that strain +{byHand:.1f} K")


if __name__ == "__main__":
    main()

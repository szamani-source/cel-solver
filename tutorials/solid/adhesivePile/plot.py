# Author: Sia Zamani, first version 2026-12-25, celFoam 2.4.0 of 2026-12-31
"""Figures of the adhesivePile tutorial (after ./Allrun; numpy, matplotlib, OpenFOAM loaded).

force.png      force on the sticky and the smooth pile against Skempton's formula, and what the
               adhesion adds
snapshots.png  shear stress in the clay beside the sticky and the smooth pile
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

CU, B, RHO, G = 2e3, 0.5, 1800.0, 9.81          # Pa, m, kg/m^3, m/s^2
THICKNESS, SPEED = 0.1, 0.05                    # m (one cell deep), m/s


def skempton(z):
    """Force on a smooth strip of width B with its foot at depth z [N per m]: bearing capacity
    Nc = 5 (1 + 0.2 z/B) of Skempton (1951), and the weight of the clay the pile takes the
    place of"""
    return 5 * (1 + 0.2 * z / B) * CU * B + RHO * G * z * B


def main():
    case = {n: Case(os.path.join(TUT, n)) for n in ("case", "smooth")}
    name = {"case": "sticky (adhesion cu)", "smooth": "smooth (adhesion 0)"}
    colour = {"case": SERIES, "smooth": SECOND}
    d = np.linspace(0.05, 0.98, 200)
    f = {}
    for n, c in case.items():
        t, F = c.forces("footing")
        f[n] = np.interp(d, SPEED * t, running_mean(t, F[:, 1], 1.0)) / THICKNESS
    adhesion = 2 * CU * d
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), facecolor=SURFACE, layout="constrained")
    for n in case:
        ax[0].plot(d, f[n] / 1e3, color=colour[n], lw=2, label=name[n])
    ax[0].plot(d, skempton(d) / 1e3, color=MUTED, lw=1.2, ls="--",
               label="Skempton and weight")
    ax[0].plot(d, (skempton(d) + adhesion) / 1e3, color=MUTED, lw=1.2, ls=":",
               label="the same and adhesion x sides")
    ax[0].legend(frameon=False, fontsize=9, loc="lower right")
    axes(ax[0], "Force on the pile", "depth [m]", "kN per m of width")
    ax[0].set_ylim(0, None)
    ax[1].plot(d, (f["case"] - f["smooth"]) / 1e3, color=SERIES, lw=2, label="celFoam")
    ax[1].plot(d, adhesion / 1e3, color=MUTED, lw=1.2, ls="--",
               label="shaft: 2 x adhesion x depth")
    ax[1].legend(frameon=False, fontsize=9, loc="lower right")
    axes(ax[1], "What the adhesion adds", "depth [m]", "kN per m of width")
    fig.savefig(f"{TUT}/force.png", dpi=120)

    fig, axs = plt.subplots(1, 2, figsize=(9, 3.9), facecolor=SURFACE, layout="constrained")
    for ax, n in zip(axs, case):
        c = case[n]
        last = c.near(19)
        s, a = c.read("sigma", last), c.read("alpha", last)
        pc = c.draw(ax, s[:, 1] / 1e3, show=a > 0.5, cmap="RdBu", vmin=-2, vmax=2)
        ax.add_patch(plt.Polygon(c.outline("footing", last), fc="#d9d9d6", ec=INK, lw=0.9))
        ax.set(xlim=(1.5, 4.5), ylim=(1.8, 4.4), xticks=[], yticks=[])
        ax.set_title(name[n], loc="left", fontsize=10, color=INK)
    fig.colorbar(pc, ax=axs, label="shear stress [kPa], cu = 2 kPa", shrink=0.8)
    fig.savefig(f"{TUT}/snapshots.png", dpi=120)
    late = d > 0.4
    gain = ((f["case"] - f["smooth"]) / adhesion)[late]
    off = (f["smooth"] / skempton(d) - 1)[late]
    print(f"adhesion adds {gain.mean():.2f} of 2 x adhesion x depth (depth 0.4 to 1 m, from "
          f"{gain.min():.2f} to {gain.max():.2f})")
    print(f"smooth pile against Skempton and weight: {100 * off.min():+.1f} to {100 * off.max():+.1f} %")
    for n in case:
        print(f"{name[n]}: {f[n][-1] / 1e3:.1f} kN/m at 0.98 m; formula "
              f"{(skempton(d)[-1] + (adhesion[-1] if n == 'case' else 0)) / 1e3:.1f}")


if __name__ == "__main__":
    main()

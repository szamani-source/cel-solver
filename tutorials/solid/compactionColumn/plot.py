# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Figure of the compactionColumn tutorial (after ./Allrun; numpy, matplotlib, OpenFOAM loaded).

compaction.png  density with depth against the compression line, and the settling of the top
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

from case_plot import Case, axes, MUTED, SERIES, SURFACE  # noqa: E402

RHO0, E, NU, LAM, P0, G, H0 = 600.0, 2e6, 0.3, 0.03, 100.0, 9.81, 1.0
K = E / (3 * (1 - 2 * NU))                     # bulk modulus, unloading and below P0


def line(p):
    """Density at a mean pressure p [Pa]: elastic up to P0, then along the cap"""
    return RHO0 * np.exp(np.minimum(p, P0) / K + LAM * np.log(np.maximum(p, P0) / P0))


def main():
    c = Case(os.path.join(TUT, "case"))
    last = c.times[-1]
    y, a = c.centres[:, 1], c.read("alpha", last)
    s, rho = c.read("sigma", last), c.read("rho", last)
    full = a > 0.999
    a = np.where(a > 1e-6, a, np.nan)
    p = -(s[:, 0] + s[:, 3] + s[:, 5]) / 3
    off = (rho / a / line(p) - 1)[full]
    # by hand: the weight above gives the vertical stress, K0 the sideways one
    k0 = (np.abs(s[full, 0]) / np.abs(s[full, 3]))[y[full] < 0.5].mean()
    dm = np.linspace(0, RHO0 * H0, 2000)                      # mass above, per m^2
    rhoT = line(dm * G * (1 + 2 * k0) / 3)
    depth = np.r_[0, np.cumsum(np.diff(dm) / rhoT[1:])]
    top = c.log("Total mass")                                 # only to have the times
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8), facecolor=SURFACE, layout="constrained")
    ax[0].plot(rhoT, depth[-1] - depth, color=MUTED, lw=1.5, label="compression line, by hand")
    ax[0].plot((rho / a)[full], y[full], "o", color=SERIES, ms=4, label="celFoam")
    ax[0].axvline(RHO0, color=MUTED, lw=1, ls=":")
    ax[0].text(RHO0 + 2, 0.03, "as poured", color=MUTED, fontsize=9)
    ax[0].legend(frameon=False, fontsize=9)
    axes(ax[0], "Bulk density after settling", "kg/m\u00b3", "height [m]")
    t = np.array([float(d) for d in c.times])
    h = np.array([c.read("alpha", d).sum() * 0.02 / 2 for d in c.times])
    ax[1].plot(t, 1000 * (h[0] - h), "o-", color=SERIES, lw=2, ms=4)
    ax[1].axhline(1000 * (H0 - depth[-1]), color=MUTED, lw=1, ls="--")
    ax[1].text(t[-1], 1000 * (H0 - depth[-1]) - 6, "by hand", ha="right", color=MUTED, fontsize=9)
    axes(ax[1], "Settling of the top (gravity grows over 2 s)", "time [s]", "mm")
    fig.savefig(f"{TUT}/compaction.png", dpi=120)
    print(f"density {(rho / a)[full].min():.0f} to {(rho / a)[full].max():.0f} kg/m3; off the "
          f"compression line by at most {100 * np.abs(off).max():.2f} %")
    print(f"top settles {1000 * (h[0] - h[-1]):.1f} mm, by hand {1000 * (H0 - depth[-1]):.1f} mm; "
          f"sideways/vertical stress {k0:.2f}; mass {top[-1, 1] / top[0, 1] - 1:.0e}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Figures of the coutoHopperFed tutorial (numpy, matplotlib, OpenFOAM loaded).

snapshots.png  how full the cells are: the stream falls, lands and heaps, then the silo flows
stream.png     speed and thickness of the falling stream against free fall
balance.png    mass fed, discharged and in the silo; discharge against Beverloo's band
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

from case_plot import Case, axes, INK, MUTED, SERIES, SECOND, SURFACE  # noqa: E402

RHO, G, RATE, T_OPEN = 856, 9.81, 120, 0.6
WEDGE = 72                                  # the mesh is a slice of 5 degrees of the silo


def outline():
    """radius and height of the inner side of the wall [m], from the outlet to the lid"""
    h = (0.5 - 0.175) / np.tan(np.radians(34.3))
    return [0.175, 0.175, 0.5, 0.5], [-0.02, 0, h, h + 2.0]


def snapshots(c, times):
    fig, ax = plt.subplots(1, len(times), figsize=(11, 5.4), sharey=True, facecolor=SURFACE,
                           layout="constrained")
    r, h = outline()
    inside = c.centres[:, 0] < np.interp(c.centres[:, 1], h, r) + 1e-3   # cut cells behind it: no
    for a, t in zip(ax, times):
        t = c.near(t)
        fill = c.read("alpha", t)
        pc = c.draw(a, fill, show=(fill > 1e-4) & inside, cmap="Blues", vmin=0, vmax=1)
        a.plot(*outline(), color=INK, lw=1.4)
        a.set(xlim=(0, 0.55), ylim=(-0.05, 2.5), aspect="equal", xticks=[0, 0.25, 0.5])
        a.set_title(f"{float(t):g} s", loc="left", fontsize=10.5, color=INK)
        a.set_xlabel("radius [m]")
        a.set_facecolor(SURFACE)
        a.spines[["top", "right"]].set_visible(False)
    ax[0].set_ylabel("height above the outlet [m]")
    cb = fig.colorbar(pc, ax=ax, shrink=0.6, label="filled share of the cell")
    cb.outline.set_visible(False)
    fig.savefig(f"{TUT}/snapshots.png", dpi=120)


def stream(c, t):
    """the column of cells halfway between the axis and the inlet's edge"""
    x, y = c.centres[:, 0], c.centres[:, 1]
    fill, u = c.read("alpha", c.near(t)), -c.read("U", c.near(t))[:, 1]
    top = y.max()
    lid = top + 0.5 * np.diff(np.unique(y[y > top - 0.1].round(5)))[-1]
    v = RATE / (RHO * np.pi * c.inlet**2)
    cols = np.unique(x[(y > top - 1e-4) & (x < c.inlet)].round(4))
    x0 = cols[len(cols) // 2]
    m = (np.abs(x - x0) < 2e-3) & (y > 1.6)
    m &= (fill > 1e-3) & (fill < 0.99) | (y > top - 1e-4)
    m &= u > 0.5 * v
    m &= y > y[m].min() + 1e-4              # the lowest cell is where the stream lands
    h = np.linspace(0, lid - y[m].min(), 60)
    free = np.sqrt(v**2 + 2 * G * h)
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8), sharey=True, facecolor=SURFACE,
                           layout="constrained")
    ax[0].plot(free, lid - h, color=SECOND, lw=1.8, label="free fall")
    ax[0].plot(u[m], y[m], "o", color=SERIES, ms=5, label="celFoam")
    ax[0].legend(frameon=False, fontsize=9)
    axes(ax[0], f"Speed of the stream at {t:g} s", "m/s", "height above the outlet [m]")
    ax[1].plot(v / free, lid - h, color=SECOND, lw=1.8)
    ax[1].plot(fill[m], y[m], "o", color=SERIES, ms=5)
    axes(ax[1], "Filled share of its cells", "")
    fig.savefig(f"{TUT}/stream.png", dpi=120)
    ref = np.sqrt(v**2 + 2 * G * (lid - y[m]))
    off, low = 100 * np.abs(u[m] / ref - 1), y[m] < lid - 0.1
    print(f"stream at {t:g} s: speed off free fall by {off[low].max():.1f} % at most from 0.1 m "
          f"below the inlet on, {off.max():.1f} % under it; "
          f"{u[m].max():.2f} m/s at the bottom ({ref.max():.2f})")


def balance(c):
    fed, out, tot = (c.log(n) * [1, WEDGE] for n in ("Fed mass", "Discharged mass", "Total mass"))
    lo, hi = 110, 131                       # Beverloo with C 0.55 to 0.65 (coutoHopper)
    steady = out[:, 0] > T_OPEN + 0.4
    rate = np.polyfit(out[steady, 0], out[steady, 1], 1)[0]
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6), facecolor=SURFACE, layout="constrained")
    t = np.array([T_OPEN + 0.1, out[-1, 0]])
    ax[0].fill_between(t, lo * (t - T_OPEN - 0.1), hi * (t - T_OPEN - 0.1), color=SECOND, alpha=0.25,
                       lw=0, label="Beverloo, 110 to 131 kg/s")
    ax[0].plot(fed[:, 0], fed[:, 1], color=MUTED, lw=2, label="fed")
    ax[0].plot(out[:, 0], out[:, 1], color=SERIES, lw=2, label=f"discharged, {rate:.0f} kg/s")
    ax[0].legend(frameon=False, fontsize=9)
    axes(ax[0], "Mass fed and discharged, whole silo", "time [s]", "kg")
    n = min(map(len, (fed, out, tot)))
    left = tot[:n, 1] - fed[:n, 1] + out[:n, 1]
    ax[1].plot(tot[:, 0], tot[:, 1], color=SERIES, lw=2)
    axes(ax[1], "Mass in the silo", "time [s]", "kg")
    fig.savefig(f"{TUT}/balance.png", dpi=120)
    print(f"fed {fed[-1, 1]:.1f} kg, discharged {out[-1, 1]:.1f} kg at {rate:.1f} kg/s; "
          f"balance {np.ptp(left) / left[0]:.1e} of the fill")


def main():
    c = Case(sys.argv[1] if len(sys.argv) > 1 else os.path.join(TUT, "case"))
    y = c.centres[:, 1]
    x = c.centres[y > y.max() - 1e-4, 0]
    # edge of the inlet: the mesh line nearest to 0.2 m, halfway between two cell centres
    edges = np.convolve(np.unique(x.round(5)), [0.5, 0.5], "valid")
    c.inlet = edges[np.argmin(np.abs(edges - 0.2))]
    snapshots(c, [0.3, 0.6, 1.2, 2.5])
    stream(c, 0.5)
    balance(c)
    d = c.read("rho", c.times[-1]) / np.maximum(c.read("alpha", c.times[-1]), 1e-9)
    heap = (c.read("alpha", c.times[-1]) > 0.99) & (y > 1.0) & (c.centres[:, 0] < 0.45)
    print(f"density of the full cells above the hopper {d[heap].min():.0f} to {d[heap].max():.0f} "
          f"kg/m^3, feed {RHO}")


if __name__ == "__main__":
    main()

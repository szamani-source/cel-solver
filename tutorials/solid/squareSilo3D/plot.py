#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Figures of the squareSilo3D tutorial (numpy, matplotlib, OpenFOAM loaded).

snapshots.png  the quarter of the silo seen from its axis, coloured by speed, before and during
               the discharge: the two near faces are the symmetry planes
checks.png     pressure on the walls at rest against Janssen, and the discharge of the whole
               silo against Beverloo's formula for a square opening
"""

import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402

TUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.environ.get("CELFOAM_DIR", os.path.join(TUT, "../../..")),
                                "tools"))

from case_plot import Case, axes, INK, MUTED, SERIES, SECOND, SURFACE  # noqa: E402

RHO, G, D, MU = 1800, 9.81, 0.001, np.tan(np.radians(20))
SIDE, OUTLET, FILL, T_OPEN = 0.4, 0.12, 0.6, 0.3        # m of the whole silo; s


def grid(c, values):
    """values of the cells as an array [x, y, z]"""
    ix = [np.rint((c.centres[:, i] - c.centres[:, i].min()) / 0.01).astype(int) for i in range(3)]
    a = np.zeros([i.max() + 1 for i in ix])
    a[tuple(ix)] = values
    return a


def beverloo():
    """kg/s: 0.58 rho sqrt(g) (D - 1.4 d)^2.5 of a round opening, times 4/pi for a square"""
    return 4 / np.pi * 0.58 * RHO * np.sqrt(G) * (OUTLET - 1.4 * D) ** 2.5


def janssen(depth, k):
    """pressure on the walls [Pa]; area over perimeter of the square is a quarter of its side"""
    r = SIDE / 4
    return RHO * G * r / MU * (1 - np.exp(-k * MU * depth / r))


def faces(full, colour):
    """The sides of the filled cells that can be seen from above and in front of the axis, as
    corners [x, y, z] and colours; the farthest first, so that near ones cover them"""
    n = np.array(full.shape)
    pad = np.pad(full, 1)
    quads, colours, order = [], [], []
    square = {0: [(0, 0, 0), (0, 1, 0), (0, 1, 1), (0, 0, 1)],      # normal to x, seen from -x
              1: [(0, 1, 0), (1, 1, 0), (1, 1, 1), (0, 1, 1)],      # the top
              2: [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]}      # normal to z, seen from -z
    for axis, step in ((0, -1), (1, 1), (2, -1)):
        beside = np.roll(pad, -step, axis)[1:-1, 1:-1, 1:-1]
        cells = np.argwhere(full & ~beside)
        quads.append(cells[:, None, :] + np.array(square[axis])[None])
        shade = {0: 1.0, 1: 0.8, 2: 0.9}[axis]
        rgb = colour[tuple(cells.T)][:, :3] * shade
        colours.append(rgb)
        order.append(cells[:, 0] + cells[:, 2] - cells[:, 1] / n[1])
    order = np.argsort(-np.concatenate(order), kind="stable")
    return 0.01 * np.concatenate(quads)[order], np.concatenate(colours)[order]


def snapshots(c, times, vmax=1.0):
    fig, ax = plt.subplots(1, len(times), figsize=(8.6, 6.2), facecolor=SURFACE,
                           layout="constrained")
    cmap = plt.get_cmap("viridis")
    for a, t in zip(ax, times):
        full = grid(c, c.read("alpha", c.near(t))) > 0.5
        speed = grid(c, np.linalg.norm(c.read("U", c.near(t)), axis=1))
        quads, colours = faces(full, cmap(np.clip(speed / vmax, 0, 1)))
        # seen along the diagonal of the floor, 20 degrees from above
        across = (quads[..., 0] - quads[..., 2]) / np.sqrt(2)
        away = (quads[..., 0] + quads[..., 2]) / np.sqrt(2)
        up = quads[..., 1] * np.cos(np.radians(20)) + away * np.sin(np.radians(20))
        a.add_collection(PolyCollection(np.stack([across, up], axis=-1), facecolors=colours,
                                        edgecolors=colours, linewidths=0.3))
        a.set(xlim=(-0.16, 0.16), ylim=(-0.01, 0.68), aspect="equal")
        a.set_axis_off()
        a.set_title(f"{float(t):g} s", fontsize=10.5, color=INK)
    ax[1].text(0, -0.03, "the edge in front is the axis of the silo;\n"
               "the quarter is 0.2 x 0.2 m wide and 0.6 m high", ha="center", va="top",
               fontsize=9, color=MUTED)
    cb = fig.colorbar(ScalarMappable(Normalize(0, vmax), cmap), ax=ax, shrink=0.6)
    cb.set_label("speed [m/s]")
    cb.outline.set_visible(False)
    fig.savefig(f"{TUT}/snapshots.png", dpi=120)


def checks(c):
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8), facecolor=SURFACE, layout="constrained")
    s = c.read("sigma", c.near(T_OPEN))
    px, pv = grid(c, -s[:, 0]), grid(c, -s[:, 3])       # wallX is normal to x
    h = 0.01 * np.arange(px.shape[1]) + 0.005
    full = h < FILL
    wall = px[-1].mean(axis=1)                          # mean over the width of the wall
    mean = pv.mean(axis=(0, 2))
    low = full & (h > 0.1) & (h < 0.5)
    k = np.sum(wall[low]) / np.sum(mean[low])
    ref = janssen(FILL - h, k)
    ax[0].plot(1e-3 * wall[full], h[full], color=SERIES, lw=2, label="celFoam, mean over the wall")
    ax[0].plot(1e-3 * ref[full], h[full], "--", color=SECOND, lw=1.6, label=f"Janssen, K = {k:.2f}")
    ax[0].legend(frameon=False, fontsize=9)
    axes(ax[0], "Pressure on the wall before opening", "kPa", "height [m]")
    m = c.log("Discharged mass") * [1, 4]               # four quarters
    steady = m[:, 0] > T_OPEN + 0.2
    rate = np.polyfit(m[steady, 0], m[steady, 1], 1)[0]
    ax[1].plot(m[:, 0], m[:, 1], "o-", ms=4, color=SERIES, lw=2, label=f"celFoam, {rate:.1f} kg/s")
    t = np.array([T_OPEN, m[-1, 0]])
    ax[1].plot(t, beverloo() * (t - T_OPEN), "--", color=SECOND, lw=1.6,
               label=f"Beverloo, {beverloo():.1f} kg/s")
    ax[1].legend(frameon=False, fontsize=9)
    axes(ax[1], "Discharged mass, whole silo", "time [s]", "kg")
    fig.savefig(f"{TUT}/checks.png", dpi=120)
    err = np.abs(wall - ref)[low].max() / ref[low].max()
    # weight of the fill against what floor and walls carry: the mean stress on the lowest cells
    print(f"K = {k:.2f}; wall pressure off Janssen by {100 * err:.1f} % at most between 0.1 and 0.5 m")
    print(f"rate {rate:.2f} kg/s against {beverloo():.2f} from Beverloo ({rate / beverloo():.2f})")
    print(f"vertical stress above the floor {mean[0] / 1e3:.2f} kPa, weight {RHO * G * FILL / 1e3:.2f}")


def main():
    c = Case(TUT)
    snapshots(c, [T_OPEN, 0.6, 1.3])
    checks(c)


if __name__ == "__main__":
    main()

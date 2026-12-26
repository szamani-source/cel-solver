# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Outlet speed and mass flow of the wedgeHopper tutorial against Ngo et al. (2027).

Run after ./Allrun (needs numpy and matplotlib; OpenFOAM sourced for the cell centres):

    python3 plot.py

Writes outlet.png, snapshots.png (speed at four times) and rate.txt.
"""

import os
import re
import subprocess

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED, SURFACE, SERIES = "#1f1f1e", "#898781", "#fcfcfb", "#2a78d6"


def read_internal(path, n=10 ** 9):
    txt = open(path).read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
    if m:
        v = m.group(1).strip("() ").split()
        return np.tile(np.array(v, float), (n, 1)).squeeze()
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*\n?(\d+)\s*\n?\(", txt)
    body = txt[m.end():]
    body = body[:body.index("\n)")]
    return np.array(body.replace("(", " ").replace(")", " ").split(), float).reshape(
        int(m.group(1)), -1).squeeze()


def centres():
    if not os.path.exists(f"{HERE}/0/C"):
        subprocess.run(["postProcess", "-func", "writeCellCentres", "-time", "0"],
                       cwd=HERE, check=True, stdout=subprocess.DEVNULL)
    return read_internal(f"{HERE}/0/C")


def times():
    return sorted((float(d), d) for d in os.listdir(HERE)
                  if re.fullmatch(r"[0-9.]+", d) and os.path.exists(f"{HERE}/{d}/U"))


def mass():
    """time and mass in the mesh [kg] at the write times, from the log"""
    log = open(f"{HERE}/log.celFoam").read()
    b = re.findall(r"Time = ([0-9.e+-]+)  deltaT[^\n]*\n(?:(?!Time = ).)*?"
                   r"Total mass\s+= ([0-9.e+-]+)", log, re.S)
    return np.array(b, float).T


def axes(ax, title, x, y):
    ax.set_facecolor(SURFACE)
    ax.grid(color="#e1e0d9", lw=0.6)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title, loc="left", fontsize=11, color=INK)
    ax.set_xlabel(x)
    ax.set_ylabel(y)


T_OPEN = 0.3


def main():
    paper = np.loadtxt(f"{HERE}/paper.csv", delimiter=",")
    C = centres()
    low = np.flatnonzero(C[:, 1] < C[:, 1].min() + 1e-6)     # the row of cells at the outlet
    tv, v = [], []
    for t, d in times():
        if t >= T_OPEN:
            tv.append(t - T_OPEN)
            v.append(-read_internal(f"{HERE}/{d}/U")[low, 1].mean())
    t, m = mass()
    keep = t > T_OPEN - 1e-6
    t, m = t[keep] - T_OPEN, m[keep]
    tm, q = 0.5 * (t[1:] + t[:-1]), -np.diff(m) / np.diff(t)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), facecolor=SURFACE)
    axes(ax[0], "Outlet speed", "Time after opening [s]", "Mean speed [m/s]")
    axes(ax[1], "Mass flow", "Time after opening [s]", "Half hopper, 25 mm slice [kg/s]")
    for a, i, x, y in ((ax[0], 1, tv, v), (ax[1], 2, tm, q)):
        a.plot(paper[:, 0], paper[:, i], color=MUTED, lw=2, ls=(0, (4, 2)), label="Abaqus (Ngo et al. 2027)")
        a.plot(x, y, color=SERIES, lw=2, marker="o", ms=4, label="celFoam")
        a.set_xlim(0, max(tv))
        a.set_ylim(0, 1.4)
    ax[0].legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(f"{HERE}/outlet.png", dpi=150)

    with open(f"{HERE}/rate.txt", "w") as f:
        f.write("time after opening [s], outlet speed celFoam, Abaqus [m/s]\n")
        for x, y in zip(tv, v):
            f.write(f"{x:.3f} {y:.3f} {np.interp(x, paper[:, 0], paper[:, 1]):.3f}\n")
        f.write("time after opening [s], mass flow celFoam, Abaqus [kg/s]\n")
        for x, y in zip(tm, q):
            f.write(f"{x:.4f} {y:.3f} {np.interp(x, paper[:, 0], paper[:, 2]):.3f}\n")
    print(open(f"{HERE}/rate.txt").read())

    snaps = [d for t, d in times() if min(abs(t - T_OPEN - s) for s in (0.05, 0.1, 0.2, 0.3)) < 1e-6]
    fig, ax = plt.subplots(1, len(snaps), figsize=(3 * len(snaps), 3.3), facecolor=SURFACE,
                           sharey=True, squeeze=False, constrained_layout=True)
    for a, d in zip(ax[0], snaps):
        al, U = read_internal(f"{HERE}/{d}/alpha"), read_internal(f"{HERE}/{d}/U")
        s = al > 0.5
        x, y, w = C[s, 0], C[s, 1], np.hypot(U[s, 0], U[s, 1])
        p = a.scatter(np.r_[-x, x], np.r_[y, y], c=np.r_[w, w], s=42, marker="s", cmap="Blues",
                      vmin=0, vmax=1.4, linewidths=0)
        a.set_aspect("equal")
        a.set_title(f"{float(d) - T_OPEN:.2f} s", loc="left", fontsize=11)
        a.set_xlabel("x [m]")
    ax[0][0].set_ylabel("Height [m]")
    fig.colorbar(p, ax=ax[0].tolist(), label="Speed [m/s]", shrink=0.9, aspect=14)
    fig.savefig(f"{HERE}/snapshots.png", dpi=130)


if __name__ == "__main__":
    main()

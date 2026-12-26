# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Speed across the flatBottomedBin tutorial against Fig. 39 of Ngo et al. (2027).

Run after ./Allrun (needs numpy and matplotlib; OpenFOAM sourced for the cell centres):

    python3 plot.py

Writes speed.png (80 and 120 mm above the outlet, 2.85 s after opening), snapshots.png
(speed and plastic strain) and rate.txt (peak speeds and the flow of the full bin).
"""

import os
import re
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.environ.get("CELFOAM_DIR", os.path.join(HERE, "../../..")),
                                "tools"))
from cell_map import draw_cells  # noqa: E402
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


T_OPEN = 1.0
FULL = 2 * 0.142 / 0.005        # half bin, 5 mm slice -> full bin, 0.142 m deep


def main():
    paper = np.loadtxt(f"{HERE}/paper.csv", delimiter=",")
    C = centres()
    last, d = times()[-1]
    U = read_internal(f"{HERE}/{d}/U")
    speed = np.hypot(U[:, 0], U[:, 1])
    out = open(f"{HERE}/rate.txt", "w")
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), facecolor=SURFACE, sharey=True)
    for a, z, k in ((ax[0], 0.08, 1), (ax[1], 0.12, 4)):
        ys = np.unique(C[:, 1].round(6))
        row = np.flatnonzero(abs(C[:, 1] - ys[abs(ys - z).argmin()]) < 1e-5)
        row = row[np.argsort(C[row, 0])]
        axes(a, f"{1e3 * z:.0f} mm above the outlet", "Distance from the centre [mm]", "Speed [m/s]")
        for j, h in enumerate((7, 6, 5)):
            a.plot(paper[:, 0], paper[:, k + j], color=("#2b2b29", "#898781", "#c3c2b7")[j], lw=1.5,
                   ls=(0, (4, 2)), label=f"Abaqus, {h} mm (Ngo et al. 2027)")
        a.plot(1e3 * C[row, 0], speed[row], color=SERIES, lw=2, label="celFoam, 7 mm")
        a.set_xlim(0, 250)
        a.set_ylim(0)
        out.write(f"{1e3 * z:.0f} mm: peak speed {speed[row].max():.3f} m/s, "
                  f"Abaqus {paper[:, k].max():.3f} (7 mm)\n")
    ax[1].legend(frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{HERE}/speed.png", dpi=150)

    t, m = mass()
    keep = t > T_OPEN - 1e-6
    t, m = t[keep] - T_OPEN, m[keep] * FULL
    for a, b in ((0.2, 0.6), (0.6, 1.4), (1.4, 2.8)):
        if t[-1] >= b:
            out.write(f"mass flow {a} to {b} s after opening: "
                      f"{(np.interp(a, t, m) - np.interp(b, t, m)) / (b - a):.2f} kg/s\n")
    out.close()
    print(open(f"{HERE}/rate.txt").read())

    fig, ax = plt.subplots(1, 2, figsize=(9, 5), facecolor=SURFACE, sharey=True)
    al = read_internal(f"{HERE}/{d}/alpha")
    s = al > 0.5
    for a, f, lab, top in ((ax[0], speed, "Speed [m/s]", 0.8),
                           (ax[1], read_internal(f"{HERE}/{d}/epsPEq"), "Equivalent plastic strain", 3)):
        p = draw_cells(a, HERE, f, show=s, mirror=True, patch="frontAndBack", cmap="Blues",
                       vmin=0, vmax=top)
        a.set_aspect("equal")
        a.set_title(f"{lab}, {last - T_OPEN:.2f} s after opening", loc="left", fontsize=10)
        a.set_xlabel("x [m]")
        fig.colorbar(p, ax=a, shrink=0.9)
    ax[0].set_ylabel("Height [m]")
    fig.tight_layout()
    fig.savefig(f"{HERE}/snapshots.png", dpi=130)


if __name__ == "__main__":
    main()

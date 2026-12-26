# Author: Sia Zamani, first version 2026-11-30, celFoam 2.3.0 of 2026-12-26
"""Plots for the ergunPackedBed tutorial (WP TU.2, gas pack test 1).

Run after ./Allrun (needs numpy and matplotlib):

    python3 plot.py

Writes profile.png (gas pressure up the column against Ergun's law
integrated for a compressible ideal gas), and, if ./Allrun sweep has been
run, speeds.png (inlet pressure against the air speed); results.txt.
"""

import math
import os
import re

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
INK, MUTED, SURFACE, SERIES, SERIES2 = "#1f1f1e", "#6b6b68", "#fcfcfb", "#c2410c", "#2a78d6"
R_AIR, P0, T_GAS = 287.05, 101325.0, 293.15
MU = 1.716e-5 * (T_GAS / 273.15) ** 1.5 * (273.15 + 110.4) / (T_GAS + 110.4)   # Sutherland
RHO_G = P0 / (R_AIR * T_GAS)


def read_internal(path, n):
    """Internal field of an ascii OpenFOAM field file (n values)."""
    txt = open(path).read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
    if m:
        v = m.group(1).strip("() ").split()
        return np.tile(np.array(v, float), (n, 1)).squeeze()
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*\n?(\d+)\s*\n?\(", txt)
    body = txt[m.end():]
    rows = re.findall(r"\(([^()]*)\)|([-+0-9.eE]+)", body[:body.index("\n)")])
    if rows and rows[0][0]:
        return np.array([r[0].split() for r in rows[:n]], float)
    return np.array([r[1] for r in rows[:n]], float)


def patch_gradient(path, patch):
    """Mean gradient of a fixedGradient patch of a field file."""
    txt = open(path).read()
    blk = txt[txt.index(patch, txt.index("boundaryField")):]
    m = re.search(r"gradient\s+(?:uniform\s+([-+0-9.eE]+)|nonuniform\s+List<scalar>\s*\d+\s*\(([^)]*)\))", blk)
    return float(m.group(1)) if m.group(1) else float(np.mean(np.array(m.group(2).split(), float)))


def times(case=HERE):
    """Write times of a case, sorted (as strings)."""
    out = []
    for d in os.listdir(case):
        try:
            if float(d) > 0 and os.path.isfile(f"{case}/{d}/p"):
                out.append(d)
        except ValueError:
            pass
    return sorted(out, key=float)


def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)
    ax.grid(color="#e4e4e0", lw=0.6)


# The case (as system/blockMeshDict and constant/gasProperties)
W, L, NX, NY = 0.05, 0.3, 10, 60
D, E = 0.5e-3, 0.40
A = 150.0 * MU * (1 - E) ** 2 / (E ** 3 * D * D)       # Ergun (1952), viscous
B = 1.75 * (1 - E) / (E ** 3 * D)                        # and inertial terms


def inflow(case):
    txt = open(f"{case}/constant/gasProperties").read()
    return float(re.search(r"bottom\s+([-+0-9.eE]+)\s*;", txt).group(1))


def ergun_p(U, h):
    """Gauge pressure at height h: p^2 = p0^2 + 2 R T (a m + b m^2)(L - h)."""
    m = RHO_G * U
    return np.sqrt(P0 ** 2 + 2 * R_AIR * T_GAS * (A * m + B * m * m) * (L - h)) - P0


def inlet(case):
    t = times(case)[-1]
    p = read_internal(f"{case}/{t}/p", NX * NY).reshape(NY, NX)
    return float(p[0].mean() + patch_gradient(f"{case}/{t}/p", "bottom") * L / NY / 2), p


def main():
    U = inflow(HERE)
    pin, p = inlet(HERE)
    y = (np.arange(NY) + 0.5) * L / NY
    ref = ergun_p(U, 0.0)
    lines = [f"U = {U:g} m/s: inlet {pin:.3f} Pa, Ergun {ref:.3f} Pa ({100 * (pin / ref - 1):+.4f} %)"]

    fig, ax = plt.subplots(figsize=(6, 4.2), dpi=150)
    fig.patch.set_facecolor(SURFACE)
    style(ax)
    hh = np.linspace(0, L, 200)
    ax.plot(ergun_p(U, hh), hh * 1e3, color=INK, lw=1.2, ls="--", label="Ergun (1952), compressible")
    ax.plot(p.mean(axis=1), y * 1e3, "o", ms=3.5, color=SERIES, label="celFoam, cell centres")
    ax.set_xlabel("gauge pressure p [Pa]")
    ax.set_ylabel("height above the floor [mm]")
    ax.legend(frameon=False, fontsize=9)
    ax.set_title(f"Air at {U:g} m/s through 0.5 mm sand: inlet {100 * (pin / ref - 1):+.3f} % of Ergun",
                 fontsize=10, color=INK, loc="left")
    fig.tight_layout()
    fig.savefig(f"{HERE}/profile.png")

    sweep = f"{HERE}/sweep"
    if os.path.isdir(sweep):
        rows = []
        for d in sorted(os.listdir(sweep)):
            c = f"{sweep}/{d}"
            if times(c):
                u = inflow(c)
                rows.append((u, inlet(c)[0], ergun_p(u, 0.0)))
        rows.append((U, pin, ref))
        rows = np.array(sorted(rows))
        for u, a, b in rows:
            lines.append(f"U = {u:g} m/s: inlet {a:.3f} Pa, Ergun {b:.3f} Pa ({100 * (a / b - 1):+.4f} %)")
        fig, ax = plt.subplots(figsize=(6, 4.2), dpi=150)
        fig.patch.set_facecolor(SURFACE)
        style(ax)
        uu = np.linspace(0, rows[:, 0].max() * 1.05, 200)
        ax.plot(uu, ergun_p(uu, 0.0), color=INK, lw=1.2, ls="--", label="Ergun (1952)")
        ax.plot(uu, ergun_p(uu, 0.0) * 0 + A * uu * L, color=MUTED, lw=1.0, ls=":",
                label="viscous term only (Darcy)")
        ax.plot(rows[:, 0], rows[:, 1], "o", ms=6, color=SERIES, label="celFoam")
        ax.set_xlabel("superficial air speed U [m/s]")
        ax.set_ylabel("inlet gauge pressure [Pa]")
        ax.legend(frameon=False, fontsize=9)
        worst = np.abs(rows[:, 1] / rows[:, 2] - 1).max()
        ax.set_title(f"Pressure drop over the 0.3 m bed: within {100 * worst:.3f} % of Ergun",
                     fontsize=10, color=INK, loc="left")
        fig.tight_layout()
        fig.savefig(f"{HERE}/speeds.png")
    msg = "\n".join(lines) + "\n"
    open(f"{HERE}/results.txt", "w").write(msg)
    print(msg, end="")


if __name__ == "__main__":
    main()

# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Outlet flow and wall stress of the conicalSilo tutorial against Ngo et al. (2027).

Run after ./Allrun (needs numpy and matplotlib; OpenFOAM sourced for the cell centres):

    python3 plot.py

Writes outlet.png (mass flow, outlet speed and density, Fig. 44), wall-stress.png (stress
normal to the wall 0.05 s after opening, Fig. 42, and in steady flow, with the silo theory of
Janssen and Walters), snapshots.png and rate.txt.
"""

import os
import re
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TUT = os.path.dirname(os.path.abspath(__file__))
HERE = os.path.join(TUT, "case")
INK, MUTED, SURFACE, SERIES = "#1f1f1e", "#898781", "#fcfcfb", "#2a78d6"
THEORY = "#eb6834"
sys.path.insert(0, os.path.join(os.environ.get("CELFOAM_DIR", os.path.join(TUT, "../../..")),
                                "tools"))
from cell_map import draw_cells  # noqa: E402
from conical_silo_theory import ConicalSilo  # noqa: E402  (decision 0169)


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


T_OPEN = 0.5
SLICES = 360 / 5                # the 5 deg wedge -> the whole silo
R, R_OUT, H = 0.5, 0.175, 0.325 / np.tan(np.radians(34.3))   # m: cylinder, outlet, cone height
SPAN = 0.1                      # m, length of wall over which the paper averages the stress


def wall_stress(r, y, sigma, alpha):
    """Height and stress normal to the wall [kPa] in the outermost cell of every row"""
    b = np.radians(34.3)
    n = np.where((y > H)[:, None], [[1.0, 0.0]], [[np.cos(b), -np.sin(b)]])
    gap = np.where(y > H, R - r, (R_OUT + y * np.tan(b) - r) * np.cos(b))
    sn = -(sigma[:, 0] * n[:, 0] ** 2 + 2 * sigma[:, 1] * n[:, 0] * n[:, 1]
           + sigma[:, 3] * n[:, 1] ** 2) / 1e3
    cells = np.flatnonzero((gap > 0) & (gap < 0.018) & (alpha > 0.5) & (y > 0))
    level = np.linspace(0, y[cells].max(), 160)
    band = np.digitize(y[cells], level)
    p = np.array([(y[cells[band == i]].mean(), sn[cells[band == i]].mean())
                  for i in np.unique(band)])
    return p[np.argsort(p[:, 0])]


def averaged(p, span=SPAN):
    z = np.arange(p[0, 0], p[-1, 0], 0.005)
    v = np.interp(z, p[:, 0], p[:, 1])
    k = int(span / 0.005) // 2
    v = np.pad(v, k, mode="reflect")
    return z, np.convolve(v, np.ones(2 * k + 1) / (2 * k + 1), "valid")


def theory(rate, rise, drained):
    """Height and stress normal to the wall [kPa] after Janssen (cylinder) and Walters (cone)
    for a discharge rate [kg/s], its rise [kg/s2] and the mass drained so far [kg]"""
    silo = ConicalSilo(R=R, Rout=R_OUT, angle=34.3, Hcyl=2.0 - drained / (856.0 * np.pi * R ** 2),
                       rho=856.0, mu=0.2, phi=31.63, model="dp")
    y, _, _, normal = silo.stresses(rate, rise)
    return y, normal / 1e3


def main():
    C = centres()
    r, y = np.hypot(C[:, 0], C[:, 2]), C[:, 1]
    out = open(f"{TUT}/rate.txt", "w")

    # outlet: mass flow from the mass in the silo, speed and density in the outlet row
    paper = np.loadtxt(f"{TUT}/paper-outlet.csv", delimiter=",")
    t, m = mass()
    t, i = np.unique(t, return_index=True)
    m = m[i] * SLICES
    tm = np.arange(0.02, t[-1] - T_OPEN - 0.02, 0.02)
    flow = [(np.interp(T_OPEN + a - 0.02, t, m) - np.interp(T_OPEN + a + 0.02, t, m)) / 0.04
            for a in tm]
    ys = np.unique(y[r < 0.1].round(4))
    row = np.flatnonzero((abs(y - ys[abs(ys - 0.002).argmin()]) < 2.5e-3) & (r < R_OUT))
    row = row[np.argsort(r[row])]
    w = r[row] * np.gradient(r[row])
    w /= w.sum()
    series = []
    for a, d in times():
        if a > T_OPEN + 1e-6:
            U = read_internal(f"{HERE}/{d}/U")
            solid = read_internal(f"{HERE}/{d}/alpha") * read_internal(f"{HERE}/{d}/rho")
            series.append((a - T_OPEN, -(U[row, 1] * w).sum(), (solid[row] * w).sum()))
    series = np.array(series)
    fig, ax = plt.subplots(1, 3, figsize=(13, 4), facecolor=SURFACE)
    for a, k, title, unit in ((ax[0], 1, "Mass flow", "kg/s"), (ax[1], 2, "Outlet speed", "m/s"),
                              (ax[2], 3, "Outlet density", "kg/m\u00b3")):
        axes(a, title, "Time after opening [s]", f"{title} [{unit}]")
        a.plot(paper[:, 0], paper[:, k], color="#2b2b29", lw=1.5, ls=(0, (4, 2)),
               label="Abaqus (Ngo et al. 2027)")
        if k == 1:
            a.plot(tm, flow, color=SERIES, lw=2, label="celFoam, 12 mm")
        else:
            a.plot(series[:, 0], series[:, k - 1], color=SERIES, lw=2, marker="o", ms=5,
                   label="celFoam, 12 mm")
        a.set_xlim(0, 0.5)
        a.set_ylim(*((0, None) if k < 3 else (600, 900)))
    ax[0].legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(f"{TUT}/outlet.png", dpi=150)
    for a in (0.1, 0.2, 0.3, 0.4):
        if tm[-1] >= a:
            out.write(f"mass flow {a} s after opening: {np.interp(a, tm, flow):.0f} kg/s, "
                      f"Abaqus {np.interp(a, paper[:, 0], paper[:, 1]):.0f}\n")

    # wall stress 0.05 s after opening, and the mean of the outputs in steady flow
    ref = np.loadtxt(f"{TUT}/paper-wall.csv", delimiter=",")
    m0 = np.interp(T_OPEN, t, m)

    def panel(ax, found, title, moment, rise, curve=None):
        sigma = np.mean([read_internal(f"{HERE}/{d}/sigma") for d in found], axis=0)
        alpha = np.min([read_internal(f"{HERE}/{d}/alpha") for d in found], axis=0)
        p = wall_stress(r, y, sigma, alpha)
        z, v = averaged(p)
        axes(ax, title, "Stress normal to the wall [kPa]", "Height above the outlet [m]")
        ax.plot(p[:, 1], p[:, 0], color="#9ec5f4", lw=1.2, label="celFoam, each wall cell")
        if curve is not None:
            ax.plot(curve[:, 1], curve[:, 0], color="#2b2b29", lw=1.5, ls=(0, (4, 2)),
                    label="Abaqus (Ngo et al. 2027)")
        yt, st = theory(np.interp(moment, tm, flow), rise, m0 - np.interp(T_OPEN + moment, t, m))
        ax.plot(st, yt, color=THEORY, lw=1.5, ls=(0, (1, 1.2)), label="Theory (Janssen, Walters)")
        ax.plot(v, z, color=SERIES, lw=2, label=f"celFoam, averaged over {1e3 * SPAN:.0f} mm")
        ax.set_xlim(0)
        ax.set_ylim(0, 2.5)
        return v

    a, d = min(times(), key=lambda q: abs(q[0] - T_OPEN - 0.05))
    steady = [d for a, d in times() if a > T_OPEN + 0.249]
    fig, b = plt.subplots(1, 2 if steady else 1, figsize=(10.4 if steady else 5.4, 6.4),
                          facecolor=SURFACE, squeeze=False)
    rise = (np.interp(0.06, tm, flow) - np.interp(0.04, tm, flow)) / 0.02
    v = panel(b[0, 0], [d], "Wall stress 0.05 s after opening", 0.05, rise, ref)
    if steady:
        last = times()[-1][0] - T_OPEN
        panel(b[0, 1], steady, f"Mean from 0.25 to {last:.2f} s after opening",
              0.5 * (0.25 + last), 0.0)
    b[0, 0].legend(frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{TUT}/wall-stress.png", dpi=150)
    out.write(f"peak wall stress (averaged over {1e3 * SPAN:.0f} mm): {v.max():.1f} kPa, "
              f"Abaqus {ref[:, 1].max():.1f}\n")
    out.close()
    print(open(f"{TUT}/rate.txt").read())

    fig, ax = plt.subplots(1, 2, figsize=(9, 8), facecolor=SURFACE, sharey=True)
    last, d = times()[-1]
    s = (read_internal(f"{HERE}/{d}/alpha") > 0.5) & (r < np.where(y > H, R, R_OUT + 0.6822 * y))
    speed = np.linalg.norm(read_internal(f"{HERE}/{d}/U"), axis=1)
    press = -read_internal(f"{HERE}/{d}/sigma")[:, [0, 3, 5]].mean(axis=1) / 1e3
    for a, f, lab, top in ((ax[0], speed, "Speed [m/s]", 1.5), (ax[1], press, "Pressure [kPa]", 20)):
        q = draw_cells(a, HERE, f, show=s, mirror=True, cmap="Blues", vmin=0, vmax=top)
        a.set_aspect("equal")
        a.set_title(f"{lab}, {last - T_OPEN:.2f} s after opening", loc="left", fontsize=10)
        a.set_xlabel("Radius [m]")
        fig.colorbar(q, ax=a, shrink=0.7)
    ax[0].set_ylabel("Height above the outlet [m]")
    fig.tight_layout()
    fig.savefig(f"{TUT}/snapshots.png", dpi=130)


if __name__ == "__main__":
    main()

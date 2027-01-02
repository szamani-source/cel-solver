# Author: Sia Zamani, first version 2027-01-02, celFoam 2.4.0 of 2026-12-31
"""Stress and outflow of the largeSilo tutorial, with the cure for the swings (case) and without it (usual).

Run after ./Allrun (needs numpy and matplotlib; OpenFOAM sourced for the cell centres):

    python3 plot.py

Writes swings.png (vertical stress of two levels of the hopper over time, mean and swing over
the height), wall-stress.png (stress normal to the wall, with Janssen, Walters and Jenike),
snapshots.png and table.txt.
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
sys.path.insert(0, os.path.join(os.environ.get("CELFOAM_DIR", os.path.join(TUT, "../../..")), "tools"))
from cell_map import draw_cells  # noqa: E402
from conical_silo_theory import ConicalSilo  # noqa: E402  (decision 0169)

INK, SURFACE, THEORY = "#1f1f1e", "#fcfcfb", "#2b2b29"
RUNS = {"usual": ("without the cure", "#eb6834"), "case": ("slowFlowMin 0.1", "#2a78d6")}
SLICES = 360 / 5                                # the 5 deg wedge -> the whole silo
R, R_OUT, BETA, H_CYL, RHO, MU, PHI = 2.0, 0.2, 25.0, 8.0, 1370.0, 0.40, 36.0
H = (R - R_OUT) / np.tan(np.radians(BETA))      # height of the cone [m]
COLUMNS = 12                                    # mesh: columns in celSetup.yaml; blockMesh numbers the cells row by row
T_OPEN = 1.0
SKIP = 0.5                                      # the flow builds up: means start this long after the opening [s]
LEVELS = (1.0, 2.0)                             # heights of the curves over time [m]
TABLE = (0.5, 1.0, 1.5, 2.0, 3.0)               # heights of the table [m]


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


class Run:
    """One of the two runs: rows of cells, vertical stress of each row over time, outflow"""

    def __init__(self, name):
        self.dir = d = os.path.join(TUT, name)
        for f, func in (("C", "writeCellCentres"), ("V", "writeCellVolumes")):
            if not os.path.exists(f"{d}/0/{f}"):
                subprocess.run(["postProcess", "-func", func, "-time", "0"], cwd=d, check=True,
                               stdout=subprocess.DEVNULL)
        C, V = read_internal(f"{d}/0/C"), read_internal(f"{d}/0/V")
        self.r, self.y = np.hypot(C[:, 0], C[:, 2]), C[:, 1]
        self.wall = np.where(self.y > H, R, R_OUT + self.y * np.tan(np.radians(BETA)))
        self.times = sorted((float(t), t) for t in os.listdir(d)
                            if re.fullmatch(r"[0-9.]+", t) and os.path.exists(f"{d}/{t}/U"))
        inside = (self.r < self.wall) & (self.y > 0)
        number = np.arange(len(V)) // COLUMNS               # the cells outside the wall come last
        first, n = number[inside].min(), np.ptp(number[inside]) + 1
        self.row = row = number - first
        self.inside = inside
        self.rows = (np.bincount(row[inside], V[inside] * self.y[inside], n)
                     / np.bincount(row[inside], V[inside], n))
        self.t = np.array([t for t, _ in self.times]) - T_OPEN
        self.syy = np.full((len(self.t), len(self.rows)), np.nan)
        for i, (_, t) in enumerate(self.times):
            s, a = read_internal(f"{d}/{t}/sigma", len(V)), read_internal(f"{d}/{t}/alpha", len(V))
            k = inside & (a > 0.5)
            w = np.bincount(row[k], V[k], n)
            self.syy[i] = -np.bincount(row[k], V[k] * s[k][:, 3], n) / np.where(w > 0, w, np.nan) / 1e3
        log = open(f"{d}/log.celFoam").read()
        b = np.array(re.findall(r"Time = ([0-9.e+-]+)  deltaT[^\n]*\n(?:(?!Time = ).)*?"
                                r"Total mass\s+= ([0-9.e+-]+)", log, re.S), float)
        _, i = np.unique(b[:, 0], return_index=True)
        self.tm, self.m = b[i, 0] - T_OPEN, b[i, 1] * SLICES
        self.late = self.t > SKIP - 1e-6
        self.rate = (np.interp(SKIP, self.tm, self.m) - self.m[-1]) / (self.tm[-1] - SKIP)

    def level(self, z):
        return int(np.argmin(abs(self.rows - z)))

    def swings(self):
        """Mean over time and standard deviation (a straight trend removed) of every row"""
        v, k = self.syy[self.late], self.t[self.late]
        mean = v.mean(0)
        res = v - np.array([np.polyval(np.polyfit(k, c, 1), k) if np.isfinite(c).all() else c for c in v.T]).T
        return mean, res.std(0)

    def wall_normal(self, pick):
        """Height and stress normal to the wall [kPa] in the outermost cell of every row, mean over `pick`"""
        b = np.radians(BETA)
        s = np.mean([read_internal(f"{self.dir}/{t}/sigma") for t in pick], axis=0)
        a = np.min([read_internal(f"{self.dir}/{t}/alpha") for t in pick], axis=0)
        n = np.where((self.y > H)[:, None], [[1.0, 0.0]], [[np.cos(b), -np.sin(b)]])
        sn = -(s[:, 0] * n[:, 0] ** 2 + 2 * s[:, 1] * n[:, 0] * n[:, 1] + s[:, 3] * n[:, 1] ** 2) / 1e3
        out = []
        for i, z in enumerate(self.rows):
            k = np.flatnonzero((self.row == i) & self.inside & (a > 0.5))
            if len(k):
                out.append((z, sn[k[np.argmax(self.r[k])]]))
        return np.array(out)


def axes(ax, title, x, y):
    ax.set_facecolor(SURFACE)
    ax.grid(color="#e1e0d9", lw=0.6)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title, loc="left", fontsize=11, color=INK)
    ax.set_xlabel(x)
    ax.set_ylabel(y)


def main():
    runs = {n: Run(n) for n in RUNS}
    silo = ConicalSilo(R=R, Rout=R_OUT, angle=BETA, Hcyl=H_CYL, rho=RHO, mu=MU, phi=PHI, model="dp")
    yt, section, _, normal = silo.stresses(runs["case"].rate, 0.0)
    yj = np.linspace(0.0, 0.55 * H, 50)                 # the radial stress field holds in the lower half of the cone
    jenike, _, jenike_wall = silo.radial(yj)

    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.6), facecolor=SURFACE)
    for a, z in zip(ax, LEVELS):
        axes(a, f"Vertical stress {z:.0f} m above the outlet", "Time after the opening [s]", "Stress [kPa]")
        for n, run in runs.items():
            k = run.t > -0.2
            a.plot(run.t[k], run.syy[k, run.level(z)], color=RUNS[n][1], lw=1.8, label=RUNS[n][0])
        a.axhline(np.interp(z, yt, section) / 1e3, color=THEORY, lw=1.4, ls=(0, (4, 2)), label="theory (Walters)")
        a.axhline(np.interp(z, yj, jenike) / 1e3, color=THEORY, lw=1.6, ls=(0, (1, 1.5)), label="theory (Jenike)")
        a.set_ylim(0)
    a = ax[2]
    axes(a, f"Mean and swing from {SKIP:g} s on", "Vertical stress [kPa]", "Height above the outlet [m]")
    for n, run in runs.items():
        mean, dev = run.swings()
        k = run.rows < H
        a.fill_betweenx(run.rows[k], (mean - dev)[k], (mean + dev)[k], color=RUNS[n][1], alpha=0.25, lw=0)
        a.plot(mean[k], run.rows[k], color=RUNS[n][1], lw=1.8)
    a.plot(section / 1e3, yt, color=THEORY, lw=1.4, ls=(0, (4, 2)))
    a.plot(jenike / 1e3, yj, color=THEORY, lw=1.6, ls=(0, (1, 1.5)))
    a.set_xlim(0, 1.15 * np.nanmax([(r.swings()[0] + r.swings()[1])[r.rows < H].max() for r in runs.values()]))
    a.set_ylim(0, H)
    ax[0].legend(frameon=False, fontsize=9, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{TUT}/swings.png", dpi=150)

    fig, ax = plt.subplots(1, 2, figsize=(10.4, 6.4), facecolor=SURFACE, sharey=True)
    last = max((q for q in runs["case"].times if q[0] <= T_OPEN + 1e-6), key=lambda q: q[0])[1]
    for a, title, pick in ((ax[0], "At rest, before the opening", lambda run: [last]),
                           (ax[1], f"Emptying, mean from {SKIP:g} s on",
                            lambda run: [t for (x, t) in run.times if x > T_OPEN + SKIP - 1e-6])):
        axes(a, title, "Stress normal to the wall [kPa]", "Height above the outlet [m]")
        for n, run in runs.items():
            p = run.wall_normal(pick(run))
            a.plot(p[:, 1], p[:, 0], color=RUNS[n][1], lw=1.8, label=RUNS[n][0])
        if a is ax[0]:
            fe = np.loadtxt(f"{TUT}/finite-elements.txt")
            a.plot(fe[:, 1], fe[:, 0], color=THEORY, lw=1.4, ls=(0, (1, 1.5)), label="finite elements")
        k = yt > H if a is ax[0] else yt > -1           # Walters holds for sand that flows
        a.plot(normal[k] / 1e3, yt[k], color=THEORY, lw=1.4, ls=(0, (4, 2)),
               label="theory (Janssen)" if a is ax[0] else "theory (Janssen, Walters)")
        if a is ax[1]:
            a.plot(jenike_wall / 1e3, yj, color=THEORY, lw=1.6, ls=(0, (1, 1.5)), label="theory (Jenike)")
        a.set_xlim(0)
        a.set_ylim(0, H + H_CYL)
    for a in ax:
        a.legend(frameon=False, fontsize=9, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{TUT}/wall-stress.png", dpi=150)

    with open(f"{TUT}/table.txt", "w") as out:
        out.write(f"vertical stress of the hopper, mean over the row [kPa], {SKIP:g} to {runs['case'].t[-1]:g} s after the opening\n")
        out.write("height [m]" + "".join(f"{z:>14.1f}" for z in TABLE) + "   median swing   outflow [kg/s]\n")
        for n, run in runs.items():
            mean, dev = run.swings()
            k = run.rows < H
            out.write(f"{n:<10}" + "".join(f"{mean[run.level(z)]:8.1f} +-{dev[run.level(z)]:4.1f}" for z in TABLE)
                      + f"{100 * np.median(dev[k] / mean[k]):12.0f} % {run.rate:12.0f}\n")
        out.write("Walters   " + "".join(f"{np.interp(z, yt, section) / 1e3:8.1f}      " for z in TABLE)
                  + f"{silo.beverloo():27.0f} (Beverloo, C 0.58)\n")
        out.write("Jenike    " + "".join(f"{np.interp(z, yj, jenike) / 1e3:8.1f}      " if z < yj[-1] else f"{'-':>8}      "
                                         for z in TABLE) + "\n")
    print(open(f"{TUT}/table.txt").read())

    fig, ax = plt.subplots(1, 2, figsize=(9, 9), facecolor=SURFACE, sharey=True)
    for a, (n, run) in zip(ax, runs.items()):
        t, d = run.times[-1]
        s = (read_internal(f"{run.dir}/{d}/alpha") > 0.5) & (run.r < run.wall) & (run.y > 0)
        v = -read_internal(f"{run.dir}/{d}/sigma")[:, 3] / 1e3
        q = draw_cells(a, run.dir, v, show=s, mirror=True, cmap="Blues", vmin=0, vmax=60)
        a.set_aspect("equal")
        a.set_title(f"{RUNS[n][0]}\n{t - T_OPEN:.2f} s after the opening", loc="left", fontsize=10)
        a.set_xlabel("Radius [m]")
    ax[0].set_ylabel("Height above the outlet [m]")
    fig.colorbar(q, ax=ax, shrink=0.6, label="Vertical stress [kPa]")
    fig.savefig(f"{TUT}/snapshots.png", dpi=130, bbox_inches="tight")


if __name__ == "__main__":
    main()

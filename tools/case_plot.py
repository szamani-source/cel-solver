# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Reading and drawing celFoam cases in the tutorials' plot.py scripts (numpy, matplotlib):

    from case_plot import Case, axes, INK, SERIES
    c = Case("case")
    c.times                       write times, as folder names, in order
    c.read("sigma", c.times[-1])  a field, one row per cell (xx xy xz yy yz zz for sigma)
    c.centres                     cell centres [m]
    c.log(r"Plastic heat")        values printed in log.celFoam under a name, with their time
    c.forces("footing")           t [s] and force of the material on a body [N] (x, y, z)
    c.outline("footing", t)       outline of a body at a write time, x and y [m], for a plot
    c.draw(ax, values, show=...)  colours the cells (cell_map.draw_cells)

Works on ASCII fields of one-processor runs; after a parallel run call reconstructPar first
(Case does it if the time folders are missing).
"""

import os
import re
import subprocess

import numpy as np

from cell_map import draw_cells

INK, MUTED, SURFACE, SERIES, SECOND = "#1f1f1e", "#898781", "#fcfcfb", "#2a78d6", "#eb6834"


def read_field(path, n=None):
    txt = open(path).read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
    if m:
        v = np.array(m.group(1).strip("() ").split(), float)
        return np.tile(v, (n or 1, 1)).squeeze()
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*\n?(\d+)\s*\n?\(", txt)
    body = txt[m.end():]
    body = body[:body.index("\n)")]
    return np.array(body.replace("(", " ").replace(")", " ").split(), float).reshape(
        int(m.group(1)), -1).squeeze()


def axes(ax, title="", x="", y=""):
    ax.set_facecolor(SURFACE)
    ax.grid(color="#e1e0d9", lw=0.6)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(title, loc="left", fontsize=10.5, color=INK)
    ax.set_xlabel(x)
    ax.set_ylabel(y)


class Case:
    def __init__(self, path):
        self.path = path
        self._centres = None
        if not self._times() and os.path.isdir(f"{path}/processor0"):
            subprocess.run(["reconstructPar"], cwd=path, check=True, stdout=subprocess.DEVNULL)
        self.times = self._times()

    def _times(self):
        t = [d for d in os.listdir(self.path) if re.fullmatch(r"[0-9.]+(e-?\d+)?", d)
             and os.path.exists(f"{self.path}/{d}/U")]
        return sorted(t, key=float)

    def near(self, t):
        """the write time nearest to t"""
        return min(self.times, key=lambda d: abs(float(d) - t))

    @property
    def centres(self):
        if self._centres is None:
            f = f"{self.path}/0/C"
            if not os.path.exists(f):
                subprocess.run(["postProcess", "-func", "writeCellCentres", "-time", "0"],
                               cwd=self.path, check=True, stdout=subprocess.DEVNULL)
            self._centres = read_field(f)
        return self._centres

    def read(self, name, time):
        return read_field(f"{self.path}/{time}/{name}", len(self.centres))

    def log(self, name):
        """[t, value] of a line 'name = value' of log.celFoam, from its write times. After a
        restart the values of the part that was run again replace the first ones."""
        rows, t, first = {}, 0.0, None
        with open(f"{self.path}/log.celFoam") as f:
            for line in f:
                if line.startswith("Create time"):
                    t = None                            # the next run starts: time not known yet
                elif line.startswith("Time = "):
                    new = float(line.split()[2])
                    if t is None:
                        start = new - float(line.split()[5])
                        rows = {k: v for k, v in rows.items() if k < start - 1e-9}
                        if first is not None:
                            rows[start] = first
                        first = None
                    t = new
                elif re.match(name + r"\s*=", line):
                    value = float(line.split("=")[1].split()[0])
                    if t is None:
                        first = value
                    else:
                        rows[t] = value
        return np.array(sorted(rows.items()))

    def forces(self, body):
        f = f"{self.path}/postProcessing/bodyForces.dat"
        k = open(f).readline().split().index(f"{body}_Fx") - 1
        d = np.loadtxt(f)
        return d[:, 0], d[:, k:k + 3]

    def motion(self, body):
        """Rows t, centre (3), rotation matrix (9), velocity (3), angular velocity (3)"""
        return np.loadtxt(f"{self.path}/postProcessing/rigidBodies/{body}.dat")

    def outline(self, body, time):
        """The corners of the body's front side in order, x and y [m]"""
        f = f"{self.path}/postProcessing/rigidBodies/{time}/{body}.stl"
        if not os.path.exists(f):
            f = f"{self.path}/constant/triSurface/{body}.stl"
        v = np.array([re.findall(r"vertex (\S+) (\S+) (\S+)", open(f).read())], float)[0]
        edges = {}
        tri = v.reshape(-1, 3, 3)
        zMax = v[:, 2].max()
        for a in tri[(np.abs(tri[:, :, 2] - zMax) < 1e-5).all(axis=1)]:
            p = [tuple(q[:2].round(8)) for q in a]
            for i in range(3):
                e = (p[i], p[(i + 1) % 3])
                if e[::-1] in edges:
                    del edges[e[::-1]]
                else:
                    edges[e] = 1
        follow = {a: b for a, b in edges}
        path = [next(iter(follow))]
        while follow and path[-1] in follow:
            path.append(follow.pop(path[-1]))
        return np.array(path)

    def draw(self, ax, values, **style):
        sides = open(f"{self.path}/constant/polyMesh/boundary").read()
        style.setdefault("patch", "frontAndBack" if "frontAndBack" in sides else "front")
        pc = draw_cells(ax, self.path, values, **style)
        ax.set_aspect("equal")
        return pc


def running_mean(t, v, width):
    """v averaged over `width` in t round each point (uneven steps allowed)"""
    s = np.r_[0, np.cumsum(0.5 * (v[1:] + v[:-1]) * np.diff(t))]
    a, b = np.clip(t - width / 2, t[0], t[-1]), np.clip(t + width / 2, t[0], t[-1])
    return (np.interp(b, t, s) - np.interp(a, t, s)) / np.maximum(b - a, 1e-30)

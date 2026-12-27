# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
"""Numbers and pictures of the manual's page "Couto silo validation".

    python3 tests/hopper/validation_page.py OUTDIR STANDARD [FINE]

STANDARD and FINE are the case folders of the tutorial coutoHopper, for example
tutorials/solid/coutoHopper/run/couto_dp_aligned_buffered of `./Allrun dp` and of
`./Allrun dp fine` (keep the two runs in separate copies of the tutorial). It reads
the text files of the runs, celFoam is not needed. Run one copy at a time: the reader leaves its
table cells.dat in the case folder.

Prints, for each mesh, what the tables of the page hold: discharge rate, load cells at rest
and in discharge (maximum and mean), speeds at six heights 0.5 s after opening. Writes
OUTDIR/wall-stress.png (stress normal to the wall over the height: at rest, in discharge, and
0.5 s after opening beside Zheng and Yu's Abaqus CEL), OUTDIR/velocity-radius.png,
OUTDIR/corner.png (vertical stress beside the wall near the corner, 0.1 s after opening) and,
for the tutorial's page, OUTDIR/snapshots.png (mean pressure and speed of the finest run at
five times) and OUTDIR/discharge.png (mass in the silo and discharge rate).
"""
import csv
import math
import os
import sys

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "..", "tools")]
import buffered_case as bc  # noqa: E402
import final_report as fr  # noqa: E402
import hopper_case as hc  # noqa: E402
import hopper_pressure_checks as hp  # noqa: E402
import plot_snapshots as ps  # noqa: E402
from conical_silo_theory import ConicalSilo  # noqa: E402

INK, SOFT, GRID = "#191919", "#666666", "#e4e4e2"
COLOR = {"Fine": "#2a78d6", "Standard": "#1baf7a"}
SIZE = {"Fine": "4 mm", "Standard": "12 mm"}
MEASURED = "#e34948"
HEIGHTS = [("Upper cylinder", 1.50), ("Middle of the cylinder", 1.00), ("Above the corner", 0.60),
           ("Upper hopper", 0.40), ("Middle of the hopper", 0.20), ("Outlet", 0.03)]
R, R_OUT, CORNER = hc.COUTO["R"], hc.COUTO["Rout"], hc.hopper_geometry(hc.COUTO)[1]
COS = math.cos(math.radians(hc.THETA))
bc.R_TRANS = float(os.environ.get("CEL_R_TRANS", 0.002))      # the sharp corner, as hopper_pressure_checks.py


def curve(p):
    """rows (y, kPa) of hc.wall_pressures: one value for each height"""
    y = np.round(p[:, 0], 3)
    u = np.unique(y)
    return u, np.array([p[y == v, 1].mean() for v in u])


def radius_at(y):
    return R if y > CORNER else R_OUT + y * (R - R_OUT) / CORNER


def speeds(path, name, y0, n=26):
    """(radius, downward speed): means over rings of the band y0 +- 15 mm; the rows of the mesh lean"""
    a = hp.read_cells(path, name)
    a = a[(a[:, 2] > 0.5) & (np.abs(a[:, 1] - y0) < 0.015)]
    r = a[:, 0] / COS
    edges = np.linspace(0, radius_at(y0), n + 1)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        i = (r >= lo) & (r < hi)
        if i.any():
            out.append((r[i].mean(), -a[i, 5].mean()))
    return np.array(out)


def style(ax, title):
    ax.set_title(title, loc="left", fontsize=11, color=INK)
    ax.grid(color=GRID, lw=0.8)
    ax.tick_params(colors=SOFT, length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def corner_column(path, name):
    """(height, vertical stress in kPa) of the material within 12 mm of the wall, weighted by volume"""
    a = hp.read_cells(path, name)
    r = a[:, 0] / COS
    wall = np.where(a[:, 1] > CORNER, R, R_OUT + a[:, 1] * (R - R_OUT) / CORNER)
    i = (a[:, 2] > 0.5) & (wall - r > 0) & (wall - r < 0.012) & (a[:, 10] > 0.2)
    y = np.round(a[i, 1] / 0.012) * 0.012
    u = np.unique(y)
    w = a[i, 10]
    return u, np.array([np.average(-a[i, 7][y == v], weights=w[y == v]) / 1e3 for v in u])


def snapshots(path, png, after=(0, 0.1, 0.25, 0.5, 1.0)):
    """mean pressure (top) and speed (bottom) on the mesh, mirrored about the axis"""
    polys, centres = ps.mesh_polys(path)
    both = polys + [q * np.array([-1.0, 1.0]) for q in polys]
    shell = bc.shell_polygon(dict(hc.COUTO), y_top=2.5)
    fig, axes = plt.subplots(2, len(after), figsize=(14.4, 12.0), sharex=True, sharey=True, layout="constrained")
    for j, dt in enumerate(after):
        a = hp.read_cells(path, f"cells_{fr.T_OPEN + dt:g}")
        k = ps.match(centres, a)
        full = (a[k, 2] > 0.01) & (a[k, 10] > 0)
        p = np.where(full, -(a[k, 6] + a[k, 7] + a[k, 9]) / 3e3, np.nan)
        v = np.where(full, np.hypot(a[k, 4], a[k, 5]), np.nan)
        for ax, val, cmap, top, name in ((axes[0, j], p, "viridis", 20, "Mean pressure (kPa)"),
                                         (axes[1, j], v, "inferno", 2, "Speed (m/s)")):
            pc = PolyCollection(both, array=np.ma.masked_invalid(np.tile(val, 2)), cmap=cmap, clim=(0, top),
                                edgecolors="none", antialiased=False)
            ax.add_collection(pc)
            for side in (1, -1):
                ax.fill(side * shell[:, 0], shell[:, 1], color="#8c8c88", lw=0)
            style(ax, f"{dt:g} s after opening" if ax is axes[0, j] else "")
            ax.grid(False)
            ax.set_xlim(-0.56, 0.56)
            ax.set_ylim(-0.03, 2.5)
            ax.set_aspect("equal")
            if j == len(after) - 1:
                fig.colorbar(pc, ax=axes[0 if ax is axes[0, j] else 1, :], shrink=0.7, label=name)
    for ax in axes[:, 0]:
        ax.set_ylabel("Height above the outlet (m)", color=SOFT)
    for ax in axes[1]:
        ax.set_xlabel("Radius (m)", color=SOFT)
    fig.savefig(png, dpi=100)


def discharge(runs, order, png, window=0.05):
    """mass in the silo and discharge rate over windows of 50 ms"""
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
    for n in order:
        t, m = runs[n]["t"] - fr.T_OPEN, runs[n]["m"]
        ax[0].plot(t, m, color=COLOR[n], lw=2, label=f"celFoam, {SIZE[n]} cells")
        e = np.arange(0, t[-1] + 1e-6, window)
        ax[1].plot(0.5 * (e[1:] + e[:-1]), -np.diff(np.interp(e, t, m)) / window, color=COLOR[n], lw=2)
    ax[1].axhspan(*fr.BEV, color="#ececea", lw=0, label="Beverloo (110 to 131 kg/s)")
    for a, title in zip(ax, ("Mass in the silo (kg)", "Discharge rate (kg/s), windows of 50 ms")):
        style(a, title)
        a.set_xlim(0, 1)
        a.set_xlabel("Time after opening (s)", color=SOFT)
    ax[1].set_ylim(0, 150)
    h, lab = [sum(v, []) for v in zip(*(a.get_legend_handles_labels() for a in ax))]
    fig.legend(h, lab, loc="lower center", ncol=3, frameon=False, fontsize=10, labelcolor=INK)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(png, dpi=130)


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    runs = {n: fr.analyse(n, p) for n, p in zip(("Standard", "Fine"), sys.argv[2:])}
    order = [n for n in ("Fine", "Standard") if n in runs]
    couto = hp.table()
    ranges = {ph: {g: hp.exp_range(couto, ph, g) for g in fr.NAMES} for ph in ("static", "discharge")}
    theory = ConicalSilo(model="dp")

    for n in order:
        d = runs[n]
        print(f"\n{n}: rate {d['rate']:.1f} kg/s")
        for g in fr.NAMES:
            print(f"  {g}  rest {d['rest'][g]:6.2f} ({ranges['static'][g][0]:.2f} to {ranges['static'][g][1]:.2f}, "
                  f"{fr.verdict(d['rest'][g], *ranges['static'][g])})   discharge maximum {d['dmax'][g]:6.2f} "
                  f"mean {d['dmean'][g]:6.2f} ({ranges['discharge'][g][0]:.2f} to {ranges['discharge'][g][1]:.2f}, "
                  f"{fr.verdict(d['dmax'][g], *ranges['discharge'][g])}; {fr.verdict(d['dmean'][g], *ranges['discharge'][g])})")
        for label, y0 in HEIGHTS:
            v = speeds(d["p"], "cells_1", y0)
            print(f"  {label} {y0:.2f} m: axis {v[0, 1]:.2f}, wall {v[-1, 1]:.2f} m/s")
        y, s = curve(d["prof_snap"])
        print(f"  0.5 s after opening: largest stress normal to the wall {s.max():.1f} kPa at {y[s.argmax()]:.3f} m")

    # wall stress over the height
    fig, ax = plt.subplots(1, 3, figsize=(14.4, 6.4), sharey=True)
    for n in order:
        d, c = runs[n], COLOR[n]
        y, s = curve(d["prof_rest"])
        ax[0].plot(s, y, color=c, lw=2, label=f"celFoam, {SIZE[n]} cells")
        writes = [curve(fr.profile(d["p"], d["c"], f"cells_{w:g}")) for w in d["ws"]]
        y = writes[0][0]
        top = min(w[0][-1] for w in writes)
        s = np.array([np.interp(y, *w) for w in writes])[:, y <= top]
        ax[1].plot(s.max(0), y[y <= top], color=c, lw=2)
        ax[1].plot(s.mean(0), y[y <= top], color=c, lw=1.4, ls=(0, (1, 1.4)))
        y, s = curve(d["prof_snap"])
        ax[2].plot(s, y, color=c, lw=2)
    y, _, _, sn = theory.stresses(0, 0)
    cyl = y >= theory.y_corner
    ax[0].plot(sn[cyl] / 1e3, y[cyl], color=INK, lw=2, ls=(0, (4, 2)), label="Janssen")
    z = np.array([[float(v) for v in r.values()] for r in csv.DictReader(
        ln for ln in open(os.path.join(hp.ROOT, "docs/spec/hopper-data/zheng2015_fig11_fem.csv")) if ln[0] != "#")])
    ax[2].plot(z[:, 1], z[:, 0], color=INK, lw=1.4, marker="o", ms=4, label="Abaqus CEL (Zheng and Yu 2015)")
    for a, ph in ((ax[0], "static"), (ax[1], "discharge")):
        for g in fr.NAMES:
            h = 0.41 if g == "GA0" else hp.GA[g]
            a.plot(ranges[ph][g], [h, h], color=MEASURED, lw=6, solid_capstyle="butt",
                   label="Measured range (Couto et al. 2013)" if (g, ph) == ("GA0", "static") else None)
            if ph == "static":
                a.annotate(g, (ranges[ph][g][1], h), xytext=(9, -4), textcoords="offset points", fontsize=8, color=SOFT,
                           bbox={"fc": "white", "ec": "none", "pad": 1, "alpha": 0.85})
    for a, t in zip(ax, ("At rest", "In discharge: maximum (line), mean (dots)", "0.5 s after opening")):
        style(a, t)
        a.set_xlabel("Stress normal to the wall (kPa)", color=SOFT)
        a.set_xlim(0)
        a.set_ylim(0, 2.45)
        a.axhline(CORNER, color="#cfcfcc", lw=1, zorder=0)
    ax[0].set_ylabel("Height above the outlet (m)", color=SOFT)
    h, lab = [sum(v, []) for v in zip(*(a.get_legend_handles_labels() for a in ax))]
    fig.legend(h, lab, loc="lower center", ncol=5, frameon=False, fontsize=10, labelcolor=INK)
    fig.tight_layout(rect=(0, 0.055, 1, 1))
    fig.savefig(f"{out}/wall-stress.png", dpi=130)

    # speed across the radius
    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.2))
    for a, (label, y0) in zip(axes.flat, HEIGHTS):
        for n in order:
            v = speeds(runs[n]["p"], "cells_1", y0)
            a.plot(v[:, 0], v[:, 1], color=COLOR[n], lw=2, label=f"celFoam, {SIZE[n]} cells")
        style(a, f"{label}, {y0:.2f} m")
        a.axvline(radius_at(y0), color="#b8b8b4", lw=1)
        a.set_xlim(0, 0.52)
        a.set_ylim(0, a.get_ylim()[1] * 1.12)
        a.set_xlabel("Radius (m)", color=SOFT)
    for a in axes[:, 0]:
        a.set_ylabel("Downward speed (m/s)", color=SOFT)
    h, lab = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=2, frameon=False, fontsize=10, labelcolor=INK)
    fig.tight_layout(rect=(0, 0.045, 1, 1))
    fig.savefig(f"{out}/velocity-radius.png", dpi=130)

    # vertical stress beside the wall near the corner
    fig, ax = plt.subplots(1, 2, figsize=(11, 5.6), sharey=True)
    for a, t, title in ((ax[0], 0.5, "Before opening"), (ax[1], 0.6, "0.1 s after opening")):
        for n in order:
            y, s = corner_column(runs[n]["p"], f"cells_{t:g}")
            a.plot(s, y, color=COLOR[n], lw=2, label=f"celFoam, {SIZE[n]} cells")
            print(f"{n} {title}: vertical stress in the 12 mm beside the wall, largest {s.max():.1f} kPa at "
                  f"{y[s.argmax()]:.3f} m; at 0.55 to 0.60 m {s[(y > .55) & (y < .6)].mean():.1f}")
        if t > 0.5:
            q = runs[order[0]]
            i = (q["t"] > t - 0.04) & (q["t"] < t + 0.04)
            f = np.polyfit(q["t"][i] - t, q["m"][i], 2)
            rate, rise = -f[1], -2 * f[0]
            y, v = theory.stresses(rate, rise)[0:3:2]
            print(f"flow at 0.1 s after opening {rate:.0f} kg/s, rising by {rise:.0f} kg/s2: theory above the corner "
                  f"{v[y >= theory.y_corner].max() / 1e3:.1f}, in the cone up to {v[y < theory.y_corner].max() / 1e3:.1f} kPa")
        else:
            y, v = theory.stresses(0, 0)[0:3:2]
            y, v = y[y >= theory.y_corner], v[y >= theory.y_corner]
        a.plot(v / 1e3, y, color=INK, lw=2, ls=(0, (4, 2)), label="Theory (Janssen, Walters)")
        style(a, title)
        a.axhline(CORNER, color="#cfcfcc", lw=1, zorder=0)
        a.set_ylim(0, 1.2)
        a.set_xlim(0)
        a.set_xlabel("Vertical stress in the 12 mm beside the wall (kPa)", color=SOFT)
    ax[0].set_ylabel("Height above the outlet (m)", color=SOFT)
    h, lab = ax[1].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=3, frameon=False, fontsize=10, labelcolor=INK)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(f"{out}/corner.png", dpi=130)

    snapshots(runs[order[0]]["p"], f"{out}/snapshots.png")
    discharge(runs, order, f"{out}/discharge.png")


if __name__ == "__main__":
    main()

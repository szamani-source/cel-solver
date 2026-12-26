# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""Outlines of the cells of a mesh one cell thick (wedge or empty front patch), for pictures
that colour each cell as a whole:

    from cell_map import draw_cells
    draw_cells(ax, "case", values, show=mask, mirror=True, cmap="Blues", vmin=0, vmax=20)

Reads the ASCII files of constant/polyMesh. `values` and `show` have one entry per cell, in the
order of the fields. With mirror=True the other half is drawn too, at -x.
"""

import re

import numpy as np


def _body(path):
    txt = open(path).read()
    m = re.search(r"\n(\d+)\s*\n\(\n", txt)
    return txt[m.end():txt.rindex("\n)")].split("\n")


def cell_outlines(case, patch="front"):
    """(owner cells, list of outlines [n x 2, m]) of the faces of a patch"""
    mesh = f"{case}/constant/polyMesh"
    b = re.search(r"\n\s*" + patch + r"\s*\{(.*?)\}", open(f"{mesh}/boundary").read(), re.S)[1]
    first, n = (int(re.search(k + r"\s+(\d+);", b)[1]) for k in ("startFace", "nFaces"))
    pts = np.array([p.strip("()").split() for p in _body(f"{mesh}/points")], float)
    faces = _body(f"{mesh}/faces")[first:first + n]
    own = np.array(_body(f"{mesh}/owner")[first:first + n], int)
    ids = [[int(i) for i in f[f.index("(") + 1:-1].split()] for f in faces]
    return own, [pts[i][:, :2] for i in ids]


def draw_cells(ax, case, values, show=None, mirror=False, patch="front", **style):
    """colour each cell of the patch by its value; returns the collection for a colour bar"""
    from matplotlib.collections import PolyCollection

    own, poly = cell_outlines(case, patch)
    keep = np.ones(len(own), bool) if show is None else np.asarray(show)[own]
    val = np.asarray(values)[own][keep]
    poly = [p for p, k in zip(poly, keep) if k]
    if mirror:
        poly += [p * [-1, 1] for p in poly]
        val = np.r_[val, val]
    vmin, vmax = style.pop("vmin", None), style.pop("vmax", None)
    pc = PolyCollection(poly, array=val, edgecolors="face", linewidths=0.2, **style)
    pc.set_clim(vmin, vmax)
    ax.add_collection(pc)
    ax.autoscale_view()
    return pc

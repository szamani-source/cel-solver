#!/usr/bin/env python3
# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""digitise: read measured curves off published figures (CAL.2, decision 0219).

Two readers, both reproducible from the downloaded figure file and the settings in build_datasets.py:

- raster figures (PNG): the axes are fixed by pixel positions of two grid lines or ticks on each axis; a
  curve is traced by its colour from the right end of the plot to the left, one pixel column at a time,
  keeping the run of matching pixels nearest to the row of the column before. The traced line is then
  sampled at a regular step of the abscissa.
- vector figures (PDF): the markers are drawn as small filled paths, so their centres are read exactly;
  the axes are fixed by the grid lines and the numbers of the tick labels; the legend gives each colour
  and marker shape its label.

numpy and Pillow for raster figures, pdfplumber for vector figures. Only build_datasets.py uses this file;
the datasets and their test need nothing but the Python standard library.
"""
import re

import numpy as np


# ---------------------------------------------------------------------------------------------- raster

class Axes:
    """Linear map from pixel to data: two reference pixels and their values on each axis."""

    def __init__(self, xpix, xval, ypix, yval):
        self.ax = (xval[1] - xval[0]) / (xpix[1] - xpix[0])
        self.bx = xval[0] - self.ax * xpix[0]
        self.ay = (yval[1] - yval[0]) / (ypix[1] - ypix[0])
        self.by = yval[0] - self.ay * ypix[0]

    def x(self, px):
        return self.ax * np.asarray(px, float) + self.bx

    def y(self, py):
        return self.ay * np.asarray(py, float) + self.by

    def px(self, x):
        return (np.asarray(x, float) - self.bx) / self.ax

    def py(self, y):
        return (np.asarray(y, float) - self.by) / self.ay


def load_rgb(path):
    from PIL import Image
    return np.asarray(Image.open(path).convert("RGB")).astype(float)


def classify(img, palette, tol):
    """Label image: index of the nearest palette colour, or -1 where none is within tol.

    The palette holds every curve colour of the figure plus white, black and the grid grey, so that a pixel
    on the faded edge of one line is not taken for the core of another line of a similar colour.
    """
    pal = np.asarray(palette, float)
    d = np.sqrt(((img[:, :, None, :] - pal[None, None, :, :]) ** 2).sum(axis=3))
    lab = d.argmin(axis=2)
    lab[d.min(axis=2) >= tol] = -1
    return lab


def colour_runs(lab, col, k, rows, minrun=2):
    """Centres of the runs of at least minrun pixels with label k in one column."""
    hit = np.where(lab[rows[0]:rows[1], col] == k)[0]
    if hit.size == 0:
        return []
    groups = np.split(hit, np.where(np.diff(hit) > 1)[0] + 1)
    return [rows[0] + g.mean() for g in groups if g.size >= minrun]


def trace(lab, k, axes, guess_end, xlim, ylim, maxjump=25.0, maxgap=400, slope=4.0, minrun=2):
    """Trace the curve with label k (see classify) from the right end (near ordinate guess_end) leftwards.

    xlim, ylim: the plot area in data units (the trace stays inside it). Returns abscissa and ordinate
    arrays in data units, one value per pixel column where the curve was found, left to right. Where the
    curve is hidden under another one (a gap), the next run may lie up to maxjump + slope * gap pixels
    away; a gap longer than maxgap columns ends the trace.
    """
    c0, c1 = int(np.ceil(axes.px(xlim[0]))), int(np.floor(axes.px(xlim[1])))
    r = sorted([int(axes.py(ylim[0])), int(axes.py(ylim[1]))])
    target = float(axes.py(guess_end))
    xs, ys, prev, gap = [], [], None, 0
    for col in range(c1, c0 - 1, -1):
        runs = colour_runs(lab, col, k, r, minrun)
        if prev is None:
            near = [y for y in runs if abs(y - target) < 3 * maxjump]
            if near:
                prev = min(near, key=lambda y: abs(y - target))
                xs.append(col); ys.append(prev)
            continue
        near = [y for y in runs if abs(y - prev) <= maxjump + slope * gap]
        if near:
            prev = min(near, key=lambda y: abs(y - prev))
            xs.append(col); ys.append(prev); gap = 0
        else:
            gap += 1
            if gap > maxgap:
                break
    xs, ys = np.array(xs[::-1], float), np.array(ys[::-1], float)
    return axes.x(xs), axes.y(ys)


def sample(x, y, step, start=None, stop=None, window=None):
    """Mean of the traced ordinate within +-window around each multiple of step (no extrapolation)."""
    window = step / 4 if window is None else window
    if x.size == 0:
        return []
    start = np.ceil(x.min() / step) * step if start is None else start
    stop = x.max() if stop is None else stop
    out = []
    for xv in np.arange(start, stop + 1e-9, step):
        m = np.abs(x - xv) <= window
        if m.sum() >= 2:
            out.append((xv, float(np.median(y[m]))))
    return out


# ---------------------------------------------------------------------------------------------- vector

NUMBER = re.compile(r"^[\u2212\-]?\d+(\.\d+)?$")


def _num(text):
    return float(text.replace("\u2212", "-"))


def vector_axes(page, box):
    """Axes inside box (x0, top, x1, bottom in PDF points): plot frame, and the pixel-to-data fits.

    The frame is the white background rectangle of the axes; the tick labels are the numbers just below it
    (abscissa) and just left of it (ordinate); each label is matched to the nearest grid line.
    """
    frames = [r for r in page.rects if r["width"] > 60 and r["height"] > 60
              and r["x0"] >= box[0] and r["x1"] <= box[2] and r["top"] >= box[1] and r["bottom"] <= box[3]]
    if len(frames) != 1:
        raise ValueError("expected one axes frame in %s, found %d" % (box, len(frames)))
    f = frames[0]
    vgrid = sorted({round(l["x0"], 2) for l in page.lines if abs(l["x1"] - l["x0"]) < 0.01
                    and f["x0"] - 0.5 <= l["x0"] <= f["x1"] + 0.5 and l["top"] >= f["top"] - 0.5
                    and l["bottom"] <= f["bottom"] + 0.5 and l["bottom"] - l["top"] > 0.8 * f["height"]})
    hgrid = sorted({round(l["top"], 2) for l in page.lines if abs(l["bottom"] - l["top"]) < 0.01
                    and f["top"] - 0.5 <= l["top"] <= f["bottom"] + 0.5 and l["x0"] >= f["x0"] - 0.5
                    and l["x1"] <= f["x1"] + 0.5 and l["x1"] - l["x0"] > 0.8 * f["width"]})
    words = page.extract_words(keep_blank_chars=False)
    xl = [(0.5 * (w["x0"] + w["x1"]), _num(w["text"])) for w in words if NUMBER.match(w["text"])
          and f["bottom"] < w["top"] < f["bottom"] + 12 and f["x0"] - 10 < w["x0"] < f["x1"] + 10]
    yl = [(0.5 * (w["top"] + w["bottom"]), _num(w["text"])) for w in words if NUMBER.match(w["text"])
          and f["x0"] - 25 < w["x1"] < f["x0"] and f["top"] - 6 < w["top"] < f["bottom"] + 6]

    def fit(labels, grid):
        pts = [(min(grid, key=lambda g: abs(g - p)), v) for p, v in labels]
        p = np.array([q for q, _ in pts]); v = np.array([w for _, w in pts])
        a, b = np.polyfit(p, v, 1)
        return a, b, float(np.abs(a * p + b - v).max())

    fx, fy = fit(xl, vgrid), fit(yl, hgrid)
    return f, fx, fy


def vector_markers(page, frame, fx, fy, label=r"^[A-Za-z]+\d+$", size=(1.0, 4.0)):
    """Markers inside the frame, grouped by (colour, shape), with the legend label of each group.

    Returns ({label: [(x, y), ...]}, {key: count}): the data in data units, sorted by abscissa, and the
    groups of small filled shapes that have no legend entry (decorations, left out). A legend entry is a
    marker with a word matching label just right of it; those markers are not data.
    """
    items = []
    for kind, objs in (("curve", page.curves), ("rect", page.rects)):
        for o in objs:
            w, h = o["x1"] - o["x0"], o["bottom"] - o["top"]
            if not (size[0] <= w <= size[1] and size[0] <= h <= size[1]) or not o.get("fill"):
                continue
            cx, cy = 0.5 * (o["x0"] + o["x1"]), 0.5 * (o["top"] + o["bottom"])
            if not (frame["x0"] <= cx <= frame["x1"] and frame["top"] - 8 <= cy <= frame["bottom"]):
                continue
            npts = len(o.get("pts", [])) if kind == "curve" else 4
            key = (tuple(round(c, 3) for c in o["non_stroking_color"]), kind, npts)
            items.append((key, cx, cy))
    words = [w for w in page.extract_words() if frame["x0"] < w["x0"] < frame["x1"]
             and frame["top"] - 8 < w["top"] < frame["bottom"] and re.match(label, w["text"])]
    legend, data = {}, {}
    for key, cx, cy in items:
        lab = [w for w in words if 0 < w["x0"] - cx < 12 and abs(0.5 * (w["top"] + w["bottom"]) - cy) < 2.0]
        if lab:
            legend[key] = lab[0]["text"]
        else:
            data.setdefault(key, []).append((fx[0] * cx + fx[1], fy[0] * cy + fy[1]))
    out, other = {}, {}
    for key, pts in data.items():
        if key in legend:
            out[legend[key]] = sorted(pts)
        else:
            other[key] = len(pts)
    return out, other

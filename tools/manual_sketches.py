#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-01, celFoam 2.4.0 of 2026-12-31
"""Draw the case-setup sketch at the top of every tutorial page of the manual.

Each tutorial page (docs/manual/tut-<name>.html) opens with a labelled sketch of what is
simulated: the domain and walls, the material and its starting state, the boundary
conditions, gravity, loads and inflows. The sketches are inline SVG written between the
markers <!-- setup-sketch:begin --> and <!-- setup-sketch:end --> after the facts list,
so they follow the light and dark themes (colours come from manual.css, classes sk-*).

Run from the repository root after changing a case:

    python3 tools/manual_sketches.py            # rewrite every sketch
    python3 tools/manual_sketches.py siloFed    # one page

The geometry below is taken from each tutorial's case files; tools/check_manual.py
checks that every tutorial page has a sketch before its Problem section.
"""

import math
import os
import re
import sys
from html import escape

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAN = os.path.join(ROOT, "docs", "manual")
BEGIN, END = "<!-- setup-sketch:begin -->", "<!-- setup-sketch:end -->"

# Legend entries: key -> (swatch kind, css class, text)
KEYS = {
    "mat": ("rect", "sk-mat", "granular material"),
    "mat2": ("rect", "sk-mat2", "second material state"),
    "hot": ("rect", "sk-hot", "hot material"),
    "cold": ("rect", "sk-cold", "cold material"),
    "void": ("rect", "sk-void", "void (empty cells)"),
    "gas": ("rect", "sk-gasfill", "air only"),
    "wall": ("wall", "sk-wall", "wall (friction as listed)"),
    "stl": ("line", "sk-stl", "STL wall (cuts the cells)"),
    "body": ("rect", "sk-body", "rigid body"),
    "soft": ("rect", "sk-body", "deformable body"),
    "open": ("line", "sk-open", "open boundary"),
    "closed": ("line", "sk-shut", "outlet: wall until it opens"),
    "axis": ("line", "sk-axis", "symmetry plane or axis"),
    "flow": ("arrow", "sk-flow", "air flow"),
    "feed": ("arrow", "sk-feed", "material inflow or motion"),
    "heat": ("arrow", "sk-heat", "heat flux"),
    "load": ("arrow", "sk-load", "load or prescribed motion"),
}


class Sketch:
    """World coordinates in metres, y up; drawn with labels in side margins."""

    def __init__(self, x0, x1, y0, y1, w=300, h=280, ml=150, mr=190, mt=26, mb=34,
                 scale=None):
        self.x0, self.y0, self.x1, self.y1 = x0, y0, x1, y1
        self.s = scale or min(w / (x1 - x0), h / (y1 - y0))
        self.ml, self.mt = ml, mt
        self.W = ml + (x1 - x0) * self.s + mr
        self.H = mt + (y1 - y0) * self.s + mb
        self.parts = []
        self.keys = []
        self.bb = [1e9, 1e9, -1e9, -1e9]
        self.gap = {"r": 16, "l": 16}
        self.vex = 1.0      # vertical exaggeration

    def grow(self, x, y):
        b = self.bb
        b[0], b[1], b[2], b[3] = min(b[0], x), min(b[1], y), max(b[2], x), max(b[3], y)

    # coordinates
    def P(self, x, y):
        return (self.ml + (x - self.x0) * self.s, self.mt + (self.y1 - y) * self.s * self.vex)

    def key(self, k):
        if k not in self.keys:
            self.keys.append(k)

    # shapes
    def poly(self, pts, cls, key=None):
        for p in pts:
            self.grow(*self.P(*p))
        d = " ".join("%.1f,%.1f" % self.P(*p) for p in pts)
        self.parts.append('<polygon class="%s" points="%s"/>' % (cls, d))
        if key:
            self.key(key)

    def rect(self, x0, y0, x1, y1, cls, key=None):
        self.poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], cls, key)

    def line(self, pts, cls, key=None):
        for p in pts:
            self.grow(*self.P(*p))
        d = " ".join("%.1f,%.1f" % self.P(*p) for p in pts)
        self.parts.append('<polyline class="%s" points="%s"/>' % (cls, d))
        if key:
            self.key(key)

    def wall(self, pts, side=1, key="wall"):
        """Wall along pts; hatching on the left of the direction of travel (side 1)."""
        t = 7.0
        for a, b in zip(pts[:-1], pts[1:]):
            (ax, ay), (bx, by) = self.P(*a), self.P(*b)
            L = math.hypot(bx - ax, by - ay)
            # left normal in screen coordinates (y down) of the world direction
            nx, ny = (by - ay) / L * side, -(bx - ax) / L * side
            q = [(ax, ay), (bx, by), (bx + nx * t, by + ny * t), (ax + nx * t, ay + ny * t)]
            self.parts.append('<polygon class="sk-hatch" points="%s"/>'
                              % " ".join("%.1f,%.1f" % p for p in q))
        self.line(pts, "sk-wall", key)

    def arrow(self, x, y, dx, dy, cls="sk-load", key=None, world=True):
        """Arrow from (x, y) (world) by (dx, dy) in pixels, dy up."""
        ax, ay = self.P(x, y) if world else (x, y)
        bx, by = ax + dx, ay - dy
        self.grow(ax, ay)
        self.grow(bx, by)
        self.parts.append('<line class="%s" x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" '
                          'marker-end="url(#sk-ah-%s)"/>' % (cls, ax, ay, bx, by, cls[3:]))
        if key:
            self.key(key)

    def arrows(self, xa, ya, xb, yb, n, dx, dy, cls, key=None):
        for i in range(n):
            f = (i + 0.5) / n
            self.arrow(xa + (xb - xa) * f, ya + (yb - ya) * f, dx, dy, cls, key)

    def text(self, x, y, s, anchor="middle", cls="sk-label", world=True, dy=0):
        px, py = self.P(x, y) if world else (x, y)
        lines = s.split("\n")
        py += dy - (len(lines) - 1) * 7.5
        fs = 11 if "sk-small" in cls else 13
        w = max(len(l) for l in lines) * fs * 0.56
        x0 = px - (w if anchor == "end" else w / 2 if anchor == "middle" else 0)
        self.grow(x0, py - fs)
        self.grow(x0 + w, py + 15 * (len(lines) - 1) + 4)
        out = '<text class="%s" x="%.1f" y="%.1f" text-anchor="%s">' % (cls, px, py, anchor)
        for i, l in enumerate(lines):
            out += '<tspan x="%.1f" dy="%s">%s</tspan>' % (px, "0" if i == 0 else "15",
                                                           escape(l))
        self.parts.append(out + "</text>")

    def note(self, x, y, s, side="r", dy=0):
        """Label in the side margin with a leader to the world point (x, y)."""
        px, py = self.P(x, y)
        ty = py + dy
        if side == "r":
            tx = self.P(self.x1, self.y0)[0] + self.gap["r"]
            anchor = "start"
        else:
            tx = self.P(self.x0, self.y0)[0] - self.gap["l"]
            anchor = "end"
        self.parts.append('<polyline class="sk-lead" points="%.1f,%.1f %.1f,%.1f %.1f,%.1f"/>'
                          % (px, py, tx + (-4 if side == "r" else 4), ty,
                             tx + (-4 if side == "r" else 4), ty))
        self.parts.append('<circle class="sk-dot" cx="%.1f" cy="%.1f" r="2.2"/>' % (px, py))
        self.text(tx, ty + 4.5, s, anchor, world=False)

    def dim(self, a, b, s, off=14, cls="sk-dim"):
        """Dimension line between world points a and b, offset off pixels (left of a->b)."""
        (ax, ay), (bx, by) = self.P(*a), self.P(*b)
        L = math.hypot(bx - ax, by - ay)
        nx, ny = (by - ay) / L, -(bx - ax) / L
        ax, ay, bx, by = ax + nx * off, ay + ny * off, bx + nx * off, by + ny * off
        self.parts.append('<line class="sk-dim" x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" '
                          'marker-start="url(#sk-ah-dim)" marker-end="url(#sk-ah-dim)"/>'
                          % (ax, ay, bx, by))
        mx, my = (ax + bx) / 2 + nx * 9, (ay + by) / 2 + ny * 9
        for q in ((ax, ay), (bx, by), (mx + 8, my + 8), (mx - 8, my - 8)):
            self.grow(*q)
        vertical = abs(bx - ax) < abs(by - ay)
        if vertical:
            self.parts.append('<text class="sk-dimtext" x="%.1f" y="%.1f" text-anchor="middle" '
                              'transform="rotate(-90 %.1f %.1f)">%s</text>'
                              % (mx + (4 if nx > 0 else 0), my, mx + (4 if nx > 0 else 0), my,
                                 escape(s)))
        else:
            self.parts.append('<text class="sk-dimtext" x="%.1f" y="%.1f" text-anchor="middle">'
                              '%s</text>' % (mx, my + (4 if ny > 0 else 0), escape(s)))

    def gravity(self, x=None, y=None):
        px = self.P(self.x1, self.y1)[0] + 34 if x is None else x
        py = self.P(self.x1, self.y1)[1] + 6 if y is None else y
        self.arrow(px, py, 0, -30, "sk-g", world=False)
        self.text(px + 9, py + 20, "g", "start", "sk-label sk-it", world=False)

    def svg(self, title):
        defs = ['<pattern id="sk-hatchp" width="6" height="6" patternUnits="userSpaceOnUse" '
                'patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="6" '
                'class="sk-hatchline"/></pattern>']
        for c in ("load", "flow", "feed", "heat", "g", "dim"):
            defs.append('<marker id="sk-ah-%s" viewBox="0 0 10 10" refX="9" refY="5" '
                        'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
                        '<path d="M0,1 L10,5 L0,9 z" class="sk-head-%s"/></marker>' % (c, c))
        b, pad = self.bb, 8
        return ('<div class="sk-scroll"><svg class="sk" viewBox="%d %d %d %d" width="%d" height="%d" '
                'style="--skw: %dpx" role="img" aria-label="%s">'
                '<defs>%s</defs>%s</svg></div>'
                % (math.floor(b[0] - pad), math.floor(b[1] - pad),
                   math.ceil(b[2] - b[0] + 2 * pad), math.ceil(b[3] - b[1] + 2 * pad),
                   math.ceil(b[2] - b[0] + 2 * pad), math.ceil(b[3] - b[1] + 2 * pad),
                   math.ceil(b[2] - b[0] + 2 * pad), escape(title), "".join(defs),
                   "".join(self.parts)))

    def legend(self, extra=()):
        out = []
        for k in self.keys + list(extra):
            kind, cls, txt = KEYS[k]
            if kind == "rect":
                sw = '<rect class="%s" x="1" y="2" width="20" height="11"/>' % cls
            elif kind == "wall":
                sw = ('<rect class="sk-hatch" x="1" y="7" width="20" height="6"/>'
                      '<line class="sk-wall" x1="1" y1="7" x2="21" y2="7"/>')
            elif kind == "line":
                sw = '<line class="%s" x1="1" y1="8" x2="21" y2="8"/>' % cls
            else:
                sw = ('<line class="%s" x1="1" y1="8" x2="15" y2="8"/>'
                      '<path class="sk-head-%s" d="M14,4 L21,8 L14,12 z"/>' % (cls, cls[3:]))
            out.append('<span class="sk-key"><svg width="22" height="15" aria-hidden="true">'
                       '%s</svg>%s</span>' % (sw, escape(txt)))
        return '<span class="sk-legend">%s</span>' % "".join(out)


def figure(sk, title, caption, extra=()):
    return ('%s\n<figure class="setup-sketch" id="setup-sketch">\n%s\n<figcaption>'
            '<strong>Case setup.</strong> %s %s</figcaption>\n</figure>\n%s'
            % (BEGIN, sk.svg(title), caption, sk.legend(extra), END))


# ----------------------------------------------------------------------------------
# Shared plane tank (siloDischarge family): 0.40 m wide, outlet 0.17 to 0.23 m
# ----------------------------------------------------------------------------------

def tank_walls(sk, a, b, top, open_t, lid=False, inlet=None):
    sk.wall([(0, top), (0, 0), (a, 0)], side=-1)
    sk.wall([(b, 0), (0.4, 0), (0.4, top)], side=-1)
    sk.line([(a, 0), (b, 0)], "sk-shut", "closed")
    if lid:
        if inlet:
            sk.wall([(0, top), (inlet[0], top)], side=-1)
            sk.wall([(inlet[1], top), (0.4, top)], side=-1)
        else:
            sk.wall([(0.4, top), (0, top)], side=-1)
    else:
        sk.line([(0, top), (0.4, top)], "sk-open", "open")


def s_siloDischarge():
    top = 0.62
    sk = Sketch(0, 0.4, 0, top)
    sk.gap["r"] = 84
    sk.rect(0, 0, 0.4, 0.6, "sk-mat", "mat")
    sk.rect(0, 0.6, 0.4, top, "sk-void", "void")
    tank_walls(sk, 0.17, 0.23, top, "0.3 s")
    sk.text(0.2, 0.33, "settles under gravity\nfor 0.3 s, then flows out")
    sk.note(0.2, 0.0, "outlet 0.06 m: wall (20°)\nuntil 0.3 s, then open", "r", dy=20)
    sk.note(0.4, 0.45, "walls and floor:\nfriction 20°", "r")
    sk.note(0.0, 0.3, "Mohr-Coulomb, φ = 35°, c = 0\nρ = 1800 kg/m³, μ(I)", "l")
    sk.note(0.0, 0.61, "top: free (void above)", "l", dy=-4)
    sk.dim((0, 0), (0.4, 0), "0.40 m", off=-30)
    sk.dim((0.4, 0), (0.4, 0.6), "fill 0.60 m", off=-64)
    sk.gravity()
    return figure(sk, "Plane tank with a closed bottom outlet",
                  "Drawn to scale. Plane strain, one 10 mm cell deep; 40 × 62 cells.")


def s_siloCohesion():
    top = 0.62
    sk = Sketch(0, 0.4, 0, top)
    sk.gap["r"] = 84
    sk.rect(0, 0, 0.4, 0.6, "sk-mat", "mat")
    sk.rect(0, 0.6, 0.4, top, "sk-void", "void")
    tank_walls(sk, 0.13, 0.27, top, "0.3 s")
    sk.line([(0.15, 0), (0.25, 0)], "sk-shut2")
    sk.text(0.2, 0.36, "cohesive material\nc = 500 Pa")
    sk.text(0.2, 0.06, "arch?", cls="sk-label sk-it")
    sk.note(0.2, 0.0, "outlet 100 mm (run 1)\nor 140 mm (run 2);\nopens at 0.3 s", "r", dy=22)
    sk.note(0.4, 0.45, "walls and floor:\nfriction 20°, no adhesion", "r")
    sk.note(0.0, 0.3, "Mohr-Coulomb, φ = 35°\nc = 500 Pa, ρ = 1800 kg/m³\nJenike width Bc = 109 mm",
            "l")
    sk.dim((0, 0), (0.4, 0), "0.40 m", off=-30)
    sk.dim((0.4, 0), (0.4, 0.6), "fill 0.60 m", off=-64)
    sk.gravity()
    return figure(sk, "Plane tank with a cohesive fill and two outlet widths",
                  "Allrun runs the two outlet widths side by side; 10 mm cells, 40 × 62.")


def s_siloFed():
    top = 0.70
    sk = Sketch(0, 0.4, 0, top)
    sk.gap["r"] = 84
    sk.rect(0, 0, 0.4, 0.6, "sk-mat", "mat")
    sk.rect(0, 0.6, 0.4, top, "sk-void", "void")
    tank_walls(sk, 0.17, 0.23, top, "0.3 s", lid=True, inlet=(0.17, 0.23))
    sk.line([(0.17, top), (0.23, top)], "sk-shut")
    sk.arrows(0.17, top + 0.06, 0.23, top + 0.06, 2, 0, -24, "sk-feed", "feed")
    sk.note(0.2, top, "inlet 0.06 m in the lid:\n0.6 m/s from 0.3 s\n(64.8 kg/s per m)", "r",
            dy=-2)
    sk.note(0.2, 0.0, "outlet 0.06 m: wall\nuntil 0.3 s, then open", "r", dy=20)
    sk.note(0.4, 0.4, "walls, floor and lid:\nfriction 20°", "r")
    sk.note(0.0, 0.3, "as siloDischarge:\nMohr-Coulomb φ = 35°, c = 0", "l")
    sk.dim((0, 0), (0.4, 0), "0.40 m", off=-30)
    sk.dim((0.4, 0), (0.4, 0.6), "fill 0.60 m", off=-64)
    sk.text(-0.02, 0.65, "lid 0.70 m", "end", "sk-dimtext")
    sk.gravity()
    return figure(sk, "Plane tank fed through its lid while it discharges",
                  "Feed and discharge start together at 0.3 s; 10 mm cells, 40 × 70.")


def s_hotSiloDischarge():
    top = 0.70
    sk = Sketch(0, 0.4, 0, top)
    sk.gap["r"] = 40
    sk.gap["l"] = 40
    sk.rect(0, 0, 0.4, 0.3, "sk-hot", "hot")
    sk.rect(0, 0.3, 0.4, 0.6, "sk-cold", "cold")
    sk.rect(0, 0.6, 0.4, top, "sk-void", "void")
    tank_walls(sk, 0.17, 0.23, top, "0.3 s", lid=True)
    sk.text(0.2, 0.45, "sand at 20 °C")
    sk.text(0.2, 0.15, "sand at 150 °C")
    sk.arrows(0.0, 0.08, 0.0, 0.58, 3, -20, 0, "sk-heat", "heat")
    sk.arrows(0.4, 0.08, 0.4, 0.58, 3, 20, 0, "sk-heat", "heat")
    sk.note(0.4, 0.63, "side walls convective:\nh = 10 W/(m² K) to 20 °C", "r", dy=-6)
    sk.note(0.2, 0.0, "outlet 0.06 m: opens at\n0.3 s; outlet temperature\nrecorded", "r",
            dy=22)
    sk.note(0.2, top, "floor and lid adiabatic", "l", dy=-6)
    sk.note(0.0, 0.3, "Mohr-Coulomb φ = 35°, c = 0\nc = 800 J/(kg K)\nZehner-Schlünder conduction",
            "l", dy=30)
    sk.dim((0, 0), (0.4, 0), "0.40 m", off=-30)
    sk.gravity(sk.P(0, 0)[0] - 60, sk.P(0, 0.62)[1])
    return figure(sk, "Plane tank with a hot lower layer of sand",
                  "No pore gas; one temperature per cell (equilibrium). 10 mm cells, 40 × 70.")


def stl_tank(hopper=False):
    sk = Sketch(-0.03, 0.43, 0, 0.65)
    # mesh box (thin line) and STL walls inside it
    sk.rect(-0.03, 0, 0.43, 0.65, "sk-meshbox")
    floor = 0.0125
    if hopper:
        yt = 0.32
        mat = [(0.17, floor), (0.0, yt), (0.0, 0.61), (0.4, 0.61), (0.4, yt), (0.23, floor)]
    else:
        mat = [(0.0, floor), (0.0, 0.6125), (0.4, 0.6125), (0.4, floor)]
    sk.poly(mat, "sk-mat", "mat")
    sk.line([(0, 0.65), (0, 0) if not hopper else (0, 0.307)], "sk-stl", "stl")
    sk.line([(0.4, 0.65), (0.4, 0) if not hopper else (0.4, 0.307)], "sk-stl")
    if hopper:
        sk.line([(0, 0.307), (0.17, floor)], "sk-stl")
        sk.line([(0.4, 0.307), (0.23, floor)], "sk-stl")
    else:
        sk.line([(-0.01, floor), (0.17, floor)], "sk-stl")
        sk.line([(0.23, floor), (0.41, floor)], "sk-stl")
    sk.line([(0.17, 0), (0.23, 0)], "sk-shut", "closed")
    sk.key("void")
    sk.gravity(sk.P(-0.03, 0)[0] - 46, sk.mt + 6)
    return sk


def s_stlSilo():
    sk = stl_tank()
    sk.text(0.2, 0.33, "fill 0.6 m above the floor")
    sk.note(0.0, 0.45, "leftWall, rightWall,\nleftFloor, rightFloor:\nSTL, friction 20°", "l")
    sk.note(0.2, 0.0, "mesh patch outlet under\nthe 0.06 m gap: opens at 0.3 s", "r", dy=22)
    sk.note(0.4, 0.6, "STL walls cut the 10 mm\ncells at ¼ and ¾", "r")
    sk.note(0.43, 0.2, "mesh boundary (46 × 65)", "r", dy=10)
    sk.dim((0, 0.0125), (0.4, 0.0125), "0.40 m", off=-44)
    return figure(sk, "Tank whose walls and floor are STL surfaces",
                  "The STL bodies do not follow the mesh; the gap in the STL floor is over the "
                  "mesh outlet patch.")


def s_stlHopper():
    sk = stl_tank(True)
    sk.text(0.2, 0.45, "fill to y = 0.61 m")
    sk.note(0.0, 0.5, "leftWall, rightWall:\nSTL, friction 20°", "l")
    sk.note(0.06, 0.24, "leftHopper, rightHopper:\n60° to the horizontal", "l")
    sk.note(0.2, 0.0, "0.06 m gap over the mesh\noutlet patch: opens at 0.3 s", "r", dy=22)
    sk.note(0.43, 0.2, "mesh boundary (46 × 65)", "r", dy=10)
    sk.dim((0, 0.65), (0.4, 0.65), "0.40 m", off=10)
    return figure(sk, "Plane hopper made of STL walls",
                  "Material as siloDischarge, E = 0.1 MPa by default; 10 mm cells.")


def s_smokeBox():
    sk = Sketch(0, 1, 0, 1, h=240)
    sk.rect(0, 0, 0.5, 1, "sk-mat2", "mat2")
    sk.rect(0.5, 0, 1, 1, "sk-mat", "mat")
    sk.wall([(0, 0), (0, 1), (1, 1), (1, 0), (0, 0)], side=1)
    sk.text(0.25, 0.62, "ρ = 2000 kg/m³")
    sk.arrow(0.13, 0.45, 50, 0, "sk-feed", "feed")
    sk.text(0.25, 0.32, "U = 1 m/s")
    sk.text(0.75, 0.62, "ρ = 1800 kg/m³")
    sk.text(0.75, 0.45, "at rest")
    sk.note(1, 0.85, "every face a wall", "r")
    sk.note(1, 0.2, "linear elastic\nE = 10 MPa, ν = 0.3\nno gravity", "r")
    sk.dim((0, 0), (1, 0), "1 m", off=-30)
    sk.dim((0, 0), (0.5, 0), "x = 0.5 m", off=10)
    return figure(sk, "Elastic cube with a velocity jump",
                  "Side view of the 1 m cube, 10 × 10 × 10 cells; the left half moves to the "
                  "right at the start.")


def s_rigidBodyMotion():
    sk = Sketch(0, 1, 0, 1, h=240)
    sk.rect(0, 0, 1, 1, "sk-mat", "mat")
    sk.wall([(0, 0), (0, 1), (1, 1), (1, 0), (0, 0)], side=1)
    # fixed plate (hopperWall) from (0, 0.3) to (0.3, 0): side view x-z
    sk.poly([(0, 0.3), (0.3, 0), (0.33, 0.03), (0.03, 0.33)], "sk-body", "body")
    sk.rect(0.35, 0.65, 0.45, 0.75, "sk-body")      # spinner around (0.4, 0.7)
    sk.rect(0.66, 0.35, 0.86, 0.55, "sk-body")      # pusher
    sk.arrow(0.76, 0.35, 0, -32, "sk-load", "load")
    sk.arrow(0.45, 0.7, 34, 0, "sk-load")
    sk.note(0.15, 0.17, "hopperWall: fixed", "l")
    sk.note(0.4, 0.75, "spinner: 0.5 m/s in x,\nω = 100 rad/s about z", "l", dy=-30)
    sk.note(0.86, 0.45, "pusher: ramps to\n1 m/s downward in 5 ms", "r")
    sk.note(1, 0.2, "elastic cube as smokeBox,\nall faces walls", "r")
    sk.dim((0, 0), (1, 0), "1 m", off=-30)
    return figure(sk, "Three rigid bodies with prescribed motion",
                  "Schematic side view (x right, z up); positions are indicative, the exact "
                  "surfaces are in constant/triSurface.")


def s_stripFooting():
    sk = Sketch(0, 0.6, 0, 0.34, w=420, h=240)
    sk.gap["r"] = 40
    sk.rect(0, 0, 0.6, 0.3, "sk-mat", "mat")
    sk.rect(0, 0.3, 0.6, 0.34, "sk-void", "void")
    sk.wall([(0, 0.34), (0, 0), (0.6, 0), (0.6, 0.34)], side=-1)
    sk.rect(0.25, 0.2975, 0.35, 0.34, "sk-body", "body")
    sk.arrows(0.25, 0.37, 0.35, 0.37, 2, 0, -22, "sk-load", "load")
    sk.note(0.3, 0.34, "smooth rigid footing B = 0.1 m:\nspeed ramps to 0.025 m/s,\n"
            "pushed to 0.19 B", "r", dy=-34)
    sk.note(0.05, 0.15, "weightless undrained clay:\nφ = 0, c_u = 10 kPa\nE = 3 MPa", "l")
    sk.note(0.6, 0.1, "mesh walls frictionless", "r")
    sk.dim((0, 0), (0.6, 0), "0.6 m", off=-30)
    sk.dim((0.6, 0), (0.6, 0.3), "0.3 m", off=-26)
    return figure(sk, "Rigid strip footing on undrained clay",
                  "Plane strain, 10 mm cells (60 × 34), 4 rows of void above the clay; no gravity.")


def s_setupPlaneTank():
    sk = Sketch(0, 0.5, 0, 1.2, h=280)
    sk.gap["r"] = 84
    sk.rect(0, 0, 0.5, 1.0, "sk-mat", "mat")
    sk.rect(0, 1.0, 0.5, 1.2, "sk-void", "void")
    sk.line([(0, -0.02), (0, 1.22)], "sk-axis", "axis")
    sk.wall([(0.05, 0), (0.5, 0), (0.5, 1.2)], side=-1)
    sk.line([(0, 0), (0.05, 0)], "sk-shut", "closed")
    sk.note(0.025, 0, "half outlet (0.1 m in all):\nopens at 0.5 s", "l", dy=16)
    sk.note(0, 0.7, "symmetry plane:\nhalf the tank is meshed", "l")
    sk.note(0.5, 0.6, "walls friction 20°", "r")
    sk.text(0.25, 0.5, "Mohr-Coulomb\nφ = 30°, ψ = 1°\nc = 0\nρ = 1500 kg/m³", cls="sk-small")
    sk.dim((0, 0), (0.5, 0), "0.5 m (half of 1.0 m)", off=-30)
    sk.dim((0.5, 0), (0.5, 1.0), "fill 1.0 m", off=-64)
    sk.gravity()
    return figure(sk, "Plane tank built with the setup tool",
                  "flatBottom template, standard mesh preset (4 mm at the outlet to 20 mm); "
                  "end 2.0 s.")


def s_coutoHopper():
    zt = 0.476
    H = zt + 2.0
    sk = Sketch(-0.5, 0.5, 0, H, h=330, ml=150, mr=200)
    pts = [(-0.175, 0), (-0.5, zt), (-0.5, H), (0.5, H), (0.5, zt), (0.175, 0)]
    sk.poly(pts, "sk-mat", "mat")
    sk.line([(0, -0.05), (0, H + 0.05)], "sk-axis", "axis")
    sk.wall([(-0.5, H), (-0.5, zt), (-0.175, 0)], side=-1)
    sk.wall([(0.175, 0), (0.5, zt), (0.5, H)], side=-1)
    sk.line([(-0.175, 0), (0.175, 0)], "sk-shut", "closed")
    for i, z in enumerate([0.41] + [0.575 + 0.25 * k for k in range(7)]):
        x = 0.5 if z > zt else 0.175 + z * (0.325 / zt)
        sk.parts.append('<circle class="sk-gauge" cx="%.1f" cy="%.1f" r="3.5"/>' % sk.P(x, z))
        sk.text(x, z, "GA%d" % i, "start", "sk-small", dy=4)
    sk.note(0.3, 0.2, "hopper wall 34.3° to the vertical\nfriction arctan 0.20", "r", dy=10)
    sk.note(0.0, 0.0, "outlet 0.35 m:\nopens at 0.5 s", "l", dy=16)
    sk.note(0.0, 2.2, "axis: wedge (axisymmetric),\nonly a thin slice is meshed", "l")
    sk.note(-0.5, 1.2, "wheat, ρ = 856 kg/m³\nφ = 30.17°, ψ = 1°, c = 0\nMC or DP", "l")
    sk.dim((-0.5, H), (0.5, H), "1.0 m", off=10)
    sk.dim((0.5, zt), (0.5, H), "2.0 m", off=-50)
    sk.gravity()
    return figure(sk, "Couto conical silo, wedge model",
                  "Section through the axis; the solver meshes a 1-cell wedge and an STL shell "
                  "follows the steel wall. Starts full with gravity on. GA0 to GA7 mark the normal wall pressure gauges.")


def s_coutoHopperFed():
    zt = 0.476
    H = zt + 2.0
    sk = Sketch(-0.5, 0.5, 0, H, h=330, ml=150, mr=200)
    sk.poly([(-0.175, 0), (-0.5, zt), (-0.5, 1.6), (0.5, 1.6), (0.5, zt), (0.175, 0)],
            "sk-mat", "mat")
    sk.rect(-0.5, 1.6, 0.5, H, "sk-void", "void")
    sk.line([(0, -0.05), (0, H + 0.05)], "sk-axis", "axis")
    sk.wall([(-0.19, H), (-0.5, H), (-0.5, zt), (-0.175, 0)], side=-1)
    sk.wall([(0.175, 0), (0.5, zt), (0.5, H), (0.19, H)], side=-1)
    sk.line([(-0.175, 0), (0.175, 0)], "sk-shut", "closed")
    sk.arrows(-0.15, H - 0.05, 0.15, H - 0.05, 4, 0, -60, "sk-feed", "feed")
    sk.note(-0.19, H, "inlet 0.4 m in the lid:\n120 kg/s from the start,\nat most 1000 Pa", "l", dy=8)
    sk.note(0.0, 0.0, "outlet 0.35 m:\nopens at 0.6 s", "l", dy=16)
    sk.note(0.3, 0.2, "hopper wall 34.3° to the vertical\nfriction arctan 0.20", "r", dy=10)
    sk.note(0.5, 1.9, "empty: the feed\nfalls 0.9 m", "r")
    sk.note(0.5, 1.2, "filled to 1.6 m\nat the start", "r")
    sk.note(-0.5, 1.0, "wheat, ρ = 856 kg/m³\nφ = 30.17°, ψ = 1°, c = 0", "l")
    sk.gravity()
    return figure(sk, "Couto silo fed through a round inlet, wedge model",
                  "Section through the axis; a thin wedge is meshed. The silo starts filled to "
                  "1.6 m, and fresh material falls in from above.")


def s_conicalSilo():
    zt = 0.476
    H = zt + 2.0
    sk = Sketch(-0.5, 0.5, 0, H, h=330, ml=150, mr=200)
    sk.gap["r"] = 64
    sk.poly([(-0.175, 0), (-0.5, zt), (-0.5, H), (0.5, H), (0.5, zt), (0.175, 0)], "sk-mat", "mat")
    sk.line([(0, -0.05), (0, H + 0.05)], "sk-axis", "axis")
    sk.wall([(-0.5, H), (-0.5, zt), (-0.175, 0)], side=-1)
    sk.wall([(0.175, 0), (0.5, zt), (0.5, H)], side=-1)
    sk.line([(-0.175, 0), (0.175, 0)], "sk-shut", "closed")
    sk.note(0.3, 0.2, "cone 34.3° to the vertical", "r", dy=10)
    sk.note(0.5, zt, "sharp corner", "r")
    sk.note(0.5, 1.9, "walls: friction\ncoefficient 0.2", "r")
    sk.note(0.0, 0.0, "outlet 0.35 m:\nopens at 0.5 s", "l", dy=16)
    sk.note(0.0, 2.2, "axis: wedge (axisymmetric)", "l")
    sk.note(-0.5, 1.2, "wheat, ρ = 856 kg/m³\nDrucker-Prager\nβ = 41°, ψ = 1°", "l")
    sk.dim((-0.5, H), (0.5, H), "1.0 m", off=10)
    sk.dim((0.5, zt), (0.5, H), "2.0 m", off=-34)
    sk.gravity(sk.P(0.5, 0)[0] + 60, sk.mt + 6)
    return figure(sk, "Conical silo of Ngo et al. (2027), wedge model",
                  "Section through the axis; the solver meshes a 1-cell wedge and an STL shell "
                  "follows the steel wall. Starts full with gravity on.")


def s_largeSilo():
    zt = 3.86
    H = zt + 8.0
    sk = Sketch(-2, 2, 0, H, h=380, ml=170, mr=210)
    sk.gap["r"] = 64
    sk.poly([(-0.2, 0), (-2, zt), (-2, H), (2, H), (2, zt), (0.2, 0)], "sk-mat", "mat")
    sk.line([(0, -0.2), (0, H + 0.2)], "sk-axis", "axis")
    sk.wall([(-2, H), (-2, zt), (-0.2, 0)], side=-1)
    sk.wall([(0.2, 0), (2, zt), (2, H)], side=-1)
    sk.line([(-0.2, 0), (0.2, 0)], "sk-shut", "closed")
    sk.note(1.2, 2.1, "cone 25° to the vertical", "r", dy=14)
    sk.note(2, zt, "sharp corner", "r")
    sk.note(2, 9.5, "walls: friction\ncoefficient 0.40", "r")
    sk.note(0.0, 0.0, "outlet 0.4 m:\nopens at 1.0 s", "l", dy=16)
    sk.note(0.0, 10.8, "axis: wedge (axisymmetric)", "l")
    sk.note(-2, 7.0, "dry sand, ρ = 1370 kg/m³\nφ = 36°, ψ = 1°, c = 0\nE = 10 MPa", "l")
    sk.dim((-2, H), (2, H), "4.0 m", off=10)
    sk.dim((2, zt), (2, H), "8.0 m", off=-34)
    sk.gravity(sk.P(2, 0)[0] + 60, sk.mt + 6)
    return figure(sk, "Large silo on a cone, wedge model",
                  "Section through the axis; the solver meshes a 1-cell wedge and an STL shell "
                  "follows the wall. Starts full, and gravity comes on over 0.5 s.")


def s_flatBottomedBin():
    sk = Sketch(-0.25, 0.25, 0, 1.05, h=330, ml=160, mr=200)
    sk.gap["r"] = 64
    sk.rect(-0.25, 0, 0.25, 1.0, "sk-mat", "mat")
    sk.rect(-0.25, 1.0, 0.25, 1.05, "sk-void", "void")
    sk.line([(0, -0.02), (0, 1.07)], "sk-axis", "axis")
    sk.wall([(-0.25, 1.05), (-0.25, 0), (-0.05, 0)], side=-1)
    sk.wall([(0.05, 0), (0.25, 0), (0.25, 1.05)], side=-1)
    sk.line([(-0.05, 0), (0.05, 0)], "sk-shut", "closed")
    sk.note(0.25, 0.7, "walls and floor: friction\ncoefficient 0.2", "r")
    sk.note(0.0, 0.0, "outlet 0.1 m:\nopens at 1.0 s", "r", dy=16)
    sk.note(0.0, 0.9, "symmetry plane:\nonly the right half\nis meshed", "l")
    sk.note(-0.25, 0.45, "wheat, ρ = 856 kg/m³\nDrucker-Prager\nβ = 41°, ψ = 5°", "l")
    sk.dim((-0.25, 0), (0.25, 0), "0.5 m", off=-44)
    sk.dim((0.25, 0), (0.25, 1.0), "fill 1.0 m", off=-34)
    sk.gravity(sk.P(0.25, 0)[0] + 60, sk.mt + 6)
    return figure(sk, "Flat-bottomed bin of Ngo et al. (2027)",
                  "Plane strain, one cell deep; the bin is 0.142 m deep.")


def s_wedgeHopper():
    ht = 0.433
    sk = Sketch(-0.3, 0.3, 0, 0.7, h=300, ml=160, mr=200)
    sk.gap["r"] = 64
    sk.poly([(-0.05, 0), (-0.3, ht), (-0.3, 0.59), (0.3, 0.59), (0.3, ht), (0.05, 0)], "sk-mat", "mat")
    sk.rect(-0.3, 0.59, 0.3, 0.7, "sk-void", "void")
    sk.line([(0, -0.02), (0, 0.72)], "sk-axis", "axis")
    sk.wall([(-0.3, 0.7), (-0.3, ht), (-0.05, 0)], side=-1)
    sk.wall([(0.05, 0), (0.3, ht), (0.3, 0.7)], side=-1)
    sk.line([(-0.05, 0), (0.05, 0)], "sk-shut", "closed")
    sk.note(0.19, 0.24, "walls 30° to the vertical,\nfriction coefficient 0.2", "r")
    sk.note(0.0, 0.0, "outlet 0.1 m:\nopens at 0.3 s", "r", dy=16)
    sk.note(0.0, 0.5, "symmetry plane:\nonly the right half\nis meshed", "l")
    sk.note(-0.15, 0.2, "wheat, ρ = 856 kg/m³\nDrucker-Prager\nβ = 41°, ψ = 5°", "l")
    sk.dim((-0.3, 0.7), (0.3, 0.7), "0.6 m", off=10)
    sk.dim((0.3, 0), (0.3, 0.59), "fill 0.59 m", off=-34)
    sk.gravity()
    return figure(sk, "Plane wedge hopper of Ngo et al. (2027)",
                  "Plane strain, a slice of 25 mm; the cells follow the hopper wall.")


def s_airImpededHopper():
    yt, Ht = 0.1212, 0.3212
    sk = Sketch(-0.1, 0.1, 0, Ht, h=270)
    sk.poly([(-0.03, 0), (-0.1, yt), (-0.1, 0.271), (0.1, 0.271), (0.1, yt), (0.03, 0)],
            "sk-mat", "mat")
    sk.poly([(-0.1, 0.271), (-0.1, Ht), (0.1, Ht), (0.1, 0.271)], "sk-gasfill", "gas")
    sk.wall([(-0.1, Ht), (-0.1, yt), (-0.03, 0)], side=-1)
    sk.wall([(0.03, 0), (0.1, yt), (0.1, Ht)], side=-1)
    sk.line([(-0.03, 0), (0.03, 0)], "sk-shut", "closed")
    sk.line([(-0.1, Ht), (0.1, Ht)], "sk-open", "open")
    sk.arrows(-0.03, -0.004, 0.03, -0.004, 2, 0, -16, "sk-feed", "feed")
    sk.arrow(0, 0.05, 0, -24, "sk-flow", "flow")
    sk.note(0, Ht, "top: gauge pressure 0", "r", dy=-8)
    sk.note(0.065, 0.06, "hopper walls 30° to the\nvertical, friction 20°,\nsealed to the gas", "r")
    sk.note(0, 0, "slot 60 mm: wall until\n0.15 s, then open; p = 0", "l", dy=24)
    sk.note(-0.1, 0.2, "quartz sand d = 0.2 mm\nMC φ = 30°, c = 0\nair in the pores", "l")
    sk.text(0.0, 0.14, "pore pressure\nfalls here", cls="sk-small")
    sk.dim((-0.1, Ht), (0.1, Ht), "0.20 m", off=10)
    sk.gravity()
    return figure(sk, "Plane hopper of fine sand with air in the pores",
                  "dry/ runs the same case without the gas. 544 body-fitted cells, one 12.5 mm "
                  "cell deep.")


def s_fluidisedDamBreak():
    sk = Sketch(0, 3.0, 0, 0.45, w=470, h=400)
    sk.vex = 2.0
    sk.gap["r"] = 44
    sk.rect(0, 0, 0.2, 0.4, "sk-mat", "mat")
    sk.rect(0.2, 0, 3.0, 0.45, "sk-void", "void")
    sk.rect(0, 0.4, 0.2, 0.45, "sk-void")
    sk.wall([(0, 0.45), (0, 0), (3.0, 0), (3.0, 0.45)], side=-1)
    sk.line([(0, 0.45), (3.0, 0.45)], "sk-open", "open")
    sk.line([(0.2, 0), (0.2, 0.4)], "sk-shut2")
    sk.arrows(0.0, -0.075, 0.2, -0.075, 3, 0, 14, "sk-flow", "flow")
    sk.arrow(0.3, 0.33, 46, 0, "sk-feed", "feed")
    sk.text(0.66, 0.31, "gate removed at t = 0", "start", "sk-small")
    sk.text(0.66, 0.16, "runs out about 5.5 to 6 h0", "start", "sk-small")
    sk.note(0.1, -0.075, "floorRes: porous floor under the column;\nthe air carries "
            "the column's weight", "l", dy=30)
    sk.note(3.0, 0.3, "side walls smooth\nfloor 22°\ntop open", "r")
    sk.note(0.0, 0.2, "75 μm glass beads\nMC φ = 24°, μ(I)\nfully supported\nat the start", "l")
    sk.dim((0, 0.45), (0.2, 0.45), "x0 = 0.2 m", off=10)
    sk.dim((3.0, 0), (3.0, 0.45), "0.45 m", off=-24)
    sk.dim((0.2, 0), (3.0, 0), "channel 3.0 m", off=-60)
    sk.dim((0.2, 0), (0.2, 0.4), "h0 = 0.4 m", off=-14)
    sk.gravity(sk.P(3.0, 0)[0] - 20, sk.P(3.0, 0.45)[1] - 50)
    return figure(sk, "Fluidised column collapsing along a channel",
                  "Heights drawn at twice the length scale. Plane, one 10 mm cell deep; 10 mm (300 × 45) or 5 mm cells. "
                  "The pore pressure diffuses and lowers the friction.")


def s_ergunPackedBed():
    sk = Sketch(0, 0.05, 0, 0.3, h=240, ml=170, mr=200)
    sk.rect(0, 0, 0.05, 0.3, "sk-mat", "mat")
    sk.wall([(0, 0.3), (0, 0)], side=1)
    sk.wall([(0.05, 0), (0.05, 0.3)], side=1)
    sk.line([(0, 0.3), (0.05, 0.3)], "sk-open", "open")
    sk.line([(0, 0), (0.05, 0)], "sk-inflow")
    sk.arrows(0, -0.03, 0.05, -0.03, 2, 0, 20, "sk-flow", "flow")
    sk.arrows(0, 0.31, 0.05, 0.31, 2, 0, 20, "sk-flow")
    sk.note(0.025, 0.3, "top open: p = 0 (gauge)", "r", dy=-14)
    sk.note(0.025, -0.02, "air in through the floor\nat 0.1 m/s (superficial)", "r", dy=14)
    sk.note(0.05, 0.15, "sides sealed", "r")
    sk.note(0, 0.15, "rigid bed of 0.5 mm sand,\n0.3 m tall, gas fraction 0.40\nno gravity", "l")
    return figure(sk, "Air flow through a packed column (Ergun)",
                  "The grains are held still (coupled no); 10 × 60 cells of 5 mm.")


def s_consolidatingColumn():
    sk = Sketch(0, 0.0125, 0, 1.0, h=260, scale=260, ml=190, mr=200)
    sk.rect(0, 0, 0.0125, 1.0, "sk-mat", "mat")
    sk.wall([(0, 1.0), (0, 0), (0.0125, 0), (0.0125, 1.0)], side=-1)
    sk.line([(0, 1.0), (0.0125, 1.0)], "sk-open", "open")
    sk.arrow(0.00625, 1.10, 0, -22, "sk-load", "load")
    sk.note(0.00625, 1.0, "2 kPa on the top from t = 0;\ntop drained (p = 0)", "r", dy=-12)
    sk.note(0.0125, 0.4, "sides and base smooth\nand sealed to the gas", "r")
    sk.note(0, 0.5, "column 1.0 m tall, 80 cells\n0.1 mm quartz powder\n"
            "linear elastic, M = 1.35 MPa\nair in the pores, no gravity", "l")
    return figure(sk, "Air-filled column loaded on its drained top (Terzaghi)",
                  "One cell wide (1D); width not to scale.")


def s_fluidisationOnset():
    sk = Sketch(0, 0.02, 0, 0.1, h=240, ml=180, mr=210)
    sk.rect(0, 0, 0.02, 0.05, "sk-mat", "mat")
    sk.rect(0, 0.05, 0.02, 0.1, "sk-void", "void")
    sk.wall([(0, 0.1), (0, 0)], side=1)
    sk.wall([(0.02, 0), (0.02, 0.1)], side=1)
    sk.line([(0, 0.1), (0.02, 0.1)], "sk-open", "open")
    sk.line([(0, 0), (0.02, 0)], "sk-inflow")
    sk.arrows(0, -0.008, 0.02, -0.008, 2, 0, 18, "sk-flow", "flow")
    sk.note(0.01, -0.006, "air in through the floor:\nspeed ramped 0 to 1.4 Umf\nover 0.28 s",
            "r", dy=14)
    sk.note(0.01, 0.1, "top open (p = 0)", "r", dy=-12)
    sk.note(0.02, 0.07, "air above the bed\n(gasFlow)", "r")
    sk.note(0, 0.025, "0.2 mm quartz, 50 mm deep\nMC φ = 30°, c = 0\nat rest, K0 = ν/(1-ν)",
            "l")
    sk.note(0.0, 0.08, "smooth walls", "l")
    sk.gravity()
    return figure(sk, "Sand bed with air blown in through its floor",
                  "20 mm × 100 mm, 8 × 40 cells; the floor pressure is compared with Ergun "
                  "and the bed weight.")


def s_hotAirPackedBed():
    sk = Sketch(0, 0.6, 0, 0.06, w=380, ml=150, mr=150, mt=40, mb=50)
    sk.rect(0, 0, 0.6, 0.06, "sk-cold", "cold")
    sk.poly([(0, 0), (0.1, 0), (0.16, 0.06), (0, 0.06)], "sk-hot", "hot")
    sk.wall([(0, 0.06), (0.6, 0.06)], side=-1)
    sk.wall([(0.6, 0), (0, 0)], side=-1)
    sk.line([(0.6, 0), (0.6, 0.06)], "sk-open", "open")
    sk.arrows(-0.08, 0, -0.08, 0.06, 2, 24, 0, "sk-flow", "flow")
    sk.arrows(0.62, 0, 0.62, 0.06, 2, 24, 0, "sk-flow")
    sk.arrow(0.2, 0.03, 40, 0, "sk-heat", "heat")
    sk.text(0.38, 0.022, "bed at 20 °C", cls="sk-small")
    sk.note(0, 0.06, "air in at 120 °C,\n1 m/s superficial", "l", dy=-24)
    sk.note(0.6, 0.03, "out: p = 0", "r")
    sk.note(0.3, 0.06, "thermal front moves to the right", "r", dy=-22)
    sk.dim((0, 0), (0.6, 0), "0.6 m, 300 cells", off=-26)
    return figure(sk, "Hot air entering a cold packed column (Schumann)",
                  "Rigid bed of 20 mm grains, no gravity, two temperatures (grains and gas); "
                  "height not to scale.")


def s_movingBedHeatedWall():
    sk = Sketch(0, 0.0025, 0, 0.5, h=260, scale=None, ml=200, mr=210)
    sk.s = 260 / 0.5
    sx = 60 / 0.0025          # gap drawn 60 px wide: not to scale
    sk.W = sk.ml + 60 + 210

    def P(x, y, s=sk):
        return (s.ml + x * sx, s.mt + (0.5 - y) * s.s)
    sk.P = P
    sk.H = sk.mt + 260 + 40
    sk.gap["r"] = 40
    sk.gap["l"] = 70
    sk.rect(0, 0, 0.0025, 0.5, "sk-hot", "hot")
    sk.line([(0, -0.01), (0, 0.51)], "sk-axis", "axis")
    sk.wall([(0.0025, 0.5), (0.0025, 0)], side=1)
    sk.line([(0, 0.5), (0.0025, 0.5)], "sk-inflow")
    sk.line([(0, 0), (0.0025, 0)], "sk-open", "open")
    sk.arrows(0, 0.56, 0.0025, 0.56, 2, 0, -22, "sk-feed", "feed")
    sk.arrows(0.0037, 0.05, 0.0037, 0.45, 4, -24, 0, "sk-heat", "heat")
    sk.note(0.00125, 0.5, "inlet: bed at 480 °C, 1 m/s", "r", dy=-36)
    sk.note(0.0025, 0.3, "heated plate wall:\nq = 5000 W/m²,\nnear-wall air gap 35 μm", "r")
    sk.note(0.00125, 0.0, "outlet open", "r", dy=18)
    sk.note(0, 0.25, "mid-plane mid: smooth,\nadiabatic (half the 5 mm gap)", "l")
    sk.note(0, 0.42, "plug flow, k_eff = 0.28 W/(m K)", "l")
    sk.dim((0, 0.5), (0, 0), "0.5 m", off=-50)
    return figure(sk, "Moving bed past a heated plate (Adapa)",
                  "Half the 5 mm gap is meshed (10 × 200 cells); the width is stretched, not "
                  "to scale.")


def s_heatedAirChannel():
    sk = Sketch(0, 0.06, 0, 0.002, w=380, ml=150, mr=150, mt=46, mb=50)
    sk.s = 380 / 0.06
    sy = 60 / 0.002

    def P(x, y, s=sk):
        return (s.ml + x * s.s, s.mt + (0.002 - y) * sy)
    sk.P = P
    sk.H = sk.mt + 60 + 50
    sk.rect(0, 0, 0.06, 0.002, "sk-gasfill", "gas")
    sk.wall([(0, 0.002), (0.06, 0.002)], side=-1)
    sk.wall([(0.06, 0), (0, 0)], side=-1)
    sk.line([(0, 0), (0, 0.002)], "sk-open", "open")
    sk.line([(0.06, 0), (0.06, 0.002)], "sk-open")
    for f in (0.25, 0.5, 0.75):
        u = 4 * f * (1 - f)
        sk.arrow(0.002, 0.002 * f, 40 * u + 4, 0, "sk-flow", "flow")
    sk.note(0.0, 0.001, "air in at 30 °C,\nPoiseuille, mean 0.53 m/s", "l")
    sk.note(0.06, 0.001, "out (Δp = 1.73 Pa\nacross the channel)", "r")
    sk.note(0.03, 0.002, "plates at 20 °C (top and bottom)", "r", dy=-26)
    sk.dim((0, 0), (0.06, 0), "60 mm, 200 cells", off=-26)
    sk.text(0.035, 0.0009, "H = 2 mm", cls="sk-small")
    return figure(sk, "Air heated between two cold plates",
                  "Air only (no grains); the height is stretched, not to scale. 200 × 16 cells.")


def cyl_silo(mode):
    """The small cylindrical silo (decision 0146) in one of its three modes."""
    top, fill = 0.6, 0.5
    sk = Sketch(-0.1, 0.1, 0, top, h=300, ml=170, mr=200)
    mat, matkey = ("sk-hot", "hot") if mode == "solidFluidThermal" else ("sk-mat", "mat")
    sk.rect(-0.1, 0, 0.1, fill, mat, matkey)
    if mode == "solid":
        sk.rect(-0.1, fill, 0.1, top, "sk-void", "void")
    else:
        sk.rect(-0.1, fill, 0.1, top, "sk-gasfill", "gas")
    sk.line([(0, -0.02), (0, top + 0.02)], "sk-axis", "axis")
    sk.wall([(-0.1, top), (-0.1, 0), (-0.03, 0)], side=-1)
    sk.wall([(0.03, 0), (0.1, 0), (0.1, top)], side=-1)
    sk.line([(-0.03, 0), (0.03, 0)], "sk-shut", "closed")
    sk.line([(-0.1, top), (0.1, top)], "sk-open", "open")
    if mode != "solid":
        sk.arrow(0, 0.07, 0, -24, "sk-flow", "flow")
    if mode == "solidFluidThermal":
        sk.arrows(0.1, 0.06, 0.1, 0.44, 3, 20, 0, "sk-heat", "heat")
        sk.note(0.1, 0.5, "wall convective:\nh = 10 W/(m² K) to 20 °C;\nfloor adiabatic", "r",
                dy=8)
        sk.note(-0.1, 0.25, "wheat and air at 70 °C\nc = 1620 J/(kg K)\nk = 0.16 W/(m K)", "l")
    else:
        sk.note(0.1, 0.4, "wall and floor:\nfriction 0.20", "r")
        sk.note(-0.1, 0.25, "wheat (Couto): ρ = 856 kg/m³\nφ = 30.17°, ψ = 1°, c = 0\nMC with μ(I), d = 4 mm"
                + ("" if mode == "solid" else "\nair in the pores"), "l")
    sk.note(0.0, 0.0, "outlet 60 mm: wall until\n0.4 s, then open"
            + ("" if mode == "solid" else "; p = 0"), "r", dy=24)
    sk.note(0.0, top, "top open at 0.6 m" + ("" if mode == "solid" else ", gauge pressure 0")
            + "\nfill 0.50 m; axis: wedge", "l", dy=-6)
    sk.dim((-0.1, 0), (0.1, 0), "0.20 m", off=-40)
    sk.gravity(sk.P(-0.1, 0)[0] - 40, sk.P(0, 0.12)[1])
    title = {"solid": "Flat-bottomed cylindrical silo of wheat",
             "solidFluid": "Cylindrical silo of wheat with air in the pores",
             "solidFluidThermal": "Cylindrical silo of hot wheat and hot air"}[mode]
    return figure(sk, title, "Section through the axis, drawn to scale; the solver meshes a 5° "
                  "wedge. Coarse 1,958 cells (5 mm over the outlet), fine 7,876 (2.5 mm), "
                  "xfine 18,542 (1 mm).")


def sand_box(sk, w, top, fill, x, bw, bh, key="body"):
    """A box of material with a body standing on it: x left edge, bw x bh."""
    sk.rect(0, 0, w, fill, "sk-mat", "mat")
    sk.rect(0, fill, w, top, "sk-void", "void")
    sk.wall([(0, top), (0, 0), (w, 0), (w, top)], side=-1)
    sk.rect(x, fill, x + bw, fill + bh, "sk-body", key)


def s_fallingBlock():
    sk = Sketch(0, 0.4, 0, 0.4, h=260)
    sk.gap["r"] = 64
    sand_box(sk, 0.4, 0.4, 0.15, 0.1025, 0.06, 0.16)
    sk.arrow(0.1325, 0.36, 0, -26, "sk-load", "load")
    sk.note(0.1625, 0.27, "steel block, 60 x 160 mm, free:\n0.7536 kg in the 10 mm slice\n"
            "starts at 1 m/s down, 6 rad/s", "r")
    sk.note(0.0, 0.08, "sand, 0.15 m deep\nφ = 35°, c = 0\nρ = 1800 kg/m³", "l")
    sk.note(0.4, 0.05, "sides, floor and block:\nfriction 20°", "r")
    sk.dim((0, 0), (0.4, 0), "0.40 m", off=-30)
    sk.gravity()
    return figure(sk, "Steel block that falls into sand",
                  "Plane strain, one 10 mm cell deep; 40 × 40 cells. Weight and contact forces move and turn the block.")


def s_deformablePad():
    sk = Sketch(0, 0.4, 0, 0.32, h=230)
    sk.gap["r"] = 64
    sand_box(sk, 0.4, 0.32, 0.15, 0.1525, 0.1, 0.1, "soft")
    for i in range(1, 10):
        sk.line([(0.1525 + 0.01 * i, 0.15), (0.1525 + 0.01 * i, 0.25)], "sk-lead")
        sk.line([(0.1525, 0.15 + 0.01 * i), (0.2525, 0.15 + 0.01 * i)], "sk-lead")
    sk.arrows(0.1525, 0.29, 0.2525, 0.29, 3, 0, -22, "sk-load", "load")
    sk.note(0.2525, 0.2, "rubber pad, 100 x 100 mm:\nE = 1 MPa, ν = 0.3\n10 × 10 finite elements", "r")
    sk.note(0.2, 0.25, "top face pushed down\nat 0.1 m/s, 35 mm", "l", dy=-14)
    sk.note(0.0, 0.08, "sand, E = 10 MPa\nφ = 35°, c = 0", "l")
    sk.note(0.4, 0.05, "friction 20°\neverywhere", "r")
    sk.dim((0, 0), (0.4, 0), "0.40 m", off=-30)
    sk.gravity()
    return figure(sk, "Soft pad pressed into sand",
                  "Plane strain, one 10 mm cell deep; 40 × 32 cells. The pad and the sand both deform.")


def s_adhesivePile():
    sk = Sketch(0, 6, 0, 6.2, h=290)
    sk.gap["r"] = 64
    sand_box(sk, 6, 4.6, 4, 2.775, 0.5, 2)
    sk.arrow(3.025, 6.6, 0, -22, "sk-load", "load")
    sk.note(3.275, 5, "rigid pile, B = 0.5 m\n0.05 m/s down, 1 m\n"
            "sticky (2 kPa) or smooth", "r")
    sk.note(0.0, 2, "soft undrained clay:\nφ = 0, c = 2 kPa\nE = 0.6 MPa", "l")
    sk.note(6, 1, "sides and floor smooth", "r")
    sk.dim((0, 0), (6, 0), "6 m", off=-30)
    sk.dim((6, 0), (6, 4), "4 m", off=-26)
    sk.gravity()
    return figure(sk, "Pile pushed into sticky clay",
                  "Plane strain, 0.1 m cells (60 × 46). Two runs that differ only in the adhesion of the pile.")


def s_compactionColumn():
    sk = Sketch(-0.1, 0.1, 0, 1.1, h=300)
    sk.gap["r"] = 40
    sk.rect(-0.1, 0, 0.1, 1.0, "sk-mat", "mat")
    sk.rect(-0.1, 1.0, 0.1, 1.1, "sk-void", "void")
    sk.wall([(-0.1, 1.1), (-0.1, 0), (0.1, 0), (0.1, 1.1)], side=-1)
    sk.note(0.1, 0.9, "loose on top:\n600 kg/m³ as poured", "r")
    sk.note(0.1, 0.1, "packed at the bottom", "r")
    sk.note(-0.1, 0.5, "compaction cap:\nλ* = 0.03, p₀ = 100 Pa\nφ = 30°, E = 2 MPa", "l")
    sk.note(-0.1, 0.05, "smooth walls: each layer\ncarries the full weight above", "l", dy=8)
    sk.dim((0.1, 0), (0.1, 1.0), "fill 1.0 m", off=-24)
    sk.gravity()
    return figure(sk, "Column of powder that packs under its weight",
                  "Drawn five times wider than it is (40 mm). 2 × 55 cells of 20 mm; gravity comes on over 2 s.")


def s_heatedMetalPunch():
    sk = Sketch(0, 0.06, 0, 0.045, w=380, h=250)
    sk.gap["r"] = 40
    sk.gap["l"] = 48
    sk.rect(0, 0, 0.06, 0.03, "sk-cold")
    sk.rect(0, 0.03, 0.06, 0.034, "sk-void", "void")
    sk.wall([(0, 0.034), (0, 0), (0.06, 0), (0.06, 0.034)], side=-1)
    sk.rect(0.02525, 0.03, 0.03525, 0.04, "sk-body", "body")
    sk.arrows(0.02525, 0.0455, 0.03525, 0.0455, 2, 0, -20, "sk-load", "load")
    sk.text(0.03, 0.013, "aluminium at 20 °C\nyield stress 100 MPa, hardening 100 MPa")
    sk.note(0.035, 0.036, "smooth rigid punch, B = 10 mm:\n4 m/s, 3 mm deep", "r", dy=-8)
    sk.note(0.06, 0.012, "smooth die", "r")
    sk.note(0.0, 0.02, "90 % of the plastic\nwork becomes heat", "l")
    sk.dim((0, 0), (0.06, 0), "60 mm", off=-30)
    sk.dim((0, 0.03), (0, 0), "30 mm", off=-22)
    return figure(sk, "Punch pressed into a block of aluminium",
                  "Plane strain, 1 mm cells (60 × 34); no gravity. The blue block is the metal.")


def s_importedMesh():
    W, b, hc, H = 0.30, 0.06, 0.42, 0.75
    sk = Sketch(0, W, 0, H, h=320)
    sk.gap["r"] = 60
    sk.poly([(W - b, 0), (0, hc), (0, 0.65), (W, 0.65), (W, 0)], "sk-mat", "mat")
    sk.rect(0, 0.65, W, H, "sk-void", "void")
    sk.wall([(0, H), (0, hc), (W - b, 0)], side=-1)
    sk.wall([(W, 0), (W, H)], side=-1)
    sk.line([(W - b, 0), (W, 0)], "sk-shut", "closed")
    sk.line([(0, H), (W, H)], "sk-open", "open")
    sk.note(W - b / 2, 0, "outlet: 60 mm slot,\nopens at 0.4 s", "r", dy=18)
    sk.note(W, 0.3, "uprightWall", "r")
    sk.note(0.12, 0.21, "inclinedWall,\n30° to the vertical", "l")
    sk.note(0, 0.55, "leftWall", "l")
    sk.note(0.05, H, "lid (open)", "l", dy=-4)
    sk.text(0.16, 0.5, "φ = 32°, c = 0\nρ = 1500 kg/m³")
    sk.dim((0, H), (W, H), "0.30 m", off=16)
    sk.dim((W, 0), (W, 0.65), "fill 0.65 m", off=-34)
    sk.gravity()
    return figure(sk, "Hopper meshed in Gmsh, with the names of its sides",
                  "992 hexahedra, one cell deep; walls with 20° friction. The names come from hopper.geo.")


def s_squareSilo3D():
    sk = Sketch(0, 0.62, -0.03, 0.62, w=440, h=290)
    sk.gap["r"] = 40
    # upright section through the middle on the left, floor plan on the right
    sk.rect(0, 0, 0.2, 0.6, "sk-mat", "mat")
    sk.wall([(0.06, 0), (0.2, 0), (0.2, 0.62)], side=-1)
    sk.line([(0, -0.02), (0, 0.64)], "sk-axis", "axis")
    sk.line([(0, 0), (0.06, 0)], "sk-shut", "closed")
    sk.note(0.03, 0, "outlet 60 × 60 mm\n(120 × 120 in the whole)\nopens at 0.3 s", "l", dy=8)
    sk.note(0, 0.4, "symmetry plane", "l")
    sk.text(0.1, 0.3, "sand\nφ = 35°\nfill 0.6 m", cls="sk-small")
    sk.text(0.1, 0.65, "upright section", cls="sk-small")
    x, y = 0.38, 0.16
    sk.rect(x, y, x + 0.2, y + 0.2, "sk-mat")
    sk.line([(x, y + 0.23), (x, y), (x + 0.23, y)], "sk-axis")
    sk.wall([(x + 0.2, y), (x + 0.2, y + 0.2), (x, y + 0.2)], side=-1)
    sk.line([(x, y + 0.06), (x + 0.06, y + 0.06), (x + 0.06, y)], "sk-shut")
    sk.text(x + 0.1, y + 0.28, "seen from above", cls="sk-small")
    sk.dim((x, y), (x + 0.2, y), "0.2 m", off=-22)
    sk.note(x + 0.2, y + 0.1, "walls: friction 20°", "r")
    return figure(sk, "A quarter of a square silo in three dimensions",
                  "Two symmetry planes: a quarter of the silo is meshed, 20 × 62 × 20 cells of 10 mm.")


def s_clusterRun():
    sk = Sketch(0, 0.4, 0, 0.62, h=260)
    sk.gap["r"] = 64
    sk.rect(0, 0, 0.4, 0.5, "sk-mat", "mat")
    sk.rect(0, 0.5, 0.4, 0.62, "sk-void", "void")
    tank_walls(sk, 0.17, 0.23, 0.62, "0.2 s", lid=True)
    for i in range(1, 4):
        sk.line([(0.1 * i, 0), (0.1 * i, 0.62)], "sk-lead")
    for i in range(4):
        sk.text(0.05 + 0.1 * i, 0.25, "rank\n%d" % i, cls="sk-small")
    sk.note(0.2, 0.0, "outlet 0.06 m,\nopens at 0.2 s", "r", dy=18)
    sk.note(0.4, 0.4, "each rank computes a strip\non its own processor", "r")
    sk.note(0.0, 0.3, "small tank of sand,\n10 mm cells", "l")
    sk.gravity()
    return figure(sk, "Small tank split over four processors",
                  "The case is small on purpose: the job script, the stop at the time limit and the "
                  "restart are what it shows.")


def s_directShear():
    W, H, hs = 0.06, 0.02, 0.0105
    sk = Sketch(-0.006, W + 0.006, 0, 0.03, w=420, h=260)
    sk.gap["r"] = 64
    sk.gap["l"] = 64
    sk.rect(0, 0, W, H, "sk-mat", "mat")
    sk.wall([(0, hs), (0, 0), (W, 0), (W, hs)], side=-1)
    sk.rect(-0.004, hs, 0, 0.028, "sk-body", "body")
    sk.rect(W, hs, W + 0.004, 0.028, "sk-body")
    sk.rect(0, H, W, 0.028, "sk-body")
    sk.arrows(0.01, 0.0315, 0.05, 0.0315, 3, 0, -16, "sk-load", "load")
    sk.arrow(W + 0.005, 0.022, 26, 0, "sk-load")
    sk.note(W, 0.025, "upper frame and platen\nmove at 10 mm/s", "r")
    sk.note(0.0, 0.026, "platen: free body,\nnormal stress 25, 50, 100 kPa", "l")
    sk.note(0.0, 0.004, "lower box fixed,\nsmooth walls", "l")
    sk.note(W, 0.006, "Mohr-Coulomb\nφ = 30°, ψ = 0, c = 0", "r")
    sk.dim((0, 0), (W, 0), "60 mm", off=-30)
    sk.dim((W, 0), (W, H), "20 mm", off=-26)
    return figure(sk, "Virtual direct shear box",
                  "Plane strain, 2 mm cells; no gravity. The wall shear test is the same frame "
                  "on a plate with 15° wall friction.")


CASES = {n[2:]: f for n, f in globals().items() if n.startswith("s_")}
for _m in ("solid", "solidFluid", "solidFluidThermal"):
    CASES["cylindricalSilo-" + _m] = (lambda m: lambda: cyl_silo(m))(_m)


def insert(name):
    page = os.path.join(MAN, "tut-%s.html" % name)
    src = open(page, encoding="utf-8").read()
    block = CASES[name]()
    if BEGIN in src:
        src = re.sub(re.escape(BEGIN) + ".*?" + re.escape(END), lambda m: block, src,
                     flags=re.S)
    else:
        i = src.index("</dl>") + len("</dl>")
        src = src[:i] + "\n\n" + block + src[i:]
    open(page, "w", encoding="utf-8").write(src)


def main():
    names = sys.argv[1:] or sorted(CASES)
    for n in names:
        insert(n)
    print("sketches written: %d" % len(names))


if __name__ == "__main__":
    main()

"""Template box (WP UI.3): a rectangle in plane strain, one cell thick,
with a boundary condition per side. It covers the box-shaped tutorials:
packed beds and columns with air blown through them (ergunPackedBed,
consolidatingColumn, fluidisationOnset, hotAirPackedBed), channels
(heatedAirChannel), a moving bed fed through one side and leaving
through the other (movingBedHeatedWall) and a dam break with a reservoir
(fluidisedDamBreak: splitX gives the floor under the reservoir its own
patch for the air).

Patches: left, right, bottom, top (bottom split in bottomLeft and
bottomRight with splitX), outlet (a strip of the floor, outletWidth),
inlet (a strip of the top, inletWidth), frontAndBack (empty). Each side
takes the userMesh conditions (wall, outlet, inlet, symmetry, free, load)
under boundaries:, by default walls with the walls friction, a free top
and an outlet that opens at the run openTime (UI.8: the T0 tanks).
Uniform cells of about cellSize; blockMesh.
"""

import math

from . import foam, schema, usermesh
from .schema import AUTO, E
from .conical import extruded_stl

R_ = schema.REQUIRED
SCHEMA = {
    "geometry": [
        E("width", R_, "m", "width of the box (x)"),
        E("height", R_, "m", "height of the box (y, gravity along -y)"),
        E("fillXMin", None, "m", "material fills the box from here (empty: the left side)"),
        E("fillXMax", None, "m", "... to here (empty: the right side)"),
        E("fillYMin", None, "m", "material from this height (empty: the floor)"),
        E("fillYMax", None, "m", "material up to this height (empty: the top)"),
        E("splitX", None, "m", "split the floor at this x into bottomLeft and bottomRight "
          "(e.g. air in under a reservoir only); empty: one bottom patch", level="advanced"),
        E("outletWidth", None, "m", "an outlet of this width in the floor (patch outlet; "
          "closed until the run openTime); empty: none"),
        E("outletX", "centre", "m", "left edge of the outlet; centre: in the middle",
          level="advanced"),
        E("inletWidth", None, "m", "an inlet of this width in the top (patch inlet; set its "
          "speed under boundaries); empty: none"),
        E("inletX", "centre", "m", "left edge of the inlet; centre: in the middle",
          level="advanced"),
        E("footingWidth", None, "m", "a rigid strip footing (an STL body) of this width "
          "pushed into the material from its top; empty: none"),
        E("footingX", "centre", "m", "left edge of the footing; centre: in the middle"),
        E("footingHeight", AUTO, "m", "height of the footing block; auto: half its width",
          level="advanced"),
        E("footingSpeed", 0.01, "m/s", "the footing moves down at this speed"),
        E("footingFriction", 0.0, "deg", "friction between footing and material (0: smooth)"),
        E("depth", "auto", "m", "thickness of the plane mesh (one cell); auto: cellSize; "
          "results are per metre", level="advanced"),
    ],
    "walls": [
        E("friction", 0.0, "deg", "friction of the sides that are walls by default (left, "
          "right, bottom); boundaries: sets each side"),
    ],
    "mesh": [
        E("preset", "standard", "", "standard: about 40 cells across the shorter side; "
          "fine: 80", ["standard", "fine"]),
        E("cellSize", "preset", "m", "cell size (square cells); preset: the shorter side / 40 "
          "(standard) or / 80 (fine)"),
        E("nx", "auto", "", "cells across the width; auto: from cellSize", level="advanced"),
        E("ny", "auto", "", "cells up the height; auto: from cellSize", level="advanced"),
    ],
}
PRESETS = {"standard": {}, "fine": {}}
BOUNDARIES = True
SIDES = ["left", "right", "bottom", "top"]


def default_boundaries(fr, names):
    b = {}
    for p in names:
        if p == "top":
            b[p] = {"type": "free"}
        elif p == "outlet":
            b[p] = {"type": "outlet", "friction": fr}
        elif p != "inlet":                      # an inlet needs its speed: boundaries
            b[p] = {"type": "wall", "friction": fr}
    return b


def strip(g, key, W, h, what):
    """The x range of the outlet or inlet strip, or None."""
    if g.get(key + "Width") is None:
        return None
    b = float(g[key + "Width"])
    x = (W - b) / 2 if g.get(key + "X") in ("centre", None) else float(g[key + "X"])
    if b <= 0 or x < 0 or x + b > W + 1e-12:
        raise ValueError(f"geometry: the {what} ({key}Width {b:g} m from {x:g} m) must fit "
                         f"in the box width {W:g} m")
    return x, x + b


def build(cfg, src):
    g, w, m, run, mat = cfg["geometry"], cfg["walls"], cfg["mesh"], cfg["run"], cfg["material"]
    W, H = float(g["width"]), float(g["height"])
    if W <= 0 or H <= 0:
        raise ValueError("geometry: width and height must be positive")
    across = 80 if m.get("preset") == "fine" else 40
    h = min(W, H) / across if m["cellSize"] in ("preset", None) else float(m["cellSize"])
    nx = max(1, round(W / h)) if m["nx"] in ("auto", None) else int(m["nx"])
    ny = max(1, round(H / h)) if m["ny"] in ("auto", None) else int(m["ny"])
    depth = min(W / nx, H / ny) if g["depth"] in ("auto", None) else float(g["depth"])
    split = g.get("splitX")
    if split is not None:
        split = float(split)
        if not 0 < split < W:
            raise ValueError(f"geometry: splitX must be inside the box (0 to {W:g} m)")
    out = strip(g, "outlet", W, h, "outlet")
    inl = strip(g, "inlet", W, h, "inlet")
    if out and split is not None and out[0] < split < out[1]:
        raise ValueError("geometry: splitX falls inside the outlet")
    names = (["left", "right", "top"] + (["inlet"] if inl else [])
             + (["bottomLeft", "bottomRight"] if split else ["bottom"])
             + (["outlet"] if out else []))
    bnd = default_boundaries(float(w["friction"]), names)
    given = cfg.get("boundaries") or {}
    unknown = set(given) - set(names)
    if unknown:
        raise ValueError(f"boundaries: the box has no patch {', '.join(sorted(unknown))} "
                         f"(its sides: {', '.join(names)})")
    bnd.update(given)
    if inl and "inlet" not in bnd:
        raise ValueError("boundaries: inlet: give its speed (type inlet, speed in m/s)")
    bnd = {p: bnd[p] for p in names}
    loads = {}
    walls, outlets, inlets, types = usermesh.parse_boundaries(bnd, run, mat, loads)
    for p, d in bnd.items():
        if (d.get("type") if isinstance(d, dict) else d) in ("wedge", "empty"):
            raise ValueError(f"boundaries: {p}: a side of the box cannot be {d['type']}")
    # blockMesh: a row of blocks side by side, split where a floor or top
    # patch changes (splitX, the outlet and inlet edges)
    z0, z1 = -0.5 * depth, 0.5 * depth
    cuts = [split] + [e for r in (out, inl) if r for e in r]
    xs = [0.0] + sorted({c for c in cuts if c is not None and 1e-9 < c < W - 1e-9}) + [W]
    pts = [(x, y, z) for z in (z0, z1) for y in (0.0, H) for x in xs]
    nxx = len(xs)

    def v(i, j, k):                       # x index, y index (0, 1), z index
        return k * 2 * nxx + j * nxx + i
    edges = [round(nx * x / W) for x in xs]
    for i in range(1, nxx):               # at least one cell per block
        edges[i] = max(edges[i], edges[i - 1] + 1)
    ncols = [edges[i + 1] - edges[i] for i in range(nxx - 1)]
    blocks = "".join(f"    hex ({v(i, 0, 0)} {v(i + 1, 0, 0)} {v(i + 1, 1, 0)} {v(i, 1, 0)} "
                     f"{v(i, 0, 1)} {v(i + 1, 0, 1)} {v(i + 1, 1, 1)} {v(i, 1, 1)}) "
                     f"({n} {ny} 1) simpleGrading (1 1 1)\n" for i, n in enumerate(ncols))
    last = nxx - 1

    def inside(r, i):
        return r is not None and r[0] - 1e-9 <= 0.5 * (xs[i] + xs[i + 1]) <= r[1] + 1e-9

    def floor(i):
        if inside(out, i):
            return "outlet"
        if split is None:
            return "bottom"
        return "bottomLeft" if 0.5 * (xs[i] + xs[i + 1]) < split else "bottomRight"
    faces = {p: [] for p in names}
    faces["left"] = [f"({v(0, 0, 0)} {v(0, 0, 1)} {v(0, 1, 1)} {v(0, 1, 0)})"]
    faces["right"] = [f"({v(last, 0, 0)} {v(last, 1, 0)} {v(last, 1, 1)} {v(last, 0, 1)})"]
    for i in range(len(ncols)):
        faces["inlet" if inside(inl, i) else "top"].append(
            f"({v(i, 1, 0)} {v(i, 1, 1)} {v(i + 1, 1, 1)} {v(i + 1, 1, 0)})")
        faces[floor(i)].append(f"({v(i, 0, 0)} {v(i + 1, 0, 0)} {v(i + 1, 0, 1)} {v(i, 0, 1)})")
    empty = [p for p in names if not faces[p]]
    if empty:
        raise ValueError(f"geometry: no face left for {', '.join(empty)}")
    faces["frontAndBack"] = (
        [f"({v(i, 0, 0)} {v(i, 1, 0)} {v(i + 1, 1, 0)} {v(i + 1, 0, 0)})" for i in range(len(ncols))]
        + [f"({v(i, 0, 1)} {v(i + 1, 0, 1)} {v(i + 1, 1, 1)} {v(i, 1, 1)})" for i in range(len(ncols))])
    ptype = dict(types, frontAndBack="empty")
    pt = [f"    {k}\n    {{\n        type {ptype.get(k, 'patch')};\n        faces ({' '.join(f)});\n    }}"
          for k, f in faces.items()]
    vs = "\n".join(f"    ({x!r} {y!r} {z!r})" for x, y, z in pts)
    bmd = (foam.header("dictionary", "blockMeshDict", src)
           + f"// box: {W:g} m x {H:g} m, {sum(ncols)} x {ny} cells\n"
           + f"scale 1;\nvertices\n(\n{vs}\n);\nblocks\n(\n{blocks});\nedges\n(\n);\n"
           "boundary\n(\n" + "\n".join(pt) + "\n);\n")

    def lim(k, d):
        return d if g.get(k) is None else float(g[k])
    x0, x1 = lim("fillXMin", 0.0), lim("fillXMax", W)
    y0, y1 = lim("fillYMin", 0.0), lim("fillYMax", H)
    if x1 <= x0 or y1 <= y0:
        raise ValueError("geometry: the fill box is empty")
    x0, x1, y0, y1 = max(x0, 0.0), min(x1, W), max(y0, 0.0), min(y1, H)
    files = {"system/blockMeshDict": bmd}
    bodies, solids = {}, []
    if g.get("footingWidth") is not None:
        B = float(g["footingWidth"])
        fx = (W - B) / 2 if g["footingX"] in ("centre", None) else float(g["footingX"])
        fh = 0.5 * B if g["footingHeight"] == AUTO else float(g["footingHeight"])
        if fx < 0 or fx + B > W:
            raise ValueError("geometry: the footing must fit inside the box width")
        rect = [[fx, y1], [fx + B, y1], [fx + B, y1 + fh], [fx, y1 + fh]]
        files["constant/triSurface/footing.stl"] = extruded_stl("footing", rect, None,
                                                               wedge=False, depth=depth)
        v = float(g["footingSpeed"])
        bodies["footing"] = dict(surface="footing.stl", friction=float(g["footingFriction"]),
                                 velocity=f"constant (0 {-v!r} 0)")
        solids.append(rect)
    free = usermesh.open_sides(bnd)
    ncell = sum(ncols) * ny
    return dict(
        openPatches=free,
        files=files,
        wedge=False, theta=None,
        plane=dict(depth=depth, mirror=1.0),
        massUnit="kg/m",
        mesher="blockMesh",
        patchTypes=ptype,
        bodies=bodies, walls=walls, outlets=outlets, inlets=inlets, loads=loads,
        wallsNote="walls: the box sides with their friction (deg), from celSetup boundaries",
        fill=[[x0, y0], [x1, y0], [x1, y1], [x0, y1]],
        solids=solids, volume=(x1 - x0) * (y1 - y0),
        decompose="({n} 1 1)" if W >= H else "(1 {n} 1)",
        notes=dict(template="box", fillTop=y1, mesh=dict(nCells=ncell),
                   wall=[[0.0, H], [0.0, 0.0], [W, 0.0], [W, H]]),
        summary=(f"box {W:g} m x {H:g} m (plane, per metre), {sum(ncols)} x {ny} = {ncell} cells "
                 f"of {W / sum(ncols) * 1e3:.3g} x {H / ny * 1e3:.3g} mm; fill "
                 f"x {x0:g}-{x1:g} m, y {y0:g}-{y1:g} m; "
                 + ", ".join(f"{p} {d['type'] if isinstance(d, dict) else d}" for p, d in bnd.items())
                 + (f"; footing {float(g['footingWidth']):g} m at {float(g['footingSpeed']):g} m/s"
                    if bodies else "")),
    )
BTYPES = usermesh.BTYPES

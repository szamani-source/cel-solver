# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""Shared parts of the lab-test templates shearBox and wallShear (WP CAL.5a,
decision 0220): a plane-strain sample pushed sideways by a frame of two
rigid plates under a loading platen (three STL bodies).

The platen is a free body (mass, decision 0058) with the normal force as an
external force (a dead load, as the hanger of a shear box) and guided
along x: it moves with the frame and rides up and down on the sample. A
load patch on the mesh top would not do: on a fixed mesh the sample's
surface moves away from it, and material crossed it.

Both tests read the force that shears the sample from the force of the
material on the frame and the platen (postProcessing/bodyForces.dat) and
the normal force from the load: tools/virtual_shear.py turns them into the
ratio tau/sigma and compares it with the closed form.

Mesh: blockMesh, cells of about cellSize. The sample fills x 0 to width,
y 0 to height; its top lies 52 % up a row, and the rows above hold the
platen. Beside it the
mesh runs on by the frame thickness and one cell on the left and by the
thickness, the travel and one cell on the right, so the plates stay inside
the mesh while they move.
"""

import math

from . import foam
from .conical import extruded_stl
from .schema import AUTO, E

LOAD = [
    E("normalStress", None, "Pa", "normal stress on the top of the sample (the load of the "
      "test), from t = 0"),
    E("shearSpeed", 0.02, "m/s", "speed of the frame once shearing starts; keep it well "
      "below the wave speed (quasi-static)"),
    E("shearStart", 0.02, "s", "the frame starts to move at this time; before it the sample "
      "settles under its load with the run damping, which stops here (dampingEnd)"),
    E("shearRamp", 0.002, "s", "the frame speed grows from zero to shearSpeed over this time",
      level="advanced"),
    E("shearTravel", AUTO, "m", "room in the mesh for the frame to travel; the run endTime "
      "must keep the frame inside it; auto: a tenth of the width"),
    E("frameThickness", AUTO, "m", "thickness of the frame plates; auto: two cells",
      level="advanced"),
    E("frameFriction", 0.0, "deg", "friction between the frame plates and the material "
      "(0: lubricated, all of the load reaches the shear plane)", level="advanced"),
    E("platenFriction", AUTO, "deg", "friction between the loading platen and the "
      "material; auto: rough, the material's friction angle (a porous stone with teeth)",
      level="advanced"),
    E("platenMass", AUTO, "kg", "mass of the platen (for the mesh depth); it only sets how "
      "fast the platen follows the sample; auto: the mass of the sample", level="advanced"),
    E("loadRamp", AUTO, "s", "the normal force grows from zero over this time; auto: half "
      "of shearStart", level="advanced"),
    E("depth", AUTO, "m", "thickness of the plane mesh (one cell); auto: cellSize; forces "
      "are for this depth", level="advanced"),
]
MESH = [
    E("preset", "standard", "", "standard: ten cells up the height of the sample; fine: "
      "twenty", ["standard", "fine"]),
    E("cellSize", "preset", "m", "cell size (square cells); preset: height / 10 (standard) "
      "or / 20 (fine)"),
]
PRESETS = {"standard": {}, "fine": {}}
OPEN = 0.52     # share of the top row the sample fills (the platen's cut cells)
BOUNDARIES = False


def sizes(cfg):
    """Cell size, sample, frame and mesh extents from the configuration."""
    g, m, run = cfg["geometry"], cfg["mesh"], cfg["run"]
    W, H = float(g["width"]), float(g["height"])
    if W <= 0 or H <= 0:
        raise ValueError("geometry: width and height must be positive")
    if g.get("normalStress") in (None, ""):
        raise ValueError("geometry: normalStress is required (Pa, the load on the top)")
    sn = float(g["normalStress"])
    if sn <= 0:
        raise ValueError("geometry: normalStress must be positive (compression, Pa)")
    across = 20 if m.get("preset") == "fine" else 10
    h = H / across if m["cellSize"] in ("preset", None) else float(m["cellSize"])
    if h <= 0 or h > 0.5 * H:
        raise ValueError("geometry: cellSize must be positive and at most half the height")
    tf = 2 * h if g["frameThickness"] in (AUTO, None) else float(g["frameThickness"])
    D = 0.1 * W if g["shearTravel"] in (AUTO, None) else float(g["shearTravel"])
    v, t0, tr = float(g["shearSpeed"]), float(g["shearStart"]), float(g["shearRamp"])
    if v <= 0 or t0 < 0 or tr < 0 or tf <= 0 or D <= 0:
        raise ValueError("geometry: shearSpeed, frameThickness and shearTravel must be "
                         "positive, shearStart and shearRamp not negative")
    tEnd = float(run["endTime"])
    travel = v * max(0.0, tEnd - t0 - 0.5 * tr)
    if travel > D * (1 + 1e-9):
        raise ValueError(f"run: endTime {tEnd:g} s moves the frame {travel * 1e3:.3g} mm, more "
                         f"than shearTravel {D * 1e3:.3g} mm: shorten endTime or give a larger "
                         f"shearTravel")
    nx = max(1, round(W / h))
    nl = max(1, math.ceil((tf + h) / h - 1e-9))
    nr = max(1, math.ceil((tf + D + h) / h - 1e-9))
    xa, xb = -nl * h, W + nr * h
    depth = h if g["depth"] in (AUTO, None) else float(g["depth"])
    return dict(W=W, H=H, h=h, tf=tf, D=D, v=v, t0=t0, tr=tr, sn=sn, nx=nx, nl=nl, nr=nr,
                xa=xa, xb=xb, depth=depth, travel=travel)


def frame(s, cfg, y0, files, bodies, solids):
    """Two frame plates from y0 to above the platen and the platen on the
    sample, all moving along +x from shearStart; the platen carries the
    normal force."""
    g, mat = cfg["geometry"], cfg["material"]
    W, H, h, tf = s["W"], s["H"], s["h"], s["tf"]
    t0, tr, v = s["t0"], s["tr"], s["v"]
    vel = (f"table ( (0 (0 0 0)) ({t0!r} (0 0 0)) ({t0 + tr!r} ({v!r} 0 0)) "
           f"({t0 + tr + 1e6!r} ({v!r} 0 0)) )")
    top = H + 6 * h                         # above the mesh (H + 2 h) and the platen
    for name, x0 in (("frameLeft", -tf), ("frameRight", W)):
        rect = [[x0, y0], [x0 + tf, y0], [x0 + tf, top], [x0, top]]
        files[f"constant/triSurface/{name}.stl"] = extruded_stl(name, rect, None, wedge=False,
                                                               depth=s["depth"])
        bodies[name] = dict(surface=f"{name}.stl", friction=s["frameFriction"], velocity=vel)
        solids.append(rect)
    rect = [[0.0, H], [W, H], [W, H + 4 * h], [0.0, H + 4 * h]]
    files["constant/triSurface/platen.stl"] = extruded_stl("platen", rect, None, wedge=False,
                                                          depth=s["depth"])
    F = s["sn"] * W * s["depth"]
    ramp = 0.5 * t0 if g["loadRamp"] in (AUTO, None) else float(g["loadRamp"])
    if ramp < 0 or (ramp > t0 and t0 > 0):
        raise ValueError("geometry: loadRamp must lie between 0 and shearStart")
    force = (f"table ( (0 (0 0 0)) ({max(ramp, 1e-12)!r} (0 {-F!r} 0)) "
             f"({max(ramp, 1e-12) + 1e6!r} (0 {-F!r} 0)) )")
    mass = (float(mat["rho"]) * W * H * s["depth"] if g["platenMass"] in (AUTO, None)
            else float(g["platenMass"]))
    if mass <= 0:
        raise ValueError("geometry: platenMass must be positive")
    pf = g["platenFriction"]
    pf = (float(mat.get("phi") or 0.0) if pf in (AUTO, None) else float(pf))
    if not 0 <= pf < 90:
        raise ValueError("geometry: platenFriction must lie in [0, 90) degrees")
    bodies["platen"] = dict(surface="platen.stl", friction=pf, mass=repr(mass),
                            guide="(1 0 1)", velocity=vel, force=force)
    solids.append(rect)
    s.update(platenMass=mass, platenFriction=pf, normalForce=F, loadRamp=ramp)


def block_mesh(s, rows, src, patches, summary):
    """blockMesh of rows of blocks. rows: list of (y0, y1, ny, columns) with
    columns a list of (x0, x1, nx). patches: name -> (type, [faces]) where a
    face is (row, column, side) with side in left, right, bottom, top."""
    pts, idx, blocks = [], {}, []
    z0, z1 = -0.5 * s["depth"], 0.5 * s["depth"]

    def P(x, y, z):
        k = (round(x, 12), round(y, 12), z)
        if k not in idx:
            idx[k] = len(pts)
            pts.append((x, y, z))
        return idx[k]
    hexes = []
    for (y0, y1, ny, cols) in rows:
        hr = []
        for (x0, x1, n) in cols:
            v = [P(x0, y0, z0), P(x1, y0, z0), P(x1, y1, z0), P(x0, y1, z0),
                 P(x0, y0, z1), P(x1, y0, z1), P(x1, y1, z1), P(x0, y1, z1)]
            blocks.append(f"    hex ({' '.join(map(str, v))}) ({n} {ny} 1) simpleGrading (1 1 1)\n")
            hr.append(v)
        hexes.append(hr)
    side = {"left": (0, 4, 7, 3), "right": (1, 2, 6, 5), "bottom": (0, 1, 5, 4),
            "top": (3, 7, 6, 2)}
    out = []
    for name, (ptype, faces) in patches.items():
        fs = " ".join("(" + " ".join(str(hexes[r][c][i]) for i in side[sd]) + ")"
                      for r, c, sd in faces)
        out.append(f"    {name}\n    {{\n        type {ptype};\n        faces ({fs});\n    }}")
    fb = []
    for hr in hexes:
        for v in hr:
            fb.append(f"({v[0]} {v[3]} {v[2]} {v[1]})")
            fb.append(f"({v[4]} {v[5]} {v[6]} {v[7]})")
    out.append(f"    frontAndBack\n    {{\n        type empty;\n        faces ({' '.join(fb)});\n    }}")
    vs = "\n".join(f"    ({x!r} {y!r} {z!r})" for x, y, z in pts)
    return (foam.header("dictionary", "blockMeshDict", src) + f"// {summary}\n"
            + f"scale 1;\nvertices\n(\n{vs}\n);\nblocks\n(\n{''.join(blocks)});\nedges\n(\n);\n"
            "boundary\n(\n" + "\n".join(out) + "\n);\n")


def notes(test, s, cfg, extra):
    """What tools/virtual_shear.py needs (system/celSetup.json)."""
    mat = cfg["material"]

    def num(k, d=0.0):
        v = mat.get(k)
        return d if v in (None, "", AUTO) else float(v)
    return dict(template=test, labTest=dict(
        test=test, width=s["W"], height=s["H"], depth=s["depth"], cellSize=s["h"],
        normalStress=s["sn"], shearStart=s["t0"], shearRamp=s["tr"], shearSpeed=s["v"],
        frameFriction=s["frameFriction"], gravity=float(cfg["run"]["gravity"]),
        platenFriction=s["platenFriction"], platenMass=s["platenMass"],
        normalForce=s["normalForce"], loadRamp=s["loadRamp"],
        rho=float(mat["rho"]), model=mat["model"], phi=num("phi"), c=num("c"),
        psi=num("psi"), fit=mat.get("fit"), E=float(mat["E"]), nu=float(mat["nu"]),
        bodies=["frameLeft", "frameRight", "platen"], **extra))

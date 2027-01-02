# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""Template wallShear (WP CAL.5a, decision 0220): a wall friction test in
plane strain, the virtual twin of the Jenike wall-friction tester (ASTM
D6128) and of a direct shear box on a wall coupon.

A block of material (width x height) on the floor (the mesh wall floor, with
the wall friction to measure) is pushed along +x by a frame of two rigid
plates (STL bodies) from shearStart, under a normal stress on its top (a
load patch). Once the block slides, the force on the frame over the normal
force is the wall friction coefficient; tools/virtual_shear.py compares it
with tan(wall friction), or with the material's own strength if that is
lower (the block then shears just above the wall).
"""

from . import labshear
from .labshear import OPEN
from .schema import E

SCHEMA = {
    "geometry": [
        E("width", 0.06, "m", "width of the block (along the sliding)"),
        E("height", 0.02, "m", "height of the block"),
        *labshear.LOAD,
    ],
    "walls": [
        E("friction", None, "deg", "wall friction angle of the floor, the wall under test "
          "(or give frictionCoefficient)"),
        E("frictionCoefficient", None, "", "wall friction coefficient mu_w of the floor "
          "(instead of friction)"),
    ],
    "mesh": labshear.MESH,
}
PRESETS = labshear.PRESETS
BOUNDARIES = labshear.BOUNDARIES
FOAM_PLACE = {("geometry", "frameFriction"): ("rigidBodies", ["friction"]),
              ("geometry", "normalStress"): ("rigidBodies", ["force", "mass", "guide"])}


def build(cfg, src):
    g, w = cfg["geometry"], cfg["walls"]
    if w.get("friction") is None:
        raise ValueError("walls: give the floor's friction (deg) or frictionCoefficient")
    s = labshear.sizes(cfg)
    s["frameFriction"] = float(g["frameFriction"])
    W, H, h = s["W"], s["H"], s["h"]
    # the block's top 52 % up a row: the platen's cut cells a little more
    # than half open (tutorials/LESSONS.md, Mesh)
    ny = max(1, round(H / h - OPEN))
    hy = H / (ny + OPEN)
    rows = [(0.0, (ny + 2) * hy, ny + 2,      # the platen lies in the top rows
             [(s["xa"], 0.0, s["nl"]), (0.0, W, s["nx"]), (W, s["xb"], s["nr"])])]
    fw = float(w["friction"])
    patches = {
        "floor": ("wall", [(0, 0, "bottom"), (0, 1, "bottom"), (0, 2, "bottom")]),
        "outerSides": ("wall", [(0, 0, "left"), (0, 2, "right")]),
        "top": ("patch", [(0, 0, "top"), (0, 1, "top"), (0, 2, "top")]),
    }
    ncell = (s["nl"] + s["nx"] + s["nr"]) * (ny + 2)
    summary = (f"wall shear block {W * 1e3:g} x {H * 1e3:g} mm on a floor of {fw:g} deg, "
               f"{ncell} cells of {h * 1e3:.3g} mm")
    files = {"system/blockMeshDict": labshear.block_mesh(s, rows, src, patches, summary)}
    bodies, solids = {}, []
    labshear.frame(s, cfg, 0.0, files, bodies, solids)
    return dict(
        openPatches=["top"], files=files, wedge=False, theta=None,
        plane=dict(depth=s["depth"], mirror=1.0), massUnit="kg (for the mesh depth)",
        mesher="blockMesh", patchTypes={p: t for p, (t, _) in patches.items()},
        bodies=bodies, walls={"floor": fw, "outerSides": 0.0}, outlets={}, inlets={},
        loads={},
        wallsNote="walls: the floor (the wall under test) and the outer sides, friction (deg)",
        fill=[[0.0, 0.0], [W, 0.0], [W, H], [0.0, H]], solids=solids, volume=W * H,
        decompose="({n} 1 1)", dampingEnd=s["t0"],
        notes=dict(labshear.notes("wallShear", s, cfg, dict(wallFriction=fw)),
                   fillTop=H, mesh=dict(nCells=ncell),
                   wall=[[0.0, H], [0.0, 0.0], [W, 0.0], [W, H]]),
        summary=(f"{summary}; normal stress {s['sn'] / 1e3:g} kPa, frame at "
                 f"{s['v'] * 1e3:g} mm/s from {s['t0']:g} s, travel {s['travel'] * 1e3:.3g} mm"),
    )

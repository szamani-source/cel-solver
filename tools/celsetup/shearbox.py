# Author: Sia Zamani, first version 2027-01-01, celFoam 2.4.0 of 2026-12-31
"""Template shearBox (WP CAL.5a, decision 0220): a direct shear box in plane
strain, the virtual twin of the lab test (ASTM D3080, EN ISO 17892-10).

The sample (width x height) sits in a lower box, the mesh walls bottom,
boxLeft and boxRight. Its upper part, above splitHeight, is held between two
rigid plates (the frame, STL bodies), which move along +x from shearStart
and shear the sample on the plane y = splitHeight. The top carries the
normal stress (a load patch); beside the sample the rim of the lower box
(patch rim) is a wall at y = splitHeight. Gravity is up to the run (0 in the
tutorial: the load alone presses the sample).

What the test returns: tau/sigma on the shear plane against the frame's
travel, from the force of the material on the frame and the load
(tools/virtual_shear.py), and the closed form of the material law for a
horizontal shear band in plane strain (Davis 1968):
tau/sigma = sin(phi) cos(psi) / (1 - sin(phi) sin(psi)) + c ... / sigma.
"""

from . import labshear
from .labshear import OPEN
from .schema import AUTO, E

R_ = "required"
SCHEMA = {
    "geometry": [
        E("width", 0.06, "m", "width of the sample (the box, along the shear)"),
        E("height", 0.02, "m", "height of the sample"),
        E("splitHeight", AUTO, "m", "height of the shear plane, where the frame meets the "
          "lower box; auto: half the height (moved to the nearest mesh line)"),
        *labshear.LOAD,
    ],
    "walls": [
        E("friction", 0.0, "deg", "friction of the lower box walls and its rim (0: smooth "
          "walls, as a lubricated box)"),
    ],
    "mesh": labshear.MESH,
}
PRESETS = labshear.PRESETS
BOUNDARIES = labshear.BOUNDARIES
FOAM_PLACE = {("geometry", "frameFriction"): ("rigidBodies", ["friction"]),
              ("geometry", "normalStress"): ("rigidBodies", ["force", "mass", "guide"])}


def build(cfg, src):
    g, w = cfg["geometry"], cfg["walls"]
    s = labshear.sizes(cfg)
    s["frameFriction"] = float(g["frameFriction"])
    W, H, h = s["W"], s["H"], s["h"]
    # Rows of one height hy; the sample's top lies 52 % up a row, so the
    # platen's cut cells are a little more than half open (tutorials/LESSONS.md,
    # Mesh: a flat STL face on a mesh line pumps stress), the shear plane on a
    # mesh line (the rim and the lower box walls are mesh sides)
    n = max(2, round(H / h - OPEN))
    hy = H / (n + OPEN)
    Hs = 0.5 * H if g["splitHeight"] in (AUTO, None) else float(g["splitHeight"])
    nlo = min(max(1, round(Hs / hy)), n - 1)
    nup = n - nlo
    Hs = nlo * hy
    rows = [(0.0, Hs, nlo, [(0.0, W, s["nx"])]),
            (Hs, Hs + (nup + 2) * hy, nup + 2,      # the platen lies in the top rows
             [(s["xa"], 0.0, s["nl"]), (0.0, W, s["nx"]), (W, s["xb"], s["nr"])])]
    fr = float(w["friction"])
    patches = {
        "bottom": ("wall", [(0, 0, "bottom")]),
        "boxLeft": ("wall", [(0, 0, "left")]),
        "boxRight": ("wall", [(0, 0, "right")]),
        "rim": ("wall", [(1, 0, "bottom"), (1, 2, "bottom")]),
        "outerSides": ("wall", [(1, 0, "left"), (1, 2, "right")]),
        "top": ("patch", [(1, 0, "top"), (1, 1, "top"), (1, 2, "top")]),
    }
    ncell = s["nx"] * nlo + (s["nl"] + s["nx"] + s["nr"]) * (nup + 2)
    summary = (f"shear box {W * 1e3:g} x {H * 1e3:g} mm, shear plane at {Hs * 1e3:.4g} mm, "
               f"{ncell} cells of {h * 1e3:.3g} mm")
    files = {"system/blockMeshDict": labshear.block_mesh(s, rows, src, patches, summary)}
    bodies, solids = {}, []
    labshear.frame(s, cfg, Hs, files, bodies, solids)
    walls = {p: fr for p in ("bottom", "boxLeft", "boxRight", "rim", "outerSides")}
    return dict(
        openPatches=["top"], files=files, wedge=False, theta=None,
        plane=dict(depth=s["depth"], mirror=1.0), massUnit="kg (for the mesh depth)",
        mesher="blockMesh", patchTypes={p: t for p, (t, _) in patches.items()},
        bodies=bodies, walls=walls, outlets={}, inlets={},
        loads={},
        wallsNote="walls: lower box and its rim, with their friction (deg)",
        fill=[[0.0, 0.0], [W, 0.0], [W, H], [0.0, H]], solids=solids, volume=W * H,
        decompose="({n} 1 1)", dampingEnd=s["t0"],
        notes=dict(labshear.notes("shearBox", s, cfg, dict(splitHeight=Hs, boxFriction=fr)),
                   fillTop=H, mesh=dict(nCells=ncell),
                   wall=[[0.0, H], [0.0, 0.0], [W, 0.0], [W, H]]),
        summary=(f"{summary}; normal stress {s['sn'] / 1e3:g} kPa, frame at "
                 f"{s['v'] * 1e3:g} mm/s from {s['t0']:g} s, travel {s['travel'] * 1e3:.3g} mm"),
    )

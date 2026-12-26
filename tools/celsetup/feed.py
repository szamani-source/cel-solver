# Author: Sia Zamani, first version 2026-12-25, celFoam 2.3.0 of 2026-12-26
"""An inlet in the lid of a silo for the templates conicalHopper and flatBottom
(WP UI.12, decision 0172).

The inlet is a disc (plane: a strip) round the axis. It becomes its own mesh
patch, cut out of `top` with topoSet and createPatch after the mesh is made,
so the mesh keeps the columns it has without an inlet and the edge of the
inlet lies on a mesh line. An inlet must end inside the silo wall: material
fed through the whole top of a mesh with an STL wall also fills the buffer
cells behind the wall.
"""

import math

from . import foam
from .schema import E

ENTRIES = [
    E("inletDiameter", None, "m", "a solid inlet of this diameter (plane: width) in the middle of "
      "the top; its edge moves to the nearest mesh line. Empty: no inlet"),
    E("inletRate", None, "kg/s", "mass fed through it (plane: kg/s per metre), the whole silo; "
      "or give inletSpeed"),
    E("inletSpeed", None, "m/s", "speed at which material enters, instead of inletRate"),
    E("inletStart", 0.0, "s", "the feed starts"),
    E("inletEnd", None, "s", "the feed stops; empty: never"),
    E("inletMaxPressure", None, "Pa", "choke feed: once the heap reaches the inlet and pushes "
      "back with more than this, only as much enters as leaves below; without it a full silo is "
      "pressed on without limit"),
]


def column_edges(segments):
    """Mesh lines [m] of columns given as [(length, n, ratio last/first)]."""
    x = [0.0]
    for length, n, ratio in segments:
        q = 1.0 if n == 1 else ratio ** (1.0 / (n - 1))
        w = length / n if abs(q - 1) < 1e-12 else length * (1 - q) / (1 - q ** n)
        x0 = x[-1]
        x += [x0 + (w * k if abs(q - 1) < 1e-12 else w * (1 - q ** k) / (1 - q))
              for k in range(1, n + 1)]
    return x


def build(g, mat, edges, wall, cos_theta=1.0, plane=False):
    """(inlets, files, notes) for the case, or empty ones without an inlet.
    edges: the mesh lines of the top row; wall: inner radius of the silo."""
    if g.get("inletDiameter") in (None, ""):
        given = [e.key for e in ENTRIES[1:] if g.get(e.key) not in (None, "", e.default)]
        if given:
            raise ValueError(f"geometry: {given[0]} needs inletDiameter")
        return {}, {}, None
    want = 0.5 * float(g["inletDiameter"])
    if not 0 < want <= wall + 1e-9:
        raise ValueError(f"geometry: inletDiameter must be above 0 and at most the silo's "
                         f"{2 * wall:g} m")
    inside = [x for x in edges[1:] if x <= wall + 1e-9]
    r = min(inside, key=lambda x: abs(x - want))
    area = 2 * r if plane else math.pi * r * r
    rate, speed = g.get("inletRate"), g.get("inletSpeed")
    if (rate in (None, "")) == (speed in (None, "")):
        raise ValueError("geometry: give the inlet either inletRate or inletSpeed")
    rho = float(mat["rho"])
    speed = float(speed) if speed not in (None, "") else float(rate) / (rho * area)
    if speed <= 0:
        raise ValueError("geometry: the inlet's rate or speed must be positive")
    inlet = dict(speed=speed, startTime=float(g["inletStart"] or 0), density=rho,
                 pressure=0.0, friction=0.0)
    if g.get("inletEnd") not in (None, ""):
        inlet["endTime"] = float(g["inletEnd"])
    if g.get("inletMaxPressure") not in (None, ""):
        inlet["maxPressure"] = float(g["inletMaxPressure"])
    files = {
        "system/topoSetDict": foam.header("dictionary", "topoSetDict")
        + "// The inlet: the faces of the top inside its radius\n"
          "actions\n(\n    { name inletFaces; type faceSet; action new; source patchToFace; patch top; }\n"
          "    { name inletFaces; type faceSet; action subset; source boxToFace;\n"
          f"      box (-1 -1e6 -1e6) ({r * cos_theta!r} 1e6 1e6); }}\n);\n",
        "system/createPatchDict": foam.header("dictionary", "createPatchDict")
        + "// makes those faces the patch inlet\n"
          "pointSync false;\npatches\n(\n    {\n        name inlet;\n        patchInfo { type patch; }\n"
          "        constructFrom set;\n        set inletFaces;\n    }\n);\n"}
    unit = "kg/s per metre" if plane else "kg/s"
    note = (f"inlet {'width' if plane else 'diameter'} {2 * r:.4g} m (asked {2 * want:.4g}), "
            f"{speed:.4g} m/s = {speed * rho * area:.4g} {unit}")
    return {"inlet": inlet}, files, note

# Author: Sia Zamani, first version 2026-12-28, celFoam 2.4.0 of 2026-12-31
"""STL body of revolution round a silo (the solid outside its inner wall,
reaching past the mesh, so no buffer cells and no surface on a mesh face),
and two meshes of the same cubic cells: an axisymmetric wedge in (r, y) and a
3D quarter in (x, y, z) with symmetry planes (first used 2026-12-02 to compare
the two at rest; plane_3d_checks.py, decision 0203).

setup(C, h, y0) sets the silo and the cell size before the meshes are made.
"""
import math

import numpy as np

import buffered_case as bc

hc, cs = bc.hc, bc.cs
C = H_CELL = B = HT = HTOP = Y0 = NY = HM = NL = L = None
RBIG = YB = YTOPB = None


def setup(c, h, y0):
    """Silo c, cubic cells of size h, mesh floor y0: the mesh reaches three
    cells above the fill and one cell beyond the wall."""
    global C, H_CELL, B, HT, HTOP, Y0, NY, HM, NL, L, RBIG, YB, YTOPB
    C, H_CELL, Y0 = dict(c), h, y0
    B, HT = hc.hopper_geometry(C)
    HTOP = HT + C["Hc"]
    NY = int(math.ceil((HTOP + 3 * h - Y0) / h))
    HM = Y0 + NY * h
    NL = int(round(C["R"] / h + 0.51)) + 1
    L = NL * h
    RBIG, YB, YTOPB = 1.8 * C["R"], -0.06, HM + 0.05


def body_polygon(seg=0.02):
    inner = bc.inner_profile(C)
    poly = [(C["Rout"], YB)] + [tuple(p) for p in inner] + \
        [(C["R"], YTOPB), (RBIG, YTOPB), (RBIG, YB)]
    dense = []
    n = len(poly)
    for i in range(n):
        a, b = np.array(poly[i]), np.array(poly[(i + 1) % n])
        k = max(1, int(math.ceil(np.linalg.norm(b - a) / seg)))
        dense += [tuple(a + (b - a) * j / k) for j in range(k)]
    area = sum(dense[i][0] * dense[(i + 1) % len(dense)][1]
               - dense[(i + 1) % len(dense)][0] * dense[i][1] for i in range(len(dense)))
    return dense if area > 0 else dense[::-1]


def ear_clip(poly):
    idx, tris = list(range(len(poly))), []
    while len(idx) > 3:
        for k in range(len(idx)):
            i0, i1, i2 = idx[k - 1], idx[k], idx[(k + 1) % len(idx)]
            p0, p1, p2 = (np.array(poly[i]) for i in (i0, i1, i2))
            cr = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])
            if cr <= 1e-14:
                continue
            ok = True
            for j in idx:
                if j in (i0, i1, i2):
                    continue
                q = poly[j]
                d = [((b2[0] - a2[0]) * (q[1] - a2[1]) - (b2[1] - a2[1]) * (q[0] - a2[0]))
                     for a2, b2 in ((p0, p1), (p1, p2), (p2, p0))]
                if min(d) >= -1e-14:
                    ok = False
                    break
            if ok:
                tris.append((i0, i1, i2))
                idx.pop(k)
                break
        else:
            raise RuntimeError("ear clipping stuck")
    tris.append(tuple(idx))
    return tris


def revolved_stl(angles, place):
    """Polygon swept through the given angles; place(r, y, a) -> xyz.
    Side quads between consecutive angles, planar caps at both ends."""
    poly = body_polygon()
    n = len(poly)
    out = []
    V = 0.0

    def tri(p, q, w):
        nonlocal V
        p, q, w = map(np.asarray, (p, q, w))
        out.append((p, q, w))
        V += np.dot(p, np.cross(q, w)) / 6
    for a0, a1 in zip(angles[:-1], angles[1:]):
        for i in range(n):
            r0, y0 = poly[i]
            r1, y1 = poly[(i + 1) % n]
            tri(place(r0, y0, a0), place(r1, y1, a0), place(r1, y1, a1))
            tri(place(r0, y0, a0), place(r1, y1, a1), place(r0, y0, a1))
    for i0, i1, i2 in ear_clip(poly):
        P = [poly[i] for i in (i0, i1, i2)]
        tri(*(place(r, y, angles[-1]) for r, y in P))
        tri(*(place(r, y, angles[0]) for r, y in P[::-1]))
    flip = V < 0
    lines = ["solid wall"]
    for p, q, w in out:
        if flip:
            q, w = w, q
        nn = np.cross(q - p, w - p)
        nn /= np.linalg.norm(nn)
        lines.append(f"facet normal {nn[0]:.9e} {nn[1]:.9e} {nn[2]:.9e}\nouter loop")
        for x in (p, q, w):
            lines.append(f"vertex {x[0]:.12e} {x[1]:.12e} {x[2]:.12e}")
        lines.append("endloop\nendfacet")
    lines.append("endsolid wall")
    return "\n".join(lines) + "\n", len(out), abs(V)


def wedge_mesh(p):
    t = math.radians(hc.THETA)
    co, si = math.cos(t), math.sin(t)
    P = lambda r, y, s: (r * co, y, s * r * si)
    v = [P(0, Y0, 0), P(L, Y0, -1), P(L, HM, -1), P(0, HM, 0), P(L, Y0, 1), P(L, HM, 1)]
    vs = "\n".join(f"    ({x!r} {y!r} {z!r})" for x, y, z in v)
    pat = {"bottom": ("patch", "(0 1 4 0)"), "right": ("patch", "(1 2 5 4)"),
           "top": ("patch", "(3 5 2 3)"), "front": ("wedge", "(0 3 2 1)"),
           "back": ("wedge", "(0 4 5 3)")}
    pt = [f"    {n}\n    {{\n        type {ty};\n        faces ({f});\n    }}"
          for n, (ty, f) in pat.items()]
    pt.append("    axis\n    {\n        type empty;\n        faces ((0 3 3 0));\n    }")
    cs.write(f"{p}/system/blockMeshDict", cs.HEADER.format(cls="dictionary", obj="blockMeshDict")
             + f"scale 1;\nvertices\n(\n{vs}\n);\nblocks\n(\n"
             f"    hex (0 1 2 3 0 4 5 3) ({NL} {NY} 1) simpleGrading (1 1 1)\n);\n"
             "boundary\n(\n" + "\n".join(pt) + "\n);\n")
    ext = 6.0
    stl, nt, _ = revolved_stl([-1.0, 1.0], lambda r, y, s: (r * co, y, s * ext * r * si))
    return stl, nt, {"right": 0.0}


def quarter_mesh(p):
    v = [(0, Y0, 0), (L, Y0, 0), (L, HM, 0), (0, HM, 0),
         (0, Y0, L), (L, Y0, L), (L, HM, L), (0, HM, L)]
    vs = "\n".join(f"    ({x!r} {y!r} {z!r})" for x, y, z in v)
    pat = {"bottom": ("patch", "(0 4 5 1)"), "top": ("patch", "(3 2 6 7)"),
           "symX": ("symmetryPlane", "(0 3 7 4)"), "symZ": ("symmetryPlane", "(0 1 2 3)"),
           "outer": ("patch", "(1 5 6 2) (4 7 6 5)")}
    pt = [f"    {n}\n    {{\n        type {ty};\n        faces ({f});\n    }}"
          for n, (ty, f) in pat.items()]
    cs.write(f"{p}/system/blockMeshDict", cs.HEADER.format(cls="dictionary", obj="blockMeshDict")
             + f"scale 1;\nvertices\n(\n{vs}\n);\nblocks\n(\n"
             f"    hex (0 1 2 3 4 5 6 7) ({NL} {NY} {NL}) simpleGrading (1 1 1)\n);\n"
             "boundary\n(\n" + "\n".join(pt) + "\n);\n")
    angles = np.radians(np.linspace(-4.0, 94.0, 79))      # 1.24 deg steps
    stl, nt, _ = revolved_stl(list(angles),
                              lambda r, y, a: (r * math.cos(a), y, r * math.sin(a)))
    return stl, nt, {"outer": 0.0}

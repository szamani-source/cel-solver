# Author: Sia Zamani, first version 2026-11-18, celFoam 2.4.0 of 2026-12-31
"""WP 3.8c done-when: a cylindrical silo discharging through a central
circular outlet, run as an axisymmetric wedge (decision 0058), against the
3D Beverloo correlation and against the same tank as a coarse 3D quarter
model.

Tank R = 0.1 m (D_t = 0.2 m), filled to H = 0.2 m, central outlet D = 0.06
m, 10 mm cells. T0 Mohr-Coulomb with the T0 rule set (decision 0050) at
E = 0.1 MPa, wall and floor 20 deg. Stress-free fill, gravity ramp 0.1 s,
damping 250 1/s; the outlet opens at 0.3 s (damping off).

Checks:
1. Closed outlet: nothing leaves before 0.3 s (0 exactly); tank plus
   discharged mass constant to 1e-10 throughout.
2. Beverloo (3D): steady mass flow W (least squares, tank mass 90 to 70 %
   of the mass at opening), full circle (wedge mass times 2 pi / wedge
   angle), against W = C rho sqrt(g) (D - k d)^2.5 with k = 1.5, d = 1 mm:
   C within 0.45 to 0.75 (Beverloo et al. 1961, C 0.58 for bulk density;
   Nedderman 1992: 0.55 to 0.65; widened by the 20 % rate uncertainty
   accepted for the 2D silo, decision 0045).
3. Quarter model: the same tank as a 3D quarter (symmetry planes x = 0 and
   z = 0, STL cylinder wall, square quarter outlet 0.03 x 0.03 m), both with
   the recommended rules (decision 0185; until 2.3.0 with those of 0050, under
   which the flow pulses and C hangs on the window by 7 %, decision 0193) and
   on 5 mm cells, so 6 cells across the quarter outlet like the wedge's outlet
   radius: C of the wedge within 10 % of C of the quarter model, both from
   their own outlet area. On 10 mm cells (3 across) the square outlet runs 7 to
   9 % slower than on 5 mm, and the comparison measures the mesh (decision
   0186); those values are printed. Checks 1 and 2 are made on 10 mm.
4. Quarter model by the hydraulic diameter (decision 0090): Beverloo for a
   non-circular outlet is W = C rho (4/pi) A_k sqrt(g D_h,k), A and D_h = 4A/P
   taken after the empty annulus k d (Zhao et al., arXiv 2610.02543, eq. 15).
   For the square, side a: C = pi W / (4 rho sqrt(g)
   (a - k d)^2.5). The equal-area circle of check 3 reads the square 6 to 7 %
   low by construction; with D_h the wedge and the quarter agree within 3 %
   (5 mm cells). The wedge's C in checks 3 and 4 is the mean of six runs that
   differ in the time step (FINE_CO): the flow is chaotic and one run scatters
   (decision 0223). W on 5 mm cells is the sand that leaves between 98 and 64 %
   of the mass at opening over the time it takes (FINE_WINDOW): between 90 and
   70 % the rate dips while the flow channel narrows, in the wedge and in the
   quarter at a slightly different level, and a rate taken there measures the
   moment and not the silo (decision 0235; that value is printed).
5. Sector of the wedge's own cells: a 90 degree sector of the tank in 3D,
   round outlet and wall, six wedges of 15 degrees side by side between two
   symmetry planes, against one such wedge, both with the recommended rules
   (decision 0185) on 10 mm cells, with the same cells and the same time step
   (the sector's: its cells at the axis are thin, so its steps are 3.4 times
   smaller). Only the wedge treatment (hoop stress, front and back planes) can
   then differ: C within 1 % (decisions 0193 and 0214). The sector, run on
   four processors, keeps its mass (decision 0215). The wedge with its own
   larger step is printed.

Run by tests/test_wedge_silo.sh after celVoidCheck is built:

    python3 wedge_silo_checks.py WORKDIR
"""

import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("void", "silo", "lagrange", "wedge", "wedgevoid"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
import cases as cs  # noqa: E402
import void_checks as vc  # noqa: E402

RHO, NU, PHI, E = 1800.0, 0.3, 35.0, 1.0e5
G_ACC = 9.81
CELL = float(os.environ.get("CEL_CELL", "0.01"))
R, H, R_OUT = 0.10, 0.20, 0.03
HEADROOM = 2
DELTA_W = 20.0
T_RAMP, DAMPING, T_OPEN, T_DIS = 0.1, 250.0, 0.3, 3.5
WINDOW = (0.90, 0.70)
FINE_WINDOW = (0.98, 0.64)                     # the runs on 5 mm cells (checks 3 and 4)
THETA = 2.5                                   # wedge half angle [deg]
K_BEV, D_GRAIN = 1.5, 0.001
C_BAND = (0.45, 0.75)
FINE_CO = (0.4, 0.38, 0.35, 0.3, 0.25, 0.2)   # the runs of the wedge on 5 mm cells (check 4)
MATERIAL = (f"type mohrCoulomb;\nE {E!r};\nnu {NU!r};\nphi {PHI!r};\nc 0;\npsi 0;\n"
            "sigmaT 0;\nmu2 0.961813;\nI0 0.279;\nd 0.001;\nrhoS 2650;\n"
            "shearCap yes;\nspreadLayers yes;\nflowImpedance yes;\nnormalCap yes;\n")
RULES = "fullBlend yes;\nfullBlendVoid (0.02 0.2);\nyieldShearJump no;\nslowFlowJump yes;\n"
N_SECTOR = 6                                  # wedges in the 90 degree sector
SECTOR_CO = 0.1167                            # maxCo that gives the wedge the sector's time step
# history columns (voidCheck)
STEP, T, MASS, OUT = 0, 1, 2, 14


def wedge_silo_mesh(path, ny):
    """Wedge about y: block 0 from the axis to R_OUT (axis prisms, its floor
    is the outlet), block 1 from R_OUT to R."""
    t = math.radians(THETA)
    c, s = math.cos(t), math.sin(t)
    Hm = ny * CELL

    def P(r, y, sg):
        return (r * c, y, sg * r * s)
    v = [P(0, 0, 0), P(R_OUT, 0, -1), P(R_OUT, Hm, -1), P(0, Hm, 0),   # 0-3
         P(R_OUT, 0, 1), P(R_OUT, Hm, 1),                              # 4-5
         P(R, 0, -1), P(R, Hm, -1), P(R, 0, 1), P(R, Hm, 1)]           # 6-9
    n0, n1 = int(round(R_OUT / CELL)), int(round((R - R_OUT) / CELL))
    blocks = (f"    hex (0 1 2 3 0 4 5 3) ({n0} {ny} 1) simpleGrading (1 1 1)\n"
              f"    hex (1 6 7 2 4 8 9 5) ({n1} {ny} 1) simpleGrading (1 1 1)\n")
    patches = {
        "outlet": ("patch", "(0 1 4 0)"),
        "bottom": ("patch", "(1 6 8 4)"),
        "right": ("patch", "(6 7 9 8)"),
        "top": ("patch", "(3 5 2 3) (2 5 9 7)"),
        "front": ("wedge", "(0 3 2 1) (1 2 7 6)"),
        "back": ("wedge", "(0 4 5 3) (4 8 9 5)"),
    }
    pt = [f"    {n}\n    {{\n        type {ty};\n        faces ({f});\n    }}"
          for n, (ty, f) in patches.items()]
    pt.append("    axis\n    {\n        type empty;\n        faces ((0 3 3 0));\n    }")
    vs = "\n".join(f"    ({x!r} {y!r} {z!r})" for x, y, z in v)
    cs.write(f"{path}/system/blockMeshDict",
             cs.HEADER.format(cls="dictionary", obj="blockMeshDict")
             + f"scale 1;\nvertices\n(\n{vs}\n);\nblocks\n(\n{blocks});\n"
             "boundary\n(\n" + "\n".join(pt) + "\n);\n")


def finish_case(path, walls):
    mp = f"{path}/constant/materialProperties"
    txt = open(mp).read()
    i = txt.index("walls\n{")
    txt = txt[:i] + "walls\n{\n" + "".join(
        f"    {w} {{ friction {f!r}; }}\n" for w, f in walls.items()) + "}\n"
    txt = txt.replace(f"rho {vc.RHO};", f"rho {RHO};")
    txt += f"outlets\n{{\n    outlet {{ friction {DELTA_W!r}; openTime {T_OPEN!r}; }}\n}}\n"
    open(mp, "w").write(txt)
    open(f"{path}/system/controlDict", "a").write(
        f"gravityRamp {T_RAMP!r};\ndamping {DAMPING!r};\n")


def wedge_case(work, name="wedge", maxCo=0.4):
    ny = int(round(H / CELL)) + HEADROOM
    p = vc.make_case(f"{work}/{name}", 1, 1, MATERIAL,
                     dict(fill=[-1.0, 0.0, 1.0, H], U0=[0.0, 0.0, 0.0],
                          tEnd=T_OPEN + T_DIS, maxCo=maxCo))
    wedge_silo_mesh(p, ny)
    finish_case(p, {"right": DELTA_W, "bottom": DELTA_W, "top": 0.0})
    return p


Q_OUT = 0.03                 # quarter model: square outlet side (quarter)
Q_BOX = 0.12                 # quarter model: mesh extent in x and z


def tube_stl(r0, r1, y0, y1, n=128):
    """ASCII STL of the closed tube r0 < r < r1, y0 < y < y1 about the y axis
    (outward normals)."""
    a = np.linspace(0.0, 2 * math.pi, n + 1)
    out = ["solid tube"]

    def tri(p, q, w):
        p, q, w = map(np.asarray, (p, q, w))
        nn = np.cross(q - p, w - p)
        nn /= np.linalg.norm(nn)
        out.append(f"facet normal {nn[0]:.9e} {nn[1]:.9e} {nn[2]:.9e}\nouter loop")
        for v in (p, q, w):
            out.append(f"vertex {v[0]:.12e} {v[1]:.12e} {v[2]:.12e}")
        out.append("endloop\nendfacet")

    def P(r, ang, y):
        return (r * math.cos(ang), y, -r * math.sin(ang))
    for i in range(n):
        a0, a1 = a[i], a[i + 1]
        # outer wall (normal out), inner wall (normal towards the axis)
        tri(P(r1, a0, y0), P(r1, a1, y0), P(r1, a1, y1))
        tri(P(r1, a0, y0), P(r1, a1, y1), P(r1, a0, y1))
        tri(P(r0, a0, y0), P(r0, a1, y1), P(r0, a1, y0))
        tri(P(r0, a0, y0), P(r0, a0, y1), P(r0, a1, y1))
        # bottom (normal -y) and top (normal +y) rings
        tri(P(r0, a0, y0), P(r1, a1, y0), P(r1, a0, y0))
        tri(P(r0, a0, y0), P(r0, a1, y0), P(r1, a1, y0))
        tri(P(r0, a0, y1), P(r1, a0, y1), P(r1, a1, y1))
        tri(P(r0, a0, y1), P(r1, a1, y1), P(r0, a1, y1))
    out.append("endsolid tube")
    return "\n".join(out) + "\n"


def quarter_mesh(path, ny):
    """Quarter box x, z in [0, Q_BOX], 2 x 2 blocks so that the floor under
    x, z < Q_OUT is the outlet; symmetry planes at x = 0 and z = 0."""
    Hm = ny * CELL
    xs = [0.0, Q_OUT, Q_BOX]
    n = [int(round(Q_OUT / CELL)), int(round((Q_BOX - Q_OUT) / CELL))]

    def vid(i, j, k):            # i: x, j: z, k: 0 bottom / 1 top
        return k * 9 + j * 3 + i
    verts = [f"    ({xs[i]!r} {k * Hm!r} {xs[j]!r})"
             for k in range(2) for j in range(3) for i in range(3)]
    blocks, pat = [], {"outlet": [], "bottom": [], "top": [], "symX": [], "symZ": [],
                       "outer": []}
    for j in range(2):
        for i in range(2):
            b = [vid(i, j, 0), vid(i + 1, j, 0), vid(i + 1, j, 1), vid(i, j, 1),
                 vid(i, j + 1, 0), vid(i + 1, j + 1, 0), vid(i + 1, j + 1, 1),
                 vid(i, j + 1, 1)]
            blocks.append(f"    hex ({' '.join(map(str, b))}) ({n[i]} {ny} {n[j]}) "
                          "simpleGrading (1 1 1)")
            bot = f"({b[0]} {b[4]} {b[5]} {b[1]})"
            pat["outlet" if i == 0 and j == 0 else "bottom"].append(bot)
            pat["top"].append(f"({b[3]} {b[2]} {b[6]} {b[7]})")
            if i == 0:
                pat["symX"].append(f"({b[0]} {b[3]} {b[7]} {b[4]})")
            if j == 0:
                pat["symZ"].append(f"({b[0]} {b[1]} {b[2]} {b[3]})")
            if i == 1:
                pat["outer"].append(f"({b[1]} {b[5]} {b[6]} {b[2]})")
            if j == 1:
                pat["outer"].append(f"({b[4]} {b[7]} {b[6]} {b[5]})")
    ty = {"symX": "symmetryPlane", "symZ": "symmetryPlane"}
    pt = [f"    {k}\n    {{\n        type {ty.get(k, 'patch')};\n        faces ({' '.join(f)});"
          "\n    }" for k, f in pat.items()]
    cs.write(f"{path}/system/blockMeshDict",
             cs.HEADER.format(cls="dictionary", obj="blockMeshDict")
             + "scale 1;\nvertices\n(\n" + "\n".join(verts) + "\n);\nblocks\n(\n"
             + "\n".join(blocks) + "\n);\nboundary\n(\n" + "\n".join(pt) + "\n);\n")
    cs.write(f"{path}/constant/triSurface/tube.stl",
             tube_stl(R, R + 0.1, -0.05, Hm + 0.05))      # covers the box corner
    cs.write(f"{path}/constant/rigidBodies",
             cs.HEADER.format(cls="dictionary", obj="rigidBodies")
             + "bodies\n{\n    tube\n    {\n        surface tube.stl;\n"
             f"        friction {DELTA_W!r};\n    }}\n}}\n")


def quarter_case(work, name="quarter"):
    ny = int(round(H / CELL)) + HEADROOM
    p = vc.make_case(f"{work}/{name}", 1, 1, MATERIAL,
                     dict(fill=[-1.0, 0.0, 1.0, H], U0=[0.0, 0.0, 0.0],
                          tEnd=T_OPEN + T_DIS, maxCo=0.4))
    quarter_mesh(p, ny)
    finish_case(p, {"bottom": DELTA_W, "top": 0.0, "outer": DELTA_W})
    return p


def sector_case(work, name="sector"):
    """90 degree sector with the cells of a wedge of 90 / N_SECTOR degrees."""
    ny = int(round(H / CELL)) + HEADROOM
    p = vc.make_case(f"{work}/{name}", 1, 1, MATERIAL + RULES,
                     dict(fill=[-1.0, 0.0, 1.0, H], U0=[0.0, 0.0, 0.0],
                          tEnd=T_OPEN + 1.0, maxCo=0.4))
    Hm, q = ny * CELL, math.sqrt(0.5)
    plan = [(0, 0), (R_OUT, 0), (0, R_OUT), (R, 0), (0, R)]
    verts = "\n".join(f"    ({x!r} {k * Hm!r} {z!r})" for k in range(2) for x, z in plan)
    edges = "\n".join(f"    arc {a + 5 * k} {b + 5 * k} ({r * q!r} {k * Hm!r} {r * q!r})"
                      for k in range(2) for a, b, r in ((1, 2, R_OUT), (3, 4, R)))
    n0, n1 = int(round(R_OUT / CELL)), int(round((R - R_OUT) / CELL))
    blocks = (f"    hex (0 1 6 5 0 2 7 5) ({n0} {ny} {N_SECTOR}) simpleGrading (1 1 1)\n"
              f"    hex (1 3 8 6 2 4 9 7) ({n1} {ny} {N_SECTOR}) simpleGrading (1 1 1)\n")
    patches = {
        "outlet": ("patch", "(0 1 2 0)"),
        "bottom": ("patch", "(1 3 4 2)"),
        "right": ("patch", "(3 8 9 4)"),
        "top": ("patch", "(5 7 6 5) (6 7 9 8)"),
        "symZ": ("symmetryPlane", "(0 5 6 1) (1 6 8 3)"),
        "symX": ("symmetryPlane", "(0 2 7 5) (2 4 9 7)"),
        "axis": ("empty", "(0 5 5 0)"),
    }
    pt = "\n".join(f"    {n}\n    {{\n        type {ty};\n        faces ({f});\n    }}"
                   for n, (ty, f) in patches.items())
    cs.write(f"{p}/system/blockMeshDict",
             cs.HEADER.format(cls="dictionary", obj="blockMeshDict")
             + f"scale 1;\nvertices\n(\n{verts}\n);\nedges\n(\n{edges}\n);\nblocks\n(\n"
             + blocks + f");\nboundary\n(\n{pt}\n);\n")
    finish_case(p, {"right": DELTA_W, "bottom": DELTA_W, "top": 0.0})
    cs.write(f"{p}/system/decomposeParDict",
             cs.HEADER.format(cls="dictionary", obj="decomposeParDict")
             + "numberOfSubdomains 4;\nmethod simple;\ncoeffs { n (1 4 1); }\n")
    return p


def sector_pair(work):
    """C of the 90 degree sector and of one wedge of the same cells and time
    step, and the ratio of the numbers of their steps."""
    global THETA, MATERIAL, T_DIS
    keep = THETA, MATERIAL, T_DIS
    THETA, MATERIAL, T_DIS = 45.0 / N_SECTOR, MATERIAL + RULES, 1.0
    try:
        w = wedge_case(work, "wedge15deg", SECTOR_CO)
        own = wedge_case(work, "wedge15degOwnStep")
    finally:
        THETA, MATERIAL, T_DIS = keep
    s = sector_case(work)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(vc.run, (w, own)))
    sec = vc.run(s, 4 if (os.cpu_count() or 1) >= 4 else 1)
    a, b, c = analyse(w, 4.0 * N_SECTOR), analyse(s, 4.0), analyse(own, 4.0 * N_SECTOR)
    print(f"Sector of {N_SECTOR} wedges: {sec:.0f} s; W = {b['W']:.4f} kg/s, one wedge {a['W']:.4f}; "
          f"left at the end {b['end']:.3f} and {a['end']:.3f}; tank plus discharged {b['cons']:.1e}")
    print(f"Not checked: the wedge with its own time step, {b['steps'] / c['steps']:.2f} times larger: "
          f"W = {c['W']:.4f} kg/s ({100 * (c['W'] / a['W'] - 1):+.2f} % by the step alone, "
          f"{100 * (c['W'] / b['W'] - 1):+.2f} % against the sector)")
    return (beverloo_C(a["W"], 2 * R_OUT), beverloo_C(b["W"], 2 * R_OUT), a["steps"] / b["steps"],
            b["cons"])


def steady_rate(t, m, m_open):
    sel = (m <= WINDOW[0] * m_open) & (m >= WINDOW[1] * m_open)
    if sel.sum() < 5:
        return float("nan"), (float("nan"), float("nan"))
    return -np.polyfit(t[sel], m[sel], 1)[0], (t[sel][0], t[sel][-1])


def mean_rate(t, m, m_open):
    """Sand that leaves between the two levels of FINE_WINDOW over the time it takes."""
    a, b = (f * m_open for f in FINE_WINDOW)
    if m.min() > b:
        return float("nan"), (float("nan"), float("nan"))
    ta, tb = np.interp([-a, -b], -m, t)
    return (a - b) / (tb - ta), (ta, tb)


def beverloo_C(W, D):
    return W / (RHO * math.sqrt(G_ACC) * (D - K_BEV * D_GRAIN) ** 2.5)


def beverloo_C_square(W, a):
    """Beverloo C for a square outlet of side a by the hydraulic diameter."""
    return math.pi * W / (4 * RHO * math.sqrt(G_ACC) * (a - K_BEV * D_GRAIN) ** 2.5)


def analyse(path, scale, rate=steady_rate):
    h = np.loadtxt(f"{path}/history.dat")
    t, m, out = h[:, T], h[:, MASS] * scale, h[:, OUT] * scale
    i0 = int(np.searchsorted(t, T_OPEN))
    leak = abs(out[:i0]).max()
    cons = np.abs(m + out - (m[0] + out[0])).max() / m[0]
    W, win = rate(t[i0:] - T_OPEN, m[i0:], m[i0])
    return dict(leak=leak, cons=cons, W=W, win=win, m0=m[0], end=m[-1] / m[i0], steps=len(t))


def fine_pair(work):
    """C of the wedge (every run), C of the quarter by its area and by D_h, on 5 mm cells.
    The runs end once the tank mass is below the window of the rate."""
    global CELL, T_DIS, MATERIAL
    keep = CELL, T_DIS, MATERIAL
    CELL, T_DIS, MATERIAL = 0.005, 1.1, MATERIAL + RULES
    try:
        wedges = [wedge_case(work, f"wedge5mm_{co}", co) for co in FINE_CO]
        q = quarter_case(work, "quarter5mm")
    finally:
        CELL, T_DIS, MATERIAL = keep
    n = 4 if (os.cpu_count() or 1) >= 4 else 2
    cs.write(f"{q}/system/decomposeParDict",
             cs.HEADER.format(cls="dictionary", obj="decomposeParDict")
             + f"numberOfSubdomains {n};\nmethod simple;\ncoeffs {{ n (2 1 {n // 2}); }}\n")
    sec = vc.run(q, n)
    b, old = analyse(q, 4.0, mean_rate), analyse(q, 4.0)["W"]
    print(f"Quarter, 5 mm: {sec:.0f} s; W = {b['W']:.4f} kg/s over t {b['win'][0]:.2f} to "
          f"{b['win'][1]:.2f} s; end {b['end']:.3f}; tank plus discharged {b['cons']:.1e}")
    with ThreadPoolExecutor(n) as pool:
        sec = list(pool.map(vc.run, wedges))
    C, C_old = [], []
    for co, p, t in zip(FINE_CO, wedges, sec):
        a = analyse(p, 180.0 / THETA, mean_rate)
        C.append(beverloo_C(a["W"], 2 * R_OUT))
        C_old.append(beverloo_C(analyse(p, 180.0 / THETA)["W"], 2 * R_OUT))
        print(f"Wedge, 5 mm, Courant number {co}: {t:.0f} s; W = {a['W']:.4f} kg/s over t "
              f"{a['win'][0]:.2f} to {a['win'][1]:.2f} s; end {a['end']:.3f}; tank plus "
              f"discharged {a['cons']:.1e}")
    print(f"Not checked: between {100 * WINDOW[0]:.0f} and {100 * WINDOW[1]:.0f} % of the mass at opening "
          f"the wedge is {100 * (np.mean(C_old) / beverloo_C_square(old, 2 * Q_OUT) - 1):+.1f} % off the "
          f"quarter by D_h (decision 0235)")
    return (np.array(C), beverloo_C(b["W"], 2 * (2 * Q_OUT) / math.sqrt(math.pi)),
            beverloo_C_square(b["W"], 2 * Q_OUT))


def main():
    work = sys.argv[1]
    t0 = time.perf_counter()
    fails = []

    def check(ok, text):
        print(("PASS " if ok else "FAIL ") + text)
        if not ok:
            fails.append(text)

    p = wedge_case(work)
    sec = vc.run(p)
    a = analyse(p, 180.0 / THETA)          # 2 pi / (2 theta)
    C = beverloo_C(a["W"], 2 * R_OUT)
    print(f"Wedge: {sec:.0f} s; full tank {a['m0']:.3f} kg; W = {a['W']:.4f} kg/s "
          f"over t {a['win'][0]:.2f} to {a['win'][1]:.2f} s; tank at the end "
          f"{a['end']:.3f} of the mass at opening")
    q = quarter_case(work)
    sec = vc.run(q)
    b = analyse(q, 4.0)
    Deq = 2 * (2 * Q_OUT) / math.sqrt(math.pi)    # circle of the square's area
    Cq = beverloo_C(b["W"], Deq)
    Cqh = beverloo_C_square(b["W"], 2 * Q_OUT)   # full square side 2 Q_OUT
    print(f"Quarter: {sec:.0f} s; full tank {b['m0']:.3f} kg; W = {b['W']:.4f} kg/s "
          f"over t {b['win'][0]:.2f} to {b['win'][1]:.2f} s (D_eq {Deq:.4f}); end "
          f"{b['end']:.3f}")

    for name, r in (("wedge", a), ("quarter", b)):
        check(r["leak"] == 0.0, f"{name}: nothing leaves before opening ({r['leak']:.1e} kg)")
        check(r["cons"] < 1e-10, f"{name}: tank plus discharged constant ({r['cons']:.1e})")
    check(C_BAND[0] <= C <= C_BAND[1], f"wedge Beverloo C = {C:.3f} in {C_BAND}")
    check(C_BAND[0] <= Cq <= C_BAND[1], f"quarter Beverloo C = {Cq:.3f} in {C_BAND}")
    print(f"10 mm, 3 cells across the outlet, not checked: wedge against quarter "
          f"{100 * (C / Cq - 1):+.1f} %, by D_h {100 * (C / Cqh - 1):+.1f} % (C_q = {Cqh:.3f})")

    runs, Cq, Cqh = fine_pair(work)
    C, err = runs.mean(), runs.std(ddof=1) / math.sqrt(len(runs))
    print(f"Wedge, 5 mm: C = {C:.3f}, mean of {len(runs)} runs; one run scatters by "
          f"{100 * runs.std(ddof=1) / C:.1f} %, the mean by {100 * err / C:.1f} %")
    gap = abs(C - Cq) / Cq
    check(gap <= 0.10, f"5 mm: wedge C = {C:.3f} within 10 % of the quarter's {Cq:.3f} "
          f"({100 * (C / Cq - 1):+.1f} %)")
    gaph = abs(C - Cqh) / Cqh
    check(gaph <= 0.03, f"5 mm: wedge C within 3 % of the quarter's by D_h "
          f"(C_q = {Cqh:.3f}, {100 * (C / Cqh - 1):+.1f} %)")
    C, Cs, steps, cons = sector_pair(work)
    check(cons < 1e-10, f"3D sector on four processors: tank plus discharged constant ({cons:.1e})")
    check(abs(steps - 1) <= 0.02, f"wedge and 3D sector take the same time step (steps {steps:.3f} : 1)")
    check(abs(C / Cs - 1) <= 0.01, f"recommended rules: wedge C = {C:.3f} within 1 % of the 3D "
          f"sector's {Cs:.3f} ({100 * (C / Cs - 1):+.2f} %)")
    print(f"WP 3.8c checks: {'ALL PASS' if not fails else 'FAILED'} "
          f"({time.perf_counter() - t0:.0f} s)")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())

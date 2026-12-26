# Author: Sia Zamani, first version 2026-11-29, celFoam 2.3.0 of 2026-12-26
"""Flat-bottom cylindrical silo on the axisymmetric wedge, wall and floor either
one closed STL body (20 mm thick, inside a graded mesh that reaches 3 cells
past the wall) or mesh patches (FLAT_WALL=patch). Couto material, wall
friction 0.2, central outlet of radius 0.05 m (closed until tOpen).

Environment: FLAT_R (radius, 0.2), FLAT_H (fill height, 1.5), FLAT_Y0 (mesh
bottom; -0.0225 puts the STL floor face mid-cell, see decision 0142),
FLAT_INSET (start fill reaches this far into the STL), FLAT_RULES (rule set
override), FLAT_MODEL=elastic, FLAT_WALL=patch.

    python3 flat_silo.py WORK run [np=1 tend=1.5 topen=0.5 ramp=0.1 damping=100]
"""
import math, os, sys, re, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'hopper'))
import hopper_case as hc, buffered_case as bc
cs, vc = hc.cs, hc.vc
TS, BUFFER = 0.02, 3
PATCH = os.environ.get("FLAT_WALL") == "patch"    # mesh-patch wall and floor instead of the STL (reference)
Y0 = 0.0 if PATCH else float(os.environ.get("FLAT_Y0", "-0.02"))   # mesh bottom; -0.0225 puts the floor face mid-cell (5 mm rows)
C = dict(hc.COUTO, R=float(os.environ.get("FLAT_R", "0.2")), Rout=0.05,
         Hc=float(os.environ.get("FLAT_H", "1.5")))
RULES = "mu2 0.8412;\nI0 0.279;\nd 0.004;\nrhoS 1380;\nshearCap yes;\nspreadLayers yes;\nflowImpedance yes;\nnormalCap yes;\nfullBlend yes;\nnonlocalA 0.48;\n"

def polygon(c, Hm, yb=-0.05):
    R, Ro = c["R"], c["Rout"]
    return np.array([(Ro, yb), (Ro, 0.0), (R, 0.0), (R, Hm + 0.05), (R + TS, Hm + 0.05), (R + TS, yb)])

def mesh(path, c, h=0.00625, hy=0.005, h_top=0.010, y_fine=0.3, y_grow=0.3, head=5):
    R, Ro, H = c["R"], c["Rout"], c["Hc"]
    n0 = int(round(Ro / h)); h = Ro / n0                      # columns land on the outlet edge and the wall
    Rd = R + (math.ceil(TS / h - 1e-9) + BUFFER) * h
    if PATCH: Rd = R
    t = math.radians(hc.THETA); co, si = math.cos(t), math.sin(t)
    n1 = int(round((Rd - Ro) / h))
    Hm = H + head * h_top
    ny, gy = bc.graded(Hm - Y0, [bc.seg(y_fine - Y0, hy, hy), bc.seg(y_grow, hy, h_top),
                                 bc.seg(Hm - y_fine - y_grow, h_top, h_top)])
    def P(r, y, sg): return (r * co, y, sg * r * si)
    v = [P(0, Y0, 0), P(Ro, Y0, -1), P(Ro, Hm, -1), P(0, Hm, 0), P(Ro, Y0, 1), P(Ro, Hm, 1),
         P(Rd, Y0, -1), P(Rd, Hm, -1), P(Rd, Y0, 1), P(Rd, Hm, 1)]
    vs = "\n".join(f"    ({x!r} {y!r} {z!r})" for x, y, z in v)
    blocks = (f"    hex (0 1 2 3 0 4 5 3) ({n0} {ny} 1) simpleGrading (1 {gy} 1)\n"
              f"    hex (1 6 7 2 4 8 9 5) ({n1} {ny} 1) simpleGrading (1 {gy} 1)\n")
    patches = {"outlet": ("patch", "(0 1 4 0)"), "bottom": ("patch", "(1 6 8 4)"), "right": ("patch", "(6 7 9 8)"),
               "top": ("patch", "(3 5 2 3) (2 5 9 7)"), "front": ("wedge", "(0 3 2 1) (1 2 7 6)"),
               "back": ("wedge", "(0 4 5 3) (4 8 9 5)")}
    pt = [f"    {n}\n    {{\n        type {ty};\n        faces ({f});\n    }}" for n, (ty, f) in patches.items()]
    pt.append("    axis\n    {\n        type empty;\n        faces ((0 3 3 0));\n    }")
    cs.write(f"{path}/system/blockMeshDict", cs.HEADER.format(cls="dictionary", obj="blockMeshDict")
             + f"scale 1;\nvertices\n(\n{vs}\n);\nblocks\n(\n{blocks});\nboundary\n(\n" + "\n".join(pt) + "\n);\n")
    return Rd, Hm

def build(work, check=None, nProcs=1, name="flat_mc", model="mc", **mk):
    c = dict(C); H = c["Hc"]; ct = math.cos(math.radians(hc.THETA))
    check = dict(check or {})
    check.setdefault("fill", [-1.0, Y0, 1.0, H]); check.setdefault("U0", [0.0, 0.0, 0.0])
    ins = float(os.environ.get("FLAT_INSET", "0"))    # fill reaches this far into the STL (0: exactly to its faces)
    yf = -ins
    if not PATCH: check.setdefault("fillRight", [[Y0 - 1.0, (c["Rout"] + ins) * ct], [yf, (c["Rout"] + ins) * ct],
                                   [yf + 1e-9, (c["R"] + ins) * ct], [H + 1.0, (c["R"] + ins) * ct]])
    os.environ["CEL_HOPPER_RULES"] = (os.environ.get("FLAT_RULES", RULES)
                                      + os.environ.get("FLAT_RULES_EXTRA", "")).replace("\\n", "\n")
    mat = hc.material(c, model)
    if os.environ.get("FLAT_MODEL") == "elastic":
        os.environ["CEL_HOPPER_RULES"] = "spreadLayers yes;\nfullBlend yes;\n"
        mat = hc.material(c, "mc").replace("type mohrCoulomb;", "type linearElastic;")
    p = vc.make_case(f"{work}/{name}", 1, 1, mat, check, nProcs=nProcs)
    Rd, Hm = mesh(p, c, **mk)
    orig = bc.shell_polygon; bc.shell_polygon = lambda c_, y_top=None: polygon(c, Hm)
    cs.write(f"{p}/constant/triSurface/shell.stl", bc.shell_stl(c)); bc.shell_polygon = orig
    dw = math.degrees(math.atan(c["mu"]))
    if not PATCH: cs.write(f"{p}/constant/rigidBodies", cs.HEADER.format(cls="dictionary", obj="rigidBodies")
             + f"bodies\n{{\n    shell\n    {{\n        surface shell.stl;\n        friction {dw!r};\n    }}\n}}\n")
    mp = f"{p}/constant/materialProperties"; txt = open(mp).read(); i = txt.index("walls\n{")
    fw = repr(dw) if PATCH else "0"
    txt = txt[:i] + "walls\n{\n    right { friction %s; }\n    bottom { friction %s; }\n    top { friction 0; }\n}\n" % (fw, fw)
    txt = txt.replace(f"rho {vc.RHO};", f"rho {c['rho']!r};")
    txt += f"outlets\n{{\n    outlet {{ friction {dw!r}; openTime {check.get('tOpen', 1e9)!r}; }}\n}}\n"
    open(mp, "w").write(txt)
    if nProcs > 1:
        dp = f"{p}/system/decomposeParDict"; t = open(dp).read().replace(f"n ({nProcs} 1 1)", f"n (1 {nProcs} 1)"); open(dp, "w").write(t)
    return p, c, Hm

if __name__ == "__main__":
    work, mode = sys.argv[1], sys.argv[2]; kw = dict(a.split("=", 1) for a in sys.argv[3:])
    mk = {k: float(kw[k]) for k in ("h", "hy", "h_top", "y_fine", "y_grow") if k in kw}
    NP = int(kw.get("np", 1)); tend = float(kw.get("tend", 1.5)); topen = float(kw.get("topen", 0.5))
    p0 = f"{work}/flat_mc"
    if mode == "run" and os.path.isdir(p0) and vc.latest_time(p0) > 0:
        print("resuming", flush=True); vc.resume(p0, NP); print("done"); sys.exit(0)
    wt = [round(0.05 * i, 2) for i in range(1, int(round(tend / 0.05)) + 1)]
    check = dict(tEnd=tend if mode == "run" else 1e-9, maxCo=0.4, writeTimes=wt, tOpen=topen, checkpointEvery=float(kw.get("ckpt", 0.02)))
    p, c, Hm = build(work, check, NP, **mk)
    open(f"{p}/system/controlDict", "a").write(f"gravityRamp {kw.get('ramp', '0.1')};\ndamping {kw.get('damping', '100')};\n" + ("writeFormat binary;\n" if mode == "run" else ""))
    print(p, flush=True); vc.run(p, NP); print("done", flush=True)

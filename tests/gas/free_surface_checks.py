# Author: Sia Zamani, first version 2026-12-26, celFoam 2.4.0 of 2026-12-31
"""WP F.11 done-when: pore gas at a free surface (decision 0176).

The surface of a bed lies somewhere inside a cell. The gas pressure falls over
the material of that cell, not over its void, and the void that a sinking
surface leaves fills from above, not through the grains. Drag law ergunWenYu.

A  Bed at rest, air blown in through its floor (0.05 m/s, d 0.5 mm, gas fraction
   0.40): 10 rows of 5 mm and a surface row filled to 0.1, 30, 60 or 95 %.
   1. Floor pressure against Ergun's law integrated over the depth of the
      material, 10 rows plus the filled part: within 0.1 % (poreGas and gasFlow;
      0.4 % at 0.1 % fill, whose layer is taken as 1 % of a cell).
      (Before: a trace of grains counted as a whole row, 5 to 10 % too much.)
B  2. The same bed under gravity, coupled: the grains carry their weight less the
      gas pressure at every depth: vertical stress + weight - p within 1 % of the
      floor's (surface row filled to 30 %), and the bed stands still: mean speed
      of the rows inside it below 1e-5 m/s. (Before decision 0212 the predicted
      half step left the gas out: 6.8e-5 m/s, and with the memory of decision
      0206 the stress went up and down from row to row by 0.5 %.)
C  A bed of fine sand (0.2 mm) in a smooth tube falls freely out of its open
   bottom. Nothing dilates, so the gas goes with it and the pressure stays 0.
   3. |p| below 1 Pa for 0.06 s, fall speed g t within 0.1 %.
      (Before: the void left in the surface cell filled through the grains and
      the bed hung on hundreds of Pa of suction.)
   4. The same with model gasFlow: |p| below 3 Pa (the weight of the air).
D  5. Two layers with different packing on cells graded 1:6 across the interface:
      floor pressure against the sum of the layers within 0.1 %.
E  6. Checks 1 and 3 on 2 processors: as on one to 1e-9 of the pressure scale.
   7. Gas mass less the inflow constant to 1e-12 in every run.

    python3 free_surface_checks.py WORKDIR
"""

import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
import gas_reference as gr  # noqa: E402
import pore_cases as pc  # noqa: E402

H, NX, NB, NY = 5e-3, 4, 10, 14     # cell size, columns, full rows, all rows
E_G = 0.4
RHO = (1 - E_G) * pc.RHOP
G = 9.81
res = []


def report(name, good, detail):
    res.append(bool(good))
    print(f"  {name}: {detail}: {'PASS' if good else 'FAIL'}", flush=True)


def scalar_list(path, name, dims, vals, bc=""):
    pc.write(f"{path}/0/{name}", pc.HEADER.format(cls="volScalarField", obj=name) + f"""
dimensions {dims};
internalField nonuniform List<scalar> {len(vals)}
(
{chr(10).join(repr(float(v)) for v in vals)}
)
;
boundaryField {{ {bc} ".*" {{ type zeroGradient; }} frontAndBack {{ type empty; }} }}
""")


def material(path, *, g=0.0, extra="", law="linearElastic"):
    pc.write(f"{path}/constant/materialProperties",
             pc.HEADER.format(cls="dictionary", obj="materialProperties") + f"""
rho {RHO!r};
type {law};
E 1e6;
nu 0.3;
phi 30;
c 0;
psi 0;
freeSurface yes;
walls {{ left {{ friction 0; }} right {{ friction 0; }} bottom {{ friction 0; }} }}
{extra}
""")
    if g:
        pc.write(f"{path}/constant/g",
                 pc.HEADER.format(cls="uniformDimensionedVectorField", obj="g")
                 + f"dimensions [0 1 -2 0 0 0 0];\nvalue (0 {-g!r} 0);\n")


def gas_model(path, model):
    f = f"{path}/constant/gasProperties"
    pc.write(f, open(f).read().replace("model   poreGas;", f"model   {model};"))


def bed(path, fill, model="poreGas", U=0.05, d=5e-4, nprocs=1, coupled=False, end=0.02, **kw):
    """Bed of NB full rows and a surface row filled to `fill`; air from the floor."""
    pc.make_case(path, size=(NX * H, NY * H), cells=(NX, NY), e=E_G, d=d, end=end,
                 write_interval=end, decomp=(nprocs, 1, 1), coupled=coupled,
                 p_patches={"top": "type fixedValue; value uniform 0;",
                            "bottom": "type fixedGradient; gradient uniform 0;"},
                 inflow={"bottom": U})
    gas_model(path, model)
    material(path, **kw)
    a = np.repeat([1.0] * NB + [fill] + [0.0] * (NY - NB - 1), NX)
    scalar_list(path, "alpha", "[0 0 0 0 0 0 0]", a)
    scalar_list(path, "rho", "[1 -3 0 0 0 0 0]", a * RHO)


def floor_pressure(path, h, nx=NX):
    """Pressure on the floor: the lowest cells' plus the inflow's gradient over
    half their height h."""
    t = pc.times(path)[-1]
    return float((pc.field(path, t, "p")[:nx]
                  + pc.patch_gradient(path, t, "p", "bottom") * h / 2).mean())


def ergun(U, layers, d):
    """Pressure under layers [(gas fraction, thickness)] from the top, exact for
    an ideal gas: p dp/dy = -(a rho_g0 U + b (rho_g0 U)^2) R T."""
    RT = pc.P0 / gr.air_density(pc.P0, pc.T)
    m = pc.P0 / RT * U
    mu = gr.air_viscosity(pc.T)
    p2 = pc.P0 ** 2
    for e, L in layers:
        a = 150 * mu * (1 - e) ** 2 / (e ** 3 * d ** 2)
        b = 1.75 * (1 - e) / (e ** 3 * d)
        p2 += 2 * RT * (a * m + b * m * m) * L
    return p2 ** 0.5 - pc.P0


def drift(path):
    m, ni, _, _ = pc.mass_log(path)
    return float(np.abs((m - ni) - (m[0] - ni[0])).max() / m[0])


def falling(path, model, nprocs=1):
    """Fine sand in a tube, 20 rows of 5 mm less half a cell, bottom open at 0."""
    ny, end = 24, 0.06
    pc.make_case(path, size=(NX * H, ny * H), cells=(NX, ny), e=E_G, d=2e-4, end=end,
                 write_interval=0.01, decomp=(1, nprocs, 1), coupled=True,
                 p_patches={"top": "type fixedValue; value uniform 0;",
                            "bottom": "type fixedValue; value uniform 0;"})
    gas_model(path, model)
    material(path, g=G, law="mohrCoulomb",
             extra="outlets { bottom { friction 0; openTime 0; } }")
    f = f"{path}/constant/materialProperties"
    pc.write(f, open(f).read().replace(" bottom { friction 0; } }\n", " }\n", 1))
    a = np.repeat([1.0] * 19 + [0.5] + [0.0] * (ny - 20), NX)
    scalar_list(path, "alpha", "[0 0 0 0 0 0 0]", a)
    scalar_list(path, "rho", "[1 -3 0 0 0 0 0]", a * RHO)


def layered(path, U, d):
    """Packing 0.36 under 0.44, 8 rows each, cells graded towards the interface."""
    pc.make_case(path, size=(0.01, 0.1), cells=(2, 16), e=E_G, d=d, end=0.08,
                 write_interval=0.08,
                 p_patches={"top": "type fixedValue; value uniform 0;",
                            "bottom": "type fixedGradient; gradient uniform 0;"},
                 inflow={"bottom": U})
    f = f"{path}/system/blockMeshDict"
    pc.write(f, open(f).read().replace("simpleGrading (1 1 1)",
                                       "simpleGrading (1 ((0.5 8 0.1667) (0.5 8 1)) 1)"))
    scalar_list(path, "rho", "[1 -3 0 0 0 0 0]",
                np.repeat([(1 - 0.36) * pc.RHOP] * 8 + [(1 - 0.44) * pc.RHOP] * 8, 2))


def main():
    work = sys.argv[1]
    t0 = time.perf_counter()
    fills = (0.001, 0.3, 0.6, 0.95)
    runs = {}
    for m in ("poreGas", "gasFlow"):
        for a in fills:
            runs[f"A_{m}_{a}"] = (lambda p, a=a, m=m: bed(p, a, m), 1)
    runs["B"] = (lambda p: bed(p, 0.3, coupled=True, g=G, end=0.3), 1)
    runs["C_poreGas"] = (lambda p: falling(p, "poreGas"), 1)
    runs["C_gasFlow"] = (lambda p: falling(p, "gasFlow"), 1)
    runs["D"] = (lambda p: layered(p, 0.02, 2e-4), 1)
    runs["E_bed"] = (lambda p: bed(p, 0.3, nprocs=2), 2)
    runs["E_fall"] = (lambda p: falling(p, "poreGas", 2), 2)

    def one(item):
        name, (make, n) = item
        make(f"{work}/{name}")
        if name == "B":
            f = f"{work}/B/system/controlDict"
            pc.write(f, open(f).read() + "damping 100;\n")
        pc.run(f"{work}/{name}", n)

    with ThreadPoolExecutor(2) as pool:
        list(pool.map(one, runs.items()))

    print("A. Air through a bed whose surface row is partly filled")
    for m in ("poreGas", "gasFlow"):
        errs = []
        for a in fills:
            ref = ergun(0.05, [(E_G, (NB + a) * H)], 5e-4)
            errs.append(floor_pressure(f"{work}/A_{m}_{a}", H) / ref - 1)
        report(f"1 floor pressure against Ergun, {m}",
               abs(errs[0]) < 4e-3 and max(map(abs, errs[1:])) < 1e-3,
               ", ".join(f"fill {a:g}: {100 * x:+.3f} %" for a, x in zip(fills, errs)))

    print("B. The grains carry their weight less the gas pressure")
    p = f"{work}/B"
    t = pc.times(p)[-1]
    n = NX * NY
    syy = pc.field(p, t, "sigma", n)[:, 3].reshape(NY, NX)[:NB].mean(1)
    pg = pc.field(p, t, "p", n).reshape(NY, NX)[:NB].mean(1)
    depth = (NB + 0.3 - 0.5 - np.arange(NB)) * H
    off = np.abs(syy + RHO * G * depth - pg) / (RHO * G * (NB + 0.3) * H)
    report("2 stress + weight - p", off[1:].max() < 0.006,
           f"largest {100 * off[1:].max():.2f} % of the floor's, lowest row "
           f"{100 * off[0]:.2f} %, the gas carries "
           f"{100 * pg[0] / (RHO * G * depth[0]):.0f} % of the weight")

    speed = abs(pc.field(p, t, "U", n)[:, 1].reshape(NY, NX)[2:NB - 1].mean())
    report("2 the bed stands still", speed < 1e-5,
           f"mean speed of the rows inside it {speed:.1e} m/s")
    print("C. Fine sand falling freely out of a tube")
    for k, (m, lim) in enumerate((("poreGas", 1.0), ("gasFlow", 3.0))):
        p = f"{work}/C_{m}"
        pmax, uerr = 0, 0
        for t in pc.times(p):
            a = pc.field(p, t, "alpha", 96)
            U = pc.field(p, t, "U", 96)[:, 1]
            s = a > 0.5
            pmax = max(pmax, np.abs(pc.field(p, t, "p", 96)).max())
            uerr = max(uerr, np.abs(U[s] / (-G * float(t)) - 1).max())
        report(f"{3 + k} {m}", pmax < lim and uerr < 1e-3,
               f"largest |p| {pmax:.3g} Pa, fall speed within {100 * uerr:.3f} % of g t")

    print("D. Two layers on graded cells")
    ref = ergun(0.02, [(0.44, 0.05), (0.36, 0.05)], 2e-4)
    y = pc.cell_centres(f"{work}/D")[0, 1]
    x = floor_pressure(f"{work}/D", 2 * y, 2) / ref - 1
    report("5 floor pressure against the layers in series", abs(x) < 1e-3, f"{100 * x:+.3f} %")

    print("E. Two processors, and the gas mass")
    d1 = abs(floor_pressure(f"{work}/E_bed", H) / floor_pressure(f"{work}/A_poreGas_0.3", H) - 1)
    a, b = f"{work}/C_poreGas", f"{work}/E_fall"
    t = pc.times(a)[-1]
    d2 = np.abs(pc.field(a, t, "U", 96) - pc.field(b, t, "U", 96)).max() / (G * float(t))
    report("6 as on one", d1 < 1e-9 and d2 < 1e-9, f"pressure {d1:.1e}, fall speed {d2:.1e}")
    dr = {k: drift(f"{work}/{k}") for k in runs}
    worst = max(dr, key=dr.get)
    report("7 gas mass less the inflow", dr[worst] < 1e-12, f"constant to {dr[worst]:.1e} ({worst})")
    print(f"free_surface_checks: {'ALL PASS' if all(res) else 'FAILED'} "
          f"({time.perf_counter() - t0:.0f} s)")
    sys.exit(0 if all(res) else 1)


if __name__ == "__main__":
    main()

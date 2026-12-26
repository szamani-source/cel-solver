#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-26, celFoam 2.3.0 of 2026-12-26
"""A flat layer slides on a floor: friction of a wall under flowing material (decision 0191).

An endless layer (periodic sides) starts at speed U0 with its weight already on the floor. Nothing but the
floor's friction acts along it, so the layer's mean speed gives that friction without any fit:

  floor smoother than the material   the layer slides as a block:   dU/dt = -g tan(delta)
  floor rougher than the material    it shears inside, and with a coaxial flow rule without dilation the
                                     shear stress on the floor is sin(phi_m) of the normal stress:
                                     dU/dt = -g sin(phi_m), phi <= phi_m (a little more with the rate)

The wall took over the shear stress of the cell beside it, whatever that was. It lags behind, it holds half the
weight in a layer one cell thick, and once it had the wrong sign the floor pushed the layer along.

Usage: sliding_layer.py WORKDIR
"""

import concurrent.futures
import math
import os
import re
import subprocess
import sys

G = 9.81
RHO = 1500.0
PHI = 30.0
SILO = """flowImpedance yes;
normalCap yes;
fullBlend yes;
fullBlendVoid (0.02 0.2);
yieldShearJump no;
slowFlowJump yes;
"""
LAYER = """flowImpedance yes;
"""
MUI = f"mu2 {math.tan(math.radians(PHI + 8)):.10g};\nI0 0.3;\nd 1e-4;\nrhoS 2500;\n"

# name: thickness [cells], floor friction angle, rules, and what differs from the standard case
CASES = {
    "one cell thick, silo rules": dict(t=1, floor=22, rules=SILO),
    "1.5 cells, silo rules": dict(t=1.5, floor=22, rules=SILO),
    "8 cells, silo rules": dict(t=8, floor=22, rules=SILO),
    "8 cells, only flowImpedance": dict(t=8, floor=22, rules=LAYER),
    "8 cells, no flow rules": dict(t=8, floor=22, rules=""),
    "smooth silo wall (11.3 deg)": dict(t=8, floor=11.31, rules=SILO),
    "nearly as rough as the material": dict(t=8, floor=26, rules=SILO),
    "10 MPa": dict(t=8, floor=26, rules=SILO, E=1e7),
    "Drucker-Prager": dict(t=8, floor=20, rules=SILO.replace("flowImpedance yes;\n", ""), dp=True),
    "3D, sliding at 37 deg to the cells": dict(t=4, floor=26, rules=SILO, U=(0.8, 0.6), end=0.1),
    "2 processors": dict(t=8, floor=26, rules=SILO, procs=2),
    "rough floor, silo rules": dict(t=8, floor=40, rules=SILO),
    "rough floor, only flowImpedance": dict(t=8, floor=40, rules=LAYER),
    "rough floor, 20 cells": dict(t=20, floor=40, rules=LAYER, end=0.1),
}


def head(cls, obj, dims=None):
    text = f"FoamFile {{ version 2.0; format ascii; class {cls}; object {obj}; }}\n"
    return text + (f"dimensions {dims};\n" if dims else "")


def write(path, text):
    with open(path, "w") as f:
        f.write(text)


def make(case, t, floor, rules, E=1e6, dp=False, U=(1.0, 0.0), end=0.15, procs=1, h=0.005):
    deep = U[1] != 0
    nx, nz = 4, 3 if deep else 1
    ny = math.ceil(t) + 3
    for d in ("0", "constant", "system"):
        os.makedirs(f"{case}/{d}")
    lx, ly, lz = nx*h, ny*h, nz*h
    sides = (
        "front { type cyclic; neighbourPatch back; faces ((0 3 2 1)); }"
        " back { type cyclic; neighbourPatch front; faces ((4 5 6 7)); }"
        if deep
        else "frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }"
    )
    write(f"{case}/system/blockMeshDict", head("dictionary", "blockMeshDict") + f"""scale 1;
vertices ((0 0 0) ({lx} 0 0) ({lx} {ly} 0) (0 {ly} 0) (0 0 {lz}) ({lx} 0 {lz}) ({lx} {ly} {lz}) (0 {ly} {lz}));
blocks (hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1));
boundary (
left {{ type cyclic; neighbourPatch right; faces ((0 4 7 3)); }}
right {{ type cyclic; neighbourPatch left; faces ((1 2 6 5)); }}
bottom {{ type patch; faces ((0 1 5 4)); }}
top {{ type patch; faces ((3 7 6 2)); }}
{sides} );
""")
    write(f"{case}/system/controlDict", head("dictionary", "controlDict") + f"""application celFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {end}; deltaT 1e-5;
writeControl adjustableRunTime; writeInterval {end/3}; writeFormat ascii; writePrecision 17;
timePrecision 8; runTimeModifiable false; maxCo 0.4; damping 0;
""")
    write(f"{case}/system/fvSchemes", head("dictionary", "fvSchemes")
          + "ddtSchemes { default none; } gradSchemes { default none; } divSchemes { default none; }\n"
            "laplacianSchemes { default none; } interpolationSchemes { default none; } snGradSchemes { default none; }\n")
    write(f"{case}/system/fvSolution", head("dictionary", "fvSolution"))
    write(f"{case}/system/decomposeParDict", head("dictionary", "decomposeParDict")
          + f"numberOfSubdomains {procs}; method simple; simpleCoeffs {{ n ({procs} 1 1); }}\n")
    write(f"{case}/constant/g", head("uniformDimensionedVectorField", "g", "[0 1 -2 0 0 0 0]")
          + f"value (0 -{G} 0);\n")
    law = "type druckerPrager;\ncone planeStrain;\n" if dp else "type mohrCoulomb;\n" + MUI
    write(f"{case}/constant/materialProperties", head("dictionary", "materialProperties")
          + f"rho {RHO};\nfreeSurface yes;\n{law}E {E};\nnu 0.3;\nphi {PHI};\nc 0;\npsi 0;\n{rules}"
            f"walls {{ bottom {{ friction {floor}; }} }}\n")

    fill = [min(1.0, max(0.0, t - j)) for j in range(ny) for _ in range(nx)]
    syy = [-RHO*G*h*max(0.0, t - j - 0.5) if t - j > 0 else 0.0 for j in range(ny) for _ in range(nx)]
    fill, syy = fill*nz, syy*nz
    n = nx*ny*nz
    coupled = '"(left|right|front|back)" { type cyclic; } frontAndBack { type empty; }'
    edge = 'boundaryField { "(bottom|top)" { type zeroGradient; } ' + coupled + " }\n"

    def field(cls, name, dims, kind, values):
        write(f"{case}/0/{name}", head(cls, name, dims) + f"internalField nonuniform List<{kind}> {n}\n(\n"
              + "\n".join(values) + "\n);\n" + edge)

    field("volScalarField", "alpha", "[0 0 0 0 0 0 0]", "scalar", [f"{a:.17g}" for a in fill])
    field("volScalarField", "rho", "[1 -3 0 0 0 0 0]", "scalar", [f"{a*RHO:.17g}" for a in fill])
    field("volVectorField", "U", "[0 1 -1 0 0 0 0]", "vector",
          [f"({U[0]} 0 {U[1]})" if a > 0 else "(0 0 0)" for a in fill])
    field("volSymmTensorField", "sigma", "[1 -1 -2 0 0 0 0]", "symmTensor",
          [f"({0.5*s:.17g} 0 0 {s:.17g} 0 {0.5*s:.17g})" for s in syy])


def run(case, procs):
    solve = (
        "decomposePar > log.dec 2>&1 && mpirun --allow-run-as-root --oversubscribe -n 2 celFoam -parallel > log 2>&1"
        " && reconstructPar > log.rec 2>&1"
        if procs > 1
        else "celFoam > log 2>&1"
    )
    return subprocess.run(["bash", "-c", f"blockMesh > log.mesh 2>&1 && {solve}"], cwd=case).returncode


def numbers(path, width):
    with open(path) as f:
        text = f.read()
    text = text[text.index("internalField"):text.index("boundaryField")]
    text = text[text.index("(") + 1:text.rindex(")")]
    v = [float(x) for x in re.sub("[()]", " ", text).split()]
    return [v[i:i + width] for i in range(0, len(v), width)]


def mean_speed(case, time, U):
    rho = [r[0] for r in numbers(f"{case}/{time}/rho", 1)]
    vel = numbers(f"{case}/{time}/U", 3)
    m = sum(rho)
    size = math.hypot(*U)
    along = sum(r*(v[0]*U[0] + v[2]*U[1]) for r, v in zip(rho, vel))/m/size
    across = sum(r*(v[0]*U[1] - v[2]*U[0]) for r, v in zip(rho, vel))/m/size
    fastest = max(math.hypot(v[0], v[2]) for r, v in zip(rho, vel) if r > 1e-3*RHO)
    return along, across, fastest


def check(item):
    number, (name, spec) = item
    case = os.path.join(sys.argv[1], f"slide{number}")
    make(case, **spec)
    if run(case, spec.get("procs", 1)) != 0:
        return False, f"{name}: run failed, see {case}"
    end, U = spec.get("end", 0.15), spec.get("U", (1.0, 0.0))
    times = sorted((t for t in os.listdir(case) if re.fullmatch(r"[0-9.]+", t)), key=float)
    speeds = [mean_speed(case, t, U) for t in times]
    slows = (speeds[0][0] - speeds[-1][0])/(G*float(times[-1]))
    fastest = max(s[2] for s in speeds)
    if spec["floor"] < PHI:
        want = math.tan(math.radians(spec["floor"]))
        ok = abs(slows/want - 1) < 0.01
        text = f"tan(delta) {want:.4f}, {100*(slows/want - 1):+.2f} % (1 %)"
    else:
        # Between the static strength and the mu(I) law's at the highest
        # inertial number that fits (the whole speed over the first cell)
        low, high = math.sin(math.radians(PHI)), 1.05*math.sin(math.radians(PHI))
        ok = 0.99*low < slows < high
        text = f"sin(phi) {low:.4f}, {100*(slows/low - 1):+.2f} % (-1 to +5 %)"
    ok = ok and abs(float(times[-1]) - end) < 1e-6 and fastest < 1.02 and abs(speeds[-1][1]) < 1e-3
    return ok, (f"{name}: slows at {slows:.4f} g, {text}; fastest cell {fastest:.3f} m/s (at most 1.02)"
                + (f"; sideways {speeds[-1][1]:.1e} m/s" if U[1] else ""))


def main():
    workers = min(4, os.cpu_count() or 1)
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        results = list(pool.map(check, enumerate(CASES.items())))
    for ok, text in results:
        print(("PASS  " if ok else "FAIL  ") + text)
    failed = sum(not ok for ok, _ in results)
    print("Sliding layer checks:", "ALL PASS" if not failed else f"{failed} FAILED")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

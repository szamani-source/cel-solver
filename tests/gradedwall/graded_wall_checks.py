#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-21, celFoam 2.4.0 of 2026-12-31
"""WP SC.1 (decision 0155): face states on graded meshes.

A granular column at rest in an annulus on an axisymmetric wedge (inner radius
0.05 m, outer wall 0.1 m with Coulomb friction 0.2, 0.5 m of material),
10 columns graded 0.5 towards the outer wall. Before decision 0155 the face
states assumed every face halfway between the two cell centres, and the
column of cells at the graded wall carried a one-cell jump in s_yy
(about 20 Pa). Checks:
  1. graded mesh, without the exchange of stress between the cell columns
     (stressExchange 0; decision 0168) and with the step of version 2.3.0
     (stressJumpVelocity 1; decision 0206), as each of them removes most of the
     jump by itself and would hide the option: the wall-column jump (second
     difference of s_yy over the last three columns) is at most 14 Pa and at
     most 0.7 of the jump with faceStatePosition no;
  2. uniform mesh: the stress is bit-identical with faceStatePosition yes and
     no (Cartesian/uniform meshes unchanged);
  3. graded mesh with the default settings: the jump is at most 5 Pa.
Usage: graded_wall_checks.py WORKDIR. About 4 minutes on 4 cores."""
import math, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cylsilo"))
from silo_analysis import read_internal  # noqa: E402

T_END = "0.3"
MAT = ("rho 856; E 10674000; nu 0.3; type mohrCoulomb; phi 30.17; c 0; psi 1; "
       "sigmaT 0; freeSurface yes; shearCap yes; normalCap yes; spreadLayers yes; "
       "fullBlend yes; mu2 0.8412; I0 0.279; d 0.004; rhoS 1380; flowImpedance yes;")


def H(c, o):
    return f"FoamFile {{ version 2.0; format ascii; class {c}; object {o}; }}\n"


def make(work, name, grade, rules):
    p = os.path.join(work, name)
    for d in ("system", "constant", "0"):
        os.makedirs(os.path.join(p, d))
    th = math.radians(2.5)
    r0, r1, ht = 0.05, 0.1, 0.6
    v = [(r * math.cos(th), y, -r * math.sin(th)) for r, y in ((r0, 0), (r1, 0), (r1, ht), (r0, ht))]
    v += [(r * math.cos(th), y, r * math.sin(th)) for r, y in ((r0, 0), (r1, 0), (r1, ht), (r0, ht))]
    vs = "\n".join(f"({a!r} {b!r} {c!r})" for a, b, c in v)
    w = lambda f, t: open(os.path.join(p, f), "w").write(t)
    w("system/blockMeshDict", H("dictionary", "blockMeshDict") + f"""scale 1; vertices ({vs});
blocks ( hex (0 1 2 3 4 5 6 7) (10 120 1) simpleGrading ({grade} 1 1) );
boundary (
 inner {{ type wall; faces ((0 4 7 3)); }}
 wall {{ type wall; faces ((1 2 6 5)); }}
 bottom {{ type wall; faces ((0 1 5 4)); }}
 top {{ type patch; faces ((3 7 6 2)); }}
 front {{ type wedge; faces ((0 3 2 1)); }}
 back {{ type wedge; faces ((4 5 6 7)); }}
);""")
    w("system/controlDict", H("dictionary", "controlDict") + f"""application celFoam; startFrom startTime; startTime 0;
stopAt endTime; endTime {T_END}; deltaT 1e-6; writeControl adjustableRunTime; writeInterval {T_END};
writeFormat ascii; writePrecision 17; timeFormat general; timePrecision 6; runTimeModifiable false;
maxCo 0.4; gravityRamp 0.1; damping 100;""")
    w("system/fvSchemes", H("dictionary", "fvSchemes") + "ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes { default none; } laplacianSchemes { default none; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }")
    w("system/fvSolution", H("dictionary", "fvSolution"))
    w("constant/materialProperties", H("dictionary", "materialProperties") + MAT
      + f"\n{rules}\n"
      + "walls { inner { friction 0; } wall { friction 11.3099; } bottom { friction 11.3099; } }\n")
    w("constant/g", H("uniformDimensionedVectorField", "g") + "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);")
    bf = "boundaryField { \".*\" { type zeroGradient; } front { type wedge; } back { type wedge; } }"
    w("0/alpha", H("volScalarField", "alpha") + "dimensions [0 0 0 0 0 0 0]; internalField uniform 0; " + bf)
    w("0/rho", H("volScalarField", "rho") + "dimensions [1 -3 0 0 0 0 0]; internalField uniform 0; " + bf)
    w("system/setFieldsDict", H("dictionary", "setFieldsDict") + "defaultFieldValues (volScalarFieldValue alpha 0 volScalarFieldValue rho 0); regions ( boxToCell { box (-1 -1 -1) (1 0.5 1); fieldValues (volScalarFieldValue alpha 1 volScalarFieldValue rho 856); } );")
    return p


def run(p):
    for c in (["blockMesh"], ["setFields"], ["celFoam"], ["postProcess", "-func", "writeCellCentres", "-time", "0"]):
        with open(os.path.join(p, f"log.{c[0]}"), "w") as f:
            if subprocess.run(c, cwd=p, stdout=f, stderr=subprocess.STDOUT).returncode:
                return False
    return True


def wall_jump(p):
    C = read_internal(f"{p}/0/C")
    r, y = np.hypot(C[:, 0], C[:, 2]), C[:, 1]
    S = read_internal(f"{p}/{T_END}/sigma", len(r))
    rows = np.unique(np.round(y, 7))
    out = []
    for yy in (0.02, 0.1):
        y0 = rows[np.argmin(abs(rows - yy))]
        i = np.where(np.isclose(y, y0, atol=1e-7))[0]
        i = i[np.argsort(r[i])]
        out.append(S[i[-1], 3] - 2 * S[i[-2], 3] + S[i[-3], 3])
    return np.array(out), S


def main():
    work = sys.argv[1]
    on, off = "faceStatePosition yes;", "faceStatePosition no;"
    # without the later remedies for the same jump (decisions 0168 and 0206)
    alone = " stressExchange 0; stressJumpVelocity 1;"
    cases = {"gradedOn": (0.5, on + alone), "gradedOff": (0.5, off + alone),
             "uniformOn": (1, on), "uniformOff": (1, off), "gradedDefault": (0.5, "")}
    paths = {k: make(work, k, g, rules) for k, (g, rules) in cases.items()}
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(4) as ex:
        ok = dict(zip(paths, ex.map(run, paths.values())))
    fails = 0
    for k, v in ok.items():
        if not v:
            print(f"FAIL: {k} did not run (see {paths[k]})")
            fails += 1
    if fails:
        sys.exit(1)
    jOn, _ = wall_jump(paths["gradedOn"])
    jOff, _ = wall_jump(paths["gradedOff"])
    _, sU1 = wall_jump(paths["uniformOn"])
    _, sU0 = wall_jump(paths["uniformOff"])
    for k, (a, b) in enumerate(zip(jOn, jOff)):
        good = abs(a) <= 14 and abs(a) <= 0.7 * abs(b)
        fails += not good
        print(f"[1] graded wall-column jump at y {(0.02, 0.1)[k]} m: {a:+.2f} Pa "
              f"(faceStatePosition no: {b:+.2f} Pa; limit 14 Pa and 0.7x): {'PASS' if good else 'FAIL'}")
    same = np.array_equal(sU1, sU0)
    fails += not same
    print(f"[2] uniform mesh bit-identical with and without faceStatePosition: {'PASS' if same else 'FAIL'}")
    for y, a in zip((0.02, 0.1), wall_jump(paths["gradedDefault"])[0]):
        good = abs(a) <= 5
        fails += not good
        print(f"[3] default settings, graded wall-column jump at y {y} m: {a:+.2f} Pa "
              f"(limit 5 Pa): {'PASS' if good else 'FAIL'}")
    print("Graded face states checks:", "ALL PASS" if not fails else f"{fails} FAILED")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-12-30, celFoam 2.4.0 of 2026-12-31
"""The stress beside a thin sliding band does not alternate from cell to cell (decision 0207).

A layer between two plates, one cell row of it already softened. The upper plate moves, all of the motion goes into
the soft row, and the rows above and below it are rigid but elastic blocks. Nothing accelerates, so the shear stress is
the strength of the soft row at every height.

The speed jumps by the plate's speed within one row. A step that takes the mean speed of two cells for the face between
them moves the faces of the first rigid row too, that row takes up stress, the next one loses it, and so on: a stress
that goes up and down from row to row and grows as long as the plate moves. No force shows it, because the mean of two
rows is right. Decision 0206 alone did that: after 0.5 s neighbouring rows differed by 1200 Pa where the band carries 1670 Pa.

A band one row wide carries a little more than its strength, in proportion to the speed of the plate (about rho c V/9): the
face force keeps its wave damping.

Usage: slip_band.py WORKDIR
"""

import concurrent.futures
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sliding_layer import head, numbers, write  # noqa: E402

ROWS, H, SPEED, PRESSURE, COHESION, SOFT, END = 21, 0.005, 0.02, 1500.0, 3000.0, 0.4, 0.5
MID = ROWS//2
CASES = {"default": ("", 1), "step of 2.3.0": ("stressJumpVelocity 1;\n", 1), "2 processors": ("", 2)}
SHORT = END/5   # the run on 2 processors stops here


def make(case, rules, procs):
    for d in ("0", "constant", "system"):
        os.makedirs(f"{case}/{d}")
    w, y = 2*H, ROWS*H
    write(f"{case}/system/blockMeshDict", head("dictionary", "blockMeshDict") + f"""scale 1;
vertices ((0 0 0) ({w} 0 0) ({w} {y} 0) (0 {y} 0) (0 0 {H}) ({w} 0 {H}) ({w} {y} {H}) (0 {y} {H}));
blocks (hex (0 1 2 3 4 5 6 7) (2 {ROWS} 1) simpleGrading (1 1 1));
boundary (
left {{ type cyclic; neighbourPatch right; faces ((0 4 7 3)); }}
right {{ type cyclic; neighbourPatch left; faces ((1 2 6 5)); }}
bottom {{ type patch; faces ((0 1 5 4)); }}
top {{ type patch; faces ((3 7 6 2)); }}
frontAndBack {{ type empty; faces ((0 3 2 1) (4 5 6 7)); }} );
""")
    write(f"{case}/system/controlDict", head("dictionary", "controlDict") + f"""application celFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {END if procs == 1 else SHORT}; deltaT 1e-6;
writeControl adjustableRunTime; writeInterval {END/10}; writeFormat ascii; writePrecision 17;
timePrecision 8; runTimeModifiable false; maxCo 0.4; damping 0;
""")
    none = ("ddt", "grad", "div", "laplacian", "interpolation", "snGrad")
    write(f"{case}/system/fvSchemes", head("dictionary", "fvSchemes")
          + "".join(f"{s}Schemes {{ default none; }}\n" for s in none))
    write(f"{case}/system/fvSolution", head("dictionary", "fvSolution"))
    # split across the layer, so that the band lies beside the cut between the processors
    write(f"{case}/system/decomposeParDict", head("dictionary", "decomposeParDict")
          + f"numberOfSubdomains {procs}; method simple; simpleCoeffs {{ n (1 {procs} 1); }}\n")
    write(f"{case}/constant/g", head("uniformDimensionedVectorField", "g", "[0 1 -2 0 0 0 0]") + "value (0 0 0);\n")
    write(f"{case}/constant/materialProperties", head("dictionary", "materialProperties")
          + "rho 1200;\nfreeSurface no;\ntype druckerPrager;\nfit plane_strain;\nE 2e6;\nnu 0.3;\nphi 25;\npsi 0;\n"
            f"c {COHESION};\ncohesionCurve ((0 1) (0.1 {SOFT}));\nyieldShearJump no;\n{rules}")
    sides = ' "(left|right)" { type cyclic; } frontAndBack { type empty; } }\n'
    write(f"{case}/0/U", head("volVectorField", "U", "[0 1 -1 0 0 0 0]") + "internalField uniform (0 0 0);\nboundaryField {"
          f" bottom {{ type fixedValue; value uniform (0 0 0); }} top {{ type fixedValue; value uniform ({SPEED} 0 0); }}{sides}")
    free = 'boundaryField { "(bottom|top)" { type zeroGradient; }' + sides
    write(f"{case}/0/sigma", head("volSymmTensorField", "sigma", "[1 -1 -2 0 0 0 0]")
          + f"internalField uniform (-{PRESSURE} 0 0 -{PRESSURE} 0 -{PRESSURE});\n{free}")
    write(f"{case}/0/epsPEq", head("volScalarField", "epsPEq", "[0 0 0 0 0 0 0]")
          + f"internalField nonuniform List<scalar> {2*ROWS}\n(\n"
          + "\n".join("0.1" if j == MID else "0" for j in range(ROWS) for _ in range(2)) + f"\n);\n{free}")


def run(case, procs):
    solve = (
        "decomposePar > log.dec 2>&1 && mpirun --allow-run-as-root --oversubscribe --mca mpi_yield_when_idle 1 -n 2 celFoam -parallel > log 2>&1"
        " && reconstructPar > log.rec 2>&1"
        if procs > 1
        else "celFoam > log 2>&1"
    )
    return subprocess.run(["bash", "-c", f"blockMesh > log.mesh 2>&1 && {solve}"], cwd=case).returncode


def rows(case, time, name, width, k):
    v = numbers(f"{case}/{time}/{name}", width)
    return [v[2*j][k] for j in range(ROWS)]


def main():
    todo = []
    for i, (name, (rules, procs)) in enumerate(CASES.items()):
        case = os.path.join(sys.argv[1], f"band{i}")
        make(case, rules, procs)
        todo.append((case, procs))
    with concurrent.futures.ThreadPoolExecutor() as pool:
        if any(pool.map(lambda c: run(*c), todo)):
            sys.exit(f"FAIL: a run stopped, see {sys.argv[1]}")
    ok = True

    def report(good, text):
        nonlocal ok
        ok = ok and good
        print(f"{'PASS' if good else 'FAIL'}  {text}")

    def times(case):
        return sorted((t for t in os.listdir(case) if re.fullmatch(r"[0-9.]+", t)), key=float)

    for name, (case, procs) in zip(CASES, todo):
        if procs > 1:
            t = times(case)[-1]
            one, two = (rows(c, t, "sigma", 6, 1) for c in (todo[0][0], case))
            d = max(abs(a - b) for a, b in zip(one, two))/max(one)
            report(d < 1e-10, f"{procs} processors as one, t = {t} s: largest difference {d:.1e} (1e-10)")
            continue
        half, end = times(case)[5], times(case)[-1]
        tau = {t: rows(case, t, "sigma", 6, 1) for t in (half, end)}
        plastic = rows(case, end, "epsPEq", 1, 0)
        soft = tau[end][MID]
        # rows beside the band, and the blocks from the third row on
        beside = max(abs(tau[end][MID + s]/soft - 1) for s in (-2, -1, 1, 2))
        block = [tau[end][j] for j in range(ROWS) if abs(j - MID) > 2]
        wiggle = {t: max(abs(a - b) for a, b in zip(tau[t], tau[t][1:])) for t in tau}
        report(beside < 0.1, f"{name}: the two rows on each side of the band within {100*beside:.1f} % of its strength (10 %)")
        report(max(block) - min(block) < 0.02*soft and abs(sum(block)/len(block)/soft - 1) < 0.05,
               f"{name}: the blocks carry it evenly: {min(block):.0f} to {max(block):.0f} Pa, band {soft:.0f} Pa (2 and 5 %)")
        report(wiggle[end] < 1.05*wiggle[half] + 1e-3*soft,
               f"{name}: no growth: largest step between rows {wiggle[half]:.1f} Pa at half time, {wiggle[end]:.1f} Pa at the end")
        slip = SPEED*END/H/3**0.5   # equivalent plastic strain of the row that takes all of the motion
        report(abs((plastic[MID] - 0.1)/slip - 1) < 0.05 and max(plastic[MID - 1], plastic[MID + 1]) < 0.02*slip,
               f"{name}: the band stays one row wide: plastic strain {plastic[MID] - 0.1:.2f} (all of the motion: {slip:.2f}), "
               f"beside it {max(plastic[MID - 1], plastic[MID + 1]):.3f}")
    if not ok:
        sys.exit("slip_band: FAILED")
    print("slip_band: ALL PASS")


if __name__ == "__main__":
    main()

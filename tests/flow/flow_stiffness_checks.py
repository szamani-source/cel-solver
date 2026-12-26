# Author: Sia Zamani, first version 2026-12-23, celFoam 2.3.0 of 2026-12-26
"""Decision 0160: slow Drucker-Prager flow must hardly depend on the elastic stiffness.

Plane wedge hopper of Ngo et al. (2027, Fig. 32: 30 degrees, 50 mm half outlet, 25 mm
slice, mesh-patch walls), coarse mesh, gravity on in 0.1 s, outlet opened at 0.3 s.
Steady rate at two moduli, with yieldShearJump no, slowFlowJump yes and linearWalls yes;
a control with the default face solver must show the defect (the rate falls with E).

argv: work directory
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, "..", d) for d in ("hopper", "void")]
os.environ["CEL_DP_FIT"] = "plane_strain"
os.environ["CEL_HOPPER_RULES"] = "shearCap yes;\nspreadLayers yes;\nnormalCap yes;\nfullBlend yes;\n"
import hopper_case as hc  # noqa: E402  (adds the path of cases)
import void_checks as vc  # noqa: E402
import cases as cs  # noqa: E402

B, D, FILL, H, Z = 0.3, 0.05, 0.59, 0.70, 0.025    # half widths, fill, height, slice [m]
HT = (B - D)/math.tan(math.radians(30))            # height of the inclined wall [m]
N, H0, H1 = 8, 0.0075, 0.043                       # cells across, cell heights [m]
T_OPEN, T_END = 0.3, 0.6
WINDOW = (0.5, 0.59)                               # steady rate [s]
SLOW = "yieldShearJump no;\nslowFlowJump yes;\nlinearWalls yes;\n"
# Rate at 10.674 MPa over rate at 1 MPa. This coarse mesh keeps part of the damping
# (0.75 measured; 0.90 on the 780-cell mesh of the paper comparison, decision 0160)
RATIO_MIN = 0.70
RATIO_OLD_MAX = 0.50      # the same with the default face solver (control, 0.37 measured)


def rate(work, name, e_mod, extra):
    """Mass flow of the slice [kg/s] in WINDOW."""
    check = dict(tEnd=T_END, maxCo=0.4, writeTimes=[T_END], tOpen=T_OPEN,
                 fill=[-1.0, -1.0, 1.0, FILL], U0=[0.0, 0.0, 0.0])
    mat = hc.material(dict(hc.COUTO, phi=31.63, psi=2.90, E=e_mod), "dp")
    p = vc.make_case(os.path.join(work, name), 1, 1, mat, check)
    rows = round(HT*math.log(H1/H0)/(H1 - H0))
    top = max(1, round((H - HT)/H1))
    points = [(0, 0), (D, 0), (B, HT), (0, HT), (B, H), (0, H)]
    verts = "\n".join(f"({x!r} {y!r} {z!r})" for z in (0.0, Z) for x, y in points)
    cs.write(f"{p}/system/blockMeshDict", cs.HEADER.format(cls="dictionary", obj="blockMeshDict") + f"""
scale 1;
vertices ({verts});
blocks
(
    hex (0 1 2 3 6 7 8 9) ({N} {rows} 1) simpleGrading (1 {H1/H0!r} 1)
    hex (3 2 4 5 9 8 10 11) ({N} {top} 1) simpleGrading (1 1 1)
);
boundary
(
    outlet {{ type patch; faces ((0 1 7 6)); }}
    hopperWall {{ type patch; faces ((1 2 8 7)); }}
    right {{ type patch; faces ((2 4 10 8)); }}
    left {{ type patch; faces ((0 6 9 3) (3 9 11 5)); }}
    top {{ type patch; faces ((5 11 10 4)); }}
    frontAndBack {{ type empty; faces ((0 3 2 1) (3 5 4 2) (6 7 8 9) (9 8 10 11)); }}
);
""")
    path = f"{p}/constant/materialProperties"
    text = open(path).read()
    text = text[:text.index("walls\n{")].replace(f"rho {vc.RHO};", "rho 856.0;")
    dw = math.degrees(math.atan(0.2))
    text += f"""walls
{{
    right {{ friction {dw!r}; }}
    hopperWall {{ friction {dw!r}; }}
    left {{ friction 0; }}
    top {{ friction 0; }}
}}
outlets
{{
    outlet {{ friction {dw!r}; openTime {T_OPEN!r}; }}
}}
{extra}"""
    open(path, "w").write(text)
    with open(f"{p}/system/controlDict", "a") as f:
        f.write("gravityRamp 0.1;\ndamping 100;\n")
    vc.run(p, 1)
    data = [[float(v) for v in line.split()[1:3]]
            for line in open(f"{p}/history.dat").readlines()[1:]]
    mass = [min(data, key=lambda r: abs(r[0] - t))[1] for t in WINDOW]
    return (mass[0] - mass[1])/(WINDOW[1] - WINDOW[0])


def main():
    work = os.path.abspath(sys.argv[1])
    ok = True
    for label, extra in (("corrected", SLOW), ("default", "")):
        soft = rate(work, f"{label}_1MPa", 1e6, extra)
        stiff = rate(work, f"{label}_10MPa", 10.674e6, extra)
        ratio = stiff/soft
        if extra:
            good, limit = ratio >= RATIO_MIN and ratio <= 1/RATIO_MIN, f">= {RATIO_MIN}"
        else:
            good, limit = ratio <= RATIO_OLD_MAX, f"<= {RATIO_OLD_MAX} (control)"
        ok &= good
        print(f"{'OK  ' if good else 'FAIL'} {label}: {soft:.3f} kg/s at 1 MPa, "
              f"{stiff:.3f} at 10.674 MPa, ratio {ratio:.3f} ({limit})")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

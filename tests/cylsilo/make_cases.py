#!/usr/bin/env python3
# Author: Sia Zamani, first version 2026-11-30, celFoam 2.3.0 of 2026-12-26
"""Writes the three cylindricalSilo tutorial cases (WP CS.1, decision 0146).

    python3 tests/cylsilo/make_cases.py

One small cylindrical silo with a flat floor and a central outlet, on the
axisymmetric wedge, in the three tutorial categories:

    tutorials/solid/cylindricalSilo              dry sand
    tutorials/solidFluid/cylindricalSilo         the same sand with air in its pores
    tutorials/solidFluidThermal/cylindricalSilo  the same, hot (150 C), gas properties
                                                 following the temperature

The three cases share the mesh, the material and the run; each adds one
dictionary to the one before. Edit this script, not the generated files, then
rerun it.
"""
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TUT = os.path.join(os.path.dirname(os.path.dirname(HERE)), "tutorials")

# Geometry [m]
R = 0.10          # silo radius (diameter 0.2 m)
H_FILL = 0.50     # fill height above the floor
H_MESH = 0.60     # mesh top (0.1 m of headroom above the fill)
R_OUT = 0.03      # outlet radius (diameter 60 mm, 15 grains)
THETA = 2.5       # wedge half angle [deg]
Y_FINE = 0.10     # height of the fine rows above the floor

# Material: the wheat of the validated Couto silo (Sia, 2026-11-30: "match the same
# properties as that case"; tests/hopper/hopper_case.py COUTO, decisions 0100, 0102)
RHO_B = 856.0     # bulk density [kg/m^3]
RHO_P = 1380.0    # kernel density [kg/m^3] (rhoS of the Couto mu(I)): porosity 0.38
D_GRAIN = 0.004   # 4 mm
PHI, PSI, NU, E = 30.17, 1.0, 0.3, 10.674e6
WALL_FRICTION = math.degrees(math.atan(0.20))   # wall friction coefficient 0.20 (11.3 deg)
T_OPEN = 0.4      # outlet opens [s]
T_END = 1.4

# Mesh levels: (outlet columns, outer columns, outer wall-to-centre cell ratio,
#               fine row height, top row height[, height of the fine rows])
# xfine (CS.2, Sia 2026-12-01 "Do the cylindrical validation"): 30 cells across the
# outlet radius, as the Couto flat silo that matched Beverloo had 36; 1 mm rows to
# 0.06 m, growing to 6 mm at the top (aspect ratio at most 6 over the axis).
LEVELS = {
    "coarse": (6, 16, 0.5, 0.005, 0.010),
    "fine": (12, 32, 0.5, 0.0025, 0.005),
    "xfine": (30, 43, 2.5, 0.001, 0.006, 0.06),
}

HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | celFoam: explicit CEL on OpenFOAM
   \\\\    /   O peration     | tutorial cylindricalSilo
    \\\\  /    A nd           |
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    version     2.0;
    format      ascii;
    class       {cls};
    object      {obj};
}}
"""
END = "\n// ************************************************************************* //\n"


def write(path, cls, obj, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEADER.format(cls=cls, obj=obj) + body.rstrip() + "\n" + END)


def rows(level):
    """Rows: uniform fine rows up to Y_FINE, then growing to the top size."""
    _, _, _, hf, ht, *yf = LEVELS[level]
    yf = yf[0] if yf else Y_FINE
    n1 = int(round(yf / hf))
    L2 = H_MESH - yf
    # geometric growth from hf to ht over L2: n2 cells, expansion ht/hf
    hm = (ht - hf) / math.log(ht / hf)       # mean cell of a geometric ramp
    n2 = int(round(L2 / hm))
    return n1, n2, ht / hf


def block_mesh(level):
    n0, n1, wr, hf, ht, *yf = LEVELS[level]
    yf = yf[0] if yf else Y_FINE
    ny1, ny2, gy2 = rows(level)
    t = math.radians(THETA)
    co, si = math.cos(t), math.sin(t)

    def P(r, y, s):
        return f"({r * co:.10g} {y:.10g} {s * r * si:.10g})"
    v = [P(0, 0, 0), P(R_OUT, 0, -1), P(R_OUT, H_MESH, -1), P(0, H_MESH, 0),
         P(R_OUT, 0, 1), P(R_OUT, H_MESH, 1),
         P(R, 0, -1), P(R, H_MESH, -1), P(R, 0, 1), P(R, H_MESH, 1)]
    fy = yf / H_MESH
    gy = f"(({fy:.6g} {ny1} 1) ({1 - fy:.6g} {ny2} {gy2:.6g}))"
    body = f"""// Flat-bottomed cylindrical silo on a {2 * THETA} deg wedge ({level} mesh).
// Radius {R} m, mesh {H_MESH} m tall, outlet radius {R_OUT} m at the centre of
// the floor. Two blocks: the axis block (prisms at the axis) over the outlet
// and the outer block out to the wall (outer columns
// wall (last/first cell {wr}). Rows {hf * 1000:g} mm up to {yf} m, then
// growing to {ht * 1000:g} mm at the top. The mesh is body fitted: the wall,
// the floor and the outlet are mesh boundaries.

scale 1;                        // the vertices are in metres

// Corner points: the axis, then the points of the two sides of the wedge
vertices
(
""" + "\n".join("    " + x for x in v) + f"""
);

// The flow through the outlet depends on the columns over it: {n0} here (README)
blocks
(
    hex (0 1 2 3 0 4 5 3) ({n0} {ny1 + ny2} 1) simpleGrading (1 {gy} 1)
    hex (1 6 7 2 4 8 9 5) ({n1} {ny1 + ny2} 1) simpleGrading ({wr} {gy} 1)
);

// Names of the mesh sides; walls and outlet are set under these names in
// constant/materialProperties. wedge: axisymmetric, one cell around
boundary
(
    outlet  {{ type patch; faces ((0 1 4 0)); }}           // r < {R_OUT}
    bottom  {{ type wall;  faces ((1 6 8 4)); }}           // the floor
    wall    {{ type wall;  faces ((6 7 9 8)); }}           // the silo wall
    top     {{ type patch; faces ((3 5 2 3) (2 5 9 7)); }} // open top
    front   {{ type wedge; faces ((0 3 2 1) (1 2 7 6)); }}
    back    {{ type wedge; faces ((0 4 5 3) (4 8 9 5)); }}
    axis    {{ type empty; faces ((0 3 3 0)); }}           // collapsed: no faces
);
"""
    return body


HEAD = {
    "alpha": "Material volume fraction: 0 void, 1 full",
    "rho": "Cell density [kg/m^3]: alpha times the bulk density of the material",
    "p": "0 is the ambient pressure p0 of constant/gasProperties",
    "T": "Used by grains and pore gas alike (model equilibrium)",
}
START = {"alpha": "void; Allrun fills it (setFields)", "rho": "as alpha",
         "p": "at ambient pressure", "T": "start temperature of the empty cells"}
SIDES = {
    "alpha": "What walls and the outlet do is set in constant/materialProperties, not here",
    "rho": "What walls and the outlet do is set in constant/materialProperties, not here",
    "p": "fixedValue 0: open to the atmosphere; zeroGradient: no gas passes",
    "T": "zeroGradient: insulated, or heated as walls { } in constant/thermalProperties says",
}


def field(name, dims, extra=""):
    b = f"""// {HEAD[name]}
dimensions      {dims};

internalField   uniform 0;      // {START[name]}

// {SIDES[name]}
boundaryField
{{
    ".*"
    {{
        type    zeroGradient;
    }}
{extra}    front
    {{
        type    wedge;
    }}
    back
    {{
        type    wedge;
    }}
    axis
    {{
        type    empty;
    }}
}}
"""
    return b


def material(mode):
    return f"""// Wheat, the material of the validated Couto silo (tutorial solid/coutoHopper,
// decisions 0100 and 0102; Couto et al. 2013): bulk density 856 kg/m^3, friction
// angle 30.17 deg, dilation 1 deg, E 10.674 MPa, nu 0.3, wall friction coefficient
// 0.20 (11.3 deg). Decision 0146.

rho          {RHO_B};     // bulk density as placed, grains and pores [kg/m^3]
freeSurface  yes;       // material plus void
type         mohrCoulomb;   // phi is the friction angle of the data sheet
E            {E!r};    // Young's modulus [Pa]; sets the time step
nu           {NU};       // Poisson's ratio; 0.3 gives the at-rest stress ratio K = 0.43
phi          {PHI!r};     // friction angle [deg]
c            0;         // cohesion [Pa]
psi          {PSI:g};         // dilation angle [deg]; a large one slows a discharge (0109)
sigmaT       0;         // tensile strength [Pa]
// Rule set: the T0 rules without the nonlocal term (decision 0144), with the
// Couto wheat mu(I) (decision 0102; Jop et al. 2006 form, as Staron et al. 2013
// for silo discharge) and flowImpedance. Fine mesh: 16 % above Beverloo, against
// 36 % with constant friction (remove mu2, I0, d, rhoS, flowImpedance), decision 0146.
mu2          0.8412;    // friction coefficient in fast flow; at rest it is tan(phi)
I0           0.279;     // inertial number at half of that rise
d            0.004;     // grain diameter [m]
rhoS         1380;      // kernel density [kg/m^3]
flowImpedance yes;      // flowing faces resist with the mu(I) viscosity, not with E (0040)
shearCap     yes;       // a face carries at most the yield shear stress, then it slips (0023)
spreadLayers yes;       // a partly filled top cell spreads along the surface (0024)
normalCap    yes;       // the same limit for the normal stress jump (0035)
fullBlend    yes;       // smooth change from full to partly filled cells (0049)
// void range over which fullBlend acts; (0.02 0.2) keeps loosened cells second order (0160)
fullBlendVoid (0.02 0.2);
// The next two lines take the elastic damping out of the flow. With it the discharge of stiff
// grains falls with E, down to half in a round silo (0185)
yieldShearJump no;      // no elastic shear damping between flowing cells (0137)
slowFlowJump yes;       // normal damping scaled down to the flow speed (0138)

// Mesh sides that act as walls; friction is an angle [deg], not the coefficient
walls
{{
    wall   {{ friction {WALL_FRICTION:.4f}; }}   // wall friction angle [deg], atan 0.20
    bottom {{ friction {WALL_FRICTION:.4f}; }}
    top    {{ friction 0; }}
}}
// A wall until openTime [s], then material leaves freely and the damping stops
outlets
{{
    outlet {{ friction {WALL_FRICTION:.4f}; openTime {T_OPEN:g}; }}   // closed (a wall) until {T_OPEN:g} s
}}
"""


GAS = f"""model    poreGas;       // pore pressure: Darcy-Forchheimer gas through the grains,
                        // the void at p0 (WP F.2 to F.4)
rhoP     {RHO_P};        // kernel density [kg/m^3]: gas fraction 1 - rho/rhoP = 0.38
d        {D_GRAIN};         // grain diameter [m]: the permeability (Ergun)
T        293.15;        // gas temperature [K] (20 C)
p0       101325.0;      // ambient pressure [Pa]; the field p is the gauge pressure
drag     ergunWenYu;    // drag law
coupled  yes;           // two-way: sigma is the effective stress
"""

T_HOT = 343.15     # 70 C: hot-air grain drying temperature
C_WHEAT = 1620.0   # [J/(kg K)] hard red spring wheat at 11.7 % w.b. (Viravanichai 1971, Table 5.3)
K_WHEAT = 0.16     # [W/(m K)] bulk wheat (Tavman and Tavman 1998: 0.159 to 0.201)

THERMAL = f"""model          equilibrium;      // one temperature per cell, grains and pore gas
c              {C_WHEAT:g};             // wheat [J/(kg K)] (Viravanichai 1971, 11.7 % w.b.)
conductivity   constant;         // the bed conducts with k
k              {K_WHEAT:g};             // bulk wheat [W/(m K)] (Tavman and Tavman 1998)
variableGas    yes;              // gas density, viscosity and conductivity at the
                                 // local temperature (ideal gas, Sutherland; T.7)
limiter        MC;               // keeps smooth profiles smooth
voidT          293.15;           // written in empty cells [K]
// Heat through walls: h [W/(m^2 K)] and outside temperature Tinf [K]
walls
{{
    wall {{ h 10; Tinf 293.15; }}  // free convection to 20 C outside
}}
"""


def control():
    wt = 0.05
    return f"""application     celFoam;        // the solver
startFrom       latestTime;     // a stopped run continues from its last write
startTime       0;              // [s]
stopAt          endTime;        // run until endTime
endTime         {T_END:g};      // [s] of simulated time
deltaT          1e-6;           // only a start value: celFoam sets the stable step itself
writeControl    adjustableRunTime;  // steps are shortened to land on each write time
writeInterval   {wt:g};         // [s] between writes; every write is a restart point
purgeWrite      0;              // keep all writes
writeFormat     ascii;          // readable; binary is smaller and restarts exactly
writePrecision  17;     // 17 digits: a restart matches the continuous run
timeFormat      general;        // form of the time folder names
timePrecision   8;              // digits in the time folder names
runTimeModifiable false;        // do not read this file again during the run
maxCo           0.4;            // fraction of the stable step; tested up to 0.4 (0018)
gravityRamp     0.1;    // gravity ramps in over 0.1 s
damping         100;    // velocity damping [1/s] while the outlet is closed
"""


SET_FIELDS = f"""// Fill to {H_FILL} m with the bulk density, void above.
defaultFieldValues
(
    volScalarFieldValue alpha 0
    volScalarFieldValue rho 0
);
// Cells whose centre lies in the box are filled
regions
(
    boxToCell
    {{
        box (-1 -1 -1) (1 {H_FILL} 1);
        fieldValues
        (
            volScalarFieldValue alpha 1
            volScalarFieldValue rho {RHO_B}
        );
    }}
);
"""

UNUSED = """// OpenFOAM needs this file to start; the solid step has its own scheme and does not use it
"""
SCHEMES = UNUSED + """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default none; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
"""


def make(mode):
    d = os.path.join(TUT, {"solid": "solid", "gas": "solidFluid", "thermal": "solidFluidThermal"}[mode],
                     "cylindricalSilo")
    write(f"{d}/system/blockMeshDict", "dictionary", "blockMeshDict", block_mesh("coarse"))
    write(f"{d}/system/blockMeshDict.fine", "dictionary", "blockMeshDict", block_mesh("fine"))
    write(f"{d}/system/blockMeshDict.xfine", "dictionary", "blockMeshDict", block_mesh("xfine"))
    write(f"{d}/system/controlDict", "dictionary", "controlDict", control())
    write(f"{d}/system/fvSchemes", "dictionary", "fvSchemes", SCHEMES)
    write(f"{d}/system/fvSolution", "dictionary", "fvSolution", UNUSED)
    write(f"{d}/system/decomposeParDict", "dictionary", "decomposeParDict",
          "// Parts of the mesh, one per processor; ./Allrun sets the number\n"
          "numberOfSubdomains 4;\nmethod simple;                  // straight cuts\n"
          "coeffs { n (1 4 1); }   // horizontal slabs\n")
    sf = SET_FIELDS
    if mode == "thermal":
        sf = sf.replace("volScalarFieldValue rho 0\n", "volScalarFieldValue rho 0\n    volScalarFieldValue T 293.15\n") \
               .replace(f"volScalarFieldValue rho {RHO_B}\n", f"volScalarFieldValue rho {RHO_B}\n            volScalarFieldValue T {T_HOT}\n")
        sf = sf.replace("// Fill to", "// Hot wheat (70 C) filled to")
    write(f"{d}/system/setFieldsDict", "dictionary", "setFieldsDict", sf)
    write(f"{d}/constant/g", "uniformDimensionedVectorField", "g",
          "// Gravity [m/s^2]; the free-surface rules take \"up\" from its direction\n"
          "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);              // y is up\n")
    write(f"{d}/constant/materialProperties", "dictionary", "materialProperties", material(mode))
    write(f"{d}/0.orig/alpha", "volScalarField", "alpha", field("alpha", "[0 0 0 0 0 0 0]"))
    write(f"{d}/0.orig/rho", "volScalarField", "rho", field("rho", "[1 -3 0 0 0 0 0]"))
    if mode in ("gas", "thermal"):
        write(f"{d}/constant/gasProperties", "dictionary", "gasProperties", GAS)
        atm = "".join(f"    {p}\n    {{\n        type    fixedValue;   // atmosphere\n"
                      f"        value   uniform 0;\n    }}\n" for p in ("top", "outlet"))
        write(f"{d}/0.orig/p", "volScalarField", "p",
              "// Gauge pressure of the pore gas [Pa]; walls carry no gas (zeroGradient)\n"
              + field("p", "[1 -1 -2 0 0 0 0]", atm))
    if mode == "thermal":
        write(f"{d}/constant/thermalProperties", "dictionary", "thermalProperties", THERMAL)
        t = field("T", "[0 0 0 1 0 0 0]").replace("uniform 0", "uniform 293.15")
        write(f"{d}/0.orig/T", "volScalarField", "T",
              "// Temperature [K]: setFields puts 343.15 (70 C) in the wheat. The wall is\n"
              "// convective (thermalProperties walls); floor and outlet edge adiabatic.\n" + t)
    return d


if __name__ == "__main__":
    for m in ("solid", "gas", "thermal"):
        print(make(m))
    for lv in LEVELS:
        n0, n1, *_ = LEVELS[lv]
        a, b, _ = rows(lv)
        print(lv, "cells", (n0 + n1) * (a + b))

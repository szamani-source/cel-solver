# Author: Sia Zamani, first version 2026-12-25, celFoam 2.4.0 of 2026-12-31
"""One short explanation for every entry of a celFoam case (WP TU.5).

The setup tool writes these comments into the dictionaries it makes, and the
tutorials carry the same words, so that a case explains itself to a reader who
has only the files. The full reference is docs/manual/case-setup.html; what we
learned about choosing the values is in tutorials/LESSONS.md. The number after
"decision" is the note in docs/decisions/ that gives the reason.
"""

import glob
import os
import re

WIDTH = 100         # a comment that would make the line longer goes above it
COLUMN = 32         # trailing comments start here where they can

MATERIAL = {
    "rho": "bulk density as placed, grains and pores [kg/m^3]",
    "freeSurface": "cells hold material plus void (field alpha); needed for outlets and inlets",
    "type": {
        "mohrCoulomb": "phi is the friction angle of the data sheet",
        "druckerPrager": "smooth cone instead of the Mohr-Coulomb hexagon; see fit",
        "linearElastic": "no yielding: for beds at rest and for checks",
        "vonMises": "metals and undrained clay",
        "*": "material model",
    },
    "E": "Young's modulus [Pa]; sets the time step: 10 times softer runs 3 times faster",
    "nu": "Poisson's ratio; 0.3 gives the at-rest stress ratio K = 0.43",
    "phi": "internal friction angle [deg]",
    "c": "cohesion [Pa]; with 0 the material separates instead of pulling",
    "psi": "dilation angle [deg]; keep it at 0 to 1, a large one slows a discharge (0109)",
    "sigmaT": "tensile strength [Pa]; 0: no tension at all",
    "sigma_y": "yield stress [Pa]",
    "H": "linear hardening modulus [Pa]",
    "fit": "cone matched to Mohr-Coulomb in plane strain; compression halves a discharge (0105)",
    "cohesionCurve": "strength over plastic strain: pairs (strain, factor on c) (0159)",
    "mu2": "mu(I) law: friction coefficient in fast flow; at rest it is tan(phi) (0037)",
    "I0": "mu(I) law: inertial number at half of that rise; 0.279 for glass beads",
    "d": "grain diameter [m]: mu(I) law and gas drag",
    "rhoS": "density of a grain, not of the bulk [kg/m^3]",
    "muIAlpha": "Barker-Gray regularisation of the mu(I) law",
    "nonlocalA": "nonlocal friction; leaves a notch in silo wall stresses (0144)",
    "capLambda": "compaction cap: modified compression index of the loose packing (0113)",
    "capP0": "pressure at which the cap starts [Pa]",
    "shearCap": "a face carries at most the yield shear stress, then it slips (0023)",
    "normalCap": "the normal stress jump at a face is limited at yield; without it stiff grains "
                 "flow slowly (0035)",
    "looseFall": "thin falling streams spread over their cells and land without their void (0173)",
    "spreadLayers": "a partly filled top cell spreads along the surface: no staircase (0024)",
    "flowImpedance": "flowing faces resist with the mu(I) viscosity, not with E (0040); needs mu2",
    "fullBlend": "nearly full cells change smoothly to partly filled ones: no speed spikes (0049)",
    "fullBlendVoid": "void range over which fullBlend acts; (0.02 0.2) keeps loosened cells second "
                     "order (0160)",
    "voidPlasticFlow": "plastic expansion of a partly filled cell goes into its void (0095)",
    "yieldShearJump": {
        "no": "no elastic shear damping between flowing cells (0137)",
        "*": "elastic shear damping acts between flowing cells too; no removes it (0137)",
    },
    "slowFlowJump": "normal damping scaled down to the flow speed (0138); needs yieldShearJump no",
    "slowFlowMin": "smallest factor of slowFlowJump",
    "loosening": "the material may get this much less dense before it opens a gap: calmer hopper (0236)",
    "linearWalls": "speed and stress on straight lines up to inclined walls (0158)",
    "wallLines": "stress of the cells at an STL wall on a straight line (0167)",
    "wallPatchExtrapolation": "stress at a mesh side wall extrapolated from the cell (0061, 0203)",
    "stressExchange": "evens out stress that alternates between cell columns (0168)",
    "wallCornerFaces": "two wall faces in a cell at a sharp inward corner (0143, 0170)",
    "faceStatePosition": "face values taken where the face lies: graded meshes (0155)",
    "stressJumpVelocity": "share of the acoustic velocity correction that enters the strain (0158, 0206)",
    "stressJumpTime": "memory of that correction, in cell crossing times (0163)",
    "stressJumpAcross": "cut the lasting part of that correction across the faces too (0206)",
    "stressJumpShare": "how much of it stays where material flows, against the speed difference of the cells (0206)",
    "stressJumpCatchUp": "while a bed settles a steady stress step is known up to 1 + this times faster (0228)",
    "quietSpeed": "slower than this times sqrt(g h) counts as rest: only a zigzag of the stress is smoothed (0227)",
    "nodalStrain": "strain from velocities at the mesh points, experimental (0156)",
    "lagrangeScheme": "cellCentred is the validated scheme (0156)",
    "overfillStress": "an overfilled cell pushes the excess out: fluidised dam break, not for a silo (0133)",
    "walls": "Mesh sides that act as walls. friction is the angle [deg] between material and wall, not the\n"
             "coefficient: 11.31 deg is a coefficient of 0.2; 0 is a smooth wall",
    "outlets": "Openings. An outlet is a wall with this friction angle [deg] until openTime [s]; then material\n"
               "leaves freely and the settling damping stops",
    "inlets": "Feed. Material enters at speed [m/s] from startTime [s] with this density [kg/m^3] and normal\n"
              "pressure [Pa]; friction [deg] acts between the feed and the pipe wall. With maxPressure [Pa]\n"
              "it takes in less where the material has backed up, and the pressure there stays at that limit\n"
              "(0172, 0208)",
    "loads": "Pressure [Pa] on a side of the material from startTime [s]",
}

CONTROL = {
    "application": "the solver",
    "startFrom": {
        "startTime": "a new run; latestTime continues from the last write",
        "latestTime": "a stopped run continues from its last write",
        "*": "where to start",
    },
    "startTime": "[s]",
    "stopAt": "run until endTime",
    "endTime": "[s] of simulated time",
    "deltaT": "only a start value: celFoam sets the stable step itself",
    "writeControl": {
        "adjustableRunTime": "steps are shortened to land on each write time",
        "timeStep": "count steps, not seconds",
        "*": "how writeInterval counts",
    },
    "writeInterval": "[s] between writes; every write is a restart point",
    "purgeWrite": "keep all writes",
    "writeFormat": {
        "ascii": "readable; binary is smaller and restarts exactly",
        "binary": "restarts exactly",
        "*": "format of the fields",
    },
    "writePrecision": {
        "17": "digits; 17 make a restart repeat the run bit for bit (0081)",
        "*": "digits; a restart then differs in the last ones, 17 repeats the run (0081)",
    },
    "writeCompression": {"no": "fields are not gzipped", "*": "gzip the fields"},
    "timeFormat": "form of the time folder names",
    "timePrecision": "digits in the time folder names",
    "runTimeModifiable": "do not read this file again during the run",
    "maxCo": "fraction of the stable step; tested up to 0.4 (0018)",
    "gravityRamp": "[s] over which gravity grows: no shock in the fill (0020)",
    "damping": {
        "0": "no velocity damping",
        "*": "velocity damping [1/s]; ends by itself when the first outlet opens (0020)",
    },
    "dampingStart": "[s] damping starts here: later when the silo is filled from the top (0108)",
    "dampingEnd": "[s] damping stops here: a lab test settles under its load, then shears freely (0220)",
    "secondOrder": "no is for tests",
    "solveMomentum": "no holds the velocity fixed, for tests",
}

GAS = {
    "model": {
        "poreGas": "air in the pores; the void stays at p0 (0127, 0129)",
        "gasFlow": "air in the pores and its own flow in the void (0131)",
        "*": "none switches the gas off",
    },
    "rhoP": "density of a grain [kg/m^3]; gas fraction = 1 - rho/rhoP",
    "d": "grain diameter [m]; the permeability grows with its square",
    "T": "gas temperature [K]",
    "p0": "ambient pressure [Pa]; the field p is the gauge pressure",
    "drag": "Ergun in packed beds, Wen and Yu in dilute ones; used in all our tests (0132)",
    "coupled": {
        "yes": "the gas pushes the grains and they squeeze the gas (0128)",
        "no": "the gas sees a rigid bed and does not push it",
    },
    "pTolerance": "error left in the gas pressure [Pa]; 1e-4 is enough for silos (0141)",
    "alphaVoid": "cells with less material than this are void for the gas",
    "diffusivity": "pore pressure carried with the grains and diffusing [m^2/s] (0133)",
    "frictionOnly": "the pore pressure only lowers the friction (0133)",
    "liftCheck": "warns when the gas carries the bed: outside the valid range (0135)",
    "nOuter": "most pressure iterations per step",
    "poreInertia": "the gas in the pores has momentum too (0132)",
    "inflow": "Sides that blow gas in, superficial speed [m/s]; field p has fixedGradient there",
}

THERMAL = {
    "model": {
        "equilibrium": "one temperature per cell for grains and gas (0136)",
        "twoTemperature": "grains (T) and gas (Tg) exchange heat; needs the gas (0136)",
        "*": "none switches temperature off",
    },
    "c": "specific heat of the grains [J/(kg K)]",
    "conductivity": {
        "constant": "the bed conducts with k",
        "zehnerSchlunder": "from the packing of each cell (field kBed)",
    },
    "k": "conductivity of the bed, grains and gas together [W/(m K)]",
    "kParticle": "conductivity of the grain material [W/(m K)]",
    "kGas": "conductivity of the gas [W/(m K)]",
    "rhoP": "density of a grain [kg/m^3]",
    "cGas": "specific heat of the gas [J/(kg K)]",
    "limiter": "MC keeps smooth profiles smooth; superbee is for sharp fronts only",
    "voidT": "written in empty cells, which hold no heat [K]",
    "TgVoid": "gas temperature held in empty cells [K]",
    "variableGas": "gas density, viscosity and conductivity follow its temperature",
    "plasticHeating": "share of the plastic work that becomes heat",
    "walls": "Heat through walls: h [W/(m^2 K)] with the outside temperature Tinf [K], or a flux q [W/m^2]",
}

SIDES = ("Names of the mesh sides. What a wall, an outlet or an inlet does is set under these names in\n"
         "constant/materialProperties. empty: plane case, one cell deep; wedge: axisymmetric case, one\n"
         "cell around the circumference")

MESH = {
    "scale": "the vertices are in metres",
    "vertices": "Corner points of the blocks",
    "blocks": "Blocks of cells: corner points, number of cells in the three directions, and how much larger\n"
              "the last cell is than the first. The flow depends on the cells over the outlet: 3 to 5 mm in\n"
              "a silo, at least 12 across a slot (tutorials/LESSONS.md)",
    "edges": "Block edges that are not straight",
    "boundary": SIDES,
}

GRAVITY = {
    "dimensions": "Gravity [m/s^2]. The free-surface rules take \"up\" from its direction",
    "value": "y is up",
}

PARALLEL = {
    "numberOfSubdomains": "parts of the mesh, one per processor; results agree to round-off (0080)",
    "method": "simple: straight cuts",
    "coeffs": "parts along x, y and z: cut a tall case into slabs across its height",
}

BODIES = {
    "bodies": "Closed surfaces in constant/triSurface that act as walls: friction is the angle [deg] of the\n"
              "material on the body; without velocity or mass a body is a fixed wall (0047, 0053)",
}

NOT_HERE = "zeroGradient: what walls, outlets and inlets do is set in constant/materialProperties, not here"

# What the entries of a field file mean: dimensions, internalField, boundaryField
FIELDS = {
    "alpha": ("Material volume fraction: 0 void, 1 full", "start value; the fill comes later", NOT_HERE),
    "rho": ("Cell density [kg/m^3]: alpha times the bulk density of the material",
            "start value; the fill comes later", NOT_HERE),
    "U": ("Velocity of the material [m/s]", "start value", NOT_HERE),
    "p": ("Gauge pressure of the gas [Pa], 0 = ambient pressure p0", "at ambient pressure",
          "fixedValue 0: open to the atmosphere. zeroGradient: no gas passes. fixedGradient: gas is blown\n"
          "in; the solver sets the gradient that carries the inflow of constant/gasProperties"),
    "T": ("Temperature [K] of the grains, and of the gas where the model has one temperature",
          "start temperature",
          "fixedValue: held at this temperature. zeroGradient: insulated, or heated as walls { } in\n"
          "constant/thermalProperties says"),
    "Tg": ("Temperature of the gas [K], used by model twoTemperature", "start temperature",
           "fixedValue: gas entering at this temperature. zeroGradient: no conduction through the side"),
}

FILES = {"materialProperties": MATERIAL, "controlDict": CONTROL, "gasProperties": GAS,
         "thermalProperties": THERMAL, "blockMeshDict": MESH, "g": GRAVITY,
         "decomposeParDict": PARALLEL, "rigidBodies": BODIES}
FILES.update({field: dict(zip(("dimensions", "internalField", "boundaryField"), text))
              for field, text in FIELDS.items()})

NOT_USED = ("// OpenFOAM needs this file to start; the solid step has its own scheme and does not use it\n")


def comment(name, key, value):
    """The explanation of `key value;` in the file `name`, or None."""
    text = FILES.get(name, {}).get(key)
    value = str(value).strip()
    if isinstance(text, dict):
        text = text.get(value, text.get("*"))
    elif text and name == "materialProperties" and value in ("no", "false", "off"):
        text = "off; with yes: " + text
    return text


def put(line, text):
    """`line` with `text` as its comment: behind it if it fits, else above it."""
    line = line.rstrip()
    behind = f"{line:<{COLUMN}}// {text}" if len(line) < COLUMN else f"{line}  // {text}"
    if "\n" not in text and len(behind) <= WIDTH and line.endswith(";"):
        return behind
    out = []
    for part in text.split("\n"):
        row = "//"
        for word in part.split():
            if len(row) + 1 + len(word) > WIDTH:
                out.append(row)
                row = "//"
            row += " " + word
        out.append(row)
    return "\n".join(out + [line])


def annotate(name, text):
    """The dictionary `text` with an explanation at each outer entry that has none."""
    out = []
    depth = 0
    for line in text.split("\n"):
        entry = re.match(r"(\w+)(?:\s+([^;{}]*);|\s*\{.*\}|)\s*$", line) if depth == 0 else None
        above = bool(out) and out[-1].split("\n")[-1].startswith("//")
        words = comment(name, entry[1], entry[2] or "") if entry and not above else None
        out.append(put(line, words) if words else line)
        code = line.split("//")[0]
        depth += sum(code.count(c) for c in "{(") - sum(code.count(c) for c in "})")
    return "\n".join(out)


def case(folder):
    """Explains every input file of the case in `folder`."""
    for part in ("constant", "system", "0.orig"):
        for path in sorted(glob.glob(os.path.join(folder, part, "*"))):
            name = os.path.basename(path)
            if name not in FILES and name not in ("fvSchemes", "fvSolution") or os.path.isdir(path):
                continue
            with open(path, encoding="utf-8") as f:
                old = f.read()
            if name in FILES:
                new = annotate(name, old)
            else:
                head, brace, rest = old.partition("\n}\n")
                new = head + brace + NOT_USED + rest
            if new != old:
                with open(path, "w", encoding="utf-8") as f:
                    f.write(new)

# Author: Sia Zamani, first version 2026-11-23, celFoam 2.4.0 of 2026-12-31
"""Every celSetup input with its default, unit and a one-line description
(WP S.2).

One list serves the YAML reader (defaults), `celSetup --template` (a
commented starting file), `celSetup --describe`, the GUI (forms) and the
manual. Each entry is E(key, default, unit, description, choices, level):
- default REQUIRED must be given; None means left out (off);
- choices, when given, are the allowed words;
- level "basic" is shown by default, "advanced" in the GUI's advanced
  part and commented out in a template file.

The material and run sections are shared by all templates; geometry,
walls and mesh come from the template module (its SCHEMA).
"""

from collections import namedtuple

REQUIRED = "required"
AUTO = "auto"

E = namedtuple("E", "key default unit text choices level")
E.__new__.__defaults__ = (None, "basic")

LIMITERS = ["MC", "superbee", "minmod", "upwind"]

MATERIAL = [
    E("model", "mohrCoulomb", "", "material model: mohrCoulomb and druckerPrager for "
      "granular material; vonMises (metals, clay undrained) and linearElastic for checks",
      ["mohrCoulomb", "druckerPrager", "vonMises", "linearElastic"]),
    E("rho", REQUIRED, "kg/m^3", "bulk density of the material as placed"),
    E("E", REQUIRED, "Pa", "Young's modulus (sets the time step: stiffer is slower)"),
    E("nu", 0.3, "", "Poisson's ratio"),
    E("phi", None, "deg", "internal friction angle (required for mohrCoulomb and druckerPrager)"),
    E("psi", 1.0, "deg", "dilation angle; keep it low (0.5 to 1 deg) for discharge"),
    E("c", 0.0, "Pa", "cohesion (0 for dry sand and grain)"),
    E("sigmaT", AUTO, "Pa", "tensile strength, Mohr-Coulomb only; auto: 0 without cohesion, "
      "else c cot(phi); none: no tension cut-off (the cone apex limits tension)"),
    E("fit", "plane_strain", "", "how the Drucker-Prager cone matches Mohr-Coulomb; plane_strain "
      "for silos (compression gave far too slow a discharge)",
      ["plane_strain", "compression", "extension"]),
    E("cohesionCurve", None, "", "Drucker-Prager: hardening and softening of the cohesion, a list "
      "of [equivalent plastic strain, factor on c], e.g. [[0, 0.95], [0.015, 1], [0.17, 0.72]]; "
      "empty for a constant c (decision 0159)", level="advanced"),
    E("d", None, "m", "grain diameter: mu(I) law, flow impedance, the gas drag and the mesh "
      "checker's rules (needed with rules: recommended)"),
    E("sigmaY", None, "Pa", "vonMises: yield stress"),
    E("H", 0.0, "Pa", "vonMises: linear hardening modulus", level="advanced"),
    E("rhoS", AUTO, "kg/m^3", "density of the grains themselves; auto: rho / 0.62"),
    E("mu2", AUTO, "", "mu(I) friction coefficient at high inertial number, above tan(phi); "
      "auto: tan(phi) + 0.26 (Jop et al. 2005)"),
    E("I0", 0.279, "", "mu(I) reference inertial number (0.279 for glass beads, Jop et al. 2005)"),
    E("nonlocalA", None, "", "nonlocal fluidity amplitude A (0.48 for glass beads): shear bands a few grains wide "
      "whatever the mesh (decision 0111); empty for the local law. Leave empty for silo "
      "wall pressures (decision 0144)"),
    E("capLambda", None, "", "compaction cap: modified compression index lambda* from an "
      "oedometer test (decision 0113); empty for no cap", level="advanced"),
    E("capP0", 100.0, "Pa", "pressure at which the cap starts (with capLambda)", level="advanced"),
    E("muIAlpha", None, "", "Barker-Gray regularisation of mu(I), 0 to 2; empty for off",
      level="advanced"),
    E("rules", "recommended", "", "scheme options: recommended turns on the five switches below and "
      "the slow-flow face solver (yieldShearJump no, slowFlowJump yes, fullBlendVoid (0.02 0.2)), "
      "as in the validated silo runs (decision 0185); none turns them off (each can still be set)",
      ["recommended", "none"]),
    E("shearCap", AUTO, "", "cap the face shear stress at yield; capped faces slip "
      "(auto: follows rules)", ["auto", "yes", "no"], "advanced"),
    E("normalCap", AUTO, "", "cap the face normal stress jump at yield (auto: follows rules)",
      ["auto", "yes", "no"], "advanced"),
    E("spreadLayers", AUTO, "", "partly filled top cells spread along the surface "
      "(auto: follows rules)", ["auto", "yes", "no"], "advanced"),
    E("flowImpedance", AUTO, "", "flowing faces use the mu(I) viscosity instead of the elastic "
      "impedance (auto: follows rules)", ["auto", "yes", "no"], "advanced"),
    E("fullBlend", AUTO, "", "nearly full cells blend smoothly into the partly filled rules; "
      "removes speed spikes (auto: follows rules)", ["auto", "yes", "no"], "advanced"),
    E("voidPlasticFlow", "no", "", "plastic expansion of a partly filled cell goes into its void "
      "(needed for strongly dilating materials, decision 0095)", ["yes", "no"], "advanced"),
    E("freeSurface", "yes", "", "the material has a free surface with void above it; no: "
      "the domain stays full (a column or bed with no void)", ["yes", "no"], "advanced"),
    # Numerics tab (WP GT.2, decision 0148): the solver's defaults; written only when changed
    E("yieldShearJump", AUTO, "", "no: drops the elastic shear damping of the face solver "
      "beside yielding cells, which slows stiff grains (decision 0137; auto: no with rules: "
      "recommended and fullBlend, else yes)", ["auto", "yes", "no"], "advanced"),
    E("slowFlowJump", AUTO, "", "with yieldShearJump no: scale the normal damping between "
      "yielding cells by the flow's Mach number (decision 0138; auto: yes with rules: "
      "recommended and fullBlend, else no)", ["auto", "yes", "no"], "advanced"),
    E("slowFlowMin", 0.01, "", "smallest scale factor of slowFlowJump, in (0, 1]",
      level="advanced"),
    E("loosening", 0.0, "", "the material gets less dense by up to this share before it separates, 0 to "
      "0.05; 0.01 with slowFlowMin 0.1 calms the stress in the hopper of a large silo (decision 0236)",
      level="advanced"),
    E("fullBlendVoid", AUTO, "", "void fraction range over which fullBlend blends, as "
      "'(0.0001 0.01)'; (0.02 0.2) keeps loosened cells above an outlet at second order "
      "(decision 0160; auto: (0.02 0.2) with rules: recommended and fullBlend, else the solver's "
      "(1e-4 1e-2))", level="advanced"),
    E("overfillStress", "no", "", "a cell the remap overfills takes the excess as an elastic "
      "volume strain and pushes it back out: for a fluidised dam break, not for a silo "
      "(decision 0133)", ["no", "yes"], "advanced"),
    E("looseFall", AUTO, "", "a thin falling stream is spread over its cells and lands without "
      "its void (decision 0173; auto: yes with an inlet)", [AUTO, "yes", "no"], "advanced"),
    E("wallCornerFaces", "yes", "", "STL walls: a cell at an inward corner of more than "
      "60 degrees (wall meeting floor) gets one wall face per surface direction "
      "(decisions 0143, 0170)", ["yes", "no"],
      "advanced"),
    E("faceStatePosition", "no", "", "face states are taken where the face lies between "
      "the two cell centres, not half way (graded meshes, decision 0155)", ["yes", "no"],
      "advanced"),
    E("wallLines", AUTO, "", "STL walls: the stress of the cells at the wall lies on a "
      "straight line, so the wall stress does not depend on where the wall cuts the mesh "
      "(decisions 0167, 0203; auto: yes with the second-order scheme)", [AUTO, "yes", "no"], "advanced"),
    E("wallPatchExtrapolation", AUTO, "", "mesh walls across gravity: the wall face takes the "
      "stress extrapolated from the cell to the wall instead of the cell value (decisions 0061, "
      "0203; auto: yes with the second-order scheme, on plane and 3D meshes only with gravity)",
      [AUTO, "yes", "no"], "advanced"),
    E("linearWalls", "no", "", "cells at walls: velocity and stress lie on straight lines "
      "through the cells beside them, so material sliding along an inclined or curved wall "
      "gets no false strain (decision 0158)", ["yes", "no"], "advanced"),
    E("stressJumpVelocity", AUTO, "", "part of the acoustic face velocity correction (stress "
      "difference over impedance) that enters the strain, 0 to 1; with 1 a steady stress peak, as "
      "at a hopper corner, spreads a little further in every step (decisions 0158, 0206; auto: 0 "
      "with the second-order cell-centred scheme, else 1)", level="advanced"),
    E("stressJumpTime", AUTO, "", "with stressJumpVelocity below 1: memory of the velocity "
      "correction, in the time a pressure wave needs to cross one cell. Only the part that lasts "
      "longer is cut, so waves keep their damping; 0 cuts everything and is unstable in waves "
      "(decision 0163; auto: 100 where stressJumpVelocity is auto and cut, else 0)", level="advanced"),
    E("stressJumpAcross", AUTO, "", "with stressJumpTime: cut the lasting part across the face too, "
      "not only along it (decision 0206; auto: yes where stressJumpVelocity is auto and cut, else no)",
      [AUTO, "yes", "no"], "advanced"),
    E("stressJumpShare", AUTO, "", "with stressJumpTime: where material flows, the lasting part "
      "stays if it is smaller than this times the speed difference of the two cells; at rest "
      "nothing stays (decision 0206; auto: 0.1 where stressJumpVelocity is auto and cut, else 0)",
      level="advanced"),
    E("stressJumpCatchUp", AUTO, "", "with stressJumpTime: the memory gets shorter by up to 1 plus "
      "this where the lasting correction is large beside the slip between cells, so a steady stress "
      "step is known after a few wave crossings and is smeared little meanwhile; not where material "
      "flows or stands (quietSpeed); 0: as in 2.4.0 (decisions 0228, 0233; auto: 30 where "
      "stressJumpVelocity is auto and cut and stressExchange is on, else 0)", level="advanced"),
    E("quietSpeed", AUTO, "", "material rests where nothing within three cells is faster than this times "
      "sqrt(g h), h the cell width. There the scheme smooths only a zigzag of the stress, anything "
      "else a tenth as fast, so a silo at rest keeps its stress; 0: as where material moves, as in 2.4.0 "
      "(decision 0227; auto: 0.01 with the second-order cell-centred scheme, else 0)", level="advanced"),
    E("stressExchange", AUTO, "", "exchange of the stress along the faces between neighbour "
      "cells, as a fraction of the wave speed, 0 to 1: removes stress that alternates from "
      "cell column to cell column (decisions 0168, 0203; auto: 0.05 with the second-order "
      "cell-centred scheme, on plane and 3D meshes not with pore gas, else 0)",
      level="advanced"),
    E("nodalStrain", "no", "", "cell-centred scheme: strain and volume change of a cell from "
      "velocities fitted at the mesh points (decision 0156, experimental)", ["yes", "no"],
      "advanced"),
    E("lagrangeScheme", "cellCentred", "", "Lagrange step: cellCentred (velocity in the cells, "
      "face Riemann solver) or staggered (velocity on the mesh points, as Abaqus/Explicit; "
      "decision 0156, mesh-patch walls only, under test)", ["cellCentred", "staggered"],
      "advanced"),
    E("hourglass", 0.1, "", "staggered scheme: viscous hourglass coefficient",
      level="advanced"),
    E("bulkViscosityLinear", 0.06, "", "staggered scheme: linear bulk viscosity coefficient",
      level="advanced"),
    E("bulkViscosityQuadratic", 1.2, "", "staggered scheme: quadratic bulk viscosity "
      "coefficient", level="advanced"),
    E("limiterRho", "MC", "", "remap slope limiter of the density", LIMITERS, "advanced"),
    E("limiterU", "MC", "", "remap slope limiter of the velocity", LIMITERS, "advanced"),
    E("limiterSigma", "MC", "", "remap slope limiter of the stress", LIMITERS, "advanced"),
    E("limiterEpsP", "superbee", "", "remap slope limiter of the plastic strain", LIMITERS,
      "advanced"),
    E("limiterEpsPEq", "superbee", "", "remap slope limiter of the equivalent plastic strain",
      LIMITERS, "advanced"),
    E("restRelaxTime", None, "s", "rest relaxation (decision 0114): full cells slower than "
      "restRelaxSpeed relax their sideways stress towards K0 over this time; empty: off",
      level="advanced"),
    E("restRelaxSpeed", 0.01, "m/s", "rest relaxation: cells slower than this relax",
      level="advanced"),
    E("restRelaxK0", AUTO, "", "rest relaxation: target ratio of sideways to vertical stress; "
      "auto: 1 - sin(phi) (Jaky)", level="advanced"),
    E("princetonFr", 0.0, "Pa", "packing-dependent frictional pressure, Princeton law (Breard "
      "et al. 2019, decision 0133): coefficient Fr; 0: off", level="advanced"),
    E("princetonR", 2.0, "", "Princeton law: exponent r", level="advanced"),
    E("princetonS", 5.0, "", "Princeton law: exponent s", level="advanced"),
    E("princetonMin", 0.49, "", "Princeton law: solid fraction with no frictional stress below",
      level="advanced"),
    E("princetonMax", 0.64, "", "Princeton law: solid fraction at random close packing",
      level="advanced"),
    E("phi0", None, "", "mu(I) dilatancy (all four or none): solid fraction phi0; empty: off",
      level="advanced"),
    E("phiC", None, "", "mu(I) dilatancy: critical solid fraction phiC", level="advanced"),
    E("bPhi", None, "", "mu(I) dilatancy: coefficient b of the steady packing phi0 - b I",
      level="advanced"),
    E("KDil", None, "", "mu(I) dilatancy: coefficient K of the dilation angle",
      level="advanced"),
]

# Material entries of the Numerics tab: written only when they differ from the
# solver's default (key -> materialProperties keyword or sub-dictionary)
MATERIAL_NUMERICS = ["yieldShearJump", "slowFlowJump", "slowFlowMin", "loosening",
                     "fullBlendVoid",
                     "overfillStress", "looseFall",
                     "wallCornerFaces", "faceStatePosition", "wallLines", "wallPatchExtrapolation", "linearWalls",
                     "stressJumpVelocity", "stressJumpTime", "stressJumpAcross", "stressJumpShare",
                     "stressJumpCatchUp", "quietSpeed", "stressExchange",
                     "nodalStrain",
                     "lagrangeScheme",
                     "hourglass", "bulkViscosityLinear", "bulkViscosityQuadratic", "princetonFr", "princetonR", "princetonS",
                     "princetonMin", "princetonMax"]
REMAP_LIMITERS = {"limiterRho": "rho", "limiterU": "U", "limiterSigma": "sigma",
                  "limiterEpsP": "epsP", "limiterEpsPEq": "epsPEq"}
DILATANCY = ["phi0", "phiC", "bPhi", "KDil"]

SWITCHES = ["shearCap", "normalCap", "spreadLayers", "flowImpedance", "fullBlend"]
# What the entries left on auto become with rules: recommended and fullBlend
SLOW_FLOW = {"yieldShearJump": "no", "slowFlowJump": "yes", "fullBlendVoid": "(0.02 0.2)"}

GAS = [
    E("model", "none", "", "air in the pores (decision 0125): none switches it off (as version 1); "
      "poreGas solves the pore pressure in the material; gasFlow also gives the gas in the void "
      "its own velocity Ug", ["none", "poreGas", "gasFlow"]),
    E("drag", "ergunWenYu", "", "gas-grain drag law (decision 0132): ergunWenYu (Gidaspow: Ergun "
      "below gas fraction 0.8, Wen and Yu above; all tests use it), ergun, wenYu, diFelice, "
      "syamlalOBrien, beetstra",
      ["ergunWenYu", "ergun", "wenYu", "diFelice", "syamlalOBrien", "beetstra"]),
    E("coupled", "yes", "", "two-way coupling: the gas pressure pushes on the material and the "
      "grains squeeze the gas; no: the gas sees a frozen solid", ["yes", "no"]),
    E("rhoP", AUTO, "kg/m^3", "density of the grains themselves; auto: material rhoS"),
    E("d", AUTO, "m", "grain diameter for the drag law; auto: material d"),
    E("T", 293.15, "K", "gas temperature (air: ideal gas, Sutherland viscosity)"),
    E("p0", 101325.0, "Pa", "ambient (atmospheric) pressure; p is the gauge pressure"),
    E("openPatches", AUTO, "", "patches held at the ambient pressure, as 'top, outlet' or with a "
      "gauge pressure in Pa as 'left=1.7, right'; auto: the outlets and the top (user mesh: "
      "outlets and free patches); none: every patch sealed. Other patches are sealed"),
    E("inflow", None, "", "air blown in through patches at a superficial speed in m/s, as "
      "'bottom=0.1'; empty: none"),
    E("inflowRamp", 0.0, "s", "the inflow speed grows from 0 over this time (0: from the start)"),
    E("alphaVoid", 1e-4, "", "cells with less material than this are void and hold p0",
      level="advanced"),
    E("pTolerance", 1e-4, "Pa", "gas pressure convergence (1e-12 for parallel comparisons)",
      level="advanced"),
    E("nOuter", 50, "", "most Newton iterations of the gas pressure per step", level="advanced"),
    E("nAnderson", 5, "", "depth of the Anderson acceleration (0: off)", level="advanced"),
    E("poreInertia", "yes", "", "gasFlow: the gas in the pores has momentum too",
      ["yes", "no"], "advanced"),
    E("surfaceCarry", "yes", "", "the moving free surface carries gas to and from the void "
      "(decision 0176); no: as up to 2.2.3, for comparisons only", ["yes", "no"], "advanced"),
    E("eMin", 0.2, "", "smallest gas fraction of the filled part of a cell", level="advanced"),
    E("diffusivity", None, "m^2/s", "poreGas, route B (Gueugneau 2017): the pore pressure is "
      "carried with the grains and diffuses with this coefficient; empty: off (gas "
      "compressibility)", level="advanced"),
    E("frictionOnly", "no", "", "with diffusivity: the pore pressure only lowers the friction "
      "(fluidised flows, decision 0133)", ["yes", "no"], "advanced"),
    E("liftCheck", "yes", "", "warn when the gas carries the weight of the grains (outside the "
      "range of the coupling, decision 0135)", ["yes", "no"], "advanced"),
    E("liftWarn", 0.01, "", "lift check: warn at this share of the grain mass carried",
      level="advanced"),
    E("liftTime", 0.01, "s", "lift check: ... for this long", level="advanced"),
    E("liftRatio", 1.0, "", "lift check: a cell is carried when the upward gas force is this "
      "many times its weight", level="advanced"),
    E("nCorr", 1, "", "gasFlow: pressure corrections per step (PISO), at least 1",
      level="advanced"),
    E("inertiaForce", "no", "", "gasFlow: the reaction of the pore gas inertia on the grains",
      ["yes", "no"], "advanced"),
    E("laplacian", "Gauss linear corrected", "", "scheme of the gas pressure Laplacian "
      "(OpenFOAM laplacian scheme)", level="advanced"),
    E("divUg", "Gauss upwind", "", "gasFlow: scheme of the gas momentum convection "
      "(OpenFOAM div scheme)", level="advanced"),
    E("pSolver", "PCG", "", "linear solver of each gas pressure correction (a symmetric "
      "matrix)", ["PCG", "PBiCGStab"], "advanced"),
    E("pPreconditioner", "DIC", "", "its preconditioner (symmetric)",
      ["DIC", "FDIC", "diagonal", "none"], "advanced"),
    E("pRelTol", 1e-3, "", "its relative tolerance per Newton correction", level="advanced"),
    E("pMaxIter", 1000, "", "its most iterations", level="advanced"),
    E("USolver", "PBiCGStab", "", "gasFlow: linear solver of the gas velocity",
      ["PBiCGStab", "PBiCG"], "advanced"),
    E("UPreconditioner", "DILU", "", "gasFlow: its preconditioner",
      ["DILU", "diagonal", "none"], "advanced"),
    E("URelTol", 1e-10, "", "gasFlow: its relative tolerance", level="advanced"),
    E("UMaxIter", 1000, "", "gasFlow: its most iterations", level="advanced"),
    E("parallelCheck", "no", "", "compare the gas solution across processors each step "
      "(decision 0134, for testing)", ["yes", "no"], "advanced"),
    E("parallelCheckEvery", 1, "", "parallel check: every this many steps", level="advanced"),
]

# gas linear solver entries -> (gasProperties sub-dictionary, keyword)
GAS_SOLVERS = {"pSolver": ("solver", "solver"), "pPreconditioner": ("solver", "preconditioner"),
               "pRelTol": ("solver", "relTol"), "pMaxIter": ("solver", "maxIter"),
               "USolver": ("USolver", "solver"), "UPreconditioner": ("USolver", "preconditioner"),
               "URelTol": ("USolver", "relTol"), "UMaxIter": ("USolver", "maxIter")}

THERMAL = [
    E("model", "none", "", "temperature (decision 0136): none switches it off; equilibrium "
      "carries one temperature per cell (the pore gas shares it); twoTemperature gives the "
      "gas its own temperature Tg (needs the gas)", ["none", "equilibrium", "twoTemperature"]),
    E("c", None, "J/(kg K)", "specific heat of the grains (required with a model; sand 800)"),
    E("conductivity", "constant", "", "bed conductivity: constant uses k; zehnerSchlunder "
      "computes it per cell from the packing, kParticle and kGas",
      ["constant", "zehnerSchlunder"]),
    E("k", None, "W/(m K)", "bed (effective) conductivity, for conductivity constant"),
    E("kParticle", None, "W/(m K)", "conductivity of the grain material, for zehnerSchlunder "
      "(quartz 3)"),
    E("kGas", 0.02569, "W/(m K)", "conductivity of the gas in the pores (air at 20 C)"),
    E("rhoP", AUTO, "kg/m^3", "grain density for zehnerSchlunder; auto: gas rhoP or material rhoS"),
    E("T0", 293.15, "K", "start temperature of the material (and the gas)"),
    E("zoneT", None, "K", "start temperature inside the zone box below (a hot layer, a hot "
      "core); empty: no zone"),
    E("zoneXMin", None, "m", "zone box: left side (empty: no limit)"),
    E("zoneXMax", None, "m", "zone box: right side (empty: no limit)"),
    E("zoneYMin", None, "m", "zone box: bottom (empty: no limit)"),
    E("zoneYMax", None, "m", "zone box: top (empty: no limit)"),
    E("wallHeat", None, "", "heated or cooled patches, as 'wall: h=10 Tinf=350; heater: q=1000' "
      "(h in W/(m^2 K) to the surrounding Tinf in K; q a heat flux into the material in W/m^2). "
      "Other patches are adiabatic"),
    E("fixedT", None, "K", "patches held at a temperature, as 'bottom=350' (an inlet brings "
      "material at this temperature; left out: at T0)"),
    E("gasFixedT", None, "K", "twoTemperature: patches where the gas temperature is held, as "
      "'left=393.15' (air blown in at this temperature)"),
    E("variableGas", "no", "", "with the gas: an ideal gas at its own temperature (density, "
      "viscosity and conductivity follow it)", ["yes", "no"]),
    E("plasticHeating", 0.0, "", "share (0 to 1) of the plastic work that heats the material"),
    E("voidT", AUTO, "K", "temperature written in empty cells; auto: T0", level="advanced"),
    E("limiter", "MC", "", "remap limiter of T: MC keeps smooth profiles smooth, superbee keeps "
      "sharp fronts", ["MC", "superbee", "minmod", "upwind"], "advanced"),
    E("cGas", 1006.0, "J/(kg K)", "specific heat of the gas (air)", level="advanced"),
    E("TgVoid", AUTO, "K", "gas temperature in empty cells; auto: voidT", level="advanced"),
]

RUN = [
    E("endTime", 2.0, "s", "simulated time"),
    E("openTime", 1.0, "s", "the outlet opens at this time; the material settles before it"),
    E("writeInterval", 0.05, "s", "write results (and a restart point) every this much simulated time"),
    E("maxCo", 0.4, "", "fraction of the stable time step used (0.4 is tested)"),
    E("gravityRamp", 0.1, "s", "gravity grows from zero over this time, no shock at the start"),
    E("damping", 100.0, "1/s", "velocity damping while settling; switched off when the outlet opens"),
    E("dampingStart", 0.0, "s", "damping acts from this time", level="advanced"),
    E("dampingEnd", AUTO, "s", "damping stops at this time (a lab test settles under its load, "
      "then shears freely); auto: never, the lab-test templates: when shearing starts",
      level="advanced"),
    E("nProcs", 1, "", "processor cores for the run (a few thousand cells per core or more)"),
    E("gravity", 9.81, "m/s^2", "gravity, along -y", level="advanced"),
    E("restartAttempts", 5, "", "Allrun restarts celFoam from its last write this many times "
      "if it stops before the end time (a crash, a killed process)", level="advanced"),
    E("keepWrites", 0, "", "keep only the last this many writes (0: keep all); fewer saves "
      "disc on long runs", level="advanced"),
    E("mirrorTo", None, "", "folder the running case is copied to every mirrorEvery seconds "
      "(a safe place for checkpoints, e.g. a shared drive); empty: off", level="advanced"),
    E("mirrorEvery", 300, "s", "wall-clock seconds between copies to mirrorTo", level="advanced"),
    E("secondOrder", "yes", "", "second-order reconstruction in the solid's face solver; no: "
      "first order (more diffusive, for checks)", ["yes", "no"], "advanced"),
    E("solveMomentum", "yes", "", "no: the material does not move (stress and gas checks)",
      ["yes", "no"], "advanced"),
    # OpenFOAM's controlDict and decomposeParDict (WP GT.3, decision 0148)
    E("startFrom", "latestTime", "", "where a run starts; latestTime lets Allrun resume from "
      "the last write after a stop", ["latestTime", "startTime", "firstTime"], "advanced"),
    E("startTime", 0.0, "s", "start time, with startFrom startTime", level="advanced"),
    E("stopAt", "endTime", "", "when the run stops (writeNow and the others are for "
      "stopping a running case by editing its controlDict)",
      ["endTime", "writeNow", "noWriteNow", "nextWrite"], "advanced"),
    E("deltaT", 1e-6, "s", "first time step only: celFoam sets the stable step itself",
      level="advanced"),
    E("writeFormat", "ascii", "", "format of the written fields (the setup tool's monitor and "
      "mesh tools read ascii)", ["ascii", "binary"], "advanced"),
    E("writePrecision", 10, "", "significant digits of written values", level="advanced"),
    E("writeCompression", "no", "", "gzip the written fields", ["no", "yes"], "advanced"),
    E("timeFormat", "general", "", "how time folder names are written",
      ["general", "fixed", "scientific"], "advanced"),
    E("timePrecision", 8, "", "digits of time folder names", level="advanced"),
    E("runTimeModifiable", "no", "", "re-read the dictionaries while running when they "
      "change", ["no", "yes"], "advanced"),
    E("decomposeMethod", "simple", "", "how the mesh is split across the cores: simple "
      "(slabs along the template's long side), hierarchical, scotch (no coefficients; not every OpenFOAM has it)",
      ["simple", "hierarchical", "scotch"], "advanced"),
]

# OpenFOAM's own system files (WP GT.2, decision 0148). celFoam's explicit solid
# uses none of them; the gas uses grad and interpolate.
SCHEMES = [
    E("ddtSchemes", "default Euler", "", "fvSchemes ddtSchemes: entries separated by ';'",
      level="advanced"),
    E("gradSchemes", "default Gauss linear", "", "fvSchemes gradSchemes", level="advanced"),
    E("divSchemes", "default none", "", "fvSchemes divSchemes", level="advanced"),
    E("laplacianSchemes", "default none", "", "fvSchemes laplacianSchemes", level="advanced"),
    E("interpolationSchemes", "default linear", "", "fvSchemes interpolationSchemes",
      level="advanced"),
    E("snGradSchemes", "default corrected", "", "fvSchemes snGradSchemes", level="advanced"),
    E("solvers", None, "", "fvSolution solvers, as 'p { solver PCG; preconditioner DIC; "
      "tolerance 1e-6; relTol 0; }' (celFoam sets its own; empty: none)", level="advanced"),
]

SHARED = {"material": MATERIAL, "gas": GAS, "thermal": THERMAL, "run": RUN,
          "schemes": SCHEMES}
# Where each shared section is written
SECTION_DICT = {"material": "materialProperties", "gas": "gasProperties",
                "thermal": "thermalProperties", "run": "controlDict", "schemes": "fvSchemes"}


def foam_place(sec, key):
    """(dictionary, keyword) a setup-tool entry is written to (coverage test)."""
    if sec == "material" and key in REMAP_LIMITERS:
        return "materialProperties", "remapLimiters"
    if sec == "material" and key.startswith("restRelax"):
        return "materialProperties", "restRelax"
    if sec == "gas" and key in GAS_SOLVERS:
        return "gasProperties", GAS_SOLVERS[key][0]
    if sec == "run" and key in ("nProcs", "decomposeMethod"):
        return "decomposeParDict", {"nProcs": "numberOfSubdomains",
                                    "decomposeMethod": "method"}[key]
    if sec == "run" and key == "keepWrites":
        return "controlDict", "purgeWrite"
    if sec == "schemes" and key == "solvers":
        return "fvSolution", "solvers"
    return SECTION_DICT.get(sec), key
SECTION_TEXT = {
    "geometry": "Shape and size",
    "walls": "Silo wall (an STL shell inside the mesh) and its friction",
    "mesh": "Mesh: cell sizes and grading (the rules of the manual's meshing guide)",
    "material": "Material",
    "gas": "Gas (air) in the pores and the void: off unless model is set (version 2)",
    "thermal": "Temperature (energy equation): off unless model is set (version 2)",
    "run": "Run control",
    "schemes": "OpenFOAM's own fvSchemes and fvSolution (celFoam's solid uses neither)",
    # template-specific texts: "template.section"
    "flatBottom.walls": "Silo walls (the mesh sides and floor) and their friction",
    "box.walls": "Friction of the box sides that are walls (each side is set under boundaries)",
    "box.geometry": "The box, where the material starts, the floor outlet and lid inlet, a footing",
    "box.mesh": "Mesh: square cells of one size (blockMesh)",
    "flatBottom.mesh": "Mesh: cell sizes and grading (fine at the outlet, growing away from it)",
    "userMesh.mesh": "Your mesh: the file and its format (2D one cell thick, or a wedge about y)",
    "userMesh.geometry": "Where the material starts: the cells inside this box",
}


def section_text(sec, name=None):
    return SECTION_TEXT.get(f"{name}.{sec}", SECTION_TEXT.get(sec, ""))


OMIT = object()


def override(entries, **changes):
    """A copy of a shared list with some defaults changed; OMIT drops the
    entry (for templates where it means nothing, e.g. openTime without an
    outlet)."""
    out = []
    for e in entries:
        if e.key in changes:
            v = changes[e.key]
            if v is OMIT:
                continue
            e = e._replace(default=v)
        out.append(e)
    return out


def sections(template_schema):
    """Ordered {section: entries} for a template: its own sections, then the
    shared material and run lists unless the template gives its own."""
    out = dict(template_schema)
    for k, v in SHARED.items():
        out.setdefault(k, v)
    return out


def _word(v):
    if v is True:
        return "yes"
    if v is False:
        return "no"
    return v


def apply_defaults(given, section, entries):
    d = dict(given.get(section) or {})
    for e in entries:
        if d.get(e.key) is None:
            if e.default == REQUIRED:
                raise ValueError(f"{section}: '{e.key}' is required ({describe(e)})")
            d[e.key] = e.default
        elif e.choices:
            if str(_word(d[e.key])) not in e.choices:
                raise ValueError(f"{section}: '{e.key}' must be one of {', '.join(e.choices)} "
                                 f"(got {d[e.key]!r})")
            if isinstance(d[e.key], bool):      # yes/no read by YAML: one spelling
                d[e.key] = str(_word(d[e.key]))
    return d


def describe(e):
    return f"{e.text}, {e.unit}" if e.unit else e.text


def _yaml_value(v):
    if v is None:
        return ""
    return str(_word(v))


def template_yaml(name, template_schema, values=None, advanced=True, boundary_types=None):
    """A commented YAML file with every entry: given values, else defaults.
    Required entries without a value are left for the user to fill in;
    advanced entries not given are commented out."""
    values = values or {}
    lines = [f"# celSetup input, template {name}. Every entry is listed with its",
             "# default; edit what you need and run: celSetup THIS_FILE CASE_DIR",
             "# REQUIRED entries must be filled in. Units are SI. Lines starting",
             "# with # are advanced options at their defaults.",
             f"case: {values.get('case', name + 'Case')}", f"template: {name}", ""]
    for sec, entries in sections(template_schema).items():
        lines.append(f"{sec + ':':<27}# {section_text(sec, name)}")
        given = values.get(sec) or {}
        if values.get("template") and sec in ("gas", "thermal") \
                and str(_word(given.get("model", "none"))) == "none":
            # an optional physics left off: one line, not every entry
            lines.append(f"  {'model: none':<24} # off; celSetup --describe {name} lists its entries")
            lines.append("")
            continue
        for e in entries:
            v = given.get(e.key, e.default)
            unit = f" [{e.unit}]" if e.unit else ""
            ch = f" ({' | '.join(e.choices)})" if e.choices else ""
            text = f"{e.text}{unit}{ch}"
            if v == REQUIRED:
                lines.append(f"  {e.key + ':':<24} # REQUIRED: {text}")
            elif e.level == "advanced" and e.key not in given:
                if advanced:
                    lines.append(f"  # {(e.key + ': ' + _yaml_value(v)):<22} # {text}")
            else:
                lines.append(f"  {(e.key + ': ' + _yaml_value(v)):<24} # {text}")
        if sec == "material":                   # expert entries, passed on as given
            known = {e.key for e in entries}
            for k, v in given.items():
                if k not in known and v is not None:
                    lines.append(f"  {(k + ': ' + _yaml_value(v)):<24} # expert entry, written "
                                 "to materialProperties as given")
        lines.append("")
    if boundary_types is not None:
        lines += boundaries_yaml(values.get("boundaries"), boundary_types)
    return "\n".join(lines)


def boundaries_yaml(given, btypes):
    """The boundaries section: one block per patch, or (none given yet) a
    commented list of the conditions and their entries."""
    out = [f"{'boundaries:':<27}# one entry per patch of the mesh: type and its entries"]
    if given:
        for p, d in given.items():
            d = d if isinstance(d, dict) else {"type": d}
            out.append(f"  {p}:")
            t = d.get("type")
            out.append(f"    {('type: ' + str(t)):<22} # {btypes[t][0] if t in btypes else ''}")
            for e in (btypes[t][1] if t in btypes else []):
                if d.get(e.key) not in (None, ""):
                    unit = f" [{e.unit}]" if e.unit else ""
                    out.append(f"    {(e.key + ': ' + _yaml_value(d[e.key])):<22} # {e.text}{unit}")
    else:
        out.append("  # patchName:")
        out.append("  #   type: wall            # then the entries of that type:")
    for t, (text, entries) in btypes.items():
        ent = ", ".join(e.key + ("" if e.default != REQUIRED else " (required)") for e in entries)
        out.append(f"  # {t}: {text}" + (f"; entries: {ent}" if ent else ""))
    out.append("")
    return out


def table(template_schema, name=None):
    """Plain-text listing for celSetup --describe."""
    out = []
    for sec, entries in sections(template_schema).items():
        out.append(f"\n{sec}: {section_text(sec, name)}")
        for e in entries:
            d = "REQUIRED" if e.default == REQUIRED else (_yaml_value(e.default) or "(off)")
            out.append(f"  {e.key:<18} {d:<14} {e.unit:<8} {e.text}")
    return "\n".join(out)


def to_json(template_schema):
    """The schema for the GUI."""
    return {sec: [dict(e._asdict(), section=sec) for e in entries]
            for sec, entries in sections(template_schema).items()}

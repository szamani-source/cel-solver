# What we learned: a guide for the next agent

This page is for a Claude agent (or an engineer) who starts with celFoam and has none of our
history. It collects what we found while building and validating the solver: which settings
matter, why the tutorials are set up as they are, how to tell a good result from a bad one,
and which ideas were tried and failed. Written for version 2.3.0 (December 2026).

Numbers in brackets such as (0107) are decision notes: `docs/decisions/0107-*.md` in the
source of celFoam. Each one
has the evidence. Every entry of every tutorial input file also has a comment that says what
it does. Read this page for the reasons and the files for the details.

**Contents**

1. [Where to start](#where-to-start)
2. [What the solver does](#what-the-solver-does)
3. [Mesh](#mesh)
4. [Material](#material)
5. [Flow rules](#flow-rules)
6. [Walls, corners and outlets](#walls-corners-and-outlets)
7. [The state before opening](#the-state-before-opening)
8. [Time step, output, restart and parallel runs](#time-step-output-restart-and-parallel-runs)
9. [The four modes: material, gas, temperature](#the-four-modes-material-gas-temperature)
10. [Gas in the pores](#gas-in-the-pores)
11. [Temperature](#temperature)
12. [Judging a result](#judging-a-result)
13. [Symptom, cause, cure](#symptom-cause-cure)
14. [The false stress at silo walls](#the-false-stress-at-silo-walls)
15. [Finding an error in the solver](#finding-an-error-in-the-solver)
16. [Limits and open questions](#limits-and-open-questions)
17. [Where things are](#where-things-are)

## Where to start

Copy the tutorial that is closest to the job and change it. Do not write a case from an empty
folder. The setup tool (`celfoam setup`) writes complete cases from a short YAML file, with
the same comments as the tutorials.

| The job | Start from |
| --- | --- |
| Is the installation sound? | [smokeBox](solid/smokeBox/README.md) (seconds) |
| Conical silo, wall pressure and flow | [conicalSilo](solid/conicalSilo/README.md); against measured pressures: [coutoHopper](solid/coutoHopper/README.md) |
| Large silo (a diameter of some metres) | [largeSilo](solid/largeSilo/README.md): cells, ramp of gravity, and the cure for stress that swings in the hopper |
| Flat-bottomed silo or bin | [cylindricalSilo](solid/cylindricalSilo/README.md); with standing zones and softening strength: [flatBottomedBin](solid/flatBottomedBin/README.md) |
| Plane tank with a slot | [siloDischarge](solid/siloDischarge/README.md), written by the setup tool: [setupPlaneTank](solid/setupPlaneTank/README.md) |
| Plane wedge hopper | [wedgeHopper](solid/wedgeHopper/README.md) |
| Cohesive material, arching | [siloCohesion](solid/siloCohesion/README.md) |
| Material fed through an inlet | [siloFed](solid/siloFed/README.md); a round silo that fills and discharges: [coutoHopperFed](solid/coutoHopperFed/README.md) |
| Walls from CAD (STL) | [stlSilo](solid/stlSilo/README.md), [stlHopper](solid/stlHopper/README.md) |
| A mesh from another program | [importedMesh](solid/importedMesh/README.md) |
| A case in three dimensions | [squareSilo3D](solid/squareSilo3D/README.md) |
| Powder that packs under load | [compactionColumn](solid/compactionColumn/README.md) |
| A body pushed into the material | [stripFooting](solid/stripFooting/README.md); bodies on a prescribed path: [rigidBodyMotion](solid/rigidBodyMotion/README.md) |
| A body that falls or is carried along | [fallingBlock](solid/fallingBlock/README.md) |
| A soft body that deforms | [deformablePad](solid/deformablePad/README.md) |
| Sticky material on a wall | [adhesivePile](solid/adhesivePile/README.md) |
| Air slows a fine powder down | [airImpededHopper](solidFluid/airImpededHopper/README.md), [cylindricalSilo with gas](solidFluid/cylindricalSilo/README.md) |
| Pressure drop, consolidation, onset of fluidisation | [ergunPackedBed](solidFluid/ergunPackedBed/README.md), [consolidatingColumn](solidFluid/consolidatingColumn/README.md), [fluidisationOnset](solidFluid/fluidisationOnset/README.md) |
| Collapse of an aerated column | [fluidisedDamBreak](solidFluid/fluidisedDamBreak/README.md) |
| Hot material in a silo | [hotSiloDischarge](solidFluidThermal/hotSiloDischarge/README.md), [cylindricalSilo, hot](solidFluidThermal/cylindricalSilo/README.md) |
| Metal forming, heat from plastic work | [heatedMetalPunch](solidFluidThermal/heatedMetalPunch/README.md) |
| Heat between gas, grains and walls | [hotAirPackedBed](solidFluidThermal/hotAirPackedBed/README.md), [movingBedHeatedWall](solidFluidThermal/movingBedHeatedWall/README.md), [heatedAirChannel](solidFluidThermal/heatedAirChannel/README.md) |
| A cluster with SLURM, long runs, restart | [clusterRun](solid/clusterRun/README.md) |

Before a long run: build the mesh, look at it, run `celCheck CASE`, and run a coarse mesh
first. Go to a fine mesh only when the coarse one is right. Many of our lost days were long
runs of a case that a two-minute check would have rejected.

## What the solver does

- celFoam solves momentum for a solid on a fixed mesh. Material moves through the cells, and
  the field `alpha` is the share of a cell that is filled.
- Each step has two parts. The Lagrange step moves the material: velocities give the strain,
  the material law gives the stress, the stress gives the acceleration. The remap then carries
  mass, momentum, stress and history back onto the fixed mesh (0013, 0017).
- Everything sits at cell centres. The velocity and the force at a face come from an acoustic
  Riemann solver: the mean of both sides plus a term with the jump between them. That term is
  the numerical damping. It grows with the wave speed, so with the stiffness E. Two of our
  largest errors came from it (see [Flow rules](#flow-rules) and
  [The false stress at silo walls](#the-false-stress-at-silo-walls)).
- The scheme is explicit. The step is limited by the pressure wave through the smallest cell,
  usually 1e-6 to 1e-4 s.
- Stress is positive in tension. Pressures in tables and figures are positive in compression.
- Without gas the void has no pressure and no weight.

## Mesh

**Fine cells over the outlet make the flow rate sure.** With 2.3.0 and the recommended flow
rules the Couto silo (grain 4 mm) gives 121, 121, 127 and 148 kg/s with rows of 4, 8, 12 and
25 mm at the outlet: the same up to two grains, then 5 and 22 % too much. The tank changes by
3 to 4 % and the small cylindrical silo by 3 % when the cells are halved. So use 3 to 5 mm
cells, about one grain, at a silo outlet, and 12 or more across a slot or an outlet radius when
the rate counts; two grains are enough for a first look. Before 2.3.0 coarse cells made the rate
far too low (21 kg/s with 25 mm, 0105; 40 % from 6 to 12 cells, 0146). Those numbers came
from faults that are fixed (0181, 0185, 0191), so do not use them to judge a new run.

**Even rows in the whole cone.** The bed at rest hands its weight from row to row down to the
outlet. A large closed silo with fine rows at the corner only, and rows taller than a third of the
outlet radius near the outlet, had a wall pressure 26 % too high in the upper part of the cone and
30 % too low near the outlet, against a finite element model. With even rows all the way down the
upper part was 8 to 14 % low, the middle within 4 %, and the last half metre above the closed outlet
20 % high. So let the rows grow above the corner, not below it. Rows that start at an eighth of the outlet
radius and grow slowly to the corner do as well: in [largeSilo](solid/largeSilo/README.md) (25 to 80 mm) the wall
pressure at rest is within 3 % of a finite element model, except within half a metre of the corner.

**Let the mesh follow the walls.** Cells parallel to the hopper wall (blockMesh blocks with
curved or inclined sides) are better than a straight mesh cut by the wall. Keep one family of
mesh lines horizontal: the free surface rules work per mesh line, and on a mesh turned by
30 degrees a layer lifts off its slope (0104, 0106).

**Put the STL wall inside the mesh, with cells outside it.** Our silos use a 20 mm STL shell
with about three rows of cells behind it (0107). The rows behind the wall show any leak: the
mass there must stay zero.

**Keep that shell thin, also in a large silo.** In a mesh of the setup tool one mesh line follows the middle of the
shell. With the usual 20 mm the wall stays beside that line, in the same column of cells from the outlet to
the top. With a shell of 150 mm the wall of a large cone crossed three columns at a slant, and the wall pressure
at rest had a dip of a tenth at each crossing. Keep `bufferCell` at half the thickness or less, then the
first column outside the wall lies inside the shell.

**Where the wall passes through a cell matters:**

| Wall position | Result |
| --- | --- |
| Wall cell a little more than half open (52 % in the silo tutorials) | best: same stress on 4 mm and 2 mm cells |
| Wall cell less than half open | the cell is merged with its neighbour; right in the cylinder since 2.3.0, up to 25 % too high in the last 20 mm above a sharp corner |
| Wall exactly on a mesh line | the same error at the corner. A flat STL floor on a mesh line even pumped up the stress and lost density: put it through the middle of a row |

Let STL surfaces reach past the front and back of a plane mesh.

**Other rules**

- Neighbouring cells should differ by less than a factor 1.2. Grading towards a wall of 0.3 to
  0.5 over a whole block is fine.
- In a plane case make the depth of the slice about one cell size. Masses in the log are for
  that depth, not per metre.
- `celCheck` reports the time step, the cell that sets it, cell sizes at the outlet, and jumps
  in size. One bad cell can make the whole run ten times slower.
- Axisymmetric cases are a wedge of a few degrees, one cell deep. They cost a small fraction of
  a 3D run. A 3D quarter of the Couto silo at rest agreed within 1.2 %.

## Material

**Mohr-Coulomb first.** `phi` is the friction angle from the data sheet. Drucker-Prager needs
`fit plane_strain`. The other fits match a triaxial test and are wrong in a hopper: with
`fit compression` the Couto silo ran at 45 kg/s, with `plane_strain` at 86 on the same mesh
(0105).

**Abaqus input has another form.** Abaqus gives beta and psi in the p-q plane and a uniaxial
strength. [conicalSilo](solid/conicalSilo/README.md) shows the conversion: beta 41 degrees is
phi 31.63 degrees here (0159).

| Setting | What we learned |
| --- | --- |
| `E` | Use the measured value for the final run. The step grows as E falls, so ten times softer runs three times faster: good for a first look. With the flow rules below the rate depends on it by a few per cent; without the slow-flow options by a factor of two |
| `nu` | 0.3 gives a horizontal to vertical stress ratio of 0.43 at rest. This, not `phi`, sets the wall pressure before opening |
| `psi` | Keep 0 to 1 degree. A larger dilation angle makes the material swell in the outlet and slows the flow: 60 against 85 kg/s with 5 degrees (0109). flatBottomedBin and wedgeHopper have 2.9 because they repeat a published case |
| `c` | Zero for dry grain. With cohesion the material carries tension up to c/tan(phi) (0054). A narrow outlet then arches; the critical width is Jenike's |
| `mu2`, `I0`, `d`, `rhoS` | The mu(I) law: friction rises in fast flow. Without measurements we use mu2 = tan(phi) + 0.26, a value for glass beads and only a placeholder (0037) |
| `cohesionCurve` | Strength that rises and falls with plastic strain (0159). Softening makes shear bands as thin as the cells, so the result depends on the mesh |
| `capLambda`, `capP0` | Compaction. Needed only if the packing changes, as in fluidisedDamBreak, or if the filling history matters (0113, 0124). [compactionColumn](solid/compactionColumn/README.md) shows it; no silo tutorial uses it |
| `nonlocalA` | Nonlocal friction. Off: it left a notch in the wall stress and did not reduce the mesh dependence (0144) |

**Check a material in a virtual lab test.** [directShear](solid/directShear/README.md) runs a
shear box at three loads and a wall shear test (0220). In plane strain a box returns sin(phi)
with psi 0 and tan(phi) with psi = phi (Davis), never tan(phi) for both. Take the slope of the
tau-sigma line through the loads; shear at 10 mm/s or slower (20 mm/s read 5 to 7 % high), keep
E above 500 times the load, and load through a free platen, not a load patch.

Sources for material values belong in the input file as a comment. Never invent a parameter
to make a curve fit.

## Flow rules

The settings after the material values are rules at the cell faces. They decide how freely the
material flows, and they come in sets. Take a whole set, not single lines.

**The set for sand and grain in tanks and silos** (0185). mu(I) friction (`mu2`, `I0`, `d`, `rhoS`)
with `flowImpedance yes`; `shearCap`, `normalCap`, `spreadLayers` and `fullBlend yes`; and the
slow-flow options `yieldShearJump no`, `slowFlowJump yes`, `fullBlendVoid (0.02 0.2)`.
`rules: recommended` of the setup tool writes exactly this. Used by siloDischarge, siloCohesion,
siloFed, stlSilo, stlHopper, squareSilo3D, hotSiloDischarge, airImpededHopper and the three
cylindricalSilo cases.

**The same with constant friction** (0160). No `mu2` and no `flowImpedance`; `linearWalls yes` if
walls are inclined. Closest to Abaqus and to published runs that use a constant friction angle.
Used by conicalSilo, flatBottomedBin, wedgeHopper and `coutoHopper` with `slowflow`. In a round
silo it discharges about 13 % faster than with mu(I).

**Why the slow-flow options.** The face solver damps every jump in speed with the elastic
impedance, which has nothing to do with material that is yielding. Without the options the rate
of a round silo falls from 0.74 to 0.57 to 0.17 (Beverloo C at E = 0.1, 1 and 10 MPa on 10 mm
cells; measured 0.55 to 0.65); with them it is 0.80, 0.82 and 0.93, and 0.85, 0.86 and 0.90 on 5 mm. The plane hopper of
wedgeHopper gives 0.60 kg/s without them and 1.1 with them, Abaqus 1.18. A small conical
silo in 3D on cubic cells discharges 26 % less than the same silo on a wedge without them, 4.5 % less with them (0232), and the
stress of the cells at a wall alternates from column to column without them (0226). **They need `fullBlend yes`.**
With `slowFlowJump` alone a tank became unstable.

**Older case files** (2.2.3 and before) have the first set without the slow-flow options. They
still run, and faster than in 2.2.3 over rough floors (decision 0191). Add the four lines (`fullBlend yes` and the three options) before you
trust a discharge rate at E above about 1 MPa.

fluidisedDamBreak keeps the solver's own `fullBlendVoid`: it is a collapse, not a silo.

| Rule | Why it exists |
| --- | --- |
| `shearCap` | A face cannot carry more shear than the material's strength. Without it a collapse stops far too early (0023) |
| `normalCap` | The same for the normal stress jump. Without it stiff grains flow slowly (0035) |
| `spreadLayers` | Partly filled top cells spread sideways. Without it the surface is a staircase (0024) |
| `flowImpedance` | Damping from the mu(I) viscosity instead of E where the material flows (0040). Needs `mu2` |
| `fullBlend` | Smooth change between the rules for full and partly filled cells. Without it single cells reach 20 to 66 m/s in a 1 m/s flow (0049, 0105) |
| `yieldShearJump no`, `slowFlowJump yes` | No elastic damping between yielding cells; the remaining normal part scales with the flow speed, a known cure for slow flow in Godunov schemes (0137, 0138) |
| `linearWalls yes` | Velocity and stress follow straight lines up to an inclined wall instead of being constant in the wall cell (0158) |
| `wallLines`, `stressExchange`, `wallPatchExtrapolation` | On by default with the second-order step on every mesh (in 2.3.0 on wedge meshes only; 0203). See [the false stress at silo walls](#the-false-stress-at-silo-walls) |

## Walls, corners and outlets

- Wall friction is an **angle in degrees**, not a coefficient. A coefficient of 0.2 is
  11.31 degrees.
- **Use the real corner.** Between a cylinder and a hopper we once put a 50 mm rounding,
  because it looked smoother. It creates a layer of high stress on the rounding and a dip above
  it, and both are physically right for that shape: the material turning along the curve shears
  at its own strength, the wall holds only its lower friction, and a thin layer carries the
  difference (0157, 0165). The effect grows with the radius and vanishes with a sharp corner.
  The silos we compare with are sharp there, so the tutorials are too.
- Rounding the outlet edge (15 mm in our silos) is fine and keeps the cells well shaped.
- Put the edges of an STL outlet on mesh lines if you can. With the older rules and six cells
  across, edges inside cells cost up to 8 % of the flow; with the recommended rules nothing (0193).
- **An outlet is a mesh side, not a hole in an STL.** It acts as a wall with friction until
  `openTime`, then material leaves and the settling damping stops. Give it a short spout of
  about 20 mm.
- Where an STL wall meets an STL floor the corner cell gets two wall faces, one for each
  direction (0143). A mesh side as the floor is simpler and always right.
- **A wall pushes and never pulls.** Material may lift off it, as sand and metal do. A `symmetryPlane` side holds the
  material: it cannot leave, and it slides without friction.
- Wall adhesion (`adhesion`, STL bodies only) adds to friction for undrained clay (0059) where the material presses
  on the wall, see
  [adhesivePile](solid/adhesivePile/README.md).
- The bottom row of cells at an open outlet carries a false stress peak. Do not read stresses
  there (0155).

## The state before opening

- Fill the silo with material at once and let gravity grow over `gravityRamp` (0.1 s) with
  `damping` on. Do not pour it in from the top: the impact locks in stresses two to three times
  the measured ones (0108).
- Check that it is at rest before the outlet opens: the kinetic energy has died out, the wall
  stress does not change any more, and in the cylinder it follows Janssen.
- `damping` ends by itself when the first outlet opens. If there is no outlet, set it to zero
  once you want real motion.
- A dip in the wall stress just above a sharp corner is real, before and after the opening (0224). The sand beside
  the wall slides straight down there and presses with the least that yielding sand can: about a third of the vertical
  stress. An independent finite element model shows it too. In 2.4.0 it also moved up while the silo stood (0227, 0228).
  The row of cells that holds the corner mixes both sides: judge from the next row on. Its lowest value keeps falling with finer cells, because a sharp corner has no smallest size; the force on the wall
  settles, so compare that. Janssen's formula knows no corner and does not hold there.

## Time step, output, restart and parallel runs

- celFoam sets its own time step. `deltaT` is only a start value; `maxCo 0.4` is the largest
  value we tested (0018). At 0.4 a discharge rate carries up to 1 % from the step size. To compare
  two meshes more closely than that, give both the same step: thin cells make it smaller (0214).
- The flow out of a silo is chaotic. On a wedge with 6 cells across the outlet radius, runs that differ only in the time step scatter by
  2 % in the rate. To compare two settings more closely, run each at several time steps (`maxCo` 0.2 to 0.4) and compare the means (0223).
- `writeControl adjustableRunTime` lands exactly on the write times. Every write is a restart
  point.
- Use `writeFormat binary` for a restart that repeats the run exactly; ascii needs
  `writePrecision 17` (0081).
- To go on with another number of processors, run `reconstructPar -latestTime`, change
  `numberOfSubdomains`, then `decomposePar -latestTime`. Up to 2.3.0 the discharged mass was wrong
  after that, the fields were right (0216).
- `method scotch` works only where OpenFOAM was built with it, which one built by `install.sh` is not. `simple` and
  `hierarchical` always work.
- Each write ends with the file `uniform/celFoamWrite`. If it is missing, the run was killed
  while writing: delete that time folder. The `Allrun` scripts of the setup tool do this
  (0162).
- Long runs get stopped. Write often enough that losing the last piece does not matter, and
  start again from `latestTime`.
- One rank per physical core, and nothing else on those cores. One extra busy process slows a
  four-rank run to a crawl, because all ranks wait for the slowest.
- Runs on 1 and on N cores agree to round-off at first and then drift apart by small amounts,
  because yielding switches amplify the last digit (0080). Compare results, not digits. Cut a
  tall silo into horizontal slabs.

## The four modes: material, gas, temperature

A case is always the material alone plus the files that switch something on. Without these files
celFoam does not solve gas or temperature at all.

| Mode | Files added to the material case | New results | Start from |
| --- | --- | --- | --- |
| Material alone | none | `alpha`, `rho`, `U`, `sigma`, `epsPEq` | [siloDischarge](solid/siloDischarge/README.md) |
| Material and gas | `constant/gasProperties`, `0/p` | `p` (gauge), `qGas`, `phiS`, `phiG`, `k`; with `gasFlow` also `Ug` | [airImpededHopper](solidFluid/airImpededHopper/README.md) |
| Material and temperature, no gas | `constant/thermalProperties` with `model equilibrium`, `0/T` | `T`; with `zehnerSchlunder` also `kBed` | [hotSiloDischarge](solidFluidThermal/hotSiloDischarge/README.md), [movingBedHeatedWall](solidFluidThermal/movingBedHeatedWall/README.md) |
| Material, gas and temperature | both files, `0/p`, `0/T`; for `twoTemperature` also `0/Tg` | all of the above, `Tg` | [cylindricalSilo, hot](solidFluidThermal/cylindricalSilo/README.md), [hotAirPackedBed](solidFluidThermal/hotAirPackedBed/README.md) |

[heatedAirChannel](solidFluidThermal/heatedAirChannel/README.md) is the odd one out: gas and
temperature without any material. The two cases with temperature and no gas stay in the folder
`solidFluidThermal`, because that folder holds everything that uses `thermalProperties`.

**Go from left to right.** Run the material alone first and get it right. Add the gas, compare on
the same mesh, then add the temperature. In this order each difference has one cause.

What acts on what in one step:

1. The material moves and is carried back to the mesh. It feels the gas pressure of the step
   before.
2. The gas pressure is solved with the new positions and the volume that the grains squeezed out
   or opened up (0127, 0128).
3. The temperature is carried with the material and the gas, exchanged between the two and
   conducted (0136).

The temperature does not act back on the material. It acts on the gas only with
`variableGas yes`.

In the setup tool the same modes are the sections `gas:` and `thermal:` of the YAML file; leave
a section out to leave it off.

## Gas in the pores

### Does gas matter in my case?

Decide this before you switch it on. It depends almost only on the grain size, because the
permeability grows with the square of it. The same quartz hopper with gas and dry (0130, 0176):

| Grain size | 4 mm | 1 mm | 0.5 mm | 0.2 mm | 0.1 mm |
| --- | --- | --- | --- | --- | --- |
| Rate with gas over the dry rate | 1.00 | 0.99 | 0.97 | 0.84 | 0.53 |
| Formula for sands (Verghese and Nedderman) | 1.00 | 0.99 | 0.97 | 0.79 | 0 |

Two estimates by hand; `tools/gas_reference.py` has the formulas:

- The time the pore pressure needs to fade over a length H is H^2/c with c = k p0/(mu e), where
  k is the permeability and e the gas fraction. For quartz and H = 0.5 m that is 1.5 s for
  0.1 mm grains, 0.06 s for 0.5 mm and 1 ms for 4 mm. If the material needs much longer than this
  to travel the same length, the gas keeps up and hardly acts.
- Muite's number, the terminal speed of a grain over the outlet speed: above 10 the gas does not
  matter. Below 10 it may; at 8 we saw only 2 %.

### Adding gas to a case that works

1. Write `constant/gasProperties`. Only `rhoP` (density of a grain) and `d` have no default. The
   gas fraction 1 - `rho`/`rhoP` should come out at 0.35 to 0.5. If it does not, one of the two
   densities is wrong: `rho` is the density of the bed with its pores.
2. Write `0/p`. It is the gauge pressure, so the atmosphere is 0. `fixedValue 0` where the
   material or the void meets the open air, `zeroGradient` at walls. An outlet must be
   `fixedValue`; it stays shut for the gas until it opens. Without `0/p` every side is sealed.
3. To blow gas in, make the side `fixedGradient` and name it under `inflow` with a superficial
   speed in m/s. The speed may change with time (`table`). The solver works out the gradient.
4. Run it dry and with gas on the same mesh, and quote the ratio. The absolute rate carries the
   error of the outlet mesh; the ratio carries far less of it.

### Which model

| Setting | Use it for | Remember |
| --- | --- | --- |
| `model poreGas` | silos, hoppers, consolidation, gas through a fixed bed | the void stays at the ambient pressure |
| `model gasFlow` | air in the void matters: blown beds, channels | needs `freeSurface yes`; costs more; the first step after a restart is not exact (0141) |
| `coupled no` | a rigid bed, to check the drag law alone | the material does not feel the gas |
| `poreGas` with `diffusivity` and `frictionOnly yes` | fast collapse of an aerated column | `sigma` is then the total stress, also in the start fields; pressure is carried, gas mass is not conserved (0133) |

Keep `drag ergunWenYu`. All our checks use it. The other laws (`ergun`, `wenYu`, `diFelice`,
`syamlalOBrien`, `beetstra`) agree with their formulas (0132), but no silo was checked with
them.

### Reading the result

- `sigma` is the stress between the grains. The total stress is `sigma` minus `p`. Compare with a
  load cell only after you know which of the two it measures.
- In a flowing hopper `p` is *below* the ambient pressure: the material loosens as it speeds up
  and sucks air in. The pressure rises again towards the open outlet, and this gradient holds fine
  grains back.
- Check the size of the effect with a formula. For sands: rate / dry rate = sqrt(1 - 1.48e-8 m2 / d2)
  (Verghese and Nedderman 1995). For any material, with the pressure gradient G at the outlet from the
  run (negative when it holds the grains back): sqrt(1 + G/(rho g)) (Crewdson). The second fits our
  runs at 0.5 and 1 mm; below that the outlet cells do not resolve G and it gives too low a rate.
- The size of the effect hangs on the dilation angle: 0.2 mm sand flows at 0.98, 0.84 and 0.64 of the
  dry rate with `psi` 0, 1 and 5 deg, because the air has to fill what the loosening opens. It does not
  hang on the mesh or on `E`: 0.84 also on cells half the size and with five times the stiffness, 0.85 with STL walls and a finer outlet.
- For a coarse material the effect is smaller than the scatter of a coarse mesh. The cylindrical
  silo with 4 mm wheat gives 0.996 of the dry rate, Crewdson says 0.993. Do not call that a result.
- `log.celFoam` prints `Pore gas:` with the gas mass and `net in`. Mass minus `net in` must stay
  constant to round-off.

### What we learned the hard way

- **The bed must stay packed.** The grains keep their packed density: a bed that expands opens
  void inside its cells instead of loosening. Up to minimum fluidisation the result follows Ergun;
  beyond it the numbers mean nothing (0135). `Gas lift:` in the log shows the share of the
  material whose weight the gas carries. Above 1 % for longer than 0.01 s it warns. For bubbling
  beds or conveying use a two-fluid solver.
- **A bed without contact stress is at a tipping point.** There round-off decides whether a cell
  yields. In the dam break a change of 1e-13 in E moved the run-out by 10 % and the front speed by
  7 %, but the distance that holds 95 % of the material by 2 % only. Compare such runs by where the
  material is, never by the front alone or cell by cell (0134, 0141).
- **Get the dry case right first.** We could not judge the fluidised dam break until the dry one
  was right. What helped was to read how the published models of that experiment do it, and to do
  the same (0133).
- **A fitted value can hide a fault.** The floor of the dam break was set to 22 degrees because the
  measured 19 let the dry column run too far. The floor friction itself was wrong (0191). With it
  cured, the measured value gives the better result (0192). When a published value fits worse than your
  own, look for the reason before you change it.
- **`pTolerance 1e-4` Pa is enough.** A step then costs 1.4 to 1.5 times a dry one instead of 1.9
  times. Use 1e-9 or less only to compare processor counts (0141).
- **Gas at a free surface** was wrong up to 2.2.3 (decision 0176). The void that a sinking surface
  leaves in its cell filled through the grains, so every sinking bed hung on a false suction: fine
  sand in a hopper came out 27 % slower than dry instead of 17 %. And a trace of grains in a cell
  resisted the gas like a full cell, up to 5 % on the floor pressure of 20 rows. Repeat older runs
  with gas and a moving surface; the finer the grains, the larger the change.
- **To find such an error, take a case whose answer is zero.** A bed of fine sand that falls freely
  in a tube does not loosen, so the gas goes with it and its pressure stays 0. It read -506 Pa. The
  hopper alone showed only a rate that looked reasonable.
- **Gas beside STL walls** was wrong up to 2.2.3: the speed in the cells along the wall by 7 % on
  straight cells and by up to half on leaning ones, and with `variableGas yes` a false pressure
  from inside the wall pushed the bed. Since 2.3.0 a packed channel between STL walls follows
  Ergun's law within 1 % (decision 0175). The hoppers of the setup tool have STL walls. In
  one of them with gas the discharge changed by 0.6 %, the gas pressure at the wall by up to 14 %.
  Repeat older runs where that matters, and all with `variableGas yes`. Make a wall between two
  gas-filled spaces at least two cells thick.
- The gas pressure is solved implicitly and does not limit the step. `gasFlow` can still become
  unstable at a large step. In heatedAirChannel, which has no material, the stiffness is chosen so
  that the step is 4e-5 s; 2e-4 s was unstable (0136).
- Overall, gas costs 1.3 to 2.5 times a dry step, more on very small meshes.

### Not covered

- The force reported on a body holds only the contact with the grains, not the gas pressure.
- We ran the coupled gas only with E of 1 MPa or more. The pore air has a stiffness of its own of
  about p0/e = 0.25 MPa that the time step does not count, so much softer grains are untested.

### Checks, simplest first

| Check | Formula | Case | Agreement |
| --- | --- | --- | --- |
| Pressure drop of a fixed bed | Ergun | [ergunPackedBed](solidFluid/ergunPackedBed/README.md) | 0.01 % |
| Pressure decay under a load | Terzaghi | [consolidatingColumn](solidFluid/consolidatingColumn/README.md) | 0.7 % |
| Onset of fluidisation | Wen and Yu | [fluidisationOnset](solidFluid/fluidisationOnset/README.md) | 2 % |
| Hopper with fine sand | Verghese and Nedderman | [airImpededHopper](solidFluid/airImpededHopper/README.md) | rate with gas / dry 0.84, formula 0.79 |
| Collapse of an aerated column | Roche et al. | [fluidisedDamBreak](solidFluid/fluidisedDamBreak/README.md) | run-out 5.4 column heights on 5 mm cells, measured 5.5 to 6; front 6 % slow |

## Temperature

### What it does and what it does not

- The temperature is carried by the material, conducted through the bed, exchanged with the gas
  and passed through walls, inlets and outlets. Friction, cohesion and stress do not change with
  it, and nothing expands (0136).
- In a silo that empties in seconds, heat moves with the material and hardly by conduction: sand
  conducts over less than 1 mm in 2 s. Temperature then works like a dye that shows which
  material leaves first ([hotSiloDischarge](solidFluidThermal/hotSiloDischarge/README.md)).

### Adding temperature to a case that works

1. Write `constant/thermalProperties`. `equilibrium` gives one temperature per cell and works with
   and without gas. `twoTemperature` gives grains (`T`) and gas (`Tg`) their own and needs the
   gas; use it where gas enters at another temperature than the bed.
2. Give `c` of the grains and the conductivity of the *bed*, not of the grain. Take
   `conductivity constant` with a measured `k`, or `zehnerSchlunder` with `kParticle`, which works
   it out from the packing for a bed at rest. For quartz the grain has 3 W/(m K), the bed 0.25.
3. Write `0/T` in kelvin. `fixedValue` holds a side at a temperature, `zeroGradient` insulates it.
   An inlet needs `fixedValue`: the temperature of the material that comes in. With
   `twoTemperature` do the same in `0/Tg` for the gas.
4. Heat through a wall goes into `walls` of `thermalProperties`: `h` with `Tinf` for a wall that
   loses heat to its surroundings, `q` for a heat flux. For a wall at a fixed temperature with a
   resistance R in between, set h = 1/R. For a steel wall with insulation, put all layers into
   one `h`.
5. Add `variableGas yes` when the gas is hot: density, viscosity and conductivity then follow the
   temperature. At 70 C air is 13 % more viscous. In 4 mm wheat that changes nothing you can
   see. Fine sand feels the air as if its grains were 6 % smaller (drag goes with viscosity / d^2).

### Checking a run

`log.celFoam` prints at each write `Thermal energy`, `Heat in` (through walls), `Heat carried in`
(through inlets and outlets, negative when it leaves) and `Energy balance`.

- The balance is round-off, about 1e-14 of the thermal energy, in all modes. Anything larger is an
  error. (Up to 2.2.3 gas under a free surface or through an outlet left 1e-5: the heat did not go
  with exactly the gas that moved, decision 0176.)
- Cells without material show `voidT`. Mask them with `alpha` before you average or plot. With
  `poreGas`, `TgVoid` (default `voidT`) is also the temperature of the air drawn in from there.

### What we learned the hard way

- **Use the limiter `MC`,** the default. `superbee` keeps a front sharper (2 cells instead of 5)
  but turns a smooth profile into steps: the local Nusselt number was 20 % off.
- **Shorten slow problems by scaling.** A moving bed at 10 mm/s would take minutes to simulate.
  movingBedHeatedWall runs 100 times faster with a `c` 100 times smaller: the Peclet number and
  with it the dimensionless answer stay the same. hotAirPackedBed does the same with the speed of
  the heat front. This works because temperature does not act on the flow.
- **Work out the front speed first.** Gas at a pore speed u heats a bed at the speed
  u e rho_g c_g/(e rho_g c_g + (1 - e) rho_s c_s), less than a thousandth of u in sand. Choose
  the run time from it.
- **STL walls are insulated.** Heat passes only through sides of the mesh. If the silo wall loses
  heat, make it a side of the mesh, as cylindricalSilo does.
- The layer of air between a wall and the grains next to it is not in the solver. Add it as a
  resistance, in `h` or afterwards (movingBedHeatedWall).
- The exchange between grains and gas is solved exactly within each cell, and conduction takes
  smaller steps by itself if it must. Neither sets the time step.
- `plasticHeating` turns friction work into heat. In a silo that is about 1e-5 K.
- A restart continues the heat balance from the first start (`<time>/uniform/heatTransfer`); keep
  that file with the fields.

### Checks

| Check | Formula | Case | Agreement |
| --- | --- | --- | --- |
| Hot gas into a cold bed | Schumann | [hotAirPackedBed](solidFluidThermal/hotAirPackedBed/README.md) | 0.5 % |
| Moving bed along a heated plate | Adapa et al. | [movingBedHeatedWall](solidFluidThermal/movingBedHeatedWall/README.md) | 0.5 % |
| Air between plates | Graetz, Nu 7.54 | [heatedAirChannel](solidFluidThermal/heatedAirChannel/README.md) | 1 % |
| Silo wall that loses heat | h dT A | [cylindricalSilo](solidFluidThermal/cylindricalSilo/README.md) | 0.7 % |

`tools/thermal_reference.py` has the formulas.

## Judging a result

**Compare with theory every time.** A formula on the plot shows an error at once that ten
simulations beside each other hide.

| Quantity | Compare with | Tool |
| --- | --- | --- |
| Wall stress in a cylinder | Janssen | `tools/conical_silo_theory.py`, `tools/silo_reference.py` |
| Wall stress in a cone | Walters, Nedderman | `tools/conical_silo_theory.py` |
| Mean stress in the lower half of a flowing cone | Jenike's radial stress field | `tools/conical_silo_theory.py --radial` |
| Flow rate | Beverloo. Its constant is uncertain, so it gives a range: 110 to 131 kg/s for the Couto silo | READMEs of the silo tutorials |
| Force on a footing | Prandtl, 2 + pi | [stripFooting](solid/stripFooting/README.md) |
| Gas and temperature | Ergun, Terzaghi, Wen and Yu, Schumann, Graetz | `tools/gas_reference.py`, `tools/thermal_reference.py` |

**Average before you compare.** When an outlet opens, stress waves run through the silo. In a
small silo they move every stress by up to 30 % up and down with a period of 15 ms, out of
step between two runs. Compare means over at least one period: we use 20 outputs over 20 ms.
We rejected good changes and accepted bad ones by looking at single moments.

**Look at the single cells.** Smoothed pictures (ParaView's point data) hide one-cell errors.
Draw cell values. `tools/cell_map.py` draws each cell in one colour. Then plot stress over
the distance from the wall at a few heights.

**Check the bookkeeping first.** In this order:

1. Mass: filled + fed - discharged stays constant to round-off.
2. Leaks: no material behind the walls.
3. Density against pressure: `tools/density_check.py CASE`. A full cell that is denser than its pressure says holds
   material that was packed in without resistance. Below 1 % is fine. This one check found the faults behind decisions
   0181, 0187 and 0188; stress and flow rate had looked right.
   In very soft sand (`E` 0.1 MPa, chosen for a large time step) a single cell may read a little over 1 % for a moment: the sand is
   compressed by 3 to 8 % there, and density and stress are carried along separately. A fault shows as a patch of cells, or grows with time.
4. Largest velocity: the same size as the outlet velocity.
5. Rest state against Janssen.
6. Flow rate against Beverloo.
7. Wall stress during flow against theory, averaged.
8. The same on a finer mesh.

**Test every setting alone, and check that it reached the solver**: its value in the dictionary of the case, and its line in the log.
We first calmed the hopper of a large silo with two settings together and explained the effect by the new one. Run alone, the old one
did all of the work and the new one nothing, and it was taken out again (0236). It came to light because the setup tool had written the
new one as 0, and the runs were just as calm.

A check without any reference: turn mesh, gravity, walls and bodies by 30 degrees, set `secondOrder no;` and compare.
Until rounding has grown (a few hundred steps in flowing sand) both runs must agree (`tests/test_turned_mesh.sh`, 0190).

**Is a difference of a few per cent real?** Repeat both runs three or four times with gravity changed a little, such as
`(0.01 -9.81 0)` or `(0 -9.805 0)`. airImpededHopper then repeats its rate within 0.2 % with 0.2 mm sand and within 1 % with
4 mm grains. Before the last corrections the 4 mm runs scattered by 7 %, and one pair looked as if air slowed coarse grains.

**When you compare with another code or a paper,** use the same averaging. The published
Abaqus wall stress of conicalSilo is a mean over about 100 mm of wall. Our peak looked wrong
until it was averaged in the same way. Compare the boundaries too, not only the material. Abaqus's
copper bar on a rigid plate is a bar whose foot is held in its plane, so its foot stays flat. On a wall that
only pushes, the edge of the foot lifts off, and the part on the plate is a quarter narrower.

**Say what is not right.** Each README lists the gaps that remain. Give the limit, the value
and the difference. Never loosen a limit so that a check passes.

## Symptom, cause, cure

| What you see | Usual cause | What to do |
| --- | --- | --- |
| Flow rate far too low | coarse outlet cells; `fit` is not `plane_strain`; `normalCap` missing; default damping with stiff grains | 3 to 5 mm outlet cells; check the set of flow rules; compare two values of E |
| Flow stops though the outlet is open | cohesion or an outlet below the critical width: this can be real | compare with Jenike's width; run with `c 0` |
| Single cells at 20 m/s or more | partly filled cells | `fullBlend yes` |
| The outflow of a stiff tank rises as it empties, or a tank fed with its own outflow fills up | elastic damping between flowing cells: the case has no slow-flow options | the whole [set for silos](#flow-rules), above all `slowFlowJump yes` with `fullBlend yes` (0237) |
| Stress in the hopper of a large silo swings by half its mean and more while it empties | the silo rules leave a hundredth of the normal damping between flowing cells, so pressure waves hardly fade | `slowFlowMin 0.1` (0236), and compare averages over a second or more |
| Run blows up while settling | tiny cells; an STL that is not closed or overlaps another; wall on a mesh line | `celCheck`, `surfaceCheck`; move the wall by half a cell |
| Two parallel runs at a time on one computer, each many times slower than alone | Open MPI tied both to the same cores | `export OMPI_MCA_hwloc_base_binding_policy=none` before `mpirun`, not in a cluster job; cases written since 2.5 have it (0239) |
| Material behind the wall | STL not closed, or it ends inside the mesh; an inlet wider than the silo | `surfaceCheck`; extend the STL past the mesh; end the inlet inside the wall |
| Material hangs in the air or packs under the inlet | settling damping holds the feed, or versions before 2.3.0 | version 2.3.0 or later; `dampingStart` only after the fill (0172) |
| The falling stream has gaps or does not speed up | thin streams were treated as solid slabs before 2.3.0 | version 2.3.0 or later (`looseFall`, 0173); compare with U = sqrt(v^2 + 2 g h), alpha = v/U |
| Material is too dense where it lands, without pressure | no contact across a hair of void (before 2.3.0): a cell was filled beyond what it holds | version 2.3.0 or later (0180) |
| Single cells in a flowing silo jump to many times the weight of the column for a few milliseconds, or material shoots out of the heap | the same: a cell with 0.1 % void was not in contact with a neighbour that closed in on it (before 2.3.0) | version 2.3.0 or later (0180). Look at every step (`postProcessing`, largest stress and speed), not at a few pictures: averages do not show it |
| Single cells above an outlet are up to 18 % too dense, without pressure; stiff material flows more slowly than soft | a cell with a gap on two sides counted it twice and kept too much material (before 2.3.0) | version 2.3.0 or later (0181) |
| Cells at a free surface, in a thin fast layer or beside a moving body are several per cent too dense, without pressure | a cell squeezed from two sides used its empty space twice; what a turning body took was not felt (before 2.3.0) | version 2.3.0 or later (0187, 0188); `tools/density_check.py` |
| A film of cohesive material creeps along a smooth wall or body, or its stress is at the strength though nothing touches it | what slid past it across a gap sheared it (before 2.3.0) | version 2.3.0 or later (0187) |
| Material runs too far over a rough floor, or the cell at the floor is faster than the ones above it | the floor passed on the shear stress of the cell instead of its own friction (`flowImpedance` before 2.3.0) | version 2.3.0 or later (0191). Check: a flat layer on a floor smoother than the material slows at g tan(delta) (`tests/test_sliding_layer.sh`) |
| Metal that deforms and turns stays cold though `plasticHeating` is on | the turning of the stored strain counted as negative work (before 2.3.0) | version 2.3.0 or later (0189); compare each cell with `beta (sigma_y e + H e^2/2)/(rho c)` |
| A run changes when an STL part moves by 1e-9 m | its face lies on a mesh line, or it touches the material in that step; STL coordinates have seven digits | place faces off the mesh lines; for exact comparisons use an OBJ file, which keeps all digits (0190) |
| Pressure under the inlet rises without end | the silo is full and the inlet goes on pushing | `maxPressure` in `inlets`, a few hundred Pa |
| One column of cells at the wall in another colour | see [the next section](#the-false-stress-at-silo-walls) | version 2.3.0 or later; sharp corner; wall cells more than half open |
| The run stops with `sigFpe` in `capShear`, always at the same step | zero divided by zero on a face that yields and carries next to no shear (up to 2.4.0) | a version after 2.4.0 (0225) |
| The wall stress turns back towards a sharp corner like a fish hook: its peak lies many cells below the corner, and it rises just above the corner; more so the longer the run | the wave damping also moved a steady stress along the wall (up to 2.3.0) | version 2.4.0 or later (0206); finer cells at the corner. A dip just above the corner is real, at rest and while the silo empties (0224) |
| The dip above the corner sits three or more rows too high and fills slowly while the silo stands | a term against the errors of motion acts at rest too, and a memory of 100 wave crossings (up to 2.4.0) | a version after 2.4.0 (0227, 0228) |
| The whole wall of a closed silo reads about 10 % more than Janssen or a finite element model | gravity came on faster than the bed can follow | `gravityRamp` of 4 H/c or more (0229) |
| The force on a slow pile, punch or footing in clay falls by a quarter or more on half the cells | the stress smeared faster than the clay moved (up to 2.3.0) | version 2.4.0 or later (0206) |
| Adhesion on a wall adds much less than adhesion x area | nothing presses the material on the wall, so it has lifted off; a wall never pulls | look at the stress normal to the wall and at the void beside it; [adhesivePile](solid/adhesivePile/README.md) shows a case with full contact |
| High stress on a rounded corner | real for that shape | model the real corner |
| Wall pressure at rest twice too high | filled from the top, or gravity without ramp and damping | start with a full silo and `gravityRamp` |
| Round silo with a flat floor empties 25 to 50 % faster than measured | a continuum fills the outlet to its edge, real grains leave a ring empty; shear bands are only as wide as the cells; air is left out (0205) | outlet up to 50 grains wide: draw it 1.5 grain diameters smaller; finer grains: calibrate on one measured rate, same cells across the outlet; below 0.5 mm add the gas |
| Pressure in a steep cone at rest 30 to 40 % above a measurement | the model, not the solver: independent finite elements give the same; filling in layers takes off about a quarter of it, the rest is open (0204) | use the pressures in discharge, which are higher and agree |
| Wall pressure wrong by a constant factor | the friction coefficient was entered where an angle belongs | convert it: atan(coefficient) in degrees |
| Two runs differ after a while | round-off at yielding switches | compare averages; see (0080) |
| Restart does not repeat the run | ascii with few digits; a write cut short | binary; delete the incomplete time folder |
| Very small time step | one small or flat cell | `celCheck` names it |
| `Gas lift` warning | the gas carries the bed | outside the valid range (0135) |
| Gas has no effect at all | `coupled no`; coarse grains; `d` in mm instead of m | compare the time H^2/c with the time of the flow |
| Stop at the start: outlet must be `fixedValue` in `0/p` | the gas needs a pressure outside | `fixedValue 0` on the outlet |
| Pore pressure grows and never leaves | the bed has no free surface and no side with `fixedValue` in `0/p` | open the side where the gas may leave |
| Temperatures are far off at a wall | `q` with the wrong sign, or a temperature given in C | `q` is positive into the material; kelvin everywhere |
| `Energy balance` grows | an inlet without `fixedValue` in `0/T`; with gas, a version up to 2.2.3 (0176) | give the inlet a temperature; use 2.3.0 or later |

## The false stress at silo walls

This took us five days, and the way there is as useful as the result.

**What was seen.** On fine meshes the column of cells at an STL wall had a strong colour in the
stress plots and the next column did not. A real stress profile does not jump in one cell.

**What it was.** Several things on top of each other, which is why each single fix failed:

| Cause | How it was shown | Cure |
| --- | --- | --- |
| Nothing evens out the vertical stress of two neighbouring columns. It does not act on the face between them, so a tiny error stays and grows | term by term trace of one run: 0.06 mm/s velocity difference is enough, because a strain error of 2.5e-5 is 0.3 kPa at E = 10 MPa | `stressExchange` (0168), as used in particle codes for granular flow |
| Cells cut to less than half are merged with a neighbour and got one flat stress | seven wall positions on the same mesh | `wallLines` (0167): the stress follows a line inside the merged pair |
| The cell at the hopper corner had two wall directions and one velocity | two cases with identical cells, restarted from the same state, compared after 0.2 ms | one wall face at corners below 60 degrees (0170) |
| A wrong wall distance in tall, leaning cut cells | the 1 mm mesh blew up | width from the cell volume (0166) |
| Our own 50 mm rounding | the same silo with radii from 0 to 100 mm | sharp corner (0157, 0165) |

The rules for the corner cell and the wall distance are always on. `wallLines`,
`stressExchange` and the stress extrapolation at mesh side walls (`wallPatchExtrapolation`) are on
by default with the second-order step on every mesh since decision 0203 (in 2.3.0 on axisymmetric
meshes only); off the wedge the extrapolation stays off without gravity and the exchange off with
pore gas, unless given, because in a fluidising bed the exchange tips a stress drop in the near-empty
top row that then depends on the number of processors. In a plane hopper the first two columns then agree within 3 % along most of the
straight wall (without them up to 23 % off); in a 3D silo on cubic cells the wall cells carry the
stress of the cells inside within 3 % at every open fraction (without them 10 to 13 % more). A
mesh side wall without the extrapolation reads 7 % high in the first columns of a plane hopper.
In plane flow the stress just above the corner swings by +-40 % from one moment to the next:
judge it in the mean over 20 ms, never at one moment.

A 3D silo on cubic cells cut by an STL cone discharges about a quarter less than the axisymmetric
wedge on the same cells (0203, work package SC.19); use the wedge for round silos until that is
solved.

**What did not help:** a higher order at the wall alone, velocities at the mesh points
(`nodalStrain`), a staggered scheme (`lagrangeScheme staggered`), merging fewer cells, and blaming
the material law because it has no length scale. These settings still exist for study. Leave them at
their defaults.

**What we judged wrongly:** we first rejected `stressJumpVelocity` and `stressJumpTime` because
with them the stress dips just above a sharp corner. The dip is real while the silo rests: a finite
element model has it too (0206). Our reference then was celFoam itself on finer cells, with the
same fault in it. Compare with a code or a formula that shares nothing with yours.

**Fish hooks: the peak at the corner spreads with time (0206).** The face solver adds a velocity
from the stress difference of two cells. It damps waves, but at a steady stress step it never
ends and moves the stress along the wall in every time step: the peak below the corner sinks and
wanders down, and the stress just above the corner rises. The reach grows with run time and with
the number of wave crossings of a cell, so small silos and short runs hardly show it; a large silo
does before the outlet opens. The lasting part now stays out of the strain where it is larger than
the real speed differences, at rest and in creep (`stressJumpVelocity 0; stressJumpTime 100;
stressJumpAcross yes; stressJumpShare 0.1`, the defaults). In 2.4.0 a spread over two to
three cells was left; the two points below remove most of it.
- Ask how long a filter needs to learn that something lasts. 2.4.0 took 100 wave crossings, however slowly the load came, and in
  that time the old fault went on. Now the memory gets short where the lasting part is large beside the slip between the cells (`stressJumpCatchUp`, 0228).
  Only while the bed settles: in a hopper that flows the same rule changed the outflow by 3 % for some grain sizes and not for others, and in a bed that
  stands nothing is new to learn (0233, below).
- A term that cures an error made by motion must rest where nothing moves (`quietSpeed`, 0227). The exchange of the stress between
  columns and the damping of a zigzag carried real stress from the corner to the rows above it for as long as the silo stood. To find it, restart one saved state with one term off
  at a time: minutes each. One place needs all of the exchange at rest: the column of cells at the axis of a wedge. The velocities of cells at rest are not
  zero but alternate. They cancel at the faces, but not in the hoop strain u/r, and there the stress drifts.
- Two cells do not make a zigzag. A dip just above a corner beside a peak just below it looks like one, and a rule that takes it for one
  flattens real stress. Ask whether it goes on in the next cells. But a real zigzag must go at rest too: with nothing left to damp it the vertical
  stress of a bed on graded cells went up and down by 5 % from column to column (`test_graded_wall.sh`).
- Sand at rest that yields makes small differences grow when nothing damps them. Under the edge of an inlet that pressed on a full box a pattern three to four
  cells wide grew within half a second, in a symmetric case. What damps it is the long memory of the lasting part: a memory that is always short follows the
  pattern and leaves it alone (0233). A damping that acts on everything at rest stopped the pattern too, but carried real stress away from a corner (14 % low) and let
  dry sand run out 2 % faster. A symmetric case whose stress is not symmetric shows such a fault early: compare the left half with the right.
- A rule that switches when a cell is "full" must give the same on both sides of the switch. A void of 1e-12 of a cell decided between two ways to take the strain that
  differ on leaning cells, so the last digit of the fill moved the stress by 3 Pa in some steps, and runs on one and two processors drifted apart (0234). One pair
  of runs that agrees proves little: change the density in its last digit and compare several.
- The corner looked right and all tests of it passed, while three tests elsewhere failed. After a change of the scheme run every test, not
  only those of the fault you cure, and do it before you hand the program on.
- Two faults can hide each other in a test. Gravity in 0.1 s made the bed of the test silo overshoot and read 10 % high on all of the wall; the smear
  took 10 % away below the corner, where the test looked. Look at the whole wall, not only at the place of interest. Rule for the start:
  `gravityRamp` of at least 4 H/c, or a damping above pi c/H (0229); the mesh check of the setup tool says so.
- How to find such a fault: hold the case still and plot the stress at two times. At rest nothing
  may change.
- It is not only silos. The same drift pressed stiff clay against a slow pile and held a cohesive
  plug less firmly than it should: the force on a pile of 50 mm at 0.1 m/s was 38 % too high on 10 mm
  cells, and right on 5 mm cells. Wherever the material moves more slowly than the stress difference of two
  cells over (2 rho c), a few mm/s to cm/s, versions up to 2.3.0 smear the stress.
- The damping has a second task: a stress that goes up and down from cell to cell exerts no net force on
  a cell, so nothing else takes it away. The first form of the fix cut the damping there too, and
  beside a thin sliding band the blocks built up such a stress until they broke (0207, corrected before 2.4.0). Whoever changes
  the face solver runs `tests/test_corner_creep.sh` and `tests/test_slip_band.sh`: one shows too much
  damping, the other too little.
- One fault can hide another. An inlet with `maxPressure` that could only move in, not out, was pumped up by
  every small wave; the drift leaked that pressure away, so its test passed until the drift was gone (0208).
- A check that fails after a change is not always about the change. The rising bed of `tests/test_fluidisation.sh` missed its limit because one
  floor cell gained speed and did not move, a fault as old as the rule (0209). Print the few cells where it starts, then build the smallest case.
- A memory at a face needs an end (0212). It must turn with a wall that turns, go when the stress is gone, and move on with material that flows. Without
  that, sand beside a turning box lost density, and very soft sand did not run empty. Run all tests before the long tutorials: five places were found that way.
- A formula can be the wrong reference. Janssen's pressure does not hold within about 0.15 m above the corner of Couto's silo: the bed sinks into the cone and presses less on
  the wall there. The old step agreed with the formula because it had spread the dip away. A finite element model with the same strength law settled it.
- Whatever changes the stress outside the material law must also move the material that belongs to that pressure. `stressExchange` did not, and single
  cells became 1 to 2 % too light or too dense while stress and flow looked right (0210). `python3 tools/density_check.py CASE` finds
  such a fault in seconds; run it on every new case.
- Change the stress before the material law, never after it. What `stressExchange` added at the end of the step left a pull of 0.3 Pa in sand
  that began to fall. That is too little to see, but it hung on the last digit, and one and two processors then gave rates 2 % apart (0210).
  To find such a place: run the case twice with gravity changed by 1e-14 and look for the first step and cell where the two differ.
- Where a rule gives a cell or a ghost cell another stress, give it the density of that stress too. `wallLines` did not, and cells beside
  sloping STL walls were up to 3 % too light while soft material flowed (0211). To find which rule it is, switch them off one by one.
- Look at the axis too. `stressExchange` left out the first two columns beside the axis, because it took the axis for a missing neighbour. In
  discharge the vertical stress of the axis column then drifted to 1.4 times that of the next one (0222). A rule that counts neighbours or
  compares face areas needs a check of its own in a wedge: the axis cell has no inner face, and the next cell's outer face is twice the inner one.
- "Round-off" is not an explanation until you know what makes it grow. A still layer differed by 4e-9 between one and two processors, and for a month we
  blamed the tip of the yield cone. Written step by step, the difference began in one cell: the limiter of the transport step took the last
  digit of two equal neighbours for a slope and switched off the real gradient (0213). Now the two runs agree to 5e-15.
- When a result moves a lot after such a change, do not call it a step back before you know the true
  value: halve the cells with the old and the new version and see which one stays (here the new one).
- Our first cure cut that part everywhere. It was right at rest, but silos on coarse cells then
  discharged 6 to 10 % more slowly. A fix is done only when the cases it was not made for still agree
  with their references.

**What remains:** the last 20 mm above a sharp corner, in the first column only, when the wall
sits in an unusual place. The error spans about five cells, so it halves with the cell size.
Plane hoppers have it too.

## Finding an error in the solver

1. **Describe it in numbers**: which cells, which stress component, when does it start.
2. **Use the saved data first.** Most questions are answered by results that already exist.
3. **Change one thing at a time**, and always keep a run with the old setting beside it.
4. **Find a case with a known answer**: a layer at rest, rigid rotation, a formula.
5. **The pair test.** Build two cases with identical cells that should give the same result,
   restart both from the same state and compare after a few steps. The cell where they first
   differ is where the error is. Seconds instead of hours, and it found the corner error.
6. **Trace the terms** in one cell: strain, material law, transport, merging. Add them up over
   a millisecond and see which one makes the difference.
7. **Test long enough.** Several cures looked right after 0.02 s and failed at 0.1 s.
8. **Ask what others do.** Published schemes for slow flow and for granular particle codes had
   the answer to our two hardest problems.
9. **Write the failing test first**, then the fix. Note what was tried in `docs/decisions/`,
   also when it failed.

Be careful with the sentence "this is a property of the model". We wrote it about the wall
stress (0155, 0156), and most of the effect was an error of the scheme and of our own geometry.
Check such a claim with another code that uses the same model.

## Limits and open questions

- The last 20 mm above a sharp corner (see above).
- The wall rules of 2.3.0 are tested in flow on axisymmetric and plane hoppers, not in 3D.
- With a dilation angle of 5 degrees the conical silo flows 3 to 5 % slower than in Abaqus, with 1 degree
  3 to 5 % faster.
- Two of the eleven load-cell checks of the Couto silo are outside the measured band with
  Drucker-Prager, four with Mohr-Coulomb.
- Up to 2.3.0 the Mohr-Coulomb stress peak at a sharp hopper corner was higher than theory and reached the cells above
  the corner (Couto silo, 12 mm cells: 26 against 22 kPa, and up to 23 against 12 above it). It was the spreading of
  0206: 2.4.0 gives 22 kPa, and 16 in the first cell above. Drucker-Prager gives 21, theory 20.
- Footings on sand read too high (0095, 0096). On clay they are 7 % low with 10 cells across
  the footing and right with 20.
- Shear bands are as thin as the cells: their pattern does not converge.
- The discharge of a round silo rises as the cells get smaller: Beverloo's constant 0.80, 0.85 and 0.98 with 3,
  6 and 12 cells across the outlet radius (measured: 0.55 to 0.65; published mu(I) calculations also end above it).
  With 12 cells the core falls freely for a while, because the shear bands around it are as thin as the cells.
  In a plane tank 5 instead of 10 mm cells raise it by 3 to 4 % (0185).
- Temperature does not act on the flow, and gas needs a packed bed. The force on a body
  leaves out the gas pressure.

## Where things are

| Looking for | Place |
| --- | --- |
| What a setting does | the comments in the tutorial files; `docs/manual/case-setup.html` |
| Equations | `docs/manual/theory-*.html` |
| Why something is the way it is | `docs/decisions/` |
| State of the work, next steps | `docs/STATUS.md`, `docs/work-packages.md` |
| How to work on the code | `CLAUDE.md`, `docs/MANAGEMENT.md` |
| Checks behind each tutorial | `tests/test_*.sh`, long ones in `tests/manual/` |
| Mesh and case checks | `celCheck CASE` |
| Comments in the files written by the setup tool | `tools/celsetup/explain.py` |

In an installed copy, `celfoam tutorials DIR` copies this folder; `docs/` and `tests/` are in
the folder of the installation.

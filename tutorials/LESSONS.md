# What we learned: a guide for the next agent

This page is for a Claude agent (or an engineer) who starts with celFoam and has none of our
history. It collects what we found while building and validating the solver: which settings
matter, why the tutorials are set up as they are, how to tell a good result from a bad one,
and which ideas were tried and failed. Written for version 2.3.0 (December 2026).

Numbers in brackets such as (0107) are decision notes: `docs/decisions/0107-*.md` in the
[repository](https://github.com/szamani-source/cel-solver/tree/main/docs/decisions). Each one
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
9. [Gas in the pores](#gas-in-the-pores)
10. [Temperature](#temperature)
11. [Judging a result](#judging-a-result)
12. [Symptom, cause, cure](#symptom-cause-cure)
13. [The false stress at silo walls](#the-false-stress-at-silo-walls)
14. [Finding an error in the solver](#finding-an-error-in-the-solver)
15. [Limits and open questions](#limits-and-open-questions)
16. [Where things are](#where-things-are)

## Where to start

Copy the tutorial that is closest to the job and change it. Do not write a case from an empty
folder. The setup tool (`celfoam setup`) writes complete cases from a short YAML file, with
the same comments as the tutorials.

| The job | Start from |
| --- | --- |
| Is the installation sound? | [smokeBox](solid/smokeBox/README.md) (seconds) |
| Conical silo, wall pressure and flow | [conicalSilo](solid/conicalSilo/README.md); against measured pressures: [coutoHopper](solid/coutoHopper/README.md) |
| Flat-bottomed silo or bin | [cylindricalSilo](solid/cylindricalSilo/README.md); with standing zones and softening strength: [flatBottomedBin](solid/flatBottomedBin/README.md) |
| Plane tank with a slot | [siloDischarge](solid/siloDischarge/README.md), written by the setup tool: [setupPlaneTank](solid/setupPlaneTank/README.md) |
| Plane wedge hopper | [wedgeHopper](solid/wedgeHopper/README.md) |
| Cohesive material, arching | [siloCohesion](solid/siloCohesion/README.md) |
| Material fed while it discharges | [siloFed](solid/siloFed/README.md) |
| Walls from CAD (STL) | [stlSilo](solid/stlSilo/README.md), [stlHopper](solid/stlHopper/README.md) |
| A body pushed into the material | [stripFooting](solid/stripFooting/README.md); bodies on a prescribed path: [rigidBodyMotion](solid/rigidBodyMotion/README.md) |
| Air slows a fine powder down | [airImpededHopper](solidFluid/airImpededHopper/README.md), [cylindricalSilo with gas](solidFluid/cylindricalSilo/README.md) |
| Pressure drop, consolidation, onset of fluidisation | [ergunPackedBed](solidFluid/ergunPackedBed/README.md), [consolidatingColumn](solidFluid/consolidatingColumn/README.md), [fluidisationOnset](solidFluid/fluidisationOnset/README.md) |
| Collapse of an aerated column | [fluidisedDamBreak](solidFluid/fluidisedDamBreak/README.md) |
| Hot material in a silo | [hotSiloDischarge](solidFluidThermal/hotSiloDischarge/README.md), [cylindricalSilo, hot](solidFluidThermal/cylindricalSilo/README.md) |
| Heat between gas, grains and walls | [hotAirPackedBed](solidFluidThermal/hotAirPackedBed/README.md), [movingBedHeatedWall](solidFluidThermal/movingBedHeatedWall/README.md), [heatedAirChannel](solidFluidThermal/heatedAirChannel/README.md) |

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

**The cells over the outlet set the flow rate.** In the Couto silo the rate went from 21 kg/s
with 25 mm cells at the outlet to 85 with graded cells and 106 to 124 with 3 to 5 mm cells
(0105). Refining only near the walls changed almost nothing. In a small cylindrical silo the
rate rose by 40 % from 6 to 12 cells across the outlet radius, and by 5 % from 12 to 30
(0146). So use 3 to 5 mm cells at a silo outlet, and never fewer than 12 across a slot or an
outlet radius when the rate counts.

**Let the mesh follow the walls.** Cells parallel to the hopper wall (blockMesh blocks with
curved or inclined sides) are better than a straight mesh cut by the wall. Keep one family of
mesh lines horizontal: the free surface rules work per mesh line, and on a mesh turned by
30 degrees a layer lifts off its slope (0104, 0106).

**Put the STL wall inside the mesh, with cells outside it.** Our silos use a 20 mm STL shell
with about three rows of cells behind it (0107). The rows behind the wall show any leak: the
mass there must stay zero.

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
| `E` | Use the measured value for the final run. The step grows as E falls, so ten times softer runs three times faster: good for a first look. With the default flow rules the rate depends on E (see below), so say which E a result used |
| `nu` | 0.3 gives a horizontal to vertical stress ratio of 0.43 at rest. This, not `phi`, sets the wall pressure before opening |
| `psi` | Keep 0 to 1 degree. A larger dilation angle makes the material swell in the outlet and slows the flow: 60 against 85 kg/s with 5 degrees (0109). flatBottomedBin and wedgeHopper have 2.9 because they repeat a published case |
| `c` | Zero for dry grain. With cohesion the material carries tension up to c/tan(phi) (0054). A narrow outlet then arches; the critical width is Jenike's |
| `mu2`, `I0`, `d`, `rhoS` | The mu(I) law: friction rises in fast flow. Without measurements we use mu2 = tan(phi) + 0.26, a value for glass beads and only a placeholder (0037) |
| `cohesionCurve` | Strength that rises and falls with plastic strain (0159). Softening makes shear bands as thin as the cells, so the result depends on the mesh |
| `capLambda`, `capP0` | Compaction. Needed only if the packing changes, as in fluidisedDamBreak, or if the filling history matters (0113, 0124). No silo tutorial uses it |
| `nonlocalA` | Nonlocal friction. Off: it left a notch in the wall stress and did not reduce the mesh dependence (0144) |

Sources for material values belong in the input file as a comment. Never invent a parameter
to make a curve fit.

## Flow rules

The settings after the material values are rules at the cell faces. They decide how freely the
material flows, and they come in sets. Take a whole set, not single lines.

**Set 1: mu(I) flow, the general choice for tanks and silos** (0050).
`mu2` with its companions, `shearCap yes`, `normalCap yes`, `spreadLayers yes`,
`flowImpedance yes`. Add `fullBlend yes` in silos with fine outlet cells.
Used by siloDischarge, siloCohesion, siloFed, hotSiloDischarge, airImpededHopper and
the three cylindricalSilo cases. stlSilo and stlHopper use it without `normalCap`.

**Set 2: constant friction with the slow-flow options** (0160).
No `mu2` and no `flowImpedance`; `shearCap`, `normalCap`, `spreadLayers`, `fullBlend yes`,
`fullBlendVoid (0.02 0.2)`, `yieldShearJump no`, `slowFlowJump yes`, `linearWalls yes`.
Used by conicalSilo, flatBottomedBin, wedgeHopper and `coutoHopper` with `slowflow`.

**Which one?** Set 2 is closest to Abaqus and to the published silos, because it removes the
numerical damping from slow flow. The default face solver damps with the elastic impedance,
which has nothing to do with material that is yielding. In a plane hopper this damping
let the flow fall from 1.06 to 0.45 kg/s when E rose from 0.1 to 10.7 MPa; with set 2 it is
1.0 to 1.1, as in Abaqus. Set 2 is not the default, because it is checked on slow flow only
and because stlSilo gives a lower rate with it (50 against 71 kg/s per metre at full
stiffness). **Always use it with `fullBlend yes`.** With `slowFlowJump` alone the same tank
became unstable.

fluidisedDamBreak is a mix: `mu2` and `flowImpedance` from set 1, `yieldShearJump no` and
`slowFlowJump yes` from set 2, because a fast collapse needs both.

| Rule | Why it exists |
| --- | --- |
| `shearCap` | A face cannot carry more shear than the material's strength. Without it a collapse stops far too early (0023) |
| `normalCap` | The same for the normal stress jump. Without it stiff grains flow slowly (0035) |
| `spreadLayers` | Partly filled top cells spread sideways. Without it the surface is a staircase (0024) |
| `flowImpedance` | Damping from the mu(I) viscosity instead of E where the material flows (0040). Needs `mu2` |
| `fullBlend` | Smooth change between the rules for full and partly filled cells. Without it single cells reach 20 to 66 m/s in a 1 m/s flow (0049, 0105) |
| `yieldShearJump no`, `slowFlowJump yes` | No elastic damping between yielding cells; the remaining normal part scales with the flow speed, a known cure for slow flow in Godunov schemes (0137, 0138) |
| `linearWalls yes` | Velocity and stress follow straight lines up to an inclined wall instead of being constant in the wall cell (0158) |
| `wallLines`, `stressExchange` | On by default on wedge meshes. See [the false stress at silo walls](#the-false-stress-at-silo-walls) |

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
- **An outlet is a mesh side, not a hole in an STL.** It acts as a wall with friction until
  `openTime`, then material leaves and the settling damping stops. Give it a short spout of
  about 20 mm.
- Where an STL wall meets an STL floor the corner cell gets two wall faces, one for each
  direction (0143). A mesh side as the floor is simpler and always right.
- Wall adhesion (`adhesion`) adds to friction for undrained clay (0059).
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
- A smooth dip in the wall stress just above a hopper before opening is real. An independent
  finite element model shows it too.

## Time step, output, restart and parallel runs

- celFoam sets its own time step. `deltaT` is only a start value; `maxCo 0.4` is the largest
  value we tested (0018).
- `writeControl adjustableRunTime` lands exactly on the write times. Every write is a restart
  point.
- Use `writeFormat binary` for a restart that repeats the run exactly; ascii needs
  `writePrecision 17` (0081).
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

## Gas in the pores

- Gas matters when the grains are fine. Permeability grows with the square of the grain
  diameter, so air holds back 0.2 mm sand (54 against 74 kg/s per metre in
  airImpededHopper) and hardly touches 4 mm wheat (cylindricalSilo).
- `model poreGas` keeps the void at ambient pressure and is enough for silos.
  `model gasFlow` also solves the air in the void; use it for blown beds and channels.
- The gas works only while the bed stays packed (0135). Above minimum fluidisation the result
  is meaningless. `liftCheck` prints a warning. For bubbling beds use a two-fluid solver.
- The gas pressure is solved implicitly and does not limit the time step.
  `pTolerance 1e-4` Pa is enough (0141).
- `sigma` is the effective stress between the grains. Total stress is sigma minus p.
- Check with Ergun for a fixed bed, Terzaghi for consolidation, Wen and Yu for minimum
  fluidisation. `tools/gas_reference.py` has the formulas.

## Temperature

- Temperature follows the flow and does not act back on it: no thermal stress, no change of
  friction (0136).
- `equilibrium` has one temperature per cell. `twoTemperature` lets grains and gas exchange
  heat; use it when hot gas is blown through a cooler bed.
- STL walls are insulated. Heat passes through mesh sides only.
- Use the limiter `MC`. `superbee` turns smooth profiles into steps: the local Nusselt number
  was 20 % off with it.
- `log.celFoam` prints an energy balance at each write. It must stay at round-off.

## Judging a result

**Compare with theory every time.** A formula on the plot shows an error at once that ten
simulations beside each other hide.

| Quantity | Compare with | Tool |
| --- | --- | --- |
| Wall stress in a cylinder | Janssen | `tools/conical_silo_theory.py`, `tools/silo_reference.py` |
| Wall stress in a cone | Walters, Nedderman | `tools/conical_silo_theory.py` |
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
3. Largest velocity: the same size as the outlet velocity.
4. Rest state against Janssen.
5. Flow rate against Beverloo.
6. Wall stress during flow against theory, averaged.
7. The same on a finer mesh.

**When you compare with another code or a paper,** use the same averaging. The published
Abaqus wall stress of conicalSilo is a mean over about 100 mm of wall. Our peak looked wrong
until it was averaged in the same way.

**Say what is not right.** Each README lists the gaps that remain. Give the limit, the value
and the difference. Never loosen a limit so that a check passes.

## Symptom, cause, cure

| What you see | Usual cause | What to do |
| --- | --- | --- |
| Flow rate far too low | coarse outlet cells; `fit` is not `plane_strain`; `normalCap` missing; default damping with stiff grains | 3 to 5 mm outlet cells; check the set of flow rules; compare two values of E |
| Flow stops though the outlet is open | cohesion or an outlet below the critical width: this can be real | compare with Jenike's width; run with `c 0` |
| Single cells at 20 m/s or more | partly filled cells | `fullBlend yes` |
| Run blows up while settling | tiny cells; an STL that is not closed or overlaps another; wall on a mesh line | `celCheck`, `surfaceCheck`; move the wall by half a cell |
| Material behind the wall | STL not closed, or it ends inside the mesh | `surfaceCheck`; extend the STL past the mesh |
| One column of cells at the wall in another colour | see [the next section](#the-false-stress-at-silo-walls) | version 2.3.0 or later; sharp corner; wall cells more than half open |
| High stress on a rounded corner | real for that shape | model the real corner |
| Wall pressure at rest twice too high | filled from the top, or gravity without ramp and damping | start with a full silo and `gravityRamp` |
| Wall pressure wrong by a constant factor | the friction coefficient was entered where an angle belongs | convert it: atan(coefficient) in degrees |
| Two runs differ after a while | round-off at yielding switches | compare averages; see (0080) |
| Restart does not repeat the run | ascii with few digits; a write cut short | binary; delete the incomplete time folder |
| Very small time step | one small or flat cell | `celCheck` names it |
| `Gas lift` warning | the gas carries the bed | outside the valid range |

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

The rules for the corner cell and the wall distance are always on. `wallLines` and
`stressExchange` are on by default on axisymmetric meshes only. On plane and 3D meshes
`wallLines yes;` and `stressExchange 0.05;` in `constant/materialProperties` switch them on. In
a plane hopper the first two columns then agree within 3 % along the straight wall.

**What did not help:** a higher order at the wall alone, velocities at the mesh points
(`nodalStrain`), a staggered scheme (`lagrangeScheme staggered`), removing the stress jump from
the velocity (`stressJumpVelocity`, `stressJumpTime`; it cures the cone but makes a false dip
above the corner), merging fewer cells, and blaming the material law because it has no length
scale. These settings still exist for study. Leave them at their defaults.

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
- With a dilation angle of 5 degrees the flow is about 10 % below Abaqus.
- In the flat-bottomed bin the flow is about 15 % lower at the measured stiffness than at the
  ten times softer one that the tutorial uses.
- stlSilo gives a lower rate with the slow-flow options.
- Two of the eleven load-cell checks of the Couto silo are outside the measured band.
- Footings on sand read too high (0095, 0096). On clay they are 8 % low with 10 cells across
  the footing and 2 % low with 20.
- Shear bands are as thin as the cells. The flow rate converges, the pattern of bands does not.
- Temperature does not act on the flow, and gas needs a packed bed.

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
the [repository](https://github.com/szamani-source/cel-solver).

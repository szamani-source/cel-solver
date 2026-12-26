# siloDischarge: Sia's target tank (T0)

A 2D rectangular tank of granular material empties through a small opening in its floor.
The material settles under gravity for 0.3 s with the outlet closed, then the outlet
opens and the material flows out for 2 s.

## What this case teaches

- The basic discharge: fill at once, let gravity grow with damping, open the outlet, compare
  with Beverloo. Every silo case follows this order.
- It uses the flow rules for tanks and silos (mu(I) friction and the slow-flow options). Take
  the set as a whole: single lines of it give wrong rates.
- The outlet is only 6 cells wide. With cells half the size the rate changes by 1 % at 0.1 MPa and
  8 % at 10 MPa. In a round silo it changes more; compare two meshes before you trust a rate.
- One 10 mm run scatters by up to 2 % from round-off alone. Compare means of several runs
  before you call a change an improvement.
- `rate_vs_E.py` shows how to test whether a result depends on the stiffness.

More: [flow rules](../../LESSONS.md#flow-rules), [judging a
result](../../LESSONS.md#judging-a-result).

## Setup

| | |
| --- | --- |
| Tank | 0.40 m wide, filled to 0.60 m, outlet 0.06 m wide in the middle of the floor |
| Material | rho 1800 kg/m3, E 10 MPa (T0), nu 0.3, Mohr-Coulomb phi 35 deg, c 0 |
| Friction | mu(I): mu_s = tan 35 = 0.70, mu_2 = 0.96, I0 0.279, grains 1 mm (placeholders, decision 0037) |
| Flow rules | the set for tanks and silos (decision 0185): mu(I) with `flowImpedance`, `shearCap`, `normalCap`, `spreadLayers`, `fullBlend` and the slow-flow options |
| Walls, floor | friction 20 deg; outlet closed (20 deg) until 0.3 s |
| Mesh | 10 mm square cells, 40 x 62, one cell deep |

## Numerics

- Explicit Lagrange step plus remap onto the fixed mesh (decision 0013): MUSCL-Hancock
  face states with an acoustic Riemann solver, Jaumann stress rate (Hughes-Winget),
  time step from the CFL limit with `maxCo 0.4` (`system/controlDict`).
- Remap: unsplit, face based; default limiters (MC for the main fields, superbee for the
  plastic history, decision 0017).
- Material plus void with the free-surface rules (decisions 0021-0028); the flow rules for
  tanks and silos: mu(I) friction with `flowImpedance`, `shearCap`, `normalCap`, `spreadLayers`,
  `fullBlend` and the slow-flow options `yieldShearJump no`, `slowFlowJump yes`,
  `fullBlendVoid (0.02 0.2)` (decision 0185).
- Settling: gravity ramps in over 0.1 s (`gravityRamp`) and the velocity is damped at
  250 1/s (`damping`) until the outlet opens (decision 0020). The outlet is a wall with
  friction until `openTime`, then an outflow face (decisions 0026, 0027).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # tools/setup_openfoam.sh installs it
./Allwmake                                          # from the repository root, once
cd tutorials/solid/siloDischarge
./Allrun          # E = 10 MPa, about 7 minutes on one core
./Allrun 0.1      # softer material, about 40 s
./Allrun 10 4     # on 4 processors
python3 plot.py   # snapshots.png, mass.png, rate.txt (needs numpy, matplotlib)
./Allclean
```

The fields (alpha = material fraction, U, sigma, rho) are written every 0.05 s and open
in ParaView (`touch silo.foam; paraview silo.foam`). The mass left in the tank is printed
in `log.celFoam` at each write; `plot.py` turns it into the steady rate.

## Expected results

![Snapshots](snapshots.png)

The outlet opens at 0.3 s. A fast stream forms above the outlet (dark). First the whole bed
sinks; then a funnel forms that narrows with time, the sand in the corners comes to rest, and a
crater opens in the surface: the funnel flow of a tank with a flat floor.

![Mass in the tank](mass.png)

After a short start the tank empties at a steady rate (the Beverloo regime, rate
independent of the fill height): 74.4 kg/s per metre of depth here (C = 0.90;
run of 2026-12-26 with 2.3.0).
The tank holds 432.0 kg per metre at opening and 67 % of it at 2.3 s.

### Rate against stiffness

![Rate against E](rate_vs_E.png)

Each point is the mean of three runs that differ only in round-off (bars: the range).
The tank (blue) gives 89.5 / 79.9 / 74.1 kg/s/m at 0.1 / 1 / 10 MPa, and runs that differ
only in round-off lie within 2 %. The rate of a real bed hardly depends on E. Here it falls by
7 % from 1 to 10 MPa and by 11 % from 0.1 to 1 MPa. Part of the last step is real for such a
soft material: at 0.1 MPa the bed is several per cent denser under its own weight. So use a soft E to try things
out, and at least 1 MPa for a number you report. With 2.2.3 and its flow rules (orange) a
single 10 MPa run could land anywhere from 52 to 68: cells above the outlet that lean two ways
were filled too densely and slowed the stiff materials (decisions 0181, 0185).

Beverloo constant C = rate / (rho sqrt(g) D^1.5) is 0.90 to 1.08, below the 1.45 of
the continuum mu(I) papers (Staron et al. 2014, Zhou et al. 2017, see
`docs/spec/validation-references.md`). Those used a friction of 0.32 to 0.38 against
0.70 here, so a slower flow is expected.

On 5 mm cells (one run each) the rate is 89 kg/s/m at 0.1 MPa and 80 at 10 MPa: finer cells change the soft
tank by 1 % and bring the stiff one 8 % closer to it.

`rate_vs_E.py` redraws the plot from the numbers of `tests/manual/test_discharge_scatter.sh`, run with
`CEL_EXTRA_MATERIAL='normalCap yes; fullBlend yes; fullBlendVoid (0.02 0.2); yieldShearJump no; slowFlowJump yes;'`.

## Dictionaries first used here

All in `constant/materialProperties` (commented there): `freeSurface`, the mu(I)
entries `mu2`, `I0`, `d`, `rhoS`, the switches `shearCap`, `spreadLayers`,
`flowImpedance`, `normalCap`, the `walls` friction list and `outlets` (friction, `openTime`). In
`system/controlDict`: `gravityRamp` (s) and `damping` (1/s, until the outlet opens).

## Restarting a run (WP 6.2a)

celFoam writes, with the fields of each write time, `<time>/uniform/eulerianSolid`
(discharged and fed mass, wall face velocities) and, when there are bodies,
`<time>/uniform/rigidBodies` (pose, velocities, element state). To continue a run, set
`startFrom latestTime;` in `system/controlDict` (and a later `endTime`) and run celFoam
again; in parallel, run it on the processor directories as before. The restarted run
matches the continuous one bit for bit when the fields are written exactly: use
`writeFormat binary;` (this tutorial writes ASCII with 8 digits, which restarts
correctly but parts from the continuous run in the last digits).

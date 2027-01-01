# 0224 The dip just above a sharp corner is real in discharge too

Date: 2027-01-01. Status: accepted. Follow-up of 0206 and 0212. No change of the solver.

## Context

Just above the corner between a cylinder and a cone the pressure on the wall is lower than further up. For the silo at rest 0206
and 0212 settled that this is real. For the silo that empties it was open: published measurements have no sensor closer than some
95 mm to the corner, and the cut of the lasting stress-jump velocity (0206) was a suspect, because the bed slides slowly there.

## What was compared

The small silo of `tests/alignment/cut_wall_checks.py`: radius 0.2 m, outlet radius 0.08 m, cone at 34.3 degrees, sharp corner,
Drucker-Prager with a friction angle of 30.17 degrees, wall friction 0.2. Wall pressure in the column beside the wall:

- celFoam in discharge: mean from 0.081 to 0.1 s after the opening, one value per millisecond, because the waves of the opening move the pressure by 30 % with a period of 15 ms.
- Finite elements (`tests/validation/silo/rest_fe.py --silo small --emptying 0.75`): the same bed at rest, then the floor of the
  outlet goes down by 0.75 mm so slowly that there are no waves. It shares no code with celFoam.

"Missing force" is the pressure above the dip less the pressure in it, summed over the height: the part of the wall load that the dip takes away.

| Discharge | cells | above the dip [kPa] | lowest [kPa] | at [mm] | 90 % again at [mm] | missing force [N/m] |
| --- | --- | --- | --- | --- | --- | --- |
| celFoam | 8 mm | 1.64 | 1.32 | 17 | 31 | 6.8 |
| celFoam | 4 mm | 1.66 | 1.26 | 22 | 29 | 9.7 |
| celFoam | 2 mm | 1.57 | 1.24 | 14 | 19 | 5.9 |
| celFoam, step of 2.3.0 (`stressJumpVelocity 1`) | 4 mm | 1.73 | 1.24 | 17 | 30 | 12.6 |
| celFoam, `stressExchange 0` | 4 mm | 1.63 | 1.29 | 22 | 29 | 8.3 |
| celFoam, STL wall | 4 mm | 1.56 | 1.15 | 17 | 22 | 8.4 |
| Finite elements | 8 mm | 1.37 | 0.88 | 12 | 27 | 4.6 |
| Finite elements | 4 mm | 1.41 | 0.90 | 6 | 20 | 5.7 |
| Finite elements | 2 mm | 1.41 | 0.91 | 5 | 16 | 5.2 |

At rest the lowest pressure is 1.11, 0.95 and 0.80 kPa in celFoam and 0.90, 0.77 and 0.63 kPa in the finite element model on 8, 4 and 2 mm cells,
against 1.2 kPa above the dip in both.

The finite element result does not depend on how the corner node is treated (normal of the wall, of the cone or the mean of both), is the same with a
fillet of 30 mm and with the Mohr-Coulomb law, and holds in the silo of `tutorials/solid/conicalSilo`.

## Why there is a dip

The bed turns into the cone at the corner. Beside the wall just above it the sand slides straight down and nothing squeezes it, so it
presses on the wall with the least that yielding sand can. With the wall slipping, that is 0.34 times the vertical stress for this sand
(`k_cylinder` in `tools/conical_silo_theory.py`). The finite element model has 0.35 there, celFoam on 2 mm cells 0.38. Slice theories (Janssen,
Walters) know no corner and do not contain it.

## What comes from the cells

- On coarse cells the dip reaches higher than it is, and its lowest point lies too far above the corner. It takes some 100 cells across the radius to place it.
- The lowest value does not settle at rest, because a sharp corner has no smallest size. It falls with finer cells in the finite element model too.
- The force on the wall settles. Compare that, or the mean over a height, and not the lowest cell.

## Decision

The default step stays. 0206 is not the cause: with the step of 2.3.0 the dip is as deep in discharge, and at rest that step hides a dip that is real.
`rest_fe.py` has the options `--emptying` and `--silo small`, so that the comparison can be repeated.

## Limits

The finite element run is slow flow on the mesh of the start, without waves and without the change of density of flowing sand. No measurement is
known closer than some 95 mm to a corner.

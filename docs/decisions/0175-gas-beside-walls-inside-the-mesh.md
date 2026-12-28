# 0175 Gas pressure in cells inside a wall

2026-12-25, WP F.10

## Context

A cell that lies wholly inside an STL wall or a body holds no gas. Its pressure kept the value it had at the
start, usually 0. Closed faces let no gas through, so we took this to be harmless.

It was not. The pressure gradient of the open cell beside the wall is a sum over all its faces, and it read the
closed neighbour's pressure. The gradient enters

- the correction of the flow through leaning (non-orthogonal) faces,
- the size of the gradient in the inertial part of the drag law, on any mesh.

A second fault added to it when a case has temperature and `variableGas yes`: when the temperature of a cell
changes, its pressure is rescaled so that it keeps its gas. Cells inside the wall were rescaled too. A silo filled
at 70 C with 20 C around it had 17 kPa or -42 kPa inside the wall, and material at rest beside it was pushed to
0.13 m/s.

A third: where a wall cuts a face of an `inflow` patch, the gas came in through the whole face.

Found on the fed Couto silo with gas and temperature (0172, 0173), whose wall cells showed 172 K. The case files
of the gas tutorials have no STL walls, but the hoppers of the setup tool do (also the `celSetup.yaml`
of `airImpededHopper`). LESSONS.md said that no reference check existed.

## Decision

1. `poreGas::mirrorCovered`: the pressure of a cell without open space is the mean of the gas cells beside it, as
   for the stress (0030) and the temperature (0136). Set before each iteration of the gas solve and after each
   change of the pressure. These cells are ghosts: they are not solved for and do not count in the convergence.
2. In `poreGas` (no gas flow in the void) void cells do not count in that mean: a thin wall between the bed and
   the void mirrors the bed. In `gasFlow` both sides count.
3. Cells without open space are not rescaled with the temperature.
4. The mean temperature of such a cell counts only neighbours that hold material. An empty one counted as 0 K.
5. `inflow` brings gas in through the open part of a cut face only.

## Results

`tests/test_gas_stl_walls.sh`, a packed channel between STL walls against Ergun's law, 5 mm cells:

| Case | Speed off, before | Now | Pressure off, before | Now |
| --- | --- | --- | --- | --- |
| straight cells | 6.9 % | 0.00 % | 1.3 % | 0.00 % |
| cells leaning by 22 deg | 56 % | 0.8 % | 11 % | 0.1 % |
| the same, inflow given | 46 % | 0.6 % | 33 % | 0.6 % |

`tests/inlet/silo_inlet_checks.py`, check 12: the hot silo at rest has at most 6 Pa of gas pressure (42 kPa before).

The hopper with gas written by the setup tool (`airImpededHopper/celSetup.yaml`, STL shell), before and after:
discharge 39.3 and 39.0 g in 0.35 s (0.6 %), gas pressure beside the wall -650 and -759 Pa (14 % of the largest).

## Consequences

- Runs with gas and STL walls change: every hopper with gas from the setup tool (its flat-bottomed silos have mesh walls). Repeat those of 2.2.3 or
  older when the gas pressure near the wall matters, and all that had `variableGas yes`.
- Runs without STL walls or bodies, and runs without gas, do not change.
- A wall of one cell between two gas-filled spaces at different pressure (`gasFlow`) mirrors the mean of both.
  Make such walls two cells thick or more.

# 0222: The exchange of the stress along the faces reaches the axis

Date: 2026-12-31. Status: accepted. Work package SC.21 (follow-up of 0168 and 0210).

## Context

Sia's run of `conicalSilo` with 2.4.0 showed a fault in the column of cells on the axis: in discharge its vertical stress is
higher than that of the next column, 1.23 times at 0.75 s and 1.42 times at 1.0 s, 0.6 m above the outlet (0.1 m above the
corner). Our own run gives the same numbers. Speed, radial stress, hoop stress and shear stress are smooth there, and at rest
the two columns agree within 1 %. Nothing in the flow makes a step of one cell.

The vertical stress does not act on the face between two columns. Small differences of speed therefore let it drift apart, and
`stressExchange` is there to hold the columns together (0168). It works with the second difference of the stress along the
row of cells and leaves out every cell that has a neighbour on one side only. Beside the axis that left out two columns:

- the axis cell, because it has no inner face;
- the second column, because the test for "neighbours on both sides" compares the areas of the two sides, and in a wedge the
  outer side of that cell is twice as large as the inner one.

With nothing in either cell there was no exchange between the first and the second column at all, in every axisymmetric case
since 2.3.0. Before 2.3.0 there was none anywhere.

## Decision

- On a wedge mesh the side areas are taken at the cell's own radius, V/|S1 + S2| over its two wedge sides, before they are
  compared and averaged. Those of a uniform mesh are then equal, as on a plane mesh.
- The axis is not a missing neighbour. No stress passes it, as across a mirror, and the axis cell takes part.
- The distance between two cells is that between the middles of their widths. A parabola about the axis, the smooth shape
  there, then has the same second difference in every cell and is left alone.

Plane and 3D meshes do not change. In a wedge the terms of the third and later columns change by about h^2/(4 r^2).

## Result

`tests/test_axis.sh`: 1 kPa more in the axis column than in all others. After 400 steps the axis column is 7 % of that apart
from its neighbour, before 100 %. The columns follow the exchange written out ring by ring within 0.011 %; the sum is kept
to 3e-14; a parabola is left alone to 8e-12; one column on each of four processors gives the serial result to 5e-15.

`conicalSilo`, continued from the opening at 0.5 s with the corrected solver (4 processors). Vertical stress of the axis
column over that of the next one, mean over 50 mm of height:

| Time | y 0.6 m, before | now | y 0.7 m, before | now | y 0.8 m, before | now |
| --- | --- | --- | --- | --- | --- | --- |
| 0.75 s | 1.22 | 1.03 | 1.08 | 1.00 | 1.05 | 1.00 |
| 0.9 s | 1.20 | 1.02 | 1.10 | 1.00 | 1.06 | 1.00 |
| 1.0 s | 1.40 | 1.01 | 1.19 | 1.00 | 1.10 | 1.00 |

Over all ten output times from 0.55 to 1 s the ratio is 0.99 to 1.04 from 0.6 to 1.5 m, 0.98 to 1.05 from 0.2 to 0.4 m (the
cone), and 0.92 to 1.01 at 0.5 m, just above the corner (0.94 to 0.97 before), where the stress really rises outward. In the
last 0.1 m above the outlet the vertical stress is close to zero and the ratio says nothing.

Against theory (Janssen in the cylinder, Walters in the cone, `tools/conical_silo_theory.py`, 136 kg/s): vertical stress
averaged over the section and over 0.7 to 1 s, at 0.6, 0.8 and 1.0 m: 10.8, 10.0, 9.0 kPa (before 10.8, 10.0, 9.0); theory
10.9, 10.1, 9.1. The exchange moves stress between columns and leaves the mean alone, as it must.

The rest of the silo does not notice: 89.6, 124.9, 134.3 and 136.0 kg/s at 0.1 to 0.4 s after the opening (before 89.6,
124.9, 134.2, 136.1), peak wall stress over 100 mm 24.4 kPa at 0.55 s (24.5) and 25.0 kPa at most (24.7), at the same
height.

## Ruled out on the way

- The wider position rule `faceStatePosition` takes the axis cell for half as wide as it is. It is off by default, so it
  cannot be the cause.
- In a rod that hangs in a tube the shear stress of the axis cell is 23 % too high (10 Pa, with 530 Pa at the side of the rod),
  all other columns are right within 1 %, and the force on the face beside it is right. It does not act on the vertical stress. Not changed.

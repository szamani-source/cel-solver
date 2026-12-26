# 0194: The Taylor bar on the wedge is compared with its foot held on the plate, as in the reference

Date: 2026-12-26. Status: accepted (Sia chose it over a new reference with a foot that may lift). Work package 3.7j (follow-up). Changes the set-up of 0063 and 0098.

## Context

With decision 0187 (no shear across a gap) `test_taylor_wedge` turned red: the foot of the copper bar is 4.66 mm wider than
at the start on 0.2 mm cells, 22 % less than the 6.006 mm of the Abaqus benchmark (limit 20 %; 4.96 mm before 0187). On finer
cells it got worse, not better:

| Cells | Widening of the row on the plate | Widest row, and its height |
| --- | --- | --- |
| 0.2 mm | 4.66 mm | 4.84 mm at 0.3 mm |
| 0.133 mm | 4.18 mm | 5.34 mm at 0.6 mm |
| 0.1 mm | 3.73 mm | 5.60 mm at 0.85 mm |

A result that moves away from its reference on finer cells is a fault or a different problem. Here it is a different problem:
the edge of the foot lifts off the plate.

- The benchmark ("Impact of a copper rod") does not model a plate. It sets the axial displacement of the foot to zero and says
  that a contact pair is needed if separation is expected. The foot cannot lift.
- A wall of celFoam pushes and never pulls, so the foot may lift.
- Our finite element body (`hex8Body`, 6 x 6 x 60, no code in common with the Eulerian side), with the foot held: widening
  5.84 mm, foot flat. With a plate that only pushes: the edge lifts. At 60 of the 80 microseconds it is 0.94 mm above the plate at
  a radius of 8.7 mm, and the foot touches the plate up to 6.5 mm. celFoam on 0.1 mm cells at the end: 0.85 mm, 8.8 mm, 6.9 mm.

Before 0187 the plate dragged the edge of the foot along across the gap. That hid the difference.

## Decision

The plate of `tests/taylorwedge/taylor_wedge_checks.py` is a symmetry plane: no axial displacement, no friction, as in the
reference. Cells, limits and the kind of the checks stay.

## Results

| | 0.4 mm | 0.2 mm | Extrapolated | Reference | Limit |
| --- | --- | --- | --- | --- | --- |
| Shortening | 12.51 mm | 13.03 mm (-0.6 %) | 13.56 mm | 13.11 mm | 5 % |
| Widening | 4.38 mm | 5.23 mm (-12.9 %) | 6.08 mm (+1.3 %) | 6.006 mm | 20 %, extrapolated 10 % |

Before 0187, with the plate that only pushes: 5.01 mm (-16.5 %), extrapolated 6.37 mm (+6 %).

## Consequences

- An impact on a real plate has a lifted edge. Use a wall for that, and at least ten cells across the height of the lip.
- A symmetry plane is the wall that holds: use it to repeat a run whose nodes are fixed.

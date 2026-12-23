# 0158: Strain from the material velocity; straight lines in the cells at walls

Date: 2026-12-22. Work package SC.5. Corrects point 3 of decision 0157.

## Context

The Couto silo with our 50 mm rounding shows a layer of high stress, one to two cells wide,
along the cone wall (decision 0157). Sia: high stress at the transition is expected, its
presence in a single row of cells is not; look at how the scheme handles the angle and the
rounding. Two errors were found.

1. **Wall cells.** At an inclined or curved wall the reconstruction took the cell value for
   the missing side. Test with a known answer: material turning rigidly along the rounding
   (`tests/test_wall_turning.sh`). It has no strain in the plane, but the wall cells read
   about 0.4 of the turning rate as squeeze and shear, on mesh-patch and STL walls and on
   both meshes. In the silo that is 0.7 to 1.2 1/s; the real rates are 0.1 to 0.5 1/s.
2. **Face velocity.** The acoustic Riemann solver moves a face with the mean velocity plus
   the stress difference over the impedance. The second part is 2 to 8 mm/s near the cone
   wall, as large as the real velocity differences in the slow flow, and it went into the
   strain. The material is at yield, so a small strain error gives a large hoop stress error.

Other codes (read 2026-12-22): solids4foam (explicit cell-centred solid, OpenFOAM) and Fierro
(LANL, explicit axisymmetric) take the strain from displacements or velocities only and put
the damping in the force only. explicitSolidDynamics (OpenFOAM) has the stress difference in
the strain, as we had; it is made for impact.

## Decision

Both parts are options, off by default (see "Why off by default").

- `linearWalls` (default no): velocity and stress in the cells at walls lie on straight
  lines through their open neighbours (`eulerianSolidWallLines.C`), for any wall direction:
  mesh-patch wall values, covered ghost cells, mixing groups (momentum and mass-weighted
  stress unchanged), the immersed wall face at its own centre, and cut faces at the centre of
  their open part.
- `stressJumpVelocity` (default 1, the old scheme): the part of the acoustic velocity correction that
  enters the strain and the volume change, on faces between full cells and along sliding
  walls. The face force keeps the full Riemann damping. 0.02 and not 0 because a small part
  still damps cell-to-cell oscillations (with 0 the shear stress showed them).

## Why off by default

With 0.02 in every cell, 13 tests of the first CI shard failed; elastic waves became
unstable. The limits stay, so the general scheme stays: both parts are for study only.

Cutting the term only in yielding cells was tried and dropped. The wave, discharge, cohesion
and leaning-STL tests passed, but the collapse on a leaning mesh, the inlet density and the
steel footing left their limits, and on the 4 mm silo, 0.05 s after opening, the wall cell
stood out more than with the old scheme (hoop stress at 0.43 m 48 and 31 kPa in the first two
12 mm averages; old scheme 37 and 31).

## Results

The silo results below were made with 0.02 in every cell.

Turning test, largest false strain rate over the turning rate:

| Case | Before | Now |
| --- | --- | --- |
| 4 mm, mesh patch | 0.39 | 0.004 |
| 4 mm, STL | 0.25 | 0.004 |
| 12 mm, mesh patch | - | 0.060 |
| 12 mm, STL | - | 0.025 |

Silo at rest with STL walls (`tests/test_stl_wall_rest.sh`): creep 0.0022 and 0.0079 mm/s
(limit 0.01), wall stress +1.3 and +2.0 % of the mesh-wall silo (limit 6 %). Its two control
runs, which must show the defects of decisions 0142 and 0143, set the old scheme explicitly:
the new one hides those defects.

Couto silo, 4 mm, 50 mm rounding, STL wall, restarted from the resting state of the old
scheme (prototype of this change), 0.2 s after opening. Wall cell (0 to 4 mm) over the next one:

| Height | Pressure, before | Pressure, now | Hoop stress, before | Hoop stress, now |
| --- | --- | --- | --- | --- |
| 0.40 m | +15 % | +2 % | | |
| 0.42 m | +21 % | +4 % | +30 % | +4 % |
| 0.44 m | +23 % | +8 % | +31 % | +10 % |

The low column at the cylinder wall is gone too, and the wall cell no longer slides faster
than its neighbours in the cone. Discharge 0.1 to 0.2 s after opening: +3 %.

Couto silo, 12 mm, corrected scheme from the start of the filling: no strip in the cone; wall
pressures during discharge within 3 % of the old scheme (GA1 -5 %); discharge +2 %; at rest
GA0 13.5 kPa (11.9 before, 8.6 to 9.6 measured) and GA1 4.6 kPa (5.05 before, 4.0 to 4.5).

Mesh check: 4 mm results averaged over the 12 mm cells show that the peak at the end of the
rounding is in the old scheme too (45 kPa in the wall cell at 4 mm, 38 at 12 mm), so the
correction does not make it.

Tried and dropped: a velocity correction from only the part of the stress difference that a
straight line through the neighbours does not explain (wall cell stands out more, 12 mm); the wall correction alone (layer unchanged in the silo); damping force cut
to 10 % (stresses near the wall collapse and turn noisy).

## Open

- At the end of the rounding (0.46 m) the hoop stress peaks in two or three wall cells, 41 to
  43 kPa on both meshes and with both start states. High stress is expected there; the shape
  of the peak is not converged (three cells along the curve on the 12 mm mesh).
- The diagonal bands above the transition are stronger than with the old scheme.
- The bottom row at the outlet is a separate problem.

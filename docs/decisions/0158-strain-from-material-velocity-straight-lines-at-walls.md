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

- `linearWalls` (default yes): velocity and stress in the cells at walls lie on straight
  lines through their open neighbours (`eulerianSolidWallLines.C`), for any wall direction:
  mesh-patch wall values, covered ghost cells, mixing groups (momentum and mass-weighted
  stress unchanged), the immersed wall face at its own centre, and cut faces at the centre of
  their open part.
- `stressJumpVelocity` (default 0.02): the part of the acoustic velocity correction that
  enters the strain and the volume change, on faces between full cells and along sliding
  walls. The face force keeps the full Riemann damping. 0.02 and not 0 because a small part
  still damps cell-to-cell oscillations (with 0 the shear stress showed them).

## Results

Turning test, largest false strain rate over the turning rate:

| Case | Before | Now |
| --- | --- | --- |
| 4 mm, mesh patch | 0.39 | 0.004 |
| 4 mm, STL | 0.25 | 0.004 |
| 12 mm, mesh patch | - | 0.060 |
| 12 mm, STL | - | 0.025 |

Couto silo, 4 mm, 50 mm rounding, STL wall, restarted from the resting state of the old
scheme (prototype of this change). Pressure of the wall cell (0 to 4 mm) over the next one:

| Height | 0.1 s, before | 0.1 s, now | 0.15 s, before | 0.15 s, now |
| --- | --- | --- | --- | --- |
| 0.40 m | +13 % | +1 % | +14 % | +3 % |
| 0.42 m | +17 % | +3 % | +19 % | +4 % |
| 0.44 m | +16 % | +8 % | +19 % | +8 % |

Tried and dropped: the wall correction alone (layer unchanged in the silo); damping force cut
to 10 % (stresses near the wall collapse and turn noisy).

## Open

- At the end of the rounding (0.46 m) the hoop stress of the wall cell is still a third
  above the next cell. The start state has the layer of the old scheme in it.
- The bottom row at the outlet is a separate problem.

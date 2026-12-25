# 0170 STL walls: two wall faces only at corners of more than 60 degrees

Date: 2026-12-25. Status: accepted.

## Context

Decision 0143 gives an STL wall cell that holds an inward corner of the surface two wall
faces, one per direction, when the directions stand more than 30 degrees apart. It was
made for a wall meeting a floor, where one mean diagonal face could not hold the at-rest
difference between the vertical and the horizontal stress.

A hopper corner also passes that limit: the Couto cone meets the cylinder at 34.3
degrees. Material slides past that corner. The cell has one velocity, which cannot be
tangent to both faces, so in flow each face sees the material pushing into it or pulling
away from it, and its wave impedance answers with a false stress.

The error was found with a pair of cases on identical cells: the wall as a mesh boundary,
and as an STL surface on the same mesh line. Both were restarted from the same state of a
discharging silo (small test silo, 4 mm cells) and compared after a few steps. They differ
first in the corner cell, and from there up the wall. Vertical stress of the STL case less
that of the mesh-boundary case, 0.2 ms after the restart:

| Cell at the wall | Two faces | One face |
|---|---|---|
| Corner cell | +336 Pa | +6 Pa |
| 4 mm above it | +90 Pa | -9 Pa |
| 8 mm above it | +136 Pa | +7 Pa |
| 12 mm above it | +85 Pa | +7 Pa |

## Decision

The cell gets two wall faces only where the two directions stand more than 60 degrees
apart. Hopper walls steeper than 30 degrees from the horizontal then have one mean face at
the corner. A wall meeting a floor (90 degrees) keeps its two faces. `wallCornerFaces no`
still gives one face everywhere.

## Consequences

- `tests/test_hopper_corner.sh`: no cell with two wall faces at the 34 degree corner of a hopper
  with the wall on a mesh line and 2 mm inside it (version 2.2.3 has 2 and 1), and at least one
  where a wall meets a flat floor. Under a minute.
- The rest state at a flat floor (decision 0143, `tests/test_stl_wall_rest.sh`) is unchanged: that
  corner keeps its two faces.
- Alone the change does not cure the wall stress above the corner. With wall cells 48 % open the
  vertical stress still alternates between the cell columns from 0.04 s after the opening; that
  needs decision 0168. At the usual wall position (10 mm inside the mesh line, wall cells 52 %
  open) one cell had two faces as well, and the wall stress above the corner changes by less
  than 1 %.
- The pair of cases on identical cells, restarted from one state, shows an error of the wall
  treatment within seconds. Whole discharges show its sum with everything else.

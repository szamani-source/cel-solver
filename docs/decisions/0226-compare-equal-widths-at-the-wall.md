# 0226: Compare walls over equal widths, and a stiff fed silo over a longer time

Date: 2027-01-01. Status: accepted.

## Context

Three manual checks compare the wall stress of an STL wall with that of a wall that is a mesh boundary (`test_cut_wall_alignment.sh`,
`test_wall_rules_plane_3d.sh plane` and `quarter`), and one a silo that is fed while it empties (`test_fed_silo.sh` with E of 1 MPa and more). On a cluster all
four failed with 2.4.0 (16 to 21 % at the corner, limit 15 %; feed against outflow).

## Findings

1. Just above a sharp corner the stress falls by half within two cells of the wall. The checks took the mean of all cells with their centre
   in the first 6 mm: one column (0 to 4 mm) at the mesh boundary, two columns (0 to 6 mm) at an STL wall that cuts a cell. So they compared
   two different widths.
2. The outflow of the stiff silo swings by 20 % with a period of about a second. The check took the mean of one second, and the feed matched to that mean was wrong by 3 %.

## Decision

1. Every cell counts with the part of it that lies in the strip: 6 mm wide, 4 to 20 mm above the corner (4 mm cells). The quarter does the same in 3D.
2. With E of 1 MPa and more the silo runs for 3 s, and the mean is over 1 to 3 s.

All limits are unchanged.

## Results

- `test_cut_wall_alignment.sh`: all checks pass but one. The stress above the corner is 2 % above and 8 % below the fitted wall for a wall on a
  mesh line and the usual one, and 17 % above it (limit 15 %) for a wall whose cells are 48 % open
  and so merged with their neighbours. Cells more than half open avoid that (`tutorials/LESSONS.md`, Walls).
- The stiff fed silo passes four of its five checks. The fifth, the mass in the tank with a matched feed within 3 % of that at the opening, gives 6 %. The flow
  takes a second to build up (47, 65, 69 and 76 kg/s per metre in its first four quarters), the feed of 81 is there at once: 3.8 % collects in that second, and 2.1 % in
  the two that follow. Neither window changes that. Limit and check stay as they are; the result is an open point.

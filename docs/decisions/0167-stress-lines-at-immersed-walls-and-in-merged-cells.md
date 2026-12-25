# 0167 Stress on straight lines at immersed walls and inside merged cut cells; the wall velocity stays the cell value

Date: 2026-12-24. Status: accepted together with decision 0168. Work package SC.14. Replaces, on axisymmetric wedge
meshes, the wall stress extrapolation of decisions 0142 and 0143 and its width rule of
decision 0166. Splits the option `linearWalls` of decision 0158 in two.

## Context

Sia asked (2026-12-24) for the effect of how the mesh is aligned with an STL wall: the wall
on a mesh line, then cutting the wall cells a little, then more. The series was run on the
small test silo of decision 0165 with a sharp corner, 4 mm cells at the wall and the default
scheme: the wall as a mesh boundary (the reference), the STL wall on a mesh line, and the
STL wall 1, 2, 3, 6 and 10 mm inside the last mesh line of the inner blocks. 0.05 s after
the outlet opens:

| Wall | open part of the wall cell | vertical stress of the first and second column against the third to fifth, 84 mm above the corner | discharged |
|---|---|---|---|
| mesh boundary | full | 0 %, -2 % | 3.442 g |
| STL on a mesh line | full | +9 %, -2 % | 3.428 g |
| STL, 1 mm inside | 0.74 | within 2 % | 3.417 g |
| STL, 2 mm inside | 0.48 | +13 %, +6 % | 3.452 g |
| STL, 3 mm inside | 0.23 | +10 %, +5 % | 3.434 g |
| STL, 6 mm inside (1.5 cells) | 0.48 | +15 %, +7 % | 3.401 g |
| STL, 10 mm inside (the usual setup) | 0.52 | +2 %, +1 % | 3.453 g |

So the amount of cut is not what counts. Two situations read high: a wall cell less than half
open, which is merged with its neighbour (`smallOpen` 0.5, decisions 0047 and 0051), and an
STL wall exactly on a mesh line. At rest the excess is 4 %; it grows during the flow. Along a
cone the columns narrow towards the outlet, so every STL case passes through stretches of
merged cells there. A run with 1 mm cells shows what is right: the vertical stress is flat
up to the wall (2.43, 2.46, 2.45 and 2.43 kPa in the first four millimetres).

What the saved states, a trace of single cells and switch tests showed:

1. Density, fill and the transport step are the same in all cases; the merging conserves the
   stress of a pair. The excess is a difference of vertical (and hoop) stress between
   neighbouring columns. Such a difference, uniform along the column, exerts no force, so
   nothing removes it once it is there; 0.3 kPa is a strain of only 2.5e-5.
2. It grows in bursts while the stress wave after the opening unloads the wall. In those
   6 ms the merged pair takes 7 % less vertical strain than the column beside it, because
   its downward speed lags that column by about 0.06 mm/s, more further down the wall. The
   strain follows from the cell velocities; the part of the face velocity from the stress
   difference (decision 0158) is 0.2 % of it.
3. Letting each cell of a pair keep its own strain and stress (sharing only momentum and
   density) removed most of the excess but moved the discharge by up to 4.5 %, left kinks in
   the wall stress along the cone and failed `tests/test_wall_cell_void.sh` (thin cut cells
   at 0.68 to 2.24 times the pressure beside them). Rejected.
4. `linearWalls yes` (decision 0158) alone makes the merged cases flat (0 %), but then the
   full wall cells read low: -9 % at the mesh-boundary wall and -6 % with the STL wall on a
   mesh line.
5. `linearWalls` has several parts: velocity lines and stress lines at the wall, lines for
   both inside the merged groups, and the velocity of the open part of cut faces. The
   velocity lines at the wall lower the full wall cells: without them the STL wall on a mesh
   line reads +1 % and the mesh-boundary wall is the default scheme.
6. First version of this decision, withdrawn the same day: all of `linearWalls` except the
   velocity lines at the wall. It was flat in the discharge series (within 2 %) but failed
   `tests/test_stl_wall_rest.sh`: with the wall cell 25 % open the wall column of a silo at
   rest crept at 0.023 mm/s (limit 0.01; default scheme 0.002). `linearWalls yes` alone fails
   that test in the same way.
7. Cause of the creep, a bug in the line of a merged group (`lineGroups`, decision 0158). The
   mixing first gives all members of a group one value. The fit then read the values of the
   groups above and below at the centres of their members, where they belong at the mean
   position of the group. They counted as a zero slope across the wall column, and the slope
   came out at about half its value (estimated by hand for this case). With the position
   corrected the creep is 0.004 mm/s.
8. With the right slope the merged cells then read low during the discharge (0.02 s after the
   opening -12 % at 48 % open and -18 % at 23 % open). The halved slope had cancelled a
   second error: the velocity line inside the merged groups, which acts there as it does in
   full wall cells. With one common velocity per group, as in the default scheme, the same
   cases read 0 % and -2 %. The velocity of the open part of cut faces made no difference.

## Decision

A new switch `wallLines` puts the stress, and only the stress, on straight lines:

- covered cells hold the stress of the straight line of their open neighbour;
- the immersed wall face sees the stress of that line at its own centre;
- the members of a mixing group hold the stress line of the group about its mean
  (mass-weighted stress unchanged). The line is fitted through the neighbouring groups at
  their mean positions (`wallGradients`, argument `xq`);
- the line of a group is limited, per stress component: no slope where the next slope
  inward has the other sign, elsewhere at most twice the next slope. In the flow the
  vertical stress zigzags from column to column just above a sharp corner (weakly even with
  a mesh-boundary wall), and a line without a limit carries the zigzag on to the wall
  enlarged: 0.1 s after the opening the wall cell 48 % open held 4.19 kPa at the corner
  against 2.92 kPa with the mesh-boundary wall.

Every velocity stays as in the default scheme: the cell value at the wall, one velocity per
mixing group, the face solution on cut faces. `linearWalls yes` (decision 0158) keeps its
meaning: the stress lines plus the velocity lines; it gets the corrected fit too.

Rejected: merging only cells less than 30 % open (instead of 50 %). The case with 48 % open
wall cells, from the fill, then read 14 % too low above the corner at rest and 20 to 30 % too
low 0.02 s after the opening.

`wallLines` is on by default on axisymmetric wedge meshes with the second-order scheme, where
it replaces the wall stress extrapolation of decision 0142 (`wallStressExtrapolation no`
switches both off, as before). On other meshes the default is off: decision 0142 never
acted there and no case of this kind has been compared yet. `wallLines no` gives the scheme
of version 2.2.3 with decision 0166.

## Consequences

- The series, from the fill with `wallLines`, 0.05 s after the opening (first and second
  column against the third to fifth, 84 mm above the corner; discharge):

  | Wall | before | now | discharged now |
  |---|---|---|---|
  | STL, 2 mm inside (0.48 open) | +13 %, +6 % | +4 %, +1 % | 3.461 g |
  | STL, 3 mm inside (0.23 open) | +10 %, +5 % | +2 %, 0 % | 3.427 g |
  | STL on a mesh line | +9 %, -2 % | 0 %, -3 % | 3.433 g |

  The mesh-boundary wall is unchanged by the lines (0 %, -2 %; 3.442 g). With decisions 0168 and
  0170 as well, all columns are within 1 % of the interior at 0.05 s, for the mesh-boundary wall,
  the STL wall on a mesh line, 48 % and 52 % open (decision 0168 has the later times).
- At rest, `tests/test_stl_wall_rest.sh` passes unchanged (0.3 s): creep 0.0023 to
  0.0024 mm/s with the wall as a mesh patch, as an STL wall on a mesh line and a quarter
  cell off it; wall stress at the floor 1.4 to 2.0 % below the patch.
- Not cured by the lines alone: the vertical stress alternates from column to column above the
  sharp corner, and the alternation spreads up the wall with time. Decision 0168 deals with it.
- The limiter looks at the two next cells inward on the same processor. Where a processor
  boundary lies there the line of that group is not limited.
- `tests/manual/test_cut_wall_alignment.sh` (WP SC.14) runs the mesh-boundary wall, the STL
  wall on a mesh line and the STL wall with 48 % and 52 % open wall cells. It asks for the two
  wall columns within 5 % of the interior, the stress just above the corner within 15 % of the
  mesh-boundary wall, and the discharge within 1.5 % of it at 0.05 s and 3 % at 0.1 s.
- `tests/hopper/buffered_case.py`: the aligned mesh takes `wall_offset` (where the wall cuts
  the last columns) and `patch_wall` (a mesh-boundary wall on the same mesh). Before, a
  changed offset left the top vertices where they were, so the cylinder wall of the mesh
  leaned (found 2026-12-24).
- Not covered: the velocity line at the wall is what makes material turning along a curved
  wall free of false strain (`tests/test_wall_turning.sh`, decision 0158). That test keeps
  `linearWalls yes`; the default scheme still has that error, and `linearWalls` still lowers
  the stress of full wall cells in a sliding flow. Why the velocity line does that is open.
- Lessons: an option that cures one error and brings another is split into its parts before
  it is judged. A variant is called a fix only when the rest test and the discharge series
  pass with the same code: the first version was flat in the discharge because two errors
  cancelled.

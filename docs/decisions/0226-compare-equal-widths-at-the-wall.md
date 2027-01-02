# 0226: Compare walls over equal widths, and a stiff fed silo over a longer time

Date: 2027-01-01. Status: accepted. The stiff fed silo: continued in 0237.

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

- `test_cut_wall_alignment.sh`: with the final form of decisions 0227 and 0228 all checks pass. While the silo empties, the stress above the corner is 1 %
  above the fitted wall for a wall on a mesh line, 10 % below for the usual one and 13 % above (limit 15 %) for a wall whose cells are 48 % open and so
  merged with their neighbours. That last wall was 17 % above before the final form. Cells more than half open are still the better choice
  (`tutorials/LESSONS.md`, Walls). Continued from the opening with the rules of the silo cases (below), all checks pass too: +2, -6 and +12 %, the discharged mass within
  0.2 %.
- The stiff fed silo passes four of its five checks. The fifth, the mass in the tank with a matched feed within 3 % of that at the opening, gives 6 %. The flow
  takes a second to build up (47, 65, 69 and 76 kg/s per metre in its first four quarters), the feed of 81 is there at once: 3.8 % collects in that second, and 2.1 % in
  the two that follow. Neither window changes that. Limit and check stay as they are; the result is an open point.
  Added with WP SC.25: one run says little here. With the same feed (82 kg/s per metre) and a density changed by one to four millionths, the largest change of the tank was 4.0, 7.2,
  5.4 and 9.1 % in 2.4.0 and 6.8, 6.9, 3.7 and 6.4 % with decisions 0222 to 0234; the mean outflow was 75.2 and 75.7. The two versions do not differ, both miss the limit. Without a
  feed the outflow starts at the same rate and rises while the tank empties, from about 80 to 93. So the feed does not slow the outflow: a full tank flows more slowly than a half empty
  one. The cause is the next package (SC.26).

## The flat-sided silo and the damping of flowing material (added after WP SC.24)

`test_wall_rules_plane_3d.sh plane` passes all its checks but one: while the silo empties, the strip at the usual STL wall (2 mm inside its
cells) reads 15.2 % below the strip at the mesh wall, limit 15 %. Nothing that decisions 0206 to 0229 added causes it. The saved state at 0.08 s after
the opening was continued for 20 ms with one rule changed at a time; the settings of the
lasting stress jump, the stress exchange and the wall lines move the strip by 3 % at most, the face solver of 2.3.0 by 9 %, and the two columns stay uneven.
`yieldShearJump no` (decision 0137) evens them out. The table has the means over 81 to 100 ms:

| 8 to 18 mm above the corner, vertical stress by column from the wall [kPa] | 1 | 2 | 3 | 4 | 5 |
| --- | --- | --- | --- | --- | --- |
| mesh wall, rules of the check | 3.27 | 2.69 | 3.04 | 3.14 | 3.35 |
| mesh wall, rules of the silo cases | 2.86 | 3.15 | 3.55 | 3.68 | 3.71 |
| usual STL wall, rules of the check | 2.83 | 2.62 | 2.86 | 3.15 | 3.35 |
| usual STL wall, rules of the silo cases | 2.46 | 2.80 | 3.01 | 3.42 | 3.60 |

The face solver damps differences of speed with the elastic impedance, also between cells that yield. That adds a numerical shear stress, and
the shear stress goes up and down from column to column: 370, 410, 300, 500 and 710 Pa at 13 mm above the corner, against 260, 440, 720, 1040 and
1210 Pa without the damping. The vertical stress follows, too high in the first column and too low in the second. An independent finite element
solution of the round silo of the same size has the lowest stress at the wall and a steady rise inward, as the runs without the damping have. The
fall speed of the first three columns there is the same within 1 % in both.

The check uses the solver's plain rules. The setup tool with its default `rules: recommended`, and the silo tutorials (`coutoHopper` with its option `slowflow`), leave the
damping out between flowing cells (`yieldShearJump no`, `slowFlowJump yes`, `fullBlendVoid (0.02 0.2)`; decision 0185). The four walls, continued from
the saved state at the opening with these rules, pass all checks but one. Over the last 20 ms the strip is 2 % above the mesh wall for the wall on a mesh line, 5 % above it for the one
with cells 48 % open, and 9 % below for the usual one; the discharged mass agrees within 0.2 %. The one failure is the wall with cells 48 % open at a
single instant, 50 ms after the opening: 19 % above. To run it so:

    CEL_WALL_RULES="yieldShearJump no; slowFlowJump yes; fullBlendVoid (0.02 0.2);" tests/manual/test_wall_rules_plane_3d.sh plane

The check, its rules and its limits stay as they are, so it goes on reporting the 15.2 %.

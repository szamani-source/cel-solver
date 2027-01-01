# 0227: Material at rest keeps its stress

Date: 2027-01-01. Status: accepted, changed by 0233. Completes 0168 and 0207.

## Context

In a silo that stands with its outlet closed the wall pressure dips just above a sharp corner between cylinder and cone. The dip is real
(0224). In long runs of large silos it moved: the first two or three rows of cells above the corner filled up slowly, so the lowest pressure
sat several rows too high, and the more so the longer the silo stood. On coarse cells the first row gained 26 % between 1 and 4 s. In the
silo of `test_corner_creep.sh` it is 3 % a second; the test did not look at the first row.

## Finding

Restarts from the same state with one term of the scheme switched off at a time. Two terms feed the creep:

1. The exchange of the stress along the faces (0168). It is a linear filter and keeps three quarters of a peak of one cell, so the bend of
   a steady profile at the corner feeds it in every step.
2. The part of the lasting correction that alternates from face to face (0207). It stays in the strain because a zigzag from cell to cell
   must be damped. Just above a sharp corner the pressure has a dip, just below it a peak. Over these two cells that looks like a zigzag.

Both cure an error that motion makes: the waves, and the strain beside a band that slides or an outlet that opens. At rest nothing makes that
error, and what they carry away is real stress. Nothing holds against it: a stress field can drift through an endless number of states that are all in
balance. Plastic flow, the caps at the faces and the loss of memory with the flow have no part in the drift: with each of them off it stays the same.

But a zigzag that is left over from the loading must go at rest too. On graded cells it is there.

## Decision

Both terms get the share m = v^2/(v^2 + v0^2), with v0 = `quietSpeed` sqrt(g h), h the distance of the two cells, 0.01 by default. v is the largest
speed within three cells (beside a band the stress is even again after three cells), taken from the mean velocities of the
faces, in which the alternating speeds that cells keep at rest cancel. On 4 mm cells v0 is 2 mm/s, on 100 mm cells 10 mm/s. The cylinder of
a silo that empties moves ten times as fast: there both act as in 2.4.0. Without gravity there is no v0 and both act as before.

At rest

- nothing of the alternating part stays in the strain, so all of the lasting correction is taken out (since 0233 a fifth stays);
- the exchange takes away a true zigzag in full and anything else a tenth as fast, so its share is m + (1 - m) max(z, 0.1). z tells a zigzag from a dip beside a peak: the second difference of the stress along the row turns
  its sign at the face and again at the next faces on both sides (`eulerianSolid::zigzagShare`). A dip beside a peak turns it once.
- On a wedge mesh the faces between the cells at the axis and the next column keep all of both. A cell at the axis has a face on one
  side only. Its velocity at rest is not zero, it alternates with that of the next column, and at the axis it does not cancel: u/r goes
  into the hoop strain of the cell in every step. In `test_wedge_void.sh` the radial stress in one cell at the axis drifted away from the hoop
  stress for as long as the tank stood.

`quietSpeed 0` gives both as in 2.4.0.

## Results

| at rest | limit | alternating part stays, a tenth of the exchange | now |
|---|---|---|---|
| `test_corner_creep.sh`: change at the corner from 0.75 to 1.5 s | 2 % | 1.6 % | 1.3 % |
| the same, below the corner against finite elements | 5 % | -3.0 % | -3.7 % |
| the same, above the corner | 10 % | -1.0 % | +5.4 % |
| `test_graded_wall.sh`: step in the column at a graded wall | 5 Pa | 3.8 Pa | 1.9 Pa |
| `test_stl_wall_rest.sh`: STL wall at the floor against mesh wall | 6 % | +8.1 % and growing | +3.0 and +4.3 %, steady |
| `test_angled_wedge.sh`: 64 mm above the corner against finite elements | 5 % | -7.3 % | -2.9 % |
| `test_wedge_void.sh`: change of the stress in 2400 steps | 2 % | 0.3 % | 0.2 % |

`test_stress_exchange.sh`, check 7: in a box at rest an alternating stress falls as with `quietSpeed 0`, a step of the stress changes a tenth as fast.

`test_stl_wall_rest.sh` has a run with a fault built in (no extrapolation of the stress to the wall, 0142) that must creep, to show that the test
sees it. With the new step that wall stands still too, 0.005 mm/s instead of 0.04: the creep was the lasting correction at work. That run now takes the
step of 2.4.0 (`quietSpeed 0; stressJumpCatchUp 0`), and so does a new run without the fault beside it, with the limits of the others. No limit has changed.

## Other forms

- Both terms fade out at rest and nothing is left: the corner as good, but on graded cells the vertical stress of a bed at rest goes up and down by 5 % from
  column to column (210 Pa).
- The faces beside the axis keep the exchange but not the alternating part: the stress in a cell there drifts in `test_wedge_void.sh`, 3.6 % in 2400 steps.
- Only true zigzags are exchanged, without the tenth: 33 Pa are left in the column at a graded wall. One column is no zigzag.
- Only the alternating part fades out, all of the exchange stays: the creep stays (3.0 %).
- The alternating part stays at rest too (the table above): the zigzag is gone, but the stress near a corner or a floor drifts for as long as the bed stands.
- The same rule for the alternating part as for the exchange, so that it asks for two more faces: the STL wall is right, but at the corner it still
  drifts by 2.8 %.

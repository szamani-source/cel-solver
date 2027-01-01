# 0227: Material at rest keeps its stress

Date: 2027-01-01. Status: accepted. Completes 0168 and 0207.

## Context

In a silo that stands with its outlet closed the wall pressure dips just above a sharp corner between cylinder and cone. The dip is real
(0224). In long runs of large silos it moved: the first two or three rows of cells above the corner filled up slowly, so the lowest pressure
sat several rows too high, and the more so the longer the silo stood. On coarse cells the first row gained 26 % between 1 and 4 s. In the
silo of `test_corner_creep.sh` it is 3 % a second; the test did not look at the first row.

## Finding

Restarts from the same state with one term of the scheme switched off at a time. Two terms feed the creep, three quarters of it together:

1. The exchange of the stress along the faces (0168). It is a linear filter and keeps three quarters of a peak of one cell, so the bend of
   a steady profile at the corner feeds it in every step.
2. The part of the lasting correction that alternates from face to face (0207). Beside a wall one face is enough to call it alternating.

The exchange cures an error that motion makes: the waves and the strain of the columns after the outlet opens. At rest nothing makes that
error, and what it carries away is real stress. The second term is different: it is all that damps a stress which goes up and down from cell
to cell, and that is needed at rest too. Once a steady step is known after a few crossings (0228) it does little harm at the corner.

## Decision

The exchange is multiplied by 0.1 + 0.9 v^2/(v^2 + v0^2) with v0 = `quietSpeed` sqrt(g h), h the distance of the two cells, 0.01 by default. So
a tenth of it is left at rest. v is the largest speed within three cells (beside a band the stress is even again after three cells), and it is taken from the mean velocities of the
faces, in which the alternating speeds that cells keep at rest cancel. Without gravity there is no such v0 and the exchange acts as before.

On 4 mm cells v0 is 2 mm/s, on 100 mm cells 10 mm/s. The cylinder of a silo that empties moves ten times as fast.

`quietSpeed 0` gives the exchange of 2.4.0.

On a wedge mesh the faces between the cells at the axis and the next column keep the exchange at rest too. A cell at the axis has a face on one
side only. Its velocity at rest is not zero, it alternates with that of the next column, and at the axis it does not cancel: u/r goes
into the hoop strain of the cell in every step. In `test_wedge_void.sh` the radial stress in one cell at the axis drifted away from the hoop
stress for as long as the tank stood.

## Results

- `test_stress_exchange.sh`, check 7: of an alternating stress in a box at rest 73 % is left after 40 steps, as the formula says for a tenth of
  the exchange; with `quietSpeed 0` 4 %.
- `test_corner_creep.sh`: between 0.75 and 1.5 s the pressure at the corner changes by 1.6 % (limit 2 %), with 0228 alone by 3.5 %. Against the finite elements it is
  3.0 % low below the corner and 1.0 % low above it.
- `test_graded_wall.sh`: the jump in the column at a graded wall 3.8 Pa (limit 5 Pa).
- `test_wedge_void.sh`, a tank at rest without damping: without the rule for the axis the stress changed by 2.8 % of rho g H in 2400 steps (limit
  2 %), with it by 0.2 % (with no exchange elsewhere at rest).

## Other forms

- Both terms fade out at rest: the corner as good, but on graded cells the vertical stress of a bed at rest goes up and down by 5 % from
  column to column (`test_graded_wall.sh`: 210 Pa), and in a cell at the axis it drifts although the exchange stays there (2.2 %).
- Only the alternating part fades out, the exchange stays: the creep stays (3.0 %).
- No exchange at all at rest: the corner stays best (0.8 %), but in the column at a graded wall the vertical stress is off by 13 Pa or 0.6 %, which the
  exchange took away before (0168). A lower `quietSpeed` (0.003, 0.001), so that it acts while the bed is loaded: 8 to 11 Pa. A fiftieth of it
  left at rest: 9 Pa. With a tenth 4 Pa.
- Only a stress that really alternates is exchanged (the smallest of three differences, as in 0207): worse, it carries the step of the
  corner to the third row, as 0168 had found for waves.

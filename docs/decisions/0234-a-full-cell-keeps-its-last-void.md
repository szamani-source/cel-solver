# 0234: A cell that is nearly full keeps the rest of its void

Date: 2027-01-01. Status: accepted. Completes 0021 (rule 1) and 0230.

## Context

`test_air_impeded.sh` compares runs on 1, 2 and 4 processors: the same to 1e-10. With one form of 0233 they differed by 3e-5 in the gas pressure and by 8e-3 in the
velocity. Nothing in that form can do this.

## Finding

Every step of both runs written out: they agree to 1e-12 until step 27. In step 28 the stress of one cell in the middle of the hopper differs by 3.3 Pa, +3.3 along x and -3.3 along y.
In one run the cell was full, in the other 1.0002e-12 of it was void.

- Until now a void below 1e-12 was dropped and the cell was full from then on. A bed that settles closes its voids by a factor of about 4 in each step, so
  every cell passes that mark once, and the fill is known to 1e-16: with 1 cell in some 10 000 the last digit decides in which step it happens. That is one or two in a
  hundred runs of this small case, and the more the larger the case.
- On the two sides of the mark the cell strained by different rules. A full cell takes the gradient of the face velocities. A cell with void takes the change of its volume along each axis, less
  what the void swallows. On cells with right angles both are the same, on leaning cells they are not.

## Decision

- The void is kept down to 1e-15 of the cell (rounding). Nothing is dropped that a processor could see.
- A cell with less than 1e-9 of void follows the rules of a full cell. There the fill is known to one part in ten million of the void, not one in ten thousand.
- Such a cell takes the strain of a full cell less what the rest of its void swallows. When the void is gone nothing jumps. Before, it took the volume change along each axis as soon as the void
  was not zero. A full cell that opens void strains as before.

## Results

New test `test_last_void.sh`: the bed of `test_air_impeded.sh` settles for 4 ms, once full and three times with a little void in every cell at the start. Largest change of
the stress against the full bed, which carries 1.7 kPa:

| void at the start | up to 2.4.0 | now |
|---|---|---|
| 1e-11 | 0.25 Pa | 0.0001 Pa |
| 1e-10 | 0.25 Pa | 0.0012 Pa |
| 5e-10 | 0.25 Pa | 0.0061 Pa |

Before, the change was the same however small the void was. Now it goes with the void, about 1.2e7 Pa times it. The pair of runs on 1 and 2 processors that had drifted apart
agrees to 2e-13 over the whole emptying.

## Consequences

- No setting, no visible change of any result: voids of 1e-12 to 1e-9 of a cell close within about five steps.
- The rule from 0230 holds here as well: a rule that switches at a mark must not change the step by more than the distance to the mark.

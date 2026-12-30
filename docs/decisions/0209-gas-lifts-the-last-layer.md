# 0209: Gas lifts the last layer too

Date: 2026-12-30. Status: accepted. Adds to 0050.

## Context

With decision 0207 one of the 13 checks of `tests/test_fluidisation.sh` failed: a bed that rises under the air blown through its floor
moved 14 % less than its velocity says (limit 3 %, before 0.7 %).

## Finding

In a partly filled cell the solver has to know on which side the material lies and on which side the void (decision 0021 rule 2): it lies on the side of
the fuller neighbour. A wall counts as a mirror, so in a floor cell the material lies on the floor as soon as the cell above is less full.
That is right for everything that gravity holds down. It is wrong for material that the gas lifts. When the lowest layer of cells is left
behind the rising bed, the cell above has a gap, so the layer "lies on the floor". Whatever it moves up in a step then counts as
void passing over it: it gains speed and stays where it is. In the test one of four cells ended with 85 mm/s under a bed that rose with 14 mm/s,
and had not moved.

The fault is as old as the rule. In 2.3.0 a floor layer with a gap of a tenth of a cell over it and air at 1.3 times the
fluidisation velocity reaches 68 mm/s after 0.034 s and has moved 0.004 mm. The fluidisation test did not see it because its four columns lifted
off together to the last digit. With 0207 round-off decides differently in two of them.

It is the mirror image of 0050, where material under a ceiling "fell in place forever".

## Decision

A cell is lifted if the gas force on it is larger than its weight and it is on its way up. For such a cell up and down change places in the rule of 0050:
the wall under it counts as empty, the wall over it as the mirror. Its material then lies against the cell above, the void opens on the floor,
and it leaves.

Without pore gas nothing is lifted, so those cases stay the same to the last digit. The same holds for beds that the gas does not lift.

## Results

| Lowest layer with a gap over it, air at 1.3 U_mf, 0.04 s | velocity over time | material up |
| --- | --- | --- |
| 2.3.0 | 1.571 mm | 0.004 mm |
| now | 0.402 mm | 0.409 mm, and the gap is closed |

The bed of the test rises at its velocity within 0.7 %, all four columns alike. New check "O last layer lifts too" in
`tests/gas/fluidisation_checks.py`.

## Not changed

A dry layer one cell thick that is thrown up from a floor has the same fault. It rises by v^2/(2 g), less than a cell of 10 mm below
0.4 m/s, and loses that hop. Lifting it needs a rule that does not let thin layers at rest bounce with the last digit of their velocity (0182); no
case so far needs it.

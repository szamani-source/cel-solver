# 0231: Small differences along a wall do not switch off the gradient across it

Date: 2027-01-01. Status: accepted.

## Context

`test_packing_pressure` compares one and two processors, limit 1e-10. It passed with 3.4e-11 in 2.4.0, and failed with 1.7e-10 after decision 0230. A
change of the density of the sand in its last digit gave 5e-10 with 2.4.0 too: it had passed by luck. Long runs of yielding material differed between one and two
processors in the same way, and the notes of 0133 and 0141 put it down to cells that switch at the yield surface.

## Finding

The two runs agreed to 1e-13 until the transport step of one cell, next to the floor, gave 4e-8 Pa more of the stress. The limiter of the gradients (0017) takes one factor for all
directions, from the range of all neighbours. A cell at a floor, a wall or a surface is the end of that range: there is nothing beyond it. If its neighbours along the wall are
equal to it, or lower by a hair, and its gradient has a tiny part along the wall, then the ratio of two tiny numbers decides about the real gradient across the
wall. In the test the stress differed by 120 Pa from row to row and by 0.005 Pa within a row. A noise of 1e-8 Pa changed the factor by 1e-6, and the transported
stress by 4e-8 Pa. The next step works with that, so the noise grows. Decision 0213 had cured the case where the differences along the wall are
round-off themselves (1e-12 of the value).

It is more than noise between processors. Whether a row at a wall is carried with its gradient or without it hung on differences of a millionth.

## Decision

An extrapolated change below 1e-3 of the largest one of the cell may leave the range by what it falls short of that part. So there is no jump where it starts to count. Such a face also does
not count for the largest ratio, which the steepening limiter (superbee) of the density uses. The new extrema this allows are at most 2.5e-4 of the
change across the cell. In one dimension nothing changes.

## Results

| | Before | Now |
| --- | --- | --- |
| `test_remap`, new check I: fields that rise towards a wall, uneven along it by 1e-6; change of the result | 1.6e-3 | 1.6e-5 (density), 1e-6 (the rest) |
| The same, uneven by 1e-7 and 1e-8 | not run | 1.1e-7 and 1.1e-8: the change is as small as its cause |
| `test_packing_pressure`, stress after a change of the density in its last digit | 2e-7 | 2e-13 |

The density of check I changes by more than its cause because its gradient at the wall turns round during the test. At that moment there is no large gradient across the wall to compare with.

## Limits

Differences along the wall above 1e-3 of the step across it still count in full, as the limiter intends: uneven by 1e-5, check I gives 1.6e-3.

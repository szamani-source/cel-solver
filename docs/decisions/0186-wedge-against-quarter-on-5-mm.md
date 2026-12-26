# 0186 The round silo is compared with a 3D quarter on 5 mm cells

2026-12-26, WP 3.7h. Corrects one sentence of decision 0062.

## Context

`tests/test_wedge_silo.sh` compares a round silo on the axisymmetric wedge with a 3D quarter of the same tank whose outlet is a
square. Both had 10 mm cells, three across the outlet radius and three across the side of the quarter outlet. The limits are
10 % by the area of the outlet and 3 % by its hydraulic diameter (0090). Decision 0062 says that three cells are enough,
because with two the quarter was far too slow and with three it agreed.

With the corrections 0180 to 0184 the pair on 10 mm cells reads +10.6 % and +3.4 %, just outside both limits. To see which
side is wrong, both were refined, and the outlet of the 3D model was made round (corrections up to 0181, E 0.1 MPa, rules
of decision 0050; 10 mm values are means of three to six runs that differ in round-off):

| Beverloo's C | 10 mm | 7.5 mm | 5 mm |
| --- | --- | --- | --- |
| Wedge, round outlet of radius 30 mm | 0.693 | 0.722 | 0.720 |
| 3D quarter, square outlet, by its area | 0.605 | 0.621 | 0.689 |
| 3D quarter, square outlet, by its hydraulic diameter | 0.647 | 0.664 | 0.737 |
| 3D quarter, round outlet, mesh that follows it | 0.716 | | 0.738 |

The square outlet still gains 9 to 14 % from 10 to 5 mm, the wedge 3 to 5 %. Three cells across are not enough for the square,
and the agreement of decision 0062 was a coincidence of two mesh errors. The wedge treatment itself is right: a 90 degree
sector of the wedge's own cells, with real walls and no wedge, gives C 0.764 against 0.757 for the wedge.

## Decision

The two comparisons with the quarter are made on 5 mm cells, with the same limits. The checks of mass, leaks and the Beverloo
band stay on 10 mm, and the test prints what the 10 mm pair would read. The fine quarter runs on up to four processors and
stops 1.1 s after opening, when the window of the rate is over.

## Consequences

- With all corrections up to 0184 the 5 mm pair reads: wedge 0.723, quarter 0.690 by its area (+4.8 %) and 0.738 by its
  hydraulic diameter (-2.1 %).
- The test takes about 8 minutes longer on four processors.
- A square outlet needs six cells across the half side for a rate within a few per cent; a round one on a wedge is
  within 5 % with three.

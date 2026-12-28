# 0184 A thin layer loses its load as fast as a step can follow, not faster

2026-12-26, WP 3.7h. Found by following the last difference between one and two processors in `tests/test_collapse.sh`.

## Context

The strain of the material in a partly filled cell is the strain of the cell over its fill a (0021, rule 5). A cell that
opens by r takes r/a off its material, down to no load; the rest of r opens void. A cell that closes first closes its void,
so that it takes no load back.

The load of a layer changes the speed of the faces it shares with other cells: 1 Pa more pressure in the layer moves a
face by 1/(2 rho c) m/s. The next strain of the layer answers to that by c dt/(h a) Pa. With the usual time step c dt/h is
0.4, so in a cell filled to 5 % the answer is eight times the change. A step cannot follow that. The layer lost 10 % of its
load at once whenever r went above zero by 1e-7, and got it back slowly by shear.

Seen in the foot cell of a collapsing column (10 mm cells, 1 MPa, fill 0.05 to 0.15): a load of 120 Pa in a sawtooth of 10 to
14 Pa, with a period of 0.8 to 1.6 ms. Each jump multiplied rounding, tenfold per millisecond. Two runs on one and two
processors differed by 1e-3 of the column's pressure after 0.027 s, depending on when results were written.

## Decision

Where a layer unloads, its fill in r/a is replaced by c dt/h if that is larger: the strain is r/max(a, c dt/h), axis by
axis. c dt/h is taken as dt A/(2 V) sqrt(M/rho) with A the area of the faces to other cells on that axis. Walls and outlets do
not count, since the load of the layer does not move them. What the material does not take opens void, as before.

Nothing changes in cells filled to more than c dt/h (0.4 with the default `maxCo`), in full cells, and under compression.

There is no setting. Code: `eulerianSolidLagrange.C`, step 5, `layer`.

## Results

Foot cell of the collapsing column (a = 0.5, 1 MPa, results written every 0.2 ms):

| | Before | Now |
| --- | --- | --- |
| Largest fall of its load within 0.2 ms, 0.012 to 0.03 s | 12 %, about every 1.2 ms | 4.6 %, no sawtooth |
| One against two processors at 0.03 s, largest difference of a stress | 5e-3 | 1e-11 |
| The check of `tests/test_collapse.sh` at 0.1 s (limit 1e-10) | 2e-10 to 7e-6 | 2e-12 |

## Consequences

- The load of a thin layer is steady where the flow is steady.
- A layer that really comes free still loses its load within a few steps: an opening speed of 1 cm/s takes 500 Pa per step
  from it (1 MPa, 10 mm cells).
- Decision 0182 (layers below 1e-4 of a cell carry no load) stays.

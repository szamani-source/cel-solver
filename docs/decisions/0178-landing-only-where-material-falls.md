# 0178 Only material that falls onto other material lands

2026-12-26, WP 3.7e. Found by the review of the tutorials before 2.3.0 (run of `siloFed` read cell by cell).

## Context

With inlets, `overfillStress landing` (decision 0173) turns the excess mass of an overfilled cell into pressure where
fast material hits. A hit was any face whose two sides close in faster than sqrt(g h), h the distance of the cell
centres (0.31 m/s for 10 mm cells).

In a flowing tank that also happens above the outlet: the material closes in from both sides, over the gaps that open
and close there. In the tutorial `siloFed` (E 10 MPa) 94 of the 106 faces that counted as hit in the lower part of the
tank stood upright, against 1 of 134 at the heap below the inlet. Each made pressure in the four cells around it:

| Cells below 0.25 m, 40 writes over the 2 s after the opening | Largest pressure in a cell | Median of the largest | Largest speed |
| --- | --- | --- | --- |
| Tank without a feed | 37 kPa | 8.7 kPa | 1.28 m/s |
| With the feed, rule of 0173 | 181 kPa | 13.1 kPa | 2.31 m/s |
| With the feed, rule below | 48 kPa | 10.1 kPa | 1.23 m/s |

The weight of the column is 10.6 kPa. The peaks last a few milliseconds and sit in one or two cells, so the outflow
did not show them (64.0 kg/s/m with the old rule, 60.4 with the new one, both within the scatter of this tank, 0050). 37 kPa without any rule is what a gap gives that closes at 0.3 to 0.5 m/s in a material with a wave speed of
about 80 m/s (rho c v = 40 to 70 kPa).

## Decision

A face counts as hit only if

- it lies across gravity (its normal is within 60 degrees of the vertical),
- the material above it falls faster than sqrt(g h), and
- closes in on the material below as fast.

The rest of 0173 stays: the two cells and three more in every direction take part, and only the mass above the density
that the stress explains counts.

## Consequences

- Where the stream lands nothing changes: mean density 0.13 % off the feed, densest cell +0.3 %, as before
  (`tests/test_silo_inlet.sh`, check 8).
- New check 8b there: a block that slides into a wall moves with `landing` as with `no`, digit by digit.
  `tests/manual/test_fed_silo_stiff.sh` has a new check 5: no pressure above the outlet of a fed tank beyond 8 times the
  weight of the column (@s59@ with the rule of 0173, @s60@ now).
- Cases without inlets do not change. `siloFed` and `coutoHopperFed` were run again.

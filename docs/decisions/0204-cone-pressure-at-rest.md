# 0204: The pressure on the cone at rest is not a fault of the solver

Date: 2026-12-29. Status: accepted. Follow-up of 0108 and 0114.

## Context

In Couto's silo the load cell in the cone (GA0, 0.41 m above the outlet) reads 12.5 to 13.5 kPa in celFoam
before the outlet opens, against 8.61 to 9.61 kPa measured. The manual and the tutorial said why: "gravity
comes on in a full silo", while the real one is filled from the top. That was an assumption. Sia asked
(2026-12-29) whether the warning is true.

## What was done

`tests/validation/silo/rest_fe.py`, a small axisymmetric finite element model with the same material that shares
no code with celFoam, now prints the pressure normal to the wall at the eight load cells, fills the silo in
layers (`--layers`) and takes another wall friction (`--friction`).

| GA0 at rest, kPa | Weight at once | 20 layers |
| --- | --- | --- |
| celFoam, 12 and 4 mm cells | 12.5, 13.5 | |
| Finite elements, 25 and 50 columns, wall friction 0.20 as in the tutorial | 13.5, 13.6 | 12.3 (40 layers 12.3) |
| Wall friction 0.17 and Poisson's ratio 0.25, as measured at rest | 14.8 | 13.3 |
| Measured by Couto | | 8.61 to 9.61 |

Couto's Table 1 gives wall friction 0.14 to 0.20 and a pressure ratio of 0.31 to 0.37 at rest (0.25 / 0.75 = 0.33).
The wall friction of 0.28 in the same table is from discharge: it would lower the pressure to 10.3 kPa, but it
does not belong to this state. A softer bed (2 MPa) changes nothing, an internal friction angle of 25 degrees
gives 11.7. The cells GA1 to GA7 in the cylinder stay within 15 % of the measured ranges in the layered run.

## Decision

- The solver is right for the model it is given: an independent code gives the same pressure.
- The filling explains about a quarter of the difference (13.5 to 12.3 kPa), not all of it. The rest is open.
  Neither the measured wall friction nor the measured pressure ratio closes it.
- The texts say so now. The advice stays: do not size a cone from its pressure at rest. In discharge the
  pressure at the same cell is higher and inside the measured range (22.8 to 23.8 kPa, measured 18.65 to 24.77).

## Consequences

No change of the solver, and no check is changed: GA0 at rest goes on failing in `coutoHopper`. The runs are by hand, as the
model itself (60 s with 50 columns; 25 columns and 20 layers about 30 s).

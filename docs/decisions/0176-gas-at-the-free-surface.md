# 0176 Pore gas at a free surface

2026-12-26, WP F.11

## Context

The review of the gas tutorials before 2.3.0 compared `airImpededHopper` (fine sand running out of a hopper) with
the published rate of fine sand, and looked at where the gas pressure came from. The whole bed stood at -430 Pa
within a few hundredths of a second. A bed of the same sand that falls freely in a tube, where nothing dilates and
the pressure must stay zero, hung on 500 Pa of suction and fell 70 % too slowly. Five faults at the surface:

1. **The void left by a sinking surface filled through the grains.** Rule 3 of 0129 let only the volume of the
   grains cross a surface face. The space the surface left in its cell drew its gas through the bed. The option
   `surfaceCarry` (0133) carries that gas in from above; it was left off and its default was never decided.
2. **A trace of grains resisted the gas like a full cell.** The pressure fell over the whole surface cell, whatever
   it held: +5 % on 20 rows, +13 % on 10. (Listed in STATUS since WP TU.2.)
3. **Swapped weights** in the harmonic mean between two cells: 0.9 % on cells graded 1:6 with two packings. No
   effect on equal cells or equal packing.
4. **Air above the surface** (`gasFlow`): a face that joined the void flow started from rest, a pressure blow each
   time the surface left a cell; and the void cell beside the surface got half the pressure gradient, so its
   velocity stayed at 0.5 to 0.6 of the surface's.
5. **Heat.** `heatTransfer` rebuilt the gas flux carried by the grains with its own copy of the rule, without the
   gas that leaves through outlets. And with one temperature for grains and gas, the gas that had not moved took
   the temperature of the grains that came in. Energy off by 1e-5 to 3e-5 (0146: "not traced").

## Decision

1. `surfaceCarry` is on by default. In a cell at the surface only the strain of the material itself moves gas
   through the pores (`eulerianSolid::strainVolume`). The rest of the cell's change of volume is void that opens
   or closes; it exchanges gas with the void cells beside it. This does not use the solid's velocity on the
   surface face, which is zero when a trace of grains is left at rest above a sinking bed.
2. The gas pressure falls over the material of a cell, not over its void: the resistance of a surface cell counts
   its filled part (`poreGas::bedPart`, at least 1 % of the cell).
3. The two resistances of a face are taken in series with the right distances.
4. `gasFlow`: a new void face starts from the gas velocity of its cells, and a void cell beside material takes the
   gradient that its own faces feel.
5. The gas solver keeps the gas mass that is carried across each face (`carriedFlux`), outlets included, and the
   heat goes with exactly that. Gas that stays in a cell keeps its heat and shares it with the grains that come
   in. What the atmosphere brings to the void cells of a `poreGas` case is counted as heat carried in. With
   `gasFlow` and one temperature, the air in the void keeps its own temperature instead of `voidT`.

`surfaceCarry no` gives rule 3 of 0129 back, for comparisons only.

## Results

`tests/test_gas_free_surface.sh` (10 s, exact solutions):

| Check | Before | Now |
| --- | --- | --- |
| floor pressure under upward flow, surface row 0.1 to 95 % full, 10 rows | up to +13.5 % | 0.00 to 0.09 % |
| fine sand falling freely, pressure (exact 0) | -506 Pa | 0 (`gasFlow` 0.5 Pa) |
| the same, speed after 0.06 s | -70 % | 0.0 % |
| two packings on graded cells | 0.87 % | 0.000 % |

`tests/test_gas_heat_balance.sh` (10 s): energy balance 2e-5 before, 1e-14 now, with one temperature, two,
gas properties that follow the temperature, and gas flow in the void.

`fluidisationOnset`: minimum fluidisation velocity 33.7 mm/s against 33.55 from the drag law (33.2 before).

`airImpededHopper`, rate with gas over the dry rate, against Verghese and Nedderman (1995) for sands:

| Grain size | Before | Now | Published formula | The same with feedback |
| --- | --- | --- | --- | --- |
| 0.1 mm | 0.36 | 0.52 | 0 | 0.50 |
| 0.15 mm | 0.59 | 0.73 | 0.59 | 0.72 |
| 0.2 mm | 0.73 | 0.83 | 0.79 | 0.83 |
| 0.5 mm | 0.95 | 0.97 | 0.97 | 0.97 |
| 1 mm | 0.98 | 0.98 | 0.99 | 0.99 |

The published formula, w = sqrt(1 - L/d^2) with L = 1.48e-8 m^2, takes a suction that does not depend on the rate.
In Darcy's law the suction is proportional to the flow that causes it, which makes it w^2 + w L/d^2 = 1 (last
column; our reading, not published). The two part only below 0.2 mm.

The suction now comes only from the sand loosening on its way to the outlet, as the theory of air-impeded flow
says. The ratio at 0.2 mm stays at 0.83 on cells half the size and at 0.84 with five times the stiffness (the rates
themselves move by up to 20 %), and follows the dilation angle: 0.99, 0.83 and 0.62 with psi 0, 1 and 5 deg.

## Limits

- The lowest row of cells carries 1 % less stress than the weight less the gas pressure (first-order wall cell).
- The formula holds for sands of narrow size distribution; its constant contains how much the sand loosens. Here
  the dilation angle sets that, and 1 deg happens to fit. Below 0.2 mm the solver slows the flow less than the
  formula.

## Consequences

- Runs with gas and a surface that moves change, the finer the grains the more. Repeat those of 2.2.3 or older.
- Runs without gas, and gas in a box without a free surface, do not change.
- Hot grains fed into cold air now share their heat with the air of the cells they reach (0.6 % grains at 70 C in air at
  20 C: 63.8 C). `tests/test_silo_inlet.sh`, check 12, compares every fed cell with that heat balance; it expected the
  temperature of the feed before.

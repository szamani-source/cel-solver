# 0182 Thin layers carry no stress, and every flow between filled cells counts

2026-12-26, WP 3.7g. Found when five GitHub checks failed with decisions 0180 and 0181.

## Context

Four rules let rounding decide what happens next, three of them on amounts of material that are mere rounding. The
result then differed between one and four processors, and in part it was wrong as well.

1. **Dropped flows.** The remap dropped every flow below 1e-9 of a cell, so that rounding does not seed dust in empty
   cells. Inside a bed that settles or swells slowly every flow is that small. The cell above still moved down, so voids
   of up to 1e-9 opened between full cells, and each void took the load off a face for a step.
2. **Traces.** A cell that gave all its material away kept the rounding of the subtraction, 5e-18 of a cell. It counted as
   material, with a temperature.
3. **Thin layers.** The surface of a rising bed enters the next row of cells as a layer of 1e-9 to 1e-5 of a cell. The
   strain of the material in a partly filled cell is the strain of the cell over its fill (0021, rule 5). For such a
   layer a sideways speed of 1e-11 m/s is enough to take all its load off in one step. Whether that last digit pointed
   out or in decided if the layer was unloaded, and the layers bounced on the bed, each column in its own phase.
4. **Shear limit of a face** (rule 8, 0023). The shear that the jump between two cells adds to a face is cut back until
   the yield function is no larger than without it, by 20 halvings. A face between a full cell and a thin layer is beyond
   yield even without the jump: the full cell's stress along the face, and next to no pressure across it. There the
   yield function is flat around zero shear, so a change of 1e-16 in the stress moved the shear by 1e-8 of it. For a
   layer of 1e-4 of a cell that is a jump in speed of 5e-12 m/s in one step, from a difference of 1e-18.

## Decision

- Between two cells that both hold more than 1e-9 every flow counts. The floor stays for flows into empty cells.
- A cell that keeps less than 1e-14 of the mass it had is empty.
- In materials with a finite tensile strength (all bulk solids) a layer thinner than 1e-4 of a cell carries no stress of
  its own. It keeps its mass and speed and lies on what is below it: the contact force of the face carries its weight.
  Layers in elastic and J2 materials keep their stress, since they are bonded to the rest.
- In a plane or a wedge `capShear` has a formula in place of the halvings. The direction across the plane is a principal
  one; the yield function then grows with the radius R of the circle of the other two stresses alone, and reaches zero at a
  radius Ry that the stress across the plane sets. "No larger than without the jump, or zero" becomes
  |tb + x tj|^2 <= |tb|^2 + max(0, Ry^2 - Rb^2), with tb the shear without the jump tj and Rb its radius: a quadratic
  equation for the part x of the jump that the face takes. In 3D the halvings stay.
- The share of a step in which two sides touch (`contactShare`, 0180) counts, and the limit on the void a cell holds
  back (0181) sets in without a step.

There is no setting. Code: `eulerianSolidRemap.C`, `remapFreeSurface`; `eulerianSolidLagrange.C`, `contactShare` and
`capShear`.

## Results

| Case | Before | Now |
| --- | --- | --- |
| Bed under gas, 1 against 4 processors, speeds (`test_gas_parallel.sh`, limit 1e-8) | 6.6e-4 | 2.1e-10 |
| Venting column, 1 against 4 processors, speeds (`test_gas_flow.sh`, limit 1e-10) | 5e-10 | 5e-14 |
| Largest speed in a bed that swells under a weak gas flow | 0.8 mm/s, noise | 0.002 mm/s |
| Heat carried on 2 processors against 1 (`test_carried_temperature.sh`, limit 1e-10) | 1.4e-10 | 4e-15 |
| Collapsing column at 0.02 s, 1 against 2 processors, stress (`test_collapse.sh`) | 4.8e-10 | 1.3e-15 |
| The same at 0.1 s, with decisions 0183 and 0184 (limit 1e-10) | 2e-6 | 2e-12 |
| Bed lifted by gas: way from its velocity against way of its centre | +27 % | +0.7 % |
| The same: growth of the rise speed with the gas speed (theory 1) | 1.14 | 0.99 |

The last two rows are the physics of it. A bed that is lifted as one piece rises at the gas speed less the speed at which
it lifts. Before, the velocity of the bed held noise that moved nothing.

## Consequences

- `tests/test_fluidisation.sh` has a new check: the bed goes where its velocity says (3 %). It writes twice as often, so
  that the fit of the rise speed has points enough; its window and limits are the same.
- The exception of decision 0177 is needed in one of its three checks only (`test_fluidisation.sh`). The other two have
  their first limits back.
- The layer at the top of a bed moves with up to g h / c (0.3 mm/s for 2.5 mm cells and 80 m/s) relative to the bed when it
  is thinner than 1e-4 of a cell. That is the speed at which its contact carries its weight; it moves no material.

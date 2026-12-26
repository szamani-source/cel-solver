# 0191: Friction of a wall under flowing material; the strength holds for predicted stresses

Date: 2026-12-26. Status: accepted. Work package 3.7j.

## Context

The dam break on 5 mm cells ran 33 % too far without gas. Its bulk agreed with the 10 mm run; only the thin front sheet
ran on. A sheet on a floor has an exact solution, and that was never tested: nothing but friction acts along it, so on a
floor smoother than the material it slows at g tan(delta), whatever its thickness, stiffness and cells. On a rougher
floor the material shears inside. With a coaxial flow rule and no dilation the floor then carries sin(phi_m) of the
normal stress, and the sheet slows at g sin(phi_m).

With `flowImpedance` (0040), walls of the mesh gave between -13 % and 100 % of that friction when their angle came near
the material's. Material of 30 degrees on a floor of 26 degrees was driven forward by the floor, and the cell at the floor
reached 7 m/s from 1 m/s while the one above it ran backwards. Two rules caused it, and the search for them showed a third
fault:

1. **The wall took over the shear stress of the cell.** Beside a flowing cell the wall's traction was the cell's own shear
   stress plus the small viscosity of the mu(I) law, cut at the wall's friction. The cell's stress is not the wall's: it
   lags behind, it belongs to the middle of the cell (half the weight in a layer one cell thick), and once it had the
   wrong sign the wall pushed the material along. A wall that slides must take energy out.
2. **The predicted stress knew no strength.** The second-order step predicts the stress half a step ahead with the elastic
   law. In yielding cells the part along the plastic flow is dropped (0040, 0137), but not the part that turns the
   principal axes. A bed at rest that starts to shear was predicted at 3180 Pa where it can carry 155 Pa. Between two
   flowing cells no shear cap follows, so the faces pushed the cell at the floor forward. Stiff sand suffered most, since
   the overshoot grows with E: this is why it flowed more slowly out of a tank than soft sand.
3. **Sand carried by the gas** (`frictionOnly`). Where the pore pressure carries everything the effective stress is zero up
   to rounding, and the sign of that rounding decided whether the cell flows or is elastic. The next step then differed by
   1 % of the speed.

Bodies and STL walls never used the first rule and were right. Smooth silo walls (11 degrees against 30) were right too:
there the cell's stress reaches the wall's friction at every step.

## Decision

- `wallFace`: the elastic solution decides whether the wall slides and which way. The shear on a sliding wall is its own
  friction or, if less, what the flowing material can carry there: the larger of the cell's shear stress in that
  direction (with the viscosity, as before) and sin(phi_m) of the wall's normal stress. If the material carries less, it
  shears and the wall holds. Below that strength the rule of 0040 takes over with a weight, elastic shear over strength,
  so slow layers keep their exact profile and nothing jumps. A first version switched at the friction limit; the
  turned-mesh test (0190) showed rounding growing at once.
- With `flowImpedance` or `yieldShearJump no`, the predicted stress of every cell is brought back to the strength: the
  deviator is scaled at the same mean stress to what the static law carries there, or to what the cell holds now if that is
  more. Applied to yielding cells only it would jump at the 3 % band that marks them. Materials with their own check
  (`strengthRatio`, Drucker-Prager) use it.
- Material without cohesion whose weight the gas carries completely (support above 1 - 1e-9) flows.

There is no setting. Without `flowImpedance` and with `yieldShearJump yes` (the defaults) nothing changes by a single digit.
Code: `eulerianSolidLagrange.C`, `wallFace`, `shearLoad`, `afloat` and the predictor.

## Results

`tests/test_sliding_layer.sh` (new, about 20 s), slowing over tan(delta) or sin(phi):

| Layer, material 30 degrees | Before | Now |
| --- | --- | --- |
| Floor 22, one cell thick | 0.62 | 1.000 |
| Floor 22, 8 cells thick | 0.994 | 1.000 |
| Floor 11.3 (silo wall) | 1.000 | 1.000 |
| Floor 26, 8 cells thick | -0.28 | 1.000 |
| The same at 10 MPa | 0.77 | 1.000 |
| 3D, across the cells at 37 degrees | 0.73 | 1.000 |
| Floor 40 (shears inside), silo rules | 1.11 | 1.02 |

The steady layer with its exact velocity profile (`tests/manual/test_inclined_layer.sh`) stays within its limits: 0.7 %
at 1 and 10 MPa. The turned dam break (0190) now agrees with the straight one to 1e-13, rounding alone grows to 1e-12 in
4 ms (5e-4 before).

The tank of `siloDischarge` (10 mm cells) gives 88 kg/s per metre with 10 MPa sand (74 before) and 89 with 0.1 MPa sand:
the flow no longer depends on the stiffness, as in Beverloo's law and in experiments. Hopper with STL walls 100.9 (101.3).

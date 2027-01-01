# 0232: The elastic damping of flowing material was the gap between 3D silos and the wedge

Date: 2027-01-01. Status: accepted (finding, no change of the solver). Closes the question of WP SC.19.

## Context

Decision 0203 found that a 3D quarter of the small conical silo, cubic cells of 9.8 mm cut by an STL cone, discharges 26 % less mass than the
axisymmetric wedge on the same cells in the first 0.1 s, with and without the wall rules. The cause was open. The same case fails the check of the wall
stress above the corner (`test_wall_rules_plane_3d.sh quarter`): 17 % below the wedge 50 ms after the opening and 19 % below it over 81 to 100 ms, limit 15 %.

## Finding

Both runs use the solver's plain flow rules. There the face solver damps each difference of speed with the elastic impedance, also in material that
yields (decisions 0137, 0138). The setup tool with its default `rules: recommended` and the silo
tutorials (`coutoHopper` with its option `slowflow`) leave that damping out (decision 0185). The quarter and the wedge were
continued from the saved state at the opening with those rules:

| | Plain rules | `yieldShearJump no`, `slowFlowJump yes`, `fullBlendVoid (0.02 0.2)` |
| --- | --- | --- |
| Mass discharged in 0.1 s, full silo: quarter | 0.559 kg | 0.887 kg |
| The same: wedge | 0.756 kg | 0.929 kg |
| Quarter against wedge | -26 % | -4.5 % |
| Stress above the corner, quarter against wedge, at 50 ms | -17 % | -2 % |
| The same, mean of 81 to 100 ms | -19 % | +5 % |

Why 3D suffers more was not tested. The likely reason: in the wedge the cells lie along the flow, in a cone cut out of cubic cells the flow crosses them at
an angle, so there are more differences of speed to damp. The flat-sided silo shows the same damping in its wall stress (decision 0226).

One more part of that check fails with either set of rules: the wall cells against the cells inside at 0.26 m, limit 5 %. The quarter gives +6 and +4 % (cells
less and more than half open) with the plain rules and +16 and +10 % with those of the silo cases. That is no layer at the wall. The reference wedge has +14 and +13 % on the
same cells: its vertical stress falls smoothly from the wall inward (3.23, 3.06, 2.84, 2.75, 2.62 and 2.47 kPa in the first six columns) at a constant
horizontal stress. On cells of 9.8 mm the check reads that slope as a difference. On 4 mm cells the wedge stays within 3 % with the rules of the silo cases.

## Consequences

- No change of the solver or of a check. `test_wall_rules_plane_3d.sh` keeps its rules and limits, so its parts `plane` (one value, 15.2 %) and `quarter` (three values) go on
  failing. `CEL_WALL_RULES` runs them with the rules of the silo cases.
- A case written by hand needs the three settings (`tutorials/LESSONS.md`, Flow rules), in 3D most of all. Without them stiff material flows too slowly.
- Left of WP SC.19: 4.5 % at 8 cells across the outlet radius, goal 3 %.

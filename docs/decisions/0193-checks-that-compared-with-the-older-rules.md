# 0193: Five checks made sharper where they measured something else

Date: 2026-12-26. Status: accepted. Work package 3.7j (follow-up).

## Context

With the wall friction of decision 0191 the full test suite had six red tests. Each was followed to its cause. None of them
showed a fault of the solver. No limit was made wider.

## What was found, and what changed

| Test | What it read | Cause | Change |
| --- | --- | --- | --- |
| `test_thermal_restart_balance` | A continued run differs by 8e-8 of the energy (limit 1e-9) | The tutorial writes 8 digits, and the rounding of the start fields grows in the flowing sand | The test writes 17 digits. The two runs are then equal to the last digit; limits 1e-9 lowered to 1e-13 and 1e-12 |
| `test_carried_temperature` | Two processors against one: 3.1e-10 at 0.2 s (limit 1e-10) | The fed stream now falls freely (0173) and lands at 0.164 s, inside the compared time. In it the normal stress is zero but for round-off, whose sign decided whether two cells touch, and without `shearCap` a touching face passes any shear | `shearCap yes` in the case: no pressure, no shear. Agreement 7e-15, and now compared to 0.4 s instead of 0.2 s, same limit |
| `test_stl_silo` | Tank with STL walls 5.8 % slower than with mesh walls (limit 5 %) | See below | Compared with the recommended rules, limit 3 %, reads +0.3 %; and with the older rules with the outlet edges on mesh lines, limit 5 % as before, reads +3.8 % |
| `test_wedge_silo` | Round silo on the wedge mesh against a quarter in 3D with a square outlet, 5 mm cells, by hydraulic diameter: -8.6 % (limit 3 %) | With the older rules the flow comes in pulses, and the check compares a short window. Both let out the same mass within 0.2 % | Compared with the recommended rules on 5 mm, same limits (3 % by hydraulic diameter, 10 % by area): -1.7 and +5.2 %. New check: the wedge against a quarter in 3D built from the same cells, 10 mm, limit 1 %, reads -0.1 % |
| `test_air_impeded` | The flow of fine sand in vacuum changes by 3 % with the grain size (limit 2 %) | Beverloo's own term (D - k d)^2.5, plane (D - k d)^1.5, changes by that much | The limit of 2 % holds against that term |

**The STL tank.** With the older rules (mu(I) and `flowImpedance` alone), 10 mm cells, 0.1 MPa, against 69.5 kg/s per metre with
mesh walls and a mesh floor:

| STL parts | Rate |
| --- | --- |
| Side walls only, cutting cells at 25 or 75 % | 68.8, 70.0 |
| Floor only, outlet edges on mesh lines | 71.1 |
| Walls and floor, outlet edges on mesh lines | 71.9 |
| Walls and floor, outlet edges in the middle of a cell | 66.4 |
| Walls and floor, outlet edges at 25 and 75 % of a cell (the case of the test) | 65.4 |

So walls and floor are right, and an outlet edge that cuts through a cell costs up to 8 % with six cells across the outlet.
With the recommended rules (0185) the same tank gives 94.4 against 94.2.

## Consequences

- Put the edges of an outlet on mesh lines where you can, above all with an older set of rules (LESSONS.md, walls).
- For a restart that continues exactly, write 17 digits (`writePrecision 17`).

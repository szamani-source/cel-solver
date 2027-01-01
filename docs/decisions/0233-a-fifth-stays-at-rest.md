# 0233: A fifth of the alternating part stays at rest

Date: 2027-01-01. Status: accepted. Changes 0227.

## Context

With 0227 nothing of the alternating part of the lasting correction (0207) stayed in the strain of material at rest. `test_silo_inlet.sh` then failed, check 4 on 5 mm
cells: an inlet presses with 1000 Pa on a full box that stands still. The largest pressure at a face of the inlet was 1152 Pa (limit 1100), in version 2.4.0
1051 Pa. The full test run on the server found it. The local list of tests for 0227 and 0228 did not have this test.

## Finding

The box is symmetric and the stress was not. Under one edge of the inlet the second row went from 937 to 750 Pa within 0.6 s, under the other it stayed, and a peak grew
beside it. The pattern is three to four cells wide, so `zigzagShare` (0227) does not take it for a zigzag. The sand under the edges yields, and a small
difference grows there as long as nothing damps it. The same case with one term changed at a time, largest pressure at the inlet from 0.3 to 0.9 s [Pa]:

| | pressure |
|---|---|
| 0227 and 0228 | 1150 to 1189 |
| `stressJumpCatchUp 0` | 1052 to 1064, symmetric |
| `quietSpeed 0` | 1051 |
| all of the exchange at rest | 1073 |
| a twentieth of the alternating part at rest | 1143 to 1184 |
| a tenth | 1082 to 1101 |
| a fifth | 1063 to 1068 |
| three tenths | 1057 to 1065 |
| half | 1054 to 1062 |

With the long memory of 2.4.0 the part d - D of the correction damped such a pattern. The short memory of 0228 takes that away, and 0227 had taken the rest.

## Decision

At rest a fifth of the alternating part stays in the strain: its share is max(m, 0.2), with m from 0227. The faces beside the axis of a wedge keep all of it, as before.
The exchange does not change.

## Results

| | limit | 0227 and 0228 | now |
|---|---|---|---|
| `test_silo_inlet.sh`, check 4 on 5 mm cells | 1100 Pa | 1152 | 1064 |
| `test_corner_creep.sh`, below the corner against finite elements | 5 % | -3.6 % | -4.0 % |
| the same, above the corner | 10 % | +5.3 % | +4.2 % |
| the same, change from 0.75 to 1.5 s | 2 % | 1.3 % | 1.5 % |
| `test_stl_wall_rest.sh`, STL wall at the floor against mesh wall | 6 % | +3.0 and +4.3 % | +4.5 and +5.0 %, steady |

With all of the alternating part at rest the last one was +8.1 % and growing (0227).

## Other forms

- `quietSpeed 0.003` instead: the inlet is good (1062 Pa), but at the corner the stress changes by 2.0 % and is 5.0 % low below it.
- `stressJumpCatchUp 10` instead of 30: the inlet is good (1063 Pa), below the corner 6.0 % low.

## Consequence

After a change of the step the whole list of tests runs before a push, not a choice of it.

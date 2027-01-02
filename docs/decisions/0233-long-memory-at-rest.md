# 0233: Material that stands has its long memory

Date: 2027-01-01. Status: accepted. Completes 0227 and 0228.

## Context

0227 took the alternating part of the lasting correction (0207) out of the strain of material at rest, and 0228 made the memory of that correction
short, 3 wave crossings instead of 100, where the material is slow. `test_silo_inlet.sh` then failed, check 4 on 5 mm cells: an inlet presses with 1000 Pa on a full box that
stands still. The largest pressure at a face of the inlet was 1152 Pa (limit 1100), in version 2.4.0 1051 Pa. The full test run on the server found it. The
local list of tests for 0227 and 0228 did not have this test.

## Finding

The box is symmetric and the stress was not. Under one edge of the inlet the second row went from 937 to 750 Pa within 0.6 s, under the other it stayed, and a peak grew
beside it. The pattern is three to four cells wide, so `zigzagShare` (0227) does not take it for a zigzag. The sand under the edges yields, and a small
difference grows there as long as nothing damps it.

What damps it is the part d - D of the correction, and that is the larger the longer the memory of D. With 3 crossings next to nothing is left of it for anything that grows
slowly. But the short memory has a purpose only while the bed settles: then the steady stress steps are new and have to be learned. In material that stands nothing is new.

## Decision

The faster memory (0228) gets the share m = v^2/(v^2 + v0^2) of 0227, v0 = `quietSpeed` sqrt(g h):

    1 + m k D^2/(D^2 + (0.3 s)^2 + ...)

So the memory is long in flowing material (0228), short while a bed settles, and long again once it stands. 0227 stays as it was. No new setting.

## Results

Largest pressure at the inlet from 0.3 to 0.9 s, the memory short only above the speed r v0 [Pa]:

| r | 0 (0227 and 0228) | 0.03 | 0.1 | 0.3 | 1 (chosen) | 3 |
|---|---|---|---|---|---|---|
| pressure | 1189 | 1190 | 1180 | 1105 | 1091 | 1080 |
| left and right alike | no | no | no | nearly | yes | yes |

The corner gains too: it stands stiller than with any form before.

| | limit | 0227 and 0228 | now |
|---|---|---|---|
| `test_corner_creep.sh`, change from 0.75 to 1.5 s | 2 % | 1.3 % | 0.4 % |
| the same, below the corner against finite elements (73.8 kPa) | 5 % | -3.6 % | -3.0 % |
| the same, above the corner (22.4 kPa) | 10 % | +5.3 % | +5.9 % |
| `test_angled_wedge.sh`, 64 mm above the corner against finite elements | 5 % | -2.9 % | -2.7 % |
| `test_silo_inlet.sh`, check 4 on 5 mm cells | 1100 Pa | 1152 Pa | 1079 Pa |
| `test_stl_wall_rest.sh`, stress at the floor beside an STL wall against a mesh wall | 6 % | 3 to 4 % | 1.5 to 2.2 % |

With r = 3 the value below the corner is -4.3 %: part of the settling then counts as rest.

## Other forms

- A fifth of the alternating part stays in the strain at rest, whatever it is. The inlet is good (1064 Pa), and so is `test_corner_creep.sh`. But it goes on carrying stress
  away: in `test_angled_wedge.sh` the sensor above the corner read 14.1 % low (limit 5 %), and in `test_air_impeded.sh` dry sand ran out 2 % faster (mean of 20
  runs with five grain sizes and four time steps, 20 more with the form without it), which put one size 5.1 % off the trend (limit 5 %).
- `quietSpeed 0.003`: the inlet is good (1062 Pa), but at the corner the stress changes by 2.0 % and is 5.0 % low below it.
- `stressJumpCatchUp 10` instead of 30: the inlet is good (1063 Pa), below the corner 6.0 % low.
- All of the exchange at rest: 1073 Pa, but the creep at the corner stays (0227).

## Consequences

- After a change of the step the whole list of tests runs, not a choice of it, before a file goes to a user.
- A symmetric case whose stress is not symmetric shows a fault of this kind early.

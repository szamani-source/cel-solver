# 0180 Contact across a gap that closes in the step

2026-12-26, WP 3.7f. Found by the review of the tutorials before 2.3.0 (fed tank at E 10 MPa, read cell by cell).

## Context

A partly filled cell holds its material as a slab that lies against the fuller neighbour (0021, rule 2). A face is in
contact if the material of both sides touches it. If only one side does, the face is free: no force, and it moves with
the side that touches it (rule 4).

That is right while the gap stays open. It is wrong for a gap that is closed before the step ends. Take a cell L that
is 99.9 % full. Its slab leans to the left, so 0.01 mm of void lies at its right face. The cell R to the right is a
third full, spread, and touches the face. L moves right at 0.6 m/s, R moves left at 0.3 m/s:

- the face moves with R, to the left, and carries no force;
- the remap brings material of R into L, which is full: its density and pressure rise;
- the pressure of L cannot act on R through that face. It pushes against the full cells on its left, and L speeds up
  to the right;
- the material that comes in keeps the hair of void open, so the face stays free.

The cell gained 200 kPa and 2 m/s within 6 ms, then the gap opened and the material shot out: a burst. In a tank with a
feed this gave up to 124 times the weight of the column and 10 m/s. Silos without a feed had it too, in single cells for
a few milliseconds, so the averages in the pages did not show it: 137 kPa in `stlSilo`, 37 kPa in `siloDischarge`,
where the weight of the column is 10.6 kPa. All versions up to 2.2.3 have this rule.

It is also why fast material landed too dense (0173): the cell on top of the heap had a hair of void below or above and
was filled beyond its volume.

The same rule made noise in a bed at rest. Round-off leaves a void of 1e-10 here and there. If such a cell leans away
from a face, the face lost its whole load for that step: the two cells sprang apart with 8 mm/s, lost or gained up to
16 % of the full weight, and were pressed together again within a few steps. In a lake on leaning cells
(`tests/test_angled_free_surface.sh`) one moment in three showed a pair more than 2 % off, in 2.2.3 as well. The test
looked at one moment and passed by chance.

## Decision

Two sides are in contact as well if the gap between them closes within the step (`meet`, eulerianSolidLagrange.C). Until
they meet, both surfaces carry no load, so each moves with its material plus what the material springs back when its
pressure p is let go, the one-sided acoustic relation p / z:

    dt ( vL.n + pL/zL - vR.n + pR/zR )  >  h ( gL + gR ),   g = 0 for a side that touches the face, else 1 - alpha

n points from L to R, h is the distance of the cell centres, p = -n.sigma.n, z = rho c_p. The face then gets the Riemann
solution as any contact face, for the part of the step that is left once the gap is closed: the face carries this share of
the contact force and moves with the free surface before that (`contactShare`). This is the exact condition for two
elastic pieces with a gap; there is no switch and no constant. The same holds at walls, for mesh walls and STL walls (`meetsWall`), with the wall's speed and the void volume
over the wall's area as the gap.

The first form had only the velocities. It stopped the bursts, but not the noise at rest: there nothing moves, and it is
the pressure that closes a gap of 1e-10. At 4 kPa and 10 MPa the springback closes a void of 1e-4 in one step.

`overfillStress landing` (0173, 0178) is gone. It added pressure in overfilled cells where fast material lands, to push
out what should not have come in. With contact nothing comes in, and the density is right without it. It was never in a
release. `overfillStress yes` (0133) stays for the fluidised dam break and is off by default everywhere.

## Results

| Case | Largest pressure in a cell, before | Now |
| --- | --- | --- |
| `stlSilo`, 2 s of discharge, 46 writes | 137 kPa | 11.4 kPa |
| `siloDischarge`, the same | 36.7 kPa | 10.8 kPa |
| Fed tank, E 10 MPa, every step: no feed / matched feed | 6 / 85 column weights | 2 / 4 |
| The same with the landing rule of 0173 | up to 124 | not needed |

| Case | Before | Now | Exact |
| --- | --- | --- | --- |
| Lake at rest on leaning cells, largest error of the weight at 40 moments | 7.2 % (other time steps: up to 16 %) | 0.24 % at every time step tried | 0 |
| Stream lands after 0.8 m, no landing rule: mean density | +1.9 % | +0.1 % | 0 |
| the same, densest cell | +14.8 % | +2.0 % | 0 |

Flow rates, together with decision 0181: `stlSilo` 71 to 73, `siloDischarge` 60 to 69 kg/s per m.

The noise also changed the flow. Fed tank at 10 MPa, 1 to 2 s after the opening, kg/s per m (it should not depend on
the feed):

| Feed | 62 | 31 | none |
| --- | --- | --- | --- |
| velocities only (first form) | 52, after 1.4 s at 42 | 62 | 65 |
| with the springback | 64 | 62 | 66 |

False motion also spread heaps. Sand (friction angle 35 deg) poured from 0.3 m into an empty box
(`tests/test_inlet.sh`), slope of the two sides, with decision 0181:

| Cells | Time | Before (2.2.3) | Now |
| --- | --- | --- | --- |
| 10 mm | 3 s | 22 deg | 35 and 31 deg, 10 mm/s at most |
| 5 mm | 1.5 s | 5 and 6 deg | 28 and 25 deg, 21 mm/s at most |
| 5 mm | 3 s | | 25 and 22 deg, 4 mm/s at most |

Before, the heap ran flat on the finer mesh, like water. Now it comes to rest below its friction angle. It settles
slowly, because the damping of the scheme (0036, 0160) is no longer hidden by the noise; `fullBlend yes` brings it to
rest at once, at 18 deg on both meshes.

## Consequences

- `tests/test_inlet.sh`, check 6: a heap on 5 mm cells must be at rest and stand at 15 to 37 deg. Before, the check asked
  only for rest (20 mm/s after 1.2 s) on 10 mm cells, where the old rule passes and the new one is still settling. It
  now looks after 2.5 s and asks for 10 mm/s.
- `tests/test_vertical_cut.sh`: the smallest cohesion with which a 0.1 m vertical cut stands is now 240 to 250 Pa on
  5 mm cells and 250 to 260 Pa on 2.5 mm; it was 250 to 275 Pa on both. Limit analysis gives 240 Pa (log spiral, Chen
  1975). The test asked for 250 to 300 Pa and now asks for 230 to 275 Pa.
- A box filled from the top locks in less sideways stress: K 0.68 in place of 0.87 (0114; 0.42 when placed with
  gravity on). `tests/test_rest_relax.sh` checks first that there is something to cure; that limit is 0.55 now, not 0.7.
- Material of less than 1e-12 of a cell (round-off dust) keeps its mass. It was dropped at every step before; with
  62 such drops a falling plug lost 1.2e-12 of its mass (`tests/test_wedge_void.sh`, limit 1e-12), now 1e-15.

- `tests/test_angled_free_surface.sh` looks at 41 moments instead of one, with a limit of 1 % (5 % before).
- `tests/test_silo_inlet.sh`, check 8 (density where a stream lands) fails without the condition.
  `tests/test_fed_silo.sh` has a new check 5: no burst at any step. `tests/manual/test_fed_silo_stiff.sh` runs it at
  10 MPa, where the old rule fails.
- Every case with a free surface changes in the last digits or within its scatter. All tutorials were run again.
- Packed beds, columns and bodies without partly filled cells do not change.

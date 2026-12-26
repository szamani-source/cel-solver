# 0187: One void per cell in the strain step, and no shear across a gap

Date: 2026-12-26. Status: accepted. Work package 3.7i.

## Context

The picture of the smooth pile in `tutorials/solid/adhesivePile` showed a film of clay, one cell wide, that
climbed beside the pile at 0.2 m/s while the pile went down at 0.1 m/s. Nothing pushes it up. Read cell by cell and
step by step, it had two causes. Both are in every version up to 2.2.3.

**The void was used once per axis.** In a partly filled cell compression closes the void before it strains the
material (0021, rule 5). The rule worked on each axis alone. A cell 99.94 % full, squeezed by 0.06 % along x and by
0.03 % along y, closed its void of 0.06 % twice: no strain on either axis, no pressure, and 0.03 % more material than
the cell has room for. The remap clips the fill to 1 and keeps the mass. Every step the same again: the cell got 40 %
too dense within 40 ms and never pushed back. Decision 0181 cured the same mistake in the remap.

**Material was sheared across a gap.** A face whose sides do not touch carries no force, but it has one velocity, and
that velocity went into the strain of both sides:

- at a wall it was the wall's own speed (zero for a mesh wall), as if the material stuck to it;
- between two cells it was the speed of the side at the face, or the mean of the two.

Along the face that is false: nothing holds the material there. Elastic blocks 7 mm apart that slide past each other
at 4 m/s got 0.8 MPa of shear stress. Material without cohesion hardly notices, since it carries no shear stress
without pressure. In clay the false stress reaches the full strength, and it is let go in jumps at the next contact:
10 kPa at G = 1 MPa is worth 0.24 m/s, the speed of the film.

## Decision

1. The axes of a cell share its void. Each closes what it would close alone; if the material then needs more room than
   the cell has, all axes give back the same share of the void they used, and that part strains the material. The
   volume of the material is then never more than the volume of the cell, by construction.
2. While the two sides of a face are apart, each strains with its own speed along the face: its velocity plus what it
   springs back when its shear stress is let go, `v - tau / (rho c_s)`. This is the speed of a free surface, as at an
   open top. Across the face nothing changes: gap and volume are counted as before. If the gap closes within the step
   (0180) both speeds count for their part of the step.

There is no setting. Code: `eulerianSolidLagrange.C` (`alongFree`, `apart`, and the void closure in the constitutive
update).

## Results

Largest density error (density of a full cell against the one its pressure explains):

| Case | Before | Now |
| --- | --- | --- |
| `adhesivePile`, smooth pile | +40 % | +0.01 % |
| `adhesivePile`, rough pile | +8.8 % | +0.01 % |
| `fluidisedDamBreak`, front of the flow | +14.9 % | +0.04 % |
| `stlHopper`, the whole fill after 2.5 s (extra mass) | +1.0 % | +0.09 % |
| Elastic block that flies into a corner, 3.6 m/s | +0.70 % | +0.05 % |

Flow rates change by about 1 %: `siloDischarge` 73.6 to 74.4, `stlHopper` 102.1 to 101.3 kg/s per m. The force on the
piles does not change (5.8 and 3.3 kN/m).

## Consequences

- `tests/test_gap.sh`: the block in the corner; two blocks, a block and a mesh wall, a block and an STL body that slide
  past each other across a gap (no stress, no change of speed). All five fail with the old code.
- All tests and tutorials with a free surface were run again.
- A travelling corner still loses its shape in the remap (0181). Two blocks that pass each other at a distance below one
  cell therefore touch after a while; the test looks before that.

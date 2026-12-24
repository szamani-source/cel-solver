# 0166 No stress slope to an STL wall where a cell's void costs stress

Date: 2026-12-24. Status: accepted. Adds to rule 1 of decision 0142.

## Context

The small test silo of decision 0165 with 1 mm cells along the wall became unstable 0.027 s
after the outlet opened, with the default scheme: the speed in one cut cell on the cone just
above the outlet went from 11 to 170 m/s within 0.005 s. With `linearWalls yes` the same run
was stable. Meshes with 2 mm cells and coarser did not show it, nor did the 1 mm mesh whose
wall-following mesh line lies 10 mm outside the wall (the default); the failing mesh has that
line 2.5 mm outside the wall.

Traced back through the saved states and by replays of the first 20 ms:

1. The defect is there at rest, before the outlet opens. Four cut cells (with their mixing
   groups) on the cone, 7 to 24 mm above the outlet, are half empty after 0.04 s of settling
   and stay so: volume fraction 0.500, no stress, beside cells at 6 to 9 kPa, moving away from
   the wall at 0.1 to 0.2 m/s. A fifth sits at a void of 1e-3. The discharge starts from this
   state.
2. It begins in the first 2 ms, at stresses of a few Pa. While gravity comes on, about 2,000
   cells at the walls open a trace of void (1e-9 to 1e-6); nearly all close again. A cell with
   void takes compression into the void first and builds no stress until the void is closed
   (decision 0031: full means a void below 1e-12).
3. The stress slope of decision 0142 was still taken between such a cell and the loaded cell
   inward of it, down to a volume fraction of 0.5. From no stress in the group to the
   neighbour's compression, the slope points into tension towards the wall. It is used in three
   places: the members of a mixing group take the line's value at their own position
   (`mixSmallCells`), the covered cells take it as ghosts, and the wall face takes it at the
   wall. A wall face whose state is in tension separates and moves back by tension over
   impedance (`wallFace`). A real tension is released that way within a step; this one is made
   again every step, because the cell's stress stays zero and the neighbour stays loaded. So
   the face retreats steadily, the void grows with the load, and the cell empties until its
   volume fraction falls below 0.5, where the old rule switched the slope off.
4. Replays of the same loading with one rule changed (largest void below the free surface):

   | Change | after 3.5 ms | after 9.5 ms |
   |---|---|---|
   | none | cells drain (0.5 after 40 ms) | |
   | `wallStressExtrapolation no` | the cell refills | |
   | `linearWalls yes` | the cell refills | |
   | `fullBlend`, `normalCap`, `spreadLayers`, `shearCap` off, one at a time | no difference | |
   | no tension at the wall face only (limit in `wallExtrapolation`) | 1.1e-3 | 9.9e-2 |
   | slope scaled by the weight of the full rules (0049) | 1.4e-4 | 4.0e-4, not closing |
   | no slope while a cell holds any void (above 1e-12) | 1.2e-6 | 2e-9 (8.5 ms) |

5. The last row stops the drain but is too strict: `tests/test_stl_wall_rest.sh` failed with
   it (wall column creep 0.024 and 0.032 mm/s, limit 0.01; wall stress at the floor 6.9 and
   9.9 % above the mesh-patch run, limit 6 %), as if the slope were switched off. A bed at rest
   always holds traces of void: in that test a third of the cells below the surface, 1e-12 to
   9e-9. Such a cell does carry its load. Compression closes the void first and the rest
   loads the material, so the stress of a cell with void is short by about the wave modulus
   times the void: 0.1 Pa for 1e-8 with the test material, but 1 kPa and more for the voids of
   1e-4 and above of the draining cells.

## Decision

`wallSlope` gives no slope, with a free surface, where the void of the cell inward or of an
open cell of the mixing group costs more than 1 % of the stress beside it:

    void > max(1e-12, 0.01 |sigma_j| / M)

with sigma_j the stress of the cell inward and M the wave modulus of the material
(`slopeVoidStress` in `eulerianSolid.H`). This is added to "less than half full" in rule 1 of
decision 0142. The thresholds and the weight of the full rules move to `fullWeight.H`, shared
by the Lagrange step and the immersed walls.

## Consequences

- A cell at an STL wall that opens void while the load comes on fills up again and then
  carries the load: `tests/test_wall_cell_void.sh` (WP SC.13), the first 6 ms of the loading
  on the mesh that failed. Largest void below the free surface 1.1e-6 (2.6e-3 before), lowest
  pressure of the cut cells on the lower cone 1.00 of the full cell beside them (0.00 before).
- `tests/test_stl_wall_rest.sh` passes unchanged: creep 0.0026 and 0.0021 mm/s, wall stress at
  the floor 1.2 and 1.7 % above the mesh-patch run.
- At the free surface the wall cells of the top rows (partly filled) take no slope. Their
  stress is near zero.
- The rule is relative to the stress, so it is stricter while the load is small (the first
  milliseconds of a gravity ramp, where the drain began) and does not depend on the stiffness
  chosen for the material.
- `linearWalls yes` (decision 0158) does not use this slope and was not affected.

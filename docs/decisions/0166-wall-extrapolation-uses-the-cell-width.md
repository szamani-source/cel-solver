# 0166 The wall stress extrapolation takes the width of the cell, not a face offset

Date: 2026-12-24. Status: accepted. Corrects the wall position used by rule 2 of decision 0142.
Replaces a first version of this note of the same day ("no stress slope to an STL wall where
a cell's void costs stress"), whose rule treated a symptom and is withdrawn.

## Context

The small test silo of decision 0165 with 1 mm cells along the wall became unstable 0.027 s
after the outlet opened, with the default scheme: the speed in one cut cell on the cone just
above the outlet went from 11 to 170 m/s within 0.005 s. With `linearWalls yes` the same run
was stable. Meshes with 2 mm cells and coarser did not show it, nor did the 1 mm mesh whose
wall-following mesh line lies 10 mm outside the wall (the default); the failing mesh has that
line 2.5 mm outside the wall.

What the saved states and replays showed:

1. The defect is there at rest, before the outlet opens. Four cut cells (with their mixing
   groups) on the cone, 7 to 24 mm above the outlet, are half empty after 0.04 s of settling
   and stay so: volume fraction 0.500, no stress, beside cells at 6 to 9 kPa, moving away from
   the wall at 0.1 to 0.2 m/s. The lowest 60 mm of that mesh rest at 4 to 8 kPa where five
   other meshes of the same silo give 2.4 to 2.7 kPa.
2. It begins in the first 2 ms of the loading, at stresses of a few Pa.
3. `wallStressExtrapolation no` and `linearWalls yes` each cure it; `fullBlend`, `normalCap`,
   `spreadLayers` and `shearCap`, switched off one at a time, make no difference. So the
   defect is in the extrapolation of the stress to an STL wall (decision 0142).
4. First remedy, withdrawn: no slope where the void of a cell costs more than 1 % of the
   stress beside it. It stopped the drain (largest void 1.1e-6) and passed all wall tests, but
   in the full settling of the failing mesh the four lowest wall groups then sat at 16 to
   38 kPa beside 4 to 8 kPa and moved at 0.1 to 0.5 m/s, and the largest stress grew through
   the settling (57 kPa at 0.1 s against 3.9 kPa on the sound 1 mm mesh). Already 6 ms into
   the loading the cut cells carried 1.00 to 9.18 times the pressure of the full cell beside
   them. The stable time step was checked and is right for these cells.
5. The cause. `wallExtrapolation` places the wall along the horizontal direction `dHat`
   towards the wall at "inner edge of the cell plus the open width", and took for the half
   width of the cell the largest offset of a face centre from the cell centre along `dHat`.
   In a cell whose sides lean with a cone wall, the centre of the top face is offset sideways
   by half the cell height times the tangent of the wall angle. Where that exceeds half the
   width, that is for cells taller than about 1.5 times their width on a 34 degree cone, the
   inner edge and with it the wall were placed too far inward:

   | Mesh, wall cell on the cone | height | width | wall placed inward by |
   |---|---|---|---|
   | failing 1 mm mesh, 13 mm above the outlet | 5.9 mm | 0.45 mm | 1.70 mm = 3.8 widths |
   | failing 1 mm mesh, 64 mm above the outlet | 3.7 mm | 0.64 mm | 0.91 mm = 1.4 widths |
   | failing 1 mm mesh, 130 mm and above | 1.0 mm | 1.6 mm | 0 |
   | sound 1 mm mesh (default line), lowest row | 6.0 mm | 0.93 mm | 1.30 mm = 1.4 widths |
   | 2 mm mesh, lowest row | 5.5 mm | 0.94 mm | 1.14 mm = 1.2 widths |
   | 4 mm mesh, lowest row | 5.4 mm | 1.85 mm | 0.67 mm = 0.4 widths |
   | Couto silo, 4 mm and 12 mm meshes, all rows | 3.9 to 12 mm | 3.2 to 8.8 mm | 0 (below 0.03 mm) |

   With the wall three to four widths inward, the wall value of the stress line is taken
   beyond the cell inward. A difference between the wall cell and that cell then comes back
   at the wall face three to four times as large and with the opposite sign, where the right
   position gives at most about once the difference with the same sign. That drives the wall
   cells away from their neighbours instead of towards them.

## Decision

The half width of the cell along `dHat` is its volume over the area it shows along `dHat`:

    hw = V / sum over the faces of |S_f . dHat|

exact for a cell with parallel sides, leaning or not, and equal to the old value for cells
that do not lean. Nothing else changes; the slope rule of the first version of this note and
its header `fullWeight.H` are removed again.

## Consequences

- `tests/test_wall_cell_void.sh` (WP SC.13), the first 6 ms of the loading on the mesh that
  failed: largest void below the free surface 1.1e-6 (2.6e-3 before), the cut cells on the
  lower cone carry 1.00 to 1.23 times the pressure of the full cell beside them (0.00 to 1.23
  before; 1.00 to 9.18 with the withdrawn rule), largest speed of a cut cell 0.2 mm/s (4.1
  before). The test now also bounds the pressure ratio from above.
- The full run that showed the defect, repeated on the failing mesh: at rest the lowest
  60 mm carry 2.4 to 2.6 kPa as on the other meshes (4 to 8 kPa before), the cut cells on the
  lower cone carry 0.97 to 1.05 times the pressure of the full cell beside them, none has
  drained, largest speed of a cut cell 0.06 mm/s (0.2 m/s before). The discharge with the
  default scheme runs through; 0.05 s after opening the mass discharged is 3.53 g against
  3.49 g on the 2 mm mesh (decision 0165, point 8).
- The other eight wall tests pass, `tests/test_stl_wall_rest.sh` with the numbers it had before
  (creep 0.0026 and 0.0023 mm/s, wall stress at the floor 1.2 and 1.7 % above the mesh-patch
  run): its wall cells do not lean.
- Cells that do not lean, and leaning cells less tall than about 1.5 times their width, are
  not affected: the Couto meshes and the rows near and above the transition of the small test
  silo give the same wall position as before, so the results of decision 0165 on the rounding
  stand. The lowest rows of the small test silo (6 mm tall) change.
- `linearWalls yes` (decision 0158) measures its width along the wall normal, which is right
  for cells that lean with the wall, and was not affected.
- Lesson: the 1 % rule passed nine tests and still left the mesh unsound. A remedy for a
  defect seen in a full run is confirmed on that full run before it is called a fix.

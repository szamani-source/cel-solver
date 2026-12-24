# 0142 STL walls on a wedge take the stress at the wall

Date: 2026-11-28. Status: accepted. Rule 1 extended by decision 0166 (no slope where the void of a cell costs more than 1 % of the stress beside it).

## Context

Sia (2026-11-28) asked for a flat-bottom cylindrical silo with STL walls (R 0.2 m, then
R 0.1 m, 1.5 m tall, outlet diameter 0.1 m, axisymmetric wedge) and doubted the wall
normal stress near the floor: it rose above Janssen (K 0.43) by 7 % at R 0.2 m and by
20 % at R 0.1 m, and the wall friction ratio near the floor fell from 0.20 to 0.13
while the silo was meant to be at rest.

What the saved data showed: the column of cells at the wall crept down at a steady
0.07 to 0.1 mm/s over the whole height while the bulk was still, which fed material
into the wall corner.

Tests that isolated it (R 0.1 m, outlet closed, 0.5 s; wall stress in the bottom 40 mm):

| Run | Wall stress (kPa) | Wall column creep (mm/s) |
| --- | --- | --- |
| Janssen, K 0.43 | 1.94 | 0 |
| Mesh-patch wall and floor | 1.98 | 0.001 |
| Mesh-patch wall, `extrapolatedWalls` (decision 0061) switched off | 2.28 | 0.106 |
| STL wall on a mesh line | 2.30 | 0.105 |
| STL wall, linear elastic material | 2.00 | 0.062 |
| STL wall, no `nonlocalA` | 2.07 | 0.073 |
| STL wall, no `flowImpedance` | 2.30 | 0.105 |
| STL wall mid cell / a quarter cell in | 2.24 / 2.48 | 0.09 / 0.11 |

So the cause is the first-order wall traction of the STL wall path. Decision 0061
item 2 already extrapolates the stress to mesh-patch side walls on wedge meshes; the
immersed wall face (decision 0047) used the cell-centre stress, and the covered ghost
cells behind the wall held a zero-gradient copy, so the limited slope in the wall cell
was zero too. It is not the material law, not the nonlocal law (which only makes the
stress consequence larger) and not the STL-face-on-a-mesh-line defect of the floor.

## Decision

On wedge meshes with second order (`wallStressExtrapolation`, default yes, in
`materialProperties`), for immersed walls:

1. **Linear model of a wall cell.** Along the horizontal part of the wall normal the
   stress of a wall cell and its mixing group is `s(x) = sg + G (x - xg)`: `sg` and `xg`
   the open-volume mean stress and centre of the group, `G` the one-sided slope to the
   first open cell inward (`wallSlope`). No slope where there is no such cell or, with
   a free surface, where either cell is less than half full.
2. **Wall face.** The wall Riemann solution (predictor and corrector) uses `s` at the
   wall position: the inner edge of the cell plus its open width (open volume over the
   horizontal wall area).
3. **Ghosts.** A covered cell across a horizontal face from a wall cell holds `s` at its
   centre in place of the neighbour's value, so reconstructions in the wall cell keep
   the slope. Across vertical faces (floors) the hydrostatic mirror stays (decision 0030).
4. **Small cells.** After mixing, a target with one small cell beside it across the
   wall direction gets `s` at the two cell centres (group mean unchanged). Without
   this the mixing flattens the wall cell and a wall a quarter cell into a column
   still crept (2.48 kPa).

## Consequences

- With the fix (same runs): wall on a mesh line 1.99 kPa, mid cell 2.03, a quarter cell
  in 2.08, three quarters 2.07 (Janssen 1.94 to 2.01), creep 0.003 mm/s or less, no drift
  between 0.2 and 0.5 s. R 0.2 m: 3.12 kPa (Janssen 3.03; an independent axisymmetric
  elastic finite element solution with Coulomb wall and floor gives 3.11).
- `tests/test_stl_wall_rest.sh` (about 10 minutes on 4 cores; R 0.1 m filled to 0.6 m,
  0.3 s): wall stress 5 to 45 mm above the floor against the mesh-patch silo: wall on a
  mesh line +1.0 %, a quarter cell in +3.8 % (its radius is 1.6 % larger), option off
  +9.3 %; creep 0.003, 0.005 and 0.042 mm/s (mesh-patch 0.002).
- With the wall a quarter cell in, the one corner cell that the floor cuts as well reads
  48 % high (a group of several small cells, no slope); the rows above it are within 5 %.
- `test_wedge.sh`, `test_wedge_silo.sh`, `test_hopper_wedge.sh` and `test_stl_silo.sh`
  pass unchanged. Cartesian (non-wedge) meshes are untouched, as in decision 0061.
- Not done: ghosts across processor boundaries keep the neighbour's value (a wall that
  runs along a processor boundary); groups with more than one small cell (corners) are
  not given a slope; planar meshes.
- Still open: in the bottom 20 to 40 mm the wall friction ratio is 0.10 to 0.15, with
  mesh-patch walls too, where the elastic finite element solution slips at 0.20.
- Separate known issue: a flat STL face exactly on a mesh line normal to gravity (a
  floor) loses density in the floor row and over-reads; put the floor face inside a
  cell (FLAT_Y0 -0.0225 in `tests/stlrest/flat_silo.py`). Not fixed here.

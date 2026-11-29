# 0143 STL walls: one wall face per surface direction, and the rest of the contact audit

Date: 2026-11-28. Status: accepted.

## Context

After decision 0142 Sia asked for a systematic check of the wall contact maths and
code, mesh-patch walls against STL (immersed) walls and corners in particular, from the
code and the saved runs and not from more simulations. The audit found four places
where the STL wall path differed from the mesh-patch path:

1. **Corner cells.** An STL wall cell had one wall face: the area vector `wallA_`,
   minus the sum of the open face areas. A cell that touches a wall and a floor then
   holds one fictitious diagonal wall. The Coulomb cap on that plane cannot hold the
   at-rest difference between vertical and horizontal stress, and the row of cells on
   the floor loses it: in the saved flat-silo runs (R 0.1 m, floor mid cell) the
   horizontal over vertical stress in the floor row was 0.41 with the diagonal normal
   22 to 28 deg from the vertical and 0.48 to 0.78 at 39 to 58 deg (0.43 expected). A
   mesh-patch corner cell has two wall faces, one per patch.
2. **Flowing cells.** Mesh-patch walls use the flowing cell's viscosity over the half
   cell as the shear stiffness of the wall jump when `flowImpedance` is on (decision
   0044, WP N.2); STL walls always used the elastic shear impedance. With a pore
   pressure that lowers friction (`supportP`, decision 0133) the wall friction was
   scaled at mesh-patch walls only.
3. **Groups of several small cells** (a corner where the wall cuts a thin strip off
   two columns or rows) were not given the stress slope of decision 0142 item 4.
4. **Processor boundaries.** A covered ghost cell whose open neighbour is on another
   processor held that neighbour's value, not the extrapolated stress of decision 0142
   item 3.

The wall Riemann function itself (`wallFace`), the velocity boundary condition and the
friction cap are the same code for both kinds of wall.

## Decision

1. **Corner cells** (`wallCornerFaces`, default yes, in `materialProperties`).
   `bodyCells` clips the STL triangles to each cut cell (cell planes moved out by
   1e-4 of the cell size, so a surface lying on a cell face counts), and clusters
   their area vectors by direction: pieces within 30 deg of the largest one, in either
   sense, are the main direction; the rest, if more than 5 % of the area, the second
   (`wallDir1`, `wallDir2`), with the vector from the first part's centre to the
   second's (`wallSep`). `eulerianSolid` writes `wallA_ = a1 n1 + a2 n2` in the plane
   of the two directions and, where both parts hold 5 % of the face and stand more
   than 30 deg apart, stores the second part as `wallA2_`. The first part is
   `wallA_ - wallA2_`, so the cell stays closed. Predictor and corrector then solve the
   wall Riemann problem once per part, each with its own normal, contact test
   (`touches`), force and volume flux; the remap takes each part's flux along its own
   axis. Cells with one surface direction are untouched, bit for bit. In a corner cell
   the stress extrapolation of decision 0142 goes to the side face only (normal across
   gravity).
2. **Inward corners only.** The split is made only where the two parts face each
   other: each part's centre lies on the open side of the other (a wall meeting a
   floor; the material is held between them, as in a corner cell of the mesh). At an
   outward edge of a body (an outlet lip, the corner of a block) the one mean face
   stays. There the two faces touch different material, the cell has one state, and the
   face the flow leaves reads as "pulling away" and opens void: with the split at the
   two outlet lips the flat tank of `test_stl_silo.sh` discharged 14 % faster (77.7
   against 68.6 kg/s/m; mesh walls 65.8), and with the split at the wall-floor corner
   only the rate did not move (68.3).
3. **Groups.** A target with two or more small cells, all those across a horizontal
   face on the same side, gets the line `sg + G (x - xg)` of decision 0142 at every
   member's centre (group mean unchanged).
4. **Processor boundaries.** The open side works out the ghost's extrapolated stress
   (`wallSlope` along the patch delta) and sends it with a flag; the covered side uses
   it in place of the neighbour's value plus the hydrostatic jump.

Tried and dropped:

- **Flowing-cell shear stiffness at STL walls** (audit item 2: `min(zs, eta / half
  open width)` as at mesh-patch walls). The flat tank with STL walls then ran 11 %
  above the mesh-wall tank (limit 5 %), 4.2 % without it. The mesh-patch path applies
  that stiffness to the velocity extrapolated to the wall (decision 0044 item 1); the
  immersed wall face sees the cell velocity, so the same stiffness under-reads the
  drag. The immersed wall keeps the elastic shear impedance with the Coulomb cap.
  The friction scale of a support pressure (`supportP`) at STL walls is likewise left
  as it was: there is no test with an STL wall and a support pressure to judge it by.

## Consequences

- `tests/test_stl_wall_rest.sh` (now five runs, about 15 minutes on 4 cores) gains the
  floor row stress ratio. Measured: mesh-patch 0.427, STL wall on a mesh line 0.428, a
  quarter cell in 0.429; the same quarter-cell run with `wallCornerFaces no` 0.601 (the
  test checks that it still sees that). Wall stress 5 to 45 mm above the floor: +1.0 %
  and +1.5 % of the mesh-patch run (was +3.8 % for the quarter cell); wall column
  creep 0.002 mm/s (was 0.005).
- `test_stl_silo.sh` flat tank: STL walls +4.2 % against mesh walls, as before the
  change (the wall-floor corner cells are now split; the outlet lips are not).
  `test_free_body.sh` block drop unchanged.
- One wall body per cell still: where two bodies with different friction meet in a
  cell, both faces use the friction of the body that covers more of the cell.
- Seen on the way, not changed: where two bodies overlap in a cell (a wall and a floor
  as separate STL files) the covered volume is the sum of the two, so the overlap is
  counted twice and the open fraction reads low (0.50 for 0.5625; a cell 81 % covered
  by the pair counts as covered).
- A curved surface that turns more than 30 deg inside one cell, inward, is split in
  two faces as well.
- Items 3 and 4 are covered by the rest test only as far as it has such cells (one
  corner group in the quarter run; no processor boundary along a wall). Item 4 is
  checked by the parallel tests staying within their limits, not by a case built for it.
- Measured wall pressures to judge wall changes by are collected in
  `docs/spec/wall-pressure-measurements.md`. Against them and against the Abaqus CEL
  results of Ngo et al. (CMAME 464, 2027, Fig. 42) the celFoam 4 mm Couto run of
  decision 0117 has a notch in the wall stress 50 to 80 mm above the cylinder-hopper
  transition (3.7 kPa at 0.52 m, 0.05 s after opening, about 7 kPa in Abaqus) and a
  higher transition peak (34.6 against 25 to 28 kPa). Whether these changes move it is
  not known until the Couto case is rerun.

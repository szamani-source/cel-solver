# 0220 Virtual direct shear box and wall shear test

Date: 2027-01-01. Status: accepted. Part of the calibration series (0217), WP CAL.5a.

## Context

Calibration (0217) compares celFoam with lab tests. The shear box and the wall shear test are
boundary-value tests: a split box, a moving frame, a platen under a dead load. Done when a
coarse box at three loads gives the friction of the point driver's plane-strain prediction within
5 % and the wall shear test the input wall friction within 2 %.

## Findings

- A surface load (`loads`) on a free surface did not load the sample: the remap opened void under
  the load patch and the top stress stayed near zero (box 0.07 instead of 0.5). Once the remap
  let the patch follow the material, material passed through the patch (7 % of the sample over a
  test; box 0.39). A load patch is not a platen.
- A free rigid platen with a force and its sideways motion taken from the frame gives the load
  with the mass kept exactly (0.490 at 50 kPa, E 10 MPa).
- The platen face on a mesh line made the cell columns alternate at 100 kPa. At 52 % up a cell
  row (as for STL walls, LESSONS) the wall shear test is exact (-0.07 %).
- The box reads high by an amount that grows with the shear speed: 50 kPa, E 50 MPa: 20 mm/s
  +6.5 %, 10 mm/s +2.1 %, 5 mm/s +1.4 %; 1 mm cells at 20 mm/s +5.3 %. Soft material (E/sigma
  100) reads low at the high load (-6 %): the sample is still loading up, as the point driver
  shows along a thick simple-shear path.
- A small extra shear stress does not grow with the load (0.5 to 0.6 kPa here): the low load reads
  7 % high, the slope of the line is right. Source not found yet.

## Decision

- Templates `shearBox` and `wallShear` in the setup tool (`tools/celsetup/labshear.py` shared):
  frames and platen are rigid STL bodies; the platen is a free body with
  `force` (Function1<vector>, N) and `guide` (components that follow `velocity`, here `(1 0 1)`);
  its face sits 52 % up a cell row; `dampingEnd` (new controlDict entry, default never) stops the
  damping when shearing starts. `system/celSetup.json` keeps a `labTest` block that
  `tools/virtual_shear.py` reads to print tau/sigma against the closed form (Davis 1968 for the
  box, the smaller of tan(wall friction) and that for the wall).
- The test compares the slope of the tau-sigma line through 25, 50, 100 kPa with the point
  prediction, as a lab reports friction; each load within 8 %, intercept below 3 % of the mean
  load. Shear speed 10 mm/s, E 50 MPa, 2 mm cells.
- The remap keeps the change for loaded patches (inflow through a loaded open patch is charged
  as fed mass), so a surface load on a free surface presses the material (box at 50 kPa: -49.9
  kPa at the bottom, as with `freeSurface no`).
- Until celPointTest (CAL.1) is merged the prediction comes from the Python driver of
  `prototype/constitutive`, the same model to 1e-14; for Mohr-Coulomb it equals Davis to 1e-6.

## Consequences

- Calibration can fit friction from virtual box tests at a few minutes per load.
- Use 10 mm/s or slower and E above 500 times the load; report the slope, not one load.
- Open: the source of the load-independent extra stress; the steps where a frame edge crosses a
  cell face.

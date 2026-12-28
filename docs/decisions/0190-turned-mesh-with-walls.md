# 0190: Hydrostatic jump at STL walls on turned meshes; the turned-mesh test

Date: 2026-12-26. Status: accepted. Work package G.8.

## Context

A case whose mesh, gravity, walls and bodies are all turned by the same angle is the same case. If its result differs
beyond rounding, a rule of the solver looks at the x, y, z axes instead of at the material. That makes this an exact
check of the whole solver, without a reference solution.

It found one fault. The stress difference that gravity alone makes between two cells (`equilibriumJump`, 0030, 0039) is
taken in the frame of the mesh lines where cells are turned (0106). Four places beside STL walls took it along x, y, z:
the ghost state of covered cells, the mixing of small cut cells (two places) and the exchange of stress along the faces
(0168). With STL walls on a turned mesh, cells beside the wall that should carry the same stress were set to different
ones, by up to rho g h. In the first milliseconds the velocity differed by 8 % and the stress by 10 % of the largest value.

Only turned square cells with STL walls or bodies are affected. Meshes along the axes and leaning cells (all tutorials)
do not change by a single digit.

## Decision

One function, `eulerianSolid::hydrostaticJump`, takes the jump in the frame of the cell's mesh lines, and the four places
use it.

`tests/test_turned_mesh.sh` runs four cases straight and turned by 30 degrees, first order: a discharging tank, the same
with STL walls, a collapsing column with gas in its pores, and a punch driven into metal with heat of plastic work.

- **First order,** because the slope limiter works on single components, which depend on the frame by construction.
- **Short runs,** because yield, contact and closing gaps amplify rounding. In the tank a relative change of gravity of
  1e-12 has grown to 1e-3 after 8 ms and to 0.1 after 25 ms. The turned run differs from the straight one by the same
  amounts at the same times. The test stops before that and prints what rounding alone does.
- **Surfaces as OBJ files.** OpenFOAM reads the coordinates of STL files in single precision. On the punch case that
  moves the face by about 1e-9 m, which changed the pressure of the one step in which it touches the block by 1.3 %.

## Results

| Case | Largest difference before | Now | Rounding alone |
| --- | --- | --- | --- |
| Tank | 3e-5 | 3e-5 | 5e-6 |
| Tank with STL walls | 0.10 | 1e-6 | 8e-7 |
| Column with gas | 2e-7 | 2e-7 | 5e-4 |
| Punch, body and heat | 5e-9 | 5e-9 | 8e-11 |

With second order the straight and the turned tank differ by about 1 %.

# stlSilo: the T0 tank built from STL walls

The siloDischarge tank (Sia's target problem T0) with its side walls and floor given as
STL surfaces instead of mesh boundaries (WP 4.3c, decisions 0047 and 0051). The walls
cut the 10 mm mesh at a quarter and three quarters of a cell, there is void above the
material, and the outlet is the mesh patch under the gap in the STL floor: closed while
the material settles for 0.3 s, then open for 2 s.

## What this case teaches

- Walls and floor come from STL files and cut the cells of a plain box mesh. No meshing of the
  shape is needed.
- The outlet is a side of the mesh, with the hole of the STL floor above it. Material must not
  leave while it is closed: the mass is the leak check.
- The STL reaches past the front and back of the mesh, so that no gap opens at the edges.
- It has the flow rules of siloDischarge, so the two rates can be compared: the difference is
  the effect of the cut cells.

More: [mesh](../../LESSONS.md#mesh), [walls, corners and
outlets](../../LESSONS.md#walls-corners-and-outlets).

## Setup

| | |
| --- | --- |
| Tank | STL bodies `leftWall`, `rightWall`, `leftFloor`, `rightFloor` (constant/triSurface): 0.40 m wide (x 0 to 0.40), floor at y = 0.0125, gap 0.06 m (x 0.17 to 0.23) |
| Fill | 0.6 m above the floor (setFields), void above |
| Material | as siloDischarge: rho 1800, E 10 MPa, nu 0.3, phi 35 deg, c 0, mu(I) placeholders |
| Friction | 20 deg on every STL body (`friction` in constant/rigidBodies) |
| Outlet | mesh patch `outlet` under the gap, friction 20 deg until it opens at 0.3 s |
| Mesh | 46 x 65 cells of 10 mm, one cell deep; the STL tank does not follow it |

## Numerics

- Explicit Lagrange step plus remap onto the fixed mesh (decision 0013): MUSCL-Hancock
  face states with an acoustic Riemann solver, Jaumann stress rate (Hughes-Winget),
  time step from the CFL limit with `maxCo 0.4` (`system/controlDict`).
- Remap: unsplit, face based; default limiters (MC for the main fields, superbee for the
  plastic history, decision 0017).
- Material plus void with the free-surface rules (decisions 0021-0028); the flow rules for
  tanks and silos: mu(I) friction with `flowImpedance`, `shearCap`, `normalCap`, `spreadLayers`,
  `fullBlend` and the slow-flow options `yieldShearJump no`, `slowFlowJump yes`,
  `fullBlendVoid (0.02 0.2)` (decision 0185).
- Settling: gravity ramps in over 0.1 s (`gravityRamp`) and the velocity is damped at
  250 1/s (`damping`) until the outlet opens (decision 0020). The outlet is a wall with
  friction until `openTime`, then an outflow face (decisions 0026, 0027).
- STL walls are immersed cut cells (decisions 0047, 0051): open areas and volumes per
  cell, the wall face carries the body's friction, cells cut to a small open volume
  are merged with a neighbour in the Lagrange step, covered cells hold ghosts.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # tools/setup_openfoam.sh installs it
./Allwmake                                          # from the repository root, once
cd tutorials/solid/stlSilo
./Allrun          # E = 10 MPa, about 9 minutes on one core
./Allrun 0.1      # softer material, about a minute
python3 plot.py   # snapshots.png, mass.png, rate.txt (needs numpy, matplotlib)
./Allclean
```

`alpha` is the material fraction of the open part of each cell (the part not inside a
body). Field `alphaBody` (written with the others) shows the walls in ParaView.

## Expected results

![Snapshots](snapshots.png)

![Mass in the tank](mass.png)

- No material leaves while the outlet is closed: the mass stays at 431.5 kg/m to 1e-15
  through the settling, so nothing leaks through the STL walls or floor.
- The flow looks like the mesh-wall tank: a fast stream over the gap, a funnel that
  narrows with time, sand at rest in the corners and a crater in the surface.
- Steady rate 71.3 kg/s per metre of depth (Beverloo C = 0.86, run of
  2026-12-26 with 2.3.0); the mesh-wall tank (`siloDischarge`) gave 73.6 in the same
  session. No full cell is more than 0.5 % too dense or too light at any time. Single 10 mm rates scatter by up to 4 % from round-off; in means of three runs
  the STL tank reads 2.4 % above the mesh-wall tank (66.1 against 64.5 at 0.1 MPa,
  `tests/test_stl_silo.sh`, decision 0052).

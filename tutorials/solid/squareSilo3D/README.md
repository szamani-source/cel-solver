# squareSilo3D: a square silo in three dimensions

A silo that no plane or axisymmetric model can stand for: square, with a square opening. Two
symmetry planes cut the work to a quarter. The case files are written by hand, so this is
also the template for a case without the setup tool.

## What this case teaches

- A 3D case has no `empty` side. Every side is a wall, an outlet, an open side or a symmetry
  plane.
- Use the symmetry: a quarter of the silo costs a quarter of the time. `symmetryPlane` sides
  need no entry in `materialProperties`.
- Half the cell size costs 16 times the run: eight times the cells and twice the steps.
  Start coarse and use soft material (E 1 MPa here).
- Cut the mesh into columns for the processors (`n (2 1 2)`), not into layers: each part
  then has its share of the moving material.

More: [mesh](../../LESSONS.md#mesh), [parallel runs](../../LESSONS.md#time-step-output-restart-and-parallel-runs).

## Setup

A silo of 0.40 x 0.40 m holds sand to 0.60 m. A square of 0.12 x 0.12 m opens in the middle
of its floor at 0.3 s, after the sand has settled.

| | |
| --- | --- |
| Silo | 0.40 x 0.40 m inside, 0.62 m tall; a quarter is meshed, 0.20 x 0.20 m |
| Opening | 0.12 x 0.12 m in the middle of the floor, a wall until 0.3 s |
| Material | Mohr-Coulomb: rho 1800 kg/m^3, E 1 MPa, nu 0.3, phi 35 deg, c 0 |
| Walls and floor | friction 20 deg |
| Mesh | 20 x 62 x 20 = 24,800 cells of 10 mm |

The case is written by hand, with a comment on every entry: `system/blockMeshDict` (the mesh
and its sides), `system/setFieldsDict` (the fill), `constant/materialProperties` (material,
walls, outlet, flow rules), `system/controlDict` (times, settling).

## Numerics

- The solver has no special 3D mode: the same steps run over all three directions.
- The two symmetry planes reflect speed and stress. Nothing crosses them, and they carry no
  shear.
- The flow rules are the recommended set of the setup tool (mu(I) friction with
  `flowImpedance`, `shearCap`, `normalCap`, `spreadLayers`, `fullBlend` and the slow-flow
  options, decision 0185).

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/squareSilo3D
./Allrun          # 1.3 s simulated, 4 processors, about 15 minutes
python3 plot.py   # snapshots.png, checks.png
./Allclean
```

## Expected results

![The quarter of the silo seen from its axis, coloured by speed](snapshots.png)

The quarter of the silo seen from its axis, coloured by speed: at rest, and 0.3 s and 1 s
after opening.

![Wall pressure at rest and discharged mass](checks.png)

Pressure on the wall before opening against Janssen, and the discharge against Beverloo.

| Quantity | celFoam | Compare with |
| --- | --- | --- |
| Pressure on the wall at rest, 0.1 to 0.5 m | within 7 % | Janssen for a square (area over perimeter 0.1 m), K = 0.42 |
| Discharge of the whole silo | 27.4 kg/s | 20.2 kg/s from Beverloo for a square opening |

Run of 2026-12-31 with 2.4.0.

- The masses in the log are those of the quarter: times four for the silo.
- The rate is 36 % above Beverloo. The empty ring that real grains leave at the edge explains 3 % of
  it here (1 mm grains, 120 mm opening); the rest most likely comes from the shear bands, which are as thin as the cells and hold the core back too
  little, less so on a finer mesh. Calibrate on one measured rate (decision 0205).

## Make it your own case

- Other sizes: change the corner points and the numbers of cells in `system/blockMeshDict`,
  and the filled height in `system/setFieldsDict`.
- Another shape: draw it in a mesh program and let the setup tool assign the sides
  ([importedMesh](../importedMesh/README.md)), or cut the walls out of a box with an STL
  surface.
- A round silo does not need 3D: [coutoHopper](../coutoHopper/README.md) does it with a thin
  wedge.

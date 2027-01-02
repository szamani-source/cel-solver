# deformablePad: a soft rubber pad pressed into sand

Both sides deform: the sand flows through its fixed mesh, and the pad is a finite element
body whose nodes move with it. This is the full coupled Eulerian-Lagrangian method. Use it
as the template for liners, flexible walls, tyres, seals and anything softer than steel.

## What this case teaches

- `footingMotion: deformable` turns the body into 8-node finite elements. `footingDrive:
  top` moves its top face, the rest follows from its stiffness and the sand.
- Make the elements of the body about as large as the cells of the material.
- Poisson's ratio of the body must stay below about 0.45. Elements of a nearly
  incompressible body lock and act far too stiff.
- A soft body needs hourglass control of about 0.3 (steel 0.05) and a little damping, or it
  rings.

More: [walls and corners](../../LESSONS.md#walls-corners-and-outlets).

## Setup

A rubber pad, 100 x 100 mm, lies on a 150 mm bed of dry sand. Its top is pushed down at 0.1
m/s for 35 mm. The pad gets shorter while the sand under it gives way.

| | |
| --- | --- |
| Pad | 100 x 100 mm, E 1 MPa (a tenth of the sand), nu 0.3, 1100 kg/m^3, 10 x 10 elements |
| Drive | top face down at 0.1 m/s, 35 mm in all |
| Sand | 150 mm deep, Mohr-Coulomb: rho 1800 kg/m^3, E 10 MPa, nu 0.3, phi 35 deg, c 0 |
| Friction | 20 deg on the pad, the sides and the floor |
| Mesh | 40 x 32 cells of 10 mm, one cell deep |

The whole case is in `celSetup.yaml`, with a comment on every line. The setup tool writes
the OpenFOAM case from it into `case/`.

## Numerics

- The pad: one-point 8-node elements with hourglass control, central differences in time,
  the same time step as the sand.
- The surface of the pad cuts the cells of the sand like an STL wall. The pressure and
  friction on the cut faces go to the nodes of the pad, the speed of the nodes goes to the
  sand.
- The flow rules of the sand are the recommended set of the setup tool.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/deformablePad
./Allrun          # 0.35 s simulated, about 3 minutes
python3 plot.py   # snapshots.png, shortening.png
./Allclean
```

## Expected results

![The pad pressed into the sand, vertical pressure in the sand](snapshots.png)

The pad is pressed into the sand; colours show the vertical pressure.

![Force on the pad and its shortening](shortening.png)

Force on the pad, and how much shorter it gets, against an elastic column with the same
force.

| Quantity | celFoam | Compare with |
| --- | --- | --- |
| Shortening of the pad | 0.91 of the column, from 0.88 to 0.93 | elastic column in plane strain, F h (1 - nu^2)/(E A) |
| Largest shortening | 4.7 mm of 100 mm, at 57 N |  |

Run of 2027-01-02 with 2.5.0.

- The pad is a little stiffer than the column because friction holds its foot and its sides
  carry no load.
- The force swings with a period of 10 mm of travel, one cell, from 37 to 57 N in the second half. This comes
  from the foot passing through the cells. Average over one cell of travel, as `plot.py`
  does, or use smaller cells.

## Make it your own case

- Stiffness and size: `footingE`, `footingNu`, `footingDensity`, `footingCells`. A stiffer
  pad needs a smaller time step; `celCheck` says which part sets it.
- Thrown instead of pushed: `footingDrive: none`, then `footingSpeed` is the speed at the
  start.
- Steel is so stiff that a rigid body gives the same answer much faster:
  [stripFooting](../stripFooting/README.md).

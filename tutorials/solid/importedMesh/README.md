# importedMesh: a hopper on a mesh from another program

Your own mesh: a plane hopper with one upright and one inclined wall, drawn and meshed in
Gmsh. The setup tool reads the mesh, gives each named side its role, fills it and runs it.
Use it as the template when the shape does not fit the setup tool's own silos.

## What this case teaches

- The mesh must have hexahedra (six-sided cells). Tetrahedra do not work. `hopper.geo` shows
  how to get them in Gmsh.
- A plane case is one cell thick. Its two big sides carry one name and become `empty`.
- Every other side needs a name too. The setup tool stops when a side has no entry under
  `boundaries`.
- Let the cells follow the walls and make them small at the outlet: 16 cells across the slot
  here.

More: [mesh](../../LESSONS.md#mesh).

## Setup

A hopper, 0.30 m wide, has a 60 mm slot beside its upright right wall. The left wall stands
at 30 deg to the vertical. Granular material fills it to 0.65 m. The slot opens at 0.4 s,
after the material has settled.

| | |
| --- | --- |
| Mesh | `hopper.msh`, 992 hexahedra made by Gmsh from `hopper.geo`; cells of 4 mm at the slot, 19 mm in the bin |
| Material | Mohr-Coulomb: rho 1500 kg/m^3, E 1 MPa, nu 0.3, phi 32 deg, c 0, grains of 4 mm |
| Walls | friction 20 deg |
| Outlet | slot of 60 mm, a wall until 0.4 s |
| Lid | open side, nothing pushes there |

The whole case is in `celSetup.yaml`, with a comment on every line. The setup tool writes
the OpenFOAM case from it into `case/`.

## Numerics

- `gmshToFoam` or `fluentMeshToFoam` reads the mesh; the setup tool then renames the sides
  and checks it (`checkMesh`).
- Cells may be angled: the solver works along the mesh lines of each cell (decision 0104).
- The flow rules are the recommended set of the setup tool.

## How to run

```bash
source /usr/lib/openfoam/openfoam2512/etc/bashrc   # not needed with an installed celFoam
cd tutorials/solid/importedMesh
./Allrun          # 1.6 s simulated, about 4 minutes
python3 plot.py   # snapshots.png, rate.png
./Allclean
```

## Expected results

![The Gmsh mesh and the speed of the material](snapshots.png)

The mesh, and the speed of the material before and after the slot opens.

![Discharged mass and rate](rate.png)

Discharged mass and rate, between Beverloo's formula for a flat floor and the hour-glass theory of
a hopper.

| Quantity | celFoam | Compare with |
| --- | --- | --- |
| Steady rate | 104.6 kg/s per metre of depth | 93.6 from Beverloo for a slot in a flat floor: 1.12 |
| | | 136 from the hour-glass theory of a hopper (upper limit): 0.77 |
| Rate from 0.3 s after opening | constant within 1 % | a hopper's rate does not depend on the height of the fill |

Run of 2026-12-26 with 2.3.0.

- Both formulas take the upright wall as a mirror, so the case is half of a hopper with a slot twice
  as wide. A hopper flows faster than a tank with a flat floor (Beverloo). The hour-glass theory
  assumes that the material yields everywhere and that no wall rubs at the mirror; it gives the
  upper limit. Here the upright wall rubs at 20 deg, so the rate lies between the two.
- 2.2.3 gave 76 kg/s per metre, below the flat floor: cells above the slot were filled too densely
  (decisions 0180, 0181).

## Make it your own case

- Export your mesh as `.msh` (Gmsh or Fluent), `.unv`, `.neu` or `.ans` and name it under
  `mesh: file`. Drawn in millimetres: `scale: 0.001`.
- List each named side under `boundaries` as `wall`, `outlet`, `inlet`, `free`, `symmetry`
  or `empty`.
- Run `celfoam check case` before the long run. It says which cell sets the time step.
- A round silo is a wedge of a few degrees, one cell deep. A full 3D mesh:
  [squareSilo3D](../squareSilo3D/README.md).

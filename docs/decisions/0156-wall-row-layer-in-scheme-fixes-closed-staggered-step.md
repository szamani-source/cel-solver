# 0156: Wall-row stress layer: in-scheme fixes closed, staggered Lagrange step as a second scheme

Date: 2026-12-22. Work packages SC.2 (closed), SC.3 (opened).

**Corrected by decision 0157: the cause given here ("What the layer is", second and third
points) is wrong. Control runs show the layer with mesh walls and with node velocities too;
it goes away when the rounded cylinder-hopper transition is made sharp. The test results
below stay valid.**

## Context

On the fine Couto silo (4 mm cells, Drucker-Prager with constant friction, STL wall) the cell
row at the cone wall carries about 20 % more pressure than the rows beside it during
discharge. The wall-normal stress and the wall shear are continuous; the excess is in the
along-wall and hoop stress. Abaqus/Explicit CEL results for the same silo (Zheng and Yu 2015;
Ngo et al.) show no such layer. Sia asked for the cause and for a fix (2026-12-21), and on
2026-12-22 for the cheaper route first: a fix inside the cell-centred scheme.

## What was tested

All on restarts of the saved fine run (0.5 to 0.55 s unless noted); number = pressure of the
first full row over the fourth row at 0.55 s. Default: +20 %.

| Change | Layer | Wall-at-rest test |
| --- | --- | --- |
| decision 0142 extrapolation made active on tilted cone rows | worse | - |
| straight-line velocity and stress inside the small-cell group | no change | pass |
| hoop equilibrium term in the face jump; shear and normal caps off; no merging of slivers | no change | - |
| `nodalStrain yes` (face velocities smoothed through the mesh points) | about +14 % | - |
| cut-cell fit: face, wall and wedge states of wall rows from a least-squares line, taken at the centroids of the open parts | +20 % | fail (creep 0.017 mm/s) |
| wall face moves with the sliding material (no slip jump in `wallFace`) | +17 % | pass |
| the last two together | +19 % | - |
| wall-row strain from a least-squares fit of cell-centre velocities | removed (0.4 %) | fail (floor stress 2x) |
| the same plus the stress-jump part of the face velocities | 7 % under | fail (floor +7 %, creep 0.04 mm/s) |

A one-step check with an exact radial velocity field (stress against 2 G D dt) shows that the
default strain of cut cells is 20 to 90 % off in the wall-normal direction; the cut-cell fit
brings this to 1 to 6 %. The layer stays all the same, so it is not an evaluation error of
the strain in cut cells.

## What the layer is

In steady flow all rows are at yield. A face-by-face print shows the mechanism:

- Wall friction acts at its Coulomb limit (0.2 of the normal stress), while the shear the
  neighbouring rows carry is lower (0.10 to 0.18). The wall row balances the difference with
  an along-wall stress that falls steeply down the cone (19 to 10 kPa over 45 mm): it acts as
  a rod along the wall.
- In a cell-centred scheme the along-wall stretch of a row is computed from the velocities of
  that row alone (its top and bottom faces). Rows are coupled only through shear and the
  wall-normal strain, so one row can hold a stretch rate (0.44 against about 1.1 of the mean)
  and a stress state of its own. At yield nothing relaxes the difference.
- An element with node velocities shares the nodes of its inner side with the next row, so its
  along-wall stretch is the mean of two node rows and cannot differ sharply from its
  neighbour's. That is the structural difference from Abaqus CEL (EC3D8R, penalty contact on
  nodes). Every test above that tied the wall row's strain to its neighbours' velocities
  reduced or removed the layer, and every such shortcut upset the balance at rest, because the
  hydrostatic balance of this scheme lives in the stress terms of the face velocities.

## Decision

1. No further fixes of the wall row inside the cell-centred scheme. None of the test code is
   merged; patches and run data are in the project files under `reports/wall-row-study/`.
   `nodalStrain` (commit 5bcd283, off by default) stays as an experimental option.
2. Build the Lagrange step of Abaqus/Explicit and LS-DYNA as a second scheme, selected at run
   time (`lagrangeScheme staggered;`, default `cellCentred`): velocities and lumped masses on
   the mesh points, one stress point per cell, hourglass control, bulk viscosity, central
   differences, penalty contact with Coulomb friction on the nodes at walls, and the existing
   remap extended to node momentum. OpenFOAM stays the host; wedge meshes are kept (a wedge
   cell is a true 3D hex whose side nodes are tied by the rotation). Split in SC.3a to SC.3d in
   `docs/work-packages.md`.
3. Reuse: `hex8Body` already holds the element kernel (mean-gradient operator exact on any
   hex, Flanagan-Belytschko hourglass control in stiffness and viscous form, Hughes-Winget
   update through `celConstitutive`, stable time step). It is serial, one material, with its
   own node lists. The kernel functions move to a small shared class used by both; mesh
   points, parallel sums over shared points, partly filled cells, several materials, walls
   and the remap are new.

## Consequences

- The cell-centred scheme remains the default and keeps its validation. Its wall-normal
  stress, which is what the validation compares, is not affected by the layer.
- Two Lagrange steps to maintain until one is retired. The choice of default is Sia's, after
  SC.3d.
- PR 116 (decision 0155, face states on graded meshes) is independent of this and still fails
  three checks; it is fixed or reduced separately.

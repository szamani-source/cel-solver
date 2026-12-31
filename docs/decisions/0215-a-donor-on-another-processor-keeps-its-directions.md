# 0215 A donor on another processor keeps its own directions

Date: 2026-12-31. Status: accepted. Corrects the coupled faces of the remap (0031, WP G.2).

## Context

The 90 degree sector of `tests/test_wedge_silo.sh` on four processors lost 8e-5 of its mass in a second (5e-5 to 1.3e-4 in other
runs). On one processor nothing was lost. The number was printed and not checked. Version 2.3.0 has the fault too.

## Finding

The remap works in the directions of the mesh lines of the cell that gives the material: its length along the face
normal, and on which side its void lies. At a face between two processors both sides compute the same flux from the same donor. The
receiving side used the directions of its own cell, "structured meshes agree". Around a cylinder they do not: the
lines are numbered by the axis they are closest to, so on both sides of 45 degrees the radial and the
circumferential line change places. Where such a face was also a processor boundary and the donor was partly filled, the two sides
moved different amounts.

## Decision

The directions of the neighbour's cell are exchanged like its fill, and the receiving side uses them. The sector now keeps its mass to
1e-15, and the test checks it (1e-10, as for the wedge and the quarter).

## Consequences

- Only three-dimensional meshes with curved lines, on several processors, change. Meshes along the axes, plane and wedge meshes with
  sloping walls and everything on one processor give the same digits (Couto's silo on four processors: mass constant to 2e-14
  before the correction).
- A number that a test prints without a limit is not looked at. If it should be zero, check it.
